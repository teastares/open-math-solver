#include "solver/detail/ipm_coupled_state.hpp"
#include "solver/detail/normal_cholesky.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

namespace {

using Index = std::int64_t;
using solver::detail::NormalCholesky;
using solver::detail::NormalCholeskyKernel;
using solver::detail::NormalSolveInput;
namespace coupled = solver::detail::ipm_coupled_state;

constexpr std::size_t dimension = 97;
constexpr std::size_t external_size = 2 * dimension + 5;
constexpr double untouched = -345.5;
constexpr auto kernel = NormalCholeskyKernel::cholmod_supernodal_aat;

void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

struct Fingerprint {
  std::uint64_t value = 14695981039346656037ULL;

  void word(std::uint64_t number) {
    for (int byte = 0; byte < 8; ++byte) {
      value ^= number & 255;
      value *= 1099511628211ULL;
      number >>= 8;
    }
  }

  void vector(std::span<const double> values) {
    word(values.size());
    for (const auto item : values) word(std::bit_cast<std::uint64_t>(item));
  }

  void factor(const NormalCholesky& solver) {
    word(static_cast<std::uint64_t>(solver.factor_dimension()));
    word(static_cast<std::uint64_t>(solver.factor_nonzeros()));
    word(static_cast<std::uint64_t>(solver.regularized_pivots()));
  }
};

bool same_bits(std::span<const double> a, std::span<const double> b) {
  return std::ranges::equal(a, b, {}, [](double v) { return std::bit_cast<std::uint64_t>(v); },
                                    [](double v) { return std::bit_cast<std::uint64_t>(v); });
}

struct Layout {
  std::vector<Index> starts{0}, rows;
  std::array<Index, dimension> external{};
  std::array<std::int8_t, dimension> signs{};
  std::array<bool, external_size> used{};

  Layout() {
    for (std::size_t coord = 0; coord < dimension; ++coord) {
      signs[coord] = coord % 3 == 1 ? -1 : 1;
      external[coord] = static_cast<Index>(2 * ((37 * coord + 4) % dimension) + 1);
      used[static_cast<std::size_t>(external[coord])] = true;
    }
    for (std::size_t col = 0; col < dimension; ++col) {
      for (std::size_t row = 0; row < col; ++row) {
        if (signs[row] == signs[col]) continue;
        const auto primal = signs[col] == 1 ? col : row;
        const auto dual = signs[col] == -1 ? col : row;
        // 0 是空原始列，2 是单项列，3 与 5 相同结构且数值互为反号。
        if (primal == 0 || (primal == 2 && dual != 1)) continue;
        if (primal != 2 && (3 * (primal == 5 ? 3 : primal) + 5 * dual) % 11 >= 4) continue;
        rows.push_back(static_cast<Index>(row));
      }
      rows.push_back(static_cast<Index>(col));
      starts.push_back(static_cast<Index>(rows.size()));
    }
  }

  std::vector<double> values(int epoch, std::span<const double> scales = {}) const {
    std::vector<double> out;
    out.reserve(rows.size());
    for (std::size_t col = 0; col < dimension; ++col) {
      for (auto entry = starts[col]; entry < starts[col + 1]; ++entry) {
        const auto row = static_cast<std::size_t>(rows[static_cast<std::size_t>(entry)]);
        double number;
        if (col == row) {
          number = signs[col] * (2.0 + static_cast<double>(col % 9) * 0.25 + 0.125 * epoch);
        } else {
          const auto primal = signs[col] == 1 ? col : row;
          const auto dual = signs[col] == -1 ? col : row;
          const auto representative = primal == 5 ? 3 : primal;
          const auto numerator = static_cast<int>((7 * representative + 3 * dual + epoch) % 17) - 8;
          number = (primal == 5 ? -0.125 : 0.125) * numerator;
        }
        if (!scales.empty()) number *= scales[row] * scales[col];
        out.push_back(number);
      }
    }
    return out;
  }

  std::vector<double> multiply(std::span<const double> values, std::span<const double> direction) const {
    std::array<long double, dimension> sum{};
    for (std::size_t col = 0; col < dimension; ++col) {
      for (auto entry = starts[col]; entry < starts[col + 1]; ++entry) {
        const auto slot = static_cast<std::size_t>(entry);
        const auto row = static_cast<std::size_t>(rows[slot]);
        sum[row] += static_cast<long double>(values[slot]) * direction[col];
        if (row != col) sum[col] += static_cast<long double>(values[slot]) * direction[row];
      }
    }
    return {sum.begin(), sum.end()};
  }

  void require_untouched(std::span<const double> output) const {
    for (std::size_t i = 0; i < used.size(); ++i)
      if (!used[i]) require(output[i] == untouched, "回代不能覆盖外部映射的空位");
  }
};

struct BudgetStop {};
using Budget = std::function<void()>;

template <class Operation>
void interrupt(std::size_t cutoff, Operation&& operation) {
  std::size_t calls = 0;
  bool stopped = false;
  try {
    operation([&] { if (++calls == cutoff) throw BudgetStop{}; });
  } catch (const BudgetStop&) {
    stopped = true;
  }
  require(stopped && calls == cutoff, "真实预算中断应在指定回调原样传播");
}

struct BudgetCounts { std::size_t factor = 0, exchange = 0, legacy = 0, mapped = 0; };

void check_close(double actual, double expected) {
  require(std::abs(actual - expected) <= 1e-11 * std::max(1.0, std::abs(expected)),
      "矩形回代应恢复独立指定的物理解及其原 KKT 右端");
}

void check_solutions(const Layout& layout, const NormalCholesky& factor,
    std::span<const double> values, std::span<const double> scales, bool check_cutoffs,
    Fingerprint& record, BudgetCounts& budget_counts) {
  std::array<double, dimension> solution{};
  for (std::size_t i = 0; i < dimension; ++i)
    solution[i] = static_cast<double>(static_cast<int>((13 * i) % 23) - 11) * 0.25;
  const auto rhs = layout.multiply(values, solution);
  auto internal_rhs = rhs;
  std::vector<double> mapped_rhs(external_size, untouched), output(external_size, untouched);
  for (std::size_t i = 0; i < dimension; ++i) {
    mapped_rhs[static_cast<std::size_t>(layout.external[i])] = rhs[i];
    if (!scales.empty()) internal_rhs[i] *= scales[i];
  }
  std::vector<long double> prefix;
  if (!scales.empty()) {
    const auto end = mapped_rhs.begin() + static_cast<std::ptrdiff_t>(external_size / 2);
    prefix.assign(mapped_rhs.begin(), end);
    std::fill(mapped_rhs.begin(), end, 532.125);
  }
  const auto saved_rhs = mapped_rhs;
  const auto saved_prefix = prefix;
  const NormalSolveInput input{mapped_rhs, prefix, scales};
  auto legacy = internal_rhs;
  require(factor.solve(legacy, [&] { ++budget_counts.legacy; }), "旧入口应完成真实矩形回代");
  require(factor.solve_into(input, output, [&] { ++budget_counts.mapped; }), "映射入口应完成真实矩形回代");
  require(same_bits(mapped_rhs, saved_rhs) && prefix == saved_prefix, "回代不得改写右端或扩展前缀");
  layout.require_untouched(output);
  std::vector<double> recovered(dimension);
  for (std::size_t i = 0; i < dimension; ++i) {
    recovered[i] = output[static_cast<std::size_t>(layout.external[i])];
    check_close(legacy[i] * (scales.empty() ? 1 : scales[i]), solution[i]);
    check_close(recovered[i], solution[i]);
  }
  const auto recovered_rhs = layout.multiply(values, recovered);
  for (std::size_t i = 0; i < dimension; ++i) check_close(recovered_rhs[i], rhs[i]);
  record.vector(legacy);
  record.vector(output);
  if (!check_cutoffs) return;

  const auto delivered = output;
  for (std::size_t stop = 1; stop <= budget_counts.legacy; ++stop) {
    legacy = internal_rhs;
    interrupt(stop, [&](const Budget& budget) { factor.solve(legacy, budget); });
    require(same_bits(legacy, internal_rhs), "旧入口在任一预算前缀中不得提交右端");
    record.vector(legacy);
  }
  for (std::size_t stop = 1; stop <= budget_counts.mapped; ++stop) {
    std::fill(output.begin(), output.end(), untouched);
    interrupt(stop, [&](const Budget& budget) { factor.solve_into(input, output, budget); });
    require(same_bits(mapped_rhs, saved_rhs) && prefix == saved_prefix, "预算中断不得改写右端或扩展前缀");
    layout.require_untouched(output);
    record.vector(output);
  }
  require(factor.solve_into(input, output) && same_bits(output, delivered), "预算中断后必须重算本代完整方向");
}

void inspect_failed_factor(NormalCholesky& factor, Fingerprint& record) {
  std::vector<double> vector(dimension, 1), input(external_size, 1), output(external_size, untouched);
  require(!factor.solve(vector) && !factor.solve_into(NormalSolveInput{input, {}, {}}, output),
      "分解失败或中断后不得继续使用旧缓存");
  require(std::ranges::all_of(vector, [](double v) { return v == 1; }) &&
      std::ranges::all_of(output, [](double v) { return v == untouched; }), "失效分解不得写回输出");
  record.factor(factor);
  record.vector(vector);
  record.vector(output);
}

BudgetCounts run_case(const Layout& layout, bool use_coupled, Fingerprint& record) {
  coupled::Log log;
  log.enabled = use_coupled;
  const coupled::Scope scope(&log);
  NormalCholesky factor(dimension, layout.starts, layout.rows, layout.signs, {}, false, false, 0, kernel,
      layout.external);
  const auto shape = factor.inspect_aat_structure();
  require(shape && shape->sharing.nrow == 32 && shape->sharing.ncol == dimension,
      "测试必须进入真实矩形 CHOLMOD AAT");
  record.word(shape->xsize);
  record.word(shape->sharing.p);

  std::array<double, dimension> scales{};
  for (std::size_t i = 0; i < dimension; ++i) scales[i] = std::ldexp(1.0, static_cast<int>((5 * i) % 9) - 4);
  const auto first = layout.values(0);
  const auto second = layout.values(1, scales);
  const auto third = layout.values(2);
  BudgetCounts counts, later;
  require(factor.factor(first, [&] { ++counts.factor; }), "首个矩形因子必须成功");
  record.factor(factor);
  check_solutions(layout, factor, first, {}, true, record, counts);
  auto scratch = second;
  require(factor.factor_exchange(scratch, [&] { ++counts.exchange; }) && same_bits(scratch, first),
      "成功交换应返回上一代已拥有的原始 KKT 系数");
  record.factor(factor);
  record.vector(scratch);
  check_solutions(layout, factor, layout.values(1), scales, true, record, later);
  counts.legacy += later.legacy;
  counts.mapped += later.mapped;

  scratch = third;
  scratch[0] = std::bit_cast<double>(0x7ff8000000001234ULL);
  const auto rejected = scratch;
  require(!factor.factor_exchange(scratch) && same_bits(scratch, rejected),
      "非有限系数应在接管输入前拒绝");
  record.vector(scratch);
  inspect_failed_factor(factor, record);
  scratch = third;
  require(factor.factor_exchange(scratch) && same_bits(scratch, second),
      "校验失败后的再次交换应返回最后一次已接受的输入");
  record.vector(scratch);
  check_solutions(layout, factor, third, {}, false, record, later);

  auto unrepresentable = third;
  for (std::size_t col = 0; col < dimension; ++col) {
    const auto end = static_cast<std::size_t>(layout.starts[col + 1]);
    if (layout.signs[col] == 1) unrepresentable[end - 1] = std::numeric_limits<double>::denorm_min();
    for (auto entry = static_cast<std::size_t>(layout.starts[col]); entry + 1 < end; ++entry)
      unrepresentable[entry] = std::numeric_limits<double>::max();
  }
  require(!factor.factor(unrepresentable), "已接管的有限系数仍可能因矩形装配不可表示而失败");
  inspect_failed_factor(factor, record);
  scratch = first;
  require(factor.factor_exchange(scratch) && same_bits(scratch, unrepresentable),
      "装配失败后应返回实际已接管的输入，并从新系数恢复");
  record.vector(scratch);

  for (std::size_t stop = 1; stop <= counts.exchange; ++stop) {
    require(factor.factor(first), "每个分解预算前缀都应始于同一有效因子");
    scratch = second;
    interrupt(stop, [&](const Budget& budget) { factor.factor_exchange(scratch, budget); });
    require(same_bits(scratch, stop == 1 ? second : first), "输入接管应保持原分解预算边界");
    record.vector(scratch);
    inspect_failed_factor(factor, record);
    scratch = third;
    require(factor.factor_exchange(scratch) && same_bits(scratch, stop == 1 ? first : second),
        "预算中断后应能重新分解且正确返回实际已接管的输入");
    record.vector(scratch);
  }
  check_solutions(layout, factor, third, {}, false, record, later);
  return counts;
}

void print_counts(const BudgetCounts& counts) {
  std::cout << "{\"factor\":" << counts.factor << ",\"exchange\":" << counts.exchange
            << ",\"legacy\":" << counts.legacy << ",\"mapped\":" << counts.mapped << '}';
}

}  // 命名空间

int main() {
  try {
    const Layout layout;
    Fingerprint record;
    const auto uncoupled = run_case(layout, false, record);
    const auto coupled = run_case(layout, true, record);
    std::cout << "{\"fingerprint\":\"" << std::hex << std::setw(16) << std::setfill('0')
              << record.value << std::dec << "\",\"uncoupled\":";
    print_counts(uncoupled);
    std::cout << ",\"coupled\":";
    print_counts(coupled);
    std::cout << "}\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
