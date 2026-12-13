#include "solver/detail/ipm_coupled_state.hpp"
#include "solver/detail/normal_cholesky.hpp"

#include <amd.h>
#include <cholmod.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#pragma STDC FENV_ACCESS ON

namespace {

using Index = std::int64_t;
using solver::detail::NormalCholesky;
using solver::detail::NormalCholeskyKernel;
using solver::detail::NormalSolveInput;
namespace coupled = solver::detail::ipm_coupled_state;

#ifdef SOLVER_R278_WIDE
constexpr bool wide = true;
constexpr Index primal_count = 300;
constexpr Index dual_count = 264;
#else
constexpr bool wide = false;
constexpr Index primal_count = 133;
constexpr Index dual_count = 9;
#endif
constexpr Index dimension = primal_count + dual_count;
constexpr std::size_t external_size = 3 * dimension + 6;
constexpr std::array<int, 4> rounds{FE_TONEAREST, FE_UPWARD, FE_DOWNWARD, FE_TOWARDZERO};
std::ofstream ledger;
std::array<Index, dual_count> inverse{};
std::size_t permutation_checks = 0, factor_patterns = 0;
bool capture_structure = true;
std::size_t cases = 0, cuts = 0, partial_cuts = 0, retries = 0;

void require(bool condition, std::string_view message) {
  if (!condition) throw std::runtime_error(std::string(message));
}

void record(std::uint64_t value) {
  ledger.write(reinterpret_cast<const char*>(&value), sizeof(value));
}

void record_reals(std::span<const double> values) {
  record(values.size());
  for (const double value : values) record(std::bit_cast<std::uint64_t>(value));
}

void record_indices(std::span<const Index> values) {
  record(values.size());
  for (const Index index : values) record(static_cast<std::uint64_t>(index));
}

bool same_bits(std::span<const double> left, std::span<const double> right) {
  return std::ranges::equal(left, right, [](double a, double b) {
    return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
  });
}

std::vector<Index> logical_rows(Index column) {
  if constexpr (wide) {
    if (column < 3) {
      const std::array<std::size_t, 3> widths{255, 256, 263};
      std::vector<Index> rows(widths[column]);
      std::iota(rows.begin(), rows.end(), Index{0});
      return rows;
    }
  }
  return {0, 1 + 2 * (column % 4), 2 + 2 * (column % 4)};
}

struct TestData {
  std::vector<Index> starts{0}, rows, map;
  std::vector<std::int8_t> signs;
  std::vector<double> coefficients, known, rhs, scaling, input, initial_output;
  std::vector<long double> prefix;
  std::vector<bool> populated;
  std::array<Index, 3> invalid_external{};
  std::size_t halfway_inputs = 0;

  TestData()
      : known(dimension), rhs(dimension), scaling(dimension), input(external_size),
        initial_output(external_size), prefix(external_size / 2), populated(external_size) {
    for (Index column = 0; column < dimension; ++column) {
      if (column >= primal_count) {
        for (Index primal = 0; primal < primal_count - 1; ++primal) {
          const auto connected = logical_rows(primal);
          const auto found = std::ranges::find(connected, column - primal_count);
          if (found != connected.end()) {
            const auto offset = found - connected.begin();
            const double sign = (primal + offset) % 2 ? -1.0 : 1.0;
            rows.push_back(primal);
            coefficients.push_back(sign * (1 + (primal + offset) % 7) * 0.125);
          }
        }
      }
      rows.push_back(column);
      coefficients.push_back(column < primal_count ? 3.0 + (column % 7) * 0.25 : -4.0 - (column % 5) * 0.5);
      starts.push_back(rows.size());
      signs.push_back(column < primal_count ? 1 : -1);
      map.push_back(3 * (dimension - 1 - column) + 5);
      populated[map.back()] = true;
      known[column] = (column % 13 - 6) * 0.0625;
      scaling[column] = std::array{0.25, 1.5, 3.5, 8.0}[column % 4];
    }
    for (Index column = 0; column < dimension; ++column) {
      for (Index slot = starts[column]; slot < starts[column + 1]; ++slot) {
        rhs[rows[slot]] += coefficients[slot] * known[column];
        if (rows[slot] != column) rhs[column] += coefficients[slot] * known[rows[slot]];
      }
    }
    std::fill(input.begin(), input.end(), -2048.0);
    for (std::size_t i = 0; i < initial_output.size(); ++i) {
      initial_output[i] = i % 2 ? -0.0 : std::bit_cast<double>(0x7ff8000000000123ULL);
    }
    for (Index column = 0; column < dimension; ++column) {
      const auto external = static_cast<std::size_t>(map[column]);
      const double value = rhs[column] / scaling[column];
      if (external < prefix.size()) {
        const double adjacent = std::nextafter(value, column % 2 ? -INFINITY : INFINITY);
        prefix[external] = (static_cast<long double>(value) + adjacent) / 2;
        if (prefix[external] != value && prefix[external] != adjacent) ++halfway_inputs;
      } else {
        input[external] = value;
      }
    }
    invalid_external = {map.back(), map[wide ? dimension / 2 + 1 : 2 * primal_count / 3], map[0]};
    require(halfway_inputs > 0, "缺少可区分不同舍入模式的扩展前缀");
    require(invalid_external[0] < static_cast<Index>(prefix.size()) &&
        invalid_external[1] < static_cast<Index>(prefix.size()) &&
        invalid_external[2] > static_cast<Index>(prefix.size()), "错误输入位置未覆盖两个读入区间");
  }

  auto build(const std::function<void()>& budget) const {
    return std::make_unique<NormalCholesky>(dimension, starts, rows, signs, budget, false, false, 0,
        NormalCholeskyKernel::cholmod_supernodal_aat, map);
  }

  void check_gaps(std::span<const double> output) const {
    for (std::size_t i = 0; i < output.size(); ++i) {
      if (!populated[i]) require(same_bits(output.subspan(i, 1), std::span(initial_output).subspan(i, 1)),
          "未映射输出被修改");
    }
  }
};

struct Observer {
  int mode, flags;
  std::vector<double> output;
};

Observer read_state(const std::vector<double>& output) {
  const int mode = std::fegetround(), flags = std::fetestexcept(FE_ALL_EXCEPT);
  return {mode, flags, output};
}

void emit(const Observer& observation) {
  record(observation.mode);
  record(observation.flags);
  record_reals(observation.output);
}

void require_same(const Observer& a, const Observer& b) {
  require(a.mode == b.mode && a.flags == b.flags && same_bits(a.output, b.output),
      "预算中断或重试改变了对应观测点的浮点状态与输出");
}

struct Interrupted {};

void start_call(int mode, coupled::Log& log, bool cache) {
  require(std::fesetround(mode) == 0 && std::feclearexcept(FE_ALL_EXCEPT) == 0, "无法重置浮点环境");
  log.enabled = cache;
}

std::vector<double> exercise(NormalCholesky& factor, const TestData& data, coupled::Log& log,
    bool cache, bool mapped, std::size_t mode) {
  const auto mode_count = rounds.size();
  const bool rotate = mode == mode_count;
  const auto first_round = rounds[rotate ? 0 : mode];
  const auto& initial = mapped ? data.initial_output : data.rhs;
  const auto original = NormalSolveInput{data.input, data.prefix, data.scaling};
  const auto solve = [&](std::vector<double>& output, const std::function<void()>& callback) {
    return mapped ? factor.solve_into(original, output, callback) : factor.solve(output, callback);
  };
  const auto update_mode = [&](std::size_t callback) {
    if (!rotate) return;
    require(std::fesetround(rounds[callback % mode_count]) == 0, "预算中无法切换舍入模式");
    log.enabled = callback % 2 ? !cache : cache;
  };

  std::vector<double> output = initial;
  std::vector<Observer> normal_trace;
  start_call(first_round, log, cache);
  require(solve(output, [&] {
    normal_trace.push_back(read_state(output));
    update_mode(normal_trace.size());
  }), "完整回代失败");
  const auto expected = read_state(output);
  if (mapped) data.check_gaps(output);
  require(normal_trace.size() >= (cache ? 6U : static_cast<std::size_t>(2 * primal_count)),
      "回代预算未覆盖预期的批处理或逐列路径");
  record(cache); record(mapped); record(mode); record(normal_trace.size());
  for (const auto& observation : normal_trace) emit(observation);
  emit(expected);

  std::size_t partial_before = partial_cuts;
  for (std::size_t stop = 1; stop <= normal_trace.size(); ++stop) {
    output = initial;
    std::size_t visited = 0;
    bool interrupted = false;
    start_call(first_round, log, cache);
    try {
      solve(output, [&] {
        const auto index = visited++;
        require_same(read_state(output), normal_trace[index]);
        update_mode(visited);
        if (visited == stop) throw Interrupted{};
      });
    } catch (const Interrupted&) {
      interrupted = true;
    }
    require(interrupted && visited == stop, "指定回调未传播预算中断");
    require(same_bits(output, normal_trace[stop - 1].output), "中断解栈改变了外部向量");
    if (mapped) data.check_gaps(output);
    else require(same_bits(output, initial), "旧 solve 预算中断提前提交了输出");
    if (!same_bits(output, initial)) ++partial_cuts;
    emit(read_state(output));

    visited = 0;
    start_call(first_round, log, cache);
    require(solve(output = initial, [&] { update_mode(++visited); }), "中断后的完整回代失败");
    require(visited == normal_trace.size(), "重试预算计数发生改变");
    require_same(read_state(output), expected);
    ++cuts;
    ++retries;
  }
  require(mapped == (partial_cuts > partial_before), "回代预算测试未覆盖映射部分写回行为");

  if (!rotate) {
    output = initial;
    start_call(first_round, log, cache);
    require(solve(output, {}), "无回调回代失败");
    require_same(read_state(output), expected);
  }
  ++cases;
  std::cout << "cache=" << cache << " mapped=" << mapped << " mode=" << mode << " callbacks="
            << normal_trace.size() << " partial_cuts=" << partial_cuts - partial_before << '\n';
  return expected.output;
}

void exercise_invalid(NormalCholesky& factor, const TestData& data, coupled::Log& log, bool cache) {
  for (std::size_t kind = 0; kind < data.invalid_external.size(); ++kind) {
    auto input = data.input;
    auto prefix = data.prefix;
    auto scaling = data.scaling;
    auto output = data.initial_output;
    if (kind == 0) prefix[data.invalid_external[kind]] = std::numeric_limits<long double>::infinity();
    if (kind == 1) prefix[data.invalid_external[kind]] = std::numeric_limits<long double>::max();
    if (kind == 2) {
      input[data.invalid_external[kind]] = std::numeric_limits<double>::max();
      scaling[0] = 2.0;
    }
    std::size_t visited = 0;
    start_call(FE_TONEAREST, log, cache);
    require(!factor.solve_into(NormalSolveInput{input, prefix, scaling}, output, [&] { ++visited; }),
        "非有限、窄化溢出或缩放溢出应失败");
    if (kind == 0) require(visited == 1 && same_bits(output, data.initial_output), "无效对偶右端应在修改输出前失败");
    data.check_gaps(output);
    record(visited);
    emit(read_state(output));
  }
}

void exercise_generic(coupled::Log& log) {
  capture_structure = false;
  const auto run = [&](std::size_t dimension, const std::vector<Index>& starts,
      const std::vector<Index>& indices, const std::vector<std::int8_t>& signs,
      const std::vector<double>& values, NormalCholeskyKernel kernel, bool extended, int refinement) {
    start_call(FE_TONEAREST, log, true);
    NormalCholesky factor(dimension, starts, indices, signs, {}, false, extended, refinement, kernel);
    require(factor.factor(values), "空或普通通用因子未成功");
    const std::vector<double> input(dimension, 1.25);
    for (const bool mapped : {false, true}) {
      auto output = mapped ? std::vector<double>(dimension, -0.0) : input;
      std::size_t callbacks = 0;
      const auto budget = [&] {
        ++callbacks;
        emit(read_state(output));
        require(std::fesetround(rounds[callbacks % rounds.size()]) == 0, "切换通用夹具舍入失败");
        log.enabled = !log.enabled;
      };
      start_call(FE_TONEAREST, log, true);
      const bool success = mapped ? factor.solve_into(NormalSolveInput{input, {}, {}}, output, budget)
                                  : factor.solve(output, budget);
      require(success && callbacks != 0, "空或普通通用回代失败");
      record(callbacks);
      emit(read_state(output));
    }
  };

  const auto rect = NormalCholeskyKernel::cholmod_supernodal_aat;
  const auto eigen = NormalCholeskyKernel::eigen;
  run(0, {0}, {}, {}, {}, rect, false, 0);
  run(2, {0, 1, 2}, {0, 1}, {1, 1}, {2.0, 4.0}, rect, false, 0);
  const auto regular = [&](bool extended, int refinement) {
    run(3, {0, 1, 3, 5}, {0, 0, 1, 0, 2}, {1, -1, -1}, {3.0, 2.0, -5.0, 4.0, -7.0},
        eigen, extended, refinement);
  };
  regular(false, 0);
  if constexpr (std::numeric_limits<long double>::digits > std::numeric_limits<double>::digits) {
    regular(true, 0);
    regular(false, 1);
  }
}


// AAT 对角系统 diag(d,-1)。第一维打散至槽 2，第二维打散至槽 0。
// d 与缩放均取二幂，避免倒数缓存与直接除法产生额外舍入。
// 预期结果来自标准转换和原有零策略，不借用候选检查函数。
void exercise_boundaries(coupled::Log& log) {
  static_assert(std::numeric_limits<long double>::max_exponent >= 4096 &&
                std::numeric_limits<long double>::min_exponent <= -4096 &&
                std::numeric_limits<long double>::is_iec559 &&
                std::numeric_limits<double>::is_iec559);
  capture_structure = false;
  using D = std::numeric_limits<double>;
  using L = std::numeric_limits<long double>;
  const std::array<Index, 3> starts{0, 1, 2};
  const std::array<Index, 2> rows{0, 1}, map{2, 0};
  const std::array<std::int8_t, 2> signs{1, -1};
  const double tiny = D::denorm_min(), huge = D::max();
  std::size_t total = 0, interrupts = 0, signed_zeros = 0, saturations = 0;
  std::array<std::size_t, 5> outcomes{};
  for (bool cache : {false, true}) {
    start_call(FE_TONEAREST, log, cache);
    NormalCholesky factor(2, starts, rows, signs, {}, false, false, 0,
        NormalCholeskyKernel::cholmod_supernodal_aat, map);
    for (double d : {1., 2., .5}) {
      start_call(FE_TONEAREST, log, cache);
      require(factor.factor(std::array{d, -1.0}), "边界对角分解失败");
      for (const auto mode : rounds) {
        for (const auto sign : {1., -1.}) {
          const auto probe = [&](long double raw, bool prefix, double scale, bool scaled) {
            start_call(mode, log, cache);
            const std::array<double, 3> rhs{1., -7., prefix ? -3. : static_cast<double>(raw)};
            const std::array<long double, 3> extra{1.L, -7.L, raw};
            const std::array<double, 2> scales{scale, 1.};
            const NormalSolveInput input{rhs, std::span(extra).first(prefix ? 3 : 0),
                std::span(scales).first(scaled ? 2 : 0)};
            // 严格浮点夹具独立重建四个转换点，单独记录第一个拒绝点。
            int stage = 0;
            auto narrow = [&](long double x, int site, bool reject_zero) {
              volatile long double operand = x;
              double result = static_cast<double>(operand);
              if (!std::isfinite(x) || !std::isfinite(result) || (reject_zero && result == 0))
                stage = site;
              if (std::isfinite(x) && std::abs(x) > huge && std::abs(result) == huge)
                ++saturations;
              return result;
            };
            double expected = narrow(prefix ? raw : rhs[2], 1, false);
            if (!stage && scaled)
              expected = narrow(static_cast<long double>(expected) * scale, 2, expected != 0);
            if (!stage)
              expected = narrow(static_cast<long double>(expected) / d, 3, expected != 0);
            if (!stage && scaled)
              expected = narrow(static_cast<long double>(expected) * scale, 4, expected != 0);
            ++outcomes[stage];
            ++total;
            const std::vector<double> initial{17., -0., 23.};
            auto output = initial;
            std::vector<Observer> trace;
            start_call(mode, log, cache);
            const bool ok = factor.solve_into(input, output, [&] { trace.push_back(read_state(output)); });
            const auto end = read_state(output);
            require(ok == (stage == 0) && !trace.empty() && end.mode == mode, "对角边界预期成败或舍入模式错误");
            require(std::bit_cast<std::uint64_t>(output[1]) == std::bit_cast<std::uint64_t>(-0.),
                "未映射位置被覆盖");
            if (ok) {
              require(output[0] == -1. && std::bit_cast<std::uint64_t>(expected) ==
                  std::bit_cast<std::uint64_t>(output[2]), "边界计算与预期输出位型不一致");
              if (expected == 0 && std::signbit(expected)) ++signed_zeros;
            } else if (stage <= 2) {
              require(same_bits(output, initial), "输入拒绝前已修改输出");
            } else {
              require(output[0] == -1., "写拒绝前未提交对偶输出");
            }
            record(total); record(stage); record(ok); record(trace.size());
            for (const auto& point : trace) emit(point);
            emit(end);
            for (std::size_t stop = 1; stop <= trace.size(); ++stop) {
              output = initial;
              std::size_t seen = 0;
              bool interrupted = false;
              start_call(mode, log, cache);
              try {
                factor.solve_into(input, output, [&] {
                  require_same(trace.at(seen), read_state(output));
                  if (++seen == stop) throw Interrupted{};
                });
              } catch (const Interrupted&) {
                interrupted = true;
              }
              require(interrupted && seen == stop, "边界预算异常未按指定位置传播");
              require_same(trace.at(stop - 1), read_state(output));
              emit(read_state(output));
              output = initial;
              seen = 0;
              start_call(mode, log, cache);
              const bool retry = factor.solve_into(input, output, [&] {
                require_same(trace.at(seen++), read_state(output));
              });
              require(retry == ok && seen == trace.size(), "边界重试成败或预算数有变化");
              require_same(end, read_state(output));
              ++interrupts;
            }
          };
          for (long double x : {0.L, L::denorm_min(), static_cast<long double>(tiny) / 2,
                   1.5L * tiny, 1.L + 0x1p-53L, static_cast<long double>(huge),
                   std::nextafter(static_cast<long double>(huge), L::infinity()), 2.L * huge,
                   L::max(), L::infinity(), L::quiet_NaN()})
            probe(sign * x, true, 1., false);
          for (double x : {0., tiny, 2. * tiny, D::min(), std::nextafter(D::min(), 0.),
                   1., huge / 2, huge, D::infinity(), D::quiet_NaN()}) {
            probe(sign * x, false, 1., false);
            for (double s : {0., -0., .5, 2., -1., D::infinity(), D::quiet_NaN()})
              probe(sign * x, false, s, true);
          }
        }
      }
    }
  }
  require(std::ranges::all_of(outcomes, [](auto n) { return n != 0; }) && saturations && signed_zeros,
      "缺少边界覆盖");
  std::cout << "boundary_cases=" << total << " passed=" << outcomes[0] << " read_reject=" << outcomes[1]
            << " read_scale_reject=" << outcomes[2] << " write_reject=" << outcomes[3]
            << " write_scale_reject=" << outcomes[4] << " negative_zero=" << signed_zeros
            << " saturated_conversions=" << saturations << " cuts_and_retries=" << interrupts << '\n';
}

void check_geometry() {
  std::size_t remaining = 256, empty = 0, safe = 0, exact = 0, cross = 0, multiple = 0;
  for (int pass = 0; pass < 2; ++pass) {
    for (Index col = 0; col < primal_count; ++col) {
      if (--remaining == 0) remaining = 256;
      const auto count = col == primal_count - 1 ? std::size_t{0} : logical_rows(col).size();
      empty += count == 0;
      safe += count != 0 && count < remaining;
      exact += count == remaining;
      cross += count > remaining;
      multiple += count >= remaining + 256;
      remaining = (remaining - 1 + 256 - count % 256) % 256 + 1;
    }
  }
  require(empty && safe && exact && cross, "夹具必须命中空列、未触边、恰好和跨越事件边界");
  record(empty); record(safe); record(exact); record(cross); record(multiple);
  std::cout << "empty_columns=" << empty << " free_whole_columns=" << safe
            << " exact_boundary=" << exact << " cross_boundary=" << cross
            << " multiple_callback_columns=" << multiple << '\n';
}

}  // 命名空间

extern "C" int solver_cholmod_aat_numeric(cholmod_sparse*, cholmod_sparse*, double[2],
    cholmod_factor*, cholmod_common*, const std::uint32_t*);

extern "C" int r278_fixture_amd_l_order(Index n, const Index* starts, const Index* rows, Index* permutation,
    double* options, double* info) {
  const auto result = amd_l_order(n, starts, rows, permutation, options, info);
  if (!capture_structure) return result;
  require((result == AMD_OK || result == AMD_OK_BUT_JUMBLED) && n == dual_count, "夹具未取得 AMD 排列");
  for (Index physical = 0; physical < n; ++physical) inverse[permutation[physical]] = physical;
  const auto first = logical_rows(0);
  if constexpr (!wide) {
    require(!std::ranges::is_sorted(first, {}, [](Index row) { return inverse[row]; }),
        "夹具要求 AMD 改变至少一列的原始条目相对顺序");
  }
  record_indices({starts, static_cast<std::size_t>(n + 1)});
  record_indices({rows, static_cast<std::size_t>(starts[n])});
  record_indices({permutation, static_cast<std::size_t>(n)});
  ++permutation_checks;
  return result;
}

extern "C" int r278_fixture_cholmod_aat_numeric(cholmod_sparse* matrix, cholmod_sparse* transpose, double beta[2],
    cholmod_factor* factor, cholmod_common* common, const std::uint32_t* source_slots) {
  if (!capture_structure) return solver_cholmod_aat_numeric(matrix, transpose, beta, factor, common, source_slots);
  const auto capture = [](cholmod_sparse* sparse) {
    const auto* starts = static_cast<const Index*>(sparse->p);
    const auto* rows = static_cast<const Index*>(sparse->i);
    const auto length = static_cast<std::size_t>(starts[sparse->ncol]);
    require(sparse->itype == CHOLMOD_LONG && sparse->xtype == CHOLMOD_REAL && sparse->sorted && sparse->packed,
        "夹具需要升序、已打包的 CHOLMOD 长索引双精度 CSC");
    record(sparse->nrow); record(sparse->ncol); record(sparse->nzmax);
    record_indices({starts, sparse->ncol + 1});
    record_indices({rows, length});
    return length;
  };
  require(matrix->nrow == dual_count && matrix->ncol == dimension, "矩形因子维度错误");
  const auto* starts = static_cast<const Index*>(matrix->p);
  const auto* rows = static_cast<const Index*>(matrix->i);
  for (Index column = 0; column < primal_count - 1; ++column) {
    auto expected = logical_rows(column);
    for (auto& row : expected) row = inverse[row];
    std::ranges::sort(expected);
    require(std::ranges::equal(expected, std::span<const Index>(rows + starts[column],
        static_cast<std::size_t>(starts[column + 1] - starts[column]))), "矩形列的坐标或物理顺序错误");
  }
  require(starts[primal_count] == starts[primal_count - 1], "孤立原始列应为空");
  for (Index row = 0; row < dual_count; ++row) {
    const auto column = primal_count + row;
    require(starts[column + 1] - starts[column] == 1 && rows[starts[column]] == inverse[row],
        "矩形对偶对角应使用同一 AMD 排列");
  }
  const auto entries = capture(matrix);
  record_reals({static_cast<const double*>(matrix->x), entries});
  require(capture(transpose) == entries, "转置应含相同的非零项数");
  for (std::size_t i = 0; i < entries; ++i) record(source_slots[i]);
  ++factor_patterns;
  return solver_cholmod_aat_numeric(matrix, transpose, beta, factor, common, source_slots);
}

int main(int argc, char** argv) {
  try {
    require(argc == 2, "用法：fixture <逐位比较账本路径>");
    ledger.open(argv[1], std::ios::binary | std::ios::trunc);
    require(ledger.good(), "无法写入逐位比较账本");
    const TestData data;
    check_geometry();
    coupled::Log log;
    const coupled::Scope scope(&log);
    for (const bool cache : {false, true}) {
      if (wide && !cache) continue;
      start_call(FE_TONEAREST, log, cache);
      std::size_t constructor_calls = 0, factor_calls = 0, inspect_calls = 0;
      const auto factor = data.build([&] { ++constructor_calls; });
      require(factor->factor(data.coefficients, [&] { ++factor_calls; }), "建立 AAT 因子失败");
      const auto structure = factor->inspect_aat_structure([&] { ++inspect_calls; });
      require(structure.has_value(), "结构报告缺失");
      const auto& detail = structure->sharing;
      const auto refinement = factor->refinement_statistics();
      require(factor->factor_dimension() == dual_count && factor->factor_nonzeros() > 0 &&
          static_cast<std::uint64_t>(factor->factor_nonzeros()) == structure->xsize, "因子结构报告不一致");
      record(constructor_calls); record(factor_calls); record(inspect_calls);
      record(factor->factor_dimension()); record(factor->factor_nonzeros()); record(factor->regularized_pivots());
      record(refinement.residual_products); record(refinement.refinement_steps); record(refinement.refinement_acceptances);
      record(structure->xsize); record(static_cast<std::uint64_t>(detail.status));
      record(detail.counts_complete); record(detail.bytes_complete);
      for (const auto field : {detail.nrow, detail.ncol, detail.p, detail.t, detail.u, detail.s, detail.groups,
          detail.shareable_groups, detail.max_group_length, detail.flat_bytes, detail.shared_bytes,
          detail.shared_peak_bytes, detail.row_map_bytes}) record(field);
      std::cout << "cache=" << cache << " amd_inverse=";
      for (std::size_t row = 0; row < std::min<std::size_t>(inverse.size(), 9); ++row)
        std::cout << inverse[row] << ' ';
      std::cout << "constructor=" << constructor_calls << " factor=" << factor_calls << " inspect=" << inspect_calls
                << " xsize=" << structure->xsize << '\n';
      for (const bool mapped : {false, true}) {
        std::vector<double> nearest;
        std::size_t changed_rounds = 0;
        for (std::size_t mode = 0; mode <= rounds.size(); ++mode) {
          auto result = exercise(*factor, data, log, cache, mapped, mode);
          if (mode == 0) nearest = result;
          else if (!same_bits(result, nearest)) ++changed_rounds;
        }
        require(changed_rounds > 0, "不同舍入模式未改变任一完整结果");
      }
      exercise_invalid(*factor, data, log, cache);
    }
    const std::size_t expected_geometry = wide ? 1 : 2;
    require(permutation_checks == expected_geometry && factor_patterns == expected_geometry,
        "未取得预期实际 AMD 排列和矩形 CSC");
    if (!wide) {
      exercise_generic(log);
      exercise_boundaries(log);
    }
    ledger.close();
    require(ledger.good(), "逐位比较账本输出失败");
    std::cout << "cases=" << cases << " budget_cuts=" << cuts << " partial_cuts=" << partial_cuts
              << " successful_retries=" << retries << " halfway_inputs=" << data.halfway_inputs
              << " permutations=" << permutation_checks << " factor_patterns=" << factor_patterns << '\n';
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
