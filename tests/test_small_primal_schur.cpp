#include "solver/detail/small_primal_schur.hpp"
#include "solver/detail/small_primal_schur_live.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <cstdio>
#include <memory>
#include <string>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

#if defined(_WIN32)
#include <io.h>
#else
#include <unistd.h>
#endif

namespace {

using solver::detail::SmallPrimalSchur;
using Index = SmallPrimalSchur::Index;
using D = std::vector<double>;
using W = std::vector<long double>;

void require(bool passed, const char* detail) {
  if (!passed) throw std::runtime_error(detail);
}

bool bits_equal(const D& a, const D& b) {
  return a.size() == b.size() && std::equal(a.begin(), a.end(), b.begin(), [](double x, double y) {
    return std::bit_cast<std::uint64_t>(x) == std::bit_cast<std::uint64_t>(y);
  });
}

struct Random {
  std::uint32_t seed = 967832027;
  unsigned next() { seed = seed * 1664525u + 1013904223u; return seed >> 8; }
};

struct Entry {
  Index row;
  double value;
};

struct Matrix {
  Matrix(std::size_t primal_count, std::size_t dual_count, Random& random)
      : signs(primal_count + dual_count), entries(signs.size()), primal(primal_count), dual(dual_count) {
    std::vector<Index> order(signs.size());
    std::iota(order.begin(), order.end(), 0);
    for (std::size_t i = order.size(); i > 1; --i) std::swap(order[i - 1], order[random.next() % i]);
    std::copy_n(order.begin(), primal_count, primal.begin());
    std::copy(order.begin() + static_cast<std::ptrdiff_t>(primal_count), order.end(), dual.begin());
    for (const auto slot : primal) signs[slot] = 1;
    for (const auto slot : dual) signs[slot] = -1;
    for (std::size_t i = 0; i < entries.size(); ++i)
      entries[i].push_back({static_cast<Index>(i), signs[i] * (2.0 + static_cast<double>(random.next() % 11) / 8)});
  }

  void connect(std::size_t column, std::size_t row, double value) {
    const auto p = primal[column], d = dual[row];
    entries[std::max(p, d)].push_back({std::min(p, d), value});
  }

  void finish() {
    for (auto& column : entries) {
      std::sort(column.begin(), column.end(), [](Entry a, Entry b) { return a.row < b.row; });
      for (const auto entry : column) {
        rows.push_back(entry.row);
        values.push_back(entry.value);
      }
      starts.push_back(static_cast<Index>(rows.size()));
    }
  }

  void check_structure(const SmallPrimalSchur& kernel) const {
    std::vector<Index> degree(signs.size()), row_degree(signs.size());
    for_each_entry([&](std::size_t row, std::size_t col, std::size_t pos) {
      if (row != col) ++degree[signs[col] > 0 ? col : row];
      static_cast<void>(pos);
    });
    const auto long_count = std::count_if(degree.begin(), degree.end(), [](Index n) { return n >= 2; });
    for_each_entry([&](std::size_t row, std::size_t col, std::size_t pos) {
      if (row != col && degree[signs[col] > 0 ? col : row] >= 2) ++row_degree[signs[col] < 0 ? col : row];
      static_cast<void>(pos);
    });
    const auto pairs = std::accumulate(row_degree.begin(), row_degree.end(), Index{}, [](Index sum, Index count) {
      return sum + count * (count + 1) / 2;
    });
    require(kernel.long_columns() == long_count && kernel.dimension() == long_count &&
            kernel.short_columns() == static_cast<Index>(primal.size()) - long_count &&
            kernel.retained_rows() == static_cast<Index>(dual.size()) && kernel.assembly_pairs() == pairs,
            "结构映射、消元列和精确行配对计数不符");
  }

  D product(const D& numeric, const D& x) const {
    W result(signs.size());
    for_each_entry([&](std::size_t row, std::size_t col, std::size_t pos) {
      result[row] += static_cast<long double>(numeric[pos]) * x[col];
      if (row != col) result[col] += static_cast<long double>(numeric[pos]) * x[row];
    });
    return D(result.begin(), result.end());
  }

  W dense_reference(const D& numeric, const D& rhs) const {
    const auto n = signs.size();
    std::vector<W> augmented(n, W(n + 1));
    for_each_entry([&](std::size_t row, std::size_t col, std::size_t pos) {
      augmented[row][col] = augmented[col][row] = numeric[pos];
    });
    for (std::size_t i = 0; i < n; ++i) augmented[i][n] = rhs[i];
    for (std::size_t j = 0; j < n; ++j) {
      auto pivot = j;
      for (std::size_t i = j + 1; i < n; ++i)
        if (std::abs(augmented[i][j]) > std::abs(augmented[pivot][j])) pivot = i;
      require(augmented[pivot][j] != 0, "独立选主元消去遇到奇异样例");
      std::swap(augmented[pivot], augmented[j]);
      for (std::size_t i = j + 1; i < n; ++i) {
        const auto multiplier = augmented[i][j] / augmented[j][j];
        for (std::size_t col = j + 1; col <= n; ++col)
          augmented[i][col] -= multiplier * augmented[j][col];
      }
    }
    W answer(n);
    for (std::size_t i = n; i > 0;) {
      --i;
      long double current = augmented[i][n];
      for (std::size_t j = i + 1; j < n; ++j) current -= augmented[i][j] * answer[j];
      answer[i] = current / augmented[i][i];
    }
    return answer;
  }

  std::unique_ptr<SmallPrimalSchur> create(const SmallPrimalSchur::Budget& budget = {}) const {
    return SmallPrimalSchur::create(signs.size(), starts, rows, signs, budget);
  }

  template<class Action>
  void for_each_entry(const Action& action) const {
    for (std::size_t col = 0; col < signs.size(); ++col)
      for (auto cursor = starts[col]; cursor < starts[col + 1]; ++cursor)
        action(static_cast<std::size_t>(rows[cursor]), col, static_cast<std::size_t>(cursor));
  }

  std::vector<Index> starts{0}, rows;
  std::vector<std::int8_t> signs;
  std::vector<std::vector<Entry>> entries;
  std::vector<Index> primal, dual;
  D values;
};

void verify_answer(const Matrix& m, const D& numeric, const D& rhs, const D& answer, const W& expected) {
  require(answer.size() == expected.size(), "回代长度错误");
  const auto product = m.product(numeric, answer);
  for (std::size_t i = 0; i < answer.size(); ++i) {
    require(std::abs(answer[i] - expected[i]) <= 2e-12L * std::max(1.0L, std::abs(expected[i])),
            "小原始 Schur 方向不同于独立解析或稠密选主元对照");
    require(std::abs(product[i] - rhs[i]) <= 2e-12 * std::max(1.0, std::abs(rhs[i])),
            "完整原始坐标 KKT 残差失败");
  }
}

std::size_t dense_models() {
  Random random;
  for (std::size_t sample = 0; sample < 1024; ++sample) {
    Matrix m(random.next() % 13, random.next() % 15, random);
    for (std::size_t c = 0; c < m.primal.size(); ++c) {
      if (c % 6 == 0) continue;
      for (std::size_t r = 0; r < m.dual.size(); ++r) {
        if (c % 6 == 1 ? r == 0 : random.next() % 3 == 0)
          m.connect(c, r, static_cast<double>(static_cast<int>(random.next() % 19) - 9) / 16);
      }
    }
    m.finish();
    auto kernel = m.create();
    require(kernel != nullptr, "小样例不应越过工作预算");
    m.check_structure(*kernel);
    D epoch = m.values;
    for (int its = 0; its < 3; ++its) {
      m.for_each_entry([&](std::size_t row, std::size_t col, std::size_t pos) {
        if (row == col) epoch[pos] = m.values[pos] * (1.0 + its / 8.0);
        else epoch[pos] = (its == 1 ? -m.values[pos] : m.values[pos]) + (its == 2 ? 0.125 : 0);
      });
      require(kernel->factor(epoch), "重复原始 Schur 因子化失败");
      const auto k = kernel->dimension();
      require(kernel->stored_nonzeros() == k * (k + 1) / 2 && kernel->regularized_pivots() == 0,
              "报告的三角因子储存与零主元修改不符");
      for (int probe = 0; probe < 2; ++probe) {
        D rhs(m.signs.size());
        for (auto& element : rhs) element = static_cast<double>(static_cast<int>(random.next() % 31) - 15) / 4;
        auto answer = rhs;
        require(kernel->solve(answer), "小样例回代失败");
        verify_answer(m, epoch, rhs, answer, m.dense_reference(epoch, rhs));
      }
    }
  }
  return 1024;
}

void actual_geometry() {
  Random random;
  Matrix model(13'525, 3'000, random);
  for (std::size_t c = 0; c < model.primal.size(); ++c) {
    if (c < 25) {
      for (std::size_t row = 0; row < model.dual.size(); ++row)
        model.connect(c, row, static_cast<double>(static_cast<int>((row * 13 + c * 7) % 23) - 11) / 128);
    } else if (c % 12 != 0) {
      model.connect(c, random.next() % model.dual.size(), 0.0625);
    }
  }
  model.finish();
  auto kernel = model.create();
  require(kernel != nullptr && kernel->dimension() == 25 && kernel->retained_rows() == 3'000 &&
          kernel->short_columns() == 13'500 && kernel->assembly_pairs() == 975'000 &&
          kernel->stored_nonzeros() == 0, "3000×25 合成结构预检错误");
  model.check_structure(*kernel);
  D point(model.signs.size());
  for (auto& element : point) element = static_cast<double>(static_cast<int>(random.next() % 31) - 15) / 16;
  auto numeric = model.values;
  for (int generation = 0; generation < 3; ++generation) {
    const auto rhs = model.product(numeric, point);
    auto answer = rhs;
    require(kernel->factor(numeric) && kernel->solve(answer) && kernel->stored_nonzeros() == 325,
            "3000×25 合成结构未成功分解并回代");
    verify_answer(model, numeric, rhs, answer, W(point.begin(), point.end()));
    for (auto& value : numeric) value *= 1.5;
  }
}

void work_limits() {
  Random random;
  for (const auto& [long_count, dual_count, eligible] : std::vector<std::tuple<std::size_t, std::size_t, bool>>{
         {199, 6, true}, {199, 7, false}, {201, 2, false}}) {
    Matrix model(long_count, dual_count, random);
    for (std::size_t c = 0; c < long_count; ++c)
      for (std::size_t row = 0; row < dual_count; ++row) model.connect(c, row, 1);
    model.finish();
    const auto kernel = model.create();
    require(static_cast<bool>(kernel) == eligible, "精确行配对加立方预算边界错误");
    if (kernel) require(kernel->assembly_pairs() + Index(long_count * long_count * long_count) == 7'999'999,
                        "预算相邻夹具必须达到精确工作计数");
  }
}

struct Stop {};

template<class Action>
std::size_t callback_count(const Action& action) {
  std::size_t count = 0;
  action([&] { ++count; });
  return count;
}

template<class Action>
void cancel(const Action& action, std::size_t cutoff) {
  std::size_t calls = 0;
  try {
    action([&] { if (++calls == cutoff) throw Stop{}; });
  } catch (const Stop&) {
    require(calls == cutoff, "预算异常传播与触发位置不符");
    return;
  }
  throw std::runtime_error("预算异常未原样传播");
}

std::size_t mixed_budget() {
  Random random;
  Matrix model(6, 6, random);
  for (std::size_t c = 0; c < 3; ++c)
    for (std::size_t row = 2; row < 6; ++row)
      model.connect(c, row, (static_cast<int>(c * row % 5) - 2) / 4.0);
  model.connect(5, 5, -0.25);
  model.finish();
  auto kernel = model.create();
  const auto factor = model.values;
  auto different = factor;
  for (auto& value : different) value *= 2;
  const D input(model.signs.size(), 1.5);
  const auto create_checks = callback_count([&](const auto& budget) { require(model.create(budget) != nullptr, "构造计数应成功"); });
  const auto factor_checks = callback_count([&](const auto& budget) { require(kernel->factor(factor, budget), "分解计数应成功"); });
  const auto solve_checks = callback_count([&](const auto& budget) {
    auto answer = input;
    require(kernel->solve(answer, budget), "回代计数应成功");
  });
  for (std::size_t cutoff = 1; cutoff <= create_checks; ++cutoff)
    cancel([&](const auto& budget) { model.create(budget); }, cutoff);
  for (std::size_t cutoff = 1; cutoff <= factor_checks; ++cutoff) {
    cancel([&](const auto& budget) { kernel->factor(different, budget); }, cutoff);
    auto output = input;
    require(!kernel->solve(output) && bits_equal(output, input) && kernel->stored_nonzeros() == 0,
            "分解中断后不能访问旧因子或半写输出");
    require(kernel->factor(factor) && kernel->solve(output), "分解中断后完整覆盖重试失败");
    verify_answer(model, factor, input, output, model.dense_reference(factor, input));
  }
  for (std::size_t cutoff = 1; cutoff <= solve_checks; ++cutoff) {
    auto output = input;
    cancel([&](const auto& budget) { kernel->solve(output, budget); }, cutoff);
    require(bits_equal(output, input) && kernel->stored_nonzeros() > 0 && kernel->solve(output),
            "回代中断必须保持原右端和有效因子");
    verify_answer(model, factor, input, output, model.dense_reference(factor, input));
  }
  return create_checks + factor_checks + solve_checks;
}

void invalid_and_extended_range() {
  const std::vector<Index> starts{0, 1, 3}, rows{0, 0, 1};
  const std::vector<std::int8_t> signs{1, -1};
  auto kernel = SmallPrimalSchur::create(2, starts, rows, signs);
  const D good{3, 2, -4};
  require(kernel && kernel->factor(good), "无长列的单项消元必须有效");
  for (const D& invalid : {D{1}, D{0, 2, -4}, D{3, 2, +0.0},
                          D{3, std::numeric_limits<double>::quiet_NaN(), -4}}) {
    require(!kernel->factor(invalid) && kernel->stored_nonzeros() == 0, "必须拒绝异常数值因子");
    D rhs{5, -2};
    require(!kernel->solve(rhs) && bits_equal(rhs, {5, -2}) && kernel->factor(good),
            "异常分解曾复用旧因子或阻碍重试");
  }
  const D nonfinite{std::numeric_limits<double>::infinity(), -0.0};
  auto rhs = nonfinite;
  require(!kernel->solve(rhs) && bits_equal(rhs, nonfinite), "非有限右端必须无副作用拒绝");
  const auto invalid_structure = [](const std::vector<Index>& st, const std::vector<Index>& ro,
                                    const std::vector<std::int8_t>& si) {
    try { SmallPrimalSchur::create(2, st, ro, si); }
    catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("非法 CSC 或同符号非对角未拒绝");
  };
  invalid_structure({}, rows, signs);
  invalid_structure({0, 2, 3}, rows, signs);
  invalid_structure(starts, {0, -1, 1}, signs);
  invalid_structure(starts, {0, 1, 1}, signs);
  invalid_structure(starts, rows, {1, 1});
  invalid_structure(starts, rows, {0, -1});

  if constexpr (std::numeric_limits<long double>::max_exponent > 2000) {
    const double big = std::ldexp(1.0, 200), tiny = std::ldexp(1.0, -900);
    const D wide_short{tiny, big, -1};
    auto short_rhs = D{tiny, big};
    require(kernel->factor(wide_short) && kernel->solve(short_rhs) && short_rhs == D{1, 0},
            "第二 Schur 补的 D0 必须允许超过 double 上界");
    auto long_kernel = SmallPrimalSchur::create(3, std::vector<Index>{0, 1, 3, 5},
        std::vector<Index>{0, 0, 1, 0, 2}, std::vector<std::int8_t>{1, -1, -1});
    const D wide_long{3, std::ldexp(1.0, 900), -1, 2, -2};
    auto long_rhs = D{wide_long[1], -1, 0};
    require(long_kernel && long_kernel->factor(wide_long) && long_kernel->solve(long_rhs) &&
            long_rhs == D{0, 1, 0}, "长列的正定因子不应提前窄化至 double");
  }
  const auto only_primal = SmallPrimalSchur::create(1, std::vector<Index>{0, 1},
      std::vector<Index>{0}, std::vector<std::int8_t>{1});
  D huge{std::numeric_limits<double>::max()};
  const auto before = huge;
  require(only_primal && only_primal->factor(D{std::numeric_limits<double>::min()}) &&
          !only_primal->solve(huge) && bits_equal(huge, before), "回代溢出不得提交");
}


#if defined(_WIN32)
const auto descriptor = &_fileno;
const auto duplicate_descriptor = &_dup;
const auto replace_descriptor = &_dup2;
const auto close_descriptor = &_close;
#else
const auto descriptor = &fileno;
const auto duplicate_descriptor = &dup;
const auto replace_descriptor = &dup2;
const auto close_descriptor = &close;
#endif

class StderrCapture {
 public:
  StderrCapture() : stream_(std::tmpfile(), &std::fclose) {
    require(stream_ != nullptr, "无法创建诊断捕获临时流");
    require(std::fflush(stderr) == 0, "无法刷新诊断输出");
    saved_ = duplicate_descriptor(descriptor(stderr));
    require(saved_ >= 0, "无法复制诊断描述符");
    if (replace_descriptor(descriptor(stream_.get()), descriptor(stderr)) < 0) {
      close_descriptor(saved_);
      saved_ = -1;
      throw std::runtime_error("无法临时接管诊断描述符");
    }
  }
  ~StderrCapture() noexcept { restore(); }

  std::string finish() {
    restore();
    std::rewind(stream_.get());
    std::string result;
    char buffer[512];
    while (const auto count = std::fread(buffer, 1, sizeof(buffer), stream_.get())) {
      result.append(buffer, count);
    }
    require(!std::ferror(stream_.get()), "无法读取捕获的诊断输出");
    return result;
  }

 private:
  void restore() noexcept {
    if (saved_ < 0) return;
    std::fflush(stderr);
    replace_descriptor(saved_, descriptor(stderr));
    close_descriptor(saved_);
    saved_ = -1;
  }

  std::unique_ptr<FILE, decltype(&std::fclose)> stream_;
  int saved_ = -1;
};

void scope_contracts() {
  namespace live = solver::detail::small_primal_schur_live;
  struct ScopeInterrupted {};
  require(live::active == nullptr, "小型 Schur 作用域初始状态未清空");
  {
    StderrCapture capture;
    {
      live::Scope disabled(false, false);
      require(!live::enabled(), "默认关闭能力仍激活了候选");
    }
    {
      live::Scope disabled(true, false);
      require(live::enabled(), "显式开启未激活候选");
      auto* outer = live::active;
      outer->setups = 1;
      {
        live::Scope nested_disabled(false, true);
        require(!live::enabled(), "嵌套关闭未隔离上层状态");
      }
      require(live::active == outer, "嵌套关闭退出后未恢复上层状态");
      try {
        live::Scope nested(true, false);
        require(live::active != outer && live::enabled(), "嵌套作用域未独立保存计数");
        live::active->setups = 2;
        throw ScopeInterrupted{};
      } catch (const ScopeInterrupted&) {
        require(live::active == outer, "异常展开未恢复上层状态");
      }
    }
    {
      live::Scope no_setup(true, true);
      require(live::enabled(), "开启诊断改变了能力状态");
    }
    require(live::active == nullptr, "退出作用域未清空状态");
    require(capture.finish().empty(), "默认关闭、诊断关闭或无构造时产生了诊断");
  }
  {
    StderrCapture capture;
    {
      live::Scope outer(true, true);
      live::active->setups = 1;
      auto* parent = live::active;
      try {
        live::Scope nested(true, true);
        live::active->setups = 1;
        throw ScopeInterrupted{};
      } catch (const ScopeInterrupted&) {
        require(live::active == parent, "带诊断异常退出未恢复父作用域");
      }
    }
    const auto text = capture.finish();
    const std::string prefix = "SMALL_PRIMAL_SCHUR {\"schema\":1,";
    const auto second = text.find(prefix, prefix.size());
    require(text.starts_with(prefix) && second != std::string::npos &&
            text.find(prefix, second + prefix.size()) == std::string::npos,
            "独立作用域诊断未各输出一次");
    require(text.find("R175") == std::string::npos && live::active == nullptr,
            "正式诊断标签或线程状态不正确");
  }
}

}  // 命名空间

int main() {
  try {
    const auto models = dense_models();
    actual_geometry();
    work_limits();
    const auto callbacks = mixed_budget();
    invalid_and_extended_range();
    scope_contracts();
    std::cout << models << " 个独立稠密 KKT 对照（6144 个右端），3000×25 三代解析回归，"
              << callbacks << " 个实际预算前缀，结构预算边界、非法数值、扩展范围及作用域诊断门控通过\n";
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}

