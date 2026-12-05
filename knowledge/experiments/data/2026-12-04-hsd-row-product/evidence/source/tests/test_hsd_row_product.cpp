#include "../src/ipm.cpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iostream>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

namespace {
namespace hsd = solver::detail;
namespace row_product = hsd::hsd_row_product;

struct Fixture {
  std::vector<std::int64_t> starts, rows;
  std::vector<double> values, costs, bounds, slack, dual;
  std::vector<bool> inequality;
  double tau = 2, kappa = 8;

  auto scaling() const {
    return hsd::make_ipm_homogeneous_scaling(costs.size(), inequality, slack, dual, tau, kappa);
  }

  auto row_storage(const std::function<void()>& budget = {}) const {
    return row_product::make(bounds.size(), starts, rows, values, budget);
  }

  template<class Scalar>
  void multiply(const hsd::IpmHomogeneousScaling& diagonal, std::span<const Scalar> direction,
      std::vector<long double>& output, const row_product::Storage* storage,
      const std::function<void()>& budget = {}) const {
    solver::v94_hsd_product(diagonal, starts, rows, values, costs, bounds, slack, dual, tau, kappa,
        direction, output, budget, storage);
  }
};

void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

bool same_values(const std::vector<long double>& left, const std::vector<long double>& right) {
  return std::ranges::equal(left, right, [](long double a, long double b) {
    return std::isfinite(a) && a == b && std::signbit(a) == std::signbit(b);
  });
}

template<class Scalar>
void verify_small(const Fixture& fixture, const row_product::Storage& storage) {
  const auto diagonal = fixture.scaling();
  const std::vector<Scalar> direction{1, 1, 0, 2, -3, 0.25, 4, -0.0, 0.25, -0.5, 1, -4};
  // 第一行大项相消前应已经加入边界项；空行和显式零行保留负零。
  const std::vector<long double> expected{2, -0.5L, -1, 2.25L, -2, 1.5L, -0.0L, -0.0L,
      -6.125L, 4.125L, -0.875L, 0};
  std::vector<long double> original, candidate;
  fixture.multiply(diagonal, std::span(direction), original, nullptr);
  fixture.multiply(diagonal, std::span(direction), candidate, &storage);
  require(same_values(original, expected), "原五块算子结果与独立解析值不符");
  require(same_values(candidate, expected), "按行累加改变了五块结果、重复槽顺序或零符号");
}

void verify_small_fixture() {
  const double large = std::ldexp(1.0, std::numeric_limits<long double>::digits + 4);
  const Fixture fixture{{0, 5, 8, 11}, {2, 0, 1, 0, 0, 0, 2, 2, 1, 0, 3},
      {3, large, -0.0, -large, 1, 1, -2, 4, 2, 0.5, -0.0},
      {2, -3, 4}, {-1, 2, 3, 0, 0}, {4, 0, 2, 0, 0}, {1, -3, 8, 0, 0},
      {true, false, true, false, false}};
  const auto storage = fixture.row_storage();
  require(storage.has_value(), "有效混合矩阵未构造行存储");
  const std::vector<std::uint32_t> starts{0, 5, 7, 10, 11, 11};
  const std::vector<std::uint32_t> columns{0, 0, 0, 1, 2, 0, 2, 0, 1, 1, 2};
  const std::vector<long double> values{large, -large, 1, 1, 0.5L, -0.0L, 2, 3, -2, 4, -0.0L};
  require(storage->starts == starts && storage->columns == columns &&
      same_values(std::vector<long double>(storage->values.begin(), storage->values.end()), values),
      "按行存储未保留原列顺序、列内重复槽和值符号");
  verify_small<double>(fixture, *storage);
  verify_small<long double>(fixture, *storage);

  if (std::numeric_limits<long double>::max_exponent > 1102) {
    const long double wide = std::ldexp(1.0L, 1100);
    const std::vector<long double> direction{1, 1, wide, 2, -3, 0.25, 4, -0.0, 0.25, -0.5, 1, -4};
    const auto diagonal = fixture.scaling();
    std::vector<long double> original, candidate;
    fixture.multiply(diagonal, std::span(direction), original, nullptr);
    fixture.multiply(diagonal, std::span(direction), candidate, &*storage);
    require(same_values(original, candidate) && candidate[3] == wide / 2 && candidate[4] == 2 * wide,
        "按行计算不可窄化超出 double 的有限物理方向");
  }
}

struct BudgetStop { std::size_t index; };

template<class Scalar>
std::size_t verify_product_prefixes(const Fixture& fixture, const row_product::Storage& storage) {
  const auto diagonal = fixture.scaling();
  const std::vector<Scalar> direction{1, 2, 1, -1, 0.25, 1, -4};
  std::vector<long double> original, candidate;
  std::size_t original_checks = 0;
  fixture.multiply(diagonal, std::span(direction), original, nullptr, [&] { ++original_checks; });
  std::vector<std::vector<long double>> prefixes;
  fixture.multiply(diagonal, std::span(direction), candidate, &storage, [&] { prefixes.push_back(candidate); });

  const std::vector<long double> expected{0.125L, -0.5L, 4.375L, -2, -5.5L, 2.125L, 0};
  require(same_values(original, expected) && same_values(candidate, expected),
      "长行的五块结果与独立解析值不符");
  require(original_checks > 16 && prefixes.size() > original_checks,
      "真实长行未覆盖稀疏列循环及额外的行循环预算检查");

  for (std::size_t cutoff = 1; cutoff <= prefixes.size(); ++cutoff) {
    std::vector<long double> interrupted;
    std::size_t calls = 0;
    bool stopped = false;
    try {
      fixture.multiply(diagonal, std::span(direction), interrupted, &storage, [&] {
        if (++calls == cutoff) throw BudgetStop{calls};
      });
    } catch (const BudgetStop& stop) {
      stopped = true;
      require(stop.index == cutoff && calls == cutoff && same_values(interrupted, prefixes[cutoff - 1]),
          "按行乘积预算异常或当时的部分结果发生变化");
    }
    require(stopped, "按行乘积在预算回调中断后仍继续返回");
  }
  return prefixes.size();
}

std::size_t verify_long_row() {
  constexpr std::size_t paired = 8192;
  Fixture fixture{{0, paired + 1, paired + 2}, {}, {}, {0, -1}, {-3, 2}, {4, 0}, {1, -1},
      {true, false}};
  fixture.rows.assign(paired + 2, 0);
  fixture.values.reserve(paired + 2);
  for (std::size_t i = 0; i < paired; ++i) fixture.values.push_back(i % 2 == 0 ? 0.125 : -0.125);
  fixture.values.push_back(0.125);
  fixture.values.push_back(0.5);
  std::size_t checks = 0;
  const auto storage = fixture.row_storage([&] { ++checks; });
  require(storage.has_value() && storage->starts[1] == fixture.values.size(),
      "超长单行须保留每个槽");

  for (std::size_t cutoff = 1; cutoff <= checks; ++cutoff) {
    bool stopped = false;
    std::size_t calls = 0;
    try {
      fixture.row_storage([&] {
        if (++calls == cutoff) throw BudgetStop{calls};
      });
    } catch (const BudgetStop& stop) {
      stopped = true;
      require(stop.index == cutoff && calls == cutoff, "构造行存储未原样传播预算异常");
    }
    require(stopped, "构造行存储在预算中断后仍发布结果");
  }

  hsd::ipm_coupled_state::Log log;
  log.enabled = true;
  const hsd::ipm_coupled_state::Scope scope(&log);
  return checks + verify_product_prefixes<double>(fixture, *storage) +
      verify_product_prefixes<long double>(fixture, *storage);
}

}  // 匿名命名空间

int main() {
  try {
    verify_small_fixture();
    const auto prefixes = verify_long_row();
    std::cout << "通过齐次 Newton 行乘积检查，验证预算前缀 " << prefixes << " 个。\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
