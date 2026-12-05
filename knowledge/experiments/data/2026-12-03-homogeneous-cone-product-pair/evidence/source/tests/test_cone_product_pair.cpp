#include "solver/detail/cone_product_pair.hpp"

#include <bit>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {

using Indices = std::vector<std::int64_t>;
using Values = std::vector<double>;

void require(bool condition, const char* failure) {
  if (!condition) throw std::runtime_error(failure);
}

void require_same_bits(const Values& actual, const Values& expected) {
  require(actual.size() == expected.size(), "乘积维数不同");
  for (std::size_t k = 0; k < expected.size(); ++k) {
    require(std::bit_cast<std::uint64_t>(actual[k]) == std::bit_cast<std::uint64_t>(expected[k]),
            "乘积结果逐位比较失败");
  }
}

void check(const Indices& starts, const Indices& rows, const Values& values,
           const Values& x, const Values& z, Values& ax, Values& atz) {
  Values expected_ax(z.size(), 0.0), expected_atz(x.size(), 0.0);
  for (std::size_t col = 0; col < x.size(); ++col) {
    for (auto k = starts[col]; k < starts[col + 1]; ++k) {
      const auto entry = static_cast<std::size_t>(k);
      expected_ax[static_cast<std::size_t>(rows[entry])] += values[entry] * x[col];
    }
  }
  for (std::size_t col = 0; col < x.size(); ++col) {
    for (auto k = starts[col]; k < starts[col + 1]; ++k) {
      const auto entry = static_cast<std::size_t>(k);
      expected_atz[col] += values[entry] * z[static_cast<std::size_t>(rows[entry])];
    }
  }
  solver::detail::cone_product_pair(starts, rows, values, x, z, ax, atz, [] {});
  require_same_bits(ax, expected_ax);
  require_same_bits(atz, expected_atz);
}

void check_budget() {
  const Indices empty_columns(8194, 0);
  const Values zero_x(8193, 0.0);
  Values ax, atz;
  std::size_t checks = 0;
  solver::detail::cone_product_pair(empty_columns, {}, {}, zero_x, {}, ax, atz, [&] { ++checks; });
  require(checks == 3, "长列序列应在 0、4096 和 8192 列检查预算");

  const Indices starts{0, 8193}, rows(8193, 0);
  const Values values(8193, 1.0), x{-2.0}, z{4.0};
  checks = 0;
  solver::detail::cone_product_pair(starts, rows, values, x, z, ax, atz, [&] { ++checks; });
  require(checks == 3, "长列应在入口和两次 4096 项分块检查预算");
  require_same_bits(ax, {-16386.0});
  require_same_bits(atz, {32772.0});

  struct Expired {};
  checks = 0;
  bool caught = false;
  try {
    solver::detail::cone_product_pair(starts, rows, values, x, z, ax, atz, [&] {
      if (++checks == 2) throw Expired{};
    });
  } catch (const Expired&) {
    caught = true;
  }
  require(caught && checks == 2, "预算异常应立即原样传播");
}

}  // 匿名命名空间

int main() {
  try {
    Values ax(8, -1.0), atz(10, 1.0);
    const double tiny = std::numeric_limits<double>::denorm_min();
    const double largest = std::numeric_limits<double>::max();
    const double wide = std::ldexp(1.0, 55);
    check({0, 6, 6, 10, 13}, {2, 0, 2, 0, 2, 3, 1, 1, 0, 2, 0, 3, 3},
          {wide, -0.0, 1.0, tiny, -wide, -tiny, -3.0, 3.0, 4.0, -0.0, 7.0, -0.0, tiny},
          {1.0, 2.0, -0.0, -0.5}, {-0.0, 2.0, 1.0, -0.0, 6.0}, ax, atz);
    check({0, 1, 2, 5}, {0, 0, 0, 1, 1}, {largest, -largest, tiny, largest, -0.0},
          {2.0, 2.0, 0.5}, {2.0, -2.0}, ax, atz);
    check({0}, {}, {}, {}, {1.0, -0.0, 3.0}, ax, atz);
    check({0, 0, 0}, {}, {}, {-0.0, 1.0}, {}, ax, atz);
    check({0}, {}, {}, {}, {}, ax, atz);
    check_budget();
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
  return 0;
}
