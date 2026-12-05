#include "solver/detail/normal_cholesky.hpp"
#include "solver/detail/normal_compact_gram_state.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

namespace {

using solver::detail::NormalCholesky;
using solver::detail::NormalCholeskyKernel;
using solver::detail::NormalSolveInput;
using solver::detail::normal_compact_gram::RawValuesScope;
using solver::detail::normal_compact_gram::ScalingScope;

constexpr std::array<std::int8_t, 9> signs{1, -1, 1, -1, 1, 1, -1, 1, 1};
constexpr std::array<std::int64_t, 10> starts{0, 1, 3, 5, 8, 11, 12, 14, 15, 18};
constexpr std::array<std::int64_t, 18> rows{0, 0, 1, 1, 2, 0, 2, 3, 1, 3, 4, 5, 5, 6, 7, 1, 3, 8};
// 原始列 0、2、8 分别为同一方向、反向和同向重复；原始列 4 的支撑相同但数值不成比例。
// 原始列 5 只连接一个对偶坐标，原始列 7 与对偶坐标无连接。
constexpr std::array<double, 18> raw_values{
    2, 2, -5, -2, 4, -3, 3, -7, 2, 1, 3, 6, 4, -9, 8, 2, -3, 10};
constexpr std::array<double, 9> point{-1.5, 2, 1.25, -0.5, 2.5, -3, 4, -2.75, 0.75};

constexpr auto kernel = NormalCholeskyKernel::cholmod_supernodal_aat;

void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

void check_close(double actual, double expected, const char* message) {
  require(std::abs(actual - expected) <= 1e-11 * std::max(1.0, std::abs(expected)), message);
}

std::array<double, signs.size()> multiply(std::span<const double> values,
    std::span<const double> input) {
  std::array<long double, signs.size()> wide_rhs{};
  for (std::size_t col = 0; col < signs.size(); ++col) {
    for (auto entry = starts[col]; entry < starts[col + 1]; ++entry) {
      const auto pos = static_cast<std::size_t>(entry);
      const auto row = static_cast<std::size_t>(rows[pos]);
      wide_rhs[row] += static_cast<long double>(values[pos]) * input[col];
      if (row != col) wide_rhs[col] += static_cast<long double>(values[pos]) * input[row];
    }
  }
  std::array<double, signs.size()> rhs{};
  std::copy(wide_rhs.begin(), wide_rhs.end(), rhs.begin());
  return rhs;
}

void check_factor_and_solve(NormalCholesky& factor, std::span<const double> values,
    std::span<const double> scales) {
  const auto scale = [&](std::size_t i) { return scales.empty() ? 1.0 : scales[i]; };
  auto scaled_values = raw_values;
  for (std::size_t col = 0; col < signs.size(); ++col) {
    for (auto entry = starts[col]; entry < starts[col + 1]; ++entry) {
      const auto pos = static_cast<std::size_t>(entry);
      scaled_values[pos] = values[pos] * scale(col) * scale(static_cast<std::size_t>(rows[pos]));
    }
  }
  {
    const ScalingScope gram_scaling{scales};
    require(factor.factor(scaled_values), "矩形 AAT 应能反复分解变换后的 KKT");
  }

  const auto rhs = multiply(values, point);
  std::vector<double> direction(rhs.begin(), rhs.end());
  for (std::size_t i = 0; i < direction.size(); ++i) direction[i] *= scale(i);
  require(factor.solve(direction), "矩形 AAT 应能恢复所有内部坐标");
  for (std::size_t i = 0; i < direction.size(); ++i)
    check_close(direction[i] * scale(i), point[i], "内部回代应包含原有重复列、单元素列和空列");

  // 扩展前缀提供真实右端，普通前缀故意写入不同数值以覆盖该入口。
  const std::array<long double, 4> wide_prefix{rhs[0], rhs[1], rhs[2], rhs[3]};
  auto mapped_rhs = rhs;
  std::fill_n(mapped_rhs.begin(), wide_prefix.size(), 123.0);
  std::array<double, signs.size()> mapped_direction{};
  require(factor.solve_into(NormalSolveInput{mapped_rhs, wide_prefix, scales}, mapped_direction),
      "带扩展前缀的 KKT 回代应成功");
  const auto residual_product = multiply(values, mapped_direction);
  for (std::size_t i = 0; i < mapped_direction.size(); ++i) {
    check_close(mapped_direction[i], point[i], "映射回代应恢复独立指定的原坐标解");
    check_close(residual_product[i], rhs[i], "映射回代应满足完整原始 KKT");
  }
}

}  // 命名空间

int main() {
  try {
    NormalCholesky original(signs.size(), starts, rows, signs, {}, false, false, 0, kernel);
    auto compact = [] {
      const RawValuesScope gram_raw_values{raw_values};
      return NormalCholesky(signs.size(), starts, rows, signs, {}, false, false, 0, kernel);
    }();
    constexpr std::array<double, 9> first_scales{0.5, 4, 8, 0.25, 2, 0.5, 0.125, 4, 2};
    constexpr std::array<double, 9> second_scales{4, 0.5, 0.125, 2, 0.25, 8, 2, 0.5, 0.5};
    check_factor_and_solve(original, raw_values, first_scales);
    check_factor_and_solve(compact, raw_values, first_scales);

    const auto original_structure = original.inspect_aat_structure();
    const auto compact_structure = compact.inspect_aat_structure();
    require(original_structure && compact_structure, "应读取实际矩形 AAT 的输入结构");
    require(original_structure->sharing.nrow == 3 && original_structure->sharing.ncol == 9 &&
        original_structure->sharing.p == 12, "常规矩形输入应保留原有列与三列对角项");
    constexpr bool supports_compaction = std::numeric_limits<double>::is_iec559 &&
        std::numeric_limits<double>::radix == 2 && std::numeric_limits<double>::digits == 53 &&
        std::numeric_limits<double>::max_exponent == 1024 && std::numeric_limits<double>::min_exponent == -1021 &&
        std::numeric_limits<double>::has_denorm == std::denorm_present && std::numeric_limits<long double>::is_iec559 &&
        std::numeric_limits<long double>::radix == 2 && std::numeric_limits<long double>::digits > 53 &&
        std::numeric_limits<long double>::max_exponent >= 4096 && std::numeric_limits<long double>::min_exponent <= -4096;
    require(compact_structure->sharing.nrow == 3 && compact_structure->sharing.ncol == (supports_compaction ? 5 : 9) &&
        compact_structure->sharing.p == (supports_compaction ? 7 : 12),
        "压缩应保留两条不同的射线及三列对角项，窄指数平台应沿用原始结构");

    auto next_values = raw_values;
    next_values[0] = 3;
    next_values[2] = -6;
    next_values[4] = 1.5;
    next_values[11] = 4;
    next_values[13] = -7;
    next_values[17] = 5;
    check_factor_and_solve(compact, next_values, second_scales);
    if constexpr (supports_compaction) {
      // 两个同射线原坐标的尺度之比为 2^1030；KKT 输入和正确的 Schur 项仍可表示为 double。
      auto wide_scales = first_scales;
      wide_scales[0] = std::ldexp(1.0, -530);
      wide_scales[2] = std::ldexp(1.0, 500);
      check_factor_and_solve(compact, raw_values, wide_scales);
    }
    check_factor_and_solve(compact, raw_values, {});

    std::cout << "矩形 AAT 列数 " << original_structure->sharing.ncol << " -> "
              << compact_structure->sharing.ncol << '\n';
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
