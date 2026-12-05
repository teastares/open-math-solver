#include "solver/detail/ipm_homogeneous.hpp"

#include <algorithm>
#include <array>
#include <bit>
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
using Policy = hsd::IpmScalarDenominatorPolicy;

struct Recovery {
  hsd::IpmHomogeneousScaling scaling;
  std::vector<double> costs, bounds, rhs, reduced, constant;
  long double denominator = 1;

  std::vector<double> solve(bool combine, const std::function<void()>& check = {},
      Policy policy = Policy::positive_energy) const {
    return hsd::ipm_homogeneous_scaled_recover(scaling, costs, bounds, rhs, reduced, constant,
        denominator, check, policy, combine);
  }
};

void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

bool same_bits(const std::vector<double>& left, const std::vector<double>& right) {
  return std::ranges::equal(left, right, [](double a, double b) {
    return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
  });
}

void verify_physical(std::span<const long double> image, std::span<const double> rhs,
    std::span<const std::size_t> blocks) {
  require(image.size() == rhs.size() && blocks.size() == rhs.size(), "五块方程维数不一致");
  std::array<long double, 5> rhs_max{};
  for (std::size_t i = 0; i < rhs.size(); ++i)
    rhs_max[blocks[i]] = std::max(rhs_max[blocks[i]], std::abs(static_cast<long double>(rhs[i])));
  for (std::size_t i = 0; i < rhs.size(); ++i)
    require(std::isfinite(image[i]) && std::abs(image[i] - rhs[i]) <= 1e-12L + 1e-10L * rhs_max[blocks[i]],
        "恢复方向未通过独立的原始五块物理方程");
}

std::array<long double, 6> mixed_product(std::span<const double> direction, double tau, double kappa) {
  const long double x = direction[0], z0 = direction[1], z1 = direction[2], s = direction[3];
  const long double t = direction[4], k = direction[5];
  const long double d = std::sqrt(static_cast<long double>(kappa) / tau);
  const long double lambda_tau = std::sqrt(static_cast<long double>(tau) * kappa);
  // A 的两行均为 1，第一行是锥不等式，第二行是等式。
  return {z0 + z1 - t, x + s - 2 * t, x - 3 * t, (-x + 2 * z0 + 3 * z1 + k) / d,
      (s + 4 * z0) / 2, (kappa * t + tau * k) / lambda_tau};
}

void verify_mixed(double tau, double kappa) {
  const std::vector<double> expected{2, -1, 3, 5, 0.25, -1.5};
  const std::array<std::size_t, 6> blocks{0, 1, 1, 2, 3, 4};
  const auto image = mixed_product(expected, tau, kappa);
  const std::vector<double> slack{4, 0}, dual{1, -3};
  Recovery input;
  input.scaling = hsd::make_ipm_homogeneous_scaling(1, {true, false}, slack, dual, tau, kappa);
  input.costs = {-1};
  input.bounds = {2, 3};
  input.rhs.assign(image.begin(), image.end());

  // 解析求解消去松弛变量后的三元系统。
  const auto inverse = [](std::span<const double> reduced_rhs) {
    const double x = reduced_rhs[2];
    const double z0 = (x - reduced_rhs[1]) / 4;
    return std::vector<double>{x, z0, reduced_rhs[0] - z0};
  };
  input.reduced = inverse(hsd::ipm_homogeneous_scaled_reduced_rhs(input.scaling, input.rhs));
  input.constant = inverse(hsd::ipm_homogeneous_scaled_constant_rhs(input.scaling, input.costs, input.bounds));
  input.denominator = hsd::ipm_homogeneous_scaled_denominator(input.scaling, input.constant);

  const auto original = input.solve(false);
  const auto combined = input.solve(true);
  for (const auto* direction : {&original, &combined}) {
    require(direction->size() == expected.size(), "交付方向维数错误");
    for (std::size_t i = 0; i < expected.size(); ++i)
      require(std::abs((*direction)[i] - expected[i]) <= 5e-14 * std::max(1.0, std::abs(expected[i])),
          "混合系统恢复方向与解析解不符");
    verify_physical(mixed_product(*direction, tau, kappa), input.rhs, blocks);
  }
  if (input.scaling.d == 1)
    require(same_bits(original, combined), "单位尺度的恢复方向须逐位一致");
}

void verify_unit_seed() {
  if (std::numeric_limits<long double>::digits + 2 >= std::numeric_limits<double>::max_exponent)
    return;
  const double large = std::ldexp(1.0, std::numeric_limits<long double>::digits + 2);
  const std::vector<double> empty;
  Recovery input{hsd::make_ipm_homogeneous_scaling(2, {}, empty, empty, 1, 1),
      {large, -large}, {}, {0, 0, 0, 1}, {1, 1}, {0, 0}};
  const auto original = input.solve(false);
  require(same_bits(original, {1, 1, 0, 1}) && same_bits(original, input.solve(true)),
      "单位尺度必须保留原累加起点及相消顺序");
}

void verify_wide_cancellation() {
  if (std::numeric_limits<long double>::max_exponent <= 1201) return;
  const double large = 0x1p600;
  const std::vector<double> empty;
  const Recovery input{hsd::make_ipm_homogeneous_scaling(3, {}, empty, empty, 1, 4),
      {large, -large, 2}, {}, {large / 2, -large / 2, 1, 1, 1}, {large, large, 1}, {0, 0, 0}};
  const std::array<std::size_t, 5> blocks{0, 0, 0, 2, 4};
  for (const bool combine : {false, true}) {
    const auto direction = input.solve(combine);
    require(direction == std::vector<double>({large, large, 1, 0.5, 0}), "宽精度大项相消结果错误");
    const long double t = direction[3], k = direction[4];
    const long double first = static_cast<long double>(large) * direction[0];
    const long double second = -static_cast<long double>(large) * direction[1];
    const std::array<long double, 5> physical{large * t, -large * t, 2 * t,
        ((first + second) + 2 * direction[2] + k) / 2, (4 * t + k) / 2};
    require(std::isfinite(first) && first > std::numeric_limits<double>::max(), "夹具须使用超出 double 的有限乘积");
    verify_physical(physical, input.rhs, blocks);
  }
}

void verify_wide_seed() {
  if (std::numeric_limits<long double>::max_exponent <= 1201) return;
  const double large = 0x1p600;
  const std::vector<double> empty;
  const Recovery input{hsd::make_ipm_homogeneous_scaling(2, {}, empty, empty, 1, 4),
      {large, -large}, {}, {large, -large, 0, 2}, {large, large}, {0, 0}};
  const auto original = input.solve(false);
  const auto combined = input.solve(true);
  require(original == std::vector<double>({large, large, 0, 4}), "原顺序下大项应抵消标量起点");
  require(combined == std::vector<double>({large, large, 1, 0}), "合并除法后必须保留独立标量起点");
  const long double t = combined[2], k = combined[3];
  const long double first = static_cast<long double>(large) * combined[0];
  const long double second = -static_cast<long double>(large) * combined[1];
  const std::array<long double, 4> physical{large * t, -large * t, (k + first + second) / 2, (4 * t + k) / 2};
  const std::array<std::size_t, 4> blocks{0, 0, 2, 4};
  verify_physical(physical, input.rhs, blocks);
}

void verify_signed_denominator() {
  const std::vector<double> empty;
  const Recovery input{hsd::make_ipm_homogeneous_scaling(1, {}, empty, empty, 1, 4),
      {2}, {}, {0, 1, 2}, {3}, {0}, -2};
  for (const bool combine : {false, true}) {
    const auto solution = input.solve(combine, {}, Policy::signed_schur);
    require(solution == std::vector<double>({3, -1, 8}), "有限负分母的方向符号或尺度错误");
    bool rejected = false;
    try {
      input.solve(combine);
    } catch (const std::runtime_error&) {
      rejected = true;
    }
    require(rejected, "正能量策略必须拒绝负分母");
  }
}

struct BudgetStop {
  std::size_t index;
};

std::size_t verify_budget(std::size_t rows, bool unit_scale) {
  constexpr std::size_t batch = 4096;
  const std::vector<double> slack(rows, 1);
  Recovery input;
  input.scaling = hsd::make_ipm_homogeneous_scaling(0, std::vector<bool>(rows, true),
      slack, slack, 1, unit_scale ? 1 : 4);
  input.bounds.assign(rows, 0);
  input.reduced.assign(rows, 0);
  input.constant.assign(rows, 0);
  input.rhs.assign(input.scaling.dimension(), 0);
  input.rhs[rows] = input.rhs.back() = 1;
  const std::size_t batches = (rows + batch - 1) / batch;
  const std::size_t expected_calls = 2 + 3 * batches;
  for (const bool combine : {false, true}) {
    std::size_t calls = 0;
    require(input.solve(combine, [&] { ++calls; }).back() == input.scaling.d && calls == expected_calls,
        "预算检查总数或标量恢复错误");
    for (std::size_t cutoff = 1; cutoff <= expected_calls; ++cutoff) {
      calls = 0;
      bool stopped = false;
      try {
        input.solve(combine, [&] {
          if (++calls == cutoff) throw BudgetStop{calls};
        });
      } catch (const BudgetStop& stop) {
        stopped = true;
        require(stop.index == cutoff && calls == cutoff, "预算异常内容或前缀发生变化");
      }
      require(stopped, "预算截止后仍然返回了方向");
    }
  }
  return expected_calls;
}

}  // 匿名命名空间

int main() {
  try {
    verify_mixed(2, 2);
    verify_mixed(2, 8);
    verify_mixed(3, 7);
    verify_unit_seed();
    verify_wide_cancellation();
    verify_wide_seed();
    verify_signed_denominator();
    std::size_t prefixes = 0;
    for (const std::size_t rows : {0, 4095, 4096, 4097, 8191, 8192, 8193}) {
      prefixes += verify_budget(rows, false);
      prefixes += verify_budget(rows, true);
    }
    std::cout << "通过齐次 Newton 标量恢复检查，验证预算前缀 " << prefixes << " 个。\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
