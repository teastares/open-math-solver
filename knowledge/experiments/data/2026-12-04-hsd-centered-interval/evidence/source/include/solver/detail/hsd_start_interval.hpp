#pragma once

#include <algorithm>
#include <cmath>

namespace solver::detail::hsd_start_interval {

// 返回从零连续满足 c + b t + a t² <= 0 的区间末端。根只用于提出试探点。
inline long double clip_nonpositive_prefix(long double cap, long double c,
    long double b, long double a) {
  if (!(cap > 0 && cap <= 1) || !(c <= 0) ||
      !std::isfinite(c) || !std::isfinite(b) || !std::isfinite(a)) return 0;

  if (c == 0) {
    if (b > 0 || (b == 0 && a > 0)) return 0;
    return a > 0 ? std::min(cap, -b / a) : cap;
  }
  if (a <= 0 && b <= 0) return cap;
  if (a == 0) return std::min(cap, -c / b);
  if (b == 0) return std::min(cap, std::sqrt(-c) / std::sqrt(a));

  // 二次幂缩放不扰动正常范围内的尾数，也使端点求值免于上溢。
  int exponent = 0;
  std::frexp(std::max({std::abs(a), std::abs(b), -c}), &exponent);
  const long double quadratic = std::scalbn(a, -exponent);
  const long double half_linear = std::scalbn(b, -exponent - 1);
  const long double margin = std::scalbn(-c, -exponent);
  if (quadratic == 0 || half_linear == 0 || margin == 0) return 0;

  // 内部极大点是否越界用判别式判断，避免在不可精确表示的切点处舍入出正值。
  const bool internal_maximum = quadratic < 0 && half_linear <= -quadratic * cap;
  if (!internal_maximum &&
      std::fma(std::fma(quadratic, cap, 2 * half_linear), cap, -margin) <= 0) return cap;
  const long double product = quadratic * margin;
  const long double product_error = std::fma(quadratic, margin, -product);
  const long double discriminant = std::fma(half_linear, half_linear, product) + product_error;
  if (!(discriminant > 0)) return internal_maximum ? cap : 0;

  const long double square_root = std::sqrt(discriminant);
  const long double first_exit = half_linear > 0
      ? margin / (half_linear + square_root)
      : (square_root - half_linear) / quadratic;
  return first_exit > 0 && std::isfinite(first_exit) ? std::min(cap, first_exit) : 0;
}

}  // namespace solver::detail::hsd_start_interval
