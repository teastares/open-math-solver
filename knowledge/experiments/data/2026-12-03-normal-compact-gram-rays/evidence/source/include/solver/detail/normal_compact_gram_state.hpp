#pragma once

#include <span>

namespace solver::detail::normal_compact_gram {

// 这些视图仅覆盖持有输入的构造或分解调用，不在正规方程对象中保存。
inline thread_local std::span<const double> active_raw_values;
inline thread_local std::span<const double> active_scaling;

class RawValuesScope {
 public:
  explicit RawValuesScope(std::span<const double> values) noexcept
      : prior_(active_raw_values) {
    active_raw_values = values;
  }
  ~RawValuesScope() { active_raw_values = prior_; }
  RawValuesScope(const RawValuesScope&) = delete;
  RawValuesScope& operator=(const RawValuesScope&) = delete;

 private:
  std::span<const double> prior_;
};

class ScalingScope {
 public:
  explicit ScalingScope(std::span<const double> values) noexcept
      : prior_(active_scaling) {
    active_scaling = values;
  }
  ~ScalingScope() { active_scaling = prior_; }
  ScalingScope(const ScalingScope&) = delete;
  ScalingScope& operator=(const ScalingScope&) = delete;

 private:
  std::span<const double> prior_;
};

}  // 命名空间 solver::detail::normal_compact_gram
