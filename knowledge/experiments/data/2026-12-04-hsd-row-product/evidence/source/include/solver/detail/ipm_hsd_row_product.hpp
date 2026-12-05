#pragma once

#include "solver/detail/fma_axpy.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <vector>

namespace solver::detail::hsd_row_product {

struct Storage {
  std::vector<std::uint32_t> starts;
  std::vector<std::uint32_t> columns;
  std::vector<double> values;
};

inline bool supported_environment() noexcept {
  if constexpr (std::numeric_limits<long double>::digits != 64 ||
      std::numeric_limits<long double>::max_exponent != 16384) return false;
  const auto state = fma_axpy::read_control_state();
  return fma_axpy::environment_supported(state.mxcsr, state.x87_control);
}

inline std::optional<Storage> make(std::size_t num_rows, std::span<const std::int64_t> starts,
    std::span<const std::int64_t> rows, std::span<const double> values,
    const std::function<void()>& budget = {}) {
  if (budget) budget();
  constexpr auto maximum = std::numeric_limits<std::uint32_t>::max();
  if (num_rows >= maximum || rows.size() > maximum ||
      (!starts.empty() && starts.size() - 1 > maximum)) return std::nullopt;
  if (starts.empty() || rows.size() != values.size() || starts.front() != 0 ||
      starts.back() != static_cast<std::int64_t>(rows.size()))
    throw std::invalid_argument("齐次行乘积需要完整 CSC 布局");
  Storage result;
  result.starts.resize(num_rows + 1);
  for (std::size_t pos = 0; pos < rows.size(); ++pos) {
    if ((pos & 4095) == 0 && budget) budget();
    const auto row = rows[pos];
    if (row < 0 || static_cast<std::uint64_t>(row) >= num_rows)
      throw std::invalid_argument("齐次行乘积的行号越界");
    ++result.starts[static_cast<std::size_t>(row) + 1];
  }
  for (std::size_t row = 0; row < num_rows; ++row) {
    if ((row & 4095) == 0 && budget) budget();
    result.starts[row + 1] += result.starts[row];
  }

  result.columns.resize(rows.size());
  result.values.resize(values.size());
  for (std::size_t col = 0; col + 1 < starts.size(); ++col) {
    if ((col & 4095) == 0 && budget) budget();
    if (starts[col + 1] < starts[col] || starts[col + 1] > starts.back())
      throw std::invalid_argument("齐次行乘积的列起点无效");
    for (std::int64_t slot = starts[col]; slot < starts[col + 1]; ++slot) {
      if ((slot & 4095) == 0 && budget) budget();
      const auto pos = static_cast<std::size_t>(slot);
      const auto row = static_cast<std::size_t>(rows[pos]);
      // 逐列、逐槽稳定装入。重复项和有符号零保留。
      const auto dst = result.starts[row]++;
      result.columns[dst] = static_cast<std::uint32_t>(col);
      result.values[dst] = values[pos];
    }
  }
  for (std::size_t row = num_rows; row > 0; --row) {
    if ((row & 4095) == 0 && budget) budget();
    result.starts[row] = result.starts[row - 1];
  }
  result.starts.front() = 0;
  if (budget) budget();
  return result;
}

template<class Scalar>
void accumulate(const Storage& storage, std::span<const Scalar> direction,
    std::span<long double> seeded_rows, const std::function<void()>& budget) {
  if (budget) budget();
  if (storage.starts.size() != seeded_rows.size() + 1)
    throw std::invalid_argument("齐次行乘积的输出维数不符");
  // 与列式循环使用同一工作量间隔，长行及连续空行均检查预算。
  constexpr std::size_t window = 256;
  std::size_t left = window;
  for (std::size_t row = 0; row < seeded_rows.size(); ++row) {
    if (--left == 0) {
      if (budget) budget();
      left = window;
    }
    long double sum = seeded_rows[row];
    std::size_t first = storage.starts[row];
    const std::size_t end = storage.starts[row + 1];
    while (first < end) {
      if (left == 1) {
        if (budget) budget();
        left = window + 1;
      }
      const auto count = std::min(end - first, left - 1);
      left -= count;
      const auto last = first + count;
      for (; first < last; ++first)
        sum += static_cast<long double>(storage.values[first]) * direction[storage.columns[first]];
    }
    seeded_rows[row] = sum;
  }
  if (budget) budget();
}

}  // namespace solver::detail::hsd_row_product
