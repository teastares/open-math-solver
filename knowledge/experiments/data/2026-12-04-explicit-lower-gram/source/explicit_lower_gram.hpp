#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

namespace r243 {

// 原矩形与转置结构在下三角 Gram 的整个使用期保持不变。
class ExplicitLowerGram {
 public:
  using Index = std::int64_t;

  ExplicitLowerGram(std::span<const Index> matrix_starts, std::span<const Index> matrix_rows,
      std::span<const Index> transpose_starts, std::span<const Index> transpose_rows,
      std::span<const std::uint32_t> source_slots, std::size_t factor_slot_bound)
      : matrix_starts_(matrix_starts), matrix_rows_(matrix_rows), transpose_starts_(transpose_starts),
        transpose_rows_(transpose_rows), source_slots_(source_slots),
        starts_(transpose_starts.size()), row_slots_(transpose_starts.empty() ? 0 : transpose_starts.size() - 1, -1) {
    if (!valid_offsets(matrix_starts_, matrix_rows_.size()) ||
        !valid_offsets(transpose_starts_, transpose_rows_.size()) ||
        transpose_rows_.size() != matrix_rows_.size() || source_slots_.size() != matrix_rows_.size() ||
        factor_slot_bound > static_cast<std::size_t>(std::numeric_limits<Index>::max()))
      throw std::invalid_argument("显式 Gram 的矩形和转置结构不一致");
    const auto dimension = static_cast<Index>(row_slots_.size());
    for (std::size_t col = 0; col + 1 < matrix_starts_.size(); ++col) {
      Index preceding = -1;
      for (Index p = matrix_starts_[col]; p < matrix_starts_[col + 1]; ++p) {
        const Index row = matrix_rows_[p];
        if (row <= preceding || row >= dimension)
          throw std::invalid_argument("显式 Gram 要求原矩形列内行严格递增");
        preceding = row;
      }
    }
    std::vector<Index> last_seen(row_slots_.size(), -1);
    for (Index col = 0; col < dimension; ++col) {
      Index previous_transpose_row = -1;
      for (Index entry = transpose_starts_[col]; entry < transpose_starts_[col + 1]; ++entry) {
        const Index source_col = transpose_rows_[entry];
        const Index source = source_slots_[entry];
        if (source_col <= previous_transpose_row || static_cast<std::size_t>(source_col) >= matrix_starts_.size() - 1 ||
            source < matrix_starts_[source_col] || source >= matrix_starts_[source_col + 1] ||
            matrix_rows_[source] != col)
          throw std::invalid_argument("显式 Gram 的原矩形源槽无效");
        previous_transpose_row = source_col;
        const Index end = matrix_starts_[source_col + 1];
        const auto products = static_cast<std::uint64_t>(end - source);
        if (products_per_update_ > std::numeric_limits<std::uint64_t>::max() - products)
          throw std::overflow_error("显式 Gram 的乘积计数超限");
        products_per_update_ += products;
        for (Index p = source; p < end; ++p) {
          const Index row = matrix_rows_[p];
          if (last_seen[row] == col) continue;
          last_seen[row] = col;
          if (rows_.size() == factor_slot_bound)
            throw std::length_error("显式 Gram 模式超出现有因子槽容量");
          rows_.push_back(row);
        }
      }
      std::sort(rows_.begin() + starts_[col], rows_.end());
      starts_[col + 1] = static_cast<Index>(rows_.size());
    }
    values_.resize(rows_.size());
  }

  bool update(std::span<const double> matrix_values) {
    if (matrix_values.size() != matrix_rows_.size()) return false;
    for (std::size_t col = 0; col < row_slots_.size(); ++col) {
      for (Index entry = starts_[col]; entry < starts_[col + 1]; ++entry) {
        row_slots_[rows_[entry]] = entry;
        values_[entry] = 0;
      }
      // 原私有 AAT 的顺序为先转置列，再扫描原矩形列的同一后缀。
      for (Index entry = transpose_starts_[col]; entry < transpose_starts_[col + 1]; ++entry) {
        const Index source = source_slots_[entry];
        const Index end = matrix_starts_[transpose_rows_[entry] + 1];
        const double multiplier = matrix_values[source];
        for (Index p = source; p < end; ++p)
          values_[row_slots_[matrix_rows_[p]]] += multiplier * matrix_values[p];
      }
      for (Index entry = starts_[col]; entry < starts_[col + 1]; ++entry)
        if (!std::isfinite(values_[entry])) return false;
    }
    return true;
  }

  const std::vector<Index>& starts() const noexcept { return starts_; }
  const std::vector<Index>& rows() const noexcept { return rows_; }
  const std::vector<double>& values() const noexcept { return values_; }
  std::uint64_t products_per_update() const noexcept { return products_per_update_; }

 private:
  static bool valid_offsets(std::span<const Index> starts, std::size_t entries) {
    return !starts.empty() && starts.front() == 0 && starts.back() >= 0 &&
           static_cast<std::size_t>(starts.back()) == entries && std::is_sorted(starts.begin(), starts.end());
  }

  std::span<const Index> matrix_starts_, matrix_rows_, transpose_starts_, transpose_rows_;
  std::span<const std::uint32_t> source_slots_;
  std::vector<Index> starts_, rows_, row_slots_;
  std::vector<double> values_;
  std::uint64_t products_per_update_ = 0;
};

}  // 命名空间 r243
