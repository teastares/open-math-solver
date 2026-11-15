#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

namespace solver::detail::dual_row_price {

template<class Index>
class RowPrice {
 public:
  // 输入是已验证的 CSC。行邻接只保留列号与原系数槽，逻辑单位列在定价时加入。
  template<class Tick>
  void build(std::size_t row_count, std::span<const Index> column_starts,
             std::span<const Index> row_indices, Tick&& tick) {
    const std::size_t structural_columns = column_starts.size() - 1;
    std::vector<std::size_t> starts(row_count + 1);
    for (Index row : row_indices) {
      tick();
      ++starts[static_cast<std::size_t>(row) + 1];
    }
    for (std::size_t row = 0; row < row_count; ++row) {
      tick();
      starts[row + 1] += starts[row];
    }

    std::vector<Entry> adjacency(row_indices.size());
    // 从行段尾部反向写入，使同一行按原结构列序排列。
    for (std::size_t end = structural_columns; end != 0; --end) {
      tick();
      const auto col = end - 1;
      for (Index position = column_starts[end]; position > column_starts[col]; --position) {
        tick();
        const Index source = position - 1;
        const auto row = static_cast<std::size_t>(row_indices[static_cast<std::size_t>(source)]);
        adjacency[--starts[row + 1]] = {static_cast<Index>(col), source};
      }
    }
    for (std::size_t row = 0; row < row_count; ++row) {
      tick();
      starts[row] = starts[row + 1];
    }
    starts.back() = adjacency.size();

    std::vector<long double> tableau(structural_columns + row_count);
    std::vector<std::uint8_t> present(tableau.size());
    starts_ = std::move(starts);
    adjacency_ = std::move(adjacency);
    tableau_ = std::move(tableau);
    present_ = std::move(present);
    touched_.clear();
    structural_columns_ = structural_columns;
  }

  [[nodiscard]] std::size_t degree(std::size_t row) const noexcept {
    return starts_[row + 1] - starts_[row];
  }

  // support 按严格升序包含所有非零 BTRAN 坐标，未触及列的累加值保持为零。
  // add 沿用调用方的宽精度累加及非有限检查。预算中断后丢弃当前定价。
  template<class Eligible, class Add, class Tick>
  void calculate(std::span<const double> values, std::span<const double> dual_row,
                 std::span<const std::size_t> support, Eligible&& eligible, Add&& add, Tick&& tick) {
    for (auto col : touched_) {
      tick();
      present_[col] = 0;
      tableau_[col] = 0;
    }
    touched_.clear();

    const auto active = [&](std::size_t col) {
      if (!present_[col]) {
        if (!eligible(col)) return false;
        touched_.push_back(col);
        present_[col] = 1;
      }
      return true;
    };
    for (auto row : support) {
      tick();
      const long double multiplier = dual_row[row];
      for (std::size_t i = starts_[row]; i < starts_[row + 1]; ++i) {
        tick();
        const auto entry = adjacency_[i];
        const auto col = static_cast<std::size_t>(entry.column);
        if (active(col)) add(tableau_[col], static_cast<long double>(values[static_cast<std::size_t>(entry.source)]) * multiplier);
      }
      const auto logical = structural_columns_ + row;
      if (active(logical)) add(tableau_[logical], multiplier);
    }
    std::sort(touched_.begin(), touched_.end(), [&](std::size_t left, std::size_t right) {
      tick();
      return left < right;
    });
  }

  [[nodiscard]] std::span<const std::size_t> columns() const noexcept { return touched_; }

  [[nodiscard]] long double value(std::size_t col) const noexcept { return tableau_[col]; }

 private:
  struct Entry {
    Index column;
    Index source;
  };

  std::size_t structural_columns_ = 0;
  std::vector<std::size_t> starts_, touched_;
  std::vector<Entry> adjacency_;
  std::vector<long double> tableau_;
  std::vector<std::uint8_t> present_;
};

}  // 命名空间 solver::detail::dual_row_price
