#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace solver::detail {

// CSC 来自已验证的工作模型，两个输出与输入独立。
template<class Budget>
void cone_product_pair(std::span<const std::int64_t> starts,
                       std::span<const std::int64_t> rows,
                       std::span<const double> values, std::span<const double> x,
                       std::span<const double> z, std::vector<double>& ax,
                       std::vector<double>& atz, Budget&& budget) {
  constexpr std::size_t budget_stride = 4096;
  ax.assign(z.size(), 0.0);
  atz.assign(x.size(), 0.0);
  for (std::size_t col = 0; col < x.size(); ++col) {
    if (col % budget_stride == 0) budget();
    const double x_col = x[col];
    double transpose_product = 0.0;
    auto begin = static_cast<std::size_t>(starts[col]);
    const auto end = static_cast<std::size_t>(starts[col + 1]);
    for (;;) {
      const auto block_end = begin + std::min(end - begin, budget_stride);
      // 交错读取系数，但每个行和列的双精度乘加顺序保持一致。
      for (auto k = begin; k < block_end; ++k) {
        const auto row = static_cast<std::size_t>(rows[k]);
        const double value = values[k];
        ax[row] += value * x_col;
        transpose_product += value * z[row];
      }
      if (block_end == end) break;
      budget();
      begin = block_end;
    }
    atz[col] = transpose_product;
  }
}

}  // 命名空间 solver::detail
