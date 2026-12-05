#pragma once

#include <algorithm>
#include <cstdint>

#if defined(__SSE2__) || defined(_M_X64) || (defined(_M_IX86_FP) && _M_IX86_FP >= 2)
#include <emmintrin.h>
#define SOLVER_CHOLMOD_AAT_SEGMENT_SCATTER_SSE2
#endif

namespace solver::detail::aat_segment_scatter {

using Index = std::int64_t;

inline void subtract_contiguous(double* target, const double* source, Index length) noexcept {
  Index row = 0;
#ifdef SOLVER_CHOLMOD_AAT_SEGMENT_SCATTER_SSE2
  for (; length - row >= 4; row += 4) {
    const auto first = _mm_sub_pd(_mm_loadu_pd(target + row), _mm_loadu_pd(source + row));
    const auto second = _mm_sub_pd(_mm_loadu_pd(target + row + 2), _mm_loadu_pd(source + row + 2));
    _mm_storeu_pd(target + row, first);
    _mm_storeu_pd(target + row + 2, second);
  }
#endif
  for (; row < length; ++row) target[row] -= source[row];
}

template <bool Contiguous>
inline void subtract_interval(double* panel, Index leading, const double* update, Index rows,
    Index columns, const Index* map, Index begin, Index end) noexcept {
  if (begin == end) return;
  const Index column_end = std::min(columns, end);
  for (Index column = 0; column < column_end; ++column) {
    auto* target = panel + map[column] * leading;
    const auto* source = update + column * rows;
    const Index first = std::max(begin, column);
    if constexpr (Contiguous) {
      subtract_contiguous(target + map[first], source + first, end - first);
    } else {
      for (Index row = first; row < end; ++row) target[map[row]] -= source[row];
    }
  }
}

// 相对映射严格递增，同一后代更新的目标槽互不重叠。
// 每个目标仍只减一次，首行受列号约束，未存储的上三角不读不写。
inline void scatter(double* panel, Index leading, const double* update, Index rows,
    Index columns, const Index* map) noexcept {
  Index irregular_begin = 0;
  for (Index begin = 0; begin < rows;) {
    Index end = begin + 1;
    while (end < rows && map[end] - map[end - 1] == 1) ++end;
    if (end - begin >= 4) {
      subtract_interval<false>(panel, leading, update, rows, columns, map, irregular_begin, begin);
      subtract_interval<true>(panel, leading, update, rows, columns, map, begin, end);
      irregular_begin = end;
    }
    begin = end;
  }
  subtract_interval<false>(panel, leading, update, rows, columns, map, irregular_begin, rows);
}

}  // 命名空间 solver::detail::aat_segment_scatter

#ifdef SOLVER_CHOLMOD_AAT_SEGMENT_SCATTER_SSE2
#undef SOLVER_CHOLMOD_AAT_SEGMENT_SCATTER_SSE2
#endif

