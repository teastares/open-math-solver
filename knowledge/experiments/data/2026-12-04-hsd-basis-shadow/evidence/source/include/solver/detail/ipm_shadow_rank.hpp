#pragma once

#include "solver/detail/warm_cleanup.hpp"

#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

namespace solver::detail::ipm_basis_shadow {

template<class Budget>
std::size_t structural_rank(const ipx_crossover::Prepared& prepared,
    std::span<const warm_cleanup::Index> variable_status, std::span<const warm_cleanup::Index> row_status,
    const Budget& budget) {
  using Index = warm_cleanup::Index;
  constexpr auto unmatched = std::numeric_limits<std::size_t>::max();
  constexpr auto max_index = static_cast<std::size_t>(std::numeric_limits<Index>::max());
  constexpr std::size_t budget_batch = 4096;
  budget();
  std::size_t items = 0;
  const auto tick = [&] { if (++items % budget_batch == 0) budget(); };
  const auto n = prepared.costs.size();
  const auto m = prepared.rhs.size();
  const auto entries = prepared.row_index.size();
  if (n > max_index || m > max_index - n || entries > max_index || variable_status.size() != n ||
      row_status.size() != m || prepared.column_start.size() != n + 1 || prepared.values.size() != entries ||
      prepared.column_start.front() != 0 || prepared.column_start.back() != static_cast<Index>(entries))
    throw std::invalid_argument("基结构秩的维数或列起点无效");

  struct Column {
    std::size_t begin;
    std::size_t end;
    std::size_t logical_row;
  };
  // 直接借用整理后的 CSC，按数值重构使用的结构列、逻辑列顺序保存基。
  std::vector<Column> basis;
  basis.reserve(m);
  for (std::size_t col = 0; col < n; ++col) {
    tick();
    const auto begin = prepared.column_start[col], end = prepared.column_start[col + 1];
    if (begin < 0 || end < begin || end > static_cast<Index>(entries))
      throw std::invalid_argument("基结构秩的 CSC 列范围无效");
    const auto status = variable_status[col];
    if (status != IPX_basic) {
      if (status != IPX_nonbasic_lb && status != IPX_nonbasic_ub && status != IPX_superbasic)
        throw std::invalid_argument("基结构秩的结构列状态无效");
      continue;
    }
    if (basis.size() == m) throw std::invalid_argument("基结构秩的基本列过多");
    Index previous = -1;
    for (auto slot = begin; slot < end; ++slot) {
      tick();
      const auto pos = static_cast<std::size_t>(slot);
      const auto row = prepared.row_index[pos];
      if (row <= previous || row >= static_cast<Index>(m) || !std::isfinite(prepared.values[pos]))
        throw std::invalid_argument("基结构秩的结构列条目无效");
      previous = row;
    }
    basis.push_back({static_cast<std::size_t>(begin), static_cast<std::size_t>(end), unmatched});
  }
  for (std::size_t row = 0; row < m; ++row) {
    tick();
    if (row_status[row] == IPX_nonbasic) continue;
    if (row_status[row] != IPX_basic || basis.size() == m)
      throw std::invalid_argument("基结构秩的逻辑列状态或基本列数无效");
    basis.push_back({0, 1, row});
  }
  if (basis.size() != m) throw std::invalid_argument("基结构秩的基本列数不等于行数");

  const auto neighbor = [&](const Column& column, std::size_t slot) {
    if (column.logical_row != unmatched) return column.logical_row;
    if (prepared.values[slot] == 0) return unmatched;
    return static_cast<std::size_t>(prepared.row_index[slot]);
  };
  budget();
  std::vector<std::size_t> row_match(m, unmatched), col_match(m, unmatched);
  std::vector<std::size_t> distance(m), cursor(m), queue, path;
  queue.reserve(m);
  path.reserve(m);

  // Hopcroft–Karp：按最短增广路径分层，迭代搜索避免稠密基使调用栈增长。
  std::size_t matched = 0;
  while (matched < m) {
    budget();
    queue.clear();
    for (std::size_t col = 0; col < m; ++col) {
      tick();
      cursor[col] = basis[col].begin;
      distance[col] = unmatched;
      if (col_match[col] == unmatched) {
        distance[col] = 0;
        queue.push_back(col);
      }
    }

    std::size_t shortest = unmatched;
    for (std::size_t i = 0; i < queue.size(); ++i) {
      tick();
      const auto col = queue[i];
      if (distance[col] >= shortest) break;
      const auto next_distance = distance[col] + 1;
      for (auto slot = basis[col].begin; slot < basis[col].end; ++slot) {
        tick();
        const auto row = neighbor(basis[col], slot);
        if (row == unmatched) continue;
        const auto owner = row_match[row];
        if (owner == unmatched) {
          shortest = next_distance;
        } else if (next_distance < shortest && distance[owner] == unmatched) {
          distance[owner] = next_distance;
          queue.push_back(owner);
        }
      }
    }
    if (shortest == unmatched) break;

    for (std::size_t root = 0; root < m; ++root) {
      tick();
      if (col_match[root] != unmatched || distance[root] != 0) continue;
      path.push_back(root);
      while (!path.empty()) {
        tick();
        const auto col = path.back();
        bool advanced = false;
        while (cursor[col] < basis[col].end) {
          tick();
          const auto row = neighbor(basis[col], cursor[col]++);
          if (row == unmatched) continue;
          const auto owner = row_match[row];
          const auto next_distance = distance[col] + 1;
          if (owner == unmatched && next_distance == shortest) {
            // 各子列原匹配的行就是路径上连接其父列的行。
            auto next_row = row;
            while (!path.empty()) {
              tick();
              const auto current = path.back();
              path.pop_back();
              const auto previous_row = col_match[current];
              row_match[next_row] = current;
              col_match[current] = next_row;
              next_row = previous_row;
            }
            ++matched;
            advanced = true;
            break;
          }
          if (owner != unmatched && next_distance < shortest && distance[owner] == next_distance) {
            path.push_back(owner);
            advanced = true;
            break;
          }
        }
        if (!advanced) {
          distance[col] = unmatched;
          path.pop_back();
        }
      }
    }
  }
  budget();
  return matched;
}

}  // 命名空间 solver::detail::ipm_basis_shadow
