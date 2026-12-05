#pragma once

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <limits>
#include <numeric>
#include <span>
#include <string_view>
#include <vector>

namespace solver::detail::small_primal_structure {

using Index = std::int64_t;
using Count = std::uint64_t;
using Slot = std::uint32_t;
using Budget = std::function<void()>;
inline constexpr Count structure_limit = 16'777'216;
inline constexpr Count scratch_limit = 64 * 1024 * 1024;
inline constexpr Slot none = std::numeric_limits<Slot>::max();
static_assert(structure_limit < none);

struct Statistics {
  // cap_reason 为零表示统计完整，一表示原结构上限，二表示观测工作区上限。
  Count cap_reason = 0;
  Count dimension = 0;
  Count input_nonzeros = 0;
  Count primal_columns = 0;
  Count retained_rows = 0;
  Count zero_columns = 0;
  Count singleton_columns = 0;
  Count short_columns = 0;
  Count long_columns = 0;
  Count g_nonzeros = 0;
  Count long_nonzeros = 0;
  Count largest_column = 0;
  Count dual_pair_products = 0;
  Count primal_pair_products = 0;
  Count rows_without_long_columns = 0;
  Count rows_with_one_long_column = 0;
  Count largest_row = 0;
  Count components = 0;
  Count largest_component = 0;
  Count component_square_sum = 0;
  Count component_cubic_sum = 0;
  bool component_cubic_saturated = false;
  Count packed_entries = 0;
  Count packed_bytes = 0;
  Count scratch_peak_bytes = 0;
  Count scratch_required_bytes = 0;
};

inline void check(const Budget& budget) {
  if (budget) budget();
}

inline void tick(std::size_t offset, const Budget& budget) {
  if ((offset & 4095) == 0) check(budget);
}

inline bool enabled() noexcept {
  const char* value = std::getenv("SOLVER_R177_STRUCTURE");
  return value && std::string_view(value) == "observe";
}

// 输入沿用 KktFactor 已生成的有符号上三角 CSC，各列最后一项是显式对角。
// 不读数值、不修改输入，不参与本次求解的分解选择。
inline Statistics analyze(std::size_t dimension, std::span<const Index> starts,
    std::span<const Index> rows, std::span<const std::int8_t> signs, const Budget& budget = {}) {
  Statistics result;
  result.dimension = dimension;
  result.input_nonzeros = rows.size();
  check(budget);
  if (dimension > structure_limit || rows.size() > structure_limit) {
    result.cap_reason = 1;
    return result;
  }
  result.scratch_required_bytes = dimension * sizeof(Slot);
  if (result.scratch_required_bytes > scratch_limit) {
    result.cap_reason = 2;
    return result;
  }

  std::vector<Slot> coordinate(dimension, 0);
  result.scratch_peak_bytes = result.scratch_required_bytes;
  for (std::size_t col = 0; col < dimension; ++col) {
    check(budget);
    for (Index entry = starts[col]; entry + 1 < starts[col + 1]; ++entry) {
      tick(static_cast<std::size_t>(entry), budget);
      const auto other = static_cast<std::size_t>(rows[static_cast<std::size_t>(entry)]);
      const auto primal = signs[col] == 1 ? col : other;
      ++coordinate[primal];
      ++result.g_nonzeros;
    }
  }
  for (std::size_t original = 0; original < dimension; ++original) {
    tick(original, budget);
    if (signs[original] == -1) {
      coordinate[original] = static_cast<Slot>(result.retained_rows++);
      continue;
    }
    ++result.primal_columns;
    const Count degree = coordinate[original];
    result.largest_column = std::max(result.largest_column, degree);
    result.dual_pair_products += degree * (degree + 1) / 2;
    if (degree <= 1) {
      result.zero_columns += degree == 0;
      result.singleton_columns += degree == 1;
      coordinate[original] = none;
    } else {
      result.long_nonzeros += degree;
      coordinate[original] = static_cast<Slot>(result.long_columns++);
    }
  }
  result.short_columns = result.zero_columns + result.singleton_columns;
  result.scratch_required_bytes += (result.retained_rows + result.long_columns) * 2 * sizeof(Slot);
  if (result.scratch_required_bytes > scratch_limit) {
    result.cap_reason = 2;
    check(budget);
    return result;
  }

  std::vector<Slot> parent(static_cast<std::size_t>(result.long_columns));
  std::iota(parent.begin(), parent.end(), Slot{0});
  std::vector<Slot> component_size(parent.size(), 1);
  std::vector<Slot> first(static_cast<std::size_t>(result.retained_rows), none);
  std::vector<Slot> row_degree(first.size(), 0);
  result.scratch_peak_bytes = result.scratch_required_bytes;
  const auto find = [&](Slot node) {
    while (parent[node] != node) {
      parent[node] = parent[parent[node]];
      node = parent[node];
    }
    return node;
  };
  for (std::size_t col = 0; col < dimension; ++col) {
    check(budget);
    for (Index entry = starts[col]; entry + 1 < starts[col + 1]; ++entry) {
      tick(static_cast<std::size_t>(entry), budget);
      const auto other = static_cast<std::size_t>(rows[static_cast<std::size_t>(entry)]);
      const auto primal = signs[col] == 1 ? col : other;
      const auto column = coordinate[primal];
      if (column == none) continue;
      const auto dual = signs[col] == -1 ? col : other;
      const auto row = coordinate[dual];
      ++row_degree[row];
      if (first[row] == none) {
        first[row] = column;
        continue;
      }
      auto a = find(first[row]);
      auto b = find(column);
      if (a == b) continue;
      if (component_size[a] < component_size[b]) std::swap(a, b);
      parent[b] = a;
      component_size[a] += component_size[b];
    }
  }
  for (std::size_t row = 0; row < row_degree.size(); ++row) {
    tick(row, budget);
    const Count degree = row_degree[row];
    result.primal_pair_products += degree * (degree + 1) / 2;
    result.rows_without_long_columns += degree == 0;
    result.rows_with_one_long_column += degree == 1;
    result.largest_row = std::max(result.largest_row, degree);
  }
  const auto maximum = std::numeric_limits<Count>::max();
  for (std::size_t column = 0; column < parent.size(); ++column) {
    tick(column, budget);
    if (parent[column] != column) continue;
    const Count size = component_size[column];
    const Count square = size * size;
    ++result.components;
    result.largest_component = std::max(result.largest_component, size);
    result.component_square_sum += square;
    result.packed_entries += size * (size + 1) / 2;
    if (size > maximum / square || square * size > maximum - result.component_cubic_sum) {
      result.component_cubic_sum = maximum;
      result.component_cubic_saturated = true;
    } else {
      result.component_cubic_sum += square * size;
    }
  }
  result.packed_bytes = result.packed_entries * sizeof(long double);
  check(budget);
  return result;
}

inline void observe(std::size_t dimension, std::span<const Index> starts,
    std::span<const Index> rows, std::span<const std::int8_t> signs, const Budget& budget = {}) {
  if (!enabled()) return;
  const auto begin = std::chrono::steady_clock::now();
  const auto value = analyze(dimension, starts, rows, signs, budget);
  const auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(
      std::chrono::steady_clock::now() - begin).count();
  std::fputs("R177_STRUCTURE {\"schema\":1", stderr);
  const auto field = [](const char* name, Count count) {
    std::fprintf(stderr, ",\"%s\":%llu", name, static_cast<unsigned long long>(count));
  };
  field("cap_reason", value.cap_reason);
  field("dimension", value.dimension);
  field("input_nonzeros", value.input_nonzeros);
  field("primal_columns", value.primal_columns);
  field("retained_rows", value.retained_rows);
  field("zero_columns", value.zero_columns);
  field("singleton_columns", value.singleton_columns);
  field("short_columns", value.short_columns);
  field("long_columns", value.long_columns);
  field("g_nonzeros", value.g_nonzeros);
  field("long_nonzeros", value.long_nonzeros);
  field("largest_column", value.largest_column);
  field("dual_pair_products", value.dual_pair_products);
  field("primal_pair_products", value.primal_pair_products);
  field("rows_without_long_columns", value.rows_without_long_columns);
  field("rows_with_one_long_column", value.rows_with_one_long_column);
  field("largest_row", value.largest_row);
  field("components", value.components);
  field("largest_component", value.largest_component);
  field("component_square_sum", value.component_square_sum);
  field("component_cubic_sum", value.component_cubic_sum);
  std::fprintf(stderr, ",\"component_cubic_saturated\":%s", value.component_cubic_saturated ? "true" : "false");
  field("packed_entries", value.packed_entries);
  field("packed_bytes", value.packed_bytes);
  field("scratch_peak_bytes", value.scratch_peak_bytes);
  field("scratch_required_bytes", value.scratch_required_bytes);
  field("elapsed_ns", static_cast<Count>(elapsed));
  std::fputs("}\n", stderr);
}

}  // 命名空间 solver::detail::small_primal_structure
