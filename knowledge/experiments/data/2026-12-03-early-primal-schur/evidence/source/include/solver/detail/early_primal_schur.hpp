#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <span>
#include <vector>

namespace solver::detail {

// 只读取上三角 KKT 的结构，显式零也与 SmallPrimalSchur 一样计作一条边。
// 结构工作量比较只决定是否试算，数值后端仍检查其自身结构、存储和数值限制。
inline bool prefer_early_primal_schur(std::span<const std::int64_t> starts,
    std::span<const std::int64_t> rows, std::span<const std::int8_t> signs,
    const std::function<void()>& budget_check = {}) {
  constexpr std::size_t structure_limit = 16'777'216;
  constexpr std::uint64_t work_limit = 8'000'000;
  constexpr std::uint64_t saturated_forward = work_limit + 1;
  const auto tick = [&](std::size_t offset) {
    if ((offset & 4095) == 0 && budget_check) budget_check();
  };
  tick(0);
  const auto dimension = signs.size();
  if (dimension > structure_limit || rows.size() > structure_limit ||
      starts.size() != dimension + 1 || starts.front() != 0 ||
      starts.back() != static_cast<std::int64_t>(rows.size())) return false;

  std::size_t dual_count = 0;
  for (std::size_t coordinate = 0; coordinate < dimension; ++coordinate) {
    tick(coordinate);
    const auto sign = signs[coordinate];
    if (sign != 1 && sign != -1) return false;
    dual_count += sign == -1;
  }
  const auto primal_count = dimension - dual_count;
  if (dual_count < 2 || primal_count == 0 || primal_count >= work_limit) return false;

  // 两趟扫描共用一个度数数组。第一趟只写原始坐标，第二趟只写对偶坐标。
  std::vector<std::uint32_t> degrees(dimension, 0);
  for (std::size_t col = 0; col < dimension; ++col) {
    tick(col);
    const auto begin = starts[col];
    const auto end = starts[col + 1];
    if (begin < 0 || begin >= end || end > static_cast<std::int64_t>(rows.size()) ||
        rows[static_cast<std::size_t>(end - 1)] != static_cast<std::int64_t>(col)) return false;
    std::int64_t previous = -1;
    const bool primal_col = signs[col] == 1;
    for (auto entry = begin; entry < end - 1; ++entry) {
      const auto position = static_cast<std::size_t>(entry);
      tick(position);
      const auto row = rows[position];
      if (row <= previous || row >= static_cast<std::int64_t>(col)) return false;
      previous = row;
      const auto coordinate = static_cast<std::size_t>(row);
      if (signs[col] == signs[coordinate]) return false;
      ++degrees[primal_col ? col : coordinate];
    }
  }

  std::uint64_t retained_primal = 0;
  std::uint64_t forward_pairs = 0;
  for (std::size_t coordinate = 0; coordinate < dimension; ++coordinate) {
    tick(coordinate);
    const std::uint64_t degree = degrees[coordinate];
    if (degree < 2) continue;
    ++retained_primal;
    forward_pairs = std::min(saturated_forward, forward_pairs + degree * (degree + 1) / 2);
  }
  if (retained_primal == 0 || retained_primal >= dual_count ||
      retained_primal > work_limit / retained_primal / retained_primal) return false;

  std::uint64_t reverse_work = retained_primal * retained_primal * retained_primal + primal_count;
  const auto limit = forward_pairs - 1;
  if (reverse_work > limit) return false;

  for (std::size_t col = 0; col < dimension; ++col) {
    tick(col);
    const bool primal_col = signs[col] == 1;
    for (auto entry = starts[col]; entry < starts[col + 1] - 1; ++entry) {
      const auto position = static_cast<std::size_t>(entry);
      tick(position);
      const auto row = static_cast<std::size_t>(rows[position]);
      const auto primal = primal_col ? col : row;
      if (degrees[primal] < 2) continue;
      const auto dual = primal_col ? row : col;
      // 度数从 k 增至 k+1 时，该对偶行的下三角工作量恰增加 k+1。
      const auto additional_pairs = ++degrees[dual];
      if (additional_pairs > limit - reverse_work) return false;
      reverse_work += additional_pairs;
    }
  }
  tick(0);
  return true;
}

}  // 命名空间 solver::detail
