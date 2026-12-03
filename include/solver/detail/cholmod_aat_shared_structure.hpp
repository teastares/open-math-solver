#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <span>
#include <vector>

namespace solver::detail::cholmod_aat {
using Index = std::int64_t;
using Budget = std::function<void()>;

enum class SharedStructureStatus { valid, invalid, capped, overflow };
inline const char* shared_structure_status_name(SharedStructureStatus status) noexcept {
  switch (status) {
    case SharedStructureStatus::valid: return "valid";
    case SharedStructureStatus::invalid: return "invalid";
    case SharedStructureStatus::capped: return "capped";
    case SharedStructureStatus::overflow: return "overflow";
  }
  return "invalid";
}
struct SharedStructureInput {
  std::size_t nrow = 0, ncol = 0;
  std::span<const Index> starts, rows, super, row_starts;
};
struct SharedStructureLimits { std::size_t row_map_bytes = 64ULL * 1024 * 1024; };
struct SharedStructureStats {
  SharedStructureStatus status = SharedStructureStatus::invalid;
  bool counts_complete = false, bytes_complete = false;
  std::uint64_t nrow = 0, ncol = 0, p = 0, t = 0, u = 0, s = 0;
  std::uint64_t groups = 0, shareable_groups = 0, max_group_length = 0;
  std::uint64_t flat_bytes = 0, shared_bytes = 0, shared_peak_bytes = 0, row_map_bytes = 0;
};
struct SharedStructureStorage {
  bool valid = false;
  std::uint64_t flat_bytes = 0, shared_bytes = 0, shared_peak_bytes = 0, row_map_bytes = 0;
};
namespace shared_structure_implementation {
inline bool add(std::uint64_t left, std::uint64_t right, std::uint64_t& output) noexcept {
  if (right > std::numeric_limits<std::uint64_t>::max() - left) return false;
  output = left + right;
  return true;
}
inline bool multiply(std::uint64_t left, std::uint64_t right, std::uint64_t& output) noexcept {
  if (left && right > std::numeric_limits<std::uint64_t>::max() / left) return false;
  output = left * right;
  return true;
}
}  // 命名空间 shared_structure_implementation

// 只计算逻辑负载：flat=4(P+1)+4T，shared=4(P+1)+4U。
// shared_peak 再计未来串行构造的 mapRow[行数]、first_pf_by_column[列数]；不是已分配缓存或RSS。
inline SharedStructureStorage shared_structure_storage(std::uint64_t p, std::uint64_t t, std::uint64_t u,
    std::uint64_t nrow, std::uint64_t ncol) noexcept {
  using namespace shared_structure_implementation;
  SharedStructureStorage result;
  std::uint64_t offsets, targets, columns;
  if (!add(p, 1, offsets) || !multiply(offsets, 4, offsets) ||
      !multiply(t, 4, targets) || !add(offsets, targets, result.flat_bytes) ||
      !multiply(u, 4, targets) || !add(offsets, targets, result.shared_bytes) ||
      !multiply(nrow, 4, result.row_map_bytes) || !multiply(ncol, 4, columns) ||
      !add(result.shared_bytes, result.row_map_bytes, result.shared_peak_bytes) ||
      !add(result.shared_peak_bytes, columns, result.shared_peak_bytes)) return {};
  result.valid = true;
  return result;
}

// 输入必须来自实际矩形C及同一次CHOLMOD分析的Super/pi；数值零与正则对角列照计。
// 仅统计同一(j,s)共享后缀的规模，不读取L.s/px，不能据此认证局部Map身份或Lx目标槽。
// 状态拒绝只属于观测数据；预算和分配异常继续传播，不变更任何因子或求解策略。
// 调用及预算回调期间不得修改输入或其存储别名。仅分配uint32行到超节点映射，不分配T/U数组。
inline SharedStructureStats analyze_shared_structure(const SharedStructureInput& input,
    const Budget& budget = {}, SharedStructureLimits limits = {}) {
  using namespace shared_structure_implementation;
  const auto check = [&] { if (budget) budget(); };
  const auto tick = [&](std::size_t position) { if ((position & 4095) == 0) check(); };
  check();
  SharedStructureStats result;
  result.nrow = input.nrow; result.ncol = input.ncol; result.p = input.rows.size();
  if (input.nrow >= static_cast<std::uint64_t>(std::numeric_limits<Index>::max()) ||
      input.ncol == std::numeric_limits<std::size_t>::max() ||
      input.rows.size() > static_cast<std::uint64_t>(std::numeric_limits<Index>::max()) ||
      input.starts.size() != input.ncol + 1 || input.starts.front() != 0 ||
      input.starts.back() != static_cast<Index>(input.rows.size()) || input.super.empty() ||
      input.super.size() != input.row_starts.size() || input.super.front() != 0 ||
      input.super.back() != static_cast<Index>(input.nrow) || input.row_starts.front() != 0 ||
      (input.nrow == 0 ? input.super.size() != 1 : input.super.size() < 2)) return result;
  for (std::size_t node = 0; node + 1 < input.super.size(); ++node) {
    tick(node);
    const auto begin = input.super[node], end = input.super[node + 1];
    const auto row_begin = input.row_starts[node], row_end = input.row_starts[node + 1];
    if (begin < 0 || end <= begin || static_cast<std::uint64_t>(end) > input.nrow ||
        row_begin < 0 || row_end < row_begin || row_end - row_begin < end - begin ||
        static_cast<std::uint64_t>(row_end - row_begin) > input.nrow - static_cast<std::size_t>(begin)) return result;
  }
  result.s = static_cast<std::uint64_t>(input.row_starts.back());
  if (!multiply(input.nrow, 4, result.row_map_bytes)) {
    result.status = SharedStructureStatus::overflow;
    return result;
  }
  const auto byte_limit = std::min<std::size_t>(limits.row_map_bytes, 64ULL * 1024 * 1024);
  if (result.row_map_bytes > byte_limit || input.nrow > std::numeric_limits<std::uint32_t>::max() ||
      input.nrow > std::vector<std::uint32_t>().max_size()) {
    result.status = SharedStructureStatus::capped;
    return result;
  }
  {
    std::vector<std::uint32_t> row_to_super(input.nrow);
    for (std::size_t node = 0; node + 1 < input.super.size(); ++node) {
      tick(node);
      for (Index row = input.super[node]; row < input.super[node + 1]; ++row) {
        tick(static_cast<std::size_t>(row));
        row_to_super[static_cast<std::size_t>(row)] = static_cast<std::uint32_t>(node);
      }
    }
    for (std::size_t col = 0; col < input.ncol; ++col) {
      tick(col);
      const auto begin = input.starts[col], end = input.starts[col + 1];
      if (begin < 0 || end < begin || static_cast<std::uint64_t>(end) > input.rows.size()) return result;
      const auto degree = static_cast<std::uint64_t>(end - begin);
      std::uint64_t pairs, increment;
      if (!add(degree, 1, increment) || !multiply(degree / 2 + degree % 2,
          degree % 2 ? degree : increment, pairs) || !add(result.t, pairs, result.t)) {
        result.status = SharedStructureStatus::overflow;
        return result;
      }
      // degree为偶数时(d/2)*(d+1)，奇数时((d+1)/2)*d，避免未必要的中间乘积溢出。
      Index previous_row = -1;
      auto previous_super = std::numeric_limits<std::uint32_t>::max();
      std::uint64_t group_length = 0;
      for (Index source = begin; source < end; ++source) {
        tick(static_cast<std::size_t>(source));
        const auto row = input.rows[static_cast<std::size_t>(source)];
        if (row <= previous_row || static_cast<std::uint64_t>(row) >= input.nrow) return result;
        previous_row = row;
        const auto node = row_to_super[static_cast<std::size_t>(row)];
        if (node != previous_super) {
          if (group_length >= 2) ++result.shareable_groups;
          result.max_group_length = std::max(result.max_group_length, group_length);
          group_length = 0;
          if (!add(result.groups, 1, result.groups) ||
              !add(result.u, static_cast<std::uint64_t>(end - source), result.u)) {
            result.status = SharedStructureStatus::overflow;
            return result;
          }
          previous_super = node;
        }
        ++group_length;
      }
      if (group_length >= 2) ++result.shareable_groups;
      result.max_group_length = std::max(result.max_group_length, group_length);
    }
  }
  result.counts_complete = true;
  const auto storage = shared_structure_storage(result.p, result.t, result.u, result.nrow, result.ncol);
  if (!storage.valid) {
    result.status = SharedStructureStatus::overflow;
    return result;
  }
  result.flat_bytes = storage.flat_bytes; result.shared_bytes = storage.shared_bytes;
  result.shared_peak_bytes = storage.shared_peak_bytes;
  result.bytes_complete = true;
  check();
  result.status = SharedStructureStatus::valid;
  return result;
}
}  // 命名空间 solver::detail::cholmod_aat
