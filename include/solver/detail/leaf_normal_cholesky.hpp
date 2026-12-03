#pragma once

#include "solver/detail/normal_cholesky.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <span>
#include <stdexcept>
#include <vector>

namespace solver::detail {

// 对有符号二部 KKT 做双侧零度和一度消元，固定拓扑胶带跨数值世代复用。
class LeafNormalCholesky {
 public:
  using Index = std::int64_t;
  using Budget = std::function<void()>;

  static std::unique_ptr<LeafNormalCholesky> create(std::size_t dimension,
      std::span<const Index> starts, std::span<const Index> rows,
      std::span<const std::int8_t> signs, const Budget& budget = {},
      std::span<const Index> external_coordinates = {}) {
    check(budget);
    if (dimension >= static_cast<std::size_t>(std::numeric_limits<Index>::max()) ||
        starts.size() != dimension + 1 || signs.size() != dimension || starts.front() != 0 ||
        rows.size() > static_cast<std::size_t>(std::numeric_limits<Index>::max()) ||
        starts.back() != static_cast<Index>(rows.size())) {
      throw std::invalid_argument("叶消元 KKT 的维数或 CSC 指针无效");
    }
    if (!external_coordinates.empty() && external_coordinates.size() != dimension) {
      throw std::invalid_argument("叶消元外部坐标映射维数无效");
    }
    if (dimension > structure_limit || rows.size() > structure_limit) return nullptr;
    std::vector<Slot> degree(dimension, 0);
    std::vector<Slot> diagonal(dimension);
    for (std::size_t col = 0; col < dimension; ++col) {
      tick(col, budget);
      if ((signs[col] != 1 && signs[col] != -1) ||
          starts[col] < 0 || starts[col] >= starts[col + 1] ||
          starts[col + 1] > static_cast<Index>(rows.size())) {
        throw std::invalid_argument("叶消元 KKT 的符号或列指针无效");
      }
      Index previous = -1;
      for (Index entry = starts[col]; entry < starts[col + 1]; ++entry) {
        const auto source = static_cast<std::size_t>(entry);
        tick(source, budget);
        const auto row = rows[source];
        if (row <= previous || row > static_cast<Index>(col)) {
          throw std::invalid_argument("叶消元 KKT 要求严格递增且无重复的上三角 CSC");
        }
        previous = row;
        if (row == static_cast<Index>(col)) {
          diagonal[col] = static_cast<Slot>(source);
        } else {
          if (signs[static_cast<std::size_t>(row)] == signs[col]) {
            throw std::invalid_argument("叶消元 KKT 的同符号块必须为对角");
          }
          ++degree[col];
          ++degree[static_cast<std::size_t>(row)];
        }
      }
      if (previous != static_cast<Index>(col)) {
        throw std::invalid_argument("叶消元 KKT 缺少显式对角");
      }
    }

    // 先只计数初始原始短列的删除效果。无新增对偶叶时省去邻接与胶带分配。
    std::size_t initial_short = 0;
    for (std::size_t coordinate = 0; coordinate < dimension; ++coordinate) {
      tick(coordinate, budget);
      if (signs[coordinate] == 1 && degree[coordinate] <= 1) ++initial_short;
    }
    for (std::size_t col = 0; col < dimension; ++col) {
      tick(col, budget);
      for (Index entry = starts[col]; entry + 1 < starts[col + 1]; ++entry) {
        const auto source = static_cast<std::size_t>(entry);
        tick(source, budget);
        const auto row = static_cast<std::size_t>(rows[source]);
        const auto primal = signs[col] == 1 ? col : row;
        const auto dual = signs[col] == -1 ? col : row;
        if (degree[primal] <= 1) --degree[dual];
      }
    }
    bool additional_dual = false;
    for (std::size_t coordinate = 0; coordinate < dimension; ++coordinate) {
      tick(coordinate, budget);
      if (signs[coordinate] == -1 && degree[coordinate] <= 1) additional_dual = true;
    }
    check(budget);
    if (!additional_dual) return nullptr;

    std::vector<Index> coordinate_map;
    std::size_t required_external_size = dimension;
    if (!external_coordinates.empty()) {
      // 映射与排序验证临时副本合计受显式字节预算约束，排序副本先于拓扑分配释放。
      if (dimension > mapping_scratch_limit / (2 * sizeof(Index))) return nullptr;
      coordinate_map.resize(dimension);
      for (std::size_t coordinate = 0; coordinate < dimension; ++coordinate) {
        tick(coordinate, budget);
        const Index external = external_coordinates[coordinate];
        if (external < 0 || static_cast<std::uint64_t>(external) >=
            std::numeric_limits<std::size_t>::max() / sizeof(double)) {
          throw std::invalid_argument("叶消元外部坐标范围无法表示");
        }
        coordinate_map[coordinate] = external;
        required_external_size = std::max(required_external_size, static_cast<std::size_t>(external) + 1);
      }
      {
        std::vector<Index> sorted = coordinate_map;
        std::size_t comparisons = 0;
        std::sort(sorted.begin(), sorted.end(), [&](Index left, Index right) {
          tick(comparisons++, budget);
          return left < right;
        });
        for (std::size_t coordinate = 1; coordinate < sorted.size(); ++coordinate) {
          tick(coordinate, budget);
          if (sorted[coordinate - 1] == sorted[coordinate]) {
            throw std::invalid_argument("叶消元外部坐标必须互异");
          }
        }
      }
      check(budget);
    }

    auto result = std::unique_ptr<LeafNormalCholesky>(new LeafNormalCholesky);
    result->original_dimension_ = dimension;
    result->input_nonzeros_ = rows.size();
    result->external_coordinates_ = std::move(coordinate_map);
    result->required_external_size_ = required_external_size;
    result->diagonal_sources_ = std::move(diagonal);
    result->signs_.assign(signs.begin(), signs.end());
    result->initial_primal_short_ = static_cast<Index>(initial_short);
    std::vector<Slot> adjacency_starts(dimension + 1, 0);
    for (std::size_t col = 0; col < dimension; ++col) {
      tick(col, budget);
      for (Index entry = starts[col]; entry + 1 < starts[col + 1]; ++entry) {
        const auto source = static_cast<std::size_t>(entry);
        tick(source, budget);
        ++adjacency_starts[col + 1];
        ++adjacency_starts[static_cast<std::size_t>(rows[source]) + 1];
      }
    }
    for (std::size_t coordinate = 0; coordinate < dimension; ++coordinate) {
      tick(coordinate, budget);
      degree[coordinate] = adjacency_starts[coordinate + 1];
      adjacency_starts[coordinate + 1] += adjacency_starts[coordinate];
    }
    std::vector<Neighbor> adjacency(adjacency_starts.back());
    {
      std::vector<Slot> next(adjacency_starts.begin(), adjacency_starts.end() - 1);
      for (std::size_t col = 0; col < dimension; ++col) {
        tick(col, budget);
        for (Index entry = starts[col]; entry + 1 < starts[col + 1]; ++entry) {
          const auto source = static_cast<std::size_t>(entry);
          tick(source, budget);
          const auto row = static_cast<Slot>(rows[source]);
          adjacency[next[col]++] = {row, static_cast<Slot>(source)};
          adjacency[next[row]++] = {static_cast<Slot>(col), static_cast<Slot>(source)};
        }
      }
    }
    result->tape_.reserve(dimension);
    const auto remove_leaf = [&](Slot vertex) {
      PeelStep step{vertex, none, none};
      for (Slot edge = adjacency_starts[vertex]; edge < adjacency_starts[vertex + 1]; ++edge) {
        tick(edge, budget);
        const auto neighbor = adjacency[edge];
        if (degree[neighbor.vertex] != none) {
          step.neighbor = neighbor.vertex;
          step.source = neighbor.source;
          break;
        }
      }
      result->tape_.push_back(step);
      degree[vertex] = none;
      if (signs[vertex] == 1) ++result->removed_primal_;
      else ++result->removed_dual_;
      if (step.neighbor != none) --degree[step.neighbor];
      return step.neighbor;
    };
    for (std::size_t coordinate = 0; coordinate < dimension; ++coordinate) {
      tick(coordinate, budget);
      if (signs[coordinate] == 1 && degree[coordinate] <= 1) {
        remove_leaf(static_cast<Slot>(coordinate));
      }
    }
    std::vector<Slot> queue;
    queue.reserve(dimension - result->tape_.size());
    for (std::size_t coordinate = 0; coordinate < dimension; ++coordinate) {
      tick(coordinate, budget);
      if (degree[coordinate] <= 1) queue.push_back(static_cast<Slot>(coordinate));
    }
    for (std::size_t head = 0; head < queue.size(); ++head) {
      tick(head, budget);
      const auto neighbor = remove_leaf(queue[head]);
      if (neighbor != none && degree[neighbor] == 1) queue.push_back(neighbor);
    }

    std::vector<Slot> core_index(dimension, none);
    for (std::size_t original = 0; original < dimension; ++original) {
      tick(original, budget);
      if (degree[original] == none) continue;
      core_index[original] = static_cast<Slot>(result->core_original_.size());
      result->core_original_.push_back(static_cast<Slot>(original));
      if (signs[original] == 1) ++result->core_primal_;
      else ++result->core_dual_;
    }
    result->core_starts_.push_back(0);
    std::vector<std::int8_t> core_signs;
    core_signs.reserve(result->core_original_.size());
    for (std::size_t col = 0; col < dimension; ++col) {
      tick(col, budget);
      if (core_index[col] == none) continue;
      core_signs.push_back(signs[col]);
      for (Index entry = starts[col]; entry < starts[col + 1]; ++entry) {
        const auto source = static_cast<std::size_t>(entry);
        tick(source, budget);
        const auto retained = core_index[static_cast<std::size_t>(rows[source])];
        if (retained == none) continue;
        result->core_rows_.push_back(retained);
        result->core_sources_.push_back(static_cast<Slot>(source));
      }
      result->core_starts_.push_back(static_cast<Index>(result->core_rows_.size()));
    }
    if (!result->core_original_.empty()) {
      try {
        result->core_ = std::make_unique<NormalCholesky>(result->core_original_.size(),
            result->core_starts_, result->core_rows_, core_signs, budget, false, false, 0,
            NormalCholeskyKernel::cholmod_supernodal_aat);
      } catch (const NormalCholeskyBudgetExceeded&) {
        return nullptr;
      }
    }
    result->pivots_.resize(result->tape_.size());
    result->multipliers_.resize(result->tape_.size());
    check(budget);
    return result;
  }

  bool factor(std::span<const double> current_values, const Budget& budget = {}) {
    valid_ = false;
    check(budget);
    if (current_values.size() != input_nonzeros_) return false;
    for (std::size_t source = 0; source < current_values.size(); ++source) {
      tick(source, budget);
      if (!std::isfinite(current_values[source])) return false;
    }
    std::vector<Wide> diagonal(original_dimension_);
    for (std::size_t original = 0; original < original_dimension_; ++original) {
      tick(original, budget);
      const Wide value = current_values[diagonal_sources_[original]];
      if (!correct_sign(value, signs_[original])) return false;
      diagonal[original] = value;
    }
    for (std::size_t index = 0; index < tape_.size(); ++index) {
      tick(index, budget);
      const auto step = tape_[index];
      const Wide pivot = diagonal[step.vertex];
      if (!correct_sign(pivot, signs_[step.vertex])) return false;
      pivots_[index] = pivot;
      multipliers_[index] = 0;
      if (step.neighbor == none) continue;
      const Wide coefficient = current_values[step.source];
      const Wide multiplier = coefficient / pivot;
      if (!std::isfinite(multiplier) || (coefficient != 0 && multiplier == 0)) return false;
      multipliers_[index] = multiplier;
      const Wide contribution = coefficient * multiplier;
      if (!std::isfinite(contribution)) return false;
      diagonal[step.neighbor] -= contribution;
      if (!correct_sign(diagonal[step.neighbor], signs_[step.neighbor])) return false;
    }
    if (core_) {
      std::vector<double> core_values(core_sources_.size());
      for (std::size_t column = 0; column < core_original_.size(); ++column) {
        tick(column, budget);
        for (Index entry = core_starts_[column]; entry < core_starts_[column + 1]; ++entry) {
          const auto source = static_cast<std::size_t>(entry);
          tick(source, budget);
          if (core_rows_[source] == static_cast<Index>(column)) {
            if (!representable(diagonal[core_original_[column]], core_values[source])) return false;
          } else {
            core_values[source] = current_values[core_sources_[source]];
          }
        }
      }
      if (!core_->factor(core_values, budget)) return false;
    }
    values_.resize(current_values.size());
    for (std::size_t source = 0; source < current_values.size(); ++source) {
      tick(source, budget);
      values_[source] = current_values[source];
    }
    check(budget);
    valid_ = true;
    return true;
  }

  bool solve(std::vector<double>& rhs, const Budget& budget = {}) const {
    check(budget);
    if (!valid_ || rhs.size() != original_dimension_) return false;
    std::vector<Wide> work(rhs.size());
    for (std::size_t original = 0; original < rhs.size(); ++original) {
      tick(original, budget);
      if (!std::isfinite(rhs[original])) return false;
      work[original] = rhs[original];
    }
    if (!solve_work(work, budget)) return false;
    std::vector<double> answer(rhs.size());
    for (std::size_t original = 0; original < rhs.size(); ++original) {
      tick(original, budget);
      if (!representable(work[original], answer[original])) return false;
    }
    check(budget);
    rhs.swap(answer);
    return true;
  }

  // 映射为输入坐标到外部坐标的注入；scaling 仍按本对象原始输入坐标排列。
  // values 与 output 等长且不得和任一输入视图重叠；未映射输出保持原值。
  // 仅用于未提交的临时输出，失败或预算中断允许保留部分写入。
  // 调用及预算回调期间不得修改输入、其存储别名或本对象。
  bool solve_into(const NormalSolveInput& input, std::span<double> output,
      const Budget& budget = {}) const {
    check(budget);
    if (!valid_ || output.size() != input.values.size() || input.values.size() < required_external_size_ ||
        input.extended_prefix.size() > input.values.size() ||
        (!input.scaling.empty() && input.scaling.size() != original_dimension_) ||
        overlaps(input.values, output) || overlaps(input.extended_prefix, output) ||
        overlaps(input.scaling, output)) return false;
    std::vector<Wide> work(original_dimension_);
    for (std::size_t original = 0; original < original_dimension_; ++original) {
      tick(original, budget);
      const auto external = external_coordinate(original);
      const Wide wide = external < input.extended_prefix.size() ?
          input.extended_prefix[external] : input.values[external];
      double value = static_cast<double>(wide);
      // 与旧外层 finite 相同：先舍入至 double；此步允许非零扩展值舍入为零。
      if (!std::isfinite(wide) || !std::isfinite(value)) return false;
      if (!input.scaling.empty() && !scaled(value, input.scaling[original], value)) return false;
      work[original] = value;
    }
    if (!solve_work(work, budget)) return false;
    for (std::size_t original = 0; original < original_dimension_; ++original) {
      tick(original, budget);
      double value;
      // 先保留原回代的 double 可表示检查，再执行旧外层恢复缩放。
      if (!representable(work[original], value) ||
          (!input.scaling.empty() && !scaled(value, input.scaling[original], value))) return false;
      output[external_coordinate(original)] = value;
    }
    check(budget);
    return true;
  }

  Index dimension() const noexcept { return core_dual_; }
  Index core_dimension() const noexcept { return static_cast<Index>(core_original_.size()); }
  Index core_primal() const noexcept { return core_primal_; }
  Index core_dual() const noexcept { return core_dual_; }
  Index removed_primal() const noexcept { return removed_primal_; }
  Index removed_dual() const noexcept { return removed_dual_; }
  Index initial_primal_short() const noexcept { return initial_primal_short_; }
  Index factor_nonzeros() const noexcept { return valid_ && core_ ? core_->factor_nonzeros() : 0; }
  Index regularized_pivots() const noexcept { return core_ ? core_->regularized_pivots() : 0; }

 private:
  using Wide = long double;
  using Slot = std::uint32_t;
  static constexpr std::size_t structure_limit = 16'777'216;
  static constexpr std::size_t mapping_scratch_limit = 256ULL * 1024 * 1024;
  static constexpr Slot none = std::numeric_limits<Slot>::max();
  static_assert(structure_limit < none);
  struct Neighbor { Slot vertex, source; };
  struct PeelStep { Slot vertex, neighbor, source; };

  LeafNormalCholesky() = default;
  static void check(const Budget& budget) { if (budget) budget(); }
  static void tick(std::size_t index, const Budget& budget) {
    if ((index & 4095) == 0) check(budget);
  }
  static bool correct_sign(Wide value, std::int8_t sign) {
    return std::isfinite(value) && (sign == 1 ? value > 0 : value < 0);
  }
  static bool representable(Wide value, double& converted) {
    converted = static_cast<double>(value);
    return std::isfinite(value) && std::isfinite(converted) && (value == 0 || converted != 0);
  }

  template <class Scalar>
  static bool overlaps(std::span<const Scalar> input, std::span<double> output) {
    if (input.empty() || output.empty()) return false;
    const auto left = reinterpret_cast<std::uintptr_t>(input.data());
    const auto right = reinterpret_cast<std::uintptr_t>(output.data());
    return left <= right ? right - left < input.size_bytes() : left - right < output.size_bytes();
  }
  static bool scaled(double value, double scale, double& output) {
    const Wide wide = static_cast<Wide>(value) * scale;
    output = static_cast<double>(wide);
    return std::isfinite(wide) && std::isfinite(output) && (value == 0 || output != 0);
  }
  std::size_t external_coordinate(std::size_t original) const noexcept {
    return external_coordinates_.empty() ? original : static_cast<std::size_t>(external_coordinates_[original]);
  }

  // 旧回代与映射回代共用唯一的前向、核心求解、逆胶带恢复顺序和预算边界。
  bool solve_work(std::vector<Wide>& work, const Budget& budget) const {
    for (std::size_t index = 0; index < tape_.size(); ++index) {
      tick(index, budget);
      const auto step = tape_[index];
      if (step.neighbor == none) continue;
      const Wide contribution = multipliers_[index] * work[step.vertex];
      if (!std::isfinite(contribution)) return false;
      work[step.neighbor] -= contribution;
      if (!std::isfinite(work[step.neighbor])) return false;
    }
    if (core_) {
      std::vector<double> core_rhs(core_original_.size());
      for (std::size_t coordinate = 0; coordinate < core_original_.size(); ++coordinate) {
        tick(coordinate, budget);
        if (!representable(work[core_original_[coordinate]], core_rhs[coordinate])) return false;
      }
      if (!core_->solve(core_rhs, budget)) return false;
      for (std::size_t coordinate = 0; coordinate < core_original_.size(); ++coordinate) {
        tick(coordinate, budget);
        work[core_original_[coordinate]] = core_rhs[coordinate];
      }
    }
    for (std::size_t index = tape_.size(); index > 0;) {
      --index;
      tick(index, budget);
      const auto step = tape_[index];
      Wide answer = work[step.vertex];
      if (step.neighbor != none) {
        const Wide contribution = static_cast<Wide>(values_[step.source]) * work[step.neighbor];
        if (!std::isfinite(contribution)) return false;
        answer -= contribution;
        if (!std::isfinite(answer)) return false;
      }
      answer /= pivots_[index];
      if (!std::isfinite(answer)) return false;
      work[step.vertex] = answer;
    }
    return true;
  }

  std::size_t original_dimension_ = 0, input_nonzeros_ = 0, required_external_size_ = 0;
  std::vector<Index> external_coordinates_;
  Index core_primal_ = 0, core_dual_ = 0;
  Index removed_primal_ = 0, removed_dual_ = 0, initial_primal_short_ = 0;
  bool valid_ = false;
  std::vector<std::int8_t> signs_;
  std::vector<Slot> diagonal_sources_, core_original_;
  std::vector<PeelStep> tape_;
  std::vector<Index> core_starts_, core_rows_;
  std::vector<Slot> core_sources_;
  std::vector<double> values_;
  std::vector<Wide> pivots_, multipliers_;
  std::unique_ptr<NormalCholesky> core_;
};

}  // 命名空间 solver::detail
