#pragma once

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

// 对当前 [B G^T; G -R] 消去零项和单项原始列，保留小型正定原始 Schur 补。
class SmallPrimalSchur {
 public:
  using Index = std::int64_t;
  using Budget = std::function<void()>;

  static std::unique_ptr<SmallPrimalSchur> create(std::size_t dimension,
      std::span<const Index> starts, std::span<const Index> rows,
      std::span<const std::int8_t> signs, const Budget& budget = {}) {
    check(budget);
    if (dimension >= static_cast<std::size_t>(std::numeric_limits<Index>::max()) ||
        starts.size() != dimension + 1 || signs.size() != dimension || starts.front() != 0 ||
        rows.size() > static_cast<std::size_t>(std::numeric_limits<Index>::max()) ||
        starts.back() != static_cast<Index>(rows.size())) {
      throw std::invalid_argument("小原始 Schur 补的 CSC 维数或列指针无效");
    }
    if (dimension > structure_limit || rows.size() > structure_limit ||
        dimension * sizeof(BuildCoordinate) > scratch_limit) return nullptr;

    std::vector<BuildCoordinate> build(dimension);
    std::size_t dual_count = 0;
    for (std::size_t coordinate = 0; coordinate < dimension; ++coordinate) {
      tick(coordinate, budget);
      if (signs[coordinate] == -1) build[coordinate].local = static_cast<Slot>(dual_count++);
      else if (signs[coordinate] != 1) throw std::invalid_argument("小原始 Schur 补要求坐标符号为正一或负一");
    }

    for (std::size_t col = 0; col < dimension; ++col) {
      tick(col, budget);
      if (starts[col] < 0 || starts[col] >= starts[col + 1] ||
          starts[col + 1] > static_cast<Index>(rows.size())) {
        throw std::invalid_argument("小原始 Schur 补的 CSC 列指针越界或缺少对角");
      }
      Index previous = -1;
      for (Index index = starts[col]; index < starts[col + 1]; ++index) {
        const auto pos = static_cast<std::size_t>(index);
        tick(pos, budget);
        const auto row = rows[pos];
        if (row <= previous || row > static_cast<Index>(col)) {
          throw std::invalid_argument("小原始 Schur 补要求严格递增且无重复的上三角 CSC");
        }
        previous = row;
        if (row == static_cast<Index>(col)) {
          build[col].diagonal = static_cast<Slot>(pos);
          continue;
        }
        const auto other = static_cast<std::size_t>(row);
        if (signs[col] == signs[other]) throw std::invalid_argument("小原始 Schur 补要求同符号块为对角");
        const auto primal = signs[col] == 1 ? col : other;
        const auto dual = signs[col] == -1 ? col : other;
        auto& data = build[primal];
        if (data.degree++ == 0) {
          data.first_row = build[dual].local;
          data.first_source = static_cast<Slot>(pos);
        }
      }
      if (previous != static_cast<Index>(col)) throw std::invalid_argument("小原始 Schur 补缺少显式对角");
    }

    std::size_t long_count = 0, long_edges = 0;
    for (std::size_t coordinate = 0; coordinate < dimension; ++coordinate) {
      tick(coordinate, budget);
      auto& data = build[coordinate];
      if (signs[coordinate] == 1 && data.degree > 1) {
        data.local = static_cast<Slot>(long_count++);
        long_edges += data.degree;
      }
    }
    if (long_count != 0 && long_count > work_limit / long_count / long_count) return nullptr;
    const auto dense_work = long_count * long_count * long_count;
    const auto triangle = long_count * (long_count + 1) / 2;
    const auto short_count = dimension - dual_count - long_count;
    const auto structure_bytes = (dual_count + long_count) * sizeof(Coordinate) +
        short_count * sizeof(ShortColumn) + (dual_count + 1) * sizeof(Slot) + long_edges * sizeof(Edge);
    const auto build_bytes = structure_bytes + dimension * sizeof(BuildCoordinate) + dual_count * sizeof(Slot);
    const auto run_bytes = structure_bytes + (rows.size() + dimension) * sizeof(double) +
        (triangle + 2 * dual_count + long_count) * sizeof(Wide);
    if (build_bytes > scratch_limit || run_bytes > scratch_limit) return nullptr;

    auto result = std::unique_ptr<SmallPrimalSchur>(new SmallPrimalSchur);
    result->input_nonzeros_ = rows.size();
    result->original_dimension_ = dimension;
    result->dual_.reserve(dual_count);
    result->short_.reserve(short_count);
    result->long_.reserve(long_count);
    result->row_starts_.resize(dual_count + 1);
    for (std::size_t original = 0; original < dimension; ++original) {
      tick(original, budget);
      const auto& data = build[original];
      const Coordinate coord{static_cast<Slot>(original), data.diagonal};
      if (signs[original] == -1) result->dual_.push_back(coord);
      else if (data.degree > 1) result->long_.push_back(coord);
      else result->short_.push_back({coord, data.first_row, data.first_source});
    }

    const auto for_long_edge = [&](const auto& callback) {
      for (std::size_t col = 0; col < dimension; ++col) {
        tick(col, budget);
        for (Index index = starts[col]; index + 1 < starts[col + 1]; ++index) {
          const auto pos = static_cast<std::size_t>(index);
          tick(pos, budget);
          const auto other = static_cast<std::size_t>(rows[pos]);
          const auto primal = signs[col] == 1 ? col : other;
          if (build[primal].degree <= 1) continue;
          const auto dual = signs[col] == -1 ? col : other;
          callback(build[dual].local, Edge{build[primal].local, static_cast<Slot>(pos)});
        }
      }
    };
    for_long_edge([&](Slot row, Edge) { ++result->row_starts_[row + 1]; });
    std::uint64_t pairs = 0;
    for (std::size_t row = 0; row < dual_count; ++row) {
      tick(row, budget);
      const auto degree = static_cast<std::uint64_t>(result->row_starts_[row + 1]);
      const auto row_pairs = degree * (degree + 1) / 2;
      if (row_pairs > work_limit - dense_work - pairs) return nullptr;
      pairs += row_pairs;
      result->row_starts_[row + 1] += result->row_starts_[row];
    }
    result->assembly_pairs_ = static_cast<Index>(pairs);
    result->edges_.resize(long_edges);
    std::vector<Slot> next(result->row_starts_.begin(), result->row_starts_.end() - 1);
    // 同一对偶行的原始列已经按输入坐标递增，无须重新排序。
    for_long_edge([&](Slot row, Edge edge) { result->edges_[next[row]++] = edge; });
    result->positive_dual_.resize(dual_count);
    result->lower_.resize(triangle);
    check(budget);
    return result;
  }

  bool factor(std::span<const double> current_values, const Budget& budget = {}) {
    valid_ = false;
    check(budget);
    if (current_values.size() != input_nonzeros_) return false;
    for (std::size_t pos = 0; pos < input_nonzeros_; ++pos) {
      tick(pos, budget);
      if (!std::isfinite(current_values[pos])) return false;
    }
    for (std::size_t row = 0; row < dual_.size(); ++row) {
      tick(row, budget);
      const Wide diagonal = -static_cast<Wide>(current_values[dual_[row].diagonal]);
      if (!(diagonal > 0)) return false;
      positive_dual_[row] = diagonal;
    }
    for (std::size_t slot = 0; slot < short_.size(); ++slot) {
      tick(slot, budget);
      const auto entry = short_[slot];
      const Wide diagonal = current_values[entry.coordinate.diagonal];
      if (!(diagonal > 0)) return false;
      if (entry.row != none) {
        const Wide g = current_values[entry.source];
        positive_dual_[entry.row] += product_divide(g, g, diagonal);
        if (!std::isfinite(positive_dual_[entry.row])) return false;
      }
    }
    for (std::size_t offset = 0; offset < lower_.size(); ++offset) {
      tick(offset, budget);
      lower_[offset] = 0;
    }
    for (std::size_t column = 0; column < long_.size(); ++column) {
      const Wide diagonal = current_values[long_[column].diagonal];
      if (!(diagonal > 0)) return false;
      lower_[packed(column, column)] = diagonal;
    }

    // 用行表累加 G^T D0^-1 G。较宽指数平台可为每项复用已付费的除法。
    std::vector<Wide> weighted(wide_exponents ? long_.size() : 0);
    std::size_t pair = 0;
    for (std::size_t row = 0; row < dual_.size(); ++row) {
      tick(row, budget);
      const auto begin = row_starts_[row], end = row_starts_[row + 1];
      const Wide d = positive_dual_[row];
      if constexpr (wide_exponents) {
        for (auto i = begin; i < end; ++i) weighted[i - begin] = current_values[edges_[i].source] / d;
      }
      for (auto i = begin; i < end; ++i) {
        const Wide a = current_values[edges_[i].source];
        for (auto j = begin; j <= i; ++j) {
          tick(pair++, budget);
          auto& coefficient = lower_[packed(edges_[i].column, edges_[j].column)];
          if constexpr (wide_exponents) coefficient += a * weighted[j - begin];
          else coefficient += product_divide(a, current_values[edges_[j].source], d);
        }
      }
    }
    if (!factor_lower(budget)) return false;
    values_.resize(input_nonzeros_);
    for (std::size_t pos = 0; pos < input_nonzeros_; ++pos) {
      tick(pos, budget);
      values_[pos] = current_values[pos];
    }
    check(budget);
    valid_ = true;
    return true;
  }

  bool solve(std::vector<double>& rhs, const Budget& budget = {}) const {
    check(budget);
    if (!valid_ || rhs.size() != original_dimension_) return false;
    for (std::size_t i = 0; i < rhs.size(); ++i) {
      tick(i, budget);
      if (!std::isfinite(rhs[i])) return false;
    }

    std::vector<Wide> reduced_dual(dual_.size());
    std::vector<Wide> primal(long_.size());
    for (std::size_t row = 0; row < dual_.size(); ++row) {
      tick(row, budget);
      reduced_dual[row] = rhs[dual_[row].original];
    }
    for (std::size_t slot = 0; slot < short_.size(); ++slot) {
      tick(slot, budget);
      const auto entry = short_[slot];
      if (entry.row != none) {
        auto& reduced = reduced_dual[entry.row];
        reduced -= product_divide(values_[entry.source], rhs[entry.coordinate.original],
                                  values_[entry.coordinate.diagonal]);
        if (!std::isfinite(reduced)) return false;
      }
    }
    for (std::size_t col = 0; col < long_.size(); ++col) primal[col] = rhs[long_[col].original];
    for (std::size_t row = 0; row < dual_.size(); ++row) {
      tick(row, budget);
      Wide scaled = 0;
      if constexpr (wide_exponents) scaled = reduced_dual[row] / positive_dual_[row];
      for (auto pos = row_starts_[row]; pos < row_starts_[row + 1]; ++pos) {
        tick(pos, budget);
        const auto edge = edges_[pos];
        if constexpr (wide_exponents) primal[edge.column] += values_[edge.source] * scaled;
        else primal[edge.column] += product_divide(values_[edge.source], reduced_dual[row], positive_dual_[row]);
      }
    }
    if (!solve_lower(primal, budget)) return false;

    std::vector<double> answer(rhs.size());
    for (std::size_t column = 0; column < long_.size(); ++column)
      if (!representable(primal[column], answer[long_[column].original])) return false;
    for (std::size_t row = 0; row < dual_.size(); ++row) {
      tick(row, budget);
      auto& dual = reduced_dual[row];
      dual = -dual;
      for (auto pos = row_starts_[row]; pos < row_starts_[row + 1]; ++pos) {
        tick(pos, budget);
        const auto edge = edges_[pos];
        dual += static_cast<Wide>(values_[edge.source]) * primal[edge.column];
      }
      dual /= positive_dual_[row];
      if (!representable(dual, answer[dual_[row].original])) return false;
    }
    for (std::size_t slot = 0; slot < short_.size(); ++slot) {
      tick(slot, budget);
      const auto entry = short_[slot];
      Wide value = rhs[entry.coordinate.original];
      if (entry.row != none) value -= static_cast<Wide>(values_[entry.source]) * reduced_dual[entry.row];
      value /= values_[entry.coordinate.diagonal];
      if (!representable(value, answer[entry.coordinate.original])) return false;
    }
    check(budget);
    rhs.swap(answer);
    return true;
  }

  Index dimension() const noexcept { return long_columns(); }
  Index retained_rows() const noexcept { return static_cast<Index>(dual_.size()); }
  Index short_columns() const noexcept { return static_cast<Index>(short_.size()); }
  Index long_columns() const noexcept { return static_cast<Index>(long_.size()); }
  Index assembly_pairs() const noexcept { return assembly_pairs_; }
  Index stored_nonzeros() const noexcept { return valid_ ? static_cast<Index>(lower_.size()) : 0; }
  Index regularized_pivots() const noexcept { return 0; }

 private:
  using Wide = long double;
  using Slot = std::uint32_t;
  static constexpr Slot none = std::numeric_limits<Slot>::max();
  static constexpr std::size_t structure_limit = 16'777'216;
  static constexpr std::uint64_t work_limit = 8'000'000;
  static constexpr std::uint64_t scratch_limit = 64 * 1024 * 1024;
  static_assert(structure_limit < none);
  static constexpr bool wide_exponents =
      std::numeric_limits<Wide>::max_exponent >= 6 * std::numeric_limits<double>::max_exponent &&
      std::numeric_limits<Wide>::min_exponent - std::numeric_limits<Wide>::digits <=
          6 * (std::numeric_limits<double>::min_exponent - std::numeric_limits<double>::digits);

  struct BuildCoordinate { Slot diagonal = 0, local = none, degree = 0, first_row = none, first_source = none; };
  struct Coordinate { Slot original, diagonal; };
  struct ShortColumn { Coordinate coordinate; Slot row, source; };
  struct Edge { Slot column, source; };

  SmallPrimalSchur() = default;
  static void check(const Budget& budget) { if (budget) budget(); }
  static void tick(std::size_t i, const Budget& budget) {
    if ((i & 4095) == 0) check(budget);
  }
  static std::size_t packed(std::size_t i, std::size_t j) { return i * (i + 1) / 2 + j; }

  static Wide product_divide(Wide a, Wide b, Wide divisor) {
    if constexpr (wide_exponents) return a * b / divisor;
    if (a == 0 || b == 0) return a * b;
    // 在窄指数平台先组合尾数，避免可表示结果因中间平方或商溢出。
    int ae, be, de;
    const Wide am = std::frexp(a, &ae), bm = std::frexp(b, &be), dm = std::frexp(divisor, &de);
    return std::scalbn(am * bm / dm, ae + be - de);
  }

  static bool representable(Wide value, double& output) {
    output = static_cast<double>(value);
    return std::isfinite(value) && std::isfinite(output) && (value == 0 || output != 0);
  }

  bool factor_lower(const Budget& budget) {
    const auto n = long_.size();
    for (std::size_t i = 0; i < n; ++i) {
      check(budget);
      for (std::size_t j = 0; j <= i; ++j) {
        auto& current = lower_[packed(i, j)];
        Wide sum = current;
        for (std::size_t k = 0; k < j; ++k) sum -= lower_[packed(i, k)] * lower_[packed(j, k)];
        if (i == j) {
          if (!(sum > 0)) return false;
          current = std::sqrt(sum);
        } else {
          current = sum / lower_[packed(j, j)];
        }
        if (!std::isfinite(current)) return false;
      }
    }
    return true;
  }

  bool solve_lower(std::span<Wide> rhs, const Budget& budget) const {
    for (std::size_t i = 0; i < rhs.size(); ++i) {
      check(budget);
      Wide sum = rhs[i];
      for (std::size_t j = 0; j < i; ++j) sum -= lower_[packed(i, j)] * rhs[j];
      rhs[i] = sum / lower_[packed(i, i)];
      if (!std::isfinite(rhs[i])) return false;
    }
    for (std::size_t i = rhs.size(); i > 0;) {
      --i;
      check(budget);
      Wide sum = rhs[i];
      for (std::size_t j = i + 1; j < rhs.size(); ++j) sum -= lower_[packed(j, i)] * rhs[j];
      rhs[i] = sum / lower_[packed(i, i)];
      if (!std::isfinite(rhs[i])) return false;
    }
    return true;
  }

  std::size_t original_dimension_ = 0, input_nonzeros_ = 0;
  Index assembly_pairs_ = 0;
  bool valid_ = false;
  std::vector<Coordinate> dual_, long_;
  std::vector<ShortColumn> short_;
  std::vector<Slot> row_starts_;
  std::vector<Edge> edges_;
  std::vector<double> values_;
  std::vector<Wide> positive_dual_, lower_;
};

}  // 命名空间 solver::detail

