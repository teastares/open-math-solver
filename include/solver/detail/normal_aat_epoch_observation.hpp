#pragma once

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <locale>
#include <mutex>
#include <optional>
#include <span>
#include <stdexcept>
#include <vector>

namespace solver::detail::normal_aat_epoch_observation {

inline thread_local std::span<const double> active_equilibration;

class EquilibrationScope {
 public:
  explicit EquilibrationScope(std::span<const double> scaling) noexcept
      : previous_(active_equilibration) { active_equilibration = scaling; }
  ~EquilibrationScope() { active_equilibration = previous_; }
  EquilibrationScope(const EquilibrationScope&) = delete;
  EquilibrationScope& operator=(const EquilibrationScope&) = delete;

 private:
  std::span<const double> previous_;
};

using Index = std::int64_t;

struct Pattern {
  std::size_t dimension, xsize, primal_columns;
  std::span<const Index> starts, rows, transpose_starts, transpose_rows, super, super_rows;
};

namespace implementation {

inline const char* path() noexcept {
  static const auto* const value = std::getenv("SOLVER_NORMAL_AAT_EPOCH_FILE");
  return value;
}

struct Sink {
  std::mutex mutex;
  std::ofstream out;
  std::size_t next_id = 0;

  Sink() {
    const auto* name = path();
    std::error_code error;
    if (!name || !*name || std::filesystem::exists(name, error) || error) return;
    out.open(name, std::ios::out | std::ios::binary);
    out.imbue(std::locale::classic());
    out.precision(std::numeric_limits<double>::max_digits10);
  }
};

inline Sink& sink() {
  static Sink value;
  return value;
}

inline void require(bool condition) {
  if (!condition) throw std::logic_error("AAT 世代观测结构无效");
}

struct Structure {
  std::vector<Index> first_rows, parent, storage;
};

inline Structure describe(const Pattern& pattern) {
  require(!pattern.starts.empty() && !pattern.super.empty() &&
      pattern.transpose_starts.size() == pattern.dimension + 1 &&
      pattern.super.size() == pattern.super_rows.size());
  const auto columns = pattern.starts.size() - 1;
  const auto count = static_cast<Index>(pattern.rows.size());
  require(pattern.starts.front() == 0 && pattern.starts.back() == count &&
      pattern.transpose_starts.front() == 0 && pattern.transpose_starts.back() == count &&
      pattern.transpose_rows.size() == pattern.rows.size() && pattern.primal_columns <= columns);
  Structure structure{std::vector<Index>(columns, -1),
      std::vector<Index>(pattern.dimension, -1), std::vector<Index>(pattern.dimension)};
  for (std::size_t col = 0; col < columns; ++col) {
    const auto start = pattern.starts[col], end = pattern.starts[col + 1];
    require(start >= 0 && start <= end && end <= count);
    if (start < end) {
      const auto row = pattern.rows[static_cast<std::size_t>(start)];
      require(row >= 0 && static_cast<std::size_t>(row) < pattern.dimension);
      structure.first_rows[col] = row;
    }
  }
  // 逐行读原矩形结构。每个源列相邻的支持点由最后一行和祖先路径连接，
  // 得到同一固定排列下 C C^T 的符号消元树，完全避免显式形成 Gram。
  std::vector<Index> before(columns, -1), ancestor(pattern.dimension, -1);
  for (std::size_t row = 0; row < pattern.dimension; ++row) {
    const auto start = pattern.transpose_starts[row], end = pattern.transpose_starts[row + 1];
    require(start >= 0 && start <= end && end <= count);
    const auto current = static_cast<Index>(row);
    for (auto entry = start; entry < end; ++entry) {
      const auto source = pattern.transpose_rows[static_cast<std::size_t>(entry)];
      require(source >= 0 && static_cast<std::size_t>(source) < columns);
      auto& prev = before[static_cast<std::size_t>(source)];
      auto node = prev;
      while (node >= 0 && node < current) {
        const auto pos = static_cast<std::size_t>(node);
        const auto next = ancestor[pos];
        ancestor[pos] = current;
        if (next < 0) structure.parent[pos] = current;
        node = next;
      }
      prev = current;
    }
  }
  require(pattern.super.front() == 0 &&
      static_cast<std::size_t>(pattern.super.back()) == pattern.dimension &&
      pattern.super_rows.front() == 0);
  std::size_t slots = 0;
  for (std::size_t node = 0; node + 1 < pattern.super.size(); ++node) {
    const auto first = pattern.super[node], end = pattern.super[node + 1];
    const auto rows = pattern.super_rows[node + 1] - pattern.super_rows[node];
    require(first >= 0 && end > first && static_cast<std::size_t>(end) <= pattern.dimension &&
        rows >= end - first && static_cast<std::size_t>(rows) <= pattern.dimension);
    const auto width = static_cast<std::size_t>(end - first);
    require(width <= (pattern.xsize - slots) / static_cast<std::size_t>(rows));
    slots += width * static_cast<std::size_t>(rows);
    for (auto col = first; col < end; ++col) structure.storage[static_cast<std::size_t>(col)] = rows;
  }
  require(slots == pattern.xsize);
  return structure;
}

struct Ray {
  std::optional<double> ratio, drift;
  std::optional<bool> negative;
};

struct Column {
  Ray actual, unscaled;
  std::size_t sign_flips = 0, zero_changes = 0;
};

template <class Old, class New>
Ray compare(std::size_t begin, std::size_t end, Old old_value, New new_value) {
  long double old_max = 0, next_max = 0;
  auto anchor = begin;
  for (auto slot = begin; slot < end; ++slot) {
    const auto previous = std::abs(old_value(slot));
    const auto next = std::abs(new_value(slot));
    if (!std::isfinite(previous) || !std::isfinite(next)) return {};
    if (previous > old_max) {
      old_max = previous;
      anchor = slot;
    }
    next_max = std::max(next_max, next);
  }
  if (old_max == 0 && next_max == 0) return {{}, 0.0, {}};
  if (old_max == 0 || next_max == 0 || new_value(anchor) == 0) return {};
  // 用归一化后的数值算仿射射线偏差，避免原量级的乘法溢出。
  const auto multiplier = new_value(anchor) / old_value(anchor);
  const auto squared = static_cast<double>(multiplier * multiplier);
  const auto normalized_multiplier = (new_value(anchor) / next_max) / (old_value(anchor) / old_max);
  if (!(squared > 0) || !std::isfinite(squared) || !std::isfinite(normalized_multiplier)) return {};
  long double maximum = 0;
  for (auto slot = begin; slot < end; ++slot) {
    const auto difference = new_value(slot) / next_max - normalized_multiplier * (old_value(slot) / old_max);
    maximum = std::max(maximum, std::abs(difference));
  }
  return {squared, static_cast<double>(maximum), multiplier < 0};
}

template <class Write>
void array(std::ostream& out, std::size_t count, Write write) {
  out << '[';
  for (std::size_t i = 0; i < count; ++i) {
    if (i != 0) out << ',';
    write(i);
  }
  out << ']';
}

template <class T>
void nullable(std::ostream& out, std::optional<T> value) {
  if (value) out << *value;
  else out << "null";
}

}  // 命名空间 implementation

class Trace {
 public:
  bool enabled() const noexcept {
    const auto* name = implementation::path();
    return name && *name && !failed_;
  }

  template <class Numeric>
  int time_numeric(Numeric numeric) {
    if (!enabled()) return numeric();
    const auto begin = std::chrono::steady_clock::now();
    const auto result = numeric();
    numeric_seconds_ = std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
    return result;
  }

  // 只记录已成功并通过正式因子检验的世代。观察失败与数值分解结果独立。
  void accepted(const Pattern& pattern, std::span<const double> values,
      std::span<const Index> dual_coordinates, std::span<const Index> row_inverse) noexcept {
    if (!enabled()) return;
    try {
      record(pattern, values, dual_coordinates, row_inverse);
    } catch (...) {
      failed_ = true;
      try {
        auto& sink = implementation::sink();
        std::lock_guard guard(sink.mutex);
        if (sink.out) sink.out << "{\"type\":\"error\",\"id\":" << id_ << "}\n";
      } catch (...) {
        // 观测路径无法写入时，外部驱动按边车缺失或不完整判定。
      }
    }
  }

 private:
  std::vector<double> previous_, previous_scales_;
  std::size_t id_ = 0, epoch_ = 0;
  double numeric_seconds_ = 0;
  bool failed_ = false;

  void record(const Pattern& pattern, std::span<const double> values,
      std::span<const Index> dual_coordinates, std::span<const Index> row_inverse) {
    using namespace implementation;
    auto& target = sink();
    std::lock_guard guard(target.mutex);
    auto& out = target.out;
    if (!out.is_open() || !out) {
      failed_ = true;
      return;
    }
    require(pattern.rows.size() == values.size() && pattern.dimension == dual_coordinates.size() &&
        pattern.dimension == row_inverse.size() && std::isfinite(numeric_seconds_) &&
        numeric_seconds_ >= 0);
    std::vector<double> scales;
    if (!active_equilibration.empty()) {
      scales.resize(pattern.dimension);
      for (std::size_t row = 0; row < pattern.dimension; ++row) {
        const auto source = static_cast<std::size_t>(dual_coordinates[row]);
        const auto destination = static_cast<std::size_t>(row_inverse[row]);
        require(source < active_equilibration.size() && destination < scales.size() &&
            scales[destination] == 0 && std::isfinite(active_equilibration[source]) &&
            active_equilibration[source] > 0);
        scales[destination] = active_equilibration[source];
      }
    }
    std::vector<Column> comparisons;
    if (epoch_ == 0) {
      const auto structure = describe(pattern);
      id_ = target.next_id++;
      out << "{\"type\":\"structure\",\"id\":" << id_ << ",\"dimension\":" << pattern.dimension
          << ",\"xsize\":" << pattern.xsize << ",\"primal_columns\":" << pattern.primal_columns << ",\"columns\":";
      array(out, structure.first_rows.size(), [&](auto i) { out << structure.first_rows[i]; });
      out << ",\"parent\":";
      array(out, structure.parent.size(), [&](auto i) { out << structure.parent[i]; });
      out << ",\"storage\":";
      array(out, structure.storage.size(), [&](auto i) { out << structure.storage[i]; });
      out << "}\n";
    } else {
      require(previous_.size() == values.size());
      comparisons.resize(pattern.starts.size() - 1);
      const auto unscale = [&](std::span<const double> source, const std::vector<double>& row_scales,
                               std::size_t slot) {
        const long double value = source[slot];
        return row_scales.empty() ? value
            : value / row_scales[static_cast<std::size_t>(pattern.rows[slot])];
      };
      for (std::size_t col = 0; col < comparisons.size(); ++col) {
        auto& row = comparisons[col];
        const auto first = static_cast<std::size_t>(pattern.starts[col]);
        const auto end = static_cast<std::size_t>(pattern.starts[col + 1]);
        for (auto slot = first; slot < end; ++slot) {
          const auto old = previous_[slot], next = values[slot];
          if ((old == 0) != (next == 0)) ++row.zero_changes;
          else if (old != 0 && std::signbit(old) != std::signbit(next)) ++row.sign_flips;
        }
        row.actual = compare(first, end,
            [&](auto slot) -> long double { return previous_[slot]; },
            [&](auto slot) -> long double { return values[slot]; });
        row.unscaled = scales.empty() && previous_scales_.empty() ? row.actual : compare(first, end,
            [&](auto slot) { return unscale(previous_, previous_scales_, slot); },
            [&](auto slot) { return unscale(values, scales, slot); });
      }
    }
    out << "{\"type\":\"epoch\",\"id\":" << id_ << ",\"epoch\":" << epoch_
        << ",\"numeric_seconds\":" << numeric_seconds_
        << ",\"equilibrated\":" << (scales.empty() ? "false" : "true") << ",\"ratios\":";
    array(out, comparisons.size(), [&](auto i) { nullable(out, comparisons[i].actual.ratio); });
    out << ",\"ray_drifts\":";
    array(out, comparisons.size(), [&](auto i) { nullable(out, comparisons[i].actual.drift); });
    out << ",\"sign_flips\":";
    array(out, comparisons.size(), [&](auto i) { out << comparisons[i].sign_flips; });
    out << ",\"zero_changes\":";
    array(out, comparisons.size(), [&](auto i) { out << comparisons[i].zero_changes; });
    out << ",\"negative_ratio\":";
    array(out, comparisons.size(), [&](auto i) {
      const auto sign = comparisons[i].actual.negative;
      if (sign) out << (*sign ? "true" : "false");
      else out << "null";
    });
    out << ",\"row_unscaled_ratios\":";
    array(out, comparisons.size(), [&](auto i) { nullable(out, comparisons[i].unscaled.ratio); });
    out << ",\"row_unscaled_ray_drifts\":";
    array(out, comparisons.size(), [&](auto i) { nullable(out, comparisons[i].unscaled.drift); });
    out << "}\n";
    if (!out) {
      failed_ = true;
      return;
    }
    previous_.assign(values.begin(), values.end());
    previous_scales_.swap(scales);
    ++epoch_;
  }
};

}  // 命名空间 solver::detail::normal_aat_epoch_observation

