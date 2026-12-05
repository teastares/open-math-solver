#pragma once

#include "solver/detail/normal_aat_epoch_observation.hpp"

#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <locale>
#include <mutex>
#include <span>

namespace solver::detail::normal_aat_block_observation {

using normal_aat_epoch_observation::Index;
using normal_aat_epoch_observation::Pattern;

struct Structure {
  Pattern matrix;
  std::size_t maxcsize;
  std::span<const Index> s, px, colcount;
};

namespace implementation {

inline const char* path() noexcept {
  static const auto* const value = std::getenv("SOLVER_NORMAL_AAT_BLOCK_FILE");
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
  static Sink result;
  return result;
}

inline void write_structure(std::ostream& out, std::size_t id, const Structure& structure) {
  const auto& matrix = structure.matrix;
  const auto details = normal_aat_epoch_observation::implementation::describe(matrix);
  if (structure.colcount.size() != matrix.dimension || structure.px.size() != matrix.super.size() ||
      structure.px.front() != 0 || static_cast<std::size_t>(structure.px.back()) != matrix.xsize ||
      static_cast<std::size_t>(matrix.super_rows.back()) != structure.s.size()) {
    throw std::logic_error("AAT 分块观察的因子槽布局无效");
  }

  out << "{\"type\":\"structure\",\"id\":" << id << ",\"dimension\":" << matrix.dimension
      << ",\"xsize\":" << matrix.xsize << ",\"maxcsize\":" << structure.maxcsize
      << ",\"primal_columns\":" << matrix.primal_columns;
  const auto write = [&](const char* key, std::span<const Index> values) {
    out << ",\"" << key << "\":";
    normal_aat_epoch_observation::implementation::array(
        out, values.size(), [&](auto i) { out << values[i]; });
  };
  write("starts", matrix.starts);
  write("rows", matrix.rows);
  write("super", matrix.super);
  write("pi", matrix.super_rows);
  write("s", structure.s);
  write("px", structure.px);
  write("colcount", structure.colcount);
  write("parent", details.parent);
  out << "}\n";
}

}  // 命名空间 implementation

class Trace {
 public:
  bool enabled() const noexcept {
    const auto* name = implementation::path();
    return name && *name && !failed_;
  }

  template<class Numeric>
  int time_numeric(Numeric numeric) {
    if (!enabled()) return numeric();
    const auto begin = std::chrono::steady_clock::now();
    const auto result = numeric();
    numeric_seconds_ = std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
    return result;
  }

  // 仅收集已通过原有数值及预算检查的世代；输出失败不改变分解结果。
  void accepted(const Structure& structure) noexcept {
    if (!enabled()) return;
    try {
      auto& sink = implementation::sink();
      std::lock_guard guard(sink.mutex);
      auto& out = sink.out;
      if (!out || !out.is_open()) {
        failed_ = true;
        return;
      }
      if (!std::isfinite(numeric_seconds_) || numeric_seconds_ < 0)
        throw std::logic_error("AAT 分块观察的计时无效");
      if (epoch_ == 0) {
        id_ = sink.next_id++;
        implementation::write_structure(out, id_, structure);
      }
      out << "{\"type\":\"epoch\",\"id\":" << id_ << ",\"epoch\":" << epoch_
          << ",\"numeric_seconds\":" << numeric_seconds_ << "}\n";
      if (out) ++epoch_;
      else failed_ = true;
    } catch (...) {
      record_error();
    }
  }

  void record_error() noexcept {
    if (!enabled()) return;
    failed_ = true;
    try {
      auto& sink = implementation::sink();
      std::lock_guard guard(sink.mutex);
      if (sink.out) sink.out << "{\"type\":\"error\",\"id\":" << id_ << "}\n";
    } catch (...) {
      // 诊断输出不可用时，驱动按缺失或不完整侧文件判定。
    }
  }

 private:
  std::size_t id_ = 0, epoch_ = 0;
  double numeric_seconds_ = 0;
  bool failed_ = false;
};

}  // 命名空间 solver::detail::normal_aat_block_observation
