// 延续第 211 轮的锁定矩形读取、自然符号分析、位级参考与原坐标残差。
#include "cholmod_aat_pattern.hpp"
#include "../explicit_lower_gram.hpp"
#include "baspacho/baspacho/Solver.h"

#include <cholmod.h>

#include <algorithm>
#include <array>
#include <bit>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

extern "C" int solver_cholmod_aat_numeric(cholmod_sparse*, cholmod_sparse*, double[2],
    cholmod_factor*, cholmod_common*, const std::uint32_t*);
extern "C" char* openblas_get_corename();
extern "C" int openblas_get_parallel();
extern "C" void openblas_set_num_threads(int);
extern "C" int openblas_get_num_threads();

namespace {

using Index = std::int64_t;
using Clock = std::chrono::steady_clock;
using Rhs = std::array<std::vector<double>, 3>;
constexpr std::size_t structural_budget = 16'777'216;
constexpr std::array roles{"constant", "affine", "corrector"};
constexpr std::array<std::string_view, 6> orders{"ABC", "BCA", "CAB", "ACB", "CBA", "BAC"};

void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

struct Header {
  std::uint64_t nrow, ncol, nnz, epoch;
  friend bool operator==(const Header&, const Header&) = default;
};

template<class T>
std::vector<T> read_array(std::istream& input, std::size_t count) {
  std::vector<T> result(count);
  const auto bytes = static_cast<std::streamsize>(result.size() * sizeof(T));
  if (bytes) {
    input.read(reinterpret_cast<char*>(result.data()), bytes);
    require(input.gcount() == bytes, "数值重放原件长度不足");
  }
  return result;
}

Header read_header(std::istream& input, std::string_view expected_magic) {
  std::array<char, 8> magic{};
  input.read(magic.data(), static_cast<std::streamsize>(magic.size()));
  require(std::string_view(magic.data(), magic.size()) == expected_magic, "数值重放原件格式不符");
  const auto words = read_array<std::uint64_t>(input, 4);
  const Header header{words[0], words[1], words[2], words[3]};
  require(header.nrow > 0 && header.nrow <= structural_budget && header.ncol >= header.nrow &&
          header.ncol <= structural_budget && header.nnz >= header.nrow &&
          header.nnz <= structural_budget && header.epoch > 0, "数值重放头的维数或成功世代无效");
  return header;
}

bool finite(std::span<const double> data) {
  return std::all_of(data.begin(), data.end(), [](double value) { return std::isfinite(value); });
}

Rhs read_rhs(std::istream& input, std::size_t rows) {
  Rhs result;
  for (auto& vector : result) {
    vector = read_array<double>(input, rows);
    require(finite(vector), "右端或基准解非有限");
  }
  require(input.peek() == std::char_traits<char>::eof() && input.eof() && !input.bad(),
          "数值重放原件包含额外数据或读取失败");
  return result;
}

struct Capture {
  Header header;
  std::vector<Index> starts, rows;
  std::vector<double> values;
  Rhs rhs;
};

Capture read_capture(const char* path) {
  std::ifstream input(path, std::ios::binary);
  require(input.is_open(), "无法打开矩形值和右端快照");
  const auto header = read_header(input, "R211NUM1");
  const auto cols = static_cast<std::size_t>(header.ncol);
  const auto rows = static_cast<std::size_t>(header.nrow);
  const auto nonzeros = static_cast<std::size_t>(header.nnz);
  Capture result{header, read_array<Index>(input, cols + 1), read_array<Index>(input, nonzeros),
                 read_array<double>(input, nonzeros), read_rhs(input, rows)};
  require(result.starts.front() == 0 && result.starts.back() == static_cast<Index>(nonzeros) &&
          std::is_sorted(result.starts.begin(), result.starts.end()) && finite(result.values),
          "矩形列指针或系数无效");
  std::vector<bool> regularizer_seen(rows);
  for (std::size_t col = 0; col < cols; ++col) {
    const auto begin = static_cast<std::size_t>(result.starts[col]);
    const auto end = static_cast<std::size_t>(result.starts[col + 1]);
    Index previous = -1;
    for (auto i = begin; i < end; ++i) {
      require(result.rows[i] > previous && result.rows[i] < static_cast<Index>(rows),
              "矩形列的行索引无效、重复或未排序");
      previous = result.rows[i];
    }
    if (col < cols - rows) continue;
    require(end == begin + 1 && result.values[begin] > 0, "矩形尾部缺少正则对角列");
    const auto row = static_cast<std::size_t>(result.rows[begin]);
    require(!regularizer_seen[row], "矩形尾部正则对角重复");
    regularizer_seen[row] = true;
  }
  return result;
}

Rhs read_reference(const char* path, const Header& expected) {
  std::ifstream input(path, std::ios::binary);
  require(input.is_open(), "无法打开基准解快照");
  require(read_header(input, "R211REF1") == expected, "基准解与矩形来源不是同一成功世代");
  return read_rhs(input, static_cast<std::size_t>(expected.nrow));
}

std::int64_t since(Clock::time_point start) {
  return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - start).count();
}

struct Result {
  bool explicit_attempted = false, explicit_used = false, fallback = false;
  bool baspacho = false, nonpositive_input_diagonal = false;
  std::optional<std::int64_t> perturbed_pivots = 0, factor_nonzeros;
  std::int64_t gram_ns = 0, factor_ns = 0, factor_check_ns = 0;
  int factor_status = CHOLMOD_OK, factor_return = 0;
  std::size_t minor = 0;
  bool factor_ok = false, blas_ok = false;
  std::array<std::int64_t, 3> solve_ns{};
  std::array<bool, 3> solve_ok{};
  std::array<int, 3> solve_status{};
  Rhs answers;
  bool complete() const {
    return factor_ok && std::all_of(solve_ok.begin(), solve_ok.end(), [](bool value) { return value; });
  }
};

class NativeAat {
 public:
  NativeAat(const Capture& capture, bool explicit_gram, bool timed)
    : timed_(timed), capture_values_(capture.values) {
    const auto& shape = capture.header;
    require(cholmod_l_start(&common_) != 0, "CHOLMOD 初始化失败");
    try {
      common_.print = 0;
      common_.error_handler = nullptr;
      common_.supernodal = CHOLMOD_SUPERNODAL;
      common_.nmethods = 1;
      common_.method[0].ordering = CHOLMOD_NATURAL;
      common_.postorder = 0;
      common_.final_asis = 1;
      common_.useGPU = 0;
      common_.nthreads_max = 1;
      common_.dbound = 0;
      common_.sbound = 0;
      common_.quick_return_if_not_posdef = 1;

      matrix_.nrow = shape.nrow;
      matrix_.ncol = shape.ncol;
      matrix_.nzmax = shape.nnz;
      matrix_.p = const_cast<Index*>(capture.starts.data());
      matrix_.i = const_cast<Index*>(capture.rows.data());
      matrix_.itype = CHOLMOD_LONG;
      matrix_.xtype = CHOLMOD_PATTERN;
      matrix_.dtype = CHOLMOD_DOUBLE;
      matrix_.sorted = matrix_.packed = 1;

      const auto start = time_start();
      factor_ = cholmod_l_analyze(&matrix_, &common_);
      analysis_ns = time_since(start);
      require(factor_ && common_.status == CHOLMOD_OK && factor_->is_super &&
              factor_->itype == CHOLMOD_LONG && factor_->n == shape.nrow &&
              factor_->xsize <= structural_budget && factor_->Perm, "CHOLMOD 符号因子不符");
      const auto* permutation = static_cast<const Index*>(factor_->Perm);
      for (std::size_t row = 0; row < matrix_.nrow; ++row)
        require(permutation[row] == static_cast<Index>(row), "CHOLMOD 改变输入自然排列");
      const auto pattern_start = time_start();
      transpose_pattern_ = solver::detail::cholmod_aat::build_transpose_pattern(
          shape.nrow, shape.ncol, capture.starts, capture.rows, structural_budget, {});
      if (explicit_gram) {
        explicit_gram_.emplace(capture.starts, capture.rows, transpose_pattern_.starts,
            transpose_pattern_.rows, transpose_pattern_.source_slots, factor_->xsize);
        gram_.nrow = gram_.ncol = shape.nrow;
        gram_.nzmax = explicit_gram_->rows().size();
        gram_.p = const_cast<Index*>(explicit_gram_->starts().data());
        gram_.i = const_cast<Index*>(explicit_gram_->rows().data());
        gram_.x = const_cast<double*>(explicit_gram_->values().data());
        gram_.stype = -1;
        gram_.itype = CHOLMOD_LONG;
        gram_.xtype = CHOLMOD_REAL;
        gram_.dtype = CHOLMOD_DOUBLE;
        gram_.sorted = gram_.packed = 1;
      }
      pattern_ns = time_since(pattern_start);
      transpose_ = matrix_;
      transpose_.nrow = matrix_.ncol;
      transpose_.ncol = matrix_.nrow;
      transpose_.p = transpose_pattern_.starts.data();
      transpose_.i = transpose_pattern_.rows.data();
      transpose_.xtype = CHOLMOD_REAL;
      matrix_.xtype = CHOLMOD_REAL;
      matrix_.x = const_cast<double*>(capture.values.data());
    } catch (...) {
      dispose();
      throw;
    }
  }
  NativeAat(const NativeAat&) = delete;
  NativeAat& operator=(const NativeAat&) = delete;
  ~NativeAat() { dispose(); }

  std::size_t factor_slots() const { return factor_->xsize; }
  std::size_t supernodes() const { return factor_->nsuper; }
  std::int64_t analysis_ns = 0, pattern_ns = 0;
  bool pattern_ready() const { return explicit_gram_.has_value(); }
  const r243::ExplicitLowerGram* explicit_gram() const { return explicit_gram_ ? &*explicit_gram_ : nullptr; }
  std::size_t gram_nnz() const { return gram_.nzmax; }
  std::size_t gram_bytes() const {
    if (!explicit_gram_) return 0;
    return (explicit_gram_->starts().size() + matrix_.nrow) * sizeof(Index) +
        explicit_gram_->rows().size() * sizeof(Index) +
        explicit_gram_->values().size() * sizeof(double);
  }
  std::uint64_t products_per_update() const {
    return explicit_gram_ ? explicit_gram_->products_per_update() : 0;
  }

  bool same_symbolic(const NativeAat& other) const {
    const auto& a = *factor_;
    const auto& b = *other.factor_;
    if (a.n != b.n || a.nsuper != b.nsuper || a.ssize != b.ssize || a.xsize != b.xsize ||
        a.maxcsize != b.maxcsize || a.maxesize != b.maxesize) return false;
    const auto equal = [](const void* left, const void* right, std::size_t count) {
      return left && right && std::memcmp(left, right, count * sizeof(Index)) == 0;
    };
    return equal(a.Perm, b.Perm, a.n) && equal(a.ColCount, b.ColCount, a.n) &&
        equal(a.super, b.super, a.nsuper + 1) && equal(a.pi, b.pi, a.nsuper + 1) &&
        equal(a.px, b.px, a.nsuper + 1) && equal(a.s, b.s, a.ssize);
  }

  std::span<const double> factor_values() const {
    require(factor_->x != nullptr && factor_->xtype == CHOLMOD_REAL && factor_->dtype == CHOLMOD_DOUBLE,
            "数值因子没有完整可复现的双精度存储");
    return {static_cast<const double*>(factor_->x), factor_->xsize};
  }

  void stop_measuring() { timed_ = false; }

  Result measure(const Rhs& rhs, double shift = 0) {
    Result output;
    double beta[2]{shift, 0};
    if (explicit_gram_) {
      output.explicit_attempted = true;
      const auto gram_start = time_start();
      const bool assembled = explicit_gram_->update(capture_values_);
      output.gram_ns = time_since(gram_start);
      if (!assembled) {
        output.factor_status = CHOLMOD_INVALID;
        return output;
      }
      output.explicit_used = true;
    }
    auto start = time_start();
    if (output.explicit_used) {
      output.factor_return = cholmod_l_super_numeric(&gram_, nullptr, beta, factor_, &common_);
    } else {
      output.factor_return = solver_cholmod_aat_numeric(&matrix_, &transpose_, beta,
          factor_, &common_, transpose_pattern_.source_slots.data());
    }
    output.factor_ns = time_since(start);
    output.factor_status = common_.status;
    output.minor = factor_->minor;
    output.blas_ok = common_.blas_ok != 0;
    start = time_start();
    output.factor_ok = output.factor_return && output.factor_status == CHOLMOD_OK && output.blas_ok &&
                       factor_->minor == factor_->n && finite_factor();
    output.factor_check_ns = time_since(start);
    if (!output.factor_ok) return output;
    for (std::size_t i = 0; i < roles.size(); ++i) {
      cholmod_dense input{};
      input.nrow = input.d = input.nzmax = matrix_.nrow;
      input.ncol = 1;
      input.x = const_cast<double*>(rhs[i].data());
      input.xtype = CHOLMOD_REAL;
      input.dtype = CHOLMOD_DOUBLE;
      start = time_start();
      const int solved = cholmod_l_solve2(CHOLMOD_A, factor_, &input, nullptr, &answer_, nullptr,
                                          &work_, &extra_, &common_);
      output.solve_ns[i] = time_since(start);
      output.solve_status[i] = common_.status;
      if (!solved || output.solve_status[i] != CHOLMOD_OK || !answer_ || !answer_->x ||
          answer_->nrow != matrix_.nrow || answer_->ncol != 1 ||
          answer_->xtype != CHOLMOD_REAL || answer_->dtype != CHOLMOD_DOUBLE) break;
      const auto* values = static_cast<const double*>(answer_->x);
      if (!finite({values, matrix_.nrow})) break;
      output.answers[i].assign(values, values + matrix_.nrow);
      output.solve_ok[i] = true;
    }
    return output;
  }

 private:
  Clock::time_point time_start() const { return timed_ ? Clock::now() : Clock::time_point{}; }
  std::int64_t time_since(Clock::time_point start) const { return timed_ ? since(start) : 0; }

  void dispose() {
    cholmod_l_free_dense(&answer_, &common_);
    cholmod_l_free_dense(&work_, &common_);
    cholmod_l_free_dense(&extra_, &common_);
    cholmod_l_free_factor(&factor_, &common_);
    cholmod_l_finish(&common_);
  }

  bool finite_factor() const {
    const auto& f = *factor_;
    if (!f.is_super || !f.is_ll || f.itype != CHOLMOD_LONG || f.xtype != CHOLMOD_REAL ||
        f.dtype != CHOLMOD_DOUBLE || !f.x || !f.super || !f.pi || !f.px) return false;
    const auto* super = static_cast<const Index*>(f.super);
    const auto* pointers = static_cast<const Index*>(f.pi);
    const auto* offsets = static_cast<const Index*>(f.px);
    const auto* values = static_cast<const double*>(f.x);
    for (std::size_t j = 0; j < f.nsuper; ++j) {
      const auto cols = super[j + 1] - super[j];
      const auto rows = pointers[j + 1] - pointers[j];
      const auto offset = offsets[j];
      if (cols <= 0 || rows < cols || offset < 0 || static_cast<std::size_t>(offset) > f.xsize ||
          static_cast<std::size_t>(cols) > (f.xsize - static_cast<std::size_t>(offset)) /
              static_cast<std::size_t>(rows)) return false;
      for (Index col = 0; col < cols; ++col) {
        const auto base = offset + col * rows;
        if (!(values[base + col] > 0) || !finite({values + base + col, static_cast<std::size_t>(rows - col)}))
          return false;
      }
    }
    return true;
  }

  bool timed_;
  std::span<const double> capture_values_;
  cholmod_common common_{};
  cholmod_sparse matrix_{}, transpose_{}, gram_{};
  cholmod_factor* factor_ = nullptr;
  cholmod_dense* answer_ = nullptr;
  cholmod_dense* work_ = nullptr;
  cholmod_dense* extra_ = nullptr;
  solver::detail::cholmod_aat::TransposePattern transpose_pattern_;
  std::optional<r243::ExplicitLowerGram> explicit_gram_;
};


class BaSpaChoSpd {
 public:
  BaSpaChoSpd(const Capture& capture, bool timed)
      : timed_(timed), capture_values_(capture.values) {
    const auto n = static_cast<std::size_t>(capture.header.nrow);
    auto start = time_start();
    bool symbolic_started = false;
    try {
      // 显式 Gram 借用转置索引，索引必须和数值回放对象同寿命。
      transpose_pattern_ = solver::detail::cholmod_aat::build_transpose_pattern(
          n, capture.header.ncol, capture.starts, capture.rows, structural_budget, {});
      gram_.emplace(capture.starts, capture.rows, transpose_pattern_.starts,
          transpose_pattern_.rows, transpose_pattern_.source_slots, structural_budget);
      // Gram 按下三角 CSC 保存。BaSpaCho 的符号接口接收同一三角的 CSR。
      const auto& starts = gram_->starts();
      const auto& rows = gram_->rows();
      std::vector<Index> row_starts(n + 1), columns(rows.size());
      for (const auto row : rows) ++row_starts[static_cast<std::size_t>(row) + 1];
      std::partial_sum(row_starts.begin(), row_starts.end(), row_starts.begin());
      auto next = row_starts;
      for (std::size_t col = 0; col < n; ++col) {
        const auto begin = static_cast<std::size_t>(starts[col]);
        const auto end = static_cast<std::size_t>(starts[col + 1]);
        require(begin != end && rows[begin] == static_cast<Index>(col), "显式 Gram 缺少正则对角");
        for (auto p = begin; p < end; ++p)
          columns[static_cast<std::size_t>(next[static_cast<std::size_t>(rows[p])]++)] = static_cast<Index>(col);
      }
      pattern_ns = time_since(start);

      symbolic_started = true;
      start = time_start();
      const BaSpaCho::SparseStructure structure(std::move(row_starts), std::move(columns));
      const std::vector<Index> param_sizes(n, 1);
      BaSpaCho::Settings settings;
      settings.numThreads = 1;
      settings.backend = BaSpaCho::BackendFast;
      settings.addFillPolicy = BaSpaCho::AddFillComplete;
      settings.findSparseEliminationRanges = false;
      auto factor = BaSpaCho::createSolver(settings, param_sizes, structure);
      require(factor && factor->order() == static_cast<Index>(n) &&
              factor->canFactorUpToSpan() == static_cast<Index>(n), "BaSpaCho 符号分解覆盖不足");
      const auto& order = factor->paramToSpan();
      require(order.size() == n, "BaSpaCho 排列长度不符");
      std::vector<bool> seen(n);
      for (const auto slot : order) {
        require(slot >= 0 && static_cast<std::size_t>(slot) < n && !seen[static_cast<std::size_t>(slot)],
                "BaSpaCho 内部排列无效");
        seen[static_cast<std::size_t>(slot)] = true;
      }

      const auto storage_size = factor->dataSize();
      if (storage_size <= 0 || static_cast<std::uint64_t>(storage_size) > structural_budget)
        throw std::length_error("BaSpaCho 数值因子超过结构预算");
      const auto checked_offset = [&](Index offset) {
        require(offset >= 0 && offset < storage_size, "BaSpaCho 数值数据偏移越界");
        return static_cast<std::size_t>(offset);
      };
      const auto accessor = factor->accessor();
      scatter_.resize(rows.size());
      diagonal_.resize(n);
      for (std::size_t col = 0; col < n; ++col) {
        const auto col_index = static_cast<Index>(col);
        diagonal_[col] = checked_offset(accessor.diagBlockOffset(col_index).first);
        for (auto p = static_cast<std::size_t>(starts[col]); p < static_cast<std::size_t>(starts[col + 1]); ++p)
          scatter_[p] = checked_offset(std::get<0>(accessor.blockOffset(rows[p], col_index)));
        require(diagonal_[col] == scatter_[static_cast<std::size_t>(starts[col])],
                "BaSpaCho 对角位置与稀疏装配不一致");
      }
      numeric_.resize(static_cast<std::size_t>(storage_size));
      solve_work_.resize(n);
      factor_ = std::move(factor);
    } catch (const std::length_error&) {
      setup_error = "structure_budget";
    } catch (const std::bad_alloc&) {
      setup_error = "allocation_failure";
    } catch (const std::invalid_argument&) {
      setup_error = "invalid_structure";
    } catch (const std::runtime_error&) {
      setup_error = "symbolic_failure";
    }
    if (symbolic_started) analysis_ns = time_since(start);
    else pattern_ns = time_since(start);
  }

  std::int64_t analysis_ns = 0, pattern_ns = 0;
  const char* setup_error = nullptr;
  bool pattern_ready() const { return gram_.has_value(); }
  bool symbolic_ready() const { return static_cast<bool>(factor_); }
  std::size_t gram_nnz() const { return gram_ ? gram_->rows().size() : 0; }
  std::size_t gram_bytes() const {
    if (!gram_) return 0;
    const auto transpose_bytes = (transpose_pattern_.starts.size() + transpose_pattern_.rows.size()) *
        sizeof(Index) + transpose_pattern_.source_slots.size() * sizeof(std::uint32_t);
    return transpose_bytes + (gram_->starts().size() * 2 - 1 + gram_->rows().size()) * sizeof(Index) +
        gram_->values().size() * sizeof(double) +
        (scatter_.size() + diagonal_.size()) * sizeof(std::size_t);
  }
  std::size_t factor_storage_slots() const { return numeric_.size(); }
  std::size_t solve_workspace_entries() const { return solve_work_.size(); }
  std::uint64_t products_per_update() const { return gram_ ? gram_->products_per_update() : 0; }
  const r243::ExplicitLowerGram* explicit_gram() const { return gram_ ? &*gram_ : nullptr; }
  std::span<const Index> actual_inverse_order() const {
    return factor_ ? std::span<const Index>(factor_->paramToSpan()) : std::span<const Index>{};
  }

  void stop_measuring() { timed_ = false; }

  Result measure(const Rhs& rhs, double shift = 0) {
    Result result;
    result.baspacho = true;
    result.perturbed_pivots.reset();
    result.factor_status = CHOLMOD_INVALID;
    if (!factor_) return result;

    result.explicit_attempted = true;
    auto start = time_start();
    const bool assembled = gram_->update(capture_values_);
    if (assembled) {
      // 该存储由上次分解原地覆盖，新一代必须清空所有填充位。
      std::fill(numeric_.begin(), numeric_.end(), 0.0);
      const auto& lower = gram_->values();
      for (std::size_t p = 0; p < lower.size(); ++p) numeric_[scatter_[p]] = lower[p];
      for (const auto slot : diagonal_) {
        if (shift != 0) numeric_[slot] += shift;
        result.nonpositive_input_diagonal |= !(numeric_[slot] > 0) || !std::isfinite(numeric_[slot]);
      }
    }
    result.gram_ns = time_since(start);
    if (!assembled) return result;
    result.explicit_used = true;
    if (result.nonpositive_input_diagonal) return result;

    start = time_start();
    try {
      factor_->factor(numeric_.data());
      result.factor_return = 1;
    } catch (const std::domain_error&) {
      result.factor_status = CHOLMOD_NOT_POSDEF;
    } catch (const std::bad_alloc&) {
      result.factor_status = CHOLMOD_OUT_OF_MEMORY;
    } catch (const std::runtime_error&) {
      result.factor_status = CHOLMOD_INVALID;
    }
    result.factor_ns = time_since(start);
    if (!result.factor_return) return result;

    start = time_start();
    const bool all_finite = finite(numeric_);
    const bool positive_diagonal = std::all_of(diagonal_.begin(), diagonal_.end(),
        [&](std::size_t slot) { return numeric_[slot] > 0; });
    result.factor_check_ns = time_since(start);
    if (!all_finite || !positive_diagonal) {
      result.factor_status = CHOLMOD_NOT_POSDEF;
      return result;
    }

    result.factor_status = CHOLMOD_OK;
    result.factor_ok = true;
    result.perturbed_pivots = 0;
    const auto order = actual_inverse_order();
    for (std::size_t i = 0; i < roles.size(); ++i) {
      result.solve_status[i] = CHOLMOD_INVALID;
      start = time_start();
      try {
        std::vector<double> answer(order.size());
        for (std::size_t row = 0; row < order.size(); ++row)
          solve_work_[static_cast<std::size_t>(order[row])] = rhs[i][row];
        factor_->solve(numeric_.data(), solve_work_.data(), static_cast<Index>(order.size()), 1);
        for (std::size_t row = 0; row < order.size(); ++row)
          answer[row] = solve_work_[static_cast<std::size_t>(order[row])];
        if (finite(answer)) {
          result.solve_status[i] = CHOLMOD_OK;
          result.solve_ok[i] = true;
          result.answers[i] = std::move(answer);
        }
      } catch (const std::bad_alloc&) {
        result.solve_status[i] = CHOLMOD_OUT_OF_MEMORY;
      } catch (const std::runtime_error&) {
        result.solve_status[i] = CHOLMOD_INVALID;
      }
      result.solve_ns[i] = time_since(start);
      if (!result.solve_ok[i]) break;
    }
    return result;
  }

 private:
  Clock::time_point time_start() const { return timed_ ? Clock::now() : Clock::time_point{}; }
  std::int64_t time_since(Clock::time_point start) const { return timed_ ? since(start) : 0; }

  bool timed_;
  std::span<const double> capture_values_;
  solver::detail::cholmod_aat::TransposePattern transpose_pattern_;
  std::optional<r243::ExplicitLowerGram> gram_;
  std::vector<std::size_t> scatter_, diagonal_;
  std::vector<double> numeric_, solve_work_;
  BaSpaCho::SolverPtr factor_;
};


struct Error {
  bool finite = true;
  long double absolute = 0, scaled_by_rectangular_majorant = 0;
};

Error residual(const Capture& original, std::span<const double> x, std::span<const double> b) {
  std::vector<long double> product(x.size()), magnitude(x.size());
  for (std::size_t col = 0; col + 1 < original.starts.size(); ++col) {
    long double dot = 0, dot_magnitude = 0;
    for (auto k = original.starts[col]; k < original.starts[col + 1]; ++k) {
      const auto i = static_cast<std::size_t>(k);
      const auto term = static_cast<long double>(original.values[i]) * x[original.rows[i]];
      dot += term;
      dot_magnitude += std::abs(term);
    }
    for (auto k = original.starts[col]; k < original.starts[col + 1]; ++k) {
      const auto i = static_cast<std::size_t>(k), row = static_cast<std::size_t>(original.rows[i]);
      const long double value = original.values[i];
      product[row] += value * dot;
      magnitude[row] += std::abs(value) * dot_magnitude;
    }
  }
  Error result;
  for (std::size_t row = 0; row < b.size(); ++row) {
    const long double defect = std::abs(product[row] - static_cast<long double>(b[row]));
    const long double scale = magnitude[row] + std::abs(static_cast<long double>(b[row]));
    if (!std::isfinite(defect) || !std::isfinite(scale) || (scale == 0 && defect != 0))
      return {.finite = false};
    result.absolute = std::max(result.absolute, defect);
    if (scale > 0) result.scaled_by_rectangular_majorant = std::max(result.scaled_by_rectangular_majorant, defect / scale);
  }
  return result;
}

std::size_t bit_changes(std::span<const double> a, std::span<const double> b) {
  require(a.size() == b.size(), "比较解的维数不匹配");
  std::size_t count = 0;
  for (std::size_t i = 0; i < a.size(); ++i)
    count += std::bit_cast<std::uint64_t>(a[i]) != std::bit_cast<std::uint64_t>(b[i]);
  return count;
}


constexpr long double residual_limit = 1e-9L;

bool print_arm(std::ostream& output, const Result& result, const Capture& capture) {
  output << "{\"gram_ns\":" << result.gram_ns
         << ",\"factor_ns\":" << result.factor_ns << ",\"factor_check_ns\":" << result.factor_check_ns
         << ",\"factor_return\":" << result.factor_return << ",\"factor_status\":" << result.factor_status
         << ",\"factor_ok\":" << result.factor_ok
         << ",\"backend\":\"" << (result.baspacho ? "baspacho" : "cholmod") << "\""
         << ",\"minor\":";
  if (result.baspacho) output << "null";
  else output << result.minor;
  output << ",\"blas_ok\":";
  if (result.baspacho) output << "null";
  else output << result.blas_ok;
  output << ",\"perturbed_pivots\":";
  if (result.perturbed_pivots) output << *result.perturbed_pivots;
  else output << "null";
  output << ",\"negative_pivots\":null,\"factor_nonzeros\":";
  if (result.factor_nonzeros) output << *result.factor_nonzeros;
  else output << "null";
  output << ",\"pivot_observer\":null";
  output << ",\"nonpositive_input_diagonal\":" << result.nonpositive_input_diagonal
         << ",\"explicit_attempted\":" << result.explicit_attempted
         << ",\"explicit_used\":" << result.explicit_used << ",\"fallback\":" << result.fallback
         << ",\"solves\":[";
  bool residuals_pass = result.complete();
  for (std::size_t i = 0; i < roles.size(); ++i) {
    if (i) output << ',';
    output << "{\"role\":\"" << roles[i] << "\",\"ns\":" << result.solve_ns[i]
           << ",\"ok\":" << result.solve_ok[i] << ",\"status\":" << result.solve_status[i];
    if (result.solve_ok[i]) {
      const auto error = residual(capture, result.answers[i], capture.rhs[i]);
      const bool passed = error.finite && error.scaled_by_rectangular_majorant <= residual_limit;
      residuals_pass = residuals_pass && passed;
      output << ",\"residual_finite\":" << error.finite << ",\"residual_pass\":" << passed;
      if (error.finite)
        output << ",\"max_absolute_residual\":" << error.absolute
               << ",\"max_rectangular_majorant_scaled_residual\":" << error.scaled_by_rectangular_majorant;
    }
    output << '}';
  }
  output << "],\"residuals_pass\":" << residuals_pass << '}';
  return residuals_pass;
}


void print_delta(std::ostream& output, const Result& baseline, const Result& other, std::size_t role,
                 const char* bit_key, const char* absolute_key, const char* scaled_key) {
  output << ",\"" << bit_key << "\":";
  if (!baseline.solve_ok[role] || !other.solve_ok[role]) {
    output << "null";
    return;
  }
  const auto& a = baseline.answers[role];
  const auto& b = other.answers[role];
  output << bit_changes(a, b);
  long double absolute = 0, scale = 0;
  for (std::size_t j = 0; j < a.size(); ++j) {
    absolute = std::max(absolute, std::abs(static_cast<long double>(a[j]) - b[j]));
    scale = std::max({scale, std::abs(static_cast<long double>(a[j])),
                      std::abs(static_cast<long double>(b[j]))});
  }
  if (std::isfinite(absolute))
    output << ",\"" << absolute_key << "\":" << absolute
           << ",\"" << scaled_key << "\":" << absolute / std::max(1.0L, scale);
}

struct Comparison {
  bool baseline_residual, cholmod_residual, baspacho_residual, reference_exact;
  bool baspacho_zero_perturbation, coverage;
  bool passed() const {
    return baseline_residual && cholmod_residual && baspacho_residual && reference_exact &&
        baspacho_zero_perturbation && coverage;
  }
};

using Results = std::array<Result, 3>;

Comparison print_comparison(std::ostream& output, const Results& results, const Capture& capture,
                            const Rhs& reference) {
  const auto& [baseline, cholmod, baspacho] = results;
  output << ",\"baseline\":";
  const bool baseline_residual = print_arm(output, baseline, capture);
  output << ",\"explicit_cholmod\":";
  const bool cholmod_residual = print_arm(output, cholmod, capture);
  output << ",\"explicit_baspacho\":";
  const bool baspacho_residual = print_arm(output, baspacho, capture);
  output << ",\"comparisons\":[";
  bool reference_exact = true;
  for (std::size_t i = 0; i < roles.size(); ++i) {
    if (i) output << ',';
    output << "{\"role\":\"" << roles[i] << "\",\"baseline_reference_bit_changes\":";
    if (baseline.solve_ok[i]) {
      const auto changes = bit_changes(baseline.answers[i], reference[i]);
      output << changes;
      reference_exact &= changes == 0;
    } else {
      output << "null";
      reference_exact = false;
    }
    print_delta(output, baseline, cholmod, i, "candidate_baseline_bit_changes", "max_solution_difference",
                "scaled_solution_difference");
    print_delta(output, baseline, baspacho, i, "baspacho_baseline_bit_changes",
                "max_baspacho_solution_difference", "scaled_baspacho_solution_difference");
    output << '}';
  }
  output << ']';
  const bool coverage = !baseline.explicit_attempted && !baseline.explicit_used && !baseline.fallback &&
      cholmod.explicit_attempted && cholmod.explicit_used && !cholmod.fallback &&
      baspacho.explicit_attempted && baspacho.explicit_used && !baspacho.fallback;
  const bool zero_perturbation = baspacho.perturbed_pivots == 0;
  return {baseline_residual, cholmod_residual, baspacho_residual, reference_exact, zero_perturbation, coverage};
}

Results measure_pair(NativeAat& baseline, NativeAat& cholmod, BaSpaChoSpd& baspacho,
                     const Rhs& rhs, std::string_view order, double shift = 0) {
  Results results;
  for (const char arm : order) {
    switch (arm) {
      case 'A': results[0] = baseline.measure(rhs, shift); break;
      case 'B': results[1] = cholmod.measure(rhs, shift); break;
      case 'C': results[2] = baspacho.measure(rhs, shift); break;
    }
  }
  return results;
}

bool print_failure_recovery(std::ostream& output, NativeAat& baseline, NativeAat& cholmod,
                            BaSpaChoSpd& baspacho, const Capture& capture, const Rhs& reference,
                            std::string_view failure_order, std::string_view recovery_order) {
  // 沿用实测矩形的负移位，保证对角均变负。
  long double diagonal_bound = 1;
  for (const auto value : capture.values)
    diagonal_bound += static_cast<long double>(value) * value;
  require(diagonal_bound < std::numeric_limits<double>::max() / 4.0L, "无法形成有限的负移位");
  const auto shift = -static_cast<double>(2 * diagonal_bound);
  const auto [old_fail, cholmod_fail, baspacho_fail] =
      measure_pair(baseline, cholmod, baspacho, capture.rhs, failure_order, shift);
  const auto no_solve = [](const Result& row) {
    return std::none_of(row.solve_ok.begin(), row.solve_ok.end(), [](bool ok) { return ok; });
  };
  const auto cholmod_rejected = [&](const Result& row) {
    return !row.factor_ok && row.blas_ok && row.factor_status == CHOLMOD_NOT_POSDEF &&
        row.minor < capture.header.nrow && no_solve(row);
  };
  const bool failure_pass =
      cholmod_rejected(old_fail) && cholmod_rejected(cholmod_fail) && old_fail.minor == cholmod_fail.minor &&
      !baspacho_fail.factor_ok && baspacho_fail.factor_status == CHOLMOD_INVALID &&
      baspacho_fail.nonpositive_input_diagonal && !baspacho_fail.factor_return && no_solve(baspacho_fail);
  output << ",\"failure_recovery\":{\"negative_shift\":" << shift << ",\"order\":\"" << failure_order << '"'
         << ",\"injected_failure_pass\":" << failure_pass << ",\"rejected_baseline\":";
  print_arm(output, old_fail, capture);
  output << ",\"rejected_explicit_cholmod\":";
  print_arm(output, cholmod_fail, capture);
  output << ",\"rejected_explicit_baspacho\":";
  print_arm(output, baspacho_fail, capture);
  const auto results = measure_pair(baseline, cholmod, baspacho, capture.rhs, recovery_order);
  output << ",\"recovery\":{\"order\":\"" << recovery_order << '"';
  const auto recovery = print_comparison(output, results, capture, reference);
  const bool coverage = cholmod_fail.explicit_attempted && cholmod_fail.explicit_used && !cholmod_fail.fallback &&
      baspacho_fail.explicit_attempted && baspacho_fail.explicit_used && !baspacho_fail.fallback &&
      recovery.coverage;
  const bool passed = failure_pass && coverage && recovery.passed();
  output << "},\"explicit_coverage_passed\":" << coverage << ",\"passed\":" << passed << '}';
  return passed;
}

template<class Arm>
void print_setup(std::ostream& output, const Arm& arm) {
  output << "{\"pattern_ns\":" << arm.pattern_ns << ",\"symbolic_ns\":" << arm.analysis_ns
         << ",\"pattern_ready\":" << arm.pattern_ready() << ",\"gram_nnz\":" << arm.gram_nnz()
         << ",\"gram_bytes\":" << arm.gram_bytes()
         << ",\"products_per_update\":" << arm.products_per_update();
  if constexpr (std::is_same_v<Arm, BaSpaChoSpd>) {
    output << ",\"ordering\":\"natural_input_internal_order\",\"input_order\":\"identity\""
           << ",\"symbolic_ready\":" << arm.symbolic_ready()
           << ",\"factor_storage_slots\":" << arm.factor_storage_slots()
           << ",\"solve_workspace_entries\":" << arm.solve_workspace_entries() << ",\"error\":";
    if (arm.setup_error) output << '"' << arm.setup_error << '"';
    else output << "null";
    const auto permutation = arm.actual_inverse_order();
    std::size_t changed = 0;
    output << ",\"actual_inverse_order\":[";
    for (std::size_t i = 0; i < permutation.size(); ++i) {
      if (i) output << ',';
      output << permutation[i];
      changed += permutation[i] != static_cast<Index>(i);
    }
    output << "],\"actual_inverse_order_changed\":" << changed;
  } else {
    output << ",\"ordering\":\"natural\",\"input_order\":\"identity\",\"symbolic_ready\":true,\"error\":null";
  }
  output << '}';
}

bool same_gram_pattern(const NativeAat& cholmod, const BaSpaChoSpd& baspacho) {
  const auto* a = cholmod.explicit_gram();
  const auto* b = baspacho.explicit_gram();
  return a && b && a->starts() == b->starts() && a->rows() == b->rows() &&
      a->products_per_update() == b->products_per_update();
}

bool same_gram_values(const NativeAat& cholmod, const BaSpaChoSpd& baspacho) {
  return same_gram_pattern(cholmod, baspacho) &&
      bit_changes(cholmod.explicit_gram()->values(), baspacho.explicit_gram()->values()) == 0;
}

std::size_t repetitions(std::string_view text) {
  std::size_t count = 0;
  const auto result = std::from_chars(text.begin(), text.end(), count);
  require(result.ec == std::errc{} && result.ptr == text.end() && count > 0 && count <= 100,
          "重复次数必须为 1 到 100");
  return count;
}

}  // 匿名命名空间


int main(int argc, char** argv) {
  try {
    static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559 &&
                  std::numeric_limits<double>::digits == 53);
    require(std::endian::native == std::endian::little, "只支持小端数值快照");
    require(argc >= 4 && argc <= 7,
            "用法：full_replay CAPTURE.bin REFERENCE.ref REPORT.json [REPEATS] [ABC|BCA|CAB|ACB|CBA|BAC] [failure|quiet]");
    const auto repeat = argc > 4 ? repetitions(argv[4]) : 5;
    const std::string_view order = argc > 5 ? argv[5] : "ABC";
    const auto initial = std::find(orders.begin(), orders.end(), order);
    require(initial != orders.end(), "三臂顺序必须为已登记的排列");
    const auto initial_index = static_cast<std::size_t>(initial - orders.begin());
    const std::string_view mode = argc == 7 ? argv[6] : "";
    const bool failure = mode == "failure", quiet = mode == "quiet";
    require(mode.empty() || failure || quiet, "未知的原生重放选项");
    require(!std::filesystem::exists(argv[3]), "数值重放报告已存在");

    const auto capture = read_capture(argv[1]);
    const auto reference = read_reference(argv[2], capture.header);
    openblas_set_num_threads(1);
    require(openblas_get_num_threads() == 1, "OpenBLAS 未使用单线程");
    // 用预登记排列平衡一次性构造与数值阶段。
    std::optional<NativeAat> baseline, cholmod;
    std::optional<BaSpaChoSpd> baspacho;
    for (const char arm : order) {
      switch (arm) {
        case 'A': baseline.emplace(capture, false, !quiet); break;
        case 'B': cholmod.emplace(capture, true, !quiet); break;
        case 'C': baspacho.emplace(capture, !quiet); break;
      }
    }
    require(baseline->same_symbolic(*cholmod), "两路 CHOLMOD 符号因子布局不一致");
    const bool gram_pattern_match = same_gram_pattern(*cholmod, *baspacho);
    const auto baspacho_order = baspacho->actual_inverse_order();
    bool baspacho_order_valid = baspacho_order.size() == capture.header.nrow;
    if (baspacho_order_valid) {
      std::vector<bool> seen(baspacho_order.size());
      for (const Index position : baspacho_order) {
        if (position < 0 || static_cast<std::uint64_t>(position) >= capture.header.nrow || seen[position]) {
          baspacho_order_valid = false;
          break;
        }
        seen[position] = true;
      }
    }
    std::ofstream output(argv[3], std::ios::binary);
    require(output.is_open(), "无法创建数值重放报告");
    output << std::boolalpha << std::setprecision(std::numeric_limits<long double>::max_digits10)
           << "{\"schema\":2,\"round\":245,\"epoch\":" << capture.header.epoch
           << ",\"nrow\":" << capture.header.nrow << ",\"ncol\":" << capture.header.ncol
           << ",\"nnz\":" << capture.header.nnz << ",\"single_thread\":true,\"ordering\":\"natural\""
           << ",\"initial_order\":\"" << order << "\",\"quiet\":" << quiet
           << ",\"openblas_core\":\"" << openblas_get_corename() << "\",\"openblas_parallel\":" << openblas_get_parallel()

           << ",\"baseline_symbolic_ns\":" << baseline->analysis_ns
           << ",\"candidate_symbolic_ns\":" << cholmod->analysis_ns
           << ",\"baspacho_symbolic_ns\":" << baspacho->analysis_ns
           << ",\"factor_slots\":" << baseline->factor_slots() << ",\"supernodes\":" << baseline->supernodes()
           << ",\"same_symbolic_layout\":true,\"same_explicit_gram_pattern\":" << gram_pattern_match
           << ",\"baspacho_actual_order_valid\":" << baspacho_order_valid
           << ",\"rectangular_residual_limit\":" << residual_limit
           << ",\"setup\":{\"baseline\":";
    print_setup(output, *baseline);
    output << ",\"explicit_cholmod\":";
    print_setup(output, *cholmod);
    output << ",\"explicit_baspacho\":";
    print_setup(output, *baspacho);
    output << "},\"pairs\":[";
    bool baseline_passed = true, cholmod_passed = true, baspacho_passed = true;
    bool exact_passed = true, coverage_passed = true, zero_perturbation_passed = true;
    for (std::size_t i = 0; i < repeat; ++i) {
      const auto actual_order = orders[(initial_index + i) % orders.size()];
      const auto results = measure_pair(*baseline, *cholmod, *baspacho, capture.rhs, actual_order);
      if (i) output << ',';
      output << "{\"index\":" << i << ",\"order\":\"" << actual_order << '"';
      const auto comparison = print_comparison(output, results, capture, reference);
      coverage_passed &= comparison.coverage;
      baseline_passed &= comparison.baseline_residual;
      cholmod_passed &= comparison.cholmod_residual;
      baspacho_passed &= comparison.baspacho_residual;
      exact_passed &= comparison.reference_exact;
      zero_perturbation_passed &= comparison.baspacho_zero_perturbation;
      output << '}';
    }
    const bool gram_values_match = coverage_passed && same_gram_values(*cholmod, *baspacho);
    output << "],\"baseline_residuals_pass\":" << baseline_passed
           << ",\"candidate_residuals_pass\":" << (cholmod_passed && baspacho_passed)
           << ",\"explicit_cholmod_residuals_pass\":" << cholmod_passed
           << ",\"explicit_baspacho_residuals_pass\":" << baspacho_passed
           << ",\"baspacho_zero_perturbation_pass\":" << zero_perturbation_passed
           << ",\"same_explicit_gram_values\":" << gram_values_match
           << ",\"required_bitwise_comparisons_pass\":" << exact_passed
           << ",\"explicit_coverage_passed\":" << coverage_passed;
    bool same_candidate_factor = false, stock_factor_exact = false, stock_reference_exact = false;
    if (baseline_passed) {
      const auto baseline_values = baseline->factor_values();
      if (cholmod_passed) {
        const auto candidate_values = cholmod->factor_values();
        same_candidate_factor = candidate_values.size() == baseline_values.size() &&
            std::memcmp(candidate_values.data(), baseline_values.data(), baseline_values.size_bytes()) == 0;
      }
      NativeAat formal(capture, false, false);
      const auto control = formal.measure(capture.rhs);
      if (control.complete()) {
        const auto values = formal.factor_values();
        stock_factor_exact = formal.same_symbolic(*baseline) &&
            values.size() == baseline_values.size() &&
            std::memcmp(values.data(), baseline_values.data(), values.size_bytes()) == 0;
        stock_reference_exact = true;
        for (std::size_t i = 0; i < roles.size(); ++i) {
          const auto error = residual(capture, control.answers[i], capture.rhs[i]);
          stock_reference_exact = stock_reference_exact && error.finite &&
              error.scaled_by_rectangular_majorant <= residual_limit &&
              bit_changes(control.answers[i], reference[i]) == 0;
        }
      }
    }
    const bool factor_control_pass = stock_factor_exact && stock_reference_exact;
    output << ",\"factor_control\":{\"compared_after_counted_pairs\":true"
           << ",\"stock_factor_exact\":" << stock_factor_exact
           << ",\"stock_reference_exact\":" << stock_reference_exact
           << ",\"candidate_factor_exact\":" << same_candidate_factor
           << ",\"passed\":" << factor_control_pass << '}';
    bool failure_passed = true;
    if (failure) {

      baseline->stop_measuring();
      cholmod->stop_measuring();
      baspacho->stop_measuring();
      failure_passed = print_failure_recovery(output, *baseline, *cholmod, *baspacho, capture, reference,
                                            order, orders[(initial_index + 1) % orders.size()]);
    }
    const bool passed = baseline_passed && cholmod_passed && baspacho_passed && exact_passed &&
        coverage_passed && zero_perturbation_passed && gram_values_match && baspacho_order_valid &&
        factor_control_pass && failure_passed;
    output << ",\"passed\":" << passed << "}\n";
    output.close();
    require(output.good(), "无法保存数值重放报告");
    return passed ? 0 : 2;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
