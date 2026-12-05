#include "cholmod_aat_pattern.hpp"

#include <cholmod.h>

#include <algorithm>
#include <array>
#include <bit>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

extern "C" int solver_cholmod_aat_numeric(cholmod_sparse*, cholmod_sparse*, double[2],
    cholmod_factor*, cholmod_common*, const std::uint32_t*);
extern "C" void openblas_set_num_threads(int);
extern "C" int openblas_get_num_threads();
extern "C" void dsyrk_(const char*, const char*, const int*, const int*, const double*,
    const double*, const int*, const double*, double*, const int*);
extern "C" void dgemm_(const char*, const char*, const int*, const int*, const int*, const double*,
    const double*, const int*, const double*, const int*, const double*, double*, const int*);
extern "C" void dpotrf_(const char*, const int*, double*, const int*, int*);
extern "C" void dpotrs_(const char*, const int*, const int*, const double*, const int*, double*, const int*, int*);

namespace {

using Index = std::int64_t;
using Slot = std::uint32_t;
using Clock = std::chrono::steady_clock;
using Vector = std::vector<double>;
using Rhs = std::array<Vector, 3>;
constexpr std::size_t limit = 16'777'216;
constexpr long double diagnostic_limit = 1e-9L;
constexpr std::array roles{"constant", "affine", "corrector"};


void require(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(message);
}

std::int64_t elapsed(Clock::time_point start) {
  return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - start).count();
}

bool finite(std::span<const double> values) {
  return std::all_of(values.begin(), values.end(), [](double value) { return std::isfinite(value); });
}

bool narrow(long double value, double& result) {
  result = static_cast<double>(value);
  return std::isfinite(value) && std::isfinite(result) && (value == 0 || result != 0);
}

struct Header {
  std::uint64_t nrow, ncol, nnz, epoch;
  friend bool operator==(const Header&, const Header&) = default;
};

struct Capture {
  Header header{};
  std::vector<Index> starts, rows;
  Vector values;
  Rhs rhs, reference;
};

void validate_header(const Header& h, bool numeric) {
  require(h.nrow > 0 && h.nrow <= limit && h.ncol >= h.nrow && h.ncol <= limit &&
          h.nnz >= h.nrow && h.nnz <= limit && (!numeric || h.epoch > 0),
          "矩形快照尺寸或成功世代无效");
}

void validate(Capture& capture, bool numeric) {
  const auto [m, n, nnz, epoch] = capture.header;
  require(capture.starts.front() == 0 && capture.starts.back() == static_cast<Index>(nnz) &&
          std::is_sorted(capture.starts.begin(), capture.starts.end()), "矩形 CSC 列指针无效");
  if (numeric) require(finite(capture.values), "矩形系数非有限");
  std::vector<bool> regularizer_seen(m);
  for (std::size_t col = 0; col < n; ++col) {
    const auto begin = capture.starts[col], end = capture.starts[col + 1];
    Index previous = -1;
    for (Index pos = begin; pos < end; ++pos) {
      const auto row = capture.rows[pos];
      require(row > previous && static_cast<std::uint64_t>(row) < m, "矩形 CSC 行索引重复或越界");
      previous = row;
    }
    if (col < n - m) continue;
    require(end == begin + 1 && (!numeric || capture.values[begin] > 0), "尾部缺少唯一正则行");
    const auto row = capture.rows[begin];
    require(!regularizer_seen[row], "尾部正则行重复");
    regularizer_seen[row] = true;
  }
  if (numeric) {
    for (const auto& vector : capture.rhs) require(finite(vector), "原 Schur 右端非有限");
    for (const auto& vector : capture.reference) require(finite(vector), "原 Schur 参照解非有限");
  }
}

template<class T>
std::vector<T> read_binary(std::istream& input, std::size_t count) {
  std::vector<T> data(count);
  const auto size = static_cast<std::streamsize>(count * sizeof(T));
  if (size != 0) {
    input.read(reinterpret_cast<char*>(data.data()), size);
    require(input.gcount() == size, "二进制快照缺少字段");
  }
  return data;
}

Header read_binary_header(std::istream& input, std::string_view expected) {
  char magic[8]{};
  input.read(magic, sizeof(magic));
  require(std::string_view(magic, sizeof(magic)) == expected, "R211 快照头无效");
  const auto words = read_binary<std::uint64_t>(input, 4);
  Header header{words[0], words[1], words[2], words[3]};
  validate_header(header, true);
  return header;
}

Capture numeric_capture(const char* path, const char* reference_path) {
  std::ifstream input(path, std::ios::binary), reference(reference_path, std::ios::binary);
  require(input.is_open() && reference.is_open(), "无法打开 R211 数值快照");
  Capture result;
  result.header = read_binary_header(input, "R211NUM1");
  require(read_binary_header(reference, "R211REF1") == result.header, "参照解并非同一成功世代");
  result.starts = read_binary<Index>(input, result.header.ncol + 1);
  result.rows = read_binary<Index>(input, result.header.nnz);
  result.values = read_binary<double>(input, result.header.nnz);
  for (auto& v : result.rhs) v = read_binary<double>(input, result.header.nrow);
  for (auto& v : result.reference) v = read_binary<double>(reference, result.header.nrow);
  require(input.peek() == std::char_traits<char>::eof() && reference.peek() == std::char_traits<char>::eof() &&
          !reference.bad() && !input.bad(), "数值快照有额外字段或读取失败");
  validate(result, true);
  return result;
}

Capture symbolic_capture(const char* path) {
  std::ifstream input(path);
  require(input.is_open(), "无法打开 R211 符号快照");
  Capture result;
  require(static_cast<bool>(input >> result.header.nrow >> result.header.ncol >> result.header.nnz),
          "符号快照头无效");
  validate_header(result.header, false);
  result.starts.resize(result.header.ncol + 1);
  result.rows.resize(result.header.nnz);
  for (auto& x : result.starts) require(static_cast<bool>(input >> x), "符号快照缺少列指针");
  for (auto& x : result.rows) require(static_cast<bool>(input >> x), "符号快照缺少行索引");
  input >> std::ws;
  require(input.eof() && !input.bad(), "符号快照有额外字段");
  validate(result, false);
  return result;
}


std::vector<Slot> read_mask(const char* path, const Header& header) {
  std::ifstream input(path);
  require(input.is_open(), "无法打开固定保留列掩码");
  const auto primal = header.ncol - header.nrow;
  std::size_t count = 0;
  require(static_cast<bool>(input >> count) && count <= primal, "固定保留列掩码长度无效");
  std::vector<Slot> kept(count);
  for (std::size_t i = 0; i < count; ++i) {
    std::uint64_t column = 0;
    require(static_cast<bool>(input >> column) && column < primal &&
            (i == 0 || column > kept[i - 1]), "固定保留列必须严格递增且位于原始列");
    kept[i] = static_cast<Slot>(column);
  }
  input >> std::ws;
  require(input.eof() && !input.bad(), "固定保留列掩码包含额外字段");
  return kept;
}

struct Norm {
  long double absolute = 0, scaled = 0;

  bool add(long double residual, long double scale) {
    const long double magnitude = std::abs(residual);
    if (!std::isfinite(magnitude) || !std::isfinite(scale) || (scale == 0 && magnitude != 0)) return false;
    absolute = std::max(absolute, magnitude);
    if (scale > 0) scaled = std::max(scaled, magnitude / scale);
    return true;
  }
};

struct Solve {
  std::int64_t rhs_assembly_ns = 0, solve_ns = 0, recovery_ns = 0, update_ns = 0, assessment_ns = 0;
  bool ok = false;
  Norm schur, primal, dual;
  std::size_t reference_bit_changes = 0;
  long double reference_scaled_difference = 0, reference_absolute_difference = 0;
  std::string failure;

  bool diagnostic_pass() const {
    return ok && std::max({schur.scaled, primal.scaled, dual.scaled}) <= diagnostic_limit;
  }
};

bool assess(const Capture& capture, const Vector& x, const Vector& y, std::size_t role, Solve& result) {
  std::vector<long double> gram(y.size()), gram_scale(y.size()), ax(y.size()), ax_scale(y.size());
  for (std::size_t col = 0; col < x.size(); ++col) {
    long double dot = 0, dot_scale = 0;
    const auto begin = capture.starts[col], end = capture.starts[col + 1];
    for (auto k = begin; k < end; ++k) {
      const auto row = capture.rows[k];
      const long double a = capture.values[k];
      const long double aty = a * y[row], primal_product = a * x[col];
      dot += aty;
      dot_scale += std::abs(aty);
      ax[row] += primal_product;
      ax_scale[row] += std::abs(primal_product);
    }
    if (!result.primal.add(static_cast<long double>(x[col]) + dot, std::abs(x[col]) + dot_scale)) return false;
    for (auto k = begin; k < end; ++k) {
      const auto row = capture.rows[k];
      const long double a = capture.values[k];
      gram[row] += a * dot;
      gram_scale[row] += std::abs(a) * dot_scale;
    }
  }
  const auto& t = capture.rhs[role];
  const auto& ref = capture.reference[role];
  long double reference_scale = 1;
  for (std::size_t row = 0; row < y.size(); ++row) {
    const long double expected = t[row], expected_scale = std::abs(expected);
    if (!result.schur.add(gram[row] - expected, gram_scale[row] + expected_scale) ||
        !result.dual.add(ax[row] + expected, ax_scale[row] + expected_scale)) return false;
    result.reference_bit_changes +=
        std::bit_cast<std::uint64_t>(y[row]) != std::bit_cast<std::uint64_t>(ref[row]);
    reference_scale = std::max({reference_scale, std::abs(static_cast<long double>(ref[row])),
                                std::abs(static_cast<long double>(y[row]))});
    result.reference_absolute_difference = std::max(result.reference_absolute_difference,
        std::abs(static_cast<long double>(y[row]) - ref[row]));
  }
  result.reference_scaled_difference = result.reference_absolute_difference / reference_scale;
  return std::isfinite(result.reference_scaled_difference) && std::isfinite(result.reference_absolute_difference);
}





struct Base {
  std::vector<Index> starts{0}, rows;
  std::vector<Slot> source;
  solver::detail::cholmod_aat::TransposePattern transpose;
};

Base base_pattern(const Capture& matrix, std::span<const Slot> retained) {
  Base result;
  const auto n = static_cast<std::size_t>(matrix.header.ncol);
  result.starts.reserve(n - retained.size() + 1);
  std::size_t keep = 0;
  for (std::size_t col = 0; col < n; ++col) {
    if (keep < retained.size() && col == retained[keep]) {
      ++keep;
      continue;
    }
    for (auto i = matrix.starts[col]; i < matrix.starts[col + 1]; ++i) {
      result.rows.push_back(matrix.rows[i]);
      result.source.push_back(static_cast<Slot>(i));
    }
    result.starts.push_back(static_cast<Index>(result.rows.size()));
  }
  return result;
}

cholmod_dense dense_input(std::size_t m, std::size_t count, double* values) {
  cholmod_dense dense{};
  dense.nrow = dense.d = m;
  dense.ncol = count;
  dense.nzmax = m * count;
  dense.x = values;
  dense.xtype = CHOLMOD_REAL;
  dense.dtype = CHOLMOD_DOUBLE;
  return dense;
}

bool dense_finite(const cholmod_dense& value) {
  const auto* x = static_cast<const double*>(value.x);
  for (std::size_t col = 0; col < value.ncol; ++col)
    if (!finite({x + col * value.d, value.nrow})) return false;
  return true;
}

struct DenseBuffers {
  explicit DenseBuffers(cholmod_common& c) : common(c) {}
  DenseBuffers(const DenseBuffers&) = delete;
  DenseBuffers& operator=(const DenseBuffers&) = delete;
  ~DenseBuffers() {
    cholmod_l_free_dense(&answer, &common);
    free_work();
  }

  void free_work() {
    cholmod_l_free_dense(&work, &common);
    cholmod_l_free_dense(&extra, &common);
  }

  cholmod_common& common;
  cholmod_dense* answer = nullptr;
  cholmod_dense* work = nullptr;
  cholmod_dense* extra = nullptr;
};

class BaseLlt {
 public:
  BaseLlt(std::size_t m, Base& base, bool amd) {
    require(cholmod_l_start(&common) != 0, "CHOLMOD 初始化失败");
    try {
      common.print = 0;
      common.error_handler = nullptr;
      common.supernodal = CHOLMOD_SUPERNODAL;
      common.nmethods = 1;
      common.method[0].ordering = amd ? CHOLMOD_AMD : CHOLMOD_NATURAL;
      common.postorder = 0;
      common.final_asis = 1;
      common.useGPU = 0;
      common.nthreads_max = 1;
      common.dbound = common.sbound = 0;
      common.quick_return_if_not_posdef = 1;
      matrix_.nrow = m;
      matrix_.ncol = base.starts.size() - 1;
      matrix_.nzmax = base.rows.size();
      matrix_.p = base.starts.data();
      matrix_.i = base.rows.data();
      matrix_.itype = CHOLMOD_LONG;
      matrix_.xtype = CHOLMOD_PATTERN;
      matrix_.dtype = CHOLMOD_DOUBLE;
      matrix_.sorted = matrix_.packed = 1;
      const auto start = Clock::now();
      factor_ = cholmod_l_analyze(&matrix_, &common);
      analysis_ns = elapsed(start);
      require(factor_ && common.status == CHOLMOD_OK && factor_->is_super && factor_->itype == CHOLMOD_LONG &&
              factor_->n == m && factor_->xsize <= limit && factor_->Perm &&
              factor_->ordering == (amd ? CHOLMOD_AMD : CHOLMOD_NATURAL), "CHOLMOD 基块符号或排序无效");
      const auto pack_start = Clock::now();
      const auto* order = static_cast<const Index*>(factor_->Perm);
      new_to_old_.assign(order, order + m);
      old_to_new_.assign(m, -1);
      for (std::size_t row = 0; row < m; ++row) {
        const auto old = new_to_old_[row];
        require(old >= 0 && static_cast<std::size_t>(old) < m && old_to_new_[old] == -1,
                "CHOLMOD 行排列不是双射");
        old_to_new_[old] = static_cast<Index>(row);
        if (old != static_cast<Index>(row)) permutation_identity = false;
      }
      require(amd || permutation_identity, "CHOLMOD 自然排列发生变化");
      if (!permutation_identity) {
        std::vector<std::pair<Index, Slot>> column;
        for (std::size_t col = 0; col < matrix_.ncol; ++col) {
          column.clear();
          const auto begin = base.starts[col], end = base.starts[col + 1];
          for (auto i = begin; i < end; ++i) column.emplace_back(old_to_new_[base.rows[i]], base.source[i]);
          std::sort(column.begin(), column.end());
          for (std::size_t i = 0; i < column.size(); ++i) {
            base.rows[begin + i] = column[i].first;
            base.source[begin + i] = column[i].second;
          }
        }
      }
      // 私有 AAT 内核要求物理输入矩形已处于 factor->Perm 的行坐标。
      base.transpose = solver::detail::cholmod_aat::build_transpose_pattern(
          m, matrix_.ncol, base.starts, base.rows, limit, {});
      transpose_ = matrix_;
      transpose_.nrow = matrix_.ncol;
      transpose_.ncol = m;
      transpose_.p = base.transpose.starts.data();
      transpose_.i = base.transpose.rows.data();
      transpose_.xtype = CHOLMOD_REAL;
      sources_ = base.transpose.source_slots;
      packing_ns = elapsed(pack_start);
    } catch (...) {
      finish();
      throw;
    }
  }

  BaseLlt(const BaseLlt&) = delete;
  BaseLlt& operator=(const BaseLlt&) = delete;
  ~BaseLlt() { finish(); }

  std::size_t factor_xsize() const { return factor_->xsize; }
  std::size_t supernodes() const { return factor_->nsuper; }
  std::size_t max_solve_panel() const { return factor_->maxesize; }
  std::size_t old_row(std::size_t new_row) const { return static_cast<std::size_t>(new_to_old_[new_row]); }
  std::size_t new_row(std::size_t old_row) const { return static_cast<std::size_t>(old_to_new_[old_row]); }

  bool factor(Vector& values) {
    matrix_.x = values.data();
    matrix_.xtype = CHOLMOD_REAL;
    double beta[2]{};
    const int status = solver_cholmod_aat_numeric(&matrix_, &transpose_, beta, factor_, &common, sources_.data());
    return status != 0 && common.status == CHOLMOD_OK && common.blas_ok && factor_->minor == factor_->n;
  }

  bool factor_finite() const {
    const auto& f = *factor_;
    if (!f.is_super || !f.is_ll || f.itype != CHOLMOD_LONG || f.xtype != CHOLMOD_REAL ||
        f.dtype != CHOLMOD_DOUBLE || !f.x || !f.super || !f.pi || !f.px || !permutation_matches()) return false;
    const auto* super = static_cast<const Index*>(f.super);
    const auto* pi = static_cast<const Index*>(f.pi);
    const auto* px = static_cast<const Index*>(f.px);
    const auto* x = static_cast<const double*>(f.x);
    for (std::size_t node = 0; node < f.nsuper; ++node) {
      const auto cols = super[node + 1] - super[node], rows = pi[node + 1] - pi[node];
      const auto offset = px[node];
      if (cols <= 0 || rows < cols || offset < 0 || static_cast<std::size_t>(offset) > f.xsize ||
          static_cast<std::size_t>(cols) > (f.xsize - static_cast<std::size_t>(offset)) /
              static_cast<std::size_t>(rows)) return false;
      for (Index col = 0; col < cols; ++col) {
        const auto* diagonal = x + offset + col * rows + col;
        if (!(*diagonal > 0) || !finite({diagonal, static_cast<std::size_t>(rows - col)})) return false;
      }
    }
    return true;
  }

  bool triangular(int system, cholmod_dense& input, DenseBuffers& workspace) {
    const int ok = cholmod_l_solve2(system, factor_, &input, nullptr, &workspace.answer, nullptr,
                                  &workspace.work, &workspace.extra, &common);
    const auto* x = workspace.answer;
    return ok && common.status == CHOLMOD_OK && common.blas_ok && x && x->x &&
        x->nrow == matrix_.nrow && x->ncol == input.ncol && x->d >= x->nrow && x->d <= limit &&
        x->xtype == CHOLMOD_REAL && x->dtype == CHOLMOD_DOUBLE && dense_finite(*x);
  }

  cholmod_common common{};
  std::int64_t analysis_ns = 0, packing_ns = 0;
  bool permutation_identity = true;

 private:
  bool permutation_matches() const {
    if (!factor_->Perm) return false;
    const auto* order = static_cast<const Index*>(factor_->Perm);
    return std::equal(new_to_old_.begin(), new_to_old_.end(), order);
  }

  void finish() {
    cholmod_l_free_factor(&factor_, &common);
    cholmod_l_finish(&common);
  }

  cholmod_sparse matrix_{}, transpose_{};
  cholmod_factor* factor_ = nullptr;
  std::span<const Slot> sources_;
  std::vector<Index> new_to_old_, old_to_new_;
};

struct Arm {
  explicit Arm(std::vector<Slot> kept) : retained(std::move(kept)) {}
  std::vector<Slot> retained;
  Base base;
  std::unique_ptr<BaseLlt> llt;
  std::uint64_t border_workspace_slots = 0, counted_peak_slots = 0;
  std::int64_t assembly_pattern_ns = 0;
  std::string failure;
};

void prepare(Arm& arm, const Capture& input, bool amd) {
  const auto start = Clock::now();
  const auto m = input.header.nrow, n = input.header.ncol;
  const auto k = static_cast<std::uint64_t>(arm.retained.size());
  arm.base = base_pattern(input, arm.retained);
  arm.assembly_pattern_ns = elapsed(start);
  arm.llt = std::make_unique<BaseLlt>(m, arm.base, amd);
  arm.assembly_pattern_ns += arm.llt->packing_ns;
  const auto panel = static_cast<std::uint64_t>(arm.llt->max_solve_panel());
  // 第一次前代同时有 U、X、Y 三个 m*k 块和 CHOLMOD 超节点临时 E。
  const auto forward_peak = k * (3 * m + panel);
  // 随后三个 RHS 保留 V 和稠密核。6*panel 是两组三 RHS 三角工作区。
  const auto rhs_peak = m * k + k * k + 3 * k + 18 * m + 6 * panel + n;
  arm.border_workspace_slots = std::max(forward_peak, rhs_peak);
  arm.counted_peak_slots = arm.border_workspace_slots + arm.llt->factor_xsize() + arm.base.source.size();
  require(arm.counted_peak_slots <= limit, "SPD 基块及实际稠密工作区超过 16777216 槽预算");
}



bool dense_core(const cholmod_dense& v, Vector& core) {
  const int m = static_cast<int>(v.nrow), k = static_cast<int>(v.ncol), ld = static_cast<int>(v.d);
  core.assign(static_cast<std::size_t>(k) * k, 0);
  constexpr char lower = 'L', trans = 'T';
  constexpr double one = 1, zero = 0;
  dsyrk_(&lower, &trans, &k, &m, &one, static_cast<const double*>(v.x), &ld, &zero, core.data(), &k);
  for (int i = 0; i < k; ++i) core[static_cast<std::size_t>(i) * k + i] += 1;
  if (!finite(core)) return false;
  int info = 0;
  dpotrf_(&lower, &k, core.data(), &k, &info);
  if (info != 0 || !finite(core)) return false;
  for (int i = 0; i < k; ++i)
    if (!(core[static_cast<std::size_t>(i) * k + i] > 0)) return false;
  return true;
}

bool subtract_border(const cholmod_dense& v, const Vector& core, cholmod_dense& z) {
  const int m = static_cast<int>(v.nrow), k = static_cast<int>(v.ncol), ld = static_cast<int>(v.d);
  const int nz = static_cast<int>(z.ncol), dz = static_cast<int>(z.d);
  auto* zvalues = static_cast<double*>(z.x);
  const auto* vvalues = static_cast<const double*>(v.x);
  constexpr char lower = 'L', nt = 'N', trans = 'T';
  constexpr double one = 1, zero = 0, minus_one = -1;
  Vector inner(static_cast<std::size_t>(k) * nz);
  dgemm_(&trans, &nt, &k, &nz, &m, &one, vvalues, &ld, zvalues, &dz, &zero, inner.data(), &k);
  if (!finite(inner)) return false;
  int info = 0;
  dpotrs_(&lower, &k, &nz, core.data(), &k, inner.data(), &k, &info);
  if (info != 0 || !finite(inner)) return false;
  dgemm_(&nt, &nt, &m, &nz, &k, &minus_one, vvalues, &ld, inner.data(), &k, &one, zvalues, &dz);
  return dense_finite(z);
}

bool recover_original(const Capture& input, const BaseLlt& llt, const double* dual, Vector& x, Vector& y) {
  const auto m = static_cast<std::size_t>(input.header.nrow);
  y.resize(m);
  for (std::size_t row = 0; row < m; ++row) y[llt.old_row(row)] = dual[row];
  x.resize(input.header.ncol);
  for (std::size_t col = 0; col < x.size(); ++col) {
    long double value = 0;
    for (auto i = input.starts[col]; i < input.starts[col + 1]; ++i)
      value += static_cast<long double>(input.values[i]) * y[input.rows[i]];
    if (!narrow(-value, x[col])) return false;
  }
  return true;
}

struct Repeat {
  std::int64_t numeric_assembly_ns = 0, factor_ns = 0, factor_check_ns = 0, forward_u_ns = 0;
  std::int64_t dense_core_ns = 0, rhs_assembly_ns = 0, rhs_forward_ns = 0, rhs_dense_solve_ns = 0;
  std::int64_t rhs_transpose_ns = 0, reconstruction_ns = 0, diagnostics_ns = 0;
  bool factor_ok = false, dense_core_ok = false, forward_u_ok = false;
  std::string failure;
  std::array<Solve, 3> solves;

  bool complete() const {
    return failure.empty() && factor_ok && dense_core_ok &&
        std::all_of(solves.begin(), solves.end(), [](const Solve& solve) { return solve.ok; });
  }
};

Repeat measure(Arm& arm, const Capture& input) {
  Repeat result;
  auto start = Clock::now();
  Vector values(arm.base.source.size());
  for (std::size_t i = 0; i < values.size(); ++i) values[i] = input.values[arm.base.source[i]];
  result.numeric_assembly_ns = elapsed(start);
  auto& llt = *arm.llt;
  start = Clock::now();
  const bool factored = llt.factor(values);
  result.factor_ns = elapsed(start);
  start = Clock::now();
  result.factor_ok = factored && llt.factor_finite();
  result.factor_check_ns = elapsed(start);
  if (!result.factor_ok) {
    result.failure = "base_factor_rejected";
    return result;
  }

  const auto m = static_cast<std::size_t>(input.header.nrow), k = arm.retained.size();
  DenseBuffers border(llt.common), forward(llt.common), backward(llt.common);
  Vector core;
  if (k != 0) {
    start = Clock::now();
    {
      Vector u(m * k, 0);
      for (std::size_t j = 0; j < k; ++j) {
        const auto col = arm.retained[j];
        for (auto i = input.starts[col]; i < input.starts[col + 1]; ++i)
          u[j * m + llt.new_row(input.rows[i])] = input.values[i];
      }
      auto header = dense_input(m, k, u.data());
      result.forward_u_ok = llt.triangular(CHOLMOD_L, header, border);
    }
    // V 的库所有权保持独立，后续两个三角求解使用自己的输出和工作区。
    border.free_work();
    result.forward_u_ns = elapsed(start);
    if (!result.forward_u_ok) {
      result.failure = "retained_columns_forward_rejected";
      return result;
    }
    start = Clock::now();
    result.dense_core_ok = dense_core(*border.answer, core);
    result.dense_core_ns = elapsed(start);
    if (!result.dense_core_ok) {
      result.failure = "dense_core_not_positive_definite_or_finite";
      return result;
    }
  } else {
    result.forward_u_ok = result.dense_core_ok = true;
  }

  {
    start = Clock::now();
    Vector rhs(m * roles.size());
    for (std::size_t j = 0; j < roles.size(); ++j) {
      for (std::size_t row = 0; row < m; ++row) rhs[j * m + row] = input.rhs[j][llt.old_row(row)];
    }
    auto header = dense_input(m, roles.size(), rhs.data());
    result.rhs_assembly_ns = elapsed(start);
    start = Clock::now();
    const bool forward_ok = llt.triangular(CHOLMOD_L, header, forward);
    forward.free_work();
    result.rhs_forward_ns = elapsed(start);
    if (!forward_ok) {
      result.failure = "rhs_forward_rejected";
      return result;
    }
  }

  if (k != 0) {
    start = Clock::now();
    const bool correction_ok = subtract_border(*border.answer, core, *forward.answer);
    result.rhs_dense_solve_ns = elapsed(start);
    if (!correction_ok) {
      result.failure = "dense_rhs_rejected";
      return result;
    }
  }

  start = Clock::now();
  const bool transpose_ok = llt.triangular(CHOLMOD_Lt, *forward.answer, backward);
  backward.free_work();
  cholmod_l_free_dense(&forward.answer, &llt.common);
  cholmod_l_free_dense(&border.answer, &llt.common);
  result.rhs_transpose_ns = elapsed(start);
  if (!transpose_ok) {
    result.failure = "rhs_transpose_rejected";
    return result;
  }

  const auto* answer = static_cast<const double*>(backward.answer->x);
  for (std::size_t j = 0; j < roles.size(); ++j) {
    auto& item = result.solves[j];
    Vector x, y;
    start = Clock::now();
    const bool recovered = recover_original(input, llt, answer + j * backward.answer->d, x, y);
    item.recovery_ns = elapsed(start);
    result.reconstruction_ns += item.recovery_ns;
    if (!recovered) {
      item.failure = "nonfinite_recovery";
      if (result.failure.empty()) result.failure = item.failure;
      continue;
    }
    start = Clock::now();
    item.ok = assess(input, x, y, j, item);
    item.assessment_ns = elapsed(start);
    result.diagnostics_ns += item.assessment_ns;
    if (!item.ok) {
      item.failure = "nonfinite_residual";
      if (result.failure.empty()) result.failure = item.failure;
    }
  }
  return result;
}

std::size_t repetitions(std::string_view text) {
  std::size_t count = 0;
  const auto parsed = std::from_chars(text.data(), text.data() + text.size(), count);
  require(parsed.ec == std::errc{} && parsed.ptr == text.data() + text.size() && count > 0 && count <= 100,
          "重复次数必须为 1 到 100");
  return count;
}

void json_string(std::ostream& output, std::string_view text) {
  output << '"';
  for (const unsigned char c : text) {
    if (c == '\\' || c == '"') output << '\\' << c;
    else if (c == '\r') output << "\\r";
    else if (c == '\n') output << "\\n";
    else if (c == '\t') output << "\\t";
    else if (c >= 32) output << c;
    else output << '?';
  }
  output << '"';
}



void write_result(std::ostream& out, const Solve& row, std::size_t role) {
  out << "{\"role\":\"" << roles[role] << "\",\"ok\":" << row.ok
      << ",\"diagnostic_pass\":" << row.diagnostic_pass()
      << ",\"any_diagnostic_pass\":" << row.diagnostic_pass()
      << ",\"correction\":null,\"recovery_ns\":" << row.recovery_ns
      << ",\"assessment_ns\":" << row.assessment_ns << ",\"failure\":";
  json_string(out, row.failure);
  if (row.ok) {
    out << ",\"schur_residual_absolute\":" << row.schur.absolute
        << ",\"schur_residual_scaled\":" << row.schur.scaled
        << ",\"full_residual_absolute\":" << std::max(row.primal.absolute, row.dual.absolute)
        << ",\"full_residual_scaled\":" << std::max(row.primal.scaled, row.dual.scaled)
        << ",\"full_primal_residual_absolute\":" << row.primal.absolute
        << ",\"full_primal_residual_scaled\":" << row.primal.scaled
        << ",\"full_dual_residual_absolute\":" << row.dual.absolute
        << ",\"full_dual_residual_scaled\":" << row.dual.scaled
        << ",\"reference_bit_changes\":" << row.reference_bit_changes
        << ",\"reference_absolute_difference\":" << row.reference_absolute_difference
        << ",\"reference_scaled_difference\":" << row.reference_scaled_difference;
  }
  out << '}';
}

void write_repeat(std::ostream& out, const Repeat& r) {
  out << "{\"numeric_assembly_ns\":" << r.numeric_assembly_ns << ",\"factor_ns\":" << r.factor_ns
      << ",\"factor_check_ns\":" << r.factor_check_ns << ",\"forward_u_ns\":" << r.forward_u_ns
      << ",\"dense_core_ns\":" << r.dense_core_ns << ",\"rhs_assembly_ns\":" << r.rhs_assembly_ns
      << ",\"rhs_forward_ns\":" << r.rhs_forward_ns << ",\"rhs_dense_solve_ns\":" << r.rhs_dense_solve_ns
      << ",\"rhs_transpose_ns\":" << r.rhs_transpose_ns << ",\"reconstruction_ns\":" << r.reconstruction_ns
      << ",\"diagnostics_ns\":" << r.diagnostics_ns << ",\"factor_ok\":" << r.factor_ok
      << ",\"forward_u_ok\":" << r.forward_u_ok << ",\"dense_core_ok\":" << r.dense_core_ok
      << ",\"regularized_pivots\":0,\"failure\":";
  json_string(out, r.failure);
  out << ",\"solves\":[";
  for (std::size_t j = 0; j < r.solves.size(); ++j) {
    if (j) out << ',';
    write_result(out, r.solves[j], j);
  }
  out << "]}";
}

bool valid_order(std::string_view value) {
  return value == "natural" || value == "amd";
}

}  // 匿名命名空间

int main(int argc, char** argv) {
  try {
    static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559 && sizeof(int) == 4 &&
                  std::endian::native == std::endian::little);
    require(argc >= 2, "用法：spd_border_replay symbolic STRUCT MASK REPORT [natural|amd] 或 "
                       "spd_border_replay numeric CAPTURE REF MASK REPORT [REPEATS] [natural|amd]");
    const std::string_view mode = argv[1];
    const bool numeric = mode == "numeric";
    require((mode == "symbolic" && (argc == 5 || argc == 6)) || (numeric && argc >= 6 && argc <= 8),
            "模式或参数数目无效");
    const char* report = argv[numeric ? 5 : 4];
    std::size_t total = 1;
    std::string_view ordering = "natural";
    if (numeric && argc > 6) {
      if (argc == 7 && valid_order(argv[6])) ordering = argv[6];
      else {
        total = repetitions(argv[6]);
        if (argc == 8) ordering = argv[7];
      }
    } else if (!numeric && argc == 6) ordering = argv[5];
    require(valid_order(ordering), "排序仅接受 natural 或 amd");
    require(!std::filesystem::exists(report), "拒绝覆盖重放报告");
    const auto input = numeric ? numeric_capture(argv[2], argv[3]) : symbolic_capture(argv[2]);
    Arm arm(read_mask(argv[numeric ? 4 : 3], input.header));
    openblas_set_num_threads(1);
    require(openblas_get_num_threads() == 1, "OpenBLAS 必须为单线程");
    try {
      prepare(arm, input, ordering == "amd");
    } catch (const std::exception& error) {
      arm.failure = error.what();
    }
    std::vector<Repeat> results;
    if (numeric && arm.failure.empty()) {
      for (std::size_t i = 0; i < total; ++i) {
        try {
          results.push_back(measure(arm, input));
        } catch (const std::exception& error) {
          Repeat failure;
          failure.failure = error.what();
          results.push_back(std::move(failure));
        }
      }
    }

    const bool complete = arm.failure.empty() && (!numeric || (results.size() == total &&
        std::all_of(results.begin(), results.end(), [](const Repeat& result) { return result.complete(); })));
    std::ofstream out(report, std::ios::binary);
    require(out.is_open(), "无法创建重放报告");
    out << std::boolalpha << std::setprecision(std::numeric_limits<long double>::max_digits10)
        << "{\"schema\":1,\"mode\":\"" << mode << "\",\"ordering\":\"" << ordering
        << "\",\"permutation_identity\":" << (arm.llt && arm.llt->permutation_identity)
        << ",\"nrow\":" << input.header.nrow << ",\"ncol\":" << input.header.ncol
        << ",\"nnz\":" << input.header.nnz << ",\"epoch\":" << input.header.epoch
        << ",\"single_thread\":true,\"arms\":[{\"selection\":\"fixed_spd_border\",\"ordering\":\"" << ordering
        << "\",\"rank\":" << arm.retained.size() << ",\"base_columns\":" << arm.base.starts.size() - 1
        << ",\"base_nnz\":" << arm.base.rows.size() << ",\"factor_xsize\":" << (arm.llt ? arm.llt->factor_xsize() : 0)
        << ",\"supernodes\":" << (arm.llt ? arm.llt->supernodes() : 0)
        << ",\"max_solve_panel\":" << (arm.llt ? arm.llt->max_solve_panel() : 0)
        << ",\"border_workspace_slots\":" << arm.border_workspace_slots
        << ",\"counted_peak_slots\":" << arm.counted_peak_slots
        << ",\"assembly_pattern_ns\":" << arm.assembly_pattern_ns
        << ",\"analysis_ns\":" << (arm.llt ? arm.llt->analysis_ns : 0) << ",\"ok\":" << complete
        << ",\"failure\":";
    json_string(out, arm.failure);
    out << ",\"retained_columns\":[";
    for (std::size_t i = 0; i < arm.retained.size(); ++i) {
      if (i) out << ',';
      out << arm.retained[i];
    }
    out << "],\"repeats\":[";
    for (std::size_t i = 0; i < results.size(); ++i) {
      if (i) out << ',';
      write_repeat(out, results[i]);
    }
    out << "]}],\"all_arms_completed\":" << complete << "}\n";
    out.close();
    require(out.good(), "重放报告写入失败");
    return complete ? 0 : 2;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
