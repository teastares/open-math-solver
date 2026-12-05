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
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <string_view>
#include <vector>

extern "C" int solver_cholmod_aat_numeric(cholmod_sparse*, cholmod_sparse*, double[2],
    cholmod_factor*, cholmod_common*, const std::uint32_t*);
extern "C" void openblas_set_num_threads(int);
extern "C" int openblas_get_num_threads();

namespace {

using Index = std::int64_t;
using Clock = std::chrono::steady_clock;
using Rhs = std::array<std::vector<double>, 3>;
constexpr std::size_t structural_budget = 16'777'216;
constexpr std::array roles{"constant", "affine", "corrector"};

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

std::vector<std::size_t> read_permutation(const char* path, std::size_t size) {
  std::ifstream input(path);
  require(input.is_open(), "无法打开离线排列");
  std::vector<bool> seen(size);
  std::vector<std::size_t> order(size);
  for (auto& value : order) {
    Index row = -1;
    require(static_cast<bool>(input >> row) && row >= 0 && static_cast<std::size_t>(row) < size,
            "离线排列无效");
    value = static_cast<std::size_t>(row);
    require(!seen[value], "离线排列有重复行");
    seen[value] = true;
  }
  input >> std::ws;
  require(input.eof() && !input.bad(), "离线排列包含额外输入");
  return order;
}

struct PhysicalRows {
  std::vector<Index> rows;
  std::vector<double> values;
  Rhs rhs;
};

PhysicalRows reorder(const Capture& original, std::span<const std::size_t> order) {
  std::vector<std::size_t> inverse(order.size());
  for (std::size_t row = 0; row < order.size(); ++row) inverse[order[row]] = row;
  PhysicalRows result;
  result.rows.resize(original.rows.size());
  result.values.resize(original.values.size());
  std::vector<std::pair<Index, std::size_t>> column;
  for (std::size_t col = 0; col + 1 < original.starts.size(); ++col) {
    const auto begin = static_cast<std::size_t>(original.starts[col]);
    const auto end = static_cast<std::size_t>(original.starts[col + 1]);
    column.clear();
    for (auto i = begin; i < end; ++i)
      column.emplace_back(static_cast<Index>(inverse[static_cast<std::size_t>(original.rows[i])]), i);
    std::sort(column.begin(), column.end());
    for (std::size_t local = 0; local < column.size(); ++local) {
      auto [row, source] = column[local];
      result.rows[begin + local] = row;
      result.values[begin + local] = original.values[source];
    }
  }
  for (std::size_t i = 0; i < roles.size(); ++i) {
    result.rhs[i].resize(order.size());
    for (std::size_t row = 0; row < order.size(); ++row)
      result.rhs[i][row] = original.rhs[i][order[row]];
  }
  return result;
}

std::int64_t since(Clock::time_point start) {
  return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - start).count();
}

struct Result {
  std::int64_t factor_ns = 0, factor_check_ns = 0;
  int status = CHOLMOD_OK;
  std::size_t minor = 0;
  bool factor_ok = false, blas_ok = false;
  std::array<std::int64_t, 3> solve_ns{};
  std::array<bool, 3> solve_ok{};
  Rhs answers;
  bool complete() const {
    return factor_ok && std::all_of(solve_ok.begin(), solve_ok.end(), [](bool value) { return value; });
  }
};

class NativeAat {
 public:
  NativeAat(const Header& shape, std::span<const Index> starts, std::span<const Index> rows,
      std::span<const double> values)
    : transpose_pattern_(solver::detail::cholmod_aat::build_transpose_pattern(
          shape.nrow, shape.ncol, starts, rows, structural_budget, {})) {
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
      matrix_.p = const_cast<Index*>(starts.data());
      matrix_.i = const_cast<Index*>(rows.data());
      matrix_.itype = CHOLMOD_LONG;
      matrix_.xtype = CHOLMOD_PATTERN;
      matrix_.dtype = CHOLMOD_DOUBLE;
      matrix_.sorted = matrix_.packed = 1;

      const auto start = Clock::now();
      factor_ = cholmod_l_analyze(&matrix_, &common_);
      analysis_ns = since(start);
      require(factor_ && common_.status == CHOLMOD_OK && factor_->is_super &&
              factor_->itype == CHOLMOD_LONG && factor_->n == shape.nrow &&
              factor_->xsize <= structural_budget && factor_->Perm, "CHOLMOD 符号因子不符");
      const auto* permutation = static_cast<const Index*>(factor_->Perm);
      for (std::size_t row = 0; row < matrix_.nrow; ++row)
        require(permutation[row] == static_cast<Index>(row), "CHOLMOD 改变输入自然排列");
      transpose_ = matrix_;
      transpose_.nrow = matrix_.ncol;
      transpose_.ncol = matrix_.nrow;
      transpose_.p = transpose_pattern_.starts.data();
      transpose_.i = transpose_pattern_.rows.data();
      transpose_.xtype = CHOLMOD_REAL;
      matrix_.xtype = CHOLMOD_REAL;
      matrix_.x = const_cast<double*>(values.data());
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
  std::int64_t analysis_ns = 0;

  Result measure(const Rhs& rhs, std::span<const std::size_t> order) {
    Result output;
    double beta[2]{};
    auto start = Clock::now();
    const int factored = solver_cholmod_aat_numeric(&matrix_, &transpose_, beta,
        factor_, &common_, transpose_pattern_.source_slots.data());
    output.factor_ns = since(start);
    output.status = common_.status;
    output.minor = factor_->minor;
    output.blas_ok = common_.blas_ok != 0;
    start = Clock::now();
    output.factor_ok = factored && output.status == CHOLMOD_OK && output.blas_ok &&
                       factor_->minor == factor_->n && finite_factor();
    output.factor_check_ns = since(start);
    if (!output.factor_ok) return output;
    for (std::size_t i = 0; i < roles.size(); ++i) {
      cholmod_dense input{};
      input.nrow = input.d = input.nzmax = matrix_.nrow;
      input.ncol = 1;
      input.x = const_cast<double*>(rhs[i].data());
      input.xtype = CHOLMOD_REAL;
      input.dtype = CHOLMOD_DOUBLE;
      start = Clock::now();
      const int solved = cholmod_l_solve2(CHOLMOD_A, factor_, &input, nullptr, &answer_, nullptr,
                                          &work_, &extra_, &common_);
      output.solve_ns[i] = since(start);
      output.status = common_.status;
      if (!solved || output.status != CHOLMOD_OK || !answer_ || !answer_->x ||
          answer_->nrow != matrix_.nrow || answer_->ncol != 1 ||
          answer_->xtype != CHOLMOD_REAL || answer_->dtype != CHOLMOD_DOUBLE) break;
      const auto* values = static_cast<const double*>(answer_->x);
      if (!finite({values, matrix_.nrow})) break;
      output.answers[i].resize(matrix_.nrow);
      for (std::size_t row = 0; row < matrix_.nrow; ++row)
        output.answers[i][order[row]] = values[row];
      output.solve_ok[i] = true;
    }
    return output;
  }

 private:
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

  cholmod_common common_{};
  cholmod_sparse matrix_{}, transpose_{};
  cholmod_factor* factor_ = nullptr;
  cholmod_dense* answer_ = nullptr;
  cholmod_dense* work_ = nullptr;
  cholmod_dense* extra_ = nullptr;
  solver::detail::cholmod_aat::TransposePattern transpose_pattern_;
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

bool print_arm(std::ostream& output, const Result& result, const Capture& capture) {
  output << "{\"factor_ns\":" << result.factor_ns << ",\"factor_check_ns\":" << result.factor_check_ns
         << ",\"status\":" << result.status << ",\"minor\":" << result.minor
         << ",\"factor_ok\":" << result.factor_ok << ",\"blas_ok\":" << result.blas_ok
         << ",\"solves\":[";
  bool diagnostics_finite = result.complete();
  for (std::size_t i = 0; i < roles.size(); ++i) {
    if (i) output << ',';
    output << "{\"role\":\"" << roles[i] << "\",\"ns\":" << result.solve_ns[i]
           << ",\"ok\":" << result.solve_ok[i];
    if (result.solve_ok[i]) {
      const auto error = residual(capture, result.answers[i], capture.rhs[i]);
      diagnostics_finite = diagnostics_finite && error.finite;
      output << ",\"residual_finite\":" << error.finite;
      if (error.finite)
        output << ",\"max_absolute_residual\":" << error.absolute
               << ",\"max_rectangular_majorant_scaled_residual\":" << error.scaled_by_rectangular_majorant;
    }
    output << '}';
  }
  output << "]}";
  return diagnostics_finite;
}

void print_deltas(std::ostream& output, const Result& baseline, const Result& candidate,
    const std::optional<Rhs>& reference, bool& reference_exact) {
  output << ",\"comparisons\":[";
  for (std::size_t i = 0; i < roles.size(); ++i) {
    if (i) output << ',';
    output << "{\"role\":\"" << roles[i] << '"';
    if (reference) {
      if (baseline.solve_ok[i]) {
        const auto changed = bit_changes(baseline.answers[i], (*reference)[i]);
        output << ",\"baseline_reference_bit_changes\":" << changed;
        reference_exact = reference_exact && changed == 0;
      } else {
        output << ",\"baseline_reference_bit_changes\":null";
        reference_exact = false;
      }
    }
    if (baseline.solve_ok[i] && candidate.solve_ok[i]) {
      const auto& a = baseline.answers[i];
      const auto& b = candidate.answers[i];
      long double absolute = 0, scale = 0;
      for (std::size_t j = 0; j < a.size(); ++j) {
        absolute = std::max(absolute, std::abs(static_cast<long double>(a[j]) - b[j]));
        scale = std::max({scale, std::abs(static_cast<long double>(a[j])),
                         std::abs(static_cast<long double>(b[j]))});
      }
      output << ",\"candidate_baseline_bit_changes\":" << bit_changes(a, b);
      if (std::isfinite(absolute))
        output << ",\"max_solution_difference\":" << absolute
               << ",\"scaled_solution_difference\":" << absolute / std::max(1.0L, scale);
    }
    output << '}';
  }
  output << ']';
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
    require(argc >= 4 && argc <= 6, "用法：replay CAPTURE.bin PERM.txt REPORT.json [REPEATS] [REFERENCE.bin]");
    const auto repeat = argc > 4 ? repetitions(argv[4]) : 1;
    require(!std::filesystem::exists(argv[3]), "数值重放报告已存在");
    const auto capture = read_capture(argv[1]);
    const auto n = static_cast<std::size_t>(capture.header.nrow);
    const auto permutation = read_permutation(argv[2], n);
    const auto changed = reorder(capture, permutation);
    std::vector<std::size_t> identity(n);
    std::iota(identity.begin(), identity.end(), std::size_t{0});
    std::optional<Rhs> reference;
    if (argc == 6) reference = read_reference(argv[5], capture.header);

    openblas_set_num_threads(1);
    require(openblas_get_num_threads() == 1, "OpenBLAS 未使用单线程");
    NativeAat baseline(capture.header, capture.starts, capture.rows, capture.values);
    NativeAat candidate(capture.header, capture.starts, changed.rows, changed.values);
    std::ofstream output(argv[3], std::ios::binary);
    require(output.is_open(), "无法创建数值重放报告");
    output << std::boolalpha << std::setprecision(std::numeric_limits<long double>::max_digits10)
           << "{\"schema\":1,\"epoch\":" << capture.header.epoch << ",\"nrow\":" << n
           << ",\"ncol\":" << capture.header.ncol << ",\"nnz\":" << capture.header.nnz
           << ",\"single_thread\":true,\"reference_present\":" << reference.has_value()
           << ",\"baseline_symbolic_ns\":" << baseline.analysis_ns
           << ",\"candidate_symbolic_ns\":" << candidate.analysis_ns
           << ",\"baseline_factor_slots\":" << baseline.factor_slots()
           << ",\"candidate_factor_slots\":" << candidate.factor_slots()
           << ",\"baseline_supernodes\":" << baseline.supernodes()
           << ",\"candidate_supernodes\":" << candidate.supernodes() << ",\"pairs\":[";
    bool all_complete = true, all_diagnostics_finite = true, reference_exact = true;
    for (std::size_t i = 0; i < repeat; ++i) {
      Result first, second;
      if (i % 2 == 0) {
        first = baseline.measure(capture.rhs, identity);
        second = candidate.measure(changed.rhs, permutation);
      } else {
        second = candidate.measure(changed.rhs, permutation);
        first = baseline.measure(capture.rhs, identity);
      }
      all_complete = all_complete && first.complete() && second.complete();
      if (i) output << ',';
      output << "{\"baseline_first\":" << (i % 2 == 0) << ",\"baseline\":";
      all_diagnostics_finite = print_arm(output, first, capture) && all_diagnostics_finite;
      output << ",\"candidate\":";
      all_diagnostics_finite = print_arm(output, second, capture) && all_diagnostics_finite;
      print_deltas(output, first, second, reference, reference_exact);
      output << '}';
    }
    output << "],\"all_native_solves_passed\":" << all_complete
           << ",\"all_residuals_finite\":" << all_diagnostics_finite << ",\"baseline_reference_exact\":";
    if (reference) output << reference_exact; else output << "null";
    output << "}\n";
    output.close();
    require(output.good(), "无法写完数值重放报告");
    return all_complete && all_diagnostics_finite && reference_exact ? 0 : 2;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
