#include "solver/detail/multifrontal_ldl.hpp"

#include <amd.h>
#include <qdldl.h>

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
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

extern "C" void openblas_set_num_threads(int);
extern "C" int openblas_get_num_threads();

namespace {

using Index = std::int64_t;
using Slot = std::uint32_t;
using Clock = std::chrono::steady_clock;
using Vector = std::vector<double>;
using Rhs = std::array<Vector, 3>;
constexpr std::size_t limit = 16'777'216;
constexpr std::uint64_t pair_limit = 8'000'000;
constexpr long double diagnostic_limit = 1e-9L;
constexpr Slot no_slot = std::numeric_limits<Slot>::max();
constexpr Slot coupling = no_slot - 1;
constexpr Slot positive_diagonal = no_slot - 2;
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

struct Term {
  Slot row, col, left, right;
};

void sort_terms(std::vector<Term>& terms) {
  std::sort(terms.begin(), terms.end(), [](const Term& a, const Term& b) {
    return std::tie(a.col, a.row, a.left, a.right) < std::tie(b.col, b.row, b.left, b.right);
  });
}

void collapse(std::span<const Term> terms, std::vector<Index>& starts, std::vector<Index>& rows) {
  std::fill(starts.begin(), starts.end(), 0);
  rows.clear();
  Slot previous_row = no_slot, previous_col = no_slot;
  for (const auto& term : terms) {
    if (term.row == previous_row && term.col == previous_col) continue;
    rows.push_back(term.row);
    ++starts[term.col + 1];
    previous_row = term.row;
    previous_col = term.col;
  }
  std::partial_sum(starts.begin(), starts.end(), starts.begin());
}

struct Mixed {
  std::string failure;
  std::vector<Slot> kept, old_to_new;
  std::vector<Term> terms;
  std::vector<Index> starts, rows;
  std::vector<std::int8_t> signs;
  std::unique_ptr<solver::detail::MultifrontalLdl> ldl;
  std::size_t dimension = 0, eliminated = 0;
  std::uint64_t eliminated_pairs = 0;
  std::int64_t assembly_ns = 0, amd_ns = 0, analysis_ns = 0, predicted_factor_nnz = 0;
  double amd_lnz = 0, amd_ldl_work = 0;
};

void prepare(Mixed& arm, const Capture& matrix) {
  const auto start = Clock::now();
  const auto m = static_cast<Slot>(matrix.header.nrow);
  const auto n = static_cast<Slot>(matrix.header.ncol);
  const auto primal = n - m;
  const auto keep = static_cast<Slot>(arm.kept.size());
  arm.eliminated = primal - keep;
  arm.dimension = keep + m;
  require(arm.dimension <= limit, "混合 KKT 维数超过原结构预算");
  const auto add = [&](Slot row, Slot col, Slot left, Slot right) {
    require(arm.terms.size() < limit, "混合 KKT 贡献超过原结构预算");
    arm.terms.push_back({row, col, left, right});
  };
  for (Slot col = 0; col < arm.dimension; ++col)
    add(col, col, no_slot, col < keep ? positive_diagonal : no_slot);
  Slot kept_position = 0;
  for (Slot col = 0; col < n; ++col) {
    const auto begin = static_cast<Slot>(matrix.starts[col]), end = static_cast<Slot>(matrix.starts[col + 1]);
    if (kept_position < keep && arm.kept[kept_position] == col) {
      for (Slot source = begin; source < end; ++source)
        add(kept_position, keep + static_cast<Slot>(matrix.rows[source]), source, coupling);
      ++kept_position;
    } else {
      const auto degree = static_cast<std::uint64_t>(end - begin);
      const auto pairs = degree * (degree + 1) / 2;
      require(pairs <= pair_limit - arm.eliminated_pairs, "混合 KKT 消去对数超过预算");
      arm.eliminated_pairs += pairs;
      for (Slot right = begin; right < end; ++right) {
        for (Slot left = begin; left <= right; ++left) {
          add(keep + static_cast<Slot>(matrix.rows[left]), keep + static_cast<Slot>(matrix.rows[right]), left, right);
        }
      }
    }
  }
  sort_terms(arm.terms);
  arm.starts.resize(arm.dimension + 1);
  collapse(arm.terms, arm.starts, arm.rows);
  arm.assembly_ns = elapsed(start);

  std::vector<Index> order(arm.dimension);
  double stats[AMD_INFO]{};
  const auto amd_start = Clock::now();
  const auto ordered = amd_l_order(static_cast<Index>(arm.dimension), arm.starts.data(), arm.rows.data(),
                                   order.data(), nullptr, stats);
  arm.amd_ns = elapsed(amd_start);
  require(ordered == AMD_OK, "混合 KKT 的单次 AMD 分析失败");
  arm.amd_lnz = stats[AMD_LNZ];
  arm.amd_ldl_work = stats[AMD_NDIV] + 2 * stats[AMD_NMULTSUBS_LDL];

  const auto packing_start = Clock::now();
  arm.old_to_new.assign(arm.dimension, no_slot);
  arm.signs.resize(arm.dimension);
  for (Slot i = 0; i < arm.dimension; ++i) {
    const auto old = order[i];
    require(old >= 0 && static_cast<std::size_t>(old) < arm.dimension && arm.old_to_new[old] == no_slot,
            "AMD 排列无效");
    arm.old_to_new[old] = i;
    arm.signs[i] = old < keep ? 1 : -1;
  }
  for (auto& term : arm.terms) {
    term.row = arm.old_to_new[term.row];
    term.col = arm.old_to_new[term.col];
    if (term.row > term.col) std::swap(term.row, term.col);
  }
  sort_terms(arm.terms);
  collapse(arm.terms, arm.starts, arm.rows);
  arm.assembly_ns += elapsed(packing_start);

  const auto analysis = Clock::now();
  arm.ldl = std::make_unique<solver::detail::MultifrontalLdl>(arm.dimension, arm.starts, arm.rows, arm.signs);
  arm.analysis_ns = elapsed(analysis);
  // 适配器的公开槽数只在第一次真实数值分解后可读。预测值另从相同排序的标量树取得。
  std::vector<QDLDL_int> ap(arm.starts.begin(), arm.starts.end()), ai(arm.rows.begin(), arm.rows.end());
  std::vector<QDLDL_int> work(arm.dimension), counts(arm.dimension), tree(arm.dimension);
  const auto scalar = QDLDL_etree(static_cast<QDLDL_int>(arm.dimension), ap.data(), ai.data(),
                                 work.data(), counts.data(), tree.data());
  require(scalar >= 0, "混合 KKT 精确标量填充统计失败");
  arm.predicted_factor_nnz = static_cast<std::int64_t>(scalar) + static_cast<std::int64_t>(arm.dimension);
}



bool assemble(const Mixed& arm, const Capture& input, Vector& values) {
  values.clear();
  values.reserve(arm.rows.size());
  std::size_t i = 0;
  while (i < arm.terms.size()) {
    const auto coordinate = arm.terms[i];
    long double value = 0;
    do {
      const auto& term = arm.terms[i++];
      if (term.right == positive_diagonal) value += 1;
      else if (term.right == coupling) value += input.values[term.left];
      else if (term.right != no_slot)
        value -= static_cast<long double>(input.values[term.left]) * input.values[term.right];
    } while (i < arm.terms.size() && arm.terms[i].row == coordinate.row && arm.terms[i].col == coordinate.col);
    double prepared;
    if (!narrow(value, prepared)) return false;
    values.push_back(prepared);
  }
  return values.size() == arm.rows.size();
}

bool recover(const Mixed& arm, const Capture& capture, const Vector& permuted, Vector& x, Vector& y) {
  const auto kept = arm.kept.size();
  const auto m = static_cast<std::size_t>(capture.header.nrow);
  const auto n = static_cast<std::size_t>(capture.header.ncol);
  x.resize(n);
  y.resize(m);
  for (std::size_t row = 0; row < m; ++row) y[row] = permuted[arm.old_to_new[kept + row]];
  std::size_t index = 0;
  for (std::size_t col = 0; col < n; ++col) {
    if (index < kept && arm.kept[index] == col) {
      x[col] = permuted[arm.old_to_new[index++]];
    } else {
      long double value = 0;
      for (auto source = capture.starts[col]; source < capture.starts[col + 1]; ++source)
        value += static_cast<long double>(capture.values[source]) * y[capture.rows[source]];
      if (!narrow(-value, x[col])) return false;
    }
  }
  return true;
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

struct Direction {
  Solve direct;
  std::optional<Solve> correction;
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


bool correction_rhs(const Mixed& arm, const Capture& matrix, const Vector& x, const Vector& y,
                    std::size_t role, Vector& rhs) {
  // 从原矩形系数宽累加全空间残差 r_x、r_y，再消去 r_x 的补集。
  const auto keep = arm.kept.size();
  std::vector<long double> defect(arm.dimension), eliminated_defect(y.size());
  for (std::size_t row = 0; row < y.size(); ++row) defect[keep + row] = -static_cast<long double>(matrix.rhs[role][row]);
  std::size_t j = 0;
  for (std::size_t col = 0; col < x.size(); ++col) {
    const auto first = matrix.starts[col], end = matrix.starts[col + 1];
    long double dot = 0;
    for (auto k = first; k < end; ++k)
      dot += static_cast<long double>(matrix.values[k]) * y[matrix.rows[k]];
    const long double primal_defect = -static_cast<long double>(x[col]) - dot;
    const bool retained = j < keep && arm.kept[j] == col;
    if (retained) defect[j++] = primal_defect;
    for (auto k = first; k < end; ++k) {
      const auto row = static_cast<std::size_t>(matrix.rows[k]);
      const long double coefficient = matrix.values[k];
      defect[keep + row] -= coefficient * x[col];
      if (!retained) eliminated_defect[row] += coefficient * primal_defect;
    }
  }
  rhs.resize(arm.dimension);
  for (std::size_t i = 0; i < keep; ++i)
    if (!narrow(defect[i], rhs[arm.old_to_new[i]])) return false;
  for (std::size_t row = 0; row < y.size(); ++row) {
    if (!narrow(defect[keep + row] - eliminated_defect[row], rhs[arm.old_to_new[keep + row]])) return false;
  }
  return true;
}

bool recover_and_assess(const Mixed& arm, const Capture& capture, const Vector& rhs, std::size_t role,
                       Vector& x, Vector& y, Solve& result) {
  const auto start = Clock::now();
  const bool recovered = recover(arm, capture, rhs, x, y);
  result.recovery_ns = elapsed(start);
  if (!recovered) {
    result.failure = "nonfinite_recovery";
    return false;
  }
  const auto started = Clock::now();
  result.ok = assess(capture, x, y, role, result);
  result.assessment_ns = elapsed(started);
  if (!result.ok) result.failure = "nonfinite_residual";
  return result.ok;
}

Solve correct(Mixed& arm, const Capture& matrix, const Vector& base, const Vector& x, const Vector& y,
              std::size_t role) {
  Solve result;
  Vector refined;
  const auto rhs_start = Clock::now();
  const bool ready = correction_rhs(arm, matrix, x, y, role, refined);
  result.rhs_assembly_ns = elapsed(rhs_start);
  if (!ready) {
    result.failure = "correction_rhs_not_representable";
    return result;
  }
  const auto solve_start = Clock::now();
  const bool solved = arm.ldl->solve(refined);
  result.solve_ns = elapsed(solve_start);
  if (!solved) {
    result.failure = "correction_solve_rejected";
    return result;
  }
  const auto update_start = Clock::now();
  for (std::size_t i = 0; i < refined.size(); ++i) {
    if (!narrow(static_cast<long double>(base[i]) + refined[i], refined[i])) {
      result.update_ns = elapsed(update_start);
      result.failure = "correction_update_not_representable";
      return result;
    }
  }
  result.update_ns = elapsed(update_start);
  Vector result_x, result_y;
  recover_and_assess(arm, matrix, refined, role, result_x, result_y, result);
  return result;
}

struct Repeat {
  std::int64_t assembly_ns = 0, factor_ns = 0;
  std::int64_t factor_nnz = 0, regularized_pivots = 0;
  bool assembly_ok = false, factor_ok = false;
  std::string failure;
  std::array<Direction, 3> solves;

  bool complete() const {
    return factor_ok && std::all_of(solves.begin(), solves.end(),
        [](const Direction& item) { return item.direct.ok; });
  }
};

Repeat measure(Mixed& arm, const Capture& capture) {
  Repeat out;
  const auto start = Clock::now();
  Vector values;
  out.assembly_ok = assemble(arm, capture, values);
  out.assembly_ns = elapsed(start);
  if (!out.assembly_ok) {
    out.failure = "mixed_matrix_not_representable";
    return out;
  }
  const auto begin_factor = Clock::now();
  out.factor_ok = arm.ldl->factor(values);
  out.factor_ns = elapsed(begin_factor);
  if (!out.factor_ok) {
    out.failure = "factor_rejected";
    return out;
  }
  out.factor_nnz = arm.ldl->factor_nonzeros();
  out.regularized_pivots = arm.ldl->regularized_pivots();
  const auto kept = arm.kept.size();
  for (std::size_t i = 0; i < roles.size(); ++i) {
    auto& direction = out.solves[i];
    auto& s = direction.direct;
    const auto rhs_start = Clock::now();
    Vector rhs(arm.dimension);
    for (std::size_t row = 0; row < capture.rhs[i].size(); ++row)
      rhs[arm.old_to_new[kept + row]] = -capture.rhs[i][row];
    s.rhs_assembly_ns = elapsed(rhs_start);
    const auto solve_start = Clock::now();
    const bool solved = arm.ldl->solve(rhs);
    s.solve_ns = elapsed(solve_start);
    if (!solved) {
      s.failure = "solve_rejected";
      if (out.failure.empty()) out.failure = s.failure;
      continue;
    }
    Vector x, y;
    if (!recover_and_assess(arm, capture, rhs, i, x, y, s)) {
      if (out.failure.empty()) out.failure = s.failure;
      continue;
    }
    if (out.regularized_pivots == 0 && !s.diagnostic_pass())
      direction.correction = correct(arm, capture, rhs, x, y, i);
  }
  return out;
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

void write_solve_fields(std::ostream& out, const Solve& row) {
  out << "\"rhs_assembly_ns\":" << row.rhs_assembly_ns << ",\"solve_ns\":" << row.solve_ns
      << ",\"recovery_ns\":" << row.recovery_ns << ",\"update_ns\":" << row.update_ns
      << ",\"assessment_ns\":" << row.assessment_ns << ",\"ok\":" << row.ok
      << ",\"diagnostic_pass\":" << row.diagnostic_pass() << ",\"failure\":";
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
}

void write_direction(std::ostream& out, const Direction& item, std::size_t role) {
  out << "{\"role\":\"" << roles[role] << "\",";
  write_solve_fields(out, item.direct);
  out << ",\"correction\":";
  if (item.correction) {
    out << '{';
    write_solve_fields(out, *item.correction);
    out << '}';
  } else out << "null";
  out << ",\"any_diagnostic_pass\":" << (item.direct.diagnostic_pass() ||
      (item.correction && item.correction->diagnostic_pass())) << '}';
}

void write_repeat(std::ostream& out, const Repeat& item) {
  out << "{\"assembly_ok\":" << item.assembly_ok << ",\"factor_ok\":" << item.factor_ok
      << ",\"numeric_assembly_ns\":" << item.assembly_ns << ",\"factor_ns\":" << item.factor_ns
      << ",\"factor_nnz\":" << item.factor_nnz << ",\"regularized_pivots\":" << item.regularized_pivots
      << ",\"failure\":";
  json_string(out, item.failure);
  out << ",\"solves\":[";
  for (std::size_t i = 0; i < item.solves.size(); ++i) {
    if (i) out << ',';
    write_direction(out, item.solves[i], i);
  }
  out << "]}";
}

}  // 匿名命名空间

int main(int argc, char** argv) {
  try {
    static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559 &&
                  std::endian::native == std::endian::little);
    require(argc >= 2, "用法：mixed_replay symbolic STRUCT MASK REPORT 或 mixed_replay numeric CAPTURE REF MASK REPORT [REPEATS]");
    const std::string_view mode = argv[1];
    const bool numeric = mode == "numeric";
    require((mode == "symbolic" && argc == 5) || (numeric && (argc == 6 || argc == 7)), "模式或参数数目无效");
    const char* report = argv[numeric ? 5 : 4];
    require(!std::filesystem::exists(report), "拒绝覆盖重放报告");
    const auto input = numeric ? numeric_capture(argv[2], argv[3]) : symbolic_capture(argv[2]);
    const auto total = argc == 7 ? repetitions(argv[6]) : std::size_t{1};
    openblas_set_num_threads(1);
    require(openblas_get_num_threads() == 1, "OpenBLAS 必须为单线程");

    Mixed arm;
    arm.kept = read_mask(argv[numeric ? 4 : 3], input.header);
    try {
      prepare(arm, input);
    } catch (const std::exception& error) {
      arm.failure = error.what();
    }
    std::vector<Repeat> results;
    if (numeric && arm.failure.empty()) {
      for (std::size_t i = 0; i < total; ++i) {
        try {
          results.push_back(measure(arm, input));
        } catch (const std::exception& error) {
          Repeat failed;
          failed.failure = error.what();
          results.push_back(std::move(failed));
        }
      }
    }

    std::ofstream out(report, std::ios::binary);
    require(out.is_open(), "无法创建重放报告");
    out << std::boolalpha << std::setprecision(std::numeric_limits<long double>::max_digits10)
        << "{\"schema\":1,\"mode\":\"" << mode << "\",\"nrow\":" << input.header.nrow
        << ",\"ncol\":" << input.header.ncol << ",\"nnz\":" << input.header.nnz
        << ",\"epoch\":" << input.header.epoch << ",\"single_thread\":true,\"arms\":[";
    const bool all_complete = arm.failure.empty() && (!numeric || (results.size() == total &&
        std::all_of(results.begin(), results.end(), [](const Repeat& r) { return r.complete(); })));
    out << "{\"selection\":\"fixed_retained_columns\",\"diagnostic_limit\":" << diagnostic_limit
        << ",\"retained_columns\":[";
    for (std::size_t i = 0; i < arm.kept.size(); ++i) {
      if (i) out << ',';
      out << arm.kept[i];
    }
    out << "],\"dimension\":" << arm.dimension << ",\"kept_primal\":" << arm.kept.size()
        << ",\"eliminated_primal\":" << arm.eliminated << ",\"eliminated_pairs\":" << arm.eliminated_pairs
        << ",\"eliminated_regularizers\":" << input.header.nrow << ",\"upper_nnz\":" << arm.rows.size()
        << ",\"assembly_pattern_ns\":" << arm.assembly_ns << ",\"amd_ns\":" << arm.amd_ns
        << ",\"analysis_ns\":" << arm.analysis_ns << ",\"amd_lnz\":" << arm.amd_lnz
        << ",\"amd_ldl_work\":" << arm.amd_ldl_work << ",\"predicted_factor_nnz\":" << arm.predicted_factor_nnz
        << ",\"ok\":" << all_complete << ",\"failure\":";
    json_string(out, arm.failure);
    out << ",\"repeats\":[";
    for (std::size_t i = 0; i < results.size(); ++i) {
      if (i) out << ',';
      write_repeat(out, results[i]);
    }
    out << "]}],\"all_arms_completed\":" << all_complete << "}\n";
    out.close();
    require(out.good(), "重放报告写入失败");
    return all_complete ? 0 : 2;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
