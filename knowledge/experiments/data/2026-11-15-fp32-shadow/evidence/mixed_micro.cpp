#include <cholmod.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <new>
#include <span>
#include <stdexcept>
#include <string_view>
#include <type_traits>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;
using Index = std::int64_t;
constexpr long double tolerance = 1e-11L;
constexpr int correction_limit = 2;
constexpr auto missing = std::numeric_limits<double>::quiet_NaN();

struct Fixture {
  std::string_view family;
  std::string_view expected;
  std::size_t m;
  std::vector<Index> starts{0}, rows;
  std::vector<double> values;
  std::array<std::vector<double>, 2> known, rhs;

  void entry(std::size_t row, double value) {
    rows.push_back(static_cast<Index>(row));
    values.push_back(value);
  }
  void next_column() { starts.push_back(static_cast<Index>(rows.size())); }
};

// 在原始双精度 C 上逐列形成 C(Cᵀx)，保持两次求和的扩展精度。
void product(const Fixture& f, const std::vector<double>& x, std::vector<long double>& y) {
  y.assign(f.m, 0);
  for (std::size_t col = 0; col + 1 < f.starts.size(); ++col) {
    long double dot = 0;
    for (auto k = f.starts[col]; k < f.starts[col + 1]; ++k)
      dot += static_cast<long double>(f.values[k]) * x[f.rows[k]];
    for (auto k = f.starts[col]; k < f.starts[col + 1]; ++k)
      y[f.rows[k]] += static_cast<long double>(f.values[k]) * dot;
  }
}

void build_rhs(Fixture& f) {
  for (std::size_t j = 0; j < f.rhs.size(); ++j) {
    auto& x = f.known[j];
    x.resize(f.m);
    for (std::size_t i = 0; i < f.m; ++i)
      x[i] = (static_cast<int>((i * (j + 3) + j * 7) % 19) - 8) / 8.0;
    std::vector<long double> y;
    product(f, x, y);
    f.rhs[j].assign(y.begin(), y.end());
  }
}

Fixture band(std::size_t m, std::size_t width) {
  Fixture f{width == 4 ? "narrow" : "wide", "single_accept", m};
  for (std::size_t col = 0; col < m; ++col) {
    for (std::size_t row = col; row < std::min(m, col + width); ++row) {
      const int code = static_cast<int>((row * 19 + col * 7 + row * col) % 13) - 6;
      f.entry(row, (code == 0 ? 1 : code) / 32.0);
    }
    f.next_column();
  }
  for (std::size_t row = 0; row < m; ++row) {
    f.entry(row, 1.125 + static_cast<double>(row % 7) / 16.0);
    f.next_column();
  }
  build_rhs(f);
  return f;
}

Fixture negative(std::string_view family) {
  Fixture f{family, family == "single_loses_spd" ? "factor_not_posdef" : "matrix_unrepresentable", 2};
  if (family == "single_loses_spd") {
    // 真实 Gram 为 [1+2^-30,1;1,1+2^-30]，单精度装配会丢失小对角增量。
    f.entry(0, 1);
    f.entry(1, 1);
    f.next_column();
    for (std::size_t row = 0; row < f.m; ++row) {
      f.entry(row, std::sqrt(std::ldexp(1.0, -30)));
      f.next_column();
    }
  } else {
    f.entry(0, family == "single_cast_overflow" ? std::ldexp(1.0, 130) : std::ldexp(1.0, -160));
    f.next_column();
    f.entry(0, 1);
    f.next_column();
    f.entry(1, 1);
    f.next_column();
  }
  build_rhs(f);
  return f;
}

template <class Scalar, class Input>
bool convert(const std::vector<Input>& in, std::vector<Scalar>& out) {
  out.resize(in.size());
  for (std::size_t i = 0; i < in.size(); ++i) {
    const auto value = static_cast<long double>(in[i]);
    if (!std::isfinite(value) || std::abs(value) > std::numeric_limits<Scalar>::max()) return false;
    out[i] = static_cast<Scalar>(value);
    if (!std::isfinite(out[i]) || (value != 0 && out[i] == 0)) return false;
  }
  return true;
}

struct Direction {
  int solves = 0, residuals = 0, corrections = 0;
  double initial_residual = missing, final_residual = missing, forward_error = missing;
  bool accepted = false;
};

struct Work {
  std::string_view status = "not_attempted";
  int analyze_status = 0, factor_status = 0, factor_return = 0;
  std::int64_t factor_minor = -1;
  std::size_t factor_entries = 0;
  std::array<Direction, 2> directions;
  bool accepted = false;
};

struct Resources {
  cholmod_common common{};
  cholmod_factor* factor = nullptr;
  cholmod_dense *solution = nullptr, *work = nullptr, *extra = nullptr;

  Resources() {
    if (!cholmod_l_start(&common)) throw std::runtime_error("CHOLMOD 初始化失败");
    common.print = 0;
    common.error_handler = nullptr;
    common.supernodal = CHOLMOD_SUPERNODAL;
    common.nmethods = 1;
    common.method[0].ordering = CHOLMOD_NATURAL;
    common.postorder = 0;
    common.final_asis = 1;
    common.useGPU = 0;
    common.nthreads_max = 1;
    common.dbound = 0;
    common.sbound = 0;
    common.quick_return_if_not_posdef = 1;
  }
  ~Resources() {
    cholmod_l_free_dense(&solution, &common);
    cholmod_l_free_dense(&work, &common);
    cholmod_l_free_dense(&extra, &common);
    cholmod_l_free_factor(&factor, &common);
    cholmod_l_finish(&common);
  }
  Resources(const Resources&) = delete;
  Resources& operator=(const Resources&) = delete;
};

template <class Scalar>
constexpr int dtype = std::is_same_v<Scalar, float> ? CHOLMOD_SINGLE : CHOLMOD_DOUBLE;

template <class Scalar>
bool finite_factor(const cholmod_factor& factor) {
  if (factor.itype != CHOLMOD_LONG || !factor.super || !factor.pi || !factor.px) return false;
  const auto* super = static_cast<const Index*>(factor.super);
  const auto* pointers = static_cast<const Index*>(factor.pi);
  const auto* offsets = static_cast<const Index*>(factor.px);
  const auto* values = static_cast<const Scalar*>(factor.x);
  for (std::size_t node = 0; node < factor.nsuper; ++node) {
    const auto columns = super[node + 1] - super[node];
    const auto rows = pointers[node + 1] - pointers[node];
    const auto offset = offsets[node];
    if (columns <= 0 || rows < columns || offset < 0 || static_cast<std::size_t>(offset) > factor.xsize ||
        static_cast<std::size_t>(columns) > (factor.xsize - static_cast<std::size_t>(offset)) /
            static_cast<std::size_t>(rows)) return false;
    for (Index col = 0; col < columns; ++col) {
      const auto begin = offset + col * rows;
      if (!(values[begin + col] > 0)) return false;
      // 超节点上三角占位不属于因子数值。
      for (Index row = col; row < rows; ++row)
        if (!std::isfinite(values[begin + row])) return false;
    }
  }
  return true;
}

template <class Scalar>
std::span<const Scalar> solve(Resources& r, std::span<const Scalar> rhs, Direction& d) {
  cholmod_dense input{};
  input.nrow = input.d = input.nzmax = rhs.size();
  input.ncol = 1;
  input.x = const_cast<Scalar*>(rhs.data());
  input.xtype = CHOLMOD_REAL;
  input.dtype = dtype<Scalar>;
  ++d.solves;
  if (!cholmod_l_solve2(CHOLMOD_A, r.factor, &input, nullptr, &r.solution, nullptr,
      &r.work, &r.extra, &r.common) || r.common.status != CHOLMOD_OK || !r.solution ||
      r.solution->nrow != rhs.size() || r.solution->ncol != 1 || !r.solution->x ||
      r.solution->xtype != CHOLMOD_REAL || r.solution->dtype != dtype<Scalar>) return {};
  const std::span<const Scalar> answer(static_cast<const Scalar*>(r.solution->x), rhs.size());
  if (!std::all_of(answer.begin(), answer.end(), [](Scalar value) { return std::isfinite(value); })) return {};
  return answer;
}

long double residual(const Fixture& f, std::size_t j, const std::vector<double>& x,
                     std::vector<long double>& defect) {
  product(f, x, defect);
  long double error = 0, scale = 1;
  for (std::size_t row = 0; row < f.m; ++row) {
    defect[row] = static_cast<long double>(f.rhs[j][row]) - defect[row];
    if (!std::isfinite(defect[row])) return std::numeric_limits<long double>::infinity();
    error = std::max(error, std::abs(defect[row]));
    scale = std::max(scale, std::abs(static_cast<long double>(f.rhs[j][row])));
  }
  return error / scale;
}

template <class Scalar>
void run_stage(const Fixture& f, Work& w) {
  constexpr bool single = std::is_same_v<Scalar, float>;
  try {
    std::vector<float> matrix32;
    void* matrix_values = const_cast<double*>(f.values.data());
    if constexpr (single) {
      if (!convert(f.values, matrix32)) { w.status = "matrix_unrepresentable"; return; }
      matrix_values = matrix32.data();
    }
    Resources r;
    cholmod_sparse matrix{};
    matrix.nrow = f.m;
    matrix.ncol = f.starts.size() - 1;
    matrix.nzmax = f.values.size();
    matrix.p = const_cast<Index*>(f.starts.data());
    matrix.i = const_cast<Index*>(f.rows.data());
    matrix.itype = CHOLMOD_LONG;
    matrix.stype = 0;
    matrix.packed = matrix.sorted = 1;
    matrix.xtype = CHOLMOD_PATTERN;
    matrix.dtype = dtype<Scalar>;
    r.factor = cholmod_l_analyze(&matrix, &r.common);
    w.analyze_status = r.common.status;
    if (!r.factor || r.common.status != CHOLMOD_OK) { w.status = "analyze_failed"; return; }
    matrix.x = matrix_values;
    matrix.xtype = CHOLMOD_REAL;
    w.factor_return = cholmod_l_factorize(&matrix, r.factor, &r.common);
    w.factor_status = r.common.status;
    w.factor_minor = static_cast<std::int64_t>(r.factor->minor);
    w.factor_entries = r.factor->xsize;
    if (r.common.status == CHOLMOD_NOT_POSDEF ||
        (w.factor_return && r.common.status == CHOLMOD_OK && r.factor->minor != r.factor->n)) {
      w.status = "factor_not_posdef";
      return;
    }
    if (!w.factor_return || r.common.status != CHOLMOD_OK || !r.factor->is_super || !r.factor->is_ll ||
        r.factor->xtype != CHOLMOD_REAL || r.factor->dtype != dtype<Scalar> || !r.factor->x) {
      w.status = "factor_failed";
      return;
    }
    if (!finite_factor<Scalar>(*r.factor)) {
      w.status = "factor_invalid_values";
      return;
    }
    for (std::size_t j = 0; j < f.rhs.size(); ++j) {
      auto& d = w.directions[j];
      std::vector<float> rhs32;
      std::span<const Scalar> input;
      if constexpr (single) {
        if (!convert(f.rhs[j], rhs32)) { w.status = "rhs_unrepresentable"; return; }
        input = rhs32;
      } else input = f.rhs[j];
      const auto initial = solve<Scalar>(r, input, d);
      if (initial.empty()) { w.status = "initial_solve_failed"; return; }
      std::vector<double> x(initial.begin(), initial.end());
      std::vector<long double> defect;
      for (int step = 0;; ++step) {
        const auto error = residual(f, j, x, defect);
        ++d.residuals;
        d.final_residual = static_cast<double>(error);
        if (step == 0) d.initial_residual = d.final_residual;
        if (error <= tolerance) break;
        if (!std::isfinite(error) || !single || step == correction_limit) {
          w.status = "original_residual_rejected";
          return;
        }
        if (!convert(defect, rhs32)) { w.status = "correction_rhs_unrepresentable"; return; }
        ++d.corrections;
        if constexpr (single) {
          const auto delta = solve<float>(r, rhs32, d);
          if (delta.empty()) { w.status = "correction_solve_failed"; return; }
          for (std::size_t i = 0; i < f.m; ++i) {
            x[i] += delta[i];
            if (!std::isfinite(x[i])) { w.status = "correction_nonfinite"; return; }
          }
        }
      }
      d.forward_error = 0;
      for (std::size_t i = 0; i < f.m; ++i)
        d.forward_error = std::max(d.forward_error, std::abs(x[i] - f.known[j][i]));
      d.accepted = true;
    }
    w.status = "accepted";
    w.accepted = true;
  } catch (const std::bad_alloc&) {
    w.status = "allocation_failure";
  } catch (const std::exception&) {
    w.status = "exception";
  }
}

const char* boolean(bool value) { return value ? "true" : "false"; }

void emit_number(double value) {
  if (std::isfinite(value)) std::cout << value;
  else std::cout << "null";
}

void emit(const Work& w) {
  std::cout << "{\"status\":\"" << w.status << "\",\"accepted\":" << boolean(w.accepted)
      << ",\"analyze_status\":" << w.analyze_status << ",\"factor_status\":" << w.factor_status
      << ",\"factor_return\":" << w.factor_return << ",\"factor_minor\":" << w.factor_minor
      << ",\"factor_entries\":" << w.factor_entries << ",\"directions\":[";
  for (std::size_t i = 0; i < w.directions.size(); ++i) {
    const auto& d = w.directions[i];
    if (i != 0) std::cout << ',';
    std::cout << "{\"solves\":" << d.solves << ",\"residuals\":" << d.residuals
        << ",\"corrections\":" << d.corrections << ",\"accepted\":" << boolean(d.accepted)
        << ",\"initial_residual\":";
    emit_number(d.initial_residual);
    std::cout << ",\"final_residual\":";
    emit_number(d.final_residual);
    std::cout << ",\"forward_error\":";
    emit_number(d.forward_error);
    std::cout << '}';
  }
  std::cout << "]}";
}

bool sample(const Fixture& f, int repeat) {
  Work reference, single, fallback;
  double reference_seconds = 0, mixed_seconds = 0, single_seconds = 0, fallback_seconds = 0;
  const auto run_reference = [&] {
    const auto begin = Clock::now();
    run_stage<double>(f, reference);
    reference_seconds = std::chrono::duration<double>(Clock::now() - begin).count();
  };
  const auto run_mixed = [&] {
    const auto begin = Clock::now();
    run_stage<float>(f, single);
    const auto after_single = Clock::now();
    single_seconds = std::chrono::duration<double>(after_single - begin).count();
    // 任意候选方向不合格时，用全新的双精度对象重求两方向。
    if (!single.accepted) run_stage<double>(f, fallback);
    const auto end = Clock::now();
    mixed_seconds = std::chrono::duration<double>(end - begin).count();
    if (!single.accepted) fallback_seconds = std::chrono::duration<double>(end - after_single).count();
  };
  if (repeat % 2 == 0) { run_reference(); run_mixed(); }
  else { run_mixed(); run_reference(); }
  const bool accepted = single.accepted || fallback.accepted;
  const bool observed = f.expected == "single_accept" ? single.accepted : single.status == f.expected;
  std::cout << "{\"record\":\"pair\",\"family\":\"" << f.family << "\",\"expected\":\"" << f.expected
      << "\",\"m\":" << f.m << ",\"ncol\":" << f.starts.size() - 1 << ",\"nnz\":" << f.values.size()
      << ",\"repeat\":" << repeat << ",\"reference_first\":" << boolean(repeat % 2 == 0)
      << ",\"reference_seconds\":" << reference_seconds << ",\"mixed_seconds\":" << mixed_seconds
      << ",\"single_seconds\":" << single_seconds << ",\"fallback_seconds\":" << fallback_seconds
      << ",\"mixed_accepted\":" << boolean(accepted) << ",\"expected_observed\":" << boolean(observed)
      << ",\"reference\":";
  emit(reference);
  std::cout << ",\"single\":";
  emit(single);
  std::cout << ",\"fallback\":";
  emit(fallback);
  std::cout << "}\n";
  return reference.accepted && accepted && observed;
}

}  // 匿名命名空间

int main() {
  std::cout << std::setprecision(17);
  std::cout << "{\"record\":\"design\",\"schema\":1,\"tolerance\":" << tolerance
      << ",\"directions\":2,\"correction_limit\":" << correction_limit
      << ",\"band_repeats\":6,\"control_repeats\":2}\n";
  int pairs = 0, passed = 0;
  for (const auto m : {64u, 256u, 1024u, 2048u}) {
    for (const auto width : {4u, 32u}) {
      const auto f = band(m, width);
      for (int repeat = 0; repeat < 6; ++repeat) { ++pairs; passed += sample(f, repeat); }
    }
  }
  for (const auto family : {"single_loses_spd", "single_cast_underflow", "single_cast_overflow"}) {
    const auto f = negative(family);
    for (int repeat = 0; repeat < 2; ++repeat) { ++pairs; passed += sample(f, repeat); }
  }
  std::cout << "{\"record\":\"summary\",\"pairs\":" << pairs << ",\"expected_pairs\":" << passed << "}\n";
  return passed == pairs ? 0 : 1;
}
