#pragma once

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string_view>

// 只读旁路测量。原双精度因子、解、预算和公开结果由调用方负责。
class Fp32Shadow {
  using Clock = std::chrono::steady_clock;
  cholmod_common common_{};
  cholmod_factor* factor_ = nullptr;
  cholmod_dense* solution_ = nullptr;
  cholmod_dense* work_ = nullptr;
  cholmod_dense* extra_ = nullptr;
  cholmod_sparse matrix_{};
  std::vector<float> coefficients_, rhs_;
  std::vector<long double> defect_;
  std::vector<double> iterate_, correction_;
  bool active_ = false, base_ok_ = false, single_ok_ = false;
  const char* reason_ = "none";
  std::uint64_t epochs_ = 0, accepted_ = 0, rejected_ = 0, factorizations_ = 0, solves_ = 0, refinements_ = 0;
  std::uint64_t conversion_failures_ = 0, factor_failures_ = 0, residual_failures_ = 0, base_failures_ = 0;
  std::int64_t setup_ns_ = 0, base_ns_ = 0, single_ns_ = 0, base_accepted_ns_ = 0;
  std::int64_t epoch_base_ns_ = 0, epoch_single_ns_ = 0;
  std::int64_t double_factor_ns_ = 0, double_solve_ns_ = 0, candidate_factor_ns_ = 0, candidate_solve_ns_ = 0;
  std::uint64_t rhs_count_ = 0;

  static bool convert(double x, float& out) {
    if (!std::isfinite(x) || std::abs(x) > std::numeric_limits<float>::max()) return false;
    out = static_cast<float>(x);
    return std::isfinite(out) && (x == 0 || out != 0);
  }

  void close_epoch() noexcept {
    if (!active_) return;
    active_ = false;
    ++epochs_;
    base_ns_ += epoch_base_ns_;
    single_ns_ += epoch_single_ns_;
    if (base_ok_ && single_ok_ && rhs_count_ != 0) {
      ++accepted_;
      base_accepted_ns_ += epoch_base_ns_;
    } else {
      ++rejected_;
      if (!base_ok_) ++base_failures_;
      else if (std::string_view(reason_) == "conversion") ++conversion_failures_;
      else if (std::string_view(reason_) == "factor") ++factor_failures_;
      else ++residual_failures_;
    }
  }

  bool finite_factor() const {
    if (!factor_->is_super || !factor_->is_ll || factor_->itype != CHOLMOD_LONG ||
        factor_->dtype != CHOLMOD_SINGLE || factor_->xtype != CHOLMOD_REAL || !factor_->x) return false;
    const auto* super = static_cast<const Index*>(factor_->super);
    const auto* rows = static_cast<const Index*>(factor_->pi);
    const auto* offsets = static_cast<const Index*>(factor_->px);
    const auto* values = static_cast<const float*>(factor_->x);
    for (std::size_t node = 0; node < factor_->nsuper; ++node) {
      const auto cols = super[node + 1] - super[node];
      const auto count = rows[node + 1] - rows[node];
      const auto offset = offsets[node];
      if (cols <= 0 || count < cols || offset < 0 || static_cast<std::size_t>(offset) > factor_->xsize ||
          static_cast<std::size_t>(cols) > (factor_->xsize - static_cast<std::size_t>(offset)) / count) return false;
      for (Index col = 0; col < cols; ++col) {
        const auto begin = offset + col * count;
        if (!(values[begin + col] > 0)) return false;
        for (Index row = col; row < count; ++row) if (!std::isfinite(values[begin + row])) return false;
      }
    }
    return true;
  }

  bool backsolve(std::span<const double> rhs, std::vector<double>& output) {
    for (std::size_t i = 0; i < rhs.size(); ++i) if (!convert(rhs[i], rhs_[i])) return false;
    cholmod_dense input{};
    input.nrow = input.d = input.nzmax = rhs.size();
    input.ncol = 1;
    input.x = rhs_.data();
    input.xtype = CHOLMOD_REAL;
    input.dtype = CHOLMOD_SINGLE;
    ++solves_;
    if (!cholmod_l_solve2(CHOLMOD_A, factor_, &input, nullptr, &solution_, nullptr, &work_, &extra_, &common_) ||
        common_.status != CHOLMOD_OK || !solution_ || solution_->dtype != CHOLMOD_SINGLE ||
        solution_->xtype != CHOLMOD_REAL || solution_->nrow != rhs.size() || !solution_->x) return false;
    const auto* values = static_cast<const float*>(solution_->x);
    for (std::size_t i = 0; i < rhs.size(); ++i) {
      if (!std::isfinite(values[i])) return false;
      output[i] = values[i];
    }
    return true;
  }

  bool acceptable(std::span<const double> rhs, long double tolerance) {
    for (std::size_t i = 0; i < rhs.size(); ++i) defect_[i] = rhs[i];
    const auto* values = static_cast<const double*>(matrix_.x);
    const auto* starts = static_cast<const Index*>(matrix_.p);
    const auto* rows = static_cast<const Index*>(matrix_.i);
    for (std::size_t col = 0; col < matrix_.ncol; ++col) {
      long double inner = 0;
      for (Index k = starts[col]; k < starts[col + 1]; ++k)
        inner += static_cast<long double>(values[k]) * iterate_[static_cast<std::size_t>(rows[k])];
      for (Index k = starts[col]; k < starts[col + 1]; ++k)
        defect_[static_cast<std::size_t>(rows[k])] -= static_cast<long double>(values[k]) * inner;
    }
    return std::all_of(defect_.begin(), defect_.end(), [&](long double value) {
      return std::isfinite(value) && std::abs(value) <= tolerance;
    });
  }

 public:
  static std::int64_t elapsed(Clock::time_point start) {
    return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - start).count();
  }

  explicit Fp32Shadow(cholmod_factor* symbolic, std::size_t rows, std::size_t nnz) {
    const auto start = Clock::now();
    if (!cholmod_l_start(&common_)) throw std::runtime_error("FP32旁路初始化失败");
    common_.print = 0;
    common_.useGPU = 0;
    common_.nthreads_max = 1;
    common_.sbound = 0;
    common_.quick_return_if_not_posdef = 1;
    try {
      coefficients_.resize(nnz);
      rhs_.resize(rows);
      defect_.resize(rows);
      iterate_.resize(rows);
      correction_.resize(rows);
      factor_ = cholmod_l_copy_factor(symbolic, &common_);
      if (!factor_ || common_.status != CHOLMOD_OK) throw std::runtime_error("FP32旁路复制符号因子失败");
    } catch (...) {
      cholmod_l_free_factor(&factor_, &common_);
      cholmod_l_finish(&common_);
      throw;
    }
    setup_ns_ = elapsed(start);
  }

  ~Fp32Shadow() {
    close_epoch();
    const auto start = Clock::now();
    cholmod_l_free_dense(&solution_, &common_);
    cholmod_l_free_dense(&work_, &common_);
    cholmod_l_free_dense(&extra_, &common_);
    cholmod_l_free_factor(&factor_, &common_);
    cholmod_l_finish(&common_);
    const auto destruction = elapsed(start);
    std::fprintf(stderr, "R131_FP32 {\"epochs\":%llu,\"accepted\":%llu,\"rejected\":%llu,"
        "\"factorizations\":%llu,\"solves\":%llu,\"refinements\":%llu,\"conversion_failures\":%llu,"
        "\"factor_failures\":%llu,\"residual_failures\":%llu,\"base_failures\":%llu,"
        "\"setup_ns\":%lld,\"destruction_ns\":%lld,\"base_ns\":%lld,\"candidate_ns\":%lld,\"base_accepted_ns\":%lld,"
        "\"double_factor_ns\":%lld,\"double_solve_ns\":%lld,\"candidate_factor_ns\":%lld,\"candidate_solve_ns\":%lld}\n",
        static_cast<unsigned long long>(epochs_), static_cast<unsigned long long>(accepted_),
        static_cast<unsigned long long>(rejected_), static_cast<unsigned long long>(factorizations_),
        static_cast<unsigned long long>(solves_), static_cast<unsigned long long>(refinements_),
        static_cast<unsigned long long>(conversion_failures_), static_cast<unsigned long long>(factor_failures_),
        static_cast<unsigned long long>(residual_failures_), static_cast<unsigned long long>(base_failures_),
        static_cast<long long>(setup_ns_), static_cast<long long>(destruction), static_cast<long long>(base_ns_),
        static_cast<long long>(single_ns_), static_cast<long long>(base_accepted_ns_), static_cast<long long>(double_factor_ns_),
        static_cast<long long>(double_solve_ns_), static_cast<long long>(candidate_factor_ns_), static_cast<long long>(candidate_solve_ns_));
  }

  void factor(const cholmod_sparse& original, bool baseline_ok, std::int64_t baseline_ns) {
    close_epoch();
    active_ = true;
    base_ok_ = baseline_ok;
    single_ok_ = false;
    reason_ = "none";
    rhs_count_ = 0;
    epoch_base_ns_ = baseline_ns;
    epoch_single_ns_ = 0;
    double_factor_ns_ += baseline_ns;
    matrix_ = original;
    const auto start = Clock::now();
    const auto attempt = [&] {
      const auto* values = static_cast<const double*>(original.x);
      for (std::size_t i = 0; i < coefficients_.size(); ++i) if (!convert(values[i], coefficients_[i])) {
        reason_ = "conversion";
        return false;
      }
      auto narrow = original;
      narrow.x = coefficients_.data();
      narrow.dtype = CHOLMOD_SINGLE;
      ++factorizations_;
      if (!cholmod_l_factorize(&narrow, factor_, &common_) || common_.status != CHOLMOD_OK ||
          factor_->minor != factor_->n || !finite_factor()) {
        reason_ = "factor";
        return false;
      }
      return true;
    };
    single_ok_ = attempt();
    epoch_single_ns_ = elapsed(start);
    candidate_factor_ns_ += epoch_single_ns_;
  }

  void solve(std::span<const double> rhs, std::int64_t baseline_ns) {
    ++rhs_count_;
    epoch_base_ns_ += baseline_ns;
    double_solve_ns_ += baseline_ns;
    if (!single_ok_) return;
    const auto start = Clock::now();
    const auto attempt = [&] {
      if (!backsolve(rhs, iterate_)) return false;
      long double norm = 0;
      for (double value : rhs) norm = std::max(norm, std::abs(static_cast<long double>(value)));
      const long double tolerance = 1e-12L + 1e-10L * norm;
      for (int refine = 0; ; ++refine) {
        if (acceptable(rhs, tolerance)) return true;
        if (refine == 2) return false;
        for (std::size_t i = 0; i < rhs.size(); ++i) correction_[i] = static_cast<double>(defect_[i]);
        ++refinements_;
        if (!backsolve(correction_, correction_)) return false;
        for (std::size_t i = 0; i < rhs.size(); ++i) iterate_[i] += correction_[i];
      }
    };
    single_ok_ = attempt();
    if (!single_ok_) reason_ = "residual";
    const auto duration = elapsed(start);
    epoch_single_ns_ += duration;
    candidate_solve_ns_ += duration;
  }
};
