#pragma once

#include "solver/detail/cold_simplex.hpp"
#include "solver/lp_optimality.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <new>
#include <optional>
#include <span>
#include <vector>

namespace solver::detail::ipm_basis_projection {

namespace warm = warm_cleanup;
using Clock = warm::Clock;
using Index = warm::Index;

struct Signature {
  std::vector<Index> variables, rows;
  bool operator==(const Signature&) const = default;
};

struct BasisCandidate {
  Index* status = nullptr;
  std::size_t order = 0;
  long double score = 0;
};

class State {
 public:
  explicit State(const Model& model, bool report) : report_(report) {
    for (std::size_t row = 0; row < model.row_lower.size(); ++row) {
      const double lower = model.row_lower[row], upper = model.row_upper[row];
      const bool has_lower = std::isfinite(lower), has_upper = std::isfinite(upper);
      rows_ += has_lower || has_upper;
      ranges_ += has_lower && has_upper && lower != upper;
    }
  }

  ~State() {
    if (!report_) return;
    const auto i = [](Index value) { return static_cast<long long>(value); };
    std::fprintf(stderr,
        "V208_BASIS {\"schema\":1,\"observations\":%lld,\"stable\":%lld,\"attempts\":%lld,"
        "\"local_passes\":%lld,\"adopted\":%lld,\"time_limits\":%lld,\"singular\":%lld,"
        "\"attempt_seconds\":%.17g,\"adopted_iteration\":%lld}\n",
        i(observations), i(stable), i(attempts), i(local_passes), i(adopted), i(time_limits),
        i(singular), attempt_seconds, i(adopted_iteration));
  }

  State(const State&) = delete;
  State& operator=(const State&) = delete;

  LpBasisSignals signals;
  bool tried_original = false;
  Clock::duration completed_iteration{};
  Index observations = 0, stable = 0, attempts = 0, local_passes = 0;
  Index adopted = 0, time_limits = 0, singular = 0, adopted_iteration = 0;
  double attempt_seconds = 0;

  template<class Budget>
  bool observe(const Model& model, std::span<const double> x, std::span<const double> y,
      const LpOptimalityOptions& options, const Budget& budget) {
    ++observations;
    if (!signals.complete || rows_ == 0) {
      previous_.reset();
      return false;
    }
    proposed_.variables.resize(model.costs.size() + ranges_);
    proposed_.rows.resize(rows_);
    choices_.clear();
    std::size_t basic = 0, ordinal = 0;
    const auto choose = [&](Index& status, bool logical, long double value,
        double lower, double upper, long double reduced, long double scale) {
      const bool has_lower = std::isfinite(lower), has_upper = std::isfinite(upper);
      const auto nonbasic = [&](bool lower_side) -> Index {
        return logical ? IPX_nonbasic : lower_side ? IPX_nonbasic_lb : IPX_nonbasic_ub;
      };
      if (has_lower && has_upper && lower == upper) {
        status = nonbasic(true);
        return;
      }
      const auto distance = [value](double bound) {
        const long double magnitude = std::max({1.0L, std::abs(value),
            std::abs(static_cast<long double>(bound))});
        return std::abs(value / magnitude - static_cast<long double>(bound) / magnitude);
      };
      const long double tolerance = options.dual_absolute + options.dual_relative * scale;
      const bool lower_ok = has_lower && reduced >= -tolerance;
      const bool upper_ok = has_upper && reduced <= tolerance;
      if (!lower_ok && !upper_ok) {
        status = IPX_basic;
        ++basic;
        return;
      }
      const bool lower_side = lower_ok && (!upper_ok || distance(lower) <= distance(upper));
      status = nonbasic(lower_side);
      const long double primal = distance(lower_side ? lower : upper);
      const long double dual = std::abs(reduced) / std::max(1.0L, scale);
      // 分数只安排试算基。定基后仍由原模型验收解。
      const long double score = primal > 0 ? primal / (primal + dual) : 0.0L;
      choices_.push_back({&status, ordinal++, score});
    };

    for (std::size_t col = 0; col < x.size(); ++col) {
      if ((col & 4095) == 0) budget();
      const long double scale = std::max(std::abs(static_cast<long double>(model.costs[col])),
          std::abs(signals.transpose_products[col]));
      choose(proposed_.variables[col], false, x[col], model.column_lower[col],
          model.column_upper[col], signals.reduced_costs[col], scale);
    }
    const double inf = std::numeric_limits<double>::infinity();
    std::size_t row_slot = 0, variable_slot = x.size();
    for (std::size_t row = 0; row < y.size(); ++row) {
      if ((row & 4095) == 0) budget();
      const double lower = model.row_lower[row], upper = model.row_upper[row];
      const bool has_lower = std::isfinite(lower), has_upper = std::isfinite(upper);
      if (!has_lower && !has_upper) continue;
      auto& status = proposed_.rows[row_slot++];
      if (has_lower && has_upper) {
        status = IPX_nonbasic;
        if (lower != upper)
          choose(proposed_.variables[variable_slot++], false, signals.row_activity[row],
              lower, upper, y[row], std::abs(static_cast<long double>(y[row])));
      } else {
        const long double side = has_upper ? upper : lower;
        choose(status, true, side - signals.row_activity[row], has_upper ? 0 : -inf,
            has_upper ? inf : 0, -static_cast<long double>(y[row]),
            std::abs(static_cast<long double>(y[row])));
      }
    }
    if (basic > rows_ || rows_ - basic > choices_.size()) {
      previous_.reset();
      return false;
    }

    const auto need = rows_ - basic;
    if (need && need < choices_.size()) {
      std::size_t comparisons = 0;
      std::nth_element(choices_.begin(), choices_.begin() + static_cast<std::ptrdiff_t>(need),
          choices_.end(), [&](const auto& a, const auto& b) {
            if ((comparisons++ & 4095) == 0) budget();
            return a.score == b.score ? a.order < b.order : a.score > b.score;
          });
    }
    for (std::size_t i = 0; i < need; ++i) {
      if ((i & 4095) == 0) budget();
      *choices_[i].status = IPX_basic;
    }
    budget();
    const bool repeats = previous_ && *previous_ == proposed_;
    if (!repeats) {
      previous_ = proposed_;
      return false;
    }
    ++stable;
    if (last_attempt_ && *last_attempt_ == proposed_) return false;
    last_attempt_ = proposed_;
    return true;
  }

  template<class Budget>
  std::optional<warm::Result> project(const Model& model, Clock::time_point absolute,
      const SolveOptions& options, const Budget& budget) {
    const auto now = Clock::now();
    if (completed_iteration <= Clock::duration::zero() || now >= absolute) return std::nullopt;
    const auto deadline = now + std::min(completed_iteration, absolute - now);
    ++attempts;
    try {
      if (!prepared_) {
        prepared_ = cold_simplex::prepare_structure(model, deadline);
        seed_.assign(prepared_->costs.size(), 0.0);
      }
      auto result = warm::reconstruct({model, *prepared_, proposed_.variables, proposed_.rows, seed_},
          deadline, options.tolerances, options.pdlp.optimality, budget);
      attempt_seconds += std::chrono::duration<double>(Clock::now() - now).count();
      time_limits += result.status == warm::Status::time_limit;
      singular += result.status == warm::Status::singular_basis;
      local_passes += result.status == warm::Status::accepted;
      return result;
    } catch (const ipx_crossover::Failure& e) {
      attempt_seconds += std::chrono::duration<double>(Clock::now() - now).count();
      time_limits += e.status == ipx_crossover::Status::time_limit;
      return std::nullopt;
    } catch (const std::bad_alloc&) {
      attempt_seconds += std::chrono::duration<double>(Clock::now() - now).count();
      return std::nullopt;
    }
  }

 private:
  std::size_t rows_ = 0, ranges_ = 0;
  bool report_;
  Signature proposed_;
  std::optional<Signature> previous_, last_attempt_;
  std::vector<BasisCandidate> choices_;
  std::optional<ipx_crossover::Prepared> prepared_;
  std::vector<double> seed_;
};

}  // 命名空间 solver::detail::ipm_basis_projection
