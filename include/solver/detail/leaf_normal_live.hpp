#pragma once

#include <cstdint>
#include <cstdio>

namespace solver::detail::leaf_normal_live {

struct PairCounts {
  std::int64_t started = 0, accepted = 0, rejected = 0, retried = 0, restored = 0;
};

struct Log {
  std::int64_t setups = 0, eligible = 0, original_dimension = 0, reduced_dimension = 0;
  std::int64_t core_dimension = 0, core_primal_columns = 0, core_dual_rows = 0;
  std::int64_t primal_removed = 0, dual_removed = 0, initial_primal_short = 0, additional_dual_removed = 0;
  std::int64_t factor_nonzeros = 0, factors = 0, factors_succeeded = 0;
  std::int64_t solves = 0, solves_succeeded = 0, full_attempted = 0, full_succeeded = 0;
  PairCounts initialization, iterations;
};

inline thread_local Log* active = nullptr;
inline bool enabled() noexcept { return active != nullptr; }

inline void print_pair(const PairCounts& count) noexcept {
  std::fprintf(stderr,
      "{\"started\":%lld,\"accepted\":%lld,\"rejected\":%lld,\"retried\":%lld,\"restored\":%lld}",
      static_cast<long long>(count.started), static_cast<long long>(count.accepted),
      static_cast<long long>(count.rejected), static_cast<long long>(count.retried),
      static_cast<long long>(count.restored));
}

class Scope {
 public:
  explicit Scope(bool is_enabled, bool diagnostics) noexcept
      : prior_(active), diagnostics_(diagnostics) {
    active = is_enabled ? &log_ : nullptr;
  }

  ~Scope() noexcept {
    if (diagnostics_ && log_.setups) {
      std::fputs("LEAF_NORMAL {\"schema\":1", stderr);
      const auto field = [](const char* name, std::int64_t value) {
        std::fprintf(stderr, ",\"%s\":%lld", name, static_cast<long long>(value));
      };
      field("setups", log_.setups);
      field("eligible", log_.eligible);
      field("original_dimension", log_.original_dimension);
      field("reduced_dimension", log_.reduced_dimension);
      field("core_dimension", log_.core_dimension);
      field("core_primal_columns", log_.core_primal_columns);
      field("core_dual_rows", log_.core_dual_rows);
      field("primal_removed", log_.primal_removed);
      field("dual_removed", log_.dual_removed);
      field("initial_primal_short", log_.initial_primal_short);
      field("additional_dual_removed", log_.additional_dual_removed);
      field("factor_nonzeros", log_.factor_nonzeros);
      field("factors", log_.factors);
      field("factors_succeeded", log_.factors_succeeded);
      field("solves", log_.solves);
      field("solves_succeeded", log_.solves_succeeded);
      field("full_attempted", log_.full_attempted);
      field("full_succeeded", log_.full_succeeded);
      std::fputs(",\"initialization\":", stderr);
      print_pair(log_.initialization);
      std::fputs(",\"iterations\":", stderr);
      print_pair(log_.iterations);
      std::fputs("}\n", stderr);
    }
    active = prior_;
  }

  Scope(const Scope&) = delete;
  Scope& operator=(const Scope&) = delete;

 private:
  Log log_;
  Log* prior_;
  bool diagnostics_;
};

enum class PairKind { initialization, iteration };

// 物理点在完整工作组通过后才提交，失败时先恢复临时右端再按原 KKT 重算整组。
template <class Failure, class State, class Work, class Restore>
void run_pair(State& scratch, PairKind kind, Work&& group, Restore&& restore) {
  auto* counts = active ? (kind == PairKind::initialization ? &active->initialization :
      &active->iterations) : nullptr;
  State saved = scratch;
  if (counts) ++counts->started;
  try {
    group();
    if (counts) ++counts->accepted;
  } catch (const Failure&) {
    scratch.swap(saved);
    if (counts) ++counts->rejected;
    if (!restore()) throw;
    saved = scratch;
    if (counts) ++counts->retried;
    try {
      group();
      if (counts) ++counts->restored;
    } catch (...) {
      scratch.swap(saved);
      throw;
    }
  } catch (...) {
    scratch.swap(saved);
    throw;
  }
}

}  // 命名空间 solver::detail::leaf_normal_live
