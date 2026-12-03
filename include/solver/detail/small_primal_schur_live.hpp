#pragma once

#include <cstdint>
#include <cstdio>

namespace solver::detail::small_primal_schur_live {

struct PairCounts {
  std::int64_t started = 0, accepted = 0, rejected = 0, retried = 0, restored = 0;
};

struct Log {
  std::int64_t setups = 0, eligible = 0, original_dimension = 0, reduced_dimension = 0;
  std::int64_t retained_rows = 0, short_columns = 0, long_columns = 0, assembly_pairs = 0;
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
      std::fprintf(stderr,
          "SMALL_PRIMAL_SCHUR {\"schema\":1,\"setups\":%lld,\"eligible\":%lld,\"original_dimension\":%lld,"
          "\"reduced_dimension\":%lld,\"retained_rows\":%lld,\"short_columns\":%lld,\"long_columns\":%lld,"
          "\"assembly_pairs\":%lld,\"factor_nonzeros\":%lld,\"factors\":%lld,\"factors_succeeded\":%lld,"
          "\"solves\":%lld,\"solves_succeeded\":%lld,\"full_attempted\":%lld,\"full_succeeded\":%lld,"
          "\"initialization\":",
          static_cast<long long>(log_.setups), static_cast<long long>(log_.eligible),
          static_cast<long long>(log_.original_dimension), static_cast<long long>(log_.reduced_dimension),
          static_cast<long long>(log_.retained_rows), static_cast<long long>(log_.short_columns),
          static_cast<long long>(log_.long_columns), static_cast<long long>(log_.assembly_pairs),
          static_cast<long long>(log_.factor_nonzeros), static_cast<long long>(log_.factors),
          static_cast<long long>(log_.factors_succeeded), static_cast<long long>(log_.solves),
          static_cast<long long>(log_.solves_succeeded), static_cast<long long>(log_.full_attempted),
          static_cast<long long>(log_.full_succeeded));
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

// 工作组只在全部校验通过后提交物理点。失败时先恢复暂存的右端，再换因子重算整组。
template <class Failure, class State, class Work, class Restore>
void run_pair(State& scratch, PairKind kind, Work&& group, Restore&& restore) {
  auto* counters = active ? (kind == PairKind::initialization ? &active->initialization :
      &active->iterations) : nullptr;
  State saved = scratch;
  if (counters) ++counters->started;
  try {
    group();
    if (counters) ++counters->accepted;
  } catch (const Failure&) {
    scratch.swap(saved);
    if (counters) ++counters->rejected;
    if (!restore()) throw;
    saved = scratch;
    if (counters) ++counters->retried;
    try {
      group();
      if (counters) ++counters->restored;
    } catch (...) {
      scratch.swap(saved);
      throw;
    }
  } catch (...) {
    scratch.swap(saved);
    throw;
  }
}

}  // 命名空间 solver::detail::small_primal_schur_live
