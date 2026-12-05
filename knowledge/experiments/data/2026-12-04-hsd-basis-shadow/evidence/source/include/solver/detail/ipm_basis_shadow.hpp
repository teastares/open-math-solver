#pragma once

#include <charconv>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <optional>
#include <string>
#include <string_view>

namespace solver::detail::ipm_basis_shadow {

using Clock = std::chrono::steady_clock;
using Count = std::int64_t;

inline Count nanoseconds(Clock::duration duration) {
  return std::chrono::duration_cast<std::chrono::nanoseconds>(duration).count();
}

inline Count env_integer(const char* name) {
  const char* value = std::getenv(name);
  if (!value) return 0;
  const std::string_view input(value);
  Count result = 0;
  const auto [last, error] = std::from_chars(input.begin(), input.end(), result);
  return error == std::errc{} && last == input.end() && result > 0 ? result : 0;
}

struct Checkpoint {
  Count iteration = 0, paid_prefix_ns = 0, short_ns = 0;
  std::string signature;
};

struct Replay {
  Count iteration = 0, paid_ns = 0, prepare_ns = 0;
  std::size_t basis_size = 0;
  std::optional<std::size_t> structural_rank;
  std::string signature;
  const char* status = "not_started";
  const char* oracle = "not_consulted";
  double factor_s = 0, solve_n_s = 0, solve_t_s = 0, verification_s = 0;
};

class Observer {
 public:
  enum class Mode { disabled, capture, replay };

  Observer() {
    const char* value = std::getenv("SOLVER_R209_MODE");
    const std::string_view requested = value ? value : "";
    if (requested == "capture") {
      mode_ = Mode::capture;
    } else if (requested == "replay") {
      target_ = env_integer("SOLVER_R209_ITERATION");
      local_ns_ = env_integer("SOLVER_R209_LIMIT_NS");
      if (target_ && local_ns_) mode_ = Mode::replay;
    }
  }

  ~Observer() {
    if (mode_ == Mode::disabled) return;
    std::fprintf(stderr, "V209_SHADOW {\"schema\":1,\"mode\":\"%s\",\"terminal_iteration\":%lld,"
        "\"work_ns\":%lld,\"records\":[", mode_ == Mode::capture ? "capture" : "replay",
        label(iteration_), label(work_ns_));
    if (complete_) write_record("complete", *complete_);
    if (stable_) {
      if (complete_) std::fputc(',', stderr);
      write_record("stable", *stable_);
    }
    std::fputs("],\"replay\":", stderr);
    if (replay) write_replay(*replay);
    else std::fputs("null", stderr);
    std::fputs("}\n", stderr);
  }

  Observer(const Observer&) = delete;
  Observer& operator=(const Observer&) = delete;

  bool enabled() const noexcept { return mode_ != Mode::disabled; }
  bool requests_signals() const noexcept {
    return mode_ == Mode::capture ? !stable_ : mode_ == Mode::replay && !replay && iteration_ <= target_;
  }
  bool replaying() const noexcept { return mode_ == Mode::replay; }
  Count local_ns() const noexcept { return local_ns_; }

  void epoch(Count iteration, Clock::duration paid) {
    iteration_ = iteration;
    short_ns_ = nanoseconds(paid);
    work_ns_ += short_ns_;
  }

  template<class Encode>
  bool checkpoint(bool complete, bool stable, std::size_t basis_size, Encode&& encode) {
    if (!complete) return false;
    if (mode_ == Mode::capture) {
      if (!complete_) complete_.emplace(Checkpoint{iteration_, work_ns_, short_ns_, encode()});
      if (stable && !stable_) stable_.emplace(Checkpoint{iteration_, work_ns_, short_ns_, encode()});
      return false;
    }
    if (mode_ == Mode::replay && !replay && iteration_ == target_) {
      replay.emplace();
      replay->iteration = iteration_;
      replay->basis_size = basis_size;
      replay->signature = encode();
      return true;
    }
    return false;
  }

  std::optional<Replay> replay;

 private:
  static long long label(Count n) noexcept { return static_cast<long long>(n); }

  void write_record(const char* kind, const Checkpoint& record) const {
    std::fprintf(stderr, "{\"kind\":\"%s\",\"iteration\":%lld,\"signature\":\"%s\","
        "\"short_ns\":%lld,\"remaining_ns\":%lld}", kind, label(record.iteration),
        record.signature.c_str(), label(record.short_ns), label(work_ns_ - record.paid_prefix_ns));
  }

  static void write_replay(const Replay& r) {
    std::fprintf(stderr, "{\"iteration\":%lld,\"signature\":\"%s\",\"status\":\"%s\",\"oracle\":\"%s\","
        "\"paid_ns\":%lld,\"prepare_ns\":%lld,\"basis_size\":%zu,\"structural_rank\":",
        label(r.iteration), r.signature.c_str(), r.status, r.oracle, label(r.paid_ns),
        label(r.prepare_ns), r.basis_size);
    if (r.structural_rank) std::fprintf(stderr, "%zu", *r.structural_rank);
    else std::fputs("null", stderr);
    std::fprintf(stderr, ",\"factor_s\":%.17g,\"solve_n_s\":%.17g,\"solve_t_s\":%.17g,"
        "\"verification_s\":%.17g}", r.factor_s, r.solve_n_s, r.solve_t_s, r.verification_s);
  }

  Mode mode_ = Mode::disabled;
  Count target_ = 0, local_ns_ = 0, iteration_ = 0, work_ns_ = 0, short_ns_ = 0;
  std::optional<Checkpoint> complete_, stable_;
};

}  // 命名空间 solver::detail::ipm_basis_shadow
