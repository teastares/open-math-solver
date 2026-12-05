// 仅显式 AAT 更新观察目标链接；探针在每次更新中只写进程内固定槽。
#ifndef _WIN32
#error "当前 AAT 更新观察仅验证 Windows QPC。"
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>

namespace {

using Count = std::uint64_t;
constexpr auto count_max = std::numeric_limits<Count>::max();
constexpr std::size_t samples = 257;

#ifdef SOLVER_AAT_UPDATE_OBSERVATION_DIRECT
constexpr int compiled_variant = 1;
constexpr char variant_name[] = "direct";
#else
constexpr int compiled_variant = 0;
constexpr char variant_name[] = "legacy";
#endif

enum Phase : int { qualification, syrk, gemm, mapping, scatter, classification, phase_count };
constexpr std::array<const char*, phase_count> phase_names{
    "qualification", "syrk", "gemm", "mapping", "scatter", "classification"};

struct ErrorState {
  DWORD windows = GetLastError();
  int c = errno;
  ~ErrorState() noexcept {
    errno = c;
    SetLastError(windows);
  }
};

struct Window {
  Count calls = 0;
  Count total_ticks = 0;
  Count maximum_ticks = 0;
};

struct Bucket {
  Count updates = 0;
  Count applied = 0;
  Count endpoint_eligible = 0;
  Count strictly_increasing = 0;
  Count endpoint_false_positives = 0;
  Count endpoint_false_negatives = 0;
  Count routing_disagreements = 0;
  Count blas_ok_before_false = 0;
  Count blas_ok_after_false = 0;
  Count max_rows_top = 0;
  Count max_rows_all = 0;
  Count max_k = 0;
  Count max_entries = 0;
  Count total_entries = 0;
  Window total;
  Window update;
  Window blas;
  std::array<Window, phase_count> phases{};
};

struct Event {
  Count rows_top = 0;
  Count rows_all = 0;
  Count columns = 0;
  Count started_at = 0;
  Count phase_started_at = 0;
  Count classification_started_at = 0;
  std::array<Count, phase_count> ticks{};
  std::array<int, phase_count> phase_order{};
  std::size_t completed_phases = 0;
  unsigned int finished_mask = 0;
  int active_phase = -1;
  bool active = false;
  bool valid = true;
  bool repeated = false;
};

struct State {
  DWORD owner_thread = 0;
  bool enabled = false;
  std::atomic<bool> foreign_thread = false;
  Count worker_entries = 0;
  Count updates_started = 0;
  Count updates_completed = 0;
  Count updates_bucketed = 0;
  Count contract_errors = 0;
  Count clock_failures = 0;
  Count arithmetic_overflows = 0;
  Count clock_reads = 0;
  Event event;
  std::array<Bucket, 4> buckets{};
};

constinit State state{};

void record_overflow() noexcept {
  if (state.arithmetic_overflows != count_max) ++state.arithmetic_overflows;
}

void add(Count& target, Count value = 1) noexcept {
  if (value > count_max - target) {
    target = count_max;
    record_overflow();
  } else {
    target += value;
  }
}

bool accepts_callback() noexcept {
  if (!state.enabled) return false;
  if (GetCurrentThreadId() == state.owner_thread) return true;
  state.foreign_thread.store(true, std::memory_order_relaxed);
  return false;
}

void contract_error() noexcept {
  add(state.contract_errors);
  if (state.event.active) state.event.valid = false;
}

Count raw_tick(bool& valid) noexcept {
  LARGE_INTEGER now{};
  if (!QueryPerformanceCounter(&now) || now.QuadPart < 0) {
    valid = false;
    return 0;
  }
  return static_cast<Count>(now.QuadPart);
}

Count tick() noexcept {
  add(state.clock_reads);
  bool valid = true;
  const Count value = raw_tick(valid);
  if (!valid) add(state.clock_failures);
  return value;
}

Count interval(Count start, Count end) noexcept {
  if (end >= start) return end - start;
  add(state.clock_failures);
  return 0;
}

void record(Window& window, Count elapsed, Count calls = 1) noexcept {
  add(window.calls, calls);
  add(window.total_ticks, elapsed);
  window.maximum_ticks = std::max(window.maximum_ticks, elapsed);
}

bool flag_value(int value) noexcept {
  return value == 0 || value == 1;
}

// 执行顺序既核对真实更新窗口，也保证额外审计始终在实际散写之后。
bool valid_order(const Event& event, bool applied) noexcept {
  std::array<int, phase_count> expected{};
  std::size_t n = 0;
  if (compiled_variant == 1) expected[n++] = qualification;
  expected[n++] = syrk;
  if (event.rows_all > event.rows_top) expected[n++] = gemm;
  if (compiled_variant == 0) expected[n++] = mapping;
  if (!applied) expected[n++] = scatter;
  expected[n++] = classification;
  return n == event.completed_phases &&
      std::equal(expected.begin(), expected.begin() + n, event.phase_order.begin());
}

Count entries(const Event& event) noexcept {
  if (event.rows_top > count_max / event.rows_all) {
    record_overflow();
    return count_max;
  }
  return event.rows_top * event.rows_all;
}

void collect(Event& event, Count finished_at, bool eligible_update, bool applied, bool blas_before,
             bool blas_after, bool endpoint, bool increasing) noexcept {
  auto& bucket = state.buckets[2 * static_cast<std::size_t>(event.repeated) +
      static_cast<std::size_t>(eligible_update)];
  add(state.updates_bucketed);
  add(bucket.updates);
  if (applied) add(bucket.applied);
  if (endpoint) add(bucket.endpoint_eligible);
  if (increasing) add(bucket.strictly_increasing);
  if (endpoint && !eligible_update) add(bucket.endpoint_false_positives);
  if (!endpoint && eligible_update) add(bucket.endpoint_false_negatives);
  if ((compiled_variant == 1 && applied != eligible_update) || (compiled_variant == 0 && applied))
    add(bucket.routing_disagreements);
  if (!blas_before) add(bucket.blas_ok_before_false);
  if (!blas_after) add(bucket.blas_ok_after_false);
  bucket.max_rows_top = std::max(bucket.max_rows_top, event.rows_top);
  bucket.max_rows_all = std::max(bucket.max_rows_all, event.rows_all);
  bucket.max_k = std::max(bucket.max_k, event.columns);
  const Count area = entries(event);
  bucket.max_entries = std::max(bucket.max_entries, area);
  add(bucket.total_entries, area);
  record(bucket.total, interval(event.started_at, finished_at));
  record(bucket.update, interval(event.started_at, event.classification_started_at));
  Count combined_blas = event.ticks[syrk];
  add(combined_blas, event.ticks[gemm]);
  record(bucket.blas, combined_blas, event.rows_all > event.rows_top ? 2 : 1);
  for (std::size_t index = 0; index < event.ticks.size(); ++index) {
    if (event.finished_mask & (1u << index)) record(bucket.phases[index], event.ticks[index]);
  }
}

struct Calibration {
  std::array<Count, samples> intervals{};
  Count frequency = 0;
  Count reads = 0;
  bool complete = true;
};

Calibration calibrate() noexcept {
  Calibration result;
  LARGE_INTEGER frequency{};
  if (!QueryPerformanceFrequency(&frequency) || frequency.QuadPart <= 0) {
    result.complete = false;
  } else {
    result.frequency = static_cast<Count>(frequency.QuadPart);
  }
  for (auto& duration : result.intervals) {
    bool valid = true;
    const Count start = raw_tick(valid);
    const Count stop = raw_tick(valid);
    result.reads += 2;
    if (!valid || stop < start) {
      result.complete = false;
    } else {
      duration = stop - start;
    }
  }
  return result;
}

class AutomaticReport {
 public:
  AutomaticReport() noexcept {
    const ErrorState error;
    wchar_t path[32768];
    const DWORD size = GetEnvironmentVariableW(L"SOLVER_AAT_UPDATE_OBSERVATION_FILE", path, 32768);
    if (size == 0 || size >= 32768) return;
    file_ = CreateFileW(path, GENERIC_WRITE, FILE_SHARE_READ, nullptr, CREATE_NEW,
                        FILE_ATTRIBUTE_NORMAL, nullptr);
    if (file_ != INVALID_HANDLE_VALUE) {
      state.owner_thread = GetCurrentThreadId();
      state.enabled = true;
    }
  }

  ~AutomaticReport() noexcept {
    if (file_ == INVALID_HANDLE_VALUE) return;
    const ErrorState error;
    const Calibration calibration = calibrate();
    const bool foreign_thread = state.foreign_thread.load(std::memory_order_relaxed);
    const bool complete = calibration.complete && !foreign_thread && !state.event.active &&
        state.event.active_phase < 0 && state.contract_errors == 0 && state.clock_failures == 0 &&
        state.arithmetic_overflows == 0 && state.updates_started == state.updates_completed &&
        state.updates_completed == state.updates_bucketed;
    bool ok = write("{\"schema_version\":1,\"observation\":\"aat_update\",\"status\":\"") &&
        write(complete ? "complete" : "incomplete") && write("\",\"compiled_variant\":\"") &&
        write(variant_name) && write("\"") && key("process_id", GetCurrentProcessId()) &&
        write(",\"timing_unit\":\"raw QPC ticks\",\"clock\":{\"frequency\":") &&
        number(calibration.frequency) && key("measurement_reads", state.clock_reads) &&
        key("calibration_reads", calibration.reads) && flag("calibration_complete", calibration.complete) &&
        write(",\"calibration_intervals_ticks\":[");
    for (std::size_t i = 0; ok && i < calibration.intervals.size(); ++i)
      ok = (i == 0 || write(",")) && number(calibration.intervals[i]);
    ok = ok && write("]},\"coverage\":{") && flag("complete", complete, false) &&
        key("worker_entries", state.worker_entries) && key("updates_started", state.updates_started) &&
        key("updates_completed", state.updates_completed) && key("updates_bucketed", state.updates_bucketed) &&
        key("active_update", state.event.active) && key("active_phase", state.event.active_phase >= 0) &&
        key("contract_errors", state.contract_errors) && key("clock_failures", state.clock_failures) &&
        key("arithmetic_overflows", state.arithmetic_overflows) && flag("foreign_thread", foreign_thread) &&
        write("},\"buckets\":[");
    for (std::size_t i = 0; ok && i < state.buckets.size(); ++i)
      ok = (i == 0 || write(",")) && bucket(state.buckets[i], i % 2 == 1, i >= 2);
    if (ok) write("]}\n");
    CloseHandle(file_);
  }

 private:
  bool write(const char* text, std::size_t size) noexcept {
    while (size != 0) {
      const auto requested = static_cast<DWORD>(std::min<std::size_t>(size, 1u << 20));
      DWORD written = 0;
      if (!WriteFile(file_, text, requested, &written, nullptr) || written == 0) return false;
      text += written;
      size -= written;
    }
    return true;
  }

  bool write(const char* text) noexcept { return write(text, std::strlen(text)); }

  bool number(Count value) noexcept {
    char text[32];
    const int size = std::snprintf(text, sizeof(text), "%llu", static_cast<unsigned long long>(value));
    return size > 0 && static_cast<std::size_t>(size) < sizeof(text) && write(text, size);
  }

  bool key(const char* name, Count value, bool comma = true) noexcept {
    return write(comma ? ",\"" : "\"") && write(name) && write("\":") && number(value);
  }

  bool flag(const char* name, bool value, bool comma = true) noexcept {
    return write(comma ? ",\"" : "\"") && write(name) && write(value ? "\":true" : "\":false");
  }

  bool window(const char* name, const Window& value, bool comma = true) noexcept {
    return write(comma ? ",\"" : "\"") && write(name) && write("\":{") &&
        key("calls", value.calls, false) && key("total_ticks", value.total_ticks) &&
        key("maximum_ticks", value.maximum_ticks) && write("}");
  }

  bool bucket(const Bucket& b, bool eligible_update, bool repeated) noexcept {
    bool ok = write("{") && flag("eligible", eligible_update, false) && flag("repeated", repeated) &&
        key("updates", b.updates) && key("applied", b.applied) &&
        key("endpoint_eligible", b.endpoint_eligible) && key("strictly_increasing", b.strictly_increasing) &&
        key("endpoint_false_positives", b.endpoint_false_positives) &&
        key("endpoint_false_negatives", b.endpoint_false_negatives) &&
        key("routing_disagreements", b.routing_disagreements) &&
        key("blas_ok_before_false", b.blas_ok_before_false) &&
        key("blas_ok_after_false", b.blas_ok_after_false) &&
        key("syrk_attempts", b.phases[syrk].calls) && key("gemm_attempts", b.phases[gemm].calls) &&
        key("max_rows_top", b.max_rows_top) && key("max_rows_all", b.max_rows_all) &&
        key("max_k", b.max_k) && key("max_entries", b.max_entries) && key("total_entries", b.total_entries) &&
        write(",\"phases\":{") && window("total", b.total, false) && window("update", b.update) &&
        window("blas", b.blas);
    for (std::size_t i = 0; ok && i < b.phases.size(); ++i)
      ok = window(phase_names[i], b.phases[i]);
    return ok && write("}}");
  }

  HANDLE file_ = INVALID_HANDLE_VALUE;
};

AutomaticReport automatic_report;

}  // 匿名命名空间

extern "C" void solver_aat_update_observation_worker_enter(int variant) noexcept {
  const ErrorState error;
  if (!accepts_callback()) return;
  if (variant != compiled_variant || state.event.active) {
    contract_error();
    return;
  }
  add(state.worker_entries);
}

extern "C" void solver_aat_update_observation_begin(int variant, int repeat, long long n_top,
                                                    long long n_all, long long k) noexcept {
  const ErrorState error;
  if (!accepts_callback()) return;
  if (state.event.active) {
    contract_error();
    return;
  }
  state.event = {};
  auto& event = state.event;
  event.active = true;
  if (variant != compiled_variant || !flag_value(repeat) || n_top <= 0 || n_all < n_top || k <= 0 ||
      state.worker_entries == 0) {
    contract_error();
  } else {
    event.repeated = repeat != 0;
    event.rows_top = static_cast<Count>(n_top);
    event.rows_all = static_cast<Count>(n_all);
    event.columns = static_cast<Count>(k);
  }
  add(state.updates_started);
  event.started_at = tick();
}

extern "C" void solver_aat_update_observation_phase(int phase, int enter) noexcept {
  const ErrorState error;
  if (!accepts_callback()) return;
  auto& event = state.event;
  if (!event.active || phase < 0 || phase >= phase_count || !flag_value(enter)) {
    contract_error();
    return;
  }
  const unsigned int bit = 1u << phase;
  if (enter) {
    if (event.active_phase >= 0 || (event.finished_mask & bit) != 0) {
      contract_error();
      return;
    }
    event.active_phase = phase;
    event.phase_started_at = tick();
    if (phase == classification) event.classification_started_at = event.phase_started_at;
  } else {
    if (event.active_phase != phase || event.completed_phases >= event.phase_order.size()) {
      contract_error();
      return;
    }
    event.ticks[phase] = interval(event.phase_started_at, tick());
    event.active_phase = -1;
    event.finished_mask |= bit;
    event.phase_order[event.completed_phases++] = phase;
  }
}

extern "C" void solver_aat_update_observation_end(int eligible, int applied, int blas_ok_before,
                                                  int blas_ok_after, int endpoint_eligible,
                                                  int strictly_increasing) noexcept {
  const ErrorState error;
  if (!accepts_callback()) return;
  auto& event = state.event;
  if (!event.active) {
    contract_error();
    return;
  }
  const Count finished_at = tick();
  add(state.updates_completed);
  if (event.active_phase >= 0 || !flag_value(eligible) || !flag_value(applied) ||
      !flag_value(blas_ok_before) || !flag_value(blas_ok_after) ||
      !flag_value(endpoint_eligible) || !flag_value(strictly_increasing) ||
      (compiled_variant == 0 && applied != 0) || !valid_order(event, applied != 0)) {
    contract_error();
  }
  if (event.valid) {
    collect(event, finished_at, eligible != 0, applied != 0, blas_ok_before != 0, blas_ok_after != 0,
            endpoint_eligible != 0, strictly_increasing != 0);
  }
  state.event = {};
}

