// 仅显式观测程序链接本文件；正式程序不链接分配包装，也不读取观测环境变量。
#include "solver/detail/normal_storage_observation.hpp"

#ifndef _WIN32
#error "当前观测入口仅认证 LLVM-MinGW 与 UCRT；其它平台须另行认证原分配器。"
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <malloc.h>
#include <algorithm>
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <exception>
#include <limits>

extern "C" {
void* __real_malloc(std::size_t size);
void __real_free(void* pointer);
}

namespace solver::detail::normal_storage_observation {
namespace implementation {

struct ErrorState {
  DWORD windows = GetLastError();
  int c = errno;
  void restore() const noexcept { errno = c; SetLastError(windows); }
};
struct Record {
  void* raw = nullptr;
  std::uint64_t token = 0, requested = 0, usable = 0, malloc_ticks = 0, payload = 0;
  Site site = Site::reduced_rhs;
  bool bound = false;
};
struct Context {
  Statistics stats{};
  ConstructionScope* active = nullptr;
  PhaseScope* active_phase = nullptr;
  std::array<Record, record_capacity> records{};
  std::size_t size = 0, limit = record_capacity;
  std::uint64_t next_token = 0;
  bool in_hook = false;
#ifdef SOLVER_NORMAL_STORAGE_OBSERVATION_TEST
  std::size_t inject_failures = 0;
  TestClock test_clock = nullptr;
#endif
};
thread_local Context context;

struct Runtime {
  static void incomplete() noexcept { context.stats.coverage_complete = false; }
  static void add(std::uint64_t& target, std::uint64_t value = 1) noexcept {
    if (value > std::numeric_limits<std::uint64_t>::max() - target) {
      target = std::numeric_limits<std::uint64_t>::max();
      incomplete();
      if (context.stats.arithmetic_overflows != std::numeric_limits<std::uint64_t>::max())
        ++context.stats.arithmetic_overflows;
    } else target += value;
  }
  static void subtract(std::uint64_t& target, std::uint64_t value) noexcept {
    if (target < value) { incomplete(); target = 0; add(context.stats.arithmetic_overflows); }
    else target -= value;
  }
  static std::uint64_t raw_clock(bool& valid) noexcept {
#ifdef SOLVER_NORMAL_STORAGE_OBSERVATION_TEST
    if (context.test_clock) return context.test_clock();
#endif
    LARGE_INTEGER tick{};
    if (!QueryPerformanceCounter(&tick) || tick.QuadPart < 0) { valid = false; return 0; }
    return static_cast<std::uint64_t>(tick.QuadPart);
  }
  static std::uint64_t now() noexcept {
    add(context.stats.clock_reads);
    bool valid = true;
    const auto result = raw_clock(valid);
    if (!valid) { incomplete(); add(context.stats.clock_failures); }
    return result;
  }
  static std::uint64_t elapsed(std::uint64_t begin, std::uint64_t end) noexcept {
    if (end < begin) { incomplete(); add(context.stats.clock_failures); return 0; }
    return end - begin;
  }
  static SiteStatistics& site(Site value) noexcept {
    return context.stats.sites[static_cast<std::size_t>(value)];
  }
  static void update_peak(std::uint64_t& live, std::uint64_t& peak, std::uint64_t amount) noexcept {
    add(live, amount); peak = std::max(peak, live);
  }
  static void allocated(ConstructionScope& owner, void* raw, std::size_t request,
                        std::uint64_t ticks) noexcept {
    auto& stats = site(owner.site_);
    add(stats.scoped_malloc_successes);
    add(stats.unbound_allocations);
    if (context.size == context.limit) {
      incomplete(); add(context.stats.capacity_rejections); return;
    }
    std::uint64_t usable = 0;
    const auto block = _msize(raw);
    if (block == std::numeric_limits<std::size_t>::max()) {
      incomplete(); add(context.stats.usable_size_failures);
    } else usable = static_cast<std::uint64_t>(block);
    context.records[context.size++] = Record{raw, owner.token_, static_cast<std::uint64_t>(request),
        usable, ticks, 0, owner.site_, false};
    context.stats.live_records = context.size;
    context.stats.maximum_live_records = std::max(context.stats.maximum_live_records,
        static_cast<std::uint64_t>(context.size));
  }
  static void* malloc_call(std::size_t size) {
    add(context.stats.wrapped_malloc_calls);
    if (context.in_hook) {
      add(context.stats.recursive_hook_bypasses);
      return __real_malloc(size);
    }
    auto* owner = context.active;
    if (!owner) return __real_malloc(size);
    const ErrorState entry;
    context.in_hook = true;
    struct Restore { ~Restore() noexcept { context.in_hook = false; } } restore;
    auto& stats = site(owner->site_);
    add(stats.scoped_malloc_attempts);
#ifdef SOLVER_NORMAL_STORAGE_OBSERVATION_TEST
    if (context.inject_failures != 0) {
      --context.inject_failures;
      add(stats.injected_failures); add(stats.scoped_malloc_failures);
      entry.restore(); errno = ENOMEM;
      return nullptr;
    }
#endif
    const auto begin = now();
    entry.restore();
    void* pointer = nullptr;
    try { pointer = __real_malloc(size); }
    catch (...) {
      const ErrorState result;
      const auto duration = elapsed(begin, now());
      add(stats.scoped_malloc_calls); add(stats.scoped_malloc_failures);
      add(stats.scoped_malloc_ticks, duration);
      result.restore();
      throw;
    }
    const ErrorState result;
    const auto duration = elapsed(begin, now());
    add(stats.scoped_malloc_calls); add(stats.scoped_malloc_ticks, duration);
    if (pointer) allocated(*owner, pointer, size, duration);
    else add(stats.scoped_malloc_failures);
    result.restore();
    return pointer;
  }
  static void free_call(void* pointer) {
    add(context.stats.wrapped_free_calls);
    if (context.in_hook || context.size == 0 || pointer == nullptr) {
      if (context.in_hook) add(context.stats.recursive_hook_bypasses);
      __real_free(pointer); return;
    }
    std::size_t found = 0;
    while (found < context.size && context.records[found].raw != pointer) ++found;
    if (found == context.size) { __real_free(pointer); return; }
    const ErrorState entry;
    context.in_hook = true;
    struct Restore { ~Restore() noexcept { context.in_hook = false; } } restore;
    const auto record = context.records[found];
    const auto begin = now();
    entry.restore();
    __real_free(pointer);
    const ErrorState result;
    const auto duration = elapsed(begin, now());
    auto& stats = site(record.site);
    if (record.bound) {
      add(stats.target_frees); add(stats.target_free_ticks, duration);
      subtract(context.stats.target_live_payload_bytes, record.payload);
      subtract(context.stats.target_live_requested_bytes, record.requested);
      subtract(context.stats.target_live_usable_bytes, record.usable);
    } else add(stats.unbound_frees);
    context.records[found] = context.records[--context.size];
    context.stats.live_records = context.size;
    result.restore();
  }
};

}  // 命名空间 implementation

ConstructionScope::ConstructionScope(Site site, std::size_t count, std::size_t element_bytes,
                                     bool mapped) noexcept : site_(site) {
  using implementation::Runtime;
  const implementation::ErrorState error;
  auto& state = implementation::context;
  if (static_cast<std::size_t>(site) >= site_count) { Runtime::incomplete(); error.restore(); return; }
  if (state.next_token == std::numeric_limits<std::uint64_t>::max()) {
    Runtime::incomplete(); Runtime::add(state.stats.capacity_rejections); error.restore(); return;
  }
  valid_ = true;
  token_ = ++state.next_token;
  exceptions_ = std::uncaught_exceptions();
  previous_ = state.active;
  state.active = this;
  Runtime::add(state.stats.active_constructions); Runtime::add(state.stats.open_lifetimes);
  auto& entry = Runtime::site(site_);
  Runtime::add(entry.constructions);
  if (mapped) Runtime::add(entry.mapped_constructions);
  Runtime::add(entry.elements, count);
  entry.maximum_elements = std::max(entry.maximum_elements, static_cast<std::uint64_t>(count));
  if (element_bytes != 0 && count > std::numeric_limits<std::uint64_t>::max() / element_bytes) {
    Runtime::incomplete(); Runtime::add(state.stats.arithmetic_overflows);
    payload_ = std::numeric_limits<std::uint64_t>::max();
  } else payload_ = static_cast<std::uint64_t>(count) * element_bytes;
  Runtime::add(entry.logical_payload_bytes, payload_);
  if (payload_ == 0) Runtime::add(entry.zero_payloads);
  begin_ = Runtime::now();
  error.restore();
}

void ConstructionScope::finish(void* data) noexcept {
  using implementation::Runtime;
  const implementation::ErrorState error;
  if (!valid_ || finished_) { Runtime::incomplete(); error.restore(); return; }
  auto& state = implementation::context;
  const auto end = Runtime::now();
  auto& entry = Runtime::site(site_);
  Runtime::add(entry.constructor_ticks, Runtime::elapsed(begin_, end));
  Runtime::add(entry.completed);
  finished_ = true;
  Runtime::subtract(state.stats.active_constructions, 1);
  if (state.active == this) state.active = previous_;
  else Runtime::incomplete();
  if (payload_ != 0) {
    const auto address = reinterpret_cast<std::uintptr_t>(data);
    implementation::Record* match = nullptr;
    for (std::size_t index = 0; index < state.size; ++index) {
      auto& record = state.records[index];
      if (record.token != token_ || record.bound || data == nullptr) continue;
      const auto base = reinterpret_cast<std::uintptr_t>(record.raw);
      // 使用原始请求范围证明整个payload在块内，不能仅凭相同大小猜归属。
      if (address < base || address - base > record.requested ||
          payload_ > record.requested - (address - base)) continue;
      if (match) { match = nullptr; Runtime::incomplete(); break; }
      match = &record;
    }
    if (!match) { Runtime::incomplete(); Runtime::add(entry.binding_failures); }
    else {
      match->bound = true; match->payload = payload_;
      Runtime::subtract(entry.unbound_allocations, 1);
      Runtime::add(entry.target_allocations);
      Runtime::add(entry.target_requested_bytes, match->requested);
      Runtime::add(entry.target_usable_bytes, match->usable);
      Runtime::add(entry.target_malloc_ticks, match->malloc_ticks);
      Runtime::update_peak(state.stats.target_live_payload_bytes, state.stats.target_peak_payload_bytes, payload_);
      Runtime::update_peak(state.stats.target_live_requested_bytes, state.stats.target_peak_requested_bytes, match->requested);
      Runtime::update_peak(state.stats.target_live_usable_bytes, state.stats.target_peak_usable_bytes, match->usable);
    }
  }
  error.restore();
}

ConstructionScope::~ConstructionScope() noexcept {
  using implementation::Runtime;
  const implementation::ErrorState error;
  if (!valid_) { error.restore(); return; }
  auto& state = implementation::context;
  auto& entry = Runtime::site(site_);
  const bool unwound = std::uncaught_exceptions() > exceptions_;
  if (!finished_) {
    Runtime::add(entry.constructor_ticks, Runtime::elapsed(begin_, Runtime::now()));
    if (unwound) Runtime::add(entry.construction_unwound);
    else { Runtime::add(entry.construction_abandoned); Runtime::incomplete(); }
    Runtime::subtract(state.stats.active_constructions, 1);
    if (state.active == this) state.active = previous_;
    else Runtime::incomplete();
  }
  Runtime::add(entry.lifetimes_closed);
  if (unwound) Runtime::add(entry.lifetime_unwound);
  Runtime::subtract(state.stats.open_lifetimes, 1);
  for (std::size_t index = 0; index < state.size; ++index) {
    const auto& record = state.records[index];
    if (record.token != token_) continue;
    if (record.bound) {
      Runtime::incomplete(); Runtime::add(state.stats.missing_target_frees);
    } else Runtime::add(entry.unbound_live_at_scope_exit);
  }
  error.restore();
}

PhaseScope::PhaseScope(Phase phase, bool mapped, std::size_t rows, std::size_t columns) noexcept
    : phase_(phase) {
  using implementation::Runtime;
  const implementation::ErrorState error;
  auto& state = implementation::context;
  if (static_cast<std::size_t>(phase) >= phase_count ||
      (phase == Phase::whole_worker ? state.active_phase != nullptr :
          state.active_phase == nullptr || state.active_phase->phase_ != Phase::whole_worker)) {
    Runtime::incomplete(); Runtime::add(state.stats.phase_nesting_errors); error.restore(); return;
  }
  previous_ = state.active_phase;
  exceptions_ = std::uncaught_exceptions();
  valid_ = true;
  state.active_phase = this;
  Runtime::update_peak(state.stats.active_phases, state.stats.maximum_active_phases, 1);
  auto& entry = state.stats.phases[static_cast<std::size_t>(phase_)];
  Runtime::add(entry.calls);
  if (mapped) Runtime::add(entry.mapped_calls);
  Runtime::update_peak(entry.active, entry.maximum_active, 1);
  Runtime::add(entry.input_rows, rows); Runtime::add(entry.input_columns, columns);
  entry.maximum_input_rows = std::max(entry.maximum_input_rows, static_cast<std::uint64_t>(rows));
  entry.maximum_input_columns = std::max(entry.maximum_input_columns, static_cast<std::uint64_t>(columns));
  begin_ = Runtime::now();
  error.restore();
}

void PhaseScope::close(bool explicit_finish) noexcept {
  using implementation::Runtime;
  const implementation::ErrorState error;
  if (!valid_ || closed_) {
    Runtime::incomplete(); Runtime::add(implementation::context.stats.phase_nesting_errors);
    error.restore(); return;
  }
  auto& state = implementation::context;
  if (state.active_phase != this) {
    Runtime::incomplete(); Runtime::add(state.stats.phase_nesting_errors); error.restore(); return;
  }
  const auto duration = Runtime::elapsed(begin_, Runtime::now());
  auto& entry = state.stats.phases[static_cast<std::size_t>(phase_)];
  Runtime::add(entry.total_ticks, duration); entry.maximum_ticks = std::max(entry.maximum_ticks, duration);
  Runtime::add(entry.closed);
  if (std::uncaught_exceptions() > exceptions_) Runtime::add(entry.unwound);
  else if (explicit_finish) Runtime::add(entry.explicit_finish);
  else Runtime::add(entry.scope_exit);
  Runtime::subtract(entry.active, 1); Runtime::subtract(state.stats.active_phases, 1);
  state.active_phase = previous_;
  closed_ = true;
  error.restore();
}
void PhaseScope::finish() noexcept { close(true); }
// 已finish的对象后续析构不读取TLS，也不会把后续异常写回已闭合窗口。
PhaseScope::~PhaseScope() noexcept { if (valid_ && !closed_) close(false); }

Statistics snapshot() noexcept { return implementation::context.stats; }

ClockCalibration calibrate_clock() noexcept {
  const implementation::ErrorState error;
  ClockCalibration result;
  LARGE_INTEGER frequency{};
  bool valid = QueryPerformanceFrequency(&frequency) && frequency.QuadPart > 0;
  result.frequency = valid ? static_cast<std::uint64_t>(frequency.QuadPart) : 0;
  for (auto& sample : result.raw_intervals_ticks) {
    const auto begin = implementation::Runtime::raw_clock(valid);
    const auto end = implementation::Runtime::raw_clock(valid);
    if (end < begin) { valid = false; sample = 0; }
    else sample = end - begin;
  }
  auto samples = result.raw_intervals_ticks;
  std::sort(samples.begin(), samples.end());
  result.samples = samples.size(); result.clock_reads = 2 * samples.size();
  result.minimum_ticks = samples.front(); result.median_ticks = samples[128];
  result.p90_ticks = samples[230]; result.p99_ticks = samples[253]; result.maximum_ticks = samples.back();
  result.complete = valid;
  error.restore();
  return result;
}

#ifdef SOLVER_NORMAL_STORAGE_OBSERVATION_TEST
bool reset_for_test(std::size_t limit) noexcept {
  auto& state = implementation::context;
  if (state.stats.open_lifetimes || state.active || state.active_phase || state.stats.active_phases ||
      state.size || limit > record_capacity) {
    implementation::Runtime::incomplete(); implementation::Runtime::add(state.stats.reset_rejections); return false;
  }
  state = implementation::Context{}; state.limit = limit; return true;
}
void fail_allocations_for_test(std::size_t attempts) noexcept { implementation::context.inject_failures = attempts; }
void set_clock_for_test(TestClock clock) noexcept { implementation::context.test_clock = clock; }
#endif

}  // 命名空间 solver::detail::normal_storage_observation

extern "C" void* __wrap_malloc(std::size_t size) {
  return solver::detail::normal_storage_observation::implementation::Runtime::malloc_call(size);
}
extern "C" void __wrap_free(void* pointer) {
  solver::detail::normal_storage_observation::implementation::Runtime::free_call(pointer);
}

#ifndef SOLVER_NORMAL_STORAGE_OBSERVATION_TEST
namespace {
namespace observation = solver::detail::normal_storage_observation;
// 构造前以CREATE_NEW独占保留侧文件；失败不影响算法，外部runner须拒绝缺失/空/旧PID文件。
struct AutomaticReport {
  HANDLE file = INVALID_HANDLE_VALUE;
  DWORD creation_error = ERROR_SUCCESS;
  AutomaticReport() noexcept {
    const observation::implementation::ErrorState error;
    wchar_t path[32768]{};
    const DWORD size = GetEnvironmentVariableW(L"SOLVER_NORMAL_STORAGE_OBSERVATION_FILE", path, 32768);
    if (size != 0 && size < 32768) {
      file = CreateFileW(path, GENERIC_WRITE, FILE_SHARE_READ, nullptr, CREATE_NEW, FILE_ATTRIBUTE_NORMAL, nullptr);
      if (file == INVALID_HANDLE_VALUE) creation_error = GetLastError();
    } else if (size >= 32768) creation_error = ERROR_FILENAME_EXCED_RANGE;
    error.restore();
  }
  bool write(const char* bytes, std::size_t count) noexcept {
    while (count != 0) {
      DWORD written = 0;
      const DWORD request = static_cast<DWORD>(std::min<std::size_t>(count, 1u << 20));
      if (!WriteFile(file, bytes, request, &written, nullptr) || written == 0) return false;
      bytes += written; count -= written;
    }
    return true;
  }
  bool write(const char* bytes) noexcept { return write(bytes, std::strlen(bytes)); }
  bool key(const char* name, std::uint64_t value, bool comma = true) noexcept {
    char buffer[160];
    const int count = std::snprintf(buffer, sizeof(buffer), "%s\"%s\":%llu", comma ? "," : "", name,
        static_cast<unsigned long long>(value));
    return count > 0 && static_cast<std::size_t>(count) < sizeof(buffer) && write(buffer, count);
  }
  ~AutomaticReport() noexcept {
    if (file == INVALID_HANDLE_VALUE) return;
    const observation::implementation::ErrorState error;
    const auto stats = observation::snapshot();
    // 校准发生在LP结束之后，不计入目标对象时钟和其分配账本。
    const auto calibration = observation::calibrate_clock();
    const bool complete = stats.coverage_complete && stats.active_constructions == 0 &&
        stats.open_lifetimes == 0 && stats.live_records == 0 && stats.active_phases == 0 && calibration.complete;
    bool ok = write("{\"schema_version\":2,\"observation\":\"normal_storage\",\"status\":");
    const char* status = complete ? "\"complete\"" : "\"incomplete\"";
    ok = ok && write(status);
    ok = ok && key("process_id", GetCurrentProcessId()) && key("sidecar_creation_error", creation_error);
    const char* description = ",\"allocator\":\"UCRT malloc/free via function-symbol wrap\",\"memory_unit\":\"logical/requested/UCRT-block bytes; not RSS or bandwidth\",\"timing_unit\":\"raw QPC ticks; nested constructor/malloc/free\",\"snapshot_before_report\":true,\"calibration_after_solve\":true,\"clock\":{";
    ok = ok && write(",\"phase_timing\":\"whole_worker inclusive of checks, storage probes and temporary destruction; six subphases mutually exclusive; finish closes timing, scope_exit/unwound do not imply success; input rows/columns are entered dimensions; all timings include probes\"");
    ok = ok && write(description);
    ok = ok && key("frequency", calibration.frequency, false) && key("measurement_reads", stats.clock_reads);
#define CALIBRATION_FIELD(name) ok = ok && key(#name, calibration.name)
    CALIBRATION_FIELD(samples); CALIBRATION_FIELD(clock_reads); CALIBRATION_FIELD(minimum_ticks);
    CALIBRATION_FIELD(median_ticks); CALIBRATION_FIELD(p90_ticks); CALIBRATION_FIELD(p99_ticks); CALIBRATION_FIELD(maximum_ticks);
#undef CALIBRATION_FIELD
    ok = ok && write(",\"raw_intervals_ticks\":[");
    for (std::size_t index = 0; index < calibration.raw_intervals_ticks.size(); ++index) {
      char buffer[40];
      const int size = std::snprintf(buffer, sizeof(buffer), "%s%llu", index ? "," : "",
          static_cast<unsigned long long>(calibration.raw_intervals_ticks[index]));
      ok = ok && size > 0 && static_cast<std::size_t>(size) < sizeof(buffer) && write(buffer, size);
    }
    ok = ok && write("]");
    ok = ok && write("},\"coverage\":{") && write(complete ? "\"complete\":true" : "\"complete\":false");
#define GLOBAL_FIELD(name) ok = ok && key(#name, stats.name)
    GLOBAL_FIELD(capacity_rejections); GLOBAL_FIELD(arithmetic_overflows); GLOBAL_FIELD(clock_failures);
    GLOBAL_FIELD(active_phases); GLOBAL_FIELD(maximum_active_phases); GLOBAL_FIELD(phase_nesting_errors);
    GLOBAL_FIELD(usable_size_failures); GLOBAL_FIELD(missing_target_frees); GLOBAL_FIELD(reset_rejections);
    GLOBAL_FIELD(wrapped_malloc_calls); GLOBAL_FIELD(wrapped_free_calls); GLOBAL_FIELD(recursive_hook_bypasses);
    GLOBAL_FIELD(active_constructions); GLOBAL_FIELD(open_lifetimes); GLOBAL_FIELD(live_records); GLOBAL_FIELD(maximum_live_records);
    GLOBAL_FIELD(target_live_payload_bytes); GLOBAL_FIELD(target_peak_payload_bytes);
    GLOBAL_FIELD(target_live_requested_bytes); GLOBAL_FIELD(target_peak_requested_bytes);
    GLOBAL_FIELD(target_live_usable_bytes); GLOBAL_FIELD(target_peak_usable_bytes);
#undef GLOBAL_FIELD
    ok = ok && write("},\"sites\":[");
    for (std::size_t index = 0; index < observation::site_count; ++index) {
      const auto& value = stats.sites[index];
      ok = ok && write(index ? ",{\"site\":\"" : "{\"site\":\"");
      ok = ok && write(observation::site_names[index]);
      ok = ok && write("\"", 1);
#define SITE_FIELD(name) ok = ok && key(#name, value.name)
      SITE_FIELD(constructions); SITE_FIELD(mapped_constructions); SITE_FIELD(completed);
      SITE_FIELD(construction_unwound); SITE_FIELD(construction_abandoned); SITE_FIELD(lifetimes_closed);
      SITE_FIELD(lifetime_unwound); SITE_FIELD(zero_payloads); SITE_FIELD(elements); SITE_FIELD(maximum_elements);
      SITE_FIELD(logical_payload_bytes); SITE_FIELD(scoped_malloc_attempts); SITE_FIELD(scoped_malloc_calls);
      SITE_FIELD(scoped_malloc_successes); SITE_FIELD(scoped_malloc_failures); SITE_FIELD(injected_failures);
      SITE_FIELD(unbound_allocations); SITE_FIELD(unbound_frees); SITE_FIELD(unbound_live_at_scope_exit);
      SITE_FIELD(target_allocations); SITE_FIELD(target_frees); SITE_FIELD(target_requested_bytes); SITE_FIELD(target_usable_bytes);
      SITE_FIELD(constructor_ticks); SITE_FIELD(scoped_malloc_ticks); SITE_FIELD(target_malloc_ticks); SITE_FIELD(target_free_ticks);
      SITE_FIELD(binding_failures);
#undef SITE_FIELD
      ok = ok && write("}", 1);
    }
    ok = ok && write("],\"phases\":[");
    for (std::size_t index = 0; index < observation::phase_count; ++index) {
      const auto& value = stats.phases[index];
      ok = ok && write(index ? ",{\"phase\":\"" : "{\"phase\":\"");
      ok = ok && write(observation::phase_names[index]) && write("\"", 1);
#define PHASE_FIELD(name) ok = ok && key(#name, value.name)
      PHASE_FIELD(calls); PHASE_FIELD(mapped_calls); PHASE_FIELD(closed);
      PHASE_FIELD(explicit_finish); PHASE_FIELD(scope_exit); PHASE_FIELD(unwound);
      PHASE_FIELD(active); PHASE_FIELD(maximum_active); PHASE_FIELD(total_ticks); PHASE_FIELD(maximum_ticks);
      PHASE_FIELD(input_rows); PHASE_FIELD(input_columns); PHASE_FIELD(maximum_input_rows); PHASE_FIELD(maximum_input_columns);
#undef PHASE_FIELD
      ok = ok && write("}", 1);
    }
    if (ok) write("]}\n", 3);
    // 任何写入失败保留不完整原件；不能写出假的complete尾部或覆盖已有文件。
    CloseHandle(file);
    error.restore();
  }
} automatic_report;
}  // 匿名命名空间
#endif
