// 仅显式观测目标链接；BLAS回调不显式分配、不输出，也不改求解状态。
#include "solver/detail/normal_factor_observation.hpp"
#ifndef _WIN32
#error "当前观测时钟及独占侧文件仅认证Windows QPC。"
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <algorithm>
#include <bit>
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <exception>
#include <limits>

namespace solver::detail::normal_factor_observation {
namespace implementation {
struct ErrorState {
  DWORD windows = GetLastError();
  int c = errno;
  void restore() const noexcept { errno = c; SetLastError(windows); }
};
struct Context {
  Statistics stats{};
  std::array<FactorRecord, record_capacity> records{};
  std::size_t size = 0, limit = record_capacity;
  FactorScope* factor = nullptr;
  PhaseScope* phase = nullptr;
  FactorScope* blas_owner = nullptr;
  int blas_kernel = -1;
  std::uint64_t blas_begin = 0;
#ifdef SOLVER_NORMAL_FACTOR_OBSERVATION_TEST
  TestClock test_clock = nullptr;
#endif
};
thread_local Context context;
struct Runtime {
  static void incomplete() noexcept { context.stats.coverage_complete = false; }
  static void add(std::uint64_t& dst, std::uint64_t value = 1) noexcept {
    if (value > std::numeric_limits<std::uint64_t>::max() - dst) {
      dst = std::numeric_limits<std::uint64_t>::max(); incomplete();
      if (context.stats.arithmetic_overflows != std::numeric_limits<std::uint64_t>::max())
        ++context.stats.arithmetic_overflows;
    } else dst += value;
  }
  static void down(std::uint64_t& dst) noexcept {
    if (dst) --dst; else { incomplete(); add(context.stats.contract_errors); }
  }
  static void contract() noexcept { incomplete(); add(context.stats.contract_errors); }
  static void nesting() noexcept { incomplete(); add(context.stats.nesting_errors); }
  static std::uint64_t raw_clock(bool& valid) noexcept {
#ifdef SOLVER_NORMAL_FACTOR_OBSERVATION_TEST
    if (context.test_clock) return context.test_clock();
#endif
    LARGE_INTEGER tick{};
    if (!QueryPerformanceCounter(&tick) || tick.QuadPart < 0) { valid = false; return 0; }
    return static_cast<std::uint64_t>(tick.QuadPart);
  }
  static std::uint64_t now() noexcept {
    add(context.stats.clock_reads); bool valid = true; const auto tick = raw_clock(valid);
    if (!valid) { incomplete(); add(context.stats.clock_failures); }
    return tick;
  }
  static std::uint64_t elapsed(std::uint64_t begin, std::uint64_t end) noexcept {
    if (end < begin) { incomplete(); add(context.stats.clock_failures); return 0; }
    return end - begin;
  }
  static FactorRecord* record(FactorScope* owner = nullptr) noexcept {
    if (!owner) owner = context.factor;
    return owner && owner->index_ < context.size ? &context.records[owner->index_] : nullptr;
  }
  static void phase_enter(PhaseStatistics& value) noexcept {
    add(value.calls); add(value.active); value.maximum_active = std::max(value.maximum_active, value.active);
  }
  static void phase_close(PhaseStatistics& value, std::uint64_t ticks, bool explicit_finish, bool unwound) noexcept {
    add(value.closed); down(value.active); add(value.total_ticks, ticks);
    value.maximum_ticks = std::max(value.maximum_ticks, ticks);
    if (explicit_finish) add(value.explicit_finish);
    else if (unwound) add(value.unwound);
    else add(value.scope_exit);
  }
  static int kernel_index(int kernel) noexcept {
    return kernel == 0 ? 0 : kernel == 4 ? 1 : kernel == 8 ? 2 : kernel == 12 ? 3 : -1;
  }
  static bool numeric_active() noexcept {
    return context.phase && context.phase->owner_ == context.factor &&
        context.phase->phase_ == Phase::cholmod_numeric;
  }
  static void worker_enter() noexcept {
    const ErrorState error;
    if (!context.factor) { incomplete(); add(context.stats.out_of_scope_events); error.restore(); return; }
    if (!numeric_active()) { contract(); error.restore(); return; }
    add(context.stats.worker_entries);
    if (auto* value = record()) { add(value->worker_entries); if (value->worker_entries != 1) contract(); }
    if (context.blas_owner) nesting();
    error.restore();
  }
  static void blas_begin(int kernel, long long m, long long n, long long k,
                         long long lda, long long ldb, long long ldc) noexcept {
    const ErrorState error; const int index = kernel_index(kernel);
    if (index < 0) { contract(); error.restore(); return; }
    if (!context.factor) { incomplete(); add(context.stats.out_of_scope_events); error.restore(); return; }
    if (!numeric_active()) { contract(); error.restore(); return; }
    if (context.blas_owner) { nesting(); error.restore(); return; }
    auto* value = record();
    if (value && value->worker_entries != 1) contract();
    auto& shape = context.stats.shapes[index];
    if (m < 0 || n < 0 || k < 0 || lda < 0 || ldb < 0 || ldc < 0) {
      add(shape.invalid_shapes); contract();
    } else {
      const auto um = static_cast<std::uint64_t>(m), un = static_cast<std::uint64_t>(n);
      const auto uk = static_cast<std::uint64_t>(k);
      add(shape.max_dimension_buckets[std::bit_width(std::max({um, un, uk}))]);
      shape.maximum_m = std::max(shape.maximum_m, um); shape.maximum_n = std::max(shape.maximum_n, un);
      shape.maximum_k = std::max(shape.maximum_k, uk);
      shape.maximum_lda = std::max(shape.maximum_lda, static_cast<std::uint64_t>(lda));
      shape.maximum_ldb = std::max(shape.maximum_ldb, static_cast<std::uint64_t>(ldb));
      shape.maximum_ldc = std::max(shape.maximum_ldc, static_cast<std::uint64_t>(ldc));
    }
    add(context.stats.kernels[index].started);
    if (value) add(value->kernels[index].started);
    context.blas_kernel = index; context.blas_owner = context.factor; add(context.stats.active_blas);
    context.blas_begin = now(); error.restore();
  }
  static void blas_end(int kernel) noexcept {
    const ErrorState error; const int index = kernel_index(kernel);
    if (!context.blas_owner || index != context.blas_kernel || context.factor != context.blas_owner) {
      contract(); error.restore(); return;
    }
    const auto ticks = elapsed(context.blas_begin, now());
    auto close = [ticks](KernelStatistics& value) noexcept {
      add(value.closed); add(value.total_ticks, ticks); value.maximum_ticks = std::max(value.maximum_ticks, ticks);
    };
    close(context.stats.kernels[index]);
    if (auto* value = record(context.blas_owner)) close(value->kernels[index]);
    context.blas_owner = nullptr; context.blas_kernel = -1; down(context.stats.active_blas); error.restore();
  }
};
}  // 命名空间 implementation

FactorScope::FactorScope(Route route, std::size_t dimension, std::size_t retained,
                         std::size_t columns, const bool* normal_valid) noexcept {
  using namespace implementation; const ErrorState error;
  auto& state = context; previous_ = state.factor; normal_valid_ = normal_valid;
  exceptions_ = std::uncaught_exceptions();
  Runtime::add(state.stats.calls); Runtime::add(state.stats.active_factors);
  state.stats.maximum_active_factors = std::max(state.stats.maximum_active_factors, state.stats.active_factors);
  if (previous_ || state.phase || state.blas_owner) Runtime::nesting();
  if (static_cast<std::size_t>(route) >= route_names.size() || !normal_valid) Runtime::contract();
  if (state.size < state.limit) {
    index_ = state.size++; Runtime::add(state.stats.recorded);
    auto& value = state.records[index_]; value.sequence = state.stats.calls - 1; value.route = route;
    value.dimension = dimension; value.retained = retained; value.columns = columns;
    value.valid_on_entry = normal_valid && *normal_valid;
  } else { Runtime::incomplete(); Runtime::add(state.stats.capacity_rejections); }
  state.factor = this; entered_ = true;
  Runtime::phase_enter(state.stats.phases[0]);
  if (auto* value = Runtime::record(this)) Runtime::phase_enter(value->phases[0]);
  begin_ = Runtime::now(); error.restore();
}
FactorScope::~FactorScope() noexcept {
  using namespace implementation; const ErrorState error; if (!entered_) return;
  auto& state = context;
  if (state.factor != this || state.phase) Runtime::nesting();
  if (state.blas_owner == this) {
    Runtime::contract(); state.blas_owner = nullptr; state.blas_kernel = -1; Runtime::down(state.stats.active_blas);
  }
  const auto ticks = Runtime::elapsed(begin_, Runtime::now());
  const bool unwound = std::uncaught_exceptions() > exceptions_;
  const bool exit_valid = normal_valid_ && *normal_valid_;
  Runtime::add(state.stats.closed); Runtime::down(state.stats.active_factors);
  if (unwound) Runtime::add(state.stats.unwound);
  else if (exit_valid) Runtime::add(state.stats.successful);
  else Runtime::add(state.stats.rejected);
  Runtime::phase_close(state.stats.phases[0], ticks, false, unwound);
  if (auto* value = Runtime::record(this)) {
    value->closed = true; value->unwound = unwound; value->valid_on_exit = exit_valid;
    value->success = !unwound && exit_valid;
    Runtime::phase_close(value->phases[0], ticks, false, unwound);
  }
  state.factor = previous_; error.restore();
}
PhaseScope::PhaseScope(Phase phase) noexcept : phase_(phase) {
  using namespace implementation; const ErrorState error;
  const auto index = static_cast<std::size_t>(phase);
  if (!context.factor || index == 0 || index >= phase_count) {
    Runtime::contract(); error.restore(); return;
  }
  owner_ = context.factor; previous_ = context.phase; exceptions_ = std::uncaught_exceptions();
  if (previous_ && (previous_->owner_ != owner_ || previous_->phase_ != Phase::cholmod_adapter ||
      (phase != Phase::cholmod_numeric && phase != Phase::factor_check))) {
    Runtime::nesting(); error.restore(); return;
  }
  context.phase = this; entered_ = true; Runtime::add(context.stats.active_phases);
  Runtime::phase_enter(context.stats.phases[index]);
  if (auto* value = Runtime::record(owner_)) Runtime::phase_enter(value->phases[index]);
  begin_ = Runtime::now(); error.restore();
}
void PhaseScope::close(bool explicit_finish) noexcept {
  using namespace implementation; const ErrorState error;
  if (!entered_ || closed_) { error.restore(); return; }
  if (context.phase != this || context.factor != owner_) {
    Runtime::nesting();
    error.restore(); return;
  }
  context.phase = previous_;
  const auto ticks = Runtime::elapsed(begin_, Runtime::now());
  const bool unwound = !explicit_finish && std::uncaught_exceptions() > exceptions_;
  const auto index = static_cast<std::size_t>(phase_);
  Runtime::phase_close(context.stats.phases[index], ticks, explicit_finish, unwound);
  if (auto* value = Runtime::record(owner_)) Runtime::phase_close(value->phases[index], ticks, explicit_finish, unwound);
  Runtime::down(context.stats.active_phases); closed_ = true; error.restore();
}
void PhaseScope::finish() noexcept { close(true); }
PhaseScope::~PhaseScope() noexcept { close(false); }
void numeric_result(int raw_return, int status, std::uint64_t minor, std::uint64_t n,
                    bool blas_ok, const std::array<std::uint64_t, kernel_count>& attempts) noexcept {
  using namespace implementation; const ErrorState error;
  if (!context.factor) { Runtime::incomplete(); Runtime::add(context.stats.out_of_scope_events); error.restore(); return; }
  if (context.blas_owner) Runtime::contract();
  Runtime::add(context.stats.numeric_results);
  if (auto* value = Runtime::record()) {
    Runtime::add(value->numeric_results);
    if (value->numeric_results != 1) Runtime::contract();
    value->result_recorded = true; value->raw_return = raw_return; value->status = status;
    value->minor = minor; value->n = n; value->blas_ok = blas_ok;
    // 缺worker证据时保留结果，明确拒绝继承Common中的旧计数。
    value->common_attempts_valid = value->route == Route::rectangular_aat && value->worker_entries == 1;
    if (value->common_attempts_valid) value->common_attempts = attempts;
  }
  error.restore();
}
Snapshot snapshot() noexcept {
  const implementation::ErrorState error;
  Snapshot result{implementation::context.stats,
      {implementation::context.records.data(), implementation::context.size}};
  error.restore(); return result;
}
ClockCalibration calibrate_clock() noexcept {
  using namespace implementation; const ErrorState error; ClockCalibration result;
  LARGE_INTEGER frequency{}; bool valid = QueryPerformanceFrequency(&frequency) && frequency.QuadPart > 0;
  result.frequency = valid ? static_cast<std::uint64_t>(frequency.QuadPart) : 0;
  for (auto& sample : result.raw_intervals_ticks) {
    const auto begin = Runtime::raw_clock(valid), end = Runtime::raw_clock(valid);
    if (end < begin) { valid = false; sample = 0; } else sample = end - begin;
  }
  auto sorted = result.raw_intervals_ticks; std::sort(sorted.begin(), sorted.end());
  result.samples = sorted.size(); result.clock_reads = sorted.size() * 2;
  result.minimum_ticks = sorted[0]; result.median_ticks = sorted[128]; result.p90_ticks = sorted[230];
  result.p99_ticks = sorted[253]; result.maximum_ticks = sorted[256]; result.complete = valid;
  error.restore(); return result;
}
#ifdef SOLVER_NORMAL_FACTOR_OBSERVATION_TEST
bool reset_for_test(std::size_t limit) noexcept {
  using namespace implementation; const ErrorState error;
  if (context.factor || context.phase || context.blas_owner || limit > record_capacity) {
    Runtime::incomplete(); Runtime::add(context.stats.reset_rejections); error.restore(); return false;
  }
  // 大记录表原地清空，避免在测试线程栈构造数MB的临时Context。
  context.stats = Statistics{};
  for (auto& record : context.records) record = FactorRecord{};
  context.size = 0; context.limit = limit; context.blas_kernel = -1; context.blas_begin = 0;
  context.test_clock = nullptr; error.restore(); return true;
}
void set_clock_for_test(TestClock clock) noexcept {
  const implementation::ErrorState error; implementation::context.test_clock = clock; error.restore();
}
#endif
}  // 命名空间 solver::detail::normal_factor_observation

extern "C" void solver_normal_factor_observation_worker_enter(void) noexcept {
  solver::detail::normal_factor_observation::implementation::Runtime::worker_enter();
}
extern "C" void solver_normal_factor_observation_blas_begin(
    int kernel, long long m, long long n, long long k, long long lda, long long ldb, long long ldc) noexcept {
  solver::detail::normal_factor_observation::implementation::Runtime::blas_begin(kernel,m,n,k,lda,ldb,ldc);
}
extern "C" void solver_normal_factor_observation_blas_end(int kernel) noexcept {
  solver::detail::normal_factor_observation::implementation::Runtime::blas_end(kernel);
}

#ifndef SOLVER_NORMAL_FACTOR_OBSERVATION_TEST
namespace {
namespace obs = solver::detail::normal_factor_observation;
struct AutomaticReport {
  HANDLE file = INVALID_HANDLE_VALUE;
  DWORD creation_error = ERROR_SUCCESS;
  AutomaticReport() noexcept {
    const obs::implementation::ErrorState error; wchar_t path[32768]{};
    const auto size = GetEnvironmentVariableW(L"SOLVER_NORMAL_FACTOR_OBSERVATION_FILE", path, 32768);
    if (size && size < 32768) {
      file = CreateFileW(path, GENERIC_WRITE, FILE_SHARE_READ, nullptr, CREATE_NEW, FILE_ATTRIBUTE_NORMAL, nullptr);
      if (file == INVALID_HANDLE_VALUE) creation_error = GetLastError();
    } else if (size >= 32768) creation_error = ERROR_FILENAME_EXCED_RANGE;
    error.restore();
  }
  bool write(const char* text, std::size_t size) noexcept {
    while (size) {
      DWORD written = 0; const auto request = static_cast<DWORD>(std::min<std::size_t>(size, 1u << 20));
      if (!WriteFile(file, text, request, &written, nullptr) || written == 0) return false;
      text += written; size -= written;
    }
    return true;
  }
  bool write(const char* text) noexcept { return write(text, std::strlen(text)); }
  bool key(const char* name, std::uint64_t value, bool comma = true) noexcept {
    char text[160]; const auto size = std::snprintf(text, sizeof(text), "%s\"%s\":%llu", comma ? "," : "", name,
        static_cast<unsigned long long>(value));
    return size > 0 && static_cast<std::size_t>(size) < sizeof(text) && write(text, size);
  }
  bool signed_key(const char* name, int value) noexcept {
    char text[100]; const auto size = std::snprintf(text, sizeof(text), ",\"%s\":%d", name, value);
    return size > 0 && static_cast<std::size_t>(size) < sizeof(text) && write(text, size);
  }
  bool flag(const char* name, bool value, bool comma = true) noexcept {
    return write(comma ? ",\"" : "\"") && write(name) && write(value ? "\":true" : "\":false");
  }
  bool phase(const obs::PhaseStatistics& v) noexcept {
    return key("calls",v.calls) && key("closed",v.closed) && key("explicit_finish",v.explicit_finish) &&
      key("scope_exit",v.scope_exit) && key("unwound",v.unwound) && key("active",v.active) &&
      key("maximum_active",v.maximum_active) && key("total_ticks",v.total_ticks) && key("maximum_ticks",v.maximum_ticks);
  }
  bool kernel(const obs::KernelStatistics& v) noexcept {
    return key("started",v.started) && key("closed",v.closed) && key("total_ticks",v.total_ticks) && key("maximum_ticks",v.maximum_ticks);
  }
  ~AutomaticReport() noexcept {
    if (file == INVALID_HANDLE_VALUE) return;
    const obs::implementation::ErrorState error;
    const auto view = obs::snapshot(); const auto& s = view.statistics;
    const auto calibration = obs::calibrate_clock();
    const bool complete = s.coverage_complete && !s.active_factors && !s.active_phases && !s.active_blas && calibration.complete;
    bool ok = write("{\"schema_version\":1,\"observation\":\"normal_factor\",\"status\":") && write(complete ? "\"complete\"" : "\"incomplete\"");
    ok = ok && key("process_id",GetCurrentProcessId()) && key("sidecar_creation_error",creation_error);
    ok = ok && write(",\"snapshot_before_report\":true,\"calibration_after_solve\":true,\"timing_unit\":\"raw QPC ticks; all windows include probes; no calibration subtraction\",\"phase_timing\":\"factor_total inclusive; cholmod_numeric nested in cholmod_adapter; preserve actual phase nesting; BLAS nested in numeric; never sum inclusive windows\",\"common_timer_used\":false,\"kernel_argument_slots\":\"original upstream BLAS_DUMP tuple slots: syrk N,K,0,LDA,LDC,0; gemm M,N,K,LDA,LDB,LDC; potrf N,0,0,LDA,0,0; trsm M,N,0,LDA,LDB,0; zero placeholders unused\",\"shape_bucket_kind\":\"bit_width(max(m,n,k)); 65 buckets per kernel globally\",\"clock\":{");
    ok = ok && key("frequency",calibration.frequency,false) && key("measurement_reads",s.clock_reads);
#define CAL(name) ok = ok && key(#name,calibration.name)
    CAL(samples); CAL(clock_reads); CAL(minimum_ticks); CAL(median_ticks); CAL(p90_ticks); CAL(p99_ticks); CAL(maximum_ticks);
#undef CAL
    ok = ok && write(",\"raw_intervals_ticks\":[");
    for (std::size_t i=0;i<calibration.raw_intervals_ticks.size();++i) ok=ok && key_number(calibration.raw_intervals_ticks[i],i!=0);
    ok = ok && write("]},\"coverage\":{") && flag("complete",complete,false);
#define G(name) ok = ok && key(#name,s.name)
    G(calls); G(recorded); G(closed); G(successful); G(rejected); G(unwound); G(active_factors); G(maximum_active_factors);
    G(active_phases); G(active_blas); G(capacity_rejections); G(nesting_errors); G(contract_errors); G(arithmetic_overflows);
    G(clock_failures); G(reset_rejections); G(out_of_scope_events); G(worker_entries); G(numeric_results);
#undef G
    ok = ok && write("},\"phases\":[");
    for (std::size_t i=0;i<obs::phase_count;++i) {
      ok=ok && write(i ? ",{\"phase\":\"" : "{\"phase\":\"") && write(obs::phase_names[i]) && write("\"") && phase(s.phases[i]) && write("}");
    }
    ok=ok && write("],\"kernels\":[");
    for (std::size_t i=0;i<obs::kernel_count;++i) {
      const auto& shape=s.shapes[i]; ok=ok && write(i ? ",{\"kernel\":\"" : "{\"kernel\":\"") && write(obs::kernel_names[i]) && write("\"") && kernel(s.kernels[i]);
      ok=ok && key("maximum_m",shape.maximum_m) && key("maximum_n",shape.maximum_n) && key("maximum_k",shape.maximum_k) && key("maximum_lda",shape.maximum_lda) && key("maximum_ldb",shape.maximum_ldb) && key("maximum_ldc",shape.maximum_ldc) && key("invalid_shapes",shape.invalid_shapes) && write(",\"max_dimension_buckets\":[");
      for (std::size_t j=0;j<obs::shape_bucket_count;++j) ok=ok && key_number(shape.max_dimension_buckets[j],j!=0);
      ok=ok && write("]}");
    }
    ok=ok && write("],\"records\":[");
    for (std::size_t i=0;i<view.records.size();++i) {
      const auto& r=view.records[i]; const auto route=static_cast<std::size_t>(r.route);
      ok=ok && write(i ? ",{\"route\":\"" : "{\"route\":\"") && write(route<obs::route_names.size()?obs::route_names[route]:"invalid") && write("\"");
      ok=ok && key("sequence",r.sequence) && key("dimension",r.dimension) && key("retained",r.retained) && key("columns",r.columns);
      ok=ok && flag("valid_on_entry",r.valid_on_entry) && flag("valid_on_exit",r.valid_on_exit) && flag("closed",r.closed) && flag("unwound",r.unwound) && flag("success",r.success) && flag("result_recorded",r.result_recorded) && flag("blas_ok",r.blas_ok) && flag("common_attempts_valid",r.common_attempts_valid);
      ok=ok && signed_key("raw_return",r.raw_return) && signed_key("status",r.status) && key("minor",r.minor) && key("n",r.n) && key("worker_entries",r.worker_entries) && key("numeric_results",r.numeric_results) && write(",\"common_attempts\":[");
      for (std::size_t j=0;j<obs::kernel_count;++j) ok=ok && key_number(r.common_attempts[j],j!=0);
      ok=ok && write("],\"phases\":[");
      for (std::size_t j=0;j<obs::phase_count;++j) ok=ok && write(j ? ",{\"phase\":\"" : "{\"phase\":\"") && write(obs::phase_names[j]) && write("\"") && phase(r.phases[j]) && write("}");
      ok=ok && write("],\"kernels\":[");
      for (std::size_t j=0;j<obs::kernel_count;++j) ok=ok && write(j ? ",{\"kernel\":\"" : "{\"kernel\":\"") && write(obs::kernel_names[j]) && write("\"") && kernel(r.kernels[j]) && write("}");
      ok=ok && write("]}");
    }
    if (ok) write("]}\n");
    CloseHandle(file); error.restore();
  }
  bool key_number(std::uint64_t value, bool comma) noexcept {
    char text[40]; const auto size=std::snprintf(text,sizeof(text),"%s%llu",comma?",":"",static_cast<unsigned long long>(value));
    return size>0 && static_cast<std::size_t>(size)<sizeof(text) && write(text,size);
  }
} automatic_report;
}
#endif
