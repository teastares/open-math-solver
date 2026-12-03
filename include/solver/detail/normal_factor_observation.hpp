#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

namespace solver::detail::normal_factor_observation {

// 仅显式观测构建链接运行时；探针不显式动态分配，TLS首次访问成本仍由实际进程承担。
enum class Phase : std::size_t {
  factor_total, input_prepare, assembly, cholmod_adapter, cholmod_numeric, factor_check, count
};
enum class Route : std::size_t { rectangular_aat, cholmod_symmetric, multifrontal, extended, eigen };
inline constexpr std::size_t phase_count = static_cast<std::size_t>(Phase::count);
inline constexpr std::size_t kernel_count = 4, record_capacity = 4096, shape_bucket_count = 65;
inline constexpr std::array<const char*, phase_count> phase_names{
    "factor_total", "input_prepare", "assembly", "cholmod_adapter", "cholmod_numeric", "factor_check"};
inline constexpr std::array<const char*, 5> route_names{
    "rectangular_aat", "cholmod_symmetric", "multifrontal", "extended", "eigen"};
inline constexpr std::array<const char*, kernel_count> kernel_names{"syrk", "gemm", "potrf", "trsm"};

struct PhaseStatistics {
  std::uint64_t calls = 0, closed = 0, explicit_finish = 0, scope_exit = 0, unwound = 0;
  std::uint64_t active = 0, maximum_active = 0, total_ticks = 0, maximum_ticks = 0;
};
struct KernelStatistics {
  std::uint64_t started = 0, closed = 0, total_ticks = 0, maximum_ticks = 0;
};
struct KernelShapeStatistics {
  // 桶索引是max(m,n,k)的bit_width；0只含零规模。
  std::array<std::uint64_t, shape_bucket_count> max_dimension_buckets{};
  std::uint64_t maximum_m = 0, maximum_n = 0, maximum_k = 0;
  std::uint64_t maximum_lda = 0, maximum_ldb = 0, maximum_ldc = 0, invalid_shapes = 0;
};
struct FactorRecord {
  std::uint64_t sequence = 0, dimension = 0, retained = 0, columns = 0;
  Route route = Route::eigen;
  bool valid_on_entry = false, valid_on_exit = false, closed = false, unwound = false;
  bool success = false, result_recorded = false, blas_ok = false, common_attempts_valid = false;
  int raw_return = 0, status = 0;
  std::uint64_t minor = 0, n = 0, worker_entries = 0, numeric_results = 0;
  // 仅worker_enter后记录Common实际整数尝试计数，不能使用上一次worker残留。
  std::array<std::uint64_t, kernel_count> common_attempts{};
  std::array<PhaseStatistics, phase_count> phases{};
  std::array<KernelStatistics, kernel_count> kernels{};
};
struct Statistics {
  bool coverage_complete = true;
  std::uint64_t calls = 0, recorded = 0, closed = 0, successful = 0, rejected = 0, unwound = 0;
  std::uint64_t active_factors = 0, maximum_active_factors = 0, active_phases = 0;
  std::uint64_t active_blas = 0, clock_reads = 0, capacity_rejections = 0;
  std::uint64_t nesting_errors = 0, contract_errors = 0, arithmetic_overflows = 0;
  std::uint64_t clock_failures = 0, reset_rejections = 0, out_of_scope_events = 0;
  std::uint64_t worker_entries = 0, numeric_results = 0;
  std::array<PhaseStatistics, phase_count> phases{};
  std::array<KernelStatistics, kernel_count> kernels{};
  std::array<KernelShapeStatistics, kernel_count> shapes{};
};
struct Snapshot {
  Statistics statistics;
  // 只读视图仅在本线程后续观测或复位前有效，禁止跨线程持有。
  std::span<const FactorRecord> records;
};
struct ClockCalibration {
  std::array<std::uint64_t, 257> raw_intervals_ticks{};
  bool complete = false;
  std::uint64_t frequency = 0, samples = 0, clock_reads = 0;
  std::uint64_t minimum_ticks = 0, median_ticks = 0, p90_ticks = 0, p99_ticks = 0, maximum_ticks = 0;
};
namespace implementation { struct Runtime; }
class FactorScope {
 public:
  FactorScope(Route route, std::size_t dimension, std::size_t retained, std::size_t columns,
              const bool* normal_valid) noexcept;
  ~FactorScope() noexcept;
  FactorScope(const FactorScope&) = delete;
  FactorScope& operator=(const FactorScope&) = delete;
 private:
  friend struct implementation::Runtime;
  FactorScope* previous_ = nullptr;
  const bool* normal_valid_ = nullptr;
  std::size_t index_ = record_capacity;
  std::uint64_t begin_ = 0;
  int exceptions_ = 0;
  bool entered_ = false;
};
class PhaseScope {
 public:
  explicit PhaseScope(Phase phase) noexcept;
  ~PhaseScope() noexcept;
  PhaseScope(const PhaseScope&) = delete;
  PhaseScope& operator=(const PhaseScope&) = delete;
  void finish() noexcept;
 private:
  friend struct implementation::Runtime;
  void close(bool explicit_finish) noexcept;
  PhaseScope* previous_ = nullptr;
  FactorScope* owner_ = nullptr;
  Phase phase_ = Phase::input_prepare;
  std::uint64_t begin_ = 0;
  int exceptions_ = 0;
  bool entered_ = false, closed_ = false;
};
void numeric_result(int raw_return, int status, std::uint64_t minor, std::uint64_t n,
                    bool blas_ok, const std::array<std::uint64_t, kernel_count>& attempts) noexcept;
Snapshot snapshot() noexcept;
ClockCalibration calibrate_clock() noexcept;
#ifdef SOLVER_NORMAL_FACTOR_OBSERVATION_TEST
using TestClock = std::uint64_t (*)() noexcept;
bool reset_for_test(std::size_t limit = record_capacity) noexcept;
void set_clock_for_test(TestClock clock) noexcept;
#endif
}  // 命名空间 solver::detail::normal_factor_observation

extern "C" void solver_normal_factor_observation_worker_enter(void) noexcept;
extern "C" void solver_normal_factor_observation_blas_begin(
    int kernel, long long m, long long n, long long k, long long lda, long long ldb, long long ldc) noexcept;
extern "C" void solver_normal_factor_observation_blas_end(int kernel) noexcept;
