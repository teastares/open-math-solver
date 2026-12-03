#pragma once

#include <array>
#include <cstddef>
#include <cstdint>

namespace solver::detail::normal_storage_observation {

// 本头仅由显式观测目标包含；不替换正式容器、分配器或求解算术。
enum class Site : std::size_t { reduced_rhs, permuted_double, permuted_extended, count };
inline constexpr std::size_t site_count = static_cast<std::size_t>(Site::count);
inline constexpr std::size_t record_capacity = 128;
inline constexpr std::array<const char*, site_count> site_names{
    "reduced_rhs", "permuted_double", "permuted_extended"};

struct SiteStatistics {
  std::uint64_t constructions = 0, mapped_constructions = 0, completed = 0;
  std::uint64_t construction_unwound = 0, construction_abandoned = 0;
  std::uint64_t lifetimes_closed = 0, lifetime_unwound = 0, zero_payloads = 0;
  std::uint64_t elements = 0, maximum_elements = 0, logical_payload_bytes = 0;
  std::uint64_t scoped_malloc_attempts = 0, scoped_malloc_calls = 0;
  std::uint64_t scoped_malloc_successes = 0, scoped_malloc_failures = 0, injected_failures = 0;
  std::uint64_t unbound_allocations = 0, unbound_frees = 0, unbound_live_at_scope_exit = 0;
  std::uint64_t target_allocations = 0, target_frees = 0;
  std::uint64_t target_requested_bytes = 0, target_usable_bytes = 0;
  // 构造时间包含分配和全部探针；下列时钟是嵌套项，不能相加或解释成纯归零时间。
  std::uint64_t constructor_ticks = 0, scoped_malloc_ticks = 0;
  std::uint64_t target_malloc_ticks = 0, target_free_ticks = 0;
  std::uint64_t binding_failures = 0;
};

// whole_worker包含检查、子阶段和临时对象释放；其余阶段只围住互斥的完整循环。
enum class Phase : std::size_t {
  whole_worker, dual_rhs_init, primal_reduce, permuted_convert, linear_solve, dual_write, primal_recover, count
};
inline constexpr std::size_t phase_count = static_cast<std::size_t>(Phase::count);
inline constexpr std::array<const char*, phase_count> phase_names{
    "whole_worker", "dual_rhs_init", "primal_reduce", "permuted_convert", "linear_solve", "dual_write", "primal_recover"};
struct PhaseStatistics {
  std::uint64_t calls = 0, mapped_calls = 0, closed = 0;
  std::uint64_t explicit_finish = 0, scope_exit = 0, unwound = 0;
  std::uint64_t active = 0, maximum_active = 0, total_ticks = 0, maximum_ticks = 0;
  // 进入阶段时已有的输入规模；提前退出时不代表已经处理的工作量。
  std::uint64_t input_rows = 0, input_columns = 0, maximum_input_rows = 0, maximum_input_columns = 0;
};

struct Statistics {
  std::array<SiteStatistics, site_count> sites{};
  std::array<PhaseStatistics, phase_count> phases{};
  bool coverage_complete = true;
  std::uint64_t active_phases = 0, maximum_active_phases = 0, phase_nesting_errors = 0;
  std::uint64_t capacity_rejections = 0, arithmetic_overflows = 0, clock_failures = 0;
  std::uint64_t usable_size_failures = 0, missing_target_frees = 0, reset_rejections = 0;
  std::uint64_t wrapped_malloc_calls = 0, wrapped_free_calls = 0, recursive_hook_bypasses = 0;
  std::uint64_t clock_reads = 0, active_constructions = 0, open_lifetimes = 0;
  std::uint64_t live_records = 0, maximum_live_records = 0;
  std::uint64_t target_live_payload_bytes = 0, target_peak_payload_bytes = 0;
  std::uint64_t target_live_requested_bytes = 0, target_peak_requested_bytes = 0;
  std::uint64_t target_live_usable_bytes = 0, target_peak_usable_bytes = 0;
};

struct ClockCalibration {
  // 原始采样顺序保留，摘要由独立排序副本计算。
  std::array<std::uint64_t, 257> raw_intervals_ticks{};
  bool complete = false;
  std::uint64_t frequency = 0, samples = 0, clock_reads = 0;
  std::uint64_t minimum_ticks = 0, median_ticks = 0, p90_ticks = 0, p99_ticks = 0, maximum_ticks = 0;
};

namespace implementation { struct Runtime; }

class ConstructionScope {
 public:
  ConstructionScope(Site site, std::size_t count, std::size_t element_bytes, bool mapped) noexcept;
  ~ConstructionScope() noexcept;
  ConstructionScope(const ConstructionScope&) = delete;
  ConstructionScope& operator=(const ConstructionScope&) = delete;
  // 仅在原构造语句之后调用；实际 data 可以位于已观测原始分配块内部。
  void finish(void* data) noexcept;

 private:
  friend struct implementation::Runtime;
  ConstructionScope* previous_ = nullptr;
  Site site_ = Site::reduced_rhs;
  std::uint64_t token_ = 0, payload_ = 0, begin_ = 0;
  int exceptions_ = 0;
  bool finished_ = false, valid_ = false;
};

class PhaseScope {
 public:
  PhaseScope(Phase phase, bool mapped, std::size_t rows, std::size_t columns) noexcept;
  ~PhaseScope() noexcept;
  PhaseScope(const PhaseScope&) = delete;
  PhaseScope& operator=(const PhaseScope&) = delete;
  // 完整阶段结束后立即停钟；提前返回和异常仅由析构如实记录。
  void finish() noexcept;

 private:
  friend struct implementation::Runtime;
  void close(bool explicit_finish) noexcept;
  PhaseScope* previous_ = nullptr;
  Phase phase_ = Phase::whole_worker;
  std::uint64_t begin_ = 0;
  int exceptions_ = 0;
  bool valid_ = false, closed_ = false;
};

// 返回本线程整数快照；请求/可用块/存活峰值均不是进程 RSS 或物理带宽。
Statistics snapshot() noexcept;
ClockCalibration calibrate_clock() noexcept;

#ifdef SOLVER_NORMAL_STORAGE_OBSERVATION_TEST
// 测试入口不启用自动报告；复位拒绝仍有活动作用域或未释放记录的状态。
bool reset_for_test(std::size_t limit = record_capacity) noexcept;
void fail_allocations_for_test(std::size_t attempts) noexcept;
using TestClock = std::uint64_t (*)() noexcept;
void set_clock_for_test(TestClock clock) noexcept;
#endif

}  // 命名空间 solver::detail::normal_storage_observation
