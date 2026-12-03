#include "solver/detail/normal_storage_observation.hpp"
#include "solver/detail/normal_cholesky.hpp"

#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <Eigen/Core>
#include <algorithm>
#include <atomic>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <new>
#include <stdexcept>
#include <thread>
#include <vector>

namespace {
namespace observation = solver::detail::normal_storage_observation;
using observation::ConstructionScope;
using observation::Site;
using solver::detail::NormalCholesky;
using solver::detail::NormalCholeskyKernel;
using solver::detail::NormalSolveInput;
std::uint64_t checks = 0, groups = 0, fake_tick = 0;

void require(bool value, const char* message) {
  ++checks;
  if (!value) throw std::runtime_error(message);
}
__attribute__((noinline)) void keep(const void* value) { asm volatile("" : : "r"(value) : "memory"); }
std::uint64_t fake_now() noexcept { const auto result = fake_tick; fake_tick += 10; return result; }
const observation::SiteStatistics& site(const observation::Statistics& value, Site index) {
  return value.sites[static_cast<std::size_t>(index)];
}
void reset(std::size_t limit = observation::record_capacity) {
  require(observation::reset_for_test(limit), "测试复位不得遗留活动构造或分配记录");
}
void closed(const observation::Statistics& value, bool complete = true) {
  require(value.coverage_complete == complete, "完整性状态必须如实反映观测覆盖");
  require(value.active_constructions == 0 && value.open_lifetimes == 0 && value.live_records == 0,
      "正常退出及异常路径均须关闭构造、生命周期和实际分配记录");
  require(value.target_live_payload_bytes == 0 && value.target_live_requested_bytes == 0 &&
      value.target_live_usable_bytes == 0, "目标载荷和真实块的存活账本必须归零");
  for (const auto& entry : value.sites) {
    require(entry.constructions == entry.completed + entry.construction_unwound + entry.construction_abandoned &&
        entry.constructions == entry.lifetimes_closed, "构造与生命周期退出计数必须守恒");
    require(entry.target_allocations == entry.target_frees, "全部实际目标分配必须有对应真实释放");
  }
}

void real_containers_and_clock() {
  reset(); fake_tick = 0; observation::set_clock_for_test(fake_now);
  constexpr std::size_t count = 17;
  {
    ConstructionScope reduced(Site::reduced_rhs, count, sizeof(long double), true);
    std::vector<long double> rhs(count);
    reduced.finish(rhs.data());
    keep(rhs.data());
    for (const auto value : rhs) require(value == 0, "原stdvector仍须执行实际值初始化");
    ConstructionScope permuted(Site::permuted_double, count, sizeof(double), true);
    Eigen::VectorXd answer(static_cast<Eigen::Index>(count));
    permuted.finish(answer.data());
    keep(answer.data());
    const auto during = observation::snapshot();
    require(during.live_records == 2 && during.target_live_payload_bytes == count * (sizeof(long double) + sizeof(double)),
        "两个原对象重叠存活时须记录联合峰值");
    require(during.target_peak_payload_bytes == during.target_live_payload_bytes &&
        during.target_live_requested_bytes >= during.target_live_payload_bytes &&
        during.target_live_usable_bytes >= during.target_live_requested_bytes,
        "逻辑载荷、请求和UCRT实际块不得混为一项");
  }
  const auto value = observation::snapshot(); closed(value);
  const auto& reduced = site(value, Site::reduced_rhs);
  const auto& permuted = site(value, Site::permuted_double);
  require(reduced.target_allocations == 1 && permuted.target_allocations == 1 &&
      reduced.target_requested_bytes == count * sizeof(long double) &&
      permuted.target_requested_bytes == count * sizeof(double), "真实stdvector和Eigen须各有一次正确大小的分配");
  require(reduced.constructor_ticks == 30 && permuted.constructor_ticks == 30 &&
      reduced.target_malloc_ticks == 10 && permuted.target_malloc_ticks == 10 &&
      reduced.target_free_ticks == 10 && permuted.target_free_ticks == 10 && value.clock_reads == 12,
      "构造、分配和释放的嵌套计时必须只覆盖各自真实边界");
  const auto calibration = observation::calibrate_clock();
  require(calibration.complete && calibration.samples == 257 && calibration.clock_reads == 514 &&
      calibration.minimum_ticks == 10 && calibration.maximum_ticks == 10 &&
      observation::snapshot().clock_reads == value.clock_reads,
      "空区间校准须独立于目标计时和读钟次数");
  require(std::all_of(calibration.raw_intervals_ticks.begin(), calibration.raw_intervals_ticks.end(),
      [](std::uint64_t tick) { return tick == 10; }), "必须保存257个原顺序校准区间，不能仅留摘要");
  observation::set_clock_for_test(nullptr);
  const auto real_calibration = observation::calibrate_clock();
  require(real_calibration.complete && real_calibration.frequency > 0 &&
      real_calibration.minimum_ticks <= real_calibration.median_ticks &&
      real_calibration.median_ticks <= real_calibration.p90_ticks &&
      real_calibration.p90_ticks <= real_calibration.p99_ticks &&
      real_calibration.p99_ticks <= real_calibration.maximum_ticks, "真实QPC校准必须报告有序整数分布及频率");
  auto sorted = real_calibration.raw_intervals_ticks;
  std::sort(sorted.begin(), sorted.end());
  require(real_calibration.samples == sorted.size() && real_calibration.minimum_ticks == sorted[0] &&
      real_calibration.median_ticks == sorted[128] && real_calibration.p90_ticks == sorted[230] &&
      real_calibration.p99_ticks == sorted[253] && real_calibration.maximum_ticks == sorted[256],
      "实际校准摘要必须可由原始257项独立重算");
  ++groups;
}

void zero_and_extended_containers() {
  reset();
  {
    ConstructionScope reduced(Site::reduced_rhs, 0, sizeof(long double), false);
    std::vector<long double> rhs(0); reduced.finish(rhs.data()); keep(rhs.data());
    ConstructionScope permuted(Site::permuted_double, 0, sizeof(double), false);
    Eigen::VectorXd value(0); permuted.finish(value.data()); keep(value.data());
  }
  auto value = observation::snapshot(); closed(value);
  require(site(value, Site::reduced_rhs).zero_payloads == 1 && site(value, Site::permuted_double).zero_payloads == 1 &&
      site(value, Site::reduced_rhs).scoped_malloc_attempts == 0 &&
      site(value, Site::permuted_double).scoped_malloc_attempts == 0, "零长度对象不能伪造分配或释放事件");
  reset();
  {
    ConstructionScope extended(Site::permuted_extended, 13, sizeof(long double), false);
    Eigen::Matrix<long double, Eigen::Dynamic, 1> value(13);
    extended.finish(value.data()); keep(value.data());
  }
  value = observation::snapshot(); closed(value);
  require(site(value, Site::permuted_extended).target_allocations == 1 &&
      site(value, Site::permuted_extended).target_requested_bytes >= 13 * sizeof(long double),
      "扩展精度Eigen存储须独立于double站点记录");
  ++groups;
}

void pointer_binding_and_unbound_allocations() {
  reset();
  {
    ConstructionScope storage(Site::permuted_double, 8, 1, false);
    auto* unrelated = static_cast<unsigned char*>(std::malloc(7));
    auto* raw = static_cast<unsigned char*>(std::malloc(64));
    if (!raw || !unrelated) throw std::bad_alloc();
    keep(unrelated); keep(raw);
    storage.finish(raw + 16);
    std::free(unrelated); std::free(raw);
  }
  const auto value = observation::snapshot(); closed(value);
  const auto& entry = site(value, Site::permuted_double);
  require(entry.scoped_malloc_successes == 2 && entry.target_allocations == 1 &&
      entry.target_requested_bytes == 64 && entry.logical_payload_bytes == 8 &&
      entry.unbound_allocations == 1 && entry.unbound_frees == 1,
      "绑定必须按实际块范围识别内部对齐指针，不能把作用域其它分配当载荷");
  ++groups;
}

void capacity_and_invalid_binding() {
  reset(1);
  {
    ConstructionScope storage(Site::reduced_rhs, 16, 1, false);
    void* first = std::malloc(16); void* second = std::malloc(16);
    if (!first || !second) throw std::bad_alloc();
    keep(first); keep(second);
    storage.finish(second);
    std::free(first); std::free(second);
  }
  auto value = observation::snapshot(); closed(value, false);
  require(value.capacity_rejections == 1 && site(value, Site::reduced_rhs).binding_failures == 1,
      "固定记录表容量耗尽只能使观测不完整，不能改变真实分配和释放");
  reset();
  {
    ConstructionScope storage(Site::reduced_rhs, 32, 1, false);
    void* raw = std::malloc(16); if (!raw) throw std::bad_alloc(); keep(raw);
    storage.finish(raw); std::free(raw);
  }
  value = observation::snapshot(); closed(value, false);
  require(site(value, Site::reduced_rhs).binding_failures == 1 &&
      site(value, Site::reduced_rhs).target_allocations == 0, "超出真实请求块的payload必须拒绝绑定");
  reset();
  {
    ConstructionScope overflow(Site::reduced_rhs, std::numeric_limits<std::size_t>::max(), 2, false);
    overflow.finish(nullptr);
  }
  value = observation::snapshot(); closed(value, false);
  require(value.arithmetic_overflows != 0, "逻辑字节转换溢出须显式标记且不执行实际大分配");
  ++groups;
}

void nested_scopes_and_reset_guard() {
  reset();
  {
    ConstructionScope outer(Site::reduced_rhs, 16, 1, false);
    void* raw = std::malloc(16); if (!raw) throw std::bad_alloc(); keep(raw);
    {
      ConstructionScope inner(Site::permuted_double, 5, sizeof(double), true);
      Eigen::VectorXd value(5); inner.finish(value.data()); keep(value.data());
    }
    outer.finish(raw); std::free(raw);
  }
  auto value = observation::snapshot(); closed(value);
  require(site(value, Site::reduced_rhs).target_allocations == 1 &&
      site(value, Site::permuted_double).target_allocations == 1, "嵌套构造必须恢复原site并按token独立配对");
  reset();
  {
    ConstructionScope scope(Site::reduced_rhs, 4, sizeof(long double), false);
    std::vector<long double> value(4); scope.finish(value.data()); keep(value.data());
    require(!observation::reset_for_test(), "未析构对象存活时必须拒绝复位记录");
  }
  value = observation::snapshot(); closed(value, false);
  require(value.reset_rejections == 1, "拒绝复位必须留下诊断证据");
  ++groups;
}

void allocation_failure_and_retry() {
  reset();
  const auto previous = std::set_new_handler(nullptr);
  bool failed = false;
  observation::fail_allocations_for_test(1);
  try {
    ConstructionScope scope(Site::reduced_rhs, 17, sizeof(long double), false);
    std::vector<long double> value(17); scope.finish(value.data()); keep(value.data());
  } catch (const std::bad_alloc&) { failed = true; }
  std::set_new_handler(previous);
  const auto value = observation::snapshot(); closed(value);
  const auto& entry = site(value, Site::reduced_rhs);
  require(failed && entry.injected_failures == 1 && entry.construction_unwound == 1 &&
      entry.lifetime_unwound == 1 && entry.target_allocations == 0,
      "分配失败必须原样抛出，异常分配等额外活动只能记作未绑定");
  reset();
  {
    ConstructionScope scope(Site::reduced_rhs, 17, sizeof(long double), false);
    std::vector<long double> vector(17); scope.finish(vector.data()); keep(vector.data());
  }
  closed(observation::snapshot());
  ++groups;
}

struct BudgetStop {};
struct TinyNormal {
  std::vector<std::int64_t> starts{0, 1, 3}, rows{0, 0, 1};
  std::vector<std::int8_t> signs{1, -1};
  std::vector<double> values{2, 1, -2};
  NormalCholesky factor;
  explicit TinyNormal(bool extended = false)
      : factor(2, starts, rows, signs, {}, false, extended, 0,
          extended ? NormalCholeskyKernel::eigen : NormalCholeskyKernel::cholmod_supernodal_aat) {
    require(factor.factor(values), "真实Normal微型KKT必须成功分解");
  }
};

void actual_normal_success_and_early_return() {
  TinyNormal model;
  std::vector<double> input{1, 2}, output(2, 123);
  reset();
  require(model.factor.solve_into(NormalSolveInput{input, {}, {}}, output), "真实Normal必须成功回代");
  require(std::abs(output[0] - .8) < 1e-12 && std::abs(output[1] + .6) < 1e-12,
      "观测不能改变完整KKT解");
  auto value = observation::snapshot(); closed(value);
  require(site(value, Site::reduced_rhs).constructions == 1 &&
      site(value, Site::permuted_double).constructions == 1 &&
      site(value, Site::reduced_rhs).target_requested_bytes == sizeof(long double) &&
      site(value, Site::permuted_double).target_requested_bytes == sizeof(double),
      "真实Normal的两个原声明必须各命中一次实际分配");
  reset(); input[1] = std::numeric_limits<double>::quiet_NaN();
  require(!model.factor.solve_into(NormalSolveInput{input, {}, {}}, output), "NaN对偶右端必须按原路径提前返回");
  value = observation::snapshot(); closed(value);
  require(site(value, Site::reduced_rhs).completed == 1 &&
      site(value, Site::reduced_rhs).target_frees == 1 &&
      site(value, Site::permuted_double).constructions == 0,
      "数学提前返回只能记录已发生的LD构造和真实清理");
  ++groups;
}

void actual_normal_budget_failure_and_retry() {
  TinyNormal model;
  std::vector<double> input{1, 2}, output(2);
  reset();
  bool stopped = false;
  try {
    model.factor.solve_into(NormalSolveInput{input, {}, {}}, output, [] {
      const auto value = observation::snapshot();
      if (site(value, Site::reduced_rhs).completed == 1 &&
          site(value, Site::permuted_double).constructions == 0) throw BudgetStop{};
    });
  } catch (const BudgetStop&) { stopped = true; }
  auto value = observation::snapshot(); closed(value);
  require(stopped && site(value, Site::reduced_rhs).lifetime_unwound == 1 &&
      site(value, Site::reduced_rhs).target_frees == 1 &&
      site(value, Site::permuted_double).constructions == 0,
      "原预算回调异常须原样传播，并在对应对象原析构时记录free");
  reset();
  const auto previous = std::set_new_handler(nullptr);
  observation::fail_allocations_for_test(1);
  bool failed = false;
  try { model.factor.solve_into(NormalSolveInput{input, {}, {}}, output); }
  catch (const std::bad_alloc&) { failed = true; }
  std::set_new_handler(previous);
  value = observation::snapshot(); closed(value);
  require(failed && site(value, Site::reduced_rhs).construction_unwound == 1 &&
      site(value, Site::permuted_double).constructions == 0, "真实Normal构造分配失败不得被吞掉");
  reset();
  require(model.factor.solve_into(NormalSolveInput{input, {}, {}}, output), "临时存储分配中断后允许原因子重试");
  closed(observation::snapshot());
  ++groups;
}

void actual_extended_normal() {
  TinyNormal model(true);
  std::vector<double> input{1, 2}, output(2);
  reset();
  require(model.factor.solve_into(NormalSolveInput{input, {}, {}}, output), "扩展精度Normal必须成功回代");
  const auto value = observation::snapshot(); closed(value);
  require(site(value, Site::permuted_extended).target_allocations == 1 &&
      site(value, Site::permuted_double).constructions == 0, "扩展精度实际分支不能误标double构造");
  ++groups;
}

void thread_isolation_and_error_state() {
  reset();
  observation::Statistics worker_result;
  {
    ConstructionScope main_scope(Site::reduced_rhs, 3, sizeof(long double), false);
    std::vector<long double> main_data(3); main_scope.finish(main_data.data()); keep(main_data.data());
    std::thread worker([&] {
      observation::reset_for_test();
      {
        ConstructionScope scope(Site::permuted_double, 7, sizeof(double), true);
        Eigen::VectorXd value(7); scope.finish(value.data()); keep(value.data());
      }
      worker_result = observation::snapshot();
    });
    worker.join();
    const auto main_result = observation::snapshot();
    require(site(main_result, Site::permuted_double).constructions == 0 && main_result.live_records == 1,
        "其它线程不得写入主线程的site、指针或峰值账本");
  }
  closed(observation::snapshot()); closed(worker_result);
  require(site(worker_result, Site::reduced_rhs).constructions == 0 &&
      site(worker_result, Site::permuted_double).target_allocations == 1, "工作线程必须独立配对自己的真实分配和释放");
  reset();
  {
    errno = EDOM; SetLastError(0x12345);
    ConstructionScope scope(Site::reduced_rhs, 0, sizeof(long double), false);
    require(errno == EDOM && GetLastError() == 0x12345, "构造探针必须保留调用者错误状态");
    scope.finish(nullptr);
    require(errno == EDOM && GetLastError() == 0x12345, "结束探针必须保留调用者错误状态");
  }
  require(errno == EDOM && GetLastError() == 0x12345, "析构探针必须保留调用者错误状态");
  closed(observation::snapshot());
  ++groups;
}
const observation::PhaseStatistics& phase(const observation::Statistics& value, observation::Phase index) {
  return value.phases[static_cast<std::size_t>(index)];
}
void phases_closed(const observation::Statistics& value, bool complete = true) {
  require(value.coverage_complete == complete && value.active_phases == 0,
      "阶段账本必须如实报告完整性且全部时钟闭合");
  std::uint64_t subphase_ticks = 0;
  for (std::size_t index = 0; index < observation::phase_count; ++index) {
    const auto& entry = value.phases[index];
    require(entry.calls == entry.closed && entry.active == 0 && entry.mapped_calls <= entry.calls &&
        entry.closed == entry.explicit_finish + entry.scope_exit + entry.unwound,
        "调用和显式、普通、异常退出必须守恒");
    require(entry.maximum_ticks <= entry.total_ticks && entry.maximum_active <= entry.calls,
        "阶段峰值不能超过相应累计值");
    if (index != 0) subphase_ticks += entry.total_ticks;
  }
  require(subphase_ticks <= phase(value, observation::Phase::whole_worker).total_ticks,
      "互斥子阶段不得重复计算whole包含的时长");
}

void whole_loop_phase_clock_and_exit() {
  using observation::Phase;
  using observation::PhaseScope;
  reset(); fake_tick = 0; observation::set_clock_for_test(fake_now);
  {
    errno = EDOM; SetLastError(0x12345);
    PhaseScope whole(Phase::whole_worker, true, 3, 5);
    require(errno == EDOM && GetLastError() == 0x12345, "阶段入口必须保留原错误状态");
    {
      PhaseScope init(Phase::dual_rhs_init, true, 3, 5);
      init.finish();
      require(errno == EDOM && GetLastError() == 0x12345, "阶段finish必须保留原错误状态");
    }
    { PhaseScope reduce(Phase::primal_reduce, true, 3, 5); }
    try { PhaseScope convert(Phase::permuted_convert, true, 3, 5); throw BudgetStop{}; }
    catch (const BudgetStop&) {}
    errno = EDOM; SetLastError(0x12345);
  }
  require(errno == EDOM && GetLastError() == 0x12345, "阶段析构必须保留原错误状态");
  const auto value = observation::snapshot(); closed(value); phases_closed(value);
  require(value.clock_reads == 8 && value.maximum_active_phases == 2 && value.phase_nesting_errors == 0,
      "四个完整阶段只能各首尾读钟一次，且只允许whole包含一个子阶段");
  const auto& whole = phase(value, Phase::whole_worker);
  require(whole.calls == 1 && whole.scope_exit == 1 && whole.explicit_finish == 0 && whole.total_ticks == 70 &&
      whole.input_rows == 3 && whole.input_columns == 5 && whole.maximum_input_rows == 3 &&
      whole.maximum_input_columns == 5, "whole记录含探针的整数时间及原输入规模，不冒称成功");
  require(phase(value, Phase::dual_rhs_init).explicit_finish == 1 &&
      phase(value, Phase::dual_rhs_init).total_ticks == 10 &&
      phase(value, Phase::primal_reduce).scope_exit == 1 &&
      phase(value, Phase::permuted_convert).unwound == 1,
      "finish、普通提前退出和异常只对各自计时窗口记账");
  ++groups;
}

std::uint64_t backward_now() noexcept { return fake_tick--; }
void phase_guard_and_closed_window() {
  using observation::Phase;
  using observation::PhaseScope;
  reset(); fake_tick = 0; observation::set_clock_for_test(fake_now);
  try {
    PhaseScope whole(Phase::whole_worker, false, 0, 0);
    PhaseScope init(Phase::dual_rhs_init, false, 0, 0);
    init.finish();
    throw BudgetStop{};
  } catch (const BudgetStop&) {}
  auto value = observation::snapshot(); closed(value); phases_closed(value);
  require(phase(value, Phase::dual_rhs_init).explicit_finish == 1 &&
      phase(value, Phase::dual_rhs_init).unwound == 0 && phase(value, Phase::whole_worker).unwound == 1,
      "已finish的窗口不因后续异常被重记为失败，whole仍按异常退出");
  reset();
  {
    PhaseScope whole(Phase::whole_worker, false, 0, 0);
    require(!observation::reset_for_test(), "仍有活动阶段时不能复位或抹去原账本");
  }
  value = observation::snapshot(); closed(value, false); phases_closed(value, false);
  require(value.reset_rejections == 1 && phase(value, Phase::whole_worker).closed == 1,
      "被拒绝的复位必须保留阶段并由原析构正常闭合");
  reset();
  {
    PhaseScope whole(Phase::whole_worker, false, 0, 0);
    PhaseScope init(Phase::dual_rhs_init, false, 0, 0);
    PhaseScope invalid_overlap(Phase::primal_reduce, false, 0, 0);
    init.finish();
  }
  value = observation::snapshot(); closed(value, false); phases_closed(value, false);
  require(value.phase_nesting_errors == 1 && phase(value, Phase::primal_reduce).calls == 0,
      "错误重叠必须令覆盖不完整，不制造一个可当作独占成本的窗口");
  reset();
  {
    PhaseScope whole(Phase::whole_worker, false, 0, 0);
    PhaseScope init(Phase::dual_rhs_init, false, 0, 0);
    const auto reads_before = observation::snapshot().clock_reads;
    whole.finish();
    const auto rejected = observation::snapshot();
    require(rejected.clock_reads == reads_before && rejected.active_phases == 2 &&
        phase(rejected, Phase::whole_worker).closed == 0,
        "错序finish不得停钟、提交closed或破坏活动栈，须等待原子窗口正常退出");
    init.finish();
  }
  value = observation::snapshot(); closed(value, false); phases_closed(value, false);
  require(value.phase_nesting_errors == 1 && phase(value, Phase::dual_rhs_init).explicit_finish == 1 &&
      phase(value, Phase::whole_worker).scope_exit == 1,
      "子阶段正常结束后，拒绝过错序finish的whole必须仍由原析构正确闭合");
  reset(); fake_tick = 100; observation::set_clock_for_test(backward_now);
  { PhaseScope whole(Phase::whole_worker, false, 0, 0); }
  value = observation::snapshot(); closed(value, false); phases_closed(value, false);
  require(value.clock_failures == 1 && value.clock_reads == 2 && phase(value, Phase::whole_worker).total_ticks == 0,
      "倒退的时钟必须标为不完整，不能无符号下溢为巨大阶段时间");
  reset();
  require(observation::snapshot().maximum_active_phases == 0 && observation::snapshot().phase_nesting_errors == 0,
      "无活动窗口时复位须清除全部阶段累计值和错误");
  ++groups;
}

void phase_actual_normal_paths() {
  using observation::Phase;
  // 复用微型因子观察真实入口与异常；不运行LP。
  TinyNormal model;
  std::vector<double> input{1, 2}, output(2);
  for (const bool mapped : {true, false}) {
    reset();
    auto rhs = input;
    require(mapped ? model.factor.solve_into(NormalSolveInput{rhs, {}, {}}, output) : model.factor.solve(rhs),
        "实际Normal两种坐标入口均须保持原KKT解");
    const auto value = observation::snapshot(); closed(value); phases_closed(value);
    require(value.maximum_active_phases == 2 && value.phase_nesting_errors == 0,
        "真实Normal只有whole与一个完整子阶段同时计时");
    for (std::size_t index = 0; index < observation::phase_count; ++index) {
      const auto& entry = value.phases[index];
      require(entry.calls == 1 && entry.mapped_calls == static_cast<std::uint64_t>(mapped) &&
          entry.input_rows == 1 && entry.input_columns == 1 &&
          (index == 0 ? entry.scope_exit == 1 && entry.explicit_finish == 0 :
              entry.explicit_finish == 1 && entry.scope_exit == 0),
          "成功路径须恰好关闭六个完整阶段，whole只按普通函数退出记账");
    }
    std::uint64_t accounted_ticks = site(value, Site::reduced_rhs).constructor_ticks +
        site(value, Site::permuted_double).constructor_ticks + site(value, Site::reduced_rhs).target_free_ticks +
        site(value, Site::permuted_double).target_free_ticks;
    for (std::size_t index = 1; index < observation::phase_count; ++index)
      accounted_ticks += value.phases[index].total_ticks;
    require(phase(value, Phase::whole_worker).total_ticks >= accounted_ticks,
        "whole须包含互斥子阶段及独立的原容器构造和实际释放，不能重叠或提前停钟");
  }
  reset(); input[1] = std::numeric_limits<double>::quiet_NaN();
  require(!model.factor.solve_into(NormalSolveInput{input, {}, {}}, output), "实际NaN仍在原读取处提前返回");
  auto value = observation::snapshot(); closed(value); phases_closed(value);
  require(phase(value, Phase::whole_worker).scope_exit == 1 &&
      phase(value, Phase::dual_rhs_init).scope_exit == 1 && phase(value, Phase::primal_reduce).calls == 0,
      "提前false只能关闭实际进入的初始化窗口，不能伪造显式完成");
  reset(); input[1] = 2;
  bool stopped = false;
  try {
    model.factor.solve_into(NormalSolveInput{input, {}, {}}, output, [] {
      if (phase(observation::snapshot(), Phase::primal_reduce).active == 1) throw BudgetStop{};
    });
  } catch (const BudgetStop&) { stopped = true; }
  value = observation::snapshot(); closed(value); phases_closed(value);
  require(stopped && phase(value, Phase::primal_reduce).unwound == 1 &&
      phase(value, Phase::dual_rhs_init).explicit_finish == 1 && phase(value, Phase::whole_worker).unwound == 1,
      "原预算异常须在实际整个列循环的活动阶段内闭合并原样传播");
  TinyNormal extended(true);
  reset();
  require(extended.factor.solve_into(NormalSolveInput{input, {}, {}}, output), "扩展精度真实阶段仍须保持原解");
  value = observation::snapshot(); closed(value); phases_closed(value);
  require(site(value, Site::permuted_extended).completed == 1 && phase(value, Phase::permuted_convert).explicit_finish == 1 &&
      phase(value, Phase::linear_solve).explicit_finish == 1 && phase(value, Phase::primal_recover).explicit_finish == 1,
      "扩展精度分支须使用同样的转换、线性求解和恢复窗口");
  ++groups;
}
}  // 匿名命名空间

int main() {
  try {
    real_containers_and_clock(); zero_and_extended_containers(); pointer_binding_and_unbound_allocations();
    capacity_and_invalid_binding(); nested_scopes_and_reset_guard(); allocation_failure_and_retry();
    actual_normal_success_and_early_return(); actual_normal_budget_failure_and_retry();
    actual_extended_normal(); thread_isolation_and_error_state();
    whole_loop_phase_clock_and_exit(); phase_guard_and_closed_window(); phase_actual_normal_paths();
    std::cout << "{\"passed\":true,\"groups\":" << groups << ",\"checks\":" << checks
              << ",\"public_lp_solves\":0,\"actual_normal_factor_cases\":5,\"original_checks\":252,\"sizeof_long_double\":" << sizeof(long double)
              << ",\"sizeof_double\":" << sizeof(double) << "}\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "normal_storage_observation: " << error.what() << '\n';
    return 1;
  }
}
