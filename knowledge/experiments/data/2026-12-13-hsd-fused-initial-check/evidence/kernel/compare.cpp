// 候选按生产包含路径由 VFS 覆盖，第 275 轮头文件按字节复制后只在另一命名空间展开。
#include "solver/detail/ipm_coupled.hpp"
#define ipm_coupled r275_reference
#include "original.hpp"
#undef ipm_coupled
#include <cstdio>
#include <string>

namespace newer = solver::detail::ipm_coupled;
namespace older = solver::detail::r275_reference;
using LD = long double;
struct Interrupted {};
struct Case {
  const char* name;
  const char* expected;
  double initial = 1, op = 1, tol = 0x1p-28;
  bool forcing = false, only = false;
  int budget = 96;
  const char* fault = "";
};

void require(bool valid, const char* why) {
  if (!valid) throw std::runtime_error(why);
}

struct Trace {
  std::string path, outcome, status, initial_state, candidate_state, error;
  std::vector<LD> numbers;
  int steps = 0, budget_calls = 0, cycles = 0, checks = 0, kind = -1;

  template<class Container> void vector(const Container& v) {
    numbers.push_back(v.size());
    numbers.insert(numbers.end(), v.begin(), v.end());
  }
  void scalar(std::optional<LD> s) {
    numbers.push_back(s.has_value());
    if (s) numbers.push_back(*s);
  }
  template<class W> void snapshot(const W& w) {
    steps = static_cast<int>(w.krylov_completed);
    status = w.status;
    cycles = static_cast<int>(w.cycles_started);
    checks = static_cast<int>(w.true_checks_completed);
    vector(std::array{w.dimension, w.window});
    vector(std::array{w.preconditioner_started, w.preconditioner_completed, w.products_started,
        w.products_completed, w.krylov_started, w.krylov_completed, w.cycles_started,
        w.true_checks_started, w.true_checks_completed, w.initial_forcing_checks,
        w.initial_forcing_returns, w.candidate_forcing_checks, w.candidate_forcing_returns});
    scalar(w.initial_measure);
    scalar(w.final_measure);
    vector(w.block_measures);
    vector(w.tolerances);
    if (w.initial_forcing) {
      const auto& f = *w.initial_forcing;
      initial_state = f.decision;
      vector(f.rhs_norms);
      scalar(f.measure);
      if (f.defect_norms) vector(*f.defect_norms);
    }
    if (w.candidate_forcing) {
      const auto& f = *w.candidate_forcing;
      candidate_state = f.decision;
      vector(std::array{f.cycle, f.krylov_step});
      scalar(f.strict_measure); scalar(f.best_measure_before); scalar(f.measure);
      if (f.defect_norms) vector(*f.defect_norms);
    }
  }
};

template<bool candidate>
Trace execute(const Case& trial, bool maxima, int cut) {
  using Work = std::conditional_t<candidate, newer::Work, older::Work>;
  using Layout = std::conditional_t<candidate, newer::Layout, older::Layout>;
  using Initial = std::conditional_t<candidate, newer::InitialForcing, older::InitialForcing>;
  using InitialRejected = std::conditional_t<candidate, newer::InitialRejected, older::InitialRejected>;
  using BoundedRejected = std::conditional_t<candidate, newer::BoundedRejected, older::BoundedRejected>;
  using Failure = std::conditional_t<candidate, newer::Failure, older::Failure>;
  Trace trace;
  Work work;
  const std::string_view fault = trial.fault;
  const bool forecast = fault == "early" || fault == "miss" || fault == "off";
  const auto layout = forecast ? Layout{6, 0, 0} :
      fault.starts_with("large_") ? Layout{8190, 2, 1} : fault == "huge" ? Layout{4096, 2, 1} :
      fault == "empty" ? Layout{0, 0, 0} : Layout{2, 2, 1};
  const auto dim = layout.dimension();
  std::vector<double> rhs(dim, 0.0);
  rhs.front() = 1;
  rhs.back() = -0.0;
  if (fault == "huge" || fault == "mixed")
    for (std::size_t i = 0; i < dim; ++i) rhs[i] = (static_cast<int>(i % 7) - 3) * 0.25;
  if (forecast) for (std::size_t i = 0; i < 6; ++i) rhs[i] = 1.0;
  if (fault == "rhs") rhs.back() = std::numeric_limits<double>::quiet_NaN();
  Initial forcing{{1, 0, 0}};
  std::array<double, 5> tolerances;
  tolerances.fill(trial.tol);
  if (fault == "mixed") tolerances = {0x1p-22, 0x1p-23, 0x1p-24, 0x1p-25, 0x1p-26};
  const auto budget = [&] {
    trace.path += 'B';
    if (++trace.budget_calls == cut) throw Interrupted{};
  };
  const auto precondition = [&](std::span<const double> input, bool search) {
    trace.path += search ? 'P' : 'I';
    trace.vector(input);
    std::vector<double> output(input.begin(), input.end());
    if (!search) for (double& v : output) v *= trial.initial;
    if (fault == "pre") output.back() = std::numeric_limits<double>::infinity();
    trace.vector(output);
    return output;
  };
  const auto multiply = [&](auto input, std::vector<LD>& output, char kind) {
    trace.path += kind;
    trace.vector(input);
    output.assign(input.begin(), input.end());
    for (LD& value : output) value *= trial.op;
    if (forecast) for (std::size_t i = 1; i < output.size(); i += 2) output[i] *= 1.125L;
    if (kind == 'W' && fault == "miss" && work.krylov_completed == 1) output.front() = 0.5L;
    if (kind == 'F') {
      if (fault == "large_nan_priority" || fault == "large_inf_priority" || fault == "large_early_ratio")
        output[1] = std::numeric_limits<LD>::max();
      if (fault == "large_nan_priority") output.back() = std::numeric_limits<LD>::quiet_NaN();
      if (fault == "large_inf_priority") output[4096] = std::numeric_limits<LD>::infinity();
      if (fault == "large_middle_ratio") output[4096] = std::numeric_limits<LD>::max();
      if (fault == "large_last_ratio") output[8192] = std::numeric_limits<LD>::max();
      if (fault == "large_safe") output[8192] = std::numeric_limits<LD>::max() * 0.375L;
      if (fault == "large_batch_end") output[4095] = std::numeric_limits<LD>::infinity();
      if (fault == "large_multi_ratio")
        output[4095] = output[4096] = output[8192] = std::numeric_limits<LD>::max();
      if (fault == "infinite") output.back() = std::numeric_limits<LD>::infinity();
      if (fault == "nan") output.back() = std::numeric_limits<LD>::quiet_NaN();
      if (fault == "overflow") output.back() = std::numeric_limits<LD>::max();
      if (fault == "boundary") output.back() = trial.tol;
      if (fault == "above") output.back() = std::nextafter(static_cast<LD>(trial.tol), 1.0L);
      if (fault == "below") output.back() = std::nextafter(static_cast<LD>(trial.tol), 0.0L);
      if (fault == "last_block") output.back() = 2 * trial.tol;
      if (fault == "dimension") output.pop_back();
    }
    if (kind == 'W' && fault == "later") output.back() = std::numeric_limits<LD>::infinity();
    trace.vector(output);
  };
  const auto first = [&](std::span<const double> x, std::vector<LD>& y) { multiply(x, y, 'F'); };
  const auto column = [&](std::span<const double> x, std::vector<LD>& y) { multiply(x, y, 'C'); };
  const auto wide = [&](std::span<const LD> x, std::vector<LD>& y) { multiply(x, y, 'W'); };
  const auto solve = [&](auto&&... args) {
    if constexpr (candidate) return newer::solve<true>(std::forward<decltype(args)>(args)...);
    else return older::solve<true>(std::forward<decltype(args)>(args)...);
  };
  try {
    const auto answer = solve(layout, rhs, tolerances, precondition, column, wide, work, budget,
        trial.forcing ? &forcing : nullptr, trial.forcing, (fault == "weights" || fault == "early" || fault == "miss"), false, trial.only,
        static_cast<std::size_t>(trial.budget), maxima, first);
    trace.outcome = "return";
    trace.kind = static_cast<int>(answer.index());
    std::visit([&](const auto& values) { trace.vector(values); }, answer);
  } catch (const Interrupted&) { trace.outcome = "budget"; }
  catch (const InitialRejected&) { trace.outcome = "initial_rejected"; }
  catch (const BoundedRejected&) { trace.outcome = "bounded_rejected"; }
  catch (const Failure& f) { trace.outcome = "arithmetic"; trace.error = f.what(); }
  catch (const std::invalid_argument& f) { trace.outcome = "invalid"; trace.error = f.what(); }
  trace.snapshot(work);
  return trace;
}

Trace compare(const Case& trial, bool maxima, int cut) {
  const auto a = execute<false>(trial, maxima, cut);
  auto b = execute<true>(trial, maxima, cut);
  if (a.error != b.error || a.status != b.status || a.path != b.path) {
    std::fprintf(stderr, "中断=%d，旧路径 %s %s %s，新路径 %s %s %s\n", cut, a.path.c_str(),
        a.status.c_str(), a.error.c_str(), b.path.c_str(), b.status.c_str(), b.error.c_str());
  }
  require(a.outcome == b.outcome && a.error == b.error && a.status == b.status &&
          a.initial_state == b.initial_state && a.candidate_state == b.candidate_state &&
          a.kind == b.kind && a.path == b.path && a.budget_calls == b.budget_calls,
          "方向类型、结果、异常、验收或回调路径不一致");
  require(a.numbers.size() == b.numbers.size(), "回调与工作快照长度不一致");
  for (std::size_t i = 0; i < a.numbers.size(); ++i) {
    const auto x = a.numbers[i], y = b.numbers[i];
    require((x == y || (std::isnan(x) && std::isnan(y))) && std::signbit(x) == std::signbit(y),
            "回调数值、方向或工作快照不一致");
  }
  if (cut) {
    require(a.outcome == "budget" && a.budget_calls == cut && a.status == "exception",
            "注入预算的前缀未中止");
  } else {
    if (a.status != trial.expected)
      std::fprintf(stderr, "实际状态=%s，预期=%s，原因=%s\n", a.status.c_str(), trial.expected, a.error.c_str());
    require(a.status == trial.expected, "未覆盖预期分支");
    const std::string_view fault = trial.fault;
    if (fault == "early") require(a.steps == 1 && a.checks == 2, "无穷范数提前真验缺失");
    if (fault == "miss") require(a.steps == 2 && a.checks == 3, "额外真验拒绝后未继续搜索");
    if (fault == "off") require(a.steps == 2 && a.checks == 2, "旧权重关闭时触发了额外真验");
    if (fault.ends_with("_priority") || fault == "large_batch_end")
      require(a.error == "联立Newton真实乘积非有限", "非有限乘积优先级错误");
    if (fault.ends_with("_ratio") || fault == "overflow")
      require(a.error == "联立Newton真实残差非有限", "有限乘积比值溢出没有在残差检查中拒绝");
    if (a.status == "accepted" || a.status == "forced_initial" || a.status == "forced_candidate")
      require(a.kind == (a.cycles ? 1 : 0), "初始或搜索方向的存储类型错误");
    if (std::string_view(trial.name) == "restart")
      require(a.cycles >= 2 && a.checks >= 3, "未实际进入重启真验");
    if (std::string_view(trial.name) == "search")
      require(a.cycles == 1 && a.checks == 2, "未实际进入搜索真验");
  }
  return b;
}

int main() {
  constexpr Case cases[] = {
    {"strict", "accepted", 1, 1, 0x1p-28, true},
    {"empty", "accepted", 1, 1, 0x1p-28, false, false, 96, "empty"},
    {"forced", "forced_initial", 0.9375, 1, 0x1p-28, true},
    {"initial_only", "initial_rejected", 0.5, 1, 0x1p-28, true, true},
    {"no_forcing", "initial_rejected", 0.5, 1, 0x1p-28, false, true},
    {"search", "accepted", 0.5},
    {"mixed", "accepted", 0.5, 1, 0x1p-28, false, false, 96, "mixed"},
    {"batch4096", "accepted", 0.5, 1, 0x1p-28, false, false, 96, "huge"},
    {"restart", "accepted", 0, 3, 0x1p-60},
    {"bounded", "bounded_rejected", 0, 3, 0x1p-60, false, false, 1},
    {"candidate", "forced_candidate", 0, 3, 0x1p-60, true},
    {"weighted", "forced_candidate", 0, 3, 0x1p-60, true, false, 96, "weights"},
    {"exact_threshold", "accepted", 1, 1, 0x1p-28, true, true, 96, "boundary"},
    {"one_ulp_above", "initial_rejected", 1, 1, 0x1p-28, true, true, 96, "above"},
    {"one_ulp_below", "accepted", 1, 1, 0x1p-28, true, true, 96, "below"},
    {"last_block", "initial_rejected", 1, 1, 0x1p-28, true, true, 96, "last_block"},
    {"nan_rhs", "numerical_error", 1, 1, 0x1p-28, false, false, 96, "rhs"},
    {"inf_preconditioner", "numerical_error", 1, 1, 0x1p-28, false, false, 96, "pre"},
    {"nan_product", "numerical_error", 1, 1, 0x1p-28, true, false, 96, "nan"},
    {"inf_product", "numerical_error", 1, 1, 0x1p-28, false, false, 96, "infinite"},
    {"ratio_overflow", "numerical_error", 1, 1, 0x1p-28, true, false, 96, "overflow"},
    {"late_infinite", "numerical_error", 0, 1, 0x1p-28, false, false, 96, "later"},
    {"early_strict", "accepted", 0, 1, 0.1, true, false, 96, "early"},
    {"early_forced", "forced_candidate", 0, 1, 1e-8, true, false, 96, "early"},
    {"extra_rejected", "accepted", 0, 1, 1e-8, true, false, 96, "miss"},
    {"old_weights", "accepted", 0, 1, 0.1, true, false, 96, "off"},
    {"smallest_gate", "accepted", 1, 1, 0x1p-1074, false, true, 96, "boundary"},
    {"large_strict", "accepted", 1, 1, 1e-8, true, false, 96, "large_ok"},
    {"early_ratio_then_nan", "numerical_error", 1, 1, 0x1p-1074, true, false, 96, "large_nan_priority"},
    {"early_ratio_then_inf", "numerical_error", 1, 1, 0x1p-1074, true, false, 96, "large_inf_priority"},
    {"ratio_first_batch", "numerical_error", 1, 1, 1e-8, true, false, 96, "large_early_ratio"},
    {"ratio_second_batch", "numerical_error", 1, 1, 1e-8, true, false, 96, "large_middle_ratio"},
    {"ratio_third_batch", "numerical_error", 1, 1, 1e-8, true, false, 96, "large_last_ratio"},
    {"ratio_three_batches", "numerical_error", 1, 1, 1e-8, true, false, 96, "large_multi_ratio"},
    {"large_finite_ratio", "initial_rejected", 1, 1, 0.5, true, true, 96, "large_safe"},
    {"batch_end_inf", "numerical_error", 1, 1, 1e-8, true, false, 96, "large_batch_end"},
    {"short_image", "exception", 1, 1, 0x1p-28, false, false, 96, "dimension"},
  };
  int runs = 0, stops = 0;
  std::printf("{\"trials\":[");
  for (bool maxima : {false, true}) for (const auto& entry : cases) {
    try {
      const auto outcome = compare(entry, maxima, 0);
      for (int i = 1; i <= outcome.budget_calls; ++i) {
        compare(entry, maxima, i);
        ++stops;
      }
      std::printf("%s{\"case\":\"%s\",\"maxima\":%s,\"status\":\"%s\",\"cycles\":%d,"
          "\"checks\":%d,\"steps\":%d,\"error\":\"%s\",\"budget_prefixes\":%d,\"callbacks\":\"%s\"}",
          runs ? "," : "", entry.name, maxima ? "true" : "false", outcome.status.c_str(),
          outcome.cycles, outcome.checks, outcome.steps, outcome.error.c_str(), outcome.budget_calls, outcome.path.c_str());
      ++runs;
    } catch (const std::exception& error) {
      std::fprintf(stderr, "用例 %s，分块归约 %d，%s\n", entry.name, maxima, error.what());
      return 1;
    }
  }
  std::printf("],\"round\":276,\"passed\":true,\"cases\":%d,\"budget_prefixes\":%d}\n", runs, stops);
}
