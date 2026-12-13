// 候选按生产包含路径由 VFS 覆盖，原头文件按字节复制后只在另一命名空间展开。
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
struct Case { const char* name; bool weights; bool allowed; double tol; int budget; bool miss = false; bool only = false; bool solved = false; };

void require(bool valid, const char* why) {
  if (!valid) throw std::runtime_error(why);
}

struct Trace {
  std::string path, outcome, status, initial_state, candidate_state, error;
  std::vector<LD> numbers;
  int budget_calls = 0, cycles = 0, checks = 0, kind = -1, steps = 0, preconditioners = 0, products = 0;
  bool kept_initial = false;
  std::vector<LD> direction;
  LD first_norm2 = -1, first_norminf = -1, final_measure = -1;

  template<class Container> void vector(const Container& v) {
    numbers.push_back(v.size());
    numbers.insert(numbers.end(), v.begin(), v.end());
  }
  void scalar(std::optional<LD> s) {
    numbers.push_back(s.has_value());
    if (s) numbers.push_back(*s);
  }
  template<class W> void snapshot(const W& w) {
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


int rotation_checks = 0, helper_interrupts = 0;

void check_rotation() {
  using namespace newer::implementation;
  // 逆旋转构造标准正交基。正确前向递推恢复分散方向 q，反号则会产生超阈值坐标。
  const std::vector<double> q{0.5, 0.5, 0.5, 0.5};
  const double a = std::sqrt(0.5);
  const std::vector<double> p{a, -a, 0, 0};
  const std::vector<double> r{0, 0, a, -a};
  const std::vector<double> c{0.6, 0.8}, s{0.8, 0.6};
  std::vector<std::vector<double>> v(3, std::vector<double>(4));
  const auto invert = [&](const std::vector<double>& goal, std::size_t j, const auto& orth) {
    for (std::size_t i = 0; i < goal.size(); ++i) {
      v[0][i] = -s[j] * goal[i] + c[j] * orth[i];
      v[j + 1][i] = c[j] * goal[i] + s[j] * orth[i];
    }
  };
  const auto test = [&](bool expected, double gamma, std::size_t col) {
    require(infinity_trigger(gamma, col, v, c, s, {}) == expected, "旋转方向或触发区间错误");
    ++rotation_checks;
  };
  invert(q, 0, p);
  test(true, 1.75, 0);
  test(true, -1.75, 0);
  test(false, 1, 0);
  test(false, std::nextafter(2.0, 3.0), 0);
  test(false, std::numeric_limits<double>::infinity(), 0);
  test(false, std::numeric_limits<double>::quiet_NaN(), 0);
  for (auto& x : v[0]) x = -x;
  test(false, 1.75, 0);
  invert(q, 1, r);
  const auto target = v[0];
  invert(target, 0, p);
  test(true, 1.75, 1);
  for (auto& x : v[2]) x = -x;
  test(false, 1.75, 1);
  for (auto& x : v[2]) x = -x;
  v[2].back() = std::numeric_limits<double>::quiet_NaN();
  test(false, 1.75, 1);
  // gamma 恰等于 sqrt(d) 时只有最大坐标恰达门槛才有机会触发。
  const std::vector<double> one{1}, zero{0};
  const std::vector<std::vector<double>> boundary{p, q};
  require(infinity_trigger(2.0, 0, boundary, one, zero, {}), "上界等号不应被舍弃");
  ++rotation_checks;
  const std::size_t dim = 2 * newer::budget_batch + 1;
  std::vector<std::vector<double>> large(2, std::vector<double>(dim));
  large[0][0] = 1;
  for (std::size_t i = 1; i < dim; ++i) large[1][i] = 1 / std::sqrt(static_cast<double>(dim - 1));
  int count = 0;
  require(infinity_trigger(-1.5, 0, large, one, zero, [&] { ++count; }) && count >= 3, "缺少分批预算");
  ++rotation_checks;
  for (int cut = 1; cut <= count; ++cut) {
    int calls = 0;
    bool stopped = false;
    try {
      (void)infinity_trigger(-1.5, 0, large, one, zero, [&] { if (++calls == cut) throw Interrupted{}; });
    } catch (const Interrupted&) { stopped = true; }
    require(stopped && calls == cut, "新触发器吞掉预算中断");
    ++helper_interrupts;
  }
}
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
  const auto layout = Layout{6, 0, 0};
  std::vector<double> rhs{1, 1, 1, 1, 1, 1, 0, 0};
  Initial forcing{{1, 0, 0}};
  std::array<double, 5> tolerances;
  tolerances.fill(trial.tol);
  const auto budget = [&] {
    trace.path += 'B';
    if (++trace.budget_calls == cut) throw Interrupted{};
  };
  const auto precondition = [&](std::span<const double> input, bool search) {
    trace.path += search ? 'P' : 'I';
    trace.vector(input);
    std::vector<double> output(input.begin(), input.end());
    if (!search) {
      for (std::size_t i = 0; i < output.size(); ++i)
        output[i] = trial.solved ? input[i] / (i % 2 ? 1.125 : 1.0) : 0;
    }
    trace.vector(output);
    return output;
  };
  const auto multiply = [&](auto input, std::vector<LD>& output, char kind) {
    trace.path += kind;
    trace.vector(input);
    output.assign(input.begin(), input.end());
    for (std::size_t i = 0; i < output.size(); ++i)
      output[i] *= i % 2 ? 1.125L : 1.0L;
    if (kind == 'W' && work.krylov_completed == 1) {
      // 人为构造更好但不合格的额外真验，第二步真验前检查旧基点仍保留。
      if (trial.miss) output.front() = 0.5L;
      LD squares = 0;
      for (std::size_t i = 0; i < output.size(); ++i) {
        const LD scale = i < 6 ? std::max<LD>(trial.tol, 0.1L) : trial.tol;
        const LD r = std::abs(static_cast<LD>(rhs[i]) - output[i]) / scale;
        squares += r * r;
        trace.first_norminf = std::max(trace.first_norminf, r);
      }
      trace.first_norm2 = std::sqrt(squares);
    }
    if (kind == 'W' && work.krylov_completed == 2 && trial.miss) {
      trace.kept_initial = work.initial_measure && work.final_measure == work.initial_measure &&
          work.true_checks_completed == 2 && work.candidate_forcing &&
          work.candidate_forcing->strict_measure &&
          *work.candidate_forcing->strict_measure < *work.initial_measure &&
          work.candidate_forcing->measure && *work.candidate_forcing->measure > 1 &&
          std::string_view(work.candidate_forcing->decision) == "rejected";
    }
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
        trial.allowed ? &forcing : nullptr, trial.allowed, trial.weights, false, trial.only,
        static_cast<std::size_t>(trial.budget), maxima, first);
    trace.outcome = "return";
    trace.kind = static_cast<int>(answer.index());
    std::visit([&](const auto& values) { trace.vector(values); trace.direction.assign(values.begin(), values.end()); }, answer);
  } catch (const Interrupted&) { trace.outcome = "budget"; }
  catch (const InitialRejected&) { trace.outcome = "initial_rejected"; }
  catch (const BoundedRejected&) { trace.outcome = "bounded_rejected"; }
  catch (const Failure& f) { trace.outcome = "arithmetic"; trace.error = f.what(); }
  catch (const std::invalid_argument& f) { trace.outcome = "invalid"; trace.error = f.what(); }
  trace.snapshot(work);
  trace.steps = static_cast<int>(work.krylov_completed);
  trace.preconditioners = static_cast<int>(work.preconditioner_completed);
  trace.products = static_cast<int>(work.products_completed);
  trace.final_measure = work.final_measure.value_or(-1);
  if (!trace.direction.empty()) {
    LD measured = 0;
    for (std::size_t i = 0; i < trace.direction.size(); ++i) {
      const LD defect = std::abs(rhs[i] - trace.direction[i] * (i % 2 ? 1.125L : 1.0L));
      const LD gate = trace.status == "forced_candidate" && i < 6 ? std::max<LD>(trial.tol, 0.1L) : trial.tol;
      measured = std::max(measured, defect / gate);
    }
    require(measured <= 1, "交付方向独立五块验算未过原门");
  }
  return trace;
}


void verify(const Case& trial, const Trace& a, const Trace& b) {
  const std::string_view label = trial.name;
  if (label == "early_strict" || label == "early_forced") {
    require(a.steps == 2 && b.steps == 1 && a.checks == 2 && b.checks == 2 && b.cycles == 1 &&
            b.preconditioners + 1 == a.preconditioners && b.products + 1 == a.products &&
            a.status == "accepted" && b.kind == 1 && b.first_norm2 > 1 && b.first_norminf <= 1,
            "额外真验未实际缩短搜索或未通过真实范数检查");
    require(b.status == (label == "early_strict" ? "accepted" : "forced_candidate"),
            "额外真验走错验收方式");
  } else if (label == "false_trigger") {
    require(b.steps == 2 && b.steps == a.steps && b.cycles == 1 && b.checks == a.checks + 1 &&
            b.first_norminf > 1 && b.kept_initial && a.direction == b.direction && b.status == "accepted" &&
            b.final_measure == a.final_measure && a.products + 1 == b.products,
            "被拒的额外真验改变了基点、物理方向或原搜索结果");
  } else {
    require(a.path == b.path && a.outcome == b.outcome && a.error == b.error && a.status == b.status &&
            a.kind == b.kind && a.direction == b.direction && a.initial_state == b.initial_state &&
            a.candidate_state == b.candidate_state && a.numbers == b.numbers,
            "无需额外真验的路径、方向或工作快照发生变化");
    if (label == "one_step") require(b.steps == 1 && b.status == "forced_candidate" && b.checks == 2,
        "原总步数截止必须触发完整真验");
    else if (label == "initial_only") require(b.status == "initial_rejected" && b.steps == 0,
        "只验首方向不得进入搜索");
    else if (label == "initial_pass") require(b.status == "accepted" && b.steps == 0 && b.kind == 0,
        "首方向达标必须直接返回");
    else require(b.steps == 2 && b.status == "accepted", "原权重关闭分支未完整执行");
  }
}

int main() {
  constexpr Case cases[] = {
    {"early_strict", true, true, 0.1, 96},
    {"early_forced", true, true, 1e-8, 96},
    {"false_trigger", true, true, 1e-8, 96, true},
    {"weights_off", false, true, 0.1, 96},
    {"forcing_off", false, false, 0.1, 96},
    {"one_step", true, true, 1e-8, 1},
    {"initial_only", true, true, 1e-8, 96, false, true},
    {"initial_pass", true, true, 1e-8, 96, false, false, true},
  };
  try { check_rotation(); }
  catch (const std::exception& error) {
    std::fprintf(stderr, "旋转测试失败，%s\n", error.what());
    return 1;
  }
  int runs = 0, stops = 0;
  std::printf("{\"trials\":[");
  for (bool maxima : {false, true}) for (const auto& entry : cases) {
    try {
      const auto a = execute<false>(entry, maxima, 0);
      const auto b = execute<true>(entry, maxima, 0);
      verify(entry, a, b);
      for (int i = 1; i <= b.budget_calls; ++i) {
        const auto interrupted = execute<true>(entry, maxima, i);
        require(interrupted.path == b.path.substr(0, interrupted.path.size()) &&
                interrupted.outcome == "budget" && interrupted.status == "exception" &&
                interrupted.budget_calls == i && interrupted.direction.empty(),
                "预算异常后的状态、回调前缀或候选泄漏");
        ++stops;
      }
      std::printf("%s{\"case\":\"%s\",\"maxima\":%s,\"status\":\"%s\",\"steps\":[%d,%d],"
          "\"checks\":[%d,%d],\"preconditioners\":[%d,%d],\"products\":[%d,%d],"
          "\"step_one_true_weighted_l2\":%.12g,\"step_one_true_weighted_inf\":%.12g,"
          "\"rejected_extra_kept_initial\":%s,\"budget_prefixes\":%d,\"callbacks\":\"%s\"}",
          runs ? "," : "", entry.name, maxima ? "true" : "false", b.status.c_str(),
          a.steps, b.steps, a.checks, b.checks, a.preconditioners, b.preconditioners, a.products, b.products,
          static_cast<double>(b.first_norm2), static_cast<double>(b.first_norminf), b.kept_initial ? "true" : "false",
          b.budget_calls, b.path.c_str());
      ++runs;
    } catch (const std::exception& error) {
      std::fprintf(stderr, "用例 %s，分块归约 %d，%s\n", entry.name, maxima, error.what());
      return 1;
    }
  }
  std::printf("],\"round\":275,\"passed\":true,\"cases\":%d,\"budget_prefixes\":%d,"
      "\"rotation_checks\":%d,\"helper_budget_prefixes\":%d}\n",
      runs, stops, rotation_checks, helper_interrupts);
}
