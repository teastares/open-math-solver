#include "solver/detail/cold_simplex.hpp"
#include "solver/detail/ipm_basis_projection.hpp"
#include "solver/detail/warm_cleanup.hpp"

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

namespace {
namespace cold = solver::detail::cold_simplex;
namespace warm = solver::detail::warm_cleanup;

constexpr double infinity = std::numeric_limits<double>::infinity();

auto deadline() { return warm::Clock::now() + std::chrono::seconds(30); }

void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

solver::Model equality_model(std::vector<double> costs, std::vector<double> rhs,
    std::vector<std::int64_t> starts, std::vector<std::int64_t> rows, std::vector<double> values) {
  solver::Model model;
  const std::size_t columns = costs.size();
  model.costs = std::move(costs);
  model.column_lower.assign(columns, 0);
  model.column_upper.assign(columns, infinity);
  model.kinds.assign(columns, solver::VariableKind::continuous);
  model.row_lower = rhs;
  model.row_upper = std::move(rhs);
  model.column_start = std::move(starts);
  model.row_index = std::move(rows);
  model.values = std::move(values);
  return model;
}

struct Fixture {
  solver::Model model;
  warm::cross::Prepared prepared;
  std::vector<warm::Index> variable_status, row_status;
  std::vector<double> seed;

  Fixture(solver::Model original, std::vector<warm::Index> basis)
      : model(std::move(original)), prepared(cold::prepare_structure(model, deadline())),
        variable_status(std::move(basis)), row_status(prepared.rhs.size(), IPX_nonbasic),
        seed(prepared.costs.size(), 0) {}

  warm::Input input() const { return {model, prepared, variable_status, row_status, seed}; }
};

Fixture two_columns(double first_cost, double second_cost) {
  return {equality_model({first_cost, second_cost}, {1}, {0, 1, 2}, {0, 0}, {1, 1}),
      {IPX_basic, IPX_nonbasic_lb}};
}

void require_no_search(const warm::Result& result) {
  const auto& s = result.stats;
  require(!s.feasibility_started && !s.dual_entered && s.steps_started == 0 && s.steps_completed == 0 &&
      s.pivots == 0 && s.bound_flips == 0 && s.refactors == 0 && s.pricing_passes == 0 &&
      s.dual_pricing_passes == 0 && s.ftran.started == 0 && s.btran.started == 0 &&
      s.update.started == 0 && !s.projection.enabled && s.projection.scan_started == 0,
      "给定基重构启动了可行化、单纯形搜索或行对偶投影");
}

void require_one_rebuild(const warm::Result& result) {
  const auto& s = result.stats;
  require(s.factor.completed == 1 && s.solve_n.completed == 1 && s.solve_t.completed == 1 &&
      s.rebuild_completed == 1 && s.initial_checks,
      "给定基必须完成一次分解及一组原始与转置回代");
}

void verify_optimal_basis() {
  const Fixture fixture = two_columns(1, 2);
  const auto result = warm::reconstruct(fixture.input(), deadline(), {}, {}, [] {});
  require_no_search(result);
  require_one_rebuild(result);
  require(result.status == warm::Status::accepted && result.x == std::vector<double>({1, 0}) &&
      result.y == std::vector<double>({1}) && result.verification &&
      result.verification->optimality.numerically_optimal && result.stats.verification_completed == 1 &&
      result.stats.dual_checks_completed == 1 && result.stats.initial_checks->nonbasic_dual_feasible,
      "给定最优基未交付解析原始解和转置回代的行对偶");
}

void verify_dual_rejection() {
  const Fixture fixture = two_columns(2, 1);
  const auto result = warm::reconstruct(fixture.input(), deadline(), {}, {}, [] {});
  require_no_search(result);
  require_one_rebuild(result);
  require(result.status == warm::Status::dual_infeasible && result.stats.initial_checks->primal_feasible &&
      result.stats.initial_checks->basis_dual_feasible && result.stats.initial_checks->nonbasic_dual_checked &&
      result.stats.initial_checks->nonbasic_dual_ratio > 1 && result.stats.verification_started == 0 &&
      result.x.empty() && result.y.empty(),
      "给定基的非基对偶资格失败时必须直接拒绝");
  const auto original = warm::run(fixture.input(), deadline());
  require(original.status == warm::Status::accepted && original.stats.pivots == 1 &&
      original.x == std::vector<double>({0, 1}), "原暖基入口未保留正常优化路径");
}

void verify_singular_basis() {
  const Fixture fixture{equality_model({0, 0}, {1, 1}, {0, 2, 4}, {0, 1, 0, 1}, {1, 1, 2, 2}),
      {IPX_basic, IPX_basic}};
  const auto result = warm::reconstruct(fixture.input(), deadline(), {}, {}, [] {});
  require_no_search(result);
  require(result.status == warm::Status::singular_basis && result.stats.factor.completed == 1 &&
      result.stats.solve_n.started == 0 && result.stats.solve_t.started == 0 &&
      result.stats.verification_started == 0 && result.x.empty() && result.y.empty(),
      "数值奇异的给定基必须在回代前拒绝");
}

void verify_equation_rejection() {
  if constexpr (std::numeric_limits<long double>::digits > std::numeric_limits<double>::digits) {
    const Fixture fixture{equality_model({0}, {1}, {0, 1}, {0}, {3}), {IPX_basic}};
    solver::Tolerances tolerances;
    tolerances.feasibility_absolute = 1e-20;
    tolerances.feasibility_relative = 0;
    const auto result = warm::reconstruct(fixture.input(), deadline(), tolerances, {}, [] {});
    require_no_search(result);
    require_one_rebuild(result);
    require(result.status == warm::Status::primal_infeasible && result.stats.initial_checks->equation_ratio > 1 &&
        result.stats.initial_checks->bound_ratio == 0 && result.stats.verification_started == 0 &&
        result.x.empty() && result.y.empty(), "宽精度重算发现方程残差后必须直接拒绝");
  }
}

void verify_original_model_rejection() {
  Fixture fixture = two_columns(1, 2);
  fixture.prepared.rhs[0] = 2;
  const auto result = warm::reconstruct(fixture.input(), deadline(), {}, {}, [] {});
  require_no_search(result);
  require_one_rebuild(result);
  require(result.status == warm::Status::rejected && result.stats.initial_checks->primal_feasible &&
      result.stats.initial_checks->nonbasic_dual_feasible && result.stats.verification_completed == 1 &&
      result.verification && !result.verification->primal.feasible && result.x.empty() && result.y.empty(),
      "通过准备坐标的重构仍须拒绝未通过原模型终验的方向");
}

void verify_stable_basis_from_signals() {
  const Fixture fixture = two_columns(1, 2);
  const std::vector<double> x{0.875, 0.125}, dual{0.875};
  solver::detail::ipm_basis_projection::State projection(fixture.model, false);
  solver::SolveOptions options;
  const auto observed = solver::verify_lp_solution(fixture.model, x, dual, options.tolerances,
      options.pdlp.optimality, projection.signals);
  require(projection.signals.complete && projection.signals.row_activity == std::vector<long double>{1} &&
      projection.signals.reduced_costs == std::vector<long double>{0.125L, 1.125L} &&
      !observed.optimality.numerically_optimal, "观察必须来自尚未达标的真实验算");
  const auto budget = [] {};
  require(!projection.observe(fixture.model, x, dual, options.pdlp.optimality, budget),
      "一个基签名不应立即启动试算");
  require(projection.observe(fixture.model, x, dual, options.pdlp.optimality, budget),
      "连续完整同签名应允许一次试算");
  projection.completed_iteration = std::chrono::seconds(2);
  const auto result = projection.project(fixture.model, deadline(), options, budget);
  require(result && result->status == warm::Status::accepted && result->x == std::vector<double>{1, 0} &&
      result->y == std::vector<double>{1}, "投影必须以确切原始与对偶解通过原终验");
  require_no_search(*result);
  require(!projection.observe(fixture.model, x, dual, options.pdlp.optimality, budget),
      "同一基签名不应重复投入重建费用");
}

std::size_t verify_budget_prefixes() {
  const Fixture fixture = two_columns(1, 2);
  std::size_t calls = 0;
  const auto complete = warm::reconstruct(fixture.input(), deadline(), {}, {}, [&] { ++calls; });
  require(complete.status == warm::Status::accepted && calls > 1, "预算测试必须先完整执行给定基重构");
  for (std::size_t cutoff = 1; cutoff <= calls; ++cutoff) {
    std::size_t visited = 0;
    const auto stopped = warm::reconstruct(fixture.input(), deadline(), {}, {}, [&] {
      if (++visited == cutoff) throw warm::Failure(warm::Status::time_limit, "测试预算已中断");
    });
    require_no_search(stopped);
    require(stopped.status == warm::Status::time_limit && stopped.message == "测试预算已中断" &&
        visited == cutoff && stopped.x.empty() && stopped.y.empty(),
        "预算中断时不得交付部分或已经验算的方向");
    if (cutoff == calls)
      require(stopped.stats.verification_completed == 1, "末次预算中断未覆盖终验后的交付边界");
  }
  return calls;
}

}  // 匿名命名空间

int main() {
  try {
    verify_optimal_basis();
    verify_stable_basis_from_signals();
    verify_dual_rejection();
    verify_singular_basis();
    verify_equation_rejection();
    verify_original_model_rejection();
    const auto prefixes = verify_budget_prefixes();
    std::cout << "通过给定基重构检查，验证预算前缀 " << prefixes << " 个。\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
