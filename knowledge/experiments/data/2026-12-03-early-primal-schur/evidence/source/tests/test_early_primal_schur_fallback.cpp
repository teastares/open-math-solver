#include "../src/ipm.cpp"

#include <bit>
#include <cstdint>
#include <iostream>

namespace {

namespace schur = solver::detail::small_primal_schur_live;

constexpr std::size_t retained_rows = 12;
constexpr std::size_t singleton_row = 6;
constexpr std::size_t full_rows = retained_rows + 1;

void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

solver::Model make_model() {
  const double infinity = std::numeric_limits<double>::infinity();
  solver::Model model;
  model.costs = {1.0, -2.0};
  model.column_lower.assign(2, -infinity);
  model.column_upper.assign(2, infinity);
  model.kinds.assign(2, solver::VariableKind::continuous);
  model.row_lower.assign(full_rows, 0.0);
  model.row_upper.assign(full_rows, 0.0);
  model.row_lower[singleton_row] = -infinity;
  model.row_upper[singleton_row] = 1.0;
  for (std::size_t col = 0; col < model.costs.size(); ++col) {
    for (std::size_t row = 0; row < full_rows; ++row) {
      if (col == 1 && row == singleton_row) continue;
      model.row_index.push_back(static_cast<std::int64_t>(row));
      const double value = col == 0 ? 1.0 : row % 2 == 0 ? -0.5 : 1.5;
      model.values.push_back(value);
    }
    model.column_start.push_back(static_cast<std::int64_t>(model.values.size()));
  }
  return model;
}

solver::SolveOptions options() {
  solver::SolveOptions result;
  result.backend = "ipm";
  result.threads = 1;
  result.time_limit = 30;
  result.ipm.method = "homogeneous";
  result.ipm.linear_solver = "normal_cholmod_aat";
  result.ipm.linear_accuracy = "homogeneous_repair";
  result.ipm.eliminate_singletons = true;
  result.ipm.equilibrate_kkt = true;
  result.ipm.scaling_passes = 0;
  result.ipm.objective_scaling = false;
  result.ipm.presolve_singleton_rows = false;
  result.ipm.eliminate_presolved_fixed_variables = false;
  result.ipm.small_primal_schur = false;
  result.ipm.leaf_normal_elimination = false;
  result.ipm.factor_reuse = false;
  return result;
}

void require_same_direction(const std::vector<double>& actual, const std::vector<double>& expected) {
  require(actual.size() == expected.size(), "正规方程方向的完整坐标数不同");
  for (std::size_t i = 0; i < actual.size(); ++i) {
    require(std::bit_cast<std::uint64_t>(actual[i]) == std::bit_cast<std::uint64_t>(expected[i]),
        "惰性与即时构造的正规方程方向必须逐位一致");
  }
}

void require_residual(const solver::ConeModel& cone, const solver::KktFactor& factor,
    const std::vector<double>& solution, const std::vector<double>& rhs) {
  require(solution.size() == rhs.size(), "回代必须返回完整 KKT 方向");
  const auto n = cone.costs.size();
  std::vector<long double> product(rhs.size(), 0.0L);
  for (std::size_t col = 0; col < n; ++col) {
    product[col] = static_cast<long double>(factor.nominal_primal_regularization()) * solution[col];
    for (auto k = cone.starts[col]; k < cone.starts[col + 1]; ++k) {
      const auto at = static_cast<std::size_t>(k);
      const auto row = static_cast<std::size_t>(cone.rows[at]);
      const long double coefficient = cone.values[at];
      product[col] += coefficient * solution[n + row];
      product[n + row] += coefficient * solution[col];
    }
  }
  const auto diagonal = factor.v93_regularized_h();
  for (std::size_t row = 0; row < cone.rhs.size(); ++row) {
    product[n + row] -= static_cast<long double>(diagonal[row]) * solution[n + row];
  }
  for (std::size_t i = 0; i < rhs.size(); ++i) {
    const auto expected = static_cast<long double>(rhs[i]);
    require(std::abs(product[i] - expected) <= 2e-8L * std::max(1.0L, std::abs(expected)),
        "回代方向未通过原坐标名义 KKT 残差核验");
  }
}

void run() {
  const auto original = make_model();
  const auto policy = options();
  const auto start = solver::Clock::now();
  const auto cone = solver::canonicalize(original, policy, start);
  require(cone.costs.size() == 2 && cone.rhs.size() == full_rows,
      "夹具必须保留两列和全部行供 KKT 构造");
  auto reference_report = solver::detail::ipm_presolve::make_shell(original);
  solver::KktFactor reference(cone, policy, start, reference_report);
  require(reference_report.ipm_factor_backend == "normal_cholmod_aat" &&
      reference_report.ipm_kkt_dimension == retained_rows &&
      reference_report.ipm_eliminated_singletons == 1 &&
      reference_report.ipm_structural_fallbacks == 0,
      "即时正规方程必须正常建立并且恰好消去一行");

  schur::Scope candidate_scope(true, false);
  const auto& log = *schur::active;
  auto candidate_report = solver::detail::ipm_presolve::make_shell(original);
  solver::KktFactor candidate(cone, policy, start, candidate_report);
  require(candidate.partial_active() && !candidate.leaf_active() &&
      candidate_report.ipm_factor_backend == "early_primal_schur" &&
      candidate_report.ipm_kkt_dimension == 2 && candidate_report.ipm_eliminated_singletons == 1 &&
      candidate_report.ipm_structural_fallbacks == 0,
      "对偶配对更多的结构必须在正规方程预算允许时也能提前进入小型 Schur");
  require(log.eligible == 1 && log.full_attempted == 0,
      "提前选路后只安装小型因子");

  constexpr int level = 7;
  std::vector<double> h(full_rows), rhs(full_rows + cone.costs.size());
  for (std::size_t i = 0; i < h.size(); ++i) h[i] = 0.25 + 0.125 * i;
  for (std::size_t i = 0; i < rhs.size(); ++i) rhs[i] = i % 2 == 0 ? -0.125 * (i + 1) : 0.25 * (i + 1);
  candidate.factor(h, policy, start, candidate_report, level);
  require(candidate.partial_active() && log.factors == 1 && log.factors_succeeded == 1 &&
      candidate_report.ipm_factorizations == 1,
      "小型分解必须成功，且只实际支付一次分解");
  const auto primal_regularization = candidate.nominal_primal_regularization();
  const auto dual_regularization = candidate.nominal_dual_regularization();
  const auto reduced = candidate.solve_homogeneous_direct(rhs, policy, start, candidate_report, false);
  require_residual(cone, candidate, reduced, rhs);

  // 模拟完整方向拒绝，直接进入实际使用的同级恢复入口。
  require(candidate.restore_full_same_level(policy, start, candidate_report),
      "提前选中的小型 Schur 必须能惰性构造并分解全量正规方程");
  require(!candidate.partial_active() && candidate.regularization_level() == level &&
      candidate.nominal_primal_regularization() == primal_regularization &&
      candidate.nominal_dual_regularization() == dual_regularization,
      "惰性恢复时必须保持原正则级别及实际正则参数");
  require(candidate_report.ipm_factor_backend == "normal_cholmod_aat" &&
      candidate_report.ipm_kkt_dimension == retained_rows &&
      candidate_report.ipm_structural_fallbacks == 0 && candidate_report.ipm_factorizations == 2 &&
      log.full_attempted == 1 && log.full_succeeded == 1,
      "惰性恢复只能实付一次正规方程分解且不能冒计结构回退");

  reference.factor(h, policy, start, reference_report, level);
  const auto restored = candidate.solve_homogeneous_direct(rhs, policy, start, candidate_report, false);
  require_residual(cone, candidate, restored, rhs);
  require_same_direction(restored, reference.solve_homogeneous_direct(rhs, policy, start, reference_report, false));
  for (std::size_t i = 0; i < rhs.size(); ++i) {
    require(std::abs(reduced[i] - restored[i]) <= 2e-8 * std::max(1.0, std::abs(restored[i])),
        "两种消元方向必须在误差内一致");
  }
  require(candidate_report.ipm_factor_nonzeros == reference_report.ipm_factor_nonzeros,
      "恢复因子和即时正规方程的因子槽数必须一致");

  require(!candidate.restore_full_same_level(policy, start, candidate_report),
      "惰性恢复完成后不能再次进入小型候选");
  h[singleton_row] *= 2.0;
  rhs[cone.costs.size() + singleton_row] *= -2.0;
  candidate.factor(h, policy, start, candidate_report, level);
  reference.factor(h, policy, start, reference_report, level);
  const auto next = candidate.solve_homogeneous_direct(rhs, policy, start, candidate_report, false);
  require_residual(cone, candidate, next, rhs);
  require_same_direction(next, reference.solve_homogeneous_direct(rhs, policy, start, reference_report, false));
  require(!candidate.partial_active() && candidate_report.ipm_factorizations == 3 &&
      candidate_report.ipm_factor_backend == "normal_cholmod_aat" &&
      log.factors == 1 && log.full_attempted == 1,
      "后续世代必须沿用已恢复的正规方程路径");
}

}  // 匿名命名空间

int main() {
  try {
    run();
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
  return 0;
}
