#include "E:/Documents/codes/solver/src/ipm.cpp"

#include <iomanip>
#include <iostream>

namespace {
constexpr int epochs = 4;
constexpr int right_hand_sides = 3;
constexpr int pairs = 9;
constexpr double residual_limit = 1e-11;
constexpr double forward_limit = 1e-10;

struct Fixture {
  solver::ConeModel cone;
  std::array<std::vector<double>, epochs> diagonals;
  std::array<std::array<std::vector<double>, right_hand_sides>, epochs> rhs, points;
  std::array<std::vector<double>, epochs> regularized;
  std::vector<long double> row_mass, column_mass;
  std::size_t width;
  bool hub;

  Fixture(std::size_t size, bool has_hub) : width(size), hub(has_hub) {
    const auto n = size + 1, m = size + n;
    cone.costs.assign(n, 0);
    cone.rhs.assign(m, 0);
    cone.barrier_rows = m;
    cone.inequality.assign(m, true);
    cone.starts.push_back(0);
    row_mass.assign(m, 0);
    column_mass.assign(n, 0);
    for (std::size_t column = 0; column < n; ++column) {
      if (hub && column == 0) {
        for (std::size_t i = 0; i < size; ++i) put(column, i, 1.0 / size);
      } else if (column > 0) {
        const auto i = column - 1;
        put(column, i, 1);
        if (!hub) put(column, (i + 1) % size, 0.25);
      }
      put(column, size + column, 1);
      cone.starts.push_back(static_cast<solver::Index>(cone.values.size()));
    }
    const auto offsets = solver::detail::ipm_regularization_pair(0, false);
    for (std::size_t epoch = 0; epoch < epochs; ++epoch) {
      for (std::size_t row = 0; row < m; ++row) {
        const double h = 1.0 + static_cast<double>((row + epoch) % 4) / 8 - offsets[1];
        diagonals[epoch].push_back(h);
        regularized[epoch].push_back(static_cast<double>(static_cast<long double>(h) + offsets[1]));
      }
      for (std::size_t role = 0; role < right_hand_sides; ++role) {
        auto& point = points[epoch][role];
        for (std::size_t i = 0; i < n + m; ++i) {
          const auto value = static_cast<int>((3 * i + 5 * role + 7 * epoch) % 17) - 8;
          point.push_back(value / 8.0);
        }
        const auto product = multiply(epoch, point);
        rhs[epoch][role].assign(product.begin(), product.end());
      }
    }
  }

  void put(std::size_t column, std::size_t row, double value) {
    cone.rows.push_back(static_cast<solver::Index>(row));
    cone.values.push_back(value);
    column_mass[column] += std::abs(value);
    row_mass[row] += std::abs(value);
  }

  std::vector<long double> multiply(std::size_t epoch, const std::vector<double>& x) const {
    const auto n = cone.costs.size(), m = cone.rhs.size();
    const double r = solver::detail::ipm_regularization_pair(0, false)[0];
    std::vector<long double> result(n + m);
    for (std::size_t i = 0; i < m; ++i)
      result[n + i] = -static_cast<long double>(regularized[epoch][i]) * x[n + i];
    for (std::size_t column = 0; column < n; ++column) {
      result[column] = static_cast<long double>(r) * x[column];
      for (auto k = cone.starts[column]; k < cone.starts[column + 1]; ++k) {
        const auto row = static_cast<std::size_t>(cone.rows[k]);
        result[column] += static_cast<long double>(cone.values[k]) * x[n + row];
        result[n + row] += static_cast<long double>(cone.values[k]) * x[column];
      }
    }
    return result;
  }

  std::array<double, 2> errors(std::size_t epoch, std::size_t role, const std::vector<double>& answer) const {
    auto product = multiply(epoch, answer);
    long double forward = 0, residual = 0, rhs_norm = 0, answer_norm = 0;
    long double matrix_norm = *std::max_element(column_mass.begin(), column_mass.end()) +
        solver::detail::ipm_regularization_pair(0, false)[0];
    for (std::size_t i = 0; i < row_mass.size(); ++i)
      matrix_norm = std::max(matrix_norm, row_mass[i] + regularized[epoch][i]);
    for (std::size_t i = 0; i < answer.size(); ++i) {
      if (!std::isfinite(answer[i])) throw std::runtime_error("方向出现非有限值");
      forward = std::max(forward, std::abs(static_cast<long double>(answer[i]) - points[epoch][role][i]));
      residual = std::max(residual, std::abs(product[i] - rhs[epoch][role][i]));
      rhs_norm = std::max(rhs_norm, std::abs(static_cast<long double>(rhs[epoch][role][i])));
      answer_norm = std::max(answer_norm, std::abs(static_cast<long double>(answer[i])));
    }
    return {static_cast<double>(residual / (matrix_norm * answer_norm + rhs_norm)), static_cast<double>(forward)};
  }
};

using Clock = std::chrono::steady_clock;
double seconds(Clock::time_point start) {
  return std::chrono::duration<double>(Clock::now() - start).count();
}

bool measure(const Fixture& fixture, const std::string& backend, int pair, int position) {
  solver::SolveOptions options;
  options.time_limit = 5;
  options.ipm.method = "homogeneous";
  options.ipm.linear_accuracy = "homogeneous_repair";
  options.ipm.eliminate_singletons = true;
  options.ipm.equilibrate_kkt = true;
  options.ipm.linear_solver = backend;
  solver::detail::ipm_coupled_state::Log log;
  log.enabled = true;
  solver::detail::ipm_coupled_state::Scope scope(&log);
  auto result = solver::detail::ipm_presolve::make_shell(solver::Model{});
  std::array<std::array<std::vector<double>, right_hand_sides>, epochs> answers;
  double setup = 0, factors = 0, solves = 0, destruction = 0, residual = 0, forward = 0;
  const auto start = Clock::now();
  double total = 0;
  const char* error = "none";
  try {
    auto factor = std::make_unique<solver::KktFactor>(fixture.cone, options, start, result);
    setup = seconds(start);
    for (std::size_t epoch = 0; epoch < epochs; ++epoch) {
      auto stage = Clock::now();
      factor->factor(fixture.diagonals[epoch], options, start, result);
      factors += seconds(stage);
      if (factor->regularization_level() != 0) throw std::runtime_error("试件触发了额外正则级别");
      stage = Clock::now();
      for (std::size_t role = 0; role < right_hand_sides; ++role)
        answers[epoch][role] = factor->solve_homogeneous_direct(fixture.rhs[epoch][role], options, start, result, role == 0);
      solves += seconds(stage);
    }
    const auto stage = Clock::now();
    factor.reset();
    destruction = seconds(stage);
    total = seconds(start);
    if (result.ipm_factor_backend != backend || *result.ipm_structural_fallbacks != 0 ||
        *result.ipm_factorizations != epochs || *result.ipm_regularized_pivots != 0 ||
        *result.ipm_eliminated_singletons != static_cast<solver::Index>(fixture.cone.costs.size()))
      throw std::runtime_error("实际后端、消元或分解账本不符");
    for (std::size_t epoch = 0; epoch < epochs; ++epoch) {
      for (std::size_t role = 0; role < right_hand_sides; ++role) {
        if (answers[epoch][role].size() != fixture.points[epoch][role].size())
          throw std::runtime_error("方向维度不符");
        const auto errors = fixture.errors(epoch, role, answers[epoch][role]);
        residual = std::max(residual, errors[0]);
        forward = std::max(forward, errors[1]);
      }
    }
    if (residual > residual_limit || forward > forward_limit) error = "quality";
  } catch (const solver::BudgetExpired&) {
    error = "budget";
  } catch (const std::exception& detail) {
    std::cerr << detail.what() << '\n';
    error = "exception";
  }
  if (total == 0) total = seconds(start);
  const bool passed = std::string_view(error) == "none";
  std::cout << "{\"structure\":\"" << (fixture.hub ? "hub" : "ring") << "\",\"m\":" << fixture.width
      << ",\"pair\":" << pair << ",\"position\":" << position << ",\"backend\":\"" << backend
      << "\",\"passed\":" << (passed ? "true" : "false") << ",\"error\":\"" << error
      << "\",\"setup\":" << setup << ",\"factor\":" << factors << ",\"solve\":" << solves
      << ",\"destruction\":" << destruction << ",\"total\":" << total
      << ",\"max_residual\":" << residual << ",\"max_forward\":" << forward
      << ",\"factorizations\":" << result.ipm_factorizations.value_or(0)
      << ",\"factor_nonzeros\":" << result.ipm_factor_nonzeros.value_or(0)
      << ",\"factor_dimension\":" << result.ipm_kkt_dimension.value_or(0) << "}\n";
  return passed;
}
}  // 匿名命名空间

int main() {
  std::cout << std::setprecision(17);
  const std::array<std::string, 2> backends{"normal_cholmod_aat", "factorhighs"};
  int failures = 0;
  for (bool hub : {false, true}) {
    for (std::size_t size : {64, 256, 1024, 2048}) {
      const Fixture fixture(size, hub);
      for (int pair = 0; pair < pairs; ++pair) {
        for (int position = 0; position < 2; ++position) {
          const auto& backend = backends[(pair + position) % 2];
          if (!measure(fixture, backend, pair, position)) ++failures;
        }
      }
    }
  }
  return failures > 0 ? 1 : 0;
}
