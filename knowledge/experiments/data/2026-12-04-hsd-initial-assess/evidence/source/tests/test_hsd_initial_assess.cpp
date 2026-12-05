#include "../src/ipm.cpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <span>
#include <stdexcept>
#include <string_view>
#include <tuple>
#include <utility>
#include <variant>
#include <vector>

namespace {
namespace hsd = solver::detail;
namespace coupled = hsd::ipm_coupled;
namespace profile = hsd::ipm_profile;
using Narrow = std::vector<double>;
using Wide = std::vector<long double>;
using Answer = std::variant<Narrow, Wide>;

constexpr double tolerance = 0x1p-30;
constexpr std::array<double, 5> tolerances{tolerance, tolerance, tolerance, tolerance, tolerance};

struct Fixture {
  std::vector<std::int64_t> starts, rows;
  Narrow values, costs, bounds, slack, dual;
  std::vector<bool> inequality;
  double tau = 1, kappa = 1;

  auto scaling() const {
    return hsd::make_ipm_homogeneous_scaling(costs.size(), inequality, slack, dual, tau, kappa);
  }

  template<class Scalar, bool InitialTruth = std::is_same_v<Scalar, long double>>
  void product(const hsd::IpmHomogeneousScaling& diagonal, std::span<const Scalar> direction, Wide& image,
      const coupled::Budget& check = {}) const {
    solver::v94_hsd_product<Scalar, InitialTruth>(diagonal, starts, rows, values, costs, bounds,
        slack, dual, tau, kappa, direction, image, check);
  }
};

struct Calls {
  int initial = 0, column = 0, wide = 0;
};

void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

template<class A, class B>
bool same_coordinates(const A& left, const B& right) {
  return std::ranges::equal(left, right, [](auto a, auto b) {
    return static_cast<long double>(a) == static_cast<long double>(b) && std::signbit(a) == std::signbit(b);
  });
}

auto work_values(const coupled::Work& w) {
  return std::tuple{w.dimension, w.window, w.preconditioner_started, w.preconditioner_completed,
      w.products_started, w.products_completed, w.krylov_started, w.krylov_completed, w.cycles_started,
      w.true_checks_started, w.true_checks_completed, std::string_view(w.status), w.initial_measure,
      w.final_measure, w.block_measures, w.tolerances, w.initial_forcing_checks, w.initial_forcing_returns,
      w.candidate_forcing_checks, w.candidate_forcing_returns};
}

bool same_work(const coupled::Work& left, const coupled::Work& right) {
  if (work_values(left) != work_values(right) ||
      left.initial_forcing.has_value() != right.initial_forcing.has_value())
    return false;
  if (!left.initial_forcing) return true;
  const auto& a = *left.initial_forcing;
  const auto& b = *right.initial_forcing;
  return a.rhs_norms == b.rhs_norms && a.defect_norms == b.defect_norms &&
      a.measure == b.measure && std::string_view(a.decision) == b.decision;
}

Answer run(const Fixture& fixture, const Narrow& rhs, const coupled::Preconditioner& precondition,
    coupled::Work& work, Calls& calls, bool defer, const coupled::Budget& check = {}) {
  const auto diagonal = fixture.scaling();
  const coupled::Layout layout{diagonal.layout.columns, diagonal.layout.rows, diagonal.layout.inequality_rows.size()};
  const coupled::InitialForcing forcing{{5, 5, 5}};
  const auto column = [&](std::span<const double> x, Wide& image) {
    ++calls.column;
    fixture.product(diagonal, x, image, check);
  };
  const auto truth = [&](std::span<const long double> x, Wide& image) {
    ++calls.wide;
    fixture.product(diagonal, x, image, check);
  };
  const auto initial_truth = [&](std::span<const double> x, Wide& image) {
    ++calls.initial;
    fixture.product<double, true>(diagonal, x, image, check);
  };
  if (defer)
    return coupled::solve<true>(layout, rhs, tolerances, precondition, column, truth, work, check,
        &forcing, false, false, false, false, coupled::max_window * coupled::max_cycles, true, initial_truth);
  return coupled::solve(layout, rhs, tolerances, precondition, column, truth, work, check, &forcing);
}

void verify_narrow_delivery(const Fixture& fixture, Narrow narrow, Wide wide) {
  const auto diagonal = fixture.scaling();
  std::size_t narrow_checks = 0, wide_checks = 0;
  const auto from_narrow = solver::v94_deliver_direction(diagonal, std::move(narrow), [&] { ++narrow_checks; });
  const auto from_wide = solver::v94_deliver_direction(diagonal, std::move(wide), [&] { ++wide_checks; });
  require(narrow_checks > 0 && narrow_checks == wide_checks && from_narrow.v94_wide && from_wide.v94_wide,
      "窄方向交付未保留宽方向或预算检查");
  const auto& a = *from_narrow.v94_wide;
  const auto& b = *from_wide.v94_wide;
  require(same_coordinates(a.x, b.x) && same_coordinates(a.z, b.z) && same_coordinates(a.s, b.s) &&
      same_coordinates(std::array{a.tau, a.kappa}, std::array{b.tau, b.kappa}) &&
      a.s.size() == 3 && a.x.size() == 1 && a.s[1] == 0 && a.s[2] == 0 &&
      std::signbit(a.s[0]) && std::signbit(a.x[0]),
      "交付映射改变坐标、自由等式行或零符号");
}

void verify_initial_acceptance() {
  const Fixture fixture{{0, 2}, {0, 1}, {1, 1}, {-1}, {2, 3, 0}, {4, 0, 0}, {1, -3, 0},
      {true, false, false}, 2, 8};
  const Narrow direction{-0.0, 2, -3, -0.0, -0.0, 1, -4};
  const Wide promoted(direction.begin(), direction.end());
  const Narrow physical{-2, -2, -3, -0.0, -4.5, 4, 0};
  const auto diagonal = fixture.scaling();
  Wide narrow_image, wide_image, column_image;
  {
    profile::Report report(true);
    fixture.product<double, true>(diagonal, std::span(direction), narrow_image);
    fixture.product(diagonal, std::span(promoted), wide_image);
    fixture.product(diagonal, std::span(direction), column_image);
    const auto& entries = report.stats.entries;
    require(entries[static_cast<std::size_t>(profile::Stage::hsd_true_product)].completed == 2 &&
        entries[static_cast<std::size_t>(profile::Stage::hsd_column_product)].completed == 1,
        "首次 double 真验必须计入真验阶段，列乘积保留原阶段");
  }
  require(same_coordinates(narrow_image, physical) && same_coordinates(wide_image, physical) &&
      same_coordinates(column_image, physical), "真实五块乘积改变了解析值或有符号零");

  const auto precondition = [&](std::span<const double>, bool refinement) {
    require(!refinement, "首次严格或 forcing 验收前不应执行 Arnoldi");
    return direction;
  };
  for (const bool forced : {false, true}) {
    Narrow rhs = physical;
    if (forced) rhs[0] += 0.0625;
    coupled::Work expected, observed;
    Calls baseline_calls, candidate_calls;
    const auto baseline = run(fixture, rhs, precondition, expected, baseline_calls, false);
    const auto candidate = run(fixture, rhs, precondition, observed, candidate_calls, true);
    require(std::holds_alternative<Narrow>(candidate) && same_work(expected, observed) &&
        same_coordinates(std::get<Narrow>(candidate), direction) &&
        same_coordinates(std::get<Wide>(baseline), direction), "首次验收未返回相同的窄物理方向");
    require(std::string_view(observed.status) == (forced ? "forced_initial" : "accepted") &&
        observed.true_checks_completed == 1 && observed.products_completed == 1 &&
        candidate_calls.initial == 1 && candidate_calls.wide == 0 && candidate_calls.column == 0 &&
        baseline_calls.initial == 0 && baseline_calls.wide == 1 && baseline_calls.column == 0,
        "首次严格或 forcing 验收的真验角色与工作计数错误");
    verify_narrow_delivery(fixture, std::get<Narrow>(candidate), std::get<Wide>(baseline));
  }
}

void verify_krylov_fallback() {
  const Fixture scalar{{0}, {}, {}, {}, {}, {}, {}, {}};
  const Narrow rhs{0, 1};
  // 标量系统的两个方程分别为 dk 和 dt + dk。
  const auto precondition = [](std::span<const double> input, bool refinement) -> Narrow {
    if (refinement) return {input[1] - input[0], input[0]};
    return {0, 0};
  };
  coupled::Work expected, observed;
  Calls baseline_calls, candidate_calls;
  const auto baseline = run(scalar, rhs, precondition, expected, baseline_calls, false);
  const auto candidate = run(scalar, rhs, precondition, observed, candidate_calls, true);
  require(std::holds_alternative<Wide>(candidate) && same_work(expected, observed) &&
      same_coordinates(std::get<Wide>(baseline), std::get<Wide>(candidate)) &&
      same_coordinates(std::get<Wide>(candidate), Wide{1, 0}),
      "首次真验拒绝后，宽精度回退必须交付相同的方向");
  require(std::string_view(observed.status) == "accepted" && observed.krylov_completed == 1 &&
      observed.preconditioner_completed == 2 && observed.true_checks_completed == 2 &&
      observed.products_completed == 3 && candidate_calls.initial == 1 && candidate_calls.wide == 1 &&
      candidate_calls.column == 1 && baseline_calls.initial == 0 && baseline_calls.wide == 2 &&
      baseline_calls.column == 1, "FGMRES 的列乘积或后续宽真验角色错误");
}

struct BudgetStop {
  std::size_t cutoff;
};

std::size_t verify_atomic_first_snapshots() {
  const std::size_t n = coupled::budget_batch - 1;
  const Fixture empty{std::vector<std::int64_t>(n + 1, 0), {}, {}, Narrow(n, 0), {}, {}, {}, {}};
  const Narrow rhs(n + 2, 0);
  const auto precondition = [&](std::span<const double>, bool) { return rhs; };
  hsd::ipm_coupled_state::Log log;
  log.enabled = true;
  const hsd::ipm_coupled_state::Scope scope(&log);
  std::size_t total = 0;
  for (const bool defer : {false, true}) {
    coupled::Work nominal;
    Calls nominal_calls;
    std::vector<coupled::Work> snapshots;
    run(empty, rhs, precondition, nominal, nominal_calls, defer, [&] { snapshots.push_back(nominal); });
    require(nominal.true_checks_completed == 1 && snapshots.size() > 16 &&
        std::ranges::any_of(snapshots, [](const coupled::Work& stage) {
          return stage.products_completed == 1 && stage.true_checks_completed == 0;
        }) && snapshots.back().initial_measure.has_value(),
        "预算夹具未覆盖首次真验前、真验中和首次快照后");
    for (std::size_t cutoff = 1; cutoff <= snapshots.size(); ++cutoff) {
      coupled::Work observed;
      Calls calls;
      std::size_t checks = 0;
      bool stopped = false;
      try {
        run(empty, rhs, precondition, observed, calls, defer, [&] {
          require(checks < snapshots.size() && same_work(observed, snapshots[checks]), "预算中断前的工作状态与正常前缀不符");
          if (++checks == cutoff) throw BudgetStop{checks};
        });
      } catch (const BudgetStop& stop) {
        stopped = true;
        require(stop.cutoff == cutoff && checks == cutoff, "预算异常未原样退出");
      }
      const bool published = observed.true_checks_completed != 0;
      require(stopped && std::string_view(observed.status) == "exception" &&
          observed.initial_measure.has_value() == published && observed.final_measure.has_value() == published &&
          observed.initial_forcing && observed.initial_forcing->defect_norms.has_value() == published &&
          observed.krylov_started == 0, "首次快照在预算中断后发生部分提交");
    }
    total += snapshots.size();
  }
  return total;
}

}  // 匿名命名空间

int main() {
  if (!coupled::wide_supported) return 77;
  try {
    verify_initial_acceptance();
    verify_krylov_fallback();
    const auto prefixes = verify_atomic_first_snapshots();
    std::cout << "通过齐次 Newton 首次真验检查，验证预算前缀 " << prefixes << " 个。\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
