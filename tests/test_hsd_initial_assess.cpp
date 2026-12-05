#include "../src/ipm.cpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <limits>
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

void verify_narrow_delivery(const Fixture& fixture, Narrow narrow, Wide wide, bool forced) {
  const auto diagonal = fixture.scaling();
  std::size_t narrow_checks = 0, wide_checks = 0;
  const auto from_narrow = solver::v94_deliver_direction(diagonal, narrow, [&] { ++narrow_checks; });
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

  const auto* address = narrow.data();
  const auto exact = narrow;
  solver::SolveResult result;
  result.ipm_homogeneous_scaled_inexact_returns = 0;
  std::size_t packed_checks = 0;
  const auto packed = solver::v100_deliver_direction(diagonal, Answer{std::move(narrow)}, forced,
      result, [&] { ++packed_checks; });
  require(packed.has_v94_direction() && packed.v94_packed && !packed.v94_wide &&
      packed.v94_packed->values.data() == address && same_coordinates(packed.v94_packed->values, exact) &&
      packed.point.x.empty() && packed.point.s.empty() && packed.point.z.empty() &&
      packed_checks == narrow_checks && result.ipm_homogeneous_scaled_inexact_returns == (forced ? 1 : 0),
      "首次通过的方向未转移原存储，或改变最终预算与计数");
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
    verify_narrow_delivery(fixture, std::get<Narrow>(candidate), std::get<Wide>(baseline), forced);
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
  solver::SolveResult result;
  const auto delivered = solver::v100_deliver_direction(scalar.scaling(), candidate, false, result);
  require(delivered.v94_wide && !delivered.v94_packed &&
      delivered.v94_wide->tau == 1 && delivered.v94_wide->kappa == 0,
      "后续宽真验通过的 FGMRES 方向未走原宽方向交付");
}

struct BudgetStop {
  std::size_t cutoff;
};

std::size_t verify_packed_consumers() {
  constexpr std::size_t n = 4097, m = 4101;
  solver::ConeModel model;
  model.inequality.assign(m, true);
  for (const auto row : {0, 4, 4095, 4100}) model.inequality[row] = false;
  model.barrier_rows = m - 4;
  solver::Point point{Narrow(n, 0), Narrow(m, 1), Narrow(m, 1)};
  point.s[4095] = -0.0;
  point.s[1] = point.z[1] = 0x1p600;
  const auto scaling = hsd::make_ipm_homogeneous_scaling(n, model.inequality, point.s, point.z, 2, 3);
  Narrow raw(scaling.dimension(), 0);
  raw[n - 1] = -0.0;
  raw[n + 1] = 0x1p600;
  raw[n + 2] = 1.0 - 0x1p-27;
  raw[n + 4096] = -0.25;
  raw[n + m] = -0x1p600;
  raw[n + m + 1] = -(1.0 + 0x1p-27);
  raw[n + m + model.barrier_rows - 1] = -0.0;
  raw[raw.size() - 2] = -0.25;
  raw.back() = 0.5;

  const auto deliver = [&](const Narrow& data, bool pack, const coupled::Budget& budget) {
    if (pack) return solver::v94_deliver_packed_direction(scaling, data, budget);
    return solver::v94_deliver_direction(scaling, data, budget);
  };
  std::size_t packing_checks = 0, legacy_packing_checks = 0;
  const auto packed = deliver(raw, true, [&] { ++packing_checks; });
  const auto wide = deliver(raw, false, [&] { ++legacy_packing_checks; });
  require(packing_checks == 8 && packing_checks == legacy_packing_checks &&
      packed.v94_packed && !packed.v94_wide && wide.v94_wide,
      "跨 4096 坐标的原方向交付回调序列不符");

  solver::SolveOptions options;
  const auto start = solver::Clock::now();
  const auto expected_step = solver::homogeneous_step(model, point, 2, 3, wide, options, start);
  const auto observed_step = solver::homogeneous_step(model, point, 2, 3, packed, options, start);
  require(observed_step == expected_step && observed_step < 1,
      "紧凑方向改变锥边界步长");

  const auto corrector = [&](const solver::HomogeneousDirection& direction, Narrow& h, const coupled::Budget& budget) {
    return solver::v94_corrector_rhs(model, point, 2, 3, direction, 0, 1, h, budget);
  };
  std::size_t rhs_checks = 0, legacy_rhs_checks = 0;
  Narrow observed(m, -7), expected(m, -7);
  const auto h_tau = corrector(packed, observed, [&] { ++rhs_checks; });
  const auto legacy_h_tau = corrector(wide, expected, [&] { ++legacy_rhs_checks; });
  require(rhs_checks == 4 && rhs_checks == legacy_rhs_checks && same_coordinates(observed, expected) &&
      h_tau == legacy_h_tau && observed[0] == -7 && observed[1] == 0.0 && observed[2] == -0x1p-54 &&
      observed[4095] == -7,
      "校正改变长精度乘法、紧凑行位置或等式行写入");

  const auto update = [&](const solver::HomogeneousDirection& direction, double step, const coupled::Budget& budget) {
    return solver::v94_update_point(model, point, 2, 3, direction, step, budget);
  };
  const auto same_point = [&](const solver::V94UpdatedPoint& a, const solver::V94UpdatedPoint& b) {
    return same_coordinates(a.point.x, b.point.x) && same_coordinates(a.point.s, b.point.s) &&
        same_coordinates(a.point.z, b.point.z) &&
        same_coordinates(std::array{a.tau, a.kappa}, std::array{b.tau, b.kappa});
  };
  std::size_t update_checks = 0, legacy_update_checks = 0;
  const auto actual_point = update(packed, 0.25, [&] { ++update_checks; });
  const auto legacy_point = update(wide, 0.25, [&] { ++legacy_update_checks; });
  require(update_checks == 6 && update_checks == legacy_update_checks &&
      same_point(actual_point, legacy_point) && actual_point.point.s[4095] == 0 &&
      !std::signbit(actual_point.point.s[4095]), "宽精度点更新或等式松弛正零改变");
  const auto zero_point = update(packed, -0.0, {});
  require(same_point(zero_point, update(wide, -0.0, {})) && zero_point.point.s[4095] == 0 &&
      std::signbit(zero_point.point.s[4095]), "等式松弛的带符号零算术改变");

  const auto interrupted = [&](auto&& action, std::size_t cutoff) {
    std::size_t checks = 0;
    try {
      action([&] {
        if (++checks == cutoff) throw BudgetStop{checks};
      });
    } catch (const BudgetStop& stop) {
      require(stop.cutoff == cutoff && checks == cutoff, "方向消费预算异常未原样传播");
      return;
    }
    throw std::runtime_error("未在指定预算回调中断方向消费");
  };
  for (std::size_t cutoff = 1; cutoff <= packing_checks; ++cutoff) {
    solver::SolveResult result;
    result.ipm_homogeneous_scaled_inexact_returns = 0;
    solver::HomogeneousDirection pending;
    interrupted([&](const auto& budget) {
      pending = solver::v100_deliver_direction(scaling, Answer{raw}, true, result, budget);
    }, cutoff);
    require(!pending.has_v94_direction() && result.ipm_homogeneous_scaled_inexact_returns == 0,
        "预算中断交付后保留了部分方向或计数");
  }
  for (std::size_t cutoff = 1; cutoff <= rhs_checks; ++cutoff) {
    Narrow a(m, -7), b(m, -7);
    interrupted([&](const auto& budget) { corrector(wide, a, budget); }, cutoff);
    interrupted([&](const auto& budget) { corrector(packed, b, budget); }, cutoff);
    require(same_coordinates(a, b), "预算中断改变校正右端的已写入前缀");
  }
  for (std::size_t cutoff = 1; cutoff <= update_checks; ++cutoff) {
    auto a = legacy_point, b = legacy_point;
    interrupted([&](const auto& budget) { a = update(wide, 0.125, budget); }, cutoff);
    interrupted([&](const auto& budget) { b = update(packed, 0.125, budget); }, cutoff);
    require(same_point(a, legacy_point) && same_point(b, legacy_point), "预算中断提交了部分点更新");
  }

  const auto rejected = [&](const Narrow& values, bool pack) {
    std::size_t checks = 0;
    try {
      deliver(values, pack, [&] { ++checks; });
    } catch (const solver::NumericalFailure&) {
      return checks;
    }
    throw std::runtime_error("无效方向未被拒绝");
  };
  const std::array bad_positions{n - 1, n + 4096, n + m + 4096, raw.size() - 2, raw.size() - 1};
  for (const auto position : bad_positions) {
    auto invalid = raw;
    invalid[position] = std::numeric_limits<double>::infinity();
    require(rejected(invalid, true) == rejected(invalid, false),
        "紧凑方向改变非有限坐标的拒绝位置或预算前缀");
  }
  require(rejected(Narrow(raw.size() - 1), true) == 1 &&
      rejected(Narrow(raw.size() - 1), false) == 1, "方向尺寸错误未在首个预算回调后拒绝");
  return packing_checks + rhs_checks + update_checks;
}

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
    const auto prefixes = verify_atomic_first_snapshots() + verify_packed_consumers();
    std::cout << "通过齐次 Newton 首次真验和紧凑交付检查，验证预算前缀 " << prefixes << " 个。\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
