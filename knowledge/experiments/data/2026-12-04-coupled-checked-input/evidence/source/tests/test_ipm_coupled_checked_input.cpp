#include "solver/detail/ipm_coupled.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <string_view>
#include <tuple>
#include <vector>

namespace {
namespace coupled = solver::detail::ipm_coupled;
using Contract = coupled::FiniteInputContract;

enum class Call { budget, initial_preconditioner, refinement_preconditioner, column_product, true_product };
enum class Fixture { direct, krylov, forced, bad_rhs, bad_preconditioner, bad_column, bad_product };
enum class Outcome { accepted, budget, arithmetic };

struct BudgetStop { std::size_t cutoff; };
struct Event { Call call; coupled::Work work; };
struct Result {
  coupled::Work work;
  std::vector<long double> solution;
  std::vector<Event> events;
  Outcome outcome = Outcome::accepted;
};

void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

auto fields(const coupled::Work& w) {
  return std::tuple{w.dimension, w.window, w.preconditioner_started, w.preconditioner_completed,
      w.products_started, w.products_completed, w.krylov_started, w.krylov_completed, w.cycles_started,
      w.true_checks_started, w.true_checks_completed, std::string_view(w.status), w.initial_measure,
      w.final_measure, w.block_measures, w.tolerances, w.initial_forcing_checks, w.initial_forcing_returns,
      w.candidate_forcing_checks, w.candidate_forcing_returns};
}

auto fields(const coupled::InitialForcingWork& w) {
  return std::tuple{w.rhs_norms, w.defect_norms, w.measure, std::string_view(w.decision)};
}

auto fields(const coupled::CandidateForcingWork& w) {
  return std::tuple{w.cycle, w.krylov_step, w.defect_norms, w.strict_measure, w.best_measure_before,
      w.measure, std::string_view(w.decision)};
}

template<class T>
bool same_proof(const std::optional<T>& a, const std::optional<T>& b) {
  return a.has_value() == b.has_value() && (!a || fields(*a) == fields(*b));
}

bool same_work(const coupled::Work& a, const coupled::Work& b) {
  return fields(a) == fields(b) && same_proof(a.initial_forcing, b.initial_forcing) &&
      same_proof(a.candidate_forcing, b.candidate_forcing);
}

bool same_event(const Event& a, const Event& b) {
  return a.call == b.call && same_work(a.work, b.work);
}

void require_same(const Result& a, const Result& b) {
  const bool same_solution = std::ranges::equal(a.solution, b.solution, [](long double x, long double y) {
    return x == y && std::signbit(x) == std::signbit(y);
  });
  require(a.outcome == b.outcome && same_solution && same_work(a.work, b.work),
      "可信路径改变解、异常或工作账本");
  require(std::ranges::equal(a.events, b.events, same_event), "可信路径改变回调顺序或进度快照");
}

std::vector<double> right_hand_side(std::size_t dimension, Fixture fixture) {
  std::vector<double> rhs(dimension, -0.0);
  rhs[0] = 1.0;
  if (fixture != Fixture::krylov && fixture != Fixture::bad_column && fixture != Fixture::forced) {
    for (std::size_t i = 2; i < dimension; i += 2) rhs[i] = static_cast<double>(i % 16) * -0.125;
    rhs.back() = 0.25;
  }
  if (fixture == Fixture::bad_rhs) rhs[coupled::budget_batch] = std::numeric_limits<double>::quiet_NaN();
  return rhs;
}

Result run(std::size_t dimension, Fixture fixture, Contract contract, std::size_t cutoff = 0) {
  const coupled::Layout layout = dimension < 5 ? coupled::Layout{dimension - 2, 0, 0}
                                                : coupled::Layout{dimension - 4, 1, 1};
  const auto rhs = right_hand_side(dimension, fixture);
  constexpr double tolerance = 0x1p-30;
  const std::array<double, 5> tolerances{tolerance, tolerance, tolerance, tolerance, tolerance};
  const coupled::InitialForcing initial{{1.0, 1.0, 1.0}};
  Result result;
  const auto record = [&](Call call) { result.events.push_back({call, result.work}); };
  std::size_t checks = 0;
  const auto budget = [&] {
    record(Call::budget);
    if (++checks == cutoff) throw BudgetStop{cutoff};
  };
  const auto precondition = [&](std::span<const double> values, bool refinement) {
    record(refinement ? Call::refinement_preconditioner : Call::initial_preconditioner);
    std::vector<double> answer(values.begin(), values.end());
    if (!refinement && (fixture == Fixture::krylov || fixture == Fixture::bad_column))
      std::ranges::fill(answer, 0.0);
    if (fixture == Fixture::bad_preconditioner)
      answer[coupled::budget_batch] = -std::numeric_limits<double>::infinity();
    return answer;
  };
  const auto column = [&](std::span<const double> values, std::vector<long double>& answer) {
    record(Call::column_product);
    answer.assign(values.begin(), values.end());
    if (fixture == Fixture::bad_column)
      answer[coupled::budget_batch] = std::numeric_limits<long double>::quiet_NaN();
  };
  const auto truth = [&](std::span<const long double> values, std::vector<long double>& answer) {
    record(Call::true_product);
    answer.assign(values.begin(), values.end());
    if (fixture == Fixture::forced) answer[0] *= 0.9375L;
    if (fixture == Fixture::bad_product)
      answer[coupled::budget_batch] = std::numeric_limits<long double>::infinity();
  };
  const auto solve = [&](auto... contract_argument) {
    return coupled::solve(layout, rhs, tolerances, precondition, column, truth, result.work, budget,
        &initial, true, false, false, false, coupled::max_window * coupled::max_cycles, true,
        contract_argument...);
  };
  try {
    result.solution = contract == Contract::verify ? solve() : solve(contract);
  } catch (const BudgetStop& stop) {
    require(stop.cutoff == cutoff && checks == cutoff, "预算回调异常未原样传播");
    result.outcome = Outcome::budget;
  } catch (const coupled::Failure&) {
    result.outcome = Outcome::arithmetic;
  }
  return result;
}

bool matches_prefix(const Result& prefix, const Result& nominal) {
  return prefix.events.size() <= nominal.events.size() &&
      std::equal(prefix.events.begin(), prefix.events.end(), nominal.events.begin(), same_event);
}

void verify_direct_budget_order(std::size_t dimension, const Result& result) {
  const std::size_t batches = (dimension - 1) / coupled::budget_batch + 1;
  std::vector<Call> calls;
  const auto budget = [&](std::size_t count) { calls.insert(calls.end(), count, Call::budget); };
  budget(1);
  budget(batches + 1);  // 右端。
  budget(1);
  calls.push_back(Call::initial_preconditioner);
  budget(1);
  budget(batches + 1);  // 初始预条件结果。
  budget(batches + 1);  // 宽方向转换。
  budget(2);
  calls.push_back(Call::true_product);
  budget(1);
  budget(batches + 1);  // 乘积。
  budget(batches + 1);  // 真实残差。
  budget(1);  // 最终接受。
  require(std::ranges::equal(result.events, calls, {}, &Event::call),
      "直接验收路径的 4096 坐标预算边界或阶段顺序错误");
}

std::size_t verify_accepted(std::size_t dimension, Fixture fixture) {
  const Result nominal = run(dimension, fixture, Contract::verify);
  require_same(nominal, run(dimension, fixture, Contract::checked_rhs_and_preconditioner));
  require(nominal.outcome == Outcome::accepted &&
      std::ranges::equal(nominal.solution, right_hand_side(dimension, fixture)),
      "已知解与实际方向不符");
  if (fixture == Fixture::direct) {
    require(std::string_view(nominal.work.status) == "accepted" && nominal.work.true_checks_completed == 1 &&
        nominal.work.preconditioner_completed == 1 && nominal.work.krylov_started == 0,
        "直接验收未走一次预条件和一次真实检查");
    verify_direct_budget_order(dimension, nominal);
  }
  if (fixture == Fixture::krylov)
    require(std::string_view(nominal.work.status) == "accepted" && nominal.work.krylov_completed == 1 &&
        nominal.work.preconditioner_completed == 2 && nominal.work.true_checks_completed == 2,
        "单步 Krylov 修正未通过第二次真实检查");
  if (fixture == Fixture::forced)
    require(std::string_view(nominal.work.status) == "forced_initial" &&
        nominal.work.initial_forcing_returns == 1 && nominal.work.true_checks_completed == 1,
        "初始 forcing 路径未保留真实检查与验收记录");

  const auto count = static_cast<std::size_t>(std::ranges::count(nominal.events, Call::budget, &Event::call));
  for (std::size_t cutoff = 1; cutoff <= count; ++cutoff) {
    const Result reference = run(dimension, fixture, Contract::verify, cutoff);
    require_same(reference, run(dimension, fixture, Contract::checked_rhs_and_preconditioner, cutoff));
    require(reference.outcome == Outcome::budget && reference.solution.empty() &&
        std::string_view(reference.work.status) == "exception" && !reference.events.empty() &&
        reference.events.back().call == Call::budget && matches_prefix(reference, nominal),
        "预算中断未保留完整执行的对应前缀");
  }
  return count;
}

void verify_invalid() {
  const std::size_t dimension = 2 * coupled::budget_batch + 1;
  const Result direct = run(dimension, Fixture::direct, Contract::verify);
  const Result krylov = run(dimension, Fixture::krylov, Contract::verify);
  const auto after_boundary = [](const Result& nominal, Call call) {
    const auto it = std::ranges::find(nominal.events, call, &Event::call);
    require(it != nominal.events.end(), "缺少预期回调");
    return static_cast<std::size_t>(it - nominal.events.begin()) + 4;
  };
  const auto check = [&](Fixture fixture, const Result& nominal, std::size_t prefix) {
    const Result invalid = run(dimension, fixture, Contract::verify);
    require(invalid.outcome == Outcome::arithmetic && std::string_view(invalid.work.status) == "numerical_error" &&
        invalid.solution.empty() && invalid.events.size() == prefix && matches_prefix(invalid, nominal),
        "默认检查未在第二个坐标批次拒绝非有限值");
    return invalid;
  };
  check(Fixture::bad_rhs, direct, 3);
  check(Fixture::bad_preconditioner, direct, after_boundary(direct, Call::initial_preconditioner));
  const Result bad_truth = check(Fixture::bad_product, direct, after_boundary(direct, Call::true_product));
  const Result bad_column = check(Fixture::bad_column, krylov, after_boundary(krylov, Call::column_product));
  require_same(bad_truth, run(dimension, Fixture::bad_product, Contract::checked_rhs_and_preconditioner));
  require_same(bad_column, run(dimension, Fixture::bad_column, Contract::checked_rhs_and_preconditioner));
}

}  // 匿名命名空间

int main() {
  if (!coupled::wide_supported) {
    std::cout << "当前平台不支持联立 Newton 所需的宽浮点。\n";
    return 77;
  }
  try {
    const std::size_t batch = coupled::budget_batch;
    const std::array<std::size_t, 7> dimensions{2, batch - 1, batch, batch + 1,
        2 * batch - 1, 2 * batch, 2 * batch + 1};
    std::size_t prefixes = 0;
    for (const std::size_t dimension : dimensions) prefixes += verify_accepted(dimension, Fixture::direct);
    prefixes += verify_accepted(batch + 1, Fixture::krylov);
    prefixes += verify_accepted(5, Fixture::forced);
    verify_invalid();
    std::cout << "通过联立 Newton 可信输入检查，验证预算前缀 " << prefixes << " 个。\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
