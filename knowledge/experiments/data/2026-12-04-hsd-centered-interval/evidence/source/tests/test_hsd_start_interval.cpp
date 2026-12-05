#include "../src/ipm.cpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {

using solver::CenteredHsdStart;
using solver::ConeModel;
using solver::Point;
using solver::detail::hsd_start_interval::clip_nonpositive_prefix;

const std::function<void()> no_budget = [] {};

void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

void require_close(long double observed, long double expected, const char* message) {
  require(std::abs(observed - expected) <= 1e-12L * std::abs(expected), message);
}

void check_quadratic_prefix() {
  const auto first_exit = (1 - std::sqrt(0.75L)) / 2;
  require_close(clip_nonpositive_prefix(1, -0.125L, 2, -2), first_exit,
      "两端合格但中间越界时，应在首个出口截断");
  require(clip_nonpositive_prefix(0.04L, -0.125L, 2, -2) == 0.04L,
      "当上限早于首个出口时应完整保留原上限");
  require(clip_nonpositive_prefix(1, -0.25L, 1, -1) == 1,
      "二次函数仅与上界相切而未越界时，不应缩短区间");
  require(clip_nonpositive_prefix(1, -1, 6, -9) == 1,
      "无法精确表示的三分之一切点也不能产生虚假越界");
  const int wide_exponent = std::numeric_limits<long double>::max_exponent - 32;
  require(clip_nonpositive_prefix(1, -std::ldexp(1.0L, -wide_exponent), 0,
      std::ldexp(1.0L, wide_exponent)) == std::ldexp(1.0L, -wide_exponent),
      "零线性项的可表示正根不应在平方前下溢");
  const long double large = std::ldexp(1.0L, std::numeric_limits<long double>::max_exponent - 1);
  require_close(clip_nonpositive_prefix(1, -large, large, large), 2 / (1 + std::sqrt(5.0L)),
      "归一化端点求值应避免原二次式上溢");
  require(clip_nonpositive_prefix(1, 0, 1, -1) == 0,
      "从边界立即越界时不得跳过不可用段");
  require(clip_nonpositive_prefix(1, 0, 0, 1) == 0,
      "一阶导数为零、二阶项立即越界时不得推进");
  require_close(clip_nonpositive_prefix(1, 0, -1, 2), 0.5L,
      "一开始向内推进的边界点允许走到下一个出口");
  require_close(clip_nonpositive_prefix(1, -0.125L, 0.5L, 0), 0.25L,
      "无二次项时应退化为线性截断");
  require_close(clip_nonpositive_prefix(1, -0.25L, 1, std::ldexp(1.0L, -100)), 0.25L,
      "极小二次项不得改变良态线性出口");
  const auto small = std::ldexp(1.0L, -60);
  require_close(clip_nonpositive_prefix(1, -small, 1, 1), small,
      "相减消去不得将可表示的小正出口变为零");
  for (int exponent : {-400, 400}) {
    const auto scale = std::ldexp(1.0L, exponent);
    require_close(clip_nonpositive_prefix(1, -0.125L * scale, 2 * scale, -2 * scale), first_exit,
        "共同二次幂缩放不得改变真实出口");
  }
}

Point make_point() {
  Point point;
  point.x = {1};
  point.s = {1, 0, 1, 3};
  point.z = {1, -2, 1, 3};
  return point;
}

ConeModel make_model() {
  ConeModel model;
  model.costs = {-68};
  model.rhs = {17, -2, 9, 6};
  model.inequality = {true, false, true, true};
  model.barrier_rows = 3;
  model.starts = {0, 4};
  model.rows = {0, 1, 2, 3};
  model.values = {32, -4, 16, 8};
  return model;
}

struct Products {
  std::vector<double> activity, transpose;
};

Products products(const ConeModel& model, const Point& point) {
  Products result;
  model.multiply(point.x, result.activity);
  model.transpose(point.z, result.transpose);
  return result;
}

struct Measures {
  long double minimum_share, merit;
};

Measures measure(const ConeModel& model, const Point& point, double tau, double kappa) {
  const auto computed = products(model, point);
  long double residual_maximum = 0;
  long double gap = kappa;
  long double total = static_cast<long double>(tau) * kappa;
  long double minimum = total;
  for (std::size_t i = 0; i < point.x.size(); ++i) {
    const auto residual = computed.transpose[i] + static_cast<long double>(model.costs[i]) * tau;
    residual_maximum = std::max(residual_maximum, std::abs(residual));
    gap += static_cast<long double>(model.costs[i]) * point.x[i];
  }
  for (std::size_t i = 0; i < point.s.size(); ++i) {
    const auto residual = static_cast<long double>(computed.activity[i]) + point.s[i] -
        static_cast<long double>(model.rhs[i]) * tau;
    residual_maximum = std::max(residual_maximum, std::abs(residual));
    gap += static_cast<long double>(model.rhs[i]) * point.z[i];
    if (model.inequality[i]) {
      const auto product = static_cast<long double>(point.s[i]) * point.z[i];
      minimum = std::min(minimum, product);
      total += product;
    }
  }
  residual_maximum = std::max(residual_maximum, std::abs(gap));
  return {minimum / total, residual_maximum * tau / total};
}

void check_full_step() {
  const auto model = make_model();
  const auto point = make_point();
  const auto initial = products(model, point);
  const auto trial = solver::centered_hsd_start(model, point, 1, 1, initial.activity, initial.transpose, no_budget);
  require(trial && trial->step == 1 && trial->tau == 2 && trial->kappa == 2 &&
      trial->slack == std::vector<double>({2, 0, 2, 4}) && trial->dual == std::vector<double>({2, -2, 2, 4}) &&
      trial->transpose == std::vector<double>({136}), "原有整步可用时应保留实际齐次更新与转置乘积");
}

ConeModel make_partial_model() {
  auto model = make_model();
  model.costs = {10};
  model.rhs = {-5, 0, 0, 0};
  model.starts = {0, 2};
  model.rows = {0, 1};
  model.values = {10, 18};
  return model;
}

void check_partial_result(const ConeModel& model, const Point& point, const CenteredHsdStart& trial) {
  require_close(trial.step, 0.4975L, "首个允许端点为 1/2，内缩后应取 0.4975");
  const Point delivered{point.x, trial.slack, trial.dual};
  const auto validated = products(model, delivered);
  require(trial.transpose == validated.transpose && trial.slack[1] == 0 && trial.dual[1] == -2,
      "候选应复用收窄后的实际转置乘积且不得平移等式坐标");
  const auto before = measure(model, point, 1, 1);
  const auto after = measure(model, delivered, trial.tau, trial.kappa);
  require(after.minimum_share > before.minimum_share && after.merit <= before.merit,
      "实际 double 向量须通过原有中心性及残差复核");
}

void check_partial_step() {
  const auto model = make_partial_model();
  const auto point = make_point();
  const auto initial = products(model, point);
  const Point at_full{point.x, {2, 0, 2, 4}, {2, -2, 2, 4}};
  const auto before = measure(model, point, 1, 1);
  const auto full = measure(model, at_full, 2, 2);
  require(full.merit > before.merit && full.minimum_share > before.minimum_share,
      "夹具须确实只因残差拒绝原有整步");
  const auto trial = solver::centered_hsd_start(model, point, 1, 1, initial.activity, initial.transpose, no_budget);
  require(trial.has_value(), "原点连通的非零截断步应通过");
  check_partial_result(model, point, *trial);
}

void check_rejection() {
  auto model = make_partial_model();
  const auto point = make_point();
  model.values[0] = 12;
  auto initial = products(model, point);
  require(!solver::centered_hsd_start(model, point, 1, 1, initial.activity, initial.transpose, no_budget),
      "活跃残差立即增大时不得离开原点");

  auto extreme = point;
  model.costs = {0};
  model.rhs = {0, 0, 0, 0};
  model.starts = {0, 0};
  model.rows.clear();
  model.values.clear();
  extreme.s[0] = extreme.z[0] = std::numeric_limits<double>::max();
  initial = products(model, extreme);
  require(!solver::centered_hsd_start(model, extreme, 1, 1, initial.activity, initial.transpose, no_budget),
      "初点的实际乘积无法进入有限 double 右端时应保留原点");
}

void check_budget() {
  const auto model = make_partial_model();
  const auto point = make_point();
  const auto initial = products(model, point);
  const auto attempt = [&](const std::function<void()>& budget) {
    return solver::centered_hsd_start(model, point, 1, 1, initial.activity, initial.transpose, budget);
  };
  std::size_t callbacks = 0;
  require(attempt([&] { ++callbacks; }).has_value() && callbacks > 0,
      "实际截断试探必须检查共享预算");
  for (std::size_t stop = 1; stop <= callbacks; ++stop) {
    std::size_t observed = 0;
    bool interrupted = false;
    try {
      attempt([&] { if (++observed == stop) throw solver::BudgetExpired{}; });
    } catch (const solver::BudgetExpired&) {
      interrupted = true;
    }
    require(interrupted && observed == stop, "共享预算异常应按指定回调原样传播");
    require(point.s == std::vector<double>({1, 0, 1, 3}) && point.z == std::vector<double>({1, -2, 1, 3}) &&
        initial.transpose == std::vector<double>({-26}), "中断不得改写原点和原转置乘积");
  }
  const auto restored = attempt(no_budget);
  require(restored.has_value(), "中断后应能从原点重新试探");
  check_partial_result(model, point, *restored);
}

}  // 命名空间

int main() {
  try {
    check_quadratic_prefix();
    check_full_step();
    check_partial_step();
    check_rejection();
    check_budget();
    std::cout << "齐次初点截步、收窄复核及预算检查通过\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
