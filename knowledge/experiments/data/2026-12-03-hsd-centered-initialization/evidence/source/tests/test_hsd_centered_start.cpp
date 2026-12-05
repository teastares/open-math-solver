#include "../src/ipm.cpp"

#include <functional>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {

using solver::CenteredHsdStart;
using solver::ConeModel;
using solver::Point;

const std::function<void()> no_budget = [] {};

void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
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

Point make_point() {
  Point point;
  point.x = {1};
  point.s = {1, 0, 1, 3};
  point.z = {1, -2, 1, 3};
  return point;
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

void require_accepted(const ConeModel& model, const CenteredHsdStart& candidate, double multiplier) {
  require(candidate.slack == std::vector<double>({2 * multiplier, 0, 2 * multiplier, 4 * multiplier}) &&
      candidate.dual == std::vector<double>({2 * multiplier, -2 * multiplier, 2 * multiplier, 4 * multiplier}) &&
      candidate.tau == 2 * multiplier && candidate.kappa == 2 * multiplier,
      "锥内乘积均衡必须包含标量对，等式坐标不得平移");
  std::vector<double> expected;
  model.transpose(candidate.dual, expected);
  require(candidate.transpose == expected && expected == std::vector<double>({136 * multiplier}),
      "返回的转置乘积必须来自收窄后的实际候选对偶向量");
}

void check_acceptance_and_scale() {
  const auto model = make_model();
  auto point = make_point();
  const auto initial = products(model, point);
  require(initial.transpose == std::vector<double>({80}), "夹具须提供已知原始转置乘积");
  // 初始最小互补积份额为 1/12，试探为 4/28。实际残差指标从 19/12 降至 1。
  const auto candidate = solver::centered_hsd_start(model, point, 1, 1,
      initial.activity, initial.transpose, no_budget);
  require(candidate.has_value(), "严格改善中心性并降低残差指标的试探应通过");
  require_accepted(model, *candidate, 1);

  constexpr double multiplier = 32;
  for (auto* values : {&point.x, &point.s, &point.z})
    for (double& x : *values) x *= multiplier;
  const auto scaled = products(model, point);
  const auto scaled_candidate = solver::centered_hsd_start(model, point, multiplier, multiplier,
      scaled.activity, scaled.transpose, no_budget);
  require(scaled_candidate.has_value(), "共同二次幂缩放不应改变接受决定");
  require_accepted(model, *scaled_candidate, multiplier);
}

void check_rejection() {
  auto model = make_model();
  auto point = make_point();
  model.costs = {0};
  model.rhs = {0, 0, 0, 0};
  model.starts = {0, 0};
  model.rows.clear();
  model.values.clear();
  auto initial = products(model, point);
  // 仍改善中心性，但实际残差指标从 1/4 增至 2/7。
  require(!solver::centered_hsd_start(model, point, 1, 1, initial.activity, initial.transpose, no_budget),
      "中心性改善不能放行残差指标退步");

  point.s[0] = point.z[0] = std::numeric_limits<double>::max();
  initial = products(model, point);
  require(!solver::centered_hsd_start(model, point, 1, 1, initial.activity, initial.transpose, no_budget),
      "试探平移超出有限 double 表示范围时应保留原点");

  model = make_model();
  model.values = {30, -6, 15, 9};
  model.rhs = {21, -4, 11, 7};
  model.costs = {-62};
  point = make_point();
  point.s[3] = point.z[3] = 1;
  initial = products(model, point);
  // 降低残差指标的试探保留所有乘积的均匀分配，最小份额仍为 1/4。
  require(!solver::centered_hsd_start(model, point, 1, 1, initial.activity, initial.transpose, no_budget),
      "残差指标下降不能代替严格的中心性改善");
}

void check_budget() {
  const auto model = make_model();
  const auto point = make_point();
  const auto initial = products(model, point);
  const auto attempt = [&](const std::function<void()>& budget) {
    return solver::centered_hsd_start(model, point, 1, 1, initial.activity, initial.transpose, budget);
  };
  std::size_t callbacks = 0;
  require(attempt([&] { ++callbacks; }).has_value() && callbacks > 0,
      "真实试探必须支付共享预算");
  for (std::size_t stop = 1; stop <= callbacks; ++stop) {
    std::size_t observed = 0;
    bool interrupted = false;
    try {
      attempt([&] { if (++observed == stop) throw solver::BudgetExpired{}; });
    } catch (const solver::BudgetExpired&) {
      interrupted = true;
    }
    require(interrupted && observed == stop, "共享预算异常应原样传播");
    require(point.s == std::vector<double>({1, 0, 1, 3}) &&
        point.z == std::vector<double>({1, -2, 1, 3}) &&
        initial.transpose == std::vector<double>({80}), "中断不得改写原点或已计算乘积");
  }
  const auto restored = attempt(no_budget);
  require(restored.has_value(), "中断后应能使用原点重新试探");
  require_accepted(model, *restored, 1);
}

}  // 命名空间

int main() {
  try {
    check_acceptance_and_scale();
    check_rejection();
    check_budget();
    std::cout << "齐次初点中心性与预算检查通过\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
