#include "solver/detail/ipm_shadow_rank.hpp"

#include <algorithm>
#include <cstddef>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {
namespace shadow = solver::detail::ipm_basis_shadow;
namespace cross = solver::detail::ipx_crossover;
using Index = solver::detail::warm_cleanup::Index;

void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

cross::Prepared matrix(std::size_t rows, std::vector<Index> starts, std::vector<Index> row_index,
    std::vector<double> values = {}) {
  cross::Prepared result;
  result.rhs.assign(rows, 0.0);
  result.costs.assign(starts.size() - 1, 0.0);
  result.column_start = std::move(starts);
  result.row_index = std::move(row_index);
  if (values.empty()) values.assign(result.row_index.size(), 1.0);
  result.values = std::move(values);
  return result;
}

std::size_t rank(const cross::Prepared& a, const std::vector<Index>& variables, const std::vector<Index>& rows) {
  return shadow::structural_rank(a, variables, rows, [] {});
}

void verify_structural_cases() {
  const std::vector<Index> all_basic(3, IPX_basic), all_nonbasic(3, IPX_nonbasic);
  require(rank(matrix(3, {0, 1, 2, 4}, {0, 0, 1, 2}), all_basic, all_nonbasic) == 2,
      "每行每列均非空仍可违反 Hall 条件");
  require(rank(matrix(2, {0, 2, 4}, {0, 1, 0, 1}), {IPX_basic, IPX_basic}, {IPX_nonbasic, IPX_nonbasic}) == 2,
      "两相同数值列的非零模式应具有完整结构秩");
  require(rank(matrix(3, {0, 2, 3, 5}, {0, 1, 0, 1, 2}), all_basic, all_nonbasic) == 3,
      "多层增广路径未找到最大匹配");
  require(rank(matrix(2, {0, 2, 4}, {0, 1, 0, 1}, {1, 0, 1, -0.0}),
      {IPX_basic, IPX_basic}, {IPX_nonbasic, IPX_nonbasic}) == 1,
      "带符号的显式零不能作为结构边");
  auto range = matrix(3, {0, 1, 2, 3, 4}, {0, 0, 2, 1}, {1, 1, 1, -1});
  range.original_columns = 3;
  range.original_rows = 3;
  range.auxiliary_row = {1};
  const std::vector<Index> vars{IPX_basic, IPX_nonbasic_lb, IPX_nonbasic_ub, IPX_basic};
  const std::vector<Index> rows{IPX_nonbasic, IPX_nonbasic, IPX_basic};
  require(rank(range, vars, rows) == 3, "范围行辅助列或逻辑单位列未进入给定基");
  range.row_index[0] = 1;
  require(rank(range, vars, rows) == 2, "未选结构列提供了错误的结构边");
  require(rank(matrix(0, {0}, {}), {}, {}) == 0, "空基的结构秩错误");
}

std::size_t exhaustive_rank(unsigned pattern, unsigned col, unsigned used) {
  if (col == 3) return 0;
  std::size_t best = exhaustive_rank(pattern, col + 1, used);
  for (unsigned row = 0; row < 3; ++row)
    if ((pattern & (1u << (3 * col + row))) && !(used & (1u << row)))
      best = std::max(best, 1 + exhaustive_rank(pattern, col + 1, used | (1u << row)));
  return best;
}

void verify_all_small_patterns() {
  const std::vector<Index> variables(3, IPX_basic), rows(3, IPX_nonbasic);
  for (unsigned pattern = 0; pattern < (1u << 9); ++pattern) {
    std::vector<Index> starts{0}, entries;
    for (unsigned col = 0; col < 3; ++col) {
      for (unsigned row = 0; row < 3; ++row)
        if (pattern & (1u << (3 * col + row))) entries.push_back(row);
      starts.push_back(static_cast<Index>(entries.size()));
    }
    require(rank(matrix(3, std::move(starts), std::move(entries)), variables, rows) ==
        exhaustive_rank(pattern, 0, 0), "匹配与独立穷举结果不一致");
  }
}

void verify_invalid_dimensions() {
  const auto a = matrix(2, {0, 1, 2}, {0, 1});
  const auto expect_invalid = [](auto&& call) {
    try {
      call();
    } catch (const std::invalid_argument&) {
      return;
    }
    throw std::runtime_error("畸形给定基没有拒绝");
  };
  expect_invalid([&] { rank(a, {IPX_basic}, {IPX_nonbasic, IPX_nonbasic}); });
  expect_invalid([&] { rank(a, {IPX_basic, IPX_basic}, {IPX_basic, IPX_nonbasic}); });
  expect_invalid([&] { rank(a, {IPX_basic, IPX_nonbasic_lb}, {IPX_nonbasic, IPX_nonbasic}); });
  auto bad = a;
  bad.row_index[0] = 2;
  expect_invalid([&] { rank(bad, {IPX_basic, IPX_basic}, {IPX_nonbasic, IPX_nonbasic}); });
}

struct BudgetStop { std::size_t cutoff; };

std::size_t verify_budget() {
  constexpr std::size_t size = 70;
  std::vector<Index> starts{0}, entries;
  for (std::size_t col = 0; col < size; ++col) {
    for (std::size_t row = 0; row < size; ++row) entries.push_back(static_cast<Index>(row));
    starts.push_back(static_cast<Index>(entries.size()));
  }
  const auto a = matrix(size, std::move(starts), std::move(entries));
  const std::vector<Index> variables(size, IPX_basic), rows(size, IPX_nonbasic);
  std::size_t calls = 0;
  require(shadow::structural_rank(a, variables, rows, [&] { ++calls; }) == size && calls > 4,
      "密集基未覆盖最大匹配中的分段预算检查");
  for (std::size_t cutoff = 1; cutoff <= calls; ++cutoff) {
    std::size_t visited = 0, result = std::numeric_limits<std::size_t>::max();
    bool stopped = false;
    try {
      result = shadow::structural_rank(a, variables, rows, [&] {
        if (++visited == cutoff) throw BudgetStop{visited};
      });
    } catch (const BudgetStop& stop) {
      stopped = stop.cutoff == cutoff;
    }
    require(stopped && visited == cutoff && result == std::numeric_limits<std::size_t>::max(),
        "预算中断后不得把部分匹配当作结构秩交付");
  }
  return calls;
}

}  // 匿名命名空间

int main() {
  try {
    verify_structural_cases();
    verify_all_small_patterns();
    verify_invalid_dimensions();
    const auto budgets = verify_budget();
    std::cout << "通过给定基结构秩检查，验证预算前缀 " << budgets << " 个。\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
