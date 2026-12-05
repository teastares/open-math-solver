#include "solver/detail/early_primal_schur.hpp"
#include "solver/detail/small_primal_schur.hpp"

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {

using Index = std::int64_t;
using solver::detail::prefer_early_primal_schur;
using solver::detail::SmallPrimalSchur;

void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

struct Pattern {
  std::vector<Index> starts{0}, rows;
  std::vector<std::int8_t> signs;
};

// 交错放置原始与对偶坐标，确保同一种交叉边出现在两种上三角列中。
Pattern make_pattern(std::size_t dual_count, const std::vector<std::vector<std::size_t>>& neighbors) {
  Pattern result;
  const auto primal_count = neighbors.size();
  std::vector<std::size_t> primal, dual;
  for (std::size_t i = 0; i < std::max(primal_count, dual_count); ++i) {
    if (i < primal_count) {
      primal.push_back(result.signs.size());
      result.signs.push_back(1);
    }
    if (i < dual_count) {
      dual.push_back(result.signs.size());
      result.signs.push_back(-1);
    }
  }
  std::vector<std::vector<Index>> columns(result.signs.size());
  for (std::size_t p = 0; p < primal_count; ++p) {
    for (const auto d : neighbors[p]) {
      const auto first = std::min(primal[p], dual[d]);
      const auto last = std::max(primal[p], dual[d]);
      columns[last].push_back(static_cast<Index>(first));
    }
  }
  for (std::size_t col = 0; col < columns.size(); ++col) {
    auto& entries = columns[col];
    std::sort(entries.begin(), entries.end());
    result.rows.insert(result.rows.end(), entries.begin(), entries.end());
    result.rows.push_back(static_cast<Index>(col));
    result.starts.push_back(static_cast<Index>(result.rows.size()));
  }
  return result;
}

bool prefer(const Pattern& pattern, const SmallPrimalSchur::Budget& budget = {}) {
  return prefer_early_primal_schur(pattern.starts, pattern.rows, pattern.signs, budget);
}

void check_asymmetric_structure() {
  const auto pattern = make_pattern(8, {{0, 1, 2, 3, 5, 6}, {1, 2, 4, 7}, {0}, {}});
  // 正向工作为 21+10。反向工作为 12+8+4，包含 2 条长列和 2 条短列的对角项。
  require(prefer(pattern), "长短列交错的非对称结构应选择原始 Schur");
  const auto factor = SmallPrimalSchur::create(pattern.signs.size(), pattern.starts, pattern.rows, pattern.signs);
  require(factor && factor->dimension() == 2 && factor->assembly_pairs() == 12 &&
      factor->short_columns() == 2, "选择器应基于小型 Schur 实际保留的列和行配对");

  require(!prefer(make_pattern(4, {{0, 1}, {0, 1}, {0, 1}})),
      "原始侧虽维数较小，但稠密分解工作过高时应保留原路径");
  require(!prefer(make_pattern(3, {{0, 1, 2}, {0, 1}, {0, 2}})),
      "原始侧没有缩小维数时不应选择");
  require(!prefer(make_pattern(8, {{0}, {1}, {2}, {}})),
      "没有长列时不应替换对偶正规方程");
}

void check_strict_work_comparison() {
  require(prefer(make_pattern(3, {{0, 1, 2}})), "反向总量 5 应小于正向的 6");
  require(!prefer(make_pattern(3, {{0, 1, 2}, {}})), "包含空列对角后工作量相等，应保留原路径");
  require(!prefer(make_pattern(3, {{0, 1, 2}, {}, {1}})),
      "短列对角项的成本不能漏算");
}

void check_large_work() {
  std::vector<std::size_t> duals(4096);
  for (std::size_t i = 0; i < duals.size(); ++i) duals[i] = i;
  require(prefer(make_pattern(duals.size(), {duals})),
      "正向配对超过预算时仍应允许可行的原始 Schur");
  const std::vector<std::vector<std::size_t>> two_entry_cols(200, {0, 1});
  require(!prefer(make_pattern(201, two_entry_cols)),
      "保留维数的立方刚好达到预算时，额外工作仍不能越界");

  auto broken = make_pattern(3, {{0, 1, 2}});
  broken.starts.back() = std::numeric_limits<Index>::max();
  require(!prefer(broken), "超出数组的列指针须在读取前拒绝");
  broken = make_pattern(4, {{0, 2}});
  broken.rows[1] = std::numeric_limits<Index>::min();
  require(!prefer(broken), "负越界行索引不得用于读取符号或度数");
  require(!prefer(make_pattern(4, {{0, 0, 2, 3}})), "重复的结构项不得计成多条边");
}

void check_budget() {
  struct Expired {};
  const auto pattern = make_pattern(6, {{0, 1, 2, 3, 4, 5}});
  std::size_t total_checks = 0;
  require(prefer(pattern, [&] { ++total_checks; }) && total_checks > 2,
      "选择成功时应在扫描过程中及返回前核对预算");
  for (std::size_t cutoff = 1; cutoff <= total_checks; ++cutoff) {
    std::size_t checks = 0;
    bool interrupted = false;
    try {
      prefer(pattern, [&] { if (++checks == cutoff) throw Expired{}; });
    } catch (const Expired&) {
      interrupted = true;
    }
    require(interrupted && checks == cutoff, "预算异常应原样传播");
  }
}

}  // 命名空间

int main() {
  try {
    check_asymmetric_structure();
    check_strict_work_comparison();
    check_large_work();
    check_budget();
    std::cout << "原始 Schur 结构选择检查通过\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
