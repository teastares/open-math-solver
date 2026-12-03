#include "solver/detail/cholmod_aat_shared_structure.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <map>
#include <new>
#include <optional>
#include <random>
#include <set>
#include <stdexcept>
#include <string_view>
#include <tuple>
#include <vector>

namespace {
namespace aat = solver::detail::cholmod_aat;
using Index = std::int64_t;
using U64 = std::uint64_t;
std::size_t assertions = 0, fixtures = 0, budget_prefixes = 0;
struct Interrupted {};
void require(bool condition, const char* message) {
  ++assertions;
  if (!condition) throw std::runtime_error(message);
}
struct Fixture {
  std::size_t dimension = 0;
  std::vector<Index> starts{0}, rows, super{0}, row_starts{0};
  aat::SharedStructureInput view() const {
    return {dimension, starts.size() - 1, starts, rows, super, row_starts};
  }
};
auto projection(const aat::SharedStructureStats& value) {
  return std::tuple{value.status, value.counts_complete, value.bytes_complete, value.nrow, value.ncol,
      value.p, value.t, value.u, value.s, value.groups, value.shareable_groups, value.max_group_length,
      value.flat_bytes, value.shared_bytes, value.shared_peak_bytes, value.row_map_bytes};
}

// 逐个枚举全部(pf,p)，用独立集合去重(j,s,p)；不使用被测按组首项计算后缀的公式。
aat::SharedStructureStats check_oracle(const Fixture& fixture) {
  const auto input = fixture.view();
  auto actual = aat::analyze_shared_structure(input);
  require(actual.status == aat::SharedStructureStatus::valid && actual.counts_complete && actual.bytes_complete,
          "合法输入未完成纯结构统计");
  std::set<std::tuple<std::size_t, std::size_t, Index>> unique;
  std::map<std::pair<std::size_t, std::size_t>, std::set<Index>> groups;
  U64 t = 0, s = 0, shareable = 0, maximum_group = 0;
  for (std::size_t node = 0; node + 1 < fixture.super.size(); ++node)
    s += static_cast<U64>(fixture.row_starts[node + 1] - fixture.row_starts[node]);
  for (std::size_t col = 0; col + 1 < fixture.starts.size(); ++col) {
    for (Index source = fixture.starts[col]; source < fixture.starts[col + 1]; ++source) {
      const auto row = fixture.rows[static_cast<std::size_t>(source)];
      const auto bound = std::upper_bound(fixture.super.begin(), fixture.super.end(), row);
      require(bound != fixture.super.begin() && bound != fixture.super.end(), "独立超节点二分归属错误");
      const auto node = static_cast<std::size_t>(bound - fixture.super.begin() - 1);
      groups[{col, node}].insert(source);
      for (Index p = source; p < fixture.starts[col + 1]; ++p) {
        ++t;
        unique.emplace(col, node, p);
      }
    }
  }
  for (const auto& [key, sources] : groups) {
    (void)key;
    if (sources.size() >= 2) ++shareable;
    maximum_group = std::max(maximum_group, static_cast<U64>(sources.size()));
  }
  require(actual.nrow == fixture.dimension && actual.ncol == fixture.starts.size() - 1 &&
      actual.p == fixture.rows.size() && actual.t == t && actual.u == unique.size() && actual.s == s,
      "P/T/U/S与独立枚举集合不一致");
  require(actual.groups == groups.size() && actual.shareable_groups == shareable && actual.max_group_length == maximum_group,
          "组数量、可共享组或最大长度不一致");
  require(actual.p <= actual.u && actual.u <= actual.t &&
      ((actual.u < actual.t) == (actual.shareable_groups != 0)), "共享严格改善的必要充分条件错误");
  const U64 flat = 4 * (actual.p + 1) + 4 * t;
  const U64 shared = 4 * (actual.p + 1) + 4 * unique.size();
  require(actual.flat_bytes == flat && actual.shared_bytes == shared && actual.row_map_bytes == 4 * fixture.dimension &&
      actual.shared_peak_bytes == shared + 4 * fixture.dimension + 4 * (fixture.starts.size() - 1),
      "逻辑常驻、假设构造峰值或实际行映射字节错误");
  ++fixtures;
  return actual;
}

void examples() {
  const auto empty = check_oracle({0, {0, 0, 0}, {}, {0}, {0}});
  require(empty.p == 0 && empty.t == 0 && empty.u == 0 && empty.max_group_length == 0,
          "空行或空列的统计不正确");
  Fixture shared{4, {0, 3}, {0, 1, 3}, {0, 4}, {0, 4}};
  const auto first = check_oracle(shared);
  require(first.t == 6 && first.u == 3 && first.groups == 1 && first.max_group_length == 3,
          "手算单一宽超节点的三项后缀错误");
  Fixture crossed{4, {0, 3}, {0, 2, 3}, {0, 2, 4}, {0, 4, 6}};
  const auto cross = check_oracle(crossed);
  require(cross.t == 6 && cross.u == 5 && cross.groups == 2 && cross.shareable_groups == 1,
          "跨超节点应建立独立组");
  const std::vector<Index> first_suffix{0, 2, 3}, second_suffix{0, 1};
  require(std::vector<Index>(first_suffix.begin() + 1, first_suffix.end()) != second_suffix,
          "跨超节点的旧局部Map后缀不能复用");
  Fixture no_gain{4, {0, 3}, {0, 2, 3}, {0, 1, 2, 3, 4}, {0, 4, 7, 9, 10}};
  const auto isolated_groups = check_oracle(no_gain);
  require(isolated_groups.u == isolated_groups.t && isolated_groups.shareable_groups == 0,
          "每个实际超节点只出现一次时不应宣称省存储");
  Fixture diagonal{5, {0, 0, 1, 2, 2, 3, 4, 5, 5}, {0, 1, 2, 3, 4}, {0, 5}, {0, 5}};
  const auto degree_one = check_oracle(diagonal);
  require(degree_one.p == 5 && degree_one.t == 5 && degree_one.u == 5 && degree_one.shareable_groups == 0,
          "空列和正则对角列必须照计，不得制造压缩收益");
  Fixture interleaved{2, {0, 2, 4}, {0, 1, 0, 1}, {0, 2}, {0, 2}};
  const auto interleaved_stats = check_oracle(interleaved);
  // 独立按F的行、列顺序枚举pf，为每组首次出现分配完整局部后缀。
  std::map<std::pair<std::size_t, std::size_t>, std::pair<Index, Index>> first_group;
  std::vector<Index> offsets;
  Index allocated = 0;
  for (Index row = 0; row < 2; ++row) {
    for (std::size_t col = 0; col < 2; ++col) {
      for (Index source = interleaved.starts[col]; source < interleaved.starts[col + 1]; ++source) {
        if (interleaved.rows[static_cast<std::size_t>(source)] != row) continue;
        auto [found, inserted] = first_group.try_emplace({col, 0}, source, allocated);
        if (inserted) allocated += interleaved.starts[col + 1] - source;
        offsets.push_back(found->second.second + source - found->second.first);
      }
    }
  }
  require(offsets == std::vector<Index>({0, 2, 1, 3}) && allocated == 4 && interleaved_stats.t == 6,
          "共享pf起点的非单调反例错误");
}

Fixture boundary(std::size_t n) {
  Fixture result; result.dimension = n;
  for (std::size_t row = 0; row < n; ++row) {
    result.rows.push_back(static_cast<Index>(row));
    result.starts.push_back(static_cast<Index>(result.rows.size()));
  }
  for (const Index row : {Index{0}, static_cast<Index>(n - 3), static_cast<Index>(n - 2), static_cast<Index>(n - 1)})
    result.rows.push_back(row);
  result.starts.push_back(static_cast<Index>(result.rows.size()));
  result.starts.push_back(static_cast<Index>(result.rows.size()));
  result.super = {0, static_cast<Index>(n - 2), static_cast<Index>(n - 1), static_cast<Index>(n)};
  result.row_starts = {0, static_cast<Index>(n), static_cast<Index>(n + 2), static_cast<Index>(n + 3)};
  return result;
}
void random_fixtures() {
  std::mt19937 random(181);
  for (std::size_t repetition = 0; repetition < 256; ++repetition) {
    Fixture fixture;
    fixture.dimension = 1 + random() % 19;
    const auto columns = random() % 21;
    for (std::size_t col = 0; col < columns; ++col) {
      for (std::size_t row = 0; row < fixture.dimension; ++row)
        if (random() % 3 == 0) fixture.rows.push_back(static_cast<Index>(row));
      fixture.starts.push_back(static_cast<Index>(fixture.rows.size()));
    }
    for (std::size_t begin = 0; begin < fixture.dimension;) {
      const auto width = 1 + random() % (fixture.dimension - begin);
      const auto extra = random() % (fixture.dimension - begin - width + 1);
      fixture.super.push_back(static_cast<Index>(begin + width));
      fixture.row_starts.push_back(fixture.row_starts.back() + static_cast<Index>(width + extra));
      begin += width;
    }
    check_oracle(fixture);
  }
  for (const auto n : {4095, 4096, 4097}) check_oracle(boundary(n));
}

void budgets_and_rejections() {
  const auto fixture = boundary(4097);
  const auto expected = aat::analyze_shared_structure(fixture.view());
  std::size_t checks = 0;
  require(projection(aat::analyze_shared_structure(fixture.view(), [&] { ++checks; })) == projection(expected),
          "预算计数改变了统计");
  for (std::size_t stop = 0; stop < checks; ++stop) {
    std::optional<aat::SharedStructureStats> published;
    std::size_t calls = 0;
    bool interrupted = false;
    try { published = aat::analyze_shared_structure(fixture.view(), [&] { if (calls++ == stop) throw Interrupted{}; }); }
    catch (const Interrupted&) { interrupted = true; }
    require(interrupted && !published, "统计预算中断被吞掉或发布了半份结果");
    require(projection(aat::analyze_shared_structure(fixture.view())) == projection(expected), "预算中断污染了再次观测");
    ++budget_prefixes;
  }
  bool allocation = false;
  try { (void)aat::analyze_shared_structure(fixture.view(), [] { throw std::bad_alloc{}; }); }
  catch (const std::bad_alloc&) { allocation = true; }
  require(allocation, "分配异常被伪装成容量记录");
  aat::SharedStructureLimits limit;
  limit.row_map_bytes = 4 * fixture.dimension;
  require(aat::analyze_shared_structure(fixture.view(), {}, limit).status == aat::SharedStructureStatus::valid,
          "恰好行映射容量应通过");
  --limit.row_map_bytes;
  const auto capped = aat::analyze_shared_structure(fixture.view(), {}, limit);
  require(capped.status == aat::SharedStructureStatus::capped && !capped.counts_complete && !capped.bytes_complete &&
      capped.row_map_bytes == 4 * fixture.dimension, "容量拒绝须保留明确状态及未完成标志");
  const Index too_many = 16'777'217;
  const std::vector<Index> empty_columns{0}, large_super{0, too_many}, large_pi{0, too_many};
  require(aat::analyze_shared_structure({static_cast<std::size_t>(too_many), 0, empty_columns, {}, large_super, large_pi}).status ==
      aat::SharedStructureStatus::capped, "硬scratch容量未在分配前拒绝");
  const auto invalid = [](const aat::SharedStructureInput& view) {
    const auto result = aat::analyze_shared_structure(view);
    require(result.status == aat::SharedStructureStatus::invalid && !result.counts_complete && !result.bytes_complete,
            "非法结构未保留invalid及未完成标记");
  };
  auto view = fixture.view(); view.ncol = std::numeric_limits<std::size_t>::max(); invalid(view);
  view = fixture.view(); view.starts = {}; invalid(view);
  view = fixture.view(); view.super = {}; invalid(view);
  view = fixture.view(); view.row_starts = fixture.row_starts.size() > 1 ? std::span<const Index>(fixture.row_starts).first(1) : std::span<const Index>{}; invalid(view);
  auto broken = fixture; broken.starts[0] = 1; invalid(broken.view());
  broken = fixture; broken.starts.back() = -1; invalid(broken.view());
  broken = fixture; broken.starts[1] = -1; invalid(broken.view());
  broken = fixture; broken.rows.back() = static_cast<Index>(fixture.dimension); invalid(broken.view());
  broken = fixture; broken.rows[broken.rows.size() - 2] = broken.rows[broken.rows.size() - 3]; invalid(broken.view());
  broken = fixture; broken.super[1] = 0; invalid(broken.view());
  broken = fixture; broken.super.back() -= 1; invalid(broken.view());
  broken = fixture; broken.row_starts[0] = -1; invalid(broken.view());
  broken = fixture; broken.row_starts[1] = 1; invalid(broken.view());
  broken = fixture; broken.row_starts.back() += static_cast<Index>(fixture.dimension); invalid(broken.view());
  require(std::string_view(aat::shared_structure_status_name(aat::SharedStructureStatus::valid)) == "valid" &&
      std::string_view(aat::shared_structure_status_name(aat::SharedStructureStatus::invalid)) == "invalid" &&
      std::string_view(aat::shared_structure_status_name(aat::SharedStructureStatus::capped)) == "capped" &&
      std::string_view(aat::shared_structure_status_name(aat::SharedStructureStatus::overflow)) == "overflow", "状态名不稳定");
}

void storage_overflow() {
  constexpr auto largest = std::numeric_limits<U64>::max();
  require(!aat::shared_structure_storage(largest, 0, 0, 0, 0).valid, "P+1溢出未拒绝");
  require(!aat::shared_structure_storage(0, largest / 4 + 1, 0, 0, 0).valid, "4T溢出未拒绝");
  require(!aat::shared_structure_storage(0, 0, largest / 4 + 1, 0, 0).valid, "4U溢出未拒绝");
  require(!aat::shared_structure_storage(0, 0, 0, largest / 4 + 1, 0).valid, "4m溢出未拒绝");
  require(!aat::shared_structure_storage(0, 0, 0, 0, largest / 4 + 1).valid, "4ncols溢出未拒绝");
  const auto flat_boundary = aat::shared_structure_storage(0, (largest - 4) / 4, 0, 0, 0);
  require(flat_boundary.valid && flat_boundary.flat_bytes == largest - 3, "最大可表示flat字节边界错误");
  const auto peak_boundary = aat::shared_structure_storage(0, 0, 0, (largest - 4) / 4, 0);
  require(peak_boundary.valid && peak_boundary.shared_peak_bytes == largest - 3,
          "最大可表示peak字节边界错误");
  require(!aat::shared_structure_storage(0, 0, 0, (largest - 4) / 4, 1).valid, "峰值相加溢出未拒绝");
  const auto offsets_boundary = aat::shared_structure_storage(largest / 4 - 1, 0, 0, 0, 0);
  require(offsets_boundary.valid && offsets_boundary.shared_bytes == largest - 3 &&
      !aat::shared_structure_storage(largest / 4 - 1, 1, 0, 0, 0).valid, "pf前缀和目标字节求和边界错误");
}
}  // 匿名命名空间
int main() {
  try {
    examples(); random_fixtures(); budgets_and_rejections(); storage_overflow();
    std::printf("{\"passed\":true,\"fixtures\":%zu,\"budget_prefixes\":%zu,\"assertions\":%zu,"
        "\"nonmonotone_shared_offsets\":true,\"counts_only\":true,\"numeric_factorizations\":0,\"public_lp_runs\":0}\n",
        fixtures, budget_prefixes, assertions);
    return 0;
  } catch (const std::exception& error) {
    std::fprintf(stderr, "共享AAT结构统计失败，断言%zu：%s\n", assertions, error.what());
    return 1;
  } catch (const Interrupted&) {
    std::fputs("共享AAT统计预算未被预期捕获\n", stderr);
    return 2;
  }
}
