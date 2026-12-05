#include <amd.h>
#include <cholmod.h>
#include <qdldl.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {

using Index = std::int64_t;
using Coordinate = std::pair<Index, Index>;  // 列、行，按上三角 CSC 顺序。
constexpr Index structure_limit = 16'777'216;
constexpr std::uint64_t contribution_limit = 8'000'000;

void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

struct RectangularPattern {
  Index dual_rows = 0;
  Index physical_columns = 0;
  std::vector<Index> starts, rows;

  std::span<const Index> column(Index index) const {
    return std::span(rows).subspan(starts[index], starts[index + 1] - starts[index]);
  }
};

RectangularPattern read_pattern(const char* path) {
  std::ifstream input(path);
  Index dual = 0, columns = 0, nnz = 0;
  require(bool(input >> dual >> columns >> nnz) && dual > 0 && dual <= columns &&
              columns <= structure_limit && dual <= nnz && nnz <= structure_limit,
          "矩形结构头无效或超过预算");
  RectangularPattern pattern{dual, columns - dual, std::vector<Index>(columns + 1),
                             std::vector<Index>(nnz)};
  for (auto& start : pattern.starts) require(bool(input >> start), "缺少矩形列指针");
  require(pattern.starts.front() == 0 && pattern.starts.back() == nnz &&
              std::is_sorted(pattern.starts.begin(), pattern.starts.end()),
          "矩形列指针无效");
  for (auto& row : pattern.rows) require(bool(input >> row), "缺少矩形行索引");
  input >> std::ws;
  require(input.eof(), "矩形结构有多余内容");

  std::vector<bool> regularizer_seen(dual);
  for (Index col = 0; col < columns; ++col) {
    const auto rows = pattern.column(col);
    Index previous = -1;
    for (const auto row : rows) {
      require(previous < row && row < dual, "矩形行索引越界、乱序或重复");
      previous = row;
    }
    if (col < pattern.physical_columns) continue;
    require(rows.size() == 1 && !regularizer_seen[rows.front()], "正则尾列不是逐行单项列");
    regularizer_seen[rows.front()] = true;
  }
  return pattern;
}

struct CholmodContext {
  cholmod_common common{};

  CholmodContext() {
    require(cholmod_l_start(&common) != 0, "CHOLMOD 初始化失败");
    common.print = 0;
  }
  ~CholmodContext() { cholmod_l_finish(&common); }
};

std::vector<Index> bisect(const RectangularPattern& pattern) {
  const auto dimension = pattern.dual_rows + pattern.physical_columns;
  const auto physical_nnz = pattern.starts[pattern.physical_columns];
  std::vector<Index> starts(dimension + 1);
  std::copy_n(pattern.starts.begin(), pattern.physical_columns + 1,
              starts.begin() + pattern.dual_rows);
  std::vector<Index> upper_rows(pattern.rows.begin(), pattern.rows.begin() + physical_nnz);
  cholmod_sparse graph{};
  graph.nrow = graph.ncol = static_cast<std::size_t>(dimension);
  graph.nzmax = upper_rows.size();
  graph.p = starts.data();
  graph.i = upper_rows.data();
  graph.stype = 1;  // 图是原 KKT 的上三角，禁止矩形 AAT 展开。
  graph.itype = CHOLMOD_LONG;
  graph.xtype = CHOLMOD_PATTERN;
  graph.dtype = CHOLMOD_DOUBLE;
  graph.sorted = graph.packed = 1;

  CholmodContext context;
  std::vector<Index> labels(dimension, -1);
  const auto count = cholmod_l_bisect(&graph, nullptr, 0, 1, labels.data(), &context.common);
  require(count >= 0 && context.common.status == CHOLMOD_OK, "CHOLMOD 二部图分隔失败");
  for (const auto label : labels) require(label >= 0 && label <= 2, "分隔标签非法");
  require(std::count(labels.begin(), labels.end(), 2) == count, "分隔节点计数不符");
  return labels;
}

struct Selection {
  std::array<std::size_t, 3> dual_part{}, primal_part{};
  std::vector<Index> retained;
  std::uint64_t assembly_contributions = 0;
  std::uint64_t input_nnz_upper = 0;
};

Selection select(const RectangularPattern& pattern, std::span<const Index> labels) {
  Selection result;
  result.assembly_contributions = result.input_nnz_upper = pattern.dual_rows;
  for (const auto label : labels.first(pattern.dual_rows)) ++result.dual_part[label];
  for (Index col = 0; col < pattern.physical_columns; ++col) {
    const auto primal_part = labels[pattern.dual_rows + col];
    ++result.primal_part[primal_part];
    bool left = false, right = false;
    const auto rows = pattern.column(col);
    for (const auto row : rows) {
      const auto dual_part = labels[row];
      require(dual_part == 2 || primal_part == 2 || dual_part == primal_part,
              "原二部图含跨内部区域的边");
      left |= dual_part == 0;
      right |= dual_part == 1;
    }
    const auto degree = static_cast<std::uint64_t>(rows.size());
    if (left && right) {
      result.retained.push_back(col);
      result.input_nnz_upper += 1 + degree;
      continue;
    }
    const auto pairs = degree ? degree * (degree - 1) / 2 : 0;
    result.input_nnz_upper += pairs;
    result.assembly_contributions += pairs + degree;
  }
  return result;
}

std::vector<Coordinate> make_core(const RectangularPattern& pattern, const Selection& selection) {
  std::vector<Coordinate> core;
  core.reserve(selection.input_nnz_upper);
  for (Index row = 0; row < pattern.dual_rows; ++row) core.emplace_back(row, row);
  auto next = selection.retained.begin();
  Index kept = pattern.dual_rows;
  for (Index col = 0; col < pattern.physical_columns; ++col) {
    const auto rows = pattern.column(col);
    if (next != selection.retained.end() && *next == col) {
      for (const auto row : rows) core.emplace_back(kept, row);
      core.emplace_back(kept, kept);
      ++kept;
      ++next;
      continue;
    }
    for (std::size_t high = 0; high < rows.size(); ++high)
      for (std::size_t low = 0; low < high; ++low) core.emplace_back(rows[high], rows[low]);
  }
  require(core.size() == selection.input_nnz_upper, "混合核心上界复算不符");
  std::sort(core.begin(), core.end());
  core.erase(std::unique(core.begin(), core.end()), core.end());
  return core;
}

template <class Integer>
void pack(Index dimension, std::span<const Coordinate> coordinates,
          std::vector<Integer>& starts, std::vector<Integer>& rows) {
  starts.assign(dimension + 1, 0);
  rows.resize(coordinates.size());
  for (std::size_t i = 0; i < coordinates.size(); ++i) {
    const auto [col, row] = coordinates[i];
    ++starts[col + 1];
    rows[i] = static_cast<Integer>(row);
  }
  for (Index i = 0; i < dimension; ++i) starts[i + 1] += starts[i];
}

struct Fill {
  Index nnz = 0;
  std::uint64_t scalar_work = 0;
  double amd_lnz = 0;
  bool within_budget = false;
};

Fill ordered_fill(Index dimension, std::vector<Coordinate> core) {
  std::vector<Index> permutation(dimension), inverse(dimension, -1);
  std::array<double, AMD_INFO> info{};
  {
    std::vector<Index> starts, rows;
    pack(dimension, core, starts, rows);
    require(amd_l_order(dimension, starts.data(), rows.data(), permutation.data(), nullptr,
                        info.data()) == AMD_OK, "混合核心 AMD 排序失败");
  }
  for (Index i = 0; i < dimension; ++i) {
    const auto index = permutation[i];
    require(index >= 0 && index < dimension && inverse[index] < 0, "AMD 排列非法");
    inverse[index] = i;
  }
  for (auto& [col, row] : core) {
    col = inverse[col];
    row = inverse[row];
    if (row > col) std::swap(col, row);
  }
  std::sort(core.begin(), core.end());
  std::vector<QDLDL_int> starts, rows, work(dimension), counts(dimension), etree(dimension);
  pack(dimension, core, starts, rows);
  const auto nnz = QDLDL_etree(static_cast<QDLDL_int>(dimension), starts.data(), rows.data(),
                              work.data(), counts.data(), etree.data());
  require(nnz >= 0, "混合核心精确 LDL 消元树失败");
  Fill result{static_cast<Index>(nnz) + dimension, 0, info[AMD_LNZ],
              nnz <= structure_limit - dimension};
  if (!result.within_budget) return result;
  Index count_total = 0;
  for (const auto count : counts) {
    const auto length = static_cast<std::uint64_t>(count) + 1;
    count_total += static_cast<Index>(length);
    result.scalar_work += length * length;
  }
  require(count_total == result.nnz, "混合核心精确 LDL 列计数不符");
  return result;
}

template <class Range>
void write_array(const Range& values) {
  std::cout << '[';
  bool separator = false;
  for (const auto value : values) {
    if (separator) std::cout << ',';
    std::cout << value;
    separator = true;
  }
  std::cout << ']';
}

void run(const RectangularPattern& pattern) {
  const auto labels = bisect(pattern);
  const auto selection = select(pattern, labels);
  const auto dimension = pattern.dual_rows + static_cast<Index>(selection.retained.size());
  const char* status = "ok";
  Fill fill;
  std::size_t actual_upper_nnz = 0;
  if (!selection.dual_part[0] || !selection.dual_part[1]) {
    status = "no_two_dual_interiors";
  } else if (selection.retained.empty()) {
    status = "no_mixed_core";
  } else if (selection.assembly_contributions > contribution_limit ||
             selection.input_nnz_upper > structure_limit) {
    status = "structure_budget";
  } else {
    auto core = make_core(pattern, selection);
    actual_upper_nnz = core.size();
    fill = ordered_fill(dimension, std::move(core));
    if (!fill.within_budget) status = "factor_budget";
  }

  std::cout << "{\"status\":\"" << status << "\",\"dual_rows\":" << pattern.dual_rows
            << ",\"physical_columns\":" << pattern.physical_columns << ",\"dual_parts\":";
  write_array(selection.dual_part);
  std::cout << ",\"primal_parts\":";
  write_array(selection.primal_part);
  std::cout << ",\"retained_columns\":";
  write_array(selection.retained);
  std::cout << ",\"core_dimension\":" << dimension
            << ",\"input_upper_nnz_bound\":" << selection.input_nnz_upper
            << ",\"numeric_pair_contributions\":" << selection.assembly_contributions
            << ",\"core_input_upper_nnz\":" << actual_upper_nnz
            << ",\"amd_lnz_offdiagonal_estimate\":" << fill.amd_lnz
            << ",\"exact_factor_nnz\":" << fill.nnz
            << ",\"exact_scalar_work\":" << fill.scalar_work << "}\n";
}

}  // namespace

int main(int argc, char** argv) {
  if (argc != 2) {
    std::cerr << "用法 separator_probe STRUCT.txt\n";
    return 2;
  }
  try {
    run(read_pattern(argv[1]));
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
