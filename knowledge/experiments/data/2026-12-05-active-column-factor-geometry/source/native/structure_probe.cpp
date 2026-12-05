#include <cholmod.h>

#include <algorithm>
#include <array>
#include <bit>
#include <bitset>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

namespace {

using Index = std::int64_t;
using Count = std::uint64_t;
constexpr std::size_t structural_budget = 16'777'216;
constexpr Count pair_budget = 500'000'000;
constexpr std::array<std::size_t, 3> widths{32, 64, 128};

void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

template <class T>
std::vector<T> read_array(std::istream& input, std::size_t count) {
  std::vector<T> data(count);
  const auto bytes = static_cast<std::streamsize>(count * sizeof(T));
  if (bytes != 0) {
    input.read(reinterpret_cast<char*>(data.data()), bytes);
    require(input.gcount() == bytes, "冻结输入的数组不完整");
  }
  return data;
}

struct Capture {
  std::size_t n, m, nnz, epoch;
  std::vector<Index> starts, rows;
};

Capture read_capture(const char* path) {
  static_assert(std::endian::native == std::endian::little);
  std::ifstream input(path, std::ios::binary);
  require(input.is_open(), "无法打开第 211 轮矩形");
  std::array<char, 8> magic{};
  input.read(magic.data(), static_cast<std::streamsize>(magic.size()));
  require(std::string_view(magic.data(), magic.size()) == "R211NUM1", "矩形来源格式不符");
  const auto header = read_array<Count>(input, 4);
  const auto [n, m, nnz, epoch] = std::array{header[0], header[1], header[2], header[3]};
  require(n > 0 && m >= n && m <= structural_budget && nnz >= n &&
              nnz <= structural_budget && epoch > 0,
          "矩形维数或成功世代超出冻结输入范围");
  Capture capture{n, m, nnz, epoch, read_array<Index>(input, m + 1),
                  read_array<Index>(input, nnz)};
  require(capture.starts.front() == 0 && capture.starts.back() == static_cast<Index>(nnz) &&
              std::is_sorted(capture.starts.begin(), capture.starts.end()),
          "矩形 CSC 列边界无效");
  for (std::size_t col = 0; col < capture.m; ++col) {
    Index previous = -1;
    for (Index at = capture.starts[col]; at < capture.starts[col + 1]; ++at) {
      const Index row = capture.rows[static_cast<std::size_t>(at)];
      require(previous < row && row < static_cast<Index>(n), "矩形 CSC 行列未严格排序");
      previous = row;
    }
  }
  // 符号探针只读结构。校验数值与三个右端的原件长度，不读取其浮点数据。
  const std::streamoff expected_bytes = 40 + 8 * static_cast<std::streamoff>(m + 1 + 2 * nnz + 3 * n);
  input.seekg(0, std::ios::end);
  require(input && input.tellg() == expected_bytes, "冻结输入的完整文件长度不符");
  return capture;
}

struct CholmodGuard {
  cholmod_common common{};
  cholmod_factor* factor = nullptr;
  CholmodGuard() { require(cholmod_l_start(&common) != 0, "CHOLMOD 初始化失败"); }
  ~CholmodGuard() {
    cholmod_l_free_factor(&factor, &common);
    cholmod_l_finish(&common);
  }
  CholmodGuard(const CholmodGuard&) = delete;
  CholmodGuard& operator=(const CholmodGuard&) = delete;
};

struct Pattern {
  std::vector<Index> super, pi, px, rows, col_counts;
  std::vector<std::size_t> col_begin, col_end;
  Count lower_entries = 0;
  Count padded_scalar_work = 0;
  Count mathematical_entries = 0;
  Count mathematical_scalar_work = 0;
  Count max_cols = 0;
  Count max_rows = 0;
  std::size_t storage_rectangular = 0;
};

std::vector<Index> copy_indices(const void* input, std::size_t count) {
  require(input != nullptr, "CHOLMOD 符号因子的数组缺失");
  const auto* first = static_cast<const Index*>(input);
  return {first, first + count};
}

Pattern analyze(Capture& capture, bool exact) {
  CholmodGuard library;
  auto& common = library.common;
  common.print = 0;
  common.error_handler = nullptr;
  common.supernodal = CHOLMOD_SUPERNODAL;
  common.nmethods = 1;
  common.method[0].ordering = CHOLMOD_NATURAL;
  common.postorder = 0;
  common.final_asis = 1;
  common.useGPU = 0;
  common.nthreads_max = 1;
  if (exact) {
    // 禁止引入新零槽。上游仍允许不改变因子非零结构的超节点合并。
    std::fill(std::begin(common.nrelax), std::end(common.nrelax), 0);
    std::fill(std::begin(common.zrelax), std::end(common.zrelax), 0.0);
  }

  cholmod_sparse matrix{};
  matrix.nrow = capture.n;
  matrix.ncol = capture.m;
  matrix.nzmax = capture.nnz;
  matrix.p = capture.starts.data();
  matrix.i = capture.rows.data();
  matrix.itype = CHOLMOD_LONG;
  matrix.xtype = CHOLMOD_PATTERN;
  matrix.dtype = CHOLMOD_DOUBLE;
  matrix.sorted = matrix.packed = 1;
  library.factor = cholmod_l_analyze(&matrix, &common);
  const auto* const f = library.factor;
  require(f && common.status == CHOLMOD_OK && f->itype == CHOLMOD_LONG && f->is_super &&
              f->xtype == CHOLMOD_PATTERN && f->n == capture.n &&
              f->nsuper > 0 && f->nsuper <= f->n && f->xsize <= structural_budget &&
              f->ssize <= structural_budget,
          "固定自然顺序的 CHOLMOD 符号分析失败或存储超限");
  const auto* permutation = static_cast<const Index*>(f->Perm);
  require(permutation != nullptr, "CHOLMOD 符号排列缺失");
  for (std::size_t i = 0; i < f->n; ++i) {
    require(permutation[i] == static_cast<Index>(i), "符号分析改变了冻结的物理行序");
  }

  Pattern result;
  result.super = copy_indices(f->super, f->nsuper + 1);
  result.pi = copy_indices(f->pi, f->nsuper + 1);
  result.px = copy_indices(f->px, f->nsuper + 1);
  result.rows = copy_indices(f->s, f->ssize);
  result.col_counts = copy_indices(f->ColCount, capture.n);
  result.col_begin.resize(f->n);
  result.col_end.resize(f->n);
  result.storage_rectangular = f->xsize;
  require(result.super.front() == 0 && result.super.back() == static_cast<Index>(f->n) &&
              result.pi.front() == 0 && result.pi.back() == static_cast<Index>(f->ssize) &&
              result.px.front() == 0 && result.px.back() == static_cast<Index>(f->xsize),
          "符号数组的范围端点不符");

  for (std::size_t s = 0; s < f->nsuper; ++s) {
    const Index col0 = result.super[s], col1 = result.super[s + 1];
    const Index row0 = result.pi[s], row1 = result.pi[s + 1];
    require(0 <= col0 && col0 < col1 && col1 <= static_cast<Index>(f->n) &&
                0 <= row0 && row0 < row1 && row1 <= static_cast<Index>(f->ssize),
            "超节点的行列边界无效");
    const auto columns = static_cast<Count>(col1 - col0);
    const auto rows = static_cast<Count>(row1 - row0);
    require(columns <= rows &&
                result.px[s + 1] - result.px[s] == static_cast<Index>(columns * rows),
            "CHOLMOD 超节点形状与保存的矩形偏移不符");
    result.max_cols = std::max(result.max_cols, columns);
    result.max_rows = std::max(result.max_rows, rows);
    Index previous = -1;
    for (Index at = row0; at < row1; ++at) {
      const auto row = result.rows[static_cast<std::size_t>(at)];
      require(row > previous && row < static_cast<Index>(f->n), "超节点行不严格升序");
      previous = row;
    }

    for (Index col = col0; col < col1; ++col) {
      const auto j = static_cast<std::size_t>(col);
      const auto diagonal = static_cast<std::size_t>(row0 + col - col0);
      const auto math = result.col_counts[j];
      const auto padded = row1 - static_cast<Index>(diagonal);
      require(result.rows[diagonal] == col && math >= 1 && math <= padded &&
                  (!exact || padded == math),
              "列对角、原符号计数或无填充行模式不符");
      result.col_begin[j] = diagonal;
      result.col_end[j] = static_cast<std::size_t>(row1);
      result.lower_entries += static_cast<Count>(padded);
      result.padded_scalar_work += static_cast<Count>(padded) * static_cast<Count>(padded);
      result.mathematical_entries += static_cast<Count>(math);
      result.mathematical_scalar_work += static_cast<Count>(math) * static_cast<Count>(math);
    }
  }
  require(common.lnz == static_cast<double>(result.mathematical_entries) &&
              common.fl == static_cast<double>(result.mathematical_scalar_work),
          "原库 lnz/fl 与独立的逐列符号计数不符");
  return result;
}

void verify_layouts(const Pattern& stock, const Pattern& exact) {
  require(stock.col_counts == exact.col_counts && stock.lower_entries >= exact.lower_entries,
          "两路符号分析的实际非零数不一致");
  for (std::size_t col = 0; col < exact.col_counts.size(); ++col) {
    require(std::includes(stock.rows.begin() + stock.col_begin[col],
                          stock.rows.begin() + stock.col_end[col],
                          exact.rows.begin() + exact.col_begin[col],
                          exact.rows.begin() + exact.col_end[col]),
            "正式超节点未覆盖无填充的 Cholesky 行模式");
  }
}

struct Work {
  Count potrf = 0, trsm = 0, syrk = 0, gemm = 0;
  Count total() const { return potrf + trsm + syrk + gemm; }
  Work& operator+=(const Work& part) {
    potrf += part.potrf;
    trsm += part.trsm;
    syrk += part.syrk;
    gemm += part.gemm;
    return *this;
  }
};

constexpr Count sum_squares(Count count) {
  return count * (count + 1) * (2 * count + 1) / 6;
}

struct Tile {
  std::bitset<widths.back()> active_rows, active_cols;
  Count entries = 0;
  Count ready = 0;
};

struct Bank {
  std::map<std::size_t, Tile> blocks;
  Work scalar, dense, compact;
  Count trsm_tasks = 0, syrk_tasks = 0, gemm_tasks = 0, no_common_source_pairs = 0;
  Count potrf_level = 0, max_trsm_level = 0, max_update_level = 0;
};

struct Tiling {
  explicit Tiling(std::size_t order, std::size_t width)
      : n(order), tile_width(width), banks(1 + (n - 1) / tile_width) {}

  const std::size_t n, tile_width;
  std::vector<Bank> banks;
  Work scalar, dense, compact;
  Count full_rectangular_slots = 0, full_lower_slots = 0, compact_column_slots = 0;
  Count active_tiles = 0, diagonal_tiles = 0, off_diagonal_tiles = 0;
  Count trsm_tasks = 0, syrk_tasks = 0, gemm_tasks = 0, no_common_source_pairs = 0;
  Count graph_depth = 0, serial_bank_layers = 0;

  Count extent(std::size_t tile) const {
    return std::min(tile_width, n - tile * tile_width);
  }

  void insert_column(std::size_t col, const Index* first, const Index* last) {
    const std::size_t bank_id = col / tile_width;
    auto& bank = banks[bank_id];
    Count diagonal_group = 0, previous_off_rows = 0;
    while (first != last) {
      const auto start_row = static_cast<std::size_t>(*first);
      const std::size_t row_tile = start_row / tile_width;
      auto& block = bank.blocks[row_tile];
      block.active_cols.set(col % tile_width);
      Count touched = 0;
      do {
        block.active_rows.set(static_cast<std::size_t>(*first) % tile_width);
        ++block.entries;
        ++touched;
        ++first;
      } while (first != last && static_cast<std::size_t>(*first) / tile_width == row_tile);
      if (row_tile == bank_id) {
        diagonal_group = touched;
      } else {
        bank.scalar.syrk += touched * (touched + 1);
        bank.scalar.gemm += 2 * touched * previous_off_rows;
        previous_off_rows += touched;
      }
    }
    require(diagonal_group > 0, "瓦片的对角列丢失");
    bank.scalar.potrf += diagonal_group * diagonal_group;
    bank.scalar.trsm += previous_off_rows * (2 * diagonal_group - 1);
  }

  void analyze_tasks() {
    Count pair_checks = 0;
    for (std::size_t k = 0; k < banks.size(); ++k) {
      auto& bank = banks[k];
      const auto order = extent(k);
      auto diagonal = bank.blocks.find(k);
      require(diagonal != bank.blocks.end() && diagonal == bank.blocks.begin(),
              "缺少瓦片主对角块");
      require(diagonal->second.active_rows.count() == order &&
                  diagonal->second.active_cols.count() == order,
              "瓦片主对角块覆盖不全");
      bank.potrf_level = ++diagonal->second.ready;
      bank.dense.potrf = bank.compact.potrf = sum_squares(order);
      ++diagonal_tiles;
      ++active_tiles;
      full_rectangular_slots += order * order;
      full_lower_slots += order * (order + 1) / 2;
      compact_column_slots += order * order;

      const auto off = std::next(diagonal);
      for (auto at = off; at != bank.blocks.end(); ++at) {
        const auto height = extent(at->first);
        const auto active = static_cast<Count>(at->second.active_cols.count());
        const auto active_rows = static_cast<Count>(at->second.active_rows.count());
        require(active > 0 && active <= order && active_rows > 0 && active_rows <= height &&
                    at->second.entries <= active * active_rows,
                "活动瓦片的实际行列支撑不符");
        ++active_tiles;
        ++off_diagonal_tiles;
        ++bank.trsm_tasks;
        full_rectangular_slots += height * order;
        full_lower_slots += height * order;
        compact_column_slots += height * active;
        bank.dense.trsm += height * order * order;
        bank.compact.trsm += height * active * active;
        at->second.ready = 1 + std::max(at->second.ready, bank.potrf_level);
        bank.max_trsm_level = std::max(bank.max_trsm_level, at->second.ready);
      }

      // 同一消元瓦片列内的两块只有共用至少一个实际标量列才产生更新。
      // 任务深度按每项耗时为 1 且同一目标块的更新串行计算。
      for (auto left = off; left != bank.blocks.end(); ++left) {
        const auto row_i = left->first;
        const auto height_i = extent(row_i);
        for (auto right = off; right != std::next(left); ++right) {
          require(++pair_checks <= pair_budget, "超出固定结构探针的瓦片候选对预算");
          const auto row_j = right->first;
          const auto shared = static_cast<Count>(
              (left->second.active_cols & right->second.active_cols).count());
          if (shared == 0) {
            ++bank.no_common_source_pairs;
            continue;
          }
          const auto target = banks[row_j].blocks.find(row_i);
          require(target != banks[row_j].blocks.end(),
                  "实际有交集的更新缺少 Cholesky 目标块");
          if (row_i == row_j) {
            const auto pair_slots = height_i * (height_i + 1);
            bank.dense.syrk += order * pair_slots;
            bank.compact.syrk += shared * pair_slots;
            ++bank.syrk_tasks;
          } else {
            const auto pair_slots = 2 * height_i * extent(row_j);
            bank.dense.gemm += order * pair_slots;
            bank.compact.gemm += shared * pair_slots;
            ++bank.gemm_tasks;
          }
          target->second.ready = 1 + std::max({target->second.ready, left->second.ready,
                                               right->second.ready});
          bank.max_update_level = std::max(bank.max_update_level, target->second.ready);
        }
      }
      const bool has_update = bank.syrk_tasks + bank.gemm_tasks > 0;
      serial_bank_layers += 1 + (bank.trsm_tasks > 0) + has_update;
      graph_depth = std::max({graph_depth, bank.potrf_level, bank.max_trsm_level,
                             bank.max_update_level});
      trsm_tasks += bank.trsm_tasks;
      syrk_tasks += bank.syrk_tasks;
      gemm_tasks += bank.gemm_tasks;
      no_common_source_pairs += bank.no_common_source_pairs;
      require(bank.dense.total() >= bank.compact.total() &&
                  bank.compact.total() >= bank.scalar.total(),
              "活动列的稠密算术代理与标量图不一致");
      scalar += bank.scalar;
      dense += bank.dense;
      compact += bank.compact;
    }
  }

};

Tiling tile_pattern(const Pattern& exact, std::size_t width) {
  Tiling tiling(exact.col_counts.size(), width);
  for (std::size_t col = 0; col < exact.col_counts.size(); ++col) {
    tiling.insert_column(col, exact.rows.data() + exact.col_begin[col],
                        exact.rows.data() + exact.col_end[col]);
  }
  tiling.analyze_tasks();
  require(tiling.scalar.total() == exact.mathematical_scalar_work &&
              tiling.full_rectangular_slots >= tiling.compact_column_slots,
          "瓦片的精确标量工作或存储账本未闭合");
  return tiling;
}

Capture fixture() {
  constexpr std::size_t n = 137;
  const std::vector<std::pair<Index, Index>> edges{
      {0, 33}, {1, 67}, {2, 34}, {2, 97}, {3, 6}, {6, 131}, {97, 130},
      {126, 127}, {127, 128}, {128, 136}};
  Capture result{n, n + edges.size(), n + 2 * edges.size(), 0, {0}, {}};
  for (const auto& [lo, hi] : edges) {
    result.rows.push_back(lo);
    result.rows.push_back(hi);
    result.starts.push_back(static_cast<Index>(result.rows.size()));
  }
  for (std::size_t row = 0; row < n; ++row) {
    result.rows.push_back(static_cast<Index>(row));
    result.starts.push_back(static_cast<Index>(result.rows.size()));
  }
  return result;
}

void check_fixture(const Capture& capture, const Pattern& exact) {
  std::vector<std::vector<bool>> graph(capture.n, std::vector<bool>(capture.n));
  for (std::size_t c = 0; c < capture.m; ++c) {
    for (Index i = capture.starts[c]; i < capture.starts[c + 1]; ++i) {
      for (Index j = i; j < capture.starts[c + 1]; ++j) {
        const auto a = static_cast<std::size_t>(capture.rows[static_cast<std::size_t>(i)]);
        const auto b = static_cast<std::size_t>(capture.rows[static_cast<std::size_t>(j)]);
        graph[a][b] = true;
      }
    }
  }
  for (std::size_t j = 0; j < capture.n; ++j) {
    std::vector<Index> expected;
    for (std::size_t i = j; i < capture.n; ++i) {
      if (graph[j][i]) expected.push_back(static_cast<Index>(i));
    }
    require(std::equal(expected.begin(), expected.end(), exact.rows.begin() + exact.col_begin[j],
                       exact.rows.begin() + exact.col_end[j]),
            "独立布尔图消元与 CHOLMOD 无填充列不符");
    for (std::size_t a = 1; a < expected.size(); ++a) {
      for (std::size_t b = a; b < expected.size(); ++b) {
        graph[static_cast<std::size_t>(expected[a])][static_cast<std::size_t>(expected[b])] = true;
      }
    }
  }
}

void dump_work(std::ostream& out, const Work& work) {
  out << "{\"potrf\":" << work.potrf << ",\"trsm\":" << work.trsm << ",\"syrk\":" << work.syrk
      << ",\"gemm\":" << work.gemm << ",\"total\":" << work.total() << '}';
}

void dump_pattern_summary(std::ostream& out, const Pattern& pattern) {
  out << "{\"supernodes\":" << pattern.super.size() - 1
      << ",\"rectangular_slots\":" << pattern.storage_rectangular
      << ",\"lower_slots\":" << pattern.lower_entries
      << ",\"exact_nnz\":" << pattern.mathematical_entries
      << ",\"exact_scalar_work\":" << pattern.mathematical_scalar_work
      << ",\"padded_scalar_work\":" << pattern.padded_scalar_work
      << ",\"max_panel_cols\":" << pattern.max_cols << ",\"max_panel_rows\":" << pattern.max_rows << '}';
}

void dump_indices(std::ostream& out, const std::vector<Index>& values) {
  out << '[';
  for (std::size_t i = 0; i < values.size(); ++i) {
    if (i != 0) out << ',';
    out << values[i];
  }
  out << ']';
}

void dump_pattern(std::ostream& out, const Pattern& pattern) {
  out << "{\"super\":";
  dump_indices(out, pattern.super);
  out << ",\"pi\":";
  dump_indices(out, pattern.pi);
  out << ",\"px\":";
  dump_indices(out, pattern.px);
  out << ",\"rows\":";
  dump_indices(out, pattern.rows);
  out << ",\"col_counts\":";
  dump_indices(out, pattern.col_counts);
  out << '}';
}

void dump_support(std::ostream& out, const std::bitset<widths.back()>& support) {
  // 从左到右为局部索引 0..127，1 表示该局部行或列至少有一处符号非零。
  out << '"';
  for (std::size_t index = 0; index < support.size(); ++index) {
    out << (support.test(index) ? '1' : '0');
  }
  out << '"';
}

void dump_tiling(std::ostream& out, const Tiling& tiles) {
  out << "{\"width\":" << tiles.tile_width << ",\"tile_axis\":" << tiles.banks.size()
      << ",\"active_tiles\":" << tiles.active_tiles << ",\"diagonal_tiles\":" << tiles.diagonal_tiles
      << ",\"off_diagonal_tiles\":" << tiles.off_diagonal_tiles
      << ",\"full_rectangular_slots\":" << tiles.full_rectangular_slots
      << ",\"full_lower_slots\":" << tiles.full_lower_slots
      << ",\"active_column_slots\":" << tiles.compact_column_slots
      << ",\"scalar_work\":";
  dump_work(out, tiles.scalar);
  out << ",\"full_tile_work\":";
  dump_work(out, tiles.dense);
  out << ",\"active_column_work\":";
  dump_work(out, tiles.compact);
  out << ",\"tasks\":{\"potrf\":" << tiles.diagonal_tiles << ",\"trsm\":" << tiles.trsm_tasks
      << ",\"syrk\":" << tiles.syrk_tasks << ",\"gemm\":" << tiles.gemm_tasks
      << ",\"no_common_source_pairs\":" << tiles.no_common_source_pairs
      << ",\"structural_depth\":" << tiles.graph_depth
      << ",\"serial_bank_layers\":" << tiles.serial_bank_layers << "},\"banks\":[";
  for (std::size_t col = 0; col < tiles.banks.size(); ++col) {
    if (col != 0) out << ',';
    const auto& bank = tiles.banks[col];
    out << "{\"tile_col\":" << col << ",\"diag_width\":" << tiles.extent(col)
        << ",\"diag_exact_nnz\":" << bank.blocks.begin()->second.entries
        << ",\"potrf_level\":" << bank.potrf_level << ",\"max_trsm_level\":" << bank.max_trsm_level
        << ",\"max_update_level\":" << bank.max_update_level << ",\"trsm_tasks\":" << bank.trsm_tasks
        << ",\"syrk_tasks\":" << bank.syrk_tasks << ",\"gemm_tasks\":" << bank.gemm_tasks
        << ",\"no_common_source_pairs\":" << bank.no_common_source_pairs << ",\"scalar_work\":";
    dump_work(out, bank.scalar);
    out << ",\"full_tile_work\":";
    dump_work(out, bank.dense);
    out << ",\"active_column_work\":";
    dump_work(out, bank.compact);
    out << ",\"target_tiles\":[";
    bool first = true;
    for (const auto& [row, block] : bank.blocks) {
      if (!first) out << ',';
      first = false;
      out << "{\"tile_row\":" << row << ",\"rows\":" << tiles.extent(row)
          << ",\"cols\":" << tiles.extent(col) << ",\"exact_nnz\":" << block.entries
          << ",\"active_rows\":" << block.active_rows.count()
          << ",\"active_columns\":" << block.active_cols.count() << ",\"row_support\":";
      dump_support(out, block.active_rows);
      out << ",\"column_support\":";
      dump_support(out, block.active_cols);
      out << '}';
    }
    out << "]}";
  }
  out << "]}";
}

}  // namespace

int main(int argc, char* argv[]) {
  try {
    require(argc == 3, "用法 structure_probe CAPTURE.bin REPORT.json 或 structure_probe --fixture REPORT.json");
    const bool self_test = std::string_view(argv[1]) == "--fixture";
    require(!std::filesystem::exists(argv[2]), "拒绝覆盖已有结构探针报告");
    auto capture = self_test ? fixture() : read_capture(argv[1]);
    const auto stock = analyze(capture, false);
    const auto exact = analyze(capture, true);
    verify_layouts(stock, exact);
    if (self_test) check_fixture(capture, exact);
    std::vector<Tiling> tilings;
    tilings.reserve(widths.size());
    for (const auto width : widths) tilings.push_back(tile_pattern(exact, width));
    if (self_test) {
      require(tilings.front().off_diagonal_tiles > 0 && tilings.front().gemm_tasks > 0 &&
                  tilings.front().no_common_source_pairs > 0 &&
                  tilings.front().active_tiles > tilings.back().active_tiles,
              "夹具未覆盖非对角瓦片、共用列更新与无交集分支");
    }
    std::ofstream out(argv[2], std::ios::binary);
    require(out.is_open(), "无法创建结构探针报告");
    out << "{\"round\":246,\"status\":\"ok\",\"passed\":true,\"timed\":false,\"fixture\":"
        << (self_test ? "true" : "false") << ",\"nrow\":" << capture.n << ",\"ncol\":" << capture.m
        << ",\"nnz\":" << capture.nnz << ",\"epoch\":" << capture.epoch << ",\"stock\":";
    dump_pattern_summary(out, stock);
    out << ",\"exact\":";
    dump_pattern_summary(out, exact);
    out << ",\"stock_pattern\":";
    dump_pattern(out, stock);
    out << ",\"exact_pattern\":";
    dump_pattern(out, exact);
    out << ",\"tiles\":[";
    for (std::size_t i = 0; i < tilings.size(); ++i) {
      if (i != 0) out << ',';
      dump_tiling(out, tilings[i]);
    }
    out << "]}\n";
    out.close();
    require(out.good(), "无法写入完整结构探针报告");
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}

