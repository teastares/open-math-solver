#include <cholmod.h>
#include <openblas/cblas.h>

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {

using Index = std::int64_t;
using Count = std::uint64_t;
using Clock = std::chrono::steady_clock;
constexpr Count capacity = 16'777'216;

void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

struct Context {
  Context() {
    require(cholmod_l_start(&common) != 0, "CHOLMOD 初始化失败");
    common.print = 0;
    common.error_handler = nullptr;
    common.supernodal = CHOLMOD_SUPERNODAL;
    common.nmethods = 1;
    common.method[0].ordering = CHOLMOD_NATURAL;
    common.postorder = 0;
    common.final_asis = 1;
    common.useGPU = 0;
    common.nthreads_max = 1;
    common.dbound = 0;
    common.sbound = 0;
    common.quick_return_if_not_posdef = 1;
  }

  Context(const Context&) = delete;
  Context& operator=(const Context&) = delete;

  ~Context() {
    cholmod_l_free_factor(&factor, &common);
    cholmod_l_finish(&common);
  }

  cholmod_common common{};
  cholmod_factor* factor = nullptr;
};

struct RectangularPattern {
  Index nrow;
  Index ncol;
  Index nnz;
  std::vector<Index> starts;
  std::vector<Index> rows;

  cholmod_sparse view() {
    cholmod_sparse matrix{};
    matrix.nrow = nrow;
    matrix.ncol = ncol;
    matrix.nzmax = nnz;
    matrix.p = starts.data();
    matrix.i = rows.data();
    matrix.stype = 0;
    matrix.itype = CHOLMOD_LONG;
    matrix.xtype = CHOLMOD_PATTERN;
    matrix.dtype = CHOLMOD_DOUBLE;
    matrix.sorted = 1;
    matrix.packed = 1;
    return matrix;
  }

  bool input_within_budget() const {
    return static_cast<Count>(nrow) <= capacity && static_cast<Count>(ncol) <= capacity &&
           static_cast<Count>(nnz) <= capacity;
  }

  void read_pattern(std::istream& input) {
    starts.resize(static_cast<std::size_t>(ncol) + 1);
    rows.resize(static_cast<std::size_t>(nnz));
    for (auto& value : starts) require(static_cast<bool>(input >> value), "矩形列指针输入不完整");
    for (auto& value : rows) require(static_cast<bool>(input >> value), "矩形行输入不完整");
    require(starts.front() == 0 && starts.back() == nnz && std::is_sorted(starts.begin(), starts.end()),
            "矩形列指针无效");
    std::string extra;
    require(!(input >> extra), "矩形结构包含额外输入");
    for (std::size_t col = 0; col + 1 < starts.size(); ++col) {
      Index previous = -1;
      for (Index k = starts[col]; k < starts[col + 1]; ++k) {
        const auto row = rows[k];
        require(previous < row && row < nrow, "矩形列的行索引无效或重复");
        previous = row;
      }
    }
  }

  void physically_permute(std::span<const Index> permutation) {
    std::vector<Index> inverse(nrow, -1);
    for (Index next = 0; next < nrow; ++next) {
      const Index previous = permutation[next];
      require(previous >= 0 && previous < nrow && inverse[previous] < 0, "COLAMD 行置换无效");
      inverse[previous] = next;
    }
    for (auto& row : rows) row = inverse[row];
    for (std::size_t col = 0; col + 1 < starts.size(); ++col)
      std::sort(rows.begin() + starts[col], rows.begin() + starts[col + 1]);
  }
};

struct ExactCounts {
  std::vector<Index> columns;
  Count lnz = 0;
  Count flops = 0;
};

ExactCounts exact_counts(cholmod_sparse& matrix, Context& context) {
  const auto n = matrix.nrow;
  std::vector<Index> parent(n), post(n), first(n), level(n);
  ExactCounts result{std::vector<Index>(n)};
  require(cholmod_l_analyze_ordering(&matrix, CHOLMOD_NATURAL, nullptr, nullptr, 0, parent.data(), post.data(),
          result.columns.data(), first.data(), level.data(), &context.common) &&
          context.common.status == CHOLMOD_OK, "CHOLMOD 精确列计数失败");
  for (std::size_t col = 0; col < n; ++col) {
    const auto count = result.columns[col];
    require(count >= 1 && static_cast<Count>(count) <= n - col, "CHOLMOD 精确列计数越界");
    result.lnz += static_cast<Count>(count);
  }
  require(context.common.lnz == static_cast<double>(result.lnz), "CHOLMOD 列计数总量不一致");
  if (result.lnz <= capacity) {
    for (const auto count : result.columns) result.flops += static_cast<Count>(count) * static_cast<Count>(count);
    require(context.common.fl == static_cast<double>(result.flops), "CHOLMOD 精确浮点量估算不一致");
  }
  return result;
}

struct Work {
  Count lower_slots = 0;
  Count potrf = 0;
  Count trsm = 0;
  Count syrk = 0;
  Count gemm = 0;
  Count syrk_slots = 0;
  Count gemm_slots = 0;
  Count updates = 0;
  Count max_width = 0;
  Count max_height = 0;

  Count times_three() const { return potrf + 3 * (trsm + syrk + gemm); }
};

Work estimate_work(std::span<const Index> super, std::span<const Index> pi, std::span<const Index> px,
                   std::span<const Index> rows) {
  require(super.front() == 0 && pi.front() == 0 && px.front() == 0 &&
          pi.back() == static_cast<Index>(rows.size()), "CHOLMOD 超节点指针不一致");
  const auto n = super.back();
  std::vector<Index> owner(n);
  Work result;
  for (std::size_t s = 0; s + 1 < super.size(); ++s) {
    require(super[s] < super[s + 1] && super[s + 1] <= n &&
            pi[s] < pi[s + 1] && pi[s + 1] <= pi.back() && px[s] < px[s + 1] && px[s + 1] <= px.back(),
            "CHOLMOD 超节点指针未单调");
    const Count width = super[s + 1] - super[s];
    const Count height = pi[s + 1] - pi[s];
    require(height >= width && width * height == static_cast<Count>(px[s + 1] - px[s]), "CHOLMOD 超节点矩形不一致");
    Index previous = -1;
    for (Count i = 0; i < height; ++i) {
      const Index row = rows[pi[s] + i];
      require(row > previous && row < n && (i >= width || row == super[s] + static_cast<Index>(i)),
              "CHOLMOD 超节点排序或对角前缀不同");
      previous = row;
    }
    std::fill(owner.begin() + super[s], owner.begin() + super[s + 1], static_cast<Index>(s));
    result.lower_slots += width * height - width * (width - 1) / 2;
    result.potrf += width * width * width;
    result.trsm += (height - width) * width * width;
    result.max_width = std::max(result.max_width, width);
    result.max_height = std::max(result.max_height, height);
  }
  for (std::size_t s = 0; s + 1 < super.size(); ++s) {
    const Count width = super[s + 1] - super[s];
    const Index end = pi[s + 1];
    for (Index offset = pi[s] + static_cast<Index>(width); offset < end;) {
      const auto target = owner[rows[offset]];
      require(target > static_cast<Index>(s), "超节点更新目标未在后续位置");
      const Index next = std::lower_bound(rows.begin() + offset, rows.begin() + end, super[target + 1]) - rows.begin();
      const Count top = next - offset, tail = end - next;
      const Count triangle = top * (top + 1) / 2, rectangle = top * tail;
      result.syrk += 2 * width * triangle;
      result.gemm += 2 * width * rectangle;
      result.syrk_slots += triangle;
      result.gemm_slots += rectangle;
      ++result.updates;
      offset = next;
    }
  }
  return result;
}

struct Windows {
  Index ordering = 0;
  Index permutation = 0;
  Index preflight = 0;
  Index analysis = 0;
  Index estimates = 0;
};

Index elapsed(Clock::time_point begin) {
  return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - begin).count();
}

void print_array(std::ostream& output, std::string_view key, std::span<const Index> values) {
  output << ",\"" << key << "\":[";
  for (std::size_t i = 0; i < values.size(); ++i) {
    if (i) output << ',';
    output << values[i];
  }
  output << ']';
}

void fields(std::ostream& output, const RectangularPattern& input, std::string_view method, const Windows& times,
            std::string_view status, std::string_view budget_scope, Index library_status) {
  output << "{\"dimension\":" << input.nrow << ",\"columns\":" << input.ncol << ",\"nnz\":" << input.nnz
         << ",\"method\":\"" << method << "\",\"status\":\"" << status << "\",\"budget_scope\":\"" << budget_scope
         << "\",\"cholmod_status\":" << library_status << ",\"structural_limit\":" << capacity
         << ",\"components\":0,\"ordering_ns\":" << times.ordering << ",\"permutation_ns\":" << times.permutation
         << ",\"preflight_ns\":" << times.preflight << ",\"analysis_ns\":" << times.analysis
         << ",\"estimates_ns\":" << times.estimates << ",\"openblas_threads\":" << openblas_get_num_threads();
}

void write_result(const char* path, const RectangularPattern& input, std::string_view method, const Windows& times,
                  std::string_view budget_scope, std::span<const Index> order = {}, const ExactCounts* counts = nullptr,
                  const cholmod_factor* symbolic = nullptr, const Work* work = nullptr) {
  require(!std::filesystem::exists(path), "结果文件已存在");
  std::ofstream output(path, std::ios::binary);
  require(output.is_open(), "无法创建符号重放结果");
  fields(output, input, method, times, work ? "ok" : "structural_budget", budget_scope, CHOLMOD_OK);
  if (counts) {
    output << ",\"lnz\":" << counts->lnz;
    if (counts->lnz <= capacity) output << ",\"fl\":" << counts->flops;
  }
  if (symbolic) output << ",\"xsize\":" << symbolic->xsize << ",\"maxcsize\":" << symbolic->maxcsize;
  if (work) {
    const auto length = symbolic->nsuper + 1;
    const auto* pi = static_cast<const Index*>(symbolic->pi);
    output << ",\"panel_work_3x\":" << work->times_three() << ",\"factor_work_times_three\":" << work->times_three()
           << ",\"lower_slots\":" << work->lower_slots << ",\"potrf_cubes\":" << work->potrf
           << ",\"trsm_flops\":" << work->trsm << ",\"syrk_flops\":" << work->syrk
           << ",\"gemm_flops\":" << work->gemm << ",\"syrk_slots\":" << work->syrk_slots
           << ",\"gemm_slots\":" << work->gemm_slots << ",\"updates\":" << work->updates
           << ",\"max_width\":" << work->max_width << ",\"max_height\":" << work->max_height
           << ",\"factor_nnz\":" << counts->lnz << ",\"nsuper\":" << symbolic->nsuper;
    print_array(output, "permutation", order);
    print_array(output, "super", {static_cast<const Index*>(symbolic->super), length});
    print_array(output, "pi", {pi, length});
    print_array(output, "px", {static_cast<const Index*>(symbolic->px), length});
    print_array(output, "s", {static_cast<const Index*>(symbolic->s), static_cast<std::size_t>(pi[symbolic->nsuper])});
    print_array(output, "colcount", counts->columns);
  }
  output << "}\n";
  output.close();
  require(output.good(), "无法写入完整的符号结果");
}

}  // namespace

int main(int argc, char** argv) {
  try {
    openblas_set_num_threads(1);
    require(openblas_get_num_threads() == 1, "实际 OpenBLAS 线程不为 1");
    if (argc == 2 && std::string_view(argv[1]) == "--identity") {
      int suite[3]{}, cholmod[3]{};
      SuiteSparse_version(suite);
      cholmod_version(cholmod);
      std::cout << "{\"suitesparse\":[" << suite[0] << ',' << suite[1] << ',' << suite[2]
                << "],\"cholmod\":[" << cholmod[0] << ',' << cholmod[1] << ',' << cholmod[2]
                << "],\"openblas_threads\":" << openblas_get_num_threads()
                << ",\"openblas_config\":\"" << openblas_get_config()
                << "\",\"openblas_core\":\"" << openblas_get_corename() << "\"}\n";
      return 0;
    }
    require(argc == 4, "用法：symbolic INPUT.txt OUTPUT.json natural|colamd");
    const std::string_view method = argv[3];
    require(method == "natural" || method == "colamd", "无效排序方法");
    require(!std::filesystem::exists(argv[2]), "结果文件已存在");
    std::ifstream source(argv[1]);
    RectangularPattern input{};
    require(static_cast<bool>(source >> input.nrow >> input.ncol >> input.nnz) &&
            input.nrow > 0 && input.ncol > 0 && input.nnz > 0, "矩形维度或非零数无效");
    Windows times;
    if (!input.input_within_budget()) {
      write_result(argv[2], input, method, times, "input");
      return 0;
    }
    input.read_pattern(source);

    auto matrix = input.view();
    std::vector<Index> order(matrix.nrow);
    if (method == "colamd") {
      Context ordering;
      ordering.common.current = 8;  // Locked CHOLMOD standard COLAMD knobs.
      auto begin = Clock::now();
      const bool ok = cholmod_l_colamd(&matrix, nullptr, 0, 0, order.data(), &ordering.common) != 0;
      times.ordering = elapsed(begin);
      require(ok && ordering.common.status == CHOLMOD_OK, "原矩形 COLAMD 排序失败");
      begin = Clock::now();
      input.physically_permute(order);
      times.permutation = elapsed(begin);
    } else {
      std::iota(order.begin(), order.end(), Index{0});
    }

    // Separate contexts prevent the preflight from warming the timed native analyze call.
    ExactCounts counts;
    {
      Context preflight;
      const auto begin = Clock::now();
      counts = exact_counts(matrix, preflight);
      times.preflight = elapsed(begin);
    }
    if (counts.lnz > capacity) {
      write_result(argv[2], input, method, times, "colcount", order, &counts);
      return 0;
    }

    Context analyze;
    auto begin = Clock::now();
    analyze.factor = cholmod_l_analyze(&matrix, &analyze.common);
    times.analysis = elapsed(begin);
    const auto* factor = analyze.factor;
    require(factor && analyze.common.status == CHOLMOD_OK && factor->n == matrix.nrow &&
            factor->is_super && factor->itype == CHOLMOD_LONG && factor->xtype == CHOLMOD_PATTERN &&
            factor->nsuper > 0 && factor->nsuper <= factor->n && factor->Perm && !factor->x &&
            factor->super && factor->pi && factor->px && factor->s && factor->ColCount,
            "CHOLMOD 原生 NATURAL 符号分析失败");
    const auto* factor_order = static_cast<const Index*>(factor->Perm);
    const auto* factor_counts = static_cast<const Index*>(factor->ColCount);
    const auto* super = static_cast<const Index*>(factor->super);
    const auto* pi = static_cast<const Index*>(factor->pi);
    const auto* px = static_cast<const Index*>(factor->px);
    const auto length = factor->nsuper + 1;
    const auto row_count = pi[factor->nsuper];
    require(super[factor->nsuper] == input.nrow && row_count > 0 &&
            static_cast<Count>(row_count) <= factor->ssize &&
            px[factor->nsuper] > 0 && static_cast<Count>(px[factor->nsuper]) == factor->xsize &&
            std::equal(counts.columns.begin(), counts.columns.end(), factor_counts) &&
            analyze.common.lnz == static_cast<double>(counts.lnz) &&
            analyze.common.fl == static_cast<double>(counts.flops), "精确预算预检与实际符号不同");
    for (Index old = 0; old < input.nrow; ++old) require(factor_order[old] == old, "实际分析改变物理行顺序");
    if (factor->xsize > capacity) {
      write_result(argv[2], input, method, times, "padded_xsize", order, &counts, factor);
      return 0;
    }

    begin = Clock::now();
    const auto work = estimate_work({super, length}, {pi, length}, {px, length},
                                    {static_cast<const Index*>(factor->s), static_cast<std::size_t>(row_count)});
    times.estimates = elapsed(begin);
    write_result(argv[2], input, method, times, "none", order, &counts, factor, &work);
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
