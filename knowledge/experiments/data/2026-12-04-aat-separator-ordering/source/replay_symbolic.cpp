#include <cholmod.h>

#include <algorithm>
#include <chrono>
#include <numeric>
#include <string_view>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using Index = std::int64_t;

void require(bool passed, const char* message) {
  if (!passed) throw std::runtime_error(message);
}

class Context {
 public:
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

  ~Context() {
    cholmod_l_free_factor(&factor, &common);
    cholmod_l_finish(&common);
  }

  Context(const Context&) = delete;
  Context& operator=(const Context&) = delete;

  cholmod_common common{};
  cholmod_factor* factor = nullptr;
};

Index read_index(std::istream& input) {
  Index value = 0;
  require(static_cast<bool>(input >> value), "矩形结构输入不完整");
  return value;
}

std::vector<Index> read_vector(std::istream& input, std::size_t size) {
  std::vector<Index> values(size);
  for (auto& value : values) value = read_index(input);
  return values;
}

void print_array(std::ostream& output, const char* key, const void* data, std::size_t count) {
  require(data || count == 0, "CHOLMOD 返回缺失数组");
  const auto* values = static_cast<const Index*>(data);
  output << ",\"" << key << "\":[";
  for (std::size_t i = 0; i < count; ++i) {
    if (i) output << ',';
    output << values[i];
  }
  output << ']';
}

}  // 匿名命名空间

int main(int argc, char** argv) {
  try {
    require(argc == 4, "用法：replay_symbolic 输入结构 结果文件 natural|metis|nesdis");
    const std::string_view method = argv[3];
    require(method == "natural" || method == "metis" || method == "nesdis", "无效排序方法");
    std::ifstream input(argv[1]);
    require(input.is_open(), "无法读取矩形结构");
    require(!std::filesystem::exists(argv[2]), "结果文件已存在");
    const Index nrow = read_index(input);
    const Index ncol = read_index(input);
    const Index nonzeros = read_index(input);
    require(nrow > 0 && ncol > 0 && nonzeros > 0, "矩形维度或非零数无效");
    const auto maximum = std::vector<Index>().max_size();
    require(static_cast<std::uint64_t>(ncol) < maximum &&
                static_cast<std::uint64_t>(nonzeros) <= maximum &&
                static_cast<std::uint64_t>(nrow) <= std::numeric_limits<std::size_t>::max(),
            "矩形索引超过平台范围");

    auto starts = read_vector(input, static_cast<std::size_t>(ncol) + 1);
    auto rows = read_vector(input, static_cast<std::size_t>(nonzeros));
    require(starts.front() == 0 && starts.back() == nonzeros && std::is_sorted(starts.begin(), starts.end()),
            "矩形列指针无效");
    std::string extra;
    require(!(input >> extra), "矩形结构包含额外输入");
    for (std::size_t col = 0; col + 1 < starts.size(); ++col) {
      Index previous = -1;
      for (Index offset = starts[col]; offset < starts[col + 1]; ++offset) {
        const Index row = rows[static_cast<std::size_t>(offset)];
        require(row > previous && row < nrow, "矩形列的行索引无效或重复");
        previous = row;
      }
    }

    cholmod_sparse matrix{};
    matrix.nrow = static_cast<std::size_t>(nrow);
    matrix.ncol = static_cast<std::size_t>(ncol);
    matrix.nzmax = rows.size();
    matrix.p = starts.data();
    matrix.i = rows.data();
    matrix.itype = CHOLMOD_LONG;
    matrix.xtype = CHOLMOD_PATTERN;
    matrix.dtype = CHOLMOD_DOUBLE;
    matrix.sorted = 1;
    matrix.packed = 1;

    using Clock = std::chrono::steady_clock;
    const auto before_order = Clock::now();
    std::vector<Index> order(matrix.nrow);
    std::iota(order.begin(), order.end(), Index{0});
    Index components = 0;
    if (method != "natural") {
      Context ordering;
      if (method == "nesdis") {
        // 使用锁定上游的标准 NESDIS 参数，不走 analyze 的隐式回退。
        ordering.common.current = 3;
        std::vector<Index> parent(matrix.nrow), membership(matrix.nrow);
        components = cholmod_l_nested_dissection(&matrix, nullptr, 0, order.data(), parent.data(),
            membership.data(), &ordering.common);
        require(components > 0 && ordering.common.status == CHOLMOD_OK, "NESDIS 排序失败");
      } else {
        ordering.common.current = 2;
        require(cholmod_l_metis(&matrix, nullptr, 0, 0, order.data(), &ordering.common) &&
            ordering.common.status == CHOLMOD_OK, "METIS 排序失败");
      }
    }
    const auto after_order = Clock::now();
    if (method != "natural") {
      std::vector<Index> inverse(matrix.nrow, -1);
      for (std::size_t i = 0; i < order.size(); ++i) {
        require(order[i] >= 0 && order[i] < nrow && inverse[static_cast<std::size_t>(order[i])] < 0, "返回的行排列无效");
        inverse[static_cast<std::size_t>(order[i])] = static_cast<Index>(i);
      }
      for (auto& row : rows) row = inverse[static_cast<std::size_t>(row)];
      for (std::size_t col = 0; col < matrix.ncol; ++col)
        std::sort(rows.begin() + starts[col], rows.begin() + starts[col + 1]);
    }
    const auto after_permute = Clock::now();
    Context context;
    context.factor = cholmod_l_analyze(&matrix, &context.common);
    const auto after_analyze = Clock::now();
    const auto duration = [](auto first, auto last) {
      return std::chrono::duration_cast<std::chrono::nanoseconds>(last - first).count();
    };
    const auto* result = context.factor;
    require(result && context.common.status == CHOLMOD_OK && result->n == matrix.nrow &&
                result->is_super && result->itype == CHOLMOD_LONG && result->nsuper > 0 && result->Perm &&
                result->super && result->pi && result->px && result->ColCount,
            "CHOLMOD 符号重放失败");
    const auto* permutation = static_cast<const Index*>(result->Perm);
    for (Index i = 0; i < nrow; ++i) require(permutation[i] == i, "CHOLMOD 改变了输入排序");
    const auto* row_offsets = static_cast<const Index*>(result->pi);
    require(row_offsets[result->nsuper] >= 0 && static_cast<std::size_t>(row_offsets[result->nsuper]) <= result->ssize,
            "CHOLMOD 行结构长度无效");

    std::ofstream output(argv[2], std::ios::out | std::ios::binary);
    require(output.is_open(), "无法创建符号重放结果");
    output << "{\"dimension\":" << nrow << ",\"xsize\":" << result->xsize
           << ",\"maxcsize\":" << result->maxcsize;
    output << ",\"method\":\"" << method << "\",\"components\":" << components
           << ",\"ordering_ns\":" << duration(before_order, after_order)
           << ",\"permutation_ns\":" << duration(after_order, after_permute)
           << ",\"analysis_ns\":" << duration(after_permute, after_analyze);
    print_array(output, "permutation", order.data(), order.size());
    print_array(output, "super", result->super, result->nsuper + 1);
    print_array(output, "pi", result->pi, result->nsuper + 1);
    print_array(output, "px", result->px, result->nsuper + 1);
    print_array(output, "s", result->s, static_cast<std::size_t>(row_offsets[result->nsuper]));
    print_array(output, "colcount", result->ColCount, result->n);
    output << "}\n";
    output.close();
    require(output.good(), "无法写入完整符号重放结果");
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}

