#include "solver/detail/leaf_normal_cholesky.hpp"
#include "solver/detail/leaf_normal_live.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#if defined(_WIN32)
#include <io.h>
#else
#include <unistd.h>
#endif

namespace {
using Kernel = solver::detail::LeafNormalCholesky;
using Index = std::int64_t;
using Wide = long double;

std::size_t assertions = 0;
void require(bool condition, const std::string& message) {
  ++assertions;
  if (!condition) throw std::runtime_error(message);
}

struct Edge {
  std::size_t a, b;
  double coefficient;
};
struct Fixture {
  std::vector<std::int8_t> signs;
  std::vector<Index> starts, rows;
  std::vector<double> values;
};

Fixture assemble(const std::vector<std::int8_t>& signs, const std::vector<Edge>& edges,
    std::mt19937& random) {
  std::vector<std::size_t> permutation(signs.size());
  std::iota(permutation.begin(), permutation.end(), 0);
  std::shuffle(permutation.begin(), permutation.end(), random);
  Fixture fixture;
  fixture.signs.resize(signs.size());
  std::vector<double> diagonal(signs.size(), 2.0);
  std::vector<std::vector<std::pair<Index, double>>> columns(signs.size());
  for (std::size_t i = 0; i < signs.size(); ++i) fixture.signs[permutation[i]] = signs[i];
  for (const auto edge : edges) {
    require(signs[edge.a] != signs[edge.b], "夹具必须为有符号二部图");
    const auto a = permutation[edge.a], b = permutation[edge.b];
    columns[std::max(a, b)].push_back({static_cast<Index>(std::min(a, b)), edge.coefficient});
    diagonal[a] += std::abs(edge.coefficient);
    diagonal[b] += std::abs(edge.coefficient);
  }
  fixture.starts.push_back(0);
  for (std::size_t col = 0; col < columns.size(); ++col) {
    auto& column = columns[col];
    std::sort(column.begin(), column.end());
    for (const auto [row, value] : column) {
      fixture.rows.push_back(row);
      fixture.values.push_back(value);
    }
    fixture.rows.push_back(static_cast<Index>(col));
    fixture.values.push_back(diagonal[col] * fixture.signs[col]);
    fixture.starts.push_back(static_cast<Index>(fixture.rows.size()));
  }
  return fixture;
}

std::unique_ptr<Kernel> create(const Fixture& fixture, const Kernel::Budget& budget = {}) {
  return Kernel::create(fixture.signs.size(), fixture.starts, fixture.rows, fixture.signs, budget);
}

std::vector<Wide> dense(const Fixture& fixture) {
  const auto n = fixture.signs.size();
  std::vector<Wide> matrix(n * n, 0);
  for (std::size_t col = 0; col < n; ++col) {
    for (Index entry = fixture.starts[col]; entry < fixture.starts[col + 1]; ++entry) {
      const auto source = static_cast<std::size_t>(entry);
      const auto row = static_cast<std::size_t>(fixture.rows[source]);
      matrix[row * n + col] = fixture.values[source];
      matrix[col * n + row] = fixture.values[source];
    }
  }
  return matrix;
}

std::vector<Wide> pivoted_solve(std::vector<Wide> matrix, const std::vector<double>& rhs) {
  const auto n = rhs.size();
  std::vector<Wide> answer(rhs.begin(), rhs.end());
  for (std::size_t col = 0; col < n; ++col) {
    std::size_t pivot = col;
    for (std::size_t row = col + 1; row < n; ++row) {
      if (std::abs(matrix[row * n + col]) > std::abs(matrix[pivot * n + col])) pivot = row;
    }
    require(matrix[pivot * n + col] != 0, "独立稠密主元不可为零");
    for (std::size_t j = col; j < n; ++j) std::swap(matrix[col * n + j], matrix[pivot * n + j]);
    std::swap(answer[col], answer[pivot]);
    for (std::size_t row = col + 1; row < n; ++row) {
      const Wide multiplier = matrix[row * n + col] / matrix[col * n + col];
      for (std::size_t j = col; j < n; ++j) matrix[row * n + j] -= multiplier * matrix[col * n + j];
      answer[row] -= multiplier * answer[col];
    }
  }
  for (std::size_t row = n; row > 0;) {
    --row;
    for (std::size_t col = row + 1; col < n; ++col) answer[row] -= matrix[row * n + col] * answer[col];
    answer[row] /= matrix[row * n + row];
  }
  return answer;
}

void check_solution(const Fixture& fixture, const std::vector<double>& rhs,
    const std::vector<double>& solution) {
  const auto matrix = dense(fixture);
  const auto expected = pivoted_solve(matrix, rhs);
  for (std::size_t row = 0; row < rhs.size(); ++row) {
    Wide activity = 0, scale = 1 + std::abs(static_cast<Wide>(rhs[row]));
    for (std::size_t col = 0; col < rhs.size(); ++col) {
      const Wide product = matrix[row * rhs.size() + col] * solution[col];
      activity += product;
      scale += std::abs(product);
    }
    require(std::abs(activity - rhs[row]) <= 1e-11L * scale, "原 KKT 独立残差不合格");
    require(std::abs(solution[row] - expected[row]) <= 1e-11L * std::max(1.0L, std::abs(expected[row])),
            "原 KKT 稠密主元解不一致");
  }
}

Fixture tree_on_cycle(std::size_t variant) {
  std::mt19937 random(static_cast<std::uint32_t>(178 + variant));
  std::vector<std::int8_t> signs{1, 1, -1, -1};
  std::vector<Edge> edges{{0, 2, .25}, {0, 3, -.5}, {1, 2, .75}, {1, 3, .375}};
  const auto count = 3 + variant % 19;
  for (std::size_t i = 0; i < count; ++i) {
    const auto parent = static_cast<std::size_t>(random() % signs.size());
    const auto sign = static_cast<std::int8_t>(-signs[parent]);
    const auto next = signs.size();
    signs.push_back(sign);
    double coefficient = static_cast<double>(1 + random() % 7) * .125;
    if (random() % 2) coefficient = -coefficient;
    edges.push_back({parent, next, coefficient});
  }
  // 该末端路径保证初始原始短列消元后还会出现对偶叶。
  const auto negative = signs.size();
  signs.push_back(-1);
  signs.push_back(1);
  edges.push_back({0, negative, .5});
  edges.push_back({negative, negative + 1, -.25});
  signs.push_back(1);
  signs.push_back(-1);
  return assemble(signs, edges, random);
}

bool bitwise_same(const std::vector<double>& a, const std::vector<double>& b) {
  if (a.size() != b.size()) return false;
  for (std::size_t i = 0; i < a.size(); ++i) {
    if (std::bit_cast<std::uint64_t>(a[i]) != std::bit_cast<std::uint64_t>(b[i])) return false;
  }
  return true;
}

#if defined(_WIN32)
const auto descriptor = &_fileno;
const auto duplicate_descriptor = &_dup;
const auto replace_descriptor = &_dup2;
const auto close_descriptor = &_close;
#else
const auto descriptor = &fileno;
const auto duplicate_descriptor = &dup;
const auto replace_descriptor = &dup2;
const auto close_descriptor = &close;
#endif

class StderrCapture {
 public:
  StderrCapture() : stream_(std::tmpfile(), &std::fclose) {
    require(stream_ != nullptr, "无法创建诊断捕获临时流");
    require(std::fflush(stderr) == 0, "无法刷新诊断输出");
    saved_ = duplicate_descriptor(descriptor(stderr));
    require(saved_ >= 0, "无法复制诊断描述符");
    if (replace_descriptor(descriptor(stream_.get()), descriptor(stderr)) < 0) {
      close_descriptor(saved_);
      saved_ = -1;
      throw std::runtime_error("无法临时接管诊断描述符");
    }
  }
  ~StderrCapture() noexcept { restore(); }

  std::string finish() {
    restore();
    std::rewind(stream_.get());
    std::string result;
    char buffer[512];
    while (const auto count = std::fread(buffer, 1, sizeof(buffer), stream_.get())) {
      result.append(buffer, count);
    }
    require(!std::ferror(stream_.get()), "无法读取捕获的诊断输出");
    return result;
  }

 private:
  void restore() noexcept {
    if (saved_ < 0) return;
    std::fflush(stderr);
    replace_descriptor(saved_, descriptor(stderr));
    close_descriptor(saved_);
    saved_ = -1;
  }

  std::unique_ptr<FILE, decltype(&std::fclose)> stream_;
  int saved_ = -1;
};

void scope_contracts() {
  namespace live = solver::detail::leaf_normal_live;
  struct ScopeInterrupted {};
  require(live::active == nullptr, "叶消元 作用域初始状态未清空");
  {
    StderrCapture capture;
    {
      live::Scope disabled(false, false);
      require(!live::enabled(), "默认关闭能力仍激活了候选");
    }
    {
      live::Scope disabled(true, false);
      require(live::enabled(), "显式开启未激活候选");
      auto* outer = live::active;
      outer->setups = 1;
      {
        live::Scope nested_disabled(false, true);
        require(!live::enabled(), "嵌套关闭未隔离上层状态");
      }
      require(live::active == outer, "嵌套关闭退出后未恢复上层状态");
      try {
        live::Scope nested(true, false);
        require(live::active != outer && live::enabled(), "嵌套作用域未独立保存计数");
        live::active->setups = 2;
        throw ScopeInterrupted{};
      } catch (const ScopeInterrupted&) {
        require(live::active == outer, "异常展开未恢复上层状态");
      }
    }
    {
      live::Scope no_setup(true, true);
      require(live::enabled(), "开启诊断改变了能力状态");
    }
    require(live::active == nullptr, "退出作用域未清空状态");
    require(capture.finish().empty(), "默认关闭、诊断关闭或无构造时产生了诊断");
  }
  {
    StderrCapture capture;
    {
      live::Scope outer(true, true);
      live::active->setups = 1;
      auto* parent = live::active;
      try {
        live::Scope nested(true, true);
        live::active->setups = 1;
        throw ScopeInterrupted{};
      } catch (const ScopeInterrupted&) {
        require(live::active == parent, "带诊断异常退出未恢复父作用域");
      }
    }
    const auto text = capture.finish();
    const std::string prefix = "LEAF_NORMAL {\"schema\":1,";
    const auto second = text.find(prefix, prefix.size());
    require(text.starts_with(prefix) && second != std::string::npos &&
            text.find(prefix, second + prefix.size()) == std::string::npos,
            "独立作用域诊断未各输出一次");
    require(text.find("R178") == std::string::npos && live::active == nullptr,
            "正式诊断标签或线程状态不正确");
  }
}


struct Interrupted {};

struct MappingStatistics { std::size_t cases = 0, budget_prefixes = 0; };

// 独立重现旧外层：先舍入、均衡、调用原坐标 solve，再恢复均衡与外部散射。
bool legacy_mapped(Kernel& kernel, const Fixture& fixture, const solver::detail::NormalSolveInput& input,
    std::span<const Index> mapping, std::vector<double>& output, bool check_dense = false) {
  std::vector<double> local(fixture.signs.size());
  const auto scaled = [](double value, double scale, double& converted) {
    const Wide wide = static_cast<Wide>(value) * scale;
    converted = static_cast<double>(wide);
    return std::isfinite(wide) && std::isfinite(converted) && (value == 0 || converted != 0);
  };
  for (std::size_t coordinate = 0; coordinate < local.size(); ++coordinate) {
    const auto external = mapping.empty() ? coordinate : static_cast<std::size_t>(mapping[coordinate]);
    const Wide wide = external < input.extended_prefix.size() ? input.extended_prefix[external] : input.values[external];
    local[coordinate] = static_cast<double>(wide);
    if (!std::isfinite(wide) || !std::isfinite(local[coordinate])) return false;
    if (!input.scaling.empty() && !scaled(local[coordinate], input.scaling[coordinate], local[coordinate])) return false;
  }
  const auto rhs = local;
  if (!kernel.solve(local)) return false;
  if (check_dense) check_solution(fixture, rhs, local);
  for (std::size_t coordinate = 0; coordinate < local.size(); ++coordinate) {
    if (!input.scaling.empty() && !scaled(local[coordinate], input.scaling[coordinate], local[coordinate])) return false;
    const auto external = mapping.empty() ? coordinate : static_cast<std::size_t>(mapping[coordinate]);
    output[external] = local[coordinate];
  }
  return true;
}

MappingStatistics mapping_contracts() {
  using Input = solver::detail::NormalSolveInput;
  MappingStatistics statistics;
  for (std::size_t variant = 0; variant < 48; ++variant) {
    const auto fixture = tree_on_cycle(variant + 701);
    const auto n = fixture.signs.size();
    auto identity = create(fixture);
    require(identity && identity->factor(fixture.values), "映射夹具的原坐标因子失败");
    std::mt19937 random(static_cast<std::uint32_t>(variant + 179));
    for (int mapping_kind = 0; mapping_kind < 3; ++mapping_kind) {
      std::vector<Index> mapping;
      if (mapping_kind) {
        mapping.resize(n);
        std::iota(mapping.begin(), mapping.end(), 0);
        std::shuffle(mapping.begin(), mapping.end(), random);
        if (mapping_kind == 2) for (auto& coordinate : mapping) coordinate = 2 + 3 * coordinate;
      }
      const auto expected_mapping = mapping;
      auto kernel = Kernel::create(n, fixture.starts, fixture.rows, fixture.signs, {}, mapping);
      require(kernel && kernel->factor(fixture.values), "带映射的叶因子未形成");
      // 之后修改调用方映射副本，证明对象持有自己的稳定坐标。
      std::fill(mapping.begin(), mapping.end(), -1);
      std::vector<double> local(n, .375);
      auto original = local;
      require(identity->solve(original) && kernel->solve(local) && bitwise_same(local, original),
              "外部映射改变了旧 solve 的原坐标或数值顺序");
      const auto extent = mapping_kind == 2 ? 3 * n + 5 : n + 3;
      for (int mode = 0; mode < 4; ++mode) {
        std::vector<double> values(extent, -19.5), output(extent, 123.25), scale;
        std::vector<Wide> prefix;
        for (std::size_t coordinate = 0; coordinate < n; ++coordinate) {
          const auto external = expected_mapping.empty() ? coordinate : static_cast<std::size_t>(expected_mapping[coordinate]);
          values[external] = (static_cast<double>(random() % 33) - 16) * .125;
        }
        if (mode == 1 || mode == 3) {
          scale.resize(n);
          for (std::size_t coordinate = 0; coordinate < n; ++coordinate) {
            scale[coordinate] = std::ldexp(1.0, static_cast<int>(coordinate % 5) - 2);
            if (variant % 2 && coordinate % 3 == 0) scale[coordinate] = -scale[coordinate];
          }
        }
        if (mode >= 2) {
          const auto count = mode == 2 ? extent : extent / 2;
          prefix.assign(values.begin(), values.begin() + static_cast<std::ptrdiff_t>(count));
          for (std::size_t coordinate = 0; coordinate < count; ++coordinate) {
            prefix[coordinate] += std::ldexp(static_cast<Wide>(1), -55);
            values[coordinate] = std::numeric_limits<double>::quiet_NaN();
          }
        }
        const auto values_before = values, scale_before = scale;
        const auto prefix_before = prefix;
        auto expected = output;
        const Input input{values, prefix, scale};
        require(legacy_mapped(*kernel, fixture, input, expected_mapping, expected, true), "独立旧映射路径失败");
        require(kernel->solve_into(input, output) && bitwise_same(output, expected),
                "映射路径与旧舍入、缩放、回代及散射未逐位一致");
        require(bitwise_same(values, values_before) && bitwise_same(scale, scale_before) && prefix == prefix_before,
                "映射求解修改了输入视图");
        ++statistics.cases;
      }
    }
  }

  const auto fixture = tree_on_cycle(21);
  const auto n = fixture.signs.size();
  std::vector<Index> mapping(n);
  for (std::size_t coordinate = 0; coordinate < n; ++coordinate) mapping[coordinate] = static_cast<Index>(2 * (n - coordinate));
  const auto make = [&](std::span<const Index> coordinates, const Kernel::Budget& budget = {}) {
    return Kernel::create(n, fixture.starts, fixture.rows, fixture.signs, budget, coordinates);
  };
  const auto invalid_mapping = [&](const std::vector<Index>& coordinates) {
    bool rejected = false;
    try { auto ignored = make(coordinates); }
    catch (const std::invalid_argument&) { rejected = true; }
    require(rejected, "非法外部映射未明确拒绝");
    ++statistics.cases;
  };
  invalid_mapping(std::vector<Index>(n - 1, 0));
  auto invalid = mapping; invalid[0] = -1; invalid_mapping(invalid);
  invalid = mapping; invalid[1] = invalid[0]; invalid_mapping(invalid);
  invalid = mapping; invalid[0] = std::numeric_limits<Index>::max(); invalid_mapping(invalid);

  std::mt19937 random(179);
  const auto no_extra = assemble({1, 1, -1, -1, 1},
      {{0, 2, .5}, {0, 3, -.25}, {1, 2, .75}, {1, 3, .5}, {4, 2, .25}}, random);
  const std::vector<Index> unused_mapping(no_extra.signs.size(), -1);
  std::size_t plain_checks = 0, mapped_checks = 0;
  require(!create(no_extra, [&] { ++plain_checks; }) &&
      !Kernel::create(no_extra.signs.size(), no_extra.starts, no_extra.rows, no_extra.signs,
          [&] { ++mapped_checks; }, unused_mapping) && plain_checks == mapped_checks,
      "结构不合格时不得复制、排序或验证未使用的映射");

  std::size_t construction_checks = 0;
  auto kernel = make(mapping, [&] { ++construction_checks; });
  require(kernel && kernel->factor(fixture.values), "映射预算夹具分解失败");
  for (std::size_t stop = 0; stop < construction_checks; ++stop) {
    std::size_t calls = 0;
    bool caught = false;
    try { auto ignored = make(mapping, [&] { if (calls++ == stop) throw Interrupted{}; }); }
    catch (const Interrupted&) { caught = true; }
    require(caught, "映射构造预算中断未传播");
    ++statistics.budget_prefixes;
  }
  const auto extent = 2 * n + 3;
  std::vector<double> values(extent, .375), output(extent, 123.25), scale(n, .5);
  std::vector<Wide> prefix(extent / 2, -.625L);
  const auto values_before = values, scale_before = scale;
  const auto prefix_before = prefix;
  const Input input{values, prefix, scale};
  auto expected = output;
  require(legacy_mapped(*kernel, fixture, input, mapping, expected), "映射预算独立预期失败");
  std::size_t solve_checks = 0;
  require(kernel->solve_into(input, output, [&] { ++solve_checks; }) && bitwise_same(output, expected),
          "映射预算计数求解失败");
  std::vector<bool> used(extent, false);
  for (const auto coordinate : mapping) used[static_cast<std::size_t>(coordinate)] = true;
  for (std::size_t stop = 0; stop < solve_checks; ++stop) {
    std::size_t calls = 0;
    bool caught = false;
    output.assign(extent, 123.25);
    try { kernel->solve_into(input, output, [&] { if (calls++ == stop) throw Interrupted{}; }); }
    catch (const Interrupted&) { caught = true; }
    require(caught, "映射回代预算中断未传播");
    for (std::size_t coordinate = 0; coordinate < extent; ++coordinate)
      require(used[coordinate] || output[coordinate] == 123.25, "中断修改了未映射输出");
    require(bitwise_same(values, values_before) && bitwise_same(scale, scale_before) && prefix == prefix_before,
            "预算中断修改了映射输入");
    require(kernel->solve_into(input, output) && bitwise_same(output, expected), "回代中断污染了后续有效求解");
    ++statistics.budget_prefixes;
  }
  const auto reject = [&](const Input& view, std::span<double> destination) {
    require(!kernel->solve_into(view, destination), "非法映射回代视图未拒绝");
    ++statistics.cases;
  };
  reject(input, std::span<double>(output).first(extent - 1));
  reject(Input{std::span<const double>(values).first(2 * n), {}, scale}, std::span<double>(output).first(2 * n));
  reject(Input{values, prefix, std::span<const double>(scale).first(n - 1)}, output);
  const std::vector<Wide> overlong_prefix(extent + 1, 0);
  reject(Input{values, overlong_prefix, scale}, output);
  auto aliased = values;
  reject(Input{aliased, {}, {}}, aliased);
  require(bitwise_same(aliased, values), "相同输入输出别名未在写入前拒绝");
  std::vector<double> partial_alias(extent + 1, .375);
  const auto partial_before = partial_alias;
  reject(Input{std::span<const double>(partial_alias).first(extent), {}, {}},
      std::span<double>(partial_alias).subspan(1, extent));
  require(bitwise_same(partial_alias, partial_before), "部分输入输出重叠未在写入前拒绝");
  output.assign(extent, .5);
  const auto alias_before = output;
  reject(Input{values, {}, std::span<const double>(output).first(n)}, output);
  require(bitwise_same(output, alias_before), "缩放输出别名被写入");
  std::vector<Wide> storage((extent * sizeof(double) + sizeof(Wide) - 1) / sizeof(Wide), 0);
  const auto storage_before = storage;
  reject(Input{values, std::span<const Wide>(storage).first(1), {}},
      std::span<double>(reinterpret_cast<double*>(storage.data()), extent));
  require(storage == storage_before, "扩展前缀输出别名被写入");
  auto nonfinite = values;
  nonfinite[static_cast<std::size_t>(mapping.back())] = std::numeric_limits<double>::infinity();
  reject(Input{nonfinite, {}, scale}, output);
  auto bad_factor = fixture.values;
  bad_factor[0] = std::numeric_limits<double>::quiet_NaN();
  require(!kernel->factor(bad_factor) && !kernel->solve_into(input, output), "无效世代仍允许映射回代");
  output.assign(extent, 123.25);
  require(kernel->factor(fixture.values) && kernel->solve_into(input, output) && bitwise_same(output, expected),
          "数值拒绝后重建不能恢复相同映射结果");

  const Fixture diagonal{{1, -1}, {0, 1, 2}, {0, 1}, {2.0, -1.0}};
  const std::vector<Index> boundary_map{3, 1};
  auto boundary = Kernel::create(2, diagonal.starts, diagonal.rows, diagonal.signs, {}, boundary_map);
  require(boundary && boundary->factor(diagonal.values), "映射舍入边界夹具失败");
  std::vector<double> boundary_values(5, 0), boundary_output(5, 123.25), boundary_scale{.5, 1};
  std::vector<Wide> boundary_prefix(4, 0);
  const auto fails = [&](const Input& view) {
    require(!boundary->solve_into(view, boundary_output), "应拒绝的缩放或窄化边界通过");
    ++statistics.cases;
  };
  boundary_values[3] = std::numeric_limits<double>::denorm_min();
  fails(Input{boundary_values, {}, boundary_scale});
  boundary_values[3] *= 4;
  fails(Input{boundary_values, {}, boundary_scale});
  boundary_values[3] = std::numeric_limits<double>::max(); boundary_scale[0] = 2;
  fails(Input{boundary_values, {}, boundary_scale});
  auto alternate = diagonal.values; alternate[0] = .5;
  require(boundary->factor(alternate), "恢复输出溢出夹具失败");
  boundary_values[3] = std::numeric_limits<double>::max() / 4;
  fails(Input{boundary_values, {}, boundary_scale});
  require(boundary->factor(diagonal.values), "恢复基本舍入夹具失败");
  boundary_values[3] = 0; boundary_scale[0] = 0;
  require(boundary->solve_into(Input{boundary_values, {}, boundary_scale}, boundary_output) && boundary_output[3] == 0,
          "零输入的零缩放与旧路径不一致");
  boundary_scale[0] = std::numeric_limits<double>::quiet_NaN();
  fails(Input{boundary_values, {}, boundary_scale});
  if (std::numeric_limits<Wide>::max_exponent > std::numeric_limits<double>::max_exponent) {
    boundary_prefix[3] = static_cast<Wide>(std::numeric_limits<double>::max()) * 2;
    boundary_scale[0] = .25;
    fails(Input{boundary_values, boundary_prefix, boundary_scale});
    boundary_prefix[3] = std::ldexp(static_cast<Wide>(1), -1075);
    boundary_scale[0] = 1;
    require(boundary_prefix[3] != 0 && boundary->solve_into(Input{boundary_values, boundary_prefix, boundary_scale}, boundary_output) &&
        boundary_output[3] == 0, "扩展前缀非零先舍入为零的旧行为丢失");
    alternate[0] = std::ldexp(1.0, 300);
    require(boundary->factor(alternate), "输出先窄化下溢夹具失败");
    boundary_values[3] = std::numeric_limits<double>::denorm_min(); boundary_scale[0] = std::ldexp(1.0, 200);
    fails(Input{boundary_values, {}, boundary_scale});
    alternate[0] = std::ldexp(1.0, -1000);
    require(boundary->factor(alternate), "输出先窄化溢出夹具失败");
    boundary_values[3] = std::ldexp(1.0, 1000); boundary_scale[0] = std::ldexp(1.0, -600);
    fails(Input{boundary_values, {}, boundary_scale});
  }
  return statistics;
}

}  // 匿名命名空间

int main() {
  try {
    scope_contracts();
    const auto mapping = mapping_contracts();
    std::size_t fixtures = 0, solved = 0, prefixes = 0;
    for (std::size_t variant = 0; variant < 512; ++variant) {
      auto fixture = tree_on_cycle(variant);
      auto kernel = create(fixture);
      require(kernel != nullptr, "树加环夹具须选中双侧消元");
      require(kernel->core_dimension() == 4 && kernel->core_primal() == 2 && kernel->core_dual() == 2,
              "树胶带未保留精确二核");
      require(kernel->removed_primal() + kernel->removed_dual() + 4 ==
              static_cast<Index>(fixture.signs.size()), "胶带与核心维数未闭合");
      const auto original = fixture.values;
      std::mt19937 random(static_cast<std::uint32_t>(variant + 999));
      for (int generation = 0; generation < 3; ++generation) {
        for (std::size_t col = 0; col < fixture.signs.size(); ++col) {
          const auto diagonal = static_cast<std::size_t>(fixture.starts[col + 1] - 1);
          for (Index entry = fixture.starts[col]; entry < fixture.starts[col + 1] - 1; ++entry) {
            const auto source = static_cast<std::size_t>(entry);
            fixture.values[source] = original[source] * (1 + .125 * generation);
            if (generation == 2) fixture.values[source] = -fixture.values[source];
          }
          fixture.values[diagonal] = original[diagonal] * (1 + .25 * generation);
        }
        require(kernel->factor(fixture.values), "正常世代因子化失败");
        require(kernel->factor_nonzeros() > 0, "核心未形成实际因子");
        for (int repetition = 0; repetition < 4; ++repetition) {
          std::vector<double> rhs(fixture.signs.size());
          for (auto& value : rhs) value = (static_cast<double>(random() % 33) - 16) * .125;
          auto answer = rhs;
          require(kernel->solve(answer), "正常世代回代失败");
          check_solution(fixture, rhs, answer);
          ++solved;
        }
      }
      ++fixtures;
    }

    std::mt19937 random(178);
    const auto path = assemble({1, -1, 1, -1, 1}, {{0, 1, .5}, {1, 2, -.25}, {2, 3, .75}, {3, 4, -.5}}, random);
    auto empty_core = create(path);
    require(empty_core && empty_core->dimension() == 0 && empty_core->core_dimension() == 0,
            "树应完全消去且不构造 Normal 因子");
    require(empty_core->factor(path.values) && empty_core->factor_nonzeros() == 0, "空核心分解失败");
    std::vector<double> path_rhs(path.signs.size(), .25);
    auto path_answer = path_rhs;
    require(empty_core->solve(path_answer), "空核心回代失败");
    check_solution(path, path_rhs, path_answer);

    const auto no_extra = assemble({1, 1, -1, -1, 1},
        {{0, 2, .5}, {0, 3, -.25}, {1, 2, .75}, {1, 3, .5}, {4, 2, .25}}, random);
    require(!create(no_extra), "仅初始原始短列可消去时应返回原后端");

    const auto fixture = tree_on_cycle(21);
    std::size_t constructor_count = 0;
    auto kernel = create(fixture, [&] { ++constructor_count; });
    for (std::size_t stop = 0; stop < constructor_count; ++stop) {
      std::size_t calls = 0;
      bool caught = false;
      try { auto interrupted = create(fixture, [&] { if (calls++ == stop) throw Interrupted{}; }); }
      catch (const Interrupted&) { caught = true; }
      require(caught, "构造预算前缀未传播");
      ++prefixes;
    }
    std::size_t factor_count = 0;
    require(kernel->factor(fixture.values, [&] { ++factor_count; }), "预算计数分解失败");
    for (std::size_t stop = 0; stop < factor_count; ++stop) {
      require(kernel->factor(fixture.values), "预算前置有效因子失败");
      std::size_t calls = 0;
      bool caught = false;
      try { kernel->factor(fixture.values, [&] { if (calls++ == stop) throw Interrupted{}; }); }
      catch (const Interrupted&) { caught = true; }
      require(caught, "分解预算前缀未传播");
      std::vector<double> stale(fixture.signs.size(), .25);
      const auto untouched = stale;
      require(!kernel->solve(stale) && bitwise_same(stale, untouched), "分解中断后旧因子仍可使用");
      ++prefixes;
    }
    require(kernel->factor(fixture.values), "恢复正常分解失败");
    std::vector<double> rhs(fixture.signs.size(), .25);
    std::size_t solve_count = 0;
    auto answer = rhs;
    require(kernel->solve(answer, [&] { ++solve_count; }), "预算计数回代失败");
    for (std::size_t stop = 0; stop < solve_count; ++stop) {
      std::size_t calls = 0;
      bool caught = false;
      answer = rhs;
      try { kernel->solve(answer, [&] { if (calls++ == stop) throw Interrupted{}; }); }
      catch (const Interrupted&) { caught = true; }
      require(caught && bitwise_same(answer, rhs), "回代中断写回了部分解");
      ++prefixes;
    }
    bool allocation_propagated = false;
    try { auto unused = create(fixture, [] { throw std::bad_alloc{}; }); }
    catch (const std::bad_alloc&) { allocation_propagated = true; }
    require(allocation_propagated, "分配异常被误当作结构拒绝");

    auto invalid = fixture.values;
    invalid[0] = std::numeric_limits<double>::quiet_NaN();
    require(!kernel->factor(invalid), "非有限系数未作废因子");
    answer = rhs;
    require(!kernel->solve(answer) && bitwise_same(answer, rhs), "非法世代恢复了旧因子");
    invalid = fixture.values;
    invalid[static_cast<std::size_t>(fixture.starts[1] - 1)] *= -1;
    require(!kernel->factor(invalid), "错误主元符号未拒绝");
    require(kernel->factor(fixture.values), "非法世代后重建失败");

    Fixture wide{{1, -1}, {0, 1, 3}, {0, 0, 1},
                 {std::ldexp(1.0, -500), std::ldexp(1.0, 500), -1.0}};
    auto wide_kernel = create(wide);
    if (std::numeric_limits<Wide>::max_exponent > 1500) {
      require(wide_kernel && wide_kernel->factor(wide.values), "宽叶主元被双精度中间范围限制");
      std::vector<double> wide_rhs{1.0, -std::ldexp(1.0, -500)};
      const auto original_rhs = wide_rhs;
      require(wide_kernel->solve(wide_rhs), "宽叶主元的有限恢复失败");
      check_solution(wide, original_rhs, wide_rhs);
    }
    Fixture overflow{{1, -1}, {0, 1, 2}, {0, 1},
                     {std::numeric_limits<double>::denorm_min(), -1.0}};
    auto overflow_kernel = create(overflow);
    require(overflow_kernel && overflow_kernel->factor(overflow.values), "溢出输出夹具分解失败");
    std::vector<double> overflow_rhs{1.0, 1.0};
    const auto untouched = overflow_rhs;
    require(!overflow_kernel->solve(overflow_rhs) && bitwise_same(overflow_rhs, untouched),
            "不可表示的输出未拒绝或覆盖输入");

    std::cout << "{\"passed\":true,\"fixtures\":" << fixtures << ",\"solves\":" << solved
              << ",\"budget_prefixes\":" << prefixes << ",\"assertions\":" << assertions
              << ",\"mapping_cases\":" << mapping.cases << ",\"mapping_budget_prefixes\":" << mapping.budget_prefixes
              << ",\"empty_core\":true,\"wide_intermediates\":true,\"public_lp_runs\":0}\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "独立叶消元组件失败，断言 " << assertions << "，" << error.what() << '\n';
    return 1;
  } catch (const Interrupted&) {
    std::cerr << "组件预算异常未被预期捕获\n";
    return 2;
  }
}
