#include "../third_party/cholmod/aat_segment_scatter.hpp"

#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <span>
#include <vector>

namespace {

using solver::detail::aat_segment_scatter::Index;

constexpr std::array<double, 16> values{0.0, -0.0, 1.0, -1.0, 4.0, -1.0e-10, 3.0e-45,
    -std::numeric_limits<double>::denorm_min(), std::numeric_limits<double>::denorm_min(),
    std::numeric_limits<double>::min(), -std::numeric_limits<double>::min(),
    std::numeric_limits<double>::max() / 4, -std::numeric_limits<double>::max() / 4,
    0.0625, 9.0 / 13, -7.0 / 19};

std::size_t cases = 0;

bool same_bits(double left, double right) {
  return std::bit_cast<std::uint64_t>(left) == std::bit_cast<std::uint64_t>(right);
}

void check(std::span<const Index> map, Index columns, Index padding, std::size_t offset) {
  const auto rows = static_cast<Index>(map.size());
  const Index leading = map.empty() ? 1 : map.back() + 1 + padding;
  const auto panel_size = static_cast<std::size_t>(leading * leading);
  const auto update_size = static_cast<std::size_t>(rows * columns);
  std::vector<double> actual(panel_size + 2 * offset + 1);
  std::vector<double> update(update_size + 2 * offset + 1);
  for (std::size_t slot = 0; slot < actual.size(); ++slot)
    actual[slot] = values[(slot * 13 + cases) % values.size()];
  for (std::size_t slot = 0; slot < update.size(); ++slot)
    update[slot] = values[(slot * 5 + 7 * cases) % values.size()];
  const auto saved_update = update;
  auto expected = actual;
  auto* original = expected.data() + offset;
  const auto* source = update.data() + offset;
  // 原上游列序和原散写表达式。
  for (Index column = 0; column < columns; ++column)
    for (Index row = column; row < rows; ++row)
      original[map[column] * leading + map[row]] -= source[column * rows + row];

  solver::detail::aat_segment_scatter::scatter(
      actual.data() + offset, leading, source, rows, columns, map.data());

  for (std::size_t slot = 0; slot < actual.size(); ++slot) {
    if (!same_bits(actual[slot], expected[slot])) {
      std::cerr << "面板差分失败，用例 " << cases << "，槽 " << slot << '\n';
      std::exit(1);
    }
  }
  for (std::size_t slot = 0; slot < update.size(); ++slot) {
    if (!same_bits(update[slot], saved_update[slot])) {
      std::cerr << "更新矩阵被修改，用例 " << cases << "，槽 " << slot << '\n';
      std::exit(1);
    }
  }
  ++cases;
}

std::uint32_t next(std::uint32_t& state) {
  state = state * 1664525U + 1013904223U;
  return state;
}

}  // 匿名命名空间

int main() {
  check({}, 0, 0, 0);
  constexpr std::array<Index, 5> short_map{0, 2, 3, 4, 6};
  check(short_map, 3, 2, 1);
  constexpr std::array<Index, 9> contiguous{2, 3, 4, 5, 6, 7, 8, 9, 10};
  check(contiguous, 9, 1, 1);
  constexpr std::array<Index, 16> fragmented{1, 2, 3, 4, 7, 9, 10, 13,
      14, 15, 16, 17, 20, 22, 23, 24};
  check(fragmented, 1, 4, 0);
  check(fragmented, 9, 0, 3);
  check(fragmented, 16, 5, 2);
  std::uint32_t state = 195;
  for (Index iteration = 0; iteration < 512; ++iteration) {
    const Index rows = 1 + next(state) % 81;
    const Index columns = next(state) % (rows + 1);
    Index position = next(state) % 5;
    std::vector<Index> map;
    for (Index row = 0; row < rows; ++row) {
      map.push_back(position);
      const auto value = next(state);
      position += (value >> 27) < 24 ? 1 : 2 + ((value >> 20) % 4);
    }
    check(map, columns, iteration % 4, static_cast<std::size_t>(iteration % 3));
  }
  std::cout << "{\"passed\":true,\"bitwise_cases\":" << cases << "}\n";
}

