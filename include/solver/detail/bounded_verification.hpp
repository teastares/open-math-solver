#pragma once

#include "solver/detail/fma_axpy.hpp"

#include <cstddef>
#include <cstdint>
#include <limits>

namespace solver::detail::bounded_verification {

// 输入 CSC 和向量已验证为有限 binary64；整条累加链长度至多为非零元总数。
inline bool ordered_product_sums_fit(std::size_t terms) noexcept {
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
  using Coefficient = std::numeric_limits<double>;
  using Accumulator = std::numeric_limits<long double>;
  if constexpr (Coefficient::is_iec559 && Coefficient::radix == 2 &&
                Coefficient::digits == 53 && Coefficient::max_exponent == 1024 &&
                Accumulator::radix == 2 && Accumulator::digits >= 53 &&
                Accumulator::max_exponent >= 4096) {
    if (terms > std::numeric_limits<std::uint32_t>::max()) return false;
    const auto precision = fma_axpy::read_control_state().x87_control & 0x0300u;
    return precision == 0x0200u || precision == 0x0300u;
  }
#endif
  return false;
}

}  // 命名空间 solver::detail::bounded_verification
