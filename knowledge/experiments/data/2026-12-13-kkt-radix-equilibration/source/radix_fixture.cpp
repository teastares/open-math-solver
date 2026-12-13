// 测试翻译单元直接调用候选及原有宽精度换算。通过运行时函数指针避免常量折叠。
namespace radix_fixture {
using Scale = double (*)(double);
using Apply = double (*)(double, double, double);
Scale volatile factor = &solver::kkt_radix_scale;
Apply volatile transform = &solver::kkt_radix_scaled;
Apply volatile reference = &solver::symmetric_scaled;
using Limits = std::numeric_limits<double>;
static_assert(Limits::is_iec559 && Limits::digits == 53 && Limits::max_exponent == 1024);

struct Counters {
  int norms = 0, invalid_norms = 0, finite = 0, failed = 0, signed_zeros = 0, subnormal = 0;
};

bool same(double left, double right) {
  return std::bit_cast<std::uint64_t>(left) == std::bit_cast<std::uint64_t>(right);
}

std::optional<double> observe(Apply operation, double value, double row, double col) {
  try { return operation(value, row, col); }
  catch (const solver::NumericalFailure&) { return std::nullopt; }
}

void compare(Counters& count, double value, double row, double col) {
  const auto expected = observe(reference, value, row, col);
  const auto actual = observe(transform, value, row, col);
  if (actual.has_value() != expected.has_value() ||
      (expected && (!std::isfinite(*expected) || !same(*actual, *expected)))) {
    std::fprintf(stderr, "二幂换算与原宽精度结果不一致，舍入=%d，值=%a，行=%a，列=%a\n",
        std::fegetround(), value, row, col);
    throw std::runtime_error("KKT 二幂边界换算失败");
  }
  if (expected) {
    ++count.finite;
    if (*expected == 0) {
      require(value == 0 && same(*expected, value), "零的符号变化或非零项下溢未拒绝");
      ++count.signed_zeros;
    }
    if (std::fpclassify(*expected) == FP_SUBNORMAL) ++count.subnormal;
  } else {
    ++count.failed;
  }
}

void check(Counters& count, int mode) {
  require(std::fesetround(mode) == 0 && std::fegetround() == mode, "无法切换并核对浮点舍入环境");
  for (double zero : {0.0, -0.0}) {
    require(same(factor(zero), 1), "零范数不能改变尺度");
    ++count.norms;
  }
  for (double bad : {-1.0, -Limits::denorm_min(), -Limits::max(), -Limits::infinity(),
                     Limits::infinity(), Limits::quiet_NaN()}) {
    bool rejected = false;
    try { (void)factor(bad); }
    catch (const solver::NumericalFailure&) { rejected = true; }
    require(rejected, "非法范数必须显式产生数值失败");
    ++count.invalid_norms;
  }
  // 穷举全部可取指数。用区间定义构造标尺，避免重用实现的指数提取和整数除法。
  for (int e = -1074; e <= 1023; ++e) {
    const double first = std::scalbn(1.0, e);
    const double last = e == 1023 ? Limits::max() : std::nextafter(std::scalbn(1.0, e + 1), 0.0);
    const double expected = std::scalbn(1.0, static_cast<int>(std::floor(-0.5 * e)));
    for (double norm : {first, last}) {
      const double observed = factor(norm);
      if (!same(observed, expected)) {
        std::fprintf(stderr, "指数=%d，范数=%a，实际=%a，预期=%a\n", e, norm, observed, expected);
        throw std::runtime_error("KKT 取整规则不一致");
      }
      ++count.norms;
    }
    // 同时使用该区间产生的两个二幂。平方时最大因子的中间乘积将超出 binary64。
    compare(count, first, factor(first), factor(last));
    compare(count, -last, factor(last), factor(first));
  }
  constexpr double tiny = Limits::denorm_min();
  constexpr double large = Limits::max();
  constexpr double small = Limits::min();
  constexpr double inf = Limits::infinity();
  const double low = std::nextafter(small, 0.0);
  const std::array norms{tiny, 2 * tiny, low, small, 0x1p-7, 0.125, 0.25, 0.5,
                         0.0, 3.0, 4.0, 8.0, 0x1p127, 0x1p1022, large};
  const std::array values{0.0, -0.0, tiny, -tiny, 3 * tiny, -3 * tiny, low, -low, small, -small,
                          std::nextafter(small, large), -0x1.9abd321p-641, 0x1.fedcba9876543p-15,
                          1.0, -1.0, 0x1.123456789abcdp721, large, -large, inf, -inf, Limits::quiet_NaN()};
  for (double a : norms) for (double b : norms) for (double value : values)
    compare(count, value, factor(a), factor(b));
  // 极端因子互相抵消时，中间的普通双精度乘法会出现伪溢出或伪下溢。
  const double up = factor(0x1p-1022), down = factor(0x1p1022);
  for (double value : {large, -large, tiny, -tiny}) {
    require(same(transform(value, up, down), value) && same(transform(value, down, up), value),
        "行列尺度抵消后应逐位还原系数");
  }
  if (mode == FE_TONEAREST) {
    for (double value : {tiny, -tiny})
      require(!observe(transform, value, factor(2.0), factor(1.0)), "最小非零值缩小一半必须被拒绝");
    for (double value : {large, -large})
      require(!observe(transform, value, factor(0.25), factor(1.0)), "最大有限值扩大一倍必须被拒绝");
  }
  require(std::fegetround() == mode && count.norms == 4198 && count.invalid_norms == 6 &&
      count.finite + count.failed == 8921 && count.signed_zeros == 450 &&
      count.failed > 0 && count.subnormal > 0, "覆盖计数或浮点环境错误");
}

int run() {
  try {
    std::fenv_t original{};
    require(std::fegetenv(&original) == 0, "无法保存初始浮点环境");
    constexpr std::array modes{FE_TONEAREST, FE_UPWARD, FE_DOWNWARD, FE_TOWARDZERO};
    constexpr std::array names{"nearest", "upward", "downward", "toward_zero"};
    std::array<Counters, modes.size()> counts{};
    for (std::size_t i = 0; i < modes.size(); ++i) check(counts[i], modes[i]);
    require(std::fesetenv(&original) == 0, "无法恢复初始浮点环境");
    std::printf("{\"passed\":true,\"binary64_exponents\":2098,\"modes\":[");
    for (std::size_t i = 0; i < modes.size(); ++i) {
      const auto& c = counts[i];
      std::printf("%s{\"mode\":\"%s\",\"valid_norms\":%d,\"invalid_norms\":%d,"
          "\"finite_bit_matches\":%d,\"numerical_failure_matches\":%d,"
          "\"signed_zeros\":%d,\"subnormal_results\":%d}",
          i ? "," : "", names[i], c.norms, c.invalid_norms, c.finite, c.failed, c.signed_zeros, c.subnormal);
    }
    std::puts("]}");
    return 0;
  } catch (const std::exception& error) {
    std::fprintf(stderr, "KKT 二幂自测失败，%s\n", error.what());
    return 1;
  }
}
}  // 命名空间 radix_fixture
