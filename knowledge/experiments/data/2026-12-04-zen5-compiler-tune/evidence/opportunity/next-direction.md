# 第 236 轮候选：AVX2 级自有 C++ 构建

在当前已采用的正式版上，单独验证 -march=x86-64-v3 -mno-fma。首轮范围为 10 个自有 C++ 目标的 12 条编译边，两个 PGO 文件、源路径、选项优先级、动态/静态依赖、HiGHS、CHOLMOD、OpenBLAS 和线程选项沿用正式版。第 235 轮只改变调度目标。本轮测实际 AVX2 等新指令对索引、组装、扫描和恢复的影响。第 235 轮未采用，下一轮沿用 R230 的通用构建作为唯一对照。[现有编译边](compiler-scope-audit.md) · [Clang x86 目标级别](https://clang.llvm.org/docs/UsersManual.html#x86)

## 已核的编译边界

锁定的 Clang 23.1.3 用 -### 展开出 target-cpu=x86-64-v3 和 target-feature=-fma。两侧仍为 ffp-contract=on 与 fno-rounding-math。此编译条件使用 v3 特性组并关掉常规代码自动生成硬件 FMA 的能力。源码显式 std::fma 或已有 target("avx,fma") 函数继续执行原语义。验算两源已有局部 contract(off)，有限值、符号零、宽精度及外部结束门保留。不要把这一条件扩大成接收 fast-math、改变分母、降低宽累加精度或改全局 FENV 的试验。[Clang 浮点选项](https://clang.llvm.org/docs/UsersManual.html#controlling-floating-point-behavior) · [现有显式 FMA 入口](../../../../../../include/solver/detail/fma_axpy.hpp#L47)

Eigen 的 AVX/AVX2 宏会切换 packet、对齐和某些归约，即使无 FMA 也可能改变浮点顺序。锁版 ConfigureVectorization.h 里默认 SSE 对齐 16 字节、AVX 对齐 32 字节，AVX2 走独立路径。正常求解器的 normal_cholesky.cpp 和 sparse_lu.cpp 均实例化 Eigen，二者按同 ISA 构建。含 Eigen 的组件若与库共享模板或对象也应同配置；跨边界检查类型及任何共享实例。不要混入变更对齐宏作为额外试验。应核常规 AAT、强制走 Eigen/SparseLU 回退、奇异、极端相消、原模型验算及现有预算断点。第 98 轮仅在 MGS 中用了受控显式 AVX/FMA，第 195 轮只测散减 SSE2，第 226 轮是 ThinLTO，R232–233 分别是全局 BLAS 分派和分解 BLAS 提供者。它们的数值与速度结果仍需同时保留。[Eigen 向量化](https://libeigen.gitlab.io/eigen/docs-weekly/TopicVectorization.html) · [Eigen 对齐 ABI](https://libeigen.gitlab.io/eigen/docs-master/TopicPreprocessorDirectives.html)

使用相同机器的驱动 -### -march=native 进行只读宿主探测，实际报告 znver5 和 +avx、+avx2、+xsave、+bmi、+bmi2、+f16c、+lzcnt、+movbe、+cx16、+sahf、+popcnt、+sse3、+ssse3、+sse4.1、+sse4.2、+fma。LLVM 的 AVX 检测考虑 OS 保存 XMM/YMM 的支持。这提供本机静态资格。通用发行继续由 x86-64 构建提供。若另发优化版，启动独立候选进程前，用基线 ISA 的探测器核完整功能集、OSXSAVE 与 XCR0 XMM/YMM 位，再选择它。不合格主机直接启动通用版本。候选 main 之前可能已经执行目标指令，入口内部参数不能代替前置检查。[LLVM CPU 检测实现](https://llvm.org/doxygen/Host_8cpp_source.html) · [x86-64 psABI](https://gitlab.com/x86-psABIs/x86-64-ABI/-/raw/master/x86-64-ABI/low-level-sys-info.tex)

## 放行证据

1. 冻结两路实际编译命令与 PE、库成员和两份 PGO 散列。只准约定目标变化。额外检查改动对象的 ISA 及原有显式 FMA 作用域。
2. 执行同一标准 CTest、覆盖两个 Eigen 实际后端的数值小例及代表公开模型。旧的 236 份原生 CHOLMOD 输入/708 RHS 在 C 库字节相同的条件下可作依赖控制；它们不能证明改过的 C++ 端到端轨迹。验算输出、完整非计时轨迹、过程计数和最终共同质量等价必须由真实候选取得。仅在质量和现有采用门均通过后讨论发布。
3. R219 历史剖析的纯 CHOLMOD 分解和三角回代占 28.52%，C++ 相关六窗口共 34.94%。保持 BLAS 和 CHOLMOD 的本候选主要覆盖后者。R233 同批正式版 96.320 毫秒、HiGHS 90.332 毫秒，需减少正式总墙钟 6.22%。该规模不能由 ISA flags 或单个原生结果推断。优先看最终公开整题，出现失败或数值漂移时保留原件并按原门处理。[R219 剖析](../../../2026-12-04-current-release-phase-profile/evidence/report.md) · [R233 公开参照](../../../2026-12-04-factor-blas-provider/evidence/final/public/report.md)

