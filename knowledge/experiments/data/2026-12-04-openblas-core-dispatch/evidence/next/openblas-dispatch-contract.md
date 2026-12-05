# 第 232 轮 OpenBLAS 派发及数值验收边界

## 进程初始化与实际诊断

锁定 OpenBLAS 0.3.33。x86 的实现文件名是 `driver/others/dynamic.c`。第 231 轮探针页中的 `dynamic_arch.c` 链接应改指该文件。真实锁定源码见本机 `build/openblas/openblas-0.3.33/src/solver_openblas_build/driver/others/`，其中 `dynamic.c:1120–1164` 只在进程首次派发时读 `OPENBLAS_CORETYPE`；可识别的 Zen 直接返回派发表，跳过默认硬件识别。遇到未知表名可回退到其他内核，验收应该核对实际核心名。Linux GCC/Clang 与锁版 Windows llvm-mingw 静态构建走库构造器，在 `main` 之前读取环境再派发。纯 MSVC 的后端在该源文件里使用 Windows 附加回调。Linux 可在构造器还做预热，Windows 分支不走该段。两端都应在创建独立子进程之前设定环境，由该进程独立初始化，不在已经开始求解或装载 BLAS 的进程内切换。参见 `memory.c:200–210,1509–1536,1607–1660`。[动态派发](https://raw.githubusercontent.com/OpenMathLib/OpenBLAS/v0.3.33/driver/others/dynamic.c) · [初始化](https://raw.githubusercontent.com/OpenMathLib/OpenBLAS/v0.3.33/driver/others/memory.c)

`OPENBLAS_VERBOSE=2` 是核心名诊断的最低级别。 `openblas_env.c` 读取该整数，`dynamic.c` 以级别 2 请求 `Core: …`，本机锁版 `openblas_error_handle.c:38–42` 用 `fprintf(stderr, …)` 输出。已有两次正式程序的独立资格原件实际只在 stderr 出现 `Core: Cooperlake` 和 `Core: Zen`，stdout 都是求解 JSON。两次都使用正式二进制 0f855fea 参数完全相同的 25fv47 命令，记录 `not_scored=true`，并和正式计时输入分开。[实际自动 stderr](../launch/baseline.stderr) · [实际 Zen stderr](../launch/candidate.stderr) · [正式程序诊断绑定](../launch-proof.json) · [OpenBLAS 变量文档](https://raw.githubusercontent.com/OpenMathLib/OpenBLAS/v0.3.33/docs/runtime_variables.md)

[诊断 argv 参考](diagnostic-argv.json) 也从第 231 轮公开计划的 25fv47 标准臂第 0 次重复提取。同一程式和完整参数在两个新的子进程环境下保持逐项一致。诊断默认臂显式删除大写或小写同名的 `OPENBLAS_CORETYPE`，诊断候选只设 `ZEN`。两臂保留 OpenBLAS、OMP 与 MKL 的单线程环境，单独加 `OPENBLAS_VERBOSE=2`，不带上一轮实验标记。正式计时在所有臂显式清掉 `OPENBLAS_VERBOSE` 或断言环境中没有它；诊断原件不进入 546 条原始记录。正式比较 HiGHS 保持其原环境、`choose` 配置和原质量门。HiGHS 源码中的 `choose` 与显式 IPM 后端请求分开，不能把对照重解释为 HiPO/IPX 的核性能。[HiGHS 1.15.1 LP 分派](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/lp_data/HighsSolve.cpp#L35-L106)

## 本机与可推广范围

本机 Win32 报告 AMD Ryzen 5 9600X、AuthenticAMD、6 核 12 线程，签名 00B40F40 解码显示 Family 1Ah / Model 44h。锁版 `dynamic.c` 的 AMD 分支只显式处理原始扩展家族 8、9、10；此处 11 返回空后由 x86-64 根据 BF16、AVX512、AVX2 能力选择默认表。实际日志自动选中 Cooperlake，符合该路径。这个选择不推断 AMD 上的其他型号，也不推断默认分派的性能优劣。相同静态库散列为 01d0ca12…a577；CMake `DYNAMIC_ARCH=ON`、`BUILD_SHARED_LIBS=OFF`、`USE_THREAD=OFF`、`INTERFACE64=OFF`，此前同库两个查询实际都报告单线程。Zen 双精度主 kernel 是 Haswell 4×8，汇编包含 YMM FMA。Cooperlake 双精度配置继承 SkylakeX，并另定义 BF16 路径。比较的是同一数值算法在两套真实运算布局的行为。[Zen 内核声明](https://raw.githubusercontent.com/OpenMathLib/OpenBLAS/v0.3.33/kernel/x86_64/KERNEL.ZEN) · [Cooperlake 内核声明](https://raw.githubusercontent.com/OpenMathLib/OpenBLAS/v0.3.33/kernel/x86_64/KERNEL.COOPERLAKE) · [同库单线程实查](../../../2026-12-04-left-looking-aat-potrf/evidence/next-direction/readme.md)

若公开候选通过，收录本机配置的结论仍需明确 ABI/架构范围。对拟支持的另一处设备，在未强制任何内核时取得 CPUID 的 AVX、AVX2、FMA 与 OSXSAVE 以及 XCR0 启用 XMM/YMM 的证据，再验证可用库表、实际核心名、线程数与原样整数 ABI。实际编译目标若有其他 ISA 特性，也同样验证。不同 ARM、x86 或不同 AMD 型号保留默认派发，除非有独立兼容性和性能证据。通过本机试验即可记录独立的子进程 opt-in 坐标；把它升级成可分发默认策略需要针对受支持的构建和 CPU 特征重新验证。没有在本次审计运行 CPU 指令探针、原生验证或计时。

## 共同数值与发布门

核切换可能改变 BLAS 累加舍入、正定阈值附近的 INFO、Newton 次数和精化，实际只有发生数值工作的位置允许解释轨迹变化。CHOLMOD 首失败仍检查 `Common.status/minor` 并由原装配路径恢复 `INFO-1`，自主 C++ 还要求因子有限、原坐标方向残差和原模型可行性、对偶与间隙验算全部满足。单看 INFO=0 不充分。第 231 轮的 NaN 白盒中原库给 INFO=0 但因子污染，候选给 INFO=65，现行外层都拒绝。第 230 轮去除冗余有限检查以后仍逐题保持同一终验，不给 BLAS 候选放宽阈值。公平试验保留已有相同输入、程序、单线程、精度和时限，分别验证数值失败及失败后重放，再跑完整配对。第 231 轮暖样本虽有累计收益，整题仍慢 0.93% 且实际有额外迭代；此处的包内回放或核心标签都只是正式整题前置证据。[CHOLMOD 7.14.1 失败处理](https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/v7.14.1/CHOLMOD/Supernodal/t_cholmod_super_numeric_worker.c#L958-L1082) · [第 231 轮结项](../../../2026-12-04-left-looking-aat-potrf/evidence/postmortem.md) · [第 230 轮结项](../../../2026-12-04-bounded-lp-verification/evidence/postmortem.md)

