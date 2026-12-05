# 第 232 轮试验设计

同一台 AMD Ryzen 5 9600X，锁定 OpenBLAS 0.3.33、LP64、C_LAPACK、DYNAMIC_ARCH 与静态单线程库。两臂用同一份第 230 轮正式程序和同一套数值配置。标准进程清除 `OPENBLAS_CORETYPE`，候选进程仅设置 `OPENBLAS_CORETYPE=ZEN`。HiGHS 仅使用标准进程环境。OpenBLAS 随进程初始化，主程序执行中的变量修改无法保证重新分派。诊断使用 `OPENBLAS_VERBOSE=2` 单独读取真实程序的 stderr，所有计分运行清除该诊断开关。

[OpenBLAS 运行时变量](https://www.openmathlib.org/OpenBLAS/docs/runtime_variables/) · [锁版 x86 分派](https://github.com/OpenMathLib/OpenBLAS/blob/v0.3.33/driver/others/dynamic.c#L1082-L1131) · [锁版启动构造函数](https://github.com/OpenMathLib/OpenBLAS/blob/v0.3.33/driver/others/memory.c) · [OpenBLAS 0.3.33 支持说明](https://github.com/OpenMathLib/OpenBLAS/blob/v0.3.33/README.md#x86)

锁版说明把 Cooperlake 列作 Zen 5 使用的实现。强制 Zen 是对不同计算内核的对照，允许求和顺序发生变化。本轮要测的是已安装的不同内核在 CHOLMOD 小面板和回代上的实际代价。计算内核差异可通过残差、迭代与精炼工作量影响整题。

[CHOLMOD 算法 887](https://people.clas.ufl.edu/hager/files/cholmod_alg.pdf) · [HiPO 论文](https://arxiv.org/abs/2508.04370) · [HiGHS 求解器官方技术说明](https://ergo-code.github.io/HiGHS/dev/solvers/)

原生回放与公开 LP 分开验收。原生程序链接正式 AAT 数值对象及同一静态 OpenBLAS，在冻结的 236 份矩形、708 个右端上两臂各五次重复，AB 与 BA 各 118 次。沿用原 1e-9 阈值，以实际残差、原标准参考逐位比对、13 组负移位与 1 组宽面板第 65 列后失败恢复判断。任何原生资格失败阻断采用，结果保留。共同达标子集的计时和包含失败样本的原始计时分开记录。

整题阶段沿用预先固定的 91 个公开 LP、每组三臂各两次、单线程与种子 0、5 秒求解预算、35 秒进程时限、共同精度和原超预算罚分。每次启动保留实际子进程环境，比较正式臂的 41 个历史批并从原始运行记录独立复算。诊断批用于衡量代价和质量变化。正式采用仍需要原生全过、正反序及正式六阶段资格全部满足。
