# 第 235 轮试验设计

用本机 AMD Ryzen 5 9600X 上锁定的 LLVM Clang 23.1.3，比较正式通用调度与 -mtune=znver5。选中正式程序所用的自有计算目标、私有 AAT 工作者及 CHOLMOD 静态库。输入源、源位置、两份 PGO、显式浮点设置及链接顺序使用原图。HiGHS 发行程序、求解器内的 HiGHS、FactorHiGHS 和 OpenBLAS 等其他链接输入保持锁定。该范围由链接图决定。

锁定 LLVM 源码的 znver5 项引用 Znver4 调度模型并加上 ZN5Tuning。正式编译的实际 -target-cpu 是 x86-64，调优只改变 -tune-cpu。先逐边核对后端实参，再从同一输入重链接正式图作为无变化对照，归一 PE 的构建和调试时间戳。机器码、位置和布局可能改变，需要真实复验。

[Clang 命令行文档](https://clang.llvm.org/docs/ClangCommandLineReference.html) · [锁版 LLVM x86 目标](https://raw.githubusercontent.com/llvm/llvm-project/llvmorg-23.1.3/llvm/lib/Target/X86/X86.td) · [HiGHS v1.15.1 构建定义](https://raw.githubusercontent.com/ERGO-Code/HiGHS/v1.15.1/CMakeLists.txt) · [HiPO 原论文](https://arxiv.org/abs/2508.04370)

原生资格使用同一份 C++ 回放源码和原自然位序，换入候选实际 AAT 对象和 CHOLMOD 归档。236 份真实矩形各三右端，各臂五次，按样本交替先手。两臂都走同一实际单线程 Cooperlake OpenBLAS，检查逐位参考与 1e-9 真实残差。复核原 13 组负移位和 1 组宽超节点内第 65 列拒绝/恢复。局部热时钟只报告分解和三个方向。正式整题资格另核验候选实际启动和直接可比的 20 次共用品质。

公开用同机单线程固定 91 模型、三臂每题两次、5 秒数值预算、35 秒进程时限、共同精度和既有评分，保留 43 批正式参照轨迹与独立复算。公开采用与发布沿用原完整条件。
