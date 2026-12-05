# 第 229 轮 命中私有 AAT worker 的已有执行计数

第 228 轮发行的 C++ 程序继续使用 20 个独立合成 LP 的 IR 计数。已有账本揭示，生成 C 的绝对路径在 GENERATE 与 USE 之间变化，私有 AAT 数值入口仍有路径无关的计数，六个 worker 的计数自身未生效。LLVM IRPGO 对本地链接使用函数和来源路径构造键。从既有计数文件改写六个键即可验证这部分数据的价值。[第 228 轮计数键复核](../../2026-12-04-solver-ir-pgo/evidence/relocation/analysis.md) · [LLVM 计数键源码](https://llvm.org/doxygen/InstrProf_8cpp_source.html) · [Clang 23.1 IR PGO](https://releases.llvm.org/23.1.0/tools/clang/docs/UsersManual.html) · [llvm-profdata](https://llvm.org/docs/CommandGuide/llvm-profdata.html)

HiGHS 技术文档区分适用于小稀疏系统的 up-looking 与大问题的 multifrontal。CHOLMOD 的超节点数值阶段在同一 worker 中执行稀疏映射、构造面板、更新和稠密 BLAS 调用。六个函数来自数据种类的编译期展开，实际自主连续 LP 主要覆盖实数双精度项。候选关注本项目已使用的超节点 CPU 路径。[HiGHS 算法说明](https://ergo-code.github.io/HiGHS/dev/solvers/) · [CHOLMOD 实现](https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/dev/CHOLMOD/Supernodal/t_cholmod_super_numeric_worker.c) · [Davis 等 CHOLMOD 原文](https://people.clas.ufl.edu/hager/files/cholmod_alg.pdf)

只移动同一生成 C 翻译单元的六个本地符号键，保留其它记录、控制流散列、计数、间接目标、工具链及 158 个当前正式源码的字节。构建继续以真实仓库为源码根，独立隔离构建根，用同一构建链得到无插桩正常 Release。通过全图、本地对象与共同质量检查后，再按固定 91 题、每组两次、同 CPU 单线程运行三组对照。两批都通过性能门时再讨论发布资格。模型名、最优值、质量阈值与预算沿用原协议。

