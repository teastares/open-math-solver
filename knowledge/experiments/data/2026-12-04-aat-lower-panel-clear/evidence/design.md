# 第 224 轮 暖因子超节点面板清零

对固定结构的矩形双精度 CPU AAT，在同一个已通过数值验收的因子中复用严格上三角占位的正零。存储形状是 `nsrow × nscol`，第 j 列需要清除第 j 行及以下。原全块清零在首次调用及上一轮未成功时执行。仅私有暖入口使用下三角清零，对称后端和独立观察程序沿用原入口。C++ 适配器在开始时快照已有的 `valid_`，在任何预算检查前清除当前状态，完整验收才恢复可用状态。私有 C 入口对符号因子、空数值存储、非实数双精度、非矩形及缺少固定槽映射继续调用原入口。

- 上游主循环每次清整块。私有 AAT 从有序 CSC 的当前行起装配，后代更新按有序相对映射只散写下三角。后代的 SYRK、GEMM 输入从超节点对角块下方开始。失败后重复当前超节点及整段尾部清零保留原逻辑。[锁定数值内核](https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/v7.14.1/CHOLMOD/Supernodal/t_cholmod_super_numeric_worker.c) · [算法论文](https://people.clas.ufl.edu/hager/files/cholmod_alg.pdf)
- POTRF 和 TRSM 对对角块使用下三角合同，正反回代的矩形更新从对角块下方开始。生产终验也只读实际因子数值。上游复制和调试可能读完整存储，因此仍要求严格上三角逐位为正零。[DPOTRF](https://www.netlib.org/lapack/explore-html/d2/d09/group__potrf_ga84e90859b02139934b166e579dd211d4.html) · [DTRSM](https://www.netlib.org/lapack/explore-html/de/da7/dtrsm_8f_source.html) · [因子复制](https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/v7.14.1/CHOLMOD/Utility/t_cholmod_copy_factor.c)
- HSL MA87 的技术手册同样区分物理存储的全块和使用的下三角。PaStiX 的分解文档也分别列出三角面板运算。HiGHS IPX 的主线是基预条件 Krylov，可作 LP 整体性能对照。oneMKL PARDISO 的文档能核实三角输入及符号、数值阶段的接口，内部清零策略从公开接口无法确定。[MA87 规范](https://www.hsl.rl.ac.uk/specs/hsl_ma87_C.pdf#page=9) · [PaStiX 分解接口](https://pastix.gitlabpages.inria.fr/pastix/group__kernel__fact.html) · [HiGHS 求解器说明](https://ergo-code.github.io/HiGHS/dev/solvers/) · [PARDISO 接口](https://www.intel.com/content/www/us/en/docs/onemkl/developer-reference-c/2024-2/pardiso.html)

测前沿用第 196 轮真实结构估算空间。验证先核对正常 Release 和原生回放的全因子、右端解、状态、主元及失败恢复，再按现有同机单线程 91 个公开模型执行三组各两次的冻结对照。固定准确性、失败与采用门沿用第 223 轮，加验第 223 轮的正式程序轨迹。阶段诊断与正式计分独立。

将第 196 轮 90 个矩形布局与第 187 轮的 1,950 次真实分解账本对齐。按候选上一轮有效才复用的条件，219,245,308 个暖面板清零槽中有 78,656,465 个严格上三角，占 35.88%，对应 629,251,720 字节累计逻辑写入。常用布局会把原来单段清零拆成列后缀，最多额外产生 902,725 个区间。两个大模型占可省量的 73.67%。这些是测前按结构复算的次数和字节，实测以对照为准。[逐题复算](structure/panel-clear-screen.json)
