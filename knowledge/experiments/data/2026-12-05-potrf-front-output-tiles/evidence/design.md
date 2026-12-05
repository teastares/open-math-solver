# 第 263 轮宽前沿内固定顺序分块

第 262 轮根据 90 个实际消元树重建原更新顺序。按浮点工量计算，仅并行树分支的四核调度若不计开销，整题估计约省 1.17 毫秒。两道分解成本最高的题分别有 97.59% 和 90.35% 的浮点工量集中在最大前沿。第 187 轮外层下三角 DPOTRF 共计 896.507 毫秒，明显高于外层非对称 GEMM 的 41.173 毫秒。本轮优先检查原下三角 DPOTRF 的面板内任务，保留原对角分解、原分块与每个内核的归约范围。[第 262 轮阶段预算](../../2026-12-05-normal-column-budget/evidence/tree/current-budget.json) · [第 187 轮原生统计](../../2026-11-20-normal-factor-observation/evidence/report.md) · [第 259 轮打包复盘](../../2026-12-05-wide-potrf-trsm-repack/evidence/postmortem.md)

锁定版 OpenBLAS DPOTRF 先逐条带求解 TRSM、打包并更新，再进入下一面板。候选让原行条带各自执行同形状 TRSM 和打包，待打包数据全部可读后，以原尺寸、偏移和归约长度并行执行各输出不相交的 SYRK 更新。候选限于已查明分块契约的 x64 Cooperlake 实数双精度路径，原首个列块之外的路径及不满足条件的调用保留原入口。总线程数包含主调用线程，OpenBLAS 内部继续单线程。引用模型名仅用于解释观测，不进入选择条件。[OpenBLAS 0.3.33 实现](https://github.com/OpenMathLib/OpenBLAS/blob/v0.3.33/lapack/potrf/potrf_L_single.c) · [CHOLMOD 调用方](https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/v7.14.1/CHOLMOD/Supernodal/t_cholmod_super_numeric_worker.c) · [稠密分块论文](https://www.cs.utexas.edu/~flame/pubs/blis3_ipdps14.pdf) · [HiPO 并行消元设计](https://arxiv.org/html/2508.04370v1#S4.SS3)

先逐位核对因子、三路回代、失败主元及原位置恢复，以固定原生矩形核对正反序和工作区成本。单线程回退、原生多核效果及同核心数的公开对照分别报告。公开对照沿用固定输入、共同精度与进程预算。线程调度和工作区均计费。
