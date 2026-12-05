# 第 258 轮单列超节点数值分解

第 257 轮的预求解缓存带来可复现的规则收益。原生预求解整题计分累计下降 4.61%，端到端候选只快 0.05%，未达到采用门。在最新对照上按逐题分摊，若数值分解减少四分之一，端到端 SGM10 预计可省 4.878 毫秒。此投影用于比较选题量级。现行算法沿用同一 AMD 排列、多次因子分解和锁定 OpenBLAS。

固定 90 个结构的 7,130 个超节点中有 4,186 个宽度一。第 248 轮替换的是因子完成后的三角回代，本轮研究数值分解内部的单列对角 Cholesky 与尾列右三角解。第 231、242 轮的宽面板试算曾分别在整题和原生回放中变慢。本轮从锁版调用中的列宽取信息，其余面板和不同标量类型沿用原入口。[第 257 轮费用账本](../../2026-12-05-presolve-parallel-hash-weights/evidence/next-phase-budget.json) · [第 248 轮结构和工作量](../../2026-12-05-cholmod-width-one-trsv/evidence/cost/report.md) · [第 231 轮结果](../../../2026-12-04-自主LP迭代记录.md#r231) · [第 242 轮结果](../../../2026-12-04-自主LP迭代记录.md#r242)

先确定实际启用的 OpenBLAS 对角平方根、非正主元、尾列倒数与乘积顺序。分别验证原位更新、舍入、非有限传播、失败前缀和原预算。仅使用实数双精度、列宽和既有状态等结构事实决定是否走特化，复核原警告、主元序号和出错后重试。分开记录对角处理和尾列处理的覆盖及净成本。在锁定的原生矩形因子、三路回代和故障恢复通过后，以同一公开质量和硬件的整题协议判定采用。[CHOLMOD 原始 C worker](https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/v7.14.1/CHOLMOD/Supernodal/t_cholmod_super_numeric_worker.c) · [CHOLMOD 论文](https://people.clas.ufl.edu/hager/files/cholmod_alg.pdf) · [OpenBLAS 工作区设计](https://github.com/OpenMathLib/OpenBLAS/blob/develop/common_stackalloc.h) · [参考 LAPACK](https://github.com/Reference-LAPACK/lapack/blob/v3.12.1/SRC/dpotrf.f)
