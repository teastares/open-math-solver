# 第 265 轮单线程 DSYRK 下三角清零

第 264 轮复算显示，历史成功矩形包含 81 个公开模型、42,270 次下三角 DSYRK 更新和 481,903 个逐列清零。保持两个大前沿模型原费用时仍覆盖 350,608 列。第 187 轮历史窗口测得外层 DSYRK 共 445.718 毫秒，该数字包含乘加和其他驱动工作。第 264 轮折算整个窗口省 25% 时约省 1.035 毫秒 SGM10。真实清零费用单列。[上一轮复盘](../../2026-12-05-warm-basis-feasibility/evidence/postmortem.md) · [历史 DSYRK 费用](../../2026-12-05-potrf-front-output-tiles/evidence/cost/findings.md)

CHOLMOD 的左看分解在后代更新中，以正一和正零调用 DSYRK，按保留行数为下三角块确定物理跨度，相邻交叉矩形使用独立 DGEMM。锁版 OpenBLAS 的串行下三角驱动先通过实际 DSCAL_K 逐列把有效三角写为正零，然后执行原有更新。因此直接使用已知三角边界和行步长写对应槽，保留上三角、步长填充及邻接的交叉块。入口需要匹配锁定双精度内核、正一和正零及合法形状。不改变主元、乘加顺序、舍入规则、补救路径与任何 LP 验收。HiPO 的公开设计也将密集更新作为稀疏分解的主要工作，其分块表示与当前 CHOLMOD 路径各自保留。[CHOLMOD 论文](https://people.clas.ufl.edu/hager/files/cholmod_alg.pdf) · [HiPO 技术报告](https://arxiv.org/html/2508.04370v1#S4.SS4) · [CHOLMOD 调用](https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/v7.14.1/CHOLMOD/Supernodal/t_cholmod_super_numeric_worker.c#L791-L861) · [OpenBLAS 驱动](https://github.com/OpenMathLib/OpenBLAS/blob/v0.3.33/driver/level3/level3_syrk.c) · [逐列实现](https://github.com/OpenMathLib/OpenBLAS/blob/v0.3.33/driver/level3/syrk_k.c) · [实际零写内核](https://github.com/OpenMathLib/OpenBLAS/blob/v0.3.33/kernel/x86_64/dscal.c) · [BLAS 接口合同](https://www.netlib.org/blas/dsyrk.f)

隔离构建保留正式发行图，原版和候选共享矩形、失败和三路右端。先验收直接 BLAS 调用、真实矩形完整因子和返回值、失败恢复、相同物理核心预算和代表性形状时间。若观察到可信的整段收益，再按冻结的单线程、固定 91 题、共同原模型精度和时间预算做公开整题对照。任何失败都保留在相应分母中。
