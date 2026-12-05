# 第 248 轮 单列超节点的单右端三角回代

本轮用第 241 轮同一正式可执行文件的阶段剖析映射到第 247 轮公开对照。分解及装配若独自承担追平差距，需要节省约 20.34%。正规方程三角回代是可组合的一个局部方向，单独的机会由逐模型账本量化。第 135 轮绕过单位置换的外层包装，第 155 轮合并同代右端，第 161 轮替换分解时的单列后代更新。这几个分支都与本轮两个单右端 DTRSV 位点不同。[第 247 轮对照](../../2026-12-05-hsd-quadratic-step/evidence/public/report.md) · [同程序的阶段原件](../../2026-12-04-hsd-diagonal-crash/evidence/startup-profile/runs.jsonl.gz) · [第 155 轮多右端](../../2026-11-15-hsd-pair-rhs/evidence/report.md) · [第 161 轮直接外积](../../2026-11-15-cholmod-rank-one/evidence/report.md)

CHOLMOD 的实数双精度单右端前向与后向超节点分别调用 DTRSV(L,N,N) 和 DTRSV(L,C,N)。对宽度恰为 1 的合法块，锁版 OpenBLAS 的三角内核执行一次原位 binary64 除法，通用入口仍申请临时工作区。本轮只替换这两处调用前的判断与一次除法。保留原 DGEMV、工作区、合法性检查、递推顺序、多右端与其他类型。在原 BLAS 整数范围之外或已有 BLAS 失败时走原入口。候选隔离链接，不动正式程序和源码。HiPO 对分解和回代分别计费，原技术报告用于量级和接口比较。[CHOLMOD 技术报告](https://people.clas.ufl.edu/hager/files/cholmod_alg.pdf) · [CHOLMOD 锁版回代](https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/v7.14.1/CHOLMOD/Supernodal/t_cholmod_super_solve_worker.c) · [OpenBLAS 锁版入口](https://github.com/OpenMathLib/OpenBLAS/blob/v0.3.33/interface/trsv.c) · [HiPO 报告](https://arxiv.org/abs/2508.04370)

先核对正式源码、依赖和编译命令。组件逐位核对 1×1 BLAS 与候选，覆盖四种舍入、零符号、非有限值、次正规数和异常标记。使用正式锁版库重放冻结的真实矩形与多个右端，核对因子、真残差、原输出和失败恢复。独立记录单列位点的结构覆盖与旧计时上界。通过数值检查再按原协议测其速度。整题对照固定 91 个公开 LP，每臂每题两次，单线程、同一精度、5 秒求解和 35 秒进程时限，保留完整非计时比较和失败计分。只有通过原正序、反序与发布验证才能采用。
