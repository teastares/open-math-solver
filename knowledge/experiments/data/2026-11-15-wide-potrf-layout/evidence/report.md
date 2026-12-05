# 第 145 轮 宽超节点 POTRF 的紧凑布局对照

宽块中可压缩的调用很少。固定公开 LP 的 491 次宽 POTRF 中，477 次原步长已等于块宽。其余 14 次用相同的 OpenBLAS 分解时，原步长与紧凑布局的结果、状态和整个下三角逐位一致。包含复制和缓冲分配，紧凑布局累计多用 0.1763 毫秒，没有通过推进条件。生产使用第 137 轮。[逐模型结果](summary.json) · [结项](closeout.json)

## 原始依据与实现

CHOLMOD 的 CPU 超节点路径在同一个矩形面板中以 lda = nsrow 分解宽为 nscol2 的对角块，后续三角求解继续使用原面板。Reference LAPACK 的 DPOTRF 合同只使用下三角，正 INFO 标出首个非正定主子式。SuiteSparse 的包装器还在 BLAS 整数范围错误或已不可调用时设置 INFO=1，因此账本另外核对 blas_ok。HiPO 技术报告借助另一种面板布局优化其稠密工作，其实现与此处的 CHOLMOD 方程不同。Andersen 等的混合存储 Cholesky 报告说明布局转换本身也有成本。 [CHOLMOD 源码](https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/v7.14.1/CHOLMOD/Supernodal/t_cholmod_super_numeric_worker.c) · [OpenBLAS 0.3.33](https://raw.githubusercontent.com/OpenMathLib/OpenBLAS/v0.3.33/interface/lapack/potrf.c) · [Reference LAPACK](https://www.netlib.org/lapack/explore-html/d2/d09/group__potrf_ga84e90859b02139934b166e579dd211d4.html) · [HiPO 报告](https://arxiv.org/html/2508.04370v1#S4.SS4) · [混合存储报告](https://www.numerical.rl.ac.uk/media/reports/aggrwRAL2004017.pdf)

在隔离的 C 数值内核中，宽度至少 129 且 lda 大于块宽时复制两个原步长输入，保持原地址的缓存行偏移。真实分解先执行并继续推动生产求解。其后在独立副本上对照原步长 DPOTRF 和紧凑路径，紧凑路径依次计时下三角复制、同一库的 DPOTRF、下三角回写。两条重放顺序在适配器生命周期内交替，两条分解均使用原调用的同一数学输入。计时区外的两个参考副本制备只用于隔离对照，候选的实际压紧、解压和缓冲分配均计入费用。总缓冲上限为 128 MiB，已紧凑、预算或环境不具备等情况分别计数，逐位比较和日志在候选时间之外。失败时上下文与真实下三角仍由原分解决定，测得的副本影响只用于判断是否值得继续。 [C 内核重放](source/evidence/potrf_replay.h) · [搬运函数](source/evidence/packed_potrf.h) · [冻结计划](plan.json)

## 固定公开 LP

沿用第 137 轮固定最终 91 个模型、原模型质量检查、单线程、seed 0、5 秒求解预算及 35 秒进程超时。两组共 182 次均有效且达标，自主侧的 91 份非计时报告及数值轨迹逐份匹配正式发行。16 个模型出现宽调用，每个模型的宽调用数量均与第 138 轮的独立宽度探针一致。全部 14 次实际重放来自同一模型，块宽 202，原步长 411，均返回 INFO=0。14 次出现正 INFO 的实际宽调用都已是紧凑布局。有限范围的实际重放和对照副本的缓存状态限制了计时的解释范围。 [交叉核验](crosscheck.json) · [第 138 轮独立宽度记录](../../2026-11-15-supernode-relax/evidence/width-profile/summary.json)

| 14 次同点重放 | 累计毫秒 |
| --- | ---: |
| 原步长 POTRF | 1.1269 |
| 复制到紧凑布局 | 0.0903 |
| 紧凑布局 POTRF | 1.1177 |
| 回写原布局 | 0.0396 |
| 工作区分配及释放 | 0.0556 |
| 紧凑路径多耗时 | 0.1763 |

原步长先跑、紧凑布局先跑两种顺序各 7 次。扣除两次复制后净收益分别为 −0.0626、−0.0581 毫秒，尚未扣除共享分配。按模型将完整净成本映射到冻结正式结果，估计墙钟 SGM10 由 0.110860876 秒到 0.110862767 秒。此数只是保留原轨迹的阶段估计，正式固定六阶段结果以第 137 轮为准。[182 条原始记录](runs.jsonl.gz) · [正式成绩](../../2026-11-15-aat-panel/evidence/production/final-closeout.json)

最终列复制的独立测试 4 组全通过，覆盖紧凑与非紧凑、实际 OpenBLAS 分解成功与正 INFO 的部分结果、原上三角及步长填充不变。C++ Normal 组件及 167 组 IPM 内核测试分别在关闭和开启配置下通过。初次隔离编译定位到 CHOLMOD 的 blas_ok 采用 int，按上游类型修正后编译通过，保留初始编译日志。 [最终组件](basis-packed-test.log) · [Normal](test_normal_cholesky-on.log) · [IPM](test_ipm_kernel-on.log) · [初次编译](native-compile-first.log)

## 后续方向

下一步仍测同一批真实宽块，优先改变分解的算术与调度，并保留原步长和 BLAS，以覆盖 477 次已紧凑的调用。ReLAPACK 递归分解是可直接与锁定 OpenBLAS 对照的实现候选，需要核对原 INFO 与独立分解残差，再验证完整 LP。既有成本估计显示即使 POTRF 全免费，SGM10 仍约 0.102423 秒。保留稀疏分解表示或自主单纯形的独立研发路线，以继续缩减完整差距。 [ReLAPACK 开源实现](https://github.com/HPAC/ReLAPACK/blob/master/src/dpotrf.c) · [ReLAPACK 论文](https://arxiv.org/abs/1602.06763) · [历史全 POTRF 上限](../../2026-11-15-supernode-relax/evidence/release-headroom.json)

