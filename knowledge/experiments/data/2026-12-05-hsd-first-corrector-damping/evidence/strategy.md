# 第 266 轮 阶段复盘与首轮二阶校正

## 固定基准与差距

第 265 轮单线程固定公开 LP 含 91 题，各跑两次。正式第 230 轮和 HiGHS 1.15.1 都为 182/182。正式端到端 SGM10 为 98.042 毫秒，HiGHS 为 90.952 毫秒。以秒计时并用 10 秒作移位，最终显示为毫秒。正式版尚需缩短 7.232% 的端到端耗时。第 263 轮四核候选与 HiGHS 的 2.72% 点差属于独立探索，配对区间含持平。[第 265 轮报告](../../2026-12-05-dsyrk-beta-zero/evidence/public/report.md) · [第 263 轮四核](../../2026-12-05-potrf-front-output-tiles/evidence/public-cpu4/report.md)

正式程序在 91 题中有 11 题更快。1,024–8,191 个非零元的 49 题贡献配对净移位对数差距的 78.6%。公开原件中 HiGHS 的 91 题都有实际单纯形迭代记录，两次重复的迭代数逐题相同。锁定源码的初始默认策略为对偶单纯形，各题原始、对偶及后处理清理的迭代拆分未记录。[HiGHS 自动路径源码](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/lp_data/HighsSolve.cpp) · [默认单纯形选项](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/lp_data/HighsOptions.h)

把第 262 轮每题原独占阶段计时匹配到第 265 轮，并完整保留原验证、预算和样本，若只有数值分解得到改善，需要节省约 36.4% 才达 HiGHS 的本批点估计。固定两个本来已明显领先的分解重题的费用后，其余问题的数值分解全部免费也只达到约 92.285 毫秒。这个反事实投影用于衡量投入方向。阶段方案的实际速度以匹配构建的完整公开实测为准。

## 历轮收获与取舍

| 同类尝试 | 已获得的证据 | 下一轮选择 |
| --- | --- | --- |
| 移除每步可以确认的重复工作 | 第 207、215、230 轮采用首验后直接接管 Newton 方向、复用有限值检查等，收益传到整题。第 156 轮已测过同一模型结构复用，候选提取与验算累计仅降约 38 毫秒，配对区间含持平。第 253 轮 2,021 次评估中只可严格省去 11 次对偶验证。 | 原模型的动态验算继续保留。重复模型结构检查已经验证过，优先寻找覆盖更广且能减少后续求解次数的改动。 |
| 每步投入更多工作以换取更少的迭代或分解 | 第 247 轮省 156 次分解，但多做 338 次缩放精化，墙钟慢 22.92%。第 264 轮暖基原始可行化减少 50 个外层步，新增 318 次换基后整体慢 0.91%。 | 用总分解、回代、真实残差和原模型验收测量净效果，少做外层步骤本身只是过程指标。 |
| 微调稀疏分解与预处理 | 第 261 轮原生预求解快约 2%，整题约 0.24%。第 265 轮完整暖分解路径快约 2%，整题约 0.30%，均未采用。四核宽前沿在部分模型加速，完整四核成效仍需复验。 | 内核安排按模型覆盖和整题可回收成本排序。优先减少结构和数值工时，再按实测判断并行区间。 |

[第 156 轮](../../2026-11-15-hsd-candidate-verification/evidence/report.md) · [正式优化汇总](../../../../../readme.md#production-updates) · [12 月 5 日逐轮记录](../../../2026-12-05-自主LP迭代记录.md)

## 其他求解器与本项目的路线选择

- HiGHS 默认自动选择通常走双单纯形，在求解器里维护换基因子、边权和定价。HiPO 则代表不同的稀疏内点路线，按结构处理正规和增广系统，并将稀疏分解分区。这两条路线解释了为什么只复刻一个分解内核无法代表 HiGHS 的端到端竞争力。[HiGHS 自动选择](https://ergo-code.github.io/HiGHS/dev/solvers/#automatic-solver-selection) · [HiGHS 1.15.1 双单纯形源码](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/simplex/HEkkDual.cpp) · [HiPO 技术报告](https://arxiv.org/html/2508.04370v1)
- IPX 的技术报告描述了从对角预处理转到换基更新的预处理，再将已有基用于交叉。当前 C++ 路线的内点法分解与交叉构基是各自承担的工作。后续可在现有初始基、稀疏换基核心和真实残差接口上验证共享基的成本收益，衡量建基、更新、失败恢复及原模型验收的总开销。[IPX 技术报告](https://webhomes.maths.ed.ac.uk/~gondzio/reports/ipmBasis.pdf) · [IPX 1.15.1 源码](https://github.com/ERGO-Code/HiGHS/tree/v1.15.1/highs/ipm/ipx)
- Gurobi 的 LP 并发按线程预算让单纯形与内点等路径竞争。cuOpt 提供 CPU 双单纯形、GPU 稀疏 barrier 和 GPU PDLP。继续用同预算的一核正式协议计分。之后单独比较固定多核或同型 GPU 上的耗时、覆盖、传输成本和峰值内存，保留先到可信答案的方案实际消耗的核时及取消其他任务的费用。[Gurobi 并发说明](https://docs.gurobi.com/projects/optimizer/en/current/features/concurrent.html) · [cuOpt 凸优化文档](https://docs.nvidia.com/cuopt/user-guide/latest/convex-features.html)

## 本轮冻结的改动

Clarabel 在第一个实际 Newton 迭代中用已算出的一阶仿射可行步长 α 缩放 Mehrotra 二阶校正，后续迭代恢复原二阶系数。Tulip 使用完整仿射二阶项并独立计算中心化量。第 90 轮对中心化量的改动与本轮二阶项缩放不同，第 247 轮增加额外试步，本轮仍在原有两方向求解内完成。本次只将 Clarabel 思路应用于现有生产 C++ 的齐次路线，在隔离构建验证。[Clarabel v0.11.1 预测校正调度](https://github.com/oxfordcontrol/Clarabel.rs/blob/v0.11.1/src/solver/core/solver.rs#L326-L374) · [Clarabel 二阶项](https://github.com/oxfordcontrol/Clarabel.rs/blob/v0.11.1/src/solver/implementations/default/variables.rs#L73-L100) · [Tulip 齐次内点论文](https://arxiv.org/abs/2006.08814)

原有仿射步长、σ 和方向的精度与预算原样计算。若为第一外层迭代，向量二阶项使用 α·(Δs·Δz)，标量项使用 α·(Δτ·Δκ)，留在原乘积后执行同一个有限数处理。α 为 1 时执行原计算顺序，后续外层及 Mehrotra 路径沿用原式。原预处理、交叉、原模型验算和失败预算继续执行。测量固定公开集的合格覆盖、端到端、数值耗时、分解与方向数量。候选数值轨迹允许改变，验收口径一致。正式候选采用还须独立复验、匹配发布优化和完整回归。

[前一批逐题诊断与复算](baseline.md) · [第 266 轮结果与取舍](postmortem.md)
