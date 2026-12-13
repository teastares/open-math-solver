# 第 272 轮阶段复盘

## 当前差距

第 264–269 轮的正式构建未换，HiGHS 也保持同一版本，六批单线程差距在 6.25%–7.80% 之间。第 269 轮各 182/182 达标，正式版端到端 96.733 毫秒，HiGHS 91.039 毫秒。正式版需要缩短自身墙钟约 5.89%。第 263 轮四核候选相对四线程 HiGHS 慢 2.72%，配对区间包含持平，只能支持后续独立的并行研究。[前五批](../../2026-12-05-warm-phase-one-zero-pivot/evidence/strategy.md) · [第 269 轮固定对照](../../2026-12-05-warm-phase-one-zero-pivot/evidence/public/report.md) · [第 263 轮四核对照](../../2026-12-05-potrf-front-output-tiles/evidence/public-cpu4/report.md)

## 哪些工作能影响总分

逐条检查第 269 轮公开组原件散列、输入和分母。每对先取两端墙钟的移位对数差，时间以秒为单位，移位 10 秒。再按各阶段原始差除以该对原始墙钟差分配，同值时用导数。四项合计覆盖整题对数差。阶段使用各程序报告的计时范围，包含不同频率的检查，不能解读为同一个核函数的快慢。[复算代码](../source/review_release_gap.py) · [数值与分组](release-gap.json) · [原件身份](../../2026-12-05-warm-phase-one-zero-pivot/evidence/public/replay-proof.json)

| 指标 | 第 269 轮结果 | 解释 |
| --- | ---: | --- |
| 求解 | 46.87% | 正式版若只缩短该段，需对每题统一减少约 7.51% |
| 验算 | 44.01% | 假设只去掉正式版验算，SGM10 仍为 93.926 毫秒 |
| 读取 | 0.18% | 假设只去掉正式版读取，SGM10 仍为 91.990 毫秒 |
| 其余 | 8.94% | 含进程启动、未单列工作和退出 |
| 同时缩短求解和验算 | 需约 7.24% | 维持其他费用不变，逐条缩短后重算 SGM10 |

按输入的非零元数分组，少于 1,024 的 13 题占净差 3.86%，1,024–32,767 的 69 题占 203.06%，至少 32,768 的 9 题贡献 −106.91%。中间组的落后超过合计净差，因为规模较大的组整体更快。分组仅作事后归因，不用作运行时分派。前表的假设用于确定值得优化的范围，实际计分保留全部验算和读取。

## 方法取舍

第 266 轮首步校正节省了 22 次分解，端到端点估计快 0.80%，区间仍包含持平。第 267–269 轮尝试修复后段交叉基。第 269 轮辅助阶段拒绝减至 2 次，但换基由 142 增至 578 次，候选全组慢 1.84%。第 270 轮共用预处理将自主冷单纯形覆盖提高到 90/182，第 271 轮的 172 次改选没有增加达标数。[首步](../../2026-12-05-hsd-first-corrector-damping/evidence/postmortem.md) · [交叉基](../../2026-12-05-warm-phase-one-zero-pivot/evidence/postmortem.md) · [共用预处理](../../2026-12-05-cold-simplex-shared-presolve/evidence/postmortem.md) · [改选](../../2026-12-05-cold-simplex-primal-zero-pivot/evidence/postmortem.md)

本轮的两种恢复使 34 次运行继续，但原模型新增达标为零。尤其在零目标阶段，精化获准 18,559 次仍未多解出一道题。HiGHS 的对偶单纯形会在改善入列选择时对单位转置解精化，再按更高精度定价。Clp 在原始重建时直接检查真实残差。借鉴这些局部步骤能暴露数值误差，能否持续推进还取决于可行化、定价和换基的整体表现。下一次冷启动研究应先量出不可行量随实付步的变化，再决定是修复更新精度还是改变可行化策略。[本轮配对](postmortem.md) · [HiGHS 具体调用](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/simplex/HEkkDual.cpp#L1736-L1770) · [Clp 原始重建](https://github.com/coin-or/Clp/blob/master/src/ClpSimplex.cpp#L1039-L1147) · [Carson 与 Higham 精化分析](https://eprints.maths.manchester.ac.uk/2562/)

固定单线程目标优先回到每代都使用的 KKT 均衡。以已有矩阵最大幅值做对称二幂缩放，同时观察分解、精化和整题费用。第 221 轮表明简单缓存旧尺度未带来收益，本轮选择的下一项直接改变尺度生成和作用方式，必须核对同精度下的全部变化。Gurobi 的并发 LP 策略说明多算法竞争还消耗核心及额外模型副本。并行方案继续使用独立的同硬件资源协议，不能把四核差距和单线程差距合并。[下轮方案](../../2026-12-13-kkt-radix-equilibration/evidence/design.md) · [Gurobi 连续模型参数指南](https://docs.gurobi.com/projects/optimizer/en/current/concepts/parameters/guidelines.html#choosing-the-method-for-lp-or-qp)

第 269 轮的原始计时仅本机，归档位于 `knowledge/experiments/data/2026-12-05-warm-phase-one-zero-pivot/evidence/public/runs.jsonl.gz`。解压后按[复算程序](../source/review_release_gap.py)依次传入原始 JSONL、同目录复算凭据及一个新输出路径。
