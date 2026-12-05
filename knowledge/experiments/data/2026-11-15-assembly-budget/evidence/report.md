# 第 163 轮 数值稀疏装配的预算合批

第 162 轮正式公开轨迹包含 1,972 次 KKT 分解和 1,950 次矩形正规方程装配。按第 161 轮生产分项与历史结构同轨迹复算，相关循环预计从 8,820,981 次预算查询减到 258,243 次。这不含库调用前后等固定检查。矩形交叉项来自第 136 轮相同结构的账本，结构回退个例用冻结输入重算。调用数量不代表机器指令数或测得耗时。 [工作量复算](phase-evidence/budget-counts.json) · [计数口径](phase-evidence/budget-notes.md) · [生产分项](../../2026-11-15-cholmod-rank-one/evidence/profile-r160/report.md)

Ruiz 的技术报告给出原对称均衡结构。HiPO 共享 HiGHS 计时器并在迭代阶段边界检查中断，IPX 在分解前检查中断。本次额外保留自有稀疏循环内的固定工作量检查，采用项目原回代合批已有的 256 间隔。 [Ruiz 技术报告](https://epubs.stfc.ac.uk/work/29557) · [HiPO](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/hipo/ipm/Solver.cpp#L40-L62) · [IPX](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/ipx/ipm.cc#L75-L95)

按正式构建验证的 C++ 候选 在耦合 KKT 的均衡因子生成和数值 CSC 项扫描中分别每 256 个坐标或槽检查原绝对期限。显式对角保证每个 KKT 列都被槽扫描覆盖。矩形 AAT 的原始列头和交叉项各自每 256 项检查，空列与长列均受约束。对偶对角阶段和库调用前后的检查保留。非耦合调用沿用旧节奏，首次回调前固定本次矩形装配的检查方式。浮点算式、因子有效状态、失败保留和原模型终验保持。合批改变的检查点之间仍按同一绝对截止时间判断。 [KKT 装配](source/src/ipm.cpp) · [矩形装配](source/src/normal_cholesky.cpp)

Windows Release 正常构建 12 步，21 项 CTest 全部通过。新增组件覆盖 1,025 个原始列中仅五个有交叉项、单原始列有 257 个交叉项、回调模式快照和 15 个真实预算中断位置。中断不能使用旧因子，完整重试和独立原 KKT 方程通过。 [构建](build.log) · [回归](ctest.log) · [C++ 组件](source/tests/test_ipm_kernel.cpp)

## 固定公开对照

固定 91 例，单线程、seed 0、5 秒求解及 35 秒进程预算，使用原质量和失败计分。每批三组各执行两次，每组均 182/182，共 1,092 次过程。自主侧公共与私有非计时轨迹一致。 [首批计划](plan.json.gz) · [首批原件](public/runs.jsonl.gz) · [首批复算](summary-reanalyzed.json) · [复验计划](confirmation-plan.json.gz) · [复验原件](confirmation/runs.jsonl.gz) · [反序复算](confirmation-reanalyzed.json)

| 批次 | 第 162 轮墙钟秒 | 候选墙钟秒 | HiGHS 墙钟秒 | 候选墙钟降低 | 候选数值时间降低 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 首批 | 0.103704 | 0.102503 | 0.090350 | 1.16% | 1.59% |
| 反序复验 | 0.103730 | 0.102691 | 0.090410 | 1.00% | 1.26% |

首批配对移位墙钟比的 95% 区间为 [0.999827373, 0.999926698]。反序复验区间为 [0.999791834, 1.000012874]。按各模型的两次均值，51/91 个模型两批墙钟均下降，82/91 个模型两批数值时间均下降。

## 生产验证

配对结果未达到事先冻结的采用要求。已从快照恢复第 162 轮生产源码并正常重建，全部 21 项回归通过，标准发行继续使用完成正式验证的第 162 轮原文件。 [恢复构建](restored-build.log) · [恢复回归](restored-ctest.log) · [结项](closeout.json)

后续从已付费的仿射与校正方向寻找同点组合，优先量化对实际归一可行性和互补性的净改善，以及新增扫描的成本。按原五块验算接受方向，保持原步作为基线。 [Colombo 与 Gondzio §4.3](https://www.maths.ed.ac.uk/sites/default/files/atoms/files/colombo.pdf)
