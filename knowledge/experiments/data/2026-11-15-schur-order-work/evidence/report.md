# 第 173 轮 正规方程结构排序

沿用第 162 轮冻结的 91 个公开 LP，使用 CPU 单线程、种子 0、5 秒求解和 35 秒进程上限。两个自主侧共用同一 C++ 程序。排序候选比较同一 Gram 结构的原 AMD、RCM 及关闭激进吸收的 AMD，只选择能减少标量运算估计且填充不增加的顺序。排序后的实际 CHOLMOD 超节点存储仍按原限制校验，超限时走原 AMD。 [生产适配器候选](source/src/normal_cholesky.cpp) · [符号成本](source/include/solver/detail/normal_order_work.hpp) · [RCM](source/include/solver/detail/normal_rcm_ordering.hpp)

标量浮点运算和严格下三角项来自符号计数。公开因子槽由实际分解程序报告，含超节点存储。已记录的搜索费包括 AMD 基线评分、候选评分和已发生的排序容量回退。进程墙钟包含分解、迭代、原模型终验和搜索实际总成本。 [冻结计划](plan.json.gz) · [首批原始记录](public/runs.jsonl.gz) · [首批复算](summary-reanalyzed.json)

Cuthill–McKee 从稀疏结构获得排序，反向版本后来有直接的稀疏矩阵对照研究。LP 内点法也有稠密列与多级排序的实现对照。第 173 轮在同一 Gram 结构上只测试内置排序候选。 [Cuthill 与 McKee](https://doi.org/10.1145/800195.805928) · [Liu 与 Sherman](https://doi.org/10.1137/0713020) · [Rothberg 与 Hendrickson](https://pubsonline.informs.org/doi/abs/10.1287/ijoc.10.1.107)

HiPO 与 Gurobi 的算法资料都说明排序是稀疏分解的可配置选择。HiPO 源码含 RCM，开启 METIS 时可在 AMD 与 METIS 间做符号比较。本轮生产构建关闭 HiPO 和 CHOLMOD Partition，独立 METIS 的 v113 与 v114 也已有归档结项。CHOLMOD 的组合排序搜索以填充为比较指标，本轮在填充不增加的条件下比较标量运算估计。超节点存储槽、BLAS 分组与实际时间由数值分解决定。 [HiPO 论文](https://arxiv.org/html/2508.04370v1#S4.SS2) · [HiPO 源码](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/hipo/ipm/FactorHiGHSSolver.cpp#L363-L520) · [Gurobi BarOrder](https://docs.gurobi.com/projects/optimizer/en/current/reference/parameters.html#parameter:BarOrder) · [CHOLMOD 源码](https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/v7.14.1/CHOLMOD/Cholesky/cholmod_analyze.c#L718-L777) · [v113 与 v114](../../../../../changelog/2026-11-01.md)

真实 C++ 路径的小型合成 LP 对照选中非激进 AMD，符号严格下三角项由 68 降至 67，标量运算估计由 520 降至 503，两侧经原 LP 检查后的目标均为 45。 [两次求解与排序标记](alternate_order_smoke.json)

## 固定公开对照

| 批次 | 配置 | 有效进程 | 原质量达标 | 两次均达标模型 | 墙钟 SGM10（秒） | 数值 SGM10（秒） |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 首批 | 原 AMD | 182/182 | 181/182 | 90/91 | 0.188351703 | 0.112037513 |
| 首批 | 结构排序候选 | 182/182 | 182/182 | 91/91 | 0.104581260 | 0.089844546 |
| 首批 | HiGHS | 182/182 | 182/182 | 91/91 | 0.090610616 | 0.075585171 |

首批记录 180/182 个成功矩形 AAT 构造标记。保留 AMD 142 次，应用 RCM 14 次，应用非激进 AMD 24 次，其中容量回退到原 AMD 0 次。实际换序涉及 19 个模型，19 个模型两次均换序。已标记构造的搜索实付合计 0.137679 秒，中位数 0.187 毫秒。实际换序过程的搜索实付合计 0.026062 秒。 [逐对账本](pair-diagnostics.json)

实际换序过程的符号严格下三角项合计少 148,888，标量浮点运算估计少 88,493,988。共同达标的实际换序对子中，公开因子存储槽合计由 1,907,124 变为 1,594,056。冻结比较产生 40 条非计时等价差异记录。 [逐对账本](pair-diagnostics.json) 符号运算估计减量的 99.91% 来自 `maros-r7.mps`。该模型共同达标对的候选墙钟变化为 -33.46、-20.25 毫秒。 [逐对账本](pair-diagnostics.json)

墙钟与数值 SGM10 变化分别为 -44.48% 和 -19.81%。模型配对移位墙钟比 95% 区间为 [0.975468775, 1.000083101]。原共同质量、非计时兼容性和净时间的采用判定为未通过。 [结项](closeout.json)

两次均达标的候选和 HiGHS 墙钟 SGM10 差为 +15.42%。 [冻结结果](closeout.json)

`degen2.mps` 第 2 次的 baseline 进程触发程序身份校验。启动前 SHA-256 为 `e23eecf26feda5294cbd5fb99d2f931314b84149e1e35c6e0b18e320fd305d5a`，退出后为 `eb24301e03c6c50e2e631205c1f588aa5b05a69b35a6c90427a9c2e85436989d`，冻结值为 `eb24301e03c6c50e2e631205c1f588aa5b05a69b35a6c90427a9c2e85436989d`。该行按原规则保留进入计分，以这条受罚对照计算的全套汇总差不能量化排序带来的加速。 [逐对账本](pair-diagnostics.json)

该组各进程均正常退出并返回已解，候选保留原 AMD，两自主进程的公开报告逐字段相同（计时除外）。冻结完整性比较派生的记录包括非计时轨迹不等价、关闭侧未复现第 167 轮生产 IPM 非计时报告、未实际换序的候选改变了非计时轨迹。 [逐对账本](pair-diagnostics.json)

失败记录含 degen2.mps（baseline，optimal，1 次），按原 5 秒数值与 35 秒墙钟规则计分。 [逐对账本](pair-diagnostics.json)

## 生产结项

公开对照未通过采用要求，标准求解器沿用第 167 轮正式程序。 首批未通过预定采用门，未启动反序复验。 [结项](closeout.json)

既有正式六阶段仍引用第 162 轮，各侧 91/91 达标。自主齐次 IPM 和 HiGHS 的墙钟 SGM10 分别为 0.104597 秒与 0.090800 秒。 [正式成绩](../../2026-11-15-hsd-scaling-reuse/evidence/official-closeout.json)
