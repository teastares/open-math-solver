# 第 177 轮 小型原始 Schur 的连通分量观测

本轮在实际 AAT 构造入口读取已生成的有符号上三角 CSC，统计零项、单项与多项原始列。由每行多项列之间的连接计算无向连通分量，记录正向和反向 Schur 的结构配对数、各分量阶数平方及立方和、压缩因子存储估计、观测工作区及实付耗时。当前求解继续沿用原生产因子，原数值与报告验收贯穿整个过程。 [C++ 观测](source/include/solver/detail/small_primal_structure.hpp) · [接线](source/src/ipm.cpp)

HiPO 用实际符号运算量与超节点条件比较正规方程和增广系统。SuiteSparse KLU 的块分解展示了按图分量隔离独立子系统的原则，KLU 使用的非对称强连通分量与本轮多项原始列的无向图定义各有适用范围。本轮的统计用于估计下轮分解的构造成本，实际速度仍需按原 LP 运行验证。 [HiPO §4.2](https://arxiv.org/html/2508.04370v1#S4.SS2) · [HiPO 源码](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/hipo/ipm/FactorHiGHSSolver.cpp#L316-L338) · [KLU 文档](https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/v7.14.1/KLU/Doc/KLU_UserGuide.tex)

独立原生组件核对 1,539 个图、41,711 项断言和 93 个预算中断前缀，包括实际立方溢出及工作区超限。候选关闭和恢复生产的 21 项 CTest 各全部通过，四条 CLI 开关结果的非计时字段一致，覆盖正常 AAT 与真实结构回退。 [组件记录](structure-native.log) · [组件出处](structure-native-proof.json) · [关闭回归](ctest.log) · [恢复回归](restored-ctest.log) · [CLI 接线](smoke.json)

固定原 91 个公开 LP，每个模型用同一候选各运行一次关闭和开启观测，按索引交替顺序。182 次过程保留原单线程、种子 0、5 秒求解、35 秒进程上限、完整非计时轨迹比较及第 167 轮生产轨迹复核。 [计划](plan.json.gz) · [原始记录](public/runs.jsonl.gz) · [离线复算](summary-reanalyzed.json)

关闭和开启各 91/91、91/91 达标，91/91 对非计时路径一致，问题账本有 0 条。共收到 91 份实际构造观测，完整 91 份、容量终止 0 份。观测分析实付 12.963 毫秒。 [逐模型统计](public/summary.json)

完整观测中 2 个模型存在多个长列连通分量。按实际行配对数、短列贡献、长列对角与分量立方和不超过 800 万，且压缩宽精度因子存储不超过 64 MiB 的保守成本界，分量方式覆盖 26 个，把全部长列作单一稠密块时覆盖 26 个。该代理只计入估计因子存储，实际候选还需计入完整状态与暂存空间，其成本界与第 175 轮内核的精确准入条件各有范围。数值条件、方向验收及端到端收益仍需实测。 [完整统计](public/summary.json)

作为费用背景，同批关闭和开启的实付墙钟 SGM10 为 0.104464693 与 0.105806371 秒。开启观测后的耗时计入本次公共过程，统计不作为新的求解提速或采用结论。 [原始计时](public/runs.jsonl.gz)

| 模型 | 保留行 / 多项列 | 分量 / 最大分量 | 行配对数 | 分量立方和 | 估计压缩因子字节 | 原因子后端 / 维数 |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| seba.mps | 2 / 3 | 1 / 3 | 12 | 27 | 96 | normal_cholmod_aat / 2 |
| afiro.mps | 7 / 10 | 1 / 10 | 80 | 1000 | 880 | normal_cholmod_aat / 7 |
| sc50b.mps | 15 / 15 | 1 / 15 | 186 | 3375 | 1920 | normal_cholmod_aat / 15 |
| sc50a.mps | 17 / 16 | 1 / 16 | 239 | 4096 | 2176 | normal_cholmod_aat / 17 |
| vtpbase.mps | 26 / 33 | 1 / 33 | 379 | 35937 | 8976 | normal_cholmod_aat / 26 |
| beaconfd.mps | 10 / 24 | 1 / 24 | 411 | 13824 | 4800 | normal_cholmod_aat / 10 |
| sc105.mps | 34 / 33 | 1 / 33 | 554 | 35937 | 8976 | normal_cholmod_aat / 34 |
| scagr7.mps | 57 / 71 | 1 / 71 | 973 | 357911 | 40896 | normal_cholmod_aat / 57 |
| sc205.mps | 67 / 66 | 1 / 66 | 1171 | 287496 | 35376 | normal_cholmod_aat / 67 |
| kb2.mps | 37 / 28 | 1 / 28 | 1194 | 21952 | 6496 | normal_cholmod_aat / 37 |
| recipe.mps | 35 / 50 | 7 / 10 | 1239 | 3560 | 3632 | normal_cholmod_aat / 35 |
| scorpion.mps | 69 / 78 | 1 / 78 | 1695 | 474552 | 49296 | normal_cholmod_aat / 69 |
| stocfor1.mps | 48 / 50 | 1 / 50 | 1770 | 125000 | 20400 | normal_cholmod_aat / 48 |
| bore3d.mps | 28 / 44 | 1 / 44 | 2082 | 85184 | 15840 | normal_cholmod_aat / 28 |
| blend.mps | 47 / 50 | 1 / 50 | 2342 | 125000 | 20400 | normal_cholmod_aat / 47 |
| adlittle.mps | 53 / 93 | 1 / 93 | 2467 | 804357 | 69936 | normal_cholmod_aat / 53 |
| lotfi.mps | 106 / 199 | 1 / 199 | 2496 | 7880599 | 318400 | normal_cholmod_aat / 106 |
| agg.mps | 163 / 100 | 1 / 100 | 3646 | 1000000 | 80800 | normal_cholmod_aat / 163 |
| share2b.mps | 86 / 72 | 1 / 72 | 3942 | 373248 | 42048 | normal_cholmod_aat / 86 |
| share1b.mps | 92 / 190 | 1 / 190 | 9056 | 6859000 | 290320 | normal_cholmod_aat / 92 |
| bandm.mps | 166 / 194 | 1 / 194 | 10425 | 7301384 | 302640 | normal_cholmod_aat / 166 |
| boeing2.mps | 141 / 137 | 1 / 137 | 10556 | 2571353 | 151248 | normal_cholmod_aat / 141 |
| brandy.mps | 92 / 159 | 1 / 159 | 28635 | 4019679 | 203520 | normal_cholmod_aat / 92 |
| israel.mps | 163 / 137 | 1 / 137 | 43705 | 2571353 | 151248 | normal_cholmod_aat / 163 |
| fit1p.mps | 627 / 24 | 1 / 24 | 58840 | 13824 | 4800 | normal_cholmod_aat / 627 |
| fit2p.mps | 3000 / 25 | 1 / 25 | 249939 | 15625 | 5200 | factorhighs / 16525 |

在完整观测中，同时满足多项列数小于保留行数且反向行配对与分量立方和低于正向列配对的有 2 个模型。多个分量的模型数量较少，本次按分量拆分没有增加落入保守成本界的模型数。下一轮应核对这些结构是否能通过原方向残差及完整 LP 验收，并支付构造、恢复和失败重做费用。 [逐模型结构](public/summary.json)

| 模型 | 保留行 | 多项原始列 | 正向列配对 | 反向行配对加分量立方 | 原实际因子存储 |
| --- | ---: | ---: | ---: | ---: | ---: |
| fit1p.mps | 627 | 24 | 1837906 | 72664 | 393129 |
| fit2p.mps | 3000 | 25 | 34883977 | 265564 | 67943 |

本轮完成结构成本观测，生产使用第 167 轮。后续分解需复用同一原 KKT 与 LP 质量合同。 [结项](closeout.json)
