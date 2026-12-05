# 第 157 轮 正规方程符号图构造与容量预检

矩形 AAT 正规方程构造候选按每个右侧行的输入列前缀枚举 Gram 邻接。生成每列去重、升序的上三角 CSC，向 AMD 提供与原 Triplets 相同的索引序列。所有原对角、原贡献和 Gram 存储容量约束继续生效。用 AMD 同次排序给出的严格下三角因子项数上界 AMD_LNZ 核对精确结构预算。只有上界加保留行数满足同一上限时，才省去第二份已排列 Gram 和 QDLDL 精确计数。仍由原 CHOLMOD 核对超节点实际占位、分解数值和外层 KKT 及原模型精度。 [隔离 C++ 适配器](source/src/normal_cholesky.cpp) · [Gram 图构造](source/include/solver/detail/normal_gram_pattern.hpp)

锁定 AMD 文档说明 AMD_LNZ 为严格下三角项数上界。AMD 统计按消元前沿和稠密尾块累计。已在预算内的非负整数项在 binary64 精确表示。CHOLMOD 的超节点占位可能更大，继续检查实际容量。HiPO 论文比较了同一模型两种方程的符号和计算成本，Clp 与 MOSEK 报告提供长列边框的后续路线。 [AMD 上界](https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/v7.14.1/AMD/Include/amd.h#L197-L202) · [AMD 累计](https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/v7.14.1/AMD/Source/amd_2.c#L1515-L1582) · [CHOLMOD 存储](https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/v7.14.1/CHOLMOD/Supernodal/cholmod_super_symbolic.c#L651-L687) · [HiPO 论文](https://arxiv.org/html/2508.04370v1#S4.SS2) · [Clp 实现](https://github.com/coin-or/Clp/blob/master/src/ClpCholeskyBase.cpp#L2886-L2942) · [MOSEK 作者报告](https://docs.mosek.com/slides/ismp2012/dense.pdf#page=12)

## 固定对照

独立 C++ 组件检查 251 个结构、244 个实际 AMD/QDLDL 上界、496 个预算中断前缀，共 179,187 项通过。涵盖没有连接的行、重复的结构列、数值相消、确切排列和非法索引。 [独立组件](basis-gram-test.log)

固定原 91 例，采用单线程、seed 0、5 秒求解及 35 秒进程预算。性能和剖析共 819 条，包括 273 条独立诊断。标准 Windows 修复后当前 OpenBLAS 归档散列与第 153 轮发布时不同，本轮两个自主性能组使用同一链接程序开关控制，另核验正式基线的非计时轨迹。非计时的公开和私有报告与正式基线逐项一致。 [冻结计划](plan.json) · [原始记录](runs.jsonl.gz) · [离线复计](summary-reanalyzed.json)

| 分组 | 达标 | 墙钟 SGM10，秒 | 数值 SGM10，秒 |
| --- | ---: | ---: | ---: |
| 关闭 | 182/182 | 0.108647459 | 0.093728685 |
| 去重结构与上界 | 182/182 | 0.106914197 | 0.092228373 |
| HiGHS | 182/182 | 0.090344020 | 0.075769436 |

墙钟 SGM10 变化 -1.60%，数值 SGM10 变化 -1.60%，配对移位墙钟比的 95% 区间为 [0.9997189, 0.9999199]。通过首批采用门，正式发布前沿用同一标准独立复验。

| 分层计时 | 关闭，秒 | 开启，秒 |
| --- | ---: | ---: |
| KKT 准备 | 0.419413 | 0.328920 |
| 正规方程准备 | 0.244318 | 0.153920 |
| 符号分析 | 0.059307 | 0.052933 |
| CHOLMOD 数值分解 | 2.018482 | 2.008697 |

符号调用从 270 次降至 180 次。正规方程准备包含符号分析。第 153 轮归档按模型假定全部正规方程准备免费，墙钟 SGM10 也约为 0.10678 秒，与 HiGHS 的 0.09169 秒仍有差距。后续优先量化从同次结构中拆出高成本列是否值得，计入边框构造、回代和原 KKT 校验。 [现行正式成绩](../../2026-11-15-hsd-residual-block-max/evidence/official-closeout.json)


## 独立复验与正式发布

反序独立复验 546 次，三组各 182/182 达标，全部自主非计时轨迹复现。墙钟 SGM10 降低 1.2%，数值 SGM10 降低 1.67%，通过预定采用门。生产改动进入正式矩形 AAT 路径，加入现有 Normal 组件的结构回归。原 Normal 组件两模式通过，原 IPM 核心每个模式 167 组通过。正常 Windows Release 构建 21 项 CTest 全部通过。 [独立计划](confirm-plan.json) · [独立原始记录](confirmation/runs.jsonl.gz) · [独立汇总](confirmation/summary.json) · [原集成](normal-integration-result.json) · [生产回归](production-ctest.log)

固定六阶段 500 次完成进程核验，保持原兼容检查范围和失败记录。最终公开对照双方 91/91 达标，墙钟 SGM10 为自主 0.108272 秒、HiGHS 0.090840 秒，仍慢 19.19%。Netlib、HiGHS 两阶段的 182 个自主非计时结果均与第 153 轮一致。标准发布路径使用通过这次六阶段的原二进制，第 153 轮另保留版本文件。 [正式封存](official-closeout.json) · [非计时核对](official-equivalence.json) · [发布与命令行验证](production-deployment.json)
