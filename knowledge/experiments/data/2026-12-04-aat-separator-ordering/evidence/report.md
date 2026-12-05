# 第 211 轮 矩形 AAT 的分隔排序

## 结果

90 个实际矩形 AAT 的原排列全部复现原生超节点边界、行表、数值槽偏移、精确列计数与总槽数。METIS 和 NESDIS 各 90/90 完成。固定选择仅考虑估算分解工作下降、下三角存储未增加、数值槽在原结构预算内的排列。最终 55 个矩阵选 METIS，7 个选 NESDIS，28 个沿用原顺序。按既有成功世代计，工作代理由 216,323,962,933 降到 120,037,746,064，下降 44.51%。此量是三倍估算浮点工作，由超节点面板立方项、TRSM、SYRK、GEMM 的模型相加得到。[符号计划](symbolic/plan.json) · [符号结果](symbolic/summary.json) · [原生布局](symbolic/native-io.zip)

固定 91 个公开 LP 每个运行一次，用正式质量和同一资源预算校验。共同质量与完整非计时轨迹均为 91/91。90 个 AAT 路径采集 236 个真实成功世代，每个保存实际矩形值、常量/仿射/校正的首三路约化右端及对应实际回代解。原图使用 FactorHiGHS 的一例继续保留。首次试采 1/8/16 代时，第一代用于初始化，无法生成约定的三路完整右端。其 91 次原始报告和已有 146 份快照均保留。修订计划改采 2/8/16 代。[最终采集摘要](capture/summary.json) · [首次采集摘要](capture-first-attempt/summary.json)

用相同矩形系数和右端，逐个独立重放 236 个既定排列与 22 个附加对照，共 258 个进程、1,290 对交错运行。前一对单列，后四对用于热计时。标准 Schur 解在 258 个进程全部与真实参考逐位一致。候选全部完成分解和三组回代，重排和逆映射后的残差在原 Schur 坐标计算。236 个既定排列中包含 165 个发生重排的世代和 71 个原顺序对照。62 个发生重排的模型里只有 11 个的热分解中位数下降，8 个的三路热回代中位数下降。[数值计划](numeric/plan.json.gz) · [数值汇总](numeric/summary.json) · [原生逐次报告](numeric/native-reports.zip)

选定路径回放中最大矩形尺度化残差，标准为 6.17e−10，候选为 1.10e−9。这项尺度化使用 `|C||C|ᵀ|x|+|b|`。全部对照里最大尺度化 Schur 解差达到 1.308。真实方程残差有限仍允许病态方程的解变化，完整 LP 路线须继续执行原五块终验和原模型质量门。初次计时包装器使用了错误的缩放解差字段名，保留原件，以上解差由独立脚本从 258 份原生报告重算。[独立数值核对](post-analysis.json) · [计算程序](../source/post-analysis.py)

## 成本和下一步判据

把每模型实测热分解比率映射到第 196 轮的实际数值窗，再应用到第 210 轮反序的正式墙钟。只计最终所选排序的额外准备工作时，端到端估计快 2.46%。若在每个 AAT 模型上付齐两种排序、重新映射与符号分析成本，估计慢 0.71%。两个估计未包含改变求解轨迹的影响。

在同一矩阵集上，按锁版 CHOLMOD 对称矩阵的二次排序阈值检查 AAT 的实际填充比和每因子项的估算计算量，并限定只试一次 NESDIS。90 个矩阵中有 1 个满足阈值。该例三代热分解的速率中位数为原路径的 49.41%，三组回代的耗时中位数为原路径的 77.67%。计入一次探测的准备费用，跨轮墙钟估计下降 4.19%，仍比同批 HiGHS 慢 9.39%。值得后续接入通用结构门，做完整 LP 公平对照。阈值和估计没有写入正式选路。[计费假设与阈值复算](post-analysis.json) · [CHOLMOD 锁版源码](https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/v7.14.1/CHOLMOD/Cholesky/cholmod_analyze.c#L709-L725)

## 依据与生产状态

CHOLMOD 的 NESDIS 将顶点分隔与受约束最小度排序结合。HiPO 根据结构工作量比较候选排序，Gurobi 和 CPLEX 公开手册也提供 AMD 与嵌套剖分的屏障排序。当前试验独立构建 SuiteSparse 7.14.1 分隔模块及内嵌 METIS；实际数值回放直接链接本库正式 AAT 内核和单线程 OpenBLAS。[CHOLMOD NESDIS](https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/v7.14.1/CHOLMOD/Partition/cholmod_nesdis.c) · [HiPO 实现](https://raw.githubusercontent.com/ERGO-Code/HiGHS/v1.15.1/highs/ipm/hipo/ipm/FactorHiGHSSolver.cpp#L329-L478) · [Gurobi 参数](https://docs.gurobi.com/projects/optimizer/en/current/reference/parameters.html#parameterbarorder) · [CPLEX 排序说明](https://www.ibm.com/docs/en/icos/22.1.1?topic=performance-choosing-ordering-algorithm) · [依赖隔离证明](dependencies/dependency-proof.json)

正式程序仍为第 207 轮，157 份正式来源、构建图及程序身份逐项核对，27 项标准回归通过。最新整题性能对照是第 210 轮反序，正式版比 HiGHS 慢 14.18%。第 211 轮为诊断结项。[正式身份](production-proof.json) · [标准回归](standard-ctest.log)
