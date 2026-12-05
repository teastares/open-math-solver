# 第 143 轮 同点矩阵无关 Jacobi-PCG

在生产第 137 轮的实际矩形 CHOLMOD 轨迹上，重放同一双精度正规方程和实际 Schur 右端。32 步 Jacobi-PCG 的全部费用为 1.36682 秒，成功世代可替代的分解和回代只有 0.02560 秒。当前候选未达到扩展到完整 HSD 事务的预设成本门槛，正式发行继续使用第 137 轮。 [第 142 轮取舍](../../2026-11-15-hsd-centrality-structure/evidence/report.md) · [正式成绩](../../2026-11-15-aat-panel/evidence/production/final-closeout.json)

## 试验设计

Gondzio 的矩阵无关内点法对正则正规方程使用 PCG，并以部分 Cholesky 改善谱。锁定 HiGHS 的 IPX 初始阶段对动态正规方程使用对角预条件和共轭残差，随后可切换到基预条件。本文试验的低开销对照是 Jacobi-PCG。它使用同次已形成的矩形 C64 及 SPD 算子 Sx = C(Cᵀx)，不构造候选稠密 Gram 或候选 Cholesky 因子。 [矩阵无关内点法原论文](https://webhomes.maths.ed.ac.uk/~gondzio/REF/gondzioMatrixFree.pdf) · [IPX 对角路径](https://raw.githubusercontent.com/ERGO-Code/HiGHS/v1.15.1/highs/ipm/ipx/kkt_solver_diag.cc) · [IPX 共轭残差](https://raw.githubusercontent.com/ERGO-Code/HiGHS/v1.15.1/highs/ipm/ipx/conjugate_residuals.cc)

候选按实际 AMD 坐标借用当前矩形 CSC，保留值转换、既有正则、排序和现行数值因子。每个成功分解世代建一次 Jacobi 对角，按全部实际 Schur 求解顺序重放，拒绝第一次出现后停止该世代剩余候选。每条右端从零开始，最多 32 次 PCG 更新，递推使用 double，点积关键累加和二次独立真验使用 long double。残差验收直接重新作用到将被交付的 double 解上，沿用此前同点 Schur 试验的门槛 1e-12 + 1e-10 × ||b||∞。真实 LP 只由生产 FP64 结果推进。 [候选内核](source/schur_pcg.hpp) · [费用与世代](source/schur_shadow.hpp) · [生产接点副本](source/normal_cholesky.cpp) · [第 131 轮原口径](../../2026-11-15-fp32-shadow/evidence/report.md)

固定使用第 137 轮最终阶段的 91 个模型，单线程、seed 0、数值限时 5 秒、进程上限 35 秒。影子和基线共用自主进程的原期限。HiGHS 沿用原冻结参数及验证程序。记录实际基线分解和三角回代、候选准备、释放、PCG 和真验费用。比较只允许扣除全部观测 Schur 右端均通过的成功世代中实测的基线费用。矩形装配、符号分析、完整 KKT 反映射及上层方向成本均不计为节省。 [冻结计划](plan.json) · [验证与统计](observe.py)

## 公开输入结果

182 次进程全部有效，双侧 91/91 达标。自主侧 91 个非计时结果与第 137 轮一致，90 个模型进入矩形 AAT 布局，一个沿既有结构回退。共观察到 1,950 次矩形分解，其中 42 次基线未成功，当时不开始候选。1,908 个成功世代中，111 个候选通过全部观测右端，1,797 个拒绝，覆盖 **5.82%**。其中 22 个模型至少有一个成功世代，6 个模型的全部成功世代通过。 [公开结果](summary.json) · [原始记录](runs.jsonl.gz)

| 计量 | 实测结果 |
| --- | ---: |
| 原始 Schur 回代 | 6,390 次 |
| 候选共计重放 | 2,126 条右端 |
| 通过 / 拒绝 | 329 / 1,797 |
| 拒绝中用尽 32 次更新的 | 1,797 |
| PCG 更新 / 矩阵乘积 | 64,701 / 66,827 |
| 基线分解及回代累计 | 2.46374 秒 |
| 候选准备、回代、真验和释放 | 1.36682 秒 |
| 可扣除的基线分解与回代 | 0.02560 秒 |
| 估计净增加 | 1.34122 秒 |

原矩形分解开销最大的两个模型没有通过任何完整世代。样本中只有 1 个模型的影子费用点值略低于可扣除原费用，差为 10 微秒，未做独立复测。组合影子进程墙钟 SGM10 为 0.12697 秒，同场 HiGHS 为 0.09150 秒。组合时间同时包含 FP64 和影子执行，正式成绩仍以既定六阶段协议为准。

## 验证范围和后续方向

8 组独立 C++ 测试覆盖对角例、LD 稠密参考、零右端、秩亏与不可用对角、32 步拒绝、非法输入以及实际预算回调前缀。普通 Normal Cholesky 组件在关闭和启用观察两种配置下均通过。公开评估前已冻结候选 C++ 和程序散列，单独的组件源码在公开评估启动后完成并以同一冻结内核编译。 [独立测试](test_schur_pcg.log) · [原组件关闭](test_normal_cholesky-off.log) · [原组件旁路](test_normal_cholesky-shadow.log)

本轮重放的是基线实际提出的 Schur 右端，未用候选的预测去生成新校正右端。因此 111 个成功世代只通过 Schur 这一层，仍未证明可交付常量、预测和校正的完整物理向量，也没有估算真实替代后的轨迹。42 次基线失败没有尝试候选，这些也未计入可扣除金额。

下一轮优先考察固定预算的主元部分 Cholesky，从当前剩余对角选取少量列，先看能否在相同右端和真验上提高成功覆盖并抵消构建费用。矩阵乘积和有界预条件也适合后续 GPU 对照。本轮未测 GPU。 [部分 Cholesky 预条件研究](https://epubs.siam.org/doi/abs/10.1137/110840819) · [作者的 GPU 实验](https://www.pure.ed.ac.uk/ws/portalfiles/portal/10694616/GPU_acceleration_of_the_matrix_free_interior_point_method.pdf)
