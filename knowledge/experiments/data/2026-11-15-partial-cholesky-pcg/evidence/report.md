# 第 144 轮 固定秩部分 Cholesky 的同点 Schur 对照

在固定公开 LP 的 1,908 个生产成功分解世代中，秩上限 16 的部分 Cholesky 将全部实测右端通过原 Schur 残差门槛的世代从 111 个增至 254 个。候选实付 3.19817 秒，仅可替代 0.04064 秒的生产分解及回代工作。候选成本门未通过，发布版继续使用第 137 轮。[汇总](summary.json) · [结项](closeout.json)

## 方法与边界

沿用第 143 轮已经舍入成 FP64 的矩形 \(C\)，目标算子为 \(S=CC^\mathsf{T}\)。固定最多 16 列。每步从当前 Schur 补选取最大剩余对角，遇并列取最小原行索引。按原 CSC 列顺序收集与该主元行相交的列，形成所需的一个 \(Se_j\)，更新未消去部分的对角。以已计算的 Cholesky 列和未消去部分的对角构成预条件器。构造检查主元与尾部对角严格正且有限。每次应用使用两次按列三角更新和尾部对角除法。存储为 \(O(km)\)，列投影为 \(O(k^2m)\)，外加原 CSC 扫描与参与列遍历，三角应用为 \(O(km)\)。构造的列应用与每次求解的矩阵乘积独立计数。秩零沿用原 Jacobi 实现。

Gondzio 的方案按更新后对角选取固定数量的主元并保留尾部对角。Bellavia 等的静态版本按原对角预排，并另行研究小特征值向量消去，两者的枢轴策略和谱信息有区别。Smith 等的 GPU 报告使用可并行的矩阵向量乘及预条件迭代，采用其问题集和精度设置。锁定 HiGHS 1.15.1 的 IPX 对角阶段以当前 KKT 权重建立预条件，并通过共轭残差迭代。本轮使用既有 \(C\) 与真实右端，构造及全部乘积均进入成本。 [Gondzio](https://webhomes.maths.ed.ac.uk/~gondzio/REF/gondzioMatrixFree.pdf) · [Bellavia、Gondzio 与 Morini](https://webhomes.maths.ed.ac.uk/~gondzio/reports/bgmMtxFreeLS.pdf) · [Smith、Gondzio 与 Hall](https://www.pure.ed.ac.uk/ws/portalfiles/portal/10694616/GPU_acceleration_of_the_matrix_free_interior_point_method.pdf) · [HiGHS IPX](https://raw.githubusercontent.com/ERGO-Code/HiGHS/v1.15.1/highs/ipm/ipx/kkt_solver_diag.cc)

每个实际 RHS 从零开始最多更新 32 步。候选必须对待返回的 FP64 向量，以扩展精度独立重算并通过 \(\|b-C(C^\mathsf{T}x)\|_\infty \leq 10^{-12}+10^{-10}\|b\|_\infty\)。任一右端拒绝即停止该世代的候选后续求解，真实 LP 全程由生产 FP64 CHOLMOD 解推动。两旁路都共用当前 LP 的实际预算。费用包含初始化、构造、所有候选回代与残差验算、销毁。只有同一世代的所有实际右端都通过时，原生产分解和对应回代才列为理论可替代成本。未通过或未完整到达质量验收的工作均无收益抵扣。[C++ 数值实现](source/src/schur_pcg.hpp) · [C++ 账本](source/src/schur_shadow.hpp) · [冻结计划](plan.json)

## 公开对照

沿第 137 轮最终固定集合，一模型三组、每组各一次，组序按模型索引循环移位。保留单线程、种子 0、每次求解 5 秒预算和 35 秒进程超时。273 次全部有效，三组各 91/91 达标，两个旁路各 91/91 的生产非计时报告与数值轨迹一致。Jacobi 对第 143 轮的非计时旁路计数和残差摘要亦逐模型 91/91 一致。90 个模型实际进入 AAT 旁路，另外一个模型未走该分解分支。

| 同点观测 | Jacobi | 部分 Cholesky，秩上限 16 |
| --- | ---: | ---: |
| 生产分解成功世代 | 1,908 | 1,908 |
| 全部真实右端通过的世代 | 111（5.82%） | 254（13.31%） |
| 候选 RHS 通过 / 尝试 | 329 / 2,126 | 736 / 2,389 |
| PCG 更新 / RHS 阶段算子乘积 | 64,701 / 66,827 | 62,904 / 65,293 |
| 构造阶段列应用 | 0 | 30,300 |
| 构造加释放，秒 | 0.09679 | 0.80692 |
| 候选回代加验收，秒 | 1.26147 | 2.39125 |
| 原成本可替代，秒 | 0.02590 | 0.04064 |
| 可替代成本扣除旁路实付，秒 | −1.33237 | −3.15753 |

部分分解出现 1 次构造拒绝，其余 1,907 次完成构造。候选回代阶段有 1,653 次拒绝，其中 1,651 次达到 32 步上限。28 个模型的可替代世代数增加，无模型减少。原分解与回代成本最高的两个模型在两种旁路下均为零通过世代。把新预条件器构造和释放都视作零成本，实付的候选回代仍比可替代工作多 2.35061 秒。把候选全部工作都视作零成本，从冻结生产墙钟逐模型扣除这些可替代工作，得到乐观 SGM10 约 0.110419 秒，仍高于原正式 HiGHS 的 0.090968 秒。这个估计只衡量本轮观察到的覆盖能替代多少既有工作。

同批旁路的墙钟 SGM10 为 Jacobi 0.127175 秒、部分 Cholesky 0.145741 秒，HiGHS 为 0.091546 秒。旁路墙钟含真实生产分解及旁路开销。正式生产对 HiGHS 的固定六阶段结果见[第 137 轮生产结项](../../2026-11-15-aat-panel/evidence/production/final-closeout.json)。[逐模型及实际费用](summary.json) · [273 条完整记录](runs.jsonl.gz)

## 校验与后续方向

独立 C++ 部分 Cholesky 7 组和原 Jacobi-PCG 8 组全通过，覆盖解析矩阵、秩零、完整秩、有限精度拒绝及真实预算中断前缀。原 Normal 组件的关闭、Jacobi 和部分 Cholesky 三种模式均通过。候选编译使用正常发布构建的原链接图，以隔离适配器替换一个生产对象，发布源码与程序散列均复核。 [部分 Cholesky 组件](basis-partial-test.log) · [Jacobi 组件](basis-r143-test.log) · [Normal 组件](test_normal_cholesky-partial16.log)

优先回到已经实测占主导的生产宽超节点分解。先用同一面板实测紧凑存储和原步长布局的 POTRF，包含搬运及失败返回。既有宽度剖析显示窗口集中，理想消除全部 POTRF 的估计仍未达到 HiGHS，因此还需分解表示或外层算法改进。对初始 MPS 的结构检查未显示原计算成本最高的两个模型由极少数长列支配。若后续发现预处理后长列对局部填充有实质影响，长列分离须完整计入分解、低秩修正和实际回代，并检验数值抵消。 [MOSEK 技术报告](https://docs.mosek.com/slides/ismp2012/dense.pdf) · [Goldfarb 与 Scheinberg](https://research.ibm.com/publications/a-product-form-cholesky-factorization-method-for-handling-dense-columns-in-interior-point-methods-for-linear-programming) · [锁定 CHOLMOD 实现](https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/v7.14.1/CHOLMOD/Supernodal/t_cholmod_super_numeric_worker.c)
