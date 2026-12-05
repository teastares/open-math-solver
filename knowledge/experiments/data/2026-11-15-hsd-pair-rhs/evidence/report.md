# 第 155 轮 齐次常量与预测的双右端回代

在当前齐次内点法的矩形正规方程后端，把同一次分解的常量右端和预测首次约化右端成批处理。两列共享 C++ 矩阵遍历，调用一次 CHOLMOD。候选墙钟 SGM10 从 0.108942 秒增至 0.109738 秒，数值 SGM10 增加 1.15%。继续使用第 153 轮正式版本。 [汇总](summary.json) · [结项](closeout.json)

## 实现与依据

当前点决定常量右端和 affine 的首次缩减右端。两列共用单例行压缩、Normal 坐标映射与稀疏恢复遍历，分别保留原扩展精度计算和缩放顺序。CHOLMOD 按两列调用，按返回的 leading dimension 读取，并恢复到两份自有输出。完整 affine 方向仍在得到常量解和正能量分母之后恢复，接受原五块数值检查。校正和精化右端依赖先前输出，在原位置生成。数值拒绝时执行原顺序，预算耗尽按原时钟退出。 [IPM](source/src/ipm.cpp) · [Normal](source/src/normal_cholesky.cpp)

Clarabel 和 IPX 的代码显示常量、预测和校正的依赖顺序，HiPO 和 MOSEK 作者材料说明多个右端可复用当代分解。CHOLMOD 双列实数超节点从 DTRSV、DGEMV 切换为 DTRSM、DGEMM。采用共同原模型精度验收，逐个记录数值轨迹差异。此前不同齐次路径的第 80 轮结果保留独立。 [Clarabel](https://github.com/oxfordcontrol/Clarabel.rs/blob/v0.11.1/src/solver/implementations/default/kktsystem.rs#L101-L188) · [HiPO](https://arxiv.org/html/2508.04370v1#S5.SS6) · [IPX](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/ipx/ipm.cc#L332-L420) · [MOSEK](https://docs.mosek.com/slides/ismp2012/dense.pdf#page=5) · [CHOLMOD](https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/v7.14.1/CHOLMOD/Supernodal/t_cholmod_super_solve_worker.c#L63-L215) · [历史双右端](../../../2026-10-12-Halpern与稀疏内点法迭代.md)

## 公开对照

沿用固定的 91 个公开 LP、线程 1、seed 0、5 秒求解、35 秒进程和共同原模型精度。无新增分层计时的三个模式分别执行两遍，三个诊断侧各执行一遍。819 次全部有效且达标。关闭侧 273 份非计时报告与第 153 轮一致，开启侧有 270 份报告的非计时字段与历史不同。pilot87 两次无新增分层计时与一次诊断的目标和历史相差约 6.34×10⁻⁷，原模型质量均达标，候选自身的最优性间隙约 1.97×10⁻⁷。 [冻结计划](plan.json) · [原始记录](runs.jsonl.gz)

| 无新增分层计时 | 原单列 | 双右端 | HiGHS |
| --- | ---: | ---: | ---: |
| 原模型合格 | 182/182 | 182/182 | 182/182 |
| 墙钟 SGM10，秒 | 0.108942 | 0.109738 | 0.091329 |
| 数值 SGM10，秒 | 0.093519 | 0.094592 | 0.075855 |

按模型配对的移位墙钟比为 1.0000787，95% 重采样区间为 [0.9999425, 1.0002687]。诊断侧 1,821 组全部完成并被消费，零次数值回退，成批生成及回代累计 0.649383 秒。CHOLMOD 调用数从 6,390 降至 4,631，其耗时由 0.323741 升至 0.342710 秒。含该子阶段的 Normal 耗时由 1.241034 升至 1.256841 秒。无新增分层计时的第一个重复中，4 个模型改变外层迭代数，总数升至 1,842，基线为 1,839。精化从 727 次增至 780 次。成批工作移出联立方向计时，联立计时下降包含这种作用域变化。 [离线复计](summary-reanalyzed.json)

## 验证与后续

6 组组件和 7 个实际预算中断前缀通过。精确对角例逐位相同，一般矩阵组件观察到 48 个坐标末位变化，完整物理残差仍通过。首次编译时，公共右端提取遗漏原直接分支的两个尺寸变量，补回后完成两个翻译单元构建。在线与离线原件复算完全一致。 [组件日志](basis-normal-pair-test.log) · [首次编译](ipm-compile-initial.log)

下一轮沿正式 HSD 的候选提取与原模型复验收缩重复工作。现有局部验算只读取原始变量和行乘子，可先验证去除松弛向量物化，并考察同一不可变模型的结构验证能否只做一次。原始约束、对偶、间隙仍由正式检查器在实际候选上独立重算。正式六阶段仍为双方各 91/91，墙钟自主 0.109308 秒、HiGHS 0.091691 秒。 [正式成绩](../../2026-11-15-hsd-residual-block-max/evidence/official-closeout.json)
