# 第 203 轮 齐次内点法初始居中步幅

## 依据与实现

第 202 轮使用固定宽度的正锥平移，固定公开对照的 182 次候选求解均未接受。本轮沿相同方向寻找从零连续可用的步幅。初始标量对与锥内坐标共同沿固定方向移动，残差分量是步幅的仿射函数，互补总量是二次函数，各符号的残差守卫成为二次不等式。
先用已有 Ax、间隙和转置乘积裁剪，再在仍可前进时扫描 CSC 计算对偶方向。凹二次项也检查内部极大值。找到的端点属于宽精度仿射模型，内部端点沿用 0.995 内缩。只构造一个实际 double 点，仍检查完整归一化残差、真实中心性与可表示性。接受时复用转置乘积，拒绝时保留原点。该步骤不为 LP 额外构建因子。
[第 202 轮归档](../../2026-12-03-hsd-centered-initialization/evidence/analysis.md) · [HiPO 参考实现](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/hipo/ipm/Solver.cpp#L719-L746) · [Gondzio 和 Grothey 的步骤分析](https://www.maths.ed.ac.uk/~gondzio/reports/crash.pdf) · [Clarabel 稳定求根实现](https://github.com/oxfordcontrol/Clarabel.rs/blob/v0.11.1/src/solver/core/cones/socone.rs#L391-L461) · [测前设计](design.json) · [C++ 内核](source/include/solver/detail/hsd_start_interval.hpp) · [求解接线](source/src/ipm.cpp)

真实 CSC 组件覆盖整步被拒后截到内部、无需截步、从零无法前进、锥和等式坐标、中心性和残差复算、已付转置乘积、数值表示边界及全部预算前缀。独立有理数检查发现首版在非二进制切点和极端尺度上有误判。最终候选改用二次幂归一化及补偿判别式并重新通过原生组件，候选 CTest 27/27。
[测试源码](source/tests/test_hsd_start_interval.cpp) · [数值证明](numerical-proof.json) · [构建证据](build-proof.json) · [独立对照](independent/after-result.json)

## 固定公开对照

在同一台 CPU 单线程、种子 0，对 91 个固定公开 LP 每组各运行两次。保留 5 秒求解预算、35 秒进程预算、共同质量以及失败罚分。标准的 182 条非计时轨迹分别同 18 批历史一致。
[冻结计划](plan.json.gz) · [首批报告](public/report.md) · [首批原始结果](public/runs.jsonl.gz)

|路径|质量达标|端到端 SGM10 秒|数值 SGM10 秒|外层迭代|分解|
|---|---:|---:|---:|---:|---:|
|标准|182/182|0.107384836|0.089140918|3678|3944|
|候选|182/182|0.108931797|0.090299257|3678|3944|
|HiGHS 1.15.1|182/182|0.094349105|0.076703843|—|—|

候选相对本批标准，端到端和数值 SGM10 分别变化 +1.4406% 和 +1.2994%。标准端到端较 HiGHS 相差 +13.8165%，候选相差 +15.4561%。候选配对移位墙钟比 95% 区间为 [1.000079367706, 1.000259234089]。182/182 对公共和已冻结私有非计时轨迹与标准完全一致。

实际接受新起点 0/182 次，覆盖 0/91 个模型。完整分类为 {'no_gap_prefix': 168, 'no_dual_prefix': 4, 'no_primal_prefix': 10}。拒绝分类按实现的检查顺序记录，不代表每道约束的单独通过率。区间只含从零连续可行的段，对其外的断开区间不作结论。
[步幅、失败与工作量](centered-runs.json)

首批未通过采用门，未启动反序或六阶段发布验证。

归档前的恢复进程中断。用预冻结副本恢复两份受影响的源码后，重新生成同一正式构建图，完成 562 个构建步骤。取舍继续依据已经完成的 546 次固定原始记录。正式源码、标准程序及整个构建图均恢复为批前身份。正式 CTest 26/26。
[中断记录](interruption-recovery.json)
[恢复证明](rollback-proof.json) · [归档清单](../manifest.json)
