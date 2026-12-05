# 第 262 轮矩形正规方程按列扣减既有预算

第 261 轮预求解初始载入局部效果明确，无观察整段预求解快 2.06% 和 2.02%。同批整题点估计快 0.24%，配对区间跨持平。历史阶段账本把因子外正规方程回代列为仅次于 CHOLMOD 数值分解的独占窗口，占记录时间 9.88%。第 256 轮移除行逆排列寻址后，两批方向相反。第 200 轮连续列的实际回代快 13.19%，整题区间跨持平。第 183 轮临时构造与释放只占测量数值时间约 0.12%。本轮从现行回代循环自己的控制开销着手。[第 261 轮复盘](../../2026-12-05-initial-presolve-activities/evidence/postmortem.md) · [第 219 轮独占账本](../../2026-12-04-current-release-phase-profile/evidence/report.md) · [第 256 轮实测](../../2026-12-05-normal-physical-schur-rows/evidence/postmortem.md) · [第 200 轮实测](../../2026-12-03-normal-packed-recovery/evidence/analysis.md)

矩形正规方程目前按每 256 个列或列内条目回调预算，回代前后另有固定预算检查。已排序列的长度和距下一次回调的剩余事件数均已知。当整列条目数严格小于剩余事件数时，保持原浮点运算顺序，让列外一次扣减替代列内逐项递减。遇到边界的列沿用逐项处理，新回调仍在与原来相同的条目前发生。未启用批预算的入口和扩展精度路线继续按原预算合同。既有回代的矩阵、系数、排列、窄化和恢复都沿用原顺序。需要在真实 C++ 入口核对普通和映射回代、恰好到达或跨过 256 事件、空列、异常退出后的输出前缀及后续重试。对在预算回调中改变舍入或状态的夹具也须重现原结果。[现行回代源码](../../../../../src/normal_cholesky.cpp) · [上一轮回代资格](../../2026-12-05-normal-physical-schur-rows/evidence/qualification/contract.json)

对照 HiGHS 的 IPX 中断逻辑和 CHOLMOD 的回代源码可区分预算控制与实际三角回代。Davis 和 Hager 的报告区分超节点求解中的稠密算术及稀疏访存。本候选只改变调用 CHOLMOD 前后的列循环控制，保持量化精度和中断位置。另从现有消元树与超节点结构离线估算保持贡献加和顺序时的多核机会，作为资源扩展路线证据，单线程结果仍按相同固定协议计分。[HiGHS IPX 中断实现](https://raw.githubusercontent.com/ERGO-Code/HiGHS/v1.15.1/highs/ipm/ipx/control.cc) · [CHOLMOD 回代源码](https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/v7.14.1/CHOLMOD/Cholesky/cholmod_solve.c) · [CHOLMOD 技术论文](https://people.clas.ufl.edu/hager/files/cholmod.pdf) · [HiPO 消元树设计](https://arxiv.org/html/2508.04370v1#S4.SS3)

原版和候选只替换正式静态链接图同一个 C++ 对象。控制流变化若需刷新 PGO，两臂使用同一套固定 20 个独立合成模型，公开输入不进入训练。先以既有计时模式对固定 91 题测因子外 Normal 回代，逐题核对完整非计时报告，并执行逆序复验。精度门与单线程、5 秒求解及 35 秒进程预算保持一致。阶段可信提速且证据范围够广时才启动三方公开计分。
