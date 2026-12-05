# 第 264 轮交叉后的暖基可行化

按第 261 轮的三组公开对照及第 262 轮正反原版阶段账本，对比达标、耗时、算法计数和已付出的分解、回代、验算及交叉费用。模型名只用于解释样本。候选由实际暖基检查结果触发，所有公开模型保留在固定分母中。[第 261 轮固定公开报告](../../2026-12-05-initial-presolve-activities/evidence/public/report.md) · [第 262 轮阶段报告](../../2026-12-05-normal-column-budget/evidence/postmortem.md) · [第 263 轮费用](../../2026-12-05-potrf-front-output-tiles/evidence/postmortem.md)

HiGHS 的 IPX 用内点解的状态给交叉的基做原始和对偶的推送。HiGHS 和 Clp 对原始或对偶可行阶段设有不同处理，说明一个已有基的可行性分配应由当前数值状态决定。本项目已有冷启动零目标可行化。主候选仅接线到本来已显式开启暖基对偶清理的交叉路径，复用同一基、BASICLU、已有可行化、恢复实际目标与两段共用的 64 步上限。原方程和原界不动，最后仍使用原问题的 LP 验算。预算不足、基更新失败、不能透过精度检查或未在步限内完成时，仍交回原外层流程。不会用目标零的中间点申报最优。[IPX 技术报告](https://webhomes.maths.ed.ac.uk/~gondzio/reports/ipmBasis.pdf) · [锁定 IPX 交叉源](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/ipx/crossover.cc) · [锁定 HiGHS 对偶单纯形源](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/simplex/HEkkDual.cpp) · [Clp 技术手册](https://www.coin-or.org/Clp/userguide/clpuserguide.html) · [仓库暖基核心](../../../../../include/solver/detail/warm_cleanup.hpp)

第 208–209 轮试过从迭代点准备和试验基。第 264 轮沿用现有交叉时机，并复用已导出的基。先核对保持原精度验收的可行化组件和默认关断。再在沿用固定 91 题两次重复与原始失败惩罚的独立公开对照中检查轨迹变化、实际代价和整题收益。另一个独立候选只检查私有 IPX 静默交叉仍做的进度文本格式化，保留所有中断检查和数值操作。[第 208–209 轮记录](../../../2026-12-04-自主LP迭代记录.md#r208) · [第 148–150 轮生产接线](../../../2026-11-01-实验改动同步生产.md) · [锁定 IPX 日志控制](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/ipx/control.cc)
