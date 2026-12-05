# 第 264 轮辅助候选 IPX 交叉进度格式化

自主内点法的独立 IPX 交叉入口显式关闭显示、调试、外部日志和文件输出。锁定版 `Control::hIntervalLog` 在 `print_interval < 0` 时既不输出内容也不重置进度计时，但函数入参仍由两处推进循环真实构造，每次带两个整数字段和流对象。隔离候选在这两处读取原控制参数，只在间隔允许输出时构造文本。私有调用明确把间隔设为 −1。每轮推进都读当前的参数字段，因此回调动态恢复进度输出仍有效。活动集、基更新、比值检验、数值状态和预算回调调用位置沿用原实现。[锁定 IPX 推进](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/ipx/crossover.cc) · [日志控制](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/ipx/control.cc) · [交叉终态评估](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/ipx/lp_solver.cc)

原日志中的前后残差评估与最小奇异值估计保持原样。前者执行稀疏点积，后者执行幂迭代及反复 LU 回代；其实现可能触及浮点状态和求解器工作存储。末端 `EvaluateBasicSolution` 的可行性和状态门属于求解流程，任何日志优化均不得改变。[残差函数](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/ipx/model.cc) · [基与奇异值估计](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/ipx/basis.cc)

Ninja 的正式消费边包含 C++ 进度对象和私有头的两个正式依赖者。原版隔离重编三个对象除 COFF 时间戳外逐字节一致，重链的 PE 在既知时间戳之外一致。候选只改变 IPX 交叉对象和实际拥有私有入口的 IPM 对象，单纯形对象重编后在 COFF 时间戳之外仍一致。每个归档的其余成员和顺序逐项一致，原 PGO 参数保留。链接映射证明四个实际 Push 符号由锁定替换对象提供。[原版证明](stock.json) · [候选证明](candidate.json) · [最终 C++ 改动](../../source/ipx/crossover.cc.patch) · [私有入口](../../source/ipx/ipx_crossover.hpp.patch)

直接夹具 11 对、22 次进程全部一致。逐字核对原始及对偶坐标的浮点字、基状态、异常和进度输出；每臂实际执行 265 次原始推进、73 次对偶推进、133 次原始换基及 342 次中断回调。覆盖禁用进度、启用进度、进度两种模式下的原回调中断、一个无效起点以及运行中由回调重启日志。原冻结的 20 个独立合成 LP 上，两臂每题均返回最优，20 对完整非计时公私账本一致；每臂有 20 次交叉完成、16 次被采用、136 次原中断回调。[直接验证](direct.json) · [合成 LP 验证](synthetic.json)

从第 261 轮固定正式组原件查得每 91 题平均纯 native crossover 窗累计约 187.890 毫秒，118/182 次尝试。即使将该窗口费用降为零，折算端到端 SGM10 也仅从 98.310 降至 96.344 毫秒。将准备、native、回取和验算在内的交叉全部窗口费用降为零，折算为 95.676 毫秒。这些是历史原件逐题扣除的费用边界。当前辅助候选完成构建及资格，仍缺实际性能结果。[固定单线程原件](../../../2026-12-05-initial-presolve-activities/evidence/public/runs.jsonl.gz)

