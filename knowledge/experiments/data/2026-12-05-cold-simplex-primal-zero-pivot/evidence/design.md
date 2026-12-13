# 第 271 轮 冷单纯形的原始零步主元

第 270 轮共用预处理开关两臂各 182 次，大小主元问题集中于原始步而非上一个对偶阶段。76 次 BASICLU 换基更新拒绝中，74 次当前原始步长在归档中显示为零，74 次 FTRAN 主元低于 BASICLU 的绝对阈值，两个条件重合 72 次。旧日志将宽精度步长窄化后写出，本轮在 C++ 内核以未窄化的值判断精确零步。第 269 轮在交叉后的辅助问题上发现，可用已付 FTRAN 在精确零步内改选，但候选增加的后续换基抵消了收益。本轮衡量同一机制应用在独立冷启动真实原目标上的覆盖和成本。[第 270 轮复盘](../../2026-12-05-cold-simplex-shared-presolve/evidence/postmortem.md) · [第 269 轮复盘](../../2026-12-05-warm-phase-one-zero-pivot/evidence/postmortem.md)

Harris 的原始工作把数值稳定性引入离基主元选择。GLOP 和 SoPlex 的原始比值检验使用已算方向，并在比值许可范围内寻找较大的主元。锁版 HiGHS 将选择离基行、翻界和数值主元核对分开。Gurobi 文档也分列数值稳定性选项与原始/对偶验收误差。本轮只在旧比值精确为零的候选间改选，不引入放宽比值带、缩放阈值或求解容差。[Harris 原始论文](https://doi.org/10.1007/BF01580108) · [GLOP 原码](https://github.com/google/or-tools/blob/stable/ortools/glop/revised_simplex.cc#L1794-L1840) · [SoPlex 原码](https://github.com/scipopt/soplex/blob/master/src/soplex/spxharrisrt.hpp#L145-L229) · [HiGHS 1.15.1 原码](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/simplex/HEkkPrimal.cpp#L1211-L1268) · [Gurobi 数值指南](https://docs.gurobi.com/projects/optimizer/en/current/concepts/numericguide/numeric_parameters.html)

## 冻结对照

在既有原始比值扫描中记录精确计算零步里的最大绝对主元。同幅按原变量序。旧离基行的方向低于 BASICLU 自身的绝对主元阈值且备选达到该阈值时，候选才接管，保留入基变量与原计算步长。两臂都支付观测成本；对旧行和备选行的原始带符号松弛量是否为零分别记账。BASICLU 内部仍核对新主元，换基后仍原样重建并按原模型验收。既有入基变量翻界优先条件、非零步、对偶定价、因子预算和报告状态沿用。默认正式代码不接入本实验策略。

固定同一隔离程序和同一硬件，原 91 个公开 LP 两遍，交替四组为预处理开关和观测/改选。四组共 728 次。5 秒求解期限、35 秒进程上限、原难题与精度保持，第 270 轮诊断回放对照现行观测分支的状态、工作量及预算边缘差异。记录实际失败点、有合法替代的失败和改选后达标数，并计入所有失败。第 269 轮正式构建和 HiGHS 固定计分作为历史参照。单一编译单元沿用第 270 轮的无 PGO 构建，运行时模式只用于本轮隔离评测。
