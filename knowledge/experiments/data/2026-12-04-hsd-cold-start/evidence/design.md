# 第 240 轮 齐次内点法直接使用已有正锥初值

## 依据

第 239 轮中，符号估算的面板工作量减少 7.26%，实际热分解及回代反而慢 20.23%。本轮直接测少做一次工作能省多少。Tulip 的齐次内点法从简单正初值开始。HiGHS 1.15.1 的 IPX 用对角预条件构造初值并运行前段，随后切换到基预条件。Gondzio 的技术报告用少量非精确 Newton 步替代常用起点构造。本轮先测零步对照，量化当前两次投影的净价值。[第 239 轮](../../../2026-12-04-自主LP迭代记录.md#r239) · [Tulip 初值](https://arxiv.org/html/2006.08814v2#S3.SS3.SSS1) · [HiGHS IPX 源码](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/ipx/lp_solver.cc#L443-L487) · [Gondzio 技术报告](https://www.maths.ed.ac.uk/~gondzio/reports/ipmCrash.pdf)

按第 219 轮 91 题的初始化实测窗，初始化累计 0.1424545 秒，整题累计 8.156843 秒。用逐题比例代入第 230 轮独立反序组，即便整个初始化免费，SGM10 由约 96.418 毫秒降至 95.009 毫秒，约 1.46%。快速收益可能来自后续实际分解一并减少，单省启动费用不足以填平当时差距。这是跨轮成本敏感性，实际成绩以本轮同批为准。[第 219 轮阶段测量](../../2026-12-04-current-release-phase-profile/evidence/profile/summary.json) · [第 230 轮反序报告](../../2026-12-04-bounded-lp-verification/evidence/public-confirmation/report.md)

## 候选和测量

- 在隔离 C++ 源码中，仅在本来启用联立 Newton 的齐次路径上跳过一次 `initialize`。复用求解器已生成的工作坐标初值，其中不等式的松弛和对偶变量为正，齐次标量均为 1。已有起点评估、预算检查、外层 Newton、五块方向精度、原模型终验及交叉路径继续执行。预期省下一次初始分解和两个投影右端，后续分解次数由实际迭代决定。
- 使用第 230 轮正式程序和 HiGHS 1.15.1 作为对照。沿第 238 轮冻结的 91 题、每臂两次、同机单线程、种子、共同质量、5 秒求解、35 秒进程时限和失败罚分。候选有意改变非计时轨迹，差异逐条留存。采用须满足既有构建、数值、统计与独立反序门槛。[原固定计划](../../2026-12-04-hsd-final-step-fraction/evidence/public/plan.json.gz) · [正式构建](../../2026-12-04-bounded-lp-verification/evidence/production-adoption/manifest.json)
- 全集保留失败。成对报告外层迭代、真分解、预算退出、五块误差及整题耗时。无表型或模型名称路由。若真实构建不能复用锁定 PGO，严格构建和可能的对称非 PGO 质量诊断分别记账。
