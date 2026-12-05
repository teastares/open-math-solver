# 第 261 轮初始活动界整批复用

第 260 轮观察到 91 道公开 LP 各题首次删除前的加项数恰为其原矩阵非零数的两倍，合计 226.3 万次，占全部加项的 83.01%。上一候选逐次检查相同非零贡献，命中 8.29% 的调用，原生阶段在正反两批慢 5.33% 和 4.90%。本轮验证能否根据新建 LP 预求解器的初始状态只构造一遍活动界，并在首次载入完成时复制整份补偿和及无穷计数。[第 260 轮复盘](../../2026-12-05-presolve-activity-products/evidence/postmortem.md) · [初始前缀复算](../../2026-12-05-presolve-activity-products/evidence/scope/initial-prefix.json)

锁定版 HiGHS 在 `okSetInput` 初始化原始界、隐含界及来源，然后按 CSC 或 CSR 接入矩阵。两套累加器从相同的零开始。只有当每个有效界保持原始界的位表示时，两套独立更新才会得到相同的两个补偿字和计数。保留同一非零顺序、动态修改、已使用对象及缩表重建语义。对 NaN、非默认浮点环境及无法证明的状态保留原入口。预期省去整个载入过程中重复的算术、无穷增量和隐含界读取，成本是一轮活动和向量复制，以及确立初态的检查。[HiGHS 载入源码](https://raw.githubusercontent.com/ERGO-Code/HiGHS/v1.15.1/highs/presolve/HPresolve.cpp) · [HiGHS 活动界更新](https://raw.githubusercontent.com/ERGO-Code/HiGHS/v1.15.1/highs/util/HighsLinearSumBounds.cpp)

PaPILO 独立构造初始行活动量，并在 TBB 路径按行并行处理。其状态表示不同，适合用来划分初始阶段与在线维护的边界。SCIP 的线性约束实现保留活动量有效性和无穷状态。PSLP 的公开评估将预求解纳入求解全程预算。本轮用这些思路划定观察点与通过条件，继续使用当前 C++ 后端和固定单线程公开协议。[PaPILO 实现](https://raw.githubusercontent.com/scipopt/papilo/main/src/papilo/core/Problem.hpp#L611-L635) · [PaPILO 论文](https://arxiv.org/abs/2206.10709) · [SCIP 线性约束实现](https://raw.githubusercontent.com/scipopt/scip/master/src/scip/cons_linear.c) · [PSLP 技术报告](https://web.stanford.edu/~boyd/papers/pdf/pslp.pdf)

分别验证 C++ 组件、真实载入后的状态指纹和无观察的原生预求解阶段。依赖头文件如有改动，按正式 Ninja 依赖闭包重编。固定公开集保留所有输入与失败，使用同一硬件、线程、质量门、时间预算。确认相同非计时结果并有阶段收益后，再走完整公开计分和发布资格。
