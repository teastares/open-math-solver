# 第 270 轮 冷启动单纯形的共用预处理诊断

第 269 轮阶段复盘表明，正式内点法在固定单线程公开集仍慢 HiGHS 6.25%。最近的后置暖基修复只触发少数题，节省的内点步被换基费用抵消。固定集合中 HiGHS 在 91 题都实际运行单纯形。自主冷启动此前有 64 步实验的 4/91 结果，尚需分辨现有内核本身和预处理的影响。[阶段复盘](../../2026-12-05-warm-phase-one-zero-pivot/evidence/strategy.md) · [既有冷启动](../../2026-11-15-dual-row-pricing/evidence/report.md)

锁版 HiGHS 的预处理允许把约化 LP 交给独立求解方法，再恢复原模型。其实际 LP 路径还有修正对偶单纯形、稀疏定价、构基与对偶 Phase I。Galabova 的原始研究解释了运用基和对偶信息进行原模型恢复的必要性。Koberstein 区分了初始对偶资格和真实目标上的求解。本诊断沿用已有无基恢复、原模型独立验收和自主内核。[HiGHS 预处理指南](https://ergo-code.github.io/HiGHS/stable/guide/further/#presolvepostsolve) · [锁版单纯形分派](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/lp_data/HighsSolve.cpp) · [预处理与后求解论文](https://era.ed.ac.uk/items/2b1d8a95-e422-44a4-b141-2fae99f87330) · [Koberstein 原论文](https://webdoc.sub.gwdg.de/ebook/dissts/Paderborn/Koberstein2005.pdf#page=59)

Clp 的原生接口区分全松弛基与选入结构列来取得较好初始基的方式。SoPlex 的简化与恢复接口也携带基信息。Huangfu 与 Hall 测试了跨多个换基步骤的并行子优化。本轮先测当前单线程冷内核的覆盖，记录原有定价、重建和步数，再据实际成本选择初始基、迭代效率或每步访存。[Clp 原生接口](https://github.com/coin-or/Clp/blob/master/src/ClpSimplex.hpp) · [SoPlex 简化与恢复记录](https://github.com/scipopt/soplex/blob/master/CHANGELOG) · [修正对偶单纯形并行论文](https://optimization-online.org/wp-content/uploads/2015/03/4836.pdf#page=1)

## 冻结对照

两臂使用同一隔离 C++ 程序。关闭预处理时，对原模型运行现有自主冷单纯形。启用时，保留正式 HSD 的预处理事务、真正原模型分支和约化空模型分支。对非空约化模型用同一自主内核求解，局部通过后才提交原模型恢复与终验。未通过、未解决、超时和局部解保留原状态。

使用第 269 轮同一固定 91 个公开 LP，各重复两次，两臂平衡顺序。同 CPU 单线程，同模型和固定参考目标，同原模型质量门及 5 秒数值、35 秒进程期限。单纯形直接使用原求解起点的绝对截止时间。附加步骤上限为 int64 最大值，使默认 64 步不限制物理时间覆盖；另按实付步数统计已在 64 步内完成的运行。

诊断输出保存真实冷子求解状态、原模型恢复、定价、换基、因子和失败情况。诊断的算法与正式 HSD 不同，保持独立程序身份和评估标记。报告按原质量和失败罚分保留两个完整分母。第 269 轮正式结果继续作为固定分数，根据实际主要失败位置和实付步骤再决定算法改动及是否接入正式组合路径。
