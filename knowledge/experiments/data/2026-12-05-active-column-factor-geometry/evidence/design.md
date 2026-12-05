# 第 246 轮 活跃列与原超节点的实际结构

第 245 轮表明，直接换另一套超节点后端会增加同一正规方程的数值分解及回代费用。上一轮的全局带状预筛在两倍结构预算下只覆盖 5.48% 的原分解时间。本轮从第 211 轮固定的 90 个实际矩形结构提取同一自然顺序下的原 CHOLMOD 超节点与无新增零填充结构。以原 236 份捕获中的每模型首代生成一次，保留全部模型和失败记录。用原符号回执复核超节点数、存储项、更新形状及模型对应关系。[第 245 轮复盘](../../2026-12-05-baspacho-explicit-gram/evidence/postmortem.md) · [原结构](../../2026-12-04-aat-separator-ordering/evidence/symbolic/summary.json)

活跃列技术报告面向固定 tile。其压缩只删除符号证明为空的列，块内仍使用稠密算法。它的公开测试涵盖其他问题和多核条件。以锁版 CHOLMOD 超节点为本地基准：现有后代更新的输出行和列已经按实际后代行表紧凑存放。先在 32、64、128 列结构网格核对完整 tile、活跃列、确切非零与局部对角块带宽。另按实际后代收缩顺序检查内积维中真正为零的列数，分别统计可直接调整指针的两端空列和需要压缩的内部空列。总价按原下三角更新及矩形尾块的实际乘积数加权，报告原工作量和可省上限。对角 POTRF 和 TRSM 的费用另列。[活跃列原论文](https://arxiv.org/html/2609.29765v1) · [CHOLMOD 锁定 worker](https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/v7.14.1/CHOLMOD/Supernodal/t_cholmod_super_numeric_worker.c) · [CHOLMOD 原论文](https://people.clas.ufl.edu/hager/files/cholmod_alg.pdf) · [HiPO 技术报告](https://arxiv.org/html/2508.04370v1)

先建立实际 C++ 符号探针及能独立复算的工作量账本。原模型时间及阶段拆分只用于判断机会大小和设定下一步，沿用上轮的固定公开 LP 口径。若存在有覆盖的直接内核，再记录额外元数据、装配、分解、守卫、三路回代和失败恢复费用，在真实数值快照上按 1e−9 原坐标真残差比较。结构统计和旧阶段时间的投影单独标明范围。候选需通过原数值门与整题协议才能进入正式构建。[既有原位写回实验](../../2026-12-03-cholmod-direct-update/evidence/report.md) · [既有相对映射阶段账本](../../2026-12-04-aat-relative-map-economics/evidence/report.md)
