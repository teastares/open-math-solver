# 第 212 轮 高填充时一次 NESDIS 探测

## 正式代码与候选构建

第 211 轮的真实数值回放显示，两种额外排序全量尝试会吞掉收益。这轮在实际求解路径中复用原 AMD 排列的 NATURAL 符号分析。只有分解估算工作不小于因子非零数的 500 倍，且当前因子填充至少是 Gram 下三角结构上界的 5 倍，才调用一次锁版 NESDIS。CHOLMOD 对无对称标记的 NATURAL AAT 不提供 anz，所用的上界为行数加上各列行对数量之和。该上界能严格认证现有的 5 倍条件，同一支持的重复边不会降低触发标准。生产选路只读取当前矩阵的结构统计。[锁版 CHOLMOD 默认门](https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/v7.14.1/CHOLMOD/Cholesky/cholmod_analyze.c#L709-L725) · [CHOLMOD 原生分隔实现](https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/v7.14.1/CHOLMOD/Partition/cholmod_nesdis.c)

只有超节点因子工作代理严格降低、活动下三角槽数不增长并满足现有存储预算时采用探索得到的排列。矩形 CSC、数值系数和每个回代右端同步映射，解恢复到原坐标后接受原五块残差验收。选中后若数值分解失败，在同预算内用保留的原标准结构重试。该选择条件不读取模型名、历史成绩或最优值。[上一轮实际回放](../../2026-12-04-aat-separator-ordering/evidence/report.md) · [HiPO 的符号选择](https://raw.githubusercontent.com/ERGO-Code/HiGHS/v1.15.1/highs/ipm/hipo/ipm/FactorHiGHSSolver.cpp#L329-L478)

候选使用自己的构建目录和锁版 SuiteSparse Partition。标准可执行程序、构建图和依赖树不用于候选编译。候选按原 91 个公开 LP 的固定三边 546 次协议运行。所有路径使用原线程、期限、精度和罚分。确实进入新因子的进程允许正常浮点轨迹差异，仍要求原模型验收。未进入新因子的完整非计时轨迹与标准逐项核对。达到首批采用条件后按相反顺序独立复验。
