# 第 252 轮候选范围与冻结费用

正式 C++ 与 HiGHS 的第 248 轮端到端 SGM10 分别为 96.060 和 90.342 毫秒。投影逐题核对两个固定公开重复、文件指纹、正式程序和第 241 轮闭合工作量，按当批数值时间分配独占阶段，再使用冻结 SGM10 口径汇总。以下是零额外成本和固定轨迹下的反事实结果。[复算源码](projection.py) · [逐模型与散列](projection.json)

| 可省范围 | 全省后的 SGM10 毫秒 | 追平需要节省 |
| --- | ---: | ---: |
| 数值分解 | 76.539 | 29.82% |
| 数值分解及整个三角回代 | 73.406 | 25.80% |
| R187 的四种密集算术调用 | 81.999 | 41.20% |
| 四种密集算术调用及整个三角回代 | 78.896 | 33.90% |
| 宽结构适用题的全部密集算术调用及整个三角回代 | 80.626 | 37.73% |
| 第 138 轮真实宽度 1–128 的 POTRF 子窗 | 95.590 | 无法追平 |
| 第 138 轮真实宽度 ≥129 的 POTRF 子窗 | 88.257 | 73.65% |

第 138 轮共有 208,003 次 POTRF，宽度 ≥129 的 491 次占 POTRF 用时约 95%。第 187 轮四种稠密核的总时间约占观测数值分解窗口 72.76%。第 187 轮的最大维度桶保存调用次数，据此无法确定各尺寸内的计时。脚本分别用两轮的真计时做交叉阶段投影。[第 138 轮宽度计时](../../../2026-11-15-supernode-relax/evidence/report.md) · [第 187 轮数值分解账本](../../../2026-11-20-normal-factor-observation/evidence/analysis.md)

## 作用边界

保持同一自然消元图与每个面板的贡献次序。宽度 ≥129 的 17 个原超节点分布在 16 个冻结模型里，占第 246 轮因子矩形槽 60.62% 和实际回代次数加权面板槽约 73.44%。以它们作为更新目标可覆盖数值调用加权的 96.83% SYRK 内积项及 1.40% GEMM 内积项。仅常驻这 17 个宽因子作为更新源，SYRK 内积项覆盖为 0.193%，需纳入对宽目标作更新的来源面板。该闭包 pack4 几何代理峰值为 2,531,360 个 double 槽，库的实际列步长、逆对角、对齐与临时区另计。[逐模型作用域](projection.json) · [锁版 CHOLMOD 数值 worker](https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/v7.14.1/CHOLMOD/Supernodal/t_cholmod_super_numeric_worker.c) · [BLASFEO 实际空间接口](https://github.com/giaf/blasfeo/blob/master/auxiliary/d_aux_lib4.c#L1466)

宽目标的 2,067 个后代更新含 1,561 个不满足四行对齐的源头。宽目标且对齐只覆盖全部 SYRK 内积项的 11.64%。BLASFEO 的指定分支会复制未对齐输入。若自行构造对齐来源后缀，实际几何给出各模型合计 897,939 个逻辑源槽，单模型峰值 359,162 个。追平判断需要计入活跃面板生成、错位复制、回代布局和工作区。[BLASFEO 对齐分支](https://github.com/giaf/blasfeo/blob/master/blasfeo_hp_pm/d_blas3_lib4.c#L5137)

## 首个原生否决检查

1. 从已存 R211 数值代取原矩形、同布局和三个右端。宽度 ≥129 是可复用的结构条件，按 129–512 和 ≥513 分别留数。用独立厚矩形面板夹具比较 OpenBLAS 分离 POTRF/TRSM 与原生 BLASFEO 单次打包后的 dpotrf_l_mn。检查后者合法行起点、实际逆对角和正有限主元，失败后重新用原未污染的输入。用真实接口统计内存。
2. 在预定宽目标及真实前驱闭包上执行驻留准备与后代 SYRK。计时记录驻留准备、未对齐复制、分解、原散加和三次回代。首版本留用现有 GEMM。若需兼容既有 CHOLMOD 回读，单列双布局的打包和拷回费用。
3. 通过原非正定样例恢复、真实矩形及三个右端后再计时。保留 HSD 原五块真验和公开共同质量。在完整公开批前，用原生费用及逐题工作量判断这一改变能否触及上表所需费用。

HiGHS 1.15.1 的 FactorHiGHS 在超级节点内部采用块 Bunch–Kaufman 与正则化，回代分前代、对角与后代。HPIPM 真代码用 BLASFEO 的矩形 POTRF、融合 SYRK/POTRF 和逆对角奇异检查，在专有布局中保存稠密块。第 233 轮试过标准 ABI 整库替换，第 231 轮换单段 POTRF，第 245 轮在显式 Gram 上换分解器，第 246 轮改变因子结构。本候选在原结构中复用驻留表示。[HiGHS 锁版稠密核](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/hipo/factorhighs/DenseFactKernel.cpp) · [HiGHS 锁版回代](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/hipo/factorhighs/Numeric.cpp) · [HPIPM KKT 实现](https://github.com/giaf/hpipm/blob/master/ocp_qp/x_ocp_qp_kkt.c#L1216) · [BLASFEO 矩形分解](https://github.com/giaf/blasfeo/blob/master/blasfeo_hp_pm/d_lapack_lib4.c#L1080) · [BLASFEO 原始论文](https://doi.org/10.1145/3378671)
