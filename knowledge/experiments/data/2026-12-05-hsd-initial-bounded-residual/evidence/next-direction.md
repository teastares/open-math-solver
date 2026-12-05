# 第 251 轮后续方向

局部验收窗口的收益不足以消除已确认的整题差距。转向计时占比更大的稀疏因子分解与三角回代。第 241 轮阶段剖析按逐模型比例迁移至第 248 轮，数值分解和三角回代合并窗口需要节省约四分之一，才可能填满同批 6.33% 整题差距。这个量级适用于筛方向。[迭代现状](postmortem.md) · [第 248 轮公开对照](../../2026-12-05-cholmod-width-one-trsv/evidence/public/report.md)

保留同一个 CHOLMOD 符号消元图和原对角正则量。比较列主序超节点与可跨分解、后代更新和回代复用的分面板布局。先检查实际核 API 能否在 Windows 与锁定 OpenBLAS 同进程链接且保持错误回退，再按原尺寸、形状和调用频次评估打包写入、缓存复用、更新、分解与回代。不得把仅使用已打包输入的微测当作整个求解器收益。[锁版 CHOLMOD 数值 worker](https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/v7.14.1/CHOLMOD/Supernodal/t_cholmod_super_numeric_worker.c) · [BLASFEO 论文](https://arxiv.org/abs/1704.02457) · [HiGHS 锁版稠密因子核](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/hipo/factorhighs/DenseFactKernel.cpp)
