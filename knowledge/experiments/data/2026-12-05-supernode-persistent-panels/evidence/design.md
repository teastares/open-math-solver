# 第 252 轮同图稀疏超节点的持久分面板布局

第 251 轮的保守验收区间覆盖了全部观测方向，最有利整题投影仅省约 0.38%。本轮关注 CHOLMOD 同一消元图内的数值分解和回代。将第 241 轮闭合阶段剖析按同一程序与同一输入迁移至第 248 轮双重复。单从数值分解窗口节省需约 30%，与三角回代合并需约 26%。若只触及 POTRF、SYRK、TRSM、GEMM 和三角回代，按历史核费用比例移植，追平需要联合节省约 34%。这些是过去计时的费用情景，候选收益须再以真实调用形状测量。[上一轮复盘](../../2026-12-05-hsd-initial-bounded-residual/evidence/postmortem.md) · [固定对照](../../2026-12-05-cholmod-width-one-trsv/evidence/public/report.md)

研究依据包括锁版 CHOLMOD 的数值 worker、HiGHS 的 HiPO 稠密分解源码和 BLASFEO 的 panel-major API。HPIPM 的 KKT 实现使用持久分面板格式，给出复用跨算子布局的工程实例。Intel PARDISO 文档也保留超节点与 BLAS-3 更新，其计算资源和数字口径不同。对照的稀疏消元树、后代顺序、正规方程、输入矩形、正则量和预算均保持。候选先在独立 C++ 组件中通过布局、内核和双库 ABI 核验，再在相同真实矩形中完整计量分解、布局转换、后代更新、三路回代和异常恢复。[CHOLMOD 数值 worker](https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/v7.14.1/CHOLMOD/Supernodal/t_cholmod_super_numeric_worker.c) · [HiGHS 稠密分解核](https://raw.githubusercontent.com/ERGO-Code/HiGHS/v1.15.1/highs/ipm/hipo/factorhighs/DenseFactKernel.cpp) · [BLASFEO 论文](https://arxiv.org/abs/1704.02457) · [BLASFEO 原生 API](https://blasfeo.syscop.de/docs/api/blasfeoapi/) · [HPIPM KKT 源码](https://raw.githubusercontent.com/giaf/hpipm/master/ocp_qp/x_ocp_qp_kkt.c) · [Intel PARDISO 技术文档](https://www.intel.com/content/www/us/en/docs/onemkl/developer-reference-c/2026-2/onemkl-pardiso-parallel-direct-sparse-solver-iface.html)

锁定 BLASFEO 0.1.4.3 的提交 5cb0a065895479e7dc54c1771fec48548aec0746，测试 X64_INTEL_HASWELL、HIGH_PERFORMANCE、PANELMAJ 原生接口。禁用通用 BLAS 与 Fortran 符号，避免替换现有 OpenBLAS。真实试验保留两种来源的计时对象。来源相同的面板跨多次使用只打包一次才形成候选机会。拆分、补零、余数、对齐和额外写入均计入。非正主元、不可表示和预算失败用原路径恢复，继续核对原残差与状态。[固定 CMake 源码](https://raw.githubusercontent.com/giaf/blasfeo/5cb0a065895479e7dc54c1771fec48548aec0746/CMakeLists.txt) · [已有超节点结构预筛](../../2026-12-05-active-column-factor-geometry/evidence/design.md)

同形状微测通过后在真实矩形上核对原坐标 1e−9 真残差、故障恢复和预算，再决定是否进入相同单线程公开 LP 对照。未完成的阶段在当轮日期页报告。

已绑定原 236 份真实数值输入和 13 个故障恢复样例。所有输入的 SHA-256 一致，46 份真实数值输入和 3 个故障样例的最大超节点宽度至少为 129。原完整样本保留为比较分母。[原生回放固定输入](native-replay-inputs.json.gz)
