# 第 223 轮 共享 CHOLMOD 分解和回代工作区

矩形 AAT 的原数值内核每代单独申请临时更新矩阵 C，回代适配器已持有可以在多次求解之间重塑的 E。锁定 CHOLMOD 的符号规划把每个后代首次更新的乘积尺寸计入 maxcsize，尾部高度计入 maxesize。前者至少等于后者，实数单右端求解需要不超过同一容量的 E。上游数值更新和回代分别在读取前写入所需工作区。本轮只转移缓冲的生命周期，不增删线性代数工作。[CHOLMOD 技术报告](https://people.clas.ufl.edu/hager/files/cholmod_alg.pdf) · [锁定数值入口](https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/v7.14.1/CHOLMOD/Supernodal/cholmod_super_numeric.c) · [符号容量](https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/v7.14.1/CHOLMOD/Supernodal/cholmod_super_symbolic.c) · [回代入口](https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/v7.14.1/CHOLMOD/Cholesky/cholmod_solve.c)

从第 196 轮 90 个矩形 AAT 的 1,908 个成功世代复算，按固定形状第二代起可免约 1,818 对 C 的分配和释放，对应约 624.4 MB 累计逻辑申请。回代阶段可保留最大的 C 约 9.4 MB。C 与 E 复用同一所有者，原求解输出 X 及 Y 工作区各自持有，以上容量不等于实测搬运或省时。[容量复算](workspace-opportunity.json)

私有实数双精度矩形入口在成功申请后才发布工作区。已有容量足够时以栈上的临时形状借用数据。失败保留原所有权和原数值入口的状态及因子回滚。稀疏对称路径和原六参数符号保留原行为，原观测分支继续用其已验证入口。生产适配器在原有释放顺序中只释放 E 一次。保留 BLAS 调用、舍入、失败主元、Common 状态核验、期限和资源配置。

先比较原入口与共享入口的真实因子及三路原始右端，再进行正常 CMake Release 回归和固定 91 个公开模型两次重复。候选严格核对非计时轨迹。所有时间及失败记录保留，同一单线程 CPU 对照正式版和 HiGHS。

