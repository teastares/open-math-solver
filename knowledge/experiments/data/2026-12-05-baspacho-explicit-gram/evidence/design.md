# 第 245 轮 同一显式 Gram 的 BaSpaCho 回放

第 244 轮把同一显式 Gram 交给两种分解，FactorHiGHS 的最大劣势在数值分解及回代。第 241 轮阶段时间映射到同一公开批后，AAT 分解阶段约须缩短 23.90% 才能单独补平差距。历史 CHOLMOD 在同一路径直接使用填充量选择 simplicial 或 supernodal 未产生足够总体收益，因此本轮使用另一套实际数值实现。[第 244 轮全成本](../../2026-12-04-factorhighs-explicit-gram/evidence/postmortem.md) · [差距投影](../../2026-12-04-explicit-lower-gram/evidence/native/factor-window-projection.json) · [历史 AUTO 验证](../../2026-10-12-halpern-ipm/v111-solver-research.json)

BaSpaCho 是面向实对称正定矩阵的开源超节点 Cholesky，使用分块稠密运算，并支持复用同一符号结构。固定官方版本 bd833260082023d5581b4996360a43a4de058d49，只测试同机串行 CPU 及当前 OpenBLAS，关闭 CUDA。近期结构自适应 Cholesky 论文说明固定模式的求解可以用一次开销换重复数值收益，也在不同问题和硬件上测量了矩阵表示的差异，本轮以实际 LP 输入重测。HiPO 的正规方程与增广系统选择提供另一套参考，不能用它的公开成绩代替这里的测量。[BaSpaCho 锁版项目](https://raw.githubusercontent.com/facebookresearch/baspacho/bd833260082023d5581b4996360a43a4de058d49/README.md) · [结构自适应 Cholesky](https://arxiv.org/abs/2609.29765) · [HiPO 技术报告](https://arxiv.org/abs/2508.04370) · [CHOLMOD 原论文](https://people.clas.ufl.edu/hager/files/cholmod_alg.pdf)

三路分别为正式隐式矩形 CHOLMOD、显式 CHOLMOD 和 BaSpaCho。两条显式路径复用第 243 轮精确 Gram 累加，每代以同一数值为输入。保留原物理输入，并记录 BaSpaCho 公共符号入口实际选择的排列。格式转换、重排和右端搬运均计费、留证。以实际输入检查维数、容量、有限因子与严格正主元。任何失败作废当前因子，保留原始事件和复原结果，不用旧因子返回。正常矩形沿用自身显式正则尾列，不改变正则配方。三路独立在原矩形算子和原始三路右端验残差 1e−9。宽矩形、大数值、非正定、零或极小主元和重试必须用定向夹具留证。

固定 236 份实际矩形、90 个公开 LP 来源、每份五次交错，以及原有 13 个失败及恢复场景和四个静默样本。原隐式因子及三路解应逐位复现归档参考。计入实际 Gram 更新、格式转换、数值分解、因子守卫、三路回代，另报冷代及按模型一次的符号准备。暖代以每份后四次中位数、模型级配对重采样核对可信改善。只有数值、故障恢复和完整费用支持推进，才进入固定 91 题、共同精度和相同单线程资源的完整公开计分。执行不读取模型名或已知目标来选择分支。[第 244 轮回放原件](../../2026-12-04-factorhighs-explicit-gram/evidence/numeric/report.md)

固定实际候选设置为 Fast BLAS、单线程、标量块、完整符号填充，关闭其独立稀疏前缀分解。原始物理顺序交给公共接口，该接口为了完整超节点填充会执行 AMD 和消元树重排。以实际返回逆排列搬运右端并复原，双向搬运均计价。原 Fast 版本没有检查双精度 POTRF 返回值，隔离补丁把 LAPACK 的正值失败及非法参数向调用方传播，正常算术仍交由同一锁定 OpenBLAS。[锁版符号入口](https://raw.githubusercontent.com/facebookresearch/baspacho/bd833260082023d5581b4996360a43a4de058d49/baspacho/baspacho/Solver.cpp) · [锁版数值入口](https://raw.githubusercontent.com/facebookresearch/baspacho/bd833260082023d5581b4996360a43a4de058d49/baspacho/baspacho/MatOpsFast.cpp)
