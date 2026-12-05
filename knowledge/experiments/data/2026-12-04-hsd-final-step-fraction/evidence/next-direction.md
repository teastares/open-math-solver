# 后续研究：直接从矩形构造 COLAMD 行排列

现行矩形正规方程先把各列行对展开成 Gram 结构，以 `amd_l_order` 求行排列，再将系数和正则对角列物理换序。CHOLMOD 在该坐标下按 `NATURAL` 做符号分析。锁定的 SuiteSparse 7.14.1 已提供 `cholmod_l_colamd(C, nullptr, 0, 0, perm, &common)`。它对 (C^{\mathsf T}\) 做列排序，返回 (CC^{\mathsf T}\) 的行排列，不需要项目先展开 Gram 图。第四个参数 `0` 关闭额外树后序，第一版只比较一次固定的原 AMD 与一次固定 COLAMD。CHOLMOD 的工作区转置和新坐标映射都计费。数值阶段保留全部列、正则项、原私有 AAT 数值内核和 OpenBLAS。它只是同一方程换序，可改变浮点累加顺序。[现行 C++ 的 Gram 和 AMD](../../../../../src/normal_cholesky.cpp#L719) · [锁定 CHOLMOD 分析 API](https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/v7.14.1/CHOLMOD/Cholesky/cholmod_analyze.c#L592-L607) · [锁定 CHOLMOD 的 COLAMD 包装](https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/v7.14.1/CHOLMOD/Cholesky/cholmod_colamd.c) · [COLAMD Algorithm 836 源文件](https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/v7.14.1/COLAMD/Source/colamd.c)

## 恢复原坐标和实测规模

R211 的 `R211NUM1` 记录保存了正式 AMD 后的 CSC。每份矩形末尾 (m) 个正则列按 AMD 前对偶坐标的顺序生成。尾列 (j) 的唯一行号正是 `inverse[j]`，即原对偶行 (j) 在正式 AMD 后的行号。对它求逆，就能把全 CSC 和三路右端恢复到原行坐标，再由 COLAMD 返回的排列做同样的物理重排。每列换序后按新行号排序并保持原数值与行槽绑定。最终解应还原为 R211 保存的正式 AMD 坐标，才能用同一矩形、右端和正式参考验算。[现行正则尾列的构造](../../../../../src/normal_cholesky.cpp#L818) · [R211 真实矩形和三路右端原件](../../2026-12-04-aat-separator-ordering/evidence/capture/actual-numeric-inputs.zip) · [R211 采集汇总](../../2026-12-04-aat-separator-ordering/evidence/capture/summary.json)

已逐份读取原件的列指针和尾行槽。236 份矩形的正则尾列均为单项列，且其行号在每份矩形内恰为双射。90 个模型的尾列映射在已有采样代间一致，88 个模型的映射为非恒等。这证明原行坐标可恢复，尚无 COLAMD 符号或数值回放结果。90 个首代矩形含 879,084 个 CSC 非零槽。按现行结构检查的 (m+\sum_j d_j(d_j+1)/2\) 计算，应考虑的原 Gram 对角及配对项共 8,963,386 个。逐模型配对项除以矩形非零数的中位数为 3.748。该计数含重复贡献，同一图边可由数列贡献，不能当作唯一非零数或实际速度。[R211 符号复现及归档](../../2026-12-04-aat-separator-ordering/evidence/report.md)

## 成本上限与历史边界

R219 的 91 题阶段剖析中，Normal 准备累计 0.152770 秒，其中符号分析累计 0.052230 秒。CHOLMOD 数值分解为 2.013389 秒。在本轮只读复算中，以模型输入散列对齐 R219 阶段账本和 R236 两份正式重复，按阶段占其剖析数值时间的比例映射到每份 R236 数值时间，再扣除对应墙钟费用。把全部 Normal 准备假设免费，正式墙钟 SGM10 仅由 0.102239524 秒降至 0.100681734 秒，下降 1.524%。只免符号分析则为 0.101714044 秒，下降 0.514%。即使把 Normal 准备和 CHOLMOD 数值分解加速到 2 倍，推算仍为 0.092062720 秒，高于同批 HiGHS 的 0.091935586 秒。若保持数值分解最耗时的两个模型原价，其余模型的这两个阶段即使全免费，推算也为 0.095494730 秒。这些是固定其余轨迹的跨轮估计。直接省建图有覆盖面，追平仍依赖新排列能降低多题的实际分解或回代成本。[R219 固定阶段报告和账本](../../2026-12-04-current-release-phase-profile/evidence/report.md) · [R236 正式同批报告和原件](../../2026-12-04-owned-cxx-avx2/evidence/public/report.md)

R211 测过 METIS 和 NESDIS，结构工作代理按原成功代加权下降 44.51%，实际重排的 62 题中仅 11 题热分解中位数改善。R212 使用已付费符号统计只选择一次 NESDIS，收益集中在一题，其反序置信区间跨过持平线。R138 在同一 AMD 序中改过松弛超节点合并，少填充的两种方案均未改进整题。此次检验对象是矩形直接排序与其前置准备成本。当前档案未查到将这些真实矩形恢复到 AMD 前再固定运行一次 COLAMD 的对照。[R211 符号和热数值](../../2026-12-04-aat-separator-ordering/evidence/report.md) · [R212 原生选路与反序](../../2026-12-04-aat-single-separator-probe/evidence/public-confirmation/report.md) · [R138 超节点合并](../../2026-11-15-supernode-relax/evidence/report.md)

## 预筛和晋级门

1. 对全部 90 个固定结构做单次 COLAMD。对照按尾列恢复方式重新生成原排列，先核对布局逐项复现。候选保留相同输入、(m\) 个正则列及 8,000,000 对原配对工作预算。独立记录真实 CHOLMOD `ColCount` 之和、`Common->lnz`、`Common->fl`、实际超节点 `xsize`、工作区、矩形重映射时间和 BLAS 块形状。维数、数学因子和超节点存储继续遵守 16,777,216 项上限。COLAMD 不提供原 `AMD_LNZ` 证书。若正式接点需要在超节点符号分配前保住同一容量约束，用锁版 `cholmod_l_analyze_ordering` 的精确列计数预检，或在守卫失败后回到现行结构并计费。[CHOLMOD 排列及符号接口](https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/v7.14.1/CHOLMOD/Include/cholmod.h) · [生产容量与预检](../../../../../src/normal_cholesky.cpp#L751)
2. 符号工作量下降只用于判断是否值得继续。原生两臂使用同一份冻结 236 个世代和 708 个 Schur 右端。回至正式 AMD 物理坐标后，复算原矩形残差 \(\max_i |(CC^{\mathsf T}x-b)_i|/(|C||C|^{\mathsf T}|x|+|b|)_i\)，含原正则列，沿用后续原生试验的 (10^{-9}\) 门。原臂须逐位复现历史三路解。候选须逐路满足该残差门，保留解差、失败主元、失败前缀及恢复记录。对照、候选的前置费用、热分解、三路回代、必要检查以及真实回退分别入账。失败注入可复用负移位和宽块内部故障的合同，对新排列先确定同一物理行，一并保存坐标和 `minor`。[R211 实际右端和参考解](../../2026-12-04-aat-separator-ordering/evidence/capture/actual-numeric-inputs.zip) · [R231 宽块内部恢复](../../2026-12-04-left-looking-aat-potrf/evidence/full-replay/late-failure/proof.json)
3. 需有跨模型的净热成本改善，且把最大单题贡献固定为零后仍保留净收益，才考虑接入生产 C++。固定单次的测前试验不给模型名和测试后异常点分派权。若接入，现有结构预算回退、数值状态检查、原预算检查、五块方向真验、正则级别和原模型终验继续适用。原生 Schur 真验通过只说明缩放后方程的残差达标。是否能降低完整 LP 的实际耗时及保持共同质量，要由原 91 题同批完整对照决定。[R212 同点回退记录](../../2026-12-04-aat-single-separator-probe/evidence/analysis.md) · [现有五块验收](../../../../../include/solver/detail/ipm_coupled.hpp)

算法作者的报告解释了从未形成 Gram 的稀疏矩形构造列近似最小度次序的适用条件。实际 CHOLMOD 包装和本轮预算约定仍以锁版源码与原生记录为准。[COLAMD 作者技术报告](https://ufdcimages.uflib.ufl.edu/UF/00/09/54/65/00001/2000398.pdf)
