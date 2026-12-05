# 第 244 轮 同一显式 Gram 的 FactorHiGHS 回放

第 243 轮在全部 236 份矩形逐位复现正式解与因子，显式更新约占原完整暖阶段 12.48%。本轮用三路分解区分原隐式 CHOLMOD、同一显式 Gram 的 CHOLMOD，以及该显式 Gram 的 FactorHiGHS。两条显式臂从同一严格下三角模式生成同样数值。FactorHiGHS 复用本仓库单线程适配和 OpenBLAS，只为其既有上三角接口转换一次模式并在各代填值。CHOLMOD 的 beta、FactorHiGHS 的对角施加顺序以同一矩形和同一试验输入为准。正常捕获的矩形含原正则单例尾列，不叠加额外 shift。[第 243 轮分析](../../2026-12-04-explicit-lower-gram/evidence/postmortem.md) · [FactorHiGHS 作者论文](https://arxiv.org/abs/2508.04370) · [锁版分析实现](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/hipo/factorhighs/Analyse.cpp)

同一物理输入按自然顺序交付。锁版 FactorHiGHS 即使收到恒等顺序也会对消元树作后序、合并超节点和重排子节点。完整内部逆排列实测记录，后端费用包含这套实际符号流程。因子的非零修正主元数独立记录。正常比较要求使用原方阵、零实际主元修正，并以捕获的原矩形做三路真残差 `1e−9` 检查。零修正本身不能证明数值惯性。专门夹具检查正对角不定、很小的正主元、负移位和恢复。这里的固定零修正资格用于分解比较，公共求解器的共同精度和计分条款沿用原冻结版本。[锁版主元内核](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/hipo/factorhighs/DenseFactKernel.cpp) · [旧完整 KKT 后端对照](../../2026-11-14-kkt-backends/evidence/report.md)

原生组全体 236 份、每份三真实右端和五次平衡交错，另有原固定的 13 份负移位恢复。首轮与后四次暖中位分别报告，费用包含一次符号准备、数值 Gram、格式转换、实际求解器分解、因子检查及全部三路回代。报告全量状态和完整成本，模型级配对重采样覆盖 90 个模型。全体精度与恢复通过、费用有可信改善时推进固定整题计分。给所有 91 题定义相同的程序入口、精度及预算，模型名和历史目标不参与候选的执行规则。[第 243 轮真实矩形合同](../../2026-12-04-explicit-lower-gram/evidence/numeric/report.md)
