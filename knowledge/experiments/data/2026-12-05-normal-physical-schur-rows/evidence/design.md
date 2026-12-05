# 第 256 轮矩形正规方程的物理行映射

批量正交化的整题净收益集中在一个模型，第 255 轮保序分段内积的 17 个回放模型都变慢。转向覆盖更广的矩形正规方程。正式阶段账本中，CHOLMOD 之外的 Normal 回代准备和恢复涉及 90/91 个模型。沿同批阶段分摊复算，若完全免除整个外围窗口，端到端最多约省 7.58 毫秒。该范围同时包含多种不可省工作，候选须先实测索引变换的费用。[第 255 轮原生结果](../../2026-12-05-hsd-ordered-krylov-dot/evidence/postmortem.md) · [正式阶段账本](../../2026-12-04-hsd-diagonal-crash/evidence/startup-profile/runs.jsonl.gz) · [第 254 轮公开对照](../../2026-12-05-hsd-batched-krylov-orthogonalization/evidence/public/report.md)

现有构造器已生成 AMD 的逻辑行到物理行映射。矩形 CHOLMOD 对象使用物理行构造 C，但保存的消元列仍持有逻辑行。每次降维保留逻辑工作区，进入回代后再排列，恢复时又从每个非零项间接访问反向排列。候选仅在矩形分支构造阶段把同一 Entry 行字段转换为物理行，不增加每非零储存。保持原列和列内遍历序，按原逻辑顺序检查并置入物理 RHS，按同一逻辑枚举检查窄化。确认 CHOLMOD 的物理解直接用于原始变量恢复。非矩形后端继续沿用逻辑行，CHOLMOD 排列、同代正规方程和最终 KKT 均保持。[本机回代实现](../../../../../src/normal_cholesky.cpp#L1289) · [CHOLMOD 原接口](https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/v7.14.1/CHOLMOD/Include/cholmod.h) · [HiPO 矩阵表示源码](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/hipo/ipm/KktMatrix.cpp)

先在隔离源码逐一核对矩形和显式分解、映射和普通回代、零余数、预算回调和异常提交边界。真实方案计划比对固定公共 LP 的全部非计时轨迹，并另计一次性构造、降维、窄化、回代和恢复。通过原数值合同及隔离成本门后，才进行相同资源下的固定完整公开计分。
