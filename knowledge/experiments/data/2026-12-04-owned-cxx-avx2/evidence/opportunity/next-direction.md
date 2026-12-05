# 第 237 轮研究候选：同代仿射方向的校正验收影子

先筛查已付费的仿射真乘积能否让校正方向少做一次求解。候选利用当前 KKT 算子、同一缩放和现有容差。只读诊断期间，预条件回代、五块验收、方向交付、外层更新和原模型检查均照常执行。

## 第五块的必要条件

记仿射方向为 \(\Delta_a\)，当前算子为 \(M\)，\(\lambda_\tau=\sqrt{\tau\kappa}\)，并记 \(a=\Delta\tau_a/\tau\)、\(b=\Delta\kappa_a/\kappa\)。精确仿射方程给出 \(a+b=-1\)。同一方向用于原校正右端时，第五块在精确算术中的差为

\[
r_{c,5}-(M\Delta_a)_5
=\frac{\sigma\mu-\Delta\tau_a\Delta\kappa_a}{\lambda_\tau}
=\frac{\tau\kappa}{\lambda_\tau}\left(\frac{\sigma\mu}{\tau\kappa}-ab\right).
\]

实际真值以一次窄化后的校正 rhs.back() 和仿射真验实际计算的宽精度 image.back() 为准。取 abs(long double(rhs.back()) - affine_image_last) / tolerance[4]，其中 tolerance[4] 原样来自 v100_tolerances_and_rhs_norms，按已有的 double 表达式 \(10^{-12}+10^{-10}|r_{c,5}|\) 形成。当前 forcing 只放宽前三块，第五块在 strict 和 forcing 中使用同一门。有限且不超过 1 只是进入其余四块验收的必要条件。

- 当 \(ab<0\) 时，\(\sigma\mu\ge 0\) 和 \(-\tau\kappa ab>0\) 同向。若其中任一项除以 \(\lambda_\tau\) 已超过旧阈值，第五块就拒绝。
- 当仿射共同步长为 1 时，\(\sigma=0\)。例如 \(a=b=-1/2\)，差为 \(0.25\sqrt{\tau\kappa}\)。若 \(\tau\kappa=10^{-12}\)，差约 \(2.5\times10^{-7}\)，远大于约 \(10^{-12}\) 的阈值。
- 当 \(a\) 或 \(b\) 接近零，或 \(\sigma\mu\) 与同号的 \(\Delta\tau_a\Delta\kappa_a\) 接近时，仍可能通过。现有公开原件记录了终点 \(\tau,\kappa\) 及最后一轮校正账本，每代仿射的两个方向标量与真像尾项需要单独观察。

上述推导使用 v94_corrector_rhs 和 v94_hsd_product 的同一组标量。定位为仓库根 src/ipm.cpp 第 2345、2676–2708、2791–2818、3174–3215 行，以及 include/solver/detail/ipm_coupled.hpp 第 243–345、467–509 行。[生产内点法](../../../../../../src/ipm.cpp#L2345) · [五块验收](../../../../../../include/solver/detail/ipm_coupled.hpp#L243)

## 只读影子与预算

1. 只在当前缩放的联立路径、同一个 fresh 非 partial 的 pair(false) 中观察。记录局部尝试序号、成功因子计数、原正则层级和实际后端。作用域随 pair 结束销毁。旧因子 pair(true)、leaf 或小 Schur 恢复、预算中止和结构回退重新开始时保留原账本，影子事件按各自尝试登记。既有 factor_epoch 只在旧因子复用账本启用时递增，因此此处使用局部尝试标识绑定两路。其余模型仍列入 91 题的分母。
2. 在诊断专用 Assessment 保存调用真算子后尚未改写成缺陷的 image.back() 一项。随原 best_assessment 移动它。初次 strict 或初次 forcing 选自己的记录，后续 strict 选实际 best，后续 forcing 选实际返回的 actual_assessment。乘积回调最后一次写出的值可能属于另一方向，保留其候选身份即可避免误用。仅在原返回的最后预算检查和方向交付后把标量传回同一 pair。向量继续由原代码持有和移动。
3. 校正路径照旧生成 v94_corrector_rhs、窄化 rhs.back() 并执行 v100_tolerances_and_rhs_norms。在原容差已算出后只读一项，记录第五块可能通过、必拒或未能核验。照原分支完成所有校正求解、乘积、检查、交付、步长和外层验算。影子无额外预条件调用、矩阵乘法、整向量复制或预算回调。给 budget-hook 组件重放同一回调前缀，并将失败前缀和完整非计时记录与正式版配对。真实绝对墙钟限仍约束两臂。
4. 用旁路小账本记录模型、世代、尝试身份、第五块判定和原校正独占窗。可在同一诊断构建为原 v100_solve_coupled 至 v100_deliver_direction 的区间划角色，计时窗在 rhs.back() 之后起、在实交付完成后止，排除已经共同支付的 RHS 生成与仿射工作。正式计分仍关剖析。旁路记录在求解结束后写入，原报告、调用计数和过程顺序照旧。超时或未核验记录在成本上界中仍可作潜在通过，防止误淘汰。

两路预条件读取同一个 factor、scaling、constant 和 denominator。KktFactor::solve_homogeneous_direct 对该对象为 const，真实 direct 启动前先查预算并增加原计数。外层已将失败的旧因子试探与 fresh 分解分开，partial 恢复会重新进入整个 pair。影子无权改变这些提交点。源码定位为仓库根 src/ipm.cpp 第 1158–1175、2739–2788、2883–2941、3251–3275 行。[同代直接回代](../../../../../../src/ipm.cpp#L1158) · [回退与提交](../../../../../../src/ipm.cpp#L3251)

## 固定公开集的费用与淘汰门

第 219 轮独立剖析包含 91 个模型，完成 1,839 次逻辑校正 RHS 和合计 3,678 次联立方向，尝试内的工作更多。将互斥的 hsd_direction_direct、normal_solve、cholmod_solve、preconditioner、hsd_true_product、hsd_column_product、coupled、dot、norm 与 axpy 相加为 2.7390886 秒，覆盖仿射、校正和若干非校正调用。

按模型输入字节散列将该窗口比例映射到第 230 轮采用程序的 91 题各两次记录。将上述全窗假设免费，正序与反序的墙钟 SGM10 乐观下降 27.11% 和 27.07%。按每题校正 RHS 与 Normal 调用次数分摊 Normal/CHOLMOD 回代、其余方向窗各半的分摊情景，反序推算若消去全部分摊校正窗，SGM10 从 96.418 毫秒降到 86.623 毫秒，消去一半到 91.541 毫秒，消去四分之一到 93.985 毫秒。同批 HiGHS 为 90.383 毫秒。此分摊使用模拟比例，真正的逐代可避免窗口须由校正角色时钟和第五块覆盖给出。单独免去第 230 轮实际报告的全部验算，正反序只改善 2.88% 和 2.87%，仍分别慢 3.58% 和 3.61%。[第 219 轮 91 题阶段账本](../../../2026-12-04-current-release-phase-profile/evidence/profile/summary.json) · [第 230 轮反序成绩](../../../2026-12-04-bounded-lp-verification/evidence/public-confirmation/report.md) · [第 230 轮验算窗](../../../2026-12-04-bounded-lp-verification/evidence/stage-economics/readme.md)

**淘汰条件** 把通过第五块或无法核验该块的所有合资格尝试的整个实测校正角色窗假设免费，按模型扣除并重算固定 91 题墙钟 SGM10。若这个零开销乐观上界仍低于既有 1% 研究门，结束这条直接复用路线。若通过，先用真正的五块校正门、步长、原模型共同质量与逐模型费用复核所有命中，再讨论 C++ 是否需要保留完整真像与发行对照。[第 185 轮研究门](../../../2026-11-20-normal-phase-observation/evidence/analyze-phases.md)

HiPO 的 predictor 和 correctors 分开，完整校正及精化验收使用当前 Newton 方程，为观察落点提供参照。IPX 的 AddCorrector 用仿射方向的互补乘积形成新的右端，随后仍解这个右端，说明第五块偏移需要实际检查。这条影子沿用当前模型和已验方向，区别于第 186 轮行式约化、第 200 轮紧凑回代、第 139 轮追加中心性校正和第 123–127 轮跨代因子。仅完成源码和既有原件复算。[HiPO predictor/corrector](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/hipo/ipm/Solver.cpp#L196-L220) · [HiPO 完整残差精化](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/hipo/ipm/Refine.cpp#L6-L48) · [IPX 校正 RHS](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/ipx/ipm.cc#L361-L420)

