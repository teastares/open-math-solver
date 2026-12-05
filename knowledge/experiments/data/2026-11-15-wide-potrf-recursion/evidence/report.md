# 第 146 轮 宽超节点递归 Cholesky 的同点对照

固定公开集合的 491 次宽块分解已全部重放。477 次成功分解通过后向误差筛选，14 次非正定返回的首个失败主元完全一致。递归核心累计多耗 17.0703 毫秒，计入旁路工作区分配后多耗 21.4171 毫秒。两种执行顺序下均无净收益，候选不进入生产。 [结果汇总](summary.json) · [结项](closeout.json)

## 依据与方法

ReLAPACK 递归分解左上块，做右侧 TRSM，再做下三角 SYRK 更新，最后分解右下块。试验沿用此调度和八阶对齐的拆分规则，叶宽上限固定为 64，叶子直接使用同一 OpenBLAS 的 DPOTRF。ReLAPACK 原实现以 DPOTF2 为叶子，本轮只检验这个指定的递归变体。OpenBLAS 0.3.33 的原分解已经有分块和递归逻辑。锁定的 CHOLMOD CPU worker 在原面板中传入实际块宽与步长，本轮两条重放都沿用这两个参数及原缓存行偏移。HiPO 的开源实现用不同的稠密块组织和分解表示，作为后续工作参照。 [ReLAPACK 论文](https://arxiv.org/abs/1602.06763) · [ReLAPACK 实现](https://github.com/HPAC/ReLAPACK/blob/master/src/dpotrf.c) · [OpenBLAS 分解](https://github.com/OpenMathLib/OpenBLAS/blob/v0.3.33/lapack/potrf/potrf_L_single.c) · [CHOLMOD 源码](https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/v7.14.1/CHOLMOD/Supernodal/t_cholmod_super_numeric_worker.c) · [HiPO 报告](https://arxiv.org/html/2508.04370v1#S4.SS4)

在隔离的 C 内核中截取实际宽度至少 129 的下三角。每次保存两个原布局副本和原矩阵快照，真实生产 DPOTRF 继续推进 LP。候选和参考在独立副本上执行，交替交换顺序。候选核心不分配矩阵工作区，参考和候选的计时也不含诊断复制及重建。诊断分配费用单列，全部诊断工作均实际计入原求解截止时间。参考返回的状态及整个下三角与真实分解逐位核对。分开记录 BLAS 有效状态和原始 INFO，递归右块只给正 INFO 加左块宽度。 [递归 C 内核](source/evidence/recursive_potrf.h) · [重放及残差](source/evidence/potrf_replay.h) · [最终冻结计划](plan-triangular.json)

成功分解采用同一事前尺度门槛。以 \(D=\operatorname{diag}(\sqrt{A_{ii}})\)，检查 \(\lVert D^{-1}(LL^\mathsf{T}-A)D^{-1}\rVert_{\max}\leq64n\epsilon_{64}\)。最终版本按反序置换将归一化下三角变成上三角，用 DLAUUM 重构整个乘积。最差项及固定的边界项另以 long double 点积复核。要求原对角和因子对角有限且严格为正。这个门槛只筛选后向误差，完整 KKT 方向、原模型终验和未插桩的配对速度都仍是生产验收所需证据。 [LAPACK DPOT01](https://netlib.org/lapack/explore-html/da/d4b/dpot01_8f_a89fd9afb889ca75a2195d765a3c93d7a.html) · [LAPACK DLAUUM](https://www.netlib.org/lapack/explore-html/d5/d18/group__lauum_ga109a49941c86e4258f842ceb82952fb1.html) · [Higham 后向误差分析](https://nhigham.com/wp-content/uploads/2023/10/high97t.pdf)

## 固定公开比较

三次执行都使用原 91 模型、单线程、种子 0、5 秒求解和 35 秒进程预算，保留原质量及失败惩罚。首个冻结清单在组件日志格式修复后失效，使用新的清单才启动首轮求解。三次实际执行的 546 条原始记录均保留。

| 诊断版本 | 自主进程有效 | 自主质量达标 | 与生产非计时轨迹一致 | HiGHS 达标 | 通过重放 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 初版 | 87/91 | 86/91 | 86/91 | 91/91 | 382 |
| 修正对齐和归一化计算 | 91/91 | 90/91 | 90/91 | 91/91 | 485 |
| 三角重构 | 91/91 | 90/91 | 90/91 | 91/91 | 491 |

初版有 4 个进程异常退出，另外 1 个达到原求解时限。检查发现最后一个行缩放缓冲漏算对齐余量。修复后两个版本均无进程异常。最终重放的 491 个尺寸、步长、状态和调用顺序与第 145 轮逐模型完全一致。同一个模型仍在插桩运行中达到 5 秒时限，虽然已经留下全部计划中的宽调用。该失败保留原惩罚，未用完整分解覆盖替代整题等价。 [首次原始记录](runs-initial.jsonl.gz) · [修复后原始记录](runs-repaired.jsonl.gz) · [最终原始记录](runs.jsonl.gz) · [宽调用交叉核验](crosscheck.json)

| 最终 491 次重放 | 原版毫秒 | 递归版毫秒 | 递归多用毫秒 |
| --- | ---: | ---: | ---: |
| 原版先运行，249 次 | 424.1806 | 434.2334 | 10.0528 |
| 递归先运行，242 次 | 413.5020 | 420.5195 | 7.0175 |
| 合计 | 837.6826 | 854.7529 | 17.0703 |

旁路分配和释放实测 4.3468 毫秒，单工作区峰值 64,536,480 字节。候选成功分解的最坏归一化误差为门槛的 0.000699627 倍，参考为 0.000532606 倍。最耗时模型之一的阶段点估计有 6.56 毫秒局部净收益，其余 15 个带宽调用的模型均为负。局部计时省工不可替代正常求解比较，正式 SGM10 沿用第 137 轮的 0.110861 对 0.090968 秒。 [最终逐模型结果](summary.json) · [第 137 轮正式结果](../../2026-11-15-aat-panel/evidence/production/final-closeout.json)

Clang 编译最终数值和适配器无警告。三组独立组件通过，包含 16 个正定样本与 19 个已知失败主元，含宽、紧凑及带填充布局。正常和插桩的独立 Normal 组件及各 167 组 IPM 测试通过。失败的首编译日志及首轮诊断日志均归档。最终原始记录离线重计与在线汇总逐字相同。 [独立组件](basis-recursive-test.log) · [Normal](test_normal_cholesky-final-on.log) · [IPM](test_ipm_kernel-final-on.log) · [首次编译](native-compile-first.log)

## 下一路径

已测布局和递归调度不足以收回现有差距。此前即使将 POTRF 全部扣除，墙钟估计也仍是 0.102423 秒。下一步优先建立冷启动有界对偶单纯形的可单独验证入口，复用现有 BASICLU 及暖基 Phase II 的已验证接口，按独立阶段处理原目标的对偶可行性。首先量化原约束与逻辑列给出的初始对偶可行覆盖，同时对原始边界恢复及原模型终验做完整合同。HiGHS 与 SoPlex 的对偶单纯形流程可用来理解 Phase I、枢轴和稀疏更新的成本。 [POTRF 历史上限](../../2026-11-15-supernode-relax/evidence/release-headroom.json) · [HiGHS 对偶单纯形实现](https://raw.githubusercontent.com/ERGO-Code/HiGHS/v1.15.1/highs/simplex/HEkkDual.cpp) · [Huangfu 与 Hall](https://arxiv.org/abs/1503.01889) · [SoPlex 设计](https://soplex.zib.de/doc-7.1.5/html/spxsolver_8h_source.php)

