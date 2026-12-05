# 第 147 轮 逻辑基冷启动与原目标 Phase II

固定公开 LP 的 91 个模型中，42 个原目标下的逻辑基达到初始对偶资格。运行现有 Phase II 后，1 个通过原模型完整验收并与冻结的 HiGHS 目标一致，40 个用完 64 步预算，另外 1 个在基重建时未达到原始验收。全套旁路实付 1.30827 秒。现有短步暖基实现无法作为冷启动替代路径直接发布。 [结果汇总](summary.json) · [结项](closeout.json)

## 起点合同

按最小化规范化原目标。在置入基的逻辑列上 \(B=I\)、\(c_B=0\)，因此 \(\pi=0\)，结构列初始约化成本就是 \(c_j\)。两侧有限且不同的变量按符号选对应有限界，零成本确定地选下界。固定列取固定值且免对偶符号检查。下界单侧要求 \(c_j\ge-\tau_j\)，上界单侧要求 \(c_j\le\tau_j\)，真正自由列置零并要求 \(|c_j|\le\tau_j\)。\(\tau_j=\epsilon_\mathrm{abs}+\epsilon_\mathrm{rel}|c_j|\)，与现有 Phase II 在 \(\pi=0\) 的判定一致。成本方向和 RHS 均无扰动。符号阻塞只描述当前基的状态。 [符号检查](source/evidence/logical_basis.hpp) · [Huangfu 第 3.2.4 节](https://www.maths.ed.ac.uk/sites/default/files/atoms/files/huangfu.pdf) · [HiGHS Phase I 选择](https://raw.githubusercontent.com/ERGO-Code/HiGHS/v1.15.1/highs/simplex/HEkkDual.cpp) · [SoPlex 基状态和定价接口](https://soplex.zib.de/doc-7.1.5/html/spxsolver_8h_source.php)

通过初始检查才组装工作矩阵，采用现有暖基引擎的接口。自由行在工作坐标去除，原终验恢复零对偶。有限范围行用 \(a_i x-q_i=0\)，\(q_i\) 带两界且初值取下界。相同 CSC 行号的系数按原相对顺序以扩展精度合并，候选最终仍在未加工原模型上验收。构造和定价复用现有自主 Phase II，矩阵基分解与更新调用锁定 BASICLU。没有调用 IPX crossover 或 HiGHS 单纯形来生成冷基或解。 [冷启动接点](source/evidence/cold_audit.hpp) · [既有暖基引擎](../../../../../include/solver/detail/warm_cleanup.hpp) · [Huangfu 与 Hall 的实现与并行策略](https://arxiv.org/abs/1503.01889) · [Hall 与 Galabova 的初始基报告](https://webhomes.maths.ed.ac.uk/hall/ISMP18/)

## 固定公开对照

保持第 137 轮的 91 个输入、原质量指标、seed 0、单线程、求解预算 5 秒和进程预算 35 秒。冷旁路只观察原模型，沿用现有组件的 64 步预算。旁路发生在正式内点法之前，两者共用从入口开始的绝对时限。无论旁路结果如何，正式 IPM 都继续正常执行。182 次进程均有效，两侧各 91/91 达标，自主侧的 91 对非计时轨迹与第 137 轮一致。两侧本轮 SGM10 为带旁路实际墙钟 0.127225 秒和 HiGHS 0.092126 秒。正式发行成绩仍为 0.110861 对 0.090968 秒。 [冻结计划](plan.json) · [182 条原始记录](runs.jsonl.gz) · [正式成绩](../../2026-11-15-aat-panel/evidence/production/final-closeout.json)

| 冷启动旁路结果 | 模型数 |
| --- | ---: |
| 初始对偶符号阻塞 | 49 |
| 启动 Phase II | 42 |
| 启动后用完 64 步 | 40 |
| 启动后基重建未满足原始资格 | 1 |
| 完整独立原模型验收通过 | 1 |
| 已验收且与冻结 HiGHS 目标一致 | 1 |

阻塞列共 7,012 个仅有下界、14 个真正自由、零个仅有上界。全部已提交枢轴为对偶枢轴，共 2,667 次，其中 2,666 步完成了后续重建。初始资格累计 0.00350 秒，坐标准备 0.01261 秒，已调用的 Phase II（含原模型终验）1.29084 秒，完整旁路 1.30827 秒。唯一通过模型为 recipe，原目标 −266.616，47 步，费用 1.3628 毫秒。一次成功和并行于原工作流的旁路耗时不足以证明端到端提速。本轮没有发布此路径。

## 验证与继续方向

逻辑基 4 组组件测试通过，其中逐个验证 8 个实际预算中断前缀。接入真实原模型终验与 BASICLU 后的 11 个集成样例涵盖上下界符号、最大化和目标偏移、范围行、固定列、自由行与重复系数、符号拒绝、边界截止和不可提交例，全部通过。第一次集成链接使用的库路径错误已修正，保留其日志。公开原始数据的离线复计与在线汇总完全一致。 [逻辑基测试](basis-logical-test.log) · [集成测试](test-cold.log) · [首次链接日志](test-cold-compile-first.log)

下一轮优先把现有暖基的基重建与阶段选择拆开，处理两种已观察到的限制。对符号阻塞模型，可保持原矩阵、原右端和原上下界，在工作目标置零时用对偶换基寻找原始可行基，随后在同一因子上恢复原目标、重算约化成本并进入相应 Phase II。工作目标的中间结果不能充当原目标解。这个零目标可行性阶段和 HiGHS 的原成本、辅助界对偶 Phase I 是两种途径。同时量化每步全量重建和定价费用，优先复用换基过程已计算的向量，并通过原模型完整验收核对。必须把普通基重建失败、未达到预算和独立已验收不可行证书区分开。 [HiGHS 辅助界实现](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/simplex/HEkk.cpp#L2653) · [现有重建与对偶资格](../../../../../include/solver/detail/warm_cleanup.hpp)

