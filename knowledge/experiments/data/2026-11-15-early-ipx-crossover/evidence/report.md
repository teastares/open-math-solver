# 第 170 轮 复用已完成 Newton 步耗时的提前交接

正式 C++ 候选在齐次迭代提交后复用当前点的验算数据。常规 crossover 优先。若常规路径尚未实际尝试，原始残差、对偶残差和相对间隙三项归一量均不超过 0.01 时，可提前尝试一次 IPX crossover。交叉组件的期限取最近完整 Newton 世代实测耗时与原绝对期限剩余量的较小值。提前阶段省去暖基清理，失败后从原内点继续，保留常规交接机会。 [HSD 接线](source/src/ipm.cpp) · [交接条件](source/include/solver/detail/ipm_crossover_state.hpp)

候选通过局部终验和所需的原模型恢复验收才可停止 HSD。恢复仍受原求解总期限约束。普通拒绝保存验算事件和实际费用，并保留此前已选候选、原质量及投影快照。共享期限和恢复错误沿用原传播。 [原模型验收](source/include/solver/detail/ipm_presolve_state.hpp) · [回归入口](source/tests/test_ipm_kernel.cpp)

HiPO 在确认原始与对偶可行及相对间隙后，使用落界后的残差判断可否交接。IPX 复用内点阶段形成的预条件基。Smart Crossover 分析了较早停止迭代与后续基识别及重优化的成本取舍。Gurobi 公开了从原始和对偶起点直接进入 crossover 的接口，并指出放宽 BarConvTol 可能把工作转移到 crossover。本轮沿用公开终验精度。 [HiPO 1.15.1](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/hipo/ipm/Solver.cpp#L1087-L1103) · [Schork 与 Gondzio](https://www.maths.ed.ac.uk/~gondzio/reports/ipmBasis.pdf) · [Smart Crossover](https://arxiv.org/pdf/2102.09420#page=4) · [Gurobi LPWarmStart](https://docs.gurobi.com/projects/optimizer/en/current/reference/parameters.html#parameter:LPWarmStart) · [Gurobi BarConvTol](https://docs.gurobi.com/projects/optimizer/en/current/reference/parameters.html#parameter:BarConvTol)

候选正常 Release 构建及 21 项 CTest 通过。173 项内点组件包含真实原生交接、局部和总期限、原模型投机验收的接受及拒绝。恢复生产源码后正常重编译，另有 21 项 CTest 通过。 [组件结果](test-early-integration.log) · [候选构建](build.log) · [候选 CTest](ctest.log) · [恢复构建](restored-build.log) · [恢复 CTest](restored-ctest.log) · [命令行验证](smoke.json)

## 固定公开对照

每批固定 91 个模型，三侧各重复两次，单线程、种子 0、求解 5 秒、进程 35 秒。沿用第 162 轮的原模型终验和失败计分。两侧自主运行使用同一候选程序，关闭侧核对第 167 轮发布的齐次内点法轨迹。 [首批计划](plan.json.gz) · [首批原件](public/runs.jsonl.gz) · [首批复算](summary-reanalyzed.json)

| 批次 | 分组 | 有效进程 | 共同质量达标 | 两次均达标模型 | 墙钟 SGM10（秒） | 数值 SGM10（秒） |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 首批 | 原齐次内点法 | 182/182 | 182/182 | 91/91 | 0.105625224 | 0.090766289 |
| 首批 | 提前交接 | 182/182 | 182/182 | 91/91 | 0.106179002 | 0.091352583 |
| 首批 | HiGHS | 182/182 | 182/182 | 91/91 | 0.090694143 | 0.075885951 |

首批尝试提前交接 182 次，涉及 91 个模型。实际采用 0 次，涉及 0 个模型，其中 0 个两次均采用。提前交接状态为 rejected 6 次、time_limit 176 次。恢复验收状态为 not_consulted 182 次。提前检查和试算的作用域实付 0.339851 秒，采用、尝试后继续和未尝试三组分别实付 0.000000、0.339851、0.000000 秒。试算的名义组件上限和作用域实付中位数分别为 0.641 和 0.727 毫秒。尝试较对应基线终止早 1 至 52 代，中位数 8 代。 [逐次状态与费用](closeout.json)

首批全组累计外层步 3,678 → 3,678，分解 3,944 → 3,944，齐次方向求解 8,810 → 8,810。外层步减少 0 对、相同 182 对、增加 0 对、缺少计数 0 对。常规交接尝试为 118 → 118 次，采用为 90 → 90 次。 [工作账本](closeout.json)

在 118 个基线实际进入常规交接的同模型运行对子中，基线此后交接适配器的耗时有 110 对超过提前名义上限，中位数为 1.015 毫秒。基线准备、装入、原生交接中位数分别为 0.196、0.111、0.497 毫秒。基线仅原生阶段已在 91 对中超过提前名义上限。这些是随后常规交接的对照费用，提前试算只记录整个作用域。 [同轮对照](closeout.json)

首批墙钟 SGM10 变化 +0.52%，数值 SGM10 变化 +0.65%，相对同批 HiGHS 的墙钟差 +17.07%。配对移位墙钟比 95% 区间为 [0.999860212, 1.000183997]。兼容性与进程核验均通过，采用门未通过。 [采用判定](closeout.json)

## 生产状态

采用要求兼容核验及三侧共同质量通过，提前账本齐全且发生实际采用，墙钟和数值 SGM10 均严格降低，并且配对移位墙钟比 95% 区间上界小于 1。首批采用门未通过，标准程序和正式 C++ 沿用第 167 轮发布。 [采用判定](closeout.json)

第 162 轮既有正式六阶段的自主齐次内点法和 HiGHS 各 91/91 达标，墙钟 SGM10 分别为 0.104597 秒和 0.090800 秒。此次候选的墙钟对照按固定公开批次记录。后续可检验一个假设，用已付费的残差和间隙进展估计剩余 Newton 工作，再比较提前交接的边际成本。 [第 162 轮正式成绩](../../2026-11-15-hsd-scaling-reuse/evidence/official-closeout.json)
