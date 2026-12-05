# 第 156 轮 齐次候选验算复用固定结构

固定模型只需验证一次结构。候选依然以同一算术重算目标、行活动、界、对偶条件和间隙。齐次松弛商只参与可表示性检查。有限正 τ 允许预计算保守可表示范围并略过界内的宽除法和松弛向量写入。边界之外仍逐项执行原宽除法、窄化和异常路径，保持 x、s、z 顺序和每 4,096 项的预算检查。求解持有自己的模型副本，缓存只在对应 HSD 调用中复用。公开验证和原模型终验继续按原入口执行。 [C++ 候选](source/src/ipm.cpp) · [验算上下文](source/include/solver/detail/lp_verification_context.hpp)

HiGHS 1.15.1 在模型装载时验证结构，正常求解入口明确避免不必要的重复检查，返回前执行候选 KKT 检查。IPX 在后处理后重算残差和间隙并处理超标结果。Clarabel 分别处理构造检查和撤均衡后的逐点残差。Gurobi 数值指南说明原坐标与容差的关系。 [HiGHS 模型装载](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/lp_data/Highs.cpp#L435-L459) · [HiGHS 求解入口](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/lp_data/Highs.cpp#L1228-L1244) · [IPX 终验](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/ipx/lp_solver.cc#L351-L361) · [Clarabel 残差](https://github.com/oxfordcontrol/Clarabel.rs/blob/v0.11.1/src/solver/implementations/default/info.rs#L115-L163) · [Gurobi 容差和缩放](https://docs.gurobi.com/projects/optimizer/en/current/concepts/numericguide/tolerances_scaling.html)

## 验证

旧 C++ 组件的 110 项模型和候选检查、191 项原始对偶检查均通过。新的独立原实现对照验证 1,359 个重复及极端候选、89,911 项字段，所有数值按位一致。真实齐次提取函数的组件针对 995 个路径、92 个预算前缀验证，标准 Release 与严格舍入编译均通过。用相同路径检查溢出、次正规 τ、非法非有限输入及两侧预算先后。未将浮点异常黏滞标志视为公开结果。 [上下文测试](basis-context-test.log) · [松弛测试](basis-slack-test.log) · [舍入模式测试](basis-slack-rounding-test.log)

使用同一固定公开模型、单线程、seed 0、5 秒求解及 35 秒进程预算。性能对照关闭计时，基线执行原第 153 轮发布程序。另有 273 次分层剖析只核对阶段和计数。全部原始过程及诊断写入归档。非计时公开和私有报告逐模型复现。 [固定计划](plan.json) · [原始记录](runs.jsonl.gz) · [离线复计](summary-reanalyzed.json)

| 分组 | 达标 | 墙钟 SGM10，秒 | 数值 SGM10，秒 |
| --- | ---: | ---: | ---: | ---: |
| 第153轮正式版 | 182/182 | 0.116784500 | 0.095970026 |
| 候选 | 182/182 | 0.110983364 | 0.095386591 |
| HiGHS | 182/182 | 0.092616724 | 0.077342664 |

候选相对当前正式版的墙钟和数值 SGM10 变化分别为 -4.97% 和 -0.61%。配对移位墙钟比 95% 区间为 [0.9982103, 1.0001232]。未通过预设采用门，正式发行沿用第 153 轮。

182 对计时中候选快 92 对，中位变化为 −0.010 毫秒。最大差值来自 scfxm3 的第二对，墙钟为 1.01558 秒对 0.05152 秒，数值计时为 0.03800 秒对 0.03809 秒。该次原记录完整计入，墙钟点估计受个别样本影响。阶段剖析全批累计减少约 38 毫秒，规模远小于与 HiGHS 的端到端差距。 [逐对时间复核](pair-diagnostics.json)

| 已有分层计时 | 关闭，秒 | 候选，秒 |
| --- | ---: | ---: |
| 候选提取及验算 | 0.874371 | 0.836433 |
| 候选提取及原坐标恢复独占 | 0.458639 | 0.443590 |
| 局部最优性验算 | 0.415732 | 0.392844 |
| 齐次循环 | 8.316042 | 8.259778 |

第 153 轮已有剖析显示，候选提取及验算共 2,021 次。按每个模型假设整个提取及验算阶段免费，墙钟 SGM10 从 0.10931 秒降至 0.10050 秒，HiGHS 同期为 0.09169 秒。最大的完整求解差距集中在少数模型，对应阶段预计只能收回其中一部分。 [既有正式对照](../../2026-11-15-hsd-residual-block-max/evidence/official-closeout.json)
