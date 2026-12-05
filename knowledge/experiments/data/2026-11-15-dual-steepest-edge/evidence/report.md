# 第 169 轮 对偶最陡边离基行选择

从逻辑单位基启动，初始权重取 1。对超过原容差的基本变量，以界违反量除以对应基逆行范数选离基行，并同时保留原最大违反量选择供同点核对。使用同次已完成的 BTRAN 重新锚定离基行平方范数，复用实际入基 FTRAN 方向。只有方向在其他行存在非零分量时，才用一次普通 FTRAN 计算交叉项。更新采用暂存权重，在 BASICLU 换基成功后提交。评分非法时当步使用原选择。更新非法或改走原始单纯形换基后，后续离基选择停用权重。本轮沿用原两遍 Harris 入基、步数上限、绝对期限与原模型终验。 [C++ 权重内核](source/include/solver/detail/dual_edge_weights.hpp) · [真实换基](source/include/solver/detail/warm_cleanup.hpp)

Forrest 与 Goldfarb 给出了对偶最陡边算法。Huangfu 与 Hall 说明递推所用的两次前向解，以及把定价与更新分开的实现。HiGHS 1.15.1 的开源实现包含加权离基选择、精确权重计算和递推更新。 [Forrest 与 Goldfarb](https://research.ibm.com/publications/steepest-edge-simplex-algorithms-for-linear-programming) · [Huangfu 与 Hall §2.2.3](https://link.springer.com/article/10.1007/S12532-017-0130-5) · [HiGHS 加权择行](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/simplex/HEkkDualRHS.cpp#L25-L100) · [HiGHS 权重更新](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/simplex/HEkk.cpp#L2056-L2150)

IBM CPLEX 的对偶单纯形文档公开最陡边、单位初始范数的最陡边和 Devex。Gurobi 的 SimplexPricing 公布通用单纯形定价选项，包括最陡边和 Devex。 [IBM CPLEX 对偶定价参数](https://www.ibm.com/docs/en/icos/22.1.1?topic=performance-simplex-parameters) · [Gurobi SimplexPricing](https://docs.gurobi.com/projects/optimizer/en/current/reference/parameters.html#parameter:SimplexPricing)

独立 C++ 通过 1,024 个显式基逆对照、对角免 FTRAN、极端主元和非法输入检查，以及 8 个预算中断前缀。真实单纯形接线通过择行、阶段跟踪和 103 个预算中断前缀。解析夹具在固定两步内实际改变一次离基行，提交两次权重更新，其中一次免 FTRAN，另一次执行交叉项求解。候选和恢复生产版均经 Windows Release 正常编译，各通过全部 21 项 CTest。 [独立组件](test_dual_edge_weights.log) · [集成回归](test-dse-integration.log) · [命令行验证](smoke.json) · [候选 CTest](ctest.log) · [恢复 CTest](restored-ctest.log)

## 公开对照

在 91 个模型上三侧各重复两次，单线程，seed 0，求解 5 秒，进程 35 秒。两侧显式自主冷启动均限 64 步，失败计入 5 秒数值罚时和 35 秒墙钟罚时。546 个原始过程保留，离线复算和在线结果逐字节一致。Harris 和 HiGHS 的非计时历史轨迹相符，候选未改变离基行时原路径相符，达标结果通过共同目标核对。 [冻结计划](plan.json.gz) · [全部原始过程](public/runs.jsonl.gz) · [离线复算](summary-reanalyzed.json)

| 分组 | 有效进程 | 共同质量达标 | 两次均达标模型 | 墙钟 SGM10（秒） | 数值 SGM10（秒） |
| --- | ---: | ---: | ---: | ---: | ---: |
| 第 167 轮 Harris | 182/182 | 8/182 | 4/91 | 32.122703690 | 4.735086396 |
| 对偶最陡边 | 182/182 | 8/182 | 4/91 | 32.122744371 | 4.735089475 |
| HiGHS | 182/182 | 182/182 | 91/91 | 0.092706771 | 0.077083185 |

候选执行 10,528 次加权选择，其中零目标可行化阶段 5,184 次、原目标阶段 5,344 次。5,436 次选择改变离基行，涉及 79 个模型的 158 个过程。权重提交 10,528 次，额外 FTRAN 完成 9,782 次，另有 746 次提交省去这次 FTRAN。权重更新拒绝 0 次，停用计数 22。 [原生账本](summary-reanalyzed.json) · [逐次配对](pair-diagnostics.json)

累计单纯形步数 11,402 → 11,408，全组减少 0 对、相同 178 对、增加 4 对、缺少步数 0 对。实际改变离基行的过程减少 0 对、相同 154 对、增加 4 对、缺少步数 0 对。终止分类变化为 unresolved → iteration_limit 有 2 对。 内核累计耗时 2.016874 → 2.133328 秒，按模型合并重复后的几何耗时比为 1.08295（95% 区间 [1.06656, 1.09988]，91 个模型）。最陡边阶段实付 0.177582 秒，定价累计 0.244110 → 0.230316 秒。 [逐项配对](pair-diagnostics.json) · [全样本工作量](closeout.json)

## 采用判定

两项必须同时成立的改进条件是增加两次均通过原模型共同质量验收的模型数，以及严格降低全套失败罚时墙钟 SGM10。达标模型增加 0 个、流失 0 个，覆盖改进未通过。墙钟 SGM10 为 32.122703690 → 32.122744371 秒，墙钟改进未通过。冻结条件还要求无新质量回退、至少实际改变一次离基行且 HiGHS 全部达标。首批采用门未通过，标准发行和生产 C++ 保持第 167 轮。 [采用条件和发行身份](closeout.json) · [第 167 轮生产发布](../../2026-11-15-dual-row-pricing/evidence/production-deployment.json)

本轮公开数据针对显式自主冷启动单纯形。项目正式的第 162 轮六阶段中，自主齐次内点法与 HiGHS 的质量达标数分别为 91/91 和 91/91，墙钟 SGM10 分别为 0.104597 秒与 0.090800 秒，自主侧慢 15.19%。 后续性能工作聚焦正式齐次内点法的分解与方向联合成本。 [正式六阶段](../../2026-11-15-hsd-scaling-reuse/evidence/official-closeout.json)
