# 第185轮Normal整阶段观察

固定R184原baseline的91模型repetition=0，只替换观察程序。请求、质量、5秒/35秒预算和四份历史完整公共/私有非计时合同不变。无同期HiGHS竞赛，无速度采用门或净收益声明。

记录91条，质量通过91，sidecar有效91；四历史非计时一致{'r184': 91, 'r182': 91, 'r179': 91, 'r180': 91}，问题0项。

whole是Normal回代worker的包含窗口，含内部检查、存储探针和临时对象销毁，不包含solve wrapper/profile外层；其余六个整阶段互斥。显式close与正常/异常析构退出分别保留，不因最终LP最优假定此前没有失败。只在整阶段边界读钟，禁止每列或每项时钟。

原始257次校准仅描述该批次读钟分布，不扣校准，也不把观测窗口当纯运算、完整误差界或未来净收益。process wall含仪表、校准和输出，outer wall另含runner散列与解码。

测前固定研究门：同批完整91模型，假设观测primal_reduce窗口完全免费，墙钟SGM10乐观投影改善至少1%才继续研究该方向。dual_init+primal_reduce只作更乐观的并列背景，绝不替换主门或择优。

primal_reduce全免费投影：墙钟SGM10改善3.939082%，数值改善4.711276%；固定研究门达到。dual_init+reduce并列投影墙钟改善4.217466%。这些是假设投影，不能写成实测提速。

默认C80独立保全且无hooks，观察程序为EXCLUDE目标。独占sidecar保留全部失败，不重跑择优。

[冻结计划](plan.json.gz) · [原始记录](observation/runs.jsonl.gz) · [逐模型诊断](observation/summary.json)
