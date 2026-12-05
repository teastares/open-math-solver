# 第 209 轮 已给定基的影子诊断与独立回放

固定 91 个公开模型各运行两次。捕获沿用第 208 轮冻结的 E4D 标准配置，只记录首个完整签名与首个稳定签名。回放在新进程重建已捕获的确切原始行列状态。短预算使用原单代支出，长预算使用捕获后续实际完成的 Newton 工作。候选费用包含准备、给定基重建、共同原模型验收及必要的外层恢复。回放只有签名、原终验和外层验收都通过才可比较。
[测前设计](design.json) · [捕获和回放内核](source/include/solver/detail/ipm_basis_shadow.hpp) · [结构秩组件](source/include/solver/detail/ipm_shadow_rank.hpp) · [标记规范](protocol/shadow_marker.py)

原生重建通过 21 个预算中断前缀，结构秩组件与 29 项候选 CTest 全部通过。
[原生重建](native-reconstruction.log) · [原生结构秩](native-rank.log) · [数值核验](numerical-proof.json)

捕获完成 182 条，完全一致的 E4D 非计时轨迹 182/182。捕获 280 个基状态。回放共有 559 条，迭代和基签名一致 559 条，原质量及外层验收均达标的证书 2 条，其中实付候选费用低于保守剩余 Newton 工作 0 条。
同一捕获的多个回放是可替代的观测，每条差额单列。发布采用和总体 LP 评分仍使用独立的固定公开口径。
[捕获计划](capture-plan.json.gz) · [捕获报告](capture/report.md) · [捕获原件](capture/runs.jsonl.gz) · [回放计划](replay-plan.json.gz) · [回放报告](replay/report.md) · [回放原件](replay/runs.jsonl.gz)

保留首轮构建失败和重试证据。E4D 标准程序、构建图与 157 个正式源已核对恢复，标准 27 项 CTest 全部通过。
[首次构建日志](first-candidate-build.log) · [重试结果](candidate-build-result.json) · [恢复证明](rollback-proof.json) · [归档清单](../manifest.json)
