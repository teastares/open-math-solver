# 第 278 轮 计分前的重建核对

[原方案](design.md)要求确认原剖面和规范化程序映像。正式剖面原样重编 Normal 的[严格原版](build/strict-stock.json)已与正式对象及规范化 PE 一致。新候选使用旧剖面触发[一处严格告警](build/strict-candidate.log)，该次编译未参测。

## 计数与构建

[首轮重训](build/refresh_profiles.py)仅给 Normal 插桩，失去了来自 IPM 的间接调用目标名称。严格核对发现原函数计数也有差异，在生成计分程序前停止。初次训练两臂原始文件保留在仅本机的 `.tools/solver-r278-20261213/training-{stock,candidate}/`，散列见[重链凭据](build/paired-generation.json)。

[重链](build/paired_generate.py)时两臂都加入同一个原算法 IPM 插桩对象和归档。重新[收集](build/paired_capture.py)相同 20 个独立合成题，两套回代记录均复现间接调用目标及其次数。原版目标函数共 267 个计数，和正式剖面相比有[三对计数](build/stock-training-delta.json)发生波动，每对的总数相同。保留各自实测值。候选为 247 个计数。两臂仅刷新映射回代的一个函数，其余 1,469 条记录逐条不变。[匹配训练](build/refresh_matched.py) · [原版](build/paired-training-stock.json) · [候选](build/paired-training-candidate.json) · [构建核对](build/matched-build-proof.json)

## 计分前补充条件

按上述重采计数构建的[匹配原版](build/fresh-stock.json)和正式程序的规范化映像不同。主批分别保留正式版和重训原版，单独报告两者差异。[组合候选](build/fresh-candidate.json)沿用第 276 轮 IPM 对象以及本轮的 Normal 对象。为防止仅从重训原版变慢中受益，除原有条件外，候选对正式程序的端到端比值 95% 区间上限也须不超过 1，才进入反序。新增约束在主批和增量批冻结及运行前登记。既定公开集、质量、预算、失败处理、对 HiGHS 的判定和增量对照不变。
