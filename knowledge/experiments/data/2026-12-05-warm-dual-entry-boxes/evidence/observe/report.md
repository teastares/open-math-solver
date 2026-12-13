# 第 267 轮 真实首验覆盖

独立观测构建按固定输入重放 91 题各一次，均通过共同质量验收，91 份完整非计时结果逐题与第 264 轮同一重复的正式原版相同。诊断代码只沿暖基首验完整扫描累积原容差下的逐列分类，单独剥离诊断行后执行原验证。该构建用于覆盖核对。[逐题记录](summary.json) · [独立复算](replay-proof.json) · [诊断构建](build.json)

14 次走到首次非基对偶检查，其中 10 次对偶不合格，4 次继续原路线。10 个不合格基中 7 个有至少一个可翻双有限变量，仅 1 个无其他违例。全组共 351 项超过原容差，84 项为双有限活动侧，267 项为单边活动侧。9 个仍被阻挡的基，即使翻掉所有可翻列，最严重对偶比率仍与原来相同。一题可以同时消掉全部 10 项错误端点，其后原始可行性和接管仍需候选验算。[观测器](box_observer.hpp) · [复算源码](observe.py)

仅本机的完整观测原件和固定计划位于 `knowledge/experiments/data/2026-12-05-warm-dual-entry-boxes/evidence/observe/runs.jsonl.gz` 和 `knowledge/experiments/data/2026-12-05-warm-dual-entry-boxes/evidence/observe/plan.json`，原始捕获、分析回执及样本 SHA 见独立复算证明。
