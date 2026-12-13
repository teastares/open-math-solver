# 第 269 轮 保持旧选择的零步观测

观察构建在第 269 轮双头候选上只将编译期改选布尔值从真改为假。对固定 91 个公开 LP 各重放一次，使用第 268 轮候选的同一模型、选项和绝对时间预算。原质量门 91/91，独立复算只从真实 V117 暖基事件剥去四个新增字段后，91/91 的完整非计时轨迹相同。计时仍是独立固定评分，观测保留旧行为。[构建](build.json) · [逐题统计](summary.json) · [独立复算](replay-proof.json)

10 题进入辅助阶段，原逻辑收到 79 个精确的零步并列。观察按旧选择重现了 8 个已知失败的旧主元和旧状态。8 个均存在满足同个零比值的更大主元，幅度比分布约 1.20e15 至 1.23e22。第 268 轮的失败共两次重复，观测只核对一次完整模型样本。既有比值公式会将容差内的负余量截为零，记录的并列依据原计算式。[观察源码](observe.py) · [再验源码](recheck.py)

观测冻结计划和完整运行原件仅本机保存在 `knowledge/experiments/data/2026-12-05-warm-phase-one-zero-pivot/evidence/observation/plan.json` 和 `knowledge/experiments/data/2026-12-05-warm-phase-one-zero-pivot/evidence/observation/runs.jsonl.gz`。运行和复核回执记录对应散列。
