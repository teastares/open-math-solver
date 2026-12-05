# solver

Solver 是一个 C++20 优化求解器，已在 Windows CPU 上验证。默认用 HiGHS 求解 LP 和 MILP，自有 C++ 求解路径目前覆盖连续 LP。[支持范围与运行命令](#现在可以用什么)

| 你想了解的事 | 当前进展 |
| --- | --- |
| 单线程公开 LP 离 HiGHS 还有多远 | 固定 91 题，各跑两次，双方均 **182/182** 达标。正式 C++ 内点法端到端用时 **98.042 毫秒**，HiGHS 1.15.1 为 **90.952 毫秒**，差 **7.80%**。[第 265 轮公开对照](#做到了什么) |
| 最近有什么优化可以直接用 | 第 230 轮在 C++ 原模型验算中复用已完成的有限值检查。相对各批前版，整题快 **1.51%** 和 **1.47%**，两批均保持相同的非计时结果。[正式优化及其效果](#production-updates) |
| 最近试了什么 | 第 265 轮单线程 DSYRK 候选。固定单线程公开 LP 三组均 182/182 达标。候选整题点估计快 0.30%，配对区间包含持平，结项未采用。[第 265 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r265) |

[按日期查看完整实验记录](#逐轮进展) · [核对 Git 版本能看到哪些记录](knowledge/experiments/readme.md#版本可见范围) · [复现公开对照](knowledge/development.md#公开-lp-对照配置)

## 现在可以用什么

| 求解入口 | 求解范围 | 当前能力 |
| --- | --- | --- |
| 默认 `highs` | LP、MILP | 使用 HiGHS 求解。 |
| `--backend ipm` | 连续 LP | C++ 稀疏内点法。普通调用使用 Mehrotra 和 QDLDL。公开 LP 对照显式启用齐次内点法和 CHOLMOD AAT。[参测命令](knowledge/development.md#公开-lp-对照配置) |
| `--backend pdlp` | 连续 LP | 自主 PDHG，默认使用自适应模式，可选 Halpern 等模式。 |
| `--backend simplex` | 连续 LP | 自主冷启动有界单纯形，使用 BASICLU 换基，公开 LP 达标覆盖仍有限。 |

命令行读取未压缩的 MPS、LP 文件，可用 `--output` 保存 JSON 报告。各后端复用 HiGHS 文件解析，自主求解路径当前使用单线程 CPU。自主 MILP 分支割、GPU 和集群加速仍处于规划阶段。[参数与正确性边界](knowledge/development.md#支持范围与正确性边界)

构建完成后，在仓库根目录可运行默认 LP、自主内点法 LP 和默认 MILP 示例。[Windows 安装与构建](knowledge/development.md#windows-安装与构建)

```powershell
./build/release/solver.exe solve tests/fixtures/lp_min.mps
./build/release/solver.exe solve tests/fixtures/lp_min.lp --backend ipm --time-limit 5
./build/release/solver.exe solve tests/fixtures/milp_min.lp
```

复现公开 LP 成绩时，请使用完整参测参数。也可单独运行 PDHG、单纯形或选择报告输出。[公开 LP 参测配置](knowledge/development.md#公开-lp-对照配置) · [各后端命令](knowledge/development.md#单个模型求解)

## 做到了什么

第 265 轮在同一台 CPU 上单线程运行 91 个固定公开 LP，每组每题两次。正式 C++、HiGHS 和 DSYRK 候选合计 546 次，使用同一质量标准、5 秒求解预算和 35 秒进程时限。用移位几何均值（SGM10）汇总用时。[基准输入](benchmarks/readme.md) · 冻结计划（仅本机，`knowledge/experiments/data/2026-12-05-dsyrk-beta-zero/evidence/public/plan.json`） · [完整公开结果](knowledge/experiments/data/2026-12-05-dsyrk-beta-zero/evidence/public/report.md)

| 指标 | C++ 齐次内点法（正式构建） | DSYRK 清零候选 | HiGHS 1.15.1 |
| --- | ---: | ---: | ---: |
| 通过同一质量检查（91 题，各两次） | 182/182 | 182/182 | 182/182 |
| 端到端耗时（SGM10） | 98.042 毫秒 | 97.750 毫秒 | 90.952 毫秒 |
| 数值求解与验算耗时（SGM10） | 83.190 毫秒 | 82.734 毫秒 | 76.664 毫秒 |

原生暖态累计快 2.19% 和 2.05%。固定单线程公开 LP 三组均 182/182 达标。候选整题点估计快 0.30%，配对区间包含持平，结项未采用。[阶段与整题复盘](knowledge/experiments/data/2026-12-05-dsyrk-beta-zero/evidence/postmortem.md)

按本批成绩，正式版需缩短约 7.23% 的端到端耗时才可追平。同一个正式程序在第 264 轮较同批 HiGHS 慢 7.26%，第 261 轮慢 7.77%，第 258 轮慢 6.28%。各差距使用各批自身的 HiGHS 成绩。[第 264 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r264) · [第 261 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r261) · [第 258 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r258)

参测入口显式启用 C++ 齐次内点法和 CHOLMOD AAT，并使用 HiGHS 预处理、IPX 交叉和 BASICLU 暖基换基。表中端到端耗时计入整个子进程，数值耗时计入求解与验算。[可直接运行的参测配置](knowledge/development.md#公开-lp-对照配置)

### 四核公开 LP 探索

第 263 轮在同一台机器上为三组各限定四个物理核心，沿用同样的 91 题、重复次数、精度和时间预算。正式 C++ 仍使用单线程内点法，隔离候选将宽前沿分解的一部分并行到四核，HiGHS 设置为四线程。四核公开 LP 三组各 182/182。端到端候选 93.682、正式版 97.708、HiGHS 91.204 毫秒，候选比正式版快 4.12%，比 HiGHS 慢 2.72%。两项配对区间都包含持平。四核候选处于实验阶段。[四核公开报告](knowledge/experiments/data/2026-12-05-potrf-front-output-tiles/evidence/public-cpu4/report.md)

<a name="production-updates"></a>

## 已进入正式 C++ 的更新

表中提速均为相应功能相对同批前版的实测。两项紧凑 Newton 改进用于齐次内点法。

| 功能 | 实测效果与适用范围 |
| --- | --- |
| 复用原模型已查有限值的宽精度 CSC 累加 | 两批整题分别快 1.51% 和 1.47%，验算累计分别下降 36.06% 和 35.74%。两批各 182/182 非计时轨迹一致，正式版采用同一参测程序。[第 230 轮](knowledge/experiments/2026-12-04-自主LP迭代记录.md#r230) · [正式采用](knowledge/experiments/data/2026-12-04-bounded-lp-verification/evidence/production-adoption/manifest.json) |
| Clang IR PGO | 用 20 个独立合成 LP 的执行计数优化 13 个原生对象。正序和反序端到端较前版快 2.69% 和 1.83%，正式版与参测程序逐字一致。[第 228 轮](knowledge/experiments/2026-12-04-自主LP迭代记录.md#r228) · [发布核验](knowledge/experiments/data/2026-12-04-solver-ir-pgo/evidence/production-adoption/manifest.json) |
| 外层接管已通过首验的紧凑 Newton 方向 | 首批和反序端到端分别快 0.81% 和 1.18%，均相对各批旧版，各 182 条非计时轨迹一致。第 215 轮复现并发布同一个参测程序。[第 215 轮](knowledge/experiments/2026-12-04-自主LP迭代记录.md#r215) |
| 齐次 Newton 首验通过后直接交付方向 | 首批与反序相对同批旧标准端到端快 2.42% 和 2.36%，数值耗时下降 3.34% 和 2.83%。两批各 182 条非计时轨迹一致。[第 207 轮](knowledge/experiments/2026-12-04-自主LP迭代记录.md#r207) |
| 内点法复用矩形 AAT 结构并跳过无效前缀 | 通过第 136 轮完整 500 次发布验证，最终公开 LP 双方各 91/91。后续双精度专用装配在第 137 轮独立发行对照中端到端快 0.26%。[第 136 轮](knowledge/experiments/2026-11-15-自主LP迭代记录.md#r136) · [第 137 轮](knowledge/experiments/2026-11-15-自主LP迭代记录.md#r137) |
| 内点法压缩 KKT 行邻接并复用右端 | 两批公开 LP 相对该轮前版端到端快 2.80% 和 1.83%。[第 160 轮](knowledge/experiments/2026-11-15-自主LP迭代记录.md#r160) |
| 内点法复用同一迭代点的缩放量 | 两批公开 LP 相对该轮前版端到端快 1.06% 和 0.70%。各轮百分比对应各自的对照版本。[第 162 轮](knowledge/experiments/2026-11-15-自主LP迭代记录.md#r162) |
| 冷启动单纯形增加行式定价 | 反序对照中的定价耗时从 0.931 秒降至 0.243 秒，公开 LP 达标覆盖仍为 4/91。[第 167 轮](knowledge/experiments/2026-11-15-自主LP迭代记录.md#r167) |
| 小型 Schur、双侧叶消元和 AAT 观察 | 小型 Schur 与叶消元有正式选项，默认关闭。小型 Schur 只在 AAT 分析触发结构预算回退后尝试。AAT 观察由独立构建目标提供。[生产入口与验证](knowledge/development.md#统一维护的内点法生产源码) |

## 最新实验

| 轮次 | 实测与结论 |
| --- | --- |
| 第 265 轮（整题对照未采用） | 固定单线程公开 LP 三组均 182/182 达标。候选整题点估计快 0.30%，配对区间包含持平，结项未采用。[第 265 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r265) |
| 第 264 轮（整题对照未采用） | 补验版固定单线程公开 LP 三组各 182/182 达标。候选比同批正式版慢 0.91%，配对区间包含持平，本轮未采用。[第 264 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r264) |
| 第 263 轮（四核探索结项） | 四核正反两批暖分解快 17.65% 和 15.74%，公开整题点估计快 4.12%。[第 263 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r263) |
| 第 262 轮（阶段对照未采用） | 两批各 91/91 对一致，因子外回代分别慢 3.51% 和 1.26%。消元树结构复算另覆盖 90 份实际布局。[第 262 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r262) |
| 第 261 轮（整题对照未采用） | 无观察原生预求解正反两批快 2.06% 和 2.02%。三组各 182/182，候选整题点估计快 0.24%，配对区间包含持平。[第 261 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r261) |
| 第 260 轮（阶段对照未采用） | 同一有限非零端点在 8.29% 的活动界更新中可复用。两批均 91/91 对一致，原生预求解慢 5.33% 和 4.90%。[第 260 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r260) |
| 第 259 轮（原生回放未采用） | 两批各 236 份矩形、13 份故障逐位一致。暖完整回放快 0.09% 和 0.45%，配对区间包含持平。[第 259 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r259) |
| 第 258 轮（整题对照未采用） | 236 份矩形和 13 份故障逐位一致。冷、暖完整回放快 2.47% 和 0.55%，整题候选点估计慢 0.03%。[第 258 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r258) |
| 第 257 轮（整题对照未采用） | 预求解哈希准备与混合累计快 39.87%。整题三组各 182/182，点估计快 0.05%，配对区间含持平。[第 257 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r257) |
| 第 256 轮（阶段对照未采用） | 两批各 91/91 配对通过。构造与回代合计首批快 0.68%，反序慢 1.09%，区间均包含持平。[第 256 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r256) |
| 第 255 轮（原生回放未采用） | 727 个实际正交化步骤逐位一致，完整回放慢 6.64%。[第 255 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r255) |
| 第 254 轮（整题对照未采用） | 三组各 182/182。FGMRES 候选端到端点估计快 2.91%，仍比 HiGHS 慢 3.50%，配对区间包含持平。[第 254 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r254) |
| 第 253 轮（观察未采用） | 91 题完整非计时一致，2,021 次评估中可严格省略 11 次对偶验算。最宽情景整题投影快 0.19%。[第 253 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r253) |
| 第 252 轮（原生回放未采用） | 236/236 矩形和 13/13 故障恢复通过。冷分解、检查及三路回代慢 2.57%，暖点估计快 0.51%，区间跨过持平。[第 252 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r252) |
| 第 251 轮（观察未采用） | 91 题、3,678 个方向的区间均覆盖原宽精度缺陷。整题投影至多快 0.38%，在正式评分之外。[第 251 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r251) |
| 第 250 轮（原生回放未采用） | 三种宽精度候选逐位验收通过。最快四路 AVX2 方案用时为原严格 x87 的 6.87 倍。[第 250 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r250) |
| 第 249 轮（原生回放未采用） | 236/236 矩形及 13/13 故障恢复通过，完整因子与原右端解逐位一致。冷分解慢 6.25%，热分解慢 7.37%。[第 249 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r249) |
| 第 248 轮（未采用） | 三组各 182/182，候选 182 对完整非计时轨迹一致。端到端点估计快 0.25%，配对区间包含持平。[第 248 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r248) |
| 第 247 轮（未采用） | 三组各 182/182 达标。二次试步使总分解由 3,944 降至 3,788，缩放精化增加 338 次，候选端到端慢 22.92%。[第 247 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r247) |
| 第 246 轮（结构预筛结项） | 90/90 冻结结构复现。后代更新截去两端空列最多省 0.48% 内积项，最窄的 32 列压缩 tile 工作量代理仍为原超节点 1.83 倍。[第 246 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r246) |
| 第 245 轮（原生回放未采用） | BaSpaCho 235/236，故障恢复 13/13。同显式 Gram 的暖阶段比 CHOLMOD 慢 42.40%，数值和费用均未通过推进门。[第 245 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r245) |
| 第 244 轮（原生回放未采用） | 三路均通过 236/236 数值样本和 13/13 故障恢复。FactorHiGHS 的完整暖阶段比同矩阵的显式 CHOLMOD 慢 116.35%，因此止于原生回放。[第 244 轮](knowledge/experiments/2026-12-04-自主LP迭代记录.md#r244) |
| 第 243 轮（原生回放未采用） | 236 份实际矩形的因子和三路解均逐位一致。显式路径完整暖窗口点估计慢 0.18%，对称分解节省大致抵消 Gram 更新。[第 243 轮](knowledge/experiments/2026-12-04-自主LP迭代记录.md#r243) |
| 第 242 轮（原生回放未采用） | 236/236 矩形和 13/13 故障恢复通过。全量暖分解、检查及回代合计慢 11.63%，实际启用的 16 个模型均慢。[第 242 轮](knowledge/experiments/2026-12-04-自主LP迭代记录.md#r242) |
| 第 241 轮（未采用） | 三组各 182/182。候选点估计快 0.99%，区间包含持平。73 题跳过启动分解，总分解由 3,944 增至 4,582。[第 241 轮](knowledge/experiments/2026-12-04-自主LP迭代记录.md#r241) |
| 第 240 轮（未采用） | 三组各 182/182。候选端到端点估计快 1.11%（95.569 毫秒），配对区间跨过持平线。分解由 3,944 增至 4,620。[第 240 轮](knowledge/experiments/2026-12-04-自主LP迭代记录.md#r240) |
| 第 239 轮（原生回放未采用） | 90/90 符号分析通过，面板工作量代理下降 7.26%。实际数值回放 235/236 达标，共同达标样本的热分解与三路回代合计慢 20.23%。[第 239 轮](knowledge/experiments/2026-12-04-自主LP迭代记录.md#r239) |

[更多轮次的结果与取舍](knowledge/experiments/readme.md)

## 逐轮进展

[最新登记第 265 轮（已结项）](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r265) · [最新结项第 265 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r265)

11 月 1 日后的记录按日期列出，每轮都可查结果、采用结论和证据。[生产 C++ 同步记录](knowledge/experiments/2026-11-01-实验改动同步生产.md) · [完整实验索引](knowledge/experiments/readme.md)

- [12 月 5 日，第 245–265 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md) · [单线程公开对照](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r265) · [四核探索对照](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r263)
- [12 月 4 日，第 203–244 轮](knowledge/experiments/2026-12-04-自主LP迭代记录.md) · [当前正式版六阶段资格](knowledge/experiments/data/2026-12-04-bounded-lp-verification/evidence/release/official/results/closeout.json)
- [12 月 3 日，第 188–202 轮](knowledge/experiments/2026-12-03-自主LP迭代记录.md)
- [11 月 20 日，第 176–187 轮](knowledge/experiments/2026-11-20-自主LP迭代记录.md)
- [11 月 15 日，第 130–175 轮](knowledge/experiments/2026-11-15-自主LP迭代记录.md)
- [11 月 14 日，第 128–129 轮](knowledge/experiments/2026-11-14-自主LP迭代记录.md)
- [截至 11 月 1 日，第 1–127 轮](knowledge/experiments/2026-10-12-Halpern与稀疏内点法迭代.md)

日期页和变更日志可用相同的轮次锚点互查。若只看到 11 月 1 日，或打不开日期页引用的附件，可按提交号核对可见范围。[版本可见范围](knowledge/experiments/readme.md#版本可见范围) · [单轮交付清单](knowledge/governance.md#单轮交付清单)

## 文档索引

| 主题 | 权威来源或目录索引 |
| --- | --- |
| Agent 协作规则与自动加载入口 | [AGENTS.md](AGENTS.md) |
| 项目目标、现状与运行入口 | [项目概况](knowledge/project.md) |
| 安装、构建、运行与当前能力边界 | [开发与运行说明](knowledge/development.md) |
| 信息归属与维护方式 | [知识治理规范](knowledge/governance.md) |
| 设计原则与参考来源 | [设计原则](knowledge/design-principles.md) |
| 设计决策 | [决策索引](knowledge/decisions/readme.md) |
| 实验与评估 | [实验索引](knowledge/experiments/readme.md) |
| 公开 LP 输入与版本锁 | [基准输入索引](benchmarks/readme.md) |
| 变更记录与写入格式 | [变更记录索引](changelog/readme.md) |
