# solver

Solver 是一个 C++20 优化求解器项目，当前可在 Windows 上用 CPU 求解线性规划（LP）和混合整数线性规划（MILP）。[项目范围与自主实现边界](knowledge/project.md)

## 现在可以用什么

| 求解入口 | 支持范围 |
| --- | --- |
| 默认 `highs` | 读取 MPS、LP 文件，使用 HiGHS 求解 LP 和 MILP。 |
| `--backend ipm` | 自主稀疏内点法求解连续 LP。公开性能对照使用显式齐次配置，复用 HiGHS 预处理、IPX 交叉及 BASICLU 暖基换基。 |
| `--backend pdlp` | 自主 PDHG 求解连续 LP，可选自适应及 Halpern 等模式。 |
| `--backend simplex` | 自主冷启动有界单纯形求解连续 LP，使用 BASICLU，公开 LP 达标覆盖仍有限。 |

自主路径目前为单线程 CPU，文件解析复用 HiGHS。自主 MILP 分支割、GPU 与集群加速仍在规划中。[参数与正确性边界](knowledge/development.md#支持范围与正确性边界)

构建完成后，在仓库根目录可以分别运行一个 LP 和一个 MILP 示例。[Windows 安装与构建](knowledge/development.md#windows-安装与构建)

```powershell
./build/release/solver.exe solve tests/fixtures/lp_min.mps
./build/release/solver.exe solve tests/fixtures/milp_min.lp
```

更多入口和参数见[单个模型求解](knowledge/development.md#单个模型求解)。

## 做到了什么

**最近一次同批公开 LP 对照（2026-11-20）**使用 91 个模型，每组每模型运行两次。双方使用同一台 CPU、单线程、共同精度、5 秒求解预算和 35 秒进程预算。对照版本为 HiGHS 1.15.1。

| 指标 | 当前 C++ 齐次 IPM 路径 | HiGHS |
| --- | ---: | ---: |
| 通过共同质量检查 | 182/182 | 182/182 |
| 端到端耗时（移位几何均值 SGM10） | 0.103368 秒 | 0.090258 秒 |
| 数值求解耗时（SGM10） | 0.088674 秒 | 0.076327 秒 |

当前端到端耗时比 HiGHS 高 **14.53%**，按该指标还需减少自身耗时约 **12.7%** 才能追平。最后一次完整的六阶段发布验证中，双方均为 91/91，端到端差距为 **15.19%**。[最近同批结果](knowledge/experiments/data/2026-11-20-normal-row-gather/evidence/full-lp/report.md) · [六阶段正式结果](knowledge/experiments/data/2026-11-15-hsd-scaling-reuse/evidence/report.md)

- **已进入生产 C++。** 内点法的 KKT 邻接压缩与右端复用，在两批公开 LP 对照中相对前版降低端到端耗时 2.80% 和 1.83%。后续缩放复用相对其前版再降低 1.06% 和 0.70%。冷启动单纯形加入行式定价。[KKT 与右端](knowledge/experiments/data/2026-11-15-compact-kkt-rhs/evidence/report.md) · [缩放复用](knowledge/experiments/data/2026-11-15-hsd-scaling-reuse/evidence/report.md) · [冷启动行式定价](knowledge/experiments/data/2026-11-15-dual-row-pricing/evidence/report.md)
- **显式可选能力。** 小型 Schur 和双侧叶消元已进入正式 C++，默认关闭。[可选配置与验证](knowledge/development.md#统一维护的内点法生产源码)
- **最近实验。** 第 186 轮逐行约化的局部窗口缩短 9.15%，完整 LP 耗时却增加 0.49%，候选已撤回。第 187 轮保留显式分解诊断，记录 1,950 次分解（含 42 次拒绝），尚无新的生产提速。[第 186 轮](knowledge/experiments/data/2026-11-20-normal-row-gather/evidence/report.md) · [第 187 轮](knowledge/experiments/data/2026-11-20-normal-factor-observation/evidence/analysis.md)

完整进展按日期和轮次查阅。[逐轮实验索引](knowledge/experiments/readme.md)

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
