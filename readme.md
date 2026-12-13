# solver

Solver 是用 C++20 实现的优化求解器。当前可在 Windows CPU 运行。默认用 HiGHS 处理 LP 和 MILP，也可显式选择自主 C++ 内点法、PDHG 或有界单纯形求解连续 LP。[可用入口与命令](#现在可以用什么)

| 当前进展 | 最近核验结果 |
| --- | --- |
| **固定公开 LP 与 HiGHS 的差距** | 第 278 轮末批双方均为 **91/91**。正式 C++ 端到端 89.827 毫秒，HiGHS 91.011 毫秒，整体快 **1.30%**，逐题快 **11/91**。[指标与适用范围](#做到了什么) |
| **最新采用的生产优化** | 提前验算 FGMRES 方向、合并首验遍历、复用正规方程回代的窄化结果。两批比第 230 轮正式版快 **9.51%** 和 **8.61%**。[正式 C++ 更新](#production-updates) |
| **最新结项的实验** | 第 278 轮单独测量回代改动，364 次运行均达标，端到端快 **1.54%**。两次重建各通过 27 项 CTest，正式程序与参测件逐字节一致。[增量报告](knowledge/experiments/data/2026-12-13-normal-narrow-check/evidence/increment/report.md) · [正式采用](knowledge/experiments/data/2026-12-13-normal-narrow-check/evidence/production-adoption/manifest.json) |

**记录在哪里。** 本次同步的版本覆盖第 1–278 轮，均已结项，包含 11 月 1 日后的七份日期页及直接引用的结项报告、成绩数据和小型附件。标注「仅本机」的原始证据与执行目录保存在本地工作区。[按日期找每轮实验](#逐轮进展) · [核对你打开的版本](knowledge/experiments/readme.md#版本可见范围)

## 现在可以用什么

| 求解入口 | 求解范围 | 当前能力 |
| --- | --- | --- |
| 默认 `highs` | LP、MILP | 使用 HiGHS 求解。 |
| `--backend ipm` | 连续 LP | C++ 稀疏内点法。普通调用使用 Mehrotra 和 QDLDL。可选 HiGHS 预处理和 IPX 交叉后的自主暖基清理，普通调用默认关闭。[公开 LP 参测配置](knowledge/development.md#公开-lp-对照配置) |
| `--backend pdlp` | 连续 LP | 自主 PDHG，默认使用自适应模式，可选 Halpern 等模式。 |
| `--backend simplex` | 连续 LP | 自主冷启动有界单纯形，使用 BASICLU 换基。第 167 轮在 64 步限制下达标 4/91。[当时的评测](knowledge/experiments/2026-11-15-自主LP迭代记录.md#r167) |

各后端通过 HiGHS 读取未压缩的 MPS、LP 文件，可用 `--output` 保存含求解状态、目标值和验算结果的 JSON 报告。三个自主后端当前使用单线程 CPU。自主 MILP 分支割、GPU、集群和专用芯片属于研发路线。[参数与正确性边界](knowledge/development.md#支持范围与正确性边界) · [项目路线](knowledge/project.md)

构建完成后，在仓库根目录可运行默认 LP、自主内点法 LP 和默认 MILP 示例。[Windows 安装与构建](knowledge/development.md#windows-安装与构建)

```powershell
./build/release/solver.exe solve tests/fixtures/lp_min.mps
./build/release/solver.exe solve tests/fixtures/lp_min.lp --backend ipm --time-limit 5
./build/release/solver.exe solve tests/fixtures/milp_min.lp
```

复现公开 LP 成绩时，请使用完整参测参数。也可单独运行 PDHG、单纯形或选择报告输出。[公开 LP 参测配置](knowledge/development.md#公开-lp-对照配置) · [各后端命令](knowledge/development.md#单个模型求解)

## 做到了什么

### 第 278 轮正式版达到固定公开 LP 目标

按项目原有的六阶段、500 次验证协议，最终一批在同一台 CPU 上单线程求解 91 个固定 Netlib LP，每题各一次。双方使用同一原模型质量标准和预算，均无计罚。表中时间单位为毫秒。SGM10 是将每次耗时加 10 秒后取几何均值再减 10 秒。

| 最终对照 | 第 278 轮正式 C++ 齐次内点法 | HiGHS 1.15.1 |
| --- | ---: | ---: |
| 达标题数 | 91/91 | 91/91 |
| 端到端 SGM10 | **89.827** | 91.011 |
| 求解与验算 SGM10 | **74.106** | 75.861 |
| 端到端中位数 | 28.708 | **17.873** |
| 逐题端到端更快 | 11 | **80** |

**整体快 1.30%，收益集中在少数耗时长的题上。** 达到既定的达标率和端到端耗时目标。HiGHS 在多数题上仍更快，其他题库、多线程和 GPU 的效果待验证。前置阶段 6 次未达标已保留。[六阶段判定](knowledge/experiments/data/2026-12-13-normal-narrow-check/evidence/release/official/results/closeout.json) · [逐题复核](knowledge/experiments/data/2026-12-13-normal-narrow-check/evidence/release/official/verification.json) · [采用与局限](knowledge/experiments/data/2026-12-13-normal-narrow-check/evidence/postmortem.md)

### 采用前的两批四组对照

第 278 轮在同一台 CPU 上单线程运行 91 个固定公开 LP，各组每题两次，首批与反序各 728 次。四组使用相同原模型质量标准、5 秒求解预算和 35 秒进程时限。耗时以 10 秒移位计算几何均值（SGM10），表中单位为毫秒。[基准输入](benchmarks/readme.md) · [首批报告](knowledge/experiments/data/2026-12-13-normal-narrow-check/evidence/public/report.md) · [第 278 轮记录](knowledge/experiments/2026-12-13-自主LP迭代记录.md#r278)

| 指标 | 第 230 轮正式版 | 匹配重训原版 | 第 278 轮组合候选（现正式版） | HiGHS 1.15.1 |
| --- | ---: | ---: | ---: | ---: |
| 首批达标 | 182/182 | 182/182 | 182/182 | 182/182 |
| 首批端到端 | 98.748 | 97.357 | 89.358 | 91.040 |
| 首批求解与验算 | 81.852 | 82.064 | 74.098 | 76.461 |
| 反序达标 | 182/182 | 182/182 | 182/182 | 182/182 |
| 反序端到端 | 97.834 | 97.650 | 89.411 | 91.181 |
| 反序求解与验算 | 82.593 | 82.325 | 74.120 | 76.538 |

**第 278 轮组合候选端到端比 HiGHS 快 1.85% 和 1.94%。** 两批与 HiGHS 的时间比 95% 区间分别为 [0.805123, 1.454588] 和 [0.804366, 1.449704]，仍包含持平。同期第 230 轮正式版慢 8.47% 和 7.30%。组合候选相对两种原版均通过两批复验，六阶段末批已达到固定目标。[反序报告](knowledge/experiments/data/2026-12-13-normal-narrow-check/evidence/public-confirmation/report.md) · [重训差异](knowledge/experiments/data/2026-12-13-normal-narrow-check/evidence/controls.md)

在独立增量对照中，第 276 与 278 轮组合程序的 182 对非计时结果一致，端到端由 91.419 降至 90.015 毫秒，快 1.54%。[增量报告](knowledge/experiments/data/2026-12-13-normal-narrow-check/evidence/increment/report.md)

第 230 和第 278 轮参测的生产配置都启用 PGO，显式选择齐次内点法和 CHOLMOD AAT，并复用 HiGHS 预处理、IPX 交叉和 BASICLU 暖基换基。普通 CMake 构建默认关闭 PGO。端到端耗时计入整个子进程，数值耗时计入求解与验算。[参测参数与冻结计划位置](knowledge/development.md#公开-lp-对照配置)

### 四核公开 LP 探索

第 263 轮在同一台机器上为三组各限定四个物理核心，沿用同样的 91 题、重复次数、精度和时间预算。正式 C++ 仍使用单线程内点法，隔离候选将宽前沿分解的一部分并行到四核，HiGHS 设置为四线程。四核公开 LP 三组各 182/182。端到端候选 93.682、正式版 97.708、HiGHS 91.204 毫秒，候选比正式版快 4.12%，比 HiGHS 慢 2.72%。两项配对区间都包含持平。四核候选处于实验阶段。[四核公开报告](knowledge/experiments/data/2026-12-05-potrf-front-output-tiles/evidence/public-cpu4/report.md)

<a name="production-updates"></a>

## 已进入正式 C++ 的更新

表中提速均为相应功能相对同批前版的实测。紧凑 Newton 改进用于齐次内点法。

| 功能 | 实测效果与适用范围 |
| --- | --- |
| 复用 FGMRES 旋转预测真验时机，合并首验并复用回代窄化结果 | 第 278 轮在两批中相对第 230 轮正式版快 9.51% 和 8.61%。其中回代改动的独立增量为 1.54%。保留原五块验收与预算检查。[方向求解](include/solver/detail/ipm_coupled.hpp) · [正规方程](src/normal_cholesky.cpp) · [证据](knowledge/experiments/data/2026-12-13-normal-narrow-check/evidence/postmortem.md) |
| 复用原模型已查有限值的宽精度 CSC 累加 | 两批整题分别快 1.51% 和 1.47%，验算累计分别下降 36.06% 和 35.74%。两批各 182/182 非计时轨迹一致，正式版采用同一参测程序。[第 230 轮](knowledge/experiments/2026-12-04-自主LP迭代记录.md#r230) · [正式采用](knowledge/experiments/data/2026-12-04-bounded-lp-verification/evidence/production-adoption/manifest.json) |
| Clang IR PGO | 用 20 个独立合成 LP 的执行计数优化 13 个原生对象。正序和反序端到端较前版快 2.69% 和 1.83%，正式版与参测程序逐字一致。[第 228 轮](knowledge/experiments/2026-12-04-自主LP迭代记录.md#r228) · [发布核验](knowledge/experiments/data/2026-12-04-solver-ir-pgo/evidence/production-adoption/manifest.json) |
| 外层接管已通过首验的紧凑 Newton 方向 | 首批和反序端到端分别快 0.81% 和 1.18%，均相对各批旧版，各 182 条非计时轨迹一致。第 215 轮复现并发布同一个参测程序。[第 215 轮](knowledge/experiments/2026-12-04-自主LP迭代记录.md#r215) |
| 齐次 Newton 首验通过后直接交付方向 | 首批与反序相对同批旧标准端到端快 2.42% 和 2.36%，数值耗时下降 3.34% 和 2.83%。两批各 182 条非计时轨迹一致。[第 207 轮](knowledge/experiments/2026-12-04-自主LP迭代记录.md#r207) |
| 内点法复用矩形 AAT 结构并跳过无效前缀 | 通过第 136 轮完整 500 次发布验证，最终公开 LP 双方各 91/91。后续双精度专用装配在第 137 轮独立发行对照中端到端快 0.26%。[第 136 轮](knowledge/experiments/2026-11-15-自主LP迭代记录.md#r136) · [第 137 轮](knowledge/experiments/2026-11-15-自主LP迭代记录.md#r137) |
| 内点法压缩 KKT 行邻接并复用右端 | 两批公开 LP 相对该轮前版端到端快 2.80% 和 1.83%。[第 160 轮](knowledge/experiments/2026-11-15-自主LP迭代记录.md#r160) |
| 内点法复用同一迭代点的缩放量 | 两批公开 LP 相对该轮前版端到端快 1.06% 和 0.70%。各轮百分比对应各自的对照版本。[第 162 轮](knowledge/experiments/2026-11-15-自主LP迭代记录.md#r162) |
| 冷启动单纯形增加行式定价 | 反序对照中的定价耗时从 0.931 秒降至 0.243 秒，公开 LP 达标覆盖仍为 4/91。[第 167 轮](knowledge/experiments/2026-11-15-自主LP迭代记录.md#r167) |
| 小型 Schur、双侧叶消元和 AAT 观察 | 小型 Schur 与叶消元有正式选项，默认关闭。小型 Schur 只在 AAT 分析触发结构预算回退后尝试。AAT 观察由独立构建目标提供。[生产入口与验证](knowledge/development.md#统一维护的内点法生产源码) |

## 最近三轮的结果

| 轮次 | 改动与效果 | 状态 |
| --- | --- | --- |
| [第 278 轮](knowledge/experiments/2026-12-13-自主LP迭代记录.md#r278) | 复用回代窄化结果，随第 275–276 轮组合一同通过两批对照、六阶段和生产验证。 | 已采用 |
| [第 277 轮](knowledge/experiments/2026-12-13-自主LP迭代记录.md#r277) | 六阶段计时，182 次与上轮组合候选非计时结果一致，确认两项主要回代成本。 | 仅诊断 |
| [第 276 轮](knowledge/experiments/2026-12-13-自主LP迭代记录.md#r276) | 合并首验中的乘积检查与残差归约。组合候选快 6.46%，单独新增改动快 0.23%，两项均未排除持平。 | 未采用 |

## 逐轮进展

[最新登记第 278 轮（已结项）](knowledge/experiments/2026-12-13-自主LP迭代记录.md#r278) · [最新结项第 278 轮](knowledge/experiments/2026-12-13-自主LP迭代记录.md#r278)

11 月 1 日后的记录按日期列出，每轮都可查结果、采用结论和证据。[生产 C++ 同步记录](knowledge/experiments/2026-11-01-实验改动同步生产.md) · [完整实验索引](knowledge/experiments/readme.md)

- [12 月 13 日，第 273–278 轮](knowledge/experiments/2026-12-13-自主LP迭代记录.md) · [KKT 对称二幂均衡](knowledge/experiments/data/2026-12-13-kkt-radix-equilibration/evidence/postmortem.md) · [首验残差与四批耗时复盘](knowledge/experiments/data/2026-12-13-hsd-deferred-initial-residual/evidence/postmortem.md) · [FGMRES 提前真验](knowledge/experiments/data/2026-12-13-fgmres-infinity-trigger/evidence/postmortem.md) · [首验合并与阶段复盘](knowledge/experiments/data/2026-12-13-hsd-fused-initial-check/evidence/strategy.md) · [回代六阶段](knowledge/experiments/data/2026-12-13-normal-recovery-cost/evidence/report.md) · [正式版与 HiGHS 最终对照](knowledge/experiments/data/2026-12-13-normal-narrow-check/evidence/postmortem.md)
- [12 月 5 日，第 245–272 轮](knowledge/experiments/2026-12-05-自主LP迭代记录.md) · [单线程公开对照](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r269) · [阶段复盘](knowledge/experiments/data/2026-12-05-cold-simplex-basis-recovery/evidence/strategy.md) · [四核探索对照](knowledge/experiments/2026-12-05-自主LP迭代记录.md#r263)
- [12 月 4 日，第 203–244 轮](knowledge/experiments/2026-12-04-自主LP迭代记录.md) · [第 230 轮六阶段资格](knowledge/experiments/data/2026-12-04-bounded-lp-verification/evidence/release/official/results/closeout.json)
- [12 月 3 日，第 188–202 轮](knowledge/experiments/2026-12-03-自主LP迭代记录.md)
- [11 月 20 日，第 176–187 轮](knowledge/experiments/2026-11-20-自主LP迭代记录.md)
- [11 月 15 日，第 130–175 轮](knowledge/experiments/2026-11-15-自主LP迭代记录.md)
- [11 月 14 日，第 128–129 轮](knowledge/experiments/2026-11-14-自主LP迭代记录.md)
- [截至 11 月 1 日，第 1–127 轮](knowledge/experiments/2026-10-12-Halpern与稀疏内点法迭代.md)

每轮使用同一个轮次锚点，从日期页直达报告和变更日志。若目录停在 11 月 1 日，先打开实验索引中的已核对 GitHub 版本。[版本可见范围](knowledge/experiments/readme.md#版本可见范围) · [单轮交付清单](knowledge/governance.md#单轮交付清单)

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
