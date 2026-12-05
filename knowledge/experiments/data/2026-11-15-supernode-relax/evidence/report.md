# 第 138 轮 矩形 AAT 超节点宽度与合并对照

第 137 轮已进入 Windows Release 的矩形 AAT 装配继续作为基线。新增探针确认了宽超节点是 POTRF 的主要成本。减少填充的两个 C++ 候选均未通过采用门槛，本轮正式成绩继续由第 137 轮固定六阶段记录维护。 [第 137 轮生产结项](../../2026-11-15-aat-panel/evidence/production/final-closeout.json)

## 原始依据

CHOLMOD 将若干列合成超节点，填充空位换取更经济的稠密计算和更新。锁定的 7.14.1 实现按合并后列数和人工零元比例决定放宽合并，默认 nrelax 为 4、16、48，zrelax 为 0.8、0.1、0.05；零新增填充另有允许合并的分支。HiGHS 1.15.1 的 HiPO 用多波前布局，在符号阶段比较新增浮点工作与省去的稀疏更新，两个候选沿用 CHOLMOD 已有参数和固定 AMD 排列。 [CHOLMOD Algorithm 887](https://people.clas.ufl.edu/hager/files/cholmod_alg.pdf) · [锁定符号实现](https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/v7.14.1/CHOLMOD/Supernodal/cholmod_super_symbolic.c) · [HiPO 合并实现](https://raw.githubusercontent.com/ERGO-Code/HiGHS/v1.15.1/highs/ipm/hipo/factorhighs/Analyse.cpp#L250) · [HiPO 技术报告](https://arxiv.org/html/2508.04370v1)

本机以 OpenBLAS 0.3.33 的 POTRF 为参照，调用成本含接口和工作区处理。直接替换单列调用还要处理库间 NaN 行为差异，先测端到端可节省多少再决定投入。 [OpenBLAS POTRF 接口](https://raw.githubusercontent.com/OpenMathLib/OpenBLAS/v0.3.33/interface/lapack/potrf.c) · [Reference LAPACK DPOTRF2](https://raw.githubusercontent.com/Reference-LAPACK/lapack/v3.12.1/SRC/dpotrf2.f)

## 阶段一 实际块宽测量

从第 137 轮生产构建复制双精度 C worker 与 C++ 适配器，只在实际 POTRF 调用前后加计时，并按对角块有效宽度记录。全部 91 个求解质量达标，非计时输出逐份与第 137 轮正式输出等价。共观测 1,950 次数值分解和 208,003 次 POTRF，未出现部分超节点重试。CHOLMOD 数值阶段累计 2.04659 秒，其中 POTRF 累计 0.90649 秒，占 44.29%。 [宽度汇总](width-profile/summary.json) · [冻结计划](width-plan.json) · [编译探针](prepare_profile.py)

| 实际宽度 | 调用数 | POTRF 累计时间 |
| --- | ---: | ---: |
| 1 | 121,411 | 0.00502 秒 |
| 2–128 | 86,101 | 0.04034 秒 |
| ≥129 | 491 | 0.86113 秒 |

宽度 1 占 58.37% 的调用和 0.55% 的耗时，宽块占 0.24% 的调用和 95.00% 的耗时。两个函数调用热点模型占累计 POTRF 时间之和 85.83%。逐模型从无插桩正式结果中扣去对应插桩费用并重算 SGM10，理想消除单列的情况下由 0.110861 到 0.110807 秒，即使把全部 POTRF 时间扣掉也只有 0.102423 秒，同批 HiGHS 为 0.090968 秒。这是保留其他工作不动的乐观敏感性估计，含计时开销。 [逐模型估计](release-headroom.json)

## 阶段二 同一排序下的超节点合并

使用一份正常 R137 对象链接的 C++ 实验程序，环境开关仅在矩形 AAT 符号分析前修改现成参数。保留 R137 数值 worker、固定 AMD 排列、回退、验收和结构存储预算。

- 默认使用锁定 CHOLMOD 的原参数。
- 限制宽块将第三个 zrelax 设为零，仍允许小块原合并和零新增填充合并。宽度 48 来自锁定实现原有参数。
- 零新增填充将两组参数都设为零，保留上游 xnewzeros 等于零即允许合并的分支。

四组各运行 91 个输入两次，按模型轮换，再反转重复顺序。线程 1、seed 0、数值预算 5 秒、进程预算 35 秒，关闭剖析，沿用原模型独立质量检查和失败惩罚。候选分组可以改变浮点求和顺序；原始与对偶质量逐个验收，默认组另与正式 R137 比较非计时轨迹。预设采用门要求固定模型完整通过、墙钟和数值 SGM10 同时改善、两候选 Bonferroni 校正后的配对模型移位比区间上界不超过 1，通过后才进入独立发布复验。 [C++ 候选](amalgamation-source/normal_cholesky.cpp) · [冻结计划](amalgamation-plan.json) · [验证驱动](compare_amalgamation.py)

| 配置 | 质量达标模型 | 墙钟 SGM10 | 数值 SGM10 | 两次重复的分解总数 |
| --- | ---: | ---: | ---: | ---: |
| CHOLMOD 默认 | 91/91 | 0.111179 秒 | 0.095702 秒 | 3,944 |
| 限制宽块填充合并 | 91/91 | 0.111342 秒 | 0.095945 秒 | 3,956 |
| 零新增填充 | 91/91 | 0.123552 秒 | 0.108352 秒 | 3,944 |
| HiGHS | 91/91 | 0.091088 秒 | 0.075924 秒 | — |

728 次进程全部有效并通过质量检查。默认组 182 对非计时输出与原 R137 相同。限制宽块的总因子存储项少 7.75%，墙钟慢 0.15%，配对区间为 [0.999691, 1.000352]。零新增填充的因子存储项少 18.74%，墙钟慢 11.13%，配对区间为 [1.000271, 1.002843]。两种设置均未通过，且两次原 R137 复验与本轮时间只按各自配对比较。 [四组汇总](amalgamation/summary.json) · [因子与求解工作](amalgamation-work.json)

因子存储项包含超节点布局占位。减少它没有减少总体分解次数，也未转化为整体加速。当前数据未拆开候选的 POTRF、稀疏更新及回代，无法把差额归给某个内核。三个 C++ 模式的 Normal 组件和每模式 167 组 IPM 组件通过；精度验收和失败记录完整保留。 [组件记录](amalgamation-source/component-checks.json)

## 后续方向

先考察同一成功因子能否通过一次额外中心性校正减少整个 HSD 外层迭代。HiPO 的额外校正复用当前因子。本项目 HSD 需要保持共享步长和共享 τ，并为追加方向的前三区块使用零右端、保留锥互补及 τκ 互补的修正，再对实际合成方向做原五块宽精度验收。单看校正是否接受不足以决定采用，须计入额外右端、搜索、验收与分解次数。 [HiPO 中心校正实现](https://raw.githubusercontent.com/ERGO-Code/HiGHS/v1.15.1/highs/ipm/hipo/ipm/Solver.cpp) · [生产 HSD 主循环](../../../../../src/ipm.cpp)
