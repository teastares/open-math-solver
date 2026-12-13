# 第 278 轮 达到固定公开 LP 目标并同步到生产 C++

**末批 91 道题全部达标，双方均无计罚。** 在预先锁定的 Windows 单线程 CPU 协议下，正式程序端到端 SGM10 为 89.827 毫秒，HiGHS 1.15.1 为 91.011 毫秒，快 1.30%。本轮以预定的总体耗时和达标率判定成功。单题比较中，HiGHS 在 80 道题上更快。[原协议判定](release/official/results/closeout.json) · [逐题复核](release/official/verification.json) · [正式采用证明](production-adoption/manifest.json)

## 效果和边界

| 六阶段末批 | 正式 C++ 齐次内点法 | HiGHS 1.15.1 |
| --- | ---: | ---: |
| 原模型达标 | 91/91 | 91/91 |
| 端到端 SGM10（毫秒） | 89.827 | 91.011 |
| 求解与验算 SGM10（毫秒） | 74.106 | 75.861 |
| 端到端中位数（毫秒） | 28.708 | 17.873 |
| 逐题端到端更快 | 11 | 80 |

每组每题一次，用时以秒计，加 10 秒后取几何均值再减 10 秒。协议要求逐题没有质量损失、总达标数不低于 HiGHS、含失败计罚的端到端 SGM10 不高于 HiGHS。本轮满足三项。绝对容差 1e−7、相对容差 1e−9，求解含验算 5 秒、进程 35 秒，两个程序均为单线程。末批按照既有模板通过 v66 程序调用 HiGHS，四组批次通过另一份既有程序调用，两者报告的 HiGHS 均为 1.15.1。

收益集中于少数耗时长的题。末批 `dfl001` 分别用时 1.954 与 3.170 秒。在保持全体 91 题分母、按平移后的对数差分摊时，该题贡献约 10.746 毫秒，全批净节省仅 1.183 毫秒。题名只用于事后解释。结果不支持典型题更快或在其他题库及硬件上稳定领先的结论。目标硬件尚未扩大到 GPU 或集群。该公开集在研发中被重复使用，尚需独立留出集评估泛化。

## 做了什么

- [齐次方向求解](../../../../../include/solver/detail/ipm_coupled.hpp)采用第 275–276 轮组合。在原 Arnoldi 基和旋转已经能预测接近收敛时，提前构造方向，仍逐块检查真实残差。紧凑首验合并乘积有限性检查与残差归约。只有需要继续搜索时才补齐残差。[相对旧版补丁](../source/ipm_coupled.hpp.patch)
- [正规方程回代](../../../../../src/normal_cholesky.cpp)在既有宽指数 IEC 60559 平台的映射回代中，复用已经转换为双精度的数值判断有限性。保留各步原有下溢语义、运算顺序、预算轮询和异常路径。未命中平台条件时仍做原有检查。[增量补丁](../source/normal_cholesky.cpp.patch) · [测前设计](design.md)
- 内核差分覆盖严格和发布配置、宽列和窄列。每种配置每臂执行 30 组原用例和 3,060 次中断重试，另有 4,368 个边界用例，覆盖四种舍入方式、非有限、正负零、溢出及下溢，19,088 次中断重试。四组输出账本与控制台逐位匹配。[差分结果](kernel/qualification.json)

## 为什么这次可采用

两批各 728 次。固定 91 题、每题两次、四组各 182/182 达标。在同一题同一次重复内倒序复验。两批的非计时结果按程序逐条对照，四组均 182 对一致。[首批](public/report.md) · [反序](public-confirmation/report.md) · [两批复核](paired-confirmation-proof.json)

| 组合程序相对基准的端到端变化 | 首批 | 反序 |
| --- | ---: | ---: |
| 对当时正式版（第 230 轮） | −9.51% | −8.61% |
| 对同批重训原版 | −8.22% | −8.44% |
| 对 HiGHS | −1.85% | −1.94% |
| 与 HiGHS 耗时比的 95% 区间 | [0.805123, 1.454588] | [0.804366, 1.449704] |

两批相对两种原版的时间比区间均完全低于 1。与 HiGHS 的区间均包含 1，清楚地区分了按固定点估计达标与统计上稳定领先。[计分前控制条件](controls.md)解释为何多保留原正式程序的速度要求。[编译器分支复核](build/ir-audit/summary.json)表明原版重采计数的三对差异来自缓冲区地址次序，不能由静态结果推断其耗时影响。

独立增量对照仅比较第 276 和第 278 轮组合程序。364 次达标，182 对非计时结果一致。新增回代优化使端到端从 91.419 降至 90.015 毫秒，快 1.54%，95% 配对时间比区间 [0.976416, 0.992165]。73/91 题两次合计更快，57/91 题两次都更快。计数相同说明可以在既有求解轨迹上节省单步成本。两组合计的 8% 以上提速不能全归于回代优化。[直接增量](increment/report.md) · [逐题结果](increment-attribution.json)

## 六阶段与生产复核

原计划 500 次均有记录。兼容开发 22/22、兼容探针 10/12、开发 66/66、探针 33/36、Netlib 181/182、最终 HiGHS 182/182。六次未达标都来自 `greenbea`，旧 v66 五次和关闭诊断的兼容组一次，全部保留。启用参测配置的本轮程序在末批通过该题。[协议驱动](release/official.py) · [末批汇总](release/official/results/highs/summary.json) · [复核脚本](release/official/verify_final.py)

隔离与正式重建均验证 531 条编译边、两个归档及链接输入，核对两个目标文件和完整 PE 映像，差异仅在时间戳。两次各 27 项 CTest 通过，Ninja 均无待重建目标。正式输出使用已验证的参测文件，SHA-256 为 `87541c1658d2d302a7bf8e0253605119eb76630acd1a96e2a16b37569de10d9f`。[隔离证明](isolation/reproduction-proof.json) · [正式构建图](production-adoption/release-graph-proof.json) · [程序比对](production-adoption/release-pe-comparison.json) · [正式 CTest](production-adoption/ctest.log) · [命令行核对](production-adoption/smoke.json)

[发布钩子](release-prep/scoped-release.cmake)仅对 IPM 与 Normal 两个目标指定本轮归档计数，保留两份验算计数及其余九个普通剖面编译单元。普通构建仍默认关闭 PGO。默认 LP/MILP 后端仍为 HiGHS。正式成绩来自显式 IPM 配置，复用 HiGHS 预处理、IPX 交叉和 BASICLU 暖基清理。[完整使用说明](../../../../development.md#公开-lp-对照配置)

## 可复核范围和后续方向

本归档的 `evidence/public/`、`evidence/public-confirmation/`、`evidence/increment/` 下各自的 `plan.json` 和 `runs.jsonl.gz`，以及 `evidence/release/official/plan.json` 和 `evidence/release/official/results/*/runs.jsonl.gz` 仅本机保存，散列见[结项清单](closeout.json)。执行目录仅本机保存在 `.tools/solver-r278-20261213/`、`.tools/solver-r278-official-20261213/`、`.tools/solver-r278-qualify-20261213/`。在本地有原件时，可在本归档根目录运行 `python -B evidence/release/official/verify_final.py`，该脚本无需重新计时。其他脚本依赖运行当时的原版文件、编译器、冻结目录和路径，按执行版本保留。

[第 277 轮](../../2026-12-13-normal-recovery-cost/evidence/report.md)把注意力从单道题的搜索次数转向常规回代。本轮的增量在较多题上有收益，但与 HiGHS 的逐题差距仍大。[主批分组](breadth.json)中 74 道未进入搜索的题仍贡献约 9.99 毫秒劣势。进一步研发应优先验证这一类题的初始化、矩阵装配与分解成本，并在新的公开题集预先固定评估方案，保留原题集结果作对照。
