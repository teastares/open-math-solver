# 第 172 轮 同点 Schur 基预条件 PCG

候选借用生产矩形 AAT 分支已按 AMD 排列并舍入成双精度的 C = [G D⁻¹ᐟ², diag(√R)]，算子为 Sx = C(Cᵀx)。B 的初始列来自 C 的正对角尾块，左除各行的对角平方根后初始基为单位阵。单次扫描结构列 w，对 |B⁻¹w| 最大分量严格大于 1 的候选执行稀疏换基。原行坐标下用两次 BASICLU 三角求解应用 M⁻¹ = B⁻ᵀB⁻¹。达到原生更新容量后保留已建立的因子。 [原矩形接线](source/src/normal_cholesky.cpp) · [基预条件器](source/include/solver/detail/schur_basis_preconditioner.hpp)

每个世代在首条实际生产回代成功后才准备候选。所有阶段共用原绝对求解期限。每条候选右端从零开始，沿用最多 32 次 PCG 更新的上限，首次拒绝后停止该世代的剩余试算。最终以待交付的双精度解重算 C(Cᵀx)，用宽精度累计并检验 ||b − Sx||∞ ≤ 10⁻¹² + 10⁻¹⁰ ||b||∞。计入全部实际候选准备、求解、真验和释放费用。 [PCG 与真残差](source/include/solver/detail/schur_basis_pcg.hpp) · [世代账本](source/include/solver/detail/schur_basis_shadow.hpp)

Schork 与 Gondzio 解释了最大体积基与正规方程预条件的关系。锁定版本 IPX 的 maxvolume 使用缩放后的 FTRAN 分量衡量换基的体积增量。Gurobi barrier 日志独立报告分解稀疏度和每代分解工作量，本轮据此保留分解与回代的单独成本。 [Schork 与 Gondzio §3.2](https://www.maths.ed.ac.uk/~gondzio/reports/ipmBasis.pdf) · [IPX maxvolume](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/ipx/maxvolume.cc#L245-L282) · [Gurobi barrier 分项](https://docs.gurobi.com/projects/optimizer/en/current/concepts/logging/barrier.html#barrier-preprocessing-section)

第 143 轮的矩阵无关 Jacobi-PCG 在 1,908 个可比较世代中完整通过 111 个，旁路费用为 1.366823 秒，可扣除原工作为 0.025600 秒。该结果来自当时第 137 轮基线的单次重复，提供历史量级。 [Jacobi-PCG 发布档案](../../2026-11-15-matrix-free-pcg/evidence/report.md)

128 个独立基矩阵检验、32 个真实预算中断前缀和矩形 PCG 独立组件通过。候选与恢复后的生产版本均使用正常 Windows Release 构建，分别通过 21 项 CTest。 [基组件](test_schur_basis_preconditioner.log) · [PCG 组件](test_basis_pcg.log) · [候选回归](ctest.log) · [恢复回归](restored-ctest.log) · [命令行验证](smoke.json)

## 固定公开对照

每批固定 91 个模型，三侧各重复两次，单线程、种子 0、5 秒求解和 35 秒进程上限。使用原模型终验和失败计分。旁路和关闭侧同一候选程序，所有真实 LP 推进仍使用原 CHOLMOD 方案。只有全部实际右端均通过 Schur 真验的世代，其实测原分解和 Schur 回代费用才计入可扣除项。 [首批计划](plan.json.gz) · [首批原件](public/runs.jsonl.gz) · [首批复算](summary-reanalyzed.json)

| 批次 | 分组 | 有效记录 | 共同质量达标 | 两次均达标模型 | 计分墙钟 SGM10（秒） | 计分数值 SGM10（秒） |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 首批 | 原齐次内点法 | 182/182 | 182/182 | 91/91 | 0.104070 | 0.089269 |
| 首批 | 原齐次内点法加旁路 | 182/182 | 178/182 | 89/91 | 0.521299 | 0.256423 |
| 首批 | HiGHS | 182/182 | 182/182 | 91/91 | 0.090621 | 0.075607 |

首批的未达标运行包括 dfl001.mps 2 次 time_limit（原/旁路 42/4 代）、pilot87.mps 2 次 time_limit（原/旁路 72/20 代）。这些过程中各自实付构基 4.396 至 4.745 秒。未达标按原规则计入 5 秒数值和 35 秒墙钟罚分。 [原始失败与迭代](closeout.json)

首批共记录 3,716 个分解世代，原分解或回代拒绝 76 个，空世代 0 个，中断 4 个。在可比较的 3,636 个世代中，1,424 个的全部观察右端通过 Schur 真验，占 39.16%，涉及 73 个模型。原回代 11,286/11,286 次完成。候选重放 6,384 条右端，通过 4,642、拒绝 1,742，其中 1,610 条拒绝用尽 32 次更新。有 4 个非计时轨迹差异，详见复算。 [全量账本](closeout.json)

构基成功 3,166 次，拒绝 470 次，实际换基 2,176,992 次，发起 135,924 次预条件应用。PCG 更新 135,924 次，矩形算子乘积 142,308 次，6,384 条记录有真残差，全组最大真残差与对应容差之比为 9.99807e+09。 [逐次观测](closeout.json)

候选构建、PCG 含独立真验、释放分别实付 37.100552、3.887070、0.119698 秒，共 41.107319 秒。原分解和 Schur 回代实付 1.801216、0.256094 秒。完整通过世代中可扣除的原分解和回代为 0.277772 秒，估计 Schur 净节省 -40.829547 秒。构基占候选实付 90.25%。若构基成本完全省去，保留已付 PCG 和释放费用，估计净节省为 -3.728995 秒，两次均计得净节省的 AAT 模型为 3/90。实际两次均计得净节省的模型为 0/91。扣除假设下的墙钟 SGM10 为 0.291285 秒，配对移位墙钟比 95% 区间为 [1.007752126, 1.032796862]。成本门未通过。 [成本门](closeout.json)

## 生产结项

旁路成本门未通过，候选停留在 Schur 观察阶段。本轮只重放基线提供的右端，HSD 真方向及候选预测导出的下一条校正右端尚未进入检验。标准程序与生产 C++ 沿用第 167 轮发布。第 162 轮正式六阶段已验证的自主齐次内点法与 HiGHS 均为 91/91，墙钟 SGM10 分别为 0.104597 和 0.090800 秒。 [正式成绩](../../2026-11-15-hsd-scaling-reuse/evidence/official-closeout.json) · [结项](closeout.json)
