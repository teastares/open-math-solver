# 第 162 轮 齐次迭代同点宽精度缩放复用

第 161 轮保存的生产剖析中，91 个模型实际构造 1,839 次齐次缩放。按同一轨迹，固定不等式布局可省去 5,443,785 次重复行标记读取和 4,797,044 次重复坐标追加。同点宽量可省去各 4,987,978 次第二遍除法与正乘法。这些是源码和现场计数推导的工作量，时间以以下同场对照为准。 [剖析原件](../../2026-11-15-cholmod-rank-one/evidence/profile-r160/report.md) · [逐模型复算](phase-evidence/scaling-counts.json)

HiPO 在一次当前点缩放后处理预测和多次校正，Clarabel 的正锥结构持有并刷新宽度与互补量数组。Tulip 和 MOSEK 提供齐次方程及同点 Newton 系统依据。本项目保留从真实物理点导出的原 KKT 对角舍入和物理残差验算。 [HiPO 源码](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/hipo/ipm/Solver.cpp#L171-L219) · [Clarabel 源码](https://github.com/oxfordcontrol/Clarabel.rs/blob/v0.11.1/src/solver/core/cones/nonnegativecone.rs#L73-L108) · [Tulip 论文](https://arxiv.org/abs/2006.08814) · [MOSEK 技术报告](https://docs.mosek.com/whitepapers/homolo.pdf)

正式 C++ 在同一次求解内保留不等式坐标和缩放数组容量。外层用原始宽精度 s/z 形成 KKT 对角，并把这个宽比值及累计互补性所用的正 sz 写入缩放数组。完成原分解或旧因子准备后，将这些宽量在原入口开平方。仿射 h 的带符号宽乘法、校正右端、原绝对预算和五块验算保持。成功的同点重试复用已完成的缩放，未完成的局部缓存会在重试时走原构造。兼容入口和不支持宽 IEEE 扩展精度的环境沿用原构造。 [C++ 快照](source/src/ipm.cpp)

正常 Windows Release 增量构建完成 9 步，21 项 CTest 全部通过。正式 C++ 组件比较两个连续点、5,500 个混合行、宽比值和产品的窄化反例、原工作区地址与每个预算中断前缀。旧因子候选回退和实际 CLI 回归也在 CTest 内。 [构建](build.log) · [完整回归](ctest.log) · [组件快照](source/tests/test_ipm_kernel.cpp)

## 固定公开对照

固定 91 个公开 LP、单线程、seed 0、5 秒求解和 35 秒进程预算，使用原共同精度和失败罚分。每批各组每模型两次，两批组内顺序互为反序。共 1,092 次真实进程，全部达标。每批自主两侧的非计时公共和私有轨迹一致。 [首批计划](plan.json.gz) · [首批原件](public/runs.jsonl.gz) · [复验计划](confirmation-plan.json.gz) · [复验原件](confirmation/runs.jsonl.gz)

| 批次 | 第 160 轮墙钟秒 | 候选墙钟秒 | HiGHS 墙钟秒 | 候选墙钟降低 | 候选数值时间降低 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 首批 | 0.105061 | 0.103951 | 0.090498 | 1.06% | 1.33% |
| 反序复验 | 0.104461 | 0.103732 | 0.090093 | 0.70% | 0.85% |

两批配对移位墙钟比的 95% 区间分别为 [0.999829273, 0.999946565] 和 [0.999887680, 0.999965485]。按每个模型的两次执行均值，29/91 个模型在两批墙钟均减少，44/91 个模型在两批数值时间均减少。 [首批复算](summary-reanalyzed.json) · [反序复算](confirmation-reanalyzed.json)

## 生产验证

两批同时满足原质量、同向速度和配对墙钟区间门槛。正式六阶段 500 次均通过进程核验，最终各 91/91 达标。两组 182 条自主非计时轨迹与第 160 轮相同。正式墙钟 SGM10 为自主 0.104597 秒、HiGHS 0.090800 秒，相差 15.19%。标准发行更新为第 162 轮，保留第 160 轮的版本文件。 [正式计划](official-plan.json.gz) · [正式结果](official-closeout.json) · [正式非计时核对](official-equivalence.json) · [发布身份](closeout.json)

数值稀疏装配仍按每列查询预算时钟，后续可参照已有回代路径的有界合批方式，保持数值算式、最长检查间隔和分解交接处的绝对预算，实测可省去的工作。 [当前阶段耗时](../../2026-11-15-cholmod-rank-one/evidence/profile-r160/report.md)
