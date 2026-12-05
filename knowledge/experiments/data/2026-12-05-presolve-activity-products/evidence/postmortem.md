# 第 260 轮复盘

预求解活动界逐项复用的修正版在两批无观察的公开 LP 阶段对照中，原生预求解分别慢 **5.33%** 和 **4.90%**。每批 91 对都保持同一验收质量和完整非计时报告。候选止于阶段门。最新完整公开计分仍为第 258 轮，正式构建沿用第 230 轮。[结项](closeout.json) · [第 258 轮公开报告](../../2026-12-05-width-one-aat-factor/evidence/public/report.md)

## 复用覆盖与精度

- 使用第 258 轮冻结的 91 道公开 LP，保持原线程、求解预算、进程硬时限及验算。观察版仅替换归档内一个 C++ 对象。计数及按每种操作每 64 次取一例的计时各有 91 份日志，非计时结果与正式版逐题一致。3,056,931 次活动界更新中，253,537 次至少一个端点满足相同有限非零的复用条件，占 **8.29%**。命中的 265,561 个端点占全部端点 **4.34%**。另外有 2,061,083 个相同有限零端点及 3,492,637 个相同无穷端点。[设计与引用](design.md) · [计数汇总](scope/coverage.json) · [观察明细](scope/summary.json) · [观察计划](scope/plan.json) · [观察原始记录](scope/runs.jsonl.gz)
- 抽样时钟末位为 100 纳秒，47,759 个调用样点中 35,831 个落在零刻度，足以保留原始计时证据，粒度不足以推导单项乘积的节省。计数和计时观察自身的开销不同，观察程序之间的阶段耗时只用于诊断观察负担。首次删除前和隐含来源哨兵属于观察代理，实际装载阶段需要单独标定。[观察明细](scope/summary.json) · [观察源码模板](../source/observation/profile.inc)
- 初版 Release 对照在非最近舍入减项发现一个补偿字差 1 ULP，两臂严格编译的初版对照通过。修正版检查有效舍入模式，非最近模式沿用原四步。正式静态库和严格编译两个组件对照各 165,508 次操作、5,958,096 个内部字和 236,440 个公开结果均一致。独立边界夹具包括 12 个次正规积和 6 个有限输入溢出案例，核对了异常标志。[初版失败](kernel/initial_run_release.json) · [初版严格对照](kernel/initial_run_strict.json) · [修正版资格](kernel/qualification.json) · [C++ 修正版补丁](../source/kernel/rounding/HighsLinearSumBounds.patch)

## 无观察原生对照

每批同机单线程运行固定 91 道 LP，正式程序和修正版各运行一次，每题交错排列，复验反转模型和每对的先后顺序。两个原生阶段对照使用报告中的 `V100_PRESOLVE.timings.presolve`。下表为各题阶段耗时之和，区间以模型为单位做配对重抽样。[原版重链等价性](build/stock.json) · [候选实际隔离构建](build/rounding-candidate.json)

| 顺序 | 两臂共同通过 | 正式版合计 | 修正版合计 | 修正版耗时变化及 95% 区间 |
| --- | ---: | ---: | ---: | --- |
| 正序 | 91/91 | 424.323 毫秒 | 446.929 毫秒 | +5.33%，+3.44% 至 +7.62% |
| 反序 | 91/91 | 424.775 毫秒 | 445.570 毫秒 | +4.90%，+3.90% 至 +6.07% |

[正序计划](control/forward/plan.json) · [正序复算](control/forward/summary.json) · [正序原始记录](control/forward/runs.jsonl.gz) · [反序计划](control/reverse/plan.json) · [反序复算](control/reverse/summary.json) · [反序原始记录](control/reverse/runs.jsonl.gz)

真实 COFF 反汇编显示，每次更新多一次 MXCSR 检查，两份待复用的补偿乘积需要跨原有更新序列保存。加项的非挥发 SIMD 保存从 6 增至 9，减项从 3 增至 7。这些是候选新增的开销，对各部分的单独贡献尚无因果测量。后续优先考察新建预求解器载入矩阵时，由同一初始状态保证完全相同的两份活动和。将复用移到载入完成后，可继续保留动态更新的原有机器路径。从观察记录与第 258 轮原件复算，91 道题在首次删除前的加项数都恰为原始矩阵非零数的两倍，合计 2,262,926 次，占加项 **83.01%**。按每次加项最多有两个端点倒推，该前缀至少含有 1,161,796 个零匹配端点和 2,309,440 个无穷匹配端点。这个范围仍需以真正的载入边界验证，并直接计量载入窗口、逐位核对原始及有效累加器。[初始覆盖代理复算](scope/initial-prefix.json) · [机器码摘要](kernel/assembly.json) · [加项原版](kernel/stock_add.asm) · [加项候选](kernel/candidate_add.asm) · [减项原版](kernel/stock_remove.asm) · [减项候选](kernel/candidate_remove.asm) · [HiGHS 载入路径](https://raw.githubusercontent.com/ERGO-Code/HiGHS/v1.15.1/highs/presolve/HPresolve.cpp)
