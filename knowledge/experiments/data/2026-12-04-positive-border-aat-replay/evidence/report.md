# 第 218 轮正定主体与低秩边界回放

## 方法与固定范围

在第 217 轮固定二部图分隔上，将原矩形的分隔列取作 U，其余列含全部正则列。先用正式静态库的 CHOLMOD AAT 形成正定主体因子，再用批量三角回代和稠密 Cholesky 处理低秩更新。三个右端共同走前代、修正、后代，再转回原坐标核验。研究参考了 [正积 Cholesky 论文](https://research.ibm.com/publications/a-product-form-cholesky-factorization-method-for-handling-dense-columns-in-interior-point-methods-for-linear-programming)和[锁定的 CHOLMOD 源码](https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/v7.14.1/CHOLMOD/Cholesky/cholmod_solve.c)。[完整设计](design.md) · [原生 C++](../source/spd_border_replay.cpp)

固定 90 个掩码、236 份真实快照与 708 个原始右端。65 个适用模型的 177 份快照分别执行原顺序和 AMD，59 份未触发的快照仍执行原 CHOLMOD。65 个符号分析中，两路主体分解工作量相对原矩形的比例中位数为 0.9232 和 0.7706。两路都在实际数值计时之前纳入固定计划。首份符号报告中的原顺序说明属于更早的单候选计划，以随后冻结的双排序计划为准。[符号结果](border-symbolic-summary.json) · [计时前的顺序决定](ordering-decision.json) · [主批计划](numeric/plan.json.gz)

原生 C++ 通过锁定依赖链接，非恒等排列的合成夹具和两路四行秩二夹具通过。三个进程角色的执行顺序按计划交替。各进程在同一 CPU 单线程运行，每份快照五次，首轮和后四轮中位数分开统计。组件验收同时检查原矩形 Schur 方程和完整扩展系统，以原 10⁻⁹ 缩放残差为门槛，参考解差单独记录。[构建记录](native/spd-border-build.json) · [批量回代夹具](fixture/lltri-fixture.json) · [18 进程小样](fixture/summary.json)

## 主批结果

590 个进程全部完成。原 CHOLMOD 在 236 份快照的全部五次重复中逐位复现。两路候选各 177 个进程完成，各 885 次正定主体分解、边界前代及稠密核心分解均成功，主元扰动均为零。

| 指标 | 原顺序 | AMD |
| --- | ---: | ---: |
| 通过全部五次重复及三路原坐标残差检查 | 123/177 | 122/177 |
| 完整对偶残差超门的快照 | 54 | 55 |
| 其中 Schur 残差也超门 | 29 | 28 |
| 所有采样快照均达标的模型 | 35/65 | 34/65 |
| 上述模型的热数值成本比中位数 | 1.662 | 1.596 |
| 上述模型中热数值成本中位数低于原法 | 0/35 | 0/34 |
| 两路共同达标的 119 份快照中，热数值累计成本比 | 1.333 | 1.256 |
| 同一范围，另计候选的原方程验算 | 1.647 | 1.569 |

热数值计入候选必需的数值装配、主体因子、批量边界前代、稠密核、三路回代及恢复。原 CHOLMOD 取已存档的分解、因子检查和三次 `solve2` 窗口。候选原式验算单列，两边的边界说明保存在回放汇总里。对全部 177 份快照计时，包括质量失败，两路热数值累计成本仍为原法的 1.345 和 1.264。按 90 个模型一次性复用第 217 轮实测，另有 162.449 毫秒的分隔费用。[原始进程和报告索引](numeric/runs.jsonl.gz) · [回放汇总](numeric/summary.json) · [计时与残差复算](timing-ratios.json)

用较早的第 200 轮剖析给分解与回代窗口赋权，其他阶段沿用正式版第 214 轮实测，另计固定分隔成本。按全采样达标的模型使用候选，该跨轮估算的端到端 SGM10 相对正式版增加约 9.64% 和 8.50%。[逐模型成本与估算边界](model-economics.json)

两路均未采用。缩减后的符号工作量下降，实际数值路径增加的拆装、批量前代和低秩修正仍未得到净收益。所有未达标和对应费用留存。正式程序仍是第 215 轮发布版。本轮执行组件回放，公开 LP 端到端成绩见第 214 轮的反序原报告。[最近同批公开 LP 对照](../../2026-12-04-hsd-packed-direction-replication/evidence/public-confirmation/report.md)
