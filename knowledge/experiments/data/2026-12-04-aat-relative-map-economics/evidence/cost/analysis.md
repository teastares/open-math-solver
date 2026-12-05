# 第 225 轮后代映射与散减离线费用复算

本次只读取现有归档。第 189 轮原算术诊断包含 91 个公开模型。第 224 轮采用同一组模型已完成的两次正式 DD85 基线，按模型字节散列逐一核对。对每个耗时分布，把相关历史实测阶段时间逐模型从原计分时间扣除，并重算 SGM10。第 224 轮的各项阶段时间来自第 189 轮，只比较把同样费用完全消除的乐观情形。原始散列、逐模型记录和计算结果见 [复算原件](analysis.json) 与 [复算脚本](compare-phase-cost.py)。

| 完全消除的历史窗口 | 第189轮原算术窗口累计秒 | 第189轮同批墙钟降幅 | 第224轮按同模型投影的墙钟降幅 |
| --- | ---: | ---: | ---: |
| 后代 RelativeMap | 0.0156999 | 0.142024% | 0.164181% |
| 整段连续后代的散减 | 0.0015974 | 0.015103% | 0.017432% |
| 其余后代的散减 | 0.2545675 | 2.072472% | 2.404717% |
| 全部散减 | 0.2561649 | 2.087575% | 2.422149% |
| 后代 SYRK/GEMM 宏 | 0.5056326 | 4.265592% | 4.943271% |

第 189 轮 90 个模型实际进入 CHOLMOD 数值 worker 共 1,950 次。81 个模型发生 466,334 次后代更新，同量 SYRK 尝试另有 261,698 次 GEMM 尝试。第 224 轮独立剖析的正式臂也在 90 个模型记录了 1,950 次 CHOLMOD 数值阶段调用，和历史逐模型 91/91 同数。第 224 轮正式原件 182 条的公开因子数和实际后端亦与相应旧模型一致。第 224 轮剖析未单独记录后代更新数量或映射及散减时间。

纯映射完全免费仍低于原 1% 研究门。即使不收准备费用，按第 224 轮模型计分达到 1% 墙钟改善也要省掉 41.38% 的整个散减窗，或在映射已经全免后再省掉 34.59% 的整个散减窗。第 195 轮已保留同一 BLAS、每槽一次原减法和原后代次序，把严格递增映射的连续行段改为 SSE2 双元素散减。公开逐条非计时结果 182/182 一致，墙钟和数值 SGM10 分别慢 0.4535% 和 0.3412%。预存连续段只消除扫描费用，仍须独立证明能跨过上述散减门槛。

HiPO 锁定版的 `highs/ipm/hipo/factorhighs/Analyse.cpp:757` 和 `:803` 形成初始列的前沿局部索引和子团对父前沿的局部索引。第 865 行从相邻索引的差计连续项。数值组装在 `Factorise.cpp:160,214,223` 直接取用。PaStiX 把连续行组织为符号块，`kernels/core_zgemmsp.c:306–322` 在块级顺序推进所属目标块，并按目标块基址与首行差定位更新。其代码提供连续块寻址的参照。 [HiPO 论文](https://arxiv.org/html/2508.04370v1#S4) · [PaStiX 数值更新源码](https://solverstack.gitlabpages.inria.fr/pastix/core__zgemmsp_8c_source.html#l00306) · [PaStiX 符号块契约](https://solverstack.gitlabpages.inria.fr/pastix/group__pastix__symbol.html)

仓库原第 189 轮观察生成器 `third_party/cholmod/aat_update_observation.cmake:114–129` 已在 `RelativeMap[i] = Map[Ls[pdi1+i]]` 真实循环前后插入 QPC phase 3。隔离构建配置 `SOLVER_BUILD_AAT_UPDATE_OBSERVATION=ON` 后只构建 `observe_aat_update_legacy` 即可复用。每个进程指定全新的 `SOLVER_AAT_UPDATE_OBSERVATION_FILE`，从各桶的 `phases.mapping.total_ticks` 和该进程时钟频率取费用。该配置也会校验并生成显式 direct 观察器所需的第 188 轮三份源。第 187 轮更宽的数值窗口余量含多项操作，不能当作映射的独占费用。

## 从归档重跑

脚本只读取正式第 189、224 轮归档。18 份输入先核对清单和字节 SHA-256，6 个 gzip 流另外核对解压后的原件散列。第 224 轮公开和剖析批分别绑定其冻结计划、现场回执和独立复算回执。禁止访问旧第 224 轮工作目录时再次运行，结果字节完全一致。初版和归档版逐模型记录、覆盖、投影和门槛均一致。[归档复算凭证](archive-replay-proof.json)

从仓库内任意目录运行该脚本时可自动定位归档。脚本放在仓库外时用 `--repo-root` 指定含 `knowledge/experiments/data` 的仓库根。输出文件需要使用新的路径。

```text
python -B compare-phase-cost.py --repo-root E:/Documents/codes/solver --output replay.json
```
