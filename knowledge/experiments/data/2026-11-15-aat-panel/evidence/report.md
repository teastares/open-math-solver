# 第 137 轮：AAT 面板装配的 packed C 循环

独立生产构建确认已通过，决定采用实数 double、packed CSC 路径的专用 C 装配循环。隔离比较和正常 CMake 构建的确认均保持原质量要求及非计时输出一致；生产确认的墙钟指标改善 **0.2635%**，数值求解指标改善 **0.4730%**。这是小幅有效改动，尚未打平 HiGHS。按当前要求，先将已确认的内核改动同步到生产，再继续后续性能实验；部署身份及最终状态由[生产收口记录](production/final-closeout.json)记录。

这里的生产确认覆盖固定的 **91 个模型，每个重复两次，即 182 对新旧结果**，另有同批 HiGHS 对照。完整六阶段评估的结果见文末。

## 实际改动及生产边界

本轮以第 136 轮已经采用的 fused AAT 路径为基线。在实数 double、packed A/F、固定转置槽映射且 F 无独立浮点数值的入口，直接用 C 循环向 supernode 面板累加：

- 沿原来的转置列顺序访问 `source_slots`，取得当前 A 中的数值及该列后缀；沿原来的后缀顺序累加。
- 将通用类型宏和两侧范围判断简化为实数 double 操作及一次无符号范围判断，保留乘法、加法及每项累加顺序。
- 继续由原生产适配器提供固定结构和当前数值；不增加按模型名字选路的规则，不改变 HSD、基修复、停止条件、原模型验算或误差容限。

生产改动位于 [CHOLMOD 私有入口生成规则](../../../../../third_party/cholmod/aat_suffix.cmake)，由正常 CMake 构建生成并编译实际 C 数值内核。Python 驱动用于安排及校验评估。已有 [C++ 适配器](../../../../../src/normal_cholesky.cpp)继续调用私有入口。实验用环境开关和细粒度阶段计时不进入正式专用循环。上游版本由[依赖锁](../../../../../dependencies.lock.json)固定，生成文件保留上游版权和 GPL 标识，归属见[第三方说明](../../../../../third_party/cholmod/NOTICE.txt)。

正常构建核查确认 packed 代码块与实验候选一致，并保留独立私有符号 `solver_cholmod_aat_numeric`；原 CHOLMOD 符号仍存在。新生产候选程序 SHA-256 为 `6bcc879eadffb145eae455c40ef769a116a1a1d55ef1e7aeea5660fb7ceeb61d`，R136 对照为 `2bac7cb0b505609398e69918e93bb8af363f6d217cfefb35c292fe7f42ff7fd1`。见[正常构建核查](production/build-verified.json)。

## 固定评估及独立确认

两轮速度比较都沿用 R136 最终 91 模型的输入、原质量判定和求解参数：单线程、seed 0、求解预算 5 秒、进程超时 35 秒，保持原失败惩罚。候选使用 `normal_cholmod_aat`，presolve/crossover/warm dual cleanup 开启，factor reuse 关闭。速度比较关闭 profile，保留原诊断合同。墙钟和数值时间均为质量惩罚后的 SGM10，单位秒。

| 比较 | R136 / off 墙钟 | 新循环墙钟 | 墙钟改善 | R136 / off 数值 | 新循环数值 | 数值改善 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 同一隔离程序的开关比较 | 0.1109061853 | 0.1101171787 | 0.7114% | 0.0954076221 | 0.0950248806 | 0.4012% |
| 独立正常生产构建确认 | 0.1103877986 | 0.1100968975 | 0.2635% | 0.0947930188 | 0.0943446062 | 0.4730% |

隔离比较共 546 次求解，即 off、specialized、HiGHS 各 182 次；三组全部有效且通过质量检查。off 和 specialized 均与既有非计时参考保持 182/182 对等。独立生产确认另做 546 次求解，三组同样全部有效并通过质量检查，新旧生产程序 **182/182 对等、零差异**。确认程序记录 `independent_adoption_confirmed=true`。见[隔离结果](paired/summary.json)和[独立生产确认](production/confirmation/summary.json)。

采用门要求墙钟及数值指标同时改善、完整质量及非计时输出通过，以及按模型配对 bootstrap 的墙钟区间上界不超过 1。两次重复先在模型内合并，再做 10,000 次模型重采样；区间统计的是 `exp(mean(log(1+t_new/10) - log(1+t_old/10)))`。隔离 95% 区间为 `[0.9998557606, 0.9999759094]`，独立生产确认区间为 `[0.9999473716, 0.9999961447]`。独立确认的上界接近 1，因此只记录本机本协议下的小幅改善，不据此宣称跨机器稳定加速。

独立生产确认同批 HiGHS 墙钟 SGM10 为 `0.0904343080`，新生产候选仍慢 **21.7424%**。这个数字属于本次 91 模型、两次重复的独立确认，不能替换完整官方成绩。

隔离计划的 `policy` 文字还残留 R136 的 cached/suffix/fused 和 Bonferroni 描述；冻结原件不回写。实际执行的三臂、候选数量及上述 95% 分位点以 jobs 和统计代码为准。[隔离驱动](study.py)可核查该区别；[独立确认驱动](production/release_compare.py)的采用合同已明确写成单候选的配对 95% 区间。

## 依据与阶段测量

以锁定 CHOLMOD 的实际装配循环和数值调用为测量对象。HiPO 技术报告提供了分阶段成本及稠密核的对照方法，PaStiX 更新内核提供了连续块写入的实现参照。 [CHOLMOD 实现](https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/v7.14.1/CHOLMOD/Supernodal/t_cholmod_super_numeric_worker.c) · [CHOLMOD Algorithm 887](https://people.clas.ufl.edu/hager/files/cholmod_alg.pdf) · [HiPO 技术报告](https://arxiv.org/html/2508.04370v1#S5.SS6) · [PaStiX 更新内核](https://solverstack.gitlabpages.inria.fr/pastix/core__zgemmsp_8c_source.html)

另做 91 对、共 182 次带阶段计时的求解，双方非计时输出全部一致。两侧均执行 1,950 次数值分解，AAT 面板 208,003 次、SYRK 466,334 次、GEMM 261,698 次、scatter 466,334 次、POTRF 208,003 次、TRSM 205,978 次，阶段调用数一致。阶段计时有闭合校验，并另列未归因部分；这些插桩结果只用于定位成本，不与无插桩速度成绩混算。见[阶段测量](profile/summary.json)和[计时校验代码](panel_profile.py)。

| 阶段 | 基线数值分解时间占比 |
| --- | ---: |
| AAT 面板装配 | 10.40% |
| SYRK | 21.34% |
| GEMM | 1.87% |
| scatter | 12.05% |
| POTRF | 43.19% |
| TRSM | 6.58% |
| 未归因 | 4.57% |

在该插桩运行中，基线/候选数值分解累计时间为 2.0693610/2.0675239 秒，AAT 面板累计时间为 0.2151938/0.2149111 秒。微小阶段差异不足以独立证明端到端因果幅度，因此采用决定依赖前述无插桩配对及独立生产确认。

连续 scatter 项仅为 `925,113 / 451,557,410`，约 **0.205%**，不支持优先押注“所有 scatter 都连续”的假设。阶段占比显示后续更值得研究分解及 BLAS 调用成本。结果中的零成本估计只是把已测阶段时间从对应无插桩基线中减去的理想上限，不能当作已实现速度，也不能推出分解可以免费完成。

## 测试、可追溯性与正式评估状态

隔离 off/specialized 两种模式的 IPM 内核组件均通过 167 组，正规方程 Cholesky 隔离检查也通过。这些组件不是公开 LP 成绩。正常 CMake 生产构建的 **20/20 CTest** 全部通过，包含 IPM、耦合内核、正规方程 Cholesky、线性代数及评估协议测试。见[组件 off](test_ipm_kernel-off.log)、[组件 specialized](test_ipm_kernel-specialized.log)、[Cholesky off](test_normal_cholesky-off.log)、[Cholesky specialized](test_normal_cholesky-specialized.log)和[生产 CTest](production/ctest.log)。

隔离计划及原始记录身份在[隔离汇总](paired/summary.json)，独立生产计划及原始记录身份在[确认汇总](production/confirmation/summary.json)。生产改动、生成文件、程序身份、部署和完整协议收口以[生产最终记录](production/final-closeout.json)为准。历史原件保持不变，本轮报告不把确认评估与正式 500 次运行合并成一个样本。

正常发行程序完成固定六阶段的 500 次运行，全部通过进程有效性检查。最终阶段自主求解器和 HiGHS 均为 91/91 达标，墙钟 SGM10 分别为 0.11086088 秒和 0.09096772 秒，相差 **21.87%**。Netlib 与最终阶段的 182 次自主运行逐份通过非计时轨迹复核。已安装与配对复验散列一致的发行程序。构建源码快照与正式源码核对通过，旧盘符的构建缓存保留。 [完整发布评估](production/official-closeout.json) · [部署核验](production/deployment.json)

[生产源码核验](production/source-audit.json)
