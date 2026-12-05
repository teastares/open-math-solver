# 第187轮：Normal数值分解的实际费用

本轮在正式C++增加独立显式观察能力，默认数学、预算和机器码保持。当前151项来源与冻结计划相同，可信标准入口仍为C80；没有新增默认数值策略或速度采用。[费用分析与下一方向](analysis.md) · [原始报告](report.md) · [当前状态](production-state.json)

唯一91次公开LP全部质量、有效性和侧文件通过，六份历史各91条完整非计时轨迹相同，issues为空。1950次分解保留1908次成功与42次拒绝，1142013次BLAS宏尝试全部计入。factor_total总窗2.4639521秒、numeric2.0949038秒，POTRF/SYRK/GEMM/TRSM分别0.8965067/0.4457183/0.0411731/0.140702秒。QPC原始时钟含探针，包含窗不能相加；numeric减四核只叫其余数值费用。[冻结计划](plan.json.gz) · [唯一原件](observation/runs.jsonl.gz) · [完整汇总](observation/summary.json)

预定“factor_total完全免费”的同批墙钟SGM10乐观投影为21.42285%，达到1%研究门，只表示继续研究空间。没有把该投影当实测净收益、HiGHS成绩或性能采用，也未扣校准或筛选模型。

现有实际编译配置的SUITESPARSE_TIME为0，所以独立私有变体采用整数QPC，不使用Common TIME。保留上游尝试计数/reset，worker未进入时不继承旧值；BLAS_DUMP禁止，Common布局保持。原参数槽和65粗桶不等于精确联合形状/带宽。POTRF宽度已有R138时间证据，R145/146递归/压紧和R161手工秩一负结果约束后续选择。[真实时钟配置](actual-default-clock-config.json) · [源码边界](producer-source-proof.json)

正常构建、26/26 CTest首次通过、19.04秒；新增12组3407检查含7次真实Normal调用，旧storage的13组580检查保持。默认Normal对象仅COFF时间戳2字节不同，重建程序仅两个解析PE时间戳字段8字节不同，原三生成源逐字相同；标准入口恢复可信C80。4次LP夹具两对完整非计时结果及stderr一致，另2次help确认独占不覆盖。[构建证明](build-proof.json) · [机器码](machine-zero-proof.json) · [夹具](smoke.json)

CTest原详细日志含本机编码日期头，原bytes保留，仅逐JSON行按UTF8读取；唯一预检子进程成功后展示层编码出错，未重跑；离线说明汇总器首次误把kernel列表当dict，在写结果前失败，修正后只生成说明，没有新增求解或测试。初稿、所有实际尝试和完整冻结构建图均保留。

二进制/对象不打包，原件留在本机且绑定路径与SHA。原脚本含原工作目录路径，重新运行应显式恢复对应来源并重新冻结；gzip保存原逻辑字节且mtime=0。[逻辑索引](archive-index.json) · [物理清单](../manifest.json)
