# 第 255 轮 FGMRES 保序分段内积

第 254 轮的批量两遍正交化原生收益强，公开整题点估计快 2.91%，但模型配对区间含持平。实际不同的浮点投影顺序引起额外迭代和精化。先尝试保留原两遍 MGS。第 241 轮正式阶段诊断记录 p64 内积 446.8664 毫秒，占整个 FGMRES 正交化独占窗口 531.525 毫秒的 84.07%。第 254 轮现成的 727 个真实输入可用来逐位验证，不需再次观测公共题目。[上轮复盘](../../2026-12-05-hsd-batched-krylov-orthogonalization/evidence/postmortem.md) · [原阶段诊断](../../2026-12-04-hsd-diagonal-crash/evidence/startup-profile/runs.jsonl.gz) · [真实输入与散列](../../2026-12-05-hsd-batched-krylov-orthogonalization/evidence/capture/raw-sidecars.json)

内积按现有 4096 坐标批把预算分支移到段外，段内沿原顺序进行独立 p64 乘加。允许展开天然线性循环，禁止重关联、融合和分组累加。预算回调必须在原坐标、按原次序发生，末尾检查和原窄化保留。短长度、空跨度、跨段、极值、舍入模式和回调抛出的夹具与原实现逐一比对。对 727 条真实记录复现输出、累加系数、范数和回调计数。完整两遍 MGS 含共同范数和回退费用；通过原生精度和成本门后才做固定公开对照。[正式 MGS 源码](../../../../../include/solver/detail/ipm_coupled.hpp#L143) · [Intel 浮点环境手册](https://www.intel.com/content/www/us/en/developer/articles/technical/intel-sdm.html) · [Clang 运算顺序和融合规则](https://clang.llvm.org/docs/LanguageExtensions.html#extensions-to-specify-floating-point-flags) · [PETSc 顺序内积源码](https://petsc.org/release/src/vec/vec/impls/seq/bvec1.c.html)

本轮选择分段边界来自已有预算而非题目身份。保持原可行性、原五块验收、原精化预算和原异常分类。与高吞吐批量方案的共同数值效果由真实轨迹数据决定。
