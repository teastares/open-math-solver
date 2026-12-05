# 第 254 轮 FGMRES 批量两遍正交化

第 253 轮保留了成功退出与交叉的真实消费行为，最宽假设仍仅估算整题改善 0.19%。本轮转向 HSD FGMRES 的两遍改进 Gram–Schmidt。第 241 轮正式剖析在 17 个模型上单列内积、向量更新与范数，累计 531.525 毫秒。把当题独占份额映射到第 248 轮固定双重复，假设省一半得到约 93.712 毫秒，全部免费也约为 91.324 毫秒。同批 HiGHS 为 90.342 毫秒。足以研究组合优化空间，真实候选收益需另测。[第 253 轮结项](../../2026-12-05-ipm-primal-first-assessment/evidence/postmortem.md) · [原生剖析原件](../../2026-12-04-hsd-diagonal-crash/evidence/startup-profile/runs.jsonl.gz) · [第 248 轮公开结果](../../2026-12-05-cholmod-width-one-trsv/evidence/public/report.md)

候选改为两遍经典 Gram–Schmidt，每遍用同一个未改向量批量求全部内积，再执行一次分面板组合更新，尽量复用已生成的基列。经典版本与原改进版本使用不同的浮点次序。先以现有 C++ 路径的宽精度内积、同一 FGMRES 搜索窗口和同一向量格式作为基础，检验轻量批量方案是否减少数据重复访问。后续并行化可以把每列的独立归约合并，当前只用固定 CPU 单线程验证。PETSc 的 GMRES 提供批量投影和二遍精化；Trilinos Belos 有迭代经典与改进 Gram–Schmidt；舍入误差分析要求处理数值秩丢失等条件。[本机正式内核](../../../../../include/solver/detail/ipm_coupled.hpp#L396) · [PETSc 正交化源](https://petsc.org/release/src/ksp/ksp/impls/gmres/borthog2.c.html) · [Trilinos Belos](https://trilinos.github.io/belos) · [Giraud 等再正交误差报告](https://cerfacs.fr/algor/reports/2002/TR_PA_02_33.pdf)

先用隔离程序取得固定公开 LP 的真实正交化调用，记录候选原向量和基列维度、实际两遍内积与更新、近线性相关及边界事件。用随机和实际切片分别检查范数、基正交性、分解关系、失败后输入恢复、原预算回调和非有限值。候选结果未经检查时不改原搜索列，退回同一个向量和原 MGS 路径。HSD 原五块真实残差、严格及 forcing 门、原 FGMRES 预算和原模型共同质量仍执行。先计入所有打包、守卫、回退和额外搜索造成的完整费用，独立样本通过后再考虑固定整题对照。候选始终独立于正式默认。

真实捕获及原生资格通过后冻结两臂严格 PGO 构建。候选和隔离重建正式对照均使用原配置快照，原正式程序保持为整题基准。候选的 20 次固定资格均满足原共同质量，所有未进入 FGMRES 的比较对都保留非计时轨迹。[候选构建](live/strict-candidate/proof.json) · [重建对照](live/strict-stock/proof.json) · [数值资格](live/qualification/proof.json)
