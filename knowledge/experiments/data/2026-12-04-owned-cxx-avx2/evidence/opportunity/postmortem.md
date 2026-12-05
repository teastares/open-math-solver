# 第 236 轮结项分析

## 对照与成绩

第 236B 轮在 12 个自有 C++ 编译单元启用 x86-64-v3、关闭默认硬件 FMA，两份 PGO 和第三方库保持。Eigen 5.0.0 首次构建失败后，隔离覆盖仅回移上游三次 Packet4f 类型包装。补丁的通用 ISA 对照除时间戳外复现正式程序。生产范围内两组 CTest 各 27/27，22 次实际后端检查和 20 次数值资格通过。扩大到测试专用对象的矩阵保留 26/27，旧 Eigen 分配观察断言仍失败。[首版失败](../build/r236a/build-failure-proof.json) · [补丁通用对照](../build/r236b/generic-control-proof.json) · [生产范围测试](../native/ctest-scoped/scope-proof.json) · [扩展矩阵](../native/ctest-extended/proof.json)

同一台 CPU 用单线程完成 91 题三臂、各两次，共 546 次。固定共同质量与 5 秒求解、35 秒进程预算，三臂各 182/182。候选同批 182 条完整非计时轨迹与正式版一致，正式版 44 批历史各 182 条复现。每个实际子进程的线程环境均有原始记录。[得分](../public/report.md) · [现场原件](../public/runs.jsonl.gz) · [独立复算](../public/replay-proof.json)

候选端到端 SGM10 较同批正式版快 2.44%，数值求解加验算快 0.21%。配对移位墙钟比的 95% 区间为 [0.9992298243, 1.0001385563]，跨过持平线。预定性能门未通过，本轮未采用，也未进入反序或发布验证。同批正式版较 HiGHS 慢 11.21%，候选慢 8.49%。第 235 轮的同一正式程序同批慢 6.10%，两批使用的正式程序 SHA 相同。报告分别保留每批自身的 HiGHS 基线。[本轮汇总](../public/summary.json) · [第 235 轮对照](../../../2026-12-04-zen5-compiler-tune/evidence/public/report.md) · [正式产物复核](../closeout.json)

## 取舍

本轮 AVX2 覆盖解析接口、诊断输出、验算、方向迭代与稀疏适配等自有 C++，既有 CHOLMOD 和 OpenBLAS 机器码保持。2.44% 的端到端点估计同时含启动、文件读取、数值求解和报告输出。数值窗口仅变化 0.21%。间隔估计与窗口拆分不足以把点估计归因给单一数值内核。后续算法候选继续沿用正式 R230，先在已有仿射及校正方向上筛查可复用的真实工作量。[阶段剖析](../../../2026-12-04-current-release-phase-profile/evidence/report.md)

现场运行以 546/546 成功退出，后续分析从同一份计划和原件散列恢复，三个运行阶段保留各自的进程回执。未重新执行已完成的计时。[运行回执](../public/run-proof.json) · [分析回执](../public/analysis-proof.json) · [重放回执](../public/replay-proof.json)
