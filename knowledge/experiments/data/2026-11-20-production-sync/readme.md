# 2026-11-20 生产 C++ 同步证据

本次迁入小型原始 Schur 显式能力，默认关闭，未进行新的公开 LP 性能实验。[完整来源与结果](migration.json)绑定正常 CMake 生产目标、139 份代码与依赖文件散列、22 项 CTest 以及当前标准程序。`source/` 是本次冻结快照，后续实现仍维护正式 src/include/tests；`production.patch` 以提交 06b06c5 为已跟踪文件的基线，新文件在快照中。

数值核与 R175 原件逐字节一致。首轮全量测试构建因 Windows 导入函数地址不能 constexpr 而失败，修正仅涉及新测试的函数指针声明。保留 [首次构建](build-first.log)、[首次测试源码](test_small_primal_schur-first.cpp)、[最终构建](build.log)及[完整回归](ctest-first.log)。首次实际完整 CTest 为 22/22，18.04 秒。原生输出、175 组 IPM 内核、63 组独立方向、6144 个右端、38 个预算前缀、73 项 CLI 和 88 项协议测试均在 [CTest 原件](ctest-detail.log)。该原件包含本地编码日期和 UTF-8 子进程输出，按字节原样保存。

最终直接 CLI 核验 16 次；两次核对器自身的预期错误产生的 12 次夹具运行也完整保留，总计 28 条原始记录。第一处误包含四项计时，第二处误期望未触发回退时输出标记；均未改 C++ 数值实现。见 `check-first.py`、`check-second.py`、对应 `cli-check-*` 和三份 `cli-attempt*-records.jsonl`。最终 [CLI 核验](cli-proof.json)证明四个原入口与旧发行件非计时逐项一致、开启能力与原候选逐项一致，并验证正式诊断及旧私有环境变量不再控制算法。

来源审计首次遇到 CTest 混合日志编码，失败原件保留在 `audit-first.py/.log`，后续对子进程 JSON 行严格按 UTF-8 解码。工具子代理初次测试未预先重定向日志，[尝试记录](tool-validation-attempts.json)明确该限制；最终完整 CTest 已提供 88 项协议测试原始通过日志。

本次为可选能力迁移。原公开全套统计仍未通过默认速度采用门，原评分及统计结论不变。最新维护说明和变更见上层生产同步正文及 changelog。
