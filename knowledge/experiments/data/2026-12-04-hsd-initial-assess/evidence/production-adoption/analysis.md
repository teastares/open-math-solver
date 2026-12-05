# 第 207 轮 正式采用

正式求解器复用同一份齐次 Newton 编译对象，正式内点法静态库与正常命令入口均使用该对象。核对了原参测候选对应的编译选项、直接链接对象的顺序及外部库顺序。以最终正式源码重新构建后，程序与参测候选只相差两个 PE 时间戳字段。
[链接顺序与编译选项](release-link-sequence.log) · [采用后的 CMake](CMakeLists.adopted.txt) · [正式构建图](release-build.ninja.gz)

最终安装到 build/release/solver.exe 的程序与第 207 轮通过两批公开对照和六阶段验证的原候选逐字节一致。发布程序的 SHA-256 为 e4d00a54351d36387fca0301e49d4ef1ae05d134e12208a992a4efcfe1b544ec。正式来源共 157 份，CTest 27/27 通过，Ninja 干运行无需重建。
[发布与源码核验](release-proof.json) · [参测原件](../binaries/solver_hsd_initial_assess.exe.gz) · [正式重建原件](normally-rebuilt-solver.exe.gz) · [CTest 日志](release-ctest.log) · [Ninja 核验](release-ninja-dry.log)

原六阶段最终完整公开集候选与 HiGHS 各 91/91 达标。端到端 SGM10 分别为 0.102512634 秒和 0.090947181 秒，正式发布的候选慢 12.72%。
[六阶段结项](../official/closeout.json)

先前普通库链接的独立程序在其公开首批未通过采用门，该次计时原件保留在对应目录。
[先前库链接尝试](../production-library-link/analysis.md) · [当前归档清单](../../manifest.json)
