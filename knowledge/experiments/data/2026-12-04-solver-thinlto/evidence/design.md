# 第 226 轮 只在正常求解器自有目标上启用 ThinLTO

第 225 轮的工具链夹具已用 Clang 23.1.3 验证 Windows COFF 可把 ThinLTO C++ 归档与原生静态依赖链接到同一可执行程序。LLVM 的论文与文档描述了如何使用模块摘要选择跨模块函数导入，开销主要在构建时。第 219 轮正式剖析同时记录了 KKT 分解外层、正规方程外层回代、齐次点评估和其它分散于自有目标的费用。本轮检验跨模块编译是否能在这些路径上减少执行开销，收益以完整公开集为准。[ThinLTO 论文](https://doi.org/10.1109/CGO.2017.7863733) · [Clang 选项](https://clang.llvm.org/docs/ThinLTO.html) · [静态库选项传播](https://cmake.org/cmake/help/latest/policy/CMP0099.html) · [第 225 轮链接夹具](../../2026-12-04-aat-relative-map-economics/evidence/next/compiler/link-proof.json) · [第 219 轮剖析](../../2026-12-04-current-release-phase-profile/evidence/report.md)

只在显式开启 `SOLVER_ENABLE_THINLTO` 时，向 Clang MinGW Release 的自有 C++ 目标附加 `-flto=thin`。范围是核心模型与数值验收、PDHG、稀疏 LU、Normal、增广多前沿适配、内点共享对象、IPM 静态库、单纯形、HiGHS 适配器和 CLI，共 10 个编译目标、12 个 C++ 对象。普通 `solver` 链接边明确使用锁定 LLD 和 ThinLTO，引用这些静态库的项目测试继承实际链接参数。原生 C 数值内核、外部 BLAS、HiGHS 和其它第三方目标继续使用同一锁定输入和原有编译配置。HiGHS 自己的发布源码在构建静态库时默认关闭 IPO，使用者需要显式决定最终链接方式，本轮未设置全局 IPO。工作流选项默认关闭，不改变正常构建入口。[HiGHS 1.15.1 构建源码](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/CMakeLists.txt#L341-L390) · [隔离 CMake](../source/CMakeLists.txt)

保持原 CPU 指令集、浮点选项、算法、精度、时间预算、线程和 HiGHS 参照程序。先核对真实 Ninja 编译与链接、对象格式、静态库成员及平台导入，再用正常 CTest 和同机小规模验收核对非计时轨迹。正式对照为固定 91 题每组两次、三组 546 次，保留所有失败与惩罚，独立复算查核 33 批正式轨迹。通过首批采用门才做反序批，公开集合和门槛不因候选而调整。
