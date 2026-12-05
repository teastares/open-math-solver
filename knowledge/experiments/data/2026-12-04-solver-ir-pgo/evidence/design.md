# 第 228 轮 用独立合成数据训练 Clang IR PGO

第 226 轮 ThinLTO 的首批墙钟点估计快 0.61%，采用区间跨过持平线。第 227 轮正式版在固定公开 LP 上与 HiGHS 的端到端差距为 10.49%，变量界分离布局未改善四个关联乘积。第 228 轮扩大到自有求解器的多个编译热点，使用实际程序的分支和调用计数指导编译器优化。Clang 支持 IR 插桩、合并和重新编译。LLVM 的测试套件将训练输入与正式参照输入分开，开源约束求解器 STP 也公开了独立训练配置。[第 226 轮](../../2026-12-04-solver-thinlto/evidence/postmortem.md) · [第 227 轮](../../2026-12-04-native-bound-tail/evidence/postmortem.md) · [Clang PGO](https://clang.llvm.org/docs/UsersManual.html#using-instrumentation-profilers) · [LLVM 测试套件](https://llvm.org/docs/TestSuiteGuide.html#profile-guided-optimization) · [计数合并工具](https://llvm.org/docs/CommandGuide/llvm-profdata.html) · [STP 构建配置](https://github.com/stp/stp/blob/master/CMakeLists.txt)

CMake 支持默认关闭、生成计数、读取计数三种构建模式。候选范围为 12 个自有 C++ 编译对象和私有 AAT 数值入口的一个 C 对象。生成程序通过原 CLI 串行求解合成 LP，最终 Release 在这 13 个对象的编译命令中读取融合后的 LLVM 索引计数。第三方库沿用锁定来源和原配置。两图用同一 Clang MinGW 工具链和同一候选源码根，保持指令集和浮点配置。读取计数的构建把文件 SHA 写入编译命令指纹，并对过期计数映射报错。[隔离 CMake](../source/CMakeLists.txt) · [工具链验证](compiler/compatibility.md)

训练集在运行前冻结。包括环流网络、稀疏平衡、双侧不等式带和块耦合，四组各五个。固定整数种子和结构规格均由生成器给出。生成可行性来自各模型构造。数据生成步骤只使用自生成系数，之后读第 227 轮公开计划的模型身份，核对训练名称、字节 SHA 与这 91 个评测输入无交集。训练每题一遍，按原计数合并，固定保留全部原始计数及进程结果。[训练生成器](training/train.py) · [冻结训练语料](training/corpus.json) · [训练回执](training/training-proof.json)

正式评测使用无插桩的普通 Release CLI。按原 91 题、每臂两遍、同机单线程、共同质量、5 秒求解和 35 秒进程预算执行三组对照。候选完整非计时轨迹与正式版逐条比较，独立复算核对 35 批历史。训练耗时、构建耗时和正式求解耗时各自记录。
