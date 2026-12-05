# 下一方向的只读证据：先量化Normal回代临时存储

本文件仅记录研究依据，不实现工作区、不运行微测或LP，也不改变第182轮评分。第182轮未通过采用门，已恢复145份父源码及可信C80程序；[恢复证明](C:/Users/ADMIN/AppData/Local/Temp/solver-r182-20261120/restoration-proof.json)中的源清单本次只读逐项核对一致。建议先量化两处存储准备/释放与初始化成本，再决定是否值得实现显式工作区。

## 已测范围

第178轮附加剖析实际完成182个过程、91对可用，两侧完整非计时结果等于各自主批次。baseline的数值总时长为8.6046513秒；`normal_solve`为6390次，覆盖90个模型，独占0.8490341秒，占总时长9.8672%。其inclusive为1.180709秒，包含独立记录的`cholmod_solve` 0.3316749秒，不能再重复相加。[已有完整分层账本](E:/Documents/codes/solver/knowledge/experiments/data/2026-11-20-leaf-normal-production/evidence/profile/summary.json)

这些是steady_clock阶段墙钟，不是硬件CPU采样。**0.8490341秒不是分配耗时，9.87%不是可省比例。** 该独占项还包含Schur右端形成、原始变量恢复、LD算术、索引、转换和检查。当前相关`solve_worker`正文与第178轮冻结源码按归一化LF文本逐字符相同；文件级变化包含后来增加的显式只读getter。两份源码SHA、profile/plan SHA和正文SHA见[机器可读证据](C:/Users/ADMIN/AppData/Local/Temp/solver-r182-20261120/next-direction.json)。本文件没有拿第179轮端到端时间当作新的分层测量。

## 两个具体位置

1. [reduced_rhs构造](E:/Documents/codes/solver/src/normal_cholesky.cpp:1024)使用`std::vector<long double>(retained)`，语义上值初始化；随后[逐行完整覆写](E:/Documents/codes/solver/src/normal_cholesky.cpp:1028)，全部成功后才开始G贡献累加。若读取失败，调用直接返回，不提交方向。编译器是否已经消除初始化必须看实际二进制，不能仅从语法认定存在一遍memset。
2. [permuted构造](E:/Documents/codes/solver/src/normal_cholesky.cpp:1082)使用`Eigen::VectorXd(retained)`；随后按已验证的双射inverse，[逐行窄化并覆写所有排列坐标](E:/Documents/codes/solver/src/normal_cholesky.cpp:1086)，完成后才进入CHOLMOD。锁定Eigen仅在显式初始化宏启用时做额外初始化，不能把这第二处也称为“归零”。

潜在工作区只复用存储容量，逻辑负载为`retained*(sizeof(long double)+sizeof(double))`；每次仍按原顺序完整重写当前数值，不跨调用复用RHS、系数或方向。仍使用原`solve2`与原检查。旧`solve(vector&)`只有完整成功后原子提交；`solve_into`写入尚未提交的临时输出，原有别名和失败合同必须保持。驻留更久可能提高与factor/CHOLMOD工作区共存的峰值，因此也不是“零内存成本”。

## 锁定HiPO的一手参照

依赖锁为HiGHS 1.15.1。[Iterate::res/ires成员](E:/Documents/codes/solver/build/release/_deps/highs-src/highs/ipm/hipo/ipm/Iterate.h:32)把残差存于求解对象；[refine局部工作区](E:/Documents/codes/solver/build/release/_deps/highs-src/highs/ipm/hipo/ipm/Refine.cpp:10)在有界循环外构造correction/temp，在循环内clear和赋值复用。该源码同时仍在`computeOmega`创建abs_prod临时数组，因此这里只借鉴生命周期原则，不声称HiPO无分配或能由此证明我方收益。实际文件SHA和行号均保存于JSON；官方来源为[Iterate.h](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/hipo/ipm/Iterate.h)、[Refine.cpp](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/hipo/ipm/Refine.cpp)。

## 既有失败的约束

- 第135轮改变CHOLMOD回代复制，6390次只测到约3.84毫秒减少，未通过采用门；不是本方向的收益证据。本次只研究C++两个存储点，保留原CHOLMOD回代。[第135轮原报告](E:/Documents/codes/solver/knowledge/experiments/data/2026-11-15-normal-layout/evidence/report.md:33)
- 第127轮输入交接、第174轮矩形系数复用、第180/182轮目标缓存均不能因“少复制/少索引”就推定提速。本方向不改变输入所有权、不保存T/U索引、不跨世代缓存系数。
- 第179轮叶映射只实际参与5模型且未过门；不能把它的时钟差归因为这个尚未实现的工作区。

## 后续先做的量化

先在原数值路径上分别核实两点实际分配/释放次数、请求字节、存储准备与初始化费用及峰值，并检查优化后二进制或CPU栈。必须把观测本身费用和失败保留，保持原LP及非计时轨迹合同，不能从源码推算12780次真实分配。如果分配/初始化份额不足以支持净收益，就停止该方向。量化完成后才决定显式workspace设计与预算、所有权和并发边界；当前没有新增速度结论。
