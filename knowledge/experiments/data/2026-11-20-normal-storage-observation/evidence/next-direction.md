# 下一方向：缩小Normal已有Entry

当前[Normal](E:/Documents/codes/solver/src/normal_cholesky.cpp:399)仍是两个int64_t字段组成的Entry（当前目标16字节），R160的定长边界映射与外层AMD邻接压缩没有覆盖Normal.columns。原构造在收集Entry之前已无条件要求dimension和inputnnz均不超过2^24；row来自非负的局部dual序号，source来自已验证CSC槽，最大均为2^24−1，Entry中无负哨兵。因此signed32可覆盖**当前全部可接受域**，不需要额外经验阈值或当前不可达的64位bank；保留既有拒绝边界，并用编译期预算可表示性保护防止未来静默截断。公开Index、外部坐标、Eigen和CHOLMOD_LONG接口继续64位。

替换已有记录后，E项逻辑负载可由16E降到8E；反复访问点是Normal右端形成和原始变量恢复（当前1053、1090、1144行），构造排序、Gram读取与ordered副本也受影响。原列/项顺序、数值表达式及预算点可保持；但每列vector元数据、capacity、系数数组和因子不会同时减半，CHOLMOD主体与rectangular_sources也不会自动变快。实际访存和收益尚未测量，不能由此声称带宽或速度翻倍。

限定检索的设计、changelog和既有报告中未见同一Entry缩宽记录：R135改读取布局/回代，R174加系数及映射，R180/182加T/U目标缓存；这里是替换现有工作集。[锁HiGHS](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/util/HighsInt.h)显式区分32/64位HighsInt（本机构建HIGHSINT64=OFF），[锁Eigen](https://gitlab.com/libeigen/eigen/-/blob/5.0.0/Eigen/src/SparseCore/SparseMatrix.h)区分逻辑Index与有符号StorageIndex，作为边界参照。完整源SHA和限制见[next-direction.json](next-direction.json)。本次仅只读研究，未实现、编译、测试或运行求解。
