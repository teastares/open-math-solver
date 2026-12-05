# 第 263 轮公共 DGEMM 输出分块：隔离正确性证据

本目录仅为候选原型，生产文件及库未修改。实际计算通过锁定 OpenBLAS 0.3.33 的公共 `cblas_dgemm` 完成。这里没有性能结论，未运行 LP，也未把工作提交给并发执行器。

## 接口与资格

`solver_r263_dgemm_nt_tiles(const solver_r263_gemm*, unsigned tasks, solver_r263_executor)` 返回 1 表示完成，0 表示拒绝且未写输出。空执行器顺序调用；非空执行器必须保证拒绝前没有执行任何任务、成功返回前所有任务已结束。本轮仅验证空执行器和一个明确拒绝的执行器，未证明并发安全性。

候选限列主序 NT、alpha=1、beta=0、2≤M≤192、N≤实际 R、2–8 个任务；本轮实际 P/Q/R=192/384/43472，M/N 展开为 16/2。检查串行 Cooperlake、USE_LOCKING、默认舍入、异常屏蔽与 FTZ/DAZ 关闭。各子调用保留完整 K、原 lda/ldb/ldc；非末条带是 6 列的倍数，末条带保留原余数。所有子调用 MNK>1,000,000，并用实际动态 permit 再次确认 packed 路径。总 MNK≤2^53，使 permit 中的双精度整数乘积精确。输入与输出地址包络不得重叠，索引和地址溢出均拒绝。

## 保序依据

真实通用 driver 是 DYNAMIC_ARCH 构建，配置定义 CORE2，未定义 COOPERLAKE，因此首个 M 块按 6/2/1 列调用动态内核，而不是源码架构专用分支的 12 列。M≤P 使每个 K 段只有一个 M 块。K 分段只依赖原 K、Q=384 和 M 展开 16：余数≥768 时取384；384<余数<768 时取向16对齐的半段；否则全余数。候选保持这些 K 段及每个输出所在的原 6/2/1 调用形状，保留每输出的运算顺序；只改变不同输出之间的执行次序。

beta=0 的实际内核只写正零，不读取原 C。每个输出只被一个条带清零和更新，填充区不属于任务。原及候选 A/B 均只读。分块边界与派发守卫是本项目根据实际源码推导的条件，并非把数学上独立直接等同于任意浮点分块逐位相同。

来源均在工作区：

- `build/openblas/openblas-0.3.33/src/solver_openblas_build/driver/level3/level3.c`
- `build/openblas/openblas-0.3.33/src/solver_openblas_build/interface/gemm.c`
- `build/openblas/openblas-0.3.33/src/solver_openblas_build/kernel/x86_64/dgemm_kernel_16x2_skylakex.S`
- `build/openblas/openblas-0.3.33/src/solver_openblas_build/kernel/x86_64/dgemm_small_kernel_permit_skylakex.c`
- `build/openblas/openblas-0.3.33/src/solver_openblas_build/kernel/x86_64/dgemm_beta_skylakex.c`

## 实际验证

最终 [attempt3/attempt.json](attempt3/attempt.json) 保存全部编译、链接、运行命令和返回值；同目录保留各源文件快照、对象、程序和链接图。实际提供程序归档 SHA256 为 `01d0ca12e7bcee0ec1102afafd08156cf5df2d5cb06e39db26c20de08cc4a577`，没有链接 HiGHS 或其他 BLAS 库。

72 组 accepted 夹具共 2,863,451 个有效输出元素全部逐位一致。覆盖 M 的16种余数和15/16/17、31/32/33、191/192边界，K含31/32/33、341/342、383/384/385、767/768/769、1024及4096，N保留0–5余数，任务数2/4，多种基址偏移和leading padding。数据包括随机有限尾数/指数、正负零、次正规、极大有限值、无穷和带载荷NaN。原输入及其填充未改变，输出填充/canary未改变；原调用与顺序分块的 IEEE 异常标记一致。另8组小整数数据逐元素与独立整型累加参考一致。

22组拒绝请求均未改变实际输出，包括退化维数、不支持的系数或线程数、无效stride、空输入、地址重叠、非默认舍入、FTZ/DAZ、执行器拒绝，以及三种历史外部 DGEMM 形状。这里使用 canary，不包含虚拟内存保护页测试。

首次 [attempt1/attempt.json](attempt1/attempt.json) 仅编译失败：参数读取 helper 未定义实际库启用的四种 BUILD 类型，未运行数值。补齐后 [attempt2/attempt.json](attempt2/attempt.json) 通过72组及21拒绝。随后收紧总 MNK≤2^53 并补一组拒绝，attempt3全通过。没有删除或覆盖失败尝试。

## 覆盖与去向

成本代理最初在外部 DGEMM 中选出三种形状：(113,63,202)、(176,33,202)、(149,65,110)，各出现两次。三者总 MNK 均小于2,000,000，无法拆成两个各超过1,000,000的 packed 子调用，因此最终保守域在这批历史外部 DGEMM 的可用覆盖为0。不能把初筛的6调用或7.69%浮点工量代理写成可加速覆盖。

本候选停在顺序正确性证据，未计时、未接入生产、未验证其他处理器或矩阵转置组合。父任务的主要投入仍是宽 DPOTRF 的原生输出条带。另一可独立研究的通用边界是同一 CHOLMOD 后代的完整 DSYRK 与完整 DGEMM：两调用输出不相交，原形状不变；需要主线程提前验证整数转换和既有 blas_ok，任务内部避免读写共享 Common，全部完成后再按原序散加。此处仅是静态建议，未实现。
