# 第 225 轮结项 后代相对行映射与连续散减

HiPO 在符号阶段保存相对行索引和连续段，数值阶段直接取用。PaStiX 的块更新从已排过序的块得到目标偏移。锁定的 CHOLMOD 在每次后代更新中生成相对行映射。其串行左看调度可把同一后代依次挂到多个祖先，因此本轮以实际的目标超节点和后代配对重放，保持原来的 BLAS 用法及散减顺序。[HiPO 论文](https://arxiv.org/html/2508.04370v1#S4) · [HiPO 符号源码](https://raw.githubusercontent.com/ERGO-Code/HiGHS/v1.15.1/highs/ipm/hipo/factorhighs/Analyse.cpp) · [PaStiX 更新源码](https://solverstack.gitlabpages.inria.fr/pastix/core__zgemmsp_8c_source.html#l00306) · [锁定 CHOLMOD](https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/v7.14.1/CHOLMOD/Supernodal/t_cholmod_super_numeric_worker.c)

## 结构重放

第 196 轮的 90 个真实符号结构共享固定的列和行索引。按原链表派发重建后代更新，再独立按有序行段、二分定位及插入次序重建，14,800 个静态更新和 321,081 个映射槽均逐项一致。把第 187 轮的实际成功及失败范围映回结构后，1,950 次分解涉及 466,334 个更新，包含 42 次失败中的 7,763 个前缀更新，并逐项核对 SYRK、GEMM 账本。首代后可缓存 97.27% 的映射构建槽。扁平 32 位索引加边界的单模型峰值约 270 KB，混合索引与段编码约 250 KB。原矩形 AAT 装配仍需面板映射。[结构复算](structure/relative-map-report.md)

## 从局部开销到全题

复用第 189 轮已记录的固定 91 题诊断。纯映射窗口累计 15.6999 毫秒，逐题全部扣除后，原批墙钟 SGM10 只改善 0.142%。把同模型的观测窗代入第 224 轮两次重复，乐观改善约 0.164%，低于沿用的 1% 研究门槛。两轮 91/91 逐模型数值分解调用数相同。第 224 轮实际测过分解总阶段，本轮移植的是第 189 轮的子阶段费用，可作为择路参照。[历史及跨批复算](cost/analysis.md) · [第 189 轮诊断](../../2026-12-03-aat-update-observation/evidence/analysis.md)

原散减累计 0.2561649 秒，按第 224 轮墙钟计，假设全部免费可改善 2.422%。仅靠散减改善达到 1% 需要省掉原散减费用的 41.38%。真实三角与矩形尾部总计 451,557,410 个写槽，长度至少 4 的区间触及 60.15%。按第 195 轮实际 SSE2 几何与短段合并规则，约 237,976,932 槽进入完整四元素组，仍新增 41,741,892 次列区间访问。将每个模型旧散减费用按槽位均摊，假设这批向量槽的费用减半、纯映射完全免费，并忽略缓存与额外区间成本，移植到第 224 轮的墙钟投影为 0.764%。第 195 轮关闭剖析的实际候选整题慢 0.4535%。本轮结束单独的跨代映射缓存及同类连续散减候选。[分段费用场景](segment-economics.json) · [第 195 轮实际对照](../../2026-12-03-aat-segment-scatter/evidence/analysis.md)

本轮复用历史公开 LP 原件完成诊断，无新求解批次或生产内核改动。第 215 轮正式版沿用第 224 轮最新同批成绩，双方均为 182/182 达标，正式版墙钟 SGM10 慢 11.09%。另复算了第 211 轮候选热因子与排序准备成本，支持暂缓扩大第 212 轮的排序探测。现有锁定工具链已用独立 C++ 夹具验证 ThinLTO 对象能与原生静态依赖混合链接并运行，可用来选择覆盖多个 C++ 调用边界的下轮构建对照。求解器上的性能仍待正式对照。[排序成本与变量界候选方向](next/ordering-economics.md) · [最新可比公开 LP](../../2026-12-04-aat-lower-panel-clear/evidence/public/report.md) · [编译器夹具](next/compiler/link-proof.json) · [Clang ThinLTO 文档](https://clang.llvm.org/docs/ThinLTO.html) · [归档清单](../manifest.json)
