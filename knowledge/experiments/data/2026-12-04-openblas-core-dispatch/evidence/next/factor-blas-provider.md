# 第 233 轮候选 · 只替换 AAT 分解内的稠密内核

## 目标和最小作用域

在一份私有双精度实数 CHOLMOD AAT 试验 worker 中，继续使用已支付的 CSC、NATURAL 符号、超节点列数与行跨度、矩形装配、后代顺序和临时工作区。只把数值分解内的 DSYRK、DGEMM、DTRSM 和 DPOTRF 绑定到一个独立的串行 LP64 函数表。候选为 AOCL-BLIS Zen5 与 AOCL-LAPACK，标准为同一份 C++ 回放器内的正式 OpenBLAS。三次 CHOLMOD solve2 保持正式 OpenBLAS。候选按编译目标和已验证的 CPU 能力启用，不读模型名、不对公开题调尺寸阈值。阶段耗时需计入供应商初始化、装配、分解、已有因子校验、三次原回代和实际恢复。 [CHOLMOD 数值 worker](https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/v7.14.1/CHOLMOD/Supernodal/t_cholmod_super_numeric_worker.c) · [HiPO 稠密块阶段](https://arxiv.org/html/2508.04370v1#S4.SS4) · [AOCL-BLIS Zen5 初始化](https://raw.githubusercontent.com/amd/blis/master/config/zen5/bli_cntx_init_zen5.c) · [AOCL-LAPACK](https://github.com/amd/libflame)

R231 改的是同一 OpenBLAS 下的块分解顺序，236 对暖分解加回代仅快 0.80%。R232 改整个进程的 OpenBLAS 派发，会同时影响回代；235 对共同合格时，分解快 8.40%，回代慢 4.95%，另有 1 个窄结构的常量右端超门。早期 Windows 内核工作修复越界和误算；R138、R145、R146、R188、R189、R196、R223–R225 分别改符号合并、面板布局、分解顺序、散写或工作区。它们均未验证这四个分解调用使用独立的 Zen5 供应商、其余算子保持原版的路径。AMD 的 GEMM 单核文章只用于提出厂商候选。 [AMD 小形状 GEMM 技术说明](https://www.amd.com/en/developer/resources/technical-articles/2025/aocl-blas-boosting-gemm-performance-for-small-matrices-.html)

## 91 题的收益上限

第 219 轮数值分解独占 2.013389 秒，占已记录独占时间 24.68%。逐模型将该阶段比例乘以第 230 轮反序的每次实际数值时间，再从原墙钟扣减假定节省的费用，重算 182 条 SGM10。同批候选是 96.418361 毫秒，HiGHS 是 90.382872 毫秒。

| 数值分解变化假设 | 整题 SGM10 | 相对第 230 轮 |
| --- | ---: | ---: |
| 套用 R232 实测的每模型分解比率，保留原回代 | 94.909287 ms | 快 1.5651% |
| 数值分解全段省 20% | 92.720243 ms | 快 3.8355% |
| 数值分解全段省 30% | 90.857597 ms | 快 5.7673% |

在这个静态成本模型中，追平需要整段数值分解约省 32.54%。这些是历史投影。建议先用真实快照看是否有覆盖广的 15%–20% 分解收益，再投入整题；这是立项参考，原采用门不变。 [复算数据](projection.json) · [复算脚本](project.py)

## 一次原生探针与 ABI 后备

先固定供应商版本、源/库 SHA、LP64、串行模式和实际符号来源。Windows 可用厂商文档支持的 clang-cl C 桥单独链接供应商库，导出仅含 int32、double 和调用方缓冲指针的 API，禁止跨运行库传递分配所有权。对 MinGW 调用方逐项验证字符/枚举参数、列主布局、LDA、alpha/beta、三角区写入、非紧凑跨度和 INFO；确认实际动态导入朝向 AOCL，避免库内误回退到 OpenBLAS。保持同一个测量 launcher 与相同样本，分别用可验证的进程或私有函数表进入两臂。 [AMD Windows 链接说明](https://docs.amd.com/r/en-US/68552-AOCL-api-guide/Linking-on-Windows)

若障碍只在 LAPACK 接口，后备先用 AOCL 的 C BLAS 处理三个更新调用，DPOTRF 留在原 OpenBLAS。R187 三个显式 BLAS 窗口约 0.628/2.095 秒，实际省时需打折，因此用真实窗口先判断是否还有足够上限。若连 C BLAS 用可验证的 LP64 ABI 也接不通，就保留计划，该轮不以换全进程 OpenBLAS 架构冒充此实验。

## 正确性与退出

使用 R211 归档的 236 对实际矩形与 708 路原 Schur 坐标右端，基线逐位复现原参考，候选逐路检查真正的 CCᵀx−b 及原矩形上界缩放的 1e−9 残差门。保留 R232 的失败原件及不同位模式，不按实例绕开。分别重放 R224 的 13 个真实矩形负移位失败及同一真实宽块第 65 列零行注入，核对原状态、失败主元、快退与重算前缀的保留列数、清零区、原值恢复后的三路残差。可用固定小夹具分别触发 BLAS 整数越界、非有限值和资源拒绝，确认没有把它们当作普通非正定。INFO 正值仍映射原 L->minor，负参数返回和预算终止单独保留。

将失败恢复从完整未修改矩形重新进入既有 worker，即时记入候选费用。不得在部分破坏的面板上改用原函数、放宽最终方向真验或吞掉预算。共同质量和回退合同通过且计入冷初始化与暖稳态后才考虑同资源公开 LP。此材料只含已归档证据和测前设计，未拉取、构建或计时依赖。

