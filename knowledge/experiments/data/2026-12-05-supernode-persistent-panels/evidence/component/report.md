# 第 252 轮双库 C++ 组件核验

固定 BLASFEO 0.1.4.3，在原 Clang/MinGW 上成功构建 Haswell 静态库并与锁定 OpenBLAS 同进程链接。实际符号证明通用 BLAS 符号来自 OpenBLAS，BLASFEO 原生矩形分解和正反回代符号来自候选库。[配置](../build/configure.log) · [构建](../build/build.log) · [符号与二进制凭证](proof.json)

第一次宽度测试在非四倍数宽的高矩形上失败。独立诊断显示，最大因子误差达到 0.0178038。锁定实现的下三角打包余数路径只触及对角方角，漏写该组列下方的有效值。隔离代码用公开面板索引补写这些尾项，同时保留原始输入供回退。[首测输出](runtime.log) · [分尺寸诊断](diagnose.log) · [锁定打包代码](https://github.com/giaf/blasfeo/blob/5cb0a065895479e7dc54c1771fec48548aec0746/auxiliary/d_aux_lib4.c#L1758) · [修正 C++](../../source/panel_api_tail.cpp)

修正后通过 48 组正定面板、96 组正反回代、3 类非正或非有限主元拦截。相对 OpenBLAS 的最大因子差为 6.66e−16，已知解回代最大误差 4.44e−16。组件保留原输入供正式失败路径重新执行。该结果覆盖面板接口，真实矩形完整分解、后代更新、三路回代总成本以及公开 LP 速度待验证。[修正后的输出](tail-runtime.log) · [真实尺寸费用边界](../economics/report.md)
