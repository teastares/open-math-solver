# 下一轮 热分解上的同库对照

连续两轮的廉价启动候选都保持全集达标，均多做真实分解，墙钟收益集中且统计区间跨过持平线。将优先检查热分解窗口。在现有 CHOLMOD 真面板中，单线程 `DPOTRF` 对不同三角方向走不同内核。先隔离同一锁版 OpenBLAS 的 `DPOTRF('U')`，只在几何上为方形的宽面板尝试，并计入两次有效三角搬运、清零和失败恢复。完整因子与三路右端验收沿原范围和真残差门。[锁版入口](https://raw.githubusercontent.com/OpenMathLib/OpenBLAS/v0.3.33/interface/lapack/potrf.c) · [上三角实现](https://raw.githubusercontent.com/OpenMathLib/OpenBLAS/develop/lapack/potrf/potrf_U_single.c) · [下三角实现](https://raw.githubusercontent.com/OpenMathLib/OpenBLAS/develop/lapack/potrf/potrf_L_single.c)

历史阶段窗投影显示，宽 POTRF 快 20% 只对应整题约 1.64% 改善，下一轮验证收益大小和精度覆盖，继续寻找能覆盖更多矩形的分解方案。可独立对照 SPRAL SSIDS 正定 Cholesky，保持物理消元顺序，显式 Gram 装配、分解、三路回代全部计费。[既有宽块真回放](../../2026-12-04-left-looking-aat-potrf/evidence/full-replay/readme.md) · [SPRAL SSIDS 原接口](https://ralna.github.io/spral/_build/html/C/ssids.html)
