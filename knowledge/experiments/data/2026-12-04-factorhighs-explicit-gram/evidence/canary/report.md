# 第 244 轮原生canary复算

独立复算 4/4 进程通过，正式隐式逐位因子 4/4。CHOLMOD 与 FactorHiGHS 显式实际覆盖 4 与 4 世代。

FactorHiGHS 实际内部逆排列与原坐标不同的世代有 4，合计实报 0 次扰动。
