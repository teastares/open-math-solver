# 第 258 轮复盘

私有 CHOLMOD AAT 仅在已核验单线程 OpenBLAS 派发的宽度一面板采用正正规主元的平方根，并以一次倒数按原顺序缩放尾列。236 份矩形和 13 份故障回放均逐位通过。含分解、检查和三路回代的累计冷、暖窗口分别快 2.47% 和 0.55%。20 对合成 LP 的非计时报告逐项一致，三个相关 C++ 回归通过。[原生实测](native/report.md) · [隔离 C 源](qualification/worker.patch) · [合成回归](qualification/synthetic.json) · [项目回归](qualification/regression.json)

固定 91 个公开模型各跑两遍，原正式、候选和 HiGHS 各 182/182 达标。182 次候选非计时报告全同，正式版与 51 个历史批次各 182 次一致。独立进程逐项复现整题计分。[公开报告](public/report.md) · [独立复算](public/replay-proof.json)

端到端 SGM10 为正式 96.241、候选 96.266、HiGHS 90.554 毫秒。候选点估计慢 0.03%，数值耗时慢 0.12%。模型配对移位比 95% 区间 [0.999971594, 1.000038053] 包含持平，结束本轮。正式版在本批较 HiGHS 慢 6.28%。[全部公开原件](public/runs.jsonl.gz) · [采用决定](closeout.json)

54 个模型的均值墙钟下降、37 个上升。按过去的逐题分解费用折算，暖回放中的因子收益只对应 0.116 毫秒整题 SGM10，冷回放约为 0.378 毫秒。实际整题尚未稳定识别出这部分收益。后续优先核对宽面板的既有数值和打包能否复用，从原生实际费用筛选。[整题差值](public/paired-cost.json) · [阶段费用投影](native/wall-sensitivity.json)
