# 第182轮共享AAT缓存离线成本复核

建议优先回到覆盖默认主路径的更广热点；现有证据不足以优先继续16位局部行。分析只读取既有原件，新增求解0次、编译0次。

按每模型两次均值，墙钟改善37/91、数值改善19/91，两者同时改善16/91。全组模型均值的数值增量合计为69.988800毫秒。首门失败，不进行反序。

最大的数值增量来自：pilot87 +44.430毫秒、dfl001 +14.831毫秒、greenbea +8.066毫秒。这些名称仅用于描述，不进入求解策略。

90份可连接的符号统计中，U/T与数值百分比变化的Pearson相关为0.1481，与绝对数值变化为-0.0382；构造项数代理的log1p与数值百分比为0.0402。不能由这些弱关联推断硬件原因。

全部90份的行维数至多3657，局部行可用16位表示。保持32位pf offsets，投影额外共享常驻合计从9,345,016降到6,430,856字节，少2,914,160字节（31.18%）；单例最大节约403,120字节。这不是减少同等物理带宽，也不是进程RSS；原Ai/Map仍存在，每代仍有T次读取/乘加。

尚不能区分构造、索引/分支、数值内核和本机计时波动的贡献；未采集cache miss、内存带宽或逐模型缓存采用marker。后续若考虑16位，须先有现行默认路径阶段证据支持，仍按原同场采用门，不能由U/T或此次模型胜负选择路由。

[机器结果及逐模型均值](analyze-cost.json) · [复算脚本](analyze-cost.py)

来源SHA-256：

- r182_raw：`bdbf4d165289e78e16b8f49778c2b2076a2e152f46fef6eb7b17b136013d4568`；`C:\Users\ADMIN\AppData\Local\Temp\solver-r182-20261120\public\runs.jsonl`
- r182_summary：`eb20fde182e90c9a8418180b9eabf6a44924e2932829ae00cd3b9bf720d77074`；`C:\Users\ADMIN\AppData\Local\Temp\solver-r182-20261120\public\summary.json`
- r182_plan：`006667925f94d964ece533f83e1a00901c1d8bfd88046f34cbdfa35ed8e40633`；`C:\Users\ADMIN\AppData\Local\Temp\solver-r182-20261120\plan.json`
- r181_raw：`fe3a2d7c0ec1ac15ffef8a5069f42a32ad35c2c39ecb78abf79f2bea14278705`；`C:\Users\ADMIN\AppData\Local\Temp\solver-r181-20261120\observation\runs.jsonl`
- r181_summary：`fba210a23e8d477dead2c96925bf15a9f308f8eb8feca7c00811d1df4f2f4ebc`；`C:\Users\ADMIN\AppData\Local\Temp\solver-r181-20261120\summary-reanalyzed.json`
- r181_plan：`75c24adb53077a2ded0a032c75e667ce7a0a5a30d81b4a8bea4a165787d10fff`；`C:\Users\ADMIN\AppData\Local\Temp\solver-r181-20261120\plan.json`
