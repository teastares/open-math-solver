# 第 167 轮 对偶单纯形行式定价

自主冷启动原实现用 BASICLU BTRAN 计算表行方向，随后用列式遍历所有非基非固定列。候选在原 BTRAN 有限检查中收集精确非零行，复用 CSC 验证时的行度。估算行遍历、触列上界、排序和两遍 Harris 的工作量。若行路径更省，首次建立稳定的行邻接，后续只从精确非零行查找结构列与逻辑单位列。按升序遍历行，保证同一列的宽精度乘加顺序；触及列按原列序接受原两遍 Harris。稠密路径沿用 CSC，目标更新仍读取完整表行，未触及列为零。实际 FTRAN、原模型验算、原绝对预算和步骤计算不变。 [定价算子](source/include/solver/detail/dual_row_price.hpp) · [单纯形接线](source/include/solver/detail/warm_cleanup.hpp)

Hall 与 McKinnon 的修正单纯形研究讨论了 BTRAN 方向超稀疏时的行式 PRICE。HiGHS 使用行式稀疏矩阵和非零支撑，以减少乘积访问。本轮的分派按当前已知支撑与结构工作量计算，定价未自行截断小系数。多翻界留待后续独立验证。 [Hall 与 McKinnon](https://www.maths.ed.ac.uk/hall/HyperSparsity/HyperSparsityOctober2002.pdf) · [HiGHS 行式定价](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/util/HighsSparseMatrix.cpp#L1390-L1529) · [Huangfu 与 Hall](https://arxiv.org/abs/1503.01889)

独立 C++ 比较 3,072 组实际表行值和零符号，包括 35 个预算中断前缀；集成层 12 组按位复现换基轨迹和终点，323 个预算中断前缀通过。候选与恢复版都经正常 CMake 重编译及 21 项回归。首次独立组件的夹具编译和动态运行库问题保留原日志，修正后通过。 [独立组件](test_dual_row_price.log) · [集成组件](test-pricing-integration.log) · [候选回归](ctest.log) · [恢复回归](restored-ctest.log) · [真实接线](smoke.json)

## 固定公开对照

91 个模型，每侧两次，三侧单线程、seed 0、5 秒求解与 35 秒进程上限，自主冷启动共用 64 步。失败按原协议计入 5 秒数值和 35 秒墙钟。定价计时包括一次索引构建。所有实际冷启动与第 152 轮已发布历史核对，另用哈希对照内核两遍 Harris、入离基、步长和实际 FTRAN 主元轨迹。 [首批冻结计划](plan.json.gz) · [首批原始记录](public/runs.jsonl.gz) · [首批复算](summary-reanalyzed.json) · [反序冻结](confirmation-plan.json.gz) · [反序原始记录](confirmation/runs.jsonl.gz) · [反序复算](confirmation-reanalyzed.json)

| 批次 | 列式达标 | 行式达标 | HiGHS 达标 | 列式墙钟 SGM10（秒） | 行式墙钟 SGM10（秒） | HiGHS 墙钟 SGM10（秒） |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 首批 | 8/182 | 8/182 | 182/182 | 32.122761 | 32.122773 | 0.091219 |
| 反序复验 | 8/182 | 8/182 | 182/182 | 32.122748 | 32.122741 | 0.090686 |

| 批次 | 累计内核秒数 | 累计定价秒数 | 逐模型内核配对几何耗时比 | 95% 区间 |
| --- | ---: | ---: | ---: | ---: |
| 首批 | 2.664883 → 1.980632 | 0.928225 → 0.242500 | 0.78479 | [0.75910, 0.81165] |
| 反序复验 | 2.672105 → 1.983035 | 0.931164 → 0.242883 | 0.78027 | [0.75599, 0.80497] |

第一批 10,522 次定价中 8,664 次采用行式。定价结构或逻辑条目访问由 134,864,900 降至 28,855,768，Harris 两遍列枚举由 62,196,104 降至 8,978,672，累计索引构建 0.007427 秒。两种自主模式各只有 4 个模型两次均通过原模型终验，冷启动达标率和带失败计分的墙钟与 HiGHS 仍有很大差距。 [完整工作量与采用判定](closeout.json)

## 生产状态

两批通过显式自主冷启动采用门后，行式定价、原列式回退和单元回归同步到生产 C++。正式冷启动入口自动按实际工作量选择行或列，常规二进制通过正常 CMake 构建及 21 项回归。采用件和标准入口 SHA-256 一致。独立执行 91 个正式冷启动与 91 个固定齐次内点法命令，冷启动复现候选非计时结果与原共同精度，齐次内点法复现第 162 轮非计时报告及诊断。标准程序的默认后端配置沿用原入口。 [生产头文件](production-source/include/solver/detail/cold_simplex.hpp) · [正式部署](production-deployment.json) · [独立等价验证](production-checks/summary.json)

现有正式六阶段的自主齐次内点法结果仍各 91/91，墙钟 SGM10 相对 HiGHS 慢 15.19%。本轮新增的是显式自主单纯形内核效率证据。后续从现表行试算原步不能覆盖的多个有界断点，累计翻界右端后共享原因子，量化是否能提高冷启动达标率。 [已固定的正式成绩](../../2026-11-15-hsd-scaling-reuse/evidence/official-closeout.json)
