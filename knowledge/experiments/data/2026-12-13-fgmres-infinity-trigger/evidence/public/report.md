# 第 275 轮固定单线程公开 LP 对照（首批）

构建模式为 fresh-use。91 个公开 LP 各重复两次。四组均使用 1 线程、5 秒数值预算、35 秒墙钟时限和相同的原模型质量验收。SGM10 的平移量为 10 秒，表格显示单位为毫秒。

| 程序 | 达标 | 墙钟 SGM10（毫秒） | 数值 SGM10（毫秒） |
| --- | ---: | ---: | ---: |
| 正式 C++ R230 | 182/182 | 97.228 | 82.000 |
| 同构建原算法 | 182/182 | 97.222 | 81.949 |
| FGMRES 无穷范数触发五块真验候选 | 182/182 | 91.381 | 76.076 |
| HiGHS 1.15.1 | 182/182 | 91.232 | 76.580 |

| 配对 | 墙钟变化 | 墙钟比值 95% 区间 | 数值变化 |
| --- | ---: | ---: | ---: |
| FGMRES 无穷范数触发五块真验候选 / 同构建原算法 | -6.008% | [0.865994, 1.006065] | -7.166% |
| FGMRES 无穷范数触发五块真验候选 / 正式 C++ R230 | -6.014% | [0.867147, 1.005847] | -7.224% |
| FGMRES 无穷范数触发五块真验候选 / HiGHS 1.15.1 | +0.164% | [0.820259, 1.486802] | -0.657% |
| 正式 C++ R230 / HiGHS 1.15.1 | +6.573% | [0.922019, 1.484175] | +7.078% |
| 同构建原算法 / 正式 C++ R230 | -0.006% | [0.994104, 1.004165] | -0.063% |

候选与匹配原版有 170/182 对非计时结果一致，匹配原版与正式版有 182/182 对一致。候选允许外层轨迹变化，匹配原版与正式版须全部一致。本批未通过预先登记的质量、原版一致性及速度联合要求。

工作量取两臂均达标且双方均有该项记录的配对。联立 Newton 计数来自原生 V100_COUPLED 账本。真实检查包含各方向首验和后续候选检查，受控验收只记录严格验收未通过后实际执行的判断。工作量变化不能单独确定新增触发次数。缺失计数以空缺符号表示。

| 计数 | 配对数 | 匹配原版 | 候选 | 候选减原版 | 减少 / 相同 / 增加 |
| --- | ---: | ---: | ---: | ---: | ---: |
| ipm_iterations | 182 | 3678 | 3678 | 0 | 0 / 182 / 0 |
| ipm_factorizations | 182 | 3944 | 3950 | 6 | 0 / 180 / 2 |
| ipm_unshifted_factorizations | 182 | 0 | 0 | 0 | 0 / 182 / 0 |
| ipm_homogeneous_constant_solves | 182 | 3678 | 3678 | 0 | 0 / 182 / 0 |
| ipm_homogeneous_direction_solves | 182 | 8810 | 8306 | -504 | 10 / 170 / 2 |
| ipm_refinement_steps | 182 | 1512 | 1008 | -504 | 10 / 170 / 2 |
| ipm_homogeneous_scaled_refinement_steps | 182 | 1454 | 950 | -504 | 10 / 170 / 2 |
| ipm_homogeneous_scaled_products | 182 | 9188 | 8684 | -504 | 10 / 170 / 2 |
| ipm_homogeneous_scaled_inexact_returns | 182 | 6676 | 6676 | 0 | 0 / 182 / 0 |
| ipm_direction_retries | 182 | 0 | 0 | 0 | 0 / 182 / 0 |
| ipm_structural_fallbacks | 182 | 2 | 2 | 0 | 0 / 182 / 0 |
| simplex_iterations | 0 | — | — | — | 0 / 0 / 0 |
| coupled_constant_calls_completed | 182 | 3678 | 3678 | 0 | 0 / 182 / 0 |
| coupled_directions_completed | 182 | 7356 | 7356 | 0 | 0 / 182 / 0 |
| coupled_cycles_started | 182 | 378 | 378 | 0 | 2 / 178 / 2 |
| coupled_krylov_completed | 182 | 1454 | 950 | -504 | 10 / 170 / 2 |
| coupled_preconditioner_completed | 182 | 8810 | 8306 | -504 | 10 / 170 / 2 |
| coupled_products_completed | 182 | 9188 | 8684 | -504 | 10 / 170 / 2 |
| coupled_true_checks_completed | 182 | 7734 | 7734 | 0 | 2 / 178 / 2 |
| coupled_initial_forcing_checks | 182 | 6682 | 6682 | 0 | 0 / 182 / 0 |
| coupled_initial_forcing_returns | 182 | 6312 | 6308 | -4 | 2 / 180 / 0 |
| coupled_candidate_forcing_checks | 182 | 372 | 372 | 0 | 2 / 178 / 2 |
| coupled_candidate_forcing_returns | 182 | 364 | 368 | 4 | 0 / 180 / 2 |
