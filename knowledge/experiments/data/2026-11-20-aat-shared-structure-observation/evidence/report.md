# 第181轮 AAT共享后缀的只符号观察

本轮复用原91个公开模型的输入、预处理与规范化路径，仅调用HiGHS presolve和原KKT构造/符号分析。没有初始化Newton点、数值分解、迭代求解或LP质量达标声明；不启用数值缓存，也没有速度采用门。

原输入SHA、全部请求选项、单线程、种子0、5秒共享预算及35秒进程预算保持不变。每个模型只观察一次，失败、超时与部分统计保留原件。当前标准程序与保存的4531基线只校验前后身份，未被本轮调用。

专用校验合同限定这91个历史确实进入数值分解的模型。任意新模型可能在KKT构造前完成终验，或在原生空约化分支真实postsolve；其early输出会保留，不把本次完整观察合同推广为任意模型的工作预测。

逐模型核对第180轮首批baseline原记录中的预处理route、原/约化维数、预处理选项与状态、真实后端、KKT维数、固定列处理、外层singleton及结构回退；AAT另核本次符号xsize与历史真实因子存储一致。FactorHiGHS没有实际C/F/L统计，保留unavailable。历史未保存约化数组内容哈希，这些核对不能称为历史工作数组逐字节证明。

共91次观察，完成91次，可用AAT统计90份，明确不可用1份，问题账本0项。

T为每个实际C列的d(d+1)/2之和；U为每个(j,s)组首个元素至该C列末尾的后缀长度之和。统计使用本次实际AMD后矩形C和同次CHOLMOD超节点Super/pi；不以原LP矩阵或头部维数代替。

未来逻辑负载为flat=4(P+1)+4T，shared=4(P+1)+4U。shared构造峰值另加mapRow的4m和first_pf_by_column的4ncols。这是明确串行构造算法的数组负载投影；实际观察器只分配4m行映射，不分配T/U缓存，不能称进程RSS。

本轮未读取L.s/px来逐项认证Map身份或Lx目标槽，没有实现缓存；U/T与空间减少不能证明缓存命中、加法成本或端到端速度。阶段时间仅为观察费用，只有inspection包含presolve、canonicalize、KKT设置和query；presolve_seconds只计t.preparation+t.presolve，不包含child。嵌套时间不能重复相加。

| 可用统计合计 | 数值 |
| --- | ---: |
| p | 879084 |
| t | 8963386 |
| u | 1457080 |
| groups | 272405 |
| s | 208680 |
| flat_bytes | 39370240 |
| shared_bytes | 9345016 |
| shared_peak_bytes | 10173956 |
| row_map_bytes | 159260 |

总量U/T：0.162559104。

| 模型 | 后端 | T | U | U/T | flat字节 | shared字节 | shared峰值字节 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 25fv47.mps | normal_cholmod_aat | 49518 | 20213 | 0.408195 | 240504 | 123284 | 134440 |
| 80bau3b.mps | normal_cholmod_aat | 39775 | 29338 | 0.737599 | 240204 | 198456 | 245284 |
| adlittle.mps | normal_cholmod_aat | 1213 | 574 | 0.473207 | 6560 | 4004 | 4808 |
| afiro.mps | normal_cholmod_aat | 65 | 35 | 0.538462 | 404 | 284 | 380 |
| agg.mps | normal_cholmod_aat | 5622 | 1635 | 0.290822 | 26636 | 10688 | 12416 |
| agg2.mps | normal_cholmod_aat | 22224 | 4133 | 0.185970 | 99088 | 26724 | 29964 |
| agg3.mps | normal_cholmod_aat | 22793 | 4212 | 0.184794 | 101496 | 27172 | 30424 |
| bandm.mps | normal_cholmod_aat | 8805 | 2526 | 0.286882 | 42140 | 17024 | 19636 |
| beaconfd.mps | normal_cholmod_aat | 124 | 74 | 0.596774 | 796 | 596 | 784 |
| blend.mps | normal_cholmod_aat | 2156 | 602 | 0.279221 | 10388 | 4172 | 4768 |
| bnl1.mps | normal_cholmod_aat | 14826 | 8752 | 0.590314 | 79644 | 55348 | 62844 |
| bnl2.mps | normal_cholmod_aat | 36887 | 19432 | 0.526798 | 192216 | 122396 | 138584 |
| boeing1.mps | normal_cholmod_aat | 16634 | 6065 | 0.364615 | 79964 | 37688 | 41956 |
| boeing2.mps | normal_cholmod_aat | 3820 | 1657 | 0.433770 | 19372 | 10720 | 12420 |
| bore3d.mps | normal_cholmod_aat | 1723 | 320 | 0.185723 | 8152 | 2540 | 2992 |
| brandy.mps | normal_cholmod_aat | 14660 | 2578 | 0.175853 | 65560 | 17232 | 18644 |
| capri.mps | normal_cholmod_aat | 10315 | 2204 | 0.213669 | 47112 | 14668 | 16620 |
| cycle.mps | normal_cholmod_aat | 70483 | 20417 | 0.289673 | 336576 | 136312 | 150628 |
| czprob.mps | normal_cholmod_aat | 7778 | 7598 | 0.976858 | 52476 | 51756 | 65220 |
| d2q06c.mps | normal_cholmod_aat | 216546 | 61974 | 0.286193 | 995392 | 377104 | 409720 |
| d6cube.mps | normal_cholmod_aat | 130009 | 43894 | 0.337623 | 658416 | 313956 | 338896 |
| degen2.mps | normal_cholmod_aat | 23080 | 7485 | 0.324307 | 109008 | 46628 | 51544 |
| degen3.mps | normal_cholmod_aat | 305355 | 61043 | 0.199908 | 1323600 | 346352 | 364480 |
| dfl001.mps | normal_cholmod_aat | 82582 | 56640 | 0.685864 | 469840 | 366072 | 432620 |
| e226.mps | normal_cholmod_aat | 15477 | 5034 | 0.325257 | 71552 | 29780 | 31920 |
| etamacro.mps | normal_cholmod_aat | 6853 | 3412 | 0.497884 | 36248 | 22484 | 26656 |
| fffff800.mps | normal_cholmod_aat | 42916 | 10653 | 0.248229 | 191992 | 62940 | 67808 |
| finnis.mps | normal_cholmod_aat | 4773 | 2641 | 0.553321 | 26084 | 17556 | 21704 |
| fit1d.mps | normal_cholmod_aat | 95738 | 13410 | 0.140070 | 436596 | 107284 | 111572 |
| fit1p.mps | normal_cholmod_aat | 1838533 | 10495 | 0.005708 | 7396116 | 83964 | 95688 |
| fit2d.mps | normal_cholmod_aat | 871944 | 127785 | 0.146552 | 3998920 | 1022284 | 1063936 |
| fit2p.mps | factorhighs | 不可用 | 不可用 | 不可用 | 不可用 | 不可用 | 不可用 |
| forplan.mps | normal_cholmod_aat | 24651 | 5898 | 0.239260 | 114156 | 39144 | 41384 |
| ganges.mps | normal_cholmod_aat | 21001 | 6266 | 0.298367 | 101916 | 42976 | 49932 |
| gfrd-pnc.mps | normal_cholmod_aat | 3285 | 2561 | 0.779604 | 21556 | 18660 | 24412 |
| greenbea.mps | normal_cholmod_aat | 142744 | 43480 | 0.304601 | 668616 | 271560 | 291124 |
| greenbeb.mps | normal_cholmod_aat | 141813 | 43495 | 0.306707 | 664368 | 271096 | 290644 |
| grow15.mps | normal_cholmod_aat | 45866 | 8791 | 0.191667 | 207156 | 58856 | 63788 |
| grow22.mps | normal_cholmod_aat | 67314 | 13835 | 0.205529 | 304036 | 90120 | 97376 |
| grow7.mps | normal_cholmod_aat | 21354 | 4017 | 0.188115 | 96436 | 27088 | 29364 |
| israel.mps | normal_cholmod_aat | 47101 | 3597 | 0.076368 | 198084 | 24068 | 25936 |
| kb2.mps | normal_cholmod_aat | 1692 | 302 | 0.178487 | 7980 | 2420 | 2856 |
| lotfi.mps | normal_cholmod_aat | 2032 | 1074 | 0.528543 | 11260 | 7428 | 9360 |
| maros-r7.mps | normal_cholmod_aat | 1386841 | 201560 | 0.145337 | 5876752 | 1135628 | 1179264 |
| maros.mps | normal_cholmod_aat | 27387 | 8503 | 0.310476 | 133020 | 57484 | 64412 |
| modszk1.mps | normal_cholmod_aat | 9669 | 4465 | 0.461785 | 52852 | 32036 | 42256 |
| nesm.mps | normal_cholmod_aat | 61750 | 26635 | 0.431336 | 303136 | 162676 | 178156 |
| perold.mps | normal_cholmod_aat | 23231 | 10153 | 0.437045 | 116460 | 64148 | 72592 |
| pilot.mps | normal_cholmod_aat | 527519 | 88719 | 0.168182 | 2269092 | 513892 | 535204 |
| pilot4.mps | normal_cholmod_aat | 35376 | 8426 | 0.238184 | 161432 | 53632 | 59448 |
| pilot87.mps | normal_cholmod_aat | 1308987 | 155554 | 0.118835 | 5522152 | 908420 | 939260 |
| pilotnov.mps | normal_cholmod_aat | 75026 | 23797 | 0.317183 | 349284 | 144368 | 157040 |
| recipe.mps | normal_cholmod_aat | 943 | 293 | 0.310710 | 4948 | 2348 | 2860 |
| sc105.mps | normal_cholmod_aat | 630 | 233 | 0.369841 | 3340 | 1752 | 2156 |
| sc205.mps | normal_cholmod_aat | 1330 | 553 | 0.415789 | 6960 | 3852 | 4652 |
| sc50a.mps | normal_cholmod_aat | 256 | 102 | 0.398438 | 1408 | 792 | 992 |
| sc50b.mps | normal_cholmod_aat | 200 | 77 | 0.385000 | 1112 | 620 | 800 |
| scagr25.mps | normal_cholmod_aat | 5281 | 1816 | 0.343874 | 27040 | 13180 | 16396 |
| scagr7.mps | normal_cholmod_aat | 1207 | 434 | 0.359569 | 6292 | 3200 | 4052 |
| scfxm1.mps | normal_cholmod_aat | 13776 | 3913 | 0.284045 | 64888 | 25436 | 28732 |
| scfxm2.mps | normal_cholmod_aat | 25470 | 8039 | 0.315626 | 121480 | 51756 | 58588 |
| scfxm3.mps | normal_cholmod_aat | 38332 | 12246 | 0.319472 | 182776 | 78432 | 88692 |
| scorpion.mps | normal_cholmod_aat | 1589 | 655 | 0.412209 | 8432 | 4696 | 5652 |
| scrs8.mps | normal_cholmod_aat | 6280 | 3999 | 0.636783 | 35392 | 26268 | 30360 |
| scsd1.mps | normal_cholmod_aat | 5413 | 3101 | 0.572880 | 31516 | 22268 | 25924 |
| scsd6.mps | normal_cholmod_aat | 9869 | 6775 | 0.686493 | 57332 | 44956 | 51532 |
| scsd8.mps | normal_cholmod_aat | 19455 | 12395 | 0.637111 | 113748 | 85508 | 99684 |
| sctap1.mps | normal_cholmod_aat | 4389 | 2667 | 0.607656 | 24864 | 17976 | 21936 |
| sctap2.mps | normal_cholmod_aat | 17427 | 10966 | 0.629253 | 98256 | 72412 | 87300 |
| sctap3.mps | normal_cholmod_aat | 23324 | 14578 | 0.625021 | 131552 | 96568 | 116744 |
| seba.mps | normal_cholmod_aat | 16 | 13 | 0.812500 | 120 | 108 | 156 |
| share1b.mps | normal_cholmod_aat | 4124 | 1488 | 0.360815 | 21064 | 10520 | 12064 |
| share2b.mps | normal_cholmod_aat | 4507 | 1153 | 0.255824 | 21268 | 7852 | 8828 |
| shell.mps | normal_cholmod_aat | 3657 | 3355 | 0.917419 | 24676 | 23468 | 29868 |
| ship04l.mps | normal_cholmod_aat | 7452 | 6498 | 0.871981 | 48032 | 44216 | 54064 |
| ship04s.mps | normal_cholmod_aat | 4907 | 4091 | 0.833707 | 31600 | 28336 | 34792 |
| ship08l.mps | normal_cholmod_aat | 12514 | 10846 | 0.866709 | 80340 | 73668 | 89824 |
| ship08s.mps | normal_cholmod_aat | 6221 | 5010 | 0.805337 | 39856 | 35012 | 42988 |
| ship12l.mps | normal_cholmod_aat | 15872 | 13484 | 0.849546 | 102816 | 93264 | 114724 |
| ship12s.mps | normal_cholmod_aat | 7127 | 5145 | 0.721903 | 46064 | 38136 | 47660 |
| sierra.mps | normal_cholmod_aat | 15827 | 11658 | 0.736589 | 91488 | 74812 | 88052 |
| stair.mps | normal_cholmod_aat | 39308 | 6317 | 0.160705 | 172004 | 40040 | 43092 |
| standata.mps | normal_cholmod_aat | 2244 | 1435 | 0.639483 | 13516 | 10280 | 13300 |
| standgub.mps | normal_cholmod_aat | 2244 | 1435 | 0.639483 | 13516 | 10280 | 13300 |
| standmps.mps | normal_cholmod_aat | 4794 | 3715 | 0.774927 | 29788 | 25472 | 31708 |
| stocfor1.mps | normal_cholmod_aat | 1279 | 517 | 0.404222 | 6588 | 3540 | 4148 |
| stocfor2.mps | normal_cholmod_aat | 38402 | 12231 | 0.318499 | 182960 | 78276 | 90596 |
| tuff.mps | normal_cholmod_aat | 23250 | 6868 | 0.295398 | 108960 | 43432 | 46088 |
| vtpbase.mps | normal_cholmod_aat | 380 | 161 | 0.423684 | 2104 | 1228 | 1584 |
| wood1p.mps | normal_cholmod_aat | 606953 | 54491 | 0.089778 | 2606788 | 396940 | 405168 |
| woodw.mps | normal_cholmod_aat | 49271 | 26368 | 0.535163 | 262560 | 170948 | 191736 |

原始输出、全部警告及前后散列见 [原始记录](observation/runs.jsonl.gz)；统计见 [汇总](observation/summary.json)，完整输入和程序身份见 [冻结计划](plan.json.gz)。
