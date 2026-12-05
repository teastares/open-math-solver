# 第185轮待验证方向：复用既有转置的长精度逐行约化

建议下一轮先量化Normal约化/恢复的真实独占费用；唯一保留的实现假设是借已有F按行计算长精度约化，减少每条G边对reduced_rhs的更新。目前不实施，也不预判提速。

旧profile的Normal本地独占约0.874秒，但包括约化、映射、检查和恢复，不能当作forward可省成本。R183临时存储gross仅约0.121%，故继续停止workspace/未初始化scratch优先方向。把R181结构与R183调用按输入SHA、维数和调用数连接，90模型每遍约化共93,334,076条G边、14,971,898列值和5,142,475行；这只是工作量，不是访存或带宽测量。

现有CholmodFactor已保存F及source_slots，Normal已有rectangular_sources。令j为当前Normal内部columns序，r为局部对偶行，k=inverse[r]。C保留列j，仅重排其行；转置构造按j递增插入，故F第k列中的原始变量索引按原j递增。过滤正则列后，同一行的贡献顺序与原列循环完全相同。G仍从原input_values经既有源槽读取double，不能换成已缩放、舍入的C.x。每行从原-dual_rhs起逐项加相同LD乘积，所有结构零项、舍入和原验算保留。

代价并不免费：每次solve需n项LD列值暂存，本次理论最大载荷165,808字节；必须计全部分配/释放、普通值初始化、n次写入及额外读取/间接索引。scratch只属于本次右端，不跨因子世代持久缓存。新列值pass及行遍历须真实check/tick计费；预算/工作字段改变要事先声明，不能为旧trace隐藏新增工作。因此只预期同点数值可按位验证，不宣称整个过程账本不变。

先拆测dual初始化、列值计算、G约化、窄化、CHOLMOD和原始恢复。建议预先冻结：即使forward全免费时的同场逐模型SGM10乐观投影不足1%，就停止。空间足够后再比较含全部scratch与索引成本的同代回放；有不稳定阶段收益、无法保持每行j序或完整数值验证失败，都停止。最终仍须原整组采用门和反序，禁止按模型胜负选择。

已核R135固定布局、R155双RHS、R160舍入右端复用、R166单项融合、R174系数缓存以及R180/182/184失败；未发现相同F复用逐行约化已实测，仍保留未归档草稿的搜索限制。[HiGHS productQuad](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/util/HighsSparseMatrix.cpp)展示行内累加与列散写的区别；[HiPO映射](https://github.com/ERGO-Code/HiGHS/blob/v1.15.1/highs/ipm/hipo/ipm/KktMatrix.cpp)展示稳定对应槽。它们是实现素材，不提供本机收益证据。

新增编译0次、求解0次、profile0次，未改正式源码；精确来源SHA、顺序证书、成本和停止条件见[next-direction.json](next-direction.json)。
