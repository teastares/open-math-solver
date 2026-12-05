# 第186轮实施前方案：复用既有F的逐行LD约化

第185轮唯一91次质量、侧文件和四历史均完整。primal_reduce实测0.4182506秒，占同批数值4.9009%；完全免费墙钟SGM10投影3.939082%，通过测前1%研究门。这只允许继续研究，尚无净收益或提速结论。

实现限定在Normal CPP内：用只读局部span暴露现有F.starts/F.rows/source_slots，并复用rectangular_sources和本代input_values，不新增CSR、G缓存或持久指针。行内tick使用可内联的原局部lambda，不每边增加std::function。

n项LD列值逐次按原j序、原extended_prefix→double→local scaling→LD及inverse/除法分支计算。每个对偶行r经inverse[r]找到F，按原j递增累加同一原double G*t_j；保留全部结构零项、原加序和转换。先判断j>=n正则列，再访问任何source映射，绝不把负sentinel转size_t；当前正则source虽实际保存dual_diagonal，也不依赖这种偶然编码。

scratch只活本次primal_reduce，必须把分配、普通初始化、赋值、额外读取/间接索引、行遍历和释放全部计入完整reduce scope，销毁后才finish。尺寸上限不能缩小原域；真实bad_alloc/预算异常不伪装成结构回退。新pass和长行内tick/check都计真实工作与原deadline，不为旧trace隐去新检查。原公共/私有计数不泛化忽略，确有变化的预算字段须测前声明精确关系。

先同点证明每行j序和原G来源，比较有效LD数值及符号零。当前ABI只有明确探测16字节存储、64位有效尾数及小端x87后，才比较前10有效字节；不得比较16字节padding。还须完整FP64解逐位和原KKT残差，覆盖映射、极端缩放、结构零、正则尾项、多代因子及所有实际异常前缀。

同点合同通过后，才做显式影子完整成本比较；原/候选同代RHS交替重放，全部scratch/映射/预算均计费，影子结果不当公平竞赛分数。阶段成本不稳定改善即停止；通过后再按原全91公平门和反序验证。验收前产品默认保持C80，不先启用数值候选。

本批校准包含216tick离群值，不能借用旧轮最大1tick或扣去校准。whole、子phase与storage不重复加总；边数、逻辑字节不推出RSS、带宽或硬件原因。新增编译0次、求解0次，未改正式源码；细则和来源SHA见[next-direction.json](next-direction.json)。
