# 第 241 轮 对角预条件的单步齐次启动

第 240 轮直接冷启动多做 676 次分解，91 题中 67 题墙钟点估计较慢。本轮从已算出的正锥点取一次无需数值分解的试步。Gondzio 的启动技术报告用有界非精确前段，HiGHS IPX 的原代码在主迭代前，以对角预条件和矩阵乘积解正规方程。本轮借鉴廉价前段，自行构造当前齐次方程的残差下降方向。[第 240 轮分析](../../2026-12-04-hsd-cold-start/evidence/postmortem.md) · [Gondzio 报告](https://www.maths.ed.ac.uk/~gondzio/reports/ipmCrash.pdf#page=7) · [HiGHS 对角预条件源码](https://raw.githubusercontent.com/ERGO-Code/HiGHS/v1.15.1/highs/ipm/ipx/kkt_solver_diag.cc#L61-L105) · [HiGHS 投影和起点恢复](https://raw.githubusercontent.com/ERGO-Code/HiGHS/v1.15.1/highs/ipm/ipx/ipm.cc#L183-L260)

固定 τ=κ=1。不等式令 ds=−(s/z)dz，等式 ds=0，消去互补变化的一阶项。令 J 映射 (dx,dz) 到 (A dx+ds, Aᵀdz, cᵀdx+bᵀdz)。原始和对偶残差按 max(1,||b||∞)、max(1,||c||∞) 固定缩放，间隙按 1+|cᵀx₀|+|bᵀz₀| 固定缩放。对角预条件方向 d=−diag(JᵀW²J)⁺JᵀW²r，零对角对应零方向。共享 CSC 累积梯度和对角，复用初始 Ax。以真方向像选平方残差的直线最小点，步幅限于 1 和原 0.995 内缩锥界。所有乘积和试步费用进入原预算。

在实际 double 新点重新计算三个块。仅当归一无穷范数不升、平方范数下降、锥内严格正且真实互补量不升时发布，浮点失效、零下降或越过锥界则整组丢弃，从原点执行原初始化。预算耗尽由原机制处理。候选依旧使用正式后续 Newton 五块精度、交叉和原模型终验，默认 LP/MILP 路径照原配置运行。

固定单线程的 91 个公开 LP，每臂两次共 546 次，5 秒数值和 35 秒绝对进程时限，原共同精度、罚分和配对统计。主要看实际总分解、后续迭代、共同质量和端到端。第 240 轮零步作为已归档的诊断参照。采用仍须通过原冻结首批、反序和发布门。[第 240 轮固定原件](../../2026-12-04-hsd-cold-start/evidence/public/plan.json.gz)
