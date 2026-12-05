# 第 243 轮 SPRAL 工具链可行性

锁定 LLVM MinGW 带现行 C/C++ 编译器。Windows 路径及已查工具目录没有发现 Flang、GFortran、Meson 或 SPRAL。Ubuntu 24.04.2 能读工作区，实际查到 Python，已安装包和库登记未发现上述编译器或 SPRAL 及其所需的数学库。当前 Ubuntu 包索引可见 GFortran 候选。本次没有下载、安装或运行 SPRAL 数值程序。[探查脚本](host-probe.ps1) · [原始输出](host-probe.log) · [范围回执](proof.json)

Windows 原生验证可以隔离使用 MSYS2 UCRT64 GFortran、METIS 和 hwloc，配合 SPRAL 2025.09.18 与 Meson。需核对 Fortran/BLAS 整数宽度及 DLL 路径，再复用现有 OpenBLAS。WSL 产物只能证明同主机 Linux ELF 可行性。SPRAL 运行还需要设置 OpenMP cancellation 和 bind，否则会返回 −53。[锁定源码](https://github.com/ralna/spral/releases/tag/v2025.09.18) · [官方构建规则](https://github.com/ralna/spral/blob/v2025.09.18/meson.build) · [GFortran 包](https://packages.msys2.org/packages/mingw-w64-ucrt-x86_64-gcc-fortran) · [METIS 包](https://packages.msys2.org/packages/mingw-w64-ucrt-x86_64-metis) · [hwloc 包](https://packages.msys2.org/packages/mingw-w64-ucrt-x86_64-hwloc)

SSIDS 用 posdef=true、scaling=0、空 scale 和 ordering=0。原输入已物理重排时传恒等序，记录实际返回的顺序。文档允许分析在等填充范围内调整用户顺序。输入使用下三角 CSC，仍在原矩形算子与原三路右端中独立验真实残差。禁用 GPU、固定线程数，逐项保留告警和不正定状态。[官方 C 接口](https://ralna.github.io/spral/_build/html/C/ssids.html)

第 243 轮可保持 CHOLMOD，用现有冻结矩形组装对称下三角 CSC，并按固定物理顺序比较显式 Gram 与隐式 AAT。末尾正则单列已带根号缩放的浮点值，直接由整个矩形 C 形成 S=CCᵀ。宽精度固定顺序累加、转换后检查可表示性，继续验原矩形算子和原三路右端。组装或分解失败应恢复原 AAT 并完整计费。

每根矩形列按度数 d 有 d(d+1)/2 个下三角贡献。同一槽接收的各项均分别计费。90 个结构各一代共 8,963,380 项，含 39,815 个末尾正则贡献。按原先各模型的 1,908 个成功数值代加权共 258,995,303 项。最大单模型 1,838,533 项，90 个模型均低于现行 8,000,000 项预算。这些是工作量，实际分段计时仍需同时包含槽映射建立、数值累加和窄化、符号、分解、三路回代、验算及失败回退。

仓库已有显式 Gram 加 FactorHiGHS 的 normal_multifrontal，并有复用显式矩阵槽的历史实验。当前 CHOLMOD 取数路径的区别在于复用现行矩形状态，且可用同代原件拆分装配与分解成本。
