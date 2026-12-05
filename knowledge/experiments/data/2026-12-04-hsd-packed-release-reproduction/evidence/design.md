# 第 215 轮正式构建复现

第 214 轮的优化在两次固定公开对照中分别减少端到端时间 0.8140% 和 1.1801%，并通过原定六阶段 500 次验证。同期正常 CMake 重建的程序与参测程序相差 512 字节，代码节与只读数据节均不同。此前未采用。

两份二进制的链接图有 58,390 条代码段记录逐行一致。各自出现 42 处来自同样 CHOLMOD 或私有 AAT 文件的构建目录路径。各路径缩短后使只读数据尺寸与地址发生变化。第一轮隔离编译发现 Clang 单独启用路径映射会把原来的正斜杠改成 Windows 反斜杠。按顺序加上 `-fno-file-reproducible` 后还原参测的路径字面形式。Clang 官方参数和 CMake 项目包含钩子提供了仅在发布重建时启用的手段。[Clang 参数](https://clang.llvm.org/docs/ClangCommandLineReference.html#cmdoption-clang-fmacro-prefix-map) · [CMake 项目包含](https://cmake.org/cmake/help/latest/variable/CMAKE_PROJECT_PROJECT-NAME_INCLUDE.html)

可选 CMake 项目钩子对 `CHOLMOD_static` 映射诊断路径。私有 AAT 从 CHOLMOD 继承同一选项。映射目的地是用于编译的路径字面值，正式链接使用当前正式构建目录里的库。先用参测时的真实链接顺序独立验证原始库控制和两个隔离重编译库，再在正式目录用普通 CMake 目标全量核对 PE。二进制发布门仍只允许原有的、逐项解析的时间戳偏移。

采用三份已测的 C++ 和构建快照，并保留用于复现该发行构建的可选钩子。正式目录重建后安装通过独立交叉验证的实际参测程序，保留旧正式目录、正常重建程序和所有源码身份。本轮验证的是构建重现及正式回归，公开耗时沿用同字节程序的第 214 轮实测原件。

