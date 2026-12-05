# R228 LLVM IR profile 路径迁移核对

锁版工具为 llvm-mingw 的 Clang 23.1.3（llvm-project 0d261d1ca552c95a8f007e061c787ac7132fbcbc）。原实测 USE 程序 SHA-256 以 7b1de75d 开头，原始索引 profile SHA-256 以 c123fb18 开头。此次只检查文件、Clang 小型 IR 探针与 profile 变换。

## 实测二进制的计数

- 用 `llvm-profdata show --all-functions --text` 解码 1,470 条记录。其中 508 个本地链接 C++ 函数的键使用训练与 USE 共用的绝对源码根，包含 `ipm.cpp` 的 438 条。208 行间接调用目标也引用同一绝对路径。
- 两份 Ninja 命令清单表明，私有 CHOLMOD 的生成 C 编译输入分别位于 `build-generate/solver-cholmod-aat` 与 `build/solver-cholmod-aat`。六个本地 worker 的 profile 键只有前一根。Clang 以名字和控制流图散列查找记录，原 USE 没应用这六个 worker 自身的计数。导出入口 `solver_cholmod_aat_numeric` 有路径无关的键和 73 个计数槽。
- 锁版 Clang 拒绝 `-fprofile-prefix-map`。实际小型 C 探针显示，`-ffile-prefix-map` 改变 `__FILE__` 字符串，`source_filename` 与 `__llvm_prf_nm` 仍含旧路径。单加 `-Xclang -main-file-name` 也保持上述两个 IR 字段。底层 `-mllvm -static-func-full-module-prefix=false` 生成仅含源文件名的私有键。

## 迁移副本复算

- `llvm-profdata merge --remapping-file` 迁移了 508 个记录头的键，有 43 条记录的间接目标显示为 `** External Symbol **`。迁移需要同时处理记录键和间接目标。
- `reloc-key-check.py` 通过 `llvm-profdata show --all-functions --text` 解码，只将 `E:/Documents/codes/solver/.tools/solver-r228-20261204/source/` 替换成 `E:/Documents/codes/solver/`，再执行 `llvm-profdata merge` 和解码核对。迁移后 1,470 条记录的可见键、函数散列、计数和值目标均与预期一致。复算保留六个生成 C 的原键及已测 USE 的缺失状态。详见 `profile-key-proof.json`。
- 这组证据只覆盖 profile 文件。采用迁移副本的构建需要验证最终代码、数值及耗时。让这六个 worker 重新命中的构建也需要独立评估。

依据包括 [Clang 参数说明](https://clang.llvm.org/docs/ClangCommandLineReference.html#cmdoption-clang-ffile-prefix-map)、[LLVM IR 计数键源码](https://llvm.org/doxygen/InstrProf_8cpp_source.html)、[LLVM IR profile 选择源码](https://llvm.org/doxygen/PGOInstrumentation_8cpp_source.html) 和 [llvm-profdata 命令说明](https://llvm.org/docs/CommandGuide/llvm-profdata.html#merge)。

