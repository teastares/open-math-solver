# 已连接的 OpenBLAS 内核核对

正式 OpenBLAS 静态库为 0.3.33。用仓库锁版 Clang 构建轻量查询程序，调用 `openblas_get_corename`、`openblas_get_config` 与 `openblas_get_num_threads`。同一台 CPU 上的默认运行报告 Cooperlake，独立进程以 `OPENBLAS_CORETYPE=ZEN` 启动后报告 Zen。两臂均报告单线程。这里只确认实际派发名称，未运行求解或计时。[自动派发](auto.log) · [独立 Zen 探针](zen.log) · [查询源码](core.c) · [派发实现](https://github.com/OpenMathLib/OpenBLAS/blob/v0.3.33/driver/others/dynamic_arch.c)

