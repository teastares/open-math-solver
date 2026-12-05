#ifndef SOLVER_R242_UPPER_ROOT_POTRF_H
#define SOLVER_R242_UPPER_ROOT_POTRF_H

#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>
#include "SuiteSparse_config.h"

typedef enum
{
    SOLVER_R242_UPPER_BYPASSED = 0,
    SOLVER_R242_UPPER_ACCEPTED,
    SOLVER_R242_UPPER_REJECTED
} solver_r242_upper_outcome;

#if defined(BLAS_OpenBLAS)

#ifndef SOLVER_R242_CALL_UPPER
static inline int64_t solver_r242_openblas_upper(size_t n, double *panel)
{
    SUITESPARSE_BLAS_INT dimension = (SUITESPARSE_BLAS_INT)n;
    SUITESPARSE_BLAS_INT info = -1;
    SUITESPARSE_LAPACK_DPOTRF("U", &dimension, panel, &dimension, &info);
    return (int64_t)info;
}

#define SOLVER_R242_CALL_UPPER(n, panel, info, ok) \
    do { (void)(ok); (info) = solver_r242_openblas_upper((n), (panel)); } while (0)
#define SOLVER_R242_DEFINED_CALL_UPPER
#endif

// 每对镜像的严格三角槽只访问一次。小块转置兼顾两侧局部性，无需另分配稠密面板。
static inline void solver_r242_mirror_upper_root(size_t n, double *panel, bool publish)
{
    const size_t tile = 32;
    for (size_t first_column = 0; first_column < n; first_column += tile)
    {
        const size_t last_column = n - first_column < tile ? n : first_column + tile;
        for (size_t first_row = first_column; first_row < n; first_row += tile)
        {
            const size_t last_row = n - first_row < tile ? n : first_row + tile;
            for (size_t col = first_column; col < last_column; ++col)
            {
                const size_t start = first_row > col ? first_row : col + 1;
                for (size_t row = start; row < last_row; ++row)
                {
                    double *lower = panel + col * n + row;
                    double *upper = panel + row * n + col;
                    if (publish)
                    {
                        *lower = *upper;
                        *upper = 0.0;
                    }
                    else
                    {
                        *upper = *lower;
                    }
                }
            }
        }
    }
}

static inline bool solver_r242_valid_upper_root(size_t n, const double *panel)
{
    for (size_t col = 0; col < n; ++col)
    {
        const double *factor_column = panel + col * n;
        if (!isfinite(factor_column[col]) || !(factor_column[col] > 0.0))
            return false;
        for (size_t row = 0; row < col; ++row)
        {
            if (!isfinite(factor_column[row]))
                return false;
        }
    }
    return true;
}

static inline void solver_r242_restore_upper_root(size_t n, double *panel,
                                                  const double *diagonal)
{
    for (size_t col = 0; col < n; ++col)
    {
        double *factor_column = panel + col * n;
        memset(factor_column, 0, col * sizeof(double));
        memcpy(factor_column + col, diagonal + col, sizeof(double));
    }
}

// 仅接受锁定矩形实数双精度 AAT 的 CPU 方形面板，并排除失败重做的面板。
// 原工作器先将整个面板清为 +0。CSC 行后缀和有序后代映射只写下三角，
// 因此此处的严格上三角保持 +0。上三角试算拒绝时，原严格下三角尚未改写。
// 逐字节恢复共享对角与原 +0 填充，由原下三角例程在原输入上确定 INFO。
static inline solver_r242_upper_outcome solver_r242_upper_root_potrf(
    int64_t width, int64_t height, double *panel, double *diagonal_workspace,
    size_t diagonal_capacity)
{
    // 4096² 等于现行数值因子存储上限 16,777,216 槽。
    if (width <= 128 || width > 4096 || width != height || panel == NULL ||
        (sizeof(SUITESPARSE_BLAS_INT) != sizeof(int32_t) &&
         sizeof(SUITESPARSE_BLAS_INT) != sizeof(int64_t)))
        return SOLVER_R242_UPPER_BYPASSED;
    const size_t n = (size_t)width;
    if (n > (size_t)PTRDIFF_MAX / sizeof(double) / n)
        return SOLVER_R242_UPPER_BYPASSED;

    double *diagonal = diagonal_workspace;
    bool owns_diagonal = diagonal == NULL || diagonal_capacity < n;
    if (!owns_diagonal)
    {
        const uintptr_t p = (uintptr_t)panel;
        const uintptr_t d = (uintptr_t)diagonal;
        owns_diagonal = d >= p ? d - p < n * n * sizeof(double) :
                                  p - d < n * sizeof(double);
    }
    if (owns_diagonal)
    {
        diagonal = (double *)SuiteSparse_malloc(n, sizeof(double));
        if (diagonal == NULL)
            return SOLVER_R242_UPPER_BYPASSED;
    }

    for (size_t col = 0; col < n; ++col)
        memcpy(diagonal + col, panel + col * n + col, sizeof(double));
    solver_r242_mirror_upper_root(n, panel, false);

    int64_t info = -1;
    bool ok = true;
    SOLVER_R242_CALL_UPPER(n, panel, info, ok);
    const bool accepted = ok && info == 0 && solver_r242_valid_upper_root(n, panel);
    if (accepted)
        solver_r242_mirror_upper_root(n, panel, true);
    else
        solver_r242_restore_upper_root(n, panel, diagonal);

    if (owns_diagonal)
        SuiteSparse_free(diagonal);
    return accepted ? SOLVER_R242_UPPER_ACCEPTED : SOLVER_R242_UPPER_REJECTED;
}

#ifdef SOLVER_R242_DEFINED_CALL_UPPER
#undef SOLVER_R242_DEFINED_CALL_UPPER
#undef SOLVER_R242_CALL_UPPER
#endif

#else

static inline solver_r242_upper_outcome solver_r242_upper_root_potrf(
    int64_t width, int64_t height, double *panel, double *diagonal_workspace,
    size_t diagonal_capacity)
{
    (void)width;
    (void)height;
    (void)panel;
    (void)diagonal_workspace;
    (void)diagonal_capacity;
    return SOLVER_R242_UPPER_BYPASSED;
}

#endif
#endif
