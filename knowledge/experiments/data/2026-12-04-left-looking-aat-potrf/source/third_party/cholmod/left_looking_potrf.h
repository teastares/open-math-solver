#ifndef SOLVER_LEFT_LOOKING_POTRF_H
#define SOLVER_LEFT_LOOKING_POTRF_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include "SuiteSparse_config.h"

#if defined(BLAS_OpenBLAS)
#ifdef __cplusplus
extern "C" {
#endif

// 锁定 OpenBLAS 中的 LAPACK 递归叶，使用与 SuiteSparse 一致的符号和整数宽度。
void SUITESPARSE_BLAS(dpotrf2, DPOTRF2)(char *uplo, SUITESPARSE_BLAS_INT *n,
    double *a, SUITESPARSE_BLAS_INT *lda, SUITESPARSE_BLAS_INT *info);

#ifdef __cplusplus
}
#endif

// 返回 false 时不访问面板或结果，调用者可沿用原 DPOTRF。
static inline bool solver_r231_left_looking_lower(int64_t n, double *panel,
                                                  int64_t lda, int64_t *info)
{
    const int64_t block_width = 64;
    if (n <= 2 * block_width || panel == NULL || info == NULL || lda < n)
        return false;
    if (sizeof(SUITESPARSE_BLAS_INT) == sizeof(int32_t) && lda > INT32_MAX)
        return false;
    const uint64_t edge = (uint64_t)(n - 1);
    const uint64_t extent = (uint64_t)PTRDIFF_MAX / sizeof(double);
    if (edge > extent || (uint64_t)lda > (extent - edge) / edge)
        return false;

    const double one = 1.0;
    const double negative_one = -1.0;
    SUITESPARSE_BLAS_INT stride = (SUITESPARSE_BLAS_INT)lda;
    char lower[] = "L";
    for (int64_t j = 0; j < n; )
    {
        const int64_t remaining = n - j;
        SUITESPARSE_BLAS_INT block = (SUITESPARSE_BLAS_INT)
            (remaining < block_width ? remaining : block_width);
        const SUITESPARSE_BLAS_INT prefix = (SUITESPARSE_BLAS_INT)j;
        const SUITESPARSE_BLAS_INT tail = (SUITESPARSE_BLAS_INT)(remaining - block);
        double *diagonal = panel + j * lda + j;
        if (j != 0)
        {
            SUITESPARSE_BLAS_DSYRK("L", "N", &block, &prefix, &negative_one,
                                  panel + j, &stride, &one, diagonal, &stride);
        }

        SUITESPARSE_BLAS_INT local_info = 0;
        SUITESPARSE_BLAS(dpotrf2, DPOTRF2)(lower, &block, diagonal, &stride, &local_info);
        if (local_info != 0)
        {
            // 正值是从 1 开始的块内主元，负参数错误保持其原编号。
            *info = local_info > 0 ? j + local_info : local_info;
            return true;
        }

        if (tail != 0)
        {
            double *below = diagonal + block;
            if (j != 0)
            {
                SUITESPARSE_BLAS_DGEMM("N", "T", &tail, &block, &prefix,
                    &negative_one, panel + j + block, &stride, panel + j,
                    &stride, &one, below, &stride);
            }
            SUITESPARSE_BLAS_DTRSM("R", "L", "T", "N", &tail, &block,
                                  &one, diagonal, &stride, below, &stride);
        }
        j += block;
    }
    *info = 0;
    return true;
}
#else
static inline bool solver_r231_left_looking_lower(int64_t n, double *panel,
                                                  int64_t lda, int64_t *info)
{
    (void)n;
    (void)panel;
    (void)lda;
    (void)info;
    return false;
}
#endif

#endif

