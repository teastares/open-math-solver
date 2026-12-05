# CHOLMOD 超节点数值内核归 Timothy A. Davis，保留上游 GPL-2.0-or-later 许可。
# 仅从依赖锁提供的源码生成私有适配副本；不修改下载目录，也不替换上游符号。
# 生产调用只使用已验证的 fused AAT 路径：转置结构及原 CSC 槽固定，数值读当前 A。
include_guard(GLOBAL)

# 精确且唯一的文本锚点；上游发生变化时停止配置，禁止悄悄漏用或重复应用补丁。
function(solver_cholmod_replace_once variable before after)
  string(FIND "${${variable}}" "${before}" first)
  if(first LESS 0)
    message(FATAL_ERROR "锁定 CHOLMOD 适配锚点缺失，必须重新审查：${variable}")
  endif()
  string(LENGTH "${before}" width)
  math(EXPR tail_start "${first} + ${width}")
  string(SUBSTRING "${${variable}}" ${tail_start} -1 tail)
  string(FIND "${tail}" "${before}" duplicate)
  if(NOT duplicate LESS 0)
    message(FATAL_ERROR "锁定 CHOLMOD 适配锚点不唯一，必须重新审查：${variable}")
  endif()
  string(REPLACE "${before}" "${after}" changed "${${variable}}")
  set(${variable} "${changed}" PARENT_SCOPE)
endfunction()

function(solver_add_cholmod_aat_suffix)
  if(NOT TARGET CHOLMOD_static OR NOT TARGET SuiteSparse::CHOLMOD_static)
    message(FATAL_ERROR "私有 AAT 内核必须在锁定 CHOLMOD 静态目标创建后配置")
  endif()
  if(NOT CHOLMOD_GPL OR NOT CHOLMOD_SUPERNODAL OR
      CHOLMOD_USE_OPENMP OR CHOLMOD_USE_CUDA)
    message(FATAL_ERROR "私有 AAT 内核要求现有 GPL 超节点、单线程且无 CUDA 的构建配置")
  endif()
  set(upstream "${suitesparse_SOURCE_DIR}/CHOLMOD/Supernodal")
  set(generated "${CMAKE_CURRENT_BINARY_DIR}/solver-cholmod-aat")
  file(MAKE_DIRECTORY "${generated}")
  foreach(unit cholmod_l_super_numeric.c cholmod_super_numeric.c t_cholmod_super_numeric_worker.c)
    if(NOT EXISTS "${upstream}/${unit}")
      message(FATAL_ERROR "锁定 CHOLMOD 数值源码缺失：${upstream}/${unit}")
    endif()
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${upstream}/${unit}")
  endforeach()

  file(READ "${upstream}/cholmod_super_numeric.c" numeric)
  file(READ "${upstream}/t_cholmod_super_numeric_worker.c" worker)
  # 统一输入换行后匹配；不改变任何浮点表达式、遍历顺序或模板类型。
  string(REPLACE "\r\n" "\n" numeric "${numeric}")
  string(REPLACE "\r\n" "\n" worker "${worker}")
  solver_cholmod_replace_once(numeric
    "int CHOLMOD(super_numeric)\n("
    "int solver_cholmod_aat_numeric\n(")
  set(signature_before [=[    cholmod_common *Common
)
{]=])
  set(signature_after [=[    cholmod_common *Common,
    const uint32_t *source_slots
)
{]=])
  solver_cholmod_replace_once(numeric "${signature_before}" "${signature_after}")
  solver_cholmod_replace_once(worker "${signature_before}" "${signature_after}")

  # F 仅持有固定转置结构；fused 模式不分配或刷新 F 的浮点数值。
  # 原有类型、形状检查继续执行；槽映射由唯一生产适配器构造并保持同一结构世代。
  set(transpose_before [=[        RETURN_IF_XTYPE_INVALID (F, CHOLMOD_REAL, CHOLMOD_ZOMPLEX, FALSE) ;]=])
  set(transpose_after [=[        if (source_slots == NULL || F->x != NULL)
        {
            RETURN_IF_XTYPE_INVALID (F, CHOLMOD_REAL, CHOLMOD_ZOMPLEX, FALSE) ;
        }
        if (source_slots != NULL &&
            (!A->packed || !A->sorted || !F->packed || !F->sorted ||
                A->xtype != CHOLMOD_REAL || A->dtype != CHOLMOD_DOUBLE))
        {
            ERROR (CHOLMOD_INVALID, "suffix assembly requires the fixed packed real transpose") ;
            return (FALSE) ;
        }]=])
  solver_cholmod_replace_once(numeric "${transpose_before}" "${transpose_after}")

  # 只有实数 double 模板消费槽映射，其余上游模板保持原调用行为。
  foreach(kind rs cs zs)
    solver_cholmod_replace_once(numeric
      "${kind}_cholmod_super_numeric_worker (A, F, s_beta, L, C, Common)"
      "${kind}_cholmod_super_numeric_worker (A, F, s_beta, L, C, Common, NULL)")
  endforeach()
  solver_cholmod_replace_once(numeric
    "rd_cholmod_super_numeric_worker (A, F, beta, L, C, Common)"
    "rd_cholmod_super_numeric_worker (A, F, beta, L, C, Common, source_slots)")
  foreach(kind cd zd)
    solver_cholmod_replace_once(numeric
      "${kind}_cholmod_super_numeric_worker (A, F, beta, L, C, Common)"
      "${kind}_cholmod_super_numeric_worker (A, F, beta, L, C, Common, NULL)")
  endforeach()

  set(assembly_before [=[                    // fjk = Fx [pf]
                    L_ASSIGN (fjk,0, Fx,Fz,pf) ;

                    Int p = Ap [j] ;
                    Int pend = (Apacked) ? (Ap [j+1]) : (p + Anz [j]) ;]=])
  set(assembly_after [=[                    // 固定转置槽定位本项在原 CSC 列中的位置；数值直接读当前 A。
                    Int p = source_slots ? (Int) source_slots [pf] : Ap [j] ;
                    #if defined (REAL) && defined (DOUBLE)
                    if (Fx == NULL)
                    {
                        fjk [0] = Ax [p] ;
                    }
                    else
                    #endif
                    {
                        L_ASSIGN (fjk,0, Fx,Fz,pf) ;
                    }
                    Int pend = (Apacked) ? (Ap [j+1]) : (p + Anz [j]) ;]=])
  solver_cholmod_replace_once(worker "${assembly_before}" "${assembly_after}")
  set(suffix_before [=[                        if (i >= k)
                        {
                            // See the discussion of imap above.]=])
  set(suffix_after [=[                        if (source_slots || i >= k)
                        {
                            // See the discussion of imap above.]=])
  solver_cholmod_replace_once(worker "${suffix_before}" "${suffix_after}")

  # 私有双精度实数 AAT 调用提供压缩的 A、F 及原 CSC 槽映射。
  # 用一次等价的无符号范围检查，并保持原乘加顺序。
  set(packed_before [=[            else
            {

                //--------------------------------------------------------------
                // copy the kth column of A*F into the supernode]=])
  set(packed_after [=[            #if defined (REAL) && defined (DOUBLE)
            else if (source_slots && Fx == NULL && Apacked && Fpacked)
            {
                const Int panel_col = psx + (k-k1)*nsrow;
                for (Int pf = Fp[k]; pf < Fp[k+1]; ++pf)
                {
                    const Int start = (Int) source_slots[pf];
                    const Int end = Ap[Fi[pf]+1];
                    const double fjk = Ax[start];
                    for (Int p = start; p < end; ++p)
                    {
                        const Int imap = Map[Ai[p]];
                        if ((uint64_t) imap < (uint64_t) nsrow)
                            Lx[panel_col+imap] += Ax[p] * fjk;
                    }
                }
            }
            #endif
            else
            {

                //--------------------------------------------------------------
                // copy the kth column of A*F into the supernode]=])
  solver_cholmod_replace_once(worker "${packed_before}" "${packed_after}")

  # 三层双引号包含必须都指向构建目录，否则编译器会优先采用下载目录中的原 worker。
  configure_file("${upstream}/cholmod_l_super_numeric.c"
    "${generated}/cholmod_l_super_numeric.c" COPYONLY)
  file(CONFIGURE OUTPUT "${generated}/cholmod_super_numeric.c" CONTENT "${numeric}" @ONLY NEWLINE_STYLE LF)
  file(CONFIGURE OUTPUT "${generated}/t_cholmod_super_numeric_worker.c" CONTENT "${worker}" @ONLY NEWLINE_STYLE LF)

  set(compiled "${generated}")
  if(SOLVER_AAT_SEGMENT_SCATTER)
    # 显式观察器仍从上面未改的历史入口生成，避免混入本轮算术路径。
    set(compiled "${CMAKE_CURRENT_BINARY_DIR}/solver-cholmod-aat-segment")
    file(MAKE_DIRECTORY "${compiled}")
    set(scatter_declaration [=[
#include <stdint.h>
void solver_cholmod_aat_scatter_segments(double* panel, int64_t leading,
    const double* update, int64_t rows, int64_t cols, const int64_t* map);
]=])
    string(PREPEND worker "${scatter_declaration}")
    set(scatter_begin [=[                Int j ;
                #pragma omp parallel for num_threads(nthreads) \]=])
    set(scatter_candidate [=[                #if defined(DOUBLE) && defined(REAL)
                if (source_slots != NULL && Fx == NULL && ndrow2 >= 16 && ndrow1 >= 2)
                {
                    #ifndef NDEBUG
                    for (Int i = 0 ; i < ndrow2 ; i++)
                    {
                        ASSERT (RelativeMap [i] >= 0 && RelativeMap [i] < nsrow) ;
                        ASSERT (i == 0 || RelativeMap [i-1] < RelativeMap [i]) ;
                        ASSERT (i >= ndrow1 || RelativeMap [i] < nscol) ;
                    }
                    #endif
                    solver_cholmod_aat_scatter_segments (Lx + psx, nsrow, C,
                        ndrow2, ndrow1, RelativeMap) ;
                }
                else
                #endif
                {
@scatter_begin@]=])
    string(CONFIGURE "${scatter_candidate}" scatter_candidate @ONLY)
    solver_cholmod_replace_once(worker "${scatter_begin}" "${scatter_candidate}")
    set(scatter_end [=[                        L_ASSEMBLESUB (Lx,q, C, i+ndrow2*j) ;
                    }
                }]=])
    solver_cholmod_replace_once(worker "${scatter_end}" "${scatter_end}\n                }")
    set(scatter_bridge [=[
#include "aat_segment_scatter.hpp"

extern "C" void solver_cholmod_aat_scatter_segments(double* panel, std::int64_t leading,
    const double* update, std::int64_t rows, std::int64_t cols, const std::int64_t* map) noexcept {
  solver::detail::aat_segment_scatter::scatter(panel, leading, update, rows, cols, map);
}
]=])
    configure_file("${upstream}/cholmod_l_super_numeric.c"
      "${compiled}/cholmod_l_super_numeric.c" COPYONLY)
    file(CONFIGURE OUTPUT "${compiled}/cholmod_super_numeric.c" CONTENT "${numeric}" @ONLY NEWLINE_STYLE LF)
    file(CONFIGURE OUTPUT "${compiled}/t_cholmod_super_numeric_worker.c" CONTENT "${worker}" @ONLY NEWLINE_STYLE LF)
    file(CONFIGURE OUTPUT "${compiled}/segment_scatter.cpp" CONTENT "${scatter_bridge}" @ONLY NEWLINE_STYLE LF)
  endif()

  add_library(solver_cholmod_aat_suffix STATIC "${compiled}/cholmod_l_super_numeric.c")
  if(SOLVER_AAT_SEGMENT_SCATTER)
    target_sources(solver_cholmod_aat_suffix PRIVATE "${compiled}/segment_scatter.cpp")
    target_include_directories(solver_cholmod_aat_suffix PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/third_party/cholmod")
  endif()
  set_target_properties(solver_cholmod_aat_suffix PROPERTIES
    C_STANDARD 11 C_STANDARD_REQUIRED ON C_EXTENSIONS ON)
  # 继承原目标实际编译配置，避免手写另一套 BLAS、平台和模块宏。
  target_compile_definitions(solver_cholmod_aat_suffix PRIVATE
    "$<TARGET_PROPERTY:CHOLMOD_static,COMPILE_DEFINITIONS>")
  target_compile_options(solver_cholmod_aat_suffix PRIVATE
    "$<TARGET_PROPERTY:CHOLMOD_static,COMPILE_OPTIONS>")
  target_include_directories(solver_cholmod_aat_suffix PRIVATE
    "$<TARGET_PROPERTY:CHOLMOD_static,INCLUDE_DIRECTORIES>")
  target_link_libraries(solver_cholmod_aat_suffix PRIVATE SuiteSparse::CHOLMOD_static)
endfunction()

solver_add_cholmod_aat_suffix()

# 显式分解观察使用独立目录与数值符号；原3个生成源不回写。
function(solver_add_cholmod_aat_factor_observation)
  if(NOT MINGW)
    return()
  endif()
  set(base "${CMAKE_CURRENT_BINARY_DIR}/solver-cholmod-aat")
  set(observed "${CMAKE_CURRENT_BINARY_DIR}/solver-cholmod-aat-factor-observation")
  file(MAKE_DIRECTORY "${observed}")
  file(READ "${base}/cholmod_super_numeric.c" observed_numeric)
  file(READ "${base}/t_cholmod_super_numeric_worker.c" observed_worker)
  solver_cholmod_replace_once(observed_numeric
    "int solver_cholmod_aat_numeric\n("
    "int solver_cholmod_aat_factor_observation_numeric\n(")

  # 维数槽逐字沿用上游BLAS_DUMP参数含义，未使用的stride槽保持0。
  # BLAS_DUMP本身绝不开启，以免改变公共Common布局。
  set(bridge [=[#ifdef BLAS_DUMP
#error "分解观察禁止BLAS_DUMP，不能改变公共Common布局"
#endif
#ifndef SOLVER_NORMAL_FACTOR_BRIDGE_DECLARED
#define SOLVER_NORMAL_FACTOR_BRIDGE_DECLARED
void solver_normal_factor_observation_worker_enter(void);
void solver_normal_factor_observation_blas_begin(int kernel,
    long long m, long long n, long long k, long long lda, long long ldb, long long ldc);
void solver_normal_factor_observation_blas_end(int kernel);
#endif
]=])
  string(PREPEND observed_worker "${bridge}")
  set(reset_before [=[    Common->CHOLMOD_ASSEMBLE_TIME2  = 0 ;
    #endif]=])
  set(reset_after [=[    Common->CHOLMOD_ASSEMBLE_TIME2  = 0 ;
    solver_normal_factor_observation_worker_enter();
    #endif]=])
  solver_cholmod_replace_once(observed_worker "${reset_before}" "${reset_after}")

  set(syrk_begin_before [=[                Common->CHOLMOD_CPU_SYRK_CALLS++ ;
                tstart = SUITESPARSE_TIME ;]=])
  set(syrk_begin_after [=[                Common->CHOLMOD_CPU_SYRK_CALLS++ ;
                solver_normal_factor_observation_blas_begin(0, ndrow1, ndcol, 0, ndrow, ndrow2, 0);
                tstart = SUITESPARSE_TIME ;]=])
  solver_cholmod_replace_once(observed_worker "${syrk_begin_before}" "${syrk_begin_after}")
  set(gemm_begin_before [=[                    Common->CHOLMOD_CPU_GEMM_CALLS++ ;
                    tstart = SUITESPARSE_TIME ;]=])
  set(gemm_begin_after [=[                    Common->CHOLMOD_CPU_GEMM_CALLS++ ;
                    solver_normal_factor_observation_blas_begin(4, ndrow3, ndrow1, ndcol, ndrow, ndrow, ndrow2);
                    tstart = SUITESPARSE_TIME ;]=])
  solver_cholmod_replace_once(observed_worker "${gemm_begin_before}" "${gemm_begin_after}")
  set(potrf_begin_before [=[            Common->CHOLMOD_CPU_POTRF_CALLS++ ;
            tstart = SUITESPARSE_TIME ;]=])
  set(potrf_begin_after [=[            Common->CHOLMOD_CPU_POTRF_CALLS++ ;
            solver_normal_factor_observation_blas_begin(8, nscol2, 0, 0, nsrow, 0, 0);
            tstart = SUITESPARSE_TIME ;]=])
  solver_cholmod_replace_once(observed_worker "${potrf_begin_before}" "${potrf_begin_after}")
  set(trsm_begin_before [=[                Common->CHOLMOD_CPU_TRSM_CALLS++ ;
                tstart = SUITESPARSE_TIME ;]=])
  set(trsm_begin_after [=[                Common->CHOLMOD_CPU_TRSM_CALLS++ ;
                solver_normal_factor_observation_blas_begin(12, nsrow2, nscol2, 0, nsrow, nsrow, 0);
                tstart = SUITESPARSE_TIME ;]=])
  solver_cholmod_replace_once(observed_worker "${trsm_begin_before}" "${trsm_begin_after}")
  # 原SUITESPARSE_TIME与Common TIME语句保留；实际QPC整数账本另存，不把零时间当费用。
  foreach(pair "SYRK,0" "GEMM,4" "POTRF,8" "TRSM,12")
    string(REPLACE "," ";" fields "${pair}")
    list(GET fields 0 kind)
    list(GET fields 1 identifier)
    set(end_before "Common->CHOLMOD_CPU_${kind}_TIME += blas_time ;")
    set(end_after "Common->CHOLMOD_CPU_${kind}_TIME += blas_time ;\n                solver_normal_factor_observation_blas_end(${identifier});")
    solver_cholmod_replace_once(observed_worker "${end_before}" "${end_after}")
  endforeach()

  configure_file("${base}/cholmod_l_super_numeric.c" "${observed}/cholmod_l_super_numeric.c" COPYONLY)
  file(CONFIGURE OUTPUT "${observed}/cholmod_super_numeric.c" CONTENT "${observed_numeric}" @ONLY NEWLINE_STYLE LF)
  file(CONFIGURE OUTPUT "${observed}/t_cholmod_super_numeric_worker.c" CONTENT "${observed_worker}" @ONLY NEWLINE_STYLE LF)
  add_library(solver_cholmod_aat_factor_observation STATIC EXCLUDE_FROM_ALL "${observed}/cholmod_l_super_numeric.c")
  set_target_properties(solver_cholmod_aat_factor_observation PROPERTIES
    C_STANDARD 11 C_STANDARD_REQUIRED ON C_EXTENSIONS ON)
  target_compile_definitions(solver_cholmod_aat_factor_observation PRIVATE
    "$<TARGET_PROPERTY:CHOLMOD_static,COMPILE_DEFINITIONS>" BLAS_TIMER=1)
  target_compile_options(solver_cholmod_aat_factor_observation PRIVATE
    "$<TARGET_PROPERTY:CHOLMOD_static,COMPILE_OPTIONS>")
  target_include_directories(solver_cholmod_aat_factor_observation PRIVATE
    "$<TARGET_PROPERTY:CHOLMOD_static,INCLUDE_DIRECTORIES>")
  target_link_libraries(solver_cholmod_aat_factor_observation PRIVATE SuiteSparse::CHOLMOD_static)
endfunction()

solver_add_cholmod_aat_factor_observation()
