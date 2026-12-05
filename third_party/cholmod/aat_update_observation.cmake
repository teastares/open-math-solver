# 沿用 CHOLMOD 超节点数值内核的上游版权和 GPL-2.0-or-later 许可。
# 只为显式观察生成副本。标准 AAT 产物和上游目录不改写。
include_guard(GLOBAL)

function(solver_update_observe_blas variable phase body)
  set(before "                if (solver_update_trace) solver_aat_update_observation_phase (${phase}, 1) ;")
  set(after "                if (solver_update_trace) solver_aat_update_observation_phase (${phase}, 0) ;")
  solver_cholmod_replace_once("${variable}" "${body}" "${before}\n${body}\n${after}")
  set("${variable}" "${${variable}}" PARENT_SCOPE)
endfunction()

function(solver_add_cholmod_aat_update_observation variant)
  if(NOT TARGET solver_cholmod_aat_suffix OR NOT COMMAND solver_cholmod_replace_once)
    message(FATAL_ERROR "后代更新观察须先配置正式 AAT 内核")
  endif()
  if(NOT MINGW OR CHOLMOD_USE_OPENMP OR CHOLMOD_USE_CUDA)
    message(FATAL_ERROR "后代更新观察使用已验证的 MinGW 串行 CPU AAT")
  endif()

  set(generated "${CMAKE_CURRENT_BINARY_DIR}/solver-cholmod-aat-update-observation-${variant}")
  set(symbol "solver_cholmod_aat_update_observation_${variant}_numeric")
  if(variant STREQUAL "legacy")
    set(base "${CMAKE_CURRENT_BINARY_DIR}/solver-cholmod-aat")
    set(old_symbol "solver_cholmod_aat_numeric")
    set(variant_id 0)
  elseif(variant STREQUAL "direct")
    # 该算法未进入生产。仅显式观察从第 188 轮归档导入三份冻结产物。
    set(base "${CMAKE_CURRENT_SOURCE_DIR}/knowledge/experiments/data/2026-12-03-cholmod-direct-update/evidence/generated/solver-cholmod-aat-direct-update")
    set(units cholmod_l_super_numeric.c cholmod_super_numeric.c t_cholmod_super_numeric_worker.c)
    set(expected_sha
      7cef2cd944a93c72592e33e006adb3d8655f240511f86ddbe8a695bc52caaf6e
      7812927383ab18d38902d5d8daa34d7bf32d9429ad0159b39376ce1233ca5673
      5fe346aa448a64d92bdf4e0fbfea01898f3d8abb64fde5f2d00665ed0ea9530b)
    foreach(unit digest IN ZIP_LISTS units expected_sha)
      set(archived "${base}/${unit}")
      if(NOT EXISTS "${archived}")
        message(FATAL_ERROR "冻结的第 188 轮候选源缺失：${archived}")
      endif()
      file(SHA256 "${archived}" actual_sha)
      if(NOT actual_sha STREQUAL digest)
        message(FATAL_ERROR "冻结的第 188 轮候选源散列不符：${archived}")
      endif()
      set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${archived}")
    endforeach()
    set(old_symbol "solver_cholmod_aat_direct_update_numeric")
    set(variant_id 1)
  else()
    message(FATAL_ERROR "未知后代更新观察变体：${variant}")
  endif()

  file(MAKE_DIRECTORY "${generated}")
  file(READ "${base}/cholmod_super_numeric.c" numeric)
  file(READ "${base}/t_cholmod_super_numeric_worker.c" worker)
  solver_cholmod_replace_once(numeric "int ${old_symbol}\n(" "int ${symbol}\n(")

  set(bridge [=[#ifdef BLAS_DUMP
#error "后代更新观察禁止修改 CHOLMOD Common 布局"
#endif
#ifndef SOLVER_AAT_UPDATE_BRIDGE_DECLARED
#define SOLVER_AAT_UPDATE_BRIDGE_DECLARED
void solver_aat_update_observation_worker_enter(int variant);
void solver_aat_update_observation_begin(int variant, int repeat, long long n_top,
    long long n_all, long long k);
void solver_aat_update_observation_phase(int phase, int begin);
void solver_aat_update_observation_end(int eligible, int applied, int blas_ok_before,
    int blas_ok_after, int endpoint_eligible, int strictly_increasing);
#endif
]=])
  string(PREPEND worker "${bridge}")

  # Common 整数统计先由上游清零，之后记录本次真实 worker 入口。
  set(enter_before [=[    stype = A->stype ;

    if (stype != 0)]=])
  set(enter_after [=[    #if defined (DOUBLE) && defined (REAL)
    if (source_slots != NULL) solver_aat_update_observation_worker_enter (@variant_id@) ;
    #endif
@enter_before@]=])
  string(CONFIGURE "${enter_after}" enter_after @ONLY)
  solver_cholmod_replace_once(worker "${enter_before}" "${enter_after}")

  set(begin_before [=[                // GPU not installed, or not used]=])
  set(begin_after [=[                // GPU not installed, or not used

                #if defined (DOUBLE) && defined (REAL)
                const int solver_update_trace = source_slots != NULL ;
                const int solver_update_blas_before = Common->blas_ok != FALSE ;
                if (solver_update_trace)
                    solver_aat_update_observation_begin (@variant_id@,
                        repeat_supernode != FALSE, ndrow1, ndrow2, ndcol) ;
                #endif]=])
  string(CONFIGURE "${begin_after}" begin_after @ONLY)
  solver_cholmod_replace_once(worker "${begin_before}" "${begin_after}")

  if(variant STREQUAL "legacy")
    set(syrk [=[                SUITESPARSE_BLAS_dsyrk ("L", "N",
                    ndrow1, ndcol,              // N, K: L1 is ndrow1-by-ndcol
                    one,                        // ALPHA:  1
                    Lx + L_ENTRY*pdx1, ndrow,   // A, LDA: L1, ndrow
                    zero,                       // BETA:   0
                    C, ndrow2,                  // C, LDC: C1
                    Common->blas_ok) ;]=])
    set(gemm [=[                    SUITESPARSE_BLAS_dgemm ("N", "C",
                        ndrow3, ndrow1, ndcol,          // M, N, K
                        one,                            // ALPHA:  1
                        Lx + L_ENTRY*(pdx1 + ndrow1),   // A, LDA: L2
                        ndrow,                          // ndrow
                        Lx + L_ENTRY*pdx1,              // B, LDB: L1
                        ndrow,                          // ndrow
                        zero,                           // BETA:   0
                        C + L_ENTRY*ndrow1,             // C, LDC: C2
                        ndrow2,
                        Common->blas_ok) ;]=])
    set(mapping [=[                Int i ;
                #pragma omp parallel for num_threads(nthreads)   \
                    if ( ndrow2 > 64 )
                for (i = 0 ; i < ndrow2 ; i++)
                {
                    RelativeMap [i] = Map [Ls [pdi1 + i]] ;
                    ASSERT (RelativeMap [i] >= 0 && RelativeMap [i] < nsrow) ;
                }]=])
    # 其余模板保留原映射循环，不引用 double 专用的观察状态。
    set(mapping_start [=[                #if defined (DOUBLE) && defined (REAL)
                if (solver_update_trace) solver_aat_update_observation_phase (3, 1) ;
                #endif]=])
    set(mapping_end [=[                #if defined (DOUBLE) && defined (REAL)
                if (solver_update_trace) solver_aat_update_observation_phase (3, 0) ;
                #endif]=])
    solver_cholmod_replace_once(worker "${mapping}" "${mapping_start}\n${mapping}\n${mapping_end}")
  else()
    # 资格窗含冻结候选实际写相对映射、核对连续和选择目标的整个段落。
    set(qual_start [=[                static const double minus_one = -1.0 ;]=])
    set(qual_end [=[                #ifdef SOLVER_CHOLMOD_AAT_DIRECT_UPDATE_TEST]=])
    solver_cholmod_replace_once(worker "${qual_start}"
      "                if (solver_update_trace) solver_aat_update_observation_phase (0, 1) ;\n${qual_start}")
    solver_cholmod_replace_once(worker "${qual_end}"
      "                if (solver_update_trace) solver_aat_update_observation_phase (0, 0) ;\n\n${qual_end}")
    set(syrk [=[                SUITESPARSE_BLAS_dsyrk ("L", "N",
                    ndrow1, ndcol, alpha,
                    Lx + L_ENTRY*pdx1, ndrow,
                    beta_update, destination, destination_ld, Common->blas_ok) ;]=])
    set(gemm [=[                    SUITESPARSE_BLAS_dgemm ("N", "C",
                        ndrow3, ndrow1, ndcol, alpha,
                        Lx + L_ENTRY*(pdx1 + ndrow1), ndrow,
                        Lx + L_ENTRY*pdx1, ndrow, beta_update,
                        destination + ndrow1, destination_ld, Common->blas_ok) ;]=])
  endif()
  # 两个窗口包住原 BLAS 宏，整数 ABI 拒绝仍是一次尝试。
  solver_update_observe_blas(worker 1 "${syrk}")
  solver_update_observe_blas(worker 2 "${gemm}")

  set(scatter_start [=[                Int j ;
                #pragma omp parallel for num_threads(nthreads) \]=])
  set(scatter_start_probe [=[                #if defined (DOUBLE) && defined (REAL)
                if (solver_update_trace) solver_aat_update_observation_phase (4, 1) ;
                #endif]=])
  solver_cholmod_replace_once(worker "${scatter_start}" "${scatter_start_probe}\n${scatter_start}")
  set(scatter_end [=[                        L_ASSEMBLESUB (Lx,q, C, i+ndrow2*j) ;
                    }
                }]=])
  set(scatter_end_probe [=[                #if defined (DOUBLE) && defined (REAL)
                if (solver_update_trace) solver_aat_update_observation_phase (4, 0) ;
                #endif]=])
  solver_cholmod_replace_once(worker "${scatter_end}" "${scatter_end}\n${scatter_end_probe}")

  if(variant STREQUAL "legacy")
    set(applied "0")
    set(audit_before [=[                #endif

            }

            #if defined ( CHOLMOD_HAS_CUDA ) && defined ( CHOLMOD_INT64 ) && defined (DOUBLE)
            else
            {
                supernodeUsedGPU = 1;]=])
  else()
    set(applied "direct_update != FALSE")
    set(audit_before [=[                #endif
                #if defined (DOUBLE) && defined (REAL)
                }
                #endif

            }

            #if defined ( CHOLMOD_HAS_CUDA ) && defined ( CHOLMOD_INT64 ) && defined (DOUBLE)
            else
            {
                supernodeUsedGPU = 1;]=])
  endif()
  set(audit_after [=[                #if defined (DOUBLE) && defined (REAL)
                if (solver_update_trace)
                {
                    // 在真实更新之后比较两种整数资格，避免提前读映射干扰原散写。
                    solver_aat_update_observation_phase (5, 1) ;
                    const Int first = RelativeMap [0] ;
                    const Int last = RelativeMap [ndrow2-1] ;
                    uint64_t mismatch = 0 ;
                    int increasing = TRUE ;
                    for (Int i = 1 ; i < ndrow2 ; i++)
                    {
                        const Int row = RelativeMap [i] ;
                        mismatch |= (uint64_t) row ^ ((uint64_t) first + (uint64_t) i) ;
                        increasing &= row > RelativeMap [i-1] ;
                    }
                    int ld_ok = TRUE ;
                    SUITESPARSE_TO_BLAS_INT (solver_update_ld_blas, nsrow, ld_ok) ;
                    const int in_bounds = first >= 0 && first <= nsrow - ndrow2 &&
                        first <= nscol - ndrow1 && ld_ok && solver_update_blas_before ;
                    const int eligible = in_bounds && mismatch == 0 ;
                    const int endpoint = in_bounds &&
                        (uint64_t) last == (uint64_t) first + (uint64_t) ndrow2 - 1 ;
                    solver_aat_update_observation_phase (5, 0) ;
                    solver_aat_update_observation_end (eligible, @applied@,
                        solver_update_blas_before, Common->blas_ok != FALSE,
                        endpoint, increasing) ;
                }
                #endif]=])
  string(CONFIGURE "${audit_after}" audit_after @ONLY)
  # 在 CPU 专用作用域结束处插入审计，保持 direct 的回落作用域原样闭合。
  string(REPLACE "\n\n            }\n\n            #if " "\n\n${audit_after}\n\n            }\n\n            #if "
    audit_with_hook "${audit_before}")
  if(audit_with_hook STREQUAL audit_before)
    message(FATAL_ERROR "后代更新观察的 CPU 结束锚点格式错误")
  endif()
  solver_cholmod_replace_once(worker "${audit_before}" "${audit_with_hook}")

  configure_file("${base}/cholmod_l_super_numeric.c" "${generated}/cholmod_l_super_numeric.c" COPYONLY)
  file(CONFIGURE OUTPUT "${generated}/cholmod_super_numeric.c" CONTENT "${numeric}" @ONLY NEWLINE_STYLE LF)
  file(CONFIGURE OUTPUT "${generated}/t_cholmod_super_numeric_worker.c" CONTENT "${worker}" @ONLY NEWLINE_STYLE LF)
  set(target "solver_cholmod_aat_update_observation_${variant}")
  add_library("${target}" STATIC EXCLUDE_FROM_ALL "${generated}/cholmod_l_super_numeric.c")
  set_target_properties("${target}" PROPERTIES C_STANDARD 11 C_STANDARD_REQUIRED ON C_EXTENSIONS ON)
  target_compile_definitions("${target}" PRIVATE
    "$<TARGET_PROPERTY:CHOLMOD_static,COMPILE_DEFINITIONS>" BLAS_TIMER=1)
  target_compile_options("${target}" PRIVATE "$<TARGET_PROPERTY:CHOLMOD_static,COMPILE_OPTIONS>")
  target_include_directories("${target}" PRIVATE "$<TARGET_PROPERTY:CHOLMOD_static,INCLUDE_DIRECTORIES>")
  target_link_libraries("${target}" PRIVATE SuiteSparse::CHOLMOD_static)
endfunction()

solver_add_cholmod_aat_update_observation(legacy)
solver_add_cholmod_aat_update_observation(direct)
