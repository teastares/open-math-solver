# 通过 CMAKE_PROJECT_solver_INCLUDE 显式启用。映射的是诊断显示路径。
function(solver_map_cholmod_diagnostics)
  if(NOT CMAKE_C_COMPILER_ID STREQUAL "Clang" OR NOT TARGET CHOLMOD_static)
    message(FATAL_ERROR "CHOLMOD 诊断路径映射需要 Clang 和静态 CHOLMOD 目标")
  endif()
  if(NOT IS_ABSOLUTE "${SOLVER_CHOLMOD_DIAGNOSTIC_BUILD_ROOT}")
    message(FATAL_ERROR "SOLVER_CHOLMOD_DIAGNOSTIC_BUILD_ROOT 必须是绝对路径")
  endif()
  target_compile_options(CHOLMOD_static PRIVATE
    "-fmacro-prefix-map=${CMAKE_BINARY_DIR}=${SOLVER_CHOLMOD_DIAGNOSTIC_BUILD_ROOT}"
    "-fno-file-reproducible")
endfunction()

cmake_language(DEFER CALL solver_map_cholmod_diagnostics)

