# 仅由显式指定 CMAKE_PROJECT_solver_INCLUDE 的发布构建加载。
if(NOT SOLVER_PGO_MODE STREQUAL "USE")
  return()
endif()
include("${CMAKE_SOURCE_DIR}/knowledge/experiments/data/2026-12-04-bounded-lp-verification/evidence/release-prep/scoped-release.cmake")

function(solver_r278_profile target source stem expected)
  set(profile "${CMAKE_CURRENT_FUNCTION_LIST_DIR}/${stem}.profdata")
  file(SHA256 "${profile}" digest)
  if(NOT digest STREQUAL expected)
    message(FATAL_ERROR "第 278 轮发布剖面校验失败 ${profile}")
  endif()
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${profile}")

  # 定义和编译选项都只作用于指定目标。普通观测与测试还会重复编译同一源文件。
  target_compile_definitions(${target} PRIVATE "$<$<CONFIG:Release>:SOLVER_R278_PGO_SHA256=${digest}>")
  set(active "$<AND:$<CONFIG:Release>,$<STREQUAL:$<TARGET_PROPERTY:NAME>,${target}>>")
  # 源级选项排在 solver_build_pgo 引入的普通剖面之后，保留弱链接模板的严格诊断。
  foreach(flag IN ITEMS "-fprofile-use=${profile}" "-mllvm" "-no-pgo-warn-mismatch-comdat-weak=false"
      "-Werror=backend-plugin" "-Werror=profile-instr-unprofiled")
    set_property(SOURCE "${source}" APPEND PROPERTY COMPILE_OPTIONS "$<${active}:${flag}>")
  endforeach()
endfunction()

cmake_language(DEFER CALL solver_r278_profile solver_ipm_shared src/ipm.cpp ipm
  dacdda789cdae55b1520679c80897d161d28738472d3b4e3c049146f8b2b337c)
cmake_language(DEFER CALL solver_r278_profile solver_normal_cholesky src/normal_cholesky.cpp normal
  4039b9e7916abc319ebedf64c406e390fe4cfd565fd50516712523b925cd17fb)
