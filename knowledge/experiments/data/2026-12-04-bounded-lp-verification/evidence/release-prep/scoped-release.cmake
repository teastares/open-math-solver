# 显式项目发布钩子。普通配置保留 CMakeLists.txt 的 PGO OFF 默认。
include("${CMAKE_SOURCE_DIR}/third_party/cholmod/cholmod_release_path_map.cmake")

function(solver_scope_verification_release_pgo)
  if(NOT SOLVER_PGO_MODE STREQUAL "USE")
    return()
  endif()

  set(profile "${CMAKE_CURRENT_FUNCTION_LIST_DIR}/verification-root.profdata")
  if(NOT EXISTS "${profile}" OR IS_DIRECTORY "${profile}")
    message(FATAL_ERROR "正式验算 PGO 缺少已归档的根映射 profile")
  endif()
  file(SHA256 "${profile}" profile_sha)
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${profile}")

  foreach(source IN ITEMS src/verification.cpp src/lp_optimality.cpp)
    set_property(SOURCE "${source}" APPEND PROPERTY COMPILE_OPTIONS
      "$<$<CONFIG:Release>:-fprofile-use=${profile}>")
    set_property(SOURCE "${source}" APPEND PROPERTY COMPILE_DEFINITIONS
      "$<$<CONFIG:Release>:SOLVER_VERIFICATION_PGO_SHA256=${profile_sha}>")
    set_property(SOURCE "${source}" APPEND PROPERTY OBJECT_DEPENDS "${profile}")
  endforeach()
endfunction()

cmake_language(DEFER CALL solver_scope_verification_release_pgo)

