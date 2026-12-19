cmake_minimum_required(VERSION 3.24)
project(rk_course LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)        # optimized code (-O3); use Debug for gdb
endif()

# --- Eigen 5.0.1 via FetchContent -------------------------------------------------
# GIT_TAG selects the release; GIT_SHALLOW downloads only that version, not the whole history.
include(FetchContent)
# The Codespaces container ships a copy of Eigen in $EIGEN_SOURCE_DIR: use it instead of downloading.
if(DEFINED ENV{EIGEN_SOURCE_DIR} AND EXISTS "$ENV{EIGEN_SOURCE_DIR}")
  set(FETCHCONTENT_SOURCE_DIR_EIGEN3 "$ENV{EIGEN_SOURCE_DIR}")
endif()
FetchContent_Declare(Eigen3 GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git GIT_TAG 5.0.1 GIT_SHALLOW TRUE)
# TODO (gap 1): make Eigen available
# ===== BEGIN SOLUTION (gap 1) =====
FetchContent_MakeAvailable(Eigen3)
# ===== END SOLUTION (gap 1) =====

# --- our header-only solver library -------------------------------------------------
add_library(rk INTERFACE)
target_include_directories(rk INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include)
# TODO (gap 2): link rk (as INTERFACE) against Eigen3::Eigen
# ===== BEGIN SOLUTION (gap 2) =====
target_link_libraries(rk INTERFACE Eigen3::Eigen)
# ===== END SOLUTION (gap 2) =====

# --- one program per apps/*.cpp file --------------------------------------------------
file(GLOB APP_SOURCES CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/apps/*.cpp)
foreach(src ${APP_SOURCES})
  get_filename_component(name ${src} NAME_WE)   # apps/foo.cpp -> foo
  add_executable(${name} ${src})
  target_link_libraries(${name} PRIVATE rk)
  target_compile_options(${name} PRIVATE -Wall -Wextra)
endforeach()
