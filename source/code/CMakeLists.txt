cmake_minimum_required(VERSION 3.24)
project(rk_course LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)        # optimized code (-O3); use Debug for gdb
endif()

# --- Eigen 3.4.0, pinned by its SHA256 hash ---------------------------------------
set(BUILD_TESTING OFF CACHE BOOL "" FORCE)      # do not configure Eigen's own tests
set(EIGEN_BUILD_DOC OFF CACHE BOOL "" FORCE)
set(EIGEN_BUILD_PKGCONFIG OFF CACHE BOOL "" FORCE)
include(FetchContent)
# The Codespaces container ships a copy of Eigen in $EIGEN_SOURCE_DIR: use it instead of downloading.
if(DEFINED ENV{EIGEN_SOURCE_DIR} AND EXISTS "$ENV{EIGEN_SOURCE_DIR}")
  set(FETCHCONTENT_SOURCE_DIR_EIGEN "$ENV{EIGEN_SOURCE_DIR}")
endif()
FetchContent_Declare(eigen
  URL      https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz
  URL_HASH SHA256=8586084f71f9bde545ee7fa6d00288b264a2b7ac3607b974e54d13e7162c1c72
  DOWNLOAD_EXTRACT_TIMESTAMP TRUE)
# BEGIN SOLUTION
FetchContent_MakeAvailable(eigen)
# END SOLUTION
#S # TODO (gap 1): make Eigen available

# --- our header-only solver library -------------------------------------------------
add_library(rk INTERFACE)
target_include_directories(rk INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include)
# BEGIN SOLUTION
target_link_libraries(rk INTERFACE Eigen3::Eigen)
# END SOLUTION
#S # TODO (gap 2): link rk (as INTERFACE) against Eigen3::Eigen

# --- one program per apps/*.cpp file --------------------------------------------------
file(GLOB APP_SOURCES CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/apps/*.cpp)
foreach(src ${APP_SOURCES})
  get_filename_component(name ${src} NAME_WE)   # apps/foo.cpp -> foo
  add_executable(${name} ${src})
  target_link_libraries(${name} PRIVATE rk)
  target_compile_options(${name} PRIVATE -Wall -Wextra)
endforeach()
