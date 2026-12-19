cmake_minimum_required(VERSION 3.24)
project(rk_dry_run LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

# --- Eigen via FetchContent ---------------------------------------------------
# Online: download the pinned release. Offline: the course container ships a copy in
# $EIGEN_SOURCE_DIR, which FetchContent uses instead of downloading.
option(RK_USE_OFFLINE_EIGEN "Use the Eigen copy from $EIGEN_SOURCE_DIR if it exists" ON)
if(RK_USE_OFFLINE_EIGEN AND DEFINED ENV{EIGEN_SOURCE_DIR} AND EXISTS "$ENV{EIGEN_SOURCE_DIR}")
  set(FETCHCONTENT_SOURCE_DIR_EIGEN "$ENV{EIGEN_SOURCE_DIR}" CACHE PATH "" FORCE)
  message(STATUS "Eigen: using offline copy $ENV{EIGEN_SOURCE_DIR}")
endif()

set(BUILD_TESTING OFF CACHE BOOL "" FORCE)      # do not configure Eigen's own tests
set(EIGEN_BUILD_DOC OFF CACHE BOOL "" FORCE)
set(EIGEN_BUILD_PKGCONFIG OFF CACHE BOOL "" FORCE)

include(FetchContent)
FetchContent_Declare(eigen
  URL      https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz
  URL_HASH SHA256=8586084f71f9bde545ee7fa6d00288b264a2b7ac3607b974e54d13e7162c1c72
  DOWNLOAD_EXTRACT_TIMESTAMP TRUE)
FetchContent_MakeAvailable(eigen)

# --- our program and a test -----------------------------------------------------
add_executable(dry_run main.cpp)
target_link_libraries(dry_run PRIVATE Eigen3::Eigen)

enable_testing()
add_test(NAME rk4_harmonic_oscillator COMMAND dry_run test_output.csv)
