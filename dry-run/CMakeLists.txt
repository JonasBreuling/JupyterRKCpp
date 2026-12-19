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
  set(FETCHCONTENT_SOURCE_DIR_EIGEN3 "$ENV{EIGEN_SOURCE_DIR}" CACHE PATH "" FORCE)
  message(STATUS "Eigen: using offline copy $ENV{EIGEN_SOURCE_DIR}")
endif()

include(FetchContent)
FetchContent_Declare(Eigen3 GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git GIT_TAG 5.0.1 GIT_SHALLOW TRUE)
FetchContent_MakeAvailable(Eigen3)

# --- our program and a test -----------------------------------------------------
add_executable(dry_run main.cpp)
target_link_libraries(dry_run PRIVATE Eigen3::Eigen)

enable_testing()
add_test(NAME rk4_harmonic_oscillator COMMAND dry_run test_output.csv)
