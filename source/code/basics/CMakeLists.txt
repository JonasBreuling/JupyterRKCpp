cmake_minimum_required(VERSION 3.24)
project(basics LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)            # same as -std=c++17
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)       # optimized, like -O2/-O3
endif()

# BEGIN SOLUTION
add_executable(hello hello.cpp)
add_executable(euler_vector euler_vector.cpp)
# END SOLUTION
#S # TODO (gap 5): add the two programs hello (from hello.cpp) and euler_vector (from euler_vector.cpp)
