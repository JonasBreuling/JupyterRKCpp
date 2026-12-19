cmake_minimum_required(VERSION 3.24)
project(basics LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)            # same as -std=c++17
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)       # optimized, like -O2/-O3
endif()

# TODO (gap 5): add the program hello (from hello.cpp) and the program euler_vector
#                (from euler_vector.cpp and energy.cpp, with the include folder include/)
# ===== BEGIN SOLUTION (gap 5) =====
add_executable(hello hello.cpp)
add_executable(euler_vector euler_vector.cpp energy.cpp)
target_include_directories(euler_vector PRIVATE include)   # same as -I basics/include
# ===== END SOLUTION (gap 5) =====

# Friendly message while gap 5 is still open
foreach(prog hello euler_vector)
  if(NOT TARGET ${prog})
    message(WARNING "gap 5 is still open: the program '${prog}' is not defined yet (add_executable)")
  endif()
endforeach()
