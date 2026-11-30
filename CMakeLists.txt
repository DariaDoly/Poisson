cmake_minimum_required(VERSION 3.20)
project(poisson CXX)
add_compile_options(-Wall -Wextra)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

find_package(Eigen3 3.3 REQUIRED NO_MODULE)

add_library(numerics grid.cpp)

add_executable(poisson poisson.cpp)
target_link_libraries(poisson PRIVATE Eigen3::Eigen numerics)

add_executable(poisson2d poisson2d.cpp)
target_link_libraries(poisson2d PRIVATE Eigen3::Eigen numerics)