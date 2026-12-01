cmake_minimum_required(VERSION 3.25)

# 默认使用 Clang；必须在 project() 之前设置。
if(NOT DEFINED CMAKE_CXX_COMPILER)
    find_program(CLANGXX_EXECUTABLE NAMES clang++ REQUIRED)
    set(CMAKE_CXX_COMPILER "${CLANGXX_EXECUTABLE}" CACHE FILEPATH "C++ compiler")
endif()

project(MutibodyDynamics LANGUAGES CXX)

if(NOT CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    message(WARNING "当前编译器是 ${CMAKE_CXX_COMPILER_ID}，不是 Clang；如需切换，请删除 build/ 后重新配置。")
endif()

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

set(EIGEN_DIR "D:/libs/eigen-5.0.0" CACHE PATH "Eigen 头文件目录")
if(NOT EXISTS "${EIGEN_DIR}/Eigen/Dense")
    message(FATAL_ERROR "找不到 Eigen 头文件: ${EIGEN_DIR}")
endif()

file(GLOB_RECURSE MUTIBODY_SOURCES CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp")

add_executable(main ${MUTIBODY_SOURCES})
target_include_directories(main PRIVATE
    "${EIGEN_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/include")
