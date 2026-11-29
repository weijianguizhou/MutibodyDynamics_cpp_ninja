cmake_minimum_required(VERSION 3.25)
project(MutibodyDynmics LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# 给 clangd 生成 build/compile_commands.json
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)



set(EIGEN_DIR "D:/libs/eigen-5.0.0" CACHE PATH "Eigen 头文件目录")
if(NOT EXISTS "${EIGEN_DIR}/Eigen/Dense")
    message(FATAL_ERROR "找不到 Eigen 头文件: ${EIGEN_DIR}")
endif()

# MinGW编译器开启源码UTF‑8
if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    add_compile_options(-finput-charset=UTF-8 -fexec-charset=UTF-8)
endif()

add_executable(main
    src/main.cpp
    src/math.cpp
    src/Model/model.cpp
    src/Model/fourbar.cpp
)
target_include_directories(main PRIVATE "${EIGEN_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/include")
