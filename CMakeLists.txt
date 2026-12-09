cmake_minimum_required(VERSION 3.10)
project(RobotKinematicsProject)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# ========================================
# 1. Eigen 依赖
# ========================================
find_package(Eigen3 3.3 REQUIRED NO_MODULE)

# ========================================
# 2. 自动扫描所有源码 + 头文件（核心修改）
# ========================================
# 自动扫描 src/ 下所有 .cpp 文件
file(GLOB_RECURSE KINEMATICS_SRC
        ${CMAKE_SOURCE_DIR}/src/*.cpp
)

# 自动扫描 include/ 下所有 .h/.hpp 文件
file(GLOB_RECURSE KINEMATICS_HEADERS
        ${CMAKE_SOURCE_DIR}/include/*.h
        ${CMAKE_SOURCE_DIR}/include/*.hpp
)

# ========================================
# 3. 包含目录
# ========================================
include_directories(
        ${CMAKE_SOURCE_DIR}/include
        ${EIGEN3_INCLUDE_DIR}
)

# ========================================
# 4. 静态库（自动包含所有扫描到的文件）
# ========================================
add_library(KinematicsLib STATIC
        ${KINEMATICS_SRC}
        ${KINEMATICS_HEADERS}
)

target_include_directories(KinematicsLib PUBLIC
        ${CMAKE_SOURCE_DIR}/include
        ${EIGEN3_INCLUDE_DIR}
)

# ========================================
# 5. 主程序
# ========================================
add_executable(KinematicsApp main.cpp)
target_link_libraries(KinematicsApp KinematicsLib)
