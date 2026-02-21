cmake_minimum_required(VERSION 3.20)

project(cmake_test LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

add_executable(explicit5
    src/explicit5.cpp
)

add_executable(implicit5
    src/implicit5.cpp
)

add_executable(test
    src/test.cpp
)

target_include_directories(test
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/includes/common
        ${CMAKE_CURRENT_SOURCE_DIR}/includes/physics
        ${CMAKE_CURRENT_SOURCE_DIR}/includes/xml
)

target_include_directories(explicit5
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/includes/common
        ${CMAKE_CURRENT_SOURCE_DIR}/includes/physics
        ${CMAKE_CURRENT_SOURCE_DIR}/includes/xml
)

target_include_directories(implicit5
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/includes/common
        ${CMAKE_CURRENT_SOURCE_DIR}/includes/physics
        ${CMAKE_CURRENT_SOURCE_DIR}/includes/xml
)

