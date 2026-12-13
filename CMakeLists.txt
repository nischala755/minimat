cmake_minimum_required(VERSION 3.16)
project(minimat LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
add_executable(minimat src/main.cpp)
enable_testing()
add_test(NAME demo COMMAND minimat ${CMAKE_CURRENT_SOURCE_DIR}/examples/demo.m)

