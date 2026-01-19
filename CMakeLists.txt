cmake_minimum_required(VERSION 4.1)
project(variance)

set(CMAKE_CXX_STANDARD 20)

add_executable(variance reading.cpp printing.cpp conversion.cpp main.cpp)
