cmake_minimum_required(VERSION 3.10)
project(DiceVar)

set(CMAKE_CXX_STANDARD 20)

add_executable(DiceVar reading.cpp printing.cpp conversion.cpp main.cpp)
