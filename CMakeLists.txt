cmake_minimum_required(VERSION 3.10)
project(DiceVar)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Default to an optimized build when no build type is given
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type (Debug, Release, RelWithDebInfo, MinSizeRel)" FORCE)
endif()

option(DICEVAR_OPENMP "Parallelize with OpenMP when available" ON)
option(DICEVAR_LTO "Use link-time optimization in optimized builds when supported" ON)
option(DICEVAR_NATIVE "Optimize for the CPU of the build machine (the binary may not run on other CPUs)" OFF)
option(DICEVAR_TRACE "Print the FCIDUMP and every excitation (very slow, only for tiny test cases)" OFF)

add_executable(DiceVar reading.cpp printing.cpp conversion.cpp main.cpp)

if(DICEVAR_TRACE)
    target_compile_definitions(DiceVar PRIVATE DICEVAR_TRACE)
endif()

if(DICEVAR_OPENMP)
    # Apple clang has no OpenMP runtime of its own: use Homebrew's libomp
    if(CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang" AND NOT OpenMP_CXX_FLAGS)
        execute_process(COMMAND brew --prefix libomp
            OUTPUT_VARIABLE DICEVAR_BREW_LIBOMP OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
        find_path(DICEVAR_LIBOMP_INCLUDE omp.h NO_DEFAULT_PATH
            PATHS ${DICEVAR_BREW_LIBOMP}/include /opt/homebrew/opt/libomp/include /usr/local/opt/libomp/include)
        find_library(DICEVAR_LIBOMP_LIBRARY omp NO_DEFAULT_PATH
            PATHS ${DICEVAR_BREW_LIBOMP}/lib /opt/homebrew/opt/libomp/lib /usr/local/opt/libomp/lib)
        if(DICEVAR_LIBOMP_INCLUDE AND DICEVAR_LIBOMP_LIBRARY)
            set(OpenMP_CXX_FLAGS "-Xclang -fopenmp -I${DICEVAR_LIBOMP_INCLUDE}")
            set(OpenMP_CXX_LIB_NAMES "omp")
            set(OpenMP_omp_LIBRARY "${DICEVAR_LIBOMP_LIBRARY}")
        endif()
    endif()

    find_package(OpenMP COMPONENTS CXX)
    if(OpenMP_CXX_FOUND)
        target_link_libraries(DiceVar PRIVATE OpenMP::OpenMP_CXX)
    else()
        message(WARNING "OpenMP not found: DiceVar will run on a single thread (on macOS: brew install libomp)")
    endif()
endif()

if(DICEVAR_LTO)
    include(CheckIPOSupported)
    check_ipo_supported(RESULT DICEVAR_IPO_SUPPORTED OUTPUT DICEVAR_IPO_OUTPUT LANGUAGES CXX)
    if(DICEVAR_IPO_SUPPORTED)
        set_target_properties(DiceVar PROPERTIES
            INTERPROCEDURAL_OPTIMIZATION_RELEASE TRUE
            INTERPROCEDURAL_OPTIMIZATION_RELWITHDEBINFO TRUE)
    else()
        message(STATUS "Link-time optimization not supported: ${DICEVAR_IPO_OUTPUT}")
    endif()
endif()

if(DICEVAR_NATIVE)
    include(CheckCXXCompilerFlag)
    check_cxx_compiler_flag("-march=native" DICEVAR_HAS_MARCH_NATIVE)
    if(DICEVAR_HAS_MARCH_NATIVE)
        target_compile_options(DiceVar PRIVATE -march=native)
    else()
        check_cxx_compiler_flag("-mcpu=native" DICEVAR_HAS_MCPU_NATIVE)
        if(DICEVAR_HAS_MCPU_NATIVE)
            target_compile_options(DiceVar PRIVATE -mcpu=native)
        else()
            message(WARNING "DICEVAR_NATIVE is ON but the compiler accepts neither -march=native nor -mcpu=native")
        endif()
    endif()
endif()

# Regression test: run every case listed in tests/reference.txt that exists in
# DICEVAR_EXAMPLES_DIR and compare the final variance with its reference value
enable_testing()
set(DICEVAR_EXAMPLES_DIR "${CMAKE_CURRENT_SOURCE_DIR}/examples" CACHE PATH
    "Directory holding one subdirectory (with FCIDUMP and dets.bin) per test case")
add_test(NAME regression
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_regression.sh
            $<TARGET_FILE:DiceVar> ${DICEVAR_EXAMPLES_DIR} ${CMAKE_CURRENT_SOURCE_DIR}/tests/reference.txt)
set_tests_properties(regression PROPERTIES SKIP_RETURN_CODE 77)
