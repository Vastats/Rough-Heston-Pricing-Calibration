cmake_minimum_required(VERSION 3.20)
project(rHestonCalibration LANGUAGES CXX)

# ----------------------------------------------------------------
# Compiler settings
# ----------------------------------------------------------------
set(CMAKE_CXX_STANDARD 20)              # <numbers>
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)   # compile_commands.json for the editor

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

add_compile_options(-Wall -Wextra)

# ----------------------------------------------------------------
# OpenMP (Apple clang needs Homebrew libomp: brew install libomp)
# ----------------------------------------------------------------
if(APPLE AND CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang")
    execute_process(COMMAND brew --prefix libomp
                    OUTPUT_VARIABLE LIBOMP_PREFIX
                    OUTPUT_STRIP_TRAILING_WHITESPACE
                    ERROR_QUIET)
    if(LIBOMP_PREFIX)
        set(OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp -I${LIBOMP_PREFIX}/include")
        set(OpenMP_CXX_LIB_NAMES "omp")
        set(OpenMP_omp_LIBRARY "${LIBOMP_PREFIX}/lib/libomp.dylib")
    endif()
endif()
find_package(OpenMP REQUIRED)

# ----------------------------------------------------------------
# Libraries
# ----------------------------------------------------------------
# Black implied volatility: Jaeckel's "Let's Be Rational" (third party, Excel bindings off, warnings off)
add_library(implied_vol STATIC
    third_party/lets_be_rational/lets_be_rational.cpp
    third_party/lets_be_rational/erf_cody.cpp
    third_party/lets_be_rational/normaldistribution.cpp
    third_party/lets_be_rational/rationalcubic.cpp
)
target_include_directories(implied_vol SYSTEM PUBLIC third_party/lets_be_rational)
target_compile_definitions(implied_vol PRIVATE NO_XL_API)
target_compile_options(implied_vol PRIVATE -w)

# rHeston: fractional Riccati solver, pricer, market inputs, calibration (L-SRTDE is header-only)
add_library(rheston STATIC
    src/riccati/fractional_adams.cpp
    src/riccati/ksi_parallel.cpp
    src/market/market_data.cpp
    src/pricing/pricer.cpp
    src/pricing/deformed_pricer.cpp
    src/pricing/heston.cpp
    src/calibration/objective.cpp
    src/calibration/calibrator.cpp
)
target_include_directories(rheston PUBLIC src)
target_link_libraries(rheston PUBLIC OpenMP::OpenMP_CXX PRIVATE implied_vol)

# ----------------------------------------------------------------
# Programs
# ----------------------------------------------------------------
foreach(app main_pricer main_cali main_compare)
    add_executable(${app} apps/${app}.cpp)
    target_link_libraries(${app} PRIVATE rheston implied_vol)
    target_compile_definitions(${app} PRIVATE
        DATA_DIR="${PROJECT_SOURCE_DIR}/data"
        RESULTS_DIR="${PROJECT_SOURCE_DIR}/results")
endforeach()

# ----------------------------------------------------------------
# Tests: ctest --test-dir build --output-on-failure
# ----------------------------------------------------------------
enable_testing()
add_executable(rheston_tests tests/tests.cpp)
target_link_libraries(rheston_tests PRIVATE rheston implied_vol)
add_test(NAME rheston_tests COMMAND rheston_tests)
