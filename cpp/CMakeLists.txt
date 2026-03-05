cmake_minimum_required(VERSION 3.15)
project(mac_solver VERSION 1.0.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Optimization flags
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

set(CMAKE_CXX_FLAGS_RELEASE "-O3 -march=native -DNDEBUG")
set(CMAKE_CXX_FLAGS_DEBUG "-g -O0")

# Enable profiling option
option(ENABLE_PROFILING "Enable profiling with gprof" OFF)

if(ENABLE_PROFILING)
    message(STATUS "Profiling enabled (gprof)")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -pg")
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -pg")
    set(CMAKE_SHARED_LINKER_FLAGS "${CMAKE_SHARED_LINKER_FLAGS} -pg")
endif()

# Find Eigen3
find_package(Eigen3 3.3 REQUIRED NO_MODULE)

# Optional: OpenMP for parallelization
find_package(OpenMP)
if(OpenMP_CXX_FOUND)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
endif()

# Include directories
include_directories(
    ${CMAKE_CURRENT_SOURCE_DIR}/include
    ${CMAKE_CURRENT_SOURCE_DIR}/external/spectra/include
)

# Library sources
set(LIB_SOURCES
    src/laplacian.cpp
    src/fiedler.cpp
    src/rounding.cpp
    src/frank_wolfe.cpp
    src/mac_solver.cpp
    src/backbone.cpp
)

# Create library
add_library(mac_solver STATIC ${LIB_SOURCES})
target_link_libraries(mac_solver PUBLIC Eigen3::Eigen)

if(OpenMP_CXX_FOUND)
    target_link_libraries(mac_solver PUBLIC OpenMP::OpenMP_CXX)
endif()

# Examples
add_executable(example_usage examples/example_usage.cpp)
target_link_libraries(example_usage mac_solver)

add_executable(benchmark examples/benchmark.cpp)
target_link_libraries(benchmark mac_solver)

add_executable(g2o_example examples/g2o_example.cpp)
target_link_libraries(g2o_example mac_solver)

# Installation
install(TARGETS mac_solver
    LIBRARY DESTINATION lib
    ARCHIVE DESTINATION lib
)

install(DIRECTORY include/mac DESTINATION include)
