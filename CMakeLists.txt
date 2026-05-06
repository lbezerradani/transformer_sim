cmake_minimum_required(VERSION 3.20)
project(TransformerSim CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(MPI REQUIRED)

add_executable(transformer_solver src/main.cpp)

target_link_libraries(transformer_solver PRIVATE MPI::MPI_CXX)