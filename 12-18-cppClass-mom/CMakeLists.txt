cmake_minimum_required(VERSION 3.23)

project(MomSolver
  DESCRIPTION "a simple mom solver"
  LANGUAGES CXX
)

set(CMAKE_CXX_COMPILER "/home/haku/.local/bin/g++")
set(CMAKE_EXPORT_COMPILE_COMMANDS on)

add_executable(mom_solver)

target_compile_features(mom_solver
  PUBLIC cxx_std_23
)

target_sources(mom_solver
  PRIVATE
    src/main.cpp
)
target_include_directories(mom_solver
  PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)

set_target_properties(mom_solver PROPERTIES
  OUTPUT_NAME "haku_solver"
  OUTPUT_NAME_DEBUG "haku_solver_d"
  OUTPUT_NAME_RELEASE "haku_solver_r"
  RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/execute"
)
