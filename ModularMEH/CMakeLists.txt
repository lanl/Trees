cmake_minimum_required(VERSION 3.10)

# Project Information
project(MEH)
set(MEH_VERSION_MAJOR 1)
set(MEH_VERSION_MINOR 1.0)
set(MEH_VERSION "${MEH_VERSION_MAJOR}.${MEH_VERSION_MINOR}")

# Build
set(MEH_SRCS
  ../variables.F90 ../power_parser.F90 ../metryc.F90     # External Dependencies
  variablesMEH.F90 mainMEH.F90 HeatTermsMEH.F90          # Internal Source Files
  solarMEH.F90)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/../opt)
set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/../opt)
add_library(MEH STATIC ${MEH_SRCS})
