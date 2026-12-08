cmake_minimum_required(VERSION 3.10)

# Project Information
project(TREES)
set(TREES_VERSION_MAJOR 1)

# Compiler information
enable_language(Fortran)

if (CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
  message(STATUS "Using GNU Compiler")
  set(FF_FLAGS "-O2 -g -ffixed-line-length-none")
elseif (CMAKE_Fortran_COMPILER_ID MATCHES "INTEL")
  message(STATUS "Using INTEL Compiler")
  set(FF_FLAGS "-O2 -g -extend-source")
elseif (CMAKE_Fortran_COMPILER_ID MATCHES "CRAY")
  message(STATUS "Using CRAY Compiler")
  set(FF_FLAGS "-O2 -g -extend_source")
endif()

#find_package(MPI REQUIRED)
#add_compile_options(-Wall -Wextra -Werror -fcheck=all) # Flags for debugging
#add_compile_options(-ffpe-trap=invalid,zero,overflow -g -O0 -fbacktrace)

# Module dependecies
add_subdirectory(ModularDUET)
add_subdirectory(ModularMEH)

# Build
set(Trees_SRCS
  variables.F90 main.F90 define_variables.F90
  power_parser.F90 io.F90 metryc.F90 shapes.F90
  distribution.F90 fuels_create.F90
  fuel_read.F90 trees_read.F90)

set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/opt)
add_executable(trees.exe ${Trees_SRCS})
set_target_properties(trees.exe PROPERTIES COMPILE_FLAGS "${FF_FLAGS}")
target_link_libraries(trees.exe DUET MEH)

# Make Clean Instructions
SET_DIRECTORY_PROPERTIES(PROPERTIES ADDITIONAL_MAKE_CLEAN_FILES
  "opt/*;trees.exe;DUET/*.a;DUET/*mod;MEH/*.a;MEH/*mod")
