# A stand-in for the registration of CATChem's NUOPC tests, run by
# tests/test_mpi_test_launch.py. It registers one test of a program that is
# already there, so no compiler and no MPI are needed.
#
#   CATCHEM_TEST_MODULE   cmake/CATChemMpiTest.cmake
#   CATCHEM_TEST_PROGRAM  the program the test runs
#   CATCHEM_TEST_TARGET   the target to register (default: program)
#   MPIEXEC_*             as find_package(MPI) would have set them
cmake_minimum_required(VERSION 3.20.2)
project(catchem_mpi_test_launch LANGUAGES NONE)
enable_testing()

include("${CATCHEM_TEST_MODULE}")

add_executable(program IMPORTED)
set_target_properties(
  program
  PROPERTIES IMPORTED_LOCATION "${CATCHEM_TEST_PROGRAM}"
)

if(NOT CATCHEM_TEST_TARGET)
  set(CATCHEM_TEST_TARGET program)
endif()
catchem_add_mpi_test(
  NAME one_rank
  TARGET ${CATCHEM_TEST_TARGET}
  ARGS first second
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
