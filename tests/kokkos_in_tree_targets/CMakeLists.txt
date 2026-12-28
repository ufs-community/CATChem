# A stand-in for the tree of a host model in which Kokkos is already there when
# CATChem looks for it, in the two forms CATChem meets:
#
# - built from source by a component added earlier: Kokkos::<name> is an ALIAS
#   of a target of that build, and an ALIAS takes no properties;
# - an install with the packaging bug catchem_drop_missing_kokkos_include_dirs()
#   is there for: an imported target that names an include directory that does
#   not exist.
#
# The test is the configure itself, which needs no compiler:
#   cmake -S tests/kokkos_in_tree_targets -B <dir> -DCATCHEM_SOURCE_DIR=<CATChem>
cmake_minimum_required(VERSION 3.20)
project(kokkos_in_tree_targets LANGUAGES NONE)

if(NOT CATCHEM_SOURCE_DIR)
  message(FATAL_ERROR "CATCHEM_SOURCE_DIR is required")
endif()

set(_missing "${CMAKE_CURRENT_BINARY_DIR}/no-such-include")
set(_generator_expression "$<BUILD_INTERFACE:${_missing}>")

# Built from source in this tree.
add_library(kokkoscore INTERFACE)
target_include_directories(kokkoscore INTERFACE "${_generator_expression}")
add_library(Kokkos::kokkoscore ALIAS kokkoscore)
add_library(kokkos INTERFACE)
target_link_libraries(kokkos INTERFACE kokkoscore)
add_library(Kokkos::kokkos ALIAS kokkos)

# Installed, with the packaging bug.
add_library(Kokkos::kokkoscontainers INTERFACE IMPORTED)
set_target_properties(
  Kokkos::kokkoscontainers
  PROPERTIES
    INTERFACE_INCLUDE_DIRECTORIES
      "${_missing};${CMAKE_CURRENT_SOURCE_DIR};${_generator_expression}"
)

include("${CATCHEM_SOURCE_DIR}/cmake/CATChemKokkosTargets.cmake")
catchem_drop_missing_kokkos_include_dirs()

get_target_property(_in_tree kokkoscore INTERFACE_INCLUDE_DIRECTORIES)
if(NOT _in_tree STREQUAL _generator_expression)
  message(FATAL_ERROR "The in-tree target was changed: '${_in_tree}'")
endif()

get_target_property(
  _installed
  Kokkos::kokkoscontainers
  INTERFACE_INCLUDE_DIRECTORIES
)
set(_expected "${CMAKE_CURRENT_SOURCE_DIR};${_generator_expression}")
if(NOT _installed STREQUAL _expected)
  message(
    FATAL_ERROR
    "The installed target should keep '${_expected}', and has '${_installed}'"
  )
endif()
