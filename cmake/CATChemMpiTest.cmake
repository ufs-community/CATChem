# catchem_add_mpi_test(
#   NAME <test> TARGET <executable target> [ARGS <argument>...]
#   WORKING_DIRECTORY <directory>
# )
#
# Registers a test of a program that initialises MPI (the NUOPC tests: ESMF
# does it) as one rank under the launcher find_package(MPI) found:
#
#   ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
#     <program> ${MPIEXEC_POSTFLAGS} <arguments>
#
# Some MPI libraries cannot initialise in a process that no launcher started:
# under Intel MPI inside a Slurm job such a program stops in MPI_Init with
# "PMI2_Job_GetId returned 14". A launcher is what every MPI library supports,
# and it is chosen at configure time like any other MPI setting, for example
# -DMPIEXEC_EXECUTABLE=<path to srun> -DMPIEXEC_NUMPROC_FLAG=-n. Without a
# launcher the program is run by itself, as before.
#
# The two OMPI_ variables let OpenMPI's mpiexec start as root, which is what a
# container's tests run as; no other MPI library reads them.
include_guard(GLOBAL)

function(catchem_add_mpi_test)
  cmake_parse_arguments(ARG "" "NAME;TARGET;WORKING_DIRECTORY" "ARGS" ${ARGN})
  if(
    ARG_UNPARSED_ARGUMENTS
    OR NOT ARG_NAME
    OR NOT ARG_TARGET
    OR NOT ARG_WORKING_DIRECTORY
  )
    message(
      FATAL_ERROR
      "catchem_add_mpi_test(NAME <test> TARGET <target> [ARGS ...] WORKING_DIRECTORY <dir>): got '${ARGN}'"
    )
  endif()
  if(NOT TARGET ${ARG_TARGET})
    message(
      FATAL_ERROR
      "Cannot add CATChem test '${ARG_NAME}': '${ARG_TARGET}' is not a target"
    )
  endif()

  set(_launch "")
  set(_after "")
  if(MPIEXEC_EXECUTABLE)
    set(_count_flag "${MPIEXEC_NUMPROC_FLAG}")
    if(NOT _count_flag)
      set(_count_flag -n)
    endif()
    set(_launch ${MPIEXEC_EXECUTABLE} ${_count_flag} 1 ${MPIEXEC_PREFLAGS})
    set(_after ${MPIEXEC_POSTFLAGS})
  endif()

  add_test(
    NAME ${ARG_NAME}
    COMMAND ${_launch} $<TARGET_FILE:${ARG_TARGET}> ${_after} ${ARG_ARGS}
    WORKING_DIRECTORY ${ARG_WORKING_DIRECTORY}
  )
  set_property(
    TEST ${ARG_NAME}
    APPEND
    PROPERTY
      ENVIRONMENT "OMPI_ALLOW_RUN_AS_ROOT=1" "OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1"
  )
endfunction()
