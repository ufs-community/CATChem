# Kokkos targets as CATChem finds them.

# Work around a packaging bug in some Kokkos installs where the exported
# Kokkos targets advertise a non-existent "/include" path in
# INTERFACE_INCLUDE_DIRECTORIES (its _IMPORT_PREFIX resolves to "/"). CMake
# treats this as a hard error at generate time, so strip any include
# directories that do not actually exist on disk. This must be applied to
# every imported Kokkos target because Kokkos::kokkos inherits include
# directories transitively from its component targets.
function(catchem_drop_missing_kokkos_include_dirs)
  foreach(
    _kokkos_target
    Kokkos::kokkos
    Kokkos::kokkoscore
    Kokkos::kokkoscontainers
    Kokkos::kokkosalgorithms
    Kokkos::kokkossimd
  )
    # An ALIAS is Kokkos built from source in this tree (by CATChem's host
    # model or by a component added before CATChem): it takes no properties,
    # and its include directories are those of a source tree, which exist.
    set(_kokkos_aliased "")
    if(TARGET ${_kokkos_target})
      get_target_property(_kokkos_aliased ${_kokkos_target} ALIASED_TARGET)
    endif()
    if(TARGET ${_kokkos_target} AND NOT _kokkos_aliased)
      get_target_property(
        _kokkos_include_dirs
        ${_kokkos_target}
        INTERFACE_INCLUDE_DIRECTORIES
      )
      if(_kokkos_include_dirs)
        set(_kokkos_include_dirs_clean "")
        foreach(_kokkos_inc IN LISTS _kokkos_include_dirs)
          if(_kokkos_inc MATCHES "\\$<" OR EXISTS "${_kokkos_inc}")
            list(APPEND _kokkos_include_dirs_clean "${_kokkos_inc}")
          else()
            message(
              STATUS
              "Dropping non-existent include directory '${_kokkos_inc}' from ${_kokkos_target}"
            )
          endif()
        endforeach()
        set_target_properties(
          ${_kokkos_target}
          PROPERTIES
            INTERFACE_INCLUDE_DIRECTORIES "${_kokkos_include_dirs_clean}"
        )
      endif()
    endif()
  endforeach()
endfunction()
