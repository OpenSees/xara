# MUMPS 5.8.0 for Xara. Both variants use the project's LP64 BLAS/LAPACK.
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

find_package(Threads REQUIRED)

include(cmake/compilers.cmake)
include(cmake/pord.cmake)
include(cmake/mumps.cmake)

# Keep generated headers out of the vendored sources.
set(mumps_include "${CMAKE_CURRENT_BINARY_DIR}/include")
foreach(header dmumps_c.h dmumps_struc.h mumps_c_types.h mumps_compat.h)
  configure_file(mumps/include/${header} "${mumps_include}/${header}" COPYONLY)
endforeach()
configure_file(mumps/src/mumps_int_def32_h.in "${mumps_include}/mumps_int_def.h" COPYONLY)

function(add_mumps_variant variant)
  set(target Mumps_${variant})
  add_library(${target} STATIC ${mumps_sources})
  add_library(MUMPS::${variant} ALIAS ${target})

  # Both variants produce modules with the same names.
  set(modules "${CMAKE_CURRENT_BINARY_DIR}/${variant}/modules")
  set_target_properties(${target} PROPERTIES Fortran_MODULE_DIRECTORY "${modules}")
  target_include_directories(${target}
    PUBLIC "${mumps_include}"
    PRIVATE mumps/src "${modules}"
  )
  target_compile_definitions(${target} PRIVATE
    pord
    $<$<COMPILE_LANGUAGE:C>:MUMPS_ARITH=MUMPS_ARITH_d>
    $<$<COMPILE_LANGUAGE:Fortran>:NOSCALAPACK>
  )
  target_link_libraries(${target} PRIVATE
    Mumps_pord
    Xara::LAPACK
    Threads::Threads
    ${ARGN}
  )
endfunction()

if (Xara_MumpsSV_Sequential)
  include(cmake/libseq.cmake)
  add_mumps_variant(Sequential Mumps_mpiseq)
endif()

if (Xara_MumpsSV_Parallel AND MPI_FOUND)
  add_mumps_variant(Parallel MPI::MPI_C MPI::MPI_Fortran)
endif()
