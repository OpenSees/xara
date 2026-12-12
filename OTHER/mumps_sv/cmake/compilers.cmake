# Match the Fortran symbol convention used by the MUMPS C interface.
add_compile_definitions($<$<COMPILE_LANGUAGE:C>:Add_>)

add_compile_options(
  $<$<COMPILE_LANG_AND_ID:C,AppleClang,Clang,GNU>:-fno-strict-aliasing>
  $<$<COMPILE_LANG_AND_ID:Fortran,GNU>:-fno-strict-aliasing>
  "$<$<AND:$<COMPILE_LANG_AND_ID:Fortran,GNU>,$<VERSION_GREATER_EQUAL:${CMAKE_Fortran_COMPILER_VERSION},10>>:-fallow-argument-mismatch;-fallow-invalid-boz>"
  "$<$<COMPILE_LANG_AND_ID:Fortran,IntelLLVM>:$<IF:$<BOOL:${WIN32}>,/heap-arrays;/fpscomp:logicals,-fpscomp;logicals>>"
)
