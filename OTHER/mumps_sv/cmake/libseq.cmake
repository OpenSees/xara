add_library(Mumps_mpiseq STATIC
  mumps/libseq/elapse.c
  mumps/libseq/mpic.c
  mumps/libseq/mpi.f
)
target_include_directories(Mumps_mpiseq PUBLIC mumps/libseq)
