add_library(Mumps_pord STATIC
  mumps/PORD/lib/bucket.c
  mumps/PORD/lib/ddbisect.c
  mumps/PORD/lib/ddcreate.c
  mumps/PORD/lib/gbipart.c
  mumps/PORD/lib/gbisect.c
  mumps/PORD/lib/gelim.c
  mumps/PORD/lib/graph.c
  mumps/PORD/lib/interface.c
  mumps/PORD/lib/minpriority.c
  mumps/PORD/lib/multisector.c
  mumps/PORD/lib/nestdiss.c
  mumps/PORD/lib/sort.c
  mumps/PORD/lib/symbfac.c
  mumps/PORD/lib/tree.c
)
target_include_directories(Mumps_pord PUBLIC mumps/PORD/include)
