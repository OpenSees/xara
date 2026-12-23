#===----------------------------------------------------------------------===//
#
#                                   xara
#                              https://xara.so
#
#===----------------------------------------------------------------------===//
#
# Copyright (c) 2026, OpenSees/Xara Developers
# All rights reserved.  No warranty, explicit or implicit, is provided.
#
# This source code is licensed under the BSD 2-Clause License.
# See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
#
#===----------------------------------------------------------------------===//

# _PARALLEL_PROCESSING: OpenSeesSP
# _PARALLEL_INTERPRETERS: OpenSeesMP

if (NOT MPI_FOUND)
  return()
endif()

add_subdirectory(balancer)

target_link_libraries(OPS_Parallel 
  PUBLIC 
  # OPS_Partition 
  OPS_Matrix
  MPI::MPI_CXX
)

# return()


target_include_directories(OPS_Parallel PRIVATE 
  ${OPS_Includes}
)

