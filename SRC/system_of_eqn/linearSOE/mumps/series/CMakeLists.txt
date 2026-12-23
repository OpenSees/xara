#==============================================================================
# 
#        OpenSees -- Open System For Earthquake Engineering Simulation
#                Pacific Earthquake Engineering Research Center
#
#==============================================================================

find_package(MPI)
#find_package(Mumps)
target_sources(XaraCmds_AnalysisRT PRIVATE dispatch.cpp)
target_compile_definitions(XaraCmds_AnalysisRT PRIVATE XARA_USE_MUMPS)

target_sources(OPS_SysOfEqn
  PRIVATE
    MumpsSOE.cpp
    MumpsSolver.cpp
  PUBLIC
    MumpsSOE.h
    MumpsSolver.h
)

target_link_libraries(OPS_SysOfEqn PUBLIC MPI::MPI_C MUMPS)
target_include_directories(OPS_SysOfEqn PUBLIC 
  ${CMAKE_CURRENT_LIST_DIR}
  ${CMAKE_CURRENT_LIST_DIR}/include
)

