#==============================================================================
# 
#        OpenSees -- Open System For Earthquake Engineering Simulation
#                Pacific Earthquake Engineering Research Center
#
#==============================================================================

#
# Sequential
#
if (Xara_MumpsSV_Sequential)

  add_library(OPS_Mumps_Sequential OBJECT
    MumpsSOEBase.cpp
    MumpsSOE.cpp
    MumpsSolver.cpp
    MumpsSequentialSOE02.cpp
    MumpsSequentialSolver02.cpp
    MumpsSequentialSOE03.cpp
    MumpsSequentialSolver03.cpp
  )

  target_include_directories(OPS_Mumps_Sequential
    PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}
  )

  target_link_libraries(OPS_Mumps_Sequential
    PRIVATE
      OPS_SysOfEqn
      OPS_Actor
      OPS_Logging
    PUBLIC
      MUMPS::Sequential
  )

  target_sources(XaraCmds_AnalysisRT PRIVATE
    series/dispatch.cpp
  )

  target_compile_definitions(XaraCmds_AnalysisRT PRIVATE
    XARA_USE_MUMPS
  )

  target_link_libraries(XaraCmds_AnalysisRT PRIVATE
    OPS_Mumps_Sequential
  )

endif()

#
# Parallel
#
if (TARGET MUMPS::Parallel)

  add_library(OPS_Mumps_Parallel OBJECT EXCLUDE_FROM_ALL
    MumpsSOEBase.cpp
    MumpsParallelSOE.cpp
    MumpsParallelSolver.cpp
  )

  target_include_directories(OPS_Mumps_Parallel
    PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}
  )

  target_link_libraries(OPS_Mumps_Parallel
    PRIVATE
      OPS_SysOfEqn
      OPS_Actor
      OPS_Logging
    PUBLIC
      MUMPS::Parallel
      MPI::MPI_CXX
  )

  target_sources(XaraCmds_AnalysisMP PRIVATE
    series/dispatch.cpp
  )

  target_compile_definitions(XaraCmds_AnalysisMP PRIVATE
    XARA_USE_MUMPS
    XARA_USE_PARALLEL_MUMPS
  )

  target_link_libraries(XaraCmds_AnalysisMP PRIVATE
    OPS_Mumps_Parallel
  )

endif()
