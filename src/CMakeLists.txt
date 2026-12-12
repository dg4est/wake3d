add_library(wake SHARED
  wake3d/log.cpp
  wake3d/mpi.cpp
  wake3d/input_file.cpp
  wake3d/config.cpp
  wake3d/shared_library.cpp
  wake3d/mesh.cpp
  wake3d/solver_plugin.cpp
  wake3d/tioga_plugin.cpp
  wake3d/sparse_exchange.cpp
  wake3d/p4est_search.cpp
  wake3d/turbulence.cpp
  wake3d/overset.cpp
  wake3d/igbp.cpp
  wake3d/surface_regrid.cpp
  wake3d/insitu_plugin.cpp
  wake3d/driver.cpp
)
target_include_directories(wake PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
  $<INSTALL_INTERFACE:include>)
target_link_libraries(wake PUBLIC MPI::MPI_CXX ${CMAKE_DL_LIBS} wake3d_insitu_api PRIVATE wake3d_options)

add_executable(wake3d.mpi main.cpp)
target_link_libraries(wake3d.mpi PRIVATE wake wake3d_options)

install(TARGETS wake3d.mpi wake
  RUNTIME DESTINATION bin
  LIBRARY DESTINATION lib
  ARCHIVE DESTINATION lib)
install(DIRECTORY wake3d DESTINATION include FILES_MATCHING PATTERN "*.hpp")
