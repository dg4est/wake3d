add_executable(wake3d_unit_tests unit_tests.cpp)
target_link_libraries(wake3d_unit_tests PRIVATE wake wake3d_options)
add_test(NAME unit COMMAND wake3d_unit_tests)

# MPI tests of the sparse exchanges (needs an MPI launcher on the node)
add_executable(wake3d_mpi_tests mpi_tests.cpp)
target_link_libraries(wake3d_mpi_tests PRIVATE wake wake3d_options)
add_test(NAME mpi4 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 $<TARGET_FILE:wake3d_mpi_tests>)

add_executable(wake3d_insitu_tests insitu_tests.cpp)
target_link_libraries(wake3d_insitu_tests PRIVATE wake3d_insitu_settings wake3d_options)
target_compile_definitions(wake3d_insitu_tests PRIVATE WAKE3D_EXAMPLE_INSITU="${PROJECT_SOURCE_DIR}/example/input.insitu")
add_test(NAME insitu_settings COMMAND wake3d_insitu_tests)

if(WAKE3D_INSITU)
  add_executable(wake3d_insitu_lib_tests insitu_lib_tests.cpp)
  target_link_libraries(wake3d_insitu_lib_tests PRIVATE wake3d_insitu wake3d_insitu_api ascent::ascent_mpi
                        MPI::MPI_CXX wake3d_options)
  add_test(NAME insitu_lib COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
           $<TARGET_FILE:wake3d_insitu_lib_tests> ${CMAKE_CURRENT_BINARY_DIR}/insitu_lib_test)
endif()
