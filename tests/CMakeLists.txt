add_executable(wake3d_unit_tests unit_tests.cpp)
target_link_libraries(wake3d_unit_tests PRIVATE wake wake3d_options)
add_test(NAME unit COMMAND wake3d_unit_tests)

# MPI tests of the sparse exchanges (needs an MPI launcher on the node)
add_executable(wake3d_mpi_tests mpi_tests.cpp)
target_link_libraries(wake3d_mpi_tests PRIVATE wake wake3d_options)
add_test(NAME mpi4 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 $<TARGET_FILE:wake3d_mpi_tests>)
