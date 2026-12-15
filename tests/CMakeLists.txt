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

# Sliding interfaces through the driver: a fake solver library (a split sphere:
# background, blade half, hub half) against a TIOGA with sliding interfaces.
add_library(wake3d_fake_solver MODULE fake_solver.cpp)
target_link_libraries(wake3d_fake_solver PRIVATE MPI::MPI_CXX)
set(WAKE3D_TEST_TIOGA_LIB "" CACHE FILEPATH "libtioga.so with sliding interfaces, for the driver sliding tests")
if(WAKE3D_TEST_TIOGA_LIB)
  set(run_case ${CMAKE_CURRENT_SOURCE_DIR}/sliding/run_case.sh $<TARGET_FILE:wake3d.mpi>
      $<TARGET_FILE:wake3d_fake_solver> ${WAKE3D_TEST_TIOGA_LIB} ${MPIEXEC_EXECUTABLE})
  add_test(NAME sliding_overlap COMMAND ${run_case} ${CMAKE_CURRENT_BINARY_DIR}/sliding_overlap overlap 1)
  add_test(NAME sliding_abutting COMMAND ${run_case} ${CMAKE_CURRENT_BINARY_DIR}/sliding_abutting abutting 0)
  # an interface naming a boundary the solver does not have stops the run
  add_test(NAME sliding_missing_boundary
           COMMAND ${run_case} ${CMAKE_CURRENT_BINARY_DIR}/sliding_missing overlap 1 2)
  # the turbulence variables of two halves, in a background without any
  add_test(NAME turbulence_exchange COMMAND ${run_case} ${CMAKE_CURRENT_BINARY_DIR}/turbulence_exchange overlap 1 1 both)
  add_test(NAME turbulence_models COMMAND ${run_case} ${CMAKE_CURRENT_BINARY_DIR}/turbulence_models overlap 1 1 models)
  add_test(NAME turbulence_missing COMMAND ${run_case} ${CMAKE_CURRENT_BINARY_DIR}/turbulence_missing overlap 1 1 missing)
  # samples in time, with moving meshes, and repeated steps
  add_test(NAME coupling_extrapolate COMMAND ${run_case} ${CMAKE_CURRENT_BINARY_DIR}/coupling_extrapolate overlap 1 1 both extrapolate)
  add_test(NAME coupling_iterate COMMAND ${run_case} ${CMAKE_CURRENT_BINARY_DIR}/coupling_iterate overlap 1 1 both iterate)
  # a restart: the solvers have earlier solutions from their files
  add_test(NAME coupling_restart COMMAND ${run_case} ${CMAKE_CURRENT_BINARY_DIR}/coupling_restart overlap 1 1 both extrapolate restart)
  set_tests_properties(turbulence_missing PROPERTIES PASS_REGULAR_EXPRESSION
                       "the solver of group 0 has no turbulence variables")
  set_tests_properties(sliding_overlap sliding_abutting turbulence_exchange turbulence_models coupling_extrapolate coupling_iterate coupling_restart PROPERTIES PASS_REGULAR_EXPRESSION
                       "fake solver 2: [0-9]+ steps checked.*OK" FAIL_REGULAR_EXPRESSION "FAILED|[Ee]rror:|ERROR|Abort")
  set_tests_properties(sliding_missing_boundary PROPERTIES PASS_REGULAR_EXPRESSION
                       "no solver reports nodes for boundary 2 of body 1 in group 2")
endif()
