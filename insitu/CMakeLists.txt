# The in-situ input parser has no dependencies: always built (unit tests).
add_library(wake3d_insitu_settings STATIC src/settings.cpp)
set_target_properties(wake3d_insitu_settings PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_include_directories(wake3d_insitu_settings PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>)
target_link_libraries(wake3d_insitu_settings PRIVATE wake3d_options)

# The driver only needs the C interface header.
add_library(wake3d_insitu_api INTERFACE)
target_include_directories(wake3d_insitu_api INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include>)
install(FILES include/wake3d_insitu.h DESTINATION include)

if(WAKE3D_INSITU)
  add_library(wake3d_insitu SHARED
    src/insitu.cpp
    src/blueprint_mesh.cpp
    src/actions.cpp
    src/file_watch.cpp)
  target_link_libraries(wake3d_insitu PRIVATE wake3d_insitu_settings wake3d_insitu_api
                        ascent::ascent_mpi MPI::MPI_CXX wake3d_options)
  install(TARGETS wake3d_insitu LIBRARY DESTINATION lib)
endif()
