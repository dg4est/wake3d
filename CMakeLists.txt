cmake_minimum_required(VERSION 3.20)
project(WAKE3D VERSION 2.0.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(WAKE3D_SANITIZE "Build with AddressSanitizer + LeakSanitizer + UBSan" OFF)
option(WAKE3D_WARNINGS_AS_ERRORS "Treat compiler warnings as errors" OFF)
option(WAKE3D_BUILD_TESTS "Build unit tests" ON)
option(WAKE3D_INSITU "Build the in-situ visualization library libwake3d_insitu.so (needs Ascent:
  -DCMAKE_PREFIX_PATH=<ascent install>)" OFF)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_INSTALL_RPATH "${CMAKE_INSTALL_PREFIX}/lib")
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH ON)

find_package(MPI REQUIRED COMPONENTS CXX)
if(WAKE3D_INSITU)
  # Ascent's CMake package needs MPI for C too
  enable_language(C)
  find_package(MPI REQUIRED COMPONENTS C CXX)
  find_package(Ascent REQUIRED)
  message(STATUS "In-situ visualization: Ascent ${ASCENT_VERSION} (${Ascent_DIR})")
endif()

# Common compile options for every wake3d target.
add_library(wake3d_options INTERFACE)
target_compile_options(wake3d_options INTERFACE -Wall -Wextra -Wshadow -Wconversion
                                                -Wno-sign-conversion -Wnon-virtual-dtor)
if(WAKE3D_WARNINGS_AS_ERRORS)
  target_compile_options(wake3d_options INTERFACE -Werror)
endif()
if(WAKE3D_SANITIZE)
  target_compile_options(wake3d_options INTERFACE -fsanitize=address,undefined
                                                  -fno-omit-frame-pointer -g)
  target_link_options(wake3d_options INTERFACE -fsanitize=address,undefined)
endif()

add_subdirectory(insitu)
add_subdirectory(src)

if(WAKE3D_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
