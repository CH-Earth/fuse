cmake_minimum_required(VERSION 3.20)
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_BINARY_DIR OR
   CMAKE_BINARY_DIR STREQUAL "${CMAKE_SOURCE_DIR}/build")
  message(FATAL_ERROR "Keep the source tree and build/Makefile intact. Use -B out/release")
endif()
project(FUSE LANGUAGES Fortran)
include(GNUInstallDirs)
include(CTest)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "FUSE build type" FORCE)
endif()
option(FUSE_MPI "Build the experimental MPI driver" OFF)

if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/external/toml-f/CMakeLists.txt" OR
   NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/external/mizuRoute/route/build/src/base_route.f90")
  message(FATAL_ERROR "Run git submodule update --init before configuring")
endif()

# Scope the dependency's options locally. Make builds toml-f with its O2 default.
function(add_tomlf)
  set(BUILD_TESTING OFF)
  set(BUILD_SHARED_LIBS OFF)
  set(CMAKE_POLICY_DEFAULT_CMP0077 NEW)
  add_subdirectory(external/toml-f EXCLUDE_FROM_ALL)
  if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(toml-f-lib PRIVATE "$<$<CONFIG:Release>:-O2;-g>")
  endif()
endfunction()
add_tomlf()

find_package(PkgConfig QUIET)
if(PkgConfig_FOUND)
  pkg_check_modules(NCF QUIET netcdf-fortran)
  pkg_check_modules(NCC QUIET netcdf)
endif()
find_path(NETCDF_FORTRAN_INCLUDE_DIR netcdf.mod
  HINTS ${NCF_INCLUDEDIR} ${NCF_INCLUDE_DIRS} REQUIRED)
find_library(NETCDF_FORTRAN_LIBRARY netcdff
  HINTS ${NCF_LIBRARY_DIRS} REQUIRED)
find_library(NETCDF_C_LIBRARY netcdf
  HINTS ${NCC_LIBRARY_DIRS} REQUIRED)

include(cmake/Sources.cmake)
set(sce src/sce/sce_16plus.f)
add_executable(fuse ${fuse_sources} ${sce})
set_target_properties(fuse PROPERTIES SUFFIX ".exe"
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/modules")
set_source_files_properties(${fuse_sources} PROPERTIES Fortran_PREPROCESS ON)
set_source_files_properties(${sce} PROPERTIES Fortran_FORMAT FIXED)
target_include_directories(fuse PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/generated"
  "${NETCDF_FORTRAN_INCLUDE_DIR}")
target_link_libraries(fuse PRIVATE toml-f::toml-f "${NETCDF_FORTRAN_LIBRARY}" "${NETCDF_C_LIBRARY}")
if(FUSE_MPI)
  find_package(MPI REQUIRED COMPONENTS Fortran)
  target_link_libraries(fuse PRIVATE MPI::MPI_Fortran)
  target_compile_definitions(fuse PRIVATE __MPI__)
  set_target_properties(fuse PROPERTIES OUTPUT_NAME fuse_mpi)
endif()
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  set(free_flags -ffree-line-length-none -fmax-errors=0)
  if(CMAKE_Fortran_COMPILER_VERSION VERSION_GREATER_EQUAL 13)
    list(APPEND free_flags -fallow-argument-mismatch)
  endif()
  set(debug_flags -O0 -g -fno-omit-frame-pointer -Wall -Wextra -Wimplicit-interface
    -Wsurprising -Wconversion-extra -fbacktrace -fcheck=all
    -ffpe-trap=invalid,zero,overflow -finit-real=snan -finit-integer=-999999 -finit-logical=false)
  set_property(SOURCE ${fuse_sources} PROPERTY COMPILE_OPTIONS
    "${free_flags}" "$<$<CONFIG:Debug>:${debug_flags}>")
  set_property(SOURCE ${sce} PROPERTY COMPILE_OPTIONS -O2)
endif()

add_custom_target(fuse_version
  COMMAND "${CMAKE_COMMAND}" "-DROOT=${CMAKE_CURRENT_SOURCE_DIR}" -P
          "${CMAKE_CURRENT_SOURCE_DIR}/cmake/Version.cmake"
  BYPRODUCTS "${CMAKE_CURRENT_BINARY_DIR}/generated/fuseversion.inc" VERBATIM)
add_dependencies(fuse fuse_version)
install(TARGETS fuse RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")

if(BUILD_TESTING AND NOT FUSE_MPI)
  add_test(NAME version COMMAND fuse --version)
  set_tests_properties(version PROPERTIES LABELS smoke PASS_REGULAR_EXPRESSION "Git hash")
  find_program(RSCRIPT Rscript)
  if(RSCRIPT)
    function(fuse_test name script label)
      add_test(NAME ${name} COMMAND "${CMAKE_COMMAND}"
        "-DRSCRIPT=${RSCRIPT}" "-DEXE=$<TARGET_FILE:fuse>" "-DNAME=${name}"
        "-DSCRIPT=${CMAKE_CURRENT_SOURCE_DIR}/test/regression/${script}.R"
        "-DARG=${ARGN}" -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/Test.cmake")
      set_tests_properties(${name} PROPERTIES LABELS "${label}")
    endfunction()
    fuse_test(fast run fast)
    fuse_test(full run full --full)
    foreach(script physics_mode precipitation_phase precipitation_transfer)
      if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/test/regression/${script}.R")
        fuse_test(${script} ${script} process)
      endif()
    endforeach()
  else()
    message(WARNING "Rscript missing. Only the version smoke test is available.")
  endif()
endif()
