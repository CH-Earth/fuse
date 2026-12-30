# Build CVODES and the independent IDA test from the pinned sources.
if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/external/sundials/CMakeLists.txt")
  message(FATAL_ERROR
    "FUSE_SUNDIALS=ON requires the SUNDIALS submodule. Run "
    "git submodule update --init -- external/sundials")
endif()
enable_language(C)

function(fuse_add_sundials)
  set(BUILD_STATIC_LIBS ON)
  set(BUILD_SHARED_LIBS OFF)
  set(BUILD_FORTRAN_MODULE_INTERFACE ON)
  set(BUILD_IDA ON)
  set(BUILD_CVODES ON)
  foreach(component ARKODE CVODE IDAS KINSOL)
    set(BUILD_${component} OFF)
  endforeach()
  set(EXAMPLES_ENABLE_C OFF)
  set(EXAMPLES_ENABLE_CXX OFF)
  set(EXAMPLES_ENABLE_F2003 OFF CACHE BOOL "Build SUNDIALS Fortran examples" FORCE)
  set(EXAMPLES_INSTALL OFF)
  set(SUNDIALS_PRECISION DOUBLE)
  set(SUNDIALS_INDEX_SIZE 64)
  # Suppress deprecated API warnings in SUNDIALS-generated C wrappers.
  if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
    string(APPEND CMAKE_C_FLAGS " -Wno-deprecated-declarations")
  endif()

  add_subdirectory(external/sundials EXCLUDE_FROM_ALL)
  foreach(lib fcvodes_mod cvodes fida_mod ida)
    if(NOT TARGET sundials_${lib}_static)
      message(FATAL_ERROR
        "Missing SUNDIALS target sundials_${lib}_static. Update external/sundials "
        "to the pinned revision and configure in a fresh build directory.")
    endif()
  endforeach()
endfunction()
fuse_add_sundials()
