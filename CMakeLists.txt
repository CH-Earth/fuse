# =============================================================================
# 1. Project configuration and build options
# =============================================================================

cmake_minimum_required(VERSION 3.20)
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_BINARY_DIR OR
   CMAKE_BINARY_DIR STREQUAL "${CMAKE_SOURCE_DIR}/build")
  message(FATAL_ERROR "Keep the source tree and build/Makefile intact. Use -B cmake-build")
endif()
project(FUSE LANGUAGES Fortran)
include(GNUInstallDirs)
include(CTest)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "FUSE build type" FORCE)
endif()
option(FUSE_MPI "Build the experimental MPI driver" OFF)

# =============================================================================
# 2. External dependencies
# =============================================================================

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
  pkg_check_modules(NETCDF_FORTRAN_PKG QUIET netcdf-fortran)
  pkg_check_modules(NETCDF_C_PKG QUIET netcdf)
endif()
find_path(NETCDF_FORTRAN_INCLUDE_DIR netcdf.mod
  HINTS ${NETCDF_FORTRAN_PKG_INCLUDEDIR} ${NETCDF_FORTRAN_PKG_INCLUDE_DIRS} REQUIRED)
find_library(NETCDF_FORTRAN_LIBRARY netcdff
  HINTS ${NETCDF_FORTRAN_PKG_LIBRARY_DIRS} REQUIRED)
find_library(NETCDF_C_LIBRARY netcdf
  HINTS ${NETCDF_C_PKG_LIBRARY_DIRS} REQUIRED)

# =============================================================================
# 3. Explicit source file list
# =============================================================================

set(FUSE_SOURCES

  # External mizuRoute routing library
  external/mizuRoute/route/build/src/accum_runoff.f90
  external/mizuRoute/route/build/src/advection_diffusion.f90
  external/mizuRoute/route/build/src/allocation.f90
  external/mizuRoute/route/build/src/ascii_utils.f90
  external/mizuRoute/route/build/src/base_route.f90
  external/mizuRoute/route/build/src/dataTypes.f90
  external/mizuRoute/route/build/src/data_assimilation.f90
  external/mizuRoute/route/build/src/datetime_data.f90
  external/mizuRoute/route/build/src/dfw_route.f90
  external/mizuRoute/route/build/src/gamma_func.f90
  external/mizuRoute/route/build/src/hydraulic.f90
  external/mizuRoute/route/build/src/irf_route.f90
  external/mizuRoute/route/build/src/kwe_route.f90
  external/mizuRoute/route/build/src/kwt_route.f90
  external/mizuRoute/route/build/src/mc_route.f90
  external/mizuRoute/route/build/src/ncio_utils.f90
  external/mizuRoute/route/build/src/network_topo.f90
  external/mizuRoute/route/build/src/nr_utils.f90
  external/mizuRoute/route/build/src/popMetadat.f90
  external/mizuRoute/route/build/src/process_ntopo.f90
  external/mizuRoute/route/build/src/process_param.f90
  external/mizuRoute/route/build/src/process_remap.f90
  external/mizuRoute/route/build/src/public_var.f90
  external/mizuRoute/route/build/src/read_param.f90
  external/mizuRoute/route/build/src/read_streamSeg.f90
  external/mizuRoute/route/build/src/standalone/read_remap.f90
  external/mizuRoute/route/build/src/var_lookup.f90
  external/mizuRoute/route/build/src/write_streamSeg.f90

  # Model drivers and calibration interface
  src/driver/functn.f90
  src/driver/fuse_driver.f90
  src/driver/fuse_evaluate.f90
  src/driver/sce_callback_context.f90
  src/driver/sce_driver.f90
  src/driver/setup_domain.f90
  src/driver/setup_model_definition.f90

  # FUSE coupling to mizuRoute
  src/mizuRoute/globalData_shim.f90
  src/mizuRoute/init_mizuRoute.f90
  src/mizuRoute/init_model_data_shim.f90
  src/mizuRoute/network_routing.f90
  src/mizuRoute/pio_utils_shim.f90
  src/mizuRoute/water_balance_shim.f90

  # NetCDF input and output
  src/netcdf/caldatss.f90
  src/netcdf/def_output.f90
  src/netcdf/def_params.f90
  src/netcdf/def_sstats.f90
  src/netcdf/domain_decomp.f90
  src/netcdf/extractor.f90
  src/netcdf/get_domain_dims.f90
  src/netcdf/get_fparam.f90
  src/netcdf/get_smodel.f90
  src/netcdf/handle_err.f90
  src/netcdf/juldayss.f90
  src/netcdf/put_output.f90
  src/netcdf/put_params.f90
  src/netcdf/put_sstats.f90
  src/netcdf/read_elevbands.f90
  src/netcdf/read_hydromet.f90
  src/netcdf/read_spatial_attrs.f90

  # Numerical Recipes utilities
  src/numrec/gammln.f90
  src/numrec/gammp.f90
  src/numrec/gcf.f90
  src/numrec/gser.f90
  src/numrec/lubksb.f90
  src/numrec/ludcmp.f90
  src/numrec/nr.f90
  src/numrec/nrtype.f90
  src/numrec/nrutil.f90
  src/numrec/pythag.f90
  src/numrec/svbksb.f90
  src/numrec/svdcmp.f90

  # Differentiable physics and implicit solver
  src/physics/conserve_clamp.f90
  src/physics/evap_lower_diff.f90
  src/physics/evap_upper_diff.f90
  src/physics/fix_ovshoot.f90
  src/physics/implicit_solve.f90
  src/physics/mod_derivs_diff.f90
  src/physics/mstate_rhs_diff.f90
  src/physics/physics_diff.f90
  src/physics/q_baseflow_diff.f90
  src/physics/q_misscell_diff.f90
  src/physics/qinterflow_diff.f90
  src/physics/qpercolate_diff.f90
  src/physics/qsatexcess_diff.f90
  src/physics/smoothers.f90
  src/physics/update_swe_diff.f90

  # Original physics
  src/physics_orig/evap_lower.f90
  src/physics_orig/evap_upper.f90
  src/physics_orig/fix_states.f90
  src/physics_orig/meanfluxes.f90
  src/physics_orig/mod_derivs.f90
  src/physics_orig/mstate_eqn.f90
  src/physics_orig/q_baseflow.f90
  src/physics_orig/q_misscell.f90
  src/physics_orig/q_overland.f90
  src/physics_orig/qinterflow.f90
  src/physics_orig/qpercolate.f90
  src/physics_orig/qrainerror.f90
  src/physics_orig/qsatexcess.f90
  src/physics_orig/update_interception.f90
  src/physics_orig/update_swe.f90
  src/physics_orig/updatstate.f90
  src/physics_orig/wgt_fluxes.f90

  # Model initialization and parameter preparation
  src/prelim/adjust_stt.f90
  src/prelim/ascii_util.f90
  src/prelim/assign_flx.f90
  src/prelim/assign_par.f90
  src/prelim/assign_stt.f90
  src/prelim/bucketsize.f90
  src/prelim/getnumerix.f90
  src/prelim/getparmeta.f90
  src/prelim/init_state.f90
  src/prelim/init_stats.f90
  src/prelim/mean_tipow.f90
  src/prelim/par_derive.f90
  src/prelim/parse_command_args.f90
  src/prelim/qbsaturatn.f90
  src/prelim/qtimedelay.f90
  src/prelim/uniquemodl.f90

  # Model execution and diagnostics
  src/runtime/fuse_solve.f90
  src/runtime/get_time_windows.f90
  src/runtime/initfluxes.f90
  src/runtime/metrics.f90
  src/runtime/ode_int.f90
  src/runtime/run_statistics.f90
  src/runtime/set_all.f90

  # Shared model data and definitions
  src/share/fuse_globaldata.f90
  src/share/model_defn_data.f90
  src/share/model_defnames.f90
  src/share/model_numerix.f90
  src/share/multi_flux_data.f90
  src/share/multibands_data.f90
  src/share/multiconst.f90
  src/share/multiforce_data.f90
  src/share/multiparam_data.f90
  src/share/multiroute_data.f90
  src/share/multistate_data.f90

  # Original numerical solver
  src/solver_orig/disaggflux.f90
  src/solver_orig/fdjac_ode.f90
  src/solver_orig/flux_deriv.f90
  src/solver_orig/fmin.f90
  src/solver_orig/fuse_deriv.f90
  src/solver_orig/fuse_sieul.f90
  src/solver_orig/interfaceb.f90
  src/solver_orig/limit_xtry.f90
  src/solver_orig/lnsrch.f90
  src/solver_orig/logismooth.f90
  src/solver_orig/newtoniter.f90
  src/solver_orig/physics_orig.f90
  src/solver_orig/viol_state.f90

  # Derived data types
  src/types/domain_types.f90
  src/types/info_types.f90
  src/types/mizuRoute_types.f90
  src/types/model_defn_types.f90
  src/types/multi_flux_types.f90
  src/types/multibands_types.f90
  src/types/multiforce_types.f90
  src/types/multiparam_types.f90
  src/types/multiroute_types.f90
  src/types/multistate_types.f90
  src/types/multistats_types.f90
  src/types/work_types.f90

  # General utilities
  src/util/alloc_domain.f90
  src/util/alloc_scratch.f90
  src/util/fuse_fileManager.f90
  src/util/getpar_str.f90
  src/util/meta_stats.f90
  src/util/metaoutput.f90
  src/util/metaparams.f90
  src/util/par_insert.f90
  src/util/parameter_transform.f90
  src/util/parextract.f90
  src/util/putpar_str.f90
  src/util/selectmodl.f90
  src/util/str_2_xtry.f90
  src/util/sumextract.f90
  src/util/time_utils.f90
  src/util/varextract.f90
  src/util/xtry_2_str.f90
)
# SCE optimizer (legacy fixed-format Fortran)
set(SCE_SOURCE src/sce/sce_16plus.f)
# =============================================================================
# 4. Build the FUSE executable
# =============================================================================

# Location of compiled executables
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_SOURCE_DIR}/bin")

# Create the executable
add_executable(fuse ${FUSE_SOURCES} ${SCE_SOURCE})

# Executable suffix and location of compiled Fortran modules
set_target_properties(fuse PROPERTIES
  SUFFIX ".exe"
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/modules"
)

# Fortran preprocessing and source format
set_source_files_properties(${FUSE_SOURCES} PROPERTIES Fortran_PREPROCESS ON)
set_source_files_properties(${SCE_SOURCE} PROPERTIES Fortran_FORMAT FIXED)

# Include directories
target_include_directories(fuse PRIVATE
  "${CMAKE_CURRENT_BINARY_DIR}/generated"
  "${NETCDF_FORTRAN_INCLUDE_DIR}"
)

# External libraries
target_link_libraries(fuse PRIVATE
  toml-f::toml-f
  "${NETCDF_FORTRAN_LIBRARY}"
  "${NETCDF_C_LIBRARY}"
)

# =============================================================================
# 5. Optional MPI support
# =============================================================================

if(FUSE_MPI)
  find_package(MPI REQUIRED COMPONENTS Fortran)
  target_link_libraries(fuse PRIVATE MPI::MPI_Fortran)
  target_compile_definitions(fuse PRIVATE __MPI__)
  set_target_properties(fuse PROPERTIES OUTPUT_NAME fuse_mpi)
endif()
# =============================================================================
# 6. GNU Fortran compiler options
# =============================================================================

if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  set(FORTRAN_FREE_FORMAT_FLAGS -ffree-line-length-none -fmax-errors=0)
  if(CMAKE_Fortran_COMPILER_VERSION VERSION_GREATER_EQUAL 13)
    list(APPEND FORTRAN_FREE_FORMAT_FLAGS -fallow-argument-mismatch)
  endif()
  set(FORTRAN_DEBUG_FLAGS
    -O0 -g -fno-omit-frame-pointer
    -Wall -Wextra -Wimplicit-interface -Wsurprising -Wconversion-extra
    -fbacktrace -fcheck=all -ffpe-trap=invalid,zero,overflow
    -finit-real=snan -finit-integer=-999999 -finit-logical=false
  )
  # Apply debug flags only to Debug builds, including multi-config generators.
  set_property(SOURCE ${FUSE_SOURCES} PROPERTY COMPILE_OPTIONS
    "${FORTRAN_FREE_FORMAT_FLAGS}" "$<$<CONFIG:Debug>:${FORTRAN_DEBUG_FLAGS}>")
  # Keep the legacy optimizer at O2 in every build configuration.
  set_property(SOURCE ${SCE_SOURCE} PROPERTY COMPILE_OPTIONS -O2)
endif()

# =============================================================================
# 7. Generate version information
# =============================================================================

add_custom_target(fuse_version
  COMMAND "${CMAKE_COMMAND}" "-DROOT=${CMAKE_CURRENT_SOURCE_DIR}" -P
          "${CMAKE_CURRENT_SOURCE_DIR}/cmake/Version.cmake"
  BYPRODUCTS "${CMAKE_CURRENT_BINARY_DIR}/generated/fuseversion.inc" VERBATIM)
add_dependencies(fuse fuse_version)
# =============================================================================
# 8. Installation
# =============================================================================

install(TARGETS fuse RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")

# =============================================================================
# 9. Regression tests
# =============================================================================

if(BUILD_TESTING AND NOT FUSE_MPI)
  add_test(NAME version COMMAND fuse --version)
  set_tests_properties(version PROPERTIES LABELS smoke PASS_REGULAR_EXPRESSION "Git hash")
  # Standalone metric arithmetic test; no NetCDF or solver dependencies.
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/metric-test-modules")
  add_executable(metrics_unit src/numrec/nrtype.f90 src/runtime/metrics.f90 test/regression/metrics_unit.f90)
  set_target_properties(metrics_unit PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/metric-test-modules")
  add_test(NAME metrics_unit COMMAND metrics_unit)
  set_tests_properties(metrics_unit PROPERTIES LABELS process)
  # Test the production routing kernel and queue lifecycle without the driver.
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/routing-test-modules")
  add_executable(routing_reset_unit
    src/numrec/nrtype.f90 src/share/multiconst.f90
    src/numrec/nr.f90 src/numrec/nrutil.f90
    src/numrec/gammp.f90 src/numrec/gammln.f90 src/numrec/gcf.f90 src/numrec/gser.f90
    src/types/multiparam_types.f90 src/types/info_types.f90
    src/types/model_defn_types.f90 src/share/fuse_globaldata.f90
    src/share/model_defn_data.f90 src/share/model_defnames.f90
    src/types/multi_flux_types.f90 src/types/multiroute_types.f90
    src/prelim/qtimedelay.f90 src/physics_orig/q_overland.f90
    test/regression/routing_reset_unit.f90)
  set_target_properties(routing_reset_unit PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/routing-test-modules")
  target_include_directories(routing_reset_unit PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/generated")
  add_dependencies(routing_reset_unit fuse_version)
  add_test(NAME routing_reset_unit COMMAND routing_reset_unit)
  set_tests_properties(routing_reset_unit PROPERTIES LABELS process)
  # Production SCE driver/context with a synchronous test-only optimizer.
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/sce-context-test-modules")
  add_executable(sce_context_unit
    src/numrec/nrtype.f90
    external/mizuRoute/route/build/src/public_var.f90
    external/mizuRoute/route/build/src/datetime_data.f90
    external/mizuRoute/route/build/src/dataTypes.f90
    src/types/multiparam_types.f90 src/types/info_types.f90
    src/types/model_defn_types.f90 src/types/multiforce_types.f90
    src/types/multibands_types.f90 src/types/multistate_types.f90
    src/types/multi_flux_types.f90 src/types/multiroute_types.f90
    src/types/multistats_types.f90 src/types/mizuRoute_types.f90
    src/types/domain_types.f90 src/types/work_types.f90
    src/share/fuse_globaldata.f90 src/share/model_defn_data.f90
    src/share/multiparam_data.f90 src/util/getpar_str.f90
    src/util/parameter_transform.f90
    src/driver/sce_callback_context.f90 src/driver/sce_driver.f90
    test/regression/sce_context_unit.f90)
  set_target_properties(sce_context_unit PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/sce-context-test-modules")
  target_include_directories(sce_context_unit PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/generated")
  add_dependencies(sce_context_unit fuse_version)
  add_test(NAME sce_context_unit COMMAND sce_context_unit)
  set_tests_properties(sce_context_unit PROPERTIES LABELS process)
  # Working-precision characterization of the original full-step storage floor.
  # Uses the production baseflow, state equations and state-update routines.
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/storage-floor-test-modules")
  add_executable(storage_floor_unit
    src/numrec/nrtype.f90 src/share/fuse_globaldata.f90
    src/types/model_defn_types.f90 src/share/model_defn_data.f90 src/share/model_defnames.f90
    src/types/multiparam_types.f90 src/share/multiparam_data.f90
    src/types/multistate_types.f90 src/share/multistate_data.f90
    src/types/multiforce_types.f90 src/share/multiforce_data.f90
    src/types/multi_flux_types.f90 src/share/multi_flux_data.f90
    src/prelim/bucketsize.f90 src/physics_orig/q_baseflow.f90
    src/physics_orig/mstate_eqn.f90 src/physics_orig/updatstate.f90
    test/regression/storage_floor_unit.f90)
  set_target_properties(storage_floor_unit PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/storage-floor-test-modules")
  target_include_directories(storage_floor_unit PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/generated")
  add_dependencies(storage_floor_unit fuse_version)
  add_test(NAME storage_floor_unit COMMAND storage_floor_unit)
  set_tests_properties(storage_floor_unit PROPERTIES LABELS process)
  add_executable(smooth_power_unit src/numrec/nrtype.f90 src/physics/smoothers.f90
    test/regression/smooth_power_unit.f90)
  set_target_properties(smooth_power_unit PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/smooth-power-test-modules")
  add_test(NAME smooth_power_unit COMMAND smooth_power_unit)
  set_tests_properties(smooth_power_unit PROPERTIES LABELS process)

  # Normalized softplus evaporation fraction and partial derivatives.
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/smooth-fraction-test-modules")
  add_executable(smooth_fraction_unit src/numrec/nrtype.f90 src/physics/smoothers.f90
    test/regression/smooth_fraction_unit.f90)
  set_target_properties(smooth_fraction_unit PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/smooth-fraction-test-modules")
  add_test(NAME smooth_fraction_unit COMMAND smooth_fraction_unit)
  set_tests_properties(smooth_fraction_unit PROPERTIES LABELS process)

  # Soil constitutive laws at physical state boundaries, without integration.
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/constitutive-boundary-test-modules")
  add_executable(constitutive_boundary_unit
    src/numrec/nrtype.f90 src/share/multiconst.f90 src/numrec/nr.f90 src/numrec/nrutil.f90
    src/numrec/gammp.f90 src/numrec/gammln.f90 src/numrec/gcf.f90 src/numrec/gser.f90
    src/share/fuse_globaldata.f90 src/share/model_numerix.f90
    src/types/model_defn_types.f90 src/share/model_defn_data.f90 src/share/model_defnames.f90
    src/types/multiparam_types.f90 src/share/multiparam_data.f90
    src/types/multistate_types.f90 src/share/multistate_data.f90
    src/types/multiforce_types.f90 src/share/multiforce_data.f90
    src/types/multi_flux_types.f90 src/share/multi_flux_data.f90
    src/types/multibands_types.f90 src/types/multiroute_types.f90 src/types/multistats_types.f90
    src/types/work_types.f90
    src/prelim/assign_stt.f90 src/prelim/bucketsize.f90 src/prelim/mean_tipow.f90 src/prelim/qbsaturatn.f90
    src/util/xtry_2_str.f90 src/util/str_2_xtry.f90
    src/physics_orig/mod_derivs.f90 src/physics_orig/mstate_eqn.f90
    src/physics_orig/qsatexcess.f90 src/physics_orig/evap_upper.f90 src/physics_orig/evap_lower.f90
    src/physics_orig/qinterflow.f90 src/physics_orig/qpercolate.f90 src/physics_orig/q_baseflow.f90
    src/physics_orig/q_misscell.f90 src/solver_orig/logismooth.f90
    src/physics/smoothers.f90 src/physics/mstate_rhs_diff.f90
    src/physics/qsatexcess_diff.f90 src/physics/evap_upper_diff.f90 src/physics/evap_lower_diff.f90
    src/physics/qinterflow_diff.f90 src/physics/qpercolate_diff.f90 src/physics/q_baseflow_diff.f90
    src/physics/q_misscell_diff.f90 src/physics/mod_derivs_diff.f90
    test/regression/constitutive_boundary_unit.f90)
  set_target_properties(constitutive_boundary_unit PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/constitutive-boundary-test-modules")
  target_include_directories(constitutive_boundary_unit PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/generated")
  add_dependencies(constitutive_boundary_unit fuse_version)
  # Strict mode still includes original capacity checks.
  add_test(NAME constitutive_boundary_unit
    COMMAND "${CMAKE_COMMAND}" "-DEXE=$<TARGET_FILE:constitutive_boundary_unit>"
      -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/ConstitutiveBoundaryTest.cmake")
  set_tests_properties(constitutive_boundary_unit PROPERTIES LABELS process)
  # Exercise the production implicit solver with a test-only manufactured RHS.
  # Isolate module files so the RHS double cannot affect the fuse executable.
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/solver-diagnostics-test-modules")
  add_executable(solver_diagnostics_unit
    src/numrec/nrtype.f90 src/share/multiconst.f90 src/numrec/nr.f90 src/numrec/nrutil.f90
    src/numrec/ludcmp.f90 src/numrec/lubksb.f90
    src/share/fuse_globaldata.f90 src/share/model_numerix.f90
    src/types/model_defn_types.f90 src/share/model_defn_data.f90 src/share/model_defnames.f90
    src/types/multiparam_types.f90 src/share/multiparam_data.f90
    src/types/multistate_types.f90 src/share/multistate_data.f90
    src/types/multiforce_types.f90 src/share/multiforce_data.f90
    src/types/multi_flux_types.f90 src/types/multibands_types.f90
    src/types/multiroute_types.f90 src/types/multistats_types.f90
    src/types/work_types.f90 src/types/info_types.f90
    src/util/xtry_2_str.f90 src/util/str_2_xtry.f90
    src/physics/fix_ovshoot.f90 src/physics/conserve_clamp.f90
    test/regression/solver_diagnostics_rhs.f90 src/physics/implicit_solve.f90
    test/regression/solver_diagnostics_unit.f90)
  set_target_properties(solver_diagnostics_unit PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/solver-diagnostics-test-modules")
  target_include_directories(solver_diagnostics_unit PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/generated")
  add_dependencies(solver_diagnostics_unit fuse_version)
  add_test(NAME solver_diagnostics_unit COMMAND solver_diagnostics_unit)
  set_tests_properties(solver_diagnostics_unit PROPERTIES LABELS process)
  # Exact dry-state tests link the production differentiable RHS and solver.
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/zero-storage-test-modules")
  add_executable(zero_storage_unit
    src/numrec/nrtype.f90 src/share/multiconst.f90 src/numrec/nr.f90 src/numrec/nrutil.f90
    src/numrec/gammp.f90 src/numrec/gammln.f90 src/numrec/gcf.f90 src/numrec/gser.f90
    src/share/fuse_globaldata.f90 src/share/model_numerix.f90
    src/types/model_defn_types.f90 src/share/model_defn_data.f90 src/share/model_defnames.f90
    src/types/multiparam_types.f90 src/share/multiparam_data.f90
    src/types/multistate_types.f90 src/share/multistate_data.f90
    src/types/multiforce_types.f90 src/share/multiforce_data.f90
    src/types/multi_flux_types.f90 src/share/multi_flux_data.f90
    src/types/multibands_types.f90 src/types/multiroute_types.f90 src/types/multistats_types.f90
    src/types/work_types.f90 src/types/info_types.f90
    src/prelim/assign_stt.f90 src/prelim/bucketsize.f90 src/prelim/mean_tipow.f90 src/prelim/qbsaturatn.f90
    src/util/xtry_2_str.f90 src/util/str_2_xtry.f90
    src/physics/smoothers.f90 src/physics/mstate_rhs_diff.f90
    src/physics/qsatexcess_diff.f90 src/physics/evap_upper_diff.f90 src/physics/evap_lower_diff.f90
    src/physics/qinterflow_diff.f90 src/physics/qpercolate_diff.f90 src/physics/q_baseflow_diff.f90
    src/physics/q_misscell_diff.f90 src/physics/mod_derivs_diff.f90
    src/numrec/ludcmp.f90 src/numrec/lubksb.f90
    src/physics/fix_ovshoot.f90 src/physics/conserve_clamp.f90 src/physics/implicit_solve.f90
    test/regression/zero_storage_unit.f90)
  set_target_properties(zero_storage_unit PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/zero-storage-test-modules")
  target_include_directories(zero_storage_unit PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/generated")
  add_dependencies(zero_storage_unit fuse_version)
  add_test(NAME zero_storage_unit COMMAND zero_storage_unit)
  set_tests_properties(zero_storage_unit PROPERTIES LABELS process)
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
    add_test(NAME water_balance_unit
      COMMAND "${RSCRIPT}" "${CMAKE_CURRENT_SOURCE_DIR}/test/stress/test_diagnostics.R")
    set_tests_properties(water_balance_unit PROPERTIES LABELS process)
    add_test(NAME stress_three_way_unit
      COMMAND "${RSCRIPT}" "${CMAKE_CURRENT_SOURCE_DIR}/test/stress/test_three_way.R")
    set_tests_properties(stress_three_way_unit PROPERTIES LABELS process)
    foreach(script physics_mode precipitation_phase precipitation_transfer time_windows objective_metrics routing_reset routing_cells snow_band_areas output_timing water_balance storage_floor)
      if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/test/regression/${script}.R")
        fuse_test(${script} ${script} process)
      endif()
    endforeach()
  else()
    message(WARNING "Rscript missing. Only the version smoke test is available.")
  endif()
endif()
