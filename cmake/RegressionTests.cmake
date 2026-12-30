# Native unit tests and CTest registration for the serial FUSE build.
# Included at the end of the root CMakeLists.txt, in the same source directory
# scope so production sources retain their preprocessing and compiler flags.

# Build the native unit targets in declaration order, beginning with FUSE.
# Parallel compilation within each target remains enabled.
set(FUSE_PREVIOUS_UNIT_TARGET fuse)

# All native tests use isolated module directories. In particular, the
# manufactured RHS must never overwrite a production .mod file.
function(fuse_add_unit_test name)
  cmake_parse_arguments(UNIT "" "RUNNER" "" ${ARGN})
  set(module_dir "${CMAKE_CURRENT_BINARY_DIR}/unit-test-modules/${name}/local")
  file(MAKE_DIRECTORY "${module_dir}")
  add_executable(${name} test/regression/${name}.f90 ${UNIT_UNPARSED_ARGUMENTS})
  target_link_libraries(${name} PRIVATE fuse_core)
  set_target_properties(${name} PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/tests"
    Fortran_MODULE_DIRECTORY "${module_dir}")
  # Search test modules before the public production module directory.
  target_include_directories(${name} BEFORE PRIVATE "${module_dir}")
  # Wait for the previous executable to finish linking. A file-level
  # dependency and custom-command barrier also order compilation with Ninja,
  # where a target-level add_dependencies alone may not suffice.
  set(ready "${module_dir}/build-ready")
  add_custom_command(
    OUTPUT "${ready}"
    COMMAND "${CMAKE_COMMAND}" -E touch "${ready}"
    DEPENDS ${FUSE_PREVIOUS_UNIT_TARGET}
    VERBATIM)
  add_custom_target(${name}_prerequisites DEPENDS "${ready}")
  add_dependencies(${name} ${name}_prerequisites)
  set(FUSE_PREVIOUS_UNIT_TARGET "${name}" PARENT_SCOPE)
  if(UNIT_RUNNER)
    add_test(NAME ${name}
      COMMAND "${CMAKE_COMMAND}" "-DEXE=$<TARGET_FILE:${name}>" -P "${UNIT_RUNNER}")
  else()
    add_test(NAME ${name} COMMAND ${name})
  endif()
  set_tests_properties(${name} PROPERTIES LABELS process)
endfunction()

# =============================================================================
# Native Fortran unit tests
# =============================================================================

add_test(NAME version COMMAND fuse --version)
set_tests_properties(version PROPERTIES LABELS smoke PASS_REGULAR_EXPRESSION "Git hash")

# Each target supplies its own main program. The linker extracts only the
# archive members needed after resolving the test objects. Keep SCEUA and
# MOD_DERIVS_DIFF in separate archive members and avoid whole-archive linking.
fuse_add_unit_test(metrics_unit)
fuse_add_unit_test(routing_reset_unit)

# The test program defines its own synchronous SCEUA.
fuse_add_unit_test(sce_context_unit)
fuse_add_unit_test(storage_floor_unit)
fuse_add_unit_test(smooth_power_unit)
fuse_add_unit_test(smooth_fraction_unit)
fuse_add_unit_test(constitutive_boundary_unit
  RUNNER "${CMAKE_CURRENT_SOURCE_DIR}/cmake/ConstitutiveBoundaryTest.cmake")

# The manufactured RHS satisfies the production solver's module procedure
# reference. Its test controls are visible only in this target's module path.
fuse_add_unit_test(solver_diagnostics_unit test/regression/solver_diagnostics_rhs.f90)
fuse_add_unit_test(zero_storage_unit)

if(FUSE_SUNDIALS)
  # Keep the two solver families in separate programs.
  add_executable(ida_smoke test/regression/ida_smoke.f90)
  set_target_properties(ida_smoke PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/tests"
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/ida-test-modules")
  target_link_libraries(ida_smoke PRIVATE sundials_fida_mod_static sundials_ida_static)
  add_test(NAME ida_smoke COMMAND ida_smoke)
  fuse_add_unit_test(cvodes_unit)
  fuse_add_unit_test(cvodes_soil_unit)
  set_tests_properties(cvodes_soil_unit PROPERTIES LABELS "process;sundials" TIMEOUT 60
    PASS_REGULAR_EXPRESSION "PASS: CVODES two-store soil")
  set_tests_properties(ida_smoke cvodes_unit PROPERTIES LABELS "smoke;sundials" TIMEOUT 60)
endif()

# The final target depends transitively on all preceding native tests.
add_custom_target(fuse_unit_tests)
add_dependencies(fuse_unit_tests ${FUSE_PREVIOUS_UNIT_TARGET})
unset(FUSE_PREVIOUS_UNIT_TARGET)

# =============================================================================
# R regression and stress-test diagnostics (no extra executable targets)
# =============================================================================

find_program(RSCRIPT Rscript)
if(RSCRIPT)
  function(fuse_test name script label)
    add_test(NAME ${name} COMMAND "${CMAKE_COMMAND}"
      "-DRSCRIPT=${RSCRIPT}" "-DEXE=$<TARGET_FILE:fuse>" "-DNAME=${name}"
      "-DSCRIPT=${CMAKE_CURRENT_SOURCE_DIR}/test/regression/${script}.R"
      "-DARG=${ARGN}" -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/Test.cmake")
    set_tests_properties(${name} PROPERTIES LABELS "${label}")
  endfunction()
  if(FUSE_SUNDIALS)
    fuse_test(soil_convergence soil_convergence "process;sundials" --quick)
  endif()
  fuse_test(soil_backend soil_backend process ${FUSE_SUNDIALS})
  if(FUSE_SUNDIALS)
    set_tests_properties(soil_backend PROPERTIES LABELS "process;sundials")
  endif()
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
  message(WARNING "Rscript missing. Only the version and native unit tests are available.")
endif()

# RT1 is run explicitly by the routing stress suite, outside ordinary CTest.
add_executable(routing_stress EXCLUDE_FROM_ALL test/stress/routing_stress.f90)
target_link_libraries(routing_stress PRIVATE fuse_core)
set_target_properties(routing_stress PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/rt-bin")

# RT4: use the same production routines as RT1, with independent R sensitivities.
add_executable(routing_audit EXCLUDE_FROM_ALL test/stress/routing_audit.f90)
target_link_libraries(routing_audit PRIVATE fuse_core)
set_target_properties(routing_audit PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/rt-bin")
