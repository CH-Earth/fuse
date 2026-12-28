# Building and testing FUSE

Use CMake 3.20 or newer, GNU Fortran, Make or Ninja, Git and shared NetCDF
Fortran and C libraries. NetCDF Fortran must provide both netcdf.mod and
netcdf.inc for your compiler. For model tests install Rscript, ncdf4 and
jsonlite. The build never downloads dependencies.

## Set up the environment

- Debian or Ubuntu: `sudo apt install git cmake make gfortran libnetcdff-dev libnetcdf-dev r-base-core r-cran-ncdf4 r-cran-jsonlite`.
- macOS: install the command line tools, then run
  `brew install cmake gcc netcdf netcdf-fortran r`. Use packages built for
  the same architecture on Intel and Apple Silicon. If discovery needs help,
  add `-DCMAKE_PREFIX_PATH="$(brew --prefix netcdf-fortran);$(brew --prefix netcdf)"`.
- Linux HPC, including Alliance systems: use the site's module tools to load
  compatible GNU, CMake, NetCDF C, NetCDF Fortran and optionally R modules.
  Check `which gfortran`, `nf-config --fflags` and `nf-config --flibs`.
  Use the same modules at runtime. Limit parallelism to your allocation.

If needed, install R packages from R with `install.packages(c("ncdf4","jsonlite"))`.
Configure from the repository root. Leave build/ for the tracked Makefile.
The default build needs only toml-f and mizuRoute.

```bash
git submodule update --init -- external/toml-f external/mizuRoute
cmake -S . -B cmake-build -DCMAKE_BUILD_TYPE=Release
cmake --build cmake-build --parallel 4
bin/fuse.exe --version
ctest --test-dir cmake-build --output-on-failure
cmake --install cmake-build --prefix "$HOME/.local"
```

The installed program is bin/fuse.exe under the prefix. For a nonstandard
library location, retain the runtime module environment or set
`CMAKE_INSTALL_RPATH` when configuring. Specify a compiler in a fresh tree
with `-DCMAKE_Fortran_COMPILER=/path/to/gfortran`. Set
`-DCMAKE_PREFIX_PATH="/prefix/fortran;/prefix/c"` or override
`NETCDF_FORTRAN_INCLUDE_DIR`, `NETCDF_FORTRAN_LIBRARY` and
`NETCDF_C_LIBRARY` with absolute paths to the include directory and libraries.
pkg-config supplies optional hints. Static-only NetCDF stacks may need extra
transitive libraries and have not been validated.

## Optional CVODES soil solver

The default is `FUSE_SUNDIALS=OFF`. With ON, CMake builds the pinned
SUNDIALS v7.4.0 submodule using a C compiler and the FUSE Fortran compiler.
No system SUNDIALS installation is needed. On macOS the Command Line Tools
provide the C compiler. Git downloads the submodule once. CMake uses local
sources. Use separate build directories and absolute runtime paths to keep
both sets of executables available without replacing `bin/fuse.exe`.

```bash
git submodule update --init -- external/toml-f external/mizuRoute external/sundials
for mode in OFF ON; do
  b="$PWD/cmake-build-wb3b3e-$mode"
  cmake -S . -B "$b" -DCMAKE_BUILD_TYPE=Release -DFUSE_SUNDIALS="$mode" \
    -DCMAKE_RUNTIME_OUTPUT_DIRECTORY="$b/bin" || break
  cmake --build "$b" --parallel 4 || break
  ctest --test-dir "$b" --output-on-failure || break
done
```

Enabling the build option leaves the default physics and solver unchanged.
For a differentiable two-store run, edit the existing TOML sections. Keep
the other model keys in place and avoid duplicate table headers.

```toml
[model]
physics_mode = "differentiable"

[differentiable_solver]
backend = "cvodes"
cvodes_rtol = 1.0e-8
cvodes_atol = 1.0e-10
cvodes_qatol = 1.0e-10
```

The three optional tolerances above are the defaults. Relative tolerance
is shared. The absolute tolerances apply to storage and integrated water
amounts respectively (mm). All must be finite and positive. Remove
`err_iter_func` and `err_iter_dx` when selecting CVODES. To return to
implicit Euler, remove the three CVODES settings and omit `backend` or set
it to `"implicit_euler"`. Both solvers enforce `max_timestep_minutes`
(default 1440) on the forcing interval. CVODES chooses internal steps
adaptively. Original physics continues to use its own numerics file.

CVODES runs one serial BDF solve per cell per forcing interval. Each solve
starts with fresh history. Snow supplies effective precipitation once.
Routing receives mean runoff rates once after successful integration.
An invalid endpoint or solver failure stops the run before publishing the
interval to the domain. Solver failure does not trigger an Euler retry.
Shared FUSE model metadata still precludes concurrent cell solves.

The parameter and time series NetCDF files record `soil_solver` for
differentiable runs. CVODES also records the method and tolerances,
SOLUTION=5 and TIMSTEP_TYP=1. Euler iteration controls are missing (-9999).
For CVODES, daily or subdaily counters have these meanings.

| Variable | Meaning per cell and forcing interval |
|---|---|
| num_funcs | RHS callback calls including Jacobian probes, excluding quadrature callbacks |
| numjacobian | Numerical Jacobian evaluations |
| sub_accept | Successful internal steps |
| sub_reject | State and quadrature error test failures |
| sub_noconv | Nonlinear convergence failures, including recoverable ones |
| max_iterns | Unavailable (-1), also for maxnum_iter |

Do not interpret these failure counts as fallback intervals. The
`soil_backend` CTest checks the executable, TOML parser and NetCDF outputs.
With the option off it checks that CVODES requests fail before creating
output. With it on, run `ctest --test-dir "$b" -L sundials --output-on-failure`
for this test, `cvodes_unit`, `cvodes_soil_unit` and `ida_smoke` (R and the
packages above are required for the executable test). The two CVODES unit
tests deliberately fail a callback and verify recovery. Verbose logs can
include expected errors at t=1 and t=1.25. IDA remains a standalone test.

Run `ctest --test-dir "$b" -R '^cvodes_soil_unit$' --no-tests=error -V`
in the enabled tree to see the component water balances and tolerance
study. The serial soil test drives the two-store evaluator with prescribed
effective precipitation and PET. Snow and routing remain outside the test.
It preserves nine quadrature amounts in mm and computes their mean rates
in mm/day. Saturated area and storage tendencies are endpoint diagnostics.
The printed counts measure RHS and quadrature callback invocations, including
numerical Jacobian probes in the RHS count. Domain retries count recoverable
callback returns. These counts do not measure accepted steps or Newton
iterations. The fixture checks a linear groundwater recession independently
and compares the nonlinear trajectory against a tighter CVODES solve.
A failed sequence has no valid intervals and never falls back to Euler.

`integrate_cvodes` runs a serial BDF solve with a dense numerical Jacobian.
Provide one C-interoperable data pointer per interval, with each target
alive throughout the call. State and quadrature callbacks use the same
pointer. Tolerances are scalar, with a shared relative tolerance and
distinct absolute tolerances. Each interval ends at a stop time. The next
interval starts with the previous endpoint, a reset history and zero
quadrature. The caller receives one column of states and integrated fluxes
per interval only after the whole call succeeds. A nonzero flag leaves both
output arrays unchanged. The context and solver resources are local to the
call. Parameter sensitivities remain deferred.

## Other configurations

```bash
cmake -S . -B cmake-build-debug -DCMAKE_BUILD_TYPE=Debug
cmake --build cmake-build-debug --parallel 4
ctest --test-dir cmake-build-debug -L smoke --output-on-failure
cmake -S . -B cmake-build-symbols -DCMAKE_BUILD_TYPE=RelWithDebInfo
cmake --build cmake-build-symbols --parallel 4
```

GNU Debug enables runtime checks, initialization sentinels and floating-point
traps. At 4e05c3d both build systems trap at src/netcdf/put_params.f90:67
during parameter output. Reproduce with `ctest --test-dir cmake-build-debug -L fast
--output-on-failure`. Use RelWithDebInfo for a runnable build with symbols.
The experimental `-DFUSE_MPI=ON` configuration requires MPI Fortran and
builds fuse_mpi.exe with __MPI__ defined. Serial tests do not validate MPI.
Use separate single-configuration build directories.

## Shared Fortran objects

The internal static library `fuse_core` contains the production routines and
the SCE optimizer. The build tree holds `libfuse_core.a` and its Fortran
modules. Only the main program is compiled separately for `bin/fuse.exe`.
Installation still publishes just the executable.

Each native test links the same archive. Its own objects are linked first,
so the test SCE optimizer and manufactured RHS resolve their respective
symbols before the linker searches the archive. Keep those production
implementations in separate source files and avoid whole-archive linking.
The solver test's RHS must match the production procedure interface.
Changes to generated version information can still trigger incremental
recompilation of the shared global data and dependent sources.

## Regression tests

With Rscript on PATH at configure time, CTest registers fast and full
runs plus any available Stage 2 process scripts. Without it the version
and native Fortran unit tests still run. Use `ctest --test-dir cmake-build -N` to check registration.
Use `-L fast`, `-L full`, `-L process` or `-R '^physics_mode$'` to select
tests. Results accumulate in the build's Testing directory. The full suite
includes the fast cases. The test definitions live in
`cmake/RegressionTests.cmake`. Native test targets are compiled after FUSE
and one at a time in declaration order, even in a parallel build. Source
files within each target can still compile in parallel. Each test has a
separate Fortran module directory.

A normal build compiles FUSE and all native unit tests. To select only the
production executable or explicitly build the native test suite, use:

```bash
cmake --build cmake-build --target fuse --parallel 4
cmake --build cmake-build --target fuse_unit_tests --parallel 4
```

Building an individual native test target also builds any out-of-date
predecessor targets in the chain. Use `-DBUILD_TESTING=OFF` for a build
without test targets.

CTest checks execution and repeatability. For strict cross-build comparisons
use the R runner directly. Each output must be new. Keep binaries unchanged
during tests. The example assumes a prebuilt legacy checkout and an existing
same-platform paired reference.

```bash
run=$(mktemp -d)
Rscript test/regression/run.R "$run/paired" --full --exe bin/fuse.exe \
  --legacy "$HOME/models/fuse-legacy" --reference "$FUSE_REG/reference/linux"
Rscript test/regression/analyze.R "$run/paired"
```

Use the corresponding macOS reference on a Mac. Use --compare for diagnostic
cross-platform comparisons. Omit --legacy for modern-only runs. See the
[regression guide](test/regression/README.md) for the existing criteria.
Make remains available via `make -C build`. It writes bin/fuse.exe in the
checkout. Do not run Make and CMake in the same output directory.

### Executable location

By default, serial CMake builds write the executable to
`bin/fuse.exe`. Intermediate compilation files remain in their
respective CMake build directories. Native unit-test executables are in
`bin/tests/` (for example, `bin/tests/solver_diagnostics_unit`).
CTest selects their paths automatically. Building a different configuration
replaces the corresponding executables in these shared output directories.
The legacy Make build also writes `bin/fuse.exe`.

When updating an older CMake build, existing unit-test binaries directly in
`bin/` are not moved or deleted automatically. They can be removed manually
after verifying the new executables in `bin/tests/` (keep `bin/fuse.exe`).
