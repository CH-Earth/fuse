# FUSE forward regression tests in R

The R scripts run the unmodified serial Fortran executables. The only R package dependencies are ncdf4 and jsonlite. The 36 experiment definitions in cases.json are unchanged from the Stage 1 distribution. Read the technical report in FUSE_stage1_report.md for the original baseline, scientific rationale and known discrepancies. Use the commands below for this version.

## Selecting a CMake build

Modern FUSE uses CMake, with intermediate files in `cmake-build/` and the
serial executable in `bin/fuse.exe`. Native unit-test targets are built
one at a time after FUSE (with parallel compilation within each target),
and executables are placed in `bin/tests/`. To build manually from the
repository root:

```bash
cmake -S . -B cmake-build -DCMAKE_BUILD_TYPE=Release
cmake --build cmake-build --parallel 8
```

Each native test links `fuse_core` and compiles only its test sources.
The SCE test supplies its own optimizer. The solver diagnostics test
uses the production solver object with the manufactured RHS. Test-local
module directories keep its additional controls private to that test.

The regression runner uses `bin/fuse.exe` by default. Use `--build` to configure
and compile automatically, or `--exe bin/fuse.exe` (or another executable path
or containing directory) to select an existing modern executable explicitly.
Do not combine `--exe` with `--build`. The legacy checkout supplies its own
`bin/fuse.exe` and retains its original Make build system. See
[BUILDING.md](../../BUILDING.md) for CTest and strict comparisons.

## First run on a Mac

From the root of the feature branch, install any missing R packages and initialize the FUSE dependencies.

```bash
cd ~/models/fuse
Rscript -e 'p <- setdiff(c("ncdf4","jsonlite"), rownames(installed.packages())); if (length(p)) install.packages(p, repos="https://cloud.r-project.org")'
git submodule update --init --recursive
export FUSE_REG="$HOME/data/fuse/regression"
mkdir -p "$FUSE_REG/runs" "$FUSE_REG/reference/mac"
run="$FUSE_REG/runs/mac_$(date +%Y%m%d_%H%M%S)"
Rscript test/regression/run.R "$run" --build --compare "$FUSE_REG/reference/linux"
cat "$run/status.csv"
Rscript test/regression/analyze.R "$run"
open "$run-report/diagnostics.pdf"
```

With `--build`, the runner configures modern FUSE with CMake in Release mode
and compiles with eight parallel build jobs. The legacy checkout, if requested,
is built with `make -C build all`. Use a configured Fortran build environment
with CMake, gfortran, NetCDF C and Fortran and HDF5 (and Make for legacy FUSE).
Omit `--build` when `bin/fuse.exe` is already current. CMake configuration
messages go to `modern/configure.log`; compilation messages go to
`modern/build.log` or `legacy/build.log`. A build error can occur before
`status.csv` exists. The regression simulations use the serial executable.
The repository checkout must include the CAN_05BB001 lumped fixture and the
original settings files.

## Test modes

- The default runs anchor, power, linear, bypass and pulse. Each modern case runs twice in a separate working directory. These repeat comparisons are always strict. Every output directory must be new.
- --full selects all 36 cases. There are 32 completed modern daily records and four known output failures in the original distribution. One of those 32 records demonstrates a shared snow defect.
- --legacy PATH adds 31 historical pairs in the full run. Use a separate checkout pinned to 3df37245c30a9ec7227d92b7ff33242ab937f862. The script does not fetch, check out, commit or push. Check the actual revisions in build.json. The archived modern commit is cd927835450192d2f1849c66f3abf95ced2dc6a3. Check git diff --stat cd92783 HEAD before attributing a difference to compiler or platform.
- --compare DIR reports numeric differences against the named archive as DIFF. These differences do not fail the command. Changed cases, input series, time axes, configuration files, variable inventories, masks and failed repeat checks are errors. The archive must contain all requested cases and implementations.
- --reference DIR rejects numerical differences as well. Use it with a reviewed R baseline from the same machine and toolchain. Only one comparison option can be used. Omit both to generate a candidate without an external reference.
- PASS means the applicable checks passed. FAIL is unexpected and the runner exits nonzero. XFAIL identifies the legacy phase-threshold loss. FIXED identifies the independently checked modern phase correction against the historical phase-loss baseline (only that fixture may change). A change in these failure signatures requires review. An empty errors.json does not mean all physical checks passed.

## Full baseline and subsequent tests

```bash
cd ~/models/fuse
export FUSE_REG="$HOME/data/fuse/regression"
candidate="$FUSE_REG/runs/full_$(date +%Y%m%d_%H%M%S)"
Rscript test/regression/run.R "$candidate" --full --build \
  --legacy "$HOME/models/fuse-legacy" --compare "$FUSE_REG/reference/linux"
Rscript test/regression/analyze.R "$candidate"
cat "$candidate/errors.json" "$candidate/expected.json"
find "$candidate" -name differences.csv -print
```

Review the Git revisions, input settings, repeatability, DIFF rows, physical failures and balances first. If approved, copy the entire candidate to a new named Mac reference. Keep the report next to the reference. Never replace an approved baseline automatically.

```bash
baseline="$FUSE_REG/reference/mac/$(git rev-parse --short=12 HEAD)-$(date +%Y%m%d_%H%M%S)"
mkdir -p "$FUSE_REG/reference/mac"
mkdir "$baseline" && cp -R "$candidate/." "$baseline/"
Rscript test/regression/run.R "$FUSE_REG/runs/check_$(date +%Y%m%d_%H%M%S)" \
  --build --reference "$baseline"
```

Preserve the actual baseline path for later commands. A new code revision should still be tested against the approved earlier directory. Stage only test/regression in Git. Keep the binary outputs outside Git.

## Files and scientific checks

run.R creates an isolated copy of the meteorological and elevation inputs for each execution. It generates settings, runs the model, checks input alignment, physical signs and finite active states and saves the standardized daily vectors in daily.rds. Reconstructing the effective forcing requires the original repository fixture, cases.json and io.R. The two rows of inputs.md5 cover forcing and elevation respectively. Copies of forcing and ordinary band files are removed after execution. The modified phase-test bands, settings, native parameter files, logs, build metadata, session information and incomplete output files are retained.

io.R also reads existing Stage 1 daily.npz files directly, restricted to one-dimensional little-endian float32 or float64 NPY v1 arrays of 180 or 8400 records. No conversion or Python installation is needed. All numeric vectors are compared as R doubles. The reconstructed modern SWE is the weighted sum of 23 band values. Different summation orders can change the last digits even when the Fortran outputs agree. No blanket tolerance is applied. Each differing case gets differences.csv with the index of maximum absolute deviation, values, maximum difference and RMSE.

From the repository root, inspect a run in R using its actual path.

```r
source("test/regression/io.R")
archive <- path.expand("~/data/fuse/regression/reference/linux")
a <- daily(file.path(archive, "modern", "field_anchor"))
plot(as.Date(a$time, origin="1950-01-01"), a$q_routed, type="l",
     xlab="Date", ylab="Runoff (mm/day)")
# For new runs, readRDS(file.path(run, "modern", "anchor", "daily.rds"))
```

analyze.R RUN [NEW_REPORT_DIRECTORY] creates a separate report, defaulting to RUN-report. It works with both modern-only and paired runs, including the archived Linux directory. It writes diagnostics.pdf, checks.json and applicable CSV tables. Water and land budgets use the recorded state timing: historical beginning-of-interval stores omit the final flux and WB1 end-of-interval stores omit the first flux. The report identifies the first and last balanced record. Land balance uses the Stage 1 precipitation gradient 1.732 per km. The canopy case lacks all necessary canopy outputs and is excluded from the land budget. The independent gamma check uses the Stage 1 delay of 1.823 days. The field KGE check uses records 731–4413. Revise these diagnostics if adding cases with different timing, gradient or delay. Synthetic observation scores have no physical interpretation.

The full report includes event totals, paired state and flux comparisons, parameter correspondence, time-step refinement and physical checks. The modern phase test should deliver exactly 45 mm as rain; the untouched legacy executable and historical archives demonstrate the 45 mm loss. The no-snow pulse should deliver all 45 mm. The report checks bypass identities, matched inputs, shared parameter exports and monotone Euler convergence. The runner and report deliberately distinguish reproduced defects from scientific acceptance.

## Validation of this R port

Tested on Linux with R 4.5.0, the original binaries and Stage 1 Linux archive. All 31 paired cases ran, 32 modern daily records repeated exactly, the four output failure cases reproduced, and the phase-loss test reproduced in both versions. All original exported series matched the archive apart from recomputed modern basin SWE, whose maximum difference was 2.274e-13 mm. An independent strict fast rerun passed. A one-value perturbation in a disposable R baseline failed the strict check and identified q_routed. macOS execution is still to be verified locally.

## Stage 2.1: explicit physics selection

Select the pathway in the TOML `[model]` table:

```toml
physics_mode = "differentiable" # or "original" (default)
```

The original pathway requires its historical 18-record numerics file.
Differentiable runs never open it, and `numerics_file` may be omitted.
Remove the obsolete nineteenth numeric selector: it is no longer read,
and omission of the TOML selector selects original. The current
differentiable fixed-step solver's three controls and migration guidance
are documented in [Numerical solution methods](../../docs/modes/numerical_methods.md).
The CLI run mode remains independent of physics. The effective mode is
printed once and written as the `physics_mode` global attribute in both
NetCDF files. Invalid TOML selectors and unsupported differentiable
combinations fail before model output is created, with nonzero status.

The initial allowlist is multiplc_e, onestate_1, unlimpow_2, arno_x_vic,
perc_w2sat, sequential, intflwnone, and no_intrcep, with fixed implicit Euler
(method 2 and temporal control 0). The differentiable solver takes a single
full forcing interval; its configured maximum timestep must not be smaller.
The existing snow/no-snow and hillslope routing selections are available for
testing, not certified as conservative. This is not an assertion of gradient
support, distributed routing correctness or solver convergence.

```bash
Rscript test/regression/physics_mode.R "$FUSE_REG/runs/mode_$(date +%Y%m%d_%H%M%S)"
```

This uses the same fixtures and R dependencies as run.R: default and explicit
original parity, independence from absent and malformed legacy numerics,
repeatable differentiable dispatch, TOML validation, default/custom solver
settings and metadata, parameter replay and a single SCE callback. The full
original-mode runner additionally requires the expected effective-mode log and
NetCDF provenance; its case definitions remain unchanged.


## Stage 2.2a: hard rain–snow phase boundary

Original physics now assigns snowfall for band temperature strictly below
PXTEMP and rainfall at or above PXTEMP. Differentiable snow partitioning
is unchanged. The legacy executable is unchanged. Run the independent
four-case precipitation/SWE ledger (flat and mixed elevation bands,
multiplicative and additive errors, adjacent float32 temperatures,
rain-on-snow and melt):

```bash
Rscript test/regression/precipitation_phase.R "$FUSE_REG/runs/phase_$(date +%Y%m%d_%H%M%S)"
```

An older reference with the exact 45 mm phase-loss signature is retained.
Only its modern phase case is eligible for FIXED, requiring full delivery
of the pulse and zero SWE; all strict configuration, input, parameter, mask
and pre-event comparisons remain in force. Differences are recorded in
differences.csv. Modern phase repeats are compared exactly; the legacy
phase remains XFAIL. Against an already corrected reference the modern
phase is checked exactly like every other passing case.

## Stage 2.2b: differentiable no-snow effective precipitation

For the supported multiplicative error option, the differentiable no-snow
branch now computes effective precipitation from the active work forcing
and adjustable parameters into the active work flux. The legacy rainfall
routine uses separate global storage and must not be called on this path.
No new physics combinations or derivative calculations are enabled;
additive error and interception remain unsupported in differentiable mode.

```bash
Rscript test/regression/precipitation_transfer.R "$FUSE_REG/runs/transfer_$(date +%Y%m%d_%H%M%S)"
Rscript test/regression/physics_mode.R "$FUSE_REG/runs/physics_mode_$(date +%Y%m%d_%H%M%S)"
```

The new independent ledger checks unit and non-unit rain multipliers, dry
conditions with positive PET, and the existing smooth snow partition,
accumulation and melt on flat bands. End-of-day soil storage changes,
ET and generated runoff are checked against effective precipitation.
For these particular float32 output fixtures the ledger tolerance is
1e-4 mm; this is not a general solver-convergence or gradient guarantee.
The full original-physics regression should match a corrected Stage 2.2a
reference exactly except for the historical XFAIL cases. Continue to retain
the earlier original baseline; do not overwrite it.


## Stage 2.3a: direct basin SWE output

Request `swe_tot` for basin snow water equivalent (mm, x/y/time), or
`swe_z` for elevation-band SWE (mm, x/y/band/time), or both. Both states
represented the beginning of the model time interval at Stage 2.3a; WB1 now exports the end of each interval. Basin SWE is initialized
to zero, including in no-snow configurations. Existing snow equations and
band output were not changed at Stage 2.3a. WB1 exports zero for inactive snow bands on active cells.

```bash
Rscript test/regression/output_swe.R "$FUSE_REG/runs/direct_swe_$(date +%Y%m%d_%H%M%S)"
```

The focused test checks original and differentiable physics, with and
without snow, explicit NetCDF dimensions and units, time bounds, accumulation
and melt, and independent area-weighted band sums. Direct SWE is rounded to
float32 once; band SWE is rounded before weighting. The allowable discrepancy
is 2^-23 times max(1 mm, absolute SWE), limited to this comparison.
The full suite compares direct-only output to the equivalent anchor run,
including exact parameters, all other outputs and direct-output repeatability.
The historical direct-SWE failure may be promoted only if its archived
expected signature is present and the independent comparison passes.


## Stage 2.3b: chunked trajectory output

The time-series writer opens the already-defined NetCDF file only at the
first chunk and retains that handle through the simulation. All chunks
write their original simulation offsets; partial chunks write only their
active slice. The main driver's close still owns the last handle until
Task 2.3c.

```bash
Rscript test/regression/output_chunks.R "$FUSE_REG/runs/chunks_$(date +%Y%m%d_%H%M%S)"
```

The test compares complete raw NetCDF arrays (including both SWE
representations, hillslope routing, forcing, time bounds) and parameter/
statistic variables for unchunked versus chunk sizes 1/7/31, for original
and differentiable physics. The full suite compares each formerly missing
modern chunk record to the equivalent anchor and checks exact repeats.
Historical missing chunk records are accepted only with the exact archived
failure signature; all completed reference records remain strict.

Known limitation retained for Task 2.5a: the six numerical diagnostic
series are broadcasts of chunk-end counters rather than per-step values.
Their exact broadcast pattern is checked against the one-step-chunk
record; chunk_diagnostics.csv records any differences from the unchunked
broadcast. All physical arrays, parameter vectors, and aggregate statistics
must match exactly. Corrected chunk references are compared exactly on
subsequent runs, including these diagnostic fields.

The bundled distributed mizuRoute fixture also has a 52-reach check
(original physics, unchunked and 1/7/31-step chunks), including exact reach
streamflow, output time bounds, runoff, observations, and parameter/statistic
outputs. Generated hydrofabric and all input copies stay in the new run
directory, not the repository:

```bash
Rscript test/regression/output_network_chunks.R "$FUSE_REG/runs/network_chunks_$(date +%Y%m%d_%H%M%S)"
```

## Stage 2.3c: output ownership and finalization

Each forward evaluation opens the time-series file once if and only if
both the evaluation output flag and write_timeseries are true, passes its
local file ID to the chunk writer, and closes the same file before returning.
An SCE callback or output-disabled forward run never opens or closes a
trajectory file. Parameter and summary-statistic output definitions own
separate local IDs; their definition and close errors are checked. The
driver closes its hydromet input and reports errors with a nonzero exit
status, rather than closing a stale shared output handle.

```bash
Rscript test/regression/output_finalize.R "$FUSE_REG/runs/finalize_$(date +%Y%m%d_%H%M%S)"
Rscript test/regression/physics_mode.R "$FUSE_REG/runs/physics_mode_$(date +%Y%m%d_%H%M%S)"
```

For both physics families, targeted tests cover output-enabled and disabled
forward runs, SCE with one and three callbacks (time-series request forced
off by the existing SCE policy), and invalid forcing after a completed
chunk. Successful runs require exactly one Done; disabled output must not
create a trajectory file. Failed evaluations require a nonzero exit code,
no Done, and a readable completed chunk. Enabled and disabled forward
runs must have exact parameter/statistic outputs. The original phase defect
in the unchanged legacy executable is the sole remaining full-suite XFAIL.

## Task 2.4a: physical time windows

```bash
Rscript test/regression/time_windows.R /path/to/new/time_windows
ctest --test-dir cmake-build -R '^time_windows$' --output-on-failure
```

The targeted test creates independent NetCDF axes and checks forcing
membership, output midpoints and bounds, end-of-interval states,
complete observation intervals and independently calculated RMSE. It
covers daily and subdaily boundaries, different reference units, leap
and year transitions, one-interval runs, both physics modes, chunking,
distinct observation extents and rejected invalid windows.

The modern controls now use physical start-inclusive/end-exclusive
bounds. The historical fixture membership is unchanged: the synthetic
case still includes 180 records (1987-01-01 through 1987-06-29), and the
field case still includes 8400 records (1987-01-01 through 2009-12-30).
The comparison code accepts only the three known old-to-new start-date
substitutions in bundled modern reference control files and the two
documentary comment lines; no arbitrary date changes are ignored.
It still checks exact daily arrays and parameter/statistic values in
strict mode. Historical reference directories, legacy controls and case
definitions must not be rewritten or automatically promoted.

### Task 2.6 objective arithmetic

The `metrics_unit` CTest checks the standalone Fortran metrics; the
`objective_metrics` CTest compares each metric and transformation with an
independent R oracle in both physics modes, tests missing/degenerate data,
SCE failure and replay, and checks exact fixed-parameter trajectory parity
across objectives. They may be run using:

```sh
ctest --test-dir cmake-build -R 'metrics_unit|objective_metrics' --output-on-failure
Rscript test/regression/objective_metrics.R /path/to/new/objective-tests
```

Do not replace historical scores. Since standard Pearson normalization
changes KGE/KGEP, an exact comparison with a pre-2.6 reference is expected to
report score differences (not changed hydrology). Use the explicit
transition gate for the current bundled identity-KGE full paired cases:

```sh
Rscript test/regression/run.R /path/to/new/after --full \
  --legacy /path/to/fuse-legacy --compare /path/to/pre26-paired
Rscript test/regression/compare_objectives.R /path/to/pre26-paired \
  /path/to/new/after /path/to/new/objective-comparison.csv
```

The second command requires exact equality of every saved daily array and
all parameter/statistic arrays except modern KGE, KGEP and the selected
KGE objective, independently checking the new scores from the saved
observation and runoff arrays. All historical legacy results remain exact.
The normal strict reference comparison is unchanged; the transition gate
is deliberately separate and specific to the bundled identity-KGE cases.

### Task 2.8a — independent hillslope-routing history

The standalone `routing_reset_unit` test checks the production queue and
gamma/bypass kernels using a prescribed generated-runoff sequence,
independent direct convolution, queue-inclusive depth balance, same-size
reuse, A/B/A, mode switches and resize. The `routing_reset` integration
test checks each of four SCE trial scores against a fresh idx simulation
with the exact stored parameters, including gamma routing and a terminal
rainfall pulse in both physics modes, with and without forcing chunks.
The saved fresh trajectory is independently checked against RMSE and
gamma convolution; bypass must be exact.

```sh
ctest --test-dir cmake-build -R 'routing_reset' --output-on-failure
Rscript test/regression/routing_reset.R /path/to/new/routing-tests
```

The strict paired regression comparison with a native Task 2.6 reference
must show no numerical differences in cold-start fixed-parameter runs.
Only contaminated repeated gamma-routing evaluation scores are expected
to change. Preserve all historical references; this correction resets
the queue at independent evaluation initialization, not at chunk boundaries.
Task 2.8b separately corrects per-cell isolation; neither task changes
network routing state.

### Task 2.8b — independent land-unit routing queues

`routing_cells` is a synthetic NetCDF integration test using independent
rainfall sequences, single HRUs, reordered multi-HRU and curvilinear 2x2
domains, zero-overlap masked land units, unequal basin areas and partial
final chunks. Both modern physics modes and gamma/bypass routing are
covered. Check land-state/flux parity, exact single-versus-multi-cell
routing, independent R gamma convolution, basin-weighted RMSE and exact
whole/chunk results. Four SCE trial scores in each physics mode are
compared with fresh multi-cell idx replays and the independent convolution.
The expanded `routing_reset_unit` also checks multi-cell history, mask
non-advancement, traversal-order invariance, queue-inclusive mass balance,
reset on repeated evaluations, and retained-support/spatial resizing.

```sh
ctest --test-dir cmake-build -R 'routing_reset_unit|routing_cells' --output-on-failure
Rscript test/regression/routing_cells.R /path/to/new/spatial-routing-tests
```

The existing strict native paired suite remains exact against the
Task 2.8a reference; the historical reference files are not rewritten.
Multi-cell gamma-routing scores from earlier code are not a scientifically
valid reference for the corrected queue ownership. Do not revise reference
trajectories or calibrations silently. The gamma kernel and bypass
equations remain unchanged; no network-history or MPI validation is
implied by these serial tests.

### Task 2.8c — routing horizon bounds

The existing `routing_reset_unit` test also checks one retained bin,
the standard upper mean delay at daily and six-hourly timesteps, reaching
the target at the final bin, exhausting the horizon at daily, six-hourly
and non-dividing timesteps, and the retained probability on either side
of the existing 0.999 target and 0.99 minimum. An independent half-integer
gamma CDF verifies the normalized kernel and complete impulse response;
the queue-inclusive and drained depth balances must close.
The existing `routing_cells` driver test additionally uses isolated
custom constraints for long mean delays in both modern physics modes:
150 days must complete with the truncated, normalized 500-bin kernel;
200 days must return the existing insufficient-mass diagnostic cleanly.
Normal physics, whole/chunk output and the independent R oracle are checked.
The standard constraints, strict paired comparator and historical
references are unchanged. There are no additional CTest targets.

### Task 2.9 — SCE callback context lifetime

`sce_context_unit` exercises the actual `sce_driver` and
`sce_callback_context` modules with a synchronous test-only SCEUA double.
It checks pointer identity and mutation of the live data structures,
A/B/A rebinding with different transformation-code lengths, a caller
without TARGET (matching the CLI driver), owned copies of transformation
codes, evaluation-counter reset, and normal-return cleanup of pointers,
codes and the ASCII file unit. The test double matches the types passed
by the modern driver; it does not change the SCE algorithm or replace
the real optimizer in the application. The existing R `physics_mode`,
`objective_metrics`, `routing_reset` and `routing_cells` tests exercise
the real SCEUA/FUNCTN path and fresh parameter-vector replays.

The Fortran TARGET lifetime rule is a source-level requirement; an
unfixed build can pass the runtime test, even with bounds checking.
A separate diagnostic-only compile check can enforce the relationship
by compiling the driver against a test copy of the context setter with
POINTER, INTENT(IN) dummies (the production setter remains unchanged).
This rejects non-TARGET actual arguments and accepts the corrected
driver. It is not evidence of a runtime crash in the original build.
The test does not establish concurrent calibration or general FUSE
reentrancy, optimizer convergence, or MPI correctness.

### Task 2.10 — differentiable snow area-sum validation

`snow_band_areas` exercises the existing 1e-6 differentiable snow area-sum
rule during setup (not during the simulation). The historical shared
reader still uses 1e-2. Tests use actual stored float/double NetCDF
weights near both tolerance boundaries, one band, zero-area bands, an
excluded masked cell, rank-2 HRU and rank-3 gridded fixtures, and invalid
non-first cells. Original and snow-disabled cases preserve the reader
tolerance. Invalid differentiable snow inputs must exit nonzero with
actual sum, tolerance and cell indices, before parameter, time-series or
optimizer ASCII output is created (including SCE). For successful
simulations the script checks exact full/chunk output arrays and a
flat-elevation weighted SWE and precipitation ledger without changing
the weights. The chunk comparison retains but excludes only the
pre-existing undefined original-mode `maxnum_iter` statistic (not initialized
by `init_stats`; the differentiable run now resets its maximum); all trajectory arrays and other parameter/statistic
arrays are checked exactly. A short valid snow SCE run is replayed
with its stored parameter vector. The independent Release saved-array
comparison against the pre-fix executables includes every saved array
and is separate from this CTest.

This is a tolerance/lifecycle correction only, not comprehensive
individual-area/elevation validation or a snow physics change.

## WB1: end-of-interval state and band rate output

The output-only change uses buffer indices `2:numtim+1` for soil stores,
basin/band SWE and band snowfall/melt. Land fluxes and runoff retain their
existing indices. Time coordinates and bounds do not change. The initial
state is omitted and the final state is included. Inactive snow bands
are zero in active cells; masked cells are filled.

New run directories contain `state_timing.txt` extracted from NetCDF
`time_sampling` metadata. Historical references without the sidecar are
interpreted as start-of-interval (the known legacy convention). Cross-
convention comparisons align only state variables on the N-1 common
boundaries, write `state_alignment.csv`, and still compare all N interval
records of forcing, land fluxes, runoff and observation data. No numerical
tolerance is introduced by this alignment. The initial/final unmatched
states are not claimed equal by the archived comparison.

Preserve the pre-WB1 binary before rebuilding (CMake writes every serial
build to the shared source-tree `bin/fuse.exe`; separate build directories
do not preserve separate executables).

The focused test supplies snow on the first and last interval, independently
checks band SWE conservation with the known initial zero SWE, verifies the
metadata and compares unchunked/1/7/31-interval chunks. With an executable
built immediately before WB1, it additionally requires exact parity for
all unshifted NetCDF arrays and parameter/statistic arrays. The old
trajectory extended by a single interval supplies **all** N corrected
state and band-flux records, including the otherwise unavailable last one.

```bash
Rscript test/regression/output_timing.R "$FUSE_REG/runs/wb1_timing_$(date +%Y%m%d_%H%M%S)" \
    --exe "$PWD/bin/fuse.exe" --before "$PWD/bin/fuse_pre_wb1.exe"
```

Retain the existing reference directories and use `run.R --reference`
for same-platform regression comparisons. Older no-snow band values
were undefined and are not physical evidence; use the direct SWE test
to verify zero storage in no-snow configurations.


## WB2: water balance diagnostics

`water_balance_unit` exercises manufactured snow/soil/routing ledgers,
mixed output conventions, variable interval durations, independent gamma
convolution and deliberate mass defects. `water_balance` runs the real
modern executable on the bundled original/differentiable snow and
no-snow fixtures. It verifies output metadata and bookkeeping identities
without requiring every real soil residual to be zero.

```bash
ctest --test-dir cmake-build-wb1 -R '^water_balance(_unit)?$' --output-on-failure
```

The shared implementation and paired Century stress experiment are
documented in `test/stress/README.md`. This stage changes no Fortran or
solver physics. Any real conservation errors found by WB2 are candidates
for subsequent independent WB3 patches.

## WB3a: characterize the original full-step storage-floor defect

The Century WB2 data established exact original-physics modern/legacy
land-trajectory parity after aligning storage boundaries. Most remaining
signed residuals are positive and occur in the lower soil. The worst
cumulative gains were approximately 3.67 mm in 23 years. The original
`UPDATSTATE` applies `MAX(1.e-6 * capacity, new_storage)` **after**
integrating the fluxes; the floor is larger than the fractional lower bound
used during the original Newton solve. This can create water every step
even when the reservoirs receive no inflow.

For a linear reservoir starting at the full-step minimum storage
`S_f`, the no-inflow implicit Euler solution is
`S* = S_f / (1 + k*dt)`. Resetting the storage to `S_f` introduces
`S_f * k * dt / (1 + k*dt)` of water during each step.

Two independent tests characterize the defect without modifying production
physics:

* `storage_floor_unit` links the actual `BUCKETSIZE`, `Q_BASEFLOW`,
  `MSTATE_EQN` and `UPDATSTATE` routines and prescribes analytically
  integrated implicit Euler endpoint losses. Wet controls close to working
  precision; the dry controls must reproduce the predicted daily and
  cumulative gains in both upper and lower stores, with the parallel and
  single-reservoir architectures.
* `storage_floor` runs the actual FUSE executable in original physics with
  180 daily records of zero precipitation and PET, negligible percolation,
  no snow, no interception and no routing. It uses in-bounds parameters with
  fast linear baseflow recession to reach the historical storage floor
  well before day 121. The first ten balance intervals are a wet control;
  the last 60 compare the actual exported individual reservoir fluxes and
  states with the analytical floor prediction. WB2 basin-scale ledgers
  are also written. The per-reservoir diagnostic avoids cancellation in the
  much larger aggregate tension storage and scales the control tolerance
  with float32 export precision.

Run the new characterization tests:

```sh
ctest --test-dir cmake-build-wb1 -R '^storage_floor(_unit)?$' --output-on-failure
```

A PASS here means that **the specific known defect has been reproduced**,
not that the model conserves water. A failed execution or unexpected error
does not count as a successful reproduction. No generic CTest WILL_FAIL
or ignored exit code is used. Existing tests retain their original criteria.

The same original-physics fixtures have a strict conservation mode.
These invocations are expected to return nonzero because original physics
is intentionally unchanged (inspect the reported
residual rather than treating any nonzero exit as evidence):

```sh
bin/tests/storage_floor_unit --require-conservation
Rscript test/regression/storage_floor.R /path/to/new/wb3-strict \
    --exe "$PWD/bin/fuse.exe" --require-conservation
```

Keep the default original-physics CTest registration in characterization
mode. The separate differentiable zero-storage test below requires
conservation; it does not change these original-physics expectations.
Neither test establishes conservation for other configurations, adaptive
methods or differentiable physics; those are separate validation tasks.
The process test saves `status.csv` and, in each of `parallel/` and
`single/`, `reservoir_ledger.csv`, `tail_summary.csv`, `daily.rds`,
WB2 summaries, controls, logs and output NetCDFs. Temporary copied forcing
files are deleted after each run.

## WB3b.2a: constitutive-function boundary characterization

SAC lower-zone percolation (`perc_lower`) requires finite groundwater
capacity. The common model setup validates this for both physics modes,
before output files or optimizer callbacks are created. The permissible
lower architectures for this check are `tens2pll_2` and `fixedsiz_2`.
The historical model enumeration/IDs are unchanged. The four new
`sac_reject_*` cases in `physics_mode.R` require a nonzero exit and a
specific diagnostic for both unlimited architectures and both modes.
This does not expand the differentiable allowlist.

The native `constitutive_boundary_unit` calls the production
`MOD_DERIVS` and `MOD_DERIVS_DIFF` routines with explicit physical states.
It does not run Newton iterations, call `FIX_STATES` or apply a storage
floor. It exercises:

* All selectable original soil combinations, subject to the existing
  structural exclusions and the new SAC rule, and the active
  differentiable two-store configuration.
* Every corner of each original soil storage box, and one coordinate at
  a time at dry, nearly dry, interior, nearly full and full states.
  Test the single-store field-capacity threshold from both sides and
  legal unlimited groundwater above its reference scale.
* Nonnegative and finite fluxes, bounded saturated fraction, available
  PET, dry donor withdrawals, individual-store and layer balances, and
  capacity tendencies. Include fractional SAC demand at dry and full
  lower storage.
* Differentiable ARNO exponents 0.001, 0.25, 1, 2.127 and 3, drainage
  powers 1 and 2, multiple forcing combinations and a dry inward
  finite-difference Jacobian comparison.

### WB3b.2a power smoother (differentiable soil only)

The supported two-store path uses the normalized factorized softplus

`f = x*(s(x)/s(1))**(p-1)` with `s(x) = x + tau*log(1 + exp(-x/tau))`
and `tau = eps/log(2)`, so `s(0) = eps`. This replaces the quadratic
power smoother for the ARNO
deficit, total-water percolation and unlimited power baseflow. Inputs
are dimensionless. The physical domain is x >= 0, p > 0, eps > 0.
Groundwater may exceed its reference scale. The constitutive evaluator
expects admissible trial inputs and does not clamp states.
The shared experimental width `power_eps = 1e-6` needs further solver
and recession testing. A small width can make the ARNO slope very steep.
The optional exponent partial holds x and eps fixed. It does not include
derived parameter sensitivities such as the dependence of QBSAT on QB_POWR.

`smooth_power_unit` checks values, exact endpoints, linear identity,
monotonicity and state/exponent finite differences for 11 powers and
three widths. The boundary test checks the production fluxes and their
state derivatives, and checks direct exponent partials for ARNO,
percolation and baseflow by perturbing each production parameter while
holding derived parameters fixed. Full parameter tangents remain out of
scope. It requires zero differentiable area and capacity
defects. The original logistic residual is still characterized at each finite
state type. CTest checks
the boundary test completion marker to catch an early bare STOP.

### WB3b.2b evaporation smoother (differentiable soil only)

For upper-layer evaporation, let z = U/C_T, where C_T is the tension
capacity (FRACTEN*MAXWATR_1 for the single-state upper layer), and A is
the maximum evaporation rate (PET for the supported sequential scheme).
Define S(y) = tau*log(1 + exp(y/tau)), tau = eps/log(2), and

```text
M(z) = (S(1) - S(1-z))/S(1)
E = A*M(z)
dM/dz = sigmoid((1-z)/tau)/S(1)
dE/dU = A*(dM/dz)/C_T
dE/dC_T = -z*dE/dU
dE/dMAXWATR_1 = FRACTEN*dE/dC_T
dE/dFRACTEN = MAXWATR_1*dE/dC_T
dE/dA = M(z)
```

The normalized exponential soft minimum is smooth jointly in nonnegative
storage and positive capacities and width. M(0) = 0 exactly,
0 <= M(z) <= min(z,1), and M approaches 1 above field capacity.
Its saturation transition is dimensionless, with M(1) = 1-eps/S(1).
The trial width `evap_eps = 1e-3` gives a field-capacity deficit of about
0.1% of maximum ET. It is independent of `power_eps`; both widths use the
same softplus convention, eps = tau*log(2). The implementation evaluates
the softplus difference without subtracting nearly equal storage depths
at dry storage and uses bounded exponential arguments. No hard zero
clamp or separate flux derivative is needed. The legacy `sfrac` and
`dsfrac` functions are unchanged. Original FUSE, numerical integration,
storage correction, and the differentiable model allowlist are unchanged.

`smooth_fraction_unit` verifies bounds, monotonicity, exact dry value,
the field-capacity value, and state/width partials using five widths
(1e-6 through 0.1), with inward finite differences at zero. The production
boundary test checks upper ET and its state derivative across the existing
state grid, and verifies the above storage, capacity, tension fraction and PET
partials by finite differences at fixed physical states, including near
field capacity. These are constitutive partial checks, not a new model
parameter-tangent API. The boundary test now requires zero differentiable
dry-Jacobian defects in addition to zero area and capacity defects.
Lower-layer ET remains disabled in the supported unlimited groundwater
configuration; unsupported architectures have not gained derivative
support.

From the repository root (reuse the configured build, which writes
FUSE to `bin/` and native unit tests to `bin/tests/`):

```sh
cmake --build cmake-build-wb1 --parallel 8
ctest --test-dir cmake-build-wb1 -R '^(smooth_power_unit|smooth_fraction_unit|constitutive_boundary_unit|physics_mode|storage_floor(_unit)?)$' --output-on-failure
```

The same native test has a strict mode for the subsequent corrections:

```sh
bin/tests/constitutive_boundary_unit --require-admissibility
```

Strict mode still includes the original physics. Expect exit status 1
from the original capacity violations only (the default test still
requires zero sampled differentiable defects). Keep the full-step
regression separate.

This is a sampled soil boundary test, not a proof over all parameters,
nor a snow, canopy, routing, discrete integration or sensitivity test.
Those components retain their dedicated process/balance regressions.

### Differentiable solver diagnostics

```bash
bin/tests/solver_diagnostics_unit
ctest --test-dir cmake-build-wb1 --output-on-failure -R '^(solver_diagnostics_unit|physics_mode)$'
```

The native solver unit links the production implicit solver, state conversions,
bounds, clamp and linear algebra with a test-only manufactured RHS. It tests
an initially converged residual, a Newton update, backtracking, rejection
of a small update with an unclosed residual, convergence on the last
allowed iteration, stagnation, iteration exhaustion, conservative
fallback (including an invalid Jacobian or later nonfinite trial),
invalid input with no usable fallback, and reset on the next solve.
It verifies the flux ledger, returned tendency, and counters after
recovery. The physics-mode regression checks native NetCDF summaries,
a complete forced-fallback trajectory, and component water balance.

For the fixed-step differentiable solver, the existing diagnostic fields mean:

| Field in parameter NetCDF | Definition (lumped simulation) |
|---|---|
| `mean_nfuncs` | Mean number of RHS evaluations, including line-search, damped-trial and any primal-only recovery evaluations. |
| `mean_njacob` | Mean number of flux Jacobian evaluations, including the initial Jacobian. |
| `maxnum_iter` | Maximum number of Newton iterations actually attempted in any forcing interval; zero for an initially converged residual. Reset for each parameter evaluation. |
| `mean_accept` | One full forcing interval advanced, including conservative fallback. |
| `mean_reject` | Zero: no rejected temporal substeps; rejected line-search trials are not temporal rejections. |
| `mean_noconv` | Fraction of forcing intervals which did not obtain an implicit root and used conservative fallback. |

WB3b.3a strengthens the implicit residual convergence test, but retains
the WB3b.2c distinction between advancing an interval and converging to
an implicit root. Fallback intervals are logged with a cause, iteration
count, best residual merit and clamp flag. Only an unrecoverable invalid
input or absence of a usable finite fallback returns an error.
Original-mode instrumentation is unchanged. These definitions use
the existing native run aggregation (sums over active cell-step calls divided
by forcing interval count); they are per-interval averages for a lumped basin,
not per-cell averages for a distributed domain. The legacy time-series solver
fields still broadcast the most recent global scalars at output-chunk time;
use the native parameter summaries, not those fields, for stress diagnostics.

### WB3b.2c: zero physical storage bounds (differentiable soil only)

The original full-step update imposes a hard-coded fractional floor of
1e-6 independently of the 1e-8 Newton bound used in the stress fixture.
The differentiable solver bypasses that update and previously retained
only a fractional bound of 1e-8. This explains why much of the systematic
gain can disappear even while a smaller artificial bound remains.
The three-way experiment alone does not isolate the effects of solver
and constitutive changes.

Remove `fracstate_min` from the differentiable solver configuration
and from the bounds/clamp interfaces. The lower bound on water-depth
stores is zero, independent of capacity. The dormant signed exponential
groundwater coordinate retains its distinct lower safeguard. Original
physics, the original numerics reader and the original storage-floor
characterization are unchanged. Differentiable parameter output retains
`FSTATE_MIN` for compatibility, with value zero. Remove the obsolete
key from older differentiable TOML controls.

The bounds-aware power and evaporation laws introduced in WB3b.2a/b
already have finite state partials and exactly zero withdrawals at zero
storage. No additional constitutive smoother is required. To avoid a
numerical plateau at small positive depths, the solver now requires
relative residual closure for nearly empty stores at both convergence
exits, using the existing tolerances and 1 mm state-update normalization.
The lower active set blocks an outward step only at the actual bound.
WB3b.2c also corrected the former non-convergence fallback to restore
the fluxes of the selected RHS evaluation and to avoid treating the
unlimited groundwater reference scale as a physical capacity.
WB3b.3a retains this fallback, with stricter implicit root acceptance
and explicit diagnostic accounting.
These are differentiable integration corrections, not changes to the
original solver or to the constitutive equations.

```sh
cmake --build cmake-build-wb1 --parallel 8
bin/tests/zero_storage_unit
ctest --test-dir cmake-build-wb1 --output-on-failure -R '^(zero_storage_unit|solver_diagnostics_unit|physics_mode|smooth_power_unit|smooth_fraction_unit|constitutive_boundary_unit|water_balance(_unit)?|storage_floor(_unit)?)$'
```

* `zero_storage_unit` links the production differentiable constitutive
  equations and implicit solver. It checks both Jacobian columns at
  the dry corner and the inward partial on mixed dry/wet faces;
  three ARNO exponents, four percolation/baseflow exponents, and
  independent perturbations of ten adjustable soil parameters with
  derived quantities recomputed. Dry donor fluxes and their parameter
  partials vanish exactly. The parameter checks are constitutive
  finite differences against exact dry identities, not a new model
  parameter-Jacobian or trajectory-gradient API.
* It also checks rewetting, repeated recession, an analytical linear
  recession starting below the historical bounds, component water
  balance, and the standalone conservative clamp at zero, in working
  precision.
* `solver_diagnostics_unit` verifies iteration exhaustion, conservative
  recovery with the corrected state/fluxes and diagnostic counters under
  the revised WB3b.3a contract. `physics_mode` checks a native dry/rewet
  simulation, the exported storage and balance, the zero metadata
  value and rejection of the retired TOML key.

The original floor and strict original admissibility tests continue to
characterize known original-mode defects. The new conservation checks
are specific to the active differentiable two-store soil configuration.

### WB3b.3a: implicit residual convergence and conservative fallback

```sh
cmake --build cmake-build-wb1 --parallel 8
bin/tests/solver_diagnostics_unit
ctest --test-dir cmake-build-wb1 --output-on-failure
```

For a coupled state vector, define the implicit Euler residual as
r = S_new - S_old - dt*f(S_new). A trial is a converged implicit root
only when 0.5*sum(r**2) < err_iter_func and the WB3b.2c relative residual
guard holds in each store with scale below 1 mm. The scale is
max(abs(S_old), abs(S_new), abs(dt*f(S_new))) and the relative tolerance
is min(sqrt(2*err_iter_func), err_iter_dx). Exact zero residual satisfies
the relative test at zero scale.

The criterion is shared by the initial and all updated iterates,
including the last allowed update. Small steps alone cannot certify
convergence. Stagnation, iteration exhaustion and invalid numerical
evaluations trigger conservative recovery when a finite RHS is
available. The solver retains the best residual evaluation and its
matching fluxes, forms an explicit endpoint using that tendency, and
applies the existing conservative clamp. The returned state, fluxes
and tendency reflect this recovered interval. NUMSUB_ACCEPT=1 and
NUMSUB_NOCONV=1 distinguish recovery from convergence. The fallback
is not an implicit root and its derivatives are not supplied by the
implicit-root formula; the incoming derivative workspace is restored.
Invalid input or absence of a usable finite fallback remains an error.
The Newton direction, trial projection, line search, 100-iteration
limit, forcing interval and tolerance defaults are unchanged.
Original physics and the constitutive equations are unchanged.

The manufactured solver regression exercises the full coupled Newton
system against known exact solutions and independently assembled
component residuals, without another numerical solver:

* Nonlinear SAC-like percolation enhancement by dry lower storage,
  with a manufactured exact two-store endpoint of (20, 30) mm.
* Three-state bidirectional exchange, with a manufactured exact
  endpoint of (20, 30, 40) mm.
* Conservative recovery for stiff percolation with feedback,
  including the corrected component water balance, returned state,
  tendency and diagnostic counters.

These fixtures validate the numerical solver with feedbacks and more
than two states, but do not enable SAC or canopy physics. The
fallback's flux-correction bookkeeping remains structure-specific;
extend it and its ledger checks when adding new stores or fluxes.

Independent numerical solver and integration-accuracy comparisons
are deferred to WB3b.3b (SUNDIALS). The manufactured solutions,
zero-storage, constitutive, water-balance, physics-mode and stress
regressions remain the verification suite for WB3b.3a.

### WB3b.4 numerical convergence

Run from the repository root with a SUNDIALS-enabled release executable
and the existing R regression dependencies (ncdf4 and jsonlite).

```bash
b="$PWD/cmake-build-wb3b4-ON"
ctest --test-dir "$b" -R '^soil_convergence$' --no-tests=error -V
out="$HOME/data/fuse/convergence/wb3b4-$(date +%Y%m%d-%H%M%S)"
Rscript test/regression/soil_convergence.R "$out" --exe "$b/bin/fuse.exe"
```

The output directory must be new. Allow about 200 MB. The quick CTest
uses the storm case through eight substeps. The full run uses 45 fresh
processes for CAN_05BB001 with a single parameter set per configuration.

* **storm** uses 180 synthetic days with storms, drying, snow and gamma routing.
* **pulse** uses 180 synthetic days with a single pulse, no snow and no routing.
* **field** uses the 8,400-day forcing record (1987 through 2009) with snow
  and gamma routing. Errors cover the full simulation, including initial
  conditions and spin-up. This is a numerical comparison within FUSE.
  Observed discharge is not the reference.

For each configuration the runner verifies matching forcing and band files,
time coordinates, physical parameters, snow storage and effective precipitation.
Snow and routing operate once per daily interval. Each Euler substep sees
the same effective precipitation and PET rates. For other runs, enable
refinement in an existing differentiable implicit Euler configuration with
the integer key `euler_substeps = 8` in `[differentiable_solver]`. The default
of one preserves the original solver and conservative recovery. Above one,
a failed or recovered substep invalidates the interval and stops the run.
The experiment also rejects any recovery in the single-step runs.
The substep amounts are summed before conversion to mean rates. Saturated
area is an endpoint fraction. No sensitivity of the composite map is supplied.

| Series | Settings |
|---|---|
| native | Daily backward Euler with the usual Newton controls |
| BE1 through BE64 | 1, 2, 4, 8, 16, 32, 64 equal steps per day, half squared residual threshold 1e-20, increment tolerance 1e-12 |
| BDF5 through BDF11 | CVODES relative tolerance 1e-5 through 1e-11 by decades, both absolute tolerances 0.01 times the relative tolerance in mm |

Read `summary.csv` for the five primary variables and `errors.csv` for all
state, water rate and area comparisons. All RMSEs use BDF11 as the numerical
reference. Daily RMSE uses BE1. The observed order is log2 of the preceding
RMSE divided by the current RMSE. The summary reports the final halving.
The independent double-precision linear recession check in `zero_storage_unit`
compares the discrete solution, accumulated discharge and continuous solution.

The fixture checks require strictly decreasing Euler RMSE and final order
between 0.8 and 1.2. Reference movement (BDF10 vs BDF11) must be below 1%
of the finest Euler RMSE. The default BDF error (BDF8 vs BDF11) and Newton
control effect (native vs BE1) must each be below 5% of that RMSE.
Zero differences may reflect Float32 NetCDF rounding. These are fixture
acceptance criteria, not general error guarantees.

`work_balance.csv` reports solver work, elapsed seconds per process and
upper and lower storage residuals reconstructed from Float32 daily data.
The first interval lacks a saved starting state and is excluded from the
balances. Each maximum absolute residual must be at most 0.001 mm.
CVODES error-test failures count retries, not Euler fallbacks. Timings
include file I/O and process startup and are unsuitable for speed claims.
`convergence.pdf` shows the Euler refinements. `plan.csv`, `environment.txt`,
controls, logs and NetCDF files retain the run evidence. A successful run
writes `status.txt` containing PASS. On failure inspect the last scenario
and solver printed by the script and its log before repeating in a new directory.
