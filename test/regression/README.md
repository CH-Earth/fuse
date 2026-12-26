# FUSE forward regression tests in R

The R scripts run the unmodified serial Fortran executables. The only R package dependencies are ncdf4 and jsonlite. The 36 experiment definitions in cases.json are unchanged from the Stage 1 distribution. Read the technical report in FUSE_stage1_report.md for the original baseline, scientific rationale and known discrepancies. Use the commands below for this version.

## Selecting a CMake build

Modern FUSE uses CMake, with intermediate files in `cmake-build/` and the
serial executable in `bin/fuse.exe`. To build manually from the repository root:

```bash
cmake -S . -B cmake-build -DCMAKE_BUILD_TYPE=Release
cmake --build cmake-build --parallel 8
```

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
- PASS means the applicable checks passed. FAIL is unexpected and the runner exits nonzero. XFAIL identifies the legacy phase-threshold loss, the direct swe_tot output stop or the known final-chunk-only output. FIXED identifies the independently checked modern phase correction against the historical phase-loss baseline (only that fixture may change). A change in these failure signatures requires review. An empty errors.json does not mean all physical checks passed.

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

analyze.R RUN [NEW_REPORT_DIRECTORY] creates a separate report, defaulting to RUN-report. It works with both modern-only and paired runs, including the archived Linux directory. It writes diagnostics.pdf, checks.json and applicable CSV tables. Water and land budgets use beginning-of-day stores, hence omit the final flux. Land balance uses the Stage 1 precipitation gradient 1.732 per km. The canopy case lacks all necessary canopy outputs and is excluded from the land budget. The independent gamma check uses the Stage 1 delay of 1.823 days. The field KGE check uses records 731–4413. Revise these diagnostics if adding cases with different timing, gradient or delay. Synthetic observation scores have no physical interpretation.

The full report includes event totals, paired state and flux comparisons, parameter correspondence, time-step refinement and physical checks. The modern phase test should deliver exactly 45 mm as rain; the untouched legacy executable and historical archives demonstrate the 45 mm loss. The no-snow pulse should deliver all 45 mm. The report checks bypass identities, matched inputs, shared parameter exports and monotone Euler convergence. The runner and report deliberately distinguish reproduced defects from scientific acceptance.

## Validation of this R port

Tested on Linux with R 4.5.0, the original binaries and Stage 1 Linux archive. All 31 paired cases ran, 32 modern daily records repeated exactly, the four output failure cases reproduced, and the phase-loss test reproduced in both versions. All original exported series matched the archive apart from recomputed modern basin SWE, whose maximum difference was 2.274e-13 mm. An independent strict fast rerun passed. A one-value perturbation in a disposable R baseline failed the strict check and identified q_routed. macOS execution is still to be verified locally.

## Stage 2.1: explicit physics selection

Append an optional final record to the existing `fuse_zNumerix.txt` (after
the 18 existing numerical settings):

```text
0      ! Physics mode (0=original; 1=differentiable)
```

Omitting it selects original physics, preserving existing 18-record files.
Set the value to `1` only for experimental differentiable forward tests. Blank
lines and `!` comments around this final decision are accepted. Only the
integer tokens `0` and `1` are allowed; malformed and duplicate records fail.
No new TOML key is needed. The CLI run mode (def, idx, opt, sce) is independent
of the physics family. The effective selection is printed once during setup and
written as the `physics_mode` global attribute in both NetCDF files (when created).
Invalid selectors and unsupported differentiable combinations fail before model
output is created, with a nonzero exit status.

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
original parity, comment/blank record handling, repeatable differentiable dispatch, rejection tests, parameter
replay and a single SCE callback. It separately records the existing F02
no-snow rainfall loss and SCE output-handle finalization as XFAIL. The full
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
accumulation and melt on flat bands. Beginning-of-day soil storage changes,
ET and generated runoff are checked against effective precipitation.
For these particular float32 output fixtures the ledger tolerance is
1e-4 mm; this is not a general solver-convergence or gradient guarantee.
The full original-physics regression should match a corrected Stage 2.2a
reference exactly except for the historical XFAIL cases. Continue to retain
the earlier original baseline; do not overwrite it.
