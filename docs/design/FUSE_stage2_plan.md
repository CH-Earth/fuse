# Differentiable FUSE v2 — Stage 2: forward-model correctness

**27 December 2026 · Task 2.11 Stage 2 closeout**

Status: Stage 1 and Tasks 2.1–2.4a, 2.6, 2.8a–2.8c, 2.9,
2.10 and 2.10a are implemented and tested. Tasks 2.5a, 2.5b and 2.7
are intentionally skipped by owner decision to preserve original FUSE
behavior. The owner committed and pushed Task 2.10a and cleaned the
branch history, separating the SUNDIALS audit and CENTURY preprocessing
onto their own branches in the fork. The cleaned source is
`83754f950fa7af750c4272347992d86048150be2`; the owner reports
14/14 CTest tests passed on macOS on that revision. See Task 2.11
for exact-commit verification, reference capture, and the disposition
of the remaining audit findings. Task 2.11 verification and versioned
Linux reference capture are complete. Stage 2 is a scoped
forward-regression milestone, not a certification of all equations, solver convergence,
physical conservation, derivatives, MPI or thread safety.
This note distinguishes the user's Stage 2 task numbering from the
roadmap in design revision 0.2 (where this work is part of Stage 1,
forward correctness).

## Provenance (historical Task 2.1 checkpoint)

- Fork branch `feature/differentiable-v2`, fetched at
  `4e05c3dc13c833fafb21cb3dad920d9d0656433d`. Clean before edits.
- Stage 1 modern executable: `cd927835450192d2f1849c66f3abf95ced2dc6a3`.
  Legacy: `3df37245c30a9ec7227d92b7ff33242ab937f862`. From the baseline
  commit to the fetched branch only the audit and R framework were added.
- Submodules: mizuRoute `28514dea3fd28a2f820c7ecaa9014f820c1bb220`;
  toml-f `28f4601fe0992ed17a6b97e230a61289f56bcd8e`.
- Technical audit: `docs/design/Differentiable_FUSE_v2_audit.md`, particularly
  §§4–5, 7–10 and finding F01. Stage 1 report and native R full-run baseline
  recovered from the earlier Stage 1 workspace. Original NPZ and R baselines
  left intact. The strict comparison uses the native Linux R run to avoid
  differences in the final digits of reconstructed SWE due to summation order.
- Design revision 0.2 in Library is newer than revision 0.1 in the fork
  and uploaded staging source. Reviewed 0.2 §§4.1, 5.4, 6.1–6.2, 9–11.
  The commit named “revise design specification” actually added only the
  audit (verified git diff). Synchronize revision 0.2 to Git separately;
  do not replace or silently amend the older repository document in this patch.

## Implementation sequence and acceptance gates

| Task | Scope and dependencies | Targeted evidence and required decisions |
|---|---|---|
| 2.1 | F01, explicit physics selection in run configuration; validation after numerics and structure selection; provenance. | Original default/explicit parity, deterministic experimental differentiable dispatch, invalid mode and compatibility rejection, shared evaluation interfaces. |
| 2.2a | F08, original phase threshold, `physics_orig/update_swe.f90`. | Below/above/equal and adjacent representable values; flat and elevation-dependent bands; rain-on-snow and snowfall/melt; area-weighted input closure. Choose equality convention before coding: recommended snowfall for T<PXTEMP and rain otherwise, preserving all other branches. |
| 2.2b | F02, effective rainfall to work flux in `physics/physics_diff.f90`, `physics_orig/qrainerror.f90`. Depends on 2.1. | Match 45 mm input to 45 mm effective precipitation with unit multiplier/no snow/no canopy, then trace soil and generated flow. Verify zero rain and positive PET, snow path and rainfall correction orders. Interception is currently unsupported in diff mode; do not invent new canopy equations. |
| 2.3a | Direct SWE metadata and output in `util/metaoutput.f90`, `netcdf/put_output.f90`. | Direct basin area-weighted SWE versus independent band sum; confirm state time/units and rounding. Preserve band variables. |
| 2.3b | Chunk file lifecycle, offsets and carry in `netcdf/def_output.f90`, `netcdf/put_output.f90`, `driver/fuse_evaluate.f90`. | Full record vs chunks 1, 7, 31 plus partial final chunk and snow/routing history. Check time bounds, state/flux/metric parity separately. Check SCE finalization in a logically separate change; it also involves output handle ownership. |
| 2.4a | **Implemented; Linux and macOS verification passed:** physical simulation and evaluation window selection in `runtime/get_time_windows.f90`, input observation alignment and explicit migration of existing modern controls. | Start-inclusive/end-exclusive physical bounds, rejection of off-grid dates; daily/subdaily, leap/year boundaries, partial observation evaluation windows, offset observation axes and chunk parity. Historical equivalent trajectories and statistics exact. See checkpoint below. |
| 2.5a | **Intentionally skipped (owner decision):** Per-step solver diagnostics in `runtime/ode_int.f90`, `runtime/fuse_solve.f90`, `runtime/run_statistics.f90`, `util/varextract.f90`. | Fixed/adaptive methods, multi-substep and nonlinear cases; per-step counts/aggregate sums and max iterations, chunk parity. Distinguish per-cell and per-interval diagnostics. |
| 2.5b | **Intentionally skipped (owner decision):** F07: original adaptive Euler reads unassigned STATE1_LO. | Reject explicit/implicit Euler with adaptive control before integration; keep other supported combinations unchanged. Stage 2.1 already rejects non-fixed implicit Euler in the differentiable path. |
| 2.6 | **Implemented; Linux and macOS verification passed:** Objective arithmetic in `runtime/metrics.f90` and `runtime/run_statistics.f90`, observation mask and transforms (F09). | Pearson uses consistently normalized sample or population covariance and variance; independent R examples for KGE/KGEP/NSE, transformed and missing series, constant series, exact matches. Explicit invalid scores; fixed-parameter states/fluxes unchanged. |
| 2.7 | **Intentionally skipped (owner decision):** Minimum storage and water balance; state initialization, `runtime/fuse_solve.f90`, `physics_orig/fix_states.f90`, `solver_orig/limit_xtry.f90`. | Dry-down, sustained drainage, isolate projections/limiters/round-off with ledger. Do not remove numerical floors or introduce new state solution method without separate decision. |
| 2.8a | **Implemented; Linux and macOS verification passed:** F04 (evaluation lifecycle subset), reset hillslope-routing queue between independent evaluations in `prelim/qtimedelay.f90`. | Same parameter repetition and A/B/A with a nonempty queue; fresh SCE replay scores for both physics modes, full/chunked runs, gamma/bypass; exact unaffected trajectories, unchanged equations. |
| 2.8b | **Implemented; Linux and macOS verification passed:** F04 spatial queue isolation in modern original and differentiable physics. | Per-cell direct convolution and exact independent-cell parity; reordered/masked HRUs and grids; chunk and repeated-calibration parity; unchanged gamma/bypass equations. |
| 2.8c | **Implemented; Linux and macOS verification passed:** F17 routing horizon guard; restore historical retained-length cap and clean initialization-error forwarding. | One-bin and final-bin cases, horizon exhaustion, existing minimum-mass rejection, full impulse and queue-inclusive depth balance, both physics modes and chunk parity. Unchanged thresholds, gamma normalization and routing equations. |
| 2.9 | **Implemented; Linux and macOS verification passed:** F14 SCE callback target lifetime; add TARGET to three modern SCE driver dummies. | Sequential A/B/A context identity, mutation and cleanup; non-TARGET caller; 254 checks Release/Debug; diagnostic compile contract; unchanged actual optimizer scores, vectors, ASCII logs, and model trajectories. |
| 2.10 | **Implemented; Linux and macOS verification passed:** F22 differentiable snow band-area validation during setup. | Existing 1e-6 active differentiable snow area-sum requirement, original reader 1e-2 unchanged, reject invalid inputs before output with nonzero status, both layouts/precisions and chunk parity, no snow equations or area normalization. |
| 2.10a | **Implemented; Linux and macOS verification passed:** Move physics selection and differentiable solver controls to TOML; restore GETNUMERIX as the legacy-only reader. | No legacy file dependency in differentiable def/idx/opt/sce; historical original and matched differentiable trajectories unchanged; actual solver metadata; prior reference data retained. |
| 2.11 | **Complete (verified native reference):** Stage 2 closeout and versioned reference capture. | Exact cleaned revision, Linux and owner-reported macOS verification, independent strict reference replay; preserve historical data and document remaining audit findings. |
| Further audit checkpoints before certifying forward foundation | F03 original canopy carry remains open; F05/F06/F13 accepted-step, ARNO and clamp issues, and other unresolved findings in the Task 2.11 register. | The conservative two-store solve and endpoint law are separate scientific/numerical design stages under revision 0.2; do not conflate physics selection, regression parity, or solver configuration with solver correctness. |

For each change capture a reproducing test, state expected changed variables
and domains before running, implement smallest correction, run fast then full
strict native baseline, analyze intentional differences and independent physical
criteria, and record the results. For intentional physics changes, retain
historical XFAIL evidence and promote only affected tests after review; version
new reference data, never overwrite Stage 1. No new reference required for 2.1
because existing original numeric data agree exactly. Any new test expectation
for experimental diff physics must be distinguished from a certified baseline.

## Task 2.1 — decision and implementation

Historical record: the nineteenth numerics record described below was
superseded by Task 2.10a; the current selector is TOML `[model] physics_mode`.

Previously `model_numerix%diff_mode` was uninitialized and only read in
`advance_one_cell`. The archived executable happened to place it in
zero-filled BSS, hence selected original. The current numerix reader consumes
only 18 settings and silently ignores a subsequent physics-mode record.
An implicit solver choice cannot identify which equations are used: both
families can use implicit Euler.

After review, the optional final record (number 19) of the existing
`fuse_zNumerix.txt` is the sole user-facing physics selector:

```text
0      ! Physics mode (0=original; 1=differentiable)
```

The supplied example files and Stage 1 regression fixtures remain unchanged so the default is continuously tested. The reader explicitly defaults to original for existing 18-record files,
skips blank and !-comment records, and accepts only the complete tokens
0 or 1. Malformed or duplicate trailing records are errors, rather than
silently falling back to the default. GETNUMERIX returns the resolved name
directly into `info%config%physics_mode`. No mutable numerical-module selector
remains. There is no TOML key, CLI override or translation from solver choice.
The common evaluation carries the same read-only configuration for
def, idx, opt and SCE's callback. Setup validates before writing parameter or
trajectory outputs. Selected mode is recorded once in the log and in the
`physics_mode` NetCDF global attribute (both files when created). Setup
errors now return nonzero via ERROR STOP, also for existing unrelated setup
failures; this is an intentional reliability change, not a hydrological change.

Differentiable execution uses the existing full-forcing-step backward Euler
implementation of R(x)=x-x_old-dt*f(x). It requires analytical state partials
even for a forward-only calculation. The initial allowlist is configuration B
in revision 0.2: multiplc_e, onestate_1, unlimpow_2, arno_x_vic, perc_w2sat,
sequential, intflwnone, no_intrcep. Snow and delay can be selected for
experimentation. Fixed implicit Euler (2,0) is required and max step must be
at least the forcing interval. All other original solver settings are
unchanged. Some original numerical controls are not consumed by the existing
diff solver; this work does not make them effective. In particular the
differentiable solver remains experimental: no promise of conservation,
analytical derivative correctness, distributed independence, or convergence.
The restrictive allowlist is deliberate until further combinations are
verified; not a permanent restriction on the model design.

Files:
- `src/types/info_types.f90`, `src/prelim/getnumerix.f90`, `src/driver/setup_domain.f90`: config and numerix parser; TOML parser unchanged.
- `src/share/model_numerix.f90`, `src/driver/fuse_evaluate.f90`: eliminate implicit selector and dispatch directly from config.
- `src/driver/setup_model_definition.f90`, `src/driver/fuse_driver.f90`: setup validation and failure status.
- `src/netcdf/def_params.f90`, `src/netcdf/def_output.f90`: provenance.
- `test/regression/physics_mode.R`, `run.R`, `README.md`: new targeted tests, preservation of existing case definitions, documentation.

## Verification

Built with the previous serial Linux GNU Fortran 14.2 toolchain, same -O3
and pinned external modules, R 4.5.0, ncdf4 1.23, NetCDF 4.9.3.
No hydrological equations, forcings, model parameters or solver algorithms
changed. Anticipated: zero differences in all original numeric series and
parameter/statistic variables. New global metadata does not imply changed
hydrology.

| Test | Result |
|---|---|
| Pre-change executable | Ignores a trailing explicit 1 and runs original physics; no effective-mode echo. |
| Fast native R strict regression | 15 PASS, 0 FAIL, 0 DIFF. |
| Full native R strict regression (36 configs; 72 modern executions including repeats, 31 legacy) | 92 PASS, 11 XFAIL, 0 FAIL, 0 DIFF. All expected historical failure signatures reproduced. |
| Targeted mode tests | 28 PASS, 2 XFAIL, 0 FAIL. Default and explicit original bit-exact numerical arrays/parameters; repeated diff trajectory exact; idx and opt replay exact. Invalid numeric/text/null/real/duplicate selectors, forbidden TOML key, solver and substep combos, stores and interception rejected before output with nonzero status. Blank and comment records preserve the intended trajectory. |
| Revised numerix vs superseded TOML patch | Exact daily arrays and parameter/statistic outputs for default original, explicit original, differentiable, repeat, and differentiable pulse. |
| SCE one-call callback | Differentiable objective agrees with opt replay to within 1e-5; initial point KGE approximately -7.259214 (synthetic observations, not a skill assessment). |
| Independent R analysis | Original pulse 45/45 mm; phase failure 45/0 mm unchanged in modern and legacy. Archived mass-balance issues and KGE correlation convention reproduced. |

The fast/full suite uses the Stage 1 native R directory from the prior run,
whose executable and compiler provenance are in the evidence. Historical
NPZ comparison was already done in Stage 1; native R exact agreement avoids
tolerance changes. On the 180-day same-tuple power fixture, max absolute
original versus experimental differentiable differences are 0.01107788 mm
upper water storage, 0.02465820 mm lower water storage, 0.003650665 mm/day
generated runoff and 0.001354218 mm/day effective precipitation. These
differences reflect selecting existing different equations and implementations,
not new physics introduced by this patch. Do not use them as accuracy claims.

### Updated discrepancy register

| Finding | State at checkpoint | Next action |
|---|---|---|
| F01 implicit mode | Corrected and tested | Review/accept selection contract. |
| F02 work rainfall | **Verified**: explicitly selected diff mode receives 45 mm rain but records zero effective rain, while original transfers 45 mm. XFAIL in added test. | 2.2b, correct transfer only. |
| F08 phase equality | 45 mm lost in both historical implementations (legacy and modern original). | 2.2a, exhaustive hard partition. |
| Chunk loss | 1, 5, 25 surviving dates (chunks 1, 7, 31). | 2.3b. |
| Direct total SWE | Exact writer STOP reproduced. | 2.3a. |
| Time boundaries | Historical time window preserved. | 2.4. |
| F07 and per-step diagnostic broadcast | Historical behavior preserved; limitations remain. | 2.5a/b intentionally skipped. |
| KGE covariance normalization, F09 | Independent Pearson KGE -0.17766349 vs pre-2.6 convention -0.17771367 for field anchor. | 2.6 corrected on modern branch; legacy reference preserved. |
| Storage floors | Residual associated with minimum states -1.64295 mm (PRMS), -0.19491 mm (SAC), unchanged. | 2.7 intentionally skipped. |
| SCE output handle | One callback computes valid objective, but program prints Closing output file and returns before Done in both prior original and new diff executable; XFAIL. | Separate lifecycle correction under 2.3b, verify error and finalization. |
| F04 evaluation history | Queue retained water when allocation was reused. 2.8a resets it for each independent evaluation. | F04 spatial isolation corrected separately in 2.8b. |
| F03/F14/F22 etc. | Not corrected or newly certified. | Further audit checkpoints as above. |

## Local Mac reproduction and Git review

Apply the supplied patch on a clean working tree at the base revision (do not
apply over local unrelated edits). The current branch is a fork branch, not
upstream. From the repository root:

```bash
git status --short --branch
git rev-parse HEAD
git -c core.whitespace=cr-at-eol apply --check /path/to/FUSE_stage2_task2_1_numerix.patch
git -c core.whitespace=cr-at-eol apply /path/to/FUSE_stage2_task2_1_numerix.patch
git diff --stat
git status --short

export FUSE_REG="$HOME/data/fuse/regression"
stamp=$(date +%Y%m%d_%H%M%S)
rm -f build/generated/fuseversion.inc
make -C build all
Rscript test/regression/physics_mode.R "$FUSE_REG/runs/mode_$stamp"
Rscript test/regression/run.R "$FUSE_REG/runs/fast_$stamp" \
  --legacy "$HOME/models/fuse-legacy" --reference "$FUSE_REG/reference/mac/original"
Rscript test/regression/run.R "$FUSE_REG/runs/full_$stamp" --full \
  --legacy "$HOME/models/fuse-legacy" --reference "$FUSE_REG/reference/mac/original"
Rscript test/regression/analyze.R "$FUSE_REG/runs/full_$stamp"
```

Use a reference containing both implementations and all requested cases; omit
the legacy option if that reference only contains modern. If the Mac original
reference is fast-only, first use strict fast and the full native Linux archive
with --compare for diagnostic coverage, not an unapproved full native baseline.
No Mac execution occurred here. This is a replacement patch for the clean starting revision, not an incremental patch over the superseded TOML proposal. No commit, push, upstream change, or reference
promotion occurred. Suggested commit message after review:
`Make FUSE physics pathway selection explicit and validate supported configurations`.

### Task 2.2a checkpoint

Original snow partition: retain strict snowfall below PXTEMP and assign
equality to rainfall. The new four-case independent precipitation/SWE ledger
checks threshold-adjacent float32 temperatures, flat and mixed bands,
multiplicative and additive corrections, accumulation, rain-on-snow and
melt. All four fail with the Task 2.1 executable; all four pass after the
one-line correction (maximum ledger residual 1.51e-6 mm). Preserve historical
references and the legacy phase XFAIL; the corrected modern phase case is
explicitly identified as FIXED only against the known historical signature.
No change to differentiable snow or the legacy executable.

### Task 2.2b checkpoint

F02: the no-snow differentiable branch previously called QRAINERROR,
which reads/writes legacy globals rather than the active work structure.
Use the active work forcing, multiplicative adjustment and effective
precipitation flux directly. The supported options are unchanged.
The snow-enabled differentiable path does not change. The unit multiplier
test delivers 45 mm effective rain, with 21.92960 mm combined soil-storage
increase and 23.07043 mm generated runoff on the pulse day (float32 output
ledger residual -3.81e-5 mm). The 1.001 multiplier delivers 45.045 mm;
zero-rain/positive-PET and snow-enabled controls pass and are unchanged.
The new ledger tests fail only the two no-snow rainfall cases on the
Task 2.2a executable and pass all four after this correction. The
soil-water ledger is checked independently across the 179 complete
intervals in these fixtures. No claim is made about other configurations,
general solver convergence, or parameter derivatives.

Stage 2.2a historical full suite: 93 PASS, 1 FIXED, 9 XFAIL, no FAIL.
Retain the historical reference; use an independently reviewed corrected
2.2a run for strict parity checks when testing 2.2b.

Stage 2.2b strict full regression versus Stage 2.2a: 94 PASS, 9 XFAIL,
no FAIL or numeric differences. Fast suite: 15 PASS. Physics-mode suite
(with added additive-error rejection): 30 PASS, 1 XFAIL (SCE finalization).
The four phase-boundary tests still pass exactly. Independent before/after
daily and parameter-file comparisons show no change except the no-snow
rainfall pulse and its simulation statistics. Linux/gfortran 14.2; Mac
verification remains to be run by the repository owner.

### Task 2.3a checkpoint

Classify basin `swe_tot` as VAR_BASIN (x/y/time) rather than VAR_BAND and
explicitly initialize the basin snow state to zero with the model states.
The existing canonical beginning-of-interval state and band values are
otherwise unchanged. Four targeted executions (original/differentiable,
snow/no snow) all reproduce the writer stop before the fix and pass after.
Maximum direct-versus-area-weighted band discrepancy: 4.89e-6 mm, within
float32 output rounding. Full historical direct-SWE cases are independently
compared to anchor and its repeat; the historical reference remains intact.

### Task 2.3b checkpoint

Task 2.3a full regression: 96 PASS, 7 XFAIL, no FAIL. Both direct SWE
cases now pass against independent anchor-based equivalence.

Time-series output previously opened the same classic NetCDF file for
each chunk without closing the previous handle. Retain one handle from
the first chunk to driver finalization (ownership cleanup in 2.3c);
write only active slices for observation and reach outputs. In original
and differentiable hillslope-routing tests, the previously incomplete
1/7/31 chunk records now all contain 180 dates, with exact physical,
snow, routing, time-bound, parameter and summary-statistic arrays.
The six solver-diagnostic output variables still broadcast chunk-end
values. Verify this exact pattern independently with chunk1, and retain
per-step diagnostic correction for Task 2.5a. No new scientific claims
about distributed routing or solver convergence follow from these tests.

The bundled original-physics mizuRoute fixture (52 reaches, 180 dates)
also reproduces the three incomplete chunk outputs before the change.
After the fix all four targeted runs (full, 1, 7, 31) pass with exact
reach/runoff/observation/time arrays and parameter/statistic exports.
This is a specific bundled fixture, not a general distributed correctness
certification. Full paired suite: 102 PASS, 1 legacy phase XFAIL, no FAIL.

### Task 2.3c checkpoint

The stale global NetCDF ID was shared by time-series, parameter and
statistics file definitions. The driver attempted to close it even when
the time-series writer was never invoked (SCE or disabled output). Each
definition now owns a local ID and checks end-definition/close errors.
FUSE_EVALUATE owns its optional trajectory handle for the evaluation,
passes it to the chunk writer, then closes it on success or a returned
time-loop error. The driver owns hydromet close and reports evaluation
or hydromet-close errors via nonzero exit status. No change to physics,
calibration policy (SCE still disables time-series output), or numerical
methods.

The 10-case targeted finalization test covers original/differentiable
forward output on/off, one/three-callback SCE, and negative rain after
seven completed dates. The pre-fix binary passes only output-enabled
forward runs; the final binary passes all ten. No-output runs have
identical evaluation statistics; the two injected errors now exit
nonzero with exactly seven readable output dates. Physics-mode suite:
31 PASS, no XFAIL. Existing direct SWE, hillslope and mizuRoute chunk,
phase and effective-rain tests all pass. Independently compared 93 daily
series or parameter/statistic file pairs exactly across Stage 2.3.

Final full paired suite: 102 PASS, 1 historical legacy phase XFAIL, no
FAIL or numeric differences versus the corrected Task 2.3b reference.
Fast paired suite: 15 PASS. Build and testing on Linux/GNU Fortran 14.2
against the exact previously tested Task 2.2b source tree; Mac verification
remains with the repository owner. A fresh remote query failed TLS
certificate verification, so the current remote revision was not retrieved.
The three patches are incremental and their application was checked
against the saved Task 2.2b source; no commit or push performed here.


### Task 2.4a checkpoint — physical simulation and evaluation interval selection

**Decision.** A model or observation interval is represented by its
NetCDF lower and upper time bounds. A control window is [start, end):
the first selected model record starts at the requested start and the
last selected model record ends at the requested end. Internal record
indices remain 1-based and inclusive. The requested window must be
nonempty, within forcing coverage and aligned with its actual boundaries.
Evaluation must be a subset of simulation; spin-up precedes scoring.
Do not select nearest midpoint records, round a boundary to a timestep,
or add a row at the exclusive end. The approved output convention is
unchanged: timestamps at the midpoint, flux/forcing for that interval,
and state at its start.

**Source provenance and scholarship.** Fresh read-only checkout of
`martynpclark/fuse`, branch `feature/differentiable-v2`, at full
`9a5560a2e39ab04a0c7b9cc79ff5d58665fd6a19`; submodules mizuRoute
`28514dea3fd28a2f820c7ecaa9014f820c1bb220` and toml-f
`28f4601fe0992ed17a6b97e230a61289f56bcd8e`. The subsequently uploaded
Stage 2.3 archive exactly matches all 336 tracked regular files in the
clean checkout (SHA-256 byte comparison, no extra files); the accompanying
commit and submodule manifests agree. The original staging archive at
`d076d9864e53ea2addd55be31d21497a8b8e2928` and draft diff were reviewed
as historical evidence only, not used to build or applied.

The uploaded design revision 0.2 §§3, 7–9 requires equivalent observation
and forcing periods, explicit warm-up/masks/aggregation and separate
scientific changes. Clark et al. (2008), §6.1, separates 1979 spin-up from
1980–1990 calibration and compares model structures under the same protocol.
Thébault et al. (2026), §§2.5, 3–4, distinguishes calibration and
evaluation in model selection; period errors can contaminate structural
comparisons. Ogden et al. (2026), §§2.3–2.4, motivate explicit temporal
metadata for interoperability and retaining model-specific numerical
methods. The FUSE refactor draft §4.3 defines the time axis as an explicit
setup product; the audit §§3, 7–10 and the toy model's `model.R` (states
saved before advancing) support preserving the trajectory staggering and
not changing process laws. No derivative, solver, routing, snow, or
store equation is changed; no design-spec revision is silently synchronized.

**Audit and reproduction.**

| Code path at Stage 2.3 | Finding and verification |
|---|---|
| `runtime/get_time_windows.f90`: read/convert bounds, build Julian axes, map dates, validate windows, map observations | Bounds were already authoritative for derived midpoints and output, but date selection used `minloc(abs(jdate - date))` on the midpoints, compared range to first/last midpoints, and permitted start=end. A full-coverage request was rejected, interior requests selected the wrong count/records, off-grid start/end and off-by-minute requests were silently accepted, and an empty window ran one record. |
| `util/time_utils.f90` / time-window reference conversion | Old date extraction kept only hours, did not validate Gregorian dates, and could ignore malformed suffixes. Use one validated parser for both requested dates and units reference dates, preserving minutes and seconds and eliminating cancellation when converting different epochs. |
| `driver/setup_domain.f90`, `types/info_types.f90`, `util/alloc_scratch.f90`, `driver/fuse_driver.f90` | Internal inclusive indices, allocation lengths, and reading native selected q_obs are already consistent once setup selects the correct records. Preserve existing structures except the explicitly validated equal-resolution observation offset. |
| `driver/fuse_evaluate.f90`, `netcdf/read_hydromet.f90` | Forcing chunk offsets and evaluation accumulation are correct; same-resolution observation output used the model input index directly even with a distinct observation extent. A valid offset-axis case reproduced a NetCDF Start+count error on the baseline. Evaluation reads native q_obs indices separately. |
| `runtime/run_statistics.f90` | Existing evaluation consumes complete aligned observations; same-resolution exact pairing and duration-weighted aggregation of coarser observations are retained. Setup matches stored bounds by ordered traversal rather than a rounded dt-derived index; statistics use the same Julian boundary roundoff tolerance. No metric formula/mask changes. |
| `netcdf/put_output.f90`, `driver/fuse_evaluate.f90` and `util/varextract.f90` | Outputs slice the selected records' bounds and midpoint labels, beginning-state and interval-flux arrays. The new selector leaves the integration and state-carry conventions unchanged. |

**Implementation.** Window matching checks a unique lower and upper bound
using eight ULPs of the absolute working-precision Julian representation
(about 0.32 ms for contemporary dates); matching is not rounding to a
forcing step. Reject invalid dates, nonempty/range/alignment violations,
nonfinite or missing bounds, and unsupported declared calendars before
output definition. A one-record axis is valid because its duration
comes from bounds. The existing positive, contiguous and regular forcing
and observation axis requirements remain. Preserve complete contained
coarse observation intervals and disallow finer-resolution observations.
For equal resolution, the matched evaluation bounds establish the
observation/model index offset; a separate reader aligns trajectory
observations by that offset and verifies the actual bound pairs, with
missing values outside the observation extent. Coarser observation
trajectory output remains missing. This is a necessary I/O correctness
correction, not a change to hydrological equations or the scoring formula.
The narrow CMake test registration and fixture migration are software/test
changes. No unrelated refactoring or historical reference rewriting.

**Migration, not reinterpretation.** Old midnight controls on the bundled
daily data matched the earlier of two equidistant midpoints. Therefore
the actual historical lower bound was one day before each old start;
the old end was already the physical exclusive upper bound of the
selected last interval. This is determined from actual historical
records, not a universal rule to shift dates or add one day to an end.

| Fixture | Historical simulation controls | Equivalent physical simulation | Historical evaluation controls | Equivalent physical evaluation |
|---|---|---|---|---|
| Bundled lumped and distributed field control | 1987-01-02 / 2009-12-31 | [1987-01-01, 2009-12-31), 8400 intervals | 1989-01-01 / 1999-01-31 | [1988-12-31, 1999-01-31), 3683 intervals |
| Synthetic regression | 1987-01-02 / 1987-06-30 | [1987-01-01, 1987-06-30), 180 intervals | 1987-01-02 / 1987-06-30 | [1987-01-01, 1987-06-30), 180 intervals |

Legacy FUSE v1 configuration and executable, NetCDF forcing and
observation inputs, `cases.json` definitions, numerical reference
arrays and legacy phase XFAIL are untouched. The R comparison accepts
only the three exact known reference start substitutions and two
documentary control lines. All other control content, time/forcing
membership, array inventories and values retain strict comparison.
For any other pre-existing control the owner must recover the actual
old first and last record bounds independently, including evaluation.

**Verification.** On Linux Debian 13 (x86_64), GNU Fortran 14.2.0,
CMake 3.31.6, NetCDF C 4.9.3, NetCDF Fortran 4.5.4, R 4.5.0,
ncdf4 1.23, jsonlite 1.9.1, serial Release and one OpenMP thread.
A user-local toolchain was extracted from Debian packages; no
system installation, source changes for compilation, or dependency
revision changes were required. Both the unmodified and candidate
modern binaries compiled with CMake Release; the pinned legacy
`3df37245c30a9ec7227d92b7ff33242ab937f862` binary compiled separately
with its original Makefile. A fresh native full paired Stage 2.3 run
was retained as a comparison reference, not promoted or substituted
for any approved Stage 1 or Stage 2 historical reference.

| Acceptance gate | Result |
|---|---|
| New `time_windows.R` on unmodified 9a5560a executable | 3 PASS, 31 FAIL (expected reproduction; invalid/unsupported cases either ran, selected wrong records, or returned wrong diagnostics; missing bounds, gap and finer-observation checks already pass). |
| New targeted suite on corrected executable | 34 PASS, 0 FAIL plus exact daily evaluation/chunk parity and independent beginning-state assertions. Twenty rejection cases and fourteen successful cases; tests explicitly compare actual selected precipitation, midpoint/bound arrays, aligned observations, complete observation sample count and independent RMSE. |
| Fast strict paired vs newly captured Stage 2.3 baseline | 15 PASS, 0 FAIL, 0 DIFF. |
| Full strict paired vs newly captured Stage 2.3 baseline | 102 PASS, 1 historical legacy phase XFAIL, 0 FAIL, 0 DIFF (36 configurations, 72 modern executions including repeats, 31 legacy). |
| CTest Release | 7/7 passed: version, fast, full, physics_mode, precipitation_phase, precipitation_transfer, time_windows. |
| Existing focused tests | Physics mode 31 PASS; precipitation phase 4, effective rainfall 4, direct SWE 4, hill-slope chunks 8, network chunks 4, output lifecycle 10 PASS. |
| Independent exhaustive saved-array comparison | 328 file pairs (206 paired-run daily RDS and parameter NetCDF pairs plus 122 targeted trajectory/RDS/parameter pairs) identical with `num.eq=FALSE`; all saved NetCDF variable and dimension-coordinate arrays compared, ignoring build/provenance attributes. No numeric differences. |
| Independent regression analysis | Both `analyze.R` runs completed. All numerical CSV tables and checks.json byte-identical, including the known legacy phase failure, water/land closure, routing, parameter equality, and refinement diagnostics. |

**Additional macOS validation (26 December 2026; repository-owner reported).**
The owner applied the verified Task 2.4a patch on the local
`feature/differentiable-v2` branch; both `git apply --check` and
`git apply` completed without errors. CMake Release configuration and
compilation (`--parallel 4`) succeeded, linking `bin/fuse.exe`. The
existing `toml-f` CMake compatibility deprecation warning was
non-blocking and required no source change. The owner then ran
`ctest --test-dir cmake-build --output-on-failure`:

| CTest test | Result | Elapsed (s) |
|---|---|---:|
| version | PASS | 0.37 |
| fast | PASS | 1.74 |
| full | PASS | 12.76 |
| physics_mode | PASS | 1.77 |
| precipitation_phase | PASS | 0.52 |
| precipitation_transfer | PASS | 0.53 |
| time_windows | PASS | 1.58 |
| Total | 7/7 passed (100%) | 19.28 |

No additional implementation changes were required for this build.
These results establish successful Release compilation and registered
test execution on a second operating system. The transcript does not
identify the compiler or dependency versions, nor independently confirm
the local HEAD hash or a clean pre-patch tree. The registered fast/full
CTest invocations do not supply a strict historical reference or legacy
executable: the exact before/after numerical comparisons reported above
remain the Linux evidence, not a new macOS strict paired comparison.
No historical reference is replaced or promoted. With the Linux
acceptance evidence and the reported macOS tests passing, Task 2.4a
is ready for repository-owner review and commit; include the newly
added `test/regression/time_windows.R` when staging the patch.

Two preliminary targeted failures were investigated rather than waived:
subtracting the large Julian reference dates introduced a 13.4 microsecond
shift in the half-hour fixture with different bounds units; converting
reference day and within-day seconds separately removed it (exact
expected records, bounds within 1e-9 native coordinate units). An
exact solver-compatibility comparison in the existing differentiable
path can reject a nominal equal maximum timestep when a day-based
subdaily bound width is slightly larger through binary roundoff. The
test now supplies a deliberately larger permitted numerical maximum
(which does not change the full-interval differentiable solver); no
solver acceptance change is bundled here. The independent test of
coarse observations included partial edge intervals and compared the RMSE
from the complete contained samples. The offset-axis check verifies
actual output observations, including missing outside coverage.

**Limits and follow-up.** These are modern Gregorian, timezone-free
dates in the dataset's own time basis (not UTC conversion); unsupported
calendars, timezone suffixes and pre-Gregorian reference/control dates
are rejected rather than interpreted incorrectly. Absolute Julian-day
matching cannot distinguish differences smaller than its roundoff allowance;
no sub-millisecond timestep support is claimed. Date-only means
midnight; explicit HH:MM with optional seconds and fractions is accepted.
Coarser-observation partial edge intervals are not scored; where no
complete observation interval is present, setup rejects the window.
One-record windows are valid for selection, but KGE/NSE/statistics with
one or constant observation remain mathematically degenerate and are
not certified here (Task 2.6). No change to observation missing-data
policy, solver diagnostics (known chunk-end broadcast, Task 2.5a),
adaptive Euler checks (2.5b), objective arithmetic (2.6),
storage floors or conservation (2.7), or the other open audit findings.
macOS Release compilation and registered CTest tests are now verified
by the repository owner as described above. Strict paired numerical
comparison on macOS, MPI, non-Gregorian calendars, subsecond precision
beyond the documented tolerance, independent large-domain tests and
the old external approved reference archives remain unverified.
The bundled network test is not general distributed correctness.
The existing Debug trap noted in BUILDING.md has not been corrected.
Do not claim certified forward physics, derivative correctness or
calibration validity from these interval-selection tests.

**Review/reproduction commands (from a clean checkout at 9a5560a):**

```bash
git rev-parse HEAD
git status --short --branch
git apply --check /path/to/FUSE_stage2_task2_4a.patch
git apply /path/to/FUSE_stage2_task2_4a.patch
cmake -S . -B cmake-build -DCMAKE_BUILD_TYPE=Release
cmake --build cmake-build --parallel 4
ctest --test-dir cmake-build --output-on-failure
Rscript test/regression/time_windows.R /path/to/new/time-test
Rscript test/regression/run.R /path/to/new/paired-fast \
  --legacy /path/to/fuse-legacy --reference /path/to/stage23-paired
Rscript test/regression/run.R /path/to/new/paired-full --full \
  --legacy /path/to/fuse-legacy --reference /path/to/stage23-paired
for test in output_swe output_chunks output_network_chunks output_finalize; do
  Rscript "test/regression/${test}.R" "/path/to/new/${test}"
done
```

Use the same-platform reference (the supplied new native Stage 2.3
evidence is a candidate reference only); use `--compare` for cross-platform
diagnostics and retain historical Stage 1 references. Review the known
unresolved issues before starting subsequent tasks. No commit, push,
upstream change or reference promotion was performed. Subsequent pushes,
if explicitly requested by the owner, must target only the fork.


## Task 2.6 — objective arithmetic and calibration semantics (26 December 2026)

### Scope and owner decisions

- The owner declined 2.5a (per-step diagnostic broadcast/aggregation), 2.5b
  (inherited adaptive-Euler behavior, F07) and 2.7 (minimum storage and water
  balance). These are explicit **scope exclusions**, not fixed or certified
  defects. Keep the inherited algorithms and output semantics, the Stage 2.1
  restrictions already in force, and documented evidence of their limitations.
- The owner subsequently directed that metrics used in the differentiable
  branch be corrected, without repairing the old legacy code. Both original
  and differentiable physics modes in the modern branch call the same
  objective implementation; repair that shared implementation, not the
  historical executable at `3df37245c30a9ec7227d92b7ff33242ab937f862`.
- This is a scientific correction to scores and calibration semantics, not
  a change in soil/snow/routing physics, solver methods, or state timing.
  The shared metric implementation removes duplicated arithmetic to ensure
  the five metrics use the same paired data and transform policy. No changes
  to solver diagnostics, adaptive Euler, conservation floors, or legacy
  source. No historical reference has been overwritten.
- Sources: design revision 0.2 objective/physics separation (R09), technical
  audit F09, Clark et al. (2008) on comparable calibration protocols,
  Thébault et al. (2026) §2.3 on transformed-flow calibration. This patch
  does not add new objective families or implement differentiation through
  the objective; it establishes a correct shared forward evaluation.

### Defects reproduced on committed Task 2.4a base

1. Pearson covariance was normalized by n but standard deviations by n-1.
   Consequently r_old = (n-1)/n * r. Perfect three-point or two-point
   KGE/KGEP was 2/3 or 1/2 rather than 1. Reversed three-point series gave
   KGE -2/3 rather than -1. For the field anchor (3683 observations),
   independent Pearson KGE is approximately -0.17766349 instead of the
   inherited -0.17771367 (R from saved single-precision output).
2. Modern run_statistics ignored calibration.transfo for the selected
   objective in both physics modes. In a 180-record original-mode example,
   identity, log and square-root all returned -6.06792355 pre-patch. Native
   pinned v1 returned -6.06792355, -9.87469769 and -1.07231832 respectively
   with its historical Pearson arithmetic. The modern implementation should
   honor the requested transform as v1 did, while correcting Pearson.
3. Simulated NaN was silently omitted (a test returned RMSE=0); infinite
   simulations yielded infinities, constant observations yielded NSE=-Inf,
   empty paired samples gave arbitrary ±1e6 scores. No-observation
   calibration could finish with RMSE=-9999 as an apparent optimal score.
   Unknown or malformed transforms were not adequately rejected.
4. Stored-parameter optimum selection compared a float32 score to the
   double fill value and did not reliably reject invalid sentinels. Modern
   parameter files also lacked a versioned objective definition.

### Implementation and conventions

- Standard Pearson r = sum(centered_o * centered_s) /
  sqrt(sum(centered_o^2) * sum(centered_s^2)); KGE uses r, SD ratio and mean
  ratio, KGEP uses r, CV ratio and mean ratio. NSE, MAE and RMSE retain
  their conventional definitions. All five share a fixed paired sample;
  no silent dropping of invalid simulations. KGE/KGEP require nonzero
  variances and defined ratios, NSE requires nonzero observed variance, MAE
  and RMSE allow one valid pair. Undefined/nonrepresentable stored scores
  are NaN rather than competitive finite sentinels.
- Fixed observation mask derives from authoritative aligned observation
  interval membership established in 2.4a and the normalized missing-value
  convention. Undeclared negative or nonfinite observed flow is rejected;
  nonfinite/negative simulated evaluation flow is rejected. A forward
  run without observations is supported; objective and unavailable summaries
  are NaN. SCE rejects undefined observation objectives at preflight and
  undefined/nonrepresentable trial objectives with nonzero failure rather
  than modifying the search algorithm or imposing an arbitrary penalty.
- Preserve raw KGE, KGEP, NSE, MAE, RMSE summaries (corrected Pearson only);
  reported log RMSE is separate. Apply the selected transformation to the
  selected metric_val: identity (1), log, boxcox (quarter power), or finite
  numeric power. For log and negative powers, add 1% of available mean
  observed flow to both series, preserving historical transform convention.
  Zero offset or invalid transform domains make the objective undefined.
  Validate metric/transform settings before output production. Auxiliary
  valid statistics retain historical formulae; undefined cases are explicit.
- New parameter files record objective_version = fuse-v2-standard-1,
  objective_metric and objective_transform. opt checks these attributes
  when present and selects only finite, valid, written metrics, respecting
  minimization/maximization. Historical unversioned parameter files remain
  usable with a warning and rejection of known invalid sentinels and fills;
  they are not rescored. Use idx for an explicitly chosen historical
  parameter set, or recalibrate for comparable corrected objectives.
- Files: runtime/metrics.f90, runtime/run_statistics.f90, driver/fuse_driver.f90,
  driver/functn.f90, netcdf/def_params.f90, netcdf/get_fparam.f90,
  util/fuse_fileManager.f90 and test/documentation integration. The last
  source file retains its existing CRLF line endings (use Git
  core.whitespace=cr-at-eol for checking the patch).

### Verification and numerical differences

Clean baseline: e050b9d77348f5843c6f78f41ee0e2241d047a92.
Submodules unchanged from Task 2.4a. Linux GNU Fortran 14.2.0, CMake Release,
NetCDF and R native regression environment. Pinned legacy executable
unchanged. New test files are run through CTest.

| Evidence | Pre-correction | Corrected |
|---|---|---|
| Standalone metrics_unit (27 cases) | 12 pass, 15 fail | 27 pass |
| Debug standalone metrics_unit (-fcheck=all, invalid/zero/overflow FP traps) | Not run | 27 pass |
| R objective_metrics (64 cases; both physics modes) | 0 pass, 64 fail against new specification | 64 pass |
| CTest Release | Historical 2.4a suite | 9/9 pass (version, unit, fast, full, physics_mode, precipitation_phase, precipitation_transfer, time_windows, objective_metrics) |
| Native full paired run (strict comparison with pre-2.6 baseline) | 102 PASS, 1 XFAIL | 66 PASS, 36 expected DIFF, 1 XFAIL, 0 FAIL |
| Explicit independent transition gate | — | 103/103 comparisons pass; saved daily arrays exact |

The 36 DIFF statuses are unique modern reference configurations whose
KGE differs under the corrected equation. The independent gate examines
all 72 modern runs including repetitions and all 31 legacy runs: raw
NetCDF parameter/statistic arrays differ only in KGE, KGEP and the selected
identity KGE objective in modern runs. All stored daily data agree exactly;
all legacy parameter/statistic arrays agree exactly. Independent R formulae
using saved flow and matched observation arrays confirm corrected KGE,
KGEP, selected KGE, NSE, MAE and RMSE (tolerance 2e-6 scaled to account for
the single-precision saved flows). The existing legacy phase XFAIL
(45 mm lost at phase equality) remains unchanged. This is an intentional
score correction, not an attempt to improve simulated hydrographs.

The R test checks all five metrics with five transformations in both physics
modes, independent raw and transformed scores, exact fixed-parameter
trajectory parity across objective choices, missing/degenerate data,
configuration rejection, SCE preflight/replay and invalid stored score
filtering. The 64 pre-correction failures are tests of the combined new
contract including objective metadata; they do not imply 64 distinct
numerical defects. Initial test iterations identified a NetCDF float
infinity fixture limitation (the test now uses a double observation
variable) and an extra unwritten SCE record (the replay check distinguishes
written from fill records). The early invalid observation check also
prevents failure during attempted output of an infinite observation.

### Additional macOS validation (26 December 2026; repository-owner reported)

The first local CTest run passed seven registered tests, but it did not
include the two new Task 2.6 tests. The subsequent git apply diagnostic
showed that the full Task 2.6 patch had not applied because its development
plan hunk conflicted with the local copy of this document. The owner was
instructed to apply the verified patch excluding
`docs/design/FUSE_stage2_plan.md`, reconfigure and rebuild with CMake
Release, then run `ctest --test-dir cmake-build --output-on-failure`.
The owner confirmed that all nine tests passed.

| macOS acceptance gate | Result |
|---|---|
| Registered CTest suite after applying source/test changes | 9/9 passed (100%; owner reported) |
| New registered tests included | metrics_unit, objective_metrics |
| Existing registered tests included | version, fast, full, physics_mode, precipitation_phase, precipitation_transfer, time_windows |

The owner supplied the overall nine-test passing result, not the individual
timings, compiler/dependency versions, build transcript or local HEAD hash.
The earlier seven-test transcript is not Task 2.6 acceptance evidence.
The Linux strict before/after paired comparison and independent transition
gate remain the numerical-reference evidence; no separate macOS strict
paired comparison is claimed. This validation does not modify the source
patch or any historical regression reference.

The documentation was updated separately to reconcile the local development
plan without requiring the source code patch to be applied again.
The fork branch was fetched read-only and remained at
`e050b9d77348f5843c6f78f41ee0e2241d047a92` at this checkpoint.
Review the three-way merge of the updated plan against the committed
Task 2.4a plan and preserve any local edits before staging. Commit and
push to the owner's fork only after reviewing the complete staged diff.

### Acceptance, historical references and remaining limitations

- Preserve Stage 1, 2.4a and native v1 references unchanged. The normal
  strict comparator is not loosened. New `test/regression/compare_objectives.R`
  is an explicit transition gate for bundled identity-KGE cases, verifying
  full saved output arrays and reference scores independently, rather than
  globally ignoring differences. No new canonical baseline is promoted here.
- A corrected score or transformed calibration may select different
  parameters; recalibration is a scientific consequence, not a fixed-
  parameter trajectory regression. The current integration tests cover
  serial runs and short SCE replay, not long calibration convergence,
  derivative correctness, distributed/MPI objective aggregation, or
  all possible transformed-series numerical extremes.
- Historical unversioned sentinel values are inherently ambiguous if a true
  old objective equals a sentinel; no automatic rescoring. Transform metadata
  compares strings literally (equivalent spellings may require explicit idx
  or recalibration). Invalid SCE trials fail rather than receive a penalty;
  a different optimizer invalid-trial policy would require a separate decision.
- Debug floating-point-trap coverage is limited to standalone kernels;
  the full model was verified in Linux Release and the owner reported the
  nine registered macOS tests passing. Strict before/after numerical
  reference comparison was verified on Linux only. The inherited findings
  in 2.5 and 2.7 remain open limitations by explicit decision, and the
  other audit checkpoints remain separate. No commit or push by assistant.


## Task 2.8a — reset hillslope routing history (26 December 2026)

### Scope, defect and implementation

The owner requested only the independent-evaluation reset, preserving the
routing equations and the already committed Task 2.6 objective semantics.
Start from 61c315ae670bfde30a9c67d69e62db94a2b7efd1 with the pinned
mizuRoute and toml-f gitlinks unchanged. No change to historical FUSE v1
(3df37245c30a9ec7227d92b7ff33242ab937f862), physics equations, solver,
metric definitions, routing support length, normalization or parameter bounds.

Source audit: `initialize_run` in `driver/fuse_evaluate.f90` calls
`QTIMEDELAY` once per model evaluation; `advance_one_cell` invokes
`Q_OVERLAND` as each time interval is advanced, including across I/O
chunks. `QTIMEDELAY` in `prelim/qtimedelay.f90` allocated or resized
FUTURE as required, but initialized FUTURE to zero only if newly
allocated. A second evaluation at the same forcing timestep normally
retained the allocation and therefore the tail of the preceding
simulation. Any remaining queue water is spurious in the new independent
evaluation (which initializes land and snow states afresh).

Correction: move the existing whole-array `FUTURE = 0._wp` assignment
outside the allocation branch, after successful allocation/resize and
before constructing the unit hydrograph. This is the sole production
source change. The queue is **not** reset at forcing chunk boundaries.
No time-delay or convolution arithmetic changes; retain the gamma shape
2.5, rate 2.5/TIMEDELAY, existing retained cumulative mass criterion,
normalization and no-routing bypass. The same rule applies in both
modern physics modes, not the historical legacy implementation.

### Reproduction and targeted gates

- Standalone `routing_reset_unit.f90` uses the actual QTIMEDELAY and
  Q_OVERLAND production routines with synthetic prescribed generated runoff.
  Includes a 45 mm/day last-interval pulse, ensuring nonempty queue;
  repeated A, A/B/A (different delay), gamma/bypass switches and resize
  to half-day timestep. Independent direct convolution of the existing
  kernel and depth balance including queued water are checked; both A
  output and final queue must be exact. On the unmodified base, 10/29
  checks passed and 19/29 failed; A/B/A maximum routed difference was
  4.1412420479629235 mm/day. Corrected: 29/29 pass and zero A/B/A
  difference. A standalone Debug build with bounds/runtime checks and
  invalid/zero/overflow floating-point traps passed all 29 checks.
- `routing_reset.R` is an integration test with a single HRU, identity
  RMSE, four SCE callbacks per configuration and an active final 45 mm
  rainfall pulse. Both modern physics modes, gamma routing with full and
  7-record chunks, and no-routing control give six configurations and 24
  callback scores. Each SCE parameter vector is independently replayed
  from its saved file using fresh idx; actual observations and routed
  output independently verify RMSE. R pgamma and direct convolution
  independently check gamma flow (scaled tolerance 2e-5 for gamma
  approximation and float32 output), and bypass is exact. The R suite
  verifies score agreement within scaled 2e-6 (saved float32), then
  verifies exact whole/chunk SCE score parity. Before correction, 4/8
  integration cases pass and 4/8 fail (all four gamma configurations:
  callbacks 2, 3 and 4; 12/24 contaminated scores). No-routing and first
  gamma callbacks pass. After correction, 8/8 cases and all 24 individual
  replays pass; all score differences are exactly zero at stored precision.

| Example (daily, original mode, gamma routing, full records) | Base SCE RMSE | Fresh idx RMSE / corrected SCE RMSE |
|---|---:|---:|
| Trial 1 | 10.70104313 | 10.70104313 |
| Trial 2 | 8.48811340 | 8.44615269 |
| Trial 3 | 6.62684345 | 6.60047913 |
| Trial 4 | 12.27534580 | 12.26834774 |

Maximum observed SCE score discrepancy: 0.0419607162475586 mm/day.
The direction/magnitude in this test is illustrative, not a universal
estimate of calibration bias. Successor trials in longer calibrations
may select different parameters once the contaminated scores are fixed.
Independent repeated runs, first callbacks and no-routing paths should
not change. Previously calibrated gamma-routing parameter sets can be
replayed, but their original optimizer-reported objective scores may not
be trustworthy; recalibration is advisable for comparisons. Do not
overwrite existing results or promote new historical references.

### Regression and acceptance evidence

Native Linux x86_64 GNU Fortran 14.2.0, CMake 3.31.6, NetCDF Fortran
4.5.4, R 4.5.0; serial Release, one OpenMP thread. A fresh build of the
committed base and a candidate build used the same pinned submodules and
toolchain. Both full paired runs included the pinned legacy executable.
The fresh pre-2.8a full run also matched the saved native Task 2.6 paired
reference strictly.

| Acceptance gate | Result |
|---|---|
| Base standalone routing_reset_unit | 10 PASS, 19 expected FAIL |
| Candidate standalone routing_reset_unit | 29 PASS, 0 FAIL |
| Standalone Debug with floating-point traps and bounds checks | 29 PASS, 0 FAIL |
| Base R routing_reset | 4 PASS, 4 expected FAIL (12/24 mismatched trial scores) |
| Candidate R routing_reset | 8 PASS, 0 FAIL (24/24 trial scores exact) |
| Full native before/after strict paired regression | 102 PASS, 1 historical legacy phase XFAIL, 0 FAIL, 0 DIFF; both runs |
| Independent full paired saved-array comparison | 103/103 saved daily RDS and all raw parameter/statistic NetCDF arrays exact (including repetitions and legacy) |
| Independent SCE/fresh replay before/after | 24/24 fresh daily and parameter arrays exact; all corrected SCE scores exactly equal their fresh replay |
| Existing output_chunks.R on base and candidate | 8/8 pass on each; all corresponding saved arrays exact |
| CTest Release | 11/11 pass: version, metrics_unit, routing_reset_unit, fast, full, physics_mode, precipitation_phase, precipitation_transfer, time_windows, objective_metrics, routing_reset |

The independent comparison finds no differences in standalone fresh
simulations: 72 modern executions (including repeats) and 31 legacy
executions, plus 24 fresh idx replays and eight whole/chunk cases.
The four gamma SCE groups differ only in routed-series summaries
(qsim_mean, qsim_cvar, qsim_lag1) and derived score summaries (raw_rmse,
log_rmse, nash_sutt, kge, kgep, mae, metric_val); all first records,
parameter vectors, other recorded statistics, and no-routing
SCE outputs are exact in these short tests. Independent R code verifies
all candidate stored SCE objective values exactly match fresh idx scores.
This isolates the numerical difference to stale routing history, not
hydrology or an objective-definition change.

Reference directories and the normal strict regression comparison have
not been modified. A separate evidence archive retains both before and
after paired runs, targeted runs, the independent checks, manifests
and build/test logs. No new canonical baseline is promoted.

### Unresolved issues and limits

- F04 spatial queue sharing is **not** corrected: a single queue is still
  used by all cells in modern multi-cell execution. Task 2.8b is proposed,
  not part of this patch. F17 horizon exhaustion is also not changed.
- Only independent cold-start model evaluations are covered; no new
  restart/warm-start queue semantics. This patch does not reset river
  network state (F16), fix MPI/global reductions, change SCE pointer
  lifetime (F14), or address old solver diagnostics and storage floors.
- Standalone Debug unit coverage does not certify a fully instrumented
  model. SCE integration uses short four-callback fits and no network;
  optimizer convergence and derivative correctness remain unverified.
- The repository and available project design spec identify revision 0.1
  despite historical plan references to 0.2; reconcile the authoritative
  document before formalizing the next solver stage. No design spec edit
  made here. Remaining task numbers above are proposed except 2.8a.
- At the Task 2.8a checkpoint, spatial isolation was deferred to 2.8b.
  The subsequent Task 2.8b section describes that correction.

### Additional macOS validation (26 December 2026; repository-owner reported)

The owner reported CTest after applying Task 2.8a on macOS:
11/11 tests passed, no failures, total real time 28.07 s. This includes
version, metrics_unit, routing_reset_unit, fast, full, physics_mode,
precipitation_phase, precipitation_transfer, time_windows,
objective_metrics and routing_reset. The strict paired numerical comparison
remains the Linux evidence; a separate macOS strict paired comparison was
not reported. Task 2.8a is accepted for the owner's commit to the fork.
No commit or push was performed by the assistant.


## Task 2.8b — independent hillslope routing history per land unit (26 December 2026)

### Scope, defect and implementation

Developed incrementally from the independently verified Task 2.8a source
(61c315ae670bfde30a9c67d69e62db94a2b7efd1 plus the verified 2.8a patch,
SHA-256 3986ea5010ebd6da8cdc182f5f84bfa260611f30b1b8d6bdf954ba245622cd2d).
The 2.8a macOS result is reported above; the actual 2.8a owner commit hash
was not supplied at the time of 2.8b development. Preserve historical
legacy FUSE, all regression references and pinned submodules.

Audit: QTIMEDELAY was invoked once per independent evaluation and initialized
one queue in fuse_work; advance_one_cell passed that same queue to Q_OVERLAND
for every land unit and every forcing interval. Each invocation consumed and
shifted the previous unit's history. Therefore traversal order contaminated
routed discharge, including the basin objective. Chunk-parity and fresh SCE
replay scores alone did not detect this error, since the same erroneous
traversal order was repeated.

Correction:
- Move persistent routing history to domain_data%route_future(delay,x,y),
  separate from the time-chunk runoff output window; remove the obsolete
  one-cell fuse_work queue. The driver slices the history by the existing
  land-unit indices; masked cells do not advance it.
- QTIMEDELAY still computes one shared kernel for the current parameter set.
  Allocate the per-cell queue after determining retained support. Only
  retained delay bins (NTDH_NEED; two for bypass) are allocated; the full
  maximum-horizon kernel remains one shared array. This avoids allocating
  the maximum 500-day horizon for every land unit. Reallocate when retained
  support or local shape changes; zero the whole array on every independent
  evaluation. No reset at chunk boundaries.
- The gamma shape 2.5, rate 2.5/TIMEDELAY, cumulative threshold and
  normalization, Q_OVERLAND convolution and bypass are unchanged. In
  particular Q_OVERLAND still uses its existing USE_NTDH_NEED=.TRUE.
  bound; the reduced queue extent relies on this invariant. No alteration
  of land physics, original/adaptive integrators, objective arithmetic or
  river-network routing equations.

This is a scientific correctness fix to the ownership of routing memory,
not a refactoring of the routing equations. Multi-cell gamma routing and
derived scores are expected to differ; single-cell, bypass and generated
runoff are required to remain exact under the same build.

### Defect reproduction and targeted checks

`routing_cells.R` uses independently constructed NetCDF forcing/elevation
files: 24 daily records, separate pulse inputs A/B/C, unequal overlap areas,
zero-overlap masked M, 1D HRU lists, 2x2 curvilinear grids, reordered cells,
full and seven-record chunks (partial last chunk), and both modern physics
modes with gamma and bypass. Each active cell's land states and fluxes and
routed series are compared exactly to its standalone reference. R pgamma
(shape 2.5 and the actual stored TIMEDELAY) constructs an independent
normalized gamma kernel and direct convolution. The scaled tolerance
2e-5 accounts for numerical CDF and output precision, not cell dependence;
for RMSE the scaled tolerance is 2e-6. The basin area-weighted objective
is compared with the independently routed single-cell outputs. Masked
runoff stays at the fill value. Direct whole/chunk equality is required.

Eight multi-cell SCE callbacks (four per physics mode) are also replayed in
fresh idx simulations of their exact parameter vectors with partial chunks.
Both exact stored-score replay and an independent per-cell convolution
oracle are required. On the pre-fix model all eight SCE/idx score pairs
were exact, yet all eight independent convolution tests failed. This
demonstrates why checking repeatability alone cannot establish correctness.

| Example (original physics, default parameters) | Before 2.8b RMSE | After 2.8b RMSE |
|---|---:|---:|
| HRUs A,B | 2.64747643 | 1.86777270 |
| HRUs B,A | 2.40978622 | 1.86777270 |
| Grid A,M,B,C | 2.44738626 | 1.55865765 |
| Grid B,C,A,M | 2.24084473 | 1.55865765 |

Maximum fixed-vector cell discrepancy was 8.940126 mm/day before the
fix, exactly zero against corresponding single HRUs afterward; maximum
independent oracle discrepancy afterward was 5.11e-7 mm/day.
Fresh calibration replays had maximum oracle discrepancy 9.426786 mm/day
before, 6.47e-7 afterward. The example score differences are not universal
estimates of bias or claims about improved calibration performance.

### Linux acceptance evidence

Native serial Release (same toolchain and pinned modules as 2.8a).
Standalone Debug checks include all bounds/runtime checks and floating-point
invalid/zero/overflow traps. The existing 2.8a candidate full native results
are an independently verified strict reference.

| Acceptance gate | Result |
|---|---|
| Pre-fix R routing_cells | 150 PASS, 50 expected FAIL (42 fixed-vector cross-cell routing/score failures, 8 replay oracle failures) |
| Candidate R routing_cells | 200 PASS, 0 FAIL |
| Expanded production routing_reset_unit | 48/48 Release, 48/48 standalone Debug |
| Fresh multi-cell SCE/idx verification | 8/8 exact scores plus independent per-cell oracle |
| Independent raw NetCDF comparison (40 fixed-vector runs and 8 fresh idx replays) | 48/48; only affected multi-cell gamma q_routed and routed statistics changed; all other exported variables, parameters/statistics exact |
| Independent raw SCE parameter/statistic arrays | Both four-trial parameter vectors exact; differences confined to affected routed statistics |
| Full strict paired regression vs native 2.8a | 102 PASS, 1 unchanged known legacy phase XFAIL, 0 FAIL, 0 DIFF |
| Independent strict comparison of full paired saved arrays | 103/103 daily RDS and complete raw parameter/statistic arrays exact |
| Full CTest Release | 12/12 pass, including prior single-cell routing_reset and new routing_cells |
| Existing distributed output_network_chunks.R (52 reaches, one forcing HRU) | 4/4 each baseline and candidate; all corresponding saved reach/runoff/observation/time/parameter arrays exact |
| macOS CTest (owner-reported, 26 December 2026) | 12/12 passed, 0 failures |

No existing reference, case definition or strict comparator has been
modified. The known historical legacy phase XFAIL remains unchanged.
The evidence archive retains the new synthetic fixtures, per-cell
trajectories, calibration replays, exact-comparison tables, full strict
candidate run and build/test logs. No reference is promoted.

### Additional macOS validation (26 December 2026; repository-owner reported)

The repository owner reported that all 12 registered CTest tests passed
after applying Task 2.8b on macOS. This completes the requested cross-platform
CTest acceptance gate. The Linux strict paired and independent numerical
comparisons remain the numerical-reference evidence; a separate macOS
strict paired comparison, individual timings, and full test log were not
reported. The historical regression references remain unchanged. Task 2.8b
is accepted for the owner's commit and push to the fork.

### Assumptions, limits and next decisions

- This is a serial verification of the modern driver for two spatial
  layouts; local domain dimensions are used, but MPI and global reductions
  are not certified. The existing 52-reach network test has a single
  forcing HRU, so it does not certify a coupled multi-land-unit network,
  repeated network calibration, or network history initialization (F16).
- Persistent queue storage is proportional to retained support times
  local cell count, including masked cells. No large-domain memory or
  throughput benchmark has been performed. The reduced queue extent
  requires Q_OVERLAND's retained-support loop bound to remain enabled.
- At the Task 2.8b checkpoint, F17 horizon exhaustion was deferred to
  Task 2.8c below; the existing tail-normalization policy remains unchanged.
  No restart/warm-start or adjoint routing state semantics are introduced.
- The short four-trial SCE tests certify independent score evaluation,
  not optimizer convergence or differentiability. Task 2.9 callback
  lifetime and skipped legacy solver/storage issues remain unchanged.
- Previously calibrated multi-cell gamma-routing scores are suspect;
  rerun or recalibrate instead of replacing historical references.
- macOS Task 2.8b validation is complete (owner-reported 12/12 tests).
  Review and stage the updated plan alongside the verified code and tests,
  then commit and push only to the repository owner's fork. The code patch
  intentionally does not modify this plan to avoid conflicts with local
  2.8a documentation edits. No commit or push was performed by the assistant.


## Task 2.8c — routing horizon bounds (26 December 2026)

### Scope, defect and minimal implementation

The owner reports Task 2.8b committed and pushed to the fork after Linux
and macOS verification. A read-only fetch of the fork failed TLS certificate
verification; the remote-tracking reference remained at
`61c315ae670bfde30a9c67d69e62db94a2b7efd1`. No certificate check was
disabled. Reconstructed the independently verified Task 2.8b source
from that commit plus the verified 2.8a and 2.8b patches
(SHA-256 3986ea5010ebd6da8cdc182f5f84bfa260611f30b1b8d6bdf954ba245622cd2d
and 449dbf645ee79c20563fb91048a3234c09f396fe9653ec17c07937efbe38809d);
every modified file was confirmed byte-identical to the tested source,
with the latest saved plan (including owner-reported macOS results)
and unchanged pinned submodules. The actual post-2.8b owner commit hash
was not obtained. The patch is incremental against that verified code
base, and the plan is supplied separately to avoid owner document edits
conflicting with a patch. Historical FUSE and regression references
are untouched.

Audit finding F17: `src/prelim/qtimedelay.f90` calculates NTDH as the
ceiling of 500 days divided by forcing timestep (days). The gamma loop
normally exits when captured cumulative probability reaches 0.999.
When it exhausts all NTDH bins, the Fortran DO counter becomes NTDH+1;
the assignment of JTIM to NTDH_NEED caused the subsequent normalization
slice to exceed the allocated kernel if the cumulative probability was
at least 0.99 but below 0.999. The original pinned FUSE implementation
already uses MIN(JTIM,NTDH). Restore precisely that retained-length bound
in the modern QTIMEDELAY.

The existing gamma shape 2.5, rate 2.5/TIMEDELAY, 500-day nominal horizon,
ceiling-to-whole-bin rule, target 0.999 and minimum 0.99 cumulative mass,
retained-fraction normalization, Q_OVERLAND convolution, spatial queue
ownership and reset, and bypass are unchanged. At horizon exhaustion,
0.99 to below 0.999 probability is accepted and normalized exactly as
intended; below 0.99 still returns the existing error. Do not replace the
modern target with the legacy FUSE epsilon rule.

The new driver rejection test separately exposed an existing diagnostic
forwarding error: after initialize_run already writes its diagnostic
directly into message, fuse_evaluate appended an uninitialized cmessage.
The prior executable rejected a 200-day delay as intended in both modern
physics modes but emitted extraneous non-text bytes in the error log.
The only additional production edit is to return directly on that
initialization error, forwarding the existing diagnostic and error status.
This is a software error-reporting correction, not a routing-equation
or scientific change. No other errors, parameter constraints, solvers,
land physics, objectives, or network code are changed.

### Defect reproduction and acceptance tests

The bounds-checked baseline routing unit test passed 84 assertions before
the 150-day mean-delay daily case aborted at index 501 of a 500-bin array.
The earlier read-only probe also found index 2001 of 2000 for six-hourly
forcing. A mean delay of 200 days remained an intended rejection
(the fresh baseline also reproduced extraneous diagnostic bytes in both
physics modes). The standard example parameter interval 0.01--5 days
(default 1.823) is far from problematic daily support: 5 days needs only
21 bins. This remains important for user-defined constraints/imported
parameter vectors. For daily forcing the analytic 99.9% and 99% limits
occur near mean delays 121.862 and 165.714 days respectively; the
effective horizon is rounded to whole bins at other timesteps.

The expanded production routing unit test now uses an independent
closed-form half-integer gamma CDF, derived from the error-function
recurrence for shape 5/2 instead of the production incomplete-gamma
routine, to check selected support, normalized nonnegative probabilities,
full causal impulse response and depth balance both with pending water
and after the queue drains. Test cases are deliberately separated from
the cumulative thresholds to avoid floating-point boundary ambiguity.

| TIMEDELAY (days) | Timestep (days) | Retained bins (accepted) | Captured mass | Expected behavior |
|---:|---:|---:|---:|---|
| 0.01 | 1 | 1 | 1.000000 | early exit |
| 5 | 1 | 21 | 0.999190 | early exit |
| 5 | 0.25 | 83 | 0.999097 | early exit |
| 121.8 | 1 | 500 | 0.999005 | target met at final bin |
| 150 | 1 | 500 | 0.994823 | exhaust, normalize |
| 150 | 0.25 | 2000 | 0.994823 | exhaust, normalize |
| 150 | 7 | 72 | 0.995105 | exhaust, normalize, effective horizon 504 days |
| 122 | 1 | 500 | 0.998990 | just below target, normalize |
| 165 | 1 | 500 | 0.990266 | above minimum, normalize |
| 166 | 1 | — | 0.989892 | reject |
| 200 | 1 | — | 0.971457 | reject |

The existing routing_cells synthetic NetCDF integration script extends
only its isolated test constraints to a 250-day upper bound. For both
modern physics modes, a 150-day mean must complete with the independently
normalized 500-bin R gamma kernel; the physical states, fluxes, generated
runoff and time/observations must match the ordinary gamma case exactly;
whole/chunk results must be exact and RMSE independently agree. A 200-day
delay must return nonzero with the existing insufficient-mass diagnostic,
without appended invalid text or NUL bytes. The standard configuration
and prior 200 spatial-routing checks are unchanged. No new CTest target.

### Linux verification

Native GNU Fortran 14.2.0/CMake 3.31.6/R 4.5.0, same toolchain and pinned
submodules as the 2.8b Linux build. Serial Release and standalone Debug
with runtime/bounds and invalid/zero/overflow checks. No historical
reference is replaced or promoted.

| Gate | Result |
|---|---|
| Expanded routing_reset_unit against pre-fix Debug source | 84 PASS, expected bounds abort at index 501 |
| Final routing_reset_unit Release | 133 PASS, 0 FAIL |
| Final routing_reset_unit Debug | 133 PASS, 0 FAIL |
| Independent impulse/kernel agreement (unit) | Maximum absolute error 1.46e-15 |
| Final routing_cells R integration | 206 PASS, 0 FAIL |
| Newly accepted 150-day driver cases | Both modes; exact generated runoff and physical arrays; exact full/chunk parity; maximum independent gamma convolution discrepancy 3.0e-9 mm/day |
| Below-99% driver rejection | 2/2 clean nonzero exits, expected existing diagnostic |
| CTest Release (existing 12 registered tests) | 12/12 pass, 0 failures |
| macOS CTest (owner-reported, 26 December 2026) | All registered tests passed (12-test suite) |
| Existing network output_network_chunks.R | 4/4 pass; exact saved output/parameter arrays vs verified 2.8b |
| Fresh base and final strict full paired regression vs 2.8b | Each 102 PASS, 1 unchanged historical legacy phase XFAIL, 0 FAIL, 0 DIFF |
| Independent strict saved-array gate | 103/103 daily RDS and all raw parameter/statistic arrays exact across the native 2.8b reference, fresh base and final candidate |
| Independent existing spatial cases | 48/48 raw fixed-vector and fresh idx output/parameter arrays exact; both short SCE parameter/statistic arrays exact |
| Independent clean-checkout patch verification | All six source/test/user-guide files byte-identical to tested revision; git apply --check and diff --check pass |

No unexpected scientific numerical differences were observed. The existing
multi-cell routing and evaluation correction remains exact. The only new
valid results are the deliberately exercised previously unsafe horizon
exhaustion cases; no historical baseline is rewritten. The verification
archive retains the raw valid trajectories, prior reference, independent
comparison records and complete final build/test logs. The reproducing
baseline's malformed error output is represented by its diagnostic prefix,
exit status, byte counts and raw log hash, rather than distributing the
uninitialized bytes.

### Additional macOS validation (26 December 2026; repository-owner reported)

After applying Task 2.8c on macOS, the owner reported that all tests
passed. The existing CTest suite has 12 registered tests; individual
test logs and timings were not supplied for this run. The strict
paired numerical and Debug checks above remain the Linux evidence,
not a separate macOS comparison. With this cross-platform validation,
Task 2.8c is ready for the owner to commit.

### Limits and next steps

- No general parameter-validation refactor, new warning/output schema,
  horizon extension, probability diagnostic API, or threshold change.
  Finite positive TIMEDELAY and forcing timesteps in the tested
  representable range are assumed; nonfinite/invalid values and
  integer-overflow/resource-exhaustion scenarios are not newly certified.
  Captured mass is reported in the test evidence only.
- Tests certify the serial routing kernel and modern driver, not
  differentiability of changing support, restart semantics, MPI,
  multirank reduction, large-domain memory/performance or network state
  initialization (F16). Task 2.9 and the deliberately skipped solver and
  storage defects remain unchanged.
- Task 2.8c macOS validation is complete (owner-reported all tests passed).
  The owner should review and stage the plan update with the six patch
  files and commit on the fork branch. No commit or push is performed
  by the assistant.


## Task 2.9 — SCE callback target lifetime (26 December 2026)

### Scope and provenance

The owner reports Task 2.8c committed and pushed to the fork after all
macOS tests passed. A read-only ls-remote attempt again failed HTTPS
certificate-chain verification; TLS verification was not disabled.
The actual owner commit hash is not available. Reconstructed the
verified 2.8c source from the last retrieved fork commit
`61c315ae670bfde30a9c67d69e62db94a2b7efd1` and the incremental
2.8a, 2.8b and 2.8c patches (hashes in the verification archive).
All 11 changed files including the current saved plan were compared
byte-for-byte with the verified local 2.8c tree. The pinned mizuRoute
and toml-f submodules and historical FUSE
`3df37245c30a9ec7227d92b7ff33242ab937f862` remain unchanged.
A fresh Release executable was built from this base before source
changes. No commit or push was performed.

The owner approved the narrow F14 correction, preserving the original
SCE algorithm and the existing FUSE scientific behavior. The historical
driver uses shared modules, not this newer pointer context.

### Source audit and correction

`src/driver/sce_callback_context.f90:22–35` saves pointers to its
scalar TARGET dummies info/work/domain and makes an owned copy of the
transformation-code vector. Before the correction,
`src/driver/sce_driver.f90:24–26` passed non-TARGET dummies to this
setter. After the setter returned, their saved pointer association
status was undefined under Fortran argument-association rules, even
if a particular compiler retained the addresses.
`FUNCTN` dereferences those pointers during synchronous SCEUA calls.

Add TARGET to just the three scalar driver dummies (and correct the
comment). While sce_driver is active, they are valid targets for the
setter; clear_sce_context nullifies all three pointers and deallocates
the code array before the driver returns. Thus the top-level main
program's non-TARGET actual arguments need no change. No new copies
of FUSE data structures, changes to the setter, optimizer algorithm,
seed, transformations, precision, objectives, NetCDF conventions,
or model equations. Normal-return cleanup remains unchanged; STOP/
ERROR STOP paths terminate the process rather than returning an error
to a reusable calling session.

### Reproduction and targeted tests

The new standalone CTest sce_context_unit compiles the production
sce_driver and sce_callback_context, the real parameter transformation
and FUSE data types. A test-only synchronous SCEUA double invokes the
test callback; it is not linked into fuse.exe and is not a test of
the actual search algorithm. The actual FUNCTN/SCEUA path is exercised
by the existing R integration scripts.

The test checks active pointer identity, mutation visibility of all
three data structures, allocated routing-array access, A/B/A sessions
with distinct objects and transform-code lengths, isolation from prior
targets, a non-TARGET caller matching the CLI declaration, independent
copy of transform codes, parameter count and settings passed to SCE,
evaluation counter reset, deallocation, nullification, and closure of
the SCE ASCII unit. It uses 13 test-double callback invocations in
four sessions. In GNU Fortran, both the pre-fix Release and Debug
test pass all 254 assertions: this is a standards violation with no
observed runtime failure on this compiler, not a reproduced crash.
An ASSOCIATED test by itself cannot prove that an earlier undefined
association was legal.

A diagnostic-only compile check uses a separate copy of the setter
interface with POINTER, INTENT(IN) dummies, requiring valid TARGET
or POINTER actual arguments. With unmodified sce_driver, the compiler
rejects info/work/domain at the setter call; with the corrected driver,
it compiles successfully. This check demonstrates the missing
argument contract; it is not a modification to the production setter
and is not presented as a runtime failure of the original binary.

### Linux verification

GNU Fortran 14.2.0, CMake 3.31.6 and R 4.5.0, serial Release and a
standalone Debug context target with bounds/runtime checks and
invalid/zero/overflow traps. Same pinned reference and toolchain.

| Gate | Result |
|---|---|
| Baseline targeted Release and Debug | Each 254 PASS; no runtime failure reproduced |
| Diagnostic-only compile contract (baseline / candidate) | Exit 1, rejects all three dummies / exit 0 |
| Corrected sce_context_unit Release and Debug | Each 254 PASS, 0 FAIL |
| CTest Release (new sce_context_unit plus previous 12 tests) | 13/13 passed, 0 failures, 64.19 s |
| macOS CTest (owner-reported, 26 December 2026) | 13/13 passed, 0 failures |
| Actual SCE-related focused R suites | physics_mode 31, objective_metrics 64, routing_reset 8, routing_cells 206; 309 checks passed |
| Fresh baseline strict full paired against 2.8c; candidate against fresh baseline | Each 102 PASS, 1 unchanged historical legacy phase XFAIL, 0 FAIL, 0 DIFF |
| Independent full paired numerical identity | 103/103 daily RDS and all raw parameter/statistic arrays exact across prior 2.8c, fresh base and candidate |
| Independent focused integration array comparison | 309 NetCDF output/parameter files, 20,609 raw arrays exactly equal between fresh base and candidate |
| Actual SCE fits | All 10 successful fits (37 callbacks) have exact parameter/statistic arrays and byte-identical optimizer ASCII files, including both physics modes, routing bypass/gamma, full/chunk and fresh vector replay |
| Existing network output_network_chunks.R | 4/4 pass, exact saved output/parameter arrays vs verified 2.8c |
| Patch verification | Clean reconstructed 2.8c checkout; apply --check, apply, diff --check; all four patch files byte-identical to tested source |

No unexpected numerical differences were found. The original and
differentiable-mode trajectories and calibration scores are unchanged
in the tested cases. Historical regression references are untouched.
The code/test/README patch is separate from this plan to avoid
conflicts with the owner's document edits.

### Additional macOS validation (26 December 2026; repository-owner reported)

After applying Task 2.9 on macOS, the owner reported that all 13
registered CTest tests passed. Individual test logs and timings were
not supplied. The independent strict numerical comparisons, diagnostic
compile contract, and Debug checks above remain the Linux evidence,
not a separate macOS comparison. Task 2.9 is ready for the owner to
commit and push to the fork. No source changes were made after validation.

### Limits and remaining decisions

- The unit test exercises synchronous context lifetimes, not general
  in-process reinitialization of the entire hydrology model. Thread
  safety, reentrant/concurrent calibration, MPI behavior, gradient
  interfaces, and recovery from process-terminating errors remain
  outside F14. No changes to globals, RNG state or optimizer convergence.
- The existing real optimizer integration tests are short (one or
  four callbacks). A separate source-audit concern is the implicit
  SCEUA interface: the modern config PCENTO is WP while the fixed-format
  optimizer's implicitly typed PCENTO is default real/MSP, and
  the legacy explicit array extents IPARM=100 exceed the driver's
  usual NOPT-sized actual arrays. These are pre-existing interface
  conformance concerns, not caused by TARGET; the test double deliberately
  matches the modern caller types. No validation of long-run stopping
  criteria or correction of these interfaces is claimed here.
  Review the modern wrapper's argument contract separately before
  certifying longer calibrations; do not change the legacy search
  algorithm or its stopping criteria as part of 2.9.
- macOS validation is complete (owner-reported 13/13 tests passed).
  Review and stage this plan update with the four Task 2.9 patch files
  before the owner commits and pushes to the fork. Next scheduled review:
  Task 2.10 (F22, differentiable snow band-area validation).


## Task 2.10 — F22: differentiable snow band-area validation

### Decision and provenance

- The owner reports Task 2.9 committed and pushed after 13/13 macOS
  CTest tests passed. For 2.10 the owner approved a minimal
  differentiable-snow-only correction; original FUSE behavior and
  equations must remain unchanged. No assistant commit or push.
- Live HTTPS read-only revision verification of the fork was blocked by
  a certificate-chain error; TLS verification was not disabled. The
  working baseline was reconstructed from verified Task 2.6 commit
  `61c315ae670bfde30a9c67d69e62db94a2b7efd1` plus the delivered,
  previously verified 2.8a, 2.8b, 2.8c and 2.9 patches and the
  owner-validated 2.9 plan. All thirteen touched source/test/doc paths
  were compared to the Task 2.9 verification tree, byte for byte.
  Submodule revisions are unchanged. This establishes the tested
  content, not the unavailable latest fork commit hash. The new patch
  was also checked and applied in a separate clean reconstruction; all
  seven initially changed files matched the first verified candidate.
  The subsequent module-placement correction reduces the code patch to
  six files (see addendum below); both the full and follow-up patches
  were independently checked and applied to the appropriate source.
  The type module now matches the Task 2.9 source exactly.
- Historical FUSE at `3df37245c30a9ec7227d92b7ff33242ab937f862`,
  historical controls and saved regression references were not edited.
  No reference promotion. Separate plan replacement is provided so
  owner-local documentation edits do not block the code patch.

### Audit and expected changes

The shared reader in `netcdf/read_elevbands.f90` uses the historical
absolute sum tolerance (1e-2); the differentiable snow kernel in
`physics/update_swe_diff.f90` already imposes 1e-6 and previously issued
a character STOP during integration. The historical original snow
implementation does not impose this stricter threshold. The supplied
valid lumped and distributed elevation-band inputs already satisfy the
stricter criterion. Because band areas are time invariant, the stricter
rule belongs in model setup once the snow model and physics mode are
known. The defect is inconsistent failure timing and status, not the
choice of tolerance or any snow balance equation. Expected change:
active differentiable temperature-index snow cases outside 1e-6
that formerly reached integration now reject before output creation
with a nonzero exit status. All valid cases and original/no-snow
behavior should be unchanged.

### Reproduction before correction

New `snow_band_areas.R` cases use separate deterministic 24-step
NetCDF fixtures for rank-2 HRU and rank-3 grid band-area arrays
(float and double). They include representable sums immediately
inside/outside the threshold, loose sums 0.995 and 1.005, a masked cell
with zero total area, zero-area individual bands, one band, original
and snow-disabled paths, and the shared reader's existing rejections
at sums 0.98/1.02. They exercise full and chunk-7 runs and SCE.
With the fresh unmodified Task 2.9 Release executable: **24 PASS,
7 FAIL**. Six differentiable fixed-parameter runs and one SCE
run stopped with status zero, without a Done marker and after writing
files (two NetCDF products per fixed-parameter run; parameter NetCDF
and optimizer ASCII for SCE). The message was the kernel's character
STOP: Band area fractions do not sum to 1. Both historical-mode and
snow-disabled success cases retained their outputs.

### Minimal implementation

- In `physics/update_swe_diff.f90`, name the unchanged WP value
  `DIFF_SNOW_AF_TOL = 1.e-6_wp` as a public, immutable algorithm constant
  for use in both the setup and the existing defensive kernel check.
  The setup routine imports it directly from `update_swe_diff_module`.
  This is the final placement after the owner requested that
  `types/multibands_types.f90` contain type definitions only.
- In `driver/setup_model_definition.f90`, after model/physics-mode
  selection and before state/output definitions, validate the
  sum of stored band fractions for every unmasked local land unit
  only when physics is differentiable and snow is temperature-index.
  On failure, propagate an error through existing setup/error-stop
  handling. Include the cell indices (global y offset), full-precision
  sum and tolerance in the diagnostic.
- The existing defensive kernel check uses the named constant; no
  change to the inequality, threshold, numerical precision,
  snow equations, weighting, lapse/precipitation corrections,
  state convention, shared reader, or original kernel.
- Register the new R test and document the two tolerances and mode
  applicability in the user guide and regression README. Do not
  normalize input fractions.

### Verification — Linux

Native GNU Fortran 14.2.0/CMake 3.31.6/R 4.5.0, serial FUSE with
NetCDF, Release. The final `ctest --test-dir cmake-build
--output-on-failure -j 4` passed **14/14** tests (48.82 s).
Targeted test: **31 PASS, 0 FAIL**. All seven formerly late
failures now exit 1 before producing any parameter, trajectory or
optimizer ASCII output. Four existing reader rejections match
exactly. The other sixteen successful cases have identical
saved arrays against the fresh baseline, including parameter and
statistic arrays. Input NetCDF fixtures and represented sums
are identical. The independent flat-elevation weighted SWE
and corrected precipitation/snow ledger agree within
9.266e-7 mm (both maxima 9.26513671117846e-7 mm); this includes
the unnormalized near-boundary weights. The valid SCE fit and
parameter replay agree. The final targeted Release reruns against
both binaries reproduce the earlier arrays, ledgers and statuses
exactly.

Strict numerical verification against verified Task 2.9 outputs
and the fresh baseline:

- Full strict regression: 102 PASS, one unchanged historical
  original FUSE phase-equality XFAIL, no FAIL/DIFF in both base
  and candidate. All 103 daily RDS and all raw saved parameter/
  statistic arrays are exactly equal across the three runs.
- Independent exact comparison (not only tolerance-based regression):
  356 successful/unchanged NetCDF files and 23,387 arrays across
  physics-mode, precipitation-phase/transfer, objective-metric,
  routing-reset, routing-cells and snow-band tests. Eleven
  successful SCE parameter/statistic files and optimizer ASCII
  outputs are exact, with 38 callbacks in both baseline and candidate.
  Incomplete baseline failure products are retained as defect
  evidence, not used as successful trajectories.
- Network case: full and chunks 1, 7, 31 exactly equal to prior
  verified Task 2.9 network arrays (flows, observations, time,
  parameter/statistic outputs).
- Supplementary Debug build: bounds checking, floating-point traps
  and backtrace enabled. Initial exact full/chunk parameter
  comparisons exposed a non-deterministic `maxnum_iter` statistic
  in both pre-fix and post-fix binaries: `prelim/init_stats.f90`
  never initializes `work%run%stats%MAXNUM_ITERNS` before the
  maximum operation in `runtime/run_statistics.f90`. Only that
  diagnostic differed; all trajectory arrays and other statistics
  matched exactly. This is a pre-existing Task 2.5a concern, not
  a scientific snow difference. Respect the explicit 2.5a skip:
  no production change to numerical statistics. Retain all raw
  arrays in the new test, but exclude that one undefined diagnostic
  from its full/chunk assertion. With the final assertion, Debug
  reproduction is 24 PASS/7 expected FAIL, and candidate is
  31 PASS/0 FAIL. Release independent comparison still includes
  every variable, including this statistic. No full Debug suite
  certification is claimed.

### Limits and closeout

- Validation is of the existing area-sum tolerance only. It is not
  comprehensive band-file validation (negative/NaN individual
  fractions, dimension consistency, elevation validity and weighted
  elevation operations in the common reader remain separate issues).
  A valid zero-area band is permitted; a masked cell is not tested
  against the strict threshold. The shared reader can still reject
  an invalid band sum before model selection in either mode.
- Direct future callers of the differentiable snow kernel that
  bypass normal CLI setup still encounter its existing defensive
  STOP; changing that call contract is out of scope. MPI, gradient
  interfaces, arbitrary compiler/architecture behavior, and long-run
  optimizer interface concerns documented in 2.9 are not certified.
- The patch is applied to the verified reconstructed Task 2.9
  content. The owner reports that all tests pass on macOS after applying
  the final type-module correction (14 registered tests expected);
  macOS validation is complete. Review and stage this final plan
  with the six code-patch files before committing to the fork.
- Next: Task 2.11, Stage 2 closeout and reference capture. Review
  completed and deliberately deferred findings, preserve existing
  historical reference data and keep remaining scientific changes
  separate. No additional production source changes made for
  closeout here.


### Addendum — owner-requested module-placement correction

The owner noted that `multibands_types` should contain type definitions
only. Agreed: the existing differentiable snow tolerance belongs to
the differentiable snow algorithm, not its data structures. The final
implementation declares the immutable WP PARAMETER in
`update_swe_diff_module` and imports it in the setup validator.
The `multibands_types.f90` file is restored byte for byte to Task 2.9;
no new stored data or constant in that type module. The same value,
comparison, gate, feedback, defensive check and tests are retained.
There is no scientific change.

Both the small follow-up patch (for an already-applied first 2.10
patch) and the revised full patch (for clean Task 2.9) pass
`git apply --check` and application in the appropriate reconstructed
worktrees. Corresponding changed files are byte-identical, and
`git diff --check` passes. The full code patch now contains six files.

Reverification: Release and Debug builds passed; full Release CTest
**14/14** (78.66 s); targeted Release and bounds-checked Debug each
**31/31**. All 27 process statuses and rejection diagnostics, all
31 test statuses, ledgers, sixteen successful RDS files, 31 targeted
raw NetCDF files and SCE ASCII output are exactly equal to the
first verified 2.10 candidate. Fresh full strict regression again
has 102 PASS, one unchanged historical XFAIL, zero FAIL/DIFF; all
103 daily RDS and raw parameter/statistic arrays exactly match the
first candidate. The first verification archive is preserved as
evidence of the initial implementation, with the relocation results
and comparison script in the separate type-cleanup verification
addendum. No reference promotion, commit or push by the assistant.
Do not carry the old type-module modification into the owner's commit.


### macOS validation checkpoint — 26 December 2026

The owner reports all tests pass after the final type-only module
correction. Record the expected full registered macOS suite as 14/14
passed (owner report; detailed CTest transcript and timing not supplied).
Linux verification and exact-output comparisons above remain unchanged.
The six corrected patch files plus this plan are ready for the owner's
commit on `feature/differentiable-v2`. The type-only module and
historical references remain unchanged. No assistant commit or push.
Next task: 2.11, Stage 2 closeout and reference capture.


## Task 2.10a — pathway and solver configuration separation (27 December 2026)

### Owner decision and scope

Physics pathway is a choice of governing equations, not a numerical method.
The original numerical configuration and implementation should remain legacy.
The owner explicitly required that differentiable physics have no dependency
on GETNUMERIX. Separate this software/configuration refactor from the future
SUNDIALS implementation and all changes to scientific equations.

### Audit and implementation

- Restore `src/prelim/getnumerix.f90` byte for byte to its state before
  Stage 2.1 (`f91b3a8^`), including its original two-argument interface and
  18 reads. SHA-256
  `bda93f87aa4f86d5d5b49530b2d6a5d2879fc9f9434a42dcd99a11c868da7659`.
  `setup_domain` calls it only for original physics. Nothing is written
  to the legacy numerical decision variables to simulate its effects.
- The TOML file owns `[model] physics_mode`: exact strings `"original"`
  (default) and `"differentiable"`. The CLI run mode remains orthogonal.
  The original path still requires `model.numerics_file`; differentiable
  physics does not open or require it, even if that path is present.
  An obsolete nineteenth record is ignored by the restored historical
  reader, never a selector. Existing differentiable controls must migrate
  explicitly; omission selects original.
- The optional `[differentiable_solver]` table has four real-valued
  controls matching the supplied historical fixture: `err_iter_func =
  1.0e-12` (half squared residual norm), `err_iter_dx = 1.0e-12`
  (scaled update/line-search threshold), `fracstate_min = 1.0e-8`
  (bounds and conservative clamp), and `max_timestep_minutes = 1440.0`
  (upper limit on forcing interval duration; not a substep control).
  Migrate custom old records 9, 10, 12 and 18 respectively. The TOML
  controls are finite, tolerances and maximum time positive, and the
  fractional floor strictly between zero and one. This explicit validity
  restriction is new for differentiable configuration; previously the
  reader did not validate these reals. Original physics ignores these
  solver values and uses the original numerical file.
- Store settings in a type instance owned by run configuration; pass it
  read-only through `physics_diff` and `implicit_solve`; pass the floor
  explicitly to `get_bounds` and `conserve_clamp`. No stored mutable
  data are added to a types module. The existing single full forcing
  interval implicit Euler scheme, Newton/line search, constant 100
  iteration limit, bounds/clamp, snow, routing, objective calculations
  and original solver files remain unchanged. The differentiable allowlist
  is preserved. The maximum interval guard retains the same minutes-to-days
  conversion and comparison. The prior numerical-method/adaptive flags
  no longer apply: the differentiable solver is intrinsically fixed Euler.
- Model naming uses the existing constant codes 2 and 0 for differentiable
  physics and the original numerical decisions for original physics.
  Preserve the NetCDF parameter inventory: report the four actual solver
  settings, the constant method/time-control codes and actual iteration
  limit 100, not the unused historical 1000. Report the eleven irrelevant
  legacy numerical fields with the existing -9999 fill value. Clarify
  differentiable-only descriptions for method, residual threshold (mm²)
  and maximum interval. Original data and metadata are unchanged.
  Shared diagnostic counters in model_numerix remain; these are not
  configuration loaded by GETNUMERIX. The previously deferred per-step
  diagnostic work (2.5a) and original storage/solver findings remain deferred.
- Both supplied modern control files explicitly declare original physics;
  historical FUSE v1 fixture and reference outputs are untouched. The
  strict reference comparator normalizes only the exact canonical
  `physics_mode = "original"` in the model section; it does not suppress
  arbitrary configuration or output changes.

### Verification and limitations

Before the correction, named TOML selection was rejected and deleting the
legacy numerics file failed in GETNUMERIX. After correction, targeted tests
cover missing, omitted, malformed and contradictory legacy files,
obsolete records, named/default selection, invalid or duplicate TOML
values, explicit defaults, customized controls, fixed-step bound, original
requirements, def/idx/opt/sce without a numerics file and actual parameter
metadata. The migrated 60-status physics-mode suite passes; the time-window
suite also passes. Full Linux Release CTest: **14/14 passed**, 134.63 s
(with concurrent independent checks). GNU Fortran 14.2.0, CMake 3.31.6,
NetCDF-Fortran 4.5.4, NetCDF C 4.9.3 and R 4.5.0. The first combined
test run overlapped the relink of the executable for the final
metadata-label clarification; one routing and one independent metrics
execution returned shell permission denied during the relink. Fresh
runs using the completed executable passed; no numerical discrepancy
or algorithm change was required.

Independent old/new focused suites: all twelve passed after the clean
metrics rerun; the custom settings migrated from the old numerical
records yield exactly the same raw trajectory and active numerical
settings. Comparisons: 535 raw NetCDF files, 315 RDS objects, and 15
byte-identical SCE ASCII logs across the corresponding old/new focused
and full paired cases. The only changed arrays were in 103 differentiable
parameter files, restricted to the eleven inactive legacy fields (fill)
and the actual iteration-limit field (100). All time-series, physical
parameters, objective/statistic values and unaffected metadata arrays
were exact. Full strict paired comparison against the preceding approved
Linux Task 2.10 reference: 102 PASS, one unchanged historical phase-loss
XFAIL, zero FAIL/DIFF. All 103 daily vectors and raw parameter/statistic
arrays exact. Repeated the full strict comparison with the final metadata
label build: again 102 PASS, one historical XFAIL; all 103 raw files and
103 RDS objects exact. Final physics-mode and custom-control raw
comparisons also repeated with the final executable. No historical
reference was promoted or modified.

The patch is relative to the reconstructed verified Task 2.10 tree:
base committed revision `61c315ae670bfde30a9c67d69e62db94a2b7efd1` plus
the previously verified Tasks 2.8a–2.10 patches, including the final
type-module correction. The owner's actual newer fork revision could
not be fetched because remote TLS validation failed; its hash and
byte-for-byte contents are not independently verified. Clean patch
check/application against the reconstructed baseline and byte comparison
of all 31 changed files passed, as did whitespace checking accounting
for the existing CRLF file. The plan is delivered separately to avoid
conflicts with local documentation edits.

No additional numerical solver, sensitivities, MPI, or SUNDIALS support
is introduced. Defaults reproduce the supplied fixture, not arbitrary
custom historical records, which require explicit migration. Retained
shared counters and legacy metadata names do not imply that the
differentiable solver uses the original numerical methods. The claims
above apply to the tested configurations and Linux toolchain, not every
possible user control or platform. See the final metadata-placement and
macOS validation checkpoint below. No assistant commit or push.


### Addendum — PARDESCRIBE metadata placement and final macOS validation
(27 December 2026)

The owner noted that parameter names, descriptions and units belong in
`PARDESCRIBE`, not `DEF_PARAMS`. The small follow-up patch
`FUSE_stage2_task2_10a_pardescribe.patch` makes this organization correction
in exactly two files, `src/util/metaparams.f90` and
`src/netcdf/def_params.f90`. The latter now calls
`PARDESCRIBE(physics_mode)`; the three differentiable-specific descriptions
and units are assigned adjacent to the corresponding entries in
`PARDESCRIBE`. The output inventory and values, original descriptions,
solver controls and scientific equations are unchanged.

The incremental Linux Release build passed. The complete registered
CTest suite passed **14/14** (107.26 s). Before/after comparison of the
ten R regression suites confirmed identical parameter metadata across
294 NetCDF parameter files (all attributes except the expected updated
compilation timestamp), exact 282 saved RDS result objects and 11
byte-identical SCE ASCII logs. The additional raw data comparison of
the fast, full, physics-mode, precipitation-phase, precipitation-transfer
and time-window suites found all 171 raw NetCDF files and their
non-build-time attributes exactly equal. The two-file follow-up
patch was checked and applied against the exact prior Task 2.10a
source, with byte-for-byte destination comparison and whitespace checks
passed. Historical reference archives stay unchanged.

The owner confirmed that a reverse dry-run (`git apply --reverse --check`)
of the follow-up patch succeeded on macOS: the relocation was already
present; no additional application was needed. The owner then reported
**all 14 CTest tests passed** on macOS with the final implementation
(owner report; detailed per-test output and timing not supplied).

The original storage-floor rationale is preserved: `fracstate_min` is
a numerical regularization of admissible storage states, applied
consistently in both differentiable bounds and conservative clamping.
No change to this floor or to the state-constraint algorithm was made.
Reconsidering the floor with future solver and SUNDIALS design is
separate work.

**Task 2.10a status at that checkpoint:** Linux and macOS validation
complete. Superseded by the owner's subsequent commit, push and branch
cleanup, documented in Task 2.11 below. The combined Task 2.10a
source, tests and documentation diff comprises 32 files besides this
plan. No commit or push by the assistant. Next: Task 2.11, Stage 2
closeout and reference capture; maintain the documented owner-approved
deferrals and preserve all historical regression references.

## Task 2.11 — Stage 2 closeout and reference capture (27 December 2026)

### Scope and source provenance

This task closes the **owner-approved Stage 2 forward-correction and
regression milestone**, not the entire forward-model scientific audit.
No change to Fortran, scientific equations, numerical settings,
regression expectations, test controls, submodule pins, or historical
references is required. The next solver and derivative work must treat
the remaining findings as open requirements.

- The owner reports that the cleaned branch and the two separate branches
  preserving the SUNDIALS audit and CENTURY preprocessing are pushed to
  the fork, and all **14/14 registered CTest tests passed on macOS** on
  the cleaned branch (no individual timings or native paired-reference
  comparison supplied).
- Tested source: `83754f950fa7af750c4272347992d86048150be2`,
  verified from the owner-provided Git bundle
  `FUSE_stage2_83754f9.bundle` against the known prerequisite
  `61c315ae670bfde30a9c67d69e62db94a2b7efd1`. The bundle was verified
  and fetched into a local scratch-only ref, and a detached clean
  worktree built at the full commit. The actual Git tree also exactly
  matches the reconstructed final Task 2.10a tracked source.
- Cleaned range `d076d98..83754f9`: 17 commits. Task 2.9 and 2.10
  acquired new hashes when the history was rewritten. The two removed
  unrelated commits were `7f39eaf` (SUNDIALS audit) and `c9d34ae`
  (CENTURY preprocessing); neither belongs to the cleaned branch.
  Separate branches are preserved by the owner; local verification of
  the uploaded bundle does not independently verify their remote tips.
- Pinned dependencies: mizuRoute
  `28514dea3fd28a2f820c7ecaa9014f820c1bb220`, toml-f
  `28f4601fe0992ed17a6b97e230a61289f56bcd8e`.
  Legacy comparison source is the unchanged pinned FUSE v1 revision
  `3df37245c30a9ec7227d92b7ff33242ab937f862`.
- The untracked `test/CAN_05BB001/distributed/input/hydrofabric_mizuRoute_new.nc`
  in the owner's macOS status is the configured augmented hydrofabric
  output (see `hfabric_newfile` in TOML). It is not part of the
  committed source/reference fixture. Leave it untracked unless the
  owner makes a separate decision about retaining generated files.
- `GETNUMERIX` is again identical to the base `d076d98` implementation.
  Differentiable solver settings are independent of the legacy numerics
  file. No further refactor is needed for this closeout.

| Retained commit | Purpose |
|---|---|
| `cd92783` | Initial design specification |
| `afc750c` | Technical audit |
| `4e05c3d` | R regression framework |
| `f91b3a8` | Task 2.1 physics selection |
| `fe50f8d` | Task 2.2a precipitation phase |
| `d03d9b0` | Task 2.2b rainfall transfer |
| `c2fd58a` | CMake and regression integration |
| `b606f92` | CMake simplification |
| `9a5560a` | Task 2.3 NetCDF output and lifecycle |
| `e050b9d` | Task 2.4a physical time windows |
| `61c315a` | Task 2.6 objective metrics |
| `a2ab288` | Task 2.8a routing evaluation reset |
| `0fe63e7` | Task 2.8b per-land-unit routing history |
| `0afd47d` | Task 2.8c routing horizon guard |
| `f07788b` | Task 2.9 SCE callback target lifetime (rewritten) |
| `40e82cd` | Task 2.10 differentiable snow areas (rewritten) |
| `83754f9` | Task 2.10a physics/solver TOML; legacy GETNUMERIX; metadata placement |

Tasks 2.5a (diagnostics), 2.5b (legacy adaptive Euler) and 2.7
(storage floors) remain intentionally skipped; absence of a change
does not certify correctness. In Task 2.6 we corrected the modern
shared metric path used by differentiable physics, without changing
the pinned legacy code. The Task 2.2a modern original phase-partition
correction predates the more restrictive later owner scope decisions;
it is explicitly retained, not reverted or hidden by a baseline change.

### Verification and new reference

A fresh out-of-tree Linux Release build used GNU Fortran 14.2.0,
NetCDF-C 4.9.3, NetCDF-Fortran 4.5.4, CMake 3.31.6, R 4.5.0 and
`OMP_NUM_THREADS=1`. The executable reports the full verified Git hash.
The exact committed source and submodules remained unchanged.

| Gate | Result |
|---|---|
| Bundle prerequisite, exact commit and tree comparison | Pass; no differences from final reconstructed Task 2.10a |
| Clean Release build | Pass |
| All 14 registered CTest tests | Pass (133.37 s); four compiled/smoke tests and ten R suites |
| Owner macOS CTest after branch cleanup | 14/14 pass; owner report |
| Full paired native R strict reference (prior Task 2.10a) | 102 PASS, 1 unchanged historical legacy XFAIL, 0 FAIL/DIFF (72 modern passes, 30 legacy passes, 1 legacy XFAIL) |
| Strict reread/re-execution against new Stage 2 Linux reference | 102 PASS, 1 unchanged historical legacy XFAIL, 0 FAIL/DIFF; identical status inventory |
| Raw comparison against last Task 2.10a focused CTest results | 492 NetCDF files including all variable/dimension data and non-provenance attributes exactly equal; 282 RDS objects and 11 SCE ASCII logs exactly equal |
| Additional R suites outside CTest | 26/26 checks passed across output_swe (4), output_chunks (8), output_finalize (10), output_network_chunks (4) |
| Independent full R diagnostic analysis | Pass; 45 mm pulse/phase closure in modern cases; historical legacy equality loss retained |
| SHA-256 manifest and archive integrity | 5,308 SHA-256 entries verified before compression and after independent archive extraction |

The complete validated CTest set is version, metrics_unit,
routing_reset_unit, sce_context_unit, fast, full, physics_mode,
precipitation_phase, precipitation_transfer, time_windows,
objective_metrics, routing_reset, routing_cells and snow_band_areas.
The raw before/after check excluded only four build/source provenance
attributes; changed values were limited to `fuse_build_time` and
`fuse_git_hash` (492/492 each); branch and version were identical.
The comparison explicitly checked the full actual hash in each new
modern NetCDF file. No comparator tolerance, fixture or reference
was changed.

There are no unexpected numerical differences to resolve. The
independent analysis again shows the expected modern phase partition
(45 mm received for 45 mm input; the pinned v1 equality case receives
0 mm and is XFAIL). The ordinary rainfall pulse receives 45 mm in
both versions. The original explicit/implicit comparison's runoff
RMSE decreases from 1.1235813 to 0.2717705, 0.0678070 and
0.0112450 mm/day as the maximum internal step decreases from 1440
to 360, 90 and 15 min, respectively. This diagnostic is not a test
of the future SUNDIALS method.

The known original storage-floor diagnostics remain visible:
the `field_prms` and `field_sac` accumulated soil defects on
floor-hit intervals are about -1.643 mm and -0.195 mm, respectively
(the signed convention of the independent R ledger). These are not
new discrepancies: the strict earlier reference agrees. The owner
explicitly deferred changing inherited storage floors (2.7). No claim
is made that every accepted-step residual or every scientific flux
balance is correct. The independent anchor KGE using Pearson's
correlation is -0.177663490238876, distinct from the historical
normalization diagnostic -0.177713668877213 (Task 2.6).

New reference archive: `FUSE_stage2_linux_reference_83754f9.tar.gz`.
Its `reference/` directory contains provenance, version, tracked
source checksums, CMake configure/build logs and cache, full CTest
logs/results, both full native paired R runs, the analysis tables
and PDF, four focused extra R suites, comparison script/logs, and
SHA-256 inventory. The build objects and the developer's local
source tree are not included. Extract into an empty location;
verify the manifest from inside `reference/` with
`shasum -a 256 -c SHA256SUMS`. The actual repository is identified
by the full verified commit and pinned submodules; historical
references remain separately available. Archive SHA-256:
`ecc2c1baf32d300f4af53c8e67a54a95fecff469c6e98e6cf4640157064c10fb`.

All prior R, NPZ and task-candidate references remain untouched. This
capture creates a separately versioned **Stage 2 Linux reference** for
the exact committed revision. It is not an instruction to overwrite a
historical reference or to expect bitwise identity between a Linux
and macOS build. The full R matrix exercises original-mode FUSE and
the historical legacy executable. Differentiable-mode evidence comes
from the focused registered tests and the additional applicable
output-lifecycle checks, on their specific supported model tuples.
Passing these tests does not certify the complete differentiable
trajectory, derivatives or other unsupported combinations.

The standalone capture script is provided for repeatable reference
generation. The closeout documentation/tooling patch installs it as
`test/regression/capture_reference.sh`; no scientific source or test
expectations are modified. The script requires the clean commit by
default, checks the submodule pins and tracked changes, builds Release, checks the exact
14-test registration, saves test logs/raw results, runs the full R
matrix and strict replay against the newly captured raw reference,
runs the four additional focused R suites, and writes SHA-256
manifests. The final delivered script batches the checksum inventory
for speed, instead of invoking shasum once per file; the batched
implementation was verified against the complete 5,302-entry serial
inventory from the scratch reconstructed capture. All 5,308 exact-commit
archive entries were checked after independent extraction. The script
writes to a new external directory, never overwrites or automatically
promotes a reference. The optional earlier reference
must be from a compatible native toolchain. A separately built
pinned legacy executable is optional for a modern-only capture;
without it the historical paired comparison is not rerun. Report
those cases separately.

Suggested native macOS reference capture, *before* copying this
updated plan into the clean checkout:

```bash
cd ~/models/fuse
git rev-parse HEAD
git status --short --branch
git submodule status --recursive
mkdir -p "$HOME/data/fuse/regression/reference"
bash ~/Downloads/FUSE_stage2_capture_reference.sh \
  "$HOME/data/fuse/regression/reference/stage2-mac-83754f9"
```

Use the existing working compiler/NetCDF/R environment and append the
same CMake discovery arguments as the verified local build if needed.
If available, set `FUSE_LEGACY` to the clean pinned legacy checkout with
a prebuilt executable, and `FUSE_PRIOR_REFERENCE` to a compatible
native R reference containing `cases.json` and `status.csv`.
Do not compare a macOS run strictly to the Linux capture. If the plan
has already been committed, use a clean detached worktree at
`83754f9` with the pinned submodules to reproduce the exact reference.
The script ignores untracked files, records them in provenance and
uses committed fixtures in regression runs; do not add generated
hydrofabric files as part of the closeout commit. On success review
`reference/ctest.log`, `reference/full/status.csv`,
`reference/full-repeat/status.csv`, `reference/full-report/`,
`reference/extra/*.log` and the SHA-256 integrity report.

### Audit disposition at closeout

This is a disposition of the existing audit findings (F01–F23), not
an assertion that the original audit has been superseded. Keep the
audit itself unchanged as the historical scientific and software
assessment. In the table, "addressed" is limited to the exercised
supported configurations and the correction indicated.

| Finding | Disposition at Stage 2 closeout |
|---|---|
| F01 pathway selector | Addressed 2.1 and 2.10a; explicit validated TOML selection and solver controls. |
| F02 no-snow effective rainfall | Addressed 2.2b for supported differentiable rainfall correction and soil transfer; not an expansion of the allowed model structures. |
| F03 canopy carry/output | Open inherited original-mode issue; original behavior preserved. Canopy is not supported in differentiable mode. No new canopy law or unapproved fix. |
| F04 hillslope delay history | Addressed 2.8a/b for independent evaluations and per-local-land-unit histories, including masks, cell order and chunks. |
| F05 implicit convergence/fallback | **Open, critical**: accepted residual, consistent state and flux, and failure/rollback are not certified. Next differentiable solver design gate. |
| F06 ARNO endpoint/root feasibility | **Open, critical**: saturated-area domain, full-store spill and feasible endpoint law remain a scientific/numerical design decision. |
| F07 adaptive Euler low estimate | Owner-deferred with 2.5b, original behavior retained; differentiable path has fixed implicit Euler restrictions. |
| F08 threshold equality | Addressed 2.2a in modern original path; retain historical v1 XFAIL (45 mm lost at equality). |
| F09 objective metrics | Addressed 2.6 in the modern shared path, including transforms, masks and invalid scores; pinned legacy unchanged. |
| F10 Jacobian and full sensitivities | Open; incomplete state/parameter/routed objective derivatives. |
| F11 snow derivatives | Open; parameter order, carry and metadata of derivative results not certified. F22 validation is not derivative support. |
| F12 smoother/percolation derivative chain | Open; future discrete tangent verification. |
| F13 clamp of unlimited water | Open; distinguish physical capacities and numerical regularization/fallback. The inherited storage-floor behavior remains owner-deferred (2.7). |
| F14 SCE pointer lifetime | Addressed 2.9 in modern synchronous SCE callbacks, including sequential fits; not a concurrency guarantee. |
| F15 MPI metrics/reductions | Open; no certification of multi-rank objective or SCE behavior. |
| F16 network routing evaluation state | Open; existing network/chunk cases do not establish complete reset, remapping or distributed trial correctness. |
| F17 retained routing length | Addressed horizon bound and error forwarding in 2.8c. Gamma equations, normalization and probability thresholds unchanged. Tail diagnostics not added. |
| F18 negative-deficit fractional powers | Open for potentially unsupported or inherited structures; no behavior change authorized. |
| F19 nonconservative toy projection | Open design finding; do not transfer the toy projection into production as a fix. |
| F20 model-instance isolation | Open; shared global data and thread-safety limitations persist despite scoped routing and SCE fixes. |
| F21 gamma/Weibull alternative | Optional future scientific hypothesis; original gamma law preserved. |
| F22 snow area tolerance | Addressed 2.10: existing differentiable tolerance enforced at setup, legacy common reader unchanged. |
| F23 adaptive step history | Open inherited original-mode concern, related to owner-deferred 2.5a/b; no claim of adaptive multi-cell equivalence. |

Original solver diagnostic counts and storage-floor mass-balance
defects remain documented; do not mistake stable numerical regression
outputs for physically correct results. In particular the existing
analysis's "code_convention_KGE" value denotes the *historical*
normalization convention, not the corrected modern KGE (2.6).
The modern focused objective-metric tests supply the independent
verification of corrected arithmetic.

### Closeout decision and next recommended stage

**Task 2.11 is complete.** The scoped Stage 2 corrections and
forward-regression milestone meet the owner-agreed acceptance gates:
14/14 CTest tests on Linux and owner-reported macOS, strict paired
Linux reference and replay with the original XFAIL retained, 26/26
extra output checks, and exact raw regression parity. The exact-
revision Linux reference is captured and integrity verified as a
separate version; retain historical references and use the new
archive as the Stage 2 reference after owner review. A separate
native macOS raw reference is optional; the macOS CTest gate has
already passed. This closeout is not a claim that all audit P0
findings are resolved, or that the differentiable solver is ready
for end-to-end gradients.

Before pursuing gradients or changing integrators:

1. Synchronize reviewed design revision 0.2 with Git as a separate,
   explicitly reviewed documentation change (Git still has revision
   0.1; the prior audit commit did not update the specification).
2. Define the agreed conservative differentiable forward equations,
   state domains, endpoint behavior, accepted-solution criteria,
   residual and flux consistency, and failure/rollback tests (F05,
   F06, F13). Start with the minimal supported two-store configuration;
   distinguish scientific changes from numerical implementation.
   Preserve original FUSE and its test references.
3. Review the separately preserved SUNDIALS audit on its own branch.
   Evaluate integration options against these same scientific and
   acceptance criteria, without automatically importing that audit or
   CENTURY preprocessing into the Stage 2 branch. Establish stable
   forward trajectories and mass-balance checks before sensitivity
   certification.
4. Subsequently verify the first discrete tangents, snow and delay
   sensitivities and eventually objective gradients with independent
   directional tests. Do not claim arbitrary tuple, MPI, thread-safe,
   canopy or end-to-end gradient support from Stage 2.

No assistant commit, push, history rewrite or upstream modification
was performed during Task 2.11. Final plan/closeout documentation
should be committed by the owner to the fork only; no generated
regression output belongs in that source commit.
