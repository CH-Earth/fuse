# Differentiable FUSE v2 — Stage 2: forward-model correctness

**26 December 2026 · Task 2.1 revised numerix selection review checkpoint**

Status: selector correction implemented and tested locally; no commit or push.
This note distinguishes the user's Stage 2 task numbering from the roadmap
in design revision 0.2 (where this work is part of Stage 1, forward correctness).

## Provenance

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
| 2.4 | Time/obs interval selection in `runtime/get_time_windows.f90`, hydromet reader, evaluation alignment. | Specify midnight/interval-boundary and inclusive/exclusive semantics first; recommended start-inclusive/end-exclusive physical interval selection with explicit migration of inclusive end-date controls. Daily/subdaily, leap/year boundaries, partial evaluation windows; align actual forcing records and compare equivalent trajectories before accepting changed periods. |
| 2.5a | Per-step solver diagnostics in `runtime/ode_int.f90`, `runtime/fuse_solve.f90`, `runtime/run_statistics.f90`, `util/varextract.f90`. | Fixed/adaptive methods, multi-substep and nonlinear cases; per-step counts/aggregate sums and max iterations, chunk parity. Distinguish per-cell and per-interval diagnostics. |
| 2.5b | F07: original adaptive Euler reads unassigned STATE1_LO. | Reject explicit/implicit Euler with adaptive control before integration; keep other supported combinations unchanged. Stage 2.1 already rejects non-fixed implicit Euler in the differentiable path. |
| 2.6 | Objective arithmetic in `runtime/metrics.f90` and `runtime/run_statistics.f90`, observation mask and transforms (F09). | Pearson uses consistently normalized sample or population covariance and variance; independent R examples for KGE/KGEP/NSE, transformed and missing series, constant series, exact matches. Explicit invalid scores; fixed-parameter states/fluxes unchanged. |
| 2.7 | Minimum storage and water balance; state initialization, `runtime/fuse_solve.f90`, `physics_orig/fix_states.f90`, `solver_orig/limit_xtry.f90`. | Dry-down, sustained drainage, isolate projections/limiters/round-off with ledger. Do not remove numerical floors or introduce new state solution method without separate decision. |
| Further audit checkpoints before certifying forward foundation | F03 original canopy carry, F04 per-cell delay isolation, F14 SCE target lifetime, F22 band-area tolerance; F05/F06/F12/F13 accepted-step, ARNO and clamp issues. | Canopy pulse/dry PET, multi-cell reversed-order/masked runs, repeated in-process evaluation, band-area tests. The conservative two-store solve and endpoint law are separate scientific/numerical design stages under revision 0.2; do not conflate selection with solver correctness. |

For each change capture a reproducing test, state expected changed variables
and domains before running, implement smallest correction, run fast then full
strict native baseline, analyze intentional differences and independent physical
criteria, and record the results. For intentional physics changes, retain
historical XFAIL evidence and promote only affected tests after review; version
new reference data, never overwrite Stage 1. No new reference required for 2.1
because existing original numeric data agree exactly. Any new test expectation
for experimental diff physics must be distinguished from a certified baseline.

## Task 2.1 — decision and implementation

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
| F07 and per-step diagnostic broadcast | Historical behavior preserved. | 2.5. |
| KGE covariance normalization, F09 | Independent Pearson KGE -0.17766349 vs current code convention -0.17771367 for field anchor. | 2.6. |
| Storage floors | Residual associated with minimum states -1.64295 mm (PRMS), -0.19491 mm (SAC), unchanged. | 2.7. |
| SCE output handle | One callback computes valid objective, but program prints Closing output file and returns before Done in both prior original and new diff executable; XFAIL. | Separate lifecycle correction under 2.3b, verify error and finalization. |
| F03/F04/F14/F22 etc. | Not corrected or newly certified. | Further audit checkpoints as above. |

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
