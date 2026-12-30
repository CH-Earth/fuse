# Runoff routing stress tests

These tests use the production QTIMEDELAY and Q_OVERLAND routines and the
two Decision 8 choices rout_gamma and rout_lognm. No legacy executable is
required. Run from the checkout root with R, ncdf4 and the standard FUSE
build dependencies. The commands below use the macOS shell.

```bash
export FUSE_BUILD="$PWD/cmake-build"
cmake -S . -B "$FUSE_BUILD" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON -DFUSE_SUNDIALS=ON
cmake --build "$FUSE_BUILD" --target fuse routing_stress --parallel 4
Rscript test/stress/routing.R grid
Rscript test/stress/routing.R smoke
export RT_WORKERS=6
caffeinate -i Rscript test/stress/routing.R pilot
caffeinate -i Rscript test/stress/routing.R full
```

The stress driver is an explicit CMake target outside regular CTest.
SUNDIALS may be disabled. The paired runs always use one implicit Euler
step per forcing interval. FUSE_EXE can override the default bin/fuse.exe.
On Linux omit caffeinate -i. Run one command at a time. Inspect the pilot
before proceeding. No Century inputs are needed for grid or smoke.

## RT1

The grid covers 1,000 logarithmically spaced means from 0.01 to 5 days
at 15 minutes, 1, 3, 6, 12 and 24 hours for both distributions. Each
kernel receives a 64-step impulse, constant input, seeded random input
and intermittent pulses in separate cells. The driver repeats each run
in reverse cell order, requiring exact agreement and an empty initial
queue. It checks cumulative water balance including the pending queue
at every step. R checks the retained length against the 0.999 quantile,
the normalized weights against pgamma and plnorm, and all four responses
including the pending tail against independent FFT convolution. The weight
sum tolerance is 1e-12. Absolute error limits are 1e-10 for weights,
outlet rates (mm/day) and depth balance (mm). Six additional daily cases
test means of 120, 150 and 200 days, including rejection below 99% coverage.
The output is FUSE_BUILD/rt1/rt1.csv. The four input columns give maximum
absolute errors. An expected rejection has zero bins and no error values.

## RT2

The smoke test creates a disposable Bow River fixture with a prescribed
reference baseflow and a two-day mean travel time. It runs the production
executable, checks both 26-bin responses and the adaptive 9- and 11-bin references, resumes, regenerates the
report and tests rejection of altered inputs and upstream differences.

The Century runs default to the following paths.

- CENTURY_DIR defaults to ~/data/fuse/century.
- RT_REFERENCE defaults to CENTURY_DIR/stress/fourway_112x100_qbsat_direct/experiment.rds.
- RT5_OUT defaults to CENTURY_DIR/stress/routing_fixed.
- RT_WORKERS defaults to 6. Use 1 for serial execution.

The existing direct-QBSAT reference and prepared modern domain inputs
are read-only. The runner checks basin order, decisions, input checksums,
parameter names and indices. It reconstructs direct.nc from the archived
ensemble and double-precision direct rates, without resampling or rounding
via CSV. It uses the archived simulation and evaluation dates, start
inclusive and end exclusive after converting the last included days.
The reference must contain all 112 basins and the direct rates for every
vector. A larger compatible ensemble requires a separate RT5_OUT.

The pilot uses sets 1 through 5 for every basin. Full uses every archived
row, including the pilot. With 100 vectors this gives 560 pilot pairs
and 11,200 full pairs. Only the routing decision changes within a pair.
The existing backend checks enforce differentiable physics, implicit Euler
and one substep. Both runs must reproduce the intended active parameters.
All exported upstream arrays, native solver statistics, ordered fallback
warnings and hillslope balance summaries must match exactly. The one-step
Euler output can broadcast solver counters. Fallback counts come from
the warning log, which does not establish precise fallback timestamps.

Each member also has to pass the independent R convolution audit.
The absolute discrepancy in mm/day must not exceed 5e-7 times
(1 + absolute reference rate). The audit uses all simulated days and
the existing NetCDF storage precision tolerance. Balance residuals are
reported without correction. The end-state land ledger starts at the
second interval because the initial soil state is absent from the file.

Successful pairs are checkpointed under pairs/BASIN/pNNNN/result.rds.
The first set per basin and pairs with fallback or nonconvergence also
retain daily.rds. Failed attempts retain controls, logs and native output.
Repeat the same command to resume. A changed executable, script, template,
reference or input requires a new RT5_OUT. Keep the same build and paths
from pilot through full. After correcting a transient failure, completed
pairs are reused and failed pairs get new attempt directories.

## RT3

The pilot and full directories each contain pairs.csv, overall.csv,
basins.csv, delay.csv and routing.pdf. Regenerate the full report from
complete checkpoints with the following command.

```bash
Rscript test/stress/routing.R report
```

Differences are lognormal minus gamma. Positive delta_peak_day means a
later peak. Peak day is the first maximum indexed from 1 in the evaluation
window. KGE and NSE use the common finite observation mask. Undefined
scores are NA and each summary gives its finite count. Peak rates,
non-exceedance quantiles Q01, Q05, Q95 and Q99, and paired RMSE use all
evaluation days in mm/day. Final pending depth (mm) is reconstructed
from the reference queue over the full simulation. Effective lag moments
use lag zero for the current bin. Delay groups use TIMEDELAY divided by
forcing duration, not an internal solver step. Summary quantiles describe
the distribution across pairs and do not constitute confidence intervals.

## RT4 — Routing differentiability and truncation

From the repository root with BUILD_TESTING enabled, run

```sh
export FUSE_BUILD="$PWD/cmake-build"
cmake --build "$FUSE_BUILD" --target routing_audit --parallel 4
Rscript test/stress/rt4.R smoke
Rscript test/stress/rt4.R full
```

The standalone target calls production QTIMEDELAY and Q_OVERLAND. No soil
integration or Century input is needed. Smoke samples the grid and cutoffs.
Full uses 1,000 log-spaced TIMEDELAY values from 0.01 to 5 days per law
and forcing step (15, 60, 180, 360, 720 and 1440 minutes). Shape is fixed.
The weights represent an impulse. A second check routes four pulses and
includes the complete tail. Outlet rates are in mm/day.

For fixed bin count, the R reference uses dF(t)/dmu = -t f(t)/mu for
arithmetic mean mu, differences the derivatives at bin edges, and
differentiates the normalization. The weight and full outlet derivatives
must each sum to zero. Centred differences use five relative steps from
1e-2 through 1e-8. Smooth errors are the maximum absolute discrepancy
divided componentwise by one plus the absolute analytical derivative.
The tolerance allows for second-order truncation and roundoff amplified
by division by the perturbation.

Each switch occurs at mu = k dt / q, where q is the 0.999 quantile
for unit mean. Compare the two normalized kernels at that same mean,
padding the shorter one with a zero, and verify against production runs
at relative offsets of +/-1e-9. A crossing stencil measures a secant.
Its adaptive derivative error is NA. A passing run confirms the predicted
jumps. It does not imply differentiability at the switches. With only
one bin the normalized weight is always one and its derivative is zero.

The R-only fixed horizon uses the larger unit quantile across both laws
and the maximum perturbed mean (5.05 days), rounded up to whole bins.
This gives 26 daily bins. This comparison retains finite normalization
and removes changes in bin count. It does not alter production routing.

Results under FUSE_BUILD/rt4 (rt4-smoke for smoke) include summary.csv
(by law and step, derivative errors at 1e-5), grid.csv (all stencils),
steps.csv (errors and crossing counts by perturbation), switches.csv
(one-sided jumps), secants.csv (first, middle and last switch per case)
and audit.pdf. The plots show jump sizes and the middle switch's slopes.

### Optional replay of retained RT2 hydrographs

```sh
export RT_OUT="$HOME/data/fuse/century/stress/routing_pairs"
Rscript test/stress/rt4.R century
```

Use the complete RT2 directory with the original experiment and p0001
daily and result files for all 112 basins. The replay verifies archived
outlets, uses the full runoff history for convolution, and summarizes
the evaluation window in rt4/century/replay.csv and summary.csv.
Fixed-horizon differences use the saved delay. Jump statistics use
the nearest hypothetical cutoff for each law. These results describe
one parameter set per basin. The replay leaves RT2 files untouched.

## RT5 — Fixed support for differentiable physics

The original physics mode, the RT1 grid and the RT4 native probes retain
adaptive truncation. RT4 century reads the old adaptive archive. The
paired runner now uses fixed support and writes to RT5_OUT. Keep RT_OUT
pointing at the previous RT2 experiment.

For differentiable gamma and lognormal routing, QTIMEDELAY searches
integer bin counts at each initialization using the forcing interval and
the TIMEDELAY upper bound from the constraints file. The design mean
is 1.01 times that bound, covering the largest RT4 perturbation. Choose
the first bin where both CDFs reach 0.999 at the design mean, subject
to the existing ceiling of 500 days rounded up to whole bins. This
works because shape is fixed and both quantiles scale with mean. If
shape becomes adjustable, include its entire admissible range here.

At a five-day upper bound this gives 26 daily bins or 2461 quarter-hourly
bins. The same length applies to every trial mean. Both kernels retain
all bins, including numerically zero weights, and normalize their CDF
increments. The 0.99 minimum coverage check still applies to the actual
kernel when the horizon is capped. Bypass and queue reset are unchanged.
Short delays can still have negligible sensitivity at coarse resolution.

Build the routing_audit target as in RT4, then run

```sh
Rscript test/stress/rt5.R smoke
Rscript test/stress/rt5.R full
```

The full test compares native weights and the complete outlet response
to the R reference and checks derivatives for 60,000 grid stencils,
6,181 former cutoffs (relative step 1e-5), and 180 stencils with a
2.5-day upper bound. Every native call checks the expected bin count.
Find probes.csv and summary.csv under FUSE_BUILD/rt5 or rt5-smoke.

For Century use the paired runner above and the existing RT2 full report.

```sh
export CENTURY_DIR="$HOME/data/fuse/century"
export RT_REFERENCE="$CENTURY_DIR/stress/fourway_112x100_qbsat_direct/experiment.rds"
export RT_OUT="$CENTURY_DIR/stress/routing_pairs"
export RT5_OUT="$CENTURY_DIR/stress/routing_fixed"
caffeinate -i Rscript test/stress/routing.R pilot &&
  Rscript test/stress/rt5_compare.R pilot
caffeinate -i Rscript test/stress/routing.R full &&
  Rscript test/stress/rt5_compare.R full
```

The pilot uses five sets across all basins. Full resumes those pairs.
The new horizon.csv reports fixed support, run time per member and
differences from rerouting the same runoff adaptively. Both reference
convolutions use the entire warmup before evaluation. The comparison
script matches the archived ensemble, dates, rates, routes, basin IDs,
adaptive counts and peak magnitudes. It writes fixed_minus_adaptive.csv
with changes in scores, peak discharge and peak timing from the two
experiments. Daily RMSE and maximum absolute differences are computed
from the two reference convolutions because RT2 retained only selected
daily series. Times include model I/O and do not isolate routing cost.
