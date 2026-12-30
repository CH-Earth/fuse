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
executable, checks the 9- and 11-bin responses, resumes, regenerates the
report and tests rejection of altered inputs and upstream differences.

The Century runs default to the following paths.

- CENTURY_DIR defaults to ~/data/fuse/century.
- RT_REFERENCE defaults to CENTURY_DIR/stress/fourway_112x100_qbsat_direct_core/experiment.rds.
- RT_OUT defaults to CENTURY_DIR/stress/routing_pairs.
- RT_WORKERS defaults to 6. Use 1 for serial execution.

The existing direct-QBSAT reference and prepared modern domain inputs
are read-only. The runner checks basin order, decisions, input checksums,
parameter names and indices. It reconstructs direct.nc from the archived
ensemble and double-precision direct rates, without resampling or rounding
via CSV. It uses the archived simulation and evaluation dates, start
inclusive and end exclusive after converting the last included days.
The reference must contain all 112 basins and the direct rates for every
vector. A larger compatible ensemble requires a separate RT_OUT.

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
reference or input requires a new RT_OUT. Keep the same build and paths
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
