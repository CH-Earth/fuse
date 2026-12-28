# Simulation setup

The simulation setup defines how the hydrologic model is applied and
evaluated. This includes the simulation period, the evaluation period,
the objective function used for model assessment, calibration options,
the spatial configuration, and the locations of the input, output, and
settings files.

These settings are specified in a TOML control file, which serves as the
primary entry point for a FUSE simulation. An example control file is
provided with the Bow River test case:

```text
test/CAN_05BB001/lumped/settings/fuse_v2/fuse_control_CAN_05BB001.toml
```

The control file is organized into several sections, each defining a
different aspect of the simulation setup.

| Section | Purpose |
|---------|---------|
| `filepaths` | Defines the locations of the input, output, and settings directories. |
| `input` | Specifies the forcing and elevation-band input files. |
| `model` | Identifies the settings files that define the model structure, parameter definitions, and numerical solution methods. |
| `spatial` | Defines the spatial configuration, including catchment mode or grid mode and the use of elevation bands. |
| `forcing_coords` | Specifies the names of the coordinate variables in the forcing dataset. |
| `forcing_vars` | Specifies the names of the meteorological forcing and observed streamflow variables in the forcing dataset. |
| `output` | Defines output options, including the model identifier and variables to write. |
| `run_periods` | Specifies the simulation and evaluation periods. |
| `calibration` | Defines the objective function and any transformations used during parameter estimation. |
| `sce` | Specifies the control parameters for the Shuffled Complex Evolution (SCE) optimization algorithm. |

## Physical simulation and evaluation windows (modern FUSE)

The four `run_periods` dates refer to **physical interval boundaries**:
starts are inclusive and ends are exclusive. For example:

```toml
[run_periods]
date_start_sim  = "2000-01-01"
date_end_sim    = "2000-01-04"
date_start_eval = "2000-01-02"
date_end_eval   = "2000-01-04"
numtim_sub_str  = "-9999"
```

With daily midnight-to-midnight forcing, this selects three simulation
intervals (January 1, 2 and 3) and two evaluation intervals (January 2 and
3). Date-only strings mean midnight; use `YYYY-MM-DD HH:MM[:SS[.fraction]]`
(or a T separator) for subdaily boundaries. Dates and NetCDF reference
times use the same time basis as the input; no timezone conversion is
performed. Modern Gregorian dates (from 1582-10-15) are supported,
with standard, gregorian, or proleptic_gregorian calendar metadata.

Both controls must match stored lower/upper NetCDF time bounds, with
only a small double-precision arithmetic allowance (eight ULPs of the
absolute Julian-day values, about 0.32 milliseconds for modern dates).
An empty, reversed, out-of-range or unaligned window fails during setup.
Evaluation must be contained in the simulation. The final upper bound
of the forcing file is a legal exclusive end. Forcing and observation
axes must have positive, regular, contiguous intervals, with authoritative
bounds; the model does not infer intervals from coordinate labels.

Only complete observation intervals contained in the evaluation window
are scored; their bounds must align with complete model intervals. Finer
observations are not supported. When observations are coarser, simulated
runoff is duration-averaged over those intervals, and the model-time
observation output is missing. At equal resolution the trajectory
observation output is aligned to the native observation bounds; times
outside observation coverage are missing.

Output time remains the interval midpoint. Forcing and flux values
refer to that interval, and stored state values refer to its beginning;
the exclusive end does not add a final state row. Spin-up runs normally
from simulation start but is excluded from the evaluation window.

### Migrating old controls

Do not simply add one day to the historical end date. Previous modern
FUSE selected the nearest midpoint at both ends, including both selected
records. A midnight tie on the bundled daily axis selected the preceding
record. For an equivalent period, find the actual historical first
and last selected records and use their lower and upper bounds,
respectively, for **both** simulation and evaluation.

The two bundled modern CAN_05BB001 controls have been migrated from
`1987-01-02 / 2009-12-31` to `1987-01-01 / 2009-12-31` for simulation,
and from `1989-01-01 / 1999-01-31` to
`1988-12-31 / 1999-01-31` for evaluation. This preserves the 8400
historical forcing records and evaluation membership. The legacy FUSE v1
control and executable retain their own historical semantics.

### Objective functions (Task 2.6)

The modern FUSE implementation uses the same corrected scoring routines in
both physics modes. Historical FUSE v1 remains unchanged. In the calibration
section, select `KGE`, `KGEP`, `NSE`, `RMSE` or `MAE`, and a streamflow
transformation: `"1"` (identity), `"log"`, `"boxcox"` (power 0.25), or a finite
numeric power as a string. The log and negative-power transforms add 1% of
the mean **available observed flow** to both series. If that offset is zero,
the corresponding objective is undefined. The configured transformation is
applied to the selected objective, not to the reported raw KGE, KGEP, NSE,
MAE and RMSE summaries; log RMSE remains a separate statistic. KGE and KGEP
use standard Pearson correlation (not the historical `(n-1)/n` multiplier).

The physical time alignment and observation mask are independent of model
parameters. Only declared missing observations (including NaN normalized by
the reader) are omitted; undeclared negative or infinite observations in
the evaluation sample and nonfinite/negative simulated evaluation flows
are errors. The metric kernels require equally sized, already paired valid
samples and do not drop invalid simulated pairs. KGE and KGEP require at least
two values, nonzero variance in both series and defined mean ratios; NSE
requires at least two observations with nonzero variance. MAE and RMSE remain
defined for a single valid pair, including zero flows with identity
transformation. Invalid or unrepresentable summary/objective values are
written as NaN (undefined), not as a competitive numeric score. A forward run
without observations is allowed; calibration must have a defined observation
sample and stops with an error for an undefined trial objective instead of
rewarding it. No change to SCE's search algorithm is made.

Parameter files record `objective_version`, `objective_metric` and
`objective_transform`. The `opt` mode checks these attributes when present
and selects only finite, written, valid scores. A different version, metric
or transformation requires recalibration, or explicit parameter selection
using `idx`. Historical files without objective provenance are supported
with a warning and conservative rejection of the known historical invalid
sentinels (-9999 and ±1e6), default NetCDF fills and nonfinite values; their
stored scores are not recomputed and true scores equal to those legacy
sentinels cannot be distinguished. Keep such files as historical references.
For scientific comparison or parameter estimation, rerun/recalibrate with
the new objective definition. Fixed-parameter hydrological states, fluxes,
routing and solver numerical methods are not changed by the objective fix.

### Independent hillslope-routing evaluations (Task 2.8a)

Each independent model evaluation initializes the hillslope-routing queue
to zero, including repeated SCE evaluations that reuse allocated storage.
The gamma unit hydrograph, its parameters and no-routing bypass are unchanged.
The queue persists across forcing chunks of the same simulation; a new
evaluation must not inherit the previous parameter set's routing tail.
Previously calibrated gamma-routing scores may have included stale history;
replay or recalibrate rather than treating historical stored scores as
equivalent. This change does not introduce a restart mechanism or reset
river-network routing history.

### Independent land-unit hillslope routing (Task 2.8b)

Each local HRU or grid cell now owns its own hillslope-routing history,
initialized to zero for each independent evaluation and retained across
forcing chunks. Masked land units are not advanced. The gamma unit
hydrograph is shared for the current parameter set, while the queue of
retained delay bins is allocated separately for each local land unit.
No gamma probabilities, normalization, convolution equation or bypass
routing equation has changed.

This corrects spatial interference in modern multi-cell gamma-routing
runs: previously, each cell consumed and shifted runoff remaining in the
preceding cell's queue. Per-cell runoff must now equal the corresponding
standalone cold-start simulation with the same parameters and forcing.
Single-cell and no-routing results are unchanged; multi-cell gamma routed
runoff, aggregated discharge and objectives can change. Preserve prior
calibration outputs as historical records and rerun/recalibrate affected
applications. This is not a change to river-network routing history,
restart semantics, or the existing gamma horizon policy.

### Hillslope routing horizon (Task 2.8c)

The existing gamma unit hydrograph retains bins up to the first cumulative
probability of at least 0.999, or all available bins if the horizon is
exhausted. The available count remains the ceiling of 500 days divided by
the forcing timestep in days. If at least 0.99 probability is captured,
the retained fractions are normalized as before; less than 0.99 remains an
initialization error. Task 2.8c bounds the retained count by the available
bins (the safeguard already present in historical FUSE), preventing an
out-of-bounds array slice at horizon exhaustion. Neither the existing
probability thresholds nor the routing equations are changed.
