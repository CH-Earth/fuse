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
