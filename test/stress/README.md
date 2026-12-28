# Century: paired legacy and modern FUSE stress test

The experiment is model-structure 2 (the existing Banff anchor), original
physics, fixed one-day implicit Euler, no interception. Both executables
run the same daily forcing and the same elevation bands with the same
parameter vectors. This is an exploratory stress test, not a calibration
or a requirement for bit-for-bit identical model trajectories.

## Run on macOS

Unzip the archive from the FUSE repository root. Install the R package
`ncdf4` if needed. Edit the settings at the top of `test/stress/manifest.R`.
The default executable paths and prepared input directory can be changed there.
For WB2 select the just-built WB1/modern `bin/fuse.exe` explicitly and use
a new experiment name (e.g. `paired_2x1000_wb2`). The legacy binary remains
unchanged. Do not mix prior summaries with the new diagnostics.

```bash
cd ~/models/fuse
Rscript test/stress/run.R --pilot
Rscript test/stress/analyze.R
# If the pilot passes, continue with exactly the same ensemble:
Rscript test/stress/run.R
Rscript test/stress/analyze.R
```

The pilot runs sets 1–5 for CAN_05BB001 and USA_02069700 (10 pairs, 20 model
executions, plus any necessary date-convention probes). The full run runs
1,000 sets in each basin (2,000 pairs, 4,000 model executions). Completed
pairs are not rerun. Change the experiment name if inputs, model executables
or settings change. The default is ten concurrent pairs on macOS/Linux.
No shell environment variables are required.

For the separate 112-basin, three-way Century experiment, use
`manifest_century.R` as described below. The basin list comes from
SUMMA's Century multi-case manifest. The default `manifest.R` remains
the original two-basin experiment.

## Parameter experiment

* Set 1 is the anchor default vector, included as a control. Sets 2–1000
  are uniform random samples from the shared physical parameter bounds
  in the checked-in constraints files. RFERR_MLT is held at 1 to isolate
  hydrologic behavior; draws where MFMIN > MFMAX are rejected.
* One seed and one ensemble are used across all basins and implementations.
  Values are quantized once to representable IEEE binary32 numbers so they
  can be represented exactly in both implementations' floating-point
  parameter output files. The shared NetCDF ensemble is written as
  doubles containing those exact values. No parameter file is regenerated
  independently by either model. The CSV uses 17 significant digits.
* Modern FUSE reads the shared `parameter_sets.nc` directly:
  `fuse.exe -d BASIN -c control.toml -m idx --sets /path/parameter_sets.nc --index N`.
  This is the 1-based index from the supplied source.
* Historical FUSE uses `fuse.exe control.txt BASIN run_pre parameter_list.txt`.
  The historical driver reads row 1 of each filename in that list, and
  resolves the listed filename relative to its output path. Consequently
  the R runner writes only a one-row NetCDF slice of the shared ensemble
  and a one-line list into each legacy work directory.
* Both executables' written parameter values must exactly match the
  canonical values. The legacy loader's parameter echo is also verified.
  The modern working-precision vector is checked when printed.
  The constraint files remain static in both implementations.

## Time coordinates and inputs

The dates in the manifest denote inclusive calendar days. By default that
means 8,401 daily records (1987-01-01 to 2009-12-31) and 3,684 evaluation
records (1988-12-31 to 1999-01-31). The preflight checks which convention
each executable actually implements, using the anchor vector. The
controls may consequently contain different start/end dates. The actual
NetCDF times and modern daily time bounds must match the prescribed
physical dates exactly; no series are shifted or trimmed after execution.
The native evaluation/observation counts are checked where printed,
and R computes performance metrics using its common evaluation mask.

The runner stages the modern and legacy prepared inputs once per basin
and verifies precipitation, temperature, PET, observations, and timestamps
are identical. It adds `grid_q` to the staged legacy file to accommodate
the historical observation reader (as in the existing regression tests).
Original prepared inputs remain untouched. Each run also verifies its
actual output forcing and observations against the input slices.

## Results

The experiment directory is `~/data/fuse/century/stress/paired_2x1000/`
by default. It contains:

| File | Content |
| --- | --- |
| parameter_sets.nc / .csv | Canonical inputs used in every simulation |
| parameter_bounds.csv | Shared bounds and default values |
| time_alignment.csv | Matched actual periods and native control conventions |
| runs.csv | Status, time, KGE, NSE, bias, corrected soil balance and native simulation-wide solver statistics per run |
| pair.csv | Hard equality checks and paired routed runoff/KGE differences |
| variables.csv | Paired state/flux/SWE RMSE, bias, worst day and maximum difference |
| routing.csv | Independent gamma kernel, outlet and difference checks for every verified pair; end-of-run water in transit |
| water_balance.csv | Long table of available/common component balances (mm) for every successful member |
| water_balance_summary.csv / water_balance.pdf | Common-window medians, upper-tail and worst-member diagnostics, produced by analyze.R |
| pairs/.../water_balance_steps.rds | Interval ledger for the configured retained pairs (one table per implementation) |
| rankings.csv / diagnostics.pdf | Produced by analyze.R, including KGE rank correlations and top-5% overlap |
| pairs/ | Individual commands, controls, logs, parameters and resumable pair results |
| provenance.txt / experiment.rds | Revision identifiers, hashes, settings and reproduction signature |

Numerical failures and non-finite/unphysical trajectories are recorded rather
than silently dropped. Parameter, forcing and time-contract failures stop
subsequent batches. All successful members receive balance summaries,
even if their partner fails. The runner atomically publishes each pair's
`result.rds` before discarding bulky trajectory NetCDFs. The default
retention is successful parameter sets 1–3 per basin; pairs with failed
routing audits and all failed runs retain their raw output and logs.
Routing-audit failure is separate from execution status and causes a
nonzero final exit status; land/snow/soil residuals are **diagnostic,
not execution failures**. Do not discard high-residual parameter sets.

## WB2: water balance diagnostics

### Temporal convention

The modern executable MUST implement WB1. The runner verifies the
`time_sampling` attribute for states and rates; the legacy executable
retains beginning-of-interval storage. No forcing/flux/observation time
coordinate is shifted. For N daily records the modern available storage
balance is on intervals 2..N, the legacy balance on 1..N-1. The common
window 2..N-1 is separately summarized for an apples-to-apples comparison.
Initial soil storage is not exported and is not reconstructed. Both
routing queues start at zero; WB1 modern snow starts at zero and its
band rates are aligned, so those ledgers can include every interval.
Legacy band fluxes cannot be independently audited with these outputs.

Paired storage comparisons in `variables.csv` use matching physical
state boundaries (modern rows 1..N-1, legacy rows 2..N). Interval
variables still use all N records; record counts and physical worst
timestamps are explicit. Differences in state values are no longer
contaminated by the old one-step alignment error.

### Control volumes

All flux rates are integrated using interval duration in days. Depths and
residuals are in mm. The sign is **storage change minus net input**: a
positive residual denotes unexplained gain; a negative residual denotes
unexplained loss. This is the opposite sign from the old runs.csv formula.

| Component | Input | Output | Storage change |
| --- | --- | --- | --- |
| Snow | Corrected precipitation | Effective precipitation | Basin SWE |
| Upper soil | Effective precipitation | Upper evaporation, surface runoff, upper overflow, interflow, percolation | Total upper storage |
| Lower soil | Percolation | Lower evaporation, baseflow, lower overflow | Total lower storage |
| Soil | Effective precipitation | Soil evaporation and generated runoff | Sum of the two total soil stores |
| Land | Corrected precipitation | Soil evaporation and generated runoff | Soil plus SWE |
| Runoff assembly | Sum of five runoff components | Generated runoff | Zero |
| Routing | Generated runoff | Routed runoff | Independently reconstructed transit water |
| Catchment | Corrected precipitation | Soil evaporation and routed runoff | Land plus transit water |
| Snow bands (modern) | Band accumulation | Band melt | Each positive-area band's SWE and area-weighted aggregate |
| Snow transfer (modern) | Corrected precipitation | Effective precipitation + snowfall - melt | Zero |
| SWE aggregation (modern) | Area-weighted band SWE | Direct basin SWE | Zero (state-equality check, not a volume budget) |

Corrected precipitation is independently reconstructed from supplied
precipitation, the effective parameter vector (RFERR_MLT and OPG in the
Century experiment), and the original band elevations and area fractions.
The forcing reference elevation is the model's area-weighted mean. The
area fractions are not silently normalized. The legacy anchor has no
interflow; a wholly absent/missing inactive legacy interflow variable is
set to the known zero for that structure. The modern output is required.

The scope is the cold-start **lumped** no-interception Century experiment,
including its original gamma routing, and the corresponding supported
modern no-interception configurations. It does not claim closure for
canopy interception (canopy storage/evaporation are not exported),
distributed area aggregation, mizuRoute/network storage, or restart
initial conditions. The code does not infer missing storage from the
balance equation. Exported Float32 quantities, including independent
precipitation and gamma reconstructions, entail rounding differences.
No universal tolerance is imposed on land balance.

Each ledger provides interval input, output, storage change, signed
residual, cumulative residual; summaries report absolute accumulated
residual, signed sum, both sums as percentages of positive component
input (undefined if input is zero or for SWE equality), RMSE, maximum
absolute residual with record/time and signed worst error. The common-window report helps identify which
component and parameter sets deserve investigation in WB3. Absolute
accumulation is important: positive and negative errors can cancel.

### Independent routing and solver diagnostics

The independent gamma CDF is R's `pgamma`, shape 2.5 and rate
2.5/TIMEDELAY, up to 500 days. Modern retains the first bin reaching
CDF >= 0.999; the pinned legacy revision 3df37245 retains the first bin
whose mass is below binary64 machine epsilon. Both normalize the retained
bins, including the stopping bin. The reference queue is calculated from
the kernel survival weights and exported generated runoff (not from the
observed outlet or its residual). Thus the catchment balance does not
tautologically force routing closure.

The routing audit uses the earlier mixed output-level tolerance
5e-7 mm/day + 5e-7 times the reference magnitude per member, and the sum
for paired differences. TAIL_TRUNCATION requires verified reconstructions,
identical generated runoff and a resolvable difference; INPUTS_DIFFER
means the reconstructions pass but input runoff differs; WITHIN_OUTPUT_PRECISION
means a smaller difference; UNEXPLAINED is an audit failure. This
tolerance is specific to the daily routing oracle, not a general
water-balance threshold. Native numerical summaries come from parameter
NetCDF fields mean_nfuncs, mean_njacob, mean_accept, mean_reject,
mean_noconv and maxnum_iter, not broadcast time-series counters.
For differentiable lumped runs, mean_accept is one (including
intervals advanced by conservative fallback), mean_reject is zero
(no temporal retries), and mean_noconv is the fraction of intervals
using fallback rather than a converged implicit root. WB3b.3a requires
residual closure to declare convergence, but does not abort a valid
simulation merely because Newton failed. Warnings identify fallback
intervals and their causes; a positive mean_noconv warrants inspection,
not automatic rejection of a complete hydrological trajectory.
A positive mean_njacob counts actual analytic Jacobian evaluations;
maxnum_iter is the maximum number of Newton iterations attempted in
any interval. Archives produced before the differentiable diagnostic
correction retain their original counters and must be rerun to obtain
valid statistics.

### Tests and read-only archive audit

```bash
Rscript test/stress/test_diagnostics.R
Rscript test/regression/water_balance.R /path/to/new/wb2-test --exe "$PWD/bin/fuse.exe"
Rscript test/stress/audit_existing.R ~/data/fuse/century/stress/paired_2x1000_stage2_repeat --pre-wb1
```

The explicit --pre-wb1 flag is only for archives known to precede WB1.
Omit it for WB2 retained data. The audit creates a new timestamped
directory under the experiment, recovers native solver statistics from
all successful runs, and recomputes balances and routing for retained
daily pairs only. It leaves original results unchanged. Previously
discarded trajectories cannot be recovered from summary CSV files;
modern band fluxes cannot be reconstructed from pre-WB1 archives.

Run the pilot with a new name and verify metadata, summaries and routing
audit results before proceeding to the full stress run. All balance
discrepancies are evidence to investigate, not silently corrected model
states or automatically failed hydrological simulations.

Set `retry_failed <- TRUE` to retry failed pairs without destroying the
previous attempt. To run a changed binary, start a new experiment.

## Validation status

The R workflow has been tested on a local R/ncdf4 environment using mock
executables and copies of the Banff fixture (the second basin was a
stand-in, not the actual USA data). The mock pilot exercised the CLI
parameter files, time alignment, verification, parallel pairing, resume
and reporting. The legacy CLI and modern indexed interface were checked
against their Fortran sources. Actual model behavior and the precise
date conventions must be verified with the real executables on your Mac.
Do not interpret mock diagnostics as hydrologic results.

## WB3b.2b: three-way hydrological comparison

Use the same supported model structure and sampled parameter vector in
**legacy FUSE**, **modern FUSE/original physics**, and
**modern FUSE/differentiable physics**. The original paired anchor experiment
is still available without the new flag. No Fortran physics equations are
changed by this extension.

From the repository root, build the WB3b.2b modern executable, then set the
paths, basins, seed, sample count and the new `three_way_experiment` in
`manifest.R`. The three-way experiment must have its own name and output
directory. The pilot uses the first five sets of the SAME saved ensemble
as the full experiment.

```sh
Rscript test/stress/test_diagnostics.R
Rscript test/stress/test_three_way.R
Rscript test/stress/run.R --three-way --pilot
Rscript test/stress/analyze.R --three-way
# If the pilot is satisfactory, resume the same experiment:
Rscript test/stress/run.R --three-way
Rscript test/stress/analyze.R --three-way
```

The default two-basin pilot verifies ten triplets (30 successful model
runs plus any time-convention probes); the full experiment verifies 2,000
triplets (6,000 model runs). Successful completed triplets are not rerun
when extending the pilot. Failed triplets retain all outputs and can be
retried with the existing retry flag. As with paired mode, the experiment
signature hashes the binaries, templates, inputs and execution scripts:
after changing them, use a new experiment name rather than mixing results.
Previously archived paired experiments remain readable by the paired
analyzer; resuming an older experiment after a runner change is disallowed.

### Experimental controls

- The common structure is `multiplc_e onestate_1 unlimpow_2 arno_x_vic
  perc_w2sat sequential intflwnone rout_gamma temp_index no_intrcep`.
  The modern decision template is checked before replacing only the three
  soil choices. The legacy file omits its nonexistent interception decision.
- The 18 sampled parameters include `MAXWATR_2 BASERTE LOGLAMB TISHAPE
  QB_POWR` for power-law groundwater instead of the parallel-reservoir
  parameters. Bounds/defaults must agree in both templates. Every member
  uses the same sampled float-representable parameter vector, seed and
  precipitation multiplier (one); the written parameters are verified.
- Both modern members use the same executable. The staged TOML selects
  original or differentiable explicitly; both the run log and global
  NetCDF physics attributes are independently verified. The legacy
  executable uses its original predefined-parameter interface.
- The same daily forcing, observations, elevation bands, physical interval
  dates, evaluation period and one-day implicit Euler method are used.
  The pinned legacy and current modern sources initialize upper/lower
  storage at 25% of their respective reference scales and SWE/routing
  queues at zero. Legacy's exported first storage is checked against
  this initialization; the modern initial boundary is not exported.
  Internal iteration controls, storage correction, snow physics and
  routing-tail conventions can differ: this is not a bitwise trajectory
  equivalence test.
- State comparisons/plots use the intersection of all three physical
  boundaries (legacy rows 2..N, modern rows 1..N-1), including for the
  modern-vs-differentiable comparison. All N interval-rate samples are
  used for flux comparisons; saturated area is a fraction, not a depth
  rate. No forcing or flux time series is shifted. Inactive interflow,
  lower ET and lower overflow are structurally zero for this configuration;
  entirely missing inactive legacy variables may be represented by zeros.
  Missing active variables are contract failures.
- Routing for each member is independently reconstructed using its own
  generated runoff and native gamma-tail convention, not another
  member's runoff. Water balances use WB2's per-member timing and a
  common interior window for comparisons. Only execution/input/parameter/
  timing/trajectory contracts and routing reconstruction gate the
  run; differences in valid hydrological trajectories, nonconvergence
  statistics and genuine balance residuals remain visible diagnostics.

### Results and plots

The experiment retains `manifest.R`, the exact ensemble and its
provenance, controls, logs, and small summaries for all triplets. Inspect:

| File | Content |
| --- | --- |
| `triplet.csv` | Complete/failed triplets; matched parameter and time contracts |
| `runs.csv` | All three statuses, KGE and its components, NSE, bias, solver statistics, storage/ET bounds, soil balances |
| `comparisons.csv` | Three comparisons: modern vs legacy, differentiable vs modern, differentiable vs legacy; KGE/runoff differences |
| `variables.csv` | Matched state/flux RMSE, MAE, signed differences, worst date, integrated flux differences |
| `routing.csv` | Independent routing reconstruction for each successful member |
| `water_balance.csv` | All component balances, available and common windows |
| `rankings.csv` | KGE ranking correlation, top 5% parameter overlap and runoff RMSE quantiles |
| `variable_summary.csv` | Ensemble RMSE quantiles and worst cases by state/flux and comparison |
| `water_balance_summary.csv` | Ensemble component water-balance summaries |
| `diagnostics.pdf` | Ensemble KGE/runoff comparison, runtime and soil balance plots |
| `trajectories/<basin>_pNNNN.pdf` | Five pages per retained complete triplet: soil/SWE/runoff, daily fluxes/area, differences vs original, worst-runoff-difference event zoom, cumulative fluxes and flow duration |

Complete triplets for at least the first five parameter sets per basin keep the raw daily
trajectories (`three_way_keep_trajectories`, minimum five). This ensures
all pilot trajectories can be plotted while keeping the full ensemble
manageable. Successful later triplets keep all small metrics and output
parameter vectors but discard bulky time-series NetCDF files unless
routing fails. Failed triplets retain raw outputs; rerun selected cases
with a fresh experiment or increase the retention setting before launching
if more detailed trajectories are needed. The analyzer plots retained
complete triplets only and reports incomplete runs separately; it does
not silently equate successful execution with hydrological agreement.

The native/modern snow and routing implementations intentionally differ
in some details. Use modern original vs legacy to characterize the
historical-to-modern baseline, and differentiable vs modern original
to isolate the effect of the differentiable pathway. The comparisons
are descriptive, not a hard tolerance test of streamflow, rankings or
conservation; inspect their magnitudes before selecting smoothing widths.


## WB3b.3a: Century-wide pre-SUNDIALS experiment

The standalone `manifest_century.R` uses the same common model
structure and three implementations as the two-basin comparison.
The existing `manifest.R` and its detailed reporting are unchanged.
Select the separate manifest explicitly on both runner and analyzer:

```sh
Rscript test/stress/run.R --manifest test/stress/manifest_century.R --three-way --pilot
Rscript test/stress/analyze.R --manifest test/stress/manifest_century.R --three-way
# Resume the same experiment (do not edit the manifest between runs):
Rscript test/stress/run.R --manifest test/stress/manifest_century.R --three-way
Rscript test/stress/analyze.R --manifest test/stress/manifest_century.R --three-way
```

The `--manifest PATH` argument accepts an absolute path, a path
relative to the caller's working directory, or a basename beside
the stress scripts. With no argument the runner and analyzer still
use `test/stress/manifest.R`. The runner archives the selected
manifest as `manifest.R`, the actual basin list as `basins.txt` and
its effective settings, ensemble, dates and input/code checksums
in the experiment directory. Old experiment directories remain
analyzable with their corresponding manifest settings. The existing
runner signature rejects resuming an experiment created before
the runner changed; use a new experiment name for a new run.

### Scale and settings

* 112 Century basins, 100 common parameter vectors (seed 20261226),
  33,600 simulations in 11,200 triplets, plus date-convention probes.
  The first five vectors per basin form the pilot (560 triplets).
* 1987 initialization year; 1988-1989 evaluation (1,096 daily
  simulation records and 731 evaluation records). All numerical
  diagnostics cover the full period; metrics use the evaluation
  window. The preflight checks forcing coverage and sufficient
  observations for each basin. Missing runoff observations encoded as
  IEEE NaN or a NetCDF fill value are normalized to R NA when read.
  Finite runoff values and the missing-day mask must still match exactly
  in both staged inputs and all model outputs. The prepared source
  files are unchanged. If dates need to change, choose a new
  experiment name rather than mixing results.
* `threeway_112x100_wb3b3a` is distinct from the two-basin results.
* The Century manifest retains the default-vector trajectory for
  each basin, as well as raw outputs for failed/routing-failed
  triplets and complete triplets with differentiable fallback.
  The ordinary two-basin manifest still retains at least five
  trajectories per basin. No individual trajectory PDFs are
  generated automatically for Century.
* Every triplet publishes its own durable `result.rds`. To reduce
  the large summary-rewrite overhead, Century updates the aggregate
  run CSVs every ten batches of 32 triplets (and at final completion
  or a detected fatal failure). Restarting the same manifest rebuilds
  CSVs from saved results. During execution CSVs can lag the individual
  result files. Set `summary_every_batches=1L` for per-batch CSVs.
* As with the two-basin test, keep the same executable, inputs, dates
  and parameter bounds when extending the pilot. New binary versions
  (including SUNDIALS) need distinct experiment names.

### Century aggregate reports

The runner still writes the detailed machine-readable `runs.csv`,
`triplet.csv`, `routing.csv`, `variables.csv`, `comparisons.csv` and
`water_balance.csv` for reproducibility. The Century analyzer uses the
archived plan (not the current manifest's parameter count) and writes:

| File | Content |
|---|---|
| `century_global_summary.csv` | Three implementation rows: planned, attempted, successful, failed and unattempted runs; verified triplets, routing, solver effort, bounds and soil residuals |
| `century_basin_summary.csv` | One row per planned basin and implementation with the same statistics, including basins not yet attempted |
| `century_comparison_summary.csv` | Pooled three-way runoff/KGE agreement, worst basin/parameter, and median basin ranking statistics |
| `century_basin_comparisons.csv` | Per-basin KGE ranking/overlap and runoff differences, without individual plots |
| `century_water_balance_summary.csv`, `century_basin_water_balance.csv` | Pooled and basin-resolved component balances, using common physical windows |
| `century_variable_summary.csv`, `century_basin_variables.csv` | Pooled and basin-resolved matched state/flux RMSE, signed differences and worst cases |
| `century_worst_cases.csv` | Ranked basin and parameter IDs for fallback, maximum iterations, balance/admissibility and differentiable-versus-original runoff differences |
| `century_failed_runs.csv` | Failed run statuses, messages and recorded directories |
| `century_overview.pdf` | Three aggregate pages: execution/solver, water balance/admissibility, hydrological agreement |

No per-basin or per-parameter-set PDFs are created by Century analysis.
The pooled quantiles are over successful member runs; the overview
boxes display basin-level summaries. Run-level soil residual diagnostics
use the available native interval window, while the cross-implementation
component balance tables use the common physical window.

For differentiable lumped runs, the reported `fallback_intervals`
recover integer counts from the native `mean_noconv` fractions and the
archived number of simulation days (rounding to remove exported float
roundoff). `fallback_simulated_intervals` is the denominator over
successful runs with valid native fallback statistics; `fallback_fraction`
is their pooled fraction. Legacy/original native nonconvergence measures
are shown separately rather than interpreted as differentiable fallback
counts. Failed/unattempted runs are not counted as zero-nonconvergence
successes. The pilot naturally has many unattempted runs relative to
the planned full ensemble. A missing/undefined KGE or missing optional
comparison files do not exclude reported execution statuses.

```sh
Rscript test/stress/test_diagnostics.R
Rscript test/stress/test_three_way.R
```

## WB3b.5 four-way Century experiment

Use the WB3b.4 source with the WB3b.5 patch, the existing legacy build
at ~/models/fuse-legacy/bin/fuse.exe and the prepared 112 basins under
~/data/fuse/century/domain. R needs ncdf4. The standalone manifest
manifest_four_way.R defaults to ten workers. Adjust this before staging.

```bash
cd ~/models/fuse
git submodule update --init -- external/toml-f external/mizuRoute external/sundials
build="$PWD/cmake-build-wb3b5-ON"
cmake -S . -B "$build" -DCMAKE_BUILD_TYPE=Release -DFUSE_SUNDIALS=ON \
  -DCMAKE_RUNTIME_OUTPUT_DIRECTORY="$build/bin"
cmake --build "$build" --parallel 4
ctest --test-dir "$build" --output-on-failure
bash test/stress/wb3b5.sh stage
caffeinate -i bash test/stress/wb3b5.sh pilot
# After 560/560 verified quartets and 560/560 routing passes
caffeinate -i bash test/stress/wb3b5.sh full
bash test/stress/wb3b5.sh pack
```

The wrapper copies both executables and the R scripts into
~/data/fuse/century/executables/WB3b5 once. It checks their hashes on
each run and saves timestamped logs. Keep both Git revisions, templates,
inputs and staged files fixed until completion. Run only one driver at
a time. Repeat the same pilot or full command after an interruption.
Each completed quartet has an atomic result.rds checkpoint. Failed groups
are retained for inspection. The default skips completed failures and
returns a nonzero status if any selected group fails. Inspect runs.csv,
routing.csv and the corresponding quartets/<basin>/pNNNN folders.
Use the analyze command after a completed run to regenerate reports.
Wait for the driver to finish before packing the summaries.

The WB3b.3a seed (20261226), bounds and 100 vectors are shared across
basins. The pilot uses vectors 1 through 5 in every basin. The full run
reuses them for a total of 11,200 quartets or 44,800 simulations, plus
date probes. An unsuccessful inclusive date probe is expected if the
half_open probe succeeds. Check time_alignment.csv for 1,096 days in
1987–1989 and 731 evaluation days in 1988–1989.

Each quartet includes legacy, modern original, differentiable implicit
Euler (one step per day) and differentiable CVODES BDF (relative tolerance
1e-8, absolute state and quadrature tolerances 1e-10 mm). Output metadata
checks the selected solver. Snow outputs must match between differentiable
runs. Effective precipitation allows 2e-7 times max(1, absolute daily
input) for quadrature and output rounding. Compare fluxes on common days
and states on the 1,095 shared boundaries. Only complete quartets passing
all four independent routing audits contribute to the six pair comparisons.

Results live under ~/data/fuse/century/stress/fourway_112x100_wb3b5.
Start with century_global_summary.csv and century_overview.pdf. Inspect
century_failed_quartets.csv for exclusions. The century_solver_*.csv tables
report Euler minus CVODES differences, CVODES/Euler cost ratios, and
separate counts for Euler fallback, CVODES error tests and nonlinear
convergence failures. CVODES can recover after a rejected step. Elapsed
time includes process startup and I/O. The solver summary also excludes
Euler fallback cases in its second row. Neither solver is an exact reference.
The pack command refreshes the analysis and prints the summary ZIP path.
