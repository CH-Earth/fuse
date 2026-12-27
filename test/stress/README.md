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
or settings change. The default is four concurrent pairs on macOS/Linux.
No shell environment variables are required.

For all 112 basins, change the experiment name and replace the two-case
`case_names` assignment in `manifest.R` with the commented line reading
`century_basins.txt`. The list comes from SUMMA's Century multi-case
manifest. This is the same manifest/template pattern as SUMMA, with an
R dispatcher for the paired FUSE command-line interfaces.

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
