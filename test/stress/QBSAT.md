# Direct QBSAT equivalence experiment

Run from the FUSE checkout on the machine that ran the post-QBSAT default
TOPMODEL experiment. Requires the QBSAT decision and the WB3b.5 runner,
R with ncdf4, gfortran and the **unpacked** reference directories under
`~/data/fuse/century`. Use a fresh TOPMODEL baseline built with the eleven-decision
reader and the updated v2 template. Keep earlier archives separate.
The legacy executable still reads nine decisions.

- Read-only reference: `executables/WB3b5` and `stress/fourway_112x100_wb3b5`.
- New archive: `executables/QBSAT_direct_core`.
- New results: `stress/fourway_112x100_qbsat_direct_core`.

```bash
Rscript test/stress/test_qbsat_direct.R
bash test/stress/qbsat_century.sh check-rates
bash test/stress/qbsat_century.sh stage
caffeinate -i bash test/stress/qbsat_century.sh pilot
caffeinate -i bash test/stress/qbsat_century.sh full
bash test/stress/qbsat_century.sh pack
```

Run one driver at a time. Check the pilot before continuing. Both runs analyze
and compare automatically. Repeat the same pilot or full command to resume an
interruption. Leave the source checkout, prepared inputs and staged archive
unchanged between pilot and full. The wrapper refuses to stage over existing
results. A failed contract or routing audit requires investigation before
continuing. Inspect runs.csv, routing.csv and the quartet directories.
After completion, `analyze` and `compare` regenerate the standard summaries
and the full comparison separately. The pack command includes the comparison
CSVs, even if the numerical comparison found differences.

## Controlled parameter change

The original 100-vector ensemble is retained in parameter_sets.csv and .nc
for legacy. Stage reads the exact ensemble in experiment.rds and compiles
a small driver linked against libfuse_core.a from the TOPMODEL build.
Set FUSE_BUILD to override cmake-build-wb3b5-ON. The check-rates command
verifies all 100 TOPMODEL rates against their direct equivalents in a
temporary directory. Staging records the rates in native double precision
and writes qbsat_rates.csv for inspection. Use the same compiler as the FUSE
build (set FC if necessary). The experiment uses the two frozen executables
from WB3b.5 and checks the reference hashes. No production sources are changed.

Modern original, differentiable Euler and CVODES read direct.nc. Their
generated control files specify `direct_qbs QBSAT` after INTRC. The prescribed
BASERTE is the original derived QBSAT, without clipping, resampling or
changing MAXWATR_2 or QB_POWR. ARNO/VIC runoff permits LOGLAMB and TISHAPE
to be dropped. The output parameter echo is checked at storage precision
and the printed vector at working precision. Direct quartets distinguish
parameters_equivalent from parameters_identical. Ordinary experiments
retain their original identical-vector check.

## Interpretation

qbsat_summary_5.csv and qbsat_summary_100.csv count per-member differences
and the number of quartets with any difference (including pair metrics).
qbsat_differences_5.csv and qbsat_differences_100.csv identify the basin,
parameter set, section, implementation or comparison, field and maximum
absolute numerical difference where applicable. Nonzero differences cause
a nonzero exit. Missing checkpoints and incorrect input mappings stop the
comparison. The comparator uses result.rds records for each implementation
against its own TOPMODEL counterpart. It excludes elapsed_s and directory,
checks the distinct parameter mappings separately and checks all retained
daily.rds files. Only the retained daily trajectories can be verified
sample by sample. Matching archived summaries cannot prove equality of
unsaved time series. The pilot compares sets 1–5 for all 112 basins, and
the full run compares sets 1–100, reusing the pilot.
