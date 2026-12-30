# Reference baseflow for unlimpow_2

With the unlimited power reservoir (`unlimpow_2 ARCH2`), insert **one**
optional line after the ten standard model decisions and before the numeric
naming convention in the model decisions file. For example, the file can end with

```text
temp_index SNOWM
no_intrcep INTRC
direct     QBSAT
0                    ! full model name
```

* Omitting the line or specifying `topmodel   QBSAT` retains the original
  calculation. With n = QB_POWR, QBSAT = BASERTE × (MAXWATR_2 / 1000) /
  (n × POWLAMB^n). POWLAMB depends on LOGLAMB, TISHAPE and n.
* With `direct     QBSAT`, set **BASERTE** in the parameter file to the
  desired reference baseflow in mm/day. QBSAT remains a derived quantity.
  For example, BASERTE = 3, MAXWATR_2 = 100 and QB_POWR = 2 give 3 mm/day
  at 100 mm of storage. MAXWATR_2 is a reference depth, not a capacity.

Both choices use the existing power law in original physics and its existing
regularized counterpart in differentiable physics. The decision changes only
the reference rate and its parameter dependencies. The topographic index
calculation and the active parameters LOGLAMB and TISHAPE are omitted in
direct mode unless surface runoff uses tmdl_param. Other groundwater
architectures retain their own rules and must omit the optional line.

## Switching experiments

Review BASERTE values and calibration bounds when switching methods. To
reproduce an existing run in direct mode, use its derived QBSAT as the new
BASERTE, retaining the reference depth, exponent and initial conditions.
Rebuild positional parameter vectors from the new active parameter list.
Keep the reference depth fixed if estimating the rate alone is the goal.
The old model index is retained. Direct mode adds _QBSAT-direct to the
internal model name. Use distinct experiment directories for the two cases.

Run `bash test/regression/qbsat.sh` with gfortran for a standalone test.
The test uses a temporary decisions file and substitutes only the file
manager paths and version metadata. Run the standard CTest suite separately.
