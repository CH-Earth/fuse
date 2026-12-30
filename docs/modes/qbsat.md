# Reference baseflow for unlimpow_2

QBSAT is the eleventh required FUSE v2 decision. In existing files add
`topmodel_q QBSAT` after INTRC and before the numeric naming convention.
Replace the former optional `topmodel` or `direct` record if present.
Use the ten-character choice in columns 1--10 and QBSAT in columns 12--16.
For example, to prescribe the reference rate with `unlimpow_2 ARCH2`

```text
temp_index SNOWM
no_intrcep INTRC
direct_qbs QBSAT
0                    ! full model name
```

* `topmodel_q QBSAT` retains the original
  calculation. With n = QB_POWR, QBSAT = BASERTE × (MAXWATR_2 / 1000) /
  (n × POWLAMB^n). POWLAMB depends on LOGLAMB, TISHAPE and n.
* With `direct_qbs QBSAT`, set **BASERTE** in the parameter file to the
  desired reference baseflow in mm/day. QBSAT remains a derived quantity.
  For example, BASERTE = 3, MAXWATR_2 = 100 and QB_POWR = 2 give 3 mm/day
  at 100 mm of storage. MAXWATR_2 is a reference depth, not a capacity.

Both choices use the existing power law in original physics and its existing
regularized counterpart in differentiable physics. The decision changes only
the reference rate and its parameter dependencies. The topographic index
calculation and the active parameters LOGLAMB and TISHAPE are omitted in
direct mode unless surface runoff uses tmdl_param. Other groundwater
architectures require `topmodel_q` and retain their own baseflow equations.

## Switching experiments

Review BASERTE values and calibration bounds when switching methods. To
reproduce an existing run in direct mode, use its derived QBSAT as the new
BASERTE, retaining the reference depth, exponent and initial conditions.
Rebuild positional parameter vectors from the new active parameter list.
Keep the reference depth fixed if estimating the rate alone is the goal.
The original model indices (1--4992) are retained for `topmodel_q`.
For gamma and bypass routing, `direct_qbs` retains indices 4993--6336.
Lognormal routing uses 6337--8832 for `topmodel_q` and 8833--9504
for `direct_qbs`. Full model names
include `_QBSAT-1` or `_QBSAT-2`. Use distinct experiment directories for the two cases.

Run `bash test/regression/qbsat.sh` with gfortran for a standalone test.
The test uses a temporary decisions file and substitutes only the file
manager paths and version metadata. Run the standard CTest suite separately.
