# Model structure

The model structure defines the process representations used by a FUSE
simulation. Rather than embedding these choices within a fixed model,
FUSE represents the model structure as a series of modelling decisions,
each corresponding to one aspect of the hydrologic response.

The model structure is specified through the decision file, which is
identified by the `decisions_file` entry in the control file. The
decision file specifies one selected process representation for each
modelling decision, thereby defining a specific model instantiation.

The modelling decisions implemented in FUSE are described by
[Clark et al. (2008)](https://doi.org/10.1029/2007WR006735), with the
snow modelling decision (Decision 9) described by
[Henn et al. (2015)](https://doi.org/10.1002/2014WR016736).

The Bow River test case uses the decision file

```text
test/CAN_05BB001/lumped/settings/fuse_v2/fuse_zDecisions_2.txt
```

The decision file begins by specifying one selected process
representation for each modelling decision. These entries are followed
by a list of all available process representations, allowing users to
construct alternative model instantiations by selecting different
process representations.

FUSE v2 reads eleven modelling decisions, including [QBSAT](qbsat.md).

| Decision | Description |
|----------|-------------|
| 1 | Rainfall error model |
| 2 | Upper-layer storage architecture |
| 3 | Lower-layer storage architecture and baseflow |
| 4 | Surface runoff formulation |
| 5 | Percolation |
| 6 | Evaporation |
| 7 | Interflow |
| 8 | Runoff routing |
| 9 | Snow model |
| 10 | Interception |
| 11 | Reference baseflow |

For example, the following entries define a model with

- multiplicative rainfall error,
- a single upper-layer tension store,
- two parallel lower-layer reservoirs,
- ARNO/VIC surface runoff,
- field-capacity-based percolation,
- sequential evaporation,
- no interflow,
- lognormal runoff routing,
- a temperature-index snow model, and
- no interception.

```text
multiplc_e RFERR
tension1_1 ARCH1
tens2pll_2 ARCH2
arno_x_vic QSURF
perc_f2sat QPERC
sequential ESOIL
intflwnone QINTF
rout_lognm Q_TDH
temp_index SNOWM
no_intrcep INTRC
topmodel_q QBSAT
```

The remainder of the decision file lists all available process
representations for each modelling decision. Alternative model
instantiations can be created by selecting different process
representations from these lists.

## Runoff routing (Q_TDH)

The lumped and distributed Bow River v2 examples select `rout_lognm`.
Choose one of the following ten-character codes on the existing decision 8
line. Both unit hydrographs use the same parameter vector.

| Code | Travel-time distribution | Adjustable parameter |
|------|--------------------------|----------------------|
| `rout_lognm` | Lognormal with fixed log variance ln(1.4) | TIMEDELAY |
| `rout_gamma` | Gamma with fixed shape 2.5 | TIMEDELAY |
| `no_routing` | All generated runoff arrives in the current interval | None |

For either distribution, TIMEDELAY is the positive arithmetic mean travel
time in days. The continuous distributions have the same coefficient of
variation, sqrt(0.4). For the lognormal, the mean of log travel time in
days is ln(TIMEDELAY) minus half the log variance. Shape is fixed.

FUSE takes differences of cumulative probabilities at successive forcing
interval boundaries. The first weight applies to the current interval.
The calculation stops at 99.9% probability or the 500-day horizon rounded
up to whole intervals. Coverage below 99% is rejected. FUSE normalizes
the retained weights and applies them to total generated runoff in each
land unit before any separate network routing.

To reproduce the previous Bow River example, set decision 8 to
`rout_gamma Q_TDH`. Existing gamma and bypass model IDs are unchanged.
