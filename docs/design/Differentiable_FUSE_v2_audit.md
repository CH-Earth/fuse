# Differentiable FUSE v2 | Technical code audit

**26 December 2026 · Read-only assessment of the supplied snapshots**

## 1. Executive summary

**Preserve the two execution paths for now. First establish a reproducible forward reference, then demonstrate a conservative implicit step and its sensitivities for one structure.** The largest risk is attributing differences in simulated streamflow to process choices when the actual differences arise from state transfer, numerical failure or a changed constitutive equation.

The staging code already separates driver and evaluation, supports alternative storages and fluxes, and computes selected analytical state derivatives. Its differentiable path solves a fixed-step backward Euler problem. I found no complete path from physical parameters through the soil solve and routing to the objective gradient. The distinction matters even for a perfectly converged step. Newton needs the derivative of tendencies with respect to trial states. Calibration also needs direct parameter effects, inherited sensitivities, and derivatives of the fluxes actually scored.

Three decisions follow from the audit.

1. **Retain CAN_05BB001 as an original-mode regression case.** It uses separate upper tension and free stores and parallel lower reservoirs. The differentiable path explicitly stops for this combination. Introduce a second case on the same inputs with one upper store and power-law groundwater. Freeze the decisions in section 7 before comparing results.
2. **Resolve forward defects before calibrating.** The physics selector lacks an assignment, the no-snow differentiable branch writes the wrong flux container, original interception storage is lost, and a single delay queue serves multiple cells. The implicit fallback can return a state inconsistent with the fluxes. These are separate changes with separate reference tests.
3. **Move the first discrete derivative test ahead of canopy and distribution changes.** A two-store experiment can already test parameter-dependent initialization, flux accounting and the converged residual. Introduce the existing canopy law next. Treat the prototype canopy and a Weibull topographic index as distinct scientific hypotheses.

I examined source and configuration, read the four PDFs and design proposal, inspected the NetCDF inputs, and ran independent equation-level checks. Native compilation and execution were blocked (section 2). All verified code findings below are static unless explicitly identified as numerical checks. No native hydrograph, performance, calibration or compiler agreement is claimed. Sections 8–10 give the triage, tests and implementation sequence.

## 2. Source inventory, provenance and limits

Paths in the report are relative to `fuse/src/` for Fortran and `toy-differentiable-model/src/` for R unless prefixed with `test/`, `tests/`, `build/` or `data/`, which are relative to the respective project roots. Line numbers count comments and blank lines in the supplied files. Abbreviated filenames in a table inherit the directory identified above it.

| Material inspected | Identity and scope |
|---|---|
| `fuse_staging.tar.gz` and `fuse_staging.commit` | Extracted root `fuse/`. Recorded revision `d076d9864e53ea2addd55be31d21497a8b8e2928`. 222 files under src, 220 with .f90 extension ignoring case, including deprecated material. |
| `fuse_staging.diff` | Git patch statistics give 592 changed files, 23,639 insertions and 55,018 deletions. The reverse applicability check restricted to `src/*` passed. The full reverse check failed on binary entries including observation NetCDF files. No patch was applied. |
| `fuse_staging.submodules` | Gitlinks for `external/mizuRoute` at `28514dea3fd28a2f820c7ecaa9014f820c1bb220` and `external/toml-f` at `28f4601fe0992ed17a6b97e230a61289f56bcd8e`. Both directories are empty in the archive. |
| `toy_differentiable_model.tar.gz` and `toy_differentiable_model.commit` | Extracted root `toy-differentiable-model/`. Recorded revision `86e135a87be8f2a443d101727f0f1e3fa8c1aae2`. Four model, two optimization, six I/O and two plotting R files, four test scripts, experiment scripts and example basin data. |
| `differentiable_fuse_v2_design_spec.md` | Working proposal, lines 7–250. Requirements at 33–49, discrete equations at 79–143, process proposals at 144–175, evaluation and experiments at 176–203, tests and roadmap at 204–250. |
| `FUSE_refactor.pdf` | July 21, 2026 draft, Sections 2.1–2.4, 4 and 5. Useful for design intent and the migration plan. Its claims about propagated sensitivities on pp. 4–5 exceed the path visible in this archive. |
| Clark et al. (2008), WRR, *Framework for Understanding Structural Errors (FUSE)* | Sections 3–5 and Appendix A. The 79 structures in that experiment motivate controlled comparisons of architecture, constitutive equations and numerics. |
| Thébault et al. (2026), HESS 30, 3945–3977 | Sections 2.5, 4–5. Results for 78 models and 544 catchments motivate strong single-structure baselines, sampling uncertainty and independent evaluation of mosaics and combinations. |
| Ogden et al. (2026), JAWRA, *The NextGen Water Resources Modeling Framework* | Sections 2.3–2.4. BMI control and variable exchange and hydrofabric feature identity inform the external boundary. They leave the internal equations and solver with the model. |

Neither archive includes Git history. The revision labels establish provenance supplied by the project. They cannot certify clean working trees or establish the exact parent of every change. The extracted files are authoritative for this audit. The large diff should not be layered over them. No repository, original file or specification was changed.

**SHA-256 fingerprints**

```text
81b0eb078366f3069573069b3d35d3fea4c368c88aa49a48a6d1f185652a9037  fuse_staging.tar.gz
989f0de4715c25df84615e1a8da63a8a2ee0cdbbaf8fe8389880b16e4dea6cfc  fuse_staging.diff
eda8d6bd451a2c9cac3497bcdca07746604f5b646ac01addb5f179b5b431ec7b  toy_differentiable_model.tar.gz
20b68226667cc0f9c400510a6faa858156e821784891ef661ed9db02fc3defc0  differentiable_fuse_v2_design_spec.md
```

### Execution evidence

- In the isolated FUSE extraction, `make -C build` stopped at `build/Makefile:89` because HDF5 pkg-config discovery failed. The environment also lacked gfortran, CMake and nf-config. The makefile builds toml-f at lines 24–37, selects gfortran at 69 and includes both physics families at 315–365. Restoring the pinned dependencies and a compatible HDF5/NetCDF Fortran stack is necessary for a representative build.
- An attempted `Rscript` invocation for `tests/test_oneStep.R` failed because Rscript was unavailable. R was also absent. Run from the toy root when available since `model/model.R:28–30` uses relative sources. The objective imports hydroGOF and the example data readers use ncdf4.
- I used the available NetCDF C library in read-only mode. The current and legacy merged files each have 16,071 times, a single land location, precipitation 0–41.649, Oudin PET 0–4.723 and 730 negative observed values with minimum −9999 across the full record. The evaluation-period mask needs its own count. The current file has a two-dimensional precipitation array and the legacy file has three dimensions. The current elevation file has 23 bands with area sum 0.9999999999999998 and mean elevations spanning 1,389–3,515 m. The supplied distributed control also uses the single-location legacy meteorology. It cannot reveal cross-cell queue contamination by itself.
- Sections 5 and 6 document small independent Python/NumPy/SciPy calculations. They test the equations and supply reproducible targets. They cannot detect native indexing, compiler, I/O or runtime issues. The audit followed active paths and selected supporting routines. Deprecated files, third-party implementations, every NetCDF writer and every combination have not been independently certified.

## 3. Existing FUSE architecture

```mermaid
flowchart TD
 D["fuse_driver"] --> S["Domain, decisions, parameters"]
 S --> E["fuse_evaluate"]
 S --> C["SCE driver and FUNCTN"]
 C --> E
 E --> I["Initialize run and delay queue"]
 I --> L["Chunk, time and cell loops"]
 L --> O["physics_orig"]
 L --> F["physics_diff"]
 O --> A["ODE_INT and FUSE_SOLVE"]
 F --> B["implicit_solve and MOD_DERIVS_DIFF"]
 A --> Q["Q_OVERLAND"]
 B --> Q
 Q --> N["Area mean or mizuRoute"]
 N --> M["Observation windows and metrics"]
```

| Responsibility | Implementation and implications |
|---|---|
| Entry and configuration | `driver/fuse_driver.f90:75–159` initializes optional MPI, parses commands, sets up domain and structure, allocates workspace and reads evaluation observations. `def`, `idx` and `opt` evaluate defaults, indexed sets and saved optimum inputs respectively. `sce` invokes search. Preserve the four interfaces. |
| Space, time and input | `driver/setup_domain.f90:56–123` reads control data, dimensions, windows, routing, decomposition, spatial attributes, bands, hydrometeorology metadata, legacy arrays and numerics. `runtime/get_time_windows.f90:179` mirrors the day increment into DELTIM. `netcdf/domain_decomp.f90:28–46` partitions the second dimension. |
| Model compilation | `driver/setup_model_definition.f90:70–117` calls UNIQUEMODL, GETPARMETA, SELECTMODL and ASSIGN_STT/FLX/PAR. Active counts and the parameter list are copied into config. Output definition also occurs here. Model construction consequently has file side effects. |
| Parameter ownership | `prelim/getparmeta.f90:79–110` loads metadata and defaults. `util/par_insert.f90:42–63` applies active physical values and copies to MPARAM. `prelim/par_derive.f90:27–44` uses global MPARAM/DPARAM, then copies derived values back. A call with only a changed local parameter object can therefore produce stale derived quantities. |
| Evaluation | `driver/fuse_evaluate.f90:75–104,157–215` initializes, runs, times and scores each trial. It also writes parameters at 181. Separate numerical evaluation from the output policy before exposing a callable gradient interface. |
| Trajectory | Same file, 287–369, 445–461, 526–645. Reads time chunks, sets calendar fields, loads each cell, initializes fluxes, advances physics and delay, stores end states at index i+1 and fluxes at i, and carries the last state and bands to the next chunk. Preserve this staggering. |
| Routing and scoring | Same file, 383–425, 586–625. The network path uses method 1 at the outlet with area and unit conversion. Otherwise runoff is overlap-area weighted. `runtime/run_statistics.f90:95–206` matches bounds or duration-averages simulated flows to observation intervals, then masks data. |
| Storage | `types/work_types.f90:25–107` separates step, snow, route, parameter, numerical, adjoint, observations and run data. `util/alloc_scratch.f90:32–114,241–270` sizes derivative arrays even in forward mode. `types/domain_types.f90` owns spatial trajectories. `share/multi_flux_data.f90:11–20` retains global current, weighted and endpoint fluxes. |

### Structure identity and compatibility

The ten decisions are rainfall error, upper and lower architecture, surface runoff, percolation, evaporation, interflow, delay, snow and interception. `share/model_defn_data.f90:28–41,51` and `prelim/uniquemodl.f90:50–84,96–153` imply 6,912 raw tuples. Removing two upper tension stores with parallel lower storage and disallowing total-water percolation with split upper stores leaves $4(3)+4(2)+3(2)=26$ upper/lower/percolation triples. Multiplication by three surface laws and six binary decisions gives **4,992 enumerated tuples** against 5,000 slots. This count measures enumeration only. It does not establish uniqueness of hydrological behavior, scientific compatibility or derivative support.

`util/selectmodl.f90:130–145,168–219` repeats exclusions and derives a positional index. Adding a choice can change indices and overrun the fixed array. Exponential groundwater has code in `physics_orig/q_baseflow.f90:38–39` but no slot in the four lower choices. The TOPMODEL-only comment in `prelim/uniquemodl.f90:64` also deserves explicit adjudication given extra parameter handling in `prelim/assign_par.f90:187–198`. Preserve old indices with a crosswalk. Generate a stable key from named choices and equation versions, then separately declare solver and derivative compatibility.

### Reentrancy and spatial experiments

The evaluation split is useful, but changing a structure changes global SMODL, CSTATE and parameter tables. `util/xtry_2_str.f90:19–27,52–74` reconstructs dependent stores using global DPARAM. `runtime/fuse_solve.f90:114–136` creates local arrays and associates module pointers with them during Newton. `driver/sce_driver.f90:81–105` installs an external callback context. Treat concurrent calls within a process as unsupported until independently tested. MPI rank separation alone cannot prove correct basin aggregation. I found a local weighted sum at `driver/fuse_evaluate.f90:410–423` without a corresponding reduction there. Verify global numerator and denominator over a basin crossing ranks before claiming MPI-invariant objectives.

## 4. Mathematical and numerical assessment

### 4.1 Water stores and their control volumes

Use storage depths in mm, rates in mm per day and $h$ in days. For one upper and one lower store let $P_e$ be water delivered to soil, $a$ saturated area fraction, $E_i$ evaporation, $D$ percolation, $I$ interflow, $O_i$ overflow and $B$ baseflow. The balance in `physics_orig/mstate_eqn.f90:25–58` and `physics/mstate_rhs_diff.f90:53–94` reduces to

$$
\dot U=P_e(1-a)-E_1-D-I-O_1,\quad
\dot L=D-E_2-B-O_2,\qquad
Q_g=P_e a+I+O_1+O_2+B.
$$

Thus $\dot U+\dot L=P_e-E_1-E_2-Q_g$. This is an algebraic identity for consistent fluxes. It does not guarantee that accepted states, saved fluxes and routed output satisfy the same identity. Use generated runoff for the land balance. With outlet flow include changes in delay and reach storage.

- `prelim/assign_stt.f90:25–62` determines the active vector. `prelim/bucketsize.f90:19–30` partitions capacity $C_i$ into $T_i^{max}=rC_i$ and $F_i^{max}=(1-r)C_i$, then splits upper tension by FRCHZNE and lower free capacity by FPRIMQB. Derived totals are views. Summing them with constituent stores double-counts water.
- With split upper tension, recharge receives infiltration, passes water to excess tension, then to free water. Each donor loses exactly the transfer its recipient gains. With parallel lower stores, tension receives $(1-p)D$ and each free store receives $(pD+T_{2\to F})/2$, where $p=\mathrm{PERCFRAC}$. FPRIMQB sets capacities and does not replace the half split in these equations. A parameter-dependent partition must be differentiated.
- `share/fuse_globaldata.f90:19` and `prelim/init_state.f90:41–53` set initial water to 25% of relevant capacities and interception to zero. Band SWE starts at zero in `driver/fuse_evaluate.f90:201–210`. For the one-store upper case $dU_0/dC_1=0.25$. For upper tension $dT_0=0.25(r\,dC_1+C_1\,dr)$. Carry this dependence through unscored warm-up. An externally prescribed restart has a different derivative contract.

### 4.2 Process equations and differences between paths

| Component | Evidence and assessment |
|---|---|
| Effective rainfall | `physics_orig/qrainerror.f90:15–30` writes global M_FLUX using a positive-part additive correction or a multiplier. `physics/physics_diff.f90:43–55` calls it in the no-snow case. `runtime/initfluxes.f90:23` has just zeroed the work flux. No copy back occurs before `physics/mod_derivs_diff.f90:45–60`. The soil calculation consequently sees zero work rainfall on this path. Test a single positive rain pulse before any no-snow calibration. |
| Evaporation | `physics_orig/evap_upper.f90:26–61` and `evap_lower.f90:26–42` subtract interception evaporation from PET. Sequential withdrawal uses remaining demand, root weighting uses prescribed fractions. `physics/evap_upper_diff.f90:88–126` uses a smoothed tension fraction of total water for one store. `evap_lower_diff.f90:46–86` returns zero for unlimited lower stores. Root weighting can then leave demand unused. Decide if intended before calibrating the fraction. |
| Saturated area | `physics_orig/qsatexcess.f90:35–55` uses ARNO/VIC $1-[1-\min(U/C_1,1)]^b$, PRMS capped tension fraction times SAREAMAX, or topographic exceedance. `physics/qsatexcess_diff.f90:72–101,112–158` smooths the ARNO deficit and forms $Q_s=P_e a$. Only ARNO has a state derivative here. |
| Percolation | `physics_orig/qpercolate.f90:24–32` uses $K(U/C_1)^c$, $K(F_1/F_1^{max})^c$, or $Q_{bsat}[1+m(1-L/C_2)^e]F_1/F_1^{max}$. The last expression can take a fractional power of a negative deficit if unlimited storage exceeds its scale. Test or explicitly restrict this combination. `physics/qpercolate_diff.f90:59–108` smooths the first two fractions. |
| Interflow and overflow | `physics/qinterflow_diff.f90:45–52` computes zero or $k_I F_1/F_1^{max}$. `physics_orig/q_misscell.f90:42–91` gates transfers and overflow with logistic functions. `physics/q_misscell_diff.f90:73–83` forces upper overflow to zero for one-store ARNO. This changes total infiltration near capacity even with identical parameter values. |
| Groundwater | `physics_orig/q_baseflow.f90:23–42` gives two linear outflows, a single linear recession, a scaled power law, exponential recession or a finite-store power law. `physics/q_baseflow_diff.f90:49–101` differentiates only $B=Q_{bsat}(L/C_2)^n$. For this law $C_2$ is a scale, not a hard maximum. |
| Hillslope delay | `physics_orig/q_overland.f90:67–93` includes baseflow and both overflows in the routed sum. `prelim/qtimedelay.f90:59–137` creates discrete gamma probabilities or identity routing. A separate network can follow. |
| Channel routing | `mizuRoute/network_routing.f90:59–125` conditionally remaps runoff, converts basin input to lateral inflow, retains previous inflow, advances in reach order over substeps and accumulates flow. Audit units and state reset with the exact submodule. The wrapper alone cannot establish conservation or derivative support. |

### 4.3 Snow mass, partition and sensitivity

For elevation difference $\Delta z$, let $v=\Delta z\,OPG/1000$, $g=1+v$ for nonnegative elevation difference and $g=(1-v)^{-1}$ otherwise. $T_b=T+\Delta z\,LAPSE/1000$. The elevation sign is fixed geometry. It does not create a parameter switch in OPG. `netcdf/read_elevbands.f90:109–124` computes the forcing elevation from area-weighted band elevations. This does not in general guarantee $\sum_b A_b g_b=1$. Diagnose adjusted precipitation relative to raw precipitation separately from model water balance.

**Original.** `physics_orig/update_swe.f90:45–58,74–126` applies the orographic correction before additive bias, uses hard temperature tests and can melt current snowfall when prior SWE is positive. At exactly PXTEMP, snowfall requires less than and rain requires greater than. With 10 mm/day precipitation, unit multiplier, zero elevation difference, no prior snow and one day, neither flux receives the 10 mm. This is a partition defect at equality independent of how often it occurs. Choose an inclusive branch or compute rain by subtraction.

**Differentiable path.** `physics/update_swe_diff.f90:126–179,191–249,255–328` applies the precipitation correction before elevation scaling. With $s_m(v)=(v+\sqrt{v^2+m})/2$, $P_b=g P_{adj}$, and seasonal melt coefficient $M$,

$$
f_b=\sigma((PXTEMP-T_b)/0.01),\quad
m_b=\min[M s_{10^{-4}}(T_b-MBASE),W_b^-/h],
$$
$$
W_b^+=\max[0,W_b^-+h(P_b f_b-m_b)],\qquad
P_e=\sum_b A_b[P_b(1-f_b)+m_b].
$$

The seasonal coefficient interpolates MFMIN and MFMAX with a sine and uses Gregorian leap logic. The old routine only tests divisibility by four. The new melt cap excludes current snowfall. Additive bias, melt timing and phase partition are independent changes to test separately. At zero raw precipitation and zero additive bias, $s_{10^{-4}}(0)=0.005$ mm/day before elevation scaling. Specify whether dry-day input is acceptable. Multiplicative bias avoids this particular effect.

For fixed $h$, $df=f(1-f)(dPXTEMP-dT_b)/0.01$. Differentiate the selected melt branch using $dM\,s_m+M s'_m(dT_b-dMBASE)$ or $dW_b^-/h$. The code chooses the potential branch at equality and zeroes SWE tangents at $W\le10^{-12}$ while retaining positive water there. This is a convention over a small interval. Test sensitivity closure $d\Delta W/h+dP_e=d\sum A_b P_b$ and record branch changes. The input reader permits area error up to $10^{-2}$, while the differentiable routine stops above $10^{-6}$ at line 194. Validate once on input.

### 4.4 Canopy coupling

`physics_orig/update_interception.f90:56–57,89–112,121–175,231–259` implements a scalar implicit solve with bracketing. For incoming liquid $P_0$, demand $E_p$, storage $C$, reference $C_r$, $\phi=\sigma((C-C_r)/10^{-5})$, and $w=C/(C+10^{-6})$,

$$
R_C=C-C^- -h[P_0(1-\phi)-E_p w],\quad
P_e=P_0\phi,\quad E_c=E_p w.
$$

For nonnegative inputs $R'_C=1+h(P_0\phi'+E_p w')\ge1$. The bracket from zero to $C^-+hP_0$ contains a root. The steep scales can still produce severe curvature. Test both sides of $C_r$, small PET and dry-down. There is no independent gravity drainage term in this equation.

**State transfer defect.** `solver_orig/physics_orig.f90:49–53,87–99` copies into FSTATE, runs interception and returns W_FLUX. `util/xtry_2_str.f90:27–74` has an INTENT(OUT) target and no SINT_0 assignment. `driver/fuse_evaluate.f90:601–605` saves that reconstructed state. The updated canopy store has no reliable path to the next step. `physics_orig/wgt_fluxes.f90:23–55` also omits PIN0, PTHRU and EVAP_0. A wet pulse followed by dry PET should test both state carry and reported fluxes.

**Recommendation.** With fixed snow supply and canopy-first PET allocation the Jacobian is block lower triangular. A converged scalar canopy solve feeding a same-step soil solve is algebraically equivalent to a monolithic solve for this one-way coupling, provided flux times, tolerances and tangent propagation agree. Include canopy in the common balance and residual specification. Use the scalar solution as an independent oracle. Bidirectional snow interception, sublimation or competing PET allocation would require a new coupling assessment.

### 4.5 Legacy integration and error control

`share/model_numerix.f90:12–35` and `prelim/getnumerix.f90:61–81` distinguish integrator, temporal control, starting estimate, Jacobian updates, line search, end-step handling and tolerances. The supplied lumped v2 numerics file selects **fixed implicit Euler** (2, 0). The 2008 adaptive method is historical context. Do not infer the current settings from the paper.

| Choice in `runtime/ode_int.f90` | Accepted calculation and audit point |
|---|---|
| Explicit Euler, 126–133 | Forward tendency, then impose bounds. Any adjusted flux or state belongs to the map being differentiated. |
| Implicit Euler, 138–153 | Newton with old, midpoint predictor or full predictor start. Rebuilds end state from final tendency. CHECK is returned but lacks the retry logic visible for implicit Heun. |
| Explicit Heun, 158–177 | Safeguarded predictor and endpoint tendency, mean flux and corrected state. Include predictor and both stages in the tangent. |
| Implicit Heun, 181–221 | Trapezoidal residual, endpoint averaging and state checks. Adaptive Newton failure reduces the step or returns an error. |
| Semi-implicit, 226–241 | Explicit lower estimate and FUSE_SIEUL path. `runtime/fuse_solve.f90:159–160` and `solver_orig/disaggflux.f90:48–115` show linearized flux reconstruction and constraints. Differentiation may require derivatives of the linearization itself. |

`solver_orig/fmin.f90:22–30` defines Euler and Heun residuals. `solver_orig/newtoniter.f90:72–153,189–194` uses finite-difference ODE derivatives, optional Jacobian reuse, LU and optional line search. `runtime/ode_int.f90:250–315` compares absolute high/low differences against absolute plus relative state tolerance, selects the largest excess, scales step size with a square root and accepts at the minimum step under the coded exception. It commits weighted flux only for accepted substeps. `physics_orig/wgt_fluxes.f90:23–55` weights by substep/full duration. `runtime/fuse_solve.f90:228–247` reconstructs the final state from accumulated fluxes. Compare that state with the last accepted iterate during regression.

**Invalid adaptive combinations.** STATE1_LO is assigned for the Heun and semi-implicit branches at 160, 221 and 228. Neither Euler branch sets it before the common adaptive read at 252. Reject adaptive Euler pending an embedded estimate or step doubling. The supplied fixed-step fixture avoids this defect. Track minimum-step acceptance separately from ordinary tolerance satisfaction.

### 4.6 Differentiable integration and failure behavior

`physics/physics_diff.f90:43–71` advances snow first, rejects interception and invokes one implicit solve. `physics/implicit_solve.f90:12–17,140–176,196–248` uses global DELTIM, a maximum of 100 iterations, the old state as initial trial and
$$
R=x-x^- - h f(x),\quad \psi=\tfrac12 R^T R,\quad H=I-hJ_x.
$$
The driver sets both step durations from DELTIM at `driver/fuse_evaluate.f90:287–288`. Passing a shorter snow step alone would leave soil on the full interval.

The solver limits the Newton direction and suppresses outward components. It tries five line-search values with factor 0.5, permits $\psi_{new}\le\psi+10^{-6}$, then tries 0.1 of the direction with bound repair (253–321). Three consequences matter.

1. The function test compares **half the squared norm** to ERR_ITER_FUNC. At $10^{-12}$ this permits about $1.41\times10^{-6}$ mm in Euclidean residual. A small relative increment alone declares convergence at 332–334. An outward direction removed at the bound can yield a zero denominator at 273 and apparent convergence at nonzero residual. Guard it and test scaled residual and feasibility at every successful exit.
2. On exhaustion, lines 293–297 and 324–350 retain a best tendency and form $x^-+h g_{best}$. The mutable flux object may describe another trial. `conserve_clamp` changes the structured state, but line 356 returns the unchanged vector. The driver then reconstructs from that vector. A warning and zero error code can accompany inconsistent output. Return a failed step with diagnostics or retry from saved state, including snow, without irreversible writes.
3. `physics/fix_ovshoot.f90:138–154` allows unlimited power storage up to $1000C_2$. `physics/conserve_clamp.f90:273–289` clips WATR_2 above $C_2$ and creates overflow regardless of the architecture in that case. Lines 163–171 also require checking proportional correction denominators. A generic clamp can change the groundwater hypothesis.

For production, return the residual norm, step norm, iteration count, active bounds, retry history, accepted state and consistent integrated fluxes. At a bound use a physically defined transfer or active constraint. If no admissible root exists, reducing the step can help, but it cannot fix an outward continuous vector field at capacity.

## 5. Differentiability assessment

### 5.1 What actually propagates

`physics/mod_derivs_diff.f90:45–60` uses presence of J_g to request state partials and calls the seven flux routines before assembly. `physics/implicit_solve.f90:219,288,319` always requests J_g for the initial and updated Newton iterates, even when the user only wants discharge. Trial line-search evaluations omit it. The one-sided `jac_flux` routine at 58–104 copies work, uses a negative perturbation unless the lower bound intervenes and does not check the upper bound after reversal. I found no call to it in the production Newton loop.

| Quantity | Supplied implementation | Needed to claim a gradient |
|---|---|---|
| Local state partials | ARNO, upper evaporation, two power percolation inputs and power groundwater have selected formulas. `physics/mstate_rhs_diff.f90:70–73,98–101` writes numerical rows 1 and 2. | Differentiate the exact active flux graph and use named active indices. Adding canopy ahead of U would invalidate hard-coded rows. |
| Missing terms | Row 1 has $-P_e a_x-E_{1,x}-D_x$. Row 2 has $D_x-B_x$. Neither covers active interflow, overflow, lower ET or state-dependent supply. | Missing terms are harmless only when identically zero or independent of state. E.g. above field capacity, interflow contributes $-k_I/F_1^{max}$ to the upper diagonal. |
| Hard stops | `physics/qsatexcess_diff.f90:118,145`, `q_baseflow_diff.f90:56,61,80,85`, `qpercolate_diff.f90:108`, `evap_upper_diff.f90:85` and `mstate_rhs_diff.f90:71,99`. | Reject unsupported pairs during setup. A forward formula behind a derivative stop cannot be offered through this Newton path. |
| Snow partials | `physics/physics_diff.f90:46` omits want_dparam. `update_swe_diff.f90:126,210,306–336` defaults it off, yet writes dL_dPar from the effective-precipitation array. | Explicitly enable, reset per trial and store by cell and band. A derivative of effective rainfall has different units and meaning from a loss gradient. |
| Column identity | `share/fuse_globaldata.f90:36–39` places MBASE first and precipitation error seventh. `prelim/assign_par.f90:35–79` places precipitation error first, potentially followed by child parameters, then snow. | Scatter by parameter ID. The local seven-vector cannot be copied to global columns 1–7 as if aligned. |
| Sensitivity memory | `util/alloc_scratch.f90:79–92` zeros snow derivatives at allocation. `driver/fuse_evaluate.f90:537–551,619–625` exchanges the parent band variables, not the extended derivative field. | If enabled unchanged, tangents can follow traversal order or prior trials. Persist and reset the same quantities carried by the primal trajectory. |
| Soil and outlet | `types/work_types.f90:78–80` has flux partials and a loss vector. `physics/implicit_solve.f90:237–248` solves for one Newton increment. `netcdf/put_output.f90:179` marks future parameter output. | Add direct parameter and input partials, a persistent state sensitivity matrix, integrated flux tangents, routed histories, observation mapping and objective contraction. |

### 5.2 Bounds and smoothing are scientific choices

`physics/smoothers.f90:19–54,60–104` implements
$$
r(x,C)=\frac{\max(0,C-s_m(C-x))}{C},\quad
s'_m(v)=\tfrac12(1+v/\sqrt{v^2+m}).
$$
The derivative returned is $s'_m(C-x)/C$, even on the constant zero branch. That branch extends to $x=m/(4C)$ for positive $C$. With $C=25$ mm and $m=10^{-4}$ mm² the threshold is $10^{-6}$ mm, above the example floor $2.5\times10^{-7}$ mm. A perturbation wholly inside that interval returns zero slope while dsfrac returns approximately 0.04 per mm. At the kink define one-sided behavior. For diagnostic free storage $F=\max(0,U-r_T C_1)$, the chain rule also needs the active derivative of F. `physics/qpercolate_diff.f90:77–90` copies the free derivative to WATR_1. With exponent 1 below field capacity this can be wrong even though higher powers can mask the problem.

**ARNO endpoint check.** With $u=1-U/C_1$, the implemented $a=1-s_{10^{-4}}(u)^b$ has a negative value at dry storage and leaves $0.005^b$ unsaturated at capacity. Values below are direct evaluations of `physics/qsatexcess_diff.f90:48,77–92`. Bounds and default come from `test/CAN_05BB001/lumped/settings/fuse_v2/fuse_zConstraints_snow.txt:30`.

| b | Unsaturated fraction at capacity | Interpretation |
|---:|---:|---|
| 0.001 | 0.994716 | Lower parameter bound. Almost all incoming water can still infiltrate. |
| 0.25 | 0.265915 | For 10 mm/day input, 2.659 mm/day remains before losses. |
| 2.127 | 0.00001276 | Example default. A test only at the default would conceal the range of effects. |

For $b=0.25$, $U/C_1=10^{-8}$ gives $a=-6.2473\times10^{-6}$. At the opposite endpoint let $U^-=C_1$, PET and interflow zero, total-water $K=0.1$ mm/day and $P_e=10$. Percolation cannot exceed 0.1 and overflow is disabled. Throughout the feasible interval the net input is positive, so **there is no feasible backward Euler root**. This is an equation-level counterexample within the example ranges. It explains why a projected zero step cannot certify a valid solution.

Retain the hard bounded law as a reference. Compare an explicitly accounted spill flux with a bounded monotone interpolant restricted to a declared transition interval that matches endpoint values and interior slopes. A fractional power below one has unbounded derivative at saturation. Any finite-slope replacement changes the law. Quantify runoff volume, peak timing, recession signatures and calibration shifts over the full b range. Use dimensioned widths. FUSE adds $m$ under the square root while the toy adds $\epsilon^2$. Equal numerical settings have different meanings.

### 5.3 Direct and inherited derivatives

Use independent process fluxes $q$, diagnosed quantities $v(x,\theta,u)$, and signed transfer coefficients $A$. Below, $q_x$ includes paths through v. For any variable $z$,

$$
 f=Aq,\quad f_z=Aq_z+A_z q,\qquad q_z=q_{z|v}+q_v v_z.
$$

For ordinary transfers the column sum of A is zero. For stores on different support areas test the area-weighted sum in common volume units. One option for PERCFRAC is to define the split fluxes upstream and keep A constant. Another is to differentiate the partition coefficients. Never apply both. Omit diagnostic totals from the independent edge set.

For the two-store candidate away from kinks, write $a=1-s_m(1-U/C_1)^b$, $E=E_p r(U,r_T C_1)$, $D=K r(U,C_1)^c$. With $v=s_m(1-U/C_1)$,

$$
 a_U=b v^{b-1}s'_m/C_1,\quad a_b=-v^b\log v,\quad
 a_{C_1}=-a_U U/C_1,\quad
 D_K=r^c,\quad D_c=D\log r,\quad D_U=Kcr^{c-1}r_U .
$$
On the positive branch $r_C=(1-s'_m(C-x)-r)/C$. Include the product $r_T C_1$ and parameter-dependent lower scales. At zero use the appropriate limit, e.g. $r^c\log r\to0$ for $c>0$. $Q_{s,P_e}=a$, $f_{U,P_e}=1-a$ and $f_{U,E_p}=-r(U,r_TC_1)$. The snow derivatives supply $P_{e,\theta}$ and temperature/precipitation paths. Introduce input partials explicitly in the process contract.

For a converged step with old and new states, $S=dx/d\theta$, $V=du/d\theta$,

$$
R_+S^+=-R_-S^- - R_\theta-R_u V-R_h h_\theta.
$$

For fixed $h$ and full-step forcing, put $G=f_\theta+f_uV$. Use partials holding state fixed.

| Scheme | Discrete tangent in the smooth interior |
|---|---|
| Forward Euler | $S^+=(I+hJ^-)S^-+hG^-$ |
| Explicit Heun | $S^*=S^-+h(J^-S^-+G^-)$, then $S^+=S^-+h(J^-S^-+G^-+J^*S^*+G^*)/2$ |
| Backward Euler | $(I-hJ^+)S^+=S^-+hG^+$ |
| Implicit Heun | $(I-hJ^+/2)S^+=(I+hJ^-/2)S^-+h(G^-+G^+)/2$ |
| Linearized solve $M\delta=b$ | $M\,d\delta=db-(dM)\delta$. State-dependent Jacobians inside M can introduce second derivatives. Defer this path. |

These formulas exclude projections or operator splits. Compose each accepted stage with its actual constraint and flux correction. For a backward Euler volume $v=hq^+$, $dv=h(q_x S^++q_\theta+q_uV)+q^+dh$. Sum accepted volumes and divide by the output interval for a mean rate. A recorded, fixed substep schedule gives a conditional derivative. Repeat the perturbation with a live controller and classify schedule changes separately. Never advance history on rejected attempts.

**Factorization detail.** The LU at lines 247–248 is for the previous iterate. At line 319 a new Jg is evaluated, and either the step-size exit or the next residual test can finish before another factorization. An initially converged state can skip LU entirely. Assemble and factor at the returned state unless a matching factorization can be demonstrated. Solve all active columns against that matrix. Differentiating Newton iterations would give the derivative of a particular truncated algorithm, which may differ materially at failures.

### 5.4 Independent two-store numerical target

I solved the equations above with SciPy root at tolerance $10^{-12}$, $h=1$, $(U^-,L^-)=(25,50)$, $C_1=100,C_2=200,r_T=0.5,b=0.25,c=n=2$, fixed $Q_{bsat}=3$, $P_e=10,E_p=2,K=5$. Interflow, lower ET and overflow were zero. The test deliberately holds QBSAT independent to isolate assembly. The returned state was (32.26139481, 50.33041250) mm with max absolute residual $1.23\times10^{-15}$ mm or less. Rows are U and L, columns of S are effective supply, PET and K.

$$
J=\begin{pmatrix}-0.10574031&0\\0.03226139&-0.00754956\end{pmatrix},\quad
S^+=\begin{pmatrix}0.82046836&-0.58352568&-0.09412676\\0.02627112&-0.01868429&0.10028598\end{pmatrix}.
$$

| Centered absolute increment | Max error in J against perturbed tendencies | Max error in S against re-solved steps |
|---:|---:|---:|
| 0.001 | 1.38e−12 | 1.78e−10 |
| 0.0001 | 1.07e−11 | 2.35e−11 |
| 0.00001 | 5.96e−11 | 2.28e−10 |

These are independent reference numbers for an interior test, not measured errors in the Fortran implementation. Full parameter tests must rederive QBSAT and the initial state.

### 5.5 Topographic distribution and groundwater coupling

`prelim/mean_tipow.f90:21–22,38–67` approximates a moment using 2,000 equal bins on log-index 0 to 50. With $a_g=TISHAPE,\ \chi=(LOGLAMB-3)/a_g$, the CDF is $F(y)=P(a_g,\max(y-3,0)/\chi)$, where P is the regularized lower gamma function. For bin midpoint $\bar y_i$,

$$
M=\sum_i e^{\bar y_i/n}[F(y_i)-F(y_{i-1})],\quad
Q_{bsat}=BASERTE\,\frac{C_2}{1000\,n M^n}.
$$

The second equation applies to unlimpow_2 (`prelim/qbsaturatn.f90:30–36`). `physics/qsatexcess_diff.f90:123–145` forms $t=M/(L/C_2+10^{-8})$. Area is zero above MAXPOW, the last midpoint transform, and $1-F(n\log t)$ otherwise. Prefer $n\log t$ over forming a potentially large power first. The finite sum is not normalized by captured probability. The hard cutoff can introduce a jump.

Even with **ARNO surface runoff**, power groundwater depends on the topographic moment. For positive flows,
$$
d\log B=d\log BASERTE+d\log C_2-d\log n
 -n\,d\log M+\log[(L/C_2)/M]\,dn+n(d\log L-d\log C_2).
$$
Differentiate bin masses and midpoint transforms, including $-\bar y_i\,dn/n^2$ in their log derivative. An untruncated shifted gamma has moment $e^{3/n}(1-\chi/n)^{-a_g}$ only if $n>\chi$, by integrating the exponential against the gamma density. The example bounds allow $n=1,\chi=3.5$. Replacing quadrature with the analytic moment would change the model and can be undefined. Check sensitivity to truncation and tail cancellation separately from the derivative of the coded sum.

**Weibull experiment.** A defensible candidate retains the shift and models $y-3$, giving area $\exp[-(z/\lambda)^k]$ for $z=\max(n\log t-3,0)$, subject to a declared tail rule. For positive z, $da=-a(z/\lambda)^k[\log(z/\lambda)dk+k(dz/z-d\lambda/\lambda)]$. Test zero separately. Matching the shifted mean would set $\lambda=(LOGLAMB-3)/\Gamma(1+1/k)$. This does not preserve M or the full saturation curve. For an infinite tail the exponential moment diverges for $k<1$, and for $k=1$ requires $\lambda<n$. Compare (i) unchanged gamma, (ii) changed area law with groundwater held fixed as a diagnostic, and (iii) a consistent joint change. Compare fixed parameters before recalibration. Keep the routing gamma independent.

### 5.6 Delay, objectives and external gradients

The FUSE gamma delay has shape 2.5, mean $\tau=TIMEDELAY$ and CDF $F_j=P(2.5,2.5jh/\tau)$. `prelim/qtimedelay.f90:100–130` stops at 0.999 and normalizes the retained differences. For fixed support $dF_j/d\tau=-(jh/\tau)p_\tau(jh)$ with p the travel-time density. Differentiate differences and their sum. With $w_j=v_j/\sum v$, $dw_j=(dv_j-w_j\sum dv)/\sum v$. Require $\sum dw=0$. Differentiate both queue input and weights. When the support changes the gradient is conditional. A fixed horizon selected over allowed parameter ranges is easier to verify. If the loop exhausts without EXIT, JTIM can be NTDH+1 at line 120. The interval $0.99\le F_{last}<0.999$ passes the later guard and can exceed the allocated slice. This is a latent edge case given the supplied 500-day horizon and 5-day upper mean.

**Spatial counterexample.** `types/work_types.f90:67` owns one vector. `driver/fuse_evaluate.f90:169–173,347–370,586–591` initializes it once per run and advances it for every valid cell. `physics_orig/q_overland.f90:81–87` consumes its first entry and shifts. For two cells A and B with inputs 1 and 0 and initially empty histories, visiting A then B yields $w_1,w_2$ at the same model time. Independent histories yield $w_1,0$. The example mean 1.823 days gives $w_1$ about 0.2604 before normalization. Use per-cell queues or route a basin total once only if all kernels are identical, aggregation is linear and cell-level output is unnecessary.

Let H map simulated intervals to observations, including spatial conversion, with a fixed mask. Then $\nabla_\theta L=(H Q_\theta)^T\nabla_{HQ}L+\partial_\theta L$, plus derivatives of H where weights or geometry vary. For MSE use $2e/N$. For NSE use $-2e/\sum(o-\bar o)^2$ for the score. For RMSE use $e/(N\,RMSE)$ away from zero. For KGE with component errors d the score differential is $-d^T\,dd/\|d\|$. Differentiate mean, standard deviation, correlation and, for KGEP, the CV ratio. Report undefined variance, tiny means, exact-fit norms, absolute-error ties and invalid logarithms explicitly. Squared distance to the KGE optimum is a possible separate training loss.

`runtime/metrics.f90:30–34,81–161,165–188,220–243` supplies transforms and scores. `util/fuse_fileManager.f90:233–234,360–361` reads TRANSFO, but `runtime/run_statistics.f90:276–305` computes the selected metrics with raw inputs and separately logs RMSE. The printout can name an unapplied transform. At 205–220 no observations yields −9999. `driver/functn.f90:67–76` minimizes MAE and RMSE directly, so this sentinel can look optimal. Invalid cases must return status before optimization. Missing observations and invalid simulations require separate treatment.

`driver/sce_driver.f90:59–105,168–205` sets seed 1, validates transforms and converts bounds to search space. `util/parameter_transform.f90:37–84` and `driver/functn.f90:46–73` support identity, base-10 and natural log search. Multiply physical gradients by $1,\ln(10)\theta,\theta$, respectively. Use working precision end to end for gradient checks. `numrec/nrtype.f90:13–15` defines WP as double and MSP as default real. Perturbations through MSP can disappear. Ordered parameters such as MFMIN and MFMAX need a stated ordering policy, since the example ranges overlap. If ordered, use a conditional interval and propagate its off-diagonal derivative.

## 6. Prototype differentiable model

### 6.1 Mathematical architecture

`model/parameters.R:13–27` defines nine process and two lognormal routing parameters. `io/data_read.R:37–51` merges EM-Earth precipitation with RDRS PET by time and infers a constant day interval from the first two times. `io/read_em_earth_forcing.R:42–46` and `io/read_rdrs.R:47–58` perform time and rate conversions. Validate uniqueness, uniform spacing, units and coverage before applying one dt across the merged record.

For canopy C, unsaturated U and saturated Z, `model/one_step.R:88–175` has hard and smooth alternatives. In the hard formulation define $r_c=\min(C/C_m,1)$, $w=r_c^\gamma$, $a=1-[1-\min(U/(F+B),1)]^\alpha$. F is field capacity and B additional capacity. For nonnegative stores,

$$
E_c=E_p w,\quad P_e=P r_c+k_c(C-C_m)_+,\quad
E_u=E_p(1-w)\min(U/F,1),\quad Q_o=P_e a,
$$
$$
Q_p=K[(U-F)_+/B]^\beta,\quad Q_b=k_z Z,\quad
f=(P-E_c-P_e,\ P_e-E_u-Q_o-Q_p,\ Q_p-Q_b)^T.
$$

The sum of tendencies exactly cancels internal transfers. The smooth version uses nested smooth min/max (7–60,149–175), including a cap of one on relative percolating storage. The hard version at 135–139 does not cap above saturation. For $U=F+2B,\beta=3$, hard percolation is $8K$ versus approximately K in the smooth case. This discrepancy persists as the smoothing width tends to zero. A switch labelled smooth can therefore change extrapolation outside the intended state range.

### 6.2 Derivation and implementation checks

1. **Local derivatives.** Lines 214–265 include dependence on both capacities in $U_{max}=F+B$, quotient terms in canopy wetness and the exponent derivative $-g^\alpha\log g$, $g=1-r_s$. Lines 273–324 include the demand cross-term $-E_p h_F\,dw$, $dQ_o=a\,dP_e+P_e\,da$, the relative excess quotient and $dQ_b=k_z\,dZ+Z\,dk_z$. These signs agree with direct differentiation in the positive interior. Lines 159–165 and 249–266,316–320 use guarded bases for derivatives while forward powers use unguarded values. Below the guard the formulas cease to be exact derivatives of the same expression. Check cancellation for very small positive parts.
2. **Step.** Lines 184–196,329–377,384–405 implement $z=x+h f(x,\theta)$, $x^+=p(z)$, $A_d=D_p(I+h f_x)$, $B_d=D_p h f_\theta$. Both factors correctly include the post-step smooth positive part. The code returns state and flux derivatives separately at 414–444. Keep the distinction between the step Jacobian $A_d$ and the incidence matrix A.
3. **Trajectory.** `model/model.R:90–135` starts with zero sensitivities for fixed initial values. It computes $dQ_i=q_x S_i+q_\theta$ before $S_{i+1}=A_d S_i+B_d$, consistent with beginning-of-step fluxes. State output is pre-step, but the internal sensitivity history is post-step. Pairing the two by row would be one time step off. The returned object at 210–220 does not expose this history or a final restart state.
4. **Routing.** `model/routing.R:9–34,50–102,129–185` uses $F(t)=\Phi((\log t-\log m)/s)$. For density p the derivatives are $-tp(t)/m$ and $-tp(t)(\log t-\log m)/s$. Both coded signs and the normalization quotient are correct for fixed support. The convolution uses $w\,dQ_o+Q_o\,dw$, then adds undelayed baseflow. `model/model.R:152–187` duplicates the forward convolution. Check forward parity. The adaptive 0.999 cutoff with 2,000-bin cap is piecewise constant in length. Retain the terminal tail as water in transit.
5. **Loss.** `optimization/objective_function.R:79–106,150–225` merges timestamps, aligns gradients by match and contracts the MSE residual. This is correct for unique, matched times and a fixed valid mask. Warm-up counts rows after the merge. Missing timestamps can move its physical end. Duplicate simulation times can reuse the first derivative row. Filtering nonfinite simulations can change the objective sample with parameters. Define the window on simulation time, reject duplicate keys and fail invalid simulations.
6. **Search and cost.** `optimization/multi_calibrate.R:67–82,141–175,203–409` supports bounded random, GA, DE and L-BFGS-B comparisons, with optional analytical gradient and parameter scaling. The value and gradient wrappers can repeat a simulation. `model/model.R:95–101` allocates $45N$ doubles for two discharge derivative arrays and a full state history even with gradients disabled. At 100,000 steps this is about 36 MB before object overhead. Direct routing work scales as $O(Nmp)$ for support m and p parameters. Stream MSE contributions and keep only required histories. Benchmark before optimizing the convolution.

### 6.3 Conservation and numerical robustness

For $p(z)=(z+\sqrt{z^2+\epsilon^2})/2$, the mass defect for one step before routing is
$$
\delta=\mathbf 1^T(x^+-x)-h(P-E_c-E_u-Q_o-Q_b)
      =\sum_j[p(z_j)-z_j].
$$
Every finite term is positive in exact arithmetic for positive width. At zero each contributes $\epsilon/2$. Hard clipping also adds water when an outgoing flux overdraws a donor. Smoothing a storage fraction can make evaporation and drainage positive when the store is empty. The same eps_suz is used for depths and a dimensionless fraction at lines 150–153. Separate these scales. With $h k_z>1$ an isolated explicit linear reservoir overshoots zero, and clipping hides the instability. No error estimator controls fast canopy dynamics. Use a donor-limited, conservative formulation or a converged admissible implicit balance. Check both derivative and mass residuals after any correction.

### 6.4 Tests supplied and independent experiment

| Test script | Existing coverage | Gap |
|---|---|---|
| `tests/test_oneStep.R:22–48,68–111,115–191` | Centered differences for tendency and step matrices | One example, printed differences. Add dry, wet and crossing states, forcing columns and assertions. |
| `tests/test_routing_derivatives.R:25–44,84–105,134–188` | Weight and isolated routing partials | Check support equality before subtracting vectors. R can recycle unequal lengths. Include simultaneous input and weight perturbations. |
| `tests/test_run_model_derivatives.R:25–96` | Forty hourly steps, five pulses and 11 discharge columns | Initial U is 10 mm versus 25 mm field capacity. Very weak activation of drainage. Add a wet case and state history checks. |
| `tests/test_objective_function.R:20–44,60–116` | Example-basin MSE gradient comparison | Uses a home-directory path, zero warm-up and printed errors. Add portable short fixtures, gaps and automated failure thresholds. |

**Independent reconstruction.** I implemented the smooth equations separately using scalar values with 11-component forward tangents. I compared them with centered differences of complete reruns. I used the default parameters in their declared order $(2/3,3,0.5,25,100,0.25,100,3,0.1,0.5,0.2)$, $h=1/24$, widths 0.001, PET 2, and precipitation rates 5, 10, 3, 2 and 4 at one-based steps 6, 7, 8, 19 and 21, otherwise zero. Initial states were (0,10,1) and (0,70,1). I used a synthetic observation of 0.1 on steps 6–40 for the MSE check. Perturbations were $\epsilon\max(1,|\theta_j|)$. All runs retained 23 routing bins.

| Initial U | Relative step scale | Max absolute discharge derivative discrepancy | Max absolute MSE gradient discrepancy |
|---:|---:|---:|---:|
| 10 | 1e−4 | 1.50e−8 | 1.26e−8 |
| 10 | 1e−5 | 1.50e−10 | 1.26e−10 |
| 10 | 1e−6 | 2.84e−11 | 1.03e−12 |
| 70 | 1e−4 | 1.30e−7 | 5.49e−7 |
| 70 | 1e−5 | 1.31e−9 | 5.53e−9 |
| 70 | 1e−6 | 6.03e−10 | 4.17e−10 |

The accumulated positivity correction was **0.00235410 mm** and **0.00234435 mm**, respectively. These values concern the three stores before routing. They exclude any terminal delay tail. The small errors in the table establish internal consistency of the reconstructed equations under these conditions. They do not validate R indexing or the hand-coded matrices by execution. The positive water increment illustrates why gradient agreement cannot substitute for a conservation check.

**Transfer to FUSE.** Reuse the separation of flux and step partials, named parameter columns, direct plus inherited output sensitivities, normalized kernel differentiation and independent testing levels. Generalize timing, initial-condition dependence, active topology and history ownership. Do not transplant the explicit projection, hard-coded dimensions, canopy science, quick-flow-only delay or post-merge warm-up convention by default.

## 7. Critical review of the design specification

### Recommended first structures

| Decision | Original regression | Two-store process test | First catchment gradient target |
|---|---|---|---|
| RFERR | multiplc_e | multiplc_e | multiplc_e |
| ARCH1 | tension1_1 | onestate_1 | onestate_1 |
| ARCH2 | tens2pll_2 | unlimpow_2 | unlimpow_2 |
| QSURF | arno_x_vic | arno_x_vic | arno_x_vic |
| QPERC | perc_f2sat | perc_w2sat | perc_w2sat |
| ESOIL | sequential | sequential | sequential |
| QINTF | intflwnone | intflwnone | intflwnone |
| Q_TDH | rout_gamma | no_routing | rout_gamma |
| SNOWM | temp_index | no_snowmod | temp_index |
| INTRC | no_intrcep | no_intrcep | gr5h_intrc after coupling |

The left column is from `test/CAN_05BB001/lumped/settings/fuse_v2/fuse_zDecisions_2.txt:2–11`. The other columns are recommendations. The middle column requires the no-snow fix and an explicit ARNO endpoint policy. It isolates the two-row Jacobian, avoids free-water diagnosis and eliminates interflow and lower ET. Start with externally supplied effective rain in a unit test. The final target is intentionally unavailable today. First add snow and gamma separately, then test the full chain with the existing canopy law. Preserve an intermediate no-canopy reference.

The power reservoir minimizes new state-derivative code but brings a gamma-moment parameter dependence. A parallel analytical benchmark with linear lower storage is valuable. Its slope is simply QB_PRMS, but `physics/q_baseflow_diff.f90:59–61` stops today. If moment derivatives dominate early work, add this as a named second option. Freezing QBSAT is legitimate for an isolated test only.

### Requirements mapped to delivered capability

| Spec | Existing FUSE or prototype evidence | Required change and decision |
|---|---|---|
| R01, R12 | CLI and evaluator, sections 2–3. The R project includes example scripts. | Keep Fortran interfaces and baseline manifests. Version every intentional scientific difference and record the expected test delta. |
| R02, R10 | UNIQUEMODL, SELECTMODL, ASSIGN routines. Toy topology fixed. | Generate metadata and validation from the same decision table. Validate forward, Newton, full tangent and routing independently. Record reason codes. |
| R03 | Process routines group equations but pass full work or globals. Toy returns value and partials. | Document active inputs, forcing derivatives, units, reference area, terminal limits and auxiliary outputs. Narrow arguments as each option is verified. |
| R04 | Two conservation routines duplicate signs and omit some derivative terms. | Use one transfer list or generated sparse updates for values and derivatives. Include parameterized splits and diagnostic links. Compare with a separately coded balance. |
| R05 | Partial soil J and optional snow derivatives. Toy has state and parameter matrices. | Add derived-parameter, input and direct flux columns. Use independent forward AD or dual numbers as an oracle and numerical checks for whole paths. |
| R06 | Backward Euler, original integrator suite and toy explicit A/B. | Introduce accepted-step residual and flux contracts. Solve at the final linearization, differentiate initialization and carry histories through warm-up. |
| R07 | Weighted fluxes, clamps and snow caps. Prototype projects final states. | Define per-store ledgers, active regimes, retry rollback, finite checks and outlet volume diagnostics. Test changes of regime explicitly. |
| R08 | Optional Jg, unconditional workspace and R derivative arrays. | Separate values, state partials for Newton, full tangents and scalar contraction. Allocate only requested histories. Verify identical primals. |
| R09 | Evaluation split, legacy shared parameters, SCE callback, R loss wrappers. | Isolate a callable numerical evaluator from output and optimization. Keep model decisions immutable during each evaluation. |
| R11 | Example controls, time bounds, multiple metrics and SCE. Toy comparison scripts. | Record masks, spin-up, parameter transforms, numerical failures, seeds, code and data hashes, routing and evaluation conventions. |

### Interfaces and alternatives

- **Structure and memory.** Resolve the topology into immutable state, flux and parameter IDs with local-to-global maps. Distinguish persistent per-instance state from scratch per worker. Give each cell its own SWE, delay and tangent history. Only introduce a generic graph engine if multiple verified structures demonstrate a need. Short indexed Fortran updates can represent a sparse incidence matrix without allocating a dense matrix.
- **Constitutive evaluation.** Return fluxes and selected partials at one trial state without modifying persistent storage. Include explicit dependence on geometry, associated forcings, shared demand and derived parameters. Compute shared intermediates once. Forcing pre-processing can be differentiated as a separate operator. The snow step is a state update with history, not just a stateless flux.
- **Numerical integration.** Own the residual, feasibility, tolerances, accepted quadrature and step record. Expose a tangent solve on that record. Analytical partials give control over limits, while independent forward AD is useful for small kernels and complicated parameter maps. AD through the iterations inherits branch and stopping behavior. Finite differences are valuable verification tools and expensive production gradients. Complex-step checks apply only to analytic, complex-compatible subsets.
- **Spatial parameter estimation.** For catchment or HRU i, map attributes through $z_i=g_\omega(a_i)$, $\theta_i=T_i(z_i)$. Return local vector-Jacobian products and sum $\nabla_\omega L=\sum_i g_{\omega,i}^T T_{z,i}^T \nabla_{\theta_i} L$. Include routing and shared parameters before contraction. For time-varying parameters the current Jacobian acts on the current input while state memory carries earlier effects. Use seeded directions or reverse accumulation with checkpointing when the number of independent time/location inputs becomes large. Avoid a dense global state-by-weight matrix.
- **Evaluation and optimization.** Offer a pure numerical result including status, simulation outputs, optional scalar gradient or seeded sensitivities, diagnostics and final restart. Keep masks and score definitions independent of optimizer. A gradient-free caller must see the same trajectory as a gradient caller using the same equations and solver. Reserve legacy search precision for compatibility tests.
- **Experiment and coupling boundary.** Select structures and weights using training data only. Compare a strong single model with calibration-selected mosaics and static or dynamic combinations on held-out periods and catchments. A time-dependent weighted storage acquires a term from changing weights. Do not claim mixture water balance from member closure alone. A future BMI adapter should expose time, update-until, units, grids, feature IDs and exchanged flux intervals. Keep tangent or loss interfaces separate. Confirm whether delay represents hillslope or channel travel before composing with mizuRoute.

## 8. Prioritized findings and recommendations

**Classification.** V means verified by source tracing or direct algebra, N an independent numerical check, P a potential problem requiring native evidence, A an architectural recommendation and J a scientific choice. Confidence concerns the stated finding, not its frequency in real simulations. Critical means results can silently be wrong or the claimed capability is blocked. High affects an important option or comparison. Medium affects extension, cost or edge cases. P0 precedes acceptance of the affected baseline, P1 precedes first complete gradients, P2 precedes expansion and P3 is optional research. Findings conditional on a branch apply when that branch is used.

| ID | Class and confidence | Severity / priority | Evidence, consequence and action |
|---|---|---|---|
| F01 | V high | Critical P0 | `share/model_numerix.f90:33–35` declares diff_mode. `driver/fuse_evaluate.f90:498,557–574` reads it. A source-wide search found no assignment, including `prelim/getnumerix.f90:61–78`. A zero-filled build can appear to select original physics. Define and echo a validated mode with a documented original default. |
| F02 | V high | Critical P0 | Section 4.2, no-snow work flux remains zero. Make rainfall correction an explicit input/output operation shared by both branches. Verify identity at unit multiplier. |
| F03 | V high | Critical P0 | Section 4.4, lost canopy carry and absent weighted canopy outputs. Persist SINT_0 and preserve one full-step copy of sequential canopy fluxes. Verify pulse plus dry-down. |
| F04 | V high | Critical P0 | Section 5.6, one delay queue shifts across cells. Allocate by land unit and run or prove aggregation equivalence. Check cell order, masking and chunks. |
| F05 | V high | Critical P0 | `physics/implicit_solve.f90:264–273,332–356` admits stagnation and can return unclamped x1 with different fluxes. Require residual success, bounds and consistent fluxes. Force failure and rollback. |
| F06 | V, N high | Critical P0 | Section 5.2, negative saturated area near dry conditions and missing full-store spill can eliminate a feasible root. Approve an endpoint law and test a parameter sweep. |
| F07 | V high | High P0 | `runtime/ode_int.f90:126–153,251–255` uses an unset low estimate for adaptive Euler. Reject this pairing until verified. Test CHECK handling for implicit Euler separately. |
| F08 | V high | High P0 | `physics_orig/update_swe.f90:89–126` loses precipitation exactly at the phase threshold. Make the partition exhaustive and retain the old output as a known-failure example. |
| F09 | V high | High P0 | Section 5.6, configured transformation is not used for selected scores. No-data sentinel can win a minimized error. Apply transformation explicitly, freeze masks and return invalid status. |
| F10 | V high | Critical P1 | Sections 5.1–5.4, incomplete J, absent soil parameter solve, no routed objective tangent. Publish support by tuple and derivative order. Require an end-to-end directional check. |
| F11 | V high | High P1 | Snow parameter flag off, ordering inconsistent, history not per cell, dL field mislabelled. Enable only after name mapping, initialization and interleaved-cell tests. |
| F12 | V high | High P1 | `physics/smoothers.f90:32–54` lacks the derivative gate. `physics/qpercolate_diff.f90:77–90` misses diagnostic free-store chain. Test c=1 below, at and above field capacity. |
| F13 | V high | High P1 | `physics/conserve_clamp.f90:273–289` applies a finite cap to unlimited water on fallback. Separate physical capacities from numerical safety limits. |
| F14 | P high | High P0 | `driver/sce_callback_context.f90:17–34` saves pointers to TARGET dummies. `driver/sce_driver.f90:24–26,81–98` passes non-TARGET dummies and uses the context after the setter returns. Ensure valid target lifetime through the callback or use owned context. Check optimized builds and sequential fits. |
| F15 | P medium | High P2 | `netcdf/domain_decomp.f90:34–45` and `driver/fuse_evaluate.f90:90–104,410–423` suggest local-only reductions. METRIC_VAL is assigned on rank zero. Verify global reduction, metric distribution and SCE rank behavior. |
| F16 | P medium | High P2 | `mizuRoute/network_routing.f90:59–83,93–125` depends on remapping, previous inflow and reach state. Verify no-remap population, depth conversion and full reset between trials against pinned source. |
| F17 | V high | Medium P2 | Section 5.6, possible out-of-range delay length after loop exhaustion. Bound retained length explicitly and return tail diagnostics. |
| F18 | P high | High P2 | `physics_orig/qpercolate.f90:29–32` permits negative deficit to a fractional power if unlimited L exceeds its scale. Add a compatibility test and decide the intended domain. |
| F19 | V, N high | High P1 | Section 6.3, projected toy updates add water. Keep the differentiation pattern and replace the projection in any transferred formulation. |
| F20 | A high | High P1 | Global structures and duplicated exclusions undermine isolation. Move resolved indices and parameter maps into the instance at the first active call boundary. |
| F21 | J high | Medium P3 | Section 5.5, changing the topographic family can alter baseflow and saturated area simultaneously. Retain gamma and version the optional alternative. |
| F22 | V high | Medium P1 | `netcdf/read_elevbands.f90:122` versus `physics/update_swe_diff.f90:194` allows inconsistent area tolerances. Reject bad bands before the trajectory and report actual sum. |
| F23 | P medium | Medium P2 | `driver/fuse_evaluate.f90:287–288,363–370` passes a common dt_sub through cells. `runtime/ode_int.f90:314` returns a prior step estimate. Check adaptive cell-order dependence and persist per-cell controller history if needed. |

The priorities permit a one-cell, non-network development path while spatial checks remain open. They do not authorize unverified distributed or gradient claims. For F14 the code-level lifetime concern warrants correction even if a particular compiler preserves the address in practice.

## 9. Verification strategy

### 9.1 Establish before refactoring

**Capture current behavior and expected physics separately.** The existing `test/scripts/lumped` and `test/scripts/distributed` material prepares data, and `test/scripts/plotting/plot_runoff.R` supports inspection. `netcdf/test_netcdf.f90:1–30` is an I/O test program. I did not find an executable regression matrix asserting hydrological behavior comparable to the four R checks. The refactor draft, section 5.3, gives a useful starting checklist. No native baseline was produced in this environment.

1. **B0, provenance and input.** Restore exact dependencies, record full build logs, compiler and library versions, flags, precision, rank count and input hashes. Validate the named TOML, constraints, decisions and zNumerix under `test/CAN_05BB001/lumped/settings/fuse_v2/`. Record actual selector, tuple, active arrays, defaults, transformations, observation mask, time bounds and missing data. Capture the currently observed mode before introducing an explicit default. An undefined mode cannot serve as a portable oracle.
2. **B1, untouched regression.** Run the supplied default case from 1987-01-02 to 2009-12-31 with evaluation from 1989-01-01 to 1999-01-31 as specified in `fuse_control_CAN_05BB001.toml:36–45`. Verify interpreted inclusivity against interval bounds. Save daily generated and routed runoff, SWE, independent stores, fluxes, final queue, metrics and numerical counters where exposed. Record unavailable quantities. Repeat at fixed parameters through def, idx, opt and a single SCE callback after accounting for precision.
3. **B2, minimal physical cases.** Run a zero-input recession, one rain pulse, threshold snowfall, rain on existing snow, a canopy pulse with subsequent PET, and near-full storage with heavy rain. Preserve failures as expected failures with IDs F02–F08. Do not bless violations as desired output. If selector control is unavailable, exercise the relevant routine in a future isolated harness first.
4. **B3, state and ordering.** Repeat identical parameters, then A/B/A in one process. Run whole-record and 1-, 7- and 31-interval chunks including a short final chunk. Interleave two independent cells and swap their order. Compare with separate one-cell runs. Include a masked cell and two distinct kernels. Test restart across active snow and nonempty queue.
5. **B4, prototype.** Run all four scripts from the R project root with pinned packages and a portable example path. Save every difference matrix, active branches and support lengths. Add the dry and wet targets from section 6.4. Convert printouts to CI assertions after measuring step-size dependence.

### 9.2 Verification matrix for each promoted option

| Scope | Independent stimulus or oracle | Required evidence |
|---|---|---|
| Process | Zero, field capacity, one-sided offsets, saturation, extreme storms, frozen and melting bands, positive and near-zero parameters | Finite values, dimensional checks, nonnegative physical outflows, bounded fractions, monotonicity where prescribed, total ET within available demand. |
| Local Jacobians | Centered perturbations of states, physical parameters and forcings. Independent dual-number kernels for representative powers, splits and snow. | Compare each column and random directions. Check expected structural zeros and values before and after derivative calls. |
| Assembly | Inject one unit into each transfer in isolation. Permute active row and parameter order. Exercise PERCFRAC and multiple support areas. | Internal value and tangent sums cancel in volume units. Independent finite differences of the complete tendency agree. |
| Nonlinear solution | Constant forcing, linear reservoir, coupled manufactured case in section 5.4, full-store infeasibility, zero projected direction, singular or near-singular matrix, forced retry | Scaled residual, accepted flux quadrature and state agree. Failed trials retain no committed change. Log convergence reason and active constraints. |
| Time accuracy | For $\dot x=P-kx$, compare to $x_0 e^{-kt}+P(1-e^{-kt})/k$ and discrete backward Euler $(x^-+hP)/(1+hk)$. Refine h by halves with identical integrated forcing. | First-order asymptotic error for Euler and second-order for Heun on smooth problems. Check flux integrals and sensitivities too. Report crossing and splitting errors separately. |
| Snow and canopy | Two bands above and below forcing elevation, 28–29 February, 1 March, year 2100, exactly PXTEMP and MBASE, depleted cap, dry canopy and vanishing PET | Band and catchment mass, rainfall plus snowfall, melt availability, inherited tangents, demand allocation and split versus simultaneous solution. |
| Routing | Impulse, constant inflow, long flush, delay near support change, direct and remapped inputs, two reaches | Unit mass after flush, kernel derivative sum zero, outlet volume plus remaining storage, agreement of direct convolution and rolling queue. For area $A$ in m², 1 mm/day gives $A/(1000\cdot86400)$ m³/s. |
| Observations | Offset and aggregated intervals, incomplete boundary coverage, missing and duplicate timestamps, constant or dry record, zero valid observations | Same mask and weights for value and derivative. Reject invalid objectives. Verify requested transforms and their derivatives with independent scores. |
| Trajectory | Perturb inputs from a fresh run, including all dependent capacities, initial stores, full spin-up, snow, routing and objective. Compare restart with continuous simulation. | Check early and late state and integrated flux tangents, discharge columns, scalar loss and time-aligned diagnostics. Frozen/adaptive schedules labelled separately. |
| Structures | Enumerate every tuple at setup, retain a reason for each refusal. Run one case per supported option and interaction pairs including architecture × percolation, lower architecture × surface law and snow × canopy. | No silent fallback or STOP in supported library evaluations. Unchanged cases match approved baselines. Distinct equations have declared expected changes. |
| Gradients in fitting | Synthetic identifiable subset, then noisy and real observations. Check physical, log, ordered and shared spatial parameters. Repeat starts and compare to SCE with matched objective and budget. | Descent in verified directions, objective recovery, parameter recovery only where identifiable, evaluation counts, runtime and held-out performance. Include a non-identifiable example. |
| Performance and portability | Debug gfortran with bounds, floating-point traps and backtrace, optimized gfortran and an independent compiler such as ifx. Serial, MPI and reordered cells. | Compare first divergence, compiler flags, peak memory, throughput, calls, factorizations, rejected steps and gradient/forward time ratio. Report medians and spread after warm-up, separate I/O. |

### 9.3 Quantitative acceptance protocol

- Scale each derivative comparison by a physical input and output scale. Record absolute and relative errors together. For a perturbation $h_j=\eta\max(|\theta_j|,s_j)$, sweep $\eta=10^{-2}$ through $10^{-7}$ in double precision. Use feasible one-sided perturbations at bounds. Do not compare across a branch change as if it were a smooth derivative. Log the side, support and solver path.
- Require a convergence region before roundoff or solver noise dominates. For random direction v test $ |L(\theta+\eta v)-L(\theta)-\eta\nabla L^T v| $ for quadratic decay at smooth points. Tighten the nonlinear solve and repeat. A disagreement that scales with residual tolerance divided by perturbation size is evidence of numerical noise. Test original and fixed schedules separately.
- For each store compute $r_i=\Delta x_i-\sum_j h_j f_{ij}$ on accepted intervals. Report maximum, sum of absolute values and signed cumulative error in mm and equivalent m³, plus a relative measure using a documented nonzero scale. Test the differentiated balance independently. For backward Euler the store defect is the residual if fluxes match. Sum tolerances and floating-point accumulation bounds for the system. Track every intentional correction separately.
- Use exact equality for IDs, masks, accepted data counts and prescribed branch decisions away from boundaries. Require reproducible same-build results under deterministic settings. Derive numerical tolerances per output from repeated runs, high-accuracy references and scaling. Freeze them with the baseline before reviewing a proposed change. The small reconstruction errors in sections 5 and 6 are useful targets, not universal pass thresholds.
- Benchmark warm evaluation and cold setup separately for one case, a multi-case batch and a long spin-up. Vary active parameter count and recording policy. Report model steps per second, bytes per live case, gradient evaluations per second, cumulative solver failures and time to a common objective. A faster run that silently drops trials fails the comparison.

## 10. Incremental implementation roadmap

Every stage should leave original-mode execution usable. Each change should record the equation or interface affected, whether a numerical difference is expected, the reference case and the first changed output. Keep new process hypotheses in separate reviews from solver or calibration changes.

| Stage and dependency | Scientific and technical work | Files or routines | Exit gate and main risk |
|---|---|---|---|
| 0 · Evidence, no dependency | Reproduce the archive, restore dependencies, capture B0–B4 and write the equation-to-source reference for current behavior. | `build/Makefile`, `test/CAN_05BB001`, four R tests, driver and time windows | Provenance and native baseline available or explicit expected failure for each unsupported case. Risk of silently accepting undefined selector behavior. |
| 1 · Forward correctness, after 0 | Explicit mode, early rejection, no-snow rainfall, threshold equality, canopy persistence, queue isolation and objective validity. Make separate changes. Restrict invalid adaptive combinations. | `model_numerix`, `getnumerix`, `physics_diff`, `update_swe`, `physics_orig`, `fuse_evaluate`, `q_overland`, `run_statistics`, SCE context | F01–F04, F07–F09 and callback lifetime covered by assertions. Preserve reference outputs outside affected options. Risk of conflating fixes with new physics. |
| 2 · Conservative two-store solve, after 1 | Pin the middle tuple, pass h explicitly, align flux and state, reject failed roots, resolve saturation and groundwater bounds. Record equation versions. | `implicit_solve`, `fix_ovshoot`, `conserve_clamp`, `smoothers`, `qsatexcess_diff`, `q_misscell_diff` | Interior reference, saturated storm, dry recession, rollback and refinement pass. Risk of a physically impossible root despite sound linear algebra. |
| 3 · First discrete tangent, after 2 | Resolve active indices and transfer signs. Differentiate capacity, effective inputs, ET, percolation, baseflow, topographic moment and initial state. Reuse final H for multiple right-hand sides. | `assign_stt`, `assign_par`, `bucketsize`, `mean_tipow`, `qbsaturatn`, `mod_derivs_diff`, `mstate_rhs_diff`, `work_types`, `implicit_solve` | All active columns through an unrouted trajectory verified. Check derivative-disabled parity. Risk of treating derived values as independent. |
| 4 · Coupled canopy, after 3 | Integrate the existing interception law into the residual and account for shared PET. Compare simultaneous and triangular solutions. | `update_interception`, `assign_stt`, state converters, ET routines, `mstate_rhs_diff` | Scalar reference, wet/dry carry, steep transition and derivative tests pass. Risk of inadvertently adopting prototype drainage or duplicate evaporation. |
| 5 · Snow and delay, after 3, combine with 4 | Enable band tangents with explicit maps and persistent history. Differentiate gamma probabilities and queue, handle retained tail. | `update_swe_diff`, `domain_types`, `alloc_scratch`, `qtimedelay`, `q_overland`, `fuse_evaluate` | Full target discharge derivatives including warm-up, restart, cell permutation and support boundaries pass. Risk of stale or misordered histories. |
| 6 · Evaluation and estimation, after 5 | Expose value, optional gradient and status without mandatory output. Apply observation operator and parameter transforms. Start with MSE then verified efficiency metrics. | `fuse_evaluate`, `run_statistics`, `metrics`, `parameter_transform`, `functn`, external optimizer adapter | Synthetic and catchment tests, independent directions, SCE comparison and memory benchmarks. Risk of precision loss, objective mismatch or equifinality. |
| 7 · Multiple hypotheses, after 6 | Promote one option at a time. Start with linear recession or interflow, then free-water percolation, split stores and parallel reservoirs. Version TOPMODEL alternatives independently. | `uniquemodl`, `selectmodl`, `assign_*`, both physics directories and tests | Capability matrix, order independence and held-out diagnostics updated per option. Risk of hidden restrictions or changed parameter meaning. |
| 8 · Spatial evaluation and coupling, after 6 for one structure, after 7 for mosaics | Add instance isolation, spatial parameter maps and contractions, MPI reductions, network and BMI adapters as required. | `domain_decomp`, `domain_types`, `setup_domain`, `mizuRoute/network_routing`, external adapters | Independent instances, feature/volume round-trip, rank invariance and transfer evaluation. Do not promise network gradients before a reference test. |

**Essential for a first release** are evidence, forward correctness, explicit support checks, one admissible structure, correct sensitivities through all scored components, and a reproducible estimation demonstration. Migrating every legacy routine, replacing all global storage, general-purpose graph execution, a reverse-mode solver, Weibull, a new canopy law, all five integrators and BMI are separable projects. Isolate the globals that affect the first path, then retire them as verified replacements become available.

## 11. Unresolved scientific and technical questions

| Decision | Proposed working position | Evidence needed to close |
|---|---|---|
| Which equations define the reference? | Freeze the left and middle columns of section 7 separately. Keep both an archive regression and a corrected reference. | Native manifests, named parameter vectors and approved deltas. |
| What should happen to excess infiltration at capacity? | Compare explicit conservative spill with endpoint-preserving smoothing. Keep the original ARNO curve as a scientific comparator. | Full b range, storm partition, near-bound Jacobians and hydrograph effects. |
| Which canopy water is intercepted? | Begin with the existing liquid supply after snow and remaining PET for soils. Decide whether snowmelt should bypass interception. | Process rationale and contrasting rain-on-snow cases. |
| What does an unlimited storage mean? | Treat C₂ as a recession scale for unlimpow_2. Exclude incompatible deficit laws pending review. | High-storage recession and domain tests for every pairing. |
| What derivative is offered at a switch? | Record the active branch, use branch-consistent derivatives away from ties and identify ambiguous events. | One-sided tests and optimization sensitivity to smoothing width. |
| Is the topographic tail physical or numerical? | Preserve the finite gamma sum initially. Investigate the cutoff and moment before choosing a replacement. | Quantile, moment, recession and saturation comparisons over allowable parameters. |
| What belongs to the objective and warm-up? | Fix observation intervals and mask before evaluating parameters. Differentiate warm-up and explicitly declare fixed versus inherited restart states. | Agreed transformation, training period, missing-data policy and gradient restart tests. |
| Which routing and spatial outputs are required? | Verify local gamma delay first. Treat network sensitivities as unsupported until the pinned implementation and reach histories are tested. | Volume and gradient tests at land, HRU and outlet scales, including multiple ranks. |

**Recommended first development task.** Establish the native original-mode fixture, explicit mode selection and an expected-failure test for a single no-snow precipitation pulse. This is small enough to review independently and establishes that the intended equations receive the intended forcing. Next use the two-store numerical target to verify the converged step before introducing another store.
