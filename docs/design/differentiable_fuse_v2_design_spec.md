# Differentiable FUSE v2 — Design specification

**Revision:** 0.1 · 26 December 2026  
**Status:** Working specification for review; not a description of completed implementation.  
**Purpose:** Provide a durable reference for incremental development, technical reviews, scientific documentation, and future design decisions.

## 1. Scientific objective

Develop a differentiable, modular hydrological modeling framework that retains FUSE's ability to construct and compare alternative process representations while making it possible to estimate model parameters efficiently using derivatives of model simulations.

The unit of scientific innovation is a **process representation**, not necessarily an entire hydrological model. Alternative process equations should be interchangeable where physically compatible, without duplicating the time integrator, driver, input/output, calibration machinery, or other process equations.

The framework should support three distinct kinds of experiments:

1. **Structural diagnosis:** determine how alternative process representations and storage architectures influence simulated states, fluxes, hydrographs, and hydrological signatures.
2. **Parameter estimation:** compute sensitivities of the model trajectory and streamflow to physical parameters, including parameters estimated using machine learning, while preserving physically admissible model behavior.
3. **Large-domain prediction:** compare common model structures, spatially varying structural choices (mosaics), and combinations of member simulations under consistent data, parameter estimation, and evaluation protocols.

The immediate goal is a numerically robust, fully differentiable model structure implemented in Fortran. Generalizing to multiple structures and external coupling should build on that foundation rather than delay it.

## 2. Design lineage and scientific constraints

| Source | Central design implication |
|---|---|
| Clark et al. (2008), sections 3–5 and Appendix A | Retain alternative state architectures and constitutive flux equations; separate the process formulation from the numerical solution of the coupled conservation equations; exclude incompatible combinations. The original paper used 79 structures, not a claim that v2 must immediately reproduce every one. |
| Ogden et al. (2026), especially sections 2.3–2.4 | Design for interoperability using minimally invasive adapters, explicit variable and grid metadata, and a common description of hydrological features. Distinguish internal process-level modularity from model-level exchange through BMI 2.0. |
| Thébault et al. (2026), sections 2.5, 4 and 5 | Maintain comparable alternative model structures and support single-model, mosaic, and combination experiments. Assess sampling uncertainty, hydrological behavior, transferability and computational cost; do not assume that a more complicated multi-model scheme improves predictive skill. |

Thébault et al. compare 78 lumped FUSE structures in 544 CAMELS catchments. Their results support evaluating carefully selected individual structures alongside spatial mosaics and ensembles; performance equivalence in aggregate metrics does not establish equivalence in process representation. This motivates diagnostics beyond streamflow score and the separation of model formulation from model selection and combination.

The specifications below build on the earlier project discussion: small reviewable changes, a mathematical LaTeX specification, canopy storage in the common solver, analytical flux and state/parameter Jacobians, a proposed Weibull replacement for the TOPMODEL gamma distribution, smoother transitions, and forward parameter sensitivities. Proposed interfaces and detailed design choices must still be confirmed against the repository.

## 3. Requirements and architectural principles

| ID | Requirement |
|---|---|
| R01 | Keep the Fortran modeling core and maintain the existing workflow unless an intentional breaking change is approved. |
| R02 | Define model structures independently of parameter values, time integration, and parameter estimation. |
| R03 | Express each process as constitutive flux equations with documented inputs, outputs, assumptions, units, and parameter domains. |
| R04 | Assemble conservation equations and their derivatives from the same flux evaluations and state topology. |
| R05 | Compute analytical state and parameter partial derivatives of supported differentiable processes. |
| R06 | Integrate coupled stores consistently; derive trajectory sensitivities from the implemented discrete integration scheme. |
| R07 | Maintain exact accounting of internal transfers and report mass balance errors, numerical failures, and any intentional non-smooth behavior. |
| R08 | Allow forward-only execution without the cost of unnecessary sensitivity propagation; Newton still receives the state Jacobian where needed. |
| R09 | Keep model initialization, forcing preparation, output, objective functions, and optimizers outside constituent process equations. |
| R10 | Identify invalid process combinations and unsupported derivative paths at configuration time; never silently substitute a different formulation. |
| R11 | Provide reproducible comparisons across structures, basins, calibration periods, and parameter-estimation methods. |
| R12 | Work in small, testable changes with explicit documentation of scientific versus implementation changes. |

## 4. Proposed software architecture

The following are conceptual layers, not proposed exact module or file names.

    External workflows: calibration, ML parameter mapping, evaluation
                               |
                    Model evaluation interface
                               |
       Configuration + domain metadata + model structure registry
                               |
                    Model trajectory driver
             /                 |                  \
    Forcing preparation    Coupled solver      Routing / outputs
                               |
                   State and flux assembly
                               |
              Constitutive process formulations
                  (q, dq/dx, dq/dtheta)

- **Configuration/registry:** resolve model decisions, compatible store architecture, active states, fluxes, parameters and output metadata; construct numerical indices once.
- **Domain and run data:** distinguish static domain information, forcing, parameters, evolving state, routing history, diagnostics, and scratch workspace. Avoid accidental shared mutable state between model instances.
- **Physics:** process calculations depend explicitly on relevant states, forcing, parameters and geometry. Do not read files, advance time, or invoke calibration within a constitutive routine.
- **Assembly:** construct state tendencies, flux accounting and analytical Jacobians according to the selected structure.
- **Solver:** own time integration, nonlinear convergence and the propagation of state sensitivities; do not embed specific flux parameterizations in the solver.
- **Driver:** initialize states and forcing, advance model time, manage restarts, route discharge, collect outputs and report errors.
- **External adapters:** expose standalone execution, numerical parameter evaluation, and ultimately model coupling through thin, documented interfaces.

Existing concepts such as the domain derived types, differentiable work arrays, and separate legacy/differentiable paths are intended migration starting points; actual names, dependencies, and current coverage must be checked in the source tree before refactoring.

## 5. Mathematical specification

### 5.1 States and fluxes

Let x be the vector of active water storages, theta the physical model parameters, u(t) the meteorological and external inputs, and q(x, theta, u, t) the vector of process flux rates.

For a fixed storage architecture:

    dx/dt = f(x, theta, u, t) = A q(x, theta, u, t)

Here A is a signed incidence/assembly matrix. Each ordinary internal transfer contributes negatively to its donor and positively to its recipient. Boundary inputs and outputs have only the appropriate receiving or donating store. All terms in an equation must be expressed on a consistent reference area and in consistent units. If area or geometry depends on parameters, account for those dependencies explicitly rather than assuming a constant A.

For a store per unit catchment area, a convenient unit convention is mm for storage and mm/time for flux. For snow elevation bands, HRUs and channel reaches, use explicit area/volume conversions and aggregation metadata. The convention should follow existing code where feasible and be documented, not silently changed.

For a fixed A:

    Jx     = df/dx     = A (dq/dx)
    Jtheta = df/dtheta = A (dq/dtheta)

If the structure, area conversion, or assembly coefficients depend continuously on a variable, differentiate those terms as well. Discrete structure choices are not differentiable physical parameters.

### 5.2 Constitutive-process contract

A process option provides:
- identifiers and description of the represented mechanism;
- required and produced states/fluxes; forcing and parameters;
- physical bounds, units and reference areas;
- the flux value(s), and analytical partial derivatives with respect to the active states and physical parameters;
- limiting behavior at dry, saturated, freezing, or other transition conditions;
- compatibility requirements, including whether gradients are supported.

Fortran subroutines may write into preallocated arrays or use typed arguments; the exact API is open. Prefer one implementation of each constitutive calculation, sharing intermediate calculations between fluxes and derivatives so the forward and derivative paths cannot drift apart. Avoid unnecessary global dense Jacobians for individual flux functions.

### 5.3 Conservation and physical bounds

Document the water balance for every store and for the whole land/routing system:

    balance residual = delta(total water storage)
                       - integrated(external water inputs - external water outputs)

Include canopy, snow, soil, groundwater and routing storage wherever those components lie inside the chosen control volume. Account separately for inter-basin transfers, river inflows/outflows and abstractions if applicable. Internal fluxes cancel in the system balance. Report tolerances in physical units and relative to input/storage scale.

Achieve admissible nonnegative stores and physically meaningful fluxes through a consistent constitutive/numerical formulation. Do not silently clip states after a solver step, since this may create or destroy water and produce a derivative that does not represent the implemented model. Where a conservative limiter or projection is unavoidable, define its mass redistribution and derivative convention.

### 5.4 Implicit solution and discrete sensitivities

Write the implemented step as a residual R(x_n, x_{n-1}, theta, u_n, dt) = 0. For backward Euler as an illustrative starting point:

    R = x_n - x_{n-1} - dt f(x_n, theta, u_n)
    dR/dx_n = I - dt Jx_n

Solve the nonlinear residual to an explicitly specified tolerance. The actual existing integrator must be audited before choosing whether backward Euler or another scheme is the production method; legacy FUSE uses adaptive implicit integration.

Define S_n = dx_n/dtheta. Differentiating the discrete residual yields, for backward Euler:

    (I - dt Jx_n) S_n = S_{n-1} + dt Jtheta_n

This assumes forcing and dt are fixed with respect to theta. Include derivatives of parameter-dependent forcing, initialization, time-step choices or other terms when relevant. Reuse the converged Newton matrix factorization for the sensitivity right-hand sides when the matrix matches the converged residual Jacobian. The general form is:

    R_xnew S_n = -R_xold S_{n-1} - R_theta

Track sensitivities through accepted substeps and any split operations, not rejected trials. If adaptive step sizes or event times are treated as fixed on a recorded trajectory, label that derivative convention and test away from step-selection boundaries. Do not claim unrestricted smoothness if numerical branch decisions change.

Derivatives of integrated flux totals and diagnostic outputs must follow the actual quadrature and output definitions. A gradient calculated from a continuous ODE sensitivity alone is not a sufficient check of the implemented discrete objective.

## 6. Planned process development

The list is ordered for incremental implementation and is not a verified inventory of the current code.

### 6.1 Mathematical baseline

Prepare a standalone LaTeX technical description of the existing differentiable FUSE formulation. For each state and flux, record the equation, units, active options, parameter transformations, analytical derivatives and the relevant code routine. Distinguish exactly implemented equations from planned replacements. Include solver, forcing preprocessing, runoff routing, and conservation conventions.

### 6.2 Canopy integration

Bring canopy storage into the common coupled conservation system for the initial supported structure, rather than maintaining an untracked sequential update. Document atmospheric water input, throughfall/drainage, interception evaporation and exchange with snow/soil; define how canopy capacity depends on parameters and how the atmospheric evaporation demand is shared. Establish dry and full canopy limits and conservation. Verify all flux and state derivatives, including interactions with the soil and snow inputs. Keep forcing partitioning and canopy physics unambiguous to avoid double counting.

### 6.3 Analytical state and parameter Jacobians

Develop and verify derivatives process by process. Account for indirect dependencies through shared variables and parameter-dependent capacity/shape transformations, not just explicit parameters of an equation. Assemble and test the global Jacobians. Sensitivities should initially target the active physical parameters of a single valid structure; add further structures only once the end-to-end tests pass.

### 6.4 TOPMODEL distribution: gamma to Weibull

Evaluate the proposed Weibull replacement for the gamma distribution in the TOPMODEL saturated-area relationship, distinct from the gamma unit-hydrograph routing of Clark et al. (2008). Document the original variable, support, parameterization and limiting behavior before changing the equation.

A Weibull CDF has the form F(z) = 1 - exp(-(z/lambda)^k) for z >= 0, lambda > 0, k > 0. This is a candidate distribution, not yet the specified saturation equation. Derive the actual mapping from storage deficit/topographic index to saturated fraction, its parameter derivatives, and stable evaluation at the limits. Determine whether mean/shape or equivalent physical interpretation should be preserved when comparing parameterizations. Test against the original relationship on dry-to-wet states and assess scientific effects separately from gradient convenience. Treat this as a new process option unless an explicit migration decision is made.

### 6.5 Smooth transitions

Audit max/min, conditional branches, capacity thresholds, power laws near zero, melt limitations and other non-smooth operations. For each proposed smoothing, specify formula, transition width and units, derivatives, limiting behavior, and the effect on conservation. Use smooth approximations only where they retain physical meaning; do not smooth discrete model selection, calendar switches or physically relevant boundaries merely to obtain a derivative. Where an exact non-smooth law is retained, document its derivative convention and limitations. Evaluate smoothing-width sensitivity.

### 6.6 Snow and routing

Audit the existing differentiable snow/elevation-band implementation, including precipitation partitioning, temperature-index melt, area weighting, melt limitation, and inherited sensitivities. Retain a consistent interface with the land solver and include snow mass balance. Decide explicitly whether snow is inside a coupled implicit solve or is a separately updated component with a fully differentiated exchange.

Runoff delay and river-network routing must propagate both discharge and its parameter sensitivities where included in an objective. Distinguish within-catchment delay from network routing; do not route the same water twice. Document routing memory and initial conditions. A proposed longer-term approach is for FUSE to own differentiable channel states and constitutive laws, with an optional mizuRoute topology adapter rather than dependence on an opaque routing solver. Confirm the existing implementation before adopting that design.

## 7. Parameter estimation and model evaluation

Expose an evaluation mapping from a model specification and physical parameters to simulated states, fluxes and streamflow, optionally returning their derivatives or a contracted objective gradient.

    model(specification, theta, forcing, initial_state)
        -> trajectory, diagnostics, status
        -> optional trajectory sensitivities

For a scalar loss L and an unconstrained or ML-produced parameter vector z, make the chain rule explicit:

    dL/dz = (dL/dtheta) (dtheta/dz)

The second factor includes any parameter transformation, bounds or learned mapping. The first includes sensitivities of all modeled outputs entering L, and any explicit parameter dependence. For time-dependent parameter inputs, preserve the correct time-indexed dependencies. Document restart/warm-up state sensitivity policy, observation masks, temporal aggregation, and regularization. Treat objective definitions and optimizer selection as distinct from the model physics.

Forward-mode sensitivities are the proposed initial approach because the local model state and number of active physical parameters are relatively small and Newton factorization can be reused. For large parameter fields or ML weights, avoid forming globally dense Jacobians; use appropriate local sensitivities and chain-rule products. Reverse or adjoint methods are possible later extensions, not required for the first milestone.

## 8. Structural experimentation and large-domain interoperability

- Maintain a stable structure identifier and decision/parameter manifest. Enumerate only valid model configurations; record why a combination is prohibited.
- Keep model decisions fixed during an individual differentiable model evaluation. Compare alternative decisions across evaluations.
- Ensure equivalent forcing, observations, period definitions, solver tolerances and evaluation protocols when comparing model structures.
- Support one selected structure applied everywhere and a catchment-specific choice; train or select using calibration data only before independent temporal or spatial validation.
- For output combinations, preserve member-level outputs and identify static versus time-varying weights. When interpreting weights as a convex mixture, enforce nonnegative weights summing to one. Averaging independently conservative model outputs is not equivalent to a coupled conservative process model; time-varying weights also complicate storage balance interpretations.
- Do not introduce process-level interpolation or learned gates in the initial development. A future differentiable process mixture would require compatible states, a conserved flux assembly, and derivative and identifiability analysis; distinct from output averaging or discrete mosaics.
- Evaluate high and low flows, temporal behavior, water balance and internal hydrological signatures, along with uncertainty in score estimates, transferability to ungauged basins, and computational cost.

An eventual BMI 2.0 adapter should support initialization, update/update-until, finalization, time/grid/variable metadata and standardized variable exchange. Associate external catchment/reach IDs and geometry with hydrofabric features through an explicit mapping. Keep the adapter separate from the coupled internal solver; BMI alone is not a gradient or implicit-coupling API. A derivative-aware external coupling contract, if required, will need additional design.

## 9. Verification and acceptance criteria

Every change should be accompanied by focused tests and, if the model equations change, an explanation of expected scientific differences.

| Test | Acceptance evidence |
|---|---|
| Constitutive unit tests | Evaluate representative and limiting states with known flux values, physical bounds, conservation, and finite outputs. |
| Local derivative tests | Compare analytical partials with centered finite differences across physically admissible perturbations; use several step sizes and scaled absolute/relative tolerances. Use appropriate directional or one-sided checks at bounds. |
| Assembly tests | Internal transfers cancel; active-state ordering and parameter mapping are correct; assembled Jacobians agree with independent perturbations of the tendencies. |
| Solver tests | Nonlinear residual meets declared tolerances; timestep refinement demonstrates expected behavior against a trusted high-resolution or analytic solution; dry/full states remain admissible. |
| Trajectory sensitivity tests | Recompute complete trajectories under parameter perturbations, including initial conditions, forcing, snow, routing, and warm-up. Compare state, flux, discharge and objective derivatives. Test changes in numerical branches explicitly. |
| Mass-balance tests | Close each store and system balance for wet/dry, snowmelt, saturation, long-duration, and routing cases. Report absolute/relative residuals rather than only a pass/fail flag. |
| Regression tests | Reproduce unchanged legacy results within documented numerical tolerances; isolate intended changes in physics versus solver, smoothing or precision. |
| Structure tests | Validate compatible decisions; fail clearly for incompatible or gradient-unsupported choices. Confirm derivative-disabled runs reproduce forward predictions while avoiding extra sensitivity work. |
| Calibration and domain tests | Demonstrate stable gradient-based estimation on a synthetic problem, then selected real catchments; compare with established non-gradient baseline and test reproducibility. |
| Coupling/restart tests (when supported) | Check state and routing history round-trip, time/unit conversions, exchanged water balance, gradient continuation where claimed, and independent simultaneous model instances. |

Set quantitative tolerances after baseline measurements, using double precision and physically scaled errors; do not prescribe universal numerical thresholds without evidence. Record compiler/version, flags, source revision, inputs, structure decisions, parameters, solver controls and evaluation periods.

## 10. Incremental development roadmap

| Stage | Deliverable | Gate |
|---|---|---|
| 0 — Baseline audit | Map source modules, active model decisions, equations and tests; save reproducible baseline cases. | Existing behavior and known gaps recorded. |
| 1 — Mathematical reference | LaTeX descriptions of current equations and derivatives for the first target structure. | Traceability between documented equations and code. |
| 2 — Coupled canopy | Canopy conservation equation and fluxes integrated with the selected solver. | Water balance, physically appropriate limits, regression explanation. |
| 3 — Process derivatives | Analytical flux Jacobians and a common state/parameter assembly path. | Local and assembled numerical derivative tests pass. |
| 4 — Smoothness and TOPMODEL alternative | Individually reviewed smooth-law changes and optional Weibull parameterization. | Conservation, limiting behavior, stable gradients and comparison to legacy law. |
| 5 — Discrete sensitivities | Forward propagation through the coupled solver and all active components for one complete structure. | End-to-end discharge and objective gradients agree with verified perturbations. |
| 6 — Parameter estimation | Derivative-enabled evaluation interface and controlled calibration tests. | Repeatable synthetic recovery and real-case evaluation. |
| 7 — Structural expansion | Extend differentiated options one at a time, through the same assembly and solver. | Compatibility and regression matrix maintained. |
| 8 — Large-domain/coupling | Multi-case experiments, structural comparison and adapter interfaces as justified. | Reproducibility, transferability and performance benchmarks; defined coupling scope. |

Stages may be rearranged to reflect dependencies discovered in the repository. No large refactor should bundle changed process equations, changed solver behavior, and changed parameter-estimation logic without independent verification.

## 11. Decisions to resolve before implementation

1. Which current combination of FUSE decisions will be the initial fully differentiable reference structure? Which baseline forcing, parameter and observation files will serve as reproducible tests?
2. What is the current differentiable solver algorithm and adaptive-time behavior? Which discrete residual and flux quadrature are authoritative?
3. Which canopy flux equations and evaporation-demand allocation should be retained or introduced? Do snow and canopy need simultaneous coupling?
4. How exactly is the original TOPMODEL gamma relationship parameterized in the current source? Which Weibull parameterization preserves a clear interpretation?
5. Which non-smooth processes warrant smoothing, and what error in the physical relationship is acceptable?
6. Which analytical derivatives already exist and have been verified? Which model decisions lack coverage? Are there parameter-dependent forcing and initialization paths?
7. Which parameter and output conventions, routing methods, domain abstractions and workflow interfaces must remain backward compatible?
8. When should external BMI, mizuRoute topology integration and spatially varying structural decisions enter the development plan?

Track each accepted decision with date, motivation, alternatives considered, consequences, tests, and source revision. Until accepted, the detailed interface contracts, candidate formulas and roadmap gates in this document are proposals, not commitments.

## 12. References

- Clark, M. P., Slater, A. G., Rupp, D. E., Woods, R. A., Vrugt, J. A., Gupta, H. V., Wagener, T., and Hay, L. E. (2008). Framework for Understanding Structural Errors (FUSE): A modular framework to diagnose differences between hydrological models. *Water Resources Research*, 44, W00B02. https://doi.org/10.1029/2007WR006735
- Ogden, F. L., et al. (2026). The NextGen Water Resources Modeling Framework: Community Innovation at the Intersection of Hydrologic, Data and Computer Sciences. *JAWRA Journal of the American Water Resources Association*, 62, e70089. https://doi.org/10.1111/1752-1688.70089
- Thébault, C., et al. (2026). Comparing multi-model mosaic and multi-model combination methods to simulate streamflow across the contiguous USA. *Hydrology and Earth System Sciences*, 30, 3945–3977. https://doi.org/10.5194/hess-30-3945-2026

All three articles were supplied as sources in the Differentiable FUSE v2 project. This document combines their scientific and architectural motivations with previously discussed project development priorities; it is not a reconstruction of the current repository or an assertion that the proposed capabilities are implemented.
