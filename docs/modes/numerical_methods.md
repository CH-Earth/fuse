# Numerical solution methods

The numerical solution methods define how the governing hydrologic model
equations are integrated through time. By separating the governing
equations from their numerical solution, FUSE allows the same model
structure and parameter set to be evaluated using different
time-stepping methods.

The original pathway uses the legacy numerics file, identified by the
`model.numerics_file` entry in the TOML control file. Differentiable
physics reads its solver controls directly from TOML instead.

The Bow River test case uses the numerics file

```text
test/CAN_05BB001/lumped/settings/fuse_v2/fuse_zNumerix.txt
```

The numerical methods implemented in FUSE were developed and evaluated
by

> Clark, M. P., & Kavetski, D. (2010). Ancient numerical daemons of
> conceptual hydrological modeling: 1. Fidelity and efficiency of time
> stepping schemes. *Water Resources Research*, 46, W10510.
> https://doi.org/10.1029/2009WR008894

This work demonstrated that numerical approximation errors can be
comparable to, or even exceed, model structural errors when
inappropriate time-stepping schemes are used. It also identified
practical numerical methods that provide a good balance between
computational efficiency and numerical reliability.

## Numerics file entries

The numerics file specifies

- the numerical time-stepping method;
- whether fixed or adaptive time stepping is used;
- the absolute and relative error tolerances for adaptive time
  stepping; and
- additional solver settings.

The available time-stepping methods are

| Option | Description |
|--------|-------------|
| Explicit Euler | First-order explicit Euler method. |
| Explicit Heun | Second-order explicit Heun method. |
| Implicit Euler | First-order implicit Euler method. |
| Implicit Heun | Second-order implicit Heun method. |
| Semi-implicit Euler | First-order semi-implicit Euler method. |

## Physics branches

The modern executable selects the physics independently of its CLI run mode
(`def`, `idx`, `opt`, `sce`). The historical FUSE v1 executable is unchanged.

```toml
[model]
physics_mode = "differentiable" # or "original" (default)
# other model settings ...
# numerics_file is required only for original physics

[differentiable_solver]
err_iter_func = 1.0e-12
err_iter_dx = 1.0e-12
max_timestep_minutes = 1440.0
```

The three optional solver controls shown are the defaults from the supplied
FUSE v2 fixture. They apply only to differentiable physics:

| Key | Meaning |
|-----|---------|
| `err_iter_func` | Positive threshold on half the squared implicit residual norm (mm²). |
| `err_iter_dx` | Positive scaled-update tolerance used in line search and the dry-store residual criterion; not a standalone acceptance criterion. |
| `max_timestep_minutes` | Positive upper limit on forcing interval length, in minutes; does not enable substeps. |

The physical lower bound of water-depth stores is now exactly zero.
The differentiable solver has no fractional storage-floor control; remove
`fracstate_min` from older `[differentiable_solver]` tables, even when
set to zero. A differentiable run with this obsolete key fails with a
migration diagnostic. Original physics continues to ignore the
differentiable controls and to use its unchanged numerics file.

At nearly empty stores, an absolute implicit residual alone can accept
a nonzero withdrawal with no change in storage. In addition to the
absolute residual threshold, implicit convergence requires a relative
residual for stores whose scale is below 1 mm
(the existing state-update normalization scale). For each such store,
the scale is max(abs(initial storage), abs(trial storage), abs(dt*RHS))
and the relative tolerance is min(sqrt(2*err_iter_func), err_iter_dx).
This does not introduce another solver control or a minimum storage.
The lower active set applies at the physical bound, not a positive
distance from it.

WB3b.3a declares an implicit root converged only when the residual of implicit Euler,
`r = S_new - S_old - dt*f(S_new)`, passes both criteria. The absolute
test is `0.5*sum(r**2) < err_iter_func`. This applies to the initial
guess and to every updated iterate, including the last allowed iteration.
A small update is not evidence of convergence. An unchanged iterate
with an unclosed residual, exhaustion of the iteration limit, or an
invalid numerical evaluation triggers non-convergence recovery. The
solver selects the best available finite RHS evaluation and its matching
fluxes, forms the endpoint S_old + dt*f(S_best), and applies the existing
mass-conserving clamp to correct storage/fluxes if necessary. This
advances the interval but is not an implicit root: NUMSUB_ACCEPT=1,
NUMSUB_NOCONV=1 and a warning reports the cause, iteration count and
clamp status. The fallback is not differentiated by the implicit-root
formula. The derivative workspace is restored to its incoming values,
not populated with a Jacobian from an unrelated failed trial. Invalid
initial inputs or the absence of a usable finite fallback remain
explicit errors; no water or fluxes are fabricated. Trial projection
and the existing full-system Newton direction and line search are retained.

Values must be finite. The current solver advances one full forcing
interval with implicit Euler or the conservative fallback, the existing Newton/line-search algorithm
and a fixed 100-iteration limit. The original numerical integrator,
adaptive stepping, Jacobian-recomputation flags and legacy iteration
limit do not configure this solver. No SUNDIALS integration is included.

**Migration:** Remove the optional nineteenth physics selector from the old
numerics file. Put `physics_mode = "differentiable"` in the TOML `[model]`
table instead of the old selector value 1 (0 or omission maps to
`physics_mode = "original"`). The original 18-record reader does not
interpret trailing records and no longer selects the pathway; omission
of the TOML selector always means original. For differentiable runs copy
any customized old records 9, 10 and 18 into the three named keys
above, respectively; the default example needs no overrides. The legacy
`numerics_file` may remain as a path when switching between pathways, or
be omitted entirely for differentiable runs. It is not opened by the
differentiable pathway, even if present. Original physics still requires
the legacy file and uses its original controls, not this solver table.

The existing NetCDF scalar parameter inventory is retained. Original
numerical metadata is unchanged. Differentiable output reports the actual
TOML values, `FSTATE_MIN = 0` (the physical lower bound), fixed implicit Euler code 2, fixed-step code 0 and iteration
limit 100; unused original numerical settings are reported as the
existing missing sentinel (-9999), not as fictitious legacy controls.
`MAX_TSTEP` remains expressed in days. As before, the output global
attribute `physics_mode` records the selected pathway.

## Fixed and adaptive time stepping

In **fuse_v1**, each numerical method may be used with either fixed or
adaptive time stepping.

With **fixed time stepping**, the governing equations are integrated
using a prescribed step size throughout the simulation. Numerical
accuracy therefore depends on whether the selected time step is
appropriate for the model structure, parameter values, forcing data,
and evolving model states.

With **adaptive time stepping**, FUSE automatically subdivides the model
time step to satisfy specified absolute and relative error tolerances.
Substeps that exceed the prescribed error tolerances are repeated using
a smaller step size, while the step size is increased when the
estimated numerical error is sufficiently small.

Adaptive time stepping generally provides more consistent numerical
accuracy than selecting a uniformly small fixed time step.

## Solution constraints

Hydrologic state variables are subject to physical constraints. For
example, water storage cannot be negative and may be bounded by a
maximum storage capacity. FUSE checks the feasibility of the numerical
solution and applies constraint handling where required.

## Guidance

Clark and Kavetski (2010) showed that fixed-step explicit methods can
produce large and uncontrolled numerical errors over substantial regions
of the FUSE parameter space. Among the methods evaluated, the
fixed-step **Implicit Euler** method and the **adaptive Explicit Heun**
method provided the best overall balance between numerical fidelity and
computational efficiency for most hydrologic applications.

The original pathway retains these methods and controls in the numerics
file. The differentiable pathway uses the fixed implicit Euler solver
and only the TOML controls described above.
