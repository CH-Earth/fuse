# WB3b.1 | Physical admissibility of the FUSE constitutive equations

**Read-only audit • 27 December 2026 • feature/century-preprocessing • WB3a, reported HEAD ef0f1a1**

## Decision

Retain the existing linear recession laws. The WB3a dry-down has a positive, conservative backward Euler solution for every finite positive step. The full-step storage floor destroys that property. Removing the floor alone would still leave two independent problems. Some finite stores can receive net inflow at capacity, and some solver evaluations leave the domain where the equations are defined.

Prioritize three separate changes. First specify the admissible domain of each structure and correct runoff and overflow endpoints. Then make the numerical methods respect those domains and require a converged balance. Finally remove positive storage floors and switch the regression criteria to strict conservation. Keep the original WB3a experiment as a control throughout.

**Evidence.** I used the staged archive labelled d076d986 and the supplied fuse_since_staging.diff (91 files). The patch applied to a scratch copy. The archive has no Git history to independently certify HEAD. File references below are relative to src/ unless prefixed by test/. Findings are from source inspection and independent scalar calculations. There was no native Fortran or R execution, no new Century experiment and no modification of production files. The reported 3.67 mm maximum gain over 23 years comes from test/regression/README.md, lines 512 onward. Its attribution across all runs remains to be tested.

**Coverage.** Both soil flux graphs, snow and canopy supply, and hillslope routing at the land boundary are included. External river routing, deprecated implementations and optimization algorithms are outside this audit. Equations describe forward values. Derivative findings concern state Jacobians at physical boundaries. Parameter sensitivities require separate verification.

## 1. What a solver must be able to assume

For water-equivalent depth $x_i$ in mm and rates in mm/day, use a common incidence matrix $A$ with opposing signs for each internal transfer. With forcing $u$ and parameters $\theta$,

$$
\dot x=f(x,u,\theta)=Aq(x,u,\theta),\qquad
f_i|_{x_i=0}\ge0,\qquad f_i|_{x_i=C_i}\le0.
$$

Apply the last condition only to a finite physical capacity. Test each face with **all other stores allowed to vary**, including simultaneous boundary contacts. For a regular, uniquely solvable ODE these inward or tangent directions preserve the box. If a derivative is singular, separately examine existence, uniqueness and the numerical derivative. Demand finite evaluations, nonnegative one-way rates, fractions in $[0,1]$ and an explicit source for each flux. At an empty store, incoming water can pass straight through. The necessary balance is total outgoing rate no larger than total incoming rate. A withdrawal supplied only by existing storage must vanish.

For an accepted interval of length $h$, require

$$
r_i=x_i^+-x_i^- - \sum_j A_{ij}V_j,\qquad V_j=\int_t^{t+h}q_j\,dt.
$$

Use the solver's actual accepted quadrature for $V$. Check each $r_i$ and their sum. Individual residuals expose compensating errors. An inward continuous tendency alone gives no step-size guarantee for explicit methods. For example, $\dot S=-kS$ yields $S^+=(1-hk)S^-$ under forward Euler, negative for $hk>1$ and positive initial storage.

### Which options are active?

- Original physics uses physics_orig/mod_derivs.f90 and mstate_eqn.f90. The seven process calls feed a common assembly. util/selectmodl.f90:167–175 excludes total-water percolation with split upper stores and excludes two upper tension stores paired with parallel lower stores. Retain those checks for every configuration entry path.
- driver/setup_model_definition.f90:157–184 admits differentiable **onestate_1 + unlimpow_2 + arno_x_vic + perc_w2sat + sequential + intflwnone + no_intrcep + multiplc_e**. Snow is optional. Other formulas in physics/*_diff.f90 describe potential extensions. Several stop on a derivative request. Keep them disabled until both values and derivatives pass.
- **Correction to the preliminary assessment.** The exponential groundwater branch exists in the equations, but prelim/uniquemodl.f90:55–61 lists four lower structures and share/model_defnames.f90 omits the exponential string mapping. Treat topmdexp_2 as dormant. The active power-law TOPMODEL store is nonnegative.

### Storage coordinates and capacity

From prelim/bucketsize.f90:19–30 and util/xtry_2_str.f90:50–77, write $C_1,C_2$ for MAXWATR_1 and MAXWATR_2. For $t=$ FRACTEN, $C_{Ti}=tC_i$ and $C_{Fi}=(1-t)C_i$. FRCHZNE splits $C_{T1}$ in proportions $r,1-r$ and FPRIMQB splits $C_{F2}$ in proportions $p,1-p$. Require finite positive active denominators. Any zero-size component needs an explicit reduced architecture.

| Option | Independent coordinates | Domain and diagnostic reconstruction |
|---|---|---|
| onestate_1 | $U$ | $0\le U\le C_1$, $T=\min(U,C_{T1})$, $F=[U-C_{T1}]_+$ |
| tension1_1 | $T,F$ | Each bounded by its capacity, $U=T+F$ |
| tension2_1 | $T_a,T_b,F$ | Each bounded, $T=T_a+T_b$, $U=T+F$ |
| tens2pll_2 | $L,G_a,G_b$ | Each bounded, $W=L+G_a+G_b$ |
| fixedsiz_2 | $W$ | $0\le W\le C_2$, $L=\min(W,C_{T2})$ |
| unlimfrc_2, unlimpow_2 | $W$ | $W\ge0$, no physical upper limit. $C_2$ scales the fluxes |
| topmdexp_2, dormant | $W$ | Signed reference coordinate in the source. Resolve datum and balance before enabling |

Here $[z]_+=\max(0,z)$. Count each independent store once. Never add diagnostic totals to their constituents. A field-capacity threshold in a one-store model is internal to the domain.

## 2. Governing equations and internal fluxes

Use $P$ for water reaching the soil, $a$ for saturated fraction, $Q_s=Pa$, and $I=P-Q_s$. Write $E$ for evaporation, $D$ for percolation, $J$ for interflow, $B$ for baseflow and $O$ for overflow. $R,H,K$ transfer recharge to excess, upper tension to free, and lower tension to free water. Inactive terms are zero.

The active branches of physics_orig/mstate_eqn.f90 and physics/mstate_rhs_diff.f90 implement the following alternatives.

**Upper zone**

$$
\begin{aligned}
\text{one store}\quad &\dot U=I-E_1-D-J-O_1,\\
\text{two stores}\quad &\dot T=I-E_1-H,\quad \dot F=H-D-J-O_1,\\
\text{three stores}\quad &\dot T_a=I-E_a-R,\quad \dot T_b=R-E_b-H,\quad
\dot F=H-D-J-O_1 .
\end{aligned}
$$

**Lower zone** with $\rho=$ PERCFRAC and $j\in\{a,b\}$

$$
\begin{aligned}
\text{single}\quad &\dot W=D-E_2-B-O_2,\\
\text{parallel}\quad &\dot L=(1-\rho)D-E_2-K,\\
&\dot G_j=(\rho D+K)/2-B_j-O_j .
\end{aligned}
$$

The arithmetic sends $\rho$ directly to free water, despite the example constraint file describing the tension fraction. Correct the documentation and preserve the existing parameter meaning. Require $0\le\rho\le1$. FPRIMQB partitions capacities. The inflow splits equally.

Summation gives $\dot U+\dot W=P-Q_s-E_1-E_2-J-B-O_1-O_2$. All internal transfers cancel. This identity holds even with a negative runoff fraction or an overfull reservoir. Test admissibility and balance separately.

## 3. Runoff generation

Sources are physics_orig/qsatexcess.f90:34–67, physics/qsatexcess_diff.f90:74–150, physics/smoothers.f90 and prelim/mean_tipow.f90:38–67.

### 3.1 ARNO / VIC

For $z=U/C_1$, $b=$ AXV_BEXP $>0$, original physics uses

$$
a_o=1-(1-\min(z,1))^b,\qquad
\frac{da_o}{dU}=\frac b{C_1}(1-z)^{b-1}\quad(0<z<1).
$$

This gives $a_o(0)=0$, $a_o(1)=1$. A full single upper store receives no infiltration. The slope at saturation diverges for $0<b<1$. For split stores a full tension store can coexist with $U<C_1$, so the transfer law still matters.

Differentiable physics uses

$$
s_m(v)=\tfrac12(v+\sqrt{v^2+m}),\quad
s'_m(v)=\tfrac12(1+v/\sqrt{v^2+m}),\quad
a_d=1-s_m(1-z)^b,\quad m=10^{-4}.
$$

Its interior derivative is $b\,s_m(1-z)^{b-1}s'_m(1-z)/C_1$. The value fails at both ends. $s_m(1)>1$ makes dry runoff negative. At saturation $1-a_d=0.005^b$ and physics/q_misscell_diff.f90 disables upper overflow for this pairing.

| $b$ | $a_d(0)$ | Fraction admitted at capacity | Inflow at capacity for $P=10$ mm/day |
|---:|---:|---:|---:|
| 0.001 | −2.49991e−8 | 0.994716 | 9.94716 |
| 0.25 | −6.24979e−6 | 0.265915 | 2.65915 |
| 2.127 | −5.31744e−5 | 0.0000127558 | 0.000127558 |

**Counterexample with no admissible backward Euler root.** Start at $U^-=C_1$, with $P=10$, zero PET, $b=0.25$ and PERCRTE $=0.1$ mm/day. Over the entire feasible interval, $I\ge2.65915$ and $D\le0.1$. Both $J$ and $O_1$ vanish. Thus $\dot U\ge2.55914$ mm/day. For every $h>0$, $U-C_1-h\dot U<0$ everywhere in the box. Smaller steps cannot fix this. These choices are compatible with the sample parameter ranges in test/CAN_05BB001/lumped/settings/fuse_v2/fuse_zConstraints_snow.txt.

**Change required.** Use the original bounded law as the reference. If finite slopes are essential, localize the change near saturation and preserve both endpoints. One candidate for review uses $u=1-z$ and replaces $u^b$ only for $0\le u<\delta$ by

$$
g(u)=\delta^b[(3-b)y^2+(b-2)y^3],\qquad y=u/\delta .
$$

Use $a=1-g$ there. At $0$ the value and slope vanish. At $\delta$ the value and slope equal $\delta^b$ and $b\delta^{b-1}$. The derivative has the sign of $y[2(3-b)+3(b-2)y]$, nonnegative for $0<b\le3$ on this interval. This covers the sample range. Restrict use to an explicitly validated range. This is a new scientific choice, especially for very small $b$, where $\delta^b$ can be large. Compare against the hard reference before choosing a width. No width is selected here.

### 3.2 PRMS and topographic area

PRMS uses $a=a_{\max}\min(T/C_{T1},1)$. This is bounded for $0\le a_{\max}\le1$. At capacity $I=P(1-a_{\max})$ can remain positive. Retain the area law and ensure that the receiving store routes excess.

For tmdl_param let $k=$ TISHAPE, $\chi=(\mathrm{LOGLAMB}-3)/k$, $n=$ QB_POWR and $G_k$ be the regularized lower gamma CDF with unit scale. With bin edges $v_i$, midpoints $\bar v_i$ and $F(v)=G_k([v-3]_+/\chi)$, the code computes

$$
\Lambda=\sum_i e^{\bar v_i/n}[F(v_i)-F(v_{i-1})],\quad
M=e^{\bar v_{\rm last}/n},\quad
v_*=\Lambda/(W/C_2+10^{-8}).
$$
$$
a=0\ \text{if }v_*>M,\qquad
a=1-G_k([n\log v_*-3]_+/\chi)\ \text{otherwise}.
$$

Require $k,\chi,n,\Lambda,C_2>0$ and nonnegative $W$. The cutoff can produce a jump if the omitted tail is appreciable. Use an explicit dry limit and compute the comparison in log space before removing the offset. Quantify the tail and test consistency of the distribution used for area and baseflow. Reject incompatible signed coordinates. Preserve a valid positive gamma scale. A bounded area fraction alone cannot enforce upper capacity.

## 4. Evaporation, interflow and drainage

Sources are physics_orig/{evap_upper,evap_lower,qinterflow,qpercolate,q_baseflow}.f90, their physics/*_diff.f90 counterparts, prelim/par_derive.f90 and prelim/qbsaturatn.f90:25–45.

### 4.1 Soil evaporation

Let $V=[PET-E_0]_+$ in original physics, $V=PET$ in the active differentiable path and $\eta=$ RTFRAC1. In original physics $v_X=X/C_X$ for each tension store. In a one-store upper layer $v_T=\min(U,C_{T1})/C_{T1}$. The lower tension fraction is $v_L=L/C_{T2}$.

| Architecture | Sequential | Root weighted |
|---|---|---|
| One upper tension fraction | $E_1=Vv_T$ | $E_1=V\eta v_T$ |
| Two upper tension fractions | $E_a=Vv_a,\ E_b=[V-E_a]_+v_b$ | $E_a=V\eta v_a,\ E_b=V(1-\eta)v_b$ |
| Eligible lower tension | $E_2=[V-E_1]_+v_L$ | $E_2=V(1-\eta)v_L$ |

For two upper tension stores $E_1=E_a+E_b$ and $E_2=0$. Lower evaporation operates only for fixedsiz_2 and tens2pll_2 with one upper tension fraction. All unlimited options have $E_2=0$. For nonnegative PET, valid fractions and $0\le\eta\le1$, each withdrawal vanishes at its dry donor and $E_1+E_2\le V$. Retain these allocations. For dormant differentiable branches the remaining PET is used without the positive-part operation, valid inside those bounds.

The differentiable upper law replaces its fractions by

$$
v(X,C)=\frac{[C-s_m(C-X)]_+}{C},\qquad m=10^{-4}\ {\rm mm^2}.
$$

For a single upper store use $X=U,C=C_{T1}$. For separate stores use each tension coordinate. The same function is used for differentiable power percolation with its own denominator. The smoothing parameter under a dimensional square root here has different units from the dimensionless ARNO parameter.

**Derivative defect.** The value stays exactly zero for $X\le m/(4C)$. The implemented dsfrac returns $s'_m(C-X)/C$ even there. For $C=25$ mm the zero interval ends at $10^{-6}$ mm. At $X=0$ the implemented slope is approximately 0.04 per mm while the actual inward slope is zero. At $X=C$, $v=1-0.005/C$ for the sample capacities. This affects rates at capacity without necessarily violating a bound.

**Change required.** Differentiate the active branch, returning zero strictly inside the flat interval, and document the one-sided convention at its endpoint. Alternatively adopt an explicitly endpoint-preserving fraction and rebaseline its values. Test the derivative separately from the mass balance. One-store field capacity also requires a chain rule through any diagnostic min/max.

### 4.2 Interflow

$$
J=0\quad\text{or}\quad J=k_I F/C_{F1},\qquad k_I=\mathrm{IFLWRTE}.
$$

Both paths use this law. It passes with nonnegative $k_I$ and positive capacity. When $F=[U-C_{T1}]_+$ the slope is zero below field capacity and $k_I/C_{F1}$ above. For independent $F$ the latter slope applies throughout. Specify one-sided behavior at the kink. Include $-J_x$ in the upper Jacobian before enabling differentiable interflow.

### 4.3 Percolation

For $k_D=$ PERCRTE, $c=$ PERCEXP, $M_s=$ SACPMLT, $d=$ SACPEXP and $B_*=$ QBSAT, the original options are

$$
\begin{aligned}
\mathrm{perc\_f2sat}:\ &D=k_D(F/C_{F1})^c,\\
\mathrm{perc\_w2sat}:\ &D=k_D(U/C_1)^c,\\
\mathrm{perc\_lower}:\ &D=B_*[1+M_s(1-W/C_2)^d]F/C_{F1}.
\end{aligned}
$$

Differentiable power laws substitute $v(F,C_{F1})$ or $v(U,C_1)$ before exponentiation. The SAC value is the same and its derivative branch stops. With positive powers and nonnegative coefficients the first two laws vanish at their respective dry donors. Total-water withdrawal from an empty independent free store would be wrong even when tension water is present. The existing selection exclusion is therefore essential.

**SAC domain failure.** The deficit is meaningful on $0\le W\le C_2$. An unlimited store can legally reach $W=1.1C_2$. For $d=1.5$ the code then raises $-0.1$ to a noninteger power. For $d=1,M_s=20$, the multiplier is $-1$. Both powers are in the sample bounds. The two combination exclusions in selectmodl do not cover this case. Even a bounded structure can encounter the problem during an infeasible numerical trial.

**Change required.** Restrict unmodified SAC demand to lower stores with a physical capacity. If an unlimited pairing is scientifically desired, specify a separate deficit law such as $[1-W/C_2]_+^d$ with the interpretation that enhancement ceases at the reference level. That changes the model and needs approval through comparison experiments. Avoid evaluating an invalid power even when its prefactor is zero.

### 4.4 Baseflow and recession scales

Let $k_a,k_b=$ QBRATE_2A/B, $k=$ QB_PRMS, $b_0=$ BASERTE and $n=$ QB_POWR. Write $c_m=C_2/1000$ for the code's mm-to-m conversion.

| Lower architecture | Baseflow | Derived $B_*$ |
|---|---|---|
| tens2pll_2 | $B_a=k_aG_a,\ B_b=k_bG_b,\ B=B_a+B_b$ | $k_aC_{Ga}+k_bC_{Gb}$ |
| unlimfrc_2 | $B=kW$ | $kC_2$ |
| unlimpow_2 | $B=B_*(W/C_2)^n$ | $b_0c_m/(n\Lambda^n)$ |
| fixedsiz_2 | $B=b_0(W/C_2)^n$ | $b_0$ |
| topmdexp_2, dormant | $B=B_*\exp(W/C_2-1)$ | $b_0c_m\exp(-\mathrm{LOGLAMB})$ |

The four selectable laws pass the lower face test. Linear withdrawals have a nonzero derivative at zero. Power laws $q=k_q(X/C)^p$ have interior slope $(k_q p/C)(X/C)^{p-1}$. At zero use $0$ for $p>1$ and $k_q/C$ for $p=1$. For $0<p<1$ and positive $k_q$ the slope is singular. Explicitly branch at zero to avoid undefined products. The sample file bounds PERCEXP to 1–20, QB_POWR to 1–10 and SACPEXP to 1–5. Validate external parameter sets as well. For the dormant exponential law $B(0)=B_*/e$, which rules out an ordinary empty-store interpretation.

There is no requirement for every flux derivative to be nonzero. A zero slope still leaves the identity in the backward Euler matrix $I-hf_x$. A singular or poorly conditioned coupled matrix needs its own diagnosis.

## 5. Transfer and overflow at capacity

Sources are solver_orig/logismooth.f90, physics_orig/q_misscell.f90:34–99, physics/q_misscell_diff.f90 and physics/smoothers.f90:193–305.

For incoming rate $A_X$ to a finite store $X$, the standard transfer is $q_X=w(X,C_X)A_X$, with

$$
w(X,C)=\frac{1}{1+\exp[-(X-C+5\alpha C)/(\alpha C)]}.
$$

Original physics uses $\alpha=0.01$, differentiable transfer branches use $0.05$. The latter are inactive for the allowed two-store configuration. The following table gives the actual cascade. Each row uses the already computed upstream flux.

| Store | Incoming $A_X$ | Transfer $q_X$ | Other withdrawals $L_X$ |
|---|---|---|---|
| Upper recharge $T_a$ | $I$ | $R$ | $E_a$ |
| Upper excess $T_b$ | $R$ | $H$ | $E_b$ |
| Single independent $T$ | $I$ | $H$ | $E_1$ |
| Independent $F$ | $H$ | $O_1$ | $D+J$ |
| Single $U$ | $I$ | $O_1$ | $E_1+D+J$ |
| Lower tension $L$ | $(1-\rho)D$ | $K$ | $E_2$ |
| Parallel $G_j$ | $(\rho D+K)/2$ | $O_j$ | $B_j$ |
| Fixed $W$ | $D$ | $O_2$ | $E_2+B$ |

$O_2=O_a+O_b$ for parallel groundwater. Unlimited groundwater has no overflow. Differentiable one-store ARNO overrides $O_1=0$. The separate POP_CASE=9 code in original q_misscell uses $[A_X-(C_X-X_{\rm start})/h]_+$ for these transfers. It is a placeholder outside the five named integration methods and depends on the step length.

**Capacity test.** For any standard row,

$$
\dot X=(1-w)A_X-L_X,\qquad
\dot X|_{C_X}=\frac{A_X}{1+e^5}-L_X .
$$

The dry face is safe if $L_X(0)=0$. At capacity, the law fails whenever $L_X<0.00669285A_X$. A full upper tension store with available free space downstream, zero PET and net infiltration 10 mm/day gains **0.0669285 mm/day**. This is feasible under PRMS with $P=20$ and $a_{\max}=0.5$. An upper ARNO single store is protected in original physics because $I=0$ there. This exception does not protect split stores. Changing $\alpha$ leaves $w(C)$ unchanged.

**Recommended WB3b.2 experiment.** Preserve the existing logistic response over most of the domain and taper the remaining fraction smoothly to zero near capacity. Define $y=\mathrm{clip}((X-C+\Delta)/\Delta,0,1)$, $0<\Delta\le C$, and $H_5(y)=10y^3-15y^4+6y^5$. Then

$$
\tilde w=w+(1-w)H_5(y),\qquad
\tilde w'=w'(1-H_5)+(1-w)H_5',\quad
H_5'=30y^2(1-y)^2/\Delta
$$

inside the transition. Outside it the derivative of the clipped polynomial is zero. This gives $0\le\tilde w\le1$ and $\tilde w(C)=1$, so $\dot X(C)=-L_X\le0$. Include $q'_X=\tilde w'A_X+\tilde w A'_X$ in the Jacobian. The existing SMOOTHSTEP5_W is an inactive polynomial building block. Replacing the entire logistic by that polynomial would also change earlier transfers. The taper preserves the original logistic below the chosen window.

**Scientific decision.** At capacity, passing all incoming water allows concurrent losses to lower storage. If the intended reservoir stays full while inflow covers losses, the minimal boundary spill is $q_X=[A_X-L_X]_+$ at $X=C$, giving $\dot X=\min(A_X-L_X,0)$. This is a different boundary rule. A hard capacity with zero spill in the interior requires event or complementarity handling. Compare recession after a storm and transfer timing before choosing. Neither proposal uses the solver time step. Neither has been implemented.

## 6. Boundary inputs and outputs

### 6.1 Precipitation, temperature and snow

See physics_orig/qrainerror.f90, physics_orig/update_swe.f90:44–126, physics/update_swe_diff.f90, solver_orig/physics_orig.f90 and physics/physics_diff.f90:48–75.

For precipitation $P_r$, the two original corrections are $c(P_r)=[P_r+e]_+$ and $c(P_r)=m_rP_r$. Without snow $P_0=c(P_r)$ before interception. Require finite nonnegative precipitation and multiplicative factors. Record any bias correction as part of the external input. Differentiable mode allows only multiplication. Its dormant snow additive smoother $s_m(P_r+e)$ would give 0.005 at zero argument for $m=10^{-4}$.

For band elevation difference $z_i$ in km, define $T_i=T_{\rm air}+z_i\,\mathrm{LAPSE}$, $x_i=z_i\,\mathrm{OPG}$ and

$$
g_i=\begin{cases}1+x_i&z_i\ge0,\\(1-x_i)^{-1}&z_i<0.\end{cases}
$$

Original band precipitation is $P_i=c(P_rg_i)$. Differentiable snow uses $P_i=c(P_r)g_i$ with a denominator floor of $10^{-6}$ on the negative-elevation branch. Multiplication commutes with scaling. An additive correction generally does not. With OPG nonnegative the active denominator is at least one. Reject invalid factors, nonfinite temperatures, negative band weights and area sums inconsistent with one. Apply equivalent checks in both modes.

For day $j$, year length $N$ and phase $j_0=80$ or 81 in a leap year,

$$
M=M_{\min}+\tfrac12(M_{\max}-M_{\min})[1+\sin(2\pi(j-j_0)/N)] .
$$

The original uses divisibility by four while differentiable snow uses the Gregorian rule. Align calendar conventions for records crossing non-leap century years.

| Quantity | Original | Differentiable |
|---|---|---|
| Snow fraction $f_i$ | $\mathbf1_{T_i<T_p}$ | $[1+\exp((T_i-T_p)/0.01)]^{-1}$ |
| Potential melt $m_i$ | $M[T_i-T_b]_+$ | $M s_{10^{-4}}(T_i-T_b)$ |
| Actual melt $b_i$ | $\min(m_i,S_i^-/h+f_iP_i)$ | $\min(m_i,S_i^-/h)$ |

Here $T_p=$ PXTEMP and $T_b=$ MBASE. Both have snowfall $f_iP_i$, rain $(1-f_i)P_i$, snow update $S_i^+=S_i^-+h(f_iP_i-b_i)$ and $P_0=\sum_i A_i[(1-f_i)P_i+b_i]$ for area weights $A_i$. Thus $\sum_i A_i\Delta S_i=h(\sum_i A_iP_i-P_0)$. Differentiable code also applies a final positive part. For valid inputs any significant activation indicates a defect. Check against the pre-clamp value. The two caps differ in same-step melt of fresh snow. Both conserve mass under the stated conditions. Treat that distinction and melt below the threshold as scientific choices. Check derivatives at the melt cap and the $10^{-12}$ SWE derivative cutoff.

### 6.2 Interception

With interception off, $P=P_0$, $E_0=0$ and canopy storage is zero. The original gr5h_intrc path uses canopy storage $Y$ and reference depth $Y_r$.

$$
\phi(Y)=[1+\exp(-(Y-Y_r)/10^{-5})]^{-1},\quad
P=P_0\phi(Y),\quad E_0=PET\,Y/(Y+10^{-6}),\quad
\dot Y=P_0-P-E_0.
$$

The two small depths are in mm. $Y_r$ gives half throughfall. It is not a hard capacity. The dry tendency is nonnegative and the implicit residual is increasing with a root in $[0,Y^-+hP_0]$ for valid inputs. Keep the scalar law. Require the reported residual to close even after a small Newton step.

**State transfer needs repair.** physics_orig/update_interception.f90 sets FSTATE%SINT_0. solver_orig/physics_orig.f90 returns weighted fluxes and driver/fuse_evaluate.f90:612–617 reconstructs state through util/xtry_2_str.f90, whose INTENT(OUT) target omits SINT_0. physics_orig/wgt_fluxes.f90:26–55 does not accumulate PIN0, PTHRU or EVAP_0. Carry the updated canopy explicitly, preserve its full-interval rates exactly once and restore the old canopy on rejection. Verify with a wet pulse followed by dry PET. This issue cannot explain a test with interception disabled.

### 6.3 Hillslope routing

physics_orig/q_overland.f90:67–90 gives $Q=Q_s+O_1+J+O_2+B$. Without delay $Q_r=Q$. For gamma routing, prelim/qtimedelay.f90 uses shape $a=2.5$, rate $\lambda=a/\mathrm{TIMEDELAY}$ and

$$
d_j=[G_a(\lambda jh)-G_a(\lambda(j-1)h)]_+,\quad
w_j=d_j/\sum_{k=1}^N d_k,\qquad
Q_{r,t}=\sum_{j=1}^N w_j Q_{t-j+1}
$$

for zero prior history. Include the existing queue otherwise. Require positive delay, finite positive normalization and nonnegative weights. On a fixed grid, queue depth equals $h$ times the sum of queued rates, and its change is $h(Q-Q_r)$. Retain this accounting at the last step. Do not mask a negative runoff component by inspecting total routed flow alone.

## 7. Solver changes and the removal of fracstate_min

### 7.1 What WB3a isolates

runtime/fuse_solve.f90:228–247 computes weighted rates and reconstructs the full interval. physics_orig/updatstate.f90 imposes $S_f=10^{-6}C$ on selectable prognostic stores. For proposed storage $S^*=S^-+h\bar f$ the extra depth is $[S_f-S^*]_+$. Starting from $S_f$ with linear baseflow and zero inflow gives

$$
S^*=\frac{S_f}{1+hk},\qquad
r=\frac{S_fhk}{1+hk}.
$$

This is repeated water creation despite an admissible constitutive function. For $C=1000$ mm, $k=0.1$ per day and $h=1$ day, the gain is $9.0909\times10^{-5}$ mm per step. Replacing the floor by max with zero would still hide a negative proposal. Reconcile the accepted state against the integrated fluxes and reject material discrepancies.

### 7.2 Where to change the code

| Location | Finding and action |
|---|---|
| physics_orig/updatstate.f90:19–75 | Remove prognostic floors after acceptance checks are in place. Use the same $F=[U-C_{T1}]_+$ as util/xtry_2_str.f90:55. The absolute minimum on derived FREE_1 is a separate inconsistency, not another independent store. |
| solver_orig/limit_xtry.f90:27–75, physics/fix_ovshoot.f90:107–155 | Replace fractional minima with the physical domain. Keep numerical scaling separate. The $1000C_2$ upper guard for unlimited water is a numerical limit. Report exceedance explicitly. |
| solver_orig/fdjac_ode.f90:17–41, fuse_deriv.f90:23–27 | EPS is $-10^{-4}$. At zero the fallback evaluates $-10^{-4}$ mm. Choose a representable inward difference based on a positive characteristic scale. Both Newton and semi-implicit paths use it. Restore the flux cache at the unperturbed state. |
| physics_orig/fix_states.f90:35–279 | Positive substep targets can change fluxes. Several divisions by TOTAL_LOSS lack a zero guard. In WATR_2 the lower test uses $C_2$ but line 258 uses $C_1$ in the correction. Line 265 tests FREE_2B for a single store. util/xtry_2_str.f90:75–76 assigns FREE_2A twice, leaving FREE_2B undefined there. Eliminate reliance on inactive fields. Handle finite and unlimited stores separately. |
| runtime/ode_int.f90:126–241, solver_orig/newtoniter.f90 | Fixed implicit Euler reconstructs the endpoint from the returned tendency without a visible retry on CHECK. Other branches explicitly invoke B_IMPOSE. Do not attribute all paths to FIX_STATES. Require feasible stages, convergence and rollback on failure. |
| solver_orig/disaggflux.f90:50–126 | Semi-implicit flux linearization and subsequent clipping alter the integrated map. The parallel overflow cap omits $K/2$ from incoming water. The PET cap uses total PET. Reconcile with the common flux graph, canopy allocation and accepted state. |
| physics/implicit_solve.f90:219–235,260–275,332–357 | Guard a zero projected direction before division. A tiny step cannot certify a nonzero residual. The fallback uses a saved tendency, clamps a structure and returns x_try. Re-evaluate all fluxes at the accepted vector or return failure with diagnostics. |
| physics/conserve_clamp.f90:273–289 | The single lower branch converts water above $C_2$ to overflow even for unlimited power groundwater. Remove that fallback for this structure. A state $W=1.2C_2$ is physically admissible. |
| util/fuse_fileManager.f90, types/info_types.f90, util/parextract.f90, prelim/getnumerix.f90 | Differentiable validation currently rejects zero. Original numerics read a separate parameter. Migrate both interfaces, output metadata, fixtures and documentation together. Support old files with explicit deprecation messages. |

For example, in the WATR_2 lower correction with positive total loss and no other corrections, the storage target changes by $\epsilon C_2-S^*$ while the flux change accounts for $\epsilon C_1-S^*$. The local residual is $\epsilon(C_2-C_1)$. Exercise unequal scales in a substep test.

### 7.3 A common acceptance contract

For the active differentiable structure, holding soil forcing fixed,

$$
f=\begin{pmatrix}P(1-a)-E_1-D\\D-B\end{pmatrix},\qquad
f_x=\begin{pmatrix}-Pa_U-E_{1,U}-D_U&0\\D_U&-B_W\end{pmatrix}.
$$

The sparsity in physics/mstate_rhs_diff.f90:70–73,98–101 matches the current allowlist. Correct the fraction derivative and ARNO endpoints. Extending options requires restoring every active term in Section 2, including transfer, lower ET, interflow and overflow derivatives. Use named active indices. For a single upper store with free-water percolation include $\partial F/\partial U=\mathbf1_{U>C_{T1}}$ away from the kink.

For backward Euler solve $R=x^+-x^- -hf(x^+)=0$ with matrix $I-hf_x$. The current two-store system permits a useful independent oracle. With corrected monotone area, evaporation and drainage, the scalar upper residual is increasing and bracketed on $[0,C_1]$. After solving it, the lower residual is increasing and bracketed on $[0,W^-+hD]$. Test the coupled solver against two bracketed scalar solves, including exact endpoint roots. This oracle depends on one-way coupling.

Use scale-aware feasible perturbations, for example $\delta_i=\sqrt{\epsilon_{\rm mach}}\max(|x_i|,s_i)$ with positive scale $s_i$. Step inward at a boundary, shorten to available space, use the actual floating-point displacement and check multiple step lengths. Respect interior kinks. Test analytic limits independently.

Require feasible states and scaled residuals, for example $\max_i |R_i|/(a_i+r_i^{\rm tol}\max(|x_i^-|,|x_i^+|,h\sum_j|A_{ij}q_j|))\le1$ with positive absolute tolerances in mm. The current differentiable test uses $\tfrac12\|R\|_2^2$, so a threshold of $10^{-12}$ allows about $1.414\times10^{-6}$ mm. Record actual residuals alongside iteration counts. Rejected steps must leave snow, canopy, soil, routing and flux ledgers unchanged.

**Answer on fracstate_min.** No physical constitutive law in the selectable set requires a strictly positive minimum for an ordinary reservoir. Once the above changes pass, get_bounds can take the structure and physical parameters alone. Retain independent numerical scales for derivatives and error control. Setting the current parameter to zero alone is unsafe and would leave the hard-coded full-step floor in place.

## 8. Verification and development order

| Stage | Test and expected result |
|---|---|
| WB3b.2 | For each allowed architecture set one store at zero, near zero, interior, near capacity and at capacity while varying other stores independently. Include full upstream with empty downstream and the reverse. Require finite rates, bounded fractions and correct signs of the assembled tendencies. |
| WB3b.2 | Repeat Section 3 at $b=0.001,0.25,1,2.127,3$. Require exact area endpoints to working precision and a feasible upper root. For Section 5 require $\dot T\le0$ under the full PRMS tension case. Test both parallel stores with unequal capacities. |
| WB3b.2 | Check SAC at $W/C_2=0,1,1.1$ with integer and fractional powers. Invalid combinations must fail before flux evaluation. Check TOPMODEL cutoff from both sides. |
| WB3b.3 | Check one-sided derivatives at dry and full states, both sides of field capacity and the sfrac cutoff. Test $p=1$ and $p>1$. Check the two-scalar oracle, forced Newton stagnation, oversized explicit steps and failed-step rollback. |
| WB3b.4 | Run both WB3a tests in strict mode. Add exactly dry, rewetting, unequal lower and upper scales, zero total loss, and legal unlimited storage above $C_2$. Confirm there is no artificial tail discharge. |
| WB3b.5 | Compare all five original integration methods where supported, differentiable backward Euler, and an independent solver when available. Use identical physics for solver comparisons. Check convergence under step refinement, per-store closure and full-system closure with snow, canopy and queue changes. |
| WB3c | Repeat the paired Century experiments with identical forcings, decisions and parameters. Compare signed and absolute cumulative residuals, worst daily residual, dry-tail duration, peaks, recession, rejected steps and failures. Separate changed physics from numerical corrections through staged runs. |

**Existing strict checks** from the repository root after building the corresponding targets

~~~sh
bin/storage_floor_unit --require-conservation
Rscript test/regression/storage_floor.R /path/to/new/wb3-strict \
  --exe "$PWD/bin/fuse.exe" --require-conservation
~~~

At WB3a the default tests characterize the defect. Their passing does not establish closure. Preserve the historical fixture, then register strict tests by default once corrected. Use working-precision internal ledgers and export-aware tolerances for float32 NetCDF. Report solver residual, quadrature mismatch and export rounding separately.

**Checks performed for this audit.** Independent scalar evaluation reproduced the ARNO endpoint table and logistic residual. A grid of 10,001 points for each of the five listed exponents confirmed monotonicity and endpoint values of the normalized candidate cubic. These are equation checks only. Native regression, timing, catchment effects and gradients remain unverified. No smoothing width or new constitutive option has been adopted.
