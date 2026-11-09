# Verification record — the displacement-threshold identity and the two-basis initial-condition decomposition

**Date of this verification** 2026-10-02 · **Scope** independent check of two mathematical claims a
robustness study intends to rest on, for the 1D variably saturated water + solute model
(HYDRUS-1D 4.08) of the layered sludge / peat / sand column.

**Claim 1** — the advective displacement threshold for metal $i$ is
$W_{\mathrm{adv},i} = A + C\,K_{d,i}$ with $A=\sum_j L_j\theta_j$, $C = \sum_j L_j\rho_{b,j}/1000$,
and reproduces Cr 246.90875, Zn 25.28375, Ni 12.97125, Cu 42.52125, Pb 778.80875 m
(archive key `advective_recomputed_sludge_peat`).

**Claim 2** — with two basis simulations per parameter point, **A** ($C_0^\*=C_0^{\star,\mathrm{site}}$,
$C_b=0$) and **B** ($C_0^\*=0$, $C_b=1$), any pair $(C_0^\*,C_b)$ follows by superposition, per metal
independently, and the reported quantity satisfies
$P_i = f_{s,i}\,(C_0^\*_i/C_{b,i}) + f_{b,i}$.

**Method.** Everything below was recomputed from archived artefacts read-only. No engine run was
made, no file outside this one was created or modified. The concurrent agent's new modules
`src/e1/envelope.py` and `src/e1/records.py` were neither read nor touched; nothing in this record
depends on them. The computations were executed with the project's own loader and parsers
(`src/e1/config.py`, `src/e1/parsers.py`) plus exact rational arithmetic
(`fractions.Fraction`), and with direct reads of the engine Fortran sources
(`engine/src/`). Console transcripts are quoted in §2.2 and §5.

**Reading rule for this record.** Every number carries its origin: *[C]* computed here from the
named archived input (the command is in §5); *[A]* read from a named archived file; *[S]* read from
a named engine source line. Anything not checked is labelled **UNVERIFIED**.

---

## 0. Verdicts

**Claim 1 — VERIFIED WITH CONDITIONS.**
The algebraic identity is exact and the five archived numbers reproduce bit-for-bit through the
project's own code path, and exactly in rational arithmetic (one 1-ulp floating-point residue on
Ni, no physical content). The closed form is *exactly* the quantity `w1_analyse.py` computes. Its
reading as "the water volume at which metal $i$ leaves the peat" is exact only for a sharp,
advection-only front under steady flow at constant $\theta$; the model runs a transient,
dispersive ($\alpha_L$ = 0.05 m) problem, and the archive itself quantifies the deviation (§1.4).
The S2 arithmetic in the brief is verified; the inference "Cr is strippable there" is a
necessary-condition statement, not a measured result, and the lag factor it leans on is an **upper
bound**, not a measurement (§1.4).

**Claim 2 — VERIFIED WITH CONDITIONS.**
The governing problem is linear and the flow problem is independent of the solute problem; this was
checked in the config, in the writers/grid, and in the engine source, and — decisively — it was
demonstrated on the archive: the production baseline and the no-sludge control differ only in the
sludge solute initial condition (the control replaces the sludge load by the background; §2.2), and
their solver trajectories and every water-output column are **bit-identical** (§2.1, item 7). The superposition theorem is proved for the IBVP and holds for the
discrete map as written. The measurable accuracy of the decomposition is limited by the engine's own
mass-balance error floors (2.9 %–8.1 % of background for Cr/Zn/Ni/Cu at $t=182$ d), the positivity
clamp is structurally nonlinear and only shown inactive at the print times, and the numerical
linearity residual of the study's own basis pair is **UNVERIFIED** here; the exact falsification
tests are listed in §4.

---

## 1. Claim 1 — the displacement-threshold identity

### 1.1 Derivation, and exactly which assumptions make it exact

**Notation.** $z$ is depth positive downward, $L_j$, $\theta_j$, $\rho_{b,j}$ are the thickness,
saturated volumetric water content and dry bulk density [kg m$^{-3}$] of layer $j$; $K_{d,i}$ is the
distribution coefficient [L kg$^{-1}$] = [cm$^{3}$ g$^{-1}$]; $q$ is the specific discharge
[m d$^{-1}$], positive downward; $c$ is the aqueous concentration.

**Assumptions stated before the derivation.**

- **S1 (linear equilibrium sorption).** $s = K_d\,c$, instantaneous, no kinetic sites.
- **S2 (no decay).** $\lambda_i = 0$.
- **S3 (steady flow).** $q$ constant in time, $\theta$ constant in time and uniform over the path.
- **S4 (one Kd per stack).** Every layer of the stack uses the same $K_{d,i}$.
- **S5 (advection only).** Dispersion, molecular diffusion and numerical dispersion are absent, so
  the front is the step it starts as.

**Step 1 — the transport operator.** Under S1, S2 the solute equation on a prescribed flow field is
$$\bigl(\theta + \rho_b K_d\bigr)\,\frac{\partial c}{\partial t}
  = \frac{\partial}{\partial z}\Bigl(\theta D \frac{\partial c}{\partial z}\Bigr)
  - q\,\frac{\partial c}{\partial z},
\qquad \theta + \rho_bK_d \;\equiv\; \theta R,\qquad R = 1 + \frac{\rho_b K_d}{\theta}.$$
The identity $\theta R = \theta + \rho_bK_d$ is the whole content of the closed form: **the same
$\theta$ that appears in $R$ cancels against the pore volume $\theta L$.** Unit conversion: with
$\rho_b$ in kg m$^{-3}$ and $K_d$ in L kg$^{-1}$, $\rho_bK_d\,[\,] = \rho_bK_d\times10^{-3}$ because
$1$ L kg$^{-1}$ = $10^{-3}$ m$^{3}$ kg$^{-1}$. This is the same $10^{-3}$ the engine carries:
HYDRUS forms $R = 1 + \texttt{bulk.d}\cdot\texttt{ks}/\theta$ with $\texttt{bulk.d}$ in g cm$^{-3}$
= $\rho_b/1000$ and $\texttt{ks}$ in cm$^{3}$ g$^{-1}$ = L kg$^{-1}$ (config comment block lines
22–29 of `config/e1_s0.yaml`, restated in `src/e1/config.py::Material.retardation`).

**Step 2 — front speed.** Under S5 ($D\to0$), the characteristics of the first-order equation
$(\theta+\rho_bK_d)\partial_tc + q\,\partial_zc = 0$ satisfy
$$\frac{dz}{dt} = \frac{q}{\theta + \rho_b K_d} = \frac{v}{R},\qquad v = \frac{q}{\theta}.$$
A step introduced at $z=0$ reaches the base of a layer of thickness $L$ after
$T = L(\theta+\rho_bK_d)/q$.

**Step 3 — the water volume.** Under S3 the cumulative infiltration (volume per unit area) passed
by time $T$ is $W = qT$; hence layer $j$ transmits $L_j(\theta_j + \rho_{b,j}K_{d,i}/1000)$. Summing
over the sludge + peat stack and using S4,
$$\boxed{\;W_{\mathrm{adv},i} \;=\; \sum_j L_j\Bigl(\theta_j + \rho_{b,j}K_{d,i}/1000\Bigr)
\;=\; A + C\,K_{d,i},\qquad A = \sum_j L_j\theta_j,\quad C = \sum_j \frac{L_j\rho_{b,j}}{1000}.\;}$$

**Step 4 — equivalence with the model's own analysis.** `runs/W1_tpond_20260816/analysis/w1_analyse.py`
computes, verbatim, `tot += m.retardation(s) * m.theta_s * m.thickness_m` over the layers named
`("sludge", "peat")`, i.e. $\sum_j R_j\theta_{s,j}L_j$. Step 1 rewrites each term exactly as
$\theta_{s,j}+\rho_{b,j}K_{d,i}/10^3$. The closed form is therefore **not an approximation to** the
script's quantity; it is the same quantity in a different algebraic order. The script's own
docstring says the same: "Retarded pore volume of the named layers, per metal [m of infiltration]."
The script further asserts its values against the five supplied brief thresholds (local variable
`worst_t`, assert `< 5e-5`); observed worst relative difference 1.9e-05
(`runs/W1_bounded_water_supply_20260816.md` §4.1, cross-check D).

**Which assumptions are exact for this model, and which are not.**

| # | assumption | status |
|---|---|---|
| S1 | linear equilibrium sorption | **exact.** `solver.linear_isotherm {beta: 1.0, nu: 0.0}`; the engine's effective `lEquil` is true (INPUT.FOR:1317/1321 applied to the emitted `frac = 1.0`, immobile WC = 0.0, `iBacter = 0`); pinned both ways by `src/e1/checks.py::check_selector_chpar_shape` and `check_engine_effective_lequil`. |
| S2 | $\lambda_i = 0$ | **exact.** `transport.decay_lambda_dissolved_per_d: 0.0`; every `ChPar` slot other than `ks` (Kd), `nu` and `beta` is written 0.0 — no decay, no zero-order source, no chain production, no gas phase, no mass transfer. Decay would not move the front anyway. |
| S3a | one $K_d$ across the stack | **exact** for sludge + peat: `config.load_config` maps every non-sand material to the `organic` class, and both slabs use it. For a stack spanning both classes the single-$K_d$ form does **not** hold; the whole-column value is $A_{\mathrm{col}} + C_{\mathrm{org}}K_{d,\mathrm{org}} + C_{\mathrm{sand}}K_{d,\mathrm{sand}}$, verified in §1.2(3). |
| S3b | steady $q$ | **exact for the comparison the archive actually performs.** The analysis never uses $q\,T$; it reads the measured $\lvert\texttt{sum\_vTop}\rvert$ (W1 assumption A2). The identity is used as "front position ⇔ retarded pore volume", which needs $q$-steadiness only to convert time to volume. |
| S3c | constant $\theta$ | **measured to be true in the ponded phase** (below), **approximate in general** (bounded in §1.3). |
| S5 | no dispersion | **false.** $\alpha_L = 0.05$ m everywhere; the measured numerical dispersion is $\le 2.2\times10^{-4}$ relative (`runs/E1_numerical_dispersion_20260812.md`). This is what makes $W_{\mathrm{adv}}$ a step-function threshold and not a prediction of the simulated crossing. |

**S3c, measured.** $\theta$ in the sludge + peat stack, node means, production baseline
`runs/S0/20260730T102612Z` [C from `NOD_INF.OUT`]:

| $t$ [d] | 0 | 2 | 8 | 30 | 182 | 365 | 3650 |
|---|---:|---:|---:|---:|---:|---:|---:|
| sludge mean | 0.71732 | **0.85000** | **0.85000** | **0.85000** | **0.85000** | 0.76040 | 0.76040 |
| peat mean | 0.70179 | 0.84959 | 0.84959 | 0.84959 | 0.84959 | 0.77847 | 0.77847 |
| peat min | 0.68230 | 0.84200 | 0.84200 | 0.84200 | 0.84200 | 0.75350 | 0.75350 |

$\theta_s$ is 0.85 for both layers. Throughout the ponded phase (the phase in which the front
travels and the supply is defined) the stack is at saturation: the sludge exactly, the peat to five
parts in $10^{4}$. So the script's $\theta_s$ convention is not merely a convention — for the
production ponded problem it agrees with the simulated water content. Using the measured peat mean
0.84959 instead moves $W_{\mathrm{adv}}$ by $-0.00011$ m, i.e. $-0.001$ % [C].

### 1.2 Reproduction of the five archived numbers

From `config/e1_s0.yaml`: sludge $L=0.5$, $\theta_s=0.85$, $\rho_b=300$; peat $L=0.275$,
$\theta_s=0.85$, $\rho_b=350$; organic $K_d$ = {Cr 1000, Zn 100, Ni 50, Cu 170, Pb 3160} L kg$^{-1}$.

**(1) The closed-form constants, exactly.**

$$A = (0.5)(0.85) + (0.275)(0.85) = 0.425 + 0.23375 = 0.65875\ \text{m} = \tfrac{527}{800}\ \text{m}$$
$$C = \frac{(0.5)(300)}{1000} + \frac{(0.275)(350)}{1000} = 0.15 + 0.09625 = 0.24625\ \text{m} = \tfrac{197}{800}\ \text{m}$$

**(2) $W_{\mathrm{adv},i} = A + C\,K_{d,i}$, exact rationals** [C]:

| metal | $K_{d}$, L kg$^{-1}$ | $C\,K_d$ [m] | $A + C\,K_d$ exact [m] | = | float | archived `advective_recomputed_sludge_peat` | script path `==` archive |
|---|---:|---:|---:|---:|---:|---:|---|
| Cr | 1000 | 246.25 | 197527/800 | 246.90875 | 246.90875 | 246.90875 | **True** |
| Zn | 100 | 24.625 | 20227/800 | 25.28375 | 25.28375 | 25.28375 | **True** |
| Ni | 50 | 12.3125 | 10377/800 | 12.97125 | 12.97125 | 12.971250000000001 | **True** |
| Cu | 170 | 41.8625 | 34017/800 | 42.52125 | 42.52125 | 42.52125 | **True** |
| Pb | 3160 | 778.15 | 623047/800 | 778.80875 | 778.80875 | 778.80875 | **True** |

The last column is the decisive one: re-running the project's own summation
($\sum_j R_j\theta_{s,j}L_j$ with `Material.retardation`, floating point, in the script's order)
reproduces all five archived doubles **bit-for-bit** (`==`, not a tolerance). The exact-rational
column agrees with the archive to the last printed digit; the single exception is **Ni, whose
archive value is exactly 1 ulp (1.78e-15 m, $1.4\times10^{-16}$ relative) above the correctly
rounded rational 10377/800** — a floating-point accumulation artefact of the script path, with no
physical content. It is reported rather than rounded away because this record's job is to
distinguish an identity from a coincidence.

**(3) Whole-column cross-check** (two $K_d$ classes — the alternative definition that W1 §4.1
displays beside the sludge + peat one). With $A_{\mathrm{col}} = 0.9705$, $C_{\mathrm{org}} = 0.24625$,
$C_{\mathrm{sand}} = 1.0875$, the same routine reproduces the archived
`advective_recomputed_whole_column` values 355.97049999999996 / 36.4705 / 18.7205 / 61.3205 /
1122.7705 m bit-for-bit [C]. This confirms which sum the archive's "sludge+peat" key is, and that
the single-$K_d$ closed form applies only to the organic stack.

### 1.3 Sensitivity to the assumptions, as bounds

The one assumption that moves the number without the engine is $\theta$ (S3c). Because the same
$\theta$ appears in $R$ and in the pore volume, the shift is exactly
$$W_{\mathrm{adv}}(\theta') - W_{\mathrm{adv}}(\theta) = \sum_j L_j\bigl(\theta_j'-\theta_j\bigr),$$
**the same absolute shift for every metal** — the sorption term $C\,K_d$ is untouched. Probes [C],
$\theta$ from the config's own van Genuchten curves via `Material.theta_at_h`:

| probe (adopted, no model source) | $\theta$ sludge | $\theta$ peat | Cr | Zn | Ni | Cu | Pb |
|---|---:|---:|---:|---:|---:|---:|---:|
| $\theta_s$ (script convention) | 0.85000 | 0.85000 | 246.90875 | 25.28375 | 12.97125 | 42.52125 | 778.80875 |
| $h = -1.0$ m probe | 0.73914 | 0.68101 | 246.80685 | 25.18185 | 12.86935 | 42.41935 | 778.70685 |
| $h = -3.3$ m probe | 0.60148 | 0.50448 | 246.68947 | 25.06447 | 12.75197 | 42.30197 | 778.58947 |
| $h = -10$ m probe | 0.47167 | 0.36675 | 246.58669 | 24.96169 | 12.64919 | 42.19919 | 778.48669 |
| $\theta_r$ (hard mathematical floor) | 0.10000 | 0.10000 | 246.32750 | 24.70250 | 12.39000 | 41.94000 | 778.22750 |

Expressed as moves relative to the script convention: $-0.10190$ m at $h=-1$ m, $-0.21928$ m at
$h=-3.3$ m, $-0.32206$ m at $h=-10$ m, and the absolute bound $-0.58125$ m at $\theta_r$. In
relative terms the binding metal is always the least-retarded one:

| probe | Cr | Zn | Ni | Cu | Pb |
|---|---:|---:|---:|---:|---:|
| $h = -3.3$ m | −0.09 % | −0.87 % | −1.69 % | −0.52 % | −0.03 % |
| $\theta_r$ bound | −0.24 % | −2.30 % | −4.48 % | −1.37 % | −0.07 % |

**Bounding statement (labelled as such).** For any spatially uniform in-path water content between
$\theta_r$ and $\theta_s$, the identity's threshold cannot move by more than 0.58125 m, i.e. at most
4.5 % (Ni), 2.3 % (Zn), 1.4 % (Cu); and these bounds are not attained by any physically plausible
ponded state, since the measured ponded state sits at saturation (§1.1). The larger error in a
front-position prediction is the dispersion term (S5), which this record cannot bound without the
engine; the archive quantifies it directly instead: for the three metals whose own front it is
(Ni, Zn, Cu), the simulated onset of peat depletion leads $W_{\mathrm{adv}}$ by 10–36 % and the
completion of stripping lags it by up to 58–74 % (§1.4; Cr's larger onset lead is dilution, not its
front).

*A wrong way to do this sensitivity, recorded so it is not repeated:* lowering $\theta$ only inside
$R$ while keeping the pore volume $\theta_sL$ (i.e. computing $\sum_j\theta_{s,j}L_jR_j(\theta')$)
does not test S3c; it double-counts and **raises** $W_{\mathrm{adv}}$ in the sorption term by the
factor $\theta_s/\theta'$, which is not the physics of a retarded front.

**The coarse grid.** The identity contains no grid parameter: $A$ and $C$ are integrals of the
layer definitions, and a coarser $\Delta z$ cannot move them. The grid enters only through
(i) the simulated crossing $W^\*$, which needs the engine — **UNVERIFIED here**; and (ii) one
structural pathway: the engine assigns whole nodal control volumes to one material
(`MatNum`, SOLUTE.FOR:621), so the effective layer split moves by at most $\Delta z/2$ per
interface. At the production spacing both interfaces lie exactly on nodes
($0.500/0.005 = 100$, $0.775/0.005 = 155$), so the pathway is closed there. On a hypothetical
coarse grid the induced shift is bounded by $(\Delta z/2)\cdot\lvert\Delta(\theta+\rho_bK_d/10^3)\rvert$
across the interface — at $\Delta z = 0.01$ m, $\le 0.005\times$ the jump at $z=0.5$ m, which for
sludge/peat ($\Delta\theta = 0$, $\Delta\rho_b = 50$) is 0.25 m for Cr but only 0.0125 m for Ni.
This is a bounding exercise on a grid that is not in use; the project's grid work refines rather
than coarsens (`runs/R2_D32_grid_refinement_20260812.md`).

### 1.4 The S2 check, and what the identity does and does not imply

**Arithmetic — verified.** `config/e1_s2.yaml` changes only the Kd set and `time.dt_max_d` against
S0; geometry and hydraulics are byte-identical to S0's blocks. Organic $K_d$(Cr) = 100 L kg$^{-1}$
[C from the config]. Hence $W_{\mathrm{adv}}(\mathrm{Cr}) = A + C(100) = 20227/800 = 25.28375$ m
exactly, and the project's script path returns 25.28375 bit-for-bit (§1.2, second row). The
comparison volume, 92 m: the delivered infiltration at the baseline ponding is
$\lvert\texttt{sum\_vTop}\rvert = 91.999$ m at $t = 182$ d [A from
`runs/S0/20260730T102612Z/T_LEVEL.OUT` and from the W1 sweep's $T_{\mathrm{pond}}=182$ d member].
The S2 config's Kd does not enter the flow problem (§2.1 item 7), and its different `dt_max`
(0.008 vs 0.061 d) perturbs cumulative infiltration only at the $3.3\times10^{-5}$ relative level
measured in `runs/C5_D11_solver_provenance_20260812.md` §4.4. So $25.28375 \ll 92$ by a factor
$\approx 3.6\times10^{3}$; the inequality is not in question.

**What the identity does NOT imply.** $W_{\mathrm{adv}} < W_{\text{supplied}}$ is the condition under
which an advection-only sharp front reaches the peat base; it is **necessary** for the advective
displacement of the metal and **not sufficient** for the model to leave the peat stripped. The
archive measures the gap. From `runs/W1_bounded_water_supply_20260816.md` §4.4
(source of the number, computed by `w1_analyse.py::crossing` into
`runs/W1_tpond_20260816/analysis/W1_crossings.json`, key `"8"`), the 8 %-of-background level
(completion of stripping):

| metal | hard bracket $W$ [m] | bracket ratio to $W_{\mathrm{adv}}$ | $W^\*$ [m] | $W^\*/W_{\mathrm{adv}}$ | kind |
|---|---|---:|---:|---:|---|
| Zn | 35.394 … 40.448 | 1.400 … 1.600 | ≤ 39.924 | **≤ 1.579** | upper bound, clamped sub-floor endpoint |
| Ni | 20.232 … 22.759 | 1.560 … 1.755 | ≤ 22.506 | **≤ 1.735** | upper bound, clamped sub-floor endpoint |
| Cu | 60.664 … 70.772 | 1.427 … 1.664 | ≤ 69.939 | **≤ 1.645** | upper bound, clamped sub-floor endpoint |

**Provenance of the brief's "1.58–1.74":** it is the Zn and Ni upper bounds 1.579 and 1.735 from
that table (Cu's 1.645 lies inside the interval). The correct statement travelling with the number
is: *the completion of stripping lagged the advective threshold by up to 58 % (Zn) / 74 % (Ni) /
65 % (Cu) in water volume, as upper bounds, with hard brackets 1.40–1.60 / 1.56–1.75 / 1.43–1.66*
(W1 §4.4 and its limits list §6 item 1, which states the brackets are 5.05 / 2.53 / 10.11 m wide).
The onset of depletion led it by 10–36 % (W1 §0 item 3) — Cr's 0.150 ratio there is dilution, not
its own front (W1 §4.4, corroborated by `runs/R1_nosludge_analysis_20260812.md` §6.2).

**Two further conditions, so the S2 claim is not over-read.**

1. *The lag factor does not transfer by Kd.* The crossing at 8 % depends on the initial-condition
   ratio $C_0^\*/C_b$ as well as on the transport operator (§2.3). S2-Cr shares its Kd pair
   (organic 100, sand 10) with S0-Zn, so the two share a transport operator, but their IC ratios
   differ (Cr 20.8/30 = 0.693; Zn 41.4/26 = 1.592), so the S0-Zn crossing is not S2-Cr's crossing.
   A transfer of the $\le1.75$ lag then puts a *plausible* S2-Cr completion at $\le \approx 44$ m,
   still below 92 m — labelled **[hypothesis, not a measurement]**.
2. *"Stripped" in the W1 archive means below the run's own resolution floor.* For Zn, Ni and Cu the
   8 % level coincided with the mass-balance floor to a few tenths of a point (W1 §0 item 4, §5.2).
   A future S2 "stripped" verdict needs S2's own floors. And the standalone S2 config has never
   been run (project README, "What *not* run means here"): the S2 claim is a prediction from the
   identity, not a result.

---

## 2. Claim 2 — linearity in the initial condition

### 2.1 The conditions, checked in the code and the config (not asserted)

1. **Linear isotherm.** `solver.linear_isotherm: {beta: 1.0, nu: 0.0}`; `writers.write_selector_in`
   writes these as `ChPar` tokens 2–3; `src/e1/checks.py` pins them to BOTH the config and the
   module constants `LINEAR_ISOTHERM_NU = 0.0` / `LINEAR_ISOTHERM_BETA = 1.0`, because
   `INPUT.FOR:1339/1341` silently selects Langmuir/Freundlich otherwise. Archived file agreement:
   `runs/S0/20260730T102612Z/SELECTOR.IN` line 41 reads `0.5 f f f 0.0 0.0 0 2.0 5 t 0 f 16`.
2. **Equilibrium sorption.** The engine's effective `lEquil` is *recomputed*, never read from
   Block A: `INPUT.FOR:1317` sets `lEquil=.true.` and `INPUT.FOR:1321` clears it when
   `ChPar(3,M)<1 .or. ChPar(4,M)>0 .or. lBact`. Emitted: `frac = 1.0`, immobile WC = 0.0 (all three
   materials, SELECTOR.IN lines 44–47), `iBacter = 0` → effective `lEquil = true`.
   `checks.check_engine_effective_lequil` implements exactly this line and gates on it. (`ChPar(4)`
   is the *immobile* water content — INPUT.FOR:1425 header; the config key name is a retained
   mislabel.)
3. **No decay, no sources, no sinks, no nonlinear iteration.** `decay_lambda_dissolved_per_d: 0.0`;
   every `ChPar` slot other than `ks`, `nu` and `beta` is 0.0 (Henry, the six first-order Sink
   slots, the three zero-order Sink slots and Omega); `cTolA = cTolR = 0`, `MaxItC = 0`, which the manual
   prescribes exactly when the isotherm is linear — operationally `ItrC ≡ 1` at all 3650 daily
   marks (C5 §2). The nonlinear branch `if(.not.lLinear(jS))` (SOLUTE.FOR:85; `lLinear` is set at
   INPUT.FOR:1333 and cleared at INPUT.FOR:1353-1354) is unreachable, and the linear arm at
   SOLUTE.FOR:150 is the one executed.
4. **Per-metal independence.** Each solute owns a separate 16-slot `ChPar` block; the chain
   production slots (`SinkL1'`, `SinkS1'`, `SinkG1'`, written as tokens 8–10 for every material)
   are 0.0, so no solute feeds another. The config states the same: "NS=5, independent solutes (no
   chain)".
5. **Homogeneous top boundary.** With `lWLayer: true` the SELECTOR `cTop` is the pond's own mixed
   concentration, integrated by the engine at HYDRUS.FOR:634,
   $c_{\mathrm{top}} \leftarrow (h_Tc_{\mathrm{top}} + \Delta t\,\mathrm{Prec}\,c_T)/(h_T + \Delta t(\mathrm{Prec}-r_{\mathrm{Soil}}))$,
   a linear homogeneous recursion with $c_T$ from ATMOSPH.IN. Both $c_T$ (all 3650 records) and
   $c_{\mathrm{top}}(0)$ are 0 in every run, so $c_{\mathrm{top}} \equiv 0$ identically; post-pond,
   TIME.FOR:196 overwrites it from the same zero column. The top condition is therefore exactly
   $c = 0$ on inflow, at all times.
6. **Bottom boundary.** `kBotCh = 0` → `D(1) = −1, E(1) = 1, F(1) = 0` (SOLUTE.FOR:823-827), a
   homogeneous zero-gradient condition; `cBot` is never read.
7. **Flow independent of the solute.** Three independent checks:
   * *Config/schema.* `physics` admits only `lTort` (`config.PHYSICS_DEFAULTS`; the loader rejects
     any other key, deliberately, so that no inert look-alike control can exist). No density, no
     salinity, no osmotic key anywhere in the schema.
   * *Input files.* `writers.py` puts hydraulic parameters in SELECTOR.IN Block B, the solute
     parameters in Block F; ATMOSPH.IN carries `Prec/rSoil` as columns distinct from `cTop/cBot`;
     PROFILE.DAT drives flow from `h` and `Mat` and the solute from the `Conc`/`SConc` columns
     (INPUT.FOR node loop: `hNew(n)=hOld(n)` from column 2, concentrations into `Conc`).
   * *Engine.* The only concentration-dependent flow code sits under `if(lDensity)`
     (WATFLOW.FOR:206/240/278, `fRo(1,Conc)`), and `lDensity` is hardcoded `.false.` at
     INPUT.FOR:1696 and read from no input block. The root-uptake osmotic reduction
     (`SINK.FOR:77-80`, requires `Beta > 0` and `lSolRed`) is inert: `rRoot = 0.0` in every
     ATMOSPH.IN record and the root-distribution column is renormalised to 0 when its sum is 0
     (INPUT.FOR:312-319), so the water sink is identically zero.
   * *Archival demonstration.* The production baseline and the no-sludge control differ **only** in
     the sludge-layer solute IC — the control replaces the sludge-interval solid load $\bar p$ by
     the background $\bar q$ (§2.2, correction) — established independently in
     `runs/C4_nosludge_overshoot_20260814.md` §2 and `runs/R1_nosludge_analysis_20260812.md` §2.3:
     ATMOSPH.IN byte-identical; SELECTOR.IN differs in the title line only; PROFILE.DAT differs on
     nodes 1–101 of 251 only). Measured here [C]: `RUN_INF.OUT` differs on exactly 2 of its 3659
     lines — the title (line 2) and the wall-clock timestamp (line 3); every solver record is
     otherwise byte-identical, including TLevel, dt, ItrW, ItrC and ItCum at all 3650 daily marks;
     every column of `T_LEVEL.OUT` has `max|diff| = 0.000e+00`; and the water-balance rows of
     `BALANCE.OUT` (`WatBalT`, `WatBalR`) are identical. A solute-IC change of this kind — a
     different point of the same two-parameter family (§2.2) — does not perturb the flow solution
     or the adaptive time-step sequence anywhere in this archive.

### 2.2 The superposition theorem

**Theorem (two-basis decomposition).** Let $\Omega$ be the layered column and let the flow field
$(\theta(z,t), q(z,t))$ be prescribed, continuous and bounded, and independent of the solute state.
Let $u$ solve
$$\partial_t(\theta c + \rho_bK_dc) = \partial_z\!\left(\theta D(z,t)\,\partial_zc\right) - \partial_z(qc),
\qquad c(\cdot,0) = \varphi,$$
with homogeneous BCs (zero inflow concentration at $z=0$ and zero gradient at $z=L$), where
$\theta, q, D, \rho_b, K_d$ are the prescribed fields. Then the map $\varphi \mapsto c$ is linear:
if $c_1, c_2$ solve the problem with ICs $\varphi_1, \varphi_2$, then $\alpha c_1 + \beta c_2$ solves it
with IC $\alpha\varphi_1 + \beta\varphi_2$.

*Proof.* The operator is linear because every coefficient is independent of $c$ and no term is a
nonlinear function of $c$ or of its derivatives (S1 equilibrium, linear isotherm; no decay, no
sources, no immobile-phase exchange). The boundary conditions are homogeneous and $c$-independent
(§2.1 items 5–6). Substituting $\alpha c_1+\beta c_2$ into the PDE gives
$\alpha(\text{LHS}_1-\text{RHS}_1)+\beta(\text{LHS}_2-\text{RHS}_2)=0$; the initial condition is
$\alpha\varphi_1+\beta\varphi_2$; the boundary conditions vanish term by term. Existence and
uniqueness of the weak solution of the linear parabolic problem (standard, coefficients bounded
measurable, $\theta+\rho_bK_d \ge \theta_r > 0$) make $\alpha c_1+\beta c_2$ *the* solution. $\;\blacksquare$

**Corollary (the design in the brief).** The IC family of the study is
$c(z,0) = C_0^\*\,d_s(z) + C_b\,d_b(z)$ where $d_s$, $d_b$ are the fixed per-unit profiles the
architecture already implements: in `back_converted_theta_s` mode,
$d_s = \rho_{b}\cdot10^{-3}/(\theta_s+\rho_bK_d)\cdot\chi_{\mathrm{sludge}}$ and
$d_b = \rho_{b}\cdot10^{-3}/(\theta_s+\rho_bK_d)\cdot\chi_{\mathrm{peat}\cup\mathrm{sand}}$
(`src/e1/grid.py::build_grid`), which are *linear in the solid-phase input values* by construction.
Hence with run **A** $= (\bar p, 0)$ and run **B** $= (0, 1)$, where $\bar p_i$ and $\bar q_i$ are
the site sludge and background values,
$$c\bigl(z,t;\,C_0^\*,C_b\bigr) = \frac{C_0^\*}{\bar p}\,C_A(z,t) + C_b\,C_B(z,t).$$
Two members of this family are already archived: the production baseline at $(\bar p,\bar q)$ and
the no-sludge control at $(\bar q,\bar q)$. With $\lambda_i := \bar q_i/\bar p_i$ per metal, the
exact consequences are
$$C_{\mathrm{S0}} = C_A + \bar q\,C_B,\qquad
  C_{\mathrm{control}} = \lambda\,C_A + \bar q\,C_B,\qquad
  C_{\mathrm{S0}} - C_{\mathrm{control}} = (1-\lambda)\,C_A .$$

**CORRECTION, 2026-10-02, before P1 — this file previously carried the wrong second relation**
($C_{\mathrm{nosludge}} = \bar q\,C_B$, as if the control zeroed the sludge IC). The no-sludge
control does **not** zero it: `config/e1_s0_nosludge.yaml` sets
`sludge_C0star := background_Cb` element by element — "the ONLY PHYSICAL EDIT" (file header,
lines 11–16; the IC-block comment states it again and lists the removed enrichment ratios) — so the
control's IC is $\bar q\,(d_s+d_b)$, the family point $(\bar q,\bar q)$. File-level proof: in
`runs/S0_nosludge/20260812T082108Z/PROFILE.DAT` the sludge nodes carry the aqueous partition of the
*background* (node 1: Cr 0.02991524, Zn 0.2528363, Ni 0.2271293, Cu 0.04686596, Pb 0.004742583 =
the $\theta_s$ conversion of 30.0 / 26.0 / 12.0 / 8.1 / 15.0 mg/kg), not zero and not the baseline's
source values (Cr 0.02074123, Zn 0.4025932, ...) [C]. Consequently
$C_{\mathrm{S0}} - C_{\mathrm{control}} = (1-\lambda_i)\,C_A$: per metal
$\lambda$ = {Cr 75/52 = 1.44231, Zn 130/207 = 0.62802, Ni 40/119 = 0.33613, Cu 9/19 = 0.47368,
Pb 10/27 = 0.37037} and $1-\lambda$ = {Cr $-0.44231$, Zn $+0.37198$, Ni $+0.66387$,
Cu $+0.52632$, Pb $+0.62963$} [C] — the sign flips for Cr because its sludge interval is *poorer*
than its background. The two archived runs are therefore two equations in the two unknowns
$(C_A,C_B)$, not a test: they cannot by themselves confirm or refute superposition. Once P1's basis
runs exist, they supply the left-hand sides of the recomposition tests of §4 (tests 2–3).

**Where it could fail, quantified as far as the records allow.**

*F1 — numerical nonlinearity through the adaptive time step.* The concern is real in general and
documented in this project: the print-time list enters the step controller as a fixed time and
perturbs the dt sequence (`scripts/byte_identity_gate.py` lines 26–29; `runs/D16_independent_verification_20260812.md`,
R3 note; HYDRUS.FOR:654 and the `call TmCont(..., min(TPrint(PLevel),TPrint1), ...)` at
HYDRUS.FOR:657-659; TIME.FOR:16-20). *(Note on the brief's citation: `runs/W1_bounded_water_supply_20260816.md`
§3.2 does **not** discuss the dt sequence — its §3.2 is the config byte-comparison. The statement
lives in the two sources just named; this is a provenance correction, not a contradiction.)* It does
**not** bite here, for a structural reason: the step size is chosen from
`dtMax = amin1(dtMaxW, dtMaxC, dtInit, dtOpt)` (TIME.FOR:9), where `dtMaxW`/`dtOpt` come from the
water flow (Picard counts, print times), and `dtMaxC` is the solute Courant/Péclet limit computed
from $\Delta x$, the flow velocity $v$, the retardation $R$ and the Péclet/Courant numbers
(SOLUTE.FOR:121, 995, 999) — **none of these depends on $c$**. Since the flow solution is itself
$c$-independent (§2.1 item 7), runs A and B share one dt sequence, and the discrete operator is one
fixed linear map per metal. The archival bit-identity of `RUN_INF.OUT` under an IC change (§2.1
item 7) is a direct demonstration on this model. *Residual risk:* the study's own A/B
`RUN_INF.OUT` files should still be compared; if the sequences differ, the perturbation is bounded
by C5's measured effect of a dt-sequence change: cumulative flux $3.3\times10^{-5}$ relative,
cumulative solute outflow $\le 3.1\times10^{-4}$, observation concentrations $\le 10^{-2}$ relative
(only where concentrations are $\le10^{-6}$ mg/L), and a single instantaneous day ($t=183$ d) up to
15 % (`runs/C5_D11_solver_provenance_20260812.md` §4.4, §4.5, §4.7).

*F2 — mass-balance error floors.* `CncBalT` is the engine's own error diagnostic, not a feedback,
but it sets the resolution at which any superposition residual is measurable. At $t=182$ d,
production baseline [A from `runs/W1_tpond_20260816/analysis/W1_sweep_full.csv`, row
$T_{\mathrm{pond}}=182$, $t=182$]: $\lvert\texttt{CncBalT}\rvert$ = 0.0829 (Cr), 0.1963 (Zn), 0.0905 (Ni),
0.0602 (Cu), 3.58e-5 (Pb) g m$^{-2}$, i.e. **2.92 / 8.02 / 8.05 / 7.88 / 0.0025 %** of the peat
initial inventory. The A/B comparison must therefore be made in absolute inventory units, not on
the pct scale: run A has *zero* peat initial inventory by construction, so its pct-scale floor does
not exist. (The pct-scale floors of the study's own runs must be recomputed from their
`BALANCE.OUT`; they are scale-invariant only to the extent the error is proportional to the
transported mass — established for Zn/Ni/Cu, not established for Cr/Pb, whose errors are
noise-dominated rather than convergent, per `runs/E2_independent_verification_20260812.md`.)

*F3 — engine arithmetic.* The transported state is stored in default single precision
(`Conc(jS,i) = amax1(sngl(F(i)), 0.)`, SOLUTE.FOR:151 — the band solution `B,D,E,F,t` is double
precision, SOLUTE.FOR:23/762), and the baseline takes 81 202 accepted steps. The arithmetic is
deterministic (a same-inputs rerun is bit-identical, `runs/C5_D11_solver_provenance_20260812.md`
§4.2), so the map is a fixed, exactly reproducible function; but its *deviation from exact
linearity* — rounding that depends on the values — is not measured by anything in this repository.
**UNVERIFIED** without a third engine run; note this is a different statement from the project's
established finding that the observed `CncBalT` failures are not a single-precision *reporting*
artefact (`runs/E2_D18_absolute_mass_balance_20260812.md`).

*F4 — the positivity clamp.* SOLUTE.FOR:151 applies `max(F,0)` on the linear branch (plus a
$<10^{-30}$ denormal cleanup) — the only structurally nonlinear operation on the solution path. If
it fires in one run and not in another, linearity fails exactly there. Evidence it is inactive:
(i) the numerical-dispersion study measured **zero undershoot** for this production scheme
(`runs/E1_numerical_dispersion_20260812.md` §0); (ii) both archived runs' `NOD_INF.OUT` fields
contain **no negative value and no exact zero** at any print time for any metal [C], including Ni
tails down to $3.5\times10^{-16}$ mg/L that a firing clamp would have pinned to 0.0. Caveat: seven
print times out of ~81 000 steps. Between print times: **UNVERIFIED**.

*F5 — the study's runs must share everything else.* Since the decomposition is exact only if the
two basis runs share the dt sequence, the print-time list, the solver flags and the flow inputs,
the basis runs must differ in nothing but `initial_conditions.solute_solid_phase_mg_per_kg` (and
the descriptive strings). The project's own generators carry this pattern (`scen_make_configs.py`
regenerates the self-check tables whenever physics changes — here no physics changes, so the
tables are legitimately unchanged; but the loader's D39 guard compares `r_aqueous_expected`
against `solid_phase` inputs, so a changed IC requires a regenerated
`initial_conditions.aqueous_expected_mg_per_L`, and forgetting it makes the config refuse to
load — a fail-safe, not a hazard).

### 2.3 The reported quantity, and which inputs matter

**The functional.** Follow the archived convention (`runs/W1_tpond_20260816/analysis/w1_analyse.py`
and `runs/S0_nosludge/20260812T082108Z/analysis/R1_decompose.py` use the same one): the
depth-mean aqueous concentration over the peat nodes,
$$M_t[c] = \frac{1}{z_{\mathrm{last}}-z_{\mathrm{first}}}\int_{\mathrm{peat}} c(z,t)\,dz
\quad\text{(trapezoid over the peat node mask)},$$
normalised by the metal's own initial background, $b_i(q) = q\,a_i$ with
$a_i = \rho_{b,\mathrm{peat}}\,10^{-3}/(\theta_{\mathrm{basis}}+\rho_{b,\mathrm{peat}}K_{d,i}10^{-3})$
[mg L$^{-1}$ per mg kg$^{-1}$], the per-unit conversion `grid.build_grid` applies (a single number
in the $\theta_s$ mode of the archival configs; in `back_converted_theta_ic` mode it is the
depth-mean of the per-unit profile, and the algebra below is unchanged because the whole profile
still scales with $q$). Define
$$P_i \;=\; 100\,\frac{M_{182}[c_i]}{b_i(q)}.$$
Writing run A's and run B's outputs as $C_A, C_B$, the corollary of §2.2 gives
$M_{182}[c_i] = (C_0^\*/C_0^{\star})\,M_{182}[C_{A,i}] + C_b\,M_{182}[C_{B,i}]$, hence

$$\boxed{\;P_i \;=\; f_{s,i}\,\frac{C_0^\*_i}{C_{b,i}} \;+\; f_{b,i}\;}\qquad
  f_{s,i} = \frac{100\,M_{182}[C_{A,i}]}{C_0^{\star}_i\,a_i},\qquad
  f_{b,i} = \frac{100\,M_{182}[C_{B,i}]}{a_i}.$$

**Checks of the definition.** At $t=0$: $M_0[C_A]=0$ (run A has zero peat IC) and
$M_0[C_B]=a_i$ (run B has $q=1$), so $f_b(0) = 100\,a_i/a_i = 100$ % — every run starts at exactly
100 % of its own background, as it must. **$f_{b,i}$ is exactly run B's own reported pct at
$t=182$ d** (run B's normaliser is $1\cdot a_i$), so one of the two coefficients is read directly
off an output the study already has. $f_{s,i}$ needs run A's field divided by
$C_0^{\star}_i a_i$; run A is *not* the archived baseline (which carries the site background), so
$f_s$ cannot be taken from the archive and must come from the new run.

**What this implies about the inputs.**

* Only the **ratio** $C_0^\*/C_b$ matters. Scaling both inputs by $\lambda$ scales the whole
  solution by $\lambda$ and the normaliser by $\lambda$; $P_i$ is invariant. Hence, per metal, one
  basis pair replaces a two-dimensional IC space.
* The individual values $C_0^\*$ and $C_b$ matter **only** through the ratio — provided, as here,
  the normalisation is by the metal's *own* background ("as % of its own $C_b$", the brief and the
  archived convention). If instead every run were normalised by a *fixed* (site) background, $P$
  would be affine in $C_0^\*$ and $C_b$ separately, and the ratio-only statement would fail. This
  convention dependence travels with the claim.
* Everything else — geometry, Kd, dispersivity, flow forcing — is frozen per parameter point, and
  the identity is per metal (no chain coupling, §2.1 item 4).
* The same derivation holds verbatim for any **linear** functional of $c$: the theta-weighted
  inventory $M^{\mathrm{inv}}_t[c] = \int_{\mathrm{peat}}(\theta+\rho_bK_d10^{-3})\,c\,dz$, a point
  value at a fixed depth, a whole-column integral — only the two coefficients change. So the
  decomposition does not depend on which of these the study ultimately reports, only on the
  functional being linear in $c$ and the normaliser being $\propto q$.

---

## 3. Assumption status summary

| claim | assumption | status |
|---|---|---|
| 1 | closed form = `w1_analyse.py` formula | **exact** (algebra; §1.1 Step 4) |
| 1 | five archived numbers reproduced | **exact** bit-for-bit via the project path; rational-arithmetic match with one 1-ulp residue on Ni (§1.2) |
| 1 | S1, S2, S4, single-class stack | **exact** in `config/e1_s0.yaml` |
| 1 | S3c constant $\theta$ | **measured true** in the ponded phase (sludge exactly $\theta_s$, peat 0.84959); **bounded** elsewhere by $-0.58125$ m ($\theta_r$ floor), $-0.21928$ m at the $h=-3.3$ m probe |
| 1 | S5 no dispersion | **false** in the model; the deviation is quantified by the archive (onset 0.64–0.90 of $W_{\mathrm{adv}}$ for Ni/Zn/Cu — Cr 0.15 is dilution; completion $\le1.58$–$1.74\,W_{\mathrm{adv}}$, upper bounds) |
| 1 | $W^\*$ under a coarser grid | **UNVERIFIED** (needs the engine); the identity itself is grid-free |
| 1 | S2 "Cr is strippable" | arithmetic **verified** (25.28375 m exact); inference **necessary-only**, lag transfer is a hypothesis; S2 has never been run |
| 2 | linearity of the operator and BCs | **verified** in config, writers, grid and engine source (§2.1 items 1–6) |
| 2 | flow independent of the solute | **verified** in code and schema; **demonstrated** by the bit-identical `RUN_INF.OUT`, `T_LEVEL.OUT` water columns and `BALANCE.OUT` water rows of the two archived runs that differ only in the sludge IC |
| 2 | superposition theorem | **proved** (§2.2) for the IBVP and for the discrete linear map |
| 2 | dt sequence independent of $c$ | **verified structurally** (no $c$ in TIME.FOR/SOLUTE.FOR step control) and **demonstrated** on the archive; the A/B `RUN_INF.OUT` comparison is still owed |
| 2 | mass-balance floors | **measured**: 2.92/8.02/8.05/7.88/0.0025 % of $M_{\mathrm{peat}}(0)$ at $t=182$ d, production baseline |
| 2 | single-precision deviation from linearity | **UNVERIFIED** (needs a third IC point) |
| 2 | positivity clamp | **structurally nonlinear**; **shown inactive at the 7 print times** of both archived runs; **UNVERIFIED** between print times |
| 2 | $P_i = f_s(C_0^\*/C_b) + f_b$ | **derived**; $f_b$ = run B's own pct; $f_s$ from run A |
| 2 | recomposition to the archive ($C_A$, $C_B$ measured) | **specified for P1, not yet run**: $C_{\mathrm{S0}} = C_A + \bar q\,C_B$ and $C_{\mathrm{control}} = \lambda\,C_A + \bar q\,C_B$, per metal, node-by-node; coefficients corrected 2026-10-02 (§2.2, §4 tests 2–3) |

---

## 4. What would falsify each claim (tests to run, in order of cost)

1. **Claim 1, sanity re-derivation.** Re-run the six-line computation of §1.2 from
   `config/e1_s0.yaml` and compare to `runs/W1_tpond_20260816/analysis/W1_crossings.json`. Already
   done here; any mismatch means the config or the archive moved.
2. **Claim 2, recomposition to the archived baseline (needs both basis runs).** With $C_A$ and
   $C_B$ *measured* by the P1 basis runs, the archived production baseline must satisfy, per metal
   and node-by-node at every print time, within the floors of §2.2 F2:
   $C_{\mathrm{S0}}(z,t) \overset{?}{=} C_A(z,t) + \bar q_i\,C_B(z,t)$.
   This is the additivity half of the claim against an independent third point. If the study's base
   config differs from `config/e1_s0.yaml` in print times or solver flags, the comparison inherits
   the C5 dt-sequence bound (§2.2 F1) instead of bit-level exactness.
3. **Claim 2, recomposition to the archived no-sludge control (needs both basis runs).** The
   archived control must satisfy, per metal — its coefficient $\lambda_i = \bar q_i/\bar p_i$
   differs per metal — and node-by-node:
   $C_{\mathrm{control}}(z,t) \overset{?}{=} \lambda_i\,C_A(z,t) + \bar q_i\,C_B(z,t)$.
   Per metal $\lambda_i$ = 75/52, 130/207, 40/119, 9/19, 10/27 (Cr…Pb) [C]. A disagreement beyond
   the floors refutes the decomposition.
   **These two recomposition identities, with the coefficients as corrected in §2.2, are what P1's
   acceptance must implement.** (An earlier version of this record proposed two cheaper tests —
   comparing run B's pct with the control's, and requiring $C_A = C_{\mathrm{S0}} -
   C_{\mathrm{control}}$ — both of which are invalid: they assume the control carries only the
   background IC in the peat, whereas it carries the background in the *sludge* interval too, so
   $C_{\mathrm{S0}} - C_{\mathrm{control}} = (1-\lambda_i)C_A$, not $C_A$.)
4. **Claim 2, third IC point.** Any $(C_0^\*,C_b)$ not on the two basis rays — e.g. the site pair
   itself, which the archived baseline supplies — must satisfy
   $P_i = f_{s,i}(C_0^\*/C_b) + f_{b,i}$ within the floors.
5. **Claim 2, solver check.** Compare `RUN_INF.OUT` of runs A and B: TLevel, dt and ItCum must be
   identical at every daily mark (they were for the archived IC-change pair).
6. **Claim 2, clamp check.** Scan A/B `NOD_INF.OUT` (and, if available, denser output) for exact
   0.0 or negative concentrations in the sludge/peat where the linear prediction is positive.
7. **Claim 1, S2 prediction.** Run `config/e1_s2.yaml` (never run), compute the peat pct curve with
   its own floors, and compare the Cr crossing with the 25.28375 m threshold and with the transferred
   lag bound of $\approx44$ m.

---

## 5. Provenance and reproduction

All computations in this record were executed read-only from the repository root with
`PYTHONIOENCODING=utf-8 python - <<'EOF' … EOF` (no file written). Inputs opened:
`config/e1_s0.yaml`, `config/e1_s2.yaml`,
`runs/W1_tpond_20260816/analysis/W1_crossings.json`,
`runs/W1_tpond_20260816/analysis/W1_sweep_full.csv`,
`runs/W1_tpond_20260816/analysis/w1_analyse.py` (read, not executed),
`runs/S0/20260730T102612Z/{NOD_INF,T_LEVEL,RUN_INF,BALANCE}.OUT`,
`runs/S0_nosludge/20260812T082108Z/{RUN_INF,T_LEVEL,BALANCE}.OUT`,
`engine/src/{INPUT,HYDRUS,TIME,SOLUTE,WATFLOW,SINK}.FOR`, `src/e1/{config,grid,writers,checks}.py`,
`scripts/{doc_consistency_gate,byte_identity_gate}.py`, and the reports
`runs/W1_bounded_water_supply_20260816.md`, `runs/C5_D11_solver_provenance_20260812.md`,
`runs/D16_independent_verification_20260812.md`, `runs/E1_numerical_dispersion_20260812.md`,
`runs/E2_D18_absolute_mass_balance_20260812.md`, `runs/C4_nosludge_overshoot_20260814.md`,
`runs/R1_nosludge_analysis_20260812.md`.

Key console output (condensed; the full transcript is reproducible by the commands below):

```
=== (1) project code path vs archived JSON, bit-for-bit ===
  Cr  script=246.90875  archived=246.90875  equal==True
  Zn  script=25.28375   archived=25.28375   equal==True
  Ni  script=12.971250000000001  archived=12.971250000000001  equal==True
  Cu  script=42.52125   archived=42.52125   equal==True
  Pb  script=778.80875  archived=778.80875  equal==True
=== (2) exact rational arithmetic ===
  A = sum_j L_j*theta_s,j = 527/800 = 0.65875
  C = sum_j L_j*rho_b,j/1000 = 197/800 = 0.24625
  Cr W_exact=197527/800 (float 246.90875)  == archived: True
  Zn W_exact=20227/800  (float 25.28375)   == archived: True
  Ni W_exact=10377/800  (float 12.97125)   == archived 12.971250000000001: False (1.000 ulp)
  Cu W_exact=34017/800  (float 42.52125)   == archived: True
  Pb W_exact=623047/800 (float 778.80875)  == archived: True
=== RUN_INF.OUT, S0 vs S0_nosludge (IC change only) ===
  3659 lines each; differing line numbers [2, 3] of 3659  (headers only)
=== T_LEVEL.OUT water columns, S0 vs S0_nosludge ===
  all 22 columns: max|diff| = 0.000e+00  (3650 rows)
```

**Gate.** `python scripts/doc_consistency_gate.py` from the repository root: **0 FAIL, GATE PASSED**
(exit 0) before and after this file was added. All 60 backticked paths in this file resolve and it
contributes no FAIL and no WARN; the residual WARN findings are pre-existing dated notices and
archival dead links in other documents (`runs/` reports and the ledger).

---

## 6. Limits of this record

1. **No engine run.** Every dynamical statement is either read from the archive or argued from the
   source. The numerical-linearity residual (F3), the between-print-time clamp behaviour (F4) and
   the coarse-grid $W^\*$ (Claim 1c) are **UNVERIFIED** here and are stated as such.
2. **The brief's two internal cross-references were corrected, not confirmed.**
   `runs/W1_bounded_water_supply_20260816.md` §3.2 does not contain the print-time/dt-sequence
   statement (it is a config byte-comparison); the statement lives in `scripts/byte_identity_gate.py`
   (lines 26–29) and `runs/D16_independent_verification_20260812.md` (R3 note). And the brief's
   closed form matches `w1_analyse.py` **only** because that script's $\theta$ is $\theta_s$ and
   both stack layers are in the organic Kd class; the record follows the script, as instructed.
3. **"1.58–1.74" is an upper-bound range**, not a measured range: it is Zn's and Ni's clamped
   $W^\*/W_{\mathrm{adv}}$; the hard brackets are 1.40–1.60, 1.56–1.75 and 1.43–1.66 for Zn, Ni,
   Cu. Quoting it without "$\le$" would overstate the archive.
4. **This record does not validate the study's basis runs**, which do not exist yet. It states the
   theorem they rely on, the conditions they must satisfy, and the tests that would falsify them.
5. **Correction history.** 2026-10-02, before P1: §2.2 and §4 of this file previously treated the
   archived no-sludge control as the family point $(0,\bar q)$; it is $(\bar q,\bar q)$ — the full
   correction notice, with the file-level proof, stands in §2.2, and the two recomposition tests
   that replace the invalid ones are §4 tests 2–3. §1 (the displacement threshold) and the
   flow-independence demonstration of §2.1 item 7 are unaffected by the correction.
