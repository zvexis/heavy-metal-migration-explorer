# Model specification — HYDRUS-1D transient screening model

This document describes the transient one-dimensional water-flow and solute-transport model behind the archived HYDRUS-1D 4.08 runs in this repository. It is a reader-facing specification of the actual engine model, not a new calibration. The adopted baseline is `config/e1_s0.yaml`; the certified baseline anchor is runs/anchors/S0/ (config and record). The closed-form advective-flush certificate exposed by the app is a separate analytic screening bound; it is not the transient model described here.

## 1. Domain and sign convention

The model is one vertical column beneath one basin. Depth `z` is positive downward from the top of the placed sludge (m). The three homogeneous layers are:

- sludge (placed sapropel): `0 ≤ z ≤ 0.50 m`;
- peat (peaty-humic horizon): `0.50 < z ≤ 0.775 m`;
- sand: `0.775 < z ≤ 1.50 m`.

The hydraulic properties are piecewise constant in each layer; contact nodes are assigned to the shallower material. At a material contact the pressure head `h` and the water flux `q` are continuous, while the volumetric water content `θ` may jump; aqueous concentration `C_i` and total solute flux are continuous at the contacts, while `s_i` and `R_i` may jump. The bottom `z = 1.50 m` is 1.0 m below the original soil surface. No parameter is fitted to site data.

## 2. Water-flow model

Let `h(z,t)` be pressure head (m; `h < 0` in unsaturated material and `h ≥ 0` at or below the water table), `θ(h)` volumetric water content, `K(h)` hydraulic conductivity (m d⁻¹), and `q` the Darcy flux positive downward (m d⁻¹). The mixed-form Richards equation and the Darcy–Buckingham flux are:

```
∂θ(h)/∂t = ∂/∂z [ K(h) ( ∂h/∂z − 1 ) ]
q = −K(h) ( ∂h/∂z − 1 )
```

The van Genuchten–Mualem closure is:

```
θ(h) = θr + (θs − θr) Se
Se = [ 1 + |α h|^n_vg ]^−m    for h < 0;    Se = 1    for h ≥ 0
m = 1 − 1/n_vg
K(h) = Ks Se^ℓ [ 1 − ( 1 − Se^(1/m) )^m ]^2
ℓ = 0.5
```

Here `θr` and `θs` are residual and saturated water contents, `α` (m⁻¹) is the inverse air-entry scale, `n_vg` is the pore-size-distribution shape index, `Ks` is saturated conductivity and `ℓ` is the Mualem pore-connectivity exponent. At `h ≥ 0`, `Se = 1` and `K = Ks`.

The initial pressure head is hydrostatic: `h(z,0) = z − L`, with `L = 1.50 m`; it is flux-free and reaches `h = 0` at the water table.

For water flow the top boundary is a prescribed ponding head `h(0,t) = h_pond` for `0 ≤ t ≤ T_pond`; in HYDRUS-1D it is encoded as an atmospheric boundary with a surface water layer, with a ponded precipitation supply `q_pond = 0.65 m d⁻¹` maintaining the surface layer. For `t > T_pond` (the prescribed ponding interval, not a modelled drain-out event) the top boundary switches to a prescribed downward net infiltration flux `q(0,t) = q_post`; no evaporation is represented. The bottom boundary is fixed-head at the water table, `h(L,t) = 0`, and water leaves at that boundary.

## 3. Solute-transport model

Five metals are transported separately: Cr, Zn, Ni, Cu and Pb. For metal `i`, let `C_i(z,t)` be aqueous concentration (kg m⁻³), `s_i` sorbed mass per unit dry solid mass (kg kg⁻¹), `ρ_b` dry bulk density (kg m⁻³), `D_i` the hydrodynamic dispersion coefficient, `K_d,i` the distribution coefficient (L kg⁻¹) and `λ_i^w` the dissolved-phase first-order decay constant (d⁻¹); the sorbed phase does not decay. The conservative transport equation is:

```
∂(θ C_i + ρ_b s_i)/∂t = ∂/∂z ( θ D_i ∂C_i/∂z ) − ∂/∂z ( q C_i ) − λ_i^w θ C_i
```

with linear equilibrium sorption, retardation and dispersion:

```
s_i = ( K_d,i / 1000 ) C_i
R_i = 1 + ρ_b ( K_d,i / 1000 ) / θ
θ D_i = α_L |q| + θ D_m,i τ(θ)
τ(θ) = θ^(7/3) / θs^2
λ_i^w = 0
```

`α_L` (m) is the longitudinal dispersivity, `D_m,i` (m² d⁻¹) is the free-water molecular diffusion coefficient and `τ` is the Millington–Quirk tortuosity factor. The divisor 1000 converts `K_d,i` from L kg⁻¹ to m³ kg⁻¹ when `C_i` is in kg m⁻³. The dissolved-phase decay rate is zero for all five metals, so no decay sink is active; the sorbed phase does not decay. The model has no immobile water and no non-equilibrium sorption; all equilibrium sorption sites are mobile (`frac = 1`).

## 4. Initial concentrations and solute boundary conditions

The solid-phase sludge concentration `C0*` and soil background `Cb` (mg kg⁻¹) are converted to aqueous-equivalent initial concentrations at linear equilibrium using the saturated water content `θs` of the adopted baseline:

```
C_i^aq = 10^−6 ρ_b C_i^s / ( θs + ρ_b K_d,i / 1000 )      (kg m⁻³)
```

where `C_i^s = C0*_i` in the 0.50 m sludge layer and `C_i^s = Cb,i` in both the peat and sand soil layers. The equivalent in mg L⁻¹ is `10^−3 ρ_b C_i^s / (θs + ρ_b K_d,i/1000)`. `θs` is the archived baseline's conversion basis. Because the initial head is hydrostatic, `θ(z,0)` is below `θs` above the water table; the realised initial total inventory is the nominal solid-phase total multiplied by `(θ(z,0) + ρ_b K_d,i/1000)/(θs + ρ_b K_d,i/1000)`, not its equilibrium equivalent at the realised water content. The archived day-0 endpoint retains the `θs` basis. The baseline sludge starts from the solid-phase `C0*` values; the R=1 background-sludge control (runs/anchors/S0_nosludge/) keeps all hydraulics and sets `C0* = Cb` so that it isolates the source-concentration effect only.

At the top (`z = 0`) the solute boundary is a third-type (Cauchy) total-flux condition with clean inflow:

```
[ −θ D_i ∂C_i/∂z + q C_i ] at z = 0 = q(0,t) C_in,i(t),    C_in,i = 0
```

At the bottom (`z = L`) the concentration gradient is zero (zero-gradient advective outflow):

```
∂C_i/∂z at z = L = 0
```

## 5. Adopted baseline parameters

These are the single adopted values of the baseline S0, the values run in the archived engine simulation. Slashes in `Adopted value` follow the order in `Layer(s)`. A dash in the range column means the quantity was not a sampled axis of the 38-axis envelope; fixed sand hydraulic values come from the Carsel–Parrish sand class. Source classes: A = adopted assumption, L = verified published value, L~ = adopted value inside a published range, S+ = supplied in the D. Paliulis consultation of 11 July 2026 and not necessarily a measured site value.

| Parameter (unit) | Adopted value | Layer(s) | Sampled range (Table A3) | Source class |
|---|---|---|---|---|
| Layer thickness (m) | 0.50 / 0.275 / 0.725 | sludge / peat / sand | 0.2–1.0; 0.1–0.4; derived | A1; A2; derived |
| θr (–) | 0.10 / 0.10 / 0.045 | sludge / peat / sand | 0.05–0.15; 0.05–0.15; — | A (A6); A (A20); L (A8) |
| θs (–) | 0.85 / 0.85 / 0.43 | sludge / peat / sand | 0.80–0.90; 0.83–0.93; — | A (A6); L~ [28]; L (A8) |
| α (m⁻¹) | 1.0 / 1.3 / 14.5 | sludge / peat / sand | 0.5–2.0; 0.65–2.6; — | A (A6); A (A7); L (A8) |
| n_vg (–) | 1.30 / 1.40 / 2.68 | sludge / peat / sand | 1.15–1.45; 1.25–1.55; — | A (A6); A (A7); L (A8) |
| Ks (m d⁻¹) | 0.65 / 0.30 / 7.128 | sludge / peat / sand | 0.05–0.65; 0.009–24; — | A (A5); A (A19); L (A8) |
| ρ_b (kg m⁻³) | 300 / 350 / 1500 | sludge / peat / sand | 150–600; 150–600; 1300–1700 | A (A16); A (A17); A (A18) |
| Mualem ℓ (–) | 0.5 | all layers | — | fixed Mualem value |
| K_d,organic (L kg⁻¹) | Cr 1000; Zn 100; Ni 50; Cu 170; Pb 3160 | sludge and peat (shared) | Cr 100–10000; Zn 10–1000; Ni 5–500; Cu 10–3000; Pb 500–20000 | A (A10) |
| K_d,sand (L kg⁻¹) | Cr 100; Zn 10; Ni 5; Cu 17; Pb 316 | sand | Cr 10–1000; Zn 1–100; Ni 0.5–50; Cu 1–300; Pb 50–2000 | A (A9) |
| C0* (mg kg⁻¹) | Cr 20.8; Zn 41.4; Ni 35.7; Cu 17.1; Pb 40.5 | sludge | — | S+; Table 1 / thesis Table 4.1 [25] |
| Cb (mg kg⁻¹) | Cr 30; Zn 26; Ni 12; Cu 8.1; Pb 15 | peat and sand | — | S+ (LAND 20-2005 values [21]) |
| α_L (m) | 0.05 | all layers | 0.01–0.2 | A (A12) |
| D_m (m² d⁻¹) | 6.05 × 10⁻⁵ | all solutes | 5.1 × 10⁻⁵–9.8 × 10⁻⁵ | A (A21); adopted assumption |
| λ_w (d⁻¹) | 0 | all solutes | — | dissolved-phase decay; sorbed phase does not decay |
| T_pond (d) | 182 | top boundary | 2–183 | A (A3) |
| h_pond (m) | 0.05 | top boundary | 0–0.3 | A (A15) |
| q_pond (m d⁻¹) | 0.65 | top precipitation during ponding | 0.05–0.65 | S+ (A5) |
| q_post (m d⁻¹) | 0.00055 | top boundary after T_pond | 0.000275–0.0011 | A (A4) |
| Water-table depth below original surface (m) | 1.0 | bottom boundary | 0.7–1.3 | S+; confirmed 28 December 2026 as chosen scenario geometry, not a measured depth |
| Domain length L (m) | 1.50 | all layers | — | derived; 1.0 m below original surface |
| T_max (d) | 3650 | simulation horizon | — | fixed |
| Initial pressure head (m) | h(z,0) = z − 1.50 | all layers | — | hydrostatic, flux-free |
| Initial aqueous concentration (kg m⁻³) | C_i^aq = 10⁻⁶ ρ_b C_i^s/(θs + ρ_b K_d,i/1000) | sludge: C0*; peat and sand: Cb | — | linear-equilibrium back-conversion |

The sampled envelope axes are in `envelope/parameter_envelope.yaml` and data/envelope.json; their manuscript table is Table A3. Sand hydraulics are one discrete published sand class (`sand_vg_class`), not five numeric sampled axes, and the engine ensemble fixes the Sand member. Some other baseline values (`ℓ`, initial concentrations, `T_max`, and the domain length) are fixed rather than sampled. The exact 38-axis ranges are reproduced there, not in this table. `q_pond` is the ponded precipitation supply, not the emergent infiltration flux.

## 6. Numerical solution and verification status

HYDRUS-1D 4.08 solves the Richards and transport equations by finite elements with adaptive time stepping. For the adopted baseline the settings are:

- reference grid: 251 nodes; `dz = 0.005 m` from the surface to `z = 1.0 m`, and `dz = 0.01 m` below;
- adaptive time stepping: `dt_init = 1e−4 d`, `dt_min = 1e−7 d`, `dt_max = 0.061 d`; print times 2, 8, 30, 182, 365 and 3650 d;
- water solver: `MaxIt = 10`, `TolH = 1.0 m`, `TolTh = 0.001`;
- solute solver: Crank–Nicolson weighting `Epsi = 0.5`, Galerkin finite elements without upstream weighting (`lUpW = false`), no artificial dispersion (`lArtD = false`), `PeCr = 2.0` as a time-step limiter; the linear-isotherm iteration controls are `MaxItC = 0` and `cTolA = cTolR = 0`.

These are the adopted settings in `config/e1_s0.yaml`, not a claim that every value is the HYDRUS-1D code default. The water-solver tolerances are inherited from the project's earlier benchmark and are loose relative to the HYDRUS manual's recommendations; an archived tightening test in a saturated high-connection case returned outputs identical to six significant figures, but that check is not a guarantee for the present baseline.

What the numerical checks do and do not establish:

- **Grid refinement (water flux only).** At the adopted baseline S0 only (κ = 0), space and time were refined together at 251, 501 and 1001 nodes (ratio 2). For the median emergent ponded water flux, the observed order is 0.88 (0.8845 unrounded) and the grid-convergence index on the finest level is 0.11% (0.1142% unrounded). Three levels are one fewer than the four spacings required for formal GCI certification; the GCI belongs to the flux and does not transfer to a concentration, an index or a per-metal field. No per-metal discretisation-error estimate exists, and no GCI is claimed for other connection-sweep cases or for the 18-axis engine ensemble.
- **Anchor reproduction.** The adopted point reproduces the archived baseline: `ATMOSPH.IN`, `PROFILE.DAT`, `A_LEVEL.OUT` and the five solute outputs are byte-identical. The remaining numeric columns agree to printed precision; the only differences are run headers/timestamps, one elapsed-time record and 14 uninitialised `Sorb` cells (Ni, Cu at node 251) that no result column uses.
- **Absolute solute mass-balance gate.** The criterion is `max_t |CncBalT_i(t)| ≤ 10−3 M_col,i(0)` over the printed times (six nonzero times per run), where `M_col,i(0)` is the whole-column initial inventory. Only Pb passes: overshoot factors 0.355 (baseline) and 0.4126 (R=1 control), both at or below the threshold of 1. Cr 3.0251/2.9166, Zn 5.4088/5.7902, Ni 4.7720/5.8508 and Cu 5.6806/6.0385 fail baseline/control. Pb's printed path is non-monotone, so the pass is over printed times only; the other four metals are numerically unconverged and are not interpreted.
- **Linearity acceptance (not used for inference).** The literal planned criterion fails 29 of 52 scored cells; the coefficient-weighted variant without the printed-precision term also fails. The criterion amended with a coefficient-weighted mass-balance floor and a printed-precision term passes all 52 and the 52 scaling controls. The amendment is post hoc and has no prospective acceptance record, so no fit-derived direction, ratio or linearity result is used.
- **Geometry admissibility.** This is an engine/grid and observation-node gating restriction with an over-strict coarse-grid breakpoint check, not a physical exclusion. The frozen grid cannot represent every sampled `(sludge, peat)` thickness combination: 32.78% of the 9,821 enumerated 0.005 m lattice points in that box are excluded (6,602, or 67.22%, admissible). Every engine-side fraction is a statement about the admissible subspace (18-axis engine subspace versus the 38-axis sampled envelope), not about the full envelope; the analytic 38-axis bound is unaffected.
- **No field validation.** No hydraulic or sorption property of the site was measured; no parameter was calibrated. These are numerical verification checks only, not validation against field concentrations and not a site prediction.

The full ensemble report is `runs/ENS_robustness_20261002.md`; the grid-convergence study is summarised above. Tables in the associated manuscript carry the same values and limits.

## 7. Where the model can be inspected

- `config/e1_s0.yaml` — complete adopted baseline configuration, including provenance and solver settings.
- `envelope/parameter_envelope.yaml` and data/envelope.json — the 38 sampled axes, adopted values, ranges, sampling scales and source classes.
- `src/e1/` — the model package: configuration loader and checks, grid and initial-condition back-conversion, HYDRUS input writers, parsers and record schema. `src/e1/writers.py` writes `SELECTOR.IN`, `PROFILE.DAT` and `ATMOSPH.IN`; `src/e1/grid.py` builds the grid and initial condition; `src/e1/checks.py` contains the self-validation checks.
- `scripts/exact_run.py` — run one parameter point through a user-built HYDRUS-1D 4.08; the engine itself is not distributed here (GPL-3.0, see NOTICE.md).
- runs/anchors/S0/ and runs/anchors/S0_nosludge/ — config and compact record for the certified baseline and R=1 control runs (engine outputs are not shipped).
- `runs/ENS_robustness_20261002.md` — archive-wide robustness report; `app/` exposes the analytic layer and the archived records.

`README.md` gives the engine build and exact-run commands. No files outside this model-only tree were used to produce this document.

## 8. Limits

This is an uncalibrated, conditional screening model with a three-layer, one-dimensional geometry. Its parameter ranges are stated scenarios, not probability distributions; the finite Sobol sample has no integration-error estimate, and the engine-side fractions apply only to the admissible geometry subspace. The transient comparison is usable only for Pb at the adopted point and only over printed times; four metals fail the absolute mass-balance gate. The linearity amendment is post hoc and no fit-derived result is used. Field values are total digests, while the modelled endpoint is an aqueous pore-water concentration normalised to its own day-0 mean, so the two are not comparable. No claim here is a calibrated prediction, a probability or a substitute for site measurements.
