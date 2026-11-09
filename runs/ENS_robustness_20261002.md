# ENS robustness report --- the engine-validated retention region, its boundary, and the direction model

Scope: phase P2 of the approved plan (the plan file lives outside both
repositories; the design it executes is frozen in
`runs/ENS_P1_design_20261002.md`, cited here as "the design record"). No
engine run was made in preparing this report. Every value below is read from
the archived workspaces, the harvested records and the machine-readable
artefacts, and every number in this file is re-derived from those artefacts by
`scripts/ens_report_gate.py`, which fails on any number it cannot reproduce.
Console transcripts: `<machine-local path>`,
`<machine-local path>`, `<machine-local path>`.

## How to read every claim here: two branches, never one number

Two different populations appear in this report, and they MUST NOT be reported
as one number:

* the **analytic certificate region** --- closed form, engine-free, over the
  full envelope sampled by the fixed sampler;
* the **engine-validated region** --- measured on the runs, over the ensemble
  subspace with the two `theta_s` axes fixed at their adopted values and the
  geometry restriction of the admissibility rule applied.

The first is a statement about the envelope as sampled; the second is a
statement about the projected subspace the frozen grid can represent. They
have different axis counts (in the geometry table below) and different
population semantics. Every fraction in this report states the population it
is computed over. The sharpness fraction columns under S2 are neither of the
two region measures: they are sign-consistency rates over the basis runs, an
engine-side diagnostic defined in that table. The analytic certificate is
never presented as a measurement and the engine region is never presented as
covering the envelope.

## Scope and state

The run index holds every finished engine run of the ensemble; the harvest
converts each archived workspace into one compact record through a single code
path; the P2 tiers are the ensemble proper, the P1 tiers are the pilot, the
Tier-0 ladder, the four linearity controls and the anchor run, and the
archived workspaces are the W1 bounded-supply sweep, S0 and its no-sludge
control and the V12 v1 members, re-harvested at zero engine cost. The three
refused workspaces transport one lumped pseudo-solute and cannot be decomposed
per metal; they are named in the harvest index. The runs were executed six-way
sharded; the wall clock in the last row is the sum of the per-run engine times
across the three P2 tiers.

<!-- gate:table=state -->
| item | value |
|---|---|
| records harvested (all tiers) | 501 |
| runs in the run index | 479 |
| runs with engine exit code 0 | 479 |
| P2 runs (three tiers) | 256 |
| basis runs in the engine-validated block | 240 |
| held-out runs | 32 |
| P1 runs (Tier-0, pilot, controls, anchor) | 45 |
| dense-grid runs (P5b) | 178 |
| archived workspaces re-harvested as anchors | 22 |
| workspaces refused by name (single pseudo-solute) | 3 |
| schema-consistency warnings across records | 0 |
| shards | 6 |
| shards with exit code 0 | 6 |
| P2 engine time (sum of per-run wall clock, s) | 18422.8 |
| P2 engine time (h) | 5.1174 |
| sampling time (d) | 182 |
| certificate band-worst (m) | 0.8 |
| regime edge, depleted below (% of background) | 80 |
| regime edge, enriched above (% of background) | 120 |
| background line (%) | 100 |

<!-- gate:table=records -->
| tier | records |
|---|---|
| CTL | 4 |
| adopted | 1 |
| archived | 22 |
| T0 | 24 |
| T1pilot | 16 |
| P2_T1 | 160 |
| P2_T2 | 64 |
| P2_T3 | 32 |
| GRID_S | 58 |
| GRID_C | 120 |
| total | 501 |

Determinism. The analysis and the figures were re-generated once from the
frozen state; the summary and all four raster figures came back byte-identical
and are pinned by the sha256 values in the evidence section, which the gate
recomputes on every run. A figure that drifts from those values fails the
gate; whether the second run actually happened is an execution record, not a
derived number, and the gate cannot prove it.

Envelope revision R1 (2026-10-02). The queued source search for the free-water
diffusion coefficient was executed; the previously approved conditional range
was withdrawn and replaced by the source-anchored band below. The adopted
value stays, and the axis remains an adopted assumption: no primary source
states it for any of the five metals. The coefficient does not enter the
certificate's closed form, so no certificate number moves with this revision.

<!-- gate:table=r1 -->
| item | value |
|---|---|
| adopted diffusivity (m2/d) | 6.05e-05 |
| revision R1 range, lower (m2/d) | 5.1e-05 |
| revision R1 range, upper (m2/d) | 9.8e-05 |

## S1 --- the analytic certificate (engine-free)

The certificate is the advective-flush bound at each point of the envelope:
the advective water demand `W_adv(i) = A + C * Kd_organic(i)` against the
supplied water, with the band-worst allowance. `CERTIFIED_RETAINED` means
stripping cannot complete; it does NOT mean the metal stays at its background
--- enrichment occurs in the same region. `NOT_CERTIFIED` means advectively
exposed; nothing is certified in either direction. The closed form was
verified against the archived W1 sweep before the ensemble was generated: the
archived delivered water at the end of the ponded phase reproduces against the
W1 CSV (the baseline table below).

<!-- gate:table=s1_baseline -->
| item | value |
|---|---|
| A = sum(theta_j L_j) at the baseline (m) | 0.65875 |
| C = sum(rho_b,j L_j / 1000) at the baseline (m/(L/kg)) | 0.24625 |
| W_supply at the baseline point (m) | 120.207 |
| archived W1 tp0182 delivered water at t = 182 d (m) | 91.999 |
| archived W1 tp0182 delivered water at t = 3650 d (m) | 93.828 |

<!-- gate:table=s1_sampler -->
| item | value |
|---|---|
| sampler | Sobol |
| sampled dimensions | 38 |
| sampled points | 1000000 |
| seed | 20261002 |
| band-worst allowance (m) | 0.8 |
| band-0 allowance (m) | 0 |

<!-- gate:table=s1 -->
| metal | certified band-worst | certified band-0 | median band-0 margin (m) | W_adv min (m) | W_adv max (m) |
|---|---|---|---|---|---|
| Cr | 0.9621 | 0.9633 | 270.321 | 6.26296 | 7829.43 |
| Zn | 0.6227 | 0.6360 | 11.1991 | 0.877995 | 768.13 |
| Ni | 0.4756 | 0.4915 | -0.414545 | 0.567051 | 394.789 |
| Cu | 0.6952 | 0.7059 | 30.949 | 0.97042 | 2305.7 |
| Pb | 0.9995 | 0.9995 | 902.113 | 25.9922 | 14876.4 |

<!-- gate:table=s1_joint -->

| statement | band-worst fraction | band-0 fraction |
|---|---|---|
| Cr and Pb both retained | 0.961785 | 0.963076 |
| Cr retained, Pb not | 0.000278 | 0.000263 |
| Pb retained, Cr not | 0.037724 | 0.036463 |
| neither retained | 0.000213 | 0.000198 |

Two assumptions carry the certificate, and both push it to UNDER-state
retention --- the conservative direction:

* the supply bound: the water that can enter the column is bounded by the
  applied supply (ponding followed by the post-pond flux), with no run-off or
  preferential path assumed;
* the advective-volume bound: the advective volume is a lower bound on what
  stripping really takes, so the lag factors that would relax the bound are
  upper bounds; using the advective volume certifies fewer points than the
  true process.

The band-worst allowance covers the pond carry-over and the column storage
change; the band-0 column is carried beside it so the size of the allowance is
visible rather than hidden.

## S2 --- engine validation of the certificate

Each engine run is scored at its own realised parameter point: the certificate
is evaluated in closed form at the point the run's config actually holds, and
the measured regime is the day-182 peat depth-mean concentration in percent of
the horizon's own background, classified against the retained and enriched
edges. A stripped cell is below that run's own mass-balance floor: its
magnitude is carried nowhere in this report or its figures, only its existence
and its floor. The basis block is the P2 space-filling and boundary-targeted
runs plus the pilot; the held-out block is the P2_T3 tier, which was never
used to build anything.

<!-- gate:table=confusion_basis -->
| metal | stripped | depleted | near-background | enriched | certified retained | not certified | contradictions | not-certified cells not stripped (pct above floor) | not-certified cells measured retained (pct >= 80) | certified cells measured stripped |
|---|---|---|---|---|---|---|---|---|---|---|
| Cr | 1 | 27 | 132 | 80 | 216 | 24 | 0 | 23 | 8 | 0 |
| Zn | 29 | 35 | 40 | 136 | 142 | 98 | 0 | 69 | 34 | 0 |
| Ni | 48 | 37 | 10 | 145 | 104 | 136 | 0 | 88 | 51 | 0 |
| Cu | 19 | 36 | 26 | 159 | 153 | 87 | 0 | 68 | 32 | 0 |
| Pb | 0 | 0 | 81 | 159 | 234 | 6 | 0 | 6 | 6 | 0 |

<!-- gate:table=confusion_heldout -->
| metal | stripped | depleted | near-background | enriched | certified retained | not certified | contradictions | not-certified cells not stripped (pct above floor) | not-certified cells measured retained (pct >= 80) | certified cells measured stripped |
|---|---|---|---|---|---|---|---|---|---|---|
| Cr | 0 | 2 | 21 | 9 | 31 | 1 | 0 | 1 | 0 | 0 |
| Zn | 3 | 4 | 5 | 20 | 23 | 9 | 0 | 6 | 2 | 0 |
| Ni | 11 | 2 | 1 | 18 | 16 | 16 | 0 | 5 | 3 | 0 |
| Cu | 2 | 4 | 4 | 22 | 24 | 8 | 0 | 6 | 2 | 0 |
| Pb | 0 | 0 | 13 | 19 | 32 | 0 | 0 | 0 | 0 | 0 |

Contradictions --- a measured stripped cell under a certified-retained
certificate, the plan's acceptance test --- are zero in the basis and zero in
the held-out block, for every metal. The two not-certified columns state
their populations exactly: cells the certificate refused that measured above
the run's own floor (not stripped), and the narrower set that measured at or
above the depleted edge (retained under this report's own rule). Neither is a
contradiction --- a not-certified run may measure anything --- but both are
the conservatism evidence: the certificate refuses cells that were in fact
retained. It does not overstate retention --- no certified cell was stripped
in either block --- but it does not imply that certified cells stay above the
retained edge: of the 216 certified Cr cells, 204 measured at or above it and
the remainder below it.

The boundary's sharpness, measured against the band-0.8 margin and pooled over
the metals of the basis block:

<!-- gate:table=sharpness_pooled -->
| margin bin (m) | n | retained | sign-consistent | consistency fraction |
|---|---|---|---|---|
| (-inf, -10] | 213 | 55 | 158 | 0.742 |
| (-10, -1] | 88 | 38 | 50 | 0.568 |
| (-1, -0.1] | 47 | 35 | 12 | 0.255 |
| (-0.1, 0] | 3 | 3 | 0 | 0.000 |
| (0, 0.1] | 7 | 6 | 6 | 0.857 |
| (0.1, 1] | 35 | 33 | 33 | 0.943 |
| (1, 10] | 58 | 56 | 56 | 0.966 |
| (10, +inf] | 749 | 742 | 742 | 0.991 |

Read carefully: above the line the sign of the margin predicts retention
almost always, and far below the line the sign is right for the great
majority. Immediately below the line the sign rule is weak --- runs with a
margin inside one metre of the boundary frequently retain --- which is the
margin's own resolution scale showing, not a contradiction: the acceptance
test is the contradiction count, and it is zero. Per metal:

<!-- gate:table=sharpness_sign -->
| metal | n (margin>0) | retained | fraction | n (margin<=0) | retained | fraction | overall consistency |
|---|---|---|---|---|---|---|---|
| Cr | 216 | 204 | 0.944 | 24 | 8 | 0.333 | 0.917 |
| Zn | 142 | 142 | 1.000 | 98 | 34 | 0.347 | 0.858 |
| Ni | 104 | 104 | 1.000 | 136 | 51 | 0.375 | 0.787 |
| Cu | 153 | 153 | 1.000 | 87 | 32 | 0.368 | 0.867 |
| Pb | 234 | 234 | 1.000 | 6 | 6 | 1.000 | 0.975 |

Independent validation of the direction model. At a fixed parameter point the
transport is linear in the initial condition, so the fitted response must
reproduce independent runs at known ratios exactly, within their floors:

<!-- gate:table=validation -->
| metal | run | R | predicted pct | measured pct | floor (%) | diff/floor (abs) |
|---|---|---|---|---|---|---|
| Cr | S0_nosludge | 1 | 100.63 | 100.62 | 2.938 | 0.00269 |
| Cr | S0 | 0.693333 | 78.216 | 78.2115 | 2.94 | 0.00167 |
| Cr | ENS_adopted | 0.693333 | 78.216 | 78.2115 | 2.94 | 0.00167 |
| Zn | S0_nosludge | 1 | 0.00099935 | below floor | 8.044 | - |
| Zn | S0 | 1.59231 | 0.0015789 | below floor | 8.024 | - |
| Zn | ENS_adopted | 1.59231 | 0.0015789 | below floor | 8.024 | - |
| Ni | S0_nosludge | 1 | 4.732e-10 | below floor | 8.025 | - |
| Ni | S0 | 2.975 | 1.3891e-09 | below floor | 8.049 | - |
| Ni | ENS_adopted | 2.975 | 1.3891e-09 | below floor | 8.049 | - |
| Cu | S0_nosludge | 1 | 0.43704 | below floor | 7.923 | - |
| Cu | S0 | 2.11111 | 0.91046 | below floor | 7.883 | - |
| Cu | ENS_adopted | 2.11111 | 0.91046 | below floor | 7.883 | - |
| Pb | S0_nosludge | 1 | 114.68 | 114.684 | 0.01354 | 0.124 |
| Pb | S0 | 2.7 | 170.43 | 170.432 | 0.01307 | 0.446 |
| Pb | ENS_adopted | 2.7 | 170.43 | 170.432 | 0.01307 | 0.446 |

Cr and Pb are resolved and reproduce within a fraction of their own floors;
the two independent runs at the adopted ratio agree with each other to the
printed precision. Zn, Ni and Cu at the adopted point are below their own
floors, so their rows are bounds, not agreements --- the prediction and the
bound are consistent, and no more is claimed.

## P5b --- dense grids: exact coverage on two slices

The interpolated layer of the tool --- a nearest-neighbour bracket over the
sampled ensemble --- is explicitly experimental. On two chosen
two-dimensional slices it is replaced by dense grids whose every lattice point
is a REAL run, so the slice is covered exactly and no interpolation is
performed anywhere on it. GRID_S is the supply plane, t_pond_d x
q_pond_m_per_d: the plane the field record could constrain (how much water
passed, for how long), and its two axes rank first and second in the
certificate-attribution screen. GRID_C is the chromium plane, kd_organic_Cr x
t_pond_d: chromium carries the retention headline of the study, the
organic-class Kd sets its retardation, and the shared t_pond_d values make
the two planes share an edge. The lattice values, frozen in the design:

<!-- gate:table=grids_values -->
| plane | axis | lattice values |
|---|---|---|
| GRID_S | t_pond_d | 2, 3, 4.5, 7, 10, 15, 25, 35, 55, 80, 120, 183 |
| GRID_S | q_pond_m_per_d | 0.05, 0.15, 0.3, 0.45, 0.65 |
| GRID_C | t_pond_d | 2, 3, 4.5, 7, 10, 15, 25, 35, 55, 80, 120, 183 |
| GRID_C | kd_organic_Cr | 100, 166.81, 278.256, 464.159, 774.264, 1291.55, 2154.43, 3593.81, 5994.84, 10000 |

The slice is defined by holding everything else fixed: on each grid every
factor other than the two named axes is at its ADOPTED value, and the geometry
is the adopted geometry, which is admissible on the frozen grid with no
projection applied and none needed. The exact-coverage claim is: every lattice
point is a real run; no interpolation on the slice. Two lattice points whose
realised factor set already existed as a committed P1 run were not re-run ---
the generator did not write a second config, and the point's run IS the
existing run: (2 d, 0.65 m/d) is T0_t_pond_d_lo and (183 d, 0.65 m/d) is
T0_t_pond_d_hi, the t_pond ladder's own bound runs, which hold q_pond at its
adopted value.

<!-- gate:table=grids_dedup -->
| lattice point | t_pond (d) | q_pond (m/d) | run | config sha256 |
|---|---|---|---|---|
| GRID_S_0005 | 2 | 0.65 | T0_t_pond_d_lo | 16ef13eaf1bdd4182aee6631898b298babd3c060458a9db30d78a2513d30431c |
| GRID_S_0060 | 183 | 0.65 | T0_t_pond_d_hi | a8fbd218a87843155e2536d4f07b58d41969f4f4f68e98bcc04b33d3196c5912 |

The acceptance test on the grids is the same contradiction test as S2's, at
each run's own realised point: a measured stripped cell under a
certified-retained certificate. It is zero on both planes and every metal,
with every lattice point resolved:

<!-- gate:table=grids_planes -->
| plane | x values | y values | lattice points | resolved | pending | contradicted points | contradicted cells |
|---|---|---|---|---|---|---|---|
| GRID_S | 12 | 5 | 60 | 60 | 0 | 0 | 0 |
| GRID_C | 12 | 10 | 120 | 120 | 0 | 0 | 0 |

Evidence counts, each recomputed by the gate from the run index and the
records index (the two grid counts are cross-checked against each other, so a
run index and a records index that disagree fail the gate):

<!-- gate:table=grids_state -->
| item | value |
|---|---|
| dense-grid runs added by P5b | 178 |
| runs in the ensemble index | 479 |
| records in the records index | 501 |
| lattice points across both planes | 180 |
| lattice points resolved | 180 |
| contradicted certificates (both planes, all metals) | 0 |

The grid runs are ordinary archived runs: same generator, same gating
self-validation, same harvest. They add 178 runs to the ensemble, so the run
index holds 479 runs and the records index 501 records; the two lattice points
covered by the dedup add no record of their own, which is why GRID_S holds 60
runs and 58 records.

The figures F6 (runs/ENS/figures/F6_grid_supply.png) and F7
(runs/ENS/figures/F7_grid_chromium.png) draw the measured day-182 regime at
every lattice point of the two planes, from
runs/ENS/analysis/grid_summary.json, whose lattice is the design frozen in
runs/ENS/analysis/grid_sets.json. Colour is the measured regime, the marker's
fill is the certificate verdict at the run's own point, and a sub-floor cell
is an open downward triangle at its own floor --- never a magnitude. In the
public tool the bracket layer is labelled experimental (not a prediction) and
these two grids are the exact layer on their slices.

## S3 --- direction robustness against the initial-condition ratio

At a fixed parameter point the day-182 response is exactly affine in the
initial-condition ratio `R = C0*/C_b`, so the direction flips where the fitted
line crosses the background. The crossing ratio `R*` is reported with its
one-sigma band, propagated from the four control runs' own floors (the
mass-balance floor plus the printed-precision term, the amended P1b2
convention). The two LAND editions are separate branches and are never
pooled. A verdict of `unresolved_vs_reference` means the crossing cannot be
separated from the reference ratio of unity at the runs' floors;
`degenerate_slope` means the slope is not distinguishable from zero and no
usable crossing is quoted.

<!-- gate:table=s3 -->
| metal | f_s | sigma f_s | f_b | sigma f_b | R* | sigma R* | verdict | inside envelope range | envelope ratio min | envelope ratio max | sub-floor controls (of 4) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Cr | 73.0818 | 0.0325 | 27.5464 | 1.7 | 0.9914 | 0.0232 | unresolved_vs_reference | yes | 0.346667 | 1.38667 | 0 |
| Zn | 0.000978518 | 0.00203 | 2.08275e-05 | 4.63 | 1.022e+05 | 2.12e+05 | degenerate_slope | no | 0.796154 | 3.18462 | 4 |
| Ni | 4.63733e-10 | 0.00284 | 9.46655e-12 | 4.64 | 2.1564e+11 | 1.32e+18 | degenerate_slope | no | 1.4875 | 5.95 | 4 |
| Cu | 0.426078 | 0.0379 | 0.0109606 | 4.53 | 234.67 | 23.2 | resolved_above_reference | no | 1.05556 | 4.22222 | 3 |
| Pb | 32.7906 | 0.00319 | 81.8915 | 0.0156 | 0.55225 | 0.000456 | resolved_below_reference | no | 1.35 | 5.4 | 0 |

<!-- gate:table=editions -->
| metal | edition | R | predicted pct | sigma | direction |
|---|---|---|---|---|---|
| Cr | LAND 2025-01-01 | 2.08 | 179.56 | 1.7 | above_background |
| Cr | site (adopted) | 0.693333 | 78.216 | 1.7 | below_background |
| Zn | LAND 2025-01-01 | 2.17895 | 0.002153 | 4.63 | below_background |
| Zn | site (adopted) | 1.59231 | 0.0015789 | 4.63 | below_background |
| Ni | LAND 2025-01-01 | 3.24545 | 1.5145e-09 | 4.64 | below_background |
| Ni | site (adopted) | 2.975 | 1.3891e-09 | 4.64 | below_background |
| Cu | LAND 2025-01-01 | 2.85 | 1.2253 | 4.53 | below_background |
| Cu | site (adopted) | 2.11111 | 0.91046 | 4.53 | below_background |
| Pb | LAND 2025-01-01 | 5.78571 | 271.61 | 0.0184 | above_background |
| Pb | site (adopted) | 2.7 | 170.43 | 0.0143 | above_background |

Reading, per metal. Cr's crossing lies inside its envelope range and inside
its own one-sigma band of the reference ratio: the flip cannot be located at
the runs' floors, and because the two LAND editions sit on opposite sides of
it, they give genuinely opposite directions --- below background at the
adopted site ratio, above at the current-edition ratio. This is the report's
central result for the initial-condition question and the reason the editions
must not be pooled. Cu's crossing is resolved far above the sampled range, so
within that range Cu stays below its background line; Pb's is resolved below
the sampled range, so Pb stays above it. Zn and Ni have no usable crossing:
their responses stay below the background line across the sampled ranges. The
R* values printed on those two rows are arithmetic quotients by a slope
consistent with zero: they are shown for completeness only and are not usable
crossings. The sub-floor-controls column states how many of the four fit
inputs sit below their own floors, which bounds what those coefficients can
mean (see the sub-floor fit basis limitation below).

## F5 --- disclosure

The analytic fractions, restated with their conditions: the population is the
full envelope with the fixed sampler, not the ensemble subspace, and the
band-worst column is the published claim while band-0 is the loose version
carried so the size of the allowance is visible.

<!-- gate:table=f5 -->
| statement | band-worst fraction | band-0 fraction |
|---|---|---|
| Cr retained | 0.9621 | 0.9633 |
| Zn retained | 0.6227 | 0.6360 |
| Ni retained | 0.4756 | 0.4915 |
| Cu retained | 0.6952 | 0.7059 |
| Pb retained | 0.9995 | 0.9995 |
| Cr and Pb retained together | 0.9618 | 0.9631 |

## Limitations, each stated plainly

**1. The C4 mass-balance situation.** The absolute C4 criterion is not met by
the baseline run for four of the five metals; the overshoot factor is the
run's maximum absolute solute-balance residual over the criterion's own
denominator, so a factor above one is a failure and a factor below one is a
pass. The factors also travel per run in every record, and their ensemble
distribution is shown here because the criteria's failure is a property of the
solver, not of the runs.

<!-- gate:table=c4 -->
| metal | S0 baseline overshoot | P2 median | P2 max | P2 runs over 1 |
|---|---|---|---|---|
| Cr | 3.025 | 0.087 | 18.841 | 6 |
| Zn | 5.409 | 1.754 | 7.075 | 153 |
| Ni | 4.772 | 3.165 | 7.049 | 205 |
| Cu | 5.681 | 0.356 | 8.750 | 90 |
| Pb | 0.355 | 0.130 | 5.273 | 11 |

The per-run mechanical flags carried in the run summaries are the
pre-amendment RELATIVE balance items, whose normalisation is mis-scaled
(ledger D34); they are not the acceptance test. The absolute factors above
are. The water side of the same criterion is assessed in the archived E2/D18
analysis and is not re-derived here.

**2. The criterion amendment (P1).** The design record's literal acceptance
formula for the linearity controls --- residual within the unweighted
mass-balance floor, no printed-precision term --- fails on most planned cells,
and the coefficient-weighted variant without the print term also fails; the
amended criterion adds the output-quantisation term and is what the P1b2
acceptance uses. Both variant counts, the epsilon basis and its contamination
bound, and the status of the unplanned cells are in the table. The test's
power ends at roughly the mass-balance floor plus twice the print term:
violations smaller than that are inside the accepted budget. On the epsilon
share, the table carries both populations of the same ratio: the design
record's planned cells and the full planned set including the scaling
controls. The floor definition is identical in both (the cell's own
coefficient-weighted mass-balance floor; the combined denominator adds that
cell's maximum printed-precision half-quanta); only the worst cell differs,
so the P1 record's percentage and this report's are not in conflict --- they
are two populations of one ratio.

<!-- gate:table=p1_amendment -->
| check | value |
|---|---|
| planned scored cells (tests 2-3) | 52 |
| verdicts PASS under the amended criterion | 52 |
| literal design formula (unweighted floor, no print term) fails | 29 |
| coefficient-weighted mass floor only, no print term, fails | 27 |
| depth-mean residual over the mass-balance floor alone | 10 |
| worst node-wise residual/floor ratio | 0.975 |
| output quantisation share of the budget at the worst node (%) | 99.49 |
| scaling-control cells (tests 4-5) | 52 |
| scaling-control worst ratio | 0.957 |
| epsilon basis (mg/kg) | 1e-06 |
| largest injected field (Ni/peat) (mg/L) | 1.91e-08 |
| basis-B relative load | 5.85e-08 |
| second-order term O(eps^2/p) | 5.85e-14 |
| contamination vs mass-balance floor, all planned cells (%) | 2.306 |
| contamination vs mass-balance floor, design-planned cells (%) | 1.633 |
| contamination vs combined floor, all planned cells (%) | 0.04557 |
| contamination vs combined floor, design-planned cells (%) | 0.04485 |
| cells recorded UNRESOLVED (Zn/Ni/Cu, t = 182 d, both sets/tests) | 12 |

**3. The epsilon basis.** The two fixed IC basis runs use an epsilon standing
in for zero because the loader's guard refuses an exact zero target; the
exact two-by-two solve removes the epsilon term to second order, and the table
above gives what omitting that correction would cost per metal against the
controls' own floors. The residual cost is inside the floors by a wide
margin.

**4. Sub-floor fit basis (S3).** The direction model is fitted on the four
linearity controls, and at several metals the control's day-182 response is
below that run's own floor: all four controls are sub-floor for Zn and Ni,
three of four for Cu, and none for Cr or Pb (the sub-floor-controls column of
the S3 table). For Zn and Ni the fit is therefore floor-bounded arithmetic ---
the fitted coefficients and the printed crossing are bounded by the floors,
not measured, and the degenerate-slope verdicts say exactly that. The Cr and
Pb fits are measured at every control.

**5. Geometry admissibility.** The frozen grid cannot represent every sampled
geometry: the exact enumeration excludes about a third of the (sludge, peat)
box, and the approved sampler measures a consistent share of it. Consequence:
every engine-side fraction in this report is a statement about the projected
admissible geometry --- the excluded share of the box is in the table --- not
about the full envelope; the two are different populations, and no numeric
comparison between them is made anywhere here. The two `theta_s` axes dropped
from the certificate-space reduction sit far below the declared flip-rate
score floor, and the engine subspace therefore has fewer axes than the
envelope.

<!-- gate:table=geometry -->
| item | value |
|---|---|
| geometry lattice points in the enumeration | 9821 |
| admissible points | 6602 |
| admissible fraction | 0.6722 |
| excluded fraction (exact enumeration) | 0.3278 |
| excluded points by rule (a), s + p > 1 m | 3050 |
| excluded fraction by rule (a) | 0.3106 |
| excluded points by parity (b) | 169 |
| excluded fraction by parity (b) | 0.0172 |
| excluded fraction, closed form (continuous box) | 0.3125 |
| lattice step (m) | 0.005 |
| (sludge, peat) box area (m2) | 0.24 |
| envelope axes sampled by the screen | 38 |
| subspace axes of the engine ensemble | 18 |
| certificate axes dropped (theta_s, sludge and peat) | 2 |
| dropped-axis flip-rate score, theta_s sludge | 0.000305 |
| dropped-axis flip-rate score, theta_s peat | 0.000134 |
| score floor for dropping an axis | 0.001 |

<!-- gate:table=geometry_envelope -->
| item | value |
|---|---|
| excluded fraction under the approved Sobol sampler | 0.3263 |

**6. Unresolved cells.** Stripped cells are below their run's own floor and are
never quoted as magnitudes anywhere in this report or its figures: only the
fact and the floor travel. Cells within one floor of a regime edge are
different: they are resolved values and ARE quoted (for example the resolved
Cr validation rows in the S2 table), with the edge ambiguity flagged in the
figures; what is not resolution-backed is their distance to the edge, not
their value. Counts by metal and block:

<!-- gate:table=unresolved -->
| metal | basis stripped | held-out stripped | basis edge-ambiguous | held-out edge-ambiguous |
|---|---|---|---|---|
| Cr | 1 | 0 | 1 | 0 |
| Zn | 29 | 3 | 14 | 0 |
| Ni | 48 | 11 | 7 | 0 |
| Cu | 19 | 2 | 6 | 1 |
| Pb | 0 | 0 | 0 | 0 |

The Zn, Ni and Cu cells at the adopted point are unresolved as well (their
validation rows above are bounds); their regime counts are materially affected
by the resolution limit and are read together with this table.

**7. The heavy tail (run cost).** The engine time is dominated by a few
long-ponding runs; the slowest run sits an order of magnitude above the
median, and all eight slowest runs have long ponding periods. The cost of the
ensemble is the table, not the median.

<!-- gate:table=runtime -->
| tier | n | min (s) | median (s) | max (s) |
|---|---|---|---|---|
| P2_T1 | 160 | 42.46 | 62.20 | 971.10 |
| P2_T2 | 64 | 42.75 | 58.28 | 439.65 |
| P2_T3 | 32 | 45.71 | 66.32 | 107.18 |
| all P2 | 256 | 42.46 | 62.35 | 971.10 |

<!-- gate:table=heavytail -->
| statistic | value |
|---|---|
| slowest run | P2_T1_0058 |
| slowest run wall clock (s) | 971.10 |
| slowest run T_pond (d) | 178.485 |
| second slowest wall clock (s) | 439.65 |
| slowest eight, minimum T_pond (d) | 72.816 |
| slowest eight, maximum T_pond (d) | 178.485 |

**8. No calibration.** No parameter is calibrated to any site. The envelope
carries, for every entry, its provenance class, and several entries have no
measurement behind them at all; they are adopted assumptions with a stated
provenance, not fitted values.

## Evidence

Commands (run from the repository root; no engine invocation in this list):

```
python scripts/ens_harvest.py --all
python scripts/ens_harvest.py --all --check
python scripts/ens_analyse.py --mode final --basis-tiers P2_T1,P2_T2,T1pilot
python scripts/ens_figures.py --only F1,F3,F4,F5
python scripts/ens_grid_analyse.py --require-complete
python scripts/ens_figures.py --only F6,F7
python scripts/ens_report_gate.py
```

The report gate is part of the standing check block in the repository README:
it is re-run with the other gates whenever the tree moves, so this report
cannot silently diverge from the artefacts it draws on.

Determinism. The analysis and the figures were re-generated once from the
frozen state (the P2 block and, in P5b, the dense grids); the summary and the
raster figures came back byte-identical and are pinned by the sha256 values in
the evidence table, which the gate recomputes on every run. A figure that
drifts from those values fails the gate; whether the second run actually
happened is an execution record, not a derived number, and the gate cannot
prove it.

Figures (raster PNG plus typesetting PDF, both written by the one figure
script; F2 is the Tier-0 flip table, not a figure): `runs/ENS/figures/F1_regime_map.png`,
`runs/ENS/figures/F3_delivered_band.png` (with the archived W1 sweep overlaid),
`runs/ENS/figures/F4_direction.png`, `runs/ENS/figures/F5_disclosure.png`, and
the P5b dense-grid figures `runs/ENS/figures/F6_grid_supply.png` and
`runs/ENS/figures/F7_grid_chromium.png`.

<!-- gate:table=artefacts -->
| artefact | sha256 |
|---|---|
| runs/ENS/analysis/ensemble_summary.json | 293add82a225a3b84a3c7e63324a7c806d492145b94e7913d9ccd8415fbd88ac |
| runs/ENS/analysis/analytic_screen.json | 2d51064fc07f3215e1effe60551c427902df175ab90d148e54270f4f05616dac |
| runs/ENS/ensemble_index.json | b790f6c18f022267ae9825d77810fa74ac42101b850c303f2b4c2952bac30684 |
| runs/ENS/analysis/geometry_admissibility.json | 66c2c49c9f61b786f1e8b3bce55ad4fd1abb5ff350bc5a6efed130d136360301 |
| runs/ENS/analysis/linearity_acceptance_p1b2.json | d19a3fb265e1644451ecc726aa19f344211692bb2d0c046c2a89f6c4c59d0c38 |
| runs/ENS/analysis/axis_attribution.json | 74776fce5d56f3c4aad6ab0393e3080c42dfda8e61af5f94740811142c9c558a |
| runs/ENS/records/index.json | 32f29ba2a5ddb5cec57ad9e3a566afea64ffb726052207d7b4e63459a47dad70 |
| runs/ENS/analysis/grid_sets.json | 83b2e8485db1987f5a21f3c36397b8e6a716a827d29965bcf843b9cab07ee4b8 |
| runs/ENS/analysis/grid_summary.json | e8ba0a382fbfc9335c70c897340d2b8e3f04a405da93ca2d86aee2140a85d324 |
| runs/ENS/figures/F1_regime_map.png | 875fb759eb1f759476c5476577f575e3167cab2ead519391e935adb0df3f9b35 |
| runs/ENS/figures/F3_delivered_band.png | 0b0028a5d9b1da1d3de08d17b04871da681a8de897729547d216f6908fe84ab3 |
| runs/ENS/figures/F4_direction.png | 7335e671fcd08b9bf53f33516e64ebd68b6e1f7c1fe6b01fdf1ac7252ed1c8c0 |
| runs/ENS/figures/F5_disclosure.png | bf666cf04b7496e75abfac29f3c1372c03425b89a4774913c94a9b704d5f5b03 |
| runs/ENS/figures/F6_grid_supply.png | b682c0f9aa4d6e27a7bd94f136b0ce52391559eea9cc1df7c71efd5ac40ac886 |
| runs/ENS/figures/F7_grid_chromium.png | 727973e721260e3d778782117f4eb66cb3ad43aa9fade0b3e25c55e224ae4be4 |

The gate recomputes every hash above on each run. The PNGs are the
deterministic copies (the second generation reproduced them byte-for-byte);
the PDFs are the typesetting companions and are deliberately not hashed here,
because a PDF carries a creation timestamp.

The records index above was regenerated on 2026-10-02 with the anchor-factors
correction found in the public-app review (the pre-envelope anchors' records
had carried two geometry axes in config-space coordinates; the harvest
fallback now applies the same derived converters as the envelope gate — see
the regression tests in tests/test_harvest_derived.py). The correction changes
only the affected records' `factors` block: no table above quotes either
corrected geometry factor, and the anchor values that are quoted (the
initial-condition ratios and the C4 overshoot factors) read blocks the
correction did not touch, so no reported quantity in this document moves.
