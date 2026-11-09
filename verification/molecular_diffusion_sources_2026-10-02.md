# Verification record — free-water molecular diffusion coefficient: primary-source search

**Date of this verification** 2026-10-02 · **Scope**: literature search for the free-water molecular
diffusion coefficient encoded as `transport.diffusion_free_water_m2_per_d: 6.05e-5` in
`config/e1_s0.yaml` (line 108), used for all five metals (Cr, Zn, Ni, Cu, Pb) of the E1/S0 model.

**Why this search** — the approval record of the P0 report (`runs/ENS_P0_20261002.md`, item 2) reads:
"D_m: keep the conditional range (4.3e-5 - 1.0e-4 m2/d) and run a literature source search in P1; if
no primary source is found before the ensemble analysis, freeze it at the S0 value (plan open
decision 5)." This record is that search.

**Reading rule for this record.**

- *[V]* — verified in this session by opening the named source. For retrieved files the URL and
  sha256 are given in §6.
- *[R]* — publication record verified (authors, title, venue, year, DOI); the content itself was
  not opened (paywall or not available online).
- *[S]* — read directly from an engine or repository source file.
- *[C]* — arithmetic converted here.
- *UNVERIFIED* — seen only in passing or recalled; nothing in this record rests on such a value.
  Where a value could not be checked against the original paper, that is stated explicitly.

Every diffusion coefficient below is a **free-water (free-solution) molecular diffusion
coefficient** unless stated otherwise. §3 explains why that is the quantity the model consumes.

---

## 0. Verdicts

**(a) The specific value 6.05e-5 m2/d (7.0e-10 m2/s): no primary source found.**
No source retrieved in this session states 7.00e-10 m2/s (or 6.05e-5 m2/d) for any of the five
metals. The nearest verified tabulated values are Zn2+ 7.03e-10 and Mg2+ 7.06e-10 m2/s (CRC table,
§2.2), within 0.4–0.9 % of the adopted number. The project's own provenance map already says "No
primary reference is cited in the manuscript for this number" (`config/e1_s0.yaml` lines 435–438),
and registry row A21 calls it an adopted assumption. The value is therefore an adopted
class-level assumption whose *magnitude* is consistent with the verified band, but it must not be
cited as a measured or compiled value for any specific metal.

**(b) Per-metal values: verified values exist** (25 °C, infinite dilution, free water), from the
CRC/Vanysek table opened and extracted in this session (§2.2): Zn2+ 7.03e-10, Ni2+ 6.61e-10,
Cu2+ 7.14e-10, Pb2+ 9.45e-10, Cr3+ 5.95e-10, and CrO4(2-) 1.132e-9 m2/s. Measurement papers behind
this class of data exist (von Stackelberg et al. 1953 for Zn/Cd/Pb; Turnham 1965 for
Pb/Cd/Ni/Zn/Cu) but were not opened (paywalled) — §2.5.

**(c) Class-level band: verified.** Divalent metal cations in free water at 25 °C:
**6.6e-10 to 9.5e-10 m2/s = 5.7e-5 to 8.2e-5 m2/d**, endpoints Ni2+ and Pb2+ [V, CRC]. With Cr
as Cr3+ the bottom extends to 5.95e-10 (5.14e-5 m2/d); if Cr(VI) chromate were intended, the top
extends to 1.132e-9 (9.78e-5 m2/d).

**Assessment of the encoded conditional range [4.3e-5, 1.0e-4] m2/d.** Not supported at either
endpoint by a metal-specific source; conservatively too wide against the verified band (§4).
Its ceiling equals exactly the HYDRUS-1D tutorial's generic "about 1 cm2/d ... for a majority of
solutes" [V, §2.4] — a solute-generic value, not a metal value. Its floor corresponds to the
lowest verified 25 °C metal value (Cr3+ 5.14e-5) reduced by about 16 %, roughly one 18-to-25 °C
temperature step (the CRC text states 2–3 % per degree). A source-anchored band for the five
modelled species is **5.1e-5 to 9.8e-5 m2/d** (Cr3+ to chromate, if both Cr valence forms are in
scope) or **5.7e-5 to 8.2e-5 m2/d** (the four divalents and Pb [V, CRC]). The adopted 6.05e-5 lies
inside both. If the wider [4.3e-5, 1.0e-4] is kept, it should remain labelled an extension, as
`envelope/parameter_envelope.yaml` already does.

**Tortuosity (task 4).** The model consumes the **free-water** coefficient. HYDRUS applies the
Millington-Quirk tortuosity factor separately, and S0 has this switch on (`lTort: true`,
`config/e1_s0.yaml` line 268). The engine computes
`Disp(i) = ChPar(2,M)*abs(v)/ThW + Dw*TauW + ...` with `TauW = ThW**(7./3.)/ThS**2`
(`engine/src/SOLUTE.FOR`, subroutine Disper) [S]. The literature numbers in this record are
therefore the right comparison quantity; no tortuosity-corrected soil value belongs in the
`transport.diffusion_free_water_m2_per_d` slot. Details in §3.

---

## 1. What the project's number is, and what it traces to

### 1.1 The config entry and its provenance map

`config/e1_s0.yaml` line 108 [S]:

    diffusion_free_water_m2_per_d: 6.05e-5  # = 7e-10 m^2/s (L, order-of-magnitude, divalent cations)

`config/e1_s0.yaml` lines 435–438 [S]:

    diffusion_free_water_m2_per_d:
      status: "L"
      cite: "tab:params: D_m,i = 7e-10 m2/s for every metal, an order-of-magnitude
      literature value for divalent cations, status L. No primary reference is cited in
      the manuscript for this number; 7e-10 m2/s x 86400 s/d = 6.048e-5 m2/d, entered
      rounded as 6.05e-5."
      weak_citation: true

(One internal tension, recorded for completeness: the config entry carries status "L", while the
manuscript registry row A21 and the envelope explain that no source is cited, which is why A21
classes it as an adopted assumption.)

`envelope/parameter_envelope.yaml` [S], entry `d_m_m2_per_d`: adopted 6.05e-5; `range: [4.3e-5,
1.0e-4]`; "EXTENSION, CONDITIONAL. Registry A21: 7e-10 m2/s = 6.048e-5 m2/d 'for divalent
cations. No source is cited for it in this document, so it is an adopted assumption and not an L
value' ... The plan's range 4.3e-5-1.0e-4 m2/d is this study's extension AND is subject to plan
open decision 5: if no primary source is found, freeze the value at S0 rather than publish an
invented range. No primary source is cited anywhere in the project as of 2026-10-02."

`articles/Dainiaus/model/model_description.tex` [S], registry row A21: "Order-of-magnitude value
for divalent cations. No source is cited for it in this document, so it is an adopted assumption
and not an L value." The parameter table of the same file lists `D_m,i` as "7e-10 (order of mag.)
A (A21)" m2/s, the same for all five metals.

**No document in the repository states where the range endpoints 4.3e-5 and 1.0e-4 came from.**
The only retrieved source that matches an endpoint is the HYDRUS-1D tutorial (ceiling; §2.4).

### 1.2 The bundled HYDRUS-1D 4.08 manual: exact wording

Searched in `engine/doc/HYDRUS1D-4.08.pdf` for: "diffus", "Diffusivity", "Dw", "default",
"6.05", "7e-10", "E-05", "E-10", "cm2", "m2/s" [V, full-text extraction with page checks].

(a) §3.3 "Effective Dispersion Coefficient" (the heading falls on printed page 64; the quoted
equations are on printed page 65, PDF page 101):

    The dispersion coefficient in the liquid phase, Dw, is given by [Bear, 1972]
        Dw = DL |q| + Dw tau_w                                (3.48)
    where Dw is the molecular diffusion coefficient in free water [L2T-1], tau_w is a
    tortuosity factor in the liquid phase [-], |q| is the absolute value of the Darcian
    fluid flux density [LT-1], and DL is the longitudinal dispersivity [L].
    ...
    The tortuosity factors for both phases are evaluated in HYDRUS as a function of the
    water and air contents using the relationship of Millington and Quirk [1961]:
        tau_w = theta^(7/3) / theta_s^2 ...                    (3.50)

(b) Input description, Table 12.6 "Block F - Solute transport information", record 9, printed
page 197 (PDF page 233):

    9   Real   ChPar(5,M)   Ionic or molecular diffusion coefficient in free water, Dw
                            [L2T-1].

and record 20 (PDF page 249): "Initial estimate of the ionic or molecular diffusion coefficient in
free water, Dw [L2T-1]."

(c) **No numeric default and no recommended value for Dw appears anywhere in the bundled manual.**
The manual contains no occurrence of "6.05", "7e-10", "E-05" or "E-10" (as a diffusion value), and
the only passages using the word "default" concern the CO2 production model (§5.5: "reviews were
used as default values in the graphics-based user interface (see Part B)"). The graphics interface
is described in a separate "Part B", to which the bundled PDF refers twice but which is not part
of this PDF [V]. Conclusion: the encoded 6.05e-5 m2/d **cannot have come from the bundled
manual**; the manual only defines what the quantity is.

### 1.3 What actually reaches the engine

- `runs/S0/20260730T102612Z/SELECTOR.IN` declares units "LUnit TUnit MUnit = m / days / mg" and,
  per solute, the line `Dif.w. Dif.g.` followed by `6.05e-05 0.0` [S]. The engine therefore
  receives the number in m2/d with m-length units; `src/e1/writers.py` writes it through without
  unit conversion [S].
- The solver reads it into `ChPar(5,M)` (the ionic or molecular diffusion coefficient in free
  water) and uses it as `Dw = ChPar(jjj+5,M)*exp(TDep*TT)` in `engine/src/SOLUTE.FOR` [S].
- No temperature correction is active in the archived baseline (Block F flag `lTDep = f`), so the
  coefficient is used as entered; the tabulated literature values in §2 are for 25 °C.

**Trace conclusion.** The number traces to an author-side order-of-magnitude decision for
divalent cations, written into the config as 7e-10 m2/s and converted (7e-10 x 86400 = 6.048e-5,
rounded to 6.05e-5). Neither the manual, nor PHREEQC, nor a HYDRUS default supplies it. That is
exactly what registry A21 says, and this search confirms it.

---

## 2. Sources examined

### 2.1 Li, Y.-H., and Gregory, S. (1974): the classic tracer-diffusion compilation

**Reference** [R]: Li, Y.-H., & Gregory, S. (1974). Diffusion of ions in sea water and in deep-sea
sediments. Geochimica et Cosmochimica Acta, 38(5), 703–714.
DOI 10.1016/0016-7037(74)90145-8. Verified from multiple independent records (publisher record,
Semantic Scholar, citing theses). **The original paper was not opened** (paywalled); no
open-access copy was found.

- No Journal of Geophysical Research variant of a 1974 Li & Gregory ion-diffusion paper was
  retrieved. All records point to the GCA paper above. (The task's "GCA / JGR" slash resolved to
  GCA.)
- **Values verified only indirectly.** The bundled HYDRUS-1D tutorial reproduces a table it
  explicitly sources to Li and Gregory (1974) [V, §2.4]: free-water D at 18 °C, in cm2/d —
  Mg2+ 0.51, Ca2+ 0.58, Na+ 0.98, K+ 1.44, Cl- 1.48, HCO3- 1.02, SO4(2-) 0.77, H+ 7.06,
  OH- 3.88, PO4(3-) 0.53. Converted [C]: Mg2+ 5.90e-10 m2/s (5.10e-5 m2/d), Ca2+ 6.71e-10 m2/s
  (5.80e-5 m2/d) at 18 °C.
- **25 °C values seen cited only (UNVERIFIED against the original):** Mg2+ 7.05e-6 and
  Ca2+ 7.93e-6 cm2/s (7.05e-10, 7.93e-10 m2/s), widely reproduced; they agree with the CRC table
  and `phreeqc.dat` to the last printed digit.
- **Ion coverage.** No retrieved reproduction of Li & Gregory (1974) lists Zn, Ni, Cu, or Pb, and
  no retrieved citing work attributes a value for those metals to it. The species I could verify
  as carried by it (through the tutorial reproduction) are the major ions listed above. Whether
  the original paper additionally tabulates transition metals could not be checked, because the
  paper itself was not opened.

### 2.2 CRC Handbook, table "Ionic Conductivity and Diffusion at Infinite Dilution" (P. Vanysek)

**Reference** [V]: Vanýsek, P., "Ionic Conductivity and Diffusion at Infinite Dilution", CRC
Handbook of Chemistry and Physics, table in Section 5 ("Thermochemistry, Electrochemistry, and
Kinetics"); the retrieved copy shows section pages 5-74 to 5-76. Edition not identifiable from the
excerpt itself. A copy was retrieved and **opened** (see §6 for URL and hash), extracted with
coordinate-based text extraction (not plain text dump), and checked for internal consistency
against the table's own stated relation D = (RT/F^2)(lambda/|z|) [V].

Conditions as printed: "All values refer to aqueous solutions at 25 °C"; infinite dilution.
Table's own references: Gray (AIP Handbook, 1972); Robinson & Stokes (1959); Lobo & Quaresma
(1989); Conway (1952); Milazzo (1963).

Values, D in 10^-10 m2/s (printed as 10^-5 cm2/s) and converted to m2/d [C], for the ions relevant
here:

    ion        D (10^-10 m2/s)   D (m2/d)
    Cr3+            5.95          5.14e-5
    Ni2+            6.61          5.71e-5
    Zn2+            7.03          6.07e-5
    Mg2+ (ref)      7.06          6.10e-5
    Cu2+            7.14          6.17e-5
    Cd2+ (ref)      7.19          6.21e-5
    Ca2+ (ref)      7.92          6.84e-5
    Pb2+            9.45          8.16e-5
    CrO4(2-)       11.32          9.78e-5
    (context) Na+ 13.34 = 1.153e-4; K+ 19.57 = 1.691e-4; Cl- 20.32 = 1.756e-4;
    SO4(2-) 10.65 = 9.20e-5; HCO3- 11.85 = 1.024e-4 m2/d.

The table also states: "for typical ions, lambda and D increase by 2 to 3 % per degree as the
temperature increases from 25 °C" [V].

### 2.3 PHREEQC database `phreeqc.dat`

**Retrieved and opened** [V] (official USGS repository, see §6). This is the database the aqion.de
tables mark "[P]" and use as their first priority. Values (10^-10 m2/s), inline in the file:

    Mg+2  7.05    Ca+2  7.92    Zn+2  7.15    Cu+2  7.33    Cd+2  7.17    Pb+2  9.45
    Fe+2  7.19    Mn+2  6.88

    (exact lines: `-dw 0.705e-9`, `-dw 0.792e-9`, `-dw 0.715e-9`, `-dw 0.733e-9`,
     `-dw 0.717e-9`, `-dw 0.945e-9`; Ni and Cr species are absent from this database.)

Status: a modelling database, not a primary source. The file does not state a per-value source for
these entries (only a few entries, e.g. H2O, carry inline citations). It corroborates the CRC
values within 3 % (Zn +1.7 %, Cu +2.7 %; the other common ions within 0.4 %) and explains the
aqion [P] figures exactly.

### 2.4 HYDRUS-1D Tutorial V1.00 (2018, PC-Progress)

**Opened** [V] (see §6). Exact statements, with tutorial page numbers (192-page PDF):

- p. 70: "If the 'Tortuosity Factor' option is not used, the model uses a default value of one
  for the tortuosity factor. This means that the effective diffusion coefficient for the water
  phase (Dp,w) is equal to the free water diffusion coefficient (Dw)".
- p. 72: "Note that the molecular diffusion coefficient in the liquid phase (Diffus.W.) is set
  equal to zero. This process is often neglected since in the majority of applications it is
  significantly smaller than hydrodynamic dispersion. On the other hand, it is possible to set
  this value equal to about 1 cm2 d-1, which is an approximate value for a majority of solutes."
- p. 72: "If the 'Use Tortuosity Factor' option is activated, the liquid ('Diffus. W.') and gas
  ('Diffus. G.') diffusion coefficients should be the free water (Dw) and air phase (Dg)
  diffusion coefficients."
- p. 71: "Table 5a.2. Diffusion coefficients in free water at 18 °C, Dw (source: Li and Gregory,
  1974)" — values quoted in §2.1.
- p. 92 (worked example): "Diffus. W. = 2 (cm2/day) [or 2.3 x 10-9 m2/s, a Typical Diffusion
  transport simulation]".

Consequences: (i) the GUI default is **zero**, not 6.05e-5; (ii) the tutorial's own generic
recommendation "about 1 cm2/d" **equals the ceiling of the project's conditional range exactly**
(1.0e-4 m2/d = 1.0 cm2/d) [C]; (iii) the tutorial's Li & Gregory table shows that this generic
value does **not** apply to divalent cations at 18 °C (Mg 0.51, Ca 0.58 cm2/d) — it applies to the
monovalent/mobile solutes in that table (Na 0.98, HCO3 1.02, K 1.44, Cl 1.48 cm2/d).

### 2.5 Measurement papers for the individual metals (records verified, content not opened)

- von Stackelberg, M., Pilgram, M., & Toome, V. (1953). "Bestimmung von Diffusionskoeffizienten
  einiger Ionen in wäßriger Lösung in Gegenwart von Fremdelektrolyten. I". Zeitschrift für
  Elektrochemie 57(5), 342–350. DOI 10.1002/bbpc.195300073. [R] Covers Ag+, Tl+, Cd2+, Pb2+,
  Zn2+, Zn(OH)4(2-), IO3-, Fe(CN)6(3-/4-); polarographic and Cottrell methods; diffusion
  coefficients extrapolated to infinite dilution. Numeric values were NOT verified (paywalled);
  no value from this paper is quoted anywhere in this record.
- Turnham, D. S. (1965). "The polarographic diffusion coefficients of some simple cations in
  various electrolytes ... II". Journal of Electroanalytical Chemistry 10(1), 19–27.
  DOI 10.1016/0022-0728(65)85011-2. [R] Covers Pb, Cd, Ni, Zn, Cu, In; infinite-dilution values
  in its Table 3. Numeric values NOT verified (paywalled).
- Kariuki, S., & Dewald, H. D. (1996). "Evaluation of diffusion coefficients of metallic ions in
  aqueous solutions". Electroanalysis 8(4), 307–313. DOI 10.1002/elan.1140080402. [R] A
  compilation for Ag(I), Bi(III), Cd(II), Cu(II), In(III), Pb(II), Tl(I), Zn(II) (no Ni).
  Numeric values NOT verified (paywalled).

### 2.6 Marcus, Y. (1997), "Ion Properties"

**Reference** [R]: Marcus, Y. (1997). Ion Properties. Marcel Dekker, New York. ISBN 0-8247-0011-2.
Record verified from library catalogues; the book was not accessible online. Its chapter 11 is
"Ion Transport" (pp. 159–176) and presumably carries diffusion data, but **no value from this book
could be verified in this session** — a candidate only. Nothing here rests on it.

### 2.7 aqion.de "Table of Diffusion Coefficients" (cross-check)

**Opened** [V]: https://www.aqion.de/site/194. States its priority rule ("Priority is given to the
database phreeqc.dat [P], then available data from [V] are added", [V] = Vanýsek, CRC Handbook).
Relevant rows: Cu2+ 0.733, Zn2+ 0.715, Pb2+ 0.945, Cd2+ 0.717, Mg2+ 0.705, Ca2+ 0.793 (all
10^-9 m2/s, [P] = phreeqc.dat — reproduces §2.3 exactly); Cr3+ 0.595 and CrO4(2-) 1.132
(10^-9 m2/s, [V] = Vanýsek/CRC — reproduces the opened CRC table exactly). No Ni row on this page.

---

## 3. Free-water versus tortuosity-corrected, and what the model applies (task 4)

**The literature and the software distinguish the two quantities, and the model applies tortuosity
separately. Therefore the correct comparison quantity for the encoded number is the free-water
one.**

1. Manual [V]: eq. (3.48) separates the hydrodynamic term `DL |q|` from the diffusive term
   `Dw tau_w`; eq. (3.50) gives the Millington-Quirk factor `tau_w = theta^(7/3)/theta_s^2`. The
   input record (Table 12.6, record 9) names the input itself "Ionic or molecular diffusion
   coefficient in **free water**, Dw" — the input is the free-water value; the engine folds in
   tortuosity.
2. Tutorial [V]: the quotes in §2.4 say the same in plain words: with the tortuosity option on,
   "Diffus. W." must be the free-water coefficient; with it off, the user enters the pore
   (tortuosity-corrected) coefficient instead.
3. Engine [S]: `engine/src/SOLUTE.FOR`, subroutine Disper:
   `Disp(i)=ChPar(2,M)*abs(v)/ThW+Dw*TauW+ThG/ThW*Dg*Henry*TauG`, and above it, with `lTort`
   true and the default tortuosity model (`iTort=0`), `TauW=ThW**(7./3.)/ThS**2`; with `lTort`
   false, `TauW=1.` and `TauG=1.` (no correction).
4. The project [S]: `config/e1_s0.yaml` line 268 sets `lTort: true`, with the comment "Tortuosity
   correction on the molecular-diffusion term (Millington-Quirk). INPUT.FOR:1296 reads it;
   SOLUTE.FOR:1034-1049 applies it only when true (otherwise TauW = TauG = 1)". The archived
   baseline confirms it: `runs/S0/20260730T102612Z/SELECTOR.IN`, Block F line, token 10 = `t`.
   `src/e1/checks.py` gates the emitted token against `physics.lTort` and separately reports
   (not gates) that `lTort: false` would contradict `eq:tort` in the model description.

So: the model multiplies the free-water coefficient by Millington-Quirk inside HYDRUS; a
tortuosity-corrected soil diffusion coefficient must NOT be entered in the config slot. The
numbers of §2 and §4 are the right ones to compare against.

---

## 4. The values in one view, and assessment of the band and the range

Verified free-water values, 25 °C, infinite dilution, CRC table [V], converted [C]:

| species | D (10^-10 m2/s) | D (m2/d) |
|---|---|---|
| Cr3+ (Cr(III)) | 5.95 | 5.14e-5 |
| Ni2+ | 6.61 | 5.71e-5 |
| Zn2+ | 7.03 | 6.07e-5 |
| Cu2+ | 7.14 | 6.17e-5 |
| Pb2+ | 9.45 | 8.16e-5 |
| CrO4(2-) (Cr(VI)) | 11.32 | 9.78e-5 |
| references: Mg2+ 7.06 = 6.10e-5; Ca2+ 7.92 = 6.84e-5; Cd2+ 7.19 = 6.21e-5 m2/s, m2/d |

18 °C values as reproduced from Li & Gregory (1974) by the HYDRUS tutorial [V]: Mg2+ 0.51 cm2/d
= 5.10e-5 m2/d, Ca2+ 0.58 cm2/d = 5.80e-5 m2/d, i.e. about 15 % lower than at 25 °C, consistent
with the CRC temperature statement.

**Band, with endpoint sources:**
- Divalent-metal band (divalents + Pb, the registry's "divalent cations" wording): **5.7e-5 to
  8.2e-5 m2/d**, endpoints Ni2+ and Pb2+ [V, CRC table].
- Model species set incl. Cr(III): **5.1e-5 to 8.2e-5 m2/d**, endpoints Cr3+ and Pb2+ [V, CRC].
- If Cr(VI) (chromate) is in scope: top extends to **9.8e-5 m2/d** [V, CRC].

**Assessment of the encoded conditional range [4.3e-5, 1.0e-4] m2/d:**
- Floor 4.3e-5 m2/d = 4.98e-10 m2/s [C]. Below every verified 25 °C value for the modelled
  species (lowest: Cr3+ 5.14e-5; lowest divalent: Ni2+ 5.71e-5). It is consistent only as a
  low-temperature margin (about one 25-to-18 °C step below Cr3+) or as a deliberate uncertainty
  allowance. **No retrieved source states it or anything it rounds to** (5.0e-10 m2/s).
- Ceiling 1.0e-4 m2/d = 1.0 cm2/d [C]. Equals the HYDRUS tutorial's generic "about 1 cm2/d ...
  for a majority of solutes" [V] exactly. As a metal value it is 22 % above Pb2+ and 2 % above
  chromate; the tutorial's own table shows it is the level of the monovalent/mobile solutes, not
  of divalent cations.
- Net: the range is **conservative and too wide** relative to the verified free-water band for
  these species at 25 °C, but only moderately so at the top (where it matches a citable generic
  recommendation); the bottom has no source support at 25 °C. It is not "too narrow" in any
  respect.
- Options consistent with plan open decision 5 ("freeze ... rather than publish an invented
  range"): (i) keep 6.05e-5 frozen as the rounded class value and attach the verified band
  [5.7e-5, 8.2e-5] (divalent reading) as uncertainty; or (ii) replace the encoded range by the
  source-anchored band [5.1e-5, 9.8e-5] (both Cr valence forms) or [5.7e-5, 8.2e-5].
  Either way the *specific number* 6.05e-5 remains unsourced and should keep its "adopted,
  weak citation" label; a per-metal alternative set now exists (the CRC column of the table
  above) if a reviewer prefers per-metal values.

**One number for all five metals** (the model's design, registry A21). The five values span
5.14e-5 to 8.16e-5 m2/d (Cr3+ to Pb2+, a factor 1.59). The adopted 6.05e-5 sits near the
low-middle of that span, within 0.4 % of Zn2+ (6.07e-5) and 0.8 % of Mg2+ (6.10e-5) at 25 °C.
Using one common value is defensible for this modelling purpose (the manuscript notes the term is
minor while ponded); the honest citation is the class band, not a single source number.

---

## 5. Search log

Searched 2026-10-02 with web search, page fetches, and direct HTTPS retrieval; PDFs and tables
extracted locally (coordinate-based extraction for the CRC table). Principal search terms:

- Li Gregory 1974 "Diffusion of ions in sea water" Geochimica Cosmochimica Acta volume 38;
  Li Gregory 1974 "Journal of Geophysical Research" diffusion ions sea water (variant check);
  Li Gregory 1974 table "Mg2+" / "Ca2+" sea water values (reproduction check).
- diffusion coefficient Cu2+ Zn2+ Ni2+ Pb2+ in water 25 C 10^-9 m2/s table compilation;
  diffusion coefficient nickel Ni2+ water 25C values.
- Vanysek "Ionic Conductivity and Diffusion at Infinite Dilution" CRC Handbook; "Ionic conductivity
  and diffusion at infinite dilution" pdf Cu2+ Zn2+ Pb2+; edition/page check ("5-74"/"5-75"/"5-76").
- HYDRUS-1D solute transport default molecular diffusion coefficient free water value; HYDRUS
  tutorial "Diffus.W." default zero "1 cm2/day".
- phreeqc.dat diffusion coefficients "-dw" database source comment.
- Stackelberg Pilgram Toome 1953 diffusion coefficients metal ions water polarographic;
  polarographic diffusion coefficient table metal ions Ni2+ Cu2+ Zn2+ Pb2+; Kariuki Dewald 1996
  Electroanalysis "Evaluation of Diffusion Coefficients of Metallic Ions"; Turnham 1965 DOI lookup.
- Marcus "Ion Properties" 1997 diffusion coefficients ions water.
- Repository checks (read-only): full-text search of `engine/doc/HYDRUS1D-4.08.pdf`; reads of
  `config/e1_s0.yaml`, `envelope/parameter_envelope.yaml`,
  `articles/Dainiaus/model/model_description.tex`, `src/e1/writers.py`, `src/e1/checks.py`,
  `engine/src/SOLUTE.FOR`, `engine/src/INPUT.FOR`, `runs/S0/20260730T102612Z/SELECTOR.IN`,
  `runs/ENS_P0_20261002.md`.

Paywalled / not opened (stated per item in §2): Li & Gregory (1974); von Stackelberg et al.
(1953); Turnham (1965); Kariuki & Dewald (1996); Marcus (1997).

## 6. Retrieved artefacts (URLs and hashes)

- CRC table excerpt (Section 5, pp. 5-74 to 5-76), copy of the University of Alabama EEML course
  reproduction, retrieved via the Internet Archive Wayback Machine snapshot of 2024-07-07
  (original URL eeml.ua.edu/uploads/7/6/9/4/76949135/crc_ionic_diffusion_and_conductivity.pdf;
  retrieval URL https://web.archive.org/web/2024id_/https://eeml.ua.edu/uploads/7/6/9/4/76949135/crc_ionic_diffusion_and_conductivity.pdf).
  sha256 2d7f9cbb4605d544acda431c101aaff91a636573723c396d74247b5c8ecd0a72.
- `phreeqc.dat` from the USGS PHREEQC repository (raw.githubusercontent.com/usgs-coupled/phreeqc3,
  database/phreeqc.dat), retrieved 2026-10-02. sha256
  5b80d45c989cd1db7aab485e198321ba550d5902be8097c8be26d85ba03da278.
- HYDRUS-1D Tutorial V1.00, 2018 (PC-Progress), retrieved via the Internet Archive Wayback Machine
  copy of http://www2.pc-progress.com/Downloads/Public_Lib_H1D/HYDRUS-1D_Tutorial_V1.00_2018.pdf.
  sha256 cd1d720d159e87cb7160796bb440f3f35656f4b28244a0f82dcc4ebb45f66cbc.

These three copies are scratch artefacts of this verification; they are not committed to the
repository. The bundled `engine/doc/HYDRUS1D-4.08.pdf` is the repository copy and was read
in place.

## 7. Gate

`python scripts/doc_consistency_gate.py`, run from the experiments/sm-migration directory with
this record present:

    [doc-gate] 0 FAIL, 66 WARN
    [doc-gate] GATE PASSED

The same summary line was produced by the run made before this record was written; adding it did
not change the FAIL or WARN totals. The deliverable requirement (0 FAIL) is met.
