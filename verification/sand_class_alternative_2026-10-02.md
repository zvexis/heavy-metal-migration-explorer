# Sand class alternative: verified Carsel & Parrish (1988) "Loamy Sand" parameter set

Date: 2026-10-02. Author: literature-scout (research support). Scope: the robustness
axis `sand_vg_class` of `envelope/parameter_envelope.yaml` (range {Sand, Loamy Sand}).
This note supplies the parameter set the axis needs for the Loamy Sand class; it is a
verification note, not a manuscript section.

Context: the Loamy Sand class previously had no verified parameter set anywhere in this
repository — `scripts/ens_make_configs.py` refuses the class by name for exactly that
reason — and `envelope/parameter_envelope.yaml` left the choice of the second class to
the user ("A8 words the alternative as sandy loam, the plan as Loamy Sand. LEFT TO THE
USER"), who approved Loamy Sand. Suggested provenance letter for any registry row added
for this set: **L** (same class of provenance as the adopted Sand row).

## 1. Verified Loamy Sand values, as printed and in project units

Source: Carsel & Parrish (1988), Tables 2-5; class sample n = 315. Every number below
was read from the scanned pages as images, not from the OCR text layer (see Section 3).

| Quantity | As printed in the paper | SD (s), as printed | In project units | Value |
|---|---|---|---|---|
| theta_r | 0.057 cm3/cm3 | 0.015 | theta_r (-) | 0.057 |
| theta_s | 0.41 cm3/cm3 | 0.10 | theta_s (-) | 0.41 |
| alpha | 0.124 1/cm | 0.043 | alpha (1/m) | 12.4 |
| n_vg | 2.28 | 0.27 | n_vg (-) | 2.28 |
| Ks | 14.59 cm/h | 11.36 | Ks (m/d) | 3.502 |

Conversion arithmetic:
- alpha: 0.124 1/cm * 100 cm/m = 12.4 1/m (exact; paper prints 1/cm, project uses 1/m).
- Ks: 14.59 cm/h * 24 h/d = 350.16 cm/d; 350.16 cm/d * 0.01 m/cm = 3.5016 m/d,
  reported as 3.502 m/d (four significant figures, matching the project's treatment of
  the Sand row's 712.8 -> 7.128).
- The opened secondary table (Section 3) prints Ks for this class as 350.2 cm/d; that is
  the same value rounded at the printed second decimal (350.16 vs 350.2), and both
  readings round to 3.502 m/d.

The paper's printed units are cm3/cm3 (volumetric water content), 1/cm (alpha), cm/h (Ks).

## 2. Sand cross-check: project values vs the same source's Sand row

Project values: `config/e1_s0.yaml`, block `hydraulic.materials.sand` (there cited to
"Carsel & Parrish 1988 Sand class", "n=246"); restated in
`articles/Dainiaus/model/PARAMETER_CONTROL_LEDGER.md` (Section 2.2) and registry A8 of
`articles/Dainiaus/model/model_description.tex`.

| Quantity | Paper mean (n=246) | SD (s) | Project value | After unit conversion | Verdict |
|---|---|---|---|---|---|
| theta_r | 0.045 | 0.010 | 0.045 | 0.045 | matches exactly |
| theta_s | 0.43 | 0.06 | 0.43 | 0.43 | matches exactly |
| alpha | 0.145 1/cm | 0.029 | 14.5 1/m | 0.145 1/cm | matches exactly |
| n_vg | 2.68 | 0.29 | 2.68 | 2.68 | matches exactly |
| Ks | 29.70 cm/h | 15.60 | 7.128 m/d | 29.70 cm/h = 712.8 cm/d | matches exactly |

Result: all five project values match the printed Carsel & Parrish class means exactly
after exact unit conversion (0.145 * 100 = 14.5; 29.70 * 24 / 100 = 7.128), and the
recorded sample size (n = 246) matches the paper. No modification of the published
values was detected; the project's attribution of its Sand row to Carsel & Parrish (1988)
is accurate. This is the precondition for taking the sibling Loamy Sand row from the
same table and using it as the second class of the axis.

## 3. Sources: what was actually opened

**Primary (opened; numbers read visually).**
Carsel, R. F., and Parrish, R. S. (1988). Developing joint probability distributions of
soil water retention characteristics. Water Resources Research 24(5), 755-769.
DOI: 10.1029/WR024i005p00755.

Opened copy: scanned PDF hosted by the New Mexico Environment Department (Los Alamos
National Laboratories document archive),
`https://hwbdocs.env.nm.gov/Los%20Alamos%20National%20Labs/General/14689.PDF`,
downloaded 2026-10-02 (968 KB; the printed running head reads "WATER RESOURCES RESEARCH,
VOL. 24, NO. 5, PAGES 755-769, MAY 1988"). The journal pages carrying Tables 2-3 and
Tables 4-5 (PDF pages 4-5; journal pages 758-759) were rendered at 250 dpi and read as
images. The OCR text layer was used only to locate pages, never to read numbers; it
mangles the Sand Ks row beyond recognition, which is why the project's standing rule
(visual table reading) was applied.

**Secondary (opened; agrees on all ten values).**
HYDRUS short-course handout, PC-Progress, Prague 2024,
`https://www.pc-progress.com/Documents/Courses/2024Prague/HYDRUS_Course_Handouts.pdf`,
slide "PTFs by Carsel and Parrish (1988) - Average values of selected soil water
retention parameters for 12 major soil textural groups" (PDF page 22), which carries the
Water Resour. Res. 24, 755-769 citation. Read visually. Its table (Ks in cm/d) gives
Sand: 0.045 / 0.43 / 0.145 / 2.68 / 712.8 and Loamy Sand: 0.057 / 0.41 / 0.124 / 2.28 /
350.2. All ten values agree with the primary paper; the only difference is the
last-printed-digit rounding of Ks discussed in Section 1.

**Checked and ruled out (do not cite as a source for this table).**
The repository's bundled HYDRUS-1D 4.08 manual (`engine/doc/HYDRUS1D-4.08.pdf`) does NOT
contain the Carsel & Parrish table: no occurrence of "Carsel", no "loamy sand" rows, and
none of the five values; the search itself is sound (112 occurrences of "van Genuchten"
in the extracted text). The search brief's suggestion that this manual may carry the
table is a dead end, tested.

**A different "loamy sand" set, recorded so it is not confused with this one (opened).**
Rosetta version 1.0 documentation (Schaap, M.; USDA-ARS U.S. Salinity Laboratory),
`https://www.ars.usda.gov/ARSUserFiles/20360500/software/141/rosetta.pdf`. Rosetta's own
class-average lookup table lists for Loamy Sand (n = 201): theta_r 0.049, theta_s 0.390,
log10(alpha) = -1.459 (alpha ~ 0.035 1/cm), log10(n) = 0.242 (n ~ 1.75), log10(Ks) =
2.022 (Ks ~ 105 cm/d). These are Rosetta's calibration-database means (a different
sample: 201 vs 315), not the Carsel & Parrish values. Recommendation: use Carsel &
Parrish for this axis, because the adopted Sand row is Carsel & Parrish (one table, one
provenance for the pair) and registry A8 frames the question as a Carsel-Parrish class
choice. Anyone reaching for "Rosetta loamy sand" would obtain a different set.

**Not opened:** the publisher's version of the paper (Wiley/AGU; paywalled) and the
HYDRUS-3D user manual at www2.pc-progress.com (HTTP 403). Neither was needed once the
paper itself and one independent secondary had been read.

## 4. What the Loamy Sand Ks implies for the model (qualitative)

- Verified Ks ratio: 14.59 / 29.70 = 0.491 — the loamy-sand sand layer conducts at
  roughly half the rate of the adopted Sand class.
- Context (project-internal S0 result; verified as documented, not re-computed): the
  sand's unsaturated zone carries 92.6 per cent of the column's flow resistance —
  `experiments/sm-migration/README.md` ("92.6% of added resistance"), ledger entries
  D5 and D6, registry A8 of `articles/Dainiaus/model/model_description.tex`. That layer
  sets the emergent flux and, with it, every front depth.
- Illustration (stated assumption: only the sand's resistance scales as 1/Ks, everything
  else held fixed): multiplying the sand resistance by 29.70/14.59 = 2.036 raises its
  resistance share from 92.6 per cent to about 96.2 per cent and lowers the column's
  conductance to about 51 per cent of the baseline. The ponded-phase water budget
  therefore changes by roughly a factor of two — this class is a strong robustness axis,
  not a cosmetic one. The 0.491 ratio is exact from the printed means; a precise new
  flux requires a run (alpha 12.4 vs 14.5 1/m and n 2.28 vs 2.68 also change, so the
  unsaturated conductivity curve changes shape as well; no run was made for this note).
- Precision for the robustness plan: this class does NOT reduce the sand Ks by an order
  of magnitude. The value near 1 m/d belongs to sandy loam (4.42 cm/h = 106.08 cm/d =
  1.06 m/d, same Table 4) — the class registry A8's open question mentions and the
  envelope did not adopt. Loamy Sand roughly halves the sand Ks.

## 5. What remains unverified

I did not re-run HYDRUS and did not recompute anything from the S0 archives, so the 92.6
per cent resistance share, the emergent ponded flux and every downstream quantity are
project-internal results taken as given: I verified where they are documented (README,
ledger D5/D6, registry A8), not that they are correct. I did not compute the model's new
emergent flux or ponded-phase water budget under the Loamy Sand set; the 0.491 ratio is
exact from the printed means, but the ~51 per cent conductance and ~96.2 per cent
resistance-share figures are arithmetic under the stated proportional-resistance
assumption and ignore the simultaneous changes in alpha and n. I did not open the
publisher's (Wiley/AGU) version of the paper — it is paywalled — so the scanned copy's
identity rests on its printed running head and on its agreement with an independent
secondary table. The standard deviations in Sections 1 and 2 are read from the scan only
and are not cross-checked against the secondary (the handout prints means only). Whether
and how the new set is registered in the envelope, in `scripts/ens_make_configs.py`
(currently `SAND_CLASS_SUPPORTED = "Sand"`), and in a registry row for the alternative
class is a separate action not taken here; this note certifies only the five hydraulic
parameter values.

## 6. Search record

Date of searches: 2026-10-02. Web queries used: "Carsel and Parrish 1988 soil water
retention 'loamy sand' theta_r 0.057 alpha 0.124 table"; "Carsel Parrish 1988 'Developing
joint probability distributions of soil water retention characteristics' pdf Water
Resources Research"; "Rosetta Schaap Leij van Genuchten soil hydraulic parameters table
'loamy sand' 0.057 14.59 manual USDA". Local sources searched: full-text extraction of
`engine/doc/HYDRUS1D-4.08.pdf`; both project trees for prior Loamy Sand records. URLs
fetched: the NMED scan (downloaded and read), the PC-Progress 2024 Prague handout
(downloaded and read), the USDA-ARS Rosetta v1.0 document (downloaded and read);
www2.pc-progress.com HYDRUS-3D manual (HTTP 403, not opened).
