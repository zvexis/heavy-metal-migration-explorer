# Heavy-metal migration parameter explorer

> **These parameters are not calibrated to any site. Several have no
> measurement behind them at all. Substitute your own and see what changes.**

This repository accompanies a study of heavy-metal transport through a
sludge-peat-sand stack under a ponded water supply. It contains the parameter
**envelope** (ranges, provenance and citations for 38
parameters), the **analytic layer** that turns those parameters into a
retention certificate without running anything, the **archived engine
ensemble** as compact records, and an **exact-run path** that reproduces one
parameter point through the certified engine. The actual transient model is
specified in `MODEL.md`.

## What is here

| path | what it is |
|---|---|
| `app/` | the web app (the analytic layer, the interpolated layer and the disclosure layer) |
| `MODEL.md` | reader-facing model specification: governing equations, adopted baseline parameters, numerical-verification status and limits |
| `data/envelope.json` | the 38 envelope entries: adopted value, range, class (D documented / X extended), provenance letter (S+ / L / L~ / A), cite |
| `data/ensemble.json.gz` | 262 compact per-run records: the basis runs and the archived anchors |
| `data/heldout.json.gz` | 32 HELD-OUT runs, never used for interpolation -- they measure it |
| `data/grids.json.gz` | the two DENSE GRIDS (180 lattice points, every one a real run): the supply plane and the chromium plane, with each point's measured regime -- exact on the slice, no interpolation |
| `data/screen.json` | the analytic screen: certificate boundary lines and region measures |
| `data/direction.json` | the four-control direction model: `P(R) = f_s*R + f_b` per metal, the crossing ratio, both LAND-edition branches |
| `data/offline.js` | the exact layer's three payloads again, verbatim, in a `<script>`-loadable file -- for opening `app/index.html` from `file://` |
| `envelope/parameter_envelope.yaml` | the envelope as YAML (the human-readable source) |
| `src/e1/` | the model package: config loader, writers, checks, parsers, records, analytic layer |
| `config/e1_s0.yaml` | the baseline scenario config the generator cuts points out of |
| `scripts/exact_run.py` | run one point through the real engine (see below) |
| `runs/anchors/` | the certified reference runs: `config_used.yaml` + `record.json` each (no engine output ships) |
| `runs/ENS_robustness_20261002.md` | the robustness report (a generated copy; machine-local transcript paths removed, everything else verbatim) |
| `verification/` | the derivations behind the envelope's numbers |
| `tests/` | the self-contained test suite: pytest (no engine needed) and `app_node_check.mjs`, which re-checks the app's arithmetic against the archived values with Node |
| `CITATION.cff` | how to cite this repository and the joint paper (the paper's title is a provisional placeholder) |
| `MANIFEST.json` | every file with its size, sha256 and source |

## Read the disclaimers before the numbers

* Each envelope entry carries a **provenance letter**. `L` means a verified
  published value; `L~` an adopted value inside a confirmed published range;
  `A` means **assumed -- no measurement**. `S+` is the source map's historical
  label for a value supplied in the co-author consultation, not necessarily a
  measured site value. The letters' counts and fuller wording are in
  `data/envelope.json` (`provenance_letters`, `no_calibration_statement`);
  those stored strings retain the historical term "site datum" for S+.
* `D` entries are documented in the study; `X` entries are **extended
  ranges** chosen by the authors, not measured.
* A record's `floor_pct` is that run's own mass-balance resolution floor. A
  concentration below it is reported as `STRIPPED` and is **never** quoted as
  a magnitude (a number below the floor is not a measurement).
* Enrichment happens before stripping: "certified retained" means stripping
  cannot complete over the horizon, **not** that a metal stays at background.

## Use the app

Open `app/index.html` (or the GitHub Pages URL once published). The app shows
four visibly labelled layers: **L1 exact** (closed-form retardation,
thresholds and certificate -- computed in the browser, no engine), **L2
experimental** (what the archived ensemble suggests for your point, reported
as a bracket from the nearest runs, never a bare number; this layer is a
navigation aid, not a result), **L2b dense grids** (on two 2-D slices every
lattice point is a real archived run: the app snaps your parameters to the
nearest lattice point and shows THAT run's measured results -- no
interpolation anywhere on the slice) and **L3 disclosure** (which run is
nearest, its hash, and how it differs from your point).

The app reads `data/*.json` and `data/*.json.gz` (gzip-compressed JSON) and
decompresses the gzip payloads in the browser with the `DecompressionStream`
API (`new DecompressionStream('gzip')`) -- a modern-browser feature, not a
library: there is no build step and no dependency.

Opened directly from `file://`, a browser refuses to read sibling files over
`fetch` (measured in Chrome 154 -- `fetch` and `XMLHttpRequest` both fail), so
the app falls back to `data/offline.js`, a `<script>`-loadable copy of the
three small exact-layer payloads, with the identical JSON text. The three
gzip payloads (the archive, the held-out runs and the grids) are not
duplicated: served over HTTP or from GitHub Pages all four layers work, and
from `file://` the exact layer works while the other layers say why they
cannot read their payloads and how to enable them (any static server, for
example `python -m http.server`).

## Run one point exactly (the engine path)

The engine is **not distributed here**: its source is released by its authors
under GPL-3.0 (see `NOTICE.md`), and no engine code or binary ships with this
repository. You build it from the pinned public source, or point the runner at
an existing build.

1. Install the Python dependencies: `pip install -r requirements.txt`.
2. Build the engine (Linux/macOS: use `gfortran` the same way).

```
# source: https://github.com/phydrus/source_code at commit b984da6
# (tarball sha256 eea3ae595189c75f1c0cc22dc4dd133b2ecbd6cc26be6baeaeb10a2b79cd8b2f)
# build inside the source folder, using its .FOR files:
gfortran -O2 -std=legacy -ffpe-summary=none -static \
  HYDRUS.FOR INPUT.FOR HYSTER.FOR MATERIAL.FOR OUTPUT.FOR \
  SINK.FOR SOLUTE.FOR TEMPER.FOR TIME.FOR WATFLOW.FOR -o hydrus.exe
```

3. Run one point:

```
python scripts/exact_run.py --point my_point.json --out out
```

The runner looks for the engine at `engine/bin/hydrus.exe` next to this
repository; put your build there, or pass `--engine <path-to-hydrus.exe>`.
The engine is invoked as `hydrus.exe <workspace> -1` (two arguments; the
workspace holds `SELECTOR.IN`, `PROFILE.DAT` and `ATMOSPH.IN`).

A point file is the JSON format the ensemble uses:

```
{"point_id": "my_point",
 "values": {"kd_organic_Cr": 120.0, "peat_thickness_m": 0.30}}
```

`values` keys are entry ids of `data/envelope.json`; an empty `values` means
"every entry at its adopted value". The runner recomputes the expectation
tables for your point, runs the same self-validation checks the study used
(gating failures refuse, nothing is executed), writes the three engine input
files, runs the engine, checks the expected outputs, and writes
`record.json` (the compact record schema) and `report.md` next to them.
`--smoke` truncates the horizon to 200 days for a quick install check --
the result is labelled NOT the study's configuration. `--dry-run` does
everything except invoking the engine. If no engine is found, the script
prints the build pointer above and stops; it never runs a stack trace at you.

A note on what "exact" reproduces: the study's archived baseline run is
reproduced byte-for-byte in `PROFILE.DAT`, `ATMOSPH.IN` and `solute1..5.out`
by the all-adopted point, with differences confined to the run-title line, the
wall-clock headers and the engine's uninitialised `Sorb` columns in
`NOD_INF.OUT` (documented in the study's anchor check). The anchor records
under `runs/anchors/` are what makes that check reprovable on your machine.

## The 188-character caveat

The engine builds each solute output filename in a fixed 200-character
Fortran buffer with a 12-character suffix. If the **workspace path** reaches
188 characters, the engine silently truncates `solute1.out` into a file named
`solute1` and the run is invalid. `exact_run.py` checks the predicted
workspace path before writing anything and refuses at or above the limit; keep
`--out` short (for example `C:\sm\out`, not a long nested project path).

## Licences and provenance

Code: MIT (`LICENSE`). Envelope, records and derived data: CC-BY-4.0
(`LICENSE-DATA`). Engine provenance and the reason no engine material ships:
`NOTICE.md`.

## How to cite

`CITATION.cff` carries the machine-readable citation. The joint paper this
repository accompanies is **not yet published**: its title in `CITATION.cff`
is a bracketed placeholder and its status is "in preparation". **The citation
will be updated with the journal, volume, pages and DOI on acceptance.**
Until then, cite this repository (and, for the modelling results, the report
`runs/ENS_robustness_20261002.md`).

Data attribution required by CC-BY-4.0: "VILNIUS TECH, Department of
Mathematical Modelling -- Heavy-metal migration parameter envelope and
ensemble records". Code: MIT.

## Reproducibility

* Records are written with sorted keys and no timestamps: the same run hashes
  to the same bytes everywhere.
* `scripts/public_repo_gate.py` (in the working repository) fails the export on
  engine material, co-author material, absolute paths, engine outputs and
  undeclared files; the export you are reading passed it.
* `MANIFEST.json` lists every shipped file with its size and sha256, except the
  three `app/` files, which are declared hashless by design so the app can be
  rebuilt without invalidating the manifest; any edit of a copied or generated
  payload file is detectable.

The full references behind the envelope's numbers are not duplicated here: each
entry carries its own cite in `data/envelope.json` and
`envelope/parameter_envelope.yaml`, and the report
(`runs/ENS_robustness_20261002.md`) and the `verification/` derivations carry
the bibliographic detail for the values they introduce.

## Regenerating this tree

The tree is written by `scripts/web_export.py` in the study repository. Every
copied or generated file is overwritten on the next export. The three files
under `app/` are authored (`app.js`, `style.css`, and the real `index.html`)
and are never overwritten: the generator writes a placeholder `index.html` only
when none exists. Re-export therefore happens **in place**, into this
directory. Exporting into a fresh directory yields the placeholder page and no
`app.js`, so the result is incomplete.

<!-- generated by scripts/web_export.py from experiments/sm-migration; do not edit here -- edit the source and re-export -->
