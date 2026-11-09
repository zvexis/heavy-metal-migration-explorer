#!/usr/bin/env python
"""Run one envelope point through the certified engine, exactly.

THE PUBLIC-USER PATH
====================
This is the script a user of the public tool executes to reproduce ONE point
of the parameter envelope in full: the same generator, the same loader, the
same 168 self-validation checks, the same certified engine, and the same
compact-record code path the ensemble used.

    python scripts/exact_run.py --point runs/ENS/points/CTL_basisA.json \\
        --out runs/exact
    python scripts/exact_run.py --point my_point.json --out out --smoke
    python scripts/exact_run.py --point my_point.json --out out \\
        --engine /path/to/hydrus.exe

The point file format is the one the ensemble uses
(``runs/ENS/points/*.json``)::

    {"point_id": "my_point",
     "values": {"kd_organic_Cr": 120.0, ...}}

whose ``values`` keys are entry ids of ``envelope/parameter_envelope.yaml``
(plus the direct-IC keys ``ic_c0star_<metal>`` / ``ic_cb_<metal>`` that the
generator documents). An empty ``values`` mapping means "every entry at its
adopted value".

PIPELINE (each stage gates the next)
====================================
1. point file -> :func:`ens_make_configs.generate_point`: asserted regex
   surgery on the verbatim text of ``config/e1_s0.yaml``, with the expectation
   tables (``r_expected``, ``aqueous_expected_mg_per_L``) and the grid/DT
   ceilings RECOMPUTED for the point;
2. :func:`e1.config.load_config` on the generated file -- the D39 guard
   re-checks the recomputed tables, so a stale table cannot load;
3. :func:`e1.checks.run_self_validation` (168 checks, 159 gating): any gating
   failure REFUSES before the engine is invoked, with the failed check names;
4. :func:`e1.writers.write_all_inputs` -- SELECTOR.IN, PROFILE.DAT, ATMOSPH.IN
   written into the run workspace;
5. the certified engine (see ENGINE RESOLUTION below);
6. :func:`e1.runner.assert_outputs_exist` -- a missing ``solute<i>.out`` is the
   known pre-4.08-misparse signature and fails loudly, never silently;
7. parse (T_LEVEL/BALANCE/NOD_INF), the mechanical run checks, and the same
   measurement code path the ensemble harvest used
   (:func:`ens_harvest.measure_run`);
8. one compact record (the :mod:`e1.records` schema) and a short Markdown
   report, both in the run workspace.

ENGINE RESOLUTION -- THE ENGINE IS NOT SHIPPED
==============================================
1. ``--engine PATH`` if given, else
2. ``engine/bin/hydrus.exe`` next to this repository.

When neither exists the run stops BEFORE anything is executed, with the build
pointer printed as plain text (never a stack trace): the pinned public source
(``github.com/phydrus/source_code``, commit ``b984da6``), the tarball sha256
recorded in ``engine/PROVENANCE.md``, and the two build recipes
(``engine/build-windows.md``, ``engine/Dockerfile``). Binary hashes are
compiler-dependent and are recorded, never compared (plan section 3).

THE 188-CHARACTER WORKSPACE PATH TRAP
=====================================
The engine builds each solute output name in a fixed ``character*200`` Fortran
buffer with a 12-character suffix; a workspace path of 188 characters or more
silently truncates ``solute<i>.out`` to an extension-less ``solute<i>``
(:data:`e1.runner.MAX_SAFE_WORKSPACE_PATH_LEN` documents the measurement).
The predicted workspace path ``<out>/<point_id>`` is therefore checked BEFORE
anything is written; a path at or over the limit is refused by name with the
length, the limit and the two ways to shorten it.

--smoke
=======
Truncates the horizon to 200 d (and keeps only the point's print times that
fall inside it) so a fresh engine install can be checked in seconds. Packed
modelling, not a result: the smoke point is NOT the paper's configuration
(3650 d), and every artefact says so -- the config carries a comment on the
edited lines, the report opens with a warning block, and the record is tier
``smoke`` with a note. A point whose ``T_pond_d`` is at or beyond the smoke
horizon is refused: the ponded phase is the point of the run.

--dry-run
=========
Stages 1-4 and nothing else: config, load, the 168 checks, the three input
files are written, then the script stops and SAYS SO. No engine invocation.
This is how a fresh checkout can be verified without building the engine.

Exit codes: 0 = success; 1 = refusal (missing engine, path budget, point
outside the envelope, gating self-validation failure, missing engine output);
2 = usage error.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import typing as t
from datetime import datetime, timezone
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "src"))
sys.path.insert(0, str(PROJECT_ROOT / "scripts"))

import ens_harvest                                          # noqa: E402
import ens_make_configs                                     # noqa: E402
from e1 import checks as e1checks                           # noqa: E402
from e1 import config as e1config                           # noqa: E402
from e1 import envelope as e1env                           # noqa: E402
from e1 import grid as e1grid                               # noqa: E402
from e1 import parsers                                      # noqa: E402
from e1 import records as e1records                         # noqa: E402
from e1 import runner                                       # noqa: E402
from e1 import writers                                      # noqa: E402

DEFAULT_ENGINE_REL = Path("engine") / "bin" / "hydrus.exe"

#: The build pointer printed when no engine is found. Plain text, no traceback.
BUILD_POINTER = """\
[exact-run] No engine found, so NOTHING WAS RUN. Build or point at one:

  source   : https://github.com/phydrus/source_code  commit b984da6
             (tarball sha256 eea3ae595189c75f1c0cc22dc4dd133b2ecbd6cc26be6baeaeb10a2b79cd8b2f)
  windows  : engine/build-windows.md  (gfortran, the exact certified command line)
  linux    : engine/Dockerfile        (docker build -t hydrus1d:4.08 engine)
  already built elsewhere: rerun with --engine <path-to-hydrus.exe>

The engine is NOT redistributed here: the HYDRUS-1D kernel's licence status is
unverified (see engine/PROVENANCE.md). We ship the recipe, not the binary."""

#: Smoke horizon [d]. The paper's configuration runs to 3650 d; 200 d reaches
#: the day-182 sampling moment with 18 days of post-pond phase and finishes in
#: seconds.
SMOKE_TMAX_D = 200.0

#: The report's public disclaimer, printed verbatim in every report.
DISCLAIMER = (
    "These parameters are not calibrated to any site. Several have no "
    "measurement behind them at all (the envelope records a provenance "
    "letter per entry). Substitute your own numbers and see what changes.")


class ExactRunRefused(RuntimeError):
    """The run cannot proceed, with a named reason. Never a traceback."""


# ---------------------------------------------------------------------------
# Engine resolution
# ---------------------------------------------------------------------------

def resolve_engine(explicit: t.Optional[Path]) -> Path:
    """The engine executable, or a refusal carrying the build pointer.

    Resolution: ``--engine`` when given, else ``engine/bin/hydrus.exe`` under
    this repository. A path that was given but does not exist is reported as
    such -- never silently replaced by the default.
    """
    if explicit is not None:
        path = Path(explicit).resolve()
        if not path.is_file():
            raise ExactRunRefused(
                f"--engine {path} does not exist or is not a file.\n"
                + BUILD_POINTER)
        return path
    default = (PROJECT_ROOT / DEFAULT_ENGINE_REL).resolve()
    if not default.is_file():
        raise ExactRunRefused(
            f"engine not found at {default}.\n" + BUILD_POINTER)
    return default


def sha256_file(path: Path) -> str:
    return ens_harvest.sha256_file(Path(path))


# ---------------------------------------------------------------------------
# The smoke edit (tMax + print times only)
# ---------------------------------------------------------------------------

#: ``([ \t].*)?$`` and not ``(\s.*)?$``: ``\s`` matches a NEWLINE, so the
#: looser form swallowed the following line into the match (measured while
#: writing this: ``print_times_d`` disappeared from the smoke config).
SMOKE_EDITS = (
    (re.compile(r"^  tMax_d: 3650\.0([ \t].*)?$", re.M),
     f"  tMax_d: {SMOKE_TMAX_D:.1f}"
     "   # SMOKE RUN: horizon truncated from 3650 d; NOT the paper's configuration",
     "tMax_d"),
    (re.compile(r"^  print_times_d: \[2, 8, 30, 182, 365, 3650\]([ \t].*)?$", re.M),
     "  print_times_d: [2, 8, 30, 182]"
     "   # SMOKE RUN: only the print times inside the 200 d horizon",
     "print_times_d"),
)


def apply_smoke(text: str) -> t.Tuple[str, t.List[str]]:
    """Truncate the generated config to the smoke horizon; asserted surgery.

    Both substitutions must match EXACTLY once (the same contract the
    generator's ``_sub_once`` enforces); a config that does not present both
    lines in their base-file form is refused rather than edited blindly.
    Returns the edited text and the list of edited keys.
    """
    edited = []
    for pattern, replacement, name in SMOKE_EDITS:
        matches = pattern.findall(text)
        if len(matches) != 1:
            raise ExactRunRefused(
                f"smoke edit of {name!r}: expected exactly one match of "
                f"{pattern.pattern!r} in the generated config, found "
                f"{len(matches)}. The smoke path only knows the base layout; "
                "run without --smoke (full 3650 d) instead.")
        text = pattern.sub(lambda m, r=replacement: r, text, count=1)
        edited.append(name)
    return text, edited


# ---------------------------------------------------------------------------
# Record + report
# ---------------------------------------------------------------------------

HASHED_OUTPUTS = ens_harvest.HASHED_OUTPUTS


def build_record(ws: Path, point_id: str, tier: str, cfg, *, smoke: bool,
                 sv_summary: dict, exit_code: int, runtime_s: float,
                 note: str) -> dict:
    """The compact record, from the same measurement path the ensemble used."""
    envelope = e1env.load_envelope()
    factors = ens_harvest.factors_from_config(envelope, cfg)
    factors["solute_ic_mode"] = str(cfg.solute_ic_mode)
    factors["print_times_d"] = ens_harvest._print_times_str(
        cfg.time["print_times_d"])
    measured = ens_harvest.measure_run(cfg, ws)

    config_path = ws / "config_used.yaml"
    hashes = {}
    for name in HASHED_OUTPUTS:
        if (ws / name).is_file():
            hashes[name] = "sha256:" + sha256_file(ws / name)
    for path in sorted(ws.glob("solute*.out")):
        hashes[path.name] = "sha256:" + sha256_file(path)
    if not hashes:
        raise ExactRunRefused(f"{ws} holds no engine output to hash")

    notes = [
        f"exact_run.py: {sv_summary['gating_passed']}/"
        f"{sv_summary['gating_total']} gating self-validation checks passed "
        f"({sv_summary['total']} total); non-gating failures "
        f"{sv_summary['reported_failures']}",
        f"print_times_d={ens_harvest._print_times_str(cfg.time['print_times_d'])}",
        f"solute_ic_mode={cfg.solute_ic_mode}",
        note,
    ]
    if smoke:
        notes.append(
            f"SMOKE RUN: time.tMax_d truncated to {SMOKE_TMAX_D:g} d; this is "
            "NOT the paper's configuration (3650 d) -- an install check only")
    notes.append(
        "m0_peat_g_per_m2 and floor_pct are on the PEAT-node basis "
        "(W1_sweep_full.csv's M0_g_m2, the archived mask); "
        "m0_column_g_per_m2 is the whole-column ConcVol(t=0) that criterion "
        "C4 divides by (schema split, P1b1 2026-10-02)")
    notes.append("m0_column_g_per_m2=" + json.dumps(
        {m: round(v, 9) for m, v in sorted(measured["column_m0"].items())},
        sort_keys=True))

    record = e1records.build_record(
        identity=dict(
            run_id=point_id,
            tier=tier,
            scenario=str(cfg.scenario_id),
            workspace=ens_harvest.rel_posix(ws),
            config_path=ens_harvest.rel_posix(config_path),
            config_sha256=sha256_file(config_path),
            t_max_d=measured["t_max_d"],
            t_pond_d=measured["t_pond_d"],
        ),
        factors=factors,
        flow=measured["flow"],
        metals=measured["metals"],
        checks=dict(
            n_total=int(sv_summary["total"]),
            n_pass=int(sv_summary["total"] - sv_summary["reported_failed"]),
            gating_all_pass=bool(
                sv_summary["gating_passed"] == sv_summary["gating_total"]),
            engine_exit_code=int(exit_code),
            notes=notes,
        ),
        masks=measured["masks"],
        output_hashes=hashes,
    )
    return record


def _display(path: Path) -> str:
    """Project-relative POSIX path when inside the project, else as given.

    The report is generated on the user's own machine; keeping paths relative
    when they can be means a shared report does not carry a home directory.
    """
    return ens_harvest.rel_posix(Path(path))


def render_report(ws: Path, point_file: Path, meta: dict, cfg, record: dict,
                  engine: t.Optional[Path], rr, mech: t.List, *, dry_run: bool,
                  smoke: bool, edited: t.List[str], sv_summary: dict) -> str:
    """The short Markdown report shipped beside the record."""
    ident = record["identity"]
    lines: t.List[str] = []
    lines.append(f"# Exact run: `{ident['run_id']}`")
    lines.append("")
    if smoke:
        lines += [
            "> ## SMOKE RUN -- NOT THE PAPER'S CONFIGURATION",
            f"> The horizon was truncated to {SMOKE_TMAX_D:g} d",
            f"> (edited: {', '.join(edited)}). This run checks that the engine",
            "> is installed and the pipeline works; it is NOT a result and must",
            "> not be quoted as one. Rerun without `--smoke` for the 3650 d",
            "> configuration.",
            "",
        ]
    lines.append("> " + DISCLAIMER)
    lines.append("")
    lines.append(f"- point file: `{_display(point_file)}`")
    lines.append(f"- config used: `{ident['config_path']}` "
                 f"(sha256 `{ident['config_sha256'][:16]}...`)")
    lines.append(f"- workspace: `{ident['workspace']}`")
    lines.append(f"- workspace path length: {len(str(ws))} characters "
                 f"(engine limit {runner.MAX_SAFE_WORKSPACE_PATH_LEN})")
    lines.append(f"- run tier: `{ident['tier']}`; t_max = {ident['t_max_d']:g} d, "
                 f"T_pond = {ident['t_pond_d']:g} d")
    lines.append("")
    lines.append("## Point")
    lines.append("")
    given = meta.get("given_overrides") or []
    lines.append("- explicit overrides: "
                 + (", ".join(f"`{k}`" for k in given) if given
                    else "none (every entry at its adopted value)"))
    lines.append(f"- realised geometry: sludge "
                 f"{meta['realised_geometry']['sludge_m']:g} m, peat "
                 f"{meta['realised_geometry']['peat_m']:g} m, water table "
                 f"{meta['realised_geometry']['water_table_m']:g} m below the "
                 "sludge surface")
    lines.append(f"- grid: {meta['n_nodes']} nodes, dt ceiling "
                 f"{meta['dt_max_d']:g} d")
    lines.append("")
    if dry_run:
        lines += ["## Dry run", "",
                  "Everything up to (and including) writing the three engine "
                  "input files completed; the engine was NOT invoked.",
                  ""]
    lines.append("## Self-validation")
    lines.append("")
    lines.append(f"{sv_summary['gating_passed']}/{sv_summary['gating_total']} "
                 f"gating checks passed ({sv_summary['total']} total; "
                 f"non-gating failures: "
                 f"{sv_summary['reported_failures'] or 'none'}).")
    lines.append("")
    lines.append("## Engine")
    lines.append("")
    if engine is not None:
        lines.append(f"- `{_display(engine)}` (sha256 "
                     f"`{sha256_file(engine)[:16]}...`; "
                     "binary hashes are compiler-dependent and are recorded, "
                     "never compared -- plan section 3)")
    if rr is not None:
        lines.append(f"- exit code {rr.exit_code}, wall clock "
                     f"{rr.runtime_seconds:.2f} s")
    elif not dry_run:
        lines.append("- not invoked (dry run)")
    lines.append("")
    lines.append("## Result at the sampling moment (day 182)")
    lines.append("")
    lines.append("Depth-mean total concentration over the peat nodes, as the "
                 "percentage of the run's own background. `floor %` is the "
                 "run's own mass-balance resolution floor at day 182; a value "
                 "below it is reported as STRIPPED and never quoted as a "
                 "magnitude (plan claim criteria).")
    lines.append("")
    lines.append("| metal | c (mg/L) | % of background | floor % | regime |")
    lines.append("|---|---:|---:|---:|---|")
    for metal in e1records.METALS:
        blk = record["metals"][metal]
        lines.append(
            f"| {metal} | {blk['c_mean_mg_per_l']:.6g} | "
            f"{blk['pct_of_background']:.4g} | {blk['floor_pct']:.4g} | "
            f"{blk['regime']} |")
    lines.append("")
    lines.append("**Regimes**: STRIPPED = below the run's own mass-balance "
                 "floor (never quoted as a magnitude); DEPLETED < 80 %; "
                 "NEAR_BACKGROUND 80-120 %; ENRICHED > 120 %.")
    lines.append("")
    flow = record["flow"]
    lines.append("## Water (cumulative infiltration at the top boundary)")
    lines.append("")
    lines.append(f"- at the end of ponding (t = {ident['t_pond_d']:g} d): "
                 f"{flow['w_pond_m']:.6g} m")
    lines.append(f"- at day 182: {flow['w_182_m']:.6g} m")
    lines.append(f"- at the horizon (t = {ident['t_max_d']:g} d): "
                 f"{flow['w_end_m']:.6g} m")
    lines.append("")
    if mech:
        flagged = [c for c in mech if not c.passed]
        lines.append("## Mechanical run checks")
        lines.append("")
        lines.append(f"{len(mech) - len(flagged)}/{len(mech)} passed; "
                     f"flagged: "
                     f"{', '.join(c.name for c in flagged) if flagged else 'none'}.")
        lines.append("")
    lines.append("## Record")
    lines.append("")
    lines.append(f"- schema: `e1.records` version "
                 f"{record['schema_version']}")
    lines.append(f"- record: `{_display(ws / 'record.json')}`")
    lines.append(f"- per-metal tables, the full factor set and the "
                 "engine-output sha256 values are in the record; the config "
                 "the run actually used is `config_used.yaml` beside it.")
    lines.append("")
    lines.append("## Reproduce")
    lines.append("")
    cmd = (f"python scripts/exact_run.py --point \"{_display(point_file)}\" "
           f"--out \"{_display(ws.parent)}\"")
    if smoke:
        cmd += " --smoke"
    lines.append("```")
    lines.append(cmd)
    lines.append("```")
    lines.append("")
    lines.append("The engine is not distributed with this tool; build it from "
                 "the pinned public source (see `NOTICE.md` / "
                 "`engine/PROVENANCE.md` in the project) and pass `--engine` "
                 "if it is not at `engine/bin/hydrus.exe`.")
    lines.append("")
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def run(point_file: Path, out_dir: Path, engine_arg: t.Optional[Path], *,
        smoke: bool, dry_run: bool) -> int:
    """The pipeline of the module docstring, then the record and the report."""
    point_file = point_file if point_file.is_absolute() else (PROJECT_ROOT / point_file)
    out_dir = out_dir if out_dir.is_absolute() else (PROJECT_ROOT / out_dir)

    # ---- engine resolution first: a missing engine must cost nothing ------
    engine: t.Optional[Path] = None
    if not dry_run:
        engine = resolve_engine(engine_arg)

    # ---- stage 1: point -> config ----------------------------------------
    envelope = e1env.load_envelope()
    _point_id, _given, sampled, _direct = ens_make_configs.load_point(
        point_file, envelope)                       # refuses unknown ids
    # The range check runs HERE, before the workspace is created, so a point
    # outside the approved envelope leaves nothing behind (the generator
    # would refuse it later, but by then the directory exists).
    ens_make_configs._validate_ranges(sampled, envelope)

    # The workspace name is the point id; check the path budget BEFORE any
    # write, using the same limit the engine's Fortran buffer imposes.
    point_id = _point_id
    ws = (out_dir / point_id).resolve()
    if len(str(ws)) >= runner.MAX_SAFE_WORKSPACE_PATH_LEN:
        raise ExactRunRefused(
            f"the run workspace would be {len(str(ws))} characters "
            f"({ws}), at or above the engine's "
            f"{runner.MAX_SAFE_WORKSPACE_PATH_LEN}-character path limit. The "
            "engine's Fortran path buffer truncates solute<i>.out beyond it "
            "(e1.runner.MAX_SAFE_WORKSPACE_PATH_LEN). Shorten --out, or run "
            "from a shorter point of the tree.")
    print(f"[exact-run] point {point_id!r}: {len(sampled)} envelope entries "
          f"({len(_given)} given, rest at their adopted values)")
    print(f"[exact-run] workspace: {ws} ({len(str(ws))} chars, limit "
          f"{runner.MAX_SAFE_WORKSPACE_PATH_LEN})")

    ws.mkdir(parents=True, exist_ok=True)
    base_text = ens_make_configs.BASE.read_text(encoding="utf-8")
    base_raw = __import__("yaml").safe_load(base_text)
    meta = ens_make_configs.generate_point(
        point_file, ws, "smoke" if smoke else "exact",
        envelope, base_text, base_raw)
    gen_path = ws / f"{point_id}.yaml"

    # ---- smoke surgery (documented, asserted, tMax + print times only) ----
    edited: t.List[str] = []
    if smoke:
        text = gen_path.read_text(encoding="utf-8")
        text, edited = apply_smoke(text)
        gen_path.write_text(text, encoding="utf-8", newline="\n")
        print(f"[exact-run] SMOKE: edited {', '.join(edited)} "
              f"(horizon {SMOKE_TMAX_D:g} d) -- NOT the paper's configuration")

    # config_used.yaml is the byte-copy the run certifies; every later stage
    # reads it, so the smoke edit is part of the certified artifact.
    config_used = ws / "config_used.yaml"
    config_used.write_bytes(gen_path.read_bytes())

    def refuse(msg: str) -> None:
        raise ExactRunRefused(msg)

    # ---- stage 2: load_config (the D39 expectation-table guard) -----------
    try:
        cfg = e1config.load_config(config_used)
    except Exception as exc:                            # noqa: BLE001
        refuse(f"load_config refused the generated config: "
               f"{type(exc).__name__}: {exc}")
    t_pond = float(cfg.bc["top_flow"]["T_pond_d"])
    if smoke and t_pond >= SMOKE_TMAX_D:
        refuse(
            f"this point's T_pond = {t_pond:g} d is at or beyond the smoke "
            f"horizon {SMOKE_TMAX_D:g} d: --smoke cannot exercise the ponded "
            "phase, which is the point of the run. Run without --smoke (the "
            "full 3650 d configuration).")
    print(f"[exact-run] config loaded: {cfg.scenario_id}, "
          f"{len(cfg.materials)} materials, {cfg.n_solutes} solutes, "
          f"tMax={float(cfg.time['tMax_d']):g} d, "
          f"T_pond={t_pond:g} d")

    # ---- stage 4: inputs ---------------------------------------------------
    grid = e1grid.build_grid(cfg)
    written = writers.write_all_inputs(cfg, grid, ws)
    print(f"[exact-run] wrote " + ", ".join(
        f"{name} ({path.stat().st_size} B)" for name, path in written.items()))

    # ---- stage 3 (after the files exist): the 168 self-validation checks --
    try:
        sv = e1checks.run_self_validation(
            cfg, grid, written["PROFILE.DAT"],
            selector_in_path=written["SELECTOR.IN"],
            atmosph_in_path=written["ATMOSPH.IN"])
    except e1checks.SelfValidationError as exc:
        (ws / "exact_run_summary.json").write_text(json.dumps(dict(
            point_id=point_id, status="self_validation_failed",
            workspace=ens_harvest.rel_posix(ws),
            message=str(exc), smoke=bool(smoke),
        ), indent=1), encoding="utf-8", newline="\n")
        print(f"[exact-run] REFUSED: pre-run self-validation failed; the "
              f"engine was NOT invoked.\n{exc}", file=sys.stderr)
        return 1
    sv_summary = e1checks.summarize_self_validation(sv)
    print(f"[exact-run] self-validation: {sv_summary['gating_passed']}/"
          f"{sv_summary['gating_total']} gating checks passed "
          f"({sv_summary['total']} total; non-gating failures: "
          f"{sv_summary['reported_failures'] or 'none'})")

    if dry_run:
        print("[exact-run] DRY RUN complete: config, load, checks and the "
              "three engine input files are done; the engine was NOT invoked.")
        (ws / "exact_run_summary.json").write_text(json.dumps(dict(
            point_id=point_id, status="dry_run",
            workspace=ens_harvest.rel_posix(ws),
            self_validation=sv_summary, smoke=bool(smoke),
        ), indent=1), encoding="utf-8", newline="\n")
        return 0

    # ---- stage 5: the engine (exactly once) -------------------------------
    print(f"[exact-run] engine: {engine} (sha256 {sha256_file(engine)[:16]}...)")
    rr = runner.run_engine(engine, ws, timeout_seconds=1800.0)
    print(f"[exact-run] engine exit={rr.exit_code}, "
          f"runtime={rr.runtime_seconds:.2f} s")
    if rr.stdout.strip():
        (ws / "engine_stdout.txt").write_text(rr.stdout, encoding="utf-8",
                                              errors="replace")
    if rr.stderr.strip():
        (ws / "engine_stderr.txt").write_text(rr.stderr, encoding="utf-8",
                                              errors="replace")

    # ---- stage 6: expected outputs ----------------------------------------
    try:
        solute_paths = runner.assert_outputs_exist(ws, cfg.n_solutes)
    except runner.EngineOutputMissingError as exc:
        print(f"[exact-run] REFUSED: output check failed.\n{exc}",
              file=sys.stderr)
        return 1

    # ---- stage 7: parse + mechanical checks -------------------------------
    t_level = parsers.parse_t_level(ws / "T_LEVEL.OUT")
    bal = parsers.parse_balance(ws / "BALANCE.OUT")
    bal_sum = parsers.summarize_balance(bal)
    nod = parsers.parse_nod_inf(ws / "NOD_INF.OUT", cfg.n_solutes, cfg.solutes)
    mech = e1checks.mechanical_checks(cfg, rr, t_level, bal_sum, nod)
    (ws / "CHECKS.md").write_text(
        e1checks.render_checks_md(cfg, sv, mech, rr), encoding="utf-8")

    # ---- stage 8: record + report -----------------------------------------
    tier = "smoke" if smoke else "exact"
    record = build_record(
        ws, point_id, tier, cfg, smoke=smoke, sv_summary=sv_summary,
        exit_code=rr.exit_code, runtime_s=rr.runtime_seconds,
        note=f"exact_run.py end-to-end run of point {point_id!r}"
             + (" (SMOKE horizon)" if smoke else ""))
    e1records.write_record(record, ws / "record.json")

    (ws / "exact_run_summary.json").write_text(json.dumps(dict(
        point_id=point_id, status="ok", tier=tier,
        workspace=ens_harvest.rel_posix(ws),
        config=ens_harvest.rel_posix(config_used),
        config_sha256=record["identity"]["config_sha256"],
        engine=str(engine), engine_sha256=sha256_file(engine),
        engine_exit_code=rr.exit_code, engine_runtime_s=rr.runtime_seconds,
        self_validation=sv_summary,
        mechanical_checks=[dict(name=c.name, passed=bool(c.passed),
                                message=c.message) for c in mech],
        n_mechanical_flagged=int(sum(not c.passed for c in mech)),
        smoke=bool(smoke), smoke_edited=edited,
        record_sha256=sha256_file(ws / "record.json"),
        run_utc=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ"),
    ), indent=1), encoding="utf-8", newline="\n")

    report = render_report(ws, point_file, meta, cfg, record, engine, rr, mech,
                           dry_run=False, smoke=smoke, edited=edited,
                           sv_summary=sv_summary)
    (ws / "report.md").write_text(report, encoding="utf-8", newline="\n")

    flagged = [c for c in mech if not c.passed]
    print(f"[exact-run] mechanical checks flagged: {len(flagged)}/"
          f"{len(mech)}"
          + (f" ({', '.join(c.name for c in flagged)})" if flagged else ""))
    print(f"[exact-run] record: {ens_harvest.rel_posix(ws / 'record.json')}")
    print(f"[exact-run] report: {ens_harvest.rel_posix(ws / 'report.md')}")
    print(f"[exact-run] OK: {point_id}")
    for metal in e1records.METALS:
        blk = record["metals"][metal]
        print(f"[exact-run]   {metal:2s} {blk['pct_of_background']:10.4g} % of "
              f"background (floor {blk['floor_pct']:.4g} %), {blk['regime']}")
    return 0


def main(argv: t.Optional[t.List[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__.splitlines()[0],
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--point", type=Path, required=True,
                    help="point JSON file (envelope entry ids in 'values')")
    ap.add_argument("--out", type=Path, required=True,
                    help="run root; the workspace is <out>/<point_id>/")
    ap.add_argument("--engine", type=Path, default=None,
                    help="path to hydrus.exe (default: engine/bin/hydrus.exe)")
    ap.add_argument("--smoke", action="store_true",
                    help=f"truncate the horizon to {SMOKE_TMAX_D:g} d for an "
                         "install check; NOT the paper's configuration")
    ap.add_argument("--dry-run", action="store_true",
                    help="everything except the engine invocation; no engine "
                         "run, and no record/report")
    args = ap.parse_args(argv)

    try:
        return run(args.point, args.out, args.engine, smoke=args.smoke,
                   dry_run=args.dry_run)
    except ExactRunRefused as exc:
        print(f"[exact-run] REFUSED: {exc}", file=sys.stderr)
        return 1
    except ens_make_configs.PointRefused as exc:
        print(f"[exact-run] REFUSED: point cannot be realised: {exc}",
              file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
