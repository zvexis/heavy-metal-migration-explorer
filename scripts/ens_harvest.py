#!/usr/bin/env python
"""Harvest one engine run workspace into a compact record (``e1.records``).

PROVENANCE AND WHY
==================
Phase P1a of the approved plan (``i-discussed-with-dainius-wobbly-scott.md``)
turns every archived engine run into a small, self-describing JSON record
through the schema that already exists (``src/e1/records.py``; approved in P0,
``runs/ENS_P0_20261002.md``). This script is the only producer of those
records. It READS engine output and writes only under ``runs/ENS/``: it never
invokes the engine, never writes into a run workspace, and never modifies a
config.

WHAT IT MEASURES, AND WHICH ARCHIVED CONVENTION IT REPRODUCES
=============================================================
The per-metal quantities are the archived convention of
``runs/W1_tpond_20260816/analysis/w1_analyse.py`` and
``runs/S0_nosludge/20260812T082108Z/analysis/R1_decompose.py``:

    C_mean(t)  = (1/span) * trapezoid over the PEAT nodes of C_aq(z,t) dz
    C_b        = the same depth mean at t = 0
    pct        = 100 * C_mean(182) / C_b                     [% of background]
    M(t)       = trapezoid over the PEAT nodes of
                 (theta + rho_b*Kd*1e-3) * C_aq dz            [g/m2]
    floor_pct  = 100 * |CncBalT(t=182)| / M(0)               [% of background]

The peat mask is built from the run's OWN config (``material_at_depth``), so
it is the set of nodes the run's geometry calls peat -- 55 of 251 nodes,
z = 0.505 .. 0.775 m, span = 0.270 m for the archived baseline geometry
(``e1.records``' documented mask convention: the node exactly on the
sludge/peat interface belongs to the shallower material and is excluded).

The W1 CSV defines ``C_b`` as a single number because in the archived
standalone runs the initial peat profile is uniform (``solute_ic_mode``
defaults to ``back_converted_theta_s``). The V12 pair members run
``back_converted_theta_ic`` instead, where the initial profile varies with
theta(z,0), so ``C_b`` is defined here as the DEPTH MEAN of the t = 0 profile
-- identical to the W1 value whenever that profile is uniform, and the only
generalisation that keeps ``pct = 100`` at t = 0.

C4. ``cnc_bal_t_abs_g_per_m2`` is the run's MAX |CncBalT| over the printed
times and ``c4_overshoot_factor`` is that maximum over C4's own denominator,
``1e-3 * ConcVol_i(t = 0)`` from BALANCE.OUT (criterion C4 as stated in
``runs/E2_D18_absolute_mass_balance_20260812.md`` and computed by
``scripts/c4_overshoot_factors.py``, whose published baseline factors this
script reproduces -- see ``scripts/ens_archive_checks.py`` check D).

TWO BASES, STATED SO THEY ARE NOT CONFUSED. ``m0_peat_g_per_m2``,
``m_g_per_m2``, ``floor_pct`` and ``m_over_floor`` are on the PEAT-node basis
above (this is what ``W1_sweep_full.csv``'s ``M0_g_m2`` is, and check (a) of
P1a reproduces it). C4's factor is on the WHOLE-COLUMN basis, because that is
how the criterion is stated, and its denominator travels as the record's own
``m0_column_g_per_m2`` (``ConcVol_i(t=0)`` over the total region, g/m2). Since
the 2026-10-02 schema split (P1b1) the two are separate keys and the schema's
consistency check is written against each key's own identity, so a correct
record produces NO warning; the count is still captured and reported in the
index, where a non-zero value is now a finding rather than an expectation. The
whole-column values are also written into ``checks.notes`` so no stored factor
is orphaned.

IDENTITY -- WHY IC MODE AND PRINT LIST ARE CARRIED
==================================================
The V12 pair members differ from the standalone family in
``initial_conditions.solute_ic_mode`` (``back_converted_theta_ic`` vs the
default ``back_converted_theta_s``) and in the print-time list (24 entries vs
6). Both are recorded per run -- in the record (``factors``) and in the index
-- so a later reader cannot pool them by accident. The harvest REFUSES a
workspace whose transported solutes are not exactly the five metals: the V12
``v2`` members transport the single lumped pseudo-solute ``S``, which cannot
be decomposed per metal, so they are reported as skipped with that reason
rather than forced into a schema that does not describe them.

Usage
-----
    python scripts/ens_harvest.py --archived            # the 25 archived runs
    python scripts/ens_harvest.py --workspace runs/ENS/s01/T0_0001
    python scripts/ens_harvest.py --all                 # archived + every runs/ENS workspace
    python scripts/ens_harvest.py --archived --check    # re-harvest and compare only
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
import typing as t
import warnings
from pathlib import Path

import numpy as np
import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from e1 import config as e1config      # noqa: E402
from e1 import envelope as e1env       # noqa: E402
from e1 import parsers                 # noqa: E402
from e1 import records                 # noqa: E402

DEFAULT_RECORDS_DIR = PROJECT_ROOT / "runs" / "ENS" / "records"
DEFAULT_INDEX = DEFAULT_RECORDS_DIR / "index.json"

#: Engine outputs whose content hash is recorded (the record's ``output_hashes``
#: and the index). ``solute*.out`` are added when present.
HASHED_OUTPUTS = ("SELECTOR.IN", "PROFILE.DAT", "ATMOSPH.IN", "T_LEVEL.OUT",
                  "BALANCE.OUT", "NOD_INF.OUT", "OBS_NODE.OUT", "RUN_INF.OUT")

#: The archived run registry of P1a (the brief's list). ``config`` is the file
#: the run was made from; a workspace-local ``config_used.yaml`` wins when it
#: exists, because that is the byte-for-byte copy the run archived of itself.
ARCHIVED_RUNS: t.Tuple[dict, ...] = tuple(
    [dict(run_id="S0", workspace="runs/S0/20260730T102612Z",
          config="config/e1_s0.yaml",
          note="production baseline, 2026-07-30 (the manuscript's reference run)"),
     dict(run_id="S0_nosludge", workspace="runs/S0_nosludge/20260812T082108Z",
          config="config/e1_s0_nosludge.yaml",
          note="no-sludge control: sludge IC := background Cb, nothing else edited")]
    + [dict(run_id=f"W1_tp{tp:04d}",
            workspace=f"runs/W1_tpond_20260816/W1_tp{tp:04d}",
            config=f"config/w1/e1_w1_tp{tp:04d}.yaml",
            note=f"W1 bounded-supply sweep, T_pond = {tp} d")
       for tp in (2, 4, 10, 20, 40, 45, 50, 60, 70, 80, 90, 99, 120, 140, 160,
                  182, 183)]
    + [dict(run_id=f"V12_{pair}_{var}", workspace=f"runs/V12/{pair}/{var}",
            config=f"config/v12/e1_v12_{pair}_{var}.yaml",
            note=f"V12 pair {pair}, variant {var}"
                 + (" (five metals)" if var == "v1"
                    else " (single pseudo-solute S -- refused by this harvester)"))
       for pair in ("s0", "s2", "s3") for var in ("v1", "v2")]
)

#: Transported solutes this harvester can record. ``records.METALS`` is the
#: schema's own list; the check is a test (tests/test_records.py), not an
#: import-time side effect of this script.
HARVESTABLE_SOLUTES = ("Cr", "Zn", "Ni", "Cu", "Pb")


class HarvestRefused(RuntimeError):
    """A workspace exists but cannot be represented as a record, with a reason."""


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------

def sha256_file(path: Path) -> str:
    """Hex sha256 of a file's bytes."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rel_posix(path: Path) -> str:
    """Path relative to the project root, POSIX separators, for records."""
    try:
        return path.resolve().relative_to(PROJECT_ROOT).as_posix()
    except ValueError:
        return path.resolve().as_posix()


def _print_times_str(times: t.Sequence[float]) -> str:
    """A print-time list as one deterministic string scalar."""
    return ",".join(f"{float(x):g}" for x in times)


#: Envelope axes documented as DIFFERENCES of config values rather than
#: literals, mirrored from ``scripts/ens_envelope_gate.py::DERIVED_ADOPTED``
#: (the authority; ``tests/test_harvest_derived.py`` asserts the two agree on
#: every archived config). Value order: (minuend, subtrahend) dotted paths.
DERIVED_FACTORS = {
    "sludge_thickness_m": ("geometry.materials[0].z_bottom_m",
                           "geometry.materials[0].z_top_m"),
    "peat_thickness_m": ("geometry.materials[1].z_bottom_m",
                         "geometry.materials[1].z_top_m"),
    # d_wt is measured below the SOIL surface (the sludge-peat interface), so
    # domain_length = sludge thickness + d_wt; the config comment on
    # geometry.domain_length_m states it.
    "water_table_depth_m": ("geometry.domain_length_m",
                            "geometry.materials[0].z_bottom_m"),
}


def _config_of(ws: Path, fallback: t.Optional[str]) -> Path:
    """The config to attribute to a run workspace.

    A workspace-local ``config_used.yaml`` wins: it is the copy the driver
    archived at run time (``run_a13_sweep.py`` / ``run_v12.py``), so it is what
    actually ran. The registry ``fallback`` covers the pre-2026-08-12 S0 runs,
    which archived no copy.
    """
    local = ws / "config_used.yaml"
    if local.is_file():
        return local
    if fallback:
        path = PROJECT_ROOT / fallback
        if path.is_file():
            return path
    raise HarvestRefused(
        f"no config found for {rel_posix(ws)}: neither config_used.yaml nor "
        f"the registry path {fallback!r} exists")


def _archived_checks(ws: Path) -> dict:
    """The run's own check counts, from the archive (never recomputed).

    Order of evidence: the driver's run summary (``a13_run_summary.json`` /
    ``v12_run_summary.json``), then a CHECKS markdown in the workspace or its
    ``analysis/`` directory (the pre-2026-08 S0 runs archived only that).
    Anything not found is reported as unknown rather than invented; the record
    then carries zeros with ``gating_all_pass`` False and a note saying so,
    which is the conservative direction (an unknown check is not a pass).
    """
    for name in ("a13_run_summary.json", "v12_run_summary.json"):
        summary_path = ws / name
        if summary_path.is_file():
            try:
                summary = json.loads(summary_path.read_text(encoding="utf-8"))
            except json.JSONDecodeError:
                continue
            sv = summary.get("self_validation") or {}
            if sv:
                return dict(
                    n_total=int(sv.get("total", 0)),
                    n_pass=int(sv.get("total", 0)) - int(sv.get("reported_failed", 0)),
                    gating_all_pass=bool(sv.get("reported_failed", 0) == 0
                                         and sv.get("gating_passed") == sv.get("gating_total")),
                    engine_exit_code=int(summary.get("exit_code", 0)),
                    notes=[f"checks from {name}: gating "
                           f"{sv.get('gating_passed')}/{sv.get('gating_total')}, "
                           f"non-gating failures {sv.get('reported_failures')}"],
                )
    candidates = [ws / "CHECKS.md"] + sorted((ws / "analysis").glob("CHECKS*.md"))
    for path in candidates:
        if not path.is_file():
            continue
        text = path.read_text(encoding="utf-8", errors="replace")
        for line in text.splitlines():
            if "self-validation checks passed" in line:
                m = re.search(r"(\d+)\s*/\s*(\d+)", line)
                if m:
                    n_pass, n_total = int(m.group(1)), int(m.group(2))
                    exit_code = 0
                    em = re.search(r"Engine exit code:\s*\*?\*?(\d+)",
                                   text)
                    if em:
                        exit_code = int(em.group(1))
                    return dict(
                        n_total=n_total, n_pass=n_pass,
                        gating_all_pass=(n_pass == n_total),
                        engine_exit_code=exit_code,
                        notes=[f"checks parsed from {rel_posix(path)} "
                               f"({path.name}); this run predates the per-run "
                               "summary JSON"],
                    )
    return dict(n_total=0, n_pass=0, gating_all_pass=False, engine_exit_code=0,
                notes=["check counts NOT ARCHIVED for this workspace; recorded "
                       "as 0/0 with gating_all_pass=false rather than guessed"])


# ---------------------------------------------------------------------------
# Factor resolution
# ---------------------------------------------------------------------------

def _dig(raw: dict, path: str):
    """Walk a dotted config path with optional ``[i]`` indices."""
    node = raw
    for chunk in path.split("."):
        m = re.match(r"^([^\[\]]*)(?:\[(\d+)\])?$", chunk)
        if not m:
            raise KeyError(path)
        key, idx = m.group(1), m.group(2)
        if key:
            node = node[key]
        if idx is not None:
            node = node[int(idx)]
    return node


def _sand_class_from_values(sand: dict) -> t.Optional[str]:
    """``Sand`` iff the sand block is the Carsel-Parrish Sand class verbatim.

    The envelope's second class (Loamy Sand) has no parameter table in the
    envelope, so a non-Sand block is reported as the class the GENERATOR wrote
    into ``provenance.ensemble`` (checked first) or left unresolved -- never
    guessed from six floats.
    """
    expected = {"theta_r": 0.045, "theta_s": 0.43, "alpha_1_per_m": 14.5,
                "n_vg": 2.68, "Ks_m_per_d": 7.128, "rho_b_kg_per_m3": 1500.0}
    for key, value in expected.items():
        if key in sand and float(sand[key]) != value:
            return None
    return "Sand"


def factors_from_config(envelope: e1env.Envelope, cfg) -> dict:
    """The run's realised point, keyed by envelope entry id.

    Preference order per entry:

    1. ``provenance.ensemble.realised_factors`` -- what the P1 generator wrote
       into the config it produced (the exact realised values, including the
       snapped geometry).
    2. The entry's ``config_path_num`` / ``config_path_den`` (the IC ratios).
    3. The entry's ``config_path``, resolved against the run's config, with
       three exceptions handled by :data:`DERIVED_FACTORS` (see below).
    4. For ``sand_vg_class``, a match against the Carsel-Parrish Sand values.

    An entry that resolves nowhere is OMITTED, never filled with the adopted
    value: a record that claims a factor it did not read is worse than a record
    with a gap. The linearity controls' basis-A point (C_b = 0) omits its
    ``ic_ratio_*`` entries by this rule, because the ratio is undefined there.

    THE DERIVED GEOMETRY ENTRIES (defect P3b-D1, fixed 2026-10-02). Three
    envelope axes are documented DIFFERENCES of config values, not config
    literals -- ``scripts/ens_envelope_gate.py::DERIVED_ADOPTED`` is the
    authority: sludge thickness = z_bottom - z_top of the sludge layer, peat
    thickness the same for the peat, and water-table depth = domain_length -
    sludge z_bottom (measured below the SOIL surface, not below the peat
    base). Reading the raw ``config_path`` for these put a z-coordinate
    (0.775) where a thickness (0.275) belongs and a domain length (1.5) where
    a depth (1.0) belongs. The pre-envelope archived anchors (S0, the
    no-sludge control, W1, V12) carry no ``realised_factors``, so they hit
    exactly this fallback and their records disagreed with every basis record
    about what ``peat_thickness_m`` and ``water_table_depth_m`` MEAN -- 22 of
    262 records, silently, until the web app's nearest-neighbour distance
    exposed it. The derived form is mirrored here (not imported) so this
    module stays importable without the gate's module-level state;
    ``tests/test_harvest_derived.py`` asserts the two agree on every config
    the archives hold.
    """
    written = (((cfg.raw.get("provenance") or {}).get("ensemble") or {})
               .get("realised_factors") or {})
    out: dict = {}
    for eid, entry in envelope.entries.items():
        if eid in written:
            out[eid] = written[eid]
            continue
        try:
            if "config_path_num" in entry and "config_path_den" in entry:
                num = float(_dig(cfg.raw, entry["config_path_num"]))
                den = float(_dig(cfg.raw, entry["config_path_den"]))
                if den == 0.0:
                    # The linearity controls' basis-A point sets C_b = 0, and
                    # the ratio C0*/Cb is then undefined. Omitted, like every
                    # entry that resolves nowhere: a record must not carry a
                    # factor it cannot read.
                    continue
                out[eid] = num / den
            elif eid in DERIVED_FACTORS:
                hi, lo = DERIVED_FACTORS[eid]
                out[eid] = float(_dig(cfg.raw, hi)) - float(_dig(cfg.raw, lo))
            elif eid == "sand_vg_class":
                sand = _dig(cfg.raw, entry["config_path"])
                cls = _sand_class_from_values(dict(sand))
                if cls is not None:
                    out[eid] = cls
            else:
                out[eid] = float(_dig(cfg.raw, entry["config_path"]))
        except (KeyError, TypeError, ValueError):
            continue
    return out


# ---------------------------------------------------------------------------
# The measurement
# ---------------------------------------------------------------------------

def _trap(x: np.ndarray, z: np.ndarray) -> float:
    """Trapezoid integral, spelled once (numpy 2 removed ``np.trapz``)."""
    return float(np.trapezoid(x, z))


def measure_run(cfg, ws: Path, *, t_sample: float = 182.0) -> dict:
    """Everything the record carries, measured from the workspace's outputs.

    Parameters
    ----------
    cfg : E1Config
        The run's config (loaded from its archived copy or the registry path).
    ws : Path
        Run workspace holding the engine outputs.
    t_sample : float, default 182.0
        Sample time [d] for the reported pct (day 182, the sampling moment).

    Returns
    -------
    dict
        ``flow``, ``metals``, ``masks``, ``t_pond_d`` and the raw per-metal
        C4 quantities.

    Raises
    ------
    HarvestRefused
        If the transported solutes are not the five metals, or a required
        output is missing, or the sample time is not among the printed times.
    """
    if tuple(cfg.solutes) != HARVESTABLE_SOLUTES:
        raise HarvestRefused(
            f"{rel_posix(ws)} transports {list(cfg.solutes)}, not "
            f"{list(HARVESTABLE_SOLUTES)}. The record schema names exactly the "
            "five metals; a single-field run (V12 variant 2) cannot be "
            "decomposed per metal and is not harvested.")

    for required in ("NOD_INF.OUT", "BALANCE.OUT", "T_LEVEL.OUT"):
        if not (ws / required).is_file():
            raise HarvestRefused(f"{rel_posix(ws)} has no {required}")

    ns = cfg.n_solutes
    nod = parsers.parse_nod_inf(ws / "NOD_INF.OUT", ns, list(cfg.solutes))
    bal = parsers.parse_balance(ws / "BALANCE.OUT")
    t_level = parsers.parse_t_level(ws / "T_LEVEL.OUT")

    t_max = float(cfg.time["tMax_d"])
    t_pond = float(cfg.bc["top_flow"]["T_pond_d"])

    def block(t: float):
        row = nod.query("time == @t")
        if row.empty:
            raise HarvestRefused(
                f"{rel_posix(ws)}: NOD_INF.OUT has no block at t = {t} d")
        return row.sort_values("z_m").reset_index(drop=True)

    b0 = block(0.0)
    b_sample = block(t_sample)
    z = b0["z_m"].to_numpy()
    mat_of_node = np.array([cfg.material_at_depth(zi).name for zi in z])
    peat = mat_of_node == "peat"
    if not peat.any():
        raise HarvestRefused(f"{rel_posix(ws)}: no node lies in the peat layer")
    span = float(z[peat][-1] - z[peat][0])
    if span <= 0.0:
        raise HarvestRefused(f"{rel_posix(ws)}: degenerate peat span {span!r}")

    metals: dict = {}
    column_m0: dict = {}
    for metal in cfg.solutes:
        c0 = b0[f"conc_{metal}"].to_numpy()[peat]
        c1 = b_sample[f"conc_{metal}"].to_numpy()[peat]
        c_b = _trap(c0, z[peat]) / span
        c_mean = _trap(c1, z[peat]) / span

        peat_mat = cfg.material_at_depth(float(z[peat][0]) + 1.0e-12)
        coeff = (b0["theta"].to_numpy()[peat]
                 + peat_mat.rho_b_kg_per_m3 * peat_mat.kd_L_per_kg[metal] * 1.0e-3)
        m0 = _trap(coeff * c0, z[peat])
        m_now = _trap(coeff * c1, z[peat])

        # The run's own resolution floor at the sample time, as W1 defines it:
        # |CncBalT|(t) over the peat's OWN initial inventory.
        err_row = bal.query("quantity == 'CncBalT' and solute == @si and time == @t",
                            local_dict={"si": cfg.solutes.index(metal) + 1, "t": t_sample})
        if err_row.empty:
            raise HarvestRefused(
                f"{rel_posix(ws)}: BALANCE.OUT has no CncBalT at t = {t_sample} d")
        cnc_sample = abs(float(err_row["value"].iloc[0]))

        # C4's numerator is the run's MAX over printed times; its denominator is
        # ConcVol_i(t=0) over the WHOLE domain (column 1 of the ConcVol row).
        cnc_rows = bal.query("quantity == 'CncBalT' and solute == @si",
                             local_dict={"si": cfg.solutes.index(metal) + 1})
        cnc_max = max((abs(float(v)) for v in cnc_rows["value"]), default=0.0)
        concvol0 = bal.query("quantity == 'ConcVol' and solute == @si and "
                             "time == 0.0 and region == 'total'",
                             local_dict={"si": cfg.solutes.index(metal) + 1})
        if concvol0.empty:
            raise HarvestRefused(
                f"{rel_posix(ws)}: BALANCE.OUT has no ConcVol(total, t=0) for {metal}")
        m0_column = float(concvol0["value"].iloc[0])
        column_m0[metal] = m0_column
        c4 = cnc_max / (1.0e-3 * m0_column) if m0_column > 0 else 0.0

        pct = 100.0 * c_mean / c_b
        floor_pct = 100.0 * cnc_sample / m0 if m0 > 0 else float("inf")
        resolved = bool(pct > floor_pct)
        if not resolved:
            regime = "STRIPPED"
        elif pct < 80.0:
            regime = "DEPLETED"
        elif pct <= 120.0:
            regime = "NEAR_BACKGROUND"
        else:
            regime = "ENRICHED"
        metals[metal] = dict(
            c_b_mg_per_l=c_b,
            c_mean_mg_per_l=c_mean,
            pct_of_background=pct,
            floor_pct=floor_pct,
            pct_resolved=resolved,
            m0_peat_g_per_m2=m0,
            m0_column_g_per_m2=m0_column,
            m_g_per_m2=m_now,
            cnc_bal_t_abs_g_per_m2=cnc_max,
            m_over_floor=(m_now / cnc_sample) if cnc_sample > 0 else None,
            c4_overshoot_factor=c4,
            regime=regime,
        )

    def at_time(t: float) -> float:
        row = t_level.iloc[(t_level["time"] - t).abs().argmin()]
        return abs(float(row["sum_vTop"]))

    flow = dict(
        w_pond_m=at_time(t_pond),
        w_182_m=at_time(t_sample),
        w_end_m=abs(float(t_level.iloc[-1]["sum_vTop"])),
        q_pond_m_per_d=float(cfg.bc["top_flow"]["prec_ponded_m_per_d"]),
        q_post_m_per_d=float(cfg.bc["top_flow"]["prec_postpond_m_per_d"]),
    )
    masks = dict(peat_nodes=int(peat.sum()), peat_z_top_m=float(z[peat][0]),
                 peat_z_bottom_m=float(z[peat][-1]), peat_span_m=span)
    return dict(flow=flow, metals=metals, masks=masks, t_pond_d=t_pond,
                t_max_d=t_max, column_m0=column_m0)


# ---------------------------------------------------------------------------
# One workspace -> one record
# ---------------------------------------------------------------------------

def harvest_workspace(record_dir: Path, run_id: str, ws: Path, *,
                      tier: str, config_hint: t.Optional[str] = None,
                      note: t.Optional[str] = None,
                      check: bool = False) -> dict:
    """Build (and write) one record plus its index entry.

    Parameters
    ----------
    record_dir : Path
        ``runs/ENS/records``.
    run_id : str
        Unique id, also the record file name stem.
    ws : Path
        Run workspace.
    tier : str
        ``"archived"`` or the ensemble tier the caller ran.
    config_hint : str, optional
        Project-relative config path, used when the workspace archived none.
    note : str, optional
        Free-text provenance line for the index.
    check : bool
        Build the record and compare it with the one on disk; write nothing.
        Exit-relevant differences are reported by the caller.

    Returns
    -------
    dict
        The index entry (``status`` is ``"harvested"`` or ``"check_ok"`` /
        ``"check_drift"``).

    Raises
    ------
    HarvestRefused
        With a named reason; the caller records it as skipped.
    """
    config_path = _config_of(ws, config_hint)
    cfg = e1config.load_config(config_path)
    scenario = str(cfg.scenario_id)

    envelope = e1env.load_envelope()
    factors = factors_from_config(envelope, cfg)
    factors["solute_ic_mode"] = str(cfg.solute_ic_mode)
    factors["print_times_d"] = _print_times_str(cfg.time["print_times_d"])

    measured = measure_run(cfg, ws)

    checks = _archived_checks(ws)
    notes = list(checks.pop("notes", []))
    notes.append(f"print_times_d={_print_times_str(cfg.time['print_times_d'])}")
    notes.append(f"solute_ic_mode={cfg.solute_ic_mode}")
    notes.append("m0_peat_g_per_m2 and floor_pct are on the PEAT-node basis "
                 "(W1_sweep_full.csv's M0_g_m2, the archived mask); "
                 "m0_column_g_per_m2 is the whole-column ConcVol(t=0) that "
                 "criterion C4 divides by (schema split, P1b1 2026-10-02)")
    notes.append("m0_column_g_per_m2=" + json.dumps(
        {m: round(v, 9) for m, v in sorted(measured["column_m0"].items())},
        sort_keys=True))

    hashes = {}
    for name in HASHED_OUTPUTS:
        if (ws / name).is_file():
            hashes[name] = "sha256:" + sha256_file(ws / name)
    for path in sorted(ws.glob("solute*.out")):
        hashes[path.name] = "sha256:" + sha256_file(path)
    if not hashes:
        raise HarvestRefused(f"{rel_posix(ws)} holds no engine output to hash")

    # The schema's validator warns (never fails) when a stored value
    # contradicts its own definitional identity. Since the P1b1 split each
    # record carries BOTH inventories under their own names, so the c4 identity
    # (max|CncBalT| over 1e-3*ConcVol(t=0)) holds exactly and the peat-basis
    # inequality (floor_pct <= 100*max|CncBalT|/m0_peat) holds by the max's
    # definition. Warnings are still CAPTURED and counted -- a non-zero count
    # is now a finding, not an expectation -- so neither flood stderr nor
    # vanish, and the count travels in the index.
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        record = records.build_record(
            identity=dict(
                run_id=run_id,
                tier=tier,
                scenario=scenario,
                workspace=rel_posix(ws),
                config_path=rel_posix(config_path),
                config_sha256=sha256_file(config_path),
                t_max_d=measured["t_max_d"],
                t_pond_d=measured["t_pond_d"],
            ),
            factors=factors,
            flow=measured["flow"],
            metals=measured["metals"],
            checks=dict(n_total=checks["n_total"], n_pass=checks["n_pass"],
                        gating_all_pass=checks["gating_all_pass"],
                        engine_exit_code=checks["engine_exit_code"],
                        notes=notes),
            masks=measured["masks"],
            output_hashes=hashes,
        )
        captured = [str(w.message) for w in caught]

    dest = record_dir / f"{run_id}.json"
    entry = dict(
        run_id=run_id, tier=tier, scenario=scenario, workspace=rel_posix(ws),
        config_path=rel_posix(config_path),
        config_sha256=record["identity"]["config_sha256"],
        t_max_d=measured["t_max_d"], t_pond_d=measured["t_pond_d"],
        solute_ic_mode=str(cfg.solute_ic_mode),
        print_times_d=[float(x) for x in cfg.time["print_times_d"]],
        n_solutes=cfg.n_solutes, solutes=list(cfg.solutes),
        note=note or "",
        record_path=rel_posix(dest),
        output_hashes=hashes,
        schema_consistency_warnings=len(captured),
        schema_consistency_warning_reason=(
            "the record's own numbers contradict one of the schema's "
            "definitional identities (pct, the column-basis C4 factor, or the "
            "peat-basis floor inequality); with the two-inventory split no "
            "warning is expected. See checks.notes and the record itself."
            if captured else ""),
        status="harvested",
    )
    if check:
        if not dest.is_file():
            entry["status"] = "check_drift"
            entry["drift"] = "record missing on disk"
            return entry
        on_disk = json.loads(dest.read_text(encoding="utf-8"))
        if on_disk != record:
            entry["status"] = "check_drift"
            entry["drift"] = "record on disk differs from a fresh harvest"
        else:
            entry["status"] = "check_ok"
        return entry

    if dest.is_file():
        previous = json.loads(dest.read_text(encoding="utf-8"))
        old_ws = previous.get("identity", {}).get("workspace")
        if old_ws and old_ws != rel_posix(ws):
            raise HarvestRefused(
                f"run_id {run_id!r} is already registered to {old_ws!r}, not "
                f"{rel_posix(ws)!r}; refusing to overwrite (two different runs "
                "must never share one record id)")
    with warnings.catch_warnings():
        # build_record already emitted and CAPTURED these identical warnings
        # above; write_record's own validation pass would repeat them.
        warnings.simplefilter("ignore")
        records.write_record(record, dest)
    entry["record_sha256"] = sha256_file(dest)
    return entry


# ---------------------------------------------------------------------------
# Discovery and driver
# ---------------------------------------------------------------------------

def discover_ensemble_workspaces(root: Path) -> t.List[Path]:
    """Every ``runs/ENS/s<NN>/<tag>`` workspace that holds engine output."""
    found = []
    for ws in sorted(root.glob("s*/**/")):
        if (ws / "T_LEVEL.OUT").is_file() and (ws / "NOD_INF.OUT").is_file():
            found.append(ws)
    return found


def _registry_entry(ws: Path) -> t.Optional[dict]:
    rel = rel_posix(ws)
    for entry in ARCHIVED_RUNS:
        if entry["workspace"] == rel:
            return entry
    return None


def _tier_of(ws: Path, cfg_path: Path) -> str:
    """Tier from the generator's provenance block, else a stated default."""
    try:
        raw = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    except Exception:                                       # noqa: BLE001
        return "ENS"
    return str((((raw or {}).get("provenance") or {}).get("ensemble") or {})
               .get("tier", "ENS"))


def main(argv: t.Optional[t.List[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__.splitlines()[0],
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--archived", action="store_true",
                    help="harvest every run in the archived registry")
    ap.add_argument("--all", action="store_true",
                    help="archived runs plus every runs/ENS workspace")
    ap.add_argument("--workspace", action="append", default=[],
                    help="an explicit workspace (repeatable)")
    ap.add_argument("--run-id", default=None,
                    help="run id for --workspace (default: the directory name)")
    ap.add_argument("--tier", default=None, help="tier label for --workspace")
    ap.add_argument("--records-dir", type=Path, default=DEFAULT_RECORDS_DIR)
    ap.add_argument("--check", action="store_true",
                    help="re-harvest in memory and compare with the records on "
                         "disk; write nothing, exit 1 on drift")
    args = ap.parse_args(argv)

    if not (args.archived or args.all or args.workspace):
        ap.print_help()
        return 2

    jobs: t.List[tuple] = []
    if args.archived or args.all:
        for entry in ARCHIVED_RUNS:
            jobs.append((entry["run_id"], PROJECT_ROOT / entry["workspace"],
                         "archived", entry.get("config"), entry.get("note", "")))
    if args.all:
        for ws in discover_ensemble_workspaces(PROJECT_ROOT / "runs" / "ENS"):
            config_path = _config_of(ws, None)
            jobs.append((ws.name, ws, _tier_of(ws, config_path), None,
                         "discovered under runs/ENS"))
    for ws_arg in args.workspace:
        ws = Path(ws_arg)
        ws = ws if ws.is_absolute() else PROJECT_ROOT / ws
        run_id = args.run_id or ws.name
        config_path = _config_of(ws, None)
        jobs.append((run_id, ws, args.tier or _tier_of(ws, config_path), None, ""))

    index: t.Dict[str, dict] = {}
    skipped: t.Dict[str, str] = {}
    print(f"[harvest] {len(jobs)} workspace(s); records -> "
          f"{rel_posix(args.records_dir)}")
    for run_id, ws, tier, hint, note in jobs:
        try:
            entry = harvest_workspace(args.records_dir, run_id, ws, tier=tier,
                                      config_hint=hint, note=note,
                                      check=args.check)
        except HarvestRefused as exc:
            skipped[run_id] = str(exc)
            print(f"[harvest] SKIP  {run_id:16s} {exc}")
            continue
        except Exception as exc:                            # noqa: BLE001
            skipped[run_id] = f"{type(exc).__name__}: {exc}"
            print(f"[harvest] FAIL  {run_id:16s} {type(exc).__name__}: {exc}")
            continue
        index[run_id] = entry
        print(f"[harvest] {entry['status']:9s} {run_id:16s} "
              f"ic={entry['solute_ic_mode']:22s} "
              f"print_times={len(entry['print_times_d']):2d} "
              f"hashes={len(entry['output_hashes']):2d} "
              f"schema_warn={entry['schema_consistency_warnings']}")

    n_warn = sum(v.get("schema_consistency_warnings", 0) for v in index.values())
    if n_warn:
        print(f"[harvest] {n_warn} schema consistency warning(s) across "
              f"{len(index)} record(s) -- with the two-inventory split (P1b1) "
              "these are FINDINGS, not expectations: "
              + ", ".join(k for k, v in sorted(index.items())
                          if v.get("schema_consistency_warnings")))
    else:
        print(f"[harvest] schema consistency warnings: 0 across {len(index)} "
              "record(s) (both inventories named, both identities hold)")

    if args.check:
        drift = [k for k, v in index.items() if v["status"] == "check_drift"]
        print(f"[harvest] check: {len(index) - len(drift)}/{len(index)} records "
              f"reproduce byte-for-byte" + (f"; DRIFT: {sorted(drift)}" if drift else ""))
        return 1 if drift else 0

    args.records_dir.mkdir(parents=True, exist_ok=True)
    payload = dict(
        schema_version=1,
        generator="scripts/ens_harvest.py",
        evidence=("each entry's engine-output sha256 is computed here; the "
                  "record's own sha256 is recorded so a reader can detect an "
                  "edited record"),
        records=dict(sorted(index.items())),
        skipped=dict(sorted(skipped.items())),
    )
    text = json.dumps(payload, indent=1, sort_keys=True, allow_nan=False)
    index_path = args.records_dir / "index.json"
    index_path.write_text(text + "\n", encoding="utf-8", newline="\n")
    print(f"[harvest] wrote {len(index)} record(s) and "
          f"{rel_posix(index_path)} ({len(skipped)} skipped)")

    by_regime: t.Dict[str, int] = {}
    for entry in index.values():
        if entry["status"] != "harvested":
            continue
        rec = json.loads((PROJECT_ROOT / entry["record_path"]).read_text(encoding="utf-8"))
        for metal, block in rec["metals"].items():
            by_regime[block["regime"]] = by_regime.get(block["regime"], 0) + 1
    print("[harvest] day-182 regimes across all harvested metals: "
          + ", ".join(f"{k} {v}" for k, v in sorted(by_regime.items())))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
