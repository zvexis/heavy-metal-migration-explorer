#!/usr/bin/env python
"""Point file -> one ensemble scenario config, by sanctioned regex surgery.

WHAT IT DOES
============
Takes a JSON point file

    {"point_id": "T0_0001",
     "values": {"sludge_thickness_m": 0.6, "kd_organic_Cr": 120.0, ...}}

whose ``values`` keys are entry ids of ``envelope/parameter_envelope.yaml``,
and writes ``runs/ENS/configs/<point_id>.yaml`` -- a standalone config, cut out
of the verbatim text of ``config/e1_s0.yaml`` by the same asserted
single-substitution surgery the project's other generators use (``_sub_once``,
``sigfig``, ``imap``, ``num``, ``comment``, ``wrap`` are IMPORTED from
``scripts/v12_make_configs.py``, never re-implemented). ``config/e1_s0.yaml``
is opened read-only and is never modified; nothing is written under ``config/``
(the config corpus count is a single-source number in two documents).

RECOMPUTED PER POINT (``envelope`` ``meta.recompute_per_point``)
===============================================================
``r_expected``, ``initial_conditions.aqueous_expected_mg_per_L`` (both are
FUNCTIONS of the point's physics and the loader's D39 guard refuses a stale
one), ``grid.expected_node_count`` and ``grid.grid_peclet_*_expected`` (both
derived from the geometry and the dispersivity), ``time.dt_max_d`` (the
eq. e1-dt ceiling ``R_min,sand * dz_fine / (q_pond/theta_s,sand)``), and the
observation depths, whose OFFSETS below the sludge/peat interface are frozen
(0.025 / 0.075 / 0.125 / 0.225 m) while their absolute positions move with the
sampled geometry. An offset that lands in SAND is flagged in the config's own
description and in the returned metadata (the note's tab:inputs item 8).

THE WATER-TABLE TRANSFORM, applied explicitly
=============================================
``geometry.domain_length_m = sludge_thickness_m + water_table_depth_m``
(the envelope's ``water_table_depth_m.transform``).

SAND CLASSES, AND WHY THE SECOND ONE IS STILL REFUSED
=====================================================
The envelope samples {Sand, Loamy Sand} for the sand van Genuchten class. Both
are now sourced (Carsel & Parrish 1988, read directly on 2026-10-02: Loamy Sand
is theta_r 0.057, theta_s 0.41, alpha 12.4 1/m, n 2.28, Ks 3.502 m/d), but only
Sand is wired in, so a point requesting Loamy Sand is refused by name with the
verified table cited. The refusal is a STATEMENT OF SCOPE, not of missing
evidence, and lifting it is a P2 change with its own test.

THE FROZEN GRID IS A REPRESENTABILITY CONSTRAINT, NOT A DETAIL
==============================================================
``grid.build_grid`` puts the fine nodes on an exact ``dz_fine = 0.005 m``
lattice up to 1.0 m and the coarse nodes on ``linspace(1.0, L_dom, n+1)``;
``checks.check_profile_dat_geometry`` reads a material breakpoint back at row
``round(z/0.005)`` -- correct only while the breakpoint is inside the FINE
region (measured 2026-10-02: a breakpoint at 1.105 m fails that gating check
with "Mat=3 (expected 2, material peat)"). The generator therefore PROJECTS a
sampled geometry onto the nearest representable one and REFUSES, with a named
reason, when no admissible projection exists:

* sludge and peat thicknesses snap to 0.005 m;
* ``L_dom`` snaps to 0.01 m; the effective water-table depth is
  ``L_dom - sludge`` and must stay inside 0.7 .. 1.3 m;
* ``sludge + peat`` must not exceed 1.0 m (breakpoint in the fine region);
* every observation depth must land on a grid node (a depth beyond 1.0 m
  requires the sludge thickness to be an odd multiple of 0.005 m).

Each projection is recorded: the config carries both the SAMPLED and the
REALISED value in ``provenance.ensemble``, and the returned metadata lists
every value that moved. Measured on the envelope's geometry box, the third
constraint alone makes about one (sludge, peat) point in three inadmissible --
a P1 design finding, reported, not silently absorbed.

THE GEOMETRY EDIT IS BLOCK-SCOPED (fix, 2026-10-02, P2)
=======================================================
The four per-material z keys are substituted INSIDE their ``- name: <material>``
geometry block, not as bare value patterns over the whole text. The bare-pattern
form refused a legal point whenever an edited value reproduced another line's
literal: with sludge = 0.775 m the peat ``z_top_m`` line reads ``0.775`` and
matched the sand z_top pattern too ("expected exactly one sand z_top, found 2");
sludge + peat = 0.5 m collides the same way with the sludge z_bottom pattern.
The block anchor removes the whole class. The rendered lines are byte-identical
to the old form for every input it accepted -- verified by regenerating all 44
committed P1 configs and comparing bytes (P2, ``tests/`` carries the regression
for the two collision values).

ACCEPTANCE
==========
``--acceptance`` regenerates the all-adopted point and requires the three
engine inputs to be BYTE-IDENTICAL to ``runs/S0/20260730T102612Z/`` except the
SELECTOR.IN free-text run-title line (which carries the scenario id, so it must
differ). Every generated config is additionally loaded through
``e1.config.load_config`` and run through the engine-free self-validation.

Usage
-----
    python scripts/ens_make_configs.py --point p.json
    python scripts/ens_make_configs.py --adopted --point-id ENS_adopted
    python scripts/ens_make_configs.py --acceptance
"""

from __future__ import annotations

import argparse
import json
import math
import shutil
import sys
import tempfile
import typing as t
from pathlib import Path

import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "src"))
sys.path.insert(0, str(PROJECT_ROOT / "scripts"))

# Validated helpers, reused rather than re-implemented (see module docstring).
from v12_make_configs import (                  # noqa: E402
    METALS,
    _sub_once,
    aqueous_at_theta_s,
    comment,
    imap,
    num,
    retardation,
    sigfig,
    wrap,
)

from e1 import config as e1config               # noqa: E402
from e1 import envelope as e1env                # noqa: E402

BASE = PROJECT_ROOT / "config" / "e1_s0.yaml"
GEN_REL = "experiments/sm-migration/scripts/ens_make_configs.py"
BASE_REL = "experiments/sm-migration/config/e1_s0.yaml"
GENERATED_ON = "2026-10-02"
S0_ARCHIVE = PROJECT_ROOT / "runs" / "S0" / "20260730T102612Z"
DEFAULT_OUT_DIR = PROJECT_ROOT / "runs" / "ENS" / "configs"

SIGFIG = 6
GEOM_SNAP_M = 0.005
DOMAIN_SNAP_M = 0.01
DT_MAX_CAP_D = 0.061              # the archived baseline's documented value


class PointRefused(ValueError):
    """A point that cannot be turned into an admissible config, with a reason."""


# ---------------------------------------------------------------------------
# Entry -> config surgery, stated once and checked against the envelope
# ---------------------------------------------------------------------------
#: entry id -> ("line", regex-identifying-the-value-line, indent) or
#: ("material", material name, hydraulic key). Every regex must match EXACTLY
#: once in the base file (``_sub_once`` enforces it).
LINE_EDITS: t.Dict[str, t.Tuple[str, str]] = {
    "sludge_thickness_m": ("geom_z_bottom", "sludge"),
    "peat_thickness_m": ("geom_z_bottom", "peat"),
    "water_table_depth_m": ("transform", ""),
    "t_pond_d": ("line", r"^    T_pond_d: 182 .*$"),
    "h_pond_m": ("line", r"^    h_pond_m: 0\.05 .*$"),
    "q_pond_m_per_d": ("line", r"^    prec_ponded_m_per_d: 0\.65 .*$"),
    "q_post_m_per_d": ("line", r"^    prec_postpond_m_per_d: 0\.00055 .*$"),
    "dispersivity_l_m": ("line", r"^  dispersivity_L_m: 0\.05 .*$"),
    "d_m_m2_per_d": ("line", r"^  diffusion_free_water_m2_per_d: .*$"),
}
MATERIAL_EDITS = {
    "ks_peat_m_per_d": ("peat", "Ks_m_per_d"),
    "ks_sludge_m_per_d": ("sludge", "Ks_m_per_d"),
    "rho_b_sludge_kg_per_m3": ("sludge", "rho_b_kg_per_m3"),
    "rho_b_peat_kg_per_m3": ("peat", "rho_b_kg_per_m3"),
    "rho_b_sand_kg_per_m3": ("sand", "rho_b_kg_per_m3"),
    "theta_s_peat": ("peat", "theta_s"),
    "theta_s_sludge": ("sludge", "theta_s"),
    "theta_r_sludge": ("sludge", "theta_r"),
    "theta_r_peat": ("peat", "theta_r"),
    "alpha_sludge_1_per_m": ("sludge", "alpha_1_per_m"),
    "n_sludge_vg": ("sludge", "n_vg"),
    "alpha_peat_1_per_m": ("peat", "alpha_1_per_m"),
    "n_peat_vg": ("peat", "n_vg"),
}
KD_EDITS = {f"kd_sand_{m}": ("sand", m) for m in METALS}
KD_EDITS.update({f"kd_organic_{m}": ("organic", m) for m in METALS})
IC_EDITS = {f"ic_ratio_{m}": m for m in METALS}

#: DIRECT initial-condition overrides, the linearity controls' entry point.
#: The envelope's ``ic_ratio_<metal>`` form cannot express ``C_b = 0`` (nor
#: ``C0* = 0``), and the four P1 control runs need exactly those two points of
#: the IC family. Each key writes the config path the envelope itself declares
#: for that quantity: ``ic_c0star_<m>`` -> the entry's ``config_path_num``
#: (``...solute_solid_phase_mg_per_kg.sludge_C0star.<m>``), ``ic_cb_<m>`` ->
#: ``config_path_den`` (``...background_Cb.<m>``). Values are mg/kg, must be
#: finite and >= 0, and are mutually exclusive with an EXPLICIT
#: ``ic_ratio_<m>`` override for the same metal (that would be two
#: contradictory statements about one quantity).
DIRECT_IC_KEYS: t.Dict[str, t.Tuple[str, str]] = {}
for _m in METALS:
    DIRECT_IC_KEYS[f"ic_c0star_{_m}"] = ("sludge_C0star", _m)
    DIRECT_IC_KEYS[f"ic_cb_{_m}"] = ("background_Cb", _m)

#: The sand van Genuchten class. The envelope samples {Sand, Loamy Sand}; the
#: base config's sand block IS the Carsel & Parrish Sand class, so "Sand" needs
#: no surgery. LOAMY SAND IS REFUSED BY NAME, and since 2026-10-02 that
#: refusal cites a VERIFIED table rather than the absence of one: the primary
#: source (Carsel & Parrish 1988) was read directly and gives theta_r 0.057,
#: theta_s 0.41, alpha 12.4 1/m, n 2.28, Ks 3.502 m/d (the config's Sand row
#: was confirmed against the same table). Wiring those six values in is a small
#: surgery of this generator PLUS a check of what src/e1/checks.py pins about
#: the sand block; it was not done in P1b1 because the 44-config set is fixed
#: and an untested code path must not ship in a phase with no engine runs. See
#: the sand-class section of runs/ENS_P1_design_20261002.md.
SAND_CLASS_ID = "sand_vg_class"
SAND_CLASS_SUPPORTED = "Sand"
LOAMY_SAND_VERIFIED_2026_10_02 = dict(
    theta_r=0.057, theta_s=0.41, alpha_1_per_m=12.4, n_vg=2.28,
    Ks_m_per_d=3.502,
    cite="Carsel & Parrish 1988, read directly by the Loamy Sand verification "
         "of 2026-10-02 (P1b1); the same table reproduces the config's Sand row",
)


def _check_edit_map(env: e1env.Envelope) -> None:
    """The edit map must cover the envelope's sampled entries exactly."""
    known = (set(LINE_EDITS) | set(MATERIAL_EDITS) | set(KD_EDITS)
             | set(IC_EDITS) | {SAND_CLASS_ID})
    unknown = sorted(set(env.entries) - known)
    if unknown:
        raise PointRefused(
            f"the envelope carries entry id(s) this generator cannot edit: "
            f"{unknown}. Refusing to run with a silently-ignored axis.")


# ---------------------------------------------------------------------------
# Point validation and realisation
# ---------------------------------------------------------------------------

def load_point(path: Path, env: e1env.Envelope
               ) -> t.Tuple[str, dict, dict, dict]:
    """Read one point file; return ``(point_id, given, sampled, direct_ic)``.

    ``given`` holds the envelope-entry overrides the file states explicitly
    (empty value means "everything at its adopted value"); ``direct_ic`` holds
    the direct initial-condition overrides of :data:`DIRECT_IC_KEYS`, keyed
    ``"<sludge_C0star|background_Cb>.<metal>"`.
    """
    if not path.is_file():
        raise PointRefused(f"point file not found: {path}")
    payload = json.loads(path.read_text(encoding="utf-8"))
    point_id = payload.get("point_id")
    values = payload.get("values")
    if not isinstance(point_id, str) or not point_id:
        raise PointRefused(f"{path.name}: 'point_id' must be a non-empty string")
    if not isinstance(values, dict):
        raise PointRefused(f"{path.name}: 'values' must be a mapping (an empty "
                           "mapping means every entry at its adopted value)")
    for eid in values:
        if eid not in env.entries and eid not in DIRECT_IC_KEYS:
            raise PointRefused(
                f"{path.name}: unknown envelope entry id {eid!r}; known ids: "
                + ", ".join(sorted(env.entries))
                + " (plus the direct-IC keys "
                + ", ".join(sorted(DIRECT_IC_KEYS)) + ")")
    direct_ic: t.Dict[str, float] = {}
    for key, value in values.items():
        if key not in DIRECT_IC_KEYS:
            continue
        field, metal = DIRECT_IC_KEYS[key]
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise PointRefused(f"{path.name}: {key} = {value!r} is not a number")
        if not math.isfinite(float(value)) or float(value) < 0.0:
            raise PointRefused(
                f"{path.name}: {key} = {value!r} must be finite and >= 0 "
                "(a solid-phase concentration in mg/kg)")
        direct_ic[f"{field}.{metal}"] = float(value)
    for metal in METALS:
        if (f"ic_ratio_{metal}" in values
                and (f"sludge_C0star.{metal}" in direct_ic
                     or f"background_Cb.{metal}" in direct_ic)):
            raise PointRefused(
                f"{path.name}: ic_ratio_{metal} and a direct IC override for "
                "the same metal are two contradictory statements about one "
                "quantity; state one")
    given = {k: v for k, v in values.items() if k in env.entries}
    sampled = {}
    for eid, entry in env.entries.items():
        sampled[eid] = values.get(eid, entry["adopted"])
    return point_id, given, sampled, direct_ic


def _validate_ranges(sampled: dict, env: e1env.Envelope) -> None:
    if sampled.get(SAND_CLASS_ID, SAND_CLASS_SUPPORTED) != SAND_CLASS_SUPPORTED:
        raise PointRefused(
            f"{SAND_CLASS_ID} = {sampled[SAND_CLASS_ID]!r} is not supported by "
            f"THIS generator: only {SAND_CLASS_SUPPORTED!r} (the Carsel & "
            "Parrish class the base config already carries) can be realised "
            "today. The second class is no longer unsourced -- the primary "
            "source was read directly on 2026-10-02 and gives theta_r 0.057, "
            "theta_s 0.41, alpha 12.4 1/m, n 2.28, Ks 3.502 m/d (Carsel & "
            "Parrish 1988; see runs/ENS_P1_design_20261002.md, sand-class "
            "section) -- but wiring it in is a P2 task, so the generator still "
            "refuses rather than emitting an untested path.")
    for eid, value in sampled.items():
        entry = env.entries[eid]
        rng = entry["range"]
        if entry["scale"] == "discrete":
            if value not in rng:
                raise PointRefused(
                    f"{eid} = {value!r} is not one of the discrete values {rng}")
            continue
        lo, hi = float(rng[0]), float(rng[1])
        if not (isinstance(value, (int, float)) and not isinstance(value, bool)):
            raise PointRefused(f"{eid} = {value!r} is not a number")
        if not (lo <= float(value) <= hi):
            raise PointRefused(
                f"{eid} = {value!r} is OUTSIDE the approved envelope range "
                f"[{lo}, {hi}] {entry.get('unit', '')}")


def _snap(x: float, step: float) -> float:
    """Nearest grid multiple, rounded to a clean decimal.

    ``round(round(x/step)*step, 9)`` removes the binary dust (0.805 + 0.845
    lands on 1.6500000000000001 otherwise), keyed on the fact that every
    envelope geometry is O(1) metres.
    """
    return round(round(float(x) / step) * step, 9)


def _node_columns(domain_length_m: float, dz_fine: float, dz_coarse: float,
                  z_switch: float):
    """The node column ``grid.build_grid`` will build, as a plain list."""
    n_fine = round(z_switch / dz_fine)
    n_coarse = round((domain_length_m - z_switch) / dz_coarse)
    if n_coarse < 0 or domain_length_m < z_switch:
        raise PointRefused(
            f"domain_length_m = {domain_length_m} m is shorter than the "
            f"fine-grid break {z_switch} m; grid.build_grid cannot build this "
            "column")
    z_fine = [z_switch * i / n_fine for i in range(n_fine + 1)]
    z_coarse = [z_switch + (domain_length_m - z_switch) * i / n_coarse
                for i in range(1, n_coarse + 1)]
    return z_fine + z_coarse


def realise_geometry(sampled: dict, env: e1env.Envelope, raw: dict) -> dict:
    """Project the sampled geometry onto the frozen grid, or refuse by name."""
    grid = raw["grid"]
    dz_fine = float(grid["dz_fine_m"])
    dz_coarse = float(grid["dz_coarse_m"])
    z_switch = float(grid["fine_to_coarse_depth_m"])
    offs = [float(x) for x in env.meta["recompute_per_point"]["frozen"][-1]["value"]]

    s_sampled = float(sampled["sludge_thickness_m"])
    p_sampled = float(sampled["peat_thickness_m"])
    wt_sampled = float(sampled["water_table_depth_m"])
    s = _snap(s_sampled, GEOM_SNAP_M)
    p = _snap(p_sampled, GEOM_SNAP_M)
    if s <= 0.0 or p <= 0.0:
        raise PointRefused(f"snapped thickness is not positive (sludge {s}, peat {p})")
    if s + p > z_switch + 1.0e-12:
        raise PointRefused(
            f"sludge + peat = {s + p:.3f} m exceeds the fine-grid break "
            f"{z_switch} m. The peat/sand breakpoint would sit in the coarse "
            "region, where checks.check_profile_dat_geometry reads the "
            "breakpoint row as round(z/dz_fine) and fails a gated check "
            "(measured 2026-10-02: breakpoint 1.105 m -> 'Mat=3 (expected 2, "
            "material peat)'). REFUSED rather than silently re-sampled; this is "
            "a constraint on the P1 geometry design.")
    l_dom = _snap(s + wt_sampled, DOMAIN_SNAP_M)
    wt = l_dom - s
    wt_lo, wt_hi = env.bounds("water_table_depth_m")
    if not (wt_lo - 1.0e-9 <= wt <= wt_hi + 1.0e-9):
        raise PointRefused(
            f"the domain-length snap moves the effective water-table depth to "
            f"{wt:.4f} m, outside the approved range [{wt_lo}, {wt_hi}] m")
    if l_dom < z_switch - 1.0e-12:
        raise PointRefused(
            f"domain_length_m = {l_dom} m is shorter than the fine-grid break "
            f"{z_switch} m; grid.build_grid cannot build this column")
    obs = [s + o for o in offs]
    nodes = _node_columns(l_dom, dz_fine, dz_coarse, z_switch)
    for depth, off in zip(obs, offs):
        nearest = min(nodes, key=lambda z: abs(z - depth))
        if abs(nearest - depth) > 1.0e-9:
            raise PointRefused(
                f"observation depth {depth:.4f} m (interface {s:.3f} m + offset "
                f"{off:.3f} m) is not a grid node (nearest {nearest:.6f} m). "
                "The offsets are frozen by the envelope and the observation "
                "depth is read back by build_grid with a 1e-6 m tolerance, so "
                "this point is not representable on the frozen grid.")
        if depth > l_dom + 1.0e-12:
            raise PointRefused(
                f"observation depth {depth:.4f} m lies below the domain bottom "
                f"{l_dom:.4f} m")
    n_nodes = round(z_switch / dz_fine) + round((l_dom - z_switch) / dz_coarse) + 1
    in_sand = [i for i, d in enumerate(obs) if d > s + p + 1.0e-12]
    return dict(sludge_m=s, peat_m=p, domain_length_m=l_dom, water_table_m=wt,
                obs_absolute_m=[round(x, 9) for x in obs],
                obs_offsets_m=offs, n_nodes=n_nodes,
                obs_indices_in_sand=in_sand,
                sampled=dict(sludge_m=s_sampled, peat_m=p_sampled,
                             water_table_m=wt_sampled))


# ---------------------------------------------------------------------------
# Derived physics
# ---------------------------------------------------------------------------

def realise_physics(sampled: dict, raw: dict, geom: dict,
                    given: t.Optional[dict] = None,
                    env: t.Optional[e1env.Envelope] = None,
                    direct_ic: t.Optional[dict] = None) -> dict:
    """The point's realised values, and the tables derived from them.

    ``direct_ic`` (``"sludge_C0star.Cr" -> mg/kg``) writes the solid-phase
    initial conditions verbatim, bypassing the ratio arithmetic -- the only
    way to express the linearity controls' ``C_b = 0`` / ``C0* = 0`` points,
    which a ratio cannot. It is applied AFTER the ratio logic, and the two are
    mutually exclusive per metal (enforced in :func:`load_point`).
    """
    hydro = {name: {k: float(v) for k, v in raw["hydraulic"]["materials"][name].items()
                    if isinstance(v, (int, float))}
             for name in ("sludge", "peat", "sand")}
    for eid, (name, key) in MATERIAL_EDITS.items():
        hydro[name][key] = float(sampled[eid])
    kd = {"sand": {m: float(sampled[f"kd_sand_{m}"]) for m in METALS},
          "organic": {m: float(sampled[f"kd_organic_{m}"]) for m in METALS}}
    base_ic = raw["initial_conditions"]["solute_solid_phase_mg_per_kg"]
    c_b = {m: float(base_ic["background_Cb"][m]) for m in METALS}
    # The ratio C0*/Cb is the sampled quantity, but C0* is NOT recomputed as
    # ratio*Cb when the point leaves the ratio at its adopted value: that
    # product returns 20.799999999999997 for Cr instead of the base file's
    # literal 20.8, and the extra bits propagate into PROFILE.DAT and destroy
    # the S0 byte-identity the acceptance test demands. An explicitly given
    # ratio is honoured exactly (it is a different physics); an adopted one
    # keeps the site datum's own literal.
    c0 = {}
    for m in METALS:
        ratio = float(sampled[f"ic_ratio_{m}"])
        adopted = (env.entries[f"ic_ratio_{m}"]["adopted"]
                   if env is not None else ratio)
        if f"ic_ratio_{m}" not in (given or {}) or abs(ratio - float(adopted)) <= 1e-12:
            c0[m] = float(base_ic["sludge_C0star"][m])
        else:
            c0[m] = ratio * c_b[m]
    for label, value in (direct_ic or {}).items():
        field, metal = label.split(".")
        if metal not in METALS:
            raise PointRefused(f"direct IC override names unknown metal {metal!r}")
        if field == "sludge_C0star":
            c0[metal] = float(value)
        elif field == "background_Cb":
            c_b[metal] = float(value)
        else:
            raise PointRefused(f"direct IC override names unknown field {field!r}")
    dt = raw["time"]
    return dict(hydro=hydro, kd=kd, c0=c0, c_b=c_b,
                dispersivity=float(sampled["dispersivity_l_m"]),
                d_m=float(sampled["d_m_m2_per_d"]),
                dt_init=float(dt["dt_init_d"]), dt_min=float(dt["dt_min_d"]))


def derived_numbers(phys: dict, geom: dict, raw: dict) -> dict:
    """``r_expected``, ``aqueous_expected``, the dt ceiling, the Pe targets."""
    r_tab, aq_tab = {}, {}
    for name in ("sludge", "peat", "sand"):
        rho = phys["hydro"][name]["rho_b_kg_per_m3"]
        th_s = phys["hydro"][name]["theta_s"]
        cls = "sand" if name == "sand" else "organic"
        r_tab[name], aq_tab[name] = {}, {}
        for m in METALS:
            kd = phys["kd"][cls][m]
            solid = phys["c0"][m] if name == "sludge" else phys["c_b"][m]
            r_tab[name][m] = retardation(rho, kd, th_s)
            aq_tab[name][m] = aqueous_at_theta_s(rho, solid, kd, th_s)
    sand = phys["hydro"]["sand"]
    q_pond = float(phys.get("q_pond", raw["boundary_conditions"]["top_flow"]
                            ["prec_ponded_m_per_d"]))
    v_sand = q_pond / sand["theta_s"]
    r_min = min(retardation(sand["rho_b_kg_per_m3"], phys["kd"]["sand"][m],
                            sand["theta_s"]) for m in METALS)
    bound = r_min * float(raw["grid"]["dz_fine_m"]) / v_sand
    if bound >= DT_MAX_CAP_D * (1.0 - 1.0e-9):
        dt_max = DT_MAX_CAP_D
    else:
        dt_max = math.floor(bound * 1.0e6) / 1.0e6
        if dt_max > bound:
            dt_max = math.floor(bound * 1.0e5) / 1.0e5
    return dict(r_tab=r_tab, aq_tab=aq_tab, dt_max_d=dt_max, dt_bound_d=bound,
                r_min_sand=r_min,
                pe_fine=float(raw["grid"]["dz_fine_m"]) / phys["dispersivity"],
                pe_coarse=float(raw["grid"]["dz_coarse_m"]) / phys["dispersivity"])


# ---------------------------------------------------------------------------
# Rendering
# ---------------------------------------------------------------------------

_ROW_RE = None


def render_tables(derived: dict) -> t.Tuple[str, str]:
    """The two self-check tables, at 6 s.f."""
    r_lines = ["r_expected:"]
    for name in ("sludge", "peat", "sand"):
        row = {m: sigfig(derived["r_tab"][name][m], SIGFIG) for m in METALS}
        r_lines.append(f"  {name + ':':<8}{imap(row, METALS)}")
    aq_lines = ["  aqueous_expected_mg_per_L:"]
    for name in ("sludge", "peat", "sand"):
        row = {m: sigfig(derived["aq_tab"][name][m], SIGFIG) for m in METALS}
        aq_lines.append(f"    {name + ':':<8}{imap(row, METALS)}")
    return "\n".join(r_lines) + "\n", "\n".join(aq_lines) + "\n"


def render_config(text: str, raw: dict, env: e1env.Envelope, point_id: str,
                  sampled: dict, geom: dict, phys: dict, derived: dict,
                  tier: str) -> str:
    """Cut one ensemble config out of the verbatim base text."""
    # --- identity ----------------------------------------------------------
    text = _sub_once(__import__("re").compile(r"^scenario_id: S0$", __import__("re").M),
                     f"scenario_id: {point_id}", text, "scenario_id")
    desc = ["description: >", f"  Ensemble point {point_id} (tier {tier})."]
    desc += [f"  {ln}" for ln in wrap(
        "Generated by scripts/ens_make_configs.py from config/e1_s0.yaml by "
        "asserted regex surgery; every sampled value is listed in the "
        "provenance.ensemble block of this file, together with the value the "
        "frozen grid could represent. Frozen by the approved envelope: dz_fine "
        "0.005 m, dz_coarse 0.01 m, fine/coarse break 1.0 m, Mualem l 0.5, "
        "lambda 0, the boundary-condition types, the print times and t_max.",
        74)]
    snap_notes = []
    if abs(geom["sludge_m"] - geom["sampled"]["sludge_m"]) > 1e-12:
        snap_notes.append(
            f"sludge thickness {geom['sampled']['sludge_m']:.6g} -> "
            f"{geom['sludge_m']:.6g} m (snapped to the 0.005 m grid)")
    if abs(geom["peat_m"] - geom["sampled"]["peat_m"]) > 1e-12:
        snap_notes.append(
            f"peat thickness {geom['sampled']['peat_m']:.6g} -> "
            f"{geom['peat_m']:.6g} m (snapped to the 0.005 m grid)")
    if abs(geom["domain_length_m"] - (geom["sludge_m"] + geom["sampled"]["water_table_m"])) > 1e-12:
        snap_notes.append(
            f"domain length {geom['sludge_m'] + geom['sampled']['water_table_m']:.6g} "
            f"-> {geom['domain_length_m']:.6g} m (snapped to the 0.01 m grid; "
            f"effective water-table depth {geom['water_table_m']:.6g} m)")
    if snap_notes:
        desc += ["  GRID REPRESENTABILITY PROJECTION (sampled -> realised):"]
        desc += [f"    - {s}" for s in snap_notes]
    if geom["obs_indices_in_sand"]:
        desc += [f"  FLAG (note tab:inputs item 8): observation offset(s) "
                 f"{[geom['obs_offsets_m'][i] for i in geom['obs_indices_in_sand']]} "
                 "fall in SAND, not in the peaty-humic horizon."]
    desc += ["", ""]
    import re as _re
    text = _sub_once(_re.compile(r"^description: >\n(?:  .*\n)+", _re.M),
                     "\n".join(desc), text, "description block")

    # --- geometry ----------------------------------------------------------
    text = _sub_once(_re.compile(r"^  domain_length_m: 1\.5.*$", _re.M),
                     f"  domain_length_m: {num(geom['domain_length_m'])}   "
                     f"# = sludge {geom['sludge_m']:g} + water-table "
                     f"{geom['water_table_m']:g} m (transform applied)",
                     text, "domain_length_m")
    # The four per-material z keys are edited WITHIN their material's geometry
    # block, never as bare value patterns over the whole text. The bare-pattern
    # form (used before 2026-10-02) was ambiguous whenever an edited value
    # reproduced another line's literal: measured in P2, sludge = 0.775 m makes
    # the peat z_top line read `z_top_m: 0.775`, which then matched the sand
    # z_top pattern too and refused the point ("found 2"); sludge + peat = 0.5 m
    # collides the same way with the sludge z_bottom pattern. The block anchor
    # `- name: <material>` removes the whole class of collisions; the rendered
    # lines are byte-identical to the bare-pattern form for every input it
    # accepted (verified against the 44 committed P1 configs).
    for _name, _edits in (
            ("sludge", (("z_bottom_m", geom["sludge_m"]),)),
            ("peat", (("z_top_m", geom["sludge_m"]),
                      ("z_bottom_m", geom["sludge_m"] + geom["peat_m"]))),
            ("sand", (("z_top_m", geom["sludge_m"] + geom["peat_m"]),
                      ("z_bottom_m", geom["domain_length_m"])))):
        _block_re = _re.compile(rf"^    - name: {_name}\n(?:      .*\n)+", _re.M)
        _m = _block_re.search(text)
        if _m is None:
            raise PointRefused(
                f"no geometry block for {_name!r} (`- name: {_name}` followed "
                "by indented keys) in the base file")
        _block = _m.group(0)
        for _key, _value in _edits:
            _block = _sub_once(_re.compile(rf"^      {_key}: [^\s#]+.*$", _re.M),
                               f"      {_key}: {num(_value)}", _block,
                               f"{_name} {_key}")
        text = text[: _m.start()] + _block + text[_m.end():]

    # --- grid --------------------------------------------------------------
    text = _sub_once(_re.compile(r"^  expected_node_count: 251.*$", _re.M),
                     f"  expected_node_count: {geom['n_nodes']}", text, "node count")
    text = _sub_once(
        _re.compile(r"^  obs_depths_below_surface_m: \[.*\].*$", _re.M),
        f"  obs_depths_below_surface_m: "
        f"[{', '.join(f'{x:g}' for x in geom['obs_offsets_m'])}]   "
        "# FROZEN offsets below the sludge/soil interface", text, "obs offsets")
    text = _sub_once(
        _re.compile(r"^  obs_absolute_depths_m: \[.*\].*$", _re.M),
        f"  obs_absolute_depths_m: "
        f"[{', '.join(f'{x:g}' for x in geom['obs_absolute_m'])}]   "
        + ("# FLAG: offset(s) "
           f"{[geom['obs_offsets_m'][i] for i in geom['obs_indices_in_sand']]} "
           "fall in SAND" if geom["obs_indices_in_sand"]
           else "# interface + frozen offsets; all four in the peaty-humic horizon"),
        text, "obs absolute")
    text = _sub_once(_re.compile(r"^  grid_peclet_fine_expected: .*$", _re.M),
                     # Full precision: the loader compares this derived target
                     # at DERIVED_RTOL = 1e-9, which 6 s.f. rounding violates
                     # (measured: 0.160256 vs 0.16025641025641027).
                     f"  grid_peclet_fine_expected: {num(derived['pe_fine'])}",
                     text, "pe fine")
    text = _sub_once(_re.compile(r"^  grid_peclet_coarse_expected: .*$", _re.M),
                     f"  grid_peclet_coarse_expected: {num(derived['pe_coarse'])}",
                     text, "pe coarse")

    # --- per-material hydraulics -------------------------------------------
    for name in ("sludge", "peat", "sand"):
        block_re = _re.compile(rf"^    {name}:\n(?:      .*\n)+", _re.M)
        m = block_re.search(text)
        if m is None:
            raise PointRefused(f"no hydraulic block for {name!r} in the base file")
        block = m.group(0)
        for key in ("theta_r", "theta_s", "alpha_1_per_m", "n_vg", "Ks_m_per_d",
                    "rho_b_kg_per_m3"):
            old = _re.search(rf"^(      {key}: )([^\s#]+)(.*)$", block, _re.M)
            if old is None:
                raise PointRefused(f"no {key} in the {name} block")
            newval = num(phys["hydro"][name][key])
            block = (block[:old.start()] + f"{old.group(1)}{newval}{old.group(3)}"
                     + block[old.end():])
        text = text[:m.start()] + block + text[m.end():]

    # --- Kd ---------------------------------------------------------------
    import re as _re2
    kd_block = ["  kd_L_per_kg:"]
    for cls in ("sand", "organic"):
        kd_block.append(f"    {cls + ':':<9}{imap(phys['kd'][cls], METALS)}")
    text = _sub_once(
        _re2.compile(r"^  kd_L_per_kg:\n(?:    \w+:[^\n]*\n)+", _re2.M),
        "\n".join(kd_block) + "\n", text, "kd block")

    # --- transport scalars -------------------------------------------------
    text = _sub_once(_re2.compile(r"^  dispersivity_L_m: 0\.05 .*$", _re2.M),
                     f"  dispersivity_L_m: {num(phys['dispersivity'])}   "
                     f"# sampled; sets the grid Peclet targets below", text,
                     "dispersivity")
    text = _sub_once(
        _re2.compile(r"^  diffusion_free_water_m2_per_d: .*$", _re2.M),
        f"  diffusion_free_water_m2_per_d: {num(phys['d_m'])}", text, "D_m")

    # --- boundary conditions ----------------------------------------------
    text = _sub_once(_re2.compile(r"^    T_pond_d: 182 .*$", _re2.M),
                     f"    T_pond_d: {num(float(sampled['t_pond_d'] if 't_pond_d' in sampled else 182))}"
                     "                # sampled", text, "T_pond_d")
    text = _sub_once(_re2.compile(r"^    h_pond_m: 0\.05 .*$", _re2.M),
                     f"    h_pond_m: {num(float(sampled['h_pond_m']))}", text,
                     "h_pond_m")
    text = _sub_once(
        _re2.compile(r"^    prec_ponded_m_per_d: 0\.65 .*$", _re2.M),
        f"    prec_ponded_m_per_d: {num(float(sampled['q_pond_m_per_d']))}",
        text, "prec ponded")
    text = _sub_once(
        _re2.compile(r"^    prec_postpond_m_per_d: 0\.00055 .*$", _re2.M),
        f"    prec_postpond_m_per_d: {num(float(sampled['q_post_m_per_d']))}",
        text, "prec postpond")

    # --- initial conditions ------------------------------------------------
    ic_block = ("  solute_solid_phase_mg_per_kg:\n"
                f"    sludge_C0star: {imap(phys['c0'], METALS)}\n"
                f"    background_Cb: {imap(phys['c_b'], METALS)}\n")
    text = _sub_once(
        _re2.compile(r"^  solute_solid_phase_mg_per_kg:\n(?:    \w+:[^\n]*\n)+",
                     _re2.M),
        ic_block, text, "solid-phase IC block")

    # --- time --------------------------------------------------------------
    text = _sub_once(_re2.compile(r"^  dt_max_d: 0\.061 .*$", _re2.M),
                     f"  dt_max_d: {num(derived['dt_max_d'])}           "
                     f"# eq. e1-dt ceiling = {sigfig(derived['dt_bound_d'], 4):g} d "
                     f"(R_min,sand = {derived['r_min_sand']:.4g})", text, "dt_max_d")

    # --- the two expectation tables ---------------------------------------
    r_text, aq_text = render_tables(derived)
    text = _sub_once(
        _re2.compile(r"^r_expected:\n(?:  \w+:[^\n]*\n)+", _re2.M),
        r_text, text, "r_expected block")
    text = _sub_once(
        _re2.compile(r"^  aqueous_expected_mg_per_L:\n(?:    \w+:[^\n]*\n)+",
                     _re2.M),
        aq_text, text, "aqueous_expected block")

    # --- provenance: the machine-readable point identity -------------------
    block = ["provenance:", f"  ensemble:",
             f'    generator: "{GEN_REL}"',
             f'    generated_on: "{GENERATED_ON}"',
             f'    generated_from: "{BASE_REL}"',
             f"    point_id: {point_id}",
             f"    tier: {tier}",
             "    sampled_factors:"]
    for eid in sorted(sampled):
        value = sampled[eid]
        block.append(f"      {eid}: {json.dumps(value)}")
    block.append("    realised_factors:")
    realised = {}
    omitted_ratios = []
    for eid in sorted(sampled):
        if eid in MATERIAL_EDITS:
            name, key = MATERIAL_EDITS[eid]
            realised[eid] = phys["hydro"][name][key]
        elif eid in KD_EDITS:
            cls, metal = KD_EDITS[eid]
            realised[eid] = phys["kd"][cls][metal]
        elif eid in IC_EDITS:
            metal = IC_EDITS[eid]
            if phys["c_b"][metal] == 0.0:
                # The ratio is undefined at C_b = 0 (the linearity controls'
                # basis-A point). OMITTED from realised_factors rather than
                # written as inf/null -- a record must not carry a non-finite
                # factor, and a null is not a value. The realised C0* and C_b
                # travel verbatim in the direct_ic block below.
                omitted_ratios.append(eid)
                continue
            realised[eid] = phys["c0"][metal] / phys["c_b"][metal]
            if abs(realised[eid] - float(sampled[eid])) <= 1e-12:
                realised[eid] = float(sampled[eid])
        elif eid == "sludge_thickness_m":
            realised[eid] = geom["sludge_m"]
        elif eid == "peat_thickness_m":
            realised[eid] = geom["peat_m"]
        elif eid == "water_table_depth_m":
            realised[eid] = geom["water_table_m"]
        elif eid in LINE_EDITS:
            realised[eid] = float(sampled[eid])
        else:
            realised[eid] = sampled[eid]
        block.append(f"      {eid}: {json.dumps(realised[eid])}")
    if phys.get("direct_ic"):
        block.append("    direct_ic_mg_per_kg:")
        for label in sorted(phys["direct_ic"]):
            block.append(f"      {label}: {json.dumps(phys['direct_ic'][label])}")
        note = ("Solid-phase ICs written verbatim (no ratio arithmetic); used "
                "by the linearity controls, whose C_b = 0 / C0* = 0 points no "
                "ratio can express.")
        if omitted_ratios:
            note += (" The ratio entry(ies) " + ", ".join(omitted_ratios)
                     + " are OMITTED from realised_factors because C_b = 0 "
                       "makes the ratio undefined.")
        block.append("    direct_ic_note: >")
        for line in wrap(note, 74):
            block.append(f"      {line}")
    block.append(f"    domain_length_m: {json.dumps(geom['domain_length_m'])}")
    block.append(f"    obs_absolute_depths_m: {json.dumps(geom['obs_absolute_m'])}")
    block.append(f"    obs_offsets_in_sand: "
                 f"{json.dumps([geom['obs_offsets_m'][i] for i in geom['obs_indices_in_sand']])}")
    block.append(f"    expected_node_count: {geom['n_nodes']}")
    block.append(f"    dt_max_d: {json.dumps(derived['dt_max_d'])}")
    text = text.replace("provenance:\n", "\n".join(block) + "\n", 1)
    return text


# ---------------------------------------------------------------------------
# Acceptance: the all-adopted point vs the archived S0
# ---------------------------------------------------------------------------

def acceptance(report_out: t.Optional[Path] = None) -> int:
    """Regenerate the all-adopted point; require S0's inputs byte-for-byte."""
    env = e1env.load_envelope()
    text = BASE.read_text(encoding="utf-8")
    raw = yaml.safe_load(text)
    point_id = "ENS_adopted"
    sampled = {eid: e["adopted"] for eid, e in env.entries.items()}
    given: dict = {}
    geom = realise_geometry(sampled, env, raw)
    phys = realise_physics(sampled, raw, geom, given, env)
    phys["q_pond"] = float(sampled["q_pond_m_per_d"])
    derived = derived_numbers(phys, geom, raw)
    out = render_config(text, raw, env, point_id, sampled, geom, phys, derived,
                        "adopted")

    with tempfile.TemporaryDirectory(prefix="ens_accept_") as tmp:
        cfg_path = Path(tmp) / f"{point_id}.yaml"
        cfg_path.write_text(out, encoding="utf-8")
        from e1 import checks as K, grid as G, writers as W
        cfg = e1config.load_config(cfg_path)          # D39 guard must accept
        grid = G.build_grid(cfg)
        written = W.write_all_inputs(cfg, grid, Path(tmp))
        results = {}
        ok = True
        for name in ("SELECTOR.IN", "PROFILE.DAT", "ATMOSPH.IN"):
            mine = (Path(tmp) / name).read_bytes()
            theirs = (S0_ARCHIVE / name).read_bytes()
            if name == "SELECTOR.IN":
                a = mine.decode("ascii").splitlines(keepends=True)
                b = theirs.decode("ascii").splitlines(keepends=True)
                diff = [i + 1 for i, (x, y) in enumerate(zip(a, b)) if x != y]
                title = [i + 1 for i, ln in enumerate(b)
                         if "heavy-metal migration" in ln]
                same = len(a) == len(b) and set(diff) <= set(title)
                results[name] = dict(identical=bool(same), differing_lines=diff,
                                     title_lines=title, n_lines=len(a))
            else:
                results[name] = dict(identical=bool(mine == theirs),
                                     bytes=len(mine))
            ok = ok and results[name]["identical"]
        sv = K.run_self_validation(cfg, grid, written["PROFILE.DAT"])
        summary = K.summarize_self_validation(sv)
        results["self_validation"] = dict(
            total=summary["total"], gating=f"{summary['gating_passed']}/"
            f"{summary['gating_total']}",
            non_gating_failures=summary["reported_failures"])
        ok = ok and summary["gating_passed"] == summary["gating_total"]
    print("[acceptance] all-adopted point -> S0 archived engine inputs")
    for name in ("SELECTOR.IN", "PROFILE.DAT", "ATMOSPH.IN"):
        r = results[name]
        if name == "SELECTOR.IN":
            print(f"  [{'PASS' if r['identical'] else 'FAIL'}] {name}: "
                  f"{r['n_lines']} lines, differing line(s) {r['differing_lines']} "
                  f"(run-title line(s) {r['title_lines']}; that is the ONLY "
                  f"permitted difference)")
        else:
            print(f"  [{'PASS' if r['identical'] else 'FAIL'}] {name}: "
                  f"byte-identical ({r['bytes']} bytes)")
    print(f"  [{'PASS' if results['self_validation']['gating'] else 'FAIL'}] "
          f"self-validation: {results['self_validation']['gating']} gating "
          f"({results['self_validation']['total']} total, non-gating failures "
          f"{results['self_validation']['non_gating_failures']})")
    print(f"[acceptance] {'PASS' if ok else 'FAIL'}")
    if report_out:
        report_out.parent.mkdir(parents=True, exist_ok=True)
        report_out.write_text(json.dumps(results, indent=1, sort_keys=True) + "\n",
                              encoding="utf-8", newline="\n")
    return 0 if ok else 1


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def generate_point(point_file: Path, out_dir: Path, tier: str,
                   env: e1env.Envelope, text: str, raw: dict) -> dict:
    """One point file -> one config file. Returns the metadata record."""
    point_id, given, sampled, direct_ic = load_point(point_file, env)
    _validate_ranges(sampled, env)
    _check_edit_map(env)
    if not all(c.isalnum() or c in "_.-" for c in point_id):
        raise PointRefused(f"point_id {point_id!r} carries characters unsafe "
                           "for a file or workspace name")
    geom = realise_geometry(sampled, env, raw)
    phys = realise_physics(sampled, raw, geom, given, env, direct_ic)
    phys["direct_ic"] = dict(direct_ic)
    phys["q_pond"] = float(sampled["q_pond_m_per_d"])
    derived = derived_numbers(phys, geom, raw)
    out = render_config(text, raw, env, point_id, sampled, geom, phys, derived, tier)
    dest = out_dir / f"{point_id}.yaml"
    dest.write_text(out, encoding="utf-8", newline="\n")

    from e1 import checks as K, grid as G, writers as W
    cfg = e1config.load_config(dest)                 # the validation the brief names
    grid = G.build_grid(cfg)
    with tempfile.TemporaryDirectory(prefix="ens_selfval_") as tmp:
        written = W.write_all_inputs(cfg, grid, Path(tmp))
        summary = K.summarize_self_validation(
            K.run_self_validation(cfg, grid, written["PROFILE.DAT"]))
    metadata = dict(
        point_id=point_id, tier=tier, config_path=dest.as_posix(),
        given_overrides=sorted(given), direct_ic=sorted(direct_ic),
        n_nodes=grid.n_nodes,
        domain_length_m=geom["domain_length_m"],
        obs_absolute_depths_m=geom["obs_absolute_m"],
        obs_offsets_in_sand=[geom["obs_offsets_m"][i]
                             for i in geom["obs_indices_in_sand"]],
        dt_max_d=derived["dt_max_d"], dt_ceiling_d=derived["dt_bound_d"],
        sampled_geometry=geom["sampled"],
        realised_geometry=dict(sludge_m=geom["sludge_m"], peat_m=geom["peat_m"],
                               water_table_m=geom["water_table_m"]),
        self_validation=dict(total=summary["total"],
                             gating_passed=summary["gating_passed"],
                             gating_total=summary["gating_total"],
                             reported_failures=summary["reported_failures"]),
    )
    return metadata


def main(argv: t.Optional[t.List[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__.splitlines()[0],
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--point", type=Path, action="append", default=[],
                    help="point JSON file (repeatable)")
    ap.add_argument("--adopted", action="store_true",
                    help="generate the all-adopted point (no point file)")
    ap.add_argument("--adopted-point-id", default="ENS_adopted")
    ap.add_argument("--tier", default="P1", help="tier label for the config")
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--acceptance", action="store_true",
                    help="run the S0 byte-identity acceptance test and exit")
    ap.add_argument("--acceptance-report", type=Path, default=None)
    args = ap.parse_args(argv)

    if args.acceptance:
        return acceptance(args.acceptance_report)

    if not args.point and not args.adopted:
        ap.print_help()
        return 2

    env = e1env.load_envelope()
    text = BASE.read_text(encoding="utf-8")
    raw = yaml.safe_load(text)

    jobs: t.List[t.Tuple[Path, str]] = [(p, args.tier) for p in args.point]
    if args.adopted:
        tmp = Path(tempfile.mkdtemp())
        payload = {"point_id": args.adopted_point_id, "values": {}}
        path = tmp / "adopted.json"
        path.write_text(json.dumps(payload), encoding="utf-8")
        jobs.append((path, "adopted"))

    args.out_dir.mkdir(parents=True, exist_ok=True)
    metadatas = []
    rc = 0
    for point_file, tier in jobs:
        try:
            meta = generate_point(point_file, args.out_dir, tier, env, text, raw)
        except PointRefused as exc:
            print(f"[ens-gen] REFUSED {point_file.name}: {exc}")
            rc = 1
            continue
        metadatas.append(meta)
        print(f"[ens-gen] {meta['point_id']}: {meta['n_nodes']} nodes, "
              f"L_dom={meta['domain_length_m']:g} m, dt_max={meta['dt_max_d']:g} d, "
              f"obs={meta['obs_absolute_depths_m']}, "
              f"sand-flagged offsets={meta['obs_offsets_in_sand']}, "
              f"checks {meta['self_validation']['gating_passed']}/"
              f"{meta['self_validation']['gating_total']}")
    if metadatas:
        meta_path = args.out_dir / "generated.json"
        existing = (json.loads(meta_path.read_text(encoding="utf-8"))
                    if meta_path.is_file() else {})
        for meta in metadatas:
            existing[meta["point_id"]] = meta
        meta_path.write_text(json.dumps(existing, indent=1, sort_keys=True)
                             + "\n", encoding="utf-8", newline="\n")
        print(f"[ens-gen] wrote {len(metadatas)} config(s) to "
              f"{args.out_dir.as_posix()} and {meta_path.name}")
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
