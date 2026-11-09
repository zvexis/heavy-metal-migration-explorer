#!/usr/bin/env python
"""P1b1: the exact geometry-admissibility rule, its measure, and the check's misfire.

WHAT THIS ANSWERS, AND WHY IT IS A SCRIPT AND NOT A PARAGRAPH
=============================================================
The P1 point design must refuse or project geometries the frozen grid cannot
represent, and phase P1a measured that "roughly one (sludge, peat) point in
three" of the approved box is inadmissible. Three things must be established
with evidence rather than asserted:

1. THE RULE. ``e1.admissibility`` states it (breakpoint in the fine region;
   observation-depth parity beyond 1.0 m; domain-length/water-table range).
   Here it is measured: the excluded fraction of the box by exact lattice
   enumeration and by closed form, plus the Sobol fraction under the approved
   sampling.
2. THE MECHANISM, reproduced. Three probe geometries are built through the
   REAL generator code path into a temp directory, written with the REAL
   writer and checked with the REAL gating check -- no engine, nothing written
   under ``config/`` or ``runs/``. One probe is inside the fine region (must
   pass); one has a breakpoint beyond 1.0 m on the coarse lattice and IS
   exactly representable (the gating check nevertheless fails -- the defect
   CANDIDATE, recorded, not fixed); one is genuinely not representable.
3. WHAT IT COSTS. The certificate is analytic and does not care where the
   engine can run; but the ENGINE can only validate points it can represent.
   The certificate fractions restricted to the excluded geometry set, before
   and after the projection, are computed from the same 10^6-point Sobol
   sample the Stage-1 screen uses (``e1.envelope.sample_points``, fixed seed;
   this script does not read or re-run ``scripts/ens_screen.py``'s output).

CONSEQUENCE, STATED PLAINLY. The certificate region reported by the screen is
computed analytically over the FULL envelope. The engine-validated region of
the ensemble is a statement over the SAMPLED SUBSPACE and over the admissible
geometry, so it is smaller for two independent reasons; every engine-side
fraction in P2 must carry both restrictions.

Usage
-----
    python scripts/ens_geometry_admissibility.py            # table + JSON
    python scripts/ens_geometry_admissibility.py --n 200000 # smaller sample
"""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
import typing as t
from pathlib import Path

import numpy as np
import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "src"))
sys.path.insert(0, str(PROJECT_ROOT / "scripts"))

from e1 import admissibility as A                    # noqa: E402
from e1 import config as e1config                    # noqa: E402
from e1 import envelope as e1env                     # noqa: E402
from e1 import checks as K                           # noqa: E402
from e1 import grid as G                             # noqa: E402
from e1 import writers as W                          # noqa: E402
import ens_make_configs as gen                       # noqa: E402

DEFAULT_OUT = (PROJECT_ROOT / "runs" / "ENS" / "analysis"
               / "geometry_admissibility.json")

#: Probe geometries, and what the gating check MUST do with each. The
#: expectations are the design's own: if the check's behaviour moves, the P1
#: design must be revisited, so a mismatch is a hard failure of this script.
PROBES: t.Tuple[dict, ...] = (
    dict(tag="G_fine", sludge_m=0.70, peat_m=0.25, water_table_m=1.0,
         breakpoint_m=0.95, on_coarse_lattice=True, expect_pass=True,
         why="breakpoint inside the fine region: the check is exact here"),
    dict(tag="G_coarse_exact", sludge_m=0.805, peat_m=0.395, water_table_m=1.0,
         breakpoint_m=1.20, on_coarse_lattice=True, expect_pass=False,
         why="breakpoint 1.20 m EXACTLY on the coarse lattice (PROFILE.DAT row "
             "221 carries Mat=2, peat), yet the gating check reads the node at "
             "2*z_b-1.0 = 1.40 m and fails: the over-strictness evidence"),
    dict(tag="G_coarse_off", sludge_m=0.905, peat_m=0.35, water_table_m=1.0,
         breakpoint_m=1.255, on_coarse_lattice=False, expect_pass=False,
         why="breakpoint 1.255 m is not on any node: genuinely not "
             "representable (rejected for the right outcome by the wrong row)"),
)


def _rel(path: Path) -> str:
    """Project-relative POSIX path when inside the project, else absolute."""
    try:
        return path.resolve().relative_to(PROJECT_ROOT).as_posix()
    except ValueError:
        return path.resolve().as_posix()


# ---------------------------------------------------------------------------
# 1. The rule's measure over the box
# ---------------------------------------------------------------------------

def lattice_counts() -> dict:
    """Exact counts over the 0.005 m lattice of the approved (sludge, peat) box."""
    s_lo, s_hi = A.SLUDGE_RANGE_M
    p_lo, p_hi = A.PEAT_RANGE_M
    step = A.FINE_LATTICE_M
    si = [round(s_lo / step) + i
          for i in range(int(round((s_hi - s_lo) / step)) + 1)]
    pj = [round(p_lo / step) + j
          for j in range(int(round((p_hi - p_lo) / step)) + 1)]
    n_total = len(si) * len(pj)
    n_rule2 = sum(1 for i in si for j in pj if (i + j) * step > 1.0 + 1e-9)
    n_parity = sum(1 for i in si for j in pj
                   if (i + j) * step <= 1.0 + 1e-9 and (i * step) > 0.775 + 1e-9
                   and i % 2 == 0)
    n_ok = 0
    for i in si:
        for j in pj:
            ok, _ = A.admissible(i * step, j * step)
            n_ok += bool(ok)
    return dict(lattice_step_m=step,
                n_sludge_values=len(si), n_peat_values=len(pj),
                n_points=n_total, n_excluded_rule2=n_rule2,
                n_excluded_parity=n_parity,
                n_excluded_total=n_total - n_ok,
                n_admissible=n_ok,
                fraction_excluded_rule2=n_rule2 / n_total,
                fraction_excluded_parity=n_parity / n_total,
                fraction_excluded_total=(n_total - n_ok) / n_total,
                fraction_admissible=n_ok / n_total)


def continuous_area_check(n: int = 2001) -> dict:
    """Exact closed form vs a fine-grid area count of rule 2's exclusion.

    The excluded set is ``{s + p > 1}`` inside ``[0.2,1.0] x [0.1,0.4]``. Two
    regimes: for ``s in [1 - p_hi, 1 - p_lo] = [0.6, 0.9]`` the excluded
    p-interval is ``(1 - s, 0.4]``, length ``s - 0.6``; for ``s > 0.9`` the
    whole p-interval is excluded, length 0.3. Hence
    ``area = 0.5*(0.9-0.6)^2 + 0.1*0.3 = 0.075`` of the 0.24 box = 5/16.
    (A first version of this function used ``0.5*(1.0-0.6)^2`` -- right for an
    unbounded p range, wrong under the p <= 0.4 cap; the grid count caught it.)
    """
    s_lo, s_hi = A.SLUDGE_RANGE_M
    p_lo, p_hi = A.PEAT_RANGE_M
    box = (s_hi - s_lo) * (p_hi - p_lo)
    excluded = 0.0
    for i in range(n):
        s = s_lo + (s_hi - s_lo) * (i + 0.5) / n
        lo = max(p_lo, 1.0 - s)
        if lo < p_hi:
            excluded += (p_hi - lo)
    area_excluded = excluded * (s_hi - s_lo) / n
    s_a = max(s_lo, 1.0 - p_hi)          # 0.6: exclusion starts here
    s_b = min(s_hi, 1.0 - p_lo)          # 0.9: the whole p range is excluded
    closed = 0.5 * (s_b - s_a) ** 2 + max(0.0, s_hi - s_b) * (p_hi - p_lo)
    return dict(box_area_m2=box, excluded_area_closed_form_m2=closed,
                excluded_area_grid_m2=area_excluded,
                fraction_excluded_closed_form=closed / box,
                fraction_excluded_grid=area_excluded / box,
                grid_points=n)


# ---------------------------------------------------------------------------
# 2. The probes: the mechanism, through the real code path
# ---------------------------------------------------------------------------

def _probe_config(directory: Path, tag: str, sludge_m: float, peat_m: float,
                  water_table_m: float) -> dict:
    """One probe config, built by the generator's own functions, in temp space.

    ``gen.realise_geometry`` is deliberately BYPASSED: it refuses breakpoints
    beyond the fine region by design, and the probe exists precisely to build
    the refused geometry and watch the gating check reject it. The realised
    dict is assembled here with the generator's own helpers, so the config text
    and the PROFILE.DAT are the generator's own output for that geometry.
    """
    env = e1env.load_envelope()
    text = gen.BASE.read_text(encoding="utf-8")
    raw = yaml.safe_load(text)
    sampled = {eid: e["adopted"] for eid, e in env.entries.items()}
    sampled["sludge_thickness_m"] = sludge_m
    sampled["peat_thickness_m"] = peat_m
    sampled["water_table_depth_m"] = water_table_m

    dz_fine = float(raw["grid"]["dz_fine_m"])
    dz_coarse = float(raw["grid"]["dz_coarse_m"])
    z_switch = float(raw["grid"]["fine_to_coarse_depth_m"])
    offsets = [float(x) for x in
               env.meta["recompute_per_point"]["frozen"][-1]["value"]]
    s = gen._snap(sludge_m, A.FINE_LATTICE_M)
    p = gen._snap(peat_m, A.FINE_LATTICE_M)
    l_dom = gen._snap(s + water_table_m, A.DOMAIN_LATTICE_M)
    wt = l_dom - s
    obs = [s + o for o in offsets]
    nodes = gen._node_columns(l_dom, dz_fine, dz_coarse, z_switch)
    n_nodes = (round(z_switch / dz_fine)
               + round((l_dom - z_switch) / dz_coarse) + 1)
    geom = dict(sludge_m=s, peat_m=p, domain_length_m=l_dom, water_table_m=wt,
                obs_absolute_m=[round(x, 9) for x in obs],
                obs_offsets_m=offsets, n_nodes=n_nodes,
                obs_indices_in_sand=[i for i, d in enumerate(obs)
                                     if d > s + p + 1e-12],
                sampled=dict(sludge_m=sludge_m, peat_m=peat_m,
                             water_table_m=water_table_m))
    phys = gen.realise_physics(sampled, raw, geom, {}, env)
    phys["q_pond"] = float(sampled["q_pond_m_per_d"])
    derived = gen.derived_numbers(phys, geom, raw)
    out = gen.render_config(text, raw, env, tag, sampled, geom, phys, derived,
                            "geometry-probe")
    cfg_path = directory / f"{tag}.yaml"
    cfg_path.write_text(out, encoding="utf-8", newline="\n")
    cfg = e1config.load_config(cfg_path)
    grid = G.build_grid(cfg)
    written = W.write_all_inputs(cfg, grid, directory)

    # The gating check, as the generator runs it.
    try:
        K.run_self_validation(cfg, grid, written["PROFILE.DAT"])
        failures: t.List[str] = []
    except K.SelfValidationError as exc:
        failures = [ln.strip() for ln in str(exc).splitlines()[1:]]

    # What the check read, and what the node at the breakpoint actually holds.
    lines = written["PROFILE.DAT"].read_text(encoding="ascii").splitlines()
    node_rows = []
    for ln in lines[3:]:
        tok = ln.split()
        if len(tok) < 4:
            break
        try:
            float(tok[0])
        except ValueError:
            break
        node_rows.append(tok)
    z_b = s + p
    idx_check = round(z_b / cfg.dz_fine_m)
    idx_true = int(np.argmin([abs(z - z_b) for z in nodes]))

    def row_facts(i: int) -> dict:
        return dict(row=i + 1, z_m=round(-float(node_rows[i][1]), 9),
                    mat=int(node_rows[i][3]))

    return dict(
        tag=tag, config_path=_rel(cfg_path),
        sludge_m=s, peat_m=p, water_table_m=wt, domain_length_m=l_dom,
        n_nodes=n_nodes, breakpoint_m=round(z_b, 9),
        breakpoint_on_node=bool(abs(nodes[idx_true] - z_b) < 1e-9),
        check_reads_row=row_facts(idx_check),
        true_node_row=row_facts(idx_true),
        check_expected_mat=cfg.material_at_depth(z_b).index,
        gating_failures=failures, all_checks_pass=not failures,
    )


# ---------------------------------------------------------------------------
# 3. The certificate restriction (analytic), from the screen's own sampler
# ---------------------------------------------------------------------------

def _snap_array(x: np.ndarray, step: float) -> np.ndarray:
    return np.round(np.round(x / step) * step, 9)


def project_arrays(s: np.ndarray, p: np.ndarray) -> t.Tuple[np.ndarray, np.ndarray]:
    """Vectorised copy of :func:`e1.admissibility.project`'s geometry steps.

    Pinned to the scalar implementation by ``tests/test_admissibility.py``;
    used here only to move 10^6 sampled points, which the scalar form would
    take minutes to do. Steps 1-3 of the rule; the domain-length step moves no
    certificate input.
    """
    s = _snap_array(s, A.FINE_LATTICE_M)
    p = _snap_array(p, A.FINE_LATTICE_M)
    need = s + p > A.FINE_TO_COARSE_M + 1e-9
    peat_branch = need & (A.FINE_TO_COARSE_M - s >= A.PEAT_RANGE_M[0] - 1e-9)
    p = np.where(peat_branch,
                 _snap_array(A.FINE_TO_COARSE_M - s, A.FINE_LATTICE_M), p)
    sludge_branch = need & ~peat_branch
    s = np.where(sludge_branch,
                 _snap_array(A.FINE_TO_COARSE_M - p, A.FINE_LATTICE_M), s)
    parity = s + max(A.OBS_OFFSETS_M) > A.FINE_TO_COARSE_M + 1e-9
    even = (np.abs(s / A.FINE_LATTICE_M - np.round(s / A.FINE_LATTICE_M)) < 1e-7)
    even &= (np.round(s / A.FINE_LATTICE_M) % 2 == 0)
    s = np.where(parity & even,
                 _snap_array(s - A.FINE_LATTICE_M, A.FINE_LATTICE_M), s)
    return s, p


def sobol_quantification(envelope: e1env.Envelope, n: int) -> dict:
    """Excluded fractions and certificate fractions, from the screen's sampler."""
    ids = ([e1env.ID_SLUDGE_THICKNESS, e1env.ID_PEAT_THICKNESS,
            "water_table_depth_m"]
           + [e1env.ID_KD_ORGANIC[m] for m in e1env.METALS]
           + [e1env.ID_THETA_S["sludge"], e1env.ID_THETA_S["peat"],
              e1env.ID_RHO_B["sludge"], e1env.ID_RHO_B["peat"],
              e1env.ID_Q_POND, e1env.ID_T_POND, e1env.ID_Q_POST])
    points = e1env.sample_points(envelope, n, ids=ids)
    s = _snap_array(points[e1env.ID_SLUDGE_THICKNESS], A.FINE_LATTICE_M)
    p = _snap_array(points[e1env.ID_PEAT_THICKNESS], A.FINE_LATTICE_M)
    excluded_rule2 = s + p > A.FINE_TO_COARSE_M + 1e-9
    parity_bad = ((s > 0.775 + 1e-9)
                  & (np.round(s / A.FINE_LATTICE_M) % 2 == 0))
    excluded = excluded_rule2 | (parity_bad & ~excluded_rule2)

    def certificate_mask(ss, pp):
        masks = {}
        for metal in e1env.METALS:
            point = dict(points)
            point[e1env.ID_SLUDGE_THICKNESS] = ss
            point[e1env.ID_PEAT_THICKNESS] = pp
            margin = (np.asarray(e1env.w_adv(point, metal))
                      - np.asarray(e1env.w_supply(point)) - e1env.B_WORST_M)
            masks[metal] = margin > 0
        return masks

    cert = certificate_mask(s, p)
    # The screen evaluates the certificate at the RAW sampled geometry; this
    # script evaluates it at the SNAPPED geometry (the engine-representable
    # one). Keep both: the raw one cross-checks the screen exactly, and the
    # snapped-minus-raw difference is the snapping effect on the fractions.
    cert_raw = certificate_mask(np.asarray(points[e1env.ID_SLUDGE_THICKNESS]),
                                np.asarray(points[e1env.ID_PEAT_THICKNESS]))
    s_proj, p_proj = project_arrays(s, p)
    cert_proj = certificate_mask(s_proj, p_proj)

    per_metal = {}
    for metal in e1env.METALS:
        c = cert[metal]
        cp = cert_proj[metal]
        per_metal[metal] = dict(
            certified_fraction_sampled=float(np.mean(c)),
            certified_fraction_sampled_raw=float(np.mean(cert_raw[metal])),
            certified_fraction_in_excluded=(
                float(np.mean(c[excluded])) if excluded.any() else None),
            excluded_share_of_certified=(
                float(np.mean(excluded[c])) if c.any() else None),
            certified_fraction_after_projection=float(np.mean(cp)),
            certified_fraction_after_projection_among_excluded=(
                float(np.mean(cp[excluded])) if excluded.any() else None),
            excluded_flips_to_not_certified=int(np.sum(excluded & c & ~cp)),
        )
    return dict(
        n=n, sampled_ids=ids,
        sampler_note=("re-derived from e1.envelope.sample_points with the "
                      "fixed seed; columns of the SAME full-envelope design as "
                      "the screen (a subset call does not reduce the Sobol "
                      "dimension)"),
        geometry_note=("s and p are snapped to the 0.005 m lattice before the "
                       "rule is applied, exactly as ens_make_configs does; the "
                       "projection is admissibility.project (vectorised copy, "
                       "pinned by tests)"),
        excluded_fraction_snapped=float(np.mean(excluded)),
        excluded_fraction_rule2=float(np.mean(excluded_rule2)),
        excluded_fraction_parity_only=float(np.mean(parity_bad & ~excluded_rule2)),
        projection_moves_sludge=float(np.mean(np.abs(s_proj - s) > 1e-9)),
        projection_moves_peat=float(np.mean(np.abs(p_proj - p) > 1e-9)),
        per_metal=per_metal,
    )


def screen_cross_check(sobol: dict) -> dict:
    """Cross-check the recomputed band-0.8 fractions against the screen.

    Exact agreement is expected: ``sample_points`` is called with the same
    fixed seed and the same point count, and a subset call keeps the same
    Sobol columns, so the certificate columns of this script and of
    ``scripts/ens_screen.py`` are drawn from the identical sequence. A
    difference above tolerance means one of the two implementations of the
    certificate moved and neither may be quoted until they agree again.
    """
    path = PROJECT_ROOT / "runs" / "ENS" / "analysis" / "analytic_screen.json"
    with path.open("r", encoding="utf-8") as fh:
        screen = json.load(fh)
    per_metal = {}
    worst = 0.0
    for metal in e1env.METALS:
        published = float(
            screen["metals"][metal]["certified_retained_fraction_band_worst"])
        mine = float(sobol["per_metal"][metal]["certified_fraction_sampled_raw"])
        diff = abs(published - mine)
        worst = max(worst, diff)
        per_metal[metal] = dict(
            screen=published, recomputed_raw=mine, abs_diff=diff,
            snapping_delta=(sobol["per_metal"][metal]
                            ["certified_fraction_sampled"] - mine))
    tolerance = 1e-9
    return dict(
        source=_rel(path),
        note=("compared at the RAW sampled geometry, where exact agreement "
              "is expected (same seed, same n, same Sobol columns); above "
              "tolerance the certificate implementation moved. The "
              "per-metal snapping_delta is the lattice-snapping effect on "
              "the fraction, not an error"),
        per_metal=per_metal,
        max_abs_diff=worst,
        tolerance=tolerance,
        passed=bool(worst <= tolerance),
    )


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def main(argv: t.Optional[t.List[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__.splitlines()[0],
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n", type=int, default=1_000_000,
                    help="Sobol points for the certificate restriction "
                         "(default: %(default)s, the screen's own size)")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args(argv)

    envelope = e1env.load_envelope()
    document: dict = dict(schema_version=1,
                          kind="p1b1_geometry_admissibility",
                          envelope=_rel(envelope.path))

    lattice = lattice_counts()
    continuous = continuous_area_check()
    print(f"[admiss] rule: sludge + peat <= 1.0 m (breakpoint in the fine "
          f"region), plus the observation-parity rule when an observation "
          f"depth passes 1.0 m")
    print(f"[admiss] lattice box {lattice['n_sludge_values']} x "
          f"{lattice['n_peat_values']} = {lattice['n_points']} points: "
          f"rule 2 excludes {lattice['n_excluded_rule2']} "
          f"({100 * lattice['fraction_excluded_rule2']:.3f} %), parity "
          f"excludes a further {lattice['n_excluded_parity']} "
          f"({100 * lattice['fraction_excluded_parity']:.3f} %), total "
          f"{100 * lattice['fraction_excluded_total']:.3f} % excluded")
    print(f"[admiss] continuous box: closed-form excluded fraction "
          f"{continuous['fraction_excluded_closed_form']:.6f} "
          f"(grid check {continuous['fraction_excluded_grid']:.6f})")

    probes = []
    with tempfile.TemporaryDirectory(prefix="ens_geom_") as tmp:
        for spec in PROBES:
            got = _probe_config(Path(tmp), **{k: spec[k] for k in
                                              ("tag", "sludge_m", "peat_m",
                                               "water_table_m")})
            got["why"] = spec["why"]
            got["breakpoint_on_coarse_lattice"] = spec["on_coarse_lattice"]
            got["expect_pass"] = spec["expect_pass"]
            got["as_expected"] = bool(got["all_checks_pass"]
                                      is spec["expect_pass"])
            probes.append(got)
            status = "PASS" if got["all_checks_pass"] else "FAIL"
            detail = got["gating_failures"][0] if got["gating_failures"] else "-"
            print(f"[admiss] {got['tag']}: checks {status}; "
                  f"breakpoint {got['breakpoint_m']} m on a node "
                  f"{got['breakpoint_on_node']}; check read z="
                  f"{got['check_reads_row']['z_m']} (Mat "
                  f"{got['check_reads_row']['mat']}, expected "
                  f"{got['check_expected_mat']}); true node z="
                  f"{got['true_node_row']['z_m']} (Mat "
                  f"{got['true_node_row']['mat']})")
            if detail != "-":
                print(f"[admiss]   {detail}")
    document.update(lattice=lattice, continuous=continuous, probes=probes)

    sobol = sobol_quantification(envelope, args.n)
    document["sobol"] = sobol
    cross = screen_cross_check(sobol)
    document["screen_cross_check"] = cross
    print(f"[admiss] screen cross-check (band 0.8 vs analytic_screen.json): "
          f"max |diff| = {cross['max_abs_diff']:.3e} "
          f"({'PASS' if cross['passed'] else 'FAIL'})")
    print(f"[admiss] Sobol ({args.n} points, snapped): excluded "
          f"{100 * sobol['excluded_fraction_snapped']:.3f} % "
          f"(rule 2 {100 * sobol['excluded_fraction_rule2']:.3f} %, parity "
          f"{100 * sobol['excluded_fraction_parity_only']:.3f} %)")
    print("[admiss] certificate (band 0.8) restricted to engine-representable "
          "geometry, per metal:")
    for metal, block in sobol["per_metal"].items():
        print(f"[admiss]   {metal}: certified "
              f"{block['certified_fraction_sampled']:.4f} full -> "
              f"{block['certified_fraction_after_projection']:.4f} after "
              f"projection; in the excluded set "
              f"{block['certified_fraction_in_excluded']:.4f} certified; "
              f"{block['excluded_flips_to_not_certified']} certified points "
              f"flip when projected")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(document, indent=1, sort_keys=True,
                                   allow_nan=False) + "\n",
                        encoding="utf-8", newline="\n")
    print(f"[admiss] wrote {_rel(args.out)}")

    ok = all(pr["as_expected"] for pr in probes)
    if not ok:
        print("[admiss] FAIL: a probe did not behave as the P1 design assumes; "
              "the design record must be revisited before any run",
              file=sys.stderr)
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
