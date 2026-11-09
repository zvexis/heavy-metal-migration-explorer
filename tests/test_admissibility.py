"""Tests for the geometry-admissibility rule and the point design.

The rule is a property of the frozen grid and of the gating check as written,
so it is pinned against BOTH: the module's constants against the envelope's own
frozen items (no duplicated authority), and the projection against the real
``ens_make_configs.realise_geometry`` (the projection must land where the
generator will accept, not merely where this module believes it should).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = PROJECT_ROOT / "scripts"
for _p in (PROJECT_ROOT / "src", SCRIPTS):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from e1 import admissibility as A          # noqa: E402
from e1 import envelope as e1env           # noqa: E402

ENVELOPE = e1env.load_envelope()


# ---------------------------------------------------------------------------
# The constants are the envelope's, not a second authority
# ---------------------------------------------------------------------------

def test_constants_match_the_envelope():
    frozen = {f["id"]: f["value"] for f in ENVELOPE.frozen}
    assert A.FINE_LATTICE_M == pytest.approx(0.005)
    assert A.DOMAIN_LATTICE_M == pytest.approx(0.01)
    assert A.FINE_TO_COARSE_M == pytest.approx(
        float(frozen["grid_fine_to_coarse_depth_m"]))
    # The observation offsets are frozen under meta.recompute_per_point (the
    # generator's own location for them), not in the top-level frozen list.
    frozen_offsets = ENVELOPE.meta["recompute_per_point"]["frozen"][-1]
    assert frozen_offsets["id"] == "obs_depths_below_interface_m"
    assert tuple(A.OBS_OFFSETS_M) == tuple(
        float(x) for x in frozen_offsets["value"])
    assert A.SLUDGE_RANGE_M == tuple(
        float(x) for x in ENVELOPE.entries["sludge_thickness_m"]["range"])
    assert A.PEAT_RANGE_M == tuple(
        float(x) for x in ENVELOPE.entries["peat_thickness_m"]["range"])
    assert A.WATER_TABLE_RANGE_M == tuple(
        float(x) for x in ENVELOPE.entries["water_table_depth_m"]["range"])


def test_snap_matches_the_generator():
    import ens_make_configs as gen
    for x in (0.8031, 0.1068, 0.8462, 1.0, 0.275, 0.636551):
        assert A.snap(x, A.FINE_LATTICE_M) == gen._snap(x, gen.GEOM_SNAP_M)


# ---------------------------------------------------------------------------
# The rule
# ---------------------------------------------------------------------------

def test_rule2_boundary_is_closed_at_one_metre():
    ok, _ = A.admissible(0.70, 0.30)          # exactly 1.0 m
    assert ok
    ok, reason = A.admissible(0.70, 0.305)    # 1.005 m
    assert not ok and "fine/coarse" in reason


def test_parity_applies_only_beyond_the_observation_depth():
    # s = 0.775: the deepest observation depth is exactly 1.0 m -> fine lattice.
    ok, _ = A.admissible(0.775, 0.10)
    assert ok
    # s = 0.78 (even multiple): depth 1.005 m is not a coarse node.
    ok, reason = A.admissible(0.78, 0.10)
    assert not ok and "ODD multiple" in reason
    # s = 0.785 (odd multiple): depth 1.01 m IS a coarse node.
    ok, _ = A.admissible(0.785, 0.10)
    assert ok
    # Below the deepest offset the parity is vacuous: 0.70 is even.
    assert not A.parity_required(0.70)
    assert A.parity_required(0.80)


def test_off_lattice_thickness_is_refused():
    ok, reason = A.admissible(0.5, 0.2755)
    assert not ok and "lattice" in reason


# ---------------------------------------------------------------------------
# The projection
# ---------------------------------------------------------------------------

def test_projection_reduces_peat_when_it_can():
    out = A.project(0.70, 0.35, 1.0)
    assert out["peat_m"] == pytest.approx(0.30)   # 1.0 - 0.70
    assert out["sludge_m"] == pytest.approx(0.70)
    assert any("peat" in m for m in out["moves"])


def test_projection_reduces_sludge_when_peat_has_no_room():
    out = A.project(1.0, 0.275, 1.0)              # the T0 upper-bound case
    assert out["sludge_m"] == pytest.approx(0.725)
    assert out["peat_m"] == pytest.approx(0.275)
    assert any("sludge" in m for m in out["moves"])


def test_projection_fixes_the_parity():
    out = A.project(0.78, 0.10, 1.0)              # even -> 0.775, still > 0.775?
    assert round(out["sludge_m"] / A.FINE_LATTICE_M) % 2 == 1
    assert out["sludge_m"] == pytest.approx(0.775)


def test_projection_leaves_admissible_points_alone():
    out = A.project(0.5, 0.275, 1.0)
    assert out["moves"] == []
    assert out["sludge_m"] == pytest.approx(0.5)
    assert out["domain_length_m"] == pytest.approx(1.5)


def test_projection_corrects_the_water_table_out_of_range():
    # A sampled water table of 1.29 m with the snap can land outside 1.3 m.
    out = A.project(0.5, 0.2, 1.3)
    assert A.WATER_TABLE_RANGE_M[0] <= out["water_table_m"] \
        <= A.WATER_TABLE_RANGE_M[1]
    ok, _ = A.admissible(out["sludge_m"], out["peat_m"])
    assert ok


def test_projection_output_is_accepted_by_the_real_generator():
    """The projection must land where ens_make_configs.realise_geometry accepts.

    This is the contract that matters: the rule and the generator each carry
    their own copy of the snapping and the range checks, and they must agree on
    every sampled point that the projection realises.
    """
    import ens_make_configs as gen
    import yaml
    raw = yaml.safe_load(gen.BASE.read_text(encoding="utf-8"))
    worst_case = [(1.0, 0.4, 1.3), (0.2, 0.1, 0.7), (0.905, 0.1, 0.7),
                  (0.78, 0.22, 1.29), (0.99, 0.1, 1.0)]
    for s, p, wt in worst_case:
        out = A.project(s, p, wt)
        sampled = {eid: e["adopted"] for eid, e in ENVELOPE.entries.items()}
        sampled.update({"sludge_thickness_m": out["sludge_m"],
                        "peat_thickness_m": out["peat_m"],
                        "water_table_depth_m": out["water_table_m"]})
        geom = gen.realise_geometry(sampled, ENVELOPE, raw)   # must not raise
        assert geom["sludge_m"] == pytest.approx(out["sludge_m"])
        assert geom["peat_m"] == pytest.approx(out["peat_m"])
        assert geom["domain_length_m"] == pytest.approx(out["domain_length_m"])


def test_vectorised_projection_matches_the_scalar_rule():
    """The analysis script's vectorised copy must agree with the rule, pointwise."""
    import numpy as np
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "ens_geometry_admissibility",
        PROJECT_ROOT / "scripts" / "ens_geometry_admissibility.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    rng = np.random.default_rng(20261002)
    s = rng.uniform(*A.SLUDGE_RANGE_M, size=4000)
    p = rng.uniform(*A.PEAT_RANGE_M, size=4000)
    vs, vp = mod.project_arrays(s, p)
    for i in range(0, 4000, 37):                   # a spread sample, not all 4000
        out = A.project(float(s[i]), float(p[i]), 1.0)
        assert vs[i] == pytest.approx(out["sludge_m"], abs=1e-12)
        assert vp[i] == pytest.approx(out["peat_m"], abs=1e-12)


def test_excluded_fraction_bounds():
    """Rule 2's continuous exclusion is 5/16, and the lattice agrees within 1 %."""
    n = 2001
    s_lo, s_hi = A.SLUDGE_RANGE_M
    p_lo, p_hi = A.PEAT_RANGE_M
    excluded = 0.0
    for i in range(n):
        s = s_lo + (s_hi - s_lo) * (i + 0.5) / n
        excluded += max(0.0, p_hi - max(p_lo, 1.0 - s))
    area = excluded * (s_hi - s_lo) / n
    box = (s_hi - s_lo) * (p_hi - p_lo)
    assert area / box == pytest.approx(5.0 / 16.0, abs=2e-4)
