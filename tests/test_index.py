"""Tests for e1.index -- the single implementation of the Zd contamination index.

Copied into this repository on 2026-10-02 from the project-level
``tests/test_index.py`` (outside the sm-migration working tree, where it was
written to be run against this experiment). The only change is the import
path: ``EXPERIMENT_ROOT`` is now this repository's own root, so the in-repo
suite is self-contained. The external copy is deliberately left untouched.

Run from the repository that holds ``tests/`` and ``src/``:
``python -m pytest tests/ -q`` (in the working repository that is
``experiments/sm-migration``; the public export ships the same layout).

Why these exist
---------------
``e1.index`` produces numbers that go into a manuscript, and two of its paths had
no caller at all when it was written:

* the ``(T, NS, N)`` time-series shape, which the V1/V2 analysis will use for every
  divergence map, was exercised by nothing;
* ``print_floor`` and ``tabulation_term_from_head`` set the threshold below which a
  V1-V2 difference is declared meaningless, so a broadcasting bug there would not
  crash -- it would quietly move the line between "signal" and "noise".

The central test is :func:`test_time_series_equals_per_slice`: it asserts the
batched path returns exactly what looping over single time slices returns, which
is the property the analysis silently assumes.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

EXPERIMENT_ROOT = Path(__file__).resolve().parents[1]  # sm-migration root
sys.path.insert(0, str(EXPERIMENT_ROOT / "src"))

from e1 import config as e1config, grid as e1grid, index  # noqa: E402

S0_CONFIG = EXPERIMENT_ROOT / "config" / "e1_s0.yaml"

#: Zd(z,0) implied by the E1 site data: sum_i C0*_i/C_b,i - 4 in the sludge,
#: sum_i 1 - 4 = 1 in the soil. Hand-checkable from tab:e1-aqic's inputs.
REFERENCE_SLUDGE = 6.071752136752137
REFERENCE_SOIL = 1.0


@pytest.fixture(scope="module")
def cfg():
    return e1config.load_config(S0_CONFIG)


@pytest.fixture(scope="module")
def grid(cfg):
    return e1grid.build_grid(cfg)


# ---------------------------------------------------------------- shapes ----

def test_zd_single_time_shape(cfg, grid):
    z = index.zd(cfg, grid.conc_aq_mg_per_L, grid.theta_ic, grid.mat)
    assert z.shape == (grid.n_nodes,)


def test_time_series_equals_per_slice(cfg, grid):
    """The (T, NS, N) path must agree exactly with looping over (NS, N) slices.

    This is the property the analysis assumes when it evaluates a whole run at
    once. Exact equality, not a tolerance: it is the same arithmetic in a
    different loop order, and numpy broadcasting does not reassociate it.
    """
    rng = np.random.default_rng(20260805)
    n, ns, times = grid.n_nodes, cfg.n_solutes, 4
    conc = np.abs(rng.normal(1.0, 0.3, size=(times, ns, n)))
    theta = np.clip(rng.normal(0.5, 0.05, size=(times, n)), 0.05, 0.85)

    batched = index.zd(cfg, conc, theta, grid.mat)
    assert batched.shape == (times, n)
    for k in range(times):
        sliced = index.zd(cfg, conc[k], theta[k], grid.mat)
        assert np.array_equal(batched[k], sliced), f"time slice {k} disagrees"


def test_print_floor_time_series_equals_per_slice(cfg, grid):
    rng = np.random.default_rng(11)
    n, ns, times = grid.n_nodes, cfg.n_solutes, 3
    conc = np.abs(rng.normal(1.0, 0.3, size=(times, ns, n)))
    theta = np.full((times, n), 0.43)

    batched = index.print_floor(cfg, conc, theta, grid.mat)
    assert batched.shape == (times, n)
    for k in range(times):
        assert np.array_equal(batched[k],
                              index.print_floor(cfg, conc[k], theta[k], grid.mat))


def test_tabulation_term_time_series_equals_per_slice(cfg, grid):
    rng = np.random.default_rng(12)
    n, ns, times = grid.n_nodes, cfg.n_solutes, 3
    conc = np.abs(rng.normal(1.0, 0.3, size=(times, ns, n)))
    h = np.tile(grid.h_m, (times, 1))
    theta = np.tile(grid.theta_ic, (times, 1)) + 1.0e-3

    batched = index.tabulation_term_from_head(cfg, conc, theta, h, grid.mat)
    assert batched.shape == (times, n)
    for k in range(times):
        assert np.array_equal(
            batched[k],
            index.tabulation_term_from_head(cfg, conc[k], theta[k], h[k], grid.mat))


# ------------------------------------------------------------- behaviour ----

def test_ic_sits_on_pristine_reference(cfg, grid):
    """The internal-consistency invariant, on its own theta basis."""
    zd0 = index.zd_at_ic(cfg, grid)
    ref = index.zd_reference(cfg, grid.mat)
    assert np.max(np.abs(zd0 - ref)) < 1.0e-9


def test_reference_values_match_site_data(cfg, grid):
    ref = index.zd_reference(cfg, grid.mat)
    sludge = grid.z_m <= 0.5
    assert np.allclose(ref[sludge], REFERENCE_SLUDGE, rtol=0, atol=1e-12)
    assert np.allclose(ref[~sludge], REFERENCE_SOIL, rtol=0, atol=1e-12)


def test_legacy_mode_misses_the_physical_reference(cfg, grid):
    """Defect D19 must be detectable, not merely documented.

    config/e1_s0.yaml back-converts at theta_s; evaluated at the physical
    theta(h(z,0)) the profile is off its own pristine reference by ~9% in dry
    sand. If this test ever passes trivially, the defect has been silently
    "fixed" by something other than the IC mode, and the D19 detector is dead.
    """
    assert cfg.ic_theta_basis == "theta_s", "fixture config is no longer legacy"
    zd_phys = index.zd_at_physical_ic(cfg, grid)
    ref = index.zd_reference(cfg, grid.mat)
    worst = float(np.max(np.abs(zd_phys - ref)))
    assert worst > 0.05, f"D19 offset unexpectedly small ({worst:.3e})"
    assert grid.z_m[int(np.argmax(np.abs(zd_phys - ref)))] == pytest.approx(0.78)


def test_half_ulp_matches_e12_4_rounding():
    """The floor model must bound actual Fortran e12.4 rounding, not approximate it."""
    rng = np.random.default_rng(5)
    values = 10.0 ** rng.uniform(-6, 2, size=5000)
    # Emulate 0.ddddE+xx: round the mantissa to 4 significant digits.
    exponent = np.floor(np.log10(values)) + 1
    mantissa = np.round(values / 10.0 ** exponent, 4)
    printed = mantissa * 10.0 ** exponent
    assert np.all(np.abs(printed - values) <= index.half_ulp_e_format(values) * (1 + 1e-12))


def test_half_ulp_zero_is_zero():
    assert index.half_ulp_e_format(np.array([0.0]))[0] == 0.0


def test_unknown_material_index_raises(cfg, grid):
    """A Mat column that does not match the config must fail loudly.

    Silently filling those nodes would produce 1000*theta/0 = inf in the bracket,
    or -- before the fix -- whatever was in uninitialised memory.
    """
    bad = grid.mat.copy()
    bad[0] = 99
    with pytest.raises(ValueError, match="not configured"):
        index.zd(cfg, grid.conc_aq_mg_per_L, grid.theta_ic, bad)
    with pytest.raises(ValueError, match="not configured"):
        index.tabulation_term_from_head(
            cfg, grid.conc_aq_mg_per_L, grid.theta_ic, grid.h_m, bad)


def test_zero_based_material_index_is_caught(cfg, grid):
    with pytest.raises(ValueError, match="1-based"):
        index.zd(cfg, grid.conc_aq_mg_per_L, grid.theta_ic, grid.mat - 1)


def test_drop_sorb_columns_removes_only_sorb():
    pd = pytest.importorskip("pandas")
    df = pd.DataFrame({"time": [0.0], "theta": [0.4],
                       "conc_Cr": [1.0], "sorb_Cr": [1e-38], "sorb_Pb": [5e6]})
    out = index.drop_sorb_columns(df)
    assert list(out.columns) == ["time", "theta", "conc_Cr"]


def test_transposed_conc_is_rejected_not_silently_wrong(cfg, grid):
    """A (N, NS) array must raise, not broadcast into a plausible wrong answer."""
    with pytest.raises((ValueError, IndexError)):
        index.zd(cfg, grid.conc_aq_mg_per_L.T, grid.theta_ic, grid.mat)
