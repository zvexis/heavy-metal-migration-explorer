"""P2 point design: the three ensemble tiers, their frozen seeds, and the
certificate-boundary selector.

SCOPE
=====
Phase P2 populates the ensemble the interpolation tool is built from. Over the
18-axis subspace fixed in ``runs/ENS_P1_design_20261002.md`` section 3 it fixes
three point sets -- Tier 1 (160 space-filling Sobol points, the interpolation
basis), Tier 2 (64 certificate-boundary-targeted points) and Tier 3 (32
held-out random points) -- and nothing else. No engine runs, no config writing:
the driver ``scripts/ens_make_points_p2.py`` writes files; this module computes
points, projections and selections, and every function here is importable in
isolation so the design can be tested without touching the artefact tree.

THE SEEDS ARE CONSTANTS, NOT OPTIONS
====================================
``e1.envelope.SEED`` (20261002) is the P1 sequence's scramble seed, and the P1
pilot's 16 points ARE its first 16 rows -- the P2 tiers therefore use three
further fixed seeds so that no tier can silently duplicate another one's rows:

    Tier 1   T1_SEED = 202610021   (Sobol, scrambled; space-filling)
    Tier 2   T2_SEED = 202610022   (Sobol, scrambled; the boundary pool)
    Tier 3   T3_SEED = 202610023   (IID uniform in the unit cube)

``tests/test_p2_point_design.py`` asserts the three differ from each other and
from ``e1.envelope.SEED``. As with the P1 seed, the reason they are module
constants is that a seed which can be varied quietly turns a design into a
tunable number.

WHAT IS COMPUTED, AND THROUGH WHICH DEFINITIONS
===============================================
* :func:`project_thicknesses` is the VECTORISED form of the thickness part
  (steps 1-3) of :func:`e1.admissibility.project`; :func:`project_point` is the
  scalar full form and returns the same realised geometry the generator will
  reproduce. The two are held in step by an enumeration test over the whole
  9821-point (sludge, peat) lattice, and :func:`project_point` re-asserts the
  vectorised thickness result against ``admissibility.project``'s own.
* :func:`banded_margins` computes each metal's margin through
  ``e1.envelope.certificate`` ITSELF -- the closed form the P1 screen and the
  published claim use -- at the published worst-case band
  (``B_WORST_M`` = 0.8 m). The Tier-2 pool margins are therefore the
  certificate's own quantity, not a re-derivation of it.
* :func:`select_boundary_points` is the Tier-2 selector: arrays in, indices
  out, no file access, deterministic.

THE TIER-2 SELECTION RULE, FROZEN HERE
======================================
Inputs: a pool of ``n_pool`` subspace points (default ``T2_POOL_N`` = 262144
= 2**18 drawn with the P2 sampler's own power-of-two chunking), their geometry
projected by the admissibility rule, and the banded margin per metal computed
at the PROJECTED geometry -- the geometry the engine will actually run, so the
boundary is the projected box's boundary (P1 design record section 2.3).

1. FOCUS METAL. Each pool point is assigned the metal with the smallest
   absolute margin (ties resolved by the fixed metal order in
   :data:`e1.envelope.METALS`).
2. CANDIDATES. A point is a candidate for its focus metal iff its smallest
   absolute margin is at most ``tau_m`` (default ``T2_TAU_M`` = 1.0 m). Points
   farther than that from every metal's boundary are not boundary runs and are
   never selected.
3. SPREAD ACROSS METALS. Slots are filled in ROUNDS over the five metals in
   fixed order; each round every metal with an unused candidate contributes
   one point, until ``n_select`` slots are filled. A metal whose candidate
   list runs out (Pb, whose certificate is certified over 99.9 % of the box)
   drops out of the later rounds and the remaining slots go to the others. The
   achieved per-metal counts are therefore "as balanced as the pool allows
   under the threshold", not a fixed quota.
4. SPREAD ACROSS THE DYNAMICS AXES. Within a metal, its FIRST pick is the
   candidate with the smallest absolute margin -- the pool-best boundary point
   for that metal, so the boundary proximity of the selection is maximal at the
   start. Every later pick maximises the minimum Euclidean distance, in
   NORMALISED dynamics coordinates (each of the six non-certificate axes scaled
   to [0, 1] by its envelope range), to ALL points already selected across all
   metals: a greedy max-min (farthest-point) rule, so the 64 boundary runs do
   not collapse onto one corner of the dynamics box. Ties break by
   (absolute margin, pool index).

The rule REFUSES by name when fewer than ``n_select`` candidates exist under
the threshold: a silently widened threshold would turn "near the boundary"
into "whatever was available", which is the failure mode the threshold exists
to prevent.

WHAT THIS MODULE DELIBERATELY DOES NOT DO
=========================================
No file is written and no engine is invoked; no writer, loader or check is
imported. The Tier-2 "held-out" marking and every metadata record are the
driver's job. The threshold ``T2_TAU_M`` is a design decision, not a
derivation, and is recorded with the achieved margin distribution so it can be
judged against it.
"""

from __future__ import annotations

import typing as t

import numpy as np

from . import admissibility as A
from .envelope import (
    B_WORST_M,
    METALS,
    Envelope,
    _unit_to_value,
    certificate,
)

#: The P1 sequence's scramble seed (``e1.envelope.SEED``), restated here so the
#: distinctness assertion has both numbers in one place.
P1_SEQUENCE_SEED = 20261002

#: Tier 1: scrambled-Sobol seed of the 160-point space-filling basis.
T1_SEED = 202610021

#: Tier 2: scramble seed of the boundary pool (the selector is deterministic).
T2_SEED = 202610022

#: Tier 3: seed of the 32 held-out points.
T3_SEED = 202610023

#: Default tier sizes, as fixed by the phase-P2 brief.
T1_N = 160
T2_N = 64
T3_N = 32

#: Tier-2 pool size: 2**18 points, the sampler's own power-of-two chunking
#: (the Sobol balance property); 31 % above the brief's 200 000 minimum.
T2_POOL_N = 262144

#: Tier-2 boundary threshold [m of water]: a point is a candidate only if some
#: metal's banded margin is at most this in absolute value. See the module
#: docstring; recorded as a DESIGN DECISION with the achieved distribution.
T2_TAU_M = 1.0

#: The band the certificate is quoted at (published worst case, 0.8 m).
T2_BAND_M = B_WORST_M

#: The reason string each Tier-3 point carries. Excluded from the tool's
#: interpolation basis; used only to measure the tool's error.
HELD_OUT_REASON = (
    "held out: excluded from the tool's interpolation basis; used only to "
    "measure the tool's error"
)

#: One-line rule texts, stated once, carried into the point index and the
#: point-set report so each tier's construction is recorded where it is used.
T1_RULE = (
    "scrambled Sobol over the 18-axis subspace (e1.envelope.sample_points, "
    f"seed {T1_SEED}), geometry projected by e1.admissibility.project; "
    "space-filling interpolation-basis points")
T2_RULE = (
    f"certificate-boundary targeting: pool of {T2_POOL_N} subspace points "
    f"(seed {T2_SEED}), geometry projected by the admissibility rule, banded "
    f"margin per metal at the projected geometry (band {T2_BAND_M:g} m); "
    "focus metal = smallest |margin|; a candidate iff min_metal |margin| <= "
    f"{T2_TAU_M:g} m; slots filled in rounds over the five metals in fixed "
    "order; each metal's first pick is its pool-best boundary point; every "
    "later pick maximises the minimum normalised distance (each dynamics "
    "axis scaled to [0, 1] by its envelope range) to all points already "
    "selected, ties by (absolute margin, pool index); a metal that runs out "
    "of candidates drops out and the remaining slots stay round-robin "
    "balanced")
T3_RULE = (
    "IID uniform draws in the unit cube, mapped through each entry's own "
    f"scale (e1.point_design.uniform_points, seed {T3_SEED}); excluded from "
    "the interpolation basis")

_TOL = 1.0e-9


# ---------------------------------------------------------------------------
# Sampling
# ---------------------------------------------------------------------------

def uniform_points(envelope: Envelope, n: int, seed: int,
                   ids: t.Optional[t.Sequence[str]] = None
                   ) -> t.Dict[str, np.ndarray]:
    """IID uniform draws over the subspace, mapped through each entry's scale.

    One ``numpy`` generator seeded with ``seed`` draws an ``(n, n_axes)``
    matrix of unit-cube values; each column is mapped to its entry's value by
    the ENVELOPE's own mapping (:func:`e1.envelope._unit_to_value`, imported,
    not re-implemented), so ``"log"`` entries come out log-uniform and
    ``"discrete"`` entries come out as integer codes into ``entry["range"]``
    exactly as :func:`e1.envelope.sample_points` would map them.

    Parameters
    ----------
    envelope : Envelope
        Parsed envelope.
    n : int
        Number of points.
    seed : int
        Generator seed; the same seed reproduces the array bit for bit.
    ids : sequence of str, optional
        Entry ids to sample; default is every entry.

    Returns
    -------
    dict[str, np.ndarray]
        One array of length ``n`` per entry, in ``ids`` order.
    """
    if n <= 0:
        raise ValueError(f"uniform_points: n must be positive, got {n}")
    wanted = list(ids) if ids is not None else list(envelope.entries)
    missing = [i for i in wanted if i not in envelope.entries]
    if missing:
        raise KeyError(f"uniform_points: unknown entry id(s) {missing}")
    rng = np.random.default_rng(int(seed))
    u = rng.random((int(n), len(wanted)))
    return {eid: _unit_to_value(envelope.entries[eid], u[:, j])
            for j, eid in enumerate(wanted)}


# ---------------------------------------------------------------------------
# Geometry projection
# ---------------------------------------------------------------------------

def snap_batch(x, step: float = A.FINE_LATTICE_M):
    """Nearest lattice multiple of ``x``, elementwise, cleaned of binary dust.

    The vectorised form of :func:`e1.admissibility.snap`
    (``round(round(x/step)*step, 9)``); a test enumerates the lattice and
    requires the two to agree.
    """
    x = np.asarray(x, dtype=float)
    return np.round(np.round(x / step) * step, 9)


def project_thicknesses(
    sludge_m,
    peat_m,
    *,
    lattice: float = A.FINE_LATTICE_M,
    fine_to_coarse_m: float = A.FINE_TO_COARSE_M,
    offsets: t.Sequence[float] = A.OBS_OFFSETS_M,
    sludge_range: t.Tuple[float, float] = A.SLUDGE_RANGE_M,
    peat_range: t.Tuple[float, float] = A.PEAT_RANGE_M,
):
    """Vectorised steps 1-3 of :func:`e1.admissibility.project`.

    Snaps the two thicknesses to ``lattice``, repairs the fine/coarse
    breakpoint constraint (peat first where it has room, else sludge) and the
    observation-depth parity, in exactly the order and with exactly the
    tolerances :func:`e1.admissibility.project` uses. The domain-length
    correction (step 4) is NOT here: it moves no thickness, and the Tier-2
    pool margins depend on the thicknesses alone.

    Parameters
    ----------
    sludge_m, peat_m : float or ndarray
        Sampled thicknesses [m].

    Returns
    -------
    (s_proj, p_proj, flags) : (ndarray, ndarray, dict)
        Projected thicknesses, and boolean-array flags ``snap`` (a sampled
        value was off the lattice), ``rule2`` (the breakpoint rule fired) and
        ``parity`` (the parity rule fired).

    Raises
    ------
    ValueError
        If a sampled value lies outside the approved box, which the projection
        is not defined for (``admissibility.project`` refuses it as
        ``NotProjectable``).
    """
    s_in = np.asarray(sludge_m, dtype=float)
    p_in = np.asarray(peat_m, dtype=float)
    s = snap_batch(s_in, lattice)
    p = snap_batch(p_in, lattice)
    if (np.any(s < sludge_range[0] - _TOL) or np.any(s > sludge_range[1] + _TOL)
            or np.any(p < peat_range[0] - _TOL)
            or np.any(p > peat_range[1] + _TOL)):
        raise ValueError(
            "project_thicknesses: a snapped thickness lies outside the "
            f"approved box sludge {sludge_range}, peat {peat_range}; the "
            "projection is defined only for sampled points inside it")
    flags = {"snap": (np.abs(s - s_in) > _TOL) | (np.abs(p - p_in) > _TOL)}
    viol = (s + p) > fine_to_coarse_m + _TOL
    room = viol & (fine_to_coarse_m - s >= peat_range[0] - _TOL)
    p = np.where(room, snap_batch(fine_to_coarse_m - s, lattice), p)
    s = np.where(viol & ~room, snap_batch(fine_to_coarse_m - p, lattice), s)
    flags["rule2"] = viol
    par_req = np.zeros(s.shape, dtype=bool)
    for off in offsets:
        par_req |= (s + float(off)) > fine_to_coarse_m + _TOL
    parity = par_req & (np.abs(np.round(s / lattice) % 2) < 0.5)
    s = np.where(parity, snap_batch(s - lattice, lattice), s)
    flags["parity"] = parity
    return s, p, flags


def project_point(values: t.Mapping[str, t.Any], envelope: Envelope
                  ) -> t.Tuple[dict, dict]:
    """Project one point's geometry onto the admissible set.

    ``values`` names envelope entry ids; missing geometry axes take their
    adopted values (the same convention as the P1 point design, so an empty
    mapping projects the adopted point). The returned value dict always
    carries all three geometry axes.

    Parameters
    ----------
    values : mapping
        Envelope entry overrides for one point.
    envelope : Envelope
        Parsed envelope.

    Returns
    -------
    (projected_values, info) : (dict, dict)
        ``projected_values`` is ``values`` with the three geometry axes
        realised (the generator will reproduce them: they are on the frozen
        lattices and satisfy the water-table range). ``info`` carries
        ``sampled``, ``realised``, ``moves`` (the
        :func:`e1.admissibility.project` one-liners) and ``flags`` with the
        named booleans ``snap``, ``rule2``, ``parity``, ``water_table``.
    """
    s0 = float(values.get("sludge_thickness_m",
                          envelope.adopted("sludge_thickness_m")))
    p0 = float(values.get("peat_thickness_m",
                          envelope.adopted("peat_thickness_m")))
    wt0 = float(values.get("water_table_depth_m",
                           envelope.adopted("water_table_depth_m")))
    proj = A.project(s0, p0, wt0)          # the authoritative scalar rule
    s_vec, p_vec, flags = project_thicknesses(s0, p0)
    s, p = float(s_vec), float(p_vec)
    if (abs(s - proj["sludge_m"]) > _TOL or abs(p - proj["peat_m"]) > _TOL):
        raise AssertionError(
            "project_point: the vectorised thickness rule disagrees with "
            f"admissibility.project ({s}, {p}) vs ({proj['sludge_m']}, "
            f"{proj['peat_m']}); the two implementations have drifted")
    l_dom_init = A.snap(s + wt0, A.DOMAIN_LATTICE_M)
    out = dict(values)
    out["sludge_thickness_m"] = proj["sludge_m"]
    out["peat_thickness_m"] = proj["peat_m"]
    out["water_table_depth_m"] = proj["water_table_m"]
    info = dict(
        sampled=dict(sludge_m=s0, peat_m=p0, water_table_m=wt0),
        realised=dict(sludge_m=proj["sludge_m"], peat_m=proj["peat_m"],
                      water_table_m=proj["water_table_m"],
                      domain_length_m=proj["domain_length_m"]),
        moves=list(proj["moves"]),
        flags=dict(
            snap=bool(flags["snap"]),
            rule2=bool(flags["rule2"]),
            parity=bool(flags["parity"]),
            water_table=bool(
                abs(proj["domain_length_m"] - l_dom_init) > _TOL),
        ),
    )
    return out, info


# ---------------------------------------------------------------------------
# The analytic layer at the projected geometry
# ---------------------------------------------------------------------------

def banded_margins(point: t.Mapping[str, t.Any],
                   metals: t.Sequence[str] = METALS,
                   band_m: float = T2_BAND_M) -> t.Dict[str, np.ndarray]:
    """Per-metal banded margins through :func:`e1.envelope.certificate`.

    ``point`` must carry (scalars or arrays) the entries the certificate
    reads: the two organic thicknesses, their ``theta_s`` and ``rho_b``, the
    five ``kd_organic_*`` and ``q_pond_m_per_d``, ``t_pond_d``,
    ``q_post_m_per_d``. At the PROJECTED geometry the result is the margin the
    engine-side run will be judged against, in metres of water.

    Returns
    -------
    dict[str, np.ndarray]
        One margin per metal; 0-d arrays for a scalar point.
    """
    out = {}
    for metal in metals:
        _ok, margin = certificate(point, metal, band_m=float(band_m))
        out[metal] = np.asarray(margin, dtype=float)
    return out


def normalised(values, bounds: t.Sequence[t.Tuple[float, float]]):
    """Scale each column to [0, 1] by its (lo, hi) bounds, elementwise."""
    v = np.asarray(values, dtype=float)
    lo = np.asarray([b[0] for b in bounds], dtype=float)
    hi = np.asarray([b[1] for b in bounds], dtype=float)
    if np.any(hi <= lo):
        raise ValueError(f"normalised: bounds must satisfy hi > lo, got {bounds}")
    return (v - lo) / (hi - lo)


# ---------------------------------------------------------------------------
# The Tier-2 selector
# ---------------------------------------------------------------------------

class SelectionRefused(ValueError):
    """The Tier-2 selection cannot be made under the stated threshold."""


def select_boundary_points(
    margins: np.ndarray,
    dynamics: np.ndarray,
    dynamics_bounds: t.Sequence[t.Tuple[float, float]],
    n_select: int,
    tau_m: float,
    metals: t.Sequence[str] = METALS,
) -> dict:
    """The Tier-2 selector: see the module docstring for the frozen rule.

    Parameters
    ----------
    margins : ndarray, shape (n_pool, n_metals)
        Banded margin [m] per metal at the projected geometry.
    dynamics : ndarray, shape (n_pool, n_dynamics)
        The six non-certificate axes' values; only their ORDER of columns
        matters, and it must match ``dynamics_bounds``.
    dynamics_bounds : sequence of (lo, hi)
        Envelope ranges of the dynamics axes, used to normalise the distance.
    n_select : int
        Number of points to select.
    tau_m : float
        Boundary threshold [m]: a candidate must have
        ``min_metal |margin| <= tau_m``.
    metals : sequence of str, default METALS
        Metal order; it fixes the round-robin order and the tie-breaks.

    Returns
    -------
    dict
        ``selected`` (pool indices in selection order), ``focus_metal``,
        ``margin`` (signed, for the focus metal), ``abs_margin``,
        ``min_distance`` (to the previously selected points, in normalised
        dynamics coordinates; None for each metal's first pick),
        ``counts`` and ``candidates`` per metal, and the rule parameters.

    Raises
    ------
    SelectionRefused
        If fewer than ``n_select`` candidates exist under ``tau_m``.
    """
    margins = np.asarray(margins, dtype=float)
    if margins.ndim != 2 or margins.shape[1] != len(metals):
        raise ValueError(
            f"select_boundary_points: margins must be (n_pool, {len(metals)}), "
            f"got {margins.shape}")
    dynamics = np.asarray(dynamics, dtype=float)
    if dynamics.ndim != 2 or dynamics.shape[0] != margins.shape[0]:
        raise ValueError(
            "select_boundary_points: dynamics must be (n_pool, n_dynamics) "
            f"aligned with margins, got {dynamics.shape}")
    if n_select < 1:
        raise ValueError(f"n_select must be positive, got {n_select}")
    if not (tau_m > 0.0):
        raise ValueError(f"tau_m must be positive, got {tau_m}")

    abs_m = np.abs(margins)
    focus = abs_m.argmin(axis=1)            # first metal wins a tie
    min_abs = abs_m.min(axis=1)
    d_norm = normalised(dynamics, dynamics_bounds)

    candidates = [np.where((focus == j) & (min_abs <= tau_m))[0]
                  for j in range(len(metals))]
    n_candidates = sum(int(c.size) for c in candidates)
    if n_candidates < n_select:
        raise SelectionRefused(
            f"only {n_candidates} candidate(s) have min|margin| <= {tau_m} m; "
            f"{n_select} requested. Widen T2_TAU_M deliberately or grow the "
            "pool -- the selector does not silently relax the threshold.")
    # Per metal, candidates sorted best-boundary-first; the first pick of each
    # metal takes the first entry, later picks the greedy max-min choice.
    remaining = {j: list(c[np.lexsort((c, abs_m[c, j]) )])
                 for j, c in enumerate(candidates)}

    selected: t.List[int] = []
    picked_focus: t.List[int] = []
    picked_margin: t.List[float] = []
    picked_min_dist: t.List[t.Optional[float]] = []
    max_rounds = n_select * len(metals)     # safety; the loop exits earlier

    for _round in range(max_rounds):
        if len(selected) == n_select:
            break
        for j, _metal in enumerate(metals):
            if len(selected) == n_select:
                break
            cand = remaining[j]
            if not cand:
                continue
            if not any(f == j for f in picked_focus):
                idx = cand[0]               # pool-best boundary point
                dist = None
            else:
                cand_arr = np.asarray(cand, dtype=int)
                if selected:
                    d = np.linalg.norm(
                        d_norm[cand_arr][:, None, :] - d_norm[selected][None, :, :],
                        axis=2)
                    min_d = d.min(axis=1)
                else:                        # unreachable: first pick handled above
                    min_d = np.full(cand_arr.size, np.inf)
                order = np.lexsort((cand_arr, abs_m[cand_arr, j], -min_d))
                idx = int(cand_arr[order[0]])
                dist = float(min_d[order[0]])
            cand.remove(idx)
            selected.append(idx)
            picked_focus.append(j)
            picked_margin.append(float(margins[idx, j]))
            picked_min_dist.append(dist)

    if len(selected) != n_select:
        raise SelectionRefused(
            f"selection stopped at {len(selected)} of {n_select}; candidate "
            "accounting is inconsistent")
    counts = {metals[j]: int(np.sum(np.asarray(picked_focus) == j))
              for j in range(len(metals))}
    return dict(
        selected=np.asarray(selected, dtype=int),
        focus_metal=[metals[j] for j in picked_focus],
        margin=picked_margin,
        abs_margin=[abs(x) for x in picked_margin],
        min_distance=picked_min_dist,
        counts=counts,
        candidates={metals[j]: int(candidates[j].size)
                    for j in range(len(metals))},
        n_candidates=n_candidates,
        n_select=int(n_select),
        tau_m=float(tau_m),
        normalisation="each dynamics axis scaled to [0, 1] by its envelope range",
    )
