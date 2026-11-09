"""Which (sludge, peat) geometries the frozen E1 grid admits -- and the projection.

PROVENANCE AND WHY
==================
Phase P1a measured that a peat/sand material breakpoint beyond 1.0 m makes the
gating check ``checks.check_profile_dat_geometry`` fail its
``material_breakpoint_z`` row (roughly one (sludge, peat) point in three of the
approved box). Phase P1b1 was asked to determine EXACTLY which region is
admissible, why, and to implement the projection the point design needs. The
rule lives here -- one definition, imported by the point design, the
admissibility analysis and the tests -- rather than being re-derived in each.

THE CHECK THAT FAILS, AND WHY
=============================
``check_profile_dat_geometry`` reads the breakpoint row as
``row_idx = round(z_boundary / dz_fine)`` and its own comment says that is the
0-based index "z<1.0 region". The grid is two blocks
(``grid.build_grid``): fine nodes on an exact 0.005 m lattice up to the frozen
1.0 m switch, then ``linspace(1.0, domain_length_m, n_coarse + 1)`` with
``n_coarse = round((domain_length - 1.0)/0.01)``. With the domain length on the
0.01 m lattice the coarse nodes are exactly ``1.0 + k*0.01``. So for a
breakpoint ``z_b > 1.0`` on that lattice, ``round(z_b/0.005) = 200 + 2k`` is a
COARSE node index that the check reads as if it were a global row index, i.e.
it inspects the node at ``2*z_b - 1.0`` -- always inside the sand -- and fails.
Measured 2026-10-02 (P1b1, ``scripts/ens_geometry_admissibility.py``):
``z_b = 1.200 m`` (exactly representable; PROFILE.DAT row 221 carries Mat=2,
peat) fails with "Mat=3 (expected 2, material peat)" because the check read
the node at 1.400 m. For ``z_b <= 1.0`` the formula is exact and the check is
correct. **That misfire beyond 1.0 m is recorded as defect candidate P1b1-D1,
not fixed and not worked around**: this module implements the constraint as
MEASURED (the gating check refuses those geometries), and the design documents
the over-strictness separately.

THE ADMISSIBLE SET (the rule this module implements)
====================================================
With ``s`` the sludge thickness, ``p`` the peat thickness, both on the 0.005 m
lattice (the generator snaps them there first), and the frozen observation
offsets ``O = (0.025, 0.075, 0.125, 0.225) m`` below the sludge/soil interface:

1. ``s in [0.2, 1.0]``, ``p in [0.1, 0.4]`` -- the approved envelope ranges.
2. ``s + p <= 1.0`` -- otherwise the peat/sand breakpoint is in the coarse
   region and the gating check fails (the defect candidate above; the
   constraint is implemented as measured).
3. PARITY, only when an observation depth actually falls beyond 1.0 m (i.e.
   ``s > 1.0 - 0.225 = 0.775``): such a depth must land on a coarse node,
   ``s + o = 1.0 + k*0.01``, and every offset in ``O`` is an odd multiple of
   0.005 m, so this holds iff ``s`` is an ODD multiple of 0.005 m. Depths
   below 1.0 m land on the fine lattice automatically.
4. The domain length ``L = snap(s + water_table, 0.01)`` must satisfy
   ``L >= 1.0`` (the fine block must fit) and the effective water-table depth
   ``L - s`` must stay inside the approved 0.7 .. 1.3 m. The generator always
   re-derives ``L`` from ``s``, so a projection that moves ``s`` must move the
   domain length with it.

EXCLUDED FRACTION OF THE BOX
============================
Rule 2 alone excludes 5/16 = 0.3125 of the continuous (s, p) box by area --
the triangle above ``s = 0.6``, truncated by the peat cap ``p <= 0.4`` (0.075
of ``0.8 x 0.3 = 0.24``); on the 0.005 m lattice it excludes 3050 of 9821
points = 31.056 %. Rule 3 additionally excludes 169 lattice points (1.721 %) --
those with ``s > 0.775`` even and ``s + p <= 1.0`` -- for a total of
3219 of 9821 = 32.777 %. The counts here match
``runs/ENS/analysis/geometry_admissibility.json``, which
``scripts/ens_geometry_admissibility.py`` recomputes; when the two disagree,
the script's output wins. (This docstring said 1/3 and 3240/9821 until
2026-10-03: the closed form had forgotten the peat cap, the lattice count was
stale.)

WHAT IS NOT DONE HERE
=====================
No engine run, no config written, no check edited. ``checks.py`` is untouched
by design: the constraint is a property of the frozen grid and of the check as
it stands, and weakening the check is a P2 decision with its own review.
"""

from __future__ import annotations

import typing as t

#: Lattice the generator snaps the two organic thicknesses to (= grid dz_fine).
FINE_LATTICE_M = 0.005

#: Lattice the generator snaps the domain length to (= grid dz_coarse).
DOMAIN_LATTICE_M = 0.01

#: Frozen fine-to-coarse switch depth [m] (envelope frozen item
#: ``grid_fine_to_coarse_depth_m``; asserted equal in tests/test_admissibility.py).
FINE_TO_COARSE_M = 1.0

#: Frozen observation offsets below the sludge/soil interface [m] (envelope
#: frozen item ``obs_depths_below_interface_m``; asserted equal in the tests).
OBS_OFFSETS_M = (0.025, 0.075, 0.125, 0.225)

#: Approved ranges of the two thicknesses [m] (envelope entries
#: ``sludge_thickness_m`` / ``peat_thickness_m``; asserted equal in the tests).
SLUDGE_RANGE_M = (0.2, 1.0)
PEAT_RANGE_M = (0.1, 0.4)

#: Approved effective water-table depth range [m] (envelope entry
#: ``water_table_depth_m``; the transform L = s + water_table is applied by the
#: generator, so this is a range on ``L - s``).
WATER_TABLE_RANGE_M = (0.7, 1.3)

_TOL = 1.0e-9


class NotProjectable(ValueError):
    """A geometry whose admissible projection does not exist, with a reason."""


def snap(x: float, step: float) -> float:
    """Nearest lattice multiple, cleaned of binary dust.

    The same expression the generator uses (``ens_make_configs._snap``); kept
    in step with it by ``tests/test_admissibility.py``.
    """
    return round(round(float(x) / step) * step, 9)


def is_on_lattice(x: float, step: float = FINE_LATTICE_M) -> bool:
    """Whether ``x`` is a multiple of ``step`` within 1e-9."""
    if step <= 0.0:
        raise ValueError(f"step must be positive, got {step!r}")
    r = float(x) / float(step)
    return abs(r - round(r)) < 1.0e-7


def parity_required(sludge_m: float,
                    offsets: t.Sequence[float] = OBS_OFFSETS_M,
                    fine_to_coarse_m: float = FINE_TO_COARSE_M) -> bool:
    """True when some observation depth falls beyond the fine block.

    Only then does the coarse lattice constrain the sludge thickness (rule 3).
    An empty ``offsets`` -- or all of them above the switch and inside the
    fine block -- makes the parity vacuous.
    """
    return any(sludge_m + float(o) > float(fine_to_coarse_m) + _TOL
               for o in offsets)


def admissible(sludge_m: float, peat_m: float,
               *, offsets: t.Sequence[float] = OBS_OFFSETS_M,
               fine_to_coarse_m: float = FINE_TO_COARSE_M,
               lattice: float = FINE_LATTICE_M,
               ) -> t.Tuple[bool, str]:
    """Whether the snapped (sludge, peat) pair is admissible, with the reason.

    Parameters
    ----------
    sludge_m, peat_m : float
        Thicknesses [m]; they are expected on the ``lattice`` (the caller
        snaps first), and a value off the lattice is itself a refusal.
    offsets : sequence of float, default OBS_OFFSETS_M
        Frozen observation offsets below the interface [m].
    fine_to_coarse_m : float, default FINE_TO_COARSE_M
        Fine/coarse switch depth [m].
    lattice : float, default FINE_LATTICE_M
        Thickness lattice [m].

    Returns
    -------
    (ok, reason) : (bool, str)
        ``ok`` False with a non-empty reason, or True with ``""``.
    """
    s, p = float(sludge_m), float(peat_m)
    lo_s, hi_s = SLUDGE_RANGE_M
    lo_p, hi_p = PEAT_RANGE_M
    if not (is_on_lattice(s, lattice) and is_on_lattice(p, lattice)):
        return False, (f"thicknesses {s!r}/{p!r} are not on the {lattice} m "
                       "lattice the frozen grid represents exactly")
    if not (lo_s - _TOL <= s <= hi_s + _TOL):
        return False, f"sludge thickness {s} m is outside [{lo_s}, {hi_s}] m"
    if not (lo_p - _TOL <= p <= hi_p + _TOL):
        return False, f"peat thickness {p} m is outside [{lo_p}, {hi_p}] m"
    if s + p > fine_to_coarse_m + _TOL:
        return False, (
            f"sludge + peat = {s + p:.3f} m exceeds the {fine_to_coarse_m:g} m "
            "fine/coarse switch: the peat/sand breakpoint would sit in the "
            "coarse region, where checks.check_profile_dat_geometry reads the "
            "breakpoint row as round(z/dz_fine) and fails a gated check "
            "(defect candidate P1b1-D1: the check also rejects breakpoints "
            "that ARE exactly representable there)")
    if parity_required(s, offsets, fine_to_coarse_m):
        odd = is_on_lattice(s, lattice) and round(s / lattice) % 2 == 1
        if not odd:
            depth = s + max(offsets)
            return False, (
                f"observation depth {depth:.3f} m (= sludge {s:.3f} + offset "
                f"{max(offsets):.3f}) falls beyond the {fine_to_coarse_m:g} m "
                f"fine/coarse switch, where nodes sit at 1.0 + k*0.01 m; it "
                "is a node only when the sludge thickness is an ODD multiple "
                "of 0.005 m")
    return True, ""


def project(sludge_m: float, peat_m: float, water_table_m: float,
            *, offsets: t.Sequence[float] = OBS_OFFSETS_M,
            fine_to_coarse_m: float = FINE_TO_COARSE_M,
            lattice: float = FINE_LATTICE_M,
            domain_lattice: float = DOMAIN_LATTICE_M,
            sludge_range: t.Tuple[float, float] = SLUDGE_RANGE_M,
            peat_range: t.Tuple[float, float] = PEAT_RANGE_M,
            wt_range: t.Tuple[float, float] = WATER_TABLE_RANGE_M,
            ) -> dict:
    """Project a sampled geometry onto the admissible set, or refuse by name.

    The projection is deterministic and moves as little as the rule allows:

    1. snap ``sludge`` and ``peat`` to the 0.005 m lattice;
    2. if ``sludge + peat > 1.0``: when ``sludge <= 0.9`` reduce the PEAT
       thickness to ``1.0 - sludge`` (the only coordinate that can move, since
       the admissible peat interval is ``[0.1, min(0.4, 1.0 - sludge)]``);
       otherwise reduce the SLUDGE thickness to ``1.0 - peat``. One coordinate
       moves, by exactly the violation;
    3. if an observation depth now falls beyond 1.0 m and the sludge thickness
       is an even multiple of 0.005 m, move the sludge thickness 5 mm toward
       the surface (the peat room only grows; the parity flips);
    4. domain: ``L = snap(sludge + water_table, 0.01)``, then correct ``L`` by
       whole 0.01 m steps until ``L - sludge`` is inside the water-table range
       and ``L >= fine_to_coarse``.

    Parameters
    ----------
    sludge_m, peat_m, water_table_m : float
        Sampled values [m]. ``water_table_m`` is the sampled water-table depth
        (before the transform ``L = sludge + water_table``).
    offsets, fine_to_coarse_m, lattice : see :func:`admissible`.
    domain_lattice, sludge_range, peat_range, wt_range : see module constants.

    Returns
    -------
    dict
        ``sludge_m``, ``peat_m``, ``water_table_m``, ``domain_length_m`` (the
        realised values the generator must reproduce) and ``moves``: a list of
        human-readable one-line records, empty when nothing moved.

    Raises
    ------
    NotProjectable
        If even the projection cannot satisfy the rule -- impossible for inputs
        inside the approved ranges, so reaching it means the caller passed
        something else, and it must be named rather than clamped.
    """
    moves: t.List[str] = []
    s = snap(sludge_m, lattice)
    p = snap(peat_m, lattice)
    if not (sludge_range[0] - _TOL <= s <= sludge_range[1] + _TOL):
        raise NotProjectable(
            f"snapped sludge thickness {s} m is outside the approved range "
            f"{sludge_range}; the projection is defined only for sampled "
            "points inside the box")
    if not (peat_range[0] - _TOL <= p <= peat_range[1] + _TOL):
        raise NotProjectable(
            f"snapped peat thickness {p} m is outside the approved range "
            f"{peat_range}; the projection is defined only for sampled points "
            "inside the box")
    if abs(sludge_m - s) > _TOL:
        moves.append(f"sludge {sludge_m:.6g} -> {s:.6g} m (0.005 m lattice)")
    if abs(p - peat_m) > _TOL:
        moves.append(f"peat {peat_m:.6g} -> {p:.6g} m (0.005 m lattice)")

    # 2. the fine/coarse breakpoint constraint
    if s + p > fine_to_coarse_m + _TOL:
        if 1.0 - s >= peat_range[0] - _TOL:
            p_new = snap(fine_to_coarse_m - s, lattice)
            moves.append(
                f"peat {p:.6g} -> {p_new:.6g} m (sludge + peat = {s + p:.3f} m "
                f"> {fine_to_coarse_m:g} m; the peat/sand breakpoint must stay "
                "in the fine region)")
            p = p_new
        else:
            s_new = snap(fine_to_coarse_m - p, lattice)
            moves.append(
                f"sludge {s:.6g} -> {s_new:.6g} m (sludge + peat = {s + p:.3f} "
                f"m > {fine_to_coarse_m:g} m and the peat thickness has no "
                "room left; the sludge is reduced instead)")
            s = s_new

    # 3. the observation-depth parity beyond 1.0 m
    if parity_required(s, offsets, fine_to_coarse_m):
        odd = round(s / lattice) % 2 == 1
        if not odd:
            s_new = snap(s - lattice, lattice)
            moves.append(
                f"sludge {s:.6g} -> {s_new:.6g} m (parity: an observation "
                f"depth beyond {fine_to_coarse_m:g} m needs an odd multiple of "
                "the 0.005 m lattice; moved 5 mm toward the surface)")
            s = s_new
    if not (sludge_range[0] - _TOL <= s <= sludge_range[1] + _TOL
            and peat_range[0] - _TOL <= p <= peat_range[1] + _TOL
            and s + p <= fine_to_coarse_m + _TOL):
        raise NotProjectable(
            f"after projection sludge={s} peat={p} violates the box or the "
            f"{fine_to_coarse_m:g} m breakpoint rule; inputs "
            f"({sludge_m}, {peat_m}) are outside what this rule can repair")

    # 4. the domain (water table) correction
    l_dom = snap(s + water_table_m, domain_lattice)
    l_dom_initial = l_dom
    lo, hi = wt_range
    for _ in range(1000):
        wt = l_dom - s
        if l_dom < fine_to_coarse_m - _TOL:            # the fine block must fit
            l_dom = snap(l_dom + domain_lattice, domain_lattice)
        elif wt < lo - _TOL:                           # water table too shallow
            l_dom = snap(l_dom + domain_lattice, domain_lattice)
        elif wt > hi + _TOL:                           # water table too deep
            l_dom = snap(l_dom - domain_lattice, domain_lattice)
        else:
            break
    else:
        raise NotProjectable(
            f"domain-length correction did not converge for sludge={s}, "
            f"water_table={water_table_m}")
    wt = l_dom - s
    if l_dom < fine_to_coarse_m - _TOL or not (lo - _TOL <= wt <= hi + _TOL):
        raise NotProjectable(
            f"no admissible domain length: L={l_dom} m gives an effective "
            f"water-table depth {wt:.6g} m, outside [{lo}, {hi}] or below the "
            f"{fine_to_coarse_m:g} m fine block")
    if abs(l_dom - l_dom_initial) > _TOL:
        moves.append(
            f"domain length {l_dom_initial:.6g} -> "
            f"{l_dom:.6g} m (effective water-table depth {wt:.6g} m; the "
            f"admissible range is [{lo}, {hi}] m and L >= "
            f"{fine_to_coarse_m:g} m)")
    ok, reason = admissible(s, p, offsets=offsets,
                            fine_to_coarse_m=fine_to_coarse_m, lattice=lattice)
    if not ok:
        raise NotProjectable(
            f"internal inconsistency: projection returned ({s}, {p}) which the "
            f"rule still refuses: {reason}")
    return dict(sludge_m=s, peat_m=p, water_table_m=wt, domain_length_m=l_dom,
                moves=moves)
