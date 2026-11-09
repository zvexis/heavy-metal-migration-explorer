#!/usr/bin/env python
"""Generate the 12 standalone Variant-1 / Variant-2 comparison scenario configs.

The V1/V2 comparison asks one question: what is lost when the five transported
metals of Variant 1 are replaced by the single dimensionless pseudo-solute S of
Variant 2?  S is transported with one lumped ``Kd_eff = sum_i w_i Kd_i``, so the
two variants can only agree when the five component retardations coincide.  The
matrix below spans that axis deliberately:

============ ============================================================
pair         what it is
============ ============================================================
``u0``       uniform column, zero sorption, zero driving gradient -- the
             EXACT-IDENTITY gate. Every metal has R = 1, so V1 and V2
             transport the identical field and any difference between them
             is numerics, not physics.
``e0``       production column, but every metal carries the Kd_eff of its
             own class -- the ANALYTIC-IDENTITY gate. The spread is removed
             while the geometry, hydraulics and IC split stay realistic.
``s0``       the production baseline, unchanged (maximum spread).
``s2``       low-Kd set: the front reaches the observation depths early.
``s3``       high-Kd set: the front barely moves.
``s0leg``    s0 with the LEGACY ``back_converted_theta_s`` initial
             condition -- the deliberate ledger-defect-D19 propagation
             control (V1 only; see the note under "s0leg" below).
============ ============================================================

Each pair appears twice, as ``v1`` (five metals) and ``v2`` (pseudo-solute),
giving 12 files ``config/v12/e1_v12_<pair>_<variant>.yaml``.

Method
------
Regex surgery on the verbatim text of ``config/e1_s0.yaml`` (the idiom of
``scripts/a13_make_configs.py``), never a ``yaml.safe_load`` -> ``yaml.dump``
round trip: dumping would reorder keys, drop every comment, and destroy the
provenance the base file carries.  Every substitution asserts that it matched
exactly once.  ``config/e1_s0.yaml`` is opened read-only and is never modified.

Derived quantities are RECOMPUTED here from the site tables of the base config
(never transcribed), and the two self-check tables ``r_expected`` and
``initial_conditions.aqueous_expected_mg_per_L`` are recomputed per scenario --
the base values are S0's and are wrong for every other pair.  ``R`` is written
in a deliberately different algebraic form from
``src/e1/config.py::Material.retardation`` so that a unit slip on either side
shows up as a check failure instead of cancelling.

Self-validation
---------------
After each file is written it is re-loaded with ``e1.config.load_config``, its
grid is built, the three engine inputs are written to a temporary directory and
``e1.checks.run_self_validation`` is run over them.  The ENGINE IS NEVER
INVOKED.  Any gating failure makes the script exit non-zero.

Usage
-----
    python scripts/v12_make_configs.py
    python scripts/v12_make_configs.py --force
    python scripts/v12_make_configs.py --pair u0 --variant v1 --force
"""

from __future__ import annotations

import argparse
import re
import sys
import tempfile
import textwrap
import typing as t
from dataclasses import dataclass, field
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

S0_CONFIG = PROJECT_ROOT / "config" / "e1_s0.yaml"
OUT_DIR = PROJECT_ROOT / "config" / "v12"
GENERATOR_REL = "experiments/sm-migration/scripts/v12_make_configs.py"
BASE_REL = "experiments/sm-migration/config/e1_s0.yaml"
GENERATED_ON = "2026-08-05"

#: Transported metals of Variant 1, in the fixed order used everywhere.
METALS = ["Cr", "Zn", "Ni", "Cu", "Pb"]
#: Name of the Variant 2 pseudo-solute.
PSEUDO = "S"
#: The two Kd classes ``transport.kd_L_per_kg`` has. ``config.load_config``
#: resolves a material to one of them by name (:func:`kd_class_of`); the class is
#: NEVER a YAML key of its own and is never emitted as one.
KD_CLASSES = ("sand", "organic")
#: Layer order used when rendering the per-material target tables (top to bottom).
MATERIAL_ORDER = ["sludge", "peat", "sand"]
#: Organic-matter sorption multiplier (registry A10): organic = 10x sand.
ORGANIC_MULTIPLIER = 10.0

#: Print times, truncated per scenario to ``<= tMax_d``. HYDRUS writes t=0
#: unconditionally, so 0 is never listed. MPL is not a config key: it is emitted
#: as ``len(time.print_times_d)`` by ``writers.write_selector_in``, so the count
#: cannot disagree with the list.
PRINT_TIMES = [0.25, 0.5, 1, 2, 3, 5, 8, 12, 20, 30, 45, 70, 110, 182, 260,
               365, 500, 700, 1000, 1400, 1900, 2500, 3200, 3650]

#: CROSS-CHECK constants, not inputs. Every one of these is recomputed from the
#: base config's site tables below; the values here are the ones stated
#: independently in the V1/V2 specification and in
#: ``src/e1/checks.py::check_pseudo_solute``'s docstring. Asserting agreement
#: turns a silent arithmetic slip in this generator into a loud failure.
XCHECK_SUM_K = 10.071752136752137
XCHECK_KD_EFF = {"sand": 98.21729980184914, "organic": 982.1729980184913}
XCHECK_WEIGHTS = {
    "Cr": 0.0688393959580616,
    "Zn": 0.1580963938238027,
    "Ni": 0.29538058121427874,
    "Cu": 0.2096071351287132,
    "Pb": 0.26807649387514376,
}
#: Sand hydraulics of tab:e1-hydro, copied into all three materials by pair u0.
XCHECK_SAND_HYDRO = {
    "theta_r": 0.045, "theta_s": 0.43, "alpha_1_per_m": 14.5,
    "n_vg": 2.68, "Ks_m_per_d": 7.128, "rho_b_kg_per_m3": 1500.0,
}


# =============================================================================
# Scenario matrix
# =============================================================================

@dataclass(frozen=True)
class PairSpec:
    """One column of the V1/V2 matrix (a Kd/hydraulics/timing setting).

    Attributes
    ----------
    key : str
        Short tag used in the file name and the scenario id.
    title : str
        One-line human description, for the file header.
    short : str
        A few words, for the one-paragraph ``description:`` field.
    dt_max_d : float
        ``time.dt_max_d``. Must sit at or below the eq. e1-dt bound
        ``R_min,sand * dz_fine / (q_ref/theta_s,sand)``, which
        ``checks.check_grid_peclet_and_courant`` recomputes; the bound moves with
        the pair's Kd, hence a per-pair value.
    t_max_d : float
        ``time.tMax_d``; ``boundary_conditions.tPulse_d`` is set equal to it.
    kd_sand : dict or None
        Sand-class Kd per metal [L/kg]. ``None`` means "derive": ``u0`` uses all
        zeros, ``e0`` uses the base Kd_eff, ``s0``/``s0leg`` use the base table.
    kd_organic_from_sand : bool
        Whether the organic class is ``ORGANIC_MULTIPLIER`` x sand (s2, s3) or
        taken from the base config / derived (u0, e0, s0, s0leg).
    uniform_hydraulics : bool
        u0 only: give all three materials sand's hydraulic parameters.
    full_connection : bool
        u0 only: raise ``bottom_flow.h_m`` to the fully-connected limit
        ``domain_length_m + h_pond_m``, i.e. zero driving gradient.
    ic_mode_v1 : str
        ``initial_conditions.solute_ic_mode`` for the V1 member. V2 members are
        always ``direct_field_value`` (Variant 2 performs no back-conversion, so
        the theta basis does not exist there).
    """

    key: str
    title: str
    short: str
    dt_max_d: float
    t_max_d: float
    kd_sand: t.Optional[t.Dict[str, float]] = None
    kd_organic_from_sand: bool = False
    uniform_hydraulics: bool = False
    full_connection: bool = False
    ic_mode_v1: str = "back_converted_theta_ic"
    kd_note: str = ""
    rationale: t.List[str] = field(default_factory=list)
    #: u0nf only: shrink the imposed surface flux to a negligible value so the
    #: column is genuinely static. Not exactly zero, because
    #: checks.check_grid_peclet_and_courant divides by
    #: v_sand = prec_ponded_m_per_d / theta_s to form the eq. e1-dt bound, and a
    #: zero would raise ZeroDivisionError inside a shared, well-tested function.
    #: 1e-9 m/d moves 3.65e-7 m of water in 365 days.
    prec_m_per_d: t.Optional[float] = None


PAIRS: t.Dict[str, PairSpec] = {
    "u0": PairSpec(
        key="u0",
        title="uniform column, zero sorption, zero driving gradient "
              "(EXACT-IDENTITY gate)",
        short="uniform column, zero sorption, zero driving gradient",
        dt_max_d=0.0033,
        t_max_d=365.0,
        kd_sand=None,               # all zeros, built in kd_tables_for()
        uniform_hydraulics=True,
        full_connection=True,
        kd_note="u0: Kd = 0 for every metal in BOTH classes -- no sorption, so "
                "R = 1 everywhere and every solute travels with the water.",
        rationale=[
            "Every element of this pair is load-bearing for the identity; an",
            "omission would destroy it silently rather than loudly:",
            "  * all three materials carry sand's hydraulic parameters, so",
            "    theta_s, rho_b and the retention curve are the same everywhere;",
            "  * bottom_flow.h_m is raised to the fully-connected limit",
            "    domain_length_m + h_pond_m, so the total head is uniform and the",
            "    driving gradient is exactly zero. The static profile is then an",
            "    ANALYTIC solution of the boundary-value problem: q == 0 and",
            "    theta == theta_s == 0.43 at every node for all t. (That is a",
            "    statement about the continuous problem. How closely the discrete",
            "    solver holds it is one of the things this run measures; the",
            "    generator only verifies the t=0 profile, where h >= h_pond > 0",
            "    and theta == theta_s exactly at all 251 nodes.)",
            "  * every Kd is 0.0, so R = 1 for every solute in every material and",
            "    the five V1 metals and the single V2 field obey the identical",
            "    transport equation.",
            "Geometry, material NAMES and the mesh are unchanged, so the [I2]",
            "sludge/background initial-condition split and the whole writer path",
            "are still exercised: this is a full-machinery run whose answer is",
            "known analytically, not a reduced test case.",
            "dt_max is NOT relaxed. With Kd = 0 the eq. e1-dt bound falls to",
            "R_min*dz_fine/(q_ref/theta_s,sand) = 1*0.005/(0.65/0.43) = 0.0033079 d,",
            "so dt_max_d = 0.0033 d sits just under it (checks.py recomputes this).",
        ],
    ),
    "u0nf": PairSpec(
        key="u0nf",
        title="uniform column, zero sorption, NO IMPOSED FLUX "
              "(sharp exact-identity gate)",
        short="uniform static column, zero sorption, pure diffusion",
        dt_max_d=0.0033,
        t_max_d=365.0,
        kd_sand=None,               # all zeros, as u0
        uniform_hydraulics=True,
        full_connection=True,
        prec_m_per_d=1.0e-9,
        kd_note="u0nf: Kd = 0 for every metal in BOTH classes, as u0.",
        rationale=[
            "u0 with the surface flux removed. Same uniform column, same zero",
            "sorption, but the imposed precipitation is reduced to 1e-9 m/d so the",
            "column is genuinely static and transport is pure molecular diffusion.",
            "",
            "WHY THIS PAIR EXISTS. Pair u0 was run first and its V1 = V2 identity",
            "held (0 of 4267 field cells above the print floor). But raising the",
            "water table to the fully-connected limit while leaving the atmospheric",
            "top boundary in place does not give a static column: it gives an",
            "upward-discharging one. Measured in runs/V12/u0: flux +0.126 m/d at",
            "the surface, solute swept upward and accumulating there, Pb reaching",
            "4.4e4 mg/L and Zd reaching 4.5e3 by t = 260 d, with |WatBalR| = 1.7%",
            "against the 0.1% C4 criterion. Those concentrations are far past any",
            "solubility limit and the water balance is out of specification.",
            "",
            "The identity was still VALID there -- it requires only that the",
            "bracket B = 1000*theta/rho_b + Kd be constant in space and time, which",
            "saturation plus uniform rho_b plus Kd = 0 guarantees, and advection",
            "does not disturb it while the inflow concentration is zero. But Zd of",
            "order 4e3 inflates the 4-significant-figure print floor by roughly",
            "700x, so the identity was only confirmed to about 0.7 in absolute",
            "terms. This pair keeps Zd at O(1..6) and tests the same statement",
            "about three orders of magnitude more sharply.",
            "",
            "Both pairs are kept and both are reported: u0 shows the identity",
            "survives advection, u0nf gives the tight number.",
        ],
    ),
    # --- Corollary 2 ladder, NO FLOW ----------------------------------------
    # Corollary cor:tracer states that as Kd -> 0 all R_i -> 1, the hypothesis of
    # Proposition prop:suff is met, and Variant 2 becomes exact. An independent
    # derivation refuted that for a LAYERED column: the eq. zd-total bracket
    #     B = 1000*theta/rho_b + Kd  ->  1000*theta/rho_b
    # which is still discontinuous, because rho_b jumps 350 -> 1500 kg/m3 at
    # z = 0.775 m. The divergence B*L[S0/B0] - L[S0] therefore does NOT vanish in
    # the limit. The corrected statement needs a second hypothesis:
    #     Kd_i -> 0 for all i  AND  theta/rho_b uniform in z and t  =>  V2 exact.
    #
    # These three pairs measure that. They are run WITHOUT FLOW on purpose. The
    # same ladder run with the S0 infiltration produces max|d| = 11.78 -> 7.50 ->
    # 5.00 across scale 1 -> 0.1 -> 0.01, which reads as convergence but is
    # washout: at scale 0.01 roughly 9% of the solute has already left the column
    # and the signal itself has shrunk. Removing the flow removes that confound,
    # so what the ladder measures is the limit and not the flushing.
    #
    # Note these are NOT s2/s3. Those take the literature lower and upper bounds
    # per metal, which changes the SPREAD of R_i; a uniform scaling is the only
    # design that drives every R_i to 1 together, which is what cor:tracer needs.
    "c2a": PairSpec(
        key="c2a",
        title="Corollary 2 ladder, Kd x1 -- no-flow reference",
        short="Corollary 2 ladder reference: S0 Kd, no imposed flow",
        dt_max_d=0.0033,
        t_max_d=365.0,
        kd_sand={"Cr": 100.0, "Zn": 10.0, "Ni": 5.0, "Cu": 17.0, "Pb": 316.0},
        kd_organic_from_sand=True,
        prec_m_per_d=1.0e-9,
        kd_note="c2a: the S0 sand table unscaled; the reference rung.",
        rationale=[
            "Rung 1 of 3. Same column, same static conditions as c2b and c2c, so",
            "the only thing changing along the ladder is the Kd scale.",
        ],
    ),
    "c2b": PairSpec(
        key="c2b",
        title="Corollary 2 ladder, Kd x0.1 -- no flow",
        short="Corollary 2 ladder: Kd x0.1, no imposed flow",
        dt_max_d=0.0033,
        t_max_d=365.0,
        kd_sand={"Cr": 10.0, "Zn": 1.0, "Ni": 0.5, "Cu": 1.7, "Pb": 31.6},
        kd_organic_from_sand=True,
        prec_m_per_d=1.0e-9,
        kd_note="c2b: every S0 sand Kd multiplied by 0.1; organic stays 10x sand.",
        rationale=["Rung 2 of 3."],
    ),
    "c2c": PairSpec(
        key="c2c",
        title="Corollary 2 ladder, Kd x0.01 -- no flow",
        short="Corollary 2 ladder: Kd x0.01, no imposed flow",
        dt_max_d=0.0033,
        t_max_d=365.0,
        kd_sand={"Cr": 1.0, "Zn": 0.1, "Ni": 0.05, "Cu": 0.17, "Pb": 3.16},
        kd_organic_from_sand=True,
        prec_m_per_d=1.0e-9,
        kd_note="c2c: every S0 sand Kd multiplied by 0.01. R_i,sand now spans "
                "1.003 (Ni) to 1.011 (Pb) -- as close to the conservative-tracer "
                "limit as the ladder goes.",
        rationale=[
            "Rung 3 of 3. If cor:tracer held as written, the divergence would be",
            "at the print floor here. The prediction under the corrected statement",
            "is that it is NOT, because rho_b still jumps by a factor of 4.3 at",
            "z = 0.775 m and 1000*theta/rho_b jumps with it.",
        ],
    ),
    "e0": PairSpec(
        key="e0",
        title="production column with the Kd spread removed "
              "(ANALYTIC-IDENTITY gate)",
        short="production column with the Kd spread removed",
        dt_max_d=0.061,
        t_max_d=3650.0,
        kd_sand=None,               # Kd_eff of the base table, built below
        kd_note="e0: every metal carries the Kd_eff of its own class, i.e. the "
                "single value Variant 2 lumps them into. The five component "
                "retardations then coincide exactly, so V1 and V2 must agree to "
                "solver precision -- any residual is numerics.",
        rationale=[
            "This is the analytic identity that isolates the lumping error: the",
            "geometry, hydraulics, forcing and initial condition are the S0",
            "production ones, and ONLY the Kd spread is removed. A V1-V2",
            "difference here cannot be attributed to the pseudo-solute",
            "approximation, because there is nothing left to approximate.",
            "Consequence worth stating: the V2 member of this pair is the SAME",
            "RUN as the V2 member of s0 -- the weighted mean of a constant is that",
            "constant, so Kd_eff does not move, and the two files produce",
            "SELECTOR.IN, PROFILE.DAT and ATMOSPH.IN that differ only in the",
            "one-line run label HYDRUS echoes into its output headers (verified).",
            "Only the V1 member of the pair changes.",
        ],
    ),
    "s0": PairSpec(
        key="s0",
        title="production baseline, unchanged (maximum Kd spread)",
        short="the production baseline, unchanged",
        dt_max_d=0.061,
        t_max_d=3650.0,
        kd_sand=None,               # the base table verbatim
        kd_note="s0: the tab:e1-R production Kd values, unchanged from "
                "config/e1_s0.yaml.",
        rationale=[
            "The reference point of the matrix: the Kd set the manuscript",
            "actually reports, with the full component spread the pseudo-solute",
            "has to absorb.",
        ],
    ),
    "s2": PairSpec(
        key="s2",
        title="low-Kd set (early arrival at the observation depths)",
        short="low-Kd sensitivity set",
        dt_max_d=0.008,
        t_max_d=3650.0,
        kd_sand={"Cr": 10.0, "Zn": 1.0, "Ni": 0.5, "Cu": 1.0, "Pb": 50.0},
        kd_organic_from_sand=True,
        kd_note="s2: low-Kd sensitivity set; organic = 10x sand (registry A10).",
        rationale=[
            "Weak sorption moves the fronts inside the simulated window, so the",
            "V1-V2 difference is measured on a signal that has actually arrived",
            "at the observation depths rather than on a still profile.",
            "dt_max is cut to 0.008 d because the eq. e1-dt bound falls with",
            "R_min,sand (Ni, Kd = 0.5 L/kg).",
        ],
    ),
    "s3": PairSpec(
        key="s3",
        title="high-Kd set (fronts barely move)",
        short="high-Kd sensitivity set",
        dt_max_d=0.061,
        t_max_d=3650.0,
        kd_sand={"Cr": 1000.0, "Zn": 100.0, "Ni": 50.0, "Cu": 300.0,
                 "Pb": 2000.0},
        kd_organic_from_sand=True,
        kd_note="s3: high-Kd sensitivity set; organic = 10x sand (registry A10).",
        rationale=[
            "Strong sorption holds every front near the source, so this pair",
            "probes the opposite limit: whether the two variants still agree when",
            "almost nothing migrates and the index is dominated by the initial",
            "condition.",
        ],
    ),
    "s0leg": PairSpec(
        key="s0leg",
        title="production baseline with the LEGACY theta_s initial condition "
              "(defect D19 control)",
        short="production baseline with the legacy theta_s initial condition",
        dt_max_d=0.061,
        t_max_d=3650.0,
        kd_sand=None,               # the base table verbatim
        ic_mode_v1="back_converted_theta_s",
        kd_note="s0leg: the tab:e1-R production Kd values, unchanged from "
                "config/e1_s0.yaml (identical to pair s0).",
        rationale=[
            "Identical to s0 except for the solute initial-condition mode. The V1",
            "member back-converts mg/kg -> mg/L at theta_s while the Zd index is",
            "evaluated at theta(z,t): that is ledger defect D19, and this pair",
            "exists to measure how far it propagates rather than to hide it.",
            "checks.check_ic_theta_basis is therefore EXPECTED TO FAIL on the V1",
            "member and is reported as non-gating there.",
            "Honest note on the V2 member: direct_field_value performs no",
            "back-conversion at all, so the theta basis -- the D19 axis -- does",
            "not exist in Variant 2. e1_v12_s0leg_v2.yaml is therefore the SAME",
            "RUN as e1_v12_s0_v2.yaml: their engine inputs differ only in the",
            "one-line run label HYDRUS echoes into its output headers (verified).",
            "It is generated anyway so that the matrix is a complete 6x2 and so",
            "that the V1-V2 difference of the s0leg pair is taken against a V2 arm",
            "that exists.",
        ],
    ),
}

VARIANTS = ["v1", "v2"]


# =============================================================================
# Small rendering helpers
# =============================================================================

def sigfig(x: float, n: int = 6) -> float:
    """Round to ``n`` significant figures, returning a float.

    Used for the two self-check target tables. ``checks.check_retardation`` and
    ``checks.check_solute_ic`` compare at ``rtol=0.01``, so 6 s.f. is roughly
    four orders of magnitude inside the tolerance while still making it obvious
    on inspection that the value is a printed target, not a raw double.
    """
    if x == 0.0:
        return 0.0
    return float(f"{x:.{n}g}")


def num(x: float) -> str:
    """YAML-safe float literal, shortest form that round-trips.

    ``repr`` is the shortest string that reads back as the identical double.
    The one trap it leaves is an exponent form with no decimal point
    (``1e+16``), which YAML 1.1 resolves as a STRING, not a float; a ``.0`` is
    inserted so the emitted token always resolves as a float.
    """
    s = repr(float(x))
    if ("e" in s or "E" in s) and "." not in s:
        s = s.replace("e", ".0e").replace("E", ".0E")
    return s


def imap(d: t.Mapping[str, float], keys: t.Sequence[str]) -> str:
    """Inline YAML mapping ``{k: v, ...}`` over ``keys`` in that order."""
    return "{" + ", ".join(f"{k}: {num(d[k])}" for k in keys) + "}"


def comment(lines: t.Sequence[str], indent: str = "") -> str:
    """Render ``lines`` as a YAML comment block at ``indent``.

    Lines are emitted as given, never re-wrapped: the derivation chain and the
    difference lists are column-aligned on purpose. Call :func:`wrap` on free
    prose before passing it in.
    """
    out = []
    for line in lines:
        out.append(f"{indent}#" + (f" {line}" if line else ""))
    return "\n".join(out) + "\n"


def wrap(text: str, width: int = 72) -> t.List[str]:
    """Wrap one paragraph of free prose to ``width`` for :func:`comment`."""
    return textwrap.wrap(text, width=width) or [""]


# =============================================================================
# Physics, recomputed here (never transcribed)
# =============================================================================

def retardation(rho_b_kg_per_m3: float, kd_L_per_kg: float,
                theta_s: float) -> float:
    """R = 1 + rho_b[kg/m3] * Kd[L/kg] / (1000 * theta_s).

    DELIBERATELY a different algebraic form from
    ``config.Material.retardation``, which converts the bulk density first
    (``1 + rho_b[g/cm3]*Kd/theta_s``). The two agree to at most one unit in the
    last place for every value in this matrix, so a unit slip introduced on
    either side later shows up as a ``check_retardation`` failure instead of
    cancelling against an identical mistake.
    """
    return 1.0 + rho_b_kg_per_m3 * kd_L_per_kg / (1000.0 * theta_s)


def aqueous_at_theta_s(rho_b_kg_per_m3: float, c_solid_mg_per_kg: float,
                       kd_L_per_kg: float, theta_s: float) -> float:
    """eq. e1-aqconv evaluated at theta_s -- the tab:e1-aqic basis.

    ``C_aq = rho_b * C_solid * 1e-3 / (theta_s + rho_b * Kd * 1e-3)`` [mg/L].

    theta_s is the correct basis for this table in BOTH back-converted modes:
    ``checks.check_solute_ic`` compares it against
    ``Material.aqueous_ic_mg_per_L`` called with its default theta, which is
    theta_s, precisely because that is what the document printed. Under
    ``back_converted_theta_ic`` the stored per-node values differ from this
    table (theta varies); that mode is checked by an exact per-node round trip
    instead, and this table stays as the document anchor.
    """
    return (rho_b_kg_per_m3 * c_solid_mg_per_kg * 1.0e-3
            / (theta_s + rho_b_kg_per_m3 * kd_L_per_kg * 1.0e-3))


def site_weights(c0: t.Mapping[str, float], cb: t.Mapping[str, float]):
    """``K_i = C0*_i / C_b,i``, ``sum K``, and ``w_i = K_i / sum K``."""
    k_i = {i: c0[i] / cb[i] for i in METALS}
    sum_k = sum(k_i.values())
    w_i = {i: k_i[i] / sum_k for i in METALS}
    return k_i, sum_k, w_i


def kd_eff_for(w_i: t.Mapping[str, float],
               kd_table: t.Mapping[str, t.Mapping[str, float]]):
    """``Kd_eff(class) = sum_i w_i Kd_i(class)``, summed per class in METALS order.

    Summed independently per class rather than scaling the sand value by 10:
    ``sum_i w_i (10 Kd_i)`` and ``10 sum_i w_i Kd_i`` differ in the last unit in
    the last place (982.1729980184913 vs ...14), and
    ``checks.check_pseudo_solute`` recomputes the former.
    """
    return {c: sum(w_i[i] * kd_table[c][i] for i in METALS) for c in KD_CLASSES}


def kd_tables_for(pair: PairSpec, base_kd: t.Mapping[str, t.Mapping[str, float]],
                  kd_eff_base: t.Mapping[str, float]):
    """Five-metal Kd tables (both classes) for one pair."""
    if pair.key.startswith("u0"):        # u0 and u0nf: no sorption at all
        return {c: {i: 0.0 for i in METALS} for c in KD_CLASSES}
    if pair.key == "e0":
        return {c: {i: kd_eff_base[c] for i in METALS} for c in KD_CLASSES}
    if pair.kd_sand is None:                      # s0, s0leg: the base table
        return {c: {i: float(base_kd[c][i]) for i in METALS} for c in KD_CLASSES}
    sand = dict(pair.kd_sand)
    organic = {i: ORGANIC_MULTIPLIER * sand[i] for i in METALS}
    return {"sand": sand, "organic": organic}


def kd_class_of(material_name: str) -> str:
    """Material name -> Kd class; mirrors ``config.load_config`` exactly."""
    return "sand" if material_name == "sand" else "organic"


# =============================================================================
# Base-file anchors
# =============================================================================

_BASE_ANCHORS = (
    "scenario_id: S0\n",
    "solutes: [Cr, Zn, Ni, Cu, Pb]",
    "  kd_L_per_kg:\n",
    "r_expected:\n",
    "initial_conditions:\n",
    "    cTop_mg_per_L: {Cr: 0.0, Zn: 0.0, Ni: 0.0, Cu: 0.0, Pb: 0.0}",
    "  tPulse_d: 3650",
    "provenance:\n",
)


def assert_base_shape(text: str, raw: dict) -> None:
    """Fail loudly if ``config/e1_s0.yaml`` is not the file this generator assumes.

    The generated configs are only as trustworthy as the text they are cut from.
    A future edit to the base file that moved or renamed one of these anchors
    would otherwise change what the 12 scenarios mean, silently.
    """
    for anchor in _BASE_ANCHORS:
        if text.count(anchor) != 1:
            raise ValueError(
                f"config/e1_s0.yaml does not contain the expected anchor "
                f"{anchor!r} exactly once (found {text.count(anchor)}). This "
                "generator cuts the 12 V1/V2 configs out of that text; refusing "
                "to guess."
            )
    if list(raw["solutes"]) != METALS:
        raise ValueError(f"base solutes {raw['solutes']} != {METALS}")
    if float(raw["boundary_conditions"]["bottom_flow"]["h_m"]) != 0.0:
        raise ValueError("base bottom_flow.h_m is no longer 0.0")
    sand_kd = raw["transport"]["kd_L_per_kg"]["sand"]
    org_kd = raw["transport"]["kd_L_per_kg"]["organic"]
    for i in METALS:
        if float(org_kd[i]) != ORGANIC_MULTIPLIER * float(sand_kd[i]):
            raise ValueError(
                f"base organic Kd[{i}] is not {ORGANIC_MULTIPLIER:g}x sand; the "
                "registry A10 multiplier this generator reuses for s2/s3 no "
                "longer describes the base file."
            )
    sand_hy = raw["hydraulic"]["materials"]["sand"]
    for key, expected in XCHECK_SAND_HYDRO.items():
        if float(sand_hy[key]) != expected:
            raise ValueError(
                f"base hydraulic.materials.sand.{key} = {sand_hy[key]} != "
                f"{expected}; pair u0 copies these values into all three "
                "materials and its identity argument was derived for them."
            )


# =============================================================================
# Regexes -- every substitution below asserts exactly one match
# =============================================================================

_SCENARIO_LINE = re.compile(r"^scenario_id:\s*\S+\s*$", re.MULTILINE)
_DESCRIPTION_BLOCK = re.compile(r"^description:\s*>\n(?:[ \t]+\S.*\n|\n)*",
                                re.MULTILINE)
_SOLUTES_LINE = re.compile(r"^solutes:.*$", re.MULTILINE)
_HYDRAULIC_BLOCK = re.compile(r"^hydraulic:\n(?:[ \t]+\S.*\n)*", re.MULTILINE)
_KD_BLOCK = re.compile(
    r"^  # Kd \(L/kg.*\n(?:  #.*\n)*  kd_L_per_kg:\n(?:[ \t]+\S.*\n)*",
    re.MULTILINE)
_R_EXPECTED_BLOCK = re.compile(
    r"^# Self-check targets only.*\n(?:#.*\n)*r_expected:\n(?:[ \t]+\S.*\n)*",
    re.MULTILINE)
_IC_BLOCK = re.compile(r"^initial_conditions:\n(?:[ \t]+\S.*\n)*", re.MULTILINE)
_CTOP_LINE = re.compile(r"^(\s*)cTop_mg_per_L:.*$", re.MULTILINE)
_H_M_LINE = re.compile(r"^(\s*)h_m:\s*\S+.*$", re.MULTILINE)
_PREC_PONDED_LINE = re.compile(r"^(\s*)prec_ponded_m_per_d:.*$", re.MULTILINE)
_PREC_POSTPOND_LINE = re.compile(r"^(\s*)prec_postpond_m_per_d:.*$", re.MULTILINE)
_TPULSE_LINE = re.compile(r"^(\s*)tPulse_d:.*$", re.MULTILINE)
_TMAX_LINE = re.compile(r"^(\s*)tMax_d:\s.*$", re.MULTILINE)
_DT_MAX_LINE = re.compile(r"^(\s*)dt_max_d:\s.*$", re.MULTILINE)
_PRINT_TIMES_LINE = re.compile(r"^(\s*)print_times_d:.*$", re.MULTILINE)
_PROVENANCE_BLOCK = re.compile(r"^provenance:\n(?:[ \t]+\S.*\n)*", re.MULTILINE)
# The solver block opens with a comment that states the solute count. It is
# only a comment, but a config that says NS=5 while transporting one field is a
# config a reader can be misled by, so V2 rewrites it.
_NS_COMMENT = re.compile(r"^  # NS=5, independent solutes \(no chain\): (.*)$",
                         re.MULTILINE)


def _sub_once(pattern: re.Pattern, repl, text: str, what: str) -> str:
    """Substitute ``pattern``, insisting that it matches EXACTLY once.

    The whole text is scanned first. ``subn(..., count=1)`` alone cannot report
    a second match -- it stops at the first -- so a pattern that had silently
    started matching two places would edit one of them and leave the other, with
    no error. Two of the patterns here (``h_m:``, ``cTop_mg_per_L:``) have
    near-misses in the same file (``h_pond_m:``, ``component_cTop_mg_per_L:``),
    which is exactly the situation this guards.
    """
    n_found = len(pattern.findall(text))
    if n_found != 1:
        raise ValueError(
            f"expected exactly one {what} in the text, found {n_found}; "
            "refusing to guess which one to edit")
    new_text, n = pattern.subn(repl, text, count=1)
    if n != 1:
        raise ValueError(f"expected exactly one {what} to substitute, got {n}")
    return new_text


# =============================================================================
# Block renderers
# =============================================================================

def render_hydraulic_block(hydro: t.Mapping[str, t.Mapping[str, float]],
                           mualem_ell: float) -> str:
    """The u0 ``hydraulic:`` block -- all three materials with sand's values."""
    out = ["hydraulic:",
           f"  mualem_ell: {num(mualem_ell)}   # Mualem exponent, fixed "
           "throughout (tab:e1-hydro caption)",
           "  materials:"]
    out.append("    # u0: ALL THREE materials carry the tab:e1-hydro Carsel &")
    out.append("    # Parrish Sand values VERBATIM (theta_r 0.045, theta_s 0.43,")
    out.append("    # alpha 14.5 1/m, n 2.68, Ks 7.128 m/d, rho_b 1500 kg/m3).")
    out.append("    # The three named entries are kept and the geometry is")
    out.append("    # untouched, so the [I2] sludge/background IC split and the")
    out.append("    # full writer path are still exercised; only the parameter")
    out.append("    # values coincide.")
    for name in MATERIAL_ORDER:
        m = hydro[name]
        out.append(f"    {name}:")
        for key in ("theta_r", "theta_s", "alpha_1_per_m", "n_vg", "Ks_m_per_d",
                    "rho_b_kg_per_m3"):
            out.append(f"      {key}: {num(m[key])}")
        out.append('      status: "u0: sand values of tab:e1-hydro '
                   '(L: Carsel-Parrish Sand)"')
    return "\n".join(out) + "\n"


def render_kd_block(kd: t.Mapping[str, t.Mapping[str, float]],
                    solutes: t.Sequence[str], note_lines: t.Sequence[str]) -> str:
    """The ``transport.kd_L_per_kg`` sub-block plus its explanatory comment."""
    out = comment(note_lines, indent="  ")
    out += "  kd_L_per_kg:\n"
    for c in KD_CLASSES:
        label = f"{c}:".ljust(9)
        out += f"    {label}{imap(kd[c], solutes)}\n"
    return out


def render_r_expected_block(r_tab: t.Mapping[str, t.Mapping[str, float]],
                            solutes: t.Sequence[str],
                            note_lines: t.Sequence[str]) -> str:
    """The top-level ``r_expected`` self-check table plus its comment."""
    out = comment(note_lines)
    out += "r_expected:\n"
    for name in MATERIAL_ORDER:
        label = f"{name}:".ljust(8)
        out += f"  {label}{imap(r_tab[name], solutes)}\n"
    return out


def render_ic_block(*, flow_doc: str, c0: t.Mapping[str, float],
                    cb: t.Mapping[str, float], solutes: t.Sequence[str],
                    ic_mode: str, mode_note: t.Sequence[str],
                    aq_tab: t.Optional[t.Mapping[str, t.Mapping[str, float]]],
                    aq_note: t.Sequence[str],
                    solid_note: t.Sequence[str]) -> str:
    """The whole ``initial_conditions:`` block.

    Rendered wholesale rather than patched line by line because the V1 and V2
    forms differ in their key SET, not only in values: V2 adds no key but drops
    ``aqueous_expected_mg_per_L``. ``config._INITIAL_CONDITIONS_KEYS`` admits
    exactly {flow, solute_solid_phase_mg_per_kg, aqueous_expected_mg_per_L,
    solute_ic_mode} and rejects anything else, so this block is the one place in
    the file where a stray key is a load-time error.
    """
    out = "initial_conditions:\n"
    out += f"  flow: {flow_doc}\n"
    out += comment(solid_note, indent="  ")
    out += "  solute_solid_phase_mg_per_kg:\n"
    out += f"    sludge_C0star: {imap(c0, solutes)}\n"
    out += f"    background_Cb: {imap(cb, solutes)}\n"
    out += comment(mode_note, indent="  ")
    out += f"  solute_ic_mode: {ic_mode}\n"
    out += comment(aq_note, indent="  ")
    if aq_tab is not None:
        out += "  aqueous_expected_mg_per_L:\n"
        for name in MATERIAL_ORDER:
            label = f"{name}:".ljust(8)
            out += f"    {label}{imap(aq_tab[name], solutes)}\n"
    return out


def render_pseudo_solute(*, c0, cb, k_i, sum_k, w_i, kd, kd_eff, d_free,
                         kd_note_lines: t.Sequence[str]) -> str:
    """The top-level ``pseudo_solute:`` block read by ``checks.check_pseudo_solute``.

    Every key here is either read by that function or, in the single case of
    ``kd_eff_expected_L_per_kg``, a human-readable echo that this generator
    asserts equal to ``transport.kd_L_per_kg.<class>.S`` before writing (the
    check recomputes Kd_eff from ``component_kd_L_per_kg`` and compares it to the
    transport table, not to that echo).
    """
    out = comment([
        "Variant 2 pseudo-solute definition -- the provenance of every number the",
        "single transported field S carries. checks.check_pseudo_solute recomputes",
        "w_i, Kd_eff, sum K, the two [I2] initial values and the [C2] influent",
        "index FROM THIS BLOCK and compares them against what the solver is",
        "actually handed (transport.kd_L_per_kg, initial_conditions,",
        "boundary_conditions.top_solute), so none of those numbers is an orphan.",
    ])
    out += "pseudo_solute:\n"
    out += f"  name: {PSEUDO}\n"
    out += f"  n_metals: {len(METALS)}   # n of eq. zd-def; the affine shift is -(n-1)\n"
    out += "  index_phase_map: identity   # [Z1]: Zd = S - (n-1), no phase conversion\n"
    out += f"  components: [{', '.join(METALS)}]\n"
    out += comment([
        "Component site data, verbatim from config/e1_s0.yaml. K_i = C0*_i/C_b,i",
        "and w_i = K_i/sum(K) are recomputed from these two rows by the check.",
    ], indent="  ")
    out += "  component_solid_phase_mg_per_kg:\n"
    out += f"    sludge_C0star: {imap(c0, METALS)}\n"
    out += f"    background_Cb: {imap(cb, METALS)}\n"
    out += comment(kd_note_lines, indent="  ")
    out += "  component_kd_L_per_kg:\n"
    for c in KD_CLASSES:
        label = f"{c}:".ljust(9)
        out += f"    {label}{imap(kd[c], METALS)}\n"
    out += comment([
        "[A6] precondition: a single dispersion coefficient is only well posed",
        "because every component shares one free-water diffusivity. If the metals",
        "ever get distinct D_i, Variant 2 needs rethinking, not reweighting -- so",
        "the check asserts max(D_i) - min(D_i) == 0 exactly.",
    ], indent="  ")
    out += "  component_diffusion_free_water_m2_per_d: " \
           f"{imap({i: d_free for i in METALS}, METALS)}\n"
    out += comment([
        "[C2] influent: S_in = sum_i C_in,i/C_b,i = 0 because every component",
        "influent is 0 (A11, clean ponded/rain water). Checked against",
        "boundary_conditions.top_solute.cTop_mg_per_L.S.",
    ], indent="  ")
    out += "  component_cTop_mg_per_L: " \
           f"{imap({i: 0.0 for i in METALS}, METALS)}\n"
    out += comment([
        "[A5] weights w_i = K_i/sum(K), a partition of unity. Recomputed by the",
        "check from component_solid_phase_mg_per_kg above (abs. tol 1e-6).",
    ], indent="  ")
    out += "  weights_expected:\n"
    for i in METALS:
        out += f"    {i}: {num(w_i[i])}\n"
    out += comment([
        "[A6] Kd_eff = sum_i w_i Kd_i per class. Documentation echo of",
        "transport.kd_L_per_kg.{sand,organic}.S: the check recomputes Kd_eff from",
        "component_kd_L_per_kg and compares it with the TRANSPORT table (the",
        "number SELECTOR.IN receives), not with this key. The generator asserts",
        "the two agree exactly before writing the file.",
    ], indent="  ")
    out += "  kd_eff_expected_L_per_kg:\n"
    for c in KD_CLASSES:
        out += f"    {c}: {num(kd_eff[c])}\n"
    out += comment(wrap(
        "sum_i K_i, i.e. S(z,0) in the sludge ([I2]). K_i = "
        + " + ".join(f"{i} {k_i[i]:.6g}" for i in METALS) + ".", 70),
        indent="  ")
    out += f"  sum_K_expected: {num(sum_k)}\n"
    return out


def render_provenance_extra(pair: PairSpec, variant: str) -> t.List[str]:
    """Extra machine-readable keys appended to the base ``provenance:`` block."""
    return [
        f'  generated_by: "{GENERATOR_REL}"',
        f'  generated_on: "{GENERATED_ON}"',
        f'  generated_from: "{BASE_REL}"',
        f"  v12_pair: {pair.key}",
        f"  v12_variant: {variant}",
    ]


# =============================================================================
# Provenance header
# =============================================================================

def render_header(*, pair: PairSpec, variant: str, diffs: t.Sequence[str],
                  derivation: t.Sequence[str], solutes: t.Sequence[str],
                  ic_mode: str, n_print: int, t_max: float) -> str:
    """The auditable comment block every generated file opens with."""
    bar = "# " + "=" * 77
    lines = [bar,
             f"# E1 V1/V2 comparison matrix -- pair {pair.key}, variant {variant}",
             bar,
             f"# GENERATED on {GENERATED_ON} by",
             f"#     {GENERATOR_REL}",
             "# from",
             f"#     {BASE_REL}",
             "# which is opened read-only and is NEVER modified. Do not edit this file",
             "# by hand; re-run the generator. Every value below is either copied",
             "# verbatim from the base config or recomputed here from values that are.",
             "#",
             f"# PAIR {pair.key} -- {pair.title}",
             f"# VARIANT {variant} -- " + (
                 "five transported metals [Cr, Zn, Ni, Cu, Pb]"
                 if variant == "v1" else
                 "one transported field: the dimensionless pseudo-solute S"),
             "#"]
    lines += ["# " + s if s else "#" for s in pair.rationale]
    lines += ["#",
              "# WHAT DIFFERS FROM config/e1_s0.yaml",
              "# " + "-" * 35]
    lines += ["#   " + s for s in diffs]
    if derivation:
        lines += ["#"]
        lines += ["# " + s if s else "#" for s in derivation]
    if variant == "v1":
        lines += [
            "#",
            "# PROVENANCE OF THE TWO SELF-CHECK TARGET TABLES",
            "# " + "-" * 46,
            "# r_expected and initial_conditions.aqueous_expected_mg_per_L are NOT",
            "# simulation inputs; src/e1/checks.py recomputes both from the blocks",
            "# of this file and asserts agreement. This generator recomputed them at",
            "# 6 significant figures from",
            "#     R     = 1 + rho_b[kg/m3]*Kd[L/kg] / (1000*theta_s)",
            "#     C_aq  = rho_b*C_solid*1e-3 / (theta_s + rho_b*Kd*1e-3)  at theta_s",
            "# The R form is deliberately different from the one in",
            "# src/e1/config.py::Material.retardation (1 + rho_b[g/cm3]*Kd/theta_s),",
            "# so a unit slip on either side becomes a check failure instead of",
            "# cancelling. C_aq is evaluated at theta_s in BOTH back-converted modes,",
            "# because that is the basis tab:e1-aqic was printed at and the basis",
            "# checks.check_solute_ic anchors against.",
            "#",
        ]
    else:
        lines += [
            "#",
            "# PROVENANCE OF THE SELF-CHECK TARGET TABLE",
            "# " + "-" * 41,
            "# r_expected is NOT a simulation input; checks.check_retardation",
            "# recomputes it from the blocks of this file and asserts agreement.",
            "# This generator recomputed it at 6 significant figures from",
            "#     R_eff = 1 + rho_b[kg/m3]*Kd_eff[L/kg] / (1000*theta_s)",
            "# deliberately in a different algebraic form from",
            "# src/e1/config.py::Material.retardation (1 + rho_b[g/cm3]*Kd/theta_s),",
            "# so a unit slip on either side becomes a check failure instead of",
            "# cancelling. (initial_conditions.aqueous_expected_mg_per_L does not",
            "# exist in Variant 2 -- see the difference list above.)",
            "#",
        ]
    doc_tables = ("tab:e1-R and tab:e1-aqic" if variant == "v1" else "tab:e1-R")
    if pair.key in ("s0", "s0leg"):
        lines += [
            "# For THIS pair the component Kd table is the production one, so the",
            "# recomputed numbers can be checked against something external. The",
            f"# Variant 1 tables of this pair reproduce the model document's",
            "# independently printed tab:e1-R and tab:e1-aqic to 3 significant",
            "# figures (the precision the document prints), and the generator",
            "# asserts that against config/e1_s0.yaml before writing.",
        ]
        if variant == "v2":
            lines += [
                "# The table in THIS file is nevertheless generator-computed and NOT",
                "# externally validated: the document prints no R for the lumped",
                "# pseudo-solute, which does not exist in it.",
            ]
    else:
        lines += [
            f"# For THIS pair the model document prints NO table: {doc_tables}",
            "# exist(s) only for the S0 Kd set. The numbers below are",
            "# generator-computed and are INTERNAL SELF-CONSISTENCY TARGETS ONLY.",
            "# They verify that this generator and src/e1/config.py agree on the",
            "# same formula and the same units; they do NOT validate the parameter",
            "# values against any external source.",
        ]
    lines += [
        "#",
        "# UNITS AND ENGINE CONVENTIONS (unchanged from config/e1_s0.yaml)",
        "# " + "-" * 62,
        "# Length m, time days (HYDRUS-1D Block A: LUnit=m, TUnit=days). Aqueous",
        "# concentration mg/L === g/m^3. HYDRUS's solute block expects Bulk.D in",
        "# g/cm^3 and ks (Kd) in cm^3/g == L/kg independently of LUnit, and forms",
        "# R = 1 + bulk.d*ks/theta dimensionlessly. The full source-of-truth banner",
        "# (model_description.tex Section 10, tab:e1-geom/hydro/R/aqic/scen/",
        "# registry, status flags S-dagger/A/L/L~) is in config/e1_s0.yaml, which",
        "# this file was cut from and which is unchanged.",
        "#",
        "# OUTPUT TIMES",
        "# " + "-" * 12,
        f"# time.print_times_d carries {n_print} entries, the common list truncated",
        f"# to <= tMax_d = {t_max:g} d. t=0 is never listed: HYDRUS writes it",
        "# unconditionally. There is no MPL key in this config -- MPL is emitted as",
        "# len(time.print_times_d) by writers.write_selector_in, so the declared",
        "# count cannot disagree with the list.",
        "#",
        f"# TRANSPORTED SOLUTES: {list(solutes)}",
        f"# SOLUTE IC MODE:      {ic_mode}",
        bar,
    ]
    return "\n".join(lines) + "\n"


# =============================================================================
# One config
# =============================================================================

def build_scenario_numbers(pair: PairSpec, variant: str, base: dict):
    """Every derived number one scenario needs, recomputed from the base tables.

    Returns
    -------
    dict
        ``solutes``, ``kd`` (transported), ``kd5`` (five-metal component table),
        ``r_tab``, ``aq_tab``, ``c0``/``cb`` (transported), ``hydro``, and the
        Variant 2 derivation quantities.
    """
    raw_c0 = {i: float(base["initial_conditions"]
                       ["solute_solid_phase_mg_per_kg"]["sludge_C0star"][i])
              for i in METALS}
    raw_cb = {i: float(base["initial_conditions"]
                       ["solute_solid_phase_mg_per_kg"]["background_Cb"][i])
              for i in METALS}
    k_i, sum_k, w_i = site_weights(raw_c0, raw_cb)

    base_kd = {c: {i: float(base["transport"]["kd_L_per_kg"][c][i])
                   for i in METALS} for c in KD_CLASSES}
    kd_eff_base = kd_eff_for(w_i, base_kd)

    kd5 = kd_tables_for(pair, base_kd, kd_eff_base)
    kd_eff = kd_eff_for(w_i, kd5)

    # Hydraulics: u0 gives all three materials sand's values.
    base_hydro = base["hydraulic"]["materials"]
    if pair.uniform_hydraulics:
        sand = {k: float(base_hydro["sand"][k]) for k in XCHECK_SAND_HYDRO}
        hydro = {name: dict(sand) for name in MATERIAL_ORDER}
    else:
        hydro = {name: {k: float(base_hydro[name][k]) for k in XCHECK_SAND_HYDRO}
                 for name in MATERIAL_ORDER}

    if variant == "v1":
        solutes = list(METALS)
        kd = {c: dict(kd5[c]) for c in KD_CLASSES}
        c0, cb = dict(raw_c0), dict(raw_cb)
    else:
        solutes = [PSEUDO]
        kd = {c: {PSEUDO: kd_eff[c]} for c in KD_CLASSES}
        # [I2]: sum K in the sludge, n in the soil. Both dimensionless.
        c0, cb = {PSEUDO: sum_k}, {PSEUDO: float(len(METALS))}

    r_tab, aq_tab = {}, {}
    for name in MATERIAL_ORDER:
        cls = kd_class_of(name)
        rho_b = hydro[name]["rho_b_kg_per_m3"]
        theta_s = hydro[name]["theta_s"]
        solid = c0 if name == "sludge" else cb
        r_tab[name] = {s: sigfig(retardation(rho_b, kd[cls][s], theta_s))
                       for s in solutes}
        aq_tab[name] = {s: sigfig(aqueous_at_theta_s(rho_b, solid[s],
                                                     kd[cls][s], theta_s))
                        for s in solutes}

    return dict(solutes=solutes, kd=kd, kd5=kd5, kd_eff=kd_eff, r_tab=r_tab,
                aq_tab=aq_tab, c0=c0, cb=cb, raw_c0=raw_c0, raw_cb=raw_cb,
                hydro=hydro, k_i=k_i, sum_k=sum_k, w_i=w_i)


def v2_derivation_lines(nums: dict, hydro, r_tab) -> t.List[str]:
    """The term-by-term Variant 2 derivation chain, for the file header."""
    k_i, sum_k, w_i = nums["k_i"], nums["sum_k"], nums["w_i"]
    c0, cb, kd5, kd_eff = nums["raw_c0"], nums["raw_cb"], nums["kd5"], nums["kd_eff"]
    out = ["VARIANT 2 DERIVATION CHAIN (recomputed here term by term; nothing",
           "transcribed). All five component tables are in the pseudo_solute",
           "block below, where checks.check_pseudo_solute re-derives the chain",
           "at load time.",
           "",
           "  K_i = C0*_i / C_b,i        [-]"]
    for i in METALS:
        out.append(f"    K_{i:<2} = {c0[i]:g} / {cb[i]:g} = {k_i[i]!r}")
    out.append(f"    sum_i K_i = {sum_k!r}")
    out.append("")
    out.append("  w_i = K_i / sum_i K_i      [-]")
    for i in METALS:
        out.append(f"    w_{i:<2} = {k_i[i]!r} / {sum_k!r}")
        out.append(f"         = {w_i[i]!r}")
    out.append(f"    sum_i w_i = {sum(w_i.values())!r}")
    for c in KD_CLASSES:
        out.append("")
        out.append(f"  Kd_eff({c}) = sum_i w_i * Kd_i({c})   [L/kg]")
        for i in METALS:
            out.append(f"    w_{i:<2} * Kd_{i:<2} = {w_i[i]!r} * {kd5[c][i]!r}")
            out.append(f"                = {w_i[i] * kd5[c][i]!r}")
        out.append(f"    Kd_eff({c}) = {kd_eff[c]!r}")
    out.append("")
    out.append("  R_eff(material) = 1 + rho_b[kg/m3]*Kd_eff / (1000*theta_s)  [-]")
    for name in MATERIAL_ORDER:
        cls = kd_class_of(name)
        rho_b = hydro[name]["rho_b_kg_per_m3"]
        theta_s = hydro[name]["theta_s"]
        exact = retardation(rho_b, kd_eff[cls], theta_s)
        out.append(f"    {name:<6} ({cls:<7}): 1 + {rho_b:g}*{kd_eff[cls]!r}"
                   f"/(1000*{theta_s:g})")
        out.append(f"                      = {exact!r} -> {r_tab[name][PSEUDO]!r} "
                   "(6 s.f., written to r_expected)")
    out.append("")
    out.append("  [I2] S(z,0) = sum_i K_i = " + repr(sum_k) + " in the sludge,")
    out.append(f"                        n = {float(len(METALS))!r} in the soil "
               "(peat and sand).")
    out.append("  [C2] S_in   = sum_i C_in,i/C_b,i = 0.0 (A11: clean ponded/rain")
    out.append("               water, every component cTop = 0).")
    out.append("  [Z1] Zd = S - (n-1) = S - 4, so the pristine soil sits at Zd = 1")
    out.append(f"               and the sludge at Zd = {sum_k - (len(METALS) - 1)!r}.")
    return out


def diff_lines(pair: PairSpec, variant: str, h_bot: float,
               n_print: int) -> t.List[str]:
    """The "what differs from the base" list for the header.

    Written out literally rather than diffed programmatically: this list is what
    a reader audits the file against, so it must be readable, and it must not go
    stale silently -- every entry corresponds to one asserted substitution in
    :func:`render_config`.
    """
    same_kd = pair.key in ("s0", "s0leg")
    out = ["scenario_id, description                     -- identification only"]
    if variant == "v2":
        out.append("solutes                     [Cr,Zn,Ni,Cu,Pb] -> [S]")
        out.append("transport.kd_L_per_kg       five metals -> one Kd_eff per class,")
        out.append("                            derived from " + (
            "the UNCHANGED production" if same_kd else "THIS pair's"))
        out.append("                            component set (see the header chain)")
        out.append("initial_conditions.solute_solid_phase_mg_per_kg")
        out.append("                            five metals -> {S: sum K} / {S: n}")
        out.append("initial_conditions.aqueous_expected_mg_per_L  DELETED")
        out.append("                            (check_solute_ic requires it only in")
        out.append("                             the back-converted modes, and the")
        out.append("                             pseudo-solute is not in tab:e1-aqic;")
        out.append("                             config._INITIAL_CONDITIONS_KEYS")
        out.append("                             permits its absence)")
        out.append("boundary_conditions.top_solute.cTop_mg_per_L  -> {S: 0.0}")
        out.append("pseudo_solute               NEW top-level block (required by")
        out.append("                            load_config whenever the IC mode is")
        out.append("                            direct_field_value)")
    else:
        out.append("solutes                     unchanged [Cr, Zn, Ni, Cu, Pb]")
    if pair.uniform_hydraulics:
        out.append("hydraulic.materials         sludge and peat take sand's six")
        out.append("                            parameters verbatim, so all three")
        out.append("                            are identical; the material NAMES")
        out.append("                            and the geometry are untouched.")
        out.append("                            The sand entry itself keeps its")
        out.append("                            values and changes only its status")
        out.append("                            string.")
    if pair.full_connection:
        out.append(f"boundary_conditions.bottom_flow.h_m   0.0 -> {num(h_bot)}"
                   "  (fully")
        out.append("                            connected: h_m = domain_length_m +")
        out.append("                            h_pond_m is the maximum load_config")
        out.append("                            admits; uniform total head, zero")
        out.append("                            driving gradient)")
        out.append("initial_conditions.flow     DOCUMENTATION STRING only, updated")
        out.append("                            to the generalised hydrostatic IC")
        out.append("                            h(z,0) = z - L_dom + h_m; no code")
        out.append("                            reads this key")
    if variant == "v1":
        if same_kd:
            out.append("transport.kd_L_per_kg       unchanged values (re-rendered as")
            out.append("                            floats by the generator)")
        else:
            out.append("transport.kd_L_per_kg       new values (see the block itself)")
    out.append(f"time.dt_max_d               0.061 -> {num(pair.dt_max_d)}"
               if pair.dt_max_d != 0.061 else
               "time.dt_max_d               unchanged (0.061 d)")
    out.append(f"time.tMax_d                 3650.0 -> {num(pair.t_max_d)}"
               if pair.t_max_d != 3650.0 else
               "time.tMax_d                 unchanged (3650.0 d)")
    out.append("boundary_conditions.tPulse_d  set equal to tMax_d")
    out.append(f"time.print_times_d          6 -> {n_print} entries "
               "(common list, truncated)")
    out.append("initial_conditions.solute_ic_mode  NEW key (absent in the base,")
    out.append("                            where it defaults to the legacy")
    out.append("                            back_converted_theta_s)")
    out.append("r_expected                  recomputed (see below)")
    if variant == "v1":
        out.append("initial_conditions.aqueous_expected_mg_per_L  recomputed")
    if variant == "v2":
        out.append("solver                      COMMENT ONLY: the leading comment")
        out.append("                            of the block says NS=1, not NS=5;")
        out.append("                            no solver VALUE is scenario-")
        out.append("                            dependent and none was touched")
    out.append("provenance                  five generator keys appended")
    out.append("")
    out.append("Comment text inside the rewritten blocks is regenerated too, so a")
    out.append("textual diff against config/e1_s0.yaml shows more than this list.")
    out.append("Every VALUE that differs is listed above.")
    return out


def render_config(s0_text: str, base: dict, pair: PairSpec, variant: str) -> str:
    """Return the complete standalone YAML text for one (pair, variant)."""
    nums = build_scenario_numbers(pair, variant, base)
    solutes = nums["solutes"]
    ic_mode = pair.ic_mode_v1 if variant == "v1" else "direct_field_value"

    domain_length_m = float(base["geometry"]["domain_length_m"])
    h_pond_m = float(base["boundary_conditions"]["top_flow"]["h_pond_m"])
    h_bot = domain_length_m + h_pond_m if pair.full_connection else 0.0
    if pair.full_connection and num(h_bot) != "1.55":
        raise ValueError(
            f"the fully-connected head rendered as {num(h_bot)!r}, not '1.55'; "
            "load_config admits h_m <= domain_length_m + h_pond_m and a longer "
            "literal risks tripping that bound."
        )

    print_times = [x for x in PRINT_TIMES if x <= pair.t_max_d]
    if print_times[-1] != pair.t_max_d:
        raise ValueError(
            f"the print-time list does not end at tMax_d = {pair.t_max_d} "
            f"(last entry {print_times[-1]}); the final profile would not be "
            "written."
        )

    text = s0_text
    tag = f"{pair.key}_{variant}"

    # --- identification -----------------------------------------------------
    text = _sub_once(_SCENARIO_LINE, f"scenario_id: V12_{tag}", text,
                     "scenario_id line")
    what_v = ("Variant 1, five transported metals" if variant == "v1"
              else "Variant 2, one transported pseudo-solute S")
    desc = (
        "description: >\n"
        f"  V1/V2 comparison matrix, pair {pair.key} -- {pair.short}.\n"
        f"  {what_v}.\n"
        f"  Generated by scripts/v12_make_configs.py from config/e1_s0.yaml on\n"
        f"  {GENERATED_ON}; the header of this file lists every difference from\n"
        "  that base config and derives every value that is not copied from it\n"
        "  verbatim.\n\n"
    )
    text = _sub_once(_DESCRIPTION_BLOCK, lambda m: desc, text, "description block")

    # --- transported solutes ------------------------------------------------
    if variant == "v2":
        text = _sub_once(
            _SOLUTES_LINE,
            lambda m: (f"solutes: [{PSEUDO}]   # Variant 2: ONE transported "
                       "field (dimensionless); the five metals live in "
                       "pseudo_solute.components"),
            text, "solutes line")

    # --- hydraulics (u0 only) ----------------------------------------------
    if pair.uniform_hydraulics:
        block = render_hydraulic_block(nums["hydro"],
                                       float(base["hydraulic"]["mualem_ell"]))
        text = _sub_once(_HYDRAULIC_BLOCK, lambda m: block, text,
                         "hydraulic block")

    # --- Kd -----------------------------------------------------------------
    kd_note = [
        'Kd (L/kg = cm^3/g exactly as HYDRUS "ks" wants). Two classes only:',
        '"sand" for the sand layer, "organic" for peat AND sludge (registry',
        "A10); config.load_config maps the material name to the class.",
        "",
    ] + wrap(pair.kd_note)
    if variant == "v2":
        kd_note += [
            f"Variant 2 transports one field, so each class carries a single",
            f"Kd_eff = sum_i w_i Kd_i, derived term by term in the header above",
            f"and re-derived at load time by checks.check_pseudo_solute from",
            f"pseudo_solute.component_kd_L_per_kg.",
        ]
    text = _sub_once(_KD_BLOCK,
                     lambda m: render_kd_block(nums["kd"], solutes, kd_note),
                     text, "transport.kd_L_per_kg block")

    # --- r_expected (+ the pseudo_solute block for V2) ----------------------
    r_note = [
        "Self-check targets only (NOT simulation inputs). Retardation factors",
        "R = 1 + rho_b[kg/m3]*Kd[L/kg]/(1000*theta_s) at saturation, recomputed",
        f"by {GENERATOR_REL}",
        "and rounded to 6 significant figures. src/e1/checks.py::check_retardation",
        "recomputes R from the hydraulic and transport blocks above -- in the",
        "other algebraic form, 1 + rho_b[g/cm3]*Kd/theta_s -- and asserts",
        "agreement at rtol=0.01.",
    ]
    if pair.key in ("s0", "s0leg"):
        r_note += [
            "These values agree with the model document's independently printed",
            "tab:e1-R to 3 significant figures (asserted by the generator).",
        ]
    else:
        r_note += [
            "The document prints no tab:e1-R for this Kd set: these are internal",
            "self-consistency targets, not external validation.",
        ]
    r_block = render_r_expected_block(nums["r_tab"], solutes, r_note)
    if variant == "v2":
        # The claim made in the pseudo_solute block's own comment, enforced here:
        # kd_eff_expected_L_per_kg is only a readable echo of the transport table.
        for c in KD_CLASSES:
            if nums["kd"][c][PSEUDO] != nums["kd_eff"][c]:
                raise ValueError(
                    f"pseudo_solute.kd_eff_expected_L_per_kg.{c} = "
                    f"{nums['kd_eff'][c]!r} differs from transport.kd_L_per_kg."
                    f"{c}.{PSEUDO} = {nums['kd'][c][PSEUDO]!r}")
        r_block += "\n" + render_pseudo_solute(
            c0=nums["raw_c0"], cb=nums["raw_cb"], k_i=nums["k_i"],
            sum_k=nums["sum_k"], w_i=nums["w_i"], kd=nums["kd5"],
            kd_eff=nums["kd_eff"],
            d_free=float(base["transport"]["diffusion_free_water_m2_per_d"]),
            kd_note_lines=[
                "The five component Kd values this pair uses [L/kg]. Kd_eff is",
                "recomputed from THIS table by checks.check_pseudo_solute and",
                "compared with transport.kd_L_per_kg above at rtol=1e-12.",
            ])
    text = _sub_once(_R_EXPECTED_BLOCK, lambda m: r_block, text,
                     "r_expected block")

    # --- initial conditions -------------------------------------------------
    if pair.full_connection:
        flow_doc = ('"hydrostatic: h(z,0) = z - domain_length_m + '
                    f'{num(h_bot)}"   # eq. flow-ic2 generalised to '
                    'bottom_flow.h_m; h >= 0 everywhere, so theta == theta_s')
    else:
        flow_doc = '"hydrostatic: h(z,0) = z - domain_length_m"   # eq. flow-ic2'

    if variant == "v1":
        solid_note = [
            "Solid-phase data (site data, S-dagger). Sludge column uses C0star;",
            "peat and sand soil layers use the common background Cb (A14, same in",
            "both). Verbatim from config/e1_s0.yaml.",
        ]
        aq_note = [
            "Self-check targets only (NOT simulation inputs) -- the aqueous-",
            "equivalent initial concentrations of eq. e1-aqconv, mg/L = g/m^3,",
            "evaluated at theta_s (the tab:e1-aqic basis) and rounded to 6",
            "significant figures. check_solute_ic compares this table against",
            "Material.aqueous_ic_mg_per_L at theta_s in BOTH back-converted modes,",
            "so it stays the document anchor even when the stored per-node values",
            "vary with theta(z,0).",
        ]
        if pair.key in ("s0", "s0leg"):
            aq_note += [
                "These values agree with the document's independently printed",
                "tab:e1-aqic to 3 significant figures (asserted by the generator).",
            ]
        else:
            aq_note += [
                "The document prints no tab:e1-aqic for this parameter set: these",
                "are internal self-consistency targets, not external validation.",
            ]
        aq_tab = nums["aq_tab"]
    else:
        solid_note = [
            "[I2] for Variant 2: the transported field S is dimensionless and",
            "already expressed in background units, so the configured number IS",
            "S(z,0) -- no rho_b, no theta, no Kd. The sludge carries",
            "sum_i K_i = sum_i C0*_i/C_b,i and the soil carries n = 5, both",
            "re-derived from the component tables by checks.check_pseudo_solute.",
            "The mg_per_kg key name is inherited from the Variant 1 schema and is",
            "inert here.",
        ]
        aq_note = [
            "aqueous_expected_mg_per_L is deliberately ABSENT. check_solute_ic",
            "requires it only when cfg.ic_is_back_converted, which is False in",
            "direct_field_value mode, and the pseudo-solute does not appear in",
            "tab:e1-aqic, so there would be nothing to anchor it to.",
            "config._INITIAL_CONDITIONS_KEYS permits its absence.",
        ]
        aq_tab = None

    mode_note = {
        "back_converted_theta_ic": [
            "eq. e1-aqconv evaluated at theta(h(z,0)), the physical water content",
            "at t=0. Puts Zd(z,0) exactly on the pristine reference at every node",
            "because the same theta cancels against eq. zd-total -- this is the",
            "fix for ledger defect D19.",
        ],
        "back_converted_theta_s": [
            "LEGACY basis: eq. e1-aqconv evaluated at theta_s while the Zd index",
            "is evaluated at theta(z,t). This is ledger defect D19, configured",
            "DELIBERATELY here so that its propagation can be measured against",
            "pair s0. checks.check_ic_theta_basis is expected to FAIL on this file",
            "and is reported as non-gating.",
        ],
        "direct_field_value": [
            "No conversion: the configured number IS C(z,0). Required for Variant",
            "2, whose field is dimensionless and already background-normalised.",
            "load_config rejects this mode unless a pseudo_solute block is present",
            "and vice versa.",
        ],
    }[ic_mode]

    ic_block = render_ic_block(
        flow_doc=flow_doc, c0=nums["c0"], cb=nums["cb"], solutes=solutes,
        ic_mode=ic_mode, mode_note=mode_note, aq_tab=aq_tab, aq_note=aq_note,
        solid_note=solid_note)
    text = _sub_once(_IC_BLOCK, lambda m: ic_block, text,
                     "initial_conditions block")

    # --- boundary conditions ------------------------------------------------
    if variant == "v2":
        text = _sub_once(
            _CTOP_LINE,
            lambda m: (f"{m.group(1)}cTop_mg_per_L: "
                       f"{imap({PSEUDO: 0.0}, [PSEUDO])}   # [C2]: S_in = "
                       "sum_i C_in,i/C_b,i = 0 (A11)"),
            text, "cTop_mg_per_L line")
    if pair.full_connection:
        text = _sub_once(
            _H_M_LINE,
            lambda m: (f"{m.group(1)}h_m: {num(h_bot)}"
                       "   # u0: fully connected (= domain_length_m + h_pond_m, "
                       "the load_config maximum); S0 baseline is 0.0"),
            text, "bottom_flow.h_m line")
    if pair.prec_m_per_d is not None:
        # A full-connection column is NOT static on its own: h_m at the
        # fully-connected limit puts the water table 0.05 m above the surface,
        # and the atmospheric top boundary then lets water leave, so the column
        # discharges UPWARD at ~0.13 m/d. Measured in the first u0 run: solute is
        # swept to the surface and accumulates there, Pb reaching 4.4e4 mg/L and
        # Zd reaching 4.5e3 by t=260 d, with |WatBalR| = 1.7% against the 0.1% C4
        # criterion. (That is ledger defect D16 -- the ponded top boundary failing
        # outside the S0 regime -- reappearing at full connection.)
        #
        # The V1 = V2 identity still held there, because it needs only a
        # space-time-constant bracket B, which saturation guarantees. But Zd ~ 4e3
        # inflates the 4-significant-figure print floor by ~700x, so the identity
        # was only confirmed to ~0.7 in absolute terms. Removing the imposed flux
        # makes the column genuinely static, keeps Zd at O(1..6), and sharpens the
        # same gate by about three orders of magnitude.
        for pat, label in ((_PREC_PONDED_LINE, "prec_ponded_m_per_d line"),
                           (_PREC_POSTPOND_LINE, "prec_postpond_m_per_d line")):
            text = _sub_once(
                pat,
                lambda m: (f"{m.group(1)}{m.group(0).strip().split(':')[0]}: "
                           f"{num(pair.prec_m_per_d)}"
                           "   # u0nf: negligible imposed flux -> static column, "
                           "pure diffusion (not exactly 0: the eq. e1-dt bound "
                           "divides by it)"),
                text, label)
    text = _sub_once(
        _TPULSE_LINE,
        lambda m: (f"{m.group(1)}tPulse_d: {num(pair.t_max_d)}"
                   "                  # = tMax (source is continuous, not pulsed)"),
        text, "tPulse_d line")

    # --- time ---------------------------------------------------------------
    text = _sub_once(_TMAX_LINE,
                     lambda m: f"{m.group(1)}tMax_d: {num(pair.t_max_d)}",
                     text, "tMax_d line")
    text = _sub_once(
        _PRINT_TIMES_LINE,
        lambda m: (f"{m.group(1)}print_times_d: "
                   f"[{', '.join(f'{x:g}' for x in print_times)}]"
                   f"   # {len(print_times)} entries; t=0 never listed"),
        text, "print_times_d line")
    dt_note = "eq. e1-dt bound; see checks.check_grid_peclet_and_courant"
    text = _sub_once(
        _DT_MAX_LINE,
        lambda m: f"{m.group(1)}dt_max_d: {num(pair.dt_max_d)}           # {dt_note}",
        text, "dt_max_d line")

    # --- solver (comment only; no solver value is scenario-dependent) -------
    if variant == "v2":
        text = _sub_once(
            _NS_COMMENT,
            lambda m: f"  # NS=1 (Variant 2: one pseudo-solute S): {m.group(1)}",
            text, "solver NS comment")

    # --- provenance ---------------------------------------------------------
    text = _sub_once(
        _PROVENANCE_BLOCK,
        lambda m: m.group(0) + "\n".join(render_provenance_extra(pair, variant))
        + "\n",
        text, "provenance block")

    # --- header (last, so it cannot collide with any body regex) ------------
    derivation = (v2_derivation_lines(nums, nums["hydro"], nums["r_tab"])
                  if variant == "v2" else [])
    header = render_header(pair=pair, variant=variant,
                           diffs=diff_lines(pair, variant, h_bot,
                                            len(print_times)),
                           derivation=derivation, solutes=solutes,
                           ic_mode=ic_mode, n_print=len(print_times),
                           t_max=pair.t_max_d)
    lines = text.splitlines(keepends=True)
    i = 0
    while i < len(lines) and (lines[i].startswith("#") or not lines[i].strip()):
        i += 1
    if i == 0:
        raise ValueError("the base config no longer starts with a comment banner")
    return header + "\n" + "".join(lines[i:])


# =============================================================================
# Gates
# =============================================================================

def gate_cross_check(nums: dict) -> None:
    """Recomputed weights / sum K / base Kd_eff vs the independently stated values."""
    if abs(nums["sum_k"] - XCHECK_SUM_K) > 1.0e-12 * XCHECK_SUM_K:
        raise ValueError(f"sum K = {nums['sum_k']!r} != {XCHECK_SUM_K!r}")
    for i in METALS:
        if abs(nums["w_i"][i] - XCHECK_WEIGHTS[i]) > 1.0e-15:
            raise ValueError(f"w[{i}] = {nums['w_i'][i]!r} != "
                             f"{XCHECK_WEIGHTS[i]!r}")
    if abs(sum(nums["w_i"].values()) - 1.0) > 1.0e-15:
        raise ValueError("the weights are not a partition of unity")


def gate_base_kd_eff(w_i, base_kd) -> None:
    """Kd_eff of the S0 Kd table vs the values stated in checks.py's docstring."""
    eff = kd_eff_for(w_i, base_kd)
    for c in KD_CLASSES:
        if eff[c] != XCHECK_KD_EFF[c]:
            raise ValueError(
                f"Kd_eff({c}) recomputed as {eff[c]!r}, but the V1/V2 "
                f"specification and src/e1/checks.py state {XCHECK_KD_EFF[c]!r}."
            )


def gate_s0_reproduces_document(nums: dict, base: dict, pair_key: str) -> str:
    """s0 / s0leg V1: the recomputed tables vs the document's printed ones (3 s.f.).

    This is the only place in the matrix where an EXTERNAL comparison is
    possible, and it validates the generator's own arithmetic: the base config
    carries tab:e1-R and tab:e1-aqic as transcribed by hand from
    model_description.tex, and the numbers here were computed from the raw
    hydraulic and Kd data by a different route.
    """
    doc_r = base["r_expected"]
    doc_aq = base["initial_conditions"]["aqueous_expected_mg_per_L"]
    bad = []
    for name in MATERIAL_ORDER:
        for i in METALS:
            for label, gen_tab, doc_tab in (("R", nums["r_tab"], doc_r),
                                            ("C_aq", nums["aq_tab"], doc_aq)):
                gen = sigfig(gen_tab[name][i], 3)
                doc = sigfig(float(doc_tab[name][i]), 3)
                if gen != doc:
                    bad.append(f"{label}[{name},{i}]: generated {gen!r} vs "
                               f"document {doc!r}")
    if bad:
        raise ValueError(
            f"pair {pair_key} V1 does not reproduce the document's printed "
            "tables to 3 s.f.:\n  " + "\n  ".join(bad))
    return (f"{pair_key} v1: 30/30 table entries reproduce tab:e1-R and "
            "tab:e1-aqic to 3 s.f.")


def gate_u0_uniform(cfg, grid) -> str:
    """u0: identical hydraulics and rho_b in all three materials, every Kd zero.

    Also checks the two things that make the t=0 state the analytic one: every
    node has ``h >= 0`` (so the fully-connected head really did saturate the
    whole column) and ``theta(h(z,0)) == theta_s`` exactly at every node.
    """
    ref = cfg.materials[0]
    fields = ("theta_r", "theta_s", "alpha_1_per_m", "n_vg", "Ks_m_per_d",
              "rho_b_kg_per_m3")
    for m in cfg.materials[1:]:
        for f_name in fields:
            if getattr(m, f_name) != getattr(ref, f_name):
                raise ValueError(
                    f"u0 is not uniform: {m.name}.{f_name}="
                    f"{getattr(m, f_name)!r} != {ref.name}.{f_name}="
                    f"{getattr(ref, f_name)!r}. The exact-identity argument "
                    "requires one column, not three."
                )
    for m in cfg.materials:
        for s in cfg.solutes:
            if m.kd_L_per_kg[s] != 0.0:
                raise ValueError(
                    f"u0 Kd[{m.name},{s}] = {m.kd_L_per_kg[s]!r}, must be "
                    "exactly 0.0 (R = 1 is what makes V1 and V2 identical)."
                )
            if m.retardation(s) != 1.0:
                raise ValueError(f"u0 R[{m.name},{s}] != 1.0")
    h_max = cfg.domain_length_m + float(cfg.bc["top_flow"]["h_pond_m"])
    if cfg.bottom_head_m != h_max:
        raise ValueError(
            f"u0 bottom_head_m = {cfg.bottom_head_m!r}, expected the "
            f"fully-connected limit {h_max!r} (zero driving gradient)."
        )
    if float(grid.h_m.min()) < 0.0:
        raise ValueError(
            f"u0 initial head reaches {grid.h_m.min()!r} m < 0: the column is "
            "not saturated everywhere, so theta != theta_s and the identity "
            "argument does not hold."
        )
    for m in cfg.materials:
        sel = grid.mat == m.index
        if not (grid.theta_ic[sel] == m.theta_s).all():
            raise ValueError(
                f"u0 theta(h(z,0)) != theta_s in {m.name} "
                f"(range {grid.theta_ic[sel].min()!r}..{grid.theta_ic[sel].max()!r},"
                f" theta_s = {m.theta_s!r})"
            )
    return (f"u0: 3 materials identical in {len(fields)} parameters, all "
            f"{cfg.n_materials * cfg.n_solutes} Kd exactly 0.0, R == 1.0, "
            f"h_bot = {cfg.bottom_head_m!r} m (zero gradient), h in "
            f"[{grid.h_m.min():g}, {grid.h_m.max():g}] m >= 0 and theta == "
            f"theta_s = {cfg.materials[0].theta_s!r} at all {grid.n_nodes} nodes")


# =============================================================================
# Self-validation of a written file (engine never invoked)
# =============================================================================

def validate_file(path: Path):
    """Load, build the grid, write the engine inputs to a temp dir, run the checks.

    Returns
    -------
    (cfg, grid, summary, error)
        ``error`` is ``None`` on success, otherwise the exception message. A
        gating failure raises ``SelfValidationError`` inside
        ``run_self_validation``; it is caught here so that one bad file does not
        hide the remaining eleven.
    """
    from e1 import checks as e1checks, config as e1config, grid as e1grid, writers

    cfg = e1config.load_config(path)
    grid = e1grid.build_grid(cfg)
    with tempfile.TemporaryDirectory(prefix="e1_v12_selfval_") as tmp:
        written = writers.write_all_inputs(cfg, grid, Path(tmp))
        try:
            results = e1checks.run_self_validation(cfg, grid,
                                                   written["PROFILE.DAT"])
        except e1checks.SelfValidationError as exc:
            return cfg, grid, None, str(exc)
    return cfg, grid, e1checks.summarize_self_validation(results), None


# =============================================================================
# Driver
# =============================================================================

def main(argv: t.Optional[t.List[str]] = None) -> int:
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out-dir", default=str(OUT_DIR),
                   help="output directory (default: config/v12)")
    p.add_argument("--pair", nargs="+", choices=list(PAIRS), default=list(PAIRS),
                   help="restrict to these pairs (default: all six)")
    p.add_argument("--variant", nargs="+", choices=VARIANTS, default=VARIANTS,
                   help="restrict to these variants (default: v1 v2)")
    p.add_argument("--force", action="store_true",
                   help="overwrite existing files (refused without it)")
    args = p.parse_args(argv)

    import yaml

    s0_text = S0_CONFIG.read_text(encoding="utf-8")
    base = yaml.safe_load(s0_text)
    assert_base_shape(s0_text, base)

    # Cross-check the derived site quantities once, before any file is written.
    probe = build_scenario_numbers(PAIRS["s0"], "v1", base)
    gate_cross_check(probe)
    gate_base_kd_eff(probe["w_i"],
                     {c: {i: float(base["transport"]["kd_L_per_kg"][c][i])
                          for i in METALS} for c in KD_CLASSES})
    print(f"[v12] cross-check OK: sum K = {probe['sum_k']!r}, "
          f"Kd_eff = {XCHECK_KD_EFF['sand']!r} (sand) / "
          f"{XCHECK_KD_EFF['organic']!r} (organic) L/kg")

    out_dir = Path(args.out_dir)
    targets = [(PAIRS[pk], v) for pk in args.pair for v in args.variant]
    paths = {(pair.key, v): out_dir / f"e1_v12_{pair.key}_{v}.yaml"
             for pair, v in targets}

    existing = sorted(str(p_) for p_ in paths.values() if p_.exists())
    if existing and not args.force:
        print("[v12] REFUSING to overwrite existing file(s); pass --force:")
        for e in existing:
            print(f"         {e}")
        return 2

    out_dir.mkdir(parents=True, exist_ok=True)

    rows, failures, notes = [], [], []
    for pair, variant in targets:
        path = paths[(pair.key, variant)]
        text = render_config(s0_text, base, pair, variant)

        # Generator-side gate against the document, before the file exists.
        if variant == "v1" and pair.key in ("s0", "s0leg"):
            notes.append(gate_s0_reproduces_document(
                build_scenario_numbers(pair, variant, base), base, pair.key))

        path.write_text(text, encoding="utf-8")

        cfg, grid, summary, error = validate_file(path)
        if error is None and pair.uniform_hydraulics:
            notes.append(gate_u0_uniform(cfg, grid))

        if error is not None:
            failures.append((path.name, error))
            rows.append((pair.key, variant, "?", "?", "-", "-", "GATING FAILURE"))
            continue
        rows.append((
            pair.key, variant, str(cfg.n_solutes), cfg.solute_ic_mode,
            str(summary["total"]),
            f"{summary['gating_passed']}/{summary['gating_total']}",
            ", ".join(summary["reported_failures"]) or "none",
        ))

    hdr = ("pair", "var", "ns", "solute_ic_mode", "checks", "gating",
           "non-gating failures (reported, not blocking)")
    widths = [max(len(hdr[i]), max((len(r[i]) for r in rows), default=0))
              for i in range(len(hdr))]
    print()
    print(f"[v12] wrote {len(rows)} config(s) to "
          f"{out_dir.relative_to(PROJECT_ROOT) if out_dir.is_relative_to(PROJECT_ROOT) else out_dir}")
    print("  " + "  ".join(h.ljust(w) for h, w in zip(hdr, widths)))
    print("  " + "  ".join("-" * w for w in widths))
    for r in rows:
        print("  " + "  ".join(c.ljust(w) for c, w in zip(r, widths)))

    if notes:
        print()
        for n in notes:
            print(f"[v12] gate: {n}")

    if failures:
        print()
        for name, err in failures:
            print(f"[v12] FAILED {name}:\n{err}")
        print(f"[v12] {len(failures)}/{len(targets)} config(s) failed "
              "self-validation.")
        return 1

    print()
    print(f"[v12] all {len(targets)} config(s) load, build a grid, write engine "
          "inputs and pass self-validation with ZERO gating failures. "
          "The engine was never invoked.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
