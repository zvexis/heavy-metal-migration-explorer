"""Config loading for the E1 HYDRUS-1D scenarios.

Reads a scenario YAML (e.g. ``config/e1_s0.yaml``) and exposes it as a
typed :class:`E1Config`. All physical values are taken verbatim from the
YAML (itself a verbatim transcription of model_description.tex Section 10);
this module performs only unit bookkeeping (kg/m3 -> g/cm3) and lookups
(resolving each material's Kd from the sand/organic tables), never
introduces new physical assumptions.
"""

from __future__ import annotations

import math
import typing as t
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import yaml


@dataclass(frozen=True)
class Material:
    """One soil material (layer) of the E1 column.

    Parameters
    ----------
    index : int
        1-based material index, top-to-bottom (HYDRUS ``Mat`` number).
    name : str
        Material name (``"sludge"``, ``"peat"`` or ``"sand"``).
    z_top_m, z_bottom_m : float
        Layer interval, depth in metres positive downward from the sludge
        top (tab:e1-geom).
    theta_r, theta_s : float
        Residual / saturated volumetric water content [-] (tab:e1-hydro).
    alpha_1_per_m, n_vg : float
        Van Genuchten shape parameters (tab:e1-hydro).
    Ks_m_per_d : float
        Saturated hydraulic conductivity [m/d] (tab:e1-hydro).
    rho_b_kg_per_m3 : float
        Bulk density [kg/m3] (tab:e1-hydro).
    kd_L_per_kg : dict[str, float]
        Distribution coefficient per solute [L/kg] == [cm3/g], already the
        value HYDRUS-1D's ``ks`` field expects (tab:e1-R).
    """

    index: int
    name: str
    z_top_m: float
    z_bottom_m: float
    theta_r: float
    theta_s: float
    alpha_1_per_m: float
    n_vg: float
    Ks_m_per_d: float
    rho_b_kg_per_m3: float
    kd_L_per_kg: t.Dict[str, float]

    @property
    def rho_b_g_per_cm3(self) -> float:
        """Bulk density in g/cm3, the unit HYDRUS-1D's solute block expects."""
        return self.rho_b_kg_per_m3 / 1000.0

    @property
    def thickness_m(self) -> float:
        return self.z_bottom_m - self.z_top_m

    def theta_at_h(self, h_m):
        """Van Genuchten water content theta(h), the curve SELECTOR.IN declares.

        theta(h) = theta_r + (theta_s - theta_r) / (1 + |alpha*h|^n)^m,  m = 1 - 1/n,
        saturated (theta_s) for h >= 0. Uses exactly the ``theta_r``, ``theta_s``,
        ``alpha_1_per_m`` and ``n_vg`` that :func:`e1.writers.write_selector_in`
        writes into Block B, so this is the same retention curve the solver was
        given -- not an independent parameterisation. The Mualem ``l`` is not
        needed: it enters K(h), not theta(h).

        Parameters
        ----------
        h_m : float or ndarray
            Pressure head [m]. Negative in the unsaturated zone.

        Returns
        -------
        float or ndarray
            Volumetric water content [-], matching the shape of ``h_m``.

        Notes
        -----
        The engine does NOT evaluate this analytically. SELECTOR.IN Block B
        carries ``ha hb = 1e-06 10000.0``, the bounds of an internal
        interpolation table, and HYDRUS reads theta off that table. Measured on
        the S0 hydrostatic initial condition, analytic minus engine theta reaches
        2.14e-03 (236 of 251 nodes exceed 5e-5, the f6.4 print quantum of
        NOD_INF.OUT). Propagated into the Zd index that residual is at most
        5.2e-04, which sits below the concentration print floor, so it is
        reported by :func:`e1.index.print_floor` rather than corrected here.
        Re-implementing the table would buy nothing observable.
        """
        h = np.asarray(h_m, dtype=float)
        m_exp = 1.0 - 1.0 / self.n_vg
        se = (1.0 + np.abs(self.alpha_1_per_m * h) ** self.n_vg) ** (-m_exp)
        theta = self.theta_r + (self.theta_s - self.theta_r) * np.where(h < 0.0, se, 1.0)
        return theta if theta.ndim else float(theta)

    def retardation(self, solute: str) -> float:
        """Retardation factor R = 1 + rho_b[g/cm3]*Kd[cm3/g]/theta_s (dimensionless).

        This is the exact formula HYDRUS-1D's solute block realizes
        internally (bulk density in g/cm3, ``ks`` in cm3/g, independent of
        the length unit used elsewhere), empirically verified in the prior
        benchmark session and re-verified analytically against tab:e1-R
        (see :mod:`e1.checks`).
        """
        return 1.0 + self.rho_b_g_per_cm3 * self.kd_L_per_kg[solute] / self.theta_s

    def aqueous_ic_mg_per_L(self, c_solid_mg_per_kg, solute: str, theta=None):
        """Aqueous-equivalent concentration from a solid-phase value (eq. e1-aqconv).

        C_aq [mg/L] = rho_b[kg/m3] * C_solid[mg/kg] * 1e-3
                      / (theta + rho_b[kg/m3] * Kd[m3/kg])

        Parameters
        ----------
        c_solid_mg_per_kg : float or ndarray
            Total solid-phase concentration C* or background Cb [mg/kg].
        solute : str
            Solute symbol (e.g. ``"Cr"``).
        theta : float or ndarray, optional
            Water content the partition is evaluated at. Defaults to ``theta_s``,
            which is the value tab:e1-aqic was printed with and therefore the
            legacy behaviour (``solute_ic_mode: back_converted_theta_s``).

            Pass ``theta_at_h(h(z,0))`` for ``back_converted_theta_ic``. Doing so
            makes Zd(z,0) land exactly on the pristine reference at every node,
            because the same theta then cancels against eq. zd-total -- see
            :meth:`total_from_aqueous` and ledger defect D19. Evaluating the
            back-conversion at one theta and the index at another is precisely
            the defect.

        Returns
        -------
        float or ndarray
            Aqueous-equivalent concentration [mg/L] == [g/m3].
        """
        kd_m3_per_kg = self.kd_L_per_kg[solute] * 1.0e-3
        rho_b = self.rho_b_kg_per_m3
        theta_used = self.theta_s if theta is None else theta
        denom = theta_used + rho_b * kd_m3_per_kg
        return rho_b * c_solid_mg_per_kg * 1.0e-3 / denom

    def total_from_aqueous(self, c_aq_mg_per_L, solute: str, theta):
        """Solid-phase total from an aqueous concentration (eq. zd-total).

        C_tot [mg/kg] = (1000*theta/rho_b[kg/m3] + Kd[L/kg]) * C_aq[mg/L]

        The exact algebraic inverse of :meth:`aqueous_ic_mg_per_L` **at the same
        theta**, and deliberately placed next to it so that an edit to either is
        visibly beside the other. This is the conversion the Zd index is built
        from, and the one eq. zd-total states with theta(z,t) rather than theta_s.

        Parameters
        ----------
        c_aq_mg_per_L : float or ndarray
            Aqueous concentration [mg/L].
        solute : str
            Solute symbol.
        theta : float or ndarray
            Water content to evaluate at. Required, never defaulted: the whole
            point of defect D19 is that silently assuming theta_s here is wrong.

        Returns
        -------
        float or ndarray
            Total solid-phase concentration [mg/kg].
        """
        bracket = 1000.0 * np.asarray(theta, dtype=float) / self.rho_b_kg_per_m3 \
            + self.kd_L_per_kg[solute]
        result = bracket * c_aq_mg_per_L
        return result if np.ndim(result) else float(result)


#: How ``initial_conditions.solute_solid_phase_mg_per_kg`` becomes the PROFILE.DAT
#: ``Conc`` columns. Realised by :func:`e1.grid.build_grid`; each mode has a
#: matching arm in :func:`e1.checks.check_solute_ic`. Add to both, or not at all.
#:
#:   back_converted_theta_s   eq. e1-aqconv at theta = theta_s. The pre-2026-08-05
#:                            behaviour and the default when the key is absent, so
#:                            every archival config regenerates byte-identically.
#:                            Carries defect D19.
#:   back_converted_theta_ic  eq. e1-aqconv at theta = theta(h(z,0)). Puts Zd(z,0)
#:                            exactly on the pristine reference. Fixes D19.
#:   direct_field_value       no conversion; the configured number IS C(z,0). This
#:                            is Variant 2's [I2], where the transported field S is
#:                            dimensionless and already background-normalised, so
#:                            passing it through a mg/kg -> mg/L partition would be
#:                            meaningless.
IMPLEMENTED_SOLUTE_IC_MODES = (
    "back_converted_theta_s",
    "back_converted_theta_ic",
    "direct_field_value",
)

DEFAULT_SOLUTE_IC_MODE = "back_converted_theta_s"

#: Keys admitted under ``initial_conditions``. Bounded strict-key validation is
#: applied to this block only (all 30 pre-2026-08-05 configs carry exactly the
#: first three, verified). Rationale: ``load_config`` otherwise ignores unknown
#: keys silently, so a typo in ``solute_ic_mode`` would quietly reselect the
#: defective legacy mode -- the same failure class as ledger defect D9.
_INITIAL_CONDITIONS_KEYS = frozenset({
    "flow",
    "solute_solid_phase_mg_per_kg",
    "aqueous_expected_mg_per_L",
    "solute_ic_mode",
})

#: The ``physics:`` block: structural engine flags exposed to configuration.
#:
#: Ledger D8 recommends exposing ``lTemp``, ``lEquil`` and ``lTort``. Only
#: ``lTort`` is implementable, and the other two are deliberately NOT settable
#: keys. This is a correction to D8, not an omission:
#:
#: * ``lEquil`` is not a configuration input at all. ``INPUT.FOR:1317`` sets
#:   ``lEquil=.true.`` unconditionally on entry to ``ChemIn``, and
#:   ``INPUT.FOR:1321`` then overrides it:
#:       ``if(ChPar(3,M).lt.1..or.ChPar(4,M).gt.0..or.lBact) lEquil=.false.``
#:   The Block-A value written in SELECTOR.IN is discarded in BOTH directions.
#:   A key for it would look like a control, be inert, and -- worse -- let a
#:   gating check certify a statement the engine never honours. That is a
#:   manufactured false certification, so instead
#:   :func:`e1.checks.check_engine_effective_lequil` recomputes the engine's
#:   effective value from the numbers actually emitted and asserts it is True.
#: * ``lTemp`` has exactly one legal value here. Setting it true makes
#:   ``HYDRUS.FOR:268`` call ``TempIn``, which reads a Block D (heat-transport
#:   parameters) that :func:`e1.writers.write_selector_in` does not emit; the
#:   engine would consume the solute block as heat parameters. A key whose only
#:   legal value is its default is not a control, so it stays hardcoded and
#:   :func:`e1.checks.check_selector_isothermal` pins it.
#: * ``lTort`` IS a genuine choice: ``INPUT.FOR:1296`` reads it and
#:   ``SOLUTE.FOR:1034-1049`` applies the tortuosity correction only when it is
#:   true (otherwise ``TauW = TauG = 1``). This is the ledger D1 neighbourhood.
#:
#: The default is read off the archived SELECTOR.IN, not chosen: line 41 of
#: ``runs/S0/20260730T102612Z/SELECTOR.IN`` is
#: ``0.5 f f f 0.0 0.0 0 2.0 5 t 0 f 16`` and token 10 is ``t``.
PHYSICS_DEFAULTS = {"lTort": True}

#: Canonical YAML key for the first-order decay constant, renamed 2026-08-12
#: (ledger D2). The name carries the phase because the value only reaches
#: ChPar(jjj+11) == engine ``SinkL1``, which multiplies the water content
#: (SOLUTE.FOR:690): it decays the DISSOLVED phase and nothing else. A key
#: called ``decay_lambda_per_d`` that behaves this way is a trap, so the old
#: name is deprecated.
DECAY_KEY = "decay_lambda_dissolved_per_d"

#: Pre-2026-08-12 spelling. Still accepted, and it has to be: all 30 gated
#: configs and all 24 under ``config/v12/`` are archival artefacts that carry it
#: and must keep loading byte-identically. Both spellings at once is an error.
DECAY_KEY_LEGACY = "decay_lambda_per_d"

#: Opt-in required before a nonzero decay constant is allowed through.
DECAY_OPT_IN_KEY = "enable_first_order_decay"

#: Value of ``boundary_conditions.top_solute.cTop_atmosph_mg_per_L`` when the
#: key is absent: 0.0, i.e. exactly what ``writers.write_atmosph_in`` hardcoded
#: before 2026-08-12, so every archival config regenerates byte-identically.
ATMOSPH_CTOP_DEFAULT = 0.0

#: Keys admitted under ``boundary_conditions.top_solute``. Same bounded
#: strict-key pattern, and the same reason: ``cTop_atmosph_mg_per_L`` (ledger
#: D10) is optional and defaults to 0.0, so a typo in it would silently keep the
#: pre-2026-08-12 hardcoded influent concentration instead of failing.
#: Verified: all 30 gated and all 24 config/v12 configs carry exactly
#: ``{type, cTop_mg_per_L}``.
_TOP_SOLUTE_KEYS = frozenset({"type", "cTop_mg_per_L", "cTop_atmosph_mg_per_L"})

#: Keys admitted under ``boundary_conditions.bottom_solute``. Exactly one, and
#: the omission of ``cBot_mg_per_L`` is the whole point:
#: ``writers.write_selector_in`` hardcodes cBot = 0.0, so a config that carried
#: that key would have it read by nobody -- ledger defect D9 rebuilt on the
#: bottom boundary. Without this check the key would be accepted and ignored,
#: and the load-time refusal message for the unimplemented boundary types would
#: be inviting the user to create exactly that orphan. Verified: all 65 configs
#: under ``config/`` and all 56 archived ``config_used.yaml`` carry exactly
#: ``{type}``.
_BOTTOM_SOLUTE_KEYS = frozenset({"type"})

#: Keys admitted under ``transport``. Both decay spellings appear because
#: ``DECAY_KEY_LEGACY`` is still accepted (never both at once -- that is a
#: separate error above). Same bounded strict-key rationale: a misspelt
#: ``dispersivity_L_m`` or ``kd_L_per_kg`` raises a KeyError anyway, but a
#: misspelt ``decay_lambda_dissolved_per_d`` would be silently ignored while
#: the correctly-spelt key still had to be present, and any other junk key
#: would read as a control that does nothing. Verified: the union over all 65
#: configs under ``config/`` and all 56 archived ``config_used.yaml`` is a
#: subset of this set.
_TRANSPORT_KEYS = frozenset({
    "dispersivity_L_m",
    "diffusion_free_water_m2_per_d",
    "kd_L_per_kg",
    DECAY_KEY,
    DECAY_KEY_LEGACY,
    DECAY_OPT_IN_KEY,
})

#: ``boundary_conditions.top_solute.type`` -> SELECTOR.IN ``kTopCh`` (ledger D9).
#: Codes from the HYDRUS-1D 4.08 manual Table 12.6 (p.200), cross-checked against
#: the engine branches: kTopCh>0 -> Dirichlet ``D(N)=1, F(N)=cTop`` (SOLUTE.FOR:905),
#: kTopCh<=0 -> third type with ``F(N) -= v*cTop`` on inflow (SOLUTE.FOR:880, 915),
#: kTopCh=-2 -> additionally a stagnant boundary layer (SOLUTE.FOR:883, 916).
K_TOP_CH_CODES = {"dirichlet": 1, "cauchy": -1, "volatile_stagnant_layer": -2}

#: ``boundary_conditions.bottom_solute.type`` -> SELECTOR.IN ``kBotCh``. Same table;
#: kBotCh=1 -> ``F(1)=cBot`` (SOLUTE.FOR:806), kBotCh=0 -> ``D(1)=-1, E(1)=1, F(1)=0``
#: i.e. zero concentration gradient (SOLUTE.FOR:823-827), kBotCh=-1 -> third type
#: with ``F(1) += epsi*cBot*v`` on inflow (SOLUTE.FOR:792, 814).
K_BOT_CH_CODES = {"dirichlet": 1, "zero_gradient": 0, "cauchy": -1}

#: Which ``top_solute.type`` values ``writers.write_selector_in`` can actually
#: honour. ``volatile_stagnant_layer`` (kTopCh=-2) is excluded because
#: INPUT.FOR:1397-1400 then reads an extra ``dSurf, cAtm`` record pair that the
#: writer does not emit; the engine would consume the ``tPulse`` block instead.
IMPLEMENTED_TOP_SOLUTE_TYPES = frozenset({"dirichlet", "cauchy"})

#: Which ``bottom_solute.type`` values are safe with the CURRENT writer.
#: ``writers.write_selector_in`` hardcodes ``cBot = 0.0`` for every solute, and
#: both other codes read that value: kBotCh=1 prescribes ``F(1)=cBot``
#: (SOLUTE.FOR:806) and kBotCh=-1 adds ``epsi*cBot*v`` on inflow (SOLUTE.FOR:814).
#: Accepting them would therefore silently impose c=0 at the bottom boundary.
#: Only kBotCh=0 ignores cBot entirely, so only that value is admitted; the
#: others raise at load time and name the key that would have to exist first.
IMPLEMENTED_BOTTOM_SOLUTE_TYPES = frozenset({"zero_gradient"})


#: Top-level keys admitted in a scenario YAML. Bounded strict-key validation,
#: the same idiom as ``_TRANSPORT_KEYS`` / ``_INITIAL_CONDITIONS_KEYS``, applied
#: at the TOP level for the first time (ledger D39). Until 2026-08-13
#: ``load_config`` performed no top-level check at all, so an unknown block was
#: accepted and ignored -- and the five scenario stubs, whose entire content is
#: unknown blocks, failed with a bare ``KeyError: 'solutes'`` that named neither
#: the file nor the reason. Verified 2026-08-13: the union of top-level keys over
#: the 65 live configs under ``config/`` and the 56 archived
#: ``runs/**/config_used.yaml`` is exactly this set minus ``physics``, plus the
#: four stub-only keys. ``physics`` became settable on 2026-08-13 and is now
#: carried explicitly by ``config/e1_s0.yaml`` (``lTort: true``, its default), so
#: the byte-identity gate exercises the block rather than a skipped code path.
_CONFIG_KEYS = frozenset({
    "scenario_id", "description", "solutes", "geometry", "grid", "hydraulic",
    "transport", "r_expected", "initial_conditions", "boundary_conditions",
    "time", "solver", "physics", "engine", "provenance", "pseudo_solute",
})

#: Keys that mark a file as a scenario STUB rather than a runnable config.
#: ``base_scenario`` and ``override`` are resolved by NOTHING in this module and
#: deliberately never will be -- see the refusal message in :func:`load_config`.
_STUB_KEYS = ("base_scenario", "override", "status")

#: Relative tolerance for the load-time recomputation guards on the self-check
#: expectation tables ``r_expected`` and
#: ``initial_conditions.aqueous_expected_mg_per_L``. 0.01, the same number
#: ``checks.check_retardation`` and ``checks.check_solute_ic`` use, imported by
#: them from here so the loader guard and the reported check cannot drift apart:
#: tab:e1-R prints R to 2-3 significant figures and tab:e1-aqic to 3, so up to
#: ~0.5% of any deviation is the document's own rounding.
#:
#: MEASURED 2026-08-13 over all 116 loadable configs (65 live + 56 archived):
#: the worst |recomputed - stored|/stored is 3.309e-03 for ``r_expected`` and
#: 1.992e-03 for ``aqueous_expected_mg_per_L``, both on
#: ``config/a13/e1_a13_k0000_dt.yaml``. Every existing config passes with a
#: factor of three to spare.
EXPECTATION_RTOL = 0.01

#: Relative tolerance for the exactly-derived grid expectations
#: (``grid_peclet_*_expected`` is dz/alpha_L and nothing else). Measured over the
#: same 116 files the worst deviation is 1.388e-16 -- pure binary rounding -- so
#: 1e-9 is loose by seven orders of magnitude and still refuses a stale value.
DERIVED_RTOL = 1.0e-9


def _validate_derived_expectations(
    path: Path,
    raw: dict,
    materials: t.List[Material],
    solutes: t.List[str],
    ic: dict,
    ic_is_back_converted: bool,
) -> None:
    """Refuse a config whose self-check expectation tables do not describe it.

    THE FAILURE THIS CLOSES (ledger D39). ``r_expected`` and
    ``initial_conditions.aqueous_expected_mg_per_L`` are not simulation inputs.
    They are the TARGETS that :func:`e1.checks.check_retardation` and
    :func:`e1.checks.check_solute_ic` compare this config's own physics against,
    and they are therefore FUNCTIONS of ``hydraulic.materials`` (rho_b, theta_s),
    ``transport.kd_L_per_kg`` and
    ``initial_conditions.solute_solid_phase_mg_per_kg``. A scenario that changes
    any of those and keeps the baseline's tables compares a correct run against
    the wrong reference.

    MEASURED 2026-08-13 on a deep-merge promotion of the five stubs onto
    ``config/e1_s0.yaml``, expectation tables inherited unchanged:

    ==== ============================================= =======================
    S1   peat removed; the tables keep a ``peat`` row   NOTHING fails; the
         no material claims                             suite silently shrinks
                                                        159 -> 122 gating checks
    S2   Kd all-low; r_expected off by up to 92.8%,     31 gating checks fail
         aqueous_expected by up to 1287%
    S3   Kd all-high; off by up to 1641% and 94.3%      30 gating checks fail
    S4   T_pond only; tables unaffected                 168 checks, correct
    S5   sludge Ks only; tables unaffected              168 checks, correct
    ==== ============================================= =======================

    S1 is the case this function exists for, and it is the dangerous one: S2 and
    S3 already fail loudly, but only inside ``run_self_validation`` -- after the
    grid is built and the engine inputs are written, and only if the caller runs
    the checks at all. S1 fails nowhere, because ``check_retardation`` iterates
    over ``cfg.materials`` and never looks at the orphaned ``peat`` row.
    Requiring the key SETS to be EQUAL, not merely to cover the materials in use,
    turns an unconsumed expectation into an error and makes that silence
    impossible.

    WHAT THIS GUARANTEE IS NOT. The comparison is relative at
    :data:`EXPECTATION_RTOL` = 1%, because that is the precision the document
    prints the tables at. A physics change SMALLER than 1% leaves a stale table
    admissible. That is a real limit, stated rather than papered over: within 1%
    the stored table is still a true statement about the config, so nothing false
    is certified -- but the table has stopped being independent evidence at that
    scale. Comparing at the printed precision of each stored literal would be
    tighter; it is not done because ``yaml.safe_load`` discards the literal text
    (``1.10e3`` and ``1100.0`` arrive as the same float) and the corpus mixes
    hand-transcribed 3 s.f. entries with generated 6 s.f. ones.

    Parameters
    ----------
    path : Path
        Config path, quoted in every message so a failure names its file.
    raw : dict
        The parsed YAML.
    materials : list[Material]
        Materials already built by :func:`load_config`, in geometry order.
    solutes : list[str]
        Transported solute list.
    ic : dict
        ``raw["initial_conditions"]``.
    ic_is_back_converted : bool
        Whether the solute IC goes through the mg/kg -> mg/L partition, i.e.
        whether ``aqueous_expected_mg_per_L`` applies at all.

    Raises
    ------
    ValueError
        If any expectation table is missing, is present when it must not be,
        names a different material or solute set than the config, or disagrees
        with the value recomputed from the config's own blocks.
    """
    mat_names = [m.name for m in materials]
    solute_set = set(solutes)

    def _table(block: dict, label: str, value_of, rtol: float) -> None:
        if set(block) != set(mat_names):
            raise ValueError(
                f"{path.name}: {label} names materials {sorted(block)} but the "
                f"geometry defines {sorted(mat_names)}. The two sets must be "
                "EQUAL, not merely overlapping: an extra row is an expectation "
                "no check ever reads (measured 2026-08-13, a peat row left in "
                "an S1 config drops the gating suite from 159 checks to 122 "
                "with no failure), and a missing row is a KeyError deep inside "
                "checks.py. Recompute the table for THIS scenario."
            )
        for m in materials:
            row = block[m.name]
            if set(row) != solute_set:
                raise ValueError(
                    f"{path.name}: {label}[{m.name}] names solutes "
                    f"{sorted(row)} but the config transports {sorted(solutes)}."
                )
            for s in solutes:
                target = float(row[s])
                if not math.isfinite(target) or target == 0.0:
                    raise ValueError(
                        f"{path.name}: {label}[{m.name}][{s}] = {target!r} is "
                        "not a usable comparison target (finite and nonzero "
                        "required)."
                    )
                computed = float(value_of(m, s))
                rel = abs(computed - target) / abs(target)
                if rel > rtol:
                    raise ValueError(
                        f"{path.name}: {label}[{m.name}][{s}] = {target!r} does "
                        f"not describe this config. Recomputed from its own "
                        f"blocks: {computed!r} (rel.err {rel:.3%} > "
                        f"{rtol:.3%}).\n"
                        "  This table is a SELF-CHECK TARGET, not an input. It "
                        "is a function of hydraulic.materials (rho_b, theta_s), "
                        "transport.kd_L_per_kg and, for the aqueous table, "
                        "initial_conditions.solute_solid_phase_mg_per_kg. A "
                        "value inherited from another scenario makes checks.py "
                        "compare a correct run against the wrong reference "
                        "(ledger D39). Regenerate the config with its "
                        "generator rather than editing this number."
                    )

    # --- material-keyed blocks must name EXACTLY the configured materials ----
    # load_config reaches hydraulic.materials[name] and kd_L_per_kg[class] by
    # lookup, so a block for a material the geometry no longer contains is read
    # by nobody and reported by nobody: the same unconsumed-expectation failure
    # as an orphaned r_expected row, one level earlier. Verified 2026-08-13: all
    # 116 loadable configs already satisfy both equalities exactly.
    hydro_names = set(raw["hydraulic"]["materials"])
    if hydro_names != set(mat_names):
        raise ValueError(
            f"{path.name}: hydraulic.materials names {sorted(hydro_names)} but "
            f"the geometry defines {sorted(mat_names)}. Every hydraulic block "
            "must belong to a material that exists, and every material must "
            "have one; a leftover block is silently unread (S1 removes the peat "
            "LAYER, so it must remove the peat HYDRAULICS too)."
        )
    kd_classes_used = {("sand" if n == "sand" else "organic") for n in mat_names}
    kd_classes = set(raw["transport"]["kd_L_per_kg"])
    if kd_classes != kd_classes_used:
        raise ValueError(
            f"{path.name}: transport.kd_L_per_kg defines classes "
            f"{sorted(kd_classes)} but the configured materials use "
            f"{sorted(kd_classes_used)} (the name-based rule of load_config: "
            "'sand' -> sand class, everything else -> organic)."
        )

    # --- r_expected: required in every scenario, V1 and V2 alike -------------
    if "r_expected" not in raw:
        raise ValueError(
            f"{path.name}: r_expected is missing. It is required, not optional: "
            "checks.check_retardation reads cfg.raw['r_expected'] "
            "unconditionally, and it is the only comparison in the suite that "
            "ties R = 1 + rho_b*Kd/theta_s to the model document (tab:e1-R). "
            "Verified 2026-08-13: all 116 loadable configs carry it."
        )
    _table(raw["r_expected"], "r_expected",
           lambda m, s: m.retardation(s), EXPECTATION_RTOL)

    # --- aqueous_expected_mg_per_L: required iff the IC is back-converted ----
    aq = ic.get("aqueous_expected_mg_per_L")
    if ic_is_back_converted:
        if aq is None:
            raise ValueError(
                f"{path.name}: initial_conditions.aqueous_expected_mg_per_L is "
                "required in a back-converted solute_ic_mode -- it is the only "
                "comparison that anchors the initial concentrations to "
                "tab:e1-aqic. checks.check_solute_ic already raises on this; "
                "the refusal is moved to load time so that it cannot depend on "
                "the caller running the checks."
            )
        _c0 = ic["solute_solid_phase_mg_per_kg"]["sludge_C0star"]
        _cb = ic["solute_solid_phase_mg_per_kg"]["background_Cb"]
        _table(
            aq, "initial_conditions.aqueous_expected_mg_per_L",
            lambda m, s: m.aqueous_ic_mg_per_L(
                float(_c0[s] if m.name == "sludge" else _cb[s]), s),
            EXPECTATION_RTOL,
        )
    elif aq is not None:
        raise ValueError(
            f"{path.name}: initial_conditions.aqueous_expected_mg_per_L is "
            "present with solute_ic_mode='direct_field_value', which performs "
            "no mg/kg -> mg/L partition. checks.check_solute_ic ignores the "
            "table entirely in that mode, so it would sit in the file as an "
            "expectation nothing reads -- the same unconsumed-expectation "
            "failure the material-set rule above exists to stop. Delete it. "
            "Verified 2026-08-13: all 28 direct_field_value configs already do."
        )

    # --- grid: three quantities that are DERIVED, not chosen -----------------
    grid = raw["grid"]
    dz_f = float(grid["dz_fine_m"])
    dz_c = float(grid["dz_coarse_m"])
    z_sw = float(grid["fine_to_coarse_depth_m"])
    l_dom = float(raw["geometry"]["domain_length_m"])
    n_nodes = round(z_sw / dz_f) + round((l_dom - z_sw) / dz_c) + 1
    if int(grid["expected_node_count"]) != n_nodes:
        raise ValueError(
            f"{path.name}: grid.expected_node_count = "
            f"{grid['expected_node_count']} but the configured spacings give "
            f"{n_nodes} nodes (round({z_sw}/{dz_f}) + round(({l_dom}-{z_sw})/"
            f"{dz_c}) + 1). grid.build_grid raises on this too, but only when "
            "it is called; a stale node count must not survive a plain load."
        )

    alpha_l = float(raw["transport"]["dispersivity_L_m"])
    for key, dz in (("grid_peclet_fine_expected", dz_f),
                    ("grid_peclet_coarse_expected", dz_c)):
        if key not in grid:
            raise ValueError(f"{path.name}: grid.{key} is missing.")
        target, computed = float(grid[key]), dz / alpha_l
        if abs(computed - target) > DERIVED_RTOL * abs(target):
            raise ValueError(
                f"{path.name}: grid.{key} = {target!r} but dz/alpha_L = "
                f"{computed!r}. Until 2026-08-13 these two numbers were "
                "interpolated into the message of "
                "checks.check_grid_peclet_and_courant (checks.py:557, 563) and "
                "compared to NOTHING, so a stale value was printed as an "
                "expectation while the check silently tested only Pe <= 2. They "
                "are derived quantities and are now treated as such."
            )

    obs_abs = [float(x) for x in grid["obs_absolute_depths_m"]]
    obs_below = grid.get("obs_depths_below_surface_m")
    if obs_below is not None:
        z_interface = materials[0].z_bottom_m
        if len(obs_below) != len(obs_abs):
            raise ValueError(
                f"{path.name}: grid.obs_depths_below_surface_m has "
                f"{len(obs_below)} entries and obs_absolute_depths_m has "
                f"{len(obs_abs)}."
            )
        for below, absolute in zip(obs_below, obs_abs):
            if abs((z_interface + float(below)) - absolute) > 1.0e-12:
                raise ValueError(
                    f"{path.name}: grid.obs_depths_below_surface_m entry "
                    f"{below!r} plus the sludge-soil interface depth "
                    f"{z_interface!r} m gives {z_interface + float(below)!r} m, "
                    f"not the configured obs_absolute_depths_m entry "
                    f"{absolute!r} m. This key is read by no code, which is "
                    "exactly why it must be pinned: it is the human-readable "
                    "half of the pair, and in S0 it carries the comment 'all "
                    "four lie within the peaty-humic horizon' -- a statement "
                    "that stops being true the moment a scenario changes the "
                    "layering."
                )


@dataclass(frozen=True)
class IndexSpec:
    """How eq. zd-def is evaluated for one scenario.

    Both variants compute the same index, but from different transported
    quantities, so the mapping from solver output to Zd differs:

    * Variant 1 transports five aqueous metals; each is converted to a solid-phase
      total (``phase_map="total_from_aqueous"``) and divided by its own background
      ``C_b,i``.
    * Variant 2 transports one dimensionless pseudo-solute S already expressed in
      background units, so no conversion applies (``phase_map="identity"``,
      denominator 1) and [Z1] reduces the index to ``Zd = S - (n-1)``.

    Deriving both from one formula is deliberate, but be clear about what that
    does and does not buy. In Variant 1 ``denominators[s]`` IS ``background_Cb[s]``,
    so every term of ``reference_soil`` is ``x/x`` and the result is exactly 1.0
    for any background table, corrupt ones included -- it is a tautology, not a
    check. Only ``reference_sludge`` carries information there. In Variant 2 the
    denominator is 1.0 and ``reference_soil`` does depend on the configured
    ``background_Cb[S] == n``, but that relation is checked properly by
    ``checks.check_pseudo_solute``'s ``pseudo_ic[soil]``, not here.

    Attributes
    ----------
    n_metals : int
        ``n`` in eq. zd-def; the affine shift is ``n-1``. Five here (Mn excluded
        per Assumption ass:mn), and five for Variant 2 too -- the pseudo-solute
        stands in for five metals, it is not one metal.
    denominators : dict[str, float]
        Divisor per TRANSPORTED solute: ``C_b,i`` for Variant 1, ``1.0`` for the
        pseudo-solute.
    phase_map : str
        ``"total_from_aqueous"`` or ``"identity"``.
    reference_sludge, reference_soil : float
        Zd(z,0) implied by the configured solid-phase tables. 6.071752136752137
        and 1.0 for the E1 site data.
    """

    n_metals: int
    denominators: t.Dict[str, float]
    phase_map: str
    reference_sludge: float
    reference_soil: float


@dataclass(frozen=True)
class E1Config:
    """Typed view of one E1 scenario YAML config.

    Frequently-used physical quantities (materials, grid geometry,
    solutes) are exposed as typed attributes; less frequently touched
    blocks (boundary conditions, time stepping, solver flags) are kept as
    plain dicts (``bc``, ``time``, ``solver``) with the same key names as
    the YAML, to avoid duplicating the schema in two places. ``raw`` is
    the complete parsed YAML, used by :mod:`e1.checks` to reach the
    self-check target tables (``r_expected``, ``aqueous_expected``).

    Attributes
    ----------
    bottom_head_m : float
        Prescribed pressure head [m] at the domain bottom
        (``boundary_conditions.bottom_flow.h_m``), i.e. the Dirichlet
        value of the KodBot=+1 lower flow boundary. ``0.0`` reproduces
        the S0 baseline (water table exactly at ``z=domain_length_m``);
        a positive value raises the water table above the domain bottom
        and is the control variable of the A13 pond--groundwater
        connection sweep.

        Wiring note (defect D9 in PARAMETER_CONTROL_LEDGER.md): the
        engine does *not* read a bottom head from SELECTOR.IN when
        KodBot=+1. It takes it from the initial pressure head of the
        bottom node of PROFILE.DAT (``INPUT.FOR::NodInf`` line 351,
        ``hBot=hNew(1)``, internal node 1 = last PROFILE.DAT row). This
        key therefore reaches the solver through
        :func:`e1.grid.build_grid`, which builds the hydrostatic initial
        condition consistent with it. Before 2026-07-30 this key was
        parsed by nobody and the bottom head was implicitly hard-wired
        to 0 by the ``h = z - L_dom`` formula in ``grid.py``.
    """

    scenario_id: str
    description: str
    solutes: t.List[str]
    materials: t.List[Material]
    domain_length_m: float
    bottom_head_m: float
    dz_fine_m: float
    dz_coarse_m: float
    fine_to_coarse_depth_m: float
    expected_node_count: int
    obs_absolute_depths_m: t.List[float]
    dispersivity_L_m: float
    diffusion_free_water_m2_per_d: float
    decay_lambda_dissolved_per_d: float
    decay_opt_in: bool
    atmosph_cTop_mg_per_L: t.Dict[str, float]
    solid_phase_sludge_mg_per_kg: t.Dict[str, float]
    solid_phase_background_mg_per_kg: t.Dict[str, float]
    solute_ic_mode: str
    index: IndexSpec
    bc: dict
    time: dict
    solver: dict
    physics: dict
    engine_exe_relative: str
    config_path: Path
    raw: dict = field(repr=False)

    def material(self, name: str) -> Material:
        """Return the material with the given name (``"sludge"``/``"peat"``/``"sand"``)."""
        for m in self.materials:
            if m.name == name:
                return m
        raise KeyError(f"No material named {name!r} in scenario {self.scenario_id!r}")

    def material_at_depth(self, z_m: float, tol: float = 1.0e-9) -> Material:
        """Material occupying depth ``z_m``.

        Convention (documented modeling decision, physically immaterial at
        this grid resolution): a node exactly on a layer boundary is
        assigned to the *shallower* material, i.e. intervals are treated as
        closed on their lower (deeper) bound and open on their upper bound,
        ``material.z_top_m < z <= material.z_bottom_m`` (with the very top
        node ``z=0`` assigned to the first material).
        """
        for m in self.materials:
            if z_m <= m.z_bottom_m + tol:
                return m
        return self.materials[-1]

    @property
    def decay_lambda_per_d(self) -> float:
        """Deprecated alias of :attr:`decay_lambda_dissolved_per_d` (ledger D2).

        Kept so that readers outside this package -- currently
        ``scripts/param_scope_figure.py:661`` -- keep working across the rename.
        Prefer the explicit name: the value decays the dissolved phase only, so
        total mass decays at approximately lambda/R, not at lambda.
        """
        return self.decay_lambda_dissolved_per_d

    @property
    def n_materials(self) -> int:
        return len(self.materials)

    @property
    def n_solutes(self) -> int:
        return len(self.solutes)

    @property
    def ic_is_back_converted(self) -> bool:
        """Whether the solute IC goes through the mg/kg -> mg/L partition at all.

        False only for ``direct_field_value`` (Variant 2's [I2]).
        """
        return self.solute_ic_mode.startswith("back_converted")

    @property
    def ic_theta_basis(self) -> str:
        """Which theta the back-conversion uses: ``theta_s``, ``theta_ic`` or ``none``.

        Split out from :attr:`solute_ic_mode` so that consumers branch on the
        physical axis rather than on a string literal. ``none`` means the question
        does not arise because no conversion is performed.
        """
        return {
            "back_converted_theta_s": "theta_s",
            "back_converted_theta_ic": "theta_ic",
            "direct_field_value": "none",
        }[self.solute_ic_mode]


def _require_yaml_bool(dotted_key: str, value: object) -> bool:
    """Reject anything that is not a genuine YAML boolean.

    Single implementation, used by EVERY boolean config key, so the two call
    sites cannot drift apart. The hazard is Python truthiness, not YAML: a
    quoted scalar such as ``"false"`` or ``"no"`` is a non-empty ``str``, so
    ``bool("false") is True`` and a flag the author meant to switch OFF is
    silently switched ON. For an opt-in that guards a physical decision
    (``transport.enable_first_order_decay``) that failure mode is fail-open --
    the barrier disappears and every downstream check still reports PASS,
    because the emitted file agrees with the mis-parsed config.

    Parameters
    ----------
    dotted_key : str
        Fully-qualified key path, e.g. ``"transport.enable_first_order_decay"``,
        quoted verbatim in the error so the user can find it.
    value : object
        The raw YAML value.

    Returns
    -------
    bool
        ``value`` unchanged, once it is known to be a real ``bool``.

    Raises
    ------
    ValueError
        If ``value`` is not a ``bool``.
    """
    if not isinstance(value, bool):
        raise ValueError(
            f"{dotted_key} must be a YAML boolean (true/false), got {value!r}. "
            "A quoted string such as 'false' is truthy in Python and would "
            "silently flip the flag the other way."
        )
    return value


def load_config(path: Path | str) -> E1Config:
    """Load and validate one E1 scenario YAML config.

    Parameters
    ----------
    path : Path or str
        Path to a scenario YAML file (e.g. ``config/e1_s0.yaml``).

    Returns
    -------
    E1Config
        Typed configuration object.

    Raises
    ------
    FileNotFoundError
        If ``path`` does not exist.
    KeyError, ValueError
        If a required field is missing or inconsistent (e.g. a material
        referencing an undefined Kd class, or a non-monotonic geometry).
    """
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"E1 config not found: {path}")
    with path.open("r", encoding="utf-8") as fh:
        raw = yaml.safe_load(fh)

    # --- Is this a runnable config at all? (defect D39) -----------------------
    if not isinstance(raw, dict):
        raise ValueError(f"{path} does not parse to a YAML mapping.")
    _stub = [k for k in _STUB_KEYS if k in raw]
    if _stub:
        raise ValueError(
            f"{path.name} is a scenario STUB, not a runnable config: it carries "
            f"{_stub} instead of a full parameter set, and every key in "
            "_STUB_KEYS is resolved by NOTHING in this module.\n"
            "  THIS IS DELIBERATE, NOT AN OMISSION. `base_scenario` + "
            "`override` would let a scenario inherit the baseline's SELF-CHECK "
            "EXPECTATION TABLES -- r_expected and "
            "initial_conditions.aqueous_expected_mg_per_L -- which are "
            "functions of the very physics an override changes. Measured "
            "2026-08-13 on a deep-merge promotion of these five stubs: S2 would "
            "inherit retardation factors wrong by up to 92.8% and aqueous "
            "initial concentrations wrong by up to 1287%, and S1 would inherit "
            "a `peat` row no material claims, silently dropping the gating "
            "suite from 159 checks to 122 with nothing reported.\n"
            "  HOW TO PROCEED. Promote the stub to a standalone config whose "
            "derived tables are RECOMPUTED, with `python "
            "scripts/scen_make_configs.py --scenario "
            f"{raw.get('scenario_id', '<id>')}`, and run that file."
        )
    _unknown_top = sorted(set(raw) - _CONFIG_KEYS)
    if _unknown_top:
        raise ValueError(
            f"{path.name}: unknown top-level key(s) {_unknown_top}; allowed "
            f"keys are {sorted(_CONFIG_KEYS)}. load_config performed no "
            "top-level key check until 2026-08-13, so an unknown block was "
            "accepted and silently ignored -- the ledger D9 orphan-key failure "
            "class, one level up."
        )

    solutes: t.List[str] = list(raw["solutes"])
    kd_table = raw["transport"]["kd_L_per_kg"]

    materials: t.List[Material] = []
    prev_bottom = None
    for idx, mat_geom in enumerate(raw["geometry"]["materials"], start=1):
        name = mat_geom["name"]
        z_top = float(mat_geom["z_top_m"])
        z_bot = float(mat_geom["z_bottom_m"])
        if z_bot <= z_top:
            raise ValueError(f"Material {name!r}: z_bottom_m must exceed z_top_m")
        if prev_bottom is not None and abs(z_top - prev_bottom) > 1.0e-9:
            raise ValueError(
                f"Material {name!r} does not start where the previous one ended "
                f"({z_top} != {prev_bottom}); geometry must be contiguous."
            )
        prev_bottom = z_bot

        hydro = raw["hydraulic"]["materials"][name]
        # sludge and peat draw Kd from the "organic" class; sand from "sand"
        kd_class = "sand" if name == "sand" else "organic"
        kd_for_material = {s: float(kd_table[kd_class][s]) for s in solutes}

        materials.append(
            Material(
                index=idx,
                name=name,
                z_top_m=z_top,
                z_bottom_m=z_bot,
                theta_r=float(hydro["theta_r"]),
                theta_s=float(hydro["theta_s"]),
                alpha_1_per_m=float(hydro["alpha_1_per_m"]),
                n_vg=float(hydro["n_vg"]),
                Ks_m_per_d=float(hydro["Ks_m_per_d"]),
                rho_b_kg_per_m3=float(hydro["rho_b_kg_per_m3"]),
                kd_L_per_kg=kd_for_material,
            )
        )

    domain_length = float(raw["geometry"]["domain_length_m"])
    if prev_bottom is not None and abs(prev_bottom - domain_length) > 1.0e-9:
        raise ValueError(
            f"Last material bottom ({prev_bottom} m) does not reach "
            f"domain_length_m ({domain_length} m)"
        )

    grid = raw["grid"]
    ic = raw["initial_conditions"]

    # Lower flow boundary. Only the constant-head (Dirichlet, KodBot=+1)
    # form is implemented by writers.write_selector_in; reading the `type`
    # key here turns a silently-ignored edit into a loud failure (part of
    # defect D9: previously neither `type` nor `h_m` was read by any code).
    bottom_flow = raw["boundary_conditions"]["bottom_flow"]
    bottom_type = str(bottom_flow["type"])
    if bottom_type != "constant_head_dirichlet":
        raise ValueError(
            f"boundary_conditions.bottom_flow.type={bottom_type!r} is not supported; "
            "writers.write_selector_in emits KodBot=+1 (constant_head_dirichlet) only. "
            "Implement the alternative form before configuring it."
        )
    bottom_head_m = float(bottom_flow["h_m"])
    if bottom_head_m < 0.0:
        raise ValueError(
            f"boundary_conditions.bottom_flow.h_m={bottom_head_m} m is negative; the "
            "lower boundary represents a water table, so h >= 0 is required (h=0 puts "
            "the water table exactly at z=domain_length_m, h>0 raises it)."
        )
    # Upper admissible bound: the water table cannot stand higher than the
    # pond surface itself. h_m = domain_length + h_pond is exactly the
    # fully-connected limit (uniform total head, zero driving gradient).
    h_pond_m = float(raw["boundary_conditions"]["top_flow"]["h_pond_m"])
    if bottom_head_m > domain_length + h_pond_m + 1.0e-12:
        raise ValueError(
            f"boundary_conditions.bottom_flow.h_m={bottom_head_m} m exceeds the "
            f"fully-connected limit domain_length_m + h_pond_m = "
            f"{domain_length + h_pond_m} m, which would place the water table above "
            "the pond surface."
        )

    # --- Structural physics flags (defect D8) ---------------------------------
    _phys_raw = raw.get("physics") or {}
    _unknown_phys = sorted(set(_phys_raw) - set(PHYSICS_DEFAULTS))
    if _unknown_phys:
        raise ValueError(
            f"physics contains unknown key(s) {_unknown_phys}; the only settable "
            f"key is {sorted(PHYSICS_DEFAULTS)}. In particular lEquil and lTemp "
            "are NOT settable and this is deliberate: INPUT.FOR:1317/1321 "
            "discards the lEquil written in SELECTOR.IN and recomputes it from "
            "ChPar(3) and ChPar(4), and lTemp=true would make the engine read a "
            "Block D that writers.write_selector_in does not emit. See "
            "PHYSICS_DEFAULTS for the full argument; checks.py asserts both "
            "instead of pretending they are configurable."
        )
    physics = dict(PHYSICS_DEFAULTS)
    for _k, _v in _phys_raw.items():
        physics[_k] = _require_yaml_bool(f"physics.{_k}", _v)

    # --- First-order decay constant (defect D2) -------------------------------
    # Read AFTER `materials`, because the refusal message quotes this scenario's
    # own retardation factors rather than a remembered range.
    _tr = raw["transport"]
    _unknown_tr = sorted(set(_tr) - _TRANSPORT_KEYS)
    if _unknown_tr:
        raise ValueError(
            f"transport contains unknown key(s) {_unknown_tr}; allowed keys are "
            f"{sorted(_TRANSPORT_KEYS)}. Unknown keys were accepted and ignored "
            f"here until 2026-08-12, so a misspelt {DECAY_OPT_IN_KEY!r} or "
            f"{DECAY_KEY!r} looked like a control and did nothing -- the same "
            "orphaned-key failure class as ledger defect D9."
        )
    _has_new, _has_old = DECAY_KEY in _tr, DECAY_KEY_LEGACY in _tr
    if _has_new and _has_old:
        raise ValueError(
            f"transport carries both {DECAY_KEY!r} and the deprecated "
            f"{DECAY_KEY_LEGACY!r}. They are the same slot; keep exactly one "
            "(the first) so there is no question which value reached the engine."
        )
    if not (_has_new or _has_old):
        raise ValueError(
            f"transport.{DECAY_KEY} is missing. It is required, not defaulted: "
            "a silently-defaulted decay constant is how ledger defect D2 stayed "
            "invisible. Set it to 0.0 for the stable metals (Assumption ass:decay)."
        )
    decay_lambda = float(_tr[DECAY_KEY] if _has_new else _tr[DECAY_KEY_LEGACY])
    if not math.isfinite(decay_lambda):
        raise ValueError(
            f"transport.{DECAY_KEY if _has_new else DECAY_KEY_LEGACY}="
            f"{decay_lambda} is not finite. Both non-finite values reach the "
            "engine as a ChPar token and neither is a rate constant: `.inf` "
            "writes the literal `inf` into ChPar(jjj+11), which the Fortran "
            "list-directed read either rejects or turns into a sink that "
            "annihilates the dissolved phase in one step, and `.nan` "
            "propagates silently through SOLUTE.FOR. Set a finite value >= 0."
        )
    # Bool by type, not by truthiness: see _require_yaml_bool. This opt-in is
    # the ONLY barrier between a nonzero lambda and the engine, so a quoted
    # `"false"` inverting it would be fail-open -- the decay would be applied
    # and every gating check would still report PASS.
    decay_opt_in = _require_yaml_bool(
        f"transport.{DECAY_OPT_IN_KEY}", _tr.get(DECAY_OPT_IN_KEY, False)
    )
    if decay_lambda < 0.0:
        raise ValueError(
            f"transport.{DECAY_KEY if _has_new else DECAY_KEY_LEGACY}="
            f"{decay_lambda} must be >= 0; a negative first-order rate constant "
            "is production, not decay, and the zero-order slots (ChPar(jjj+17..19), "
            "engine SinkL0/SinkS0/SinkG0) are the ones meant for that."
        )
    if decay_lambda != 0.0 and not decay_opt_in:
        _r_values = {(m.name, s): m.retardation(s) for m in materials for s in solutes}
        _r_min_key = min(_r_values, key=_r_values.get)
        _r_max_key = max(_r_values, key=_r_values.get)
        _r_min, _r_max = _r_values[_r_min_key], _r_values[_r_max_key]
        raise ValueError(
            f"transport.{DECAY_KEY if _has_new else DECAY_KEY_LEGACY}="
            f"{decay_lambda} is nonzero but transport.{DECAY_OPT_IN_KEY} is not "
            "true.\n"
            "  WHAT THIS VALUE NOW DOES. Since 2026-08-12 it is written into "
            "ChPar(jjj+11) (engine `SinkL1` = GamL, SOLUTE.FOR:332), the "
            "first-order rate constant of the DISSOLVED phase only. GamL "
            "multiplies the water content ThW in the sink assembly "
            "(SOLUTE.FOR:690); the sorbed-phase constant GamS (ChPar(jjj+12)) "
            "stays 0.\n"
            "  CONSEQUENCE, STATED PLAINLY. Because only the dissolved phase "
            "decays while sorbed mass does not, TOTAL mass does not decay at "
            "lambda. It decays at an apparent rate of roughly lambda/R, where R "
            "is the retardation factor. For this scenario R ranges from "
            f"{_r_min:.1f} ({_r_min_key[1]} in {_r_min_key[0]}) to {_r_max:.0f} "
            f"({_r_max_key[1]} in {_r_max_key[0]}), so the effective bulk "
            f"half-life is {_r_min:.0f}-{_r_max:.0f} times longer than "
            f"ln2/lambda = {0.6931471805599453 / decay_lambda:.4g} d -- up to "
            "about three orders of magnitude slower than 'bulk decay at lambda'. "
            "If you meant bulk decay, ChPar(jjj+11) AND ChPar(jjj+12) must both "
            "be set, which this writer does not yet do.\n"
            "  HOW TO PROCEED. Assumption ass:decay states lambda_i = 0 for all "
            f"five metals. To override it set transport.{DECAY_OPT_IN_KEY}: true "
            "in the same commit as a PARAMETER_CONTROL_LEDGER.md entry that "
            "justifies the value and records which phase it applies to."
        )
    if decay_opt_in and decay_lambda == 0.0:
        raise ValueError(
            f"transport.{DECAY_OPT_IN_KEY} is true but the decay constant is "
            "0.0. The opt-in exists solely to make a nonzero decay deliberate, "
            "so this pair is a half-finished edit: either set a nonzero "
            f"transport.{DECAY_KEY} or drop the opt-in."
        )

    # --- Solute transport boundary types (defect D9) --------------------------
    # Both keys existed since the first config and reached no engine input file:
    # writers.write_selector_in wrote the integers -1 and 0 as string literals.
    # They are now looked up from these tables, so the YAML and the file cannot
    # disagree. Validating here rather than in the writer means a bad value is a
    # load-time error, before anything is written.
    _top_solute = raw["boundary_conditions"]["top_solute"]
    _unknown_ts = sorted(set(_top_solute) - _TOP_SOLUTE_KEYS)
    if _unknown_ts:
        raise ValueError(
            f"boundary_conditions.top_solute contains unknown key(s) {_unknown_ts}; "
            f"allowed keys are {sorted(_TOP_SOLUTE_KEYS)}. A misspelt "
            "cTop_atmosph_mg_per_L would silently revert the ATMOSPH.IN influent "
            "concentration to 0.0 (ledger D10), which is exactly the failure class "
            "this bounded strict-key check exists to prevent."
        )
    _top_solute_type = str(_top_solute["type"])
    if _top_solute_type not in K_TOP_CH_CODES:
        raise ValueError(
            f"boundary_conditions.top_solute.type={_top_solute_type!r} is not a "
            f"known solute top boundary; known types are {sorted(K_TOP_CH_CODES)} "
            "(HYDRUS-1D 4.08 manual Table 12.6)."
        )
    if _top_solute_type not in IMPLEMENTED_TOP_SOLUTE_TYPES:
        raise ValueError(
            f"boundary_conditions.top_solute.type={_top_solute_type!r} "
            f"(kTopCh={K_TOP_CH_CODES[_top_solute_type]}) is not implemented: "
            "INPUT.FOR:1397-1400 then reads an extra 'dSurf, cAtm' record pair "
            "that writers.write_selector_in does not emit, so the engine would "
            "consume the tPulse block as boundary-layer parameters. Emit that "
            "record before configuring it."
        )

    # ATMOSPH.IN influent concentration, Fortran `cT` (ledger D10). A SECOND,
    # distinct quantity from cTop_mg_per_L above: that one is the SELECTOR.IN
    # cTop, which with lWLayer true is the pond's own mixed concentration
    # (HYDRUS.FOR:630-636), while this one is the concentration of the water
    # arriving at the surface. Optional, defaulting to the value the writer used
    # to hardcode, so no existing config changes.
    _atm_raw = _top_solute.get("cTop_atmosph_mg_per_L")
    if _atm_raw is None:
        atmosph_ctop = {s: ATMOSPH_CTOP_DEFAULT for s in solutes}
    else:
        _missing = sorted(set(solutes) - set(_atm_raw))
        if _missing:
            raise ValueError(
                "boundary_conditions.top_solute.cTop_atmosph_mg_per_L is missing "
                f"solute(s) {_missing}; it must cover every transported solute, "
                "because a partially-specified table would silently leave the "
                "rest at 0.0."
            )
        _extra = sorted(set(_atm_raw) - set(solutes))
        if _extra:
            raise ValueError(
                "boundary_conditions.top_solute.cTop_atmosph_mg_per_L names "
                f"solute(s) {_extra} that are not transported (solutes={solutes})."
            )
        atmosph_ctop = {s: float(_atm_raw[s]) for s in solutes}
    for _s, _v in atmosph_ctop.items():
        if _v < 0.0:
            raise ValueError(
                f"boundary_conditions.top_solute.cTop_atmosph_mg_per_L[{_s}]="
                f"{_v} must be >= 0."
            )

    _bottom_solute = raw["boundary_conditions"]["bottom_solute"]
    _unknown_bs = sorted(set(_bottom_solute) - _BOTTOM_SOLUTE_KEYS)
    if _unknown_bs:
        raise ValueError(
            f"boundary_conditions.bottom_solute contains unknown key(s) "
            f"{_unknown_bs}; the only allowed key is "
            f"{sorted(_BOTTOM_SOLUTE_KEYS)}. In particular cBot_mg_per_L is NOT "
            "settable: writers.write_selector_in hardcodes cBot = 0.0 for every "
            "solute and TIME.FOR:168 overwrites it from the ATMOSPH.IN cBot "
            "column at every atmospheric record, so a key of that name would be "
            "read by nobody -- ledger defect D9 rebuilt on the bottom boundary. "
            "Wire the value through the writer AND add the key to "
            "_BOTTOM_SOLUTE_KEYS in the same change, or not at all."
        )
    _bottom_solute_type = str(_bottom_solute["type"])
    if _bottom_solute_type not in K_BOT_CH_CODES:
        raise ValueError(
            f"boundary_conditions.bottom_solute.type={_bottom_solute_type!r} is not "
            f"a known solute bottom boundary; known types are "
            f"{sorted(K_BOT_CH_CODES)} (HYDRUS-1D 4.08 manual Table 12.6)."
        )
    if _bottom_solute_type not in IMPLEMENTED_BOTTOM_SOLUTE_TYPES:
        raise ValueError(
            f"boundary_conditions.bottom_solute.type={_bottom_solute_type!r} "
            f"(kBotCh={K_BOT_CH_CODES[_bottom_solute_type]}) is not implemented: "
            "writers.write_selector_in hardcodes cBot = 0.0 for every solute, and "
            "this boundary type READS cBot (SOLUTE.FOR:806 for kBotCh=1, "
            "SOLUTE.FOR:792/814 for kBotCh=-1). Selecting it would silently impose "
            "c = 0 at the bottom boundary rather than the concentration you meant.\n"
            "  DO NOT simply add a cBot_mg_per_L key: nothing reads it, so the "
            "loader now REJECTS it as unknown (_BOTTOM_SOLUTE_KEYS) rather than "
            "accept-and-ignore it, which is ledger defect D9 itself. Making this "
            "boundary type usable is a code change in three places at once -- emit "
            "cBot from the config in writers.write_selector_in, emit the ATMOSPH.IN "
            "cBot column too (TIME.FOR:168 overwrites the SELECTOR.IN value from "
            "that column at every atmospheric record, the same hidden second source "
            "as ledger D10's cTop), and only then admit the key here. "
            f"Implemented types: {sorted(IMPLEMENTED_BOTTOM_SOLUTE_TYPES)}."
        )

    # --- Solute initial-condition mode and index specification (defect D19) ----
    # Bounded strict-key check first: load_config performs no unknown-key
    # rejection anywhere else, so a misspelt `solute_ic_mode` would silently fall
    # back to the legacy mode and reintroduce the very defect this key exists to
    # fix. Restricted to this one block, where the admissible key set is known.
    unknown_ic_keys = sorted(set(ic) - _INITIAL_CONDITIONS_KEYS)
    if unknown_ic_keys:
        raise ValueError(
            f"initial_conditions contains unknown key(s) {unknown_ic_keys}; "
            f"allowed keys are {sorted(_INITIAL_CONDITIONS_KEYS)}. A typo here "
            "would silently select the default solute_ic_mode and reintroduce "
            "defect D19 (IC back-converted at theta_s while the Zd index is "
            "evaluated at theta(z,t))."
        )

    solute_ic_mode = str(ic.get("solute_ic_mode", DEFAULT_SOLUTE_IC_MODE))
    if solute_ic_mode not in IMPLEMENTED_SOLUTE_IC_MODES:
        raise ValueError(
            f"initial_conditions.solute_ic_mode={solute_ic_mode!r} is not "
            f"implemented. e1.grid.build_grid realises exactly "
            f"{list(IMPLEMENTED_SOLUTE_IC_MODES)}. Implement the branch in "
            "grid.build_grid AND the matching arm of checks.check_solute_ic "
            "before configuring it."
        )

    # A pseudo-solute config and the direct-IC mode are two halves of one thing:
    # Variant 2 transports a dimensionless index field, which must not be pushed
    # through a mg/kg -> mg/L partition. Requiring them together turns a
    # half-edited Variant 2 config into a load-time error instead of a plausible
    # but meaningless run.
    pseudo = raw.get("pseudo_solute")
    if (pseudo is not None) != (solute_ic_mode == "direct_field_value"):
        raise ValueError(
            "pseudo_solute block and solute_ic_mode='direct_field_value' must "
            f"appear together; got pseudo_solute="
            f"{'present' if pseudo is not None else 'absent'} with "
            f"solute_ic_mode={solute_ic_mode!r}."
        )

    if pseudo is not None:
        if len(solutes) != 1:
            raise ValueError(
                f"A pseudo-solute scenario transports exactly one field; "
                f"solutes={solutes}. The five component metals belong in "
                "pseudo_solute.components, not in the transported list."
            )
        if str(pseudo["name"]) != solutes[0]:
            raise ValueError(
                f"pseudo_solute.name={pseudo['name']!r} does not match the "
                f"transported solute {solutes[0]!r}."
            )
        phase_map = str(pseudo["index_phase_map"])
        if phase_map != "identity":
            raise ValueError(
                f"pseudo_solute.index_phase_map={phase_map!r} is not implemented; "
                "e1.index realises 'identity' ([Z1]: Zd = S - (n-1)) only."
            )
        n_metals = int(pseudo["n_metals"])
        denominators = {solutes[0]: 1.0}
    else:
        phase_map = "total_from_aqueous"
        n_metals = len(solutes)
        denominators = {
            s: float(v) for s, v in ic["solute_solid_phase_mg_per_kg"]["background_Cb"].items()
        }

    # --- Derived self-check expectation tables (defect D39) -------------------
    # Placed here, after materials / solutes / IC mode are known and before
    # anything is returned, so that a config whose expectation tables describe a
    # DIFFERENT scenario cannot be loaded at all -- not merely fail a check later.
    _validate_derived_expectations(
        path, raw, materials, solutes, ic,
        solute_ic_mode.startswith("back_converted"),
    )

    _c0 = ic["solute_solid_phase_mg_per_kg"]["sludge_C0star"]
    _cb = ic["solute_solid_phase_mg_per_kg"]["background_Cb"]
    index_spec = IndexSpec(
        n_metals=n_metals,
        denominators=denominators,
        phase_map=phase_map,
        reference_sludge=sum(float(_c0[s]) / denominators[s] for s in solutes)
        - (n_metals - 1),
        reference_soil=sum(float(_cb[s]) / denominators[s] for s in solutes)
        - (n_metals - 1),
    )

    return E1Config(
        scenario_id=str(raw["scenario_id"]),
        description=str(raw.get("description", "")).strip(),
        solutes=solutes,
        materials=materials,
        domain_length_m=domain_length,
        bottom_head_m=bottom_head_m,
        dz_fine_m=float(grid["dz_fine_m"]),
        dz_coarse_m=float(grid["dz_coarse_m"]),
        fine_to_coarse_depth_m=float(grid["fine_to_coarse_depth_m"]),
        expected_node_count=int(grid["expected_node_count"]),
        obs_absolute_depths_m=[float(x) for x in grid["obs_absolute_depths_m"]],
        dispersivity_L_m=float(raw["transport"]["dispersivity_L_m"]),
        diffusion_free_water_m2_per_d=float(raw["transport"]["diffusion_free_water_m2_per_d"]),
        decay_lambda_dissolved_per_d=decay_lambda,
        decay_opt_in=decay_opt_in,
        atmosph_cTop_mg_per_L=atmosph_ctop,
        solid_phase_sludge_mg_per_kg={
            s: float(v) for s, v in ic["solute_solid_phase_mg_per_kg"]["sludge_C0star"].items()
        },
        solid_phase_background_mg_per_kg={
            s: float(v) for s, v in ic["solute_solid_phase_mg_per_kg"]["background_Cb"].items()
        },
        solute_ic_mode=solute_ic_mode,
        index=index_spec,
        bc=raw["boundary_conditions"],
        time=raw["time"],
        solver=raw["solver"],
        physics=physics,
        engine_exe_relative=str(raw["engine"]["exe_path_relative"]),
        config_path=path,
        raw=raw,
    )
