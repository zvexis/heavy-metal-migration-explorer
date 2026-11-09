"""Self-validation (pre-run) and mechanical run checks (post-run) for E1.

Pre-run checks are hard assertions, run before the engine is ever
invoked, that the config's own numbers reproduce the model document's
printed tables (retardation factors, aqueous initial concentrations) and
that the discretization is internally consistent (grid Peclet/Courant,
PROFILE.DAT geometry). Post-run checks are the mechanical gates on the
actual S0 engine output (mass balance, emergent ponding flux/head,
output completeness), rendered verbatim into ``CHECKS.md``.

No physics interpretation (front ordering, perching, etc.) is performed
here -- that is the analyst's job; this module only checks the numbers
the brief specifies.
"""

from __future__ import annotations

import typing as t
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from . import index
from .config import (
    EXPECTATION_RTOL,
    K_BOT_CH_CODES,
    K_TOP_CH_CODES,
    E1Config,
)
from .grid import Grid
from .runner import RunResult
from .writers import N_CHPAR_TOKENS

#: The ONLY isotherm the E1 model documents: linear, ``s = Kd*c``, from which
#: ``R = 1 + rho_b*Kd/theta`` (manuscript sec:retard) follows. In the engine
#: this is the pair ``nu = 0`` (ChPar(jjj+8)) and ``beta = 1`` (ChPar(jjj+9)):
#: ``INPUT.FOR:1339`` sets ``lLinear=.false.`` when ``nu > 0`` (Langmuir) and
#: ``INPUT.FOR:1341`` when ``beta /= 1`` (Freundlich). Any other pair silently
#: replaces the sorption model the retardation factors, the Zd index and every
#: reported R are computed from, so these are pinned as CONSTANTS and not read
#: back out of ``solver.linear_isotherm``: comparing the written value against
#: the key that produced it is a writer-fidelity test, not a certification that
#: the model is the documented one. Both arms are checked separately.
LINEAR_ISOTHERM_NU = 0.0
LINEAR_ISOTHERM_BETA = 1.0


@dataclass
class CheckResult:
    """One pass/fail check with a human-readable message and raw numbers.

    Attributes
    ----------
    gating : bool, default True
        Whether a failure blocks the run. A non-gating result is rendered in
        CHECKS.md and carried in the summary, but does not raise
        :class:`SelfValidationError`.

        This exists for one specific situation: a check that a KNOWN, DOCUMENTED
        defect makes fail. The 30 configs written before 2026-08-05 build their
        solute initial condition at theta_s while the Zd index is evaluated at
        theta(z,t) (ledger defect D19), so ``check_ic_theta_basis`` must fail on
        them. Making those configs unrunnable would be wrong -- they are the
        archival record. Reporting ``passed=True`` would be a lie. Non-gating is
        the honest third option: the number appears in every CHECKS.md, and the
        run proceeds.
    """

    name: str
    passed: bool
    message: str
    details: dict = field(default_factory=dict)
    gating: bool = True


class SelfValidationError(AssertionError):
    """Raised when one or more pre-run self-validation checks fail."""


# =============================================================================
# Pre-run self-validation
# =============================================================================

def check_retardation(cfg: E1Config,
                      rtol: float = EXPECTATION_RTOL) -> t.List[CheckResult]:
    """Recompute R_i = 1 + rho_b*Kd/theta_s per material and compare to tab:e1-R.

    Parameters
    ----------
    cfg : E1Config
    rtol : float, default=:data:`e1.config.EXPECTATION_RTOL` (0.01)
        Relative tolerance (tab:e1-R prints R to 2-3 significant figures,
        i.e. up to ~0.5% rounding; 1% comfortably covers that while still
        catching formula/unit errors).

        Imported from :mod:`e1.config` rather than repeated here (2026-08-13):
        ``config._validate_derived_expectations`` refuses the same table at
        load time using the same number, and two literals that must agree
        will eventually stop agreeing. Numerically a no-op -- the value was
        and remains 0.01.

    Returns
    -------
    list[CheckResult]
        One result per (material, solute) pair.
    """
    expected = cfg.raw["r_expected"]
    results = []
    for m in cfg.materials:
        exp_for_mat = expected[m.name]
        for s in cfg.solutes:
            computed = m.retardation(s)
            target = float(exp_for_mat[s])
            rel_err = abs(computed - target) / target
            passed = rel_err <= rtol
            results.append(CheckResult(
                name=f"R[{m.name},{s}]",
                passed=passed,
                message=(f"R computed={computed:.4g} vs tab:e1-R={target:.4g} "
                         f"(rel.err={rel_err:.3%})"),
                details=dict(material=m.name, solute=s, computed=computed,
                             target=target, rel_err=rel_err),
            ))
    return results


def check_solute_ic(cfg: E1Config, grid: Grid, rtol: float = EXPECTATION_RTOL,
                    rtol_exact: float = 1.0e-12) -> t.List[CheckResult]:
    """Validate the solute initial condition actually stored in the Grid.

    One result per (material, solute) pair, as before. Two things changed on
    2026-08-05:

    1. It now reads ``grid.conc_aq_mg_per_L``. The previous ``check_aqueous_ic``
       called ``m.aqueous_ic_mg_per_L(...)`` -- the *identical* method
       ``grid.build_grid`` calls, with the identical sludge/background ternary --
       and compared it to a YAML table. It therefore could not detect a wrong node
       mask, a wrong material assignment, or any other ``build_grid`` bug, and
       nothing else in the suite read those columns either.
    2. It is mode-aware, because the target depends on how the IC was built.

    Per mode:

    ``back_converted_theta_s``
        The historical check, preserved: compare against
        ``initial_conditions.aqueous_expected_mg_per_L`` (the document's
        tab:e1-aqic) at ``rtol``. Additionally assert the material's nodes really
        do all carry one constant, which the table form silently assumed.
    ``back_converted_theta_ic``
        C_aq now varies within a material (theta does), so the per-material table
        cannot be compared to the stored values directly. TWO things are asserted
        instead, and both must hold:

        * the exact per-node round trip
          ``total_from_aqueous(C_aq[i], theta_i) == C*``; and
        * the document anchor, retained: ``aqueous_ic_mg_per_L`` evaluated at
          ``theta_s`` still reproduces tab:e1-aqic at ``rtol``.

        The round trip alone would NOT be sufficient. It is an algebraic identity
        between two exact inverses, so it holds for any ``rho_b`` and any ``Kd``.
        Double ``rho_b`` and halve ``Kd`` for a layer and the round trip still
        passes while C_aq is wrong by roughly a factor of two. The theta_s anchor
        is what pins the parameters to the manuscript, and it does so
        independently of which theta the initial condition was built at.
    ``direct_field_value``
        The configured number is the field; assert exact equality at every node.
        No table applies -- the pseudo-solute is not in tab:e1-aqic.
    """
    results: t.List[CheckResult] = []
    mode = cfg.solute_ic_mode
    expected_table = cfg.raw["initial_conditions"].get("aqueous_expected_mg_per_L")
    if cfg.ic_is_back_converted and expected_table is None:
        raise ValueError(
            "initial_conditions.aqueous_expected_mg_per_L is required in "
            f"solute_ic_mode={mode!r}: it is the only comparison in the suite "
            "that anchors the initial concentrations to the model document "
            "(tab:e1-aqic). Omitting it would silently remove that anchor."
        )

    for m in cfg.materials:
        node_mask = grid.mat == m.index
        n_sel = int(node_mask.sum())
        c_solid_table = (
            cfg.solid_phase_sludge_mg_per_kg if m.name == "sludge"
            else cfg.solid_phase_background_mg_per_kg
        )
        for si, s in enumerate(cfg.solutes):
            stored = grid.conc_aq_mg_per_L[si, node_mask]
            c_solid = c_solid_table[s]

            if n_sel == 0:
                # Cannot happen with the current geometry, but a future thin
                # layer must fail a check rather than raise IndexError.
                results.append(CheckResult(
                    name=f"Caq[{m.name},{s}]", passed=False,
                    message=(f"material {m.name!r} owns no grid node, so its "
                             "initial condition cannot be verified"),
                    details=dict(material=m.name, solute=s, n_nodes=0)))
                continue

            if cfg.ic_is_back_converted:
                # Document anchor, evaluated at theta_s in both modes because
                # that is the basis tab:e1-aqic was printed at.
                anchor = m.aqueous_ic_mg_per_L(c_solid, s)
                target = float(expected_table[m.name][s])
                rel_err = abs(anchor - target) / abs(target) if target else float("inf")
                anchor_ok = rel_err <= rtol

            if mode == "back_converted_theta_s":
                spread = float(np.ptp(stored))
                computed = float(stored[0])
                passed = anchor_ok and (spread == 0.0) and (computed == anchor)
                message = (f"C_aq stored={computed:.6g} mg/L vs tab:e1-aqic="
                           f"{target:.4g} mg/L (rel.err={rel_err:.3%}); constant "
                           f"over {n_sel} nodes (spread={spread!r}); matches the "
                           f"config-derived value exactly: {computed == anchor}")
                details = dict(material=m.name, solute=s, computed=computed,
                               target=target, rel_err=rel_err, spread=spread)

            elif mode == "back_converted_theta_ic":
                back = m.total_from_aqueous(stored, s, grid.theta_ic[node_mask])
                worst = float(np.max(np.abs(back - c_solid))) / c_solid
                passed = anchor_ok and (worst <= rtol_exact)
                message = (f"C_aq in [{stored.min():.6g}, {stored.max():.6g}] mg/L "
                           f"over {n_sel} nodes; round trip to C*={c_solid:g} "
                           f"mg/kg at each node's own theta: max rel.err="
                           f"{worst:.3e} (<= {rtol_exact:g}); theta_s anchor vs "
                           f"tab:e1-aqic={target:.4g} mg/L rel.err={rel_err:.3%}")
                details = dict(material=m.name, solute=s, c_solid=c_solid,
                               max_rel_err=worst, anchor_rel_err=rel_err,
                               anchor_target=target,
                               c_aq_min=float(stored.min()),
                               c_aq_max=float(stored.max()))

            else:  # direct_field_value
                dev = float(np.max(np.abs(stored - c_solid)))
                passed = dev == 0.0
                message = (f"direct field value: stored={float(stored[0])!r} at "
                           f"all {n_sel} nodes vs configured {float(c_solid)!r}; "
                           f"max deviation={dev!r} (must be exactly 0.0)")
                details = dict(material=m.name, solute=s, configured=c_solid,
                               max_abs_deviation=dev)

            results.append(CheckResult(name=f"Caq[{m.name},{s}]", passed=passed,
                                       message=message, details=details))
    return results


def check_ic_index_identity(cfg: E1Config, grid: Grid,
                            atol: float = 1.0e-9) -> t.List[CheckResult]:
    """Zd(z,0) must equal the pristine reference at every node, on its own basis.

    Evaluates eq. zd-def at the same theta the initial condition was built at
    (``grid.theta_ic``) and compares to ``IndexSpec.reference_sludge`` /
    ``reference_soil``. Because both sides use the same theta, it cancels
    algebraically and the identity is exact in every mode -- this is an
    internal-consistency invariant, not a physical claim.

    That makes it a broad structural net. A wrong Kd lookup, a wrong bulk density,
    a wrong sludge/background split, a wrong node mask, a mis-broadcast theta or a
    transposed concentration array all break it, at all 251 nodes rather than at
    15 numbers compared to 1%. What it deliberately does NOT catch is the choice
    of theta basis itself -- that is :func:`check_ic_theta_basis`.

    One result per material, so failures localise to a layer.
    """
    zd_own = index.zd_at_ic(cfg, grid)
    reference = index.zd_reference(cfg, grid.mat)
    results = []
    for m in cfg.materials:
        sel = grid.mat == m.index
        dev = np.abs(zd_own[sel] - reference[sel])
        worst = float(dev.max())
        arg = int(np.argmax(dev))
        results.append(CheckResult(
            name=f"zd_ic_identity[{m.name}]",
            passed=worst <= atol,
            message=(f"Zd(z,0) at the IC's own theta basis "
                     f"({cfg.ic_theta_basis}) vs reference "
                     f"{reference[sel][0]:.15g}: max|dev|={worst:.3e} over "
                     f"{int(sel.sum())} nodes (worst at z="
                     f"{grid.z_m[sel][arg]:.4g} m, tol {atol:g})"),
            details=dict(material=m.name, max_abs_dev=worst,
                         reference=float(reference[sel][0]),
                         z_worst=float(grid.z_m[sel][arg]),
                         theta_basis=cfg.ic_theta_basis),
        ))
    return results


def check_ic_theta_basis(cfg: E1Config, grid: Grid,
                         atol: float = 1.0e-9) -> t.List[CheckResult]:
    """Zd(z,0) at the PHYSICAL water content theta(h(z,0)). The D19 detector.

    Eq. zd-total defines the index with theta(z,t), and at t=0 the physical water
    content is theta(h(z,0)) from the hydrostatic head -- not theta_s, because the
    column starts unsaturated. If the initial condition was back-converted at
    theta_s instead, the profile does not sit on its own pristine reference: the
    measured offset on config/e1_s0.yaml reaches 0.0899 at z = 0.780 m in dry sand,
    a 9% error in the index before the solver has taken a single step.

    Gating in ``back_converted_theta_ic`` (where it must pass) and in
    ``direct_field_value`` (where theta does not enter the index at all, so it is
    trivially satisfied and its failure would mean something else is wrong).

    NON-GATING in ``back_converted_theta_s``, where it is expected to fail: those
    configs are the archival record and must stay runnable. See
    :class:`CheckResult` on why this is preferred to reporting a pass.

    Honest accounting of what this adds. In ``back_converted_theta_ic`` mode this
    check is bit-identical to :func:`check_ic_index_identity`, because
    ``grid.theta_ic`` was itself filled by the same ``theta_at_h(h_m)`` call; in
    ``direct_field_value`` it is trivially satisfied. So it is informative in
    exactly one mode -- the legacy one -- and there it is deliberately non-gating.
    It is a defect *detector*, not three additional independent assertions, and
    the check count should not be read as if it were.
    """
    zd_phys = index.zd_at_physical_ic(cfg, grid)
    reference = index.zd_reference(cfg, grid.mat)
    is_legacy = cfg.ic_theta_basis == "theta_s"
    results = []
    for m in cfg.materials:
        sel = grid.mat == m.index
        dev = np.abs(zd_phys[sel] - reference[sel])
        worst = float(dev.max())
        arg = int(np.argmax(dev))
        note = (" [EXPECTED FAILURE: defect D19, this config back-converts at "
                "theta_s; not gating]" if is_legacy else "")
        results.append(CheckResult(
            name=f"zd_ic_theta_basis[{m.name}]",
            passed=worst <= atol,
            message=(f"Zd(z,0) at the physical basis theta(h(z,0)) vs reference "
                     f"{reference[sel][0]:.15g}: max|dev|={worst:.3e} over "
                     f"{int(sel.sum())} nodes (worst at z="
                     f"{grid.z_m[sel][arg]:.4g} m, tol {atol:g}){note}"),
            details=dict(material=m.name, max_abs_dev=worst,
                         reference=float(reference[sel][0]),
                         z_worst=float(grid.z_m[sel][arg]),
                         ic_mode=cfg.solute_ic_mode),
            gating=not is_legacy,
        ))
    return results


def _pseudo_retardation_context(cfg: E1Config):
    """One representative (kd_class, theta_s, rho_b) per Kd class, for diagnostics.

    Picks the first material that maps to each class, using the same name-based
    rule ``config.load_config`` applies. Only used by the non-gating R-spread
    report, so a representative material is enough.
    """
    seen = {}
    for m in cfg.materials:
        kd_class = "sand" if m.name == "sand" else "organic"
        seen.setdefault(kd_class, (kd_class, m.theta_s, m.rho_b_kg_per_m3))
    return [seen[k] for k in sorted(seen)]


def check_pseudo_solute(cfg: E1Config, rtol: float = 1.0e-12) -> t.List[CheckResult]:
    """Validate a Variant 2 pseudo-solute block against its own component tables.

    Returns ``[]` when the config has no ``pseudo_solute`` block, so Variant 1
    scenarios are unaffected.

    The pseudo-solute's Kd is not a measured quantity -- it is derived from the
    five component Kd values and the site weights ``w_i = K_i / sum K_j``. Without
    this check that derivation lives only in a generator script, and the number in
    the config would be an orphan. Here it is recomputed from the component tables
    at load time and compared to the value the material actually loaded, i.e. the
    number SELECTOR.IN will receive.

    ``rtol`` is 1e-12, never exact equality: ``sum_i w_i Kd_i`` for the organic
    class and ``10 * sum_i w_i Kd_i`` for the sand class differ in the last unit in
    the last place (982.1729980184913 vs ...14), and an ``==`` here would fail for
    a reason that has nothing to do with the model.
    """
    block = cfg.raw.get("pseudo_solute")
    if block is None:
        return []

    results: t.List[CheckResult] = []
    name = str(block["name"])
    components = list(block["components"])
    c0 = block["component_solid_phase_mg_per_kg"]["sludge_C0star"]
    cb = block["component_solid_phase_mg_per_kg"]["background_Cb"]
    kd_tab = block["component_kd_L_per_kg"]
    d_tab = block["component_diffusion_free_water_m2_per_d"]

    k_i = {i: float(c0[i]) / float(cb[i]) for i in components}
    sum_k = sum(k_i.values())
    w_i = {i: k_i[i] / sum_k for i in components}

    # [A5]: the weights, and that they form a partition of unity.
    w_expected = block["weights_expected"]
    for i in components:
        target = float(w_expected[i])
        err = abs(w_i[i] - target)
        results.append(CheckResult(
            name=f"pseudo_w[{i}]",
            passed=err <= 1.0e-6,
            message=(f"w_{i} = K_{i}/sum(K) = {w_i[i]:.10f} vs configured "
                     f"{target:.10f} (abs.err={err:.2e}); sum(w)="
                     f"{sum(w_i.values()):.15f}"),
            details=dict(component=i, computed=w_i[i], target=target,
                         sum_w=sum(w_i.values())),
        ))

    # [A6]: Kd_eff per class, against what the materials actually loaded.
    for kd_class in sorted(kd_tab):
        derived = sum(w_i[i] * float(kd_tab[kd_class][i]) for i in components)
        loaded = float(cfg.raw["transport"]["kd_L_per_kg"][kd_class][name])
        rel = abs(derived - loaded) / abs(loaded) if loaded else abs(derived)
        results.append(CheckResult(
            name=f"pseudo_kd_eff[{kd_class}]",
            passed=rel <= rtol,
            message=(f"Kd_eff({kd_class}) = sum_i w_i*Kd_i = {derived:.13f} L/kg "
                     f"vs transport.kd_L_per_kg.{kd_class}.{name}={loaded:.13f} "
                     f"(rel.err={rel:.2e}, tol {rtol:g})"),
            details=dict(kd_class=kd_class, derived=derived, loaded=loaded,
                         rel_err=rel),
        ))

    # The two numbers [I2] needs: the sludge IC is sum K_i, the soil IC is n.
    for label, derived, loaded in (
        ("sludge", sum_k, float(cfg.solid_phase_sludge_mg_per_kg[name])),
        ("soil", float(len(components)), float(cfg.solid_phase_background_mg_per_kg[name])),
    ):
        rel = abs(derived - loaded) / abs(derived)
        results.append(CheckResult(
            name=f"pseudo_ic[{label}]",
            passed=rel <= rtol,
            message=(f"[I2] S(z,0) {label} = {derived:.15g} vs configured "
                     f"{loaded:.15g} (rel.err={rel:.2e})"),
            details=dict(where=label, derived=derived, loaded=loaded),
        ))

    # sum K, cross-checked against its own declared value.
    sum_k_target = float(block["sum_K_expected"])
    rel_k = abs(sum_k - sum_k_target) / sum_k_target
    results.append(CheckResult(
        name="pseudo_sum_K",
        passed=rel_k <= rtol,
        message=(f"sum_i C0*_i/C_b,i = {sum_k:.15g} vs sum_K_expected="
                 f"{sum_k_target:.15g} (rel.err={rel_k:.2e})"),
        details=dict(computed=sum_k, target=sum_k_target),
    ))

    # n_metals: the affine shift of eq. zd-def must be the component count, not 1.
    # (cfg.index.n_metals is read from this same key, so comparing the two would
    # be a tautology; the informative comparison is against len(components).)
    n_declared = int(block["n_metals"])
    results.append(CheckResult(
        name="pseudo_n_metals",
        passed=n_declared == len(components),
        message=(f"n_metals={n_declared} vs {len(components)} declared "
                 f"components {components}; index shift is -(n-1) = "
                 f"-{n_declared - 1}"),
        details=dict(n_metals=n_declared, n_components=len(components)),
    ))

    # [C2]: the influent index value. S_in = sum_i C_in,i / C_b,i, which is 0 when
    # every component influent is 0 -- the E1 case. Unchecked, a V2 config could
    # carry an arbitrary cTop while the five component runs carry zero, and the
    # two variants would then be driven by different boundary data. That is not a
    # modelling choice, it is a silent inconsistency.
    #
    # Note also that this key is named ..._mg_per_L while S is dimensionless. The
    # label is inert: the ADE is linear and homogeneous in C with lambda=0 and
    # beta=1, so the unit name never enters the solution.
    ctop_components = block.get("component_cTop_mg_per_L")
    ctop_loaded = float(cfg.bc["top_solute"]["cTop_mg_per_L"][name])
    if ctop_components is None:
        results.append(CheckResult(
            name="pseudo_cTop",
            passed=False,
            message=("pseudo_solute.component_cTop_mg_per_L is missing, so the "
                     f"configured cTop({name})={ctop_loaded:g} cannot be checked "
                     "against [C2] S_in = sum_i C_in,i/C_b,i"),
            details=dict(loaded=ctop_loaded),
        ))
    else:
        s_in = sum(float(ctop_components[i]) / float(cb[i]) for i in components)
        dev = abs(s_in - ctop_loaded)
        results.append(CheckResult(
            name="pseudo_cTop",
            passed=dev <= rtol * max(1.0, abs(s_in)),
            message=(f"[C2] S_in = sum_i C_in,i/C_b,i = {s_in:.15g} vs configured "
                     f"cTop({name})={ctop_loaded:.15g} (abs.dev={dev:.2e}); "
                     "dimensionless despite the mg/L key name"),
            details=dict(s_in=s_in, loaded=ctop_loaded, deviation=dev),
        ))

    # Diagnostic, deliberately NON-GATING: how badly the single R_eff represents
    # the five component retardations. This is the approximation Variant 2 makes,
    # and the whole point of the V1-V2 comparison, so it must not block -- but it
    # must be visible in every CHECKS.md rather than inferred later from the
    # divergence maps. A 1e-12 tolerance on Kd_eff elsewhere in this function
    # conveys a precision the underlying lumping does not have.
    for kd_class, theta_s, rho_b in _pseudo_retardation_context(cfg):
        r_components = {
            i: 1.0 + (rho_b / 1000.0) * float(kd_tab[kd_class][i]) / theta_s
            for i in components
        }
        r_eff = 1.0 + (rho_b / 1000.0) * sum(
            w_i[i] * float(kd_tab[kd_class][i]) for i in components) / theta_s
        lo, hi = min(r_components.values()), max(r_components.values())
        fastest = min(r_components, key=r_components.get)
        results.append(CheckResult(
            name=f"pseudo_R_spread[{kd_class}]",
            passed=True,
            message=(f"R_eff={r_eff:.4g} vs component R_i in [{lo:.4g}, {hi:.4g}] "
                     f"(spread {hi / lo:.4g}x); the pseudo-solute is "
                     f"{r_eff / lo:.4g}x more retarded than the fastest component "
                     f"({fastest}). Variant 2 cannot represent that front; "
                     "quantifying the consequence is the purpose of the V1-V2 "
                     "comparison. Reported, never gating."),
            details=dict(kd_class=kd_class, r_eff=r_eff, r_min=lo, r_max=hi,
                         fastest_component=fastest,
                         r_components=r_components),
            gating=False,
        ))

    # [A6] precondition: D_eff = sum_i w_i D_i is only a well-posed single
    # dispersion coefficient because every component shares one D. If the metals
    # ever get distinct diffusivities, Variant 2 needs rethinking, not reweighting.
    d_values = [float(d_tab[i]) for i in components]
    d_eff = sum(w_i[i] * float(d_tab[i]) for i in components)
    d_loaded = cfg.diffusion_free_water_m2_per_d
    d_equal = max(d_values) - min(d_values) == 0.0
    rel_d = abs(d_eff - d_loaded) / d_loaded
    results.append(CheckResult(
        name="pseudo_D_equal",
        passed=d_equal and rel_d <= rtol,
        message=(f"all component D_i equal = {d_equal} (values "
                 f"{min(d_values):g}..{max(d_values):g} m2/d); D_eff="
                 f"{d_eff:.6g} vs transport.diffusion_free_water_m2_per_d="
                 f"{d_loaded:.6g} (rel.err={rel_d:.2e})"),
        details=dict(all_equal=d_equal, d_eff=d_eff, d_loaded=d_loaded,
                     d_min=min(d_values), d_max=max(d_values)),
    ))
    return results


def check_grid_peclet_and_courant(cfg: E1Config, rtol: float = 0.02) -> t.List[CheckResult]:
    """Grid Peclet numbers (<=2) and eq. e1-dt Courant-derived dtMax consistency.

    Parameters
    ----------
    cfg : E1Config
    rtol : float, default=0.02
        Relative tolerance for the recomputed dtMax vs the configured
        value (the document itself rounds v_sand to 1.51 m/d before
        computing 0.061 d, so a tight but non-zero tolerance is needed).

    Returns
    -------
    list[CheckResult]
    """
    results = []
    grid_data = cfg.raw["grid"]

    pe_fine = cfg.dz_fine_m / cfg.dispersivity_L_m
    pe_coarse = cfg.dz_coarse_m / cfg.dispersivity_L_m
    results.append(CheckResult(
        name="grid_peclet_fine<=2",
        passed=pe_fine <= 2.0 + 1e-12,
        message=f"Pe_fine = dz_fine/alphaL = {pe_fine:.4g} (expected {grid_data['grid_peclet_fine_expected']}, <=2)",
        details=dict(value=pe_fine),
    ))
    results.append(CheckResult(
        name="grid_peclet_coarse<=2",
        passed=pe_coarse <= 2.0 + 1e-12,
        message=f"Pe_coarse = dz_coarse/alphaL = {pe_coarse:.4g} (expected {grid_data['grid_peclet_coarse_expected']}, <=2)",
        details=dict(value=pe_coarse),
    ))

    # eq. e1-dt: dtMax = R_min,sand * dz_fine / v_sand, v_sand = q_ref/theta_s,sand,
    # q_ref = the ponded reference flux (prec_ponded_m_per_d), R_min = min retardation
    # in sand across all solutes (least-retarded = fastest = binding).
    sand = cfg.material("sand")
    q_ref = float(cfg.bc["top_flow"]["prec_ponded_m_per_d"])
    v_sand = q_ref / sand.theta_s
    r_min_sand = min(sand.retardation(s) for s in cfg.solutes)
    dt_max_theoretical = r_min_sand * cfg.dz_fine_m / v_sand
    dt_max_configured = float(cfg.time["dt_max_d"])
    rel_err = abs(dt_max_theoretical - dt_max_configured) / dt_max_configured
    # eq. e1-dt is an UPPER bound on the admissible step (Cr <= 1), so any
    # configured value at or below it is admissible; only exceeding it is a
    # violation. `rtol` absorbs the document's own rounding of v_sand to
    # 1.51 m/d. The S0 baseline sits exactly on the bound and still passes.
    within_bound = dt_max_configured <= dt_max_theoretical * (1.0 + rtol)
    if rel_err <= rtol:
        relation = f"on the eq. e1-dt bound (rel.err={rel_err:.3%})"
    elif within_bound:
        relation = (f"below the eq. e1-dt bound by "
                    f"{dt_max_theoretical / dt_max_configured:.4g}x "
                    "(deliberate refinement; conservative)")
    else:
        relation = (f"ABOVE the eq. e1-dt bound by "
                    f"{dt_max_configured / dt_max_theoretical:.4g}x")
    results.append(CheckResult(
        name="dt_max_consistency",
        passed=bool(within_bound),
        message=(f"dtMax theoretical (eq. e1-dt) = {dt_max_theoretical:.4g} d "
                 f"(R_min,sand={r_min_sand:.4g}, v_sand={v_sand:.4g} m/d) vs "
                 f"configured {dt_max_configured:.4g} d -- {relation}"),
        details=dict(dt_max_theoretical=dt_max_theoretical, dt_max_configured=dt_max_configured,
                     r_min_sand=r_min_sand, v_sand=v_sand, within_bound=bool(within_bound)),
    ))
    return results


def check_profile_dat_geometry(cfg: E1Config, grid: Grid,
                               profile_dat_path: Path) -> t.List[CheckResult]:
    """Read PROFILE.DAT back and assert node count, geometry, IC, and obs nodes.

    Parameters
    ----------
    cfg : E1Config
    grid : Grid
        The in-memory grid the file was written from, for the Conc-column
        readback added 2026-08-05.
    profile_dat_path : Path
        The just-written PROFILE.DAT file (read back independently of
        the in-memory Grid object, so this also catches writer bugs).

    Returns
    -------
    list[CheckResult]
    """
    results = []
    lines = Path(profile_dat_path).read_text(encoding="ascii").splitlines()
    assert lines[0].strip() == "Pcp_File_Version=4"
    header_tokens = lines[2].split()
    n_nodes = int(header_tokens[0])
    ns_in_file = int(header_tokens[2])

    results.append(CheckResult(
        name="profile_node_count",
        passed=n_nodes == cfg.expected_node_count,
        message=f"PROFILE.DAT node count = {n_nodes} (expected {cfg.expected_node_count})",
        details=dict(n_nodes=n_nodes),
    ))
    results.append(CheckResult(
        name="profile_ns",
        passed=ns_in_file == cfg.n_solutes,
        message=f"PROFILE.DAT NS = {ns_in_file} (expected {cfg.n_solutes})",
        details=dict(ns=ns_in_file),
    ))

    node_rows = [lines[3 + i].split() for i in range(n_nodes)]
    x0, h0, mat0 = float(node_rows[0][1]), float(node_rows[0][2]), int(node_rows[0][3])
    xN, hN, matN = float(node_rows[-1][1]), float(node_rows[-1][2]), int(node_rows[-1][3])

    # Generalised hydrostatic IC (grid.build_grid): h(z) = z - L_dom + h_bot,
    # so h_top = h(0) = h_bot - L_dom and h_bottom = h(L_dom) = h_bot. The
    # bottom value is also the Dirichlet lower BC the engine will adopt
    # (INPUT.FOR::NodInf:351). With cfg.bottom_head_m = 0 (S0 baseline) these
    # reduce to the previous hard-coded -L_dom and 0.
    h_top_expected = cfg.bottom_head_m - cfg.domain_length_m
    h_bot_expected = cfg.bottom_head_m
    results.append(CheckResult(
        name="h_top",
        passed=abs(h0 - h_top_expected) < 1e-9,
        message=f"h(top, row 1) = {h0:.6g} m (expected {h_top_expected:.6g} m)",
        details=dict(h_top=h0, expected=h_top_expected),
    ))
    results.append(CheckResult(
        name="h_bottom",
        passed=abs(hN - h_bot_expected) < 1e-9,
        message=(f"h(bottom, row {n_nodes}) = {hN:.6g} m "
                 f"(expected {h_bot_expected:.6g} m = bottom_flow.h_m)"),
        details=dict(h_bottom=hN, expected=h_bot_expected),
    ))
    results.append(CheckResult(
        name="x_top",
        passed=abs(x0 - 0.0) < 1e-9,
        message=f"x(top, row 1) = {x0:.6g} (expected 0)",
        details=dict(x_top=x0),
    ))
    results.append(CheckResult(
        name="x_bottom",
        passed=abs(xN - (-cfg.domain_length_m)) < 1e-9,
        message=f"x(bottom, row {n_nodes}) = {xN:.6g} (expected {-cfg.domain_length_m:.6g})",
        details=dict(x_bottom=xN),
    ))

    # Material breakpoints: row material must equal the shallower material's
    # index at the boundary depth (documented convention, config.material_at_depth).
    for m_prev, m_next in zip(cfg.materials[:-1], cfg.materials[1:]):
        z_boundary = m_prev.z_bottom_m
        row_idx = round(z_boundary / cfg.dz_fine_m)  # 0-based row index, z<1.0 region
        row = node_rows[row_idx]
        row_mat = int(row[3])
        row_x = float(row[1])
        expected_mat = cfg.material_at_depth(z_boundary).index
        results.append(CheckResult(
            name=f"material_breakpoint_z={z_boundary}",
            passed=(row_mat == expected_mat) and (abs(-row_x - z_boundary) < 1e-9),
            message=(f"z={z_boundary} m (row {row_idx + 1}): Mat={row_mat} "
                     f"(expected {expected_mat}, material {cfg.materials[expected_mat - 1].name}), "
                     f"x={row_x:.6g} (z from x = {-row_x:.6g})"),
            details=dict(z_boundary=z_boundary, row_mat=row_mat, expected_mat=expected_mat),
        ))

    # Observation nodes: NObs line + index line follow the node block.
    nobs_line_idx = 3 + n_nodes
    n_obs = int(lines[nobs_line_idx].strip())
    results.append(CheckResult(
        name="n_obs",
        passed=n_obs == len(cfg.obs_absolute_depths_m),
        message=f"PROFILE.DAT NObs = {n_obs} (expected {len(cfg.obs_absolute_depths_m)})",
        details=dict(n_obs=n_obs),
    ))
    if n_obs > 0:
        obs_rows = [int(tok) for tok in lines[nobs_line_idx + 1].split()]
        for depth, row_idx in zip(cfg.obs_absolute_depths_m, obs_rows):
            row = node_rows[row_idx - 1]
            row_x = float(row[1])
            row_z = -row_x
            results.append(CheckResult(
                name=f"obs_depth_{depth}",
                passed=abs(row_z - depth) < 1e-6,
                message=f"Obs node row {row_idx}: z={row_z:.6g} m (expected {depth} m)",
                details=dict(depth=depth, row_idx=row_idx, row_z=row_z),
            ))

    # Conc(1..NS) readback, added 2026-08-05. Row layout written by
    # writers.write_profile_dat is
    #   [idx, x, h, Mat, Lay, Beta, Axz, Bxz, Dxz, Temp, Conc1..ConcNS, SConc1..]
    # so Conc for solute si is token 10+si.
    #
    # The admissible deviation is exactly zero, not a tolerance: writers._f is
    # repr(float(x)), the shortest string that round-trips a double, so parsing it
    # back must return the identical value. A tolerance here would hide precisely
    # the formatting bug this is meant to catch.
    #
    # Until now nothing in the suite ever read these columns -- the IC check
    # re-derived from the config and never saw the file -- so a wrong
    # concentration could reach the solver unchallenged.
    for si, s in enumerate(cfg.solutes):
        parsed = np.array([float(row[10 + si]) for row in node_rows])
        dev = float(np.max(np.abs(parsed - grid.conc_aq_mg_per_L[si, :])))
        results.append(CheckResult(
            name=f"profile_conc[{s}]",
            passed=dev == 0.0,
            message=(f"PROFILE.DAT Conc{si + 1} ({s}) vs grid.conc_aq_mg_per_L "
                     f"over {n_nodes} nodes: max|deviation|={dev!r} (must be "
                     f"exactly 0.0; range {parsed.min():.6g}..{parsed.max():.6g})"),
            details=dict(solute=s, max_abs_deviation=dev,
                         value_min=float(parsed.min()), value_max=float(parsed.max())),
        ))
    return results


def _selector_lines(selector_in_path: Path) -> t.List[str]:
    """Read a written SELECTOR.IN back as lines, independently of the writer."""
    return Path(selector_in_path).read_text(encoding="ascii").splitlines()


def _header_index(lines: t.List[str], prefix: str) -> t.List[int]:
    """Indices of every line whose stripped form starts with ``prefix``."""
    return [i for i, line in enumerate(lines) if line.lstrip().startswith(prefix)]


def check_decay_opt_in(cfg: E1Config) -> t.List[CheckResult]:
    """The decay constant is 0, or its nonzero value was explicitly opted into.

    Ledger D2. Assumption ass:decay sets lambda_i = 0 for all five metals.
    Before 2026-08-12 the key was written into ChPar(jjj+20) (``Omega``, a
    mass-transfer coefficient assembled only when ``lEquil`` is false), so a
    nonzero value was silently IGNORED. It now reaches ChPar(jjj+11)
    (``SinkL1`` = GamL, SOLUTE.FOR:332/690), so a nonzero value is silently
    EFFECTIVE. Both failure modes are closed by requiring the opt-in, which
    ``config.load_config`` enforces; this check records the state in CHECKS.md
    so the archival record carries it too.

    Related: :func:`check_atmosph_ctop` guards the mirror-image defect on the
    other side of the same file set (a key whose name does not describe the
    quantity it controls, ledger D10).
    """
    lam = float(cfg.decay_lambda_dissolved_per_d)
    opt_in = bool(cfg.decay_opt_in)
    results = [CheckResult(
        name="decay_opt_in",
        passed=(lam == 0.0) or opt_in,
        message=(f"decay_lambda_dissolved_per_d={lam:g} /d, "
                 f"enable_first_order_decay={opt_in}; ass:decay specifies "
                 "lambda_i = 0 for all five metals"),
        details=dict(decay_lambda_dissolved_per_d=lam, opt_in=opt_in),
    )]
    if lam > 0.0:
        # Half-life against the simulated period, so a mis-scaled lambda is
        # visible, and the dissolved-only caveat restated with this scenario's
        # own R range rather than a remembered one.
        r_values = [m.retardation(s) for m in cfg.materials for s in cfg.solutes]
        half_life = 0.6931471805599453 / lam
        results.append(CheckResult(
            name="decay_dissolved_phase_only", passed=True, gating=False,
            message=(f"t_1/2 = ln2/lambda = {half_life:.4g} d against tMax = "
                     f"{float(cfg.time['tMax_d']):g} d, but this is the DISSOLVED "
                     "phase only (ChPar(jjj+11)); the sorbed-phase constant "
                     "ChPar(jjj+12) is 0, so total mass decays at about "
                     f"lambda/R with R = {min(r_values):.1f} to {max(r_values):.0f} "
                     f"here, i.e. an apparent bulk half-life of "
                     f"{half_life * min(r_values):.4g} to "
                     f"{half_life * max(r_values):.4g} d"),
            details=dict(half_life_d=half_life, R_min=min(r_values),
                         R_max=max(r_values)),
        ))
    return results


def check_selector_chpar_shape(cfg: E1Config,
                               selector_in_path: Path) -> t.List[CheckResult]:
    """Pin the written ChPar rows: token count, isotherm, decay slot, omega slot.

    ``INPUT.FOR:1337`` reads ``(ChPar(jjj+j,M), j=7,20)`` positionally, with no
    leading material index (INPUT.FOR:1334 uses ``M`` only as the loop variable).
    A single extra or missing token shifts every field left or right and silently
    activates Langmuir sorption (``nu != 0``, INPUT.FOR:1339). The engine reports
    nothing. That has already happened once in this project, and until 2026-08-12
    nothing in this module read a SELECTOR.IN row width.

    Expectations for the freely-configurable quantities are taken from the
    CONFIG, never from a constant: ``ks`` from ``transport.kd_L_per_kg`` and the
    decay slot from ``transport.decay_lambda_dissolved_per_d``. Pinning those
    against literals would make the check silently disagree with a config that
    legitimately changed them, and would leave the one slot moved on 2026-08-12
    unverified.

    The isotherm is the exception and is checked BOTH ways -- against
    ``solver.linear_isotherm`` (writer fidelity) and against the constants
    :data:`LINEAR_ISOTHERM_NU` / :data:`LINEAR_ISOTHERM_BETA` (model intent).
    A config-versus-config comparison alone cannot fail: ``nu: 0.5`` would be
    faithfully written, activate Langmuir sorption in the engine, and be
    certified PASS while every retardation factor in the manuscript still
    assumed ``s = Kd*c``.

    Parameters
    ----------
    cfg : E1Config
    selector_in_path : Path
        The just-written SELECTOR.IN, parsed back from disk so that writer bugs
        are caught rather than re-asserted.

    Returns
    -------
    list[CheckResult]
    """
    lines = _selector_lines(selector_in_path)
    header_rows = _header_index(lines, "Mat     ks")
    results: t.List[CheckResult] = []

    results.append(CheckResult(
        name="chpar_blocks",
        passed=len(header_rows) == cfg.n_solutes,
        message=(f"SELECTOR.IN carries {len(header_rows)} ChPar header row(s) "
                 f"(expected one per solute, i.e. {cfg.n_solutes})"),
        details=dict(n_blocks=len(header_rows), n_solutes=cfg.n_solutes),
    ))
    if len(header_rows) != cfg.n_solutes:
        return results

    nu_expected = float(cfg.solver["linear_isotherm"]["nu"])
    beta_expected = float(cfg.solver["linear_isotherm"]["beta"])
    decay_expected = float(cfg.decay_lambda_dissolved_per_d)

    for si, hdr_i in enumerate(header_rows):
        s = cfg.solutes[si]
        for k, m in enumerate(cfg.materials):
            row = lines[hdr_i + 1 + k]
            toks = row.split()
            tag = f"{s},{m.name}"
            ok_count = len(toks) == N_CHPAR_TOKENS
            results.append(CheckResult(
                name=f"chpar_tokens[{tag}]",
                passed=ok_count,
                message=(f"ChPar row has {len(toks)} tokens (must be exactly "
                         f"{N_CHPAR_TOKENS}: ks nu beta kg mu_lw mu_ls mu_lg "
                         "mu_sw mu_ss mu_sg gamma_w gamma_s gamma_g omega; NO "
                         "leading material index)"),
                details=dict(solute=s, material=m.name, n_tokens=len(toks),
                             row=row),
            ))
            if not ok_count:
                continue

            ks_v, nu_v, beta_v = float(toks[0]), float(toks[1]), float(toks[2])
            decay_v, omega_v = float(toks[4]), float(toks[13])
            ks_expected = float(m.kd_L_per_kg[s])

            results.append(CheckResult(
                name=f"chpar_ks[{tag}]",
                passed=ks_v == ks_expected,
                message=(f"token 1 ks = {ks_v!r} L/kg (must equal the configured "
                         f"Kd {ks_expected!r}; exact equality, writers._f "
                         "round-trips)"),
                details=dict(solute=s, material=m.name, ks=ks_v,
                             expected=ks_expected),
            ))
            # TWO arms, deliberately. (a) writer fidelity: the emitted tokens
            # equal the configured ones. (b) model intent: those tokens are the
            # LINEAR pair. Arm (a) alone compares the config against itself and
            # therefore cannot fail for any config -- `nu: 0.5` would activate
            # Langmuir sorption in the engine and still be certified PASS, while
            # every R in tab:e1-R and the whole Zd index continued to assume
            # s = Kd*c. Arm (b) is what makes this check able to fail.
            model_linear = (nu_v == LINEAR_ISOTHERM_NU
                            and beta_v == LINEAR_ISOTHERM_BETA)
            writer_faithful = (nu_v == nu_expected) and (beta_v == beta_expected)
            results.append(CheckResult(
                name=f"chpar_isotherm[{tag}]",
                passed=model_linear and writer_faithful,
                message=(f"token 2 nu = {nu_v:g} and token 3 beta = {beta_v:g} "
                         f"must BOTH (a) equal the configured "
                         f"solver.linear_isotherm (nu = {nu_expected:g}, beta = "
                         f"{beta_expected:g}) -- writer fidelity -- AND (b) be "
                         f"the linear pair nu = {LINEAR_ISOTHERM_NU:g}, beta = "
                         f"{LINEAR_ISOTHERM_BETA:g}, the only isotherm this "
                         "model documents (sec:retard, R = 1 + rho_b*Kd/theta). "
                         "nu > 0 selects Langmuir (INPUT.FOR:1339) and beta != 1 "
                         "selects Freundlich (INPUT.FOR:1341), either of which "
                         "replaces the sorption model every reported R assumes. "
                         f"Here (a) {'holds' if writer_faithful else 'FAILS'}, "
                         f"(b) {'holds' if model_linear else 'FAILS'}"),
                details=dict(solute=s, material=m.name, nu=nu_v, beta=beta_v,
                             nu_expected=nu_expected, beta_expected=beta_expected,
                             nu_linear=LINEAR_ISOTHERM_NU,
                             beta_linear=LINEAR_ISOTHERM_BETA,
                             writer_faithful=writer_faithful,
                             model_linear=model_linear),
            ))
            results.append(CheckResult(
                name=f"chpar_decay_slot[{tag}]",
                passed=decay_v == decay_expected,
                message=(f"token 5 = ChPar(jjj+11) = engine SinkL1 (GamL, "
                         f"dissolved-phase first-order decay, SOLUTE.FOR:332/690) "
                         f"= {decay_v!r} /d; must equal the configured "
                         f"transport.decay_lambda_dissolved_per_d = "
                         f"{decay_expected!r} /d"),
                details=dict(solute=s, material=m.name, decay=decay_v,
                             expected=decay_expected),
            ))
            results.append(CheckResult(
                name=f"chpar_omega_zero[{tag}]",
                passed=omega_v == 0.0,
                message=(f"token 14 = ChPar(jjj+20) = engine Alfa (Omega, the "
                         f"mobile/immobile mass-transfer coefficient, "
                         f"SOLUTE.FOR:370) = {omega_v:g}; must be 0 while lEquil "
                         "is true, and it is never the decay slot (ledger D2 "
                         "wrote lambda here until 2026-08-12)"),
                details=dict(solute=s, material=m.name, omega=omega_v),
            ))
    return results


def check_selector_solute_bc(cfg: E1Config,
                             selector_in_path: Path) -> t.List[CheckResult]:
    """The written kTopCh/kBotCh integers match the configured boundary types.

    Ledger D9: ``boundary_conditions.top_solute.type`` and
    ``bottom_solute.type`` were read by nobody, while ``write_selector_in``
    emitted the string literals ``-1`` and ``0``. The YAML and the file could
    disagree without any signal. They are now looked up from
    ``config.K_TOP_CH_CODES`` / ``K_BOT_CH_CODES``; this closes the loop by
    reading the emitted file back.

    Parameters
    ----------
    cfg : E1Config
    selector_in_path : Path

    Returns
    -------
    list[CheckResult]
    """
    lines = _selector_lines(selector_in_path)
    hdr = _header_index(lines, "kTopSolute")
    results: t.List[CheckResult] = []
    if len(hdr) != 1:
        results.append(CheckResult(
            name="solute_bc_header",
            passed=False,
            message=(f"expected exactly one 'kTopSolute ...' header line in "
                     f"SELECTOR.IN, found {len(hdr)}"),
            details=dict(n_headers=len(hdr)),
        ))
        return results

    toks = lines[hdr[0] + 1].split()
    ns = cfg.n_solutes
    expected_tokens = 2 + 2 * ns
    results.append(CheckResult(
        name="solute_bc_tokens",
        passed=len(toks) == expected_tokens,
        message=(f"solute BC row has {len(toks)} tokens (expected "
                 f"{expected_tokens} = kTopCh + {ns} cTop + kBotCh + {ns} cBot; "
                 "INPUT.FOR:1395)"),
        details=dict(n_tokens=len(toks), expected=expected_tokens),
    ))
    if len(toks) != expected_tokens:
        return results

    top_type = str(cfg.bc["top_solute"]["type"])
    bot_type = str(cfg.bc["bottom_solute"]["type"])
    ktopch, kbotch = int(toks[0]), int(toks[1 + ns])
    results.append(CheckResult(
        name="solute_bc_kTopCh",
        passed=ktopch == K_TOP_CH_CODES[top_type],
        message=(f"kTopCh = {ktopch} for top_solute.type={top_type!r} (expected "
                 f"{K_TOP_CH_CODES[top_type]}, HYDRUS-1D 4.08 manual Table 12.6)"),
        details=dict(kTopCh=ktopch, type=top_type),
    ))
    results.append(CheckResult(
        name="solute_bc_kBotCh",
        passed=kbotch == K_BOT_CH_CODES[bot_type],
        message=(f"kBotCh = {kbotch} for bottom_solute.type={bot_type!r} "
                 f"(expected {K_BOT_CH_CODES[bot_type]}, same table)"),
        details=dict(kBotCh=kbotch, type=bot_type),
    ))

    ctop_cfg = cfg.bc["top_solute"]["cTop_mg_per_L"]
    for i, s in enumerate(cfg.solutes):
        written = float(toks[1 + i])
        expected = float(ctop_cfg[s])
        results.append(CheckResult(
            name=f"selector_cTop[{s}]",
            passed=written == expected,
            message=(f"SELECTOR.IN cTop({i + 1}) = {written!r} mg/L (configured "
                     f"{expected!r}). With lWLayer true this is the pond's own "
                     "initial concentration, not the influent -- HYDRUS.FOR:634 "
                     "integrates it while ponded and TIME.FOR:196 overwrites it "
                     "from ATMOSPH.IN once the pond is gone (ledger D10)"),
            details=dict(solute=s, written=written, expected=expected),
        ))
        cbot_written = float(toks[2 + ns + i])
        results.append(CheckResult(
            name=f"selector_cBot[{s}]",
            passed=cbot_written == 0.0,
            message=(f"SELECTOR.IN cBot({i + 1}) = {cbot_written!r} mg/L. Still "
                     "hardcoded 0.0 and unread by kBotCh=0 (SOLUTE.FOR:823-827); "
                     "config.load_config rejects the bottom types that would read "
                     "it. Pinned so that wiring it becomes a visible change"),
            details=dict(solute=s, cBot=cbot_written),
        ))
    return results


def check_atmosph_ctop(cfg: E1Config,
                       atmosph_in_path: Path) -> t.List[CheckResult]:
    """Every ATMOSPH.IN record carries the configured influent concentration.

    Ledger D10. This column had no configuration surface and was hardcoded 0.0
    for all 3650 records; ``boundary_conditions.top_solute.cTop_atmosph_mg_per_L``
    now drives it. It is a DIFFERENT quantity from the SELECTOR.IN ``cTop``
    (influent concentration vs. the pond's own mixed concentration, TIME.FOR:196
    and HYDRUS.FOR:630-636), so the two are checked separately and a difference
    between them is REPORTED, never gated: clean rain falling onto a loaded pond
    is a legitimate configuration, it just has to be deliberate.

    Parameters
    ----------
    cfg : E1Config
    atmosph_in_path : Path
        The just-written ATMOSPH.IN, parsed back from disk.

    Returns
    -------
    list[CheckResult]
    """
    lines = Path(atmosph_in_path).read_text(encoding="ascii").splitlines()
    results: t.List[CheckResult] = []

    hdr = [i for i, ln in enumerate(lines) if ln.lstrip().startswith("tAtm")]
    if len(hdr) != 1:
        results.append(CheckResult(
            name="atmosph_header",
            passed=False,
            message=(f"expected exactly one 'tAtm ...' header line in "
                     f"ATMOSPH.IN, found {len(hdr)}"),
            details=dict(n_headers=len(hdr)),
        ))
        return results

    records = []
    for ln in lines[hdr[0] + 1:]:
        if ln.startswith("end"):
            break
        records.append(ln.split())

    max_al = int(lines[3].strip())
    results.append(CheckResult(
        name="atmosph_record_count",
        passed=len(records) == max_al,
        message=(f"ATMOSPH.IN carries {len(records)} data records against the "
                 f"declared MaxAL = {max_al}; the engine reads exactly MaxAL of "
                 "them (INPUT.FOR/TIME.FOR::SetBC), so a mismatch silently "
                 "truncates or overruns the forcing"),
        details=dict(n_records=len(records), MaxAL=max_al),
    ))

    ns = cfg.n_solutes
    expected_tokens = 11 + 2 * ns
    bad_width = [i for i, r in enumerate(records) if len(r) != expected_tokens]
    results.append(CheckResult(
        name="atmosph_record_width",
        passed=not bad_width,
        message=(f"every ATMOSPH.IN record must carry {expected_tokens} tokens "
                 f"(tAtm Prec rSoil rRoot hCritA rB hB ht tTop tBot Ampl + "
                 f"{ns} x (cTop cBot); TIME.FOR:86-87 reads 21 items for NS=5); "
                 f"{len(bad_width)} record(s) differ"),
        details=dict(expected_tokens=expected_tokens,
                     n_bad=len(bad_width), first_bad=bad_width[:5]),
    ))

    if not bad_width:
        for si, s in enumerate(cfg.solutes):
            expected = float(cfg.atmosph_cTop_mg_per_L[s])
            written = {float(r[11 + 2 * si]) for r in records}
            ok = written == {expected}
            results.append(CheckResult(
                name=f"atmosph_cTop[{s}]",
                passed=ok,
                message=(f"ATMOSPH.IN cTop{si + 1} ({s}) over {len(records)} "
                         f"records: {sorted(written)!r} against the configured "
                         f"cTop_atmosph_mg_per_L = {expected!r} mg/L"),
                details=dict(solute=s, expected=expected,
                             distinct_written=sorted(written)),
            ))
            cbot_written = {float(r[12 + 2 * si]) for r in records}
            results.append(CheckResult(
                name=f"atmosph_cBot[{s}]",
                passed=cbot_written == {0.0},
                message=(f"ATMOSPH.IN cBot{si + 1} ({s}): {sorted(cbot_written)!r}. "
                         "Still hardcoded and still a hidden source -- TIME.FOR:168 "
                         "overwrites the SELECTOR.IN cBot from this column at every "
                         "record, the same defect D10 describes for cTop. Pinned at "
                         "0.0 so that wiring it becomes a visible change"),
                details=dict(solute=s, distinct_written=sorted(cbot_written)),
            ))

            selector_value = float(cfg.bc["top_solute"]["cTop_mg_per_L"][s])
            results.append(CheckResult(
                name=f"ctop_sources_agree[{s}]",
                passed=(selector_value == expected), gating=False,
                message=(f"SELECTOR.IN cTop = {selector_value!r} mg/L (pond initial "
                         f"concentration) vs ATMOSPH.IN cTop = {expected!r} mg/L "
                         "(influent). These are different quantities, so a "
                         "difference is legitimate and is reported, not gated -- "
                         "but it should be deliberate (ledger D10)"),
                details=dict(solute=s, selector_cTop=selector_value,
                             atmosph_cTop=expected),
            ))
    return results


def check_engine_effective_lequil(cfg: E1Config,
                                  selector_in_path: Path) -> t.List[CheckResult]:
    """Assert the value of ``lEquil`` the ENGINE will actually use is True.

    ``sec:retard`` claims linear equilibrium sorption. The obvious way to check
    that -- read the ``lEquil`` token out of SELECTOR.IN Block A -- would be
    worthless, because the engine discards it. ``INPUT.FOR:1317`` sets
    ``lEquil=.true.`` unconditionally on entry to ``ChemIn``, and
    ``INPUT.FOR:1321`` then overrides it::

        if(ChPar(3,M).lt.1..or.ChPar(4,M).gt.0..or.lBact) lEquil=.false.

    So the Block-A value is ignored in both directions, and a check that read it
    would report PASS on a statement the engine never honours. This function
    replicates the line above from the numbers the templater actually emits and
    asserts the RESULT, which means it can fail on a real misconfiguration.

    The three inputs, all read back from the written file:

    * ``ChPar(3,M)`` -- token 3 of each ``bulk.d DisperL frac mobile_wc`` row,
      the fraction of exchange sites in equilibrium with the mobile water
      (``solver.frac_equilibrium_sites``).
    * ``ChPar(4,M)`` -- token 4 of the same row. This is the IMMOBILE water
      content (the engine's own header calls it "Immobile WC", INPUT.FOR:1425,
      and INPUT.FOR:1323 switches mobile/immobile transport on when it is
      POSITIVE). The templater's column label ``mobile_wc`` and the YAML key
      ``solver.mobile_water_content_fraction`` are both mislabels, retained only
      because they are part of archived artefacts.
    * ``lBact`` -- INPUT.FOR:1298-1299 sets it true iff the ``iBacter`` token of
      the Block F row equals 1.

    Parameters
    ----------
    cfg : E1Config
    selector_in_path : Path

    Returns
    -------
    list[CheckResult]
    """
    lines = _selector_lines(selector_in_path)
    results: t.List[CheckResult] = []

    hdr = _header_index(lines, "bulk.d")
    fblock = _header_index(lines, "Epsi")
    if len(hdr) != 1 or len(fblock) != 1:
        results.append(CheckResult(
            name="lequil_blocks_found",
            passed=False,
            message=(f"could not locate the solute blocks in SELECTOR.IN: found "
                     f"{len(hdr)} 'bulk.d ...' header(s) and {len(fblock)} "
                     "'Epsi ...' header(s), expected one of each"),
            details=dict(n_bulk=len(hdr), n_epsi=len(fblock)),
        ))
        return results

    f_row = lines[fblock[0] + 1].split()
    i_bacter = int(f_row[10])
    l_bact = (i_bacter == 1)

    frac_values, immobile_values = [], []
    for k, m in enumerate(cfg.materials):
        row = lines[hdr[0] + 1 + k].split()
        frac_values.append(float(row[2]))
        immobile_values.append(float(row[3]))

    trips = [(m.name, f, w) for m, f, w in
             zip(cfg.materials, frac_values, immobile_values)
             if f < 1.0 or w > 0.0]
    effective = not (trips or l_bact)

    results.append(CheckResult(
        name="engine_effective_lEquil",
        passed=effective,
        message=(f"engine-effective lEquil = {effective} (INPUT.FOR:1321 applied "
                 f"to the emitted values: ChPar(3) = frac = {frac_values}, "
                 f"ChPar(4) = IMMOBILE water content = {immobile_values}, "
                 f"iBacter = {i_bacter} so lBact = {l_bact}). sec:retard "
                 "specifies linear equilibrium sorption, so True is required"
                 + ("" if effective else
                    f"; materials forcing it false: {trips}")),
        details=dict(effective_lEquil=effective, frac=frac_values,
                     immobile_water_content=immobile_values,
                     iBacter=i_bacter, lBact=l_bact),
    ))

    # The Block-A token, reported and never gated: it is what the file says, and
    # the engine ignores it. Recording both makes the discrepancy visible if one
    # ever appears, without pretending the written value matters.
    a_hdr = _header_index(lines, "lWat  lChem")
    if len(a_hdr) == 1:
        written = lines[a_hdr[0] + 1].split()[9]
        results.append(CheckResult(
            name="selector_lEquil_written", passed=True, gating=False,
            message=(f"SELECTOR.IN Block A lEquil token = {written!r}; this value "
                     "is DISCARDED by INPUT.FOR:1317 before INPUT.FOR:1321 "
                     "recomputes it, so it is recorded, not gated (ledger D8)"),
            details=dict(written=written),
        ))
    return results


def check_selector_isothermal(cfg: E1Config,
                              selector_in_path: Path) -> t.List[CheckResult]:
    """Assert the emitted ``lTemp`` is the isothermal default, and report lTort.

    ``lTemp`` is not exposed as a settable key and must not be: setting it true
    makes ``HYDRUS.FOR:268`` call ``TempIn``, which reads a Block D (heat
    transport parameters) that :func:`e1.writers.write_selector_in` NEVER emits.
    The engine would then consume the solute block as heat parameters -- exactly
    the silent-misparse failure class this project already documents for
    pre-4.08 input. Its only legal value is its default, so a key would be
    meaningless; the emitted token is pinned here instead. Emit Block D before
    changing this.

    ``lTort`` is the one flag of ledger D8's three that IS configurable
    (``physics.lTort``), so two different things are checked, and only one of
    them is gated:

    * GATING -- the token in the file equals ``physics.lTort``. This is a writer
      check: it catches the value being dropped or inverted on its way out.
      Gating on ``lTort == True`` instead would make the new key unusable, which
      would defeat the point of exposing the choice at all.
    * REPORTED, not gating -- ``physics.lTort: false`` contradicts ``eq:tort`` in
      model_description.tex, which specifies the tortuosity correction
      (INPUT.FOR:1296; false sets ``TauW = TauG = 1``, SOLUTE.FOR:1034-1049).
      That is a documented modelling change, not a defect, so it belongs in
      CHECKS.md rather than blocking the run.

    Parameters
    ----------
    cfg : E1Config
    selector_in_path : Path

    Returns
    -------
    list[CheckResult]
    """
    lines = _selector_lines(selector_in_path)
    results: t.List[CheckResult] = []

    a_hdr = _header_index(lines, "lWat  lChem")
    if len(a_hdr) == 1:
        l_temp = lines[a_hdr[0] + 1].split()[2]
        results.append(CheckResult(
            name="selector_lTemp_isothermal",
            passed=l_temp == "f",
            message=(f"SELECTOR.IN Block A lTemp token = {l_temp!r}; must be 'f'. "
                     "lTemp=t makes HYDRUS.FOR:268 call TempIn, which reads a "
                     "Block D that write_selector_in does not emit, so the solute "
                     "block would be parsed as heat-transport parameters. Not a "
                     "settable key for that reason (ass:water, isothermal)"),
            details=dict(lTemp=l_temp),
        ))
    else:
        results.append(CheckResult(
            name="selector_lTemp_isothermal", passed=False,
            message=(f"expected exactly one 'lWat  lChem ...' header in "
                     f"SELECTOR.IN, found {len(a_hdr)}"),
            details=dict(n_headers=len(a_hdr)),
        ))

    f_hdr = _header_index(lines, "Epsi")
    if len(f_hdr) == 1:
        l_tort = lines[f_hdr[0] + 1].split()[9]
        expected = "t" if cfg.physics["lTort"] else "f"
        results.append(CheckResult(
            name="selector_lTort",
            passed=l_tort == expected,
            message=(f"SELECTOR.IN Block F lTort token = {l_tort!r} for "
                     f"physics.lTort={cfg.physics['lTort']} (expected "
                     f"{expected!r}); the emitted flag must match the config"),
            details=dict(lTort=l_tort, configured=cfg.physics["lTort"]),
        ))
        if not cfg.physics["lTort"]:
            results.append(CheckResult(
                name="lTort_matches_eq_tort", passed=False, gating=False,
                message=("physics.lTort is false, so the engine sets "
                         "TauW = TauG = 1 (SOLUTE.FOR:1034-1049) and applies no "
                         "tortuosity correction. model_description.tex eq:tort "
                         "specifies one. Deliberate override or not, it is "
                         "recorded here and needs a ledger entry"),
                details=dict(lTort=False),
            ))
    else:
        results.append(CheckResult(
            name="selector_lTort", passed=False,
            message=(f"expected exactly one 'Epsi ...' header in SELECTOR.IN, "
                     f"found {len(f_hdr)}"),
            details=dict(n_headers=len(f_hdr)),
        ))
    return results


def run_self_validation(cfg: E1Config, grid: Grid, profile_dat_path: Path,
                        *, selector_in_path: Path | None = None,
                        atmosph_in_path: Path | None = None,
                        ) -> t.List[CheckResult]:
    """Run all pre-run self-validation checks; raise if any fail.

    Parameters
    ----------
    cfg : E1Config
    grid : Grid
    profile_dat_path : Path
        Path to the just-written PROFILE.DAT (checked #4 requires the
        file to already exist on disk).
    selector_in_path : Path, optional
        Path to the just-written SELECTOR.IN. Keyword-only WITH A DEFAULT on
        purpose: this function has four call sites (``run_s0.py:68``,
        ``scripts/run_a13_sweep.py:119``, ``scripts/run_v12.py:200``,
        ``scripts/v12_make_configs.py:1590``), none of which is edited here, and
        a positional parameter would break all four. When omitted the file is
        looked for beside PROFILE.DAT, which is where
        :func:`e1.writers.write_all_inputs` puts it -- so the SELECTOR.IN checks
        do run at all four sites rather than being silently skipped. If the file
        is genuinely absent, that fact is reported as a failed check rather than
        passed over.
    atmosph_in_path : Path, optional
        Path to the just-written ATMOSPH.IN. Same convention and same reason as
        ``selector_in_path``.

    Returns
    -------
    list[CheckResult]
        Every result, gating and non-gating alike. Returning normally means no
        *gating* check failed; it does NOT mean every check passed. Non-gating
        failures are present in this list and must be reported by the caller --
        use :func:`summarize_self_validation` rather than ``len(results)``.

    Raises
    ------
    SelfValidationError
        If any check with ``gating=True`` fails; the message lists every such
        failure with its computed vs. expected values. Non-gating failures never
        raise (see :class:`CheckResult`).
    """
    profile_dat_path = Path(profile_dat_path)
    if selector_in_path is None:
        selector_in_path = profile_dat_path.parent / "SELECTOR.IN"
    selector_in_path = Path(selector_in_path)
    if atmosph_in_path is None:
        atmosph_in_path = profile_dat_path.parent / "ATMOSPH.IN"
    atmosph_in_path = Path(atmosph_in_path)

    results: t.List[CheckResult] = []
    results += check_retardation(cfg)
    results += check_solute_ic(cfg, grid)
    results += check_ic_index_identity(cfg, grid)
    results += check_ic_theta_basis(cfg, grid)
    results += check_pseudo_solute(cfg)
    results += check_grid_peclet_and_courant(cfg)
    results += check_profile_dat_geometry(cfg, grid, profile_dat_path)
    results += check_decay_opt_in(cfg)
    if selector_in_path.is_file():
        results += check_selector_chpar_shape(cfg, selector_in_path)
        results += check_selector_solute_bc(cfg, selector_in_path)
        results += check_engine_effective_lequil(cfg, selector_in_path)
        results += check_selector_isothermal(cfg, selector_in_path)
    else:
        results.append(CheckResult(
            name="selector_in_present",
            passed=False,
            message=(f"SELECTOR.IN not found at {selector_in_path}; the ChPar "
                     "shape and solute-BC checks could not run. Pass "
                     "selector_in_path= explicitly if the file lives elsewhere."),
            details=dict(path=str(selector_in_path)),
        ))
    if atmosph_in_path.is_file():
        results += check_atmosph_ctop(cfg, atmosph_in_path)
    else:
        results.append(CheckResult(
            name="atmosph_in_present",
            passed=False,
            message=(f"ATMOSPH.IN not found at {atmosph_in_path}; the influent "
                     "concentration check could not run. Pass atmosph_in_path= "
                     "explicitly if the file lives elsewhere."),
            details=dict(path=str(atmosph_in_path)),
        ))

    # Only gating failures stop the run. A non-gating failure is a known,
    # documented defect (currently just D19 on the pre-2026-08-05 configs); it is
    # still rendered in CHECKS.md and still reported by the caller.
    failed = [r for r in results if r.gating and not r.passed]
    if failed:
        detail = "\n".join(f"  - [{r.name}] {r.message}" for r in failed)
        raise SelfValidationError(
            f"{len(failed)}/{len(results)} pre-run self-validation checks FAILED:\n{detail}"
        )
    return results


def summarize_self_validation(results: t.List[CheckResult]) -> dict:
    """Counts for a run summary: total, gating passes, and non-gating failures.

    Callers should print these rather than ``len(results)/len(results)``, which
    became a false statement once non-gating checks existed.
    """
    gating = [r for r in results if r.gating]
    reported = [r for r in results if not r.gating]
    return dict(
        total=len(results),
        gating_total=len(gating),
        gating_passed=sum(1 for r in gating if r.passed),
        reported_total=len(reported),
        reported_failed=sum(1 for r in reported if not r.passed),
        reported_failures=[r.name for r in reported if not r.passed],
    )


# =============================================================================
# Post-run mechanical checks
# =============================================================================

def mechanical_checks(
    cfg: E1Config,
    run_result: RunResult,
    t_level: pd.DataFrame,
    balance_summary: dict,
    nod_inf: pd.DataFrame,
) -> t.List[CheckResult]:
    """Compute the brief's mechanical run-check gates from parsed S0 outputs.

    Parameters
    ----------
    cfg : E1Config
    run_result : RunResult
        Return value of :func:`e1.runner.run_engine`.
    t_level : pd.DataFrame
        Output of :func:`e1.parsers.parse_t_level`.
    balance_summary : dict
        Output of :func:`e1.parsers.summarize_balance`.
    nod_inf : pd.DataFrame
        Output of :func:`e1.parsers.parse_nod_inf`.

    Returns
    -------
    list[CheckResult]
        Findings are reported, not hidden, even when a gate is exceeded
        (per the brief: "flag if exceeded -- do not hide").
    """
    results: t.List[CheckResult] = []

    results.append(CheckResult(
        name="exit_code_0",
        passed=run_result.exit_code == 0,
        message=f"Engine exit code = {run_result.exit_code}",
        details=dict(exit_code=run_result.exit_code),
    ))

    mb_target = 0.1  # % , criterion C4
    max_watbalr = balance_summary["max_abs_WatBalR_pct"]
    results.append(CheckResult(
        name="mass_balance_water_C4",
        passed=bool(max_watbalr <= mb_target),
        message=f"max |WatBalR| over all print times = {max_watbalr:.4g}% (C4 target < {mb_target}%)",
        details=dict(max_abs_WatBalR_pct=max_watbalr),
    ))
    for solute_idx, val in sorted(balance_summary["max_abs_CncBalR_pct"].items()):
        solute_idx = int(solute_idx)
        sname = cfg.solutes[solute_idx - 1] if solute_idx - 1 < len(cfg.solutes) else str(solute_idx)
        results.append(CheckResult(
            name=f"mass_balance_solute_C4[{sname}]",
            passed=bool(val <= mb_target),
            message=f"max |CncBalR| for {sname} (solute {solute_idx}) = {val:.4g}% (C4 target < {mb_target}%)",
            details=dict(solute=sname, max_abs_CncBalR_pct=val),
        ))

    t_pond = float(cfg.bc["top_flow"]["T_pond_d"])
    h_pond = float(cfg.bc["top_flow"]["h_pond_m"])
    prec_ponded = float(cfg.bc["top_flow"]["prec_ponded_m_per_d"])
    prec_post = float(cfg.bc["top_flow"]["prec_postpond_m_per_d"])

    pond_mask = (t_level["time"] >= 1.0) & (t_level["time"] <= t_pond)
    vtop_pond = t_level.loc[pond_mask, "vTop"]
    htop_pond = t_level.loc[pond_mask, "hTop"]

    if len(vtop_pond) > 0:
        vmin, vmed, vmax = float(vtop_pond.min()), float(vtop_pond.median()), float(vtop_pond.max())
        abs_vmax = float(vtop_pond.abs().max())
        results.append(CheckResult(
            name="vtop_ponding_below_supply",
            passed=bool(abs_vmax < prec_ponded),
            message=(f"vTop during ponding (t in [1,{t_pond:g}] d): "
                     f"min={vmin:.4g}, median={vmed:.4g}, max={vmax:.4g} m/d "
                     f"(|vTop| max={abs_vmax:.4g} m/d, gate: < {prec_ponded:g} m/d)"),
            details=dict(min=vmin, median=vmed, max=vmax, abs_max=abs_vmax),
        ))
        htmin, htmed, htmax = float(htop_pond.min()), float(htop_pond.median()), float(htop_pond.max())
        results.append(CheckResult(
            name="htop_ponding_near_hpond",
            passed=bool(abs(htmed - h_pond) < 0.01),
            message=(f"hTop during ponding (t in [1,{t_pond:g}] d): "
                     f"min={htmin:.4g}, median={htmed:.4g}, max={htmax:.4g} m "
                     f"(gate: median within 0.01 m of h_pond={h_pond:g} m)"),
            details=dict(min=htmin, median=htmed, max=htmax),
        ))
    else:
        results.append(CheckResult(
            name="vtop_ponding_below_supply", passed=False,
            message="No T_LEVEL.OUT rows found in t in [1, T_pond] -- cannot evaluate ponding gate",
        ))

    postpond_mask = t_level["time"] > t_pond
    vtop_post = t_level.loc[postpond_mask, "vTop"]
    if len(vtop_post) > 0:
        vmin, vmed, vmax = float(vtop_post.min()), float(vtop_post.median()), float(vtop_post.max())
        rel_err = abs(vmed - (-prec_post)) / prec_post
        results.append(CheckResult(
            name="vtop_postpond_near_flux",
            passed=bool(rel_err < 0.05),
            message=(f"vTop after t={t_pond:g} d: min={vmin:.4g}, median={vmed:.4g}, "
                     f"max={vmax:.4g} m/d (expected approx {-prec_post:g} m/d, "
                     f"rel.err of median={rel_err:.3%})"),
            details=dict(min=vmin, median=vmed, max=vmax, rel_err=rel_err),
        ))

    n_print_times = len(cfg.time["print_times_d"])
    times_present = sorted(nod_inf["time"].unique()) if not nod_inf.empty else []
    matched = [t_req for t_req in cfg.time["print_times_d"]
               if any(abs(t_req - tp) < 1e-3 for tp in times_present)]
    nodes_per_time = (
        nod_inf.groupby("time")["node"].count().to_dict() if not nod_inf.empty else {}
    )
    all_251 = all(v == cfg.expected_node_count for v in nodes_per_time.values()) if nodes_per_time else False
    conc_cols_present = all(f"conc_{s}" in nod_inf.columns for s in cfg.solutes) if not nod_inf.empty else False
    results.append(CheckResult(
        name="nod_inf_all_print_times",
        passed=bool(len(matched) == n_print_times and all_251 and conc_cols_present),
        message=(f"NOD_INF.OUT: {len(matched)}/{n_print_times} required print times found "
                 f"(times in file: {times_present}); node count per block: "
                 f"{sorted(set(nodes_per_time.values()))} (expected [{cfg.expected_node_count}]); "
                 f"{cfg.n_solutes}-solute conc columns present: {conc_cols_present}"),
        details=dict(times_present=times_present, nodes_per_time=nodes_per_time),
    ))

    results.append(CheckResult(
        name="runtime",
        passed=True,
        message=f"Engine wall-clock runtime = {run_result.runtime_seconds:.3f} s",
        details=dict(runtime_seconds=run_result.runtime_seconds),
    ))

    return results


# =============================================================================
# CHECKS.md rendering
# =============================================================================

def render_checks_md(
    cfg: E1Config,
    self_validation: t.List[CheckResult],
    mechanical: t.List[CheckResult],
    run_result: RunResult,
) -> str:
    """Render the self-validation and mechanical check results to Markdown.

    Parameters
    ----------
    cfg : E1Config
    self_validation : list[CheckResult]
    mechanical : list[CheckResult]
    run_result : RunResult

    Returns
    -------
    str
        Markdown text, written verbatim to ``src/e1/CHECKS.md``.
    """
    lines: t.List[str] = []
    a = lines.append

    a(f"# E1 {cfg.scenario_id} -- mechanical check results")
    a("")
    a(f"Generated from the actual executed run in `{run_result.workspace_dir}`.")
    a("")
    a(f"- Engine exit code: **{run_result.exit_code}**")
    a(f"- Wall-clock runtime: **{run_result.runtime_seconds:.3f} s**")
    a("")

    a("## 1. Pre-run self-validation (gating assertions passed before the engine ran)")
    a("")
    a("| Check | Result | Detail |")
    a("|---|---|---|")
    for r in self_validation:
        if r.passed:
            status = "PASS"
        else:
            # A non-gating failure is a known documented defect, not a surprise;
            # it is shown as a failure but flagged as deliberately not blocking.
            status = "FAIL" if r.gating else "FAIL (reported, not gating)"
        a(f"| {r.name} | {status} | {r.message} |")
    sv = summarize_self_validation(self_validation)
    a("")
    a(f"**{sv['gating_passed']}/{sv['gating_total']} gating self-validation checks "
      f"passed** (of {sv['total']} total).")
    if sv["reported_failed"]:
        a("")
        a(f"{sv['reported_failed']} non-gating check(s) failed and are reported "
          f"rather than blocking: `{'`, `'.join(sv['reported_failures'])}`.")
    a("")

    a("## 2. Mechanical run checks (from the actual S0 outputs)")
    a("")
    a("| Check | Result | Detail |")
    a("|---|---|---|")
    for r in mechanical:
        status = "PASS" if r.passed else "FLAG"
        a(f"| {r.name} | {status} | {r.message} |")
    n_pass_m = sum(r.passed for r in mechanical)
    a("")
    a(f"**{n_pass_m}/{len(mechanical)} mechanical checks within gate.**")
    a("")
    a("No physics interpretation (wetting-front ordering, perching, chromatographic "
      "separation, etc.) is performed here; that is left to the analyst.")

    return "\n".join(lines) + "\n"
