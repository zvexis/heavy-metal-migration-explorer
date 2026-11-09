"""The contamination index Zd -- one implementation, used everywhere.

Eq. zd-def of model_description.tex:

    Zd(z,t) = sum_{i in M} C*_i(z,t) / C_b,i  -  (n-1),    n = 5, Mn excluded

with C*_i the SOLID-PHASE TOTAL [mg/kg]. HYDRUS transports aqueous concentrations,
so Variant 1 must convert (eq. zd-total):

    C*_i = (1000*theta(z,t)/rho_b + Kd_i) * C_i     [mg/kg]

Variant 2 transports a single dimensionless pseudo-solute S that is already
expressed in background units, so [Z1] reduces the index to Zd = S - (n-1) with no
conversion at all. Both cases are driven from :class:`e1.config.IndexSpec`, so the
caller never chooses a formula.

WHY THIS MODULE EXISTS
----------------------
The index is needed by the pre-run self-checks (does the initial condition sit on
the pristine reference?) and by the post-run analysis (what is Zd_V1 - Zd_V2?). If
those two computed it independently they could disagree, and the disagreement would
look like physics. They call this module instead.

THE PRINT FLOOR
---------------
Zd is assembled from NOD_INF.OUT, whose concentrations are written ``e12.4``
(4 significant figures) and whose water content is written ``f6.4``
(OUTPUT.FOR:922-923). Both quantise. :func:`print_floor` propagates that
quantisation into Zd, giving a per-node bound below which a difference carries no
information. Nothing below the floor is ever interpreted.

Two consequences worth stating explicitly, because they are easy to rediscover the
hard way:

* Variant 2's index is COARSER than Variant 1's in the sludge. S ~ 10.07 sits just
  above a decade boundary, so ``e12.4`` resolves it to 0.01 (half-ULP 5e-3), while
  a value just below 10 would resolve to 0.001. Four significant figures is a
  relative precision, so this is a property of the number, not of the run.
* The engine's ``Conc`` arrays are single precision (no ``-fdefault-real-8`` in
  engine/src/makefile), so engine-side agreement caps at ~1e-6 relative regardless
  of the print format. Tolerances tighter than that belong on the input side.
"""

from __future__ import annotations

import typing as t

import numpy as np

#: Half-ULP of the ``f6.4`` water-content column of NOD_INF.OUT.
HALF_ULP_THETA = 5.0e-5

#: Significant figures in the ``e12.4`` concentration columns of NOD_INF.OUT.
CONC_SIG_FIGS = 4


def half_ulp_e_format(values, sig_figs: int = CONC_SIG_FIGS):
    """Half the last-digit step of ``e12.4``-printed values.

    A value ``v`` prints as ``0.dddd E+xx``, i.e. mantissa ``0.dddd`` times
    ``10**E`` with ``E = floor(log10|v|) + 1``. The last mantissa digit is worth
    ``10**(E-4) = 10**(floor(log10|v|) - 3)``, so the maximum rounding error is
    half of that. Exact zeros print exactly and contribute nothing.
    """
    v = np.abs(np.asarray(values, dtype=float))
    out = np.zeros_like(v)
    nz = v > 0.0
    out[nz] = 0.5 * 10.0 ** (np.floor(np.log10(v[nz])) - (sig_figs - 1))
    return out


def _check_material_coverage(cfg, mat_index) -> np.ndarray:
    """Validate that every node carries a configured 1-based material index.

    ``mat_index`` may come from outside this package -- ``grid.mat``, or the
    ``Mat`` column of a parsed PROFILE.DAT. An index that matches no material
    would otherwise leave holes in the per-node arrays below, and a hole filled
    with zero (or with whatever was in the buffer) produces ``1000*theta/0 = inf``
    or a plausible-looking wrong number rather than an error. Fail loudly: this
    module's output goes into a manuscript.
    """
    mat_index = np.asarray(mat_index, dtype=int)
    known = {m.index for m in cfg.materials}
    unknown = sorted(set(np.unique(mat_index).tolist()) - known)
    if unknown:
        raise ValueError(
            f"mat_index contains material index/indices {unknown} that are not "
            f"configured in scenario {cfg.scenario_id!r} (known: {sorted(known)}). "
            "Material indices are 1-based HYDRUS Mat numbers; passing 0-based "
            "indices is the usual cause."
        )
    return mat_index


def _material_arrays(cfg, mat_index):
    """Per-node ``rho_b`` and the per-solute ``Kd``, keyed off the material index.

    ``mat_index`` is the 1-based HYDRUS ``Mat`` number, i.e. ``grid.mat`` or the
    ``Mat`` column of a parsed PROFILE.DAT -- never a float depth. Joining on a
    depth would be at the mercy of print rounding.
    """
    mat_index = _check_material_coverage(cfg, mat_index)
    rho_b = np.zeros(mat_index.shape, dtype=float)
    kd = {s: np.zeros(mat_index.shape, dtype=float) for s in cfg.solutes}
    for m in cfg.materials:
        sel = mat_index == m.index
        rho_b[sel] = m.rho_b_kg_per_m3
        for s in cfg.solutes:
            kd[s][sel] = m.kd_L_per_kg[s]
    return rho_b, kd


def brackets(cfg, theta, mat_index) -> t.Dict[str, np.ndarray]:
    """The eq. zd-total factor ``B_i = 1000*theta/rho_b + Kd_i`` per solute.

    For the identity phase map (Variant 2) there is no conversion, so every
    bracket is 1: the transported field is already the index, up to the affine
    shift. Returning ones rather than special-casing the caller keeps
    :func:`zd` and :func:`print_floor` single-branch.
    """
    if cfg.index.phase_map == "identity":
        ones = np.ones(np.shape(mat_index), dtype=float)
        # One shared object under every key. Read-only, because the invariant
        # that makes sharing safe (exactly one solute in identity mode) is
        # enforced in config.py, not here, and this is a public function.
        ones.setflags(write=False)
        return {s: ones for s in cfg.solutes}
    theta = np.asarray(theta, dtype=float)
    rho_b, kd = _material_arrays(cfg, mat_index)
    return {s: 1000.0 * theta / rho_b + kd[s] for s in cfg.solutes}


def zd(cfg, conc, theta, mat_index) -> np.ndarray:
    """Evaluate eq. zd-def.

    Parameters
    ----------
    cfg : E1Config
        Supplies :class:`~e1.config.IndexSpec` (denominators, ``n_metals``,
        phase map) and the per-material ``rho_b`` / ``Kd``.
    conc : ndarray, shape (NS, N) or (T, NS, N)
        Aqueous concentrations in ``cfg.solutes`` order [mg/L]; for Variant 2 the
        single pseudo-solute field.
    theta : ndarray, shape (N,) or (T, N)
        Water content at the same nodes and times. Ignored by the identity phase
        map. This is eq. zd-total's theta(z,t) -- pass the run's theta, not theta_s.
    mat_index : ndarray, shape (N,)
        1-based material index per node.

    Returns
    -------
    ndarray, shape (N,) or (T, N)
        The index.
    """
    conc = np.asarray(conc, dtype=float)
    b = brackets(cfg, theta, mat_index)
    total = np.zeros(conc.shape[:-2] + conc.shape[-1:], dtype=float)
    for si, s in enumerate(cfg.solutes):
        total = total + b[s] * conc[..., si, :] / cfg.index.denominators[s]
    return total - (cfg.index.n_metals - 1)


def zd_at_ic(cfg, grid) -> np.ndarray:
    """Zd(z,0) straight from the built grid, at the mode's own theta basis.

    Uses ``grid.conc_aq_mg_per_L`` and ``grid.theta_ic`` -- the values that will be
    written into PROFILE.DAT and the theta they were derived at -- so this is what
    the solver is actually being handed, not a re-derivation from the config.
    """
    return zd(cfg, grid.conc_aq_mg_per_L, grid.theta_ic, grid.mat)


def zd_at_physical_ic(cfg, grid) -> np.ndarray:
    """Zd(z,0) at the PHYSICAL water content theta(h(z,0)), whatever the IC mode.

    Identical to :func:`zd_at_ic` when the IC was itself built at theta(h(z,0)).
    Under the legacy ``back_converted_theta_s`` mode the two differ, and the
    difference is defect D19 measured directly. Variant 2's identity phase map
    ignores theta, so the two always coincide there.
    """
    theta_phys = np.empty(grid.z_m.shape, dtype=float)
    for m in cfg.materials:
        sel = grid.mat == m.index
        theta_phys[sel] = m.theta_at_h(grid.h_m[sel])
    return zd(cfg, grid.conc_aq_mg_per_L, theta_phys, grid.mat)


def zd_reference(cfg, mat_index) -> np.ndarray:
    """Per-node Zd(z,0) implied by the configured solid-phase tables.

    ``reference_sludge`` in the sludge layer, ``reference_soil`` (which derives to
    exactly 1, the pristine baseline of eq. zd-pristine) elsewhere. This is [I2]'s
    two-branch initial condition expressed as an array.
    """
    mat_index = np.asarray(mat_index, dtype=int)
    sludge_indices = {m.index for m in cfg.materials if m.name == "sludge"}
    is_sludge = np.isin(mat_index, list(sludge_indices))
    return np.where(is_sludge, cfg.index.reference_sludge, cfg.index.reference_soil)


def print_floor(cfg, conc_printed, theta, mat_index) -> np.ndarray:
    """Per-node quantisation floor of Zd assembled from NOD_INF.OUT.

    Two contributions, both first-order:

    * each concentration is rounded to 4 significant figures, entering Zd with
      weight ``B_i / C_b,i``;
    * theta is rounded to 4 decimals, entering through every bracket at once with
      weight ``(1000/rho_b) * sum_i C_i/C_b,i``.

    A difference in Zd at or below this value is a print artefact. Validated
    against the archival S0 run: quantisation-only |dZd| stays under this bound at
    every one of 251 nodes, worst ratio 0.625.
    """
    conc_printed = np.asarray(conc_printed, dtype=float)
    b = brackets(cfg, theta, mat_index)

    floor = np.zeros(conc_printed.shape[:-2] + conc_printed.shape[-1:], dtype=float)
    for si, s in enumerate(cfg.solutes):
        floor = floor + (b[s] / cfg.index.denominators[s]) * half_ulp_e_format(
            conc_printed[..., si, :]
        )

    if cfg.index.phase_map == "identity":
        # No theta in the map, so theta's print quantum cannot enter.
        return floor

    rho_b, _ = _material_arrays(cfg, mat_index)
    u_sum = np.zeros_like(floor)
    for si, s in enumerate(cfg.solutes):
        u_sum = u_sum + conc_printed[..., si, :] / cfg.index.denominators[s]
    return floor + HALF_ULP_THETA * (1000.0 / rho_b) * np.abs(u_sum)


def tabulation_term_from_head(cfg, conc, theta_engine, h_m, mat_index) -> np.ndarray:
    """Zd error from the engine interpolating theta(h) instead of evaluating it.

    HYDRUS reads theta off an internal table over ``[ha, hb] = [1e-6, 1e4]``
    (SELECTOR.IN Block B), so its theta differs from the analytic van Genuchten
    curve the initial condition was built with. The index is linear in theta
    through ``1000*theta/rho_b``, so the induced error is

        |1000 * (theta_engine - theta_analytic) / rho_b| * sum_i C_i / C_b,i

    Needed to state the t=0 identity gate as a bound rather than a hope: the
    residual there is quantisation PLUS this, and only their sum is a valid
    threshold. Zero under the identity phase map.

    ``theta_engine`` and ``h_m`` both come from NOD_INF.OUT, so the analytic value
    is recomputed at the head the engine itself reported -- no assumption that the
    flow solution matched the hydrostatic initial condition.
    """
    conc = np.asarray(conc, dtype=float)
    if cfg.index.phase_map == "identity":
        # Same shape construction as the branch below, so that a V1 and a V2
        # result can always be added or differenced.
        return np.zeros(conc.shape[:-2] + conc.shape[-1:], dtype=float)

    theta_engine = np.asarray(theta_engine, dtype=float)
    h_m = np.asarray(h_m, dtype=float)
    mat_index = _check_material_coverage(cfg, mat_index)

    # NaN-filled, not np.empty_like: a partial fill leaving uninitialised memory
    # in a quantity used as a GATE THRESHOLD would either mask a real discrepancy
    # or invent one. _check_material_coverage should make the assertion below
    # unreachable; it stays as a second line of defence.
    theta_analytic = np.full(theta_engine.shape, np.nan, dtype=float)
    for m in cfg.materials:
        sel = mat_index == m.index
        theta_analytic[..., sel] = m.theta_at_h(h_m[..., sel])
    if np.isnan(theta_analytic).any():
        raise ValueError(
            f"{int(np.isnan(theta_analytic).sum())} node(s) were not covered by "
            "any material when reconstructing the analytic theta; the tabulation "
            "bound would be undefined there."
        )

    rho_b, _ = _material_arrays(cfg, mat_index)
    u_sum = np.zeros(conc.shape[:-2] + conc.shape[-1:], dtype=float)
    for si, s in enumerate(cfg.solutes):
        u_sum = u_sum + conc[..., si, :] / cfg.index.denominators[s]

    return np.abs(1000.0 * (theta_engine - theta_analytic) / rho_b) * np.abs(u_sum)


def drop_sorb_columns(nod_inf):
    """Remove the ``sorb_*`` columns of a parsed NOD_INF.OUT.

    Those columns are uninitialised memory under equilibrium sorption -- the same
    node prints 0.5220E+07 in one run and 0.2351E-37 in another from identical
    inputs (ledger defect D1 by-product). ``parse_nod_inf`` exposes them as
    ordinary columns with no warning, so every entry point drops them first and
    the trap becomes structurally unreachable. Sorbed mass, where needed, is
    ``s_i = Kd_i * c_i``.
    """
    return nod_inf.drop(columns=[c for c in nod_inf.columns if c.startswith("sorb_")])
