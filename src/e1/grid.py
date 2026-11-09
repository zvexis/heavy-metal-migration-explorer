"""Finite-element node grid and initial conditions for an E1 scenario.

Builds the 1-D node column (depth, material, subregion), the hydrostatic
pressure-head initial condition, and the aqueous-equivalent /
equilibrium-sorbed solute initial conditions, in the row order HYDRUS-1D's
PROFILE.DAT expects: row 1 = soil surface (z=0, HYDRUS x=0), last row =
domain bottom (z=domain_length_m, HYDRUS x=-domain_length_m).
"""

from __future__ import annotations

import typing as t
from dataclasses import dataclass

import numpy as np

from .config import E1Config


@dataclass
class Grid:
    """Node column for one E1 scenario, in PROFILE.DAT row order (top first).

    Attributes
    ----------
    z_m : np.ndarray, shape (N,)
        Depth below the sludge top [m], ascending, ``z_m[0] == 0``
        (surface), ``z_m[-1] == domain_length_m`` (bottom / water table).
    mat : np.ndarray, shape (N,), dtype int
        1-based material index per node (HYDRUS ``Mat``).
    lay : np.ndarray, shape (N,), dtype int
        Subregion index per node (HYDRUS ``Lay``); equal to ``mat`` here
        (one subregion per material, the natural choice for a stratified
        profile -- documented modeling decision).
    h_m : np.ndarray, shape (N,)
        Hydrostatic initial pressure head [m],
        ``h = z - domain_length_m + bottom_head_m`` (eq. flow-ic2
        generalised to a water table that need not sit exactly at the
        domain bottom; see :func:`build_grid`). Reduces to the S0 form
        ``h = z - domain_length_m`` when ``bottom_head_m == 0``.
    theta_ic : np.ndarray, shape (N,)
        Water content the solute initial condition was evaluated at, per
        node. ``theta_s`` of the node's material under
        ``solute_ic_mode: back_converted_theta_s``; ``theta_at_h(h_m)``
        under ``back_converted_theta_ic``. Under ``direct_field_value``
        no back-conversion happens, but the array is still filled with
        ``theta_at_h(h_m)`` because that is the physical water content at
        t=0 and the basis at which :mod:`e1.checks` must evaluate the
        index identity. Recorded here so that no downstream consumer ever
        re-derives it and silently picks a different basis -- which is
        exactly ledger defect D19.
    conc_aq_mg_per_L : np.ndarray, shape (NS, N)
        Aqueous-equivalent initial concentration per solute per node
        [mg/L]. Under ``direct_field_value`` this is not an "aqueous
        equivalent" at all but the configured field value verbatim; the
        name is kept because it is the PROFILE.DAT ``Conc`` column either
        way.
    sorb_mg_per_kg : np.ndarray, shape (NS, N)
        Equilibrium sorbed-phase concentration per solute per node
        [mg/kg], S = ks * C_aq (linear isotherm, beta=1, nu=0). This value
        is written to PROFILE.DAT for format completeness (the engine
        reads it into an array that is unconditionally present whenever
        solute transport is active) but is not an independent solver
        state under equilibrium sorption (lEquil=true): the retardation
        factor already accounts for sorption algebraically.
    obs_row_indices : list[int]
        1-based PROFILE.DAT row index (top=1) for each configured
        observation depth, in the order of ``cfg.obs_absolute_depths_m``.
    """

    z_m: np.ndarray
    mat: np.ndarray
    lay: np.ndarray
    h_m: np.ndarray
    theta_ic: np.ndarray
    conc_aq_mg_per_L: np.ndarray
    sorb_mg_per_kg: np.ndarray
    obs_row_indices: t.List[int]

    @property
    def n_nodes(self) -> int:
        return int(self.z_m.shape[0])


def _find_row_index(z_target: float, z_m: np.ndarray, tol: float = 1.0e-6) -> int:
    """1-based row index (top=1) of the node nearest ``z_target``.

    Raises ``ValueError`` if no node lies within ``tol`` of ``z_target``
    (an observation/breakpoint depth must fall exactly on a grid node).
    """
    diffs = np.abs(z_m - z_target)
    i = int(np.argmin(diffs))
    if diffs[i] > tol:
        raise ValueError(
            f"No grid node within {tol} m of target depth {z_target} m "
            f"(nearest: {z_m[i]} m, node row {i + 1})"
        )
    return i + 1  # 1-based, row 1 = top


def build_grid(cfg: E1Config) -> Grid:
    """Construct the node column, materials, and initial conditions for ``cfg``.

    Parameters
    ----------
    cfg : E1Config
        Loaded scenario configuration.

    Returns
    -------
    Grid
        Node column ready for :func:`e1.writers.write_profile_dat`.

    Raises
    ------
    ValueError
        If the resulting node count does not match
        ``cfg.expected_node_count``, or an observation/material-boundary
        depth does not land exactly on a grid node.
    """
    n_fine_intervals = round(cfg.fine_to_coarse_depth_m / cfg.dz_fine_m)
    z_fine = np.linspace(0.0, cfg.fine_to_coarse_depth_m, n_fine_intervals + 1)

    n_coarse_intervals = round(
        (cfg.domain_length_m - cfg.fine_to_coarse_depth_m) / cfg.dz_coarse_m
    )
    z_coarse = np.linspace(
        cfg.fine_to_coarse_depth_m, cfg.domain_length_m, n_coarse_intervals + 1
    )
    z_m = np.concatenate([z_fine, z_coarse[1:]])

    if z_m.shape[0] != cfg.expected_node_count:
        raise ValueError(
            f"Grid produced {z_m.shape[0]} nodes, expected "
            f"{cfg.expected_node_count} (check dz_fine_m/dz_coarse_m/"
            f"fine_to_coarse_depth_m/domain_length_m in the config)"
        )

    mat = np.array([cfg.material_at_depth(z).index for z in z_m], dtype=int)
    lay = mat.copy()  # one subregion per material (documented decision)

    # Hydrostatic (zero-flux) initial condition, generalised for an
    # arbitrary prescribed bottom head h_bot = cfg.bottom_head_m.
    #
    # Flux-free requires uniform total head. In HYDRUS's elevation
    # convention (x = -z, x = 0 at the sludge surface) H = h + x, so
    #     H(z) = H_bot = h_bot - L_dom   for all z
    # =>  h(z) = H_bot - x = h_bot - L_dom + z.
    # With h_bot = 0 this is exactly eq. flow-ic2, h(z,0) = z - L_dom
    # (S0 baseline). With h_bot > 0 the water table (the h = 0 level)
    # sits at depth z_wt = L_dom - h_bot, i.e. h_bot metres above the
    # domain bottom, and the nodes below it carry positive heads.
    #
    # This array is also what sets the lower Dirichlet boundary value:
    # for KodBot=+1 the engine takes hBot from the initial head of the
    # bottom node of PROFILE.DAT (INPUT.FOR::NodInf:351, `hBot=hNew(1)`),
    # never from SELECTOR.IN. See E1Config.bottom_head_m (defect D9).
    h_m = z_m - cfg.domain_length_m + cfg.bottom_head_m

    ns = cfg.n_solutes
    n = z_m.shape[0]
    conc_aq = np.zeros((ns, n), dtype=float)
    sorb = np.zeros((ns, n), dtype=float)

    # Water content the solute IC is evaluated at (see Grid.theta_ic).
    #
    #   theta_s  -- one constant per material: the value tab:e1-aqic was printed
    #               with, and the pre-2026-08-05 behaviour.
    #   theta_ic -- theta(h(z,0)) from the same van Genuchten curve SELECTOR.IN
    #               Block B declares. Evaluating eq. e1-aqconv and eq. zd-total at
    #               the SAME theta makes Zd(z,0) land exactly on the pristine
    #               reference at every node, because theta cancels algebraically.
    #               Under theta_s it does not, and the profile starts hydrostatic
    #               (nothing is saturated at t=0), so the two disagree by up to 9%
    #               in dry sand. That is ledger defect D19.
    #
    # In direct_field_value mode nothing is back-converted, but theta(h(z,0)) is
    # still the physical water content at t=0, so it is recorded for the checks.
    theta_ic = np.empty(n, dtype=float)
    for m in cfg.materials:
        node_mask = mat == m.index
        theta_ic[node_mask] = (
            m.theta_s if cfg.ic_theta_basis == "theta_s"
            else m.theta_at_h(h_m[node_mask])
        )

    # Per-solute aqueous IC and equilibrium sorbed value, per material.
    for m in cfg.materials:
        node_mask = mat == m.index
        for si, s in enumerate(cfg.solutes):
            # [I2]: the sludge layer carries C0*, everything below carries Cb.
            # material_at_depth assigns a node exactly on a boundary to the
            # shallower material, so this mask is the closed [0, hs] / open
            # (hs, L] split the specification states.
            c_solid = (
                cfg.solid_phase_sludge_mg_per_kg[s]
                if m.name == "sludge"
                else cfg.solid_phase_background_mg_per_kg[s]
            )
            if not cfg.ic_is_back_converted:
                # [I2] for Variant 2: the configured number IS C(z,0). No rho_b,
                # no theta, no Kd. The transported field S is dimensionless and
                # already normalised by the background, so a mg/kg -> mg/L
                # partition would be meaningless here.
                c_aq = float(c_solid)
            elif cfg.ic_theta_basis == "theta_s":
                # LEGACY PATH. This is the literal pre-2026-08-05 expression, kept
                # verbatim so that byte-identity of the archival inputs holds by
                # construction rather than by an argument about floating point.
                # Do not merge it into the branch below.
                c_aq = m.aqueous_ic_mg_per_L(c_solid, s)
            else:
                # Per-node array of length node_mask.sum().
                c_aq = m.aqueous_ic_mg_per_L(c_solid, s, theta=theta_ic[node_mask])
            conc_aq[si, node_mask] = c_aq
            # Scalar or array, this broadcasts identically. The SConc columns it
            # feeds are never read back by the engine under equilibrium sorption.
            sorb[si, node_mask] = m.kd_L_per_kg[s] * c_aq

    obs_rows = [_find_row_index(z, z_m) for z in cfg.obs_absolute_depths_m]

    return Grid(
        z_m=z_m,
        mat=mat,
        lay=lay,
        h_m=h_m,
        theta_ic=theta_ic,
        conc_aq_mg_per_L=conc_aq,
        sorb_mg_per_kg=sorb,
        obs_row_indices=obs_rows,
    )
