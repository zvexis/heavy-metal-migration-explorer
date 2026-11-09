"""Robustness envelope for the E1 parameter set: loading, Sobol sampling, and
the Stage-1 analytic certificate.

PROVENANCE AND WHY
==================
The envelope is the machine-readable form of the table approved on 2026-10-02
(``envelope/parameter_envelope.yaml``; plan document
``i-discussed-with-dainius-wobbly-scott.md`` section 1). It lives outside
``config/`` on purpose: ``config/e1_s0.yaml`` is an engine input with its own
strict loader, and the config corpus count 82/82 is a single-source number in
two documents.

WHAT THIS MODULE IS FOR
=======================
The advective flush threshold -- the depth of water that must pass the base of
the peaty horizon before its pore volume has been exchanged once -- factors
exactly, because the retardation factor is linear in Kd:

    W_adv,i = A + C * Kd_organic,i
    A = sum_j L_j * theta_s,j          (sludge + peat, at saturation)
    C = sum_j L_j * rho_b,j / 1000

with ``rho_b,j`` in kg/m3 so that ``rho_b/1000`` is the engine's g/cm3. The
identity ``R(theta_s) L = (theta_s + rho_b[g/cm3] Kd) L`` is the archive's own
convention: ``runs/W1_tpond_20260816/analysis/w1_analyse.py`` computes
``sum_m R_m(theta_s) * theta_s,m * L_m`` over the sludge and peat layers, and
:func:`w_adv_from_materials` reproduces that expression through
:class:`e1.config.Material.retardation` rather than re-deriving it. The factored
form above is asserted equal to it in ``tests/test_screen.py``, which also
reproduces the five archived W1 thresholds to < 1e-9 relative.

The certificate ``W_adv > W_supply + band_m`` is conservative in the safe
direction: the supply is an upper bound on infiltration (the column cannot
pass more water than is applied), and the advective volume is a lower bound on
what stripping really takes. The archived W1 comparison is stated as hard
brackets, bracket endpoints over W_adv at the W1 8 % level: Zn 1.400-1.600, Ni
1.560-1.755, Cu 1.427-1.664. The LEFT endpoint is a hard lower bound on the
observed crossing -- the crossing lies inside the bracket, so it cannot occur
earlier than W_lo -- which is the defensible statement: the crossing is at or
later than W_adv times that ratio, and the right endpoint is an upper estimate
of the lag, not a measurement of it. It is engine-free; no run is performed
here.

THE BAND
========
``certificate(..., band_m=0.0)`` carries an explicit allowance for the two
effects the bare comparison ignores: (a) pond carry-over from the ponded phase
into the post-pond phase, BOUNDED by the ponding head (h_pond <= 0.3 m in this
envelope, adopted 0.05 m), and (b) the change in column water storage between
the start and the end of the run -- +0.042 m on the baseline (favourable, i.e.
the column gains storage) and about 0.5 m of storage allowance in the worst
sampled case. The storage component is NOT a derivation: it is an ADOPTED
ALLOWANCE of the order of the stack's water capacity, theta_s x (L_sludge +
L_peat) = 0.65875 m at the baseline, to be revisited against the P1 runs'
storage columns. The published claim uses the band
:data:`B_WORST_M` = 0.8 m; band 0 is reported alongside it as the loose
version and is never the claim.

DETERMINISM
===========
Sampling is a scrambled Sobol sequence with a fixed seed (:data:`SEED`); the
same call returns bit-identical arrays on the same scipy version. Region
measures are fractions of the sampler's own unit cube, i.e. statements
conditional on the envelope range AND on the scale policy recorded in the
envelope's ``meta.scale_policy``; they must be reported together with both.

NO ENGINE, NO CONFIG MUTATION
=============================
This module reads YAML and computes; it writes nothing, imports no writer, and
does not alter any existing module.
"""

from __future__ import annotations

import math
import typing as t
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import yaml
from scipy.stats import qmc

from .config import Material

#: ``src/e1/envelope.py`` -> ``src/e1`` -> project root of experiments/sm-migration.
PROJECT_ROOT = Path(__file__).resolve().parents[2]

#: Shipped envelope. Overridable for tests and for a future phase that mints a
#: copy; every caller in this repository uses the default.
ENVELOPE_PATH = PROJECT_ROOT / "envelope" / "parameter_envelope.yaml"

#: Fixed sampling seed. Deliberately NOT a CLI option: the plan says "fixed
#: seed", and a seed that can be varied quietly turns a region measure into a
#: tunable number.
SEED = 20261002

#: The metals, in the fixed order of ``config/e1_s0.yaml`` ("fixed order
#: everywhere; Mn excluded (Assumption ass:mn), n=5").
METALS = ("Cr", "Zn", "Ni", "Cu", "Pb")

#: The layers the W1 archive summed for the "peat base" threshold: sludge +
#: peat, i.e. z = 0 .. 0.775 m. Including the sand answers a different question
#: (whole-column flush) and inflates every threshold by about 44% -- see the
#: ``advective_thresholds`` docstring in ``w1_analyse.py``.
ADVECTIVE_LAYERS = ("sludge", "peat")

#: Simulation horizon [d], frozen by design; must equal config time.tMax_d
#: (asserted by ``scripts/ens_envelope_gate.py`` and ``tests/test_screen.py``).
HORIZON_D = 3650.0

# --- entry ids the analytic layer addresses by name --------------------------
ID_SLUDGE_THICKNESS = "sludge_thickness_m"
ID_PEAT_THICKNESS = "peat_thickness_m"
ID_THETA_S = {"sludge": "theta_s_sludge", "peat": "theta_s_peat"}
ID_RHO_B = {"sludge": "rho_b_sludge_kg_per_m3", "peat": "rho_b_peat_kg_per_m3"}
ID_KD_ORGANIC = {m: f"kd_organic_{m}" for m in METALS}
ID_Q_POND = "q_pond_m_per_d"
ID_T_POND = "t_pond_d"
ID_Q_POST = "q_post_m_per_d"


@dataclass(frozen=True)
class Envelope:
    """Parsed ``parameter_envelope.yaml``.

    Attributes
    ----------
    schema_version : int
        Schema number, currently 1.
    meta : dict
        The ``meta`` block verbatim (plan reference, horizon, scale policy,
        provenance letters, the no-calibration statement).
    entries : dict[str, dict]
        Sampled factors by id, in file order.
    frozen : list[dict]
        Frozen-by-design items, each with ``id``, ``config_path``, ``value``,
        ``why``.
    named_branches : list[dict]
        Parameter settings deliberately outside the envelope (T_pond = 3650 d,
        scenario S4).
    path : Path
        Source file, kept for hashing and messages.
    """

    schema_version: int
    meta: dict
    entries: t.Dict[str, dict]
    frozen: t.List[dict]
    named_branches: t.List[dict]
    path: Path

    def entry(self, entry_id: str) -> dict:
        """Entry by id, with a message that lists close matches on a typo."""
        try:
            return self.entries[entry_id]
        except KeyError:
            known = ", ".join(self.entries)
            raise KeyError(
                f"no envelope entry with id {entry_id!r}; known ids: {known}"
            ) from None

    def adopted(self, entry_id: str):
        """Adopted (baseline) value of one entry."""
        return self.entry(entry_id)["adopted"]

    def bounds(self, entry_id: str) -> t.Tuple[float, float]:
        """(min, max) of a continuous entry's range; raises for discrete ones."""
        rng = self.entry(entry_id)["range"]
        if not (_is_number(rng[0]) and _is_number(rng[1])):
            raise TypeError(
                f"entry {entry_id!r} has a nominal range {rng!r}; "
                "bounds() is defined only for continuous entries"
            )
        return float(rng[0]), float(rng[1])

    def point(self, **overrides) -> dict:
        """The adopted (baseline) point: every entry at its adopted value.

        Keyword overrides name entry ids, e.g.
        ``env.point(kd_organic_Cr=100.0)``; unknown ids raise. This is how a
        named scenario (S0, S2) is assembled from the envelope without
        touching any config file.
        """
        point = {eid: e["adopted"] for eid, e in self.entries.items()}
        for key, value in overrides.items():
            if key not in point:
                raise KeyError(
                    f"point() override {key!r} is not an envelope entry id"
                )
            point[key] = value
        return point


def _is_number(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def load_envelope(path: Path | str = ENVELOPE_PATH) -> Envelope:
    """Load and structurally validate the envelope YAML.

    The structural checks here are the minimum needed to make the analytic
    layer safe (unique ids, known class, a usable ``range``/``scale``); the
    full battery -- config-path resolution, D-range equality against
    ``config/e1_s0.yaml``, cite/provenance non-emptiness, plan-factor coverage
    -- lives in ``scripts/ens_envelope_gate.py`` so that the gate stays an
    independent implementation rather than a call into this loader.

    Parameters
    ----------
    path : Path or str, default ENVELOPE_PATH
        Envelope YAML.

    Returns
    -------
    Envelope
        Parsed and indexed envelope.

    Raises
    ------
    FileNotFoundError
        If ``path`` does not exist.
    ValueError
        If the file is not a mapping, carries an unsupported schema version,
        or an entry lacks a usable ``id``/``range``/``scale``.
    """
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"envelope YAML not found: {path}")
    with path.open("r", encoding="utf-8") as fh:
        raw = yaml.safe_load(fh)
    if not isinstance(raw, dict):
        raise ValueError(f"{path}: does not parse to a YAML mapping")
    version = int(raw.get("schema_version", 0))
    if version != 1:
        raise ValueError(
            f"{path}: unsupported schema_version {version!r}; this module "
            "implements version 1 only"
        )
    entries: t.Dict[str, dict] = {}
    for entry in raw.get("entries", []):
        eid = entry.get("id")
        if not eid:
            raise ValueError(f"{path}: an entry has no id: {entry!r}")
        if eid in entries:
            raise ValueError(f"{path}: duplicate entry id {eid!r}")
        if "range" not in entry:
            raise ValueError(f"{path}: entry {eid!r} has no range")
        if entry.get("scale") not in ("linear", "log", "discrete"):
            raise ValueError(
                f"{path}: entry {eid!r} has scale {entry.get('scale')!r}; "
                "expected 'linear', 'log' or 'discrete'"
            )
        if entry["scale"] == "discrete":
            rng = entry["range"]
            if not isinstance(rng, list) or len(rng) < 2:
                raise ValueError(
                    f"{path}: discrete entry {eid!r} needs a list range of at "
                    f"least two values, got {rng!r}"
                )
            if entry.get("adopted") not in rng:
                raise ValueError(
                    f"{path}: adopted value {entry.get('adopted')!r} of {eid!r} "
                    f"is not one of the discrete values {rng!r}"
                )
        else:
            lo, hi = entry["range"]
            if not (_is_number(lo) and _is_number(hi)) or hi <= lo:
                raise ValueError(
                    f"{path}: entry {eid!r} range {entry['range']!r} is not a "
                    "usable (min, max) pair with min < max"
                )
            if entry["scale"] == "log" and lo <= 0:
                raise ValueError(
                    f"{path}: entry {eid!r} is log-scaled but its range starts "
                    f"at {lo!r}"
                )
            adopted = entry.get("adopted")
            if not _is_number(adopted) or not (lo <= adopted <= hi):
                raise ValueError(
                    f"{path}: adopted value {adopted!r} of {eid!r} lies outside "
                    f"its own range {entry['range']!r}"
                )
        entries[eid] = entry
    if not entries:
        raise ValueError(f"{path}: no entries found")
    return Envelope(
        schema_version=version,
        meta=dict(raw.get("meta", {})),
        entries=entries,
        frozen=list(raw.get("frozen", [])),
        named_branches=list(raw.get("named_branches", [])),
        path=path,
    )


# ---------------------------------------------------------------------------
# Sampling
# ---------------------------------------------------------------------------

def _sample_spec(envelope: Envelope,
                 ids: t.Optional[t.Sequence[str]] = None) -> t.List[dict]:
    """The ordered list of entries to sample, filtered by ``ids`` if given."""
    if ids is None:
        return list(envelope.entries.values())
    wanted = list(ids)
    missing = [i for i in wanted if i not in envelope.entries]
    if missing:
        raise KeyError(f"sample_points: unknown entry id(s) {missing}")
    return [envelope.entries[i] for i in wanted]


def _unit_to_value(entry: dict, u: np.ndarray) -> np.ndarray:
    """Map unit-cube draws to values under the entry's declared scale."""
    scale = entry["scale"]
    if scale == "discrete":
        k = len(entry["range"])
        codes = np.minimum((u * k).astype(np.int64), k - 1)
        return codes.astype(float)
    lo, hi = float(entry["range"][0]), float(entry["range"][1])
    if scale == "log":
        return lo * (hi / lo) ** u
    return lo + (hi - lo) * u


def sample_points(
    envelope: Envelope,
    n: int,
    seed: int = SEED,
    ids: t.Optional[t.Sequence[str]] = None,
) -> t.Dict[str, np.ndarray]:
    """Scrambled-Sobol sample of the envelope, deterministic in ``seed``.

    Parameters
    ----------
    envelope : Envelope
        Parsed envelope.
    n : int
        Number of points to return. The underlying sequence is generated in
        power-of-two chunks (the balance property of Sobol' points) and only
        the first ``n`` points are kept, so any ``n`` is admissible without a
        scipy warning.
    seed : int, default SEED
        Scramble seed. Default is the module's fixed seed; do not vary it in
        production runs.
    ids : sequence of str, optional
        Restrict the returned columns to these entry ids. The Sobol dimension
        is NOT reduced -- the full-envelope design is generated and the
        requested columns are returned -- so a subset is drawn from exactly
        the same sequence as the full call.

    Returns
    -------
    dict[str, np.ndarray]
        One float64 array of length ``n`` per sampled entry, in file order
        (or in ``ids`` order). Continuous entries are in their own unit;
        discrete entries are returned as integer codes ``0..k-1`` into
        ``entry['range']`` (use :func:`point_at` to see the nominal value).

    Notes
    -----
    The same seed and the same scipy version reproduce the arrays bit for
    bit; nothing here depends on the wall clock.
    """
    if n <= 0:
        raise ValueError(f"sample_points: n must be positive, got {n}")
    spec = _sample_spec(envelope, ids)
    # The Sobol dimension is ALWAYS the full envelope: a subset call returns
    # columns drawn from exactly the same sequence as the full call.
    full = list(envelope.entries.values())
    column = {entry["id"]: j for j, entry in enumerate(full)}
    dim = len(full)
    m = 1 << max(0, math.ceil(math.log2(n)))
    out = {entry["id"]: np.empty(n, dtype=float) for entry in spec}
    engine = qmc.Sobol(d=dim, scramble=True, seed=int(seed))
    done = 0
    chunk = 1 << 17                      # 131072 points per draw
    while done < m:
        take = min(chunk, m - done)
        assert take & (take - 1) == 0, "chunk sizes must be powers of two"
        u = engine.random(take)          # take == 2**exp -> no balance warning
        keep = min(take, n - done)
        if keep > 0:
            for entry in spec:
                j = column[entry["id"]]
                out[entry["id"]][done:done + keep] = _unit_to_value(entry, u[:keep, j])
        done += take
    return out


def point_at(envelope: Envelope, points: t.Dict[str, np.ndarray], i: int) -> dict:
    """One sampled point as a plain dict, discrete entries resolved to names.

    Parameters
    ----------
    envelope : Envelope
        Envelope the points came from.
    points : dict[str, np.ndarray]
        Output of :func:`sample_points`.
    i : int
        Row index.

    Returns
    -------
    dict
        ``id -> float`` for continuous entries, ``id -> str`` for discrete
        ones (e.g. ``sand_vg_class='Sand'``).
    """
    out = {}
    for eid, arr in points.items():
        entry = envelope.entry(eid)
        if entry["scale"] == "discrete":
            out[eid] = entry["range"][int(arr[i])]
        else:
            out[eid] = float(arr[i])
    return out


# ---------------------------------------------------------------------------
# The metal/analytic layer
# ---------------------------------------------------------------------------

def _scalarise(x):
    """Return a float for 0-d results, the array otherwise."""
    x = np.asarray(x, dtype=float)
    return float(x) if x.ndim == 0 else x


def _get(point: t.Mapping[str, t.Any], key: str):
    """Value of ``key`` from a point, as ndarray, with a named error."""
    if key not in point:
        raise KeyError(
            f"point is missing entry {key!r}; it carries {sorted(map(str, point))}"
        )
    return np.asarray(point[key], dtype=float)


def layer_sums(point: t.Mapping[str, t.Any]):
    """The factored advective threshold: ``(A, C)`` for sludge + peat.

    ``A = sum_j L_j * theta_s,j`` [m] and ``C = sum_j L_j * rho_b,j / 1000``
    [m / (L/kg)], so that ``w_adv = A + C * Kd_organic`` reproduces the
    archive's ``sum_j R_j(theta_s) * theta_s,j * L_j`` exactly (asserted in
    ``tests/test_screen.py``). Accepts a scalar point (dict of floats) or a
    batch (dict of arrays from :func:`sample_points`); scalars come back as
    floats.

    Parameters
    ----------
    point : mapping
        Entry id -> scalar or ndarray. Must carry the sludge and peat
        thicknesses, saturated water contents and bulk densities.

    Returns
    -------
    A, C : float or ndarray
        Metres, and metres per (L/kg).
    """
    a, c = 0.0, 0.0
    for layer, l_key in (("sludge", ID_SLUDGE_THICKNESS),
                         ("peat", ID_PEAT_THICKNESS)):
        length = _get(point, l_key)
        theta_s = _get(point, ID_THETA_S[layer])
        rho_b = _get(point, ID_RHO_B[layer])
        a = a + length * theta_s
        c = c + length * rho_b / 1000.0
    return _scalarise(a), _scalarise(c)


def kd_organic(point: t.Mapping[str, t.Any], metal: str):
    """Sampled organic-class Kd [L/kg] for one metal."""
    if metal not in METALS:
        raise KeyError(f"unknown metal {metal!r}; known metals: {list(METALS)}")
    return _scalarise(_get(point, ID_KD_ORGANIC[metal]))


def w_adv(point: t.Mapping[str, t.Any], metal: str):
    """Advective flush threshold [m of infiltration] to the base of the peat.

    ``w_adv = A + C * Kd_organic`` with ``(A, C)`` from :func:`layer_sums` --
    the factored form of ``w1_analyse.advective_thresholds(cfg, ("sludge",
    "peat"))``. Vectorised over a batch point.
    """
    a, c = layer_sums(point)
    return _scalarise(a + c * _get(point, ID_KD_ORGANIC[metal]))


def w_supply(point: t.Mapping[str, t.Any]):
    """Water supplied over the horizon [m]: ponded phase + post-pond phase.

    ``q_pond * T_pond + q_post * (HORIZON_D - T_pond)``. This is an UPPER
    bound on infiltration -- the column cannot pass more water than is
    applied -- which is what makes the certificate conservative. The archived
    W1 run at the baseline is compared phase by phase, never mixed: over the
    ponded phase, 118.3 m applied against 91.999 m delivered (about 26.3 m
    shed as runoff and pond storage); over the whole 3650 d horizon, 120.207 m
    supplied against 93.828 m delivered. Vectorised over a batch point.
    """
    q_pond = _get(point, ID_Q_POND)
    t_pond = _get(point, ID_T_POND)
    q_post = _get(point, ID_Q_POST)
    return _scalarise(q_pond * t_pond + q_post * (HORIZON_D - t_pond))


def certificate(point: t.Mapping[str, t.Any], metal: str, band_m: float = 0.0):
    """The Stage-1 retention certificate for one metal.

    Parameters
    ----------
    point : mapping
        Envelope point (or batch), as in :func:`layer_sums`.
    metal : str
        Solute symbol.
    band_m : float, default 0.0
        Allowance [m] for the effects the bare comparison ignores: pond
        carry-over (BOUNDED by h_pond <= 0.3 m) plus an ADOPTED storage
        allowance of about 0.5 m (not a derivation; of the order of the
        stack's water capacity, 0.65875 m at the baseline). Pass
        ``B_WORST_M`` (0.8 m) for the claim-grade certificate; band 0 is the
        loose version. The result changes by exactly ``-band_m``.

    Returns
    -------
    (ok, margin_m) : (bool or ndarray, float or ndarray)
        ``ok`` is True where ``w_adv > w_supply + band_m`` -- the retarded
        pore volume of sludge + peat exceeds the supplied water plus the
        band, so the certificate says stripping cannot complete. NOT that the
        metal stays at background: enrichment occurs first (Ni peaks at 243 %
        of background in the archived sweep), and where ``ok`` is False
        nothing is certified at all. ``margin_m`` is
        ``w_adv - w_supply - band_m`` in metres of water: the quantity for
        which the paper quotes a boundary, never a bare yes/no.
    """
    margin = (np.asarray(w_adv(point, metal)) - np.asarray(w_supply(point))
              - float(band_m))
    ok = margin > 0
    margin = _scalarise(margin)
    return (bool(ok) if np.ndim(ok) == 0 else ok), margin


#: The two states the ENGINE-FREE certificate can distinguish.
#:
#: CERTIFIED_RETAINED means stripping cannot complete, NOT that the metal stays
#: at background -- enrichment occurs before any stripping (Ni peaks at 243 %
#: of background in the archived W1 sweep). NOT_CERTIFIED means advectively
#: exposed: nothing is certified about the final state, in either direction.
#: The plan's four-state measured criteria (STRIPPED / DEPLETED /
#: NEAR_BACKGROUND / ENRICHED) live in the analysis layer; these two are what
#: the closed form can say before any run.
ADVECTIVE_REGIMES = ("CERTIFIED_RETAINED", "NOT_CERTIFIED")

#: Worst-case allowance [m] for the effects ``W_adv > W_supply`` ignores:
#: pond carry-over (BOUNDED by h_pond <= 0.3 m) plus an ADOPTED storage
#: allowance of about 0.5 m -- not a derivation, of the order of the stack's
#: water capacity theta_s x (L_sludge + L_peat) = 0.65875 m at the baseline,
#: to be revisited against the P1 runs' storage columns. The published claim
#: is the banded one; band 0 is the loose version.
B_WORST_M = 0.8

#: One sentence, defined once, printed wherever the states are reported.
REGIME_CAVEAT = (
    "certified retained means stripping cannot complete, not that the metal "
    "stays at background -- enrichment occurs (Ni peaks at 243 % of "
    "background in the archived sweep)."
)


def regime_advective(point: t.Mapping[str, t.Any], metal: str, band_m: float = B_WORST_M):
    """Two-state advective regime: ``"CERTIFIED_RETAINED"`` or ``"NOT_CERTIFIED"``.

    A named wrapper over :func:`certificate`, per the approved plan's API
    (section 2), evaluated at the published worst-case band by default.
    Vectorised over a batch point.
    """
    ok, _ = certificate(point, metal, band_m=band_m)
    if np.ndim(ok) == 0:
        return ADVECTIVE_REGIMES[0] if ok else ADVECTIVE_REGIMES[1]
    return np.where(np.asarray(ok), ADVECTIVE_REGIMES[0], ADVECTIVE_REGIMES[1])


def w_adv_from_materials(
    materials: t.Sequence[Material],
    metal: str,
    layers: t.Sequence[str] = ADVECTIVE_LAYERS,
) -> float:
    """The archive's own expression, through :class:`e1.config.Material`.

    ``sum over the named layers of R_m(metal) * theta_s,m * thickness_m`` --
    the expression implemented in ``w1_analyse.advective_thresholds``. Kept
    beside the factored :func:`w_adv` so that the two can be asserted equal
    (``tests/test_screen.py``) instead of one silently replacing the other.

    Parameters
    ----------
    materials : sequence of Material
        Materials of a loaded config, in geometry order.
    metal : str
        Solute symbol.
    layers : sequence of str, default ADVECTIVE_LAYERS
        Layer names to sum.

    Returns
    -------
    float
        Threshold [m of infiltration].
    """
    total = 0.0
    for material in materials:
        if material.name in layers:
            total += material.retardation(metal) * material.theta_s * material.thickness_m
    return total


def ac_bounds(envelope: Envelope) -> t.Dict[str, float]:
    """Box extremes of ``(A, C)`` over the envelope ranges.

    Positive-ranged products mean the extremes are attained at the box
    corners: ``A_min = sum L_min*theta_min`` (and the corresponding maximum).
    These are the representative ``(A, C)`` triples the screen draws the
    certificate boundary with.
    """
    a_min = a_max = 0.0
    c_min = c_max = 0.0
    for layer, l_key in (("sludge", ID_SLUDGE_THICKNESS),
                         ("peat", ID_PEAT_THICKNESS)):
        l_lo, l_hi = envelope.bounds(l_key)
        th_lo, th_hi = envelope.bounds(ID_THETA_S[layer])
        rho_lo, rho_hi = envelope.bounds(ID_RHO_B[layer])
        a_min += l_lo * th_lo
        a_max += l_hi * th_hi
        c_min += l_lo * rho_lo / 1000.0
        c_max += l_hi * rho_hi / 1000.0
    return {"A_min": a_min, "A_max": a_max, "C_min": c_min, "C_max": c_max}


def baseline_ac(envelope: Envelope) -> t.Tuple[float, float]:
    """``(A, C)`` at the adopted point -- hand-checkable: 0.65875 m, 0.24625."""
    return layer_sums(envelope.point())
