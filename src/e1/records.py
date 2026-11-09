"""Compact per-run record schema for the robustness ensemble.

PROVENANCE AND WHY
==================
The ensemble phases (P1/P2 of the approved plan) produce hundreds of engine
runs. Their evidence must survive as small, self-describing records -- about
4 KB each -- so that the analysis, the report gate and the public repository
all read one schema instead of three ad-hoc CSV dialects. This module is that
schema, and nothing else: it builds, writes, reads and validates records. It
performs no analysis, imports no engine-facing module (not ``writers``,
``runner``, ``grid`` or ``checks``), and never touches a run directory.

UNITS -- g/m2, NOT mg/m2 (ledger D43)
=====================================
Every inventory and mass-balance quantity in this schema is in **g/m2**. That
has always been the value; only the LABEL was wrong (ledger D43,
``articles/Dainiaus/model/PARAMETER_CONTROL_LEDGER.md``): the templater
declares ``MUnit = mg`` to the engine while the concentrations entered are
mg/L == g/m3, so an inventory is g/m3 x m = g/m2. Record keys therefore carry
the unit in the name (``m_g_per_m2``, ``cnc_bal_t_abs_g_per_m2``). The
validator rejects any key containing an ``mg/m2`` spelling, and the RELATIVE
``CncBalR`` quantity is never read or stored -- the engine's relative balance
was shown to be mis-normalised (ledger D34); the absolute ``CncBalT`` is the
one that enters criterion C4.

CRITERION C4 (absolute form, adopted 2026-08-13)
================================================
    max_t |CncBalT_i(t)| <= 1e-3 * M_i(0),   M_i(0) = ConcVol_i(t = 0)
The per-metal overshoot factor stored here is ``max|CncBalT| / (1e-3 * M0)``:
<= 1 passes, > 1 fails and by how much (``scripts/c4_overshoot_factors.py``).

THE TWO INITIAL INVENTORIES (split from one key, 2026-10-02, P1b1)
==================================================================
Two different "[g/m2] M0" quantities circulate in this project, and until P1b1
one key (``m0_g_per_m2``) carried both meanings, so the module's own
consistency check fired on every correct record. They are now separate keys:

* ``m0_peat_g_per_m2`` -- the PEAT-node inventory: the trapezoid of
  ``(theta + rho_b*Kd*1e-3) * c_aq`` over the archived peat mask at t = 0.
  This is ``W1_sweep_full.csv``'s ``M0_g_m2``, and it is the denominator of
  ``floor_pct``: ``floor_pct = 100 * |CncBalT(t_sample)| / m0_peat``.
* ``m0_column_g_per_m2`` -- the WHOLE-COLUMN initial inventory,
  ``ConcVol_i(t = 0)`` of BALANCE.OUT summed over the total region -- the
  denominator of criterion C4 as stated in
  ``runs/E2_D18_absolute_mass_balance_20260812.md``.

The two differ by construction (the column also holds the sludge and the
sand), so no identity links them; each key now carries the one identity it
belongs to, and :func:`_warn_consistency` checks both.

REGIMES
=======
``regime`` is validated to be one of the four plan criteria applied to the
day-182 peat depth-mean concentration as a percentage of its own background:
STRIPPED (below that run's own mass-balance floor -- never quoted as a
magnitude), DEPLETED (< 80), NEAR_BACKGROUND (80-120), ENRICHED (> 120). The
ASSIGNMENT is analysis and lives in the harvest/analysis layer; this module
only enforces the enum and the one contradiction that must never be written:
a STRIPPED record with ``pct_resolved: true`` would be a magnitude quoted from
below the resolution floor.

THE ARCHIVED PEAT-NODE MASK CONVENTION
======================================
The depth means and inventories are taken over the PEAT nodes only, and the
archived convention (``w1_analyse.py`` console, ``W1_tpond_20260816``) is
**55 of 251 nodes, z = 0.505 .. 0.775 m, span = 0.270 m** -- the mask excludes
the node exactly on the sludge/peat interface at z = 0.500 m, so the span is
0.270 m and not 0.275 m, and the node count is 55 and not 56. Records must
carry THIS convention in ``masks``; the span consistency check in the
validator is written against it.

DETERMINISM
===========
``write_record`` emits UTF-8 with LF line endings (``newline="\\n"``), keys
sorted, so the same record hashes to the same bytes on every platform. No
timestamp is written: records are identified by run id and content hashes.
"""

from __future__ import annotations

import json
import math
import re
import typing as t
import warnings
from pathlib import Path

#: Schema version. Bump only with a migration note; readers refuse other
#: versions rather than guessing.
RECORD_SCHEMA_VERSION = 1

#: Metals in the fixed order of ``config/e1_s0.yaml`` ("fixed order
#: everywhere; Mn excluded (Assumption ass:mn), n=5"). Kept as a local
#: constant so that this module has no dependency at all; the cross-check
#: against ``e1.envelope.METALS`` and a loaded config is a TEST
#: (``tests/test_records.py``), not an import.
METALS = ("Cr", "Zn", "Ni", "Cu", "Pb")

#: Allowed regimes (plan, section 2 "Claim criteria").
REGIMES = ("STRIPPED", "DEPLETED", "NEAR_BACKGROUND", "ENRICHED")

#: Keys the validator forbids anywhere in a record (case-insensitive
#: substrings). These are the wrong-unit spellings of D43 and the relative
#: balance quantity D34 declared unusable.
FORBIDDEN_KEY_SPELLINGS = ("cncbalr", "mg_per_m2", "mg/m2", "mg m^-2", "mgm2")

TOP_LEVEL_FIELDS = ("schema_version", "identity", "factors", "flow", "metals",
                    "checks", "masks", "output_hashes")

_IDENTITY_FIELDS = ("run_id", "tier", "scenario", "workspace", "config_path",
                    "config_sha256", "t_max_d", "t_pond_d")
_FLOW_FIELDS = ("w_pond_m", "w_182_m", "w_end_m", "q_pond_m_per_d",
                "q_post_m_per_d")
_METAL_FIELDS = ("c_b_mg_per_l", "c_mean_mg_per_l", "pct_of_background",
                 "floor_pct", "pct_resolved", "m0_peat_g_per_m2",
                 "m0_column_g_per_m2", "m_g_per_m2",
                 "cnc_bal_t_abs_g_per_m2", "m_over_floor",
                 "c4_overshoot_factor", "regime")
_CHECKS_FIELDS = ("n_total", "n_pass", "gating_all_pass", "engine_exit_code",
                  "notes")
_MASKS_FIELDS = ("peat_nodes", "peat_z_top_m", "peat_z_bottom_m", "peat_span_m")

_SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
_HASH_RE = re.compile(r"^sha256:[0-9a-f]{64}$")

def _finite(x, where: str) -> float:
    """Float, finite, with a message naming the field."""
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        raise ValueError(f"{where} must be a number, got {type(x).__name__}")
    x = float(x)
    if not math.isfinite(x):
        raise ValueError(
            f"{where} is {x!r}; records carry finite numbers only (no NaN/inf). "
            "Use null for m_over_floor when the floor is zero."
        )
    return x


def build_record(
    *,
    identity: t.Mapping,
    factors: t.Mapping,
    flow: t.Mapping,
    metals: t.Mapping,
    checks: t.Mapping,
    masks: t.Mapping,
    output_hashes: t.Mapping,
) -> dict:
    """Assemble a record and validate it before returning.

    Parameters
    ----------
    identity : mapping
        ``run_id`` (str), ``tier`` (str, e.g. ``"T1"`` or ``"archived"``),
        ``scenario`` (str), ``workspace`` (relative POSIX path, str),
        ``config_path`` (relative POSIX path, str), ``config_sha256`` (64 hex
        chars, or "" for an archived run whose config hash is not known),
        ``t_max_d`` and ``t_pond_d`` (float, d).
    factors : mapping
        Factor name -> JSON scalar. The sampled point this run realises,
        with entry ids from ``envelope/parameter_envelope.yaml`` as keys.
    flow : mapping
        ``w_pond_m``, ``w_182_m``, ``w_end_m`` (cumulative infiltration [m] at
        the end of ponding, at t = 182 d and at the horizon, from
        T_LEVEL.OUT ``sum_vTop``), ``q_pond_m_per_d``, ``q_post_m_per_d``.
    metals : mapping
        Metal symbol -> block of measured quantities. See :data:`_METAL_FIELDS`
        and the module docstring for units and meaning.
    checks : mapping
        ``n_total``, ``n_pass`` (ints), ``gating_all_pass`` (bool),
        ``engine_exit_code`` (int), ``notes`` (list of str).
    masks : mapping
        ``peat_nodes`` (int), ``peat_z_top_m``, ``peat_z_bottom_m``,
        ``peat_span_m`` (floats, m) -- the node mask the depth means were
        taken over, so a later reader can tell which nodes the numbers
        describe.
    output_hashes : mapping
        Engine output filename -> ``"sha256:<64 hex>"``. Content hashes are
        compared; engine binaries are not (compiler-dependent, plan section 3).

    Returns
    -------
    dict
        The record, validated.

    Raises
    ------
    ValueError
        If any field is missing, has the wrong type, or is internally
        inconsistent. The messages list every problem found in one pass.
    """
    record = {
        "schema_version": RECORD_SCHEMA_VERSION,
        "identity": dict(identity),
        "factors": dict(factors),
        "flow": dict(flow),
        "metals": dict(metals),
        "checks": dict(checks),
        "masks": dict(masks),
        "output_hashes": dict(output_hashes),
    }
    validate_record(record)
    return record


def _problems(record: dict) -> t.List[str]:
    """Every schema violation in ``record``, as message strings."""
    bad: t.List[str] = []

    def note(msg: str) -> None:
        bad.append(msg)

    if not isinstance(record, dict):
        return [f"record must be a mapping, got {type(record).__name__}"]

    for key in _scan_forbidden_keys(record):
        note(f"forbidden key {key!r}: mass quantities are g/m2 (ledger D43) "
             "and CncBalR is never carried (ledger D34)")

    missing = [k for k in TOP_LEVEL_FIELDS if k not in record]
    extra = [k for k in record if k not in TOP_LEVEL_FIELDS]
    if missing:
        note(f"missing top-level field(s) {missing}")
    if extra:
        note(f"unknown top-level field(s) {extra}; the schema is closed")
    if missing or extra:
        return bad

    version = record["schema_version"]
    if version != RECORD_SCHEMA_VERSION:
        note(f"schema_version {version!r} is not {RECORD_SCHEMA_VERSION}")
        return bad

    # ---- identity -----------------------------------------------------------
    ident = record["identity"]
    if not isinstance(ident, dict):
        note("identity must be a mapping")
    else:
        _check_fields(ident, _IDENTITY_FIELDS, "identity", note)
        for key in ("run_id", "tier", "scenario", "workspace", "config_path"):
            if key in ident and (not isinstance(ident[key], str) or not ident[key]):
                note(f"identity.{key} must be a non-empty string")
        sha = ident.get("config_sha256")
        if sha is not None and sha != "" and not (isinstance(sha, str)
                                                  and _SHA256_RE.match(sha)):
            note("identity.config_sha256 must be '' or 64 lowercase hex chars")
        for key in ("t_max_d", "t_pond_d"):
            if key in ident:
                try:
                    _finite(ident[key], f"identity.{key}")
                except ValueError as exc:
                    note(str(exc))

    # ---- factors ------------------------------------------------------------
    factors = record["factors"]
    if not isinstance(factors, dict) or not factors:
        note("factors must be a non-empty mapping")
    else:
        for key, value in factors.items():
            if not isinstance(key, str):
                note(f"factors key {key!r} is not a string")
            if isinstance(value, (dict, list)) or value is None:
                note(f"factors[{key!r}] must be a JSON scalar, got "
                     f"{type(value).__name__}")
            elif isinstance(value, float) and not math.isfinite(value):
                note(f"factors[{key!r}] is {value!r}; finite values only")

    # ---- flow ---------------------------------------------------------------
    flow = record["flow"]
    if not isinstance(flow, dict):
        note("flow must be a mapping")
    else:
        _check_fields(flow, _FLOW_FIELDS, "flow", note)
        for key in _FLOW_FIELDS:
            if key in flow:
                try:
                    value = _finite(flow[key], f"flow.{key}")
                    if value < 0:
                        note(f"flow.{key} = {value} must be >= 0")
                except ValueError as exc:
                    note(str(exc))

    # ---- metals -------------------------------------------------------------
    metals = record["metals"]
    if not isinstance(metals, dict) or set(metals) != set(METALS):
        note(f"metals must name exactly {list(METALS)}, got "
             f"{sorted(metals) if isinstance(metals, dict) else metals!r}")
    else:
        for metal in METALS:
            _check_metal(metals[metal], metal, note)

    # ---- checks -------------------------------------------------------------
    checks = record["checks"]
    if not isinstance(checks, dict):
        note("checks must be a mapping")
    else:
        _check_fields(checks, _CHECKS_FIELDS, "checks", note)
        n_total, n_pass = checks.get("n_total"), checks.get("n_pass")
        for key in ("n_total", "n_pass", "engine_exit_code"):
            if key in checks and (isinstance(checks[key], bool)
                                  or not isinstance(checks[key], int)):
                note(f"checks.{key} must be an int")
        if isinstance(n_total, int) and isinstance(n_pass, int) \
                and not (0 <= n_pass <= n_total):
            note(f"checks.n_pass {n_pass} not in [0, n_total={n_total}]")
        if "gating_all_pass" in checks and not isinstance(checks["gating_all_pass"], bool):
            note("checks.gating_all_pass must be a bool")
        notes = checks.get("notes")
        if notes is not None and (not isinstance(notes, list)
                                  or not all(isinstance(x, str) for x in notes)):
            note("checks.notes must be a list of strings")

    # ---- masks --------------------------------------------------------------
    masks = record["masks"]
    if not isinstance(masks, dict):
        note("masks must be a mapping")
    else:
        _check_fields(masks, _MASKS_FIELDS, "masks", note)
        if "peat_nodes" in masks and (isinstance(masks["peat_nodes"], bool)
                                      or not isinstance(masks["peat_nodes"], int)
                                      or masks["peat_nodes"] <= 0):
            note("masks.peat_nodes must be a positive int")
        vals = {}
        for key in ("peat_z_top_m", "peat_z_bottom_m", "peat_span_m"):
            if key in masks:
                try:
                    vals[key] = _finite(masks[key], f"masks.{key}")
                except ValueError as exc:
                    note(str(exc))
        if len(vals) == 3:
            expected = vals["peat_z_bottom_m"] - vals["peat_z_top_m"]
            if abs(expected - vals["peat_span_m"]) > 1.0e-9 * max(1.0, abs(expected)):
                note(f"masks.peat_span_m {vals['peat_span_m']!r} != "
                     f"peat_z_bottom_m - peat_z_top_m ({expected!r})")

    # ---- output hashes ------------------------------------------------------
    hashes = record["output_hashes"]
    if not isinstance(hashes, dict) or not hashes:
        note("output_hashes must be a non-empty mapping")
    else:
        for name, digest in hashes.items():
            if not isinstance(name, str) or not name:
                note(f"output_hashes key {name!r} must be a non-empty string")
            if not (isinstance(digest, str) and _HASH_RE.match(digest)):
                note(f"output_hashes[{name!r}] must match 'sha256:<64 hex>', "
                     f"got {digest!r}")
    return bad


def _check_fields(block: dict, fields, where: str, note) -> None:
    missing = [k for k in fields if k not in block]
    extra = [k for k in block if k not in fields]
    if missing:
        note(f"{where} is missing {missing}")
    if extra:
        note(f"{where} carries unknown key(s) {extra}")


def _check_metal(block, metal: str, note) -> None:
    if not isinstance(block, dict):
        note(f"metals[{metal!r}] must be a mapping")
        return
    _check_fields(block, _METAL_FIELDS, f"metals[{metal!r}]", note)
    for key in ("c_b_mg_per_l", "c_mean_mg_per_l", "pct_of_background",
                "floor_pct", "m0_peat_g_per_m2", "m0_column_g_per_m2",
                "m_g_per_m2",
                "cnc_bal_t_abs_g_per_m2", "c4_overshoot_factor"):
        field = f"metals[{metal!r}].{key}"
        if key not in block:
            continue
        try:
            value = _finite(block[key], field)
            if value < 0:
                note(f"{field} = {value} must be >= 0")
        except ValueError as exc:
            note(str(exc))
    # The defined-consistency pair: resolved is exactly pct > floor, and a
    # STRIPPED record must never carry a resolved magnitude.
    if {"pct_of_background", "floor_pct", "pct_resolved"} <= set(block):
        pct, floor = block["pct_of_background"], block["floor_pct"]
        resolved = block["pct_resolved"]
        if not isinstance(resolved, bool):
            note(f"metals[{metal!r}].pct_resolved must be a bool")
        elif isinstance(pct, (int, float)) and isinstance(floor, (int, float)) \
                and (pct > floor) != resolved:
            note(f"metals[{metal!r}].pct_resolved {resolved} contradicts "
                 f"pct_of_background > floor_pct ({pct!r} > {floor!r})")
    if "m_over_floor" in block:
        value = block["m_over_floor"]
        if value is not None:
            try:
                m = _finite(value, f"metals[{metal!r}].m_over_floor")
                if m < 0:
                    note(f"metals[{metal!r}].m_over_floor must be >= 0 or null")
            except ValueError as exc:
                note(str(exc))
    regime = block.get("regime")
    if regime not in REGIMES:
        note(f"metals[{metal!r}].regime {regime!r} is not one of {list(REGIMES)}")
    elif regime == "STRIPPED" and block.get("pct_resolved") is True:
        note(f"metals[{metal!r}] is STRIPPED but pct_resolved is true; a "
             "sub-floor value must never be quoted as a magnitude (plan "
             "claim criteria)")


def _scan_forbidden_keys(obj, prefix: str = "") -> t.List[str]:
    """Every key anywhere in the record containing a forbidden spelling."""
    hits: t.List[str] = []
    if isinstance(obj, dict):
        for key, value in obj.items():
            name = f"{prefix}.{key}" if prefix else str(key)
            low = str(key).lower()
            if any(bad in low for bad in FORBIDDEN_KEY_SPELLINGS):
                hits.append(name)
            hits += _scan_forbidden_keys(value, name)
    elif isinstance(obj, list):
        for i, value in enumerate(obj):
            hits += _scan_forbidden_keys(value, f"{prefix}[{i}]")
    return hits


#: Relative tolerance for the two internal-consistency WARNINGS. The
#: harvester computes both sides from the same quantities; the tolerance only
#: absorbs the print precision of the stored literals.
CONSISTENCY_RTOL = 1.0e-6


def _warn_consistency(record: dict) -> None:
    """Warn (never fail) when a stored value contradicts its own definition.

    Three relations, each on the one initial-inventory basis it belongs to
    (see the module docstring; the two ``m0`` keys were split on 2026-10-02):

      * ``pct_of_background == 100 * c_mean_mg_per_l / c_b_mg_per_l``
      * ``c4_overshoot_factor == cnc_bal_t_abs_g_per_m2
        / (1e-3 * m0_column_g_per_m2)`` -- equality, because
        ``cnc_bal_t_abs_g_per_m2`` is the run's MAX cumulative imbalance, the
        numerator criterion C4 is stated with, and the column inventory is its
        stated denominator.
      * ``floor_pct <= 100 * cnc_bal_t_abs_g_per_m2 / m0_peat_g_per_m2`` --
        an INEQUALITY, not an equality: ``floor_pct`` divides the imbalance at
        the sample time by the PEAT inventory while ``cnc_bal_t_abs_g_per_m2``
        is the maximum over all printed times, and the maximum cannot be
        smaller. Equality would be asserted wrongly whenever the imbalance
        grows after the sample time; a VIOLATED inequality, however, means the
        two fields do not describe the same run.

    A mismatch is a warning, not a rejection: a record whose numbers are real
    measurements still has evidentiary value, but the mismatch must be visible.
    """
    for metal, block in (record.get("metals") or {}).items():
        try:
            c_b = float(block["c_b_mg_per_l"])
            c_mean = float(block["c_mean_mg_per_l"])
            pct = float(block["pct_of_background"])
            if c_b != 0.0:
                expected = 100.0 * c_mean / c_b
                if abs(pct - expected) > CONSISTENCY_RTOL * max(
                        abs(expected), abs(pct)):
                    warnings.warn(
                        f"metals[{metal!r}].pct_of_background = {pct!r} but "
                        f"100*c_mean/c_b = {expected!r}", UserWarning,
                        stacklevel=3)
            cnc = float(block["cnc_bal_t_abs_g_per_m2"])
            c4 = float(block["c4_overshoot_factor"])
            m0_column = float(block["m0_column_g_per_m2"])
            if m0_column != 0.0:
                expected = cnc / (1.0e-3 * m0_column)
                if abs(c4 - expected) > CONSISTENCY_RTOL * max(
                        abs(expected), abs(c4)):
                    warnings.warn(
                        f"metals[{metal!r}].c4_overshoot_factor = {c4!r} but "
                        f"cnc_bal_t_abs/(1e-3*m0_column) = {expected!r}",
                        UserWarning, stacklevel=3)
            floor = float(block["floor_pct"])
            m0_peat = float(block["m0_peat_g_per_m2"])
            if m0_peat > 0.0:
                bound = 100.0 * cnc / m0_peat
                if floor > bound * (1.0 + CONSISTENCY_RTOL) + CONSISTENCY_RTOL:
                    warnings.warn(
                        f"metals[{metal!r}].floor_pct = {floor!r} exceeds "
                        f"100*cnc_bal_t_abs/m0_peat = {bound!r}; the "
                        "sample-time floor cannot exceed the max-time one, so "
                        "the two fields do not describe one run", UserWarning,
                        stacklevel=3)
        except (KeyError, TypeError, ValueError):
            continue                            # hard schema checks own these


def validate_record(record: dict) -> None:
    """Raise ``ValueError`` listing every schema violation, else return None.

    The check is closed-schema and total: a missing field, an unknown field,
    a NaN, a wrong unit spelling in a key, a ``pct_resolved`` that contradicts
    ``pct > floor``, or a ``STRIPPED`` regime carrying a resolved magnitude
    are all refused in one pass so that a caller sees the whole list. A record
    that passes the schema but whose stored numbers contradict their own
    definitions (see :func:`_warn_consistency`) emits a ``UserWarning``
    instead.
    """
    bad = _problems(record)
    if bad:
        raise ValueError(
            "record does not satisfy the schema "
            f"(version {RECORD_SCHEMA_VERSION}):\n  - " + "\n  - ".join(bad)
        )
    _warn_consistency(record)


def write_record(record: dict, path: Path | str) -> Path:
    """Validate ``record`` and write it as UTF-8 JSON with LF endings.

    Determinism: sorted keys, ``indent=1``, exactly one trailing newline, LF
    everywhere (``newline="\\n"`` defeats the Windows text-mode translation),
    no timestamp. Two runs that produce the same record produce the same
    bytes and therefore the same sha256.

    Parameters
    ----------
    record : dict
        A record from :func:`build_record` (or an equivalent mapping).
    path : Path or str
        Destination file; parent directories are created.

    Returns
    -------
    Path
        The path written.
    """
    validate_record(record)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(record, indent=1, sort_keys=True, allow_nan=False)
    with path.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(text + "\n")
    return path


def read_record(path: Path | str) -> dict:
    """Read a record and validate it against this module's schema.

    Parameters
    ----------
    path : Path or str
        Record file.

    Returns
    -------
    dict
        The parsed record.

    Raises
    ------
    FileNotFoundError
        If ``path`` does not exist.
    ValueError
        If the JSON does not parse or the record fails validation.
    """
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"record not found: {path}")
    with path.open("r", encoding="utf-8") as fh:
        try:
            record = json.load(fh)
        except json.JSONDecodeError as exc:
            raise ValueError(f"{path}: not valid JSON ({exc})") from exc
    validate_record(record)
    return record
