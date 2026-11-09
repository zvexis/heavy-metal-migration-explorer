"""Parsers for HYDRUS-1D 4.08 ASCII output files.

Column layouts were derived from ``engine/src/OUTPUT.FOR`` (the exact
``write``/``format`` statements for ``TLInf``, ``NodOut``, ``SubReg``,
``ObsNod`` and the per-solute writer) and cross-checked against the
verified reference outputs in ``verification/ws_r1``. All outputs are
list-directed/formatted ASCII with generous field widths, so a
whitespace-split parse is robust; each function is defensive about
variable trailing-column counts (e.g. SOLUTEi.OUT's observation-node tail
depends on ``lFlux``) rather than assuming a hard-coded width.

Every function returns a tidy ``pandas.DataFrame`` (long format where the
underlying file is naturally block-structured, e.g. BALANCE.OUT and
NOD_INF.OUT).
"""

from __future__ import annotations

import re
import typing as t
from pathlib import Path

import pandas as pd


# =============================================================================
# Shared helpers
# =============================================================================

def _read_lines(path: Path | str) -> t.List[str]:
    return Path(path).read_text(encoding="ascii", errors="replace").splitlines()


def _find_tabular_data_start(lines: t.List[str]) -> int:
    """Index of the first data row in a T_LEVEL.OUT/SOLUTEi.OUT-style file.

    These files share the layout: N header lines, a column-name row, a
    units row whose first token is ``[T]``, then (optionally) one blank
    line, then data. Locating the ``[T]`` units row and skipping forward
    over any blank line(s) is robust to the exact header line count,
    which differs between T_LEVEL.OUT (has a blank separator) and
    SOLUTEi.OUT (does not).
    """
    for i, line in enumerate(lines):
        if line.strip().startswith("[T]"):
            j = i + 1
            while j < len(lines) and not lines[j].strip():
                j += 1
            return j
    raise ValueError("Could not locate the '[T]' units row (unexpected file format)")


def _is_int_token(tok: str) -> bool:
    try:
        int(tok)
        return True
    except ValueError:
        return False


def _strip_end_marker(lines: t.List[str]) -> t.List[str]:
    """Drop blank lines and a trailing ``end`` marker line, if present.

    T_LEVEL.OUT and SOLUTEi.OUT are terminated by a literal ``end`` line
    (same convention as ATMOSPH.IN); this must be excluded before numeric
    parsing.
    """
    return [ln for ln in lines if ln.strip() and ln.strip().lower() != "end"]


# =============================================================================
# T_LEVEL.OUT
# =============================================================================

T_LEVEL_COLUMNS = [
    "time", "rTop", "rRoot", "vTop", "vRoot", "vBot",
    "sum_rTop", "sum_rRoot", "sum_vTop", "sum_vRoot", "sum_vBot",
    "hTop", "hRoot", "hBot", "RunOff", "sum_RunOff", "Volume",
    "sum_Infil", "sum_Evap", "TLevel", "Cum_WTrans", "SnowLayer",
]


def parse_t_level(path: Path | str) -> pd.DataFrame:
    """Parse T_LEVEL.OUT into a tidy DataFrame, one row per print step.

    Columns match ``OUTPUT.FOR::TLInf`` format 130/170 exactly (see
    :data:`T_LEVEL_COLUMNS`). ``vTop``/``hTop`` are the emergent top Darcy
    flux and pressure head used for the ponding acceptance gates; sign
    convention: negative flux = downward/infiltration (HYDRUS-1D
    universal convention, confirmed against ws_r1).

    Parameters
    ----------
    path : Path or str
        Path to T_LEVEL.OUT.

    Returns
    -------
    pd.DataFrame
        Columns as in :data:`T_LEVEL_COLUMNS`, one row per print step.
    """
    lines = _read_lines(path)
    start = _find_tabular_data_start(lines)
    data_lines = _strip_end_marker(lines[start:])
    rows = [ln.split() for ln in data_lines]
    df = pd.DataFrame(rows, columns=T_LEVEL_COLUMNS)
    for c in T_LEVEL_COLUMNS:
        df[c] = pd.to_numeric(df[c], errors="raise")
    df["TLevel"] = df["TLevel"].astype(int)
    return df


# =============================================================================
# SOLUTEi.OUT
# =============================================================================

SOLUTE_BASE_COLUMNS = [
    "time", "cvTop", "cvBot", "sum_cvTop", "sum_cvBot", "cvCh0", "cvCh1",
    "cTop", "cRoot", "cBot", "cvRoot", "sum_cvRoot", "sum_cvNEql",
    "TLevel", "cGWL", "cRunOff", "sum_cRunOff",
]


def parse_solute_out(path: Path | str) -> pd.DataFrame:
    """Parse one SOLUTEi.OUT into a tidy DataFrame, one row per print step.

    The first 17 columns (:data:`SOLUTE_BASE_COLUMNS`) are always present
    (``OUTPUT.FOR::TLInf`` format 190). If ``lFlux=.true.`` the engine
    appends up to ``min(NObs,3)`` observation-node ``(flux*conc,
    sum(flux*conc))`` pairs; this run uses ``lFlux=.false.`` so no extra
    columns are expected, but the parser detects and names any extra
    trailing columns generically (``obs_extra_0``, ``obs_extra_1``, ...)
    rather than assuming a fixed width.

    ``cvTop``/``cvBot`` etc. are already sign-adjusted by the engine to
    the "positive into the region" convention (see the file's own header
    note), so no further sign handling is needed here.

    Parameters
    ----------
    path : Path or str
        Path to a SOLUTEi.OUT file.

    Returns
    -------
    pd.DataFrame
    """
    lines = _read_lines(path)
    start = _find_tabular_data_start(lines)
    data_lines = [ln for ln in lines[start:] if ln.strip()]
    rows = [ln.split() for ln in data_lines]
    n_extra = max(len(r) for r in rows) - len(SOLUTE_BASE_COLUMNS) if rows else 0
    n_extra = max(n_extra, 0)
    columns = SOLUTE_BASE_COLUMNS + [f"obs_extra_{k}" for k in range(n_extra)]
    df = pd.DataFrame(rows, columns=columns)
    for c in columns:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df["TLevel"] = df["TLevel"].astype("Int64")
    return df


# =============================================================================
# NOD_INF.OUT
# =============================================================================

_TIME_BLOCK_RE = re.compile(r"^\s*Time:\s*([+-]?\d[\d.]*(?:[eE][+-]?\d+)?)\s*$")

NOD_INF_BASE_COLUMNS = [
    "node", "depth_m", "head_m", "theta", "K", "Cap", "flux", "sink",
    "kappa", "v_over_kstop", "temp",
]


def parse_nod_inf(
    path: Path | str, n_solutes: int, solute_names: t.Optional[t.List[str]] = None
) -> pd.DataFrame:
    """Parse NOD_INF.OUT into a tidy long-format DataFrame (one row per node-time).

    NOD_INF.OUT is block-structured: a ``Time:`` marker, a column-header
    pair of lines, then one row per node (``OUTPUT.FOR::NodOut`` format
    120/130), node numbering 1=surface..N=bottom (matches PROFILE.DAT row
    order). ``depth_m`` is HYDRUS's own x-coordinate (0 at the surface,
    negative downward); a convenience column ``z_m = -depth_m`` (positive
    downward, matching the rest of this package) is added.

    Parameters
    ----------
    path : Path or str
        Path to NOD_INF.OUT.
    n_solutes : int
        Number of solutes NS (fixes the trailing Conc/Sorb column count).
    solute_names : list[str], optional
        Names to label the Conc/Sorb columns with (default ``"1".."NS"``).

    Returns
    -------
    pd.DataFrame
        Columns: ``time``, :data:`NOD_INF_BASE_COLUMNS`, ``conc_<solute>``
        x NS, ``sorb_<solute>`` x NS, ``z_m``.

    Raises
    ------
    ValueError
        If a data row has fewer tokens than the expected column count.
    """
    solute_names = solute_names or [str(i + 1) for i in range(n_solutes)]
    conc_cols = [f"conc_{s}" for s in solute_names]
    sorb_cols = [f"sorb_{s}" for s in solute_names]
    all_cols = NOD_INF_BASE_COLUMNS + conc_cols + sorb_cols
    ncols = len(all_cols)

    lines = _read_lines(path)
    n = len(lines)
    records: t.List[dict] = []
    i = 0
    while i < n:
        m = _TIME_BLOCK_RE.match(lines[i])
        if not m:
            i += 1
            continue
        current_time = float(m.group(1))
        j = i + 1
        while j < n and (not lines[j].split() or lines[j].split()[0] != "Node"):
            j += 1
        if j >= n:
            break
        j += 2  # header line + units line
        while j < n and not lines[j].strip():
            j += 1
        while j < n:
            toks = lines[j].split()
            if not toks or not _is_int_token(toks[0]):
                break
            if len(toks) < ncols:
                raise ValueError(
                    f"NOD_INF.OUT data row at line {j + 1} has {len(toks)} tokens, "
                    f"expected >= {ncols} for NS={n_solutes}: {lines[j]!r}"
                )
            vals = [float(x) for x in toks[:ncols]]
            rec = dict(zip(all_cols, vals))
            rec["time"] = current_time
            records.append(rec)
            j += 1
        i = j

    df = pd.DataFrame.from_records(records)
    if df.empty:
        return df
    df["node"] = df["node"].astype(int)
    df["z_m"] = -df["depth_m"]
    return df[["time"] + all_cols + ["z_m"]]


# =============================================================================
# BALANCE.OUT
# =============================================================================

_BAL_TIME_RE = re.compile(r"^\s*Time\s+\[T\]\s*([+-]?\d[\d.]*(?:[eE][+-]?\d+)?)\s*$")
_BAL_LABEL_RE = re.compile(r"^\s*([A-Za-z][A-Za-z0-9 .\-]*?)\s*\[[^\]]*\]\s*(.*)$")

_BAL_MULTI_SPECIES = {"ConcVol", "ConcVolIm", "SorbVolIm", "SorbVolIm2", "cMean", "cMeanIm", "sMeanIm"}
_BAL_MULTI_NOSPECIES = {"Area", "W-volume", "W-volumeI", "In-flow", "h Mean", "HeatVol", "tMean"}
_BAL_SINGLE_SPECIES = {"CncBalT", "CncBalR"}
_BAL_SINGLE_NOSPECIES = {"Top Flux", "Bot Flux", "WatBalT", "WatBalR"}


def parse_balance(path: Path | str) -> pd.DataFrame:
    """Parse BALANCE.OUT into a tidy long-format DataFrame.

    BALANCE.OUT layout (``OUTPUT.FOR::SubReg``): each print time is one
    block; within a block, most quantities are rows of ``[Total,
    Region_1, ..., Region_NLay]`` values (``Area``, ``W-volume``,
    ``In-flow``, ``h Mean``, and their per-solute analogues ``ConcVol``/
    ``cMean``); ``Top Flux``/``Bot Flux``/``WatBalT``/``WatBalR`` and the
    per-solute ``CncBalT``/``CncBalR`` are single (global, not
    per-region) values. ``WatBalT``/``WatBalR``/``CncBalT``/``CncBalR``
    are absent from the very first (``t=tInit``) block, since a mass
    balance residual is undefined before any time has elapsed.

    Parameters
    ----------
    path : Path or str
        Path to BALANCE.OUT.

    Returns
    -------
    pd.DataFrame
        Columns: ``time``, ``quantity``, ``solute`` (nullable int,
        1-based), ``region`` (``"total"`` or 1-based subregion int,
        ``None`` for global-only quantities), ``value``.
    """
    lines = _read_lines(path)
    records: t.List[dict] = []
    current_time: t.Optional[float] = None

    for line in lines:
        tm = _BAL_TIME_RE.match(line)
        if tm:
            current_time = float(tm.group(1))
            continue
        if current_time is None:
            continue
        lm = _BAL_LABEL_RE.match(line)
        if not lm:
            continue
        label = lm.group(1).strip()
        rest = lm.group(2).strip()
        if not rest:
            continue

        if label in _BAL_MULTI_SPECIES:
            toks = rest.split()
            solute = int(toks[0])
            for ridx, val in enumerate(toks[1:]):
                region = "total" if ridx == 0 else ridx
                records.append(dict(time=current_time, quantity=label, solute=solute,
                                     region=region, value=float(val)))
        elif label in _BAL_MULTI_NOSPECIES:
            toks = rest.split()
            for ridx, val in enumerate(toks):
                region = "total" if ridx == 0 else ridx
                records.append(dict(time=current_time, quantity=label, solute=None,
                                     region=region, value=float(val)))
        elif label in _BAL_SINGLE_SPECIES:
            toks = rest.split()
            solute = int(toks[0])
            records.append(dict(time=current_time, quantity=label, solute=solute,
                                 region=None, value=float(toks[1])))
        elif label in _BAL_SINGLE_NOSPECIES:
            toks = rest.split()
            records.append(dict(time=current_time, quantity=label, solute=None,
                                 region=None, value=float(toks[0])))
        # Unrecognized labels (e.g. future HYDRUS versions) are skipped
        # silently; this parser targets the E1 (lWat, lChem, no heat/dual
        # porosity/bacteria) configuration.

    return pd.DataFrame.from_records(records)


def summarize_balance(df: pd.DataFrame) -> dict:
    """Reduce a parsed BALANCE.OUT DataFrame to the C4 mass-balance gate.

    Parameters
    ----------
    df : pd.DataFrame
        Output of :func:`parse_balance`.

    Returns
    -------
    dict
        ``{"max_abs_WatBalR_pct": float,
           "max_abs_CncBalR_pct": {solute_index: float, ...},
           "n_times_reported": int}``
    """
    watbalr = df[df["quantity"] == "WatBalR"]
    cncbalr = df[df["quantity"] == "CncBalR"]
    per_solute = (
        cncbalr.groupby("solute")["value"].apply(lambda s: float(s.abs().max())).to_dict()
        if not cncbalr.empty
        else {}
    )
    return {
        "max_abs_WatBalR_pct": float(watbalr["value"].abs().max()) if not watbalr.empty else float("nan"),
        "max_abs_CncBalR_pct": per_solute,
        "n_times_reported": int(watbalr["time"].nunique()) if not watbalr.empty else 0,
    }


# =============================================================================
# OBS_NODE.OUT
# =============================================================================

def parse_obs_node(
    path: Path | str, n_obs: int, solute_names: t.Optional[t.List[str]] = None
) -> pd.DataFrame:
    """Parse OBS_NODE.OUT into a tidy DataFrame, one row per print step.

    Layout (``INPUT.FOR::NodInf`` header, ``OUTPUT.FOR::ObsNod`` data
    rows): 4 program-preamble lines, then (only if ``NObs>0``) two label
    lines, then one data row per print step: ``time`` followed by
    ``NObs`` groups of ``(h, theta, temp_or_flux, conc_1..conc_NS)``.
    This run uses ``lFlux=.false.``, so the third value per group is
    temperature (a constant 20.0 placeholder, since ``lTemp=.false.``).
    Terminated by a line starting with ``end``.

    Parameters
    ----------
    path : Path or str
        Path to OBS_NODE.OUT.
    n_obs : int
        Number of observation nodes (must match PROFILE.DAT's NObs).
    solute_names : list[str], optional
        Names for the per-node concentration columns.

    Returns
    -------
    pd.DataFrame
        Columns: ``time``, then for k=1..n_obs:
        ``obs{k}_h``, ``obs{k}_theta``, ``obs{k}_temp``,
        ``obs{k}_conc_<solute>`` (one per solute).
    """
    lines = _read_lines(path)
    header_skip = 4 + (2 if n_obs > 0 else 0)
    data_lines = [ln for ln in lines[header_skip:] if ln.strip() and not ln.strip().lower().startswith("end")]

    if n_obs == 0:
        return pd.DataFrame(columns=["time"])

    ns = len(solute_names) if solute_names else 0
    solute_names = solute_names or []
    per_obs_cols: t.List[str] = []
    for k in range(1, n_obs + 1):
        per_obs_cols += [f"obs{k}_h", f"obs{k}_theta", f"obs{k}_temp"]
        per_obs_cols += [f"obs{k}_conc_{s}" for s in solute_names]
    columns = ["time"] + per_obs_cols
    ncols = len(columns)

    rows = []
    for ln in data_lines:
        toks = ln.split()
        if len(toks) < ncols:
            continue  # tolerate a stray short/partial line rather than hard-failing
        try:
            rows.append([float(x) for x in toks[:ncols]])
        except ValueError:
            continue  # non-numeric line (e.g. a repeated column header) -- skip

    df = pd.DataFrame(rows, columns=columns)
    return df
