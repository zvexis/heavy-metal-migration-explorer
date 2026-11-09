"""Subprocess invocation of the certified HYDRUS-1D 4.08 engine.

Invocation contract (verified, see experiments/sm-migration/README.md and
memory sm-migration-tooling-install): ``hydrus.exe <workspace_dir> -1``,
exactly two arguments, outputs written into ``workspace_dir``. The engine
reads ``GETARG(1)`` directly as the data path (HYDRUS.FOR) with no
dependence on the process's current working directory, so both the
executable and workspace paths passed here must be absolute.
"""

from __future__ import annotations

import subprocess
import time
import typing as t
from dataclasses import dataclass
from pathlib import Path


# INPUT.FOR::OpenSoluteFiles builds each solute output path in a fixed
# `character*200 cFileName` buffer as cDataPath // "/solutex.out" (a
# 12-character suffix). If len(cDataPath) exceeds 188, Fortran's
# assignment silently truncates the trailing characters of the result
# (dropping "out"), and Windows then strips the resulting trailing "."
# from the filename too, yielding a bare "solute<i>" file with no
# extension. Confirmed empirically on this build with a 191-character
# workspace path. This is an engine limitation (not a format bug); the
# defensive fix here is to also accept the bare filename as a match and
# warn loudly, since a genuinely deeply-nested workspace path could still
# trigger it even when the project's own runs/ directory does not.
MAX_SAFE_WORKSPACE_PATH_LEN = 188


class EngineOutputMissingError(RuntimeError):
    """Raised when expected engine outputs are absent after a run.

    Per the project's format gotcha: pre-4.08-format inputs are silently
    misparsed by the engine (solute transport dropped, exit code still 0).
    Absence of the expected SOLUTEi.OUT files is therefore treated as a
    hard failure, never a silent/soft warning.
    """


@dataclass
class RunResult:
    """Result of one engine invocation.

    Attributes
    ----------
    workspace_dir : Path
        Absolute path passed to the engine as argument 1.
    exit_code : int
        Process return code (0 expected on success).
    runtime_seconds : float
        Wall-clock duration of the subprocess call.
    stdout, stderr : str
        Captured process output (the engine writes progress to stdout via
        ``lScreen``-gated writes when run interactively; may be empty).
    """

    workspace_dir: Path
    exit_code: int
    runtime_seconds: float
    stdout: str
    stderr: str


def run_engine(
    exe_path: Path | str,
    workspace_dir: Path | str,
    timeout_seconds: float = 1800.0,
) -> RunResult:
    """Run the compiled HYDRUS-1D engine on ``workspace_dir``.

    Parameters
    ----------
    exe_path : Path or str
        Absolute path to ``hydrus.exe``.
    workspace_dir : Path or str
        Absolute path to the directory containing SELECTOR.IN,
        PROFILE.DAT, ATMOSPH.IN. Outputs are written here by the engine.
    timeout_seconds : float, default=1800.0
        Kill the subprocess if it runs longer than this (defensive; a
        251-node, 5-solute, 3650-day 1-D run is expected to take seconds
        to a few minutes on modern hardware).

    Returns
    -------
    RunResult

    Raises
    ------
    FileNotFoundError
        If ``exe_path`` or ``workspace_dir`` does not exist.
    subprocess.TimeoutExpired
        If the engine does not finish within ``timeout_seconds``.
    """
    exe_path = Path(exe_path).resolve()
    workspace_dir = Path(workspace_dir).resolve()
    if not exe_path.is_file():
        raise FileNotFoundError(f"Engine executable not found: {exe_path}")
    if not workspace_dir.is_dir():
        raise FileNotFoundError(f"Workspace directory not found: {workspace_dir}")

    # List-based args (no shell=True): Python/Windows CreateProcess handles
    # embedded spaces in each argument correctly without manual quoting.
    args = [str(exe_path), str(workspace_dir), "-1"]

    t0 = time.perf_counter()
    proc = subprocess.run(
        args,
        cwd=str(exe_path.parent),
        capture_output=True,
        text=True,
        timeout=timeout_seconds,
    )
    runtime = time.perf_counter() - t0

    return RunResult(
        workspace_dir=workspace_dir,
        exit_code=proc.returncode,
        runtime_seconds=runtime,
        stdout=proc.stdout or "",
        stderr=proc.stderr or "",
    )


def _case_insensitive_listing(workspace_dir: Path) -> t.Dict[str, Path]:
    return {p.name.lower(): p for p in workspace_dir.iterdir() if p.is_file()}


def assert_outputs_exist(workspace_dir: Path | str, n_solutes: int) -> t.Dict[str, Path]:
    """Assert SOLUTE1..N.OUT are present (case-insensitive) and Error.msg is absent.

    This is the hard, fail-loudly gate against the project's known format
    gotcha (pre-4.08 inputs are silently misparsed: solute transport is
    dropped but the engine still exits 0). Absence of any SOLUTEi.OUT, or
    presence of Error.msg, is treated as a run failure.

    Parameters
    ----------
    workspace_dir : Path or str
        Directory the engine was run in.
    n_solutes : int
        Expected number of solutes (NS), e.g. 5 for the E1 baseline.

    Returns
    -------
    dict[str, Path]
        Mapping ``"solute1" -> Path(...), ..., "soluteN" -> Path(...)``,
        each the actual on-disk path (preserving whatever case the engine
        used, e.g. lowercase on the Linux/Docker replication path).

    Raises
    ------
    EngineOutputMissingError
        If any SOLUTEi.OUT is missing or Error.msg is present.
    """
    workspace_dir = Path(workspace_dir)
    if len(str(workspace_dir)) > MAX_SAFE_WORKSPACE_PATH_LEN:
        print(
            f"[e1.runner] WARNING: workspace path is {len(str(workspace_dir))} chars "
            f"(> {MAX_SAFE_WORKSPACE_PATH_LEN}); the engine's fixed-width Fortran "
            "path buffer for solute output files may silently truncate filenames "
            "(see MAX_SAFE_WORKSPACE_PATH_LEN docstring)."
        )
    listing = _case_insensitive_listing(workspace_dir)

    if "error.msg" in listing:
        text = listing["error.msg"].read_text(encoding="ascii", errors="replace")
        raise EngineOutputMissingError(
            f"Engine reported Error.msg in {workspace_dir}:\n{text}"
        )

    resolved: t.Dict[str, Path] = {}
    missing: t.List[str] = []
    for i in range(1, n_solutes + 1):
        key = f"solute{i}.out"
        bare_key = f"solute{i}"  # fallback: long-path truncation, see module docstring above
        if key in listing:
            resolved[f"solute{i}"] = listing[key]
        elif bare_key in listing:
            print(f"[e1.runner] NOTE: {key!r} not found; using truncated-name fallback "
                  f"{bare_key!r} (workspace path length {len(str(workspace_dir))} chars).")
            resolved[f"solute{i}"] = listing[bare_key]
        else:
            missing.append(key)

    if missing:
        present = sorted(listing.keys())
        raise EngineOutputMissingError(
            "Expected solute output file(s) missing after engine run -- this is "
            "the project's known signature of a pre-4.08-format misparse (solute "
            "transport silently dropped, exit code 0). Missing: "
            f"{missing}. Files actually present in {workspace_dir}: {present}"
        )

    for core in ("t_level.out", "nod_inf.out", "balance.out", "obs_node.out"):
        if core not in listing:
            raise EngineOutputMissingError(
                f"Expected core output {core!r} missing in {workspace_dir}; "
                f"files present: {sorted(listing.keys())}"
            )

    return resolved
