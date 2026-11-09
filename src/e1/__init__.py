"""E1 input templater for the verified HYDRUS-1D 4.08 engine.

This package turns the Section-10 ("First exploratory run, E1") model
specification in ``articles/Dainiaus/model/model_description.tex`` into
HYDRUS-1D 4.08 ASCII input files (SELECTOR.IN, PROFILE.DAT, ATMOSPH.IN),
runs the certified static engine, and parses its outputs into tidy pandas
DataFrames for downstream analysis.

Modules
-------
config
    YAML config loading and typed access to the E1 parameter set.
grid
    Finite-element node grid, material/layer assignment, initial
    conditions (hydrostatic head, aqueous-equivalent solute
    concentrations).
writers
    ASCII writers for SELECTOR.IN, PROFILE.DAT and ATMOSPH.IN
    (HYDRUS-1D 4.08 / ``Pcp_File_Version=4`` format only).
runner
    Subprocess invocation of the compiled engine and post-run
    output-existence assertions.
parsers
    Readers for T_LEVEL.OUT, NOD_INF.OUT, BALANCE.OUT, OBS_NODE.OUT and
    SOLUTEi.OUT, returning tidy pandas DataFrames.
checks
    Pre-run self-validation (retardation factors, aqueous initial
    concentrations, grid Peclet/Courant consistency, PROFILE.DAT
    geometry) and post-run mechanical checks (mass balance, emergent
    flux/head during ponding, output completeness), rendered to
    ``CHECKS.md``.

Everything in this package is deterministic (no RNG); reproducibility
follows from the YAML config plus the pinned engine binary.
"""

from __future__ import annotations

__all__ = ["config", "grid", "writers", "runner", "parsers", "checks"]
