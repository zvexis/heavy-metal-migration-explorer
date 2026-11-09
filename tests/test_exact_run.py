"""Tests for the public exact-run path (``scripts/exact_run.py``).

EVERY TEST HERE IS ENGINE-FREE
==============================
The exact-run path's contract is that the engine is the LAST stage and is
never reached by a refusal. These tests pin exactly that:

* the three refusal classes of the brief -- missing engine, workspace path at
  or over the engine's 188-character limit, point outside the approved
  envelope -- each REFUSE with a named message and a non-zero exit;
* the smoke edit touches exactly two lines (tMax and print times) and the
  edited config still loads and passes every gating self-validation check;
* a dry run writes the three engine input files and stops before the engine,
  writing no record and no report.

A refusal test that accidentally invoked the engine would be an engine run in
disguise, so the missing-engine test passes an explicit nonexistent
``--engine`` (resolution fails before anything else) and the default-resolution
test runs in a temporary project root where no ``engine/bin/hydrus.exe``
exists. Nothing here executes ``hydrus.exe``.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = PROJECT_ROOT / "scripts"
for _p in (PROJECT_ROOT / "src", SCRIPTS):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import exact_run                                            # noqa: E402
import ens_make_configs                                     # noqa: E402
from e1 import config as e1config                           # noqa: E402

S0_ARCHIVE = PROJECT_ROOT / "runs" / "S0" / "20260730T102612Z"


def write_point(path: Path, point_id: str, values: dict) -> Path:
    path.write_text(json.dumps({"point_id": point_id, "values": values}) + "\n",
                    encoding="utf-8", newline="\n")
    return path


# ---------------------------------------------------------------------------
# Refusal 1: no engine
# ---------------------------------------------------------------------------

def test_explicit_missing_engine_is_refused_with_a_build_pointer(tmp_path):
    """--engine <nonexistent> exits 1 with the build pointer, not a traceback."""
    point = write_point(tmp_path / "p.json", "some_point", {})
    rc = exact_run.main(["--point", str(point), "--out", str(tmp_path / "out"),
                         "--engine", str(tmp_path / "no" / "hydrus.exe")])
    assert rc == 1


def test_explicit_missing_engine_message(tmp_path, capsys):
    point = write_point(tmp_path / "p.json", "some_point", {})
    rc = exact_run.main(["--point", str(point), "--out", str(tmp_path / "out"),
                         "--engine", str(tmp_path / "no" / "hydrus.exe")])
    err = capsys.readouterr().err
    assert rc == 1
    for token in ("REFUSED", "github.com/phydrus/source_code", "b984da6",
                  "build-windows.md", "Dockerfile", "--engine"):
        assert token in err, token
    # No workspace was created and no traceback was printed.
    assert not (tmp_path / "out").exists()
    assert "Traceback" not in err


def test_default_engine_missing_uses_the_default_location(tmp_path, capsys,
                                                          monkeypatch):
    """With no --engine, resolution looks at <project>/engine/bin/hydrus.exe.

    Run against a temporary project root (so no engine exists there) and
    require the refusal to NAME that default path -- the message must say
    where the engine was looked for.
    """
    fake_root = tmp_path / "fake_project"
    fake_root.mkdir()
    monkeypatch.setattr(exact_run, "PROJECT_ROOT", fake_root)
    point = write_point(tmp_path / "p.json", "some_point", {})
    rc = exact_run.main(["--point", str(point), "--out", str(tmp_path / "out")])
    err = capsys.readouterr().err
    assert rc == 1
    assert "hydrus.exe" in err and "engine not found" in err
    assert not (tmp_path / "out").exists()


# ---------------------------------------------------------------------------
# Refusal 2: the 188-character workspace path budget
# ---------------------------------------------------------------------------

def test_workspace_path_at_the_limit_is_refused_before_any_write(tmp_path,
                                                                 capsys):
    """A workspace path >= the engine's limit must refuse and write nothing."""
    from e1 import runner
    # Build an --out whose <out>/<point_id> reaches the limit exactly.
    point_id = "longpath"
    base = tmp_path.as_posix()
    need = runner.MAX_SAFE_WORKSPACE_PATH_LEN - len(base) - len(point_id) - 1
    assert need > 0, "pytest tmp_path is unexpectedly long"
    # `need` characters of filler in one directory name; Path.resolve keeps it.
    filler = "d" * need
    out = tmp_path / filler
    point = write_point(tmp_path / "p.json", point_id, {})
    rc = exact_run.main(["--point", str(point), "--out", str(out), "--dry-run"])
    err = capsys.readouterr().err
    assert rc == 1
    assert str(runner.MAX_SAFE_WORKSPACE_PATH_LEN) in err
    assert "REFUSED" in err
    assert not out.exists()


# ---------------------------------------------------------------------------
# Refusal 3: the point is outside the approved envelope
# ---------------------------------------------------------------------------

def test_point_below_the_envelope_range_is_refused_and_writes_nothing(
        tmp_path, capsys):
    # kd_organic_Cr's approved range is [100, 10000] L/kg (envelope YAML).
    point = write_point(tmp_path / "p.json", "outside", {"kd_organic_Cr": 50.0})
    out = tmp_path / "out"
    rc = exact_run.main(["--point", str(point), "--out", str(out), "--dry-run"])
    err = capsys.readouterr().err
    assert rc == 1
    assert "OUTSIDE the approved envelope range" in err
    assert not out.exists(), "a refused point must leave no workspace behind"


def test_unknown_entry_id_is_refused(tmp_path, capsys):
    point = write_point(tmp_path / "p.json", "typo", {"kd_organic_Zr": 100.0})
    rc = exact_run.main(["--point", str(point), "--out", str(tmp_path / "out"),
                         "--dry-run"])
    err = capsys.readouterr().err
    assert rc == 1
    assert "unknown envelope entry id" in err


# ---------------------------------------------------------------------------
# The smoke edit: exactly two lines, and the result still loads and checks
# ---------------------------------------------------------------------------

def test_smoke_edit_touches_only_the_two_time_lines():
    """apply_smoke changes tMax and print times and NOTHING else."""
    text = ens_make_configs.BASE.read_text(encoding="utf-8")
    edited_text, edited = exact_run.apply_smoke(text)
    assert edited == ["tMax_d", "print_times_d"]
    before = text.splitlines()
    after = edited_text.splitlines()
    assert len(before) == len(after)
    changed = [(a, b) for a, b in zip(before, after) if a != b]
    assert len(changed) == 2
    for a, b in changed:
        assert "SMOKE RUN" in b, (a, b)
    joined = "\n".join(after)
    assert "  tMax_d: 200.0 " in joined
    assert "  print_times_d: [2, 8, 30, 182] " in joined


def test_smoke_edit_matches_once_only(tmp_path):
    """The asserted surgery refuses text without the exact base lines."""
    with pytest.raises(exact_run.ExactRunRefused):
        exact_run.apply_smoke("time:\n  tMax_d: 10.0\n")
    # And a base-format text is accepted exactly once.
    out, edited = exact_run.apply_smoke(ens_make_configs.BASE.read_text(
        encoding="utf-8"))
    assert edited == ["tMax_d", "print_times_d"]


def test_smoke_config_loads_and_passes_every_gating_check(tmp_path):
    """The smoke-edited config is a valid config: load_config + 168 checks.

    This is the load-bearing engine-free guarantee behind ``--smoke``: the
    only difference from the paper's configuration is the horizon, and the
    derived expectation tables (which do not depend on the horizon) still
    validate.
    """
    point = write_point(tmp_path / "p.json", "smoke_check", {})
    out = tmp_path / "out"
    rc = exact_run.main(["--point", str(point), "--out", str(out), "--smoke",
                         "--dry-run"])
    assert rc == 0
    ws = out / "smoke_check"
    cfg = e1config.load_config(ws / "config_used.yaml")
    assert float(cfg.time["tMax_d"]) == exact_run.SMOKE_TMAX_D
    assert [float(x) for x in cfg.time["print_times_d"]] == [2, 8, 30, 182]
    # The report-style artefacts of a dry run: inputs only, no record.
    for name in ("SELECTOR.IN", "PROFILE.DAT", "ATMOSPH.IN"):
        assert (ws / name).is_file(), name
    assert not (ws / "record.json").exists()
    assert not (ws / "report.md").exists()


# ---------------------------------------------------------------------------
# Dry run: the three inputs, no record, no report
# ---------------------------------------------------------------------------

def test_dry_run_writes_the_three_inputs_and_stops(tmp_path, capsys):
    point = write_point(tmp_path / "p.json", "dry_point", {})
    out = tmp_path / "out"
    rc = exact_run.main(["--point", str(point), "--out", str(out), "--dry-run"])
    assert rc == 0
    ws = out / "dry_point"
    assert (ws / "config_used.yaml").is_file()
    for name in ("SELECTOR.IN", "PROFILE.DAT", "ATMOSPH.IN"):
        assert (ws / name).is_file(), name
    assert not (ws / "record.json").exists()
    assert not (ws / "report.md").exists()
    assert "DRY RUN" in capsys.readouterr().out


@pytest.mark.skipif(not S0_ARCHIVE.is_dir(),
                    reason="the archived S0 baseline is not present in this "
                           "checkout (public export)")
def test_dry_run_inputs_reproduce_the_archived_s0_inputs(tmp_path):
    """The all-adopted point written by exact_run == the S0 archive bytes.

    PROFILE.DAT and ATMOSPH.IN byte-identical; SELECTOR.IN differing only in
    the free-text run-title line (which carries the scenario id by design).
    The full engine-level comparison is ``scripts/ens_anchor_check.py``; this
    is its engine-free half, and it is what makes ``--dry-run`` a meaningful
    install check.
    """
    point = write_point(tmp_path / "p.json", "exact_adopted", {})
    out = tmp_path / "out"
    assert exact_run.main(["--point", str(point), "--out", str(out),
                           "--dry-run"]) == 0
    ws = out / "exact_adopted"
    for name in ("PROFILE.DAT", "ATMOSPH.IN"):
        assert (ws / name).read_bytes() == (S0_ARCHIVE / name).read_bytes(), name
    a = (ws / "SELECTOR.IN").read_text(encoding="ascii").splitlines()
    b = (S0_ARCHIVE / "SELECTOR.IN").read_text(encoding="ascii").splitlines()
    assert len(a) == len(b)
    diff = [i for i, (x, y) in enumerate(zip(a, b)) if x != y]
    assert len(diff) == 1, diff
    line = a[diff[0]]
    assert "heavy-metal migration" in line
    assert "exact_adopted" in line and "S0" in b[diff[0]]
