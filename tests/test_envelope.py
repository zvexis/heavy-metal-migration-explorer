"""Tests for the approved envelope and for its gate.

Two jobs, in order of importance:

1. Prove the GATE CAN GO RED. A gate that only ever passes is decoration; the
   corrupted-copy tests below mutate one thing at a time -- a D-class range
   that no longer matches the config, an X entry that lost its extension flag,
   an emptied cite -- and require a non-zero exit and a message naming the
   entry.
2. Pin the envelope's structural promises: adopted values inside ranges, the
   T_pond = 3650 d branch outside the range, X entries flagged.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest
import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[1]

ENVELOPE_YAML = PROJECT_ROOT / "envelope" / "parameter_envelope.yaml"
CONFIG_YAML = PROJECT_ROOT / "config" / "e1_s0.yaml"
GATE_PATH = PROJECT_ROOT / "scripts" / "ens_envelope_gate.py"


def _load_gate():
    """The gate as a module, without importing it as a package."""
    spec = importlib.util.spec_from_file_location("ens_envelope_gate", GATE_PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def gate():
    return _load_gate()


@pytest.fixture(scope="module")
def raw_envelope():
    with ENVELOPE_YAML.open("r", encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def test_gate_passes_on_shipped_envelope(gate):
    assert gate.main([]) == 0, f"gate failures: {gate.FAILS}"


def _corrupt(tmp_path, mutate):
    with ENVELOPE_YAML.open("r", encoding="utf-8") as fh:
        data = yaml.safe_load(fh)
    mutate(data)
    out = tmp_path / "parameter_envelope.yaml"
    out.write_text(yaml.safe_dump(data, sort_keys=False), encoding="utf-8")
    return out


def test_gate_rejects_d_range_mismatch(tmp_path, gate):
    """A D range that disagrees with the config's range_L_per_kg must fail."""
    def mutate(data):
        for entry in data["entries"]:
            if entry["id"] == "kd_sand_Cr":
                entry["range"] = [10, 2000]
    bad = _corrupt(tmp_path, mutate)
    assert gate.main(["--envelope", str(bad), "--config", str(CONFIG_YAML)]) == 1
    assert any("kd_sand_Cr" in msg for msg in gate.FAILS), gate.FAILS


def test_gate_rejects_missing_extension_flag(tmp_path, gate):
    def mutate(data):
        for entry in data["entries"]:
            if entry["id"] == "rho_b_peat_kg_per_m3":
                entry.pop("extension", None)
    bad = _corrupt(tmp_path, mutate)
    assert gate.main(["--envelope", str(bad), "--config", str(CONFIG_YAML)]) == 1
    assert any("rho_b_peat_kg_per_m3" in msg for msg in gate.FAILS), gate.FAILS


def test_gate_rejects_empty_cite(tmp_path, gate):
    def mutate(data):
        for entry in data["entries"]:
            if entry["id"] == "t_pond_d":
                entry["cite"] = "   "
    bad = _corrupt(tmp_path, mutate)
    assert gate.main(["--envelope", str(bad), "--config", str(CONFIG_YAML)]) == 1
    assert any("t_pond_d" in msg for msg in gate.FAILS), gate.FAILS


def test_gate_rejects_unresolvable_config_path(tmp_path, gate):
    def mutate(data):
        for entry in data["entries"]:
            if entry["id"] == "ks_peat_m_per_d":
                entry["config_path"] = "hydraulic.materials.peat.Ks_m_per_day"
    bad = _corrupt(tmp_path, mutate)
    assert gate.main(["--envelope", str(bad), "--config", str(CONFIG_YAML)]) == 1
    assert any("ks_peat_m_per_d" in msg for msg in gate.FAILS), gate.FAILS


def test_gate_rejects_orphan_out_of_range_alternative(tmp_path, gate):
    """F5: an out-of-range discrete alternative without its branch must fail."""
    def mutate(data):
        data["named_branches"] = [b for b in data["named_branches"]
                                  if b["id"] != "LAND20-2005_current_edition"]
    bad = _corrupt(tmp_path, mutate)
    assert gate.main(["--envelope", str(bad), "--config", str(CONFIG_YAML)]) == 1
    assert any("discrete-alternatives" in msg for msg in gate.FAILS), gate.FAILS


def test_gate_rejects_frozen_node_count(tmp_path, gate):
    """F4: the node count must not reappear as a frozen item."""
    def mutate(data):
        data["frozen"].append({"id": "grid_expected_node_count",
                               "config_path": "grid.expected_node_count",
                               "value": 251, "why": "wrong by construction"})
    bad = _corrupt(tmp_path, mutate)
    assert gate.main(["--envelope", str(bad), "--config", str(CONFIG_YAML)]) == 1
    assert any("grid_expected_node_count" in msg for msg in gate.FAILS), gate.FAILS


def test_gate_rejects_adopted_outside_range(tmp_path, gate):
    def mutate(data):
        for entry in data["entries"]:
            if entry["id"] == "kd_organic_Zn":
                entry["adopted"] = 99999            # outside [10, 1000]
    bad = _corrupt(tmp_path, mutate)
    assert gate.main(["--envelope", str(bad), "--config", str(CONFIG_YAML)]) == 1
    assert any("kd_organic_Zn" in msg for msg in gate.FAILS), gate.FAILS


def test_t_pond_branch_is_outside_the_envelope(raw_envelope):
    t_pond = next(e for e in raw_envelope["entries"] if e["id"] == "t_pond_d")
    lo, hi = t_pond["range"]
    assert not (lo <= 3650.0 <= hi)
    branch = raw_envelope["named_branches"][0]
    assert branch["parameter_id"] == "t_pond_d"
    assert branch["value"] == 3650.0
    assert branch["in_envelope"] is False


def test_every_entry_adopted_inside_range(raw_envelope):
    for entry in raw_envelope["entries"]:
        if entry["scale"] == "discrete":
            assert entry["adopted"] in entry["range"], entry["id"]
        else:
            lo, hi = entry["range"]
            assert lo <= entry["adopted"] <= hi, entry["id"]


def test_frozen_list_covers_the_plan_requirements(raw_envelope):
    ids = {f["id"] for f in raw_envelope["frozen"]}
    assert {"mualem_ell", "decay_lambda_dissolved_per_d",
            "print_times_d", "t_max_d"} <= ids
    assert raw_envelope["frozen"]
    for item in raw_envelope["frozen"]:
        assert item["why"].strip(), item["id"]


def test_grid_policy_is_declared_and_node_count_is_not_frozen(raw_envelope):
    """F4: a sampled geometry moves the domain, so the node count is derived."""
    frozen_ids = {f["id"] for f in raw_envelope["frozen"]}
    assert "grid_expected_node_count" not in frozen_ids
    policy = raw_envelope["meta"]["recompute_per_point"]
    rec = {i["id"] for i in policy["recomputed"]}
    assert {"grid_expected_node_count", "obs_absolute_depths_m", "r_expected",
            "aqueous_expected_mg_per_L", "dt_max_ceiling_d"} <= rec
    fro = {i["id"]: i for i in policy["frozen"]}
    assert {"grid_dz_fine_m", "grid_dz_coarse_m",
            "grid_fine_to_coarse_depth_m",
            "obs_depths_below_interface_m"} <= set(fro)
    # the observation-depth flag rule must be stated somewhere in the policy
    joined = " ".join(str(v) for item in policy["recomputed"]
                      for v in item.values())
    assert "SAND" in joined or "sand" in joined


def test_range_class_marks_the_three_constructed_ranges(raw_envelope):
    """F3: value documented, range constructed -- marked explicitly."""
    marked = {e["id"] for e in raw_envelope["entries"]
              if e.get("class") == "D" and e.get("range_class") == "X"}
    assert marked == {"t_pond_d", "q_pond_m_per_d", "ks_sludge_m_per_d"}
    for entry in raw_envelope["entries"]:
        assert entry.get("range_class", entry["class"]) in ("D", "X")


def test_land_edition_branch_covers_the_out_of_range_alternatives(raw_envelope):
    """F5: out-of-range discrete alternatives must be named branches."""
    branch_values = set()
    for branch in raw_envelope["named_branches"]:
        value = branch.get("value")
        if isinstance(value, (int, float)) and not isinstance(value, bool):
            branch_values.add(float(value))
        for v in (branch.get("values") or {}).values():
            branch_values.add(float(v))
    for entry in raw_envelope["entries"]:
        for alt in entry.get("discrete_alternatives") or []:
            lo, hi = entry["range"]
            if not (lo <= alt["value"] <= hi):
                assert float(alt["value"]) in branch_values, (entry["id"], alt)


def test_no_timestamps_in_the_envelope(raw_envelope):
    """Determinism: the study design carries no wall-clock-dependent field."""
    text = ENVELOPE_YAML.read_text(encoding="utf-8")
    assert "generated_at" not in text and "timestamp" not in text
