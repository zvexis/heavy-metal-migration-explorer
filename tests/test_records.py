"""Tests for the ensemble record schema (``e1.records``).

Round-trip, byte-determinism, and a battery of validator rejections -- one
mutated field per test -- because a schema whose validator never fires is a
comment, and because every rejection here is a defect the harvest or report
gates would otherwise have to trust nobody wrote.
"""

from __future__ import annotations

import copy
import json
from pathlib import Path

import pytest

from e1 import config as e1config
from e1 import envelope as env
from e1 import records

PROJECT_ROOT = Path(__file__).resolve().parents[1]
S0_CONFIG = PROJECT_ROOT / "config" / "e1_s0.yaml"


def _metal_block(**overrides):
    block = {
        "c_b_mg_per_l": 0.0299,
        "c_mean_mg_per_l": 0.01495,
        "pct_of_background": 50.0,
        "floor_pct": 0.5,
        "pct_resolved": True,
        # The TWO inventories (schema split, P1b1 2026-10-02): the peat-node
        # inventory that floor_pct divides by, and the whole-column
        # ConcVol(t=0) that criterion C4 divides by. 100 and 400 here, so that
        # every identity of _warn_consistency holds in the fixture:
        #   c4   = 1.212 / (1e-3 * 400) = 3.03
        #   floor_pct 0.5 <= 100 * 1.212 / 100 = 1.212  (max over times)
        "m0_peat_g_per_m2": 100.0,
        "m0_column_g_per_m2": 400.0,
        "m_g_per_m2": 40.0,
        "cnc_bal_t_abs_g_per_m2": 1.212,
        "m_over_floor": 80.0,
        "c4_overshoot_factor": 3.03,
        "regime": "DEPLETED",
    }
    block.update(overrides)
    return block


def _record():
    return records.build_record(
        identity={
            "run_id": "T1_0001",
            "tier": "T1",
            "scenario": "ENS_0001",
            "workspace": "runs/ENS/runs/T1_0001",
            "config_path": "runs/ENS/configs/T1_0001.yaml",
            "config_sha256": "a" * 64,
            "t_max_d": 3650.0,
            "t_pond_d": 182.0,
        },
        factors={"kd_organic_Cr": 1000.0, "sand_vg_class": "Sand",
                 "t_pond_d": 182.0},
        flow={"w_pond_m": 91.999, "w_182_m": 91.999, "w_end_m": 93.9,
              "q_pond_m_per_d": 0.505, "q_post_m_per_d": 0.00055},
        metals={m: _metal_block() for m in records.METALS},
        checks={"n_total": 168, "n_pass": 168, "gating_all_pass": True,
                "engine_exit_code": 0, "notes": []},
        # The ARCHIVED mask convention (W1 tp0182 console): 55 of 251 nodes,
        # z = 0.505 .. 0.775 m, span = 0.270 m -- the node on the interface is
        # excluded, so 55/0.270, not 56/0.275.
        masks={"peat_nodes": 55, "peat_z_top_m": 0.505, "peat_z_bottom_m": 0.775,
               "peat_span_m": 0.270},
        output_hashes={"NOD_INF.OUT": "sha256:" + "b" * 64,
                       "BALANCE.OUT": "sha256:" + "c" * 64},
    )


def test_build_and_round_trip(tmp_path):
    record = _record()
    path = records.write_record(record, tmp_path / "T1_0001.json")
    assert path.is_file()
    back = records.read_record(path)
    assert back == record


def test_write_is_byte_deterministic(tmp_path):
    record = _record()
    a = records.write_record(record, tmp_path / "a.json")
    b = records.write_record(record, tmp_path / "b.json")
    assert a.read_bytes() == b.read_bytes()
    assert b"\r\n" not in b.read_bytes()          # LF only, on every platform


def test_metal_list_matches_config_and_envelope():
    cfg = e1config.load_config(S0_CONFIG)
    assert tuple(records.METALS) == tuple(cfg.solutes)
    assert tuple(records.METALS) == tuple(env.METALS)


@pytest.mark.parametrize("mutate, needle", [
    (lambda r: r["metals"].pop("Zn"), "metals must name exactly"),
    (lambda r: r.update(comment="hi"), "unknown top-level field"),
    (lambda r: r.pop("masks"), "missing top-level field"),
    (lambda r: r["factors"].__setitem__("M_mg_per_m2", 1.0), "forbidden key"),
    (lambda r: r["factors"].__setitem__("rel_balance_CncBalR", 0.1), "forbidden key"),
    (lambda r: r["metals"]["Cr"].__setitem__("pct_of_background", float("nan")),
     "finite"),
    (lambda r: (r["metals"]["Cr"].update(pct_of_background=50.0, floor_pct=60.0,
                                         pct_resolved=True)), "contradicts"),
    # pct > floor (so pct_resolved=True is internally consistent) but the
    # regime claims STRIPPED -- the one contradiction that must never be
    # written, because STRIPPED means "below the run's own resolution floor".
    (lambda r: (r["metals"]["Cr"].update(pct_of_background=1.0, floor_pct=0.5,
                                         pct_resolved=True,
                                         regime="STRIPPED")), "STRIPPED"),
    (lambda r: r["metals"]["Cr"].__setitem__("regime", "FOO"), "not one of"),
    (lambda r: r["output_hashes"].__setitem__("NOD_INF.OUT", "md5:abc"),
     "sha256"),
    (lambda r: r["masks"].__setitem__("peat_span_m", 0.5), "peat_span_m"),
    (lambda r: r["checks"].update(n_total=10, n_pass=11), "n_pass"),
    (lambda r: r.__setitem__("schema_version", 2), "schema_version"),
    (lambda r: r["identity"].__setitem__("config_sha256", "xyz"), "64 lowercase hex"),
    (lambda r: r["flow"].__setitem__("w_182_m", -1.0), "must be >= 0"),
    (lambda r: r["metals"]["Pb"].__setitem__("m_over_floor", float("inf")),
     "finite"),
])
def test_validator_rejects(mutate, needle):
    record = copy.deepcopy(_record())
    mutate(record)
    with pytest.raises(ValueError) as exc:
        records.validate_record(record)
    if needle is not None:
        assert needle in str(exc.value)


def test_consistency_identities_warn_but_do_not_fail():
    """F11: a violated definitional identity is a WARN, never a rejection."""
    record = _record()
    record["metals"]["Cr"]["pct_of_background"] = 42.0     # != 100*0.01495/0.0299
    with pytest.warns(UserWarning, match="pct_of_background"):
        records.validate_record(record)                    # must not raise
    record = _record()
    record["metals"]["Pb"]["c4_overshoot_factor"] = 9.99   # != 1.212/0.4
    with pytest.warns(UserWarning, match="c4_overshoot_factor"):
        records.validate_record(record)


def test_peat_inventory_does_not_enter_the_c4_identity():
    """The split, pinned: the C4 identity is on m0_column, NOT m0_peat.

    Before the P1b1 split one key carried both meanings, so a correct record
    made the identity fire. Moving either quantity alone must now warn on ITS
    OWN identity only: m0_column breaks equality, m0_peat breaks the floor
    inequality (and never the c4 one).
    """
    import warnings as warnings_module

    # m0_column moved: the C4 identity warns, the floor inequality is untouched.
    record = _record()
    record["metals"]["Cr"]["m0_column_g_per_m2"] = 100.0
    with pytest.warns(UserWarning, match="m0_column"):
        records.validate_record(record)
    # m0_peat moved UP: the floor inequality warns (its bound
    # 100*cnc/m0_peat drops below the stored floor_pct), and the c4 identity
    # must stay silent.
    record = _record()
    record["metals"]["Cr"]["m0_peat_g_per_m2"] = 300.0    # bound 0.404 < 0.5
    with warnings_module.catch_warnings(record=True) as caught:
        warnings_module.simplefilter("always")
        records.validate_record(record)
    messages = [str(w.message) for w in caught]
    assert any("floor_pct" in m for m in messages), messages
    assert not any("c4_overshoot_factor" in m for m in messages), messages


def test_two_inventory_keys_are_both_required():
    """Each key is closed-schema: dropping either one is a hard rejection."""
    for key in ("m0_peat_g_per_m2", "m0_column_g_per_m2"):
        record = _record()
        record["metals"]["Cr"].pop(key)
        with pytest.raises(ValueError, match=key):
            records.validate_record(record)


def test_consistent_fixture_does_not_warn():
    import warnings as warnings_module

    with warnings_module.catch_warnings():
        warnings_module.simplefilter("error")
        records.validate_record(_record())                 # must be silent


def test_m_over_floor_may_be_null():
    record = _record()
    record["metals"]["Cr"]["m_over_floor"] = None
    records.validate_record(record)              # must NOT raise


def test_write_refuses_invalid_record(tmp_path):
    record = copy.deepcopy(_record())
    record["metals"].pop("Zn")
    target = tmp_path / "bad.json"
    with pytest.raises(ValueError):
        records.write_record(record, target)
    assert not target.exists()


def test_read_rejects_non_json(tmp_path):
    path = tmp_path / "not.json"
    path.write_text("this is not JSON", encoding="utf-8")
    with pytest.raises(ValueError, match="not valid JSON"):
        records.read_record(path)


def test_read_missing_file(tmp_path):
    with pytest.raises(FileNotFoundError):
        records.read_record(tmp_path / "absent.json")


def test_record_is_json_serialisable_without_nan():
    """json.dumps must not need allow_nan: the schema forbids NaN/inf."""
    record = _record()
    text = json.dumps(record, allow_nan=False)
    assert "NaN" not in text and "Infinity" not in text
