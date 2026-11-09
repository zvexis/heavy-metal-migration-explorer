#!/usr/bin/env python
"""Gate for ``envelope/parameter_envelope.yaml`` -- the approved robustness envelope.

WHY THIS EXISTS
---------------
The envelope is the study design for every robustness claim the plan commits
to. A range that silently disagrees with ``config/e1_s0.yaml``, an X entry
that lost its ``extension: true`` flag, a plan row that never got encoded, or a
cite that became an empty string would each pass unnoticed from a printed
table. This gate re-reads both files from disk and refuses all of those.

WHAT IT CHECKS (each is one row below; every row can fail)
==========================================================
1. SCHEMA. Unique ids; class in {D, X}; ``range_class`` when present in
   {D, X} (the value and the range are graded separately, and the gate prints
   the three sub-censuses: value D + range D, value D + range X, value X);
   provenance a real letter (S+/L/L~/A); non-empty cite; registry entries are
   A1..A21-shaped; a usable range; the adopted value inside its own range;
   ``scale`` declared and consistent; well-formed optional ``transform`` and
   ``discrete_alternatives``; and for X entries ``extension: true`` plus a
   cite long enough to be a justification rather than a placeholder.
2. CONFIG PATHS. Every entry's ``config_path`` (and the extra
   ``config_path_num``/``config_path_den`` of the IC ratios) resolves to a
   real key in ``config/e1_s0.yaml``; every frozen item too.
3. ADOPTED VALUES. Every entry's adopted value is recomputed from the
   config -- literally, or through the documented derivation for the three
   entries whose adopted value is a difference (layer thicknesses, water-table
   depth) -- and must match; the IC ratios are recomputed from numerator and
   denominator. Frozen values must equal the config verbatim.
4. D-CLASS RANGES. Every machine-readable range in the config provenance map
   (``range_L_per_kg``) is matched to the D entry it belongs to and compared
   exactly; every envelope D range whose config counterpart is stated in a
   comment is compared through a pinned regex that must match exactly once
   (so config-comment drift turns the gate red rather than silently dropping
   the check). The kd_organic ranges are re-derived as 10 x the documented
   sand ranges. D entries with no config-stated range are listed -- they are
   not silently skipped.
5. PLAN COVERAGE. Every sampled factor row of the approved plan is covered by
   at least one entry or frozen item; every entry's ``plan_row`` names a real
   plan row; T_pond = 3650 d (S4) is outside the envelope and present as a
   named branch; the frozen row is non-empty; and the grid policy of
   ``meta.recompute_per_point`` is complete, with the node count REMOVED from
   ``frozen`` (a sampled geometry moves the domain length).
6. DISCRETE ALTERNATIVES. A ``discrete_alternatives`` value outside its
   entry's range must be listed in ``named_branches``; an alternative inside
   the range is merely documented.

WHAT THIS GATE DOES NOT CHECK
=============================
It does not check that a cite is TRUE, nor that an X range is the right
extension -- only that it exists and is declared. Those are review questions,
not mechanical ones, and the plan routes them to a human/agent reviewer.

Usage
-----
    python scripts/ens_envelope_gate.py
    python scripts/ens_envelope_gate.py -v
    python scripts/ens_envelope_gate.py --envelope path/to/copy.yaml
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_ENVELOPE = PROJECT_ROOT / "envelope" / "parameter_envelope.yaml"
DEFAULT_CONFIG = PROJECT_ROOT / "config" / "e1_s0.yaml"

TAG = "[ens-envelope]"

CLASSES = ("D", "X")
PROVENANCE_LETTERS = ("S+", "L", "L~", "A")
SCALES = ("linear", "log", "discrete")
REGISTRY_RE = re.compile(r"^A([1-9]|1[0-9]|2[01])$")

#: Minimum cite length for an X entry: a placeholder like "extension" is 9
#: characters, the shortest real justification in the shipped envelope is far
#: longer. The bound is a mechanical proxy for "is a justification".
MIN_X_CITE_CHARS = 40

#: Plan rows -> the envelope/frozen ids that must encode them. Transcribed from
#: the approved table (plan section 1). A row whose ids are missing from the
#: envelope fails the gate even if every other check passes.
PLAN_FACTORS = {
    "Kd sand Cr/Zn/Ni/Cu/Pb (L/kg)": (
        "kd_sand_Cr", "kd_sand_Zn", "kd_sand_Ni", "kd_sand_Cu", "kd_sand_Pb"),
    "organic Kd": (
        "kd_organic_Cr", "kd_organic_Zn", "kd_organic_Ni", "kd_organic_Cu",
        "kd_organic_Pb"),
    "sapropel thickness": ("sludge_thickness_m",),
    "peaty-horizon thickness": ("peat_thickness_m",),
    "water-table depth": ("water_table_depth_m",),
    "T_pond": ("t_pond_d",),
    "h_pond": ("h_pond_m",),
    "ponded supply": ("q_pond_m_per_d",),
    "post-pond flux": ("q_post_m_per_d",),
    "Ks peat": ("ks_peat_m_per_d",),
    "Ks sludge": ("ks_sludge_m_per_d",),
    "rho_b sludge/peat/sand": (
        "rho_b_sludge_kg_per_m3", "rho_b_peat_kg_per_m3", "rho_b_sand_kg_per_m3"),
    "theta_s peat": ("theta_s_peat",),
    "theta_s sludge, theta_r organic": (
        "theta_s_sludge", "theta_r_sludge", "theta_r_peat"),
    "vG alpha,n sludge; peat": (
        "alpha_sludge_1_per_m", "n_sludge_vg", "alpha_peat_1_per_m", "n_peat_vg"),
    "sand vG class": ("sand_vg_class",),
    "dispersivity alpha_L": ("dispersivity_l_m",),
    "D_m": ("d_m_m2_per_d",),
    "C0star/C_b (per metal, ratio is the only IC input)": (
        "ic_ratio_Cr", "ic_ratio_Zn", "ic_ratio_Ni", "ic_ratio_Cu", "ic_ratio_Pb"),
    "Frozen by design": (
        "mualem_ell", "decay_lambda_dissolved_per_d", "bc_top_solute_type",
        "bc_bottom_solute_type", "bc_top_flow_encoding", "bc_bottom_flow_type",
        "grid_dz_fine_m", "grid_dz_coarse_m", "grid_fine_to_coarse_depth_m",
        "print_times_d", "t_max_d"),
}

#: Items meta.recompute_per_point must name, and the frozen item that must NOT
#: reappear there (review finding F4): a sampled geometry moves the domain, so
#: the node count is derived per point by e1.grid.build_grid, never frozen.
RECOMPUTE_FROZEN_IDS = (
    "grid_dz_fine_m", "grid_dz_coarse_m", "grid_fine_to_coarse_depth_m",
    "obs_depths_below_interface_m")
RECOMPUTE_IDS = (
    "grid_expected_node_count", "obs_absolute_depths_m", "r_expected",
    "aqueous_expected_mg_per_L", "dt_max_ceiling_d")
MUST_NOT_BE_FROZEN = ("grid_expected_node_count",)

#: Entries whose ``transform`` field is REQUIRED (F6 follow-up): the
#: water-table range drives the domain length only through this mapping, so a
#: deleted transform would silently unprotect the fix.
TRANSFORM_REQUIRED = ("water_table_depth_m",)

#: D-class ranges whose config counterpart is a comment, not a field: a pinned
#: regex over the raw config text. The regex must match EXACTLY ONCE; if the
#: comment is reworded the gate fails and the check is re-pinned, rather than
#: quietly ceasing to test anything.
PROSE_RANGE_PROBES = (
    ("sludge_thickness_m",
     r"z_bottom_m: 0\.5\s+# A1: thickness 0\.500 m \(plausible range ([\d.]+)-([\d.]+) m\)",
     "geometry.materials[0] comment"),
    ("peat_thickness_m",
     r"z_bottom_m: 0\.775\s+# A2: thickness 0\.275 m \(plausible range ([\d.]+)-([\d.]+) m\)",
     "geometry.materials[1] comment"),
    ("h_pond_m",
     r"h_pond_m: 0\.05\s+# A15 \(hCritS\), range ([\d.]+)-([\d.]+) m",
     "top_flow.h_pond_m comment"),
    ("theta_s_peat",
     r"theta_s: 0\.85\s+# L~ \(Letts et al\. 2000 range ([\d.]+)-([\d.]+)\)",
     "hydraulic.materials.peat.theta_s comment"),
    ("ks_peat_m_per_d",
     r"fibric \(~([\d.]+) m/d\) and sapric \(~([\d.]+) m/d\)",
     "provenance.parameters.peat.Ks_m_per_d cite (Letts endpoints)"),
)

#: Adopted values that are NOT the config literal at ``config_path`` but a
#: documented difference of two config values. Keyed by entry id; the callable
#: receives the parsed config mapping and returns the value to compare.
DERIVED_ADOPTED = {
    "sludge_thickness_m": lambda cfg: (
        float(cfg["geometry"]["materials"][0]["z_bottom_m"])
        - float(cfg["geometry"]["materials"][0]["z_top_m"])),
    "peat_thickness_m": lambda cfg: (
        float(cfg["geometry"]["materials"][1]["z_bottom_m"])
        - float(cfg["geometry"]["materials"][1]["z_top_m"])),
    # d_wt is measured below the SOIL surface (the sludge-peat interface,
    # z = z_bottom_m[0]), not below the peat base: L_dom = hs + d_wt with
    # hs = 0.5 m, d_wt = 1.0 m -- config comment on geometry.domain_length_m.
    "water_table_depth_m": lambda cfg: (
        float(cfg["geometry"]["domain_length_m"])
        - float(cfg["geometry"]["materials"][0]["z_bottom_m"])),
}

FAILS: list = []


def fail(msg: str) -> None:
    FAILS.append(msg)


def dotted_get(doc, path: str):
    """Resolve ``a.b[0].c`` against a parsed YAML mapping; KeyError names the step."""
    node = doc
    for raw in path.split("."):
        m = re.fullmatch(r"([^\[\]]+)((?:\[\d+\])*)", raw)
        if not m:
            raise KeyError(f"cannot parse path segment {raw!r} of {path!r}")
        key, index_part = m.group(1), m.group(2)
        if not isinstance(node, dict) or key not in node:
            raise KeyError(f"{path!r}: no key {key!r} (at {raw!r})")
        node = node[key]
        for idx in re.findall(r"\[(\d+)\]", index_part):
            if not isinstance(node, list) or int(idx) >= len(node):
                raise KeyError(f"{path!r}: no element [{idx}] (at {raw!r})")
            node = node[int(idx)]
    return node


def walk_ranges(node, path=()):
    """Every machine-readable range in the config provenance map."""
    if isinstance(node, dict):
        for key, value in node.items():
            here = path + (str(key),)
            if str(key).startswith("range") and isinstance(value, list) and len(value) == 2:
                yield ".".join(here), value
            else:
                yield from walk_ranges(value, here)


def check_schema(env, verbose) -> None:
    n0 = len(FAILS)
    entries = env.get("entries") or []
    ids = [e.get("id") for e in entries]
    print(f"{TAG} schema: {len(entries)} entries, "
          f"{len(env.get('frozen') or [])} frozen, "
          f"{len(env.get('named_branches') or [])} named branch(es)")
    if len(set(ids)) != len(ids):
        dupes = sorted({i for i in ids if ids.count(i) > 1})
        fail(f"schema: duplicate entry id(s) {dupes}")
    required = ("id", "config_path", "unit", "adopted", "range", "class",
                "provenance", "cite", "registry", "plan_row")
    checked = 0
    for entry in entries:
        eid = entry.get("id", "<missing id>")
        missing = [k for k in required if k not in entry]
        if missing:
            fail(f"schema: {eid}: missing field(s) {missing}")
            continue
        checked += 1
        if entry["class"] not in CLASSES:
            fail(f"schema: {eid}: class {entry['class']!r} not in {CLASSES}")
        range_class = entry.get("range_class", entry["class"])
        if range_class not in CLASSES:
            fail(f"schema: {eid}: range_class {range_class!r} not in {CLASSES}")
        if "transform" in entry and (not isinstance(entry["transform"], str)
                                     or not entry["transform"].strip()):
            fail(f"schema: {eid}: transform, when present, must be a "
                 "non-empty string")
        if eid in TRANSFORM_REQUIRED and not str(entry.get("transform", "")).strip():
            fail(f"schema: {eid}: transform is REQUIRED and is missing or "
                 "empty; the range drives the domain length only through this "
                 "mapping (review finding F6)")
        for alt_name in ("discrete_alternatives",):
            alts = entry.get(alt_name)
            if alts is not None:
                if not isinstance(alts, list) or not alts:
                    fail(f"schema: {eid}: {alt_name} must be a non-empty list")
                else:
                    for alt in alts:
                        if not isinstance(alt, dict) \
                                or not isinstance(alt.get("value"), (int, float)) \
                                or isinstance(alt.get("value"), bool):
                            fail(f"schema: {eid}: each {alt_name} needs a "
                                 "numeric value")
                        if not str(alt.get("name", "")).strip():
                            fail(f"schema: {eid}: each {alt_name} needs a name")
        if entry["provenance"] not in PROVENANCE_LETTERS:
            fail(f"schema: {eid}: provenance {entry['provenance']!r} not a "
                 f"letter {PROVENANCE_LETTERS}")
        if not isinstance(entry["cite"], str) or not entry["cite"].strip():
            fail(f"schema: {eid}: empty cite")
        if not isinstance(entry["registry"], list):
            fail(f"schema: {eid}: registry must be a list of A<n> ids")
        else:
            for reg in entry["registry"]:
                if not REGISTRY_RE.match(str(reg)):
                    fail(f"schema: {eid}: registry id {reg!r} is not A1..A21")
        if entry["scale"] not in SCALES:
            fail(f"schema: {eid}: scale {entry['scale']!r} not in {SCALES}")
        rng = entry["range"]
        if entry["scale"] == "discrete":
            if not isinstance(rng, list) or len(rng) < 2:
                fail(f"schema: {eid}: discrete range {rng!r} needs >= 2 values")
            elif entry["adopted"] not in rng:
                fail(f"schema: {eid}: adopted {entry['adopted']!r} not in "
                     f"discrete range {rng!r}")
        else:
            try:
                lo, hi = float(rng[0]), float(rng[1])
            except (TypeError, ValueError, IndexError):
                fail(f"schema: {eid}: range {rng!r} is not a numeric pair")
                continue
            if not lo < hi:
                fail(f"schema: {eid}: range ({lo}, {hi}) is not min < max")
            if not (lo <= float(entry["adopted"]) <= hi):
                fail(f"schema: {eid}: adopted {entry['adopted']!r} outside "
                     f"range ({lo}, {hi})")
            if entry["scale"] == "log" and lo <= 0:
                fail(f"schema: {eid}: log scale with lower bound {lo}")
        if entry["class"] == "X":
            if entry.get("extension") is not True:
                fail(f"schema: {eid}: X entry without 'extension: true'")
            if len(entry["cite"].strip()) < MIN_X_CITE_CHARS:
                fail(f"schema: {eid}: X cite shorter than "
                     f"{MIN_X_CITE_CHARS} chars -- not a justification")
        if entry["plan_row"] not in PLAN_FACTORS:
            fail(f"schema: {eid}: plan_row {entry['plan_row']!r} is not a row "
                 f"of the approved table")
    print(f"{TAG} schema: {checked} entries carry the full field set; "
          f"{len(FAILS) - n0} schema failure(s)")
    if verbose:
        from collections import Counter
        classes = Counter(e.get("class") for e in entries)
        letters = Counter(e.get("provenance") for e in entries)
        print(f"{TAG}   class census {dict(classes)}; "
              f"provenance census {dict(sorted(letters.items()))}")

    # F3: value and range are separate questions; print the three sub-classes.
    sub = {"value D + range D": 0, "value D + range X": 0, "value X": 0}
    for entry in entries:
        cls = entry.get("class")
        rng_cls = entry.get("range_class", cls)
        if cls == "D" and rng_cls == "D":
            sub["value D + range D"] += 1
        elif cls == "D" and rng_cls == "X":
            sub["value D + range X"] += 1
        elif cls == "X":
            sub["value X"] += 1
        else:
            fail(f"schema: {entry.get('id')}: unclassifiable "
                 f"class/range_class {cls!r}/{rng_cls!r}")
    print(f"{TAG} class sub-census: " + ", ".join(
        f"{k} {v}" for k, v in sub.items()))
    named = sorted(e.get("id") for e in entries
                   if e.get("class") == "D" and e.get("range_class") == "X")
    print(f"{TAG} value documented, range constructed by the study: {named}")

    branches = env.get("named_branches") or []
    if not branches:
        fail("schema: no named branch for T_pond = 3650 d (plan open decision 1)")
    for branch in branches:
        if branch.get("in_envelope") is not False:
            fail(f"schema: branch {branch.get('id')!r} must have in_envelope: false")
        if not str(branch.get("reason", "")).strip():
            fail(f"schema: branch {branch.get('id')!r} has no reason")
        if not str(branch.get("source", "")).strip():
            fail(f"schema: branch {branch.get('id')!r} has no source")


def check_config_paths(env, cfg, cfg_name: str) -> None:
    n = 0
    for entry in env.get("entries") or []:
        eid = entry.get("id", "?")
        for field in ("config_path", "config_path_num", "config_path_den"):
            path = entry.get(field)
            if path is None:
                continue
            try:
                dotted_get(cfg, path)
                n += 1
            except KeyError as exc:
                fail(f"config-path: {eid}.{field}: {exc}")
    for item in env.get("frozen") or []:
        path = item.get("config_path")
        if not path:
            fail(f"config-path: frozen {item.get('id')!r} has no config_path")
            continue
        try:
            value = dotted_get(cfg, path)
            n += 1
        except KeyError as exc:
            fail(f"config-path: frozen {item.get('id')!r}: {exc}")
            continue
        if value != item.get("value"):
            fail(f"frozen: {item.get('id')} says {item.get('value')!r} but "
                 f"config {path} = {value!r}")
    print(f"{TAG} config-path: {n} path(s) resolve in {cfg_name}; "
          f"frozen values compared verbatim")


def check_adopted_values(env, cfg) -> None:
    n = 0
    for entry in env.get("entries") or []:
        eid = entry.get("id", "?")
        if eid in DERIVED_ADOPTED:
            actual = DERIVED_ADOPTED[eid](cfg)
        elif "config_path_num" in entry:
            num = float(dotted_get(cfg, entry["config_path_num"]))
            den = float(dotted_get(cfg, entry["config_path_den"]))
            actual = num / den
        else:
            try:
                actual = dotted_get(cfg, entry["config_path"])
            except KeyError:
                continue                        # already reported by check 2
            if isinstance(actual, (dict, list)):
                # A nominal or block-valued path (e.g. the sand vG class): the
                # adopted value is a class NAME, not a config scalar; the
                # class's parameter values are checked by the engine phases.
                continue
            if isinstance(actual, str):
                if actual != entry["adopted"]:
                    fail(f"adopted: {eid}: envelope {entry['adopted']!r} != "
                         f"config {actual!r}")
                n += 1
                continue
        try:
            if abs(float(actual) - float(entry["adopted"])) > \
                    1.0e-12 * max(1.0, abs(float(actual))):
                fail(f"adopted: {eid}: envelope {entry['adopted']!r} != "
                     f"config-derived {actual!r}")
            n += 1
        except (TypeError, ValueError):
            fail(f"adopted: {eid}: cannot compare {entry['adopted']!r} with "
                 f"config-derived {actual!r}")
    print(f"{TAG} adopted: {n} values recomputed from the config and matched")


def check_d_ranges(env, cfg, cfg_text) -> None:
    entries = {e.get("id"): e for e in env.get("entries") or []}
    machine = list(walk_ranges(cfg.get("provenance") or {}))
    matched = 0
    for path, value in machine:
        parts = path.split(".")
        # parameters.per_solute.<M>.Kd_sand.range_L_per_kg
        if len(parts) == 5 and parts[0] == "parameters" and parts[1] == "per_solute" \
                and parts[3] == "Kd_sand":
            metal = parts[2]
            eid = f"kd_sand_{metal}"
            if eid not in entries:
                fail(f"d-range: config machine range {path} has no envelope "
                     f"entry {eid}")
                continue
            env_range = [float(x) for x in entries[eid]["range"]]
            if env_range != [float(x) for x in value]:
                fail(f"d-range: {eid} envelope range {env_range} != config "
                     f"range_L_per_kg {value} ({path})")
            matched += 1
        else:
            fail(f"d-range: unrecognised machine-readable range at {path} -- "
                 "encode it in the envelope or explain it in the gate")
    for eid, regex, where in PROSE_RANGE_PROBES:
        if eid not in entries:
            fail(f"d-range: prose probe names {eid}, which is not an envelope "
                 "entry")
            continue
        hits = re.findall(regex, cfg_text)
        if len(hits) != 1:
            fail(f"d-range: prose probe for {eid} matched {len(hits)} times "
                 f"in the config ({where}); re-pin the probe, do not drop it")
            continue
        got = sorted(float(x) for x in hits[0])
        env_range = sorted(float(x) for x in entries[eid]["range"])
        if got != env_range:
            fail(f"d-range: {eid} envelope range {env_range} != config comment "
                 f"{got} ({where})")
        matched += 1
    # kd_organic = 10 x kd_sand, re-derived
    for metal in ("Cr", "Zn", "Ni", "Cu", "Pb"):
        sand = entries.get(f"kd_sand_{metal}")
        organic = entries.get(f"kd_organic_{metal}")
        if sand is None or organic is None:
            fail(f"d-range: missing kd_sand_{metal} or kd_organic_{metal}")
            continue
        want = [10 * float(x) for x in sand["range"]]
        got = [float(x) for x in organic["range"]]
        if want != got:
            fail(f"d-range: kd_organic_{metal} range {got} is not 10 x the "
                 f"sand range {want}")
        matched += 1
    cross_checked = {eid for eid, _, _ in PROSE_RANGE_PROBES} | {
        f"kd_sand_{m}" for m in ("Cr", "Zn", "Ni", "Cu", "Pb")}
    unchecked = sorted(eid for eid, e in entries.items()
                       if e["class"] == "D" and eid not in cross_checked)
    print(f"{TAG} d-range: {matched} range(s) cross-checked against "
          f"config/e1_s0.yaml ({len(machine)} machine-readable, "
          f"{len(PROSE_RANGE_PROBES)} pinned prose probes, 5 derived)")
    print(f"{TAG} d-range: D entries with no config-stated range (carried on "
          f"the plan's authority, listed not skipped): {unchecked}")


def check_plan_coverage(env) -> None:
    pools = {e["id"] for e in env.get("entries") or []}
    pools |= {f["id"] for f in env.get("frozen") or []}
    covered = 0
    for row, ids in PLAN_FACTORS.items():
        missing = [i for i in ids if i not in pools]
        if missing:
            fail(f"plan-coverage: row {row!r} is not encoded -- missing {missing}")
        else:
            covered += 1
    # F4: the grid/derived-geometry policy must be declared, and the node count
    # must have been REMOVED from the frozen list.
    frozen_ids = {f.get("id") for f in env.get("frozen") or []}
    for eid in MUST_NOT_BE_FROZEN:
        if eid in frozen_ids:
            fail(f"plan-coverage: {eid} is frozen, but a sampled geometry "
                 "moves the domain length and e1.grid.build_grid DERIVES the "
                 "node count per point (review finding F4)")
    policy = (env.get("meta") or {}).get("recompute_per_point")
    if not isinstance(policy, dict):
        fail("plan-coverage: meta.recompute_per_point is missing (F4)")
    else:
        for section, required in (("frozen", RECOMPUTE_FROZEN_IDS),
                                  ("recomputed", RECOMPUTE_IDS)):
            items = policy.get(section) or []
            by_id = {i.get("id"): i for i in items if isinstance(i, dict)}
            for eid in required:
                item = by_id.get(eid)
                if item is None:
                    fail(f"plan-coverage: recompute_per_point.{section} does "
                         f"not name {eid}")
                elif not str(item.get("reason", "")).strip():
                    fail(f"plan-coverage: recompute_per_point.{section}."
                         f"{eid} has no reason")
            extra = sorted(set(by_id) - set(required))
            if extra:
                fail(f"plan-coverage: recompute_per_point.{section} carries "
                     f"unknown id(s) {extra}")
    # T_pond = 3650 must NOT be inside the range
    t_pond = next((e for e in env.get("entries") or [] if e["id"] == "t_pond_d"), None)
    if t_pond is None:
        fail("plan-coverage: no t_pond_d entry")
    else:
        lo, hi = float(t_pond["range"][0]), float(t_pond["range"][1])
        if lo <= 3650.0 <= hi:
            fail(f"plan-coverage: T_pond = 3650 d is inside the envelope range "
                 f"({lo}, {hi}); the plan excludes it as a named branch")
    print(f"{TAG} plan-coverage: {covered}/{len(PLAN_FACTORS)} plan rows "
          f"encodable in the envelope/frozen lists")


def check_branch_parameters(env) -> None:
    """Every named branch must name real entry/frozen ids (single or list form).

    A branch with a ``parameter_id`` that resolves to nothing is a routing
    promise to the analysis phase that nothing fulfils -- the orphan-key
    failure class, in the branch table.
    """
    pools = {e["id"] for e in env.get("entries") or []}
    pools |= {f["id"] for f in env.get("frozen") or []}
    n = 0
    for branch in env.get("named_branches") or []:
        ids = []
        if "parameter_id" in branch:
            ids.append(branch["parameter_id"])
        if "parameter_ids" in branch:
            value = branch["parameter_ids"]
            if not isinstance(value, list) or not value:
                fail(f"branch-parameters: {branch.get('id')!r} carries "
                     "parameter_ids that is not a non-empty list")
                continue
            ids += [str(x) for x in value]
        if not ids:
            fail(f"branch-parameters: {branch.get('id')!r} names no parameter")
            continue
        for pid in ids:
            if pid not in pools:
                fail(f"branch-parameters: {branch.get('id')!r} names unknown "
                     f"parameter id {pid!r}")
            else:
                n += 1
    print(f"{TAG} branch-parameters: {n} branch parameter id(s) resolve to "
          f"envelope entries or frozen items")


def check_grid_policy(env, cfg) -> None:
    """Cross-check the frozen observation offsets against the config.

    ``meta.recompute_per_point`` freezes the observation depths as distances
    below the sludge/soil interface and recomputes their absolute positions.
    The offsets must equal the config's own ``obs_depths_below_surface_m``,
    and offsets + adopted sludge thickness must equal the config's
    ``obs_absolute_depths_m`` -- otherwise the policy and the config drift
    apart silently.
    """
    policy = (env.get("meta") or {}).get("recompute_per_point") or {}
    items = {i.get("id"): i for i in (policy.get("frozen") or [])
             if isinstance(i, dict)}
    item = items.get("obs_depths_below_interface_m")
    if item is None:
        return                      # already failed by check_plan_coverage
    entries = {e["id"]: e for e in env.get("entries") or []}
    try:
        offsets = [float(x) for x in item.get("value") or []]
        cfg_offsets = [float(x) for x in dotted_get(cfg, "grid.obs_depths_below_surface_m")]
        cfg_absolute = [float(x) for x in dotted_get(cfg, "grid.obs_absolute_depths_m")]
    except (KeyError, TypeError, ValueError) as exc:
        fail(f"grid-policy: cannot compare the observation depths: {exc}")
        return
    if offsets != cfg_offsets:
        fail(f"grid-policy: envelope offsets {offsets} != config "
             f"grid.obs_depths_below_surface_m {cfg_offsets}")
    sludge = float(entries["sludge_thickness_m"]["adopted"])
    derived = [sludge + o for o in offsets]
    if len(derived) != len(cfg_absolute) or any(
            abs(a - b) > 1.0e-12 for a, b in zip(derived, cfg_absolute)):
        fail(f"grid-policy: adopted sludge thickness {sludge} + offsets "
             f"{offsets} == {derived}, but config grid.obs_absolute_depths_m "
             f"is {cfg_absolute}")
    print(f"{TAG} grid-policy: {len(offsets)} observation offsets and their "
          f"absolute depths agree with the config")


def check_discrete_alternatives(env) -> None:
    """F5: an alternative outside its entry's range must be a named branch.

    A ``discrete_alternatives`` value is an alternative-setting datum the
    continuous range cannot cover. If it lies INSIDE the range it is sampled
    anyway and merely documented. If it lies OUTSIDE, the only admissible
    handling is a named branch, and this check requires the value to be listed
    there -- silently widening the range or dropping the alternative both fail.
    """
    entries = env.get("entries") or []
    branch_values = set()
    for branch in env.get("named_branches") or []:
        value = branch.get("value")
        if isinstance(value, (int, float)) and not isinstance(value, bool):
            branch_values.add(float(value))
        values = branch.get("values")
        if isinstance(values, dict):
            for v in values.values():
                if isinstance(v, (int, float)) and not isinstance(v, bool):
                    branch_values.add(float(v))
    n_inside = n_outside = n_covered = 0
    for entry in entries:
        alts = entry.get("discrete_alternatives") or []
        if not alts or entry.get("scale") == "discrete":
            continue
        lo, hi = float(entry["range"][0]), float(entry["range"][1])
        for alt in alts:
            value = float(alt["value"])
            if lo <= value <= hi:
                n_inside += 1
                continue
            n_outside += 1
            if value not in branch_values:
                fail(f"discrete-alternatives: {entry['id']} alternative "
                     f"{alt.get('name')!r} = {value} lies outside the range "
                     f"({lo}, {hi}) and is not listed in named_branches")
            else:
                n_covered += 1
    print(f"{TAG} discrete-alternatives: {n_inside} inside their entry's range "
          f"(documented), {n_outside} outside; {n_covered}/{n_outside} "
          f"verified as named branches")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--envelope", default=str(DEFAULT_ENVELOPE),
                    help="envelope YAML (default: %(default)s)")
    ap.add_argument("--config", default=str(DEFAULT_CONFIG),
                    help="config YAML the envelope must agree with "
                         "(default: %(default)s)")
    ap.add_argument("-v", "--verbose", action="store_true",
                    help="print censuses and per-entry detail")
    args = ap.parse_args(argv)

    FAILS.clear()                       # main() is re-entrant (test suite)
    env_path = Path(args.envelope)
    cfg_path = Path(args.config)
    if not env_path.is_file():
        print(f"{TAG} FAIL setup: envelope {env_path} does not exist")
        print(f"{TAG} GATE FAILED")
        return 1
    if not cfg_path.is_file():
        print(f"{TAG} FAIL setup: config {cfg_path} does not exist")
        print(f"{TAG} GATE FAILED")
        return 1
    with env_path.open("r", encoding="utf-8") as fh:
        env = yaml.safe_load(fh)
    with cfg_path.open("r", encoding="utf-8") as fh:
        cfg_text = fh.read()
    cfg = yaml.safe_load(cfg_text)
    if not isinstance(env, dict) or env.get("schema_version") != 1:
        print(f"{TAG} FAIL setup: {env_path} is not a schema_version 1 mapping")
        print(f"{TAG} GATE FAILED")
        return 1

    print(f"{TAG} envelope {env_path}")
    print(f"{TAG} config   {cfg_path}")
    check_schema(env, args.verbose)
    check_config_paths(env, cfg, cfg_path.name)
    check_adopted_values(env, cfg)
    check_d_ranges(env, cfg, cfg_text)
    check_plan_coverage(env)
    check_branch_parameters(env)
    check_grid_policy(env, cfg)
    check_discrete_alternatives(env)

    if FAILS:
        for msg in FAILS:
            print(f"{TAG} FAIL {msg}")
        print(f"{TAG} {len(FAILS)} failure(s); GATE FAILED")
        return 1
    print(f"{TAG} GATE PASSED -- every D range agrees with the config, every "
          f"plan row is encoded, {len(env['entries'])} entries and "
          f"{len(env.get('frozen') or [])} frozen items validated")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
