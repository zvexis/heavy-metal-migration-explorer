/* Heavy-metal migration parameter explorer -- application code.
 *
 * Plain browser JavaScript: no framework, no build step, no dependency. The
 * pure maths is deliberately free of DOM references and is exported for the
 * Node harness (tests/app_node_check.mjs), so the closed form can be checked
 * against the archived values without a browser.
 *
 * THE HONESTY RULES THIS FILE IMPLEMENTS (enforced by code, re-checked by the
 * harness, and re-audited in the page footer on every render):
 *
 *  1. every numeric display is a .num element inside a section carrying
 *     data-layer, and every such section carries a .layer-badge; auditBadges()
 *     counts them and the footer reports the result;
 *  2. a concentration below its run's own mass-balance floor is NEVER printed
 *     as a magnitude: fmtPct() is the only reader of a record's percentage,
 *     and it returns the floor text instead;
 *  3. the two LAND 20-2005 editions are separate named rows, never pooled;
 *  4. the standing banner cannot be dismissed: it has no control, and nothing
 *     here removes or hides it.
 *
 * SM_CONTRACT = {"envelope_entry": ["adopted", "range", "scale", "class", "provenance", "cite", "unit", "registry", "config_path"], "record_identity": ["run_id", "tier", "config_sha256", "workspace", "t_max_d", "t_pond_d"], "record_metal": ["pct_of_background", "floor_pct", "pct_resolved", "regime"], "record_top": ["identity", "factors", "flow", "metals", "masks", "checks", "output_hashes"], "record_factor_extra": ["sand_vg_class", "print_times_d", "solute_ic_mode"], "screen": ["band", "baseline", "boundary", "w_supply_m_range", "metals", "joint_Cr_Pb", "archive_delivered_check", "sampler", "s2_scenario_check"], "ensemble": ["records", "groups", "n_records", "run_dates", "anchor_dirs", "geometry", "tiers"], "heldout": ["records", "groups", "n_records", "run_dates", "tiers", "warning", "label"], "direction_metal": ["f_s", "sigma_f_s", "f_b", "sigma_f_b", "cov_f_s_f_b", "crossing_ratio", "crossing_sigma", "crossing_1sigma", "crossing_verdict", "envelope_ratio_range", "n_sub_floor_controls", "editions", "validation", "sub_floor_note", "uncertainty_convention", "target_pct", "reference_ratio"], "grids": ["planes", "band_m", "mode", "draft", "exact_coverage_claim", "slice_rule", "adopted_geometry", "shared_edge", "acceptance", "label"], "grid_plane": ["id", "axes", "axis_values", "axis_units", "n_lattice_points", "n_points_resolved", "n_points_pending", "n_contradictions", "n_contradicted_points", "regimes", "points"], "grid_point": ["point_id", "status", "ix", "iy", "coordinates", "run_id", "run_tier", "config_sha256", "duplicate_of", "resolved", "metals"], "grid_cell": ["pct_of_background", "floor_pct", "pct_resolved", "regime", "regime_letter", "certificate", "margin_m", "contradiction"]}
 */

(function (root, factory) {
  'use strict';
  var api = factory();
  if (typeof module === 'object' && module.exports) {
    module.exports = api;                       /* node harness */
  } else {
    root.SM = api;                              /* browser */
  }
})(typeof globalThis !== 'undefined' ? globalThis : this, function () {
  'use strict';

  /* ------------------------------------------------------------------ *
   * Constants
   * ------------------------------------------------------------------ */

  /** Display order, the order of config/e1_s0.yaml. */
  const METALS = ['Cr', 'Zn', 'Ni', 'Cu', 'Pb'];

  /** The study's classification edges [% of the horizon's own background].
   *  STRIPPED (below the run's own floor) / DEPLETED (< 80) /
   *  NEAR_BACKGROUND (80-120) / ENRICHED (> 120): the plan's claim criteria. */
  const REGIME_EDGES = { depleted_below: 80, enriched_above: 120 };

  const DATA_DIR = '../data/';
  const PAYLOAD_PATHS = {
    envelope: DATA_DIR + 'envelope.json',
    screen: DATA_DIR + 'screen.json',
    direction: DATA_DIR + 'direction.json',
    ensemble: DATA_DIR + 'ensemble.json.gz',
    heldout: DATA_DIR + 'heldout.json.gz',
    grids: DATA_DIR + 'grids.json.gz',
    offline: DATA_DIR + 'offline.js'
  };
  const ANCHOR_DIR = '../runs/anchors/';
  const REPORT_PATH = '../runs/ENS_robustness_20261002.md';

  /** k of the nearest-neighbour bracket. */
  const K_NEIGHBOURS = 8;

  /** THE MEASURED CONTAINMENT OF THE L2 BRACKET, displayed beside it.
   *  These three counts are not asserted here: the Node harness
   *  (tests/app_node_check.mjs) measures them on every run through THIS
   *  file's own nearest()/bracket() over the shipped held-out payload and
   *  fails when they disagree with the constants below. The prose that
   *  renders them is containmentText(). The layer is a NAVIGATION AID: the
   *  study's dense grids (L2b) replace it on their two slices, and no claim
   *  rests on the bracket. */
  const CONTAINMENT = { inside: 120, scoreable: 144, sub_floor: 16 };

  /** The plane order the L2b layer offers (any other shipped plane is
   *  appended, so a new grid appears without an app change). */
  const GRID_PLANE_ORDER = ['GRID_S', 'GRID_C'];
  const GRID_PLANE_TITLE = { GRID_S: 'supply plane (T_pond x q_pond)',
                             GRID_C: 'chromium plane (kd_organic_Cr x T_pond)' };

  /** The lattice view's regime colours: the four measured regimes, with the
   *  same anchors the figures use (DEPLETED and ENRICHED are the house
   *  diverging map's two sides, STRIPPED is the established sub-floor grey).
   *  A sub-floor cell is never coloured like a measured magnitude. */
  const REGIME_COLOUR = { DEPLETED: '#0072b2', NEAR_BACKGROUND: '#999999',
                         ENRICHED: '#d55e00', STRIPPED: '#666666' };
  const REGIME_LETTER_NAME = { S: 'STRIPPED', D: 'DEPLETED',
                               N: 'NEAR_BACKGROUND', E: 'ENRICHED' };

  /** The two print thresholds, restated for the L2b lattice captions. */
  const REGIME_EDGE_TEXT = 'DEPLETED < 80 %, NEAR_BACKGROUND 80-120 %, '
    + 'ENRICHED > 120 % of the horizon\'s own background; S = below the '
    + 'run\'s own floor (a bound, never a magnitude)';

  /** The controls, in the order they are shown. Anything in the envelope but
   *  not listed here is appended under "Other entries". */
  const GROUPS = [
    ['Geometry', ['sludge_thickness_m', 'peat_thickness_m']],
    ['Water retention and density', ['theta_s_sludge', 'theta_s_peat',
      'theta_r_sludge', 'theta_r_peat', 'rho_b_sludge_kg_per_m3',
      'rho_b_peat_kg_per_m3', 'rho_b_sand_kg_per_m3', 'sand_vg_class',
      'alpha_sludge_1_per_m', 'n_sludge_vg', 'alpha_peat_1_per_m',
      'n_peat_vg']],
    ['Supply and boundaries', ['q_pond_m_per_d', 'q_post_m_per_d', 't_pond_d',
      'h_pond_m', 'ks_sludge_m_per_d', 'ks_peat_m_per_d',
      'water_table_depth_m', 'dispersivity_l_m', 'd_m_m2_per_d']],
    ['Sorption', ['kd_organic_Cr', 'kd_organic_Zn', 'kd_organic_Ni',
      'kd_organic_Cu', 'kd_organic_Pb', 'kd_sand_Cr', 'kd_sand_Zn',
      'kd_sand_Ni', 'kd_sand_Cu', 'kd_sand_Pb']],
    ['Initial condition (C0*/C_b)', ['ic_ratio_Cr', 'ic_ratio_Zn',
      'ic_ratio_Ni', 'ic_ratio_Cu', 'ic_ratio_Pb']]
  ];

  /* ------------------------------------------------------------------ *
   * Small helpers
   * ------------------------------------------------------------------ */

  function has(o, k) { return Object.prototype.hasOwnProperty.call(o, k); }

  function pick(values, id) {
    const v = values[id];
    if (typeof v !== 'number' || !isFinite(v)) {
      throw new Error('missing numeric entry: ' + id);
    }
    return v;
  }

  /** Significant-digit formatting; no thousands separators, no locale. */
  function fmt(x, sig) {
    if (typeof x !== 'number' || !isFinite(x)) return String(x);
    if (x === 0) return '0';
    const a = Math.abs(x);
    if (a >= 1e7 || a < 1e-4) return x.toExponential(2);
    let s = x.toPrecision(sig || 4);
    if (s.indexOf('.') >= 0) s = s.replace(/0+$/, '').replace(/\.$/, '');
    return s;
  }

  function pct(x) { return fmt(x, 4) + ' %'; }

  function clamp(x, lo, hi) { return x < lo ? lo : (x > hi ? hi : x); }

  function insideRange(entry, v) {
    return typeof v === 'number' && v >= entry.range[0] && v <= entry.range[1];
  }

  /* ------------------------------------------------------------------ *
   * The L1 closed form (pure)
   * ------------------------------------------------------------------ */

  /** A = sum L_j theta_s,j over sludge + peat; C = sum L_j rho_b,j / 1000. */
  function layerSums(values) {
    const layers = [
      { layer: 'sludge', L: 'sludge_thickness_m', theta: 'theta_s_sludge',
        rho: 'rho_b_sludge_kg_per_m3' },
      { layer: 'peat', L: 'peat_thickness_m', theta: 'theta_s_peat',
        rho: 'rho_b_peat_kg_per_m3' }
    ];
    let A = 0, C = 0;
    const parts = layers.map(function (p) {
      const L = pick(values, p.L), theta = pick(values, p.theta),
        rho = pick(values, p.rho);
      const a = L * theta, c = L * rho / 1000;
      A += a; C += c;
      return { layer: p.layer, L: L, theta: theta, rho: rho, a: a, c: c };
    });
    return { A: A, C: C, parts: parts };
  }

  /** W_supply [m] = q_pond*T_pond + q_post*(horizon - T_pond). */
  function wSupply(values, horizon) {
    return pick(values, 'q_pond_m_per_d') * pick(values, 't_pond_d')
      + pick(values, 'q_post_m_per_d')
      * (horizon - pick(values, 't_pond_d'));
  }

  /** W_adv [m] = A + C * Kd_organic. */
  function wAdv(values, metal) {
    const s = layerSums(values);
    return s.A + s.C * pick(values, 'kd_organic_' + metal);
  }

  /** The certificate at the given band. */
  function certificate(values, metal, band, horizon) {
    const s = layerSums(values);
    const kd = pick(values, 'kd_organic_' + metal);
    const wadv = s.A + s.C * kd;
    const ws = wSupply(values, horizon);
    const margin = wadv - ws - band;
    return { A: s.A, C: s.C, kd: kd, wAdv: wadv, wSupply: ws, band: band,
             margin: margin, ok: margin > 0 };
  }

  /** The boundary in the (W_supply, Kd) plane: Kd*(W) = (W + B - A) / C.
   *  Exact inverse of W_adv = A + C*Kd > W + B. */
  function boundaryKd(w, A, C, band) { return (w + band - A) / C; }

  /** Unit-cube coordinate of a value on its envelope axis. */
  function unitCoord(entry, v) {
    const lo = entry.range[0], hi = entry.range[1];
    if (entry.scale === 'log') {
      return (Math.log(v) - Math.log(lo)) / (Math.log(hi) - Math.log(lo));
    }
    return (v - lo) / (hi - lo);
  }

  /** The numeric (non-nominal) envelope entry ids. */
  function numericAxes(envelope) {
    return Object.keys(envelope.entries).filter(function (id) {
      return envelope.entries[id].scale !== 'discrete';
    }).sort();
  }

  /** Distance from the user's vector to one record, per-axis detail included.
   *  Euclidean over the numeric axes in unit-cube coordinates. */
  function recordDistance(values, record, envelope, axes) {
    const rows = [];
    let sum = 0;
    (axes || numericAxes(envelope)).forEach(function (id) {
      const entry = envelope.entries[id];
      const mine = values[id], its = record.factors[id];
      if (typeof mine !== 'number' || typeof its !== 'number') return;
      const du = unitCoord(entry, mine) - unitCoord(entry, its);
      sum += du * du;
      rows.push({ id: id, unit: entry.unit, mine: mine, its: its,
                  du: du, sq: du * du, outside: !insideRange(entry, its),
                  scale: entry.scale });
    });
    rows.sort(function (a, b) { return b.sq - a.sq; });
    rows.forEach(function (r) { r.share = sum > 0 ? r.sq / sum : 0; });
    return { distance: Math.sqrt(sum), rms: Math.sqrt(sum / rows.length),
             rows: rows,
             outside: rows.filter(function (r) { return r.outside; }) };
  }

  /** THE ONLY reader of a record's day-182 percentage.
   *  Below the run's own mass-balance floor the value is NOT a measurement:
   *  the floor is returned in its place, never the number. */
  function fmtPct(record, metal) {
    const m = record.metals[metal];
    const resolved = m.pct_resolved === true && m.regime !== 'STRIPPED';
    if (!resolved) {
      return { resolved: false,
               text: 'below floor (' + fmt(m.floor_pct, 3) + ' %)',
               floor: m.floor_pct, regime: 'STRIPPED' };
    }
    return { resolved: true, value: m.pct_of_background,
             text: pct(m.pct_of_background), floor: m.floor_pct,
             regime: m.regime };
  }

  /** The k records nearest to the user's vector. */
  function nearest(values, records, envelope, k) {
    const axes = numericAxes(envelope);
    const list = Object.keys(records).map(function (id) {
      const d = recordDistance(values, records[id], envelope, axes);
      return { id: id, record: records[id], distance: d.distance,
               rms: d.rms, detail: d };
    });
    list.sort(function (a, b) { return a.distance - b.distance; });
    return list.slice(0, k || K_NEIGHBOURS);
  }

  /** The min-max bracket of measured day-182 percentages over the neighbours. */
  function bracket(neighbours, metal) {
    const resolved = [], sub = [];
    neighbours.forEach(function (nb) {
      const p = fmtPct(nb.record, metal);
      if (p.resolved) {
        resolved.push({ id: nb.id, value: p.value, distance: nb.distance,
                        regime: p.regime, floor: p.floor });
      } else {
        sub.push({ id: nb.id, floor: p.floor, distance: nb.distance });
      }
    });
    let min = null, max = null;
    resolved.forEach(function (r) {
      if (min === null || r.value < min.value) min = r;
      if (max === null || r.value > max.value) max = r;
    });
    let maxFloor = null;
    sub.forEach(function (s) {
      if (maxFloor === null || s.floor > maxFloor) maxFloor = s.floor;
    });
    return { resolved: resolved, sub: sub, min: min, max: max,
             maxFloor: maxFloor, n: neighbours.length };
  }

  /** P(R) = f_s R + f_b and its 1-sigma (the covariance term included). */
  function icPredict(block, R) {
    const p = block.f_s * R + block.f_b;
    const v = R * R * block.sigma_f_s * block.sigma_f_s
      + block.sigma_f_b * block.sigma_f_b
      + 2 * R * block.cov_f_s_f_b;
    return { p: p, sigma: v > 0 ? Math.sqrt(v) : 0 };
  }

  /* ------------------------------------------------------------------ *
   * L2b: the dense grids (pure)
   *
   * The grids are EXACT ON THE SLICE: every lattice point is a real run, so
   * the layer never interpolates -- it SNAPS the user's value to the nearest
   * lattice value and then shows that lattice point's own run. Snapping is
   * nearest in the ENVELOPE's unit-cube coordinate on that axis (the same
   * ln(v/lo)/ln(hi/lo) mapping the L2 distance uses), which is the only
   * metric here with a stated scale: the axes span decades and kilometres of
   * range, so "nearest by raw value" would be an unstated choice of units.
   * ------------------------------------------------------------------ */

  /** The shipped planes, in the display order (a new plane is appended). */
  function gridPlanes(grids) {
    const ids = Object.keys(grids.planes || {});
    const ordered = GRID_PLANE_ORDER.filter(function (id) {
      return ids.indexOf(id) >= 0;
    }).concat(ids.filter(function (id) {
      return GRID_PLANE_ORDER.indexOf(id) < 0;
    }).sort());
    return ordered.map(function (id) { return grids.planes[id]; });
  }

  function gridPlaneTitle(plane) {
    return GRID_PLANE_TITLE[plane.id] || plane.id;
  }

  /** The lattice point at (ix, iy), or null. The payload is the full
   *  Cartesian product, so (ix, iy) is a complete key. */
  function gridPointAt(plane, ix, iy) {
    for (let i = 0; i < plane.points.length; i += 1) {
      const p = plane.points[i];
      if (p.ix === ix && p.iy === iy) return p;
    }
    return null;
  }

  /** Nearest lattice index on one axis, by unit-cube distance; ties go to the
   *  lower index. Returns {index, snap, value, du, outside}. */
  function gridSnapAxis(plane, axis, value, envelope) {
    const entry = envelope.entries[axis];
    let values = (axis === plane.axes.x) ? plane.axis_values.x
      : plane.axis_values.y;
    let best = null;
    values.forEach(function (v, i) {
      const du = Math.abs(unitCoord(entry, value) - unitCoord(entry, v));
      if (best === null || du < best.du - 1e-15) {
        best = { index: i, snap: v, du: du };
      }
    });
    best.value = value;
    best.axis = axis;
    best.unit = (plane.axis_units && plane.axis_units[
      axis === plane.axes.x ? 'x' : 'y']) || entry.unit || '';
    best.outside = !insideRange(entry, value);
    return best;
  }

  /** The lattice point the user's current values snap to on one plane.
   *  Returns {plane, x, y, point, key} where key is "ix,iy". */
  function gridSnap(plane, values, envelope) {
    const x = gridSnapAxis(plane, plane.axes.x, values[plane.axes.x], envelope);
    const y = gridSnapAxis(plane, plane.axes.y, values[plane.axes.y], envelope);
    return { plane: plane, x: x, y: y, key: x.index + ',' + y.index,
             point: gridPointAt(plane, x.index, y.index) };
  }

  /** The containment line, beside the bracket: every count is a .num element
   *  (the footer audit counts it) and every count comes from CONTAINMENT,
   *  which the harness measures and re-checks on every run. */
  function containmentLine() {
    return h('p', { class: 'look' }, [
      document.createTextNode('Containment, measured: the tool\'s harness '
        + 'measures '),
      num(String(CONTAINMENT.inside)),
      document.createTextNode(' of '),
      num(String(CONTAINMENT.scoreable)),
      document.createTextNode(' scoreable held-out cells inside the bracket; '),
      num(String(CONTAINMENT.sub_floor)),
      document.createTextNode(' cells are sub-floor. The 32 held-out runs were '
        + 'never used to build the bracket.')
    ]);
  }

  /** Direction of a predicted percentage against the background line.
   *  Convention, stated in the table header: p +/- 2 sigma vs the edges. */
  function direction(p, sigma, edges) {
    const e = edges || REGIME_EDGES;
    if (p - 2 * sigma >= e.depleted_below) return 'above_background';
    if (p + 2 * sigma <= e.enriched_above) return 'below_background';
    return 'unresolved';
  }

  /* ------------------------------------------------------------------ *
   * Data loading
   * ------------------------------------------------------------------ */

  function fetchJson(url) {
    return fetch(url, { cache: 'no-store' }).then(function (r) {
      if (!r.ok) throw new Error(url + ': HTTP ' + r.status);
      return r.json();
    });
  }

  function fetchGzJson(url) {
    return fetch(url, { cache: 'no-store' }).then(function (r) {
      if (!r.ok) throw new Error(url + ': HTTP ' + r.status);
      if (typeof DecompressionStream !== 'function') {
        throw new Error('DecompressionStream is unavailable in this browser');
      }
      return new Response(r.body.pipeThrough(new DecompressionStream('gzip')))
        .json();
    });
  }

  function injectScript(src) {
    return new Promise(function (resolve, reject) {
      const s = document.createElement('script');
      s.src = src;
      s.onload = function () { resolve(); };
      s.onerror = function () { reject(new Error('cannot load ' + src)); };
      document.head.appendChild(s);
    });
  }

  /** The load mode, derived from the PAGE'S OWN protocol and the recorded
   *  errors -- never assumed. 'file' is claimed only on a file:// page; a
   *  served page whose small payloads failed (a 404, a decode error) is
   *  'served-fallback' and must not be explained with the file:// refusal
   *  text. Pure, so the harness can check the mapping directly. */
  function loadMode(protocol, errors) {
    if (protocol === 'file:') return 'file';
    return (errors && errors.small) ? 'served-fallback' : 'http';
  }

  /** Load every payload. The three exact-layer payloads fall back to
   *  data/offline.js when the browser refuses file reads (file:// pages) OR
   *  when a served copy's .json files fail; the three gzip payloads have no
   *  fallback (they are not duplicated) and their absence is reported where
   *  they are used, with the recorded error. */
  function loadAll(globalObj, protocol) {
    const out = { mode: 'http', errors: {}, fallback: false };
    return fetchJson(PAYLOAD_PATHS.envelope).then(function (envelope) {
      out.envelope = envelope;
      return fetchJson(PAYLOAD_PATHS.screen);
    }).then(function (screen) {
      out.screen = screen;
      return fetchJson(PAYLOAD_PATHS.direction);
    }).then(function (direction) {
      out.direction = direction;
    }).catch(function (err) {
      out.errors.small = String((err && err.message) || err);
      out.mode = loadMode(protocol, out.errors);
      return injectScript(PAYLOAD_PATHS.offline).then(function () {
        const off = globalObj.SM_OFFLINE;
        if (!off) throw new Error('offline fallback loaded but empty');
        out.envelope = off.envelope;
        out.screen = off.screen;
        out.direction = off.direction;
        out.fallback = true;
      });
    }).then(function () {
      return fetchGzJson(PAYLOAD_PATHS.ensemble).then(function (ens) {
        out.ensemble = ens;
      }).catch(function (err) {
        out.errors.ensemble = String((err && err.message) || err);
      });
    }).then(function () {
      return fetchGzJson(PAYLOAD_PATHS.heldout).then(function (held) {
        out.heldout = held;
      }).catch(function (err) {
        out.errors.heldout = String((err && err.message) || err);
      });
    }).then(function () {
      return fetchGzJson(PAYLOAD_PATHS.grids).then(function (grids) {
        out.grids = grids;
      }).catch(function (err) {
        out.errors.grids = String((err && err.message) || err);
      });
    }).then(function () {
      out.mode = loadMode(protocol, out.errors);
      return out;
    });
  }

  /* ------------------------------------------------------------------ *
   * DOM helpers (browser only)
   * ------------------------------------------------------------------ */

  const browser = typeof document !== 'undefined';

  function h(tag, attrs, children) {
    const el = document.createElement(tag);
    if (attrs) {
      Object.keys(attrs).forEach(function (k) {
        if (k === 'text') el.textContent = attrs[k];
        else if (k === 'class') el.className = attrs[k];
        else if (k.indexOf('on') === 0 && typeof attrs[k] === 'function') {
          el.addEventListener(k.slice(2), attrs[k]);
        } else if (attrs[k] !== null && attrs[k] !== undefined) {
          el.setAttribute(k, attrs[k]);
        }
      });
    }
    (children || []).forEach(function (c) {
      if (c === null || c === undefined || c === false) return;
      el.appendChild(typeof c === 'string' ? document.createTextNode(c) : c);
    });
    return el;
  }

  /** A number element: class "num", so the footer audit can count them. */
  function num(text, title) {
    return h('span', { class: 'num', title: title || null, text: text });
  }

  function provBadge(entry) {
    const letter = entry.provenance;
    const cls = letter === 'S+' ? 'prov-Sp' : (letter === 'L' ? 'prov-L'
      : (letter === 'L~' ? 'prov-Lt' : 'prov-A'));
    return h('span', { class: 'prov ' + cls, title: entry.cite,
                       text: letter === 'L~' ? 'L~' : letter });
  }

  function clsBadge(entry) {
    return h('span', {
      class: 'cls',
      title: entry.class === 'D' ? 'documented in the study'
        : 'extended range chosen by the authors, not measured',
      text: entry.class === 'D' ? 'D documented' : 'X extension'
    });
  }

  /* ------------------------------------------------------------------ *
   * Application state
   * ------------------------------------------------------------------ */

  const state = {
    data: null,       /* the loaded payloads */
    values: {},       /* entry id -> value */
    horizon: 3650,
    neighbours: null,
    plane: null,      /* the L2b plane the user picked (grid id) */
    rows: {},         /* entry id -> control-row synchroniser */
    audit: null
  };

  function adoptedValues(envelope) {
    const v = {};
    Object.keys(envelope.entries).forEach(function (id) {
      v[id] = envelope.entries[id].adopted;
    });
    return v;
  }

  function modifiedIds() {
    return Object.keys(state.values).filter(function (id) {
      return state.values[id] !== state.data.envelope.entries[id].adopted;
    }).sort();
  }

  function currentPoint() {
    const values = {};
    modifiedIds().forEach(function (id) { values[id] = state.values[id]; });
    return { point_id: 'explorer_point', values: values };
  }

  /* ------------------------------------------------------------------ *
   * Section 1: the controls
   * ------------------------------------------------------------------ */

  function renderControls() {
    const envelope = state.data.envelope;
    const host = document.getElementById('control-groups');
    host.innerHTML = '';
    state.rows = {};
    const known = {};
    const groups = GROUPS.map(function (g) { return [g[0], g[1].slice()]; });
    groups.forEach(function (g) {
      g[1].forEach(function (id) { known[id] = true; });
    });
    const rest = Object.keys(envelope.entries).filter(function (id) {
      return !known[id];
    }).sort();
    if (rest.length) groups.push(['Other entries', rest]);

    groups.forEach(function (g) {
      const fieldset = h('fieldset', { class: 'group' },
        [h('legend', { text: g[0] })]);
      g[1].forEach(function (id) {
        if (!has(envelope.entries, id)) return;
        fieldset.appendChild(controlRow(id, envelope.entries[id]));
      });
      host.appendChild(fieldset);
    });

    document.getElementById('entries-note').innerHTML = '';
    const note = document.getElementById('entries-note');
    note.appendChild(document.createTextNode('The envelope has '));
    note.appendChild(num(String(Object.keys(envelope.entries).length)));
    note.appendChild(document.createTextNode(' entries, of which '));
    note.appendChild(num(String(numericAxes(envelope).length)));
    note.appendChild(document.createTextNode(' are sampled numerically'));
    [['S+', 'site datum'], ['L', 'published'], ['L~', 'inside a published range'],
     ['A', 'adopted assumption, no source']].forEach(function (p) {
      note.appendChild(document.createTextNode('; ' + p[0] + ' '));
      note.appendChild(num(String(countLetters(envelope, p[0])), p[1]));
    });
    note.appendChild(document.createTextNode('.'));
    renderFrozen(envelope);
    renderBranches(envelope);
  }

  function countLetters(envelope, letter) {
    return Object.keys(envelope.entries).filter(function (id) {
      return envelope.entries[id].provenance === letter;
    }).length;
  }

  function sliderPos(entry, v) {
    if (entry.scale === 'log') {
      return 1000 * (Math.log(v) - Math.log(entry.range[0]))
        / (Math.log(entry.range[1]) - Math.log(entry.range[0]));
    }
    return 1000 * (v - entry.range[0]) / (entry.range[1] - entry.range[0]);
  }

  function fromSlider(entry, u) {
    const t = clamp(u / 1000, 0, 1);
    if (entry.scale === 'log') {
      return entry.range[0]
        * Math.exp(t * Math.log(entry.range[1] / entry.range[0]));
    }
    return entry.range[0] + t * (entry.range[1] - entry.range[0]);
  }

  function controlRow(id, entry) {
    const isLog = entry.scale === 'log';
    const isDiscrete = entry.scale === 'discrete';
    const range = entry.range;
    const row = h('div', { class: 'ctl', 'data-entry': id });

    const yours = h('span', { class: 'value-adopted' });
    const input = isDiscrete
      ? h('select', { 'aria-label': id }, range.map(function (alt) {
          return h('option', { value: alt, text: alt });
        }))
      : h('input', { type: 'number', step: 'any', 'aria-label': id });
    const slider = isDiscrete ? null
      : h('input', { type: 'range', min: '0', max: '1000', 'aria-label': id });

    function sync() {
      const v = state.values[id];
      if (isDiscrete) input.value = String(v);
      else input.value = fmt(v, 12);
      if (slider) slider.value = String(sliderPos(entry, v));
      yours.innerHTML = '';
      yours.appendChild(document.createTextNode('yours '));
      yours.appendChild(num(isDiscrete ? String(v) : fmt(v, 6)));
      row.className = 'ctl' + (v === entry.adopted ? '' : ' modified');
    }

    function onValue(v) {
      state.values[id] = v;
      sync();
      render();
    }

    if (slider) {
      slider.addEventListener('input', function () {
        onValue(fromSlider(entry, Number(slider.value)));
      });
    }
    input.addEventListener('change', function () {
      if (isDiscrete) { onValue(input.value); return; }
      let v = Number(input.value);
      if (!isFinite(v)) { sync(); return; }
      v = clamp(v, range[0], range[1]);
      onValue(v);
    });
    state.rows[id] = sync;

    row.appendChild(h('div', {}, [
      h('div', { class: 'row1' }, [
        h('span', { class: 'name', text: id }), provBadge(entry),
        clsBadge(entry)
      ]),
      h('div', { class: 'meta' }, [
        document.createTextNode('range '),
        num(isDiscrete ? range.join(' | ')
          : (isLog ? 'log ' : '') + fmt(range[0], 6) + ' – '
            + fmt(range[1], 6) + ' ' + entry.unit),
        document.createTextNode('  ·  adopted '),
        num(isDiscrete ? String(entry.adopted) : fmt(entry.adopted, 8))
      ])
    ]));
    row.appendChild(h('div', {}, slider ? [slider, input] : [input]));
    row.appendChild(h('div', { class: 'row1' }, [
      yours,
      h('button', { class: 'reset', type: 'button', text: 'reset',
        onclick: function () {
          state.values[id] = entry.adopted;
          sync();
          render();
        } })
    ]));
    row.appendChild(h('details', {}, [
      h('summary', { text: 'cite: ' + (entry.registry && entry.registry.length
        ? entry.registry.join(', ') : 'no registry id')
        + (entry.config_path ? '  ·  ' + entry.config_path : '') }),
      h('div', { class: 'cite', text: String(entry.cite || '').trim() }),
      h('div', { class: 'cite', text: 'class: ' + (entry.class === 'D'
        ? 'D (documented in the study)'
        : 'X (extended range chosen by the authors, not measured)')
        + '  ·  provenance: ' + entry.provenance
        + '  ·  scale: ' + entry.scale }),
      (entry.discrete_alternatives || []).length
        ? h('div', { class: 'cite' }, [
            document.createTextNode('named alternatives (not sampled; the '
              + 'cite above promises them): '),
            h('span', { class: 'mono' }, [num(String(
              (entry.discrete_alternatives || []).length))]),
            document.createTextNode(' — '),
            h('span', { class: 'mono', text: entry.discrete_alternatives.map(
              function (alt) {
                return alt.name + ' = ' + fmt(alt.value, 6);
              }).join('; ') })
          ])
        : null
    ]));
    sync();
    return row;
  }

  function renderFrozen(envelope) {
    const host = document.getElementById('frozen-list');
    host.innerHTML = '';
    envelope.frozen.forEach(function (f) {
      host.appendChild(h('li', {}, [
        h('code', { text: f.id }), document.createTextNode(' = '),
        num(String(f.value)),
        h('span', { class: 'cite',
                    text: ' — ' + String(f.why || '').trim() })
      ]));
    });
  }

  function renderBranches(envelope) {
    const host = document.getElementById('branch-list');
    host.innerHTML = '';
    (envelope.named_branches || []).forEach(function (b) {
      host.appendChild(h('li', {}, [
        h('strong', { text: b.id + (b.in_envelope ? ' (inside the envelope)'
          : ' (outside the envelope)') }),
        /* the reason is the envelope's own quoted text, like a cite: kept
         * verbatim and marked as quoted, so the number audit's scope (which
         * excludes quotes) is a statement about THIS page's own renderings */
        h('span', { class: 'cite',
                    text: ' — ' + String(b.reason || '').trim() })
      ]));
    });
  }

  /* ------------------------------------------------------------------ *
   * Section 2: L1 exact
   * ------------------------------------------------------------------ */

  function renderL1() {
    renderSums();
    renderCert();
    renderMaps();
    renderIC();
  }

  function renderSums() {
    const s = layerSums(state.values);
    const host = document.getElementById('l1-sums');
    host.innerHTML = '';
    const rows = s.parts.map(function (p) {
      return h('tr', {}, [
        h('td', { text: p.layer }),
        h('td', { class: 'n' }, [num(fmt(p.L, 5))]),
        h('td', { class: 'n' }, [num(fmt(p.theta, 5))]),
        h('td', { class: 'n' }, [num(fmt(p.rho, 6))]),
        h('td', { class: 'n' }, [num(fmt(p.a, 6))]),
        h('td', { class: 'n' }, [num(fmt(p.c, 6))])
      ]);
    });
    rows.push(h('tr', { class: 'hi' }, [
      h('td', { text: 'sum (A, C)' }), h('td', {}), h('td', {}), h('td', {}),
      h('td', { class: 'n' }, [num(fmt(s.A, 6) + ' m')]),
      h('td', { class: 'n' }, [num(fmt(s.C, 6) + ' m/(L/kg)')])
    ]));
    host.appendChild(h('table', {}, [
      h('caption', { text: 'A = sum L_j*theta_s,j (m), C = sum L_j*rho_b,j/1000 '
        + '(m per L/kg), over the sludge and the peat. theta_s,j is the '
        + 'saturated water content of the layer.' }),
      h('thead', {}, [h('tr', {}, [
        h('th', { text: 'layer' }), h('th', { class: 'n', text: 'L (m)' }),
        h('th', { class: 'n', text: 'theta_s' }),
        h('th', { class: 'n', text: 'rho_b (kg/m3)' }),
        h('th', { class: 'n', text: 'L*theta_s (m)' }),
        h('th', { class: 'n', text: 'L*rho_b/1000' })
      ])]),
      h('tbody', {}, rows)
    ]));
    const baseline = state.data.screen.baseline;
    host.appendChild(h('p', { class: 'note' }, [
      document.createTextNode('At the adopted values the study reports A = '),
      num(fmt(baseline.A_m_factored, 6) + ' m'), document.createTextNode(' and C = '),
      num(fmt(baseline.C_m_per_L_per_kg_factored, 6)),
      document.createTextNode(' (data/screen.json, six significant digits). '
        + 'These payload numbers are rounded; the full-precision comparison '
        + 'against the archived W1 values lives in the study repository '
        + '(tests/test_screen.py), where it holds to double precision.')
    ]));
  }

  function renderCert() {
    const envelope = state.data.envelope;
    const screen = state.data.screen;
    const B = screen.band.band_worst_m;
    const horizon = state.horizon;
    const host = document.getElementById('l1-cert');
    host.innerHTML = '';

    const hPondMax = envelope.entries.h_pond_m.range[1];
    const storeAllowance = B - hPondMax;
    const ws = wSupply(state.values, horizon);
    const s = layerSums(state.values);

    const rows = METALS.map(function (m) {
      const c = certificate(state.values, m, B, horizon);
      const c0 = certificate(state.values, m, 0, horizon);
      return h('tr', { class: c.ok ? 'hi' : '' }, [
        h('td', { text: m }),
        h('td', { class: 'n' }, [num(fmt(c.kd, 6))]),
        h('td', { class: 'n' }, [num(fmt(c.wAdv, 6))]),
        h('td', { class: 'n' }, [num(fmt(c.wSupply + B, 6))]),
        h('td', { class: 'n' }, [num(fmt(c.margin, 5))]),
        h('td', {}, [h('span', { class: 'badge badge-exact',
                                 text: c.ok ? 'CERTIFIED RETAINED' : 'NOT CERTIFIED' })]),
        h('td', { class: 'n' }, [num(fmt(c0.margin, 5))])
      ]);
    });

    host.appendChild(h('table', {}, [
      h('caption', { text: 'B = W_adv - W_supply - margin; a positive margin is '
        + 'the certificate. The last column is the loose band-0 margin, carried '
        + 'so the size of the allowance is visible (it is not the published claim).' }),
      h('thead', {}, [h('tr', {}, [
        h('th', { text: 'metal' }),
        h('th', { class: 'n', text: 'Kd_organic (L/kg)' }),
        h('th', { class: 'n', text: 'W_adv (m)' }),
        h('th', { class: 'n', text: 'W_supply + B (m)' }),
        h('th', { class: 'n', text: 'margin (m)' }),
        h('th', { text: 'state' }),
        h('th', { class: 'n', text: 'margin, band 0 (m)' })
      ])]),
      h('tbody', {}, rows)
    ]));

    host.appendChild(h('p', { class: 'note' }, [
      document.createTextNode('W_supply = q_pond * T_pond + q_post * (horizon - T_pond) = '),
      num(fmt(pick(state.values, 'q_pond_m_per_d'), 4) + ' * '),
      num(fmt(pick(state.values, 't_pond_d'), 5)), document.createTextNode(' + '),
      num(fmt(pick(state.values, 'q_post_m_per_d'), 4)),
      document.createTextNode(' * ('), num(String(horizon)),
      document.createTextNode(' - '), num(fmt(pick(state.values, 't_pond_d'), 5)),
      document.createTextNode(') = '), num(fmt(ws, 6) + ' m'),
      document.createTextNode('. This is an upper bound on infiltration: the '
        + 'column cannot pass more water than is applied, so the certificate '
        + 'errs towards under-stating retention.')
    ]));
    host.appendChild(h('p', { class: 'note' }, [
      document.createTextNode('B = '), num(fmt(B, 4) + ' m'),
      document.createTextNode(' = '), num(fmt(hPondMax, 4) + ' m'),
      document.createTextNode(' bounded pond carry-over (h_pond <= '),
      num(fmt(hPondMax, 4) + ' m'),
      document.createTextNode(' in this envelope) + '),
      num(fmt(storeAllowance, 4) + ' m'),
      document.createTextNode(' adopted storage allowance (not a derivation: of '
        + 'the order of the stack\'s water capacity, theta_s*(L_s + L_p) = '),
      num(fmt(s.A, 6) + ' m'),
      document.createTextNode(' at your geometry, to be revisited against the '
        + 'archived storage columns).')
    ]));
    const arch = screen.archive_delivered_check;
    if (arch) {
      host.appendChild(h('p', { class: 'note' }, [
        document.createTextNode('Reference point (archived W1, baseline): '),
        h('span', { class: 'badge badge-disc', text: 'ARCHIVED' }),
        document.createTextNode(' the engine delivered '),
        num(fmt(arch.w_pond_m, 6) + ' m'),
        document.createTextNode(' over the ponded phase and '),
        num(fmt(arch.w_end_m, 6) + ' m'),
        document.createTextNode(' over the horizon, below the '),
        num(fmt(state.data.screen.w_supply_m_range.at_baseline, 6) + ' m'),
        document.createTextNode(' supplied at the baseline: runoff and pond '
          + 'storage shed the difference.')
      ]));
    }
  }

  function renderIC() {
    const block = state.data.direction;
    const host = document.getElementById('l1-ic');
    host.innerHTML = '';
    host.appendChild(h('p', { class: 'note',
      text: block.fit_point_note + ' ' + block.editions_note }));

    const rows = [];
    METALS.forEach(function (m) {
      const mb = block.metals[m];
      if (!mb) return;
      const R = pick(state.values, 'ic_ratio_' + m);
      const pr = icPredict(mb, R);
      const dir = direction(pr.p, pr.sigma);
      rows.push(h('tr', { class: 'hi' }, [
        h('td', { text: m }),
        h('td', { text: 'yours' }),
        h('td', { class: 'n' }, [num(fmt(R, 6))]),
        h('td', { class: 'n' }, [num(fmt(pr.p, 5) + ' % ± ' + fmt(pr.sigma, 3))]),
        h('td', { text: dir }),
        h('td', { class: 'n' }, [num(fmt(mb.crossing_ratio, 5))]),
        h('td', { text: mb.crossing_verdict.status }),
        h('td', { class: 'n' }, [num(String(mb.n_sub_floor_controls) + ' of 4')])
      ]));
      ['site_adopted', 'land_current_2025_01_01'].forEach(function (name) {
        const ed = mb.editions[name];
        if (!ed) return;
        rows.push(h('tr', {}, [
          h('td', { text: '' }),
          h('td', { text: name === 'site_adopted'
            ? 'branch: site (adopted)'
            : 'branch: LAND 20-2005 current edition (in force 2025-01-01)' }),
          h('td', { class: 'n' }, [num(fmt(ed.ratio, 6))]),
          h('td', { class: 'n' }, [num(fmt(ed.pct_predicted, 5) + ' % ± '
            + fmt(ed.sigma, 3))]),
          h('td', { text: ed.direction }),
          h('td', {}), h('td', {}), h('td', {})
        ]));
      });
    });

    host.appendChild(h('table', {}, [
      h('caption', { text: 'P(R) = f_s*R + f_b with R = C0*/C_b. The '
        + 'coefficients are the four-control fit at the adopted parameter '
        + 'point (the controls differ from it in the IC ratios only). The two '
        + 'edition branches are separate rows and are never pooled. Direction '
        + 'is a stated convention: p +/- 2 sigma against the 80/120 % edges.' }),
      h('thead', {}, [h('tr', {}, [
        h('th', { text: 'metal' }), h('th', { text: 'branch' }),
        h('th', { class: 'n', text: 'R' }),
        h('th', { class: 'n', text: 'P (day-182, % of background)' }),
        h('th', { text: 'direction (p ± 2 sigma)' }),
        h('th', { class: 'n', text: 'crossing R*' }),
        h('th', { text: 'verdict' }),
        h('th', { class: 'n', text: 'sub-floor controls' })
      ])]),
      h('tbody', {}, rows)
    ]));

    const coefRows = METALS.map(function (m) {
      const mb = block.metals[m];
      return h('tr', {}, [
        h('td', { text: m }),
        h('td', { class: 'n' }, [num(fmt(mb.f_s, 6) + ' ± ' + fmt(mb.sigma_f_s, 3))]),
        h('td', { class: 'n' }, [num(fmt(mb.f_b, 6) + ' ± ' + fmt(mb.sigma_f_b, 4))]),
        h('td', { class: 'n' }, [num(fmt(mb.crossing_ratio, 6) + ' ± '
          + fmt(mb.crossing_sigma, 3))]),
        h('td', { class: 'n' }, [num('[' + fmt(mb.crossing_1sigma[0], 5) + ', '
          + fmt(mb.crossing_1sigma[1], 5) + ']')]),
        h('td', { class: 'n' }, [num(fmt(mb.envelope_ratio_range[0], 5) + ' – '
          + fmt(mb.envelope_ratio_range[1], 5))]),
        h('td', { class: 'n' }, [num(String(mb.n_sub_floor_controls))]),
        h('td', { text: mb.crossing_verdict.note })
      ]);
    });
    host.appendChild(h('table', {}, [
      h('caption', { text: 'The coefficients themselves (data/direction.json, '
        + 'from runs/ENS/analysis/ensemble_summary.json). A sigma is a '
        + '1-sigma bound propagated from the control runs\' own mass-balance '
        + 'floors and printed precision, not an ensemble confidence interval.' }),
      h('thead', {}, [h('tr', {}, [
        h('th', { text: 'metal' }),
        h('th', { class: 'n', text: 'f_s (fit)' }),
        h('th', { class: 'n', text: 'f_b (fit)' }),
        h('th', { class: 'n', text: 'R*' }),
        h('th', { class: 'n', text: 'R* 1-sigma' }),
        h('th', { class: 'n', text: 'your R range' }),
        h('th', { class: 'n', text: 'sub-floor (of 4)' }),
        h('th', { text: 'verdict note' })
      ])]),
      h('tbody', {}, coefRows)
    ]));

    const subFloorMetals = METALS.filter(function (m) {
      return block.metals[m] && block.metals[m].n_sub_floor_controls > 0;
    });
    if (subFloorMetals.length) {
      host.appendChild(h('p', { class: 'note', text: 'Floor-bounded fits: '
        + subFloorMetals.join(', ') + '. ' + block.caveat + ' '
        + block.metals[subFloorMetals[0]].sub_floor_note }));
    }
    host.appendChild(h('p', { class: 'note',
      text: block.model + '. ' + (block.reference_note || '') }));
  }

  /* ------------------------------------------------------------------ *
   * The regime maps
   * ------------------------------------------------------------------ */

  function renderMaps() {
    const host = document.getElementById('l1-maps');
    host.innerHTML = '';
    const B = state.data.screen.band.band_worst_m;
    const horizon = state.horizon;
    METALS.forEach(function (m) {
      const CW = 300, CH = 210, dpr = 2;
      const canvas = h('canvas', { width: String(CW * dpr),
                                   height: String(CH * dpr),
                                   style: 'width:' + CW + 'px;height:' + CH + 'px' });
      host.appendChild(h('div', { class: 'map' }, [
        h('div', { class: 'map-title', text: m }),
        canvas,
        h('div', { class: 'legend', text: 'x: W_supply (m, log) · y: '
          + 'Kd_organic (L/kg, log). Shaded: your certified region. Solid '
          + 'line: your boundary. Grey line: the screen\'s baseline (A, C); '
          + 'dashed: its corner combinations. Dots: the nearby archived runs. '
          + 'Red: your point.' })
      ]));
      drawMap(canvas, m, B, horizon, CW, CH, dpr);
    });
  }

  function drawMap(canvas, metal, B, horizon, CW, CH, dpr) {
    const ctx = canvas.getContext('2d');
    if (!ctx) return;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    const screen = state.data.screen;
    const W = CW, H = CH, pad = { l: 48, r: 8, t: 10, b: 30 };
    const plotW = W - pad.l - pad.r, plotH = H - pad.t - pad.b;

    const ws = wSupply(state.values, horizon);
    const s = layerSums(state.values);
    const kdUser = pick(state.values, 'kd_organic_' + metal);

    const xr = screen.w_supply_m_range;
    const xlo = Math.min(xr.min, ws) / 1.5, xhi = Math.max(xr.max, ws) * 1.5;
    const yr = screen.boundary.per_metal[metal].range_L_per_kg;
    const ylo = Math.min(yr[0], kdUser) / 1.5, yhi = Math.max(yr[1], kdUser) * 1.5;

    function px(w) {
      return pad.l + plotW * (Math.log(w) - Math.log(xlo))
        / (Math.log(xhi) - Math.log(xlo));
    }
    function py(kd) {
      return pad.t + plotH * (1 - (Math.log(kd) - Math.log(ylo))
        / (Math.log(yhi) - Math.log(ylo)));
    }

    ctx.clearRect(0, 0, W, H);
    ctx.fillStyle = '#ffffff';
    ctx.fillRect(0, 0, W, H);
    ctx.font = '9px system-ui, sans-serif';

    ctx.strokeStyle = '#e6ebf1';
    ctx.lineWidth = 1;
    for (let e = Math.ceil(Math.log10(xlo) / 2) * 2; Math.pow(10, e) <= xhi; e += 2) {
      const x = px(Math.pow(10, e));
      ctx.beginPath(); ctx.moveTo(x, pad.t); ctx.lineTo(x, pad.t + plotH); ctx.stroke();
      ctx.fillStyle = '#5b6b7a';
      ctx.fillText('1e' + e, x - 8, H - 18);
    }
    for (let e = Math.ceil(Math.log10(ylo)); Math.pow(10, e) <= yhi; e += 1) {
      const y = py(Math.pow(10, e));
      ctx.beginPath(); ctx.moveTo(pad.l, y); ctx.lineTo(pad.l + plotW, y); ctx.stroke();
      ctx.fillStyle = '#5b6b7a';
      ctx.fillText('1e' + e, 4, y + 3);
    }

    const nsteps = 160;
    const wn = function (i) { return xlo * Math.pow(xhi / xlo, i / nsteps); };

    /* shaded certified region: Kd > (W + B - A)/C */
    ctx.beginPath();
    for (let i = 0; i <= nsteps; i++) {
      const x = px(wn(i)), y = py(clamp(boundaryKd(wn(i), s.A, s.C, B), ylo, yhi));
      if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
    }
    ctx.lineTo(pad.l + plotW, pad.t);
    ctx.lineTo(pad.l, pad.t);
    ctx.closePath();
    ctx.fillStyle = 'rgba(11, 107, 58, 0.12)';
    ctx.fill();

    /* the screen's representative lines (stored band-0 form, plotted with B) */
    const reps = screen.boundary.representative_A_C;
    ctx.setLineDash([3, 3]);
    ctx.strokeStyle = '#b3bfca';
    ctx.lineWidth = 1;
    Object.keys(reps).forEach(function (name) {
      if (name === 'baseline') return;
      const A = reps[name][0], C = reps[name][1];
      ctx.beginPath();
      for (let i = 0; i <= nsteps; i++) {
        const x = px(wn(i)), y = py(clamp(boundaryKd(wn(i), A, C, B), ylo, yhi));
        if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
      }
      ctx.stroke();
    });
    ctx.setLineDash([]);
    ctx.beginPath();
    for (let i = 0; i <= nsteps; i++) {
      const x = px(wn(i));
      const y = py(clamp(boundaryKd(wn(i), reps.baseline[0], reps.baseline[1], B),
        ylo, yhi));
      if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
    }
    ctx.strokeStyle = '#8a97a3';
    ctx.lineWidth = 1.5;
    ctx.stroke();

    /* the user's own boundary */
    ctx.beginPath();
    for (let i = 0; i <= nsteps; i++) {
      const x = px(wn(i));
      const y = py(clamp(boundaryKd(wn(i), s.A, s.C, B), ylo, yhi));
      if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
    }
    ctx.strokeStyle = '#0b6b3a';
    ctx.lineWidth = 2.5;
    ctx.stroke();

    /* nearby archived runs */
    if (state.neighbours) {
      ctx.fillStyle = 'rgba(16, 69, 127, 0.5)';
      state.neighbours.forEach(function (nb) {
        const kd = nb.record.factors['kd_organic_' + metal];
        const w2 = wSupply(nb.record.factors, horizon);
        if (!(kd > 0) || !(w2 > 0)) return;
        ctx.beginPath();
        ctx.arc(px(w2), py(kd), 3, 0, 6.2832);
        ctx.fill();
      });
    }

    /* the user's point */
    ctx.beginPath();
    ctx.arc(px(ws), py(kdUser), 5, 0, 6.2832);
    ctx.fillStyle = '#c0392b';
    ctx.fill();
    ctx.lineWidth = 1.5;
    ctx.strokeStyle = '#ffffff';
    ctx.stroke();

    ctx.fillStyle = '#17202a';
    ctx.fillText('W_supply (m)', pad.l + plotW / 2 - 26, H - 3);
    ctx.save();
    ctx.translate(11, pad.t + plotH / 2 + 26);
    ctx.rotate(-Math.PI / 2);
    ctx.fillText('Kd_organic (L/kg)', 0, 0);
    ctx.restore();
  }

  /* ------------------------------------------------------------------ *
   * Section 3: L2 -- EXPERIMENTAL: nearby archived runs
   *
   * The layer is demoted: it is a navigation aid, not a result. The badge
   * says EXPERIMENTAL (not a prediction) in every state; the measured
   * containment is displayed beside the bracket from the CONTAINMENT
   * constant, which the Node harness measures and re-checks.
   * ------------------------------------------------------------------ */

  function renderL2() {
    const hostStatus = document.getElementById('l2-status');
    const hostBody = document.getElementById('l2-body');
    const badge = document.getElementById('l2-badge');
    hostStatus.innerHTML = '';
    const ens = state.data.ensemble;

    // the badge names the layer's epistemic status and never changes; the
    // payload state is reported below it, not in the badge
    badge.textContent = 'EXPERIMENTAL (not a prediction)';

    if (!ens) {
      hostBody.style.display = 'none';
      hostStatus.appendChild(offlineNotice('interpolated'));
      return;
    }
    hostBody.style.display = '';
    const nb = state.neighbours;
    if (!nb || nb.length === 0) {
      hostBody.style.display = 'none';
      hostStatus.appendChild(h('p', { class: 'note', text: 'The archived '
        + 'payload loaded but carries no record to compare with.' }));
      return;
    }
    hostStatus.appendChild(h('p', { class: 'note' }, [
      document.createTextNode('k = '), num(String(nb.length)),
      document.createTextNode(' nearest of the '), num(String(ens.n_records)),
      document.createTextNode(' archived records ('),
      num(String(ens.groups.basis.length)),
      document.createTextNode(' basis runs + '),
      num(String(ens.groups.archived_anchors.length)),
      document.createTextNode(' archived anchors of the W1, S0 and V12 '
        + 'workspaces). The 32 held-out runs are NOT in this pool: they ship '
        + 'separately and are shown in layer 3.')
    ]));

    const host = document.getElementById('l2-brackets');
    host.innerHTML = '';
    // the measured containment, beside the bracket it measures, and the one
    // sentence that fixes what this layer is for
    const contain = h('div', { class: 'callout info' }, [containmentLine()]);
    contain.appendChild(h('p', { class: 'note', text: 'This layer is a '
      + 'navigation aid, not a result: the study\'s dense grids (layer L2b) '
      + 'replace it on their two slices, and no claim rests on the bracket.' }));
    host.appendChild(contain);
    METALS.forEach(function (m) {
      const b = bracket(nb, m);
      const p0 = fmtPct(nb[0].record, m);
      const box = h('div', { class: 'map' }, [
        h('div', { class: 'map-title' }, [
          document.createTextNode(m + '  ·  nearest run ' + nb[0].id
            + ' measured '),
          h('span', { class: 'badge badge-disc', text: 'ARCHIVED RUN' }),
          document.createTextNode(' '),
          num(p0.text, 'measured at that run\'s own parameters')
        ])
      ]);
      if (b.min && b.max) {
        box.appendChild(h('p', {}, [
          h('span', { class: 'badge badge-interp', text: 'BRACKET' }),
          document.createTextNode(' '),
          h('strong', {}, [num(pct(b.min.value)),
            document.createTextNode(' – '), num(pct(b.max.value))]),
          document.createTextNode('   ('), num(String(b.resolved.length)),
          document.createTextNode(' of '), num(String(b.n)),
          document.createTextNode(' neighbours resolved; min at '),
          h('code', { text: b.min.id }), document.createTextNode(', max at '),
          h('code', { text: b.max.id }), document.createTextNode(')')
        ]));
      } else {
        box.appendChild(h('p', {}, [
          h('span', { class: 'badge badge-interp', text: 'BRACKET' }),
          document.createTextNode(' every neighbour is below its own floor; no '
            + 'magnitude exists to bracket.')
        ]));
      }
      if (b.sub.length) {
        box.appendChild(h('p', { class: 'note' }, [
          num(String(b.sub.length)), document.createTextNode(' of '),
          num(String(b.n)), document.createTextNode(' neighbours are sub-floor: '),
          h('span', { class: 'badge badge-disc' }, [
            document.createTextNode('below floor ('),
            num(fmt(b.maxFloor, 3) + ' %'),
            document.createTextNode(')')
          ]),
          document.createTextNode(' for the least-resolved one; each value '
            + 'is below its own run\'s floor, shown per run in the table '
            + 'below. The floor is the resolution limit, not the value.')
        ]));
      }
      const regimes = b.resolved.map(function (r) { return r.regime; });
      const uniq = regimes.filter(function (v, i, a) { return a.indexOf(v) === i; });
      box.appendChild(h('p', { class: 'note' }, [
        document.createTextNode('measured regimes among the resolved '
          + 'neighbours: ' + (uniq.length ? uniq.join(', ') : 'none')
          + '  ·  study edges: DEPLETED < '),
        num(String(REGIME_EDGES.depleted_below)),
        document.createTextNode(' %, NEAR_BACKGROUND '),
        num(String(REGIME_EDGES.depleted_below) + '–'
          + String(REGIME_EDGES.enriched_above)),
        document.createTextNode(' %, ENRICHED > '),
        num(String(REGIME_EDGES.enriched_above)),
        document.createTextNode(' % of the horizon\'s own background.')
      ]));
      host.appendChild(box);
    });

    host.appendChild(neighbourTable(nb));
    host.appendChild(h('p', { class: 'note' }, [
      document.createTextNode('The bracket is over the sampled subspace of the '
        + 'engine ensemble, not over the full envelope (see layer 3): the '
        + 'analytic certificate covers '),
      num(String(ens.geometry.envelope_axes_sampled_by_the_screen)),
      document.createTextNode(' axes, the engine validates '),
      num(String(ens.geometry.engine_subspace_axes)), document.createTextNode(', and '),
      num(fmt(100 * ens.geometry.excluded_fraction_lattice, 3) + ' %'),
      document.createTextNode(' of the (sludge, peat) geometry box is not '
        + 'engine-representable by the frozen grid.')
    ]));

    const method = document.getElementById('l2-method');
    method.innerHTML = '';
    method.appendChild(h('ul', { class: 'tight' }, [
      h('li', {}, [document.createTextNode('Distance: the user vector and '
        + 'every record are mapped axis by axis into the unit cube -- '
        + 'log-scaled entries by ln(v/lo)/ln(hi/lo), linear entries by '
        + '(v-lo)/(hi-lo) -- and the distance is the Euclidean norm over the '),
        num(String(numericAxes(state.data.envelope).length)),
        document.createTextNode(' numeric axes. The one nominal axis (the sand '
          + 'van Genuchten class) is excluded from the distance and reported '
          + 'as a difference flag.')]),
      h('li', {}, [document.createTextNode('The pool is the '),
        num(String(ens.n_records)),
        document.createTextNode(' archived records of the basis and the '
          + 'anchors. Their physical parameters lie inside the envelope '
          + 'ranges; where the table still flags an axis, it is an '
          + 'initial-condition ratio of a control run (the no-sludge '
          + 'control sits at R = 1, deliberately outside the sampled band), '
          + 'never a geometry the envelope excludes.')]),
      h('li', { text: 'The bracket is the min and max of the neighbours\' '
        + 'measured day-182 peat depth-mean concentration, each in percent of '
        + 'its own horizon background. Sub-floor values enter as "below '
        + 'floor" and can only widen what is unknown, never as numbers.' }),
      h('li', { text: 'This is not a prediction and not an uncertainty '
        + 'statement: it is what the nearest archived runs measured. A bracket '
        + 'from 8 neighbours of a 262-run archive is a local summary, and the '
        + 'sample is space-filling, not dense.' })
    ]));
  }

  function neighbourTable(nb) {
    const rows = nb.map(function (n) {
      const tds = [h('td', {}, [h('code', { text: n.id })]),
                   h('td', { text: n.record.identity.tier }),
                   h('td', { class: 'n' }, [num(fmt(n.distance, 4))])];
      METALS.forEach(function (m) {
        tds.push(h('td', { class: 'n' }, [num(fmtPct(n.record, m).text)]));
      });
      tds.push(h('td', { text: n.detail.outside.length
        ? n.detail.outside.map(function (r) { return r.id; }).join(', ')
        : '—' }));
      return h('tr', {}, tds);
    });
    return h('table', {}, [
      h('caption', { text: 'The neighbours, nearest first. Distances are in '
        + 'unit-cube units over the numeric axes (0 = identical on every '
        + 'axis). "below floor (x %)" is a resolution statement, never a '
        + 'magnitude. The last column lists axes on which the run lies outside '
        + 'your envelope.' }),
      h('thead', {}, [h('tr', {}, [
        h('th', { text: 'run' }), h('th', { text: 'tier' }),
        h('th', { class: 'n', text: 'distance' })
      ].concat(METALS.map(function (m) {
        return h('th', { class: 'n', text: m + ' (%)' });
      })).concat([h('th', { text: 'outside your envelope on' })]))]),
      h('tbody', {}, rows)
    ]);
  }

  /* ------------------------------------------------------------------ *
   * Section 3b: L2b -- dense grids: EXACT ON THE SLICE
   *
   * On two 2-D slices every lattice point of the shipped grids is a real
   * archived run, so this layer does not interpolate at all: it SNAPS the
   * user's two plane coordinates to the nearest lattice values and then
   * shows THAT run's own measured results, under the ARCHIVED badge. The
   * snapped lattice point is not the user's point, and the page says so.
   * ------------------------------------------------------------------ */

  const BADGE_GRID_RUN = 'ARCHIVED RUN FACTS (read from the record)';
  const BADGE_GRID_LATTICE = ('ARCHIVED REGIMES (read from the run records; '
    + 'no interpolation anywhere on the slice)');

  function renderL2b() {
    const hostStatus = document.getElementById('l2b-status');
    const hostBody = document.getElementById('l2b-body');
    const snapHost = document.getElementById('l2b-snap');
    const runHost = document.getElementById('l2b-run');
    const latticeHost = document.getElementById('l2b-lattice');
    const sliceNote = document.getElementById('l2b-slice');
    hostStatus.innerHTML = '';
    snapHost.innerHTML = '';
    runHost.innerHTML = '';
    latticeHost.innerHTML = '';
    sliceNote.textContent = '';
    const grids = state.data.grids;
    if (!grids) {
      hostBody.style.display = 'none';
      hostStatus.appendChild(offlineNotice('dense grids'));
      return;
    }
    const planes = gridPlanes(grids);
    if (!planes.length) {
      hostBody.style.display = 'none';
      hostStatus.appendChild(h('p', { class: 'note', text: 'The grids '
        + 'payload loaded but carries no plane.' }));
      return;
    }
    hostBody.style.display = '';
    if (!state.plane || !grids.planes[state.plane]) {
      state.plane = planes[0].id;
    }
    const pick = document.getElementById('l2b-plane');
    if (pick.options.length !== planes.length) {
      pick.innerHTML = '';
      planes.forEach(function (pl) {
        pick.appendChild(h('option', { value: pl.id,
          text: pl.id + ' -- ' + gridPlaneTitle(pl) }));
      });
    }
    pick.value = state.plane;
    const plane = grids.planes[state.plane];

    // what the slice IS: stated, not implied
    sliceNote.appendChild(document.createTextNode('slice definition: every '
      + 'factor other than the plane\'s two axes is held at its adopted '
      + 'value'));
    const geom = grids.adopted_geometry || {};
    if (geom.sludge_m !== undefined) {
      sliceNote.appendChild(document.createTextNode(' (adopted geometry '));
      sliceNote.appendChild(num(fmt(geom.sludge_m, 4) + ' m sludge, '));
      sliceNote.appendChild(num(fmt(geom.peat_m, 4) + ' m peat, '));
      sliceNote.appendChild(num(fmt(geom.water_table_m, 4) + ' m water table'));
      sliceNote.appendChild(document.createTextNode(')'));
    }
    sliceNote.appendChild(document.createTextNode('. ' + (grids.shared_edge
      || '') + ' ' + (grids.exact_coverage_claim || '')));

    hostStatus.appendChild(h('p', { class: 'note' }, [
      document.createTextNode('On this plane '),
      num(String(plane.n_points_resolved)), document.createTextNode(' of '),
      num(String(plane.n_lattice_points)),
      document.createTextNode(' lattice points have a harvested record in '
        + 'this payload; every lattice point IS a real run of the study, so '
        + 'the slice is exact -- the app shows the snapped run\'s own '
        + 'measurements and never interpolates between runs. '
        + 'Contradicted certificates (certified retained but measured '
        + 'STRIPPED): '),
      num(String(plane.n_contradicted_points))
    ]));

    // --- the snap ------------------------------------------------------
    const snap = gridSnap(plane, state.values, state.data.envelope);
    const snapBlock = badgedBlock('L2b-snap', 'badge-env', BADGE_YOURS);
    snapBlock.appendChild(h('p', {}, [
      document.createTextNode('Your point on this plane: '),
      snapAxisSpan(snap.x), document.createTextNode('  ·  '),
      snapAxisSpan(snap.y),
      document.createTextNode('   ->   nearest lattice point '),
      h('code', { text: snap.point ? snap.point.point_id : '(none)' })
    ]));
    snapBlock.appendChild(h('p', { class: 'note', text: 'Snapping is '
      + 'nearest in the envelope\'s unit-cube coordinate on each axis (the '
      + 'same mapping the L2 distance uses), not nearest by raw value: the '
      + 'axes span decades, so the metric must be stated. The run below is '
      + 'the run AT THE LATTICE POINT -- not at your point; that is the '
      + 'whole point of an exact slice.' }));
    snapHost.appendChild(snapBlock);

    // --- the run -------------------------------------------------------
    const runBlock = badgedBlock('L2b-run', 'badge-disc', BADGE_GRID_RUN);
    const point = snap.point;
    if (!point || !point.resolved) {
      runBlock.appendChild(h('p', { text: 'This lattice point has no '
        + 'harvested record in this payload (' + plane.n_points_pending
        + ' of ' + plane.n_lattice_points + ' pending on this plane). Its '
        + 'parameters are the plane coordinates above; nothing is shown in '
        + 'its place rather than a guess.' }));
    } else {
      runBlock.appendChild(h('p', {}, [
        document.createTextNode('the exact archived run at this lattice '
          + 'point: '), h('code', { text: point.run_id }),
        document.createTextNode('  ·  tier '), h('code', { text: String(point.run_tier) }),
        document.createTextNode('  ·  config sha256 '),
        h('span', { class: 'hash', text: String(point.config_sha256) })
      ]));
      if (point.status === 'duplicate') {
        runBlock.appendChild(h('p', { class: 'note' }, [
          document.createTextNode('This lattice point is a DUPLICATE of an '
            + 'existing committed config ('),
          h('code', { text: point.duplicate_of.join(', ') }),
          document.createTextNode('): the generator did not write a second '
            + 'config, and the run named above IS this lattice point '
            + '(identical realised factor set). No interpolation.')
        ]));
      }
      const rows = METALS.map(function (m) {
        const cell = point.metals[m];
        const measured = fmtPct({ metals: point.metals }, m);
        const certified = cell.certificate === 'CERTIFIED_RETAINED';
        return h('tr', { class: cell.contradiction ? 'hi' : '' }, [
          h('td', { text: m }),
          h('td', { class: 'n' }, [num(measured.text)]),
          h('td', { text: measured.regime }),
          h('td', {}, [h('span', { class: 'badge '
            + (certified ? 'badge-exact' : 'badge-interp'),
            text: certified ? 'CERTIFIED RETAINED' : 'NOT CERTIFIED' })]),
          h('td', { class: 'n' }, [num(fmt(cell.margin_m, 4) + ' m')]),
          h('td', { text: cell.contradiction ? 'CONTRADICTION' : '—' })
        ]);
      });
      runBlock.appendChild(h('table', {}, [
        h('caption', { text: 'This run\'s own measured day-182 peat '
          + 'percentages (of its horizon background), each against its own '
          + 'mass-balance floor, with the band-0.8 certificate at the run\'s '
          + 'own realised point. "below floor (x %)" is a resolution '
          + 'statement, never a magnitude. The certificate margin is '
          + 'W_adv - W_supply - 0.8 m.' }),
        h('thead', {}, [h('tr', {}, [
          h('th', { text: 'metal' }),
          h('th', { class: 'n', text: 'measured (%)' }),
          h('th', { text: 'regime' }),
          h('th', { text: 'certificate (band 0.8)' }),
          h('th', { class: 'n', text: 'margin (m)' }),
          h('th', { text: 'contradiction' })
        ])]),
        h('tbody', {}, rows)
      ]));
      const bad = METALS.filter(function (m) {
        return point.metals[m].contradiction;
      });
      if (bad.length) {
        runBlock.appendChild(h('p', { class: 'callout', text: 'CONTRADICTED '
          + 'CERTIFICATE at this lattice point for ' + bad.join(', ')
          + ': the plan\'s acceptance criterion is zero. This is a finding, '
          + 'not a display option.' }));
      }
    }
    runHost.appendChild(runBlock);

    // --- the lattice view ----------------------------------------------
    const lattBlock = badgedBlock('L2b-lattice', 'badge-disc',
                                  BADGE_GRID_LATTICE);
    lattBlock.appendChild(h('p', { class: 'note', text: 'The lattice, '
      + 'metal by metal: rows = ' + plane.axes.y + ' (' + plane.axis_units.y
      + '), columns = ' + plane.axes.x + ' (' + plane.axis_units.x + '). '
      + 'Each letter is the measured day-182 regime of that lattice point\'s '
      + 'own run: ' + REGIME_EDGE_TEXT + '. The outlined cell is the lattice '
      + 'point your parameters snap to; a dot is a lattice point with no '
      + 'harvested record yet.' }));
    METALS.forEach(function (m) {
      const table = h('table', { class: 'lattice' });
      const head = h('tr', {}, [h('th', { class: 'axis',
        text: plane.axes.y + ' / ' + plane.axes.x })]);
      plane.axis_values.x.forEach(function (v) {
        head.appendChild(h('th', { class: 'n', text: fmt(v, 4) }));
      });
      table.appendChild(h('thead', {}, [head]));
      const body = h('tbody', {});
      plane.axis_values.y.forEach(function (vy, iy) {
        const tr = h('tr', {}, [h('th', { class: 'axis',
          text: fmt(vy, 4) })]);
        plane.axis_values.x.forEach(function (vx, ix) {
          const cellPoint = gridPointAt(plane, ix, iy);
          const selected = snap.x.index === ix && snap.y.index === iy;
          if (!cellPoint || !cellPoint.resolved) {
            tr.appendChild(h('td', { class: 'pend' + (selected ? ' sel' : ''),
              title: 'no harvested record in this payload',
              text: '·' }));
            return;
          }
          const cell = cellPoint.metals[m];
          const letter = cell.regime_letter;
          const td = h('td', {
            class: 'reg' + (selected ? ' sel' : '')
              + (cell.pct_resolved ? '' : ' sub'),
            style: 'background:' + REGIME_COLOUR[cell.regime] + '22;'
              + 'color:' + REGIME_COLOUR[cell.regime],
            title: cellPoint.point_id + ' / ' + cellPoint.run_id + ': '
              + (cell.pct_resolved
                ? cell.regime + ' (' + REGIME_LETTER_NAME[letter] + ')'
                : 'below the run\'s own floor (bound, never a magnitude)'),
            text: letter });
          tr.appendChild(td);
        });
        body.appendChild(tr);
      });
      table.appendChild(body);
      lattBlock.appendChild(h('div', {},
        [h('div', { class: 'map-title', text: m + '  ' + plane.id }), table]));
    });
    latticeHost.appendChild(lattBlock);

    // the block's own provenance line
    latticeHost.appendChild(h('p', { class: 'note' }, [
      document.createTextNode('source: '), h('span', { class: 'mono',
        text: 'data/grids.json.gz' }),
      document.createTextNode(' (payload mode '), num(grids.mode || '—'),
      document.createTextNode('). Measured values are archived run facts; '
        + 'the snap and the letters are read from the payload, not '
        + 'recomputed here.')
    ]));
  }

  /** One axis of the snap, as page elements (numbers through num()). */
  function snapAxisSpan(s) {
    return h('span', {}, [
      document.createTextNode('your ' + s.axis + ' = '),
      num(fmt(s.value, 5)), document.createTextNode(' ' + s.unit
        + (s.outside ? ' (outside the envelope range) ' : ' ')),
      document.createTextNode('-> nearest lattice value '),
      num(fmt(s.snap, 5)), document.createTextNode(' ' + s.unit + ', '),
      document.createTextNode('unit-cube distance '),
      num(fmt(s.du, 3))
    ]);
  }

  function bindGridPlane() {
    const pick = document.getElementById('l2b-plane');
    if (!pick || pick.getAttribute('data-bound') === '1') return;
    pick.setAttribute('data-bound', '1');
    pick.addEventListener('change', function () {
      state.plane = pick.value;
      renderL2b();
      runAudit();
    });
  }

  /* ------------------------------------------------------------------ *
   * Section 4: L3 disclosure (always rendered; data blocks degrade)
   *
   * Each block carries its OWN badge, because the numbers in it are not all
   * of one kind: the run ID, its config hash, its start time and its measured
   * values are archived facts, while the distance, the per-axis differences
   * and their shares are arithmetic this page performs on those facts. A
   * single section-level badge cannot say that honestly, so the blocks do.
   * ------------------------------------------------------------------ */

  const BADGE_ARCHIVED = 'ARCHIVED RUN FACTS (read from the record)';
  const BADGE_COMPUTED =
    "COMPUTED IN THIS BROWSER from the archived run's factors";
  const BADGE_YOURS = 'YOUR PARAMETERS (envelope layer)';
  const BADGE_HELDOUT = ('HELD OUT — never used in the basis (their '
    + 'measured values; the distances are computed here)');
  const BADGE_GEOMETRY = ('ARCHIVED ANALYSIS ARTEFACT (axis counts and the '
    + 'geometry restriction)');

  /** A sub-block with its own layer badge. */
  function badgedBlock(layer, badgeClass, badgeText) {
    return h('div', { 'data-layer': layer }, [
      h('p', { class: 'blockbadge' }, [
        h('span', { class: 'badge ' + badgeClass + ' layer-badge',
                    text: badgeText })
      ])
    ]);
  }

  function renderL3() {
    renderNearest();
    renderDiff();
    renderCommand();
    renderHeldout();
    renderAnchors();
    renderPopulations();
  }

  function renderNearest() {
    const host = document.getElementById('l3-nearest');
    host.innerHTML = '';
    const ens = state.data.ensemble;
    const nb = state.neighbours;
    if (!ens || !nb || !nb.length) {
      host.appendChild(offlineNotice('disclosure'));
      return;
    }
    const rec = nb[0].record;
    const d = (ens.run_dates && ens.run_dates[rec.identity.run_id]) || {};
    const anchors = ens.anchor_dirs || [];

    /* --- the archived facts ------------------------------------------- */
    const facts = badgedBlock('L3-run', 'badge-disc', BADGE_ARCHIVED);
    const rows = [
      ['nearest run id', [h('code', { text: rec.identity.run_id })]],
      ['tier', [document.createTextNode(rec.identity.tier)]],
      ['config sha256', [h('span', { class: 'hash',
        text: rec.identity.config_sha256 })]],
      ['run start (UTC)', d.started_utc
        ? [num(d.started_utc),
           document.createTextNode('  (source: ' + d.source + ')')]
        : [document.createTextNode('not recorded in the shipped artefacts')]],
      ['horizon', [num(fmt(rec.identity.t_max_d, 5) + ' d'),
        document.createTextNode(', ponded for '),
        num(fmt(rec.identity.t_pond_d, 5) + ' d')]],
      ['workspace (relative)', [h('code', { text: rec.identity.workspace })]],
      ['shipped anchor', anchors.indexOf(rec.identity.run_id) >= 0
        ? [h('a', { href: ANCHOR_DIR + rec.identity.run_id + '/record.json',
                    text: 'record.json' }),
           document.createTextNode(' · '),
           h('a', { href: ANCHOR_DIR + rec.identity.run_id + '/config_used.yaml',
                    text: 'config_used.yaml' })]
        : [document.createTextNode('no anchor directory ships for this run '
          + '(its record is in data/ensemble.json.gz)')]]
    ];
    facts.appendChild(h('table', {}, [h('tbody', {}, rows.map(function (r) {
      return h('tr', {}, [h('th', { text: r[0] }), h('td', {}, r[1])]);
    }))]));
    facts.appendChild(h('p', { class: 'note', text: 'The record carries the '
      + 'engine-output sha256 values (BALANCE.OUT, solute1..5.out, ...) but no '
      + 'engine output ships: the configs and records under runs/anchors/ are '
      + 'what makes the archived runs reproducible on your machine.' }));
    host.appendChild(facts);

    /* --- the arithmetic this page performs ----------------------------- */
    const comp = badgedBlock('L3-distance', 'badge-exact', BADGE_COMPUTED);
    comp.appendChild(h('p', {}, [
      document.createTextNode('distance from your point to this run: '),
      num(fmt(nb[0].distance, 5)),
      document.createTextNode(' unit-cube units over '),
      num(String(numericAxes(state.data.envelope).length)),
      document.createTextNode(' axes; RMS per axis '),
      num(fmt(nb[0].rms, 4)),
      document.createTextNode('. The unit-cube mapping is in the layer-2 '
        + 'method note; 0 means identical on every axis.')
    ]));
    host.appendChild(comp);
  }

  function renderDiff() {
    const host = document.getElementById('l3-diff');
    host.innerHTML = '';
    const nb = state.neighbours;
    if (!state.data.ensemble || !nb || !nb.length) return;
    const block = badgedBlock('L3-diff', 'badge-exact', BADGE_COMPUTED);
    const rows = nb[0].detail.rows.map(function (r) {
      return h('tr', { class: r.outside ? 'hi' : '' }, [
        h('td', {}, [h('code', { text: r.id }),
          r.outside ? h('span', { class: 'badge badge-flag',
                                  text: ' outside your envelope' }) : null]),
        h('td', { class: 'n' }, [num(fmt(r.mine, 6))]),
        h('td', { class: 'n' }, [num(fmt(r.its, 6))]),
        h('td', { text: r.unit || '—' }),
        h('td', { class: 'n' }, [num(fmt(r.du, 4))]),
        h('td', { class: 'n' }, [num(fmt(100 * r.share, 3) + ' %')])
      ]);
    });
    block.appendChild(h('table', {}, [
      h('caption', { text: 'Every numeric axis, sorted by contribution to the '
        + 'distance. "u-difference" is the difference in unit-cube '
        + 'coordinates: 1.0 is a full envelope range on that axis.' }),
      h('thead', {}, [h('tr', {}, [
        h('th', { text: 'parameter' }), h('th', { class: 'n', text: 'yours' }),
        h('th', { class: 'n', text: 'the run\'s' }), h('th', { text: 'unit' }),
        h('th', { class: 'n', text: 'u-difference' }),
        h('th', { class: 'n', text: 'share of distance^2' })
      ])]),
      h('tbody', {}, rows)
    ]));
    const theirs = nb[0].record.factors.sand_vg_class;
    block.appendChild(h('p', { class: 'note' }, [
      document.createTextNode('Nominal axis (excluded from the distance): sand '
        + 'van Genuchten class — yours '),
      h('code', { text: String(state.values.sand_vg_class) }),
      document.createTextNode(', the run\'s '),
      h('code', { text: String(theirs) }),
      document.createTextNode(theirs === state.values.sand_vg_class
        ? ' (equal).' : ' (DIFFERENT: the distance does not see this axis).')
    ]));
    host.appendChild(block);
  }

  function renderCommand() {
    const host = document.getElementById('l3-command');
    host.innerHTML = '';
    const text = JSON.stringify(currentPoint(), null, 1);
    const block = badgedBlock('L3-point', 'badge-env', BADGE_YOURS);
    block.appendChild(h('p', { class: 'note', text: 'The study\'s generator '
      + 'recomputes the expectation tables for your point, runs its '
      + 'self-validation checks, then the certified engine; unspecified '
      + 'entries stay at their adopted values.' }));
    block.appendChild(h('pre', { class: 'point', id: 'point-json', text: text }));
    block.appendChild(h('p', {}, [
      h('button', { type: 'button', text: 'copy the point JSON',
        onclick: function (ev) {
          const done = function (ok) {
            ev.target.textContent = ok ? 'copied' : 'select and copy manually';
            setTimeout(function () {
              ev.target.textContent = 'copy the point JSON';
            }, 2000);
          };
          if (navigator.clipboard && navigator.clipboard.writeText) {
            navigator.clipboard.writeText(text).then(function () { done(true); },
              function () { done(false); });
          } else { done(false); }
        } })
    ]));
    block.appendChild(h('pre', { class: 'point', text:
      'python scripts/exact_run.py --point explorer_point.json --out out\n'
      + '\n'
      + '# The engine is NOT shipped with this repository: build it from the\n'
      + '# pinned public source, or point the runner at an existing build\n'
      + '# (--engine <path>). README.md carries the build command and the\n'
      + '# 188-character workspace-path caveat.\n'
      + '# --smoke truncates the horizon to 200 d for a quick install check.' }));
    host.appendChild(block);
  }

  function renderHeldout() {
    const host = document.getElementById('l3-heldout');
    host.innerHTML = '';
    const held = state.data.heldout;
    const block = badgedBlock('L3-heldout', 'badge-disc', BADGE_HELDOUT);
    host.appendChild(block);
    if (!held) {
      block.appendChild(h('div', { class: 'callout held' }, [
        h('strong', { text: 'held out — never used in the basis' }),
        h('p', { text: 'The held-out payload (data/heldout.json.gz) could not '
          + 'be read here: '
          + ((state.data.errors && state.data.errors.heldout) || 'unknown reason')
          + '. It carries 32 runs that were never used to build the '
          + 'interpolation basis.' })
      ]));
      return;
    }
    const nearestHeld = nearest(state.values, held.records, state.data.envelope, 3);
    const rows = nearestHeld.map(function (n) {
      const tds = [h('td', {}, [h('code', { text: n.id })]),
                   h('td', { class: 'n' }, [num(fmt(n.distance, 4))])];
      METALS.forEach(function (m) {
        tds.push(h('td', { class: 'n' }, [num(fmtPct(n.record, m).text)]));
      });
      return h('tr', {}, tds);
    });
    block.appendChild(h('div', { class: 'callout held' }, [
      h('strong', { text: 'held out — never used in the basis' }),
      h('p', {}, [document.createTextNode('These '),
        num(String(held.n_records)),
        document.createTextNode(' runs were generated for the study but never '
          + 'used to build or fit anything above. Their measured values '
          + 'cannot be compared with the layer-2 bracket directly: they sit '
          + 'at their own parameter points, so any difference mixes the '
          + 'bracket\'s interpolation error with the distance to your point. '
          + 'The clean statistic — each held-out run bracketed from ITS '
          + 'own eight neighbours — is computed by the harness in '
          + 'tests/app_node_check.mjs and printed there, per metal. They ship '
          + 'in a separate payload so the separation is visible in the data, '
          + 'not just in a sentence.')]),
      h('table', {}, [
        h('caption', { text: 'The three held-out runs nearest your point; '
          + '"below floor (x %)" is a resolution statement again.' }),
        h('thead', {}, [h('tr', {}, [h('th', { text: 'held-out run' }),
          h('th', { class: 'n', text: 'distance' })].concat(
          METALS.map(function (m) {
            return h('th', { class: 'n', text: m + ' (%)' });
          })))]),
        h('tbody', {}, rows)
      ]),
      h('details', {}, [
        h('summary', {}, [document.createTextNode('all '),
          num(String(held.n_records)),
          document.createTextNode(' held-out run ids')]),
        h('p', { class: 'mono', text: held.groups.held_out.join(', ') })
      ])
    ]));
  }

  function renderAnchors() {
    const host = document.getElementById('l3-anchors');
    host.innerHTML = '';
    const ens = state.data.ensemble;
    if (!ens) return;
    const ids = ens.anchor_dirs || [];
    const block = badgedBlock('L3-anchors', 'badge-disc', BADGE_ARCHIVED);
    block.appendChild(h('h3', { text: 'The archived anchors that ship' }));
    block.appendChild(h('p', {}, [
      document.createTextNode(String(ens.anchor_dirs_note) + ' Each config is '
        + 'the one the run actually used (its sha256 equals the record\'s '
        + 'config_sha256). ') ,
      num(String(ids.length)), document.createTextNode(' of '),
      num(String(ens.groups.archived_anchors.length)),
      document.createTextNode(' archived records have a shipped anchor '
        + 'directory.')
    ]));
    block.appendChild(h('ul', { class: 'tight' }, ids.map(function (id) {
      return h('li', {}, [
        h('code', { text: id }), document.createTextNode('  '),
        h('a', { href: ANCHOR_DIR + id + '/config_used.yaml', text: 'config_used.yaml' }),
        document.createTextNode(' · '),
        h('a', { href: ANCHOR_DIR + id + '/record.json', text: 'record.json' })
      ]);
    })));
    block.appendChild(h('details', {}, [
      h('summary', { text: 'archived records with no shipped anchor directory' }),
      h('p', { class: 'mono', text: ens.groups.archived_anchors.filter(function (id) {
        return ids.indexOf(id) < 0;
      }).join(', ') })
    ]));
    host.appendChild(block);
  }

  function renderPopulations() {
    const host = document.getElementById('l3-populations');
    host.innerHTML = '';
    const block = badgedBlock('L3-populations', 'badge-disc', BADGE_GEOMETRY);
    block.appendChild(h('p', { text: 'The analytic certificate region is a '
      + 'statement over the full envelope as sampled (the independent-marginal '
      + 'Sobol design with its own scale policy), and the engine-validated '
      + 'bracket is a statement over the sampled subspace the frozen grid can '
      + 'represent. They have different axis counts and different population '
      + 'semantics, and no numeric comparison between them is made here. The '
      + 'geometry restriction applies to the bracket only, never to the '
      + 'analytic certificate.' }));
    const g = state.data.ensemble && state.data.ensemble.geometry;
    if (g) {
      block.appendChild(h('ul', { class: 'tight' }, [
        h('li', {}, [document.createTextNode('axes sampled by the analytic '
          + 'screen: '), num(String(g.envelope_axes_sampled_by_the_screen))]),
        h('li', {}, [document.createTextNode('axes of the engine ensemble '
          + 'subspace: '), num(String(g.engine_subspace_axes)),
          document.createTextNode('; dropped certificate axes: '
            + g.certificate_axes_dropped.map(function (d) { return d.id; }).join(', ')
            + ' (flip-rate scores '),
          num(g.certificate_axes_dropped.map(function (d) {
            return fmt(d.score, 3);
          }).join(', ')),
          document.createTextNode(' against a floor of '),
          num(fmt(g.score_floor, 4)), document.createTextNode(')')]),
        h('li', {}, [document.createTextNode('geometry restriction: '),
          num(fmt(100 * g.excluded_fraction_lattice, 4) + ' %'),
          document.createTextNode(' of the (sludge, peat) box is not '
            + 'engine-representable ('),
          num(fmt(100 * g.excluded_by_rule_a, 4) + ' %'),
          document.createTextNode(' by rule (a), '),
          num(fmt(100 * g.excluded_by_parity_b, 4) + ' %'),
          document.createTextNode(' by the parity rule; '),
          num(fmt(100 * g.excluded_fraction_under_the_sampler, 4) + ' %'),
          document.createTextNode(' under the approved sampler). ' + g.rule + ' '
            + g.consequence + ' (source: ' + g.source + ')')])
      ]));
    }
    host.appendChild(block);
  }

  function offlineNotice(where) {
    const info = state.data || {};
    const errs = info.errors || {};
    const mode = info.mode || null;
    const box = h('div', { class: 'callout' });

    if (mode === 'file') {
      box.appendChild(h('strong', { text: 'this page cannot read the archived '
        + 'ensemble payloads from where it was opened' }));
      box.appendChild(h('p', { text: 'The ' + where + ' layer needs '
        + 'data/ensemble.json.gz and data/heldout.json.gz, and browsers refuse '
        + 'to read sibling files from a file:// page (measured in Chrome 154: '
        + 'fetch and XMLHttpRequest both fail; only <script> files load). The '
        + 'exact layer above works anyway, because its three payloads are also '
        + 'shipped in a script-loadable form (data/offline.js).' }));
      box.appendChild(h('p', { text: 'To enable all three layers, serve the '
        + 'folder over HTTP from the repository root, for example: '
        + 'python -m http.server 8000  then open '
        + 'http://localhost:8000/app/index.html' }));
      box.appendChild(h('p', { class: 'note',
        text: 'reported error: ' + (errs.ensemble || errs.small
          || 'no error recorded') }));
    } else {
      /* Served, yet the payload did not load: report what actually happened
       * (a 404, a decode failure, a browser without DecompressionStream),
       * never the file:// explanation, which would be a false diagnosis. */
      box.appendChild(h('strong', { text: 'the ' + where + ' layer could not '
        + 'read its payload' }));
      box.appendChild(h('p', { text: 'This page was served, so a file:// '
        + 'refusal is not the explanation; the recorded failure is below.' }));
      const lines = [];
      if (errs.ensemble) lines.push('archived ensemble: ' + errs.ensemble);
      if (errs.heldout) lines.push('held-out records: ' + errs.heldout);
      if (errs.grids) lines.push('dense grids: ' + errs.grids);
      if (errs.small) lines.push('exact-layer payloads: ' + errs.small);
      box.appendChild(h('ul', { class: 'tight' },
        (lines.length ? lines : ['no error recorded']).map(function (t) {
          return h('li', { class: 'note', text: t });
        })));
      if (info.fallback) {
        box.appendChild(h('p', { text: 'The exact layer above is running from '
          + 'data/offline.js, the byte-identical fallback copy.' }));
      }
      box.appendChild(h('p', { text: 'Check that data/ensemble.json.gz, '
        + 'data/heldout.json.gz and data/grids.json.gz exist next to '
        + 'app/index.html and that the server returns them (a 404 is reported '
        + 'as "HTTP 404"), then reload.' }));
    }
    return box;
  }

  /* ------------------------------------------------------------------ *
   * The audit and the render driver
   * ------------------------------------------------------------------ */

  const PERCENT_RE = /\d(\s?)%/;

  /** The audit, in two parts, both reported in the footer:
   *
   *  1. every rendered statistic is a .num element inside a block carrying a
   *     layer badge (the nearest [data-layer] ancestor owns the badge);
   *  2. no PERCENTAGE string is rendered as free text outside a .num element
   *     -- the check that caught the unbadged percentage in the L2 map title.
   *     Scope: text nodes inside main, excluding <pre> (the user's own point
   *     JSON), <caption>/<summary> (table and block captions) and .cite (the
   *     envelope's own cite text, quoted verbatim). Those exclusions are the
   *     audit's stated scope, not a licence to print results as prose.
   */
  function auditBadges(doc) {
    const nums = doc.querySelectorAll('.num');
    let total = 0, badged = 0;
    const missing = [];
    Array.prototype.forEach.call(nums, function (el) {
      total += 1;
      const section = el.closest('[data-layer]');
      if (section && section.querySelector('.layer-badge')) badged += 1;
      else missing.push(el.textContent.slice(0, 30));
    });

    let orphans = 0;
    const samples = [];
    const main = doc.querySelector('main') || doc.body;
    if (main) {
      const walker = doc.createTreeWalker(main, 4 /* SHOW_TEXT */, null);
      let node;
      while ((node = walker.nextNode())) {
        const text = node.nodeValue || '';
        if (!PERCENT_RE.test(text)) continue;
        const parent = node.parentElement;
        if (!parent) continue;
        if (parent.closest('.num')) continue;
        if (parent.closest('pre, caption, summary, .cite')) continue;
        orphans += 1;
        if (samples.length < 3) samples.push(text.trim().slice(0, 40));
      }
    }
    return { total: total, badged: badged, missing: missing,
             orphans: orphans, orphanSamples: samples };
  }

  function render() {
    if (!state.data) return;
    const mc = document.getElementById('modified-count');
    const mod = modifiedIds();
    mc.innerHTML = '';
    if (mod.length) {
      mc.appendChild(num(String(mod.length)));
      mc.appendChild(document.createTextNode(' of '));
      mc.appendChild(num(String(Object.keys(state.values).length)));
      mc.appendChild(document.createTextNode(
        ' entries are away from their adopted value: ' + mod.join(', ')));
    } else {
      mc.appendChild(document.createTextNode(
        'every entry is at its adopted value.'));
    }
    renderL1();
    state.neighbours = state.data.ensemble
      ? nearest(state.values, state.data.ensemble.records, state.data.envelope,
                K_NEIGHBOURS)
      : null;
    renderL2();
    renderL2b();
    renderL3();
    runAudit();
  }

  /** The audit, run after EVERY render -- including the header counts built
   *  after the first render, which a run-order bug once left uncounted. */
  function runAudit() {
    const a = auditBadges(document);
    state.audit = a;
    const el = document.getElementById('self-audit');
    const clean = a.missing.length === 0 && a.orphans === 0;
    el.className = 'audit ' + (clean ? 'ok' : 'bad');
    el.textContent = 'self-check: ' + a.total + ' rendered statistics '
      + '(.num elements), ' + a.badged + ' inside a layer-badged block; '
      + a.orphans + ' percentage strings outside a .num element'
      + (a.orphans ? ' [' + a.orphanSamples.join(' | ') + ']' : '')
      + (clean ? ' — every displayed statistic carries its layer.'
        : ' — ' + a.missing.length + ' statistic(s) without a badge');
    el.title = 'Audit scope: .num elements (rendered statistics) and '
      + 'percentage strings in body text. Excluded by design: <pre> blocks '
      + '(your own point JSON), captions and summaries, and quoted cite text.';
  }

  function bindReset() {
    document.getElementById('reset-all').addEventListener('click', function () {
      state.values = adoptedValues(state.data.envelope);
      Object.keys(state.rows).forEach(function (id) { state.rows[id](); });
      render();
    });
  }

  function init() {
    const status = document.getElementById('load-status');
    const protocol = typeof location !== 'undefined' ? location.protocol
      : 'http:';
    loadAll(typeof globalThis !== 'undefined' ? globalThis : window, protocol)
      .then(function (data) {
        state.data = data;
        state.horizon = (data.envelope && data.envelope.horizon_d) || 3650;
        state.values = adoptedValues(data.envelope);
        renderControls();
        bindReset();
        bindGridPlane();
        render();
        /* the header counts carry their own badge: they are read from the
         * payloads, and the audit counts them with every other statistic */
        status.innerHTML = '';
        status.appendChild(h('span', { class: 'badge badge-disc layer-badge',
          text: 'PAYLOAD COUNTS (read from the payloads)' }));
        status.appendChild(document.createTextNode(' '));
        if (data.mode === 'file') {
          status.appendChild(document.createTextNode('payloads: file:// mode; '
            + 'the exact layer reads data/offline.js'));
        } else if (data.fallback) {
          status.appendChild(document.createTextNode('payloads: served, but '
            + 'the exact-layer .json files failed (' + (data.errors.small
              || 'error not recorded') + '); the exact layer reads '
            + 'data/offline.js'));
        } else {
          status.appendChild(document.createTextNode('payloads: served '
            + '(fetch, and DecompressionStream for the .gz)'));
        }
        if (data.ensemble) {
          status.appendChild(document.createTextNode('  ·  archive: '));
          status.appendChild(num(String(data.ensemble.n_records)));
          status.appendChild(document.createTextNode(' records'));
        }
        if (data.heldout) {
          status.appendChild(document.createTextNode('  ·  held out: '));
          status.appendChild(num(String(data.heldout.n_records)));
          status.appendChild(document.createTextNode(' records'));
        }
        if (data.grids) {
          const nGrid = Object.keys(data.grids.planes).reduce(function (acc, k) {
            return acc + data.grids.planes[k].n_lattice_points;
          }, 0);
          status.appendChild(document.createTextNode('  ·  dense grids: '));
          status.appendChild(num(String(nGrid)));
          status.appendChild(document.createTextNode(' lattice points'));
        }
        if (data.errors.ensemble) {
          status.appendChild(document.createTextNode('  ·  archive '
            + 'unavailable: ' + data.errors.ensemble));
        }
        if (data.errors.grids) {
          status.appendChild(document.createTextNode('  ·  dense grids '
            + 'unavailable: ' + data.errors.grids));
        }
        status.className = 'status' + (data.ensemble ? '' : ' err');
        /* the status counts were added AFTER render(); audit again so the
         * header numbers are counted like every other statistic */
        runAudit();
        const gz = document.querySelector('.gz-note');
        if (gz) {
          gz.textContent = typeof DecompressionStream === 'function'
            ? 'gzip, decompressed in the browser with DecompressionStream'
            : 'DecompressionStream unavailable in this browser';
        }
      })
      .catch(function (err) {
        status.className = 'status err';
        status.textContent = 'the payloads could not be loaded: '
          + ((err && err.message) || err) + ' — open the app from a '
          + 'served copy of the repository (see README.md).';
        const host = document.getElementById('l2-status');
        if (host) host.appendChild(offlineNotice('interpolated'));
      });
  }

  if (browser) {
    if (document.readyState === 'loading') {
      document.addEventListener('DOMContentLoaded', init);
    } else { init(); }
  }

  /* The pure API, for the Node harness and for browser use. */
  return {
    METALS: METALS,
    REGIME_EDGES: REGIME_EDGES,
    PAYLOAD_PATHS: PAYLOAD_PATHS,
    K_NEIGHBOURS: K_NEIGHBOURS,
    REPORT_PATH: REPORT_PATH,
    ANCHOR_DIR: ANCHOR_DIR,
    GROUPS: GROUPS,
    CONTAINMENT: CONTAINMENT,
    REGIME_COLOUR: REGIME_COLOUR,
    fmt: fmt,
    layerSums: layerSums,
    wSupply: wSupply,
    wAdv: wAdv,
    certificate: certificate,
    boundaryKd: boundaryKd,
    unitCoord: unitCoord,
    numericAxes: numericAxes,
    recordDistance: recordDistance,
    fmtPct: fmtPct,
    nearest: nearest,
    bracket: bracket,
    icPredict: icPredict,
    direction: direction,
    insideRange: insideRange,
    loadMode: loadMode,
    gridPlanes: gridPlanes,
    gridPlaneTitle: gridPlaneTitle,
    gridPointAt: gridPointAt,
    gridSnapAxis: gridSnapAxis,
    gridSnap: gridSnap
  };
});
