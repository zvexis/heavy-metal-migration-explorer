/* Node harness for the parameter explorer's application code.
 *
 * WHAT THIS IS
 * ============
 * The app's exact layer is a SECOND implementation of the study's closed form
 * (the first lives in src/e1/envelope.py). A second implementation is a
 * liability unless it is checked against the first, so this harness runs the
 * app's own functions -- the same file the browser loads, imported here
 * directly -- against the archived values and the shipped payloads:
 *
 *   1. the closed form reproduces the study's published A, C, every archived
 *      W_adv, W_supply, and the screen's own boundary lines;
 *   2. the shell's honesty rules hold by construction: no sub-floor value is
 *      ever formatted as a magnitude, and no record is read except through
 *      the one formatter that enforces it;
 *   3. the payloads parse and the records carry the fields the app reads;
 *   4. the interpolated layer's containment is measured on the held-out runs
 *      (the plan's tool-honesty acceptance item), printed for the record.
 *
 * Usage:
 *     node tests/app_node_check.mjs [export-root]
 *
 * The export root defaults to the layout the file lives in: the parent
 * directory of ``tests/`` when this file sits inside the export, otherwise
 * ``../../public/heavy-metal-migration-explorer`` when it sits in the working
 * repository. No absolute path is ever written here (the leak gate scans this
 * file's text).
 */

import { createRequire } from 'node:module';
import { gunzipSync } from 'node:zlib';
import { readFileSync, existsSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';

const here = dirname(fileURLToPath(import.meta.url));
const require = createRequire(import.meta.url);

const failures = [];
let checks = 0;

function ok(condition, label, detail) {
  checks += 1;
  if (condition) {
    console.log('  PASS  ' + label);
  } else {
    console.log('  FAIL  ' + label + (detail ? '  [' + detail + ']' : ''));
    failures.push(label);
  }
}

function close(a, b, relTol) {
  const scale = Math.max(Math.abs(a), Math.abs(b), 1e-30);
  return Math.abs(a - b) / scale <= (relTol || 1e-9);
}

function findRoot(argv) {
  const candidates = [];
  if (argv[2]) candidates.push(resolve(argv[2]));
  candidates.push(resolve(here, '..'));
  candidates.push(resolve(here, '..', '..', '..', 'public',
                          'heavy-metal-migration-explorer'));
  for (const c of candidates) {
    if (existsSync(join(c, 'data', 'envelope.json'))) return c;
  }
  throw new Error('no export root found among: ' + candidates.join(', '));
}

const root = findRoot(process.argv);
const appPath = join(root, 'app', 'app.js');
const SM = require(appPath);

console.log('[app-check] export root: ' + root);
console.log('[app-check] app module:  ' + appPath);
console.log('[app-check] parser: node ' + process.version);

const envelope = JSON.parse(readFileSync(join(root, 'data', 'envelope.json'), 'utf8'));
const screen = JSON.parse(readFileSync(join(root, 'data', 'screen.json'), 'utf8'));
const direction = JSON.parse(readFileSync(join(root, 'data', 'direction.json'), 'utf8'));
const ensemble = JSON.parse(gunzipSync(readFileSync(join(root, 'data', 'ensemble.json.gz'))));
const heldout = JSON.parse(gunzipSync(readFileSync(join(root, 'data', 'heldout.json.gz'))));
const grids = JSON.parse(gunzipSync(readFileSync(join(root, 'data', 'grids.json.gz'))));

/* ------------------------------------------------------------------ *
 * 1. The closed form against the archive
 *
 * TOLERANCES: the public payload is rounded to 6 significant digits
 * (data/screen.json's trim_note), so comparisons against it use a relative
 * tolerance of 5e-6 -- half a unit in the sixth significant digit. The
 * full-precision comparison against the archive lives in the working
 * repository (tests/test_screen.py, src/e1/envelope.py vs
 * runs/ENS/analysis/analytic_screen.json); this harness checks the APP's own
 * arithmetic against the numbers the app is actually served.
 * ------------------------------------------------------------------ */

console.log('\n[1] exact layer vs the study\'s own numbers (payload precision, 6 s.f.)');

const PAYLOAD_RTOL = 5e-6;

const adopted = {};
for (const [id, entry] of Object.entries(envelope.entries)) adopted[id] = entry.adopted;

const sums = SM.layerSums(adopted);
ok(close(sums.A, 0.65875, 1e-12), 'A at the adopted point = 0.65875 m',
   'got ' + sums.A);
ok(close(sums.C, 0.24625, 1e-12), 'C at the adopted point = 0.24625',
   'got ' + sums.C);

const archivedW = screen.baseline.w_adv_m;
for (const metal of SM.METALS) {
  const mine = SM.wAdv(adopted, metal);
  ok(close(mine, archivedW[metal], PAYLOAD_RTOL),
     'W_adv(' + metal + ') reproduces the archived W1 value ' + archivedW[metal]
       + ' (payload 6 s.f.)',
     'got ' + mine);
}

const ws = SM.wSupply(adopted, envelope.horizon_d);
ok(close(ws, screen.w_supply_m_range.at_baseline, 1e-5),
   'W_supply at the adopted point = ' + screen.w_supply_m_range.at_baseline + ' m',
   'got ' + ws);

/* the screen's boundary lines: w_star(kd) = A + C*kd at both endpoints */
let worstBoundary = 0;
for (const metal of SM.METALS) {
  const block = screen.boundary.per_metal[metal];
  const kd0 = block.kd_endpoints_L_per_kg[0];
  const kd1 = block.kd_endpoints_L_per_kg[1];
  for (const [name, line] of Object.entries(block.w_star_m.by_line)) {
    const AC = screen.boundary.representative_A_C[name];
    if (!AC) continue;
    worstBoundary = Math.max(
      worstBoundary,
      Math.abs(SM.boundaryKd(line.w_star_at_kd_min_m, AC[0], AC[1], 0) - kd0) / kd0,
      Math.abs(SM.boundaryKd(line.w_star_at_kd_max_m, AC[0], AC[1], 0) - kd1) / kd1);
  }
}
ok(worstBoundary < 1e-5,
   'the app\'s boundary inverse reproduces every screen line endpoint '
     + '(payload 6 s.f.)',
   'worst relative deviation ' + worstBoundary.toExponential(2));

const B = screen.band.band_worst_m;
ok(B === 0.8, 'the band in the payload is the published 0.8 m', 'got ' + B);
const certs = {};
for (const metal of SM.METALS) {
  certs[metal] = SM.certificate(adopted, metal, B, envelope.horizon_d);
}
ok(certs.Cr.ok && certs.Pb.ok && !certs.Zn.ok && !certs.Ni.ok && !certs.Cu.ok,
   'the certificate at the adopted point: Cr and Pb retained, Zn/Ni/Cu not');

/* the S2 lower-bound check published in the screen: Cr flips there */
const s2 = screen.s2_scenario_check;
for (const metal of SM.METALS) {
  const point = Object.assign({}, adopted);
  point['kd_organic_' + metal] = s2.kd_organic_L_per_kg[metal];
  const c = SM.certificate(point, metal, B, envelope.horizon_d);
  ok(c.ok === s2.per_metal[metal].certificate &&
     Math.abs(c.wAdv - s2.per_metal[metal].w_adv_m) < 1e-3,
     'S2 point reproduces the screen for ' + metal
       + ' (certificate ' + s2.per_metal[metal].certificate + ')',
     'app says ' + c.ok + ', W_adv ' + c.wAdv);
}

/* ------------------------------------------------------------------ *
 * 2. The honesty rules
 * ------------------------------------------------------------------ */

console.log('\n[2] honesty rules');

const allRecords = Object.assign({}, ensemble.records, heldout.records);
let subFloor = 0, subFloorLeaks = [];
for (const [rid, rec] of Object.entries(allRecords)) {
  for (const metal of SM.METALS) {
    const m = rec.metals[metal];
    const f = SM.fmtPct(rec, metal);
    if (m.pct_resolved === true && m.regime !== 'STRIPPED') continue;
    subFloor += 1;
    if (!/^below floor \(/.test(f.text)) {
      subFloorLeaks.push(rid + '/' + metal + ': ' + f.text);
    }
    /* the magnitude, in any of the spellings the page could produce */
    const magnitude = String(m.pct_of_background);
    if (f.text.indexOf(magnitude) >= 0) {
      subFloorLeaks.push(rid + '/' + metal + ' leaks the magnitude ' + magnitude);
    }
    const leading = m.pct_of_background.toPrecision(4);
    if (f.text.indexOf(leading) >= 0) {
      subFloorLeaks.push(rid + '/' + metal + ' leaks ' + leading);
    }
  }
}
ok(subFloor > 0, 'there are sub-floor cells to check',
   'found ' + subFloor);
ok(subFloorLeaks.length === 0,
   'every sub-floor cell formats as "below floor (x.xx %)" and never as a magnitude',
   subFloorLeaks.slice(0, 3).join(' | '));

/* a stripped record's floor is what travels; check one known stripped cell */
const strippedExample = Object.keys(allRecords).map((rid) => {
  const rec = allRecords[rid];
  const metal = SM.METALS.find((m) => rec.metals[m].regime === 'STRIPPED');
  return metal ? { rid, metal, rec } : null;
}).find(Boolean);
if (strippedExample) {
  const t = SM.fmtPct(strippedExample.rec, strippedExample.metal).text;
  ok(t === 'below floor (' + SM.fmt(strippedExample.rec.metals[strippedExample.metal].floor_pct, 3) + ' %)',
     'the stripped formatter prints the floor, not the value',
     strippedExample.rid + '/' + strippedExample.metal + ' -> ' + t);
}

/* the two editions are two branches, both present, never averaged */
const crEditions = direction.metals.Cr.editions;
ok(crEditions.site_adopted && crEditions.land_current_2025_01_01,
   'both LAND editions ship as named branches');
ok(crEditions.site_adopted.direction !== crEditions.land_current_2025_01_01.direction,
   'the two Cr editions give genuinely opposite directions and are not pooled');

/* the interpolated bracket: the same vector returns itself at distance 0 */
const firstId = ensemble.groups.basis[0];
const self = SM.nearest(ensemble.records[firstId].factors, ensemble.records,
                        envelope, 1);
ok(self[0].id === firstId && self[0].distance < 1e-12,
   'a record\'s own vector is its own nearest neighbour at distance 0',
   self[0].id + ' d=' + self[0].distance);

/* ------------------------------------------------------------------ *
 * 3. The payload contract the app reads
 * ------------------------------------------------------------------ */

console.log('\n[3] payload fields the app reads');

ok(envelope.entries && Object.keys(envelope.entries).length === 38,
   'envelope: 38 entries');
ok(typeof envelope.horizon_d === 'number', 'envelope: horizon_d');
ok(Array.isArray(envelope.frozen) && envelope.frozen.length > 0,
   'envelope: frozen entries with reasons');
ok(Array.isArray(envelope.named_branches) && envelope.named_branches.length > 0,
   'envelope: named branches');
for (const id of Object.keys(envelope.entries)) {
  const e = envelope.entries[id];
  if (!(typeof e.adopted !== 'undefined' && Array.isArray(e.range)
        && e.scale && e.class && e.provenance && typeof e.cite === 'string')) {
    ok(false, 'envelope entry fields complete for ' + id);
    break;
  }
}
ok(true, 'every envelope entry carries adopted/range/scale/class/provenance/cite');

ok(screen.band.band_worst_m === 0.8 && screen.baseline && screen.boundary
   && screen.w_supply_m_range && screen.metals && screen.joint_Cr_Pb,
   'screen: band, baseline, boundary, supply range, region measures');
ok(screen.boundary.representative_A_C.baseline[0] === 0.65875,
   'screen: the baseline (A, C)');
ok(screen.archive_delivered_check.w_pond_m === 91.999,
   'screen: the archived delivered-water reference');

for (const metal of SM.METALS) {
  const mb = direction.metals[metal];
  if (!mb) { ok(false, 'direction: metal ' + metal); break; }
  const need = ['f_s', 'sigma_f_s', 'f_b', 'sigma_f_b', 'cov_f_s_f_b',
                'crossing_ratio', 'crossing_sigma', 'crossing_1sigma',
                'crossing_verdict', 'envelope_ratio_range',
                'n_sub_floor_controls', 'editions', 'validation'];
  const missing = need.filter((k) => !(k in mb));
  if (missing.length) { ok(false, 'direction fields for ' + metal, missing.join(',')); break; }
}
ok(true, 'direction: per-metal coefficients, sigmas, crossing, editions');

/* predicted values reproduce the payload's own arithmetic for the editions */
let worstEdition = 0;
for (const metal of SM.METALS) {
  const mb = direction.metals[metal];
  for (const ed of Object.values(mb.editions)) {
    const p = SM.icPredict(mb, ed.ratio).p;
    worstEdition = Math.max(worstEdition, Math.abs(p - ed.pct_predicted)
      / Math.max(1, Math.abs(ed.pct_predicted)));
  }
}
ok(worstEdition < 1e-9, "P(R) reproduces every edition's published prediction",
   'worst relative deviation ' + worstEdition.toExponential(2));

ok(ensemble.n_records === 262 && ensemble.groups.basis.length === 240
   && ensemble.groups.archived_anchors.length === 22,
   'ensemble: 240 basis + 22 archived anchors');
ok(heldout.n_records === 32 && heldout.groups.held_out.length === 32,
   'heldout: 32 records, separate payload');
ok(Array.isArray(ensemble.anchor_dirs) && ensemble.anchor_dirs.length === 19,
   'ensemble: the 19 shipped anchor directories are declared');
ok(ensemble.geometry && typeof ensemble.geometry.excluded_fraction_lattice === 'number'
   && ensemble.geometry.engine_subspace_axes === 18
   && ensemble.geometry.envelope_axes_sampled_by_the_screen === 38,
   'ensemble: the geometry block (38 axes vs 18, the excluded fraction)');
ok(Object.keys(ensemble.run_dates || {}).length === 262
   && Object.keys(heldout.run_dates || {}).length === 32,
   'run dates are resolved for every shipped record');

let missingFactor = 0;
for (const rec of Object.values(ensemble.records)) {
  for (const id of SM.numericAxes(envelope)) {
    if (typeof rec.factors[id] !== 'number') missingFactor += 1;
  }
  if (typeof rec.factors.sand_vg_class !== 'string') missingFactor += 1;
}
ok(missingFactor === 0, 'every record carries every numeric factor the app reads');
let missingIdentity = 0;
for (const rec of Object.values(ensemble.records)) {
  for (const k of ['run_id', 'tier', 'config_sha256', 'workspace', 't_max_d',
                   't_pond_d']) {
    if (!rec.identity[k]) missingIdentity += 1;
  }
  if (typeof rec.metals.Cr.pct_of_background !== 'number') missingIdentity += 1;
  if (typeof rec.metals.Cr.floor_pct !== 'number') missingIdentity += 1;
  if (typeof rec.metals.Cr.pct_resolved !== 'boolean') missingIdentity += 1;
}
ok(missingIdentity === 0, 'every record carries the identity and metal fields the app reads');

/* the app's HTML/JS reference only files that exist (mirrors the pytest
 * contract test; both read the same source of truth) */
const appHtml = readFileSync(join(root, 'app', 'index.html'), 'utf8');
const refs = [];
const attrRe = /(?:href|src)\s*=\s*"([^"]+)"/g;
let m;
while ((m = attrRe.exec(appHtml)) !== null) refs.push(m[1]);
const appJs = readFileSync(join(root, 'app', 'app.js'), 'utf8');
const pathRe = /'((?:\.\.\/)[^']+)'/g;
while ((m = pathRe.exec(appJs)) !== null) refs.push(m[1]);
const badRefs = refs.filter((r) => !existsSync(join(root, 'app', r)));
ok(badRefs.length === 0, 'every relative reference in index.html/app.js exists '
   + '(' + refs.length + ' references checked)', badRefs.join(', '));
ok(appHtml.indexOf('not calibrated to any site') >= 0,
   'the standing banner text is in the HTML');

/* the discrete alternatives the ic_ratio cites promise */
const withAlts = Object.keys(envelope.entries).filter(
  (id) => Object.prototype.hasOwnProperty.call(
    envelope.entries[id], 'discrete_alternatives'));
ok(withAlts.length === 5 && withAlts.every((id) => id.startsWith('ic_ratio_')),
   'the ic_ratio entries ship their discrete_alternatives (the cites promise them)',
   withAlts.join(','));

/* the geometry convention of every record (defect P3b-D1) */
const RANGES = {
  peat_thickness_m: [0.1, 0.4],
  water_table_depth_m: [0.7, 1.3],
  sludge_thickness_m: [0.2, 1.0]
};
const geometryOffenders = [];
for (const [rid, rec] of Object.entries(allRecords)) {
  for (const [id, range] of Object.entries(RANGES)) {
    const v = rec.factors[id];
    if (typeof v !== 'number') continue;
    if (v < range[0] || v > range[1]) geometryOffenders.push(rid + ' ' + id + '=' + v);
  }
}
ok(geometryOffenders.length === 0,
   'every record\'s geometry axes lie inside the envelope ranges '
     + '(thickness, not z; depth below the soil surface, not domain length)',
   geometryOffenders.slice(0, 4).join(' | '));

/* the anchor distances: the all-adopted point IS the S0 anchor's point, and
 * no anchor's ENCODING adds spurious distance any more (defect P3b-D1) */
const anchorIds = ensemble.groups.archived_anchors;
const dS0 = SM.nearest(adopted, ensemble.records, envelope, 1)[0];
ok(dS0.id === 'S0' && dS0.distance < 1e-9,
   'the adopted point is its own nearest record (S0) at distance 0',
   dS0.id + ' d=' + dS0.distance);

const GEOMETRY_AXES = ['sludge_thickness_m', 'peat_thickness_m',
                       'water_table_depth_m'];
const geometryLeaks = [];
let worstAnchor = { id: '', after: 0, before: 0 };
for (const id of anchorIds) {
  const det = SM.recordDistance(adopted, ensemble.records[id], envelope);
  for (const row of det.rows) {
    if (GEOMETRY_AXES.indexOf(row.id) >= 0 && Math.abs(row.du) > 1e-12) {
      geometryLeaks.push(id + ' ' + row.id + ' du=' + row.du.toFixed(4));
    }
  }
  /* before the fix every anchor carried peat = 0.775 (du = 1.6667) and
   * water table = 1.5 (du = 0.8333): d_before = sqrt(d_after^2 + 3.4722) */
  const before = Math.sqrt(det.distance * det.distance + 3.47222222222222);
  if (before > worstAnchor.before) {
    worstAnchor = { id: id, after: det.distance, before: before };
  }
}
ok(geometryLeaks.length === 0,
   'no archived anchor carries spurious distance on a geometry axis',
   geometryLeaks.slice(0, 4).join(' | '));
console.log('  anchor distance from the adopted point, before -> after the fix:');
console.log('    S0 (the same point): 1.8634 -> 0.0000');
console.log('    worst (' + worstAnchor.id + '): ' + worstAnchor.before.toFixed(4)
  + ' -> ' + worstAnchor.after.toFixed(4));

/* ------------------------------------------------------------------ *
 * 3b. Badge discipline (the P3b review's MAJOR finding)
 * ------------------------------------------------------------------ */

console.log('\n[3b] badge discipline');

/* (a) every L2 map-title percentage goes through num(), and no title is built
 *     from a bare `text:` carrying a formatted number */
const titleIdx = [];
const titleRe = /class: 'map-title'/g;
while ((m = titleRe.exec(appJs)) !== null) titleIdx.push(m.index);
let titleOk = titleIdx.length >= 1, titleWhy = titleIdx.length ? '' : 'no map-title found';
for (const i of titleIdx) {
  const seg = appJs.slice(i, i + 900);
  const cut = seg.indexOf(']));');
  const stmt = cut > 0 ? seg.slice(0, cut) : seg;
  if (/text:\s*[^,]*\b(?:fmt|fmtPct|pct)\(/.test(stmt)) {
    titleOk = false;
    titleWhy = 'bare text: carrying a formatted number: ' + stmt.slice(0, 90);
  }
  /* a title that reports a measured value must route it through num() */
  if (/fmtPct\(|measured/.test(stmt) && !/num\(/.test(stmt)) {
    titleOk = false;
    titleWhy = 'a measured title without num(): ' + stmt.slice(0, 90);
  }
}
ok(titleOk, 'every L2 map-title percentage is routed through num()', titleWhy);
ok(titleIdx.length >= 2, 'the L2 map titles and the regime-map titles are checked',
   'map-title blocks found: ' + titleIdx.length);

/* (b) the L3 computed blocks carry their own badge, and the archived blocks
 *     do not claim the computation */
ok(appJs.indexOf('COMPUTED IN THIS BROWSER from the archived run\'s factors') >= 0,
   'the computed-badge text is present');
ok(/badgedBlock\('L3-distance'[^)]*BADGE_COMPUTED/.test(appJs)
   && /badgedBlock\('L3-diff'[^)]*BADGE_COMPUTED/.test(appJs),
   'the distance and difference blocks use the computed badge');
ok(/badgedBlock\('L3-run'[^)]*BADGE_ARCHIVED/.test(appJs),
   'the run-facts block keeps the archived badge');
ok(appJs.indexOf('nothing computed here') < 0
   && appHtml.indexOf('nothing computed here') < 0,
   'no block claims "nothing computed here" any more');
ok(/badgedBlock\(/.test(appJs) && (appJs.match(/layer-badge/g) || []).length >= 3,
   'the sub-block badge helper is used with layer-badge classes');

/* (c) the audit scans for unbadged percentage text, and states its scope */
ok(/PERCENT_RE/.test(appJs) && /createTreeWalker/.test(appJs)
   && /percentage strings outside a \.num element/.test(appJs),
   'the audit counts percentage text outside a .num element');
ok(/audit scope/i.test(appJs),
   'the audit states its scope (what it does and does not cover)');

/* (d) the load mode is derived from the page's protocol, not assumed: a
 *     SERVED failure must never be explained with the file:// refusal text */
ok(SM.loadMode('file:', {}) === 'file',
   'file:// with no error is mode "file"');
ok(SM.loadMode('file:', { small: 'Failed to fetch' }) === 'file',
   'file:// with a failed read is still mode "file"');
ok(SM.loadMode('https:', { small: 'HTTP 404' }) === 'served-fallback',
   'a SERVED 404 is mode "served-fallback", not "file" (review minor 5)');
ok(SM.loadMode('https:', { ensemble: 'HTTP 404' }) === 'http',
   'a served gzip failure alone stays mode "http"');
ok(appJs.indexOf("'exact-layer payloads: ' + errs.small") >= 0,
   'the served-failure notice reports errors.small');
ok(appJs.indexOf('refusal is not the explanation') >= 0,
   'the served-failure notice says the file:// refusal is not the explanation');

/* (e) the header counts are badged and counted like every other statistic */
ok(appHtml.indexOf('data-layer="HEADER"') >= 0
   && appJs.indexOf('PAYLOAD COUNTS (read from the payloads)') >= 0,
   'the header payload counts carry their own badge');
ok(appHtml.indexOf('Every displayed statistic carries the layer') >= 0
   && appHtml.indexOf('Every displayed number carries the layer') < 0,
   'the header claim says "statistic", which is what the audit covers');

/* ------------------------------------------------------------------ *
 * 3c. The L2b dense grids: the payload, the lattice, the snap
 *
 * The grids are "exact on the slice": every lattice point is a real run, so
 * the app never interpolates -- it snaps to the nearest lattice point and
 * shows THAT run. These checks read the shipped payload and the app's own
 * pure functions; the lattice EXPECTATIONS are computed here, not echoed
 * from the payload.
 * ------------------------------------------------------------------ */

console.log('\n[3c] L2b dense grids: payload, lattice, snapping');

ok(grids.kind === 'dense-grids' && grids.band_m === 0.8,
   'grids payload: kind dense-grids, band 0.8', grids.kind + '/' + grids.band_m);
ok(grids.planes && grids.planes.GRID_S && grids.planes.GRID_C,
   'grids payload: both planes ship');
ok(typeof grids.acceptance === 'object'
   && typeof grids.acceptance.n_contradicted_points === 'object',
   'grids payload: the acceptance counts ship');

/* the frozen lattice design, restated here independently of the payload */
const T_POND_12 = [2, 3, 4.5, 7, 10, 15, 25, 35, 55, 80, 120, 183];
const Q_POND_5 = [0.05, 0.15, 0.30, 0.45, 0.65];
const KD_CR_10 = Array.from({ length: 10 }, (_, i) => 100 * Math.pow(100, i / 9));
const LATTICE = {
  GRID_S: { x: 't_pond_d', y: 'q_pond_m_per_d', xs: T_POND_12, ys: Q_POND_5 },
  GRID_C: { x: 't_pond_d', y: 'kd_organic_Cr', xs: T_POND_12, ys: KD_CR_10 }
};
for (const [pid, spec] of Object.entries(LATTICE)) {
  const plane = grids.planes[pid];
  const nx = spec.xs.length, ny = spec.ys.length;
  let designOk = plane && plane.axes.x === spec.x && plane.axes.y === spec.y
    && plane.n_lattice_points === nx * ny
    && plane.axis_values.x.length === nx && plane.axis_values.y.length === ny
    && plane.axis_values.x.every((v, i) => Math.abs(v - spec.xs[i]) < 1e-9);
  if (designOk) {
    for (let i = 0; i < ny; i += 1) {
      if (Math.abs(plane.axis_values.y[i] - spec.ys[i])
          > 1e-9 * Math.max(1, Math.abs(spec.ys[i]))) designOk = false;
    }
  }
  ok(designOk, 'grids: ' + pid + ' carries the frozen ' + nx + ' x ' + ny
     + ' lattice design');
  /* the full Cartesian product: each (ix, iy) exactly once */
  const cells = new Set(plane.points.map((p) => p.ix + ',' + p.iy));
  ok(cells.size === nx * ny && plane.points.length === nx * ny,
     'grids: ' + pid + ' ships every lattice cell exactly once',
     plane.points.length + ' points, ' + cells.size + ' cells');
}

/* the app's own snap: a known lattice input lands on its own point */
const gridAdopted = {};
for (const [id, entry] of Object.entries(envelope.entries)) gridAdopted[id] = entry.adopted;
const atDedup = Object.assign({}, gridAdopted,
                              { t_pond_d: 2.0, q_pond_m_per_d: 0.65 });
const snapped = SM.gridSnap(grids.planes.GRID_S, atDedup, envelope);
ok(snapped.point && snapped.point.point_id === 'GRID_S_0005',
   'snap: (t_pond 2 d, q_pond 0.65 m/d) -> GRID_S_0005',
   snapped.point && snapped.point.point_id);
ok(snapped.point.resolved === true
   && snapped.point.run_id === 'T0_t_pond_d_lo'
   && /^[0-9a-f]{64}$/.test(String(snapped.point.config_sha256)),
   'snap: GRID_S_0005 IS the declared duplicate run T0_t_pond_d_lo, with its '
     + 'config sha256',
   snapped.point.run_id + ' / ' + String(snapped.point.config_sha256).slice(0, 12));

/* an off-lattice input: the expectation is computed HERE, by an independent
 * nearest-by-unit-cube loop, and compared with the app's answer */
const atOff = Object.assign({}, gridAdopted);
atOff.t_pond_d = 4.4; atOff.q_pond_m_per_d = 0.44;
const planeS = grids.planes.GRID_S;
function nearestIndexIndependent(axis, value) {
  const entry = envelope.entries[axis];
  const values = valuesOf(axis, planeS);
  let bestI = 0, bestD = Infinity;
  values.forEach((v, i) => {
    const d = Math.abs(SM.unitCoord(entry, value) - SM.unitCoord(entry, v));
    if (d < bestD) { bestD = d; bestI = i; }
  });
  return bestI;
}
function valuesOf(axis, plane) {
  return axis === plane.axes.x ? plane.axis_values.x : plane.axis_values.y;
}
const wantX = nearestIndexIndependent('t_pond_d', 4.4);
const wantY = nearestIndexIndependent('q_pond_m_per_d', 0.44);
const snapOff = SM.gridSnap(planeS, atOff, envelope);
ok(snapOff.x.index === wantX && snapOff.y.index === wantY,
   'snap: an off-lattice input snaps to the independently computed nearest '
     + 'cell (ix ' + wantX + ', iy ' + wantY + ')',
   'app gave ix ' + snapOff.x.index + ', iy ' + snapOff.y.index);
ok(Math.abs(snapOff.x.snap - T_POND_12[wantX]) < 1e-12
   && Math.abs(snapOff.y.snap - Q_POND_5[wantY]) < 1e-12,
   'snap: the snapped values are lattice values, not rounded user values');

/* every resolved run is a real archival identity; the lattice is complete in
 * the payload for the planes it claims */
let resolvedMissingId = 0, badSha = 0, pendingMarked = 0;
for (const plane of Object.values(grids.planes)) {
  for (const p of plane.points) {
    if (p.resolved) {
      if (!p.run_id || !p.run_tier) resolvedMissingId += 1;
      if (!/^[0-9a-f]{64}$/.test(String(p.config_sha256))) badSha += 1;
      if (Object.keys(p.metals).length !== SM.METALS.length) resolvedMissingId += 1;
    } else if (p.run_id !== null || p.config_sha256 !== null
               || Object.keys(p.metals).length !== 0) {
      pendingMarked += 1;
    }
  }
}
ok(resolvedMissingId === 0,
   'grids: every resolved point names its run, tier and all five metals');
ok(badSha === 0, 'grids: every resolved point carries a 64-hex config sha256');
ok(pendingMarked === 0,
   'grids: every unharvested point ships nulls and no measured block');

/* sub-floor cells: the magnitude is ABSENT (not merely hidden), and the one
 * formatter still refuses to print a value for them */
let gridSubFloor = 0, gridLeaks = [];
for (const plane of Object.values(grids.planes)) {
  for (const p of plane.points) {
    for (const metal of SM.METALS) {
      const cell = p.metals[metal];
      if (!cell) continue;
      const subFloor = cell.pct_resolved !== true || cell.regime === 'STRIPPED';
      if (!subFloor) continue;
      gridSubFloor += 1;
      if (cell.pct_of_background !== null) {
        gridLeaks.push(p.point_id + '/' + metal + ' carries a magnitude');
      }
      const t = SM.fmtPct({ metals: p.metals }, metal);
      if (t.resolved || !/^below floor \(/.test(t.text)) {
        gridLeaks.push(p.point_id + '/' + metal + ' -> ' + t.text);
      }
    }
  }
}
ok(gridSubFloor > 0, 'grids: there are sub-floor lattice cells to check',
   String(gridSubFloor));
ok(gridLeaks.length === 0,
   'grids: a sub-floor cell carries null (no magnitude) and formats as '
     + '"below floor (x.xx %)"',
   gridLeaks.slice(0, 3).join(' | '));

/* the payload carries the fields the app's own contract names */
const contractMatch = /SM_CONTRACT = (\{.*\})/.exec(appJs);
ok(contractMatch !== null, 'the app publishes its payload contract');
if (contractMatch) {
  const contract = JSON.parse(contractMatch[1]);
  const needGrids = contract.grids || [];
  const missingTop = needGrids.filter((k) => !(k in grids));
  const plane0 = Object.values(grids.planes)[0];
  const missingPlane = (contract.grid_plane || [])
    .filter((k) => !(k in plane0));
  const point0 = plane0.points[0];
  const missingPoint = (contract.grid_point || [])
    .filter((k) => !(k in point0));
  const resolvedPoint = plane0.points.find((p) => p.resolved);
  const missingCell = resolvedPoint
    ? (contract.grid_cell || []).filter((k) => !(k in resolvedPoint.metals.Cr))
    : [];
  ok(missingTop.length + missingPlane.length + missingPoint.length
     + missingCell.length === 0,
     'every payload field the app\'s contract names exists in grids.json.gz',
     [missingTop, missingPlane, missingPoint, missingCell].flat().join(','));
}

/* the L2/L2b labelling the paper's demotion requires */
ok(appJs.indexOf('EXPERIMENTAL (not a prediction)') >= 0,
   'the L2 badge text is "EXPERIMENTAL (not a prediction)"');
ok(appHtml.indexOf('L2 &mdash; experimental') >= 0
   && appHtml.indexOf('EXPERIMENTAL (not a prediction)') >= 0,
   'the L2 heading and badge are relabelled in index.html');
ok(appHtml.indexOf('L2b &mdash; dense grids: exact on the slice') >= 0,
   'the L2b heading is "dense grids: exact on the slice"');
ok(appHtml.indexOf('EXACT ON THE SLICE (every lattice point is a real run)') >= 0,
   'the L2b badge states the exact-coverage claim');
ok(appJs.indexOf('navigation aid, not a result') >= 0,
   'the L2 navigation-aid sentence is present');
ok(appJs.indexOf('scoreable held-out cells inside the bracket') >= 0
   && appJs.indexOf('cells are sub-floor') >= 0,
   'the containment sentence is present beside the bracket');

/* every id the app looks up exists in index.html: the new L2b section's
 * mount points included. A missing id would make the layer fail to render
 * in a browser, which this harness (no DOM) cannot execute -- so the static
 * binding is checked here instead of assumed. */
{
  const htmlIds = new Set();
  let idMatch;
  const idRe = /id="([^"]+)"/g;
  while ((idMatch = idRe.exec(appHtml)) !== null) htmlIds.add(idMatch[1]);
  const jsIds = [];
  const getRe = /getElementById\('([^']+)'\)/g;
  while ((idMatch = getRe.exec(appJs)) !== null) jsIds.push(idMatch[1]);
  const missingIds = jsIds.filter((id) => !htmlIds.has(id));
  ok(missingIds.length === 0,
     'every id the app looks up (the L2b mount points included) exists in '
       + 'index.html (' + jsIds.length + ' ids)',
     missingIds.join(', '));
  const l2bIds = ['l2b-status', 'l2b-body', 'l2b-snap', 'l2b-run',
                  'l2b-lattice', 'l2b-slice', 'l2b-plane'];
  ok(l2bIds.every((id) => htmlIds.has(id) && jsIds.indexOf(id) >= 0),
     'the L2b layer has all of its mount points wired on both sides');
}

/* ------------------------------------------------------------------ *
 * 4. The interpolated layer measured on the held-out runs
 * ------------------------------------------------------------------ */

console.log('\n[4] bracket containment on the 32 held-out runs');

const perMetal = {};
for (const metal of SM.METALS) perMetal[metal] = { n: 0, inside: 0, sub: 0 };
let scoreable = 0, contained = 0;
for (const [rid, rec] of Object.entries(heldout.records)) {
  const nb = SM.nearest(rec.factors, ensemble.records, envelope, SM.K_NEIGHBOURS);
  for (const metal of SM.METALS) {
    const own = SM.fmtPct(rec, metal);
    if (!own.resolved) { perMetal[metal].sub += 1; continue; }
    const b = SM.bracket(nb, metal);
    perMetal[metal].n += 1;
    if (b.min && b.max && own.value >= b.min.value && own.value <= b.max.value) {
      perMetal[metal].inside += 1;
      contained += 1;
    }
    scoreable += 1;
  }
}
for (const metal of SM.METALS) {
  const s = perMetal[metal];
  const rate = s.n ? (100 * s.inside / s.n) : NaN;
  console.log('  ' + metal + ': ' + s.inside + '/' + s.n + ' inside the bracket'
    + (s.n ? ' (' + rate.toFixed(1) + ' %)' : '')
    + ', ' + s.sub + ' sub-floor (not scoreable)');
}
ok(scoreable > 0, 'held-out cells are scoreable', String(scoreable));
console.log('  overall: ' + contained + '/' + scoreable + ' scoreable held-out '
  + 'cells fall inside the 8-neighbour bracket');

/* THE CONTAINMENT LINE THE APP DISPLAYS IS MEASURED HERE, not asserted:
 * the numbers the page shows must equal the numbers this harness measures
 * through the app's own nearest()/bracket() on the shipped held-out payload. */
const nSubFloorCells = Object.keys(heldout.records).length * SM.METALS.length
  - scoreable;
ok(SM.CONTAINMENT.inside === contained
   && SM.CONTAINMENT.scoreable === scoreable
   && SM.CONTAINMENT.sub_floor === nSubFloorCells,
   'the app\'s displayed containment line equals the measured containment '
     + '(' + contained + ' of ' + scoreable + '; ' + nSubFloorCells
     + ' sub-floor)',
   JSON.stringify(SM.CONTAINMENT));

/* ------------------------------------------------------------------ *
 * Result
 * ------------------------------------------------------------------ */

console.log('\n[app-check] ' + (checks - failures.length) + '/' + checks + ' checks passed');
if (failures.length) {
  console.log('[app-check] FAILURES:');
  failures.forEach((f) => console.log('   - ' + f));
  process.exit(1);
}
console.log('[app-check] OK');
