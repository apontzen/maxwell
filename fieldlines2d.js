// Field lines and contours for the analytic 2D field models in fieldmodels.js.
// See https://github.com/apontzen/maxwell/issues/3 (stage 2 and decisions D3-D5).
//
// These functions only compute geometry; draw.js does the drawing (clipping to the
// canvas, direction arrows, Gaussian-surface crossings, colours).
//
// CONTRACT
// --------
// All coordinates are canvas CSS pixels. `view` is {width, height} of the canvas.
// Returned polylines are NOT clipped to the view: lines are traced until they end on
// a charge or reach genuine infinity, independent of the view (rule: lines must not
// change configuration just because they leave the viewport). `view` may only be
// used to choose resolution (e.g. smaller steps where lines are visible).
//
// electricFieldLines(model, view) -> Array<{
//     points: Array<[x, y]>,   // ordered along the field direction (from + towards -)
//     from: number | 'infinity',  // index into model.sources, or 'infinity'
//     to:   number | 'infinity',
//     level: number,           // the value of the stream function psi on this line (mod q)
// }>
//   - model.kind === 'electrostatic_line_charge'.
//   - Lines are contours of model.streamFunctionAt at the levels (k + f) / N, k integer, with
//     N = model.linesPerUnitCharge and f = model.levelOffset (defaults LINES_PER_UNIT_CHARGE and
//     LEVEL_OFFSET in fieldmodels.js; decisions D4, D5 as revised: originally N = 4, f = 0).
//   - Every source of charge q has exactly N|q| line ends attached, for q a multiple of 1/N
//     (otherwise the nearest whole number below or above, with a console warning). (Lines from a
//     charge back to the same charge are impossible for a static field.)
//   - Includes lines from/to infinity, including those of the uniform field (model.uniform),
//     which may not touch any charge. Each physical line appears exactly once.
//   - A line ending on a charge ends exactly at the charge's position.
//
//   Grid models (gridfield.js, model.kind === 'electrostatic_grid'; issue #3 stage 2b): the same,
//   except that the world ends at the edge of the canvas (model.region), so `infinity` means a
//   point on that edge, or a point where the line fades out in a region with no field (a "dead
//   zone", e.g. where radiation has not arrived and the static fields cancel). A time-dependent
//   field can also have closed field lines, returned with from = to = 'loop' and closed = true.
//
// electricFieldLinesOfFirstSource(model, s, view) -> as electricFieldLines, but only the lines attached
//     to model.sources[0], for a model from perSourceModels(s) (fieldmodels.js) with 0 < s <= 1.
//   - The other sources' charges are scaled by s, so they needn't have whole numbers of lines.
//   - The lines start where they do for the source alone when s -> 0, and where electricFieldLines
//     has them for the superposition when s = 1, and turn by the smallest possible angle in between.
//
// magneticFieldLines(model, view) -> Array<{ points: Array<[x, y]>, closed: boolean, level: number }>
//   - model.kind === 'magnetostatic_wire'. Contours of model.potentialAt (= A_z) at levels
//     k * contourStep(model) (D4), covering at least the view; closed loops have closed = true
//     (first point repeated at the end is not required). Open contours (e.g. with a uniform field)
//     extend beyond the view.
//
// potentialContours(model, view) -> Array<{ points: Array<[x, y]>, closed: boolean, level: number }>
//   - model.kind === 'electrostatic_line_charge'. Contours of model.potentialAt at levels
//     k * contourStep(model), k != 0 plus the zero contour, covering at least the view.
//     draw.js colours level > 0 red, level < 0 blue, level == 0 grey (as the lecture text describes).
//
// contourStep(model) -> number
//   - The single level spacing used by both magneticFieldLines and potentialContours (D4), in
//     the units of model.potentialAt. Proportional to model.K so that the picture does not depend
//     on canvas size.
//
// IMPLEMENTATION (numerical core in levelsets2d.js)
// --------------
// All three are exact level sets, traced by predictor + Newton projection (no drift). Near the view
// the step adapts to the curvature (each segment within 0.1 px of the curve, at most 16 px long);
// elsewhere it grows with the distance from the view. Lines run out to
// "infinity" at 10 view diagonals. Stagnation points are found exactly (polynomial roots); a
// line/contour that runs exactly into one (by symmetry) is continued along the next branch, so
// each branch of the crossing is drawn once.
//   Electric: each source is seeded at the N|q| exact crossings of the levels of psi on a small
//   circle around it. Lines from positive sources are traced along E and claim the slot of the
//   negative source they reach; the unclaimed slots of negative sources are traced backwards to
//   infinity. With a uniform field, lines touching no source are seeded where psi crosses a level
//   on the boundary of the view (plus SEED_MARGIN), skipping seeds on lines already traced.
//   Contours: seeded where the potential crosses a level on the boundary of the view (open
//   contours), and on the SOURCE_DISK_RADIUS circle and a ray from each source inside it (every
//   closed contour encloses a source); seeds on contours already traced are skipped. Contours are
//   traced through the disks around sources but the parts inside are dropped.
//   Coincident sources are traced as one source of their total charge (with zero-length lines
//   between the members' remaining line ends).
//   Grid models: psi has a single-valued part interpolated from the grid; stagnation points are
//   found on the grid; lines are also seeded on the edge of the world (lines that touch no charge)
//   and along a ray from each extremum of psi to the edge (closed lines: each encloses one; see
//   closedLoops for extrema too ill-conditioned to find). Saddles within GRID_SNAP_TOLERANCE of a
//   level are snapped onto. Lines' levels are compared modulo the charges (psi is multivalued).


import { LINES_PER_UNIT_CHARGE } from './fieldmodels.js';
import {
    buildSystem, PsiEvaluator, PotentialEvaluator, stagnationPoints, softenStagnationPoints, gridStagnationPoints, inDeadZone,
    prepareSnap, lazySnap, traceContour, sampleStep, bracketRoot, seedBox, boxPoint, SegmentHash,
} from './levelsets2d.js';

export { LINES_PER_UNIT_CHARGE };

const TWO_PI = 2 * Math.PI;

// Contour spacing in units of model.K (see contourStep). pi/4 gives lecture 4's equipotentials
// (+-2 charges) about the same density as the old 3D drawing: 5 around each charge of the +2,+2
// pair on a 668x335 canvas. Wires of +-1 (e.g. the lecture 12 magnetic dipole) then get only 2
// closed field lines each; such examples should use currents of +-2 (issue #3, stage 4).
const CONTOUR_STEP_OVER_K = Math.PI / 4;
// Contours (magnetic field lines, equipotentials) stop at this distance from a source: the
// radius of the drawn charge / current circle (draw.js chargeSize)
export const SOURCE_DISK_RADIUS = 10;
// Seeds for lines/contours that touch no source are taken on the boundary of the view expanded by this
const SEED_MARGIN = 10;

// Diagnostics of the last call (for tests and debugging; not part of the contract)
export const diagnostics = {};

function wrap(a) {
    if (a > Math.PI) return a - TWO_PI * Math.ceil((a - Math.PI) / TWO_PI);
    if (a <= -Math.PI) return a + TWO_PI * Math.ceil((-Math.PI - a) / TWO_PI);
    return a;
}

export function contourStep(model) {
    return CONTOUR_STEP_OVER_K * model.K;
}

// ---------------------------------------------------------------------------------------------
// Electric field lines
// ---------------------------------------------------------------------------------------------

/** Radius around source i inside which psi is dominated by source i (monotonic on every circle). */
function dominanceRadius(T, i) {
    let s = Math.hypot(T.ux, T.uy) / T.K, dmin = Infinity;
    for (let j = 0; j < T.n; j++) {
        if (j === i) continue;
        const d = Math.hypot(T.xs[i] - T.xs[j], T.ys[i] - T.ys[j]);
        dmin = Math.min(dmin, d);
        s += Math.abs(T.qs[j]) / d;
    }
    let rho = 4.0;
    if (s > 0) rho = Math.min(rho, 0.35 * Math.abs(T.qs[i]) / s);
    rho = Math.min(rho, 0.3 * dmin);
    return Math.max(rho, 1e-9);
}

/**
 * The N|q| points where the field lines of source i cross a small circle around it, with the
 * psi frame (unwrapped angles) at each.
 */
function chargeSlots(T, ev, i) {
    const q = T.qs[i], N = T.lpu;
    if (q === 0) return null;
    const rho = dominanceRadius(T, i);
    const xi = T.xs[i], yi = T.ys[i];
    const thc = new Float64Array(T.n);
    for (let j = 0; j < T.n; j++) if (j !== i) thc[j] = Math.atan2(yi - T.ys[j], xi - T.xs[j]);
    const c = 1 / (TWO_PI * T.K);
    const state = (alpha) => {
        const x = xi + rho * Math.cos(alpha), y = yi + rho * Math.sin(alpha);
        const th = new Float64Array(T.n);
        let s = 0;
        for (let j = 0; j < T.n; j++) {
            th[j] = j === i ? alpha : thc[j] + wrap(Math.atan2(y - T.ys[j], x - T.xs[j]) - thc[j]);
            s += T.qs[j] * th[j];
        }
        return { x, y, th, psi: s / TWO_PI + (T.ux * (y - T.myc) - T.uy * (x - T.mxc)) * c + ev.restAt(x, y) + T.psiShift };
    };
    const a = state(-Math.PI).psi;
    const sgn = q > 0 ? 1 : -1;
    // the levels crossed going once round: N|q| of them (if that is a whole number; otherwise the
    // nearest whole number below or above, depending on where the levels fall)
    const first = (v) => q > 0 ? Math.ceil(N * v - 1e-9) : Math.floor(N * v + 1e-9);
    const k0 = first(a), nl = Math.abs(first(a + q) - k0);
    if (nl === 0) return null;
    const list = [];
    for (let m = 0; m < nl; m++) {
        const level = (k0 + sgn * m) / N;
        // psi is monotonic in alpha (increasing for q > 0) on [-pi - 0.1, pi + 0.1]
        const lo = -Math.PI - 0.1, hi = Math.PI + 0.1;
        const f = (t) => state(t).psi - level;
        const alpha = bracketRoot(f, lo, hi, f(lo), f(hi));
        const st = state(alpha);
        list.push({ angle: wrap(alpha), x: st.x, y: st.y, th: st.th, level, line: -1 });
    }
    return { rho, list };
}

function circleCrossing(ax, ay, bx, by, cx, cy, r) {
    // parameter u in [0, 1] where segment a->b crosses the circle (a outside, b inside)
    const dx = bx - ax, dy = by - ay, fx = ax - cx, fy = ay - cy;
    const A = dx * dx + dy * dy, B = 2 * (fx * dx + fy * dy), C = fx * fx + fy * fy - r * r;
    const disc = Math.max(0, B * B - 4 * A * C);
    const u = A > 0 ? (-B - Math.sqrt(disc)) / (2 * A) : 0;
    return Math.min(1, Math.max(0, u));
}

export function electricFieldLines(model, view) {
    // Sources at the same point act as one source of the total charge. Trace that, then share
    // its line ends among the members and join the members' remaining ends with zero-length lines.
    const src = model.sources;
    const groups = [];
    const groupOf = new Int32Array(src.length).fill(-1);
    for (let i = 0; i < src.length; i++) {
        if (groupOf[i] >= 0) continue;
        groupOf[i] = groups.length;
        const g = [i];
        for (let j = i + 1; j < src.length; j++)
            if (groupOf[j] < 0 && Math.abs(src[j].x - src[i].x) < 1e-6 && Math.abs(src[j].y - src[i].y) < 1e-6) {
                groupOf[j] = groups.length; g.push(j);
            }
        groups.push(g);
    }
    if (groups.length === src.length) return electricLines(model, view);

    const merged = groups.map(g => ({ x: src[g[0]].x, y: src[g[0]].y, charge: g.reduce((a, i) => a + src[i].charge, 0) }));
    const keep = merged.map((c, k) => k).filter(k => merged[k].charge !== 0);
    const reduced = { ...model, sources: keep.map(k => merged[k]) };
    const lines = electricLines(reduced, view);
    // remaining capacity of each original source
    const N = model.linesPerUnitCharge ?? LINES_PER_UNIT_CHARGE;
    const cap = src.map(c => Math.round(N * Math.abs(c.charge)));
    const take = (g, sign) => {
        for (const i of groups[g]) if (cap[i] > 0 && Math.sign(src[i].charge) === sign) { cap[i]--; return i; }
        return -1;
    };
    for (const l of lines) {
        if (typeof l.from === 'number') l.from = take(keep[l.from], 1);
        if (typeof l.to === 'number') l.to = take(keep[l.to], -1);
    }
    for (let g = 0; g < groups.length; g++) {
        for (;;) {
            const a = groups[g].find(i => cap[i] > 0 && src[i].charge > 0);
            const b = groups[g].find(i => cap[i] > 0 && src[i].charge < 0);
            if (a === undefined || b === undefined) break;
            cap[a]--; cap[b]--;
            lines.push({ points: [[src[a].x, src[a].y], [src[b].x, src[b].y]], from: a, to: b, level: 0 });
        }
    }
    return lines;
}

const MIN_EDGE_LINE = 4; // px
const GRID_SNAP_TOLERANCE = 0.03;   // in line spacings

function pathLength(pts) {
    let s = 0;
    for (let k = 1; k < pts.length; k++) s += Math.hypot(pts[k][0] - pts[k - 1][0], pts[k][1] - pts[k - 1][1]);
    return s;
}

// A line of a grid model may also fade out in a dead zone (no field); it is drawn as 'infinity'
const openEnd = (end) => end === 'infinity' || end === 'faded';

function electricLines(model, view) {
    const T = buildSystem(model, view);
    const diag = { conflicts: 0, maxsteps: 0, freeHitCharge: 0, seeds: 0 };
    Object.keys(diagnostics).forEach(k => delete diagnostics[k]);
    Object.assign(diagnostics, diag);
    if (T.n === 0 && !T.hasUniform && !T.region) return [];
    warnFractionalLines(T);
    const ev = new PsiEvaluator(T);
    T.crit = T.rest ? gridStagnationPoints(T, ev) : stagnationPoints(T);
    const tag = levelTagger(T);
    // Stagnation points lying on a traced level are snapped onto (see traceContour), so that which
    // way a contour goes there doesn't depend on rounding. For grid models a saddle within
    // GRID_SNAP_TOLERANCE of a level counts: otherwise, e.g. in a symmetric configuration where the
    // saddles lie exactly on a level, noise decides frame by frame whether a radiation loop has
    // detached, and loops flicker.
    const snaps = [];
    const tolerance = T.region ? GRID_SNAP_TOLERANCE : 1e-8;
    for (const s of T.crit) {
        if (s.extremum) continue;
        const v = T.lpu * ev.principal(s.x, s.y);
        const off = Math.abs(v - Math.round(v));
        if (off < tolerance) {
            const level = Math.round(v) / T.lpu;
            if (T.region) { snaps.push(lazySnap(T, s, level, 1 / T.lpu, off / T.lpu)); continue; }
            const p = prepareSnap(T, ev, s, 1 / T.lpu);
            if (p) { p.level = level; snaps.push(p); }
        }
    }
    T.snaps = snaps;

    const slots = [];
    for (let i = 0; i < T.n; i++) slots.push(chargeSlots(T, ev, i));
    const capturer = (sign) => (x, y) => {
        for (let j = 0; j < T.n; j++) {
            const sl = slots[j];
            if (!sl || T.qs[j] * sign <= 0) continue;
            const dx = x - T.xs[j], dy = y - T.ys[j];
            if (dx * dx + dy * dy < sl.rho * sl.rho) return j;
        }
        return -1;
    };
    const captureNeg = capturer(-1), capturePos = capturer(1);

    // Finish a line captured by source j: replace the final point by the slot's exact crossing of
    // the capture circle and the source position, and claim the slot.
    const arrive = (pts, j, lineIndex) => {
        const sl = slots[j];
        const [bx, by] = pts[pts.length - 1], [ax, ay] = pts[pts.length - 2];
        const u = circleCrossing(ax, ay, bx, by, T.xs[j], T.ys[j], sl.rho);
        const ang = Math.atan2(ay + u * (by - ay) - T.ys[j], ax + u * (bx - ax) - T.xs[j]);
        let best = 0, bestd = Infinity;
        sl.list.forEach((s, k) => {
            const d = Math.abs(wrap(ang - s.angle));
            if (d < bestd) { bestd = d; best = k; }
        });
        const slot = sl.list[best];
        if (slot.line >= 0) diag.conflicts++;
        slot.line = lineIndex;
        pts[pts.length - 1] = [slot.x, slot.y];
        pts.push([T.xs[j], T.ys[j]]);
    };

    const lines = [];
    // lines leaving positive charges, traced along E: to a negative charge or to infinity
    for (let i = 0; i < T.n; i++) {
        if (!slots[i] || T.qs[i] <= 0) continue;
        for (const slot of slots[i].list) {
            ev.copyStateFrom(slot.th);
            const res = traceContour(T, ev, slot.x, slot.y, slot.level, 1, { capture: captureNeg, snaps });
            const pts = [[T.xs[i], T.ys[i]], ...res.pts];
            const index = lines.length;
            slot.line = index;
            let to = 'infinity';
            if (res.end === 'capture') { arrive(pts, res.source, index); to = res.source; }
            else if (!openEnd(res.end)) diag.maxsteps++;
            lines.push({ points: pts, from: i, to, level: slot.level });
        }
    }
    // remaining lines of negative charges come from infinity: trace them backwards
    for (let i = 0; i < T.n; i++) {
        if (!slots[i] || T.qs[i] >= 0) continue;
        for (const slot of slots[i].list) {
            if (slot.line >= 0) continue;
            ev.copyStateFrom(slot.th);
            const res = traceContour(T, ev, slot.x, slot.y, slot.level, -1, { capture: capturePos, snaps });
            const pts = [[T.xs[i], T.ys[i]], ...res.pts];
            const index = lines.length;
            slot.line = index;
            let from = 'infinity';
            if (res.end === 'capture') { arrive(pts, res.source, index); from = res.source; diag.conflicts++; }
            else if (!openEnd(res.end)) diag.maxsteps++;
            pts.reverse();
            lines.push({ points: pts, from, to: i, level: slot.level });
        }
    }

    // lines of the uniform field that touch no charge: every one crossing the view crosses the
    // boundary of the (expanded) view, so seed on that boundary
    if (T.hasUniform || T.region) {
        const box = T.region ? regionSeedBox(T) : seedBox(T, SEED_MARGIN);
        const hash = new SegmentHash(box);
        // Tagged with their level: a seed is only on a traced line of its own level (a line of another
        // level can pass within the hash's tolerance, e.g. where lines are dense near the charges).
        // psi is multivalued, so levels are compared modulo the charges.
        for (const l of lines) hash.insertPolyline(l.points, tag(l.level));
        const seeds = psiBoxSeeds(T, ev, box);
        diag.seeds = seeds.length;
        // grid models: lines already traced end exactly where they cross the edge of the world
        const ends = [];
        if (T.region) for (const l of lines) {
            if (l.from === 'infinity') ends.push(l.points[0]);
            if (l.to === 'infinity') ends.push(l.points[l.points.length - 1]);
        }
        for (const sd of seeds) {
            if (inDeadZone(T, sd.x, sd.y)) continue;
            if (ends.some(([ex, ey]) => Math.abs(ex - sd.x) + Math.abs(ey - sd.y) < 1e-4)) continue;
            if (hash.contains(sd.x, sd.y, tag(sd.level))) continue;
            ev.copyStateFrom(sd.th);
            const f = traceContour(T, ev, sd.x, sd.y, sd.level, 1, { capture: captureNeg, snaps });
            if (f.end === 'capture') { diag.freeHitCharge++; continue; }
            ev.copyStateFrom(sd.th);
            const b = traceContour(T, ev, sd.x, sd.y, sd.level, -1, { capture: capturePos, snaps });
            if (b.end === 'capture') { diag.freeHitCharge++; continue; }
            if (!openEnd(f.end) || !openEnd(b.end)) diag.maxsteps++;
            const pts = b.pts.reverse().concat(f.pts.slice(1));
            hash.insertPolyline(pts, tag(sd.level));
            // grid models: a stub where a contour of a (nearly) dead zone grazes the edge
            if (T.region && pathLength(pts) < MIN_EDGE_LINE) continue;
            lines.push({ points: pts, from: 'infinity', to: 'infinity', level: sd.level });
        }
        if (T.region) closedLoops(T, ev, hash, tag, captureNeg, capturePos, snaps, lines);
    }
    Object.assign(diagnostics, diag, { stagnation: T.crit.length, snaps: snaps.length });
    // the levels traced are those of psi + T.psiShift
    for (const l of lines) l.level -= T.psiShift;
    return lines;
}

export function electricFieldLinesOfFirstSource(model, s, view) {
    const T = buildSystem(model, view);
    const ev = new PsiEvaluator(T);
    // At the source, the others add s * p to psi, which turns the lines as s increases. Only p modulo
    // the line spacing matters at s = 1, so take off whole spacings (p can be many of them).
    const { x, y } = model.sources[0];
    let p = (T.ux * (y - T.myc) - T.uy * (x - T.mxc)) * ev.c;
    for (let j = 1; j < T.n; j++) p += T.qs[j] * Math.atan2(y - T.ys[j], x - T.xs[j]) / TWO_PI;
    T.psiShift -= s * Math.round(T.lpu * p / s) / T.lpu;

    T.crit = stagnationPoints(T);
    // Snap onto any stagnation point reached (by symmetry, usually), whatever the level: the levels of
    // different sources' lines aren't related here
    const snaps = T.crit.map(c => lazySnap(T, c, undefined, 1 / T.lpu, 0));
    const slots = chargeSlots(T, ev, 0);
    if (!slots) return [];
    const sign = Math.sign(T.qs[0]);
    const radii = Array.from(T.qs, (q, j) => q * sign < 0 ? dominanceRadius(T, j) : 0);
    const capture = (px, py) => radii.findIndex((r, j) => r > 0 && Math.hypot(px - T.xs[j], py - T.ys[j]) < r);
    return slots.list.map(slot => {
        ev.copyStateFrom(slot.th);
        const res = traceContour(T, ev, slot.x, slot.y, slot.level, sign, { capture, snaps });
        const points = [[x, y], ...res.pts];
        let end = 'infinity';
        if (res.end === 'capture') { end = res.source; points.push([T.xs[end], T.ys[end]]); }
        return sign > 0 ? { points, from: 0, to: end, level: slot.level - T.psiShift }
            : { points: points.reverse(), from: end, to: 0, level: slot.level - T.psiShift };
    });
}

const warned = new Set();
/** Warn (once per value) about charges that don't have a whole number of field lines. */
function warnFractionalLines(T) {
    for (let i = 0; i < T.n; i++) {
        const n = T.lpu * Math.abs(T.qs[i]);
        if (Math.abs(n - Math.round(n)) < 1e-6 || warned.has(n)) continue;
        warned.add(n);
        console.warn(`MEME: a charge of ${T.qs[i]} at ${T.lpu} field lines per unit charge would have ${n} lines; `
            + `drawing ${Math.floor(n)} or ${Math.ceil(n)} (set linesPerUnitCharge so that every charge has a whole number)`);
    }
}

/**
 * A label for the contour of psi at `level` (a multiple of 1/N): psi changes by q around a source
 * of charge q, so levels differing by an integer combination of the charges label the same
 * contours. In units of the line spacing those combinations are the multiples of G (0: none).
 */
function levelTagger(T) {
    const N = T.lpu;
    const gcd = (a, b) => b ? gcd(b, a % b) : a;
    // N q_i = a_i / d with integers a_i (d small): the combinations are multiples of gcd(a) / d,
    // of which the integers are the multiples of gcd(a) / gcd(gcd(a), d)
    let G = 0;
    for (let d = 1; d <= 12; d++) {
        const a = Array.from(T.qs, q => d * N * Math.abs(q));
        if (!a.every(v => Math.abs(v - Math.round(v)) < 1e-6)) continue;
        const g = a.reduce((g, v) => gcd(g, Math.round(v)), 0);
        G = g ? g / gcd(g, d) : 0;
        break;
    }
    T.levelPeriod = G / N;   // for traceContour's snaps
    return G ? (level => { const m = Math.round(N * level) % G; return m < 0 ? m + G : m; })
             : (level => Math.round(N * level));
}

/** Grid models: the edge of the world, moved just inside it. */
function regionSeedBox(T) {
    const r = T.region;
    return { x0: r.x0, y0: r.y0, x1: r.x1, y1: r.y1 };
}

/** Points on the box boundary where psi (unwrapped along the boundary) crosses a level k / T.lpu. */
function psiBoxSeeds(T, ev, box) {
    const P = 2 * ((box.x1 - box.x0) + (box.y1 - box.y0));
    return psiPathSeeds(T, ev, s => boxPoint(box, s), P);
}

/**
 * Points on the path pointAt(s), 0 <= s <= P, where psi (unwrapped along it) crosses a level k / T.lpu,
 * in order along the path. If `stop` is given, it is called with each, and a true result ends the
 * search. `origin`: the stagnation point the path starts from, if any (see sampleStep).
 */
function psiPathSeeds(T, ev, pointAt, P, stop, origin) {
    let s = 0;
    let [x, y] = pointAt(0);
    ev.resetPrincipal(x, y);
    let v = ev.val(x, y);
    const seeds = [];
    while (s < P) {
        const thPrev = ev.saveState();
        const xp = x, yp = y, vp = v;
        const sp = s;
        s = Math.min(P, s + sampleStep(T, x, y, Math.hypot(ev.gx, ev.gy), 1 / T.lpu, origin));
        [x, y] = pointAt(s);
        v = ev.val(x, y);
        let ka = Math.floor(T.lpu * vp), kb = Math.floor(T.lpu * v);
        if (ka === kb) continue;
        const lo = Math.min(ka, kb) + 1, hi = Math.max(ka, kb);
        for (let m = lo; m <= hi; m++) {
            const level = m / T.lpu;
            const f = (t) => { const [qx, qy] = pointAt(t); return vp + ev.diff(qx, qy, xp, yp) - level; };
            const [qx, qy] = pointAt(bracketRoot(f, sp, s, vp - level, v - level));
            const th = new Float64Array(T.n);
            for (let j = 0; j < T.n; j++)
                th[j] = thPrev[j] + wrap(Math.atan2(qy - T.ys[j], qx - T.xs[j]) - Math.atan2(yp - T.ys[j], xp - T.xs[j]));
            const seed = { x: qx, y: qy, th, level };
            seeds.push(seed);
            if (stop && stop(seed)) return seeds;
        }
    }
    return seeds;
}

const INNERMOST_RAY_CELLS = 12;

/**
 * Grid models: closed field lines (e.g. radiation). Each encloses an extremum of psi, so seed along
 * a ray from every extremum to the edge of the world. An extremum on a long flat ridge (a long thin
 * loop) can be too ill-conditioned to pin down; then a saddle beside it on the ridge, or a corner
 * of the grid that is a discrete extremum (T.loopCentres, see gridStagnationPoints), lies inside
 * the same loops.
 * Rays from those only look for loops round that point: they end at the first crossing that is not
 * a new loop, or after INNERMOST_RAY_CELLS cells (they are many, mostly in weak noisy fields, and
 * their full rays would cost as much as all the rest).
 */
function closedLoops(T, ev, hash, tag, capture, captureBack, snaps, lines) {
    const reg = T.region;
    const tracer = new PsiEvaluator(T);
    const origins = T.crit.filter(c => c.extremum).concat(T.crit.filter(c => !c.extremum), T.loopCentres);
    for (const c of origins) {
        if (inDeadZone(T, c.x, c.y)) continue;
        const innermost = !c.extremum;
        // the ray towards the nearest edge
        const d = [[c.x - reg.x0, -1, 0], [reg.x1 - c.x, 1, 0], [c.y - reg.y0, 0, -1], [reg.y1 - c.y, 0, 1]]
            .sort((p, q) => p[0] - q[0])[0];
        let L = d[0] * (1 - 1e-9);
        if (innermost) L = Math.min(L, INNERMOST_RAY_CELLS * Math.max(T.rest.dx, T.rest.dy));
        const r0 = 1e-3;
        psiPathSeeds(T, ev, s => [c.x + d[1] * (r0 + s), c.y + d[2] * (r0 + s)], L - r0, sd => {
            if (inDeadZone(T, sd.x, sd.y) || hash.contains(sd.x, sd.y, tag(sd.level))) return innermost;
            tracer.copyStateFrom(sd.th);
            const f = traceContour(T, tracer, sd.x, sd.y, sd.level, 1, { capture, snaps, closeGate: true });
            if (f.end === 'closed') {
                hash.insertPolyline(f.pts, tag(sd.level));
                lines.push({ points: f.pts, from: 'loop', to: 'loop', level: sd.level, closed: true });
                return false;
            }
            // Not closed: an open line. One reaching a charge has been traced from the charge, and
            // one crossing the edge at both ends from the edge; one that fades out in a dead zone
            // has not: draw it from here. Traces not drawn must not claim seeds (they can disagree
            // with the drawn line where they pass a saddle, and a loop's seed would then be lost).
            if (f.end !== 'faded' && f.end !== 'infinity') return innermost;
            tracer.copyStateFrom(sd.th);
            const b = traceContour(T, tracer, sd.x, sd.y, sd.level, -1, { capture: captureBack, snaps });
            if (!openEnd(b.end)) return innermost;
            const pts = b.pts.reverse().concat(f.pts.slice(1));
            hash.insertPolyline(pts, tag(sd.level));
            if (pathLength(pts) >= MIN_EDGE_LINE) lines.push({ points: pts, from: 'infinity', to: 'infinity', level: sd.level });
            return innermost;
        }, c);
    }
}

// ---------------------------------------------------------------------------------------------
// Contours of the (single-valued) potential: magnetic field lines and equipotentials
// ---------------------------------------------------------------------------------------------

function seedsAlong(ev, step, pointAt, t0, t1, stepAt, out, extra) {
    // sample F along a curve, collecting crossings of the levels k * step
    let t = t0;
    let [x, y] = pointAt(t);
    let v = ev.val(x, y);
    while (t < t1) {
        const tp = t, vp = v;
        t = Math.min(t1, t + stepAt(t, x, y, Math.hypot(ev.gx, ev.gy)));
        [x, y] = pointAt(t);
        v = ev.val(x, y);
        const ka = Math.floor(vp / step), kb = Math.floor(v / step);
        if (ka === kb) continue;
        const lo = Math.min(ka, kb) + 1, hi = Math.max(ka, kb);
        for (let k = lo; k <= hi; k++) {
            const level = k * step;
            const f = (m) => { const [mx, my] = pointAt(m); return ev.val(mx, my) - level; };
            const [sx, sy] = pointAt(bracketRoot(f, tp, t, vp - level, v - level));
            out.push({ x: sx, y: sy, k, ...extra });
        }
    }
}

/** The point on the circle of radius r0 about source i where F = L, near (x, y) on that circle. */
function onCircle(T, ev, i, r0, x, y, L) {
    const cx = T.xs[i], cy = T.ys[i];
    let t = Math.atan2(y - cy, x - cx);
    const t0 = t;
    for (let it = 0; it < 8; it++) {
        const c = Math.cos(t), s = Math.sin(t);
        const r = ev.val(cx + r0 * c, cy + r0 * s) - L;
        const d = r0 * (c * ev.gy - s * ev.gx);
        if (!(Math.abs(d) > 0)) break;
        const dt = r / d;
        t -= Math.max(-0.05, Math.min(0.05, dt));
        if (Math.abs(dt) < 1e-13) break;
    }
    if (Math.abs(t - t0) > 0.1) t = t0;  // keep the chord estimate if Newton wandered
    return [cx + r0 * Math.cos(t), cy + r0 * Math.sin(t)];
}

function splitAtDisks(T, ev, L, path, closed, r0) {
    const n = path.length;
    const inside = new Int32Array(n).fill(-1);
    let any = false;
    for (let p = 0; p < n; p++) {
        const [x, y] = path[p];
        for (let i = 0; i < T.n; i++) {
            const dx = x - T.xs[i], dy = y - T.ys[i];
            if (dx * dx + dy * dy < r0 * r0) { inside[p] = i; any = true; break; }
        }
    }
    if (!any) return [{ points: path, closed }];
    let order = [];
    if (closed) {
        let start = 0;
        while (inside[start] < 0) start++;
        for (let k = 0; k <= n; k++) order.push((start + k) % n);
    } else {
        for (let k = 0; k < n; k++) order.push(k);
    }
    const pieces = [];
    let cur = null;
    for (let k = 0; k < order.length; k++) {
        const p = order[k];
        if (inside[p] < 0) {
            if (!cur) {
                cur = [];
                if (k > 0) {
                    const q = order[k - 1], i = inside[q];
                    const [bx, by] = path[q], [ax, ay] = path[p];   // from inside (b) to outside (a)
                    const u = circleCrossing(ax, ay, bx, by, T.xs[i], T.ys[i], r0);
                    cur.push(onCircle(T, ev, i, r0, ax + u * (bx - ax), ay + u * (by - ay), L));
                }
            }
            cur.push(path[p]);
        } else if (cur) {
            const q = order[k - 1], i = inside[p];
            const [ax, ay] = path[q], [bx, by] = path[p];
            const u = circleCrossing(ax, ay, bx, by, T.xs[i], T.ys[i], r0);
            cur.push(onCircle(T, ev, i, r0, ax + u * (bx - ax), ay + u * (by - ay), L));
            if (cur.length >= 2) pieces.push({ points: cur, closed: false });
            cur = null;
        }
    }
    if (cur && cur.length >= 2) pieces.push({ points: cur, closed: false });
    return pieces;
}

function potentialLevelSets(model, view, sigma) {
    const T = buildSystem(model, view);
    const step = contourStep(model);
    const r0 = SOURCE_DISK_RADIUS;
    const diag = { maxsteps: 0, seeds: 0, traced: 0 };
    T.crit = softenStagnationPoints(T, stagnationPoints(T));
    const ev = new PotentialEvaluator(T, sigma);
    const snapsByLevel = new Map();
    for (const s of T.crit) {
        const v = ev.val(s.x, s.y) / step;
        const k = Math.round(v);
        if (Math.abs(v - k) < 1e-9 * Math.max(1, Math.abs(v))) {
            const p = prepareSnap(T, ev, s, step);
            if (p) {
                if (!snapsByLevel.has(k)) snapsByLevel.set(k, []);
                snapsByLevel.get(k).push(p);
            }
        }
    }

    const box = seedBox(T, SEED_MARGIN);
    const seeds = [];
    // the boundary of the (expanded) view: every open contour crossing the view
    const P = 2 * ((box.x1 - box.x0) + (box.y1 - box.y0));
    seedsAlong(ev, step, (t) => boxPoint(box, t), 0, P, (t, x, y, g) => sampleStep(T, x, y, g, step), seeds);
    // every closed contour lying within the box encloses a source in the box, so crosses the
    // circle around it or a ray from it
    for (let i = 0; i < T.n; i++) {
        const xi = T.xs[i], yi = T.ys[i];
        if (xi < box.x0 || xi > box.x1 || yi < box.y0 || yi > box.y1) continue;
        seedsAlong(ev, step, (t) => [xi + r0 * Math.cos(t), yi + r0 * Math.sin(t)],
            -Math.PI, Math.PI, () => TWO_PI / 128, seeds);
        const dists = [xi - box.x0, box.x1 - xi, yi - box.y0, box.y1 - yi];
        const dirs = [[-1, 0], [1, 0], [0, -1], [0, 1]];
        let e = 0;
        for (let k = 1; k < 4; k++) if (dists[k] < dists[e]) e = k;
        if (dists[e] > r0) {
            const [dx, dy] = dirs[e];
            seedsAlong(ev, step, (t) => [xi + t * dx, yi + t * dy], r0, dists[e],
                (t, x, y, g) => sampleStep(T, x, y, g, step), seeds);
        }
    }
    diag.seeds = seeds.length;

    const insideDisk = (x, y) => {
        for (let i = 0; i < T.n; i++) {
            const dx = x - T.xs[i], dy = y - T.ys[i];
            if (dx * dx + dy * dy < r0 * r0 * (1 - 1e-9)) return true;
        }
        return false;
    };
    const hash = new SegmentHash(box);
    const out = [];
    for (const sd of seeds) {
        if (insideDisk(sd.x, sd.y)) continue;
        if (hash.contains(sd.x, sd.y, sd.k)) continue;
        diag.traced++;
        const L = sd.k * step;
        const snaps = snapsByLevel.get(sd.k) || [];
        const f = traceContour(T, ev, sd.x, sd.y, L, 1, { closeGate: true, snaps });
        let path, closed;
        if (f.end === 'closed') { path = f.pts; closed = true; }
        else {
            const b = traceContour(T, ev, sd.x, sd.y, L, -1, { snaps });
            if (f.end !== 'infinity' || b.end !== 'infinity') diag.maxsteps++;
            path = b.pts.reverse().concat(f.pts.slice(1));
            closed = false;
        }
        hash.insertPolyline(path, sd.k);
        if (closed) hash.insertPolyline([path[path.length - 1], path[0]], sd.k);
        // a level within rounding of 0 is reported as exactly 0
        const level = sd.k === 0 ? 0 : L;
        for (const piece of splitAtDisks(T, ev, L, path, closed, r0)) out.push({ ...piece, level });
    }
    Object.keys(diagnostics).forEach(k => delete diagnostics[k]);
    Object.assign(diagnostics, diag, { stagnation: T.crit.length });
    return out;
}

export function magneticFieldLines(model, view) {
    return potentialLevelSets(model, view, -1);
}

export function potentialContours(model, view) {
    return potentialLevelSets(model, view, 1);
}
