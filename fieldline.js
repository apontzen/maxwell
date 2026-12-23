// Drawing of field lines and contours.
//
// Field lines are only ever drawn for the analytic 2D models (see fieldmodels.js and
// https://github.com/apontzen/maxwell/issues/3): their geometry comes from fieldlines2d.js
// and is drawn here, together with direction arrows and Gaussian-surface crossings.
// Potential contours of the 3D point-charge model (explorer, quiver mode) still use the
// contour tracer in the WASM module.

import { generate_potential_contours_at_levels } from './maxwell/out/maxwell.js';
import { drawGaussianSurfaceCrossings } from './gaussian_surface.js';
import { electricFieldLines, electricFieldLinesOfFirstSource, magneticFieldLines, potentialContours } from './fieldlines2d.js';

const ARROW_LENGTH = 8; // px

/** An arrowhead with its tip at the given position. */
export function drawDirectionArrow(x_position, y_position, u, v, ctx, color) {
    ctx.save();
    if (color !== undefined) ctx.strokeStyle = color;
    ctx.lineWidth = 1;
    ctx.translate(x_position, y_position);
    ctx.rotate(Math.atan2(v, u));
    ctx.beginPath();
    ctx.moveTo(-ARROW_LENGTH, -5);
    ctx.lineTo(0, 0);
    ctx.lineTo(-ARROW_LENGTH, 5);
    ctx.stroke();
    ctx.restore();
}

function strokePolyline(ctx, points, closed = false) {
    if (points.length < 2) return;
    ctx.beginPath();
    ctx.moveTo(points[0][0], points[0][1]);
    for (let i = 1; i < points.length; i++) ctx.lineTo(points[i][0], points[i][1]);
    if (closed) ctx.closePath();
    ctx.stroke();
}

const isInside = (p, rect) => p[0] >= 0 && p[1] >= 0 && p[0] <= rect.width && p[1] <= rect.height;

/** Where the segment from p (inside the canvas) to q (outside) crosses the edge. */
function edgePoint(p, q, rect) {
    let t = 1;
    [rect.width, rect.height].forEach((size, k) => {
        if (q[k] < 0) t = Math.min(t, p[k] / (p[k] - q[k]));
        if (q[k] > size) t = Math.min(t, (size - p[k]) / (q[k] - p[k]));
    });
    return [p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])];
}

/**
 * The stretches of a polyline inside the canvas, cut exactly at its edge: the vertices slide along
 * the line as charges are dragged, so stretches ending at a vertex would change length in jumps.
 * (A closed polyline must have a point outside.)
 */
function visibleRuns(points, closed, rect) {
    if (closed) {
        // start outside, so that no stretch is split where the tracing of the loop happened to start
        const k = points.findIndex(p => !isInside(p, rect));
        points = [...points.slice(k), ...points.slice(0, k + 1)];
    }
    const runs = [];
    let run = null;
    points.forEach((p, i) => {
        const prev = points[i - 1];
        if (isInside(p, rect)) {
            if (!run) { run = prev ? [edgePoint(p, prev, rect)] : []; runs.push(run); }
            run.push(p);
        } else if (run) {
            run.push(edgePoint(prev, p, rect));
            run = null;
        }
    });
    return runs.filter(r => r.length > 1);
}

/**
 * The leftmost (side = -1) or rightmost (side = 1) point of a closed field line. The vertices slide
 * along the line as charges are dragged, so this is not the extreme vertex but the point beside it
 * where the field is vertical (its direction interpolated linearly between vertices).
 */
function extremePoint(points, side, fieldAt) {
    const n = points.length;
    let i = 0;
    for (let k = 1; k < n; k++) if (side * points[k][0] > side * points[i][0]) i = k;
    const p = points[i];
    // angle of the field from the vertical, in (-pi/2, pi/2]
    const tilt = ([x, y]) => { const { u, v } = fieldAt(x, y); return v === 0 ? Math.PI / 2 : Math.atan(u / v); };
    const a = tilt(p);
    for (const q of [points[(i + n - 1) % n], points[(i + 1) % n]]) {
        const b = tilt(q);
        if (a * b < 0) {
            const t = a / (a - b);
            return [p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])];
        }
    }
    return p;
}

/** The point half-way along a polyline, measured by arc length. */
function arcLengthMidpoint(points) {
    let total = 0;
    for (let i = 1; i < points.length; i++)
        total += Math.hypot(points[i][0] - points[i - 1][0], points[i][1] - points[i - 1][1]);
    let target = total / 2;
    for (let i = 1; i < points.length; i++) {
        const seg = Math.hypot(points[i][0] - points[i - 1][0], points[i][1] - points[i - 1][1]);
        if (seg >= target && seg > 0) {
            const t = target / seg;
            return [points[i - 1][0] + t * (points[i][0] - points[i - 1][0]),
                    points[i - 1][1] + t * (points[i][1] - points[i - 1][1])];
        }
        target -= seg;
    }
    return points[points.length - 1];
}

function pathLength(points) {
    let total = 0;
    for (let i = 1; i < points.length; i++)
        total += Math.hypot(points[i][0] - points[i - 1][0], points[i][1] - points[i - 1][1]);
    return total;
}

/**
 * Candidate direction-arrow positions for a polyline: the middle of each visible stretch. A
 * closed loop that is entirely visible gets two, at its leftmost and rightmost points, which
 * move continuously as charges are dragged. Each candidate is weighted by the length of the
 * stretch it belongs to.
 */
function arrowCandidates({ points, closed, level }, rect, fieldAt) {
    if (closed && points.every(p => isInside(p, rect))) {
        // Loops around opposite currents can have equal lengths by symmetry: favour one sign slightly,
        // so that rounding doesn't decide, frame by frame, whose arrow is kept where they crowd
        const weight = pathLength(points) * (level > 0 ? 1.01 : 1);
        return [-1, 1].map(side => ({ p: extremePoint(points, side, fieldAt), weight, run: points, closed: true }));
    }
    return visibleRuns(points, closed, rect)
        .map(run => ({ p: arcLengthMidpoint(run), weight: pathLength(run), run, closed: false }));
}

/** The point of a polyline closest to q, its distance, and its arc length from either end. */
function closestOnPolyline(run, q, closed) {
    let best = null, bestD = Infinity, s = 0, bestS = 0;
    const n = closed ? run.length : run.length - 1;
    for (let i = 0; i < n; i++) {
        const a = run[i], b = run[(i + 1) % run.length];
        const dx = b[0] - a[0], dy = b[1] - a[1], l2 = dx * dx + dy * dy, l = Math.sqrt(l2);
        const t = l2 > 0 ? Math.max(0, Math.min(1, ((q[0] - a[0]) * dx + (q[1] - a[1]) * dy) / l2)) : 0;
        const x = a[0] + t * dx, y = a[1] + t * dy, d = Math.hypot(q[0] - x, q[1] - y);
        if (d < bestD) { bestD = d; best = [x, y]; bestS = s + t * l; }
        s += l;
    }
    return { p: best, d: bestD, fromStart: bestS, fromEnd: s - bestS };
}

// Arrows that stay where they were (see drawArrows), per canvas
const previousArrows = new WeakMap();
const ARROW_STICK_DISTANCE = 3;   // px: a line that moved less than this keeps its arrow in place
const ARROW_STICK_END_MARGIN = 12; // px: ... unless the arrow would end up this close to an end of its stretch

const MIN_ARROW_SEPARATION = 18; // px
const MIN_ARROW_DISTANCE_FROM_SOURCE = 16; // px (the drawn charges have radius 10)

/**
 * Draw arrows at the candidate positions, longest lines first, skipping any that would crowd an
 * arrow already placed or sit on top of a charge (e.g. on the many small loops around a wire).
 *
 * With `memoryKey` (the dynamic solver, whose lines evolve from frame to frame), an arrow stays where
 * it was in the previous frame, moved onto its line, as long as the line has moved less than
 * ARROW_STICK_DISTANCE: otherwise the midpoint of a line that is unchanged except near its far end
 * (e.g. where it leaves the canvas) slides, and arrows on still lines would jitter.
 *
 * `obstacles` are the drawn charges to keep clear of, if not just the model's own sources.
 */
function drawArrows(ctx, model, candidates, color, { memoryKey = null, obstacles = model.sources } = {}) {
    candidates.sort((a, b) => b.weight - a.weight);
    const previous = (memoryKey && previousArrows.get(memoryKey)) || [];
    const placed = [];
    for (const c of candidates) {
        let p = c.p;
        for (const q of previous) {
            const near = closestOnPolyline(c.run, q, c.closed);
            if (near.d < ARROW_STICK_DISTANCE && (c.closed ||
                (near.fromStart > ARROW_STICK_END_MARGIN && near.fromEnd > ARROW_STICK_END_MARGIN))) { p = near.p; break; }
        }
        if (obstacles.some(s => Math.hypot(p[0] - s.x, p[1] - s.y) < MIN_ARROW_DISTANCE_FROM_SOURCE)) continue;
        if (placed.some(q => Math.hypot(p[0] - q[0], p[1] - q[1]) < MIN_ARROW_SEPARATION)) continue;
        placed.push(p);
        drawCentredArrow(ctx, model, p, color);
    }
    if (memoryKey) previousArrows.set(memoryKey, placed);
}

/**
 * Draw an arrowhead centred on the point p of a field line, so that arrows pointing opposite ways on
 * neighbouring lines (e.g. either side of a wire) look level. The tip is half an arrow's length further
 * along the line (a midpoint step along the field), so it stays on the line where that is curved.
 */
function drawCentredArrow(ctx, model, p, color) {
    const step = (q, h) => {
        const { u, v } = model.fieldAt(q[0], q[1]);
        const f = h / (Math.hypot(u, v) || 1);
        return [p[0] + f * u, p[1] + f * v];
    };
    const tip = step(step(p, ARROW_LENGTH / 4), ARROW_LENGTH / 2);
    drawDirectionArrow(tip[0], tip[1], tip[0] - p[0], tip[1] - p[1], ctx, color);
}

function crossings(ctx, model, points, closed, gaussianSurfacePoints) {
    if (gaussianSurfacePoints.length === 0) return;
    const pts = points.map(([x, y]) => ({ x, y }));
    if (closed && pts.length > 1) pts.push(pts[0]);
    drawGaussianSurfaceCrossings(pts, gaussianSurfacePoints, model.fieldToBuffer, null, ctx);
}

const electricLineColor = gaussianSurfacePoints => gaussianSurfacePoints.length > 0 ? 'grey' : 'black';

/**
 * Electric field lines of a 2D line-charge model: all of them, unless `lines` are given. For `color` and
 * `obstacles` see drawFieldLinesPerSource2D.
 */
export function drawElectricFieldLines2D(ctx, model, rect, gaussianSurfacePoints,
                                         { color = electricLineColor(gaussianSurfacePoints), obstacles, lines } = {}) {
    lines ??= electricFieldLines(model, { width: rect.width, height: rect.height });
    const candidates = [];
    for (const line of lines) {
        ctx.save();
        ctx.strokeStyle = color;
        ctx.lineWidth = 1.0;
        strokePolyline(ctx, line.points, !!line.closed);
        ctx.restore();
        candidates.push(...arrowCandidates(line, rect, model.fieldAt));
    }
    drawArrows(ctx, model, candidates, color, { memoryKey: model.stickyArrows ? ctx.canvas : null, obstacles });
    for (const line of lines) crossings(ctx, model, line.points, !!line.closed, gaussianSurfacePoints);
}

/** Magnetic field lines (contours of A_z) of a 2D straight-wire model. */
export function drawMagneticFieldLines2D(ctx, model, rect, gaussianSurfacePoints, { color = 'black', obstacles } = {}) {
    const lines = magneticFieldLines(model, { width: rect.width, height: rect.height });
    const candidates = [];
    for (const line of lines) {
        ctx.save();
        ctx.strokeStyle = color;
        ctx.lineWidth = 1.0;
        strokePolyline(ctx, line.points, line.closed);
        ctx.restore();
        candidates.push(...arrowCandidates(line, rect, model.fieldAt));
    }
    drawArrows(ctx, model, candidates, color, { obstacles });
    for (const line of lines) crossings(ctx, model, line.points, line.closed, gaussianSurfacePoints);
}

/**
 * The field lines of each source of an analytic 2D model on its own, drawn over each other ("show per
 * charge"): red for positive sources and blue for negative ones, as in the quiver plot. As there, the
 * uniform field is left out. Arrows keep clear of all the sources, not just the one they belong to.
 *
 * With 0 < s <= 1, part-way to the superposed field: each source's lines are those of its own field plus
 * s times all the others, and their colours fade by s to that of the superposed field's lines. At s = 1
 * they lie on those lines (each drawn once per source it belongs to).
 */
export function drawFieldLinesPerSource2D(ctx, model, rect, gaussianSurfacePoints, s = 0) {
    const view = { width: rect.width, height: rect.height };
    const faded = model.isMagnetic ? 'black' : electricLineColor(gaussianSurfacePoints);
    for (const single of model.perSourceModels(s)) {
        const options = { color: perChargeColor(single.sources[0].charge, s, faded), obstacles: model.sources };
        if (model.isMagnetic) {
            drawMagneticFieldLines2D(ctx, single, rect, gaussianSurfacePoints, options);
        } else {
            if (s > 0) options.lines = electricFieldLinesOfFirstSource(single, s, view);
            drawElectricFieldLines2D(ctx, single, rect, gaussianSurfacePoints, options);
        }
    }
    if (s > 0 && !model.isMagnetic && (model.uniform.x !== 0 || model.uniform.y !== 0)) {
        // the lines of the uniform field that touch no source belong to none of the above: fade them in
        const lines = electricFieldLines(model, view).filter(l => l.from === 'infinity' && l.to === 'infinity');
        ctx.save();
        ctx.globalAlpha *= s;
        drawElectricFieldLines2D(ctx, model, rect, gaussianSurfacePoints, { lines });
        ctx.restore();
    }
}

/** Red for a positive source, blue for a negative one, faded by s (0 to 1) to 'black' or 'grey'. */
export function perChargeColor(charge, s = 0, faded = 'black') {
    if (s === 0) return charge > 0 ? 'red' : 'blue';
    const from = charge > 0 ? [255, 0, 0] : [0, 0, 255];
    const to = faded === 'grey' ? 128 : 0;
    return `rgb(${from.map(c => Math.round(c + s * (to - c))).join(', ')})`;
}

/** Equipotentials of a 2D line-charge model: positive red, negative blue, zero grey. */
export function drawPotentialContours2D(ctx, model, rect) {
    const contours = potentialContours(model, { width: rect.width, height: rect.height });
    for (const c of contours) {
        ctx.save();
        ctx.strokeStyle = c.level > 0 ? 'red' : (c.level < 0 ? 'blue' : 'grey');
        ctx.lineWidth = 1.0;
        strokePolyline(ctx, c.points, c.closed);
        ctx.restore();
    }
}

/** Equipotentials of the 3D point-charge model, traced by the WASM module. */
export function drawPotentialContours(field, levels, ctx, color) {
    const contours = generate_potential_contours_at_levels(field, levels);
    for (let contour of contours) {
        ctx.strokeStyle = color;
        ctx.lineWidth = 1.0;
        ctx.beginPath();
        for (let i = 0; i < contour.length; i++) {
            const [x, y] = contour[i];
            if (i === 0) {
                ctx.moveTo(x, y);
            } else {
                ctx.lineTo(x, y);
            }
        }
        ctx.stroke();
    }
}
