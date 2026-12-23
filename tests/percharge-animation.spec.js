// Tests of the animation between the fields of the separate charges and the superposed field.

import { test, expect, waitForRender, canvasPixels, countDifferentPixels, advance, checkbox, embed } from './helpers.js';
import { makeFieldModel, LINE_CHARGE_KIND } from '../fieldmodels.js';
import { electricFieldLines, electricFieldLinesOfFirstSource } from '../fieldlines2d.js';

const W = 800, H = 400, view = { width: W, height: H };
const model = (charges, uniform = {}) => makeFieldModel(LINE_CHARGE_KIND, {
    charges: charges.map(([x, y, charge], id) => ({ x: x * W, y: y * H, charge, id })), ...uniform, ...view });

/** The largest distance from a visible point of line a to the polyline b */
function distance(a, b) {
    let worst = 0;
    for (const [x, y] of a.points) {
        if (x < 0 || y < 0 || x > W || y > H) continue;
        let best = Infinity;
        for (let i = 1; i < b.points.length; i++) {
            const [ax, ay] = b.points[i - 1], dx = b.points[i][0] - ax, dy = b.points[i][1] - ay;
            const l2 = dx * dx + dy * dy;
            const t = l2 ? Math.max(0, Math.min(1, ((x - ax) * dx + (y - ay) * dy) / l2)) : 0;
            best = Math.min(best, Math.hypot(x - ax - t * dx, y - ay - t * dy));
        }
        worst = Math.max(worst, best);
    }
    return worst;
}
const allMatch = (as, bs, tolerance) => as.every(a => bs.some(b => distance(a, b) < tolerance && distance(b, a) < tolerance));

for (const [name, m] of Object.entries({
    'unequal pair': model([[0.3, 0.5, 2], [0.7, 0.45, -1]]),
    'equal charges (stagnation point on a line)': model([[0.35, 0.5, 1], [0.65, 0.5, 1]]),
    'three charges': model([[0.3, 0.3, 2], [0.7, 0.4, -1], [0.45, 0.8, -3]]),
    'uniform field': model([[0.4, 0.4, 2], [0.6, 0.6, -1]], { uniformX: 20, uniformY: 5 }),
})) {
    test(`each charge's lines go from its own to those of the superposed field: ${name}`, () => {
        const total = electricFieldLines(m, view);
        const alone = m.perSourceModels(), start = m.perSourceModels(1e-7), end = m.perSourceModels(1);
        m.sources.forEach((c, i) => {
            const n = 5 * Math.abs(c.charge);
            const attached = total.filter(l => l.from === i || l.to === i);
            const last = electricFieldLinesOfFirstSource(end[i], 1, view);
            expect(last.length).toBe(n);
            expect(allMatch(last, attached, 0.5) && allMatch(attached, last, 0.5), `charge ${i}, s = 1`).toBe(true);
            // s -> 0: only near the charge, since a line may run into another charge however weak it is
            const angles = ls => ls.map(l => {
                const [p, q] = c.charge > 0 ? l.points : [...l.points].reverse();
                return Math.atan2(q[1] - p[1], q[0] - p[0]);
            });
            const a0 = angles(electricFieldLines(alone[i], view));
            for (const a of angles(electricFieldLinesOfFirstSource(start[i], 1e-7, view)))
                expect(Math.min(...a0.map(b => Math.abs(Math.sin((a - b) / 2)))), `charge ${i}, s = 0`).toBeLessThan(1e-3);
            // and in between there are as many lines
            for (const s of [0.1, 0.37, 0.8])
                expect(electricFieldLinesOfFirstSource(m.perSourceModels(s)[i], s, view).length).toBe(n);
        });
    });
}

const STATE = {
    charges: [{ x: 0.3, y: 0.5, charge: 2, id: 0 }, { x: 0.7, y: 0.5, charge: -1, id: 1 },
        { x: 0.5, y: 0.2, charge: 1, id: 2, isTestCharge: true }],
    solver: 'electrostatic_direct', showPotential: true, plotType: 'quiver', perCharge: false,
};
async function open(page, state) {
    const attrs = { meme: JSON.stringify({ ...STATE, ...state }), 'percharge-checkbox': 'true' };
    await page.goto(`/tests/harness.html?attrs=${encodeURIComponent(JSON.stringify(attrs))}`);
    await waitForRender(page, 1);
}
const pixels = page => canvasPixels(embed(page).locator('canvas'));

for (const state of [
    { plotType: 'quiver' }, { plotType: 'fieldline' }, { plotType: 'fieldline', solver: 'magnetostatic_wire' },
]) {
    test(`toggling "per charge" is animated (${state.solver ?? STATE.solver}, ${state.plotType})`, async ({ page }) => {
        const differs = async a => countDifferentPixels(a, await pixels(page));
        await open(page, { ...state, perCharge: true });
        const separate = await pixels(page);
        await open(page, state);
        const superposed = await pixels(page);

        for (const [from, to] of [[superposed, separate], [separate, superposed]]) {
            await checkbox(page, 'percharge').click();
            await advance(page, 250);
            const middle = await pixels(page);
            expect(countDifferentPixels(middle, from)).toBeGreaterThan(50);
            expect(countDifferentPixels(middle, to)).toBeGreaterThan(50);
            await advance(page, 50);
            expect(await differs(middle), 'still moving').toBeGreaterThan(50);
            await advance(page, 300);
            expect(await differs(to), 'finished').toBe(0);
        }

        // toggled back part-way: returns from where it was, in the time it took to get there
        await checkbox(page, 'percharge').click();
        await advance(page, 200);
        await checkbox(page, 'percharge').click();
        await advance(page, 50);
        expect(await differs(superposed)).toBeGreaterThan(50);
        await advance(page, 200);
        expect(await differs(superposed)).toBe(0);
    });
}

test('quiver: the larger arrow at each point turns into the superposed one, the smaller only fades', async ({ page }) => {
    // The arrows drawn in a frame, as their shafts, from the canvas calls
    await page.addInitScript(() => {
        const P = CanvasRenderingContext2D.prototype;
        let from, to;
        window.__arrows = [];
        for (const [name, f] of Object.entries({
            clearRect: () => { window.__arrows = []; },
            moveTo: (c, x, y) => { from = [x, y]; },
            lineTo: (c, x, y) => { to = [x, y]; },
            stroke: c => window.__arrows.push({ x: (from[0] + to[0]) / 2, y: (from[1] + to[1]) / 2,
                u: to[0] - from[0], v: to[1] - from[1], alpha: c.globalAlpha, color: c.strokeStyle }),
        })) {
            const original = P[name];
            P[name] = function (...args) { if (from || name !== 'stroke') f(this, ...args); return original.apply(this, args); };
        }
    });
    // three sources of different sizes; at (200, 100) none of the arrows reaches the maximum length
    await open(page, { perCharge: true, showPotential: false, solver: 'electrostatic_line_charge', charges: [
        { x: 0.1, y: 0.8, charge: 1, id: 0 }, { x: 0.6, y: 0.6, charge: 3, id: 1 }, { x: 0.8, y: 0.1, charge: -1, id: 2 }] });
    const at = async () => (await page.evaluate(() => window.__arrows))
        .filter(a => Math.abs(a.x - 200) < 1e-3 && Math.abs(a.y - 100) < 1e-3);
    const size = a => Math.hypot(a.u, a.v);
    const start = await at();
    expect(start.length).toBe(3);
    const largest = start.reduce((m, a, i) => size(a) > size(start[m]) ? i : m, 0);
    await checkbox(page, 'percharge').click();
    await advance(page, 250);
    const middle = await at();
    await advance(page, 400);
    const [end, ...rest] = await at();
    expect(rest).toEqual([]);
    expect(end).toMatchObject({ alpha: 1, color: '#000000' });

    expect(middle.length).toBe(3);
    const s = (middle[largest].u - start[largest].u) / (end.u - start[largest].u);
    expect(s).toBeGreaterThan(0.2);
    expect(s).toBeLessThan(0.8);
    middle.forEach((a, i) => {
        const [u, v] = i === largest ? [start[i].u + s * (end.u - start[i].u), start[i].v + s * (end.v - start[i].v)]
            : [start[i].u, start[i].v];
        expect(a.u).toBeCloseTo(u, 5);
        expect(a.v).toBeCloseTo(v, 5);
        expect(a.alpha).toBeCloseTo(i === largest ? 1 : 1 - s, 4);
        if (i !== largest) expect(a.color).toBe(start[i].color);
        else expect(a.color).not.toBe(start[i].color);
    });
});

test('perChargeAnimationMs sets the duration (0: none)', async ({ page }) => {
    await open(page, { plotType: 'fieldline', perCharge: true });
    const separate = await pixels(page);
    for (const [perChargeAnimationMs, before, after] of [[0, 0, 40], [2000, 1800, 300]]) {
        await open(page, { plotType: 'fieldline', perChargeAnimationMs });
        await checkbox(page, 'percharge').click();
        if (before) {
            await advance(page, before);
            expect(countDifferentPixels(separate, await pixels(page))).toBeGreaterThan(0);
        }
        await advance(page, after);
        expect(countDifferentPixels(separate, await pixels(page))).toBe(0);
    }
});
