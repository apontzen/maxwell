// Tests of the animation between the fields of the separate charges and the superposed field in quiver mode.

import { test, expect, waitForRender, canvasPixels, countDifferentPixels, advance, checkbox, embed } from './helpers.js';

const STATE = {
    charges: [{ x: 0.3, y: 0.5, charge: 2, id: 0 }, { x: 0.7, y: 0.5, charge: -1, id: 1 },
        { x: 0.5, y: 0.2, charge: 1, id: 2, isTestCharge: true }],
    solver: 'electrostatic_direct', showPotential: true, plotType: 'quiver', perCharge: false,
};
async function open(page, state, otherTickboxes = []) {
    const attrs = { meme: JSON.stringify({ ...STATE, ...state }), 'percharge-checkbox': 'true' };
    for (const k of otherTickboxes) attrs[`${k}-checkbox`] = 'true';
    await page.goto(`/tests/harness.html?attrs=${encodeURIComponent(JSON.stringify(attrs))}`);
    await waitForRender(page, 1);
}
const pixels = page => canvasPixels(embed(page).locator('canvas'));

for (const state of [{ plotType: 'quiver' }, { plotType: 'quiver', solver: 'magnetostatic_wire' }]) {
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

for (const solver of ['electrostatic_direct', 'magnetostatic_wire']) {
    test(`field lines switch at once (${solver})`, async ({ page }) => {
        await open(page, { solver, plotType: 'fieldline', perCharge: true });
        const separate = await pixels(page);
        await open(page, { solver, plotType: 'fieldline' });
        const superposed = await pixels(page);
        for (const expected of [separate, superposed]) {
            await checkbox(page, 'percharge').click();
            await advance(page, 40);
            expect(countDifferentPixels(expected, await pixels(page))).toBe(0);
        }
    });
}

test('switching to field lines ends the quiver animation', async ({ page }) => {
    await open(page, { plotType: 'fieldline', perCharge: true }, ['fieldlines']);
    const separate = await pixels(page);
    await open(page, {}, ['fieldlines']);
    await checkbox(page, 'percharge').click();
    await advance(page, 100);
    await checkbox(page, 'fieldlines').click();
    await advance(page, 40);
    expect(countDifferentPixels(separate, await pixels(page))).toBe(0);
});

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
    await open(page, { plotType: 'quiver', perCharge: true });
    const separate = await pixels(page);
    for (const [perChargeAnimationMs, before, after] of [[0, 0, 40], [2000, 1800, 300]]) {
        await open(page, { plotType: 'quiver', perChargeAnimationMs });
        await checkbox(page, 'percharge').click();
        if (before) {
            await advance(page, before);
            expect(countDifferentPixels(separate, await pixels(page))).toBeGreaterThan(0);
        }
        await advance(page, after);
        expect(countDifferentPixels(separate, await pixels(page))).toBe(0);
    }
});
