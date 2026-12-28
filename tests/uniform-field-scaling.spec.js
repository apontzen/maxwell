// Lecture 6's conductor: charges moved to the ends must be able to cancel the uniform field on any
// screen, including after the canvas changes size with the page open.

import { test, expect, gotoExample, waitForRender, canvas } from './helpers.js';

const DESKTOP = { width: 900, height: 700 };
const PHONE = { width: 390, height: 700 };
const PHONE_LANDSCAPE = { width: 700, height: 390 };

/** Lecture 6's uniform field, and five +-q charges (or none) lined up at the ends. */
function conductor(solver, q, withCharges) {
    const charges = [];
    if (withCharges) for (let i = 0; i < 5; i++) {
        const y = 0.1 + 0.2 * i;
        charges.push({ x: 0.15, y, charge: -q, id: 2 * i }, { x: 0.85, y, charge: q, id: 2 * i + 1 });
    }
    const state = { charges, solver, plotType: 'quiver', uniformElecX: 3600, uniformElecY: 0 };
    return { attributes: { meme: JSON.stringify(state) }, state };
}

/** Amount of ink per unit area in the middle of the canvas, i.e. in the interior of the conductor. */
const interiorInk = page => canvas(page).evaluate(c => {
    const w = Math.round(0.4 * c.width), h = Math.round(0.6 * c.height);
    const d = c.getContext('2d').getImageData(Math.round(0.3 * c.width), Math.round(0.2 * c.height), w, h).data;
    let ink = 0;
    for (let i = 3; i < d.length; i += 4) ink += d[i] / 255;
    return ink / (w * h);
});

// The grid solver's field of a unit charge is 4000 / (2 pi r) rather than 20000 / (167 r), so its charges
// are made smaller to give the same field (and arrows below the maximum length, so that ink measures it)
const cases = [['electrostatic_line_charge', 2], ['electrostatic_fourier', 2 * (20000 / 167) / (4000 / (2 * Math.PI))]];

for (const [solver, q] of cases) {
    test(`${solver}: charges can cancel the uniform field at any size, and after resizing`, async ({ page }) => {
        const measure = async (withCharges) => {
            const out = [];
            await page.setViewportSize(DESKTOP);
            await gotoExample(page, conductor(solver, q, withCharges));
            out.push(await interiorInk(page));
            for (const size of [PHONE, PHONE_LANDSCAPE, DESKTOP]) {
                await page.setViewportSize(size);
                await waitForRender(page, 1);
                out.push(await interiorInk(page));
            }
            // and loaded at phone size, not just resized to it
            await page.setViewportSize(PHONE);
            await gotoExample(page, conductor(solver, q, withCharges));
            out.push(await interiorInk(page));
            return out;
        };
        const uncancelled = await measure(false), cancelled = await measure(true);
        const ratios = cancelled.map((c, i) => c / uncancelled[i]);
        for (const r of ratios) expect(r, `ink left: ${ratios.map(x => x.toFixed(2))}`).toBeLessThan(0.3);
    });
}

test('the strength of a 2D source does not depend on the canvas size', async ({ page }) => {
    await page.goto('/tests/blank.html');
    const K = await page.evaluate(async () => {
        const { makeFieldModel } = await import('/fieldmodels.js');
        return ['electrostatic_line_charge', 'magnetostatic_wire'].flatMap(kind =>
            [[668, 335], [318, 160], [800, 600]].map(([width, height]) => makeFieldModel(kind, { charges: [], width, height }).K));
    });
    expect(new Set(K).size).toBe(1);
});
