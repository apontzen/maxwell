// Tests of the tickboxes of a <meme-embed> with several of them, and of what they switch on.

import {
    test, expect, waitForRender, canvasPixels, countDifferentPixels, advance, checkbox, embed,
} from './helpers.js';

const STATE = {
    charges: [{ x: 0.3, y: 0.5, charge: 2, id: 0 }, { x: 0.7, y: 0.5, charge: -1, id: 1 }],
    solver: 'electrostatic_direct', showPotential: false, plotType: 'quiver', perCharge: false,
};
const KEYS = ['fieldlines', 'percharge', 'forces', 'dipole'];

async function open(page, state, keys) {
    const attrs = { meme: JSON.stringify({ ...STATE, ...state }) };
    for (const k of keys) attrs[`${k}-checkbox`] = 'true';
    await page.goto(`/tests/harness.html?attrs=${encodeURIComponent(JSON.stringify(attrs))}`);
    await waitForRender(page, 1);
}
const pixels = page => canvasPixels(embed(page).locator('canvas'));
const boxOf = (page, key) => embed(page).locator(`.${key}-controls`).boundingBox();

for (const [name, viewport, keys] of [
    ['two tickboxes', { width: 900, height: 700 }, KEYS.slice(0, 2)],
    ['four tickboxes', { width: 900, height: 700 }, KEYS],
    ['four tickboxes on a phone', { width: 375, height: 667 }, KEYS],
]) {
    test(`${name} do not overlap, lie on the canvas and can be clicked`, async ({ page }) => {
        await page.setViewportSize(viewport);
        await open(page, {}, keys.slice(0, 1));
        const alone = await boxOf(page, keys[0]);
        await open(page, {}, keys);
        const canvas = await embed(page).locator('canvas').boundingBox();
        const boxes = [];
        for (const k of keys) boxes.push(await boxOf(page, k));
        boxes.forEach((a, i) => {
            expect(a.x).toBeGreaterThanOrEqual(canvas.x);
            expect(a.x + a.width).toBeLessThanOrEqual(canvas.x + canvas.width);
            expect(a.y).toBeGreaterThanOrEqual(canvas.y);
            expect(a.y + a.height).toBeLessThanOrEqual(canvas.y + canvas.height);
            for (const b of boxes.slice(i + 1)) {
                const apart = a.x + a.width <= b.x + 0.1 || b.x + b.width <= a.x + 0.1
                    || a.y + a.height <= b.y + 0.1 || b.y + b.height <= a.y + 0.1;
                expect(apart, `${JSON.stringify(a)} and ${JSON.stringify(b)}`).toBe(true);
            }
        });
        // where a single tickbox would be, if they fit in one row
        if (viewport.width > 500) {
            expect(boxes[0].x).toBeCloseTo(alone.x, 1);
            expect(boxes[0].y).toBeCloseTo(alone.y, 1);
        }
        for (const k of keys) {
            await checkbox(page, k).click();
            await advance(page);
            await expect(checkbox(page, k)).toBeChecked();
        }
    });
}

for (const perCharge of [false, true]) {
    test(`linesPerUnitCharge given with a quiver plot applies on switching to field lines (perCharge: ${perCharge})`, async ({ page }) => {
        const keys = ['fieldlines', 'percharge'];
        const direct = async extra => {
            await open(page, { perCharge, plotType: 'fieldline', ...extra }, keys);
            return pixels(page);
        };
        const dense = await direct({ linesPerUnitCharge: 10 });
        const normal = await direct({});
        expect(countDifferentPixels(dense, normal)).toBeGreaterThan(100);

        await open(page, { perCharge, linesPerUnitCharge: 10 }, keys);
        await checkbox(page, 'fieldlines').click();
        await advance(page);
        expect(countDifferentPixels(dense, await pixels(page))).toBe(0);
    });
}

// Safari on iPad selects and highlights the canvas on dragging with a trackpad if this is not set
test('the canvas cannot be selected', async ({ page }) => {
    await open(page, {}, []);
    await expect(embed(page).locator('canvas')).toHaveCSS('user-select', 'none');
});
