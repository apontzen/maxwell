// Direction arrows must glide along with their field lines, not judder, as a dipole is rotated.
// Drives the real drawing code (fieldline.js) with a stub canvas context that records arrow positions.

import { test, expect } from '@playwright/test';

const cases = [
    { kind: 'electrostatic_line_charge', draw: 'drawElectricFieldLines2D', ends: [[0.6374, 0.6457], [0.7500, 0.6715]] },
    { kind: 'magnetostatic_wire', draw: 'drawMagneticFieldLines2D', ends: [[0.7036, 0.5835], [0.6838, 0.7337]] },
];

for (const { kind, draw, ends } of cases) {
    test(`arrows move smoothly while a dipole is rotated (${kind})`, async ({ page }) => {
        await page.goto('/tests/blank.html');
        const { p99, n } = await page.evaluate(async ({ kind, draw, ends }) => {
            const [models, fieldline] = await Promise.all([import('/fieldmodels.js'), import('/fieldline.js')]);
            const rect = { width: 668, height: 335 };
            const [a, b] = ends.map(([x, y]) => [x * rect.width, y * rect.height]);
            const cx = (a[0] + b[0]) / 2, cy = (a[1] + b[1]) / 2;
            const r = Math.hypot(a[0] - cx, a[1] - cy), start = Math.atan2(a[1] - cy, a[0] - cx);
            const frames = [];
            for (let i = 0; i < 400; i++) {
                const t = start + i * 0.1 * Math.PI / 180, dx = r * Math.cos(t), dy = r * Math.sin(t);
                const arrows = [];
                const ctx = new Proxy({}, {   // drawDirectionArrow translates to the arrow's position
                    get: (_, key) => key === 'translate' ? (x, y) => arrows.push([x, y]) : () => {},
                    set: () => true,
                });
                const charges = [{ x: cx + dx, y: cy + dy, charge: 2 }, { x: cx - dx, y: cy - dy, charge: -2 }];
                fieldline[draw](ctx, models.makeFieldModel(kind, { charges, ...rect }), rect, []);
                frames.push(arrows);
            }
            // Deviation of each arrow from uniform motion over three frames. Arrows that appear, vanish
            // or change line (as the lines themselves reconnect) are left out.
            const nearest = (p, arrows) => arrows
                .map(q => ({ q, d: Math.hypot(p[0] - q[0], p[1] - q[1]) }))
                .reduce((m, c) => c.d < m.d ? c : m, { d: Infinity });
            const jitter = [];
            for (let i = 1; i < frames.length - 1; i++) for (const p of frames[i]) {
                const u = nearest(p, frames[i - 1]), v = nearest(p, frames[i + 1]);
                if (u.d < 12 && v.d < 12) jitter.push(Math.hypot(u.q[0] + v.q[0] - 2 * p[0], u.q[1] + v.q[1] - 2 * p[1]));
            }
            jitter.sort((x, y) => x - y);
            return { p99: jitter[Math.floor(0.99 * jitter.length)], n: jitter.length };
        }, { kind, draw, ends });
        expect(n).toBeGreaterThan(2000);
        expect(p99, '99th percentile of the frame-to-frame jitter (px)').toBeLessThan(0.2);
    });
}
