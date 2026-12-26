// Starting shapes, and turning a pointer stroke into one.

import { CENTRE, DIAMETER, type Point } from "./protocol";

const circle = (n: number, r: (t: number) => number): Point[] =>
  Array.from({ length: n }, (_, k) => {
    const t = (2 * Math.PI * k) / n;
    return [r(t) * Math.cos(t), r(t) * Math.sin(t)];
  });

const box = (w: number, h: number): Point[] => [
  [-w, -h],
  [w, -h],
  [w, h],
  [-w, h],
];

/** Unit-free outlines. The flow comes from the left. */
export const PRESETS = {
  circle: { name: "Circle", points: circle(180, () => 1) },
  square: { name: "Square", points: box(1, 1) },
  plate: { name: "Plate", points: box(0.5, 1.6) },
  wedge: { name: "Wedge", points: [[-0.8, -1.1], [1.2, -0.15], [1.2, 0.15], [-0.8, 1.1]] },
  heart: {
    name: "Heart",
    points: Array.from({ length: 160 }, (_, k): Point => {
      const t = (2 * Math.PI * (k + 0.5)) / 160;
      const across = 16 * Math.sin(t) ** 3;
      const along = 13 * Math.cos(t) - 5 * Math.cos(2 * t) - 2 * Math.cos(3 * t) - Math.cos(4 * t);
      return [-along / 16, across / 16];
    }),
  },
} satisfies Record<string, { name: string; points: Point[] }>;

export type PresetName = keyof typeof PRESETS;

export function signedArea(p: readonly Point[]): number {
  let sum = 0;
  for (let i = 0; i < p.length; i++) {
    const [ax, ay] = p[i]!;
    const [bx, by] = p[(i + 1) % p.length]!;
    sum += ax * by - bx * ay;
  }
  return sum / 2;
}

function centroid(p: readonly Point[]): Point {
  const area = signedArea(p);
  let [x, y] = [0, 0];
  for (let i = 0; i < p.length; i++) {
    const [ax, ay] = p[i]!;
    const [bx, by] = p[(i + 1) % p.length]!;
    const c = ax * by - bx * ay;
    x += (ax + bx) * c;
    y += (ay + by) * c;
  }
  return [x / (6 * area), y / (6 * area)];
}

/** Scales an outline to the standard area and puts it in the standard place. */
export function place(points: readonly Point[]): Point[] {
  const [cx, cy] = centroid(points);
  const k = Math.sqrt((Math.PI * DIAMETER ** 2) / 4 / Math.abs(signedArea(points)));
  return points.map(([x, y]) => [CENTRE[0] + k * (x - cx), CENTRE[1] + k * (y - cy)]);
}

/** Where segments `ab` and `cd` cross, if they do. */
function crossing(a: Point, b: Point, c: Point, d: Point): Point | null {
  const [rx, ry] = [b[0] - a[0], b[1] - a[1]];
  const [sx, sy] = [d[0] - c[0], d[1] - c[1]];
  const det = rx * sy - ry * sx;
  if (Math.abs(det) < 1e-12) return null;
  const t = ((c[0] - a[0]) * sy - (c[1] - a[1]) * sx) / det;
  const u = ((c[0] - a[0]) * ry - (c[1] - a[1]) * rx) / det;
  return t > 0 && t < 1 && u > 0 && u < 1 ? [a[0] + t * rx, a[1] + t * ry] : null;
}

/**
 * Cuts a stroke down to its largest simple loop. Nobody ends a loop exactly
 * where it began, so strokes usually overshoot and cross themselves.
 */
function largestLoop(stroke: Point[]): Point[] {
  let loop = stroke;
  for (let pass = 0; pass < 20; pass++) {
    const n = loop.length;
    let best: Point[] | null = null;
    for (let i = 0; i < n; i++) {
      for (let j = i + 2; j < n; j++) {
        if (i === 0 && j === n - 1) continue;
        const at = crossing(loop[i]!, loop[i + 1]!, loop[j]!, loop[(j + 1) % n]!);
        if (!at) continue;
        const inner = [at, ...loop.slice(i + 1, j + 1)];
        const outer = [at, ...loop.slice(j + 1), ...loop.slice(0, i + 1)];
        for (const half of [inner, outer]) {
          if (!best || Math.abs(signedArea(half)) > Math.abs(signedArea(best))) best = half;
        }
      }
    }
    if (!best) break;
    loop = best;
  }
  return loop;
}

/**
 * Turns a stroke into an outline, or returns null if there is nothing to use.
 * With `mirror`, the half of the stroke with more area is reflected.
 */
export function fromStroke(raw: readonly Point[], mirror: boolean): Point[] | null {
  if (raw.length < 8) return null;
  const stroke = largestLoop([...raw]);
  const xs = stroke.map((p) => p[0]);
  const ys = stroke.map((p) => p[1]);
  const span = Math.max(Math.max(...xs) - Math.min(...xs), Math.max(...ys) - Math.min(...ys));
  if (span < 4 || Math.abs(signedArea(stroke)) < 0.03 * span * span) return null;
  // The solver reflects the upper half, so give it the line to reflect about.
  const mid = centroid(stroke)[1];
  const upper = Math.max(...ys) - mid;
  const lower = mid - Math.min(...ys);
  const flip = mirror && upper < lower;
  return place(stroke.map(([x, y]) => [x, flip ? 2 * mid - y : y]));
}
