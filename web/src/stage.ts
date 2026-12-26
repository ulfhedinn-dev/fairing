// Draws the tunnel: the field, the smoke, the body and the push on its outline.

import { CENTRE, GRID, type Point } from "./protocol";

export type View = "speed" | "pressure" | "spin" | "influence";

type Rgb = readonly [number, number, number];

const BODY = "#f4efe4";
const INK = "#121110";
const PUSH = "#ff5a36";
const LINES = 46;
/** Length of the longest arrow, in cells. */
const LONGEST = 7;
/** Frames between puffs on one smoke line. */
const PUFF = 13;

/** Colour stops over the range of each view. Middles and lows are near black. */
const RAMPS: Record<View, { from: number; to: number; stops: Rgb[] }> = {
  speed: { from: 0, to: 1.5, stops: [[14, 14, 14], [18, 36, 38], [32, 78, 80], [92, 158, 150]] },
  pressure: {
    from: -1.2,
    to: 1.2,
    stops: [[96, 190, 226], [30, 88, 116], [18, 18, 18], [122, 84, 14], [240, 190, 70]],
  },
  spin: {
    from: -0.35,
    to: 0.35,
    stops: [[96, 190, 226], [30, 88, 116], [18, 18, 18], [122, 84, 14], [240, 190, 70]],
  },
  influence: { from: 0, to: 1, stops: [[14, 14, 14], [74, 26, 20], [176, 60, 36], [255, 176, 140]] },
};

function lookup(view: View): Uint8ClampedArray {
  const { stops } = RAMPS[view];
  const table = new Uint8ClampedArray(3 * 256);
  for (let i = 0; i < 256; i++) {
    const t = (i / 255) * (stops.length - 1);
    const k = Math.min(Math.floor(t), stops.length - 2);
    for (let c = 0; c < 3; c++) {
      const [a, b] = [stops[k]![c]!, stops[k + 1]![c]!];
      table[3 * i + c] = a + (t - k) * (b - a);
    }
  }
  return table;
}

const TABLES = {
  speed: lookup("speed"),
  pressure: lookup("pressure"),
  spin: lookup("spin"),
  influence: lookup("influence"),
};

export interface Scene {
  outline: Point[];
  /** Which way each outline point should go to cut drag. Empty when unknown. */
  push: Point[];
  /** The starting outline, or the covered shape. */
  ghost: Point[];
  covered: boolean;
}

function context(canvas: HTMLCanvasElement): CanvasRenderingContext2D {
  const c = canvas.getContext("2d");
  if (!c) throw new Error("This browser cannot draw on a canvas.");
  return c;
}

export class Stage {
  view: View = "speed";
  private readonly ctx: CanvasRenderingContext2D;
  private readonly tiles = document.createElement("canvas");
  private readonly smoke = document.createElement("canvas");
  private readonly image: ImageData;
  private field: Float32Array | null = null;
  private influence: Float32Array | null = null;
  private scene: Scene = { outline: [], push: [], ghost: [], covered: false };
  private particles: { x: number; y: number }[] = [];
  private clock = 0;
  private scale = 1;
  private origin: Point = [0, 0];
  private stroke: Point[] = [];
  private readonly still = matchMedia("(prefers-reduced-motion: reduce)");

  constructor(private readonly canvas: HTMLCanvasElement) {
    this.ctx = context(canvas);
    this.tiles.width = GRID.nx;
    this.tiles.height = GRID.ny;
    this.image = new ImageData(GRID.nx, GRID.ny);
    new ResizeObserver(() => this.resize()).observe(canvas);
    this.resize();
    const frame = (): void => {
      this.draw();
      requestAnimationFrame(frame);
    };
    requestAnimationFrame(frame);
  }

  private resize(): void {
    const ratio = Math.min(devicePixelRatio || 1, 2);
    const w = Math.max(1, Math.round(this.canvas.clientWidth * ratio));
    const h = Math.max(1, Math.round(this.canvas.clientHeight * ratio));
    if (w === this.canvas.width && h === this.canvas.height) return;
    for (const c of [this.canvas, this.smoke]) {
      c.width = w;
      c.height = h;
    }
    // Fill the frame and keep the body in it. The tunnel may be cropped.
    this.scale = Math.max(w / GRID.nx, h / GRID.ny);
    const spare = w - GRID.nx * this.scale;
    const x = Math.min(0, Math.max(spare, w * 0.42 - CENTRE[0] * this.scale));
    this.origin = [x, (h - GRID.ny * this.scale) / 2];
  }

  /** From the page to the lattice. */
  locate(clientX: number, clientY: number): Point {
    const r = this.canvas.getBoundingClientRect();
    const k = this.canvas.width / r.width;
    return [
      ((clientX - r.left) * k - this.origin[0]) / this.scale - 0.5,
      ((clientY - r.top) * k - this.origin[1]) / this.scale - 0.5,
    ];
  }

  private x(v: number): number {
    return this.origin[0] + (v + 0.5) * this.scale;
  }

  private y(v: number): number {
    return this.origin[1] + (v + 0.5) * this.scale;
  }

  update(field: Float32Array, influence: Float32Array): void {
    this.field = field;
    this.influence = influence;
    this.paint();
  }

  show(scene: Scene): void {
    this.scene = scene;
  }

  sketch(stroke: Point[]): void {
    this.stroke = stroke;
  }

  setView(view: View): void {
    this.view = view;
    this.paint();
  }

  private paint(): void {
    const { field, influence } = this;
    if (!field || !influence) return;
    const { nx, ny } = GRID;
    const table = TABLES[this.view];
    const { from, to } = RAMPS[this.view];
    let peak = 0;
    if (this.view === "influence") for (const v of influence) peak = Math.max(peak, v);
    const at = (x: number, y: number, c: number): number => field[4 * (y * nx + x) + c]!;
    const value = (x: number, y: number): number => {
      if (this.view === "speed") return Math.hypot(at(x, y, 0), at(x, y, 1));
      if (this.view === "pressure") return at(x, y, 2);
      if (this.view === "influence") return Math.sqrt(influence[y * nx + x]! / (peak || 1));
      const [l, r] = [Math.max(x - 1, 0), Math.min(x + 1, nx - 1)];
      const [d, u] = [Math.max(y - 1, 0), Math.min(y + 1, ny - 1)];
      return (at(r, y, 1) - at(l, y, 1)) / (r - l) - (at(x, u, 0) - at(x, d, 0)) / (u - d);
    };
    const px = this.image.data;
    for (let y = 0; y < ny; y++) {
      for (let x = 0; x < nx; x++) {
        const t = (value(x, y) - from) / (to - from);
        const i = 3 * Math.round(255 * Math.min(1, Math.max(0, t)));
        const o = 4 * (y * nx + x);
        px[o] = table[i]!;
        px[o + 1] = table[i + 1]!;
        px[o + 2] = table[i + 2]!;
        px[o + 3] = 255;
      }
    }
    context(this.tiles).putImageData(this.image, 0, 0);
  }

  /** Velocity at a point, or null outside the tunnel or inside the body. */
  private velocity(x: number, y: number): Point | null {
    const { nx, ny } = GRID;
    const f = this.field;
    if (!f || x < 0 || y < 0 || x >= nx - 1 || y >= ny - 1) return null;
    const [i, j] = [Math.floor(x), Math.floor(y)];
    const [a, b] = [x - i, y - j];
    const k = 4 * (j * nx + i);
    if (f[k + 3]! + f[k + 7]! + f[k + 4 * nx + 3]! + f[k + 4 * nx + 7]! >= 4) return null;
    const mix = (c: number): number =>
      (1 - b) * ((1 - a) * f[k + c]! + a * f[k + 4 + c]!) +
      b * ((1 - a) * f[k + 4 * nx + c]! + a * f[k + 4 * nx + 4 + c]!);
    return [mix(0), mix(1)];
  }

  private blow(): void {
    const c = context(this.smoke);
    const { width, height } = this.smoke;
    if (this.still.matches) {
      c.clearRect(0, 0, width, height);
      c.strokeStyle = "rgb(244 239 228 / 0.34)";
      c.lineWidth = Math.max(1, this.scale * 0.16);
      for (let l = 0; l < LINES; l++) {
        let [x, y] = [0, ((l + 0.5) / LINES) * GRID.ny - 0.5];
        c.beginPath();
        c.moveTo(this.x(x), this.y(y));
        for (let s = 0; s < 900; s++) {
          const v = this.velocity(x, y);
          if (!v) break;
          x += 0.5 * v[0];
          y += 0.5 * v[1];
          c.lineTo(this.x(x), this.y(y));
        }
        c.stroke();
      }
      return;
    }
    c.globalCompositeOperation = "destination-out";
    c.fillStyle = "rgb(0 0 0 / 0.055)";
    c.fillRect(0, 0, width, height);
    c.globalCompositeOperation = "source-over";
    // Each line gives off a puff in turn, so the front is never a straight wall.
    for (let l = 0; l < LINES; l++) {
      if ((this.clock + 5 * l) % PUFF === 0) {
        this.particles.push({ x: 0, y: ((l + 0.5) / LINES) * GRID.ny - 0.5 });
      }
    }
    this.clock++;
    c.strokeStyle = "rgb(244 239 228 / 0.3)";
    c.lineWidth = Math.max(1, this.scale * 0.17);
    c.lineCap = "round";
    c.beginPath();
    this.particles = this.particles.filter((p) => {
      const v = this.velocity(p.x, p.y);
      if (!v) return false;
      const w = this.velocity(p.x + 0.45 * v[0], p.y + 0.45 * v[1]) ?? v;
      c.moveTo(this.x(p.x), this.y(p.y));
      p.x += 0.9 * w[0];
      p.y += 0.9 * w[1];
      c.lineTo(this.x(p.x), this.y(p.y));
      return true;
    });
    c.stroke();
    // Smoke caught in a dead wake would pile up for ever.
    if (this.particles.length > 4000) this.particles.splice(0, 400);
  }

  private trace(points: Point[], closed = true): void {
    this.ctx.beginPath();
    points.forEach(([x, y], k) => {
      if (k === 0) this.ctx.moveTo(this.x(x), this.y(y));
      else this.ctx.lineTo(this.x(x), this.y(y));
    });
    if (closed) this.ctx.closePath();
  }

  private draw(): void {
    const { ctx, scene, scale } = this;
    const { width, height } = this.canvas;
    ctx.fillStyle = INK;
    ctx.fillRect(0, 0, width, height);
    if (this.field) {
      ctx.imageSmoothingEnabled = true;
      ctx.imageSmoothingQuality = "high";
      const [x, y] = this.origin;
      ctx.drawImage(this.tiles, x, y, GRID.nx * scale, GRID.ny * scale);
      this.blow();
      ctx.drawImage(this.smoke, 0, 0);
    }
    const line = Math.max(1, scale * 0.28);
    if (scene.outline.length) {
      this.trace(scene.outline);
      ctx.fillStyle = BODY;
      ctx.fill();
    }
    if (scene.ghost.length) {
      this.trace(scene.ghost);
      if (scene.covered) {
        ctx.fillStyle = "#c9c1af";
        ctx.fill();
      } else {
        // A dark dash over a light one shows on the body and off it.
        ctx.lineWidth = line;
        ctx.setLineDash([line * 3, line * 3]);
        ctx.strokeStyle = "#8d8676";
        ctx.stroke();
        ctx.setLineDash([]);
      }
    }
    if (scene.push.length) {
      ctx.strokeStyle = PUSH;
      ctx.fillStyle = PUSH;
      ctx.lineWidth = line;
      ctx.lineCap = "round";
      scene.push.forEach((move, k) => {
        const from = scene.outline[k];
        const [dx, dy] = [LONGEST * move[0], LONGEST * move[1]];
        const size = Math.hypot(dx, dy);
        if (k % 5 !== 0 || !from || size < 0.5) return;
        const [ax, ay] = [this.x(from[0]), this.y(from[1])];
        const [bx, by] = [ax + dx * scale, ay + dy * scale];
        const [ux, uy] = [dx / size, dy / size];
        const head = scale * Math.min(1.1, 0.6 * size);
        ctx.beginPath();
        ctx.moveTo(ax, ay);
        ctx.lineTo(bx - ux * head * 0.8, by - uy * head * 0.8);
        ctx.stroke();
        ctx.beginPath();
        ctx.moveTo(bx, by);
        ctx.lineTo(bx - head * (ux - 0.55 * uy), by - head * (uy + 0.55 * ux));
        ctx.lineTo(bx - head * (ux + 0.55 * uy), by - head * (uy - 0.55 * ux));
        ctx.fill();
      });
    }
    if (this.stroke.length > 1) {
      this.trace(this.stroke, false);
      ctx.strokeStyle = PUSH;
      ctx.lineWidth = line * 2;
      ctx.lineJoin = "round";
      ctx.stroke();
    }
  }
}
