// Drag against accepted shapes, split into pressure and friction: two stacked
// bands, a crosshair, and a table behind it.

import type { Step } from "./protocol";

const NS = "http://www.w3.org/2000/svg";

function make(tag: string, attrs: Record<string, string | number>, text?: string): SVGElement {
  const el = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs)) el.setAttribute(k, String(v));
  if (text !== undefined) el.textContent = text;
  return el;
}

/** Round tick values covering `lo` to `hi`. */
function ticks(lo: number, hi: number): number[] {
  const raw = (hi - lo) / 5 || 1;
  const base = 10 ** Math.floor(Math.log10(raw));
  const step = [1, 2, 5, 10].map((k) => k * base).find((s) => s >= raw) ?? raw;
  const out: number[] = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9; v += step) out.push(v);
  return out;
}

export class Chart {
  private steps: Step[] = [];
  private hover: number | null = null;

  /** `onHover` gets the index of the shape under the pointer, or null. */
  constructor(
    private readonly svg: SVGSVGElement,
    private readonly tip: HTMLElement,
    private readonly table: HTMLTableSectionElement,
    private readonly onHover: (k: number | null) => void,
  ) {
    new ResizeObserver(() => this.draw()).observe(svg);
    const pick = (e: PointerEvent): void => {
      const { x0, dx } = this.frame();
      const k = Math.round((e.clientX - svg.getBoundingClientRect().left - x0) / dx);
      this.point(Math.min(this.steps.length - 1, Math.max(0, k)));
    };
    svg.addEventListener("pointermove", pick);
    svg.addEventListener("pointerdown", pick);
    svg.addEventListener("pointerleave", () => this.point(null));
    svg.addEventListener("blur", () => this.point(null));
    svg.addEventListener("keydown", (e) => {
      const move = { ArrowLeft: -1, ArrowRight: 1 }[e.key];
      if (!move || !this.steps.length) return;
      e.preventDefault();
      const last = this.steps.length - 1;
      this.point(Math.min(last, Math.max(0, (this.hover ?? last) + move)));
    });
  }

  private point(k: number | null): void {
    const next = this.steps.length ? k : null;
    if (next === this.hover) return;
    this.hover = next;
    this.onHover(next);
    this.draw();
  }

  set(steps: Step[]): void {
    if (steps.length === this.steps.length && steps[0]?.drag === this.steps[0]?.drag) return;
    this.steps = steps;
    if (this.hover !== null && this.hover >= steps.length) this.point(null);
    this.table.replaceChildren(
      ...steps.map((s, k) => {
        const row = document.createElement("tr");
        const cells = [
          String(k),
          s.drag.toFixed(4),
          s.pressure.toFixed(3),
          (s.drag - s.pressure).toFixed(3),
          `${(100 * s.area).toFixed(1)}%`,
        ];
        for (const v of cells) {
          row.insertCell().textContent = v;
        }
        return row;
      }),
    );
    this.draw();
  }

  private frame(): { w: number; h: number; x0: number; dx: number; hi: number; y: (v: number) => number } {
    const w = this.svg.clientWidth || 300;
    const h = this.svg.clientHeight || 150;
    const x0 = 40;
    const hi = 1.06 * Math.max(...this.steps.map((s) => s.drag));
    const y = (v: number): number => 8 + (1 - v / hi) * (h - 32);
    return { w, h, x0, dx: (w - x0 - 14) / Math.max(12, this.steps.length - 1), hi, y };
  }

  private draw(): void {
    const { svg, steps } = this;
    svg.replaceChildren();
    this.tip.hidden = true;
    if (!steps.length) return;
    const { w, h, x0, dx, hi, y } = this.frame();
    svg.setAttribute("viewBox", `0 0 ${w} ${h}`);
    const marks = ticks(0, hi);
    for (const v of marks) {
      svg.append(make("line", { x1: x0, x2: w - 8, y1: y(v), y2: y(v), class: "grid" }));
      const label = v.toFixed((marks[1] ?? 1) < 1 ? 1 : 0);
      svg.append(make("text", { x: x0 - 8, y: y(v) + 4, "text-anchor": "end" }, label));
    }
    const end = Math.max(12, steps.length - 1);
    svg.append(make("text", { x: x0, y: h - 4 }, "start"));
    svg.append(make("text", { x: x0 + end * dx, y: h - 4, "text-anchor": "end" }, `shape ${end}`));

    // Before the first move there is only one shape, so give it some width.
    const px = (k: number): number => x0 + k * dx;
    const shown = steps.length > 1 ? steps : [steps[0]!, steps[0]!];
    const wide = (k: number): number => (steps.length > 1 ? px(k) : x0 + k * 0.4 * dx);
    const band = (name: string, low: (s: Step) => number, high: (s: Step) => number): void => {
      const top = shown.map((s, k) => `${wide(k)} ${y(high(s))}`);
      const bottom = shown.map((s, k) => `${wide(k)} ${y(low(s))}`).reverse();
      svg.append(make("path", { d: `M${top.join("L")}L${bottom.join("L")}Z`, class: name.toLowerCase() }));
      // Name the band inside itself, where there is room.
      const s = shown[Math.min(2, shown.length - 1)]!;
      if (steps.length > 5 && y(low(s)) - y(high(s)) > 24) {
        const at = (y(low(s)) + y(high(s))) / 2 + 5;
        svg.append(make("text", { x: x0 + 10, y: at, class: "name" }, name));
      }
    };
    const friction = (s: Step): number => s.drag - s.pressure;
    band("Friction", () => 0, friction);
    band("Pressure", friction, (s) => s.drag);
    const line = (f: (s: Step) => number): string => shown.map((s, k) => `${wide(k)} ${y(f(s))}`).join("L");
    svg.append(make("path", { d: `M${line(friction)}`, class: "gap" }));

    if (this.hover === null) return;
    const [k, s] = [this.hover, steps[this.hover]!];
    svg.append(make("line", { x1: px(k), x2: px(k), y1: 8, y2: y(0), class: "cross" }));
    this.tip.hidden = false;
    const parts = `${s.pressure.toFixed(2)} pressure + ${friction(s).toFixed(2)} friction`;
    this.tip.textContent = `${k ? `Shape ${k}` : "Start"}: ${s.drag.toFixed(4)} = ${parts}`;
    const half = this.tip.offsetWidth / 2;
    this.tip.style.left = `${Math.max(half, Math.min(w - half, px(k)))}px`;
  }
}
