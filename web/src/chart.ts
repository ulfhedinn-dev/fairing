// Drag against accepted shapes: one line, a crosshair, and a table behind it.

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
        for (const v of [String(k), s.drag.toFixed(4), `${(100 * s.area).toFixed(1)}%`]) {
          row.insertCell().textContent = v;
        }
        return row;
      }),
    );
    this.draw();
  }

  private frame(): { w: number; h: number; x0: number; dx: number; y: (v: number) => number; lo: number; hi: number } {
    const w = this.svg.clientWidth || 300;
    const h = this.svg.clientHeight || 150;
    const x0 = 40;
    const drags = this.steps.map((s) => s.drag);
    const [min, max] = [Math.min(...drags), Math.max(...drags)];
    const pad = Math.max(0.12 * (max - min), 0.02 * max);
    const [lo, hi] = [min - pad, max + pad];
    const y = (v: number): number => 8 + ((hi - v) / (hi - lo)) * (h - 32);
    return { w, h, x0, dx: (w - x0 - 14) / Math.max(12, this.steps.length - 1), y, lo, hi };
  }

  private draw(): void {
    const { svg, steps } = this;
    svg.replaceChildren();
    this.tip.hidden = true;
    if (!steps.length) return;
    const { w, h, x0, dx, y, lo, hi } = this.frame();
    svg.setAttribute("viewBox", `0 0 ${w} ${h}`);
    for (const v of ticks(lo, hi)) {
      svg.append(make("line", { x1: x0, x2: w - 8, y1: y(v), y2: y(v), class: "grid" }));
      svg.append(make("text", { x: x0 - 8, y: y(v) + 4, "text-anchor": "end" }, v.toFixed(hi - lo < 0.5 ? 2 : 1)));
    }
    svg.append(make("text", { x: x0, y: h - 4 }, "start"));
    const end = Math.max(12, steps.length - 1);
    svg.append(make("text", { x: x0 + end * dx, y: h - 4, "text-anchor": "end" }, `shape ${end}`));
    const px = (k: number): number => x0 + k * dx;
    const d = steps.map((s, k) => `${k ? "L" : "M"}${px(k)} ${y(s.drag)}`).join("");
    svg.append(make("path", { d, class: "line" }));
    const k = this.hover ?? steps.length - 1;
    const s = steps[k]!;
    if (this.hover !== null) {
      svg.append(make("line", { x1: px(k), x2: px(k), y1: 8, y2: h - 24, class: "cross" }));
      this.tip.hidden = false;
      this.tip.textContent = `${k ? `Shape ${k}` : "Start"}: ${s.drag.toFixed(4)}`;
      const half = this.tip.offsetWidth / 2;
      this.tip.style.left = `${Math.min(w - half - 4, Math.max(half, px(k)))}px`;
    }
    svg.append(make("circle", { cx: px(k), cy: y(s.drag), r: 5, class: "dot" }));
  }
}
