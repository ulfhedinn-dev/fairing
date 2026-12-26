import "./style.css";
import { Chart } from "./chart";
import { Phase, type FromWorker, type Point, type StartOptions, type ToWorker } from "./protocol";
import { PRESETS, fromStroke, place, type PresetName } from "./shapes";
import { Stage, type View } from "./stage";
import SolverWorker from "./worker?worker&inline";

function $<T extends Element = HTMLElement>(id: string): T {
  const el = document.getElementById(id);
  if (!el) throw new Error(`#${id} is missing`);
  return el as unknown as T;
}

const ui = {
  stage: document.querySelector<HTMLElement>(".stage")!,
  canvas: $<HTMLCanvasElement>("tunnel"),
  result: $("result"),
  saving: $("saving"),
  savingNote: $("saving-note"),
  hint: $("hint"),
  reshape: $<HTMLButtonElement>("reshape"),
  again: $<HTMLButtonElement>("again"),
  status: $("status"),
  key: $("key"),
  shapes: $("shapes"),
  reynolds: $<HTMLInputElement>("reynolds"),
  reynoldsValue: $("reynolds-value"),
  reynoldsNote: $("reynolds-note"),
  mirror: $<HTMLInputElement>("mirror"),
  mirrorNote: $("mirror-note"),
  arrows: $<HTMLInputElement>("arrows"),
  check: $<HTMLButtonElement>("check"),
  proof: $("proof"),
  historyNote: $("history-note"),
  save: $<HTMLButtonElement>("save"),
};

type Source = { kind: PresetName; points: Point[] } | { kind: "drawn"; points: Point[] };

/** Above this a blunt body really sheds vortices, so symmetry is imposed. */
const STEADY_LIMIT = 45;

const state = {
  source: { kind: "circle", points: place(PRESETS.circle.points) } as Source,
  drawn: null as Point[] | null,
  cover: false,
  run: 0,
  reshaping: false,
  checking: false,
  drawing: false,
  loaded: false,
  phase: Phase.Flow as Phase,
  outline: new Float64Array(0) as Float64Array,
  outlines: [] as Point[][],
  hovered: null as number | null,
  drags: [] as number[],
};

const stage = new Stage(ui.canvas);
const chart = new Chart($<SVGSVGElement>("chart"), $("tip"), $<HTMLTableSectionElement>("table"), (k) => {
  state.hovered = k;
  show();
  showResult();
});
const worker = new SolverWorker();
const send = (m: ToWorker): void => worker.postMessage(m);

/** The slider runs from 5 to 100 on a logarithmic scale. */
const reynolds = (): number => Math.round(5 * 20 ** (Number(ui.reynolds.value) / 100));

const KEYS: Record<View, string> = {
  speed: "Dark is still, bright is fast. The white lines are smoke.",
  pressure: "Yellow pushes, blue pulls. The body feels the difference.",
  spin: "How fast the fluid turns: blue one way, yellow the other.",
  influence: "Where a small push on the fluid would change the drag most.",
};

function reynoldsNote(re: number): string {
  if (re < 12) return "Thick, syrupy flow. Friction does most of the work.";
  if (re < 60) return "Like a half-millimetre grain of sand sinking in water.";
  return "Inertia takes over, and a blunt back drags a long wake.";
}

function showFlow(): void {
  const re = reynolds();
  ui.reynoldsValue.textContent = String(re);
  ui.reynoldsNote.textContent = reynoldsNote(re);
  const forced = re > STEADY_LIMIT;
  ui.mirror.disabled = forced;
  if (forced) ui.mirror.checked = true;
  ui.mirrorNote.textContent = forced
    ? `Always on above ${STEADY_LIMIT}. A real wake would start to swing here, and this holds it steady.`
    : "Turn it off to let a lopsided shape stay lopsided.";
}

function start(reshape = false): void {
  if (!state.loaded) return;
  state.run++;
  state.reshaping = reshape;
  state.checking = false;
  state.outlines = [];
  state.drags = [];
  state.hovered = null;
  state.phase = Phase.Flow;
  ui.proof.hidden = true;
  chart.set([]);
  const options: StartOptions = {
    points: state.source.points,
    reynolds: reynolds(),
    mirror: ui.mirror.checked,
    cover: state.cover,
  };
  send({ type: "start", run: state.run, options, reshape });
  refresh();
}

function setReshaping(on: boolean): void {
  state.reshaping = on;
  send({ type: "reshape", on });
  refresh();
}

function describe(): string {
  if (!state.loaded) return "Loading the solver";
  if (state.phase === Phase.Unsteady) return "This flow won’t settle. Try a lower Reynolds number.";
  if (state.checking) return "Checking the gradient";
  const [first, last] = [state.drags[0] ?? 0, state.drags.at(-1) ?? 0];
  if (state.phase === Phase.Optimal && state.cover && last >= first) {
    return "Done. In this flow, no cover it found beats the bare shape.";
  }
  if (state.phase === Phase.Optimal) return "Done. No small, smooth change cuts the drag further.";
  const count = state.drags.length - 1;
  if (state.reshaping) {
    const doing = state.phase === Phase.Flow ? "settling the flow" : "finding the best move";
    return count < 1 ? `Starting: ${doing}` : `Shape ${count}: ${doing}`;
  }
  if (state.phase === Phase.Ready) return count < 1 ? "Ready to reshape" : `Paused at shape ${count}`;
  return "Settling the flow";
}

/** The big number: how the shape on show compares with the first one. */
function showResult(): void {
  const first = state.drags[0];
  const shown = state.drags[state.hovered ?? state.drags.length - 1];
  const moved = first !== undefined && shown !== undefined && state.drags.length > 1;
  ui.result.hidden = !moved || state.drawing;
  if (!moved) return;
  const change = 100 * (shown / first - 1);
  ui.saving.textContent = `${change <= 0 ? "−" : "+"}${Math.abs(change).toFixed(1)}%`;
  const from = state.cover ? "than the bare shape" : "than the shape it started as";
  ui.savingNote.textContent = `${change <= 0 ? "less" : "more"} drag ${from}`;
}

function refresh(): void {
  const over = state.phase === Phase.Optimal || state.phase === Phase.Unsteady;
  ui.reshape.textContent = state.reshaping && !over ? "Pause" : "Reshape";
  ui.historyNote.textContent = state.cover
    ? "Shape 1 is a loose wrapping, which it then tightens."
    : "A longer body has less pressure drag and more friction. It stops where the trade no longer pays. Point at the chart to see an earlier shape.";
  ui.reshape.disabled = !state.loaded || over || state.checking || state.drawing;
  ui.again.disabled = !state.loaded || state.drawing;
  const settled = state.phase === Phase.Ready || state.phase === Phase.Optimal;
  ui.check.disabled = !settled || state.checking || (state.reshaping && !over);
  if (!state.checking) ui.check.textContent = "Check it";
  ui.save.disabled = state.outline.length === 0;
  ui.status.textContent = describe();

  showResult();
}

/** Every fourth pair of numbers: 0 for positions, 2 for moves. */
function pairs(v: Float64Array, offset: 0 | 2): Point[] {
  return Array.from({ length: v.length / 4 }, (_, k) => [v[4 * k + offset]!, v[4 * k + offset + 1]!]);
}

const points = (outline: Float64Array): Point[] => pairs(outline, 0);

function show(): void {
  const past = state.hovered === null ? undefined : state.outlines[state.hovered];
  const outline = past ?? points(state.outline);
  const known = state.drags.length > (state.cover ? 1 : 0);
  const arrows = ui.arrows.checked && !past && known && state.phase !== Phase.Optimal;
  stage.show({
    outline,
    push: arrows ? pairs(state.outline, 2) : [],
    ghost: state.outlines[0] ?? [],
    covered: state.cover,
  });
}

function fail(message: string): void {
  ui.status.textContent = "The solver could not start. It needs a browser with WebAssembly SIMD.";
  console.error(message);
}

function receive({ data }: MessageEvent<FromWorker>): void {
  if (data.type === "ready") {
    state.loaded = true;
    start();
    return;
  }
  if (data.type === "failed") {
    fail(data.message);
    return;
  }
  if (data.run !== state.run) return;
  switch (data.type) {
    case "refused":
      state.phase = Phase.Unsteady;
      refresh();
      ui.status.textContent = {
        edge: "That shape is too long for the tunnel. Try one that is less stretched.",
        small: "That shape is too thin for the solver to see.",
        tangled: "That outline crosses itself. Try drawing it again.",
      }[data.reason];
      break;
    case "frame": {
      state.phase = data.phase;
      state.outline = data.outline;
      state.drags = data.history.map((s) => s.drag);
      state.outlines.push(...data.accepted.map(points));
      stage.update(data.field, data.influence);
      chart.set(data.history);
      show();
      refresh();
      break;
    }
    case "checking":
      ui.check.textContent = `Checking, ${Math.round(100 * data.progress)}%`;
      break;
    case "checked": {
      state.checking = false;
      ui.proof.hidden = false;
      $("adjoint").textContent = data.adjoint.toFixed(7);
      $("difference").textContent = data.difference.toFixed(7);
      const gap = Math.abs(data.adjoint / data.difference - 1);
      $("gap").textContent = `${(100 * gap).toPrecision(2)}%`;
      refresh();
      break;
    }
  }
}

// Starting shapes.

const icon = (p: readonly Point[]): string => {
  const placed = place(p);
  const xs = placed.map((q) => q[0]);
  const ys = placed.map((q) => q[1]);
  const [cx, cy] = [(Math.min(...xs) + Math.max(...xs)) / 2, (Math.min(...ys) + Math.max(...ys)) / 2];
  const path = placed.map(([x, y]) => `${(x - cx).toFixed(2)},${(y - cy).toFixed(2)}`).join(" ");
  return `<svg viewBox="-20 -16 40 32" aria-hidden="true"><polygon points="${path}"/></svg>`;
};

function listShapes(): void {
  const entries = Object.entries(PRESETS) as [PresetName, (typeof PRESETS)[PresetName]][];
  const presets = entries.map(([id, p]) => ({ id: id as Source["kind"], name: p.name, art: icon(p.points) }));
  const pen = '<svg class="pen" viewBox="-20 -16 40 32" aria-hidden="true"><path d="M-14 4c3-14 12-13 13-4s9 9 15-6"/></svg>';
  ui.shapes.replaceChildren(
    ...[...presets, { id: "drawn" as const, name: "Draw one", art: state.drawn ? icon(state.drawn) : pen }].map(
      ({ id, name, art }) => {
        const b = document.createElement("button");
        b.type = "button";
        b.id = `shape-${id}`;
        b.setAttribute("role", "radio");
        b.setAttribute("aria-checked", String(state.drawing ? id === "drawn" : id === state.source.kind));
        b.innerHTML = art;
        b.append(name);
        b.onclick = () => (id === "drawn" ? setDrawing(true) : choose(id));
        return b;
      },
    ),
  );
}

function choose(id: PresetName): void {
  setDrawing(false);
  state.source = { kind: id, points: place(PRESETS[id].points) };
  listShapes();
  start();
}

function hint(text: string | null): void {
  ui.hint.hidden = text === null;
  ui.hint.textContent = text;
}

function setDrawing(on: boolean): void {
  state.drawing = on;
  if (on && state.reshaping) setReshaping(false);
  ui.stage.classList.toggle("drawing", on);
  hint(on ? "Draw an outline here, in one stroke" : null);
  if (on) ui.stage.scrollIntoView({ block: "start", behavior: "smooth" });
  listShapes();
  refresh();
}

let stroke: Point[] = [];
ui.canvas.addEventListener("pointerdown", (e) => {
  if (!state.drawing) return;
  ui.canvas.setPointerCapture(e.pointerId);
  stroke = [stage.locate(e.clientX, e.clientY)];
});
ui.canvas.addEventListener("pointermove", (e) => {
  if (!state.drawing || !stroke.length) return;
  const p = stage.locate(e.clientX, e.clientY);
  const last = stroke.at(-1)!;
  if (Math.hypot(p[0] - last[0], p[1] - last[1]) > 0.4) stroke.push(p);
  stage.sketch(stroke);
});
const finish = (): void => {
  if (!state.drawing || !stroke.length) return;
  const outline = fromStroke(stroke, ui.mirror.checked);
  stroke = [];
  stage.sketch([]);
  if (!outline) {
    hint("That was too small to use. Draw a bigger loop");
    return;
  }
  state.drawn = outline;
  state.source = { kind: "drawn", points: outline };
  setDrawing(false);
  start();
};
ui.canvas.addEventListener("pointerup", finish);
ui.canvas.addEventListener("pointercancel", () => {
  stroke = [];
  stage.sketch([]);
});
window.addEventListener("keydown", (e) => {
  if (e.key === "Escape" && state.drawing) setDrawing(false);
});

// Controls.

ui.reshape.onclick = () => setReshaping(!state.reshaping);
ui.again.onclick = () => start();
ui.reynolds.oninput = showFlow;
ui.reynolds.onchange = () => start();
ui.mirror.onchange = () => start();
ui.arrows.onchange = show;
ui.check.onclick = () => {
  state.checking = true;
  state.reshaping = false;
  ui.proof.hidden = true;
  send({ type: "reshape", on: false });
  send({ type: "check", seed: Math.floor(Math.random() * 2 ** 31) });
  refresh();
};
for (const r of document.querySelectorAll<HTMLInputElement>('input[name="view"]')) {
  r.onchange = () => {
    stage.setView(r.value as View);
    ui.key.textContent = KEYS[r.value as View];
  };
}
for (const r of document.querySelectorAll<HTMLInputElement>('input[name="rule"]')) {
  r.onchange = () => {
    state.cover = r.value === "cover";
    start();
  };
}
ui.save.onclick = () => {
  const p = points(state.outline);
  const xs = p.map((q) => q[0]);
  const ys = p.map((q) => q[1]);
  const [x, y] = [Math.min(...xs), Math.min(...ys)];
  const [w, h] = [Math.max(...xs) - x, Math.max(...ys) - y];
  const path = p.map((q) => `${(q[0] - x).toFixed(3)},${(q[1] - y).toFixed(3)}`).join(" ");
  const svg = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${w.toFixed(3)} ${h.toFixed(3)}"><polygon points="${path}"/></svg>\n`;
  const a = document.createElement("a");
  a.href = URL.createObjectURL(new Blob([svg], { type: "image/svg+xml" }));
  a.download = "fairing.svg";
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
};

declare global {
  // Set by the single-file build, which carries the solver inside the page.
  var fairingWasm: string | undefined;
}

ui.key.textContent = KEYS.speed;
showFlow();
listShapes();
refresh();
worker.onmessage = receive;
worker.onerror = (e) => fail(e.message);
send({ type: "load", url: globalThis.fairingWasm ?? new URL("fairing.wasm", document.baseURI).href });
