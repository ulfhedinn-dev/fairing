// The page's side of crates/wasm/src/lib.rs.

import { GRID, type Phase, type Point, type StartOptions, type Step } from "./protocol";

interface Exports {
  memory: WebAssembly.Memory;
  input(points: number): number;
  start(nx: number, ny: number, re: number, mirror: number, cover: number): number;
  tick(): Phase;
  improve(): Phase;
  history_len(): number;
  history(): number;
  vertices(): number;
  outline(): number;
  field(): number;
  influence(): number;
  check_start(seed: number): number;
  check_tick(): number;
  check_result(): number;
}

const REFUSALS = ["", "edge", "small", "tangled"] as const;

export class Solver {
  private constructor(private readonly wasm: Exports) {}

  static async load(bytes: ArrayBuffer): Promise<Solver> {
    const { instance } = await WebAssembly.instantiate(bytes);
    return new Solver(instance.exports as unknown as Exports);
  }

  /** Copies numbers out, because the module may move them on the next call. */
  private f64(address: number, length: number): Float64Array {
    return new Float64Array(this.wasm.memory.buffer, address, length).slice();
  }

  private f32(address: number, length: number): Float32Array {
    return new Float32Array(this.wasm.memory.buffer, address, length).slice();
  }

  start(o: StartOptions): "" | "edge" | "small" | "tangled" {
    const address = this.wasm.input(o.points.length);
    const flat = o.points.flatMap((p: Point) => p);
    new Float64Array(this.wasm.memory.buffer, address, flat.length).set(flat);
    const code = this.wasm.start(GRID.nx, GRID.ny, o.reynolds, Number(o.mirror), Number(o.cover));
    return REFUSALS[code] ?? "tangled";
  }

  tick(): Phase {
    return this.wasm.tick();
  }

  improve(): Phase {
    return this.wasm.improve();
  }

  /** Number of accepted shapes. */
  count(): number {
    return this.wasm.history_len();
  }

  history(): Step[] {
    const n = this.wasm.history_len();
    const v = this.f64(this.wasm.history(), 4 * n);
    return Array.from({ length: n }, (_, k) => ({
      drag: v[4 * k] ?? NaN,
      pressure: v[4 * k + 1] ?? NaN,
      lift: v[4 * k + 2] ?? NaN,
      area: v[4 * k + 3] ?? NaN,
    }));
  }

  outline(): Float64Array {
    return this.f64(this.wasm.outline(), 4 * this.wasm.vertices());
  }

  field(): Float32Array {
    return this.f32(this.wasm.field(), 4 * GRID.nx * GRID.ny);
  }

  influence(): Float32Array {
    return this.f32(this.wasm.influence(), GRID.nx * GRID.ny);
  }

  startCheck(seed: number): boolean {
    return this.wasm.check_start(seed) === 1;
  }

  tickCheck(): number {
    return this.wasm.check_tick();
  }

  checkResult(): [number, number] {
    const v = this.f64(this.wasm.check_result(), 2);
    return [v[0] ?? NaN, v[1] ?? NaN];
  }
}
