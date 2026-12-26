// What the page and the solver worker say to each other.

export const GRID = { nx: 240, ny: 120 } as const;
/** Diameter, in cells, of a circle with the same area as any starting shape. */
export const DIAMETER = 18;
/** Where starting shapes are centred, in cells. */
export const CENTRE = [90.3, (GRID.ny - 1) / 2] as const;

export type Point = [number, number];

/** Must match `Phase` in crates/core/src/session.rs. */
export const Phase = { Flow: 0, Gradient: 1, Ready: 2, Optimal: 3, Unsteady: 4 } as const;
export type Phase = (typeof Phase)[keyof typeof Phase];

export interface StartOptions {
  points: Point[];
  reynolds: number;
  mirror: boolean;
  cover: boolean;
}

export interface Step {
  drag: number;
  /** The part of the drag that is pressure. The rest is friction. */
  pressure: number;
  lift: number;
  /** Relative to the starting shape. */
  area: number;
}

export type ToWorker =
  | { type: "load"; url: string }
  | { type: "start"; run: number; options: StartOptions; reshape: boolean }
  | { type: "reshape"; on: boolean }
  | { type: "check"; seed: number };

export type FromWorker =
  | { type: "ready" }
  | { type: "refused"; run: number; reason: "edge" | "small" | "tangled" }
  | {
      type: "frame";
      run: number;
      phase: Phase;
      history: Step[];
      /** `x, y, dx, dy` per vertex: where it is, and which way it should move. */
      outline: Float64Array;
      /** Outlines accepted since the last frame, in the same layout. */
      accepted: Float64Array[];
      /** Velocity, pressure coefficient and a solid flag per cell. */
      field: Float32Array;
      /** Adjoint speed per cell. */
      influence: Float32Array;
    }
  | { type: "checking"; run: number; progress: number }
  | { type: "checked"; run: number; adjoint: number; difference: number }
  | { type: "failed"; message: string };
