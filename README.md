# Fairing

Pick a shape or draw one, press **Reshape**, and watch it find its own way to less drag.

![A square in a flow turns into a slender body with 36% less drag](docs/square.webp)

Fairing runs a real flow solver in the browser. It solves the flow past the shape, solves
the adjoint equations to learn how the drag responds to moving every point of the outline,
moves the outline, and repeats. Both solvers are written in Rust and compiled to
WebAssembly. Nothing is sent anywhere, and there is no server.

## Run it

You need [Rust](https://rustup.rs) and Node 22 or later.

```sh
npm ci
npm run dev
```

Then open the address it prints. `npm run build` writes a static site to `dist/`, and
`npm run single` also packs everything into one file, `dist/fairing-single.html`, that opens
straight from disk.

## What it can do

- **Keep the area.** The outline may go anywhere, but the body can't shrink. A circle, a
  square and an upright plate all end up as the same slender shape, with drags within 0.1%
  of each other.
- **Cover a shape.** It grows a fairing around whatever you picked, and only where that pays.
- **Show why.** Drag is split into pressure and friction. Stretching a body cuts the first and
  adds the second, and the search stops where the trade no longer pays.
- **Check itself.** One button repeats the last solve in double precision, nudges the outline
  in a random direction, and compares the change in drag with the gradient.

There is also a command line:

```sh
cargo run --release -p fairing-cli -- optimise --shape plate --reynolds 40 --cover --out plate.svg
cargo run --release -p fairing-cli -- validate --quick
```

## Does it get the right answer?

`fairing validate` printed this table, rows it does badly on included. The full run takes about
a quarter of an hour on four cores. `--quick` takes about a minute.

<!-- fairing validate -->
| Quantity | Reference | Expected | Computed | Difference |
| --- | --- | ---: | ---: | ---: |
| Empty channel, centre speed / inflow peak | Poiseuille, exact | 1.0000 | 0.9989 | -0.11% |
| Empty channel, pressure gradient × 10⁴ | Poiseuille, exact | 0.4535 | 0.4530 | -0.11% |
| Drag derivative, tilted square, random motion 1 | Central difference | 0.006407 | 0.006407 | +0.00% |
| Drag derivative, tilted square, random motion 2 | Central difference | 0.016781 | 0.016781 | -4e-4% |
| Cylinder in a channel, Re 20, 10 cells across: drag | Nabh 1998 (DFG 2D-1) | 5.5795 | 5.5548 | -0.44% |
| Cylinder in a channel, Re 20, 10 cells across: lift | Nabh 1998 (DFG 2D-1) | 0.010619 | 0.013549 | +27.59% |
| Cylinder in a channel, Re 20, 20 cells across: drag | Nabh 1998 (DFG 2D-1) | 5.5795 | 5.5741 | -0.10% |
| Cylinder in a channel, Re 20, 20 cells across: lift | Nabh 1998 (DFG 2D-1) | 0.010619 | 0.011128 | +4.79% |
| Cylinder in a channel, Re 20, 40 cells across: drag | Nabh 1998 (DFG 2D-1) | 5.5795 | 5.5778 | -0.03% |
| Cylinder in a channel, Re 20, 40 cells across: lift | Nabh 1998 (DFG 2D-1) | 0.010619 | 0.010839 | +2.07% |
| Cylinder in open flow, Re 40: drag | Fornberg 1980 | 1.4980 | 1.5046 | +0.44% |
| Cylinder in open flow, Re 40: drag | Dennis and Chang 1970 | 1.5220 | 1.5046 | -1.14% |
| Creeping channel flow, radius 0.1 of half-width: circle, drag | Hinton and Dalwadi 2026, small bodies | 9.0609 | 8.8489 | -2.34% |
| Creeping channel flow, radius 0.1 of half-width: best shape, drag / circle | Hinton and Dalwadi 2026, small bodies | 0.9216 | 0.9242 | +0.27% |
| Creeping channel flow, radius 0.1 of half-width: best shape, height / length | Hinton and Dalwadi 2026, small bodies | 0.4025 | 0.3873 | -3.79% |
| Creeping channel flow, radius 0.05 of half-width: circle, drag | Hinton and Dalwadi 2026, small bodies | 6.0414 | 6.0066 | -0.58% |
| Creeping channel flow, radius 0.05 of half-width: best shape, drag / circle | Hinton and Dalwadi 2026, small bodies | 0.9464 | 0.9488 | +0.26% |
| Creeping channel flow, radius 0.05 of half-width: best shape, height / length | Hinton and Dalwadi 2026, small bodies | 0.4025 | 0.4101 | +1.90% |
| Re 40, walls 30 diameters apart: best shape, drag / circle | Best shape of Chen et al. 2021 | 0.8633 | 0.7355 | -14.80% |
| Re 40, walls 30 diameters apart: plain 3:1 ellipse, drag / circle | Best shape of Chen et al. 2021 | 0.8633 | 0.7634 | -11.56% |
| Final drag at Re 40, starting from a square | Starting from a circle | 1.3220 | 1.3230 | +0.08% |
| Final drag at Re 40, starting from a plate | Starting from a circle | 1.3220 | 1.3225 | +0.04% |
| Final drag at Re 40, starting from a circle | Best of all ellipses | 1.3233 | 1.3220 | -0.10% |

How to read it:

- **The gradient** agrees with brute-force differences of the solver to about four digits, on a
  tilted square with sharp corners.
- **Cylinder in a channel** is the DFG 2D-1 benchmark of Schäfer and Turek, with Nabh's reference
  values. The lift is five hundred times smaller than the drag, so it shows errors that the drag
  hides. The page runs at 18 cells across, close to the middle pair of rows.
- **Cylinder in open flow** is extrapolated from tunnels 24 and 48 diameters high, because the walls
  still add 2% at 48.
- **Creeping flow** compares with formulas from Hinton and Dalwadi, *Drag-minimising bodies in
  confined Stokes flows* (J. Fluid Mech. 1029, 2026). They hold for bodies that are small next to
  the channel, and the circle does get closer to them as it shrinks. The optimiser starts from a
  circle and is told nothing about the answer.
- **The best shape at Re 40** has much less drag than the one in Chen, Cakal, Hu and Thuerey,
  *Numerical investigation of minimum drag profiles in laminar flow using deep learning surrogates*
  (J. Fluid Mech., 2021), who cut the drag by 14%. Here a plain 3:1 ellipse already does better than
  that. Their paper mentions that Kim and Kim (1995) also found a slenderer shape with less drag. Why
  the two differ is an open question here.

Drag barely changes near the best shape. At Re 40 on the page, every ellipse from 4.5:1 to 7:1 is
within 1% of the best, so trust the drag figures more than the exact outline.

## What it is not

- **Not aerodynamics for bikes or cars.** This is two-dimensional, steady, laminar flow at
  Reynolds numbers from 5 to 100. A cyclist is at several hundred thousand, where the air is
  turbulent and the best shapes are different.
- **Not free of the walls.** On the page, the body takes up 15% of the tunnel's height, which
  raises the drag and favours slimmer shapes. The savings are larger than they would be in open air.
- **Not a global search.** It goes downhill from where it starts. A cover can stop at a local
  optimum, and a different starting shape may do better.
- **Not sharp.** Features under about four cells, roughly a quarter of the starting diameter, are
  damped. Theory says the best nose is a sharp wedge, and here it comes out rounded.
- **Pressure and friction are estimates.** Their sum is accurate. The split moves by a few percent
  when the lattice is refined.

## How it works

[docs/method.md](docs/method.md) has the wall treatment, the adjoint, and how a gradient becomes
a shape.

| Where | What |
| --- | --- |
| `crates/core` | The solver, adjoint and optimiser. No dependencies, no unsafe code. |
| `crates/wasm` | A thin numeric interface for the browser. |
| `crates/cli` | The `optimise` and `validate` commands. |
| `web` | The page, in TypeScript. No runtime dependencies. |
| `tests` | End-to-end tests in a real browser. |

## Working on it

```sh
npm test               # the solver
npm run build          # needed once before the browser tests
npx playwright install chromium
npm run test:e2e       # the page
```

CI runs both, along with `cargo fmt`, Clippy, the type checker and the quick benchmarks.
