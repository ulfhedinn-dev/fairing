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
  square and an upright plate all end up as the same slender shape, with drags within 0.4%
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

`fairing validate` produces this table. It is what the program printed, not a selection.

<!-- validation -->

How to read it:

- **Channel cylinder** is the DFG 2D-1 benchmark of Schäfer and Turek, with Nabh's reference
  values. Its lift is a tiny difference of large forces, which is why it is the harder number.
- **Creeping flow** compares with formulas from Hinton and Dalwadi, *Drag-minimising bodies in
  confined Stokes flows* (J. Fluid Mech. 1029, 2026). They hold for bodies that are small next
  to the channel, so the gap should shrink with the body, and part of it is theirs.
- **Best shape at Re 40** compares with Chen, Cakal, Hu and Thuerey, *Numerical investigation of
  minimum drag profiles in laminar flow using deep learning surrogates* (J. Fluid Mech., 2021).
<!-- chen -->

Drag barely changes near the best shape. Bodies whose lengths differ by 15% can be within 2%
of each other, so trust the drag figures more than the exact outline.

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
