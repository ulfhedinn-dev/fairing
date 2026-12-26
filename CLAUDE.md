# Notes for agents

- `npm test` covers the solver, `npm run build && npm run test:e2e` the page. Set `CHROMIUM` to
  use an installed browser. Run `cargo fmt` and `cargo clippy --all-targets -- -D warnings` too.
- `crates/core` stays free of dependencies and of `unsafe`.
- `Adjoint::step` is the hand-written transpose of `Flow::step`. Change one and you must change
  the other. `crates/core/tests/gradient.rs` tells you if they disagree.
- `Phase` is numbered in Rust and again in `web/src/protocol.ts`. Keep them the same.
- Numbers in the README come from `fairing validate`. Rerun it instead of editing them.
- `studies/chen2021` is a second flow solver in Python that shares nothing with `crates/`. Keep it that
  way, since `fairing validate` quotes it as a reference. `docs/chen2021.md` holds its results.
