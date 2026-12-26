//! The WebAssembly interface.
//!
//! Every function takes and returns plain numbers, so no binding generator is
//! needed. Arrays go through buffers owned by this module: a function returns
//! an address, and the page reads or writes linear memory there. The addresses
//! are only valid until the next call. See `web/src/solver.ts` for the other side.

#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss,
    clippy::missing_panics_doc,
)]

use fairing_core::{
    Constraint, CutError, GradientCheck, Grid, Phase, Session, Setup, Shape, Tolerances, Tunnel,
};
use std::cell::RefCell;

#[derive(Default)]
struct App {
    session: Option<Session<f32>>,
    check: Option<GradientCheck>,
    input: Vec<f64>,
    numbers: Vec<f64>,
    field: Vec<f32>,
}

thread_local! {
    static APP: RefCell<App> = RefCell::default();
}

fn with<R>(f: impl FnOnce(&mut App) -> R) -> R {
    APP.with(|a| f(&mut a.borrow_mut()))
}

/// Outline vertices used for every shape.
const VERTICES: usize = 200;

/// Makes room for `points` pairs of coordinates and returns where to write them.
#[unsafe(no_mangle)]
pub extern "C" fn input(points: usize) -> *mut f64 {
    with(|a| {
        a.input.clear();
        a.input.resize(2 * points, 0.0);
        a.input.as_mut_ptr()
    })
}

/// Starts a session with the outline in the input buffer. Lengths are in cells.
/// Returns 0, or 1 if the shape is too close to an edge, 2 if it is too small,
/// 3 if the outline crosses itself or is otherwise unusable.
#[unsafe(no_mangle)]
pub extern "C" fn start(nx: usize, ny: usize, reynolds: f64, mirror: u32, cover: u32) -> u32 {
    with(|a| {
        a.session = None;
        a.check = None;
        let pts: Vec<[f64; 2]> = a.input.chunks_exact(2).map(|p| [p[0], p[1]]).collect();
        if pts.len() < 3 || pts.iter().flatten().any(|v| !v.is_finite()) {
            return 3;
        }
        let mirror = mirror != 0;
        let grid = Grid { nx, ny };
        let mut shape = Shape::new(pts);
        let line = 0.5 * (ny as f64 - 1.0);
        if mirror {
            match shape.mirrored(line, VERTICES) {
                Some(s) => shape = s,
                None => return 3,
            }
        } else {
            shape = shape.resampled(VERTICES);
        }
        if shape.area() <= 0.0 || shape.self_intersects() {
            return 3;
        }
        let d = shape.equivalent_diameter();
        let mut setup = Setup::at_reynolds(grid, d, reynolds, 0.1, Tunnel::Moving);
        setup.mirror = mirror;
        let constraint =
            if cover != 0 { Constraint::Cover(shape.clone()) } else { Constraint::Area };
        match Session::new(setup, shape, constraint, Tolerances::default()) {
            Ok(s) => {
                a.session = Some(s);
                0
            }
            Err(CutError::TooClose) => 1,
            Err(CutError::TooSmall) => 2,
            Err(CutError::Degenerate) => 3,
        }
    })
}

/// Does one batch of work and returns the phase, as [`Phase`] numbers it.
#[unsafe(no_mangle)]
pub extern "C" fn tick() -> u32 {
    with(|a| {
        a.session.as_mut().map_or(Phase::Unsteady as u32, |s| {
            s.tick();
            s.phase as u32
        })
    })
}

/// Moves the outline one step, if the session is ready to. Returns the phase.
#[unsafe(no_mangle)]
pub extern "C" fn improve() -> u32 {
    with(|a| {
        a.session.as_mut().map_or(Phase::Unsteady as u32, |s| {
            s.improve();
            s.phase as u32
        })
    })
}

/// Number of accepted shapes so far.
#[unsafe(no_mangle)]
pub extern "C" fn history_len() -> usize {
    with(|a| a.session.as_ref().map_or(0, |s| s.history.len()))
}

/// Drag, lift, area and work of every accepted shape, four numbers each.
#[unsafe(no_mangle)]
pub extern "C" fn history() -> *const f64 {
    with(|a| {
        a.numbers.clear();
        if let Some(s) = &a.session {
            for h in &s.history {
                a.numbers.extend([h.drag, h.lift, h.area, h.work as f64]);
            }
        }
        a.numbers.as_ptr()
    })
}

/// Number of vertices in every outline.
#[unsafe(no_mangle)]
pub extern "C" fn vertices() -> usize {
    VERTICES
}

/// The outline in the flow and the best way to move it, as found at the last
/// accepted shape: `x, y, dx, dy` for each vertex. The largest move is 1 long.
#[unsafe(no_mangle)]
pub extern "C" fn outline() -> *const f64 {
    with(|a| {
        a.numbers.clear();
        if let Some(s) = &a.session {
            let moves = s.next_move();
            for (k, p) in s.showing().pts.iter().enumerate() {
                let m = moves.map_or([0.0; 2], |m| m[k]);
                a.numbers.extend([p[0], p[1], m[0], m[1]]);
            }
        }
        a.numbers.as_ptr()
    })
}

/// Four values per cell, row by row: velocity relative to the inflow speed,
/// pressure coefficient, and 1 inside the shape or 0 outside.
#[unsafe(no_mangle)]
pub extern "C" fn field() -> *const f32 {
    with(|a| {
        a.field.clear();
        if let Some(s) = &a.session {
            let Grid { nx, ny } = s.flow.setup.grid;
            let u = s.flow.setup.speed;
            for y in 0..ny {
                for x in 0..nx {
                    let [rho, ux, uy] = s.flow.at(x, y);
                    let cp = 2.0 * rho / (3.0 * u * u);
                    a.field.extend([(ux / u) as f32, (uy / u) as f32, cp as f32, 0.0]);
                }
            }
            for &c in s.flow.solid() {
                let (x, y) = (c % (nx + 2) - 1, c / (nx + 2) - 1);
                a.field[4 * (y * nx + x) + 3] = 1.0;
            }
        }
        a.field.as_ptr()
    })
}

/// Size of the adjoint velocity in every cell, row by row. It is large where a
/// small push on the fluid would change the drag most.
#[unsafe(no_mangle)]
pub extern "C" fn influence() -> *const f32 {
    with(|a| {
        a.field.clear();
        if let Some(s) = &a.session {
            let Grid { nx, ny } = s.flow.setup.grid;
            for y in 0..ny {
                for x in 0..nx {
                    let [vx, vy] = s.adjoint.at(&s.flow, x, y);
                    a.field.push(vx.hypot(vy) as f32);
                }
            }
        }
        a.field.as_ptr()
    })
}

/// Starts a finite-difference check of the gradient along a random smooth motion
/// of the outline. Returns 1 if it started.
#[unsafe(no_mangle)]
pub extern "C" fn check_start(seed: u32) -> u32 {
    with(|a| {
        a.check = a.session.as_ref().and_then(|s| s.check_gradient(u64::from(seed)));
        u32::from(a.check.is_some())
    })
}

/// Does one batch of the check. Returns its progress, from 0 to 1.
#[unsafe(no_mangle)]
pub extern "C" fn check_tick() -> f64 {
    with(|a| {
        a.check.as_mut().map_or(1.0, |c| if c.tick() { c.progress().min(0.99) } else { 1.0 })
    })
}

/// The two derivatives a finished check compares, as drag coefficient per cell:
/// from the adjoint, then from finite differences.
#[unsafe(no_mangle)]
pub extern "C" fn check_result() -> *const f64 {
    with(|a| {
        a.numbers.clear();
        if let (Some(c), Some(s)) = (&a.check, &a.session) {
            for v in [c.predicted, c.measured] {
                let v = v.unwrap_or(f64::NAN);
                a.numbers.push(s.flow.coefficient(v, s.diameter));
            }
        }
        a.numbers.as_ptr()
    })
}
