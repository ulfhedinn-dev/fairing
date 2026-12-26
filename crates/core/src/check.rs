//! A gradient check that anyone can run on the shape in front of them.
//!
//! It repeats the last solve in double precision, moves the outline by a tiny
//! amount both ways along one direction, and compares the change in drag with
//! what the adjoint predicts. Like a session, it works in slices.

use crate::accel::Anderson;
use crate::adjoint::Adjoint;
use crate::cut::{CutShape, Grid};
use crate::flow::{DEPTH, Flow};
use crate::real::Real;
use crate::shape::{P2, Shape};

/// Largest outline displacement to try, in cells. It is halved until every link
/// is cut by the same edge before and after, because the drag has a tiny jump or
/// a kink where one changes. Below the smallest, rounding is the bigger error.
const NUDGE: f64 = 1e-3;
const SMALLEST_NUDGE: f64 = 2e-4;
const TOLERANCE: f64 = 1e-14;
const MAX_BATCHES: usize = 300;

/// A smooth random motion of the outline along its normals, up to one cell long.
#[must_use]
pub fn wobble(shape: &Shape, seed: u64) -> Vec<P2> {
    // SplitMix64: enough randomness for picking a direction.
    let mut state = seed;
    let mut random = || {
        state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        (z ^ (z >> 31)) as f64 / u64::MAX as f64
    };
    let waves: Vec<(f64, f64)> =
        (0..5).map(|_| (random() - 0.5, random() * std::f64::consts::TAU)).collect();
    let height = |k: usize| -> f64 {
        let s = std::f64::consts::TAU * k as f64 / shape.len() as f64;
        waves.iter().enumerate().map(|(m, (a, p))| a * (m as f64 * s + p).cos()).sum()
    };
    let peak = (0..shape.len()).map(|k| height(k).abs()).fold(1e-9, f64::max);
    let along = |(k, n): (usize, P2)| {
        let h = height(k) / (peak * n[0].hypot(n[1]).max(1e-12));
        [h * n[0], h * n[1]]
    };
    shape.area_normals().into_iter().enumerate().map(along).collect()
}

fn nudged(shape: &Shape, moves: &[P2], k: f64) -> Shape {
    let step = |(p, m): (&P2, &P2)| [p[0] + k * m[0], p[1] + k * m[1]];
    Shape { pts: shape.pts.iter().zip(moves).map(step).collect() }
}

/// Which links are cut and by which edge, ignoring where.
fn links(grid: Grid, shape: &Shape) -> Option<Vec<(usize, usize, bool, usize)>> {
    let cut = CutShape::new(grid, shape).ok()?;
    Some(cut.cuts.iter().map(|c| (c.cell, c.dir, c.behind, c.edge)).collect())
}

/// A finite-difference check in progress.
pub struct GradientCheck {
    base: Flow<f64>,
    probe: Flow<f64>,
    adjoint: Adjoint<f64>,
    acc: Anderson<f64>,
    shape: Shape,
    moves: Vec<P2>,
    stage: usize,
    batches: usize,
    sides: [f64; 2],
    nudge: f64,
    /// Derivative predicted by the adjoint, once known.
    pub predicted: Option<f64>,
    /// Derivative from finite differences, once known.
    pub measured: Option<f64>,
}

impl GradientCheck {
    /// Checks the drag of `shape` in `flow` along the vertex motion `moves`.
    #[must_use]
    pub fn new<T: Real>(flow: &Flow<T>, adjoint: &Adjoint<T>, shape: &Shape, moves: &[P2]) -> Self {
        let base = flow.widen();
        let grid = flow.setup.grid;
        let here = links(grid, shape);
        let same = |k: f64| links(grid, &nudged(shape, moves, k)) == here;
        let mut nudge = NUDGE;
        while nudge > SMALLEST_NUDGE && !(same(nudge) && same(-nudge)) {
            nudge *= 0.5;
        }
        let adjoint = adjoint.widen(&base);
        Self {
            probe: flow.widen(),
            adjoint,
            base,
            acc: Anderson::new(DEPTH),
            shape: shape.clone(),
            moves: moves.to_vec(),
            stage: 0,
            batches: 0,
            sides: [0.0; 2],
            nudge,
            predicted: None,
            measured: None,
        }
    }

    /// Fraction of the work done, roughly.
    #[must_use]
    pub fn progress(&self) -> f64 {
        let within = 1.0 - 0.95f64.powi(i32::try_from(self.batches).unwrap_or(i32::MAX));
        ((self.stage as f64 + within) / 4.0).min(1.0)
    }

    /// Does one batch of work. Returns `false` when the check is complete.
    pub fn tick(&mut self) -> bool {
        let residual = match self.stage {
            0 => self.base.advance(&mut self.acc),
            1 => self.adjoint.advance(&self.base, &mut self.acc),
            2 | 3 => self.probe.advance(&mut self.acc),
            _ => return false,
        };
        self.batches += 1;
        // The first few residuals can be misleadingly small.
        if self.batches < 5 || (residual > TOLERANCE && self.batches < MAX_BATCHES) {
            return true;
        }
        match self.stage {
            0 => self.adjoint.linearise(&self.base),
            1 => {
                let g = self.adjoint.gradient(&self.base);
                let d = g.iter().zip(&self.moves).map(|(g, m)| g[0] * m[0] + g[1] * m[1]).sum();
                self.predicted = Some(d);
            }
            s => self.sides[s - 2] = self.probe.force()[0],
        }
        self.stage += 1;
        self.batches = 0;
        self.acc.reset();
        match self.stage {
            2 | 3 => {
                let k = if self.stage == 2 { self.nudge } else { -self.nudge };
                let moved = nudged(&self.shape, &self.moves, k);
                self.probe.g.clone_from(&self.base.g);
                self.probe.set_shape(&moved).expect("a tiny nudge still fits");
            }
            4 => self.measured = Some((self.sides[0] - self.sides[1]) / (2.0 * self.nudge)),
            _ => {}
        }
        self.stage < 4
    }
}
