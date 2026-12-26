//! The adjoint problem: how the force on the shape responds to moving its wall.
//!
//! Write one flow step as `g' = C(S(g; q))`, with `S` the streaming and boundary
//! rules and `C` the collision, and the force as `J = a.g + b.S(g; q)`. At a
//! steady state the multiplier `nu` solves the linear fixed point
//!
//! ```text
//! nu = C'^T ( S'^T (nu + b) + a )
//! ```
//!
//! which is iterated with the same sweep as the flow, run backwards. Then
//! `dJ/dq = (dS/dq)^T (nu + b)`: one solve gives the derivative with respect to
//! every wall distance at once. This is the transpose of the code that runs, not
//! a discretisation of the continuous adjoint, so it agrees with finite
//! differences of the solver to rounding error.

use crate::accel::Anderson;
use crate::flow::{BATCH, DEPTH, Flow, pack, sweep, symmetrise, unpack};
use crate::lattice::{E, OPP, Q, W, collide_adjoint, moments};
use crate::real::Real;
use crate::shape::P2;

/// Adjoint of a steady [`Flow`] for one weighted force `w.F`.
pub struct Adjoint<T> {
    nu: Vec<T>,
    next: Vec<T>,
    ux: Vec<T>,
    uy: Vec<T>,
    weight: [f64; 2],
    /// Slots that boundary terms are added to and that no cell writes.
    clear: Vec<usize>,
    saved: Vec<T>,
    last_v: Vec<T>,
    since_check: usize,
    /// Backward steps taken so far.
    pub steps: usize,
}

impl<T: Real> Adjoint<T> {
    /// An adjoint for the force `weight . [drag, lift]`, starting from zero.
    #[must_use]
    pub fn new(flow: &Flow<T>, weight: [f64; 2]) -> Self {
        let n = flow.setup.grid.cells();
        let mut adj = Self {
            nu: vec![T::ZERO; Q * n],
            next: vec![T::ZERO; Q * n],
            ux: vec![T::ZERO; n],
            uy: vec![T::ZERO; n],
            weight,
            clear: Vec::new(),
            saved: Vec::new(),
            last_v: vec![T::ZERO; n],
            since_check: 0,
            steps: 0,
        };
        adj.linearise(flow);
        adj
    }

    /// Takes the current state of `flow` as the one to differentiate about,
    /// keeping the multiplier as a starting guess.
    pub fn linearise(&mut self, flow: &Flow<T>) {
        let grid = flow.setup.grid;
        let n = grid.cells();
        for y in 0..grid.ny {
            for x in 0..grid.nx {
                let c = grid.at(x, y);
                let (_, ux, uy) = moments(&flow.cell_state(c));
                self.ux[c] = ux;
                self.uy[c] = uy;
            }
        }
        for &c in flow.solid() {
            (0..Q).for_each(|i| self.nu[i * n + c] = T::ZERO);
        }
        // Ghost cells are never written by the sweep.
        self.clear.clear();
        let ghost = |c: usize| {
            let (x, y) = (c % grid.stride(), c / grid.stride());
            x == 0 || x > grid.nx || y == 0 || y > grid.ny
        };
        for c in (0..n).filter(|&c| ghost(c)) {
            self.clear.extend((0..Q).map(|i| i * n + c));
        }
    }

    /// The slot one hop along its own direction. The backward sweep at
    /// population `slot` reads the multiplier from there.
    #[inline(always)]
    fn source(flow: &Flow<T>, slot: usize) -> usize {
        let n = flow.setup.grid.cells();
        slot.wrapping_add_signed(flow.setup.grid.hop(slot / n))
    }

    fn step(&mut self, flow: &Flow<T>) {
        let grid = flow.setup.grid;
        let n = grid.cells();
        let force =
            |i: usize| T::of(E[i][0] as f64 * self.weight[0] + E[i][1] as f64 * self.weight[1]);

        // Every population the forward step replaced at a boundary gives up its
        // multiplier here. All are read and zeroed before anything is added back.
        let mut saved = std::mem::take(&mut self.saved);
        saved.clear();
        for &s in &self.clear {
            self.nu[s] = T::ZERO;
        }
        for (l, c) in flow.body.iter().zip(flow.cuts()) {
            // What comes back also counts against the cell's rest population.
            saved.push(self.nu[l.back] + force(c.dir) - self.nu[l.cell]);
        }
        for l in &flow.body {
            saved.push(self.nu[l.cell]);
        }
        for l in &flow.walls {
            saved.push(self.nu[Self::source(flow, l.slot)]);
        }
        for l in &flow.outlet {
            saved.push(self.nu[OPP[l.dir] * n + l.cell]);
        }
        for l in &flow.body {
            self.nu[l.back] = T::ZERO;
        }
        for l in &flow.walls {
            self.nu[Self::source(flow, l.slot)] = T::ZERO;
        }
        for l in &flow.outlet {
            self.nu[OPP[l.dir] * n + l.cell] = T::ZERO;
        }

        let mut it = saved.iter().copied();
        let mut beta = || it.next().expect("one multiplier per link");
        for (l, c) in flow.body.iter().zip(flow.cuts()) {
            let b = beta();
            self.nu[Self::source(flow, l.out)] += b * l.near_w + force(c.dir);
            self.nu[Self::source(flow, l.back)] += b * l.near_w;
            self.nu[Self::source(flow, l.far)] += b * l.far_w;
        }
        for l in &flow.body {
            self.nu[Self::source(flow, l.out)] += beta();
        }
        for l in &flow.walls {
            self.nu[Self::source(flow, l.out)] += beta();
        }
        for l in &flow.outlet {
            let b = beta();
            let (ux, uy) = (self.ux[l.cell], self.uy[l.cell]);
            let (ex, ey) = (T::of(f64::from(E[l.dir][0])), T::of(f64::from(E[l.dir][1])));
            let k = b * T::of(2.0 * W[l.dir]) * T::of(flow.setup.rates().inertia);
            let eu = T::of(9.0) * (ex * ux + ey * uy);
            let (mx, my) = (k * (eu * ex - T::of(3.0) * ux), k * (eu * ey - T::of(3.0) * uy));
            for j in 0..Q {
                let slot = Self::source(flow, j * n + l.cell);
                self.nu[slot] += T::of(f64::from(E[j][0])) * mx + T::of(f64::from(E[j][1])) * my;
            }
            self.nu[Self::source(flow, l.dir * n + l.cell)] += -b;
        }
        self.saved = saved;

        let c = flow.coef;
        let hop = std::array::from_fn(|i| -grid.hop(i));
        let aux = [&self.ux[..n], &self.uy[..n]];
        sweep(grid, &self.nu, &mut self.next, hop, aux, |v, ux, uy| collide_adjoint(v, ux, uy, &c));
        for &s in flow.solid() {
            (0..Q).for_each(|i| self.next[i * n + s] = T::ZERO);
        }
        std::mem::swap(&mut self.nu, &mut self.next);
        self.steps += 1;
        self.since_check += 1;
    }

    /// Takes `n` backward steps.
    pub fn run(&mut self, flow: &Flow<T>, n: usize) {
        for _ in 0..n {
            self.step(flow);
        }
    }

    /// Mean relative change of the multiplier per step since the last call.
    pub fn residual(&mut self, flow: &Flow<T>) -> f64 {
        let grid = flow.setup.grid;
        let n = grid.cells();
        let (mut diff, mut size) = (0.0, 0.0);
        for y in 0..grid.ny {
            for x in 0..grid.nx {
                let c = grid.at(x, y);
                // The adjoint velocity along the flow stands in for the whole state.
                let v = self.nu[n + c] - self.nu[3 * n + c];
                let old = std::mem::replace(&mut self.last_v[c], v);
                diff += (v - old).f64().powi(2);
                size += v.f64().powi(2);
            }
        }
        let steps = std::mem::take(&mut self.since_check).max(1) as f64;
        (diff / size.max(f64::MIN_POSITIVE)).sqrt() / steps
    }

    /// Runs until [`Adjoint::residual`] falls below `tol`, or for `max_steps`.
    /// Returns whether it converged.
    pub fn converge(&mut self, flow: &Flow<T>, tol: f64, max_steps: usize) -> bool {
        let mut acc = Anderson::new(DEPTH);
        self.residual(flow);
        for _ in 0..max_steps.div_ceil(BATCH) {
            let r = self.advance(flow, &mut acc);
            if r < tol {
                return true;
            }
            if !r.is_finite() {
                return false;
            }
        }
        false
    }

    /// One accelerated batch of backward steps. Returns the residual.
    pub fn advance(&mut self, flow: &Flow<T>, acc: &mut Anderson<T>) -> f64 {
        let grid = flow.setup.grid;
        let before = pack(grid, &self.nu);
        self.residual(flow);
        self.run(flow, BATCH);
        let r = self.residual(flow);
        let mut after = pack(grid, &self.nu);
        acc.improve(&before, &mut after);
        if flow.setup.mirror {
            symmetrise(grid, &mut after);
        }
        unpack(grid, &after, &mut self.nu);
        r
    }

    /// Derivative of the weighted force with respect to every vertex.
    #[must_use]
    pub fn gradient(&self, flow: &Flow<T>) -> Vec<P2> {
        let mut out = vec![[0.0; 2]; flow.vertices];
        for (l, c) in flow.body.iter().zip(flow.cuts()) {
            let push = E[c.dir][0] as f64 * self.weight[0] + E[c.dir][1] as f64 * self.weight[1];
            let beta = self.nu[l.back].f64() + push - self.nu[l.cell].f64();
            let (near, far) = ((flow.g[l.out] + flow.g[l.back]).f64(), flow.g[l.far].f64());
            let dq = beta * (near - 2.0 * far) / (1.0 + c.q).powi(2);
            let next = (c.edge + 1) % flow.vertices;
            for d in 0..2 {
                out[c.edge][d] += dq * c.da[d];
                out[next][d] += dq * c.db[d];
            }
        }
        out
    }

    /// Adjoint velocity at cell `(x, y)`, for display.
    #[must_use]
    pub fn at(&self, flow: &Flow<T>, x: usize, y: usize) -> P2 {
        let n = flow.setup.grid.cells();
        let c = flow.setup.grid.at(x, y);
        let h: [T; Q] = std::array::from_fn(|i| self.nu[i * n + c]);
        let (_, vx, vy) = moments(&h);
        [vx.f64(), vy.f64()]
    }

    /// The same multiplier in double precision, for the matching wide flow.
    pub(crate) fn widen(&self, flow: &Flow<f64>) -> Adjoint<f64> {
        let mut wide = Adjoint::new(flow, self.weight);
        wide.nu = self.nu.iter().map(|v| v.f64()).collect();
        wide.linearise(flow);
        wide
    }
}
