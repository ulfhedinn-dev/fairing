//! The forward problem: steady flow past a shape in a channel.
//!
//! The state is the set of post-collision populations `g`. One time step
//! patches the slots that boundary links will pull from, then pulls and
//! collides every cell. A steady flow is a fixed point of that step.

use crate::accel::Anderson;
use crate::cut::{Cut, CutError, CutShape, Grid};
use crate::lattice::{Coef, E, OPP, Q, Rates, W, collide, edot, moments};
use crate::real::{Real, Wide};
use crate::shape::Shape;

/// Speed profile of the incoming flow and of the side walls.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Tunnel {
    /// Uniform inflow between walls moving with it: a body towed down a channel.
    Moving,
    /// Parabolic inflow between fixed walls. The setup speed is the peak.
    Poiseuille,
}

/// Everything about the flow except the shape.
#[derive(Clone, Copy, Debug)]
pub struct Setup {
    /// Lattice size.
    pub grid: Grid,
    /// Inflow speed in lattice units.
    pub speed: f64,
    /// Kinematic viscosity in lattice units.
    pub viscosity: f64,
    /// Drop the inertia terms and solve Stokes flow.
    pub stokes: bool,
    /// Inflow and side walls.
    pub tunnel: Tunnel,
    /// Hold the flow symmetric about the centre line. The shape must be too.
    ///
    /// Past a Reynolds number of about 50 the steady wake of a blunt body is
    /// unstable, but only to motions that break this symmetry. Holding it keeps
    /// the steady solution within reach.
    pub mirror: bool,
}

impl Setup {
    /// A setup for a body of diameter `d` cells at Reynolds number `re`.
    ///
    /// The speed is held at `max_speed`, unless that would make the viscosity
    /// larger than the scheme resolves well, in which case it is lowered.
    #[must_use]
    pub fn at_reynolds(grid: Grid, d: f64, re: f64, max_speed: f64, tunnel: Tunnel) -> Self {
        const MAX_VISCOSITY: f64 = 0.4;
        let speed = max_speed.min(re * MAX_VISCOSITY / d);
        Self { grid, speed, viscosity: speed * d / re, stokes: false, tunnel, mirror: false }
    }

    /// The height of the centre line.
    #[must_use]
    pub fn centre_line(&self) -> f64 {
        0.5 * (self.grid.ny as f64 - 1.0)
    }

    /// Inflow speed at height `y`.
    #[must_use]
    pub fn inflow(&self, y: f64) -> f64 {
        match self.tunnel {
            Tunnel::Moving => self.speed,
            Tunnel::Poiseuille => {
                let h = self.grid.ny as f64;
                let s = (y + 0.5) / h;
                4.0 * self.speed * s * (1.0 - s)
            }
        }
    }

    fn wall_speed(&self) -> f64 {
        match self.tunnel {
            Tunnel::Moving => self.speed,
            Tunnel::Poiseuille => 0.0,
        }
    }

    pub(crate) fn rates(&self) -> Rates {
        Rates::from_viscosity(self.viscosity, self.stokes)
    }
}

/// A link to the shape, reduced to storage slots and weights.
#[derive(Clone, Copy)]
pub(crate) struct BodyLink<T> {
    /// The fluid cell, which is also the slot of its rest population.
    pub cell: usize,
    /// Population heading for the wall.
    pub out: usize,
    /// Population leaving the wall at the same cell.
    pub back: usize,
    /// Population heading for the wall, one cell further out.
    pub far: usize,
    /// Slot that the reflected population is pulled from.
    pub slot: usize,
    /// Weight of `out` and of `back`: `q / (1 + q)`.
    pub near_w: T,
    /// Weight of `far`: `(1 - q) / (1 + q)`.
    pub far_w: T,
}

/// A link to an inflow or side wall: bounce-back with a known wall velocity.
#[derive(Clone, Copy)]
pub(crate) struct WallLink<T> {
    pub out: usize,
    pub slot: usize,
    pub gain: T,
}

/// A link through the outflow: anti-bounce-back at zero pressure.
#[derive(Clone, Copy)]
pub(crate) struct OutletLink {
    pub cell: usize,
    pub dir: usize,
    pub slot: usize,
}

/// Steady flow solver.
pub struct Flow<T: Real> {
    /// The setup this flow was built with.
    pub setup: Setup,
    pub(crate) coef: Coef<T::Wide>,
    pub(crate) g: Vec<T>,
    next: Vec<T>,
    pub(crate) shape: CutShape,
    pub(crate) vertices: usize,
    pub(crate) body: Vec<BodyLink<T>>,
    pub(crate) walls: Vec<WallLink<T>>,
    pub(crate) outlet: Vec<OutletLink>,
    patches: Vec<(usize, T)>,
    topups: Vec<(usize, T)>,
    last_u: Vec<[T; 2]>,
    since_check: usize,
    /// Time steps taken so far.
    pub steps: usize,
}

/// Time steps per accelerated batch.
pub const BATCH: usize = 100;
/// Past batches the acceleration remembers.
pub const DEPTH: usize = 10;

/// Copies the interior of a state out of storage.
pub(crate) fn pack<T: Real>(grid: Grid, s: &[T]) -> Vec<T> {
    let mut out = Vec::with_capacity(Q * grid.nx * grid.ny);
    for plane in s.chunks_exact(grid.cells()) {
        for y in 0..grid.ny {
            let row = grid.at(0, y);
            out.extend_from_slice(&plane[row..row + grid.nx]);
        }
    }
    out
}

/// Copies a packed state back into storage.
pub(crate) fn unpack<T: Real>(grid: Grid, packed: &[T], s: &mut [T]) {
    let mut rows = packed.chunks_exact(grid.nx);
    for plane in s.chunks_exact_mut(grid.cells()) {
        for y in 0..grid.ny {
            let row = grid.at(0, y);
            plane[row..row + grid.nx].copy_from_slice(rows.next().expect("one row per line"));
        }
    }
}

/// Replaces a packed state by the mean of itself and its mirror image.
pub(crate) fn symmetrise<T: Real>(grid: Grid, s: &mut [T]) {
    /// The direction each one turns into when up and down are swapped.
    const FLIP: [usize; Q] = [0, 1, 4, 3, 2, 8, 7, 6, 5];
    let (nx, ny) = (grid.nx, grid.ny);
    let half = T::of(0.5);
    for (i, &j) in FLIP.iter().enumerate() {
        for y in 0..ny / 2 {
            let a = (i * ny + y) * nx;
            let b = (j * ny + ny - 1 - y) * nx;
            for x in 0..nx {
                let mean = half * (s[a + x] + s[b + x]);
                s[a + x] = mean;
                s[b + x] = mean;
            }
        }
    }
}

/// Runs `kernel` on every interior cell. Cell `x` reads direction `i` from
/// `x - hop[i]` in `src`. The kernel also gets the cell's value in each of `aux`.
///
/// Cells are processed a vector at a time. A row that is not a whole number of
/// vectors long finishes with one that overlaps the previous one.
#[inline(always)]
pub(crate) fn sweep<T: Real>(
    grid: Grid,
    src: &[T],
    dst: &mut [T],
    hop: [isize; Q],
    aux: [&[T]; 2],
    kernel: impl Fn(&[T::Wide; Q], T::Wide, T::Wide) -> [T::Wide; Q],
) {
    let (n, nx, wide) = (grid.cells(), grid.nx, T::Wide::N);
    assert!(nx >= wide, "the lattice is narrower than one vector");
    for y in 0..grid.ny {
        let row = grid.at(0, y);
        let s: [&[T]; Q] = std::array::from_fn(|i| {
            let from = (i * n + row).wrapping_add_signed(-hop[i]);
            &src[from..from + nx]
        });
        let a = aux.map(|a| &a[row..row + nx]);
        let mut rows = dst.chunks_exact_mut(n).map(|c| &mut c[row..row + nx]);
        let mut d: [&mut [T]; Q] = std::array::from_fn(|_| rows.next().expect("nine directions"));
        let mut k = 0;
        while k < nx {
            let at = k.min(nx - wide);
            let h = s.map(|r| T::Wide::load(&r[at..]));
            let o = kernel(&h, T::Wide::load(&a[0][at..]), T::Wide::load(&a[1][at..]));
            for (d, o) in d.iter_mut().zip(o) {
                o.store(&mut d[at..]);
            }
            k += wide;
        }
    }
}

impl<T: Real> Flow<T> {
    /// A fluid moving at the inflow speed everywhere, with `shape` in it.
    ///
    /// # Errors
    /// If the shape does not fit the lattice.
    pub fn new(setup: Setup, shape: &Shape) -> Result<Self, CutError> {
        let mut flow = Self::empty(setup);
        flow.place(CutShape::new(setup.grid, shape)?, shape.len());
        Ok(flow)
    }

    /// The tunnel with nothing in it.
    #[must_use]
    pub fn empty(setup: Setup) -> Self {
        let grid = setup.grid;
        let n = grid.cells();
        let mut g = vec![T::ZERO; Q * n];
        for y in 0..grid.ny {
            let u = [setup.inflow(y as f64), 0.0];
            let nl = setup.rates().inertia;
            for i in 0..Q {
                let eu = edot(i, u);
                let v = W[i] * (3.0 * eu + nl * (4.5 * eu * eu - 1.5 * u[0] * u[0]));
                let row = i * n + grid.at(0, y);
                g[row..row + grid.nx].fill(T::of(v));
            }
        }
        let mut flow = Self {
            setup,
            coef: Coef::new(setup.rates()),
            next: g.clone(),
            g,
            shape: CutShape::default(),
            vertices: 0,
            body: Vec::new(),
            walls: Vec::new(),
            outlet: Vec::new(),
            patches: Vec::new(),
            topups: Vec::new(),
            last_u: vec![[T::ZERO; 2]; n],
            since_check: 0,
            steps: 0,
        };
        flow.build_edges();
        flow
    }

    fn build_edges(&mut self) {
        let grid = self.setup.grid;
        let (nx, ny, n) = (grid.nx, grid.ny, grid.cells());
        let mut link = |x: usize, y: usize| {
            for i in 1..Q {
                let (ex, ey) = (E[i][0], E[i][1]);
                let through_side = (y == 0 && ey < 0) || (y == ny - 1 && ey > 0);
                let through_inlet = x == 0 && ex < 0;
                let through_outlet = x == nx - 1 && ex > 0;
                let cell = grid.at(x, y);
                let slot = OPP[i] * n + grid.step(cell, i);
                let speed = if through_side {
                    self.setup.wall_speed()
                } else if through_inlet {
                    self.setup.inflow(y as f64 + 0.5 * f64::from(ey))
                } else if through_outlet {
                    self.outlet.push(OutletLink { cell, dir: i, slot });
                    continue;
                } else {
                    continue;
                };
                let gain = T::of(-6.0 * W[i] * f64::from(ex) * speed);
                self.walls.push(WallLink { out: i * n + cell, slot, gain });
            }
        };
        for x in 0..nx {
            link(x, 0);
            link(x, ny - 1);
        }
        for y in 1..ny - 1 {
            link(0, y);
            link(nx - 1, y);
        }
    }

    /// Replaces the shape and keeps the flow as a starting guess.
    ///
    /// # Errors
    /// If the shape does not fit. The old shape then stays in place.
    pub fn set_shape(&mut self, shape: &Shape) -> Result<(), CutError> {
        self.place(CutShape::new(self.setup.grid, shape)?, shape.len());
        Ok(())
    }

    fn place(&mut self, cut: CutShape, vertices: usize) {
        let grid = self.setup.grid;
        let n = grid.cells();
        let mut was = vec![false; n];
        let mut now = vec![false; n];
        self.shape.solid.iter().for_each(|&c| was[c] = true);
        cut.solid.iter().for_each(|&c| now[c] = true);
        // Cells the shape has just left take the mean of their fluid neighbours.
        for &c in self.shape.solid.iter().filter(|&&c| !now[c]) {
            let near: Vec<usize> =
                (1..Q).map(|i| grid.step(c, i)).filter(|&m| !was[m] && !now[m]).collect();
            let k = T::of(1.0 / near.len().max(1) as f64);
            for i in 0..Q {
                let sum = near.iter().fold(T::ZERO, |s, &m| s + self.g[i * n + m]);
                self.g[i * n + c] = sum * k;
            }
        }
        for &c in &cut.solid {
            (0..Q).for_each(|i| self.g[i * n + c] = T::ZERO);
        }
        self.body = cut.cuts.iter().map(|c| Self::body_link(grid, c)).collect();
        self.shape = cut;
        self.vertices = vertices;
    }

    fn body_link(grid: Grid, c: &Cut) -> BodyLink<T> {
        let n = grid.cells();
        let far = if c.behind { grid.step(c.cell, OPP[c.dir]) } else { c.cell };
        BodyLink {
            cell: c.cell,
            out: c.dir * n + c.cell,
            back: OPP[c.dir] * n + c.cell,
            far: c.dir * n + far,
            slot: OPP[c.dir] * n + grid.step(c.cell, c.dir),
            near_w: T::of(c.q / (1.0 + c.q)),
            far_w: T::of((1.0 - c.q) / (1.0 + c.q)),
        }
    }

    #[inline(always)]
    pub(crate) fn cell_state(&self, cell: usize) -> [T; Q] {
        let n = self.setup.grid.cells();
        std::array::from_fn(|i| self.g[i * n + cell])
    }

    /// Population sent back by the wall on a body link.
    #[inline(always)]
    pub(crate) fn reflected(&self, l: &BodyLink<T>) -> T {
        l.near_w * (self.g[l.out] + self.g[l.back]) + l.far_w * self.g[l.far]
    }

    fn step(&mut self) {
        let grid = self.setup.grid;
        let n = grid.cells();
        // All patches are computed from the clean state before any is written.
        let mut patches = std::mem::take(&mut self.patches);
        let mut topups = std::mem::take(&mut self.topups);
        patches.clear();
        topups.clear();
        // Interpolating at the wall loses or gains a little mass. Putting the
        // difference back into the cell's rest population closes the leak, which
        // matters: without this the drag of a flat-fronted body changes by
        // several percent as it moves across a cell.
        topups.extend(self.body.iter().map(|l| (l.cell, self.g[l.out] - self.reflected(l))));
        patches.extend(self.body.iter().map(|l| (l.slot, self.reflected(l))));
        patches.extend(self.walls.iter().map(|l| (l.slot, self.g[l.out] + l.gain)));
        let nl = T::of(self.setup.rates().inertia);
        patches.extend(self.outlet.iter().map(|l| {
            let (_, ux, uy) = moments(&self.cell_state(l.cell));
            let eu = T::of(f64::from(E[l.dir][0])) * ux + T::of(f64::from(E[l.dir][1])) * uy;
            let sq = T::of(4.5) * eu * eu - T::of(1.5) * (ux * ux + uy * uy);
            (l.slot, T::of(2.0 * W[l.dir]) * nl * sq - self.g[l.dir * n + l.cell])
        }));
        for &(slot, v) in &patches {
            self.g[slot] = v;
        }
        for &(cell, v) in &topups {
            self.g[cell] += v;
        }
        self.topups = topups;
        self.patches = patches;

        let c = self.coef;
        let hop = std::array::from_fn(|i| grid.hop(i));
        let unused = [&self.g[..n]; 2];
        sweep(grid, &self.g, &mut self.next, hop, unused, |h, _, _| collide(h, &c));
        for &s in &self.shape.solid {
            (0..Q).for_each(|i| self.next[i * n + s] = T::ZERO);
        }
        std::mem::swap(&mut self.g, &mut self.next);
        self.steps += 1;
        self.since_check += 1;
    }

    /// Takes `n` time steps.
    pub fn run(&mut self, n: usize) {
        for _ in 0..n {
            self.step();
        }
    }

    /// Mean change of the velocity per step since the last call, relative to
    /// the inflow speed. It goes to zero as the flow becomes steady.
    pub fn residual(&mut self) -> f64 {
        let grid = self.setup.grid;
        let mut sum = 0.0;
        for y in 0..grid.ny {
            for x in 0..grid.nx {
                let c = grid.at(x, y);
                let (_, ux, uy) = moments(&self.cell_state(c));
                let old = std::mem::replace(&mut self.last_u[c], [ux, uy]);
                sum += (ux - old[0]).f64().powi(2) + (uy - old[1]).f64().powi(2);
            }
        }
        let steps = std::mem::take(&mut self.since_check).max(1) as f64;
        (sum / (grid.nx * grid.ny) as f64).sqrt() / (self.setup.speed * steps)
    }

    /// Runs until [`Flow::residual`] falls below `tol`, or for `max_steps`.
    /// Returns whether it converged.
    pub fn converge(&mut self, tol: f64, max_steps: usize) -> bool {
        let mut acc = Anderson::new(DEPTH);
        self.residual();
        for _ in 0..max_steps.div_ceil(BATCH) {
            let r = self.advance(&mut acc);
            if r < tol {
                return true;
            }
            if !r.is_finite() {
                return false;
            }
        }
        false
    }

    /// One accelerated batch of time steps. Returns the residual before the
    /// extrapolation, so it measures the flow and not the acceleration.
    pub fn advance(&mut self, acc: &mut Anderson<T>) -> f64 {
        let before = pack(self.setup.grid, &self.g);
        self.residual();
        self.run(BATCH);
        let r = self.residual();
        let mut after = pack(self.setup.grid, &self.g);
        acc.improve(&before, &mut after);
        if self.setup.mirror {
            symmetrise(self.setup.grid, &mut after);
        }
        unpack(self.setup.grid, &after, &mut self.g);
        r
    }

    /// Force of the fluid on the shape, `[drag, lift]`, in lattice units.
    #[must_use]
    pub fn force(&self) -> [f64; 2] {
        let mut f = [0.0; 2];
        for (l, c) in self.body.iter().zip(&self.shape.cuts) {
            let m = (self.g[l.out] + self.reflected(l)).f64();
            f[0] += m * f64::from(E[c.dir][0]);
            f[1] += m * f64::from(E[c.dir][1]);
        }
        f
    }

    /// The part of the force that comes from pressure, `[drag, lift]`. The rest
    /// is friction. `shape` must be the one in the flow.
    ///
    /// The pressure on the wall is extrapolated from two points further out, so
    /// this is less accurate than [`Flow::force`]. It is for understanding the
    /// drag, not for optimising it.
    #[must_use]
    pub fn pressure_force(&self, shape: &Shape) -> [f64; 2] {
        const NEAR: f64 = 1.5;
        const FAR: f64 = 2.5;
        let n = self.setup.grid.cells();
        let mut inside = vec![false; n];
        self.shape.solid.iter().for_each(|&c| inside[c] = true);
        let mut f = [0.0; 2];
        for (a, b) in shape.edges() {
            // Outward, and as long as the edge.
            let out = [b[1] - a[1], a[0] - b[0]];
            let l = out[0].hypot(out[1]);
            if l < 1e-12 {
                continue;
            }
            let p = |d: f64| {
                let x = 0.5 * (a[0] + b[0]) + d * out[0] / l;
                let y = 0.5 * (a[1] + b[1]) + d * out[1] / l;
                self.pressure_at([x, y], &inside)
            };
            let wall = match (p(NEAR), p(FAR)) {
                (Some(near), Some(far)) => near + NEAR / (FAR - NEAR) * (near - far),
                (near, far) => near.or(far).unwrap_or(0.0),
            };
            f[0] -= wall * out[0];
            f[1] -= wall * out[1];
        }
        f
    }

    /// Pressure between cells, from whichever of the four around `p` are fluid.
    fn pressure_at(&self, p: [f64; 2], inside: &[bool]) -> Option<f64> {
        let grid = self.setup.grid;
        let (x0, y0) = (p[0].floor(), p[1].floor());
        let (mut sum, mut weight) = (0.0, 0.0);
        for (dx, dy) in [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0)] {
            let (x, y) = (x0 + dx, y0 + dy);
            if x < 0.0 || y < 0.0 || x >= grid.nx as f64 || y >= grid.ny as f64 {
                continue;
            }
            let (x, y) = (x as usize, y as usize);
            if inside[grid.at(x, y)] {
                continue;
            }
            let w = (1.0 - (p[0] - x as f64).abs()) * (1.0 - (p[1] - y as f64).abs());
            sum += w * self.at(x, y)[0] / 3.0;
            weight += w;
        }
        (weight > 1e-9).then_some(sum / weight)
    }

    /// Turns a force into a coefficient, `F / (U^2 d / 2)`.
    #[must_use]
    pub fn coefficient(&self, force: f64, d: f64) -> f64 {
        2.0 * force / (self.setup.speed.powi(2) * d)
    }

    /// Density deviation and velocity at cell `(x, y)`. Pressure is a third of
    /// the density deviation.
    #[must_use]
    pub fn at(&self, x: usize, y: usize) -> [f64; 3] {
        let (r, ux, uy) = moments(&self.cell_state(self.setup.grid.at(x, y)));
        [r.f64(), ux.f64(), uy.f64()]
    }

    /// The links between the fluid and the shape.
    #[must_use]
    pub fn cuts(&self) -> &[Cut] {
        &self.shape.cuts
    }

    /// Storage indices of the cells inside the shape.
    #[must_use]
    pub fn solid(&self) -> &[usize] {
        &self.shape.solid
    }

    /// The same flow in double precision.
    pub(crate) fn widen(&self) -> Flow<f64> {
        let mut wide = Flow::<f64>::empty(self.setup);
        wide.g = self.g.iter().map(|v| v.f64()).collect();
        wide.place(self.shape.clone(), self.vertices);
        wide
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_uniform_pressure_gradient_pushes_like_buoyancy() {
        let grid = Grid { nx: 60, ny: 50 };
        let setup = Setup::at_reynolds(grid, 14.0, 20.0, 0.1, Tunnel::Moving);
        let shape = Shape::ellipse([28.3, 24.6], 11.0, 5.0, 150).rotated(0.5);
        let mut flow = Flow::<f64>::new(setup, &shape).unwrap();
        let n = grid.cells();
        let slope = 3e-4;
        for x in 0..grid.nx {
            for y in 0..grid.ny {
                for i in 0..Q {
                    flow.g[i * n + grid.at(x, y)] = W[i] * slope * x as f64;
                }
            }
        }
        let [fx, fy] = flow.pressure_force(&shape);
        let want = -slope / 3.0 * shape.area();
        assert!((fx / want - 1.0).abs() < 1e-12, "{fx} against {want}");
        assert!((fy / want).abs() < 1e-12);
    }
}
