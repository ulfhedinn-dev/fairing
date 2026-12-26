//! The whole loop: solve the flow, solve the adjoint, move the outline, repeat.
//!
//! A [`Session`] does its work in small slices, so the same code runs a batch
//! job on the command line and keeps a browser page responsive.

use crate::accel::Anderson;
use crate::adjoint::Adjoint;
use crate::check::{GradientCheck, wobble};
use crate::cut::{CutError, CutShape};
use crate::flow::{BATCH, DEPTH, Flow, Setup};
use crate::optimise::{Constraint, Descent, Direction};
use crate::real::Real;
use crate::shape::{P2, Shape};

/// What the session is working on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum Phase {
    /// Settling the flow around the current or a trial shape.
    Flow = 0,
    /// Solving for the gradient.
    Gradient = 1,
    /// Flow and gradient are ready. Waiting to be told to move the shape.
    Ready = 2,
    /// No smooth motion of the outline helps any more.
    Optimal = 3,
    /// The flow does not settle: it sheds vortices, or it blew up.
    Unsteady = 4,
}

/// When to stop.
#[derive(Clone, Copy, Debug)]
pub struct Tolerances {
    /// Relative force error to aim for in the flow solve. Small steps are
    /// solved more tightly than this.
    pub flow: f64,
    /// Relative error to aim for in the gradient solve.
    pub adjoint: f64,
    /// Give up on a flow solve after this many time steps.
    pub max_steps: usize,
    /// Stop when a one-cell step promises less than this relative gain.
    pub gain: f64,
}

impl Default for Tolerances {
    fn default() -> Self {
        Self { flow: 5e-4, adjoint: 5e-3, max_steps: 60_000, gain: 2e-4 }
    }
}

/// An accepted shape.
#[derive(Clone, Copy, Debug)]
pub struct Record {
    /// Drag coefficient on the reference diameter.
    pub drag: f64,
    /// The part of the drag that comes from pressure. The rest is friction.
    pub pressure: f64,
    /// Lift coefficient on the reference diameter.
    pub lift: f64,
    /// Area relative to the starting shape.
    pub area: f64,
    /// Total flow and adjoint steps so far.
    pub work: usize,
}

/// Decides when a sequence of values has settled.
///
/// A flat stretch is not enough, because the force can pause while the wake is
/// still moving. The error is taken to be the recent spread of the value, or the
/// rate of change of the field over a typical settling time if that is larger.
/// Against fully converged flows at Reynolds numbers from 5 to 100 this
/// overestimates the true error more often than not.
#[derive(Default)]
struct Settling(Vec<f64>);

impl Settling {
    fn push(&mut self, v: f64, residual: f64) -> f64 {
        const WINDOW: usize = 5;
        const SETTLING_TIME: f64 = 1000.0;
        self.0.push(v);
        if self.0.len() < WINDOW {
            return f64::INFINITY;
        }
        let tail = &self.0[self.0.len() - WINDOW..];
        let (lo, hi) =
            tail.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &v| (l.min(v), h.max(v)));
        ((hi - lo) / v.abs().max(1e-300)).max(SETTLING_TIME * residual)
    }
}

/// A flow, its adjoint, and the shape being improved.
pub struct Session<T: Real> {
    /// The flow around the shape in [`Session::showing`].
    pub flow: Flow<T>,
    /// The adjoint for the last accepted shape.
    pub adjoint: Adjoint<T>,
    /// The best shape so far.
    pub shape: Shape,
    /// Accepted shapes, first to last.
    pub history: Vec<Record>,
    /// Largest outline motion of the next step, in cells.
    pub step: f64,
    /// Vertex gradient of the drag coefficient at the best shape.
    pub gradient: Vec<P2>,
    /// Length that coefficients are based on.
    pub diameter: f64,
    /// Current phase.
    pub phase: Phase,
    trial: Option<Shape>,
    descent: Descent,
    direction: Option<Direction>,
    saved: Vec<T>,
    tol: Tolerances,
    acc: Anderson<T>,
    settling: Settling,
    spent: usize,
    /// The trial is the first wrapping, which is accepted whatever its drag.
    wrapping: bool,
    start_area: f64,
}

const MAX_STEP: f64 = 1.5;
const MIN_STEP: f64 = 0.03;

impl<T: Real> Session<T> {
    /// Starts with `shape` in the flow described by `setup`. If the setup is
    /// mirrored, the shape must come from [`Shape::mirrored`] at its centre line.
    ///
    /// # Errors
    /// If the shape does not fit the lattice.
    pub fn new(
        setup: Setup,
        shape: Shape,
        constraint: Constraint,
        tol: Tolerances,
    ) -> Result<Self, CutError> {
        let flow = Flow::new(setup, &shape)?;
        let adjoint = Adjoint::new(&flow, [1.0, 0.0]);
        Ok(Self {
            adjoint,
            diameter: shape.equivalent_diameter(),
            descent: Descent::new(&shape, constraint, setup.mirror.then(|| setup.centre_line())),
            start_area: shape.area(),
            gradient: vec![[0.0; 2]; shape.len()],
            shape,
            flow,
            history: Vec::new(),
            step: 0.6,
            phase: Phase::Flow,
            trial: None,
            direction: None,
            saved: Vec::new(),
            tol,
            acc: Anderson::new(DEPTH),
            settling: Settling::default(),
            spent: 0,
            wrapping: false,
        })
    }

    /// The shape currently in the flow: the trial if there is one.
    #[must_use]
    pub fn showing(&self) -> &Shape {
        self.trial.as_ref().unwrap_or(&self.shape)
    }

    /// The outline motion that cuts drag fastest at the best shape, if it is
    /// known. The largest displacement is one cell.
    #[must_use]
    pub fn next_move(&self) -> Option<&[P2]> {
        self.direction.as_ref().map(|d| d.moves.as_slice())
    }

    /// Relative drag reduction so far.
    #[must_use]
    pub fn saving(&self) -> f64 {
        match (self.history.first(), self.history.last()) {
            (Some(a), Some(b)) => 1.0 - b.drag / a.drag,
            _ => 0.0,
        }
    }

    /// Starts a finite-difference check of the drag gradient along a random
    /// smooth motion of the outline. `None` until there is a gradient.
    #[must_use]
    pub fn check_gradient(&self, seed: u64) -> Option<GradientCheck> {
        let settled = matches!(self.phase, Phase::Ready | Phase::Optimal);
        settled.then(|| {
            let moves = wobble(&self.shape, seed);
            GradientCheck::new(&self.flow, &self.adjoint, &self.shape, &moves)
        })
    }

    fn begin(&mut self, phase: Phase) {
        self.phase = phase;
        self.acc.reset();
        self.settling = Settling::default();
        self.spent = 0;
    }

    /// Does one batch of work. Returns `false` once there is nothing to do
    /// until [`Session::improve`] is called.
    pub fn tick(&mut self) -> bool {
        match self.phase {
            Phase::Flow => self.tick_flow(),
            Phase::Gradient => self.tick_adjoint(),
            Phase::Ready | Phase::Optimal | Phase::Unsteady => return false,
        }
        true
    }

    /// Runs until there is nothing to do.
    pub fn settle(&mut self) -> Phase {
        while self.tick() {}
        self.phase
    }

    /// How well a flow must be settled. A trial step is judged by its change in
    /// drag, so the error has to be small next to the change that is expected.
    fn flow_target(&self) -> f64 {
        const FINEST: f64 = 2e-5;
        match (&self.trial, &self.direction, self.history.last()) {
            (Some(_), Some(d), Some(h)) if !self.wrapping => {
                (-0.1 * d.slope * self.step / h.drag).clamp(FINEST, self.tol.flow.max(FINEST))
            }
            _ => self.tol.flow,
        }
    }

    fn tick_flow(&mut self) {
        let r = self.flow.advance(&mut self.acc);
        self.spent += BATCH;
        let [drag, lift] = self.flow.force();
        let error = self.settling.push(drag, r);
        if !r.is_finite() || self.spent >= self.tol.max_steps {
            if self.trial.is_some() && !self.wrapping {
                self.reject();
            } else {
                self.phase = Phase::Unsteady;
            }
            return;
        }
        if error > self.flow_target() {
            return;
        }
        let drag = self.flow.coefficient(drag, self.diameter);
        let lift = self.flow.coefficient(lift, self.diameter);
        let worse = self.history.last().is_some_and(|last| drag >= last.drag);
        if worse && !std::mem::take(&mut self.wrapping) {
            self.reject();
            return;
        }
        if let Some(t) = self.trial.take() {
            self.shape = t;
            self.step = (self.step * 1.3).min(MAX_STEP);
        }
        let pressure = self.flow.pressure_force(&self.shape)[0];
        self.history.push(Record {
            drag,
            pressure: self.flow.coefficient(pressure, self.diameter),
            lift,
            area: self.shape.area() / self.start_area,
            work: self.flow.steps + self.adjoint.steps,
        });
        if self.history.len() == 1 && matches!(self.descent.constraint, Constraint::Cover(_)) {
            // The bare body is the baseline. The search starts from a loose
            // wrapping around it, which may well be worse at first.
            let wrap = self.descent.first(&self.shape);
            if self.flow.set_shape(&wrap).is_ok() {
                self.wrapping = true;
                self.trial = Some(wrap);
                self.begin(Phase::Flow);
            } else {
                self.phase = Phase::Optimal;
            }
            return;
        }
        self.wrapping = false;
        self.saved.clone_from(&self.flow.g);
        self.adjoint.linearise(&self.flow);
        self.begin(Phase::Gradient);
    }

    fn tick_adjoint(&mut self) {
        let r = self.adjoint.advance(&self.flow, &mut self.acc);
        self.spent += BATCH;
        let g = self.adjoint.gradient(&self.flow);
        // Watch the response to a fixed, generic motion of the outline.
        let probe: f64 = g.iter().map(|g| g[0] * g[0] + g[1] * g[1]).sum::<f64>().sqrt();
        let error = self.settling.push(probe, r);
        if !r.is_finite() {
            self.phase = Phase::Unsteady;
            return;
        }
        if error > self.tol.adjoint && self.spent < self.tol.max_steps {
            return;
        }
        let k = self.flow.coefficient(1.0, self.diameter);
        self.gradient = g.iter().map(|g| [k * g[0], k * g[1]]).collect();
        let dir = self.descent.direction(&self.shape, &self.gradient);
        let drag = self.history.last().map_or(1.0, |h| h.drag);
        let done = -dir.slope < self.tol.gain * drag;
        self.direction = Some(dir);
        self.begin(if done { Phase::Optimal } else { Phase::Ready });
    }

    /// Goes back to the best shape and tries again with a smaller step.
    fn reject(&mut self) {
        self.trial = None;
        self.step *= 0.4;
        // The shape goes back first: placing it resets the cells it covers.
        self.flow.set_shape(&self.shape).expect("the best shape fits");
        self.flow.g.clone_from(&self.saved);
        if self.step < MIN_STEP {
            self.begin(Phase::Optimal);
        } else {
            self.begin(Phase::Ready);
            self.improve();
        }
    }

    /// Moves the outline one step and starts solving the flow around it.
    /// Does nothing unless the session is [`Phase::Ready`].
    pub fn improve(&mut self) {
        if self.phase != Phase::Ready {
            return;
        }
        let Some(dir) = &self.direction else { return };
        while self.step >= MIN_STEP {
            let next = self.descent.advance(&self.shape, dir, self.step);
            if let Some(next) = next.filter(|s| CutShape::new(self.flow.setup.grid, s).is_ok()) {
                self.flow.set_shape(&next).expect("just checked");
                self.trial = Some(next);
                self.begin(Phase::Flow);
                return;
            }
            self.step *= 0.5;
        }
        self.begin(Phase::Optimal);
    }

    /// Alternates [`Session::improve`] and solving, for at most `n` accepted shapes.
    pub fn optimise(&mut self, n: usize) -> Phase {
        self.settle();
        let target = self.history.len() + n;
        while self.phase == Phase::Ready && self.history.len() < target {
            self.improve();
            self.settle();
        }
        self.phase
    }
}
