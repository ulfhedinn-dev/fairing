//! Steady two-dimensional flow past a shape, the exact derivative of its drag,
//! and an optimiser that uses it.
//!
//! - [`shape`]: closed polygons and their area, centroid and normals.
//! - [`cut`]: where a polygon crosses the lattice, and the derivative of that.
//! - [`flow`]: the lattice Boltzmann solver.
//! - [`adjoint`]: its discrete adjoint.
//! - [`optimise`]: from gradient to a better shape, within constraints.
//! - [`session`]: the whole loop, in slices.
//! - [`check`]: a finite-difference check of the gradient.
//! - [`accel`]: Anderson acceleration for both.

#![allow(clippy::cast_precision_loss, clippy::cast_possible_truncation)]

pub mod accel;
pub mod adjoint;
pub mod check;
pub mod cut;
pub mod flow;
pub mod lattice;
mod linalg;
pub mod optimise;
pub mod real;
pub mod session;
pub mod shape;

pub use accel::Anderson;
pub use adjoint::Adjoint;
pub use check::GradientCheck;
pub use cut::{CutError, Grid};
pub use flow::{Flow, Setup, Tunnel};
pub use optimise::Constraint;
pub use real::Real;
pub use session::{Phase, Session, Tolerances};
pub use shape::{P2, Shape};
