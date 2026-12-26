//! Steady two-dimensional flow past a shape, the exact derivative of its drag,
//! and an optimiser that uses it.
//!
//! - [`shape`]: closed polygons and their area, centroid and normals.
//! - [`cut`]: where a polygon crosses the lattice, and the derivative of that.
//! - [`flow`]: the lattice Boltzmann solver.
//! - [`adjoint`]: its discrete adjoint.

#![allow(clippy::cast_precision_loss, clippy::cast_possible_truncation)]

pub mod adjoint;
pub mod cut;
pub mod flow;
pub mod lattice;
pub mod real;
pub mod shape;

pub use adjoint::Adjoint;
pub use cut::{CutError, Grid};
pub use flow::{Flow, Setup, Tunnel};
pub use real::Real;
pub use shape::{P2, Shape};
