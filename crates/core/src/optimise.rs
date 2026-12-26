//! Turning a shape gradient into a better shape.
//!
//! The raw gradient has one spike per lattice link, so it cannot be followed
//! directly. [`Descent`] measures lengths in a Sobolev metric instead, which
//! gives the smooth outline motion that cuts the force fastest, with the
//! constraints taken out exactly to first order. What is left of a constraint
//! after a finite step is corrected afterwards.

use crate::accel::cholesky_solve;
use crate::shape::{P2, Shape};

/// What the optimiser must respect.
#[derive(Clone, Debug)]
pub enum Constraint {
    /// Keep the area and the centre of area.
    Area,
    /// Always contain this shape. The area is free.
    Cover(Shape),
}

/// A smooth motion of the outline.
#[derive(Clone, Debug)]
pub struct Direction {
    /// Displacement of each vertex. The largest is one cell long.
    pub moves: Vec<P2>,
    /// Predicted change of the objective for a unit step. Negative, or zero at
    /// an optimum.
    pub slope: f64,
}

/// Turns gradients into outline motions.
#[derive(Clone, Debug)]
pub struct Descent {
    /// The constraint.
    pub constraint: Constraint,
    /// Smoothing length of the metric, in cells.
    pub smoothing: f64,
    area: f64,
    centre: P2,
}

/// Outline distance below which a vertex counts as resting on the covered shape.
const CONTACT: f64 = 0.02;

fn unit(v: P2) -> (P2, f64) {
    let l = v[0].hypot(v[1]).max(1e-12);
    ([v[0] / l, v[1] / l], l)
}

impl Descent {
    /// A descent that starts from `shape` and keeps to `constraint`.
    #[must_use]
    pub fn new(shape: &Shape, constraint: Constraint) -> Self {
        Self { constraint, smoothing: 3.0, area: shape.area(), centre: shape.centroid() }
    }

    /// The steepest smooth descent direction for vertex gradients `grad`.
    #[must_use]
    pub fn direction(&self, shape: &Shape, grad: &[P2]) -> Direction {
        let n = shape.len();
        let normals: Vec<(P2, f64)> = shape.area_normals().into_iter().map(unit).collect();
        let g: Vec<f64> =
            normals.iter().zip(grad).map(|((u, _), g)| u[0] * g[0] + u[1] * g[1]).collect();

        // Vertices resting on the covered shape may only move outwards. Which
        // ones want to move inwards depends on the answer, hence the loop.
        let touching: Vec<bool> = match &self.constraint {
            Constraint::Area => vec![false; n],
            Constraint::Cover(c) => shape.pts.iter().map(|p| c.closest(*p).1 < CONTACT).collect(),
        };
        let mut held = vec![false; n];
        let mut v = self.solve(shape, &normals, &g, &held);
        for _ in 0..12 {
            let mut changed = false;
            for k in 0..n {
                if touching[k] && !held[k] && v[k] < 0.0 {
                    held[k] = true;
                    changed = true;
                }
            }
            if !changed {
                break;
            }
            v = self.solve(shape, &normals, &g, &held);
        }

        let peak = v.iter().fold(0.0f64, |m, x| m.max(x.abs()));
        if peak <= 0.0 {
            return Direction { moves: vec![[0.0; 2]; n], slope: 0.0 };
        }
        v.iter_mut().for_each(|x| *x /= peak);
        let slope = v.iter().zip(&g).map(|(v, g)| v * g).sum();
        let moves = v.iter().zip(&normals).map(|(v, (u, _))| [v * u[0], v * u[1]]).collect();
        Direction { moves, slope }
    }

    /// Normal speeds that minimise `g.v + |v|^2 / 2` in the metric, subject to
    /// the linearised constraints and to `v = 0` at held vertices.
    fn solve(&self, shape: &Shape, normals: &[(P2, f64)], g: &[f64], held: &[bool]) -> Vec<f64> {
        let n = shape.len();
        let mut m = vec![vec![0.0; n]; n];
        for k in 0..n {
            m[k][k] += normals[k].1;
        }
        for (k, (a, b)) in shape.edges().enumerate() {
            let w = self.smoothing.powi(2) / unit([b[0] - a[0], b[1] - a[1]]).1;
            let j = (k + 1) % n;
            m[k][k] += w;
            m[j][j] += w;
            m[k][j] -= w;
            m[j][k] -= w;
        }
        for k in (0..n).filter(|&k| held[k]) {
            m[k].iter_mut().for_each(|x| *x = 0.0);
            m.iter_mut().for_each(|r| r[k] = 0.0);
            m[k][k] = 1.0;
        }
        let free = |k: usize| if held[k] { 0.0 } else { 1.0 };
        let mut rows: Vec<Vec<f64>> = Vec::new();
        if matches!(self.constraint, Constraint::Area) {
            rows.push((0..n).map(|k| normals[k].1 * free(k)).collect());
            for d in 0..2 {
                let arm = |k: usize| shape.pts[k][d] - self.centre[d];
                rows.push((0..n).map(|k| normals[k].1 * arm(k) * free(k)).collect());
            }
        }
        let inverse = |rhs: &[f64]| {
            let mut x = rhs.to_vec();
            cholesky_solve(&mut m.clone(), &mut x).expect("the metric is positive definite");
            x
        };
        let minus_g: Vec<f64> = (0..n).map(|k| -g[k] * free(k)).collect();
        let mut v = inverse(&minus_g);
        if !rows.is_empty() {
            let lifted: Vec<Vec<f64>> = rows.iter().map(|r| inverse(r)).collect();
            let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
            let mut s: Vec<Vec<f64>> =
                rows.iter().map(|r| lifted.iter().map(|l| dot(r, l)).collect()).collect();
            let mut mu: Vec<f64> = rows.iter().map(|r| dot(r, &v)).collect();
            cholesky_solve(&mut s, &mut mu).expect("the constraints are independent");
            for (l, mu) in lifted.iter().zip(mu) {
                v.iter_mut().zip(l).for_each(|(v, l)| *v -= mu * l);
            }
        }
        v
    }

    /// Moves `shape` a distance `step` along `dir` and restores the constraint.
    /// Returns `None` if the result crosses itself.
    #[must_use]
    pub fn advance(&self, shape: &Shape, dir: &Direction, step: f64) -> Option<Shape> {
        const MAX_EDGE_RATIO: f64 = 4.0;
        let mut next = shape.clone();
        for (p, m) in next.pts.iter_mut().zip(&dir.moves) {
            p[0] += step * m[0];
            p[1] += step * m[1];
        }
        if next.edge_ratio() > MAX_EDGE_RATIO {
            next = next.resampled(shape.len());
        }
        match &self.constraint {
            Constraint::Area => {
                next = next.scaled((self.area / next.area()).sqrt());
                let c = next.centroid();
                next = next.moved([self.centre[0] - c[0], self.centre[1] - c[1]]);
            }
            Constraint::Cover(inner) => cover(&mut next, inner),
        }
        (next.area() > 0.0 && !next.self_intersects()).then_some(next)
    }
}

/// Pushes the outline out wherever it cuts into `inner`.
fn cover(shape: &mut Shape, inner: &Shape) {
    for p in &mut shape.pts {
        if inner.contains(*p) {
            *p = inner.closest(*p).0;
        }
    }
    // Vertices are now clear, but an edge can still cut a corner.
    for _ in 0..4 {
        let mut worst = 0.0f64;
        for q in &inner.pts {
            if shape.contains(*q) {
                continue;
            }
            let (c, d) = shape.closest(*q);
            worst = worst.max(d);
            if d < 1e-9 {
                continue;
            }
            let push = [q[0] - c[0], q[1] - c[1]];
            let n = shape.len();
            let edge = (0..n)
                .min_by(|&i, &j| {
                    let gap = |k: usize| {
                        let (a, b) = (shape.pts[k], shape.pts[(k + 1) % n]);
                        (a[0] - c[0]).hypot(a[1] - c[1]) + (b[0] - c[0]).hypot(b[1] - c[1])
                            - (a[0] - b[0]).hypot(a[1] - b[1])
                    };
                    gap(i).total_cmp(&gap(j))
                })
                .unwrap_or(0);
            for k in [edge, (edge + 1) % n] {
                shape.pts[k][0] += push[0];
                shape.pts[k][1] += push[1];
            }
        }
        if worst < 1e-6 {
            break;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Gradient of the second moment `integral of (y - y0)^2`: a stand-in for
    /// drag whose optimum is known to be long and thin.
    fn flatten(shape: &Shape, y0: f64) -> Vec<P2> {
        shape
            .area_normals()
            .iter()
            .zip(&shape.pts)
            .map(|(n, p)| [n[0] * (p[1] - y0).powi(2), n[1] * (p[1] - y0).powi(2)])
            .collect()
    }

    #[test]
    fn keeps_area_and_centre_while_descending() {
        let mut s = Shape::circle([50.0, 40.0], 10.0, 120);
        let d = Descent::new(&s, Constraint::Area);
        for _ in 0..20 {
            let dir = d.direction(&s, &flatten(&s, 40.0));
            assert!(dir.slope < 0.0);
            s = d.advance(&s, &dir, 0.4).unwrap();
        }
        let (lo, hi) = s.bounds();
        assert!((s.area() - std::f64::consts::PI * 100.0).abs() < 1e-9);
        let c = s.centroid();
        assert!((c[0] - 50.0).abs() < 1e-9 && (c[1] - 40.0).abs() < 1e-9);
        assert!(hi[0] - lo[0] > 1.5 * (hi[1] - lo[1]));
    }

    #[test]
    fn a_uniform_gradient_is_already_optimal() {
        // If the gradient is a multiple of the area gradient, no motion that
        // keeps the area helps.
        let s = Shape::ellipse([50.0, 40.0], 12.0, 6.0, 100);
        let d = Descent::new(&s, Constraint::Area);
        let g: Vec<P2> = s.area_normals().iter().map(|n| [3.0 * n[0], 3.0 * n[1]]).collect();
        assert!(d.direction(&s, &g).slope.abs() < 1e-6);
    }

    #[test]
    fn never_cuts_into_the_covered_shape() {
        let inner = Shape::new(vec![[40.0, 35.0], [52.0, 35.0], [52.0, 45.0], [40.0, 45.0]]).resampled(100);
        let mut s = inner.clone();
        let d = Descent::new(&s, Constraint::Cover(inner.clone()));
        // Push the front out and everything else in.
        for _ in 0..15 {
            let g: Vec<P2> = s
                .area_normals()
                .iter()
                .zip(&s.pts)
                .map(|(n, p)| {
                    let k = if p[0] < 42.0 { -1.0 } else { 1.0 };
                    [n[0] * k, n[1] * k]
                })
                .collect();
            s = d.advance(&s, &d.direction(&s, &g), 0.3).unwrap();
        }
        assert!(s.area() > inner.area() + 5.0);
        for p in &inner.pts {
            assert!(s.contains(*p) || s.closest(*p).1 < 1e-3, "{p:?} is exposed");
        }
    }
}
