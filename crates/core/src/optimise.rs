//! Turning a shape gradient into a better shape.
//!
//! The raw gradient has one spike per lattice link, so it cannot be followed
//! directly. [`Descent`] measures lengths in a Sobolev metric instead, which
//! gives the smooth outline motion that cuts the force fastest, with the
//! constraints taken out exactly to first order. What is left of a constraint
//! after a finite step is corrected afterwards.

use crate::linalg::Cholesky;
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
    smoothing: f64,
    /// Outline features shorter than about six times this are damped, in cells.
    finest: f64,
    area: f64,
    centre: P2,
    /// Height of the line of symmetry, if there is one.
    mirror: Option<f64>,
}

/// Outline distance below which a vertex counts as resting on the covered shape.
const CONTACT: f64 = 0.02;

fn dot2(a: P2, b: P2) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

/// Length of the longest vector.
fn largest(v: &[P2]) -> f64 {
    v.iter().fold(0.0, |m, v| m.max(v[0].hypot(v[1])))
}

/// Length of the edge that starts at vertex `k`.
fn length(shape: &Shape, k: usize) -> f64 {
    let (a, b) = (shape.pts[k], shape.pts[(k + 1) % shape.len()]);
    (b[0] - a[0]).hypot(b[1] - a[1])
}

impl Descent {
    /// A descent that starts from `shape` and keeps to `constraint`.
    ///
    /// The smoothing lengths scale with the shape, down to a floor set by the
    /// lattice. With `mirror`, the shape must come from [`Shape::mirrored`] at
    /// that height, and it stays symmetric.
    #[must_use]
    pub fn new(shape: &Shape, constraint: Constraint, mirror: Option<f64>) -> Self {
        let d = shape.equivalent_diameter();
        Self {
            mirror,
            constraint,
            smoothing: (d / 8.0).max(2.5),
            finest: (d / 24.0).max(0.8),
            area: shape.area(),
            centre: shape.centroid(),
        }
    }

    /// The outline to start from: a loose, smooth wrapping when there is
    /// something to cover, and otherwise the shape itself.
    #[must_use]
    pub fn first(&self, shape: &Shape) -> Shape {
        let Constraint::Cover(inner) = &self.constraint else { return shape.clone() };
        let n = shape.len();
        let margin = 0.08 * inner.equivalent_diameter();
        let hull = inner.hull();
        let pts = (0..4 * n)
            .map(|k| {
                let t = std::f64::consts::TAU * k as f64 / (4 * n) as f64;
                let u = [t.cos(), t.sin()];
                let far = hull.pts.iter().max_by(|a, b| dot2(**a, u).total_cmp(&dot2(**b, u)));
                let p = far.expect("a hull has vertices");
                [p[0] + margin * u[0], p[1] + margin * u[1]]
            })
            .collect();
        let mut wrap = Shape { pts }.resampled(n);
        self.fair(&mut wrap, 4.0);
        self.cover(&mut wrap, inner);
        if let Some(y) = self.mirror {
            wrap.symmetrise(y);
        }
        wrap
    }

    /// The steepest smooth descent direction for vertex gradients `grad`.
    #[must_use]
    pub fn direction(&self, shape: &Shape, grad: &[P2]) -> Direction {
        let n = shape.len();
        let normals = shape.area_normals();

        // Vertices resting on the covered shape may only move outwards. Which
        // ones want to move inwards depends on the answer, hence the loop.
        let mut touching = vec![false; n];
        if let Constraint::Cover(inner) = &self.constraint {
            for q in &inner.pts {
                let (edge, _, gap) = nearest_edge(shape, *q);
                if gap < CONTACT {
                    touching[edge] = true;
                    touching[(edge + 1) % n] = true;
                }
            }
        }
        let mut held = vec![false; n];
        let (mut v, free_peak) = self.solve(shape, &normals, grad, &held);
        for _ in 0..12 {
            let mut changed = false;
            for k in 0..n {
                if touching[k] && !held[k] && dot2(v[k], normals[k]) < 0.0 {
                    held[k] = true;
                    changed = true;
                }
            }
            if !changed {
                break;
            }
            v = self.solve(shape, &normals, grad, &held).0;
        }

        // What the constraints leave can be nothing but rounding.
        let peak = largest(&v);
        if peak <= 1e-9 * free_peak {
            return Direction { moves: vec![[0.0; 2]; n], slope: 0.0 };
        }
        v.iter_mut().flatten().for_each(|x| *x /= peak);
        let slope = v.iter().zip(grad).map(|(v, g)| dot2(*v, *g)).sum();
        Direction { moves: v, slope }
    }

    /// Vertex velocities that minimise `grad.v + |v|^2 / 2` in the metric,
    /// subject to the linearised constraints and to `v = 0` at held vertices.
    ///
    /// The whole displacement is smoothed, not only its normal part. A smooth
    /// displacement cannot fold a sharp corner over itself. Also returns the
    /// largest velocity there would be without the linearised constraints.
    fn solve(&self, shape: &Shape, normals: &[P2], grad: &[P2], held: &[bool]) -> (Vec<P2>, f64) {
        let n = shape.len();
        let filter = Filter::new(shape, self.smoothing, held);
        let inverse = |rhs: &[P2]| filter.apply(rhs);
        let minus: Vec<P2> = grad.iter().map(|g| [-g[0], -g[1]]).collect();
        let mut v = inverse(&minus);
        let free_peak = largest(&v);
        if matches!(self.constraint, Constraint::Area) {
            // Derivatives of the area and of its first moments. Rows need only
            // be independent, so moments are taken about the fixed centre.
            let mut rows = vec![normals.to_vec()];
            for d in 0..2 {
                let row = shape.pts.iter().zip(normals).map(|(p, u)| {
                    let arm = p[d] - self.centre[d];
                    [u[0] * arm, u[1] * arm]
                });
                rows.push(row.collect());
            }
            let lifted: Vec<Vec<P2>> = rows.iter().map(|r| inverse(r)).collect();
            let dot = |a: &[P2], b: &[P2]| a.iter().zip(b).map(|(a, b)| dot2(*a, *b)).sum::<f64>();
            let s: Vec<Vec<f64>> =
                rows.iter().map(|r| lifted.iter().map(|l| dot(r, l)).collect()).collect();
            let mut mu: Vec<f64> = rows.iter().map(|r| dot(r, &v)).collect();
            Cholesky::new(s).expect("the constraints are independent").solve(&mut mu);
            for (l, mu) in lifted.iter().zip(mu) {
                for (v, l) in v.iter_mut().zip(l) {
                    v[0] -= mu * l[0];
                    v[1] -= mu * l[1];
                }
            }
        }
        (v, free_peak)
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
        self.fair(&mut next, step);
        if next.edge_ratio() > MAX_EDGE_RATIO {
            next = next.resampled(shape.len());
        }
        match &self.constraint {
            Constraint::Area => {
                next = next.scaled((self.area / next.area()).sqrt());
                let c = next.centroid();
                next = next.moved([self.centre[0] - c[0], self.centre[1] - c[1]]);
            }
            Constraint::Cover(inner) => self.cover(&mut next, inner),
        }
        if let Some(y) = self.mirror {
            next.symmetrise(y);
        }
        (next.area() > 0.0 && !next.self_intersects()).then_some(next)
    }

    /// Pushes the outline out, smoothly, wherever it cuts into `inner`.
    fn cover(&self, shape: &mut Shape, inner: &Shape) {
        const CLOSE_ENOUGH: f64 = 0.25 * CONTACT;
        let n = shape.len();
        let filter = Filter::new(shape, 0.5 * self.smoothing, &vec![false; n]);
        for _ in 0..200 {
            let exposed = inner
                .pts
                .iter()
                .filter(|q| !shape.contains(**q))
                .map(|q| (nearest_edge(shape, *q), *q))
                .max_by(|a, b| a.0.2.total_cmp(&b.0.2));
            let Some(((edge, at, gap), q)) = exposed.filter(|e| e.0.2 > CLOSE_ENOUGH) else { return };
            let ends = [edge, (edge + 1) % n];
            let mut load = vec![[0.0; 2]; n];
            ends.iter().for_each(|&k| load[k] = [1.0, 0.0]);
            let bump = filter.apply(&load);
            let peak = 0.5 * (bump[ends[0]][0] + bump[ends[1]][0]);
            // Slightly further than needed, so that the loop ends.
            let k = (gap + 0.5 * CLOSE_ENOUGH) / (gap * peak);
            let push = [k * (q[0] - at[0]), k * (q[1] - at[1])];
            for (p, b) in shape.pts.iter_mut().zip(&bump) {
                p[0] += b[0] * push[0];
                p[1] += b[0] * push[1];
            }
        }
    }

    /// Damps features of the outline too small for the lattice to judge.
    ///
    /// The optimiser would otherwise use ripples a few cells long to trick the
    /// solver, and corners in the starting shape would never go away. Damping
    /// grows with the fourth power of the wavenumber, so the overall form is
    /// untouched, and it is proportional to `step`, so it vanishes at the end.
    fn fair(&self, shape: &mut Shape, step: f64) {
        let n = shape.len();
        let edge: Vec<f64> = (0..n).map(|k| length(shape, k).max(1e-9)).collect();
        let mass: Vec<f64> = (0..n).map(|k| 0.5 * (edge[k] + edge[(k + n - 1) % n])).collect();
        // Rows of the second-difference operator: at k-1, k and k+1.
        let bend = |k: usize| {
            let (a, b) = (1.0 / edge[(k + n - 1) % n], 1.0 / edge[k]);
            [((k + n - 1) % n, a), (k, -a - b), ((k + 1) % n, b)]
        };
        let strength = step * self.finest.powi(4);
        let mut m = vec![vec![0.0; n]; n];
        for k in 0..n {
            m[k][k] += mass[k];
            for (i, x) in bend(k) {
                for (j, y) in bend(k) {
                    m[i][j] += strength * x * y / mass[k];
                }
            }
        }
        let factor = Cholesky::new(m).expect("the filter is positive definite");
        for d in 0..2 {
            let mut x: Vec<f64> = (0..n).map(|k| mass[k] * shape.pts[k][d]).collect();
            factor.solve(&mut x);
            shape.pts.iter_mut().zip(x).for_each(|(p, x)| p[d] = x);
        }
    }
}

/// The smoothing operator that turns a force on each vertex into a motion of
/// the outline.
///
/// It inverts `mass - smoothing^2 d2/ds2` twice, so the response to a point
/// load is smooth and not merely continuous. Both components of the motion are
/// treated alike, and held vertices do not move.
struct Filter {
    factor: Cholesky,
    mass: Vec<f64>,
    held: Vec<bool>,
}

impl Filter {
    fn new(shape: &Shape, smoothing: f64, held: &[bool]) -> Self {
        let n = shape.len();
        let mass: Vec<f64> = (0..n)
            .map(|k| 0.5 * (length(shape, k) + length(shape, (k + n - 1) % n)))
            .collect();
        let mut m = vec![vec![0.0; n]; n];
        for k in 0..n {
            m[k][k] += mass[k];
        }
        for k in 0..n {
            let w = smoothing.powi(2) / length(shape, k).max(1e-9);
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
        let factor = Cholesky::new(m).expect("the filter is positive definite");
        Self { factor, mass, held: held.to_vec() }
    }

    fn apply(&self, load: &[P2]) -> Vec<P2> {
        let part = |d: usize| {
            let free = |k: usize, v: f64| if self.held[k] { 0.0 } else { v };
            let mut x: Vec<f64> = load.iter().enumerate().map(|(k, v)| free(k, v[d])).collect();
            self.factor.solve(&mut x);
            for (k, x) in x.iter_mut().enumerate() {
                *x = free(k, *x * self.mass[k]);
            }
            self.factor.solve(&mut x);
            x
        };
        part(0).into_iter().zip(part(1)).map(|(x, y)| [x, y]).collect()
    }
}

/// The edge of `shape` nearest to `q`, the nearest point on it, and the distance.
fn nearest_edge(shape: &Shape, q: P2) -> (usize, P2, f64) {
    let mut best = (0, q, f64::INFINITY);
    for (k, (a, b)) in shape.edges().enumerate() {
        let d = [b[0] - a[0], b[1] - a[1]];
        let t = (dot2([q[0] - a[0], q[1] - a[1]], d) / dot2(d, d).max(1e-18)).clamp(0.0, 1.0);
        let c = [a[0] + t * d[0], a[1] + t * d[1]];
        let gap = (q[0] - c[0]).hypot(q[1] - c[1]);
        if gap < best.2 {
            best = (k, c, gap);
        }
    }
    best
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
        let d = Descent::new(&s, Constraint::Area, None);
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
        let d = Descent::new(&s, Constraint::Area, None);
        let g: Vec<P2> = s.area_normals().iter().map(|n| [3.0 * n[0], 3.0 * n[1]]).collect();
        assert!(d.direction(&s, &g).slope == 0.0);
    }

    #[test]
    fn a_square_loses_its_corners_without_folding() {
        let c = [[40.0, 30.0], [61.0, 30.0], [61.0, 51.0], [40.0, 51.0]];
        let mut s = Shape::new(c.to_vec()).resampled(200);
        let d = Descent::new(&s, Constraint::Area, None);
        for k in 0..20 {
            let dir = d.direction(&s, &flatten(&s, 40.5));
            s = d.advance(&s, &dir, 0.8).unwrap_or_else(|| panic!("folded at step {k}"));
        }
    }

    #[test]
    fn never_cuts_into_the_covered_shape() {
        let inner = Shape::new(vec![[40.0, 35.0], [52.0, 35.0], [52.0, 45.0], [40.0, 45.0]]).resampled(100);
        let d = Descent::new(&inner, Constraint::Cover(inner.clone()), None);
        let mut s = d.first(&inner);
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
            assert!(s.contains(*p) || s.closest(*p).1 < CONTACT, "{p:?} is exposed");
        }
    }
}
