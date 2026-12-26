//! D2Q9 lattice constants and the two collision kernels: forward and adjoint.
//!
//! Populations are stored as deviations from the rest state, `h_i = f_i - w_i`,
//! with the incompressible equilibrium of He and Luo (1997). That makes the
//! density deviation `rho = sum h_i`, the velocity `u = sum e_i h_i`, and the
//! whole update a quadratic polynomial, so the adjoint has no divisions in it
//! and single precision loses very little.

use crate::real::Real;

/// Number of discrete velocities.
pub const Q: usize = 9;
/// Discrete velocities. Indices 1 to 4 are the axes, 5 to 8 the diagonals.
pub const E: [[i32; 2]; Q] =
    [[0, 0], [1, 0], [0, 1], [-1, 0], [0, -1], [1, 1], [-1, 1], [-1, -1], [1, -1]];
/// Index of the opposite direction.
pub const OPP: [usize; Q] = [0, 3, 4, 1, 2, 7, 8, 5, 6];
/// Quadrature weights.
pub const W: [f64; Q] = [
    4.0 / 9.0,
    1.0 / 9.0,
    1.0 / 9.0,
    1.0 / 9.0,
    1.0 / 9.0,
    1.0 / 36.0,
    1.0 / 36.0,
    1.0 / 36.0,
    1.0 / 36.0,
];

/// `e_i . v` for direction `i`.
#[inline]
#[must_use]
pub fn edot(i: usize, v: [f64; 2]) -> f64 {
    f64::from(E[i][0]) * v[0] + f64::from(E[i][1]) * v[1]
}

/// Relaxation rates of the two-relaxation-time collision.
#[derive(Clone, Copy, Debug)]
pub struct Rates {
    /// Rate of the symmetric part. It sets the viscosity.
    pub plus: f64,
    /// Rate of the antisymmetric part. It sets where the wall sits.
    pub minus: f64,
    /// 1 for Navier-Stokes, 0 to drop inertia and solve Stokes flow.
    pub inertia: f64,
}

/// The product `(1/w+ - 1/2)(1/w- - 1/2)`. At 3/16 a straight halfway wall is
/// exact for Poiseuille flow, whatever the viscosity.
pub const MAGIC: f64 = 3.0 / 16.0;

impl Rates {
    /// Rates for a kinematic viscosity in lattice units.
    #[must_use]
    pub fn from_viscosity(nu: f64, stokes: bool) -> Self {
        let tau = 3.0 * nu; // tau+ - 1/2
        Self {
            plus: 1.0 / (tau + 0.5),
            minus: 1.0 / (MAGIC / tau + 0.5),
            inertia: if stokes { 0.0 } else { 1.0 },
        }
    }
}

/// `Rates` with every constant the kernels need, already in the working type.
#[derive(Clone, Copy)]
pub(crate) struct Coef<T> {
    pub wp: T,
    pub wm: T,
    pub nl: T,
    w0: T,
    ws: T,
    wd: T,
    half: T,
    three: T,
    k45: T,
    k15: T,
    k9: T,
    k3: T,
    two: T,
}

impl<T: Real> Coef<T> {
    pub fn new(r: Rates) -> Self {
        Self {
            wp: T::of(r.plus),
            wm: T::of(r.minus),
            nl: T::of(r.inertia),
            w0: T::of(W[0]),
            ws: T::of(W[1]),
            wd: T::of(W[5]),
            half: T::of(0.5),
            three: T::of(3.0),
            k45: T::of(4.5 * r.inertia),
            k15: T::of(1.5 * r.inertia),
            k9: T::of(9.0 * r.inertia),
            k3: T::of(3.0 * r.inertia),
            two: T::of(2.0),
        }
    }
}

/// Density deviation and velocity of one cell.
#[inline(always)]
pub(crate) fn moments<T: Real>(h: &[T; Q]) -> (T, T, T) {
    let rho = h[0] + h[1] + h[2] + h[3] + h[4] + h[5] + h[6] + h[7] + h[8];
    let ux = h[1] - h[3] + h[5] - h[6] - h[7] + h[8];
    let uy = h[2] - h[4] + h[5] + h[6] - h[7] - h[8];
    (rho, ux, uy)
}

/// Two-relaxation-time collision of one cell.
#[inline(always)]
pub(crate) fn collide<T: Real>(h: &[T; Q], c: &Coef<T>) -> [T; Q] {
    let (rho, ux, uy) = moments(h);
    let base = rho - c.k15 * (ux * ux + uy * uy);
    let pair = |a: T, b: T, w: T, eu: T| {
        let p = c.half * (a + b);
        let m = c.half * (a - b);
        let p = p - c.wp * (p - w * (base + c.k45 * eu * eu));
        let m = m - c.wm * (m - c.three * w * eu);
        (p + m, p - m)
    };
    let o0 = h[0] - c.wp * (h[0] - c.w0 * base);
    let (o1, o3) = pair(h[1], h[3], c.ws, ux);
    let (o2, o4) = pair(h[2], h[4], c.ws, uy);
    let (o5, o7) = pair(h[5], h[7], c.wd, ux + uy);
    let (o6, o8) = pair(h[6], h[8], c.wd, uy - ux);
    [o0, o1, o2, o3, o4, o5, o6, o7, o8]
}

/// Transpose of the Jacobian of [`collide`], taken at velocity `(ux, uy)`.
#[inline(always)]
pub(crate) fn collide_adjoint<T: Real>(v: &[T; Q], ux: T, uy: T, c: &Coef<T>) -> [T; Q] {
    let split = |a: T, b: T| (c.half * (a + b), c.half * (a - b));
    let (p1, m1) = split(v[1], v[3]);
    let (p2, m2) = split(v[2], v[4]);
    let (p5, m5) = split(v[5], v[7]);
    let (p6, m6) = split(v[6], v[8]);
    let (ws2, wd2) = (c.two * c.ws, c.two * c.wd);
    // Weighted sums of v against 1, against e, and against 9 (e.u) e.
    let s = c.w0 * v[0] + ws2 * (p1 + p2) + wd2 * (p5 + p6);
    let fx = ws2 * m1 + wd2 * (m5 - m6);
    let fy = ws2 * m2 + wd2 * (m5 + m6);
    let (e5, e6) = (ux + uy, uy - ux);
    let qx = ws2 * p1 * ux + wd2 * (p5 * e5 - p6 * e6);
    let qy = ws2 * p2 * uy + wd2 * (p5 * e5 + p6 * e6);
    let r = c.wp * s;
    let mx = c.wp * (c.k9 * qx - c.k3 * ux * s) + c.wm * c.three * fx;
    let my = c.wp * (c.k9 * qy - c.k3 * uy * s) + c.wm * c.three * fy;
    let join = |p: T, m: T, me: T| {
        let p = p - c.wp * p + r;
        let m = m - c.wm * m + me;
        (p + m, p - m)
    };
    let o0 = v[0] - c.wp * v[0] + r;
    let (o1, o3) = join(p1, m1, mx);
    let (o2, o4) = join(p2, m2, my);
    let (o5, o7) = join(p5, m5, mx + my);
    let (o6, o8) = join(p6, m6, my - mx);
    [o0, o1, o2, o3, o4, o5, o6, o7, o8]
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample(seed: u64) -> [f64; Q] {
        let mut s = seed;
        std::array::from_fn(|_| {
            s = s.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            ((s >> 33) as f64 / (1u64 << 31) as f64 - 0.5) * 0.1
        })
    }

    #[test]
    fn collision_conserves_mass_and_momentum() {
        let c = Coef::new(Rates::from_viscosity(0.05, false));
        let h = sample(1);
        let (a, b) = (moments(&h), moments(&collide(&h, &c)));
        assert!((a.0 - b.0).abs() < 1e-15 && (a.1 - b.1).abs() < 1e-15 && (a.2 - b.2).abs() < 1e-15);
    }

    #[test]
    fn adjoint_collision_is_the_transpose_of_the_jacobian() {
        // The update is quadratic, so a central difference is exact up to rounding.
        let c = Coef::new(Rates::from_viscosity(0.03, false));
        let (h, dh, v) = (sample(2), sample(3), sample(4));
        let at = |s: f64| collide(&std::array::from_fn(|i| h[i] + s * dh[i]), &c);
        let (hi, lo) = (at(1.0), at(-1.0));
        let lhs: f64 = (0..Q).map(|i| v[i] * 0.5 * (hi[i] - lo[i])).sum();
        let (_, ux, uy) = moments(&h);
        let t = collide_adjoint(&v, ux, uy, &c);
        let rhs: f64 = (0..Q).map(|i| t[i] * dh[i]).sum();
        assert!((lhs - rhs).abs() < 1e-16, "{lhs} vs {rhs}");
    }
}
