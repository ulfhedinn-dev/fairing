//! Anderson acceleration of the fixed-point iterations.
//!
//! Both the flow and its adjoint are found by repeating a map until nothing
//! changes. The slowest modes decay slowly, so plain repetition wastes most of
//! its work. Anderson's method takes the last few iterates and combines them so
//! that the predicted change is as small as possible in the least-squares sense.
//! For the linear adjoint it is equivalent to GMRES.
//!
//! It looks for the fixed point rather than following the flow in time, so it can
//! also land on a steady flow that is unstable, such as the still wake behind a
//! cylinder at a Reynolds number where the real one swings.

use crate::linalg::Cholesky;
use crate::real::Real;

/// History of a fixed-point iteration `x <- g(x)`.
pub struct Anderson<T> {
    depth: usize,
    /// Differences of successive changes, `f = g(x) - x`.
    df: Vec<Vec<T>>,
    /// Differences of successive images, `g(x)`.
    dg: Vec<Vec<T>>,
    last: Option<(Vec<T>, Vec<T>)>,
    /// Gram matrix of `df`, kept up to date to avoid recomputing it.
    gram: Vec<Vec<f64>>,
    norm: f64,
}

fn dot<T: Real>(a: &[T], b: &[T]) -> f64 {
    // Lanes let the compiler vectorise. Accumulating per block limits rounding.
    let mut total = 0.0;
    for (a, b) in a.chunks(4096).zip(b.chunks(4096)) {
        let mut lane = [T::ZERO; 16];
        for (a, b) in a.as_chunks::<16>().0.iter().zip(b.as_chunks::<16>().0) {
            for k in 0..16 {
                lane[k] += a[k] * b[k];
            }
        }
        let tail = a.len() / 16 * 16;
        total += lane.iter().map(|v| v.f64()).sum::<f64>();
        total += a[tail..].iter().zip(&b[tail..]).map(|(a, b)| (*a * *b).f64()).sum::<f64>();
    }
    total
}

impl<T: Real> Anderson<T> {
    /// Keeps up to `depth` past differences.
    #[must_use]
    pub fn new(depth: usize) -> Self {
        Self {
            depth,
            df: Vec::new(),
            dg: Vec::new(),
            last: None,
            gram: Vec::new(),
            norm: f64::INFINITY,
        }
    }

    /// Forgets the history. Call it when the map changes.
    pub fn reset(&mut self) {
        self.df.clear();
        self.dg.clear();
        self.gram.clear();
        self.last = None;
        self.norm = f64::INFINITY;
    }

    /// Given `x` and `gx = g(x)`, overwrites `gx` with a better next iterate.
    /// Returns the size of the change `g(x) - x`, root mean square.
    pub fn improve(&mut self, x: &[T], gx: &mut [T]) -> f64 {
        let f: Vec<T> = gx.iter().zip(x).map(|(g, x)| *g - *x).collect();
        let norm = (dot(&f, &f) / f.len() as f64).sqrt();
        if norm > 4.0 * self.norm {
            // The history no longer describes the map. Fall back to a plain step.
            self.reset();
        }
        self.norm = norm;
        if let Some((f0, g0)) = self.last.take() {
            if self.df.len() == self.depth {
                self.df.remove(0);
                self.dg.remove(0);
                self.gram.remove(0);
                self.gram.iter_mut().for_each(|r| {
                    r.remove(0);
                });
            }
            let mut df = f0;
            df.iter_mut().zip(&f).for_each(|(a, b)| *a = *b - *a);
            let mut dg = g0;
            dg.iter_mut().zip(gx.iter()).for_each(|(a, b)| *a = *b - *a);
            let mut row: Vec<f64> = self.df.iter().map(|d| dot(d, &df)).collect();
            self.gram.iter_mut().zip(&row).for_each(|(r, v)| r.push(*v));
            row.push(dot(&df, &df));
            self.gram.push(row);
            self.df.push(df);
            self.dg.push(dg);
        }
        self.last = Some((f.clone(), gx.to_vec()));

        while !self.df.is_empty() {
            let mut a = self.gram.clone();
            let scale: f64 = (0..a.len()).map(|k| a[k][k]).sum();
            (0..a.len()).for_each(|k| a[k][k] += 1e-10 * scale + f64::MIN_POSITIVE);
            let mut w: Vec<f64> = self.df.iter().map(|d| dot(d, &f)).collect();
            if let Some(c) = Cholesky::new(a) {
                c.solve(&mut w);
                for (d, w) in self.dg.iter().zip(w) {
                    let w = T::of(w);
                    gx.iter_mut().zip(d).for_each(|(g, d)| *g -= w * *d);
                }
                break;
            }
            self.df.remove(0);
            self.dg.remove(0);
            self.gram.remove(0);
            self.gram.iter_mut().for_each(|r| {
                r.remove(0);
            });
        }
        norm
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn solves_a_slow_linear_map_in_few_steps() {
        // x <- A x + 1 with eigenvalues up to 0.999: plain iteration needs
        // about 20,000 steps to reach 1e-9.
        let eig: Vec<f64> = (0..40).map(|k| 0.999 * (f64::from(k) / 39.0).powf(0.2)).collect();
        let mut x = vec![0.0f64; 40];
        let mut acc = Anderson::new(10);
        let mut n = 0;
        loop {
            let mut gx: Vec<f64> = x.iter().zip(&eig).map(|(x, e)| e * x + 1.0).collect();
            let r = acc.improve(&x, &mut gx);
            x = gx;
            n += 1;
            if r < 1e-10 {
                break;
            }
            assert!(n < 400, "did not converge, change {r}");
        }
        for (x, e) in x.iter().zip(&eig) {
            assert!((x - 1.0 / (1.0 - e)).abs() < 1e-6);
        }
    }
}
