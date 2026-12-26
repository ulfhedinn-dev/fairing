//! The little dense linear algebra the crate needs.

/// Cholesky factor of a symmetric positive definite matrix.
pub(crate) struct Cholesky(Vec<Vec<f64>>);

impl Cholesky {
    /// Factors `a`, reading only its lower triangle. Returns `None` if `a` is
    /// not numerically positive definite.
    pub fn new(mut a: Vec<Vec<f64>>) -> Option<Self> {
        for i in 0..a.len() {
            let (above, rest) = a.split_at_mut(i);
            let row = &mut rest[0];
            for (j, other) in above.iter().enumerate() {
                let s: f64 = row[..j].iter().zip(&other[..j]).map(|(x, y)| x * y).sum();
                row[j] = (row[j] - s) / other[j];
            }
            let d = row[i] - row[..i].iter().map(|x| x * x).sum::<f64>();
            if d.is_nan() || d <= 0.0 {
                return None;
            }
            row[i] = d.sqrt();
        }
        Some(Self(a))
    }

    /// Overwrites `b` with the solution of `a x = b`.
    pub fn solve(&self, b: &mut [f64]) {
        let l = &self.0;
        for i in 0..b.len() {
            let s: f64 = l[i][..i].iter().zip(&b[..i]).map(|(x, y)| x * y).sum();
            b[i] = (b[i] - s) / l[i][i];
        }
        for i in (0..b.len()).rev() {
            b[i] /= l[i][i];
            let x = b[i];
            b[..i].iter_mut().zip(&l[i][..i]).for_each(|(b, l)| *b -= l * x);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn solves() {
        let a = vec![vec![4.0, 2.0, 1.0], vec![2.0, 3.0, 0.5], vec![1.0, 0.5, 2.0]];
        let mut b = vec![9.0, 9.5, 8.0];
        Cholesky::new(a.clone()).unwrap().solve(&mut b);
        for (r, want) in a.iter().zip([9.0, 9.5, 8.0]) {
            let got: f64 = r.iter().zip(&b).map(|(a, x)| a * x).sum();
            assert!((got - want).abs() < 1e-14);
        }
        assert!(Cholesky::new(vec![vec![-1.0]]).is_none());
    }
}
