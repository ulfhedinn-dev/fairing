//! Closed polygons: the shapes being optimised.

/// A point or vector in lattice units. Cell centres are at integer coordinates.
pub type P2 = [f64; 2];

/// A closed polygon with counter-clockwise vertices.
#[derive(Clone, Debug, PartialEq)]
pub struct Shape {
    /// Vertices in order. The last connects back to the first.
    pub pts: Vec<P2>,
}

fn sub(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}
fn cross(a: P2, b: P2) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}
fn len(a: P2) -> f64 {
    a[0].hypot(a[1])
}

impl Shape {
    /// Builds a shape, reversing the points if they run clockwise.
    ///
    /// # Panics
    /// If there are fewer than three points.
    #[must_use]
    pub fn new(mut pts: Vec<P2>) -> Self {
        assert!(pts.len() >= 3, "a shape needs at least three points");
        let s = Self { pts: pts.clone() };
        if s.area() < 0.0 {
            pts.reverse();
        }
        Self { pts }
    }

    /// An ellipse with semi-axes `a` (along the flow) and `b`.
    #[must_use]
    pub fn ellipse(c: P2, a: f64, b: f64, n: usize) -> Self {
        let pts = (0..n)
            .map(|k| {
                let t = std::f64::consts::TAU * k as f64 / n as f64;
                [c[0] + a * t.cos(), c[1] + b * t.sin()]
            })
            .collect();
        Self { pts }
    }

    /// A circle whose inscribed polygon is scaled so its area is exactly `pi r^2`.
    #[must_use]
    pub fn circle(c: P2, r: f64, n: usize) -> Self {
        let s = Self::ellipse(c, r, r, n);
        let k = (std::f64::consts::PI * r * r / s.area()).sqrt();
        s.scaled(k)
    }

    /// Number of vertices.
    #[must_use]
    pub fn len(&self) -> usize {
        self.pts.len()
    }

    /// Never true: a shape always has vertices.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.pts.is_empty()
    }

    /// Edges as pairs of end points.
    pub fn edges(&self) -> impl Iterator<Item = (P2, P2)> + '_ {
        let n = self.len();
        (0..n).map(move |k| (self.pts[k], self.pts[(k + 1) % n]))
    }

    /// Signed area, positive for counter-clockwise shapes.
    #[must_use]
    pub fn area(&self) -> f64 {
        let o = self.pts[0];
        self.edges().map(|(a, b)| 0.5 * cross(sub(a, o), sub(b, o))).sum()
    }

    /// Diameter of the circle with the same area.
    #[must_use]
    pub fn equivalent_diameter(&self) -> f64 {
        2.0 * (self.area().abs() / std::f64::consts::PI).sqrt()
    }

    /// First moments of area, `(integral of x, integral of y)`, about `o`.
    fn moments(&self, o: P2) -> P2 {
        let mut m = [0.0; 2];
        for (a, b) in self.edges() {
            let (a, b) = (sub(a, o), sub(b, o));
            let c = cross(a, b) / 6.0;
            m[0] += (a[0] + b[0]) * c;
            m[1] += (a[1] + b[1]) * c;
        }
        m
    }

    /// Centre of area.
    #[must_use]
    pub fn centroid(&self) -> P2 {
        let (o, a) = (self.pts[0], self.area());
        let m = self.moments(o);
        [o[0] + m[0] / a, o[1] + m[1] / a]
    }

    /// Perimeter.
    #[must_use]
    pub fn perimeter(&self) -> f64 {
        self.edges().map(|(a, b)| len(sub(b, a))).sum()
    }

    /// Lower and upper corners of the bounding box.
    #[must_use]
    pub fn bounds(&self) -> (P2, P2) {
        let mut lo = [f64::INFINITY; 2];
        let mut hi = [f64::NEG_INFINITY; 2];
        for p in &self.pts {
            for d in 0..2 {
                lo[d] = lo[d].min(p[d]);
                hi[d] = hi[d].max(p[d]);
            }
        }
        (lo, hi)
    }

    /// The shape scaled about its centroid.
    #[must_use]
    pub fn scaled(&self, k: f64) -> Self {
        let c = self.centroid();
        let f = |p: &P2| [c[0] + k * (p[0] - c[0]), c[1] + k * (p[1] - c[1])];
        Self { pts: self.pts.iter().map(f).collect() }
    }

    /// The shape moved by `d`.
    #[must_use]
    pub fn moved(&self, d: P2) -> Self {
        Self { pts: self.pts.iter().map(|p| [p[0] + d[0], p[1] + d[1]]).collect() }
    }

    /// The shape rotated about its centroid by `angle` radians.
    #[must_use]
    pub fn rotated(&self, angle: f64) -> Self {
        let (c, (s, k)) = (self.centroid(), angle.sin_cos());
        let f = |p: &P2| {
            let d = sub(*p, c);
            [c[0] + k * d[0] - s * d[1], c[1] + s * d[0] + k * d[1]]
        };
        Self { pts: self.pts.iter().map(f).collect() }
    }

    /// `n` points at equal arc length along the outline, starting at vertex 0.
    #[must_use]
    pub fn resampled(&self, n: usize) -> Self {
        let step = self.perimeter() / n as f64;
        let mut pts = Vec::with_capacity(n);
        let (mut walked, mut next) = (0.0, 0.0);
        for (a, b) in self.edges() {
            let l = len(sub(b, a));
            while pts.len() < n && next <= walked + l {
                let t = if l > 0.0 { (next - walked) / l } else { 0.0 };
                pts.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
                next += step;
            }
            walked += l;
        }
        while pts.len() < n {
            pts.push(self.pts[0]);
        }
        Self { pts }
    }

    /// The shape with its part above height `y` reflected onto the part below,
    /// as `n` vertices (`n` even). Vertex `k` mirrors vertex `n - k`, and
    /// vertices 0 and `n / 2` are on the line. Returns `None` if the shape does
    /// not cross the line.
    #[must_use]
    pub fn mirrored(&self, y: f64, n: usize) -> Option<Self> {
        let count = self.len();
        // Where the outline rises through the line, furthest downstream.
        let mut start: Option<(usize, P2)> = None;
        for (k, (a, b)) in self.edges().enumerate() {
            if a[1] <= y && b[1] > y {
                let t = (y - a[1]) / (b[1] - a[1]);
                let x = a[0] + t * (b[0] - a[0]);
                if start.is_none_or(|(_, p)| x > p[0]) {
                    start = Some((k, [x, y]));
                }
            }
        }
        let (k0, p0) = start?;
        let mut path = vec![p0];
        for j in 1..=count {
            let (a, b) = (self.pts[(k0 + j) % count], self.pts[(k0 + j + 1) % count]);
            path.push(a);
            if b[1] <= y {
                let t = (y - a[1]) / (b[1] - a[1]);
                path.push([a[0] + t * (b[0] - a[0]), y]);
                break;
            }
        }
        // Walk the half outline in equal steps, then reflect it.
        let lens: Vec<f64> = path.windows(2).map(|w| len(sub(w[1], w[0]))).collect();
        let step = lens.iter().sum::<f64>() / (n / 2) as f64;
        let (mut seg, mut before) = (0, 0.0);
        let mut upper = Vec::with_capacity(n);
        for j in 0..n / 2 {
            let s = j as f64 * step;
            while seg + 1 < lens.len() && s > before + lens[seg] {
                before += lens[seg];
                seg += 1;
            }
            let t = if lens[seg] > 0.0 { (s - before) / lens[seg] } else { 0.0 };
            let (a, b) = (path[seg], path[seg + 1]);
            upper.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
        }
        upper.push(*path.last()?);
        let lower: Vec<P2> =
            upper[1..n / 2].iter().rev().map(|p| [p[0], 2.0 * y - p[1]]).collect();
        upper.extend(lower);
        Some(Self { pts: upper })
    }

    /// Removes rounding asymmetry from a shape made by [`Shape::mirrored`].
    pub fn symmetrise(&mut self, y: f64) {
        let n = self.len();
        for k in 0..=n / 2 {
            let j = (n - k) % n;
            let (a, b) = (self.pts[k], self.pts[j]);
            let (x, h) = (0.5 * (a[0] + b[0]), 0.5 * (a[1] - b[1]));
            self.pts[k] = [x, y + h];
            self.pts[j] = [x, y - h];
        }
    }

    /// Ratio of the longest edge to the shortest.
    #[must_use]
    pub fn edge_ratio(&self) -> f64 {
        let (mut lo, mut hi) = (f64::INFINITY, 0.0f64);
        for (a, b) in self.edges() {
            let l = len(sub(b, a));
            lo = lo.min(l);
            hi = hi.max(l);
        }
        hi / lo.max(1e-12)
    }

    /// Outward vertex normals. Each has the length of the boundary the vertex
    /// stands for, so `sum normal_k . v_k` is the rate of change of area when
    /// vertex `k` moves with velocity `v_k`, exactly.
    #[must_use]
    pub fn area_normals(&self) -> Vec<P2> {
        let n = self.len();
        (0..n)
            .map(|k| {
                let d = sub(self.pts[(k + 1) % n], self.pts[(k + n - 1) % n]);
                [0.5 * d[1], -0.5 * d[0]]
            })
            .collect()
    }

    /// Whether `p` is inside, by the even-odd rule.
    #[must_use]
    pub fn contains(&self, p: P2) -> bool {
        self.edges().fold(false, |inside, (a, b)| {
            let hit = (a[1] <= p[1]) != (b[1] <= p[1])
                && p[0] < a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]);
            inside != hit
        })
    }

    /// Closest point on the outline to `p`, and its distance.
    #[must_use]
    pub fn closest(&self, p: P2) -> (P2, f64) {
        let mut best = (self.pts[0], f64::INFINITY);
        for (a, b) in self.edges() {
            let d = sub(b, a);
            let l2 = d[0] * d[0] + d[1] * d[1];
            let q = sub(p, a);
            let t = if l2 > 0.0 { ((q[0] * d[0] + q[1] * d[1]) / l2).clamp(0.0, 1.0) } else { 0.0 };
            let c = [a[0] + t * d[0], a[1] + t * d[1]];
            let r = len(sub(p, c));
            if r < best.1 {
                best = (c, r);
            }
        }
        best
    }

    /// Whether any two non-adjacent edges cross.
    #[must_use]
    pub fn self_intersects(&self) -> bool {
        let e: Vec<_> = self.edges().collect();
        let n = e.len();
        let side = |a: P2, b: P2, c: P2| cross(sub(b, a), sub(c, a));
        for i in 0..n {
            let (a, b) = e[i];
            for (j, &(c, d)) in e.iter().enumerate().skip(i + 2) {
                if i == 0 && j == n - 1 {
                    continue;
                }
                // Rounding makes the sign test unreliable for edges in line with
                // each other, so rule out disjoint boxes first.
                let apart = |k: usize| {
                    a[k].max(b[k]) < c[k].min(d[k]) || c[k].max(d[k]) < a[k].min(b[k])
                };
                if apart(0) || apart(1) {
                    continue;
                }
                if side(a, b, c) * side(a, b, d) < 0.0 && side(c, d, a) * side(c, d, b) < 0.0 {
                    return true;
                }
            }
        }
        false
    }

    /// The convex hull.
    #[must_use]
    pub fn hull(&self) -> Self {
        let mut p = self.pts.clone();
        p.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
        let half = |it: &mut dyn Iterator<Item = &P2>| {
            let mut h: Vec<P2> = Vec::new();
            for &q in it {
                while h.len() >= 2 && cross(sub(h[h.len() - 1], h[h.len() - 2]), sub(q, h[h.len() - 1])) <= 0.0 {
                    h.pop();
                }
                h.push(q);
            }
            h.pop();
            h
        };
        let mut lower = half(&mut p.iter());
        lower.extend(half(&mut p.iter().rev()));
        Self { pts: lower }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn circle_has_its_area_and_centre() {
        let s = Shape::circle([3.0, -2.0], 5.0, 64);
        assert!((s.area() - std::f64::consts::PI * 25.0).abs() < 1e-10);
        let c = s.centroid();
        assert!((c[0] - 3.0).abs() < 1e-12 && (c[1] + 2.0).abs() < 1e-12);
        assert!((s.equivalent_diameter() - 10.0).abs() < 1e-10);
    }

    #[test]
    fn area_normals_are_the_area_gradient() {
        let s = Shape::new(vec![[0.0, 0.0], [4.0, 0.5], [5.0, 3.0], [1.0, 4.0]]);
        for (k, g) in s.area_normals().iter().enumerate() {
            for d in 0..2 {
                let mut hi = s.clone();
                let mut lo = s.clone();
                hi.pts[k][d] += 0.5;
                lo.pts[k][d] -= 0.5;
                assert!((hi.area() - lo.area() - g[d]).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn resampling_keeps_the_outline() {
        let s = Shape::ellipse([0.0, 0.0], 8.0, 3.0, 400);
        let r = s.resampled(100);
        assert_eq!(r.len(), 100);
        assert!(r.edge_ratio() < 1.01);
        assert!((r.area() - s.area()).abs() / s.area() < 3e-3);
    }

    #[test]
    fn mirroring_makes_a_symmetric_outline() {
        let s = Shape::ellipse([10.0, 5.3], 6.0, 3.0, 200).rotated(0.3);
        let mut m = s.mirrored(5.0, 120).unwrap();
        assert_eq!(m.len(), 120);
        assert!(m.area() > 0.0 && m.edge_ratio() < 1.2);
        for k in 0..120 {
            let (a, b) = (m.pts[k], m.pts[(120 - k) % 120]);
            assert!((a[0] - b[0]).abs() < 1e-12 && (a[1] + b[1] - 10.0).abs() < 1e-12);
        }
        let before = m.clone();
        m.symmetrise(5.0);
        assert!(m.pts.iter().zip(&before.pts).all(|(a, b)| len(sub(*a, *b)) < 1e-12));
        assert!(s.mirrored(20.0, 120).is_none());
    }

    #[test]
    fn detects_a_figure_of_eight() {
        let good = Shape::circle([0.0, 0.0], 3.0, 40);
        assert!(!good.self_intersects());
        let square = Shape::new(vec![[0.1, 0.1], [9.4, 0.1], [9.4, 9.4], [0.1, 9.4]]);
        assert!(!square.resampled(200).moved([0.3, 0.7]).self_intersects());
        let bad = Shape { pts: vec![[0.0, 0.0], [4.0, 4.0], [4.0, 0.0], [0.0, 4.0]] };
        assert!(bad.self_intersects());
    }

    #[test]
    fn containment_and_distance() {
        let s = Shape::new(vec![[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]]);
        assert!(s.contains([1.0, 1.0]) && !s.contains([5.0, 1.0]));
        assert!((s.closest([6.0, 2.0]).1 - 2.0).abs() < 1e-12);
        let mut notched = s.pts.clone();
        notched.insert(1, [2.0, 1.0]);
        assert_eq!(Shape::new(notched).hull().len(), 4);
    }
}
