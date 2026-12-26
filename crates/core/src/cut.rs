//! Where a shape cuts the lattice, and how those cuts move with the shape.
//!
//! Every link between neighbouring cells that crosses the outline is recorded
//! with the exact distance `q` from the fluid cell to the wall. `q` is a smooth
//! function of the two vertices of the edge it crosses, which is what makes an
//! exact shape gradient possible.

use crate::lattice::{E, OPP};
use crate::shape::{P2, Shape};

/// Size of the lattice, in cells.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Grid {
    /// Cells along the flow.
    pub nx: usize,
    /// Cells across the flow.
    pub ny: usize,
}

impl Grid {
    /// Row length in storage, with one ghost cell at each end.
    #[must_use]
    pub fn stride(&self) -> usize {
        self.nx + 2
    }
    /// Cells in storage, ghosts included.
    #[must_use]
    pub fn cells(&self) -> usize {
        (self.nx + 2) * (self.ny + 2)
    }
    /// Storage index of cell `(x, y)`.
    #[must_use]
    pub fn at(&self, x: usize, y: usize) -> usize {
        (y + 1) * self.stride() + x + 1
    }
    /// Change of storage index along direction `i`.
    #[must_use]
    pub fn hop(&self, i: usize) -> isize {
        E[i][1] as isize * self.stride() as isize + E[i][0] as isize
    }
    /// Storage index of the neighbour of `cell` along direction `i`.
    #[must_use]
    pub fn step(&self, cell: usize, i: usize) -> usize {
        cell.wrapping_add_signed(self.hop(i))
    }
}

/// A link from a fluid cell to the wall.
#[derive(Clone, Copy, Debug)]
pub struct Cut {
    /// Storage index of the fluid cell.
    pub cell: usize,
    /// Direction from the cell towards the wall.
    pub dir: usize,
    /// Distance to the wall as a fraction of the link, in `[0, 1]`.
    pub q: f64,
    /// Whether the cell behind can be used for interpolation.
    pub behind: bool,
    /// Edge of the shape that was crossed.
    pub edge: usize,
    /// Derivative of `q` with respect to the start of that edge.
    pub da: P2,
    /// Derivative of `q` with respect to the end of that edge.
    pub db: P2,
}

/// A shape placed on a lattice.
#[derive(Clone, Debug, Default)]
pub struct CutShape {
    /// All links from fluid to wall.
    pub cuts: Vec<Cut>,
    /// Storage indices of the cells inside the shape.
    pub solid: Vec<usize>,
}

/// Why a shape cannot be placed on the lattice.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CutError {
    /// The shape reaches within three cells of the edge of the domain.
    TooClose,
    /// No lattice cell is inside the shape.
    TooSmall,
    /// The outline passes exactly through a cell in a way that cannot be resolved.
    Degenerate,
}

impl std::fmt::Display for CutError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::TooClose => "the shape is too close to the edge of the domain",
            Self::TooSmall => "the shape is too small for the lattice",
            Self::Degenerate => "the outline touches a lattice cell exactly",
        })
    }
}

impl std::error::Error for CutError {}

/// Link families: direction, the level-set normal of its lines, and the
/// coordinate that runs along it.
const FAMILIES: [(usize, P2, usize); 4] =
    [(1, [0.0, 1.0], 0), (2, [1.0, 0.0], 1), (5, [1.0, -1.0], 0), (8, [1.0, 1.0], 0)];

impl CutShape {
    /// Finds every link the outline crosses.
    ///
    /// # Errors
    /// If the shape does not fit the lattice.
    pub fn new(grid: Grid, shape: &Shape) -> Result<Self, CutError> {
        let (lo, hi) = shape.bounds();
        if !(lo[0] > 2.0
            && lo[1] > 2.0
            && hi[0] < grid.nx as f64 - 3.0
            && hi[1] < grid.ny as f64 - 3.0)
        {
            return Err(CutError::TooClose);
        }
        // A vertex exactly on a cell centre is ambiguous. Nudge and try again.
        for attempt in 0..4 {
            let k = f64::from(attempt);
            let nudged = shape.moved([1.37e-9 * k, -0.89e-9 * k]);
            match Self::try_new(grid, &nudged) {
                Err(CutError::Degenerate) => {}
                other => return other,
            }
        }
        Err(CutError::Degenerate)
    }

    fn try_new(grid: Grid, shape: &Shape) -> Result<Self, CutError> {
        let mut cuts: Vec<Cut> = Vec::new();
        let mut row_hits: Vec<Vec<f64>> = vec![Vec::new(); grid.ny];
        let n = shape.len();
        for (edge, (a, b)) in shape.edges().enumerate() {
            for &(dir, nrm, along) in &FAMILIES {
                let phi = |p: P2| nrm[0] * p[0] + nrm[1] * p[1];
                let (fa, fb) = (phi(a), phi(b));
                if fa == fb {
                    continue;
                }
                let slope = (b[along] - a[along]) / (fb - fa);
                let mut m = [-slope * nrm[0], -slope * nrm[1]];
                m[along] += 1.0;
                // Lines k with min < = k < max, so a shared vertex counts once.
                let first = fa.min(fb).ceil() as i64;
                let last = fa.max(fb).ceil() as i64;
                for k in first..last {
                    let s = (k as f64 - fa) / (fb - fa);
                    let pos = a[along] + s * (b[along] - a[along]);
                    let base = pos.floor();
                    let t = pos - base;
                    let c0 = base as usize;
                    let (x, y) = match dir {
                        1 => (c0, k as usize),
                        2 => (k as usize, c0),
                        5 => (c0, (c0 as i64 - k) as usize),
                        _ => (c0, (k - c0 as i64) as usize),
                    };
                    if dir == 1 {
                        row_hits[y].push(pos);
                    }
                    let cell = grid.at(x, y);
                    let cut = |cell, dir, q, sign: f64| Cut {
                        cell,
                        dir,
                        q,
                        behind: true,
                        edge,
                        da: [sign * (1.0 - s) * m[0], sign * (1.0 - s) * m[1]],
                        db: [sign * s * m[0], sign * s * m[1]],
                    };
                    cuts.push(cut(cell, dir, t, 1.0));
                    cuts.push(cut(grid.step(cell, dir), OPP[dir], 1.0 - t, -1.0));
                }
            }
        }
        debug_assert!(cuts.iter().all(|c| c.edge < n));

        let mut is_solid = vec![false; grid.cells()];
        let mut solid = Vec::new();
        for (y, hits) in row_hits.iter_mut().enumerate() {
            hits.sort_by(f64::total_cmp);
            for span in hits.as_chunks::<2>().0 {
                let first = span[0].floor() as usize + 1;
                let last = span[1].floor() as usize;
                for x in first..=last {
                    is_solid[grid.at(x, y)] = true;
                    solid.push(grid.at(x, y));
                }
            }
        }
        if solid.is_empty() {
            return Err(CutError::TooSmall);
        }

        // Keep fluid cells only, and the nearest wall where a link is cut twice.
        cuts.retain(|c| !is_solid[c.cell]);
        cuts.sort_by(|a, b| (a.cell, a.dir).cmp(&(b.cell, b.dir)).then(a.q.total_cmp(&b.q)));
        cuts.dedup_by_key(|c| (c.cell, c.dir));

        let mut is_cut = vec![0u16; grid.cells()];
        for c in &cuts {
            is_cut[c.cell] |= 1 << c.dir;
        }
        for &s in &solid {
            for i in 1..9 {
                let f = grid.step(s, i);
                if !is_solid[f] && is_cut[f] & (1 << OPP[i]) == 0 {
                    return Err(CutError::Degenerate);
                }
            }
        }
        for c in &mut cuts {
            let back = OPP[c.dir];
            c.behind = !is_solid[grid.step(c.cell, back)] && is_cut[c.cell] & (1 << back) == 0;
        }
        Ok(Self { cuts, solid })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const G: Grid = Grid { nx: 40, ny: 30 };

    #[test]
    fn cut_points_lie_on_the_outline() {
        let s = Shape::ellipse([19.3, 14.7], 9.1, 5.2, 90);
        let c = CutShape::new(G, &s).unwrap();
        for k in &c.cuts {
            let x = (k.cell % G.stride()) as f64 - 1.0 + k.q * f64::from(E[k.dir][0]);
            let y = (k.cell / G.stride()) as f64 - 1.0 + k.q * f64::from(E[k.dir][1]);
            assert!(s.closest([x, y]).1 < 1e-10);
        }
        assert!((c.solid.len() as f64 - s.area()).abs() < 8.0);
    }

    #[test]
    fn cut_derivatives_match_differences() {
        let s = Shape::ellipse([19.3, 14.7], 9.1, 5.2, 40);
        let base = CutShape::new(G, &s).unwrap();
        let h = 1e-6;
        for v in [0usize, 7, 21, 33] {
            for d in 0..2 {
                let mut moved = s.clone();
                moved.pts[v][d] += h;
                let next = CutShape::new(G, &moved).unwrap();
                for a in &base.cuts {
                    let b = next.cuts.iter().find(|b| b.cell == a.cell && b.dir == a.dir).unwrap();
                    let mut want = 0.0;
                    if a.edge == v {
                        want += a.da[d];
                    }
                    if (a.edge + 1) % s.len() == v {
                        want += a.db[d];
                    }
                    assert!(((b.q - a.q) / h - want).abs() < 1e-4, "{a:?}");
                }
            }
        }
    }

    #[test]
    fn a_circle_through_cell_centres_is_handled() {
        // Integer radius and centre put vertices exactly on cells.
        let s = Shape::ellipse([20.0, 15.0], 6.0, 6.0, 48);
        let c = CutShape::new(G, &s).unwrap();
        assert!(c.solid.len() > 90);
    }

    #[test]
    fn a_thin_tail_still_blocks_the_flow() {
        // Thinner than a cell, between two rows: no cell is inside the tail,
        // but the links across it are cut from both sides.
        let s = Shape::new(vec![
            [10.2, 10.3],
            [14.2, 14.3],
            [30.4, 14.4],
            [30.4, 14.6],
            [14.2, 14.7],
            [10.2, 18.7],
        ]);
        let c = CutShape::new(G, &s).unwrap();
        let below = G.at(25, 14);
        assert!(c.cuts.iter().any(|k| k.cell == below && k.dir == 2));
        assert!(c.cuts.iter().any(|k| k.cell == G.at(25, 15) && k.dir == 4));
    }

    #[test]
    fn rejects_shapes_that_do_not_fit() {
        assert_eq!(
            CutShape::new(G, &Shape::circle([4.0, 14.0], 5.0, 30)).unwrap_err(),
            CutError::TooClose
        );
        assert_eq!(
            CutShape::new(G, &Shape::circle([14.5, 14.5], 0.2, 30)).unwrap_err(),
            CutError::TooSmall
        );
    }
}
