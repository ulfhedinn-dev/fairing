//! The adjoint gradient against finite differences of the solver itself.

use fairing_core::{
    Adjoint, Constraint, Flow, Grid, Phase, Session, Setup, Shape, Tolerances, Tunnel,
};

const FLOW: f64 = 1e-14;
const ADJOINT: f64 = 1e-13;
const MAX: usize = 200_000;

fn force(setup: Setup, shape: &Shape, w: [f64; 2]) -> f64 {
    let mut flow = Flow::<f64>::new(setup, shape).unwrap();
    assert!(flow.converge(FLOW, MAX));
    let f = flow.force();
    w[0] * f[0] + w[1] * f[1]
}

/// Compares single-vertex derivatives, one coordinate at a time.
fn check(setup: Setup, shape: &Shape, w: [f64; 2], tolerance: f64) {
    let mut flow = Flow::<f64>::new(setup, shape).unwrap();
    assert!(flow.converge(FLOW, MAX));
    let mut adj = Adjoint::new(&flow, w);
    assert!(adj.converge(&flow, ADJOINT, MAX));
    let g = adj.gradient(&flow);
    let size = g.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
    let h = 1e-5;
    let n = shape.len();
    for v in [0, n / 5, n / 2, 3 * n / 4] {
        for d in 0..2 {
            let mut hi = shape.clone();
            let mut lo = shape.clone();
            hi.pts[v][d] += h;
            lo.pts[v][d] -= h;
            let fd = (force(setup, &hi, w) - force(setup, &lo, w)) / (2.0 * h);
            let err = (fd - g[v][d]).abs() / size;
            assert!(err < tolerance, "vertex {v} axis {d}: {:e} against {fd:e}", g[v][d]);
        }
    }
}

fn blob() -> Shape {
    Shape::ellipse([18.3, 16.1], 6.0, 4.1, 24).rotated(0.4)
}

#[test]
fn drag_in_a_moving_tunnel() {
    let setup = Setup::at_reynolds(Grid { nx: 50, ny: 34 }, 10.0, 20.0, 0.1, Tunnel::Moving);
    check(setup, &blob(), [1.0, 0.0], 1e-7);
}

#[test]
fn lift_between_fixed_walls() {
    let setup = Setup::at_reynolds(Grid { nx: 50, ny: 34 }, 10.0, 15.0, 0.08, Tunnel::Poiseuille);
    check(setup, &blob(), [0.0, 1.0], 1e-7);
}

#[test]
fn stokes_flow() {
    let mut setup = Setup::at_reynolds(Grid { nx: 50, ny: 34 }, 10.0, 2.0, 0.05, Tunnel::Moving);
    setup.stokes = true;
    check(setup, &blob(), [1.0, 0.0], 1e-7);
}

#[test]
fn a_tail_thinner_than_a_cell() {
    // No cell is inside the tail. It exists only as links cut from both sides.
    let shape = Shape::new(vec![
        [10.2, 15.3],
        [13.2, 12.3],
        [17.2, 14.3],
        [26.4, 15.42],
        [26.4, 15.61],
        [17.2, 16.7],
        [13.2, 18.9],
    ]);
    let setup = Setup::at_reynolds(Grid { nx: 50, ny: 34 }, 8.0, 15.0, 0.1, Tunnel::Moving);
    check(setup, &shape, [1.0, 0.0], 1e-6);
}

/// The check behind the button on the page, run the same way.
#[test]
fn the_built_in_check_agrees() {
    let setup = Setup::at_reynolds(Grid { nx: 90, ny: 50 }, 12.0, 20.0, 0.1, Tunnel::Moving);
    let shape = Shape::circle([32.4, 24.8], 6.0, 120);
    let mut s = Session::<f32>::new(setup, shape, Constraint::Area, Tolerances::default()).unwrap();
    assert!(s.check_gradient(1).is_none(), "there is nothing to check yet");
    assert_eq!(s.settle(), Phase::Ready);
    let mut check = s.check_gradient(1).unwrap();
    while check.tick() {}
    let (a, b) = (check.predicted.unwrap(), check.measured.unwrap());
    assert!((a / b - 1.0).abs() < 1e-4, "{a:e} against {b:e}");
}
