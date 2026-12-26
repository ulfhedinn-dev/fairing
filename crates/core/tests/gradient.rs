//! The adjoint gradient against finite differences of the solver itself.

use fairing_core::{Adjoint, Flow, Grid, Setup, Shape, Tunnel};

fn steady_drag(setup: Setup, shape: &Shape, w: [f64; 2]) -> f64 {
    let mut flow = Flow::<f64>::new(setup, shape).unwrap();
    assert!(flow.converge(1e-14, 200_000));
    let f = flow.force();
    w[0] * f[0] + w[1] * f[1]
}

fn check(setup: Setup, shape: &Shape, w: [f64; 2]) {
    let mut flow = Flow::<f64>::new(setup, shape).unwrap();
    assert!(flow.converge(1e-14, 200_000));
    let mut adj = Adjoint::new(&flow, w);
    assert!(adj.converge(&flow, 1e-13, 200_000));
    let g = adj.gradient(&flow);
    let h = 1e-5;
    for v in [0, 5, 11, 17] {
        for d in 0..2 {
            let mut hi = shape.clone();
            let mut lo = shape.clone();
            hi.pts[v][d] += h;
            lo.pts[v][d] -= h;
            let fd = (steady_drag(setup, &hi, w) - steady_drag(setup, &lo, w)) / (2.0 * h);
            let err = (fd - g[v][d]).abs() / fd.abs();
            println!("vertex {v} axis {d}: adjoint {:+.9e}  difference {fd:+.9e}  {err:.1e}", g[v][d]);
            assert!(err < 1e-5, "relative error {err:.2e}");
        }
    }
}

#[test]
fn matches_differences_in_a_moving_tunnel() {
    let setup = Setup::at_reynolds(Grid { nx: 50, ny: 34 }, 10.0, 20.0, 0.1, Tunnel::Moving);
    let shape = Shape::ellipse([18.3, 16.1], 6.0, 4.1, 24).rotated(0.4);
    check(setup, &shape, [1.0, 0.0]);
}
