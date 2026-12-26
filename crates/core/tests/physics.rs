//! The solver against exact and published flows, and the optimiser against
//! what it promises. `fairing validate` runs the slower versions of these.

use fairing_core::{Constraint, Flow, Grid, Phase, Session, Setup, Shape, Tolerances, Tunnel};

/// Everything here is a relative difference.
fn near(got: f64, want: f64, tolerance: f64) {
    assert!((got / want - 1.0).abs() < tolerance, "{got} is not within {tolerance} of {want}");
}

#[test]
fn an_empty_channel_carries_a_parabola() {
    let grid = Grid { nx: 90, ny: 21 };
    let setup = Setup {
        grid,
        speed: 0.05,
        viscosity: 0.05,
        stokes: false,
        tunnel: Tunnel::Poiseuille,
        mirror: false,
    };
    let mut flow = Flow::<f64>::empty(setup);
    assert!(flow.converge(1e-14, 200_000));
    // The profile is exact up to one factor: the inflow is sampled to second
    // order, so it lets in 0.1% too little.
    let scale = flow.at(50, 10)[1] / setup.inflow(10.0);
    near(scale, 1.0, 2e-3);
    for y in 0..21 {
        near(flow.at(50, y)[1], scale * setup.inflow(y as f64), 1e-5);
    }
    let slope = (flow.at(35, 10)[0] - flow.at(65, 10)[0]) / 3.0 / 30.0;
    near(slope, scale * 8.0 * setup.viscosity * setup.speed / 441.0, 1e-4);
}

#[test]
fn nothing_in_the_way_means_nothing_changes() {
    let setup = Setup::at_reynolds(Grid { nx: 40, ny: 30 }, 10.0, 20.0, 0.1, Tunnel::Moving);
    let mut flow = Flow::<f64>::empty(setup);
    flow.run(500);
    for (x, y) in [(0, 0), (39, 29), (20, 15)] {
        let [rho, ux, uy] = flow.at(x, y);
        assert!(rho.abs() < 1e-13 && (ux - setup.speed).abs() < 1e-13 && uy.abs() < 1e-13);
    }
}

#[test]
fn channel_cylinder_benchmark() {
    // DFG 2D-1 (Schäfer and Turek 1996), reference values from Nabh 1998.
    let d = 10.0;
    let mean = 0.1 * 2.0 / 3.0;
    let setup = Setup {
        grid: Grid { nx: 220, ny: 41 },
        speed: 0.1,
        viscosity: mean * d / 20.0,
        stokes: false,
        tunnel: Tunnel::Poiseuille,
        mirror: false,
    };
    let body = Shape::circle([2.0 * d - 0.5, 2.0 * d - 0.5], d / 2.0, 300);
    let mut flow = Flow::<f64>::new(setup, &body).unwrap();
    assert!(flow.converge(1e-10, 200_000));
    let [drag, lift] = flow.force().map(|f| 2.0 * f / (mean * mean * d));
    near(drag, 5.579_535, 6e-3);
    // The lift is four hundred times smaller than the drag.
    assert!((lift - 0.010_619).abs() < 1e-3 * drag, "lift {lift}");
}

#[test]
fn single_precision_is_enough() {
    let setup = Setup::at_reynolds(Grid { nx: 100, ny: 60 }, 12.0, 30.0, 0.1, Tunnel::Moving);
    let body = Shape::circle([36.3, 29.6], 6.0, 120);
    let mut a = Flow::<f32>::new(setup, &body).unwrap();
    let mut b = Flow::<f64>::new(setup, &body).unwrap();
    a.converge(3e-9, 40_000);
    b.converge(1e-11, 80_000);
    near(a.force()[0], b.force()[0], 1e-5);
}

/// Largest relative spread of the drag as `body` moves across one cell.
fn wobble_across_a_cell(body: &Shape) -> f64 {
    let setup = Setup::at_reynolds(Grid { nx: 100, ny: 60 }, 12.0, 20.0, 0.1, Tunnel::Moving);
    let mut flow = Flow::<f64>::empty(setup);
    let drags: Vec<f64> = (0..8)
        .map(|k| {
            flow.set_shape(&body.moved([0.125 * f64::from(k) + 0.01, 0.0])).unwrap();
            assert!(flow.converge(1e-9, 80_000));
            flow.force()[0]
        })
        .collect();
    let (lo, hi) = drags.iter().fold((f64::MAX, 0.0f64), |(l, h), d| (l.min(*d), h.max(*d)));
    hi / lo - 1.0
}

#[test]
fn drag_hardly_depends_on_where_the_body_sits_on_the_lattice() {
    let circle = wobble_across_a_cell(&Shape::circle([36.0, 29.6], 6.0, 120));
    let bar = Shape::new(vec![[26.0, 26.1], [46.0, 26.1], [46.0, 33.1], [26.0, 33.1]]);
    let bar = wobble_across_a_cell(&bar.resampled(160));
    println!("circle {circle:.1e}, bar {bar:.1e}");
    assert!(circle < 8e-3, "circle {circle:e}");
    assert!(bar < 1e-2, "bar {bar:e}");
}

fn small_session(constraint: impl Fn(&Shape) -> Constraint) -> Session<f32> {
    let grid = Grid { nx: 160, ny: 80 };
    let mut setup = Setup::at_reynolds(grid, 14.0, 40.0, 0.1, Tunnel::Moving);
    setup.mirror = true;
    let body = Shape::circle([60.2, 39.5], 7.0, 200).mirrored(39.5, 160).unwrap();
    let rule = constraint(&body);
    Session::new(setup, body, rule, Tolerances::default()).unwrap()
}

#[test]
fn a_circle_becomes_slender_and_keeps_its_area() {
    let mut s = small_session(|_| Constraint::Area);
    let before = (s.shape.area(), s.shape.centroid());
    s.optimise(25);
    assert!(s.saving() > 0.3, "saved only {:.1}%", 100.0 * s.saving());
    assert!(s.history.windows(2).all(|w| w[1].drag < w[0].drag), "drag went up");
    near(s.shape.area(), before.0, 1e-9);
    let c = s.shape.centroid();
    assert!((c[0] - before.1[0]).abs() < 1e-6 && (c[1] - before.1[1]).abs() < 1e-6);
    let (lo, hi) = s.shape.bounds();
    assert!(hi[0] - lo[0] > 3.0 * (hi[1] - lo[1]));
    // The coarse solve that the optimiser relies on has to hold up.
    let mut check = Flow::<f64>::new(s.flow.setup, &s.shape).unwrap();
    assert!(check.converge(1e-10, 100_000));
    let exact = check.coefficient(check.force()[0], s.diameter);
    near(s.history[s.history.len() - 1].drag, exact, 1e-3);
}

#[test]
fn a_cover_beats_the_bare_body_and_hides_it() {
    let mut s = small_session(|b| Constraint::Cover(b.clone()));
    let bare = s.shape.clone();
    s.optimise(25);
    assert!(s.saving() > 0.02, "saved only {:.1}%", 100.0 * s.saving());
    for p in &bare.pts {
        assert!(s.shape.contains(*p) || s.shape.closest(*p).1 < 0.05, "{p:?} is exposed");
    }
}

#[test]
fn a_flow_that_runs_out_of_time_is_reported() {
    let setup = Setup::at_reynolds(Grid { nx: 100, ny: 60 }, 12.0, 40.0, 0.1, Tunnel::Moving);
    let body = Shape::circle([36.3, 29.1], 6.0, 160);
    let tol = Tolerances { max_steps: 1_000, ..Tolerances::default() };
    let mut s = Session::<f32>::new(setup, body, Constraint::Area, tol).unwrap();
    assert_eq!(s.settle(), Phase::Unsteady);
}

#[test]
fn finds_the_steady_wake_even_where_it_is_unstable() {
    // Left to itself this wake swings from side to side. The accelerated
    // iteration still finds the steady flow that the swinging grows out of.
    let setup = Setup::at_reynolds(Grid { nx: 220, ny: 90 }, 16.0, 150.0, 0.1, Tunnel::Moving);
    let body = Shape::circle([50.3, 43.1], 8.0, 160);
    let mut flow = Flow::<f64>::new(setup, &body).unwrap();
    assert!(flow.converge(1e-9, 60_000));
    let [drag, lift] = flow.force();
    let swinging = (0..1_500).any(|_| {
        flow.run(100);
        (flow.force()[1] - lift).abs() > 0.1 * drag
    });
    assert!(swinging, "plain time stepping should leave the steady flow");
}
