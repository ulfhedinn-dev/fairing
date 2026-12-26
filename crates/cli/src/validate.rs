//! The `validate` command: the solver against exact, published and asymptotic
//! results. Prints a Markdown table, which is where the one in the README comes from.

use fairing_core::{
    Constraint, Flow, GradientCheck, Grid, Phase, Session, Setup, Shape, Tolerances, Tunnel,
};
use std::f64::consts::PI;
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

struct Row {
    what: String,
    source: &'static str,
    expected: f64,
    got: f64,
}

type Case = (&'static str, bool, fn() -> Vec<Row>);

/// Every case, with whether it is part of the quick set.
const CASES: &[Case] = &[
    ("poiseuille", true, poiseuille),
    ("gradient", true, gradient),
    ("channel cylinder, 10 cells", true, || channel_cylinder(10)),
    ("channel cylinder, 20 cells", true, || channel_cylinder(20)),
    ("channel cylinder, 40 cells", false, || channel_cylinder(40)),
    ("stokes, coarse", true, || stokes(0.1, 14.0)),
    ("stokes, fine", false, || stokes(0.05, 20.0)),
    ("open flow", false, open_flow),
    ("same answer", true, same_answer),
];

pub fn run(args: &[String]) -> Result<(), String> {
    let quick = match args {
        [] => false,
        [a] if a == "--quick" => true,
        _ => return Err("validate takes only --quick".into()),
    };
    let cases: Vec<&Case> = CASES.iter().filter(|c| c.1 || !quick).collect();
    let next = AtomicUsize::new(0);
    let done: Mutex<Vec<(usize, Vec<Row>)>> = Mutex::new(Vec::new());
    let workers = std::thread::available_parallelism().map_or(1, usize::from).min(cases.len());
    std::thread::scope(|s| {
        for _ in 0..workers {
            s.spawn(|| {
                while let Some((k, case)) = {
                    let k = next.fetch_add(1, Ordering::Relaxed);
                    cases.get(k).map(|c| (k, *c))
                } {
                    let clock = Instant::now();
                    let rows = case.2();
                    eprintln!("{}: {:.0} s", case.0, clock.elapsed().as_secs_f64());
                    done.lock().expect("no case panics while holding this").push((k, rows));
                }
            });
        }
    });
    let mut done = done.into_inner().expect("all cases finished");
    done.sort_by_key(|d| d.0);
    println!("| Quantity | Reference | Expected | Computed | Difference |");
    println!("| --- | --- | ---: | ---: | ---: |");
    for r in done.iter().flat_map(|d| &d.1) {
        let gap = 100.0 * (r.got / r.expected - 1.0);
        println!(
            "| {} | {} | {} | {} | {} |",
            r.what,
            r.source,
            number(r.expected),
            number(r.got),
            if gap.abs() < 0.001 { format!("{gap:+.0e}%") } else { format!("{gap:+.2}%") },
        );
    }
    Ok(())
}

fn number(v: f64) -> String {
    let places = if v.abs() < 0.1 { 6 } else { 4 };
    format!("{v:.places$}")
}

fn settled(flow: &mut Flow<f64>, tol: f64) {
    assert!(flow.converge(tol, 400_000), "a benchmark flow did not settle");
}

/// Flow in an empty channel, only 21 cells wide.
fn poiseuille() -> Vec<Row> {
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
    settled(&mut flow, 1e-14);
    let slope = (flow.at(35, 10)[0] - flow.at(65, 10)[0]) / 3.0 / 30.0;
    vec![
        Row {
            what: "Empty channel, centre speed / inflow peak".into(),
            source: "Poiseuille, exact",
            expected: 1.0,
            got: flow.at(65, 10)[1] / setup.speed,
        },
        Row {
            what: "Empty channel, pressure gradient × 10⁴".into(),
            source: "Poiseuille, exact",
            expected: 1e4 * 8.0 * setup.viscosity * setup.speed / (21.0 * 21.0),
            got: 1e4 * slope,
        },
    ]
}

/// The adjoint against central differences of the drag, on a body with corners.
fn gradient() -> Vec<Row> {
    let grid = Grid { nx: 120, ny: 70 };
    let square = Shape::new(vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]);
    let c = [44.3, 33.8];
    let shape = square.scaled(11.0).rotated(0.35).resampled(120);
    let at = shape.centroid();
    let shape = shape.moved([c[0] - at[0], c[1] - at[1]]);
    let setup = Setup::at_reynolds(grid, shape.equivalent_diameter(), 30.0, 0.1, Tunnel::Moving);
    let mut s =
        Session::<f32>::new(setup, shape, Constraint::Area, Tolerances::default()).expect("fits");
    s.settle();
    (1..=2)
        .map(|seed| {
            let mut check: GradientCheck = s.check_gradient(seed).expect("a gradient is ready");
            while check.tick() {}
            let k = s.flow.coefficient(1.0, s.diameter);
            Row {
                what: format!("Drag derivative, tilted square, random motion {seed}"),
                source: "Central difference",
                expected: k * check.measured.expect("finished"),
                got: k * check.predicted.expect("finished"),
            }
        })
        .collect()
}

/// DFG benchmark 2D-1: a cylinder slightly off centre in a channel, Re 20.
fn channel_cylinder(cells: usize) -> Vec<Row> {
    let d = cells as f64;
    let grid = Grid { nx: 22 * cells, ny: 41 * cells / 10 };
    let mean = 0.1 * 2.0 / 3.0;
    let setup = Setup {
        grid,
        speed: 0.1,
        viscosity: mean * d / 20.0,
        stokes: false,
        tunnel: Tunnel::Poiseuille,
        mirror: false,
    };
    let body = Shape::circle([2.0 * d - 0.5, 2.0 * d - 0.5], d / 2.0, 40 * cells);
    let mut flow = Flow::<f64>::new(setup, &body).expect("fits");
    settled(&mut flow, 1e-10);
    let [drag, lift] = flow.force().map(|f| 2.0 * f / (mean * mean * d));
    let row = |what: &str, expected, got| Row {
        what: format!("Cylinder in a channel, Re 20, {cells} cells across: {what}"),
        source: "Nabh 1998 (DFG 2D-1)",
        expected,
        got,
    };
    vec![row("drag", 5.579_535_233_84, drag), row("lift", 0.010_618_948_146, lift)]
}

/// A tunnel `height` diameters high, symmetric about the centre line.
fn open_setup(d: f64, height: usize, reynolds: f64) -> Setup {
    let grid = Grid { nx: 50 * d as usize, ny: height * d as usize };
    let mut setup = Setup::at_reynolds(grid, d, reynolds, 0.1, Tunnel::Moving);
    setup.mirror = true;
    setup
}

/// Where a body sits in the tunnels of `open_setup`.
fn open_centre(setup: &Setup) -> [f64; 2] {
    [0.36 * setup.grid.nx as f64 + 0.3, setup.centre_line()]
}

/// Drag of a body of diameter `d` around the origin with the walls taken away.
/// They still matter at 48 diameters, so the drag is extrapolated from two
/// tunnels, linearly in the blockage.
fn open_drag(body: &Shape, d: f64, reynolds: f64) -> f64 {
    let run = |height| {
        let setup = open_setup(d, height, reynolds);
        let mut flow = Flow::<f32>::new(setup, &body.moved(open_centre(&setup))).expect("fits");
        flow.converge(3e-8, 100_000);
        flow.coefficient(flow.force()[0], d)
    };
    let (near, far) = std::thread::scope(|s| {
        let near = s.spawn(|| run(24));
        let far = run(48);
        (near.join().expect("a flow that settles"), far)
    });
    2.0 * far - near
}

/// Bodies far from any wall at Re 40, against print and against the second
/// solver in `studies/chen2021`, which shares no code with this one.
fn open_flow() -> Vec<Row> {
    let d = 14.0;
    let ellipse = |aspect: f64| {
        let b = 0.5 * d / aspect.sqrt();
        Shape::ellipse([0.0, 0.0], b * aspect, b, 500)
    };
    let setup = open_setup(d, 24, 40.0);
    let c = open_centre(&setup);
    let start = ellipse(1.0).moved(c).mirrored(c[1], 200).expect("on the centre line");
    let mut s =
        Session::<f32>::new(setup, start, Constraint::Area, Tolerances::default()).expect("fits");
    assert_ne!(s.optimise(40), Phase::Unsteady);
    let best = s.shape.moved([-c[0], -c[1]]);

    let circle = open_drag(&ellipse(1.0), d, 40.0);
    // Dennis and Young take the Reynolds number on the length and divide by the
    // density, the speed squared and half the distance between the foci.
    let thin = open_drag(&ellipse(5.0), d, 40.0 / f64::sqrt(5.0)) / f64::sqrt(5.0 - 0.2);
    let row = |what: &str, source, expected, got| Row {
        what: format!("Open flow, Re 40: {what}"),
        source,
        expected,
        got,
    };
    let second = "Second solver, docs/chen2021.md";
    vec![
        row("circle, drag", "Fornberg 1980", 1.498, circle),
        row("circle, drag", "Dennis and Chang 1970", 1.522, circle),
        row("5:1 ellipse, Re on its length, drag", "Dennis and Young 2003", 0.789, thin),
        row(
            "3:1 ellipse, drag / circle",
            second,
            0.7708,
            open_drag(&ellipse(3.0), d, 40.0) / circle,
        ),
        row("best shape, drag / circle", second, 0.7441, open_drag(&best, d, 40.0) / circle),
    ]
}

/// Slow flow in a channel past a small body, before and after optimisation.
/// `eps` is the radius of the equal circle over the channel half-width.
fn stokes(eps: f64, d: f64) -> Vec<Row> {
    let half = d / (2.0 * eps);
    let ny = (2.0 * half).round() as usize;
    let grid = Grid { nx: 5 * ny / 2, ny };
    let setup = Setup {
        grid,
        speed: 0.05,
        viscosity: 0.4,
        stokes: true,
        tunnel: Tunnel::Poiseuille,
        mirror: true,
    };
    let start = Shape::circle([0.5 * grid.nx as f64 + 0.3, setup.centre_line()], d / 2.0, 400);
    let start = start.mirrored(setup.centre_line(), 200).expect("on the centre line");
    let tol = Tolerances { flow: 2e-5, adjoint: 2e-3, max_steps: 150_000, gain: 2e-4 };
    let mut s = Session::<f32>::new(setup, start, Constraint::Area, tol).expect("fits");
    s.optimise(40);
    // Drag over viscosity times peak speed, as the theory scales it.
    let scale = 0.5 * setup.speed * s.diameter / setup.viscosity;
    let theory = |shift: f64| 4.0 * PI / ((1.0 / eps).ln() - shift);
    let (first, last) = (s.history[0].drag, s.history[s.history.len() - 1].drag);
    let (lo, hi) = s.shape.bounds();
    let row = |what: &str, expected, got| Row {
        what: format!("Creeping channel flow, radius {eps} of half-width: {what}"),
        source: "Hinton and Dalwadi 2026, small bodies",
        expected,
        got,
    };
    vec![
        row("circle, drag", theory(0.9157), first * scale),
        row("best shape, drag / circle", theory(0.7978) / theory(0.9157), last / first),
        row("best shape, height / length", 0.4025, (hi[1] - lo[1]) / (hi[0] - lo[0])),
    ]
}

/// Different starting shapes should end at the same drag.
fn same_answer() -> Vec<Row> {
    let (grid, d) = (Grid { nx: 240, ny: 120 }, 18.0);
    let mut setup = Setup::at_reynolds(grid, d, 40.0, 0.1, Tunnel::Moving);
    setup.mirror = true;
    let finish = |name: &str| {
        let body = crate::optimise::outline(name).expect("a known shape");
        let body = crate::optimise::place(&body, grid, d, true).expect("fits");
        let mut s = Session::<f32>::new(setup, body, Constraint::Area, Tolerances::default())
            .expect("fits");
        s.optimise(40);
        s.history[s.history.len() - 1].drag
    };
    let circle = finish("circle");
    let row = |name: &str| Row {
        what: format!("Final drag at Re 40, starting from a {name}"),
        source: "Starting from a circle",
        expected: circle,
        got: finish(name),
    };
    let ellipse = [4.5, 5.0, 5.5, 6.0, 6.5]
        .map(|aspect| {
            let b = 0.5 * d / f64::sqrt(aspect);
            let centre = [0.376 * grid.nx as f64, setup.centre_line()];
            let body = Shape::ellipse(centre, b * aspect, b, 500);
            let mut flow = Flow::<f32>::new(setup, &body).expect("fits");
            flow.converge(3e-8, 60_000);
            flow.coefficient(flow.force()[0], d)
        })
        .into_iter()
        .fold(f64::INFINITY, f64::min);
    vec![
        row("square"),
        row("plate"),
        Row {
            what: "Final drag at Re 40, starting from a circle".into(),
            source: "Best of all ellipses",
            expected: ellipse,
            got: circle,
        },
    ]
}
