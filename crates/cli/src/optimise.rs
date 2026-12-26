//! The `optimise` command.

use fairing_core::{Constraint, Grid, Phase, Session, Setup, Shape, Tolerances, Tunnel};
use std::fmt::Write as _;
use std::time::Instant;

struct Options {
    shape: String,
    reynolds: f64,
    detail: usize,
    cover: bool,
    mirror: bool,
    steps: usize,
    out: String,
}

fn parse(args: &[String]) -> Result<Options, String> {
    let mut o = Options {
        shape: "circle".into(),
        reynolds: 40.0,
        detail: 1,
        cover: false,
        mirror: true,
        steps: 40,
        out: "fairing.svg".into(),
    };
    let mut it = args.iter();
    while let Some(flag) = it.next() {
        let mut value = || it.next().ok_or(format!("{flag} needs a value"));
        let bad = |v: &str| format!("{flag} cannot be {v:?}");
        match flag.as_str() {
            "--shape" => o.shape.clone_from(value()?),
            "--reynolds" => {
                let v = value()?;
                o.reynolds = v.parse().ok().filter(|r| *r > 0.0).ok_or(bad(v))?;
            }
            "--detail" => {
                let v = value()?;
                o.detail = v.parse().ok().filter(|k| (1..=8).contains(k)).ok_or(bad(v))?;
            }
            "--steps" => {
                let v = value()?;
                o.steps = v.parse().map_err(|_| bad(v))?;
            }
            "--out" => o.out.clone_from(value()?),
            "--cover" => o.cover = true,
            "--free" => o.mirror = false,
            _ => return Err(format!("unknown option {flag}")),
        }
    }
    Ok(o)
}

pub fn outline(name: &str) -> Result<Shape, String> {
    let rectangle = |w: f64, h: f64| Shape::new(vec![[0.0, 0.0], [w, 0.0], [w, h], [0.0, h]]);
    match name {
        "circle" => Ok(Shape::circle([0.0, 0.0], 1.0, 400)),
        "square" => Ok(rectangle(1.0, 1.0)),
        "plate" => Ok(rectangle(1.0, 3.2)),
        _ => Err(format!("unknown shape {name:?}")),
    }
}

/// Puts a shape of diameter `d` where the web page puts it.
pub fn place(shape: &Shape, grid: Grid, d: f64, mirror: bool) -> Result<Shape, String> {
    let line = 0.5 * (grid.ny as f64 - 1.0);
    let s = shape.scaled(d / shape.equivalent_diameter());
    let c = s.centroid();
    let s = s.moved([0.376 * grid.nx as f64 - c[0], line - c[1]]);
    let n = 200;
    if mirror {
        s.mirrored(line, n).ok_or("the shape misses the centre line".into())
    } else {
        Ok(s.resampled(n))
    }
}

pub fn run(args: &[String]) -> Result<(), String> {
    let o = parse(args)?;
    let k = o.detail;
    let (grid, d) = (Grid { nx: 240 * k, ny: 120 * k }, 18.0 * k as f64);
    let start = place(&outline(&o.shape)?, grid, d, o.mirror)?;
    let mut setup = Setup::at_reynolds(grid, d, o.reynolds, 0.1, Tunnel::Moving);
    setup.mirror = o.mirror;
    let constraint = if o.cover { Constraint::Cover(start.clone()) } else { Constraint::Area };
    let mut s = Session::<f32>::new(setup, start.clone(), constraint, Tolerances::default())
        .map_err(|e| e.to_string())?;

    let clock = Instant::now();
    println!("shape     drag   change  pressure  friction    area   length x height   seconds");
    s.settle();
    let mut shown = 0;
    loop {
        for (n, h) in s.history.iter().enumerate().skip(shown) {
            let (lo, hi) = s.shape.bounds();
            println!(
                "{n:5} {:8.4} {:+7.1}% {:9.4} {:9.4} {:6.1}%   {:6.2} x {:.2}   {:7.1}",
                h.drag,
                100.0 * (h.drag / s.history[0].drag - 1.0),
                h.pressure,
                h.drag - h.pressure,
                100.0 * h.area,
                (hi[0] - lo[0]) / d,
                (hi[1] - lo[1]) / d,
                clock.elapsed().as_secs_f64(),
            );
        }
        shown = s.history.len();
        if s.phase != Phase::Ready || shown > o.steps {
            break;
        }
        s.improve();
        s.settle();
    }
    println!(
        "{}",
        match s.phase {
            Phase::Optimal => "No small, smooth change cuts the drag further.",
            Phase::Unsteady => "The flow does not settle at this Reynolds number.",
            _ => "Stopped at the step limit.",
        }
    );
    std::fs::write(&o.out, svg(&s.shape, &start, d)).map_err(|e| format!("{}: {e}", o.out))?;
    println!("Wrote {}", o.out);
    Ok(())
}

fn svg(shape: &Shape, start: &Shape, d: f64) -> String {
    let c = start.centroid();
    let path = |s: &Shape| {
        s.pts.iter().fold(String::new(), |mut t, p| {
            let _ = write!(t, "{:.4},{:.4} ", (p[0] - c[0]) / d, (p[1] - c[1]) / d);
            t
        })
    };
    format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"-2 -1 4 2\" width=\"1200\" height=\"600\">\n\
         <polygon points=\"{}\"/>\n\
         <polygon points=\"{}\" fill=\"none\" stroke=\"#d33\" stroke-width=\"0.012\" stroke-dasharray=\"0.04\"/>\n\
         </svg>\n",
        path(shape).trim_end(),
        path(start).trim_end()
    )
}
