use fairing_core::*;
use std::time::Instant;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let re: f64 = a[1].parse().unwrap(); let cover = a[2] == "cover"; let kind=&a[3];
    let grid = Grid { nx: 320, ny: 160 };
    let mut setup = Setup::at_reynolds(grid, 24.0, re, 0.1, Tunnel::Moving);
    setup.mirror = true; let c = [120.3, 79.5];
    let s = match kind.as_str() { "square" => Shape::new(vec![[0.,0.],[1.,0.],[1.,1.],[0.,1.]]).scaled(452.4f64.sqrt()).resampled(200), _ => Shape::circle(c, 12.0, 200) };
    let k = s.centroid(); let s = s.moved([c[0]-k[0], c[1]-k[1]]);
    let s = s.mirrored(79.5, 200).unwrap(); let con = if cover { Constraint::Cover(s.clone()) } else { Constraint::Area };
    let mut z = Session::<f32>::new(setup, s, con, Tolerances::default()).unwrap();
    let t = Instant::now();
    z.settle();
    for k in 0..40 {
        let h = *z.history.last().unwrap(); let (lo, hi) = z.shape.bounds();
        println!("{k:2} cd {:.5} area {:.3} box {:.1}x{:.1} step {:.2} steps f{} a{} {:.1}s", h.drag, h.area, hi[0]-lo[0], hi[1]-lo[1], z.step, z.flow.steps, z.adjoint.steps, t.elapsed().as_secs_f64());
        if z.phase != Phase::Ready { println!("{:?}", z.phase); break; }
        z.improve(); z.settle();
    }
    println!("slope {:.2e}", 0.0); println!("saving {:.2}%", 100.0 * z.saving());
    let p: Vec<String> = z.shape.pts.iter().map(|p| format!("{:.2},{:.2}", p[0], p[1])).collect();
    std::fs::write(format!("/tmp/shape-{re}-{}-{kind}.svg", a[2]), format!("<svg xmlns='http://www.w3.org/2000/svg' viewBox='70 50 120 60' width='1200' height='600'><rect x='0' y='0' width='400' height='400' fill='white'/><polygon points='{}'/></svg>", p.join(" "))).unwrap();
}
