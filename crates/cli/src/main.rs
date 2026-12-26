//! `fairing optimise` reshapes a body and writes the result as SVG.
//! `fairing validate` compares the solver with published and exact results.

mod optimise;
mod validate;

const USAGE: &str = "\
fairing optimise [options]    reshape a body to cut its drag
  --shape NAME      circle, square or plate             [circle]
  --reynolds RE     on the diameter of an equal circle  [40]
  --detail K        lattice refinement: 1 is what the web page uses  [1]
  --cover           grow a cover around the shape instead of keeping its area
  --free            do not impose top-bottom symmetry
  --steps N         at most this many accepted shapes   [40]
  --out FILE        where to write the SVG              [fairing.svg]

fairing validate [--quick]    run the benchmarks and print a Markdown table
";

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let outcome = match args.first().map(String::as_str) {
        Some("optimise" | "optimize") => optimise::run(&args[1..]),
        Some("validate") => validate::run(&args[1..]),
        _ => Err(USAGE.to_string()),
    };
    if let Err(message) = outcome {
        eprintln!("{message}");
        std::process::exit(2);
    }
}
