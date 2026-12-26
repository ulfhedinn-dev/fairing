"""Prints the tables of docs/chen2021.md and draws its figure.

    pip install numpy scipy contourpy
    python3 studies/chen2021/run.py

About ten minutes on four cores.
"""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

from multiprocessing import Pool
from pathlib import Path

import numpy as np

from best import best
from replay import fit, replay
from steady import Body, Steady

FIGURE = Path(__file__).resolve().parents[2] / "docs" / "chen2021.svg"


def fine(job):
    body, nu = job
    return Steady(body, nu, 240, 180, far=200).solve().drag()


def ellipse_of_dennis_and_young():
    """5:1, Re 40 on its length. They divide by rho U^2 times half the focal distance."""
    p, f = fine((Body.ellipse(5), np.sqrt(5) / 40))
    return (p + f) / np.sqrt(5 - 1 / 5)


def outline(body):
    z = body.z(np.exp(1j * np.linspace(0, 2 * np.pi, 361)[:-1]))
    return z - 0.5 * (z.real.max() + z.real.min())


def draw(shapes):
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 960 300" font-family="sans-serif">',
        '<rect width="960" height="300" rx="12" fill="#12302f"/>',
    ]
    for (name, note, body), x in zip(shapes, (150, 420, 760)):
        pts = " ".join(f"{x + 130 * z.real:.1f},{125 - 130 * z.imag:.1f}" for z in outline(body))
        parts.append(f'<polygon points="{pts}" fill="#f4efe4"/>')
        parts.append(f'<text x="{x}" y="238" fill="#f4efe4" font-size="19" text-anchor="middle">{name}</text>')
        parts.append(f'<text x="{x}" y="264" fill="#a9c4c1" font-size="16" text-anchor="middle">{note}</text>')
    FIGURE.write_text("\n".join(parts + ["</svg>", ""]))


def main():
    with Pool(4) as pool:
        print(f"5:1 ellipse, Re 40 on its length: {ellipse_of_dennis_and_young():.4f}, published 0.789\n")

        runs = [(1, 1.0), (40, 1.0), (40, 3.0), (40, 5.0)]
        done = pool.starmap(replay, runs, chunksize=1)
        print("| Their rule | Drag they would measure | Pressure | Friction | True drag | Length x height |")
        print("| --- | ---: | ---: | ---: | ---: | ---: |")
        for (re, start), (rows, _) in zip(runs, done):
            a, b = rows[0], rows[-1]
            pc = [100 * (b[k] / a[k] - 1) for k in (3, 4, 5)]
            print(
                f"| Re {re}, from {start:g}:1 | {a[3]:.3f} to {b[3]:.3f}, {pc[0]:+.1f}% | {pc[1]:+.1f}% "
                f"| {pc[2]:+.1f}% | {a[0]:.3f} to {b[0]:.3f} | {b[6]:.2f} x {b[7]:.2f} |"
            )

        end = Body(fit(done[1][1], [0.15])[0])
        found = {}
        print("\n| Search on the true drag | Steps | Drag | Coefficients |\n| --- | ---: | ---: | --- |")
        for re, name, start in ((1, "circle", [0.0]), (40, "circle", [0.0]), (40, "their last shape", end.a)):
            a, path = best(re, start, pool)
            found[re, name] = Body(a)
            print(f"| Re {re}, from {name} | {len(path) - 1} | {path[0]:.4f} to {path[-1]:.4f} | {np.round(a, 4).tolist()} |")

        shapes = [
            ("Circle", Body([0.0])),
            ("2:1 ellipse", Body.ellipse(2)),
            ("3:1 ellipse", Body.ellipse(3)),
            ("5.5:1 ellipse", Body.ellipse(5.5)),
            ("Their last shape", end),
            ("Best shape", found[40, "circle"]),
        ]
        drags = pool.map(fine, [(b, 1 / 40) for _, b in shapes], chunksize=1)
        base = drags[0]
        print("\n| Re 40, open flow | Drag | / circle | Pressure / circle | Friction / circle |")
        print("| --- | ---: | ---: | ---: | ---: |")
        for (name, _), d in zip(shapes, drags):
            print(f"| {name} | {sum(d):.4f} | {sum(d) / sum(base):.4f} | {d[0] / base[0]:.3f} | {d[1] / base[1]:.3f} |")

        less = lambda d: f"{100 * (1 - sum(d) / sum(base)):.0f}% less drag"
        draw([
            ("Start", "circle", shapes[0][1]),
            ("Where their rule stops", less(drags[4]), end),
            ("Least drag", less(drags[5]), found[40, "circle"]),
        ])


if __name__ == "__main__":
    main()
