"""The least drag for a given area, found with steady.py and nothing else: no
adjoint, only differences of the drag in the first few shape coefficients."""

import numpy as np

from steady import Body, Steady

GRID = (140, 110)
FAR = 200


def drag(job):
    a, nu, guess = job
    try:
        return sum(Steady(Body(a), nu, *GRID, far=FAR, guess=guess).solve(1e-8).drag())
    except (AssertionError, RuntimeError):
        return np.nan


def best(reynolds, start, pool, terms=6, steps=30):
    """BFGS on the coefficients. Returns them with the drag after every step."""
    nu, a = 1 / reynolds, np.zeros(terms)
    a[: len(start)] = start[:terms]
    flow = Steady(Body(a), nu, *GRID, far=FAR).solve(1e-8)
    path, curve, last, step = [sum(flow.drag())], 3 * np.eye(terms), None, None
    for _ in range(steps):
        guess, e = (flow.psi, flow.w), 1e-3
        ends = [a + s * e * row for row in np.eye(terms) for s in (1, -1)]
        v = np.array(pool.map(drag, [(p, nu, guess) for p in ends]))
        slope = (v[::2] - v[1::2]) / (2 * e)
        if last is not None and (slope - last) @ step > 1e-12:
            y, b = slope - last, curve @ step
            curve += np.outer(y, y) / (y @ step) - np.outer(b, b) / (step @ b)
        last, move = slope, -np.linalg.solve(curve, slope)
        move *= min(1, 0.12 / np.abs(move).max())
        tries = [t * move for t in (1, 0.5, 0.25, 0.1)]
        v = np.array(pool.map(drag, [(a + t, nu, guess) for t in tries]))
        k = np.nanargmin(v)
        if not v[k] < path[-1] - 1e-6:
            break
        step, a = tries[k], a + tries[k]
        path.append(v[k])
        flow = Steady(Body(a), nu, *GRID, far=FAR, guess=guess).solve(1e-8)
    return a, path
