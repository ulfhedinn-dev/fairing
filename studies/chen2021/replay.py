"""The level-set search of Chen, Cakal, Hu and Thuerey (2021), rebuilt from
their published code (github.com/tum-pbs/dl-surrogates, shape-opt/levelset,
commit 9a5d35f) with steady.py in place of their neural network or OpenFOAM.

What matters is kept: a 128 x 128 window on [-1, 1]^2 with the first circle's
radius at 0.39424; a wall smeared over one cell; pressure copied into the body
from the nearest point outside; vorticity differenced from a velocity that is
zero in the body, then doubled; and a wall speed that is the derivative of the
drag sum with the pressure and the velocity held fixed.

Lengths here are in diameters of the circle with the same area.
"""

import numpy as np
from contourpy import contour_generator
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import correlate, distance_transform_edt

from steady import Body, Steady

AREA = np.pi / 4
RADIUS = 0.39424


def distance(poly, points):
    """Signed distance to a closed polygon, negative inside."""
    a, d = poly[:-1], np.diff(poly, axis=0)
    keep = (d**2).sum(1) > 1e-20
    a, d = a[keep], d[keep]
    b = a + d
    out = np.empty(len(points))
    for k in range(0, len(points), 4096):
        q = points[k : k + 4096, None, :]
        t = np.clip(((q - a) * d).sum(2) / (d**2).sum(1), 0, 1)
        near = ((q - a - t[..., None] * d) ** 2).sum(2).min(1)
        spans = (a[:, 1] <= q[..., 1]) != (b[:, 1] <= q[..., 1])
        with np.errstate(divide="ignore", invalid="ignore"):
            cross = a[:, 0] + (q[..., 1] - a[:, 1]) * d[:, 0] / d[:, 1]
        inside = (spans & (q[..., 0] < cross)).sum(1) % 2 == 1
        out[k : k + 4096] = np.sqrt(near) * np.where(inside, -1, 1)
    return out


def area(p):
    return 0.5 * abs(np.sum(p[:-1, 0] * p[1:, 1] - p[1:, 0] * p[:-1, 1]))


def fit(poly, start, terms=28, points=160):
    """Shape coefficients of a polygon symmetric about y = 0, and its x offset."""
    s = np.exp(1j * (np.arange(points) + 0.5) * np.pi / points)
    basis = np.stack([s] + [s**-k for k in range(1, terms + 1)] + [np.ones(points)], 1)
    u = np.zeros(terms + 2)
    u[0] = Body(start, AREA).c
    u[1 : 1 + len(start)] = u[0] * np.asarray(start)
    damp = 3e-5 * np.sqrt(points) * np.arange(terms + 2.0)
    damp[-1] = 0
    for _ in range(60):
        z = basis @ u
        at = np.stack([z.real, z.imag], 1)
        f, e = distance(poly, at), 1e-5
        gx = (distance(poly, at + [e, 0]) - f) / e
        gy = (distance(poly, at + [0, e]) - f) / e
        rows = np.vstack([gx[:, None] * basis.real + gy[:, None] * basis.imag, np.diag(damp)])
        du = np.linalg.lstsq(rows, np.concatenate([-f, -damp * u]), rcond=None)[0]
        du *= min(1, 0.05 / np.abs(du).max())
        u += du
        if np.abs(du).max() < 1e-7:
            break
    return u[1:-1] / u[0], u[-1]


def locate(body, z):
    """(xi, eta) of points in the upper half plane, by Newton on the map."""
    q = z / body.c
    r = np.sqrt(q * q - 4 * body.a[0] + 0j)
    s = 0.5 * (q + np.where((r * np.conj(q)).real < 0, -r, r))
    s = np.where(np.abs(s) < 1e-3, 1e-3, s)
    for _ in range(40):
        d = (body.z(s) - z) / (body.dlog(s) / s)
        s = s - d * np.minimum(1, 0.1 / np.maximum(np.abs(d), 1e-30))
        s = s * np.maximum(1, 0.9 / np.maximum(np.abs(s), 1e-9))
    return np.log(np.abs(s)), np.abs(np.angle(s))


def replay(reynolds, start=1.0, steps=200, cells=128, cfl=0.8, grid=(140, 110)):
    """Runs the search from an ellipse. Returns one row per step (true drag,
    pressure part, friction part, the same three as their window measures them,
    length, height) and the last outline."""
    x = np.linspace(-1, 1, cells) / (2 * RADIUS)
    h = x[1] - x[0]
    X, Y = np.meshgrid(x, x, indexing="ij")
    window = np.stack([X.ravel(), Y.ravel()], 1)
    sobel = np.array([[-1, -2, -1], [0, 0, 0], [1, 2, 1]]) / (8 * h)
    step_up = lambda f: 1 / (1 + np.exp(-f / h))
    delta = lambda f: step_up(f) * (1 - step_up(f)) / h
    slope = lambda f, k: (np.roll(f, -1, k) - np.roll(f, 1, k)) / (2 * h)

    def outline(phi):
        q = max(contour_generator(x, x, phi.T).lines(0.0), key=len)
        return q if np.array_equal(q[0], q[-1]) else np.vstack([q, q[:1]])

    def advance(phi, speed):
        """d phi / dt = -speed |grad phi|, first-order upwind."""
        back = [(phi - np.roll(phi, 1, k)) / h for k in (0, 1)]
        fore = [(np.roll(phi, -1, k) - phi) / h for k in (0, 1)]
        out = sum(np.maximum(b, 0) ** 2 + np.minimum(f, 0) ** 2 for b, f in zip(back, fore))
        into = sum(np.minimum(b, 0) ** 2 + np.maximum(f, 0) ** 2 for b, f in zip(back, fore))
        return -speed * np.sqrt(np.where(speed > 0, out, into))

    nu, body = 1 / reynolds, Body.ellipse(start)
    ring = body.z(np.exp(1j * np.linspace(0, 2 * np.pi, 721)))
    phi = distance(np.stack([ring.real, ring.imag], 1), window).reshape(X.shape)
    a, guess, rows = body.a, None, []
    for step in range(steps + 1):
        poly = outline(phi)
        a, shift = fit(poly, a)
        flow = Steady(Body(a, area(poly)), nu, *grid, far=200, guess=guess).solve(1e-7)
        guess = (flow.psi, flow.w)

        # The flow on their window.
        xi, eta = locate(flow.body, X - shift + 1j * np.abs(Y))
        at = np.stack([np.clip(xi, 0, flow.xi[-1]).ravel(), np.clip(eta, 0, np.pi).ravel()], 1)
        on = lambda f: RegularGridInterpolator((flow.xi, flow.eta), f)(at).reshape(X.shape)
        outside = phi > 0
        u, v = flow.velocity()
        u, v = on(u) * outside, on(v) * np.sign(Y) * outside
        nearest = distance_transform_edt(~outside, return_distances=False, return_indices=True)
        p = on(flow.pressure())[tuple(nearest)]
        w = correlate(v, sobel, mode="constant") - correlate(u, sobel.T, mode="constant")

        # Their drag: the sum of (fx, fy) . grad phi times the smeared delta.
        fx, fy, band = -p, -2 * nu * w, delta(phi)
        seen = [2 * h * h * np.sum(f * slope(phi, k) * band) for k, f in ((0, fx), (1, fy))]
        true = flow.drag()
        size = np.ptp(poly, axis=0)
        rows.append([sum(true), *true, sum(seen), *seen, *size])
        if step == steps:
            return np.array(rows), poly

        # Its derivative in phi with p and w fixed, which is the wall speed.
        speed = band * (1 - 2 * step_up(phi)) / h * (fx * slope(phi, 0) + fy * slope(phi, 1))
        speed -= slope(fx * band, 0) + slope(fy * band, 1)
        dt = cfl * h / np.abs(speed).max()
        k1 = advance(phi, speed)
        phi = phi + 0.5 * dt * (k1 + advance(phi + dt * k1, speed))
        phi = 0.5 * (phi + phi[:, ::-1])

        # Area and centre back in place, then phi made a distance again.
        lo, hi = -4 * h, 4 * h
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if area(outline(phi + mid)) > AREA else (lo, mid)
        q = outline(phi + mid)
        cross = q[:-1, 0] * q[1:, 1] - q[1:, 0] * q[:-1, 1]
        q = q - [np.sum((q[:-1, 0] + q[1:, 0]) * cross) / (3 * cross.sum()), 0]
        phi = distance(q, window).reshape(X.shape)
