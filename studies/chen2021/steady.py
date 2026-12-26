"""Steady plane flow past a symmetric body in an unbounded stream.

A check on Fairing that shares nothing with it: vorticity and streamfunction
instead of particle populations, a grid that follows the body instead of a
square one, Newton's method instead of time stepping, and no tunnel walls.

The outside of the body is the image of the outside of the unit circle under
    z(s) = c (s + a1/s + a2/s^2 + ...),   s = exp(xi + i eta),
with real coefficients, so the body is symmetric about y = 0. An ellipse needs
a1 only. In (xi, eta) the equations are those of a circle, with |dz/dlog s|^2
multiplying the vorticity in the Poisson equation and nothing else changed:
    lap psi = -J w,    lap w = (psi_eta w_xi - psi_xi w_eta) / nu.
Speed and density are 1; eta = 0 points downstream.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl


class Body:
    """Body from its Laurent coefficients, scaled to a given area."""

    def __init__(self, a, area=np.pi / 4):
        self.a = np.atleast_1d(np.asarray(a, float))
        k = np.arange(1, len(self.a) + 1)
        left = 1 - np.sum(k * self.a**2)
        assert left > 0, "coefficients enclose no area"
        self.c = np.sqrt(area / (np.pi * left))

    @staticmethod
    def ellipse(aspect, area=np.pi / 4):
        return Body([(aspect - 1) / (aspect + 1)], area)

    def z(self, s):
        out = s.copy()
        for k, a in enumerate(self.a, 1):
            out = out + a * s ** (-k)
        return self.c * out

    def dlog(self, s):
        """dz / dlog s."""
        out = s.copy()
        for k, a in enumerate(self.a, 1):
            out = out - k * a * s ** (-k)
        return self.c * out


class Steady:
    def __init__(self, body, nu, nxi=160, neta=120, far=300.0, squeeze=2.2, guess=None):
        self.body, self.nu = body, nu
        self.n, self.m = nxi, neta
        # xi is stretched so that the wall layer gets most of the points.
        top = np.log(far / body.c)
        t = np.linspace(0, 1, nxi + 1)
        g = 1.2
        self.xi = top * np.sinh(g * t) / np.sinh(g)
        self.xt = top * g * np.cosh(g * t) / np.sinh(g) / nxi
        self.xtt = top * g * g * np.sinh(g * t) / np.sinh(g) / nxi**2
        # eta is squeezed towards the wake, eta = 0, and a little to the nose.
        q = np.linspace(0, 1, neta + 1)
        s = squeeze
        f = lambda q: np.sinh(s * q) / np.sinh(s)
        mix = 0.55
        self.eta = np.pi * (mix * f(q) + (1 - mix) * q)
        self.et = np.pi * (mix * s * np.cosh(s * q) / np.sinh(s) + (1 - mix)) / neta
        self.ett = np.pi * mix * s * s * np.sinh(s * q) / np.sinh(s) / neta**2
        X, E = np.meshgrid(self.xi, self.eta, indexing="ij")
        S = np.exp(X + 1j * E)
        self.Z = body.z(S)
        self.J = np.abs(body.dlog(S)) ** 2
        self._ops()
        if guess is None:
            r = np.exp(X)
            psi = body.c * (r - 1 / r) * np.sin(E) * (1 - np.exp(-2 * X))
            w = np.zeros_like(psi)
        else:
            psi, w = guess
        self.psi, self.w = psi.copy(), w.copy()

    def _ops(self):
        n, m = self.n, self.m
        N = (n + 1) * (m + 1)
        i, j = np.meshgrid(np.arange(1, n), np.arange(1, m), indexing="ij")
        i, j = i.ravel(), j.ravel()
        at = lambda a, b: a * (m + 1) + b
        row = at(i, j)
        def mat(parts):
            r = np.concatenate([row] * len(parts))
            c = np.concatenate([p[0] for p in parts])
            v = np.concatenate([np.broadcast_to(p[1], row.shape) for p in parts])
            return sp.csr_matrix((v, (r, c)), shape=(N, N))
        hx, hxx = 1 / self.xt[i], self.xtt[i] / self.xt[i] ** 3
        he, hee = 1 / self.et[j], self.ett[j] / self.et[j] ** 3
        self.Dx = mat([(at(i + 1, j), hx / 2), (at(i - 1, j), -hx / 2)])
        self.De = mat([(at(i, j + 1), he / 2), (at(i, j - 1), -he / 2)])
        dxx = mat([(at(i + 1, j), hx**2 - hxx / 2), (at(i, j), -2 * hx**2), (at(i - 1, j), hx**2 + hxx / 2)])
        dee = mat([(at(i, j + 1), he**2 - hee / 2), (at(i, j), -2 * he**2), (at(i, j - 1), he**2 + hee / 2)])
        self.L = dxx + dee
        self.row, self.N, self.at = row, N, at

    def solve(self, tol=1e-10):
        n, m, N, at = self.n, self.m, self.N, self.at
        J = self.J.ravel()
        j = np.arange(1, m)
        wall, w1, w2 = at(0, j), at(1, j), at(2, j)
        out, o1, o2 = at(n, j), at(n - 1, j), at(n - 2, j)
        i = np.arange(0, n + 1)
        axis = np.concatenate([at(i, 0), at(i, m)])
        # Outer edge: the disturbance is a source plus a wake, whose
        # streamfunction does not change along a ray.
        y = self.Z.imag.ravel()
        # Three point one-sided difference on the stretched grid.
        d1, d2 = self.xi[n] - self.xi[n - 1], self.xi[n] - self.xi[n - 2]
        b1, b2 = -d2 / (d1 * (d2 - d1)), d1 / (d2 * (d2 - d1))
        b0 = -(b1 + b2)
        rows = lambda r, cv: sp.csr_matrix(
            (np.concatenate([np.broadcast_to(v, r.shape) for _, v in cv]),
             (np.concatenate([r] * len(cv)), np.concatenate([c for c, _ in cv]))), shape=(N, N))
        # Wall vorticity from psi = psi_xi = 0: fit of a cubic through two points.
        h1, h2 = self.xi[1], self.xi[2]
        k1 = 2 * h2 / (h1**2 * (h2 - h1))
        k2 = -2 * h1 / (h2**2 * (h2 - h1))
        I = sp.identity(N, format="csr")
        pick = lambda r: rows(r, [(r, 1.0)])
        inner = pick(self.row)
        App = self.L + pick(wall) + pick(axis) + rows(out, [(out, b0), (o1, b1), (o2, b2)])
        Apw = inner @ sp.diags(J)
        fixw = pick(axis) + rows(wall, [(wall, J[wall])]) + rows(out, [(out, b0), (o1, b1), (o2, b2)])
        fixwp = rows(wall, [(w1, k1), (w2, k2)])
        rhs = np.zeros(N)
        rhs[out] = b0 * y[out] + b1 * y[o1] + b2 * y[o2]
        psi, w = self.psi.ravel().copy(), self.w.ravel().copy()
        nu = self.nu
        for _ in range(30):
            px, pe, wx, we = self.Dx @ psi, self.De @ psi, self.Dx @ w, self.De @ w
            r1 = App @ psi + Apw @ w - rhs
            r2 = nu * (self.L @ w) - (pe * wx - px * we) + fixw @ w + fixwp @ psi
            Awp = -(sp.diags(wx) @ self.De - sp.diags(we) @ self.Dx) + fixwp
            Aww = nu * self.L - (sp.diags(pe) @ self.Dx - sp.diags(px) @ self.De) + fixw
            A = sp.bmat([[App, Apw], [Awp, Aww]], format="csc")
            d = spl.splu(A, permc_spec="COLAMD").solve(-np.concatenate([r1, r2]))
            size = np.abs(d[N:]).max()
            scale = min(1.0, 8.0 / size) if size > 0 else 1.0
            psi += scale * d[:N]
            w += scale * d[N:]
            if size < tol * max(1.0, np.abs(w).max()):
                break
            if not np.isfinite(size):
                raise RuntimeError("Newton blew up")
        else:
            raise RuntimeError(f"Newton did not settle, last change {size:.1e}")
        self.psi, self.w = psi.reshape(n + 1, m + 1), w.reshape(n + 1, m + 1)
        return self

    def pressure(self):
        """Pressure on the grid, from grad H = u x w - nu curl w for the total head H."""
        dx = lambda f: np.gradient(f, self.xi, axis=0, edge_order=2)
        de = lambda f: np.gradient(f, self.eta, axis=1, edge_order=2)
        px, pe = dx(self.psi), de(self.psi)
        hx = -self.w * px - self.nu * de(self.w)
        he = -self.w * pe + self.nu * dx(self.w)
        add = lambda f, x: np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(x))])
        # In along the line ahead of the nose, where H = 1/2 far away, round the
        # wall, then out along every ray.
        ring = add(he[0], self.eta)
        ring += 0.5 - add(hx[:, -1], self.xi)[-1] - ring[-1]
        head = np.stack([ring[j] + add(hx[:, j], self.xi) for j in range(len(self.eta))], 1)
        return head - 0.5 * (px**2 + pe**2) / self.J

    def velocity(self):
        px = np.gradient(self.psi, self.xi, axis=0, edge_order=2)
        pe = np.gradient(self.psi, self.eta, axis=1, edge_order=2)
        x, e = np.meshgrid(self.xi, self.eta, indexing="ij")
        g = (px - 1j * pe) / self.body.dlog(np.exp(x + 1j * e))
        return -g.imag, -g.real

    def drag(self):
        """Pressure and friction drag over rho U^2 D / 2, D from the area pi/4."""
        w, nu, xi = self.w, self.nu, self.xi
        h1, h2 = xi[1], xi[2]
        wx = (-(h1 + h2) / (h1 * h2)) * w[0] + h2 / (h1 * (h2 - h1)) * w[1] - h1 / (h2 * (h2 - h1)) * w[2]
        z, dz = self.Z[0], 1j * self.body.dlog(np.exp(1j * self.eta))
        q = self.et.copy()
        q[[0, -1]] *= 0.5
        pressure = 2 * nu * np.sum(q * z.imag * wx)
        friction = 2 * nu * np.sum(q * dz.real * w[0])
        return 2 * pressure, 2 * friction
