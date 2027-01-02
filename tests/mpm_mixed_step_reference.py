"""The route-S step as a matrix, for blocks of which a part of the particles has pore water (#1733).

Elastic particles that do not move (or move by nothing that matters), 2D or 3D, `gimp`, `linear` or `bspline2`, any
mix of dry and two-phase particles, stiffness, K_f, permeability, FLIP share and held nodes. One step is a linear map of
(v, sigma', p) of the particles, so the largest |eigenvalue| of it is the growth per step of the worst motion.

`rule` is the grid velocity of the strain increment (interface 7c (2)):
  "v1"    v1, the grid velocity after the pressure, for every particle (the rule since #1733)
  "split" v1 for two-phase particles, v** (the projection of the new particle velocities) for dry ones (the rule before)
  "v2"    v** for every particle
  "near"  v1 for two-phase particles and for dry ones that share a node with one, v** for the other dry ones

    python mpm_mixed_step_reference.py          the table of Ladruno_implementation/1733_mpm_dry_on_saturated.md
    python mpm_mixed_step_reference.py 400 1    that many random blocks, seed 1

Not for blocks that touch a B-spline face (the folds and images are not here). Design note: section 2.
"""
from __future__ import annotations

import itertools
import math

import numpy as np

RULES = ("v1", "split", "v2", "near")


def _gimp(r, h, lp):
    a, s = abs(r), (1.0 if r >= 0 else -1.0)
    if a < lp:
        return 1.0 - (r * r + lp * lp) / (2.0 * h * lp), -r / (h * lp)
    if a <= h - lp:
        return 1.0 - a / h, -s / h
    if a < h + lp:
        return (h + lp - a) ** 2 / (4.0 * h * lp), -s * (h + lp - a) / (2.0 * h * lp)
    return 0.0, 0.0


def _linear(r, h, lp):
    return (1.0 - abs(r) / h, -math.copysign(1.0, r) / h) if abs(r) < h else (0.0, 0.0)


def _bspline2(r, h, lp):
    a = abs(r) / h
    if a < 0.5:
        return 0.75 - a * a, -2.0 * r / h**2
    return (0.5 * (1.5 - a) ** 2, -math.copysign(1.5 - a, r) / h) if a < 1.5 else (0.0, 0.0)


BASIS = {"gimp": _gimp, "linear": _linear, "bspline2": _bspline2}


def elastic(E, nu, nd):
    K, G, n = E / 3.0 / (1.0 - 2.0 * nu), E / 2.0 / (1.0 + nu), nd
    D = np.zeros((3 * (nd - 1),) * 2)
    D[:n, :n] = K - 2.0 / 3.0 * G
    D[range(n), range(n)] = K + 4.0 / 3.0 * G
    D[range(n, len(D)), range(n, len(D))] = G
    return D


class MixedStep:
    """X: positions (N, nd); lp: half the particle's side; wet: N flags; E: a number or N. `held(node)` gives nd
    numbers, 0 on a held component. Nodes are counted from the origin in cells of h."""

    def __init__(self, X, h, lp, basis, wet, E, nu=0.2, rho=2.0, Kf=2.2e6, n=0.3, k=1e-4, a0=0.25, cutoff=5e-2,
                 held=None):
        X = np.asarray(X, float)
        N, nd = X.shape
        nv = 3 * (nd - 1)
        self.N, self.nd, self.nv = N, nd, nv
        self.wet = wet = np.asarray(wet, bool)
        V = np.full(N, (2.0 * lp) ** nd)
        self.m = m = rho * V
        E = np.broadcast_to(np.asarray(E, float), (N,))
        shape = BASIS[basis]
        ids, entries = {}, []
        for p in range(N):
            axes = [[(i,) + shape(x - i * h, h, lp) for i in range(math.floor(x / h) - 1, math.floor(x / h) + 3)]
                    for x in X[p]]
            for t in itertools.product(*axes):
                w = math.prod(q[1] for q in t)
                if w > 0.0:
                    g = [t[d][2] * math.prod(t[e][1] for e in range(nd) if e != d) for d in range(nd)]
                    entries.append((p, ids.setdefault(tuple(q[0] for q in t), len(ids)), w, g))
        W, g = np.zeros((N, len(ids))), np.zeros((N, len(ids), nd))
        for p, a, w, dw in entries:
            W[p, a], g[p, a] = w, dw
        raw, raw_g = W, g

        def drop(on, W, g):
            """the weights of the kept nodes; a particle that lost one gets the sum 1 again"""
            lost = (W[:, ~on] > 0.0).any(1)
            W, g = W[:, on], g[:, on]
            s, ds = np.where(lost, W.sum(1), 1.0)[:, None], np.where(lost[:, None], g.sum(1), 0.0)
            W = W / s
            return W, (g - W[:, :, None] * ds[:, None, :]) / s[:, :, None]

        active = W.T @ m > cutoff * m.max()
        self.nodes = [i for i, on in zip(ids, active) if on]
        W, g = drop(active, W, g) if wet.any() else (W[:, active], g[:, active])      # a dry model keeps its weights
        self.W, self.na = W, W.shape[1]
        self.M = np.repeat(W.T @ m, nd)
        self.free = np.ones((self.na, nd)) if held is None else np.array([held(i) for i in self.nodes], float)
        self.free = self.free.ravel()
        B = np.zeros((N, nv, self.na * nd))
        for d in range(nd):
            B[:, d, d::nd] = g[:, :, d]
        for j, (a, b) in enumerate([(0, 1)] if nd == 2 else [(0, 1), (1, 2), (0, 2)]):
            B[:, nd + j, a::nd], B[:, nd + j, b::nd] = g[:, :, b], g[:, :, a]
        D = np.array([elastic(E[p], nu, nd) for p in range(N)])
        self.BV = np.einsum("p,pva->pva", V, B).reshape(N * nv, -1)          # inner force = BV' sigma'
        self.DB = np.einsum("pvw,pwa->pva", D, B).reshape(N * nv, -1)        # d sigma' = dt DB v
        self.nw = int(wet.sum())
        if self.nw:
            P, gP = drop(raw[wet].T @ m[wet] > cutoff * m.max(), raw[wet], raw_g[wet])
            Vw = V[wet]

            def laplace(c):
                return np.einsum("p,pad,pbd->ab", Vw * c, gP, gP)

            self.P, self.PV = P, P.T * Vw
            self.Mp = self.PV @ P
            if np.linalg.cond(self.Mp) > 1e10:                    # the program refuses such a step too
                raise np.linalg.LinAlgError("the pressure projection is singular: too few two-phase particles")
            self.S = n / Kf * self.Mp + laplace(a0 * h * h / D[wet][:, 0, 0])
            self.H = laplace(np.full(self.nw, k))
            self.Q = np.einsum("p,pad,pb->adb", Vw, g[wet], P).reshape(self.na * nd, -1)

    def usl(self, rule):
        """the particles that take the strain from v1"""
        if rule == "near" and self.nw:
            return self.wet | (self.W[:, (self.W[self.wet] > 0.0).any(0)] > 0.0).any(1)
        return {"v1": np.ones(self.N, bool), "v2": np.zeros(self.N, bool)}.get(rule, self.wet)

    def pencil(self):
        """the drained pencil, 2 over the largest frequency of the lumped mass and the drained stiffness"""
        f = self.free > 0.0
        q = 1.0 / np.sqrt(self.M[f])
        K = (self.BV.T @ self.DB)[np.ix_(f, f)]
        return 2.0 / math.sqrt(np.linalg.eigvalsh(q[:, None] * K * q)[-1])

    def step(self, dt, rule, v, sig, p, flip=1.0):
        """v (N nd, c), sig (N nv, c), p (wet particles, c) for c states at a time -> the same after one step"""
        N, nd, na, c, W = self.N, self.nd, self.na, v.shape[1], self.W
        f = self.free[:, None]

        def to_grid(q):
            return np.einsum("pa,p,pdc->adc", W, self.m, q.reshape(N, nd, c)).reshape(na * nd, c) / self.M[:, None]

        def to_particles(q):
            return np.einsum("pa,adc->pdc", W, q.reshape(na, nd, c)).reshape(N * nd, c)

        vh = to_grid(v)
        v1, p1 = (vh - dt * (self.BV.T @ sig) / self.M[:, None]) * f, p
        if self.nw:
            ph = np.linalg.solve(self.Mp, self.PV @ p)
            MQ = f * self.Q / self.M[:, None]
            pg = np.linalg.solve(self.S + dt * self.H + dt * dt * self.Q.T @ MQ, self.S @ ph - dt * self.Q.T @ v1)
            v1, p1 = v1 + dt * MQ @ pg, p + self.P @ (pg - ph)
        vn = flip * (v + to_particles(v1 - vh)) + (1.0 - flip) * to_particles(v1)
        v2 = to_grid(vn) * f
        usl = np.repeat(self.usl(rule), self.nv)[:, None]
        return vn, sig + dt * np.where(usl, self.DB @ v1, self.DB @ v2), p1

    def matrix(self, dt, rule, flip=1.0):
        n = np.cumsum([self.N * self.nd, self.N * self.nv, self.nw])
        unit = np.eye(n[-1])
        return np.vstack(self.step(dt, rule, unit[:n[0]], unit[n[0]:n[1]], unit[n[1]:], flip))

    def growth(self, f, rule, flip=1.0):
        """largest |eigenvalue| of the step at f x the drained pencil"""
        return float(np.abs(np.linalg.eigvals(self.matrix(f * self.pencil(), rule, flip))).max())


def lattice(cells, h, off=None, ppc=2):
    """particles of a block of `cells` cells per axis, moved by `off` cells"""
    axes = [(np.arange(c * ppc) + 0.5) * h / ppc for c in cells]
    X = np.array(list(itertools.product(*axes)))
    return X if off is None else X + np.asarray(off, float) * h


def column(nd, cells, wet_cells, basis="gimp", h=0.1, E=(4e4, 4e4), wet_below=True, held=True, width=2, **kw):
    """`width` cells wide and `cells` high, the lower (or upper) `wet_cells` two-phase. E: (wet, dry). `held`: the
    sides on rollers and the base fixed (not for bspline2)."""
    X = lattice([width] * (nd - 1) + [cells], h)
    wet = X[:, -1] < wet_cells * h if wet_below else X[:, -1] > (cells - wet_cells) * h

    def rollers(i):
        return [0.0 if i[-1] <= 0 or (d < nd - 1 and (i[d] <= 0 or i[d] >= width)) else 1.0 for d in range(nd)]

    return MixedStep(X, h, h / 4.0, basis, wet, np.where(wet, *E), held=rollers if held else None, **kw)


def random_block(rng):
    """a block of any basis, size, place in the grid, split, stiffness, water and FLIP share -> (MixedStep, flip, text)"""
    basis, h = rng.choice(("gimp", "linear", "bspline2")), 0.1
    cells = [rng.randint(2, 3), rng.randint(3, 7)]
    if rng.random() < 0.5:
        cells.reverse()
    off = [0.0, 0.0] if rng.random() < 0.3 else [rng.uniform(-0.5, 0.5) for _ in cells]
    X = lattice(cells, h, off)
    ax = rng.randint(0, 1)
    wet = (X[:, ax] / h - off[ax] < rng.randint(1, cells[ax] - 1)) ^ (rng.random() < 0.5)
    E = np.where(wet, 4e4 * 10 ** rng.uniform(-1, 1), 4e4 * 10 ** rng.uniform(-1, 1))
    k, Kf = 10 ** rng.uniform(-6, -2), 10 ** rng.uniform(3.5, 6.5)
    flip = 1.0 if rng.random() < 0.5 else rng.random()
    s = MixedStep(X, h, h / 4.0, basis, wet, E, nu=rng.choice((0.0, 0.2, 0.45)), Kf=Kf, k=k)
    return s, flip, "%s %s cells, %d of %d wet" % (basis, cells, wet.sum(), len(X))


def _main(argv):
    if argv:
        import random
        rng, n = random.Random(int(argv[1]) if len(argv) > 1 else 1), int(argv[0])
        found = {(r, f): [] for r in RULES for f in (0.2, 0.499, 0.707)}
        for _ in range(n):
            try:
                s, flip, text = random_block(rng)
                for r, f in found:
                    found[r, f].append((s.growth(f, r, flip), text))
            except np.linalg.LinAlgError:
                continue
        for (r, f), g in found.items():
            print("%-6s %.3f of the pencil: %3d of %d blocks grow, the most %.5f per step (%s)" % (
                r, f, sum(q[0] > 1.0 + 2e-6 for q in g), len(g), *max(g)))
        return
    print("growth per step; dry on wet, 2 cells wide, held sides and base, E 40 MPa, k 1e-4")
    print("%-26s %6s" % ("", "dt/pc") + "".join("%10s" % r for r in RULES))
    for nd, cells, wet, basis, held in ((2, 4, 2, "gimp", True), (2, 4, 2, "linear", True), (2, 14, 2, "gimp", True),
                                        (3, 4, 2, "gimp", True), (2, 6, 3, "bspline2", False)):
        s = column(nd, cells, wet, basis, held=held, width=3 if basis == "bspline2" else 2)
        for f in (0.05, 0.1, 0.25, 0.499, 0.7) if cells == 4 and nd == 2 and basis == "gimp" else (0.499,):
            print("%dD %-8s %2d wet %2d dry %s %6.3f" % (nd, basis, wet, cells - wet, "    " if held else "free", f)
                  + "".join("%10.6f" % s.growth(f, r) for r in RULES))


if __name__ == "__main__":
    import sys
    _main(sys.argv[1:])
