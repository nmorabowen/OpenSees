"""WP-318, Amendment 4: how much of T8's difference is the moving geometry. A diagnosis, not a gate.

T8 compares MPM, whose particles move, with a finite element slope that keeps its original geometry. This script
compares like with like, by the rule of tests/mpm_slope_collapse.py (section 1 of
Ladruno_implementation/318_mpm_modea_tangent.md):

  original geometry   the stored finite element curves, against MPM with E x 1000. The displacements at collapse are
                      then 1000 times smaller, so nothing moves; the collapse load does not depend on E.
  moving geometry     the finite element model of this file, against MPM as T8 runs it.

The model of this file is the mesh, the load and the W of `mpm_slope_collapse.fe_curve`, with 4-node elements (2 x 2
Gauss points) that have the kinematics of the MPM point instead of small strain: section 2.1 of the brief (midpoint hypo
update, polar rotation, F-bar with its work-conjugate force, von Mises on the Cauchy stress) and the matrix of 2.2. Each
step starts from the moved nodes. A particle and a Gauss point then differ in two things only: where the points are, and
what happens at the edge of the body. With stiffness=1000 it also gives the original geometry, which ties it to the
stored curves.

    python tests/mpm_slope_collapse_moving.py --cells 8 16 32        # the table; about 10 minutes per curve at 32
    python tests/mpm_slope_collapse_moving.py --cells 8 --rows mpm-original --basis bspline2 --no-fbar
    python tests/mpm_slope_collapse_moving.py --check                # tests/test_mpm_slope_collapse_moving.py
"""
from __future__ import annotations

import argparse
import math
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mpm_slope_collapse as C  # noqa: E402

I2 = np.eye(2)
STIFF = 1000.0                                    # the factor on E that leaves the geometry where it was
FINE = (1.25, 0.2)                # with it the curve bends sharply: steps of 0.002 from lambda = 1.25 on


def _t(A):
    return np.swapaxes(A, -1, -2)


def _polar(F):
    """The rotations of F = V R, one per 2 x 2 matrix, in closed form."""
    a, b = F[:, 0, 0] + F[:, 1, 1], F[:, 1, 0] - F[:, 0, 1]
    n = np.hypot(a, b)
    return _pack(a / n, -b / n, b / n, a / n)


def _pack(xx, xy, yx, yy):
    return np.stack([np.stack([xx, xy], -1), np.stack([yx, yy], -1)], -2)


class MovingSlope:
    """The slope with r elements over H, its nodes and Gauss points at the last accepted step."""

    def __init__(self, r, stiffness=1.0, yield_on="cauchy"):
        """yield_on: "cauchy", as the MPM point, or "kirchhoff" (the stress times det F), as a logarithmic-strain
        element with the same material."""
        h, c_u, gamma = 10.0 / r, 50.0, 20.0
        nx, ny = round(40.0 / h), round(15.0 / h)
        self.r, self.yield_on = r, yield_on
        self.E, self.nu, self.sy = stiffness * 1000.0 * c_u, 0.3, math.sqrt(3.0) * c_u

        def nid(i, j):
            return j + (ny + 1) * i

        self.X = np.array([[i * h, C.surface(i * h) * j / ny] for i in range(nx + 1) for j in range(ny + 1)])
        self.con = np.array([[nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)]
                             for i in range(nx) for j in range(ny)])
        fixed = np.zeros((len(self.X), 2), bool)
        for i in range(nx + 1):
            for j in range(ny + 1):
                fixed[nid(i, j)] = i in (0, nx) or j == 0, j == 0
        self.free = np.where(~fixed.reshape(-1))[0]
        self.crest = nid(round(15.0 / h), ny)
        q = 1.0 / math.sqrt(3.0)
        gauss = [(-q, -q), (q, -q), (q, q), (-q, q)]
        self.dN = np.array([[[-(1 - u), -(1 - s)], [1 - u, -(1 + s)], [1 + u, 1 + s], [-(1 + u), 1 - s]]
                            for s, u in gauss]) / 4
        self.dNc = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]]) / 4.0
        N = np.array([[(1 - s) * (1 - u), (1 + s) * (1 - u), (1 + s) * (1 + u), (1 - s) * (1 + u)]
                      for s, u in gauss]) / 4
        V0 = np.linalg.det(np.einsum("eai,gak->egik", self.X[self.con], self.dN))
        self.load, self.weight = np.zeros_like(self.X), np.zeros(len(self.X))
        for a in range(4):                        # each element's weight in equal parts, as in the reference
            np.add.at(self.load[:, 1], self.con[:, a], -gamma * V0.sum(1) / 4)
            np.add.at(self.weight, self.con[:, a], V0 @ N[:, a])
        n = V0.size
        self.V0, self.x = V0.reshape(-1), self.X.copy()
        self.F, self.s = np.tile(I2, (n, 1, 1)), np.zeros((n, 4))      # s: the unrotated stress xx, yy, zz, xy
        dof = (2 * self.con[:, :, None] + np.arange(2)).reshape(-1, 8)
        self.pos = -np.ones(2 * len(self.X), int)
        self.pos[self.free] = np.arange(len(self.free))
        self.rows = self.pos[np.repeat(dof, 8, 1).reshape(-1)]
        self.cols = self.pos[np.tile(dof, (1, 8)).reshape(-1)]

    def gradients(self):
        """Per Gauss point (4 in a row per element): the gradients at the point and at the element's centre, both in the
        configuration at the start of the step."""
        x = self.x[self.con]
        g = np.einsum("gak,egkj->egaj", self.dN, np.linalg.inv(np.einsum("eai,gak->egik", x, self.dN)))
        c = np.einsum("ak,ekj->eaj", self.dNc, np.linalg.inv(np.einsum("eai,ak->eik", x, self.dNc)))
        return g.reshape(-1, 4, 2), np.repeat(c, 4, 0)

    def _von_mises(self, de, sy):
        """Radial return in plane strain, no hardening: the stress and its matrix (xx, yy, xy; engineering shear)."""
        G, K = self.E / 2 / (1 + self.nu), self.E / 3 / (1 - 2 * self.nu)
        tr = de[:, 0] + de[:, 1]
        mean = self.s[:, :3].sum(1) / 3
        s = self.s + 2 * G * np.stack([de[:, 0] - tr / 3, de[:, 1] - tr / 3, -tr / 3, 0.5 * de[:, 2]], 1)
        s[:, :3] -= mean[:, None]
        norm = np.sqrt((s[:, :3] ** 2).sum(1) + 2 * s[:, 3] ** 2)
        q = math.sqrt(1.5) * norm
        plastic = q > sy
        b = np.where(plastic, sy / np.maximum(q, 1e-30), 1.0)
        out = s * b[:, None]
        out[:, :3] += (mean + K * tr)[:, None]
        n = np.where(plastic[:, None], s / np.maximum(norm, 1e-30)[:, None], 0.0)[:, [0, 1, 3]]
        dev = np.array([[2 / 3, -1 / 3, 0], [-1 / 3, 2 / 3, 0], [0, 0, 0.5]])
        vol = np.array([[1.0, 1, 0], [1, 1, 0], [0, 0, 0]])
        D = 2 * G * b[:, None, None] * (dev - np.einsum("ni,nj->nij", n, n)) + K * vol
        return out, D

    def points(self, u, g0, gc, matrix=True):
        """Section 2.1 and 2.2 at every Gauss point for the step's nodal displacements u: the force f[n, a, i], the
        matrix K[n, a, i, b, k] (None without `matrix`) and the new (F, s). None if a point turns inside out."""
        ue = np.repeat(u[self.con], 4, 0)
        Fr, Fc = (I2 + np.einsum("nai,naK->niK", ue, g) for g in (g0, gc))
        Jr, Jc = np.linalg.det(Fr), np.linalg.det(Fc)
        if min(Jr.min(), Jc.min()) <= 0.0:
            return None
        Fn, F1 = self.F, np.sqrt(Jc / Jr)[:, None, None] * Fr @ self.F
        Fm = 0.5 * (Fn + F1)
        G = (F1 - Fn) @ np.linalg.inv(Fm)
        e, Rm, R1, J1 = 0.5 * (G + _t(G)), _polar(Fm), _polar(F1), np.linalg.det(F1)
        eh = _t(Rm) @ e @ Rm
        s, D = self._von_mises(np.stack([eh[:, 0, 0], eh[:, 1, 1], 2 * eh[:, 0, 1]], 1),
                               self.sy / J1 if self.yield_on == "kirchhoff" else np.full(len(J1), self.sy))
        sig, V = R1 @ _pack(s[:, 0], s[:, 3], s[:, 3], s[:, 1]) @ _t(R1), J1 * self.V0
        g = np.einsum("naK,nKj->naj", g0, np.linalg.inv(Fr))
        gh = np.einsum("naK,nKj->naj", gc, np.linalg.inv(Fc))
        p, d = 0.5 * (sig[:, 0, 0] + sig[:, 1, 1]), gh - g
        f = V[:, None, None] * (np.einsum("nij,naj->nai", sig, g) + p[:, None, None] * d)
        if not matrix:
            return f, None, (F1, s)
        S = np.zeros((len(V), 2, 2, 2, 2))
        V1 = F1 @ _t(R1)
        trm, tr1 = (np.trace(A, axis1=1, axis2=2)[:, None, None] for A in (Fm @ _t(Rm), V1))
        for k in range(2):
            for l in range(2):  # noqa: E741
                L = np.zeros((2, 2))
                L[k, l] = 1.0
                dG = (I2 - 0.5 * G) @ L @ (I2 + 0.5 * G)
                A, B = L @ F1 @ _t(Rm), L @ V1
                Om, O1 = 0.5 * (A - _t(A)) / trm, (B - _t(B)) / tr1
                de = _t(Rm) @ (0.5 * (dG + _t(dG)) + e @ Om - Om @ e) @ Rm
                ds = np.einsum("nij,nj->ni", D, np.stack([de[:, 0, 0], de[:, 1, 1], 2 * de[:, 0, 1]], 1))
                S[:, :, :, k, l] = R1 @ _pack(ds[:, 0], ds[:, 2], ds[:, 2], ds[:, 1]) @ _t(R1) + O1 @ sig - sig @ O1
        A = S + np.einsum("nij,kl->nijkl", sig, I2) - np.einsum("nil,jk->nijkl", sig, I2)
        c, q = 0.5 * np.einsum("nijmm->nij", S), 0.5 * np.einsum("nmmkl->nkl", S)
        row = (np.einsum("nkl,nbl->nbk", q, g) + 0.5 * np.einsum("nmm->n", q)[:, None, None] * d
               + p[:, None, None] * gh)
        K = np.einsum("naj,nijkl,nbl->naibk", g, A, g, optimize=True)
        K += np.einsum("nij,naj,nbk->naibk", c + sig, g, d, optimize=True) + np.einsum("nai,nbk->naibk", d, row)
        K += np.einsum("n,nak,nbi->naibk", p, g, g, optimize=True)
        K -= np.einsum("n,nak,nbi->naibk", p, gh, gh, optimize=True)
        return f, V[:, None, None, None, None] * K, (F1, s)

    def assemble(self, u, g0, gc, matrix=True):
        """(internal force at the free unknowns, matrix, new state) or None."""
        out = self.points(u, g0, gc, matrix)
        if out is None:
            return None
        f, K, state = out
        R = np.zeros_like(self.X)
        np.add.at(R, self.con, f.reshape(-1, 4, 4, 2).sum(1))
        if matrix:
            ok = (self.rows >= 0) & (self.cols >= 0)
            K = sp.csc_matrix((K.reshape(-1, 4, 8, 8).sum(1).reshape(-1)[ok], (self.rows[ok], self.cols[ok])),
                              shape=(len(self.free),) * 2)
        return R.reshape(-1)[self.free], K, state

    def step(self, lam, dlam=0.0, du=None, tol=1e-3, iterations=25):
        """One step from the load factor `lam`: by the load `dlam`, or by the vertical displacement `du` of the crest
        edge with the load as an unknown. Returns the new load factor, or None (the state stays) without convergence."""
        g0, gc = self.gradients()
        u, P, crest = np.zeros_like(self.X), self.load.reshape(-1)[self.free], self.pos[2 * self.crest + 1]
        lam += dlam
        for it in range(iterations):
            out = self.assemble(u, g0, gc)
            if out is None:
                return None
            R, K, state = out
            res = lam * P - R
            if it and np.linalg.norm(res) <= tol * self.r / 8:
                self.x, (self.F, self.s) = self.x + u, state
                return lam
            lu = spl.splu(K, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.01, options=dict(SymmetricMode=True))
            a = lu.solve(res)
            if du is not None:
                b = lu.solve(P)
                dl = ((0.0 if it else du) - a[crest]) / b[crest]
                a, lam = a + dl * b, lam + dl
            u.reshape(-1)[self.free] += a
            if not np.isfinite(u).all() or np.abs(u).max() > 5.0:
                return None
        return None

    def settlement(self):
        return -float(self.weight @ (self.x - self.X)[:, 1]) / self.weight.sum()


def moving_curve(r, stiffness=1.0, yield_on="cauchy", ratio_end=6.0, growth=1.25, wall=1800.0):
    """(lambda, W, info), with the load control and the settlement control of `mpm_slope_collapse.fe_curve`."""
    t0, m, lam, W, x = time.time(), MovingSlope(r, stiffness, yield_on), [], [], 0.0
    for _ in range(22):                           # load control to lambda = 1.1
        x = m.step(x, dlam=0.05)
        if x is None:
            raise RuntimeError("the slope failed below lambda = 1.1")
        lam.append(x)
        W.append(m.settlement())
    c_el, du, failed = C.elastic_compliance(lam, W), -2.0e-4 / stiffness, 0
    while lam[-1] * c_el / W[-1] > 1.0 / ratio_end and time.time() - t0 < wall:
        v = m.step(x, du=du)
        if v is None:
            failed += 1
            du /= 2.0
            if abs(du) < 1e-7 / stiffness:
                break
            continue
        x = v
        lam.append(x)
        W.append(m.settlement())
        du *= growth
    return lam, W, dict(r=r, failed=failed, wall=time.time() - t0)


# --------------------------------------------------------------------------- #
#  The check of the element                                                    #
# --------------------------------------------------------------------------- #
def check(r=4, steps=26):
    """From a deformed state where part of the slope has yielded: (error of the assembled matrix against central
    differences, largest error of a Gauss point's force, and of its matrix, against section 2 of the brief as
    tests/mpm_modea_tangent_reference.py writes it, yielded points among those compared)."""
    import mpm_modea_tangent_reference as T
    m, lam = MovingSlope(r), 0.0
    for _ in range(steps):
        lam = m.step(lam, dlam=0.05)
    g0, gc = m.gradients()
    rng = np.random.default_rng(1)
    u, w = np.zeros_like(m.X), np.zeros_like(m.X)
    u.reshape(-1)[m.free] = 2e-2 * rng.normal(size=len(m.free))
    w.reshape(-1)[m.free] = rng.normal(size=len(m.free))
    e = 1e-6
    exact = m.assemble(u, g0, gc)[1] @ w.reshape(-1)[m.free]
    diff = (m.assemble(u + e * w, g0, gc, False)[0] - m.assemble(u - e * w, g0, gc, False)[0]) / (2 * e)
    f, K, _ = m.points(u, g0, gc)
    ue = np.repeat(u[m.con], 4, 0)
    force = matrix = 0.0
    yielded = 0
    for n in range(0, len(f), 7):
        sxx, syy, szz, sxy = m.s[n]
        p = (sxx + syy + szz) / 3                 # the state: a pressure, and the plastic strain behind the deviator
        dev = np.array([[sxx - p, sxy, 0.0], [sxy, syy - p, 0.0], [0.0, 0.0, szz - p]])
        mat = T.J2(m.E, m.nu, m.sy, -dev * (1 + m.nu) / m.E)
        P = T.Particle(2, np.repeat(g0[n][:, None, :], 2, 1), m.F[n], np.zeros(3), np.array([p, p, 0.0]), m.V0[n], mat,
                       [0, 1, 2, 3], gc[n])
        yielded += mat._trial(2, T._state(P, ue[n])["eps"])[4] > m.sy
        force = max(force, T.relerr(f[n], T.residual(P, ue[n])))
        matrix = max(matrix, T.relerr(K[n].reshape(8, 8), T.tangent_full(P, ue[n])))
    return float(np.abs(exact - diff).max() / np.abs(diff).max()), force, matrix, int(yielded)


# --------------------------------------------------------------------------- #
#  The table                                                                   #
# --------------------------------------------------------------------------- #
ROWS = ("fe-original", "mpm-original", "fe-moving", "mpm-moving", "element-original", "fe-logstrain")


def curve(row, r, basis="gimp", fbar=True, wall=1800.0):
    """(lambda, W) of one row of the table."""
    if row == "fe-original":
        return C.read_curves()[f"fe_r{r}"]
    if row in ("fe-moving", "element-original"):
        return moving_curve(r, STIFF if row == "element-original" else 1.0, wall=wall)[:2]
    from _testbed import ops
    if row == "fe-logstrain":
        return C.fe_curve(ops, r, "LadrunoQuad", ratio_end=6.0, wall=wall)[:2]
    import ladruno_mpm_modea_tangent_harness as M
    kw = dict(stiffness=STIFF, fine=FINE) if row == "mpm-original" else {}
    s = M.slope(ops, r, "full", wall=wall, stop_ratio=C.FLAT * C.ALPHA, basis=basis, fbar=fbar, **kw)
    return s["lam"], s["W"]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--cells", type=int, nargs="*", default=[])
    ap.add_argument("--rows", nargs="*", default=ROWS[:5], choices=ROWS)
    ap.add_argument("--basis", default="gimp", help="of the MPM rows")
    ap.add_argument("--no-fbar", action="store_true", help="in the MPM rows")
    ap.add_argument("--wall", type=float, default=1800.0, help="limit per curve [s]; a cut curve reads `not reached`")
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args(argv)
    if a.check:
        print("matrix against differences %.1e; Gauss points against the brief: force %.1e, matrix %.1e; "
              "%d of them yielded" % check())
    for r in a.cells:
        base = C.collapse_load(*C.read_curves()[f"fe_r{r}"])
        for row in a.rows:
            t0 = time.time()
            lam, W = curve(row, r, a.basis, not a.no_fbar, a.wall)
            l1, l2 = C.collapse_load(lam, W), C.collapse_load(lam, W, C.FLAT * C.ALPHA)
            text = ["not reached" if v is None else f"N_s {C.NS_PER_LAMBDA * v:.4f}" for v in (l1, l2)]
            more = "" if l1 is None else f" ({100 * (l1 / base - 1):+.2f} % of the stored finite element value)"
            print(f"{r:2d} cells  {row:17s} alpha {C.ALPHA}: {text[0]}{more}, alpha {C.FLAT * C.ALPHA:g}: {text[1]}, "
                  f"{time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
