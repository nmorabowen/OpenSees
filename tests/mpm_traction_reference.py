"""A small-strain reference for a nodal surface load in assembled mode A (#1614), in numpy.

One linear elastic step of the MPM equations on the background grid: hat or uGIMP shape functions, the nodal loads
int N t dGamma, and the volumetric strain of every particle taken at its own place or at the centre of its cell
(`bar`, the small-strain limit of `mpm antiLocking fbar`). Written from these equations; nothing here comes from
SRC/. test_ladruno_mpm_traction_fbar.py compares the driver with it.
"""
from __future__ import annotations

import itertools

import numpy as np

SHEAR = {2: [(0, 1)], 3: [(0, 1), (1, 2), (2, 0)]}       # the order of `mpm particleData sig`


def axis(basis, x, h, lp, n):
    """[(node, S, dS/dx)] on one axis; the nodes -1 and n + 1 lie outside the grid and stay free."""
    out = []
    for i in range(-1, n + 2):
        r = x - i * h
        a, s = abs(r), np.sign(r)
        if basis == "linear":
            c = min(int(np.floor(x / h)), n - 1)
            if i not in (c, c + 1):
                continue
            S, d = 1 - a / h, (-1 / h if i == c else 1 / h)
        elif a < lp:
            S, d = 1 - (r * r + lp * lp) / (2 * h * lp), -r / (h * lp)
        elif a < h - lp:
            S, d = 1 - a / h, -s / h
        elif a < h + lp:
            t = h + lp - a
            S, d = t * t / (4 * h * lp), -s * t / (2 * h * lp)
        else:
            continue
        out.append((i, S, d))
    return out


def hat(xa, h, lo, hi):
    """int_lo^hi of the hat function of the node at xa: the midpoint rule on its straight parts, which is exact."""
    a, b = max(lo, xa - h), min(hi, xa + h)
    if b <= a:
        return 0.0
    br = sorted({a, b, min(max(xa, a), b)})
    return sum((q - p) * (1 - abs((p + q) / 2 - xa) / h) for p, q in zip(br, br[1:]))


def solve(nd, n, h, ppc, E, nu, basis, bar, load, fixed, body, offset):
    """The stress of every particle after one step: {centre: sig}, in the component order of `mpm particleData sig`.

    n, body: cells of the grid and of the block; offset: the block's shift; load: {node ijk: force};
    fixed(ijk, component) -> bool."""
    lam, G = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
    sh = SHEAR[nd]
    nv = nd + len(sh)
    D = np.zeros((nv, nv))
    D[:nd, :nd] = lam
    D[range(nd), range(nd)] += 2 * G
    D[range(nd, nv), range(nd, nv)] = G
    V, lp = (h / ppc) ** nd, h / (2 * ppc)
    dof, rows = {}, []
    points = [tuple((c + (q + .5) / ppc) * h + o for c, q, o in zip(cc, qq, offset))
              for cc in itertools.product(*map(range, body)) for qq in itertools.product(range(ppc), repeat=nd)]
    for x in points:
        B = {}

        def col(node, a):
            return B.setdefault((node, a), np.zeros(nv))

        for c in itertools.product(*[axis(basis, x[d], h, lp, n[d]) for d in range(nd)]):
            node = tuple(k[0] for k in c)
            g = [np.prod([c[e][2 if e == d else 1] for e in range(nd)]) for d in range(nd)]
            for a in range(nd):
                col(node, a)[a] += g[a]
                for k, (p, q) in enumerate(sh):
                    if a == p:
                        col(node, a)[nd + k] += g[q]
                    if a == q:
                        col(node, a)[nd + k] += g[p]
                if bar:
                    col(node, a)[:nd] -= g[a] / nd
        if bar:                                          # + the trace at the centre of the cell, from its corners
            cell = [min(int(np.floor(x[d] / h)), n[d] - 1) for d in range(nd)]
            for s in itertools.product((0, 1), repeat=nd):
                for a in range(nd):
                    col(tuple(c + q for c, q in zip(cell, s)), a)[:nd] += (1 if s[a] else -1) / (2 ** (nd - 1) * h) / nd
        rows.append((np.array([dof.setdefault(k, len(dof)) for k in B]), np.array(list(B.values())).T))
    K, f = np.zeros((len(dof), len(dof))), np.zeros(len(dof))
    for i, B in rows:
        K[np.ix_(i, i)] += V * B.T @ D @ B
    for node, q in load.items():
        for a in range(nd):
            f[dof[(tuple(node), a)]] += q[a]
    free = np.array([not fixed(*k) for k in dof])
    u = np.zeros(len(dof))
    u[free] = np.linalg.solve(K[np.ix_(free, free)], f[free])
    return {tuple(np.round(x, 9)): D @ B @ u[i] for x, (i, B) in zip(points, rows)}
