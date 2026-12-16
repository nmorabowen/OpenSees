"""R5: how much softer is ppc-2 particle quadrature than stdBrick's 2x2x2 Gauss? (WP-232n, 232n-V)

Risk R5 of `tests/mpm_seam_verification_plan.md`, measured before any seam number. N5b' / N5c'
compare an MPM pile run against a pure-FE run at the SAME h (`stdBrick` on the MPM lattice), so
whatever separates the two soils' stiffness is charged to the band (10 % head displacement, 15 %
moment) before the seam has done anything.

The equivalence used. At its first quasi-static step from rest, mode-A MPM under the `linear`
basis with ppc 2 assembles, for every cell, the trilinear hex stiffness integrated by 8 points at
the cell's 1/4 and 3/4 points (natural coordinates xi = +-1/2), each weighted V_p = h^3/8: the
particles ARE the quadrature (interface D1.6 with F = I, sigma = 0, every node of the soil block
active; the one empty layer above z = 0 carries no mass, so it adds no node). stdBrick integrates
the same trilinear field with xi = +-1/sqrt(3). Both use the same lattice, the same BCs, the same
penalty ties (weights 1/4 on the four nodes of a z-plane around a cell-centre line) and the same
3D Timoshenko pile. So the two linear solves below differ ONLY in the quadrature, and their ratio
is the part of an N5b' / N5c' miss that the seam cannot be blamed for.

What it does not capture: MPM's finite-strain update (here u/h ~ 1e-3, so O(1e-3)), and the
hypo kernel's O(strain) departure from linear elasticity (same order). Both are far below the
numbers this prints.

Geometry: the plan's N5b' (D = 1, L_p = 5, E_p = 3e7, nu_p = 0.2, A_v = 0.9 A; soil E_s = 5e4,
nu_s = 0.3; box half-width W = n_x h / 2 with n_x = 2 round(5/h) + 1, depth 10; rollers on the
sides, the base fixed; H = 100 in +x at the head; pile nodes on every grid z-plane from 0 to
-5; tie K = 1e3 E_s h on translations; head twist fixed (N5b'), head rotations fixed (N5c')).

    python3.12 tests/mpm_seam_r5_softness.py            # h = 1, 1/2, 1/3 (r3 takes ~1-3 min)
    python3.12 tests/mpm_seam_r5_softness.py --rungs 1  # r1 only
"""
from __future__ import annotations

import argparse
import json
import math
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

D_PILE, L_PILE = 1.0, 5.0
E_P, NU_P = 3.0e7, 0.2
E_S, NU_S = 5.0e4, 0.3
DEPTH = 10.0
H_LOAD = 100.0
ALPHA_TIE = 1.0e3


def elastic_D(E, nu):
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    D = np.zeros((6, 6))
    D[:3, :3] = lam
    D[np.arange(3), np.arange(3)] = lam + 2 * mu
    D[np.arange(3, 6), np.arange(3, 6)] = mu
    return D


# corner order: x fastest, then y, then z (natural -1/+1)
CORNERS = np.array([[i, j, k] for k in (-1, 1) for j in (-1, 1) for i in (-1, 1)], dtype=float)


def hex8_stiffness(h, D, a):
    """Trilinear cube of side h, 2x2x2 rule at natural +-a, weights 1 (det J = (h/2)^3)."""
    Ke = np.zeros((24, 24))
    detJ = (h / 2) ** 3
    for q in CORNERS * a:
        dN = np.zeros((8, 3))
        for n, c in enumerate(CORNERS):
            f = 1 + c * q
            dN[n, 0] = c[0] * f[1] * f[2] / 8 * (2 / h)
            dN[n, 1] = c[1] * f[0] * f[2] / 8 * (2 / h)
            dN[n, 2] = c[2] * f[0] * f[1] / 8 * (2 / h)
        B = np.zeros((6, 24))
        for n in range(8):
            gx, gy, gz = dN[n]
            B[:, 3 * n:3 * n + 3] = [[gx, 0, 0], [0, gy, 0], [0, 0, gz],
                                    [gy, gx, 0], [0, gz, gy], [gz, 0, gx]]
        Ke += B.T @ D @ B * detJ
    return Ke


def timoshenko_plane(E, I, G, Av, L):
    """[w1, th1, w2, th2], th = dw/ds in the Euler-Bernoulli limit (s along the element)."""
    phi = 12 * E * I / (G * Av * L * L)
    c = E * I / ((1 + phi) * L ** 3)
    return c * np.array([[12, 6 * L, -12, 6 * L],
                         [6 * L, (4 + phi) * L * L, -6 * L, (2 - phi) * L * L],
                         [-12, -6 * L, 12, -6 * L],
                         [6 * L, (2 - phi) * L * L, -6 * L, (4 + phi) * L * L]])


def solve(h, rule, head):
    a = 0.5 if rule == "particle" else 1.0 / math.sqrt(3.0)
    nx = 2 * int(round(5.0 / h)) + 1
    W = nx * h / 2
    nz = int(round(DEPTH / h))
    nnx, nnz = nx + 1, nz + 1
    nn = nnx * nnx * nnz

    def nid(i, j, k):
        return i + nnx * (j + nnx * k)

    # soil
    Ke = hex8_stiffness(h, elastic_D(E_S, NU_S), a)
    ei, ej, ek = np.meshgrid(np.arange(nx), np.arange(nx), np.arange(nz), indexing="ij")
    ei, ej, ek = ei.ravel(), ej.ravel(), ek.ravel()
    conn = np.stack([nid(ei + (c[0] > 0), ej + (c[1] > 0), ek + (c[2] > 0)) for c in CORNERS], 1)
    edofs = (3 * conn[:, :, None] + np.arange(3)[None, None, :]).reshape(len(ei), 24)
    rows = np.repeat(edofs, 24, axis=1).ravel()
    cols = np.tile(edofs, (1, 24)).ravel()
    vals = np.tile(Ke.ravel(), len(ei))
    # pile: nodes on every z-plane from z = 0 (k = nz) down to z = -L_p
    npile = int(round(L_PILE / h)) + 1
    kz = [nz - m for m in range(npile)]                  # head first
    base = 3 * nn
    ndof = base + 6 * npile
    A = math.pi * D_PILE ** 2 / 4
    I = math.pi * D_PILE ** 4 / 64
    J = math.pi * D_PILE ** 4 / 32
    G = E_P / (2 * (1 + NU_P))
    Av = 0.9 * A
    kb = timoshenko_plane(E_P, I, G, Av, h)
    extra_r, extra_c, extra_v = [], [], []

    def add(dofs, k):
        for i_, I_ in enumerate(dofs):
            for j_, J_ in enumerate(dofs):
                if k[i_, j_] != 0.0:
                    extra_r.append(I_); extra_c.append(J_); extra_v.append(k[i_, j_])

    def pd(m, c):
        return base + 6 * m + c

    elems = []
    for m in range(npile - 1):            # element from the lower node (m+1) to the upper (m)
        lo, up = m + 1, m
        # x-bending: w = u_x, th = th_y
        add([pd(lo, 0), pd(lo, 4), pd(up, 0), pd(up, 4)], kb)
        # y-bending: w = u_y, th = -th_x  -> sign flip on the rotation dofs
        S = np.diag([1, -1, 1, -1])
        add([pd(lo, 1), pd(lo, 3), pd(up, 1), pd(up, 3)], S @ kb @ S)
        ka = E_P * A / h * np.array([[1, -1], [-1, 1]])
        add([pd(lo, 2), pd(up, 2)], ka)
        kt = G * J / h * np.array([[1, -1], [-1, 1]])
        add([pd(lo, 5), pd(up, 5)], kt)
        elems.append((lo, up))
    # ties: cell-centre line x = y = 0 -> the four nodes at (+-h/2, +-h/2)
    c_i = nx // 2                          # nodes c_i, c_i + 1 straddle 0
    Kt = ALPHA_TIE * E_S * h
    for m, k in enumerate(kz):
        hosts = [nid(c_i + di, c_i + dj, k) for dj in (0, 1) for di in (0, 1)]
        for d in range(3):
            dofs = [pd(m, d)] + [3 * n + d for n in hosts]
            c = np.array([1.0, -0.25, -0.25, -0.25, -0.25])
            add(dofs, Kt * np.outer(c, c))
    K = sp.coo_matrix((np.r_[vals, extra_v], (np.r_[rows, extra_r], np.r_[cols, extra_c])),
                      shape=(ndof, ndof)).tocsc()
    # BCs
    fixed = np.zeros(ndof, dtype=bool)
    ii, jj, kk = np.meshgrid(np.arange(nnx), np.arange(nnx), np.arange(nnz), indexing="ij")
    ii, jj, kk = ii.ravel(), jj.ravel(), kk.ravel()
    ids = nid(ii, jj, kk)
    fixed[3 * ids[(ii == 0) | (ii == nx)] + 0] = True
    fixed[3 * ids[(jj == 0) | (jj == nx)] + 1] = True
    zb = ids[kk == 0]
    for d in range(3):
        fixed[3 * zb + d] = True
    fixed[pd(0, 5)] = True                                # head twist (N-K10)
    if head == "fixed":
        fixed[pd(0, 3)] = fixed[pd(0, 4)] = True
    f = np.zeros(ndof)
    f[pd(0, 0)] = H_LOAD
    free = np.nonzero(~fixed)[0]
    Kf = K[free][:, free]
    t0 = time.time()
    u = np.zeros(ndof)
    u[free] = spla.spsolve(Kf, f[free], permc_spec="MMD_AT_PLUS_A")
    ts = time.time() - t0
    # moments at element ends
    Mmax, Mhead = 0.0, None
    for e, (lo, up) in enumerate(elems):
        ux = u[[pd(lo, 0), pd(lo, 4), pd(up, 0), pd(up, 4)]]
        S = np.diag([1, -1, 1, -1])
        uy = S @ u[[pd(lo, 1), pd(lo, 3), pd(up, 1), pd(up, 3)]]
        fx, fy = kb @ ux, kb @ uy
        Mmax = max(Mmax, abs(fx[1]), abs(fx[3]), abs(fy[1]), abs(fy[3]))
        if up == 0:
            Mhead = max(abs(fx[3]), abs(fy[3]))
    return {"h": h, "rule": rule, "head": head, "nx": nx, "W": W, "ndof": int(len(free)),
            "u_head": float(u[pd(0, 0)]), "M_max": float(Mmax), "M_head": float(Mhead),
            "solve_s": ts}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--rungs", type=int, default=3)
    ap.add_argument("--only", type=int, default=None, help="run one rung (1, 2 or 3)")
    ap.add_argument("--json", default=None)
    a = ap.parse_args(argv)
    hs = [1.0, 0.5, 1.0 / 3.0][:a.rungs]
    if a.only:
        hs = [[1.0, 0.5, 1.0 / 3.0][a.only - 1]]
    out = []
    print(f"{'head':6s} {'h':>6s} {'ndof':>7s} {'u_G':>11s} {'u_P':>11s} {'u_P/u_G-1':>10s} "
          f"{'M_G':>9s} {'M_P':>9s} {'M_P/M_G-1':>10s}")
    for head in ("free", "fixed"):
        for h in hs:
            g = solve(h, "gauss", head)
            p = solve(h, "particle", head)
            key = "M_max" if head == "free" else "M_head"
            du = p["u_head"] / g["u_head"] - 1
            dm = p[key] / g[key] - 1
            out.append({"head": head, "h": h, "gauss": g, "particle": p, "du": du, "dM": dm,
                        "moment": key})
            print(f"{head:6s} {h:6.4f} {g['ndof']:7d} {g['u_head']:11.5e} {p['u_head']:11.5e} "
                  f"{du:+10.4f} {g[key]:9.3f} {p[key]:9.3f} {dm:+10.4f}", flush=True)
    if a.json:
        with open(a.json, "w") as fh:
            json.dump(out, fh, indent=1)
    return out


if __name__ == "__main__":
    main()
