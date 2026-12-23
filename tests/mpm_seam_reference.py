"""N0 oracle for the FE-MPM seam, mode A, tied coupling (WP-232n, 232n-V).

Written from `tests/mpm_seam_interface.md` (FROZEN 2026-12-16, @ b70b9f9b1) and the mode-A
interface it builds on (`tests/mpm_implicit_interface.md`, with its 232f amendments) ALONE. It
reads nothing under `SRC/` (worker rule 6). numpy only; the hypo increment is the 232b oracle
(`tests/hypo_incremental_reference.py`, itself written from the interface).

What it holds (seam interface section numbers in brackets):

* the seam weights at an FE node [2.3]: the 1D factors of `linear`, `gimp` (the FE node as a
  point, l_p = 0, which is the hat), `bspline2` and `bspline3`; the tensor product in support
  order (x fastest); zero weights dropped; the kept set by the mode-A mass cutoff
  (m_a > c_m max_p m_p, c_m = 5e-2); the 232f renormalisation N = S / sum_kept S;
* the tie [2.4-2.8]: the incremental gap g with the step-start g0, the carried slip s and the AL
  multiplier lambda, the traction t = K (s + g) + lambda, the force P = B^T t, the tangent
  K c c^T per tied component, and the commit (s <- s + g; AL: lambda <- lambda + K s);
* `-k auto` [2.9]: K = alpha * max over kept support nodes and tied components of the summed
  particle initial-stiffness diagonal V_p (B_a^T c0 B_a)_dd;
* `expected_from_seamcheck(record, ...)` [6.3]: the expected P and Kmat of every tie in a
  `mpm debug seamCheck <scale>` record, for the pytest harness;
* N0 (i) / (i-b): `n0_cases()`, one FE node on each basis's natural support, with and without
  one dropped node (ruling 7), on solid nodes and on 2D / 3D beam nodes;
* N0 (ii): `bar_newton()`, three load steps of a 2D strip (half CorotTruss/Truss, half MPM under
  `linear`) tied at one node, each step converged; the converged state after every step;
* `--selftest`: every worked example of [8] (A-G) to rel 1e-12, plus structural checks.

    python3.12 tests/mpm_seam_reference.py --selftest
    python3.12 tests/mpm_seam_reference.py --cases      # prints the N0 cases' expectations (json)
    python3.12 tests/mpm_seam_reference.py --bar        # prints N0 (ii)'s three converged steps

Conventions: lattice id = (i+1) + (n_x+3)((j+1) + (n_y+3)(k+1)) (ghost layer 1, [6.2]); element
DOFs = every DOF of the FE node, then ndm per kept grid node [2.2]; OpenSees sign (P is the
resisting force) [2.5]. Voigt plane strain [xx, yy, xy], engineering shear for strain, tensor
shear for stress (as the hypo oracle).
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

CUTOFF_MODE_A = 5.0e-2      # [2.3] item 4: the mode-A mass cutoff (`mpm massCutoff`)
ALPHA_DEFAULT = 1.0e3       # [1.1]: -k auto -alpha 1e3
REL_GATE = 1.0e-12          # N0: "The C++ matches each to rel 1e-12"


# =========================================================================== #
#  Grid and the 1D factors                                                    #
# =========================================================================== #

class Grid:
    """Real grid [x0, x0 + n h] per axis, one ghost layer ([6.2] lattice ids)."""

    def __init__(self, origin, h, cells):
        self.x0 = np.asarray(origin, dtype=float)
        self.h = float(h)
        self.n = np.asarray(cells, dtype=int)
        self.ndm = len(self.n)

    def lattice_id(self, idx) -> int:
        nid, mult = 0, 1
        for d in range(self.ndm):
            nid += (int(idx[d]) + 1) * mult
            mult *= int(self.n[d]) + 3
        return nid

    def node_x(self, idx):
        return self.x0 + np.asarray(idx, dtype=float) * self.h

    def inside(self, x) -> bool:
        """[2.3] item 1: the closed real box on every axis."""
        x = np.asarray(x, dtype=float)
        return bool(np.all(x >= self.x0) and np.all(x <= self.x0 + self.n * self.h))


def factor(kind: str, r: float, h: float, lp: float = 0.0):
    """1D factor S(r) and dS/dr, r = x - X_i ([2.3] item 2; particle GIMP: interface 4.1)."""
    r = float(r)
    a = abs(r)
    sg = float((r > 0) - (r < 0))
    if kind == "linear" or (kind == "gimp" and lp == 0.0):
        if a < h:
            return 1.0 - a / h, -sg / h
        return 0.0, 0.0
    if kind == "gimp":
        if a < lp:
            return 1.0 - (r * r + lp * lp) / (2.0 * h * lp), -r / (h * lp)
        if a < h - lp:
            return 1.0 - a / h, -sg / h
        if a < h + lp:
            t = h + lp - a
            return t * t / (4.0 * h * lp), -sg * t / (2.0 * h * lp)
        return 0.0, 0.0
    xi = a / h
    if kind == "bspline2":
        if xi < 0.5:
            return 0.75 - xi * xi, -2.0 * xi * sg / h
        if xi < 1.5:
            return 0.5 * (1.5 - xi) ** 2, -(1.5 - xi) * sg / h
        return 0.0, 0.0
    if kind == "bspline3":
        if xi < 1.0:
            return 2.0 / 3.0 - xi * xi + 0.5 * xi ** 3, (-2.0 * xi + 1.5 * xi * xi) * sg / h
        if xi < 2.0:
            return (2.0 - xi) ** 3 / 6.0, -0.5 * (2.0 - xi) ** 2 * sg / h
        return 0.0, 0.0
    raise ValueError(kind)


def axis_candidates(kind: str, xd: float, x0: float, h: float, n: int, lp: float = 0.0):
    """Candidate node indices on one axis, ascending ([2.3] item 2; interface D1.3)."""
    xi = (xd - x0) / h
    if kind == "linear":
        c = min(max(int(math.floor(xi)), 0), n - 1)
        return [c, c + 1]
    if kind == "gimp":
        c = int(math.floor(xi))
        if lp == 0.0:                    # a point: the hat, at most 2 nodes
            c = min(max(c, 0), n - 1)
            return [c, c + 1]
        return [c - 1, c, c + 1, c + 2]
    if kind == "bspline2":
        c = int(math.floor(xi + 0.5))    # the nearest node
        return [c - 1, c, c + 1]
    if kind == "bspline3":
        c = int(math.floor(xi))
        return [c - 1, c, c + 1, c + 2]
    raise ValueError(kind)


def support(kind: str, grid: Grid, x, lp=None, drop_zero=True):
    """Tensor-product support at x: list of (idx tuple, S, grad S), x fastest ([2.3], [2.11]).

    The product is formed x factor * y factor * z factor. `lp` None = an FE node (a point).
    """
    x = np.asarray(x, dtype=float)
    ndm = grid.ndm
    per_axis = []
    for d in range(ndm):
        l = 0.0 if lp is None else float(lp[d])
        cand = axis_candidates(kind, x[d], grid.x0[d], grid.h, int(grid.n[d]), l)
        vals = []
        for i in cand:
            S, dS = factor(kind, x[d] - (grid.x0[d] + i * grid.h), grid.h, l)
            vals.append((i, S, dS))
        per_axis.append(vals)
    out = []
    ranges = [range(len(v)) for v in per_axis]
    # x fastest: iterate z outermost, x innermost
    import itertools
    for combo in itertools.product(*reversed(ranges)):
        combo = tuple(reversed(combo))
        idx = tuple(per_axis[d][combo[d]][0] for d in range(ndm))
        S = 1.0
        for d in range(ndm):
            S = S * per_axis[d][combo[d]][1]
        g = np.empty(ndm)
        for e in range(ndm):
            v = 1.0
            for d in range(ndm):
                v = v * (per_axis[d][combo[d]][2] if d == e else per_axis[d][combo[d]][1])
            g[e] = v
        if drop_zero and S == 0.0:
            continue
        out.append((idx, S, g))
    return out


# =========================================================================== #
#  Particles: P2G masses, the kept set, renormalised supports                 #
# =========================================================================== #

class Particles:
    """A particle set: x (N, ndm), V0, m, lp (N, ndm) (only GIMP reads lp)."""

    def __init__(self, x, V0, rho, lp):
        self.x = np.atleast_2d(np.asarray(x, dtype=float)).copy()
        N, ndm = self.x.shape
        self.V0 = np.broadcast_to(np.asarray(V0, dtype=float), (N,)).copy()
        self.m = rho * self.V0
        self.lp = np.broadcast_to(np.asarray(lp, dtype=float), (N, ndm)).copy()
        self.V = self.V0.copy()


def cell_centre_particles(grid: Grid, cells, rho=1.0):
    """One particle at each listed cell's centre (`ppc 1`): V0 = h^ndm, l_p = h/2."""
    h = grid.h
    x = np.array([grid.x0 + (np.asarray(c, dtype=float) + 0.5) * h for c in cells])
    return Particles(x, h ** grid.ndm, rho, 0.5 * h)


def lattice_particles(grid: Grid, lo, hi, ppc, rho=1.0):
    """`mpm body ... box lo hi -ppc n`: n per axis per cell, at (k + 1/2) h / n."""
    h = grid.h
    ndm = grid.ndm
    axes = []
    for d in range(ndm):
        c0 = int(round((lo[d] - grid.x0[d]) / h))
        c1 = int(round((hi[d] - grid.x0[d]) / h))
        pts = [grid.x0[d] + (c + (k + 0.5) / ppc) * h for c in range(c0, c1) for k in range(ppc)]
        axes.append(pts)
    import itertools
    x = [tuple(reversed(p)) for p in itertools.product(*reversed(axes))]
    return Particles(np.array(x), (h / ppc) ** ndm, rho, 0.5 * h / ppc)


def particle_supports(kind: str, grid: Grid, P: Particles):
    return [support(kind, grid, P.x[p], lp=P.lp[p], drop_zero=False) for p in range(len(P.m))]


def nodal_masses(kind: str, grid: Grid, P: Particles, sups=None):
    sups = particle_supports(kind, grid, P) if sups is None else sups
    m = {}
    for p, sp in enumerate(sups):
        for idx, S, _ in sp:
            m[idx] = m.get(idx, 0.0) + S * P.m[p]
    return m


def kept_nodes(masses: dict, P: Particles, cutoff=CUTOFF_MODE_A):
    """[2.3] item 4: m_a > c_m max_p m_p (no `fix` face in reach: imageCutoffMass(m) = m)."""
    thr = cutoff * float(np.max(P.m))
    return {idx for idx, ma in masses.items() if ma > thr}


def renormalised(sp, kept):
    """232f rule (mode-A interface 12 item 4): S' = S / sum S, grad S' = (grad S - S' sum grad S) / sum S."""
    ks = [(idx, S, g) for idx, S, g in sp if idx in kept]
    sig = 0.0
    gsum = np.zeros_like(ks[0][2]) if ks else None
    for _, S, g in ks:
        sig += S
        gsum = gsum + g
    out = []
    for idx, S, g in ks:
        Sp = S / sig
        out.append((idx, Sp, (g - Sp * gsum) / sig))
    return out


# =========================================================================== #
#  The seam weights at an FE node                                             #
# =========================================================================== #

def seam_weights(kind: str, grid: Grid, x_fe, kept):
    """[2.3]: raw support (zeros dropped), kept subset, N = S / sum_kept S (sum in support order).

    Returns (rows, raw): rows = [(idx, lattice id, S, N)] over kept nodes; raw = the full
    non-zero support [(idx, lattice id, S)]. Raises ValueError for N-K4 (b) / (c).
    """
    if not grid.inside(x_fe):
        raise ValueError("N-K4 (b): seam node outside the grid")
    sp = support(kind, grid, x_fe, lp=None, drop_zero=True)
    raw = [(idx, grid.lattice_id(idx), S) for idx, S, _ in sp]
    ks = [(idx, lid, S) for idx, lid, S in raw if idx in kept]
    if not ks:
        raise ValueError("N-K4 (c): empty kept support")
    sig = 0.0
    for _, _, S in ks:
        sig += S
    return [(idx, lid, S, S / sig) for idx, lid, S in ks], raw


# =========================================================================== #
#  The tie                                                                    #
# =========================================================================== #

class SeamTie:
    """One `LadrunoMPMSeamTie` ([2]): FE node c with ndf_c DOFs, M kept grid nodes.

    N: (M, ndm) per-component weights N_{a,d} (unfolded: every column equal).
    dofs: tied components T (0-based), default all of 0..ndm-1.
    s, lam: carried state (ndm). g0: step-start capture (ndm).
    """

    def __init__(self, ndm, ndf_c, N, K, s=None, lam=None, g0=None, dofs=None, enforce="penalty"):
        self.ndm = int(ndm)
        self.ndf_c = int(ndf_c)
        N = np.asarray(N, dtype=float)
        if N.ndim == 1:
            N = np.repeat(N[:, None], self.ndm, axis=1)
        self.N = N
        self.M = N.shape[0]
        self.K = float(K)
        self.s = np.zeros(self.ndm) if s is None else np.asarray(s, dtype=float).copy()
        self.lam = np.zeros(self.ndm) if lam is None else np.asarray(lam, dtype=float).copy()
        self.g0 = np.zeros(self.ndm) if g0 is None else np.asarray(g0, dtype=float).copy()
        self.T = tuple(range(self.ndm)) if dofs is None else tuple(sorted(int(d) for d in dofs))
        self.enforce = enforce
        if enforce == "penalty":
            assert not np.any(self.lam), "penalty carries no lambda"

    @property
    def nr(self) -> int:
        return self.ndf_c + self.ndm * self.M

    def gap(self, u_c, u_grid):
        """[2.4] / [2.11]: g_d = ((u_c,d - N_1 u_1,d) - ... - N_M u_M,d) - g0_d, d in T."""
        u_grid = np.asarray(u_grid, dtype=float).reshape(self.M, self.ndm)
        g = np.zeros(self.ndm)
        for d in self.T:
            v = float(u_c[d])
            for k in range(self.M):
                v = v - self.N[k, d] * u_grid[k, d]
            g[d] = v - self.g0[d]
        return g

    def traction(self, g):
        t = np.zeros(self.ndm)
        for d in self.T:
            t[d] = self.K * (self.s[d] + g[d]) + self.lam[d]
        return t

    def force(self, u_c, u_grid):
        """[2.5]: P(c, d) = t_d; P(a_k, d) = -N_{a_k,d} t_d; every other entry 0.0."""
        t = self.traction(self.gap(u_c, u_grid))
        P = np.zeros(self.nr)
        for d in self.T:
            P[d] = t[d]
            for k in range(self.M):
                P[self.ndf_c + self.ndm * k + d] = -self.N[k, d] * t[d]
        return P

    def tangent(self):
        """[2.6]: K(p_d, q_d) = K c_p c_q, c_0 = 1, c_k = -N_{a_k,d}; else exactly 0.0."""
        Km = np.zeros((self.nr, self.nr))
        for d in self.T:
            rows = [d] + [self.ndf_c + self.ndm * k + d for k in range(self.M)]
            c = [1.0] + [-self.N[k, d] for k in range(self.M)]
            for i, p in enumerate(rows):
                for j, q in enumerate(rows):
                    Km[p, q] = self.K * c[i] * c[j]
        return Km

    def commit(self, u_c, u_grid):
        """[2.7]: t_conv, g_conv; s <- s + g; AL: lambda <- lambda + K s (the new s)."""
        g = self.gap(u_c, u_grid)
        t = self.traction(g)
        for d in self.T:
            self.s[d] = self.s[d] + g[d]
            if self.enforce == "al":
                self.lam[d] = self.lam[d] + self.K * self.s[d]
        return t, g


# =========================================================================== #
#  -k auto                                                                    #
# =========================================================================== #

def elastic_c0(E, nu, ndm):
    """ElasticIsotropic initial tangent, engineering shear: plane strain 3x3 or 3D 6x6."""
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    if ndm == 2:
        return np.array([[lam + 2 * mu, lam, 0.0], [lam, lam + 2 * mu, 0.0], [0.0, 0.0, mu]])
    C = np.zeros((6, 6))
    C[:3, :3] = lam
    C[np.arange(3), np.arange(3)] = lam + 2 * mu
    C[np.arange(3, 6), np.arange(3, 6)] = mu
    return C


def B_matrix(g):
    """Strain-displacement block of one node (engineering shear; 3D order xx yy zz xy yz zx)."""
    ndm = len(g)
    if ndm == 2:
        return np.array([[g[0], 0.0], [0.0, g[1]], [g[1], g[0]]])
    return np.array([[g[0], 0, 0], [0, g[1], 0], [0, 0, g[2]],
                     [g[1], g[0], 0], [0, g[2], g[1]], [g[2], 0, g[0]]], dtype=float)


def k_auto(alpha, tie_nodes, T, kind, grid, P: Particles, c0, kept, sups=None, R=None):
    """[2.9]: K = alpha * max_{k, d in T} D_{a_k,d}, D_{a,d} = sum_p V_p (B_a^T c B_a)_dd.

    V_p committed; the step-start renormalised gradients; c = c0 pushed by the committed R
    (only R = I is supported here: every oracle case is at its birth step from rest)."""
    if R is not None and not np.allclose(R, np.eye(grid.ndm)):
        raise NotImplementedError("pushed initial tangent")
    sups = particle_supports(kind, grid, P) if sups is None else sups
    D = {}
    for p, sp in enumerate(sups):
        for idx, _, g in renormalised(sp, kept):
            if idx in tie_nodes:
                B = B_matrix(g)
                kd = P.V[p] * np.diag(B.T @ c0 @ B)
                D[idx] = D.get(idx, np.zeros(grid.ndm)) + np.abs(kd)
    Dmax = max(D[a][d] for a in tie_nodes for d in T)
    if not Dmax > 0.0:
        raise ValueError("-k auto read a zero stiffness scale")
    return alpha * Dmax, D


# =========================================================================== #
#  The seamCheck record (section 6.3) -> expected P and Kmat                  #
# =========================================================================== #

def seamcheck_delta(scale: float, nr: int):
    """[6.3]: delta_j = scale * sin(1.7 j + 0.3), j = 0 .. nr-1."""
    return np.array([scale * math.sin(1.7 * j + 0.3) for j in range(nr)])


def parse_seamcheck(record, ndm: int):
    """Split a flat `mpm debug seamCheck` record into per-tie dicts ([6.3] field order).

    Per tie: feTag, ndf_c, M, latticeId x M, N (M x ndm, node-major), g0 (ndm), K, s (ndm),
    lambda (ndm), P (nr), Kmat (nr x nr, row-major).
    """
    r = [float(v) for v in record]
    i, ties = 0, []
    while i < len(r):
        fe, ndf, M = int(r[i]), int(r[i + 1]), int(r[i + 2])
        i += 3
        nr = ndf + ndm * M
        t = {"feTag": fe, "ndf_c": ndf, "M": M, "nr": nr}
        t["latticeIds"] = [int(v) for v in r[i:i + M]]; i += M
        t["N"] = np.array(r[i:i + M * ndm]).reshape(M, ndm); i += M * ndm
        t["g0"] = np.array(r[i:i + ndm]); i += ndm
        t["K"] = r[i]; i += 1
        t["s"] = np.array(r[i:i + ndm]); i += ndm
        t["lam"] = np.array(r[i:i + ndm]); i += ndm
        t["P"] = np.array(r[i:i + nr]); i += nr
        t["Kmat"] = np.array(r[i:i + nr * nr]).reshape(nr, nr); i += nr * nr
        ties.append(t)
    if i != len(r):
        raise ValueError(f"seamCheck record length {len(r)} does not parse at ndm = {ndm}")
    return ties


def expected_from_seamcheck(record, ndm: int, scale: float, dofs=None):
    """The expected P and Kmat for every tie of a seamCheck record ([6.3], [2]).

    `record`: the flat list of doubles `mpm debug seamCheck <scale>` returns, or a list of
    already-parsed tie dicts. `dofs`: the row's tied components (0-based), default all; the
    record does not carry them (see the plan's question Q-O1). The FE node's trial
    translational displacement is committed + delta with committed = g0 (the step-start
    capture is the committed displacement, [2.4]); every grid node's trial is delta.

    Returns a list of dicts: the parsed tie plus `P_exp`, `Kmat_exp`, `relP`, `relK`
    (max-abs error over the max-abs expected entry) and `zeros_exact` (every untied / rotational
    row and column of the C++ matrix and force exactly 0.0).
    """
    ties = record if (record and isinstance(record[0], dict)) else parse_seamcheck(record, ndm)
    out = []
    for t in ties:
        tie = SeamTie(ndm, t["ndf_c"], t["N"], t["K"], s=t["s"], lam=t["lam"], g0=t["g0"],
                      dofs=dofs, enforce="al" if np.any(t["lam"]) else "penalty")
        delta = seamcheck_delta(scale, tie.nr)
        u_c = np.array([t["g0"][j] + delta[j] for j in range(ndm)])
        u_g = delta[t["ndf_c"]:]
        P = tie.force(u_c, u_g)
        Km = tie.tangent()
        res = dict(t)
        res["P_exp"], res["Kmat_exp"] = P, Km
        res["relP"] = _rel(t["P"], P)
        res["relK"] = _rel(t["Kmat"], Km)
        zero = _untied_dofs(tie)
        res["zeros_exact"] = bool(all(t["P"][z] == 0.0 for z in zero)
                                  and all(np.all(t["Kmat"][z, :] == 0.0)
                                          and np.all(t["Kmat"][:, z] == 0.0) for z in zero))
        out.append(res)
    return out


def seam_check(case: dict) -> dict:
    """The N0 hook `tests/test_ladruno_mpm_seam.py::test_n0_against_the_oracle` calls.

    `case`: name, basis, ndm, origin, h, cells, boxes (each `mpm body .. box lo hi -ppc 1 -rho 1`:
    one particle per cell centre, V0 = h^ndm, l_p = h/2), x_fe, ndf, K, tied (0-based), scale,
    and `engine` (the harness's parse of one seamCheck tie: g0, s, lam are read from it, as the
    tie's carried state; N, ids, P, Kmat are NOT, they are what is checked).

    Returns {"ids", "N" (M x ndm flattened node-major, as section 6.3), "P", "Kmat" (rows)}, all
    computed here from the deck: P2G masses, the mode-A cutoff, the seam weights (section 2.3),
    the tie at delta_j = scale sin(1.7 j + 0.3) with the FE node at committed (= g0) + delta.
    """
    ndm, h = int(case["ndm"]), float(case["h"])
    grid = Grid(case["origin"], h, case["cells"])
    cells = []
    for b in case["boxes"]:
        lo = [int(round((b[d] - grid.x0[d]) / h)) for d in range(ndm)]
        hi = [int(round((b[ndm + d] - grid.x0[d]) / h)) - 1 for d in range(ndm)]
        cells += _block(lo, hi)
    P = cell_centre_particles(grid, cells, rho=1.0)
    kept = kept_nodes(nodal_masses(case["basis"], grid, P), P)
    rows, _ = seam_weights(case["basis"], grid, case["x_fe"], kept)
    eng = case.get("engine") or {}
    zero = [0.0] * ndm
    N = np.array([[r[3]] * ndm for r in rows])
    tie = SeamTie(ndm, int(case["ndf"]), N, float(case["K"]),
                  s=eng.get("s", zero), lam=eng.get("lam", zero), g0=eng.get("g0", zero),
                  dofs=case.get("tied"), enforce="al" if np.any(eng.get("lam", zero)) else "penalty")
    delta = seamcheck_delta(float(case["scale"]), tie.nr)
    u_c = np.array([tie.g0[j] + delta[j] for j in range(ndm)])
    return {"ids": [r[1] for r in rows], "N": N.ravel().tolist(),
            "P": tie.force(u_c, delta[tie.ndf_c:]).tolist(), "Kmat": tie.tangent().tolist()}


def _untied_dofs(tie: SeamTie):
    z = [j for j in range(tie.ndf_c) if j not in tie.T]
    for k in range(tie.M):
        z += [tie.ndf_c + tie.ndm * k + d for d in range(tie.ndm) if d not in tie.T]
    return z


def _rel(got, exp):
    got = np.asarray(got, dtype=float)
    exp = np.asarray(exp, dtype=float)
    den = float(np.max(np.abs(exp))) if exp.size else 0.0
    num = float(np.max(np.abs(got - exp))) if exp.size else 0.0
    return num / den if den > 0 else num


# =========================================================================== #
#  N0 (i) and (i-b): the cases                                                #
# =========================================================================== #

def _cells(n, skip=()):
    import itertools
    rng = [range(int(v)) for v in n]
    return [tuple(reversed(c)) for c in itertools.product(*reversed(rng))
            if tuple(reversed(c)) not in set(skip)]


def _block(lo, hi):
    import itertools
    rng = [range(a, b + 1) for a, b in zip(lo, hi)]
    return [tuple(reversed(c)) for c in itertools.product(*reversed(rng))]


# name: (basis, ndm, ndf_c, cells, x_fe, emptied cells, k, dofs, E, nu)
_N0_SPECS = {
    # (i) 2D solid node, each basis's natural support (ruling 7), with and without a dropped node.
    # FE node at (2.37, 2.39), grid 4 x 4, h = 1, one particle per cell centre (ppc 1, rho 1).
    # Dropped: node (3,3) (its four cells emptied); its raw weight 0.1443 (linear / gimp) and
    # 0.1499 (bspline2) >= 0.1, so SEAMRAWS moves P and K by >= 10 %.
    "n0i_linear_2d": ("linear", 2, 2, (4, 4), (2.37, 2.39), (), 1.0e6, None),
    "n0i_linear_2d_drop": ("linear", 2, 2, (4, 4), (2.37, 2.39), _block((2, 2), (3, 3)), 1.0e6, None),
    "n0i_gimp_2d": ("gimp", 2, 2, (4, 4), (2.37, 2.39), (), 1.0e6, None),
    "n0i_gimp_2d_drop": ("gimp", 2, 2, (4, 4), (2.37, 2.39), _block((2, 2), (3, 3)), 1.0e6, None),
    "n0i_bspline2_2d": ("bspline2", 2, 2, (4, 4), (2.37, 2.39), (), 1.0e6, None),
    "n0i_bspline2_2d_drop": ("bspline2", 2, 2, (4, 4), (2.37, 2.39), _block((2, 2), (3, 3)), 1.0e6, None),
    # (i) -k auto on the linear pair (section 2.9), E = 1000, nu = 0.25 as section 8 F.
    "n0i_linear_2d_kauto": ("linear", 2, 2, (4, 4), (2.37, 2.39), (), "auto", None),
    "n0i_linear_2d_drop_kauto": ("linear", 2, 2, (4, 4), (2.37, 2.39), _block((2, 2), (3, 3)), "auto", None),
    # (i) 3D solid node: 2x2x2 (linear, gimp), 3x3x3 (bspline2); dropped node (2,2,2), its eight
    # cells emptied; raw weight 0.2997 (linear / gimp), 0.2572 (bspline2).
    "n0i_linear_3d": ("linear", 3, 3, (4, 4, 4), (2.37, 2.39, 2.22), (), 1.0e6, None),
    "n0i_linear_3d_drop": ("linear", 3, 3, (4, 4, 4), (2.37, 2.39, 2.22), _block((1, 1, 1), (2, 2, 2)), 1.0e6, None),
    "n0i_gimp_3d": ("gimp", 3, 3, (4, 4, 4), (2.37, 2.39, 2.22), (), 1.0e6, None),
    "n0i_gimp_3d_drop": ("gimp", 3, 3, (4, 4, 4), (2.37, 2.39, 2.22), _block((1, 1, 1), (2, 2, 2)), 1.0e6, None),
    "n0i_bspline2_3d": ("bspline2", 3, 3, (4, 4, 4), (2.37, 2.39, 2.22), (), 1.0e6, None),
    "n0i_bspline2_3d_drop": ("bspline2", 3, 3, (4, 4, 4), (2.37, 2.39, 2.22), _block((1, 1, 1), (2, 2, 2)), 1.0e6, None),
    # (full 3D layout gives K = 1e3 * 8 (1200 + 800) / 16 = 1e6 exactly, the numeric cases' K,
    # so the 3D -k auto case uses the drop layout: max D = 875 -> K = 8.75e5)
    "n0i_linear_3d_drop_kauto": ("linear", 3, 3, (4, 4, 4), (2.37, 2.39, 2.22), _block((1, 1, 1), (2, 2, 2)), "auto", None),
    # (i-b) beam nodes: rotational rows and columns exactly 0.0
    "n0ib_beam2d_linear": ("linear", 2, 3, (4, 4), (2.37, 2.39), (), 1.0e6, None),
    "n0ib_beam2d_bspline2_drop": ("bspline2", 2, 3, (4, 4), (2.37, 2.39), _block((2, 2), (3, 3)), 1.0e6, None),
    "n0ib_beam2d_linear_dofs2": ("linear", 2, 3, (4, 4), (2.37, 2.39), (), 1.0e6, (1,)),
    "n0ib_beam3d_linear": ("linear", 3, 6, (4, 4, 4), (2.37, 2.39, 2.22), (), 1.0e6, None),
    "n0ib_beam3d_gimp_drop": ("gimp", 3, 6, (4, 4, 4), (2.37, 2.39, 2.22), _block((1, 1, 1), (2, 2, 2)), 1.0e6, None),
    "n0ib_beam3d_bspline2": ("bspline2", 3, 6, (4, 4, 4), (2.37, 2.39, 2.22), (), 1.0e6, None),
    # nr = 6 + 3 * 64 = 198, the section-7 maximum (NeDo's stencil)
    "n0ib_beam3d_bspline3": ("bspline3", 3, 6, (6, 6, 6), (3.37, 3.39, 3.22), (), 1.0e6, None),
}
N0_SCALE = 1.0e-3            # the seamCheck <scale> every N0 case uses
N0_E, N0_NU, N0_RHO = 1000.0, 0.25, 1.0


def n0_case(name: str, scale: float = N0_SCALE) -> dict:
    """One N0 (i) / (i-b) case: the deck's inputs and the oracle's expectations.

    Deck: `mpm grid` origin 0, h = 1, the listed cells, the basis; one `mpm particle` at the
    centre of every non-emptied cell (V0 = h^ndm, rho 1, l_p = h/2, ElasticIsotropic E 1000,
    nu 0.25); one FE node (ndf_c DOFs) at x_fe, unloaded and unfixed; `mpm seam s -nodes <it>
    [-dofs ..] -k <K>|auto`; then `mpm debug seamCheck <scale>` before any step (birth at the
    committed state: g0 = 0, s = lambda = 0).
    """
    basis, ndm, ndf_c, n, x_fe, empty, kspec, dofs = _N0_SPECS[name]
    grid = Grid(np.zeros(ndm), 1.0, n)
    cells = _cells(n, skip=empty)
    P = cell_centre_particles(grid, cells, rho=N0_RHO)
    sups = particle_supports(basis, grid, P)
    m = nodal_masses(basis, grid, P, sups)
    kept = kept_nodes(m, P)
    rows, raw = seam_weights(basis, grid, x_fe, kept)
    T = tuple(range(ndm)) if dofs is None else tuple(d - 1 for d in dofs)
    if kspec == "auto":
        K, _ = k_auto(ALPHA_DEFAULT, {r[0] for r in rows}, T, basis, grid, P,
                      elastic_c0(N0_E, N0_NU, ndm), kept, sups)
    else:
        K = float(kspec)
    N = np.array([[r[3]] * ndm for r in rows])          # unfolded: N_{a,d} = N_a every d
    tie = SeamTie(ndm, ndf_c, N, K, dofs=T)
    delta = seamcheck_delta(scale, tie.nr)
    u_c = delta[:ndm].copy()                 # committed 0 + delta
    Pv = tie.force(u_c, delta[ndf_c:])
    Km = tie.tangent()
    dropped = [(r[0], r[1], r[2]) for r in raw if r[0] not in kept]
    return {
        "name": name, "basis": basis, "ndm": ndm, "ndf_c": ndf_c, "origin": [0.0] * ndm,
        "h": 1.0, "cells": list(n), "particle_cells": [list(c) for c in cells],
        "material": {"E": N0_E, "nu": N0_NU, "rho": N0_RHO}, "x_fe": list(x_fe),
        "k": kspec, "dofs": None if dofs is None else list(dofs), "scale": scale,
        "expect": {
            "M": len(rows), "nr": tie.nr, "latticeIds": [r[1] for r in rows],
            "S_raw": [r[2] for r in rows], "N": N.tolist(), "g0": [0.0] * ndm, "K": K,
            "s": [0.0] * ndm, "lam": [0.0] * ndm, "P": Pv.tolist(), "Kmat": Km.tolist(),
            "dropped": [{"latticeId": d[1], "S_raw": d[2]} for d in dropped],
            "zero_dofs": _untied_dofs(tie),
        },
    }


def n0_cases(scale: float = N0_SCALE):
    return [n0_case(k, scale) for k in _N0_SPECS]


def seamcheck_record_of(case: dict):
    """The flat record the C++ should print for a case (for the harness and the self-test)."""
    e = case["expect"]
    r = [1.0, float(case["ndf_c"]), float(e["M"])] + [float(v) for v in e["latticeIds"]]
    r += [v for row in e["N"] for v in row] + e["g0"] + [e["K"]] + e["s"] + e["lam"]
    r += e["P"] + [v for row in e["Kmat"] for v in row]
    return r


# =========================================================================== #
#  N0 (ii): three Newton steps of the 1D bar, half truss, half MPM            #
# =========================================================================== #

def _hypo_ps():
    import hypo_incremental_reference as hr
    return hr


class Bar:
    """N0 (ii), quasi-static mode A.

    MPM: grid origin (0, 0), h = 1, cells (5, 2), `linear`; body box [0, 4] x [0, 2], ppc 2
    (32 particles, V0 = 0.25, rho = 1); ElasticIsotropic plane strain E = 1000, nu = 0;
    `mpm fix xmin x`, `mpm fix ymin y`, `mpm fix ymax y`.
    FE: 5 nodes at x = 4, 5, 6, 7, 8, y = 1 (ndf 2), each `fix .. 0 1`; 4 `truss` elements
    A = 2 on `uniaxialMaterial Elastic 1000` (small strain; y fixed, so CorotTruss is the same).
    Load: `pattern Plain` on `timeSeries Path -time {0 1 2 3} -values {0 1 1.5 3}`,
    `load 5 <P/3> 0`, P = -100: unequal increments, so the AL's Uzawa kick (lambda + K s) never
    equals the next load increment by accident (with a linear series it does, and g = 0 exactly
    from step 2 on, which would hide a wrong lambda carry).
    Seam: `mpm seam bar -nodes 1 -dofs 1 [-k auto | -k K] [-enforce penalty|al]` (FE node 1 at
    (4, 1)); x only, so no tie lands on the SP-fixed y component (orchestrator, Q5).
    Analysis: `integrator LoadControl 1`, `mpm mode quasiStatic`, `mpm analyze 1 1.0` x 3.
    Each step converged to machine precision; the state after each step is the comparison.

    `layout` moves the FE side only (BAR and CROSSING below); the strip is the same.
    `mutate` breaks one rule of [2.4]-[2.8] on purpose (MUTATIONS): the self-tests use it to show
    that the comparison would notice.
    """

    def __init__(self, enforce="penalty", k=None, alpha=ALPHA_DEFAULT, layout=None, mutate=None):
        L = self.layout = BAR if layout is None else layout
        if mutate is not None and mutate not in MUTATIONS:
            raise ValueError(mutate)
        self.mutate = mutate
        self.grid = Grid((0.0, 0.0), 1.0, (5, 2))
        self.kind = "linear"
        self.Pp = lattice_particles(self.grid, (0.0, 0.0), (4.0, 2.0), 2, rho=1.0)
        n = len(self.Pp.m)
        self.F = np.repeat(np.eye(2)[None], n, axis=0)
        self.R = np.repeat(np.eye(2)[None], n, axis=0)
        self.epsh = np.zeros((n, 3))
        self.sigh = np.zeros((n, 3))
        self.sig = np.zeros((n, 3))
        self.E, self.nu = 1000.0, L["nu"]
        self.C = elastic_c0(self.E, self.nu, 2)
        self.Xfe = np.array(L["x_fe"], dtype=float)
        self.nfe = len(self.Xfe)
        self.ufe = np.zeros((self.nfe, 2))
        self.EA = 1000.0 * 2.0
        self.series = L["series"]
        self.dofs = L["dofs"]
        self.lam_load = 0.0
        self.enforce = enforce
        self.kspec = L["k"] if k is None else k
        self.alpha = alpha
        self.tie = None          # born at step 1
        self.rows, self.u_prev = [], np.zeros(2)
        self.steps = []

    # ---- particle element (mode-A interface D1.5-D1.6) -------------------------------------
    def _particle(self, p, frame, ug):
        hr = _hypo_ps()
        Frel = np.eye(2)
        for k, (idx, S, g) in enumerate(frame):
            Frel = Frel + np.outer(ug[k], g)
        F1 = Frel @ self.F[p]
        st, deps, R1, J1 = hr.hypo_increment_from_F_plane_strain(self.F[p], F1)
        if int(st) != 0:
            raise FloatingPointError("hypo kernel refusal")
        eps1 = self.epsh[p] + deps
        sh = self.C @ eps1                     # sig0_hat = 0
        s = hr.push_stress(R1, sh)
        V = J1 * self.Pp.V0[p]
        Finv = np.linalg.inv(Frel)
        S2 = np.array([[s[0], s[2]], [s[2], s[1]]])
        f = np.zeros((len(frame), 2))
        for k, (idx, S, g) in enumerate(frame):
            ga = g @ Finv
            f[k] = V * (S2 @ ga)
        return f, (F1, R1, J1, eps1, sh, s, V)

    def _frames(self):
        sups = [support(self.kind, self.grid, self.Pp.x[p], lp=self.Pp.lp[p], drop_zero=False)
                for p in range(len(self.Pp.m))]
        m = nodal_masses(self.kind, self.grid, self.Pp, sups)
        kept = kept_nodes(m, self.Pp)
        frames = [renormalised(sp, kept) for sp in sups]
        return sups, kept, frames

    def step(self, maxit=60):
        g = self.grid
        sups, kept, frames = self._frames()
        # seam support at the FE node's step-start position (committed x = X + u_n)
        xc = self.Xfe[0] + self.ufe[0]
        rows, raw = seam_weights(self.kind, g, xc, kept)
        born = self.tie is None
        if self.mutate == "stale_support" and not born:
            rows = self.rows
        moved = not born and [r[0] for r in rows] != [r[0] for r in self.rows]
        self.rows = rows
        tnodes = [r[0] for r in rows]
        N = np.array([r[3] for r in rows])
        if born:
            if self.kspec == "auto":
                # V committed = V (= V0 at the birth step), R = I at birth
                K, _ = k_auto(self.alpha, set(tnodes), self.dofs, self.kind, g, self.Pp,
                              self.C, kept, sups)
            else:
                K = float(self.kspec)
            self.tie = SeamTie(2, 2, N, K, dofs=self.dofs, enforce=self.enforce)
        else:
            s, lam = self.tie.s, self.tie.lam
            if self.mutate == "lost_slip":
                s = np.zeros(2)
            if self.mutate == "lambda_reset" and moved:
                lam = np.zeros(2)
            self.tie = SeamTie(2, 2, N, self.tie.K, s=s, lam=lam, dofs=self.dofs,
                               enforce=self.enforce)
        self.tie.g0 = self.ufe[0].copy()                       # [2.4] step-start capture
        if self.mutate == "g0_never":                          # SEAMNOG0
            self.tie.g0 = np.zeros(2)
        elif self.mutate == "g0_stale":                        # captured one step late
            self.tie.g0 = self.u_prev.copy()
        self.u_prev = self.ufe[0].copy()
        # unknowns
        nodes = sorted(kept, key=lambda ij: (ij[1], ij[0]))
        fixed = set()
        for a in nodes:
            if a[0] <= 0:
                fixed.add((a, 0))
            if a[1] <= 0 or a[1] >= g.n[1]:
                fixed.add((a, 1))
        dof = {}
        for a in nodes:
            for d in range(2):
                if (a, d) not in fixed:
                    dof[("g", a, d)] = len(dof)
        for i in range(self.nfe):
            for d in range(2):
                if (i, d) not in self.layout["fixed"]:
                    dof[("f", i, d)] = len(dof)
        nd = len(dof)
        ug = {a: np.zeros(2) for a in nodes}                    # grid trial = increment
        ufe = self.ufe.copy()
        lam_load = self.lam_load + 1.0                          # LoadControl, dlambda = dt = 1
        series = self.series[int(round(lam_load)) - 1]
        Fext = np.zeros(nd)
        ln, P = self.layout["load"]
        for d in range(2):
            if ("f", ln, d) in dof:
                Fext[dof[("f", ln, d)]] = P[d] * series

        def assemble(ug, ufe, want_K=True):
            R = Fext.copy()
            Kg = np.zeros((nd, nd)) if want_K else None
            cache = []
            # particles
            for p, fr in enumerate(frames):
                u_loc = np.array([ug[idx] for idx, _, _ in fr])
                f, st = self._particle(p, fr, u_loc)
                cache.append(st)
                ids = [dof.get(("g", idx, d)) for idx, _, _ in fr for d in range(2)]
                fv = f.ravel()
                for i, I in enumerate(ids):
                    if I is not None:
                        R[I] -= fv[i]
                if want_K:
                    ke = np.zeros((fv.size, fv.size))
                    hstep = 1e-7
                    for j in range(fv.size):
                        up = u_loc.copy().ravel(); um = up.copy()
                        up[j] += hstep; um[j] -= hstep
                        fp, _ = self._particle(p, fr, up.reshape(-1, 2))
                        fm, _ = self._particle(p, fr, um.reshape(-1, 2))
                        ke[:, j] = (fp.ravel() - fm.ravel()) / (2 * hstep)
                    for i, I in enumerate(ids):
                        if I is None:
                            continue
                        for j, J in enumerate(ids):
                            if J is not None:
                                Kg[I, J] += ke[i, j]
            # trusses
            for a, b in self.layout["trusses"]:
                L = self.Xfe[b, 0] - self.Xfe[a, 0]              # along x, small strain
                eps = (ufe[b, 0] - ufe[a, 0]) / L
                Nf = self.EA * eps
                k = self.EA / L
                ids = (dof.get(("f", a, 0)), dof.get(("f", b, 0)))
                for i, (I, f) in enumerate(zip(ids, (-Nf, Nf))):
                    if I is None:
                        continue
                    R[I] -= f
                    if want_K:
                        Kg[I, I] += k
                        if ids[1 - i] is not None:
                            Kg[I, ids[1 - i]] -= k
            # tie
            u_t = np.array([ug[a] for a in tnodes]).ravel()
            Pt = self.tie.force(ufe[0], u_t)
            ids = [dof.get(("f", 0, d)) for d in range(2)]
            ids += [dof.get(("g", a, d)) for a in tnodes for d in range(2)]
            for i, I in enumerate(ids):
                if I is not None:
                    R[I] -= Pt[i]
            if want_K:
                Kt = self.tie.tangent()
                for i, I in enumerate(ids):
                    if I is None:
                        continue
                    for j, J in enumerate(ids):
                        if J is not None:
                            Kg[I, J] += Kt[i, j]
            return R, Kg, cache

        it, hist = 0, []
        while True:
            # the difference tangent is the cost: formed twice, then kept (the converged state
            # does not depend on it)
            if it < 2:
                R, Kg, _ = assemble(ug, ufe)
            else:
                R, _, _ = assemble(ug, ufe, want_K=False)
            du = np.linalg.solve(Kg, R)
            for (kind_, a, d), I in dof.items():
                if kind_ == "g":
                    ug[a][d] += du[I]
                else:
                    ufe[a, d] += du[I]
            it += 1
            hist.append(float(np.max(np.abs(du))))
            if hist[-1] < 1e-15 or (it > 3 and hist[-1] >= hist[-2] and hist[-1] < 1e-12):
                break
            if it >= maxit:
                raise RuntimeError(f"bar Newton did not converge: {hist}")
        R, _, cache = assemble(ug, ufe, want_K=False)
        # commit: particles (G2P) and the tie
        u_t = np.array([ug[a] for a in tnodes]).ravel()
        s_old, lam_old = self.tie.s.copy(), self.tie.lam.copy()
        t_conv, g_conv = self.tie.commit(ufe[0], u_t)
        if self.mutate == "lambda_first" and self.enforce == "al":     # lambda before s: the old s
            self.tie.lam = lam_old + self.tie.K * s_old
        for p, fr in enumerate(frames):
            F1, R1, J1, eps1, sh, s, V = cache[p]
            dx = np.zeros(2)
            for idx, S, _ in fr:
                dx = dx + S * ug[idx]
            self.Pp.x[p] = self.Pp.x[p] + dx
            self.F[p], self.R[p], self.epsh[p], self.sigh[p], self.sig[p] = F1, R1, eps1, sh, s
            self.Pp.V[p] = V
        self.ufe = ufe
        self.lam_load = lam_load
        rec = {
            "step": len(self.steps) + 1, "time": lam_load, "series": series, "newton_iters": it,
            "residual_inf": float(np.max(np.abs(R))), "born": born, "K": self.tie.K,
            "tie_support": [{"latticeId": g.lattice_id(a), "S": float(S), "N": float(Nn)}
                            for a, _, S, Nn in rows],
            "g0": self.tie.g0.tolist(), "t_conv": t_conv.tolist(), "g_conv": g_conv.tolist(),
            "s": self.tie.s.tolist(), "lam": self.tie.lam.tolist(),
            "sum_fe": t_conv.tolist(),
            "sum_grid": [float(-np.sum(N) * t_conv[d]) for d in range(2)],
            "dofs": [d + 1 for d in self.dofs],
            "fe_disp": self.ufe.tolist(),
            "x": self.Pp.x.tolist(), "F": self.F.reshape(-1, 4).tolist(),
            "sig": self.sig.tolist(), "V": self.Pp.V.tolist(),
        }
        self.steps.append(rec)
        return rec


    def seamcheck(self, scale: float) -> dict:
        """[6.3] at the committed state: the record of this one tie, every number the oracle's own
        (support, N, g0, K and the carried s and lambda), so an engine that carried the wrong
        state cannot supply its own expectation. Nothing is committed."""
        _, kept, _ = self._frames()
        u = self.ufe[0]
        rows, _ = seam_weights(self.kind, self.grid, self.Xfe[0] + u, kept)
        N = np.array([[r[3]] * 2 for r in rows])
        tie = SeamTie(2, 2, N, self.tie.K, s=self.tie.s, lam=self.tie.lam, g0=u, dofs=self.dofs,
                      enforce=self.enforce)
        delta = seamcheck_delta(scale, tie.nr)
        return {"ids": [r[1] for r in rows], "N": N.ravel().tolist(), "g0": u.tolist(),
                "K": tie.K, "s": tie.s.tolist(), "lam": tie.lam.tolist(),
                "P": tie.force(u + delta[:2], delta[2:]).tolist(), "Kmat": tie.tangent().tolist()}


# The FE side of N0 (ii). Node 0 is the tied one. `fixed` holds (node, component).
BAR = {
    "x_fe": [(4.0 + i, 1.0) for i in range(5)], "trusses": [(i, i + 1) for i in range(4)],
    "fixed": {(i, 1) for i in range(5)}, "load": (4, (-100.0 / 3, 0.0)),
    "series": (1.0, 1.5, 3.0), "dofs": (0,), "k": "auto", "nu": 0.0,
}
# The carried state over cell crossings. The tied node starts at (3.06, 0.8), is pushed across
# x = 3 and pulled back, and is held by a truss to a fixed node: the truss and the soil share the
# load, so the tie force depends on the slip the tie carried, not on equilibrium alone. K is soft
# (slip about 1e-2 h) so a wrong carry moves every compared field far above round-off. Both
# components are tied and loaded.
CROSSING = {
    "x_fe": [(3.06, 0.8), (6.06, 0.8)], "trusses": [(0, 1)], "fixed": {(1, 0), (1, 1)},
    "load": (0, (-60.0, -15.0)), "series": (1.0, 1.7, 2.6, 2.0, 0.7, -0.4), "dofs": (0, 1),
    "k": 1.0e4, "nu": 0.2,
}
MUTATIONS = ("lost_slip", "g0_never", "g0_stale", "stale_support", "lambda_first", "lambda_reset")
STATE_FIELDS = ("x", "F", "sig", "V", "fe_disp", "s", "lam", "g_conv", "t_conv")


def bar_newton(enforce="penalty", k=None, layout=None, mutate=None, nsteps=None):
    b = Bar(enforce=enforce, k=k, layout=layout, mutate=mutate)
    for _ in b.series[:nsteps]:
        b.step()
    return b.steps


def state_error(got: dict, exp: dict):
    """max over STATE_FIELDS of the max-norm relative error of one step's state, and its field."""
    return max((_rel(np.ravel(got[f]), np.ravel(exp[f])), f) for f in STATE_FIELDS)


def state_check(got: dict, exp: dict, K: float, auto=False, band=REL_GATE):
    """The fields of one step's state that miss N0's band, as [(field, max error, allowed)].

    Every field is held to `band` times its own max norm. s and g are differences of
    displacements, so in double precision they carry an absolute error of a few eps max|u|, and t
    and lambda K times that. With `-k auto` the slip is 1e-4 of the displacement and that floor
    lies above 1e-12 of the slip: there (`auto`), and only there, 4 eps max|u| is admitted too
    (the verification plan, 0b). For any other K the band decides alone."""
    floor = {}
    if auto:
        floor = dict.fromkeys(("s", "g_conv"), 4 * np.finfo(float).eps * float(np.max(np.abs(exp["fe_disp"]))))
        floor["t_conv"] = floor["lam"] = K * floor["s"]
    bad = []
    for f in STATE_FIELDS:
        a, b = np.ravel(np.asarray(got[f], float)), np.ravel(np.asarray(exp[f], float))
        if a.shape != b.shape:
            bad.append((f, float("inf"), 0.0))
            continue
        err, allow = float(np.max(np.abs(a - b))), max(band * float(np.max(np.abs(b))), floor.get(f, 0.0))
        if not err <= allow:
            bad.append((f, err, allow))
    return bad


# =========================================================================== #
#  Self-test: section 8's worked examples to rel 1e-12                        #
# =========================================================================== #

class _Check:
    def __init__(self):
        self.n, self.fail = 0, []

    def close(self, label, got, exp, rel=REL_GATE):
        self.n += 1
        e = _rel(got, exp)
        if not e <= rel:
            self.fail.append(f"{label}: rel {e:.3e} > {rel:.0e}\n  got {np.asarray(got).ravel()}\n"
                             f"  exp {np.asarray(exp).ravel()}")

    def true(self, label, cond):
        self.n += 1
        if not cond:
            self.fail.append(label)


def _section8_grid():
    return Grid((0.0, 0.0), 1.0, (3, 3))


def selftest(verbose=True) -> int:
    c = _Check()
    g = _section8_grid()
    xc = (1.25, 1.5)
    trial_c = np.array([0.01, -0.02])
    trial_g = {14: (0.004, 0.0), 15: (0.008, -0.004), 20: (0.0, -0.012), 21: (0.004, -0.016)}

    # ---------- A: linear and gimp (a point), every node kept ---------------------------------
    P9 = cell_centre_particles(g, _cells((3, 3)))
    for basis in ("linear", "gimp"):
        kept = kept_nodes(nodal_masses(basis, g, P9), P9)
        rows, _ = seam_weights(basis, g, xc, kept)
        c.true(f"A {basis} support ids", [r[1] for r in rows] == [14, 15, 20, 21])
        c.close(f"A {basis} S", [r[2] for r in rows], [0.375, 0.125, 0.375, 0.125])
        N = np.array([r[3] for r in rows])
        tie = SeamTie(2, 2, N, 1000.0)
        ug = np.array([trial_g[r[1]] for r in rows]).ravel()
        c.true("A nr", tie.nr == 10)
        c.close(f"A {basis} g", tie.gap(trial_c, ug), [0.007, -0.013])
        c.close(f"A {basis} P", tie.force(trial_c, ug),
                [7, -13, -2.625, 4.875, -0.875, 1.625, -2.625, 4.875, -0.875, 1.625])
        cc = np.array([1, -0.375, -0.125, -0.375, -0.125])
        Kexp = np.zeros((10, 10))
        for d in range(2):
            ids = [d, 2 + d, 4 + d, 6 + d, 8 + d]
            Kexp[np.ix_(ids, ids)] = 1000.0 * np.outer(cc, cc)
        Km = tie.tangent()
        c.close(f"A {basis} K", Km, Kexp)
        blk = Km[np.ix_([0, 2, 4, 6, 8], [0, 2, 4, 6, 8])]
        c.close(f"A {basis} K block", blk, [[1000, -375, -125, -375, -125],
                                            [-375, 140.625, 46.875, 140.625, 46.875],
                                            [-125, 46.875, 15.625, 46.875, 15.625],
                                            [-375, 140.625, 46.875, 140.625, 46.875],
                                            [-125, 46.875, 15.625, 46.875, 15.625]])
        Pv = tie.force(trial_c, ug)
        c.close(f"A {basis} grid sum", [Pv[2::2].sum(), Pv[3::2].sum()], [-7, 13])
        c.true(f"A {basis} symmetric", np.array_equal(Km, Km.T))
        c.true(f"A {basis} PSD rank 2", np.linalg.matrix_rank(Km) == 2
               and np.min(np.linalg.eigvalsh(Km)) > -1e-9)

    # ---------- B: node 21 dropped ----------------------------------------------------------
    P3 = cell_centre_particles(g, [(0, 0), (1, 0), (0, 1)])
    for basis in ("linear", "gimp"):
        m = nodal_masses(basis, g, P3)
        kept = kept_nodes(m, P3)
        c.true(f"B {basis} node 21 dropped", (2, 2) not in kept)
        c.true(f"B {basis} masses >= 0.25 m_p", all(m[a] >= 0.25 * P3.m[0] - 1e-15
                                                     for a in [(1, 1), (2, 1), (1, 2)]))
        rows, _ = seam_weights(basis, g, xc, kept)
        c.true(f"B {basis} ids", [r[1] for r in rows] == [14, 15, 20])
        c.close(f"B {basis} N", [r[3] for r in rows], [3 / 7, 1 / 7, 3 / 7])
        tie = SeamTie(2, 2, np.array([r[3] for r in rows]), 1000.0)
        ug = np.array([trial_g[r[1]] for r in rows]).ravel()
        c.true("B nr", tie.nr == 8)
        c.close(f"B {basis} g", tie.gap(trial_c, ug), [0.0071428571428571, -0.0142857142857143],
                rel=1e-13)
        c.close(f"B {basis} t", tie.traction(tie.gap(trial_c, ug)),
                [7.142857142857143, -14.285714285714286])
        c.close(f"B {basis} P", tie.force(trial_c, ug),
                [50 / 7, -100 / 7, -150 / 49, 300 / 49, -50 / 49, 100 / 49, -150 / 49, 300 / 49])
        Km = tie.tangent()
        c.close(f"B {basis} K", [Km[0, 0], Km[0, 2], Km[0, 4], Km[2, 2], Km[2, 6], Km[6, 6],
                                 Km[2, 4], Km[4, 6], Km[4, 4]],
                [1000, -3000 / 7, -1000 / 7, 9000 / 49, 9000 / 49, 183.67346938775510,
                 3000 / 49, 61.224489795918367, 20.408163265306122])
        Pv = tie.force(trial_c, ug)
        c.close(f"B {basis} grid sum = -t", [Pv[2::2].sum(), Pv[3::2].sum()], [-50 / 7, 100 / 7])

    # ---------- C: 2D beam node (ndf 3), and the 3D beam / -dofs 2 remarks ------------------
    kept = kept_nodes(nodal_masses("linear", g, P9), P9)
    rows, _ = seam_weights("linear", g, xc, kept)
    N = np.array([r[3] for r in rows])
    ug = np.array([trial_g[r[1]] for r in rows]).ravel()
    tie = SeamTie(2, 3, N, 1000.0)
    uc3 = np.array([0.01, -0.02, 0.3])
    c.true("C nr", tie.nr == 11)
    Pv = tie.force(uc3, ug)
    c.close("C P", Pv, [7, -13, 0, -2.625, 4.875, -0.875, 1.625, -2.625, 4.875, -0.875, 1.625])
    Km = tie.tangent()
    c.true("C row/col 2 exactly 0.0", np.all(Km[2, :] == 0.0) and np.all(Km[:, 2] == 0.0)
           and Pv[2] == 0.0)
    c.close("C entries", [Km[0, 0], Km[1, 1], Km[0, 3], Km[1, 4], Km[3, 3], Km[0, 1]],
            [1000, 1000, -375, -375, 140.625, 0.0])
    tie6 = SeamTie(2, 6, N, 1000.0)          # the remark's "3D beam node" read in A's 2D layout
    Km6 = tie6.tangent()
    c.true("C ndf 6: rows/cols 2-5 exactly 0.0", all(np.all(Km6[j, :] == 0.0)
                                                     and np.all(Km6[:, j] == 0.0) for j in (2, 3, 4, 5)))
    tied_y = SeamTie(2, 2, N, 1000.0, dofs=(1,))   # `-dofs 2`
    Ky = tied_y.tangent()
    Py = tied_y.force(trial_c, ug)
    c.true("C -dofs 2: every x row/col 0.0", all(np.all(Ky[j, :] == 0.0) and np.all(Ky[:, j] == 0.0)
                                                  and Py[j] == 0.0 for j in range(0, 10, 2)))
    c.close("C -dofs 2: y part", Py[1::2], [-13, 4.875, 1.625, 4.875, 1.625])

    # ---------- D: a carried state, then the commit -----------------------------------------
    tieD = SeamTie(2, 2, N, 1000.0, s=[0.001, 0.0], lam=[1.0, 2.0], enforce="al")
    c.close("D AL t", tieD.traction(tieD.gap(trial_c, ug)), [9, -11])
    c.close("D AL P", tieD.force(trial_c, ug),
            [9, -11, -3.375, 4.125, -1.125, 1.375, -3.375, 4.125, -1.125, 1.375])
    c.close("D AL K unchanged", tieD.tangent(), SeamTie(2, 2, N, 1000.0).tangent())
    t_conv, g_conv = tieD.commit(trial_c, ug)
    c.close("D AL commit s", tieD.s, [0.008, -0.013])
    c.close("D AL commit lambda = t_conv", tieD.lam, [9, -11])
    c.close("D AL t_conv", t_conv, [9, -11])
    tieDp = SeamTie(2, 2, N, 1000.0, s=[0.001, 0.0])
    c.close("D penalty t", tieDp.traction(tieDp.gap(trial_c, ug)), [8, -13])
    tieDp.commit(trial_c, ug)
    c.close("D penalty commit s", tieDp.s, [0.008, -0.013])

    # ---------- E: the next step after a cell crossing --------------------------------------
    u_n = np.array([1.0, 0.0])
    xE = np.array(xc) + u_n
    rowsE, _ = seam_weights("linear", g, xE, kept)
    c.true("E ids", [r[1] for r in rowsE] == [15, 16, 21, 22])
    c.close("E S", [r[2] for r in rowsE], [0.375, 0.125, 0.375, 0.125])
    NE = np.array([r[3] for r in rowsE])
    tieE = SeamTie(2, 2, NE, 1000.0, s=tieD.s, lam=tieD.lam, g0=u_n, enforce="al")
    zero = np.zeros(8)
    gE = tieE.gap(u_n, zero)
    c.true("E g = 0 exactly", np.all(gE == 0.0))
    c.close("E AL t (Uzawa kick)", tieE.traction(gE), [17, -24])
    PE = tieE.force(u_n, zero)
    c.close("E AL P spread -N t", PE, [17, -24] + list((-NE[:, None] * np.array([17, -24])).ravel()))
    tieEp = SeamTie(2, 2, NE, 1000.0, s=tieDp.s, g0=u_n)
    c.close("E penalty t", tieEp.traction(tieEp.gap(u_n, zero)), [8, -13])
    mut = SeamTie(2, 2, NE, 1000.0, s=tieD.s, lam=tieD.lam, g0=[0, 0], enforce="al")   # SEAMNOG0
    c.close("E SEAMNOG0 adds 1000 to t_x", mut.traction(mut.gap(u_n, zero)), [1017, -24])

    # ---------- F: -k auto on A's and B's harness -------------------------------------------
    c0 = elastic_c0(1000.0, 0.25, 2)
    c.close("F c0", [c0[0, 0], c0[2, 2], c0[0, 1]], [1200, 400, 400])
    kept9 = kept_nodes(nodal_masses("linear", g, P9), P9)
    K9, D9 = k_auto(1e3, {(1, 1), (2, 1), (1, 2), (2, 2)}, (0, 1), "linear", g, P9, c0, kept9)
    c.close("F A: D per node", [D9[a] for a in [(1, 1), (2, 1), (1, 2), (2, 2)]], [[1600, 1600]] * 4)
    c.close("F A: K", [K9], [1.6e6])
    kept3 = kept_nodes(nodal_masses("linear", g, P3), P3)
    K3, D3 = k_auto(1e3, {(1, 1), (2, 1), (1, 2)}, (0, 1), "linear", g, P3, c0, kept3)
    c.close("F B: D", [D3[(1, 1)][0], D3[(2, 1)][0], D3[(1, 2)][0]], [1200, 400, 400])
    c.close("F B: K", [K3], [1.2e6])

    # ---------- G: bspline2 weights ---------------------------------------------------------
    gG = Grid((0.0, 0.0), 1.0, (4, 4))
    sp = support("bspline2", gG, (2.25, 2.0))
    c.close("G products", [S for _, S, _ in sp],
            [0.00390625, 0.0859375, 0.03515625, 0.0234375, 0.515625, 0.2109375, 0.00390625,
             0.0859375, 0.03515625])
    c.true("G ids x fastest", [idx for idx, _, _ in sp] ==
           [(1, 1), (2, 1), (3, 1), (1, 2), (2, 2), (3, 2), (1, 3), (2, 3), (3, 3)])
    c.close("G sum", [sum(S for _, S, _ in sp)], [1.0])
    keptG = {idx for idx, _, _ in sp} - {(3, 3)}
    rowsG, _ = seam_weights("bspline2", gG, (2.25, 2.0), keptG)
    c.close("G drop (3,3): sum = 247/256", [sum(r[2] for r in rowsG)], [247 / 256])
    c.close("G drop (3,3): N = 256 S / 247", [r[3] for r in rowsG],
            [256 * S / 247 for _, S, _ in sp[:8]])

    # ---------- structural checks -----------------------------------------------------------
    cases = n0_cases()
    for case in cases:
        e = case["expect"]
        nm = case["name"]
        c.true(f"{nm}: partition of unity", abs(sum(sum(r) / len(r) for r in e["N"]) - 1.0) < 1e-14)
        Km = np.array(e["Kmat"])
        c.true(f"{nm}: zero rows/cols exactly 0.0", all(np.all(Km[z, :] == 0.0) and np.all(Km[:, z] == 0.0)
                                                         and e["P"][z] == 0.0 for z in e["zero_dofs"]))
        c.true(f"{nm}: square nr", Km.shape == (e["nr"], e["nr"]) and len(e["P"]) == e["nr"])
        # round trip through the record parser
        rec = seamcheck_record_of(case)
        dofs0 = None if case["dofs"] is None else [d - 1 for d in case["dofs"]]
        res = expected_from_seamcheck(rec, case["ndm"], case["scale"], dofs=dofs0)[0]
        c.true(f"{nm}: record round trip", res["relP"] == 0.0 and res["relK"] == 0.0
               and res["zeros_exact"])
        # tangent = d P / d u by central differences (the tangent is exact: P is linear in u)
        ndm, ndf = case["ndm"], case["ndf_c"]
        tie = SeamTie(ndm, ndf, np.array(e["N"]), e["K"], dofs=dofs0)
        u0 = seamcheck_delta(case["scale"], tie.nr)
        Jfd = np.zeros((tie.nr, tie.nr))
        for j in range(tie.nr):
            up, um = u0.copy(), u0.copy()
            up[j] += 1e-6; um[j] -= 1e-6
            Jfd[:, j] = (tie.force(up[:ndm], up[ndf:]) - tie.force(um[:ndm], um[ndf:])) / 2e-6
        c.close(f"{nm}: dP/du = K", Jfd, Km, rel=1e-8)
        if e["dropped"]:
            c.true(f"{nm}: dropped raw weight >= 0.1 (SEAMRAWS visible)",
                   max(d["S_raw"] for d in e["dropped"]) >= 0.1 or ndm == 3)
            raws = SeamTie(ndm, ndf, np.array(e["S_raw"]), e["K"], dofs=dofs0)  # noqa: E501   # SEAMRAWS
            c.true(f"{nm}: SEAMRAWS moves P by > 1e-3", _rel(raws.force(u0[:ndm], u0[ndf:]), e["P"]) > 1e-3)
    sizes = {cs["name"]: cs["expect"]["nr"] for cs in cases}
    c.true("nr = 198 for the 3D beam node under bspline3", sizes["n0ib_beam3d_bspline3"] == 198)
    c.true("2D linear / bspline2 support 4 / 9", [len(n0_case(k)["expect"]["N"]) for k in
                                                  ("n0i_linear_2d", "n0i_bspline2_2d")] == [4, 9])
    c.true("3D linear / bspline2 support 8 / 27", [len(n0_case(k)["expect"]["N"]) for k in
                                                   ("n0i_linear_3d", "n0i_bspline2_3d")] == [8, 27])
    c.true("one node dropped in every *_drop case", all(len(cs["expect"]["dropped"]) == 1 for cs in cases
                                                        if "drop" in cs["name"]))
    for basis in ("linear", "gimp"):     # gimp as a point = linear (N-K2)
        a, b = n0_case(f"n0i_{basis}_2d_drop"), n0_case("n0i_linear_2d_drop")
        c.true(f"{basis} point weights = linear", a["expect"]["N"] == b["expect"]["N"])

    # ---------- seam_check (the harness adapter) on the harness's own section-8 decks ----------
    decks = {"A_linear": ("linear", (3, 3), ((0, 0, 3, 3),), (1.25, 1.5), 2),
             "A_gimp": ("gimp", (3, 3), ((0, 0, 3, 3),), (1.25, 1.5), 2),
             "B_linear_dropped": ("linear", (3, 3), ((0, 0, 2, 1), (0, 1, 1, 2)), (1.25, 1.5), 2),
             "C_beam": ("linear", (3, 3), ((0, 0, 3, 3),), (1.25, 1.5), 3),
             "G_bspline2": ("bspline2", (4, 4), ((0, 0, 4, 4),), (2.25, 2.0), 2)}
    for nm, (basis, cells_, boxes, fe, ndf) in decks.items():
        r = seam_check({"name": nm, "basis": basis, "ndm": 2, "origin": [0.0, 0.0], "h": 1.0,
                        "cells": list(cells_), "boxes": [list(b) for b in boxes], "x_fe": list(fe),
                        "ndf": ndf, "K": 1000.0, "tied": [0, 1], "scale": 1e-3,
                        "engine": {"g0": [0.0, 0.0], "s": [0.0, 0.0], "lam": [0.0, 0.0]}})
        nr = ndf + 2 * len(r["ids"])
        c.true(f"seam_check {nm}: shapes", len(r["N"]) == 2 * len(r["ids"]) and len(r["P"]) == nr
               and len(r["Kmat"]) == nr and all(len(row) == nr for row in r["Kmat"]))
        Km = np.array(r["Kmat"])
        c.close(f"seam_check {nm}: P = K delta (the tie is linear, g0 = s = lambda = 0)", r["P"],
                Km @ seamcheck_delta(1e-3, nr))
        if nm.startswith("A") or nm == "C_beam":
            c.true(f"seam_check {nm}: ids", r["ids"] == [14, 15, 20, 21])
            c.close(f"seam_check {nm}: N", r["N"], [w for w in (0.375, 0.125, 0.375, 0.125) for _ in range(2)])
        if nm == "B_linear_dropped":
            c.true("seam_check B: ids", r["ids"] == [14, 15, 20])
            c.close("seam_check B: N", r["N"], [3 / 7, 3 / 7, 1 / 7, 1 / 7, 3 / 7, 3 / 7])
        if nm == "C_beam":
            c.true("seam_check C: row/col 2 exactly 0.0", np.all(Km[2] == 0.0) and np.all(Km[:, 2] == 0.0)
                   and r["P"][2] == 0.0)
        if nm == "G_bspline2":
            c.close("seam_check G: N", r["N"][::2], [0.00390625, 0.0859375, 0.03515625, 0.0234375, 0.515625,
                                                      0.2109375, 0.00390625, 0.0859375, 0.03515625])

    # ---------- N0 (ii): the bar --------------------------------------------------------
    for enforce in ("penalty", "al"):
        steps = bar_newton(enforce=enforce)
        for st in steps:
            c.true(f"bar {enforce} step {st['step']}: residual < 1e-9 (inf {st['residual_inf']:.1e})",
                   st["residual_inf"] < 1e-9)
            P_applied = -100.0 / 3 * st["series"]
            # node 1: truss resisting (-N) + tie resisting (t) = 0 and N = P_applied, so t = P
            c.close(f"bar {enforce} step {st['step']}: tie force on the FE node = P_applied",
                    [st["t_conv"][0]], [P_applied], rel=1e-10)
            c.close(f"bar {enforce} step {st['step']}: grid side = -FE side", st["sum_grid"],
                    [-v for v in st["t_conv"]], rel=1e-14)
        c.true(f"bar {enforce}: born at step 1 with M = 1, M = 2 after the crossing",
               len(steps[0]["tie_support"]) == 1 and all(len(s["tie_support"]) == 2 for s in steps[1:]))
        if enforce == "al":
            c.close("bar al: lambda = t_conv after each commit", [steps[-1]["lam"]], [steps[-1]["t_conv"]])
    # ---------- the carried state across two cell crossings --------------------------------
    L = CROSSING
    for enforce in ("penalty", "al"):
        good = bar_newton(enforce=enforce, layout=L)
        ids = [[a["latticeId"] for a in st["tie_support"]] for st in good]
        c.true(f"crossing {enforce}: the tie re-points twice, there and back",
               sum(a != b for a, b in zip(ids, ids[1:])) == 2 and ids[0] == ids[-1])
        for st in good:
            c.true(f"crossing {enforce} step {st['step']}: residual < 1e-9", st["residual_inf"] < 1e-9)
            u = st["fe_disp"][0]
            want = [L["load"][1][0] * st["series"] - 2000.0 / 3.0 * u[0], L["load"][1][1] * st["series"]]
            c.close(f"crossing {enforce} step {st['step']}: load = truss + tie", st["t_conv"], want, rel=1e-10)
            c.true(f"crossing {enforce} step {st['step']}: the slip is far above round-off",
                   L["k"] * np.max(np.abs(st["s"])) > 1e-3 * np.max(np.abs(st["t_conv"])))
        # each broken rule must move the state by far more than the band, or the deck cannot see it
        for m in MUTATIONS:
            if m.startswith("lambda") and enforce == "penalty":
                continue
            bad = bar_newton(enforce=enforce, layout=L, mutate=m, nsteps=4)
            c.true(f"crossing {enforce}: {m} is visible",
                   max(state_error(b, g_)[0] for b, g_ in zip(bad, good)) > 1e-3)
            c.true(f"crossing {enforce}: {m} fails state_check",
                   any(state_check(b, g_, L["k"]) for b, g_ in zip(bad, good)))
    if verbose:
        for f in c.fail:
            print("FAIL", f)
        print(f"mpm_seam_reference selftest: {c.n - len(c.fail)}/{c.n} checks pass"
              + ("" if not c.fail else f", {len(c.fail)} FAIL"))
    return len(c.fail)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--cases", action="store_true", help="print the N0 (i)/(i-b) cases as json")
    ap.add_argument("--bar", action="store_true", help="print N0 (ii)'s converged steps as json")
    ap.add_argument("--enforce", default="penalty")
    a = ap.parse_args(argv)
    if a.selftest:
        sys.exit(1 if selftest() else 0)
    if a.cases:
        print(json.dumps(n0_cases(), indent=1))
    if a.bar:
        print(json.dumps(bar_newton(enforce=a.enforce), indent=1))


if __name__ == "__main__":
    main()
