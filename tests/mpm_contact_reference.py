"""Numpy oracle for MPM multi-body frictional contact, mode F (WP-232m).

An independent reference for the multi-velocity step frozen in tests/mpm_contact_interface.md
(@ 9534c9769): fields per contacting body (§3), per-field P2G with the mass gradient (§4.2), the
per-field undamped trial update (§4.4), the node classification with the K6/K6a refusals (§4.5),
the closest-point normal with the ellipsoid gap (Amendment 3, WP-319; `ContactEngine.rule =
"gradient"` runs the rule it replaced, K4'' with A1.1's box gap), the held-flat test at the nodes of a
fixed face (Amendment 4, with the test of Amendment 5; `ContactEngine.held_rule` runs N17's mutants), the count
behind the friction warning (A5.4, `ContactEngine.n_lost`), the impulse-form correction (§4.7),
conditions again (§4.8), damping on the net post-contact force (§4.9, K3'), G2P from the particle's own field
(§4.10), the second projection with no-penetration contact (§4.11), the tallies and the dumps of
`mpm debug contact` (§7). Written from that file, tests/mpm_interface.md and the literature they
cite, never from SRC/. It imports tests/mpm_reference.py (232b) and changes none of its
behaviour: a model with no contact row runs `mpm_reference.Engine.step` itself.

Scope (the C0 ruling): gimp and linear, away from faces, no anti-locking, no image folds, no
`gridvel`, no particle body force b_p; the condition operator is 232b's (walls, then fix).
Sums follow particle storage order (insertion order, clarification A5): `build_engine` undoes
232b's id sort (`storage_order`). Products are evaluated left to right as written (A1).

    python3.12 tests/mpm_contact_reference.py            # fill pending values in the case file
    python3.12 tests/mpm_contact_reference.py --report   # print the C0 summaries

The C5 helpers at the end (conformal ring seeding, the impulse pressure, the semi-ellipse fit,
Hertz in plane strain) serve the engine runs of the C5 decks in tests/mpm_contact_cases.txt.
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import mpm_reference as R  # noqa: E402
from hypo_incremental_reference import (  # noqa: E402
    hypo_increment_from_F,
    hypo_increment_from_F_plane_strain,
    push_stress,
)

CASES_PATH = os.path.join(HERE, "mpm_contact_cases.txt")
PENDING = R.PENDING
NTALLY = 22                 # Amendment 3, A3.9: 16-20 appended; Amendment 4, A4.5: 21
TALLY_NAMES = ("nRows", "accepted", "nPair", "nApproach", "nStick", "nZeroNormal", "nRefused",
               "Jn", "Jt", "W", "nSteps", "JnCum", "JtCum", "WCum", "nApproach2", "nGapOpen",
               "Ed", "EdCum", "nFbGradient", "nFbCentroid", "nFallbackCum", "nHeldFlat")

# Amendment 3 (WP-319): the closest-point normal. The numbers are normative.
EPS_TOUCH = 1e-12           # A3.3: |y| <= EPS_TOUCH h is "touching or overlapping"
EPS_STOP = 1e-14            # A3.3: the relative duality gap that stops the iteration
EPS_FLAT = 1e-12            # A3.3: sine (2D, 3D) below which a triangle or a tetrahedron is flat
MAX_ITER = 64               # A3.3: at the limit the node takes the fallback
EPS_HELD = 1e-6             # A3.5: |projected| <= EPS_HELD |y| is "along the fixed axis"
EPS_FB = 1e-2               # A3.4: a fallback vector shorter than this carries no direction
EPS_CLOSED = 1e-12          # A3.6: closed <=> d <= EPS_CLOSED h
HELD_SEP = 0.5              # A5.2: the share of its own half-extent by which each centre is moved
EPS_LOST = 1e-3             # A5.4: with less than this share of one of its particles a body has nothing to lose
SRC_NONE, SRC_HULL, SRC_GRADIENT, SRC_CENTROID, SRC_HELD = 0, 1, 2, 3, 4
# N17's mutants (`held_rule`): "a5" is the rule. "a35" (HELDNOISE): A3.5 as committed, no held-flat test;
# "angle": no normal when |y'| <= 0.2 |y*|, in place of the test; "fallback": a held-flat node goes to A3.4;
# "one_axis": two held components tested one at a time; "touch": the centres apart at all, no half-extent;
# "largest": A4.2 as first written, the centres' distance against the largest half-extents at the node.
HELD_RULES = ("a5", "a35", "angle", "fallback", "one_axis", "touch", "largest")


class ContactRefused(R.StepRefused):
    """A K6 / K6a refusal (§6): `node` is the lowest refused public node id."""

    def __init__(self, msg, node):
        super().__init__(msg, None)
        self.node = node


def _dot(a, b):
    """Σ_a a_a b_a over the component index ascending, from 0.0 (§5)."""
    s = np.zeros(a.shape[:-1])
    for k in range(a.shape[-1]):
        s = s + a[..., k] * b[..., k]
    return s


def _norm(a):
    return np.sqrt(_dot(a, a))


# --------------------------------------------------------------------------- #
#  Amendment 3 (WP-319): the closest points of two convex hulls               #
# --------------------------------------------------------------------------- #
# Everything below works on D = conv(B) - conv(A): the shortest vector y* of D points from A's
# closest point to B's. Points are relative to the grid node. Scalar Python floats on purpose:
# each product and sum is in the order A3.8 writes it.

def _d(a, b):
    s = 0.0
    for x, y in zip(a, b):
        s += x * y
    return s


def _x3(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def lexmin(P):
    """The lexicographically smallest row of P (compare component 0, then 1, then 2)."""
    return min(map(tuple, P.tolist()))


def support(P, u, sign):
    """The point of P with the largest sign * (u . z); equal products (as doubles) go to the
    lexicographically smallest point, whichever body P is (A3.3: exact under a label swap)."""
    q = np.zeros(P.shape[0])
    for a in range(P.shape[1]):
        q = q + u[a] * P[:, a]
    q = sign * q
    k = np.nonzero(q == q.max())[0]
    return tuple(P[k[0]].tolist()) if k.size == 1 else lexmin(P[k])


def nearest_in_simplex(W):
    """The point of conv(W) nearest the origin, W a list of 1 .. nd + 1 points (A3.3, step 5).
    Returns (y, the points of W that carry it), or (None, W) when the origin is strictly inside a
    full simplex. Candidates in order: vertices, edges, (3D) triangles; the first strictly
    smallest |y|^2 wins."""
    nd = len(W[0])
    k = len(W)
    best, by, bw = math.inf, None, None
    for p in W:
        q = _d(p, p)
        if q < best:
            best, by, bw = q, p, [p]
    for i in range(k):
        for j in range(i + 1, k):
            e = _sub(W[j], W[i])
            ee = _d(e, e)
            if not ee > 0.0:
                continue
            t = -_d(W[i], e) / ee
            if 0.0 < t < 1.0:
                y = tuple(p + t * c for p, c in zip(W[i], e))
                q = _d(y, y)
                if q < best:
                    best, by, bw = q, y, [W[i], W[j]]
    if nd == 3:
        for i in range(k):
            for j in range(i + 1, k):
                for l in range(j + 1, k):
                    e1, e2 = _sub(W[j], W[i]), _sub(W[l], W[i])
                    m = _x3(e1, e2)
                    mm = _d(m, m)
                    if not mm > (EPS_FLAT * EPS_FLAT) * _d(e1, e1) * _d(e2, e2):
                        continue
                    o = tuple(-c for c in W[i])
                    l1 = _d(_x3(o, e2), m) / mm
                    l2 = _d(_x3(e1, o), m) / mm
                    if l1 > 0.0 and l2 > 0.0 and 1.0 - l1 - l2 > 0.0:
                        f = _d(m, W[i]) / mm
                        y = tuple(f * c for c in m)
                        q = _d(y, y)
                        if q < best:
                            best, by, bw = q, y, [W[i], W[j], W[l]]
    if k == nd + 1:
        E = [_sub(p, W[0]) for p in W[1:]]
        o = tuple(-c for c in W[0])
        size = 1.0
        for e in E:
            size *= _d(e, e)
        size = math.sqrt(size)
        if nd == 2:
            def det(a, b):
                return a[0] * b[1] - a[1] * b[0]
            D = det(E[0], E[1])
            if abs(D) > EPS_FLAT * size:
                l1, l2 = det(o, E[1]) / D, det(E[0], o) / D
                if l1 > 0.0 and l2 > 0.0 and 1.0 - l1 - l2 > 0.0:
                    return None, W
        else:
            c = _x3(E[1], E[2])
            D = _d(E[0], c)
            if abs(D) > EPS_FLAT * size:
                l1 = _d(o, c) / D
                l2 = _d(E[0], _x3(o, E[2])) / D
                l3 = _d(E[0], _x3(E[1], o)) / D
                if l1 > 0.0 and l2 > 0.0 and l3 > 0.0 and 1.0 - l1 - l2 - l3 > 0.0:
                    return None, W
    return by, bw


def closest_vector(A, B, h):
    """A3.3. A (nA, nd), B (nB, nd): the particle centres of the two fields at the node, relative
    to it. Returns (y, iterations): y the shortest vector from conv(A) to conv(B), a tuple, or
    None when the hulls touch, overlap, or the iteration limit is reached."""
    A = np.asarray(A, float)
    B = np.asarray(B, float)
    y = _sub(lexmin(B), lexmin(A))
    W = [y]
    for it in range(1, MAX_ITER + 1):
        yy = _d(y, y)
        if not yy > (EPS_TOUCH * h) * (EPS_TOUCH * h):
            return None, it
        w = _sub(support(B, y, -1.0), support(A, y, 1.0))
        if w in W:
            return y, it
        if yy - _d(y, w) <= EPS_STOP * yy:
            return y, it
        y1, W1 = nearest_in_simplex(W + [w])
        if y1 is None:
            return None, it
        if not _d(y1, y1) < yy:
            return y, it
        y, W = y1, W1
    return None, MAX_ITER


def half_extents(lp, V0, u):
    """A3.6: the half-extents of the particles lp (n, nd) along the unit vector u: the ellipsoid of
    semi-axes lp. Equal half-lengths give lp itself, whatever u is; a non-positive one gives the
    equivalent square's or cube's half side."""
    nd = lp.shape[1]
    s = np.zeros(lp.shape[0])
    for a in range(nd):
        s = s + (u[a] * lp[:, a]) * (u[a] * lp[:, a])
    same = np.all(lp == lp[:, :1], axis=1)
    bad = ~np.all(lp > 0.0, axis=1)
    return np.where(bad, 0.5 * (np.sqrt(V0) if nd == 2 else np.cbrt(V0)),
                    np.where(same, lp[:, 0], np.sqrt(s)))


def held_flat(zA, lpA, V0A, zB, lpB, V0B, held, h, rule="a5"):
    """A5.2: are the two sets apart when seen along the held components? z (n, nd) relative to the node, held
    (nd,) bool. Returns (flat, q, e): e the unit vector from A to B along the held components and q the distance
    along it between the two sets once every centre is moved towards the other body by half of its own
    half-extent; flat is q > 0. (False, 0.0, None) when the centres themselves are not apart, (True, 0.0, None)
    with every component held."""
    nd = len(held)
    H = [a for a in range(nd) if held[a]]
    if not H:
        return False, 0.0, None
    if len(H) == nd:
        return True, 0.0, None
    if len(H) == 1:
        a = H[0]
        zu = zA[:, a], zB[:, a]
        if np.min(zu[1]) > np.max(zu[0]):
            sg = 1.0
        elif np.min(zu[0]) > np.max(zu[1]):
            sg = -1.0
        else:
            return False, 0.0, None
        e = tuple(sg if c == a else 0.0 for c in range(nd))
        zu = sg * zu[0], sg * zu[1]
    elif rule == "one_axis":
        for a in H:
            got = held_flat(zA, lpA, V0A, zB, lpB, V0B, np.arange(nd) == a, h)
            if got[0]:
                return got
        return False, 0.0, None
    else:
        y, _ = closest_vector(np.where(held, zA, 0.0), np.where(held, zB, 0.0), h)
        if y is None:
            return False, 0.0, None
        q = math.sqrt(_d(y, y))
        e = tuple(c / q for c in y)
        zu = [np.zeros(len(z)) for z in (zA, zB)]
        for k, z in enumerate((zA, zB)):
            for c in H:
                zu[k] = zu[k] + z[:, c] * e[c]
    sep = 0.0 if rule == "touch" else HELD_SEP
    rA, rB = sep * half_extents(lpA, V0A, e), sep * half_extents(lpB, V0B, e)
    if rule == "largest":
        rA, rB = np.max(rA), np.max(rB)
    q = float(np.min(zu[1] - rB)) - float(np.max(zu[0] + rA))
    return q > 0.0, q, e


class ContactEngine(R.Engine):
    """232b's engine plus the rows of `mpm contact` and the contact step of §4."""

    @classmethod
    def from_engine(cls, eng):
        e = cls.__new__(cls)
        e.__dict__.update(eng.__dict__)
        e.rows = {}             # (A, B), A < B -> mu
        e.tally = np.zeros(NTALLY)
        e.tally[1] = -1.0       # accepted: no contact step attempted in this epoch
        e.nodes_dump, e.grid_dump = [], []
        e.rule = "closest"      # Amendment 3; "gradient" = K4'' with A1.1's box gap (N10's mutant)
        e.fallback = True       # False: N10's second mutant, every fallback is a zero normal
        e.held_rule = "a5"      # Amendments 4 and 5; the others are N17's mutants (HELD_RULES)
        e.n_lost = 0            # A5.4: the <n> of the friction warning, of the last attempt
        return e

    # -- §2.1 ----------------------------------------------------------------
    def contact(self, a, b, mu):
        a, b = int(a), int(b)
        known = set(int(x) for x in np.unique(self.body))
        for c in (a, b):
            if c not in known:
                raise ValueError(f"contact -- body {c} is unknown: no particle carries it")
        if a == b:
            raise ValueError(f"contact -- body {a} is paired with itself")
        if not (math.isfinite(mu) and mu >= 0.0):
            raise ValueError("contact -- -mu must be a finite number >= 0")
        self.rows[(min(a, b), max(a, b))] = float(mu)
        self.tally[0] = len(self.rows)

    # -- §3.1 ----------------------------------------------------------------
    def fields(self):
        C = sorted({b for row in self.rows for b in row})
        fmap = {c: k + 1 for k, c in enumerate(C)}
        fld = np.array([fmap.get(int(b), 0) for b in self.body], dtype=np.int64)
        joined = {(fmap[a], fmap[b]): mu for (a, b), mu in self.rows.items()}
        return C, fld, joined

    # -- the step -------------------------------------------------------------
    def step(self, dt):
        if not self.rows:
            return R.Engine.step(self, dt)      # §1: off is the existing path
        # 232b §6.1, unchanged; a step refused here is no attempt and leaves every tally (A4.5)
        ok = self.grid.admissible(self.x, self.lp, self.basis)
        if not np.all(ok):
            pid = int(self.id[np.argmin(ok)])
            raise R.StepRefused(f"particle {pid} lies outside the grid", pid)
        dtc = self.critical_dt()
        if dt > self.safety * dtc:
            raise R.StepRefused(f"dt {dt!r} > {self.safety} * dt_crit {dtc!r}")
        self.nodes_dump, self.grid_dump, self.n_lost = [], [], 0
        t = self.tally
        t[0] = len(self.rows)
        t[1] = 0.0
        t[2:10] = 0.0
        t[14] = 0.0
        t[15] = 0.0
        t[16] = 0.0
        t[18:20] = 0.0
        t[21] = 0.0
        try:
            out = self._contact_step(dt)
        except R.StepRefused:
            self.nodes_dump, self.grid_dump = [], []
            raise
        t[1] = 1.0
        t[10] += 1.0
        t[11] += t[7]
        t[12] += t[8]
        t[13] += t[9]
        t[17] += t[16]
        t[20] += t[5] + t[18] + t[19]
        return out

    def _gap(self, idx, fA, fB, n, zero, fld, nid, S, nN):
        """Amendment 1, A1.1 (K5', the extent gap test). n is A's outward normal (toward B), x_p and
        lp_p at t_n. l_p = sum_a |n_a| * lp_{p,a}; s_A = max over A's entries (S_ip > 0) of
        (x_p.n + l_p); s_B = min over B's entries of (x_p.n - l_p); d = s_B - s_A (A1.5 order:
        axes ascending from 0.0; max and min are order-free). GIMP and linear grids have no images,
        so the entries are the node's own. Zero-normal nodes take no gap test (d = 0)."""
        nd = self.ndm
        nP = idx.size
        d = np.zeros(nP)
        if nP == 0:
            return d
        pj = np.full(nN, -1, dtype=np.int64)
        pj[idx] = np.arange(nP)
        P, K = nid.shape
        pp = np.repeat(np.arange(P), K)
        j = pj[nid.ravel()]
        keep = (j >= 0) & (S.ravel() > 0.0)
        pp, j = pp[keep], j[keep]
        f = fld[pp]
        inA = f == fA[j]
        inB = f == fB[j]
        nj = n[j]
        xn = np.zeros(pp.size)
        ln = np.zeros(pp.size)
        for a in range(nd):
            xn = xn + self.x[pp, a] * nj[:, a]
            ln = ln + np.abs(nj[:, a]) * self.lp[pp, a]
        sA = np.full(nP, -np.inf)
        sB = np.full(nP, np.inf)
        np.maximum.at(sA, j[inA], (xn + ln)[inA])
        np.minimum.at(sB, j[inB], (xn - ln)[inB])
        return np.where(zero, 0.0, sB - sA)

    def _count_lost(self, mu, free, mA, mB, pA, pB):
        """A5.4: a flag-5 node of a row with friction, with a free component, at which both fields have more than
        EPS_LOST times the largest mass of their own particles there (pA, pB)."""
        self.n_lost += int(mu > 0.0 and len(free) > 0 and mA > EPS_LOST * float(np.max(self.m[pA]))
                           and mB > EPS_LOST * float(np.max(self.m[pB])))

    def _closest_normal(self, idx, fA, fB, mu, GAp, GBp, hp, mA, mB, fld, nid, S, nN):
        """Amendment 3 (A3.1-A3.6), Amendment 4 (A4.3) and Amendment 5 (A5.2): the normal, the gap and the normal's
        source at every pair node. GAp, GBp: the gradients after Amendment 2's zeroing; hp the held components."""
        nd, h, g = self.ndm, self.grid.h, self.grid
        nP = idx.size
        n = np.zeros((nP, nd))
        d = np.zeros(nP)
        src = np.zeros(nP, dtype=int)
        if nP == 0:
            return n, d, src
        pj = np.full(nN, -1, dtype=np.int64)
        pj[idx] = np.arange(nP)
        K = nid.shape[1]
        pp = np.repeat(np.arange(nid.shape[0]), K)
        j = pj[nid.ravel()]
        keep = (j >= 0) & (S.ravel() > 0.0)                       # A3.2: every entry with S > 0
        pp, j, sv = pp[keep], j[keep], S.ravel()[keep]
        o = np.argsort(j, kind="stable")
        pp, j, sv = pp[o], j[o], sv[o]
        cut = np.searchsorted(j, np.arange(nP + 1))
        xi = g.x0 + g.ijk[idx] * h                                # the node's position
        for k in range(nP):
            q = pp[cut[k]:cut[k + 1]]
            w = sv[cut[k]:cut[k + 1]] * self.V[q]
            z = self.x[q] - xi[k]
            a, b = fld[q] == fA[k], fld[q] == fB[k]
            free = [c for c in range(nd) if not hp[k, c]]
            grad = tuple(GAp[k, c] / mA[k] - GBp[k, c] / mB[k] for c in range(nd))   # A3.4 (i)
            a4 = len(free) < nd and self.held_rule != "a35"       # Amendment 4 applies at this node
            skip = False                                          # the mutant "fallback" only
            if a4 and self.held_rule != "angle":                  # A5.2, before A3.3
                flat = held_flat(z[a], self.lp[q[a]], self.V0[q[a]], z[b], self.lp[q[b]], self.V0[q[b]],
                                 hp[k], h, self.held_rule)[0]
                skip = flat and self.held_rule == "fallback"
                if flat and not skip:
                    src[k] = SRC_HELD                             # A4.3: flag 5
                    self._count_lost(mu[k], free, mA[k], mB[k], q[a], q[b])
                    continue
            y, _ = closest_vector(z[a], z[b], h)
            u = None                                              # the direction of the gap
            if y is not None and not skip:
                ny = math.sqrt(_d(y, y))
                yf = tuple(c if i in free else 0.0 for i, c in enumerate(y))          # A3.5
                nf = math.sqrt(_d(yf, yf))
                if a4 and nf <= (0.2 if self.held_rule == "angle" else EPS_HELD) * ny:
                    src[k] = SRC_HELD                             # A4.3: no free part
                    self._count_lost(mu[k], free, mA[k], mB[k], q[a], q[b])
                    continue
                if nf > EPS_HELD * ny and not (len(free) < nd and _d(yf, grad) < 0.0):
                    n[k] = [c / nf for c in yf]
                    u = tuple(c / ny for c in y)
                    src[k] = SRC_HULL
            if u is None and self.fallback:                       # A3.4
                ng = math.sqrt(_d(grad, grad))
                if ng * h > EPS_FB:
                    n[k] = [c / ng for c in grad]
                    src[k] = SRC_GRADIENT
                else:
                    cen = []
                    for sel in (a, b):
                        sw, sx = 0.0, [0.0] * nd
                        for we, ze in zip(w[sel].tolist(), z[sel].tolist()):
                            sw += we
                            for c in range(nd):
                                sx[c] += we * ze[c]
                        cen.append([c / sw for c in sx])
                    dc = tuple(cen[1][c] - cen[0][c] if c in free else 0.0 for c in range(nd))
                    nc = math.sqrt(_d(dc, dc))
                    if nc > EPS_FB * h:
                        n[k] = [c / nc for c in dc]
                        src[k] = SRC_CENTROID
                if src[k]:
                    u = tuple(n[k].tolist())
            if u is None:
                continue                                          # flag 0: no normal, d = 0
            zu = np.zeros(q.size)                                 # A3.6
            for c in range(nd):
                zu = zu + z[:, c] * u[c]
            r = half_extents(self.lp[q], self.V0[q], u)
            d[k] = np.min((zu - r)[b]) - np.max((zu + r)[a])
        return n, d, src

    def _cond_at(self, v, active, full, nodes):
        """The condition operator applied at `nodes` only (§4.8, §4.11)."""
        if nodes.size == 0:
            return v
        tmp = self._apply_conditions(v.copy(), active, full)
        v[nodes] = tmp[nodes]
        return v

    def _contact_step(self, dt):
        g = self.grid
        nd = self.ndm
        nN = g.nnodes
        tally = self.tally
        # 232b §6.2, unchanged (§6.1 is in `step`)
        lam_t = self.load_factor(self.t + dt)
        b = lam_t * self.gravity
        C, fld, joined = self.fields()
        NF = len(C) + 1
        # §4.1 supports at x^n
        nid, S, Gs = g.shape(self.x, self.lp, self.basis)
        sigT = self._cauchy_tensor(self.sig)
        # V (σ·∇S)_a with (σ·∇S)_a = Σ_c σ_ac ∂S/∂x_c, c ascending from 0.0 (§4.2, §5)
        sG = np.zeros(S.shape + (nd,))
        for a in range(nd):
            acc = np.zeros(S.shape)
            for c in range(nd):
                acc = acc + sigT[:, a, c][:, None] * Gs[:, :, c]
            sG[:, :, a] = self.V[:, None] * acc
        # §4.2 per-field P2G; field f's particles in ascending storage index, then entry order
        m = np.zeros((NF, nN))
        p = np.zeros((NF, nN, nd))
        fint = np.zeros((NF, nN, nd))
        fext = np.zeros((NF, nN, nd))
        G = np.zeros((NF, nN, nd))
        for f in range(NF):
            sel = np.nonzero(fld == f)[0]
            if sel.size == 0:
                continue
            flat = nid[sel].ravel()
            mS = S[sel] * self.m[sel, None]
            m[f] = np.bincount(flat, weights=mS.ravel(), minlength=nN)
            for a in range(nd):
                p[f, :, a] = np.bincount(flat, weights=(mS * self.v[sel, a, None]).ravel(), minlength=nN)
                fext[f, :, a] = np.bincount(flat, weights=(mS * b[a]).ravel(), minlength=nN)
                fint[f, :, a] = np.bincount(flat, weights=(-sG[sel, :, a]).ravel(), minlength=nN)
                G[f, :, a] = np.bincount(flat, weights=(self.m[sel, None] * Gs[sel, :, a]).ravel(),
                                         minlength=nN)
        # §3.3 activity, m_ref global
        act = (m > 0.0) & (m > self.masscut * self.m_ref)
        msafe = np.where(act, m, 1.0)
        # §4.4 per-field trial update, undamped, then the full condition operator
        vn = np.where(act[:, :, None], p / msafe[:, :, None], 0.0)
        v1 = np.where(act[:, :, None], vn + dt * (fint + fext) / msafe[:, :, None], 0.0)
        for f in range(NF):
            v1[f] = self._apply_conditions(v1[f], act[f], full=True)
        # §4.5 classification, every node before any correction
        cnt = act.sum(axis=0)
        pair_ids, pA, pB, pmu = [], [], [], []
        k6, k6a = [], []
        for i in np.nonzero(cnt >= 2)[0]:
            fs = np.nonzero(act[:, i])[0]
            if fs.size >= 3:
                k6.append(int(i))
            elif (int(fs[0]), int(fs[1])) in joined:
                pair_ids.append(int(i))
                pA.append(int(fs[0]))
                pB.append(int(fs[1]))
                pmu.append(joined[(int(fs[0]), int(fs[1]))])
            else:
                k6a.append(int(i))
        if k6 or k6a:
            tally[6] = len(k6) + len(k6a)
            node = min(k6 + k6a)
            kind = "K6" if node in k6 else "K6a"
            raise ContactRefused(f"contact: grid node {node} refused ({kind}); step refused, "
                                 f"nothing changed", node)
        idx = np.array(pair_ids, dtype=np.int64)
        fA = np.array(pA, dtype=np.int64)
        fB = np.array(pB, dtype=np.int64)
        mu = np.array(pmu, dtype=float)
        nP = idx.size
        tally[2] = nP
        # §4.6 the normal: Amendment 3's closest points, or K4'' when `rule` is "gradient"
        GA = G[fA, idx]
        GB = G[fB, idx]
        # Amendment 2 (K4''): a component held by `fix` at the node (the fix part of §4.4's
        # operator: the face layer and its ghosts, the face's mask) is zeroed in both gradients
        # before the normal is formed; the dump keeps the raw G (A2.2)
        held = np.zeros((nN, nd), dtype=bool)
        for face, axes in self.fixes:
            fnodes, _ = g.face_nodes(face)
            for ax in axes:
                held[fnodes, ax] = True
        hp = held[idx]
        GAp = np.where(hp, 0.0, GA)
        GBp = np.where(hp, 0.0, GB)
        NA = _norm(GAp)
        NB = _norm(GBp)
        dG = GAp - GBp
        ND = _norm(dG)
        n = np.zeros((nP, nd))
        zero = np.zeros(nP, dtype=bool)                          # no normal: flag 0 or flag 5
        five = np.zeros(nP, dtype=bool)                          # held-flat: flag 5 (A4.3)
        mA = m[fA, idx]
        mB = m[fB, idx]
        if self.rule == "closest":                                # Amendment 3
            n, dgap, src = self._closest_normal(idx, fA, fB, mu, GAp, GBp, hp, mA, mB, fld, nid, S, nN)
            five = src == SRC_HELD
            zero = (src == SRC_NONE) | five
            tally[18] = int((src == SRC_GRADIENT).sum())
            tally[19] = int((src == SRC_CENTROID).sum())
        else:                                                     # K4'' (before Amendment 3)
            for k in range(nP):
                if NA[k] > NB[k]:
                    n[k] = GAp[k] / NA[k]
                elif NB[k] > NA[k]:
                    n[k] = -GBp[k] / NB[k]
                elif ND[k] > 0.0:
                    n[k] = dG[k] / ND[k]
                else:
                    zero[k] = True
            dgap = self._gap(idx, fA, fB, n, zero, fld, nid, S, nN)
        tally[5] = int((zero & ~five).sum())
        tally[21] = int(five.sum())
        # §4.7 the correction on the grid update, in impulse form (normative arithmetic)
        vA0 = v1[fA, idx].copy()
        vB0 = v1[fB, idx].copy()
        vcm = (mA[:, None] * vA0 + mB[:, None] * vB0) / (mA + mB)[:, None]
        vr = vA0 - vB0
        vrn = _dot(vr, n)
        # Amendment 1 (K5'): the gap at every pair node with a non-zero normal (A1.1), the decision
        # (A1.2): not approaching -> flag 1; approaching with d > 0 -> flag 4; else corrected
        shut = dgap <= (EPS_CLOSED * g.h if self.rule == "closest" else 0.0)            # A3.6
        closed = (~zero) & shut
        gapopen = (~zero) & (vrn > 0.0) & (~shut)
        app = (~zero) & (vrn > 0.0) & closed
        w = vr - vrn[:, None] * n
        tt = _norm(w)
        pos = tt > 0.0
        red = np.where(pos, np.minimum(mu * vrn, tt), 0.0)
        cc = np.where(pos, red / np.where(pos, tt, 1.0), 0.0)
        mr = (mA * mB) / (mA + mB)
        dp = -mr[:, None] * (vrn[:, None] * n + cc[:, None] * w)
        stick = app & (mu * vrn >= tt)
        v1[fA, idx] = np.where(app[:, None], vA0 + dp / mA[:, None], vA0)
        v1[fB, idx] = np.where(app[:, None], vB0 - dp / mB[:, None], vB0)
        # A3.7: the dissipated energy, from v^n and the velocities right after §4.7
        vbar = 0.5 * ((vn[fA, idx] - vn[fB, idx]) + (v1[fA, idx] - v1[fB, idx]))
        dE = np.where(app, -_dot(dp, vbar), 0.0)
        # §4.8 conditions again, both fields, at the corrected nodes
        for f in range(NF):
            nodes = np.concatenate([idx[app & (fA == f)], idx[app & (fB == f)]])
            v1[f] = self._cond_at(v1[f], act[f], True, nodes)
        vA1 = v1[fA, idx].copy()
        vB1 = v1[fB, idx].copy()
        dW = np.where(app, 0.5 * mr * (vrn * vrn + red * (2.0 * tt - red)), 0.0)
        tally[3] = int(app.sum())
        tally[15] = int(gapopen.sum())
        tally[4] = int(stick.sum())
        Jn = Jt = W = Ed = 0.0
        for k in range(nP):            # §5: ascending public node id, from 0.0
            if app[k]:
                Jn = Jn + mr[k] * vrn[k]
                Jt = Jt + mr[k] * red[k]
                W = W + dW[k]
                Ed = Ed + dE[k]
        tally[7], tally[8], tally[9], tally[16] = Jn, Jt, W, Ed
        # §4.9 damping on the net post-contact force (K3'), then the FLIP increments
        if self.damping > 0.0:
            for f in range(NF):
                fnet = m[f][:, None] * (v1[f] - vn[f]) / dt
                fnet = fnet - self.damping * np.abs(fnet) * np.sign(vn[f])
                v1[f] = np.where(act[f][:, None], vn[f] + dt * fnet / msafe[f][:, None], 0.0)
                v1[f] = self._apply_conditions(v1[f], act[f], full=True)
        acc = np.where(act[:, :, None], (v1 - vn) / dt, 0.0)
        # §4.10 G2P from the particle's own field
        Sa = np.einsum("pk,pka->pa", S, acc[fld[:, None], nid])
        Sv1 = np.einsum("pk,pka->pa", S, v1[fld[:, None], nid])
        v_new = self.flip * (self.v + dt * Sa) + (1.0 - self.flip) * Sv1
        x_new = self.x + dt * Sv1
        ok_new = g.admissible(x_new, self.lp, self.basis)
        if not np.all(ok_new):
            pid = int(self.id[np.argmin(ok_new)])
            raise R.StepRefused(f"particle {pid} would leave the grid in the step to t = {self.t + dt!r}",
                                pid)
        # §4.11 the second projection, per field, then no-penetration contact
        vs = np.zeros((NF, nN, nd))
        for f in range(NF):
            sel = np.nonzero(fld == f)[0]
            if sel.size == 0:
                continue
            flat = nid[sel].ravel()
            mS = S[sel] * self.m[sel, None]
            ps = np.stack([np.bincount(flat, weights=(mS * v_new[sel, a, None]).ravel(), minlength=nN)
                           for a in range(nd)], axis=1)
            vs[f] = np.where(act[f][:, None], ps / msafe[f][:, None], 0.0)
            vs[f] = self._apply_conditions(vs[f], act[f], full=False)
        sA = vs[fA, idx]
        sB = vs[fB, idx]
        vrn2 = _dot(sA - sB, n)
        app2 = (~zero) & (vrn2 > 0.0) & closed            # A1.3: the first pass's gap verdict
        dp2 = (-mr * vrn2)[:, None] * n
        vs[fA, idx] = np.where(app2[:, None], sA + dp2 / mA[:, None], sA)
        vs[fB, idx] = np.where(app2[:, None], sB - dp2 / mB[:, None], sB)
        for f in range(NF):
            nodes = np.concatenate([idx[app2 & (fA == f)], idx[app2 & (fB == f)]])
            vs[f] = self._cond_at(vs[f], act[f], False, nodes)
        tally[14] = int(app2.sum())
        # §4.12 kinematics and the material, from the particle's own field
        L = np.einsum("pka,pkb->pab", vs[fld[:, None], nid], Gs)
        F_new = (np.eye(nd)[None] + dt * L) @ self.F
        if nd == 3:
            status, deps, R1, J1 = hypo_increment_from_F(self.F, F_new)
        else:
            status, deps, R1, J1 = hypo_increment_from_F_plane_strain(self.F, F_new)
        if np.any(status != 0):
            raise R.StepRefused("kernel status -1: the step fails before any material commits")
        eps_new = self.eps_hat + deps
        sig_hat_new = self.sig0_hat + np.einsum("pij,pj->pi", self.D, eps_new)
        sig_new = push_stress(R1, sig_hat_new)
        # the dumps of §7 (pair nodes ascending by id; fields ascending, then id)
        bodies = [0] + C
        flag = np.where(five, 5, np.where(zero, 0, np.where(gapopen, 4, np.where(~app, 1, np.where(stick, 3, 2)))))
        for k in range(nP):
            fl = int(flag[k])
            vals = [idx[k], fA[k], fB[k], bodies[fA[k]], bodies[fB[k]], fl, mA[k], mB[k]]
            vals += list(GA[k]) + list(GB[k]) + list(n[k])
            vals += list(vA0[k]) + list(vB0[k]) + list(vcm[k])
            if fl in (0, 5):
                vals += [0.0, 0.0, 0.0] + [0.0] * nd
            elif fl in (1, 4):
                vals += [vrn[k], 0.0, 0.0] + [0.0] * nd
            else:
                vals += [vrn[k], tt[k], red[k]] + list(dp[k])
            vals += list(vA1[k]) + list(vB1[k]) + [dW[k] if fl in (2, 3) else 0.0]
            vals += [0.0 if fl in (0, 5) else dgap[k]]     # A1.7: d, the last column
            self.nodes_dump.append(np.array(vals, dtype=float))
        for f in range(NF):
            for i in np.nonzero(act[f])[0]:
                self.grid_dump.append(np.concatenate([[f, i, m[f, i]], G[f, i], p[f, i], v1[f, i],
                                                      acc[f, i], vs[f, i]]))
        # 232b §6.7 / §6.8
        self.x, self.v, self.F, self.R = x_new, v_new, F_new, R1
        self.V = J1 * self.V0
        self.eps_hat, self.sig_hat, self.sig = eps_new, sig_hat_new, sig_new
        self.t += dt
        self._last_active = act
        return act


# --------------------------------------------------------------------------- #
#  Case decks (tests/mpm_contact_cases.txt; spec §10)                          #
# --------------------------------------------------------------------------- #

def parse_cases(path: str = CASES_PATH):
    return R.parse_cases(path)


def ring_particles(cx, cy, Rad, dr, half):
    """Conformal seeding of a disc (C5): ring k has radius r_k = (k + 0.5)·dr and
    n_k = 2·max(1, round(π r_k/dr)) particles at the angles (j + 0.5)·2π/n_k − π/2; each carries
    the ring's annulus area / n_k and lp = √V0/2 per axis. `half`: only the particles with
    x > cx (a half model with its symmetry plane at x = cx; n_k is even, so no particle lies on
    it). Returns x (N, 2), V0 (N,), lp (N, 2)."""
    nr = int(round(Rad / dr))
    xs, vs = [], []
    for k in range(nr):
        rk = (k + 0.5) * dr
        nk = 2 * max(1, int(round(math.pi * rk / dr)))
        V0 = math.pi * (((k + 1) * dr) ** 2 - (k * dr) ** 2) / nk
        for j in range(nk):
            th = (j + 0.5) * 2.0 * math.pi / nk - 0.5 * math.pi
            px, py = cx + rk * math.cos(th), cy + rk * math.sin(th)
            if half and not px > cx:
                continue
            xs.append((px, py))
            vs.append(V0)
    V0 = np.array(vs)
    return np.array(xs), V0, np.repeat((0.5 * np.sqrt(V0))[:, None], 2, axis=1)


def expand_rings(lines):
    """`rings <body> <cx> <cy> <R> <dr> full|half mat <tag> rho <rho>` -> explicit `particle`
    token lines (232b's format), ids after every lattice particle and every explicit id. The
    engine gets exactly these lines as `mpm particle` commands (repr floats round-trip)."""
    rings = [t for t in lines if t[0] == "rings"]
    if not rings:
        return lines
    out = [t for t in lines if t[0] != "rings"]
    grid = R.Grid(R._floats(R._get(lines, "origin")), float(R._get(lines, "h")[0]),
                  [int(v) for v in R._get(lines, "cells")])
    nlat = sum(R._lattice(grid, t[1:])[0].shape[0] for t in lines if t[0] == "body")
    explicit = [int(t[1]) for t in lines if t[0] == "particle"]
    pid = max([nlat - 1] + explicit) + 1
    for t in rings:
        bid = int(t[1])
        cx, cy, Rad, dr = (float(v) for v in t[2:6])
        mat, rho = t[t.index("mat") + 1], t[t.index("rho") + 1]
        x, V0, lp = ring_particles(cx, cy, Rad, dr, t[6] == "half")
        for k in range(x.shape[0]):
            out.append(["particle", str(pid), str(bid), mat, rho, repr(float(V0[k])),
                        "x", repr(float(x[k, 0])), repr(float(x[k, 1])),
                        "lp", repr(float(lp[k, 0])), repr(float(lp[k, 1])),
                        "v", "0.0", "0.0", "s", "0.0", "0.0", "0.0"])
            pid += 1
    return out


PARTICLE_ARRAYS = ("id", "body", "mat", "x", "lp", "V0", "m", "v", "V", "F", "R", "eps_hat",
                   "sig0_hat", "sig_hat", "sig", "lam", "mu", "D", "X0")


def storage_order(eng, lines):
    """Clarification A5: the sums follow particle STORAGE order (insertion: the lattice bodies in
    file order, ids 0.. in seeding order, then the explicit `particle` lines in file order), not
    id order. 232b's `finalize` sorts by id; this puts the arrays back in insertion order."""
    nlat = sum(R._lattice(eng.grid, t[1:])[0].shape[0] for t in lines if t[0] == "body")
    order = np.array(list(range(nlat)) + [int(t[1]) for t in lines if t[0] == "particle"],
                     dtype=np.int64)
    perm = np.searchsorted(eng.id, order)
    assert np.array_equal(eng.id[perm], order), "particle ids are not unique"
    for k in PARTICLE_ARRAYS:
        setattr(eng, k, getattr(eng, k)[perm])
    return eng


def build_engine(lines):
    lines = expand_rings(lines)
    eng = ContactEngine.from_engine(storage_order(R.build_engine(lines), lines))
    for t in R._all(lines, "contact"):
        eng.contact(int(t[0]), int(t[1]), float(t[2]))
    return eng


def run_case(lines) -> dict:
    eng = build_engine(lines)
    dt = float(R._get(lines, "dt")[0])
    steps = int(R._get(lines, "steps")[0])
    bodies = [int(b) for b in np.unique(eng.body)]
    com0 = {b: eng.com(b) for b in bodies}
    res = {"refused": False, "momentum_hist": [np.sum(eng.m[:, None] * eng.v, axis=0)]}
    try:
        for _ in range(steps):
            eng.step(dt)
            res["momentum_hist"].append(np.sum(eng.m[:, None] * eng.v, axis=0))
    except R.StepRefused as exc:
        res["refused"] = True
        res["refused_step"] = np.array([float(len(res["momentum_hist"]))])
        res["refused_id"] = np.array([float(exc.pid if exc.pid is not None else -1)])
        res["contact_refused_node"] = np.array([float(getattr(exc, "node", -1))])
        res["refusal"] = str(exc)
    res["engine"] = eng
    res["momentum"] = np.sum(eng.m[:, None] * eng.v, axis=0)
    res["com_disp_x"] = {b: np.array([eng.com(b)[0] - com0[b][0]]) for b in bodies}
    res["com_disp"] = {b: eng.com(b) - com0[b] for b in bodies}
    res["com_v"] = {b: eng.com_v(b) for b in bodies}
    sel = {b: eng.body == b for b in bodies}
    res["momentum_body"] = {b: np.sum(eng.m[sel[b], None] * eng.v[sel[b]], axis=0) for b in bodies}
    res["KE_body"] = {b: np.array([0.5 * float(np.sum(eng.m[sel[b]] * np.sum(eng.v[sel[b]] ** 2, axis=1)))])
                      for b in bodies}
    res["contact_last"] = eng.tally.copy()
    res["nodes"] = [r.copy() for r in eng.nodes_dump]
    res["grid"] = [r.copy() for r in eng.grid_dump]
    res["fields"] = R.particle_fields(eng)
    return res


def observable(res, obs, args):
    """Spec §10's observables; `momentum <body>` and `KE <body>` are restricted to a body."""
    if obs == "momentum":
        return res["momentum_body"][int(args[0])] if args else res["momentum"]
    if obs == "KE":
        return res["KE_body"][int(args[0])]
    if obs in ("contact_last", "refused_step", "refused_id", "contact_refused_node"):
        return res[obs]
    if obs in ("com_disp_x", "com_disp", "com_v"):
        return res[obs][int(args[0])]
    raise KeyError(obs)


def fill_pending(path: str = CASES_PATH, verbose=True) -> int:
    with open(path, encoding="ascii") as fh:
        text = fh.read().split("\n")
    cases = parse_cases(path)
    out, name, n, cache = [], None, 0, {}
    for line in text:
        tok = line.split()
        if tok and tok[0] == "case":
            name = tok[1]
        elif tok and tok[0] == "end":
            name = None
        if name and tok and tok[0] == "expect" and PENDING in tok:
            if name not in cache:
                if verbose:
                    print(f"  running {name} ...", flush=True)
                cache[name] = run_case(cases[name])
            res = cache[name]
            obs, args, op, vals, tol = R.split_expect(tok[1:])
            assert op == "eq", line
            if obs == "particle_fields":
                out.append(line.replace(PENDING, "fields"))
                for pid, vec in sorted(res["fields"].items()):
                    out.append(R.field_line(pid, vec, res["engine"].ndm))
            elif obs == "contact_nodes":
                out.append(line.replace(PENDING, "nodes"))
                out.extend("cnode " + R._fmt(r) for r in res["nodes"])
            elif obs == "contact_grid":
                out.append(line.replace(PENDING, "grid"))
                out.extend("cgrid " + R._fmt(r) for r in res["grid"])
            else:
                out.append(line.replace(PENDING, R._fmt(observable(res, obs, args))))
            n += 1
            continue
        out.append(line)
    with open(path, "w", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(out))
    return n


def records(lines, key):
    """The `cnode` / `cgrid` / `field` records of a case, as float arrays (labels dropped)."""
    out = []
    for t in lines:
        if t[0] != key:
            continue
        vals = []
        for v in t[1:]:
            try:
                vals.append(float(v))
            except ValueError:
                pass
        out.append(np.array(vals))
    return out


# --------------------------------------------------------------------------- #
#  C5: Hertz in plane strain, the impulse pressure and the semi-ellipse fit    #
# --------------------------------------------------------------------------- #

def hertz_2d(P, Rad, E1, nu1, E2, nu2):
    """Johnson, Contact Mechanics (1985) §4.3, eqs 4.43 and 4.45, a cylinder of radius R on a
    half-plane, P the load per unit length: 1/E* = (1−ν1²)/E1 + (1−ν2²)/E2, a² = 4PR/(πE*),
    p0 = 2P/(πa). Returns (a, p0, E*)."""
    Es = 1.0 / ((1.0 - nu1 ** 2) / E1 + (1.0 - nu2 ** 2) / E2)
    a = math.sqrt(4.0 * P * Rad / (math.pi * Es))
    return a, 2.0 * P / (math.pi * a), Es


def c5_target(a_over_R, Rad, E, nu, g):
    """The C5 load: the cylinder density that makes its weight the Hertz load of a = (a/R)·R."""
    Es = 1.0 / (2.0 * (1.0 - nu ** 2) / E)
    a = a_over_R * Rad
    P = math.pi * a * a * Es / (4.0 * Rad)
    return {"P": P, "a": a, "p0": 2.0 * P / (math.pi * a), "rho_cyl": P / (math.pi * Rad ** 2 * g)}


def _tributary(grid, xs, x_sym):
    h = grid.h
    return np.array([h / 2 if (x_sym is not None and abs(x - x_sym) < 1e-9 * h) else h for x in xs])


def impulse_pressure(node_records, grid, dt, x_sym=None, axis_n=1, axis_t=0):
    """Pressure from the pair-node dump of one accepted step (§7). Field A (the cylinder, the
    lower field) receives dp_i at node i, so the half-space receives −dp_i; the contact force
    on the half-space at node i is dp_i/Δt along −axis_n. Per column (one x) the normal
    components are summed over the column's pair nodes with flag 2 or 3 and divided by the
    tributary width (h; h/2 on the symmetry column x = x_sym): p(x) = Σ dp_{i,n}/(Δt·w).
    Only corrected nodes (flags 2 and 3) count; on a half model (x_sym given) a column with
    x < x_sym is a ghost column outside the body (GIMP padding, about zero impulse) and is dropped:
    kept, the fit's |x − x_sym| folds it onto x_sym + h (Round 3a diagnosis).
    Returns (x sorted, p, P_measured = Σ p·w)."""
    nd = grid.ndm
    off_dp = 8 + 6 * nd + 3          # id..mB (8), GA GB n vA0 vB0 vcm (6·nd), v_rn t red (3)
    cols = {}
    for r in node_records:
        if int(r[5]) not in (2, 3):
            continue
        xi = grid.x0[axis_t] + grid.ijk[int(r[0]), axis_t] * grid.h
        if x_sym is not None and xi < x_sym - 1e-9 * grid.h:
            continue
        cols[xi] = cols.get(xi, 0.0) + r[off_dp + axis_n] / dt
    xs = np.array(sorted(cols))
    f = np.array([cols[x] for x in xs])
    return xs, f / _tributary(grid, xs, x_sym), float(np.sum(f))


def particle_pressure(eng, body, y_top, rho, g, x_sym=None):
    """The bonded control's pressure (no contact dump exists without a row): the half-space's
    top particle row, p = −(σ_yy − σ_geostatic(Y)), at the particles' current x. Reported only."""
    Y0 = eng.X0[:, 1]
    sel = (eng.body == body) & (Y0 > y_top - eng.lp[:, 1] * 1.5)
    x = eng.x[sel, 0]
    p = -(eng.sig[sel, 1] + rho * abs(g) * (y_top - Y0[sel]))
    o = np.argsort(x)
    return x[o], p[o]


def fit_semi_ellipse(x, p, w=None, x0=0.0):
    """Least squares of p(x) = p0·sqrt(1 − ((x − x0)/a)²) for |x − x0| < a, 0 outside, over
    (p0, a): for a given a the best p0 is linear; a by a scan, then golden-section refinement.
    Returns (a, p0, rms)."""
    x = np.abs(np.asarray(x, float) - x0)
    p = np.asarray(p, float)
    w = np.ones_like(p) if w is None else np.asarray(w, float)

    def cost(a):
        s = np.sqrt(np.clip(1.0 - (x / a) ** 2, 0.0, None))
        den = float(np.sum(w * s * s))
        p0 = float(np.sum(w * s * p)) / den if den > 0 else 0.0
        return float(np.sum(w * (p - p0 * s) ** 2)), p0

    span = max(float(np.max(x)), 1e-300)
    grid_a = np.linspace(span / 400, 1.5 * span, 600)
    k = int(np.argmin([cost(a)[0] for a in grid_a]))
    lo, hi = grid_a[max(k - 1, 0)], grid_a[min(k + 1, len(grid_a) - 1)]
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(200):
        c, d = hi - gr * (hi - lo), lo + gr * (hi - lo)
        if cost(c)[0] < cost(d)[0]:
            hi = d
        else:
            lo = c
    a = 0.5 * (lo + hi)
    J, p0 = cost(a)
    return a, p0, math.sqrt(J / max(float(np.sum(w)), 1e-300))


def smooth121(x, f, h, x_sym=None):
    """C5's pre-registered extraction rule (2026-12-04): the [1, 2, 1]/4 filter on the COLUMN
    FORCES f(x), force-conserving, which removes the period-2h (checkerboard) mode exactly. The
    columns are put on the contiguous grid x_k = x_first + k h (missing columns are 0) with one
    zero column added past each end. On a half model (x_sym given, columns at x_sym + k h, k >= 0)
    the full model's column forces are mirrored at the axis: F_0 = 2 f_0, F_-k = F_k = f_k, the
    full filter G is applied and halved back on the axis column, i.e.
        g_0 = f_0/2 + f_1/4,   g_1 = f_0/2 + f_1/2 + f_2/4,   g_k = f_{k-1}/4 + f_k/2 + f_{k+1}/4,
    and sum g = sum f. Returns (x on the contiguous grid, g)."""
    x = np.asarray(x, float)
    f = np.asarray(f, float)
    x_first = float(x_sym) if x_sym is not None else float(x.min()) - h
    k = np.rint((x - x_first) / h).astype(np.int64)
    n = int(k.max()) + 2
    F = np.zeros(n)
    F[k] = f
    if x_sym is not None:
        F[0] = 2.0 * F[0]
        Fe = np.concatenate([[F[1]], F, [0.0]])
    else:
        Fe = np.concatenate([[0.0], F, [0.0]])
    G = 0.25 * Fe[:-2] + 0.5 * Fe[1:-1] + 0.25 * Fe[2:]
    if x_sym is not None:
        G[0] = 0.5 * G[0]
    xs = x_first + np.arange(n) * h
    keep = G != 0.0
    return xs[keep], G[keep]


def c5_measure(node_records, grid, dt, Rad, E1, nu1, E2, nu2, x_sym=0.0, half=True):
    """The C5 gate quantities from one accepted quasi-static step's pair-node dump: the measured
    load P (doubled for a half model, from the unfiltered column forces), and Hertz at it. The
    gate's a and p0 are the semi-ellipse fit of the FILTERED profile (smooth121, pre-registered
    2026-12-04); reported beside them (R rows): the unfiltered fit and the fits of the even and of
    the odd columns alone (each with doubled tributary)."""
    xsym = x_sym if half else None
    x0 = x_sym if half else 0.0
    x, p, Pm = impulse_pressure(node_records, grid, dt, x_sym=xsym)
    P = 2.0 * Pm if half else Pm
    w = _tributary(grid, x, xsym)
    aH, p0H, _ = hertz_2d(P, Rad, E1, nu1, E2, nu2)
    xf, g = smooth121(x, p * w, grid.h, xsym)
    wf = _tributary(grid, xf, xsym)
    a_fit, p0_fit, rms = fit_semi_ellipse(xf, g / wf, wf, x0=x0)
    a_raw, p0_raw, _ = fit_semi_ellipse(x, p, w, x0=x0)
    k = np.rint((x - (x0 if half else x.min())) / grid.h).astype(np.int64)
    out = {"P": P, "a": a_fit, "p0": p0_fit, "rms": rms, "a_hertz": aH, "p0_hertz": p0H,
           "a_ratio": a_fit / aH, "p0_ratio": p0_fit / p0H, "x": x, "p": p, "x_f": xf,
           "p_f": g / wf, "a_raw_ratio": a_raw / aH, "p0_raw_ratio": p0_raw / p0H}
    for tag, sel in (("even", k % 2 == 0), ("odd", k % 2 == 1)):
        if np.count_nonzero(sel) >= 2:
            a_s, p0_s, _ = fit_semi_ellipse(x[sel], p[sel], 2.0 * w[sel], x0=x0)
            out[f"a_{tag}_ratio"], out[f"p0_{tag}_ratio"] = a_s / aH, p0_s / p0H
    return out


def report(path: str = CASES_PATH):
    for name, lines in parse_cases(path).items():
        if not name.startswith("c0_"):
            continue
        res = run_case(lines)
        tl = res["contact_last"]
        print(f"{name}: refused={res['refused']} " +
              " ".join(f"{k}={v:.6g}" for k, v in zip(TALLY_NAMES, tl)) +
              f" flags={[int(r[5]) for r in res['nodes']]} momentum={res['momentum']}")


if __name__ == "__main__":
    if "--report" in sys.argv:
        report()
    else:
        print(f"filled {fill_pending()} pending values in {CASES_PATH}")
