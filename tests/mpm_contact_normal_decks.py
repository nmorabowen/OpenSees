"""Decks and measures of WP-319's gates (the closest-point contact normal, mode F).

Gates and bands: Ladruno_implementation/319_mpm_contact_normal.md §3. Rule: Amendment 3 of
tests/mpm_contact_interface.md. Written from those two files, never from SRC/.

A `Deck` is plain data: every particle is explicit, so the same deck goes to the engine
(`commands`, the documented `mpm` commands) and to the numpy oracle (`case_lines`, the grammar of
tests/mpm_contact_cases.txt). Body 1 is the upper / sliding body, body 2 the slab. `n_ref` is the
exact normal from body 1 to body 2, `t_ref` the direction of the slide, `slide` the closed-form
displacement of a rigid block at the end (None when the deck has none).
"""
from __future__ import annotations

import dataclasses
import math

import numpy as np

G = 10.0
SERIES = 9001


@dataclasses.dataclass
class Deck:
    nd: int
    h: float
    cells: tuple
    dt: float
    T: float
    mu: float
    basis: str = "gimp"
    E: float = 1.0e7
    nu: float = 0.3
    gravity: tuple | None = None
    ramp: float = 0.0
    fix: tuple = ()
    n_ref: tuple | None = None
    t_ref: tuple | None = None
    slide: float | None = None
    masscut: float | None = None         # `mpm massCutoff`; 0 where the gate is momentum to round-off
    parts: list = dataclasses.field(default_factory=list)   # (body, rho, V0, x, lp, v)

    @property
    def steps(self):
        return int(round(self.T / self.dt))

    def add(self, body, rho, x, d, v=None):
        """A particle of side lengths d (V0 = their product, lp = half of each)."""
        d = [float(d)] * self.nd if np.isscalar(d) else [float(c) for c in d]
        self.parts.append((body, float(rho), math.prod(d), [float(c) for c in x],
                           [0.5 * c for c in d], [float(c) for c in (v or [0.0] * self.nd)]))

    def arrays(self):
        b, rho, V0, x, lp, v = zip(*self.parts)
        return {"body": np.array(b), "m": np.array(rho) * np.array(V0), "x": np.array(x),
                "lp": np.array(lp), "v": np.array(v)}


def commands(d: Deck):
    """The deck as documented commands, [(name, args)]."""
    c = [("wipe", []), ("model", ["basic", "-ndm", d.nd, "-ndf", d.nd]),
         ("nDMaterial", ["ElasticIsotropic", 1, d.E, d.nu]),
         ("mpm", ["grid", 319, "-origin", *[0.0] * d.nd, "-h", d.h, "-cells", *d.cells,
                  "-basis", d.basis])]
    for k, (b, rho, V0, x, lp, v) in enumerate(d.parts):
        c.append(("mpm", ["particle", k, b, 1, rho, V0, "-x", *x, "-lp", *lp, "-v", *v]))
    c += [("mpm", ["fix", face, axes]) for face, axes in d.fix]
    if d.gravity is not None:
        c.append(("mpm", ["gravity", *d.gravity]))
        if d.ramp > 0.0:
            c.append(("timeSeries", ["Path", SERIES, "-time", 0.0, d.ramp, 1.0e9,
                                     "-values", 0.0, 1.0, 1.0]))
            c.append(("mpm", ["timeSeries", SERIES]))
    if d.masscut is not None:
        c.append(("mpm", ["massCutoff", d.masscut]))
    return c + [("mpm", ["contact", 1, 2, "-mu", d.mu])]


def case_lines(d: Deck):
    """The deck in the case grammar, as token lists (for the oracle: gimp and linear only)."""
    f = lambda v: [repr(float(c)) for c in v]  # noqa: E731
    zero = ["0.0"] * (6 if d.nd == 3 else 3)
    L = [["kind", "run"], ["ndm", str(d.nd)], ["basis", d.basis], ["origin", *f([0.0] * d.nd)],
         ["h", repr(d.h)], ["cells", *map(str, d.cells)], ["material", "1", "elastic", repr(d.E), repr(d.nu)]]
    for k, (b, rho, V0, x, lp, v) in enumerate(d.parts):
        L.append(["particle", str(k), str(b), "1", repr(rho), repr(V0), "x", *f(x), "lp", *f(lp),
                  "v", *f(v), "s", *zero])
    L.append(["contact", "1", "2", repr(d.mu)])
    L += [["fix", face, axes] for face, axes in d.fix]
    if d.gravity is not None:
        L.append(["gravity", *f(d.gravity)])
        if d.ramp > 0.0:
            L.append(["series", "linear", repr(d.ramp)])
    if d.masscut is not None:
        L.append(["masscut", repr(d.masscut)])
    return L + [["flip", "1.0"], ["dt", repr(d.dt)], ["steps", str(d.steps)]]


# --------------------------------------------------------------------------- #
#  Closed forms                                                                #
# --------------------------------------------------------------------------- #
def ramped(a, T, Tr):
    """Displacement at T under an acceleration that rises linearly to a over Tr, then stays."""
    return a * (Tr * Tr / 6.0 + Tr * (T - Tr) / 2.0 + (T - Tr) ** 2 / 2.0) if Tr > 0 else 0.5 * a * T * T


def friction_work(M, mu, deg, s, slide_acc, Tr):
    """mu * the integral of N ds for the ramped slide: N rises with the ramp, so the work is
    mu M g cos(deg) (s - a Tr^2 / 24), a the final acceleration."""
    return mu * M * G * math.cos(math.radians(deg)) * (s - slide_acc * Tr * Tr / 24.0)


# --------------------------------------------------------------------------- #
#  The decks of the gate table                                                 #
# --------------------------------------------------------------------------- #
def flat(off=0.0, ratio=1.0, mu=0.3, basis="gimp", deg=30.0, T=0.5, h=0.1, X=3.0, xb=0.5,
         d1=None, d2=None, ramp=0.2, L=1.0):
    """N1 / N3 / N9 / N13: C4's block (L x 0.4) on its slab, gravity tilted by deg, the slab's top at
    0.4 + off h. `ratio` = the block's density over the slab's. d1, d2: the particle side lengths of the
    block and of the slab (h/2 by default). Rows are laid from the slab's top down, so its top is
    exact whatever `off` is."""
    d1, d2 = d1 or (h / 2, h / 2), d2 or (h / 2, h / 2)
    th, top = math.radians(deg), 0.4 + off * h
    a = G * (math.sin(th) - mu * math.cos(th))
    d = Deck(2, h, (round(X / h), round(1.0 / h)), 2.0e-3 * h, T, mu, basis,
             gravity=(G * math.sin(th), -G * math.cos(th)), ramp=ramp,
             fix=(("ymin", "xy"), ("xmin", "x"), ("xmax", "x")), n_ref=(0.0, -1.0), t_ref=(1.0, 0.0),
             slide=ramped(a, T, ramp) if a > 0 else 0.0)
    for j in range(round(0.4 / d1[1])):
        for i in range(round(L / d1[0])):
            d.add(1, 1000.0 * ratio, (xb + (i + 0.5) * d1[0], top + (j + 0.5) * d1[1]), d1)
    j = 0
    while top - (j + 0.5) * d2[1] > 0.25 * d2[1]:
        for i in range(round(X / d2[0])):
            d.add(2, 1000.0, ((i + 0.5) * d2[0], top - (j + 0.5) * d2[1]), d2)
        j += 1
    return d


def slope(deg, mu=0.3, basis="gimp", h=0.1, T=1.0, X=6.0, ramp=0.2):
    """N2: the block on a slope of `deg` whose particles follow the surface; vertical gravity."""
    th, s = math.radians(deg), h / 2
    t, n = (math.cos(th), -math.sin(th)), (math.sin(th), math.cos(th))
    ytop = 0.4 + X * math.tan(th)
    a = G * (math.sin(th) - mu * math.cos(th))
    d = Deck(2, h, (round(X / h), math.ceil((ytop + 0.4 + 4 * h) / h)), 2.0e-3 * h, T, mu, basis,
             gravity=(0.0, -G), ramp=ramp, fix=(("ymin", "xy"), ("xmin", "x"), ("xmax", "x")),
             n_ref=(-n[0], -n[1]), t_ref=t, slide=ramped(a, T, ramp) if a > 0 else 0.0)
    yb = 0.4 + (X - 1.5) * math.tan(th)
    for j in range(round(0.4 / s)):
        for i in range(round(1.0 / s)):
            u, w = -0.5 + (i + 0.5) * s, (j + 0.5) * s
            d.add(1, 1000.0, (1.5 + u * t[0] + w * n[0], yb + u * t[1] + w * n[1]), s)
    m, ox, oy = math.ceil(2 * X / s), X / 2, 0.4 + (X / 2) * math.tan(th)
    for i in range(-m, m):
        for j in range(m):
            u, w = (i + 0.5) * s, -(j + 0.5) * s
            x = (ox + u * t[0] + w * n[0], oy + u * t[1] + w * n[1])
            if 0.25 * s <= x[0] <= X - 0.25 * s and x[1] >= 0.25 * s:
                d.add(2, 1000.0, x, s)
    return d


def flat3(off=0.0, ratio=1.0, mu=0.3, basis="gimp", deg=30.0, T=0.4, h=0.1, ramp=0.2):
    """N5: a 0.4 x 0.4 x 0.2 block on a slab 0.2 + off h thick, gravity tilted in x."""
    th, s, top = math.radians(deg), h / 2, 0.2 + off * h
    a = G * (math.sin(th) - mu * math.cos(th))
    d = Deck(3, h, (24, 8, 8), 2.0e-3 * h, T, mu, basis,
             gravity=(G * math.sin(th), 0.0, -G * math.cos(th)), ramp=ramp,
             fix=(("zmin", "xyz"), ("xmin", "x"), ("xmax", "x"), ("ymin", "y"), ("ymax", "y")),
             n_ref=(0.0, 0.0, -1.0), t_ref=(1.0, 0.0, 0.0), slide=ramped(a, T, ramp))
    for k in range(4):
        for i in range(8):
            for j in range(8):
                d.add(1, 1000.0 * ratio, (0.4 + (i + 0.5) * s, 0.2 + (j + 0.5) * s, top + (k + 0.5) * s), s)
    k = 0
    while top - (k + 0.5) * s > 0.25 * s:
        for i in range(48):
            for j in range(16):
                d.add(2, 1000.0, ((i + 0.5) * s, (j + 0.5) * s, top - (k + 0.5) * s), s)
        k += 1
    return d


def tilt3(mu=0.3, basis="gimp", deg=30.0, T=0.4, h=0.1, ramp=0.2, dt=2.0e-4, m=(1.0, 1.0, 2.0)):
    """N5: the same slide on a plane of normal (1, 1, 2)/sqrt(6), whose particles follow the plane;
    gravity makes `deg` with the plane's normal, so the closed form is N1's."""
    th, s, X = math.radians(deg), h / 2, 1.2
    m = np.array(m) / np.linalg.norm(m)
    t1 = np.array([1.0, 0.0, 0.0]) - m[0] * m
    t1 /= np.linalg.norm(t1)
    t2 = np.cross(m, t1)
    c0 = np.array([X / 2 + 0.013, X / 2 - 0.021, X / 2 + 0.017])
    a = G * (math.sin(th) - mu * math.cos(th))
    d = Deck(3, h, (12, 12, 16), dt, T, mu, basis,
             gravity=tuple(G * (math.sin(th) * t1 - math.cos(th) * m)), ramp=ramp,
             fix=(("zmin", "xyz"), ("xmin", "x"), ("xmax", "x"), ("ymin", "y"), ("ymax", "y")),
             n_ref=tuple(-m), t_ref=tuple(t1), slide=ramped(a, T, ramp))
    for k in range(4):
        for i in range(6):
            for j in range(6):
                d.add(1, 1000.0, c0 + (-0.1 + (i - 2.5) * s) * t1 + (j - 2.5) * s * t2 + (k + 0.5) * s * m, s)
    q = math.ceil(2 * X / s)
    I, J, K = np.meshgrid(np.arange(-q, q), np.arange(-q, q), np.arange(q), indexing="ij")
    P = (c0 + (I.ravel()[:, None] + 0.5) * s * t1 + (J.ravel()[:, None] + 0.5) * s * t2
         - (K.ravel()[:, None] + 0.5) * s * m)
    ok = (P > 0.25 * s).all(1) & (P[:, 0] < X - 0.25 * s) & (P[:, 1] < X - 0.25 * s)
    for x in P[ok]:
        d.add(2, 1000.0, x, s)
    return d


def disc(R=0.4, off=0.5, mu=0.0, deg=20.0, v=0.0, basis="gimp", T=0.5, h=0.1, X=3.0, xc=None, ramp=0.2):
    """N4 / N16: a disc of rings (ring k at (k + 1/2) h/2) on a flat slab whose top is off a grid line."""
    th, s, top = math.radians(deg), h / 2, 0.4 + off * h
    xc = R + 0.3 if xc is None else xc
    a = G * math.sin(th)
    d = Deck(2, h, (round(X / h), round((0.8 + 2 * R) / h)), 2.0e-3 * h, T, mu, basis,
             gravity=(a, -G * math.cos(th)), ramp=ramp,
             fix=(("ymin", "xy"), ("xmin", "x"), ("xmax", "x")), n_ref=(0.0, -1.0), t_ref=(1.0, 0.0),
             slide=ramped(a if mu == 0.0 else 2.0 / 3.0 * a, T, ramp) + v * T)
    for k in range(round(R / s)):
        r = (k + 0.5) * s
        n = max(4, round(2.0 * math.pi * r / s))
        A = math.pi * (((k + 1) * s) ** 2 - (k * s) ** 2) / n
        for j in range(n):
            q = (j + 0.5) * 2.0 * math.pi / n - 0.5 * math.pi
            d.add(1, 1000.0, (xc + r * math.cos(q), top + R + r * math.sin(q)), math.sqrt(A), (v, 0.0))
    j = 0
    while top - (j + 0.5) * s > 0.25 * s:
        for i in range(round(X / s)):
            d.add(2, 1000.0, ((i + 0.5) * s, top - (j + 0.5) * s), s)
        j += 1
    return d


def corner(basis="gimp", h=0.1, T=0.4):
    """N6: two free blocks thrown at each other corner to corner along the diagonal."""
    s = h / 2
    d = Deck(2, h, (20, 20), 5.0e-4, T, 0.3, basis, E=1.0e6, masscut=0.0)
    for i in range(8):
        for j in range(8):
            d.add(1, 1000.0, (0.5 + (i + 0.5) * s, 0.5 + (j + 0.5) * s), s, (0.5, 0.5))
            d.add(2, 1000.0, (1.0 + (i + 0.5) * s, 1.0 + (j + 0.5) * s), s, (-0.5, -0.5))
    return d


def edge(basis="gimp", h=0.1, T=0.6):
    """N6: a block that slides off the end of its slab and tips over the edge."""
    s = h / 2
    d = Deck(2, h, (24, 12), 2.0e-4, T, 0.3, basis, gravity=(0.0, -G), ramp=0.05, fix=(("ymin", "xy"),))
    for i in range(16):
        for j in range(8):
            d.add(1, 1000.0, (0.4 + (i + 0.5) * s, 0.6 + (j + 0.5) * s), s, (2.0, 0.0))
    for i in range(24):
        for j in range(12):
            d.add(2, 1000.0, ((i + 0.5) * s, (j + 0.5) * s), s)
    return d


def overlap(ov=1.0, nd=2, basis="gimp", h=0.1, v=1.0, T=0.1, shift=0.3, E=1.0e7):
    """N12: two blocks of 4 cells whose faces start ov h INTO each other, closing at v along x: the hulls
    at the nodes between them intersect, so only the fallback can separate the blocks."""
    s = h / 2
    d = Deck(nd, h, (16,) + (14,) * (nd - 1), 2.0e-4, T, 0.0, basis, E=E, masscut=0.0, n_ref=(1.0,) + (0.0,) * (nd - 1))
    rng = range(8)
    for b in (1, 2):
        for k in (rng if nd == 3 else (4,)):
            for j in rng:
                for i in rng:
                    x = 0.8 + shift * h + (0.5 * ov * h - (i + 0.5) * s if b == 1 else -0.5 * ov * h + (i + 0.5) * s)
                    d.add(b, 1000.0, (x, 0.7 + (j - 3.5) * s, 0.7 + (k - 3.5) * s)[:nd], s,
                          ((0.5 * v if b == 1 else -0.5 * v),) + (0.0,) * (nd - 1))
    return d


def floor(wedge=30.0, basis="gimp", h=0.1, v=1.0, T=0.15, gap=0.5):
    """N15: block 1 pushes block 2 along a roller floor (`fix ymin y`); their facing sides lean by
    `wedge` degrees and start gap h apart in x."""
    s, tn = h / 2, math.tan(math.radians(wedge))
    d = Deck(2, h, (20, 10), 2.0e-4, T, 0.0, basis, fix=(("ymin", "y"),))
    for j in range(8):
        y = (j + 0.5) * s
        for i in range(8):
            d.add(1, 1000.0, (0.8 - (i + 0.5) * s + y * tn, y), s, (v, 0.0))
            d.add(2, 1000.0, (0.8 + gap * h + (i + 0.5) * s + y * tn, y), s)
    return d


# --------------------------------------------------------------------------- #
#  Measures                                                                    #
# --------------------------------------------------------------------------- #
class NormalTracker:
    """From the pair-node dump of each step: over the CORRECTED nodes (flags 2 and 3) the largest
    angle between the node's normal and the exact one, the impulse-weighted mean angle, and the
    largest turn of a node's normal between two consecutive steps that both corrected it (degrees)."""

    def __init__(self, n_ref):
        self.ref = None if n_ref is None else np.asarray(n_ref, float)
        self.ang = self.turn = self.J = self.Ja = 0.0
        self.last = {}
        self.first = None

    def step(self, k, nodes, nd):
        cur = {}
        for r in np.asarray(nodes, float).reshape(-1, 13 + 9 * nd):
            if int(r[5]) not in (2, 3):
                continue
            if self.first is None:
                self.first = k
            n = r[8 + 2 * nd:8 + 3 * nd]
            i = int(r[0])
            cur[i] = n
            if self.ref is not None:
                a = _angle(n, self.ref)
                J = r[6] * r[7] / (r[6] + r[7]) * r[8 + 6 * nd]
                self.ang, self.J, self.Ja = max(self.ang, a), self.J + J, self.Ja + J * a
            if i in self.last:
                self.turn = max(self.turn, _angle(n, self.last[i]))
        self.last = cur

    @property
    def mean(self):
        return self.Ja / self.J if self.J > 0.0 else 0.0


def _angle(a, b):
    """Degrees between two unit vectors, accurate near 0."""
    return math.degrees(2.0 * math.atan2(float(np.linalg.norm(a - b)), float(np.linalg.norm(a + b))))


def mean_disp(d: Deck, x, body=1, direction=None):
    """Mass-weighted mean displacement of a body along a direction (t_ref by default)."""
    q = d.arrays()
    s = q["body"] == body
    u = (np.asarray(x).reshape(-1, d.nd) - q["x"])[s] @ np.asarray(direction or d.t_ref, float)
    return float(np.sum(q["m"][s] * u) / np.sum(q["m"][s]))


def mean_vel(d: Deck, v, body=1):
    q = d.arrays()
    s = q["body"] == body
    return (q["m"][s, None] * np.asarray(v).reshape(-1, d.nd)[s]).sum(0) / q["m"][s].sum()


def momentum(d: Deck, v):
    """Sum m v (exact sums) and its scale Sum |m v|."""
    mv = d.arrays()["m"][:, None] * np.asarray(v).reshape(-1, d.nd)
    return np.array([math.fsum(mv[:, a]) for a in range(d.nd)]), math.fsum(np.linalg.norm(mv, axis=1))


# --------------------------------------------------------------------------- #
#  Does this build carry Amendment 3?                                          #
# --------------------------------------------------------------------------- #
NTALLY_A1, NTALLY_A3 = 16, 21
MUTATION_H = "SRC/Ladruno_mutation.h"
SOURCE_MARK = "LADRUNO_MUT_OLDNORMAL"


def require_amendment3(ops):
    """Call after the deck is built. Skips ONLY while neither the build nor the source tree has
    WP-319's rule; once the source has it (its mutant is named in SRC/Ladruno_mutation.h), a build
    without it fails, and so does any other number of tallies. Nothing skips silently later."""
    import pathlib

    import pytest
    q = ops.mpm("debug", "contact")
    n = len(q)
    if n == NTALLY_A3:
        return
    head = pathlib.Path(__file__).resolve().parents[1] / MUTATION_H
    in_source = not head.is_file() or SOURCE_MARK in head.read_text(encoding="utf-8", errors="replace")
    if n == NTALLY_A1 and not in_source:
        pytest.skip("WP-319 (Amendment 3 of tests/mpm_contact_interface.md) is not in this build: `mpm debug "
                    "contact` returns 16 values, not 21, and the source tree does not have the rule either")
    pytest.fail(f"`mpm debug contact` returns {n} values, Amendment 3 (A3.9) says {NTALLY_A3}; the source tree "
                "has WP-319, so this binary is stale or the change is incomplete", pytrace=False)
