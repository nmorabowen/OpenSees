"""Decks and measures of WP-319's gates (the closest-point contact normal, mode F).

Gates and bands: Ladruno_implementation/319_mpm_contact_normal.md §3, §10 and §12; known limits: §14. Rule: Amendments 3 to 5 of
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
#  N17: bodies whose contact surface is parallel to a fixed face (Amendment 4) #
# --------------------------------------------------------------------------- #
def sheet(basis, cols, clear=0.0, phase=0.0, cover=0.0, T=0.3, mu=0.0, h=0.1, dt=2.0e-4):
    """N17 a, b, e: half a sheet, 1.2 high and `cols` particle columns thick, on the symmetry plane x = 0 (`fix
    xmin x`). It falls past a fixed block whose near face is clear h from it. phase: the sheet's lower end above
    the block's top (y = 1.5), in particle spacings; cover: how far the block reaches under the sheet, also in
    spacings (the ledge of e)."""
    s = h / 2
    t = cols * s
    d = Deck(2, h, (round(1.0 / h), 30), dt, T, mu, basis, gravity=(0.0, -G),
             fix=(("xmin", "x"), ("xmax", "xy")), n_ref=(1.0, 0.0), t_ref=(0.0, -1.0), slide=0.5 * G * T * T)
    top = 1.5
    for i in range(cols):
        for j in range(round(1.2 / s)):
            d.add(1, 1000.0, ((i + 0.5) * s, top + phase * s + (j + 0.5) * s), s)
    i, x0 = 0, t + clear * h - cover * s
    while x0 + (i + 0.5) * s < 1.0:
        for j in range(round(0.5 / s)):
            d.add(2, 1000.0, (x0 + (i + 0.5) * s, top - (j + 0.5) * s), s)
        i += 1
    return d


def sheet3(basis, cols, T=0.2, h=0.1, dt=4.0e-4):
    """N17 f: a's sheet in 3D, 0.2 wide between two rollers, falling along z."""
    s, ny = h / 2, 4
    t, top = cols * s, 0.8
    d = Deck(3, h, (6, ny // 2, 17), dt, T, 0.0, basis, gravity=(0.0, 0.0, -G),
             fix=(("xmin", "x"), ("xmax", "xyz"), ("ymin", "y"), ("ymax", "y")), n_ref=(1.0, 0.0, 0.0),
             t_ref=(0.0, 0.0, -1.0), slide=0.5 * G * T * T)
    for j in range(ny):
        for i in range(cols):
            for k in range(14):
                d.add(1, 1000.0, ((i + 0.5) * s, (j + 0.5) * s, top + (k + 0.5) * s), s)
        i = 0
        while t + (i + 0.5) * s < 0.6:
            for k in range(8):
                d.add(2, 1000.0, (t + (i + 0.5) * s, (j + 0.5) * s, top - (k + 0.5) * s), s)
            i += 1
    return d


def pile3(basis, r=0.5, c=0.049, T=0.2, h=0.1, dt=4.0e-4):
    """N17 f: a quarter of a round pile (radius r cells, rings of particles) on two symmetry planes, falling
    through a fixed collar 0.25 wide. At the nodes of its axis x and y are held and the true normal is radial.
    c: the radius is reduced by c h, because the hull of the collar cuts across the hole (A4.6)."""
    s, out = h / 2, 0.25
    n = max(2, round(out / h) + 1)
    d = Deck(3, h, (n, n, 15), dt, T, 0.0, basis, gravity=(0.0, 0.0, -G),
             fix=(("xmin", "x"), ("ymin", "y"), ("xmax", "xyz"), ("ymax", "xyz")), t_ref=(0.0, 0.0, -1.0),
             slide=0.5 * G * T * T)
    for k in range(round(out / s)):
        rk = (k + 0.5) * s
        m = max(1, round(0.5 * math.pi * rk / s))
        side = math.sqrt(0.25 * math.pi * (((k + 1) * s) ** 2 - (k * s) ** 2) / m)
        body = 1 if rk < r * h else 2
        if body == 1:
            rk -= c * h
        for q in range(m):
            a = (q + 0.5) * 0.5 * math.pi / m
            for z in range(22 if body == 1 else 5):        # pile 0.3 to 1.4, collar 0.65 to 0.9
                zz = (0.3 if body == 1 else 0.65) + (z + 0.5) * s
                d.add(body, 1000.0, (rk * math.cos(a), rk * math.sin(a), zz), (side, side, s))
    return d


def thin(basis, rows, mu=0.3, T=0.5, h=0.1, ratio=1.0):
    """N17 c: N1's block on a slab of `rows` particle rows over a roller base (`fix ymin y`). ratio: the block's
    density over the slab's."""
    s, th, X = h / 2, math.radians(30.0), 3.0
    a, top = G * (math.sin(th) - mu * math.cos(th)), rows * s
    d = Deck(2, h, (round(X / h), 9), 2.0e-3 * h, T, mu, basis, gravity=(G * math.sin(th), -G * math.cos(th)),
             ramp=0.2, fix=(("ymin", "y"), ("xmin", "x"), ("xmax", "x")), n_ref=(0.0, -1.0), t_ref=(1.0, 0.0),
             slide=ramped(a, T, 0.2))
    for j in range(round(0.4 / s)):
        for i in range(round(1.0 / s)):
            d.add(1, 1000.0 * ratio, (0.5 + (i + 0.5) * s, top + (j + 0.5) * s), s)
    for j in range(rows):
        for i in range(round(X / s)):
            d.add(2, 1000.0, ((i + 0.5) * s, (j + 0.5) * s), s)
    return d


def wedge(basis, phi, t1=0.02, T=0.08, h=0.1, v=1.0, dt=2.0e-4):
    """N17 d: two bodies in a channel 0.4 high between two rollers (`fix ymin y`, `fix ymax y`). Their common
    face makes phi degrees with the floor and their particles lie in rows parallel to it. Body 1 is above the
    face and moves at v along x; the faces meet at t1. The deck of -phi is `mirror(wedge(basis, phi))`."""
    s, H, L, p = h / 2, 0.4, 0.6, math.radians(phi)
    delta = t1 * v * math.sin(p)
    t, n = (math.cos(p), math.sin(p)), (-math.sin(p), math.cos(p))      # n: out of the wedge, into body 1
    run, xt = H / math.tan(p), L + 0.1                                  # xt: the wedge's toe
    X = xt + run + L + 0.1
    d = Deck(2, h, (math.ceil(X / h), round(H / h)), dt, T, 0.0, basis, fix=(("ymin", "y"), ("ymax", "y")),
             n_ref=(-n[0], -n[1]), t_ref=(1.0, 0.0))
    m = math.ceil(3 * (X + H) / s)
    for body in (1, 2):
        for i in range(-m, m):
            for j in range(m):
                w = delta + (j + 0.5) * s if body == 1 else -(j + 0.5) * s
                u = (i + 0.5) * s
                x, y = xt + u * t[0] + w * n[0], u * t[1] + w * n[1]
                if not 0.25 * s <= y <= H - 0.25 * s or (x < xt - L if body == 1 else x > xt + run + L):
                    continue
                d.add(body, 1000.0, (x, y), s, (v if body == 1 else 0.0, 0.0))
    return d


# --------------------------------------------------------------------------- #
#  N17 i to l: the same with particles of different size (Amendment 5)         #
# --------------------------------------------------------------------------- #
FINE4 = (0.125,) * 4          # widths of particle columns, rows or rings, in cells


def _widths(w, total):
    """The given widths, then 0.5 ones until `total` cells are full."""
    w = list(w)
    while sum(w) + 0.25 < total:
        w.append(0.5)
    return w


def graded_sheet(basis, A, B, lower=0.0, T=0.2, h=0.1, dt=2.0e-4, long=1.0):
    """N17 i: `sheet` with square particles in columns of the widths A (the sheet, from the plane x = 0 outwards) and B
    (the block, from the contact face; the rest is 0.5). lower: the sheet's lower end is that far below the block's
    top, in cells. long: a particle's length along the contact face over its width across it (1: square)."""
    d = Deck(2, h, (10, 30), dt, T, 0.0, basis, gravity=(0.0, -G), fix=(("xmin", "x"), ("xmax", "xy")),
             n_ref=(1.0, 0.0), t_ref=(0.0, -1.0), slide=0.5 * G * T * T)
    x = 0.0
    for body, cols, y0, H, up in ((1, A, 1.5 - lower * h, 1.2, 1), (2, _widths(B, 10.0 - sum(A)), 1.5, 0.5, -1)):
        for w in cols:
            w *= h
            a = w * long
            for j in range(round(H / a)):
                d.add(body, 1000.0, (x + 0.5 * w, y0 + up * (j + 0.5) * a), (w, a))
            x += w
    return d


def graded_slab(basis, slab, block, mu=0.3, T=0.5, h=0.1, X=3.0):
    """N17 k: `thin` with square particles in rows of the given widths, both lists from the roller base upwards."""
    th = math.radians(30.0)
    a = G * (math.sin(th) - mu * math.cos(th))
    d = Deck(2, h, (round(X / h), 9), 2.0e-3 * h, T, mu, basis, gravity=(G * math.sin(th), -G * math.cos(th)),
             ramp=0.2, fix=(("ymin", "y"), ("xmin", "x"), ("xmax", "x")), n_ref=(0.0, -1.0), t_ref=(1.0, 0.0),
             slide=ramped(a, T, 0.2))
    y = 0.0
    for body, rows, x0, L in ((2, slab, 0.0, X), (1, _widths(block, 4.0), 0.5, 1.0)):
        for w in rows:
            w *= h
            for i in range(round(L / w)):
                d.add(body, 1000.0, (x0 + (i + 0.5) * w, y + 0.5 * w), w)
            y += w
    return d


def graded_pile(basis, A, B, c=0.0, rim=0.0, T=0.2, h=0.1, dt=4.0e-4):
    """N17 j: `pile3` with rings of the widths A (the pile, from the axis) and B (the collar, from its hole). Particles
    are as long as their ring is wide, and 0.5 cells high. The hole is c h wider than the pile, all round.
    rim: the collar's upper rim lies so many cells above a grid line. The grid ends less than one cell outside the
    collar: `fix` has to reach it, or the collar falls with the pile and the deck shows nothing (`collar_stays`)."""
    s = h / 2
    n = max(2, math.ceil(sum(A) + c + sum(B) - 1.0e-9))
    d = Deck(3, h, (n, n, 15), dt, T, 0.0, basis, gravity=(0.0, 0.0, -G),
             fix=(("xmin", "x"), ("ymin", "y"), ("xmax", "xyz"), ("ymax", "xyz")), t_ref=(0.0, 0.0, -1.0),
             slide=0.5 * G * T * T)
    r = 0.0
    for body, W, z0, nz in ((1, A, 0.3, 22), (2, B, 0.65 + rim * h, 5)):
        r += c * h if body == 2 else 0.0
        for w in W:
            w *= h
            rk = r + 0.5 * w
            m = max(1, round(0.5 * math.pi * rk / w))
            side = math.sqrt(0.25 * math.pi * ((r + w) ** 2 - r * r) / m)
            r += w
            for q in range(m):
                a = (q + 0.5) * 0.5 * math.pi / m
                for k in range(nz):
                    d.add(body, 1000.0, (rk * math.cos(a), rk * math.sin(a), z0 + (k + 0.5) * s), (side, side, s))
    return d


def unfold(d: Deck):
    """The full model of a quarter pile: its particles and their images in the two symmetry planes x = 0 and y = 0, on a
    grid with the axis on a node and every side fixed. The exact motion is the quarter's."""
    n = d.cells[0]
    W = n * d.h
    return dataclasses.replace(
        d, cells=(2 * n, 2 * n, d.cells[2]), fix=tuple((f, "xyz") for f in ("xmin", "xmax", "ymin", "ymax")),
        parts=[(b, rho, V0, [W + i * x[0], W + j * x[1], x[2]], list(lp), [i * v[0], j * v[1], v[2]])
               for i in (1, -1) for j in (1, -1) for b, rho, V0, x, lp, v in d.parts])


def collar_stays(d: Deck, x, limit=0.05):
    """The collar (body 2) has not moved by more than `limit` cells along the pile, so the fall is the pile's own. Not an
    assertion: under an xfail for the pile a loose collar must still be an error."""
    q = d.arrays()
    u = np.abs(np.asarray(x).reshape(-1, 3) - q["x"])[q["body"] == 2, 2].max() / d.h
    if u > limit:
        raise RuntimeError(f"the collar moved by {u:.3f} of a cell: `fix` does not hold it, the deck shows nothing")


def channel_ledge(basis, A, B, drop=0.5, T=0.25, h=0.1, dt=2.0e-4):
    """A sheet that falls on a real ledge between two rollers one cell apart, so that every node holds x. The sheet has
    columns of the widths A from the wall x = 0, the fixed block columns B that end at the other wall; the block reaches
    sum(A) + sum(B) - 1 cells under the sheet. drop: height of the fall, in cells. Square particles."""
    d = Deck(2, h, (1, 30), dt, T, 0.0, basis, gravity=(0.0, -G), fix=(("xmin", "x"), ("xmax", "x"), ("ymin", "xy")),
             t_ref=(0.0, -1.0), slide=0.5 * G * T * T)
    for body, cols, x, y0, H, up in ((1, A, 0.0, 0.5 + drop * h, 1.0, 1), (2, B, (1.0 - sum(B)) * h, 0.5, 0.5, -1)):
        for w in cols:
            w *= h
            for j in range(round(H / w)):
                d.add(body, 1000.0, (x + 0.5 * w, y0 + up * (j + 0.5) * w), w)
            x += w
    return d


def backfill(basis, late=False, T=0.2):
    """N17 l: a wall 4 columns thick beside its backfill, both standing on `fix ymin xy`, with friction: nothing can
    slide on that face. late: bodies 3 and 4 as well, half a sheet of half a cell on the roller x = 0 and a block thrown
    at it at 1 m/s from 0.2 away; the row (3, 4) is the caller's."""
    h, s = 0.1, 0.05
    d = Deck(2, h, (16, 10), 2.0e-4, T, 0.3, basis, gravity=(0.0, -G), ramp=0.05,
             fix=(("ymin", "xy"), ("xmin", "x"), ("xmax", "x")))
    for body, x0, nx, y0, ny, v in ((1, 1.0, 4, 0.0, 8, 0.0), (2, 1.2, 8, 0.0, 8, 0.0),
                                    *(((3, 0.0, 1, 0.3, 12, 0.0), (4, 0.25, 6, 0.4, 6, -1.0)) if late else ())):
        for i in range(nx):
            for j in range(ny):
                d.add(body, 1000.0, (x0 + (i + 0.5) * s, y0 + (j + 0.5) * s), s, (v, 0.0))
    return d


def mirror(d: Deck):
    """The deck reflected about its mid-height (2D; the y faces must carry the same condition)."""
    H = d.h * d.cells[1]
    flip = lambda c: [c[0], -c[1]]  # noqa: E731
    return dataclasses.replace(d, n_ref=tuple(flip(d.n_ref)), parts=[
        (b, rho, V0, [x[0], H - x[1]], list(lp), flip(v)) for b, rho, V0, x, lp, v in d.parts])


def exchange(d: Deck):
    """The deck with the tags of bodies 1 and 2 exchanged; particles, order and ids unchanged."""
    return dataclasses.replace(d, n_ref=None, parts=[({1: 2, 2: 1}.get(p[0], p[0]), *p[1:]) for p in d.parts])


def face_depth(d: Deck, x):
    """N17 d: the smallest gap between the two facing surface rows, in particle spacings; negative once the
    faces have gone into each other."""
    n = -np.array(d.n_ref)
    t, s, q = np.array([n[1], -n[0]]), 2.0 * d.parts[0][4][0], d.arrays()
    x = np.asarray(x).reshape(-1, 2)
    w0 = q["x"] @ n
    r1, r2 = (np.nonzero(q["body"] == b)[0] for b in (1, 2))
    r1, r2 = r1[w0[r1] < w0[r1].min() + 0.25 * s], r2[w0[r2] > w0[r2].max() - 0.25 * s]
    u1, w1, u2, w2 = x[r1] @ t, x[r1] @ n, x[r2] @ t, x[r2] @ n
    k = np.argsort(u2)
    u2, w2 = u2[k], w2[k]
    ok = (u1 >= u2[0]) & (u1 <= u2[-1])
    return float((w1[ok] - np.interp(u1[ok], u2, w2) - s).min() / s)


def node_index(d: Deck):
    """ijk of every grid node by id (232a Â§2: the ghost layers are at < 0 and > cells)."""
    import mpm_reference as R
    return R.Grid([0.0] * d.nd, d.h, d.cells).ijk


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
#  Does this build carry Amendments 3 and 4?                                   #
# --------------------------------------------------------------------------- #
NTALLY_A1, NTALLY = 16, 22
MUTATION_H = "SRC/Ladruno_mutation.h"
SOURCE_MARK = "LADRUNO_MUT_OLDNORMAL"


def require_amendment3(ops):
    """Call after the deck is built. Skips ONLY while neither the build nor the source tree has
    WP-319's rule; once the source has it (its mutant is named in SRC/Ladruno_mutation.h), a build that does
    not return 22 tallies fails, so one with Amendment 3 alone (21) cannot pass. Nothing skips silently later."""
    import pathlib

    import pytest
    n = len(ops.mpm("debug", "contact"))
    if n == NTALLY:
        return
    head = pathlib.Path(__file__).resolve().parents[1] / MUTATION_H
    in_source = not head.is_file() or SOURCE_MARK in head.read_text(encoding="utf-8", errors="replace")
    if n == NTALLY_A1 and not in_source:
        pytest.skip("WP-319 (Amendment 3 of tests/mpm_contact_interface.md) is not in this build: `mpm debug "
                    f"contact` returns 16 values, not {NTALLY}, and the source tree does not have the rule either")
    pytest.fail(f"`mpm debug contact` returns {n} values, Amendment 4 (A4.5) says {NTALLY}: this binary has not "
                "got the held-flat rule, or it is stale", pytrace=False)
