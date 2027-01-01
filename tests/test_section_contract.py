"""The contract of a layered shell section (WP-1764): the same questions for every section and every layer law, on ONE section,
without element, Domain or analysis. Needs the command `SectionTest`.

    pytest test_section_contract.py                                the gate
    python test_section_contract.py [section,..|all] [law,..|all] [-v]   the table of red answers
    python test_section_contract.py --known                        the rows for KNOWN, as this build gives them
    python test_section_contract.py --faults                       which question finds which planted fault, all laws
    SEEDS=60 python test_section_contract.py                       ten times more paths, for a change in a layer loop

A new section is one line in SECTIONS, a new law one line in LAWS. Every answer that is red today has a row in KNOWN, exact by
section, question, answer and law, with its size. A red answer without a row fails, one that grew over twice its size fails, and a
row whose answer is green fails until it is taken out. A section that is not named there is forgiven nothing.

`size` compares with _testbed/ref_section.py, which shares no code with OpenSees. The other questions only ask whether a section
agrees with itself: one that is a third too soft passes them all. Errors are divided by the cracking force or moment: 0.1 is a tenth
of it. Units kN and m. Runs in about 5 s.
"""
import functools
import math
import os
import sys
import time

import numpy as np
import pytest

from _testbed import ops
from _testbed.ref_section import J2, LOBATTO5, Bar, Elastic, Section as Reference

pytestmark = [pytest.mark.zone_a]
if not hasattr(ops, "SectionTest"):
    if ops.__name__.startswith("openseespy"):
        pytest.skip("openseespy wheel in use, a build of this fork is required", allow_module_level=True)
    raise ImportError("this build of the fork has no SectionTest")

# ---------------------------------------------------------------- laws: what the layers are made of
T, E1, NU, FT = .2, 3e7, .2, 3e3                          # thickness, and the concrete: modulus, Poisson, tension strength
ES, FY = 200e6, 420e3
SIZE = np.array([FT * T] * 3 + [FT * T * T / 6] * 3 + [FT * T] * 2)        # cracking force and moment
FULL = np.array([1.5e-3] * 3 + [1.5e-2] * 3 + [3e-4] * 2)                  # size of the strains: cracks, yields, crushes a little
BE, BS, BD = (0, 5e-4, 2e-3, 1e-2), (0, 15e3, 30e3, 6e3), (0, 0, 0, .8)
TAIL = (0, 1e-4, 2e-3), (0, 3e3, 3e2), (0, 0, .9)
DEAD = (0, 1e-4, 1e-3, 4e-3), (0, 3e3, .5e3, 0.), (0, 0, .9, .999)         # a tension curve that ends at zero
ANGLE = {4: 0., 5: 90., 6: 30.}                                            # tags of the layers that are bars


def wall(s, *opt, kind="ASDConcrete3D", wrap="PlateFromPlaneStress", bar="Steel02", tail=TAIL):
    """Ten centimetres of concrete on each side and two curtains of bars, symmetric about the middle. s: unit of stress."""
    def f(v):
        return [x * s for x in v]
    ops.nDMaterial(kind, 1, E1 * s, NU, "-Ce", *BE, "-Cs", *f(BS), "-Cd", *BD, "-Te", *tail[0], "-Ts", *f(tail[1]), "-Td", *tail[2], *opt)
    if wrap == "PlateFromPlaneStress":
        ops.nDMaterial(wrap, 2, 1, 1.25e7 * s)
    elif wrap:
        ops.nDMaterial(wrap, 2, 1)
    c = 2 if wrap else 1
    if bar == "Steel02":
        ops.uniaxialMaterial("Steel02", 3, FY * s, ES * s, .02, 18., .925, .15)
    elif bar == "ASDSteel1D":
        ops.uniaxialMaterial("ASDSteel1D", 3, ES * s, FY * s, 600e3 * s, .12, *(("-implex",) if "-implex" in opt else ()))
    else:
        ops.uniaxialMaterial("Hysteretic", 3, FY * s, .0021, 600e3 * s, .05, -FY * s, -.0021, -600e3 * s, -.05, 1., 1., 0., 0., 0.)
    ops.nDMaterial("PlateRebar", 4, 3, 0.)
    ops.nDMaterial("PlateRebar", 5, 3, 90.)
    return [(c, .04), (4, .0008), (5, .0008), (c, .1168), (5, .0008), (4, .0008), (c, .04)]


def plain(s, *mat):
    ops.nDMaterial(mat[0], 1, *mat[1:])
    return [(1, .05)] * 4


def ladruno_j2(s):
    return plain(s, "LadrunoJ2", 1.6e7 * s, 1.2e7 * s, "-iso", "voce", 3e3 * s, 0., 0., 1e5 * s)


def uneven(s):
    """Nothing is symmetric: layers of four thicknesses, and bars at 0, 30 and 90 degrees at three depths."""
    ladruno_j2(s)
    ops.uniaxialMaterial("Steel01", 3, FY * s, ES * s, .01)
    for tag, angle in ANGLE.items():
        ops.nDMaterial("PlateRebar", tag, 3, angle)
    return [(1, .03), (4, .001), (1, .05), (6, .0015), (1, .07), (5, .0008), (1, .0467)]


OWNER = "-implex", "-crackPlanes", 4, 4, 45.
LAWS = {                                                   # name: (layers, is the tangent claimed to be dS/de?)
    "elastic": (lambda s: plain(s, "ElasticIsotropic", E1 * s, NU), True),
    "ladj2": (ladruno_j2, True),
    "j2": (lambda s: plain(s, "J2Plasticity", 1.6e7 * s, 1.2e7 * s, 3e3 * s, 3e3 * s, 0., 1e5 * s), True),
    "uneven": (uneven, True),
    "owner": (lambda s: wall(s, *OWNER, bar="ASDSteel1D"), True),
    "owner-pf": (lambda s: wall(s, *OWNER, bar="ASDSteel1D", wrap="PlateFiber"), True),
    "native": (lambda s: wall(s, *OWNER, "-nativePlaneStress", bar="ASDSteel1D"), True),
    "asd": (lambda s: wall(s), False),
    "asd-tangent": (lambda s: wall(s, "-tangent"), True),
    "asd-pf": (lambda s: wall(s, wrap="PlateFiber"), False),
    "asd-dead": (lambda s: wall(s, tail=DEAD), False),
    "asd-dead-pf": (lambda s: wall(s, wrap="PlateFiber", tail=DEAD), False),
    "hysteretic": (lambda s: wall(s, bar="Hysteretic"), False),
    "rc": (lambda s: wall(s, kind="LadrunoRCConcrete", wrap=None), False),
    "rc-dual": (lambda s: wall(s, "-dualTangent", kind="LadrunoRCConcrete", wrap=None), True),
    "refuses": (lambda s: wall(s, "-autoRegularization", 1., kind="LadrunoRCConcrete", wrap=None), False),   # no element, no length: says no
}
J2_LAWS = "ladj2", "j2", "uneven"                          # the reference has these laws, so `size` walks a path with them


# ---------------------------------------------------------------- sections: how each is made, and what the reference makes of it
def one_law(make):
    """A section that takes one law for its whole depth: not for a wall."""
    return lambda layers, L: make(layers[0][0], L) if len({m for m, _ in layers}) == 1 else False


def layered(layers, L):
    ops.section("LayeredShell", 10, len(layers), *[x for m, t in layers for x in (m, t * L)])


def modified(layers, L):
    layered(layers, L)
    ops.section("LadrunoShellModifier", 11, 10)             # all factors 1: it must pass every question through
    return 11


def middles(layers, body, bar):
    """One point in the middle of each layer; a bar is an area at its depth."""
    top = np.cumsum([t for _, t in layers]) - T / 2
    at = [(z - t / 2, t, m) for z, (m, t) in zip(top, layers)]
    return Reference([(z, t, body) for z, t, m in at if m not in ANGLE], [(z, t, ANGLE[m], bar) for z, t, m in at if m in ANGLE])


def lobatto(*plates):
    """Five points in each plate (middle, thickness), shear factor 5/6."""
    return lambda layers, body, bar: Reference([(z + t / 2 * x, t / 2 * w, body) for z, t in plates for x, w in zip(*LOBATTO5)], k=5 / 6)


SECTIONS = {
    "LayeredShell": (layered, middles),
    "LadrunoShellModifier": (modified, middles),
    "PlateFiber": (one_law(lambda m, L: ops.section("PlateFiber", 10, m, T * L)), lobatto((0., T))),
    "DoublePlateFiber": (one_law(lambda m, L: ops.section("DoublePlateFiber", 10, m, .05 * L, .1 * L)), lobatto((-.075, .05), (.075, .05))),
    "LayeredMembraneSection": (one_law(lambda m, L: ops.section("LayeredMembraneSection", 10, T * L, 4, "-mat", *[m] * 4, "-thick", *[T / 4 * L] * 4)), middles),
}
# Not asked: the two thermal sections (they need laws with a form PlateFiberThermal, and the broker does not know them) and
# RCLayeredMembraneSection (its commit ends the process if the concrete is not OrthotropicRAConcrete).


class Raw:
    """A section in the units of its model, through the command."""
    def __init__(self, h):
        self.h = h

    @classmethod
    def new(cls, tag):
        return cls(ops.SectionTest("new", tag))

    def set(self, e, *held): return ops.SectionTest("strain", self.h, *e, *held)
    def strain(self): return np.array(ops.SectionTest("strain", self.h))
    def force(self): return np.array(ops.SectionTest("force", self.h))
    def tangent(self): return np.array(ops.SectionTest("tangent", self.h))
    def initial(self): return np.array(ops.SectionTest("initial", self.h))
    def commit(self): return ops.SectionTest("commit", self.h)
    def revert(self): return ops.SectionTest("revert", self.h)
    def copy(self): return type(self)(ops.SectionTest("copy", self.h))
    def save(self, *beside): return ops.SectionTest("save", self.h, *beside)
    def parameter(self, *words): return ops.SectionTest("parameter", self.h, *words)

    def restore(self, rec, live):
        h = ops.SectionTest("restore", rec, *((self.h,) if live else ()))
        return None if h < 0 else self if live else type(self)(h)


class Section:
    """One section in units of L metres and F kilonewtons; strains go in and forces come out in m and kN."""
    def __init__(self, name, law, L=1., F=1., raw=Raw, like=None):
        if like is not None:
            self.__dict__.update(like.__dict__)
            self.raw = raw
            return
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        self.layers = LAWS[law][0](F / L ** 2)
        tag = SECTIONS[name][0](self.layers, L)
        if tag is False:
            raise LookupError("this section does not take this law")
        self.tag, self.raw = tag or 10, raw.new(tag or 10)
        n = self.n = len(self.raw.strain())
        self.into = np.array([1.] * 3 + [1 / L] * 3 + [1.] * 2)[:n]
        self.out = np.array([L / F] * 3 + [1 / F] * 3 + [L / F] * 2)[:n]

    def same(self, raw): return raw and Section(None, None, raw=raw, like=self)
    def _matrix(self, a): return a.reshape(self.n, self.n) * np.outer(self.out, self.into)
    def set(self, e): return self.raw.set(e[:self.n] * self.into)
    def held(self, e): return self.raw.set(e[:self.n] * self.into, "-held")      # asked again at the commit, as the update after a revert
    def force(self): return self.raw.force() * self.out
    def strain(self): return self.raw.strain() / self.into
    def tangent(self): return self._matrix(self.raw.tangent())
    def initial(self): return self._matrix(self.raw.initial())
    def revert(self): return self.raw.revert()
    def save(self, *beside): return self.raw.save(*beside)
    def copy(self): return self.same(self.raw.copy())
    def twin(self): return self.same(self.raw.new(self.tag))
    def restore(self, rec, live): return self.same(self.raw.restore(rec, live))

    def step(self, e):
        if self.set(e) != 0:
            raise RuntimeError("strain refused")
        f = self.force()
        self.tangent()
        if self.raw.commit() != 0:
            raise RuntimeError("commit refused")
        return f

    def walk(self, path): return np.array([self.step(e) for e in path])


STEPS, SEEDS = 12, tuple(range(1, int(os.environ.get("SEEDS", 6)) + 1))


@functools.lru_cache(None)
def path(seed, size=1.):
    """STEPS strains and three more. Cyclic and not proportional."""
    t = np.arange(1, STEPS + 4)[:, None] / STEPS
    r = np.random.default_rng(seed)
    a, b, c = (r.uniform(-1, 1, 8) for _ in range(3))
    return size * FULL * (a * t + .5 * b * np.sin(4 * t) + c * t * t)


def worst(d):
    d = np.abs(d).max()
    return float(d) if d == d else math.inf


def apart(a, b): return worst((a - b) / SIZE[:np.shape(a)[-1]])
def off_strain(a, b): return worst((a - b) / FULL[:len(a)])


def stiff(a, b, k0):
    s = np.sqrt(np.abs(np.diag(k0)))
    return worst((a - b) / np.outer(s, s))


# ---------------------------------------------------------------- the questions: each yields (what, how far). Limits in CHECKS
def size(new, law, seed):
    """The initial tangent, and the forces of a path, are those of the reference."""
    if seed > 1:
        return
    s = new()
    k, p = reference(new.section, law, tuple(s.layers), s.n)
    k0 = s.initial()
    yield "initial tangent", stiff(k0, k, k0)
    if p is not None:
        yield "path", apart(s.walk(path(seed)), p)


@functools.lru_cache(None)
def reference(section, law, layers, n):
    """Initial tangent and forces of the path, of the first n components; the others stay without strain."""
    make, bar = SECTIONS[section][1], Bar(ES, FY, .01 / .99 * ES)            # Steel01 with b = .01
    p = None
    if law in J2_LAWS + ("elastic",):
        p = make(layers, Elastic(E1, NU) if law == "elastic" else J2(28.8e6, NU, 3e3, 1e5), bar).walk(path(1) * (np.arange(8) < n))[:, :n]
    return make(layers, Elastic(28.8e6 if law in J2_LAWS else E1, NU), bar).tangent()[:n, :n], p      # K = 1.6e7, G = 1.2e7: E = 2.88e7, nu = .2


def initial(new, law, seed):
    """The initial tangent is dS/de of a new section, and is the same matrix after any history."""
    s = new()
    k0, fd, h = s.initial(), np.zeros((s.n, s.n)), 1e-5     # with a smaller h ASDConcrete3D shows an offset of 1e-8 E
    for j, d in enumerate(h * np.eye(s.n)):
        s.set(d)
        p = s.force()
        s.set(-d)
        fd[:, j] = (p - s.force()) / (2 * h)
    yield "of a new section", stiff(k0, fd, k0)
    s = new()
    k0 = s.initial()
    s.walk(path(seed)[:STEPS])
    yield "after the path", stiff(s.initial(), k0, k0)
    s.set(3 * path(seed)[STEPS])
    yield "in a trial", stiff(s.initial(), k0, k0)


def tangent(new, law, seed):
    """D = dS/de, column by column, at trial states on the path, with the curvature as it is and turned. At a kink either side may hold."""
    if not LAWS[law][1]:
        return
    for what, turn in (("curvature +", 1.), ("curvature -", -1.)):
        s = new()
        k0 = s.initial()
        unit, most = np.sqrt(np.abs(np.diag(k0))), 0.
        for e in (path(seed)[:STEPS] * [1, 1, 1, turn, turn, turn, 1, 1])[:, :s.n]:
            s.set(e)
            D, f = s.tangent(), s.force()
            for j in range(s.n):
                h = 1e-7 if 2 < j < 6 else 1e-8
                d = h * np.eye(s.n)[j]
                s.set(e + d)
                p = (s.force() - f) / h
                s.set(e - d)
                m = (f - s.force()) / h
                most = max(most, min(worst((D[:, j] - x) / unit / unit[j]) for x in (p, m, (p + m) / 2)))
            s.step(e)
        yield what, most


def ask(new, law, seed):
    """Reading changes nothing, and the answer does not depend on the trials before it."""
    s, p = new(), path(seed)
    s.walk(p[:STEPS])
    e = p[STEPS]
    s.set(e)
    f, D, k0 = s.force(), s.tangent(), s.initial()
    yield "read twice", max(apart(f, s.force()), stiff(D, s.tangent(), k0))
    s.set(e)
    yield "set twice", apart(f, s.force())
    for k in (6., -6.):
        s.set(p[STEPS - 1] + k * (e - p[STEPS - 1]))
        s.force(), s.tangent()
        s.set(e)
        yield "after a far trial", apart(f, s.force())


def revert(new, law, seed):
    """A refused trial leaves nothing: not in the force, not in the strain that is shown, not in the steps after it."""
    p = path(seed)
    ref = new().walk(p)
    s = new()
    s.walk(p[:STEPS])
    f, e = s.force(), s.strain()
    s.set(4 * p[STEPS])
    s.force(), s.tangent()
    s.revert()
    yield "at once: force", apart(f, s.force())
    yield "at once: strain", off_strain(e, s.strain())
    s.held(p[STEPS - 1])
    yield "asked again: force", apart(f, s.force())
    yield "path after", apart(ref[STEPS:], s.walk(p[STEPS:]))


def wild(new, law, seed):
    """Strains of 1e10, of 1e200 and nan are refused, or answered with a number; and nothing of them is left after the revert."""
    p = path(seed)
    ref = new().walk(p)
    s = new()
    s.walk(p[:STEPS])
    for x in ("1e10", "1e200", "nan"):
        heard = s.set(float(x) * np.sign(p[STEPS])) != 0
        yield "silent nan at " + x, 0. if heard or np.isfinite(s.force()).all() else 1.
        s.revert()
    yield "path after", apart(ref[STEPS:], s.walk(p[STEPS:]))


def restore(new, law, seed):
    """Save, go on, come back: into a new object, as after `wipe`, and into the same one. Two equal sections write equal records."""
    p = path(seed)
    ref = new().walk(p)
    s = new()
    s.walk(p[:STEPS])
    f, e = s.force(), s.strain()
    w = s.twin()
    w.walk(p[:STEPS])
    w.force()
    r = s.save()
    a, b = (np.array(ops.SectionTest("record", x)) for x in (r, w.save()))
    yield "same record", 0. if np.array_equal(a, b, equal_nan=True) else 1.
    k0 = s.initial()
    n = s.restore(r, False)
    yield "new: read", 0. if n else 1.
    if n:
        yield "new, at once: force", apart(f, n.force())
        yield "new, at once: strain", off_strain(e, n.strain())
        n.held(p[STEPS - 1])
        yield "new, asked again: force", apart(f, n.force())
        yield "new: initial tangent", stiff(n.initial(), k0, k0)
        yield "new: path after", apart(ref[STEPS:], n.walk(p[STEPS:]))
    s.step(-p[STEPS])
    s.set(3 * p[STEPS])
    s.force(), s.tangent()
    s = s.restore(r, True)
    yield "live: read", 0. if s else 1.
    if s:
        yield "live, at once: force", apart(f, s.force())
        yield "live, at once: strain", off_strain(e, s.strain())
        s.held(p[STEPS - 1])
        yield "live, asked again: force", apart(f, s.force())
        yield "live: path after", apart(ref[STEPS:], s.walk(p[STEPS:]))


def copy(new, law, seed):
    """A copy of a used section goes on like it, and neither feels the other."""
    p = path(seed)
    ref = new().walk(p)[STEPS:]

    def used():
        s = new()
        s.walk(p[:STEPS])
        return s, s.copy()
    s, c = used()
    s.walk(-p[:2])
    yield "the copy goes on", apart(ref, c.walk(p[STEPS:]))
    s, c = used()
    c.walk(-p[:2])
    yield "the first one goes on", apart(ref, s.walk(p[STEPS:]))
    s, _ = used()
    r, c = s.save(), s.copy()
    c.walk(-p[:2])
    c.save(r)
    n = s.restore(r, False)
    yield "saved beside the first one", apart(ref, n.walk(p[STEPS:])) if n else 1.


def parameter(new, law, seed):
    """A parameter reaches every layer, and answers that were read before it are not given again."""
    if seed > 2:
        return
    p = path(seed)
    s = new()
    e = p[0] * .01
    s.set(e)
    f, k0 = s.force(), s.initial()
    s.tangent()
    q = s.raw.parameter("E")
    if law in ("elastic", "asd"):
        yield "E is taken", 0. if q > 0 else 1.
    if q < 0:
        return
    ops.SectionTest("update", q, 1.1 * E1)
    if law == "elastic":
        yield "read after the update", max(apart(1.1 * f, s.force()), stiff(s.tangent(), 1.1 * k0, k0), stiff(s.initial(), 1.1 * k0, k0))
        s.set(e)
        yield "every layer", apart(1.1 * f, s.force())
        m = e * [1, 1, 1, 0, 0, 0, 1, 1]
        s.set(m)
        f = s.force()[:3]
        q = s.raw.parameter("fiber", 2, "E")
        ops.SectionTest("update", q, 2.2 * E1) if q > 0 else None
        s.set(m)
        g = s.force()[:3] / f
        yield "one layer", 0. if q > 0 and (1.01 < g).all() and (g < 1.99).all() else 1.
    else:                                                   # the same, read before the parameter or not
        s.walk(p[:3])
        a = s.force(), s.tangent(), s.initial()
        b = new()
        ops.SectionTest("update", b.raw.parameter("E"), 1.1 * E1)
        b.walk(p[:3])
        yield "read before or not", max(apart(a[0], b.force()), stiff(a[1], b.tangent(), k0), stiff(a[2], b.initial(), k0))


def units(new, law, seed):
    """The same section in N-m, N-mm, kN-mm and MN-m, with small strains and with strains five times larger."""
    for much in (1., 5.):
        ref = new().walk(path(seed, much))
        for what, L, F in (("N-m", 1., 1e3), ("N-mm", 1e3, 1e3), ("kN-mm", 1e3, 1.), ("MN-m", 1., 1e-3)):
            try:
                far = apart(ref, new(L=L, F=F).walk(path(seed, much)))
            except RuntimeError:
                far = 1.
            yield what, far


def mirror(new, law, seed):
    """Turned over, that is with the curvature of the other sign, a symmetric layup gives the same forces and the turned moments."""
    if law == "uneven":
        return
    turn, p = np.array([1, 1, 1, -1, -1, -1, 1, 1.]), path(seed)
    s = new()
    a = s.walk(p)
    yield "turned over", apart(a, new().walk(p * turn) * turn[:s.n])


def shared(new, law, seed):
    """What the caller holds does not move when another answer, or another section, is asked."""
    if seed > 1:
        return
    s = new()
    s.walk(path(1)[:STEPS])
    o = s.twin()
    o.set(path(2)[3])
    s.set(path(1)[STEPS])
    what = "own tangent, by its initial one", "tangent, by another section", "force, by another section", "initial tangent, by another section"
    yield from zip(what, ops.SectionTest("shared", s.raw.h, o.raw.h))


def threads(new, law, seed):
    """32 copies on 1 and on 4 threads give the same bits. Asked of the sections that let themselves be run by several."""
    if seed > 2:
        return
    s = new()
    if ops.SectionTest("threads", s.raw.h):
        a, b = (ops.SectionTest("threads", s.raw.h, 32, n, *path(seed)[:8, :s.n].ravel()) for n in (1, 4))
        yield "bits", 0. if a == b else 1.


def refusal(new, law, seed):
    """One layer that refuses a strain is heard."""
    if seed == 1:
        yield "heard", 0. if new().set(path(1)[3]) != 0 else 1.


def what_it_is(new, law, seed):
    """Moments have the sign against their curvature, and elastic layers give a symmetric matrix."""
    if law == "elastic" and seed == 1:
        k = new().initial()
        if len(k) == 8:
            yield "moment against its curvature", 0. if (np.diag(k)[3:6] < 0).all() else 1.
        yield "symmetric", stiff(k, k.T, k)


CHECKS = {c.__name__: (c, limit) for c, limit in (
    (size, 1e-6), (initial, 2e-3), (tangent, 1e-3), (ask, 1e-6), (revert, 1e-6), (wild, 1e-6), (restore, 1e-6), (copy, 1e-6), (parameter, 1e-5),
    (units, 1e-4), (mirror, 1e-6), (shared, 0.), (threads, 0.), (refusal, 0.), (what_it_is, 1e-12))}


def case(check, section, law, raw=Raw):
    """{answer: (the largest over the seeds, how many seeds are red)}, or None if the question is not for this pair."""
    ask_it, limit = CHECKS[check]
    if (law == "refuses") != (check == "refusal"):
        return None

    def new(**units): return Section(section, law, raw=raw, **units)
    new.section = section
    out = {}
    for seed in SEEDS:
        try:
            answers = list(ask_it(new, law, seed))
        except LookupError:
            return None
        except RuntimeError as x:
            answers = [(str(x), 1.)]
        for what, far in answers:
            most, red = out.get(what, (0., set()))
            out[what] = max(most, far), red | (set() if far <= limit else {seed})
    return {what: (far, len(red)) for what, (far, red) in out.items()}


# ---------------------------------------------------------------- what is red today
# Under each cause: sections | question | answer | the largest that was seen and the laws that gave it; ...
# Exact names only, no patterns: a pattern would forgive a new section whatever its name happens to fit.
# `python test_section_contract.py --known` prints the block as the build gives it.
TODAY = """
# no issue: recvSelf of a new object deletes an array that was never set. SectionTest refuses it, a model can crash
LayeredMembraneSection | restore | new: read | 1 elastic ladj2 j2
LayeredMembraneSection | copy | saved beside the first one | 1 elastic ladj2 j2
# #1574: K0 is the tangent of the moment, and that one is not condensed before the first strain
PlateFiber DoublePlateFiber | size | initial tangent | 0.062 ladj2 j2
PlateFiber DoublePlateFiber | initial | of a new section | 0.063 ladj2 j2
PlateFiber | initial | after the path | 0.98 ladj2 j2
PlateFiber DoublePlateFiber | initial | in a trial | 0.99 ladj2 j2
DoublePlateFiber | initial | after the path | 0.97 ladj2 j2
# #1574 and #1497 (PR #1703): K0 is the tangent of the moment, and the law has none after a restore
PlateFiber | restore | new: initial tangent | 49 ladj2; 4.6 j2
DoublePlateFiber | restore | new: initial tangent | 36 ladj2; 5.1 j2
# the last bit decides, no issue: ASDConcrete3D -tangent in PlateFromPlaneStress, 3 paths of 30 and not always the same ones
LayeredShell LadrunoShellModifier | ask | after a far trial | 0.034 asd-tangent
# #1741, #1644 (PR #1747): the strain across a layer
LayeredShell LadrunoShellModifier | ask | after a far trial | 3.7e-05 asd-pf; 4 asd-dead-pf
LayeredShell LadrunoShellModifier | ask | set twice | 0.0045 asd-dead-pf
LayeredShell LadrunoShellModifier | revert | path after | 5.9e-05 asd-dead-pf
LayeredShell LadrunoShellModifier | restore | new: path after | 5.9e-05 asd-dead-pf
LayeredShell LadrunoShellModifier | restore | live: path after | 5.9e-05 asd-dead-pf
LayeredShell LadrunoShellModifier | units | N-mm | 0.0007 asd-dead
LayeredShell LadrunoShellModifier | units | kN-mm | 0.88 asd-dead; 0.013 asd-dead-pf
LayeredShell LadrunoShellModifier | units | MN-m | 0.0007 asd-dead
# no issue: no answer to an old strain before a new one comes, after a revert or a restore. In the section
LayeredMembraneSection | restore | live, at once: force | 63 elastic; 1.2 ladj2 j2
LayeredMembraneSection | restore | live, at once: strain | 3.6 elastic ladj2 j2
LayeredShell LadrunoShellModifier | revert | at once: force | 94 elastic; 1.3 ladj2 j2; 1.2 uneven; 53 owner native; 54 owner-pf; 8.9 asd asd-tangent asd-dead hysteretic; 6 asd-pf rc rc-dual; 5.7 asd-dead-pf
LayeredShell LadrunoShellModifier | revert | at once: strain | 7.3 elastic ladj2 j2 uneven owner owner-pf native asd asd-tangent asd-pf asd-dead asd-dead-pf hysteretic rc rc-dual
PlateFiber | revert | at once: force | 1e+02 elastic; 1.4 ladj2 j2
PlateFiber DoublePlateFiber | revert | at once: strain | 7.3 elastic ladj2 j2
DoublePlateFiber | revert | at once: force | 87 elastic; 1.2 ladj2 j2
LayeredShell LadrunoShellModifier | restore | new, at once: force | 27 elastic; 1.2 ladj2 j2 uneven; 2.5 owner native asd asd-tangent asd-dead hysteretic; 8.6 rc rc-dual
LayeredShell LadrunoShellModifier | restore | new, at once: strain | 2 elastic ladj2 j2 uneven owner owner-pf native asd asd-tangent asd-pf asd-dead asd-dead-pf hysteretic rc rc-dual
LayeredShell LadrunoShellModifier | restore | live, at once: force | 64 elastic; 1.2 ladj2 uneven; 1.6 j2; 6.1 owner native asd asd-tangent asd-dead hysteretic; 8.6 rc rc-dual
LayeredShell LadrunoShellModifier | restore | live, at once: strain | 4.9 elastic ladj2 j2 uneven owner owner-pf native asd asd-tangent asd-pf asd-dead asd-dead-pf hysteretic rc rc-dual
PlateFiber | restore | new, at once: force | 28 elastic; 1.2 ladj2 j2
PlateFiber DoublePlateFiber | restore | new, at once: strain | 2 elastic ladj2 j2
PlateFiber | restore | live, at once: force | 68 elastic; 1.2 ladj2; 1.7 j2
PlateFiber DoublePlateFiber | restore | live, at once: strain | 4.9 elastic ladj2 j2
DoublePlateFiber | restore | new, at once: force | 25 elastic; 1 ladj2 j2
DoublePlateFiber | restore | live, at once: force | 59 elastic; 1 ladj2; 1.5 j2
# #1603: the law computes the stress of the commit again. With -implex it is the bar, ASDSteel1D
LayeredShell LadrunoShellModifier | revert | asked again: force | 0.13 owner native; 0.12 owner-pf; 0.11 asd asd-tangent hysteretic; 0.084 asd-pf; 0.076 asd-dead; 0.083 asd-dead-pf
LayeredShell LadrunoShellModifier | restore | new, asked again: force | 0.13 owner native; 0.12 owner-pf; 0.11 asd asd-tangent hysteretic; 0.084 asd-pf; 0.076 asd-dead; 0.083 asd-dead-pf
LayeredShell LadrunoShellModifier | restore | live, asked again: force | 0.13 owner native; 0.12 owner-pf; 0.11 asd asd-tangent hysteretic; 0.084 asd-pf; 0.076 asd-dead; 0.083 asd-dead-pf
# no issue: nan goes in, nan comes out, and the code says success. In the section and the law
LayeredShell LadrunoShellModifier | wild | silent nan at nan | 1 elastic ladj2 j2 uneven owner owner-pf native asd asd-tangent asd-pf asd-dead asd-dead-pf hysteretic
LayeredShell LadrunoShellModifier PlateFiber DoublePlateFiber LayeredMembraneSection | wild | silent nan at 1e200 | 1 j2
PlateFiber DoublePlateFiber LayeredMembraneSection | wild | silent nan at nan | 1 elastic ladj2 j2
# the tangent of ASDConcrete3D -tangent is a finite difference itself
LayeredShell LadrunoShellModifier | tangent | curvature + | 0.0086 asd-tangent
LayeredShell LadrunoShellModifier | tangent | curvature - | 0.0086 asd-tangent
# #1723: getCopy of LadrunoJ2 and LadrunoRCConcrete is virgin
LayeredShell LadrunoShellModifier | copy | the copy goes on | 1.1 ladj2; 1 uneven; 2.6 rc rc-dual
PlateFiber | copy | the copy goes on | 1.2 ladj2
DoublePlateFiber | copy | the copy goes on | 1 ladj2
LayeredMembraneSection | copy | the copy goes on | 0.78 ladj2
# as #1723, no issue: getCopy of the J2Plasticity family is virgin
LayeredShell LadrunoShellModifier | copy | the copy goes on | 1.1 j2
PlateFiber | copy | the copy goes on | 1.2 j2
DoublePlateFiber | copy | the copy goes on | 1 j2
LayeredMembraneSection | copy | the copy goes on | 0.78 j2
# as #1723, no issue: getCopy of Steel02 is virgin
LayeredShell LadrunoShellModifier | copy | the copy goes on | 0.0088 asd asd-tangent asd-pf asd-dead asd-dead-pf
# no issue: the copy of an ASD law keeps its place in a record, and overwrites the first one there
LayeredShell LadrunoShellModifier | copy | saved beside the first one | 16 owner native; 8.4 owner-pf; 4 asd asd-tangent hysteretic; 3.9 asd-pf; 3.8 asd-dead; 4.9 asd-dead-pf
# no issue: the section has no setParameter, so no parameter reaches a layer
LayeredMembraneSection | parameter | E is taken | 1 elastic
# by design today: the answer lives in a buffer of the class
LadrunoShellModifier | shared | force, by another section | 1 elastic ladj2 j2 uneven owner owner-pf native asd asd-tangent asd-pf asd-dead asd-dead-pf hysteretic rc rc-dual
LadrunoShellModifier | shared | own tangent, by its initial one | 1 ladj2 j2 uneven owner owner-pf native asd asd-tangent asd-pf asd-dead asd-dead-pf hysteretic rc rc-dual
LadrunoShellModifier | shared | tangent, by another section | 1 ladj2 j2 uneven owner owner-pf native asd asd-tangent asd-pf asd-dead asd-dead-pf hysteretic rc rc-dual
PlateFiber DoublePlateFiber | shared | force, by another section | 1 elastic ladj2 j2
PlateFiber DoublePlateFiber | shared | tangent, by another section | 1 ladj2 j2
PlateFiber DoublePlateFiber | shared | initial tangent, by another section | 1 ladj2 j2
"""
GROWN = 2.
CHANCE = "the last bit decides"                            # a cause that starts so: green is no cure. New and grown stay faults


def rows(text):
    """[(why, section, question, answer, {law: size})]"""
    out, why = [], "?"
    for line in text.strip().splitlines():
        if line.startswith("#"):
            why = line[1:].strip()
            continue
        sections, check, what, laws = (x.strip() for x in line.split("|"))
        sizes = {law: float(x.split()[0]) for x in laws.split(";") for law in x.split()[1:]}
        out += [(why, section, check, what, sizes) for section in sections.split()]
    return out


def as_text(red):
    """{(section, question, answer, law): size} as the block TODAY, with the causes that TODAY gives."""
    why = {(*k[1:4], law): k[0] for k in KNOWN for law in k[4]}
    sizes, lines = {}, {}
    for (section, check, what, law), far in red.items():
        sizes.setdefault((why.get((section, check, what, law), "?"), check, what, section), {}).setdefault("%.2g" % far, []).append(law)
    for (cause, check, what, section), by in sizes.items():
        laws = "; ".join(" ".join([far, *some]) for far, some in by.items())
        lines.setdefault(cause, {}).setdefault((check, what, laws), []).append(section)
    return "\n".join("\n".join(["# " + cause, *(" | ".join([" ".join(s), *k]) for k, s in some.items())]) for cause, some in sorted(lines.items()))


KNOWN = rows(TODAY)


def judge(known, section, check, law, answers):
    """What is wrong with these answers, given the rows of the list: new, grown, cured."""
    rows = {k[3]: k[4][law] for k in known if k[1:3] == (section, check) and law in k[4]}
    by_chance = {k[3] for k in known if k[1:3] == (section, check) and law in k[4] and k[0].startswith(CHANCE)}
    out = []
    for what, (far, red) in answers.items():
        if red and what not in rows:
            out.append(("new", law, what, far))
        elif red and not far <= GROWN * rows[what]:
            out.append(("grown", law, what, far))
    return out + [("cured", law, what, far) for what, far in rows.items() if what not in by_chance and not answers.get(what, (0., 0))[1]]


@pytest.fixture(autouse=True)
def _leave_nothing():
    yield
    ops.wipe()


@pytest.mark.parametrize("check", CHECKS)
@pytest.mark.parametrize("section", SECTIONS)
def test_section(section, check):
    """Every red answer has its row in KNOWN, and every row its red answer."""
    wrong, asked = [], 0
    for law in LAWS:
        answers = case(check, section, law)
        if answers is None:
            assert not [k for k in KNOWN if k[1:3] == (section, check) and law in k[4]], "a row for a question that is not asked"
            continue
        asked += bool(answers)
        wrong += judge(KNOWN, section, check, law, answers)
    assert not wrong, "new or grown: a fault. cured: take the law out of its row in KNOWN\n" + "\n".join(map(str, wrong))
    if not asked:
        pytest.skip("no law of the list with this section answers this question; for threads: it asks for one")


def test_the_list_forgives_exactly_its_rows():
    """A new, a grown and a cured answer fail; so does the same answer of another section, question or law. And the list names what exists."""
    row = ("why", "LayeredShell", "revert", "at once: force", {"elastic": 10.})
    def says(section="LayeredShell", check="revert", law="elastic", what="at once: force", far=10., red=6):
        return [w[0] for w in judge([row], section, check, law, {what: (far, red)})]
    assert says() == says(far=19.) == says(far=.5) == []
    assert says(far=21.) == says(far=math.inf) == ["grown"]
    chance = (CHANCE, *row[1:])
    assert judge([chance], *row[1:3], "elastic", {row[3]: (0., 0)}) == [] and judge([chance], *row[1:3], "elastic", {row[3]: (21., 1)})
    assert says(red=0) == ["cured"] and says(what="path after") == ["new", "cured"]
    assert says(section="LadrunoLayeredShell") == says(check="restore") == says(law="native") == ["new"]

    places = [(k[1:4], law) for k in KNOWN for law in k[4]]
    assert len(places) == len(set(places)), "two rows for one answer"
    for (section, check, _), law in places:
        assert section in SECTIONS and check in CHECKS and law in LAWS, (section, check, law)


# ---------------------------------------------------------------- proof that the questions bite: a right section with one fault put in
class Planted(Raw):
    """Around the command, in Python. Two faults cannot be made here, because they are about buffers in C++: an answer in a class-wide buffer
    (`shared`; LadrunoShellModifier has it, see KNOWN) and class-wide scratch (`threads`). WP-1764 found both with a build that had them."""
    kind = ""

    def __init__(self, h):
        super().__init__(h)
        self.e, self.asked, self.kept = None, 0, None

    def turn(self, x):
        """Wrong sections that agree with themselves: the strains go in through A, the forces come out through A'."""
        if self.kind == "layup turned by 90 degrees":
            return np.array([x[1], x[0], -x[2], x[4], x[3], -x[5], x[7], -x[6]])
        return x * {"bending 36 % too soft": np.array([1, 1, 1, .8, .8, .8, 1, 1]), "shear across a tenth": np.array([1] * 6 + [.1 ** .5] * 2),
                    "half the thickness": .5 ** .5}.get(self.kind, 1.)

    def back(self, x):
        y = self.turn(x)
        return np.array([*y[:6], -x[7], x[6]]) if self.kind == "layup turned by 90 degrees" else y

    def matrix(self, a):
        if self.kind not in WRONG:
            return a
        a = a.reshape(8, 8)
        a = np.array([self.back(c) for c in a.T]).T
        return np.array([self.back(r) for r in a]).ravel()

    def set(self, e, *held):
        self.e, self.asked = np.array(e), 0
        code = super().set(self.turn(self.e), *held)
        return 0 if self.kind == "refusal swallowed" else code

    def strain(self):
        return self.e if self.kind in WRONG and self.e is not None else super().strain()

    def force(self):
        if self.kind == "answers kept over a trial" and self.kept is not None:
            return self.kept
        f = self.kept = self.back(super().force())
        if self.kind == "threshold of 1 in the units of the model":
            f = np.where(np.abs(f) < 1., 0., f)
        if self.kind == "answer moves when it is read":
            f = f + np.eye(8)[0] * 1e-3 * self.asked * f[1]
            self.asked += 1
        return f

    def tangent(self):
        a = self.matrix(super().tangent())
        if self.kind == "tangent wrong for one sign of the curvature" and self.e is not None and self.e[3] < 0:
            a[24:27] *= -1
        return a

    def initial(self):
        return super().tangent() if self.kind == "initial tangent is the current one" else self.matrix(super().initial())

    def commit(self):
        self.kept = None
        return super().commit()

    def revert(self):
        self.kept = None
        return 0 if self.kind == "revert does not reach the layers" else super().revert()

    def copy(self):
        if self.kind == "copy shares the layers":
            return type(self)(self.h)
        c = super().copy()
        if self.kind == "copy is virgin":
            ops.SectionTest("start", c.h)
        return c

    def restore(self, rec, live):
        s = super().restore(rec, live)
        if s and self.kind == "restore gives virgin layers":
            ops.SectionTest("start", s.h)
        return s

    def parameter(self, *words):
        return super().parameter(*(("fiber", 1) if self.kind == "parameter reaches one layer" and len(words) == 1 else ()), *words)


WRONG = "bending 36 % too soft", "shear across a tenth", "layup turned by 90 degrees", "half the thickness"
FAULTS = {                                                  # fault: one question and law that find it
    "initial tangent is the current one": ("initial", "native"),
    "tangent wrong for one sign of the curvature": ("tangent", "uneven"),
    "answers kept over a trial": ("tangent", "elastic"),
    "revert does not reach the layers": ("wild", "ladj2"),
    "restore gives virgin layers": ("restore", "native"),
    "copy is virgin": ("copy", "native"),
    "copy shares the layers": ("copy", "native"),
    "threshold of 1 in the units of the model": ("units", "elastic"),
    "refusal swallowed": ("refusal", "refuses"),
    "answer moves when it is read": ("ask", "elastic"),
    "parameter reaches one layer": ("parameter", "elastic"),
    **{w: ("size", "uneven") for w in WRONG},
}


def planted(kind): return type("Planted", (Planted,), {"kind": kind})


@pytest.mark.parametrize("kind", FAULTS)
def test_a_planted_fault_is_found(kind):
    """The judge calls it new or grown, although the rows of today's LayeredShell are forgiven."""
    check, law = FAULTS[kind]
    found = judge(KNOWN, "LayeredShell", check, law, case(check, "LayeredShell", law, planted(kind)))
    assert [x for x in found if x[0] != "cured"], found


def test_the_plant_itself_changes_nothing():
    """Without a fault the proxy answers like the section, so what is found is the fault."""
    for check, law in sorted(set(FAULTS.values())):
        assert case(check, "LayeredShell", law, planted("")) == case(check, "LayeredShell", law), (check, law)


# ---------------------------------------------------------------- the command
def elastic_section():
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    layered(plain(1., "ElasticIsotropic", E1, NU), 1.)
    return ops.SectionTest("new", 10)


@pytest.mark.parametrize("call", [(), ("fly",), ("new",), ("new", 99), ("new", "x"), ("force",), ("force", 0), ("force", 2), ("force", 1, 1), ("strain", 1, 0.),
                                  ("strain", 1, *[0.] * 9), ("strain", 1, *[0.] * 8, "-hold"), ("strain", 1, *[0.] * 7, "x"), ("save", 1, 1), ("record", 1),
                                  ("restore", 1), ("parameter", 1), ("update", 1, 1.), ("shared", 1), ("threads", 1, 2), ("threads", 1, 2, 2, 0.), ("threads", 1, 10 ** 9, 1, *[0.] * 8), ("clock", -1.), (3,)])
def test_a_wrong_call_is_an_error(call):
    h = elastic_section()
    with pytest.raises(Exception):
        ops.SectionTest(*call)
    assert ops.SectionTest("strain", h, *[1e-4] * 8) == 0 and len(ops.SectionTest("force", h)) == 8       # and the section still answers


def test_codes_and_wipe():
    h = elastic_section()
    ops.SectionTest("strain", h, *[1e-4] * 8)
    assert ops.SectionTest("parameter", h, "no", "such") < 0                 # the section says no: a code, not an error
    r = ops.SectionTest("save", h)
    other = ops.SectionTest("new", 10)
    with pytest.raises(Exception):
        ops.SectionTest("restore", r, other)                                 # another section: its arrays may have other sizes
    assert ops.SectionTest("restore", r, h) == h and ops.SectionTest("start", h) == 0
    ops.wipe()
    for call in (("force", h), ("record", r), ("restore", r)):
        with pytest.raises(Exception):
            ops.SectionTest(*call)


def test_a_model_does_not_feel_the_command():
    """A shell with an IMPL-EX law, whose answer hangs on the time step, gives the same bits with sections held, asked and refused beside it."""
    def run(beside):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        layered(LAWS["native"][0](1.), 1.)
        for i, (x, y) in enumerate(((0, 0), (1, 0), (1, 1), (0, 1))):
            ops.node(i + 1, float(x), float(y), 0.)
        ops.element("ASDShellQ4", 1, 1, 2, 3, 4, 10)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(4, 1, 1, 1, 1, 1, 1)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 1, 1e-3)
        ops.sp(3, 1, 1e-3)
        ops.constraints("Transformation")
        ops.numberer("RCM")
        ops.system("FullGeneral")
        ops.test("NormDispIncr", 1e-10, 50)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", .1)
        ops.analysis("Static")
        out = []
        for k in range(10):
            if beside:
                h = ops.SectionTest("new", 10)
                ops.SectionTest("clock", .3)
                for e in (*path(1)[k], ), (math.nan,) * 8:
                    ops.SectionTest("strain", h, *e)
                    ops.SectionTest("commit", h)
                ops.SectionTest("revert", h)
            assert ops.analyze(1) == 0
            out += [*ops.eleResponse(1, "forces"), *ops.nodeDisp(2), *ops.nodeDisp(3)]
        return out
    assert run(False) == run(True)


# ---------------------------------------------------------------- tables, outside pytest
def table(sections, laws, raw=Raw, show=True):
    red, n = {}, 0
    for check in CHECKS:
        t0, cases, off = time.time(), 0, 0
        for section in sections:
            for law in laws:
                answers = case(check, section, law, raw)
                cases += answers is not None
                for what, (far, seeds) in (answers or {}).items():
                    n, off = n + 1, off + (seeds > 0)
                    if seeds:
                        red[section, check, what, law] = far
                    if show and (seeds or "-v" in sys.argv):
                        print("%-10s %-22s %-12s %-36s %9.1e   %d of %d paths" % (check, section, law, what, far, seeds, len(SEEDS)))
        if show:
            print("## %-10s %3d cases, %3d answers off, %.2f s" % (check, cases, off, time.time() - t0), flush=True)
    return red, n


def main():
    words = [x for x in sys.argv[1:] if x[0] != "-"]
    sections, laws = (list(all_) if len(words) <= i or words[i] == "all" else words[i].split(",") for i, all_ in enumerate((SECTIONS, LAWS)))
    os.dup2(os.open(os.devnull, os.O_WRONLY), 2)                            # the laws print for every refusal; the answers are in the numbers
    if "--known" in sys.argv:
        print(as_text(table(sections, laws, show=False)[0]))
    elif "--faults" in sys.argv:
        for kind in FAULTS:
            by = {}
            for law in ("elastic", "ladj2", "uneven", "native", "refuses"):
                for check in CHECKS:
                    for x in judge(KNOWN, "LayeredShell", check, law, case(check, "LayeredShell", law, planted(kind)) or {}):
                        by[check] = by.get(check, 0) + (x[0] != "cured")
            print("%-46s %s" % (kind, "  ".join("%s %d" % x for x in by.items() if x[1]) or "NOT SEEN"), flush=True)
    else:
        t0 = time.time()
        red, n = table(sections, laws)
        print("%d answers, %d off, %.1f s" % (n, len(red), time.time() - t0))


if __name__ == "__main__":
    main()
