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

`size`, `parameter`, `mass` and `recorder` compare with _testbed/ref_section.py, which shares no code with OpenSees, for elastic, J2 and
bar layers. `strength` compares concrete and bars with their curves, pulled and pressed in one direction. The other questions only ask
whether a section agrees with itself: one that is a third too soft passes them all. Errors are divided by the cracking force or moment:
0.1 is a tenth of it. Units kN and m. Runs in about 10 s.
"""
import functools
import math
import os
import sys
import time

import numpy as np
import pytest

from _testbed import ops
from _testbed.ref_section import J2, LOBATTO5, Bar, Elastic, Orthotropic, Section as Reference

pytestmark = [pytest.mark.zone_a]
if not hasattr(ops, "SectionTest"):
    if ops.__name__.startswith("openseespy"):
        pytest.skip("openseespy wheel in use, a build of this fork is required", allow_module_level=True)
    raise ImportError("this build of the fork has no SectionTest")

# ---------------------------------------------------------------- laws: what the layers are made of
# No number here is a default of its law: a restore that loses one and leaves the default would look right (#1414, fc / ft = 10)
T, E1, NU, FT = .2, 3e7, .19, 2.7e3                       # thickness, and the concrete: modulus, Poisson, tension strength
ES, FY = 200e6, 420e3
SIZE = np.array([FT * T] * 3 + [FT * T * T / 6] * 3 + [FT * T] * 2)        # cracking force and moment
FULL = np.array([1.5e-3] * 3 + [1.5e-2] * 3 + [3e-4] * 2)                  # size of the strains: cracks, yields, crushes a little
BE, BS, BD = (0, 5e-4, 2e-3, 1e-2), (0, 15e3, 30e3, 6e3), (0, 0, 0, .8)
TAIL = (0, 9e-5, 2e-3), (0, FT, .1 * FT), (0, 0, .9)
DEAD = (0, 9e-5, 1e-3, 4e-3), (0, FT, FT / 6, 0.), (0, 0, .9, .999)        # a tension curve that ends at zero
ANGLE = {4: 0., 5: 90., 6: 30.}                                            # tags of the layers that are bars


def concrete(s, kind, tail, *opt):
    def f(v):
        return [x * s for x in v]
    ops.nDMaterial(kind, 1, E1 * s, NU, "-Ce", *BE, "-Cs", *f(BS), "-Cd", *BD, "-Te", *tail[0], "-Ts", *f(tail[1]), "-Td", *tail[2],
                   "-Kc", .7, "-rho", 2.4 * s, *opt)


def wall(s, *opt, kind="ASDConcrete3D", wrap="PlateFromPlaneStress", bar="Steel02", dead=False):
    """Ten centimetres of concrete on each side and two curtains of bars, symmetric about the middle. s: unit of stress."""
    concrete(s, kind, DEAD if dead else TAIL, *opt)
    if wrap == "PlateFromPlaneStress":
        ops.nDMaterial(wrap, 2, 1, E1 / 2 / (1 + NU) * s)
    elif wrap:
        ops.nDMaterial(wrap, 2, 1)
    c = 2 if wrap else 1
    if bar == "Steel02":
        ops.uniaxialMaterial("Steel02", 3, FY * s, ES * s, .02, 18., .91, .12)
    elif bar == "ASDSteel1D":
        ops.uniaxialMaterial("ASDSteel1D", 3, ES * s, FY * s, 600e3 * s, .12, *(("-implex",) if "-implex" in opt else ()))
    else:
        ops.uniaxialMaterial("Hysteretic", 3, FY * s, .0021, 600e3 * s, .05, -FY * s, -.0021, -600e3 * s, -.05, .9, .8, 1e-3, 1e-3, .1)
    ops.nDMaterial("PlateRebar", 4, 3, 0.)
    ops.nDMaterial("PlateRebar", 5, 3, 90.)
    return [(c, .04), (4, .0008), (5, .0008), (c, .1168), (5, .0008), (4, .0008), (c, .04)]


def plain(s, *mat):
    ops.nDMaterial(mat[0], 1, *mat[1:])
    return [(1, .05)] * 4


def ladruno_j2(s):
    return plain(s, "LadrunoJ2", 1.6e7 * s, 1.2e7 * s, "-iso", "voce", 3e3 * s, 0., 0., 1e5 * s)


def one_asd(s, *opt):
    """A concrete for the sections that take one law: without bars, and in the form that the section asks for."""
    concrete(s, "ASDConcrete3D", TAIL, *opt)
    return [(1, .05)] * 4


ORTHO = 3e7, 2e7, 1e7, .21, .16, .11, 1.3e7, .4e7, .9e7      # E xx yy zz, nu xy yz zx, G xy yz zx: a swap of any two shows


def many(s):
    """Eleven elastic layers, no two alike: what is left out, or goes to the wrong one, shows."""
    for i in range(11):
        ops.nDMaterial("ElasticIsotropic", 11 + i, (1 + .1 * i) * E1 * s, NU, (1 + .05 * i) * s)
    return [(11 + i, .01 + .0015 * i) for i in range(10)] + [(21, .2 - .1675)]


def refuses(s, *mat):
    """One elastic law, tag 20, and one that says no. `refusal` puts the second one into one layer after the other."""
    ops.nDMaterial("ElasticIsotropic", 20, E1 * s, NU)
    if mat:
        return plain(s, *mat)
    concrete(s, "LadrunoRCConcrete", TAIL, "-autoRegularization", 1.)
    return [(1, .05)] * 4


def uneven(s):
    """Nothing is symmetric: layers of four thicknesses, and bars at 0, 30 and 90 degrees at three depths."""
    ladruno_j2(s)
    ops.uniaxialMaterial("Steel01", 3, FY * s, ES * s, .01)
    for tag, angle in ANGLE.items():
        ops.nDMaterial("PlateRebar", tag, 3, angle)
    return [(1, .03), (4, .001), (1, .05), (6, .0015), (1, .07), (5, .0008), (1, .0467)]


OWNER = "-implex", "-crackPlanes", 4, 4, 45.
LAWS = {                                                   # name: (layers, is the tangent claimed to be dS/de?)
    "elastic": (lambda s: plain(s, "ElasticIsotropic", E1 * s, NU, 2.5 * s), True),
    "ortho": (lambda s: plain(s, "ElasticOrthotropic", *[x * s if x > 1 else x for x in ORTHO], 2.5 * s), True),
    "many": (many, True),
    "ladj2": (ladruno_j2, True),
    "j2": (lambda s: plain(s, "J2Plasticity", 1.6e7 * s, 1.2e7 * s, 3e3 * s, 3e3 * s, 0., 1e5 * s), True),
    "uneven": (uneven, True),
    "one-asd": (one_asd, False),
    "one-implex": (lambda s: one_asd(s, "-implex", "-implexAlpha", .9, "-implexClock", "step"), True),
    "owner": (lambda s: wall(s, *OWNER, bar="ASDSteel1D"), True),
    "owner-pf": (lambda s: wall(s, *OWNER, bar="ASDSteel1D", wrap="PlateFiber"), True),
    "native": (lambda s: wall(s, *OWNER, "-nativePlaneStress", bar="ASDSteel1D"), True),
    "asd": (lambda s: wall(s), False),
    "asd-tangent": (lambda s: wall(s, "-tangent"), True),
    "asd-pf": (lambda s: wall(s, wrap="PlateFiber"), False),
    "asd-dead": (lambda s: wall(s, dead=True), False),
    "asd-dead-pf": (lambda s: wall(s, wrap="PlateFiber", dead=True), False),
    "hysteretic": (lambda s: wall(s, bar="Hysteretic"), False),
    "rc": (lambda s: wall(s, kind="LadrunoRCConcrete", wrap=None), False),
    "rc-dual": (lambda s: wall(s, "-dualTangent", kind="LadrunoRCConcrete", wrap=None), True),
    "refuses": (refuses, False),                           # no element, no length: refuses every strain
    "refuses-commit": (lambda s: refuses(s, "LadrunoConcrete3D", 3e4, NU, 30., 3., .1, 25., "-lch", 100., "-gcLegacy"), False),   # refuses nan, and then the commit
}


def body(law, m):
    """What the reference makes of material m of a law; of a concrete only its first stiffness."""
    if law == "many":
        return Elastic((1 + .1 * (m - 11)) * E1, NU, 1 + .05 * (m - 11))
    return {"ladj2": J2(28.8e6, .2, 3e3, 1e5), "ortho": Orthotropic(*ORTHO, 2.5)}.get({"j2": "ladj2", "uneven": "ladj2"}.get(law, law), Elastic(E1, NU, 2.5))


BODIES = "elastic", "ortho", "many", "ladj2", "j2", "uneven"   # the reference has these laws (K = 1.6e7, G = 1.2e7: E = 2.88e7, nu = .2)


# ---------------------------------------------------------------- sections: how each is made, and what the reference makes of it
def one_law(make):
    """A section that takes one law for its whole depth: not for a wall."""
    return lambda layers, L, tag: (make(layers[0][0], L, tag) or tag) if len({m for m, _ in layers}) == 1 else False


def layered(layers, L=1., tag=10):
    ops.section("LayeredShell", tag, len(layers), *[x for m, t in layers for x in (m, t * L)])
    return tag


def modified(layers, L, tag):
    ops.section("LadrunoShellModifier", tag + 1, layered(layers, L, tag))           # all factors 1: it must pass every question through
    return tag + 1


def membrane(layers, L, tag):
    if {m for m, _ in layers} & {*ANGLE}:                                           # bars and their concrete have no form PlaneStress2D
        return False
    ops.section("LayeredMembraneSection", tag, T * L, len(layers), "-mat", *[m for m, _ in layers], "-thick", *[t * L for _, t in layers])
    return tag


def middles(layers, body, bar):
    """One point in the middle of each layer; a bar is an area at its depth."""
    top = np.cumsum([t for _, t in layers]) - T / 2
    at = [(z - t / 2, t, m) for z, (m, t) in zip(top, layers)]
    return Reference([(z, t, body(m)) for z, t, m in at if m not in ANGLE], [(z, t, ANGLE[m], bar) for z, t, m in at if m in ANGLE])


def lobatto(*plates):
    """Five points in each plate (middle, thickness; below zero: counted downwards), shear factor 5/6."""
    def points(layers, body, bar):
        law = body(layers[0][0])
        return Reference([(z + t / 2 * x, abs(t) / 2 * w, law) for z, t in plates for x, w in zip(*LOBATTO5)], k=5 / 6)
    return points


SECTIONS = {                                               # name: (made in the model, made in the reference)
    "LayeredShell": (layered, middles),
    "LadrunoShellModifier": (modified, middles),
    "PlateFiber": (one_law(lambda m, L, tag: ops.section("PlateFiber", tag, m, T * L)), lobatto((0., T))),
    "DoublePlateFiber": (one_law(lambda m, L, tag: ops.section("DoublePlateFiber", tag, m, .05 * L, .1 * L)), lobatto((.075, .05), (-.075, -.05))),
    "LayeredMembraneSection": (membrane, middles),
}
# Not asked: the two thermal sections (they need laws with a form PlateFiberThermal, and the broker does not know them) and
# RCLayeredMembraneSection (its commit ends the process if the concrete has no response getParameters).


class NotForThisLaw(Exception):
    """The section does not take the layers of this law."""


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
    def start(self): return ops.SectionTest("start", self.h)
    def rho(self): return ops.SectionTest("rho", self.h)
    def response(self, *words): return ops.SectionTest("response", self.h, *words)
    def parameter(self, *words): return ops.SectionTest("parameter", self.h, *words)
    def threads(self, *job): return ops.SectionTest("threads", self.h, *job)

    def restore(self, rec, live):
        h = ops.SectionTest("restore", rec, *((self.h,) if live else ()))
        return None if h < 0 else self if live else type(self)(h)


class Walk:
    """The force and the tangent of each step."""
    def __init__(self, f, D): self.f, self.D = np.array(f), np.array(D)
    def __getitem__(self, some): return Walk(self.f[some], self.D[some])


class Section:
    """One section in units of L metres and F kilonewtons; strains go in and forces come out in m and kN."""
    def __init__(self, name, law, L=1., F=1., raw=Raw, like=None, layup=None):
        if like is not None:
            self.__dict__.update(like.__dict__)
            self.raw = raw
            return
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        self.make, self.L = SECTIONS[name][0], L
        self.layers = LAWS[law][0](F / L ** 2)
        if layup:
            self.layers = layup(self.layers)
        self.tag = self.make(self.layers, L, 10)
        if self.tag is False:
            raise NotForThisLaw(name, law)
        self.raw = raw.new(self.tag)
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
    def start(self): return self.raw.start()
    def save(self, *beside): return self.raw.save(*beside)
    def copy(self): return self.same(self.raw.copy())
    def twin(self): return self.same(self.raw.new(self.tag))
    def restore(self, rec, live): return self.same(self.raw.restore(rec, live))

    def thicker(self):
        """Another section of the same class and the same laws, 1.7 times as thick: none of its numbers is one of this section."""
        return self.same(self.raw.new(self.make(self.layers, 1.7 * self.L, 30)))

    def step(self, e, read=2):
        """read: 2 the force and the tangent, as Newton does, 1 the force alone, as an explicit run does, 0 nothing."""
        if self.set(e) != 0:
            raise RuntimeError("strain refused")
        f, D = self.force() if read else 0., self.tangent() if read > 1 else 0.
        if self.raw.commit() != 0:
            raise RuntimeError("commit refused")
        return f, D

    def walk(self, path, read=2): return Walk(*zip(*[self.step(e, read) for e in path]))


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


def alike(new, what, a, b):
    """Two walks, or a (force, tangent) twice: both must agree. The tangent has a row of its own, or a forgiven force would hide it."""
    (f, D), (g, K) = ((x.f, x.D) if isinstance(x, Walk) else x for x in (a, b))
    yield what, apart(f, g)
    yield what + ", tangent", stiff(D, K, new.k0)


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
        yield "path", apart(s.walk(path(seed)).f, p)


def outside(section, law, layers, body=body):
    return SECTIONS[section][1](layers, lambda m: body(law, m), Bar(ES, FY, .01 / .99 * ES))      # Steel01 with b = .01


@functools.lru_cache(None)
def reference(section, law, layers, n):
    """Initial tangent and forces of the path, of the first n components; the others stay without strain."""
    p = outside(section, law, layers).walk(path(1) * (np.arange(8) < n))[:, :n] if law in BODIES else None
    return outside(section, law, layers).tangent()[:n, :n], p


def strength(new, law, seed):
    """Pulled and pressed in one direction the concrete follows its curve, goes back with the stiffness of its damage, and the bars yield.
    The numbers are written here again, so that a wrong one in the laws above shows."""
    if seed > 1 or law in BODIES:
        return
    dead, dy = "dead" in law, np.array([1, -NU, 0, 0, 0, 0, 0, 0])            # with this strain across, the stress across stays 0
    for what, end, e, f in (("pulled", 1.8e-3, *(((0, 9e-5, 1e-3, 4e-3), (0, 2.7e3, 450., 0.)) if dead else ((0, 9e-5, 2e-3), (0, 2.7e3, 270.)))),
                            ("pressed", -1e-2, (0, 5e-4, 2e-3, 1e-2), (0, 15e3, 30e3, 6e3))):
        s = new(layup=lambda layers: [(layers[0][0], .05)] * 4)
        t = reference_thickness(new.section)
        x = np.linspace(0, end, 81)[1:]
        N = s.walk(np.outer(x, dy)).f[:, 0] / t
        want = np.sign(end) * np.interp(np.abs(x), e, f)
        top = np.abs(want).argmax()
        yield what + ": strength", abs(N[top] / want[top] - 1)
        yield what + ": at the end", abs(N[-1] / want[-1] - 1)
        if end < 0:                                                           # the damage is .8 there. The first steps are for IMPL-EX, which looks ahead
            back = s.walk(np.outer(end + 1e-5 * np.arange(1, 6), dy)).f[:, 0] / t
            yield "pressed: way back", abs((back[-1] - back[-2]) / 1e-5 / (.2 * 3e7) - 1)
    if law.startswith("one"):
        return
    s = new(layup=lambda layers: [(4, .05)] * 4)
    N = s.walk(np.outer(np.linspace(0, 5e-3, 21)[1:], dy)).f[-1, 0] / T
    yield "bars", abs(N / {"own": 447.4e3, "nat": 447.4e3, "hys": 430.9e3}.get(law[:3], 431.6e3) - 1)     # ASDSteel1D: as it was in 2027


def reference_thickness(section):
    return .1 if section == "DoublePlateFiber" else T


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
    yield "strain that is shown", off_strain(e[:s.n], s.strain())
    f, D, k0 = s.force(), s.tangent(), s.initial()
    yield "read twice", max(apart(f, s.force()), stiff(D, s.tangent(), k0))
    s.set(e)
    yield from alike(new, "set twice", (f, D), (s.force(), s.tangent()))
    for k in (6., -6.) if law != "asd-tangent" else ():     # not asked: 1 run in 70 gives up to 5e5, decided by the last bit
        s.set(p[STEPS - 1] + k * (e - p[STEPS - 1]))
        s.force(), s.tangent()
        s.set(e)
        yield from alike(new, "after a far trial", (f, D), (s.force(), s.tangent()))
    s.set(e)
    a = s.force(), s.tangent()
    s.raw.commit()
    yield from alike(new, "read after the commit", a, (s.force(), s.tangent()))


def unread(new, law, seed):
    """The state does not depend on what was read before the commit: an explicit run reads no tangent."""
    p = path(seed)
    ref = new().walk(p)
    for what, read in (("only the force was read", 1), ("nothing was read", 0)):
        s = new()
        s.walk(p[:STEPS], read)
        yield from alike(new, what, ref[STEPS:], s.walk(p[STEPS:]))


def start(new, law, seed):
    """After revertToStart the section is a new one, also for the strain that it saw last."""
    p = path(seed)[:STEPS]
    ref = new().walk(p)
    s = new()
    s.walk(p)
    s.set(p[0])
    s.force(), s.tangent()
    s.start()
    yield from alike(new, "path after", ref, s.walk(p))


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
    yield from alike(new, "path after", ref[STEPS:], s.walk(p[STEPS:]))
    s = new()
    s.walk(p[:STEPS])
    s.set(p[STEPS])
    s.force(), s.tangent()
    s.revert()
    yield from alike(new, "the same strain again", ref[STEPS:], s.walk(p[STEPS:]))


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
    yield from alike(new, "path after", ref[STEPS:], s.walk(p[STEPS:]))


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
    d = np.unique((b - a)[(a != b) & ~(np.isnan(a) & np.isnan(b))]) if len(a) == len(b) else np.array([math.nan])
    yield "same record", 0. if len(d) == 0 or len(d) == 1 and d[0] >= 1 and d[0] == round(d[0]) else 1.      # the places (dbTag) are shifted by one number
    k0 = s.initial()
    n = s.restore(r, False)
    yield "new: read", 0. if n else 1.
    if n:
        yield "new, at once: force", apart(f, n.force())
        yield "new, at once: strain", off_strain(e, n.strain())
        n.held(p[STEPS - 1])
        yield "new, asked again: force", apart(f, n.force())
        yield "new: initial tangent", stiff(n.initial(), k0, k0)
        yield from alike(new, "new: path after", ref[STEPS:], n.walk(p[STEPS:]))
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
        yield "live: initial tangent", stiff(s.initial(), k0, k0)
        yield from alike(new, "live: path after", ref[STEPS:], s.walk(p[STEPS:]))


def copy(new, law, seed):
    """A copy of a used section goes on like it, and neither feels the other."""
    p = path(seed)
    ref = new().walk(p)[STEPS:]                             # with the tangents: a copy of a used section must not answer the initial one

    def used():
        s = new()
        s.walk(p[:STEPS])
        return s, s.copy()
    s, c = used()
    yield "initial tangent of the copy", stiff(c.initial(), new.k0, new.k0)
    s.walk(-p[:2])
    yield from alike(new, "the copy goes on", ref, c.walk(p[STEPS:]))
    s, c = used()
    c.walk(-p[:2])
    yield from alike(new, "the first one goes on", ref, s.walk(p[STEPS:]))
    s, _ = used()
    r, c = s.save(), s.copy()
    c.walk(-p[:2])
    c.save(r)
    n = s.restore(r, False)
    yield from alike(new, "saved beside the first one", ref, n.walk(p[STEPS:])) if n else [("saved beside the first one", 1.)]


def parameter(new, law, seed):
    """A parameter reaches every layer, `fiber i` reaches layer i, and answers that were read before it are not given again."""
    if seed > 2:
        return
    p = path(seed)
    s = new()
    e = p[0] * .01
    s.set(e)
    f, k0 = s.force(), s.initial()
    s.tangent()
    q = s.raw.parameter("E")
    if law in ("elastic", "many", "one-asd", "asd"):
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
    elif law == "many":                                     # one after the other gets three times its stiffness: against the reference
        s, far = new(), 0.
        for i, (m, _) in enumerate(s.layers):
            q = s.raw.parameter("fiber", i + 1, "E")
            E = body(law, m).E
            ops.SectionTest("update", q, 3 * E) if q > 0 else None
            s.set(p[0])
            right = outside(new.section, law, s.layers, lambda law, n: Elastic(3 * E, NU) if n == m else body(law, n)).stress(p[0])
            far = max(far, apart(right[:s.n], s.force()))
            ops.SectionTest("update", q, E) if q > 0 else None
        yield "layer by layer", far
    else:                                                   # the same, read before the parameter or not
        s.walk(p[:3])
        a = s.force(), s.tangent(), s.initial()
        b = new()
        ops.SectionTest("update", b.raw.parameter("E"), 1.1 * E1)
        b.walk(p[:3])
        yield "read before or not", max(apart(a[0], b.force()), stiff(a[1], b.tangent(), k0), stiff(a[2], b.initial(), k0))
        a, b = new(), new()                                 # changed behind the crack, and asked before a new strain comes
        a.walk(p[:STEPS])
        b.walk(p[:STEPS], 0)
        a.force(), a.tangent(), a.initial()
        for x in a, b:
            ops.SectionTest("update", x.raw.parameter("E"), 1.1 * E1)
        yield "behind the crack, read before or not", max(apart(a.force(), b.force()), stiff(a.tangent(), b.tangent(), k0), stiff(a.initial(), b.initial(), k0))


def mass(new, law, seed):
    """The mass of a unit of area is the sum over the layers, also in a copy and after a restore."""
    if seed > 1 or law not in ("elastic", "ortho", "many"):
        return
    s = new()
    right = outside(new.section, law, s.layers).rho
    n = s.restore(s.save(), False)
    for what, x in (("of the section", s), ("of a copy", s.copy()), ("of a restored one", n)):
        if x:
            yield what, abs(x.raw.rho() / right - 1)


def recorder(new, law, seed):
    """The stress of layer i for a recorder is the one of layer i."""
    if seed > 1 or law not in ("elastic", "ortho", "many"):
        return
    s = new()
    e = path(1)[0] * (np.arange(8) < s.n)
    s.set(e)
    far = 0.
    for i, right in enumerate(outside(new.section, law, s.layers).stress(e, by_point=True)):
        x = s.raw.response("layer" if s.n == 3 else "fiber", i + 1, "stresses")
        far = max(far, worst((np.array(x) - right[:len(x)]) / FT) if isinstance(x, list) and len(x) >= 3 else math.inf)
    yield "stress of each layer", far


def units(new, law, seed):
    """The same section in N-m, N-mm, kN-mm and MN-m, with small strains and with strains five times larger."""
    for much in (1., 5.):
        ref = new().walk(path(seed, much))
        for what, L, F in (("N-m", 1., 1e3), ("N-mm", 1e3, 1e3), ("kN-mm", 1e3, 1.), ("MN-m", 1., 1e-3)):
            try:
                both = list(alike(new, what, ref, new(L=L, F=F).walk(path(seed, much))))
                yield from both[:1] if law == "asd-tangent" else both         # that tangent is a finite difference: beside a kink, chance
            except RuntimeError:
                yield what, 1.


def mirror(new, law, seed):
    """Turned over, that is with the curvature of the other sign, a symmetric layup gives the same forces and the turned moments."""
    if law in ("uneven", "many"):
        return
    turn, p = np.array([1, 1, 1, -1, -1, -1, 1, 1.]), path(seed)
    a = new().walk(p)
    b = new().walk(p * turn)
    turn = turn[:len(new.k0)]
    yield from alike(new, "turned over", a, (b.f * turn, b.D * np.outer(turn, turn)))


def shared(new, law, seed):
    """What the caller holds does not move when another answer, or another section, is asked."""
    if seed > 1:
        return
    s = new()
    s.walk(path(1)[:STEPS])
    o = s.thicker()                                         # a twin would have the same initial tangent, and hide a buffer that holds it
    o.set(path(2)[3])
    s.set(path(1)[STEPS])
    what = "own tangent, by its initial one", "tangent, by another section", "force, by another section", "initial tangent, by another section"
    yield from zip(what, ops.SectionTest("shared", s.raw.h, o.raw.h))


def threads(new, law, seed):
    """The section lets itself be run by several threads, and 32 copies on 1 and on 8 give the same bits."""
    if seed > 2:
        return
    s = new()
    safe = s.raw.threads()
    yield "asks for one thread", 0. if safe else 1.
    if safe:
        a, b = (s.raw.threads(32, n, *path(seed)[:8, :s.n].ravel()) for n in (1, 8))
        yield "bits", 0. if a == b else 1.


def refusal(new, law, seed):
    """One layer that refuses a strain or a commit is heard, whichever it is. In a section of one law every point refuses."""
    if seed > 1:
        return
    late, strain, commit = law == "refuses-commit", 0., 0.
    for i in range(4):
        try:
            s = new(layup=lambda layers: [(m if k == i else 20, t) for k, (m, t) in enumerate(layers)])
        except NotForThisLaw:
            if i:
                break
            s = new()
        strain = max(strain, s.set(path(1)[3] * (math.nan if late else 1.)) == 0)
        commit = max(commit, s.raw.commit() == 0)
    yield "of a strain", float(strain)
    if late:
        yield "of a commit", float(commit)


def what_it_is(new, law, seed):
    """Moments have the sign against their curvature, and elastic layers give a symmetric matrix."""
    if law in ("elastic", "ortho") and seed == 1:           # not `many`: with -z in the strain and +z in the moment, an uneven stack is unsymmetric
        k = new().initial()
        if len(k) == 8:
            yield "moment against its curvature", 0. if (np.diag(k)[3:6] < 0).all() else 1.
        yield "symmetric", stiff(k, k.T, k)


CHECKS = {c.__name__: (c, limit) for c, limit in (
    (size, 1e-6), (strength, .05), (initial, 2e-3), (tangent, 1e-3), (ask, 1e-6), (unread, 1e-6), (start, 1e-6), (revert, 1e-6), (wild, 1e-6),
    (restore, 1e-6), (copy, 1e-6), (parameter, 1e-5), (mass, 1e-6), (recorder, 1e-6), (units, 1e-4), (mirror, 1e-6), (shared, 0.), (threads, 0.),
    (refusal, 0.), (what_it_is, 1e-12))}


@functools.lru_cache(None)
def first_stiffness(section, law): return Section(section, law).initial()


def case(check, section, law, raw=Raw):
    """{answer: (the largest over the seeds, how many seeds are red)}, or None if the question is not for this pair."""
    ask_it, limit = CHECKS[check]
    limit = max(limit, 1e-5) if law == "asd-tangent" and limit else limit    # round-off of a tangent by finite differences: up to 3.4e-6 in 240 runs
    if law.startswith("refuses") != (check == "refusal"):
        return None

    def new(**units): return Section(section, law, raw=raw, **units)
    new.section = section
    try:
        new.k0 = first_stiffness(section, law) if check != "refusal" else None
    except NotForThisLaw:
        return None
    out = {}
    for seed in SEEDS:
        try:
            answers = list(ask_it(new, law, seed))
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
# no issue: recvSelf of a new object deletes an array that was never set. This red is the refusal in SectionTest (SectionBroker), not the section: whoever repairs the section takes the refusal and these rows out together
LayeredMembraneSection | restore | new: read | 1 elastic ortho many ladj2 j2 one-asd one-implex
LayeredMembraneSection | copy | saved beside the first one | 1 elastic ortho many ladj2 j2 one-asd one-implex
# no issue: setTrialSectionDeformation returns 0 whatever its layers say
LayeredMembraneSection | refusal | of a strain | 1 refuses refuses-commit
# no issue: the section has no setParameter, so no parameter reaches a layer
LayeredMembraneSection | parameter | E is taken | 1 elastic many one-asd
# no issue: the section has no setResponse, so a recorder cannot ask for the stress of a layer
LadrunoShellModifier | recorder | stress of each layer | inf elastic ortho many
# #1574: K0 is the tangent of the moment, and that one is not condensed before the first strain
PlateFiber DoublePlateFiber | size | initial tangent | 0.062 ladj2 j2
PlateFiber DoublePlateFiber | initial | of a new section | 0.063 ladj2 j2
PlateFiber | initial | after the path | 0.98 ladj2 j2; 0.87 one-asd one-implex
PlateFiber | initial | in a trial | 0.99 ladj2 j2; 0.98 one-asd; 0.88 one-implex
DoublePlateFiber | initial | after the path | 0.97 ladj2 j2; 0.86 one-asd one-implex
DoublePlateFiber | initial | in a trial | 0.99 ladj2 j2; 0.98 one-asd; 0.87 one-implex
PlateFiber | copy | initial tangent of the copy | 0.98 one-asd one-implex
DoublePlateFiber | copy | initial tangent of the copy | 0.97 one-asd; 0.96 one-implex
# #1574: K0 is the tangent of the moment, and a restored law has none of its path
PlateFiber | restore | new: initial tangent | 49 ladj2; 4.6 j2; 1 one-asd; 1.1 one-implex
DoublePlateFiber | restore | new: initial tangent | 36 ladj2; 5.1 j2; 0.61 one-asd; 1.2 one-implex
PlateFiber | restore | live: initial tangent | 49 ladj2; 4.6 j2; 1.1 one-asd one-implex
DoublePlateFiber | restore | live: initial tangent | 36 ladj2; 5.1 j2; 0.65 one-asd; 1.2 one-implex
# no issue: getCopy gives every point a copy of the first point (*theFibers[0])
PlateFiber | copy | the copy goes on | 1.3 ladj2 j2; 6.3 one-asd; 22 one-implex
PlateFiber | copy | the copy goes on, tangent | 0.28 ladj2 j2; 0.57 one-asd; 0.76 one-implex
DoublePlateFiber | copy | the copy goes on | 1.1 ladj2 j2; 6.6 one-asd; 23 one-implex
DoublePlateFiber | copy | the copy goes on, tangent | 0.28 ladj2 j2; 0.55 one-asd; 0.6 one-implex
# no issue: getCopy makes each layer anew from its type, getCopy("PlateFiber") or ("PlaneStress2D"). getCopy() of these laws does copy their state
LayeredShell LadrunoShellModifier | copy | the copy goes on | 1.2 j2
LayeredShell LadrunoShellModifier | copy | the copy goes on, tangent | 0.34 j2
LayeredMembraneSection | copy | the copy goes on | 0.87 j2
LayeredMembraneSection | copy | the copy goes on, tangent | 0.44 j2
# #1723: getCopy of LadrunoJ2 and LadrunoRCConcrete is virgin
LayeredShell LadrunoShellModifier | copy | the copy goes on | 1.2 ladj2; 1.1 uneven; 3 rc rc-dual
LayeredShell LadrunoShellModifier | copy | the copy goes on, tangent | 0.34 ladj2; 0.28 uneven; 0.58 rc; 0.68 rc-dual
LayeredMembraneSection | copy | the copy goes on | 0.87 ladj2
LayeredMembraneSection | copy | the copy goes on, tangent | 0.44 ladj2
# as #1723, no issue: getCopy of Steel02 is virgin
LayeredShell LadrunoShellModifier | copy | the copy goes on | 0.0098 asd asd-tangent asd-pf asd-dead asd-dead-pf
LayeredShell LadrunoShellModifier | copy | the copy goes on, tangent | 0.0071 asd asd-tangent asd-pf asd-dead asd-dead-pf
# no issue: the copy of an ASD law keeps its place in a record, and overwrites the first one there
LayeredShell LadrunoShellModifier | copy | saved beside the first one | 4.8 one-asd; 11 one-implex; 18 owner native; 9.4 owner-pf; 4.4 asd asd-tangent hysteretic; 4.3 asd-pf; 4.2 asd-dead; 5.7 asd-dead-pf
LayeredShell LadrunoShellModifier | copy | saved beside the first one, tangent | 0.41 one-asd; 0.72 one-implex; 0.76 owner native; 0.73 owner-pf; 0.66 asd hysteretic; 0.71 asd-tangent; 0.45 asd-pf; 0.68 asd-dead; 5.6 asd-dead-pf
PlateFiber | copy | saved beside the first one | 0.92 one-asd; 2.6 one-implex
PlateFiber | copy | saved beside the first one, tangent | 0.066 one-asd; 0.12 one-implex
DoublePlateFiber | copy | saved beside the first one | 0.036 one-asd; 0.18 one-implex
DoublePlateFiber | copy | saved beside the first one, tangent | 0.016 one-asd; 0.021 one-implex
# #1741 and #1644 (PR #1747), see `live`
LayeredShell LadrunoShellModifier | restore | new: path after | 6.9e-06 one-asd; 1.1e-06 asd-pf; 8.8e-05 asd-dead-pf
LayeredShell LadrunoShellModifier | restore | new: path after, tangent | 3.7e-06 one-asd; 0.33 asd-dead-pf
PlateFiber | restore | new: path after | 3.7e-06 one-asd
PlateFiber | restore | new: path after, tangent | 1.8e-06 one-asd
DoublePlateFiber | restore | new: path after | 0.00014 one-asd
DoublePlateFiber | restore | new: path after, tangent | 0.00024 one-asd
# by design today: after its commit an IMPL-EX law shows the corrected stress, not the one that the step was solved with
LayeredShell LadrunoShellModifier | ask | read after the commit | 0.25 one-implex; 0.22 owner native; 0.34 owner-pf
PlateFiber | ask | read after the commit | 0.29 one-implex
DoublePlateFiber | ask | read after the commit | 0.24 one-implex
# ASDConcrete3D -tangent is a finite difference itself
LayeredShell LadrunoShellModifier | tangent | curvature + | 0.0076 asd-tangent
LayeredShell LadrunoShellModifier | tangent | curvature - | 0.0076 asd-tangent
# #1741, #1644 (PR #1747): the strain across a layer
LayeredShell LadrunoShellModifier | ask | set twice | 5.8e-06 one-asd; 1.2e-06 asd-pf; 0.0059 asd-dead-pf
LayeredShell LadrunoShellModifier | ask | set twice, tangent | 1e-05 one-asd; 2.8e-06 asd-pf; 0.029 asd-dead-pf
LayeredShell LadrunoShellModifier | ask | after a far trial | 0.39 one-asd; 0.00095 asd-pf; 4.5 asd-dead-pf
LayeredShell LadrunoShellModifier | ask | after a far trial, tangent | 0.19 one-asd; 0.0022 asd-pf; 2.2 asd-dead-pf
PlateFiber | ask | set twice | 5.6e-06 one-asd
PlateFiber | ask | set twice, tangent | 1e-05 one-asd
PlateFiber | ask | after a far trial | 0.015 one-asd
PlateFiber | ask | after a far trial, tangent | 0.021 one-asd
DoublePlateFiber | ask | set twice | 0.011 one-asd
DoublePlateFiber | ask | set twice, tangent | 0.0075 one-asd
DoublePlateFiber | ask | after a far trial | 0.094 one-asd
DoublePlateFiber | ask | after a far trial, tangent | 0.079 one-asd
LayeredShell LadrunoShellModifier | revert | path after | 6.9e-06 one-asd; 1.1e-06 asd-pf; 8.8e-05 asd-dead-pf
LayeredShell LadrunoShellModifier | revert | path after, tangent | 3.7e-06 one-asd; 0.33 asd-dead-pf
PlateFiber | revert | path after | 3.7e-06 one-asd
PlateFiber | revert | path after, tangent | 1.8e-06 one-asd
DoublePlateFiber | revert | path after | 0.00014 one-asd
DoublePlateFiber | revert | path after, tangent | 0.00024 one-asd
LayeredShell LadrunoShellModifier | restore | live: path after | 6.9e-06 one-asd; 1.1e-06 asd-pf; 8.8e-05 asd-dead-pf
LayeredShell LadrunoShellModifier | restore | live: path after, tangent | 3.7e-06 one-asd; 0.33 asd-dead-pf
PlateFiber | restore | live: path after | 3.7e-06 one-asd
PlateFiber | restore | live: path after, tangent | 1.8e-06 one-asd
DoublePlateFiber | restore | live: path after | 0.00014 one-asd
DoublePlateFiber | restore | live: path after, tangent | 0.00024 one-asd
LayeredShell LadrunoShellModifier | units | N-mm | 0.00068 asd-dead
LayeredShell LadrunoShellModifier | units | N-mm, tangent | 0.00013 asd-dead
LayeredShell LadrunoShellModifier | units | kN-mm | 0.85 asd-dead; 0.011 asd-dead-pf
LayeredShell LadrunoShellModifier | units | kN-mm, tangent | 0.54 asd-dead; 0.0055 asd-dead-pf
LayeredShell LadrunoShellModifier | units | MN-m | 0.00068 asd-dead
LayeredShell LadrunoShellModifier | units | MN-m, tangent | 0.00013 asd-dead
# no issue: the wrapper shows the strain that it was given last, not the one of the section inside
LadrunoShellModifier | revert | at once: strain | 7.3 elastic ortho many ladj2 j2 uneven one-asd one-implex owner owner-pf native asd asd-tangent asd-pf asd-dead asd-dead-pf hysteretic rc rc-dual
LadrunoShellModifier | restore | new, at once: strain | 2 elastic ortho many ladj2 j2 uneven one-asd one-implex owner owner-pf native asd asd-tangent asd-pf asd-dead asd-dead-pf hysteretic rc rc-dual
LadrunoShellModifier | restore | live, at once: strain | 4.9 elastic ortho many ladj2 j2 uneven one-asd one-implex owner owner-pf native asd asd-tangent asd-pf asd-dead asd-dead-pf hysteretic rc rc-dual
# no issue: no answer to an old strain before a new one comes, after a revert or a restore. In the section. LayeredShell gives it to its layers since WP-1797
PlateFiber | revert | at once: force | 1.1e+02 elastic; 1.6 ladj2 j2; 6.5 one-asd; 60 one-implex
PlateFiber DoublePlateFiber | revert | at once: strain | 7.3 elastic ortho ladj2 j2 one-asd one-implex
DoublePlateFiber | revert | at once: force | 97 elastic; 1.4 ladj2 j2; 3.1 one-asd; 42 one-implex
PlateFiber | restore | new, at once: force | 31 elastic; 1.3 ladj2 j2
PlateFiber DoublePlateFiber | restore | new, at once: strain | 2 elastic ortho ladj2 j2 one-asd one-implex
PlateFiber | restore | live, at once: force | 75 elastic; 1.3 ladj2; 1.9 j2
PlateFiber DoublePlateFiber | restore | live, at once: strain | 4.9 elastic ortho ladj2 j2 one-asd one-implex
DoublePlateFiber | restore | new, at once: force | 27 elastic; 1.1 ladj2 j2
DoublePlateFiber | restore | live, at once: force | 66 elastic; 1.1 ladj2; 1.6 j2
LayeredMembraneSection | restore | live, at once: force | 69 elastic; 67 ortho; 1.1e+02 many; 1.3 ladj2 j2; 7.9 one-asd; 16 one-implex
LayeredMembraneSection | restore | live, at once: strain | 3.6 elastic ortho many ladj2 j2 one-asd one-implex
# by design today: asked again with a time step of 0 an IMPL-EX law answers the corrected stress. In PlateFiber the strain across is solved for it once more. LayeredShell asks again by itself (at once)
LayeredShell LadrunoShellModifier | revert | at once: force | 0.034 one-implex
LayeredShell LadrunoShellModifier | restore | new, at once: force | 0.034 one-implex
LayeredShell LadrunoShellModifier | restore | live, at once: force | 0.034 one-implex
LayeredShell LadrunoShellModifier | revert | asked again: force | 0.034 one-implex
PlateFiber | revert | asked again: force | 0.0052 one-implex
DoublePlateFiber | revert | asked again: force | 0.0044 one-implex
LayeredMembraneSection | revert | asked again: force | 0.32 one-implex
LayeredShell LadrunoShellModifier | restore | new, asked again: force | 0.034 one-implex
LayeredShell LadrunoShellModifier | restore | live, asked again: force | 0.034 one-implex
PlateFiber | restore | new, asked again: force | 0.0052 one-implex
PlateFiber | restore | live, asked again: force | 0.0052 one-implex
DoublePlateFiber | restore | new, asked again: force | 0.0044 one-implex
DoublePlateFiber | restore | live, asked again: force | 0.0044 one-implex
LayeredMembraneSection | restore | live, asked again: force | 0.32 one-implex
# #1603: the law computes the stress of the commit again. In the walls with -implex it is the bar, ASDSteel1D. LayeredShell asks again by itself (at once)
LayeredShell LadrunoShellModifier | revert | at once: force | 0.091 one-asd asd-pf; 0.14 owner owner-pf native; 0.11 asd asd-tangent hysteretic; 0.079 asd-dead; 0.15 asd-dead-pf
LayeredShell LadrunoShellModifier | restore | new, at once: force | 0.091 one-asd asd-pf; 0.14 owner owner-pf native; 0.11 asd asd-tangent hysteretic; 0.079 asd-dead; 0.15 asd-dead-pf
LayeredShell LadrunoShellModifier | restore | live, at once: force | 0.091 one-asd asd-pf; 0.14 owner owner-pf native; 0.11 asd asd-tangent hysteretic; 0.079 asd-dead; 0.15 asd-dead-pf
LayeredShell LadrunoShellModifier | revert | asked again: force | 0.091 one-asd asd-pf; 0.14 owner owner-pf native; 0.11 asd asd-tangent hysteretic; 0.079 asd-dead; 0.15 asd-dead-pf
PlateFiber | revert | asked again: force | 0.079 one-asd
DoublePlateFiber | revert | asked again: force | 0.062 one-asd
LayeredMembraneSection | revert | asked again: force | 0.18 one-asd
LayeredShell LadrunoShellModifier | restore | new, asked again: force | 0.091 one-asd asd-pf; 0.14 owner owner-pf native; 0.11 asd asd-tangent hysteretic; 0.079 asd-dead; 0.15 asd-dead-pf
LayeredShell LadrunoShellModifier | restore | live, asked again: force | 0.091 one-asd asd-pf; 0.14 owner owner-pf native; 0.11 asd asd-tangent hysteretic; 0.079 asd-dead; 0.15 asd-dead-pf
PlateFiber | restore | new, asked again: force | 0.089 one-asd
PlateFiber | restore | live, asked again: force | 0.079 one-asd
DoublePlateFiber | restore | new, asked again: force | 0.072 one-asd
DoublePlateFiber | restore | live, asked again: force | 0.062 one-asd
LayeredMembraneSection | restore | live, asked again: force | 0.18 one-asd
# no issue: nan goes in, nan comes out, and the code says success. In the section and the law. LayeredShell refuses it since WP-1797
LayeredShell LadrunoShellModifier PlateFiber DoublePlateFiber LayeredMembraneSection | wild | silent nan at 1e200 | 1 j2
PlateFiber DoublePlateFiber | wild | silent nan at nan | 1 elastic ortho ladj2 j2 one-asd one-implex
LayeredMembraneSection | wild | silent nan at nan | 1 elastic ortho many ladj2 j2 one-asd one-implex
# by design today: the class, or one of its laws, does not say that it is safe, so it runs on one thread
LayeredShell | threads | asks for one thread | 1 elastic ortho many ladj2 j2 uneven asd asd-tangent asd-pf asd-dead asd-dead-pf rc rc-dual
LadrunoShellModifier | threads | asks for one thread | 1 elastic ortho many ladj2 j2 uneven one-asd one-implex owner owner-pf native asd asd-tangent asd-pf asd-dead asd-dead-pf hysteretic rc rc-dual
PlateFiber DoublePlateFiber | threads | asks for one thread | 1 elastic ortho ladj2 j2 one-asd one-implex
LayeredMembraneSection | threads | asks for one thread | 1 elastic ortho many ladj2 j2 one-asd one-implex
# by design today: the answer lives in a buffer of the class
LadrunoShellModifier | shared | tangent, by another section | 1 elastic ortho many ladj2 j2 uneven one-asd one-implex owner owner-pf native asd asd-tangent asd-pf asd-dead asd-dead-pf hysteretic rc rc-dual
LadrunoShellModifier | shared | force, by another section | 1 elastic ortho many ladj2 j2 uneven one-asd one-implex owner owner-pf native asd asd-tangent asd-pf asd-dead asd-dead-pf hysteretic rc rc-dual
LadrunoShellModifier | shared | initial tangent, by another section | 1 elastic ortho many ladj2 j2 uneven one-asd one-implex owner owner-pf native asd asd-tangent asd-pf asd-dead asd-dead-pf hysteretic rc rc-dual
LadrunoShellModifier | shared | own tangent, by its initial one | 1 ladj2 j2 uneven one-asd one-implex owner owner-pf native asd asd-tangent asd-pf asd-dead asd-dead-pf hysteretic rc rc-dual
PlateFiber DoublePlateFiber | shared | tangent, by another section | 1 elastic ortho ladj2 j2 one-asd one-implex
PlateFiber DoublePlateFiber | shared | force, by another section | 1 elastic ortho ladj2 j2 one-asd one-implex
PlateFiber DoublePlateFiber | shared | initial tangent, by another section | 1 elastic ortho ladj2 j2 one-asd one-implex
"""
GROWN = 2.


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
    out = []
    for what, (far, red) in answers.items():
        if red and what not in rows:
            out.append(("new", law, what, far))
        elif red and not far <= GROWN * rows[what]:
            out.append(("grown", law, what, far))
    return out + [("cured", law, what, far) for what, far in rows.items() if not answers.get(what, (0., 0))[1]]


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
        pytest.skip("no law of the list with this section answers this question")


def test_the_list_forgives_exactly_its_rows():
    """A new, a grown and a cured answer fail; so does the same answer of another section, question or law. And the list names what exists."""
    row = ("why", "LayeredShell", "revert", "at once: force", {"elastic": 10.})
    def says(section="LayeredShell", check="revert", law="elastic", what="at once: force", far=10., red=6):
        return [w[0] for w in judge([row], section, check, law, {what: (far, red)})]
    assert says() == says(far=19.) == says(far=.5) == []
    assert says(far=21.) == says(far=math.inf) == ["grown"]
    assert says(red=0) == ["cured"] and says(what="path after") == ["new", "cured"]
    assert says(section="LadrunoLayeredShell") == says(check="restore") == says(law="native") == ["new"]

    places = [(k[1:4], law) for k in KNOWN for law in k[4]]
    assert len(places) == len(set(places)), "two rows for one answer"
    for (section, check, _), law in places:
        assert section in SECTIONS and check in CHECKS and law in LAWS, (section, check, law)


# ---------------------------------------------------------------- proof that the questions bite: a right section with one fault put in
class Planted(Raw):
    """Around the command, in Python. What cannot be made here was found in builds that had it (WP-1764): an answer or an initial tangent in a
    buffer of the class (`shared`), class-wide scratch (`threads`), the code of the first layer alone (`refusal`), layers left out (`size`)."""
    kind = ""

    def __init__(self, h):
        super().__init__(h)
        self.e, self.asked, self.kept, self.read, self.sleeps = None, 0, None, False, False

    def turn(self, x):
        """Wrong sections that agree with themselves: the strains go in through A, the forces come out through A'."""
        if self.kind == "layup turned by 90 degrees":
            return np.array([x[1], x[0], -x[2], x[4], x[3], -x[5], x[7], -x[6]])
        if self.kind == "the two shears across are exchanged":
            return x[[0, 1, 2, 3, 4, 5, 7, 6]]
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
        again = self.e is not None and np.array_equal(self.e, e)
        self.e, self.asked, self.read = np.array(e), 0, False
        if self.kind == "tangent after a commit is the initial one":
            self.sleeps = False
        if again and self.kind == "the same strain again is skipped":
            return 0
        code = super().set(self.turn(self.e), *held)
        return 0 if self.kind == "refusal swallowed" else code

    def strain(self):
        e = self.e if self.kind in WRONG and self.e is not None else super().strain()
        return e[[0, 1, 2, 4, 3, 5, 6, 7]] if self.kind == "shows the two curvatures exchanged" else e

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
        self.read = True
        if self.sleeps:
            return super().initial()
        a = self.matrix(super().tangent())
        if self.kind == "tangent wrong for one sign of the curvature" and self.e is not None and self.e[3] < 0:
            a[24:27] *= -1
        if self.kind == "tangent plus 1 in the units of the model":
            a = a + np.eye(8).ravel()
        return a

    def initial(self):
        return super().tangent() if self.kind == "initial tangent is the current one" else self.matrix(super().initial())

    def commit(self):
        self.kept = None
        if self.kind == "state kept only if the tangent was read" and not self.read:
            return super().revert()
        self.sleeps = self.sleeps or self.kind == "tangent after a commit is the initial one"
        code = super().commit()
        return 0 if self.kind == "refusal at the commit swallowed" else code

    def revert(self):
        self.kept = None
        return 0 if self.kind == "revert does not reach the layers" else super().revert()

    def start(self):
        return 0 if self.kind == "start does not reach the layers" else super().start()

    def copy(self):
        if self.kind == "copy shares the layers":
            return type(self)(self.h)
        c = super().copy()
        c.sleeps = self.kind == "tangent of a copy is the initial one"
        if self.kind == "copy is virgin":
            ops.SectionTest("start", c.h)
        return c

    def restore(self, rec, live):
        s = super().restore(rec, live)
        if s:
            s.sleeps = self.kind == "tangent after a restore is the initial one"
        if s and self.kind == "restore gives virgin layers":
            ops.SectionTest("start", s.h)
        return s

    def parameter(self, *words):
        if self.kind == "parameter of layer i goes to the next one" and len(words) > 1:
            words = words[0], words[1] % 11 + 1, *words[2:]
        return super().parameter(*(("fiber", 1) if self.kind == "parameter reaches one layer" and len(words) == 1 else ()), *words)

    def rho(self): return 0. if self.kind == "no mass" else super().rho()
    def threads(self, *job): return 0 if self.kind == "asks for one thread" else super().threads(*job)

    def response(self, *words):
        return super().response(*((words[0], 12 - words[1], *words[2:]) if self.kind == "recorder counts from the other side" else words))


WRONG = "bending 36 % too soft", "shear across a tenth", "layup turned by 90 degrees", "half the thickness", "the two shears across are exchanged"
FAULTS = {                                                  # fault: one question and law that find it
    "initial tangent is the current one": ("initial", "native"),
    "tangent wrong for one sign of the curvature": ("tangent", "uneven"),
    "answers kept over a trial": ("tangent", "elastic"),
    "revert does not reach the layers": ("revert", "elastic"),
    "restore gives virgin layers": ("restore", "native"),
    "copy is virgin": ("copy", "native"),
    "copy shares the layers": ("copy", "native"),
    "threshold of 1 in the units of the model": ("units", "elastic"),
    "refusal swallowed": ("refusal", "refuses"),
    "answer moves when it is read": ("ask", "elastic"),
    "parameter reaches one layer": ("parameter", "elastic"),
    "refusal at the commit swallowed": ("refusal", "refuses-commit"),
    "start does not reach the layers": ("start", "ladj2"),
    "shows the two curvatures exchanged": ("ask", "elastic"),
    "state kept only if the tangent was read": ("unread", "ladj2"),
    "tangent after a commit is the initial one": ("ask", "ladj2"),
    "tangent of a copy is the initial one": ("copy", "owner"),
    "tangent after a restore is the initial one": ("restore", "owner"),
    "tangent plus 1 in the units of the model": ("units", "elastic"),
    "the same strain again is skipped": ("revert", "ladj2"),
    "parameter of layer i goes to the next one": ("parameter", "many"),
    "recorder counts from the other side": ("recorder", "many"),
    "no mass": ("mass", "many"),
    "asks for one thread": ("threads", "native"),
    **{w: ("size", "ortho") for w in WRONG},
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
def held(law="elastic"):
    """A new model with one section of this law, and the handle of a copy of it."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    layered(LAWS[law][0](1.))
    return ops.SectionTest("new", 10)


def asked(h, e):
    """Code of the strain, and the force."""
    return ops.SectionTest("strain", h, *e), ops.SectionTest("force", h)


def shell(tip=1e-3, dt=.1):
    """An element with section 10 that is pulled by `tip` in the time 1, ready to analyze."""
    for i, (x, y) in enumerate(((0, 0), (1, 0), (1, 1), (0, 1))):
        ops.node(i + 1, float(x), float(y), 0.)
    ops.element("ASDShellQ4", 1, 1, 2, 3, 4, 10)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(4, 1, 1, 1, 1, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, tip)
    ops.sp(3, 1, tip)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1e-10, 50)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", dt)
    ops.analysis("Static")


@pytest.mark.parametrize("call", [
    (), ("fly",), (3,), (None,), ("new",), ("new", 99), ("new", "x"), ("new", 10, "junk"), ("force",), ("force", 0), ("force", 2), ("force", 1, 1),
    ("strain", 1, 0.), ("strain", 1, *[0.] * 9), ("strain", 1, *[0.] * 8, "-hold"), ("strain", 1, *[0.] * 7, "x"),
    ("save", 1, 9), ("save", 1, 1, 5), ("record", 9), ("record", 1, 7), ("restore", 9), ("restore", 1, 1, 9),
    ("parameter", 1), ("parameter", 1, None), ("parameter", 1, "q" * 128), ("parameter", 1, "q" * 5000), ("response", 1), ("rho", 1, 1),
    ("update", 9, 1.), ("update", 1, 1e7, 3.), ("shared", 1), ("shared", 1, 1, 4),
    ("threads", 1, 2), ("threads", 1, 2, 2, 0.), ("threads", 1, 10 ** 9, 1, *[0.] * 8), ("threads", 1, 4096, 1, *[0.] * 8 * 30),
    ("clock", -1.), ("clock", math.inf), ("clock", math.nan), ("clock", 1., 2.)])
def test_a_wrong_call_is_an_error(call):
    h = held()
    assert ops.SectionTest("save", h) == 1 and ops.SectionTest("parameter", h, "E") == 1      # the calls speak of these
    with pytest.raises(Exception):
        ops.SectionTest(*call)
    code, f = asked(h, [1e-4] * 8)
    assert code == 0 and len(f) == 8                                          # and the section still answers


def test_codes_and_wipe():
    h = held()
    ops.SectionTest("strain", h, *[1e-4] * 8)
    assert ops.SectionTest("parameter", h, "no", "such") < 0                 # the section says no: a code, not an error
    with pytest.raises(Exception):
        ops.SectionTest("update", 1, 2.)                                     # and there is no parameter
    assert ops.SectionTest("response", h, "no", "such") == -1
    r = ops.SectionTest("save", h)
    other = ops.SectionTest("new", 10)
    for call in (("restore", r, other), ("save", other, r)):
        with pytest.raises(Exception):
            ops.SectionTest(*call)                                           # another section: its arrays may have other sizes
    assert ops.SectionTest("restore", r, h) == h and ops.SectionTest("start", h) == 0
    ops.wipe()
    for call in (("force", h), ("record", r), ("restore", r)):
        with pytest.raises(Exception):
            ops.SectionTest(*call)


def test_a_section_saved_elsewhere_first():
    """Saved into another record before, the section still has places of its own: its copy beside it does not overwrite it."""
    h = held("j2")
    ops.SectionTest("strain", h, 2e-3, *[0.] * 7)
    ops.SectionTest("commit", h)
    ops.SectionTest("save", h)
    r = ops.SectionTest("save", h)
    c = ops.SectionTest("copy", h)
    ops.SectionTest("strain", c, -9e-3, *[0.] * 7)
    ops.SectionTest("commit", c)
    before = asked(ops.SectionTest("restore", r), [0.] * 8)
    assert ops.SectionTest("save", c, r) == r
    assert asked(ops.SectionTest("restore", r), [0.] * 8) == before and before[1][0] < 0


def test_a_membrane_inside_another_section_is_refused():
    """Its empty constructor leaves a pointer unset and recvSelf deletes it: a broker that gives one out ends the process."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    membrane(plain(1., "ElasticIsotropic", E1, NU), 1., 10)
    ops.uniaxialMaterial("Elastic", 9, E1)
    ops.section("Aggregator", 20, 9, "Vy", "-section", 10)
    h = ops.SectionTest("new", 20)
    assert ops.SectionTest("restore", ops.SectionTest("save", h)) < 0 and len(ops.SectionTest("force", h)) == 4


def test_a_section_without_strains_is_refused():
    held()
    ops.section("Parallel", 20, 10, 10)                                      # of two shells: its order is 0
    with pytest.raises(Exception):
        ops.SectionTest("new", 20)


def test_a_model_does_not_feel_the_command():
    """A shell with an IMPL-EX law, whose answer hangs on the time step, gives the same bits with sections held and asked beside it."""
    def run(beside):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        layered(LAWS["native"][0](1.))
        shell()
        out = []
        for k in range(10):
            if beside:
                h = ops.SectionTest("new", 10)
                ops.SectionTest("clock", .3)
                assert asked(h, path(1)[k])[0] == 0 == ops.SectionTest("commit", h)
                assert asked(h, (math.nan,) * 8)[0] != 0 != ops.SectionTest("commit", h)        # the section refuses it, see `wild`
                ops.SectionTest("revert", h)
            assert ops.analyze(1) == 0
            out += [*ops.eleResponse(1, "forces"), *ops.nodeDisp(2), *ops.nodeDisp(3)]
        return out
    assert run(False) == run(True)


def test_a_refusal_here_does_not_stop_the_model():
    """A law counts its refusals at the commit for the whole process, and the next commit of a model reads that count."""
    h = held("refuses-commit")
    shell(1e-5)
    assert ops.analyze(1) == 0
    assert ops.SectionTest("strain", h, *[math.nan] * 8) != 0 and ops.SectionTest("commit", h) != 0
    assert ops.analyze(1) == 0


def test_the_element_of_a_model_is_not_asked():
    """The active element is the last one of the model. A law that wants a length must not get it from there, and a law outside must still."""
    h = held("refuses")
    shell(1e-6)
    assert ops.analyze(1) == 0
    assert asked(h, path(1)[3])[0] != 0
    concrete_outside = [1e-5, 0., 0., 0., 0., 0.]
    ops.NDTest("SetStrain", 1, *concrete_outside)                            # NDTest leaves the active element of the model in place
    assert abs(ops.NDTest("GetStress", 1)[0]) > 100.


def test_the_time_step_is_its_own():
    """IMPL-EX looks ahead by the ratio of two time steps. Here they are those of `clock`, and the step of a model is left alone."""
    def last(dt):
        for e in path(1)[:3]:
            ops.SectionTest("strain", h, *e)
            ops.SectionTest("commit", h)
        ops.SectionTest("clock", dt)
        return asked(h, path(1)[3])[1][0]
    h = held("native")
    one = last(1.)
    h = held("native")
    assert abs(last(3.) - one) > 1.                                          # and `wipe` has set the clock back to 1

    def outside(beside):
        """The last of three steps with NDTest, which reads the time step of the process."""
        h = held()
        ops.nDMaterial("ASDConcrete3D", 7, E1, NU, "-Ce", *BE, "-Cs", *BS, "-Cd", *BD, "-Te", *TAIL[0], "-Ts", *TAIL[1], "-Td", *TAIL[2], "-implex")
        shell()
        assert ops.analyze(1) == 0
        for k in range(3):
            if beside and k == 2:
                ops.SectionTest("clock", 7.)
                asked(h, [1e-5] * 8)
            ops.NDTest("SetStrain", 7, 1e-4 * (k + 1), 0., 0., 0., 0., 0.)
            s = ops.NDTest("GetStress", 7)
            ops.NDTest("CommitState", 7)
        return s
    assert outside(False) == outside(True)


def test_a_strain_is_a_step_also_beside_a_model_at_rest():
    """After a step of a model time stands still, and a law with -implexClock step would not look ahead."""
    def ahead(at_rest):
        h = held("one-implex")
        shell(1e-5)
        if at_rest:
            assert ops.analyze(1) == 0
        for e in path(1)[:3]:
            f = asked(h, e)[1]
            ops.SectionTest("commit", h)
        return f
    assert ahead(False) == ahead(True)


@pytest.mark.skipif(not os.path.exists("/proc/self/status"), reason="memory is read from /proc")
def test_wipe_frees_the_sections():
    """Thirty rounds of sections with 400 layers: without the cleanup in `wipe` they leave more than 50 MB."""
    def memory():
        with open("/proc/self/status") as f:
            return int(next(x for x in f if x.startswith("VmRSS")).split()[1])

    def rounds(n):
        for _ in range(n):
            held()
            layered([(1, T / 400)] * 400, tag=20)
            r = ops.SectionTest("save", ops.SectionTest("new", 20))
            for _ in range(4):
                ops.SectionTest("restore", r)
        ops.wipe()
    rounds(5)
    before = memory()
    rounds(30)
    assert memory() - before < 5000                                          # kB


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
            for law in ("elastic", "ortho", "many", "ladj2", "uneven", "owner", "native", "refuses", "refuses-commit"):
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
