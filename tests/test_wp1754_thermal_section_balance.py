"""forceBeamColumnThermal: a state is accepted only when its sections carry the forces of the member (#1754).

The loop inside the element stopped on the energy of a linearised deformation residual, as forceBeamColumn
did before #1697. Here heat alone is enough to go wrong: the first pass of a heated member takes the thermal
strain as the new section deformation, the residual is zero, and the step was accepted although the sections
carried nothing (2-D, clamped) or the forces of the step before (3-D, free).

Oracle, written here and not taken from the element: statics for the section forces of a cantilever, closed
forms for an elastic member, and for the rest an own integration of fibres (bilinear steel, or the elastic
steel of EN 1993-1-2 whose modulus falls with the temperature) over the section and along the member.
"""
import functools
import subprocess
from pathlib import Path

import numpy as np
import pytest

import test_wp1697_plastic_sections as plastic
from _tcl_exe import tcl_exe
from _testbed import ops

pytestmark = [pytest.mark.zone_a]

ELEMENT = "forceBeamColumnThermal"
L, E, ALPHA, B, H, FIBRES = 3.0, 2.0e8, 1.2e-5, 0.2, 0.4, 16          # kN, m
AREA = B * H
Y = np.array([-H / 2 + (i + 0.5) * H / FIBRES for i in range(FIBRES)])   # from the hot face up
INERTIA = float(np.sum(AREA / FIBRES * Y ** 2))
EDGE = 0.6 * H                                                       # where the temperatures are given
_S = (3.0 / 7.0) ** 0.5
POINTS = [(x + 1) / 2 for x in (-1.0, -_S, 0.0, _S, 1.0)]            # Lobatto, on 0..1
WEIGHTS = [w / 2 for w in (0.1, 49 / 90, 32 / 45, 49 / 90, 0.1)]
FY, HARDENING = 4.0e4, 0.02                                          # low: 40 degrees are enough to yield
FORCE, MOMENT = FY * AREA, FY * B * H * H / 6                        # sizes to compare errors with


# ------------------------------------------------------------------------------------------ oracle
class Elastic:
    """ElasticThermal with a constant expansion coefficient."""

    command = ("ElasticThermal", 1, E, ALPHA)

    def expansion(self, t):
        return ALPHA * t

    def trial(self, strain, t):
        """Stress and tangent of every fibre."""
        return E * strain, np.full(FIBRES, E)

    def commit(self, strain, t):
        pass


class SoftSteel(Elastic):
    """Linear in the strain; modulus and expansion of EN 1993-1-2, t counted from 20 degrees."""

    command = ("ElasticThermal", 1, E, ALPHA, "-SteelSoft")
    factors = [1.0, 1.0, 0.9, 0.8, 0.7, 0.6, 0.31, 0.13, 0.09]       # at 20 (t = 0), 100, 200, ...

    def expansion(self, t):
        c = t + 20.0
        return np.where(t <= 1.0, 1.2164e-5 * t, -2.416e-4 + 1.2e-5 * c + 0.4e-8 * c * c)

    def trial(self, strain, t):
        modulus = E * np.interp(t, [0.0] + [80.0 + 100.0 * k for k in range(8)], self.factors)
        return modulus * strain, modulus


class Bilinear:
    """Steel01Thermal up to 100 degrees: constant modulus and strength, linear kinematic hardening."""

    command = ("Steel01Thermal", 1, FY, E, HARDENING)

    def __init__(self):
        self.h = E * HARDENING / (1.0 - HARDENING)
        self.p = np.zeros(FIBRES)

    def expansion(self, t):
        return np.where(t <= 20.0, 0.0, -2.416e-4 + 1.2e-5 * t + 0.4e-8 * t * t)

    def _return(self, strain):
        stress = E * (strain - self.p)
        over = np.abs(stress - self.h * self.p) - FY
        return stress, np.where(over > 0.0, over / (E + self.h), 0.0) * np.sign(stress - self.h * self.p)

    def trial(self, strain, t):
        stress, dp = self._return(strain)
        return stress - E * dp, np.where(dp != 0.0, E * HARDENING, E)

    def commit(self, strain, t):
        self.p = self.p + self._return(strain)[1]


def temperatures(hot, cold):
    return hot + (Y + EDGE) / (2.0 * EDGE) * (cold - hot)


def newton(residual, x, small, what):
    """Newton for residual(x) = (r, tangent); each step is cut until |r| falls."""
    r, k = residual(x)
    for _ in range(300):
        if np.max(np.abs(r)) <= small:
            return x
        full, size = np.linalg.solve(k, r), np.linalg.norm(r)
        for cut in (1.0, 0.5, 0.25, 0.1, 0.03, 0.01):
            r, k = residual(x - cut * full)
            if np.linalg.norm(r) < size:
                break
        x = x - cut * full
    raise AssertionError(f"the oracle found no {what}")


class Section:
    """Fibres across the depth; strain = e - y k, moment positive where the far face is compressed."""

    def __init__(self, law):
        self.law = law()
        self.d = np.zeros(2)                                         # e, k H

    def strain(self, d, t):
        return d[0] - Y / H * d[1] - self.law.expansion(t)

    def forces(self, d, t):
        """N and M / H, and their derivatives to e and k H."""
        stress, tangent = (v * AREA / FIBRES for v in self.law.trial(self.strain(d, t), t))
        arm = -Y / H
        mixed = np.sum(arm * tangent)
        return (np.array([np.sum(stress), np.sum(arm * stress)]),
                np.array([[np.sum(tangent), mixed], [mixed, np.sum(arm * arm * tangent)]]))

    def deformation(self, wanted, t):
        """e and k H that carry N and M / H, and the flexibility there."""
        def residual(d):
            f, k = self.forces(d, t)
            return f - wanted, k

        d = newton(residual, self.d, 1e-10 * FORCE, "section state")
        return d, np.linalg.inv(self.forces(d, t)[1])

    def commit(self, d, t):
        self.d = d
        self.law.commit(self.strain(d, t), t)


class Cantilever:
    """Statics gives the section forces; the free end follows from the section deformations."""

    def __init__(self, law):
        self.sections = [Section(law) for _ in POINTS]

    def step(self, t, n, moment):
        """Section forces N, M, and the end displacements u, w, rotation."""
        wanted = [np.array([n, moment(x * L)]) for x in POINTS]
        found = [s.deformation(f / [1.0, H], t)[0] for s, f in zip(self.sections, wanted)]
        for s, d in zip(self.sections, found):
            s.commit(d, t)
        end = sum(w * L * np.array([d[0], d[1] / H * L * (1 - x), d[1] / H]) for w, x, d in zip(WEIGHTS, POINTS, found))
        return wanted, end


class Held:
    """Both ends held, or the far end on an axial spring: N and the two end moments (over H) are redundant."""

    def __init__(self, law, spring=None):
        self.sections = [Section(law) for _ in POINTS]
        self.spring = spring
        self.q = np.zeros(3)

    def step(self, t, load):
        shape = [np.array([[1.0, 0.0, 0.0], [0.0, 1.0 - x, x]]) for x in POINTS]
        span = [np.array([0.0, load * L * L * x * (x - 1) / 2 / H]) for x in POINTS]

        def gap(q):
            out, k = np.zeros(3), np.zeros((3, 3))
            for s, b, p, w in zip(self.sections, shape, span, WEIGHTS):
                d, f = s.deformation(b @ q + p, t)
                out += w * b.T @ d
                k += w * b.T @ f @ b
            if self.spring:
                out[0] += q[0] / (self.spring * L)
                k[0, 0] += 1.0 / (self.spring * L)
            return out, k

        self.q = newton(gap, self.q, 1e-13, "redundants")
        carried = [b @ self.q + p for b, p in zip(shape, span)]
        for s, f in zip(self.sections, carried):
            s.commit(s.deformation(f, t)[0], t)
        return [f * [1.0, H] for f in carried]


@functools.lru_cache(maxsize=None)
def held(law, hot, cold, path, load, spring):
    """Section forces under gravity, and after each step of the fire."""
    truth = Held(law, spring)
    return [truth.step(temperatures(f * hot, f * cold), load) for f in (0.0, *path)]


@functools.lru_cache(maxsize=None)
def cantilever(law, steps):
    """(load factor, heat factor, axial force, load at the end) of each step: section forces, displacements."""
    truth = Cantilever(law)
    return [truth.step(temperatures(warm * hot, warm * cold), f * n, lambda x: f * p * (L - x) ** 2 / 2)
            for f, warm, hot, cold, n, p in steps]


# ------------------------------------------------------------------------------------------- model
def ndf(ndm):
    return 3 * (ndm - 1)


def space(ndm):
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", ndf(ndm))
    ops.node(1, *([0.0] * ndm))
    ops.node(2, L, *([0.0] * (ndm - 1)))
    ops.fix(1, *([1] * ndf(ndm)))
    ops.geomTransf("Linear", 1, *(() if ndm == 2 else (0.0, 0.0, 1.0)))


def member(ndm, law, far="free", element=ELEMENT):
    space(ndm)
    if far == "held":
        ops.fix(2, *([1] * ndf(ndm)))
    ops.uniaxialMaterial(*law.command)
    ops.section("FiberThermal", 1, *(() if ndm == 2 else ("-GJ", 1.0e4)))
    for y in Y:
        for z in ((0.0,) if ndm == 2 else (-B / 4, B / 4)):
            ops.fiber(float(y), z, AREA / FIBRES / (ndm - 1), 1)
    ops.beamIntegration("Lobatto", 1, 1, 5)
    ops.element(element, 1, 1, 2, 1, 1)


def heat(path, hot, cold, pattern=2):
    """The temperatures at the two faces times the factors of `path`, one for each step from now on."""
    now = ops.getTime()
    ops.timeSeries("Path", pattern, "-time", *(now + k for k in range(len(path) + 1)), "-values", 0.0, *path)
    ops.pattern("Plain", pattern, pattern)
    ops.eleLoad("-ele", 1, "-type", "-beamThermal", hot, -EDGE, cold, EDGE)


def member_load(ndm, load):
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", load, *(() if ndm == 2 else (0.0,)))


def static(step=1.0, tol=1.0e-6, algorithm="Newton"):
    ops.wipeAnalysis()
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", tol, 50)
    ops.algorithm(algorithm)
    ops.integrator("LoadControl", step)
    ops.analysis("Static", "-noWarnings")


def sections():
    """Axial force and moment that each section carries: not what equilibrium asks for."""
    return [np.array(ops.eleResponse(1, "section", i + 1, "force")[:2]) for i in range(len(POINTS))]


def end_forces():
    """Axial force and end moments of the element, as section forces at its two ends."""
    f = ops.eleForce(1)
    m = ops.getNDM()[0]
    last = ndf(m)
    return np.array([-f[0], -f[last - 1]]), np.array([f[last], f[-1]])


def compare(wanted, where, tol=1.0e-6):
    size = np.array([1.0, H]) * max([1e-3 * FORCE] + [float(np.max(np.abs(w / [1.0, H]))) for w in wanted])
    for i, (g, w) in enumerate(zip(sections(), wanted)):
        assert np.all(np.abs(g - w) <= tol * size), f"{where}: section {i + 1} carries {g}, should carry {w}"
    for g, w in zip(end_forces(), (wanted[0], wanted[-1])):
        assert np.all(np.abs(g - w) <= tol * size), f"{where}: the element gives {g}, should give {w}"


def end_displacement(ndm):
    return np.array([ops.nodeDisp(2, 1), ops.nodeDisp(2, 2), ops.nodeDisp(2, 3 if ndm == 2 else 6)])


SPACES = pytest.mark.parametrize("ndm", (2, 3))
STEPS = pytest.mark.parametrize("steps", (1, 4, 20))


def up(steps):
    return [k / steps for k in range(1, steps + 1)]


def up_and_down(steps):
    return up(steps) + up(steps)[-2::-1] + [0.0]


# ------------------------------------------------------------------------- heat alone: closed forms
@SPACES
@STEPS
def test_a_free_member_gets_longer_and_carries_nothing(ndm, steps):
    member(ndm, Elastic)
    heat(up(steps), 400.0, 400.0)
    static()
    for f in up(steps):
        assert ops.analyze(1) == 0
        compare([np.zeros(2)] * 5, f"factor {f}")
        assert end_displacement(ndm) == pytest.approx([ALPHA * 400.0 * f * L, 0.0, 0.0], abs=1e-12)


@SPACES
@STEPS
def test_a_clamped_member_carries_ea_alpha_t(ndm, steps):
    member(ndm, Elastic, "held")
    heat(up(steps), 400.0, 400.0)
    static()
    for f in up(steps):
        assert ops.analyze(1) == 0
        compare([np.array([-E * AREA * ALPHA * 400.0 * f, 0.0])] * 5, f"factor {f}")


@SPACES
@STEPS
@pytest.mark.parametrize("share", (0.01, 1.0, 50.0))
def test_a_partly_restrained_member_shares_the_strain(ndm, steps, share):
    member(ndm, Elastic)
    ops.fix(2, 0, *([1] * (ndf(ndm) - 1)))
    ops.node(3, L + 1.0, *([0.0] * (ndm - 1)))
    ops.fix(3, *([1] * ndf(ndm)))
    k = share * E * AREA / L
    ops.uniaxialMaterial("Elastic", 9, k)
    ops.element("Truss", 9, 2, 3, 1.0, 9)
    heat(up(steps), 400.0, 400.0)
    static()
    for f in up(steps):
        assert ops.analyze(1) == 0
        u = ALPHA * 400.0 * f * L / (1.0 + share)
        compare([np.array([-k * u, 0.0])] * 5, f"factor {f}")
        assert ops.nodeDisp(2, 1) == pytest.approx(u, rel=1e-9)


@SPACES
@STEPS
@pytest.mark.parametrize("far", ("free", "held"))
def test_a_gradient_bends_a_free_member_and_loads_a_clamped_one(ndm, steps, far):
    member(ndm, Elastic, far)
    heat(up(steps), 300.0, -300.0)
    static()
    curvature = ALPHA * 600.0 / (2.0 * EDGE)
    for f in up(steps):
        assert ops.analyze(1) == 0
        k = curvature * f
        compare([np.array([0.0, -E * INERTIA * k if far == "held" else 0.0])] * 5, f"factor {f}")
        if far == "free":
            assert end_displacement(ndm) == pytest.approx([0.0, k * L * L / 2, k * L], rel=1e-9, abs=1e-12)


# --------------------------------------------------------------- softening, yielding and cooling
def accepted(steps, where):
    """Two steps up and two down may fail: then openly. From six steps on none may."""
    if ops.analyze(1) == 0:
        return True
    assert steps == 2, where
    return False


@SPACES
@pytest.mark.parametrize("law, hot, cold", ((SoftSteel, 600.0, 600.0), (SoftSteel, 600.0, 150.0),
                                            (Bilinear, 95.0, 95.0), (Bilinear, 99.0, 40.0)),
                         ids=("soft", "soft-gradient", "yields", "yields-gradient"))
@pytest.mark.parametrize("steps", (2, 6, 20))
@pytest.mark.parametrize("load", (0.0, -60.0), ids=("bare", "loaded"))
@pytest.mark.parametrize("share", (None, 0.5), ids=("clamped", "spring"))
def test_a_held_member_through_heating_and_cooling(ndm, law, hot, cold, steps, load, share):
    """Gravity first, then the fire goes up and comes back. Sections and ends follow the own integration."""
    member(ndm, law)
    ops.fix(2, 0 if share else 1, *([1] * (ndf(ndm) - 1)))
    spring = share and share * E * AREA / L
    if spring:
        ops.node(3, L + 1.0, *([0.0] * (ndm - 1)))
        ops.fix(3, *([1] * ndf(ndm)))
        ops.uniaxialMaterial("Elastic", 9, spring)
        ops.element("Truss", 9, 2, 3, 1.0, 9)
    path = up_and_down(steps)
    truth = held(law, hot, cold, tuple(path), load, spring)
    static(algorithm="NewtonLineSearch")
    if load:
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        member_load(ndm, load)
        assert ops.analyze(1) == 0
        compare(truth[0], "gravity")
    heat(path, hot, cold)
    for i, f in enumerate(path):
        where = f"step {i + 1}, factor {f:.3f}"
        if not accepted(steps, where):
            return
        compare(truth[i + 1], where, 1e-4)
    if law is Bilinear:
        assert sections()[2][0] > 0.05 * FORCE                       # it yielded, so cooling pulls
    else:
        assert abs(sections()[2][0]) < 1e-3 * FORCE


@SPACES
@pytest.mark.parametrize("law, hot, cold", ((SoftSteel, 600.0, 150.0), (Bilinear, 99.0, 40.0)), ids=("soft", "yields"))
@pytest.mark.parametrize("steps", (2, 6, 20))
def test_gravity_then_fire_on_a_cantilever(ndm, law, hot, cold, steps):
    """The section forces are those of gravity at every temperature; the free end moves."""
    load, axial, path = -50.0, -800.0, up_and_down(steps)
    truth = cantilever(law, tuple([(f, 0.0, hot, cold, axial, load) for f in up(10)]
                                  + [(1.0, f, hot, cold, axial, load) for f in path]))
    member(ndm, law)
    ops.timeSeries("Path", 1, "-time", *range(11), 1.0e9, "-values", 0.0, *up(10), 1.0)
    ops.pattern("Plain", 1, 1)
    member_load(ndm, load)
    ops.load(2, axial, *([0.0] * (ndf(ndm) - 1)))
    static(algorithm="NewtonLineSearch")
    size = 0.0
    for i, (wanted, end) in enumerate(truth):
        where = f"step {i - 9} of the fire"
        if i == 10:
            heat(path, hot, cold)
        if not accepted(steps if i >= 10 else None, where):
            return
        compare(wanted, where, 1e-4)
        size = max(size, float(np.max(np.abs(end))))
        assert np.max(np.abs(end_displacement(ndm) - end)) <= 1e-3 * size, f"{where}: {end_displacement(ndm)}, {end}"


# -------------------------------------------- steel whose modulus falls, under a constant tip load
class HotSteel:
    """Steel01Thermal above 100 degrees: EN 1993-1-2, t as it is given. The whole section yields at MP."""

    command = ("Steel01Thermal", 1, 3.0e5, E, 0.01)
    MP = 3.0e5 * B * H * H / 4

    @staticmethod
    def modulus(t):
        return E * np.interp(t, [0.0, 100.0, 200.0, 300.0, 400.0], [1.0, 1.0, 0.9, 0.8, 0.7])


def steel_cantilever(ndm, moment, algorithm="Newton"):
    """The load is on, and stays."""
    member(ndm, HotSteel)
    ops.timeSeries("Path", 1, "-time", 0.0, 4.0, 1.0e9, "-values", 0.0, 1.0, 1.0)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, moment / L, *([0.0] * (ndf(ndm) - 2)))
    static(tol=1e-7 * HotSteel.MP, algorithm=algorithm)
    assert ops.analyze(4) == 0


@SPACES
@pytest.mark.parametrize("warming", (10.0, 25.0))
def test_a_loaded_steel_cantilever_softens_with_the_heat(ndm, warming):
    """All elastic, so the end goes down by P L^3 / (3 E(t) I). Steel01Thermal kept the stress of the last
    temperature where the strain had not changed, and the end did not move at all."""
    moment = 0.1 * HotSteel.MP
    steel_cantilever(ndm, moment)
    ts = [warming * k for k in range(1, round(400.0 / warming) + 1)]
    heat(ts, 1.0, 1.0)
    for t in ts:
        assert ops.analyze(1) == 0, f"{t} degrees"
        wanted = moment * L ** 2 / (3 * HotSteel.modulus(t) * INERTIA)
        assert abs(ops.nodeDisp(2, 2) - wanted) <= 1e-6 * wanted, f"{t} degrees: {ops.nodeDisp(2, 2)}, not {wanted}"
        compare([np.array([0.0, moment * (1 - x)]) for x in POINTS], f"{t} degrees")


@pytest.mark.parametrize("ndm, cut", ((2, 1), (2, 2), (2, 4), (3, 2), (3, 4)))
def test_a_yielded_steel_cantilever_gets_through_a_fire_with_newton(ndm, cut):
    """With the old stress of Steel01Thermal a step of the cooling failed in 2-D, cut or not: the law had a
    jump at the strain of the last step, and the iteration went over it for ever."""
    moment = 0.8 * HotSteel.MP
    steel_cantilever(ndm, moment)
    heat([100.0, 200.0, 300.0, 250.0, 200.0, 150.0, 100.0, 50.0, 20.0], 1.0, 1.0)
    ops.integrator("LoadControl", 1.0 / cut)
    for k in range(1, 9 * cut + 1):
        assert ops.analyze(1) == 0, f"step {k}"
        compare([np.array([0.0, moment * (1 - x)]) for x in POINTS], f"step {k}")
        bent = [ops.eleResponse(1, "section", i + 1, "deformation")[1] for i in range(5)]
        turn = end_displacement(ndm)[2]
        assert abs(L * np.dot(WEIGHTS, bent) - turn) <= 2e-3 * abs(turn), f"step {k}: {bent}, end {turn}"


# ------------------------------------------------------------- at constant temperature, as #1697
MY, EI, EA = 6.0, 30.0, 1.0e5


def hinge_member(ndm, b, element=ELEMENT, far=()):
    space(ndm)
    if far:
        ops.fix(2, *far)
    ops.uniaxialMaterial("Steel01", 1, MY, EI, b)
    ops.uniaxialMaterial("Elastic", 2, EA)
    ops.section("Aggregator", 1, 2, "P", 1, "Mz", *(() if ndm == 2 else (1, "My", 2, "T")))
    ops.beamIntegration("Lobatto", 1, 1, 5)
    ops.element(element, 1, 1, 2, 1, 1)


def tip_path(ndm, path):
    ops.timeSeries("Path", 1, "-time", *range(len(path) + 1), "-values", 0.0, *path)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, 1.0 / L, *([0.0] * (ndf(ndm) - 2)))


def run_tip_path(ndm, b, path, element=ELEMENT):
    """The accepted steps: tip displacement, section moments and iterations. The moments follow statics."""
    hinge_member(ndm, b, element)
    tip_path(ndm, path)
    static(tol=1e-10)
    out = []
    for k, f in enumerate(path):
        if ops.analyze(1) != 0:
            break
        got = [ops.eleResponse(1, "section", i + 1, "force")[1] for i in range(5)]
        for x, m in zip(POINTS, got):
            assert abs(m - f * (1 - x)) <= 1e-6 * MY, f"{element} step {k + 1}: sections {got}, base by statics {f}"
        out.append((ops.nodeDisp(2, 2), *got, ops.testIter()))
    return out


@SPACES
@pytest.mark.parametrize("b", (0.02, 0.05))
@pytest.mark.parametrize("top, down", ((1.5, 0.1), (1.5, 0.25), (1.3, 0.2)))
def test_unloading_after_yielding_follows_statics_or_fails(ndm, b, top, down):
    peak = top * MY
    loading = [MY * k / 5 for k in range(1, 6)] + [(MY + peak) / 2, peak]
    coarse = loading + [peak * (1 - down * k) for k in range(1, round(1 / down) + 1)]
    fine = loading + [peak * (1 - 0.01 * k) for k in range(1, 101)]
    assert len(run_tip_path(ndm, b, coarse)) >= len(loading)
    assert len(run_tip_path(ndm, b, fine)) == len(fine)


@SPACES
@pytest.mark.parametrize("b", (0.02, 0.05))
def test_without_heat_it_is_the_forcebeamcolumn(ndm, b):
    """The same steps are accepted, with the same numbers to the last bit."""
    for path in ([9.0 * k / 20 for k in range(1, 21)] + [9.0 - 0.3 * k for k in range(1, 61)], [6.0, 9.0, 8.1], [3.0, 9.0, 6.75, 0.0]):
        assert run_tip_path(ndm, b, path) == run_tip_path(ndm, b, path, "forceBeamColumn")


# ------------------------------------------------------------------------- loads that are removed
class _ThermalInstead:
    """`ops` that builds the thermal element where a deck asks for forceBeamColumn."""

    def __getattr__(self, name):
        return getattr(ops, name)

    def element(self, kind, *args):
        return ops.element(ELEMENT if kind == "forceBeamColumn" else kind, *args)


@SPACES
@pytest.mark.parametrize("points", (5, 7))
def test_a_cracked_section_deforms_with_the_nodes(ndm, points, monkeypatch):
    """The case of #1697 in which a member has no stiffness left, so that the energy says nothing."""
    monkeypatch.setattr(plastic, "ops", _ThermalInstead())
    plastic.test_a_cracked_section_with_yielded_bars_deforms_with_the_nodes(ndm, points)


@SPACES
@pytest.mark.parametrize("hot", (False, True))
def test_removed_pattern_leaves_only_the_heat(ndm, hot):
    """The nodes of the member do not move; the forces of the load have to go with the pattern."""
    member(ndm, Elastic, "held")
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    member_load(ndm, -60.0)
    static()
    if hot:
        heat([1.0] * 9, 400.0, 200.0)
    for _ in range(2):
        assert ops.analyze(1) == 0
    t = temperatures(400.0, 200.0) * hot
    compare(Held(Elastic).step(t, -60.0), "with the load")
    ops.remove("loadPattern", 1)
    for _ in range(2):
        assert ops.analyze(1) == 0
        compare(Held(Elastic).step(t, 0.0), "without the load")


@SPACES
def test_a_failed_step_can_be_cut(ndm):
    """A cantilever that has yielded, then a large change of load and temperature: where the whole step
    fails, smaller ones from the same committed state arrive at the right forces."""
    load = -75.0
    member(ndm, Bilinear)
    path = [0.25, 0.5, 0.75, 1.0, 0.0]
    ops.timeSeries("Path", 1, "-time", *range(6), "-values", 0.0, *path)
    ops.pattern("Plain", 1, 1)
    member_load(ndm, load)
    heat([0.0, 0.0, 0.0, 0.0, 1.0], 99.0, 40.0)
    static()
    truth = Cantilever(Bilinear)

    def follow(f, warm):
        wanted, end = truth.step(temperatures(99.0 * warm, 40.0 * warm), 0.0, lambda x: f * load * (L - x) ** 2 / 2)
        compare(wanted, f"load {f}, heat {warm}", 1e-4)
        assert np.max(np.abs(end_displacement(ndm) - end)) <= 1e-3 * np.max(np.abs(end))

    for f in path[:4]:
        assert ops.analyze(1) == 0
        follow(f, 0.0)
    step = 1.0
    while ops.getTime() < 5.0 - 1e-9:
        ops.integrator("LoadControl", min(step, 5.0 - ops.getTime()))
        if ops.analyze(1) != 0:
            step /= 2
            assert step > 1e-3, "no step is small enough"
            continue
        done = ops.getTime() - 4.0
        follow(1.0 - done, done)


# ----------------------------------------------------------------------------------- classic Tcl
def test_classic_tcl(tmp_path):
    exe = tcl_exe()
    if exe is None:
        pytest.skip("the classic Tcl program is not built")
    deck = Path(__file__).resolve().parent / "tcl" / "wp1754_thermal_section_balance.tcl"
    done = subprocess.run([exe, str(deck)], cwd=tmp_path, capture_output=True, text=True, timeout=60, errors="replace")
    text = done.stdout + done.stderr
    assert "WP1754_THERMAL_SECTION_BALANCE: PASS" in text, text[-3000:]
