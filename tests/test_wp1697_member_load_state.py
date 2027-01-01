"""forceBeamColumn: a state is accepted only when its sections carry the forces of the member (#1697).

The loop inside the element stopped on the energy of a linearised deformation residual. On its
initial-flexibility pass that residual can be zero while the sections are far from balance, so a
load that changed after yielding, on the member or at its node, gave wrong displacements with
`analyze` 0. And after `remove loadPattern` a member whose nodes do not move kept the forces of the load.

Oracle, written here and not taken from the element: the moment diagram of a cantilever follows
from statics, that of a propped cantilever from one redundant force; the curvature of each section
from its own integration of a bilinear kinematic law, for a section or for its fibres; the
displacement from the Lobatto rule.
"""
import functools
import subprocess
from pathlib import Path

import pytest

from _tcl_exe import tcl_exe
from _testbed import ops

pytestmark = [pytest.mark.zone_a]

ELEMENT = "forceBeamColumn"
L, EI, EA, MY, W = 3.0, 30.0, 1.0e4, 6.0, 3.0
_S = (3.0 / 7.0) ** 0.5
POINTS = [(x + 1) / 2 for x in (-1.0, -_S, 0.0, _S, 1.0)]            # Lobatto, on 0..1
WEIGHTS = [w / 2 for w in (0.1, 49 / 90, 32 / 45, 49 / 90, 0.1)]
A, B, X = 0.15, 0.9, 0.8                                             # partial load, point load (x/L)
LOADS = ("uniform", "point", "partial")
NODAL = ("tip", "end moment")

# fibre section: FIBERS layers over a depth, one bilinear steel
FIBERS, DEPTH, WIDTH, E_S, F_Y = 12, 0.4, 0.2, 2.0e4, 1.0e3


# ------------------------------------------------------------------------------------------ oracle
class Bilinear:
    """Moment-curvature law with linear kinematic hardening, in closed form."""

    def __init__(self, b, stiffness=EI, strength=MY):
        self.k, self.y = stiffness, strength
        self.h = stiffness * b / (1.0 - b)
        self.p = 0.0

    def trial(self, m):
        over = abs(m - self.h * self.p) - self.y
        p = self.p
        if over > 0.0:
            p += over / self.h * (1.0 if m > self.h * self.p else -1.0)
        return m / self.k + p, p

    def commit(self, m):
        curvature, self.p = self.trial(m)
        return curvature


class Fibres:
    """Symmetric section without axial force: the plane turns about its centroid."""

    def __init__(self, b):
        t = DEPTH / FIBERS
        self.y = [-DEPTH / 2 + (i + 0.5) * t for i in range(FIBERS)]
        self.area = WIDTH * t
        self.h = E_S * b / (1.0 - b)
        self.p = [0.0] * FIBERS

    def _stress(self, e, p):
        s = E_S * (e - p)
        over = abs(s - self.h * p) - F_Y
        if over > 0.0:
            dp = over / (E_S + self.h) * (1.0 if s > self.h * p else -1.0)
            return s - E_S * dp, p + dp
        return s, p

    def _moment(self, curvature):
        return sum(y * self.area * self._stress(y * curvature, p)[0] for y, p in zip(self.y, self.p))

    def trial(self, m):
        lo, hi = -200.0, 200.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if self._moment(mid) < m:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi), None

    def commit(self, m):
        curvature = self.trial(m)[0]
        self.p = [self._stress(y * curvature, p)[1] for y, p in zip(self.y, self.p)]
        return curvature


def cantilever_moment(kind, x):
    """Hogging moment at x of a load of intensity W (point load: W L) on a cantilever held at x = 0."""
    if kind == "uniform":
        return W * (L - x) ** 2 / 2
    if kind == "point":
        return W * L * max(X * L - x, 0.0)
    if kind == "tip":
        return W * L * (L - x) / 2
    if kind == "end moment":
        return W * L * L / 2
    start = max(A * L, x)
    return W * max(B * L - start, 0.0) * ((B * L + start) / 2 - x)


def load_force(kind):
    return {"uniform": W * L, "point": W * L, "partial": W * (B - A) * L}[kind]


def oracle(kind, b, path, law=Bilinear, propped=False):
    """Tip displacement and section moments (hogging positive) after each load factor."""
    sections = [law(b) for _ in POINTS]
    arm = [L * (1 - x) for x in POINTS]
    span = [cantilever_moment(kind, x * L) for x in POINTS]
    out = []
    for factor in path:
        def moments(r):
            return [factor * m - r * a for m, a in zip(span, arm)]

        def tip(r):
            return -sum(w * L * a * s.trial(m)[0] for w, a, s, m in zip(WEIGHTS, arm, sections, moments(r)))

        r = 0.0
        if propped:                      # the prop force that leaves no displacement at the prop
            lo, hi = -5 * W * L, 5 * W * L
            for _ in range(90):
                r = 0.5 * (lo + hi)
                if tip(r) < 0.0:
                    lo = r
                else:
                    hi = r
        final = moments(r)
        out.append((tip(r), final))
        for s, m in zip(sections, final):
            s.commit(m)
    return out


# ------------------------------------------------------------------------------------------- model
def member(ndm, b, fibre=False, tip=(), args=(), force=1.0, length=1.0):
    """One member along x; the units of force and length are factors."""
    f, u = force, length
    ops.wipe()
    flat = ndm == 2
    ops.model("basic", "-ndm", ndm, "-ndf", 3 if flat else 6)
    ops.node(1, *([0.0] * ndm))
    ops.node(2, L * u, *([0.0] * (ndm - 1)))
    ops.fix(1, *([1] * (3 if flat else 6)))
    if tip:
        ops.fix(2, *tip)
    ops.geomTransf("Linear", 1, *(() if flat else (0.0, 0.0, 1.0)))
    ops.uniaxialMaterial("Elastic", 2, EA * f * u * u)
    if fibre:
        ops.uniaxialMaterial("Steel01", 1, F_Y * f / u ** 2, E_S * f / u ** 2, b)
        ops.section("Fiber", 1, *(() if flat else ("-GJ", EA * f * u * u)))
        half = WIDTH * u / 2
        ops.patch("rect", 1, FIBERS, 1 if flat else 2, -DEPTH * u / 2, -half, DEPTH * u / 2, half)
    else:
        ops.uniaxialMaterial("Steel01", 1, MY * f * u, EI * f * u * u, b)
        ops.section("Aggregator", 1, 2, "P", 1, "Mz", *(() if flat else (1, "My", 2, "T")))
    ops.beamIntegration("Lobatto", 1, 1, 5)
    ops.element(ELEMENT, 1, 1, 2, 1, 1, *args)


def member_load(kind, ndm, scale=1.0, both=False, force=1.0, length=1.0):
    """The load along local -y, and half of it along local z where `both`."""
    w = W * scale * force / length
    p = W * L * scale * force
    flat = ndm == 2
    half = 0.5 if both else 0.0
    if kind == "uniform":
        values = (-w,) if flat else (-w, half * w)
        return ("-beamUniform", *values)
    if kind == "point":
        return ("-beamPoint", -p, X) if flat else ("-beamPoint", -p, half * p, X)
    if flat:
        return ("-beamUniform", -w, 0.0, A, B, -w, 0.0)
    return ("-beamUniform", -w, half * w, 0.0, A, B, -w, half * w, 0.0)


def static(tol=1.0e-10, algorithm=("Newton",), integrator=("LoadControl", 1.0), constraints=("Plain",)):
    ops.wipeAnalysis()
    ops.constraints(*constraints)
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", tol, 30)
    ops.algorithm(*algorithm)
    ops.integrator(*integrator)
    ops.analysis("Static", "-noWarnings")


def apply_path(kind, ndm, path, **kw):
    ops.timeSeries("Path", 1, "-time", *range(len(path) + 1), "-values", 0.0, *path)
    ops.pattern("Plain", 1, 1)
    if kind in NODAL:
        load = [0.0] * (3 if ndm == 2 else 6)
        if kind == "tip":
            load[1] = -W * L / 2
        else:
            load[-1] = -W * L * L / 2
        ops.load(2, *load)
    else:
        ops.eleLoad("-ele", 1, "-type", *member_load(kind, ndm, **kw))


def section_moments(component=1):
    """Hogging moment at every section: what the sections give, not what equilibrium asks for."""
    return [-ops.eleResponse(1, "section", i + 1, "force")[component] for i in range(len(POINTS))]


def up_and_down(step, top=1.0, bottom=0.0):
    """Load factors: up to `top` in tenths, then down to `bottom` in steps of `step`."""
    n = round((top - bottom) / step)
    return [top * k / 10 for k in range(1, 11)] + [top - step * k for k in range(1, n + 1)]


def close(got, want, scale, tol=1.0e-7):
    return abs(got - want) <= tol * scale


@functools.lru_cache(maxsize=None)
def solved(kind, b, path, fibre=False, propped=False):
    return oracle(kind, b, path, Fibres if fibre else Bilinear, propped)


def run(kind, ndm, b, path, *, fibre=False, propped=False, algorithm=("Newton",), args=()):
    """Runs the path and checks every accepted step. Returns the number of accepted steps."""
    tip = ()
    if propped:
        tip = (0, 1, 0) if ndm == 2 else (0, 1, 0, 0, 0, 0)
    member(ndm, b, fibre, tip, args)
    apply_path(kind, ndm, path)
    static(algorithm=algorithm)
    truth = solved(kind, b, tuple(path), fibre, propped)
    size = max(abs(t) for t, _ in truth)
    peak = max(abs(m) for _, ms in truth for m in ms)
    for k, (tip_wanted, wanted) in enumerate(truth):
        if ops.analyze(1) != 0:
            return k
        got = section_moments()
        where = f"{kind} {ndm}-D hardening {b}, step {k + 1}, factor {path[k]:.3f}"
        assert all(close(g, w, peak) for g, w in zip(got, wanted)), f"{where}: sections {got}, statics {wanted}"
        if not propped:
            assert close(ops.nodeDisp(2, 2), tip_wanted, size), f"{where}: tip {ops.nodeDisp(2, 2)}, exact {tip_wanted}"
    return len(truth)


# ------------------------------------------------------------------------- Part A: the wrong state
COARSE = [(s, b, kind) for s in (0.5, 0.2, 0.1, 0.05) for b in (0.02, 0.05) for kind in LOADS + NODAL]


@pytest.mark.parametrize("ndm", (2, 3))
@pytest.mark.parametrize("fibre", (False, True), ids=("bilinear", "fibre"))
@pytest.mark.parametrize("algorithm", ("Newton", "NewtonLineSearch", "KrylovNewton"))
def test_an_accepted_step_is_right_whatever_its_size(ndm, fibre, algorithm):
    """A coarse step may fail, and then says so. It may not be accepted with other forces than statics."""
    for step, b, kind in COARSE:
        steps = run(kind, ndm, b, up_and_down(step), fibre=fibre, algorithm=(algorithm,))
        # KrylovNewton needs a cut step on some paths up too: test_a_failed_step_can_be_cut
        assert steps >= 10 or algorithm == "KrylovNewton"


@pytest.mark.parametrize("ndm", (2, 3))
@pytest.mark.parametrize("handler", ("Transformation", "Penalty", "Lagrange"))
def test_the_constraint_handler_does_not_matter(ndm, handler):
    for kind in ("uniform", "tip"):
        for step in (0.2, 0.1):
            member(ndm, 0.02)
            path = up_and_down(step)
            apply_path(kind, ndm, path)
            static(tol=1e-7, constraints=(handler, 1e8, 1e8) if handler == "Penalty" else (handler,))
            for k, factor in enumerate(path):
                if ops.analyze(1) != 0:
                    break
                wanted = [factor * cantilever_moment(kind, x * L) for x in POINTS]
                assert all(close(g, w, MY, 1e-5) for g, w in zip(section_moments(), wanted)), (kind, step, k)
            assert k >= 10


@pytest.mark.parametrize("ndm", (2, 3))
@pytest.mark.parametrize("fibre", (False, True), ids=("bilinear", "fibre"))
@pytest.mark.parametrize("algorithm", ("Newton", "NewtonLineSearch", "KrylovNewton"))
def test_a_failed_step_can_be_cut(ndm, fibre, algorithm):
    """After a failed step the model is at the last committed state, and smaller steps get to the right end."""
    failures = 0
    for kind in LOADS + NODAL:
        member(ndm, 0.02, fibre)
        path = up_and_down(0.5)
        apply_path(kind, ndm, path)
        static(algorithm=(algorithm,))
        done, factor = [], 0.0
        for target in path:
            start, part, cut = factor, 0.0, 1
            while part < 1.0:
                before = ops.nodeDisp(2), section_moments()
                ops.integrator("LoadControl", 1.0 / cut)
                if ops.analyze(1) != 0:
                    failures += 1
                    cut *= 4
                    assert cut < 1000, (kind, target, part)
                    assert all(close(a, b, 1.0, 1e-12) for a, b in zip(ops.nodeDisp(2), before[0]))
                    assert all(close(a, b, MY, 1e-9) for a, b in zip(section_moments(), before[1]))
                    continue
                part += 1.0 / cut
                factor = start + (target - start) * part
                done.append(factor)
                wanted = [factor * cantilever_moment(kind, x * L) for x in POINTS]
                assert all(close(g, w, MY) for g, w in zip(section_moments(), wanted)), (kind, done)
        tip, _ = solved(kind, 0.02, tuple(done), fibre)[-1]
        assert close(ops.nodeDisp(2, 2), tip, abs(tip) + 1.0, 1e-6), (kind, ops.nodeDisp(2, 2), tip)
    assert failures > 0 or algorithm != "Newton"


@pytest.mark.parametrize("ndm", (2, 3))
@pytest.mark.parametrize("b", (0.02, 0.05))
@pytest.mark.parametrize("path", ((5.0,), (5.0, -5.0), (8.0, 2.0), (3.0, -3.0, 3.0), (6.0, -2.0, 7.0)))
def test_a_member_whose_nodes_do_not_move_finds_its_state(ndm, b, path):
    """Large changes of the load in one step: the element has no displacement to cut, only its load."""
    clamped(ndm, b)
    apply_path("uniform", ndm, path)
    static()
    for factor, wanted in zip(path, clamped_oracle(b, path)):
        assert ops.analyze(1) == 0
        assert all(close(g, w, MY) for g, w in zip(section_moments(), wanted)), (factor, section_moments(), wanted)


@pytest.mark.parametrize("ndm", (2, 3))
@pytest.mark.parametrize("step", (0.5, 0.1, 0.02))
def test_each_section_balances_an_axial_load(ndm, step):
    """A bar held at one end, n along it, N = n (L - x): the sum over the sections is right sooner than each."""
    flat = ndm == 2
    strength, axial = 10.0, 6.0
    member(ndm, 0.02)
    ops.uniaxialMaterial("Steel01", 6, strength, EA, 0.02)
    ops.section("Aggregator", 6, 6, "P", 1, "Mz", *(() if flat else (1, "My", 2, "T")))
    ops.beamIntegration("Lobatto", 6, 6, 5)
    ops.remove("element", 1)
    ops.element(ELEMENT, 1, 1, 2, 1, 6)
    path = up_and_down(step, bottom=0.0)
    ops.timeSeries("Path", 1, "-time", *range(len(path) + 1), "-values", 0.0, *path)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", 0.0, *(() if flat else (0.0,)), axial)
    static()
    sections = [Bilinear(0.02, EA, strength) for _ in POINTS]
    for k, factor in enumerate(path):
        if ops.analyze(1) != 0:
            break
        wanted = [factor * axial * L * (1 - x) for x in POINTS]
        got = [ops.eleResponse(1, "section", i + 1, "force")[0] for i in range(len(POINTS))]
        assert all(close(g, w, strength) for g, w in zip(got, wanted)), (factor, got, wanted)
        end = sum(w * L * s.commit(n) for w, s, n in zip(WEIGHTS, sections, wanted))
        assert close(ops.nodeDisp(2, 1), end, axial * L / EA)
    assert k >= 10


@pytest.mark.parametrize("ndm", (2, 3))
@pytest.mark.parametrize("fibre", (False, True), ids=("bilinear", "fibre"))
@pytest.mark.parametrize("kind", LOADS)
def test_small_steps_reach_the_end(ndm, fibre, kind):
    for b in (0.02, 0.05):
        path = up_and_down(0.01, bottom=0.8)
        assert run(kind, ndm, b, path, fibre=fibre) == len(path)


@pytest.mark.parametrize("ndm", (2, 3))
@pytest.mark.parametrize("kind", LOADS)
def test_a_redundant_member_at_every_step_size(ndm, kind):
    for b in (0.02, 0.05):
        for step in (0.5, 0.1, 0.02):
            path = up_and_down(step)
            assert run(kind, ndm, b, path, propped=True) == len(path)


# ------------------------------------------------------------------- Part B: remove loadPattern
def clamped_oracle(b, path):
    """Hogging moments at the sections of a member clamped at both ends under a uniform load."""
    sections = [Bilinear(b) for _ in POINTS]
    span = [W * x * L * (L - x * L) / 2 for x in POINTS]
    out = []
    for factor in path:
        lo, hi = -5 * W * L * L, 5 * W * L * L
        for _ in range(90):
            m0 = 0.5 * (lo + hi)
            if sum(w * s.trial(m0 - factor * m)[0] for w, s, m in zip(WEIGHTS, sections, span)) < 0.0:
                lo = m0
            else:
                hi = m0
        out.append([m0 - factor * m for m in span])
        for s, m in zip(sections, out[-1]):
            s.commit(m)
    return out


def clamp_moment():
    ops.reactions()
    return ops.nodeReaction(1)[2 if ops.getNDM()[0] == 2 else 5]


def clamped(ndm, b=0.05):
    """Clamped at both ends, with another node that is free: nothing of the member moves."""
    everything = (1,) * (3 if ndm == 2 else 6)
    member(ndm, b, tip=everything)
    ops.node(9, *([5.0] * ndm))
    ops.fix(9, 0, *everything[1:])
    ops.node(10, *([5.0] * ndm))
    ops.fix(10, *everything)
    ops.uniaxialMaterial("Elastic", 9, 100.0)
    ops.element("zeroLength", 9, 9, 10, "-mat", 9, "-dir", 1)


@pytest.mark.parametrize("ndm", (2, 3))
@pytest.mark.parametrize("kind", LOADS)
@pytest.mark.parametrize("free_node_moves", (False, True))
def test_removed_pattern_leaves_no_force_in_a_member_that_does_not_move(ndm, kind, free_node_moves):
    clamped(ndm)
    apply_path(kind, ndm, [0.5, 0.5, 0.5, 0.5], both=ndm == 3)
    static()
    assert ops.analyze(1) == 0
    assert abs(clamp_moment()) > 0.1
    if ndm == 3:
        assert max(abs(m) for m in section_moments(2)) > 0.05
    ops.remove("loadPattern", 1)
    if free_node_moves:
        ops.timeSeries("Linear", 2)
        ops.pattern("Plain", 2, 2)
        ops.load(9, *([1.0] + [0.0] * (2 if ndm == 2 else 5)))
    assert ops.analyze(1) == 0
    assert abs(clamp_moment()) < 1e-10
    for component in range(2 if ndm == 2 else 4):
        assert max(abs(m) for m in section_moments(component)) < 1e-10
    assert max(abs(f) for f in ops.eleForce(1)) < 1e-10


@pytest.mark.parametrize("ndm", (2, 3))
def test_removed_pattern_after_yielding_leaves_the_residual_moments(ndm):
    clamped(ndm)
    path = [1.0, 2.0, 3.0, 4.0, 5.0]      # the clamps yield at 2.67
    apply_path("uniform", ndm, path)
    static()
    wanted = clamped_oracle(0.05, path + [0.0])
    for k in range(len(path)):
        assert ops.analyze(1) == 0
        assert all(close(g, w, MY) for g, w in zip(section_moments(), wanted[k]))
    assert max(abs(m) for m in wanted[-1]) > 0.1 * MY
    ops.remove("loadPattern", 1)
    assert ops.analyze(1) == 0
    assert all(close(g, w, MY) for g, w in zip(section_moments(), wanted[-1])), (section_moments(), wanted[-1])


@pytest.mark.parametrize("ndm", (2, 3))
def test_the_pattern_that_stays_keeps_its_load(ndm):
    clamped(ndm)
    apply_path("uniform", ndm, [0.5, 0.5, 0.5, 0.5])
    ops.pattern("Plain", 2, 1)
    ops.eleLoad("-ele", 1, "-type", *member_load("uniform", ndm))
    static()
    assert ops.analyze(1) == 0
    both = section_moments()
    ops.remove("loadPattern", 1)
    assert ops.analyze(1) == 0
    assert all(close(g, 0.5 * w, MY, 1e-10) for g, w in zip(section_moments(), both))
    assert max(abs(m) for m in both) > 0.5
    ops.remove("loadPattern", 2)
    assert ops.analyze(1) == 0
    assert max(abs(m) for m in section_moments()) < 1e-10


@pytest.mark.parametrize("ndm", (2, 3))
def test_removed_pattern_after_a_restore_and_after_a_reset(ndm, tmp_path):
    clamped(ndm)
    apply_path("uniform", ndm, [0.5, 0.5, 0.5, 0.5])
    static()
    assert ops.analyze(1) == 0
    loaded = section_moments()
    assert max(abs(m) for m in loaded) > 0.5
    ops.database("File", str(tmp_path / "state"))
    assert ops.save(1) in (0, None)
    assert ops.analyze(1) == 0
    ops.restore(1)
    static()
    assert ops.analyze(1) == 0
    assert all(close(g, w, MY, 1e-10) for g, w in zip(section_moments(), loaded))
    ops.remove("loadPattern", 1)
    assert ops.analyze(1) == 0
    assert max(abs(m) for m in section_moments()) < 1e-10
    ops.reset()
    assert ops.analyze(1) == 0
    assert max(abs(m) for m in section_moments()) < 1e-10


@pytest.mark.parametrize("ndm", (2, 3))
def test_a_reset_with_a_load_that_is_constant(ndm):
    """The first state after the reset is already one with the whole load."""
    clamped(ndm)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, "-type", *member_load("uniform", ndm))
    static()
    assert ops.analyze(1) == 0
    first = section_moments()
    assert all(close(g, w, MY) for g, w in zip(first, clamped_oracle(0.05, [1.0])[0]))
    ops.reset()
    assert ops.analyze(1) == 0
    assert all(close(g, w, MY) for g, w in zip(section_moments(), first)), (section_moments(), first)


# --------------------------------------------------------------------- what must stay as it was
def concrete_column(ndm, force=1.0, length=1.0, load=-800.0, args=()):
    """Reinforced concrete cantilever, 3 m, kN and m times the unit factors."""
    f, u = force, length
    s = f / u ** 2
    flat = ndm == 2
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", 3 if flat else 6)
    ops.node(1, *([0.0] * ndm))
    ops.node(2, *([0.0] * (ndm - 1)), 3.0 * u)
    ops.fix(1, *([1] * (3 if flat else 6)))
    ops.uniaxialMaterial("Concrete02", 1, -35e3 * s, -0.0035, -25e3 * s, -0.02, 0.1, 2.5e3 * s, 2e6 * s)
    ops.uniaxialMaterial("Steel02", 3, 420e3 * s, 200e6 * s, 0.01, 18.0, 0.925, 0.15)
    ops.section("Fiber", 1, *(() if flat else ("-GJ", 1e5 * f * u * u)))
    ops.patch("rect", 1, 16, 1 if flat else 6, *(x * u for x in (-0.25, -0.25, 0.25, 0.25)))
    for y in (-0.21, 0.21):
        ops.layer("straight", 3, 4, 5e-4 * u * u, *(x * u for x in (y, -0.21, y, 0.21)))
    ops.geomTransf("PDelta", 1, *(() if flat else (1.0, 0.0, 0.0)))
    ops.beamIntegration("Lobatto", 1, 1, 5)
    ops.element(ELEMENT, 1, 1, 2, 1, 1, *args)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    zeros = [0.0] * (3 if flat else 6)
    zeros[ndm - 1] = load * f
    ops.load(2, *zeros)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1e-9 * u, 25)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static", "-noWarnings")
    assert ops.analyze(10) == 0
    ops.loadConst("-time", 0.0)
    ops.pattern("Plain", 2, 1)
    ops.load(2, *([f] + [0.0] * (len(zeros) - 1)))


def cycles(unit_length=1.0, amplitudes=(0.01, 0.02, 0.03), step=0.001):
    """Cyclic displacement of the top. Returns (base shears, Newton iterations)."""
    shears, iterations, position = [], 0, 0.0
    for a in amplitudes:
        for target in (a, -a, 0.0):
            n = round(abs(target - position) / step)
            ops.integrator("DisplacementControl", 2, 1, (target - position) / n * 3.0 * unit_length)
            for _ in range(n):
                assert ops.analyze(1) == 0, (target, len(shears))
                iterations += ops.testIter()
                ops.reactions()
                shears.append(ops.nodeReaction(1, 1))
            position = target
    return shears, iterations


@pytest.mark.parametrize("ndm", (2, 3))
def test_concrete_cycles_do_not_depend_on_the_units(ndm):
    """The balance of the sections is an energy, so N and mm ask for no more than kN and m."""
    concrete_column(ndm)
    shears, iterations = cycles()
    concrete_column(ndm, force=1e3, length=1e3)
    shears_mm, iterations_mm = cycles(unit_length=1e3)
    peak = max(abs(v) for v in shears)
    assert all(close(a / 1e3, b, peak, 1e-6) for a, b in zip(shears_mm, shears))
    assert len(shears) == len(shears_mm) == 240
    assert iterations <= 3 * len(shears) and iterations_mm <= 3 * len(shears)


@pytest.mark.parametrize("ndm", (2, 3))
def test_a_crushing_column_still_gets_through(ndm):
    """High axial load: the concrete softens and the flexibility of a section can turn negative."""
    concrete_column(ndm, load=-1600.0)
    shears, _ = cycles(amplitudes=(0.02, 0.03), step=0.0005)
    assert len(shears) == 400
    assert abs(shears[-61]) < 0.95 * max(abs(v) for v in shears)      # at the last peak of displacement


@pytest.mark.parametrize("ndm", (2, 3))
def test_newton_stays_quadratic_under_a_member_load(ndm):
    """Smooth section law (Steel02 on its curved part), load on the member, all in one step."""
    member(ndm, 0.05)
    ops.uniaxialMaterial("Steel02", 5, 1.5 * MY, EI, 0.05, 2.0, 0.925, 0.15)
    ops.section("Aggregator", 5, 2, "P", 5, "Mz", *(() if ndm == 2 else (5, "My", 2, "T")))
    ops.beamIntegration("Lobatto", 5, 5, 5)
    ops.remove("element", 1)
    ops.element(ELEMENT, 1, 1, 2, 1, 5)
    apply_path("uniform", ndm, [0.8])
    static(tol=1e-11)
    assert ops.analyze(1) == 0
    norms = [n for n in ops.testNorms() if n > 0.0][: ops.testIter()]
    assert ops.testIter() <= 8, norms
    assert all(close(g, 0.8 * cantilever_moment("uniform", x * L), MY, 1e-9) for g, x in zip(section_moments(), POINTS))


# ----------------------------------------------------------------------------------- classic Tcl
def test_classic_tcl(tmp_path):
    exe = tcl_exe()
    if exe is None:
        pytest.skip("the classic Tcl program is not built")
    deck = Path(__file__).resolve().parent / "tcl" / "wp1697_member_load_state.tcl"
    done = subprocess.run([exe, str(deck)], cwd=tmp_path, capture_output=True, text=True, timeout=60, errors="replace")
    text = done.stdout + done.stderr
    assert "WP1697_MEMBER_LOAD_STATE: PASS" in text, text[-3000:]
