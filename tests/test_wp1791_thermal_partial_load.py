"""forceBeamColumnThermal and dispBeamColumnThermal carry a partial or trapezoidal uniform load in 2-D (#1791).

They dropped it: eleLoad and analyze returned as if all were well, and the member carried nothing. They dropped
-beamUniformMoment in the same way.

Oracles: statics for the load on a cantilever, and the force method with the fibre sections of the tests of #1754 for
a propped and a clamped member. The force-based element is integrated at its 5 sections, the other one exactly (its
ends are exact where the member is elastic). A force method with shear checks the force-based element with a section
that has a shear stiffness. Without heat and with the same section the elements must give the numbers of
forceBeamColumn and dispBeamColumn to the last bit.
"""
import subprocess
from pathlib import Path

import numpy as np
import pytest

import test_wp1674_ddm_element_loads as ddm
import test_wp1697_member_load_state as state
import test_wp1754_thermal_section_balance as fire
from _tcl_exe import tcl_exe
from _testbed import ops
from test_wp1754_thermal_section_balance import AREA, E, FORCE, H, L, MOMENT, POINTS, WEIGHTS, Bilinear, Elastic, SoftSteel

pytestmark = [pytest.mark.zone_a]

FORCE_BASED, DISP_BASED = "forceBeamColumnThermal", "dispBeamColumnThermal"
ELEMENTS = pytest.mark.parametrize("element", (FORCE_BASED, DISP_BASED))
SUPPORTS = pytest.mark.parametrize("support", ("cantilever", "propped", "clamped"))
FREE = {"cantilever": (0, 0, 0), "propped": (0, 1, 0), "clamped": (1, 1, 1)}   # the end at x = L

# wy, wx at the start, start and end over L, wy, wx at the end: the order of eleLoad
MIDDLE = (-60.0, 0.0, 0.25, 0.75, -60.0, 0.0)
TRAPEZOID = (-20.0, 50.0, 0.0, 1.0, -70.0, -30.0)
PART = (-90.0, 200.0, 0.3, 0.85, 10.0, 80.0)
END = (40.0, -60.0, 0.6, 1.0, -30.0, 0.0)
LOADS = {"middle": (MIDDLE,), "trapezoid": (TRAPEZOID,), "part": (PART,), "several": (MIDDLE, PART, END)}


# ------------------------------------------------------------------------------------------ oracle
def piece(load, x):
    """N and M at x from the load beyond x, the member being held at x = 0."""
    wy, wx, a, b, wy2, wx2 = load
    a, b = a * L, b * L
    lo = max(a, x)
    if lo >= b:
        return np.zeros(2)
    s, w = np.polynomial.legendre.leggauss(3)
    s, w = (lo + b) / 2 + (b - lo) / 2 * s, (b - lo) / 2 * w
    r = (s - a) / (b - a)
    return np.array([w @ (wx + r * (wx2 - wx)), w @ ((wy + r * (wy2 - wy)) * (s - x))])


class Member:
    """Held at x = 0; the forces at the other end are redundant where it does not move."""

    def __init__(self, law, support, loads, exact=False):
        self.loads, self.support = loads, support
        self.points, self.weights = POINTS, WEIGHTS
        if exact:                                                    # 4 points between the ends of the loads
            cuts = sorted({0.0, 1.0, *(v for load in loads for v in load[2:4])})
            g, w = np.polynomial.legendre.leggauss(4)
            self.points = [x for p, q in zip(cuts, cuts[1:]) for x in (p + q) / 2 + (q - p) / 2 * g]
            self.weights = [v for p, q in zip(cuts, cuts[1:]) for v in (q - p) / 2 * w]
        self.sections = [fire.Section(law) for _ in self.points]
        self.held = [i for i, h in enumerate(FREE[support]) if h]
        self.q = np.zeros(len(self.held))

    def step(self, f, t):
        """N and M of the sections and of the two ends, and what the end does: u, w, rotation times H."""
        def carried(x, q):
            unit = np.array([[1.0, 0.0, 0.0], [0.0, L * (1 - x) / H, 1.0]])[:, self.held]
            return f * sum(piece(load, x * L) for load in self.loads) / [1.0, H] + unit @ q, unit

        def end(q):
            u, k = np.zeros(3), np.zeros((3, 3))
            for s, x, w in zip(self.sections, self.points, self.weights):
                p, _ = carried(x, q)
                d, c = s.deformation(p, t)
                arm = np.array([[1.0, 0.0, 0.0], [0.0, L * (1 - x) / H, 1.0]])
                u += w * L * arm.T @ d
                k += w * L * arm.T @ c @ arm
            return u, k

        if self.held:
            pick = np.ix_(self.held, self.held)
            self.q = fire.newton(lambda q: (lambda u, k: (u[self.held], k[pick]))(*end(q)), self.q, 1e-13, "redundants")
        u, _ = end(self.q)
        out = [carried(x, self.q)[0] for x in self.points]
        for s, p in zip(self.sections, out):
            s.commit(s.deformation(p, t)[0], t)
        size = np.array([1.0, H])
        return [p * size for p in out], [carried(x, self.q)[0] * size for x in (0.0, 1.0)], u


# ------------------------------------------------------------------------------------------- model
def put(loads, element=1):
    for load in loads:
        ops.eleLoad("-ele", element, "-type", "-beamUniform", *load)


def series(tag, path):
    ops.timeSeries("Path", tag, "-time", *range(len(path) + 1), "-values", 0.0, *path)
    ops.pattern("Plain", tag, tag)


def build(element, law, support, loads, path, heats=None, hot=0.0, cold=0.0):
    """One step a unit of time; pattern 1 the loads, pattern 2 the fire."""
    fire.member(2, law, element=element)
    if any(FREE[support]):
        ops.fix(2, *FREE[support])
    series(1, path)
    put(loads)
    if heats and any(heats):
        series(2, heats)
        ops.eleLoad("-ele", 1, "-type", "-beamThermal", hot, -fire.EDGE, cold, fire.EDGE)
    fire.static()


def check(element, truth, f, warm, hot, cold, where, tol=1e-6):
    wanted, ends, u = truth.step(f, fire.temperatures(warm * hot, warm * cold))
    size = np.array([FORCE, MOMENT]) * 1e-2
    if element == FORCE_BASED:
        for i, (g, w) in enumerate(zip(fire.sections(), wanted)):
            assert np.all(np.abs(g - w) <= tol * size), f"{where}: section {i + 1} carries {g}, should carry {w}"
    for g, w in zip(fire.end_forces(), ends):
        assert np.all(np.abs(g - w) <= tol * size), f"{where}: the element gives {g}, should give {w}"
    got = fire.end_displacement(2) * [1.0, 1.0, H]
    assert np.all(np.abs(got - u) <= tol * 1e-2 * L), f"{where}: the end moves by {got}, should move by {u}"
    ops.reactions()
    total = [sum(ops.nodeReaction(n, d) for n in (1, 2)) for d in (1, 2)]
    weight = [-f * sum((b - a) * L * (p + q) / 2 for p, q, a, b in rows) for rows in
              ([(w[1], w[5], w[2], w[3]) for w in truth.loads], [(w[0], w[4], w[2], w[3]) for w in truth.loads])]
    assert np.allclose(total, weight, rtol=0.0, atol=tol * size[0]), f"{where}: reactions {total}, load {weight}"


# ------------------------------------------------------------------------------- statics, with fire
# (load factor, heat factor) after each step
HISTORIES = {"load": ((1, 0), (2, 0)),
             "load, then fire": ((1, 0), (1, 0.5), (1, 1), (1, 0)),
             "fire, then load": ((0, 1), (0.5, 1), (1, 1), (0, 1)),
             "reversed": ((1, 0.3), (-1, 0.3), (-1, 1), (1, 0.6), (0, 0))}


@ELEMENTS
@SUPPORTS
@pytest.mark.parametrize("loads", LOADS)
@pytest.mark.parametrize("history", HISTORIES)
@pytest.mark.parametrize("law", (Elastic, SoftSteel), ids=("elastic", "soft"))
def test_the_load_is_carried(element, support, loads, history, law):
    steps, loads = HISTORIES[history], LOADS[loads]
    hot, cold = (400.0, 400.0) if law is SoftSteel else (300.0, 120.0)
    build(element, law, support, loads, [f for f, _ in steps], [h for _, h in steps], hot, cold)
    truth = Member(law, support, loads, exact=element == DISP_BASED)
    for k, (f, warm) in enumerate(steps):
        where = f"{history}, step {k + 1}"
        assert ops.analyze(1) == 0, where
        check(element, truth, f, warm, hot, cold, where)


@ELEMENTS
@SUPPORTS
def test_removed_patterns(element, support):
    """The load goes with its pattern, the heat stays; then the load of another pattern comes."""
    hot, cold = 300.0, 120.0
    build(element, Elastic, support, LOADS["several"], [1.0] * 9, [1.0] * 9, hot, cold)
    truth = {loads: Member(Elastic, support, loads, exact=element == DISP_BASED) for loads in (LOADS["several"], (PART,))}
    assert ops.analyze(1) == 0
    check(element, truth[LOADS["several"]], 1.0, 1.0, hot, cold, "both")
    ops.remove("loadPattern", 1)
    for _ in range(2):
        assert ops.analyze(1) == 0
        check(element, truth[LOADS["several"]], 0.0, 1.0, hot, cold, "heat alone")
    series(3, [1.0] * 9)
    put((PART,))
    assert ops.analyze(1) == 0
    check(element, truth[(PART,)], 1.0, 1.0, hot, cold, "another load")


@SUPPORTS
@pytest.mark.parametrize("cut", (1, 4, 20))
def test_yielding_at_every_step_size(support, cut):
    """Load past yielding, fire, then back to no load: a step is right or it fails, and small ones pass."""
    size = {"cantilever": 1.4, "propped": 3.0, "clamped": 3.2}[support]
    loads = ((-110.0 * size, 300.0, 0.25, 0.8, -40.0 * size, 100.0),)
    corners = ((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (-0.4, 1.0), (0.0, 0.4))
    steps = [tuple(p + (q - p) * k / cut for p, q in zip(u, v)) for u, v in zip(corners, corners[1:])
             for k in range(1, cut + 1)]
    build(FORCE_BASED, Bilinear, support, loads, [f for f, _ in steps], [h for _, h in steps], 99.0, 40.0)
    truth = Member(Bilinear, support, loads)
    done = 0
    for k, (f, warm) in enumerate(steps):
        if ops.analyze(1) != 0:
            break
        check(FORCE_BASED, truth, f, warm, 99.0, 40.0, f"step {k + 1} of {len(steps)}", 1e-4)
        done += 1
    assert cut == 1 or done == len(steps), f"stopped after {done} of {len(steps)}"
    if done == len(steps):
        assert max(np.max(np.abs(s.law.p)) for s in truth.sections) > 1e-5, "nothing has yielded"


# ---------------------------------------------------------------- a section with a shear stiffness
SHEAR = {"middle": ((MIDDLE,), 0.0), "part": ((PART,), 0.0), "several": ((MIDDLE, PART, END), 0.0),
         "moment": ((), 50.0), "part and moment": ((PART,), 50.0)}        # partial loads, moment per length
G, SHAPE = 1.2e6, 5.0 / 6.0                                               # soft: shear bends the answer by a lot


def with_shear(support, loads, m):
    """Elastic force method: N, M and upward force beyond each section, the far end's forces and displacements."""
    soft = np.array([1 / (E * AREA), 1 / (E * fire.INERTIA), 1 / (G * SHAPE * AREA)])
    held = [i for i, h in enumerate(FREE[support]) if h]
    arms, carried = [], []
    for x in (p * L for p in POINTS):
        arms.append(np.array([[1.0, 0.0, 0.0], [0.0, L - x, 1.0], [0.0, 1.0, 0.0]]))    # of N, Fy, M at the far end
        up = 0.0
        for wy, _, a, b, wy2, _ in loads:
            lo = max(a * L, x)
            if lo < b * L:
                at = wy + (wy2 - wy) * (lo / L - a) / (b - a)
                up += (at + wy2) / 2 * (b * L - lo)
        n, moment = sum((piece(load, x) for load in loads), np.zeros(2))
        carried.append(np.array([n, moment + m * (L - x), up]))           # m along the axis pushes nothing upwards
    u = sum(w * L * a.T @ (soft * p) for w, a, p in zip(WEIGHTS, arms, carried))
    k = sum(w * L * a.T @ np.diag(soft) @ a for w, a in zip(WEIGHTS, arms))
    q = np.zeros(3)
    if held:
        q[held] = np.linalg.solve(k[np.ix_(held, held)], -u[held])
    return [p + a @ q for a, p in zip(arms, carried)], q, u + k @ q


@SUPPORTS
@pytest.mark.parametrize("load", SHEAR)
def test_the_shear_of_the_load_deforms_the_member(support, load):
    """The section shear of the two loads, which no section without a shear stiffness reads."""
    loads, m = SHEAR[load]
    fire.space(2)
    if any(FREE[support]):
        ops.fix(2, *FREE[support])
    ops.section("Elastic", 1, E, AREA, fire.INERTIA, G, SHAPE)
    ops.beamIntegration("Lobatto", 1, 1, 5)
    ops.element(FORCE_BASED, 1, 1, 2, 1, 1)
    path = (1.0, -0.6)
    series(1, path)
    put(loads)
    if m:
        ops.eleLoad("-ele", 1, "-type", "-beamUniformMoment", m)
    fire.static(tol=1e-9)
    wanted, far, moved = with_shear(support, loads, m)
    size = max(np.max(np.abs(w)) for w in wanted)
    for f in path:
        assert ops.analyze(1) == 0
        ops.reactions()
        for i, (n, moment, up) in enumerate(wanted):                      # the section shear is dM/dx: minus the force beyond
            got = ops.eleResponse(1, "section", i + 1, "force")
            assert got == pytest.approx([f * n, f * moment, -f * up], abs=1e-9 * size), f"section {i + 1}"
        held = [v if h else 0.0 for v, h in zip(far, FREE[support])]
        assert [ops.nodeReaction(2, d) for d in (1, 2, 3)] == pytest.approx([f * v for v in held], abs=1e-9 * size)
        assert fire.end_displacement(2) == pytest.approx(f * moved, abs=1e-9 * np.max(np.abs(moved)) + 1e-15)


# --------------------------------------------- without heat and with the same section: the unheated element
@pytest.fixture
def thermal_deck(monkeypatch):
    monkeypatch.setattr(state, "ELEMENT", FORCE_BASED)


@pytest.mark.parametrize("fibre", (False, True), ids=("bilinear", "fibre"))
def test_a_partial_load_in_subdivided_steps(fibre, thermal_deck):
    """The decks of #1697, in which a coarse step was accepted with the wrong section forces."""
    for step, b in ((s, b) for s in (0.5, 0.2, 0.1, 0.05) for b in (0.02, 0.05)):
        state.run("partial", 2, b, state.up_and_down(step), fibre=fibre)
    state.test_small_steps_reach_the_end(2, fibre, "partial")


def test_the_other_partial_load_decks_of_1697(thermal_deck):
    state.test_a_redundant_member_at_every_step_size(2, "partial")
    for moves in (False, True):
        state.test_removed_pattern_leaves_no_force_in_a_member_that_does_not_move(2, "partial", moves)


def readings(element, support, load, path, hardening):
    fire.hinge_member(2, hardening, element, FREE[support])
    series(1, path)
    for row in load:
        ops.eleLoad("-ele", 1, "-type", *row)
    fire.static(tol=1e-9)
    out = []
    for _ in path:
        if ops.analyze(1) != 0:
            break
        out.append((ops.testIter(), *ops.nodeDisp(2), *ops.eleForce(1),
                    *(v for i in range(5) for v in ops.eleResponse(1, "section", i + 1, "force"))))
    return out


def scaled(load, k):
    """`load` with k times its intensities; the positions stay."""
    return ("-beamUniform", *(v if i in (2, 3) else k * v for i, v in enumerate(load)))


ROWS = {**{name: [scaled(load, 0.15) for load in loads] for name, loads in LOADS.items()},
        "uniform": [("-beamUniform", -6.0, 20.0)],
        "point": [("-beamPoint", -12.0, 0.4, 30.0)],
        "moment": [("-beamUniformMoment", 1.5)],
        "mixed": [("-beamPoint", -5.0, 0.4, 30.0), scaled(PART, 0.1), ("-beamUniform", -1.0, 20.0), ("-beamUniformMoment", 0.3)]}


@ELEMENTS
@SUPPORTS
@pytest.mark.parametrize("load", ROWS)
def test_without_heat_it_is_the_other_element(element, support, load):
    """Every step that one of them accepts the other accepts, with the same numbers to the last bit."""
    k = 0.25 if support == "cantilever" and load != "moment" else 1.0       # its clamp yields much earlier
    fine, coarse = [k * n / 10 for n in (*range(1, 16), *range(14, -16, -1))], [k, 1.5 * k, 0.3 * k, -k]
    for path in (fine, coarse):
        for hardening in (0.02, 0.1):
            got = readings(element, support, ROWS[load], path, hardening)
            assert got == readings(element.replace("Thermal", ""), support, ROWS[load], path, hardening)
            # the first step back after yielding is too large for some of these, in both elements alike
            assert len(got) >= 15 or path is coarse
            assert got and max(abs(v) for v in got[0][4:10]) > 0.05


@ELEMENTS
def test_a_uniform_moment_follows_statics(element):
    """m per length on a cantilever: the clamp takes m L and no force, and the end turns by m L^2 / (2 EI)."""
    m = 0.5
    got = readings(element, "cantilever", [("-beamUniformMoment", m)], [1.0], 0.1)[0]
    assert got[4:7] == pytest.approx((0.0, 0.0, -m * L), abs=1e-9)
    assert got[3] == pytest.approx(m * L ** 2 / (2 * fire.EI), rel=1e-9)


# ------------------------------------------------------------------------------------- sensitivity
@pytest.mark.parametrize("parameter", ("wya", "wyb", "wxa", "wxb", "aOverL", "bOverL"))
@pytest.mark.parametrize("transf", ("Linear", "Corotational"))
def test_sensitivity_to_a_parameter_of_the_load(parameter, transf, capfd):
    """DDM against central differences, in an inclined cantilever at load factor 1.6."""
    start = {"wya": -10.0, "wyb": -4.0, "wxa": 3.0, "wxb": 7.0, "aOverL": 0.23, "bOverL": 0.71}[parameter]

    def run(values, sensitivity):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 2.4, 1.8)
        ops.fix(1, 1, 1, 1)
        ddm._fibre_section(2, True)
        ops.beamIntegration("Lobatto", 1, 1, 5)
        ops.geomTransf(transf, 1)
        ops.element(FORCE_BASED, 1, 1, 2, 1, 1, "-iter", 50, 1e-18)
        ddm._pattern()
        ops.eleLoad("-ele", 1, "-type", *ddm.PARTIAL_2D)
        ddm._load_parameter(1, parameter)
        ops.updateParameter(1, values[0])
        ddm._analysis(1.6, tol=1e-9, ddm=sensitivity)
        assert ops.analyze(1) == 0
        return [[ops.sensNodeDisp(2, dof, 1) for dof in (1, 2, 3)]] if sensitivity else ops.nodeDisp(2)[:3]

    ddm._check_by_differences(run, [start], [1e-4 if "Over" in parameter else 1e-2], rel=1e-5)
    assert ddm._warnings(capfd) == []


# ----------------------------------------------------------------------------------- classic Tcl
def test_classic_tcl(tmp_path):
    exe = tcl_exe()
    if exe is None:
        pytest.skip("the classic Tcl program is not built")
    deck = Path(__file__).resolve().parent / "tcl" / "wp1791_thermal_partial_load.tcl"
    done = subprocess.run([exe, str(deck)], cwd=tmp_path, capture_output=True, text=True, timeout=60, errors="replace")
    text = done.stdout + done.stderr
    assert "WP1791_THERMAL_PARTIAL_LOAD: PASS" in text, text[-3000:]
