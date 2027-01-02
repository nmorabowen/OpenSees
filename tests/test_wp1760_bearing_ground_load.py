"""The ground load on the mass of an element, `UniformExcitation` (#1760, #1761).

Five bearings kept this load in a vector that all elements of the class shared, so each one got the sum of all of them: with
three equal bearings in a model, each one moved as if the ground shook three times as hard. `YamamotoBiaxialHDR` also put the
mass and the load of its second node on the rotations of the first one. `N4BiaxialTruss` took half of the mass that is in its
mass matrix. All with return code 0. Here:

  * the first of three equal and independent oscillators moves as the one that is alone in its model;
  * a bearing without mass takes nothing from a neighbour with mass;
  * the mass in the element gives the same motion as the same mass on its nodes, with either end free.

Measured wall time: about 1 s.
"""
import math

import pytest
from _testbed import ops

pytestmark = [pytest.mark.zone_a]

# command, arguments after the two nodes, mass, direction of the motion (1 = across the axis, 3 = along it)
BEARINGS = {
    "multipleShearSpring": ((8, "-mat", 1), 2.0, 1),
    "multipleNormalSpring": ((4, "-mat", 1, "-shape", "round", "-size", 1.0), 2.0, 3),
    "KikuchiBearing": (("-shape", "square", "-size", 1.0, 0.2, "-totalHeight", 1.0, "-nMSS", 8, "-matMSS", 1,
                        "-nMNS", 4, "-matMNS", 2), 2.0, 1),
    "YamamotoBiaxialHDR": ((1, 0.5, 0.0, 0.1), 2.0e4, 1),
    "FPBearingPTV": (None, 2.0, 1),
}
PRESSED = 50.0   # axial force of FPBearingPTV, without it there is no friction
STEPS = 120


def _bearing(kind, tag, bottom, top, mass):
    args = BEARINGS[kind][0]
    if kind == "FPBearingPTV":
        ops.element(kind, tag, bottom, top, 0.05, 0, 50.0, 0, 4.4e-6, 18.0, 0, 50.0, 2.0, 0.1, 500.0, 2, 3, 3, 3,
                    0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0, mass, 50, 1e-10, 1)
        return
    place = ("-orient", 0.0, 0.0, 1.0, 1.0, 0.0, 0.0)
    ops.element(kind, tag, bottom, top, *args, *place, *(("-mass", mass) if mass else ()))


def _shake(direction, free, accel, axial=()):
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1e-13, 60, 0)
    ops.algorithm("Newton")
    if axial:
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        for node in axial:
            ops.load(node, 0.0, 0.0, -PRESSED, 0.0, 0.0, 0.0)
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        assert ops.analyze(1) == 0
        ops.loadConst("-time", 0.0)
        ops.wipeAnalysis()
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.test("NormDispIncr", 1e-13, 60, 0)
        ops.algorithm("Newton")
    ops.timeSeries("Trig", 2, 0.0, 100.0, 0.5, "-factor", accel)
    ops.pattern("UniformExcitation", 2, direction, "-accel", 2)
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    history = []
    for _ in range(STEPS):
        assert ops.analyze(1, 0.01) == 0
        history.append([ops.nodeDisp(node, direction) for node in free])
    return history


def _bearings(kind, masses, on_nodes=False, free_end="top"):
    """One oscillator for each entry of `masses`, far from each other, with a small mass on every free node."""
    _, _, direction = BEARINGS[kind]
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.uniaxialMaterial("Elastic", 1, 100.0)
    ops.uniaxialMaterial("Elastic", 2, 1.0e5)
    ops.uniaxialMaterial("Elastic", 3, 1.0e4)
    pressed = kind == "FPBearingPTV"
    small = 1e-3 * BEARINGS[kind][1]
    free = []
    for k, mass in enumerate(masses):
        ends = {"bottom": 2 * k + 1, "top": 2 * k + 2}
        ops.node(ends["bottom"], 10.0 * k, 0.0, 0.0)
        ops.node(ends["top"], 10.0 * k, 0.0, 1.0)
        for name, node in ends.items():
            loose = [direction] + ([3] if pressed else []) if name == free_end else []
            ops.fix(node, *[0 if dof in loose else 1 for dof in range(1, 7)])
            of_element = 0.5 * mass if on_nodes else 0.0
            ops.mass(node, *[small + of_element] * 3, 0.0, 0.0, 0.0)
        _bearing(kind, k + 1, ends["bottom"], ends["top"], 0.0 if on_nodes else mass)
        free.append(ends[free_end])
    accel = 0.5 if not pressed else 5.0
    return _shake(direction, free, accel, free if pressed else ())


def _first(history):
    return [row[0] for row in history]


def _same(one, other):
    size = max(abs(u) for u in other)
    assert size > 1e-7, "the model does not move, so the comparison says nothing"
    assert one == pytest.approx(other, rel=0.0, abs=1e-8 * size)


# The load that presses FPBearingPTV acts on the top, so its lower end stays fixed
CASES = [(kind, end) for kind in BEARINGS for end in ("top", "bottom") if (kind, end) != ("FPBearingPTV", "bottom")]


@pytest.mark.parametrize("kind, free_end", CASES)
def test_three_bearings_move_as_one_alone(kind, free_end):
    mass = BEARINGS[kind][1]
    _same(_first(_bearings(kind, [mass] * 3, False, free_end)), _first(_bearings(kind, [mass], False, free_end)))
    ops.wipe()


# KikuchiBearing is left out: two that move differently still share their stiffness (#1760, part B)
@pytest.mark.parametrize("kind, free_end", [case for case in CASES if case[0] != "KikuchiBearing"])
def test_a_bearing_without_mass_takes_nothing_from_its_neighbour(kind, free_end):
    mass = BEARINGS[kind][1]
    _same(_first(_bearings(kind, [0.0, mass], False, free_end)), _first(_bearings(kind, [0.0], False, free_end)))
    ops.wipe()


@pytest.mark.parametrize("kind, free_end", CASES)
def test_mass_in_the_bearing_or_on_its_nodes(kind, free_end):
    mass = BEARINGS[kind][1]
    _same(_first(_bearings(kind, [mass], False, free_end)), _first(_bearings(kind, [mass], True, free_end)))
    ops.wipe()


def _crossed_truss(on_nodes, free):
    """Two crossed diagonals in a unit square; `free` are the two nodes that can move along x."""
    rho = 2.0
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.uniaxialMaterial("Elastic", 1, 1000.0)
    for node, (x, y) in enumerate([(0, 0), (1, 1), (1, 0), (0, 1)], 1):
        ops.node(node, float(x), float(y))
        ops.fix(node, 0 if node in free else 1, 1)
        if on_nodes:
            ops.mass(node, *[0.5 * rho * math.sqrt(2.0)] * 2)
    ops.element("N4BiaxialTruss", 1, 1, 2, 3, 4, 1.0, 1, *(() if on_nodes else ("-rho", rho)))
    return _shake(1, free, 0.5)


@pytest.mark.parametrize("free", [(2, 4), (1, 3)], ids=["second nodes", "first nodes"])
def test_mass_in_the_crossed_truss_or_on_its_nodes(free):
    in_element, on_nodes = _crossed_truss(False, free), _crossed_truss(True, free)
    for k in (0, 1):
        _same([row[k] for row in in_element], [row[k] for row in on_nodes])
    ops.wipe()
