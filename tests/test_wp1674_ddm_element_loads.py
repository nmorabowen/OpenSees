"""DDM sensitivity to the parameters of beam element loads (#1674).

`sensNodeDisp` was 0, without a message, for the parameters of an element load on elasticBeamColumn and
dispBeamColumn, and for a partial load on forceBeamColumn. The force-based beams also left the load factor out, and
the 3-D ones gave a wrong gradient to every parameter when the member carried a uniform load in local z. Elastic
sections and plastic-hinge integrations added a random term, because nothing set their parameterID.

Oracles: beam theory for cantilevers, where the sensitivity is an integral over the load, and central differences of the
whole analysis for the rest.
"""
import ctypes
import os
import subprocess

import numpy as np
import pytest

import test_eleload_refuse_dropped_partial as E
from _testbed import ops

pytestmark = [pytest.mark.zone_a]

L = 3.0
YOUNG, AREA, IZ, IY, SHEAR, TORSION = 2.5e7, 0.09, 6.75e-4, 3.0e-4, 1.0e7, 1.0e-3
WARNING = "WARNING sensitivity"

ELASTIC = "elasticBeamColumn"
BEAMS = [ELASTIC, "dispBeamColumn", "forceBeamColumn", "LadrunoForceBeamColumn"]
FORCE = ("forceBeamColumn", "LadrunoForceBeamColumn")


# --------------------------------------------------------------------------
# models
# --------------------------------------------------------------------------
def _start(ndm):
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", 3 * (ndm - 1))


def _beam(ndm, tag, i, j, name, transf="Linear", options=()):
    ops.geomTransf(transf, tag, *((0.0, 0.0, 1.0) if ndm == 3 else ()))
    if name == ELASTIC:
        props = (AREA, YOUNG, SHEAR, TORSION, IY, IZ) if ndm == 3 else (AREA, YOUNG, IZ)
        ops.element(name, tag, i, j, *props, tag, *options)
        return
    props = (YOUNG, AREA, IZ, IY, SHEAR, TORSION) if ndm == 3 else (YOUNG, AREA, IZ)
    ops.section("Elastic", tag, *props)
    ops.beamIntegration("Lobatto", tag, tag, 5)
    ops.element(name, tag, i, j, tag, tag, *options)


def _cantilever(ndm, name, end=None, **kwargs):
    _start(ndm)
    ops.node(1, *([0.0] * ndm))
    ops.node(2, *(end or [L] + [0.0] * (ndm - 1)))
    ops.fix(1, *([1] * 3 * (ndm - 1)))
    _beam(ndm, 1, 1, 2, name, **kwargs)


def _pattern(series=("Linear",)):
    ops.timeSeries(series[0], 1, *series[1:])
    ops.pattern("Plain", 1, 1)


def _analysis(factor=1.0, steps=1, integrator=None, kind="Static", tol=1e-10, ddm=True):
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", tol, 50, 0)
    ops.algorithm("Newton")
    ops.integrator(*(integrator or ("LoadControl", factor / steps)))
    ops.analysis(kind, "-noWarnings")
    if ddm:
        ops.sensitivityAlgorithm("-computeAtEachStep")


def _load_parameter(tag, name, element=1):
    ops.parameter(tag, "loadPattern", 1, "elementLoad", element, name)


def _close(got, want, rel):
    got, want = np.asarray(got), np.asarray(want)
    assert np.abs(want).max() > 0.0
    np.testing.assert_allclose(got, want, rtol=rel, atol=rel * 1e-2 * np.abs(want).max())


def _check_by_differences(run, values, steps, rel=1e-6):
    """run(values, ddm) builds the model with these parameter values, analyses it and returns what it reads: with ddm
    an array (parameter, reading) of sensitivities, otherwise the readings."""
    got = run(values, True)
    for k, step in enumerate(steps):
        up, down = list(values), list(values)
        up[k] += step
        down[k] -= step
        want = (np.asarray(run(up, False)) - np.asarray(run(down, False))) / (2.0 * step)
        _close(got[k], want, rel)


# --------------------------------------------------------------------------
# a cantilever against beam theory
# --------------------------------------------------------------------------
def _influence(name, kind, inertia):
    """Tip displacement (in the load's direction) or rotation under a unit load at s, clamp at 0. The force-based beams
    integrate the curvature over their 5 Lobatto points, the others are exact."""
    if kind == "axial":
        flexibility = YOUNG * AREA
        lever = lambda x: np.ones_like(x)
        force = lambda x, s: (s > x) * 1.0
    else:
        flexibility = YOUNG * inertia
        lever = (lambda x: L - x) if kind == "deflection" else (lambda x: np.ones_like(x))
        force = lambda x, s: np.maximum(s - x, 0.0)
    if name in FORCE:
        x = L * (1.0 + np.array([-1.0, -np.sqrt(3.0 / 7.0), 0.0, np.sqrt(3.0 / 7.0), 1.0])) / 2.0
        w = L * np.array([0.1, 49.0 / 90.0, 32.0 / 45.0, 49.0 / 90.0, 0.1]) / 2.0
        return (lambda s: sum(w[i] * lever(x[i]) * force(x[i], s) for i in range(5)) / flexibility), list(x[1:4])
    if kind == "axial":
        return (lambda s: s / flexibility), []
    if kind == "deflection":
        return (lambda s: s * s * (3.0 * L - s) / (6.0 * flexibility)), []
    return (lambda s: s * s / (2.0 * flexibility)), []


def _slope(name, kind, inertia, s):
    """d(influence)/ds, away from the integration points"""
    f, _ = _influence(name, kind, inertia)
    h = 1e-3                     # the influence is a cubic at most: a 4-point difference is exact
    return (8.0 * (f(s + h) - f(s - h)) - (f(s + 2 * h) - f(s - 2 * h))) / (12.0 * h)


def _integral(f, a, b, kinks):
    nodes, weights = np.polynomial.legendre.leggauss(6)
    cuts = [a] + [k for k in kinks if a < k < b] + [b]
    return sum(weights @ f((p + q) / 2.0 + (q - p) / 2.0 * nodes) * (q - p) / 2.0
               for p, q in zip(cuts[:-1], cuts[1:]))


def _line_load(influence, kinks, what, wa, wb, a, b):
    """derivative of the integral of w(s) influence(s) over a to b, w from wa to wb; the ends as fractions of L"""
    a, b = a * L, b * L
    shape = {"start": lambda s: (b - s) / (b - a),
             "end": lambda s: (s - a) / (b - a),
             "both": lambda s: np.ones_like(s),
             "a": lambda s: -(wb - wa) * (b - s) / (b - a) ** 2 * L,
             "b": lambda s: -(wb - wa) * (s - a) / (b - a) ** 2 * L}[what]
    out = _integral(lambda s: shape(s) * influence(s), a, b, kinks)
    if what == "a":
        out -= wa * influence(a) * L
    if what == "b":
        out += wb * influence(b) * L
    return out


# the directions of a load: what the tip does, its inertia, dof of the displacement and of the rotation (and its sign)
AXIAL = (("axial", None, 1, 1.0),)
LOCAL_Y = {2: (("deflection", IZ, 2, 1.0), ("rotation", IZ, 3, 1.0)),
           3: (("deflection", IZ, 2, 1.0), ("rotation", IZ, 6, 1.0))}
LOCAL_Z = (("deflection", IY, 3, 1.0), ("rotation", IY, 5, -1.0))

SPAN = (0.23, 0.71)              # the ends and the point load are off the integration points
WY, WZ, WX = (-10.0, -4.0), (6.0, 9.0), (3.0, 7.0)
UNIFORM_2D = ("-beamUniform", WY[0], WX[0])
PARTIAL_2D = ("-beamUniform", WY[0], WX[0], *SPAN, WY[1], WX[1])
PARTIAL_3D = ("-beamUniform", WY[0], WZ[0], WX[0], *SPAN, WY[1], WZ[1], WX[1])
POINT = ("-beamPoint", -12.0, 0.4, 5.0)

CASES = {
    "uniform wy": (2, UNIFORM_2D, "wy"), "uniform wx": (2, UNIFORM_2D, "wx"),
    "point P": (2, POINT, "P"), "point N": (2, POINT, "N"), "point x": (2, POINT, "x"),
    **{f"partial {name}": (2, PARTIAL_2D, name)
       for name in ("wy", "wya", "wyb", "wx", "wxa", "wxb", "aOverL", "bOverL")},
    **{f"partial 3-D {name}": (3, PARTIAL_3D, name)
       for name in ("wya", "wyb", "wza", "wzb", "wxa", "wxb", "aOverL", "bOverL")},
}


def _theory(name, ndm, load, parameter):
    """{dof: sensitivity of the tip at load factor 1}"""
    want = {}

    def add(directions, derivative):
        for kind, inertia, dof, sign in directions:
            want[dof] = want.get(dof, 0.0) + sign * derivative(kind, inertia)

    if load is POINT:
        P, x, N = load[1] * 1.0, load[2] * L, load[3]
        if parameter in ("P", "N"):
            add(LOCAL_Y[2] if parameter == "P" else AXIAL, lambda k, i: _influence(name, k, i)[0](x))
        else:
            add(LOCAL_Y[2], lambda k, i: P * L * _slope(name, k, i, x))
            add(AXIAL, lambda k, i: N * L * _slope(name, k, i, x))
        return want

    a, b = (0.0, 1.0) if load is UNIFORM_2D else SPAN
    w = {"x": WX, "y": WY, "z": WZ}
    if load is UNIFORM_2D:
        w = {k: (v[0], v[0]) for k, v in w.items()}
    directions = {"x": AXIAL, "y": LOCAL_Y[ndm], "z": LOCAL_Z}
    if parameter[0] == "w":
        what, axes = {"": "both", "a": "start", "b": "end"}[parameter[2:]], parameter[1]
    else:
        what, axes = parameter[0], "xyz"[:ndm]
    for axis in axes:
        def line(k, i, ends=w[axis]):
            influence, kinks = _influence(name, k, i)
            return _line_load(influence, kinks, what, *ends, a, b)
        add(directions[axis], line)
    return want


@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("name", BEAMS)
def test_cantilever_against_beam_theory(name, case, capfd):
    ndm, load, parameter = CASES[case]
    factor = 1.6
    _cantilever(ndm, name)
    _pattern()
    ops.eleLoad("-ele", 1, "-type", *load)
    _load_parameter(1, parameter)
    _analysis(factor, steps=2)
    assert ops.analyze(2) == 0

    want = np.zeros(3 * (ndm - 1))
    for dof, value in _theory(name, ndm, load, parameter).items():
        want[dof - 1] = factor * value
    got = [ops.sensNodeDisp(2, dof, 1) for dof in range(1, len(want) + 1)]
    np.testing.assert_allclose(got, want, rtol=1e-9, atol=1e-12 * np.abs(want).max())
    err = capfd.readouterr().err
    assert WARNING not in err and "load type unknown" not in err


# --------------------------------------------------------------------------
# a frame against central differences
# --------------------------------------------------------------------------
def _frame(ndm, name, transf, names, load, values, ddm):
    """Two inclined members from a free joint to two clamps. Parameter 1 is shared by their loads, 2 is of the second
    member alone, the others are the nodal loads of the joint."""
    size = 3 * (ndm - 1)
    _start(ndm)
    ops.node(1, *(0.0, 0.0, 0.0)[:ndm])
    ops.node(2, *(3.0, 1.0, 0.5)[:ndm])
    ops.node(3, *(5.0, -1.5, 0.2)[:ndm])
    for node in (1, 3):
        ops.fix(node, *([1] * size))
    options = ("-iter", 50, 1e-18) if name in FORCE else ()
    _beam(ndm, 1, 1, 2, name, transf, options)
    _beam(ndm, 2, 2, 3, name, transf, options)
    _pattern()
    ops.load(2, *values[2:])
    ops.eleLoad("-ele", 1, 2, "-type", *load)
    for tag, element in ((1, 1), (2, 2)):
        _load_parameter(tag, names[tag - 1], element)
    ops.addToParameter(1, "loadPattern", 1, "elementLoad", 2, names[0])
    for tag in (1, 2):
        ops.updateParameter(tag, values[tag - 1])
    for dof in range(1, size + 1):
        ops.parameter(2 + dof, "loadPattern", 1, "loadAtNode", 2, dof)
    _analysis(tol=1e-9, ddm=ddm)
    assert ops.analyze(1) == 0
    if ddm:
        return [[ops.sensNodeDisp(2, dof, tag) for dof in range(1, size + 1)] for tag in range(1, size + 3)]
    return ops.nodeDisp(2)


def _check_frame(ndm, name, transf, names, load, values, rel):
    """DDM solves with the tangent of the model, which is not the derivative of the forces in PDelta: sensitivities to a
    nodal load are off by up to 8 % there. So compare the nodal loads that have the same effect as the parameter. That
    is the derivative of the resisting forces at fixed displacements, which is what the element gives, without the tangent.

    In 3-D Corotational the rotations depend on the iterations, and the tangent does not know that. The translations are
    compared as they are.
    """
    values = list(values) + ([-900.0, 40.0, 20.0, 0.0, 0.0, 0.0] if ndm == 3 else [-900.0, 40.0, 0.0])
    run = lambda v, ddm: np.array(_frame(ndm, name, transf, names, load, v, ddm))
    want = []
    for k, step in enumerate([1e-4] + [1e-2] * (len(values) - 1)):
        up, down = list(values), list(values)
        up[k] += step
        down[k] -= step
        want.append((run(up, False) - run(down, False)) / (2.0 * step))
    got, want = run(values, True), np.array(want)
    if (ndm, transf) == (3, "Corotational"):
        got, want = got[:2, :3], want[:2, :3]
    else:
        got, want = (np.linalg.solve(m[2:].T, m[:2].T).T for m in (got, want))
    for k in range(2):
        _close(got[k], want[k], rel)


@pytest.mark.parametrize("transf", ["Linear", "PDelta", "Corotational"])
@pytest.mark.parametrize("ndm", [2, 3])
@pytest.mark.parametrize("name", BEAMS)
def test_two_members_two_parameters(name, ndm, transf):
    _check_frame(ndm, name, transf, ("bOverL", "wya"), PARTIAL_3D if ndm == 3 else PARTIAL_2D, [0.71, -10.0], 1e-6)


@pytest.mark.parametrize("name", BEAMS)
def test_point_load_on_two_members(name):
    _check_frame(2, name, "Linear", ("x", "P"), POINT, [0.4, -12.0], 1e-6)


@pytest.mark.parametrize("release", [1, 2, 3])
@pytest.mark.parametrize("ndm", [2, 3])
def test_moment_releases(ndm, release):
    load = PARTIAL_3D if ndm == 3 else PARTIAL_2D
    names = ("aOverL", "bOverL", "wya", "wyb") + (("wza", "wzb") if ndm == 3 else ())
    values = list(SPAN) + list(WY) + (list(WZ) if ndm == 3 else [])

    def run(values, ddm):
        _start(ndm)
        for node in (1, 2, 3):
            ops.node(node, *((node - 1) * L * np.array((0.8, 0.6, 0.0)[:ndm])))
        for node in (1, 3):
            ops.fix(node, *([1] * 3 * (ndm - 1)))
        options = ("-releasez", release, "-releasey", release) if ndm == 3 else ("-release", release)
        _beam(ndm, 1, 1, 2, ELASTIC, options=options)
        _beam(ndm, 2, 2, 3, ELASTIC)
        _pattern()
        ops.eleLoad("-ele", 1, "-type", *load)
        for tag, (name, value) in enumerate(zip(names, values), 1):
            _load_parameter(tag, name)
            ops.updateParameter(tag, value)
        _analysis(ddm=ddm)
        assert ops.analyze(1) == 0
        dofs = range(1, 3 * (ndm - 1) + 1)
        if ddm:
            return [[ops.sensNodeDisp(2, dof, tag) for dof in dofs] for tag in range(1, len(names) + 1)]
        return ops.nodeDisp(2)

    _check_by_differences(run, values, [1e-4, 1e-4] + [1e-2] * (len(names) - 2))


@pytest.mark.parametrize("name", BEAMS)
def test_a_load_of_no_length(name):
    """It carries nothing, but it grows with bOverL: the sensitivity is that of a point load w dx at its place."""
    _cantilever(2, name)
    _pattern()
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", WY[0], 0.0, 0.4, 0.4)
    _load_parameter(1, "bOverL")
    _load_parameter(2, "wy")
    _analysis()
    assert ops.analyze(1) == 0
    assert ops.nodeDisp(2, 2) == 0.0
    influence = _influence(name, "deflection", IZ)[0]
    assert ops.sensNodeDisp(2, 2, 1) == pytest.approx(WY[0] * L * influence(0.4 * L), rel=1e-9)
    assert ops.sensNodeDisp(2, 2, 2) == 0.0


@pytest.mark.parametrize("name", BEAMS)
def test_one_parameter_of_two_loads_on_a_member(name):
    """The contributions add up, and the next parameter starts from 0."""
    _cantilever(2, name)
    _pattern()
    ops.eleLoad("-ele", 1, "-type", *UNIFORM_2D)
    ops.pattern("Plain", 2, 1)            # a parameter reaches the first load on the element in its pattern
    ops.eleLoad("-ele", 1, "-type", *PARTIAL_2D)
    for tag, pattern in ((1, 1), (2, 2), (3, 1)):
        ops.parameter(tag, "loadPattern", pattern, "elementLoad", 1, "wy")
    ops.addToParameter(3, "loadPattern", 2, "elementLoad", 1, "wy")
    ops.parameter(4, "loadPattern", 1, "elementLoad", 1, "wy")
    _analysis()
    assert ops.analyze(1) == 0
    first, second, both, again = (ops.sensNodeDisp(2, 2, tag) for tag in (1, 2, 3, 4))
    assert first > second > 0.0 and again == first
    assert both == pytest.approx(first + second, rel=1e-12)


TOGETHER = {
    # what one parameter holds: number of dimensions, load, names, and the parameters of CASES whose theory adds up
    "2-D wya and wyb": (2, PARTIAL_2D, ("wya", "wyb"), ("wya", "wyb")),
    "3-D wya and wyb": (3, PARTIAL_3D, ("wya", "wyb"), ("wya", "wyb")),
    "3-D all intensities": (3, PARTIAL_3D, ("wza", "wya", "wxb", "wzb", "wyb", "wxa"),
                            ("wza", "wya", "wxb", "wzb", "wyb", "wxa")),
    "overlap": (2, PARTIAL_2D, ("wyb", "wy", "wya"), ("wy",)),
    "uniform wy and wx": (2, UNIFORM_2D, ("wy", "wx"), ("wy", "wx")),
    "P, N and x": (2, POINT, ("P", "x", "N"), ("P", "x", "N")),
}


@pytest.mark.parametrize("case", TOGETHER)
@pytest.mark.parametrize("name", BEAMS)
def test_one_parameter_of_several_quantities_of_a_load(name, case):
    """In 3-D a partial load has no `wy`: its intensity as one parameter is wya with wyb. Another load on the member,
    with a parameter of its own before and after, does not disturb it."""
    ndm, load, names, adds = TOGETHER[case]
    factor = 1.6
    _cantilever(ndm, name)
    _pattern()
    ops.eleLoad("-ele", 1, "-type", *load)
    ops.pattern("Plain", 2, 1)
    ops.eleLoad("-ele", 1, "-type", *(PARTIAL_3D if ndm == 3 else PARTIAL_2D))
    for tag in (1, 3):
        ops.parameter(tag, "loadPattern", 2, "elementLoad", 1, "bOverL")
    _load_parameter(2, names[0])
    for other in names[1:]:
        ops.addToParameter(2, "loadPattern", 1, "elementLoad", 1, other)
    _analysis(factor, steps=2)
    assert ops.analyze(2) == 0

    want = np.zeros(3 * (ndm - 1))
    for parameter in adds:
        for dof, value in _theory(name, ndm, load, parameter).items():
            want[dof - 1] += factor * value
    got = [[ops.sensNodeDisp(2, dof, tag) for dof in range(1, len(want) + 1)] for tag in (1, 2, 3)]
    np.testing.assert_allclose(got[1], want, rtol=1e-9, atol=1e-12 * np.abs(want).max())
    assert got[0] == got[2] and max(np.abs(got[0])) > 0.0


# --------------------------------------------------------------------------
# section forces
# --------------------------------------------------------------------------
@pytest.mark.parametrize("name", FORCE)
def test_section_moment(name):
    """In a cantilever the moment follows from statics whatever the section does: M(x) = integral of w (s - x)."""
    factor, b = 1.6, SPAN[1]
    _cantilever(2, name)
    _pattern()
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", WY[0], 0.0, *SPAN)
    _load_parameter(1, "bOverL")
    _load_parameter(2, "wy")
    _analysis(factor)
    assert ops.analyze(1) == 0
    for section, x in enumerate((0.0, (1.0 - np.sqrt(3.0 / 7.0)) / 2.0, 0.5), 1):
        end, wy = (ops.sensSectionForce(1, section, 2, tag)[0] for tag in (1, 2))
        lo = max(SPAN[0], x)
        assert end == pytest.approx(factor * WY[0] * (b - x) * L * L, rel=1e-9)
        assert wy == pytest.approx(factor * ((b - x) ** 2 - (lo - x) ** 2) / 2.0 * L * L, rel=1e-9)


@pytest.mark.parametrize("load", [UNIFORM_2D, PARTIAL_2D, POINT], ids=["uniform", "partial", "point"])
@pytest.mark.parametrize("name", FORCE)
def test_coordinate_of_a_node(name, load):
    """The length of the member is the parameter: the load terms follow it."""
    def run(values, ddm):
        _cantilever(2, name, end=(values[0], 0.0))
        _pattern()
        ops.eleLoad("-ele", 1, "-type", *load)
        ops.parameter(1, "node", 2, "coord", 1)
        _analysis(1.6, ddm=ddm)
        assert ops.analyze(1) == 0
        return [[ops.sensNodeDisp(2, 2, 1)]] if ddm else [ops.nodeDisp(2, 2)]

    _check_by_differences(run, [L], [1e-4])


# --------------------------------------------------------------------------
# a member with a load in local z
# --------------------------------------------------------------------------
@pytest.mark.parametrize("name", BEAMS)
@pytest.mark.parametrize("load", [("-beamUniform", -2.0, -5.0, 1.0), PARTIAL_3D], ids=["uniform", "partial"])
def test_a_load_without_a_parameter_adds_nothing(name, load, capfd):
    """Linear member, parameter of a nodal load: P L^3 / 3 E I whatever else the member carries."""
    _cantilever(3, name)
    _pattern()
    ops.load(2, 0.0, 2.0, 3.0, 0.0, 0.0, 0.0)
    ops.eleLoad("-ele", 1, "-type", *load)
    ops.parameter(1, "loadPattern", 1, "loadAtNode", 2, 2)
    ops.parameter(2, "loadPattern", 1, "loadAtNode", 2, 3)
    _analysis()
    assert ops.analyze(1) == 0
    flexibility = L ** 3 / (3.0 * YOUNG)
    got = [[ops.sensNodeDisp(2, dof, tag) for dof in (2, 3)] for tag in (1, 2)]
    np.testing.assert_allclose(got, [[flexibility / IZ, 0.0], [0.0, flexibility / IY]], rtol=1e-4, atol=1e-10)
    err = capfd.readouterr().err
    assert WARNING not in err and "load type unknown" not in err


# --------------------------------------------------------------------------
# a history
# --------------------------------------------------------------------------
@pytest.mark.parametrize("name", BEAMS)
def test_newmark(name):
    """Linear member with mass and damping under a load that changes sign: every step, displacement and velocity."""
    names = ("wya", "aOverL")
    history = (0.0, 1.0, -0.6, 0.8, 0.3, 0.0, 0.0, 0.0)

    def run(values, ddm):
        _cantilever(2, name, end=(2.4, 1.8))
        ops.mass(2, 2.0, 2.0, 0.01)
        ops.rayleigh(0.4, 0.0, 0.0, 0.0)
        _pattern(("Path", "-dt", 0.01, "-values", *history))
        ops.eleLoad("-ele", 1, "-type", *PARTIAL_2D)
        for tag, parameter in enumerate(names, 1):
            _load_parameter(tag, parameter)
            ops.updateParameter(tag, values[tag - 1])
        _analysis(integrator=("Newmark", 0.5, 0.25), kind="Transient", ddm=ddm)
        out = []
        for _ in range(12):
            assert ops.analyze(1, 0.004) == 0
            if ddm:
                out.append([[f(2, dof, tag) for f in (ops.sensNodeDisp, ops.sensNodeVel) for dof in (1, 2, 3)]
                            for tag in (1, 2)])
            else:
                out.append([f(2, dof) for f in (ops.nodeDisp, ops.nodeVel) for dof in (1, 2, 3)])
        return np.moveaxis(np.array(out), 1, 0) if ddm else np.array(out)

    got = run([WY[0], SPAN[0]], True)
    for k, step in enumerate((1e-2, 1e-5)):
        up, down = [WY[0], SPAN[0]], [WY[0], SPAN[0]]
        up[k] += step
        down[k] -= step
        want = (run(up, False) - run(down, False)) / (2.0 * step)
        for column in range(6):
            _close(got[k][:, column], want[:, column], 1e-6)


@pytest.mark.parametrize("name", ["dispBeamColumn", "forceBeamColumn"])
def test_a_section_that_yields(name):
    """Fibre section, load up, back and up again: what commitSensitivity stores is in the later steps."""
    fy, depth, width = 300.0e3, 0.3, 0.1
    names = ("wya", "bOverL")

    def run(values, ddm):
        _start(2)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.geomTransf("Linear", 1)
        ops.uniaxialMaterial("Steel01", 1, fy, 2.0e8, 0.05)
        ops.section("Fiber", 1)
        ops.patch("rect", 1, 8, 1, -depth / 2, -width / 2, depth / 2, width / 2)
        ops.beamIntegration("Lobatto", 1, 1, 5)
        ops.element(name, 1, 1, 2, 1, 1, *(("-iter", 100, 1e-12) if name == "forceBeamColumn" else ()))
        _pattern(("Path", "-dt", 1.0, "-values", 0.0, 1.0, -0.7, 1.1, 1.1))
        ops.eleLoad("-ele", 1, "-type", "-beamUniform", -420.0, 0.0, 0.2, 0.83, -250.0, 0.0)
        for tag, parameter in enumerate(names, 1):
            _load_parameter(tag, parameter)
            ops.updateParameter(tag, values[tag - 1])
        _analysis(integrator=("LoadControl", 0.05), tol=1e-7, ddm=ddm)
        out = []
        for _ in range(60):
            assert ops.analyze(1) == 0
            out.append([ops.sensNodeDisp(2, 2, tag) for tag in (1, 2)] if ddm else ops.nodeDisp(2, 2))
        return np.array(out).T

    values = [-420.0, 0.83]
    first = run(values, False)
    elastic = first[0] / 0.05           # per unit of load factor
    assert abs(first[19]) > 1.05 * abs(elastic), "the section has to yield"
    assert abs(first[39] + 0.7 * elastic) > 0.05 * abs(elastic), "and to keep a plastic deformation"
    _check_by_differences(run, values, [1e-3, 1e-7], rel=1e-5)


def _fibre_section(ndm, thermal):
    ops.uniaxialMaterial(*(("ElasticThermal", 1, YOUNG, 1.0e-5) if thermal else ("Elastic", 1, YOUNG)))
    ops.section("FiberThermal" if thermal else "Fiber", 1, *(("-GJ", 1.0e4) if ndm == 3 else ()))
    ops.patch("rect", 1, 8, 4, -0.15, -0.1, 0.15, 0.1)


OTHER_LOADS = {"wy": ("-beamUniform", -1.0, 0.0), "P": ("-beamPoint", -1.0, 0.4, 0.0), "x": ("-beamPoint", -1.0, 0.4, 0.0)}


@pytest.mark.parametrize("parameter", OTHER_LOADS)
@pytest.mark.parametrize("name", ["forceBeamColumnThermal", "forceBeamColumnWarping"])
def test_other_force_based_beams(name, parameter, capfd):
    """Load factor 1.6, the free end of a cantilever."""
    def run(values, ddm):
        warping = [1] * ("Warping" in name)
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3 + len(warping))
        ops.node(1, 0.0, 0.0)
        ops.node(2, 2.4, 1.8)
        ops.fix(1, 1, 1, 1, *warping)
        ops.fix(2, 0, 0, 0, *warping)
        if warping:
            ops.section("ElasticWarpingShear", 1, YOUNG, AREA, IZ, SHEAR, 0.8, TORSION, 1.0e-3, 1.0e-3)
        else:
            _fibre_section(2, True)
        ops.beamIntegration("Lobatto", 1, 1, 5)
        ops.geomTransf("Corotational" if warping else "Linear", 1)     # the only one with 4 dofs a node
        ops.element(name, 1, 1, 2, 1, 1, "-iter", 50, 1e-18)
        _pattern()
        ops.eleLoad("-ele", 1, "-type", *OTHER_LOADS[parameter])
        _load_parameter(1, parameter)
        ops.updateParameter(1, values[0])
        _analysis(1.6, tol=1e-9, ddm=ddm)
        assert ops.analyze(1) == 0
        return [[ops.sensNodeDisp(2, dof, 1) for dof in (1, 2, 3)]] if ddm else ops.nodeDisp(2)[:3]

    # a small load: the error of the Corotational tangent grows with its square
    value, step = (0.4, 1e-3) if parameter == "x" else (-1.0, 1e-1)
    _check_by_differences(run, [value], [step], rel=1e-5)
    assert _warnings(capfd) == []


def test_thermal_beam_with_a_load_in_local_z():
    _start(3)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    _fibre_section(3, True)
    ops.beamIntegration("Lobatto", 1, 1, 5)
    ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
    ops.element("forceBeamColumnThermal", 1, 1, 2, 1, 1)
    _pattern()
    ops.load(2, 0.0, 2.0, 0.0, 0.0, 0.0, 0.0)
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", -2.0, -5.0, 1.0)
    ops.parameter(1, "loadPattern", 1, "loadAtNode", 2, 2)
    _analysis()
    assert ops.analyze(1) == 0
    assert ops.sensNodeDisp(2, 2, 1) > 1e-4
    assert abs(ops.sensNodeDisp(2, 3, 1)) < 1e-10


# --------------------------------------------------------------------------
# sections and integrations that no parameter touches
# --------------------------------------------------------------------------
def _fill_freed_memory(value):
    """New objects then find this integer in the members that their constructors leave out."""
    crt = ctypes.CDLL("ucrtbase" if os.name == "nt" else None)
    crt.malloc.restype = ctypes.c_void_p
    crt.malloc.argtypes = [ctypes.c_size_t]
    crt.free.argtypes = [ctypes.c_void_p]
    blocks = []
    for size in range(16, 520, 8):
        for _ in range(40):
            block = crt.malloc(size)
            (ctypes.c_int * (size // 4)).from_address(block)[:] = [value] * (size // 4)
            blocks.append(block)
    for block in blocks:
        crt.free(block)


HINGES = ("HingeMidpoint", "HingeEndpoint", "HingeRadau", "HingeRadauTwo", "ConcentratedCurvature")
NOT_A_PARAMETER = {"2-D": (2, (), None), "3-D": (3, (), None), "3-D with shear": (3, (0.8, 0.7), None),
                   **{hinge: (2, (), hinge) for hinge in HINGES}}


@pytest.mark.parametrize("case", NOT_A_PARAMETER)
def test_a_section_without_a_parameter_adds_nothing(case):
    """An elastic member: the sensitivity to the load on its end is displacement over load. Its section or integration
    added the derivative of whatever its parameterID, which no constructor set, happened to name."""
    ndm, shear, integration = NOT_A_PARAMETER[case]
    size = 3 * (ndm - 1)
    for value in (1, 2, 3):
        _start(ndm)
        ops.node(1, *([0.0] * ndm))
        ops.node(2, L, *([0.0] * (ndm - 1)))
        ops.fix(1, *([1] * size))
        ops.geomTransf("Linear", 1, *((0.0, 0.0, 1.0) if ndm == 3 else ()))
        _fill_freed_memory(value)
        ops.section("Elastic", 1, YOUNG, AREA, IZ, *((IY, SHEAR, TORSION) if ndm == 3 else ()), *shear)
        ops.beamIntegration(*((integration, 1, 1, 0.3, 1, 0.3, 1) if integration else ("Lobatto", 1, 1, 5)))
        _fill_freed_memory(value)
        ops.element("forceBeamColumn", 1, 1, 2, 1, 1)
        _pattern()
        ops.load(2, 0.0, -12.0, *([0.0] * (size - 2)))
        ops.parameter(1, "loadPattern", 1, "loadAtNode", 2, 2)
        _analysis()
        assert ops.analyze(1) == 0
        assert ops.sensNodeDisp(2, 2, 1) == pytest.approx(ops.nodeDisp(2, 2) / -12.0, rel=1e-9)


def test_computed_by_command():
    got = []
    for command in (False, True):
        _cantilever(2, ELASTIC)
        _pattern()
        ops.eleLoad("-ele", 1, "-type", *UNIFORM_2D)
        _load_parameter(1, "wy")
        _analysis(ddm=False)
        ops.sensitivityAlgorithm("-computeByCommand" if command else "-computeAtEachStep")
        assert ops.analyze(1) == 0
        if command:
            ops.computeGradients()
        got.append(ops.sensNodeDisp(2, 2, 1))
    assert got == pytest.approx([L ** 4 / (8.0 * YOUNG * IZ)] * 2, rel=1e-9)


@pytest.mark.parametrize("name", BEAMS)
def test_the_response_does_not_change(name):
    got = []
    for ddm in (False, True):
        _cantilever(2, name, end=(2.4, 1.8))
        _pattern()
        ops.eleLoad("-ele", 1, "-type", *PARTIAL_2D)
        _load_parameter(1, "bOverL")
        _analysis(1.6, steps=4, ddm=ddm)
        out = []
        for _ in range(4):
            assert ops.analyze(1) == 0
            ops.reactions()
            out += ops.nodeDisp(2) + ops.nodeReaction(1) + ops.eleResponse(1, "forces")
        got.append(out)
    assert got[0] == got[1]


# --------------------------------------------------------------------------
# elements that leave the load out say so
# --------------------------------------------------------------------------
def _timoshenko(*elements):
    _start(2)
    ops.section("Elastic", 1, YOUNG, AREA, IZ, SHEAR, 0.8)
    ops.beamIntegration("Lobatto", 1, 1, 5)
    ops.geomTransf("Linear", 1)
    ops.node(0, 0.0, 0.0)
    ops.fix(0, 1, 1, 1)
    for i, tag in enumerate(elements, 1):
        ops.node(i, i * L, 0.0)
        ops.element("timoshenkoBeamColumn", tag, i - 1, i, 1, 1)
    _pattern()
    ops.load(len(elements), 0.0, -5.0, 0.0)


def _warnings(capfd):
    return [line for line in capfd.readouterr().err.splitlines() if WARNING in line]


def test_an_element_that_leaves_the_load_out_warns_once(capfd):
    _timoshenko(4, 7)
    ops.eleLoad("-ele", 4, 7, "-type", *UNIFORM_2D)
    ops.eleLoad("-ele", 7, "-type", *POINT)
    _load_parameter(1, "wy", 4)
    ops.addToParameter(1, "loadPattern", 1, "elementLoad", 7, "wy")
    _analysis(steps=4)
    capfd.readouterr()
    assert ops.analyze(4) == 0
    found = _warnings(capfd)
    assert len(found) == 1
    assert "-beamUniform load on element 4 (TimoshenkoBeamColumn2d) in load pattern 1" in found[0]

    # the next model is told again
    _timoshenko(5)
    ops.eleLoad("-ele", 5, "-type", *POINT)
    _load_parameter(1, "P", 5)
    _analysis()
    capfd.readouterr()
    assert ops.analyze(1) == 0
    found = _warnings(capfd)
    assert len(found) == 1 and "-beamPoint load on element 5" in found[0]


@pytest.mark.parametrize("ndm, load, parameter, warns",
                         [(2, UNIFORM_2D, "wy", 0), (2, POINT, "P", 0), (2, PARTIAL_2D, "wya", 0), (3, PARTIAL_3D, "wya", 1)],
                         ids=["uniform", "point", "partial", "partial 3-D"])
def test_the_curvature_based_beam_warns_in_3d_only(ndm, load, parameter, warns, capfd):
    """forceBeamColumnCBDI in 2-D has its member loads and their derivatives since #1695 (test_wp1695_*.py). In 3-D its
    DDM is still that of a 2-D element."""
    _cantilever(ndm, "forceBeamColumnCBDI")
    _pattern()
    ops.eleLoad("-ele", 1, "-type", *load)
    _load_parameter(1, parameter)
    _analysis()
    capfd.readouterr()
    assert ops.analyze(1) == 0
    assert len(_warnings(capfd)) == warns


def test_no_warning_without_an_active_parameter_of_the_load(capfd):
    """Another parameter with DDM, and a parameter of the load without DDM."""
    _timoshenko(4)
    ops.eleLoad("-ele", 4, "-type", *UNIFORM_2D)
    ops.parameter(1, "loadPattern", 1, "loadAtNode", 1, 2)
    _analysis()
    assert ops.analyze(1) == 0

    _timoshenko(4)
    ops.eleLoad("-ele", 4, "-type", *UNIFORM_2D)
    _load_parameter(1, "wy", 4)
    ops.updateParameter(1, -11.0)
    _analysis(ddm=False)
    assert ops.analyze(1) == 0
    assert _warnings(capfd) == []


# --------------------------------------------------------------------------
# classic Tcl
# --------------------------------------------------------------------------
@pytest.mark.skipif(E.TCL_EXE is None, reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
def test_tcl_deck(tmp_path):
    deck = E.REPO / "tests" / "tcl" / "wp1674_ddm_element_loads.tcl"
    env = dict(os.environ, LADRUNO_OPENSEES_QUIET="1")
    proc = subprocess.run([E.TCL_EXE, str(deck)], capture_output=True, text=True, timeout=300, env=env,
                          cwd=str(tmp_path), stdin=subprocess.DEVNULL)
    out = proc.stdout + proc.stderr
    assert "WP1674_DDM_ELEMENT_LOADS: PASS" in out, out[-6000:]
    assert out.count(WARNING) == 1, out[-6000:]
