"""forceBeamColumnCBDI and forceBeamColumnCSBDI in 2-D and 3-D: the faults that were left next to #1695 (#1698).

Section shear under a member load (3-D) and with an axial force, the order of the forces in a section, the DDM in 3-D,
the forces that stayed after `remove loadPattern`, save and restore, and `-iter` in classic Tcl.

Oracles: statics; the closed form of a beam-column with shear (Engesser); the same member with its section written in
another order; central differences.

Signs: My = -(moment of the z load), as in forceBeamColumn, and V = -dM/dx in both planes, the opposite of forceBeamColumn.
"""
import os
import subprocess

import numpy as np
import pytest

from _tcl_exe import REPO, tcl_exe
from _testbed import ops

pytestmark = [pytest.mark.zone_a]

L = 3.0
E, A, IZ, IY, G, J = 2.0e8, 0.09, 6.75e-4, 4.0e-4, 8.0e7, 1.0e-3
ALPHA = 2.0e-2                  # a soft web: GA is 10 times the Euler load
STIFF = {"P": E * A, "Mz": E * IZ, "My": E * IY, "Vy": G * A * ALPHA, "Vz": 0.7 * G * A * ALPHA, "T": G * J}
BEAMS = ["forceBeamColumnCBDI", "forceBeamColumnCSBDI"]
TIGHT = ("-iter", 100, 1e-22)
CODES = {2: ("P", "Mz", "Vy"), 3: ("P", "Mz", "Vy", "My", "Vz", "T")}
EULER = np.pi ** 2 * E * IY / L ** 2

LOBATTO = (1.0 + np.array([-1.0, -np.sqrt(3.0 / 7.0), 0.0, np.sqrt(3.0 / 7.0), 1.0])) / 2.0
WEIGHTS = np.array([0.1, 49.0 / 90.0, 32.0 / 45.0, 49.0 / 90.0, 0.1]) / 2.0

# wy, wz, wx, a, b and the same at b; Py, Pz, x/L, N
LOADS = {
    "uniform": ("-beamUniform", -10.0, 6.0, 4.0),
    "trapezoid": ("-beamUniform", -10.0, 6.0, 4.0, 0.0, 1.0, -3.0, 8.0, 7.0),
    "partial": ("-beamUniform", -10.0, 6.0, 4.0, 0.23, 0.71, -3.0, 8.0, 7.0),
    "point": ("-beamPoint", -12.0, 7.0, 0.4, 5.0),
}


# --------------------------------------------------------------------------
# models
# --------------------------------------------------------------------------
def _aggregate(codes, stiffness=STIFF, tag=1):
    """Elastic section with its forces in the given order"""
    for k, code in enumerate(codes):
        ops.uniaxialMaterial("Elastic", 10 * tag + k, stiffness[code])
    ops.section("Aggregator", tag, *(x for k, code in enumerate(codes) for x in (10 * tag + k, code)))


def _elastic(e=E, g=G, iy=IY, area=A):
    ops.section("Elastic", 1, e, area, IZ, iy, g, J, ALPHA, 0.7 * ALPHA)


def _model(name, ndm, fixities, section, points=5, options=TIGHT, length=L):
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", 3 * (ndm - 1))
    for node, fixity in enumerate(fixities):
        ops.node(node, node * length, *([0.0] * (ndm - 1)))
        ops.fix(node, *fixity)
    section()
    ops.beamIntegration("Lobatto", 1, 1, points)
    ops.geomTransf("Linear", 1, *((0.0, 0.0, 1.0) if ndm == 3 else ()))
    ops.element(name, 1, 0, 1, 1, 1, *options)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)


def _analysis(factor=1.0, tol=1e-9, ddm=False, algorithm="Newton"):
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", tol, 50, 0)
    ops.algorithm(algorithm)
    ops.integrator("LoadControl", factor)
    ops.analysis("Static", "-noWarnings")
    if ddm:
        ops.sensitivityAlgorithm("-computeAtEachStep")


def _load(load):
    ops.eleLoad("-ele", 1, "-type", *load)


def _sections(what="force", sections=5):
    return np.array([ops.eleResponse(1, "section", k, what) for k in range(1, sections + 1)])


def _equal(got, want, rel=1e-8, scale=None):
    want = np.asarray(want, dtype=float)
    np.testing.assert_allclose(got, want, rtol=rel, atol=rel * (np.abs(want).max() if scale is None else scale))


def _fibres(fy=3.0e5):
    """0.3 in y and 0.2 in z"""
    ops.uniaxialMaterial("Steel01", 1, fy, E, 0.05)
    ops.section("Fiber", 1, "-GJ", G * J)
    ops.patch("rect", 1, 6, 6, -0.15, -0.1, 0.15, 0.1)


CLAMP2, CLAMP3, FREE2, FREE3 = [1] * 3, [1] * 6, [0] * 3, [0] * 6


# --------------------------------------------------------------------------
# the shear of the sections
# --------------------------------------------------------------------------
def _beyond(load, x):
    """Of the part of the load beyond x: the axial force, then for y and z the force and its moment about x"""
    if load[0] == "-beamPoint":
        on, arm = load[3] * L > x, load[3] * L - x
        return on * load[4], on * load[1], on * load[1] * arm, on * load[2], on * load[2] * arm
    first, a, b, last = (load[1:4], *load[4:6], load[6:9]) if len(load) == 9 else (load[1:4], 0.0, 1.0, load[1:4])
    a, b = a * L, b * L
    lo = min(max(a, x), b)
    nodes, weights = np.polynomial.legendre.leggauss(3)
    s = (lo + b) / 2.0 + (b - lo) / 2.0 * nodes
    ds = weights * (b - lo) / 2.0
    wy, wz, wx = (p + (q - p) * (s - a) / (b - a) for p, q in zip(first, last))
    return ds @ wx, ds @ wy, ds @ (wy * (s - x)), ds @ wz, ds @ (wz * (s - x))


@pytest.mark.parametrize("load", LOADS)
@pytest.mark.parametrize("name", BEAMS)
def test_3d_cantilever_under_a_member_load(name, load):
    """Section forces from statics, and the tip from the deformations of the sections."""
    factor = 1.0e-4             # small: first order
    _model(name, 3, (CLAMP3, FREE3), _elastic)
    _load(LOADS[load])
    _analysis(factor, tol=1e-15)
    assert ops.analyze(1) == 0
    n, vy, my, vz, mz = factor * np.array([_beyond(LOADS[load], x) for x in LOBATTO * L]).T
    # P Mz Vy My Vz T
    want = np.column_stack([n, my, vy, -mz, -vz, np.zeros(5)])
    _equal(_sections(), want, rel=1e-6)
    ds, arm = WEIGHTS * L, L * (1 - LOBATTO)
    _equal(ops.nodeDisp(1, 2), ds @ (my * arm / STIFF["Mz"] + vy / STIFF["Vy"]), rel=1e-6)
    _equal(ops.nodeDisp(1, 3), ds @ (mz * arm / STIFF["My"] + vz / STIFF["Vz"]), rel=1e-6)


@pytest.mark.parametrize("load", LOADS)
@pytest.mark.parametrize("name", BEAMS)
def test_3d_no_plastic_deformation_in_an_elastic_member(name, load):
    """Chord rotation less that of the end moments and of the load, which needs the shear of the load with its sign."""
    _model(name, 3, (CLAMP3, (0, 1, 1, 1, 0, 0)), _elastic)
    _load(LOADS[load])
    _analysis(1e-3, tol=1e-13)
    assert ops.analyze(1) == 0
    chord = np.array(ops.eleResponse(1, "chordRotation"))
    assert min(abs(chord[2]), abs(chord[4])) > 1e-9
    assert np.abs(ops.eleResponse(1, "plasticDeformation")).max() < 1e-4 * np.abs(chord[1:5]).max()


@pytest.mark.parametrize("ratio", [-0.4, -0.2, 0.6])
@pytest.mark.parametrize("ndm", [2, 3])
def test_shear_of_a_beam_column(ndm, ratio):
    """CSBDI, simply supported, a moment m at one end and an axial force N: with w'' = M/EI + (V/GA)' and V = -M',
    M (1 + N/GA)'' = N M / EI. So M = m sin(kx)/sin(kL), or sinh in tension."""
    N, sections = ratio * EULER, 9
    _model("forceBeamColumnCSBDI", ndm, ((1, 1, 0) if ndm == 2 else (1, 1, 1, 1, 0, 0), (0, 1, 0) if ndm == 2 else
                                         (0, 1, 1, 0, 0, 0)), lambda: _aggregate(CODES[ndm]), points=sections)
    ops.load(1, *((N, 0.0, 5.0) if ndm == 2 else (N, 0.0, 0.0, 0.0, 3.0, 5.0)))
    _analysis(0.25, tol=1e-8)
    assert ops.analyze(4) == 0
    x = np.array(ops.sectionLocation(1))
    x = x if x[-1] > 1.01 else x * L
    got = _sections(sections=sections)
    planes = [(1, "Mz", "Vy", 5.0)] + ([(3, "My", "Vz", 3.0)] if ndm == 3 else [])
    for column, moment, shear, m in planes:
        k = np.sqrt(abs(N) / (STIFF[moment] * (1 + N / STIFF[shear])))
        if N < 0:
            M, V = m * np.sin(k * x) / np.sin(k * L), -m * k * np.cos(k * x) / np.sin(k * L)
        else:
            M, V = m * np.sinh(k * x) / np.sinh(k * L), -m * k * np.cosh(k * x) / np.sinh(k * L)
        _equal(got[:, column], M, rel=1e-6)
        _equal(got[:, column + 1], V, rel=1e-6)


@pytest.mark.parametrize("name", BEAMS)
def test_3d_moment_about_y_has_the_deflection_in_z(name):
    """Without shear in the section too. The moment was N w, with the deflection w in y, until the next iteration."""
    N, sections = -0.4 * EULER, 9
    _model(name, 3, ((1, 1, 1, 1, 0, 0), (0, 1, 1, 0, 0, 0)), lambda: _aggregate(("P", "Mz", "My", "T")), points=sections,
           options=())
    ops.load(1, N, 0.0, 0.0, 0.0, 0.5, 50.0)
    _analysis(0.25, tol=1e-8)
    assert ops.analyze(4) == 0
    x = np.array(ops.sectionLocation(1))
    x = x if x[-1] > 1.01 else x * L
    k = np.sqrt(-N / STIFF["My"])
    _equal(_sections(sections=sections)[:, 2], 0.5 * np.sin(k * x) / np.sin(k * L), rel=1e-6)


@pytest.mark.parametrize("load", [0.0, 1.0], ids=["nodal load", "member load"])
@pytest.mark.parametrize("name", BEAMS)
def test_3d_yielding_in_two_planes(name, load):
    """The section moments are those of the loads plus N w, with w from the curvatures, and the tip is where the
    curvatures put it. The tip was off by 1.6 % with a member load, My by 1 %."""
    N, x = -400.0, LOBATTO * L
    _model(name, 3, (CLAMP3, FREE3), _fibres)
    ops.load(1, N, 300.0, 200.0, 0.0, 0.0, 0.0)
    _load(("-beamUniform", 30.0 * load, 20.0 * load, 0.0))
    _analysis(0.1, tol=1e-8)
    assert ops.analyze(10) == 0
    # P Mz My T
    moments, kappa = _sections()[:, 1:3], _sections("deformation")[:, 1:3]
    for plane, (sign, tip, intensity) in enumerate(((1, 300.0, 30.0 * load), (-1, 200.0, 20.0 * load))):
        first = sign * (tip * (L - x) + intensity * (L - x) ** 2 / 2)
        elastic = np.abs(moments[:, plane]).max() / (E * 0.06 * (0.3, 0.2)[plane] ** 2 / 12)
        assert np.abs(kappa[:, plane]).max() > 2 * elastic
        w = np.polynomial.Polynomial(np.linalg.solve(np.vander(LOBATTO, increasing=True), kappa[:, plane])).integ(2)
        chord = w(0.0) + (w(1.0) - w(0.0)) * LOBATTO
        _equal(moments[:, plane], first + N * L ** 2 * (w(LOBATTO) - chord), rel=1e-9)
        _equal(ops.nodeDisp(1, 2 + plane), sign * (WEIGHTS * L) @ (kappa[:, plane] * (L - x)), rel=1e-9)


# --------------------------------------------------------------------------
# which forces a section has, and their order
# --------------------------------------------------------------------------
def _bent_column(name, ndm, codes, stiffness=STIFF, load=True):
    """Tip displacements and the section forces by name, with an axial force, loads in both planes and a member load"""
    _model(name, ndm, ((CLAMP2, FREE2) if ndm == 2 else (CLAMP3, FREE3)), lambda: _aggregate(codes, stiffness),
           options=("-iter", 10, 1e-16))
    tip = (-0.1 * EULER, 10.0, 2.0) if ndm == 2 else (-0.1 * EULER, 10.0, -6.0, 1.0, 1.5, 2.0)
    ops.load(1, *tip)
    if load:
        _load(("-beamUniform", -8.0, 3.0) if ndm == 2 else ("-beamUniform", -8.0, 5.0, 3.0))
    _analysis(0.25, tol=1e-7)
    assert ops.analyze(4) == 0
    return np.array(ops.nodeDisp(1)), {c: v for c, v in zip(codes, _sections().T)}


ORDERS = [(2, c.split()) for c in ("P Vy Mz", "Vy P Mz", "Mz P Vy", "Mz Vy P", "Vy Mz P")]
ORDERS += [(3, c.split()) for c in ("P Mz My T Vy Vz", "Vy Vz T My Mz P", "Mz P T Vz Vy My", "Vz Mz T Vy P My")]


@pytest.mark.parametrize("ndm, codes", ORDERS, ids=[f"{n}d-{'-'.join(c)}" for n, c in ORDERS])
@pytest.mark.parametrize("name", BEAMS)
def test_any_order_of_the_section(name, ndm, codes):
    want_tip, want = _bent_column(name, ndm, CODES[ndm])
    tip, forces = _bent_column(name, ndm, codes)
    _equal(tip, want_tip, rel=1e-10)
    for code in codes:
        _equal(forces[code], want[code], rel=1e-9)


@pytest.mark.parametrize("missing", ["Vy", "Vz", "Vy Vz"])
@pytest.mark.parametrize("name", BEAMS)
def test_3d_section_without_a_shear(name, missing):
    """As if it were rigid in that shear."""
    rigid = dict(STIFF, **{code: 1e9 * STIFF[code] for code in missing.split()})
    want_tip, want = _bent_column(name, 3, CODES[3], rigid)
    codes = [c for c in CODES[3] if c not in missing.split()]
    tip, forces = _bent_column(name, 3, codes)
    _equal(tip, want_tip, rel=1e-7)
    for code in codes:
        _equal(forces[code], want[code], rel=1e-7)


REFUSED = {
    "another order": (2, ["P Mz Vy", "P Vy Mz"], "same forces in the same order"),
    "one without shear": (2, ["P Mz Vy", "P Mz"], "same forces in the same order"),
    "no moment": (2, ["P Vy", "P Vy"], "has no Mz"),
    "no axial force": (3, ["Mz My T", "Mz My T"], "has no P"),
    "no torque": (3, ["P Mz My", "P Mz My"], "has no T"),
    "3-D, another order": (3, ["P Mz My T", "P My Mz T"], "same forces in the same order"),
}


@pytest.mark.parametrize("case", REFUSED)
@pytest.mark.parametrize("name", BEAMS)
def test_sections_that_do_not_fit_are_refused(name, case, capfd):
    ndm, sections, message = REFUSED[case]
    _model(name, ndm, (CLAMP2, FREE2) if ndm == 2 else (CLAMP3, FREE3), lambda: _aggregate(CODES[ndm]))
    for tag, codes in enumerate(sections, 2):
        _aggregate(codes.split(), tag=tag)
    ops.beamIntegration("UserDefined", 2, 2, 2, 3, 0.0, 1.0, 0.5, 0.5)
    with pytest.raises(Exception):
        ops.element(name, 2, 0, 1, 1, 2)
    assert message in capfd.readouterr().err
    assert ops.getEleTags() in (1, [1], (1,))


# --------------------------------------------------------------------------
# DDM in 3-D, by central differences
# --------------------------------------------------------------------------
PARAMETERS = {"E": ("e", E, 1e-4), "G": ("g", G, 1e-4), "Iy": ("iy", IY, 1e-4), "A": ("area", A, 1e-4)}


def _column(name, load, ddm=False, fixity=FREE3, intensity=None, transverse=None, tip=15.0, **section):
    _model(name, 3, (CLAMP3, fixity), lambda: _elastic(**section))
    ops.load(1, -0.3 * EULER / 4, tip, -9.0, 2.0, 6.0, 8.0)
    if load:
        values = list(LOADS[load])
        values[1] = 10.0 * values[1] if intensity is None else intensity
        values[2] = 10.0 * values[2] if transverse is None else transverse
        _load(values)
    _analysis(0.5, tol=1e-8, ddm=ddm)


def _read():
    return np.append(ops.nodeDisp(1), _sections()[1])


def _read_ddm(parameter=1):
    return np.append([ops.sensNodeDisp(1, dof, parameter) for dof in range(1, 7)],
                     [ops.sensSectionForce(1, 2, k, parameter)[0] for k in range(1, 7)])


def _check_ddm(run, value, step, rel=1e-5):
    got = run(value, True)
    reading = run(value, False)
    want = (run(value + step, False) - run(value - step, False)) / (2 * step)
    felt = []
    for kind in (slice(0, 3), slice(3, 6), slice(6, 12)):         # displacements, rotations, section forces
        scale = np.abs(reading[kind]).max() / abs(value)
        felt.append(np.abs(want[kind]).max() / scale)
        _equal(got[kind], want[kind], rel=rel, scale=scale)
    assert max(felt) > 1e-3


@pytest.mark.parametrize("parameter", PARAMETERS)
@pytest.mark.parametrize("load", [None, *LOADS])
@pytest.mark.parametrize("name", BEAMS)
def test_3d_ddm_of_the_section(name, load, parameter, capfd):
    key, value, step = PARAMETERS[parameter]

    def run(value, ddm):
        _column(name, load, ddm=ddm, **{key: value})
        if ddm:
            ops.parameter(1, "element", 1, parameter)
        assert ops.analyze(2) == 0
        return _read_ddm() if ddm else _read()

    _check_ddm(run, value, step * value)
    assert "WARNING" not in capfd.readouterr().err


@pytest.mark.parametrize("quantity", ["wya", "wza", "wxa", "wyb", "wzb", "aOverL", "bOverL"])
@pytest.mark.parametrize("fixity", [(0, 1, 1, 1, 0, 0), FREE3], ids=["propped", "cantilever"])
@pytest.mark.parametrize("name", BEAMS)
def test_3d_ddm_of_a_member_load(name, fixity, quantity, capfd):
    """Propped: the forces of an indeterminate member change. Cantilever: the free end feels the end forces of the load.
    In 3-D only the partial load has parameters."""
    # -beamUniform wy wz wx a b wy wz wx
    names = ["", "wya", "wza", "wxa", "aOverL", "bOverL", "wyb", "wzb", "wxb"]
    base = ["-beamUniform", -100.0, 60.0, 40.0, 0.23, 0.71, -30.0, 80.0, 70.0]

    def run(value, ddm):
        load = list(base)
        load[names.index(quantity)] = value
        _column(name, None, ddm=ddm, fixity=fixity)
        _load(load)
        if ddm:
            ops.parameter(1, "loadPattern", 1, "elementLoad", 1, quantity)
        assert ops.analyze(2) == 0
        return _read_ddm() if ddm else _read()

    value = base[names.index(quantity)]
    step = 1e-4 if "Over" in quantity else 1e-2 * abs(value)
    got = run(value, True)
    want = (run(value + step, False) - run(value - step, False)) / (2 * step)
    assert np.abs(want[6:]).max() > 1e-3
    _equal(got[:6], want[:6], rel=1e-5)
    _equal(got[6:], want[6:], rel=1e-5)
    assert "WARNING" not in capfd.readouterr().err


@pytest.mark.parametrize("parameter", ["lpI", "lpJ"])
@pytest.mark.parametrize("load", [None, *LOADS])
@pytest.mark.parametrize("name", BEAMS)
def test_3d_ddm_of_the_hinge_length(name, load, parameter):
    """It moves the sections and changes their weights, and so the forces of the load at the sections."""
    def run(value, ddm):
        _column(name, None, ddm=ddm, fixity=(0, 1, 1, 1, 0, 0))
        ops.remove("ele", 1)
        lengths = dict({"lpI": 0.1 * L, "lpJ": 0.08 * L}, **{parameter: value})
        ops.beamIntegration("HingeRadau", 2, 1, lengths["lpI"], 1, lengths["lpJ"], 1)
        ops.element(name, 1, 0, 1, 1, 2, *TIGHT)
        if load:
            _load((LOADS[load][0], *(10.0 * v for v in LOADS[load][1:3]), *LOADS[load][3:]))
        if ddm:
            ops.parameter(1, "element", 1, "integration", parameter)
        assert ops.analyze(2) == 0
        return np.array([ops.sensNodeDisp(1, dof, 1) for dof in range(1, 7)] if ddm else ops.nodeDisp(1))

    value = {"lpI": 0.1 * L, "lpJ": 0.08 * L}[parameter]
    got = run(value, True)
    want = (run(value + 1e-5, False) - run(value - 1e-5, False)) / 2e-5
    assert np.abs(want[3:]).max() > 5e-8
    _equal(got[:3], want[:3], rel=1e-5, scale=np.abs(ops.nodeDisp(1)[:3]).max() / value)
    _equal(got[3:], want[3:], rel=1e-5)


@pytest.mark.parametrize("name", BEAMS)
def test_3d_ddm_of_a_nodal_load(name):
    def run(value, ddm):
        _column(name, "uniform", ddm=ddm, tip=value)
        if ddm:
            ops.parameter(1, "loadPattern", 1, "loadAtNode", 1, 2)
        assert ops.analyze(2) == 0
        return _read_ddm() if ddm else _read()

    got = run(15.0, True)
    want = (run(15.1, False) - run(14.9, False)) / 0.2
    _equal(got[:6], want[:6], rel=1e-5)
    _equal(got[6:], want[6:], rel=1e-5)


# axial force, the load in z, what is exact, whether the element warns
FIBRES = {"one plane": (-400.0, 0.0, slice(0, 6), 0), "two planes": (0.0, 200.0, slice(1, 6), 1),
          "two planes, axial force": (-400.0, 200.0, None, 1)}


@pytest.mark.parametrize("case", FIBRES)
@pytest.mark.parametrize("name", BEAMS)
def test_3d_ddm_with_fibres_that_yield(name, case, capfd):
    """In one plane loaded and then loaded the other way: the history of the fibres has sensitivities of its own.

    With bending in two planes the two moments of a yielding section act on each other. The stiffness of the element
    leaves that out of the shortening by bending, and with an axial force out of the bending too. The sensitivity is
    solved with that stiffness, so it is off as well, and the element says so."""
    axial, transverse, exact, warned = FIBRES[case]
    fy, steps = 3.0e5, 10

    def run(value, ddm):
        _model(name, 3, (CLAMP3, FREE3), lambda: _fibres(value))
        ops.timeSeries("Path", 2, "-time", 0.0, 1.0, 3.0, "-values", 0.0, 1.0, -1.0)
        ops.pattern("Plain", 2, 2)
        ops.load(1, axial, 300.0, transverse, 5.0, 0.0, 0.0)
        _load(("-beamUniform", 30.0, 0.1 * transverse, 0.0))
        _analysis(1.0 / steps, tol=1e-7, ddm=ddm)
        if ddm:
            ops.parameter(1, "element", 1, "section", 1, "material", 1, "Fy")
            for k in range(2, 6):
                ops.addToParameter(1, "element", 1, "section", k, "material", 1, "Fy")
        assert ops.analyze(steps if transverse else 3 * steps - 1) == 0
        return np.array([ops.sensNodeDisp(1, d, 1) for d in range(1, 7)] if ddm else ops.nodeDisp(1))

    got = run(fy, True)
    warnings = capfd.readouterr().err.count("WARNING sensitivity: the stiffness of forceBeamColumnCBDI/CSBDI 1")
    want = (run(fy * (1 + 1e-5), False) - run(fy * (1 - 1e-5), False)) / (2e-5 * fy)
    assert abs(want[1]) > 0.1 * abs(run(fy, False)[1]) / fy, "the member has to yield"
    if exact:
        for kind in ([0], [1, 2], [3, 4, 5])[exact.start:]:
            _equal(got[kind], want[kind], rel=1e-5)
    else:
        _equal(got[1:], want[1:], rel=1e-2)
    assert warnings == warned


@pytest.mark.parametrize("name", BEAMS)
def test_3d_ddm_of_a_node_coordinate_warns(name, capfd):
    """No transformation in 3-D has the derivative of the length."""
    _column(name, None, ddm=True)
    ops.parameter(1, "node", 1, "coord", 1)
    capfd.readouterr()
    assert ops.analyze(2) == 0
    err = capfd.readouterr().err
    assert err.count("leaves out the coordinates of its nodes") == 1


# --------------------------------------------------------------------------
# remove loadPattern
# --------------------------------------------------------------------------
@pytest.mark.parametrize("ndm", [2, 3])
@pytest.mark.parametrize("name", BEAMS)
def test_no_forces_after_the_load_pattern_is_removed(name, ndm):
    """The nodes do not move: both ends are clamped. The spring gives the analysis an equation."""
    clamp = CLAMP2 if ndm == 2 else CLAMP3
    _model(name, ndm, (clamp, clamp), lambda: _aggregate(CODES[ndm]))
    for node, fixity in ((90, clamp), (91, [0] + clamp[1:])):
        ops.node(node, node - 90.0, 9.0, *([0.0] * (ndm - 2)))
        ops.fix(node, *fixity)
    ops.uniaxialMaterial("Elastic", 90, 1.0)
    ops.element("truss", 90, 90, 91, 1.0, 90)
    _load(("-beamUniform", -10.0, 4.0) if ndm == 2 else ("-beamUniform", -10.0, 6.0, 4.0))
    _analysis()
    assert ops.analyze(1) == 0
    loaded = np.abs(_sections()).max()
    assert loaded > 1.0
    ops.remove("loadPattern", 1)
    assert ops.analyze(1) == 0
    assert np.abs(_sections()).max() < 1e-9 * loaded
    assert np.abs(ops.eleForce(1)).max() < 1e-9 * loaded


# --------------------------------------------------------------------------
# save and restore
# --------------------------------------------------------------------------
def _saved_column(name, ndm, path, codes=None, load=True):
    """Two steps, saved after the first. Returns both states."""
    _model(name, ndm, (CLAMP2, FREE2) if ndm == 2 else (CLAMP3, FREE3), lambda: _aggregate(codes or CODES[ndm]))
    ops.load(1, *((-0.1 * EULER, 10.0, 2.0) if ndm == 2 else (-0.1 * EULER, 10.0, -6.0, 1.0, 1.5, 2.0)))
    if load:
        _load(("-beamUniform", -8.0, 3.0) if ndm == 2 else ("-beamUniform", -8.0, 5.0, 3.0))
    _analysis(0.5, tol=1e-7)
    assert ops.analyze(1) == 0
    first = _state()
    ops.database("File", str(path))
    ops.save(1)
    assert ops.analyze(1) == 0
    return first, _state()


def _state():
    return np.concatenate([np.array(ops.nodeDisp(1)) * 1e4, _sections().ravel()])


@pytest.mark.parametrize("empty", [False, True], ids=["in place", "empty domain"])
@pytest.mark.parametrize("ndm", [2, 3])
@pytest.mark.parametrize("name", BEAMS)
def test_restore(name, ndm, empty, tmp_path):
    first, second = _saved_column(name, ndm, tmp_path / "state")
    assert np.abs(second - first).max() > 0.1 * np.abs(first).max()
    if empty:
        ops.wipe()
        ops.database("File", str(tmp_path / "state"))
    ops.restore(1)
    _equal(_state(), first, rel=1e-9)
    if empty:
        ops.wipeAnalysis()
        _analysis(0.5, tol=1e-7)
    assert ops.analyze(1) == 0
    _equal(_state(), second, rel=1e-7)


def _as_an_older_build(path, ndm, elements=((1, 0, 1, 5),)):
    """Takes out what older builds did not write in the data of the element: in 3-D all the flags, in 2-D all but the
    one for a member under a load (#1695). The file has a header and the records of 11 integers, each after its
    database tag. That of an element begins with its tag, its nodes and its 5 sections."""
    file = path.parent / (path.name + ".IDs.11.1")
    data = np.frombuffer(file.read_bytes(), dtype=np.int32).copy()
    records = data[1:].reshape(-1, 12)
    for element in elements:
        mine = [r for r in records if tuple(r[1:5]) == element]
        assert len(mine) == 1 and mine[0][11] & 4
        mine[0][11] &= 1 if ndm == 2 else 0
    file.write_bytes(data.tobytes())


@pytest.mark.parametrize("built", [False, True], ids=["empty domain", "model built first"])
@pytest.mark.parametrize("load", [False, True], ids=["nodal loads", "member load"])
@pytest.mark.parametrize("ndm", [2, 3])
@pytest.mark.parametrize("name", BEAMS)
def test_a_database_of_an_older_build(name, ndm, load, built, tmp_path, capfd):
    """It does not say if the element is CBDI or CSBDI: refused with shear in the section, without shear the two are the
    same. In 3-D it does not say either that the member was under a load: the section forces must be the saved ones. A
    model that the script built before `restore` changes nothing, because the domain is made again from the database."""
    def reopen(path, codes):
        _as_an_older_build(path, ndm)
        ops.wipe()
        if built:
            _model(name, ndm, (CLAMP2, FREE2) if ndm == 2 else (CLAMP3, FREE3), lambda: _aggregate(codes))
        ops.database("File", str(path))
        capfd.readouterr()

    path = tmp_path / "shear"
    _saved_column(name, ndm, path, load=load)
    reopen(path, CODES[ndm])
    try:
        ops.restore(1)
    except Exception:
        pass
    assert "this database is of an older build" in capfd.readouterr().err
    assert not ops.getEleTags()

    codes = [c for c in CODES[ndm] if c[0] != "V"]
    path = tmp_path / "bending"
    first, second = _saved_column(name, ndm, path, codes, load=load)
    reopen(path, codes)
    ops.restore(1)
    _equal(_state(), first, rel=1e-9)
    ops.wipeAnalysis()
    _analysis(0.5, tol=1e-7)
    assert ops.analyze(1) == 0
    _equal(_state(), second, rel=1e-7)


def _bending(ndm):
    return lambda: _aggregate([c for c in CODES[ndm] if c[0] != "V"])


def _without_a_step(name, ndm, load):
    _model(name, ndm, (CLAMP2, FREE2) if ndm == 2 else (CLAMP3, FREE3), _bending(ndm))
    ops.load(1, *((-0.1 * EULER, 10.0, 2.0) if ndm == 2 else (-0.1 * EULER, 10.0, -6.0, 1.0, 1.5, 2.0)))
    if load:
        _load(("-beamUniform", -8.0, 3.0) if ndm == 2 else ("-beamUniform", -8.0, 5.0, 3.0))


@pytest.mark.parametrize("algorithm", ["Newton", "Linear"])
@pytest.mark.parametrize("load", [False, True], ids=["nodal loads", "member load"])
@pytest.mark.parametrize("failed", [False, True], ids=["before the first step", "after a failed first step"])
@pytest.mark.parametrize("record", ["2-D in place", "2-D", "3-D in place", "3-D", "3-D of an older build"])
@pytest.mark.parametrize("name", BEAMS)
def test_restore_of_a_record_without_a_step(name, record, failed, load, algorithm, tmp_path):
    """No step was committed, so the record has no stiffness. The element has to make it at `restore`."""
    ndm = int(record[0])
    _without_a_step(name, ndm, load)
    _analysis(0.5, tol=1e-7, algorithm=algorithm)
    assert ops.analyze(1) == 0
    want = _state()

    _without_a_step(name, ndm, load)
    if failed:
        _analysis(0.5)
        ops.test("NormUnbalance", 1e-30, 1, 0)
        assert ops.analyze(1) != 0
        ops.wipeAnalysis()
    path = tmp_path / "state"
    ops.database("File", str(path))
    ops.save(1)
    if "older" in record:
        _as_an_older_build(path, ndm)
    if "in place" not in record:
        ops.wipe()
        ops.database("File", str(path))
    ops.restore(1)
    _analysis(0.5, tol=1e-7, algorithm=algorithm)
    assert ops.analyze(1) == 0
    _equal(_state(), want, rel=1e-9)


@pytest.mark.parametrize("algorithm", ["Newton", "Linear"])
@pytest.mark.parametrize("older", [False, True], ids=["this build", "older build"])
@pytest.mark.parametrize("name", BEAMS)
def test_restore_after_a_member_was_added(name, older, algorithm, tmp_path):
    """The member that is there has a committed step, the new one has none. With `algorithm Linear` an element without
    stiffness gave a wrong answer without a message."""
    def run(path=None):
        _without_a_step(name, 3, True)
        _analysis(0.5, tol=1e-7, algorithm=algorithm)
        assert ops.analyze(1) == 0
        ops.node(2, 2 * L, 0.0, 0.0)
        ops.element(name, 2, 1, 2, 1, 1, *TIGHT)
        ops.load(2, 0.0, 3.0, -2.0, 0.0, 0.0, 0.0)
        ops.wipeAnalysis()
        if path:
            ops.database("File", str(path))
            ops.save(1)
            if older:
                _as_an_older_build(path, 3, ((1, 0, 1, 5), (2, 1, 2, 5)))
            ops.wipe()
            ops.database("File", str(path))
            ops.restore(1)
        _analysis(0.5, tol=1e-7, algorithm=algorithm)
        assert ops.analyze(1) == 0
        return np.concatenate([_state(), np.array(ops.nodeDisp(2)) * 1e4])

    _equal(run(tmp_path / "state"), run(), rel=1e-9)


# --------------------------------------------------------------------------
# classic Tcl: -iter
# --------------------------------------------------------------------------
TCL = """
foreach name {forceBeamColumnCBDI forceBeamColumnCSBDI} {
  foreach {kind args} {once {5 1 1 -iter 1 1e-30} often {5 1 1 -iter 100 1e-22}
                       once-rule {1 Lobatto 1 5 -iter 1 1e-30} often-rule {1 Lobatto 1 5 -iter 100 1e-22}} {
    wipe
    model basic -ndm 2 -ndf 3
    node 0 0.0 0.0
    node 1 3.0 0.0
    fix 0 1 1 1
    section Elastic 1 2.0e8 0.09 6.75e-4
    geomTransf Linear 1
    element $name 1 0 1 {*}$args
    pattern Plain 1 Linear { load 1 -2.0e4 400.0 0.0 }
    constraints Plain
    numberer Plain
    system FullGeneral
    test NormUnbalance 1e9 50
    algorithm Linear
    integrator LoadControl 1.0
    analysis Static
    set ok [analyze 2]
    puts "WP1698 $name $kind $ok [nodeDisp 1 2]"
  }
}
"""


@pytest.mark.skipif(tcl_exe() is None, reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
def test_classic_tcl_passes_iter_on(tmp_path):
    """After one iteration the element is not where it is after many: as in Python."""
    want = {}
    for name in BEAMS:
        for kind, options in (("once", ("-iter", 1, 1e-30)), ("often", ("-iter", 100, 1e-22))):
            _model(name, 2, (CLAMP2, FREE2), lambda: ops.section("Elastic", 1, E, A, IZ), options=options)
            ops.load(1, -2.0e4, 400.0, 0.0)
            _analysis(1.0, tol=1e9, algorithm="Linear")
            assert ops.analyze(2) == 0
            want[name, kind] = ops.nodeDisp(1, 2)
        assert abs(want[name, "once"] / want[name, "often"] - 1) > 1e-6

    deck = tmp_path / "deck.tcl"
    deck.write_text(TCL, encoding="utf-8")
    proc = subprocess.run([tcl_exe(), str(deck)], capture_output=True, text=True, timeout=120, cwd=str(REPO),
                          env=dict(os.environ, LADRUNO_OPENSEES_QUIET="1"), stdin=subprocess.DEVNULL)
    out = proc.stdout + proc.stderr
    rows = {tuple(r[1:3]): r[3:] for r in (line.split() for line in out.splitlines() if line.startswith("WP1698"))}
    assert len(rows) == 8, out[-4000:]
    for (name, kind), (ok, tip) in rows.items():
        assert ok == "0"
        assert float(tip) == pytest.approx(want[name, kind.split("-")[0]], rel=1e-9)
