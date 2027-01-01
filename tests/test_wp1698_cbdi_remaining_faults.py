"""forceBeamColumnCBDI and forceBeamColumnCSBDI in 2-D and 3-D: the faults that were left next to #1695 (#1698).

Section shear under a member load (3-D) and with an axial force, the order of the forces in a section, the DDM in 3-D,
the forces that stayed after `remove loadPattern`, save and restore, and `-iter` in classic Tcl.

Oracles: statics; the closed form of a beam-column with shear (Engesser); the same member with its section written in
another order; central differences.

Signs: My = -(moment of the z load), as in forceBeamColumn, and V = -dM/dx in both planes, the opposite of forceBeamColumn.
"""
import numpy as np
import pytest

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
