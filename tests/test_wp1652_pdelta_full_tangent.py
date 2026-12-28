"""#1652: `geomTransf PDelta ... -fullTangent` gives the whole derivative of the P-Delta force.

The transformation puts the shear N*D/L on the two ends (N the axial force of the basic system, D the relative
transverse displacement). Its derivative is (N/L) dD + (D/L) dN. The tangent has the first part only, so at a lean it
misses EA/L*D/L in the row of the shear and the column of the axial displacement. The second part has no transpose:
the whole derivative is UNSYMMETRIC, which is why it is an option and not the default.

The answers here do not come from a stiffness matrix: central differences of the forces that the element gives, a
number worked out by hand, and the balance of a mode on the joints from forces alone.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np
import pytest

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS))
import ladruno_restore_harness as H                                                               # noqa: E402
from _testbed import ops                                                                          # noqa: E402

pytestmark = pytest.mark.zone_a

ME = "test_wp1652_pdelta_full_tangent"
FULL = "-fullTangent"
E, A, G, J, IY, IZ = 2.0e5, 0.04, 8.0e4, 2.2e-4, 1.3e-4, 2.1e-4


# --------------------------------------------------------------------------- #
#  One member with every displacement given                                   #
# --------------------------------------------------------------------------- #

def _member(ndm, element, full, ends, offsets=None, load=False, transf="PDelta", moved=None):
    ndf = 3 if ndm == 2 else 6
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", ndf)
    for n, x in enumerate(ends, 1):
        ops.node(n, *x)
    if moved is not None:                       # the member is put in after its node has moved
        for d, v in enumerate(moved, 1):
            ops.setNodeDisp(2, d, v, "-commit")
    ops.geomTransf(transf, 1, *(() if ndm == 2 else (0.3, -1.0, 0.2)),
                   *(() if offsets is None else ("-jntOffset", *offsets)), *([FULL] if full else []))
    if element == "elasticBeamColumn":
        ops.element(element, 1, 1, 2, *((A, E, IZ) if ndm == 2 else (A, E, G, J, IY, IZ)), 1)
    else:
        # not symmetric about the axis, and past yield: N and M are coupled in the basic stiffness
        ops.uniaxialMaterial("Steel01", 1, 250.0, E, 0.03)
        ops.uniaxialMaterial("Elastic", 2, 0.4 * E)
        ops.section("Fiber", 1, *(() if ndm == 2 else ("-GJ", G * J)))
        ops.patch("rect", 1, 8, 6 if ndm == 3 else 1, -0.1, -0.1, 0.1, 0.1)
        ops.layer("straight", 2, 3, 1.0e-3, 0.08, -0.08, 0.08, 0.08)
        ops.beamIntegration("Lobatto", 1, 1, 4)
        ops.element(element, 1, 1, 2, 1, 1, *(("-iter", 100, 1.0e-14) if element == "forceBeamColumn" else ()))
    ops.timeSeries("Constant", 9)
    ops.pattern("Plain", 9, 9)
    if load:
        ops.eleLoad("-ele", 1, "-type", "-beamUniform", *((-1.7, 0.9) if ndm == 2 else (-1.7, 0.6, 0.9)))
    return ndf


def _given(u, *args, **kw):
    """Force and stiffness of the member when its nodes are given the displacements u."""
    ndf = _member(*args, **kw)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for k, v in enumerate(u):
        ops.sp(1 + k // ndf, 1 + k % ndf, float(v))
    ops.constraints("Lagrange")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-12, 30, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    f = np.array(ops.eleForce(1))
    n = 2 * ndf
    a = np.array(ops.printA("-ret"))
    m = int(round(len(a) ** 0.5))
    return f, a.reshape(m, m).T[:n, :n]


def _differences(u, h, *args, **kw):
    n = len(u)
    out = np.zeros((n, n))
    for k in range(n):
        up, um = np.array(u), np.array(u)
        up[k] += h
        um[k] -= h
        out[:, k] = (_given(up, *args, **kw)[0] - _given(um, *args, **kw)[0]) / (2.0 * h)
    return out


ENDS = {"upright": {2: ((0.0, 0.0), (0.0, 2.5)), 3: ((0.0, 0.0, 0.0), (0.0, 0.0, 2.5))},
        "inclined": {2: ((0.4, -0.2), (1.9, 1.8)), 3: ((0.4, -0.2, 0.1), (1.9, 0.7, 1.7))}}
OFFSETS = {2: (0.05, 0.15, -0.08, -0.12), 3: (0.05, 0.15, 0.1, -0.08, 0.06, -0.12)}
U = {2: (0.004, -0.003, 0.006, 0.062, 0.002, -0.009),
     3: (0.004, -0.003, 0.006, 0.004, -0.007, 0.003, 0.066, -0.043, 0.005, -0.006, 0.008, 0.011)}
ELEMENTS = ["elasticBeamColumn", "forceBeamColumn", "dispBeamColumn"]


@pytest.mark.parametrize("offsets,load", [(False, False), (True, False), (True, True)],
                         ids=["plain", "offsets", "offsets and span load"])
@pytest.mark.parametrize("axis", list(ENDS))
@pytest.mark.parametrize("ndm", [2, 3])
@pytest.mark.parametrize("element", ELEMENTS)
def test_the_tangent_is_the_derivative_of_the_force(element, ndm, axis, offsets, load):
    kw = dict(offsets=OFFSETS[ndm] if offsets else None, load=load)
    case = lambda full: (ndm, element, full, ENDS[axis][ndm])                                     # noqa: E731
    f0, k0 = _given(U[ndm], *case(False), **kw)
    f1, k1 = _given(U[ndm], *case(True), **kw)
    want = _differences(U[ndm], 1.0e-6, *case(False), **kw)
    unit = E * A / 2.5
    assert abs(f1 - f0).max() <= 1.0e-12 * abs(f0).max(), "the option changed the force"
    off0, off1 = abs(k0 - want).max() / unit, abs(k1 - want).max() / unit
    assert off0 > 3.0e-4, "the default has no gap here: the test shows nothing (%.1e)" % off0
    assert off1 < 1.0e-8, "with the option the tangent is off by %.1e, without it by %.1e" % (off1, off0)


@pytest.mark.parametrize("ndm", [2, 3])
def test_a_member_put_in_after_its_node_has_moved(ndm):
    """The lean counts from the displacement at which the member was made."""
    ends, moved = ENDS["inclined"][ndm], [0.5 * v for v in U[ndm][len(U[ndm]) // 2:]]
    case = lambda full: (ndm, "elasticBeamColumn", full, ends)                                    # noqa: E731
    want = _differences(U[ndm], 1.0e-6, *case(False), moved=moved)
    k0, k1 = (_given(U[ndm], *case(full), moved=moved)[1] for full in (False, True))
    assert abs(k0 - want).max() > 1.0e-3 * E * A / 2.5
    assert abs(k1 - want).max() < 1.0e-8 * E * A / 2.5


@pytest.mark.parametrize("ndm", [2, 3])
def test_the_missing_term_by_hand(ndm):
    """An upright column, its top 0.05 to the side: pulled up by dv, it pulls the top back with (EA/L dv) (0.05/L)."""
    length, d, n = 2.5, 0.05, 3 if ndm == 2 else 6
    u = np.zeros(2 * n)
    u[n] = d
    k0, k1 = (_given(u, ndm, "elasticBeamColumn", full, ENDS["upright"][ndm])[1] for full in (False, True))
    up = ndm - 1                                      # the global direction of the axis
    want = np.zeros((2 * n, 2 * n))
    term = E * A / length * d / length
    want[n, n + up] = want[0, up] = term
    want[0, n + up] = want[n, up] = -term
    assert abs(k1 - k0 - want).max() < 1.0e-9 * E * A / length
    assert abs(k0 - k0.T).max() < 1.0e-9 * E * A / length


@pytest.mark.parametrize("ndm", [2, 3])
def test_a_member_that_does_not_lean_has_the_same_matrix(ndm):
    n = 3 if ndm == 2 else 6
    u = np.zeros(2 * n)
    u[n + ndm - 1] = -0.004                           # shortened only
    k0, k1 = (_given(u, ndm, "elasticBeamColumn", full, ENDS["upright"][ndm])[1] for full in (False, True))
    assert abs(k1 - k0).max() <= 1.0e-14 * abs(k0).max()


# --------------------------------------------------------------------------- #
#  Frames                                                                     #
# --------------------------------------------------------------------------- #

PORTAL = (3, 4)                 # the nodes of the beam
MASS = (60.0, 60.0, 1.0)


def _portal(full, side=150.0, down=-600.0, unit=1.0, system=("FullGeneral",), algorithm="Newton", steps=1,
            tol=1.0e-13, analyze=True, name=ops):
    """A portal with a leaning top. `unit` 1: kN and m; 1000: N and mm (stiffness of the same frame)."""
    o, m, k = name, unit, unit
    o.wipe()
    o.model("basic", "-ndm", 2, "-ndf", 3)
    o.geomTransf("PDelta", 1, *([FULL] if full else []))
    o.geomTransf("Linear", 2)
    for n, x, y in ((1, 0.0, 0.0), (2, 6.0, 0.0), (3, 0.0, 3.5), (4, 6.0, 3.5)):
        o.node(n, x * m, y * m)
    o.fix(1, 1, 1, 1)
    o.fix(2, 1, 1, 1)
    e = 3.0e7 * k / m ** 2
    for tag, i, j, a, iz, t in ((1, 1, 3, 0.16, 2.1e-3, 1), (2, 2, 4, 0.16, 2.1e-3, 1), (3, 3, 4, 0.24, 7.0e-3, 2)):
        o.element("elasticBeamColumn", tag, i, j, a * m ** 2, e, iz * m ** 4, t)
    for n in PORTAL:
        o.mass(n, *MASS)
    o.timeSeries("Linear", 1)
    o.pattern("Plain", 1, 1)
    for n in PORTAL:
        o.load(n, side * k, down * k, 0.0)
    o.constraints("Plain")
    o.numberer("Plain")
    o.system(*system)
    o.test("NormDispIncr", tol * m, 60, 0)
    o.algorithm(algorithm)
    o.integrator("LoadControl", 1.0 / steps)
    o.analysis("Static")
    if analyze:
        assert o.analyze(steps) == 0
        return [o.nodeDisp(n, d) for n in PORTAL for d in (1, 2, 3)]


def _strut(full, load, system=("UmfPack",)):
    """Two flat members that meet in a loaded joint: what moves the end of one sideways stretches the other."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.geomTransf("PDelta", 1, *([FULL] if full else []))
    for n, x, y in ((1, 0.0, 0.0), (2, 3.0, 0.3), (3, 6.0, 0.0)):
        ops.node(n, x, y)
    ops.fix(1, 1, 1, 1)
    ops.fix(3, 1, 1, 1)
    for tag, i, j in ((1, 1, 2), (2, 2, 3)):
        ops.element("elasticBeamColumn", tag, i, j, 1.5e-3, 2.0e8, 2.2e-6, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, load, 0.0)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system(*system)
    ops.test("NormDispIncr", 1.0e-12, 60, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    return np.array(ops.nodeDisp(2)), [x for x in ops.testNorms() if x > 0.0]


@pytest.mark.parametrize("load", [50.0, 300.0, -40.0])
def test_newton_becomes_quadratic_and_ends_in_the_same_state(load):
    (u0, slow), (u1, fast) = _strut(False, load), _strut(True, load)
    assert abs(u1 - u0).max() < 1.0e-11
    assert len(slow) >= 9 and len(fast) <= 6, (slow, fast)
    # without the option each step takes the same factor off; with it the digits double: norm(k+1) < C norm(k)^2
    c = [b / a ** 2 for a, b in zip(fast, fast[1:]) if b > 1.0e-13]
    assert max(c) < 20.0 * min(c), fast


def test_a_portal_ends_in_the_same_state():
    """Upright columns: their axial forces hardly change after the first iteration, so there is little to gain."""
    u0 = np.array(_portal(False))
    it0 = ops.testIter()
    u1 = np.array(_portal(True))
    assert u0[0] / 3.5 > 0.002
    assert abs(u1 - u0).max() < 1.0e-12
    assert ops.testIter() <= it0


def _forces(u):
    """The internal forces on the joints of the beam for given displacements, from the elements alone."""
    _portal(False, analyze=False)
    ops.remove("loadPattern", 1)
    ops.pattern("Plain", 1, 1)
    for k, v in enumerate(u):
        ops.sp(PORTAL[k // 3], 1 + k % 3, float(v))
    ops.wipeAnalysis()
    ops.constraints("Lagrange")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-13, 30, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    f = np.zeros(6)
    for ele in (1, 2, 3):
        q = ops.eleForce(ele)
        for end, n in enumerate(ops.eleNodes(ele)):
            if n in PORTAL:
                f[3 * PORTAL.index(n):][:3] += q[3 * end:][:3]
    return f


def _mode_out_of_balance(full):
    u = np.array(_portal(full))
    lam = ops.eigen("-fullGenLapack", 1)[0]
    phi = np.array([ops.nodeEigenvector(n, 1, d) for n in PORTAL for d in (1, 2, 3)])
    h = 1.0e-4 / abs(phi).max()
    left = (_forces(u + h * phi) - _forces(u - h * phi)) / (2.0 * h)
    right = lam * np.array(MASS * 2) * phi
    return abs(left - right).max() / abs(right).max()


def test_a_mode_of_a_leaning_portal_is_in_balance_on_its_joints():
    without, with_option = _mode_out_of_balance(False), _mode_out_of_balance(True)
    assert without > 1.0e-3
    assert with_option < 1.0e-6, "out of balance by %.1e of the largest force, %.1e without" % (with_option, without)


def _sway_of_a_small_load(full, algorithm, load):
    """The leaning portal, held; then one step with a load on one column. The sway of its top in that step."""
    _portal(full)
    ops.loadConst("-time", 0.0)
    before = ops.nodeDisp(3, 1)
    ops.timeSeries("Linear", 5)
    ops.pattern("Plain", 5, 5)
    ops.load(4, 0.0, load, 0.0)
    ops.algorithm(algorithm)
    assert ops.analyze(1) == 0
    return ops.nodeDisp(3, 1) - before


def test_a_linear_step_from_a_leaning_state_is_right():
    """One solution with the tangent, no iteration: the slope of the curve of equilibrium states."""
    slope = (_sway_of_a_small_load(False, "Newton", 1.0) - _sway_of_a_small_load(False, "Newton", -1.0)) / 2.0
    without, with_option = (_sway_of_a_small_load(full, "Linear", 1.0) / slope - 1.0 for full in (False, True))
    assert abs(without) > 0.1
    assert abs(with_option) < 1.0e-6, (without, with_option)


def _storey(full):
    """Four columns with rigid ends under a rigid floor (constraints Transformation), pushed and twisted."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.geomTransf("PDelta", 1, 1.0, 0.0, 0.0, "-jntOffset", 0.0, 0.0, 0.2, 0.0, 0.0, -0.3, *([FULL] if full else []))
    ops.geomTransf("Linear", 2, 0.0, 0.0, 1.0)
    xy = ((0.0, 0.0), (6.0, 0.0), (6.0, 5.0), (0.0, 5.0))
    for k, (x, y) in enumerate(xy, 1):
        ops.node(k, x, y, 0.0)
        ops.node(10 + k, x, y, 3.5)
        ops.fix(k, 1, 1, 1, 1, 1, 1)
        ops.element("elasticBeamColumn", k, k, 10 + k, 0.16, 3.0e7, 1.25e7, 3.6e-3, 2.1e-3, 2.1e-3, 1)
    for k in range(1, 5):
        ops.element("elasticBeamColumn", 10 + k, 10 + k, 11 + k % 4, 0.24, 3.0e7, 1.25e7, 4.0e-3, 3.2e-3, 7.2e-3, 2)
    ops.node(20, 3.0, 2.5, 3.5)
    ops.fix(20, 0, 0, 1, 1, 1, 0)
    ops.rigidDiaphragm(3, 20, 11, 12, 13, 14)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(20, 500.0, 300.0, 0.0, 0.0, 0.0, 900.0)
    for k in range(11, 15):
        ops.load(k, 0.0, 0.0, -900.0, 0.0, 0.0, 0.0)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormDispIncr", 1.0e-13, 60, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    return np.array([ops.nodeDisp(n, d) for n in (11, 12, 13, 14, 20) for d in range(1, 7)]), ops.testIter()


def test_a_storey_with_a_rigid_floor():
    (u0, it0), (u1, it1) = _storey(False), _storey(True)
    assert abs(u0).max() / 3.5 > 0.002
    assert abs(u1 - u0).max() < 1.0e-11
    assert it1 <= it0


# --------------------------------------------------------------------------- #
#  The command                                                                #
# --------------------------------------------------------------------------- #

def _takes(ndm, *args):
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", 3 if ndm == 2 else 6)
    try:
        ops.geomTransf(*args)
        return 1 in ops.getCrdTransfTags()
    except Exception:
        return False


@pytest.mark.parametrize("ndm", [2, 3])
def test_who_takes_the_option(ndm):
    vec, off = (() if ndm == 2 else (1.0, 0.0, 0.0)), ("-jntOffset", *OFFSETS[ndm])
    assert _takes(ndm, "PDelta", 1, *vec)
    assert _takes(ndm, "PDelta", 1, *vec, FULL)
    assert _takes(ndm, "PDelta", 1, *vec, FULL, *off)
    assert _takes(ndm, "PDelta", 1, *vec, *off, FULL)
    for other in ("Linear", "Corotational"):
        assert _takes(ndm, other, 1, *vec, *off)
        assert not _takes(ndm, other, 1, *vec, FULL)
        assert not _takes(ndm, other, 1, *vec, *off, FULL)


SKIPPED = {"short": lambda off: off[:-1], "word": lambda off: ("-fullTangnet",), "empty": lambda off: ("",),
           "word and offsets": lambda off: ("-fullTangnet", *off), "none": lambda off: (), "offsets": lambda off: off}


def deck_skipped(ops, tmp):
    out = {}
    for ndm in (2, 3):
        for how, args in SKIPPED.items():
            ops.wipe()
            ops.model("basic", "-ndm", ndm, "-ndf", 3 if ndm == 2 else 6)
            for n, x in enumerate(ENDS["inclined"][ndm], 1):
                ops.node(n, *x)
            H.mark("%d %s" % (ndm, how))
            ops.geomTransf("PDelta", 1, *(() if ndm == 2 else (0.3, -1.0, 0.2)),
                           *args(("-jntOffset", *OFFSETS[ndm])))
            ops.element("elasticBeamColumn", 1, 1, 2, *((A, E, IZ) if ndm == 2 else (A, E, G, J, IY, IZ)), 1)
            for d, v in enumerate(U[ndm][len(U[ndm]) // 2:], 1):
                ops.setNodeDisp(2, d, v, "-commit")
            out["%d %s" % (ndm, how)] = [float(x) for x in ops.basicStiffness(1)] + [
                float(x) for x in ops.eleResponse(1, "globalForce")]
    H.mark("end")
    return out


def test_words_that_python_skips_are_named_and_the_model_stays(tmp_path):
    """Python always skipped an unknown word and a short -jntOffset. Scripts have them: they run as before."""
    r, text = H.child(ME, "skipped", tmp_path)
    for ndm in (2, 3):
        for how in SKIPPED:
            key, same = "%d %s" % (ndm, how), "offsets" if "offsets" in how else "none"
            assert r[key] == r["%d %s" % (ndm, same)], key
            assert ("SKIPPED" in H.between(text, key)) == (how not in ("none", "offsets")), key
        assert r["%d none" % ndm] != r["%d offsets" % ndm]


def test_numbers_after_a_2d_transformation_are_still_skipped():
    """Scripts give the vector of the 3-D command in 2-D too. That was never an error, and the options count."""
    assert _takes(2, "PDelta", 1, 0.0, 0.0, 1.0)
    assert _takes(2, "PDelta", 1, 0, 0, 1, FULL)


# --------------------------------------------------------------------------- #
#  Print, save and restore                                                    #
# --------------------------------------------------------------------------- #

def _case(ndm, full, tag=1):
    n = 3 if ndm == 2 else 6
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", n)
    ops.geomTransf("PDelta", tag, *(() if ndm == 2 else (1.0, 0.0, 0.0)), "-jntOffset", *OFFSETS[ndm],
                   *([FULL] if full else []))
    for k, x in enumerate(ENDS["upright"][ndm], 1):
        ops.node(k, *x)
    ops.fix(1, *([1] * n))
    ops.element("elasticBeamColumn", 1, 1, 2, *((A, E, IZ) if ndm == 2 else (A, E, G, J, IY, IZ)), tag)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, *((2.0, -20.0, 0.3) if ndm == 2 else (2.0, 1.5, -20.0, 0.0, 0.3, 0.2)))


def _run(steps):
    ops.wipeAnalysis()
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-13, 60, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.25)
    ops.analysis("Static")
    assert ops.analyze(steps) == 0
    return np.array(ops.nodeDisp(2)), np.array(ops.printA("-ret"))


@pytest.mark.parametrize("tag", [1, 0, 7])
@pytest.mark.parametrize("ndm", [2, 3])
def test_the_option_comes_back_from_a_database(ndm, tag, tmp_path):
    got = {}
    for full in (False, True):
        _case(ndm, full, tag)
        _run(3)
        ops.database("File", str(tmp_path / ("db%d" % full)))
        ops.save(1)
        straight = _run(1)
        for way in ("in place", "wipe"):
            if way == "wipe":
                H.fresh(ops, tmp_path / ("db%d" % full), ndm, 3 if ndm == 2 else 6)
            ops.restore(1)
            u, a = _run(1)
            assert abs(u - straight[0]).max() < 1.0e-12
            assert abs(a - straight[1]).max() < 1.0e-9 * abs(a).max(), (full, way)
        got[full] = a
    n = int(round(len(a) ** 0.5))
    skew = {full: abs(m.reshape(n, n) - m.reshape(n, n).T).max() / (E * A / 2.5) for full, m in got.items()}
    assert skew[False] < 1.0e-9 and skew[True] > 1.0e-3, skew


@pytest.mark.parametrize("ndm", [2, 3])
def test_print_tells_the_option(ndm, tmp_path):
    seen = {}
    for full in (False, True):
        _case(ndm, full)
        out = tmp_path / ("m%d.json" % full)
        ops.printModel("-JSON", "-file", str(out))
        ops.wipe()
        transf, = json.loads(out.read_text())["StructuralAnalysisModel"]["properties"]["crdTransformations"]
        seen[full] = transf.get("fullTangent")
    assert seen == {False: None, True: True}


# --------------------------------------------------------------------------- #
#  Solvers that want a symmetric matrix                                       #
# --------------------------------------------------------------------------- #

SYMMETRIC = {"ProfileSPD": ("ProfileSPD",), "BandSPD": ("BandSPD",), "SProfileSPD": ("SProfileSPD",),
             "SparseSYM": ("SparseSYM",), "Pardiso 2": ("Pardiso", "-matrixType", 2),
             "Mumps 2": ("Mumps", "-matrixType", 2)}
GENERAL = {"BandGeneral": ("BandGeneral",), "UmfPack": ("UmfPack",), "SparseGEN": ("SparseGEN",),
           "FullGeneral": ("FullGeneral",)}


def deck_systems(ops, tmp):
    out = {}
    for full in (False, True):
        for unit in (1.0, 1000.0):
            for name, args in {**SYMMETRIC, **GENERAL}.items():
                key = "%s %s %g" % (name, full, unit)
                try:
                    ops.wipe()
                    ops.system(*args)
                except Exception:
                    continue                       # not in this build
                H.mark(key)
                # SProfileSPD solves in single precision
                u = _portal(full, system=args, unit=unit, tol=1.0e-9 if name == "SProfileSPD" else 1.0e-13, name=ops)
                out[key] = [[v / (unit if k % 3 < 2 else 1.0) for k, v in enumerate(u)], ops.testIter()]
    H.mark("end")
    return out


def test_a_solver_with_half_of_the_matrix_warns(tmp_path):
    r, text = H.child(ME, "systems", tmp_path)
    right = r["FullGeneral False 1"][0]
    for key, (u, _) in r.items():
        name, full, _unit = key.rsplit(" ", 2)
        warned = "UNSYMMETRIC" in H.between(text, key)
        assert warned == (name in SYMMETRIC and full == "True"), key
        assert H.off(u, right) < 1.0e-6, key       # Newton looks at the forces: a state that it reaches is right
    assert {k.rsplit(" ", 2)[0] for k in r} >= {"ProfileSPD", "BandSPD", "SProfileSPD", "SparseSYM", "UmfPack"}
    assert r["UmfPack True 1"][1] <= r["UmfPack False 1"][1]


def test_strict_symmetry_refuses():
    _portal(False, system=("ProfileSPD", "-strictSymmetry"))
    assert ops.ladrunoSymmetryGuard("latched") == 0
    for unit in (1.0, 1000.0):
        _portal(True, system=("ProfileSPD", "-strictSymmetry"), unit=unit, analyze=False)
        assert ops.analyze(1) != 0
        assert ops.ladrunoSymmetryGuard("latched") == 1


def test_wipe_forgets_the_option(tmp_path):
    _, text = H.child(ME, "forget", tmp_path)
    assert "UNSYMMETRIC" in H.between(text, "with") and "UNSYMMETRIC" not in H.between(text, "without")


def deck_forget(ops, tmp):
    H.mark("with")
    _portal(True, system=("BandSPD",), name=ops)
    H.mark("without")
    _portal(False, system=("BandSPD",), name=ops)
    H.mark("end")


EIGEN = {"default": (), "-fullGenLapack": ("-fullGenLapack",), "-symmBandLapack": ("-standard", "-symmBandLapack"),
         "-feast": ("-feast", 0.0, 100.0)}


def deck_eigen(ops, tmp):
    out = {}
    for full in (False, True):
        for how, args in EIGEN.items():
            _portal(full, system=("UmfPack",), name=ops)
            print()                                # a message of -fullGenLapack ends without a new line
            H.mark("%s %s" % (how, full))
            try:
                out["%s %s" % (how, full)] = ops.eigen(*args, *(() if how == "-feast" else (1,)))[0]
            except Exception:
                out["%s %s" % (how, full)] = None  # not in this build
    H.mark("strict")
    _portal(True, name=ops)
    ops.system("ProfileSPD", "-strictSymmetry")
    try:
        out["strict"] = list(ops.eigen(1) or [])
    except Exception:
        out["strict"] = []
    H.mark("end")
    return out


def test_eigen_with_a_symmetric_solver_warns(tmp_path):
    r, text = H.child(ME, "eigen", tmp_path)
    for key, lam in r.items():
        if key == "strict" or lam is None:
            continue
        how, full = key.split()
        warned = "UNSYMMETRIC" in H.between(text, key)
        assert warned == (full == "True" and how != "-fullGenLapack"), key
        if full == "False" and "-standard" not in EIGEN[how]:
            assert abs(lam / r["-fullGenLapack False"] - 1.0) < 1.0e-8, key
    assert r["default True"] and r["-symmBandLapack True"]
    assert r["strict"] == [], "-strictSymmetry has to refuse this eigen"


# --------------------------------------------------------------------------- #
#  Commands that work on the modes, or take the stiffness for symmetric       #
# --------------------------------------------------------------------------- #

def _roots(m, c, k):
    """The roots of (s^2 m + s c + k) x = 0 with a positive imaginary part, lowest first."""
    n = len(m)
    s = np.linalg.eigvals(np.block([[np.zeros((n, n)), np.eye(n)],
                                    [-np.linalg.solve(m, k), -np.linalg.solve(m, c)]]))
    return np.array(sorted((x for x in s if x.imag > 0.0), key=abs))


@pytest.mark.parametrize("dashpot", [0.0, 150.0])
def test_complex_modes_of_a_leaning_portal(dashpot):
    """All six modes, so the projection loses nothing. The stiffness comes from differences of the forces."""
    side = 1000.0
    u = np.array(_portal(False, side=side))
    assert u[0] / 3.5 > 0.015
    h = 1.0e-5
    k = np.array([(_forces(u + h * e) - _forces(u - h * e)) / (2.0 * h) for e in np.eye(6)]).T
    c = np.zeros((6, 6))
    c[0, 0] = dashpot
    want = _roots(np.diag(MASS * 2), c, k)
    got = {}
    for full in (False, True):
        _portal(full, side=side, system=("UmfPack",))
        if dashpot:                                   # from the top of the left column to the ground
            ops.node(5, 0.0, 3.5)
            ops.fix(5, 1, 1, 1)
            ops.uniaxialMaterial("Viscous", 1, dashpot, 1.0)
            ops.element("zeroLength", 5, 5, 3, "-mat", 1, "-dir", 1)
        ops.eigen("-fullGenLapack", 6)
        r = np.array(ops.complexEigen()).reshape(-1, 7)
        got[full] = r[:, 3] + 1j * r[:, 4]
        assert len(got[full]) == len(want)
    miss = {full: max(abs(g / want - 1.0)) for full, g in got.items()}
    assert miss[True] < 1.0e-6, miss
    assert miss[False] > 10.0 * miss[True], miss


def deck_ritz(ops, tmp):
    out = {}
    for full in (False, True):
        _portal(full, system=("UmfPack",), name=ops)
        H.mark("ritzVectors %s" % full)
        ops.ritzVectors(4, "-dir", 1, 2)
        out["ritzVectors %s" % full] = True
        ops.eigen("-fullGenLapack", 2)
        print()                                       # a message of -fullGenLapack ends without a new line
        H.mark("residualModes %s" % full)
        ops.residualModes("-dir", 1, 2)
        out["residualModes %s" % full] = True
        for name in ("ProfileSPD", "Pardiso"):
            try:
                ops.wipe()
                ops.system(name)
            except Exception:
                continue                              # not in this build
            _portal(full, name=ops)
            ops.wipeAnalysis()
            ops.constraints("Plain")
            ops.numberer("Plain")
            ops.system(name, "-strictSymmetry")
            ops.integrator("LoadControl", 0.0)
            ops.analysis("Static")
            H.mark("strict %s %s" % (name, full))
            out["strict %s %s" % (name, full)] = H.ok(ops.ritzVectors, 4, "-dir", 1, 2)
    H.mark("end")
    return out


def test_ritz_vectors_warn(tmp_path):
    r, text = H.child(ME, "ritz", tmp_path)
    assert "strict ProfileSPD True" in r
    for key, ran in r.items():
        full = key.endswith("True")
        assert ran == (not full or not key.startswith("strict")), key
        assert ("UNSYMMETRIC" in H.between(text, key)) == full, key


# --------------------------------------------------------------------------- #
#  Classic Tcl                                                                #
# --------------------------------------------------------------------------- #

@H.needs_tcl
def test_classic_tcl(tmp_path):
    out = H.tcl((TESTS / "tcl" / "wp1652_pdelta_full_tangent.tcl").read_text(encoding="utf-8")
                + "\nputs DECK-END\n", tmp_path)
    val = lambda name: H.tcl_values(out, name)                                                    # noqa: E731
    assert val("refused") == [1.0] * len(val("refused")), out
    assert val("taken") == [1.0] * len(val("taken")), out
    for ndm in (2, 3):
        (it0, *u0), (it1, *u1) = val("run%d_0" % ndm), val("run%d_1" % ndm)
        assert H.off(u1, u0) < 1.0e-10 and it1 <= it0, (it0, it1)
        # the column leans by ux: the entry (Fx, uz) is EA/L * ux/L, its transpose 0
        a, b = val("entry%d" % ndm)
        assert abs(a - 0.16 * 3.0e7 / 3.5 * u1[0] / 3.5) < 1.0e-6 * abs(a) and abs(b) < 1.0e-6 * abs(a), (a, b)
    assert re.search(r"@@ half\n(.*\n)*?.*UNSYMMETRIC", out), out
