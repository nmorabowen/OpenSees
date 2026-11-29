"""WP-269 (D-COROT): ``-corotTangent consistent`` -- the full consistent
SolidTransformationCorot tangent (Dual<3n>), opt-in, on the three corot elements.

The default corot tangent (v2.0) is R̄ k_d R̄ᵀ + G1 + G1ᵀ; it defers the polar
Hessian, the material-frame coupling and its transpose partner, and the
rotational lever Γᵀ W Γ (tests/ladruno_corot_dual_check.cpp, leg D). With
``-corotTangent consistent`` globalizeStiff returns d f / d u by Dual<3n> through
the same templated frame/force algebra the residual runs, so the element tangent
matches a central FD of the element force to FD precision at ANY strain.

Gates:
  * the default is unchanged: no flag == ``-corotTangent v2``, bit for bit (K and f);
  * the flag changes ONLY the tangent: the force is bit-identical to the default;
  * LadrunoBrick (std, bbar) and BezierTet10: consistent K == FD of the force
    (rel ≤ 1e-6) at ~3 % strain under a large rotation, elastic and J2-plastic,
    where the default misses by > 1e-3 (the deferral bites);
  * elastic: the consistent tangent is symmetric (exact energy gradient);
  * LadrunoUP: the u-u AND u-p blocks are consistent (the u-p block is −G(Q),
    G = globalizeForce, not −R̄Q);
  * the parsers refuse ``-corotTangent consistent`` without ``-geom corot`` and an
    unknown value;
  * a database round trip keeps the option (method id 4 = METHOD_COROT_CONSISTENT).

Binary-level: the orchestrator runs it on the WP-269 build.
"""
import math

import numpy as np
import pytest

from _testbed import ops
from _testbed.roundtrip import database_roundtrip

pytestmark = [pytest.mark.zone_a]

_E = 200.0
_NU = 0.3

_HEX = {
    1: (0.00, 0.00, 0.00), 2: (1.00, 0.10, 0.05), 3: (1.10, 1.00, 0.00),
    4: (0.05, 0.95, 0.10), 5: (0.00, 0.05, 1.00), 6: (1.00, 0.00, 1.05),
    7: (1.05, 1.00, 1.10), 8: (0.00, 1.00, 0.95),
}
_EDGE_V = [(0, 1), (1, 2), (0, 2), (0, 3), (2, 3), (1, 3)]
_TETV = {1: (0.00, 0.00, 0.00), 2: (1.00, 0.12, 0.05), 3: (0.18, 1.00, 0.08),
         4: (0.07, 0.15, 1.00)}


def _tet_nodes():
    c = dict(_TETV)
    for e, (a, b) in enumerate(_EDGE_V):
        va, vb = _TETV[a + 1], _TETV[b + 1]
        c[5 + e] = tuple(0.5 * (va[i] + vb[i]) for i in range(3))
    return c


_TET = _tet_nodes()


def _rot(thz, thy, thx=0.0):
    cz, sz = math.cos(thz), math.sin(thz)
    Rz = np.array([[cz, -sz, 0.0], [sz, cz, 0.0], [0.0, 0.0, 1.0]])
    cy, sy = math.cos(thy), math.sin(thy)
    Ry = np.array([[cy, 0.0, sy], [0.0, 1.0, 0.0], [-sy, 0.0, cy]])
    cx, sx = math.cos(thx), math.sin(thx)
    Rx = np.array([[1.0, 0.0, 0.0], [0.0, cx, -sx], [0.0, sx, cx]])
    return Rx @ Ry @ Rz


_STRAIN = np.array([[1.03, 0.015, -0.010],
                    [0.015, 0.975, 0.012],
                    [-0.010, 0.012, 1.020]])


def _disp(coords, F, wiggle=0.0):
    n = len(coords)
    u = np.zeros(3 * n)
    for tag, X in coords.items():
        X = np.array(X)
        d = (F - np.eye(3)) @ X
        d = d + wiggle * np.array([0.013 * math.sin(1.7 * tag + 2.3 * k + 0.4) for k in range(3)])
        u[3 * (tag - 1):3 * tag] = d
    return u


def _material(kind):
    if kind == "elastic":
        ops.nDMaterial("ElasticIsotropic", 1, _E, _NU)
    else:
        K = _E / (3.0 * (1.0 - 2.0 * _NU))
        G = _E / (2.0 * (1.0 + _NU))
        ops.nDMaterial("J2Plasticity", 1, K, G, 0.30, 0.30, 0.0, 2.0)


def _build(elem, extra, kind="elastic"):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    coords = _TET if elem == "tet10" else _HEX
    for tag, (x, y, z) in coords.items():
        ops.node(tag, x, y, z)
    _material(kind)
    if elem == "brick":
        ops.element("LadrunoBrick", 1, *range(1, 9), 1, *extra)
    elif elem == "brick_bbar":
        ops.element("LadrunoBrick", 1, *range(1, 9), 1, "-formulation", "bbar", *extra)
    else:
        ops.element("BezierTet10", 1, *range(1, 11), 1, *extra)
    return coords


def _impose(elem, extra, u, kind="elastic"):
    coords = _build(elem, extra, kind)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for tag in coords:
        for d in range(3):
            ops.sp(tag, d + 1, float(u[3 * (tag - 1) + d]))
    ops.constraints("Lagrange")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-11, 30, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0, "imposed-displacement solve failed"
    nd = 3 * len(coords)
    f = np.array(ops.eleForce(1), dtype=float)
    K = np.array(ops.eleResponse(1, "stiff"), dtype=float).reshape(nd, nd)
    return f, K


def _fd(elem, extra, u, kind, h=1.0e-6):
    nd = u.size
    J = np.zeros((nd, nd))
    for j in range(nd):
        up = u.copy(); up[j] += h
        um = u.copy(); um[j] -= h
        J[:, j] = (_impose(elem, extra, up, kind)[0] - _impose(elem, extra, um, kind)[0]) / (2 * h)
    return J


_CONS = ["-geom", "corot", "-corotTangent", "consistent"]
_V2 = ["-geom", "corot", "-corotTangent", "v2"]
_DEF = ["-geom", "corot"]


@pytest.mark.parametrize("elem", ["brick", "brick_bbar", "tet10"])
def test_default_unchanged_and_force_untouched(elem):
    coords = _HEX if elem != "tet10" else _TET
    u = _disp(coords, _rot(1.2, -0.8, 0.5) @ _STRAIN, wiggle=1.0)
    f0, K0 = _impose(elem, _DEF, u)
    f2, K2 = _impose(elem, _V2, u)
    fc, Kc = _impose(elem, _CONS, u)
    assert np.array_equal(f0, f2) and np.array_equal(K0, K2), "-corotTangent v2 must BE the default"
    assert np.array_equal(f0, fc), "the consistent option must not touch the force"
    assert not np.array_equal(K0, Kc), "the consistent option did not change the tangent"


@pytest.mark.parametrize("elem,kind", [("brick", "elastic"), ("brick", "j2"),
                                       ("brick_bbar", "elastic"), ("tet10", "elastic"),
                                       ("tet10", "j2")])
def test_consistent_tangent_matches_fd(elem, kind):
    coords = _HEX if elem != "tet10" else _TET
    F = _rot(1.2, -0.8, 0.5) @ (_STRAIN if kind == "elastic" else 1.6 * (_STRAIN - np.eye(3)) + np.eye(3))
    u = _disp(coords, F, wiggle=1.0)
    _, Kc = _impose(elem, _CONS, u, kind)
    _, K0 = _impose(elem, _DEF, u, kind)
    J = _fd(elem, _DEF, u, kind)
    sc = np.abs(J).max()
    e_cons = np.abs(Kc - J).max() / sc
    e_def = np.abs(K0 - J).max() / sc
    print(f"{elem}/{kind}: consistent {e_cons:.2e}  default v2.0 {e_def:.2e}")
    assert e_cons <= 1.0e-6, f"consistent corot tangent != FD: {e_cons:.2e}"
    assert e_def > 1.0e-3, f"the default should miss here (break-the-gate): {e_def:.2e}"
    if kind == "elastic":
        assert np.abs(Kc - Kc.T).max() / sc <= 1.0e-10, "elastic consistent tangent must be symmetric"


def test_parser_rejects_misuse():
    for extra in (["-corotTangent", "consistent"],                       # no -geom corot
                  ["-geom", "linear", "-corotTangent", "consistent"],
                  ["-geom", "corot", "-corotTangent", "bogus"]):
        for elem in ("brick", "tet10"):
            with pytest.raises(Exception):
                _build(elem, extra)


# --------------------------------------------------------------------------- #
#  LadrunoUP                                                                  #
# --------------------------------------------------------------------------- #
_KF, _PORO, _RHO_W, _RHO_SAT = 2.2e6, 0.4, 1.0, 2.0


def _up_build(extra):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 4)
    for tag, (x, y, z) in _HEX.items():
        ops.node(tag, x, y, z)
    ops.nDMaterial("ElasticIsotropic", 1, _E, _NU, _RHO_SAT)
    ops.element("LadrunoUP", 1, *range(1, 9), 1, "-Kf", _KF, "-poro", _PORO, "-rhoF", _RHO_W,
                "-perm", 1e-4, 1e-4, 1e-4, "-stab", "off", *extra)


def _up_impose(extra, u, p):
    _up_build(extra)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for tag in _HEX:
        for d in range(3):
            ops.sp(tag, d + 1, float(u[3 * (tag - 1) + d]))
        ops.sp(tag, 4, float(p[tag - 1]))
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-11, 30, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    f = np.array(ops.eleForce(1), dtype=float)
    K = np.array(ops.eleResponse(1, "stiff"), dtype=float).reshape(32, 32)
    return f, K


def _up_rows():
    # element DOF order: node-major, 4 per node (u, v, w, p)
    urow = [4 * a + i for a in range(8) for i in range(3)]
    prow = [4 * a + 3 for a in range(8)]
    return urow, prow


def test_up_consistent_uu_and_up_blocks():
    u = _disp(_HEX, _rot(1.2, -0.8, 0.5) @ _STRAIN, wiggle=1.0)
    p = np.array([0.5 + 0.1 * math.sin(a) for a in range(8)]) * _E * 0.05
    urow, prow = _up_rows()
    _, Kc = _up_impose(["-geom", "corot", "-corotTangent", "consistent"], u, p)
    f0, K0 = _up_impose(["-geom", "corot"], u, p)
    fc, _ = _up_impose(["-geom", "corot", "-corotTangent", "consistent"], u, p)
    assert np.array_equal(f0, fc), "the consistent option must not touch the static residual"
    h = 1.0e-6
    J = np.zeros((32, 32))
    for j in range(32):
        for s in (+1, -1):
            uu, pp = u.copy(), p.copy()
            if j % 4 < 3:
                uu[3 * (j // 4) + j % 4] += s * h
            else:
                pp[j // 4] += s * h * _E
            J[:, j] += s * _up_impose(["-geom", "corot"], uu, pp)[0]
        J[:, j] /= 2 * h * (1.0 if j % 4 < 3 else _E)
    Juu, Jup = J[np.ix_(urow, urow)], J[np.ix_(urow, prow)]
    for name, Kx in (("consistent", Kc), ("default", K0)):
        euu = np.abs(Kx[np.ix_(urow, urow)] - Juu).max() / np.abs(Juu).max()
        eup = np.abs(Kx[np.ix_(urow, prow)] - Jup).max() / np.abs(Jup).max()
        print(f"UP {name}: uu {euu:.2e}  up {eup:.2e}")
        if name == "consistent":
            assert euu <= 1.0e-6 and eup <= 1.0e-6, (euu, eup)
        else:
            assert euu > 1.0e-3, euu


def test_up_parser_rejects_misuse():
    for extra in (["-corotTangent", "consistent"], ["-geom", "corot", "-corotTangent", "x"]):
        with pytest.raises(Exception):
            _up_build(extra)


# --------------------------------------------------------------------------- #
#  serialization keeps the option                                             #
# --------------------------------------------------------------------------- #
def test_brick_consistent_database_roundtrip():
    def build():
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        for tag, (x, y, z) in _HEX.items():
            ops.node(tag, x, y, z)
        _material("elastic")
        ops.element("LadrunoBrick", 1, *range(1, 9), 1, *_CONS)
        for t in (1, 2, 3, 4):
            ops.fix(t, 1, 1, 1)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        for t in (5, 6, 7, 8):
            ops.load(t, 4.0, 0.0, -1.0)
        ops.constraints("Transformation")
        ops.numberer("RCM")
        ops.system("FullGeneral")
        ops.test("NormDispIncr", 1.0e-10, 50, 0)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        assert ops.analyze(1) == 0

    build()
    assert abs(ops.nodeDisp(7, 1)) > 1.0e-3, "vacuous round trip"
    database_roundtrip(build, [5, 6, 7, 8], ndf=3)
