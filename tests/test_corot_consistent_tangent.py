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
  * LadrunoUP in a transient bending column (Newmark γ = β, so c2 is matched):
    consistent converges quadratically in ≤ 4 iterations per step, the default
    linearly in ≥ 7 — this is what catches a p-row partner left at (R̄Q)ᵀ;
  * the parsers refuse ``-corotTangent`` (any value) without ``-geom corot`` and an
    unknown value;
  * WP-276: the default is v2.0 + the rotational lever (``v2``); ``-corotTangent
    legacy`` is the pre-WP-276 v2.0. Tests that pinned the OLD default (the FD
    break-the-gate, the UP K_uu miss, the linear UP bending comparator) now pin
    ``legacy``; the default is asserted closer to FD and no slower;
  * a database round trip keeps the option (method id 4 = METHOD_COROT_CONSISTENT,
    WP-276: and id 5 = METHOD_COROT_LEGACY):
    the element TANGENT is compared (the force is the same for ids 1 and 4), the
    model is restored onto a ``-geom corot`` skeleton WITHOUT the flag, two rounds,
    on LadrunoBrick, BezierTet10 and LadrunoUP.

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
_LEG = ["-geom", "corot", "-corotTangent", "legacy"]   # WP-276: the pre-WP-276 v2.0
_DEF = ["-geom", "corot"]


@pytest.mark.parametrize("elem", ["brick", "brick_bbar", "tet10"])
def test_default_unchanged_and_force_untouched(elem):
    """WP-276: ``v2`` names the default (v2.0 + the rotational lever); ``legacy``
    (the pre-WP-276 v2.0) and ``consistent`` change only the tangent."""
    coords = _HEX if elem != "tet10" else _TET
    u = _disp(coords, _rot(1.2, -0.8, 0.5) @ _STRAIN, wiggle=1.0)
    f0, K0 = _impose(elem, _DEF, u)
    f2, K2 = _impose(elem, _V2, u)
    fc, Kc = _impose(elem, _CONS, u)
    fl, Kl = _impose(elem, _LEG, u)
    assert np.array_equal(f0, f2) and np.array_equal(K0, K2), "-corotTangent v2 must BE the default"
    assert np.array_equal(f0, fc), "the consistent option must not touch the force"
    assert np.array_equal(f0, fl), "the legacy option must not touch the force"
    assert not np.array_equal(K0, Kc), "the consistent option did not change the tangent"
    # WP-276: the default now carries the lever; legacy does not
    assert np.abs(K0 - Kl).max() > 1.0e-6 * np.abs(K0).max(), "the default lost the rotational lever"


@pytest.mark.parametrize("elem,kind", [("brick", "elastic"), ("brick", "j2"),
                                       ("brick_bbar", "elastic"), ("tet10", "elastic"),
                                       ("tet10", "j2")])
def test_consistent_tangent_matches_fd(elem, kind):
    coords = _HEX if elem != "tet10" else _TET
    F = _rot(1.2, -0.8, 0.5) @ (_STRAIN if kind == "elastic" else 1.6 * (_STRAIN - np.eye(3)) + np.eye(3))
    u = _disp(coords, F, wiggle=1.0)
    _, Kc = _impose(elem, _CONS, u, kind)
    _, K0 = _impose(elem, _DEF, u, kind)
    _, Kl = _impose(elem, _LEG, u, kind)
    J = _fd(elem, _DEF, u, kind)
    sc = np.abs(J).max()
    e_cons = np.abs(Kc - J).max() / sc
    e_def = np.abs(K0 - J).max() / sc
    e_leg = np.abs(Kl - J).max() / sc
    print(f"{elem}/{kind}: consistent {e_cons:.2e}  default v2 {e_def:.2e}  legacy v2.0 {e_leg:.2e}")
    assert e_cons <= 1.0e-6, f"consistent corot tangent != FD: {e_cons:.2e}"
    # WP-276: the break-the-gate runs on legacy (the tangent WP-269 pinned here).
    # The default still defers the polar Hessian and the material-frame pair
    # (O(strain)), so it misses too, by less: the g++ model of these std / Tet10
    # states (tests/ladruno_corot_dual_check.cpp, HBIN) gives legacy 1.4e-2 /
    # 2.0e-2 / 1.7e-2 / 3.2e-2 and v2 8.1e-3 / 1.5e-3 / 9.1e-3 / 5.4e-3.
    assert e_leg > 1.0e-3, f"legacy v2.0 should miss here (break-the-gate): {e_leg:.2e}"
    assert e_def > 1.0e-5, f"the default still defers O(strain) terms; it cannot match FD: {e_def:.2e}"
    if elem != "brick_bbar":   # the g++ model covers std and Tet10, not bbar
        assert e_def < e_leg, f"the lever should bring the default closer: {e_def:.2e} vs {e_leg:.2e}"
    if kind == "elastic":
        assert np.abs(Kc - Kc.T).max() / sc <= 1.0e-10, "elastic consistent tangent must be symmetric"


def test_parser_rejects_misuse():
    for extra in (["-corotTangent", "consistent"],                       # no -geom corot
                  ["-geom", "linear", "-corotTangent", "consistent"],
                  ["-corotTangent", "v2"],                               # v2 too: a corot option
                  ["-geom", "linear", "-corotTangent", "v2"],
                  ["-corotTangent", "legacy"],                           # WP-276: legacy too
                  ["-geom", "linear", "-corotTangent", "legacy"],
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
    fl, Kl = _up_impose(_LEG, u, p)
    assert np.array_equal(f0, fc), "the consistent option must not touch the static residual"
    assert np.array_equal(f0, fl), "the legacy option must not touch the static residual"
    # WP-276 changes only K_uu (globalizeStiff): the u-p block (−R̄Q), the p rows
    # and everything else are bit-identical between the default and legacy
    nonuu = np.ones((32, 32), dtype=bool)
    nonuu[np.ix_(urow, urow)] = False
    assert np.array_equal(K0[nonuu], Kl[nonuu]), "WP-276 must not touch the u-p coupling or the p rows"
    assert not np.array_equal(K0[np.ix_(urow, urow)], Kl[np.ix_(urow, urow)]), "the lever is missing in K_uu"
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
    for name, Kx in (("consistent", Kc), ("legacy", Kl), ("default", K0)):
        euu = np.abs(Kx[np.ix_(urow, urow)] - Juu).max() / np.abs(Juu).max()
        eup = np.abs(Kx[np.ix_(urow, prow)] - Jup).max() / np.abs(Jup).max()
        print(f"UP {name}: uu {euu:.2e}  up {eup:.2e}")
        if name == "consistent":
            assert euu <= 1.0e-6 and eup <= 1.0e-6, (euu, eup)
        elif name == "legacy":
            # legacy (the pre-WP-276 default, which WP-269 pinned here) misses
            # both: K_uu by the deferred terms, the u-p block by −Γᵀ(x⁰ × R Q) −
            # centroid (−R̄Q vs −G(Q); 2.5e-3 at this 3 % state)
            assert euu > 1.0e-3, euu
            assert eup > 1.0e-3, eup
        else:
            # the default: K_uu still defers the O(strain) polar Hessian and the
            # material-frame pair, and the u-p block is still −R̄Q
            assert euu > 1.0e-5, euu
            assert eup > 1.0e-3, eup


def test_up_parser_rejects_misuse():
    for extra in (["-corotTangent", "consistent"], ["-corotTangent", "v2"],
                  ["-geom", "linear", "-corotTangent", "v2"],
                  ["-corotTangent", "legacy"], ["-geom", "linear", "-corotTangent", "legacy"],
                  ["-geom", "corot", "-corotTangent", "x"]):
        with pytest.raises(Exception):
            _up_build(extra)


# --------------------------------------------------------------------------- #
#  serialization keeps the option                                             #
# --------------------------------------------------------------------------- #
def _rt_model(elem, extra):
    """One element, base fixed, top loaded, one static step (p1_db.py's model)."""
    if elem == "up":
        _up_build(["-geom", "corot", *extra])
        for t in (1, 2, 3, 4):
            ops.fix(t, 1, 1, 1, 0)
        for t in (5, 6, 7, 8):
            ops.fix(t, 0, 0, 0, 1)
        top, load = (5, 6, 7, 8), [0.5, 0.0, -0.2, 0.0]
    else:
        _build(elem, ["-geom", "corot", *extra])
        for t in ((1, 2, 3, 4) if elem == "brick" else (1, 2, 3, 5, 6, 7)):
            ops.fix(t, 1, 1, 1)
        top, load = ((5, 6, 7, 8) if elem == "brick" else (4, 8, 9, 10)), [0.5, 0.0, -0.2]
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for t in top:
        ops.load(t, *load)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-10, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    return top


@pytest.mark.parametrize("flag", ["consistent", "legacy"])
@pytest.mark.parametrize("elem", ["brick", "tet10", "up"])
def test_consistent_option_survives_database_roundtrip(elem, flag):
    """The saved model has -corotTangent consistent (method id 4) or, WP-276,
    -corotTangent legacy (id 5); the skeleton it is restored onto has NO flag
    (id 1, the default). The element tangent (not the force: ids 1, 4 and 5 have
    the same force) must come back bit for bit, over two save/restore rounds."""
    calls = [0]

    def build():
        first = calls[0] == 0
        calls[0] += 1
        _rt_model(elem, ["-corotTangent", flag] if first else [])
        rc = ops.analyze(1)
        if first:
            assert rc == 0, "round-trip build failed to converge"

    top = _rt_model(elem, ["-corotTangent", flag])
    assert ops.analyze(1) == 0
    K_flag = np.array(ops.eleResponse(1, "stiff"), dtype=float)
    _rt_model(elem, [])
    assert ops.analyze(1) == 0
    K_v2 = np.array(ops.eleResponse(1, "stiff"), dtype=float)
    assert np.abs(K_flag - K_v2).max() > 1.0e-6 * np.abs(K_flag).max(), (
        "vacuous: the %s and default tangents agree at this state" % flag)
    database_roundtrip(build, list(top), ndf=4 if elem == "up" else 3,
                       probe_fn=lambda: ops.eleResponse(1, "stiff"), rounds=2)


# --------------------------------------------------------------------------- #
#  LadrunoUP, transient: the p-row partner G(Q)ᵀ under the flag               #
# --------------------------------------------------------------------------- #
def _up_bending_column(extra, nz=6):
    """The reviewer's p3_up.py column: 6 H8 (1 x 1 x 1), base fixed, top drained,
    lateral tip load P = 400 (linear series), Newmark(0.6, 0.6), dt = 0.05."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 4)
    tags, t = {}, 1
    for k in range(nz + 1):
        for (x, y) in ((0, 0), (1, 0), (1, 1), (0, 1)):
            ops.node(t, float(x), float(y), float(k))
            tags[(k, (x, y))] = t
            t += 1
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e4, 0.3, 2.0)
    for k in range(nz):
        c = [tags[(k, xy)] for xy in ((0, 0), (1, 0), (1, 1), (0, 1))] + \
            [tags[(k + 1, xy)] for xy in ((0, 0), (1, 0), (1, 1), (0, 1))]
        ops.element("LadrunoUP", k + 1, *c, 1, "-Kf", 2.2e6, "-poro", 0.4, "-rhoF", 1.0,
                    "-perm", 1e-4, 1e-4, 1e-4, "-stab", "off", "-geom", "corot", *extra)
    for (k, xy), tg in tags.items():
        b = 1 if k == 0 else 0
        ops.fix(tg, b, b, b, 1 if k == nz else 0)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for xy in ((0, 0), (1, 0), (1, 1), (0, 1)):
        ops.load(tags[(nz, xy)], 100.0, 0.0, 0.0, 0.0)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1.0e-9, 40, 0)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.6, 0.6)
    ops.analysis("Transient")
    out = []
    for _ in range(6):
        rc = ops.analyze(1, 0.05)
        out.append((rc, list(ops.testNorm())[:ops.testIter()]))
        assert rc == 0, "bending column step failed"
    return out, ops.nodeDisp(tags[(nz, (0, 0))], 1)


def test_up_transient_bending_column_is_quadratic():
    cons, tip_c = _up_bending_column(["-corotTangent", "consistent"])
    # WP-276: the linear comparator is LEGACY, the pre-WP-276 default these
    # counts were measured with (d63dab7b1). The default (v2.0 + the lever)
    # keeps −R̄Q, so it stays linear too; it must converge to the same curve.
    dflt, tip_d = _up_bending_column(["-corotTangent", "legacy"])
    newd, tip_n = _up_bending_column([])
    assert abs(tip_c - tip_d) <= 1.0e-6 * abs(tip_d), (tip_c, tip_d)   # same curve
    assert abs(tip_n - tip_d) <= 1.0e-6 * abs(tip_d), (tip_n, tip_d)
    for (_, nc), (_, nd), (_, nn) in zip(cons, dflt, newd):
        print("consistent", " ".join("%.1e" % x for x in nc), "| legacy", len(nd), "| default", len(nn))
    last = cons[-1][1]
    # consistent: <= 4 iterations every step, and a quadratic tail
    # (reviewer, last step: 1.2e2, 4.4e-2, 2.6e-5, 7.1e-12)
    assert all(len(n) <= 4 for _, n in cons), [len(n) for _, n in cons]
    # quadratic vs linear: two Newton corrections take the last step's residual
    # down >= 6 orders with the consistent tangent (2.6e-5 / 1.2e2), < 5 orders
    # with legacy (1.6e-2 / 1.2e2, then ~x0.04 per iteration)
    dl = dflt[-1][1]
    assert len(last) >= 3 and last[2] <= 1.0e-6 * last[0], last
    assert len(dl) >= 3 and dl[2] >= 1.0e-5 * dl[0], dl
    # legacy: linear, and slower as the column bends (5, 6, 6, 7, 8, 9 on the
    # d63dab7b1 build, where it was the default); the last step takes >= 7
    assert len(dflt[-1][1]) >= 7, [len(n) for _, n in dflt]
    assert sum(len(n) for _, n in dflt) >= 1.5 * sum(len(n) for _, n in cons)
    # WP-276: the default converges every step (asserted in _up_bending_column)
    # and is no slower than legacy over the column
    assert sum(len(n) for _, n in newd) <= sum(len(n) for _, n in dflt), (
        [len(n) for _, n in newd], [len(n) for _, n in dflt])
