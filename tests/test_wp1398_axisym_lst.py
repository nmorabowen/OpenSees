# ------------------------------------------------------------------------------
# Ladruno OpenSees fork — file added by the Ladruno project
# Author:    Nicolas Mora Bowen — APE Ingenieria (ladruno.com)
# Provenance: Original fork-authored source; not present in upstream OpenSees.
# License:   See root LICENSE.md (upstream academic/non-commercial terms apply
#            to upstream-derived portions; fork additions are (c) the author).
# ------------------------------------------------------------------------------
"""#1398: `element LadrunoLST ... -type AxiSymmetric`, the 6-node triangle with hoop strain.

x = r, y = z, axis x = 0; strain [e_rr, e_zz, e_tt, g_rz], e_tt = u_r / r; dV = theta r detJ w,
theta = `-thick` in radians (default 1). std, small strain. Stiffness and stresses on the 3-point
rule; body force and mass on 6 points. The interface is LadrunoQuad's (WP-294 gap G21).

Oracles: tests/_testbed/axit6_ref.py (an independent numpy element, 1e-9 on the same mesh), the
stdBrick (homogeneous triaxial paths) and closed forms: Lame's cylinder, Boussinesq's disc, and
the limit pressures of a thick cylinder in clay and in a frictional, dilating soil.
"""
import functools
import math
import os
import re
import subprocess
import tempfile

import numpy as np
import pytest
from _testbed import axiq4_ref as q4
from _testbed import axit6_ref as ref
from _testbed import ops
from _testbed.subprocess_run import pinned_child

pytestmark = [pytest.mark.zone_a]

E, NU = 1000.0, 0.3
TWO_PI = 2.0 * math.pi
AXI = ("-type", "AxiSymmetric")

HS_C5 = [30000.0, 30000.0, 90000.0, 0.5, 5.0, 35.0, 5.0, "-nu", 0.2, "-pref", 100.0, "-Rf", 0.9]
DENSE_HOSTUN = [37000.0, 29600.0, 90000.0, 0.5, 0.0, 41.0, 14.0,
                "-nu", 0.2, "-pref", 100.0, "-Rf", 0.9, "-OCR", 1.0, "-lodeShape", "mc"]
SOFT_CLAY = [3000.0, 2000.0, 12000.0, 1.0, 4.0, 23.0, 0.0,
             "-nu", 0.2, "-pref", 100.0, "-Rf", 0.9, "-OCR", 1.0, "-lodeShape", "mc", "-K0nc", 0.61]


# =============================================================================================
#  helpers
# =============================================================================================
def _text(capfd):
    cap = capfd.readouterr()
    return cap.out + cap.err


def _model(nodes):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for k, (r, z) in enumerate(nodes, 1):
        ops.node(k, float(r), float(z))


def _elements(elems, mat, *extra):
    for e, conn in enumerate(elems, 1):
        ops.element("LadrunoLST", e, *[int(i) + 1 for i in conn], mat, *AXI, *extra)


def _elastic(nodes, elems, *extra, nu=NU):
    _model(nodes)
    ops.nDMaterial("ElasticIsotropic", 1, E, nu)
    _elements(elems, 1, *extra)


def _static(dlam=1.0, system="BandGeneral", tol=1.0e-10, iters=50, constraints="Transformation"):
    ops.system(system)
    ops.numberer("RCM" if system == "BandGeneral" else "Plain")
    ops.constraints(constraints)
    ops.test("NormDispIncr", tol, iters, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", dlam)
    ops.analysis("Static")


def _bc(fixed, loads, tag=1):
    """`fixed`, `loads`: {global dof: value}, in a Linear pattern."""
    ops.timeSeries("Linear", tag)
    ops.pattern("Plain", tag, tag)
    for d, v in sorted(fixed.items()):
        ops.sp(d // 2 + 1, d % 2 + 1, float(v))
    per = {}
    for d, v in loads.items():
        per.setdefault(d // 2 + 1, [0.0, 0.0])[d % 2] += float(v)
    for n, f in sorted(per.items()):
        ops.load(n, *f)


def _disp(n):
    return np.array([v for k in range(1, n + 1) for v in ops.nodeDisp(k)[:2]])


def _stress(ne):
    return np.array([ops.eleResponse(e, "stress") for e in range(1, ne + 1)]).reshape(ne, 3, 4)


def _edges(nodes, elems, on):
    """Boundary edges (start, mid, end), CCW in their element, whose three nodes satisfy on(r, z)."""
    count = {}
    for e in elems:
        for a, m, b in ref.EDGES:
            count.setdefault(int(e[m]), []).append((int(e[a]), int(e[m]), int(e[b])))
    return [v[0] for v in count.values() if len(v) == 1 and all(on(*nodes[i]) for i in v[0])]


def _traction(nodes, elems, on, p):
    """{dof: force} of a normal traction p (tension positive) on those edges."""
    F = {}
    for e in _edges(nodes, elems, on):
        f = ref.edge_vector(nodes[list(e)], p)
        for k, i in enumerate(e):
            for d in range(2):
                F[2 * i + d] = F.get(2 * i + d, 0.0) + f[k, d]
    return F


def _child(script, timeout=120):
    argv, env = pinned_child(["-u", "-c", script])
    p = subprocess.run(argv, env=env, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, check=False,
                       stderr=subprocess.STDOUT, text=True, encoding="utf-8", errors="replace",
                       timeout=timeout)
    return p.returncode, p.stdout


def _t6(c):
    """Corners -> 6 nodes with straight edges."""
    c = [np.array(x, dtype=float) for x in c]
    return np.array([*c, (c[0] + c[1]) / 2, (c[1] + c[2]) / 2, (c[2] + c[0]) / 2])


_ONE = _t6([(1.0, 0.0), (2.0, 0.0), (1.0, 1.0)])
_CURVED = np.array([(0.5, 0.0), (1.7, 0.2), (0.7, 1.1), (1.1, 0.02), (1.25, 0.72), (0.55, 0.5)])
_CONN = [[0, 1, 2, 3, 4, 5]]


# =============================================================================================
#  1. parse, refusals, geometry
# =============================================================================================
_MATS = {
    "ElasticIsotropic": ["ElasticIsotropic", 1, E, NU],
    "LadrunoHS": ["LadrunoHS", 1, *HS_C5, "-sig0", 100.0],
    "J2Plasticity": ["J2Plasticity", 1, 833.3, 384.6, 5.0, 7.0, 10.0, 20.0],
    "LadrunoJ2": ["LadrunoJ2", 1, 833.3, 384.6, "-iso", "voce", 5.0, 0.0, 0.0, 20.0],
}


@pytest.mark.parametrize("token", ["AxiSymmetric", "AxiSymmetric2D"])
@pytest.mark.parametrize("mat", list(_MATS))
def test_accepted(mat, token):
    """Every material with a 4-component AxiSymmetric view, both tokens; 12 stress values."""
    _model(_ONE)
    ops.nDMaterial(*_MATS[mat])
    ops.element("LadrunoLST", 1, 1, 2, 3, 4, 5, 6, 1, "-type", token)
    assert len(ops.eleResponse(1, "stress")) == 12
    assert len(ops.eleResponse(1, "material", 1, "stress")) == 4
    ops.wipe()


@pytest.mark.parametrize("extra,why", [
    (("-geom", "finite"), "small strain"),
    (("-bulkViscosity", 0.06, 1.2), "-bulkViscosity"),
    (("-formulation", "bbar"), "rank-deficient"),
])
def test_refused_lanes(extra, why, capfd):
    _model(_ONE)
    ops.nDMaterial("ElasticIsotropic", 1, E, NU)
    _text(capfd)
    try:
        ops.element("LadrunoLST", 1, 1, 2, 3, 4, 5, 6, 1, *AXI, *extra)
    except Exception:  # noqa: BLE001 - OpenSeesError: the parser refused
        pass
    text = _text(capfd)
    assert why in text, text
    assert list(ops.getEleTags() or []) == []
    ops.element("LadrunoLST", 2, 1, 2, 3, 4, 5, 6, 1, *AXI)      # the interpreter is alive
    ops.wipe()


_REFUSE_CHILD = r"""
from _testbed import ops
ops.wipe(); ops.model("basic", "-ndm", 2, "-ndf", 2)
for t, xy in enumerate([(1, 0), (2, 0), (1, 1), (1.5, 0), (1.5, .5), (1, .5)], 1):
    ops.node(t, float(xy[0]), float(xy[1]))
%s
try:
    ops.element("LadrunoLST", 1, 1, 2, 3, 4, 5, 6, 1, "-type", %r)
    print("RETURNED", flush=True)
except Exception as exc:
    print("RAISED", exc, flush=True)
print("TAGS", list(ops.getEleTags() or []), flush=True)
ops.nDMaterial("ElasticIsotropic", 9, 1000.0, 0.3)
ops.element("LadrunoLST", 2, 1, 2, 3, 4, 5, 6, 9, "-type", %r)
print("NEXT", list(ops.getEleTags()), flush=True)
"""
_HS_V3 = ('ops.nDMaterial("LadrunoHS", 1, 30000.0, 30000.0, 90000.0, 0.5, 5.0, 35.0, 5.0, "-sig0", 100.0, '
          '"-vertical", 3)')


@pytest.mark.parametrize("matcmd,typ", [
    (_HS_V3, "AxiSymmetric"), (_HS_V3, "PlaneStrain"),
    ('ops.nDMaterial("PM4Sand", 1, 0.5, 476.0, 0.53, 1.42)', "AxiSymmetric")])
def test_null_material_copy_refuses_the_element(matcmd, typ):
    """The constructor called exit(-1) before #1398 and killed the interpreter."""
    rc, out = _child(_REFUSE_CHILD % (matcmd, typ, typ))
    assert rc == 0, (rc, out)
    assert "failed to get a copy of material model" in out and "not created" in out, out
    assert "RAISED" in out and "TAGS []" in out and "NEXT [2]" in out, out


@pytest.mark.parametrize("nodes,why", [
    (_t6([(-0.1, 0.0), (1.0, 0.0), (0.0, 1.0)]), "< 0"),
    (_t6([(0.5, 0.0), (0.5, 1.0), (1.5, 0.0)]), "non-positive Jacobian"),                       # clockwise
    (np.array([(0.5, 0), (1.5, 0), (0.5, 1), (1.45, 0), (1.0, 0.5), (0.5, 0.5)]), "non-positive Jacobian"),
], ids=["negative radius", "clockwise", "midside off its edge"])
def test_bad_geometry_warns_and_fails_the_step(nodes, why, capfd):
    _text(capfd)
    _elastic(nodes, _CONN, "-rho", 2.0)
    text = _text(capfd)
    assert why in text and "refuse every update" in text, text
    assert not np.any(ops.eleResponse(1, "stiffInitial"))
    for k in (1, 2, 4):
        ops.fix(k, 1, 1)
    _bc({}, {2 * 2 + 1: -1.0})
    _static(system="FullGeneral")
    assert ops.analyze(1) < 0
    ops.wipe()


# =============================================================================================
#  2. the axis
# =============================================================================================
def _axis_problem():
    """A column r <= 1 on a smooth base, pressed over r <= 0.5: the axis nodes want to move out."""
    nodes, elems = ref.grid(0.0, 1.0, 0.0, 1.0, 2, 2)
    loads = _traction(nodes, elems, lambda r, z: z > 1 - 1e-12 and r < 0.5 + 1e-12, -10.0)
    fixed = {2 * i + 1: 0.0 for i, (r, z) in enumerate(nodes) if z < 1e-12}
    corners = {int(i) for e in elems for i in e[:3]}
    axis = [i for i, (r, z) in enumerate(nodes) if r < 1e-12]
    return nodes, elems, fixed, loads, [i for i in axis if i in corners], [i for i in axis if i not in corners]


def test_a_free_midside_node_on_the_axis_is_refused(capfd):
    """Corners fixed in r, midsides forgotten: without the check a finite answer, slightly wrong
    and with no message (reference program: the stress at the axis changes by up to 0.8 % on
    coarse meshes, less on finer ones; 11 % when a corner is free). The element names the node and
    fails the step; with every axis node fixed it runs."""
    nodes, elems, fixed, loads, corners, mids = _axis_problem()
    assert len(corners) == 3 and len(mids) == 2
    D = ref.dmat(E, NU)
    good = {**fixed, **{2 * i: 0.0 for i in corners + mids}}
    bad = {**fixed, **{2 * i: 0.0 for i in corners}}
    u_good, u_bad = ref.solve(nodes, elems, D, good, loads), ref.solve(nodes, elems, D, bad, loads)
    assert np.all(np.isfinite(u_bad)) and np.max(np.abs(u_bad - u_good)) > 5e-4 * np.max(np.abs(u_good))

    for case, missing in ((bad, mids), ({**fixed, **{2 * i: 0.0 for i in mids}}, corners)):
        _elastic(nodes, elems)
        _bc(case, loads)
        _static()
        _text(capfd)
        assert ops.analyze(1) < 0
        text = _text(capfd)
        named = {int(n) for n in re.findall(r"node (\d+) lies on the axis", text)}
        assert named and named <= {i + 1 for i in missing}, (named, missing, text)
        assert "midside nodes included" in text
    _elastic(nodes, elems)
    _bc(good, loads)
    _static()
    assert ops.analyze(1) == 0
    assert "lies on the axis" not in _text(capfd)
    assert np.max(np.abs(_disp(len(nodes)) - u_good)) <= 1e-9 * np.max(np.abs(u_good))
    ops.wipe()


def test_axis_fixed_by_a_penalty_passes(capfd):
    """A penalty leaves u_r ~ 1e-9 of the settlement on the axis; the check must not refuse it."""
    nodes, elems, fixed, loads, corners, mids = _axis_problem()
    _elastic(nodes, elems)
    _bc({**fixed, **{2 * i: 0.0 for i in corners + mids}}, loads)
    _static()
    ops.constraints("Penalty", 1.0e12, 1.0e12)
    _text(capfd)
    assert ops.analyze(1) == 0, _text(capfd)
    ops.wipe()


# =============================================================================================
#  3. the element against the reference: stiffness, rank, loads, mass
# =============================================================================================
def test_stiffness_equals_reference_and_has_one_zero_mode():
    """A curved element: K = the independent one (1e-12), and its only zero-energy mode is the
    axial translation (rank 11 of 12)."""
    _elastic(_CURVED, _CONN)
    K = np.array(ops.eleResponse(1, "stiff")).reshape(12, 12)
    Kr = ref.stiffness(_CURVED, ref.dmat(E, NU))
    assert np.max(np.abs(K - Kr)) <= 1e-12 * np.max(np.abs(Kr))
    w = np.linalg.eigvalsh(0.5 * (K + K.T))
    assert abs(w[0]) <= 1e-12 * w[-1] and w[1] >= 1e-6 * w[-1], w
    assert np.max(np.abs(K @ np.tile([0.0, 1.0], 6))) <= 1e-12 * np.max(np.abs(K))
    ops.wipe()


def _inertia():
    """Per-node (radial, axial) mass of element 1, from 'inertialForce' under a unit acceleration."""
    out = []
    for d in (1, 2):
        for k in range(1, 7):
            ops.setNodeAccel(k, d, 1.0, "-commit")
            ops.setNodeAccel(k, 3 - d, 0.0, "-commit")
        out.append(np.array(ops.eleResponse(1, "inertialForce"))[d - 1::2])
    return np.array(out)


@pytest.mark.parametrize("theta", [1.0, TWO_PI])
def test_loads_and_mass_equal_reference(theta):
    """Body force, `-pressure` and HRZ mass of a curved element, scaled by theta = -thick."""
    rho, b, p = 2.0, (0.3, -9.81), 2.5
    _elastic(_CURVED, _CONN, "-thick", theta, "-body", *b)
    fb = -np.array(ops.eleResponse(1, "force"))
    want = ref.body_force(_CURVED, b, theta)
    assert np.max(np.abs(fb - want)) <= 1e-12 * np.max(np.abs(want)), (fb, want)
    _elastic(_CURVED, _CONN, "-thick", theta, "-pressure", p)
    fp = -np.array(ops.eleResponse(1, "force"))
    want = ref.pressure_vector(_CURVED, p, theta)
    assert np.max(np.abs(fp - want)) <= 1e-12 * np.max(np.abs(want)), (fp, want)
    assert abs(sum(fp[1::2])) <= 1e-12 * np.max(np.abs(want))        # closed surface: no net axial force
    _elastic(_CURVED, _CONN, "-thick", theta, "-rho", rho)
    m = _inertia()
    want = ref.lumped_mass(_CURVED, rho, theta)
    assert np.max(np.abs(m - want)) <= 1e-12 * np.max(want) and np.min(m) > 0.0, (m, want)
    ops.wipe()


def test_totals_on_a_mesh_with_the_axis():
    """Mass and weight of a distorted mesh over r in [0, 2], z in [0, 1]: rho and b times
    int r dA = 2 (straight triangles: exact)."""
    nodes, elems = ref.grid(0.0, 2.0, 0.0, 1.0, 3, 2, distort=0.25)
    _elastic(nodes, elems, "-rho", 3.0, "-body", 0.0, -5.0)
    f = np.sum([ops.eleResponse(e, "force") for e in range(1, len(elems) + 1)], axis=0)
    assert abs(sum(f[1::2]) / 10.0 - 1.0) <= 1e-12
    for k in range(1, len(nodes) + 1):
        ops.setNodeAccel(k, 2, 1.0, "-commit")
    m = sum(sum(ops.eleResponse(e, "inertialForce")[1::2]) for e in range(1, len(elems) + 1))
    assert abs(m / 6.0 - 1.0) <= 1e-12
    ops.wipe()


# =============================================================================================
#  4. boundary-value problems, elastic
# =============================================================================================
_PATCH = ref.grid(0.0, 2.0, 0.0, 1.5, 3, 3, distort=0.25)
C1, C4, DZ = -2.0e-3, -5.0e-3, 0.01


def _patch_fixed():
    nodes, _ = _PATCH
    out = {}
    for i, (r, z) in enumerate(nodes):
        if r < 1e-12 or r > 2 - 1e-12 or z < 1e-12 or z > 1.5 - 1e-12:
            out[2 * i], out[2 * i + 1] = C1 * r, C4 * z + DZ
    return out


def test_affine_patch_is_exact():
    """u_r = c1 r, u_z = c4 z + d on the boundary of a distorted mesh with the axis: exact inside,
    e_tt = c1 at every point, stress = D [c1, c4, c1, 0]."""
    nodes, elems = _PATCH
    _elastic(nodes, elems)
    _bc(_patch_fixed(), {})
    _static()
    assert ops.analyze(1) == 0
    exact = np.ravel([[C1 * r, C4 * z + DZ] for r, z in nodes])
    assert np.max(np.abs(_disp(len(nodes)) - exact)) <= 1e-12 * np.max(np.abs(exact))
    s = ref.dmat(E, NU) @ [C1, C4, C1, 0.0]
    assert np.max(np.abs(_stress(len(elems)) - s)) <= 1e-10 * np.max(np.abs(s))
    eps = np.array([ops.eleResponse(e, "strain") for e in range(1, len(elems) + 1)]).reshape(-1, 4)
    assert np.max(np.abs(eps - [C1, C4, C1, 0.0])) <= 1e-12
    ops.wipe()


def test_force_driven_patch():
    """The same mesh under r-weighted tractions: sigma = [-t_r, -t_z, -t_r, 0] at every point."""
    tr, tz = 3.0, 5.0
    nodes, elems = _PATCH
    fixed = {2 * i: 0.0 for i, (r, z) in enumerate(nodes) if r < 1e-12}
    fixed.update({2 * i + 1: 0.0 for i, (r, z) in enumerate(nodes) if z < 1e-12})
    loads = _traction(nodes, elems, lambda r, z: r > 2 - 1e-12, -tr)
    for d, f in _traction(nodes, elems, lambda r, z: z > 1.5 - 1e-12, -tz).items():
        loads[d] = loads.get(d, 0.0) + f
    _elastic(nodes, elems)
    _bc(fixed, loads)
    _static()
    assert ops.analyze(1) == 0
    assert np.max(np.abs(_stress(len(elems)) - [-tr, -tz, -tr, 0.0])) <= 1e-9 * tz
    ops.wipe()


def _lame(n, nu, a=1.0, b=2.0, p=1.0):
    nodes, elems = ref.grid(a, b, 0.0, (b - a) / n, n, 1)
    fixed = {2 * i + 1: 0.0 for i in range(len(nodes))}
    loads = _traction(nodes, elems, lambda r, z: r < a + 1e-12, -p)
    _elastic(nodes, elems, nu=nu)
    _bc(fixed, loads)
    _static()
    assert ops.analyze(1) == 0
    u = _disp(len(nodes))
    ops.wipe()
    ex = q4.lame_exact_ur(a, p, a, b, E, nu)
    ia = next(i for i, (r, z) in enumerate(nodes) if abs(r - a) < 1e-12)
    ur = ref.solve(nodes, elems, ref.dmat(E, nu), fixed, loads)
    assert np.max(np.abs(u - ur)) <= 1e-8 * np.max(np.abs(ur)), "differs from the reference program"
    return abs(u[2 * ia] / ex - 1.0)


@pytest.mark.parametrize("nu,order", [(0.3, 2.5), (0.4999, 1.8)])
def test_lame_cylinder(nu, order):
    """Closed form with 8 cells through the wall within 0.1 %, also near incompressibility (no
    locking; the quad's std lane is 50 % off at nu = 0.4999 with 16 cells). The order drops
    there from about 3 to 2, in the reference program too (_lame compares both, 1e-8)."""
    e4, e8 = _lame(4, nu), _lame(8, nu)
    assert e8 <= 1e-3, (e4, e8)
    assert math.log2(e4 / e8) >= order, (e4, e8)


def _boussinesq(n, q=10.0, a=1.0, L=4.0):
    nodes, elems = ref.grid(0.0, L, -L, 0.0, n, n)
    fixed = {}
    for i, (r, z) in enumerate(nodes):
        if r < 1e-12:
            fixed[2 * i] = 0.0
        if r > L - 1e-12 or z < -L + 1e-12:
            ur, uz = q4.disc_field(r, -z, q, a, E, NU, ng=48)
            fixed[2 * i], fixed[2 * i + 1] = ur, -uz
    loads = _traction(nodes, elems, lambda r, z: z > -1e-12 and r < a + 1e-12, -q)
    _elastic(nodes, elems)
    _bc(fixed, loads)
    _static()
    assert ops.analyze(1) == 0
    u = _disp(len(nodes))
    ops.wipe()

    def w(rad):
        return -u[2 * next(i for i, (r, z) in enumerate(nodes) if abs(r - rad) < 1e-12 and abs(z) < 1e-12) + 1]
    w0, wa = 2 * q * a * (1 - NU ** 2) / E, 4 * q * a * (1 - NU ** 2) / (math.pi * E)
    return abs(w(0.0) / w0 - 1.0), abs(w(a) / wa - 1.0), u, (nodes, elems, fixed, loads)


def test_boussinesq_footing():
    """Uniform pressure on a disc with exact half-space data on the far boundary: settlement at
    the centre and at the edge against the closed forms, converging; and = the reference program."""
    c8, e8, u, (nodes, elems, fixed, loads) = _boussinesq(8)
    ur = ref.solve(nodes, elems, ref.dmat(E, NU), fixed, loads)
    assert np.max(np.abs(u - ur)) <= 1e-9 * np.max(np.abs(ur))
    c16, e16, _, _ = _boussinesq(16)
    assert c16 < c8 and e16 < e8, (c8, c16, e8, e16)
    assert c16 <= 5e-3 and e16 <= 1e-2, (c16, e16)


def test_column_under_its_own_weight():
    """Three points for the stress and six for the weight: not exact in the elements on the axis.
    sigma_zz there is off by at most 1 % of gamma H with 8 cells and halves with 16; the
    settlement of the surface is right to 1e-3. Equal to the reference program."""
    worst = {}
    for n in (8, 16):
        nodes, elems = ref.grid(0.0, 1.0, -1.0, 0.0, n, n)
        fixed = {}
        for i, (r, z) in enumerate(nodes):
            if r < 1e-12 or r > 1 - 1e-12 or z < -1 + 1e-12:
                fixed[2 * i] = 0.0
            if z < -1 + 1e-12:
                fixed[2 * i + 1] = 0.0
        _elastic(nodes, elems, "-body", 0.0, -20.0)
        _bc(fixed, {})
        _static()
        assert ops.analyze(1) == 0
        u, s = _disp(len(nodes)), _stress(len(elems))
        ops.wipe()
        if n == 8:
            ur = ref.solve(nodes, elems, ref.dmat(E, NU), fixed, {}, b=(0.0, -20.0))
            assert np.max(np.abs(u - ur)) <= 1e-9 * np.max(np.abs(ur))
        z = np.array([[N @ nodes[e][:, 1] for N, *_ in ref.points(nodes[e], ref.RULE3)] for e in elems])
        worst[n] = np.max(np.abs(s[:, :, 1] - 20.0 * z)) / 20.0
        top = np.array([u[2 * i + 1] for i, (r, zz) in enumerate(nodes) if zz > -1e-12])
        assert np.max(np.abs(top / (-20.0 / 2.0 / ref.dmat(E, NU)[1, 1]) - 1.0)) <= 1e-3
    assert worst[8] <= 0.01 and worst[16] <= 0.6 * worst[8], worst


# =============================================================================================
#  5. soils and plasticity
# =============================================================================================
_CUBE = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]


@functools.cache
def _txc_brick(name, sig3, eps_t, n):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, (x, y, z) in enumerate(_CUBE, 1):
        ops.node(i, float(x), float(y), float(z))
        ops.fix(i, int(x == 0), int(y == 0), int(z == 0))
    ops.nDMaterial("LadrunoHS", 1, *(DENSE_HOSTUN if name == "sand" else SOFT_CLAY), "-sig0", sig3)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for i, (x, y, z) in enumerate(_CUBE, 1):
        ops.load(i, -0.25 * sig3 * (x == 1), -0.25 * sig3 * (y == 1), 0.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    for i, (x, y, z) in enumerate(_CUBE, 1):
        if z == 1:
            ops.sp(i, 3, -eps_t)
    _static(1.0 / n, system="FullGeneral")
    out = []
    for k in range(n):
        assert ops.analyze(1) == 0, k
        s, e = np.array(ops.eleResponse(1, "material", 1, "stress")), ops.eleResponse(1, "material", 1, "strain")
        out.append((s[0], s[2], e[0] + e[1] + e[2]))
    ops.wipe()
    return np.array(out)


@pytest.mark.parametrize("name", ["sand", "clay"])
def test_triaxial_cell_equals_brick(name):
    """A distorted 2 x 2 cell with free lateral nodes under r-weighted cell pressure against a
    stdBrick, every step of a drained triaxial test to 10 % axial strain, dilating sand and clay."""
    sig3, eps_t, n = 100.0, 0.10, 200
    brick = _txc_brick(name, sig3, eps_t, n)
    nodes, elems = ref.grid(0.0, 1.0, 0.0, 1.0, 2, 2, distort=0.25)
    _model(nodes)
    ops.nDMaterial("LadrunoHS", 1, *(DENSE_HOSTUN if name == "sand" else SOFT_CLAY), "-sig0", sig3)
    _elements(elems, 1)
    for i, (r, z) in enumerate(nodes):
        if r < 1e-12 or z < 1e-12:
            ops.fix(i + 1, int(r < 1e-12), int(z < 1e-12))
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for d, f in _traction(nodes, elems, lambda r, z: r > 1 - 1e-12, -sig3).items():
        ops.load(d // 2 + 1, *((f, 0.0) if d % 2 == 0 else (0.0, f)))
    _bc({2 * i + 1: -eps_t for i, (r, z) in enumerate(nodes) if z > 1 - 1e-12}, {}, tag=2)
    _static(1.0 / n)
    for k in range(n):
        assert ops.analyze(1) == 0, k
        s = _stress(len(elems)).reshape(-1, 4)
        want = brick[k]
        tol = 1e-6 * np.max(np.abs(brick[:, 1]))
        assert np.max(np.abs(s - [want[0], want[1], want[0], 0.0])) <= tol, (k, s, want)
        e = np.array(ops.eleResponse(1, "strain"))[:3]
        assert abs(e.sum() - want[2]) <= 1e-8, k
    if name == "sand":
        assert brick[-1, 2] > 0.0           # it dilates
    ops.wipe()


def _trial(u):
    for i in range(6):
        ops.ladrunoSetNodeTrial(i + 1, float(u[2 * i]), float(u[2 * i + 1]), 0.0, 0.0, 0.0, 0.0)
    ops.ladrunoTrialResidualNorm()


def test_tangent_of_a_dilating_sand():
    """A curved element on a plastic path of dense sand: 'stiff' = the central difference of
    'force' (1e-6). The tangent is unsymmetric, so a transposed product would show."""
    def field(k):
        return np.ravel([[2.5e-4 * k * r, -1.0e-3 * k * z] for r, z in _CURVED])
    _model(_CURVED)
    ops.nDMaterial("LadrunoHS", 1, *DENSE_HOSTUN, "-sig0", 100.0)
    _elements(_CONN, 1)
    for k in range(1, 7):
        ops.fix(k, 1, 1)
    _static(system="FullGeneral", constraints="Plain")     # Transformation would reset the imposed u to 0
    for step in range(1, 16):
        for i, v in enumerate(field(step)):
            ops.setNodeDisp(i // 2 + 1, i % 2 + 1, float(v), "-commit")
        assert ops.analyze(1) == 0, step
    assert ops.eleResponse(1, "material", 1, "gamma_p")[0] > 0.0
    u = 0.5 * (field(15) + field(16))
    _trial(u)
    K = np.array(ops.eleResponse(1, "stiff")).reshape(12, 12)
    h, Kfd = 1e-8, np.zeros((12, 12))
    for j in range(12):
        f = []
        for s in (h, -h):
            v = u.copy()
            v[j] += s
            _trial(v)
            f.append(np.array(ops.eleResponse(1, "force")))
        Kfd[:, j] = (f[0] - f[1]) / (2 * h)
    ops.wipe()
    norm = np.linalg.norm(Kfd)
    assert np.linalg.norm(Kfd - Kfd.T) > 1e-3 * norm
    assert np.linalg.norm(K - Kfd) <= 1e-6 * norm, np.linalg.norm(K - Kfd) / norm


def _cylinder(mat, n, a, b, du, steps, p0):
    """A thick cylinder in plane strain expanded from inside by u_r; (u, inner pressure) history."""
    h = (b - a) / n
    nodes, elems = ref.grid(a, b, 0.0, h, n, 1)
    _model(nodes)
    ops.nDMaterial(*mat)
    _elements(elems, 1)
    for i in range(len(nodes)):
        ops.fix(i + 1, 0, 1)
    if p0:
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        for d, f in _traction(nodes, elems, lambda r, z: r > b - 1e-12, -p0).items():
            if d % 2 == 0:
                ops.load(d // 2 + 1, f, 0.0)
    inner = [i for i, (r, z) in enumerate(nodes) if r < a + 1e-12]
    _bc({2 * i: du for i in inner}, {}, tag=2)
    _static(1.0 / steps, tol=1e-9)
    p = []
    for k in range(steps):
        assert ops.analyze(1) == 0, k
        ops.reactions()
        p.append(sum(ops.nodeReaction(i + 1, 1) for i in inner) / (a * h))
    ops.wipe()
    return np.array(p)


def test_collapse_of_a_clay_cylinder():
    """Perfect von Mises, plane strain: the limit pressure is exactly 2 k ln(b/a), k = sy/sqrt(3).
    An over-constrained element never stops rising."""
    k, a, b = 1.0, 1.0, 2.0
    G = 300.0
    p = _cylinder(["J2Plasticity", 1, 50.0 * G, G, math.sqrt(3) * k, math.sqrt(3) * k, 0.0, 0.0],
                  8, a, b, 0.03, 60, 0.0)
    want = 2.0 * k * math.log(b / a)
    assert abs(p[-1] / want - 1.0) <= 5e-3, (p[-1], want)
    assert abs(p[-1] - p[-15]) <= 1e-3 * want, "still rising"


def test_collapse_of_a_dilating_sand_cylinder():
    """Mohr-Coulomb (LadrunoHS at failure, phi 41, psi 14), outer pressure p0: equilibrium and the
    criterion alone give p = p0 (b/a)^(1 - 1/N), N = tan^2(45 + phi/2), whatever the dilation."""
    a, b, p0 = 1.0, 2.0, 100.0
    p = _cylinder(["LadrunoHS", 1, *DENSE_HOSTUN, "-sig0", p0], 8, a, b, 0.10, 200, p0)
    N = math.tan(math.radians(45.0 + 41.0 / 2.0)) ** 2
    want = p0 * (b / a) ** (1.0 - 1.0 / N)
    assert abs(p[-1] / want - 1.0) <= 1e-2, (p[-1], want)


def _round_footing(n):
    """Rigid rough disc, radius 1, on a von Mises clay (k = 1) 2 deep and 3 wide; q / k at the end."""
    nodes, elems = ref.grid(0.0, 3.0, -2.0, 0.0, 3 * n, 2 * n)
    _model(nodes)
    ops.nDMaterial("LadrunoJ2", 1, 50.0 * 300.0, 300.0, "-iso", "voce", math.sqrt(3), 0.0, 0.0, 0.0)
    _elements(elems, 1)
    foot = [i for i, (r, z) in enumerate(nodes) if z > -1e-12 and r < 1 + 1e-12]
    fixed = {2 * i + 1: -0.12 for i in foot}
    fixed.update({2 * i: 0.0 for i in foot})
    for i, (r, z) in enumerate(nodes):
        if r < 1e-12 or r > 3 - 1e-12 or z < -2 + 1e-12:
            fixed[2 * i] = 0.0
        if z < -2 + 1e-12:
            fixed[2 * i + 1] = 0.0
    _bc(fixed, {})
    steps = 40 * n                      # plain Newton diverges with 40 on the finer mesh
    _static(1.0 / steps, tol=1e-8)
    for k in range(steps):
        assert ops.analyze(1) == 0, k
    ops.reactions()
    q = -sum(ops.nodeReaction(i + 1, 2) for i in foot) / 0.5
    ops.wipe()
    return q


def test_round_footing_on_clay():
    """The collapse load of a second program on the same meshes (numpy, own element and own von
    Mises return map; checks/a2_fem.py of the #1398 review, 25 Dec 2026): 6.949 and 6.226 with
    three stress points. With six it gives 8.724 and 6.929, so this also pins the rule. The exact
    load lies between 6.05 / 1.155 = 5.24 and 6.05 (Eason & Shield 1960, rough disc on Tresca clay;
    von Mises with k = c lies inside its hexagon, with k = 1.155 c outside)."""
    q2, q4_ = _round_footing(2), _round_footing(4)
    assert abs(q2 / 6.949 - 1.0) <= 2e-3 and abs(q4_ / 6.226 - 1.0) <= 2e-3, (q2, q4_)


# =============================================================================================
#  6. steps that must fail, restore, dynamics, responses, Tcl
# =============================================================================================
def test_a_material_refusal_fails_the_step():
    """A strain LadrunoConcrete3D cannot integrate stops the solution (analyze returns -3). With the
    code lost in update() the step converges on the stale stress and dies only at the commit
    (-4), because this material also refuses there; others do not."""
    from test_ladrunoConcrete3D_element import _mat as concrete
    _model(_ONE)
    concrete(1)
    _elements(_CONN, 1)
    for k in range(1, 7):
        ops.fix(k, 1, 1)
    _static(system="FullGeneral", constraints="Plain")     # Transformation would reset the imposed u to 0
    for scale, want in ((0.01, 0), (1.0, -3)):             # the small strain is integrated
        for i, (r, z) in enumerate(_ONE):
            ops.setNodeDisp(i + 1, 1, scale * -9.7e-4 * r, "-commit")
            ops.setNodeDisp(i + 1, 2, scale * (-8.3e-4 * z - 9.7e-4 * r), "-commit")
        assert ops.analyze(1) == want, scale
    ops.wipe()


_DB = ref.grid(0.2, 1.2, 0.0, 1.0, 2, 1, distort=0.0)


def _db_open(thick=TWO_PI):
    nodes, elems = _DB
    _model(nodes)
    ops.nDMaterial("LadrunoHS", 1, *DENSE_HOSTUN, "-sig0", 100.0)
    _elements(elems, 1, "-thick", thick, "-rho", 1.5)
    for k in range(1, len(nodes) + 1):
        ops.fix(k, 1, 1)
    _static(system="FullGeneral", constraints="Plain")     # Transformation would reset the imposed u to 0


def _db_step(k):
    nodes, elems = _DB
    for i, (r, z) in enumerate(nodes):
        ops.setNodeDisp(i + 1, 1, 2.5e-4 * k * r, "-commit")
        ops.setNodeDisp(i + 1, 2, -1.0e-3 * k * z, "-commit")
    assert ops.analyze(1) == 0, k
    return np.concatenate([_stress(len(elems)).ravel(),
                           *[ops.eleResponse(e, "force") for e in range(1, len(elems) + 1)]])


@pytest.mark.parametrize("live", [False, True], ids=["new model", "live model"])
def test_database_restore_continues_the_run(live, capfd):
    """Save at step 8 of 12 (plastic); restore into a new model, or into the same one after four
    more steps; steps 9-12 equal the uninterrupted run."""
    _db_open()
    full = [_db_step(k) for k in range(1, 13)]
    assert ops.eleResponse(1, "material", 1, "gamma_p")[0] > 0.0        # the path is plastic
    with tempfile.TemporaryDirectory(prefix="ladruno_1398_", ignore_cleanup_errors=True) as td:
        _db_open()
        for k in range(1, 9):
            _db_step(k)
        ops.database("File", os.path.join(td, "lst"))
        ops.save(1)
        if live:
            for k in range(9, 13):
                _db_step(k)
        else:
            _db_open(thick=1.0)             # the restored element brings its own theta
            ops.database("File", os.path.join(td, "lst"))
        ops.restore(1)
        _text(capfd)
        ops.printModel("-ele", 1)
        assert "AxiSymmetric" in _text(capfd)
        back = [_db_step(k) for k in range(9, 13)]
        ops.wipe()
    for a, b in zip(full[8:], back):
        assert np.max(np.abs(a - b)) <= 1e-10 * np.max(np.abs(a))


def test_damped_transient_equals_reference():
    """Rayleigh damping with a stiffness term, and mass: three Newmark steps of a free element
    against the same scheme written with the reference K and M."""
    rho, aM, bK, dt, load = 2.0, 0.4, 3.0e-3, 0.01, -3.0
    _elastic(_CURVED, _CONN, "-rho", rho)
    fixed = [0, 1, 2, 3, 6, 7]                       # nodes 1, 2 and 4
    for n in (1, 2, 4):
        ops.fix(n, 1, 1)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(3, 1.0, load)
    ops.rayleigh(aM, bK, 0.0, 0.0)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1e-13, 10, 0)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    K = ref.stiffness(_CURVED, ref.dmat(E, NU))
    M = np.diag(np.repeat(ref.lumped_mass(_CURVED, rho), 2))
    free = [d for d in range(12) if d not in fixed]
    K, M = K[np.ix_(free, free)], M[np.ix_(free, free)]
    C, F = aM * M + bK * K, np.zeros(12)
    F[4], F[5] = 1.0, load
    F = F[free]
    u, v, a = np.zeros(6), np.zeros(6), np.zeros(6)
    for _ in range(3):
        assert ops.analyze(1, dt) == 0
        up, vp = u + dt * v + dt * dt / 4 * a, v + dt / 2 * a
        a = np.linalg.solve(M + dt / 2 * C + dt * dt / 4 * K, F - C @ vp - K @ up)
        u, v = up + dt * dt / 4 * a, vp + dt / 2 * a
        got = _disp(6)[free]
        assert np.max(np.abs(got - u)) <= 1e-9 * np.max(np.abs(u)), (got, u)
    ops.wipe()


@pytest.mark.parametrize("dof", [1, 2])
def test_uniform_excitation_along_the_axis_only(dof, capfd):
    """Shaking along z loads the base with m a_g; shaking along r is not axisymmetric: refused."""
    rho, ag = 2.0, 3.0
    X = _t6([(0.0, 0.0), (1.3, 0.0), (0.0, 1.2)])
    _elastic(X, _CONN, "-rho", rho)
    for k in range(1, 7):
        ops.fix(k, 1, 1)
    ops.timeSeries("Constant", 1, "-factor", ag)
    ops.pattern("UniformExcitation", 1, dof, "-accel", 1)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1e-12, 5, 0)
    ops.algorithm("Linear")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    _text(capfd)
    rc = ops.analyze(1, 0.01)
    text = _text(capfd)
    if dof == 1:
        assert rc < 0 and "is not axisymmetric under -type AxiSymmetric" in text, (rc, text)
    else:
        assert rc == 0, text
        ops.reactions("-dynamic")
        rz = sum(ops.nodeReaction(k, 2) for k in range(1, 7))
        want = rho * ag * (1.3 * 1.2 / 2.0) * (1.3 / 3.0)       # area x centroid radius
        assert abs(rz / want - 1.0) <= 1e-12, (rz, want)
    ops.wipe()


def test_responses_and_component_names(capfd):
    """'stress' and 'strain' are the materials' 4 components, named per point in an XML recorder
    (11 = r, 22 = z, 33 = theta, 12 = rz); 'stressPlaneStrain' is refused."""
    names = {}
    with tempfile.TemporaryDirectory(prefix="ladruno_1398_", ignore_cleanup_errors=True) as td:
        nodes, elems = _PATCH
        _elastic(nodes, elems)
        files = {w: os.path.join(td, w + ".xml") for w in ("stress", "strain")}
        for w, f in files.items():
            ops.recorder("Element", "-xml", f, "-ele", 1, w)
        _bc(_patch_fixed(), {})
        _static()
        assert ops.analyze(1) == 0
        for w in files:
            v = list(ops.eleResponse(1, w))
            assert v == [x for k in (1, 2, 3) for x in ops.eleResponse(1, "material", k, w)]
        _text(capfd)
        try:
            out = ops.eleResponse(1, "stressPlaneStrain")
        except Exception:  # noqa: BLE001
            out = []
        assert not out and "'stressPlaneStrain' is not defined" in _text(capfd)
        ops.wipe()
        for w, f in files.items():
            with open(f, encoding="utf-8", errors="replace") as fh:
                names[w] = re.findall(r"<ResponseType>\s*(\w+)\s*</ResponseType>", fh.read())
    assert names["stress"] == ["sigma11", "sigma22", "sigma33", "sigma12"] * 3, names
    assert names["strain"] == ["eps11", "eps22", "eps33", "eps12"] * 3, names


def _tcl_exe():
    exe = os.environ.get("LADRUNO_TCL_EXE") or os.path.join(
        os.path.dirname(os.path.abspath(getattr(ops, "__file__", "") or ".")),
        "OpenSees.exe" if os.name == "nt" else "OpenSees")
    return exe if os.path.exists(exe) else None


def test_tcl_parity():
    """The patch through OpenSees.exe gives the exact field too."""
    exe = _tcl_exe()
    if exe is None:
        pytest.skip("no OpenSees.exe next to the loaded opensees module (set LADRUNO_TCL_EXE)")
    nodes, elems = _PATCH
    deck = ["model basic -ndm 2 -ndf 2"]
    deck += ["node %d %.17g %.17g" % (k, r, z) for k, (r, z) in enumerate(nodes, 1)]
    deck.append("nDMaterial ElasticIsotropic 1 %g %g" % (E, NU))
    deck += ["element LadrunoLST %d %s 1 -type AxiSymmetric" % (e, " ".join(str(int(i) + 1) for i in c))
             for e, c in enumerate(elems, 1)]
    deck += ["timeSeries Linear 1", "pattern Plain 1 1 {"]
    deck += ["sp %d %d %.17g" % (d // 2 + 1, d % 2 + 1, v) for d, v in _patch_fixed().items()]
    deck += ["}", "system BandGeneral", "numberer RCM", "constraints Transformation", "algorithm Linear",
             "integrator LoadControl 1.0", "analysis Static", 'puts "RC [analyze 1]"']
    deck += ['puts "U [nodeDisp %d 1] [nodeDisp %d 2]"' % (k, k) for k in range(1, len(nodes) + 1)]
    with tempfile.TemporaryDirectory(prefix="ladruno_1398_", ignore_cleanup_errors=True) as td:
        f = os.path.join(td, "patch.tcl")
        with open(f, "w", encoding="utf-8") as fh:
            fh.write("\n".join(deck) + "\n")
        p = subprocess.run([exe, f], stdin=subprocess.DEVNULL, capture_output=True, text=True, check=False,
                           encoding="utf-8", errors="replace", timeout=120, cwd=td)
    out = p.stdout + "\n" + p.stderr
    assert "RC 0" in out, out[-2000:]
    u = np.array([[float(x) for x in ln.split()[1:]] for ln in out.splitlines() if ln.startswith("U ")])
    exact = np.array([[C1 * r, C4 * z + DZ] for r, z in nodes])
    assert np.max(np.abs(u - exact)) <= 1e-6 * np.max(np.abs(exact))
