# ------------------------------------------------------------------------------
# Ladruno OpenSees fork — file added by the Ladruno project
# Author:    Nicolas Mora Bowen — APE Ingenieria (ladruno.com)
# Provenance: Original fork-authored source; not present in upstream OpenSees.
# License:   See root LICENSE.md (upstream academic/non-commercial terms apply
#            to upstream-derived portions; fork additions are (c) the author).
# ------------------------------------------------------------------------------
"""WP-294 gap G21: `element LadrunoQuad ... -type AxiSymmetric`, a true axisymmetric (hoop-strain)
4-node quad, so LadrunoHS / LadrunoHSSmall (and every material with a 4-component AxiSymmetric
view) can run axisymmetric boundary-value problems.

Before WP-294 (ladrunoBuild 8066b7f36, the WP-294 before build; probes in the G21 scratch,
declarations written before the runs):
  * LadrunoQuad, LadrunoCST and LadrunoLST refused `-type AxiSymmetric` ("unknown -type");
    quad, enhancedQuad, SSPquad, tri31, quad8n, quad9n and tri6n killed the interpreter
    (exit(-1)) on that type;
  * bbarQuad and nineNodeMixedQuad request the AxiSymmetric copy but run plane-strain
    kinematics: under u_r = c r the material strain is [c, 0, 0, 0], the hoop component 0;
  * the LadrunoQuad constructor called exit(-1) when a material refused its copy (LadrunoHS
    `-vertical 3` on `-type PlaneStrain`: rc 127).

After: x = r, y = z, axis x = 0; strain [e_rr, e_zz, e_tt, g_rz] with e_tt = u_r / r;
dV = theta r detJ w, theta = `-thick` in radians (default 1, per radian; owner question 1,
option (a)); std and mean-dilatation B-bar (factor 1/3 over rr, zz, tt); ssp, eas, -geom finite
and -bulkViscosity refused at parse; a refused material copy refuses the element (every type)
instead of exit(-1).

Oracle: tests/_testbed/axiq4_ref.py, an independent numpy element (the spec prototype), dense
solve. The fork must equal it to 1e-9 on the same mesh; the closed forms (Lame cylinder,
Boussinesq disc) check the reference itself.

Tolerances: fixed in the G21 spec (sec. 3) by a rule declared before the prototype ran
(closed-form tolerance = 2 x the prototype error on the same mesh, rounded up to 1 significant
figure; order floor = prototype order - 0.3; affine checks 1e-10 .. 1e-12; identity 1e-9), and
in the implementation criteria file (scratch G21/impl/criteria_impl.md), written before any run
on the after build. Each test docstring names its source numbers.
"""
import functools
import hashlib
import math
import os
import re
import subprocess
import tempfile

import numpy as np
import pytest
from _testbed import axiq4_ref as ref
from _testbed import ops
from _testbed.subprocess_run import pinned_child

pytestmark = [pytest.mark.zone_a]

E, NU = 1000.0, 0.3
TWO_PI = 6.283185307179586

# LadrunoHS sets (validation repo: run_independent_element_tests.py, run_hssmall_cyclic.py)
DENSE_HOSTUN = [37000.0, 29600.0, 90000.0, 0.5, 0.0, 41.0, 14.0,
                "-nu", 0.2, "-pref", 100.0, "-Rf", 0.9, "-OCR", 1.0, "-lodeShape", "mc"]
SOFT_CLAY = [3000.0, 2000.0, 12000.0, 1.0, 4.0, 23.0, 0.0,
             "-nu", 0.2, "-pref", 100.0, "-Rf", 0.9, "-OCR", 1.0, "-lodeShape", "mc",
             "-K0nc", 0.61]
HSSMALL = [30000.0, 30000.0, 90000.0, 0.55, 0.0, 42.0, 16.0,
           "-nu", 0.25, "-pref", 100.0, "-Rf", 0.9, "-OCR", 1.0, "-lodeShape", "mc",
           "-K0nc", 0.4, "-smallStrain", 108000.0, 2.0e-4]
HS_C5 = [30000.0, 30000.0, 90000.0, 0.5, 5.0, 35.0, 5.0, "-nu", 0.2, "-pref", 100.0, "-Rf", 0.9]

_TXC = {   # name: (material args, sigma3, axial strain target, steps)
    "dense_hostun": (DENSE_HOSTUN, 100.0, 0.10, 400),
    "soft_clay": (SOFT_CLAY, 100.0, 0.10, 400),
    "hssmall": (HSSMALL, 100.0, 0.01, 400),
}


# =============================================================================================
#  helpers
# =============================================================================================
def _text(capfd):
    cap = capfd.readouterr()
    return cap.out + cap.err


def _model():
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)


def _nodes(nodes):
    for k, (r, z) in enumerate(nodes, 1):
        ops.node(k, float(r), float(z))


def _elements(elems, mat, form, *extra, typ="AxiSymmetric"):
    for e, conn in enumerate(elems, 1):
        ops.element("LadrunoQuad", e, *[int(i) + 1 for i in conn], mat,
                    "-type", typ, "-formulation", form, *extra)


def _linear_solve(fixed, loads):
    """One Linear-algorithm step: `fixed` {global dof: value} as sp, `loads` {global dof: F}."""
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for d, v in sorted(fixed.items()):
        ops.sp(d // 2 + 1, d % 2 + 1, float(v))
    per_node = {}
    for d, v in loads.items():
        per_node.setdefault(d // 2 + 1, [0.0, 0.0])[d % 2] += float(v)
    for n, (fr, fz) in sorted(per_node.items()):
        ops.load(n, fr, fz)
    ops.system("BandGeneral")
    ops.numberer("RCM")
    ops.constraints("Transformation")
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    return ops.analyze(1)


def _disp(n):
    return np.array([v for k in range(1, n + 1) for v in ops.nodeDisp(k)[:2]])


def _gp_stresses(ne):
    """(ne*4) x 4 array of the 'stress' response, [rr, zz, tt, rz] per Gauss point."""
    return np.array([ops.eleResponse(e, "stress") for e in range(1, ne + 1)]).reshape(-1, 4)


def _accepts(cmd):
    try:
        ops.element(*cmd)
    except Exception:  # noqa: BLE001 - OpenSeesError: the parser refused
        return False
    return int(cmd[1]) in [int(t) for t in ops.getEleTags()]


def _child(script, timeout=120):
    """Run `script` in a fresh interpreter on THIS engine (pinned_child). (rc, out+err)."""
    argv, env = pinned_child(["-u", "-c", script])
    p = subprocess.run(argv, env=env, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, check=False,
                       stderr=subprocess.STDOUT, text=True, encoding="utf-8", errors="replace",
                       timeout=timeout)
    return p.returncode, p.stdout


_ONE_QUAD = [(1.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0)]


# =============================================================================================
#  T1. parse, refusals, the construction-failure path
# =============================================================================================
_T1_MATS = {
    "ElasticIsotropic": ["ElasticIsotropic", 1, E, NU],
    "LadrunoHS": ["LadrunoHS", 1, *HS_C5, "-sig0", 100.0],
    "LadrunoHSSmall": ["LadrunoHSSmall", 1, *HS_C5[:7], 120000.0, 2.0e-4, *HS_C5[7:], "-sig0", 100.0],
    "J2Plasticity": ["J2Plasticity", 1, 833.3, 384.6, 5.0, 7.0, 10.0, 20.0],
    "LadrunoJ2": ["LadrunoJ2", 1, 833.3, 384.6, "-iso", "voce", 5.0, 0.0, 0.0, 20.0],
}


@pytest.mark.parametrize("token", ["AxiSymmetric", "AxiSymmetric2D"])
@pytest.mark.parametrize("form", ["std", "bbar"])
@pytest.mark.parametrize("mat", list(_T1_MATS))
def test_t1_accepted(mat, form, token):
    """std and bbar with every material that has a 4-component AxiSymmetric view, both tokens.
    The element reports AxiSymmetric and 16 stress values (4 per Gauss point)."""
    _model()
    _nodes(_ONE_QUAD)
    ops.nDMaterial(*_T1_MATS[mat])
    assert _accepts(["LadrunoQuad", 1, 1, 2, 3, 4, 1, "-type", token, "-formulation", form]), \
        (mat, form, token)
    assert len(ops.eleResponse(1, "stress")) == 16
    assert len(ops.eleResponse(1, "material", 1, "stress")) == 4
    ops.wipe()


@pytest.mark.parametrize("extra,why", [
    (("-formulation", "ssp"), "std|bbar only"),
    (("-formulation", "eas"), "std|bbar only"),
    (("-geom", "finite"), "small strain"),
    (("-bulkViscosity", 0.06, 1.2), "-bulkViscosity"),
])
def test_t1_refused_lanes(extra, why, capfd):
    """ssp, eas, -geom finite and -bulkViscosity are refused under AxiSymmetric with a reason;
    the element does not exist and the interpreter is alive (the next command works)."""
    _model()
    _nodes(_ONE_QUAD)
    ops.nDMaterial("ElasticIsotropic", 1, E, NU)
    _text(capfd)
    assert not _accepts(["LadrunoQuad", 1, 1, 2, 3, 4, 1, "-type", "AxiSymmetric", *extra])
    text = _text(capfd)
    assert why in text and "refused" in text, text
    # the same lane is still accepted in plane strain (the refusal is specific to the type)
    if extra[0] != "-geom":
        assert _accepts(["LadrunoQuad", 2, 1, 2, 3, 4, 1, "-type", "PlaneStrain", *extra])
    ops.wipe()


_REFUSE_CHILD = r"""
from _testbed import ops
ops.wipe(); ops.model("basic", "-ndm", 2, "-ndf", 2)
for t, (x, y) in {1: (1.0, 0.0), 2: (2.0, 0.0), 3: (2.0, 1.0), 4: (1.0, 1.0)}.items():
    ops.node(t, x, y)
%s
try:
    ops.element("LadrunoQuad", 1, 1, 2, 3, 4, 1, "-type", %r)
    print("RETURNED", flush=True)
except Exception as exc:
    print("RAISED", exc, flush=True)
print("TAGS", list(ops.getEleTags()), flush=True)
ops.nDMaterial("ElasticIsotropic", 9, 1000.0, 0.3)
ops.element("LadrunoQuad", 2, 1, 2, 3, 4, 9, "-type", %r)
print("NEXT", list(ops.getEleTags()), flush=True)
print("interpreter alive", flush=True)
"""

_HS_V3 = 'ops.nDMaterial("LadrunoHS", 1, 30000.0, 30000.0, 90000.0, 0.5, 5.0, 35.0, 5.0, "-sig0", 100.0, "-vertical", 3)'
_PM4 = 'ops.nDMaterial("PM4Sand", 1, 0.5, 476.0, 0.53, 1.42)'


@pytest.mark.parametrize("matcmd,typ,own", [
    (_HS_V3, "AxiSymmetric", "-vertical 3 (z) has no vertical meaning"),
    (_HS_V3, "PlaneStrain", "-vertical 3 (z) has no vertical meaning"),
    (_PM4, "AxiSymmetric", "PM4Sand::getCopy failed to get copy: AxiSymmetric"),
])
def test_t1_null_copy_refuses_the_element(matcmd, typ, own):
    """A material that refuses its copy refuses the element: the command fails, the element is
    absent, and the interpreter lives on (child process). Before WP-294 the LadrunoQuad
    constructor called exit(-1) (probe F: LadrunoHS -vertical 3 on PlaneStrain, rc 127); this
    covers every type (owner question 5, option: all types). The material's own refusal is
    asserted first (the null copy is real), then the element's."""
    rc, out = _child(_REFUSE_CHILD % (matcmd, typ, typ))
    assert rc == 0, (rc, out)
    assert own in out, out
    assert "failed to get a copy of material model" in out, out
    assert "RAISED" in out and "TAGS []" in out, out
    assert "NEXT [2]" in out and "interpreter alive" in out, out


def test_t1_negative_radius_fails_the_analysis(capfd):
    """A node at r = -0.1: setDomain warns (at element creation) and analyze returns < 0."""
    _model()
    _nodes([(-0.1, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)])
    ops.nDMaterial("ElasticIsotropic", 1, E, NU)
    _text(capfd)
    ops.element("LadrunoQuad", 1, 1, 2, 3, 4, 1, "-type", "AxiSymmetric")
    text = _text(capfd)
    assert "< 0 under -type AxiSymmetric" in text, text
    ops.fix(1, 1, 1)
    ops.fix(2, 0, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(3, 0.0, -1.0)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 5, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) < 0
    ops.wipe()


_CW_QUAD = [(0.5, 0.0), (0.5, 1.0), (1.5, 1.0), (1.5, 0.0)]    # clockwise: negative r-weighted volume


def _cw_element(form):
    _model()
    _nodes(_CW_QUAD)
    ops.nDMaterial("ElasticIsotropic", 1, E, NU)
    ops.element("LadrunoQuad", 1, 1, 2, 3, 4, 1, "-type", "AxiSymmetric", "-formulation", form)


def _k(key):
    return np.array(ops.eleResponse(1, key)).reshape(8, 8)


def test_t1_degenerate_bbar_warns_at_creation_and_never_caches_ki(capfd):
    """Review round 1 (findings 1 and 2; criteria R1 in the round-1 scratch, written before the
    runs). Under bbar a clockwise element has a negative r-weighted volume, so its mean dilatation
    is undefined. setDomain warns when the element is created; update() returns -1 without
    printing (it may run on worker threads); the zero initial stiffness is not cached, so once
    setNodeCoord puts the nodes in counter-clockwise order 'stiffInitial' equals that of an element
    built there. std on the same clockwise element keeps the planar behaviour (no warning, a
    negative stiffness). Before the fix (dc7722919): no warning at creation, the message came from
    update(), and the zero Ki stayed cached."""
    _text(capfd)
    _cw_element("bbar")
    text = _text(capfd)
    assert "element 1" in text and "r-weighted volume" in text, text            # R1a
    assert not np.any(_k("stiffInitial")), "R1b"                                 # R1b
    ops.fix(1, 1, 1)
    ops.fix(4, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(3, 0.0, -1.0)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 3, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    _text(capfd)
    assert ops.analyze(1) < 0                                                    # R1c
    text = _text(capfd)
    assert "LadrunoQuad::update" not in text, text
    ops.setNodeCoord(2, 1, 1.5)                                                  # R1d: now CCW
    ops.setNodeCoord(2, 2, 0.0)
    ops.setNodeCoord(4, 1, 0.5)
    ops.setNodeCoord(4, 2, 1.0)
    ki = _k("stiffInitial")
    _model()
    _nodes([(0.5, 0.0), (1.5, 0.0), (1.5, 1.0), (0.5, 1.0)])
    ops.nDMaterial("ElasticIsotropic", 1, E, NU)
    ops.element("LadrunoQuad", 1, 1, 2, 3, 4, 1, "-type", "AxiSymmetric", "-formulation", "bbar")
    ki_fresh = _k("stiffInitial")
    assert np.max(np.abs(ki_fresh)) > 0.0
    assert np.max(np.abs(ki - ki_fresh)) <= 1e-12 * np.max(np.abs(ki_fresh)), \
        (np.max(np.abs(ki)), np.max(np.abs(ki - ki_fresh)))
    _text(capfd)
    _cw_element("std")                                                           # R1e
    text = _text(capfd)
    assert "WARNING" not in text, text
    K = _k("stiff")
    assert np.trace(K) < 0.0, np.trace(K)
    assert np.array_equal(_k("stiffInitial"), K)
    ops.wipe()


# =============================================================================================
#  T2. affine patch (exact) and its force-driven twin
# =============================================================================================
_PATCH = ref.grid(0.0, 2.0, 0.0, 1.5, 3, 3, distort=0.25)
C1, C4, DZ = -2.0e-3, -5.0e-3, 0.01


def _patch_boundary(nodes):
    return [i for i, (r, z) in enumerate(nodes)
            if r < 1e-12 or abs(r - 2.0) < 1e-12 or z < 1e-12 or abs(z - 1.5) < 1e-12]


def _run_patch(form):
    nodes, elems = _PATCH
    _model()
    _nodes(nodes)
    ops.nDMaterial("ElasticIsotropic", 1, E, NU)
    _elements(elems, 1, form)
    fixed = {}
    for i in _patch_boundary(nodes):
        r, z = nodes[i]
        fixed[2 * i] = C1 * r
        fixed[2 * i + 1] = C4 * z + DZ
    assert _linear_solve(fixed, {}) == 0
    return _disp(len(nodes)), _gp_stresses(len(elems)), np.array(
        [ops.eleResponse(e, "material", k, "strain") for e in range(1, len(elems) + 1)
         for k in range(1, 5)])


@pytest.mark.parametrize("form", ["std", "bbar"])
def test_t2_affine_patch_is_exact(form):
    """u_r = c1 r, u_z = c4 z + d on the boundary of a distorted 3 x 3 mesh with the axis:
    interior displacements exact (<= 1e-12 rel; prototype 3.5e-16 / 2.6e-16), every Gauss-point
    stress = D [c1, c4, c1, 0] (<= 1e-10 rel; prototype 1.4e-15 / 5.9e-16) and the hoop strain
    e_tt = c1 at every point (<= 1e-12 abs). This is probe B's PRESENT criterion: before WP-294
    no element produced it."""
    nodes, elems = _PATCH
    u, sig, eps = _run_patch(form)
    exact = np.ravel([[C1 * r, C4 * z + DZ] for r, z in nodes])
    assert np.max(np.abs(u - exact)) <= 1e-12 * np.max(np.abs(exact)), np.max(np.abs(u - exact))
    sig_ex = ref.dmat(E, NU) @ np.array([C1, C4, C1, 0.0])
    assert np.max(np.abs(sig - sig_ex)) <= 1e-10 * np.max(np.abs(sig_ex)), np.max(np.abs(sig - sig_ex))
    assert np.max(np.abs(eps[:, 2] - C1)) <= 1e-12, eps[:, 2]
    assert np.max(np.abs(eps[:, 0] - C1)) <= 1e-12 and np.max(np.abs(eps[:, 1] - C4)) <= 1e-12


@pytest.mark.parametrize("form", ["std", "bbar"])
def test_t2_patch_equals_reference(form):
    """The fork displacement field equals axiq4_ref on the same mesh (1e-9 rel)."""
    nodes, elems = _PATCH
    u, _, _ = _run_patch(form)
    fixed = {}
    for i in _patch_boundary(nodes):
        r, z = nodes[i]
        fixed[2 * i] = C1 * r
        fixed[2 * i + 1] = C4 * z + DZ
    ur = ref.solve(nodes, elems, ref.dmat(E, NU), form, fixed, {})
    assert np.max(np.abs(u - ur)) <= 1e-9 * np.max(np.abs(ur))


@pytest.mark.parametrize("form", ["std", "bbar"])
def test_t2_force_driven_twin(form):
    """The same mesh, u_r = 0 on the axis, u_z = 0 at the bottom, a radial traction t_r on r = 2
    and an axial traction t_z on the top, both as r-weighted per-radian nodal loads: every Gauss
    point carries sigma = [-t_r, -t_z, -t_r, 0] (<= 1e-10 rel). This checks the r-weighting of
    the loads the guide prescribes, not only the element."""
    t_r, t_z = 3.0, 5.0
    nodes, elems = _PATCH
    _model()
    _nodes(nodes)
    ops.nDMaterial("ElasticIsotropic", 1, E, NU)
    _elements(elems, 1, form)
    fixed, loads = {}, {}
    for i, (r, z) in enumerate(nodes):
        if r < 1e-12:
            fixed[2 * i] = 0.0
        if z < 1e-12:
            fixed[2 * i + 1] = 0.0
    side = sorted([i for i, (r, z) in enumerate(nodes) if abs(r - 2.0) < 1e-12], key=lambda i: nodes[i][1])
    for i, j in zip(side[:-1], side[1:]):
        dz = nodes[j][1] - nodes[i][1]
        for k in (i, j):
            loads[2 * k] = loads.get(2 * k, 0.0) - t_r * 2.0 * dz / 2.0
    top = sorted([i for i, (r, z) in enumerate(nodes) if abs(z - 1.5) < 1e-12], key=lambda i: nodes[i][0])
    for i, j in zip(top[:-1], top[1:]):
        fi, fj = ref.edge_loads(nodes[i][0], nodes[j][0], t_z)
        loads[2 * i + 1] = loads.get(2 * i + 1, 0.0) - fi
        loads[2 * j + 1] = loads.get(2 * j + 1, 0.0) - fj
    assert _linear_solve(fixed, loads) == 0
    sig = _gp_stresses(len(elems))
    want = np.array([-t_r, -t_z, -t_r, 0.0])
    assert np.max(np.abs(sig - want)) <= 1e-10 * np.max(np.abs(want)), np.max(np.abs(sig - want))


# =============================================================================================
#  T3. measures: mass, body force, -pressure, -thick = theta
# =============================================================================================
_MEAS = ref.grid(0.5, 2.0, 0.0, 1.0, 3, 2, distort=0.25)
_EXACT_RDA = (2.0 ** 2 - 0.5 ** 2) / 2.0 * 1.0      # int r dA over r in [0.5, 2], z in [0, 1]
_PQUAD = np.array([(0.5, 0.0), (1.7, 0.2), (1.5, 1.1), (0.6, 0.9)])


def _measure_model(nodes, elems, *extra):
    _model()
    _nodes(nodes)
    ops.nDMaterial("ElasticIsotropic", 1, E, NU)
    _elements(elems, 1, "std", *extra)


def _total_mass(nn, ne):
    for k in range(1, nn + 1):
        ops.setNodeAccel(k, 1, 0.0, "-commit")
        ops.setNodeAccel(k, 2, 1.0, "-commit")
    return sum(sum(ops.eleResponse(e, "inertialForce")[1::2]) for e in range(1, ne + 1))


def test_t3_total_mass_is_rho_theta_int_r_dA():
    """Lumped mass on a distorted mesh: sum = rho theta int r dA (2x2 Gauss is exact for r detJ),
    <= 1e-12 rel; theta = 1 (per radian)."""
    nodes, elems = _MEAS
    rho = 2.0
    _measure_model(nodes, elems, "-rho", rho)
    m = _total_mass(len(nodes), len(elems))
    assert abs(m / (rho * _EXACT_RDA) - 1.0) <= 1e-12, (m, rho * _EXACT_RDA)
    ops.wipe()


def test_t3_body_force_total():
    """-body 0 b_z at zero stress: the element force vectors sum to -b_z int r dA (<= 1e-12 rel)."""
    nodes, elems = _MEAS
    bz = -9.81
    _measure_model(nodes, elems, "-body", 0.0, bz)
    f = np.sum([ops.eleResponse(e, "force") for e in range(1, len(elems) + 1)], axis=0)
    assert abs(sum(f[1::2]) / (-bz * _EXACT_RDA) - 1.0) <= 1e-12, (sum(f[1::2]), -bz * _EXACT_RDA)
    assert abs(sum(f[0::2])) <= 1e-12 * abs(bz * _EXACT_RDA)
    ops.wipe()


def test_t3_pressure_vector_closed_form():
    """Single element -pressure p: the nodal vector (-'force' at zero stress) equals the
    closed-form r-weighted edge formula (<= 1e-13 x max|F|); on the closed element the net z force
    is 0 and the net r force is p theta A_meridional (<= 1e-12)."""
    p = 2.5
    _model()
    _nodes(_PQUAD)
    ops.nDMaterial("ElasticIsotropic", 1, E, NU)
    ops.element("LadrunoQuad", 1, 1, 2, 3, 4, 1, "-type", "AxiSymmetric", "-pressure", p)
    F = -np.array(ops.eleResponse(1, "force"))
    Fr = ref.pressure_vector(_PQUAD, p)
    assert np.max(np.abs(F - Fr)) <= 1e-13 * np.max(np.abs(Fr)), (F, Fr)
    x, y = _PQUAD[:, 0], _PQUAD[:, 1]
    area = 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))
    assert area > 0.0
    assert abs(sum(F[1::2])) <= 1e-12 * p * area
    assert abs(sum(F[0::2]) / (p * area) - 1.0) <= 1e-12, (sum(F[0::2]), p * area)
    ops.wipe()


def test_t3_thick_is_theta():
    """-thick theta multiplies every measure: -thick 2 pi gives mass, stiffness, body force and
    pressure exactly 2 pi x the per-radian values (<= 1e-14 rel; option (a) of owner question 1)."""
    def one(theta):
        _model()
        _nodes(_PQUAD)
        ops.nDMaterial("ElasticIsotropic", 1, E, NU)
        ops.element("LadrunoQuad", 1, 1, 2, 3, 4, 1, "-type", "AxiSymmetric", "-thick", theta,
                    "-rho", 2.0, "-body", 0.3, -9.81, "-pressure", 2.5)
        K = np.array(ops.eleResponse(1, "stiff"))
        f = np.array(ops.eleResponse(1, "force"))
        m = _total_mass(4, 1)
        ops.wipe()
        return K, f, m
    K1, f1, m1 = one(1.0)
    K2, f2, m2 = one(TWO_PI)
    assert np.max(np.abs(K2 - TWO_PI * K1)) <= 1e-14 * np.max(np.abs(K2))
    assert np.max(np.abs(f2 - TWO_PI * f1)) <= 1e-14 * np.max(np.abs(f2))
    assert abs(m2 / (TWO_PI * m1) - 1.0) <= 1e-14


# =============================================================================================
#  T4. Lame thick-walled cylinder (plane strain u_z = 0)
# =============================================================================================
def _lame(form, nu, n, p=1.0, a=1.0, b=2.0):
    h = (b - a) / n
    nodes, elems = ref.grid(a, b, 0.0, h, n, 1)
    fixed = {2 * i + 1: 0.0 for i in range(len(nodes))}
    loads = {2 * i: p * a * h / 2.0 for i, (r, z) in enumerate(nodes) if abs(r - a) < 1e-12}
    _model()
    _nodes(nodes)
    ops.nDMaterial("ElasticIsotropic", 1, E, nu)
    _elements(elems, 1, form)
    assert _linear_solve(fixed, loads) == 0
    u = _disp(len(nodes))
    ia = [i for i, (r, z) in enumerate(nodes) if abs(r - a) < 1e-12][0]
    err = abs(u[2 * ia] - ref.lame_exact_ur(a, p, a, b, E, nu)) / ref.lame_exact_ur(a, p, a, b, E, nu)
    ops.wipe()
    return err, u, (nodes, elems, fixed, loads)


@pytest.mark.parametrize("form,nu,tol", [("std", 0.3, 2e-3), ("bbar", 0.3, 5e-4), ("bbar", 0.4999, 6e-4)])
def test_t4_lame_convergence(form, nu, tol):
    """u_r(a) of the Lame cylinder (a = 1, b = 2, p = 1): n = 16 error <= tol (prototype
    6.457e-4 / 2.461e-4 / 2.707e-4) and the 16 -> 32 order >= 1.7 (prototype 1.99)."""
    e16, _, _ = _lame(form, nu, 16)
    e32, _, _ = _lame(form, nu, 32)
    assert e16 <= tol, e16
    assert math.log2(e16 / e32) >= 1.7, (e16, e32)


def test_t4_bbar_relieves_locking():
    """nu = 0.4999, n = 16: std locks (prototype 0.504) and bbar does not (2.7e-4):
    err_std >= 10 err_bbar."""
    es, _, _ = _lame("std", 0.4999, 16)
    eb, _, _ = _lame("bbar", 0.4999, 16)
    assert es >= 10.0 * eb, (es, eb)


@pytest.mark.parametrize("form", ["std", "bbar"])
def test_t4_lame_equals_reference(form):
    """n = 16: the fork nodal field equals axiq4_ref (1e-9 rel)."""
    _, u, (nodes, elems, fixed, loads) = _lame(form, NU, 16)
    ur = ref.solve(nodes, elems, ref.dmat(E, NU), form, fixed, loads)
    assert np.max(np.abs(u - ur)) <= 1e-9 * np.max(np.abs(ur))


# =============================================================================================
#  T5. elastic circular footing (Boussinesq disc) with exact boundary data
# =============================================================================================
Q_FOOT, A_FOOT = 10.0, 1.0


@functools.cache
def _bous_problem(n):
    return ref.boussinesq_problem(n, q=Q_FOOT, a=A_FOOT, E=E, nu=NU)


def _bous(form, n):
    nodes, elems, fixed, loads = _bous_problem(n)
    _model()
    _nodes(nodes)
    ops.nDMaterial("ElasticIsotropic", 1, E, NU)
    _elements(elems, 1, form)
    assert _linear_solve(fixed, loads) == 0
    u = _disp(len(nodes))
    ops.wipe()
    i0 = [i for i, (r, z) in enumerate(nodes) if r < 1e-12 and abs(z) < 1e-12][0]
    ia = [i for i, (r, z) in enumerate(nodes) if abs(r - A_FOOT) < 1e-12 and abs(z) < 1e-12][0]
    w0_ex = 2 * Q_FOOT * A_FOOT * (1 - NU ** 2) / E
    wa_ex = 4 * Q_FOOT * A_FOOT * (1 - NU ** 2) / (math.pi * E)
    return abs(-u[2 * i0 + 1] - w0_ex) / w0_ex, abs(-u[2 * ia + 1] - wa_ex) / wa_ex, u


def test_t5_reference_self_check():
    """The disc quadrature of axiq4_ref reproduces the closed-form axis settlement (<= 1e-12;
    prototype 1e-15), so the imposed boundary data carry no truncation error."""
    for zeta in (0.5, 2.0, 4.0):
        _, uz = ref.disc_field(1e-14, zeta, Q_FOOT, A_FOOT, E, NU)
        assert abs(uz / ref.axis_settlement(zeta, Q_FOOT, A_FOOT, E, NU) - 1.0) <= 1e-12, zeta


@pytest.mark.parametrize("form,tol_w0,tol_wa", [("std", 2e-3, 3e-3), ("bbar", 2e-3, 2e-3)])
def test_t5_boussinesq_convergence(form, tol_w0, tol_wa):
    """Uniform q on r <= a, body r in [0, 4a], z in [-4a, 0], exact half-space data on r = L and
    z = -L. At n = 64: w0 and w(a) errors within tol (prototype std 5.435e-4 / 1.038e-3, bbar
    7.458e-4 / 7.640e-4); both decrease 32 -> 64; the w(a) order 32 -> 64 >= 1.4 (prototype
    1.77 / 1.79). Closed forms: w0 = 2 q a (1 - nu^2)/E, w(a) = 4 q a (1 - nu^2)/(pi E)."""
    w0_32, wa_32, _ = _bous(form, 32)
    w0_64, wa_64, _ = _bous(form, 64)
    assert w0_64 <= tol_w0, w0_64
    assert wa_64 <= tol_wa, wa_64
    assert w0_64 < w0_32 and wa_64 < wa_32, (w0_32, w0_64, wa_32, wa_64)
    assert math.log2(wa_32 / wa_64) >= 1.4, (wa_32, wa_64)


@pytest.mark.parametrize("form", ["std", "bbar"])
def test_t5_boussinesq_equals_reference(form):
    """n = 16: the fork footing field equals axiq4_ref on the same mesh and data (1e-9 rel)."""
    _, _, u = _bous(form, 16)
    nodes, elems, fixed, loads = _bous_problem(16)
    ur = ref.solve(nodes, elems, ref.dmat(E, NU), form, fixed, loads)
    assert np.max(np.abs(u - ur)) <= 1e-9 * np.max(np.abs(ur))


# =============================================================================================
#  T6. LadrunoHS drained TXC: one axisymmetric cell against the stdBrick path
# =============================================================================================
_CUBE = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]


def _analysis_txc(n_steps):
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-10, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0 / n_steps)
    ops.analysis("Static")


def _txc_brick(mat, sig3, eps_t, n):
    """hs_common.drained_txc of the validation repo (unit stdBrick, -sig0 sigma3, lateral nodal
    loads -0.25 sigma3, top sp), compression positive."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, (x, y, z) in enumerate(_CUBE, 1):
        ops.node(i, float(x), float(y), float(z))
        ops.fix(i, int(x == 0), int(y == 0), int(z == 0))
    ops.nDMaterial("LadrunoHS", 1, *mat, "-sig0", sig3)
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
    _analysis_txc(n)
    out = []
    for _ in range(n):
        rc = ops.analyze(1)
        s = -np.array(ops.eleResponse(1, "material", 1, "stress"))
        e = -np.array(ops.eleResponse(1, "material", 1, "strain"))
        out.append((rc, s[2] - 0.5 * (s[0] + s[1]), e[0] + e[1] + e[2],
                    float(ops.eleResponse(1, "material", 1, "gamma_p")[0])))
    ops.wipe()
    return out


def _txc_axi(mat, sig3, eps_t, n, form, mesh=None):
    """The axisymmetric cell: r in [0, 1], z in [0, 1]; u_r = 0 on the axis, u_z = 0 at the
    bottom; the lateral sigma3 as r-weighted per-radian loads (sigma3 r dz / 2 per edge end at
    r = 1); the same top sp. `mesh` = (nr, nz, distort) for the twin."""
    nr, nz, dist = mesh or (1, 1, 0.0)
    nodes, elems = ref.grid(0.0, 1.0, 0.0, 1.0, nr, nz, distort=dist)
    _model()
    _nodes(nodes)
    ops.nDMaterial("LadrunoHS", 1, *mat, "-sig0", sig3)
    _elements(elems, 1, form)
    for i, (r, z) in enumerate(nodes):
        fr, fz = int(r < 1e-12), int(z < 1e-12)
        if fr or fz:
            ops.fix(i + 1, fr, fz)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    side = sorted([i for i, (r, z) in enumerate(nodes) if abs(r - 1.0) < 1e-12], key=lambda i: nodes[i][1])
    lat = {}
    for i, j in zip(side[:-1], side[1:]):
        dz = nodes[j][1] - nodes[i][1]
        for k in (i, j):
            lat[k] = lat.get(k, 0.0) - sig3 * 1.0 * dz / 2.0
    for k, f in lat.items():
        ops.load(k + 1, f, 0.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    for i, (r, z) in enumerate(nodes):
        if abs(z - 1.0) < 1e-12:
            ops.sp(i + 1, 2, -eps_t)
    _analysis_txc(n)
    out, spread = [], []
    for _ in range(n):
        rc = ops.analyze(1)
        s = -np.array(ops.eleResponse(1, "material", 1, "stress"))
        e = -np.array(ops.eleResponse(1, "material", 1, "strain"))
        gps = np.array([ops.eleResponse(1, "material", k, "stress") for k in range(1, 5)])
        spread.append(np.max(np.abs(gps - gps[0])) / max(np.max(np.abs(gps)), 1e-300))
        out.append((rc, s[1] - 0.5 * (s[0] + s[2]), e[0] + e[1] + e[2],
                    float(ops.eleResponse(1, "material", 1, "gamma_p")[0])))
    ops.wipe()
    return out, spread


@functools.cache
def _brick_path(name):
    mat, sig3, eps_t, n = _TXC[name]
    return _txc_brick(mat, sig3, eps_t, n)


def _compare_txc(brick, axi, label):
    qmax = max(abs(b[1]) for b in brick)
    assert len(brick) == len(axi)
    for k, (b, a) in enumerate(zip(brick, axi)):
        assert b[0] == 0 and a[0] == 0, (label, k, b[0], a[0])
        assert abs(a[1] - b[1]) <= 1e-6 * qmax, (label, k, a[1], b[1])
        assert abs(a[2] - b[2]) <= 1e-9, (label, k, a[2], b[2])
        assert abs(a[3] - b[3]) <= 1e-6 * abs(b[3]) + 1e-10, (label, k, a[3], b[3])


@pytest.mark.parametrize("form", ["std", "bbar"])
@pytest.mark.parametrize("name", list(_TXC))
def test_t6_txc_cell_equals_brick(name, form):
    """One axisymmetric LadrunoQuad cell against the stdBrick TXC of the validation suite, every
    step: both converge; |dq| <= 1e-6 max q; |d eps_v| <= 1e-9; |d gamma_p| <= 1e-6 gamma_p +
    1e-10; the four Gauss points equal within 1e-9 rel. Both runs drive the same homogeneous strain
    path to the same Newton tolerance, so they differ by solver termination only (~1e-8 of q); a
    hoop or r-weighting error is O(1e-2 .. 1). Sets: Dense Hostun (Schanz et al. 1999 Table 2),
    soft Bangkok clay (Surarak et al. 2012, cap active), the HSsmall set of run_hssmall_cyclic.py
    (to 1 % axial)."""
    mat, sig3, eps_t, n = _TXC[name]
    axi, spread = _txc_axi(mat, sig3, eps_t, n, form)
    _compare_txc(_brick_path(name), axi, (name, form))
    assert max(spread) <= 1e-9, max(spread)
    assert _brick_path(name)[-1][3] > 0.0           # the path is plastic


@pytest.mark.parametrize("form", ["std", "bbar"])
@pytest.mark.parametrize("name", list(_TXC))
def test_t6_txc_twin_distorted_cell(name, form):
    """Twin: a 2 x 3 distorted cell with smooth platens and r-weighted lateral loads on three
    edges gives the same q - eps_a path (1e-6 max q). This checks the lateral loads across
    elements and the homogeneous field on distorted geometry."""
    mat, sig3, eps_t, n = _TXC[name]
    axi, _ = _txc_axi(mat, sig3, eps_t, n, form, mesh=(2, 3, 0.25))
    _compare_txc(_brick_path(name), axi, (name, form, "twin"))


# =============================================================================================
#  T7. consistent tangent against central differences (LadrunoHS, plastic)
# =============================================================================================
_T7_NODES = [(0.5, 0.0), (1.6, 0.1), (1.5, 1.05), (0.6, 0.95)]


def _t7_field(k):
    err, ezz = 2.5e-4 * k, -1.0e-3 * k
    return np.ravel([[err * r, ezz * z] for r, z in _T7_NODES])


def _t7_set_trial(u):
    for i in range(4):
        ops.ladrunoSetNodeTrial(i + 1, float(u[2 * i]), float(u[2 * i + 1]), 0.0, 0.0, 0.0, 0.0)
    ops.ladrunoTrialResidualNorm()


@pytest.mark.parametrize("form", ["std", "bbar"])
def test_t7_consistent_tangent(form):
    """One distorted element r in [0.5, 1.6], every node prescribed along a TXC-type strain path
    (d e_zz = -1e-3, d e_rr = d e_tt = +2.5e-4 per step) for 15 plastic steps from -sig0 100;
    then 'stiff' against a central FD (h = 1e-8) of 'force' at the committed state plus half the
    next increment: ||K - K_fd||_F / ||K_fd||_F <= 1e-6 (fem_checks.TANGENT_FD_RTOL)."""
    _model()
    _nodes(_T7_NODES)
    ops.nDMaterial("LadrunoHS", 1, *DENSE_HOSTUN, "-sig0", 100.0)
    ops.element("LadrunoQuad", 1, 1, 2, 3, 4, 1, "-type", "AxiSymmetric", "-formulation", form)
    for k in range(1, 5):
        ops.fix(k, 1, 1)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    for step in range(1, 16):
        u = _t7_field(step)
        for i in range(4):
            ops.setNodeDisp(i + 1, 1, float(u[2 * i]), "-commit")
            ops.setNodeDisp(i + 1, 2, float(u[2 * i + 1]), "-commit")
        assert ops.analyze(1) == 0, step
    assert float(ops.eleResponse(1, "material", 1, "gamma_p")[0]) > 0.0
    u_star = 0.5 * (_t7_field(15) + _t7_field(16))
    _t7_set_trial(u_star)
    K = np.array(ops.eleResponse(1, "stiff")).reshape(8, 8)
    h = 1.0e-8
    Kfd = np.zeros((8, 8))
    for j in range(8):
        up, um = u_star.copy(), u_star.copy()
        up[j] += h
        um[j] -= h
        _t7_set_trial(up)
        fp = np.array(ops.eleResponse(1, "force"))
        _t7_set_trial(um)
        fm = np.array(ops.eleResponse(1, "force"))
        Kfd[:, j] = (fp - fm) / (2 * h)
    rel = np.linalg.norm(K - Kfd) / np.linalg.norm(Kfd)
    ops.wipe()
    assert rel <= 1.0e-6, rel


# =============================================================================================
#  T8. staging and initial stress (the G01 control and the K0y hoop write)
# =============================================================================================
def _t8_mesh(tag, *extra_mat):
    nodes, elems = ref.grid(0.0, 2.0, -4.0, 0.0, 2, 4)
    _model()
    _nodes(nodes)
    ops.nDMaterial("LadrunoHS", tag, *HS_C5, "-stage", 0, *extra_mat)
    _elements(elems, tag, "bbar", "-body", 0.0, -18.0)
    for i, (r, z) in enumerate(nodes):
        fr = int(r < 1e-12 or abs(r - 2.0) < 1e-12 or abs(z + 4.0) < 1e-12)
        fz = int(abs(z + 4.0) < 1e-12)
        if fr or fz:
            ops.fix(i + 1, fr, fz)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", *range(1, len(elems) + 1), "-type", "-selfWeight", 0.0, 1.0)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    for step in range(10):
        assert ops.analyze(1) == 0, f"gravity step {step + 1}"
    return nodes, elems


def test_t8_stage_flip_reaches_the_axisymmetric_mesh(capfd):
    """8 axisymmetric LadrunoHS elements, -stage 0, gravity; updateMaterialStage -stage 1 reaches
    the tag (no "no effect" text: the G01 control on the new element), and a 10-step surcharge
    on r <= 1 is plastic: max regime > 0 and p_p under the load grows by more than 1 kPa."""
    tag = 29411
    nodes, elems = _t8_mesh(tag)
    ops.loadConst("-time", 0.0)
    _text(capfd)
    ops.updateMaterialStage("-material", tag, "-stage", 1)
    text = _text(capfd)
    assert "no effect" not in text, text
    top_left = 7                     # r in [0, 1], z in [-1, 0]
    pp0 = [float(ops.eleResponse(top_left, "material", k, "p_p")[0]) for k in range(1, 5)]
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    top = sorted([i for i, (r, z) in enumerate(nodes) if abs(z) < 1e-12 and r <= 1.0 + 1e-12],
                 key=lambda i: nodes[i][0])
    for i, j in zip(top[:-1], top[1:]):
        fi, fj = ref.edge_loads(nodes[i][0], nodes[j][0], 50.0)
        ops.load(i + 1, 0.0, -fi)
        ops.load(j + 1, 0.0, -fj)
    ops.integrator("LoadControl", 0.1)
    for step in range(10):
        assert ops.analyze(1) == 0, f"surcharge step {step + 1}"
    regimes = [float(ops.eleResponse(e, "material", k, "regime")[0])
               for e in range(1, len(elems) + 1) for k in range(1, 5)]
    pp1 = [float(ops.eleResponse(top_left, "material", k, "p_p")[0]) for k in range(1, 5)]
    ops.wipe()
    assert max(regimes) > 0.0, regimes
    assert max(b - a for a, b in zip(pp0, pp1)) > 1.0, (pp0, pp1)


def test_t8_k0y_write_sets_radial_and_hoop():
    """After gravity (stage 0), `setParameter -val 0.5 ... K0y` on every element: at every Gauss
    point sigma_rr = sigma_tt = 0.5 sigma_zz (1e-12 rel), sigma_zz unchanged, sigma_rz = 0
    (the WP-282 K0 write, whose AxiSymmetric view writes radial and hoop)."""
    tag = 29412
    nodes, elems = _t8_mesh(tag)
    before = _gp_stresses(len(elems))
    ops.setParameter("-val", 0.5, "-eleRange", 1, len(elems), "K0y")
    after = _gp_stresses(len(elems))
    ops.wipe()
    for k, (b, s) in enumerate(zip(before, after)):
        assert s[1] == b[1] and s[1] < 0.0, (k, b, s)
        assert abs(s[0] - 0.5 * s[1]) <= 1e-12 * abs(s[1]), (k, s)
        assert abs(s[2] - 0.5 * s[1]) <= 1e-12 * abs(s[1]), (k, s)
        assert s[3] == 0.0, (k, s)


# =============================================================================================
#  T9. database round trip mid-plastic
# =============================================================================================
_T9_MESH = ref.grid(0.2, 1.2, 0.0, 1.0, 2, 2, distort=0.2)


def _t9_open(form):
    nodes, elems = _T9_MESH
    _model()
    _nodes(nodes)
    ops.nDMaterial("LadrunoHS", 1, *DENSE_HOSTUN, "-sig0", 100.0)
    _elements(elems, 1, form)
    for k in range(1, len(nodes) + 1):
        ops.fix(k, 1, 1)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def _t9_step(k):
    nodes, elems = _T9_MESH
    for i, (r, z) in enumerate(nodes):
        ops.setNodeDisp(i + 1, 1, 2.5e-4 * k * r, "-commit")
        ops.setNodeDisp(i + 1, 2, -1.0e-3 * k * z, "-commit")
    assert ops.analyze(1) == 0, k
    return np.concatenate([_disp(len(nodes)), _gp_stresses(len(elems)).ravel(),
                           np.ravel([ops.eleResponse(e, "force") for e in range(1, len(elems) + 1)])])


@pytest.mark.parametrize("form", ["std", "bbar"])
def test_t9_database_roundtrip_continues_the_run(form, capfd):
    """Save at step 8 of 12 (plastic), restore into a fresh skeleton, run 9-12: displacements,
    Gauss-point stresses and element forces equal the uninterrupted run (1e-10 rel, the helper's
    rtol), and Print reports AxiSymmetric after the restore (planeType 3 rides data(7))."""
    _t9_open(form)
    full = [_t9_step(k) for k in range(1, 13)]
    ops.wipe()
    with tempfile.TemporaryDirectory(prefix="ladruno_wp294_", ignore_cleanup_errors=True) as td:
        db = os.path.join(td, "g21")
        _t9_open(form)
        for k in range(1, 9):
            _t9_step(k)
        try:
            ops.database("File", db)
        except Exception as exc:  # noqa: BLE001 - build without FE_Datastore
            ops.wipe()
            pytest.skip(f"database() unsupported in this build: {exc}")
        ops.save(1)
        _t9_open(form)
        ops.database("File", db)
        ops.restore(1)
        _text(capfd)
        ops.printModel("-ele", 1)
        text = _text(capfd)
        back = [_t9_step(k) for k in range(9, 13)]
        ops.wipe()
    assert "AxiSymmetric" in text, text
    for k, (a, b) in enumerate(zip(full[8:], back)):
        scale = np.maximum(np.abs(a), 1e-300)
        assert np.all(np.abs(a - b) <= 1e-10 * scale + 1e-14), (k + 9, np.max(np.abs(a - b)))


# =============================================================================================
#  T10. threads: bit identity across thread counts
# =============================================================================================
def _t10_build():
    nr, nz, H = 40, 20, 0.25
    nodes, elems = ref.grid(0.0, nr * H, -nz * H, 0.0, nr, nz)
    _model()
    _nodes(nodes)
    ops.nDMaterial("LadrunoHS", 29413, *DENSE_HOSTUN, "-sig0", 100.0)
    _elements(elems, 29413, "bbar")
    for i, (r, z) in enumerate(nodes):
        fr = int(r < 1e-12 or abs(r - nr * H) < 1e-12 or abs(z + nz * H) < 1e-12)
        fz = int(abs(z + nz * H) < 1e-12)
        if fr or fz:
            ops.fix(i + 1, fr, fz)
    top = sorted([i for i, (r, z) in enumerate(nodes) if abs(z) < 1e-12], key=lambda i: nodes[i][0])
    over, sur = {}, {}                           # the -sig0 100 overburden; the surcharge 150
    for i, j in zip(top[:-1], top[1:]):
        fi, fj = ref.edge_loads(nodes[i][0], nodes[j][0], 100.0)
        over[i] = over.get(i, 0.0) + fi
        over[j] = over.get(j, 0.0) + fj
        if nodes[j][0] <= 2.5 + 1e-12:
            gi, gj = ref.edge_loads(nodes[i][0], nodes[j][0], 150.0)
            sur[i] = sur.get(i, 0.0) + gi
            sur[j] = sur.get(j, 0.0) + gj
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for i, f in sorted(over.items()):
        ops.load(i + 1, 0.0, -f)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    for i, f in sorted(sur.items()):
        ops.load(i + 1, 0.0, -f)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1.0e-10, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0 / 6.0)
    ops.analysis("Static")
    return len(nodes)


def test_t10_threads_bit_identical(capfd):
    """800 axisymmetric bbar LadrunoHS elements: the sha256 of every nodeDisp at every one of 6
    steps is the same at 1, 2 and 4 threads (as available), and the run announces the threaded
    element update (ladrunoThreadSafeUpdate is unchanged by the type)."""
    _text(capfd)
    hw = ops.ladrunoThreads(1024)
    probe = _text(capfd)
    ops.ladrunoThreads(1)
    if "WITHOUT LADRUNO_OPENMP" in probe or "LADRUNO_OPENMP, so the element loop stays SERIAL" in probe:
        pytest.skip("binary built without LADRUNO_OPENMP")
    counts = [n for n in (1, 2, 4) if n <= hw]
    if len(counts) < 2:
        pytest.skip("box reports a single hardware thread")
    digests, announced = {}, {}
    for n in counts:
        ops.ladrunoThreads(n)
        nn = _t10_build()
        h = hashlib.sha256()
        for step in range(6):
            assert ops.analyze(1) == 0, (n, step)
            for k in range(1, nn + 1):
                h.update(repr(ops.nodeDisp(k)).encode())
        digests[n] = h.hexdigest()
        announced[n] = _text(capfd)
        ops.wipe()
    ops.ladrunoThreads(1)
    assert len(set(digests.values())) == 1, digests
    for n in counts:
        if n > 1:
            assert ("element update loop THREADED on %d threads" % n) in announced[n], announced[n]


# =============================================================================================
#  T11. responses
# =============================================================================================
def _t11_patch():
    nodes, elems = _PATCH
    _model()
    _nodes(nodes)
    ops.nDMaterial("ElasticIsotropic", 1, E, NU)
    _elements(elems, 1, "bbar", "-rho", 2.0)
    return nodes, elems


def test_t11_stress_strain_are_the_material_components(capfd):
    """'stress' / 'strain' = 16 values, [rr, zz, tt, rz] per Gauss point, equal (==) to
    'material k stress|strain'; 'stressPlaneStrain' is refused (no out-of-plane stress)."""
    nodes, elems = _t11_patch()
    fixed = {}
    for i in _patch_boundary(nodes):
        r, z = nodes[i]
        fixed[2 * i] = C1 * r
        fixed[2 * i + 1] = C4 * z + DZ
    assert _linear_solve(fixed, {}) == 0
    for e in range(1, len(elems) + 1):
        for what in ("stress", "strain"):
            v = list(ops.eleResponse(e, what))
            m = [x for k in range(1, 5) for x in ops.eleResponse(e, "material", k, what)]
            assert len(v) == 16 and v == m, (e, what, v, m)
    _text(capfd)
    try:
        out = ops.eleResponse(1, "stressPlaneStrain")
    except Exception:  # noqa: BLE001
        out = []
    assert not out, out
    assert "'stressPlaneStrain' is not defined under -type AxiSymmetric" in _text(capfd)
    ops.wipe()


def test_t11_xml_recorder_component_names():
    """An XML Element recorder on 'stress' / 'strain' names the components per Gauss point:
    sigma11 sigma22 sigma33 sigma12 and eps11 eps22 eps33 eps12 (the material-level labels;
    11 = r, 22 = z, 33 = theta, 12 = rz)."""
    with tempfile.TemporaryDirectory(prefix="ladruno_wp294_", ignore_cleanup_errors=True) as td:
        fs, fe = os.path.join(td, "s.xml"), os.path.join(td, "e.xml")
        nodes, elems = _t11_patch()
        ops.recorder("Element", "-xml", fs, "-ele", 1, "stress")
        ops.recorder("Element", "-xml", fe, "-ele", 1, "strain")
        fixed = {}
        for i in _patch_boundary(nodes):
            r, z = nodes[i]
            fixed[2 * i] = C1 * r
            fixed[2 * i + 1] = C4 * z + DZ
        assert _linear_solve(fixed, {}) == 0
        ops.wipe()
        with open(fs, encoding="utf-8", errors="replace") as f:
            xs = f.read()
        with open(fe, encoding="utf-8", errors="replace") as f:
            xe = f.read()
    names_s = re.findall(r"<ResponseType>\s*(\w+)\s*</ResponseType>", xs)
    names_e = re.findall(r"<ResponseType>\s*(\w+)\s*</ResponseType>", xe)
    assert names_s == ["sigma11", "sigma22", "sigma33", "sigma12"] * 4, names_s
    assert names_e == ["eps11", "eps22", "eps33", "eps12"] * 4, names_e
    assert xs.count("<GaussPoint") == 4 and xe.count("<GaussPoint") == 4


@pytest.mark.parametrize("dof,ok", [(1, False), (2, True)])
def test_t11_uniform_excitation_axis_only(dof, ok, capfd):
    """A uniform excitation along r (dof 1, the Fourier n = 1 mode) is refused: analyze < 0 with
    the message. Along the axis (dof 2) it runs on the r-weighted mass."""
    nodes, elems = _t11_patch()
    for i, (r, z) in enumerate(nodes):
        if z < 1e-12:
            ops.fix(i + 1, 1, 1)
        elif r < 1e-12:
            ops.fix(i + 1, 1, 0)
    ops.timeSeries("Constant", 1, "-factor", 0.5)
    ops.pattern("UniformExcitation", 1, dof, "-accel", 1)
    ops.system("BandGeneral")
    ops.numberer("RCM")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    _text(capfd)
    rc = ops.analyze(1, 0.01)
    text = _text(capfd)
    ops.wipe()
    if ok:
        assert rc == 0, text
        assert "not axisymmetric" not in text
    else:
        assert rc < 0, text
        assert "is not axisymmetric under -type AxiSymmetric" in text, text


_GROUND_QUAD = [(0.0, 0.0), (1.3, 0.1), (1.1, 0.9), (0.0, 1.2)]   # two nodes on the axis, distorted


@pytest.mark.parametrize("theta", [1.0, TWO_PI])
def test_t11_ground_inertia_along_the_axis_is_r_weighted(theta):
    """Review round 1 (finding 3; criteria R2). The axial ground motion goes through
    addInertiaLoadToUnbalance -> addGroundInertia with the r-weighted lumped mass: every node fixed,
    a constant a_g = 3 along dof 2, one Newmark step; the reactions (-dynamic) sum to
    rho theta int r dA a_g (<= 1e-12 rel; the reviewer's probe gave it to the last digit)."""
    rho, a_g = 2.0, 3.0
    _model()
    for k, (r, z) in enumerate(_GROUND_QUAD, 1):
        ops.node(k, r, z)
        ops.fix(k, 1, 1)
    ops.nDMaterial("ElasticIsotropic", 1, E, NU)
    ops.element("LadrunoQuad", 1, 1, 2, 3, 4, 1, "-type", "AxiSymmetric", "-rho", rho, "-thick", theta)
    ops.timeSeries("Constant", 1, "-factor", a_g)
    ops.pattern("UniformExcitation", 1, 2, "-accel", 1)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-12, 5, 0)
    ops.algorithm("Linear")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    assert ops.analyze(1, 0.01) == 0
    ops.reactions("-dynamic")
    rz = sum(ops.nodeReaction(k, 2) for k in range(1, 5))
    rr = sum(ops.nodeReaction(k, 1) for k in range(1, 5))
    ops.wipe()
    rda = 0.0                                    # int r dA = (1/6) sum (x_i y_j - x_j y_i)(x_i + x_j)
    for i in range(4):
        (x1, y1), (x2, y2) = _GROUND_QUAD[i], _GROUND_QUAD[(i + 1) % 4]
        rda += (x1 * y2 - x2 * y1) * (x1 + x2)
    want = rho * theta * rda / 6.0 * a_g
    assert abs(rz - want) <= 1e-12 * abs(want), (rz, want)
    assert abs(rr) <= 1e-12 * abs(want), rr


# =============================================================================================
#  T12. Tcl parity
# =============================================================================================
def _tcl_exe():
    exe = os.environ.get("LADRUNO_TCL_EXE")
    if exe:
        return exe if os.path.exists(exe) else None
    here = os.path.dirname(os.path.abspath(getattr(ops, "__file__", "") or "."))
    cand = os.path.join(here, "OpenSees.exe" if os.name == "nt" else "OpenSees")
    return cand if os.path.exists(cand) else None


def test_t12_tcl_parity():
    """The T2 patch (bbar) through OpenSees.exe gives the Python nodal displacements (1e-12 rel)."""
    exe = _tcl_exe()
    if exe is None:
        pytest.skip("no OpenSees.exe next to the loaded opensees module (set LADRUNO_TCL_EXE)")
    nodes, elems = _PATCH
    u_py, _, _ = _run_patch("bbar")
    ops.wipe()
    lines = ["model basic -ndm 2 -ndf 2"]
    for k, (r, z) in enumerate(nodes, 1):
        lines.append("node %d %.17g %.17g" % (k, r, z))
    lines.append("nDMaterial ElasticIsotropic 1 %.17g %.17g" % (E, NU))
    for e, conn in enumerate(elems, 1):
        lines.append("element LadrunoQuad %d %s 1 -type AxiSymmetric -formulation bbar"
                     % (e, " ".join(str(int(i) + 1) for i in conn)))
    lines.append("timeSeries Linear 1")
    lines.append("pattern Plain 1 1 {")
    for i in _patch_boundary(nodes):
        r, z = nodes[i]
        lines.append("  sp %d 1 %.17g" % (i + 1, C1 * r))
        lines.append("  sp %d 2 %.17g" % (i + 1, C4 * z + DZ))
    lines.append("}")
    lines += ["system BandGeneral", "numberer RCM", "constraints Transformation",
              "algorithm Linear", "integrator LoadControl 1.0", "analysis Static",
              "puts \"RC [analyze 1]\""]
    for k in range(1, len(nodes) + 1):
        lines.append('puts "U %d [format %%.17g [nodeDisp %d 1]] [format %%.17g [nodeDisp %d 2]]"'
                     % (k, k, k))
    lines.append('puts "DECK-DONE"')
    with tempfile.TemporaryDirectory(prefix="ladruno_wp294_", ignore_cleanup_errors=True) as td:
        deck = os.path.join(td, "patch.tcl")
        with open(deck, "w", encoding="utf-8") as f:
            f.write("\n".join(lines) + "\n")
        p = subprocess.run([exe, deck], stdin=subprocess.DEVNULL, capture_output=True, text=True, check=False,
                           encoding="utf-8", errors="replace", timeout=120, cwd=td)
    out = p.stdout + "\n" + p.stderr
    assert "DECK-DONE" in out and "RC 0" in out, out[-3000:]
    u_tcl = np.zeros_like(u_py)
    for line in out.splitlines():
        t = line.split()
        if t and t[0] == "U":
            k = int(t[1])
            u_tcl[2 * (k - 1)] = float(t[2])
            u_tcl[2 * (k - 1) + 1] = float(t[3])
    assert np.max(np.abs(u_tcl - u_py)) <= 1e-12 * np.max(np.abs(u_py)), np.max(np.abs(u_tcl - u_py))
