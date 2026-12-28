"""#1620: a constant transverse shear on quads that are not parallelograms.

ASDShellQ4, ShellMITC4 and ShellMITC4Thermal turned the shear strains of the natural
axes to the local axes with the directions of the natural axes at the centre of the
element. On a trapezoid or any other quad that is not a parallelogram those axes turn
from point to point, so a constant shear came out wrong (19 % as a vector on the trapezoid
below) and a mesh whose elements stay distorted did not converge.

Oracles: with w linear and the rotations constant the shear strain is
(dw/dx + ry, dw/dy - rx) everywhere, so Q = 5/6 G h gamma; the plate stiffness written
here from Dvorkin and Bathe (1984) with numpy; the Navier series of a simply supported
Mindlin plate.
"""
import math
import os
import subprocess
from pathlib import Path

import pytest

from _testbed import ops

np = pytest.importorskip("numpy")

pytestmark = [pytest.mark.zone_a]

REPO = Path(__file__).resolve().parents[1]
E, NU, H = 3.0e7, 0.2, 0.3
G = E / 2.0 / (1.0 + NU)
GAMMA_TO_Q = 5.0 / 6.0 * G * H

SHELLS = {
    "ASD": ("ASDShellQ4", ()),
    "ASD-noeas": ("ASDShellQ4", ("-noeas",)),
    "ASD-corotational": ("ASDShellQ4", ("-corotational",)),
    "MITC4": ("ShellMITC4", ()),
    "MITC4-updateBasis": ("ShellMITC4", ("-updateBasis",)),
    "MITC4Thermal": ("ShellMITC4Thermal", ()),
}
# these two re-orient themselves with the displacements: exact to the size of the rotation
FOLLOWS = {"ASD-corotational", "MITC4-updateBasis", "MITC4Thermal"}
QUADS = {
    "rectangle": ((0, 0), (2, 0), (2, 1.2), (0, 1.2)),
    "parallelogram": ((0, 0), (2, 0.3), (2.4, 1.8), (0.4, 1.5)),
    "leaning-back": ((0, 0), (2, 0), (0.5, 1), (-1.5, 1)),
    "trapezoid": ((0, 0), (2, 0), (1.5, 1.5), (0.5, 1.5)),
    "skewed": ((0, 0), (2, 0.2), (1.7, 1.6), (0.3, 1.2)),
    "tapered": ((0, 0), (1, -0.2), (3, 3), (-0.2, 1)),
    # side 4-3 points against side 1-2: the xi axis at the centre is more than 90 degrees
    # away from side 1-2, the local x axis of ASDShellQ4
    "turned-over": ((0, 0), (1, 0), (1.866, 0.5), (3.366, 3.098)),
}
PARALLELOGRAMS = ("rectangle", "parallelogram", "leaning-back")


def _rotation(a, b, c):
    ca, sa, cb, sb, cc, sc = (f(math.radians(v)) for v in (a, b, c) for f in (math.cos, math.sin))
    rz = np.array([[ca, -sa, 0], [sa, ca, 0], [0, 0, 1]])
    ry = np.array([[cb, 0, sb], [0, 1, 0], [-sb, 0, cb]])
    rx = np.array([[1, 0, 0], [0, cc, -sc], [0, sc, cc]])
    return rz @ ry @ rx


PLANES = {"flat": np.eye(3), "in-space": _rotation(35.0, -50.0, 20.0)}


def _model(shell, xyz, quads, h=H, extra=()):
    name, options = SHELLS[shell]
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.section("ElasticMembranePlateSection", 1, E, NU, h, 0.0)
    for i, p in enumerate(xyz, 1):
        ops.node(i, *map(float, p))
    for e, q in enumerate(quads, 1):
        ops.element(name, e, *[int(n) + 1 for n in q], 1, *options, *extra)


def _move(u, free=()):
    """Impose u (nodes x 6), but for the (node, dof) pairs in free."""
    n = len(u)
    # one free node on springs, so that there is always an equation
    ops.node(n + 1, 0.0, 0.0, 0.0)
    ops.node(n + 2, 0.0, 0.0, 0.0)
    ops.fix(n + 2, *[1] * 6)
    ops.uniaxialMaterial("Elastic", 1, 1.0)
    ops.element("zeroLength", 10**6, n + 1, n + 2, "-mat", *[1] * 6, "-dir", *range(1, 7))
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for i in range(n):
        for d in range(6):
            if (i, d) not in free:
                ops.sp(i + 1, d + 1, float(u[i, d]))
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1e-14, 20, 0, 2)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static", "-noWarnings")
    assert ops.analyze(1) == 0


def _field(xy, R, grad=(0.0, 0.0), rot=(0.0, 0.0)):
    """w = grad.x and constant rotations, in the plane, turned to global axes."""
    u = np.zeros((len(xy), 6))
    for i, (x, y) in enumerate(xy):
        u[i, :3] = R @ (0.0, 0.0, grad[0] * x + grad[1] * y)
        u[i, 3:] = R @ (rot[0], rot[1], 0.0)
    return u


def _q_exact(xy, gamma):
    """Q in the section axes: x goes from the middle of side 1-4 to that of side 2-3."""
    p = np.asarray(xy, float)
    x = p[1] + p[2] - p[0] - p[3]
    x /= math.hypot(*x)
    return GAMMA_TO_Q * np.array((x @ gamma, -x[1] * gamma[0] + x[0] * gamma[1]))


def _area(xy):
    (ax, ay), (bx, by), (cx, cy), (dx, dy) = xy
    return 0.5 * ((cx - ax) * (dy - by) - (dx - bx) * (cy - ay))


def _stiffness(initial=False):
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0, 1, 0, 2)
    ops.algorithm("Linear")
    # the third factor takes getTangentStiff, the fourth getInitialStiff
    ops.integrator("GimmeMCK", 0.0, 0.0, *((0.0, 1.0) if initial else (1.0, 0.0)))
    ops.analysis("Transient", "-noWarnings")
    ops.analyze(1, 0.0)      # the free element is singular: only the assembled matrix is of use
    k = np.array(ops.printA("-ret"))
    n = round(math.sqrt(k.size))
    return k.reshape(n, n)


# ---------------------------------------------------------------- one element

@pytest.mark.parametrize("plane", PLANES)
@pytest.mark.parametrize("quad", QUADS)
@pytest.mark.parametrize("shell", SHELLS)
def test_constant_shear_on_one_quad(shell, quad, plane):
    xy, R, s = QUADS[quad], PLANES[plane], 1e-9
    grad, rot = np.array((3.0, -2.0)) * s, np.array((0.7, 1.9)) * s
    gamma = np.array((grad[0] + rot[1], grad[1] - rot[0]))
    q = _q_exact(xy, gamma)

    _model(shell, [R @ (x, y, 0.0) for x, y in xy], [(0, 1, 2, 3)])
    _move(_field(xy, R, grad, rot))
    stress = np.array(ops.eleResponse(1, "stresses")).reshape(4, 8)
    tol = (1e-7 if shell in FOLLOWS else 1e-12) * np.linalg.norm(q)
    assert abs(stress[:, 6:] - q).max() < tol
    assert abs(stress[:, 3:6]).max() < tol
    # the nodal forces do the work of that shear on any motion of the same kind
    f = np.array(ops.eleResponse(1, "forces")).reshape(4, 6)
    for dg, dr in (((1, 0), (0, 0)), ((0, 1), (0, 0)), ((0, 0), (1, 0)), ((0, 0), (0, 1))):
        work = (f * _field(xy, R, dg, dr)).sum()
        exact = GAMMA_TO_Q * _area(xy) * (gamma @ (dg[0] + dr[1], dg[1] - dr[0]))
        assert abs(work - exact) < 10 * tol * _area(xy)


def _dvorkin_bathe(xy):
    """12 x 12 plate stiffness (w, rx, ry): bilinear bending and the four shear tying points."""
    p = np.asarray(xy, float)
    sxi, seta = np.array((-1, 1, 1, -1)), np.array((-1, -1, 1, 1))

    def at(xi, eta):
        n = (1 + sxi * xi) * (1 + seta * eta) / 4
        dn = np.array((sxi * (1 + seta * eta), seta * (1 + sxi * xi))) / 4
        return n, dn, dn @ p            # rows of the last: tangents along xi and eta

    def covariant(xi, eta, k):
        n, dn, t = at(xi, eta)
        row = np.zeros(12)
        row[0::3], row[1::3], row[2::3] = dn[k], -n * t[k, 1], n * t[k, 0]
        return row

    bottom, top = covariant(0, -1, 0), covariant(0, 1, 0)
    left, right = covariant(-1, 0, 1), covariant(1, 0, 1)
    D = E * H**3 / 12 / (1 - NU**2) * np.array(((1, NU, 0), (NU, 1, 0), (0, 0, (1 - NU) / 2)))
    K, g = np.zeros((12, 12)), 1 / math.sqrt(3)
    for xi in (-g, g):
        for eta in (-g, g):
            _, dn, t = at(xi, eta)
            d = np.linalg.solve(t, dn)
            shear = np.linalg.solve(t, np.array((((1 - eta) * bottom + (1 + eta) * top) / 2,
                                                 ((1 - xi) * left + (1 + xi) * right) / 2)))
            bend = np.zeros((3, 12))
            bend[0, 2::3], bend[1, 1::3] = d[0], -d[1]
            bend[2, 2::3], bend[2, 1::3] = d[1], -d[0]
            K += (bend.T @ D @ bend + GAMMA_TO_Q * shear.T @ shear) * np.linalg.det(t)
    return K


@pytest.mark.parametrize("initial", (False, True), ids=("tangent", "initial"))
@pytest.mark.parametrize("quad", QUADS)
@pytest.mark.parametrize("shell", ("ASD-noeas", "MITC4", "MITC4Thermal"))
def test_stiffness_is_that_of_dvorkin_and_bathe(shell, quad, initial):
    """The MITC4 shells write the shear a second time in getInitialStiff."""
    xy = QUADS[quad]
    _model(shell, [(x, y, 0.0) for x, y in xy], [(0, 1, 2, 3)])
    plate = [6 * n + d for n in range(4) for d in (2, 3, 4)]
    K, ref = _stiffness(initial)[np.ix_(plate, plate)], _dvorkin_bathe(xy)
    assert abs(K - ref).max() < 1e-11 * abs(ref).max()


@pytest.mark.parametrize("plane", PLANES)
@pytest.mark.parametrize("quad", QUADS)
@pytest.mark.parametrize("shell", SHELLS)
def test_stiffness_is_symmetric_with_six_rigid_modes(shell, quad, plane):
    R = PLANES[plane]
    xyz = np.array([R @ (x, y, 0.0) for x, y in QUADS[quad]])
    _model(shell, xyz, [(0, 1, 2, 3)])
    K = _stiffness()
    assert abs(K - K.T).max() < 1e-12 * abs(K).max()
    rigid = np.zeros((24, 6))
    for i, p in enumerate(xyz):
        rigid[6 * i:6 * i + 3, :3] = np.eye(3)
        rigid[6 * i + 3:6 * i + 6, 3:] = np.eye(3)
        for k in range(3):
            rigid[6 * i:6 * i + 3, 3 + k] = np.cross(np.eye(3)[k], p)
    assert abs(K @ rigid).max() < 1e-11 * abs(K).max()
    values = np.linalg.eigvalsh((K + K.T) / 2)
    assert (abs(values) < 1e-10 * values[-1]).sum() == 6


# --------------------------------------------------------------------- meshes

# the patch of MacNeal and Harder (1985): five quads, none a parallelogram
PATCH_XY = ((0, 0), (0.24, 0), (0.24, 0.12), (0, 0.12),
            (0.04, 0.02), (0.18, 0.03), (0.16, 0.08), (0.08, 0.08))
PATCH_QUADS = ((0, 1, 5, 4), (1, 2, 6, 5), (7, 6, 2, 3), (0, 4, 7, 3), (4, 5, 6, 7))


@pytest.mark.parametrize("plane", PLANES)
@pytest.mark.parametrize("shell", ("ASD", "ASD-noeas", "MITC4"))
def test_shear_patch(shell, plane):
    """Rotations held at a constant value: the inner nodes must find the plane w themselves."""
    R, grad, rot = PLANES[plane], np.array((3e-4, -2e-4)), np.array((5e-5, 1e-4))
    u = _field(PATCH_XY, R, grad, rot)
    _model(shell, [R @ (x, y, 0.0) for x, y in PATCH_XY], PATCH_QUADS)
    inner = range(4, 8)
    if plane == "flat":
        _move(u, {(i, 2) for i in inner})
        found = np.array([ops.nodeDisp(i + 1) for i in range(8)])
        assert abs(found - u).max() < 1e-12 * abs(u).max()
    else:                       # w is not a global DOF there: impose it, the forces must vanish
        _move(u)
    gamma = np.array((grad[0] + rot[1], grad[1] - rot[0]))
    normal = np.zeros(8)
    for e, quad in enumerate(PATCH_QUADS, 1):
        q = _q_exact([PATCH_XY[n] for n in quad], gamma)
        stress = np.array(ops.eleResponse(e, "stresses")).reshape(4, 8)
        assert abs(stress[:, 6:] - q).max() < 1e-11 * np.linalg.norm(q)
        f = np.array(ops.eleResponse(e, "forces")).reshape(4, 6)
        normal[list(quad)] += f[:, :3] @ R[:, 2]
    assert abs(normal[4:]).max() < 1e-11 * abs(normal[:4]).max()


@pytest.mark.parametrize("shell", ("ASD", "ASD-noeas", "MITC4"))
def test_bending_patch(shell):
    """Constant curvatures; the inner nodes are free. Exact before #1620 too."""
    kx, ky, kxy = 2e-3, -1e-3, 3e-3
    u = np.zeros((8, 6))
    for i, (x, y) in enumerate(PATCH_XY):
        u[i, 2] = (kx * x * x + ky * y * y + kxy * x * y) / 2
        u[i, 3], u[i, 4] = ky * y + kxy * x / 2, -(kx * x + kxy * y / 2)
    _model(shell, [(x, y, 0.0) for x, y in PATCH_XY], PATCH_QUADS)
    _move(u, {(i, d) for i in range(4, 8) for d in (2, 3, 4)})
    found = np.array([ops.nodeDisp(i + 1) for i in range(8)])
    assert abs(found - u).max() < 1e-11 * abs(u).max()
    for e in range(1, 6):
        assert abs(np.array(ops.eleResponse(e, "stresses")).reshape(4, 8)[:, 6:]).max() < 1e-7


def _series(a, h, terms=400):
    """Integral of w over a simply supported square Mindlin plate under a unit load (Navier)."""
    D, S = E * h**3 / 12 / (1 - NU**2), 5 / 6 * G * h
    m = np.arange(1, terms, 2)[:, None]
    n = m.T
    k2 = (math.pi / a) ** 2 * (m * m + n * n)
    return (64 * a * a / math.pi**4 / (m * n) ** 2 * (1 / (D * k2 * k2) + 1 / (S * k2))).sum()


def _plate(shell, n, a=1.0, h=0.2, shift=0.25):
    """Trapezoids at every size: the odd lines of nodes zigzag by shift times the element."""
    xy = np.array([(i * a / n, (j + (shift * (-1) ** i if j % 2 else 0.0)) * a / n)
                   for j in range(n + 1) for i in range(n + 1)])
    quads = [(k, k + 1, k + n + 2, k + n + 1) for j in range(n) for i in range(n)
             for k in (i + j * (n + 1),)]
    _model(shell, [(x, y, 0.0) for x, y in xy], quads, h)
    for j in range(n + 1):
        for i in range(n + 1):
            on_x, on_y = i in (0, n), j in (0, n)      # w = 0 and no rotation along the edge
            ops.fix(1 + i + j * (n + 1), 1, 1, int(on_x or on_y), int(on_x), int(on_y), 1)
    load, g = np.zeros(len(xy)), 1 / math.sqrt(3)
    sxi, seta = np.array((-1, 1, 1, -1)), np.array((-1, -1, 1, 1))
    for q in quads:
        for xi in (-g, g):
            for eta in (-g, g):
                N = (1 + sxi * xi) * (1 + seta * eta) / 4
                dN = np.array((sxi * (1 + seta * eta), seta * (1 + sxi * xi))) / 4
                load[list(q)] += N * np.linalg.det(dN @ xy[list(q)])
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for i, f in enumerate(load, 1):
        ops.load(i, 0.0, 0.0, float(f), 0.0, 0.0, 0.0)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static", "-noWarnings")
    assert ops.analyze(1) == 0
    return sum(f * ops.nodeDisp(i, 3) for i, f in enumerate(load, 1)) / _series(a, h) - 1.0


@pytest.mark.parametrize("shell", ("ASD", "MITC4"))
def test_thick_plate_converges_on_a_mesh_that_stays_distorted(shell):
    errors = [_plate(shell, n) for n in (8, 16, 32)]
    # second order: halving the elements leaves a quarter of the error. The limit of the
    # sequence was 0.26 % from the series before #1620
    assert errors[1] / errors[0] < 0.27 and errors[2] / errors[1] < 0.27, errors
    assert abs(4 * errors[2] - errors[1]) / 3 < 2e-4, errors


# ---------------------------------------------------------------- classic Tcl

def _find_exe():
    exe = os.environ.get("LADRUNO_TCL_EXE")
    if exe:
        return exe if Path(exe).exists() else None
    name = "OpenSees.exe" if os.name == "nt" else "OpenSees"
    for cand in (REPO / "build" / "Release" / name, REPO / "build" / "build" / "Release" / name,
                 REPO / "dist" / "bin" / name):
        if cand.exists():
            return str(cand)
    return None


@pytest.mark.skipif(_find_exe() is None,
                    reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
def test_classic_tcl():
    deck = REPO / "tests" / "tcl" / "wp1620_mitc4_shear.tcl"
    proc = subprocess.run([_find_exe(), str(deck)], capture_output=True, text=True,
                          timeout=60, cwd=str(REPO), stdin=subprocess.DEVNULL,
                          env=dict(os.environ, LADRUNO_OPENSEES_QUIET="1"))
    out = proc.stdout + proc.stderr
    assert "SELF-TEST: PASS" in out and proc.returncode == 0, out
