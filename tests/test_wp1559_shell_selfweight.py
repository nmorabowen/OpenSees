"""#1559: ``eleLoad -selfWeight`` on ShellMITC4 and ShellDKGT.

The factors are an acceleration in global axes (``0 0 -9.81`` pushes down) and
the resultant is ``rho*h*A*factors``. Before the fix both elements applied the
load reversed, and ShellDKGT applied twice the weight.

Oracles: the reactions sum to minus the weight vector; a rectangle or triangle
with linear shape functions lumps the load equally on its nodes, so the whole
displacement field equals that of equal nodal loads; a free shell falls with
exactly the factors as its acceleration.
"""
import math
import os
import subprocess
from pathlib import Path

import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

REPO = Path(__file__).resolve().parents[1]
E, NU, H, RHO, SIDE = 2.5e7, 0.2, 0.2, 2.4, 2.0
G = (0.0, 0.0, -9.81)
SKEW_G = (1.3, -2.1, -9.81)     # not aligned with any shell axis
SHELLS = ("ShellMITC4", "ShellDKGT")
# (tilt about x, then turn about z), degrees
ORIENT = {"flat": (0, 0), "sloped": (30, 0), "vertical": (90, 0), "skew": (55, 35)}


def _rot(p, tilt, turn):
    t, a = math.radians(tilt), math.radians(turn)
    x, y, z = p[0], p[1] * math.cos(t), p[1] * math.sin(t)
    return (x * math.cos(a) - y * math.sin(a), x * math.sin(a) + y * math.cos(a), z)


def _mesh(shell, orient="flat", rho=RHO, fixed=True, n=2):
    """n x n squares of side SIDE/n; two triangles each for ShellDKGT.

    Returns (element node lists, element area, edge node tags, all node tags).
    """
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    tag = lambda i, j: 1 + i + j * (n + 1)
    for j in range(n + 1):
        for i in range(n + 1):
            ops.node(tag(i, j), *_rot((i * SIDE / n, j * SIDE / n), *ORIENT[orient]))
    ops.section("ElasticMembranePlateSection", 1, E, NU, H, rho)
    eles = []
    for j in range(n):
        for i in range(n):
            q = [tag(i, j), tag(i + 1, j), tag(i + 1, j + 1), tag(i, j + 1)]
            eles += [q] if shell == "ShellMITC4" else [q[:3], [q[0], q[2], q[3]]]
    for k, nodes in enumerate(eles, 1):
        ops.element(shell, k, *nodes, 1)
    edge = [tag(i, 0) for i in range(n + 1)]
    if fixed:
        for i in edge:
            ops.fix(i, 1, 1, 1, 1, 1, 1)
    area = (SIDE / n) ** 2 / (1 if shell == "ShellMITC4" else 2)
    return eles, area, edge, range(1, (n + 1) ** 2 + 1)


def _self_weight(n_eles, g, pattern=1, series=1):
    ops.timeSeries("Linear", series)
    ops.pattern("Plain", pattern, series)
    for k in range(1, n_eles + 1):
        ops.eleLoad("-ele", k, "-type", "-selfWeight", *g)


def _static(dlam=1.0, steps=1):
    ops.wipeAnalysis()
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.integrator("LoadControl", dlam)
    ops.algorithm("Linear")
    ops.analysis("Static", "-noWarnings")
    assert ops.analyze(steps) == 0


def _reaction(edge):
    ops.reactions()
    return [sum(ops.nodeReaction(i, d) for i in edge) for d in (1, 2, 3)]


def _disp(nodes):
    return [ops.nodeDisp(i, d) for i in nodes for d in range(1, 7)]


def _weight(g, area_total=SIDE * SIDE, rho=RHO):
    return [rho * H * area_total * gi for gi in g]


@pytest.mark.parametrize("g", (G, SKEW_G), ids=("down", "oblique"))
@pytest.mark.parametrize("orient", ORIENT)
@pytest.mark.parametrize("shell", SHELLS)
def test_equals_equal_nodal_loads(shell, orient, g):
    eles, area, edge, nodes = _mesh(shell, orient)
    _self_weight(len(eles), g)
    _static()
    r_sw, u_sw = _reaction(edge), _disp(nodes)
    assert r_sw == pytest.approx([-w for w in _weight(g)], abs=1e-8)

    eles, area, edge, nodes = _mesh(shell, orient)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for ele in eles:
        for i in ele:
            ops.load(i, *[RHO * H * area * gi / len(ele) for gi in g], 0.0, 0.0, 0.0)
    _static()
    assert _reaction(edge) == pytest.approx(r_sw, abs=1e-8)
    u_nodal = _disp(nodes)
    assert u_sw == pytest.approx(u_nodal, abs=1e-9 * max(map(abs, u_nodal)))


@pytest.mark.parametrize("shell", SHELLS)
def test_same_as_brick_body_force(shell):
    eles, _, edge, _ = _mesh(shell)
    _self_weight(len(eles), G)
    _static()
    r_shell, uz_shell = _reaction(edge)[2], ops.nodeDisp(9, 3)

    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for k, (x, y, z) in enumerate(
            [(x, y, z) for z in (0.0, H)
             for x, y in ((0, 0), (SIDE, 0), (SIDE, SIDE), (0, SIDE))], 1):
        ops.node(k, float(x), float(y), z)
    ops.nDMaterial("ElasticIsotropic", 1, E, NU, RHO)
    # a brick's -selfWeight factors multiply its body force (force per volume)
    ops.element("stdBrick", 1, *range(1, 9), 1, *[RHO * gi for gi in G])
    for i in (1, 2, 5, 6):
        ops.fix(i, 1, 1, 1)
    _self_weight(1, (1.0, 1.0, 1.0))
    _static()
    assert r_shell == pytest.approx(_reaction((1, 2, 5, 6))[2], rel=1e-9)
    assert r_shell > 0.0
    assert uz_shell < 0.0 and ops.nodeDisp(7, 3) < 0.0


@pytest.mark.parametrize("shell", SHELLS)
def test_patterns_add_hold_and_remove(shell):
    w = _weight(G)[2]
    eles, _, edge, _ = _mesh(shell)
    _self_weight(len(eles), G, pattern=1, series=1)
    _self_weight(len(eles), G, pattern=2, series=2)
    _static()
    assert _reaction(edge)[2] == pytest.approx(-2.0 * w, rel=1e-9)

    ops.remove("loadPattern", 2)
    _static()                       # pseudo time 2: the Linear factor is 2
    assert _reaction(edge)[2] == pytest.approx(-2.0 * w, rel=1e-9)

    ops.loadConst("-time", 0.0)
    _static()
    assert _reaction(edge)[2] == pytest.approx(-2.0 * w, rel=1e-9)

    ops.remove("loadPattern", 1)
    _static()
    assert _reaction(edge)[2] == pytest.approx(0.0, abs=1e-9)
    assert max(map(abs, _disp(range(1, 10)))) < 1e-9


@pytest.mark.parametrize("shell", SHELLS)
def test_free_fall_acceleration_is_the_factors(shell):
    """Load and inertia together: M*a = rho*h*A*g gives a = g, undamped by betaK."""
    eles, _, _, nodes = _mesh(shell, "skew", fixed=False)
    # a rigid fall has no rotation; holding it removes the zero-energy
    # rotational mode of a free ShellDKGT mesh (rotations carry no inertia)
    for i in nodes:
        ops.fix(i, 0, 0, 0, 1, 1, 1)
    ops.rayleigh(0.0, 1.0e-3, 0.0, 0.0)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for k in range(1, len(eles) + 1):
        ops.eleLoad("-ele", k, "-type", "-selfWeight", *SKEW_G)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.algorithm("Newton")
    ops.test("NormDispIncr", 1.0e-10, 10)
    ops.analysis("Transient", "-noWarnings")
    dt = 1.0e-2
    assert ops.analyze(1, dt) == 0
    # average acceleration from rest with a(0) = 0: u = g*dt^2/4, a = g
    for i in nodes:
        assert [ops.nodeAccel(i, d) for d in (1, 2, 3)] == pytest.approx(SKEW_G, rel=1e-6)
        assert [ops.nodeDisp(i, d) for d in (1, 2, 3)] == pytest.approx(
            [gi * dt * dt / 4.0 for gi in SKEW_G], rel=1e-6)


def _find_exe():
    exe = os.environ.get("LADRUNO_TCL_EXE")
    if exe:
        return exe if Path(exe).exists() else None
    name = "OpenSees.exe" if os.name == "nt" else "OpenSees"
    # Zone-A has build/Release and no dist/
    for cand in (REPO / "build" / "Release" / name, REPO / "build" / "build" / "Release" / name,
                 REPO / "dist" / "bin" / name):
        if cand.exists():
            return str(cand)
    return None


@pytest.mark.skipif(_find_exe() is None,
                    reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
def test_classic_tcl():
    deck = REPO / "tests" / "tcl" / "wp1559_shell_selfweight.tcl"
    proc = subprocess.run([_find_exe(), str(deck)], capture_output=True, text=True,
                          timeout=60, cwd=str(REPO), stdin=subprocess.DEVNULL,
                          env=dict(os.environ, LADRUNO_OPENSEES_QUIET="1"))
    out = proc.stdout + proc.stderr
    assert "SELF-TEST: PASS" in out and proc.returncode == 0, out
