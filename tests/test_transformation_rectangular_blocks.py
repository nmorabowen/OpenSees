"""#1690: `constraints Transformation` where the constrained nodes of one element have different numbers of DOFs.

For such an element the handler forms T(i)' K(i,j) T(j), and the block K(i,j) between node i and node j is not square.
`Matrix::addMatrixTripleProduct` counted the columns of this block to its number of rows. A block 3x6 lost its last
columns and met the wrong columns of T(j), and with a block 6x3 the loop read behind both matrices in the memory: a wrong
tangent, mass and damping, another one in each process, with return code 0.

The right number never comes from the product under test. It is the closed form of a cantilever, or the matrix of the
model without the ties, condensed here with numpy, or `constraints Lagrange`, or the same model with equal numbers of DOFs.

"Before" in a test is the build before the repair (6453360f3). `FILLS`: the free memory of the process is filled with
this number before the model is made, so that what lies behind a matrix is not zero. None leaves it as it is. In 30 runs of
that build 42 tests failed each time. Of the body with the 6-DOF node first, two tests with nan failed in 26 and 28 runs, and
the four with None in none of them: there 3 of 40 processes were wrong in another series.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS))
import ladruno_restore_harness as H                                                               # noqa: E402

pytestmark = pytest.mark.zone_a

ME = "test_transformation_rectangular_blocks"
FILLS = (None, float("nan"))
UPSTREAM = TESTS / "transformation" / "test_quadup_shear_column.tcl"


def _child(deck, tmp, **args):
    return H.child(ME, deck, tmp, **args)[0]


def _fill(x):
    if x is not None:
        import numpy as np
        keep = [np.full(n, x) for n in range(1, 130) for _ in range(600)]
        del keep


def _near(got, want, tol, what=""):
    assert len(got) == len(want) and all(x == x for x in got), "%s: %s" % (what, got)
    off = H.off(got, want)
    assert off <= tol, "%s: off by %.3g\ngot  %s\nwant %s" % (what, off, got, want)


# --------------------------------------------------------------------------- #
#  A rigid body over a node with 6 DOFs and a node with 3                     #
# --------------------------------------------------------------------------- #

E, G, A, JX, IY, IZ = 1.0e4, 4.0e3, 0.5, 0.03, 0.02, 0.01
TOP, FAR = (0.0, 0.0, 1.0), (1.0, 0.5, 1.2)
LOAD = (1.0, 2.0, 3.0, 0.1, 0.2, 0.3)
COM = 9000002                                              # the node that the body makes at its centre of mass


def _column_and_body(ops, slaves, ndf, *beam):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.fix(1, *[1] * 6)
    ops.node(2, *TOP)
    ops.node(3, *FAR, "-ndf", ndf)
    ops.geomTransf("Linear", 1, 1.0, 0.0, 0.0)
    ops.element("elasticBeamColumn", 1, 1, 2, A, E, G, JX, IY, IZ, 1, *beam)
    ops.element("LadrunoRigidBody", 2, 2, *slaves, "-mass", 1.0)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, *LOAD)


def _analysis(ops, handler, integrator, algorithm="Linear", tol=1.0e-12):
    ops.wipeAnalysis()
    ops.constraints(*handler)
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", tol, 20, 0)
    ops.algorithm(algorithm)
    ops.integrator(*integrator)
    ops.analysis("Static" if integrator[0] == "LoadControl" else "Transient")


def deck_body_static(ops, tmp, slaves, fill):
    _fill(fill)
    _column_and_body(ops, slaves, 3)
    _analysis(ops, ("Transformation",), ("LoadControl", 1.0))
    assert ops.analyze(1) == 0
    return ops.nodeDisp(COM)


def _cantilever():
    """Closed form: the tip of the column (local y is -Y, local z is X), carried to the centre of mass."""
    px, py, pz, mx, my, mz = LOAD
    tip = [px / (3 * E * IY) + my / (2 * E * IY), py / (3 * E * IZ) - mx / (2 * E * IZ), pz / (E * A)]
    rot = [-py / (2 * E * IZ) + mx / (E * IZ), px / (2 * E * IY) + my / (E * IY), mz / (G * JX)]
    d = [(b - a) / 2 for a, b in zip(TOP, FAR)]
    arm = [rot[1] * d[2] - rot[2] * d[1], rot[2] * d[0] - rot[0] * d[2], rot[0] * d[1] - rot[1] * d[0]]
    return [u + v for u, v in zip(tip, arm)] + rot


@pytest.mark.parametrize("fill", FILLS)
@pytest.mark.parametrize("slaves", [(3, 2), (2, 3)], ids=["3-DOF node first", "6-DOF node first"])
def test_rigid_body_static(slaves, fill, tmp_path):
    _near(_child("body_static", tmp_path, slaves=slaves, fill=fill), _cantilever(), 1e-9)


# --------------------------------------------------------------------------- #
#  Elements with different numbers of DOFs at their nodes, and tied nodes     #
# --------------------------------------------------------------------------- #
#  A model returns (loads, ties): loads {node: values}, ties [(retained node, constrained node, DOFs, arm)].
#  `arm` None is an equalDOF, else the vector from the retained to the constrained node of a rigid link.

def _ties(ops, tied, ties):
    if tied:
        for r, c, dofs, arm in ties:
            if arm is None:
                ops.equalDOF(r, c, *dofs)
            else:
                ops.rigidLink("beam", r, c)
    return ties


def _loads(ops, loads):
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for q, values in loads.items():
        ops.load(q, *values)
    return loads


def _quadup(ops, tied):
    """9_4_QuadUP: 3 DOFs at the corners and 2 at the other nodes. The right side and the top are tied to the left side."""
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    for q, x, y in ((1, 0.0, 0.0), (2, 1.0, 0.0), (3, 1.0, 1.0), (4, 0.0, 1.0)):
        ops.node(q, x, y)
        ops.fix(q, *((1, 1, 0) if y == 0.0 else (0, 0, 1)))
    for q, x, y in ((5, 0.5, 0.0), (6, 1.0, 0.5), (7, 0.5, 1.0), (8, 0.0, 0.5), (9, 0.5, 0.5)):
        ops.node(q, x, y, "-ndf", 2)
    ties = _ties(ops, tied, [(4, 3, (1, 2), None), (8, 6, (1, 2), None), (4, 7, (1, 2), None)])
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.fix(5, 1, 1)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e4, 0.3, 2.0)
    ops.element("9_4_QuadUP", 1, *range(1, 10), 1.0, 1, 2.2e6, 1.0, 1.0e-3, 1.0e-3)
    return _loads(ops, {8: (0.0, 5.0), 9: (10.0, 0.0)}), ties


CUBE = ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1))
EDGES = ((1, 2), (2, 3), (3, 4), (4, 1), (5, 6), (6, 7), (7, 8), (8, 5), (1, 5), (2, 6), (3, 7), (4, 8))


def _brickup(ops, tied):
    """20_8_BrickUP: 4 DOFs at the corners and 3 at the other nodes. The side x = 1 is tied to the side x = 0."""
    ops.model("basic", "-ndm", 3, "-ndf", 4)
    at = {}
    for q, x in enumerate(CUBE, 1):
        at[q] = x
        ops.node(q, *map(float, x))
        ops.fix(q, *((0, 0, 0, 1) if x[2] else (1, 1, 1, 0)))
    for q, (a, b) in enumerate(EDGES, 9):
        at[q] = tuple((u + v) / 2 for u, v in zip(at[a], at[b]))
        ops.node(q, *at[q], "-ndf", 3)
    side = {x[1:]: q for q, x in at.items() if x[0] == 0}
    ties = _ties(ops, tied, [(side[x[1:]], q, (1, 2, 3), None) for q, x in at.items() if x[0] == 1 and x[2]])
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for q in at:
        if q > 8 and at[q][2] == 0:
            ops.fix(q, 1, 1, 1)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e4, 0.3, 2.0)
    ops.element("20_8_BrickUP", 1, *at, 1, 2.2e6, 1.0, 1.0e-3, 1.0e-3, 1.0e-3)
    return _loads(ops, {17: (3.0, 2.0, 5.0), 16: (0.0, 4.0, -6.0), 13: (10.0, 0.0, 0.0)}), ties


def _taylor_hood(ops, tied):
    """Two LadrunoUP T6 with the pressure at the corners only: 3 and 2 DOFs. The right side is tied to the left side."""
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    for q, x, y in ((1, 0.0, 0.0), (2, 1.0, 0.0), (3, 1.0, 1.0), (4, 0.0, 1.0)):
        ops.node(q, x, y)
        ops.fix(q, *((1, 1, 0) if y == 0.0 else (0, 0, 1)))
    for q, x, y in ((5, 0.5, 0.0), (6, 1.0, 0.5), (7, 0.5, 1.0), (8, 0.0, 0.5), (9, 0.5, 0.5)):
        ops.node(q, x, y, "-ndf", 2)
    ties = _ties(ops, tied, [(4, 3, (1, 2), None), (8, 6, (1, 2), None)])
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.fix(5, 1, 1)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e4, 0.3, 2.0)
    for e, nodes in ((1, (1, 2, 3, 5, 6, 9)), (2, (1, 3, 4, 9, 7, 8))):
        ops.element("LadrunoUP", e, *nodes, 1, "-Kf", 2.2e6, "-poro", 0.4, "-rhoF", 1.0, "-perm", 1.0e-3, 1.0e-3,
                    "-pOrder", "linear")
    return _loads(ops, {8: (0.0, 5.0), 9: (10.0, 0.0)}), ties


def _pile(ops, tied, tie_element, copies=1):
    """A brick (3 DOFs at a node) and a beam with 6 DOFs on top of it. An element ties the foot of the beam to the top
    of the brick. The foot is also the end of a rigid link, and the top nodes of the brick are tied to each other.
    `copies`: so many equal tie elements in the place of one, with the same sum of their stiffness."""
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for q, x in enumerate(CUBE, 1):
        ops.node(q, *map(float, x))
        if x[2] == 0:
            ops.fix(q, 1, 1, 1)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e4, 0.3, 2.0)
    ops.element("LadrunoBrick", 1, *range(1, 9), 1)
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    x, y = 0.4, 0.3
    ops.node(20, x, y, 1.0)
    ops.node(21, x, y, 2.0)
    ops.node(22, 0.9, 0.2, 1.4)
    ops.node(23, 0.9, 0.2, 2.4)
    ops.fix(23, *[1] * 6)
    ops.geomTransf("Linear", 1, 1.0, 0.0, 0.0)
    for e, a, b in ((2, 20, 21), (3, 22, 23)):
        ops.element("elasticBeamColumn", e, a, b, A, E, G, JX, IY, IZ, 1, "-mass", 0.7)
    for e in range(4, 4 + copies):
        if tie_element == "ASDEmbeddedNodeElement":
            ops.element(tie_element, e, 20, 5, 6, 7, "-rot", "-K", 1.0e6 / copies)
        else:
            shape = ("-shape", (1 - x) * (1 - y), x * (1 - y), x * y, (1 - x) * y)
            ops.element(tie_element, e, 20, 4, 5, 6, 7, 8, *(shape if tie_element == "LadrunoEmbeddedNode" else ()),
                        "-k", 1.0e6 / copies)
    ties = _ties(ops, tied, [(22, 20, (1, 2, 3, 4, 5, 6), (x - 0.9, y - 0.2, -0.4)), (5, 6, (1, 2, 3), None), (8, 7, (1, 2), None)])
    return _loads(ops, {21: (3.0, 2.0, -5.0, 0.3, 0.1, 0.2), 5: (1.0, 4.0, 2.0)}), ties


TIES = ("LadrunoEmbeddedNode", "ASDEmbeddedNodeElement", "LadrunoKinematicCoupling", "LadrunoDistributingCoupling")
MODELS = {"9_4_QuadUP": _quadup, "20_8_BrickUP": _brickup, "LadrunoUP": _taylor_hood,
          **{name: (lambda ops, tied, name=name: _pile(ops, tied, name)) for name in TIES}}
STATIC = ("LoadControl", 1.0)
NEWMARK = ("Newmark", 0.5, 0.25)
DT = 0.01
POROUS = ("9_4_QuadUP", "20_8_BrickUP", "LadrunoUP")      # no static analysis: the pressure has no stiffness


def _build(ops, name, tied=True):
    ops.wipe()
    return MODELS[name](ops, tied)


def _disp(ops):
    return [x for q in ops.getNodeTags() for x in ops.nodeDisp(q)]


def _by_hand(ops, name, factors):
    """The model without the ties under `constraints Plain`: (A for the factors (m, c, k), the matrix of the ties, the loads,
    a function that gives the displacements of all nodes for the unknowns that are left)."""
    import numpy as np
    loads, ties = _build(ops, name, tied=False)
    _analysis(ops, ("Plain",), ("GimmeMCK", *factors))
    ops.analyze(1, 0.0)
    n = ops.systemSize()
    a = np.array(ops.printA("-ret")).reshape(n, n, order="F")
    eq = {q: ops.nodeDOFs(q) for q in ops.getNodeTags()}
    p = np.zeros(n)
    for q, values in loads.items():
        for i, v in zip(eq[q], values):
            if i >= 0:
                p[i] = v
    t = np.eye(n)
    gone = []
    for r, c, dofs, arm in ties:
        g = np.eye(6)
        if arm is not None:
            dx, dy, dz = arm
            g[:3, 3:] = [[0, dz, -dy], [-dz, 0, dx], [dy, -dx, 0]]
        for d in dofs:
            i = eq[c][d - 1]
            gone.append(i)
            t[i] = 0.0
            for e, j in enumerate(eq[r]):
                if j >= 0:
                    t[i, j] = g[d - 1, e] if arm is not None else float(d - 1 == e)
    t = np.delete(t, gone, axis=1)

    def disp(x):
        u = t @ x
        return [float(u[i]) if i >= 0 else 0.0 for q in eq for i in eq[q]]
    return a, t, p, disp


def deck_hand(ops, tmp, name):
    """One step by hand: the static one, or the first one of Newmark from rest."""
    import numpy as np
    a, t, p, disp = _by_hand(ops, name, (4 / DT ** 2, 2 / DT, 1.0) if name in POROUS else (0.0, 0.0, 1.0))
    return disp(np.linalg.solve(t.T @ a @ t, t.T @ p))


def deck_steps(ops, tmp, name, handler, algorithm="Linear", fill=None, n=1, integrator=None):
    _fill(fill)
    _build(ops, name)
    integrator = integrator or (NEWMARK if name in POROUS else STATIC)
    _analysis(ops, handler, integrator, algorithm, tol=1e-9)
    for _ in range(n):
        assert ops.analyze(1, *(() if integrator[0] == "LoadControl" else (DT,))) == 0
    return _disp(ops), ops.testIter()


@pytest.mark.parametrize("fill", FILLS)
@pytest.mark.parametrize("name", MODELS)
def test_one_step_by_hand(name, fill, tmp_path):
    want = _child("hand", tmp_path, name=name)
    got, _ = _child("steps", tmp_path, name=name, handler=("Transformation",), fill=fill)
    _near(got, want, 1e-7, name)


@pytest.mark.parametrize("name", MODELS)
def test_newton_needs_two_iterations(name, tmp_path):
    """Three steps of Newmark, or the static one. Before, Newton needed more, or did not converge in 20."""
    n = 3 if name in POROUS else 1
    want, _ = _child("steps", tmp_path, name=name, handler=("Lagrange",), algorithm="Newton", n=n)
    got, iterations = _child("steps", tmp_path, name=name, handler=("Transformation",), algorithm="Newton", n=n)
    _near(got, want, 1e-7, name)
    assert iterations == 2


def deck_threads(ops, tmp, name):
    ops.ladrunoThreads(4)
    out = []
    for _ in range(60):
        ops.wipe()
        _pile(ops, True, name, copies=400)
        _analysis(ops, ("Transformation",), STATIC)
        assert ops.analyze(1) == 0
        out.append(_disp(ops))
    return out


def test_threaded_element_loops(tmp_path):
    """The product has its own work area in each thread (WP-192). The one of upstream is shared by all of them."""
    name = "ASDEmbeddedNodeElement"
    want = _child("hand", tmp_path, name=name)
    for got in _child("threads", tmp_path, name=name):
        _near(got, want, 1e-7, name)


def deck_eigen(ops, tmp, name, way):
    import numpy as np
    if way == "hand":
        k, t, _, _ = _by_hand(ops, name, (0.0, 0.0, 1.0))
        m = _by_hand(ops, name, (1.0, 0.0, 0.0))[0]
        mu = np.linalg.eigvals(np.linalg.solve(t.T @ k @ t, t.T @ m @ t))      # 1/lambda: some unknowns have no mass
        return [float(1 / x) for x in sorted(mu.real)[::-1][:3]]
    _build(ops, name)
    ops.constraints("Transformation")
    out = ops.eigen("-fullGenLapack", 3)
    print(flush=True)                                      # the warning of this solver has no end of line
    return out


@pytest.mark.parametrize("name", TIES)
def test_eigenvalues(name, tmp_path):
    _near(_child("eigen", tmp_path, name=name, way="code"), _child("eigen", tmp_path, name=name, way="hand"), 1e-6, name)


@pytest.mark.parametrize("integrator", [("AlphaOS", 0.8), ("AlphaOSGeneralized", 0.6), NEWMARK], ids=lambda x: x[0])
def test_transient_of_a_pile(integrator, tmp_path):
    """Five steps. AlphaOS multiplies the tangent of each element with a displacement (getK_Force) as well."""
    name = "LadrunoKinematicCoupling"
    want, _ = _child("steps", tmp_path, name=name, handler=("Lagrange",), integrator=integrator, n=5)
    got, _ = _child("steps", tmp_path, name=name, handler=("Transformation",), integrator=integrator, n=5)
    _near(got, want, 1e-6, name)


def deck_ddm(ops, tmp, handler, alpha, ddm):
    """The settlement of node 8 after 3 steps, or its derivative with respect to the Biot coefficient of element 1."""
    _build(ops, "LadrunoUP")
    ops.parameter(1, "element", 1, "biotAlpha")
    ops.updateParameter(1, alpha)
    _analysis(ops, handler, NEWMARK, "Newton", tol=1e-11)
    if ddm:
        ops.sensitivityAlgorithm("-computeAtEachStep")
    assert ops.analyze(3, DT) == 0
    return [ops.sensNodeDisp(q, d, 1) if ddm else ops.nodeDisp(q, d) for q in (8, 9) for d in (1, 2)]


def test_sensitivity(tmp_path):
    """The derivative is solved with the tangent, so it was wrong also where Newton had converged to the right answer."""
    h = 1e-3
    a, b = (_child("ddm", tmp_path, handler=("Lagrange",), alpha=0.9 + s * h, ddm=False) for s in (-1, 1))
    want = [(y - x) / (2 * h) for x, y in zip(a, b)]
    _near(_child("ddm", tmp_path, handler=("Transformation",), alpha=0.9, ddm=True), want, 1e-5)


# --------------------------------------------------------------------------- #
#  The rigid body in a transient analysis                                     #
# --------------------------------------------------------------------------- #

def deck_body_run(ops, tmp, slaves, ndf, integrator, fill=None):
    """A column with a consistent mass, a truss at the far node, and the body of both tops."""
    _fill(fill)
    _column_and_body(ops, slaves, ndf, "-mass", 0.4, "-cMass")
    ops.node(4, 2.0, 0.3, 0.0, "-ndf", ndf)
    ops.fix(4, *[1] * ndf)
    ops.uniaxialMaterial("Elastic", 1, 1.0e3)
    ops.model("basic", "-ndm", 3, "-ndf", ndf)
    ops.element("Truss", 3, 4, 3, 1.0, 1, "-rho", 0.2)
    _analysis(ops, ("Transformation",), integrator)
    for _ in range(20):
        assert ops.analyze(1, 5.0e-4) == 0
    return ops.nodeDisp(COM) + ops.nodeDisp(2) + ops.nodeDisp(3)[:3]


@pytest.mark.parametrize("fill", FILLS)
@pytest.mark.parametrize("slaves", [(3, 2), (2, 3)], ids=["3-DOF node first", "6-DOF node first"])
@pytest.mark.parametrize("integrator", [("CentralDifferenceLadruno",), ("ExplicitBathe", 0.54), NEWMARK], ids=lambda x: x[0])
def test_rigid_body_transient(integrator, slaves, fill, tmp_path):
    """The same body with 6 DOFs at both nodes has square blocks only. This compares the two bodies and does not prove the number:
    the body keeps its rotation outside the equations, and two rigid links in its place give another one (quirk WP-1690)."""
    want = _child("body_run", tmp_path, slaves=slaves, ndf=6, integrator=integrator)
    _near(_child("body_run", tmp_path, slaves=slaves, ndf=3, integrator=integrator, fill=fill), want, 1e-9, integrator[0])


# --------------------------------------------------------------------------- #
#  Classic Tcl                                                                #
# --------------------------------------------------------------------------- #

TCL = """
model basic -ndm 3 -ndf 6
node 1 0. 0. 0.; fix 1 1 1 1 1 1 1; node 2 0. 0. 1.; node 3 1. .5 1.2 -ndf 3
geomTransf Linear 1 1. 0. 0.
element elasticBeamColumn 1 1 2 .5 1e4 4e3 .03 .02 .01 1
element LadrunoRigidBody 2 2 3 2 -mass 1.
timeSeries Constant 1
pattern Plain 1 1 { load 2 1. 2. 3. .1 .2 .3 }
constraints Transformation; numberer Plain; system FullGeneral; algorithm Linear
integrator LoadControl 1.; analysis Static; analyze 1
puts "COM [nodeDisp 9000002]"
puts DECK-END
"""


@H.needs_tcl
def test_classic_tcl_rigid_body(tmp_path):
    _near(H.tcl_values(H.tcl(TCL, tmp_path), "COM"), _cantilever(), 1e-9)


@H.needs_tcl
def test_upstream_shear_column(tmp_path):
    """The test that came with the repair of upstream, as it is."""
    import os
    env = dict(os.environ)
    lib = TESTS.parent / "dist" / "lib" / "tcl8.6"
    if "TCL_LIBRARY" not in env and lib.exists():
        env["TCL_LIBRARY"] = str(lib)
    p = subprocess.run([H.tcl_exe(), str(UPSTREAM)], cwd=str(tmp_path), env=env, stdin=subprocess.DEVNULL,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, encoding="utf-8", errors="replace", timeout=120)
    assert p.returncode == 0 and "PASS test_quadup_shear_column" in p.stdout, p.stdout[-2000:]
