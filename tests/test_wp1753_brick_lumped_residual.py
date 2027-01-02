"""#1753, #1788: with -lumped, stdBrick, bbarBrick and bbarBrickWithSensitivity use one mass, in the residual as in the matrix.

getMass gave the lumped mass and the residual kept the consistent one. Newton then crawled or failed in a linear
model, and a run that did converge had converged to the consistent mass.

The references are made here: the lumped mass of a node is the integral of rho N over the brick, by hand for a frustum
and with a 3 x 3 x 3 rule for the others (exact for any brick with straight edges). The stiffness, which #1753 does not
touch, is read from the element.

  * the inertia force is the mass times the acceleration, for both masses, regular and distorted;
  * the lumped mass of a frustum, by hand;
  * a linear model takes one iteration per step, and its history is that of a Newmark scheme written here, with
    Rayleigh damping, with a nodal load and with a ground motion;
  * a free vibration in a mode of eigen has the frequency of eigen;
  * three explicit integrators give the history of the lumped mass;
  * the same after a restore, and in classic Tcl.

Measured wall time: about 3 s.
"""
import math
import subprocess

import numpy as np
import pytest

import opensees as ops
from _tcl_exe import tcl_exe

pytestmark = [pytest.mark.zone_a]

KINDS = ["stdBrick", "bbarBrick", "bbarBrickWithSensitivity"]
E, NU, RHO = 1000.0, 0.3, 2.0
SIGNS = [(-1, -1, -1), (1, -1, -1), (1, 1, -1), (-1, 1, -1), (-1, -1, 1), (1, -1, 1), (1, 1, 1), (-1, 1, 1)]
BOX = [(0.5 + 0.5 * a, 0.5 + 0.5 * b, 0.5 + 0.5 * c) for a, b, c in SIGNS]
SKEW = [(0.0, 0.0, 0.0), (1.3, 0.1, -0.1), (1.1, 0.8, 0.2), (-0.1, 1.2, 0.0),
        (0.1, -0.1, 0.9), (0.9, 0.0, 1.2), (1.2, 1.1, 1.0), (0.2, 0.9, 1.4)]
SHAPES = {"box": BOX, "skew": SKEW}
ACCEL = np.array([0.7, -0.2, 0.1, 0.0, 0.3, 0.0, -0.4, 0.0, 0.9, 0.0, 0.0, 0.0,
                  1.1, 0.5, -0.3, 0.0, -0.6, 0.0, 0.2, 0.0, 0.4, -0.8, 0.1, 0.0])


def _nodal_masses(xyz):
    """The integral of rho N_j over the brick, with a 3 x 3 x 3 rule (the element has 2 x 2 x 2)."""
    xyz, signs, m = np.array(xyz), np.array(SIGNS, float), np.zeros(8)
    points, weights = np.polynomial.legendre.leggauss(3)
    for r, wr in zip(points, weights):
        for s, ws in zip(points, weights):
            for t, wt in zip(points, weights):
                f = 1.0 + signs * (r, s, t)
                dn = np.stack([signs[:, 0] * f[:, 1] * f[:, 2], f[:, 0] * signs[:, 1] * f[:, 2],
                               f[:, 0] * f[:, 1] * signs[:, 2]]) / 8.0
                m += RHO * f.prod(axis=1) / 8.0 * np.linalg.det(dn @ xyz) * wr * ws * wt
    return m


def _model():
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("ElasticIsotropic", 1, E, NU, RHO)


def _one(kind, lumped, xyz):
    _model()
    for n, x in enumerate(xyz, 1):
        ops.node(n, *map(float, x))
    ops.element(kind, 1, *range(1, 9), 1, 0.0, 0.0, 0.0, *(["-lumped"] if lumped else []))


def _inertia_force(accel):
    """The nodal forces of one brick at rest under these nodal accelerations."""
    for c, a in enumerate(accel):
        ops.setNodeAccel(c // 3 + 1, c % 3 + 1, float(a), "-commit")
    ops.reactions("-dynamic")
    return np.array([ops.nodeReaction(n, d) for n in range(1, 9) for d in (1, 2, 3)])


def _matrix(m=0.0, k=0.0):
    """m M + k K of the free degrees of freedom, as the analysis gets them from the elements."""
    ops.wipeAnalysis()
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1e30, 1)
    ops.algorithm("Linear")
    ops.integrator("GimmeMCK", m, 0.0, k)
    ops.analysis("Transient")
    assert ops.analyze(1, 0.0) == 0
    n = ops.systemSize()
    a = np.array(ops.printA("-ret")).reshape(n, n)
    ops.wipeAnalysis()
    return a


@pytest.mark.parametrize("shape", SHAPES)
@pytest.mark.parametrize("lumped", [False, True], ids=["consistent", "lumped"])
@pytest.mark.parametrize("kind", KINDS)
def test_the_inertia_force_is_the_mass_times_the_acceleration(kind, lumped, shape):
    _one(kind, lumped, SHAPES[shape])
    mass = _matrix(m=1.0)
    nodal = np.repeat(_nodal_masses(SHAPES[shape]), 3)
    assert mass.sum(axis=1) == pytest.approx(nodal, rel=1e-13)   # rigid motion, either mass
    if lumped:
        assert np.abs(mass - np.diag(nodal)).max() < 1e-14
    else:
        assert np.abs(mass - np.diag(mass.diagonal())).max() > 0.01
    assert np.abs(_inertia_force(ACCEL) - mass @ ACCEL).max() < 1e-14
    ops.wipe()


@pytest.mark.parametrize("kind", KINDS)
def test_the_lumped_mass_of_a_frustum_by_hand(kind):
    """Height 1, base 1 x 1, top 1/2 x 1/2: the side at z is s = 1 - z/2. A node has rho/4 times the integral of
    (1 - z) s^2 = 17/48 (base) or z s^2 = 11/48 (top). One node at a time is accelerated; the others feel nothing."""
    _one(kind, True, [(0.5 * a * (0.75 - 0.25 * c), 0.5 * b * (0.75 - 0.25 * c), 0.5 + 0.5 * c) for a, b, c in SIGNS])
    for node in range(8):
        accel = np.zeros(24)
        accel[3 * node:3 * node + 3] = 1.0, -2.0, 3.0
        want = RHO / 4.0 * (17.0 if node < 4 else 11.0) / 48.0 * accel
        assert np.abs(_inertia_force(accel) - want).max() < 1e-14
    ops.wipe()


# -- a fixed column of three distorted bricks ----------------------------------------------------------------------------

LEVELS = 4
TOP = 4 * (LEVELS - 1) + 1


def _column_nodes():
    corner = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
    return [(x * (1.0 - 0.1 * k) + 0.05 * k * j, y * (1.0 + 0.05 * k), k + 0.08 * k * ((j % 3) - 1.0))
            for k in range(LEVELS) for j, (x, y) in enumerate(corner)]


def _column(kind, lumped):
    """The model, and its nodal masses (one per free degree of freedom)."""
    _model()
    xyz = _column_nodes()
    for n, x in enumerate(xyz, 1):
        ops.node(n, *x)
    for n in range(1, 5):
        ops.fix(n, 1, 1, 1)
    m = np.zeros(len(xyz))
    for e in range(LEVELS - 1):
        ops.element(kind, e + 1, *range(4 * e + 1, 4 * e + 9), 1, 0.0, 0.0, 0.0, *(["-lumped"] if lumped else []))
        m[4 * e:4 * e + 8] += _nodal_masses(xyz[4 * e:4 * e + 8])
    return np.repeat(m[4:], 3)


def _free(what):
    return np.array([what(n, d) for n in range(5, 4 * LEVELS + 1) for d in (1, 2, 3)])


def _pulse(t):
    return math.sin(2.0 * math.pi * t / 0.4)


def _excite(action):
    """A sine as a nodal load or as a ground motion."""
    ops.timeSeries("Trig", 1, 0.0, 1e9, 0.4)
    if action == "ground motion":
        ops.pattern("UniformExcitation", 1, 1, "-accel", 1)
    else:
        ops.pattern("Plain", 1, 1)
        ops.load(TOP, 1.0, 0.5, -0.3)


def _load_vector(action, m):
    p = np.zeros(len(m))
    if action == "ground motion":
        p[0::3] = -m[0::3]
    else:
        p[-12:-9] = 1.0, 0.5, -0.3
    return p


def _newton(tol=1e-9):
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", tol, 10)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")


@pytest.mark.parametrize("action", ["nodal load", "ground motion"])
@pytest.mark.parametrize("damping", [(0.0, 0.0), (0.8, 0.0), (0.5, 0.002)], ids=["undamped", "alphaM", "alphaM betaK"])
@pytest.mark.parametrize("kind", KINDS)
def test_one_iteration_per_step_and_the_history_of_the_lumped_mass(kind, damping, action):
    m, dt, alpha, beta = _column(kind, True), 0.01, *damping
    k = _matrix(k=1.0)
    p = _load_vector(action, m)
    if alpha or beta:
        ops.rayleigh(alpha, beta, 0.0, 0.0)
    _excite(action)
    _newton()
    c = np.diag(alpha * m) + beta * k
    effective = np.linalg.inv(np.diag(4.0 / dt**2 * m) + 2.0 / dt * c + k)
    u = v = a = np.zeros(len(m))
    largest = difference = 0.0
    for step in range(1, 61):
        assert ops.analyze(1, dt) == 0
        assert ops.testIter() == 1, f"step {step}: {ops.testNorms()}"
        new = effective @ (p * _pulse(step * dt) + m * (4.0 / dt**2 * u + 4.0 / dt * v + a) + c @ (2.0 / dt * u + v))
        u, v, a = new, 2.0 / dt * (new - u) - v, 4.0 / dt**2 * (new - u) - 4.0 / dt * v - a
        largest = max(largest, np.abs(u).max())
        difference = max(difference, np.abs(_free(ops.nodeDisp) - u).max())
    ops.wipe()
    assert difference < 1e-9 * largest


@pytest.mark.parametrize("lumped", [False, True], ids=["consistent", "lumped"])
@pytest.mark.parametrize("kind", KINDS)
def test_a_free_vibration_has_the_frequency_of_eigen(kind, lumped):
    """A mode left alone stays in its shape. Newmark (1/2, 1/4) turns it by 2 atan(omega dt / 2) per step."""
    m, dt = _column(kind, lumped), 0.01
    squares = ops.eigen("-fullGenLapack", 3)
    if lumped:
        k, r = _matrix(k=1.0), 1.0 / np.sqrt(m)
        assert squares == pytest.approx(np.linalg.eigvalsh(r[:, None] * k * r)[:3], rel=1e-9)
        ops.eigen("-fullGenLapack", 3)
    for mode, square in enumerate(squares, 1):
        shape = _free(lambda n, d: ops.nodeEigenvector(n, mode, d))
        ops.setTime(0.0)
        for i, x in enumerate(shape):
            ops.setNodeDisp(5 + i // 3, i % 3 + 1, float(x), "-commit")
            ops.setNodeVel(5 + i // 3, i % 3 + 1, 0.0, "-commit")
            ops.setNodeAccel(5 + i // 3, i % 3 + 1, float(-square * x), "-commit")
        _newton(1e-8 * square * np.abs(shape).max())
        turn = 2.0 * math.atan(math.sqrt(square) * dt / 2.0)
        for step in range(1, 51):
            assert ops.analyze(1, dt) == 0
            assert np.abs(_free(ops.nodeDisp) - shape * math.cos(step * turn)).max() < 1e-7 * np.abs(shape).max()
        ops.wipeAnalysis()
    ops.wipe()


@pytest.mark.parametrize("integrator", ["CentralDifference", "CentralDifferenceLadruno", "ExplicitDifference"])
@pytest.mark.parametrize("kind", KINDS)
def test_explicit_integrators_give_the_history_of_the_lumped_mass(kind, integrator):
    m, dt = _column(kind, True), 0.002
    k = _matrix(k=1.0)
    p = _load_vector("nodal load", m)
    _excite("nodal load")
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("Diagonal" if integrator == "ExplicitDifference" else "FullGeneral")
    ops.algorithm("Linear")
    ops.integrator(integrator)
    ops.analysis("Transient")
    before, now, reference, run = np.zeros(len(m)), np.zeros(len(m)), [np.zeros(len(m))], []
    for step in range(200):
        assert ops.analyze(1, dt) == 0
        run.append(_free(ops.nodeDisp))
        before, now = now, 2.0 * now - before + dt**2 * (p * _pulse(step * dt) - k @ now) / m
        reference.append(now)
    ops.wipe()
    # the integrators count their first step differently; the history is the same one
    run, reference = np.array(run), np.array(reference)
    errors = [np.abs(run[2:-2] - reference[2 + s:len(run) - 2 + s]).max() for s in (-1, 0, 1, 2)]
    assert min(errors) < 1e-9 * np.abs(reference).max(), errors


@pytest.mark.parametrize("live", [False, True], ids=["new model", "live model"])
@pytest.mark.parametrize("kind", KINDS[:2])   # the object broker does not know the third
def test_one_mass_after_a_restore(tmp_path, kind, live):
    _one(kind, True, SKEW)
    ops.database("File", str(tmp_path / "db"))
    ops.save(1)
    if not live:
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        ops.database("File", str(tmp_path / "db"))
    ops.restore(1)
    want = np.repeat(_nodal_masses(SKEW), 3) * ACCEL
    assert np.abs(_inertia_force(ACCEL) - want).max() < 1e-14
    ops.wipe()


@pytest.mark.parametrize("kind", KINDS)
def test_classic_tcl(tmp_path, kind):
    """The same column in the classic Tcl program, which has a parser of its own."""
    exe = tcl_exe()
    if exe is None:
        pytest.skip("no classic Tcl program (OpenSees) here")
    deck = ["model basic -ndm 3 -ndf 3", f"nDMaterial ElasticIsotropic 1 {E} {NU} {RHO}"]
    deck += [f"node {n} {x!r} {y!r} {z!r}" for n, (x, y, z) in enumerate(_column_nodes(), 1)]
    deck += [f"fix {n} 1 1 1" for n in range(1, 5)]
    deck += [f"element {kind} {e + 1} {' '.join(str(4 * e + i) for i in range(1, 9))} 1 0. 0. 0. -lumped"
             for e in range(LEVELS - 1)]
    deck += ["timeSeries Trig 1 0. 1e9 0.4", f"pattern Plain 1 1 {{ load {TOP} 1. 0.5 -0.3 }}",
             "constraints Plain", "numberer Plain", "system FullGeneral", "test NormUnbalance 1e-9 10",
             "algorithm Newton", "integrator Newmark 0.5 0.25", "analysis Transient", "set most 0",
             "for {set i 0} {$i < 60} {incr i} {",
             "  if {[analyze 1 0.01] != 0} { puts stderr \"RESULT failed\"; exit 1 }",
             "  if {[testIter] > $most} { set most [testIter] }", "}",
             f'puts stderr "RESULT $most [nodeDisp {TOP} 1] [nodeDisp {TOP} 2] [nodeDisp {TOP} 3]"', "exit 0"]
    (tmp_path / "deck.tcl").write_text("\n".join(deck) + "\n", encoding="utf-8")
    done = subprocess.run([exe, "deck.tcl"], cwd=tmp_path, capture_output=True, text=True, timeout=120)
    result = [line.split()[1:] for line in (done.stdout + done.stderr).splitlines() if line.startswith("RESULT")]
    assert result and result[0][0] == "1", (done.stdout + done.stderr)[-2000:]

    _column(kind, True)
    _excite("nodal load")
    _newton()
    assert ops.analyze(60, 0.01) == 0
    want = [ops.nodeDisp(TOP, d) for d in (1, 2, 3)]
    ops.wipe()
    assert [float(x) for x in result[0][1:]] == pytest.approx(want, rel=1e-8)
