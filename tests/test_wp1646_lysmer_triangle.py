"""WP-1646: LysmerTriangle absorbs plane waves, for any orientation and under every integrator.

Before, the matrix mixed x, y and z (every global direction met the same coefficient and was
coupled to the two others), the force C v was missing in the residual (a converged implicit
run and every explicit run kept the full reflection), the input had the opposite sign, the
force held at stage 3 changed with every call, and a file database mixed up the properties.

The element is now a dashpot whose far end moves with the velocity v_g of the
LysmerVelocityLoader: the soil receives C (v_g - v), with C = A rho [Vs (I - n n') + Vp n n'],
a third at each node. An incident wave v_in needs v_g = 2 v_in.

  matrix        the tangent and the derivative of the residual against theory, four triangles
  rigid mass    exp(-c t / M) from an initial velocity, and v_g (1 - exp(-c t / M)) for a
                constant input, under 13 integrators
  column        reflection of an S and of a P pulse, level and tilted, under 13 integrators
  input         a pulse v_g = 2 v_in arrives as v_in, with its sign, and leaves again
  stages        settlement on the spring, rest and absorption after the switch to stage 3,
                the damped oscillator of stage 2, reactions that do not change the run
  database      stages 0, 2 and 3 with a running input, into a new and into a live model
  energy        the EnergyBalance recorder closes and books input and radiation once
  initial state 'InitialStateAnalysis off' keeps the force of stage 3 with the stress of the soil,
                reset drops it
  input checks  nodes with a pressure DOF stop the run, and 3-DOF nodes tied to them work;
                impossible values and a triangle without area give a warning

Measured wall time: about 15 s.
"""
import math

import numpy as np
import pytest

import opensees as ops

pytestmark = [pytest.mark.zone_a]

RHO, VS, NU = 2000.0, 200.0, 0.25
G = RHO * VS ** 2
E = 2 * G * (1 + NU)
VP = VS * math.sqrt((2 - 2 * NU) / (1 - 2 * NU))


def _rot(a, b):
    ca, sa, cb, sb = math.cos(a), math.sin(a), math.cos(b), math.sin(b)
    return (np.array([[ca, -sa, 0], [sa, ca, 0], [0, 0, 1.0]])
            @ np.array([[1.0, 0, 0], [0, cb, -sb], [0, sb, cb]]))


LEVEL, TILTED = np.eye(3), _rot(0.4, 0.9)

# name: (integrator, algorithm, system)
INTEGRATORS = {
    "Newmark-Newton": (("Newmark", 0.5, 0.25), "Newton", "UmfPack"),
    "Newmark-Linear": (("Newmark", 0.5, 0.25), "Linear", "UmfPack"),
    "HHT": (("HHT", 0.9), "Newton", "UmfPack"),
    "HHT_TP": (("HHT_TP", 0.9), "Newton", "UmfPack"),
    "GeneralizedAlpha": (("GeneralizedAlpha", 1.0, 0.9), "Newton", "UmfPack"),
    "LadrunoHHT": (("LadrunoHHT", 0.9), "Newton", "UmfPack"),
    "TRBDF2": (("TRBDF2",), "Newton", "UmfPack"),
    "AlphaOS": (("AlphaOS", 0.9), "Linear", "UmfPack"),
    "CentralDifference": (("CentralDifference",), "Linear", "UmfPack"),
    "CentralDifferenceLadruno": (("CentralDifferenceLadruno",), "Linear", "Diagonal"),
    "ExplicitDifference": (("ExplicitDifference",), "Linear", "Diagonal"),
    "ExplicitBathe": (("ExplicitBathe", 0.54), "Linear", "Diagonal"),
    "KRAlphaExplicit": (("KRAlphaExplicit", 0.9), "Linear", "UmfPack"),
}


def _analysis(name="Newmark-Newton", tol=1e-8):
    integrator, algorithm, system = INTEGRATORS[name]
    ops.wipeAnalysis()
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system(system)
    ops.test("NormUnbalance", tol, 20)
    ops.algorithm(algorithm)
    ops.integrator(*integrator)
    ops.analysis("Transient")


# ------------------------------------------------------------------- one element
ONE = dict(rho=2.0, vp=3.0, vs=1.0)
AREA = 2.0


def _triangle(R=LEVEL, m=10.0, xyz=((0, 0, 0), (2, 0, 0), (0.5, 2, 0)), order=(1, 2, 3), args=()):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, p in enumerate(xyz):
        ops.node(i + 1, *(float(c) for c in R @ np.array(p, float)))
        ops.mass(i + 1, m, m, m)
    ops.element("LysmerTriangle", 1, *order, ONE["rho"], ONE["vp"], ONE["vs"], *args)


def _input(vg, series=("Constant", 1)):
    """A velocity vector of the far end: one pattern per global direction."""
    ops.timeSeries(*series)
    tags = ops.getEleTags()
    facets = [1001, 1002] if not isinstance(tags, int) and 1001 in tags else [1]
    for c in range(3):
        ops.pattern("Plain", c + 1, 1, "-fact", float(vg[c]))
        ops.eleLoad("-ele", *facets, "-type", "-lysmerVelocityLoader", c + 1)


TRIANGLES = {
    "level": (((0, 0, 0), (2, 0, 0), (0.5, 2, 0)), (1, 2, 3), LEVEL),
    "level, other side": (((0, 0, 0), (2, 0, 0), (0.5, 2, 0)), (1, 3, 2), LEVEL),
    "vertical face": (((0, 0, 0), (0, 2, 0), (0, 0.3, 1.5)), (1, 2, 3), LEVEL),
    "tilted": (((0, 0, 0), (2, 0, 0), (0.5, 2, 0)), (2, 3, 1), TILTED),
    "scalene in space": (((0.3, -1, 2), (1.7, 0.4, 2.5), (-0.6, 0.9, 3.1)), (1, 2, 3), LEVEL),
}


@pytest.mark.parametrize("case", TRIANGLES)
def test_matrix_and_residual_are_the_dashpot_of_theory(case):
    xyz, order, R = TRIANGLES[case]
    _triangle(R, 1.0, xyz, order)
    p = [np.array(ops.nodeCoord(n)) for n in (1, 2, 3)]
    cross = np.cross(p[1] - p[0], p[2] - p[0])
    area, n = np.linalg.norm(cross) / 2, cross / np.linalg.norm(cross)
    block = area / 3 * ONE["rho"] * (ONE["vs"] * (np.eye(3) - np.outer(n, n)) + ONE["vp"] * np.outer(n, n))
    theory = np.kron(np.eye(3), block)

    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1e-6, 5)
    ops.algorithm("Linear")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    assert ops.analyze(1, 1.0) == 0
    dofs = [d for node in (1, 2, 3) for d in ops.nodeDOFs(node)]
    tangent = (np.array(ops.printA("-ret")).reshape(9, 9)[np.ix_(dofs, dofs)] - 4 * np.eye(9)) / 2
    residual = np.zeros((9, 9))
    for j in range(9):
        for k in range(9):
            ops.setNodeVel(k // 3 + 1, k % 3 + 1, float(j == k), "-commit")
        # the forces come in the order of the element's own nodes
        f = np.array(ops.eleDynamicalForce(1)).reshape(3, 3)
        for i, node in enumerate(order):
            residual[3 * (node - 1):3 * node, j] = f[i]
    scale = np.abs(theory).max()
    assert np.abs(tangent - theory).max() < 1e-12 * scale
    assert np.abs(residual - theory).max() < 1e-12 * scale


def _coefficient(direction):
    return AREA * ONE["rho"] * (ONE["vp"] if direction == 2 else ONE["vs"])


@pytest.mark.parametrize("R", [LEVEL, TILTED], ids=["level", "tilted"])
@pytest.mark.parametrize("name", [n for n in INTEGRATORS if n not in ("CentralDifference", "HHT_TP")])
def test_rigid_mass_slows_down_as_exp(name, R):
    """Two integrators are left to the next test. CentralDifference takes no initial velocity, and HHT_TP
    gives a wrong motion from one: -0.505 instead of +0.513 here, with a zeroLength dashpot as well."""
    for d in (0, 2):
        _triangle(R)
        for node in (1, 2, 3):
            for c in range(3):
                ops.setNodeVel(node, c + 1, float(R[c, d]), "-commit")
        _analysis(name)
        assert ops.analyze(500, 0.01) == 0
        for node in (1, 2, 3):
            v = R.T @ np.array([ops.nodeVel(node, c + 1) for c in range(3)])
            expected = np.zeros(3)
            expected[d] = math.exp(-_coefficient(d) * 5.0 / 30.0)
            assert np.abs(v - expected).max() < 2e-3


@pytest.mark.parametrize("name", INTEGRATORS)
def test_rigid_mass_follows_the_far_end(name):
    for d in (0, 2):
        vg = 0.7 * TILTED[:, d]
        _triangle(TILTED)
        _input(vg)
        _analysis(name)
        assert ops.analyze(500, 0.01) == 0
        v = np.array([ops.nodeVel(1, c + 1) for c in range(3)])
        assert np.abs(v - vg * (1 - math.exp(-_coefficient(d) * 5.0 / 30.0))).max() < 3e-3


# ---------------------------------------------------------------------- a column
def _column(n, R=LEVEL, lysmer=(), tied=(1, 2, 3), keep=False):
    """n bricks of 1 m, each layer tied, so the column carries a plane wave along its axis.
    keep: the soil keeps its stress at 'InitialStateAnalysis off'."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("ElasticIsotropic", 2 if keep else 1, E, NU, 0.0)
    if keep:
        ops.nDMaterial("InitialStateAnalysisWrapper", 1, 2, 3)
    for k in range(n + 1):
        m = RHO / 4 * (0.5 if k in (0, n) else 1.0)
        for i, (x, y) in enumerate(((0, 0), (1, 0), (1, 1), (0, 1))):
            tag = 4 * k + i + 1
            ops.node(tag, *(float(c) for c in R @ np.array([x, y, k], float)))
            ops.mass(tag, m, m, m)
        for i in (2, 3, 4):
            ops.equalDOF(4 * k + 1, 4 * k + i, *tied)
    for k in range(n):
        ops.element("stdBrick", k + 1, *range(4 * k + 1, 4 * k + 9), 1)
    ops.element("LysmerTriangle", 1001, 1, 2, 3, RHO, VP, VS, *lysmer)
    ops.element("LysmerTriangle", 1002, 1, 3, 4, RHO, VP, VS, *lysmer)


N, DT = 24, 1e-3


def _pulse(V, factor=1.0):
    """A raised cosine 12 m long, in steps of DT."""
    T = 12.0 / V
    return [factor * 0.5 * (1 - math.cos(2 * math.pi * i * DT / T)) if i * DT < T else 0.0
            for i in range(600)], T


def _gap(V, T):
    """Step halfway between the end of the incident pulse and the head of its reflection, at mid height."""
    return int((T + 2 * N / V) / 2 / DT)


def _mid(axis):
    return float(np.dot([ops.nodeVel(4 * (N // 2) + 1, c + 1) for c in range(3)], axis))


@pytest.mark.parametrize("wave", ["S", "P"])
@pytest.mark.parametrize("name", INTEGRATORS)
def test_column_base_reflects_little(name, wave):
    V, axis = (VS, TILTED[:, 0]) if wave == "S" else (VP, TILTED[:, 2])
    _column(N, TILTED)
    values, T = _pulse(V)
    ops.timeSeries("Path", 1, "-dt", DT, "-values", *values)
    ops.pattern("Plain", 1, 1)
    for i in range(4):
        ops.load(4 * N + i + 1, *(float(c) for c in RHO * V / 4 * axis))
    _analysis(name, 1e-5)
    down, v = _gap(V, T), []
    for _ in range(int((T + 1.5 * N / V) / DT) + 20):
        assert ops.analyze(1, DT) == 0
        v.append(_mid(axis))
    incident, reflected = max(v[:down], key=abs), max(v[down:], key=abs)
    assert incident == pytest.approx(1.0, abs=0.06)
    assert abs(reflected / incident) < 0.05


@pytest.mark.parametrize("name", ["Newmark-Newton", "CentralDifferenceLadruno", "ExplicitBathe"])
@pytest.mark.parametrize("wave, R", [("S", LEVEL), ("P", LEVEL), ("S", TILTED), ("P", TILTED)],
                         ids=["S", "P", "S-tilted", "P-tilted"])
def test_incident_pulse_arrives_with_its_sign_and_size(wave, R, name):
    """v_g = 2 v_in: v_in goes up, doubles at the free end, comes down and leaves."""
    V, axis = (VS, R[:, 0]) if wave == "S" else (VP, R[:, 2])
    _column(N, R)
    values, T = _pulse(V, 2.0)
    _input(axis, ("Path", 1, "-dt", DT, "-values", *values))
    _analysis(name, 1e-5)
    steps = int((T + 2 * N / V) / DT) + 40
    mid, top = [], []
    for _ in range(steps):
        assert ops.analyze(1, DT) == 0
        mid.append(_mid(axis))
        top.append(float(np.dot([ops.nodeVel(4 * N + 1, c + 1) for c in range(3)], axis)))
    up = mid[:_gap(V, T)]
    assert max(up, key=abs) == pytest.approx(1.0, abs=0.06)
    assert (up.index(max(up)) + 1) * DT == pytest.approx(T / 2 + N / 2 / V, abs=3 * DT)
    assert max(top, key=abs) == pytest.approx(2.0, abs=0.12)
    assert max(map(abs, mid[-20:])) < 0.05


# ------------------------------------------------------------------------- stages
LENGTH = 30.0


def _gravity_column(keep=False):
    """Stage 1 under the weight of the column; x and y are fixed, the spring has no x and y.
    Only z is tied: a fix on a retained node breaks the ties of the Transformation handler (#1474)."""
    _column(N, lysmer=(LENGTH, 1), tied=(3,), keep=keep)
    for tag in ops.getNodeTags():
        ops.fix(tag, 1, 1, 0)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for tag in ops.getNodeTags():
        ops.load(tag, 0.0, 0.0, -9.81 * ops.nodeMass(tag, 3))
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1e-6, 5)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    ops.loadConst("-time", 0.0)
    ops.wipeAnalysis()


def _stage(value):
    ops.parameter(1)
    for tag in (1001, 1002):
        ops.addToParameter(1, "element", tag, "stage")
    ops.updateParameter(1, value)


def test_stage_1_carries_the_weight_on_its_spring():
    _gravity_column()
    weight = 9.81 * RHO * N
    assert ops.nodeDisp(1, 3) == pytest.approx(-weight * LENGTH / E, rel=1e-9)
    carried = sum(ops.eleForce(t, d) for t in (1001, 1002) for d in (3, 6, 9))
    assert carried == pytest.approx(-weight, rel=1e-9)


@pytest.mark.parametrize("name", ["Newmark-Newton", "CentralDifferenceLadruno"])
def test_stage_3_rests_after_gravity_and_then_absorbs(name):
    _gravity_column()
    _stage(3)
    _analysis(name, 1e-5)
    u = ops.nodeDisp(1, 3)
    for _ in range(50):
        assert ops.analyze(1, DT) == 0
    assert abs(_mid(LEVEL[:, 2])) < 1e-9
    assert ops.nodeDisp(1, 3) == pytest.approx(u, rel=1e-9)

    values, T = _pulse(VP)
    ops.timeSeries("Path", 2, "-dt", DT, "-values", *values, "-startTime", ops.getTime())
    ops.pattern("Plain", 2, 2)
    for i in range(4):
        ops.load(4 * N + i + 1, 0.0, 0.0, RHO * VP / 4)
    down, v = _gap(VP, T), []
    for _ in range(int((T + 1.5 * N / VP) / DT) + 20):
        assert ops.analyze(1, DT) == 0
        v.append(_mid(LEVEL[:, 2]))
    assert max(v[:down], key=abs) == pytest.approx(1.0, abs=0.06)
    assert max(map(abs, v[down:])) < 0.05


def _held():
    return sum(ops.eleForce(t, d) for t in (1001, 1002) for d in (3, 6, 9))


def test_initial_state_analysis_keeps_the_held_force():
    """'InitialStateAnalysis off' zeroes the displacements with Domain::revertToStart, and the soil keeps
    its stress. The base must keep the force that carries the weight, or the column falls."""
    weight = 9.81 * RHO * N
    ops.InitialStateAnalysis("on")
    try:
        _gravity_column(keep=True)
        stress = ops.eleResponse(1, "stresses")[2]
        _stage(3)
    finally:
        ops.InitialStateAnalysis("off")
    assert ops.nodeDisp(1, 3) == 0.0
    assert ops.eleResponse(1, "stresses")[2] == pytest.approx(stress, rel=1e-9) and stress < -0.9 * weight
    assert _held() == pytest.approx(-weight, rel=1e-9)
    _analysis(tol=1e-5)
    for _ in range(100):
        assert ops.analyze(1, DT) == 0
    assert max(abs(ops.nodeVel(t, 3)) for t in ops.getNodeTags()) < 1e-9


def test_reset_drops_the_held_force():
    _gravity_column()
    _stage(3)
    assert _held() == pytest.approx(-9.81 * RHO * N, rel=1e-9)
    ops.reset()
    assert ops.nodeDisp(1, 3) == 0.0
    assert _held() == 0.0


def test_stage_2_is_a_damped_oscillator():
    c, M, L = _coefficient(2), 30.0, 0.5
    modulus = ONE["rho"] * ONE["vs"] ** 2 * (3 * ONE["vp"] ** 2 - 4 * ONE["vs"] ** 2) / (
        ONE["vp"] ** 2 - ONE["vs"] ** 2)
    k = modulus * AREA / L
    z, w = c / (2 * math.sqrt(k * M)), math.sqrt(k / M)
    wd = w * math.sqrt(1 - z * z)
    _triangle(args=(L, 2))
    for node in (1, 2, 3):
        ops.setNodeVel(node, 3, 1.0, "-commit")
    _analysis()
    for i in range(1, 2001):
        assert ops.analyze(1, 0.002) == 0
        if i % 200 == 0:
            t = 0.002 * i
            assert ops.nodeDisp(1, 3) == pytest.approx(
                math.exp(-z * w * t) * math.sin(wd * t) / wd, abs=6e-4)   # first order: the run starts with a = 0


@pytest.mark.parametrize("stage", [0, 2, 3])
def test_reading_the_forces_does_not_change_the_run(stage):
    def run(read):
        _triangle(TILTED, args=(0.5, 1))
        for node in (1, 2, 3):
            ops.setNodeDisp(node, 3, -0.1, "-commit")
        assert any(ops.eleForce(1))
        _input((0.1, 0.2, 0.3), ("Trig", 1, 0.0, 9.0, 0.7))
        ops.setParameter("-val", stage, "-ele", 1, "stage")
        _analysis()
        out = []
        for _ in range(40):
            assert ops.analyze(1, 0.01) == 0
            if read:
                for flag in ((), ("-dynamic",), ("-rayleigh",)):
                    ops.reactions(*flag)
                assert any(ops.eleForce(1))
                assert ops.eleForce(1) == ops.eleForce(1)
            out.append([ops.nodeVel(i, c) for i in (1, 2, 3) for c in (1, 2, 3)])
        return out
    assert run(True) == run(False)


@pytest.mark.parametrize("stage", [-1, 4])
def test_unknown_stage_is_refused(stage):
    with pytest.raises(Exception):
        _triangle(args=(0.5, stage))
    _triangle(args=(0.5, 2))
    for node in (1, 2, 3):
        ops.setNodeDisp(node, 3, -0.1, "-commit")
    force = ops.eleForce(1)
    try:
        ops.setParameter("-val", stage, "-ele", 1, "stage")
    except Exception:
        pass
    assert ops.eleForce(1) == force and any(force)


# ------------------------------------------------------------------- input checks
SQUARE = ((0, 0), (1, 0), (1, 1), (0, 1))


def _saturated_column(own_nodes, n=8):
    """brickUP, 4 DOF per node, drained; S pulse from below with v_in = 1."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 4)
    ops.nDMaterial("ElasticIsotropic", 1, E, NU, RHO)
    for k in range(n + 1):
        for i, (x, y) in enumerate(SQUARE):
            ops.node(4 * k + i + 1, float(x), float(y), float(k))
            ops.fix(4 * k + i + 1, 0, 1, 1, 1)
        for i in (2, 3, 4):
            ops.equalDOF(4 * k + 1, 4 * k + i, 1)
    for k in range(n):
        ops.element("brickUP", k + 1, *range(4 * k + 1, 4 * k + 9), 1, 2.2e6, 1.0, 1e-5, 1e-5, 1e-5)
    base = (1, 2, 3, 4)
    if own_nodes:
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        base = (901, 902, 903, 904)
        for tag, (x, y) in zip(base, SQUARE):
            ops.node(tag, float(x), float(y), 0.0)
            ops.fix(tag, 0, 1, 1)
            ops.equalDOF(1, tag, 1)
    ops.element("LysmerTriangle", 1001, base[0], base[1], base[2], RHO, VP, VS)
    ops.element("LysmerTriangle", 1002, base[0], base[2], base[3], RHO, VP, VS)
    values, T = _pulse(VS, 2.0)
    _input((1.0, 0.0, 0.0), ("Path", 1, "-dt", DT, "-values", *values))
    return int((T + 2 * n / VS) / DT)


@pytest.mark.parametrize("name", ["Newmark-Newton", "CentralDifferenceLadruno", "ExplicitBathe"])
def test_nodes_with_a_pressure_stop_the_run(name, capfd):
    """Before, the forces of the second and third node went to other DOF and the run went on."""
    _saturated_column(own_nodes=False)
    message = "".join(capfd.readouterr())
    assert "node 2 has 4 DOF" in message and "equalDOF 2 $newNode" in message
    _analysis(name, 1e-3)
    assert ops.analyze(1, 1e-4) != 0


def test_tied_nodes_of_its_own_carry_a_saturated_column(capfd):
    steps = _saturated_column(own_nodes=True)
    assert "WARNING" not in "".join(capfd.readouterr())
    _analysis(tol=1e-3)
    top = []
    for _ in range(steps + 60):
        assert ops.analyze(1, DT) == 0
        top.append(ops.nodeVel(33, 1))
    assert max(top, key=abs) == pytest.approx(2.0, abs=0.1)
    assert max(map(abs, top[-20:])) < 0.06


@pytest.mark.parametrize("values, warns", [
    ((2.0, 3.0, 1.0), False), ((2.0, 3.0, 1.0, 0.5, 1), False), ((2.0, 1.156, 1.0), False),
    ((2.0, 1.0, 3.0), True), ((2.0, 1.154, 1.0), True), ((0.0, 3.0, 1.0), True), ((-2.0, 3.0, 1.0), True),
    ((2.0, 3.0, 0.0), True), ((2.0, 3.0, 1.0, -0.5), True)],
    ids=["good", "good, stage 1", "nu just above -1", "Vp and Vs exchanged", "E below zero", "no density",
         "negative density", "no Vs", "negative length"])
def test_impossible_values_give_a_warning(values, warns, capfd):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, p in enumerate(((0.0, 0.0, 0.0), (2.0, 0.0, 0.0), (0.5, 2.0, 0.0))):
        ops.node(i + 1, *p)
    capfd.readouterr()
    ops.element("LysmerTriangle", 7, 1, 2, 3, *values)
    message = "".join(capfd.readouterr())
    assert ("WARNING element LysmerTriangle 7" in message and "rho Vp Vs" in message) == warns
    assert ops.getEleTags() in (7, [7])          # a warning, not a refusal


def test_a_triangle_without_area_gives_a_warning(capfd):
    for third, warns in (((2.0, 2.0, 2.0), True), ((2.0, 2.0, 2.001), False)):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        for i, p in enumerate(((0.0, 0.0, 0.0), (1.0, 1.0, 1.0), third)):
            ops.node(i + 1, *p)
        capfd.readouterr()
        ops.element("LysmerTriangle", 7, 1, 2, 3, 2.0, 3.0, 1.0)
        assert ("has no area" in "".join(capfd.readouterr())) == warns


# ------------------------------------------------------------------ save and restore
@pytest.mark.parametrize("live", [False, True], ids=["new model", "live model"])
@pytest.mark.parametrize("stage", [0, 2, 3])
def test_restore_continues_the_same_run(stage, live, tmp_path):
    def steps(n):
        _analysis()
        out = []
        for _ in range(n):
            assert ops.analyze(1, 0.01) == 0
            out.append([ops.nodeVel(i, c) for i in (1, 2, 3) for c in (1, 2, 3)])
        return np.array(out)

    _triangle(TILTED, args=(0.5, 1))
    for node in (1, 2, 3):
        ops.setNodeDisp(node, 3, -0.1, "-commit")
    _input((0.1, 0.2, 0.3), ("Trig", 1, 0.0, 9.0, 0.7))
    ops.setParameter("-val", stage, "-ele", 1, "stage")
    steps(30)
    ops.database("File", str(tmp_path / "db"))
    assert ops.save(1) in (0, None)
    reference = steps(40)
    if not live:
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        ops.database("File", str(tmp_path / "db"))
    assert ops.restore(1) in (0, None)
    assert np.abs(steps(40) - reference).max() < 1e-9 * np.abs(reference).max()


# -------------------------------------------------------------------------- energy
@pytest.mark.parametrize("name", ["Newmark-Newton", "CentralDifferenceLadruno"])
def test_energy_balance_closes_and_books_the_dashpot_once(name, tmp_path):
    _column(N)
    values, T = _pulse(VS, 2.0)
    _input(LEVEL[:, 0], ("Path", 1, "-dt", DT, "-values", *values))
    path = tmp_path / "energy.txt"
    ops.recorder("EnergyBalance", "-file", str(path), "-time", "-precision", 16, "-v2")
    _analysis(name, 1e-5)
    c = RHO * VS
    injected = radiated = 0.0
    last = (0.0, 0.0)
    for i in range(1, int((T + 2 * N / VS) / DT) + 40):
        assert ops.analyze(1, DT) == 0
        v, vg = ops.nodeVel(1, 1), values[i]
        rate = (c * vg * v, c * v * v)
        injected += DT / 2 * (rate[0] + last[0])
        radiated += DT / 2 * (rate[1] + last[1])
        last = rate
    ops.wipe()
    d = np.atleast_2d(np.loadtxt(path))
    # time KE_ele KE_nod IE DW_ele DW_nod ULW E_inject RES ERR%
    assert d.shape[1] == 10
    ref = np.abs(d[:, 1:8]).max()
    # the far end gives int c v_g v dt with v_g = 2 v and int v^2 dt = 3/8 T on the way up
    assert injected == pytest.approx(2 * c * 3 / 8 * T, rel=0.03)
    assert d[-1, 7] == pytest.approx(injected, rel=0.02)
    assert d[-1, 4] == pytest.approx(radiated, rel=0.02)
    assert np.abs(d[:, 8]).max() < 0.02 * ref
    assert abs(d[-1, 3]) < 0.02 * ref and d[:, 3].min() > -0.02 * ref
