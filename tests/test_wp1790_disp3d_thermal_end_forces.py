"""dispBeamColumnThermal in 3-D: the end forces are the integral of the section forces (#1790).

After every new load the element updated its sections to the temperature, so their forces held the whole thermal part,
and then added the fixed-end thermal force of the last section on top. The axial force counted twice and the thermal
moments cancelled. `reactions` applies the loads again, so every reaction was wrong; so was the first residual of a
step, and with a path-following integrator, which applies the loads in every iteration, the converged state itself.

Oracle, written here and not taken from the element: a small solution of an elastic frame (straight members, cubic
bending, thermal strain in every fibre), closed forms, and an own integration of the section forces.
"""
import itertools
import subprocess

import numpy as np
import pytest

from _tcl_exe import tcl_exe
from _testbed import ops

pytestmark = [pytest.mark.zone_a]

E, ALPHA, B, H, GJ = 2.0e8, 1.2e-5, 0.2, 0.4, 1.0e4                    # kN, m
NY, NZ = 6, 4
Y = np.repeat(-H / 2 + H / NY * (np.arange(NY) + 0.5), NZ)
Z = np.tile(-B / 2 + B / NZ * (np.arange(NZ) + 0.5), NY)
DA = B * H / (NY * NZ)
EY, EZ = 0.6 * H, 0.6 * B                                              # where the temperatures are given
_S = np.sqrt(21.0) / 14
XI, W = np.array([0, 0.5 - _S, 0.5, 0.5 + _S, 1]), np.array([9, 49, 64, 49, 9]) / 180   # Lobatto on 0..1
SIZE = E * B * H * ALPHA * 100                                         # force to compare errors with

FIXED = [1] * 6
# nodes, members, supports, heated members, loaded node. Member 2 of the chain stays cold; in the portal the heated
# beam pushes the columns.
FRAMES = {
    "clamped": ([(0, 0, 0), (3, 0, 0)], [(0, 1)], {0: FIXED, 1: FIXED}, [0], None),
    "sliding": ([(0, 0, 0), (3, 0, 0)], [(0, 1)], {0: FIXED, 1: [0, 1, 1, 1, 1, 1]}, [0], None),
    "propped": ([(0, 0, 0), (3, 0, 0)], [(0, 1)], {0: FIXED, 1: [1, 1, 1, 1, 0, 0]}, [0], None),
    "cantilever": ([(0, 0, 0), (3, 0, 0)], [(0, 1)], {0: FIXED}, [0], 1),
    "portal": ([(0, 0, 0), (0, 0, 2), (3, 0, 2), (3, 0, 0)], [(0, 1), (1, 2), (2, 3)], {0: FIXED, 3: FIXED}, [1], 1),
    "chain": ([(0, 0, 0), (1, 0, 0), (2, 0, 0), (3, 0, 0)], [(0, 1), (1, 2), (2, 3)], {0: FIXED, 3: FIXED}, [0, 2], 1),
}
LOAD = np.array([0.0, 3.0, -10.0, 0.0, 5.0, 2.0])


def share(gradient):
    """Temperature of each fibre as a share of the highest."""
    return {"uniform": np.ones(NY * NZ), "y": 0.6 - 0.4 * Y / EY, "z": 0.6 - 0.4 * Z / EZ}[gradient]


def thermal(gradient):
    """Arguments of -beamThermal for that field."""
    if gradient == "uniform":
        return [1.0, -EY, 1.0, EY]
    if gradient == "y":
        return [1.0, -EY, 0.2, EY]
    # all fibres in the "top flange" of the 25 values, where the temperature runs along z
    out = []
    for i in range(5):
        out += [1.0, -5.0 + 0.1 * i]
    for i in range(5):
        out += [1.0 - 0.2 * i, 1.0 - 0.2 * i, EZ * (i - 2) / 2]
    return out


def axes(p, q):
    x = np.subtract(q, p).astype(float)
    length = np.linalg.norm(x)
    x /= length
    y = np.cross([0.0, -1.0, 0.0], x)
    return length, np.array([x, y, np.cross(x, y)])


def to_basic(length, rot):
    """Global end displacements to basic deformations."""
    t = np.zeros((6, 12))
    t[0, 0], t[0, 6], t[5, 3], t[5, 9] = -1, 1, -1, 1
    for row, r in ((1, 5), (2, 11)):
        t[row, r], t[row, 1], t[row, 7] = 1, 1 / length, -1 / length
    for row, r in ((3, 4), (4, 10)):
        t[row, r], t[row, 2], t[row, 8] = 1, -1 / length, 1 / length
    return t @ np.kron(np.eye(4), rot)


def strain(x):
    """Basic deformations to length * (axial strain, curvature z, curvature y, twist)."""
    b = np.zeros((4, 6))
    b[0, 0] = b[3, 5] = 1
    b[1, 1:3] = b[2, 3:5] = 6 * x - 4, 6 * x - 2
    return b


def exact(frame, gradient, temperature, load=None):
    """Displacements (node, freedom) and end forces (member, 12) of the elastic frame."""
    nodes, members, supports, hot, loaded = FRAMES[frame]
    n = 6 * len(nodes)
    k, f, kept = np.zeros((n, n)), np.zeros(n), []
    arm = np.array([np.ones(NY * NZ), -Y, Z, np.zeros(NY * NZ)])
    ks = E * DA * arm @ arm.T
    ks[3, 3] = GJ
    for m, (i, j) in enumerate(members):
        length, rot = axes(nodes[i], nodes[j])
        s0 = -E * DA * arm @ (ALPHA * temperature * share(gradient)) if m in hot else np.zeros(4)
        kb = sum(w * strain(x).T @ ks @ strain(x) for x, w in zip(XI, W)) / length
        q0 = sum(w * strain(x).T @ s0 for x, w in zip(XI, W))
        t, d = to_basic(length, rot), [*range(6 * i, 6 * i + 6), *range(6 * j, 6 * j + 6)]
        k[np.ix_(d, d)] += t.T @ kb @ t
        f[d] -= t.T @ q0
        kept.append((d, t, kb, q0))
    if load is not None:
        f[6 * loaded: 6 * loaded + 6] += load
    free = [6 * i + r for i in range(len(nodes)) for r in range(6) if not supports.get(i, [0] * 6)[r]]
    u = np.zeros(n)
    if free:
        u[free] = np.linalg.solve(k[np.ix_(free, free)], f[free])
    return u.reshape(-1, 6), np.array([t.T @ (q0 + kb @ t @ u[d]) for d, t, kb, q0 in kept])


def build(frame, material=("ElasticThermal", 1, E, ALPHA), rho=0.0, transformation="Linear"):
    nodes, members, supports, _, _ = FRAMES[frame]
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    for i, p in enumerate(nodes):
        ops.node(i + 1, *map(float, p))
    for i, s in supports.items():
        ops.fix(i + 1, *s)
    ops.uniaxialMaterial(*material)
    ops.section("FiberThermal", 1, "-GJ", GJ)
    ops.patch("rect", 1, NY, NZ, -H / 2, -B / 2, H / 2, B / 2)
    ops.geomTransf(transformation, 1, 0.0, -1.0, 0.0)
    ops.beamIntegration("Lobatto", 1, 1, 5)
    for m, (i, j) in enumerate(members):
        ops.element("dispBeamColumnThermal", m + 1, i + 1, j + 1, 1, 1, *(["-mass", rho] if rho else []))


def fire(frame, gradient, series=("Linear",), tag=1):
    ops.timeSeries(series[0], tag, *series[1:])
    ops.pattern("Plain", tag, tag)
    for m in FRAMES[frame][3]:
        ops.eleLoad("-ele", m + 1, "-type", "-beamThermal", *thermal(gradient))


def analysis(algorithm="Newton", handler="Transformation", step=100.0):
    ops.wipeAnalysis()
    ops.constraints(handler)
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1.0e-7, 40)
    ops.algorithm(algorithm)
    ops.integrator("LoadControl", step)
    ops.analysis("Static")


def from_sections(frame):
    """End forces (member, 12) by an own integration of the section forces."""
    nodes, members = FRAMES[frame][:2]
    out = []
    for m, (i, j) in enumerate(members):
        q = sum(w * strain(x).T @ np.array(ops.eleResponse(m + 1, "section", k + 1, "force"))
                for k, (x, w) in enumerate(zip(XI, W)))
        out.append(to_basic(*axes(nodes[i], nodes[j])).T @ q)
    return np.array(out)


def asked(frame):
    return np.array([ops.eleForce(m + 1) for m in range(len(FRAMES[frame][1]))])


def reactions(frame, *flag):
    ops.reactions(*flag)
    return np.array([ops.nodeReaction(i + 1) for i in range(len(FRAMES[frame][0]))])


def at_nodes(frame, ends, load=None):
    """What `reactions` has to give for these end forces."""
    nodes, members, _, _, loaded = FRAMES[frame]
    out = np.zeros((len(nodes), 6))
    for (i, j), f in zip(members, ends):
        out[i] += f[:6]
        out[j] += f[6:]
    if load is not None:
        out[loaded] -= load
    return out


def near(got, want, size=SIZE, tol=1.0e-9):
    assert np.abs(np.asarray(got) - want).max() < tol * size


# --------------------------------------------------------------------------------------------- statics
@pytest.mark.parametrize("gradient", ["uniform", "y", "z"])
def test_reactions_of_a_clamped_bar(gradient):
    """N = EA alpha T of the mean temperature, M = EI alpha dT/dh, both at each end and at every temperature."""
    build("clamped")
    fire("clamped", gradient)
    analysis()
    for t in (100.0, 200.0):
        assert ops.analyze(1) == 0
        g = share(gradient) * ALPHA * t * E * DA
        # the bar pushes the support; local y is global Z, local z is global -Y
        want = np.array([g.sum(), 0, 0, 0, (g * Y).sum(), (g * Z).sum()])
        near(reactions("clamped"), [want, -want])


@pytest.mark.parametrize("handler", ["Plain", "Transformation"])
@pytest.mark.parametrize("algorithm", ["Linear", "Newton", "ModifiedNewton", "KrylovNewton"])
@pytest.mark.parametrize("frame", list(FRAMES))
def test_frame_heated_and_cooled(frame, algorithm, handler):
    """Displacements and every way to ask for the forces, in an elastic frame; one iteration is enough."""
    loaded = FRAMES[frame][4] is not None
    for gradient, load in itertools.product(("uniform", "y", "z"), (None, LOAD) if loaded else (None,)):
        build(frame)
        if load is not None:
            ops.timeSeries("Linear", 9)
            ops.pattern("Plain", 9, 9)
            ops.load(FRAMES[frame][4] + 1, *load)
            analysis(step=1.0)
            assert ops.analyze(1) == 0
            ops.loadConst("-time", 0.0)
        temperatures = [150.0, 400.0, 250.0, 50.0]
        fire(frame, gradient, ("Path", "-time", *map(float, range(5)), "-values", 0.0, *temperatures))
        analysis(algorithm, handler, 1.0)
        for t in temperatures:
            assert ops.analyze(1) == 0
            if algorithm != "Linear":
                assert ops.testIter() == 1
            u, ends = exact(frame, gradient, t, load)
            near([ops.nodeDisp(i + 1) for i in range(len(u))], u, size=ALPHA * 100 * 3)
            near(from_sections(frame), ends)
            near(asked(frame), ends)
            near(reactions(frame), at_nodes(frame, ends, load))
            near(asked(frame), ends)
            near(reactions(frame, "-dynamic"), at_nodes(frame, ends, load))


@pytest.mark.parametrize("gradient", ["uniform", "y", "z"])
@pytest.mark.parametrize("frame", ["clamped", "propped", "cantilever", "portal", "chain"])
def test_yielding_steel(frame, gradient):
    """Steel that yields and softens, heated and cooled: reactions against the integral of the section forces.

    An update of the sections at the strain and temperature they have already would change the stress of this steel.
    Each 60 degrees are cut in four: in one step Newton can jump between the elastic and the yielded branch, and
    round-off decides whether KrylovNewton gets out of it, so the same run passed on Windows and stopped on Linux.
    """
    build(frame, ("Steel01Thermal", 1, 2.0e5, E, 0.01))
    temperatures = [60.0 * k for k in (*range(1, 10), *range(8, 0, -1))]
    fire(frame, gradient, ("Path", "-time", *map(float, range(18)), "-values", 0.0, *temperatures))
    cuts = 4
    analysis("Newton", step=1.0 / cuts)
    strongest = 0.0                                           # of the end forces
    for _ in range(cuts * len(temperatures)):
        assert ops.analyze(1) == 0
        ends = from_sections(frame)
        strongest = max(strongest, np.abs(ends).max())
        near(reactions(frame), at_nodes(frame, ends))
        near(asked(frame), ends)
        assert np.array_equal(from_sections(frame), ends)      # asking for the reactions moves no section
    if frame == "clamped" and gradient == "uniform":
        assert strongest < 2.1e5 * B * H                       # the strength, a third of EA alpha T


def test_large_rotations_do_not_depend_on_the_steps():
    """Corotational adds up the rotations of the iterations, so a wrong first residual left a trace in the result."""
    got = []
    for cuts in (1, 16):
        build("portal", transformation="Corotational")
        ops.timeSeries("Linear", 9)
        ops.pattern("Plain", 9, 9)
        ops.load(2, *4 * LOAD)
        analysis(step=1.0)
        assert ops.analyze(1) == 0
        ops.loadConst("-time", 0.0)
        fire("portal", "z")
        analysis(step=60.0 / cuts)
        assert ops.analyze(4 * cuts) == 0
        got.append(np.array([ops.nodeDisp(n) for n in (2, 3)]))
    near(got[0], got[1], size=np.abs(got[1]).max(), tol=1e-5)


# ------------------------------------------------------------------------------- loads applied in every iteration
@pytest.mark.parametrize("gradient", ["uniform", "y", "z"])
@pytest.mark.parametrize("frame", ["cantilever", "portal", "chain"])
@pytest.mark.parametrize("integrator", ["DisplacementControl", "ArcLength", "MinUnbalDispNorm"])
def test_pushed_at_a_constant_temperature(integrator, frame, gradient):
    """These integrators apply the loads in every iteration, so the wrong residual was there at convergence too."""
    node = FRAMES[frame][4] + 1
    build(frame)
    fire(frame, gradient)
    analysis(step=300.0)
    assert ops.analyze(1) == 0
    ops.loadConst("-time", 0.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.load(node, *LOAD)
    analysis()
    ops.integrator(*{"DisplacementControl": ("DisplacementControl", node, 3, -1.0e-3),
                     "ArcLength": ("ArcLength", 1.0, 0.1), "MinUnbalDispNorm": ("MinUnbalDispNorm", 1.0)}[integrator])
    for _ in range(3):
        assert ops.analyze(1) == 0
        load = ops.getTime() * LOAD
        u, ends = exact(frame, gradient, 300.0, load)
        near([ops.nodeDisp(i + 1) for i in range(len(u))], u, size=max(np.abs(u).max(), 1e-3), tol=1e-7)
        near(from_sections(frame), ends, tol=1e-7)


# -------------------------------------------------------------------------------------------- dynamics
@pytest.mark.parametrize("rho", [0.0, 2.0])
@pytest.mark.parametrize("integrator", [("Newmark", 0.5, 0.25), ("HHT", 0.95), ("CentralDifference",),
                                        ("ExplicitDifference",)])
def test_bar_heated_at_once(integrator, rho):
    """u = alpha T L (1 - cos wt) at the free end, one residual per step. Without own mass the bar went to twice that."""
    mass = 10.0
    length = 3.0
    build("sliding", rho=rho)
    ops.mass(2, *[mass - rho * length / 2] * 6)
    fire("sliding", "uniform", ("Constant", "-factor", 100.0))
    w = np.sqrt(E * B * H / length / mass)
    dt = 2 * np.pi / w / 200
    ops.wipeAnalysis()
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("Diagonal" if integrator[0] == "ExplicitDifference" else "FullGeneral")
    ops.algorithm("Linear")
    ops.integrator(*integrator)
    ops.analysis("Transient")
    for k in range(1, 401):
        assert ops.analyze(1, dt) == 0
        assert abs(ops.nodeDisp(2, 1) / (ALPHA * 100 * length) - 1 + np.cos(w * dt * k)) < 0.04


# --------------------------------------------------------------------------------------- the other states
def test_constant_fire_revert_reset_and_removal():
    """The end forces after loadConst, a failed step, reset and a second run, and with the fire taken down to zero."""
    frame = "propped"
    build(frame)
    fire(frame, "y")

    def check(t):
        _, ends = exact(frame, "y", t)
        near(asked(frame), ends)
        near(reactions(frame), at_nodes(frame, ends))
        near(asked(frame), ends)

    analysis()
    assert ops.analyze(1) == 0
    ops.test("NormUnbalance", 1.0e-30, 1)
    assert ops.analyze(1) != 0                                 # the domain goes back to 100 degrees
    check(100.0)
    ops.test("NormUnbalance", 1.0e-7, 40)
    assert ops.analyze(1) == 0
    check(200.0)
    ops.reset()
    check(0.0)
    assert ops.analyze(2) == 0
    check(200.0)
    ops.loadConst("-time", 0.0)
    check(200.0)
    assert ops.analyze(1) == 0
    check(200.0)


def test_recorders(tmp_path):
    """A reaction recorder between two element recorders: the order of asking does not matter."""
    frame = "clamped"
    build(frame)
    fire(frame, "y")
    of_element, of_node = ("Element", "-ele", 1, "localForce"), ("Node", "-node", 1, "-dof", 1, 5, "reaction")
    for name, args in (("before", of_element), ("r", of_node), ("after", of_element)):
        ops.recorder(args[0], "-file", str(tmp_path / name), "-precision", 12, *args[1:])
    analysis()
    assert ops.analyze(2) == 0
    ops.wipe()
    near(np.loadtxt(tmp_path / "r")[:, 0], [0.6 * SIZE, 1.2 * SIZE])
    for name in ("before", "after"):
        near(np.loadtxt(tmp_path / name)[:, 6], [-0.6 * SIZE, -1.2 * SIZE])


_TCL = """
model basic -ndm 3 -ndf 6
node 1 0 0 0; node 2 3 0 0; fix 1 1 1 1 1 1 1; fix 2 1 1 1 1 1 1
uniaxialMaterial ElasticThermal 1 %(E)r %(ALPHA)r
section FiberThermal 1 -GJ 1e4 {patch rect 1 %(NY)d %(NZ)d %(y0)r %(z0)r %(y1)r %(z1)r}
geomTransf Linear 1 0 -1 0
element dispBeamColumnThermal 1 1 2 5 1 1
pattern Plain 1 Linear {eleLoad -ele 1 -type -beamThermal 1. %(e0)r .2 %(e1)r}
constraints Transformation; numberer Plain; system FullGeneral; test NormUnbalance 1e-7 10; algorithm Newton
integrator LoadControl 100.; analysis Static
foreach i {1 2} {
  if {[analyze 1]} {puts stderr FAILED; exit 1}
  reactions
  puts stderr "REACTION [nodeReaction 1 1] [nodeReaction 1 5]"
}
"""


def test_classic_tcl(tmp_path):
    exe = tcl_exe()
    if exe is None:
        pytest.skip("classic Tcl program not built")
    script = tmp_path / "bar.tcl"
    script.write_text(_TCL % dict(E=E, ALPHA=ALPHA, NY=NY, NZ=NZ, y0=-H / 2, z0=-B / 2, y1=H / 2, z1=B / 2,
                                  e0=-EY, e1=EY))
    done = subprocess.run([exe, str(script)], capture_output=True, text=True, errors="replace", timeout=120)
    got = [list(map(float, r.split()[1:])) for r in done.stderr.splitlines() if r.startswith("REACTION")]
    want = [exact("clamped", "y", t)[1][0][[0, 4]] for t in (100.0, 200.0)]
    assert len(got) == 2, done.stderr[-2000:]
    near(got, want)
