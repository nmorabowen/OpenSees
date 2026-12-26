"""#1563: MVLEM_3D, SFI_MVLEM_3D and E_SFI_MVLEM_3D with a density counted the
resisting force twice in getResistingForceIncInertia, so no transient was right."""
import math

import pytest

from _testbed import ops

pytestmark = pytest.mark.zone_a

WALLS = ["MVLEM_3D", "SFI_MVLEM_3D", "E_SFI_MVLEM_3D"]
TOP = (3, 4)


def build(kind, density=2.4, load=None, alpha=0.0):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    for tag, x in enumerate([(0, 0, 0), (1, 0, 0), (1, 0, 1.5), (0, 0, 1.5)], 1):
        ops.node(tag, *map(float, x))
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(2, 1, 1, 1, 1, 1, 1)
    two = ("-thick", 0.2, 0.2, "-width", 0.5, 0.5)
    if kind == "MVLEM_3D":
        ops.uniaxialMaterial("Elastic", 1, 3.0e4)
        ops.uniaxialMaterial("Elastic", 2, 2.0e5)
        ops.uniaxialMaterial("Elastic", 3, 1.0e3)
        mats = ("-rho", 0.01, 0.01, "-matConcrete", 1, 1, "-matSteel", 2, 2, "-matShear", 3)
    elif kind == "SFI_MVLEM_3D":
        ops.nDMaterial("ElasticIsotropic", 1, 3.0e4, 0.2)
        mats = ("-mat", 1, 1)
    else:  # E_SFI takes FSAM panels only
        ops.uniaxialMaterial("SteelMPF", 1, 450.0, 450.0, 2.0e5, 0.02, 0.02, 20.0, 0.925, 0.15)
        ops.uniaxialMaterial("ConcreteCM", 2, -40.0, -0.002, 3.0e4, 7.0, 1.035, 2.0, 1.0e-4,
                             1.2, 10000)
        ops.nDMaterial("FSAM", 3, 0.0, 1, 1, 2, 0.01, 0.01, 0.2, 0.01)
        mats = ("-mat", 3, 3)
    ops.element(kind, 1, 1, 2, 3, 4, 2, *two, *mats, "-Density", density)
    if load:
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        for node, values in load.items():
            ops.load(node, *values, 0.0, 0.0, 0.0)
    if alpha:
        ops.rayleigh(alpha, 0.0, 0.0, 0.0)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")


def response():
    return [ops.nodeDisp(n, d) for n in TOP for d in (1, 2, 3)]


def transient(dt, steps):
    ops.wipeAnalysis()
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1.0e-11, 20)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient", "-noWarnings")
    for _ in range(steps):
        assert ops.analyze(1, dt) == 0
    return response()


def first_mode(kind):
    """omega, and a nodal load whose response is mode 1 alone (equal nodal masses,
    massless rotations)."""
    build(kind)
    omega = math.sqrt(ops.eigen("-fullGenLapack", 1)[0])
    shape = {n: [ops.nodeEigenvector(n, 1, d) for d in (1, 2, 3)] for n in TOP}
    peak = max(abs(v) for values in shape.values() for v in values)
    # small enough that the concrete of the FSAM panels stays linear
    return omega, {n: [1.0e-4 * v / peak for v in values] for n, values in shape.items()}


def static(kind, load):
    build(kind, load=load)
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Linear")
    ops.analysis("Static", "-noWarnings")
    assert ops.analyze(1) == 0
    return response()


@pytest.mark.parametrize("kind", WALLS)
def test_damped_step_load_settles_at_the_static_answer(kind):
    omega, load = first_mode(kind)
    exact = static(kind, load)
    build(kind, load=load, alpha=2.0 * omega)  # critical damping of mode 1
    period = 2.0 * math.pi / omega
    got = transient(period / 20, 200)
    assert got == pytest.approx(exact, rel=1.0e-4, abs=1.0e-6 * max(map(abs, exact)))


@pytest.mark.parametrize("kind", WALLS)
def test_undamped_swing_has_the_eigen_period(kind):
    omega, load = first_mode(kind)
    exact = static(kind, load)
    peak = max(map(abs, exact))
    period = 2.0 * math.pi / omega
    build(kind, load=load)
    half = transient(period / 400, 200)
    assert half == pytest.approx([2.0 * v for v in exact], abs=1.0e-3 * peak)
    full = transient(period / 400, 200)
    assert full == pytest.approx([0.0] * len(exact), abs=2.0e-2 * peak)
