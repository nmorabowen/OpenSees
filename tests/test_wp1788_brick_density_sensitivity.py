"""#1788: the derivative with respect to the density belongs to the mass that bbarBrickWithSensitivity uses.

getMassSensitivity was zero, so sensNodeDisp of a density was 0 without a message, with either mass. The reference is a
central difference of the whole run with the model built again. The parameters E and nu were right and stay as controls.

Two faults outside the element were in the way, and any element with a density parameter had them:
  * Element::getDampSensitivity lost alphaM dM/dh when Rayleigh damping has a stiffness term too;
  * UniformExcitation left its -fact out of the load sensitivity, and the motion of a rotation.

The inertia force with -lumped is in test_wp1753_brick_lumped_residual.py, for the three bricks.

Measured wall time: about 3 s.
"""
import numpy as np
import pytest

import opensees as ops

pytestmark = [pytest.mark.zone_a]

SKEW = [(0.0, 0.0, 0.0), (1.1, 0.1, 0.0), (1.0, 1.2, -0.1), (-0.1, 0.9, 0.1),
        (0.1, 0.0, 1.3), (1.2, -0.1, 1.1), (1.0, 1.0, 1.2), (0.0, 1.1, 0.9)]
VALUES = {"E": 1000.0, "nu": 0.3, "rho": 2.0}
LOADS = ["nodal load", "one ground motion", "three ground motions"]
# alphaM with each stiffness term, and with all of them
RAYLEIGH = {"betaK": (0.5, 0.003, 0.0, 0.0), "betaK0": (0.5, 0.0, 0.003, 0.0), "betaKc": (0.5, 0.0, 0.0, 0.003),
            "all": (0.5, 0.001, 0.001, 0.001)}


def _analysis():
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1e-10, 5)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")


def _agrees(sens, want):
    assert np.abs(want).max() > 0.0
    return np.abs(sens - want).max() < 1e-5 * np.abs(want).max()


def _run(values, lumped, load, rayleigh, parameters=(), factor=None):
    """40 steps: the displacements of the free nodes and, for each parameter, their sensitivities."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for n, x in enumerate(SKEW, 1):
        ops.node(n, *x)
    for n in range(1, 5):
        ops.fix(n, 1, 1, 1)
    ops.nDMaterial("ElasticIsotropic", 1, values["E"], values["nu"], values["rho"])
    ops.element("bbarBrickWithSensitivity", 1, *range(1, 9), 1, 0.0, 0.0, 0.0, *(["-lumped"] if lumped else []))
    ops.timeSeries("Trig", 1, 0.0, 1e9, 0.4)
    if load == "nodal load":
        ops.pattern("Plain", 1, 1)
        ops.load(7, 1.0, 0.5, -0.3)
    else:
        for direction in range(1, 2 if load == "one ground motion" else 4):
            ops.pattern("UniformExcitation", direction, direction, "-accel", 1,
                        *([] if factor is None else ["-fact", factor * direction]))
    if any(rayleigh):
        ops.rayleigh(*rayleigh)
    for tag, name in enumerate(parameters, 1):
        ops.parameter(tag, "element", 1, "material", name)
    _analysis()
    if parameters:
        ops.sensitivityAlgorithm("-computeAtEachStep")
    disp, sens = [], []
    for _ in range(40):
        assert ops.analyze(1, 0.02) == 0
        disp.append([ops.nodeDisp(n, d) for n in range(5, 9) for d in (1, 2, 3)])
        sens.append([[ops.sensNodeDisp(n, d, tag) for n in range(5, 9) for d in (1, 2, 3)]
                     for tag in range(1, len(parameters) + 1)])
    ops.wipe()
    return np.array(disp), np.array(sens)


def _brick_agrees(names, *case, **more):
    """One run with the sensitivities of names against two runs for each of them."""
    _, sens = _run(VALUES, *case, names, **more)
    for tag, name in enumerate(names):
        h = 1e-4 * VALUES[name]
        up, down = (_run({**VALUES, name: VALUES[name] + s * h}, *case, **more)[0] for s in (1, -1))
        assert _agrees(sens[:, tag], (up - down) / (2.0 * h)), name


@pytest.mark.parametrize("alpha_m", [0.0, 0.3], ids=["no damping", "alphaM"])
@pytest.mark.parametrize("load", LOADS)
@pytest.mark.parametrize("lumped", [False, True], ids=["consistent", "lumped"])
def test_the_sensitivities_are_those_of_central_differences(lumped, load, alpha_m):
    _brick_agrees(list(VALUES), lumped, load, (alpha_m, 0.0, 0.0, 0.0))


@pytest.mark.parametrize("terms", RAYLEIGH)
@pytest.mark.parametrize("load", LOADS[:2])
@pytest.mark.parametrize("lumped", [False, True], ids=["consistent", "lumped"])
def test_density_with_alpha_m_and_a_stiffness_term(lumped, load, terms):
    """The stiffness does not depend on the density, so nothing is missing from these sensitivities."""
    _brick_agrees(["rho"], lumped, load, RAYLEIGH[terms])


@pytest.mark.parametrize("load", LOADS[1:])
@pytest.mark.parametrize("lumped", [False, True], ids=["consistent", "lumped"])
def test_density_under_a_ground_motion_with_a_factor(lumped, load):
    _brick_agrees(["rho"], lumped, load, (0.0, 0.0, 0.0, 0.0), factor=1.7)


# -- the same two faults without the brick -------------------------------------------------------------------------------

def _line(build, ndm, ndf, steps, dof, parameter=()):
    """Node 1 fixed, node 2 free in the first ndm dofs: displacement and sensitivity of node 2 in dof."""
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", ndf)
    build()
    if parameter:
        ops.parameter(1, *parameter)
    _analysis()
    if parameter:
        ops.sensitivityAlgorithm("-computeAtEachStep")
    out = []
    for _ in range(steps):
        assert ops.analyze(1, 0.02) == 0
        out.append(ops.sensNodeDisp(2, dof, 1) if parameter else ops.nodeDisp(2, dof))
    ops.wipe()
    return np.array(out)


TRUSSES = {"Truss": ("Truss", 1, 1, 2, 1.0, 1), "TrussSection": ("TrussSection", 1, 1, 2, 1),
           "Truss2": ("Truss2", 1, 1, 2, 1, 2, 1.0, 1)}


@pytest.mark.parametrize("terms", ["alphaM", *RAYLEIGH])
@pytest.mark.parametrize("damped", [True, False], ids=["-doRayleigh", "without"])
@pytest.mark.parametrize("kind", TRUSSES)
def test_truss_density_with_alpha_m_and_a_stiffness_term(kind, damped, terms):
    """Without -doRayleigh the truss has no Rayleigh damping, so its derivative has none either."""
    def build(rho):
        ops.node(1, 0.0, 0.0)
        ops.node(2, 1.0, 0.0)
        ops.fix(1, 1, 1)
        ops.fix(2, 0, 1)
        ops.uniaxialMaterial("Elastic", 1, 100.0)
        ops.section("Uniaxial", 1, 1, "P")
        ops.element(*TRUSSES[kind], "-rho", rho, *(["-doRayleigh", 1] if damped else []))
        ops.timeSeries("Trig", 1, 0.0, 1e9, 0.4)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 1.0, 0.0)
        ops.rayleigh(*RAYLEIGH.get(terms, (0.5, 0.0, 0.0, 0.0)))

    sens = _line(lambda: build(2.0), 2, 2, 40, 1, ("element", 1, "rho"))
    up, down = (_line(lambda: build(2.0 + h), 2, 2, 40, 1) for h in (2e-4, -2e-4))
    assert _agrees(sens, (up - down) / 4e-4)


@pytest.mark.parametrize("damped", [True, False], ids=["-doRayleigh", "without"])
def test_zero_length_stiffness_with_two_stiffness_terms(damped):
    """zeroLength has the derivative of the initial stiffness and not of the committed one, which cleared the first. Its
    betaKc is small enough to leave the reference alone."""
    def build(E):
        ops.node(1, 0.0)
        ops.node(2, 0.0)
        ops.fix(1, 1)
        ops.mass(2, 2.0)
        ops.uniaxialMaterial("Elastic", 1, E)
        ops.element("zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1, *(["-doRayleigh", 1] if damped else []))
        ops.timeSeries("Trig", 1, 0.0, 1e9, 0.4)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 1.0)
        ops.rayleigh(0.0, 0.0, 0.01, 1e-12)

    sens = _line(lambda: build(100.0), 1, 1, 40, 1, ("element", 1, "material", 1, "E"))
    up, down = (_line(lambda: build(100.0 + h), 1, 1, 40, 1) for h in (1e-2, -1e-2))
    assert _agrees(sens, (up - down) / 2e-2)


@pytest.mark.parametrize("direction", [1, 2, 3], ids=["x", "y", "rotation"])
def test_nodal_mass_under_a_ground_motion_with_a_factor(direction):
    """A mass on a spring in x. A ground that turns about z moves it in x by minus its y."""
    def build(mass):
        ops.node(1, 1.3, 2.1)
        ops.node(2, 1.3, 2.1)
        ops.fix(1, 1, 1, 1)
        ops.mass(2, mass, mass, 0.0)
        ops.uniaxialMaterial("Elastic", 1, 50.0)
        ops.element("zeroLength", 1, 1, 2, "-mat", 1, 1, 1, "-dir", 1, 2, 3)
        ops.timeSeries("Trig", 1, 0.0, 1e9, 0.4)
        ops.pattern("UniformExcitation", 1, direction, "-accel", 1, "-fact", 1.7)

    dof = 2 if direction == 2 else 1
    sens = _line(lambda: build(2.0), 2, 3, 40, dof, ("node", 2, "mass", "xy"))
    up, down = (_line(lambda: build(2.0 + h), 2, 3, 40, dof) for h in (2e-4, -2e-4))
    assert _agrees(sens, (up - down) / 4e-4)
