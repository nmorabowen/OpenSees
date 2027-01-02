"""#1788: the derivative with respect to the density belongs to the mass that bbarBrickWithSensitivity uses.

getMassSensitivity was zero, so sensNodeDisp of a density was 0 without a message, with either mass. The reference is a
central difference of the whole run with the model built again. The parameters E and nu were right and stay as controls.

The inertia force with -lumped is in test_wp1753_brick_lumped_residual.py, for the three bricks.

Measured wall time: about 2 s.
"""
import numpy as np
import pytest

import opensees as ops

pytestmark = [pytest.mark.zone_a]

SKEW = [(0.0, 0.0, 0.0), (1.1, 0.1, 0.0), (1.0, 1.2, -0.1), (-0.1, 0.9, 0.1),
        (0.1, 0.0, 1.3), (1.2, -0.1, 1.1), (1.0, 1.0, 1.2), (0.0, 1.1, 0.9)]
VALUES = {"E": 1000.0, "nu": 0.3, "rho": 2.0}
LOADS = ["nodal load", "one ground motion", "three ground motions"]


def _run(values, lumped, load, alpha_m, parameters=()):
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
            ops.pattern("UniformExcitation", direction, direction, "-accel", 1)
    if alpha_m:
        ops.rayleigh(alpha_m, 0.0, 0.0, 0.0)
    for tag, name in enumerate(parameters, 1):
        ops.parameter(tag, "element", 1, "material", name)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1e-10, 5)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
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


@pytest.mark.parametrize("alpha_m", [0.0, 0.3], ids=["no damping", "alphaM"])
@pytest.mark.parametrize("load", LOADS)
@pytest.mark.parametrize("lumped", [False, True], ids=["consistent", "lumped"])
def test_the_sensitivities_are_those_of_central_differences(lumped, load, alpha_m):
    _, sens = _run(VALUES, lumped, load, alpha_m, list(VALUES))
    for tag, (name, value) in enumerate(VALUES.items()):
        h = 1e-4 * value
        up, down = ({**VALUES, name: value + s * h} for s in (1, -1))
        want = (_run(up, lumped, load, alpha_m)[0] - _run(down, lumped, load, alpha_m)[0]) / (2.0 * h)
        assert np.abs(sens[:, tag] - want).max() < 1e-5 * np.abs(want).max(), name
