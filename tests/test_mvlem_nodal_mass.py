"""#1563: MVLEM computed its nodal mass while the height was still 0, so -Density
gave no mass."""
import pytest

from _testbed import ops

pytestmark = pytest.mark.zone_a

WIDTH, THICK, HEIGHT, DENSITY = (0.5, 0.5), 0.2, 3.0, 2.4


def wall():
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 0.0, HEIGHT)
    ops.fix(1, 1, 1, 1)
    ops.uniaxialMaterial("Elastic", 1, 3.0e4)
    ops.uniaxialMaterial("Elastic", 2, 2.0e5)
    ops.uniaxialMaterial("Elastic", 3, 1.0e3)
    ops.element("MVLEM", 1, DENSITY, 1, 2, 2, 0.4, "-thick", THICK, THICK, "-width", *WIDTH,
                "-rho", 0.01, 0.01, "-matConcrete", 1, 1, "-matSteel", 2, 2, "-matShear", 3)


def test_density_gives_half_the_wall_mass_to_each_node():
    wall()
    half = DENSITY * sum(WIDTH) * THICK * HEIGHT / 2.0
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.integrator("GimmeMCK", 1.0, 0.0, 0.0)
    ops.algorithm("Linear")
    ops.analysis("Transient", "-noWarnings")
    ops.analyze(1, 0.0)  # massless rotations make M singular; only the matrix is wanted
    mass = ops.printA("-ret")
    assert [mass[i * 3 + i] for i in range(3)] == pytest.approx([half, half, 0.0])
