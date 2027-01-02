"""A 2-D truss takes no force from a 3-D truss of an earlier model (#1756).

The truss classes return their force in a vector that all trusses with the same number of DOFs share. A 2-D truss with
3 DOFs per node and a 3-D truss with 3 DOFs per node both use the one of 6 entries (12 for `N4BiaxialTruss`). The 2-D truss
wrote only its translations, so entry 2 and 5 kept the vertical force of the last 3-D truss, and the frame got it as a
moment at both ends, with return code 0. WP-228 repaired the matrix; `corotTruss` and its relatives clear both, and are
here as controls.

Each case solves the same frame twice, after a 3-D truss without force and after one that carries 50. The first run leaves
zeros behind, so it is right with the fault too. Two checks: the same displacements, and no moment at the truss.

Measured wall time: below 1 s.
"""
import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

E = 1000.0
FOUR_NODES = ("N4BiaxialTruss",)
AUX_NODES = ("Truss2", "CorotTruss2")
KINDS = ["Truss", "TrussSection", "Truss2", "N4BiaxialTruss", "InertiaTruss",
         "corotTruss", "corotTrussSection", "CorotTruss2"]


def _truss(kind, tag, i, j, k, m):
    """The truss i-j; k-m are the second diagonal or the two nodes that only measure a strain."""
    if kind in FOUR_NODES + AUX_NODES:
        ops.element(kind, tag, i, j, k, m, 0.1, 1)
    elif kind == "InertiaTruss":
        ops.element(kind, tag, i, j, 2.0)
    elif kind.endswith("Section"):
        ops.element(kind, tag, i, j, 1)
    else:
        ops.element(kind, tag, i, j, 0.1, 1)


def _new(ndm):
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", 3)
    ops.uniaxialMaterial("Elastic", 1, E)
    ops.uniaxialMaterial("Elastic", 3, 0.1 * E)
    ops.section("Uniaxial", 1, 3, "P")
    ops.uniaxialMaterial("Elastic", 2, E)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)


def _solve(transient):
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1e-10, 20, 0)
    ops.algorithm("Newton")
    if transient:
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")
        assert ops.analyze(1, 0.1) == 0
    else:
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        assert ops.analyze(1) == 0


def _space_truss(kind, load):
    """One inclined 3-D truss under a vertical load. Springs hold the free nodes. Returns what shows a vertical force."""
    _new(3)
    for tag, x, z in ((1, 0.0, 0.0), (2, 4.0, 3.0), (3, 4.0, 0.0), (4, 0.0, 3.0)):
        ops.node(tag, x, 0.0, z)
        ops.node(tag + 10, x, 0.0, z)
        ops.fix(tag + 10, 1, 1, 1)
        ops.element("zeroLength", tag + 10, tag + 10, tag, "-mat", 2, 2, 2, "-dir", 1, 2, 3)
        ops.mass(tag, 1.0, 1.0, 1.0)
    _truss(kind, 1, 1, 2, 3, 4)
    for tag in (2, 4):
        ops.load(tag, 0.0, 0.0, load)
    _solve(kind == "InertiaTruss")
    if kind == "InertiaTruss":   # its force is m times the accelerations; asking for the force would clear the vector
        return ops.nodeAccel(2, 3)
    return ops.eleResponse(1, "forces")[2]


def _plane_frame(kind):
    """Two columns on fixed feet, and the truss between them. Returns the displacements and the truss forces."""
    _new(2)
    for tag, x, y in ((1, 0.0, 0.0), (2, 4.0, 3.0), (3, 4.0, 0.0), (4, 0.0, 3.0)):
        ops.node(tag, x, y)
    ops.fix(1, 1, 1, 1)
    ops.fix(3, 1, 1, 1)
    ops.geomTransf("Linear", 1)
    ops.element("elasticBeamColumn", 11, 1, 4, 1.0, E, 10.0, 1)
    ops.element("elasticBeamColumn", 12, 3, 2, 1.0, E, 10.0, 1)
    _truss(kind, 1, 1, 2, 3, 4)
    ops.load(2, 1.0, 0.0, 0.0)
    _solve(False)
    forces = ops.eleResponse(1, "forces")
    return [ops.nodeDisp(n, d) for n in (2, 4) for d in (1, 2, 3)], forces


@pytest.mark.parametrize("kind", KINDS)
def test_a_plane_truss_takes_nothing_from_a_space_truss(kind):
    _space_truss(kind, 0.0)
    clean, _ = _plane_frame(kind)
    left = _space_truss(kind, 50.0)
    assert abs(left) > 1e-3, "the 3-D truss has no vertical force, so this case shows nothing"
    after, forces = _plane_frame(kind)
    ops.wipe()

    assert abs(clean[0]) > 1e-4
    assert after == pytest.approx(clean, rel=1e-12, abs=1e-15)
    assert [forces[i] for i in range(2, len(forces), 3)] == [0.0] * (len(forces) // 3)
