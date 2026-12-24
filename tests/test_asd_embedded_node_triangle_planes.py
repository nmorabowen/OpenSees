"""ASDEmbeddedNodeElement on a triangle must not depend on the plane of the triangle.

With three retained nodes in 3D the element dropped the z distance of the constrained
node from its local coordinates (the third column of the inverse Jacobian was zeroed),
so its weights were right only on a horizontal triangle: on a vertical one a node on
corner 3 followed corner 1.  The oracle is the definition of the weights: the area
coordinates of the constrained node, or of its projection when it is off the plane.
"""
import itertools

import numpy as np
import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a, pytest.mark.t0]

PLANES = {
    "horizontal": ((0, 0, 0), (1, 0, 0), (0, 1, 0)),
    "vertical-x": ((0, 0, 0), (0, 1, 0), (0, 0, 1)),
    "vertical-y": ((0, 0, 0), (1, 0, 0), (0, 0, 1)),
    "inclined-45": ((0, 0, 0), (1, 0, 0), (0, 1, 1)),
    "octahedral": ((1, 0, 0), (0, 1, 0), (0, 0, 1)),
    "scalene": ((.3, -1.2, .4), (2.1, .5, -.7), (-.4, .9, 1.6)),
}
#: ndf, element options, and the DOFs that the element ties
OPTIONS = {"u": (3, (), (1, 2, 3)), "u-p": (4, ("-p",), (1, 2, 3, 4)),
           "u-rot": (6, ("-rot",), (1, 2, 3))}
WEIGHTS = (.5, .3, .2)
K = 1.0e9


def _weights(corners, point, options="u"):
    """What the constrained node takes from a unit value at each corner, per DOF."""
    ndf, args, dofs = OPTIONS[options]
    out = np.empty((3, len(dofs)))
    for corner in range(3):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", ndf)
        for i, x in enumerate(corners):
            ops.node(i + 1, *map(float, x))
            ops.fix(i + 1, *(int(i != corner or d not in dofs)
                             for d in range(1, ndf + 1)))
        ops.node(4, *map(float, point))
        ops.element("ASDEmbeddedNodeElement", 1, 4, 1, 2, 3, *args, "-K", K,
                    *(("-KP", K) if options == "u-p" else ()))
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        for d in dofs:
            ops.sp(corner + 1, d, 1.0)
        ops.constraints("Transformation")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.algorithm("Linear")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        assert ops.analyze(1) == 0
        out[corner] = [ops.nodeDisp(4, d) for d in dofs]
    ops.wipe()
    return out


def _is(got, want):
    np.testing.assert_allclose(got, np.tile(np.array(want)[:, None],
                                            (1, got.shape[1])), atol=1e-8)


@pytest.mark.parametrize("options", OPTIONS)
@pytest.mark.parametrize("plane", PLANES)
def test_the_weights_are_the_area_coordinates_on_any_plane(plane, options):
    corners = np.array(PLANES[plane], float)
    _is(_weights(corners, WEIGHTS @ corners, options), WEIGHTS)


@pytest.mark.parametrize("order", list(itertools.permutations(range(3))))
def test_the_order_of_the_corners_does_not_matter(order):
    corners = np.array(PLANES["vertical-x"], float)
    _is(_weights(corners[list(order)], WEIGHTS @ corners),
        [WEIGHTS[i] for i in order])


@pytest.mark.parametrize("corner", range(3))
@pytest.mark.parametrize("plane", PLANES)
def test_a_node_on_a_corner_follows_that_corner(plane, corner):
    corners = np.array(PLANES[plane], float)
    _is(_weights(corners, corners[corner]), np.eye(3)[corner])


@pytest.mark.parametrize("plane", PLANES)
def test_a_node_off_the_plane_takes_the_weights_of_its_projection(plane):
    corners = np.array(PLANES[plane], float)
    normal = np.cross(corners[1] - corners[0], corners[2] - corners[0])
    gap = .05 * normal / np.linalg.norm(normal)
    _is(_weights(corners, WEIGHTS @ corners + gap), WEIGHTS)
