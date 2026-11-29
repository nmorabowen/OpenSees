"""WP-270: the curved, sliding mortar Newton deck (tests/_testbed/mortar_geomtan_newton.py) as a gate.

The same deck twice, the shipped penalty-Gram tangent vs `-mortar -geomtan`: both must finish, the
converged curves must be the same to the convergence tolerance (compare curves BEFORE iterations),
and the consistent tangent must not take more Newton iterations in total. The iteration counts and
wall times themselves are the orchestrator's measurement (run the deck's main()).
"""
import pytest

from _testbed import ops
from _testbed import mortar_geomtan_newton as deck

pytestmark = [pytest.mark.zone_a]

TOL = 1.0e-10


def test_wp270_deck_same_curves_and_fewer_iterations():
    its_d, curve_d, fail_d, _, _ = deck.run(ops, False, TOL, 60)
    its_g, curve_g, fail_g, _, _ = deck.run(ops, True, TOL, 60)
    assert fail_d == 0 and fail_g == 0, (its_d, its_g)
    assert len(curve_d) == len(curve_g) == deck.NPRESS + deck.NSLIDE
    worst = 0.0
    for a, b in zip(curve_d, curve_g):
        for x, y in zip(a, b):
            worst = max(worst, abs(x - y))
    # displacements in length units ~1; NormDispIncr 1e-10 bounds each converged point well below
    assert worst <= 1e-8, f"the two tangents converged to different curves ({worst:.3e})"
    assert sum(its_g) <= sum(its_d), (sum(its_g), sum(its_d))
