"""WP-318, Amendment 4: the finite element of tests/mpm_slope_collapse_moving.py is the one the brief describes.

One short check, without the engine. The table of the amendment is made by the script; nothing here gates it.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

pytest.importorskip("scipy")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import mpm_slope_collapse_moving as Q  # noqa: E402

pytestmark = pytest.mark.zone_a


def test_moving_element_is_the_mpm_point():
    """The assembled matrix is the derivative of the force, and each Gauss point has the force (section 2.1) and the
    matrix (2.2) of an MPM particle with the same gradients, state and strain increment."""
    differences, force, matrix, yielded = Q.check()
    assert yielded >= 10, yielded
    assert force <= 1e-12 and matrix <= 1e-12, (force, matrix)
    assert differences <= 1e-6, differences
