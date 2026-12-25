"""WP-320: what `mpm opening off` (the default) must keep. No test here issues `mpm opening`, so the
file runs, and must stay green, before and after the C++ of WP-320.

* the one-point cases of tests/mpm_opening_cases.txt under today's law, modes F and A, against the
  oracle's "off" law: today's DruckerPrager books the opening as plastic strain (the defect of #1339);
* the bounce deck: the body lands about 5 % too large and stays so (the control of gate O11);
* the undrained column: the effective pressure of today (the control of gate O6).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ladruno_mpm_opening_harness as H  # noqa: E402
import mpm_opening_reference as R  # noqa: E402

pytestmark = pytest.mark.zone_a
PATHS = R.case_paths()


@pytest.fixture(scope="module")
def ops():
    from _testbed import ops as o
    if not hasattr(o, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
    yield o
    o.wipe()


@pytest.mark.parametrize("mode", ["F", "A"])
def test_todays_law_on_every_case(ops, mode):
    worst = {}
    for name, (k, form, path) in PATHS.items():
        got = H.onepoint(ops, R.MATS[k], form, path, mode)
        ref = R.run(R.Point(R.Mat(*R.MATS[k]), "off"), path)
        worst[name] = max(np.abs(a["sig"] - b.sig).max() / max(19.0, np.abs(b.sig).max())
                          for a, b in zip(got, ref))
    assert max(worst.values()) <= 1e-9, sorted(worst.items(), key=lambda q: -q[1])[:5]


def test_o1_fails_today(ops):
    """19 kPa comes back as 381, 1908 and 9542 kPa after opening by 0.2, 1 and 5 %."""
    for op, p in (("0.002", 381.434801), ("0.01", 1908.135484), ("0.05", 9541.638900)):
        k, form, path = PATHS[f"cycle_V1_PS_{op}"]
        s = H.onepoint(ops, R.MATS[k], form, path, "F")[-1]["sig"]
        assert np.allclose(-s[:, :3].sum(axis=1) / 3.0, p, rtol=1e-6)


@pytest.mark.parametrize("route,volume", [("F", 1.0474), ("A", 1.0531), ("MF", 1.0531)])
def test_o11_control_the_bounce_keeps_the_gap_as_volume(ops, route, volume):
    fly, end = H.bounce(ops, route, "off")
    assert end["V"] == pytest.approx(volume, abs=2e-3) and end["dy"] > 0.03


def test_o6_control_the_undrained_column_holds_itself_up(ops):
    t, pe, pw, err, _ = H.undrained(ops, "S", "off", T=0.2)[-1]
    assert t == pytest.approx(0.2, abs=1e-3)
    assert pe == pytest.approx(24.7, rel=0.02) and pw < -10.0
    assert err <= 0.02                          # p' = K (max theta - theta) at every particle
