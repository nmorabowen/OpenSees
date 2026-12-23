"""WP-1349 (#1350): the IMK hinge fallback never accepts a residual off the hinge law.

WP-261's safeguarded hinge solve accepts a point when the residual G = q - M is
below a round-off floor. The floor's scale summed |k_t * theta| with k_t the
tangent the hinge law REPORTS. A law with a jump reports about jump / ulp there,
so the floor grew with the jump and swallowed it: the solve "converged" on a
point where the end moment and the hinge moment differ by thousands, update()
returned 0, and the step was committed.

The law here is an ElasticMultiLinear whose second breakpoint is one ulp after
the first (strain 1e-3 -> nextafter(1e-3)); the moment jumps from 1e3 to 5e3
across it, and at 1e-3 itself the material returns 0 with a tangent of ~1.8e22.
Past the moment 1e3 the hinge equation q(theta) = M(theta) has no root. Before
the fix, steps 8-12 of the path committed with |q - M| from 1.1e3 to 2.3e3 and
analyze() = 0; only step 13 failed. Now the reported tangent enters the floor
capped at the element's rotation-resolution stiffness (initial tangents), so the
first root-free step fails, and every step before it holds the hinge law.
"""
import math

import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

_E, _A, _I, _L = 29000.0, 30.0, 1500.0, 144.0
_JUMP = math.nextafter(1.0e-3, 1.0)
_LAW = ("ElasticMultiLinear", 7, "-strain", -1.0, 1.0e-3, _JUMP, 1.0,
        "-stress", -1.0e6, 1.0e3, 5.0e3, 6.0e3)
_STEPS = 14


def _run():
    """Cantilever column, hinges at both ends; node 2 sways and rotates by sp.
    Returns per-step (analyze code, end moments q, hinge moments M)."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 0.0, _L)
    ops.uniaxialMaterial(*_LAW)
    ops.geomTransf("Linear", 1)
    ops.element("LadrunoIMKBeam", 1, 1, 2, _A, _E, _I, 1, "-matZ", 7)
    ops.fix(1, 1, 1, 1)
    rho = [0.0002 * (k + 1) for k in range(_STEPS)]
    for d, vals in ((1, [r * _L for r in rho]), (3, [-0.5 * r for r in rho])):
        ops.timeSeries("Path", d, "-dt", 1.0, "-values", 0.0, *vals, vals[-1])
        ops.pattern("Plain", d, d)
        ops.sp(2, d, 1.0)
    ops.fix(2, 0, 1, 0)
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1e-12, 10)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    rows = []
    for _ in range(_STEPS):
        ok = ops.analyze(1)
        q = ops.eleResponse(1, "basicForce")
        M = [ops.eleResponse(1, "hinge", k, "stress")[0] for k in (0, 1)]
        rows.append((ok, q, M))
        if ok != 0:
            break
    ops.wipe()
    return rows


def test_a_hinge_law_with_no_root_fails_the_step_instead_of_committing_off_it():
    rows = _run()
    failed = [n for n, r in enumerate(rows) if r[0] != 0]
    # the path reaches the jump: some step must fail
    assert failed, "every step committed, but past M = 1e3 the hinge equation has no root"
    for n, (ok, q, M) in enumerate(rows[:failed[0]]):
        for k in (0, 1):
            r = abs(q[1 + k] - M[k])
            assert math.isfinite(r) and r <= 1e-6, (
                f"step {n} committed (analyze 0) with end {k}: q = {q[1 + k]!r}, M = {M[k]!r}")
    # the moments before the jump are below 1e3 and the hinge law is linear there
    assert max(abs(rows[failed[0] - 1][2][k]) for k in (0, 1)) < 1.0e3
