"""WP-286: Newton on a coupled u-p element with the SAS-ME dual tangent.

One SSPbrickUP (unit cube, rollers on x=0, y=0, z=0), LadrunoSANISAND IntScheme 129 with the
adopted SAS setting. Drained isotropic confinement to 100 kPa at stage 0 (pore pressure fixed),
the flip to stage 1, then the pore pressure is freed (undrained) and the top face is pushed
down by displacement control. Transient Newmark: SSPbrickUP keeps the solid-fluid coupling Q
and the permeability H in getDamp(), so a Static analysis would decouple the fluid.

  * TolR 1e-6, `-dualTangent off` (the continuum tangent SAS-ME hands out today): LINEAR
    convergence, observed order 1 inside each step (n2/n1 = n3/n2, about 1e-4);
  * the same deck with `-dualTangent on`: QUADRATIC, n2 = C n1^2 with one C across steps whose
    n1 spans more than a decade (the log-log slope of n2 against n1 is 2), fewer iterations,
    every replay bit-identical to the production update;
  * at the adopted TolR 1e-4 neither tangent converges the first undrained push step: the
    increment norm stalls near 1e-4 and wanders (the plateau seen on the 3D footing). That is
    the UPDATE, not the tangent: the SAS-ME map is not smooth at that tolerance (quirk
    WP-286), and TolR 1e-5 converges the same step with both.
"""
import math
import os
import sys

import pytest

from _testbed import ops

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(_HERE), "Ladruno_scripts"))
import sanisand_replay as sr  # noqa: E402

pytestmark = [pytest.mark.zone_a]

P = list(sr.CAMPAIGN_PARAMS)
ADOPTED = ("-Presidual", 0.0, "-Pmin", 0.0101, "-maxSubsteps", 2000, "-flipAlphaIn", "init",
           "-honorTolR", 0, "-sasHFloor", 1.0, "-sasReseatHyst", 1.0, "-sasSoftCap", 0.5)
_X = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
FLOOR = 1.0e-11            # increment norms below this are round-off (~1e-12 here)


def push(tolr, flag, nsteps, du=-2.0e-4):
    """Return [(rc, nonzero increment norms of the step)], dualTangentStats."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 4)
    for i, x in enumerate(_X):
        ops.node(i + 1, *map(float, x))
        ops.fix(i + 1, int(x[0] == 0), int(x[1] == 0), int(x[2] == 0), 1)   # drained
    ops.nDMaterial("LadrunoSANISAND", 1, *P, 129, 2, 1, 1.0e-7, tolr, *ADOPTED,
                   "-dualTangent", flag)
    ops.element("SSPbrickUP", 1, *range(1, 9), 1, 2.2e6, 1.0, 1.0e-7, 1.0e-7, 1.0e-7, 0.8, 1.5e-9)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for i, x in enumerate(_X):                     # 100 kPa on the faces x=1, y=1, z=1
        ops.load(i + 1, -25.0 * x[0], -25.0 * x[1], -25.0 * x[2], 0.0)
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-12, 60, 0)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(10):
        assert ops.analyze(1, 0.1) == 0
    ops.loadConst("-time", 0.0)
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    assert ops.analyze(1, 1.0) == 0
    for i in range(8):                             # undrained
        ops.remove("sp", i + 1, 4)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    for i, x in enumerate(_X):
        if x[2] == 1:
            ops.sp(i + 1, 3, du)
    hist = []
    for _ in range(nsteps):
        rc = ops.analyze(1, 1.0)
        hist.append((rc, [v for v in ops.testNorm() if v > 0.0]))
        if rc != 0:
            break
    st = list(ops.eleResponse(1, "dualTangentStats"))
    ops.wipe()
    return hist, st


def _iterates(norms):
    """The Newton iterates above the floor; the first norm is the imposed push itself."""
    return [v for v in norms[1:] if v > FLOOR]


def test_dual_tangent_converges_quadratically_where_the_continuum_is_linear():
    off, st_off = push(1.0e-6, "off", 10)
    on, st_on = push(1.0e-6, "on", 10)
    assert all(rc == 0 for rc, _ in off) and len(off) == 10, off
    assert all(rc == 0 for rc, _ in on) and len(on) == 10, on

    # off: linear -- inside a step the ratio of successive increments is constant
    orders = []
    for _, n in off:
        v = _iterates(n)
        if len(v) >= 3:
            orders.append(math.log(v[2] / v[1]) / math.log(v[1] / v[0]))
    assert len(orders) >= 8 and all(0.8 < p < 1.2 for p in orders), orders

    # on: quadratic -- n2 = C n1^2, the same C in every step while n1 moves over a decade
    pairs = []
    for _, n in on:
        v = _iterates(n)
        assert len(v) >= 2, n
        pairs.append((v[0], v[1]))
    x = [math.log(a) for a, _ in pairs]
    y = [math.log(b) for _, b in pairs]
    assert max(x) - min(x) > math.log(10.0), pairs
    mx, my = sum(x) / len(x), sum(y) / len(y)
    slope = (sum((a - mx) * (b - my) for a, b in zip(x, y))
             / sum((a - mx) ** 2 for a in x))
    assert 1.8 < slope < 2.2, f"observed order across steps {slope:.2f}: {pairs}"
    cs = [b / a ** 2 for a, b in pairs]
    assert max(cs) / min(cs) < 3.0, cs

    # fewer iterations, and the duals were really handed out, replayed bit for bit
    assert sum(len(n) for _, n in on) < sum(len(n) for _, n in off)
    assert len(st_on) == 20 and st_on[18] > 0 and st_on[14] == 0.0 and st_on[10] == 0.0, st_on
    assert st_off[18] == 0.0, st_off


def test_tolr_1e4_plateau_is_the_update_not_the_tangent():
    for flag in ("off", "on"):
        h, _ = push(1.0e-4, flag, 1)
        rc, n = h[0]
        assert rc != 0, f"{flag}: the first undrained step converged at TolR 1e-4 ({n[:8]})"
        assert min(n[2:]) > 1.0e-6, f"{flag}: no plateau: {n[:12]}"
    for flag in ("off", "on"):
        h, _ = push(1.0e-5, flag, 1)
        assert h[0][0] == 0, f"{flag}: TolR 1e-5 did not converge the step ({h[0][1][:8]})"
