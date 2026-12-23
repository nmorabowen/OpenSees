"""WP-1424: MultiLinear corrupted its bounds when a strain repeated (#1424).

`setTrialStrain` returns early when the strain moved less than DBL_EPSILON, and
left `tSlope` at the segment of the last yielding trial. The next `commitState`
then moved the bounds again:

1. After a positive yield `data(0,1)` already is the strain, so the second commit
   ran the negative branch and the elastic range became [e, e + 2 e1].
2. `revertToLastCommit` did not restore `tSlope` either, so a failed step whose
   trial was past yield did the same to a spring that never yielded, on either side.

The reference is mechanical, not a copy of the source: a multilinear backbone with
kinematic (Masing) unloading is a set of elastic-perfectly-plastic springs in
parallel with one elastic spring. It does not know what a repeated strain is.

Before the fix (5444bed77) the held and the failed-step tests fail, but for the
negative held step, where the second commit changes nothing. The first test is the
control: with no strain repeated the law was always right.
"""
import random

import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

PY = ((0.001, 100.0), (0.01, 150.0), (0.1, 152.0))
SOFTENING = ((0.002, 80.0), (0.006, 120.0), (0.015, 130.0), (0.04, 90.0), (0.2, 91.0))
CURVES = {"py": PY, "softening": SOFTENING}


def _reference(points, hist):
    """Stress along `hist` of the parallel springs that make up the backbone."""
    k, e0, s0 = [], 0.0, 0.0
    for e, s in points:
        k.append((s - s0) / (e - e0))
        e0, s0 = e, s
    jenkin = [[k[i] - k[i + 1], points[i][0], 0.0] for i in range(len(k) - 1)]
    x0, out = 0.0, []
    for x in hist:
        for j in jenkin:
            cap = abs(j[0]) * j[1]
            j[2] = min(max(j[2] + j[0] * (x - x0), -cap), cap)
        x0 = x
        out.append(sum(j[2] for j in jenkin) + k[-1] * x)
    return out


def _material(points):
    ops.uniaxialMaterial("MultiLinear", 1, *[v for p in points for v in p])


def _walk(points, seed, hold, n=120):
    rng, x, h = random.Random(seed), 0.0, []
    for _ in range(n):
        x += rng.gauss(0.0, 0.3) * points[-2][0]
        h.append(x)
        if hold and rng.random() < 0.3:
            h.extend([x] * rng.randint(1, 3))
    return h


@pytest.mark.parametrize("hold", [False, True], ids=["moving", "held"])
@pytest.mark.parametrize("curve", sorted(CURVES))
def test_random_history(curve, hold):
    points = CURVES[curve]
    cap = max(s for _, s in points)
    for seed in range(20):
        hist = _walk(points, seed, hold)
        ops.wipe()
        _material(points)
        ops.testUniaxialMaterial(1)
        got = []
        for x in hist:
            ops.setStrain(x)
            got.append(ops.getStress())
        assert got == pytest.approx(_reference(points, hist), abs=1e-11 * cap), f"seed {seed}"
    ops.wipe()


K_ELASTIC = 100.0


def _spring():
    """The law beside an elastic spring, loaded by a unit force on a linear series."""
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 0.0)
    ops.fix(1, 1)
    _material(PY)
    ops.uniaxialMaterial("Elastic", 2, K_ELASTIC)
    ops.element("zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1)
    ops.element("zeroLength", 2, 1, 2, "-mat", 2, "-dir", 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0)


def _steps(dlam, n, iters=30):
    ops.wipeAnalysis()
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1e-10, iters, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", dlam)
    ops.analysis("Static")
    return ops.analyze(n)


def _state():
    return ops.nodeDisp(2, 1), ops.eleResponse(1, "material", 1, "stress")[0]


def _on_backbone(sign):
    """The path was monotonic, so the spring is on its curve and carries what the elastic one does not."""
    x, s = _state()
    want = _reference(PY, [x])[0]
    assert s == pytest.approx(want, abs=1e-8)
    assert s + K_ELASTIC * x == pytest.approx(ops.getTime(), abs=1e-8)
    assert sign * x > PY[0][0]


@pytest.mark.parametrize("sign", [1, -1])
@pytest.mark.parametrize("held", [0, 1, 3])
def test_held_load_after_yield(sign, held):
    _spring()
    assert _steps(sign * 10.0, 13) == 0
    before = _state()
    assert sign * before[0] > PY[0][0]
    if held:
        assert _steps(0.0, held) == 0
        assert _state() == before
    assert _steps(sign * 2.0, 8) == 0
    _on_backbone(sign)
    ops.wipe()


@pytest.mark.parametrize("sign", [1, -1])
def test_failed_step_then_still_step(sign):
    _spring()
    assert _steps(sign * 10.0, 5) == 0
    before = _state()
    assert abs(before[0]) < PY[0][0]                    # never yielded
    assert _steps(sign * 95.0, 1, iters=1) != 0         # its trial is past yield, and it is abandoned
    assert _state() == before
    ops.setTime(sign * 50.0)
    assert _steps(0.0, 1) == 0
    assert _state() == pytest.approx(before, abs=1e-12)
    assert _steps(sign * 10.0, 9) == 0
    _on_backbone(sign)
    ops.wipe()
