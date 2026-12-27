"""WP-1419: Bilin returned NaN stress and tangent with a success code (#1419).

`Bilin::setTrialStrain` had three ways to make a NaN from a finite history:

1. `pow` of a negative energy ratio to a non-integer exponent, in `betak` (both
   reversals, `Ck`), `betas` (`Cs`) and `betad` (`Cd`). The capacity left is
   positive there; the energy of the half cycle is slightly negative, by
   round-off or because it gives back elastic energy stored before `Enrgc` was
   last reset. No energy was spent, so beta is 0.
2. A residual ratio of 1 on one side: the capping slope's reduction
   `(K My - fy)/(K My - My)` is over zero. There is no strength to lose, so the
   residual branch applies.
3. Zero hardening met at zero force: `resSn^2/(2 Ke alpha)` is 0/0. A triangle
   with no height has area 0.

Any other non-finite trial now returns -1 instead of 0. The material tester
(`setStrain`) ignores that code, so tests 2 to 4 go through a zeroLength, where a
refused trial fails the step.

Before the fix (5444bed77) tests 1 to 4 fail, but for the positive side of test 2:
there `envelPosCap2` compares with a NaN and takes its residual branch, so only
the history was NaN. It is a gate on the fix: with the refusal in and that branch
not repaired, it fails. The last test is the control: with every exponent 1 the
walks were always finite, and their values must not move.
"""
import math
import random

import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

# K0 as+ as- My+ My- LS LD LA LK Cs Cd Ca Ck thp+ thp- thpc+ thpc- Res+ Res- thu+ thu- D+ D- nFactor
_LAW = dict(K0=18125000.0, as_p=0.004, as_n=0.003, my_p=14000.0, my_n=-11200.0,
            ls=1.2, ld=0.9, la=1.5, lk=0.7, cs=1.0, cd=1.0, ca=1.2, ck=1.0,
            thp_p=0.025, thp_n=0.035, thpc_p=0.1, thpc_n=0.08, res_p=0.4, res_n=0.3,
            thu_p=0.15, thu_n=0.12, d_p=1.0, d_n=0.8, nfactor=0.0)


def _law(**kw):
    return list({**_LAW, **kw}.values())


def _walk(seed, amp, n=300):
    rng, e, h = random.Random(seed), 0.0, []
    for _ in range(n):
        e += rng.uniform(-1.0, 1.0) * amp
        h.append(e)
    return h


def _first_nan(law, hist):
    """The first step (1-based) whose stress or tangent is not finite, or 0."""
    ops.wipe()
    ops.uniaxialMaterial("Bilin", 1, *law)
    ops.testUniaxialMaterial(1)
    for k, e in enumerate(hist, 1):
        ops.setStrain(e)
        if not (math.isfinite(ops.getStress()) and math.isfinite(ops.getTangent())):
            return k
    return 0


def _nan_walks(law, amp, seeds):
    hits = {s: _first_nan(law, _walk(s, amp)) for s in range(seeds)}
    ops.wipe()
    return {s: k for s, k in hits.items() if k}


def _spring(law):
    """A zeroLength of the law between a fixed node and a free one, and a Linear algorithm: with no
    convergence test, only the code the element's update returns can fail a step."""
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 0.0)
    ops.fix(1, 1)
    ops.uniaxialMaterial("Bilin", 1, *law)
    ops.element("zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1)


def _static(constraints):
    ops.constraints(*constraints)
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Linear")
    ops.analysis("Static")


def _bad_element_walks(law, amp, seeds):
    """The walks imposed on the spring's free node: {seed: first step refused or not finite}."""
    bad = {}
    for seed in range(seeds):
        hist = _walk(seed, amp)
        _spring(law)
        ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, *hist)
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 1, 1.0)
        _static(("Penalty", 1.0e12, 1.0e12))
        for k in range(1, len(hist) + 1):
            if ops.analyze(1) != 0 or not math.isfinite(ops.basicForce(1)[0]):
                bad[seed] = k
                break
    ops.wipe()
    return bad


# ---------------------------------------------------------------------------
# 1. A negative energy ratio to a non-integer exponent, one mode at a time
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("mode", [dict(ck=1.7), dict(cd=1.4), dict(cs=1.3), dict(ck=1.7, cd=1.4, cs=1.3)],
                         ids=["Ck", "Cd", "Cs", "all"])
def test_small_random_cycles_stay_finite(mode):
    bad = _nan_walks(_law(**mode), 6e-4, 40)
    assert not bad, f"{len(bad)} of 40 walks reach NaN (seed: step) {bad}"


# ---------------------------------------------------------------------------
# 2. Residual ratio 1 on one side; 3. zero hardening
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("side", ["res_p", "res_n"])
def test_residual_ratio_of_one_stays_finite(side):
    bad = _bad_element_walks(_law(**{side: 1.0}), 3e-3, 60)
    assert not bad, f"{len(bad)} of 60 walks fail (seed: step) {bad}"


@pytest.mark.parametrize("c", [1.0, 1.3])
def test_zero_hardening_stays_finite(c):
    # a hinge with little capacity: its strength is spent within the walk
    law = _law(as_p=0.0, as_n=0.0, res_p=0.0, res_n=0.0, ls=0.02, ld=0.02, lk=0.02, cs=c, cd=c, ck=c)
    bad = _bad_element_walks(law, 1.5e-3, 60)
    assert not bad, f"{len(bad)} of 60 walks fail (seed: step) {bad}"


# ---------------------------------------------------------------------------
# 4. A trial that cannot be finite fails the element's update
# ---------------------------------------------------------------------------
def test_non_finite_trial_is_refused():
    def step(load):
        _spring(_law())
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, load)
        _static(("Plain",))
        rc = ops.analyze(1)
        ops.wipe()
        return rc

    assert step(1000.0) == 0
    assert step(float("nan")) != 0


# ---------------------------------------------------------------------------
# Control: exponents of 1 never made a NaN, and their values do not move
# ---------------------------------------------------------------------------
# Stress and tangent at the end. (12505.587933975032, 69075.08936011067) on 5444bed77, before the fix, and until WP-317.
# Step 15 turns back on the step after the force changed sign. By hand the elastic line, 17992820 from (-0.00735558, 6023.30),
# meets the hardening line at -0.00833614; the law kept the point of an older reversal, -0.00402713. The force of the
# step is the same, but the energy of the stiffness deterioration reads that point.
_CONTROL = (12505.596072230965, 69075.13449554761)


def test_unit_exponents_are_unchanged():
    assert _nan_walks(_law(), 6e-4, 40) == {}
    ops.uniaxialMaterial("Bilin", 1, *_law())
    ops.testUniaxialMaterial(1)
    for e in _walk(7, 1.5e-3):
        ops.setStrain(e)
    got = (ops.getStress(), ops.getTangent())
    ops.wipe()
    assert got == pytest.approx(_CONTROL, rel=1e-12)


