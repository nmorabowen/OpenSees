"""WP-1352: Bilin's positive cap-behind-yield branch keeps the envelope slope on the elastic line.

`Bilin::setTrialStrain`, `deltaD >= 0` block, branch `cpPos <= dyPos` (#1352).
In its two `min(f1, f2)` cases the stress can take the elastic line `f1`, but
`ek` stays at the envelope slope (`Ke*alphaPos` or `capSlope*Ke`). Its mirror
(`deltaD < 0`, `cpNeg >= dyNeg`) and the other positive branch (`cpPos > dyPos`)
reset `ek = ekunload` when `fabs(f-f1) < 1e-10`. Two consequences follow, both
on the positive side only, so a symmetric law driven by h and by -h diverges:

* the reported tangent is the envelope slope while the stress follows the
  elastic line; in the residual state that is 1e-4*Ke;
* in the `d > xDevPos` case `envHitsZero` runs because `ek != ekunload`. When
  the elastic reload crosses zero force there, it sets the moment to zero and
  the member loses all strength for good.

The branch is entered when cap deterioration outruns strength deterioration
(`LamdaC < LamdaS`, or `LamdaS = 0`), and whenever a law's strength reaches its
residual, where Bilin sets `fCapRefPos = fyPos` and so puts `cpPos` below `dyPos`.

The three tests below fail on ladruno a958a2bde and pass with the two resets
(`// Ladruno WP-1352` in Bilin.cpp):

1. the 49-step reproducer of the #1352 comment: the elastic reload at step 48
   killed the positive side (M(h) = 0 from there on, the mirror +0.0455 and
   then 0.823);
2. an equal-lambda law (`LamdaS = LamdaC`, `LamdaK = 0`) in its positive residual
   state: an elastic reload reported 1e-4*Ke instead of Ke;
3. a mirror sweep over symmetric laws with `LamdaK = 0`, under coarse cyclic
   and random-walk histories.

Two exclusions keep these tests on #1352 alone:

* `LamdaK = 0` everywhere: with `LamdaK != 0` Bilin drifts from its mirror for
  a different reason, the two unloading-stiffness triggers (#1362).
* tangents are not compared on a step whose moment changes sign: there the
  deterioration block overwrites the reported tangent (#1349, fixed by #1351).

The sweep's histories do not trigger the two mirror asymmetries this fix leaves
(#1363: a step landing exactly on zero strain, and a step leaving a flat 1e-7
state), which diverge identically before and after it.

`setStrain` commits, so each step below is one state determination from the
committed state, as in an element whose Newton converged in one iteration.
"""
import random

import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

_K0, _MY = 200.0, 1.0          # theta_y = 0.005


def _law(lam_s, lam_c, asx=0.01, tp=0.02, tpc=0.08, res=0.3, tu=0.3):
    """A symmetric Bilin law, LamdaA = LamdaK = 0, all c = 1, D = 1."""
    return [_K0, asx, asx, _MY, -_MY, lam_s, lam_c, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0,
            tp, tp, tpc, tpc, res, res, tu, tu, 1.0, 1.0]


def _ramp(x0, x1, step=0.002):
    n = max(1, round(abs(x1 - x0) / step))
    return [x0 + (x1 - x0) * k / n for k in range(1, n + 1)]


def _path(waypoints, step=0.002):
    h, x = [], 0.0
    for w in waypoints:
        h += _ramp(x, w, step)
        x = w
    return h


def _run(params, hist, extra=()):
    """(stress, tangent) after each committed strain of `hist`."""
    ops.wipe()
    ops.uniaxialMaterial("Bilin", 1, *params, *extra)
    ops.testUniaxialMaterial(1)
    out = []
    for e in hist:
        ops.setStrain(e)
        out.append((ops.getStress(), ops.getTangent()))
    ops.wipe()
    return out


def _mirror_mismatches(params, hist, extra=()):
    """Steps where the run under -h is not the negative of the run under h.

    The moment must satisfy M(-h) = -M(h) to 1e-7 My on every step. Bilin is
    not exactly symmetric below that: `snCalc` nudges `sn` by 1e-9 on one side,
    which moves the hardening branch by a few 1e-9 My.

    The tangent must be equal on every step on which neither run's moment
    changes sign (see the module docstring). Either run counts, because a
    dead member returns +1e-10 on both sides, so only one of the two sees a
    sign change. Tangents of a dead or flat state (+-1e-7) count as equal.
    """
    a = _run(params, hist, extra)
    b = _run(params, [-e for e in hist], extra)
    bad, pa, pb = [], 0.0, 0.0
    for k, ((ma, ta), (mb, tb)) in enumerate(zip(a, b)):
        crossing = ma * pa < 0.0 or mb * pb < 0.0
        if abs(ma + mb) > 1e-7 * _MY:
            bad.append((k, hist[k], "moment", ma, -mb))
        elif not crossing and abs(ta - tb) > 1e-9 * (abs(ta) + abs(tb)) + 1e-6 * _K0:
            bad.append((k, hist[k], "tangent", ta, tb))
        pa, pb = ma, mb
    return bad


# ---------------------------------------------------------------------------
# 1. The kill: cap deterioration only, a 0.002 reload through zero force
# ---------------------------------------------------------------------------
_KILL_LAW = [200.0, 0.01, 0.01, 1.0, -1.0, 0.0, 0.15, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0,
             0.02, 0.02, 0.08, 0.08, 0.3, 0.3, 0.3, 0.3, 1.0, 1.0]
_KILL_HIST = _path([0.02, -0.02, 0.01, 0.004, 0.012])


def test_coarse_reload_through_zero_does_not_kill_the_member():
    a = _run(_KILL_LAW, _KILL_HIST)
    assert len(_KILL_HIST) == 52
    # step 48 reloads by 0.002 from -0.3545 along the elastic line to +0.0455;
    # envHitsZero used to set it to zero and keep the member dead
    assert _KILL_HIST[47] == pytest.approx(0.004) and _KILL_HIST[48] == pytest.approx(0.006)
    assert a[47][0] == pytest.approx(-0.3545, abs=1e-4)
    assert a[48][0] == pytest.approx(a[47][0] + _K0 * 0.002, abs=1e-9)
    assert a[48][0] == pytest.approx(0.0455, abs=1e-4)
    # the member keeps its strength and reloads onto its envelope
    assert a[-1][0] == pytest.approx(0.823, abs=1e-3)
    assert _mirror_mismatches(_KILL_LAW, _KILL_HIST) == []


# ---------------------------------------------------------------------------
# 2. The residual state: an equal-lambda law reports 1e-4*Ke on an elastic reload
# ---------------------------------------------------------------------------
# LamdaS = LamdaC = 0.15 (30 theta_y), LamdaK = 0, so the unloading slope stays Ke.
_RES_LAW = _law(0.15, 0.15, asx=0.03)
# A coarse random walk (seed 16 of the #1352 survey, rounded to 1e-4 and reduced
# to the steps the defect needs). The positive strength reaches its residual
# plateau (+0.279, slope 1e-4*Ke) while the strain is still negative; the last
# step leaves the negative cap at -0.0523 and reloads by +0.0022 on the elastic line.
_RES_HIST = [-0.0052, -0.0119, -0.0016, -0.0081, -0.0129, -0.0164, -0.0065, -0.0036,
             -0.0099, -0.0139, -0.0271, -0.0163, -0.0082, -0.0129, -0.0174, -0.0085,
             -0.0052, -0.0113, -0.0169, -0.0111, -0.0073, -0.0117, -0.0143, -0.0198,
             -0.0434, -0.0385, -0.0378, -0.033, -0.0218, -0.0264, -0.045, -0.0678,
             -0.0496, -0.052, -0.0567, -0.0478, -0.0519, -0.0523, -0.0501]


def test_residual_state_elastic_reload_reports_the_unloading_slope():
    a = _run(_RES_LAW, _RES_HIST)
    # driven to the positive residual: the plateau's slope is 1e-4*Ke
    plateau = [k for k, (m, t) in enumerate(a[:-1]) if m > 0.0 and t == pytest.approx(1.0e-4 * _K0)]
    assert plateau, "the history no longer reaches the positive residual plateau"
    # the last step is a positive elastic reload from the negative cap
    (m0, _), (m1, t1) = a[-2], a[-1]
    de = _RES_HIST[-1] - _RES_HIST[-2]
    assert de > 0.0 and m0 < m1 < 0.0
    assert m1 == pytest.approx(m0 + _K0 * de, abs=1e-9)
    assert t1 == pytest.approx(_K0, rel=1e-12), f"elastic reload reports {t1}, not Ke = {_K0}"
    # and every step whose moment lies on the elastic line from the last one,
    # without changing sign, reports Ke
    m_prev, e_prev = 0.0, 0.0
    for k, (e, (m, t)) in enumerate(zip(_RES_HIST, a)):
        if m * m_prev > 0.0 and abs(m - (m_prev + _K0 * (e - e_prev))) <= 1e-9:
            assert t == pytest.approx(_K0, rel=1e-12), f"step {k}: on the elastic line, tangent {t}"
        m_prev, e_prev = m, e
    assert _mirror_mismatches(_RES_LAW, _RES_HIST) == []


# ---------------------------------------------------------------------------
# 3. Mirror sweep: symmetric laws with LamdaK = 0 under coarse histories
# ---------------------------------------------------------------------------
def _sweep_laws():
    laws = []
    for gamma in (30.0, 120.0):                 # Lamda / theta_y
        lam = gamma * _MY / _K0
        for lam_s, lam_c, name in ((0.0, lam, "C-only"), (2.0 * lam, lam, "S=2C"),
                                   (lam, lam, "S=C")):
            for asx in (0.01, 0.03):
                laws.append((f"{name}-g{gamma:g}-as{asx:g}", _law(lam_s, lam_c, asx=asx)))
    return laws


def _sweep_histories():
    hs = [("issue-1352", _KILL_HIST),
          ("cyclic", _path([s * a for a in (0.005, 0.01, 0.02, 0.03, 0.04, 0.06) for s in (1, -1)]))]
    for seed in range(30):
        rnd = random.Random(seed)
        big = (0.002, 0.005, 0.01)[seed % 3]
        h, x = [], 0.0
        for _ in range(300):
            x = max(-0.08, min(0.08, x + rnd.uniform(-big, big)))
            h.append(x)
        hs.append((f"walk{seed}", h))
    return hs


@pytest.mark.parametrize("extra", [(), (10.0,)], ids=["nFactor0", "nFactor10"])
@pytest.mark.parametrize("name,params", _sweep_laws(), ids=[n for n, _ in _sweep_laws()])
def test_symmetric_law_mirrors_under_coarse_histories(name, params, extra):
    failures = {}
    for hname, hist in _sweep_histories():
        bad = _mirror_mismatches(params, hist, extra)
        if bad:
            failures[hname] = bad[:3]
    assert not failures, f"{name}: h and -h diverge: {failures}"
