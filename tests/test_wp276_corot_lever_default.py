"""WP-276: the corot default tangent adds the rotational lever Γᵀ W Γ (closes #1186).

Binary-level; the orchestrator runs it on the WP-276 build. The decks are those
of tests/_testbed/corot_consistent_newton.py (imported, not copied):

  * the #1186 forced-iteration probe (LadrunoUP -geom corot oedometric column,
    q/E = 0.2, Newmark(0.6, 0.6), step 2 at NormUnbalance 1e-30 for 100
    iterations): ``-corotTangent legacy`` (the pre-WP-276 default) GROWS — the
    break-the-gate; the default does NOT (it stays at round-off, as
    ``consistent`` did on d63dab7b1: 3.5e-12 ... 1.5e-11);
  * the #1186 battery column, Newmark(0.6, 0.3025), 40 steps: legacy fails at
    step 2 (the issue); the default runs every step (linearly, at the #1180
    c2-mismatch rate; that mismatch is WP-275's, not this WP's);
  * CONVERGED ANSWERS: on every deck the legacy tangent converged before, the
    default reaches the same answers (the residual is unchanged; only the
    iteration path may change): the matched UP column, the Brick J2 column and
    the Tet10 column, compared step by step on the common converged prefix.
"""
from types import SimpleNamespace

import pytest

from _testbed import ops
from _testbed import corot_consistent_newton as deck

pytestmark = [pytest.mark.zone_a]

_LEG = deck.TANGENTS["legacy"]
_DEF = deck.TANGENTS["default"]


def _args(**kw):
    a = SimpleNamespace(nsteps=40, tip=4.0, sigy=3.0, hiso=10.0, tol=1.0e-8, maxit=100,
                        qfrac=0.2, probe_iters=100)
    for k, v in kw.items():
        setattr(a, k, v)
    return a


def _growth(norms):
    """Growth from the smallest residual to the largest one after it."""
    imin = min(range(len(norms)), key=lambda i: norms[i])
    imax = max(range(imin, len(norms)), key=lambda i: norms[i])
    return norms[imin], norms[imax], imin, imax


def test_issue1186_probe_default_does_not_grow():
    a = _args()
    leg = deck._probe(ops, _LEG, a)
    dflt = deck._probe(ops, _DEF, a)
    assert leg is not None and dflt is not None, "step 1 of the #1186 probe failed"
    lo, hi, i0, i1 = _growth(leg)
    print("legacy  %.2e -> %.2e (iterations %d -> %d)" % (lo, hi, i0 + 1, i1 + 1))
    # break-the-gate: legacy expands (x1.506 per iteration on d63dab7b1, to ~6e2)
    assert hi > 1.0e3 * lo and hi > 1.0e-3, ("legacy should reproduce #1186", leg)
    lo, hi, i0, i1 = _growth(dflt)
    print("default %.2e -> %.2e over %d iterations" % (min(dflt), max(dflt[i0:]), len(dflt)))
    # the default stays at round-off after it reaches it
    assert hi <= 1.0e2 * lo, ("the default still grows on #1186", dflt)
    assert max(dflt[i0:]) <= 1.0e-8, dflt


def test_issue1186_battery_column_runs_with_the_default():
    a = _args()
    its_l, _, failed_l, _, _ = deck._up_run(ops, _LEG, 0.6, 0.3025, a)
    its_d, _, failed_d, _, _ = deck._up_run(ops, _DEF, 0.6, 0.3025, a)
    print("battery legacy  iters", its_l, "failed at", failed_l)
    print("battery default iters", its_d, "failed at", failed_d)
    assert failed_l != 0, "legacy should fail the battery column (#1186)"
    assert failed_d == 0 and len(its_d) == 40, ("the default must run all 40 steps", its_d)


def _same_answers(r_leg, r_def, rel=1.0e-6, min_common=5):
    its_l, t_l, f_l, _, _ = r_leg
    its_d, t_d, f_d, _, _ = r_def
    n = min(len(t_l), len(t_d))
    assert n // 2 >= min_common, ("too few common converged steps", its_l, its_d)
    for i in range(n):
        sc = max(abs(t_l[i]), abs(t_d[i]), 1e-12)
        assert abs(t_l[i] - t_d[i]) <= rel * sc, (i // 2 + 1, t_l[i], t_d[i])
    return its_l, its_d, f_l, f_d


def test_matched_up_column_same_answers():
    a = _args()
    r_l = deck._up_run(ops, _LEG, 0.6, 0.6, a)
    r_d = deck._up_run(ops, _DEF, 0.6, 0.6, a)
    its_l, its_d, f_l, f_d = _same_answers(r_l, r_d)
    print("matched legacy", its_l, "| default", its_d)
    assert f_l == 0 and f_d == 0, (its_l, its_d)


@pytest.mark.parametrize("builder,kind", [(deck._brick_column, "plastic"),
                                          (deck._tet10_column, "elastic")])
def test_solid_columns_same_answers(builder, kind):
    a = _args()
    r_l = deck._solid_run(ops, builder, kind, _LEG, a)
    r_d = deck._solid_run(ops, builder, kind, _DEF, a)
    its_l, its_d, f_l, f_d = _same_answers(r_l, r_d)
    print("%s/%s legacy %d iterations (failed %d) | default %d (failed %d)"
          % (builder.__name__, kind, sum(abs(i) for i in its_l), f_l, sum(abs(i) for i in its_d), f_d))
    # every step legacy converged, the default converges too
    if f_l == 0:
        assert f_d == 0, (its_l, its_d)
