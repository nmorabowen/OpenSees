"""WP-275 (issue #1180): the LadrunoUP transient guard.

Under -geom corot | hypo the p-row of getResistingForceIncInertia is INCREMENTAL,
[Q^T du_d + (S + aH~) dp] / dt, whose derivative carries 1/dt. Before WP-275 its
Newton block sat in getDamp, which the integrators scale by c2 = gamma/(beta dt)
(Newmark) or alpha*c2 (the alpha methods): off by gamma/beta whenever
gamma != beta. The guard moves (1/dt)[Q_eff^T, S + aH~] into getTangentStiff
(scaled by c1, exact) and zeroes getDamp's p-rows while the incremental path is
latched.

Pinned here, on tests/_testbed/up_transient_guard_newton.py's column (the WP-266
oedometer, q/E = 0.2, dt = 0.2):
  * every gamma != beta integrator now needs about as many Newton iterations
    as the matched Newmark(0.6, 0.6), on hypo and on corot with the consistent
    tangent (pre-WP on 6b971dae9: hypo 1045 / 1051 / 901 / 733 vs 368;
    corot_cons 774 / 784 / 668 / 539 vs 40, over 40 steps);
  * the default corot tangent no longer fails at step 2-3 under them;
  * every run that converged pre-WP lands on the same answer (the guard
    changes the tangent, not the residual): settlement and base p equal the
    pre-WP values to the Newton tolerance, under every integrator;
  * -geom linear never takes the guard: 1 iteration per step, as before.

Run:  py -3.12 -S Ladruno_scripts/ci_run_pytest.py -- tests/test_ladruno_up_transient_guard.py
"""
import importlib.util
import os
from pathlib import Path

import pytest

_DIST = str(Path(__file__).resolve().parents[1] / "dist" / "bin")
if not os.path.isfile(os.path.join(_DIST, "opensees.pyd")):
    pytest.skip(f"worktree engine not built: {_DIST}", allow_module_level=True)

from _engine import bind_worktree_engine  # noqa: E402
ops = bind_worktree_engine(_DIST)

pytestmark = [pytest.mark.zone_b]

_DECK = Path(__file__).resolve().parent / "_testbed" / "up_transient_guard_newton.py"


def _deck():
    spec = importlib.util.spec_from_file_location("up_transient_guard_newton", _DECK)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


DECK = _deck()
NSTEPS = 10

# pre-WP-275 converged answers (top settlement, base p) after 40 steps, engine
# 6b971dae9 (2026-11-29, tests/_testbed/up_transient_guard_newton.py), for every
# run that converged pre-WP. The guard changes the tangent, not the residual,
# so a converged run must land on the same answer to the Newton tolerance.
PRE_40 = {
    ("hypo", "battery"): (-3.839418e-01, 9.438246e+02),
    ("hypo", "matched"): (-3.839433e-01, 9.438625e+02),
    ("hypo", "avgacc"): (-3.822106e-01, 8.449802e+02),
    ("hypo", "hht"): (-3.843930e-01, 9.416355e+02),
    ("hypo", "genalpha"): (-3.848591e-01, 9.394007e+02),
    ("corot", "matched"): (-4.981026e-01, 5.100590e+02),
    ("corot_cons", "battery"): (-4.981031e-01, 5.100620e+02),
    ("corot_cons", "matched"): (-4.981026e-01, 5.100590e+02),
    ("corot_cons", "avgacc"): (-4.964707e-01, 4.799568e+02),
    ("corot_cons", "hht"): (-4.986998e-01, 5.069417e+02),
    ("corot_cons", "genalpha"): (-4.992978e-01, 5.037570e+02),
    ("linear", "battery"): (-4.991870e-01, 5.043088e+02),
    ("linear", "matched"): (-4.991692e-01, 5.044958e+02),
    ("linear", "avgacc"): (-4.978514e-01, 3.905193e+02),
    ("linear", "hht"): (-4.995745e-01, 5.022514e+02),
    ("linear", "genalpha"): (-4.999597e-01, 5.002584e+02),
}


@pytest.fixture(scope="module")
def matched():
    return {lane: DECK.run(ops, lane, "matched", nsteps=NSTEPS)
            for lane in ("hypo", "corot", "corot_cons", "linear")}


@pytest.mark.parametrize("integ", ["battery", "avgacc", "hht", "genalpha"])
@pytest.mark.parametrize("lane", ["hypo", "corot_cons"])
def test_gamma_ne_beta_needs_no_more_iterations_than_matched(lane, integ, matched):
    its, settle, pbase, failed = DECK.run(ops, lane, integ, nsteps=NSTEPS)
    its_m = matched[lane][0]
    assert failed == 0, (lane, integ, its)
    assert len(its) == NSTEPS
    # pre-WP the gap was x2.1-2.9 (hypo) and x13-20 (corot_cons) on this deck
    assert sum(its) <= 1.25 * sum(its_m) + NSTEPS, (lane, integ, its, its_m)


@pytest.mark.parametrize("integ", ["battery", "avgacc", "hht", "genalpha"])
def test_default_corot_no_longer_fails(integ):
    """Pre-WP the default (v2.0) corot tangent failed at step 2-3 under every
    gamma != beta integrator: the c2 mismatch forced ~20 iterations per step,
    long enough for the dropped rotational lever (#1186) to blow up."""
    its, settle, pbase, failed = DECK.run(ops, "corot", integ, nsteps=NSTEPS)
    assert failed == 0, (integ, its)
    assert max(its) <= 5, (integ, its)


@pytest.mark.parametrize("lane,integ", sorted(PRE_40), ids=lambda v: str(v))
def test_converged_answer_unchanged(lane, integ):
    its, settle, pbase, failed = DECK.run(ops, lane, integ, nsteps=40)
    assert failed == 0, (lane, integ, its)
    s0, p0 = PRE_40[(lane, integ)]
    # the printed pre-WP values carry 7 significant digits, and the pre-WP
    # gamma != beta corot runs stopped a LINEARLY converging Newton at
    # NormUnbalance 1e-8, which leaves ~1.5e-6 relative in base p (measured:
    # 510.0620 / 479.9568 / 506.9417 pre vs 510.0612 / 479.9561 / 506.9410 on
    # the WP-275 build, which converges in 1 iteration); hypo agrees to 7 digits
    assert abs(settle - s0) <= 5e-6 * abs(s0), (lane, integ, settle, s0)
    assert abs(pbase - p0) <= 5e-6 * abs(p0), (lane, integ, pbase, p0)


@pytest.mark.parametrize("integ", ["battery", "matched", "avgacc", "hht", "genalpha"])
def test_linear_lane_untouched(integ):
    its, settle, pbase, failed = DECK.run(ops, "linear", integ, nsteps=NSTEPS)
    assert failed == 0 and its == [1] * NSTEPS, (integ, its)


def _transient_then_static(lane, static_algo):
    """3 transient Newton steps (battery Newmark), then ONE static LoadControl
    step of d(lambda) = 0.1 with `static_algo`; returns every nodal value."""
    extra = DECK.LANES[lane]
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 4)
    tags, conns = DECK._column(ops, 4, 2.0)
    ops.nDMaterial("ElasticIsotropic", 1, DECK.E, DECK.NU, DECK.RHO_SAT)
    for e, conn in enumerate(conns, start=1):
        ops.element("LadrunoUP", e, *conn, 1, "-Kf", DECK.KF, "-poro", DECK.PORO, "-rhoF", 1.0,
                    "-perm", DECK.PERM, DECK.PERM, DECK.PERM, *extra)
    for (k, xy), t in tags.items():
        ops.fix(t, 1, 1, 1 if k == 0 else 0, 1 if k == 4 else 0)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for xy in ((0, 0), (1, 0), (1, 1), (0, 1)):
        ops.load(tags[(4, xy)], 0.0, 0.0, -0.05 * DECK.E / 4.0, 0.0)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1.0e-10, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.6, 0.3025)
    ops.analysis("Transient")
    for _ in range(3):
        assert ops.analyze(1, 0.2) == 0
    # switch to statics WITHOUT a residual call in between: the element's latch
    # still holds the last transient step
    if static_algo == "Linear":
        ops.algorithm("Linear")
    else:
        ops.test("FixedNumIter", 1, 0)
        ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    out = []
    for t in sorted(tags.values()):
        out.extend(ops.nodeDisp(t))
    ops.wipe()
    return out


@pytest.mark.parametrize("lane", ["hypo", "corot", "corot_cons"])
def test_linear_algorithm_after_transient_sees_no_stale_guard(lane):
    """The Linear algorithm forms the tangent BEFORE the unbalance
    (Linear.cpp), so the first tangent of a static Linear step right after a
    transient one would read the transient step's latch. The guard also
    requires the latch to come from THIS step (Domain::getCurrentTime()), so
    that tangent is the plain [K, -Q; 0, H]: one Linear solve then equals one
    Newton iteration (which forms the unbalance, clearing the latch, first)
    from the same state, bit for bit."""
    lin = _transient_then_static(lane, "Linear")
    newt = _transient_then_static(lane, "Newton1")
    assert lin == newt, max(abs(a - b) for a, b in zip(lin, newt))
