# ------------------------------------------------------------------------------
# Ladruno OpenSees fork — file added by the Ladruno project
# Author:    Nicolas Mora Bowen — APE Ingenieria (ladruno.com)
# Provenance: Original fork-authored source; not present in upstream OpenSees.
# License:   See root LICENSE.md (upstream academic/non-commercial terms apply
#            to upstream-derived portions; fork additions are (c) the author).
# ------------------------------------------------------------------------------
"""WP-317: the LadrunoHS recipes printed in the 210 plan do what the text says.

The 2026-12-23 review of LadrunoHS ran the documented recipes literally and found that three of
them failed or gave a wrong state with rc 0. The texts are corrected in WP-317; these tests run
the corrected recipes (in Python) and pin the two traps that the texts now warn about.

  1. "Strength reduction": the transient march of the plan (mass, light damping, hold F until the
     model rests or a node has moved 10 % of the height) brackets the published factor of a slope
     (Griffiths & Lane 1999, example 1: 1.38 to 1.40) between 1.35 and 1.40, also when the soil is
     ten times softer (a limit of 1 % of the height read that one step low), and a drained triaxial
     point with closed form 1.739 between 1.70 and 1.75, also on `stdBrick`, which drops a refused
     stress. In a static
     step past failure `stdBrick` returns -4 and no later F recovers. That pin flips if stdBrick
     starts to forward the refusal.
  2. Why it is a force test (quirk `WP-317-displacement-test-accepts-a-parameter-update-step`):
     under `constraints Plain` a jump to Msf 5 returns 0 with `NormDispIncr` and nothing moves;
     the next analyze fails. `NormUnbalance` refuses the first step. This pins a PRESENT
     behaviour: if the Msf update re-evaluates the stress one day, the first half flips.
  3. "Activation, removal and staged construction": two excavation lifts of a column whose weight
     is a body force, with one gravity pattern per lift. The ramp is minus `forces` alone and its
     pattern is removed after each lift. A ramp left in place, or one gravity pattern shared by all
     lifts, segfaults the next analyze (quirk `WP-317-load-pattern-on-a-removed-node-segfaults`;
     not reproduced here on purpose).
  4. `loadConst` before `updateMaterialStage`: a gravity ramp that is still live adds one more
     increment in the step that is meant to be a nil step.
  5. `loadConst` after every fill ramp: without it the second lift raises the first one again.
  6. `loadConst` after the nil step: the step moves the clock, so the next Linear ramp starts high.
  7. `eleLoad -selfWeight` has one factor per axis: `0 1` on a brick with gravity along z removes
     all its weight with rc 0.
  8. LadrunoUP `-stab auto` is too weak on a loading LadrunoHS (the element takes the unloading
     stiffness): the undrained pore pressure of a column checkerboards. A value from the loading
     stiffness Eoed removes that. If `auto` ever learns the loading stiffness, the first half flips.

Criteria were fixed before the first run. Units kN, m, kPa.
"""
import math

import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

_GAM = 18.0
_BRICK = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]


@pytest.fixture(autouse=True)
def _wipe():
    ops.wipe()
    yield
    ops.wipe()


def _static(test, tol, dl, handler="Plain", system="FullGeneral"):
    ops.constraints(handler)
    ops.numberer("Plain")
    ops.system(system)
    ops.test(test, tol, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", dl)
    ops.analysis("Static", "-noWarnings")


# ---------------------------------------------------------------------------------------------
#  1, 2. Msf
# ---------------------------------------------------------------------------------------------
_S3, _Q, _C, _PHI = 100.0, 100.0, 5.0, 30.0


def _triaxial_under_load(tag, test, tol, element=("LadrunoBrick", "-formulation", "bbar"), rho=0.0):
    """One brick at sigma3 = 100 kPa, loaded drained to q = 100 kPa, then the load held."""
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, x in enumerate(_BRICK, 1):
        ops.node(i, *map(float, x))
        ops.fix(i, int(x[0] == 0), int(x[1] == 0), int(x[2] == 0))
    ops.nDMaterial("LadrunoHS", tag, 30000.0, 30000.0, 90000.0, 0.5, _C, _PHI, 0.0, "-sig0", _S3,
                   "-rho", rho)
    ops.element(element[0], 1, *range(1, 9), tag, *element[1:])
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for i, x in enumerate(_BRICK, 1):
        ops.load(i, *[-_S3 / 4.0 * v for v in x])
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    for i in (5, 6, 7, 8):
        ops.load(i, 0.0, 0.0, -_Q / 4.0)
    _static(test, tol, 0.05)
    assert ops.analyze(20) == 0
    ops.loadConst("-time", 0.0)


def _closed_form_factor():
    """F at which q_f(phi_F, c/F) = q, tan(phi_F) = tan(phi)/F, by bisection."""
    def qf(f):
        t = math.tan(math.radians(_PHI)) / f
        s = math.sin(math.atan(t))
        return 2.0 * s / (1.0 - s) * (_S3 + _C / f / t)
    lo, hi = 1.0, 5.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if qf(mid) > _Q else (lo, mid)
    return lo


def _march(e_max, weight, height, f, df=0.05):
    """The block of the plan, "Strength reduction", in Python: (last F that stands, F, state).
    `e_max` is the largest element tag. The first F is marched with a limit of the height, because
    it also releases the elastic stage-0 stress."""
    ndm = len(ops.nodeCoord(1))

    def snap(what):
        return [x for n in ops.getNodeTags() for x in what(n)[:ndm]]

    def march(limit):
        u0, t, dt = snap(ops.nodeDisp), 0.0, 0.02
        while True:
            if ops.analyze(1, dt) != 0:
                dt /= 2.0
                if dt < 1e-3:
                    return "no answer (Newton)"
                continue
            t, dt = t + dt, min(0.02, 1.5 * dt)
            if max(abs(a - b) for a, b in zip(snap(ops.nodeDisp), u0)) > limit:
                return "collapses"
            if t > 0.1 and max(abs(v) for v in snap(ops.nodeVel)) < 1e-3:
                return "stands"
            if t > 30.0:
                return "keeps moving"

    ops.wipeAnalysis()
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("BandGeneral")            # UmfPack in the plan; here a serial solver is faster
    ops.algorithm("Newton")
    ops.test("NormUnbalance", 1e-4 * weight, 30, 0)
    ops.rayleigh(0.5, 0.0, 0.0, 0.0)
    ops.integrator("Newmark", 0.6, 0.3025)
    ops.analysis("Transient", "-noWarnings")
    ok = None
    ops.setParameter("-val", f, "-eleRange", 1, e_max, "Msf")
    state = march(height)
    while state == "stands" and f < 5.0:
        ok, f = f, f + df
        ops.setParameter("-val", f, "-eleRange", 1, e_max, "Msf")
        state = march(0.10 * height)
    return ok, f, state


@pytest.mark.parametrize("e50", [30000.0, 3000.0])
def test_msf_march_brackets_the_factor_of_a_slope(e50):
    """Slope 2:1, H 10 m, phi 20, c/(gamma H) 0.05, psi 0, LadrunoQuad bbar 16 x 8. The factor
    does not depend on the stiffness."""
    nx, ny, h, gam = 16, 8, 10.0, 20.0
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for j in range(ny + 1):
        for i in range(nx + 1):
            y = h * j / ny
            n = j * (nx + 1) + i + 1
            ops.node(n, (12.0 + 2.0 * (h - y)) * i / nx, y)
            if j == 0:
                ops.fix(n, 1, 1)
            elif i == 0:
                ops.fix(n, 1, 0)
    ops.nDMaterial("LadrunoHS", 3174, e50, e50, 3.0 * e50, 0.5, 10.0, 20.0, 0.0,
                   "-stage", 0, "-rho", gam / 10.0)
    e = 0
    for j in range(ny):
        for i in range(nx):
            a = j * (nx + 1) + i + 1
            e += 1
            ops.element("LadrunoQuad", e, a, a + 1, a + nx + 2, a + nx + 1, 3174, "-type",
                        "PlaneStrain", "-formulation", "bbar", "-body", 0.0, -gam)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-range", 1, e, "-type", "-selfWeight", 0.0, 1.0)
    _static("NormUnbalance", 1e-3, 0.1, system="BandGeneral")
    assert ops.analyze(10) == 0
    ops.loadConst("-time", 0.0)
    ops.updateMaterialStage("-material", 3174, "-stage", 1)
    ok, f, state = _march(e, gam * h * 22.0, h, 1.2)
    assert state == "collapses" and abs(ok - 1.35) < 1e-6 and abs(f - 1.40) < 1e-6, (ok, f, state)


@pytest.mark.parametrize("element", [("LadrunoBrick", "-formulation", "bbar"), ("stdBrick",)],
                         ids=lambda e: e[0])
def test_msf_march_brackets_the_closed_form_factor(element):
    """Triaxial point; the march does not need the element to pass on a refused stress."""
    _triaxial_under_load(3171, "NormUnbalance", 1e-3, element, rho=2.0)
    ok, f, state = _march(1, _Q, 1.0, 1.5)
    assert state == "collapses" and ok < _closed_form_factor() < f, (ok, f, state)


def test_stdbrick_loses_the_state_past_failure():
    """Behaviour pin: past failure stdBrick returns -4, and a feasible F fails afterwards."""
    _triaxial_under_load(3177, "NormUnbalance", 1e-3, ("stdBrick",))
    rcs = []
    for f in (1.2, 1.4, 1.6, 1.7, 1.8, 1.71):
        ops.setParameter("-val", f, "-ele", 1, "Msf")
        rcs.append(ops.analyze(1))
    assert rcs[:4] == [0] * 4, rcs
    assert rcs[4] == -4 and rcs[5] != 0, (
        "stdBrick now recovers: update quirk WP-282-hs-strength-reduction-msf, trap 5", rcs)


def test_displacement_test_accepts_a_false_msf_step():
    """Quirk pin, constraints Plain, one jump to Msf 5 (closed form 1.74)."""
    _triaxial_under_load(3172, "NormDispIncr", 1e-6)
    u0 = ops.nodeDisp(7, 3)
    ops.setParameter("-val", 5.0, "-ele", 1, "Msf")
    first = ops.analyze(1)
    moved = abs(ops.nodeDisp(7, 3) - u0)
    second = ops.analyze(1)
    assert first == 0 and moved < 1e-9, (
        "the Msf update is no longer accepted without equilibrium: update quirk "
        "WP-317-displacement-test-accepts-a-parameter-update-step and the 210 plan", first, moved)
    assert second != 0, second

    ops.wipe()
    _triaxial_under_load(3173, "NormUnbalance", 1e-3)
    ops.setParameter("-val", 5.0, "-ele", 1, "Msf")
    assert ops.analyze(1) != 0


# ---------------------------------------------------------------------------------------------
#  3, 4. staged column, self-weight as a body force
# ---------------------------------------------------------------------------------------------
def _column(tag, n, hold, reset=True):
    """n quads of 1 m, rollers on both sides, stage-0 gravity in 10 steps, the flip, the nil step
    and, with `reset`, the clock back to 0."""
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for j in range(n + 1):
        for i in (0, 1):
            ops.node(2 * j + 1 + i, float(i), float(j))
            ops.fix(2 * j + 1 + i, 1, int(j == 0))
    ops.nDMaterial("LadrunoHS", tag, 30000.0, 30000.0, 90000.0, 0.5, 0.0, 35.0, 5.0, "-stage", 0)
    for e in range(1, n + 1):
        ops.element("quad", e, 2 * e - 1, 2 * e, 2 * e + 2, 2 * e + 1, 1.0, "PlaneStrain", tag,
                    0.0, 0.0, 0.0, -_GAM)
    ops.timeSeries("Linear", 1)
    for e in range(1, n + 1):                  # one gravity pattern per lift: removed with it
        ops.pattern("Plain", 100 + e, 1)
        ops.eleLoad("-ele", e, "-type", "-selfWeight", 0.0, 1.0)
    _static("NormDispIncr", 1e-12, 0.1, "Transformation")
    assert ops.analyze(10) == 0
    before = _syy(1)
    if hold:
        ops.loadConst("-time", 0.0)
    ops.updateMaterialStage("-material", tag, "-stage", 1)
    assert ops.analyze(1) == 0
    if reset:
        ops.loadConst("-time", 0.0)
    return before


def _gp(e, key):
    return [ops.eleResponse(e, "material", str(g), key) for g in (1, 2, 3, 4)]


def _syy(e):
    return sum(s[1] for s in _gp(e, "stress")) / 4.0


def test_two_lift_excavation_of_a_body_force_column():
    """Two lifts by the plan's removal recipe: every step returns 0, the rest only unloads."""
    n, tag = 6, 3174
    _column(tag, n, hold=True)
    kept = range(1, n - 1)
    state = {e: (_gp(e, "preconsolidationPressure"), _gp(e, "gamma_p")) for e in kept}
    for lift, e in enumerate((n, n - 1), 1):
        rest = range(1, e)
        s0 = {k: _syy(k) for k in rest}
        r = [float(v) for v in ops.eleResponse(e, "forces")]
        ops.remove("element", e)
        ops.remove("loadPattern", 100 + e)
        for node in (2 * e + 1, 2 * e + 2):
            ops.remove("sp", node, 1)
            ops.remove("node", node)
        ops.loadConst("-time", 0.0)
        ops.timeSeries("Path", 10 + lift, "-time", 0.0, 1.0, "-values", 1.0, 0.0)
        ops.pattern("Plain", 10 + lift, 10 + lift)
        ops.load(2 * e - 1, -r[0], -r[1])      # minus `forces` alone: it holds the body force
        ops.load(2 * e, -r[2], -r[3])
        for _ in range(10):
            assert ops.analyze(1) == 0
            for k in rest:
                assert _syy(k) >= s0[k] - 1e-9, ("loaded by its own excavation", lift, k)
        ops.remove("loadPattern", 10 + lift)   # before the next lift, or it segfaults
    assert ops.analyze(1) == 0
    for e in kept:
        assert abs(_syy(e) + _GAM * (n - 2 - e + 0.5)) <= 1e-6, (e, _syy(e))
        for key, old in zip(("preconsolidationPressure", "gamma_p"), state[e]):
            for a, b in zip(_gp(e, key), old):
                assert abs(a[0] - b[0]) <= 1e-9, (e, key, a, b)


def test_hold_gravity_before_the_stage_flip():
    """`loadConst` before the flip: the nil step changes nothing. Without it the live ramp adds a
    tenth of the self-weight (the trap the plan warns about)."""
    before = _column(3175, 4, hold=True)
    assert abs(_syy(1) - before) <= 1e-9
    ops.wipe()
    before = _column(3176, 4, hold=False)
    assert abs(_syy(1) / before - 1.1) <= 1e-6


@pytest.mark.parametrize("hold", [True, False])
def test_second_fill_lift_with_and_without_loadconst(hold):
    """Two 1 m fill lifts on four elastic quads, nodal weights ramped in 10 steps each. Held after
    each ramp, every fill carries its own weight. Not held, the clock runs to 2 and every fill
    weighs twice (rc 0): the trap the plan warns about."""
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e6, 0.2)
    tag = 3178 if hold else 3179
    ops.nDMaterial("LadrunoHS", tag, 30000.0, 30000.0, 90000.0, 0.5, 0.0, 35.0, 5.0,
                   "-substep", 1e-4)
    for j in range(5):
        for i in (0, 1):
            ops.node(2 * j + 1 + i, float(i), float(j))
            ops.fix(2 * j + 1 + i, 1, int(j == 0))
    for e in range(1, 5):
        ops.element("quad", e, 2 * e - 1, 2 * e, 2 * e + 2, 2 * e + 1, 1.0, "PlaneStrain", 1)
    _static("NormDispIncr", 1e-12, 0.1, "Transformation")
    for e in (5, 6):
        ops.nDMaterial("StagedStrain", 10 * tag + e, tag)      # born stress-free, as in the plan
        for i in (0, 1):
            ops.node(2 * e + 1 + i, float(i), float(e))
            ops.fix(2 * e + 1 + i, 1, 0)
        ops.element("quad", e, 2 * e - 1, 2 * e, 2 * e + 2, 2 * e + 1, 1.0, "PlaneStrain",
                    10 * tag + e)
        ops.timeSeries("Linear", e)
        ops.pattern("Plain", e, e)
        for n in (2 * e - 1, 2 * e, 2 * e + 1, 2 * e + 2):
            ops.load(n, 0.0, -_GAM / 4.0)
        assert ops.analyze(10) == 0
        if hold:
            ops.loadConst("-time", 0.0)
    factor = 1.0 if hold else 2.0
    assert abs(_syy(6) + factor * _GAM * 0.5) <= 1e-6, _syy(6)
    assert abs(_syy(5) + factor * _GAM * 1.5) <= 1e-6, _syy(5)


@pytest.mark.parametrize("reset", [True, False])
def test_nil_step_moves_the_clock(reset):
    """20 kPa surcharge after gravity in ten steps, the flip and the nil step. Without `loadConst`
    after the nil step its Linear ramp ends at 1.1 (rc 0): the trap the plan warns about."""
    before = _column(3180 if reset else 3181, 4, hold=True, reset=reset)
    ops.timeSeries("Linear", 9)
    ops.pattern("Plain", 9, 9)
    for n in ops.getNodeTags()[-2:]:
        ops.load(n, 0.0, -10.0)
    ops.integrator("LoadControl", 0.1)
    assert ops.analyze(10) == 0
    assert abs(before - _syy(1) - (20.0 if reset else 22.0)) <= 1e-6, (before, _syy(1))


@pytest.mark.parametrize("factors,share", [((0.0, 0.0, 1.0), 1.0), ((0.0, 1.0), 0.0)])
def test_self_weight_factors_are_per_axis(factors, share):
    """One brick, body force -20 along z."""
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e6, 0.2)
    for n, xyz in enumerate(_BRICK, 1):
        ops.node(n, *map(float, xyz))
        ops.fix(n, 1, 1, int(xyz[2] == 0))
    ops.element("stdBrick", 1, *range(1, 9), 1, 0.0, 0.0, -20.0)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, "-type", "-selfWeight", *factors)
    _static("NormDispIncr", 1e-12, 0.1, "Transformation")
    assert ops.analyze(10) == 0
    ops.reactions()
    base = sum(ops.nodeReaction(n, 3) for n in range(1, 5))
    assert abs(base - share * 20.0) <= 1e-9, base


def test_up_stab_auto_is_too_weak_for_a_loading_hs():
    """8 x 0.5 m column of soft clay, drained top, 20 kPa in one undrained step after gravity and a
    30 kPa surcharge: the exact excess pressure is 20 at every node below the top."""
    ne, h, q, peak = 8, 0.5, 20.0, {}
    for stab in ("auto", "value"):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.nDMaterial("LadrunoHS", 3182, 3000.0, 2000.0, 12000.0, 1.0, 4.0, 23.0, 0.0,
                       "-K0nc", 0.61, "-stage", 0, "-rho", 1.8)
        for j in range(ne + 1):
            for i in (0, 1):
                ops.node(2 * j + 1 + i, i * h, j * h)
                ops.fix(2 * j + 1 + i, 1, int(j == 0), int(j == ne))
        for e in range(1, ne + 1):
            eoed = 2000.0 * (30.0 + 8.0 * (ne - e + 0.5) * h) / 100.0
            ops.element("LadrunoUP", e, 2 * e - 1, 2 * e, 2 * e + 2, 2 * e + 1, 3182,
                        "-Kf", 2.2e6, "-poro", 0.4, "-rhoF", 1.0, "-perm", 1e-9, 1e-9,
                        "-body", 0.0, -10.0, "-formulation", "bbar", "-stab",
                        "auto" if stab == "auto" else 0.25 * h * h / eoed)
        top = (2 * ne + 1, 2 * ne + 2)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.eleLoad("-range", 1, ne, "-type", "-selfWeight", 0.0, 1.0)
        for n in top:
            ops.load(n, 0.0, -30.0 * h / 2.0, 0.0)
        _static("NormDispIncr", 1e-9, 0.1, "Transformation", "UmfPack")
        assert ops.analyze(10) == 0
        ops.loadConst("-time", 0.0)
        ops.updateMaterialStage("-material", 3182, "-stage", 1)
        assert ops.analyze(1) == 0
        ops.loadConst("-time", 0.0)
        p0 = [ops.nodeDisp(2 * j + 1, 3) for j in range(ne)]
        ops.timeSeries("Constant", 2)
        ops.pattern("Plain", 2, 2)
        for n in top:
            ops.load(n, 0.0, -q * h / 2.0, 0.0)
        ops.wipeAnalysis()
        ops.constraints("Transformation")
        ops.numberer("RCM")
        ops.system("UmfPack")
        ops.test("NormDispIncr", 1e-9, 60, 0)
        ops.algorithm("Newton")
        ops.integrator("Newmark", 0.6, 0.3025)
        ops.analysis("Transient", "-noWarnings")
        assert ops.analyze(1, 1.0) == 0
        peak[stab] = max(ops.nodeDisp(2 * j + 1, 3) - p0[j] for j in range(ne)) / q
    assert peak["auto"] > 1.25, peak
    assert abs(peak["value"] - 1.0) < 0.1, peak
