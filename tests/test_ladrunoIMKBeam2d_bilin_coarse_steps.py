"""WP-1349: LadrunoIMKBeam2d with Bilin hinges at both ends, at coarse rotation steps.

The apeSees S4 reference generator (prototypes/ladruno_element.py there) drives
one 2-D LadrunoIMKBeam with a Bilin hinge at each end. Every nodal DOF is
prescribed by `sp`, so a step is one element state determination from the
committed state, then a commit. The chord rotation cycles to +-0.025 in steps
of at most drho. On a build from before WP-261 (f37e2ff19) the local hinge
solve gave up at drho = 0.0025 and 0.00125 and kept its last iterate. The end
moment then left the hinge law by up to 1.12 My, or was NaN on 168 of 265
rows, and analyze() returned 0 every time. At drho = 0.000625 every row
converged, and that is the step of the apeSees reference data.

The mechanism is Bilin's tangent (#1349; quirk "`Bilin` reports the hardening
slope as its tangent on the step whose moment crosses zero"). On the step on
which an unloading hinge carries its moment through zero, Bilin keeps the
moment of the unloading line (slope ~K0) but reports the hardening slope
as*K0. The hinge Newton divides the residual by a + as*K0 while the true slope
is a + K0, so its step is 9 (laneE) to 15 (asym) times too long, and the root
repels the iteration (error multiplier -8 to -14). WP-261's safeguarded
fallback judges a step by material stress calls only, so a wrong tangent only
scales its steps, and it solves every row. WP-261's own gates use Steel01;
these pin Bilin.

At every committed step of each path, analyze(1) returns 0 and each end moment
q_k equals its hinge's moment M_k(theta_k) to 1e-9 My (and is finite). Per
path, hingeSolveStats reports no unconverged solve. At the coarse steps that
failed before WP-261 the fallback was used, so the case still exercises what
WP-261 fixed. At 0.000625 it was not used, and the per-end extremes equal the
apeSees reference data's (ladruno_el_imk_{laneE,asym}.txt there, rel 1e-9; on
Windows this tree reproduces all 525 x 29 of its values bit for bit).
"""
import math

import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

# lane E column (kip, in) and the S4 hinge laws. Bilin args: K0 as+ as- My+ My-,
# Lamda S C A K, c S C A K, theta_p+-, theta_pc+-, Res+-, theta_u+-, D+-
_E, _A, _I = 29000.0, 30.0, 1500.0
_K0 = 10.0 * 6.0 * _E * _I / 144.0   # 18125000.0
_MY = 14.0e3
_BILIN = {
    101: [_K0, 0.05, 0.05, _MY, -_MY, 1.0e6, 1.0e6, 1.0e6, 1.0e6, 1.0, 1.0, 1.0, 1.0,
          0.50, 0.50, 0.50, 0.50, 0.5, 0.5, 1.00, 1.00, 1.0, 1.0],
    111: [_K0, 0.004, 0.003, _MY, -0.8 * _MY, 1.2, 0.9, 1.5, 0.7, 1.0, 1.4, 1.2, 1.7,
          0.025, 0.035, 0.10, 0.08, 0.4, 0.3, 0.15, 0.12, 1.0, 0.8],
    112: [14.5e6, 0.006, 0.002, 12.6e3, -15.4e3, 0.8, 1.1, 0.6, 1.3, 1.3, 1.0, 1.5, 1.1,
          0.030, 0.020, 0.09, 0.12, 0.3, 0.45, 0.14, 0.18, 0.9, 1.0],
}
# case: node 2 position, element hinge options, (law at i, law at j)
_CASES = {
    "laneE": ((0.0, 144.0), ("-matZ", 101), (101, 101)),
    "asym": ((72.0, 125.0), ("-matZi", 111, "-matZj", 112), (111, 112)),
}
_AXIAL, _AMPS, _EVERY, _ROT_RATIO = 0.002, (0.005, 0.0125, 0.025, 0.025), 5, 0.5
_FINE = 0.000625
# (case, drho) whose plain hinge Newton fails somewhere on the path (before
# WP-261 these committed a non-solution); laneE at 0.0025 never needs it
_NEEDS_FALLBACK = {("laneE", 0.00125), ("asym", 0.0025), ("asym", 0.00125)}
# apeSees reference (f37e2ff19 at drho 0.000625), per end (i, j): max M / My+,
# min M / My-, max theta / (My+ / K0), min theta / (My- / K0)
_REF_EXTREMES = {
    "laneE": ((1.6043154632270296, 1.6043154735705492, 13.086309952014926, 13.0863097999014),
              (1.2806547557740924, 1.28065476124978, 6.613095252176674, 6.613095246098116)),
    "asym": ((1.0576617551481569, 1.088668267550331, 20.99837604953715, 32.92842772144947),
             (1.0370823416944517, 1.002105604532498, 7.1803927959288725, 2.052802266249033)),
}


def _legs(waypoints, steps, every):
    """Piecewise-linear path from zero; each leg's end, and every `every`-th
    point inside a leg, is given twice (a zero increment), as the generator."""
    out, a = [], (0.0, 0.0)
    for b, n in zip(waypoints, steps):
        for i in range(1, n + 1):
            p = b if i == n else tuple(x + (y - x) * i / n for x, y in zip(a, b))
            out.append(p)
            if every and (i == n or i % every == 0):
                out.append(p)
        a = b
    return out


def _path(drho):
    """(axial, chord rotation) per step: shortening in 4 steps, then held while
    the chord rotation cycles through _AMPS in steps of at most drho."""
    ua = -_AXIAL
    wps, steps, rho = [(ua, 0.0)], [4], 0.0
    for amp in _AMPS:
        for t in (amp, -amp):
            steps.append(max(1, math.ceil(abs(t - rho) / drho - 1e-9)))
            wps.append((ua, t))
            rho = t
    steps.append(max(1, math.ceil(abs(rho) / drho - 1e-9)))
    wps.append((ua, 0.0))
    return _legs(wps, steps, _EVERY)


def _run(case, drho):
    """Drive the case; return per-step (analyze code, q, hinge moments,
    hinge rotations) and the final hingeSolveStats."""
    (xj, yj), opts, mats = _CASES[case]
    L = math.hypot(xj, yj)
    c, s = xj / L, yj / L
    nodal = [(ua * c - r * L * s, ua * s + r * L * c, _ROT_RATIO * r) for ua, r in _path(drho)]
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, xj, yj)
    for t in sorted(set(mats)):
        ops.uniaxialMaterial("Bilin", t, *_BILIN[t])
    ops.geomTransf("Linear", 1)
    ops.element("LadrunoIMKBeam", 1, 1, 2, _A, _E, _I, 1, *opts)
    ops.fix(1, 1, 1, 1)
    for d in range(3):
        vals = [p[d] for p in nodal]
        ops.timeSeries("Path", d + 1, "-dt", 1.0, "-values", 0.0, *vals, vals[-1])
        ops.pattern("Plain", d + 1, d + 1)
        ops.sp(2, d + 1, 1.0)
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1e-12, 10)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    rows = []
    for _ in nodal:
        ok = ops.analyze(1)
        q = ops.eleResponse(1, "basicForce")
        M = [ops.eleResponse(1, "hinge", k, "stress")[0] for k in (0, 1)]
        th = ops.eleResponse(1, "hingeRotation")
        rows.append((ok, q, M, th))
        if ok != 0:
            break
    stats = ops.eleResponse(1, "hingeSolveStats")
    ops.wipe()
    return mats, rows, stats


@pytest.mark.parametrize("drho", [0.0025, 0.00125, _FINE])
@pytest.mark.parametrize("case", sorted(_CASES))
def test_every_step_holds_the_hinge_law(case, drho):
    mats, rows, stats = _run(case, drho)
    assert len(rows) == len(_path(drho))
    for n, (ok, q, M, _th) in enumerate(rows):
        assert ok == 0, f"step {n}: analyze returned {ok}"
        for k in (0, 1):
            My = abs(_BILIN[mats[k]][3])
            r = abs(q[1 + k] - M[k]) / My
            assert math.isfinite(r) and r <= 1e-9, (
                f"step {n}, end {k}: q = {q[1 + k]!r}, M(theta) = {M[k]!r}, |q - M| / My = {r!r}")
    fallback, _evals, unconverged = stats
    assert unconverged == 0, stats
    if (case, drho) in _NEEDS_FALLBACK:
        # If this drops to 0, the plain Newton now converges here (Bilin's
        # reload tangent fixed, #1349?) and the case no longer exercises the
        # fallback: move it out of _NEEDS_FALLBACK, do not delete the check.
        assert fallback >= 1, stats
    if drho == _FINE:
        # the apeSees reference comes from the plain Newton alone
        assert fallback == 0, stats


@pytest.mark.parametrize("case", sorted(_CASES))
def test_fine_step_matches_the_apesees_reference(case):
    mats, rows, _stats = _run(case, _FINE)
    for k in (0, 1):
        law = _BILIN[mats[k]]
        M = [r[2][k] for r in rows]
        th = [r[3][k] for r in rows]
        got = (max(M) / law[3], min(M) / law[4],
               max(th) / (law[3] / law[0]), min(th) / (law[4] / law[0]))
        assert got == pytest.approx(_REF_EXTREMES[case][k], rel=1e-9), (case, k)


# --- Bilin's reload tangent (#1349), on the bare material ---------------------
# The lane E law, no cyclic deterioration: load to +0.002, reverse to -0.002,
# unload to -0.0015 (M = -3825), then on to -0.001. The last step carries the
# moment through zero along the unloading line from -0.002 (M = +5237.5), and
# Bilin reports 0.05 K0 there.
_HIST, _X = (0.002, -0.002, -0.0015), -0.001


def _bilin_at(x):
    """Trial (M, tangent) at x from the committed state after _HIST."""
    ops.wipe()
    ops.uniaxialMaterial("Bilin", 101, *_BILIN[101])
    ops.testUniaxialMaterial(101)
    for e in _HIST:
        ops.setStrain(e)   # commits
    ops.setStrain(x)       # commits too, so every probe replays _HIST
    out = ops.getStress(), ops.getTangent()
    ops.wipe()
    return out


def _slopes():
    h = 1.0e-9 * abs(_X)
    M0, kt = _bilin_at(_X)
    Mp, _ = _bilin_at(_X + h)
    Mm, _ = _bilin_at(_X - h)
    return M0, kt, (Mp - M0) / h, (M0 - Mm) / h


def test_bilin_reload_moment_follows_the_unloading_line():
    M0, _kt, sp, sm = _slopes()
    # M(-0.002) = -12887.5, and the unloading line adds K0 * 0.001 = 18125
    assert M0 == pytest.approx(5237.5, rel=1e-6)
    assert sp == pytest.approx(_K0, rel=1e-5)
    assert sm == pytest.approx(_K0, rel=1e-5)


@pytest.mark.xfail(strict=True, reason="#1349: Bilin reports the hardening slope (as*K0) on a reload "
                                       "step whose moment follows the unloading line (slope K0)")
def test_bilin_reload_tangent_is_its_slope():
    _M0, kt, sp, _sm = _slopes()
    assert kt == pytest.approx(sp, rel=1e-5)
