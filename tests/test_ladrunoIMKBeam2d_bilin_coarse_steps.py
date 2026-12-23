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

The mechanism was Bilin's tangent (#1349; quirk "`Bilin` reports the
hardening slope as its tangent on the step whose moment crosses zero"). On
the step on which an unloading hinge carries its moment through zero, Bilin
kept the moment of the unloading line (slope ~K0) but reported the hardening
slope as*K0: its deterioration block, which runs on that step, reused the
tangent variable as the output of the envelope call at dLim. The hinge Newton
divided the residual by a + as*K0 while the true slope is a + K0, so its step
was 9 (laneE) to 15 (asym) times too long, and the root repelled the iteration
(error multiplier -8 to -14). Bilin now reports the branch slope (WP-1349).
The WP-261 fallback, which judges a step by material stress calls only, used
to rescue the plain Newton 7 times over the six paths; now it is entered twice,
at two reversal steps of one path (WP-261's own mechanism, see
_FALLBACK_SOLVES). test_ladrunoIMK_fallback_only.py reruns this file with every
hinge solve sent through the fallback.

At every committed step of each path, analyze(1) returns 0 and each end moment
q_k equals its hinge's moment M_k(theta_k) to 1e-9 My (and is finite), with no
unconverged hinge solve. At 0.000625 the per-end extremes equal apeSees's
on the same path (ladruno_el_imk_{laneE,asym}.txt there, rel 1e-9). The same
file gates the apeSees IMK portal frame, whose full cyclic protocol failed on
the reload from -2 % before the fix, and checks Bilin's tangent against the
slopes of its own moment on every step of a bare cyclic path.
"""
import math
import os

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
# test_ladrunoIMK_fallback_only.py reruns this file with every hinge solve
# sent through the WP-261 fallback (the switch is read once per process)
_FALLBACK_ONLY = os.environ.get("LADRUNO_IMK_HINGE_FALLBACK_ONLY") == "1"
# WP-261 fallback solves per path. Before #1349 was fixed: laneE 0.00125 1,
# asym 0.0025 2, asym 0.00125 4. The two left are asym 0.00125 steps 37 and
# 61, where both hinges reverse from the hardening branch onto the unloading
# line: WP-261's own S-shape overshoot (as = 0.003-0.006), with a right tangent.
_FALLBACK_SOLVES = {("asym", 0.00125): 2}
# apeSees reference at drho 0.000625, per end (i, j): max M / My+, min M / My-,
# max theta / (My+ / K0), min theta / (My- / K0). laneE: recorded from f37e2ff19.
# asym: re-recorded for WP-1419 from apeSees's own element, whose Bilin has the same
# fix. The f37e2ff19 values came from hinge histories that were NaN (non-integer c
# with a negative energy ratio, #1419) and differ by up to 9e-4.
_REF_EXTREMES = {
    "laneE": ((1.6043154632270296, 1.6043154735705492, 13.086309952014926, 13.0863097999014),
              (1.2806547557740924, 1.28065476124978, 6.613095252176674, 6.613095246098116)),
    "asym": ((1.0576539782884244, 1.088668267550331, 20.978995532788893, 32.903653852525657),
             (1.0368679611540776, 1.0021056045324981, 7.1837596677785891, 2.0528022662490328)),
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
    if not _FALLBACK_ONLY:
        # Bilin reports the slope of the branch that set its moment (#1349), so
        # the plain hinge Newton needs the fallback only at the two reversal
        # steps of _FALLBACK_SOLVES; test_ladrunoIMK_fallback_only.py runs these
        # paths with the fallback alone
        assert fallback == _FALLBACK_SOLVES.get((case, drho), 0), stats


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


# --- the apeSees IMK portal frame (ladruno_st_imk_frame.txt there, written by
# prototypes/ladruno_structure.py) ---
# 1 bay (240) x 1 story (144), every member a LadrunoIMKBeam with lane E's Bilin
# hinges at both ends (columns K0 = 60 EI/H, My 14e3; beam K0 = 60 EI/L, My
# 5e3), 15 kip of gravity at each top node, then the roof driven by
# DisplacementControl in 0.1 % drift steps through the brief's protocol
# 0 > +2 % > -2 % > +3 % > 0, global Newton. Before the fix the reload from -2 %
# failed (analyze -3 at lateral step 76, roof -0.576 in, on f37e2ff19 and on
# e265f90c6), so the apeSees reference stops at -2 %. Three steps (35, 75, 131)
# still converge only linearly, in 18 iterations: there the beam hinge's moment
# is held by Bilin's "degradation point moves" branch (see below) while Bilin
# reports the hardening slope (#1353).
_FRAME_MY = {1: 14.0e3, 2: 14.0e3, 3: 5.0e3}


def _bilin_lane_e(tag, K0, My):
    ops.uniaxialMaterial("Bilin", tag, K0, 0.05, 0.05, My, -My, 1.0e6, 1.0e6, 1.0e6, 1.0e6,
                         1.0, 1.0, 1.0, 1.0, 0.50, 0.50, 0.50, 0.50, 0.5, 0.5, 1.00, 1.00, 1.0, 1.0)


def test_portal_frame_runs_the_full_cyclic_protocol():
    H, L, Ab, Ib = 144.0, 240.0, 20.0, 2700.0
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    for n, (x, y) in enumerate(((0.0, 0.0), (L, 0.0), (0.0, H), (L, H)), start=1):
        ops.node(n, x, y)
    ops.fix(1, 1, 1, 1)
    ops.fix(2, 1, 1, 1)
    _bilin_lane_e(101, 60.0 * _E * _I / H, 14.0e3)
    _bilin_lane_e(102, 60.0 * _E * Ib / L, 5.0e3)
    ops.geomTransf("Linear", 1)
    ops.geomTransf("Linear", 2)
    ops.element("LadrunoIMKBeam", 1, 1, 3, _A, _E, _I, 1, "-matZ", 101)
    ops.element("LadrunoIMKBeam", 2, 2, 4, _A, _E, _I, 1, "-matZ", 101)
    ops.element("LadrunoIMKBeam", 3, 3, 4, Ab, _E, Ib, 2, "-matZ", 102)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(3, 0.0, -15.0, 0.0)
    ops.load(4, 0.0, -15.0, 0.0)
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("UmfPack")
    ops.test("NormDispIncr", 1e-10, 25)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    for _ in range(10):
        assert ops.analyze(1) == 0
    ops.loadConst("-time", 0.0)
    ops.pattern("Plain", 2, 1)
    ops.load(3, 1.0, 0.0, 0.0)
    ops.load(4, 1.0, 0.0, 0.0)
    du = 0.001 * H
    legs = ((0.02, 20), (-0.02, 40), (0.03, 50), (0.0, 30))   # (target drift, steps)
    path = [math.copysign(du, t - a) for (a, _), (t, n) in zip(((0.0, 0),) + legs[:-1], legs)
            for _ in range(n)]
    for n, d in enumerate(path):
        ops.integrator("DisplacementControl", 3, 1, d)
        ok = ops.analyze(1)
        assert ok == 0, f"lateral step {n}: analyze returned {ok} (roof {ops.nodeDisp(3, 1)!r})"
        for e, My in _FRAME_MY.items():
            q = ops.eleResponse(e, "basicForce")
            for k in (0, 1):
                M = ops.eleResponse(e, "hinge", k, "stress")[0]
                assert abs(q[1 + k] - M) <= 1e-9 * My, (n, e, k, q[1 + k], M)
    assert ops.nodeDisp(3, 1) == pytest.approx(0.0, abs=1e-9)
    stats = [ops.eleResponse(e, "hingeSolveStats") for e in _FRAME_MY]
    ops.wipe()
    assert all(s[2] == 0 for s in stats), stats
    if not _FALLBACK_ONLY:
        assert all(s[0] == 0 for s in stats), stats


# --- Bilin's tangent on the zero-crossing step (#1349), on the bare material ---
# The lane E law, no cyclic deterioration: load to +0.002, reverse to -0.002,
# unload to -0.0015 (M = -3825), then on to -0.001. The last step carries the
# moment through zero along the unloading line from -0.002 (M = +5237.5).
# Before the fix Bilin reported 0.05 K0 there: on a step whose moment crosses
# zero after a yield, its deterioration block passed ek to envelPosCap2 as the
# tangent output at dLimPos, and getTangent() returned that envelope slope.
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


def test_bilin_reload_tangent_is_its_slope():
    _M0, kt, sp, _sm = _slopes()
    assert kt == pytest.approx(sp, rel=1e-5)


# Every step of a cyclic path (amplitudes as the element's chord rotation, step
# 0.00125): the tangent Bilin reports is one of the one-sided slopes of its own
# moment at the trial strain, from the same committed state. Before the fix it
# was neither on 3, 8 and 9 zero-crossing steps of the path (laws 101, 111, 112),
# where the moment follows the unloading line.
#
# One kind of step is exempt, and was not changed: when a trial crosses zero
# and the deterioration moves the reloading point past it (Bilin's "degradation
# point moves" branch: f = resSn, d = sn, or the Neg twin), the moment is put
# back at that point, so it no longer depends on the trial strain (both slopes
# ~0) and Bilin reports the hardening slope (#1353). The committed moment then
# may or may not change sign (lane E law: 293.75 at every trial from 0.015 to
# 0.012).
_FD = 1.0e-8
# zero-crossing steps of that path on the unloading line where Bilin reported
# the envelope slope before the fix (f37e2ff19 and e265f90c6 alike)
_MISREPORTED_BEFORE = {101: 3, 111: 8, 112: 9}


def _cyclic(step):
    h, x = [], 0.0
    for a in (0.002,) + _AMPS:
        for t in (a, -a):
            n = max(1, math.ceil(abs(t - x) / step - 1e-9))
            h += [x + (t - x) * i / n for i in range(1, n + 1)]
            x = t
    return h


def _bilin_replay(tag, hist, x=None):
    """Commit hist; then, if x is given, commit x and return its moment, else
    return (M, tangent) after each committed step of hist."""
    ops.wipe()
    ops.uniaxialMaterial("Bilin", tag, *_BILIN[tag])
    ops.testUniaxialMaterial(tag)
    out = []
    for e in hist:
        ops.setStrain(e)
        if x is None:
            out.append((ops.getStress(), ops.getTangent()))
    if x is not None:
        ops.setStrain(x)
        out = ops.getStress()
    ops.wipe()
    return out


@pytest.mark.parametrize("tag", sorted(_BILIN))
def test_bilin_tangent_is_a_slope_of_its_moment_on_every_step(tag):
    hist = _cyclic(0.00125)
    states = _bilin_replay(tag, hist)
    K0 = _BILIN[tag][0]
    checked_crossings = 0
    for k in range(1, len(hist)):
        M, kt = states[k]
        up = (_bilin_replay(tag, hist[:k], hist[k] + _FD) - M) / _FD
        dn = (M - _bilin_replay(tag, hist[:k], hist[k] - _FD)) / _FD
        crossing = states[k - 1][0] * M < 0.0
        if max(abs(up), abs(dn)) < 1.0e-3 * K0:
            continue   # the "degradation point moves" clamp (see above)
        assert any(abs(kt - s) <= 1.0e-4 * abs(s) + 1.0e-6 * K0 for s in (up, dn)), (
            f"law {tag}, step {k} (strain {hist[k]!r}, M {M!r}, zero crossing: {crossing}): "
            f"tangent / K0 = {kt / K0!r}, slopes / K0 = {up / K0!r}, {dn / K0!r}")
        checked_crossings += crossing
    # at least the crossings the fix changed (misreported before it)
    assert checked_crossings >= _MISREPORTED_BEFORE[tag], checked_crossings
