"""#1639: `mpm baseAcceleration <x|y|z> <tsTag> [-factor f] [-start t0] | off`, the record of an earthquake.

The model is solved in the frame of the base, so every particle takes the body force -m a(t), with a = f s(t - t0). Before,
a deck did it by hand: one `mpm gravity` before every step. That loop is the reference here wherever it can say the same
(A2, A4, A6); the closed forms are a free fall (A1), an elastic column on a rigid base (A5) and Newmark's sliding block (A9).

The names A1 to A12 are those of the issue's test plan. The restart and the output file (A10 and A11) are in
test_ladruno_mpm_base_acceleration_io.py.
"""
from __future__ import annotations

import math
import re
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ladruno_mpm_admission_harness import (  # noqa: E402
    DRIVERS, E, EXPLICIT, HC, NU, RHO, STATIC, STEP, TWO_PHASE, _analysis, _build, _l, _mode, _model, _named, _ops,
    _state, _try)
from test_ladruno_mpm_arguments import _run_tcl, _tcl_exe  # noqa: E402

pytestmark = pytest.mark.zone_a

SHAKEN = tuple(d for d in DRIVERS if d not in STATIC)
# Steps that are sums of powers of two, so that the times of the steps and of the record are the same numbers
DT = {"explicit": 2.0 ** -9, "contact": 2.0 ** -9, "routeS": 2.0 ** -10, "implicit": 2.0 ** -7, "mfImplicit": 2.0 ** -7}
N = 24
WITHIN = "read as the motion of the base (WITHIN record), because ymin fixes x"
CANNOT = "cannot tell whether the record is an outcrop or a within motion"
WALL = "read as the motion of the base (WITHIN record), because %s is a wall"


@pytest.fixture
def ops():
    o = _ops()
    yield o
    o.wipe()
    o.ladrunoThreads(1)


def _threads(ops):
    hw = int(ops.ladrunoThreads(1 << 10))
    ops.ladrunoThreads(1)
    return sorted({1, min(4, hw)})


def _record(n=N, peak=3.0):
    """Accelerations that are multiples of 1/64: exact, and exact again when they are interpolated at half a step."""
    return [round(64.0 * peak * math.sin(0.9 * k + 0.4)) / 64.0 for k in range(n + 1)]


def _series(ops, tag, a, dt):
    ops.timeSeries("Path", tag, "-dt", dt, "-values", *a, 0.0)     # at its last point a Path is 0 already


def _info(ops):
    """(a, base velocity), one value per axis each"""
    q = _l(ops.mpm("info", "baseAcceleration"))
    return q[:len(q) // 2], q[len(q) // 2:]


def _column(ops, f, k, nd=2):
    return _l(ops.mpm("particleData", f))[k::nd]


def _worst(a, b):
    """The largest difference of two states, relative to the size of its field"""
    w = 0.0
    for f in b:
        size = max(map(abs, b[f]), default=0.0)
        assert len(a[f]) == len(b[f]), f
        w = max(w, max((abs(p - q) for p, q in zip(a[f], b[f])), default=0.0) / (size or 1.0))
    return w


def _refuses(ops, f, *texts):
    """f() fails with these texts; the particles, the rows and the base velocity are what they were."""
    before = (_state(ops), _info(ops))
    err, text = _try(f)
    assert err is not None, "accepted; expected: " + texts[0]
    assert (_state(ops), _info(ops)) == before, "the refusal changed the model"
    for t in texts:
        assert t in text, text
    return text


# --------------------------------------------------------------------------- #
#  A1: free fall                                                              #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("drv", SHAKEN)
def test_a1_a_free_block_falls_behind_the_base(ops, drv):
    """No gravity, nothing fixed: v = -a t and x = -a t^2 / 2 relative to the base, which gains +a t."""
    _model(ops)
    _mode(ops, drv)
    for b, lo, hi in ((1, 0.5, 1.0), (2, 1.0, 1.5)) if drv == "contact" else ((1, 0.5, 1.5),):
        ops.mpm("body", b, "box", lo, 0.25, hi, 0.75, "-ppc", 2, "-mat", 1, "-rho", RHO)
    if drv == "contact":
        ops.mpm("contact", 1, 2, "-mu", 0.3)
    if drv == "routeS":
        ops.mpm("twoPhase", 1, *TWO_PHASE)
    a, dt = 1.5, DT[drv]
    ops.mpm("baseAcceleration", "x", 8, "-factor", a)
    x0 = _column(ops, "x", 0)
    if drv in ("implicit", "mfImplicit"):                # Newmark starts from the acceleration of the particles
        ops.mpm("particleAcceleration", *([-a, 0.0] * len(x0)))
    _analysis(ops, drv)
    ops.mpm("analyze", N, dt)
    t = N * dt
    assert ops.getTime() == t
    late = 0.5 * a * dt * t if drv in EXPLICIT else 0.0  # the explicit step moves with the velocity of its end
    v, x = _column(ops, "v", 0), [p - q for p, q in zip(_column(ops, "x", 0), x0)]
    if drv == "routeS":
        # Darcy's law of route S leaves the acceleration of the skeleton out, so the fluid is driven in a free fall too and
        # its pressure moves the particles against each other. It is an internal force: their mean falls as a free body
        v, x = [sum(v) / len(v)], [sum(x) / len(x)]
    else:
        assert max(map(abs, _column(ops, "v", 1))) <= 1e-9 * a * t
        assert max(map(abs, _l(ops.mpm("particleData", "sig")))) <= 1e-9 * E
    assert max(abs(q + a * t) for q in v) <= 1e-9 * a * t
    assert max(abs(q + 0.5 * a * t * t + late) for q in x) <= 1e-9 * a * t * t
    acc, vel = _info(ops)
    assert acc == [a, 0.0] and vel == [a * t, 0.0]
    # `off`: the push ends with the row. Newmark still spends half a step of the last acceleration
    ops.mpm("baseAcceleration", "off")
    ops.mpm("analyze", 4, dt)
    w = _column(ops, "v", 0)
    assert abs(sum(w) / len(w) + a * t) <= 0.51 * a * dt


# --------------------------------------------------------------------------- #
#  A2, A3: the loop over `mpm gravity`, and what must not touch the record    #
# --------------------------------------------------------------------------- #

def _shake(ops, drv, by, g=(0.0, -9.81), a=None, dt=None, threads=1, prepare=None, deck=None):
    """N steps of the deck of `drv`, shaken along x by the command, by the loop over `mpm gravity`, or not at all"""
    a, dt = a or _record(), dt or DT[drv]
    ops.ladrunoThreads(threads)
    _build(ops, drv, **(deck or {}))
    ops.mpm("gravity", *g)
    if prepare:
        prepare(ops)
    _analysis(ops, drv)
    if by == "command":
        _series(ops, 21, a, dt)
        ops.mpm("baseAcceleration", "x", 21)
    for k in range(1, N + 1):
        if by == "loop":
            ops.mpm("gravity", g[0] - a[k], *g[1:])
        ops.mpm("analyze", 1, dt)
    s = _state(ops)
    ops.ladrunoThreads(1)
    return s


@pytest.mark.parametrize("deck", ["plain", "bspline2"])
@pytest.mark.parametrize("drv", SHAKEN)
def test_a2_the_command_is_the_gravity_loop(ops, drv, deck):
    """Gravity across the shaking and a load factor of 1: the same numbers, bit for bit, at every thread count. The two-phase
    body of route S gives no -fluidBody, so the loop shakes its fluid too."""
    if deck == "bspline2" and drv == "routeS":
        pytest.skip("refused: see A12")
    deck = {"basis": "bspline2"} if deck == "bspline2" else None
    still = _shake(ops, drv, "nothing", deck=deck)
    loop = _shake(ops, drv, "loop", deck=deck)
    assert _worst(still, loop) > 1e-2
    for n in _threads(ops):
        assert _shake(ops, drv, "command", threads=n, deck=deck) == loop


@pytest.mark.parametrize("drv", SHAKEN)
def test_a2_a_slope_in_the_gravity(ops, drv):
    """With gravity along the shaken axis too, the assembled step adds the two in another order: equal to round-off."""
    g = (2.0, -9.81)
    assert _worst(_shake(ops, drv, "command", g=g), _shake(ops, drv, "loop", g=g)) <= 1e-10


def test_a2_two_phase_in_the_assembled_step(ops):
    """Route E: the pore fluid takes the record with the skeleton."""
    deck = {"two": True}
    loop = _shake(ops, "implicit", "loop", deck=deck)
    assert max(map(abs, loop["p"])) > 1.0
    assert _worst(_shake(ops, "implicit", "command", deck=deck), loop) <= 1e-10


@pytest.mark.parametrize("drv", ["explicit", "implicit", "mfImplicit"])
def test_a2_two_axes_in_3d(ops, drv):
    """One row per axis: x and y at once, on a block that stands on a fixed base."""
    ends = []
    ax, ay, dt = _record(12), _record(12, 2.0)[::-1], DT[drv]
    for by in ("command", "loop"):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        ops.nDMaterial("ElasticIsotropic", 1, 2.0e6, 0.25)
        ops.mpm("grid", 1, "-origin", -0.5, -0.5, 0.0, "-h", HC, "-cells", 6, 6, 4)
        _mode(ops, drv)
        ops.mpm("body", 1, "box", 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, "-ppc", 2, "-mat", 1, "-rho", RHO)
        ops.mpm("fix", "zmin", "xyz")
        ops.mpm("gravity", 0.0, 0.0, -9.81)
        _analysis(ops, drv)
        if by == "command":
            _series(ops, 21, ax, dt)
            _series(ops, 22, ay, dt)
            ops.mpm("baseAcceleration", "y", 22)
            ops.mpm("baseAcceleration", "x", 21)
        for k in range(1, 13):
            if by == "loop":
                ops.mpm("gravity", -ax[k], -ay[k], -9.81)
            ops.mpm("analyze", 1, dt)
        ends.append(_state(ops))
        if by == "command":
            acc, vel = _info(ops)
            assert acc == [ax[12], ay[12], 0.0]
            want = [dt * (sum(q) - 0.5 * (q[0] + q[12])) for q in (ax, ay)]
            assert vel == want + [0.0]                   # the trapezoidal rule, exact on these numbers
    assert ends[0] == ends[1]
    assert max(map(abs, ends[0]["v"][0::3])) > 1e-3 < max(map(abs, ends[0]["v"][1::3]))


@pytest.mark.parametrize("drv,deck", [pytest.param(d, None, id=d) for d in SHAKEN]
                         + [pytest.param("implicit", {"two": True}, id="implicit-two-phase")])
def test_a3_the_load_factor_does_not_scale_the_record(ops, drv, deck):
    """Without gravity `mpm timeSeries` has nothing to scale: a factor that ramps from 0.3 changes nothing. The pore fluid
    of the assembled step has a line of its own."""
    def ramp(o):
        o.timeSeries("Path", 31, "-time", 0.0, 1.0e3, "-values", 0.3, 700.0)
        o.mpm("timeSeries", 31)

    plain = _shake(ops, drv, "command", g=(0.0, 0.0), deck=deck)
    assert max(map(abs, plain["v"][0::2])) > 1e-3 and (deck is None or max(map(abs, plain["p"])) > 1.0)
    assert _shake(ops, drv, "command", g=(0.0, 0.0), prepare=ramp, deck=deck) == plain


@pytest.mark.parametrize("drv", SHAKEN)
def test_a3_loadconst_does_not_freeze_the_record(ops, drv):
    """Ramp gravity, `loadConst -time 0`, shake: the usual deck. The factor that `loadConst` holds is the one that the
    second run has anyway, so the two answers are the same."""
    ends, dt = [], DT[drv]
    for hold in (True, False):
        _build(ops, drv)
        ops.mpm("gravity", 0.0, -9.81)
        ops.timeSeries("Path", 31, "-time", 0.0, 8 * dt, 1.0e9, "-values", 0.0, 1.0, 1.0)
        ops.mpm("timeSeries", 31)
        _analysis(ops, drv)
        ops.mpm("analyze", 8, dt)
        if hold:
            ops.loadConst("-time", 0.0)
        _series(ops, 21, _record(), dt)
        ops.mpm("baseAcceleration", "x", 21, *(() if hold else ("-start", 8 * dt)))
        rest = _column(ops, "v", 0)
        ops.mpm("analyze", N, dt)
        s = _state(ops)
        assert s.pop("time") == [(N if hold else N + 8) * dt]
        ends.append((s, _info(ops)))
    assert max(abs(p - q) for p, q in zip(ends[0][0]["v"][0::2], rest)) > 1e-3
    assert ends[0] == ends[1]


# --------------------------------------------------------------------------- #
#  A4: a step that is cut                                                     #
# --------------------------------------------------------------------------- #

def _under_a_lid(ops, a, dt):
    """A lid that crushes the top cells in one step of 0.01 s, and does not in two"""
    _build(ops, "mfImplicit")
    ops.mpm("gravity", 0.0, -9.81)
    ops.mpm("gridvel", "lid", "box", -0.1, 0.99, 1.1, 1.01, "v", "free", -28.0)
    if a:
        _series(ops, 21, a, dt)
        ops.mpm("baseAcceleration", "x", 21)


def test_a4_a_cut_step_reads_the_record_at_the_end_of_each_part(ops):
    """The parts of a step that the matrix-free solver cuts, given one by one: by the command, and by the loop with the
    record's value at the end of each part. The record runs from 0 to 40 m/s2 over the step, so the value at the end of
    the step, or at the start of the part, is another load."""
    dt, peak = 0.01, 40.0
    _under_a_lid(ops, [0.0, peak, peak], dt)
    ops.mpm("analyze", 1, dt)
    assert int(ops.mpm("info", "retries")) > 0, "the step was not cut: the test means nothing"
    parts = _l(ops.mpm("info", "dtHistory"))
    assert len(parts) > 1 and abs(sum(parts) - dt) < 1e-15
    cut, (acc, vel) = _state(ops), _info(ops)
    assert acc[0] == pytest.approx(peak, rel=1e-12) and vel[0] == pytest.approx(0.5 * peak * dt, rel=1e-12)

    _under_a_lid(ops, [0.0, peak, peak], dt)
    for h in parts:
        ops.mpm("analyze", 1, h)
    assert int(ops.mpm("info", "retries")) == 0
    assert _state(ops) == cut and _info(ops) == (acc, vel)

    for at in (1.0, 0.0):                                # the end of each part, then its start
        _under_a_lid(ops, None, dt)
        t = 0.0
        for h in parts:
            ops.mpm("gravity", -peak * (t + at * h) / dt, -9.81)
            ops.mpm("analyze", 1, h)
            t += h
        w = _worst(_state(ops), cut)
        assert w <= 1e-9 if at else w > 1e-4, w


def test_a4_a_cut_step_of_the_assembled_solver(ops):
    """`mpm debug failAttempt` cuts the first step in two: the parts given one by one end in the same state, and the base
    has moved by the trapezoid of the whole step, not once per part."""
    dt, peak, ends = 0.01, 40.0, []
    for parts in (None, [0.5 * dt, 0.5 * dt]):
        _build(ops, "implicit")
        ops.mpm("gravity", 0.0, -9.81)
        _analysis(ops, "implicit")
        _series(ops, 21, [0.0, peak, peak], dt)
        ops.mpm("baseAcceleration", "x", 21)
        if parts is None:
            ops.mpm("debug", "failAttempt", 1, 1)
        for h in parts or [dt]:
            ops.mpm("analyze", 1, h)
        assert int(ops.mpm("info", "retries")) == (parts is None)
        assert parts or _l(ops.mpm("info", "dtHistory")) == [0.5 * dt, 0.5 * dt]
        ends.append((_state(ops), _info(ops)))
    assert ends[0] == ends[1]
    assert ends[0][1][0][0] == pytest.approx(peak, rel=1e-12) and ends[0][1][1][0] == pytest.approx(0.5 * peak * dt, rel=1e-12)


def test_a4_a_yielding_slope_whose_steps_are_cut(ops):
    """The same over a whole record, on a 3D slope that yields under its weight and a record along x and z. The solver is
    held to 8 Newton iterations, so it cuts some steps and not others."""
    from test_ladruno_mpm_coarse_grid import _slope3d
    n, dt, g, cu = 8, 0.125, 9.81, 50.0
    a = [30.0 * math.sin(0.9 * k) * min(1.0, k / 3.0) for k in range(n + 1)]

    def solver(iters, gamma, beta):
        ops.mpm("solver", "matrixFree", "-tol", 1e-6, "-maxIter", iters, "-krylov", 200, "-newmark", gamma, beta)

    def run(parts=None, at=None):
        """The state, the base velocity, the parts of each step, the cuts. at: by the loop over `mpm gravity`, with the
        record's value at this fraction of each part, or at the end of the whole step ("step")"""
        _slope3d()
        solver(60, 0.6, 0.3025)                          # the weight, in ten long damped steps
        for k in range(10):
            ops.mpm("gravity", 0.0, 0.0, -0.1 * (k + 1) * g)
            ops.mpm("analyze", 1, 0.25)
        solver(8, 0.5, 0.25)
        if at is None:
            _series(ops, 31, a, dt)
            ops.mpm("baseAcceleration", "x", 31, "-start", 2.5)
            ops.mpm("baseAcceleration", "z", 31, "-start", 2.5, "-factor", 0.5)
        cuts, done = int(ops.mpm("info", "retries")), []
        for k in range(n):
            before, t = len(_l(ops.mpm("info", "dtHistory"))), 0.0
            for h in parts[k] if parts else [dt]:
                if at is not None:
                    s = 1.0 if at == "step" else (t + at * h) / dt
                    q = (1.0 - s) * a[k] + s * a[k + 1]
                    ops.mpm("gravity", -q, 0.0, -g - 0.5 * q)
                ops.mpm("analyze", 1, h)
                t += h
            done.append(_l(ops.mpm("info", "dtHistory"))[before:])
        return _state(ops), None if at is not None else _info(ops), done, int(ops.mpm("info", "retries")) - cuts

    cut, base, parts, cuts = run()
    assert cuts > 0 and 0 < sum(len(p) > 1 for p in parts) < n, "no step was cut, or all were: another deck is needed"
    assert all(abs(sum(p) - dt) < 1e-15 for p in parts)
    q = [cut["sig"][i:i + 6] for i in range(0, len(cut["sig"]), 6)]
    mises = [math.sqrt(0.5 * ((s[0] - s[1]) ** 2 + (s[1] - s[2]) ** 2 + (s[2] - s[0]) ** 2)
                       + 3.0 * (s[3] ** 2 + s[4] ** 2 + s[5] ** 2)) for s in q]
    assert sum(m > 0.99 * math.sqrt(3.0) * cu for m in mises) > 0.5 * len(mises), "the slope hardly yields"

    assert run(parts) == (cut, base, parts, 0)           # bit for bit
    for at in (1.0, "step"):
        w = _worst(run(parts, at)[0], cut)
        assert w <= 1e-6 if at == 1.0 else w > 0.1, (at, w)


# --------------------------------------------------------------------------- #
#  A5: an elastic column on a rigid base                                      #
# --------------------------------------------------------------------------- #

def _ricker(t, f=2.5, t0=0.48, peak=1.0e-2):
    """(acceleration, velocity) of the base"""
    q = (math.pi * f * (t - t0)) ** 2
    return peak * (1.0 - 2.0 * q) * math.exp(-q), peak * (t - t0) * math.exp(-q)


def _wave(t, z, H, V):
    """The absolute velocity at the height z of a column of height H on a rigid base that moves with _ricker"""
    v, k = 0.0, 0
    while 2 * k * H + z <= V * t:
        v += (-1) ** k * (_ricker(t - (2 * k * H + z) / V)[1] + _ricker(t - (2 * (k + 1) * H - z) / V)[1])
        k += 1
    return v


def _elastic_column(ops, cells, wave, drv):
    """The relative L2 error of the top particle's velocity over the first second. One cell wide, no gravity, CFL 0.5,
    or 0.25 with the explicit step, whose limit counts the faster wave."""
    H, V, rho, T = 30.0, 200.0, 2000.0, 1.0
    h = H / cells
    axis = {"compression": 1, "shear": 0}[wave]
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, rho * V * V * (2.0 if wave == "shear" else 1.0), 0.0)
    ops.mpm("grid", 1, "-origin", -h, 0.0, "-h", h, "-cells", 3, cells + 1)
    _mode(ops, drv)
    ops.mpm("body", 1, "box", 0.0, 0.0, h, H, "-ppc", 2, "-mat", 1, "-rho", rho)
    ops.mpm("fix", "ymin", "xy")
    # the sides hold the component across the shaking: the normal one in compression, the one along the column in shear
    held = (0.0, "free") if wave == "compression" else ("free", 0.0)
    for name, lo, hi in (("left", -1.1, 0.1), ("right", 0.9, 2.1)):
        ops.mpm("gridvel", name, "box", lo * h, 0.0, hi * h, H + h, "v", *held)
    dt = (0.25 if drv == "explicit" else 0.5) * h / V
    n = int(round(T / dt))
    _series(ops, 21, [_ricker(k * dt)[0] for k in range(n + 2)], dt)
    ops.mpm("baseAcceleration", "xy"[axis], 21)
    if drv == "mfImplicit":
        ops.mpm("solver", "matrixFree", "-tol", 1.0e-7, "-newmark", 0.5, 0.25)
    y = _column(ops, "x", 1)
    top = max(range(len(y)), key=y.__getitem__)
    num = den = 0.0
    for k in range(1, n + 1):
        ops.mpm("analyze", 1, dt)
        got = _column(ops, "v", axis)[top] + _info(ops)[1][axis]
        want = _wave(k * dt, y[top], H, V)
        num += (got - want) ** 2
        den += want ** 2
    return math.sqrt(num / den)


@pytest.mark.parametrize("cells,most", [(16, 0.03), (30, 0.01)])
@pytest.mark.parametrize("wave", ["compression", "shear"])
def test_a5_an_elastic_column_answers_as_the_closed_form(ops, wave, cells, most):
    """The velocity of the particle plus the one of the base against the sum of the waves that go up and down."""
    assert _elastic_column(ops, cells, wave, "mfImplicit") <= most


@pytest.mark.parametrize("wave", ["compression", "shear"])
def test_a5_the_same_column_in_the_explicit_mode(ops, wave):
    assert _elastic_column(ops, 30, wave, "explicit") <= 0.01


# --------------------------------------------------------------------------- #
#  A6, A7: the clock                                                          #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("scheme,alpha", [(("HHT", 0.9), 0.9), (("GeneralizedAlpha", 0.9, 0.8), 0.8)], ids=lambda q: str(q))
def test_a6_an_alpha_scheme_solves_at_its_time_and_reports_at_the_committed_one(ops, scheme, alpha):
    """HHT balances forces at t + 0.9 dt, and GeneralizedAlpha at its second number, so the loop must give gravity the
    record's value there. `mpm info` still speaks of the committed time, and the base velocity comes from the values at
    those times."""
    dt, a, ends = DT["implicit"], _record(), []
    for by in ("command", "loop"):
        _build(ops, "implicit")
        ops.mpm("gravity", 0.0, -9.81)
        _analysis(ops, "implicit")
        ops.wipeAnalysis()
        ops.constraints("Transformation")
        ops.numberer("RCM")
        ops.system("UmfPack")
        ops.test("NormUnbalance", 1.0e-8, 40)
        ops.algorithm("Newton")
        ops.integrator(*scheme)
        ops.analysis("Transient")
        if by == "command":
            _series(ops, 21, a, dt)
            ops.mpm("baseAcceleration", "x", 21)
        vel = 0.0
        for k in range(1, N + 1):
            if by == "loop":
                ops.mpm("gravity", -((1.0 - alpha) * a[k - 1] + alpha * a[k]), -9.81)
            ops.mpm("analyze", 1, dt)
            vel += 0.5 * dt * (a[k - 1] + a[k])
            if by == "command":
                assert _info(ops) == ([a[k], 0.0], [vel, 0.0]), k
        ends.append(_state(ops))
    assert _worst(*ends) <= 1e-9


@pytest.mark.parametrize("drv", SHAKEN)
def test_a7_start_shifts_the_record(ops, drv):
    """-start 2.0 is the record with 2 s of silence in front: before its start the base is still. -factor scales it."""
    dt, a, ends = DT[drv], _record(), []
    pad = int(2.0 / dt)
    a[0] = 1.25                                          # felt at t = 2.0 and not a step earlier
    for shift in (True, False):
        _build(ops, drv)
        ops.mpm("gravity", 0.0, -9.81)
        ops.setTime(2.0 - 4 * dt)
        _analysis(ops, drv)
        if shift:
            _series(ops, 21, a, dt)
            ops.mpm("baseAcceleration", "x", 21, "-start", 2.0, "-factor", -0.5)
        else:
            _series(ops, 21, [0.0] * pad + [-0.5 * q for q in a], dt)
            ops.mpm("baseAcceleration", "x", 21)
        seen = []
        for _ in range(N):
            ops.mpm("analyze", 1, dt)
            seen.append(_info(ops))
        ends.append((_state(ops), seen))
        assert [s[0][0] for s in seen[:5]] == [0.0, 0.0, 0.0, -0.625, -0.5 * a[1]]
    assert ends[0] == ends[1]


@pytest.mark.parametrize("drv,dt,start", [("implicit", 0.01, 0.1), ("mfImplicit", 0.01, 0.1), ("explicit", 0.0025, 0.025),
                                          ("explicit", 0.001, 2.0)])
def test_a7_a_clock_that_ends_a_round_off_short_of_the_start(ops, drv, dt, start):
    """The time is a sum of steps, and these sums end below `-start`. The record begins there all the same, with its value
    at 0: a Path has none before."""
    _model(ops)
    _mode(ops, drv)
    ops.mpm("body", 1, "box", 0.5, 0.25, 1.5, 0.75, "-ppc", 2, "-mat", 1, "-rho", RHO)
    _analysis(ops, drv)
    _series(ops, 21, [2.0, 2.0], 1.0)
    ops.mpm("baseAcceleration", "x", 21, "-start", start)
    ops.mpm("analyze", round(start / dt) - 1, dt)
    assert _info(ops) == ([0.0, 0.0], [0.0, 0.0])
    text = _runs(ops, 1, dt)
    assert 0.0 < start - ops.getTime() < 1e-12, "the sum does not fall short: another deck is needed"
    assert _info(ops)[0] == [2.0, 0.0] and _info(ops)[1][0] == pytest.approx(dt, rel=1e-9)
    text += _runs(ops, 5, dt)
    assert "is read from its time" not in text, text
    assert _info(ops)[1][0] == pytest.approx(11.0 * dt, rel=1e-9)
    v = _column(ops, "v", 0)                             # the explicit step takes the whole load of its end
    assert sum(v) / len(v) == pytest.approx(-(12.0 if drv == "explicit" else 11.0) * dt, rel=1e-6)
    ops.setTime(start - 1.0e-6)                          # that is before the start
    assert _info(ops)[0] == [0.0, 0.0]


@pytest.mark.parametrize("drv", ["explicit", "implicit"])
def test_a7_nothing_shakes_before_the_start(ops, drv):
    """A series that is not zero at negative times, such as Constant, must not act before -start."""
    dt = DT[drv]
    _build(ops, drv)
    ops.mpm("gravity", 0.0, 0.0)
    ops.mpm("baseAcceleration", "x", 8, "-start", 3 * dt)
    _analysis(ops, drv)
    for k, (acc, vel) in enumerate([(0.0, 0.0), (0.0, 0.0), (1.0, 0.5 * dt), (1.0, 1.5 * dt)], 1):
        ops.mpm("analyze", 1, dt)
        assert _info(ops) == ([acc, 0.0], [vel, 0.0]), k
        assert (max(map(abs, _l(ops.mpm("particleData", "v")))) > 1e-9) == (k >= 3), k


def test_a7_the_row_of_an_axis_is_replaced_and_removed(ops):
    """The second row for x replaces the first one; `off` ends the shaking and the base keeps its velocity."""
    dt = DT["explicit"]
    _build(ops, "explicit")
    ops.mpm("baseAcceleration", "x", 8, "-factor", 3.0)
    ops.mpm("baseAcceleration", "y", 8, "-factor", 1.0)
    ops.mpm("baseAcceleration", "x", 8, "-factor", 2.0)
    ops.mpm("analyze", 4, dt)
    assert _info(ops) == ([2.0, 1.0], [8.0 * dt, 4.0 * dt])
    ops.mpm("baseAcceleration", "x", 8, "-start", 1.0)   # not begun yet: nothing of the older row is left
    assert _info(ops)[0] == [0.0, 1.0]
    ops.mpm("baseAcceleration", "off")
    assert _info(ops) == ([0.0, 0.0], [8.0 * dt, 4.0 * dt])
    ops.mpm("analyze", 4, dt)
    assert _info(ops) == ([0.0, 0.0], [8.0 * dt, 4.0 * dt])


# --------------------------------------------------------------------------- #
#  A8: the pore fluid with a body force of its own                            #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("drv", ["routeS", "implicit"])
def test_a8_the_record_drives_the_pore_fluid(ops, drv):
    """`mpm twoPhase -fluidBody` replaces gravity for the fluid, not the record: a constant record is the same as gravity
    and fluid body force that are both smaller by a. The factor of `mpm timeSeries` is 1 here."""
    a, ends = 1.5, []
    for record, give in ((True, 0.0), (False, a), (False, 0.0)):
        _build(ops, drv, two=drv == "implicit")
        ops.mpm("twoPhase", 1, *TWO_PHASE, "-fluidBody", 0.5 - give, -9.81)
        ops.mpm("gravity", 0.0 - give, -9.81)
        if record:
            ops.mpm("baseAcceleration", "x", 8, "-factor", a)
        _analysis(ops, drv)
        ops.mpm("analyze", N, DT[drv])
        ends.append(_state(ops))
    command, by_hand, still = ends
    assert _worst(command, by_hand) <= 1e-9
    assert max(abs(p - q) for p, q in zip(command["p"], still["p"])) > 1.0


# --------------------------------------------------------------------------- #
#  A9: Newmark's sliding block                                                #
# --------------------------------------------------------------------------- #

def test_a9_a_block_slides_on_a_shaken_wall(ops):
    """The base accelerates at 0.6 g for 0.2 s under a block with mu = 0.3: the block stays behind by
    (a - mu g) T^2 a / (2 mu g)."""
    g, mu, a, T, dt = 9.81, 0.3, 0.6 * 9.81, 0.2, 2.5e-4
    _model(ops, cells=(12, 4))
    ops.nDMaterial("ElasticIsotropic", 3, 100.0 * E, NU)       # stiff: its own period is 1/20 of the pulse
    ops.mpm("body", 1, "box", 1.25, 0.0, 2.25, 0.5, "-ppc", 2, "-mat", 3, "-rho", RHO)
    ops.mpm("stress", 1, "geostatic", 0.5, RHO, g, NU / (1.0 - NU))
    ops.mpm("wall", "ymin", mu)
    ops.mpm("gravity", 0.0, -g)
    ops.timeSeries("Rectangular", 21, 0.0, T)
    ops.mpm("baseAcceleration", "x", 21, "-factor", a)
    x0 = _column(ops, "x", 0)
    ops.mpm("analyze", int(round(0.6 / dt)), dt)
    x = _column(ops, "x", 0)
    slid = sum(p - q for p, q in zip(x, x0)) / len(x)
    want = -(a - mu * g) * T * T * a / (2.0 * mu * g)
    assert abs(slid / want - 1.0) <= 0.02, (slid, want)
    assert abs(sum(_column(ops, "v", 0)) / len(x)) <= 0.01 * a * T    # it has come to rest


# --------------------------------------------------------------------------- #
#  A10 in part: `mpm reset`                                                   #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("drv", ["explicit", "mfImplicit", "implicit"])
def test_a10_reset_keeps_the_rows_and_stops_the_base(ops, drv):
    """As gravity and the series, the rows outlive `mpm reset`; the base starts from rest, and the run repeats itself."""
    _build(ops, drv)
    ops.mpm("gravity", 0.0, -9.81)
    _series(ops, 21, _record(), DT[drv])
    ops.mpm("baseAcceleration", "x", 21)
    _analysis(ops, drv)
    ends = []
    for _ in range(2):
        ops.mpm("analyze", N, DT[drv])
        ends.append((_state(ops), _info(ops)))
        assert ends[-1][1][1][0] != 0.0
        ops.mpm("reset")
        ops.setTime(0.0)
        assert _info(ops) == ([_record()[0], 0.0], [0.0, 0.0])
    assert ends[0] == ends[1]


# --------------------------------------------------------------------------- #
#  A12: what the engine says                                                  #
# --------------------------------------------------------------------------- #

def _shaken(ops, drv, axis="x", **deck):
    _build(ops, drv, **deck)
    ops.mpm("baseAcceleration", axis, 8)


def _runs(ops, n, dt):
    err, text = _try(lambda: ops.mpm("analyze", n, dt))
    assert err is None, text
    return text


@pytest.mark.parametrize("drv", STATIC)
def test_a12_quasistatic_refuses_the_record(ops, drv):
    _shaken(ops, drv)
    _analysis(ops, drv)
    _refuses(ops, lambda: ops.mpm("analyze", *STEP[drv]),
             "`mpm baseAcceleration` has no meaning in mode quasiStatic: its pseudo time would run through the record."
             " For a pseudo-static force use `mpm gravity`")
    ops.mpm("baseAcceleration", "off")
    _runs(ops, *STEP[drv])


FE = "`mpm baseAcceleration` acts on the particles only; the FE nodes would not be shaken"


@pytest.mark.parametrize("what", ["seam", "node"])
def test_a12_fe_nodes_are_not_shaken(ops, what):
    _shaken(ops, "implicit")
    ops.node(100, 1.0, 0.5)
    if what == "seam":
        ops.fix(100, 1, 1)
        ops.mpm("seam", "s", "-nodes", 100)
    else:
        ops.fix(100, 1, 0)
        ops.mass(100, 1.0, 1.0)
    _analysis(ops, "implicit")
    _refuses(ops, lambda: ops.mpm("analyze", *STEP["implicit"]), FE,
             "seam row 's'" if what == "seam" else "node 100 dof 2")


@pytest.mark.parametrize("drv", ["routeS", "implicit"])
def test_a12_two_phase_on_a_bspline_basis_is_refused(ops, drv):
    """The image pressure of an impervious face is kept per unit load factor, so it cannot follow the record."""
    _shaken(ops, drv, basis="bspline2", two=drv == "implicit")
    ops.mpm("gravity", 0.0, 0.0)
    ops.mpm("pfix", "ymin", 0.0)
    ops.mpm("pfix", "xmin", 0.0)
    _analysis(ops, drv)
    _refuses(ops, lambda: ops.mpm("analyze", *STEP[drv]),
             "`mpm baseAcceleration`: the image pressure of a B-spline face does not follow the base motion; use gimp or"
             " linear")
    ops.mpm("baseAcceleration", "off")
    _runs(ops, *STEP[drv])


@pytest.mark.parametrize("drv", ["explicit", "implicit", "mfImplicit"])
def test_a12_a_ground_motion_pattern_names_the_command(ops, drv):
    _build(ops, drv)
    ops.pattern("UniformExcitation", 9, 1, "-accel", 8)
    _analysis(ops, drv)
    _refuses(ops, lambda: ops.mpm("analyze", *STEP[drv]), "UniformExcitation",
             "use `mpm baseAcceleration <x|y|z> <tsTag>`")


@pytest.mark.parametrize("drv", ["implicit", "quasiStatic"])
def test_a12_beside_finite_elements_it_names_the_pattern_that_works(ops, drv):
    """`mpm baseAcceleration` is refused there, so that advice would lead from one refusal to the next."""
    _build(ops, drv)
    ops.node(100, 0.6, 0.6)
    ops.fix(100, 1, 1)
    ops.mpm("seam", "s", "-nodes", 100)
    ops.pattern("UniformExcitation", 9, 1, "-accel", 8)
    _analysis(ops, drv)
    text = _refuses(ops, lambda: ops.mpm("analyze", *STEP[drv]), "`pattern UniformExcitation 9` does not act on the particles",
                    "beside finite elements use `pattern H5DRM`, which needs a tie row of `mpm seam` in mode implicit with the"
                    " assembled solver")
    assert "use `mpm baseAcceleration" not in text, text


@pytest.mark.parametrize("args,says", [
    (("z", 8), "axis"), (("xy", 8), "axis"), ((1, 8), "axis"), (("x", 99), "no time series 99"), (("x",), "baseAcceleration"),
    (("x", 8, "-factor"), "-factor needs a finite number"), (("x", 8, "-factor", float("nan")), "-factor needs a finite number"),
    (("x", 8, "-start", float("inf")), "-start needs a finite number"), (("x", 8, "-scale", 2.0), "-scale"),
    (("x", 8, 2.0), "baseAcceleration"), (("off", "x"), "off takes nothing else"), ((), "baseAcceleration")])
def test_a12_a_bad_command_changes_nothing(ops, args, says):
    """Also the row that is there already stays: `-factor 3` still shakes the model afterwards."""
    _build(ops, "explicit")
    ops.mpm("baseAcceleration", "x", 8, "-factor", 3.0)
    ops.mpm("analyze", 1, DT["explicit"])
    text = _refuses(ops, lambda: ops.mpm("baseAcceleration", *args), says)
    assert "baseAcceleration" in text
    assert _info(ops)[0] == [3.0, 0.0]


# A 2D block on a fixed base with nothing at its sides, unless `side` fixes xmin or a wall is given: (face, mu)
def _block(ops, drv, side=None, base="xy", g=(0.0, -9.81), at=0.5, cells=(8, 4), wall=None):
    _model(ops, cells=cells)
    _mode(ops, drv)
    ops.mpm("body", 1, "box", at, 0.0, at + 1.0, 0.5, "-ppc", 2, "-mat", 1, "-rho", RHO)
    if base:
        ops.mpm("fix", "ymin", base)
    if side:
        ops.mpm("fix", "xmin", side)
    if wall:
        ops.mpm("wall", *wall)
    ops.mpm("gravity", *g)
    ops.mpm("baseAcceleration", "x", 8)
    _analysis(ops, drv)


@pytest.mark.parametrize("drv", ["explicit", "implicit", "mfImplicit"])
def test_a12_a_fixed_base_with_free_sides_reads_a_within_record(ops, drv):
    """One line that is no WARNING, once: the first call says it, the second one is silent, a new epoch says it again."""
    _block(ops, drv)
    text = _runs(ops, 2, STEP[drv][1])
    assert text.count("mpm baseAcceleration x: " + WITHIN) == 1, text
    assert _named(text, "baseAcceleration|record on x|component x|direction x", "WARNING") == [], text
    assert "baseAcceleration" not in _runs(ops, 2, STEP[drv][1])
    ops.mpm("reset")
    ops.setTime(0.0)
    assert _runs(ops, 1, STEP[drv][1]).count(WITHIN) == 1


@pytest.mark.parametrize("deck,line", [
    ({"base": "y", "side": "x"}, CANNOT),                             # a side is not the base
    ({"g": (0.0, 0.0)}, CANNOT),                                      # no gravity, no base
    ({"g": (0.0, 9.81)}, CANNOT),                                     # hangs from ymax, which fixes nothing
    ({"g": (3.0, -9.81)}, WITHIN),                                    # a slope: the larger component decides
    ({"base": None, "wall": ("ymin", 0.3)}, WALL % "ymin"),           # friction holds x
    ({"base": None, "wall": ("ymin", 0.0)}, CANNOT),                  # no friction, and x runs along it
    ({"base": None, "wall": ("xmin", 0.0), "g": (-9.81, 0.0)}, WALL % "xmin"),        # x runs into it
    ({"base": "y", "wall": ("xmin", 0.3)}, CANNOT)])                  # a wall at a side is not the base either
def test_a12_only_the_base_decides_how_the_record_is_read(ops, deck, line):
    _block(ops, "explicit", **deck)
    assert ("mpm baseAcceleration x: " + line) in _runs(ops, 1, 1.0e-3)


@pytest.mark.parametrize("drv", ["explicit", "implicit", "mfImplicit"])
def test_a12_nothing_holds_the_shaken_component(ops, drv):
    says = "nothing holds component x: the model falls as a rigid body relative to the base"
    _block(ops, drv, base="y")
    text = _runs(ops, 1, STEP[drv][1])
    assert len(_named(text, re.escape(says), "WARNING")) == 1, text
    assert says not in _runs(ops, 1, STEP[drv][1])


def test_a12_what_holds_the_shaken_component(ops):
    """Friction on the floor, a wall across the shaking, or a gridvel row that prescribes it; not a gridvel row that leaves
    it free, nor a wall without friction along it."""
    def deck(give):
        _block(ops, "explicit", base=None)
        give()
        return "nothing holds component x" in _runs(ops, 1, 1.0e-3)

    floor = ("box", 0.4, -0.1, 1.6, 0.1, "v")
    assert not deck(lambda: ops.mpm("wall", "ymin", 0.3))
    assert not deck(lambda: (ops.mpm("wall", "ymin", 0.0), ops.mpm("wall", "xmin", 0.0)))
    assert not deck(lambda: ops.mpm("gridvel", "g", *floor, 0.0, 0.0))
    assert deck(lambda: ops.mpm("gridvel", "g", *floor, "free", 0.0))
    assert deck(lambda: ops.mpm("wall", "ymin", 0.0))


def test_a12_a_gridvel_that_moves_the_shaken_component(ops):
    says = "gridvel 'g' moves x and so does mpm baseAcceleration: its velocity is relative to the moving base"
    box = ("gridvel", "g", "box", 0.4, 0.4, 1.6, 0.6)
    for row, hit in ((("v", 0.1, "free"), 1), (("v", 0.0, "free"), 0), (("v", "free", -0.1), 0),
                     (("affine", 0.0, 0.1, 0.0, 0.0), 1), (("affine", 0.0, 0.0, 0.0, 0.1), 0)):
        _block(ops, "explicit")
        ops.mpm(*box, *row)
        text = _runs(ops, 2, 1.0e-3)
        assert len(_named(text, re.escape(says), "WARNING")) == hit, (row, text)


def test_a12_a_side_that_holds_the_shaking_direction(ops):
    """A side, not the base: gravity along x makes xmin the base, and then ymin is the side. It moves with the base, which is
    what a rigid box does: the message has to leave that open."""
    says = (" holds the shaking direction x, so it moves with the base: right for a rigid box. If the soil goes on beyond it,"
            " the motion near it is wrong")
    for deck, hit in (({"side": "x"}, 1), ({"side": "y"}, 0), ({}, 0), ({"side": "x", "g": (-9.81, 0.0)}, 0),
                      ({"wall": ("xmin", 0.0)}, 1), ({"wall": ("xmin", 0.3)}, 1), ({"wall": ("ymax", 0.3)}, 0),
                      ({"wall": ("xmin", 0.0), "g": (-9.81, 0.0)}, 0)):
        _block(ops, "explicit", **deck)
        text = _runs(ops, 2, 1.0e-3)
        assert len(_named(text, re.escape("xmin" + says), "WARNING")) == hit, (deck, text)


Z, Y = (0.0, 0.0, -9.81), (0.0, -9.81, 0.0)
SIDE = "%s holds the shaking direction %s, so it moves with the base"
MOVES = "gridvel 'g' moves %s and so does mpm baseAcceleration"


@pytest.mark.parametrize("g,fixes,shear,within,warns", [
    (Z, [("zmin", "xyz")], None, [("x", "zmin"), ("y", "zmin")], []),
    (Z, [("zmin", "xyz"), ("ymax", "y")], None, [("x", "zmin"), ("y", "zmin")], [SIDE % ("ymax", "y")]),
    (Y, [("ymin", "xyz")], None, [("x", "ymin"), ("y", "ymin")], []),
    (Z, [("zmin", "xyz")], (0, 2), [("x", "zmin"), ("y", "zmin")], [MOVES % "x"]),
    (Z, [("zmin", "xyz")], (2, 0), [("x", "zmin"), ("y", "zmin")], []),
    (Z, [("zmin", "yz")], None, [("y", "zmin")], ["nothing holds component x: the model falls as a rigid body"])])
def test_a12_the_same_in_3d(ops, g, fixes, shear, within, warns):
    """Rows on x and y. The base is the face that gravity points to, and every message names its own axis. shear: the one
    entry of the matrix of a `gridvel affine`, row and column."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("ElasticIsotropic", 1, 2.0e6, 0.25)
    ops.timeSeries("Constant", 8)
    ops.mpm("grid", 1, "-origin", -0.5, -0.5, 0.0, "-h", HC, "-cells", 6, 6, 4)
    ops.mpm("body", 1, "box", 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, "-ppc", 2, "-mat", 1, "-rho", RHO)
    for f in fixes:
        ops.mpm("fix", *f)
    if shear:
        L = [0.0] * 9
        L[3 * shear[0] + shear[1]] = 0.1
        ops.mpm("gridvel", "g", "box", -0.1, -0.1, 0.4, 0.6, 0.6, 0.6, "affine", *L)
    ops.mpm("gravity", *g)
    ops.mpm("baseAcceleration", "x", 8)
    ops.mpm("baseAcceleration", "y", 8)
    text = _runs(ops, 2, 1.0e-3)
    lines = [ln.strip() for ln in text.splitlines() if ln.strip().startswith("mpm baseAcceleration ")]
    want = {"mpm baseAcceleration %s: %s, because %s fixes %s" % (a, WITHIN.split(", because")[0], f, a) for a, f in within}
    assert want <= set(lines) and len(lines) == 2, text
    assert text.count("cannot tell whether") == 2 - len(within), text
    said = _named(text, r"holds the shaking direction|gridvel 'g' moves|nothing holds component", "WARNING")
    assert len(said) == len(warns) and all(any(w in s for s in said) for w in warns), text


def test_a12_a_record_that_is_entered_late(ops):
    """t = 3 dt at the row's first step. -start removes the warning, a row given again brings it back."""
    dt, says = 2.0 ** -10, "at t = %.4g the series on x is read from its time %.4g on. If the record begins at 0 of its" \
                           " series, give -start <t>; if the series has a start time of its own, this is right"
    for start, hit in ((None, 1), (3 * dt, 0), (4 * dt, 0), (dt, 1)):
        _build(ops, "explicit")
        ops.mpm("analyze", 3, dt)
        given = () if start is None else ("-start", start)
        ops.mpm("baseAcceleration", "x", 8, *given)
        text = _runs(ops, 1, dt)
        assert len(_named(text, re.escape(says % (3 * dt, 3 * dt - (start or 0.0))), "WARNING")) == hit, (start, text)
        assert "is read from its time" not in _runs(ops, 2, dt)
        ops.mpm("baseAcceleration", "x", 8)
        assert len(_named(_runs(ops, 1, dt), re.escape(says % (6 * dt, 6 * dt)), "WARNING")) == 1


# --------------------------------------------------------------------------- #
#  Classic Tcl                                                                #
# --------------------------------------------------------------------------- #

def test_classic_tcl_gives_the_same_shaken_block(ops, tmp_path):
    exe = _tcl_exe()
    if exe is None:
        pytest.skip("no OpenSees.exe (dist/bin or LADRUNO_TCL_EXE)")
    a, dt = _record(), DT["explicit"]
    out = _run_tcl(exe, [
        "model basic -ndm 2 -ndf 2", "nDMaterial ElasticIsotropic 1 2.0e6 0.25", "timeSeries Constant 8",
        "timeSeries Path 21 -dt %r -values {%s}" % (dt, " ".join(map(repr, a))),
        "mpm grid 1 -origin 0.0 0.0 -h 0.25 -cells 8 4", "mpm body 1 box 0.5 0.0 1.5 0.5 -ppc 2 -mat 1 -rho 1700.0",
        "mpm fix ymin xy", "mpm gravity 0.0 -9.81", "mpm baseAcceleration x 21 -start %r -factor 0.5" % (2 * dt),
        "puts \"BAD [catch {mpm baseAcceleration z 21}] [catch {mpm baseAcceleration x 21 -factr 2.0}]\"",
        "mpm analyze %d %r" % (N, dt), "set tcl_precision 17", "puts \"V [mpm particleData v]\"",
        "puts \"I [mpm info baseAcceleration]\"", "mpm baseAcceleration off", "puts \"OFF [mpm info baseAcceleration]\""],
        tmp_path)
    said = {ln.split()[0]: ln.split()[1:] for ln in out.splitlines() if ln[:4] in ("BAD ", "OFF ") or ln[:2] in ("V ", "I ")}
    _block(ops, "explicit")
    _series(ops, 21, a, dt)
    ops.mpm("baseAcceleration", "x", 21, "-start", 2 * dt, "-factor", 0.5)
    ops.mpm("analyze", N, dt)
    (acc, vel), v = _info(ops), _l(ops.mpm("particleData", "v"))
    assert acc[0] == 0.5 * a[N - 2] and vel[0] != 0.0
    assert said["BAD"] == ["1", "1"], out
    got = [float(q) for q in said["V"]]
    assert len(got) == len(v) and max(abs(p - q) for p, q in zip(got, v)) <= 1e-5 * max(map(abs, v))
    assert [float(q) for q in said["I"]] == pytest.approx(acc + vel, rel=1e-5)
    assert [float(q) for q in said["OFF"]] == pytest.approx([0.0, 0.0] + vel, rel=1e-5)
