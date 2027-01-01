"""VariableTransient and PFEM end when a step keeps failing (#1673).

After a failed step VariableTransient took the next step from Jd / (iterations of the convergence test). When
the element failed, or Jd was not below the iteration limit, that factor was 1 or more, the step did not get
shorter, dtMin was never reached and analyze() repeated the step without end. PFEM did the same with a ratio
of 1 or more, and with dtmin 0.

Every analysis runs in a child with a time limit and an output limit, because the endless loop also printed
without end.

Oracles: the moment a cantilever needs against the moment its hinge has; the number of halvings between dt and
dtMin; a Runge-Kutta solution of the Bouc-Wen oscillator (for eta = 2, beta = gamma = 1/2 the material is
dz/de = (1 - z^2)/ey while it loads); the closed form of the linear oscillator.
"""
import math
import os
import subprocess
import threading
from pathlib import Path

import pytest

from _testbed import ops                                  # noqa: F401  pinned_child() pins this engine
from _testbed.subprocess_run import pinned_child

pytestmark = [pytest.mark.zone_a]

REPO = Path(__file__).resolve().parents[1]
LOST = "did not find the hysteretic evolution parameter"  # one line for each step the material fails


def _tcl_exe():
    exe = os.environ.get("LADRUNO_TCL_EXE")
    if exe:
        return exe if Path(exe).exists() else None
    name = "OpenSees.exe" if os.name == "nt" else "OpenSees"
    for cand in (REPO / "dist" / "bin" / name, REPO / "build" / "Release" / name):
        if cand.exists():
            return str(cand)
    return None


TCL_EXE = _tcl_exe()
ENGINES = ["python", pytest.param("tcl", marks=pytest.mark.skipif(
    TCL_EXE is None, reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)"))]


def _run(engine, lines, tmp_path, limit=5_000_000, seconds=90):
    """Run command lines in a child; the values of each `print`, and all its output."""
    if engine == "python":
        body = ["from _testbed import ops"]
        for name, *args in lines:
            call = f"ops.{name}({', '.join(map(_literal, args))})"
            body.append(f"print('RES', repr({call}), flush=True)" if name in PRINTED else call)
        argv, env = pinned_child(["-u", "-c", "\n".join(body + ["print('DONE', flush=True)"])],
                                 dict(os.environ, LADRUNO_OPENSEES_QUIET="1"))
    else:
        body = []
        for name, *args in lines:
            call = " ".join([name, *map(str, args)])
            body.append(f'puts "RES [{call}]"; flush stdout' if name in PRINTED else call)
        deck = tmp_path / "deck.tcl"
        deck.write_text("\n".join(body + ['puts "DONE"', "flush stdout", "exit 0"]), encoding="utf-8")
        argv, env = [TCL_EXE, str(deck)], dict(os.environ, LADRUNO_OPENSEES_QUIET="1")
    proc = subprocess.Popen(argv, env=env, cwd=str(tmp_path), stdin=subprocess.DEVNULL,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    timer = threading.Timer(seconds, proc.kill)
    timer.start()
    try:
        out = proc.stdout.read(limit).decode("utf-8", "replace")
    finally:
        timer.cancel()
        proc.kill()
        proc.stdout.close()
        proc.wait()
    assert "DONE" in out, f"the analysis did not end ({len(out)} characters read): {out[-1500:]}"
    return [float(s.split("RES", 1)[1]) for s in out.splitlines() if "RES " in s], out


PRINTED = ("analyze", "getTime", "nodeDisp", "sensNodeDisp")
NO_PROGRESS = "shorter steps make no progress"


def _literal(a):
    return f"float('{a!r}')" if isinstance(a, float) else repr(a)


def _options(test=(1.0e-8, 30), algorithm="Newton", integrator=("Newmark", 0.5, 0.25)):
    return [("constraints", "Plain"), ("numberer", "Plain"), ("system", "FullGeneral"),
            ("test", "NormUnbalance", *test, 0), ("algorithm", algorithm), ("integrator", *integrator)]


VARIABLE = [("analysis", "VariableTransient", "-noWarnings")]

# --------------------------------------------------------------------------
# an element that cannot carry its load
# --------------------------------------------------------------------------
LENGTH, EI, KY, W = 3.0, 2.0e8, 0.002, 1.0e9


def _beam(integrator=("Newmark", 0.5, 0.25)):
    assert W * LENGTH ** 2 / 2 > 1000 * EI * KY           # the load on the member needs 1000 hinges
    return [("model", "basic", "-ndm", 2, "-ndf", 3), ("node", 1, 0.0, 0.0), ("node", 2, LENGTH, 0.0),
            ("fix", 1, 1, 1, 1), ("mass", 2, 1.0, 1.0, 1.0), ("geomTransf", "Linear", 1),
            ("uniaxialMaterial", "ElasticPP", 1, EI, KY), ("uniaxialMaterial", "Elastic", 2, 1.0e6),
            ("section", "Aggregator", 1, 1, "Mz", 2, "P"), ("beamIntegration", "Lobatto", 1, 1, 5),
            ("element", "forceBeamColumn", 1, 1, 2, 1, 1), ("timeSeries", "Constant", 1),
            *_options((1.0e-6, 30), integrator=integrator)]


def _pattern(engine, tag, load):
    if engine == "tcl":
        return [("pattern", "Plain", tag, 1, "{ " + " ".join(map(str, load)) + " }")]
    return [("pattern", "Plain", tag, 1), load]


OVERLOAD = ("eleLoad", "-ele", 1, "-type", "-beamUniform", -W, 0.0)
STATE = [("getTime",), ("nodeDisp", 2, 2)]


@pytest.mark.parametrize("jd", [1, 10])
@pytest.mark.parametrize("engine", ENGINES)
def test_a_member_past_its_capacity(engine, jd, tmp_path):
    """An error, nothing committed, and the analysis goes on once the load is gone."""
    step = ("analyze", 2, 1.0e-3, 1.0e-4, 1.0e-3, jd)
    got, _ = _run(engine, [*_beam(), *VARIABLE, *_pattern(engine, 1, ("load", 2, 0.0, 1.0, 0.0)), step, *STATE,
                           *_pattern(engine, 2, OVERLOAD), step, *STATE,
                           ("remove", "loadPattern", 2), step, *STATE], tmp_path)
    calm, _ = _run(engine, [*_beam(), *VARIABLE, *_pattern(engine, 1, ("load", 2, 0.0, 1.0, 0.0)), step, *STATE,
                            step, *STATE], tmp_path)
    (r1, t1, u1), (r2, t2, u2), (r3, t3, u3) = got[:3], got[3:6], got[6:]
    assert r1 == 0 and r3 == 0
    assert r2 in (-2, -3)                                 # what Transient returns when a step fails
    assert (t2, u2) == (t1, u1)
    assert t3 == pytest.approx(4.0e-3, rel=1e-9)
    # the failed step leaves nothing behind (#1697): the same as without the overload
    (_, _, v1), (_, _, v3) = calm[:3], calm[3:]
    assert u1 == v1 > 0.0
    assert u3 == pytest.approx(v3, rel=1e-9)


# --------------------------------------------------------------------------
# how many attempts
# --------------------------------------------------------------------------
def _oscillator(engine, iterations, tol=1.0e-6, amplitude=1.5, mass=1.0, series=("Trig", 1, 0.0, 100.0, 1.0), **options):
    """A mass on a Bouc-Wen spring of force z and stiffness 100: yield displacement 0.01."""
    return [("model", "basic", "-ndm", 1, "-ndf", 1), ("node", 1, 0.0), ("node", 2, 0.0), ("fix", 1, 1),
            ("mass", 2, mass),
            ("uniaxialMaterial", "BoucWenOriginal", 1, 100.0, 1.0, 0.0, 0.0, 1.0, 2.0, 0.5, 0.5, tol, iterations),
            ("element", "zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1),
            ("timeSeries", *series), *_options(**options),
            *_pattern(engine, 1, ("load", 2, amplitude))]


ROUND_OFF = 55                                            # attempts before a step adds nothing to the time


@pytest.mark.parametrize("dt, dt_min, dt_max, jd, most", [
    (1.0e-3, 1.0e-4, 1.0e-3, 1, 5),                       # 1, 1/2, 1/4, 1/8, 1/10
    (1.0e-3, 1.0e-4, 1.0e-3, 10, 5),
    (1.0e-3, 1.0e-4, 1.0e-3, 100000, 5),
    (1.0e-3, 1.0e-4, 1.0e-3, 0, 2),                       # Jd 0 goes to dtMin at once
    (1.0e-3, 1.0e-4, 1.0e-3, -3, 2),
    (1.0e-2, 1.0e-4, 1.0e-3, 10, 6),                      # starts above dtMax
    (1.0e-3, 1.0e-2, 1.0e-3, 10, 1),                      # starts below dtMin
    (1.0e-3, 1.0e-3, 1.0e-4, 10, 1),
    (1.0e-3, 1.0e-4, 0.0, 10, 2),
    (1.0e-3, 1.0e-4, math.nan, 10, 5),
    (1.0e-3, math.nan, 1.0e-3, 10, 1),
    (1.0e-3, 1.0e-17, 1.0e-3, 0, 1),                      # the step after it would be dtMin - DBL_EPSILON
    (1.0e-3, 1.0e-17, 1.0e-3, 10, ROUND_OFF),
    (1.0e-3, 0.0, 1.0e-3, 10, ROUND_OFF),
    (1.0e-3, -1.0, 1.0e-3, 10, ROUND_OFF),
])
def test_the_step_gets_shorter_until_dt_min(dt, dt_min, dt_max, jd, most, tmp_path):
    """The material finds no state in one iteration, whatever the step."""
    got, out = _run("python", [*_oscillator("python", 1), *VARIABLE, ("analyze", 2, dt, dt_min, dt_max, jd),
                               ("getTime",), ("nodeDisp", 2, 1)], tmp_path)
    assert got[0] in (-2, -3)
    assert got[1:] == [0.0, 0.0]
    assert (1 if most == 1 else 2 if most < ROUND_OFF else 20) <= out.count(LOST) + (dt_max == 0.0) <= most


@pytest.mark.parametrize("engine", ENGINES)
def test_an_iteration_limit_below_jd(engine, tmp_path):
    """Nothing fails but the convergence test, after 5 iterations of a tolerance that cannot be met."""
    got, out = _run(engine, [*_oscillator(engine, 25, test=(1.0e-300, 5)), *VARIABLE,
                             ("analyze", 2, 1.0e-3, 1.0e-4, 1.0e-3, 10), ("getTime",)], tmp_path)
    assert got == [-3, 0.0]
    assert out.count("failed to converge") == 5


def test_a_step_of_zero(tmp_path):
    """The acceleration form of Newmark accepts dt = 0, so this stood still without an error."""
    got, _ = _run("python", [*_oscillator("python", 25, integrator=("Newmark", 0.5, 0.25, "-form", "A")), *VARIABLE,
                             ("analyze", 2, 1.0e-3, 0.0, 0.0, 10), ("getTime",)], tmp_path, seconds=30)
    assert got == [-2, 1.0e-3]


# --------------------------------------------------------------------------
# a dtMin that is no limit
# --------------------------------------------------------------------------
@pytest.mark.parametrize("dt_min", [0.0, 1.0e-15])
@pytest.mark.parametrize("start", [1.0, 100.0, -100.0])
@pytest.mark.parametrize("engine", ENGINES)
def test_a_start_at_a_later_time(engine, start, dt_min, tmp_path):
    """The load is zero at the start: steps that leave the domain time unchanged converge, and dt grew again."""
    # from 1e-3 the halves reach the round-off of the time, 1e-16 or 7e-15, after 43 or 37 of them
    got, out = _run(engine, [*_oscillator(engine, 1, series=("Trig", 1, start, start + 100.0, 1.0)), *VARIABLE,
                             ("setTime", start), ("analyze", 1, 1.0e-3, dt_min, 1.0e-3, 10), ("getTime",),
                             ("nodeDisp", 2, 1)], tmp_path)
    assert got == [-3, start, 0.0]
    assert 30 <= out.count(LOST) <= 45


@pytest.mark.parametrize("engine", ENGINES)
def test_a_step_too_short_to_move_the_model(engine, tmp_path):
    """At u = 10 and v = 1 a step below 1e-15 leaves u as it is and converges, but the time, near 0, does advance."""
    spring = [c for c in _oscillator(engine, 1) if c[0] in ("uniaxialMaterial", "element")]
    got, out = _run(engine, [("model", "basic", "-ndm", 1, "-ndf", 1), ("node", 1, 0.0), ("node", 2, 0.0), ("fix", 1, 1),
                             ("mass", 2, 1.0), ("setNodeDisp", 2, 1, 10.0, "-commit"),
                             ("setNodeVel", 2, 1, 1.0, "-commit"), *spring, *_options(), *VARIABLE,
                             ("analyze", 1, 1.0e-3, 0.0, 1.0e-3, 10), ("getTime",), ("nodeDisp", 2, 1)], tmp_path)
    assert got[0] == -3
    assert 0.0 <= got[1] < 1.0e-9                         # a millionth of the step
    assert got[2] == pytest.approx(10.0, abs=1.0e-9)
    assert NO_PROGRESS in out and out.count(LOST) <= 1000


@pytest.mark.parametrize("dt_min", [1.0e-17, 2.0e-16])
@pytest.mark.parametrize("engine", ENGINES)
def test_no_failure_and_a_dt_min_below_round_off(engine, dt_min, tmp_path):
    """Jd 1 shortens the step after each step that works: to a negative one, refused, and not to 1e-17 for ever."""
    k, options = 100.0, [c if c[0] != "test" else ("test", "RelativeNormDispIncr", 1.0e-8, 30, 0) for c in _options()]
    got, _ = _run(engine, [("model", "basic", "-ndm", 1, "-ndf", 1), ("node", 1, 0.0), ("node", 2, 0.0), ("fix", 1, 1),
                           ("mass", 2, 1.0), ("uniaxialMaterial", "Elastic", 1, k),
                           ("element", "zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1), ("timeSeries", "Linear", 1),
                           *_pattern(engine, 1, ("load", 2, 1.0)), *options, *VARIABLE,
                           ("analyze", 10, 1.0e-3, dt_min, 1.0e-3, 1), ("getTime",)], tmp_path, seconds=30)
    assert got[0] == -2
    assert 1.0e-3 < got[1] < 1.0e-2


# --------------------------------------------------------------------------
# a step that works when it is shorter
# --------------------------------------------------------------------------
def _runge_kutta(t_end, amplitude, n=20000):
    def rate(t, y):
        u, v, z = y
        return v, amplitude * math.sin(2.0 * math.pi * t) - z, 100.0 * (v - 0.5 * (abs(v) * abs(z) * z + v * z * z))

    h, y = t_end / n, (0.0, 0.0, 0.0)
    for i in range(n):
        t = i * h
        k1 = rate(t, y)
        k2 = rate(t + h / 2, [a + h / 2 * k for a, k in zip(y, k1)])
        k3 = rate(t + h / 2, [a + h / 2 * k for a, k in zip(y, k2)])
        k4 = rate(t + h, [a + h * k for a, k in zip(y, k3)])
        y = [a + h / 6 * (p + 2 * q + 2 * r + s) for a, p, q, r, s in zip(y, k1, k2, k3, k4)]
    return y[0]


TOTAL, DT_MAX = 0.5, 0.02


@pytest.mark.parametrize("cause, options, failure", [
    ("element", dict(iterations=3, tol=1.0e-4), LOST),
    ("iteration limit", dict(iterations=25, test=(1.0e-9, 3)), "failed to converge"),
], ids=["element", "iteration-limit"])
@pytest.mark.parametrize("engine", ENGINES)
def test_a_shorter_step_recovers(engine, cause, options, failure, tmp_path):
    got, out = _run(engine, [*_oscillator(engine, amplitude=6.0, **options), *VARIABLE,
                             ("analyze", round(TOTAL / DT_MAX), DT_MAX, 1.0e-6, DT_MAX, 10), ("getTime",),
                             ("nodeDisp", 2, 1)], tmp_path)
    assert failure in out                                 # or the case shows nothing
    code, time, disp = got
    assert code == 0
    assert TOTAL <= time < TOTAL + DT_MAX
    assert disp == pytest.approx(_runge_kutta(time, 6.0), rel=3e-3)
    assert disp > 0.1                                     # ten yield displacements


def test_more_than_1000_failures_that_are_worth_it(tmp_path):
    """The analysis is given up after 1000 failures only when they gained no time: here each step of 0.02 fails first."""
    got, out = _run("python", [*_oscillator("python", 3, tol=1.0e-4, amplitude=6.0), *VARIABLE,
                               ("analyze", 400, DT_MAX, 1.0e-6, DT_MAX, 10), ("getTime",), ("nodeDisp", 2, 1)], tmp_path)
    assert out.count(LOST) > 1000
    code, time, disp = got
    assert code == 0
    assert 8.0 <= time < 8.0 + DT_MAX
    assert disp == pytest.approx(_runge_kutta(time, 6.0), rel=1e-2)


# --------------------------------------------------------------------------
# sensitivities
# --------------------------------------------------------------------------
@pytest.mark.parametrize("engine", ENGINES)
@pytest.mark.parametrize("tol", [1.0e-300, 1.0e-10], ids=["bad", "control"])
def test_sensitivities_do_not_hide_a_failed_step(tol, engine, tmp_path):
    """The sensitivities of the failed step overwrote its error, and the step was committed."""
    k, f = 100.0, 1.5
    got, _ = _run(engine, [
        ("model", "basic", "-ndm", 1, "-ndf", 1), ("node", 1, 0.0), ("node", 2, 0.0), ("fix", 1, 1), ("mass", 2, 1.0),
        ("uniaxialMaterial", "Elastic", 1, k), ("element", "zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1),
        ("parameter", 1, "element", 1, "E"), ("timeSeries", "Constant", 1), *_pattern(engine, 1, ("load", 2, f)),
        *_options((tol, 30)), *VARIABLE,
        *([("reliability",)] if engine == "tcl" else []), ("sensitivityAlgorithm", "-computeAtEachStep"),
        ("analyze", 200, 1.0e-3, 1.0e-4, 1.0e-3, 10), ("getTime",), ("nodeDisp", 2, 1)], tmp_path)
    if tol < 1.0e-100:
        assert got == [-3, 0.0, 0.0]
    else:
        assert got[0] == 0
        # a load applied at once, and Newmark starts from rest with no acceleration: half a step late
        assert got[2] == pytest.approx(f / k * (1.0 - math.cos(math.sqrt(k) * got[1])), rel=1e-2)


# --------------------------------------------------------------------------
# PFEM
# --------------------------------------------------------------------------
@pytest.mark.parametrize("dt_min, ratio, most", [(1.0e-4, 1.0, 1), (1.0e-4, 2.0, 1), (1.0e-4, 0.5, 4), (0.0, 0.5, 1100)])
@pytest.mark.parametrize("engine", ENGINES)
def test_pfem_ends(engine, dt_min, ratio, most, tmp_path):
    """Without a mass the spring has to carry the load at once, in a step of any length."""
    got, out = _run(engine, [*_oscillator(engine, 1, mass=0.0, series=("Constant", 1)),
                             ("analysis", "PFEM", 1.0e-3, dt_min, 0.0, ratio), ("analyze",), ("getTime",),
                             ("nodeDisp", 2, 1)], tmp_path)
    assert got == [-1, 0.0, 0.0]
    attempts = out.count("Time = ")
    assert attempts == most if most < 10 else attempts <= most
