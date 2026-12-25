# ------------------------------------------------------------------------------
# Ladruno OpenSees fork — file added by the Ladruno project
# Author:    Nicolas Mora Bowen — APE Ingenieria (ladruno.com)
# Provenance: Original fork-authored source; not present in upstream OpenSees.
# License:   See root LICENSE.md (upstream academic/non-commercial terms apply
#            to upstream-derived portions; fork additions are (c) the author).
# ------------------------------------------------------------------------------
"""WP-325: NewtonLineSearch searches along the Newton step and accepts no step out of balance.

Upstream has two faults, one hiding the other.
  1. Each search kept a reference to the solver's X as its direction dU. LoadControl,
     DisplacementControl and other integrators write the increment of every update() into X, so
     the direction became the last partial increment and shrank with every trial. X, which the
     displacement tests read, ended near zero, and the test accepted a step far from balance.
  2. NewtonLineSearch passed s0 = -dU.R(0) and s1 = -dU.R(1), and the searches compared them with
     s = +dU.R(eta). Two values on the same side of the root then read as a bracket, a real
     bracket read as none, and the search walked away from the root.

A search that ends at eta < 1 moves by a small eta dU, and under displacement control it also
leaves (1 - eta) of the change of load factor undone, which X does not hold. So X now ends as the
full step, or the longer one if eta > 1: a displacement test is met by a full Newton step only.

Model: two multilinear elastic springs in series, loaded at the free end. The balance of each
accepted step and every line a search prints are computed again here from the spring law alone.

Measured on the unpatched engine, 1500 random chains per combination, NormDispIncr 0.1: steps
accepted with more than 1 % out of balance, for Bisection / InitialInterpolated / RegulaFalsi /
Secant: 44 / 3 / 13 / 13 with LoadControl and LadrunoLoadControl, 18 / 7 / 15 / 15 with
DisplacementControl. With Newmark, which does not write X, only fault 2 acts: 4 / 0 / 0 / 0.
Plain Newton: none. With the repair: none but one, KINK below. A displacement test has a limit of
its own, which the search does not cure: with a tolerance of 1.0 plain Newton accepts 1 and 29
such steps (load, displacement control) and the repaired searches 2 to 3 and 33 to 38.
"""
import random
import re

import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

TYPES = ["Bisection", "InitialInterpolated", "RegulaFalsi", "Secant"]
INTEGRATORS = ["LoadControl", "LadrunoLoadControl", "DisplacementControl"]
TOL = 0.1        # displacement tolerance of the test
SEARCH_TOL = 0.8  # default of the searches
FAR = 1.0e6      # end of the last branch of a spring


def _spring(*branches):
    """Points (u, f) of a spring from (length, stiffness) branches; the last one runs to FAR."""
    u = f = 0.0
    points = []
    for du, k in branches:
        u, f = u + du, f + k * du
        points.append((u, f))
    return points


def _law(points, u):
    """Force and tangent of a spring at u."""
    side, u = (1.0 if u >= 0.0 else -1.0), abs(u)
    a = b = 0.0
    for x, f in points:
        k = (f - b) / (x - a)
        if u <= x:
            break
        if (x, f) != points[-1]:
            a, b = x, f
    return side * (b + k * (u - a)), k


def _build(springs):
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    for node in (1, 2, 3):
        ops.node(node, 0.0)
    ops.fix(1, 1)
    for tag, points in enumerate(springs, 1):
        strain = [-u for u, _ in reversed(points)] + [0.0] + [u for u, _ in points]
        stress = [-f for _, f in reversed(points)] + [0.0] + [f for _, f in points]
        ops.uniaxialMaterial("ElasticMultiLinear", tag, "-strain", *strain, "-stress", *stress)
        ops.element("zeroLength", tag, tag, tag + 1, "-mat", tag, "-dir", 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(3, 1.0)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")


def _step(springs, integrator, size, algorithm, max_iter=40, print_flag=0):
    """One step from rest. Returns (rc, u2, u3, load factor)."""
    _build(springs)
    ops.test("NormDispIncr", TOL, max_iter, print_flag)
    ops.algorithm(*algorithm)
    if integrator == "Newmark":  # the load factor is the time; the mass is there only to be there
        for node in (2, 3):
            ops.mass(node, 1.0e-9)
        ops.integrator(integrator, 0.5, 0.25)
        ops.analysis("Transient")
        rc = ops.analyze(1, size)
    else:
        ops.integrator(integrator, *((3, 1, size) if integrator == "DisplacementControl" else (size,)))
        ops.analysis("Static")
        rc = ops.analyze(1)
    return rc, ops.nodeDisp(2, 1), ops.nodeDisp(3, 1), ops.getTime()


def _unbalance(springs, u2, u3, load):
    """Largest nodal force out of balance over the load, from the spring law."""
    f1, f2 = _law(springs[0], u2)[0], _law(springs[1], u3 - u2)[0]
    return max(abs(f2 - f1), abs(load - f2)) / abs(load)


# One chain for a load step and one for a displacement step. Plain Newton solves both. The
# unpatched engine accepted all twelve combinations, 9 % to 280 % of the load out of balance.
NAMED = {
    "load": ([_spring((0.9, 10.0), (1.0, 0.6), (2.0, 40.0), (FAR, 2.0)),
              _spring((30.0, 0.01), (0.2, 10.0), (FAR, 3.0))], 10.0),
    "disp": ([_spring((0.2, 0.01), (0.4, 0.005), (FAR, 1.0)), _spring((0.2, 0.01), (FAR, 0.04))], 1.0),
}


@pytest.mark.parametrize("integrator", INTEGRATORS)
@pytest.mark.parametrize("kind", TYPES)
def test_accepted_step_is_balanced(kind, integrator):
    springs, size = NAMED["disp" if integrator == "DisplacementControl" else "load"]
    rc, u2, u3, load = _step(springs, integrator, size, ("NewtonLineSearch", "-type", kind))
    assert rc == 0
    assert _unbalance(springs, u2, u3, load) < 1.0e-6
    if integrator == "DisplacementControl":
        assert u3 == pytest.approx(size, rel=1.0e-9)
    else:
        assert load == pytest.approx(size, rel=1.0e-12)


def _chains(n):
    """n random chains with the load and the displacement of the step; same sequence every run."""
    rng = random.Random(324)

    def log(lo, hi):
        return 10.0 ** rng.uniform(lo, hi)

    out = []
    while len(out) < n:
        springs = [_spring(*[(log(-1, 2), log(-3, 2)) for _ in range(rng.randint(1, most))],
                           (FAR, log(-2, 2))) for most in (3, 2)]
        load, disp = log(1, 4), log(0, 3)
        if load < 0.5 * min(points[-1][1] for points in springs):
            out.append((springs, load, disp))
    return out


# The last iteration of this step is a full Newton step of 0.059, with no search: the tangent is
# that of a stiff branch the step leaves at once. Plain Newton would stop there too.
KINK = ("Bisection", "DisplacementControl", 206)


@pytest.mark.parametrize("integrator", INTEGRATORS + ["Newmark"])
@pytest.mark.parametrize("kind", TYPES)
def test_random_chains_accept_nothing_out_of_balance(kind, integrator):
    solved, bad = 0, []
    chains = _chains(1500)
    for i, (springs, load, disp) in enumerate(chains):
        size = disp if integrator == "DisplacementControl" else load
        rc, u2, u3, factor = _step(springs, integrator, size, ("NewtonLineSearch", "-type", kind))
        if rc == 0:
            solved += 1
            if _unbalance(springs, u2, u3, factor) > 0.01 and (kind, integrator, i) != KINK:
                bad.append(i)
    assert not bad, f"{len(bad)} of {solved} accepted steps are out of balance: chains {bad[:10]}"
    # a search that refuses to converge would pass the line above
    assert solved >= 0.9 * len(chains), f"only {solved} of {len(chains)} steps converged"


NUM = r"([-+0-9.eE]+)"
TRIAL = re.compile(rf"(initial|bracketing|iteration)\s*:?.*?eta(?:\(\w+\))? : {NUM} , Ratio \|\w+/s0\| = {NUM}")
NORM = re.compile(rf"current Norm: {NUM}")


def _solve2(k1, k2, b2, b3):
    """Solve the 2 x 2 chain stiffness for the right-hand side (b2, b3)."""
    x2 = (b2 + b3) / k1
    return x2, x2 + b3 / k2


def _first_direction(springs, integrator, size):
    """State before the first solve, solver direction dU, applied step dX and d(load factor)."""
    def tangent(u):
        return _law(springs[0], u[0])[1], _law(springs[1], u[1] - u[0])[1]

    if integrator != "DisplacementControl":
        u, load = (0.0, 0.0), size
        direction = _solve2(*tangent(u), 0.0, load)
        return u, load, direction, direction, 0.0
    hat = _solve2(*tangent((0.0, 0.0)), 0.0, 1.0)
    load = size / hat[1]
    u = (hat[0] * load, hat[1] * load)
    direction = _solve2(*tangent(u), *_residual(springs, u, load))
    hat = _solve2(*tangent(u), 0.0, 1.0)
    dload = -direction[1] / hat[1]
    return u, load, direction, tuple(d + dload * h for d, h in zip(direction, hat)), dload


def _residual(springs, u, load):
    f1, f2 = _law(springs[0], u[0])[0], _law(springs[1], u[1] - u[0])[0]
    return f2 - f1, load - f2


@pytest.mark.parametrize("integrator", INTEGRATORS)
@pytest.mark.parametrize("kind", TYPES)
def test_search_reports_the_state_it_is_at(kind, integrator, capfd):
    """First search of each chain: every printed ratio is dU.R(eta) / dU.R(0) at the printed eta,
    and the norm the convergence test then reads is that of the step the integrator applied for
    eta = 1, or eta times it if the search went further. Never less: see the module docstring."""
    seen = {"searched": 0, "expanded": 0, "accepted while expanding": 0, "no bracket": 0}
    driven = integrator == "DisplacementControl"  # few of its steps need a search
    for springs, load, disp in _chains(1500 if driven else 200):
        size = disp if integrator == "DisplacementControl" else load
        capfd.readouterr()
        _step(springs, integrator, size, ("NewtonLineSearch", "-type", kind, "-pFlag", 0),
              max_iter=1, print_flag=1)
        text = "".join(capfd.readouterr())
        trials = [(m[1], float(m[2]), float(m[3])) for m in TRIAL.finditer(text)]
        if not trials:
            continue
        u, factor, direction, applied, dload = _first_direction(springs, integrator, size)

        def s(eta):
            r = _residual(springs, [a + eta * d for a, d in zip(u, applied)], factor + eta * dload)
            return sum(d * x for d, x in zip(direction, r))

        s0 = s(0.0)
        for _, eta, ratio in trials:  # printed with six digits, so eta is known to about 5e-6
            around = [abs(s(eta * (1.0 + d)) / s0) for d in (-1.0e-5, 0.0, 1.0e-5)]
            assert ratio == pytest.approx(around[1], rel=1.0e-4, abs=1.0e-9 + max(around) - min(around)), (
                springs, size, trials)

        # An expansion that ends well returns before its line is printed, so its eta is known from
        # the rule (4 times the last one, at most maxEta = 10). No bracket goes back to eta = 1.
        eta = trials[-1][1]
        if kind in ("Bisection", "RegulaFalsi") and trials[-1][0] != "iteration" and s(1.0) / s0 > 0.0:
            following = min(4.0 * eta, 10.0)
            if following > eta and abs(s(following) / s0) < SEARCH_TOL:
                eta = following
                seen["accepted while expanding"] += 1
            else:
                eta = 1.0
                seen["no bracket"] += 1
        norms = [float(x) for x in NORM.findall(text)]
        expected = max(eta, 1.0) * sum(d * d for d in applied) ** 0.5
        assert norms[-1] == pytest.approx(expected, rel=1.0e-3), (springs, size, text)
        seen["searched"] += 1
        seen["expanded"] += any(e > 1.0 for _, e, _ in trials) or eta > 1.0
    assert seen["searched"] >= 40 and seen["expanded"] >= 1, seen
    if kind in ("Bisection", "RegulaFalsi"):  # both other ways out of the search were taken
        assert seen["accepted while expanding"] >= 1 and seen["no bracket"] >= 1, seen
