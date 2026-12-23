"""WP-1435 (program #1075): every `mpm` setting is honoured or refused.

Written from the brief (Ladruno_implementation/1435_mpm_refuse_or_honour.md), the user guide and
the behaviour of the build before this WP; never from the new C++.

* A1 -- tests/mpm_admission_matrix.txt, every cell. `honours`: the answer moves by more than 1e-6
  (relative) from the same deck without the setting. `refuses`: the command or `mpm analyze`
  fails, the message names the setting, and no particle changes by one bit. `warns`: the run goes
  on, bit for bit as without the setting, with one WARNING per epoch that names it and lists the
  drivers that read it. Refused: what changes the physics that was asked for. Warned about: a
  numerical control that only another driver reads (the brief's Amendment 1).
* A2 -- a sub-command in the source that the matrix does not list fails here, and so does a cell
  of the guide's table that says something else than the matrix.
* A3 -- one extra trailing token on any sub-command is refused, and changes nothing. The cases
  of the brief's R1 also run in classic Tcl. A number (or a Python object) where a text belongs is
  refused, or stored, as what the user typed.
* A4 -- the load checks of `mpm traction`, `mpm plate` (R7) and `mpm pfix` (R8).
* R4, R5, R6 -- the parts of the brief that no lettered gate covers.

All decks are 2D, h = 0.25, tens of particles, a few steps.
"""
from __future__ import annotations

import math
import os
import re
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Optional

import pytest

TESTS = Path(__file__).resolve().parent
REPO = TESTS.parent
sys.path.insert(0, str(TESTS))
import ladruno_mpm_harness as H  # noqa: E402

pytestmark = pytest.mark.zone_a

MATRIX = TESTS / "mpm_admission_matrix.txt"
GUIDE = REPO / "Ladruno_implementation" / "232_ladruno_mpm_guide.md"
COMMANDS = REPO / "SRC" / "domain" / "pattern" / "ladrunoMPM" / "OPS_LadrunoMPM.cpp"
PARTICLE_SET = TESTS / "data" / "mpm" / "particle_set_v1.h5"

EFFECT = 1.0e-6                       # A1: what counts as "the answer differs"
EXPLICIT = ("explicit", "contact", "routeS")
STATIC = ("quasiStatic", "mfQuasiStatic")
MATRIX_FREE = ("mfImplicit", "mfQuasiStatic")
IMPLICIT = ("implicit", "mfImplicit")


# --------------------------------------------------------------------------- #
#  The matrix file                                                            #
# --------------------------------------------------------------------------- #

def read_matrix(path=MATRIX):
    m = {"drivers": [], "set": {}, "says": {}, "other": {}}
    for raw in path.read_text(encoding="utf-8").splitlines():
        t = raw.split()
        if not t or t[0].startswith("#"):
            continue
        if t[0] == "drivers":
            m["drivers"] = t[1:]
        elif t[0] == "says":
            m["says"][t[1]] = t[2]
        elif t[0] in ("set", "other"):
            assert t[1] not in m[t[0]], f"{t[0]} {t[1]} is given twice"
            m[t[0]][t[1]] = t[2:] if t[0] != "other" else " ".join(t[2:])
        else:
            raise ValueError(f"{path.name}: unknown line '{raw}'")
    return m


M = read_matrix()
DRIVERS = M["drivers"]


def _sub(row):
    return row.split(":")[0]


def _word(row):
    """The regex a message about this row must match: the setting's name, not a sentence."""
    return M["says"].get(row, r"\b%s\b" % re.escape(_sub(row)))


def _cell(row, drv):
    return M["set"][row][DRIVERS.index(drv)]


# A warning about an ignored control says that this driver does not read it, and lists the drivers
# that do: for each of them, one of these words. The mode's name will do for a driver of that mode.
NOT_READ = r"(?is)\bnot\b.{0,60}\b(?:read|use[sd]?)\b|\bignore[sd]?\b|\bno effect\b"
LISTED = {"explicit": "explicit", "contact": "explicit|contact", "routeS": "explicit|route[- ]?S",
          "implicit": "implicit", "quasiStatic": "quasi-?static", "mfImplicit": "implicit",
          "mfQuasiStatic": "quasi-?static"}
ROUTE_S_ONLY = "route[- ]?S|two-?phase"                  # of the explicit drivers, only route S


def _is_control(row):
    """The row warns because the driver does not read it. `contact` acts, with a known fault, and
    `gridvel:massless` depends on where the material is."""
    return "warns" in M["set"][row] and "honours" in M["set"][row]


def _says_who_reads_it(message, row):
    assert re.search(NOT_READ, message), "it does not say that the driver ignores it: " + message
    for d in DRIVERS:
        if _cell(row, d) == "honours":
            word = ROUTE_S_ONLY if d == "routeS" and _cell(row, "explicit") != "honours" else LISTED[d]
            assert re.search(word, message, re.I), \
                "%s reads %s, and is not listed: %s" % (d, row, message)


# --------------------------------------------------------------------------- #
#  The decks                                                                  #
# --------------------------------------------------------------------------- #

E, NU, RHO, HC = 2.0e6, 0.25, 1700.0, 0.25
TWO_PHASE = ("-Kf", 2.2e7, "-poro", 0.4, "-rhoF", 1000.0, "-perm", 1.0e-6, 1.0e-6)
STEP = {"explicit": (20, 2.0e-3), "contact": (20, 2.0e-3), "routeS": (20, 1.0e-3),
        "implicit": (3, 0.01), "mfImplicit": (3, 0.01),
        "quasiStatic": (2, 0.25), "mfQuasiStatic": (2, 0.25)}
STATE = ("x", "v", "sig", "sigHat", "F", "V", "p")


def _ops():
    try:
        from _testbed import ops
    except Exception as exc:  # pragma: no cover - environment
        pytest.skip(f"opensees module not importable: {exc}")
    if not hasattr(ops, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
    return ops


def _l(v):
    return [float(x) for x in v] if isinstance(v, (list, tuple)) else [float(v)]


def _model(ops, cells=(8, 4), basis="gimp"):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, E, NU)
    ops.nDMaterial("DruckerPrager", 2, E / (3 * (1 - 2 * NU)), E / (2 * (1 + NU)), 2.0e3, 0.2,
                   0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, RHO)
    ops.timeSeries("Linear", 7)
    ops.timeSeries("Constant", 8)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", HC, "-cells", *cells, "-basis", basis)


def _mode(ops, drv):
    if drv in EXPLICIT:
        return
    ops.mpm("mode", "quasiStatic" if drv in STATIC else "implicit",
            *(["-matrixFree"] if drv in MATRIX_FREE else []))


def _build(ops, drv, two=False, stack=False, floor=True, mat=1, basis="gimp"):
    """A 1 m x 1 m block on the floor, its top on the grid's top face, under inclined gravity.
    `contact`, or `stack`: two blocks, one on the other (only `contact` gets the row)."""
    _model(ops, basis=basis)
    _mode(ops, drv)
    opt = ("-ppc", 2, "-mat", mat, "-rho", RHO)
    if drv == "contact" or stack:
        ops.mpm("body", 1, "box", 0.0, 0.0, 1.0, 0.5, *opt)
        ops.mpm("body", 2, "box", 0.25, 0.5, 0.75, 1.0, *opt)
        if not stack:
            ops.mpm("contact", 1, 2, "-mu", 0.3)
    else:
        ops.mpm("body", 1, "box", 0.0, 0.0, 1.0, 1.0, *opt)
    if drv == "routeS" or two:
        ops.mpm("twoPhase", 1, *TWO_PHASE)
    if floor:
        ops.mpm("fix", "ymin", "xy")
    ops.mpm("fix", "xmin", "x")
    ops.mpm("gravity", 2.0, -9.81)
    if drv in STATIC:
        ops.mpm("timeSeries", 7)


def _analysis(ops, drv):
    """The user's analysis, for the drivers that take one (matrix-free reads Newmark's numbers)."""
    if drv in EXPLICIT or drv == "mfQuasiStatic":
        return
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1.0e-6, 40)
    ops.algorithm("Newton")
    if drv == "quasiStatic":
        ops.integrator("LoadControl", STEP[drv][1])
        ops.analysis("Static")
    else:
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")


def _state(ops):
    s = {f: _l(ops.mpm("particleData", f)) for f in STATE}
    s["time"] = [ops.getTime()]
    return s


def _answer(ops, drv, two):
    """What the driver solves for. The velocity of a static run and the pore pressure of a dry
    one are only carried along, so a change there is not an effect."""
    f = ["x", "sig"] + (["v"] if drv not in STATIC else []) + (["p"] if two else [])
    return {k: _l(ops.mpm("particleData", k)) for k in f}


def _change(a, b):
    """The largest relative change over the fields, on the particles both runs have."""
    worst = 0.0
    for k in a:
        scale = max(map(abs, a[k]), default=0.0)
        if bool(a[k]) != bool(b[k]):
            return math.inf
        d = max((abs(x - y) for x, y in zip(a[k], b[k])), default=0.0)
        if d > 0.0:
            worst = max(worst, d / scale if scale > 0.0 else math.inf)
    return worst


# --------------------------------------------------------------------------- #
#  Messages                                                                   #
# --------------------------------------------------------------------------- #

def _messages(text, kind=None):
    """opserr split at each WARNING / ERROR, so a message may span lines."""
    parts = re.split(r"(?=\b(?:WARNING|ERROR)\b)", text)
    return [p for p in parts if re.match(kind or "WARNING|ERROR", p)]


def _named(text, word, kind=None):
    return [m for m in _messages(text, kind) if re.search(word, m)]


def _numbers(text):
    return [float(x) for x in
            re.findall(r"(?<![\w.])[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?(?!(?!h\b)[\w.]*\w)", text)]


def _has_number(text, *wanted, rel=0.05):
    """One of `wanted` appears, as it is or in percent."""
    return any(abs(n - s * w) <= rel * abs(s * w)
               for n in _numbers(text) for w in wanted for s in (1.0, 100.0))


def _try(f):
    """(error or None, everything the engine printed)."""
    with H._StderrCapture() as cap:
        try:
            f()
            err = None
        except Exception as exc:
            err = str(exc) or "error"
    return err, cap.text


def _refused(ops, f, word):
    """f() fails, its message names `word`, and no particle moved. Returns the message."""
    before = _state(ops)
    err, text = _try(f)
    assert err is not None, "accepted; expected a refusal that names %s" % word
    assert _state(ops) == before, "the refusal changed the particles"
    assert _named(text, word), "the message does not name %s:\n%s" % (word, text)
    return text


# --------------------------------------------------------------------------- #
#  A1: one recipe per row                                                     #
# --------------------------------------------------------------------------- #

def _n(ops):
    return int(ops.mpm("info", "numParticles"))


def _critical(ops, drv):
    return _l(ops.mpm("criticalTimeStep", *(["drainedPencil"] if drv == "routeS" else [])))[0]


@dataclass
class Recipe:
    """How a row is run. `give` is the setting; the other parts are in both runs."""
    give: Callable
    deck: dict = field(default_factory=dict)            # _build's options
    both: Optional[Callable] = None                     # before the setting, in both runs
    two_phase: bool = False                             # needs pore pressure (routeS, implicit)
    observe: Optional[Callable] = None                  # an effect that is not on the particles
    step: Optional[Callable] = None                     # (n, dt) when STEP does not show it
    plain_may_fail: bool = False                        # the run without the setting is refused
    query: bool = False                                 # the setting is a query after the step
    also: str = ""                                      # a warning must contain this too
    effect: bool = False                                # a `warns` row that must still act
    plain: Optional[Callable] = None                    # what the run without the setting gets


def _mpm(*args):
    return lambda ops, drv: ops.mpm(*args)


def _info(name):
    return lambda ops: {name: _l(ops.mpm("info", name))}


def _summary(ops):
    return {"summary": _l(ops.mpm("info", "summary"))}


def _make_the_first_step_fail(ops, drv):
    """The assembled drivers have a hook for it. Matrix-free: a lid that crushes the top cells in
    one step, and does not in two."""
    if drv in MATRIX_FREE:
        ops.mpm("gridvel", "lid", "box", -0.1, 0.99, 1.1, 1.01, "v", "free", -0.28 / STEP[drv][1])
    elif drv not in EXPLICIT:
        ops.mpm("debug", "failAttempt", 1, 1)


def _step_above_the_default_limit(ops, drv):
    return (3, 0.6 * _critical(ops, drv)) if drv in EXPLICIT else STEP[drv]


SOLVER = ("solver", "matrixFree")
RECIPES = {
    "grid": Recipe(None),                                # test_a1_matrix changes the basis
    "body": Recipe(_mpm("body", 5, "box", 1.5, 0.0, 2.0, 0.5, "-ppc", 2, "-mat", 1, "-rho", RHO),
                   observe=_summary),
    "particle": Recipe(_mpm("particle", 900, 2, 1, RHO, 0.015625, "-x", 1.0625, 0.0625,
                            "-lp", 0.0625, 0.0625), observe=_summary),
    "shift": Recipe(_mpm("shift", 1, 0.05, 0.0)),
    "velocity": Recipe(_mpm("velocity", 1, "uniform", 0.1, 0.0)),
    "particleVelocity": Recipe(
        lambda ops, drv: ops.mpm("particleVelocity", *([0.1, 0.0] * _n(ops)))),
    "particleAcceleration": Recipe(
        lambda ops, drv: ops.mpm("particleAcceleration", *([1.0, 0.0] * _n(ops)))),
    "stress": Recipe(_mpm("stress", 1, "uniform", -1.0e3, -2.0e3, 0.0)),
    "stage": Recipe(_mpm("stage", 2, 0), deck={"mat": 2}),
    "gravity": Recipe(_mpm("gravity", 2.0, -5.0)),
    "timeSeries": Recipe(
        lambda ops, drv: ops.mpm("timeSeries", 8 if drv in STATIC else 7)),
    "particleBodyForce": Recipe(
        lambda ops, drv: ops.mpm("particleBodyForce", *([1.0, 0.0] * _n(ops)))),
    "pforce": Recipe(_mpm("pforce", 1, "box", 0.0, 0.0, 1.0, 1.0, 10.0, 0.0)),
    # `contact`: over the upper block only. A wider box loses load past its edges, and the 99 % rule of
    # R7 would refuse it when the settings table does not (the mutant ADMSKIP).
    "traction": Recipe(lambda ops, drv: ops.mpm(
        "traction", "q", "ymax", *((0.25, 0.9, 0.75, 1.1) if drv == "contact" else (0.0, 0.9, 1.0, 1.1)),
        0.0, -500.0)),
    "plate": Recipe(_mpm("plate", "ymax", 500.0)),
    "UniformExcitation": Recipe(
        lambda ops, drv: ops.pattern("UniformExcitation", 9, 1, "-accel", 8)),
    "MultipleSupport": Recipe(lambda ops, drv: ops.pattern("MultipleSupport", 9)),
    "fix": Recipe(_mpm("fix", "ymax", "x")),
    "wall": Recipe(_mpm("wall", "ymin", 0.3), deck={"floor": False}),
    "contact": Recipe(_mpm("contact", 1, 2, "-mu", 0.3), deck={"stack": True}, also="#1330",
                      effect=True),
    "gridvel": Recipe(_mpm("gridvel", "lid", "box", -0.1, 0.99, 1.1, 1.01, "v", "free", -0.05)),
    # between two rows of nodes, and over nodes 0.5 m away from every body
    "gridvel:empty": Recipe(_mpm("gridvel", "lid", "box", -0.1, 0.90, 1.1, 0.95, "v", "free", -0.05)),
    "gridvel:massless": Recipe(_mpm("gridvel", "far", "box", 1.7, 0.3, 2.1, 0.7, "v", 0.0, -0.05)),
    "condForce": Recipe(
        lambda ops, drv: _l(ops.mpm("condForce", "base")), query=True,
        both=_mpm("gridvel", "base", "box", -0.1, -0.1, 1.1, 0.1, "v", 0.0, 0.0)),
    "damping": Recipe(_mpm("damping", "local", 0.3)),
    "rayleigh:alphaM": Recipe(_mpm("rayleigh", 5.0, 0.0)),
    "rayleigh:betaK": Recipe(_mpm("rayleigh", 0.0, 1.0e-3)),
    "flip": Recipe(_mpm("flip", 0.5)),
    "massCutoff": Recipe(_mpm("massCutoff", 1.2)),       # drops the corner nodes
    "safety": Recipe(_mpm("safety", 0.65), step=_step_above_the_default_limit, plain_may_fail=True),
    "antiLocking": Recipe(_mpm("antiLocking", "fbar")),
    "kinematics": Recipe(_mpm("kinematics", "small")),
    "emptyNodes": Recipe(_mpm("emptyNodes", "exclude")),
    "cut": Recipe(_mpm("cut", 4.0, 3), both=_make_the_first_step_fail, observe=_info("dtHistory"),
                  step=lambda ops, drv: STEP[drv] if drv in EXPLICIT else (1, STEP[drv][1])),
    "tagBase": Recipe(_mpm("tagBase", 500, 900), observe=_info("gridNodeTags")),
    "solver": Recipe(_mpm(*SOLVER, "-tol", 1.0e-2)),
    "solver:newmark": Recipe(_mpm(*SOLVER, "-newmark", 0.6, 0.3025), plain=_mpm(*SOLVER)),
    "solver:openmp": Recipe(_mpm(*SOLVER, "-openmp", 1)),
    "solver:direct": Recipe(_mpm("solver", "direct", "-tol", 1.0e-2)),
    "twoPhase": Recipe(_mpm("twoPhase", 1, *TWO_PHASE[:-2], 1.0e-5, 1.0e-5)),
    "pfix": Recipe(_mpm("pfix", "ymax", 0.0), two_phase=True),
    "porePressure": Recipe(_mpm("porePressure", 1, "uniform", 500.0), two_phase=True),
    "particlePressure": Recipe(
        lambda ops, drv: ops.mpm("particlePressure", *[100.0 + k for k in range(_n(ops))]),
        two_phase=True),
    "pressureBlend": Recipe(_mpm("pressureBlend", 0.5), two_phase=True),
    "pressureCutoff": Recipe(_mpm("pressureCutoff", 1.2), two_phase=True),
}


def _prepare(ops, drv, rec, **deck):
    two = rec.two_phase and drv in ("routeS", "implicit")
    _build(ops, drv, two=two and drv == "implicit", **{**rec.deck, **deck})
    if rec.both:
        rec.both(ops, drv)
    n, dt = rec.step(ops, drv) if rec.step else STEP[drv]
    return two or drv == "routeS", n, dt


def _run(ops, drv, rec, give, **deck):
    """One run, with the setting or without it: its answer, and whether `mpm analyze` failed."""
    two, n, dt = _prepare(ops, drv, rec, **deck)
    if give:
        rec.give(ops, drv)
    elif rec.plain:
        rec.plain(ops, drv)
    _analysis(ops, drv)
    err, text = _try(lambda: ops.mpm("analyze", n, dt))
    out = _answer(ops, drv, two)
    if rec.observe:
        out.update(rec.observe(ops))
    return out, err and text


def _nothing(ops, drv):
    pass


def _goes_on(ops, n, dt, word):
    """`mpm analyze` succeeds. Its WARNINGs that name `word`."""
    err, text = _try(lambda: ops.mpm("analyze", n, dt))
    assert err is None, text
    return _named(text, word, "WARNING")


def _cells():
    for row, cells in M["set"].items():
        for drv, want in zip(DRIVERS, cells):
            yield pytest.param(row, drv, want, id=f"{row}-{drv}-{want}")


@pytest.mark.parametrize("row,drv,want", list(_cells()))
def test_a1_matrix(row, drv, want):
    """A1: the cell says what the engine does."""
    ops = _ops()
    rec, word = RECIPES[row], _word(row)
    if rec.query:
        _, n, dt = _prepare(ops, drv, rec)
        _analysis(ops, drv)
        ops.mpm("analyze", n, dt)
        if want == "refuses":
            _refused(ops, lambda: rec.give(ops, drv), word)
        else:
            assert max(map(abs, rec.give(ops, drv))) > 0.0
    elif want == "honours":
        plain, err = _run(ops, drv, rec, False)
        assert rec.plain_may_fail or err is None, err
        if row == "grid":
            changed, err = _run(ops, drv, rec, False, basis="linear")
        else:
            changed, err = _run(ops, drv, rec, True)
        assert err is None, err
        assert _change(plain, changed) > EFFECT, "accepted, and the answer did not change"
    elif want == "refuses":
        _, n, dt = _prepare(ops, drv, rec)

        def give_and_run():
            rec.give(ops, drv)
            _analysis(ops, drv)
            given.update(_state(ops))                    # a setting may write the initial state
            ops.mpm("analyze", n, dt)

        given = {}
        before = _state(ops)
        err, text = _try(give_and_run)
        assert err is not None, "accepted, and does nothing in this driver"
        assert _state(ops) == (given or before), "the refusal changed the particles"
        assert _named(text, word), "the message does not name %s:\n%s" % (word, text)
    else:
        assert want == "warns", want
        ends, said = [], []
        for given in (False, True):
            _, n, dt = _prepare(ops, drv, rec)
            start = _state(ops)["x"]
            err, text = _try(lambda: (rec.give if given else rec.plain or _nothing)(ops, drv))
            assert err is None, "the command refuses it: " + text
            _analysis(ops, drv)
            said = [_named(text, word)] + [_goes_on(ops, n, dt, word) for _ in range(2)]
            ends.append(_state(ops))
            assert ends[-1]["x"] != start
        if not rec.effect:
            assert ends[0] == ends[1], "the setting is not read, and the answer changed"
        assert [len(s) for s in said] == [0, 1, 0], \
            "WARNINGs that name %s at [the command, `mpm analyze`, a second one]: %s" % (word, said)
        assert rec.also in said[1][0], said[1][0]
        if _is_control(row):
            _says_who_reads_it(said[1][0], row)
        ops.mpm("reset")
        ops.setTime(0.0)
        assert len(_goes_on(ops, n, dt, word)) == 1, "a new epoch warns again"
        if rec.effect:
            plain, _ = _run(ops, drv, rec, False)
            changed, _ = _run(ops, drv, rec, True)
            assert _change(plain, changed) > EFFECT
    ops.wipe()


DEFAULTS = [("rayleigh", 0.0, 0.0), ("emptyNodes", "renormalize"), ("cut", 2.0, 4),
            ("damping", "local", 0.0), ("flip", 1.0), ("safety", 0.5), ("antiLocking", "off"),
            ("kinematics", "hypo"), ("pressureBlend", 1.0), ("pressureCutoff", 5.0e-2),
            ("velocity", 1, "uniform", 0.0, 0.0), ("porePressure", 1, "uniform", 0.0)]


@pytest.mark.parametrize("drv", DRIVERS)
def test_a1_a_default_value_is_not_a_setting(drv):
    """R3: a value equal to the default is accepted in every driver, bit for bit, and without a
    message."""
    ops = _ops()
    out, said = [], []
    for given in (False, True):
        _build(ops, drv)
        if given:
            for c in DEFAULTS:
                ops.mpm(*c)
            if drv not in MATRIX_FREE:
                ops.mpm("solver", "direct")
        _analysis(ops, drv)
        err, text = _try(lambda: ops.mpm("analyze", *STEP[drv]))
        assert err is None, text
        out.append(_state(ops))
        said.append(_messages(text))
    assert out[0] == out[1]
    assert said[0] == said[1]
    ops.wipe()


@pytest.mark.parametrize("row,drv", [("rayleigh:alphaM", "explicit"), ("rayleigh:betaK", "contact"),
                                     ("MultipleSupport", "routeS"), ("UniformExcitation", "explicit"),
                                     ("wall", "mfImplicit"), ("damping", "mfQuasiStatic")])
def test_a1_a_setting_given_between_steps_is_refused(row, drv):
    """R2, R3: the check is at every `mpm analyze`, not only at the first."""
    ops = _ops()
    _build(ops, drv)
    _analysis(ops, drv)
    n, dt = STEP[drv]
    ops.mpm("analyze", 1, dt)

    def give_and_run():
        RECIPES[row].give(ops, drv)
        ops.mpm("analyze", 1, dt)
    _refused(ops, give_and_run, _word(row))
    ops.wipe()


@pytest.mark.parametrize("first,then,drv", [("emptyNodes", "cut", "contact"),
                                            ("cut", "emptyNodes", "routeS"),
                                            ("safety", "flip", "quasiStatic"),
                                            ("tagBase", "safety", "mfImplicit")])
def test_a1_a_control_given_between_steps_warns_then(first, then, drv):
    """Each ignored control has its own once per epoch: one that comes later is warned about at the
    next `mpm analyze`, and the first is not repeated."""
    ops = _ops()
    _build(ops, drv)
    _analysis(ops, drv)
    said = []
    for row in (first, then, None):
        if row:
            RECIPES[row].give(ops, drv)
        err, text = _try(lambda: ops.mpm("analyze", 1, STEP[drv][1]))
        assert err is None, text
        said.append([len(_named(text, _word(r), "WARNING")) for r in (first, then)])
    assert said == [[1, 0], [0, 1], [0, 0]]
    ops.wipe()


def _ignored(drv):
    """The controls that `drv` does not read, one row per sub-command. A row that is measured
    against another setting (solver:newmark) changes the driver, so it stays out."""
    rows = [r for r in M["set"]
            if _cell(r, drv) == "warns" and _is_control(r) and RECIPES[r].plain is None]
    return [r for k, r in enumerate(rows) if _sub(r) not in map(_sub, rows[:k])]


@pytest.mark.parametrize("drv", DRIVERS)
def test_a1_every_ignored_control_is_named(drv):
    """All of them at once: each is named once per epoch, in one warning or in several, and the
    answer is the one without them, bit for bit."""
    ops = _ops()
    rows = _ignored(drv)
    assert rows
    # another control's warning may well say "the matrix-free solver"
    word = {r: r"\bsolver\s+matrixFree\b" if r == "solver" else _word(r) for r in rows}
    out = []
    for given in (False, True):
        _build(ops, drv)
        for r in rows if given else ():
            RECIPES[r].give(ops, drv)
        _analysis(ops, drv)
        said = []
        for _ in range(2):
            err, text = _try(lambda: ops.mpm("analyze", *STEP[drv]))
            assert err is None, text
            said.append({r: len(_named(text, word[r], "WARNING")) for r in rows})
        out.append(_state(ops))
    assert out[0] == out[1]
    assert said == [{r: 1 for r in rows}, {r: 0 for r in rows}]
    ops.wipe()


@pytest.mark.parametrize("to", ["implicit", "quasiStatic", "mfImplicit", "mfQuasiStatic"])
def test_a1_a_control_set_once_outlives_a_change_of_driver(to):
    """A deck sets its controls once, runs a stage in mode explicit, which reads them, and goes on
    in another driver from the start state (the mode is fixed within an epoch). The commands stay
    accepted. Each epoch warns about what its own driver does not read, and about nothing else."""
    ops = _ops()
    rows = ["flip", "safety"]
    out = []
    for given in (False, True):
        _build(ops, "explicit")
        for r in rows if given else ():
            RECIPES[r].give(ops, "explicit")
        err, text = _try(lambda: ops.mpm("analyze", *STEP["explicit"]))
        assert err is None, text
        assert not any(_named(text, _word(r)) for r in rows), text
        ops.mpm("reset")
        ops.setTime(0.0)
        _mode(ops, to)
        _analysis(ops, to)
        err, text = _try(lambda: ops.mpm("analyze", *STEP[to]))
        assert err is None, text
        out.append(_state(ops))
    if all(_cell(r, to) == "warns" for r in rows):       # `flip` is read in the implicit drivers
        assert out[0] == out[1]
    assert [len(_named(text, _word(r), "WARNING")) for r in rows] == \
        [int(_cell(r, to) == "warns") for r in rows], text
    ops.wipe()


@pytest.mark.parametrize("drv", ["routeS", "implicit"])
@pytest.mark.parametrize("row", [r for r in RECIPES if RECIPES[r].two_phase])
def test_a1_a_pressure_setting_with_no_two_phase_body(row, drv):
    """The matrix runs these rows on a two-phase body in routeS and implicit. A dry model has no pore
    pressure in any driver, so it gets the verdict of the other five. Route S runs dry under a
    plate."""
    ops = _ops()
    out = []
    for given in (False, True):
        _build(ops, "explicit" if drv == "routeS" else drv)
        if drv == "routeS":
            ops.mpm("plate", "ymax", 500.0)
        start = _state(ops)["x"]

        def give_and_run():
            if given:
                RECIPES[row].give(ops, drv)
            _analysis(ops, drv)
            ops.mpm("analyze", *STEP[drv])
        err, text = _try(give_and_run)
        out.append(_state(ops))
        if given and _cell(row, "explicit") == "refuses":
            assert err is not None, "accepted, and does nothing in this driver"
            assert _named(text, _word(row)), text
            assert out[1]["x"] == start, "the refusal moved the particles"
        else:
            assert err is None, text
            assert len(_named(text, _word(row), "WARNING")) == int(given), text
    if _cell(row, "explicit") == "warns":
        assert out[0] == out[1]
    ops.wipe()


@pytest.mark.parametrize("drv,plate", [("explicit", False), ("contact", False), ("explicit", True)],
                         ids=["alone", "with-contact", "with-plate"])
def test_a1_a_dry_pfix_names_the_run_the_user_has(drv, plate):
    """`mpm pfix` selects route S by itself, so the refusal called a dry explicit run "route S". It
    must say what the user has: an explicit run in which no body is two-phase."""
    ops = _ops()
    _build(ops, drv)
    if plate:
        ops.mpm("plate", "ymax", 500.0)

    def give_and_run():
        RECIPES["pfix"].give(ops, drv)
        ops.mpm("analyze", *STEP[drv])
    text = _refused(ops, give_and_run, _word("pfix"))
    assert re.search(r"\bexplicit\b.{0,40}\bno body is two-phase\b", text, re.S), text
    ops.wipe()


# --------------------------------------------------------------------------- #
#  A2: the matrix is complete                                                 #
# --------------------------------------------------------------------------- #

def _source_subcommands():
    """The sub-commands of `mpm`, from its command file: the usage line `<grid|body|...> ...`
    and every `sub == "name"` test."""
    src = COMMANDS.read_text(encoding="utf-8", errors="replace")
    names = set(re.findall(r'\bsub\s*==\s*"(\w+)"', src))
    joined = re.sub(r'"\s*\n\s*"', "", src)              # adjacent string literals
    for usage in re.findall(r"<(grid\|[\w|]+)>", joined):
        names |= set(usage.split("|"))
    return names


def test_a2_every_subcommand_is_in_the_matrix():
    """A2: a sub-command added to the source needs a row (or an `other` line) in the matrix."""
    if not COMMANDS.exists():
        pytest.skip("no source tree beside the tests")
    source = _source_subcommands()
    assert len(source) >= 40 and {"gravity", "twoPhase", "analyze"} <= source, \
        "the sub-command list can no longer be read from the source: %s" % sorted(source)
    listed = {_sub(r) for r in M["set"] if not r[0].isupper()} | set(M["other"])
    assert sorted(source - listed) == [], "not in the matrix"
    assert sorted(listed - source) == [], "in the matrix, not in the source"
    assert not {_sub(r) for r in M["set"]} & set(M["other"])


def test_a2_the_matrix_is_well_formed():
    """Seven verdicts per row, one recipe per row, and no line about a row that is not there."""
    assert len(DRIVERS) == 7 == len(set(DRIVERS)) and set(DRIVERS) == set(STEP)
    for row, cells in M["set"].items():
        assert len(cells) == 7 and set(cells) <= {"honours", "refuses", "warns"}, row
    assert set(M["set"]) == set(RECIPES)
    assert set(M["says"]) <= set(M["set"])
    assert [r for r in M["set"] if "warns" in M["set"][r] and not _is_control(r)] == \
        ["contact", "gridvel:massless"]


_COLUMNS = {"explicit": "explicit", "explicit with contact": "contact", "route S": "routeS",
            "implicit": "implicit", "quasiStatic": "quasiStatic",
            "matrix-free implicit": "mfImplicit", "matrix-free quasiStatic": "mfQuasiStatic"}


def _guide_rows(label):
    """The matrix rows that one label of the guide's table is about: its `code` words, and the
    words around them where the matrix has a variant."""
    rows = []
    for code in re.findall(r"`([^`]+)`", label):
        w = [x for x in code.split() if x not in ("mpm", "pattern")]
        if w[0] == "rayleigh":
            rows += ["rayleigh:" + v for v in ("alphaM", "betaK") if v in label]
        elif w[0] == "gridvel":
            rows.append("gridvel:empty" if "no grid node" in label else
                        "gridvel:massless" if "no mass" in label else "gridvel")
        elif w[0] == "solver":
            rows.append(next(("solver:" + v for v in ("newmark", "openmp", "direct") if v in code),
                             "solver"))
        else:                                            # `particle -v` is an initial velocity
            rows.append("velocity" if w[:2] == ["particle", "-v"] else w[0])
    return rows


def _guide_cell(row, drv, label):
    """(What the matrix says about a cell of the guide, whether that is the matrix's own cell.)
    The guide may split a pressure row in two: on a two-phase body, which only routeS and implicit
    admit (an explicit model becomes routeS), and with none, where every driver does the same."""
    if not (RECIPES[row].two_phase and "two-phase" in label):
        return _cell(row, drv), True
    body = not re.search(r"\b(?:no|without(?: a)?) two-phase", label)
    if body == (drv in ("routeS", "implicit")):
        return _cell(row, drv), True
    return (_cell("twoPhase", drv) if body else _cell(row, "explicit")), False


def test_a2_the_guide_shows_the_matrix():
    """The brief's §3: the guide's "Settings by mode" is this matrix, cell by cell, and has every
    row of it. An arrow (`-> route S`) is a driver that hands the step to one that honours it."""
    if not GUIDE.exists():
        pytest.skip("no guide beside the tests")
    lines = GUIDE.read_text(encoding="utf-8").splitlines()
    top = [k for k, ln in enumerate(lines) if ln.startswith("| Setting | explicit |")]
    assert len(top) == 1, "the guide's settings table is not found, or there are two"
    table = []
    for ln in lines[top[0]:]:
        if not ln.startswith("|"):
            break
        table.append([c.strip() for c in ln.strip().strip("|").split("|")])
    drivers = [_COLUMNS[c] for c in table[0][1:]]
    assert sorted(drivers) == sorted(DRIVERS)
    wrong, seen, rows = [], set(), []
    for label, *cells in table[2:]:
        rows = _guide_rows(label) or rows                # "the same five ...": the row above
        assert len(cells) == 7, label
        for row in rows:
            if row not in M["set"]:
                wrong.append("%s: `%s` is not in the matrix" % (label, row))
                continue
            for drv, cell in zip(drivers, cells):
                says = "honours" if cell[:1] == "\u2192" else (cell.split() or [""])[0]
                want, own = _guide_cell(row, drv, label)
                if says != want:
                    wrong.append("%s-%s: the guide says %s, the matrix %s"
                                 % (row, drv, says or "nothing", want))
                if own:
                    seen.add((row, drv))
    wrong += ["%s: the guide has no row, or only part of it" % r for r in M["set"]
              if any((r, d) not in seen for d in DRIVERS)]
    assert wrong == [], "%d differences:\n%s" % (len(wrong), "\n".join(wrong))


# --------------------------------------------------------------------------- #
#  A3: arguments                                                              #
# --------------------------------------------------------------------------- #

_BOX = ("box", -0.1, 0.9, 1.1, 1.1)
_AFFINE = (0.0, 0.0, 0.0, -0.05)
# (sub-command and its valid arguments, the driver it is given to). `_FILE` is a new path.
_FILE = object()
FORMS = [
    (("grid", 1, "-origin", 0.0, 0.0, "-h", HC, "-cells", 8, 4), None),
    (("body", 5, "box", 1.5, 0.0, 2.0, 0.5, "-ppc", 2, "-mat", 1, "-rho", RHO), "contact"),
    (("particles", "-file", str(PARTICLE_SET)), "set"),
    (("particle", 900, 2, 1, RHO, 0.015625, "-x", 1.0625, 0.0625, "-lp", 0.0625, 0.0625), "contact"),
    (("shift", 1, 0.05, 0.0), "contact"),
    (("velocity", 1, "uniform", 0.1, 0.0), "contact"),
    (("velocity", 1, "sine", "x", "x", 0.1, 1.5, 0.0), "contact"),
    (("particleVelocity",) + (0.1, 0.0) * 48, "contact"),
    (("particleAcceleration",) + (0.1, 0.0) * 64, "implicit"),
    (("particleBodyForce",) + (0.1, 0.0) * 48, "contact"),
    (("particleBodyForce", "-clear"), "contact"),
    (("stress", 1, "uniform", -1.0e3, -2.0e3, 0.0), "contact"),
    (("stress", 1, "geostatic", 0.5, RHO, 9.81, 0.5), "contact"),
    (("stage", 2, 1), "stage"),
    (("gravity", 0.0, -9.81), "contact"),
    (("timeSeries", 7), "contact"),
    (("pforce", 1, "box", 0.0, 0.0, 1.0, 1.0, 10.0, 0.0), "implicit"),
    (("traction", "q", "ymax", 0.0, 0.9, 1.0, 1.1, 0.0, -500.0), "implicit"),
    (("plate", "ymax", 500.0), "implicit"),
    (("fix", "ymin", "xy"), "contact"),
    (("wall", "ymax", 0.3), "contact"),
    (("contact", 1, 2, "-mu", 0.3), "contact"),
    (("contact", "-clear"), "contact"),
    (("gridvel", "g", *_BOX, "v", "free", -0.05), "contact"),
    (("gridvel", "g", *_BOX, "v", "free", -0.05, "start", 0.0, "track", "y"), "contact"),
    (("gridvel", "g", *_BOX, "affine", *_AFFINE), "contact"),
    (("gridvel", "g", *_BOX, "affine", *_AFFINE, "ref", 0.0, 1.0), "contact"),
    (("gridvel", "a", "setAffine", *_AFFINE), "contact"),
    (("condForce", "a"), "implicit"),
    (("damping", "local", 0.3), "contact"),
    (("rayleigh", 5.0, 1.0e-3), "implicit"),
    (("flip", 0.5), "contact"),
    (("massCutoff", 1.0e-6), "contact"),
    (("safety", 0.4), "contact"),
    (("antiLocking", "fbar"), "contact"),
    (("kinematics", "small"), "contact"),
    (("emptyNodes", "exclude"), "implicit"),
    (("emptyNodes", "ghost", 1.0e-3), "implicit"),
    (("cut", 4.0, 3), "implicit"),
    (("tagBase", 500, 900), "implicit"),
    (("mode", "explicit"), "contact"),
    (("mode", "implicit", "-matrixFree"), "implicit"),
    (("solver", "matrixFree"), "implicit"),
    (("solver", "matrixFree", "-tol", 1.0e-8), "implicit"),
    (("twoPhase", 1, *TWO_PHASE), "implicit"),
    (("pfix", "ymax", 0.0), "routeS"),
    (("porePressure", 1, "uniform", 500.0), "routeS"),
    (("particlePressure",) + (100.0,) * 64, "routeS"),
    (("pressureBlend", 0.5), "routeS"),
    (("pressureCutoff", 0.1), "routeS"),
    (("units", "m", "N", "s"), "contact"),
    (("units", "m", "kN", "s", "-system", "kN_m_s"), "contact"),
    (("output", _FILE), "contact"),
    (("output", _FILE, "-every", 2), "contact"),
    (("output", "-close"), "contact"),
    (("analyze", 2, 1.0e-3), "contact"),
    (("analyze", 1, 0.01), "implicit"),
    (("analyze", 1, 0.01), "mfImplicit"),
    (("reset",), "contact"),
    (("info", "numParticles"), "contact"),
    (("info", "summary"), "contact"),
    (("info", "twoPhase", 1), "routeS"),
    (("criticalTimeStep",), "contact"),
    (("criticalTimeStep", "drainedPencil"), "routeS"),
    (("particleData", "x"), "contact"),
    (("debug", "activeNodes"), "contact"),
    (("debug", "threads"), "contact"),
    (("debug", "contact", "rows"), "contact"),
    (("debug", "reseed", "default"), "implicit"),
    (("debug", "shape1d", 0.25, 0.0625, 0.1), "contact"),
]
# `mpm particleResponse <args..>` hands every token to the material, so nothing is left over.
NO_FORM = {"particleResponse"}


def _form_id(f):
    words = [str(a) for a in f[0] if isinstance(a, str) and len(a) < 20]
    return "-".join([w.strip("-") for w in words] + [f[1]] * (f[0][0] == "analyze"))


def _form_deck(ops, drv):
    """The model that the form is given to, ready for `mpm analyze`."""
    if drv is None:                                      # `mpm grid`: no host yet
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        return
    if drv == "set":                                     # the grid and materials of the file
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        for t in (1, 2):
            ops.nDMaterial("ElasticIsotropic", t, 2.0e5, 0.3)
        ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.5, "-cells", 4, 4)
        return
    _build(ops, "explicit" if drv == "stage" else drv, mat=2 if drv == "stage" else 1)
    ops.mpm("gridvel", "a", "box", -0.1, -0.1, 1.1, 0.1, "affine", 0.0, 0.0, 0.0, 0.0)
    _analysis(ops, drv if drv != "stage" else "explicit")


_UNTOUCHED = {}                                          # the decks' own answers


def _three_steps(ops, drv):
    ops.mpm("analyze", 3, STEP.get(drv, STEP["explicit"])[1])
    return _state(ops)


@pytest.mark.parametrize("extra", [7.0, "stray"], ids=["number", "word"])
@pytest.mark.parametrize("form", FORMS, ids=_form_id)
def test_a3_an_extra_token_is_refused(form, extra, tmp_path):
    """A3: the form with one more token fails and names the sub-command. It changes nothing: the
    next steps are those of a deck that never saw it. The form as documented is accepted."""
    ops = _ops()
    args, drv = form
    if args[0] == "particles":
        pytest.importorskip("h5py")
    args = [str(tmp_path / "p.ladruno") if a is _FILE else a for a in args]
    _form_deck(ops, drv)
    call = lambda *more: ops.mpm(*args, *more)           # noqa: E731
    if drv is None:
        err, text = _try(lambda: call(extra))
        assert err is not None and _named(text, r"\bgrid\b"), text
    else:
        text = _refused(ops, lambda: call(extra), r"\b%s\b" % args[0])
    assert "Invalid String" not in text, text            # what the Python bridge reads a number as
    if drv is not None:
        if drv != "set":                                 # that deck has no body yet
            after = _three_steps(ops, drv)
            if drv not in _UNTOUCHED:
                _form_deck(ops, drv)
                _UNTOUCHED[drv] = _three_steps(ops, drv)
            assert after == _UNTOUCHED[drv], "refused, and applied all the same"
        _form_deck(ops, drv)
    err, text = _try(call)
    assert err is None, "the documented form is refused after it:\n" + text
    ops.wipe()


@pytest.mark.parametrize("stray", [7.0, 7], ids=["float", "int"])
def test_a3_two_phase_names_a_stray_number(stray):
    """In Python it was `unknown option 'Invalid String Input!'`. An unknown flag keeps its message
    (test_ladruno_mpm_twophase_refusals.py)."""
    ops = _ops()
    _build(ops, "implicit")
    text = _refused(ops, lambda: ops.mpm("twoPhase", 1, *TWO_PHASE, stray), r"\btwoPhase\b")
    assert 7.0 in _numbers(text), text
    ops.wipe()


def test_a3_every_subcommand_has_a_form():
    listed = {_sub(r) for r in M["set"] if not r[0].isupper()} | set(M["other"])
    assert {f[0][0] for f in FORMS} | NO_FORM == listed


def test_a3_fix_shows_the_joined_form():
    """R1: `fix ymin x y`, the stock OpenSees habit, fixed x only. The message shows
    `fix ymin xy`; the face stays free, bit for bit."""
    ops = _ops()
    out = []
    for slip in (False, True):
        _build(ops, "explicit", floor=False)
        if slip:
            text = _refused(ops, lambda: ops.mpm("fix", "ymin", "x", "y"), r"\bfix\b")
            assert re.search(r"fix\s+ymin\s+xy\b", text), text
        ops.mpm("analyze", *STEP["explicit"])
        out.append(_state(ops))
    assert out[0] == out[1]
    ops.wipe()


@pytest.mark.parametrize("args,field_", [(("gravity", 0.0, 0.0, -9.81), None),
                                         (("stress", 1, "uniform", -1.0e3, -2.0e3, -1.5e3, 0.0), "sig"),
                                         (("fix", "ymin", "y", "ymax", "y"), None),
                                         (("wall", "xmin", 0.3, "xmax", 0.3), None)],
                         ids=lambda v: v[0] if isinstance(v, tuple) else None)
def test_a3_the_slips_of_the_review(args, field_):
    """R1: a 3D gravity in 2D, sigma_zz given as a third stress, two faces in one command."""
    ops = _ops()
    _build(ops, "explicit", floor=False)
    _refused(ops, lambda: ops.mpm(*args), r"\b%s\b" % args[0])
    if field_:
        assert set(_l(ops.mpm("particleData", field_))) == {0.0}
    ops.wipe()


def _tcl_exe():
    exe = os.environ.get("LADRUNO_TCL_EXE")
    if exe:
        return exe if Path(exe).exists() else None
    cand = REPO / "dist" / "bin" / ("OpenSees.exe" if os.name == "nt" else "OpenSees")
    return str(cand) if cand.exists() else None


_TCL_FORMS = [                                           # (documented form, the slip)
    ("fix ymin xy", "fix ymin x y"),
    ("fix ymin y", "fix ymin y ymax y"),
    ("wall ymax 0.3", "wall ymax 0.3 xmax 0.3"),
    ("gravity 0.0 -9.81", "gravity 0.0 0.0 -9.81"),
    ("stress 1 uniform -1.0e3 -2.0e3 0.0", "stress 1 uniform -1.0e3 -2.0e3 -1.5e3 0.0"),
    ("stress 1 uniform -1.0e3 -2.0e3 0.0", "stress 1 uniform -1.0e3 -2.0e3 0.0 stray"),
]


def _run_tcl(exe, lines, folder):
    """Everything a deck prints; it must reach its last line."""
    deck = folder / "a3.tcl"
    deck.write_text("\n".join([*lines, "puts DECK-DONE", ""]), encoding="utf-8")
    # one stream: `puts` writes to stderr in some builds of OpenSees.exe
    out = subprocess.run([exe, str(deck)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         text=True, errors="replace", timeout=300, cwd=str(folder),
                         env=dict(os.environ, LADRUNO_OPENSEES_QUIET="1"),
                         stdin=subprocess.DEVNULL, check=False).stdout
    assert "DECK-DONE" in out, out[-3000:]
    return out


def test_a3_classic_tcl(tmp_path):
    """R1 in classic Tcl: each slip is an error that names the command, the particles keep a zero
    stress, and the documented form is accepted."""
    exe = _tcl_exe()
    if exe is None:
        pytest.skip("no OpenSees.exe (dist/bin or LADRUNO_TCL_EXE)")
    lines = ["model basic -ndm 2 -ndf 2", "nDMaterial ElasticIsotropic 1 2.0e6 0.25",
             "mpm grid 1 -origin 0.0 0.0 -h 0.25 -cells 8 4",
             "mpm body 1 box 0.0 0.0 1.0 1.0 -ppc 2 -mat 1 -rho 1700.0"]
    for k, (good, slip) in enumerate(_TCL_FORMS):
        lines += [f"puts \"SLIP {k}\"",
                  f"set bad [catch {{mpm {slip}}}]",
                  "puts END",
                  "set s 0.0; foreach v [mpm particleData sig] { set s [expr {$s + abs($v)}] }",
                  f"set ok [catch {{mpm {good}}}]",
                  f"puts \"ROW {k} $bad $s $ok\"",
                  "mpm stress 1 uniform 0.0 0.0 0.0"]
    out = _run_tcl(exe, lines, tmp_path)
    rows = [ln.split()[1:] for ln in out.splitlines() if ln.startswith("ROW ")]
    assert len(rows) == len(_TCL_FORMS)
    said = re.findall(r"SLIP \d+(.*?)END", out, re.S)
    wrong = [(slip, row) for (good, slip), row in zip(_TCL_FORMS, rows)
             if (row[1], float(row[2]), row[3]) != ("1", 0.0, "0")]
    assert wrong == [], out[-3000:]
    for (good, slip), text in zip(_TCL_FORMS, said):
        assert _named(text, r"\b%s\b" % slip.split()[0]), (slip, text)
    assert re.search(r"fix\s+ymin\s+xy\b", said[0]), said[0]


# --------------------------------------------------------------------------- #
#  A3: a number, or no text at all, where a text belongs                      #
# --------------------------------------------------------------------------- #

PLACEHOLDER = "Invalid String"                           # what the Python bridge reads a number as
_SLOT = object()                                         # the text under test
_BLOCKS = (0.0,) * 6
# The slots whose text is kept as given: a file or a unit. A number is refused, by the name of the slot.
STORED = {
    "units <L>": (("units", _SLOT, "N", "s"), "contact"),
    "units <F>": (("units", "m", _SLOT, "s"), "contact"),
    "units <T>": (("units", "m", "N", _SLOT), "contact"),
    "units -system": (("units", "m", "N", "s", "-system", _SLOT), "contact"),
    "output <path>": (("output", _SLOT), "contact"),
    "particles -file <path>": (("particles", "-file", _SLOT), "set"),
    "debug failDump <path>": (("debug", "failDump", _SLOT), "implicit"),
    "debug particleBlocks <path>": (("debug", "particleBlocks", 0, _SLOT, *_BLOCKS), "implicit"),
    "debug assemble <path>": (("debug", "assemble", _SLOT, 0.01), "implicit"),
}
# The slots that take one of a few words, and whose message repeats the word that was given.
WORDS = {
    "no grid": ((_SLOT, 1, 2.0), None),
    "sub-command": ((_SLOT, 1, 2.0), "contact"),
    "body": (("body", 5, _SLOT, 1.5, 0.0, 2.0, 0.5, "-ppc", 2, "-mat", 1, "-rho", RHO), "contact"),
    "velocity": (("velocity", 1, _SLOT, 0.1, 0.0), "contact"),
    "stress": (("stress", 1, _SLOT, -1.0e3, -2.0e3, 0.0), "contact"),
    "output -fields": (("output", _FILE, "-fields", _SLOT), "contact"),
    "debug": (("debug", _SLOT), "contact"),
}


def _fill(args, value, path="p.ladruno"):
    return [value if a is _SLOT else path if a is _FILE else a for a in args]


@pytest.mark.parametrize("slot", [*STORED, *WORDS])
def test_a3_a_number_where_a_text_belongs(slot, tmp_path, monkeypatch):
    """Python hands the engine a number as a number. It was stored as the file name or the unit
    `Invalid String Input!`, or shown as that. It is refused, as is the same number given as a text
    (all that Tcl has), and the message shows it. Nothing is written."""
    ops = _ops()
    monkeypatch.chdir(tmp_path)
    args, drv = {**STORED, **WORDS}[slot]
    for given in (7.25, 7, "7.25", 3.0e9, 1.0e-30):
        _form_deck(ops, drv)
        call = lambda: ops.mpm(*_fill(args, given))      # noqa: E731,B023
        if drv is None:
            err, text = _try(call)
            assert err is not None, "accepted: %r" % (given,)
        else:
            text = _refused(ops, call, "mpm")
        assert PLACEHOLDER not in text, text
        assert float(given) in _numbers(text), "%r is not shown: %s" % (given, text)
        if slot in STORED:
            assert all(w in text for w in slot.split()), "the slot is not named: " + text
    assert os.listdir(tmp_path) == []
    ops.wipe()


@pytest.mark.parametrize("slot", STORED)
def test_a3_a_text_that_starts_with_a_digit_is_kept(slot, tmp_path, monkeypatch):
    """`7a.ladruno` is a file name and `7a` could be a unit: only a whole number is refused."""
    ops = _ops()
    monkeypatch.chdir(tmp_path)
    args, drv = STORED[slot]
    name = "7a" if slot.startswith("units") else "7a.txt"
    if drv == "set":
        (tmp_path / name).write_bytes(PARTICLE_SET.read_bytes())
    _form_deck(ops, drv)
    err, text = _try(lambda: ops.mpm(*_fill(args, name)))
    assert err is None, text
    if slot.startswith(("units", "output")):
        if slot.startswith("units"):
            ops.mpm("output", "7a.txt")
        ops.mpm("analyze", 1, STEP["contact"][1])
        ops.mpm("output", "-close")
    if slot == "debug failDump <path>":
        assert int(ops.mpm("info", "failDump")) == 1
    else:
        assert (tmp_path / "7a.txt").stat().st_size > 0
    if slot.startswith("units"):
        h5py = pytest.importorskip("h5py")
        found = []
        with h5py.File(tmp_path / "7a.txt", "r", locking=False) as f:
            f.visititems(lambda _, o: found.extend(
                bytes(o.attrs[k][0]) for k in o.attrs if k.startswith("UNIT_")))
        assert b"7a" in found, found
    ops.wipe()


# more commands with a text in them, for the sweep below: options and hooks that no form of FORMS has
_MORE = [
    (("grid", 1, "-origin", 0.0, 0.0, "-h", HC, "-cells", 8, 4, "-basis", "gimp"), None),
    (("output", _FILE, "-every", 1, "-fields", "VELOCITY", "-compress", 1, "-flush", 0.0), "contact"),
    (("output", _FILE, "-dt", 0.1), "contact"),
    (("particle", 900, 2, 1, RHO, 0.015625, "-x", 1.0625, 0.0625, "-lp", 0.0625, 0.0625,
      "-v", 0.0, 0.0, "-s", 0.0, 0.0, 0.0), "contact"),
    (("gridvel", "g", *_BOX, "v", "free", -0.05, "profile", 0.0, 0.1, 1.0, "translate", "y"), "contact"),
    (("solver", "direct"), "implicit"),
    (("solver", "matrixFree", "-maxIter", 9, "-krylov", 9, "-restarts", 9, "-newmark", 0.5, 0.25,
      "-jvp", "tangent", "-precond", "block", "-openmp", 0), "implicit"),
    (("twoPhase", 1, "-Kf", 2.2e7, "-poro", 0.4, "-rhoF", 1.0e3, "-permH", 0.1, 0.1, "-gammaW", 1.0e4,
      "-alpha", 1.0, "-Ks", 1.0e10, "-stab", "auto", "-fluidBody", 0.0, 0.0, "-dynSeepage", "off"),
     "implicit"),
    (("particleResponse", "-size", "stress"), "contact"),
    (("info", "time"), "contact"),
    (("debug", "shape", 0.3, 0.3, "-lp", 0.06, 0.06, "-folded"), "contact"),
    (("debug", "shape1d", 0.25, 0.0625, 0.1, "-basis", "bspline2"), "contact"),
    (("debug", "failTrial", "off"), "contact"),
    (("debug", "contact", "record", "on"), "contact"),
    (("debug", "failAttempt", 1, 1, "afterTrial"), "implicit"),
    (("debug", "tangentCheck", 1.0e-4, 1.0e-6, "-antiLocking", "off"), "implicit"),
    (("debug", "failDump", _FILE, 5), "implicit"),
    (("debug", "particleBlocks", 0, _FILE, *_BLOCKS), "implicit"),
    (("debug", "assemble", _FILE, 0.01), "implicit"),
    (("debug", "routeSLimit", "on"), "routeS"),
    (("debug", "packVersion", 7), "contact"),
    (("debug", "affineCheck", *_AFFINE, 0.0, 0.0), "implicit"),
    (("debug", "trialStateless", 0, 1.0e-4), "contact"),
]


def _takes_a_number(args, i):
    """A number belongs there too: the name of a `gridvel` or of a `traction` is a label, a response
    is the material's to name, and `free` and `auto` stand for a number."""
    return (args[i] in ("free", "auto") or (i == 1 and args[0] in ("gridvel", "traction", "condForce"))
            or (args[0] == "particleResponse" and args[i] == "stress"))


def test_a3_no_argument_is_read_as_the_bridges_placeholder(tmp_path, monkeypatch):
    """Every text of every form, one at a time, becomes a number, None and a path object. None of
    them is stored or shown as `Invalid String Input!`. What is not a text is refused everywhere; a
    number, wherever only a text belongs."""
    ops = _ops()
    monkeypatch.chdir(tmp_path)
    wrong = []
    for args, drv in FORMS + _MORE:
        for i, word in enumerate(args):
            if not (isinstance(word, str) or word is _FILE):
                continue
            for given in (7.25, None, Path("q.ladruno")):
                call = _fill([_SLOT if k == i else a for k, a in enumerate(args)], given)
                _form_deck(ops, drv)
                err, text = _try(lambda: ops.mpm(*call))              # noqa: B023
                if err is None and drv is not None:                   # a name comes back in a message
                    text += _try(lambda: ops.mpm(*call))[1]           # noqa: B023
                    text += _try(lambda: ops.mpm("analyze", 1, 1.0e-3))[1]
                bad = (["accepted"] * (err is None and not (given == 7.25 and _takes_a_number(args, i)))
                       + ["placeholder"] * (PLACEHOLDER in text))
                if bad:
                    wrong.append((" ".join(map(str, call))[:90], ", ".join(bad)))
    ops.wipe()
    wrong += [(f, "written") for f in os.listdir(tmp_path)]
    assert wrong == [], "%d:\n%s" % (len(wrong), "\n".join("%s: %s" % w for w in wrong))


def test_a3_the_command_reads_a_text_in_one_place():
    """Every text goes through one reader, the only one that calls the interpreter's: a new
    sub-command cannot store the placeholder either."""
    if not COMMANDS.exists():
        pytest.skip("no source beside the tests")
    found = []
    for f in sorted(COMMANDS.parent.glob("*.*")):
        code = re.sub(r"//[^\n]*", "", f.read_text(encoding="utf-8", errors="replace"))
        found += [f.name] * len(re.findall(r"\bOPS_GetString(?:Copy)?\s*\(", code))
    assert found == [COMMANDS.name]


def test_a3_a_text_in_classic_tcl(tmp_path):
    """Tcl hands every argument over as a text. A number is refused in the same slots as in Python,
    and a text that starts with a digit is kept."""
    exe = _tcl_exe()
    if exe is None:
        pytest.skip("no OpenSees.exe (dist/bin or LADRUNO_TCL_EXE)")
    lines = ["model basic -ndm 2 -ndf 2", "nDMaterial ElasticIsotropic 1 2.0e6 0.25",
             "mpm grid 1 -origin 0.0 0.0 -h 0.25 -cells 8 4", "mpm mode implicit",
             "mpm body 1 box 0.0 0.0 1.0 1.0 -ppc 2 -mat 1 -rho 1700.0", "mpm fix ymin xy",
             "constraints Transformation", "numberer RCM", "system UmfPack", "algorithm Newton",
             "test NormUnbalance 1.0e-6 40", "integrator Newmark 0.5 0.25", "analysis Transient"]
    slots = {**STORED, **WORDS}
    del slots["no grid"]
    kept = [s for s in STORED if s != "particles -file <path>"]        # that file must exist
    for s, (args, _) in slots.items():
        bad, good = (" ".join(map(str, _fill(args, v))) for v in ("7.25", "7a"))
        lines += ['puts "SLOT"', "set bad [catch {mpm %s}]" % bad, "puts END",
                  "set ok [catch {mpm %s}]" % good if s in kept else "set ok 0", 'puts "ROW $bad $ok"']
    lines += ["mpm gridvel 7.25 box -0.1 -0.1 1.1 0.1 v 0.0 0.0", "mpm analyze 1 0.01",
              'puts "FORCE [llength [mpm condForce 7.25]]"', "mpm output -close"]
    out = _run_tcl(exe, lines, tmp_path)
    said = re.findall(r"SLOT(.*?)END", out, re.S)
    rows = [ln.split()[1:] for ln in out.splitlines() if ln.startswith("ROW ")]
    assert len(said) == len(rows) == len(slots)
    wrong = [(s, row, text) for s, row, text in zip(slots, rows, said)
             if row != ["1", "0"] or 7.25 not in _numbers(text)
             or (s in STORED and not all(w in text for w in s.split()))]
    assert wrong == [], "\n".join(map(str, wrong))
    assert "FORCE 2" in out, out[-3000:]
    assert not (tmp_path / "7.25").exists()


# --------------------------------------------------------------------------- #
#  A4: loads on the grid face (R7) and drainage at it (R8)                    #
# --------------------------------------------------------------------------- #

Q = 1000.0


def _column(ops, drv, gap=0.0, n=4, empty=4, high=1.0, ppc=2, two=False):
    """A body n cells wide on the floor, with `empty` cells beside it. Its top is `gap` below the
    grid's top face. No gravity."""
    _model(ops, cells=(n + empty, round(high / HC)))
    _mode(ops, drv)
    ops.mpm("body", 1, "box", 0.0, 0.0, n * HC, high - gap, "-ppc", ppc, "-mat", 1, "-rho", RHO)
    if two:
        ops.mpm("twoPhase", 1, *TWO_PHASE)
    ops.mpm("fix", "ymin", "xy")


def _load(ops, kind, to=1.0):
    if kind == "traction":
        ops.mpm("traction", "q", "ymax", 0.0, 0.4, to, 1.1, 0.0, -Q)
    else:
        ops.mpm("plate", "ymax", Q)


def _step_twice(ops, drv):
    """Two calls, so a warning per call instead of per epoch shows as two."""
    _analysis(ops, drv)
    dt = {"explicit": 1.0e-3, "routeS": 1.0e-3, "implicit": 0.01, "quasiStatic": 0.25}[drv]
    return _try(lambda: [ops.mpm("analyze", 1, dt) for _ in range(2)])


BOTH = ["explicit", "quasiStatic"]                       # "in both modes": F (route S) and A
KIND = {"traction": r"\btractions?\b", "plate": r"\bplates?\b"}


@pytest.mark.parametrize("drv", BOTH)
@pytest.mark.parametrize("kind", KIND)
def test_a4_an_exact_box_is_silent(kind, drv):
    ops = _ops()
    _column(ops, drv)
    _load(ops, kind)
    err, text = _step_twice(ops, drv)
    assert err is None, text
    assert _named(text, KIND[kind]) == []
    ops.wipe()


@pytest.mark.parametrize("drv", BOTH)
@pytest.mark.parametrize("where,n,over", [("body", 4, 0.25), ("grid", 40, 0.25),
                                          ("body", 240, 2.0), ("grid", 240, 2.0)],
                         ids=["body-h/4", "grid-h/4", "body-2h", "grid-2h"])
def test_a4_an_overhang_warns_with_its_share(where, n, over, drv):
    """R7: the box reaches `over` cells past the edge of the body (`body`: over empty cells;
    `grid`: the body ends at the grid's edge). The warning gives the share of the load with no
    particle under it, over / (n + over). The bodies are n cells wide so that more than 99 % of
    the load still reaches nodes with mass; below that R7 refuses (next test)."""
    ops = _ops()
    _column(ops, drv, n=n, empty=4 if where == "body" else 0, high=1.0 if n == 4 else 0.5)
    _load(ops, "traction", n * HC + over * HC)
    err, text = _step_twice(ops, drv)
    assert err is None, text
    said = _named(text, KIND["traction"], "WARNING")
    assert len(said) == 1, "one warning per epoch:\n" + text
    assert _has_number(said[0], over / (n + over)), said[0]
    ops.wipe()


@pytest.mark.parametrize("drv", BOTH)
def test_a4_an_overhang_that_loses_the_load_is_refused(drv):
    """R7's 99 % rule: 2 h past a body 4 cells wide, a quarter of the load is on nodes with no
    mass."""
    ops = _ops()
    _column(ops, drv)
    _load(ops, "traction", 1.0 + 2.0 * HC)
    _analysis(ops, drv)
    _refused(ops, lambda: ops.mpm("analyze", 1, STEP[drv][1] / 2), KIND["traction"])
    ops.wipe()


@pytest.mark.parametrize("drv", BOTH)
@pytest.mark.parametrize("kind", KIND)
def test_a4_a_gap_of_half_a_cell_warns(kind, drv):
    ops = _ops()
    _column(ops, drv, gap=0.5 * HC)
    _load(ops, kind)
    err, text = _step_twice(ops, drv)
    assert err is None, text
    said = _named(text, KIND[kind], "WARNING")
    assert len(said) == 1, "one warning per epoch:\n" + text
    assert _has_number(said[0], 0.5, 0.5 * HC), said[0]
    ops.wipe()


@pytest.mark.parametrize("drv", BOTH)
@pytest.mark.parametrize("kind", KIND)
def test_a4_a_gap_below_the_limit_is_silent(kind, drv):
    """0.2 h, under R7's 0.25 h: the surface is the particles' edge, not their centres."""
    ops = _ops()
    _column(ops, drv, gap=0.2 * HC, ppc=5)
    _load(ops, kind)
    err, text = _step_twice(ops, drv)
    assert err is None, text
    assert _named(text, KIND[kind]) == []
    ops.wipe()


@pytest.mark.parametrize("drv", BOTH)
@pytest.mark.parametrize("kind", KIND)
def test_a4_a_gap_with_no_active_node_is_refused(kind, drv):
    """1.5 h: no node of the face has mass, so the load would reach nothing."""
    ops = _ops()
    _column(ops, drv, gap=1.5 * HC)
    _load(ops, kind)
    _analysis(ops, drv)
    _refused(ops, lambda: ops.mpm("analyze", 1, STEP[drv][1] / 2), KIND[kind])
    ops.wipe()


@pytest.mark.parametrize("drv", ["routeS", "implicit"])
@pytest.mark.parametrize("gap", [0.0, 0.5], ids=["flush", "half-a-cell"])
def test_a4_a_drained_face_away_from_the_surface(gap, drv):
    """R8: `mpm pfix` drains at the grid face. Flush: silent. Half a cell away: one warning."""
    ops = _ops()
    _column(ops, drv, gap=gap * HC, two=True)
    ops.mpm("gravity", 0.0, -9.81)
    ops.mpm("pfix", "ymax", 0.0)
    err, text = _step_twice(ops, drv)
    assert err is None, text
    said = _named(text, r"\bpfix\b", "WARNING")
    assert len(said) == (1 if gap else 0), text
    if gap:
        assert _has_number(said[0], 0.5, 0.5 * HC), said[0]
    ops.wipe()


# --------------------------------------------------------------------------- #
#  R4, R5, R6                                                                 #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("drv", DRIVERS)
@pytest.mark.parametrize("moves", [("start", 0.0), ("start", 0.0, "track", "y"),
                                   ("profile", 0.0, 0.0, 1.0, "translate", "y")],
                         ids=["start", "track", "translate"])
def test_r4_an_empty_box_that_moves_or_starts_is_accepted(moves, drv):
    """R4: a box with `start`, `track`, `translate` or `profile` may meet its nodes later. One with
    `start` alone never moves, so it never will: accepted, with a warning."""
    ops = _ops()
    _build(ops, drv)
    ops.mpm("gridvel", "lid", "box", -0.1, 0.90, 1.1, 0.95, "v", "free", -0.05, *moves)
    _analysis(ops, drv)
    err, text = _try(lambda: ops.mpm("analyze", 1, STEP[drv][1]))
    assert err is None, text
    if moves == ("start", 0.0):
        assert len(_named(text, r"\bgridvel\b", "WARNING")) == 1, text
    ops.wipe()


def test_a_number_is_a_gridvel_name_too():
    """`gridvel 1` then `condForce 1` in Python, where the engine reads a number and a text apart."""
    ops = _ops()
    got = []
    for names in (("left", "right"), (1, 2)):
        _build(ops, "implicit", floor=False)
        for name, x0, x1 in zip(names, (-0.1, 0.4), (0.4, 1.1)):
            ops.mpm("gridvel", name, "box", x0, -0.1, x1, 0.1, "v", 0.0, 0.0)
        _analysis(ops, "implicit")
        ops.mpm("analyze", 1, STEP["implicit"][1])
        got.append([_l(ops.mpm("condForce", name)) for name in names])
    assert got[0][0] != got[0][1]
    for text, number in zip(*got):
        assert number == pytest.approx(text, rel=1e-9)
    ops.wipe()


@pytest.mark.parametrize("args", [("velocity", 9, "uniform", 1.0, 0.0),
                                  ("velocity", 9, "sine", "x", "x", 1.0, 1.0, 0.0),
                                  ("stress", 9, "uniform", -1.0, -1.0, 0.0),
                                  ("stress", 9, "geostatic", 1.0, 2000.0, 10.0, 0.5),
                                  ("shift", 9, 0.1, 0.1), ("porePressure", 9, "uniform", 5.0),
                                  ("pforce", 9, "box", 0.0, 0.0, 1.0, 1.0, 1.0, 0.0)],
                         ids=lambda a: "-".join(str(x) for x in a[:3:2]))
def test_r5_a_body_with_no_particle_is_refused(args):
    ops = _ops()
    _build(ops, "implicit", two=args[0] == "porePressure")
    text = _refused(ops, lambda: ops.mpm(*args), r"\b%s\b" % args[0])
    assert any(re.search(r"\b9\b", m) for m in _messages(text)), "the body is not named: " + text
    ops.wipe()


@pytest.mark.parametrize("drv", DRIVERS)
def test_r5_two_phase_on_a_body_with_no_particle_is_refused_at_analyze(drv):
    """R5: a typo in the body id gave a dry run. The command itself may come before the body."""
    ops = _ops()
    _build(ops, drv)

    def give_and_run():
        ops.mpm("twoPhase", 9, *TWO_PHASE)
        _analysis(ops, drv)
        ops.mpm("analyze", 1, STEP[drv][1])
    text = _refused(ops, give_and_run, _word("twoPhase"))
    assert any(re.search(r"\b9\b", m) for m in _named(text, _word("twoPhase"))), text
    ops.wipe()


@pytest.mark.parametrize("drv", ["routeS", "implicit"])
def test_r5_two_phase_may_come_before_the_body(drv):
    ops = _ops()
    out = []
    for first in (False, True):
        _model(ops)
        _mode(ops, drv)
        for what in (("twoPhase", "body") if first else ("body", "twoPhase")):
            if what == "body":
                ops.mpm("body", 1, "box", 0.0, 0.0, 1.0, 1.0, "-ppc", 2, "-mat", 1, "-rho", RHO)
            else:
                ops.mpm("twoPhase", 1, *TWO_PHASE)
        ops.mpm("fix", "ymin", "xy")
        ops.mpm("gravity", 0.0, -9.81)
        _analysis(ops, drv)
        ops.mpm("analyze", 2, STEP[drv][1])
        out.append(_state(ops))
    assert out[0] == out[1]
    ops.wipe()


def _seed(ops, *shape, body=1, ppc=2):
    got = []
    err, text = _try(lambda: got.append(
        ops.mpm("body", body, *shape, "-ppc", ppc, "-mat", 1, "-rho", RHO)))
    assert err is None, text
    return int(got[0]), _named(text, r"\bbody\b", "WARNING")


@pytest.mark.parametrize("shape,count,asked,seeded", [
    (("box", 1.25, 0.0, 3.0, 1.0), 48, 1.75, 0.75),
    (("box", 0.0, -0.5, 1.0, 0.5), 32, 1.0, 0.5),
    (("box", 3.0, 0.0, 4.0, 1.0), 0, 1.0, 0.0),
    (("disc", 2.0, 0.5, 0.25), None, math.pi / 16.0, None),
], ids=["side", "floor", "outside", "disc"])
def test_r6_a_clipped_body_warns(shape, count, asked, seeded):
    """R6: the warning gives the requested and the seeded area. The return value is the count."""
    ops = _ops()
    _model(ops)
    n, said = _seed(ops, *shape)
    assert count is None or n == count
    assert n == _n(ops)
    assert len(said) == 1, "no warning, or more than one"
    seeded = n * (HC / 2) ** 2 if seeded is None else seeded
    numbers = _numbers(said[0])
    for area in (asked, seeded):
        assert any(abs(v - area) <= 0.01 * asked for v in numbers), (area, said[0])
    ops.wipe()


def test_r6_a_clipped_body_warns_in_3d():
    ops = _ops()
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("ElasticIsotropic", 1, E, NU)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, 0.0, "-h", 0.5, "-cells", 2, 2, 2)
    n, said = _seed(ops, "box", 0.0, 0.0, 0.0, 3.0, 1.0, 1.0)
    assert n == 64 and len(said) == 1
    assert {3.0, 1.0} <= {round(v, 6) for v in _numbers(said[0])}, said[0]
    ops.wipe()


def test_r6_bodies_that_fit_are_silent():
    """Flush with the grid, and side by side: a lattice step apart is not an overlap."""
    ops = _ops()
    _model(ops)
    assert _seed(ops, "box", 0.0, 0.0, 1.0, 1.0) == (64, [])
    assert _seed(ops, "box", 1.0, 0.0, 2.0, 1.0, body=2) == (64, [])
    ops.wipe()


@pytest.mark.parametrize("lo,twice", [(0.0, 64), (0.75, 16)], ids=["all", "part"])
def test_r6_seeding_twice_on_the_same_place_warns(lo, twice):
    ops = _ops()
    _model(ops)
    _seed(ops, "box", 0.0, 0.0, 1.0, 1.0)
    n, said = _seed(ops, "box", lo, 0.0, lo + 1.0, 1.0, body=2)
    assert n == 64 and len(said) == 1, "no warning, or more than one"
    assert float(twice) in _numbers(said[0]), said[0]
    ops.wipe()
