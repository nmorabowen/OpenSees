"""WP-1435 harness: what test_ladruno_mpm_admission.py and test_ladruno_mpm_arguments.py share.

The matrix file, one small deck per step driver, and the reading of the engine's messages. All decks
are 2D, h = 0.25, tens of particles, a few steps.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pytest

TESTS = Path(__file__).resolve().parent
REPO = TESTS.parent
sys.path.insert(0, str(TESTS))
import ladruno_mpm_harness as H  # noqa: E402

MATRIX = TESTS / "mpm_admission_matrix.txt"
COMMANDS = REPO / "SRC" / "domain" / "pattern" / "ladrunoMPM" / "OPS_LadrunoMPM.cpp"

EXPLICIT = ("explicit", "contact", "routeS")
STATIC = ("quasiStatic", "mfQuasiStatic")
MATRIX_FREE = ("mfImplicit", "mfQuasiStatic")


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


def _build(ops, drv, two=False, stack=False, floor=True, mat=1, basis="gimp", cells=(8, 4)):
    """A 1 m x 1 m block on the floor, its top on the grid's top face, under inclined gravity.
    `contact`, or `stack`: two blocks, one on the other (only `contact` gets the row)."""
    _model(ops, cells=cells, basis=basis)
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
