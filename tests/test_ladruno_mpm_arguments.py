"""WP-1435 (program #1075), gate A3: what `mpm` does with its arguments.

Every sub-command reads each argument or refuses it; a refusal names the sub-command and the slot, and
changes nothing. Written from the brief (Ladruno_implementation/1435_mpm_refuse_or_honour.md), the user
guide and the behaviour of the build before this WP.

* One extra trailing token on any sub-command is refused. The cases of the brief's R1 also run in
  classic Tcl.
* A number (or a Python object) where a text belongs is refused, or stored, as what the user typed.
* An empty text is refused in every slot. So is a word of which only the first letter was read, and a
  value that did nothing; a response that no particle answers warns.

What a setting does in each step driver is test_ladruno_mpm_admission.py.
"""
from __future__ import annotations

import math
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ladruno_mpm_admission_harness import (  # noqa: E402
    COMMANDS, HC, M, REPO, RHO, STEP, TESTS, TWO_PHASE,
    _analysis, _build, _l, _model, _named, _numbers, _ops, _refused, _state, _sub, _try)

pytestmark = pytest.mark.zone_a

PARTICLE_SET = TESTS / "data" / "mpm" / "particle_set_v1.h5"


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
    (("baseAcceleration", "x", 7), "contact"),
    (("baseAcceleration", "y", 7, "-factor", 9.81, "-start", 0.5), "implicit"),
    (("baseAcceleration", "off"), "contact"),
    (("pforce", 1, "box", 0.0, 0.0, 1.0, 1.0, 10.0, 0.0), "implicit"),
    (("traction", "q", "ymax", 0.0, 0.9, 1.0, 1.1, 0.0, -500.0), "implicit"),
    (("plate", "ymax", 500.0), "implicit"),
    (("fix", "ymin", "xy"), "contact"),
    (("wall", "ymax", 0.3), "contact"),
    (("tie", "x"), "sides"),
    (("tie", "off"), "contact"),
    (("contact", 1, 2, "-mu", 0.3), "contact"),
    (("contact", "-clear"), "contact"),
    (("gridvel", "g", *_BOX, "v", "free", -0.05), "contact"),
    (("gridvel", "g", *_BOX, "v", "free", -0.05, "start", 0.0, "track", "y"), "contact"),
    (("gridvel", "g", *_BOX, "affine", *_AFFINE), "contact"),
    (("gridvel", "g", *_BOX, "affine", *_AFFINE, "ref", 0.0, 1.0), "contact"),
    (("gridvel", "a", "setAffine", *_AFFINE), "contact"),
    (("condForce", "a"), "implicit"),
    (("seam", "s", "-nodes", 101, "-k", "auto", "-alpha", 1.0e3, "-enforce", "penalty"), "seam"),
    (("seam", "s", "-nodes", 101, "-dofs", 1, 2, "-k", 1.0e6), "seam"),
    (("seam", "s", "-nodes", 101, "-free"), "seam"),
    (("seam", "r", "-remove"), "seam"),
    (("damping", "local", 0.3), "contact"),
    (("rayleigh", 5.0, 1.0e-3), "implicit"),
    (("flip", 0.5), "contact"),
    (("massCutoff", 1.0e-6), "contact"),
    (("safety", 0.4), "contact"),
    (("antiLocking", "fbar"), "contact"),
    (("kinematics", "small"), "contact"),
    (("tangent", "reduced"), "implicit"),
    (("opening", "closed"), "stage"),
    (("emptyNodes", "exclude"), "implicit"),
    (("emptyNodes", "ghost", 1.0e-3), "implicit"),
    (("cut", 4.0, 3), "implicit"),
    (("tagBase", 500, 900), "implicit"),
    (("mode", "explicit"), "contact"),
    (("mode", "implicit", "-matrixFree"), "implicit"),
    (("solver", "matrixFree"), "implicit"),
    (("solver", "matrixFree", "-tol", 1.0e-8), "implicit"),
    (("solver", "matrixFree", "-precond", "twoLevel", "-coarseIncrements", 0, "-coarseAfter", 10), "implicit"),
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
    (("debug", "seam"), "seam"),
    (("debug", "seam", "ties"), "seam"),
    (("debug", "seamCheck", 1.0e-7), "seam"),
    (("debug", "coarseCheck"), "mfImplicit"),
    (("debug", "coarseCheck", 1), "mfImplicit"),
    (("debug", "shape1d", 0.25, 0.0625, 0.1), "contact"),
]
# `mpm particleResponse <args..>` hands every token to the material, so nothing is left over.
NO_FORM = {"particleResponse"}


def _form_id(f):
    words = [str(a) for a in f[0] if isinstance(a, str) and len(a) < 20]
    return "-".join([w.strip("-") for w in words] + [f[1]] * (f[0][0] == "analyze")
                    + ["on"] * (f[0][-2:] == ("coarseCheck", 1)))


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
    if drv == "sides":                                   # nothing acts on xmin or xmax, so they can be tied
        _model(ops)
        ops.mpm("body", 1, "box", 0.0, 0.0, 2.0, 1.0, "-ppc", 2, "-mat", 1, "-rho", RHO)
        ops.mpm("fix", "ymin", "xy")
        ops.mpm("gravity", 2.0, -9.81)
        return
    run = {"stage": "explicit", "seam": "implicit"}.get(drv, drv)
    _build(ops, run, mat=2 if drv == "stage" else 1)
    ops.mpm("gridvel", "a", "box", -0.1, -0.1, 1.1, 0.1, "affine", 0.0, 0.0, 0.0, 0.0)
    if drv == "seam":                                    # two fixed FE nodes, the first in the row `r`
        for tag, x in ((100, 0.55), (101, 0.8)):
            ops.node(tag, x, 0.55)
            ops.fix(tag, 1, 1)
        ops.mpm("seam", "r", "-nodes", 100)
    _analysis(ops, run)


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
    ("velocity 1 sine x y 0.1 1.5 0.0", "velocity 1 sine xy xfoo 0.1 1.5 0.0"),
    ("pforce 1 box 0.0 0.0 1.0 1.0 1.0 0.0", "pforce 1 box 5.0 5.0 6.0 6.0 1.0 0.0"),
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
    """A number belongs there too: the name of a `gridvel`, a `traction` or a `seam` is a label, a
    response is the material's to name, and `free` and `auto` stand for a number."""
    return (args[i] in ("free", "auto")
            or (i == 1 and args[0] in ("gridvel", "traction", "condForce", "seam"))
            or (args[0] == "particleResponse" and args[i] == "stress"))


def _between(text, start, stop):
    assert text.count(start) == 1, start
    return text.split(start)[1].split(stop)[0]


def test_the_info_usage_names_every_query():
    """The refusal of an unknown `mpm info` lists every name that the source accepts, and each one answers. Every
    sub-command, `mpm seam` with them, is in the header of the command file."""
    if not COMMANDS.exists():
        pytest.skip("no source beside the tests")
    src, implicit = (f.read_text(encoding="utf-8", errors="replace")
                     for f in (COMMANDS, COMMANDS.parent / "LadrunoMPMImplicit.cpp"))
    names = set(re.findall(r'\bw == "(\w+)"', _between(implicit, "\nLadrunoMPMPattern::infoCounter(", "\n}")))
    names |= set(re.findall(r'\bwhat == "(\w+)"', _between(src, '  if (sub == "info") {', "\n  }\n")))
    names |= set(re.findall(r'a\[1\] == "(\w+)"', _between(src, '(sub == "info" && a.size() > 1 && (', "(sub ==")))
    assert len(names) > 30, sorted(names)
    ops = _ops()
    _build(ops, "implicit", two=True)
    err, text = _try(lambda: ops.mpm("info", "no-such-name"))
    assert err is not None
    listed = set(re.findall(r"\w+", _named(text, "mpm info")[0].split("info -- ")[1]))
    assert sorted(names - listed) == [] and sorted(listed - names) == ["body", "or"], text
    for name in sorted(names):
        err, text = _try(lambda: ops.mpm("info", *((name, 1) if name == "twoPhase" else (name,))))      # noqa: B023
        assert err is None, text
    ops.wipe()
    header = src.split("#include")[0]
    missing = [s for s in sorted({_sub(r) for r in M["set"] if not r[0].isupper()} | set(M["other"]))
               if not re.search(r"^//.*\bmpm %s\b|^//.*\| (mpm )?%s\b" % (s, s), header, re.M)]
    assert missing == [], "not in the header of %s" % COMMANDS.name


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


_TCL_IMPLICIT = [
    "model basic -ndm 2 -ndf 2", "nDMaterial ElasticIsotropic 1 2.0e6 0.25",
    "mpm grid 1 -origin 0.0 0.0 -h 0.25 -cells 8 4", "mpm mode implicit",
    "mpm body 1 box 0.0 0.0 1.0 1.0 -ppc 2 -mat 1 -rho 1700.0", "mpm fix ymin xy",
    "constraints Transformation", "numberer RCM", "system UmfPack", "algorithm Newton",
    "test NormUnbalance 1.0e-6 40", "integrator Newmark 0.5 0.25", "analysis Transient"]


def test_a3_a_text_in_classic_tcl(tmp_path):
    """Tcl hands every argument over as a text. A number is refused in the same slots as in Python,
    and a text that starts with a digit is kept."""
    exe = _tcl_exe()
    if exe is None:
        pytest.skip("no OpenSees.exe (dist/bin or LADRUNO_TCL_EXE)")
    lines = [*_TCL_IMPLICIT]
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
#  A3: an empty text                                                          #
# --------------------------------------------------------------------------- #

# Every slot that takes a text, by the name that the refusal gives it. An unset variable arrives as "".
EMPTY = {
    **STORED,
    "grid -basis <basis>": (("grid", 1, "-origin", 0.0, 0.0, "-h", HC, "-cells", 8, 4, "-basis", _SLOT), None),
    "body <shape>": WORDS["body"],
    "velocity <kind>": WORDS["velocity"],
    "velocity sine <comp>": (("velocity", 1, "sine", _SLOT, "x", 0.1, 1.5, 0.0), "contact"),
    "velocity sine <axis>": (("velocity", 1, "sine", "x", _SLOT, 0.1, 1.5, 0.0), "contact"),
    "stress <kind>": WORDS["stress"],
    "fix <face>": (("fix", _SLOT, "xy"), "contact"),
    "fix <components>": (("fix", "ymin", _SLOT), "contact"),
    "wall <face>": (("wall", _SLOT, 0.3), "contact"),
    "pfix <face>": (("pfix", _SLOT, 0.0), "implicit"),
    "plate <face>": (("plate", _SLOT, 500.0), "implicit"),
    "traction <name>": (("traction", _SLOT, "ymax", 0.0, 0.9, 1.0, 1.1, 0.0, -500.0), "implicit"),
    "traction <face>": (("traction", "q", _SLOT, 0.0, 0.9, 1.0, 1.1, 0.0, -500.0), "implicit"),
    "gridvel <name>": (("gridvel", _SLOT, *_BOX, "v", "free", -0.05), "implicit"),
    "gridvel v": (("gridvel", "g", *_BOX, "v", "free", _SLOT), "implicit"),
    "gridvel track <axis>": (("gridvel", "g", *_BOX, "v", "free", -0.05, "start", 0.0, "track", _SLOT),
                             "implicit"),
    "gridvel translate <axis>": (("gridvel", "g", *_BOX, "v", "free", -0.05, "start", 0.0, "translate", _SLOT),
                                 "implicit"),
    "condForce <name>": (("condForce", _SLOT), "implicit"),
    "mode <mode>": (("mode", _SLOT), "implicit"),
    "solver <solver>": (("solver", _SLOT), "implicit"),
    "solver -jvp <kind>": (("solver", "matrixFree", "-jvp", _SLOT), "implicit"),
    "solver -precond <kind>": (("solver", "matrixFree", "-precond", _SLOT), "implicit"),
    "emptyNodes <treatment>": (("emptyNodes", _SLOT), "implicit"),
    "antiLocking <method>": (("antiLocking", _SLOT), "implicit"),
    "kinematics <kind>": (("kinematics", _SLOT), "implicit"),
    "tangent <matrix>": (("tangent", _SLOT), "implicit"),
    "opening <switch>": (("opening", _SLOT), "implicit"),
    "seam <name>": (("seam", _SLOT, "-nodes", 101), "seam"),
    "twoPhase -stab": (("twoPhase", 1, *TWO_PHASE, "-stab", _SLOT), "implicit"),
    "output -fields <field>": (("output", _FILE, "-fields", _SLOT), "contact"),
    "particleData <field>": (("particleData", _SLOT), "contact"),
    "particleResponse <response>": (("particleResponse", _SLOT), "contact"),
    "info <name>": (("info", _SLOT), "contact"),
    "criticalTimeStep <drainedPencil | undrainedPencil>": (("criticalTimeStep", _SLOT), "contact"),
    "debug <query>": (("debug", _SLOT), "contact"),
    "debug contact <query>": (("debug", "contact", _SLOT), "contact"),
}


@pytest.mark.parametrize("slot", EMPTY)
def test_a3_an_empty_text_is_refused(slot, tmp_path, monkeypatch):
    """`fix ymin ""` fixed nothing and `units m N s -system ""` stored nothing, both with success. An
    empty or a blank text is refused, by the name of the slot, and nothing is written."""
    ops = _ops()
    monkeypatch.chdir(tmp_path)
    args, drv = EMPTY[slot]
    for given in ("", "  "):
        _form_deck(ops, drv)
        call = lambda: ops.mpm(*_fill(args, given))      # noqa: E731,B023
        if drv is None:
            err, text = _try(call)
            assert err is not None, "accepted: %r" % given
        else:
            text = _refused(ops, call, r"\bempty\b")
        assert all(w in text for w in ["empty", *slot.split()]), "the slot is not named: " + text
    assert os.listdir(tmp_path) == []
    ops.wipe()


def test_a3_an_empty_text_is_refused_in_every_form(tmp_path, monkeypatch):
    """Every text of every form, one at a time, and one empty text after every form."""
    ops = _ops()
    monkeypatch.chdir(tmp_path)
    wrong = []
    for args, drv in FORMS + _MORE:
        spots = [i for i, a in enumerate(args) if isinstance(a, str) or a is _FILE]
        for i in [*spots, len(args)]:
            call = _fill([_SLOT if k == i else a for k, a in enumerate([*args, None][:max(i + 1, len(args))])], "")
            _form_deck(ops, drv)
            err, text = _try(lambda: ops.mpm(*call))                  # noqa: B023
            named = i == 0 or _named(text, r"\b%s\b" % args[0])
            # after a form it is one argument too many, or one value too many in a list of numbers
            if err is None or not named or (i < len(args) and "empty" not in text):
                wrong.append("%r: %s" % (call[:12], text.strip() or "accepted"))
    ops.wipe()
    wrong += ["written: " + f for f in os.listdir(tmp_path)]
    assert wrong == [], "%d:\n%s" % (len(wrong), "\n".join(wrong))


def test_a3_an_empty_text_in_classic_tcl(tmp_path):
    """The same slots, with `""` and `{ }`. A response that no particle answers warns there too."""
    exe = _tcl_exe()
    if exe is None:
        pytest.skip("no OpenSees.exe (dist/bin or LADRUNO_TCL_EXE)")
    slots = {s: a for s, (a, drv) in EMPTY.items() if drv is not None}
    lines = [*_TCL_IMPLICIT]
    for args in slots.values():
        for given in ('""', "{ }"):
            lines += ['puts "SLOT"', "set bad [catch {mpm %s}]" % " ".join(map(str, _fill(args, given))),
                      "puts END", 'puts "ROW $bad"']
    lines += ['puts "ASK"', "set r [mpm particleResponse nonsense]", 'puts "ANSWER [llength $r] END"']
    out = _run_tcl(exe, lines, tmp_path)
    ask = re.findall(r"ASK(.*?)ANSWER 0 END", out, re.S)
    assert len(ask) == 1 and len(_named(ask[0], r"['`]nonsense['`]", "WARNING")) == 1, out[-1500:]
    said = re.findall(r"SLOT(.*?)END", out, re.S)
    rows = [ln.split()[1] for ln in out.splitlines() if ln.startswith("ROW ")]
    names = [s for s in slots for _ in range(2)]
    assert len(said) == len(rows) == len(names)
    wrong = [(s, bad, text) for s, bad, text in zip(names, rows, said)
             if bad != "1" or not all(w in text for w in ["empty", *s.split()])]
    assert wrong == [], "\n".join(map(str, wrong))


# --------------------------------------------------------------------------- #
#  A3: a word read by its first letter, a value that does nothing             #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("slot,word", [("<comp>", "xy"), ("<comp>", "xfoo"), ("<comp>", "z"),
                                       ("<axis>", "yes"), ("<axis>", "xmin"), ("<axis>", "X")])
def test_a3_velocity_sine_reads_the_whole_word(slot, word):
    """`velocity 1 sine xy xfoo ..` used the first letter of each word. Only `x` and `y` are axes of
    a 2D model; the refusal names the slot and the word."""
    ops = _ops()
    _build(ops, "explicit")
    axes = (word, "x") if slot == "<comp>" else ("x", word)
    text = _refused(ops, lambda: ops.mpm("velocity", 1, "sine", *axes, 0.1, 1.5, 0.0), r"\bvelocity sine\b")
    assert slot in text and re.search(r"['`]%s['`]" % word, text), text
    ops.wipe()


def test_a3_velocity_sine_takes_every_axis():
    """The documented letters: `sine <comp> <axis>` moves that component along that axis."""
    ops = _ops()
    for nd, letters in ((2, "xy"), (3, "xyz")):
        for comp in letters:
            for axis in letters:
                ops.wipe()
                ops.model("basic", "-ndm", nd, "-ndf", nd)
                ops.nDMaterial("ElasticIsotropic", 1, 2.0e6, 0.25)
                ops.mpm("grid", 1, "-origin", *[0.0] * nd, "-h", 0.5, "-cells", *[2] * nd)
                ops.mpm("body", 1, "box", *[0.0] * nd, *[1.0] * nd, "-ppc", 1, "-mat", 1, "-rho", RHO)
                ops.mpm("velocity", 1, "sine", comp, axis, 0.1, 1.5, 0.0)
                x, v = (_l(ops.mpm("particleData", f)) for f in "xv")
                c, a = letters.index(comp), letters.index(axis)
                want = [0.1 * math.sin(1.5 * x[k - c + a]) if k % nd == c else 0.0 for k in range(len(x))]
                assert v == pytest.approx(want, abs=1e-14), (comp, axis)
    ops.wipe()


@pytest.mark.parametrize("what", ["track", "translate"])
def test_a3_gridvel_names_the_word_that_is_no_axis(what):
    ops = _ops()
    _build(ops, "implicit")
    text = _refused(ops, lambda: ops.mpm("gridvel", "g", *_BOX, "v", "free", -0.05, "start", 0.0, what, "yy"),
                    r"\bgridvel %s\b" % what)
    assert re.search(r"['`]yy['`]", text), text
    ops.wipe()


def _two_materials(ops):
    """Body 1 is DruckerPrager, which answers `state`; body 2 is elastic, which does not."""
    _build(ops, "explicit", mat=2)
    ops.mpm("body", 2, "box", 1.5, 0.0, 2.0, 0.5, "-ppc", 2, "-mat", 1, "-rho", RHO)


def test_a3_a_response_that_no_particle_answers_warns():
    """`particleResponse nonsense` returned an empty list without a message. The list stays, because
    callers may rely on it; one warning names the request. `-size` answers -1 for each particle that
    does not know the request, so it says it already."""
    ops = _ops()
    _two_materials(ops)
    before, got = _state(ops), []
    for ask, n, warned in ((("nonsense",), 0, 1), (("Stress",), 0, 1), (("stress",), 80 * 3, 0),
                           (("-size", "nonsense"), 80, 0), (("-size", "stress"), 80, 0)):
        err, text = _try(lambda: got.append(ops.mpm("particleResponse", *ask)))       # noqa: B023
        assert err is None, text
        assert len(got[-1]) == n, (ask, got[-1][:5])
        said = _named(text, r"\bparticleResponse\b.*['`]%s['`]" % ask[-1], "WARNING")
        assert len(said) == warned, (ask, text)
    assert set(got[3]) == {-1.0}
    assert _state(ops) == before
    ops.wipe()


def test_a3_a_response_that_some_particles_answer_is_silent():
    ops = _ops()
    _two_materials(ops)
    size = _l(ops.mpm("particleResponse", "-size", "state"))
    assert min(size[:64]) > 0 and set(size[64:]) == {-1.0}
    got = []
    err, text = _try(lambda: got.append(ops.mpm("particleResponse", "state")))
    assert err is None and _named(text, "particleResponse") == [], text
    assert len(got[0]) == sum(size[:64])
    ops.wipe()


def test_a3_a_response_with_no_particle_warns():
    ops = _ops()
    _model(ops)
    got = []
    err, text = _try(lambda: got.append(ops.mpm("particleResponse", "stress")))
    assert err is None and list(got[0]) == [], (got, text)
    assert len(_named(text, r"\bno particle\b", "WARNING")) == 1, text
    ops.wipe()


@pytest.mark.parametrize("box", [(5.0, 5.0, 6.0, 6.0), (1.0, 1.0, 0.0, 0.0)], ids=["away", "inverted"])
def test_a3_a_pforce_box_that_holds_no_particle_is_refused(box):
    """It answered 0 and loaded nothing. The particles are chosen at the command, so nothing can move
    into the box later."""
    ops = _ops()
    _build(ops, "implicit")
    text = _refused(ops, lambda: ops.mpm("pforce", 1, "box", *box, 10.0, 0.0), r"\bpforce\b")
    assert re.search(r"\bbox\b", text) and set(box) <= set(_numbers(text)), text
    ops.wipe()


@pytest.mark.parametrize("args", [("-every", 2, "-dt", 0.1), ("-dt", 0.1, "-every", 2)], ids=["dt-last", "every-last"])
def test_a3_output_takes_every_or_dt(args, tmp_path):
    """They exclude each other, and the first one given was dropped."""
    ops = _ops()
    _build(ops, "explicit")
    text = _refused(ops, lambda: ops.mpm("output", str(tmp_path / "p.ladruno"), *args), r"\boutput\b")
    assert "-every" in text and "-dt" in text, text
    ops.wipe()


@pytest.mark.parametrize("args", [("wall", "xmax"), ("damping", "local"), ("flip",), ("massCutoff",)],
                         ids=lambda a: a[0])
def test_a3_a_nan_is_not_in_the_range(args):
    """`wall xmax nan` was accepted and put no wall there: every comparison with a NaN is false, the
    range check too."""
    ops = _ops()
    _build(ops, "explicit")
    _refused(ops, lambda: ops.mpm(*args, math.nan), r"\b%s\b" % args[0])
    ops.wipe()


def test_a3_units_given_after_the_file_has_opened_warn(tmp_path):
    """The units are an attribute of the open stage, written with it. New ones go to the next stage."""
    ops = _ops()
    path = tmp_path / "p.ladruno"
    _build(ops, "explicit")
    ops.mpm("units", "m", "N", "s")
    ops.mpm("output", str(path))
    ops.mpm("analyze", 1, 1.0e-3)
    err, text = _try(lambda: ops.mpm("units", "m", "N", "s"))
    assert err is None and _named(text, "units") == [], "the same units: " + text
    err, text = _try(lambda: ops.mpm("units", "mm", "N", "s"))
    assert err is None, text
    said = _named(text, r"\bunits\b", "WARNING")
    assert len(said) == 1 and re.search(r"\bnext stage\b", said[0]), text
    ops.mpm("reset")
    ops.setTime(0.0)
    ops.mpm("analyze", 1, 1.0e-3)
    ops.mpm("output", "-close")
    ops.wipe()
    h5py = pytest.importorskip("h5py")
    found = []
    with h5py.File(path, "r", locking=False) as f:
        f.visititems(lambda _, o: found.extend(
            bytes(o.attrs[k][0]) for k in o.attrs if k == "UNIT_LENGTH"))
    assert found == [b"m", b"mm"]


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
