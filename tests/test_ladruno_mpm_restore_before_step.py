"""#1578, #1505, #1577 with MPM: what a mode-A host is between a `restore` and its next step, and what it reads.

In mode A the particle elements hold the materials. After a restore the host had lost its way to them until the next
step: `parameter` and `criticalTimeStep` ended the process, `mpm rayleigh` was ignored without a message, `save` was
refused. Now the restore puts the two together. The record of the host is read to its last number, no more and no less.

The run without a restore is the answer, except where a test names a number of an older build. Decks run in a child
process, because the fault could end it. The files under `data/wp1505_old_db` are of an older build, see there.
"""
from __future__ import annotations

import json
import os
import re
import shutil
import struct
import sys
from pathlib import Path

import pytest

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS))
import ladruno_restore_harness as H                                                               # noqa: E402

pytestmark = pytest.mark.zone_a

ME = "test_ladruno_mpm_restore_before_step"
OLD_DB = TESTS / "data" / "wp1505_old_db"
E, NU, RHO, DT = 2.0e6, 0.25, 1700.0, 0.01


def _child(deck, tmp, **args):
    return H.child(ME, deck, tmp, **args)


# --------------------------------------------------------------------------- #
#  The model                                                                  #
# --------------------------------------------------------------------------- #

def _model(ops, kind="plain", h=0.25, hardening=0.0):
    """A block on the floor that is pushed to the side. Kinds: another material, two-phase, closed openings, a seam."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    cohesion, dilation = (0.0, 0.0) if kind == "open" else (3.0e3, 0.1)
    if kind == "elastic":
        ops.nDMaterial("ElasticIsotropic", 1, E, NU)
    else:                                                  # K G sigmaY rho rhoBar Kinf Ko delta1 delta2 H theta density
        ops.nDMaterial("DruckerPrager", 1, E / (3 * (1 - 2 * NU)), E / (2 * (1 + NU)), cohesion, 0.2, dilation,
                       0.0, 0.0, 0.0, 0.0, hardening, 0.5 if hardening else 0.0, 0.0, RHO)
    ops.nDMaterial("ElasticIsotropic", 2, E, NU)
    if kind == "seam":
        ops.timeSeries("Linear", 7)
        for k, (x, y) in enumerate(((0.3, 0.9), (0.7, 0.9), (0.7, 1.3), (0.3, 1.3))):
            ops.node(101 + k, x, y)
            ops.mass(101 + k, 50.0, 50.0)
        ops.element("quad", 1, 101, 102, 103, 104, 1.0, "PlaneStrain", 2)
        ops.pattern("Plain", 5, 7)
        ops.load(103, 200.0, -400.0)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", h, "-cells", round(2.0 / h), round(1.5 / h), "-basis", "gimp")
    ops.mpm("mode", "implicit")
    ops.mpm("body", 1, "box", 0.0, 0.0, 1.0, 1.0, "-ppc", 2, "-mat", 2 if kind == "two" else 1, "-rho", RHO)
    if kind == "two":
        ops.mpm("twoPhase", 1, "-Kf", 2.2e7, "-poro", 0.4, "-rhoF", 1000.0, "-perm", 1.0e-6, 1.0e-6)
    if kind == "open":
        ops.mpm("opening", "closed")
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("gravity", 3.0, -9.81)
    if kind == "seam":
        ops.mpm("seam", "s", "-nodes", 101, 102)


def _analysis(ops):
    ops.wipeAnalysis()
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1.0e-6, 40)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")


def _step(ops, n):
    if ops.mpm("analyze", n, DT) != 0:
        raise RuntimeError("mpm analyze failed")


def _state(ops):
    return [list(ops.mpm("particleData", f)) for f in ("x", "v", "sig", "F")]


def _speed(ops):
    return max(abs(v) for v in ops.mpm("particleData", "v"))


def _same(got, want):
    return max(H.off(a, b) for a, b in zip(got, want))


# --------------------------------------------------------------------------- #
#  One command between the restore and the next step                          #
# --------------------------------------------------------------------------- #

def _point(ops):
    """A particle element (an FE model has element 1)."""
    return max(t for t in ops.getEleTags())


def _parameter(ops, *where):
    ops.parameter(1, *where)
    ops.updateParameter(1, 9.0e6)


def _material_state(ops):
    ops.parameter(1, "loadPattern", 1, "materialState", 1)
    ops.updateParameter(1, 0)


def _add_to_parameter(ops):
    ops.parameter(1)
    ops.addToParameter(1, "loadPattern", 1, "E")
    ops.updateParameter(1, 9.0e6)


def _restore(ops, route, db, tag):
    if route == "wipe":
        H.fresh(ops, db)
    ops.restore(tag)


def _save(ops, route, db):
    ops.save(2)
    if route != "straight":
        _restore(ops, route, db, 2)
        _analysis(ops)


TWO_PHASE = ("twoPhase", 1, "-Kf", 2.2e7, "-poro", 0.4, "-rhoF", 1000.0, "-perm", 1.0e-6, 1.0e-6)

#: name: (kind of model, the command, does its answer belong to the comparison). Each was wrong on one route or both:
#: it ended the process, was refused or accepted unlike the run without a restore, or changed the run
WAS_WRONG = {
    "parameter E, elastic": ("elastic", lambda o, r, d: _parameter(o, "loadPattern", 1, "E"), 0),
    "parameter bulkModulus": ("plain", lambda o, r, d: _parameter(o, "loadPattern", 1, "bulkModulus"), 0),
    "parameter of an unknown name": ("plain", lambda o, r, d: _parameter(o, "loadPattern", 1, "nonsense"), 0),
    "parameter materialState": ("plain", lambda o, r, d: _material_state(o), 0),
    "addToParameter": ("plain", lambda o, r, d: _add_to_parameter(o), 0),
    "two-phase, parameter E": ("two", lambda o, r, d: _parameter(o, "loadPattern", 1, "E"), 0),
    "openings, parameter materialState": ("open", lambda o, r, d: _material_state(o), 0),
    "criticalTimeStep": ("plain", lambda o, r, d: o.mpm("criticalTimeStep"), 1),
    "criticalTimeStep undrainedPencil": ("two", lambda o, r, d: o.mpm("criticalTimeStep", "undrainedPencil"), 1),
    "rayleigh, elastic": ("elastic", lambda o, r, d: o.mpm("rayleigh", 50.0, 0.0), 0),
    "rayleigh": ("plain", lambda o, r, d: o.mpm("rayleigh", 50.0, 0.0), 0),
    "seam, rayleigh": ("seam", lambda o, r, d: o.mpm("rayleigh", 50.0, 0.0), 0),
    "two-phase, rayleigh": ("two", lambda o, r, d: o.mpm("rayleigh", 50.0, 0.0), 0),
    "not stepped, rayleigh": ("hook", lambda o, r, d: o.mpm("rayleigh", 50.0, 0.0), 0),
    "reset": ("plain", lambda o, r, d: o.reset(), 0),
    "stage 0": ("plain", lambda o, r, d: o.mpm("stage", 1, 0), 1),
    "stage 2": ("plain", lambda o, r, d: o.mpm("stage", 1, 2), 1),
    "openings, stage 0": ("open", lambda o, r, d: o.mpm("stage", 1, 0), 1),
    "info materials": ("plain", lambda o, r, d: o.mpm("info", "materials"), 1),
    "particleResponse state": ("plain", lambda o, r, d: o.mpm("particleResponse", "state"), 1),
    "particleResponse -size": ("plain", lambda o, r, d: o.mpm("particleResponse", "-size", "stress"), 1),
    "debug trialStateless": ("plain", lambda o, r, d: o.mpm("debug", "trialStateless", 0, 1.0e-5), 1),
    "save": ("plain", _save, 0),
    "openings, save": ("open", _save, 0),
    "seam, save": ("seam", _save, 0),
    "not stepped, save": ("hook", _save, 0),
    "not stepped, twoPhase": ("hook", lambda o, r, d: o.mpm(*TWO_PHASE), 1),
    "not stepped, kinematics": ("hook", lambda o, r, d: o.mpm("kinematics", "small"), 1),
    "not stepped, plate": ("hook", lambda o, r, d: o.mpm("plate", "ymax", 100.0), 1),
    "not stepped, pfix": ("hook", lambda o, r, d: o.mpm("pfix", "ymin", 0.0), 1),
}


def _recorder(ops, db):
    ops.recorder("Element", "-file", str(db) + ".rec", "-ele", _point(ops), "forces")
    _step(ops, 1)
    ops.remove("recorders")
    return [float(x) for x in Path(str(db) + ".rec").read_text().split()]


def _reset(ops):
    ops.mpm("reset")
    ops.setTime(0.0)


def _again(ops, route, db):
    if route != "straight":
        _restore(ops, route, db, 1)
        _analysis(ops)


#: the same for commands that were right, or refused as in the run without a restore
WAS_RIGHT = {
    "nothing": ("plain", lambda o, r, d: None, 0),
    "two-phase, nothing": ("two", lambda o, r, d: None, 0),
    "openings, nothing": ("open", lambda o, r, d: None, 0),
    "seam, nothing": ("seam", lambda o, r, d: None, 0),
    "not stepped, nothing": ("hook", lambda o, r, d: None, 0),
    "parameter on an element": (
        "plain", lambda o, r, d: _parameter(o, "element", _point(o), "material", 1, "bulkModulus"), 0),
    "updateMaterialStage": ("plain", lambda o, r, d: o.updateMaterialStage("-material", 1, "-stage", 0), 0),
    "gravity": ("plain", lambda o, r, d: o.mpm("gravity", -3.0, -9.81), 0),
    "damping": ("plain", lambda o, r, d: o.mpm("damping", "local", 0.0), 0),
    "flip": ("plain", lambda o, r, d: o.mpm("flip", 0.5), 0),
    "fix": ("plain", lambda o, r, d: o.mpm("fix", "xmin", "x"), 0),
    "gridvel": ("plain", lambda o, r, d: o.mpm("gridvel", "g", "box", -0.01, 0.49, 0.01, 1.01, "v", 0.2, 0.0), 0),
    "traction": ("plain", lambda o, r, d: o.mpm("traction", "t", "xmin", 0.0, 0.0, 0.0, 1.0, 50.0, 0.0), 0),
    "body": (
        "plain", lambda o, r, d: o.mpm("body", 2, "box", 1.25, 0.0, 1.5, 0.25, "-ppc", 2, "-mat", 2, "-rho", RHO), 1),
    "velocity": ("plain", lambda o, r, d: o.mpm("velocity", 1, "uniform", 1.0, 0.0), 1),
    "kinematics": ("plain", lambda o, r, d: o.mpm("kinematics", "small"), 1),
    "particleData lp": ("plain", lambda o, r, d: o.mpm("particleData", "lp"), 1),
    "particleData p": ("two", lambda o, r, d: o.mpm("particleData", "p"), 1),
    "info summary": ("plain", lambda o, r, d: o.mpm("info", "volume"), 1),
    "debug tangentCheck": ("plain", lambda o, r, d: o.mpm("debug", "tangentCheck", 1.0e-4, 1.0e-7), 0),
    "debug assemble": ("plain", lambda o, r, d: o.mpm("debug", "assemble", str(d) + ".json", DT), 0),
    "mpm reset": ("plain", lambda o, r, d: _reset(o), 0),
    "restore again": ("plain", _again, 0),
    "analyze 0": ("plain", lambda o, r, d: o.mpm("analyze", 0, DT), 0),
    "analyze of the Domain": ("plain", lambda o, r, d: o.analyze(1, DT), 1),
    "recorder": ("plain", lambda o, r, d: _recorder(o, d), 1),
}


def _numbers(x):
    return [float(v) for v in re.findall(r"-?\d+\.?\d*(?:e[-+]?\d+)?", json.dumps(x))]


def deck_commands(ops, tmp, names, routes):
    """Three steps, the save, the route back with a new analysis, the command, three steps."""
    out = {}
    for name in names:
        kind, command, _ = {**WAS_WRONG, **WAS_RIGHT}[name]
        for route in ("straight", *routes):
            H.mark("%s, %s" % (name, route))
            _model(ops, kind)
            _analysis(ops)
            if kind == "hook":                             # the elements exist and no step was taken
                ops.mpm("debug", "tangentCheck", 1.0e-4, 1.0e-7)
            else:
                _step(ops, 3)
            db = tmp / re.sub(r"\W", "_", name + route)
            ops.database("File", str(db))
            ops.save(1)
            if route != "straight":
                _restore(ops, route, db, 1)
                _analysis(ops)
            H.mark("%s, %s, the command" % (name, route))
            try:
                answer = command(ops, route, db)
            except Exception:
                answer = "refused"
            H.mark("%s, %s, on" % (name, route))
            try:
                _step(ops, 3)
                end = _state(ops)
            except Exception:
                end = None
            out.setdefault(name, {})[route] = [answer, end]
    H.mark("end")
    return out


def _check(name, r, text, compare):
    want, straight = r["straight"]
    assert straight, "`%s` does not run without a restore: the deck shows nothing" % name
    for route in (w for w in r if w != "straight"):
        got, end = r[route]
        assert (got == "refused") == (want == "refused"), \
            "%s: `%s` answers %s, without a restore %s" % (route, name, str(got)[:60], str(want)[:60])
        assert end, "%s: the step after `%s` fails" % (route, name)
        assert _same(end, straight) <= 1.0e-10, "%s: the run after `%s` is another one" % (route, name)
        if compare and want not in (None, "refused"):
            a, b = _numbers(got), _numbers(want)
            assert b, "`%s` answers no number without a restore: the row shows nothing" % name
            assert len(a) == len(b) and H.off(a, b) <= 1.0e-10, \
                "%s: `%s` answers %s for %s" % (route, name, a[:6], b[:6])
        assert "not prepared by" not in H.between(text, "%s, %s" % (name, route)), "a healthy restore reports an error"


@pytest.fixture(scope="module")
def together(tmp_path_factory):
    """All of WAS_WRONG in one process. Where one of them ends it, each test runs its own."""
    try:
        return _child("commands", tmp_path_factory.mktemp("commands"), names=[*WAS_WRONG], routes=["in place", "wipe"])
    except AssertionError:
        return None


@pytest.mark.parametrize("name", [*WAS_WRONG])
def test_a_command_between_the_restore_and_the_next_step(name, together, tmp_path):
    r, text = together or _child("commands", tmp_path, names=[name], routes=["in place", "wipe"])
    _check(name, r[name], text, WAS_WRONG[name][2])


@pytest.mark.parametrize("route", ["in place", "wipe"])
def test_the_commands_that_were_right(route, tmp_path):
    """The message about a step that was not prepared has its own test."""
    r, _ = _child("commands", tmp_path, names=[*WAS_RIGHT], routes=[route])
    for name in WAS_RIGHT:
        _check(name, r[name], "@@ %s, %s\n" % (name, route), WAS_RIGHT[name][2])


def test_a_restore_in_place_reports_no_error(tmp_path):
    """Every healthy one printed `ERROR ... a step not prepared by mpm analyze` three times."""
    _, text = _child("commands", tmp_path, names=["nothing"], routes=["in place"])
    assert not H.lines(H.between(text, "nothing, in place"), "ERROR"), H.between(text, "nothing, in place")


def deck_stress(ops, tmp, route):
    """DruckerPrager does not save its stress: the material answers 0 for it after `wipe` until the next step."""
    _model(ops)
    _analysis(ops)
    _step(ops, 3)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    want = list(ops.mpm("particleResponse", "stress"))
    _restore(ops, route, tmp / "a", 1)
    H.mark("stress")
    got = list(ops.mpm("particleResponse", "stress"))
    H.mark("end")
    return [got, want, list(ops.mpm("particleData", "sig"))]


@pytest.mark.parametrize("route", ["in place", "wipe"])
def test_the_stress_that_a_material_does_not_save(route, tmp_path):
    (got, want, sig), text = _child("stress", tmp_path, route=route)
    assert max(map(abs, sig)) > 1.0e3
    assert len(got) == len(want), "%d numbers for %d" % (len(got), len(want))
    if route == "wipe" and not any(got):
        assert H.lines(H.between(text, "stress"), "WARNING", "particleResponse"), "a stress of 0 and no word"
    else:
        assert H.off(got, want) <= 1.0e-12


def deck_soil(ops, tmp, how):
    """LadrunoHS: the stage goes to plastic between the restore and the next step."""
    import ladruno_mpm_soil_s_harness as soil
    import test_ladruno_mpm_soil_restart as column
    out = {}
    for route in ("straight", "in place", "wipe"):
        if route == "wipe" and how == "a parameter from before the save":
            continue                                       # it goes with the Domain, and `restore` says so
        soil.column_build(ops, soil.load("s2_column.json")["decks"]["hs"]["cmd"], "gimp", "A", l0=4.0)
        if ops.mpm("analyze", 10, 0.1) != 0:
            raise RuntimeError("mpm analyze failed")
        where = ("loadPattern", ops.getPatterns()[0], "materialState", 1)
        if how == "a parameter from before the save":
            ops.parameter(1, *where)
        db = tmp / route.replace(" ", "_")
        ops.database("File", str(db))
        ops.save(3)
        if route != "straight":
            _restore(ops, route, db, 3)
            ops.wipeAnalysis()
            column._analysis(ops)
        H.mark(route)
        try:
            if how == "mpm stage":
                ops.mpm("stage", 1, 1)
            if how == "parameter":
                ops.parameter(1, *where)
            if how != "mpm stage":
                ops.updateParameter(1, 1.0)
            H.mark(route + ", on")
            if ops.mpm("analyze", 2, 0.1) != 0:
                raise RuntimeError("mpm analyze failed")
            for i in (1, 2, 3):
                column._surcharge(ops, i)
            out[route] = [_state(ops), list(ops.mpm("particleResponse", "state"))]
        except Exception as e:
            out[route] = "%s: %s" % (type(e).__name__, e)
    return out


@pytest.mark.parametrize("how", ["mpm stage", "parameter", "a parameter from before the save"])
def test_the_stage_of_a_soil_after_a_restore(how, tmp_path):
    r, _ = _child("soil", tmp_path, how=how)
    state, inner = r.pop("straight")
    for route, got in r.items():
        assert isinstance(got, list), "%s: %s" % (route, got)
        assert _same(got[0], state) <= 1.0e-9 and H.off(got[1], inner) <= 1.0e-9, route


# --------------------------------------------------------------------------- #
#  The stress and the tangent that a material does not save, in every solver  #
# --------------------------------------------------------------------------- #

SOLVERS = ["assembled", "matrix-free", "explicit", "explicit, contact"]
ASK = {"stress": ("particleResponse", "stress"), "tangent": ("particleResponse", "tangent"),
       "sigZZ": ("particleData", "sigZZ"), "pencil": ("criticalTimeStep", "drainedPencil")}
NO_STEP = "no step since the restore"


def _ask(ops, when, questions=ASK):
    """The four answers, each after a mark of its own: a list of numbers, or "refused"."""
    out = {}
    for name, command in questions.items():
        H.mark("%s, %s" % (when, name))
        try:
            answer = ops.mpm(*command)
            out[name] = list(answer) if isinstance(answer, (list, tuple)) else [answer]
        except Exception:
            out[name] = "refused"
    H.mark(when + ", end")
    return out


def _pushed_block(ops, material, solver):
    """The block of `_model`, pushed so hard that it yields; with contact it slides on the floor against a second one."""
    bulk, shear = E / (3 * (1 - 2 * NU)), E / (2 * (1 + NU))
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    if material == "DruckerPrager":
        ops.nDMaterial("DruckerPrager", 1, bulk, shear, 3.0e3, 0.2, 0.1, *([0.0] * 7), RHO)
    elif material == "LadrunoJ2":
        ops.nDMaterial("LadrunoJ2", 1, bulk, shear, "-iso", "voce", 3.0e3, 0.0, 0.0, 0.0)
    else:
        ops.nDMaterial("ElasticIsotropic", 1, E, NU)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.25, "-cells", 10, 6, "-basis", "gimp")
    ops.mpm("mode", "explicit" if solver.startswith("explicit") else "implicit")
    if solver == "matrix-free":
        ops.mpm("solver", "matrixFree", "-tol", 1.0e-9)
    ops.mpm("body", 1, "box", 0.0, 0.0, 1.0, 1.0, "-ppc", 2, "-mat", 1, "-rho", RHO)
    if solver == "explicit, contact":
        ops.mpm("body", 2, "box", 1.25, 0.0, 2.0, 0.75, "-ppc", 2, "-mat", 1, "-rho", RHO)
        ops.mpm("contact", 1, 2, "-mu", 0.3)
        ops.mpm("velocity", 1, "uniform", 2.0, 0.0)
        ops.mpm("wall", "ymin", 0.2)
    else:
        ops.mpm("fix", "ymin", "xy")
    ops.mpm("gravity", 6.0, -9.81)


def _no_step(ops, solver):
    """A step that ends in nothing: too long for an explicit run, without convergence in the others."""
    x = list(ops.mpm("particleData", "x"))
    if solver == "assembled":
        ops.test("NormUnbalance", 1.0e-300, 2)
    if solver == "matrix-free":
        ops.mpm("solver", "matrixFree", "-tol", 1.0e-9, "-maxIter", 1)
        ops.mpm("cut", 2.0, 0)
    taken = H.ok(ops.mpm, "analyze", 1, 0.5 if solver.startswith("explicit") else DT)
    if solver == "assembled":
        ops.test("NormUnbalance", 1.0e-6, 40)
    if solver == "matrix-free":
        ops.mpm("solver", "matrixFree", "-tol", 1.0e-9, "-maxIter", 25)
    if taken or list(ops.mpm("particleData", "x")) != x:
        raise RuntimeError("the step did not fail: the deck shows nothing")


def deck_not_saved(ops, tmp, material, solver, failed=0):
    """The save in the yielding block, back, a step that fails if asked for, the four questions, a good step, the same."""
    out = {}
    explicit = solver.startswith("explicit")
    for route in ("straight", "in place", "wipe"):
        _pushed_block(ops, material, solver)
        _analysis(ops)
        dt = 1.0e-3 if explicit else DT
        if ops.mpm("analyze", 60 if explicit else 6, dt) != 0:
            raise RuntimeError("mpm analyze failed")
        db = tmp / route.replace(" ", "_")
        ops.database("File", str(db))
        ops.save(1)
        if route != "straight":
            _restore(ops, route, db, 1)
            _analysis(ops)
            if failed:
                _no_step(ops, solver)
        out[route] = [_ask(ops, route + ", at once")]
        if ops.mpm("analyze", 1, dt) != 0:
            raise RuntimeError("mpm analyze failed")
        out[route].append(_ask(ops, route + ", after a step"))
    return out


def _pencil_at_once(text, route, got, want):
    """#1615: the elastic stiffness of every law is right straight after a restore, and nothing is said."""
    assert got["pencil"] != "refused" and H.off(got["pencil"], want["pencil"]) <= 1.0e-10, \
        "%s: the drained pencil answers %s for %s" % (route, got["pencil"], want["pencil"])
    assert not H.lines(H.between(text, route + ", at once, pencil"), "WARNING"), H.between(text, route + ", at once, pencil")


def _as_the_run(r, text, route, run, when):
    """After a good step the four answers are those of the run, and nothing is said."""
    for name in ASK:
        got, want, where = r[route][when][name], run[when][name], "%s, after a step, %s" % (route, name)
        assert got != "refused", where + ": refused"
        assert NO_STEP not in H.between(text, where), where
        assert (got == want == []) or H.off(got, want) <= 1.0e-10, "%s: %s for %s" % (where, got[:3], want[:3])


@pytest.mark.parametrize("solver", SOLVERS)
@pytest.mark.parametrize("material", ["DruckerPrager", "LadrunoJ2"])
def test_every_solver_says_that_the_stress_is_not_there_yet(material, solver, tmp_path):
    """The explicit and the matrix-free solver answered with a stress of 0 and said nothing. The drained pencil comes from the
    elastic stiffness since #1615, and these two bring it back: it is right at once."""
    r, text = _child("not_saved", tmp_path, material=material, solver=solver)
    run = r.pop("straight")
    assert max(map(abs, run[0]["stress"])) > 1.0e4 and run[0]["pencil"] != "refused"
    for route in r:
        got = r[route][0]
        assert len(got["stress"]) == len(run[0]["stress"]), route
        assert H.lines(H.between(text, route + ", at once, stress"), "WARNING", "particleResponse", NO_STEP), \
            "%s: `particleResponse stress` answers %s without a word" % (route, got["stress"][:3])
        assert got["sigZZ"] and all(v != v for v in got["sigZZ"]), \
            "%s: `particleData sigZZ` answers %s and not NaN" % (route, got["sigZZ"][:3])
        _pencil_at_once(text, route, got, run[0])
        if got["tangent"]:                                 # DruckerPrager does not answer it
            assert H.lines(H.between(text, route + ", at once, tangent"), "WARNING", "particleResponse", NO_STEP), route
        _as_the_run(r, text, route, run, 1)


@pytest.mark.parametrize("solver", SOLVERS)
@pytest.mark.parametrize("material", ["DruckerPrager", "LadrunoJ2"])
def test_a_step_that_fails_does_not_bring_the_tangent_back(material, solver, tmp_path):
    """After a step that is refused or does not converge each answer is still right, or not a number, or said to be wrong."""
    r, text = _child("not_saved", tmp_path, material=material, solver=solver, failed=1)
    run = r.pop("straight")
    for route in r:
        for name in ASK:
            got, want, where = r[route][0][name], run[0][name], "%s, at once, %s" % (route, name)
            assert got == "refused" or all(v != v for v in got) or H.off(got, want) <= 1.0e-10 or \
                H.lines(H.between(text, where), "WARNING", NO_STEP), \
                "%s: `%s` answers %s for %s, without a word" % (route, name, got[:3], want[:3])
        _as_the_run(r, text, route, run, 1)


@pytest.mark.parametrize("failed", [0, 1], ids=["at once", "after a step that fails"])
@pytest.mark.parametrize("solver", SOLVERS)
def test_an_elastic_material_has_its_tangent_at_once(solver, failed, tmp_path):
    """It is a constant: nothing is refused, and nothing is said."""
    r, text = _child("not_saved", tmp_path, material="ElasticIsotropic", solver=solver, failed=failed)
    run = r.pop("straight")
    for route in r:
        for name in ("tangent", "pencil"):
            where = "%s, at once, %s" % (route, name)
            assert r[route][0][name] != "refused", where
            assert H.off(r[route][0][name], run[0][name]) <= 1.0e-10, where
            assert not H.lines(H.between(text, where), "WARNING"), H.between(text, where)


#: material, stage of the save, solver
SOILS = [("LadrunoHS", 0, "assembled"), ("LadrunoHS", 1, "assembled"), ("LadrunoSANISAND", 1, "assembled"),
         ("LadrunoHS", 1, "explicit"), ("LadrunoSANISAND", 1, "explicit")]


#: the others are quasi-static
MODE = {"explicit": "explicit", "explicit, two-phase": "explicit", "two-phase": "implicit"}


def _soil_column(ops, material, solver, more=(), scheme=2):
    """A column under its growing weight, elastic at first. Units kN, m, t."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    if material == "LadrunoHS":
        ops.nDMaterial("LadrunoHS", 1, 35.0e3, 35.0e3, 105.0e3, 0.5, 10.0, 38.0, 8.0, "-nu", 0.2, "-pref", 100.0,
                       "-Rf", 0.9, "-OCR", 1.5, "-stage", 0, *more)
    else:
        ops.nDMaterial("LadrunoSANISAND", 1, 264.32, 0.3129, 0.6944, 1.3309, 0.71, 0.027, 0.83, 0.45, 101.0, 0.005,
                       1.3, 0.968, 3.5, 0.05, 5.75, 12.5, 1100.0, 2.0, scheme, 2, 1, 1.0e-7, 1.0e-7,
                       "-Presidual", 0.0, "-Pmin", 1.01e-2, *more)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.25, "-cells", 5, 9, "-basis",
            "gimp" if "two-phase" in solver else "bspline2")
    ops.mpm("mode", MODE.get(solver, "quasiStatic"))
    if solver == "matrix-free":
        ops.mpm("solver", "matrixFree", "-tol", 1.0e-9)
    ops.mpm("body", 1, "box", 0.0, 0.0, 1.25, 2.0, "-ppc", 2, "-mat", 1, "-rho", 2.0)
    if "two-phase" in solver:
        ops.mpm("twoPhase", 1, "-Kf", 2.2e6, "-poro", 0.4, "-rhoF", 1.0, "-perm", 1.0e-3, 1.0e-3)
        ops.mpm("pfix", "ymax", 0.0)
    for face, held in (("xmin", "x"), ("xmax", "x"), ("ymin", "xy")):
        ops.mpm("fix", face, held)
    ops.mpm("gravity", 0.0, -9.81)
    if MODE.get(solver) is None:
        ops.timeSeries("Linear", 1)
        ops.mpm("timeSeries", 1)


def deck_soil_tangent(ops, tmp, material, stage, solver):
    def analysis():
        if solver != "explicit":
            ops.wipeAnalysis()
            ops.constraints("Transformation")
            ops.numberer("RCM")
            ops.system("UmfPack")
            ops.test("NormDispIncr", 1.0e-10, 40)
            ops.algorithm("Newton")
            ops.integrator("LoadControl", 0.05)
            ops.analysis("Static")

    def go(n):
        if ops.mpm("analyze", *((20 * n, 2.0e-4) if solver == "explicit" else (n, 0.05))) != 0:
            raise RuntimeError("mpm analyze failed")

    out = {}
    for route in ("straight", "in place", "wipe"):
        _soil_column(ops, material, solver)
        analysis()
        go(2)
        if stage:
            ops.mpm("stage", 1, 1)
            go(1)
        db = tmp / route.replace(" ", "_")
        ops.database("File", str(db))
        ops.save(1)
        if route != "straight":
            _restore(ops, route, db, 1)
            analysis()
        out[route] = [_ask(ops, route + ", at once")]
        go(1)
        out[route].append(_ask(ops, route + ", after a step"))
    return out


@pytest.mark.parametrize("material, stage, solver", SOILS)
def test_the_tangent_that_a_soil_does_not_save(material, stage, solver, tmp_path):
    """These two bring their stress back and not their tangent. The drained pencil needs the elastic stiffness of the stress only
    (#1615): it is right at once."""
    r, text = _child("soil_tangent", tmp_path, material=material, stage=stage, solver=solver)
    run = r.pop("straight")
    for route in r:
        now = r[route][0]
        _pencil_at_once(text, route, now, run[0])
        assert H.lines(H.between(text, route + ", at once, tangent"), "WARNING", "particleResponse", NO_STEP), \
            "%s: `particleResponse tangent` answers %s for %s, without a word" % (
                route, max(now["tangent"]), max(run[0]["tangent"]))
        for name in ("stress", "sigZZ"):                   # these are right at once, and nothing else is said
            assert H.off(now[name], run[0][name]) <= 1.0e-10, name
            assert not H.lines(H.between(text, "%s, at once, %s" % (route, name)), "WARNING"), name
        _as_the_run(r, text, route, run, 1)


def _soil_go(ops, solver, n):
    """n parts of a run: 20 steps each in an explicit one."""
    parts = {"explicit": (20 * n, 2.0e-4), "explicit, two-phase": (20 * n, 2.0e-4), "two-phase": (n, 0.002)}
    if ops.mpm("analyze", *parts.get(solver, (n, 0.05))) != 0:
        raise RuntimeError("mpm analyze failed")


def _soil_analysis(ops, solver):
    if MODE.get(solver) == "explicit":
        return
    ops.wipeAnalysis()
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormDispIncr", 1.0e-10, 40)
    ops.algorithm("Newton")
    ops.integrator(*(("Newmark", 0.5, 0.25) if solver == "two-phase" else ("LoadControl", 0.05)))
    ops.analysis("Transient" if solver == "two-phase" else "Static")


def _soil_step_that_fails(ops, solver):
    x = list(ops.mpm("particleData", "x"))
    if solver == "matrix-free":
        ops.mpm("solver", "matrixFree", "-tol", 1.0e-9, "-maxIter", 1)
        ops.mpm("cut", 2.0, 0)
    else:
        ops.test("NormUnbalance", 1.0e-300, 2)
    steps = {"explicit": 0.5, "two-phase": 0.002}
    if H.ok(ops.mpm, "analyze", 1, steps.get(solver, 0.05)) or list(ops.mpm("particleData", "x")) != x:
        raise RuntimeError("the step did not fail: the deck shows nothing")
    if solver == "matrix-free":
        ops.mpm("solver", "matrixFree", "-tol", 1.0e-9, "-maxIter", 25)
    else:
        ops.test("NormDispIncr", 1.0e-10, 40)


#: what LadrunoHS computes from the stress that it answers
FROM_THE_STRESS = ["stress", "state", "internal", "mobilisation", "capState", "implexError"]
SANISAND_TANGENTS = ["tangent", "Tangent", "consistentTangent", "continuumTangent", "dualTangent"]


def deck_soil_responses(ops, tmp, material, solver, names, more=(), failed=0, plastic=2):
    """A soil after `plastic` parts of a run in stage 1 (0: it is still in stage 0). The save, back, the questions, a step that fails
    and the same questions, a good step, the same."""
    questions = {**{n: ("particleResponse", n) for n in names}, "sigZZ": ("particleData", "sigZZ"), "sig": ("particleData", "sig")}
    out = {}
    for route in ("straight", "in place", "wipe"):
        _soil_column(ops, material, solver, more, scheme=1)
        _soil_analysis(ops, solver)
        _soil_go(ops, solver, 2)
        if plastic:
            ops.mpm("stage", 1, 1)
            _soil_go(ops, solver, plastic)
        db = tmp / route.replace(" ", "_")
        ops.database("File", str(db))
        ops.save(1)
        if route != "straight":
            _restore(ops, route, db, 1)
            _soil_analysis(ops, solver)
        out[route] = {"at once": _ask(ops, route + ", at once", questions)}
        if failed and route != "straight":
            _soil_step_that_fails(ops, solver)
            out[route]["after a step that fails"] = _ask(ops, route + ", after a step that fails", questions)
        _soil_go(ops, solver, 1)
        out[route]["after a step"] = _ask(ops, route + ", after a step", questions)
    return out


HS_SOLVERS = ["assembled", "matrix-free", "two-phase", "explicit"]
HS_KIND = {"plain": (), "small strain": ("-smallStrain", 3 * 105.0e3 / 2.4, 2.0e-4)}


@pytest.mark.parametrize("solver", HS_SOLVERS)
@pytest.mark.parametrize("kind", list(HS_KIND))
def test_the_extrapolated_stress_of_a_soil_with_implex(kind, solver, tmp_path):
    """With `-implex` LadrunoHS answers the extrapolated stress of its last step. The save has the corrected one, and that was
    answered after a restore, without a word: up to a third of the largest stress away from the run."""
    r, text = _child("soil_responses", tmp_path, material="LadrunoHS", solver=solver, names=FROM_THE_STRESS,
                     more=[*HS_KIND[kind], "-implex"], failed=1)
    run = r.pop("straight")
    assert max(run["at once"]["implexError"]) > 1.0e-4, "the two stresses are the same: the deck shows nothing"
    for route in r:
        for when in ("at once", "after a step that fails"):
            got = r[route][when]
            for name in FROM_THE_STRESS:
                where = "%s, %s, %s" % (route, when, name)
                assert len(got[name]) == len(run["at once"][name]), where
                assert H.lines(H.between(text, where), "WARNING", "particleResponse", NO_STEP, "corrected"), \
                    "%s: `particleResponse %s` is %.1e off the run, without a word" % (
                        where, name, H.off(got[name], run["at once"][name]))
            assert got["sigZZ"] and all(v != v for v in got["sigZZ"]), \
                "%s, %s: `particleData sigZZ` answers %s and not NaN, the run %s" % (
                    route, when, got["sigZZ"][:2], run["at once"]["sigZZ"][:2])
            assert H.off(got["sig"], run["at once"]["sig"]) <= 1.0e-10, "%s, %s: the stress of the particles" % (route, when)
        for name, got in r[route]["after a step"].items():
            where = "%s, after a step, %s" % (route, name)
            assert H.off(got, run["after a step"][name]) <= 1.0e-10, where
            assert not H.lines(H.between(text, where), "WARNING"), H.between(text, where)


SILENT = [*(("LadrunoHS", kind, solver, 2) for kind in HS_KIND for solver in HS_SOLVERS),
          ("LadrunoHS", "-implex", "assembled", 0), ("LadrunoHS", "-implex", "explicit", 0), ("LadrunoSANISAND", "-implex", "assembled", 2)]


@pytest.mark.parametrize("material, kind, solver, plastic", SILENT,
                         ids=["%s, %s, %s%s" % (*row[:3], "" if row[3] else ", stage 0") for row in SILENT])
def test_a_soil_that_has_its_stress_at_once(material, kind, solver, plastic, tmp_path):
    """LadrunoHS without `-implex` or before its plastic stage, and LadrunoSANISAND with it: the stress of the save is the one of the
    run. Nothing is said."""
    names = [n for n in FROM_THE_STRESS if n != "implexError"] if material == "LadrunoHS" else ["stress", "state"]
    more = HS_KIND.get(kind) or (["-implex", *(["-maxSubsteps", 1000] if material != "LadrunoHS" else [])] if kind == "-implex" else [])
    r, text = _child("soil_responses", tmp_path, material=material, solver=solver, names=names, more=[*more], plastic=plastic)
    run = r.pop("straight")
    for route in r:
        for name, got in r[route]["at once"].items():
            where = "%s, at once, %s" % (route, name)
            assert H.off(got, run["at once"][name]) <= 1.0e-10, where
            assert not H.lines(H.between(text, where), "WARNING"), H.between(text, where)


def test_the_implex_error_of_a_soil_is_not_in_the_save(tmp_path):
    """LadrunoSANISAND answers its stress at once, but the error of its last extrapolation reads 0 until the next step."""
    names = ["implexError", "implexDetail", "ImplexError", "ImplexDetail"]           # the material takes both spellings
    r, text = _child("soil_responses", tmp_path, material="LadrunoSANISAND", solver="assembled", names=names,
                     more=["-implex", "-maxSubsteps", 1000], plastic=1)
    run = r.pop("straight")
    assert max(run["at once"]["implexError"]) > 1.0e-4, "the deck shows nothing"
    for route in r:
        for name in names:
            where = "%s, at once, %s" % (route, name)
            assert H.lines(H.between(text, where), "WARNING", "particleResponse", NO_STEP), \
                "%s: answers %s for %s, without a word" % (where, max(r[route]["at once"][name]), max(run["at once"][name]))
            assert not H.lines(H.between(text, "%s, after a step, %s" % (route, name)), "WARNING")


@pytest.mark.parametrize("solver", ["assembled", "explicit"])
def test_every_tangent_of_a_soil_has_the_warning(solver, tmp_path):
    """Only `tangent` had it. The others of LadrunoSANISAND answered another number, or 0, and said nothing."""
    r, text = _child("soil_responses", tmp_path, material="LadrunoSANISAND", solver=solver, names=SANISAND_TANGENTS)
    run = r.pop("straight")
    for name in SANISAND_TANGENTS:
        d = H.off(r["wipe"]["at once"][name], run["at once"][name])
        assert d > 1.0e-3, "`%s` is the one of the run (%.1e): the deck shows nothing" % (name, d)
    for route in r:
        for name in SANISAND_TANGENTS:
            where = "%s, at once, %s" % (route, name)
            assert H.lines(H.between(text, where), "WARNING", "particleResponse", NO_STEP), \
                "%s: answers %s for %s, without a word" % (where, max(r[route]["at once"][name]), max(run["at once"][name]))
            where = "%s, after a step, %s" % (route, name)
            assert H.off(r[route]["after a step"][name], run["after a step"][name]) <= 1.0e-8, where
            assert not H.lines(H.between(text, where), "WARNING"), H.between(text, where)


def deck_chain(ops, tmp, step):
    """A run in three processes as the guide asks for it: restore, the Parameter of the soil stage again, on, save."""
    def analysis():
        ops.wipeAnalysis()
        ops.constraints("Transformation")
        ops.numberer("RCM")
        ops.system("UmfPack")
        ops.test("NormDispIncr", 1.0e-10, 40)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 0.05)
        ops.analysis("Static")

    def parameter():
        ops.parameter(5, "loadPattern", ops.getPatterns()[0], "materialState", 1)

    def go(n):
        if ops.mpm("analyze", n, 0.05) != 0:
            raise RuntimeError("mpm analyze failed")

    out = {}
    for k in ((1, 2, 3) if step == "straight" else (step,)):
        if step == "straight" and k > 1:
            pass
        elif k == 1:
            _soil_column(ops, "LadrunoHS", "assembled")
            analysis()
            parameter()
        else:
            H.fresh(ops, tmp / "a")
            H.mark("restore")
            if not H.ok(ops.restore, k - 1):
                return "refused"
            H.mark("on")
            out["tags"] = ops.getParamTags()
            analysis()
            parameter()
        if k == 2:
            ops.updateParameter(5, 1.0)
        go(3 - k // 2)
        if step != "straight":
            if k == 1:
                ops.database("File", str(tmp / "a"))
            ops.save(k)
    return {**out, "state": _state(ops)}


def test_a_chain_of_restarts_with_a_parameter(tmp_path):
    """#1252. A Parameter came back with the tag 0 and nothing in it, went into the next save beside the user's own, and that
    save could not be opened: a chain of restarts lost every save from the second process on."""
    want, _ = _child("chain", tmp_path, step="straight")
    tags = []
    for step in (1, 2, 3):
        got, text = _child("chain", tmp_path, step=step)
        assert got != "refused", "process %d cannot go on:\n%s" % (step, H.between(text, "restore"))
        tags += got.get("tags", [])
    assert tags == [], "a restore made the Parameters %s" % tags
    assert _same(got["state"], want["state"]) <= 1.0e-9


def deck_route_s(ops, tmp, load):
    """Route S asks for the drained pencil itself, for the limit of its step."""
    out = {}
    for route in ("straight", "in place", "wipe"):
        _pushed_block(ops, "DruckerPrager", "explicit")
        if load == "traction":
            ops.mpm("traction", "t", "xmin", 0.0, 0.0, 0.0, 1.0, 5000.0, 0.0)
        else:
            ops.mpm(*TWO_PHASE)
            ops.mpm("pfix", "ymax", 0.0)
        db = tmp / route.replace(" ", "_")
        if ops.mpm("analyze", 60, 1.0e-3) != 0:
            raise RuntimeError("mpm analyze failed")
        ops.database("File", str(db))
        ops.save(1)
        if route != "straight":
            _restore(ops, route, db, 1)
        out[route] = _state(ops) if H.ok(ops.mpm, "analyze", 20, 1.0e-3) else "refused"
    return out


@pytest.mark.parametrize("load", ["traction", "two-phase"])
def test_the_step_limit_of_route_s_after_a_restore(load, tmp_path):
    """Its first step after a restore is the one of the run."""
    r, _ = _child("route_s", tmp_path, load=load)
    for route in ("in place", "wipe"):
        assert r[route] != "refused", "%s: the run cannot go on" % route
        assert _same(r[route], r["straight"]) <= 1.0e-10, route


def deck_route_s_limit(ops, tmp, material, stage):
    """One small step after the restore, then one step of 0.49 and, on another way, of 0.53 times the drained pencil (0.57 for
    the pushed block: the limit of the run is 22 steps old there, and its particles moved, 6.5 % of the pencil)."""
    def build():
        if material == "LadrunoHS":
            _soil_column(ops, material, "explicit, two-phase")
        else:
            _pushed_block(ops, material, "explicit")
            ops.mpm(*TWO_PHASE)
            ops.mpm("pfix", "ymax", 0.0)

    def go(n, dt):
        if ops.mpm("analyze", n, dt) != 0:
            raise RuntimeError("mpm analyze failed")

    out, dt = {}, 2.0e-4 if material == "LadrunoHS" else 1.0e-3
    for route in ("straight", "in place", "wipe"):
        out[route] = {}
        for part in (0.49, 0.53 if material == "LadrunoHS" else 0.57):
            build()
            go(120, dt)
            if stage:
                ops.mpm("stage", 1, 1)
                go(120, dt)
            db = tmp / ("%s_%g" % (route.replace(" ", "_"), part))
            ops.database("File", str(db))
            ops.save(1)
            if route != "straight":
                _restore(ops, route, db, 1)
            go(1, 0.5 * dt)
            pencil = ops.mpm("criticalTimeStep", "drainedPencil")
            H.mark("%s, %g" % (route, part))
            taken = H.ok(ops.mpm, "analyze", 1, part * pencil)
            out[route][str(part)] = [pencil, taken, _state(ops)]
    H.mark("end")
    return out


@pytest.mark.parametrize("material, stage", [("LadrunoHS", 1), ("LadrunoHS", 0), ("DruckerPrager", 0)])
def test_route_s_asks_for_its_limit_again_after_the_first_step(material, stage, tmp_path):
    """The limit after a restore is the one of the run, half of the drained pencil. It came from another tangent and was kept for up
    to 100 steps: too small for a soil that yields, and too large for LadrunoHS in stage 0."""
    r, _ = _child("route_s_limit", tmp_path, material=material, stage=stage)
    run = r.pop("straight")
    low, high = run
    assert run[low][1] and not run[high][1], "the run itself: %s" % [run[p][1] for p in run]
    for route in r:
        for part in run:
            pencil, taken, state = r[route][part]
            assert pencil == pytest.approx(run[part][0], rel=1.0e-9), route
            assert taken is run[part][1], "%s: a step of %s x the pencil is %s, the run %s it" % (
                route, part, "taken" if taken else "refused", "takes" if run[part][1] else "refuses")
            assert _same(state, run[part][2]) <= 1.0e-9, "%s, %s" % (route, part)


def deck_lost_element(ops, tmp, route):
    """A particle element is removed by hand, then the save: a restore cannot give this host its materials."""
    _model(ops)
    _analysis(ops)
    _step(ops, 2)
    lost = _point(ops)
    ops.remove("element", lost)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    if route == "reopened":
        ops.database("File", str(tmp / "a"))
    _restore(ops, route, tmp / "a", 1)
    _analysis(ops)
    out = {}
    for name, command in {"criticalTimeStep": lambda: ops.mpm("criticalTimeStep"),
                          "pencil": lambda: ops.mpm("criticalTimeStep", "drainedPencil"),
                          "save": lambda: ops.save(2), "analyze": lambda: ops.mpm("analyze", 1, DT)}.items():
        H.mark(name)
        out[name] = H.ok(command)
    H.mark("end")
    return [lost, out]


@pytest.mark.parametrize("route", ["in place", "reopened", "wipe"])
def test_a_host_that_lost_a_particle_element(route, tmp_path):
    """Refused, with a reason: `criticalTimeStep` had read a material that is not there and ended the process. `save` tries
    to put host and elements together once more, and must not write a host that is not whole."""
    (lost, r), text = _child("lost_element", tmp_path, route=route)
    assert r == {name: False for name in r}, r
    assert H.lines(H.between(text, "criticalTimeStep"), "materials are incomplete"), H.between(text, "criticalTimeStep")
    for name in ("save", "analyze"):
        assert H.lines(H.between(text, name), "ERROR", "particle element %d is missing" % lost), H.between(text, name)


# --------------------------------------------------------------------------- #
#  Saves that are refused, and the same number again (#1577)                  #
# --------------------------------------------------------------------------- #

def deck_the_script_of_1577(ops, tmp, refused):
    """Fourteen steps in one go, and with a save 3 that was refused before the good one."""
    def back(tag):
        H.fresh(ops, tmp / "a")
        ops.restore(tag)
        _analysis(ops)

    _model(ops)
    _analysis(ops)
    _step(ops, 6)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    _step(ops, 8)
    want = _state(ops)
    if refused == "after a restore":                       # refused before #1578, accepted now: right in both cases
        back(1)
        H.ok(ops.save, 3)
    else:
        _model(ops)
        _analysis(ops)
        ops.database("File", str(tmp / "a"))
        if H.ok(ops.save, 3):
            raise RuntimeError("a save before the first step was accepted")
    back(1)
    _step(ops, 6)
    ops.save(3)
    back(3)
    _step(ops, 2)
    return [_state(ops), want]


@pytest.mark.parametrize("refused", ["after a restore", "before the first step"])
def test_a_good_save_after_a_refused_one(refused, tmp_path):
    (got, want), _ = _child("the_script_of_1577", tmp_path, refused=refused)
    assert _same(got, want) <= 1.0e-10


def deck_refused_over_a_good_one(ops, tmp):
    _model(ops)
    _analysis(ops)
    _step(ops, 3)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    ops.save(2)
    want = _state(ops)
    _model(ops)
    _analysis(ops)
    ops.database("File", str(tmp / "a"))
    out = {"refused": not H.ok(ops.save, 2)}
    for tag in (2, 1):
        H.fresh(ops, tmp / "a")
        H.mark("restore %d" % tag)
        out[str(tag)] = H.ok(ops.restore, tag) and _state(ops) == want
    H.mark("end")
    return out


def test_a_refused_save_over_a_good_one_does_not_come_back_as_a_state(tmp_path):
    """The files of number 2 hold parts of two states then. It has to be refused; number 1 stays as it is."""
    r, text = _child("refused_over_a_good_one", tmp_path)
    assert r == {"refused": True, "2": False, "1": True}
    assert H.lines(H.between(text, "restore 2"), "ERROR", "a.save.2"), H.between(text, "restore 2")


# --------------------------------------------------------------------------- #
#  The record of the host (#1505)                                             #
# --------------------------------------------------------------------------- #

def _pack(folder, name="a", tag=1):
    """The file with the record of the host: the longest vector of the save."""
    files = [(int(m[1]), f) for f in os.listdir(folder)
             if (m := re.fullmatch(r"%s\.VECs\.(\d+)\.%d" % (name, tag), f))]
    size, f = max(files)
    assert size > 500, files
    return size, Path(folder) / f


def deck_write(ops, tmp, kinds=("plain",), version=None, hardening=0.0):
    """Save 1 of each kind in a folder of its own."""
    for kind in kinds:
        (tmp / kind).mkdir()
        _model(ops, kind, hardening=hardening)
        _analysis(ops)
        if version is not None:
            ops.mpm("debug", "packVersion", version)
        _step(ops, 3)
        ops.database("File", str(tmp / kind / "a"))
        ops.save(1)
    ops.wipe()


def deck_read(ops, tmp, folders):
    out = {}
    for folder in folders:
        H.fresh(ops, tmp / folder / "a")
        H.mark(folder)
        out[folder] = H.ok(ops.restore, 1)
    H.mark("end")
    return out


def test_a_record_of_the_host_with_its_end_missing(tmp_path):
    """The script of #1505. The numbers that were not there read as 0, or as what was in memory."""
    _child("write", tmp_path)
    cuts = {"8 bytes": 8, "640 bytes": 640, "half": None}
    for name, cut in cuts.items():
        shutil.copytree(tmp_path / "plain", tmp_path / name)
        _, f = _pack(tmp_path / name)
        data = f.read_bytes()
        f.write_bytes(data[:-cut] if cut else data[:len(data) // 2])
    r, text = _child("read", tmp_path, folders=[*cuts])
    assert not any(r.values()), "restored without the last numbers of the host: %s" % r
    for name in cuts:
        assert f.name in H.between(text, name), "the message does not name the file:\n" + H.between(text, name)


def _change(folder, change):
    """Give the record of the host other numbers, also another length: then its length is changed where it is stored."""
    size, f = _pack(folder)
    data = f.read_bytes()
    assert len(data) == 8 + 8 * size, "more than one record in " + f.name
    new = change(list(struct.unpack("<%dd" % size, data[8:])))
    if len(new) != size:
        hits = []
        for g in os.listdir(folder):
            m = re.fullmatch(r"a\.IDs\.(\d+)\.1", g)
            if m:                                          # 4 bytes, then records of a tag and its numbers
                ints = [*struct.unpack("<%di" % ((folder / g).stat().st_size // 4), (folder / g).read_bytes())]
                hits += [(g, i, ints) for i, v in enumerate(ints) if v == size and i and (i - 1) % (int(m[1]) + 1)]
        assert len(hits) == 1, "the length of the record is not in one place: %s" % [h[:2] for h in hits]
        g, i, ints = hits[0]
        ints[i] = len(new)
        (folder / g).write_bytes(struct.pack("<%di" % len(ints), *ints))
        f.unlink()
    (folder / ("a.VECs.%d.1" % len(new))).write_bytes(data[:8] + struct.pack("<%dd" % len(new), *new))


@pytest.mark.parametrize("by", [-1, 1])
def test_a_record_of_another_length_is_refused(by, tmp_path):
    """One number less or more than the reader takes: it is not the layout that it knows."""
    kinds = ["plain", "seam", "open", "two"]
    _child("write", tmp_path, kinds=kinds)
    for kind in kinds:
        _change(tmp_path / kind, lambda d: d[:-1] if by < 0 else d + [0.0])
    r, text = _child("read", tmp_path, folders=kinds)
    assert not any(r.values()), "accepted with %+d number: %s" % (by, r)
    for kind in kinds:
        assert H.lines(H.between(text, kind), "ERROR", "restart pack", "corrupt"), H.between(text, kind)


def deck_counts(ops, tmp):
    """The two states of the particles are 17 lists each, every one with its length before it. One length is wrong."""
    size, f = _pack(tmp / "plain")
    data = f.read_bytes()
    good = list(struct.unpack("<%dd" % size, data[8:]))
    at, places = 57, []
    for state in range(2):
        for _ in range(17):
            assert good[at] in (64.0, 128.0, 192.0, 256.0), "the layout of the record is another one: find its lists"
            places.append(at)
            at += 1 + int(good[at])
        at += 2
    out = {}
    for name, place, count in [("the first is -5", places[0], -5.0), ("the first is too long", places[0], size + 1.0),
                               *(("list %d is empty" % k, p, 0.0) for k, p in enumerate(places))]:
        H.fresh(ops, tmp / "other")                        # lets the file go
        f.write_bytes(data[:8] + struct.pack("<%dd" % size, *good[:place], count, *good[place + 1:]))
        H.fresh(ops, tmp / "plain" / "a")
        H.mark(name)
        out[name] = H.ok(ops.restore, 1)
    H.mark("end")
    return out


def test_a_count_that_is_wrong(tmp_path):
    """The lists after it are read from the wrong place. The numbers that are left over, or missing, tell."""
    _child("write", tmp_path)
    r, text = _child("counts", tmp_path)
    assert len(r) == 36
    accepted = [name for name in r if r[name]]
    assert not accepted, accepted
    for name in r:
        assert H.lines(H.between(text, name), "ERROR"), "%s: refused without a word" % name


def deck_versions(ops, tmp):
    out = {}
    for version in range(1, 12):
        (tmp / str(version)).mkdir()
        deck_write(ops, tmp / str(version), version=version)
        H.fresh(ops, tmp / str(version) / "plain" / "a")
        out[version] = "refused"
        if H.ok(ops.restore, 1):
            _analysis(ops)
            _step(ops, 3)
            out[version] = _state(ops)
    _model(ops)
    _analysis(ops)
    _step(ops, 6)
    return [out, _state(ops)]


def test_every_version_of_the_record_is_read(tmp_path):
    """A record is read to its last number in every version, so the check above cannot refuse a good one."""
    (r, want), _ = _child("versions", tmp_path)
    assert len(r) == 11 and "refused" not in r.values(), [v for v in r if r[v] == "refused"]
    for version in r:
        assert _same(r[version], want) <= 1.0e-10, version


def deck_old_hardening(ops, tmp, then):
    """A record of version 10 with kinematic hardening has back stresses that are wrong for theta < 1 (#1457)."""
    H.fresh(ops, tmp / "plain" / "a")
    ops.restore(1)
    _analysis(ops)
    H.mark(then)
    if then == "save":
        ops.save(2)
    if then == "debug assemble":
        ops.mpm("debug", "assemble", str(tmp / "k.json"), DT)
    H.mark("analyze")
    _step(ops, 1)
    H.mark("end")


@pytest.mark.parametrize("then", ["analyze at once", "save", "debug assemble"])
def test_the_warning_for_old_back_stresses(then, tmp_path):
    """Once, before the numbers go on: also when they go into a new save, or a debug command is first."""
    _child("write", tmp_path, version=10, hardening=2.0e5)
    _, text = _child("old_hardening", tmp_path, then=then)
    said = [len(H.lines(H.between(text, m), "WARNING", "back stress")) for m in (then, "analyze")]
    assert sum(said) >= 1, "the wrong back stresses go on without a word"
    if then == "save":
        assert said[0] == 1, "the save writes them as version 11, and nothing says so"


# --------------------------------------------------------------------------- #
#  A database of an older build                                               #
# --------------------------------------------------------------------------- #

#: speed of the fastest particle after 14 steps of `_model(h=0.5)`; and what the writing build itself gives from save 3
STRAIGHT = 0.3158893139386745
ONE_GOOD = 0.3159795

OLD = {1: 6, 3: 12, 4: 12, 5: 12}                          # save: steps before it


def deck_old_writer(ops, tmp, step, folder):
    """Save 1 after 6 steps. Saves 3, 4 and 5: refused after a restore, then 1, 2 and 3 good ones after 12 steps."""
    db = str(Path(folder) / "mpm")
    if step == "straight":
        _model(ops, h=0.5)
        _analysis(ops)
        _step(ops, 14)
        return _speed(ops)
    if step == "save 1":
        _model(ops, h=0.5)
        _analysis(ops)
        _step(ops, 6)
        ops.database("File", db)
        ops.save(1)
        return None
    H.fresh(ops, db)
    ops.restore(1)
    _analysis(ops)
    tag = int(step.split()[-1])
    if step.startswith("refused"):
        if H.ok(ops.save, tag):
            raise RuntimeError("save %d was not refused: this is no old build" % tag)
        return None
    good = tag - 2
    _step(ops, 6 - 2 * (good - 1))
    for k in range(good):
        ops.save(tag)
        if k < good - 1:
            _step(ops, 2)
    return None


def write_fixture(folder):
    """The `mpm` files of data/wp1505_old_db. See its README."""
    import tempfile
    folder = Path(folder).resolve()
    with tempfile.TemporaryDirectory() as tmp:
        for step in ("save 1", "refused 3", "good 3", "refused 4", "good 4", "refused 5", "good 5"):
            _child("old_writer", Path(tmp), step=step, folder=str(folder))
        print("straight", _child("old_writer", Path(tmp), step="straight", folder="")[0])


def deck_old(ops, tmp, tag):
    for f in os.listdir(OLD_DB):
        if f.startswith("mpm."):
            shutil.copy(OLD_DB / f, tmp / f)
    H.fresh(ops, tmp / "mpm")
    H.mark("restore")
    ops.restore(tag)
    H.mark("on")
    _analysis(ops)
    _step(ops, 14 - OLD[tag])
    return _speed(ops)


@pytest.mark.parametrize("tag, want, warnings",
                         [(1, STRAIGHT, 0), (3, ONE_GOOD, 1), (4, STRAIGHT, 1), (5, STRAIGHT, 1)])
def test_a_database_of_an_older_build(tag, want, warnings, tmp_path):
    """Two and three good saves after the refused one are right, one is not (#1577): the build that wrote it reads the
    same, and the files do not tell, so there is a message."""
    got, text = _child("old", tmp_path, tag=tag)
    assert got == pytest.approx(want, rel=1.0e-6 if tag == 3 else 1.0e-9)
    said = H.lines(H.between(text, "restore"), "WARNING", "older build")
    assert len(said) == warnings, H.between(text, "restore")


# --------------------------------------------------------------------------- #
#  A kept analysis, and classic Tcl                                           #
# --------------------------------------------------------------------------- #

def deck_kept(ops, tmp, command):
    """#1540 with MPM: `database` again and `restore` with the analysis that was there."""
    _model(ops)
    _analysis(ops)
    _step(ops, 3)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    _step(ops, 5)
    want = _state(ops)
    ops.database("File", str(tmp / "a"))
    ops.restore(1)
    H.mark("restored")
    if command == "integrator":
        ops.integrator("Newmark", 0.5, 0.25)
    if command == "algorithm":
        ops.algorithm("KrylovNewton")
        ops.algorithm("Newton")
    _step(ops, 5)
    return [_state(ops), want]


@pytest.mark.parametrize("command", ["nothing", "integrator", "algorithm"])
def test_a_kept_analysis_on_a_reopened_database(command, tmp_path):
    (got, want), _ = _child("kept", tmp_path, command=command)
    assert _same(got, want) <= 1.0e-10


TCL = """
proc an {} { wipeAnalysis; constraints Transformation; numberer RCM; system UmfPack; test NormUnbalance 1e-6 40
  algorithm Newton; integrator Newmark .5 .25; analysis Transient }
model basic -ndm 2 -ndf 2
nDMaterial ElasticIsotropic 1 2e6 .25
mpm grid 1 -origin 0. 0. -h .25 -cells 8 6 -basis gimp
mpm mode implicit
mpm body 1 box 0. 0. 1. 1. -ppc 2 -mat 1 -rho 1700.
mpm fix ymin xy
mpm gravity 3. -9.81
an; mpm analyze 3 .01
database File a; save 1
"""
TCL_COMMAND = {"parameter": "parameter 1 loadPattern 1 E; updateParameter 1 9.e6", "rayleigh": "mpm rayleigh 50. 0.",
               "save": "set refused [catch {save 2}]", "criticalTimeStep": "mpm criticalTimeStep"}


@H.needs_tcl
@pytest.mark.parametrize("command", [*TCL_COMMAND])
def test_tcl_a_command_between_the_restore_and_the_next_step(command, tmp_path):
    go = "set refused 0; %s\nmpm analyze 3 .01; puts \"%%s [join [mpm particleData x]]\"\n" % TCL_COMMAND[command]
    out = H.tcl(TCL + go % "STRAIGHT" + "wipe; model basic -ndm 2 -ndf 2; database File a; restore 1; an\n"
                + go % "RESTORED" + "puts \"REFUSED $refused\"\nputs DECK-END\n", tmp_path)
    assert H.tcl_values(out, "REFUSED") == [0.0]
    assert H.off(H.tcl_values(out, "RESTORED"), H.tcl_values(out, "STRAIGHT")) <= 1.0e-10
