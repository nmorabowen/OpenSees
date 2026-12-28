"""#1540: a `restore` and the analysis that the script already had. Finite elements only; MPM has its own files.

An analysis sets itself up again when the stamp of the Domain is not the one it knows. A restore puts the stamp of
the save back, so the analysis was not told: in place it went on from its own old vectors, a wrong answer with return
code 0, and after a restore that makes the model anew its next use of a deleted object ended the process. Now
`restore` tells the analysis what it did. Also here: the velocity, the acceleration, the mass and the stiffness for
the damping that a restore in place left behind.

The answer that counts is the one of the run without a restore. Where a database does not hold the past of a
multi-step integrator the kept analysis has to equal one that is built again.

Forms of a restore: `in place` (nothing was changed since the save), `reopened` (`database` was given again: the model
is made anew, and the stamp is the one the analysis knows), `changed` (a node was added: made anew, another stamp).
"""
from __future__ import annotations

import os
import re
import sys
from pathlib import Path

import pytest

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS))
import ladruno_restore_harness as H                                                               # noqa: E402

pytestmark = pytest.mark.zone_a

ME = "test_ladruno_restore_kept_analysis_fe"
FORMS = ["in place", "reopened", "changed"]


def _child(deck, tmp, **args):
    return H.child(ME, deck, tmp, **args)


# --------------------------------------------------------------------------- #
#  One model and one way through a restore                                    #
# --------------------------------------------------------------------------- #

def _chain(ops, static=False, linear=False):
    """Three bars in a row and a fourth node tied to the last one."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for n in range(1, 5):
        ops.node(n, float(n - 1), 0.0)
        ops.fix(n, int(n == 1), 1)
        ops.mass(n, 1.0, 1.0)
    ops.node(5, 4.0, 0.0)
    ops.mass(5, 1.0, 1.0)
    ops.equalDOF(4, 5, 1, 2)
    ops.uniaxialMaterial("Elastic", 1, 1.0e4)
    ops.uniaxialMaterial("Steel01", 2, 30.0 if static else 20.0, 1.0e4, 0.1)
    for e in (1, 2, 3):
        ops.element("Truss", e, e, e + 1, 1.0, 1 if linear else 2)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(5, 60.0 if static else 400.0, 0.0)
    ops.load(2, 10.0 if static else 60.0, 0.0)


def _analysis(ops, static=False, integrator=None, algorithm=("Newton",), test=("NormUnbalance", 1.0e-9, 50),
              system="FullGeneral", handler=("Transformation",)):
    ops.wipeAnalysis()
    ops.constraints(*handler)
    ops.numberer("RCM")
    ops.system(system)
    ops.test(*test)
    ops.algorithm(*algorithm)
    ops.integrator(*(integrator or (("LoadControl", 0.1) if static else ("Newmark", 0.5, 0.25))))
    ops.analysis("Static" if static else "Transient")


def _step(ops, n, static=False, dt=0.01):
    for _ in range(n):
        if (ops.analyze(1) if static else ops.analyze(1, dt)) != 0:
            raise RuntimeError("analyze failed")


def _state(ops, nodes=(2, 3, 4, 5)):
    return [ops.getTime()] + [get(n, 1) for get in (ops.nodeDisp, ops.nodeVel) for n in nodes]


def _back(ops, form, db):
    """`restore 1` in one of the FORMS. The steps between the save and it are the ones of the caller."""
    if form == "reopened":
        ops.database("File", str(db))
    elif form == "changed":
        ops.node(99, 99.0, 0.0)
    ops.restore(1)


# --------------------------------------------------------------------------- #
#  The two scripts of the issue                                               #
# --------------------------------------------------------------------------- #

def deck_issue(ops, tmp, how):
    def analysis():
        ops.wipeAnalysis()
        ops.system("UmfPack")
        ops.numberer("RCM")
        ops.constraints("Transformation")
        ops.test("NormUnbalance", 1.0e-10, 20)
        ops.algorithm("Newton")
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")

    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 1.0, 0.0)
    ops.fix(1, 1, 1)
    ops.fix(2, 0, 1)
    ops.mass(2, 1.0, 1.0)
    ops.uniaxialMaterial("Elastic", 1, 1.0e3)
    ops.element("Truss", 1, 1, 2, 1.0, 1)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0, 0.0)
    analysis()
    _step(ops, 1)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    _step(ops, 1)
    right = [ops.nodeDisp(2, 1)]
    _step(ops, 4)
    right.append(ops.nodeDisp(2, 1))
    if how.startswith("reopened"):
        ops.database("File", str(tmp / "a"))
    ops.restore(1)
    H.mark("restored")
    if how == "built again":
        analysis()
    if how == "reopened, integrator":
        ops.integrator("Newmark", 0.5, 0.25)
    _step(ops, 1)
    got = [ops.nodeDisp(2, 1)]
    _step(ops, 4)
    return {"got": got + [ops.nodeDisp(2, 1)], "right": right}


@pytest.mark.parametrize("how", ["kept", "built again", "reopened, kept", "reopened, integrator"])
def test_the_scripts_of_the_issue(how, tmp_path):
    r, _ = _child("issue", tmp_path, how=how)
    assert H.off(r["got"], r["right"]) <= 1.0e-12, r


# --------------------------------------------------------------------------- #
#  Every command between the restore and the next step                        #
# --------------------------------------------------------------------------- #

def _commands(ops, static, tmp):
    """name: (command, does its answer belong to the comparison)"""
    again = ("LoadControl", 0.1) if static else ("Newmark", 0.5, 0.25)
    both = {
        "nothing": (lambda: None, 1),
        "integrator": (lambda: ops.integrator(*again), 0),
        "algorithm": (lambda: ops.algorithm("KrylovNewton"), 0),
        "test": (lambda: ops.test("NormDispIncr", 1.0e-12, 30), 0),
        "system": (lambda: ops.system("BandGeneral"), 0),
        "numberer": (lambda: ops.numberer("Plain"), 0),
        "analysis": (lambda: ops.analysis("Static" if static else "Transient"), 0),
        "eigen": (lambda: ops.eigen("-fullGenLapack", 2), 1),
        "printA": (lambda: ops.printA("-ret"), 1),
        "printB": (lambda: ops.printB("-ret"), 0),
        "ladrunoTrialResidualNorm": (lambda: ops.ladrunoTrialResidualNorm(), 0),
        "wipeAnalysis": (lambda: _analysis(ops, static), 0),
        "reactions": (lambda: (ops.reactions(), ops.nodeReaction(1, 1))[1], 1),
        "domainChange": (lambda: ops.domainChange(), 0),
        "a node": (lambda: (ops.node(9, 9.0, 0.0), ops.fix(9, 1, 1)), 0),
        "mass": (lambda: ops.mass(3, 1.0, 1.0), 0),
        "record": (lambda: ops.record(), 0),
        "testNorm": (lambda: ops.testNorm(), 0),
        "print": (lambda: ops.printModel("-file", str(tmp / "model.txt")), 0),
        "setTime": (lambda: ops.setTime(ops.getTime()), 0),
        "systemSize": (lambda: ops.systemSize(), 1),
    }
    if static:
        return {**both, "DisplacementControl": (lambda: ops.integrator("DisplacementControl", 4, 1, 1.0e-3), 0),
                "ArcLength": (lambda: ops.integrator("ArcLength", 0.1, 0.1), 0)}
    return {**both, "criticalTimeStep": (lambda: ops.criticalTimeStep(), 1),
            "HHT": (lambda: ops.integrator("HHT", 0.9), 0), "TRBDF2": (lambda: ops.integrator("TRBDF2"), 0),
            "eigen twice": (lambda: (ops.eigen("-fullGenLapack", 2), ops.eigen("-fullGenLapack", 2))[1], 1),
            "ritzVectors": (lambda: list(ops.ritzVectors(2, "-dir", 1)), 0)}


#: they read the matrix or the unbalance of an analysis that a model made anew does not have yet
NOT_SET_UP = ["printA", "printB", "ladrunoTrialResidualNorm"]


def deck_commands(ops, tmp, static, form):
    out = {}
    for name in _commands(ops, static, tmp):
        row = []
        for way in ("straight", form):
            H.mark("%s, %s" % (name, way))
            _chain(ops, static)
            _analysis(ops, static)
            if not static:
                ops.eigen("-fullGenLapack", 2)             # the same solver is there when `eigen` comes again
            _step(ops, 3, static)
            db = tmp / ("%s_%s" % (name.replace(" ", "_"), way.replace(" ", "_")))
            ops.database("File", str(db))
            ops.save(1)
            if way != "straight":
                _step(ops, 2, static)
                _back(ops, form, db)
            answer = "refused"
            try:
                answer = _commands(ops, static, tmp)[name][0]()
            except Exception:
                pass
            H.mark("%s, %s, on" % (name, way))
            _step(ops, 3, static)
            row.append([answer, _state(ops)])
        out[name] = [*row, _commands(ops, static, tmp)[name][1]]
    H.mark("end")
    return out


def _flat(x):
    return [float(v) for v in re.findall(r"-?\d+\.?\d*(?:e[-+]?\d+)?", repr(x))]


@pytest.mark.parametrize("form", FORMS)
@pytest.mark.parametrize("static", [0, 1], ids=["transient", "static"])
def test_every_command_before_the_next_step(static, form, tmp_path):
    r, text = _child("commands", tmp_path, static=static, form=form)
    for name, ((want, straight), (got, end), compare) in r.items():
        assert want != "refused", "%s is refused in the run without a restore: the deck shows nothing" % name
        assert H.off(end, straight) <= 1.0e-9, "%s: the run after it is another one" % name
        if form != "in place" and name in NOT_SET_UP:
            said = H.between(text, "%s, %s" % (name, form))
            assert got == "refused" and H.lines(said, name, "restore", "analyze"), "%s: %s\n%s" % (name, got, said)
            continue
        assert got != "refused", name
        if compare and want is not None:
            assert H.off(_flat(got), _flat(want)) <= 1.0e-8, "%s answers %s for %s" % (name, got, want)


def deck_print_after_a_step(ops, tmp, static):
    """The three commands that were refused answer after the next step."""
    out = []
    for way in ("straight", "reopened"):
        _chain(ops, static)
        _analysis(ops, static)
        _step(ops, 3, static)
        ops.database("File", str(tmp / "a"))
        ops.save(1)
        if way == "reopened":
            _back(ops, way, tmp / "a")
        _step(ops, 1, static)
        out.append([ops.printA("-ret"), ops.printB("-ret"), ops.ladrunoTrialResidualNorm()])
    return out


@pytest.mark.parametrize("static", [0, 1], ids=["transient", "static"])
def test_the_matrix_after_the_next_step(static, tmp_path):
    (straight, got), _ = _child("print_after_a_step", tmp_path, static=static)
    assert H.off(got[0], straight[0]) <= 1.0e-10
    assert max(map(abs, got[1] + [got[2]])) <= 1.0e-6 * 400.0             # an equilibrium: the unbalance is noise


def deck_modal_damping(ops, tmp, form):
    """The nodes made anew have no eigenvectors: `modalDamping` asks for `eigen` instead of ending the process."""
    out = {}
    for way in ("straight", form):
        _chain(ops, linear=True)
        _analysis(ops)
        ops.eigen("-fullGenLapack", 2)
        ops.modalDamping(0.1)
        _step(ops, 3)
        ops.database("File", str(tmp / way.split()[0]))
        ops.save(1)
        if way != "straight":
            _step(ops, 2)
            _back(ops, way, tmp / way.split()[0])
            H.mark("modalDamping")
            out["accepted"] = H.ok(ops.modalDamping, 0.1)
            H.mark("eigen")
            ops.eigen("-fullGenLapack", 2)
            ops.modalDamping(0.1)
        _step(ops, 5)
        out[way] = _state(ops)
    return out


@pytest.mark.parametrize("form", FORMS)
def test_modal_damping(form, tmp_path):
    r, _ = _child("modal_damping", tmp_path, form=form)
    assert H.off(r[form], r["straight"]) <= 1.0e-9
    assert r["accepted"] is (form == "in place")


# --------------------------------------------------------------------------- #
#  Integrators and algorithms                                                 #
# --------------------------------------------------------------------------- #

POLY = ("-polyOrder", 3)
#: a new one of these, made at the save, gives the bits of the run: the state of the nodes is all they need
ONE_STEP = {
    "Newmark": ("Newmark", 0.5, 0.25), "Newmark D": ("Newmark", 0.5, 0.25, "-form", "D"),
    "Newmark A": ("Newmark", 0.5, 0.25, "-form", "A"), "HHT": ("HHT", 0.8),
    "GeneralizedAlpha": ("GeneralizedAlpha", 1.0, 0.8), "WilsonTheta": ("WilsonTheta", 1.42),
    "Collocation": ("Collocation", 1.4), "LadrunoHHT": ("LadrunoHHT", 0.8),
    "LadrunoGeneralizedAlpha": ("LadrunoGeneralizedAlpha", 1.0, 0.8), "NewmarkExplicit": ("NewmarkExplicit", 0.5),
    "HHTExplicit": ("HHTExplicit", 0.8), "KRAlphaExplicit": ("KRAlphaExplicit", 0.8),
    "ExplicitBathe": ("ExplicitBathe", 0.54), "AlphaOS": ("AlphaOS", 0.8),
    "CentralDifferenceAlternative": ("CentralDifferenceAlternative",),
    "HHTHSFixedNumIter": ("HHTHSFixedNumIter", 0.8, *POLY),
    "NewmarkHSFixedNumIter": ("NewmarkHSFixedNumIter", 0.5, 0.25, *POLY),
    "CollocationHSFixedNumIter": ("CollocationHSFixedNumIter", 1.4, *POLY),
    "NewmarkHSIncrReduct": ("NewmarkHSIncrReduct", 0.5, 0.25, 0.5),
    "NewmarkHSIncrLimit": ("NewmarkHSIncrLimit", 0.5, 0.25, 1.0e3), "HHTHSIncrReduct": ("HHTHSIncrReduct", 0.8, 0.5),
}
#: newStep() of these reads vectors that only commit() filled. One that is made in mid run is wrong (also without a
#: restore), so there is no "built again" to compare with: the run without a restore is the only answer
TP = {
    "HHT_TP": ("HHT_TP", 0.8), "HHTGeneralized_TP": ("HHTGeneralized_TP", 0.8),
    "HHTGeneralizedExplicit_TP": ("HHTGeneralizedExplicit_TP", 0.8, 0.6),
    "HHTHSIncrLimit_TP": ("HHTHSIncrLimit_TP", 0.8, 1.0e3), "HHTHSIncrReduct_TP": ("HHTHSIncrReduct_TP", 0.8, 0.5),
    "HHTHSFixedNumIter_TP": ("HHTHSFixedNumIter_TP", 0.8), "AlphaOS_TP": ("AlphaOS_TP", 0.8),
    "AlphaOSGeneralized_TP": ("AlphaOSGeneralized_TP", 0.8),
}
#: these need the steps before the save, which no database holds: they start again, as a new one does
MULTI_STEP = {
    "TRBDF2": ("TRBDF2",), "TRBDF3": ("TRBDF3",), "Houbolt": ("Houbolt",), "BackwardEuler": ("BackwardEuler",),
    "CentralDifference": ("CentralDifference",), "CentralDifferenceNoDamping": ("CentralDifferenceNoDamping",),
    "CentralDifferenceLadruno": ("CentralDifferenceLadruno",), "ExplicitDifference": ("ExplicitDifference",),
}
ALGORITHMS = {
    "Linear -factorOnce": ("Linear", "-factorOnce"), "ModifiedNewton": ("ModifiedNewton",),
    "ModifiedNewton -factoronce": ("ModifiedNewton", "-factoronce"), "ExpressNewton": ("ExpressNewton", 2),
    "ExpressNewton -factorOnce": ("ExpressNewton", 2, 1.0, "-initialTangent", "-factorOnce"),
    "KrylovNewton": ("KrylovNewton",), "BFGS": ("BFGS",),
}
STATIC = {
    # not LoadControl with an adaptive step: the size of its next step is the one of its last step, in every build
    "LoadControl": ("LoadControl", 0.1),
    "DisplacementControl": ("DisplacementControl", 4, 1, 0.002), "ArcLength": ("ArcLength", 0.1, 0.1),
    "ArcLength1": ("ArcLength1", 0.1, 0.1), "MinUnbalDispNorm": ("MinUnbalDispNorm", 0.1),
    "LadrunoArcLength": ("LadrunoArcLength", 0.1, 0.1),
}
EXPLICIT = ("Explicit", "OS", "Difference", "Bathe")


def _build(ops, name):
    static = name in STATIC
    linear = name in ALGORITHMS or any(w in name for w in EXPLICIT)
    if name in ALGORITHMS:
        integrator, algorithm = ("Newmark", 0.5, 0.25), ALGORITHMS[name]
    else:
        integrator = {**ONE_STEP, **TP, **MULTI_STEP, **STATIC}[name]
        algorithm = ("Linear",) if linear else ("Newton",)
    test = ("FixedNumIter", 6) if "HS" in name else ("NormUnbalance", 1.0e-9, 50)
    return static, linear, lambda: _analysis(ops, static, integrator, algorithm, test)


def _way(ops, name, way, db, between=2):
    """Three steps, the save, `between` steps, back, five steps."""
    static, linear, analysis = _build(ops, name)
    _chain(ops, static, linear)
    analysis()
    _step(ops, 3, static)
    ops.database("File", str(db))
    ops.save(1)
    if way != "straight":
        _step(ops, between, static)
        _back(ops, "reopened" if "reopened" in way else "in place", db)
        if "built again" in way:
            analysis()
    H.mark("%s, %s, on" % (name, way))
    _step(ops, 5, static)
    return _state(ops)


def deck_integrators(ops, tmp, names, ways, between=2):
    out = {}
    for name in names:
        for way in ways:
            H.mark("%s, %s" % (name, way))
            try:
                got = _way(ops, name, way, tmp / re.sub(r"\W", "_", name + way), between)
            except RuntimeError:
                got = "failed"
            out.setdefault(name, {})[way] = got
    H.mark("end")
    return out


def _compare(r, way, reference, tol):
    wrong = {}
    for name, row in r.items():
        assert row[reference] != "failed", "%s does not run in this deck: %s" % (name, reference)
        d = 9.9 if row[way] == "failed" else H.off(row[way], row[reference])
        if d > tol:
            wrong[name] = "%.1e" % d
    assert not wrong, "%s: off the run %s" % (way, wrong)


@pytest.mark.parametrize("way", ["in place", "reopened"])
def test_a_kept_transient_analysis_gives_the_run_without_a_restore(way, tmp_path):
    names = [*ONE_STEP, *TP, *ALGORITHMS]
    r, _ = _child("integrators", tmp_path, names=names, ways=["straight", way])
    _compare(r, way, "straight", 1.0e-10)


@pytest.mark.parametrize("way", ["in place", "reopened"])
def test_a_kept_multi_step_integrator_starts_again(way, tmp_path):
    r, text = _child("integrators", tmp_path, names=[*MULTI_STEP], ways=["straight", way, way + ", built again"])
    _compare(r, way, way + ", built again", 0.0)
    for name in MULTI_STEP:                                # what the lost past costs here, 57 % when it was mixed
        assert H.off(r[name][way], r[name]["straight"]) <= 0.15, name
    said = H.lines(text, "WARNING restore", "CentralDifferenceNoDamping")
    assert len(said) == 2, "the kept analysis has to say it, once a restore: %s" % said


@pytest.mark.parametrize("way", ["in place", "reopened"])
def test_a_kept_static_analysis_gives_the_run_without_a_restore(way, tmp_path):
    r, _ = _child("integrators", tmp_path, names=[*STATIC], ways=["straight", way])
    _compare(r, way, "straight", 1.0e-10)


def test_a_restore_without_a_step_since_the_save_changes_nothing(tmp_path):
    """Here the integrators have the past that the database has not: they must not lose it."""
    names = [*ONE_STEP, *TP, *ALGORITHMS, *MULTI_STEP, *STATIC]
    r, text = _child("integrators", tmp_path, names=names, ways=["straight", "in place"], between=0)
    _compare(r, "in place", "straight", 0.0)
    assert not H.lines(text, "WARNING restore")


def deck_restored_at_once(ops, tmp, name):
    static, linear, analysis = _build(ops, name)
    _chain(ops, static, linear)
    analysis()
    _step(ops, 3, static)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    H.mark("restore")
    ops.restore(1)
    H.mark("end")


def test_a_restore_at_once_says_nothing(tmp_path):
    """The analysis is not set up again here, so nothing is lost. OpenSeesMP does it, and says so: test_ladruno_restore_mp.py."""
    _, text = _child("restored_at_once", tmp_path, name="CentralDifferenceNoDamping")
    assert H.between(text, "restore").strip() == ""


def deck_a_step_that_failed(ops, tmp, name):
    """`save 1`, a step that does not converge, `restore 1`: the state is the saved one, the integrator is not."""
    out = {}
    for way in ("straight", "kept", "built again"):
        ops.wipe()
        ops.model("basic", "-ndm", 1, "-ndf", 1)
        ops.uniaxialMaterial("Steel01", 1, 1.0, 100.0, 0.05)
        for k in range(4):
            ops.node(k, float(k))
            ops.mass(k, 0.1)
        ops.fix(0, 1)
        for k in (1, 2, 3):
            ops.element("Truss", k, k - 1, k, 1.0, 1)
        ops.timeSeries("Trig", 1, 0.0, 100.0, 0.7)
        ops.pattern("Plain", 1, 1)
        ops.load(3, 1.5)
        integrator = {**ONE_STEP, **MULTI_STEP}[name]
        _analysis(ops, integrator=integrator, test=("NormUnbalance", 1.0e-9, 60))
        _step(ops, 23, dt=0.02)
        ops.database("File", str(tmp / way.replace(" ", "_")))
        ops.save(1)
        if way != "straight":
            ops.test("NormUnbalance", 1.0e-300, 2)
            if ops.analyze(1, 0.02) == 0:
                raise RuntimeError("the step did not fail: the deck shows nothing")
            ops.test("NormUnbalance", 1.0e-9, 60)
            ops.restore(1)
            if way == "built again":
                _analysis(ops, integrator=integrator, test=("NormUnbalance", 1.0e-9, 60))
        _step(ops, 20, dt=0.02)
        out[way] = [ops.nodeDisp(k, 1) for k in (1, 2, 3)]
    return out


@pytest.mark.parametrize("name", ["Houbolt", "Newmark", "HHT"])
def test_a_step_that_failed_between_the_save_and_the_restore(name, tmp_path):
    r, _ = _child("a_step_that_failed", tmp_path, name=name)
    assert r["kept"] == r["built again"]
    assert H.off(r["kept"], r["straight"]) <= (0.1 if name in MULTI_STEP else 1.0e-8)


# --------------------------------------------------------------------------- #
#  A committed state that changes without a step                              #
# --------------------------------------------------------------------------- #

BY_HAND = {"setNodeDisp": 0.05, "setNodeVel": 5.0, "setNodeAccel": 500.0}


def deck_state_by_hand(ops, tmp, name):
    """`save 1`, a committed state given by hand, a command that sets the analysis up with it, `restore 1`."""
    static, linear, analysis = _build(ops, name)
    integrator = {**ONE_STEP, **MULTI_STEP}[name]
    cases = {"right": (None, "integrator"), "integrator alone": (None, "integrator"),
             **{c + ", integrator": (c, "integrator") for c in BY_HAND}, "setNodeVel, eigen": ("setNodeVel", "eigen")}
    out = {}
    for case, (command, then) in cases.items():
        _chain(ops, static, linear)
        analysis()
        _step(ops, 3)
        ops.database("File", str(tmp / re.sub(r"\W", "_", case)))
        ops.save(1)
        if command:
            for n in (2, 3, 4):
                getattr(ops, command)(n, 1, BY_HAND[command], "-commit")
        if then == "integrator":
            ops.integrator(*integrator)
        else:
            ops.eigen("-fullGenLapack", 2)
        if case != "right":                                # a new integrator at the save, and no restore at all
            ops.restore(1)
        _step(ops, 5)
        out[case] = _state(ops)
    H.mark("end")
    return out


@pytest.mark.parametrize("name", ["Newmark", "ExplicitBathe", "CentralDifferenceLadruno"])
def test_a_state_that_was_given_by_hand(name, tmp_path):
    """`setNodeDisp | Vel | Accel ... -commit` change the committed state and are no step: the restore took the state for the
    one of the save, and the integrator went on from the numbers it had read in between."""
    r, _ = _child("state_by_hand", tmp_path, name=name)
    right = r.pop("right")
    wrong = {case: "%.1e" % H.off(r[case], right) for case in r if H.off(r[case], right) > 1.0e-10}
    assert not wrong, "off the run: %s" % wrong


HOLD = ["Newmark", "CentralDifference", "ExplicitDifference", "Houbolt", "BackwardEuler", "TRBDF2"]
#: a state that more than one save holds: whichever of them is restored, nothing has changed
SAME_STATE = ["save 2, restore 1", "save 2, restore 1, restore 2", "save 2, restore 1, restore 2, restore 1", "save 2, save 3, restore 2",
              "restore 1, save 2, restore 1"]
#: the last restore brings another state back than the one that the integrator has read. The number: the steps that were
#: made when it was saved. The database `other` has a save 1 that was made after two steps
OTHER_STATE = {"step, restore 1": 3, "save 2, step, restore 1": 3, "save 2, step, restore 2": 3, "step, save 2, restore 1": 3,
               "save 2, step, save 1, restore 2": 3, "step, save 2, restore 1, eigen, restore 2": 4,
               "save 2, setNodeVel, integrator, restore 1": 3, "save 2, setNodeVel, integrator, restore 2": 3,
               "step, save 2, database a, restore 1, save 3, eigen, restore 2": 4, "save 2, database other, save 2, restore 1": 2}


def deck_saves_of_one_state(ops, tmp, name, orders):
    """`save 1` after three steps, the words of the order, five steps with the analysis that is there."""
    static, linear, analysis = _build(ops, name)
    out = {}
    for order in ("straight", "built again after 2", "built again after 3", "built again after 4", *orders):
        folder = tmp / re.sub(r"\W", "_", order)
        folder.mkdir()
        _chain(ops, static, linear)
        analysis()
        if order.startswith("built again"):
            _step(ops, int(order.split()[-1]))
            analysis()
            _step(ops, 5)
            out[order] = _state(ops)
            continue
        _step(ops, 2)
        if "other" in order:
            ops.database("File", str(folder / "other"))
            ops.save(1)
        _step(ops, 1)
        ops.database("File", str(folder / "a"))
        ops.save(1)
        H.mark(order)
        for word in order.split(", ") if order != "straight" else ():
            word, _, what = word.partition(" ")
            if word in ("save", "restore"):
                getattr(ops, word)(int(what))
            elif word == "step":
                _step(ops, 1)
            elif word == "database":
                ops.database("File", str(folder / what))
            elif word == "setNodeVel":
                ops.setNodeVel(3, 1, BY_HAND["setNodeVel"], "-commit")
            elif word == "integrator":
                ops.integrator(*{**ONE_STEP, **MULTI_STEP}[name])
            else:
                ops.eigen("-fullGenLapack", 2)
        _step(ops, 5)
        out[order] = _state(ops)
    H.mark("end")
    return out


def _orders(tmp, name, orders):
    r, _ = _child("saves_of_one_state", tmp, name=name, orders=[*orders])
    again = H.off(r["built again after 3"], r["straight"])
    assert again > 1.0e-4 if name in MULTI_STEP else again <= 1.0e-10, "the deck shows nothing: %.1e" % again
    return r


@pytest.mark.parametrize("name", HOLD)
def test_a_state_that_is_held_by_more_than_one_save(name, tmp_path):
    """`save 1; save 2; restore 1`: the state is the one that is there. The Domain knew only the last of the two numbers, so an
    integrator that needs the steps before lost them."""
    r = _orders(tmp_path, name, SAME_STATE)
    wrong = {order: "%.1e" % H.off(r[order], r["straight"]) for order in SAME_STATE if r[order] != r["straight"]}
    assert not wrong, "nothing was changed since the save, and the run after it is another one: %s" % wrong


@pytest.mark.parametrize("name", HOLD)
def test_a_save_that_does_not_hold_the_present_state(name, tmp_path):
    """The other way round: a number whose state is gone is forgotten, and the integrator reads the state that came back."""
    r = _orders(tmp_path, name, OTHER_STATE)
    d = {order: H.off(r[order], r["built again after %d" % steps]) for order, steps in OTHER_STATE.items()}
    wrong = {order: "%.1e" % d[order] for order in d if d[order] > 1.0e-10}
    assert not wrong, "the integrator goes on from another state than the one of the save: %s" % wrong


def deck_pressure_by_hand(ops, tmp):
    """`setNodePressure` commits the velocity of the pressure node, which has no other link to the bar."""
    out = {}
    for case in ("right", "setNodePressure"):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 1.0, 0.0)
        ops.fix(1, 1, 1)
        ops.fix(2, 0, 1)
        ops.mass(2, 2.0, 2.0)
        ops.uniaxialMaterial("Elastic", 1, 100.0)
        ops.element("Truss", 1, 1, 2, 1.0, 1)
        ops.model("basic", "-ndm", 2, "-ndf", 1)
        ops.node(3, 1.0, 0.0)
        ops.mass(3, 1.0)
        ops.pressureConstraint(2, 3)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 5.0, 0.0)
        _analysis(ops, handler=("Plain",), algorithm=("Linear",))
        _step(ops, 5)
        ops.database("File", str(tmp / case))
        ops.save(1)
        if case != "right":
            ops.setNodePressure(2, 7.0)
        ops.integrator("Newmark", 0.5, 0.25)
        ops.restore(1)
        _step(ops, 3)
        out[case] = [ops.nodeDisp(2, 1), ops.nodeVel(3, 1), ops.nodeDisp(3, 1)]
    return out


def test_a_pressure_that_was_given_by_hand(tmp_path):
    r, _ = _child("pressure_by_hand", tmp_path)
    assert r["right"][0] != 0.0
    assert r["setNodePressure"] == pytest.approx(r["right"], rel=1.0e-12, abs=1.0e-12)


BACK_TO_START = ["steps, reset", "steps, reset, steps", "reset", "steps, InitialStateAnalysis off", "InitialStateAnalysis off",
                 "InitialStateAnalysis on and off, steps"]


def deck_back_to_start(ops, tmp, name):
    """`save 1`, back to the initial state by `reset` or `InitialStateAnalysis off`, `restore 1`, on with the analysis that is
    there. A recorder and a Parameter live through it: the model is not made anew."""
    static, linear, analysis = _build(ops, name)
    out = {}
    for case in ("right", *BACK_TO_START):
        _chain(ops, static, linear)
        analysis()
        db = tmp / re.sub(r"\W", "_", case)
        ops.parameter(7, "element", 1, "E")
        ops.recorder("Node", "-file", str(db) + ".txt", "-time", "-node", 4, "-dof", 1, "disp")
        _step(ops, 3)
        ops.database("File", str(db))
        ops.save(1)
        H.mark(case)
        for word in case.split(", ") if case != "right" else ():
            if word == "steps":
                _step(ops, 2)
            elif word == "reset":
                ops.reset()
            else:
                for flag in word.split()[1:]:
                    if flag != "and":
                        ops.InitialStateAnalysis(flag)
        if case == "right":
            analysis()                                     # what a multi-step integrator has after a restore
        else:
            ops.restore(1)
        _step(ops, 5)
        out[case] = [_state(ops), ops.getParamTags()]
        ops.wipe()
        out[case].append([round(100 * float(s.split()[0])) for s in Path(str(db) + ".txt").read_text().splitlines()])
    H.mark("end")
    return out


@pytest.mark.parametrize("name", ["Newmark", "HHT", "CentralDifferenceLadruno"])
def test_back_to_the_initial_state_and_then_a_restore(name, tmp_path):
    r, text = _child("back_to_start", tmp_path, name=name)
    right = r.pop("right")[0]
    for case, (state, tags, rows) in r.items():
        assert H.off(state, right) <= 1.0e-10, "%s: off the run by %.1e" % (case, H.off(state, right))
        assert tags == [7], "%s: the Parameter is gone" % case
        assert rows[:3] == [1, 2, 3] and rows[-5:] == [4, 5, 6, 7, 8], "%s: the recorder wrote %s" % (case, rows)
        assert len(rows) == 8 + 2 * case.count("steps"), "%s: the recorder wrote %s" % (case, rows)
        assert not H.lines(H.between(text, case), "WARNING Domain::recvSelf"), "%s: the model was made anew" % case


# --------------------------------------------------------------------------- #
#  What a restore in place left behind                                        #
# --------------------------------------------------------------------------- #

def _cantilever(ops, *mass):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 1.0, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.geomTransf("Linear", 1)
    ops.element("elasticBeamColumn", 1, 1, 2, 1.0, 1.0e3, 0.3, 1, *mass)


def deck_gravity(ops, tmp, way):
    """Static gravity, save 1, an earthquake, restore 1, the earthquake again. The save has no velocities."""
    def transient():
        _analysis(ops, test=("NormDispIncr", 1.0e-12, 40), system="BandGeneral", handler=("Plain",))

    _cantilever(ops)
    ops.mass(2, 1.0, 1.0, 0.01)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, -1.0, 0.0)
    _analysis(ops, True, test=("NormDispIncr", 1.0e-12, 40), system="BandGeneral", handler=("Plain",))
    _step(ops, 10, True)
    ops.loadConst("-time", 0.0)
    ops.timeSeries("Trig", 2, 0.0, 10.0, 0.4)
    ops.pattern("Plain", 2, 2)
    ops.load(2, 0.0, 5.0, 0.0)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    transient()
    _step(ops, 30)
    first = ops.nodeDisp(2, 2)
    if way == "a new process":
        H.fresh(ops, tmp / "a", ndf=3)
    ops.restore(1)
    if way != "in place, kept":
        transient()
    rest = [ops.nodeVel(2, 2), ops.nodeAccel(2, 2)]
    _step(ops, 30)
    return {"first": first, "at rest": rest, "again": ops.nodeDisp(2, 2)}


@pytest.mark.parametrize("way", ["in place, kept", "in place, built again", "a new process"])
def test_an_earthquake_twice_from_one_gravity_stage(way, tmp_path):
    r, _ = _child("gravity", tmp_path, way=way)
    assert r["at rest"] == [0.0, 0.0], "the nodes keep the motion of the run left behind"
    assert r["again"] == pytest.approx(r["first"], rel=1.0e-9)
    assert abs(r["first"]) > 1.0e-3


def deck_mass(ops, tmp):
    def go():
        _analysis(ops, handler=("Plain",))
        _step(ops, 5)
        return ops.nodeDisp(2, 2)

    _cantilever(ops, "-mass", 1.0)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, 1.0, 0.0)
    _analysis(ops, handler=("Plain",))
    _step(ops, 2)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    out = {"light": go()}
    ops.restore(1)
    ops.mass(2, 5.0, 5.0, 0.1)
    out["heavy"] = go()
    ops.restore(1)
    return {**out, "mass": ops.nodeMass(2), "light again": go()}


def test_a_mass_that_was_given_after_the_save(tmp_path):
    r, _ = _child("mass", tmp_path)
    assert abs(r["heavy"] / r["light"] - 1.0) > 0.01, "the mass has no effect: the deck shows nothing"
    assert r["mass"] == [0.0, 0.0, 0.0]
    assert r["light again"] == pytest.approx(r["light"], rel=1.0e-9)


def deck_load(ops, tmp, static):
    """A save before the first step: no node has a load yet. The load of the last step is no part of it."""
    _chain(ops, static)
    _analysis(ops, static)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    out = {"at the save": [ops.nodeUnbalance(n, 1) for n in (2, 5)]}
    _step(ops, 3, static)
    out["later"] = [ops.nodeUnbalance(n, 1) for n in (2, 5)]
    ops.restore(1)
    return {**out, "restored": [ops.nodeUnbalance(n, 1) for n in (2, 5)]}


@pytest.mark.parametrize("static", [0, 1], ids=["transient", "static"])
def test_the_load_of_a_node_before_the_next_step(static, tmp_path):
    """The next step and `reactions` give the nodes their loads anew; until then `nodeUnbalance` reads what the restore left."""
    r, _ = _child("load", tmp_path, static=static)
    assert min(r["later"]) > 0.1, "the nodes have no load: the deck shows nothing"
    assert r["at the save"] == r["restored"] == [0.0, 0.0], r


def deck_trial(ops, tmp, how):
    """A strip of shells that add up the increments of their nodes. The run left behind ends in a trial that was not
    committed: the increments of it are not in a database."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    for i in range(4):
        for j in range(2):
            ops.node(10 * i + j, float(i), float(j), 0.0)
            ops.fix(10 * i + j, *([int(i == 0)] * 6))
    ops.section("ElasticMembranePlateSection", 1, 2.0e5, 0.3, 0.05, 0.0)
    for i in range(3):
        ops.element("ShellNLDKGQ", i + 1, 10 * i, 10 * i + 10, 10 * i + 11, 10 * i + 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n in (30, 31):
        ops.load(n, 0.0, 0.0, 0.05, 0.0, 0.0, 0.0)
    _analysis(ops, static=True, test=("NormDispIncr", 1.0e-10, 50))
    _step(ops, 5, static=True)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    if how == "restored":
        ops.setNodeDisp(30, 3, 0.02)
        ops.setNodeDisp(31, 3, 0.02)
        ops.restore(1)
    _step(ops, 2, static=True)
    return [*ops.nodeDisp(30), *ops.eleForce(1)]


def test_a_trial_that_was_not_committed(tmp_path):
    want, _ = _child("trial", tmp_path, how="straight")
    got, _ = _child("trial", tmp_path, how="restored")
    assert abs(want[2]) > 0.05 and H.off(got, want) <= 1.0e-9, (got, want)


def deck_committed_stiffness(ops, tmp, how):
    """`rayleigh` with betaKcomm: the element has the stiffness of its last committed step for it."""
    def analysis():
        _analysis(ops, test=("NormDispIncr", 1.0e-12, 40), handler=("Plain",))

    def go():
        out = []
        for n in (1, 19):
            _step(ops, n)
            out += [ops.nodeDisp(2, 1), ops.nodeVel(2, 1)]
        return out

    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 1.0, 0.0)
    ops.fix(1, 1, 1)
    ops.fix(2, 0, 1)
    ops.mass(2, 1.0, 1.0)
    ops.uniaxialMaterial("Steel01", 1, 1.0, 1.0e3, 0.02)
    ops.element("Truss", 1, 1, 2, 1.0, 1, "-doRayleigh", 1)
    ops.timeSeries("Trig", 1, 0.0, 10.0, 0.4)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 2.0, 0.0)
    ops.rayleigh(0.0, 0.0, 0.0, 0.01)
    analysis()
    _step(ops, 4)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    straight = go()
    ops.restore(1)
    if how == "built again":
        analysis()
    return [straight, go()]


# Open, see the quirk of WP-1505: a database does not hold the committed stiffness of an element. Refreshing it at the
# end of a restore in place repairs this truss and breaks the elements whose commitState() never refreshes it (MVLEM and
# some 40 more): their answer is right today.
@pytest.mark.xfail(strict=True, raises=AssertionError,
                   reason="betaKcomm: the committed stiffness is not in a database, and a restore in place keeps the one of the run "
                          "that was left behind")
@pytest.mark.parametrize("how", ["kept", "built again"])
def test_damping_with_the_committed_stiffness(how, tmp_path):
    (straight, got), _ = _child("committed_stiffness", tmp_path, how=how)
    assert got == pytest.approx(straight, rel=1.0e-9)


# --------------------------------------------------------------------------- #
#  Objects that a restore deletes, and a restore that fails                   #
# --------------------------------------------------------------------------- #

HANDLERS = {"Transformation": ("Transformation",), "Penalty": ("Penalty", 1.0e8, 1.0e8), "Lagrange": ("Lagrange",)}


def deck_pattern_made_anew(ops, tmp, static):
    """The Domain restores in place, the pattern makes its `sp` anew: the kept analysis held the old ones."""
    def analysis():
        _analysis(ops, static, handler=handler, test=("NormUnbalance", 1.0e-6, 20), system="UmfPack")

    out = {}
    for case in (h + ", " + how for h in HANDLERS for how in ("kept", "built again")):
        handler, how = HANDLERS[case.split(", ")[0]], case.split(", ")[1]
        ops.wipe()
        ops.model("basic", "-ndm", 1, "-ndf", 1)
        for n in (1, 2, 3):
            ops.node(n, float(n))
            ops.mass(n, 1.0)
        ops.fix(1, 1)
        ops.uniaxialMaterial("Elastic", 1, 1.0e3)
        ops.element("Truss", 1, 1, 2, 1.0, 1)
        ops.element("Truss", 2, 2, 3, 1.0, 1)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 1.0)
        analysis()
        _step(ops, 1, static)
        ops.database("File", str(tmp / re.sub(r"\W", "_", case)))
        ops.save(1)
        ops.sp(3, 1, 0.5, "-pattern", 1)
        _step(ops, 1, static)
        ops.save(2)
        _step(ops, 1, static)
        right = [ops.nodeDisp(n, 1) for n in (2, 3)]
        ops.restore(1)
        ops.sp(2, 1, 0.1, "-pattern", 1)
        _step(ops, 1, static)
        ops.save(3)
        ops.restore(2)
        H.mark(case)
        if how == "built again":
            analysis()
        _step(ops, 1, static)
        out[case] = [[ops.nodeDisp(n, 1) for n in (2, 3)], right]
    return out


@pytest.mark.parametrize("static", [0, 1], ids=["transient", "static"])
def test_a_pattern_that_is_made_anew(static, tmp_path):
    r, _ = _child("pattern_made_anew", tmp_path, static=static)
    for case in r:
        got, right = r[case]
        assert got == pytest.approx(right, rel=1.0e-6), case


PART = ("ERROR restore", "part of the save")


def deck_a_restore_that_fails(ops, tmp, static):
    """One file of the save is gone. Whatever is in memory then, `analyze` and `printA` do not end the process."""
    (tmp / "good").mkdir()
    _chain(ops, static)
    _analysis(ops, static)
    _step(ops, 3, static)
    ops.database("File", str(tmp / "good" / "a"))
    ops.save(1)
    ops.wipe()
    out = {}
    names = sorted(f for f in os.listdir(tmp / "good") if re.search(r"\.(IDs|VECs|MATs)\.\d+\.1$", f))
    for k, name in enumerate(names):
        case = tmp / ("case%d" % k)
        case.mkdir()
        _chain(ops, static)
        _analysis(ops, static)
        _step(ops, 3, static)
        ops.database("File", str(case / "a"))
        ops.save(1)
        _step(ops, 2, static)
        ops.database("File", str(case / "b"))              # lets the files go
        (case / name).unlink()
        ops.database("File", str(case / "a"))
        H.mark(name)
        restored = H.ok(ops.restore, 1)
        H.mark(name + ", on")
        nodes = len(ops.getNodeTags())
        H.ok(ops.analyze, *([1] if static else [1, 0.01]))
        H.ok(ops.printA, "-ret")
        out[name] = [restored, nodes]
    H.mark("end")
    H.fresh(ops, tmp / "good" / "a")
    ops.restore(1)
    _analysis(ops, static)
    _step(ops, 1, static)
    return out


@pytest.mark.parametrize("static", [0, 1], ids=["transient", "static"])
def test_a_restore_that_fails_half_way(static, tmp_path):
    r, text = _child("a_restore_that_fails", tmp_path, static=static)
    assert len(r) >= 8
    said = 0
    for name in r:
        assert not r[name][0], "accepted without " + name
        told = bool(H.lines(H.between(text, name), *PART))
        assert told or r[name][1] == 5, "%s: a part of the model is left and nothing says so" % name
        said += told
    assert said >= 5, "the message came only %d times of %d" % (said, len(r))


def deck_an_unfinished_number(ops, tmp):
    """A restore that made the model anew, then one that is refused before it touches anything."""
    _chain(ops)
    _analysis(ops)
    _step(ops, 3)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    ops.save(2)
    (tmp / "a.save.2").write_bytes(b"unfinished\n")
    _step(ops, 2)
    _back(ops, "changed", None)
    _step(ops, 3)
    H.mark("refused")
    refused = not H.ok(ops.restore, 2)
    H.mark("on")
    _step(ops, 3)
    out = {"refused": refused, "got": _state(ops)}
    _chain(ops)
    _analysis(ops)
    _step(ops, 9)
    return {**out, "right": _state(ops)}


def test_a_number_that_is_refused_changes_nothing(tmp_path):
    r, text = _child("an_unfinished_number", tmp_path)
    assert r["refused"], "an unfinished save was accepted"
    assert not H.lines(H.between(text, "refused"), *PART), "the model is whole: the refusal came before it was touched"
    assert H.off(r["got"], r["right"]) <= 1.0e-10


def deck_parameters_and_recorders(ops, tmp, form):
    """They are not in a database: a restore in place keeps them, one that makes the model anew says that they go."""
    _chain(ops)
    _analysis(ops)
    ops.parameter(7, "element", 1, "E")
    ops.recorder("Node", "-file", str(tmp / "u.txt"), "-time", "-node", 4, "-dof", 1, "disp")
    _step(ops, 2)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    for _ in range(3):
        _step(ops, 2)
        H.mark("restore %d" % _)
        _back(ops, form, tmp / "a")
        if form != "in place":
            return [ops.getParamTags()]
    H.mark("end")
    _step(ops, 1)
    tags = ops.getParamTags()
    ops.wipe()
    return [tags, [float(s.split()[0]) for s in (tmp / "u.txt").read_text().splitlines()]]


def test_parameters_and_recorders_stay(tmp_path):
    r, text = _child("parameters_and_recorders", tmp_path, form="in place")
    assert r[0] == [7]
    assert [round(100 * t) for t in r[1]] == [1, 2] + [3, 4] * 3 + [3]
    assert not H.lines(text, "WARNING Domain::recvSelf")


def deck_parameters_over_saves(ops, tmp, rounds):
    """Two Parameters of elements live through `rounds` of a save and a restore in place, and then do their work."""
    out = {}
    for way in ("straight", "restored"):
        _chain(ops, linear=True)
        _analysis(ops)
        ops.parameter(3, "element", 1, "E")
        ops.parameter(4, "element", 2, "E")
        ops.addToParameter(4, "element", 3, "E")
        ops.updateParameter(3, 1.1e4)
        _step(ops, 2)
        ops.database("File", str(tmp / way))
        for k in range(rounds if way == "restored" else 0):
            H.mark("save %d" % k)
            ops.save(1)
            _step(ops, 2)
            H.mark("restore %d" % k)
            ops.restore(1)
        H.mark(way + ", on")
        out[way] = [ops.getParamTags(), [ops.getParamValue(t) for t in ops.getParamTags()]]
        ops.updateParameter(4, 3.0e4)
        _step(ops, 3)
        out[way].append(_state(ops))
    H.mark("end")
    return out


@pytest.mark.parametrize("rounds", [1, 2, 3])
def test_parameters_over_saves_and_restores(rounds, tmp_path):
    """#1252. The restore gave every Parameter the tag of the last one, and the next save ended the process."""
    r, text = _child("parameters_over_saves", tmp_path, rounds=rounds)
    tags, values, state = r["restored"]
    assert (tags, values) == ([3, 4], r["straight"][1]), "%s with the values %s, and not [3, 4]" % (tags, values)
    assert H.off(state, r["straight"][2]) <= 1.0e-10, "the Parameters do not reach their elements any more"
    assert not H.lines(text, "Parameter::", "not yet implemented"), "a Parameter was asked to go into the database"


#: what the Parameters of the save are; each kind was refused by `restore` for another reason
IN_A_SAVE = {
    "of elements": [("element", 1, "E"), ("element", 2, "E")],
    "of a pattern": [("loadPattern", 1, "loadAtNode", 5, 1), ("loadPattern", 1, "loadAtNode", 2, 1)],
    "of a node": [("node", 4, "disp", 1)],
}


def deck_parameters_in_a_save(ops, tmp, kind):
    """The save is made with Parameters alive, and opened in a new process: it has none, and they are given again."""
    out = {}
    for way in ("straight", "restored"):
        def parameters():
            for k, what in enumerate(IN_A_SAVE[kind]):
                ops.parameter(3 + k, *what)
        _chain(ops, linear=True)
        _analysis(ops)
        parameters()
        _step(ops, 3)
        ops.database("File", str(tmp / way))
        ops.save(1)
        if way == "restored":
            H.fresh(ops, tmp / way)
            H.mark("restore")
            if not H.ok(ops.restore, 1):
                return {"restored": "refused"}
            H.mark("restored")
            out["tags"] = ops.getParamTags()
            out["update without a Parameter"] = H.ok(ops.updateParameter, 3, 1.0)
            _analysis(ops)
            parameters()
        if kind != "of a node":
            ops.updateParameter(3, 2.0e4 if kind == "of elements" else 100.0)
        _step(ops, 3)
        out[way] = _state(ops)
    return out


@pytest.mark.parametrize("kind", list(IN_A_SAVE))
def test_a_save_that_was_made_with_parameters(kind, tmp_path):
    """#1252. Parameters are not in a database: the save was accepted and could not be opened by any other process."""
    r, text = _child("parameters_in_a_save", tmp_path, kind=kind)
    assert r["restored"] != "refused", "the save cannot be opened:\n" + text[text.index("@@ restore"):][:600]
    assert r["tags"] == [], "%s: nothing of the save can fill these" % r["tags"]
    assert not r["update without a Parameter"], "a Parameter that is not there was updated without an error"
    assert H.off(r["restored"], r["straight"]) <= 1.0e-10


def deck_value_of_a_parameter(ops, tmp):
    """The same questions in Python: a tag that is not there, large numbers, a name that the element does not know."""
    _chain(ops, linear=True)
    ops.parameter(7, "element", 1, "E")
    out = {}
    for value in (1.0e25, -1.0e300, 3.0e4):
        ops.updateParameter(7, value)
        out[str(value)] = ops.getParamValue(7) == value
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    H.fresh(ops, tmp / "a")
    ops.restore(1)
    H.mark("restored")
    out["restored"] = H.ok(ops.getParamValue, 7)
    H.mark("on")
    unknown = []
    for _ in range(3):
        ops.wipe()
        for k in range(200):                               # they leave their numbers in the memory
            ops.uniaxialMaterial("Steel02", 100 + k, *([1.0e25] * 6))
        _chain(ops, linear=True)
        for k in range(200):
            ops.parameter(k, "element", 1, "nonsense")
        unknown += [ops.getParamValue(k) for k in range(200)]
    return {**out, "unknown name": [v for v in unknown if v != 0.0]}


def test_the_value_of_a_parameter(tmp_path):
    r, text = _child("value_of_a_parameter", tmp_path)
    unknown = r.pop("unknown name")
    assert not unknown, "%d of 600 have a value that nobody gave, the largest %g" % (len(unknown), max(map(abs, unknown)))
    assert r == {"1e+25": True, "-1e+300": True, "30000.0": True, "restored": False}
    assert [s for s in H.lines(H.between(text, "restored"), "WARNING") if re.search(r"\b7\b", s)], H.between(text, "restored")


@pytest.mark.parametrize("form", FORMS[1:])
def test_parameters_and_recorders_go_with_a_message(form, tmp_path):
    _, text = _child("parameters_and_recorders", tmp_path, form=form)
    assert len(H.lines(text, "WARNING Domain::recvSelf", "Parameter(s) (tags 7)", "1 recorder(s)")) == 1


# --------------------------------------------------------------------------- #
#  The direction along a path                                                 #
# --------------------------------------------------------------------------- #

PATH_FOLLOWING = {"ArcLength": ("ArcLength", 0.03, 0.0), "ArcLength1": ("ArcLength1", 0.03, 0.0),
                  "MinUnbalDispNorm": ("MinUnbalDispNorm", 0.1), "LadrunoArcLength": ("LadrunoArcLength", 0.03, 0.0)}


def deck_path_following(ops, tmp):
    """A shallow truss that snaps through. The database has no direction, and no rule for it is right on both sides."""
    for name, integrator in {**PATH_FOLLOWING, "LoadControl": ("LoadControl", 0.1)}.items():
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 1.0, 0.2)
        ops.fix(1, 1, 1)
        ops.fix(2, 1, 0)
        ops.uniaxialMaterial("Elastic", 1, 1.0e4)
        ops.element("corotTruss", 1, 1, 2, 1.0, 1)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 0.0, -10.0)
        _analysis(ops, True, integrator=integrator, test=("NormUnbalance", 1.0e-8, 50), handler=("Plain",))
        _step(ops, 2, True)
        ops.database("File", str(tmp / name))
        ops.save(1)
        H.mark(name + ", at once")
        ops.restore(1)
        H.mark(name + ", on")
        _step(ops, 1, True)
        H.mark(name + ", after a step")
        ops.restore(1)
        H.mark(name + ", end")


def test_a_path_following_integrator_says_that_its_direction_is_not_the_one_of_the_save(tmp_path):
    _, text = _child("path_following", tmp_path)
    said = {n: [len(H.lines(H.between(text, "%s, %s" % (n, m)), "WARNING restore", "direction"))
                for m in ("at once", "after a step")] for n in (*PATH_FOLLOWING, "LoadControl")}
    assert said == {**{n: [0, 1] for n in PATH_FOLLOWING}, "LoadControl": [0, 0]}


# --------------------------------------------------------------------------- #
#  Contact                                                                    #
# --------------------------------------------------------------------------- #

def deck_contact(ops, tmp, way):
    """A mass on a spring that falls on a plane without friction; the save lies in the contact."""
    def analysis():
        _analysis(ops, handler=("LadrunoContact",), test=("NormDispIncr", 1.0e-12, 60))

    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.node(1, 0.0, 1.002)
    ops.node(2, 0.0, 0.002)
    ops.fix(1, 1, 1)
    ops.fix(2, 1, 0)
    ops.mass(2, 1.0, 1.0)
    ops.uniaxialMaterial("Elastic", 1, 100.0)
    ops.element("Truss", 1, 1, 2, 1.0, 1)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, -10.0)
    ops.contactSurface(1, "-slave", 2)
    ops.contactPlane(1, 1, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0e4)
    analysis()
    _step(ops, 22, dt=0.001)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    out = {"u at the save": ops.nodeDisp(2, 2)}
    if way != "straight":
        _step(ops, 9, dt=0.001)
        _back(ops, way, tmp / "a")
    path = []
    for _ in range(20):
        _step(ops, 1, dt=0.001)
        path.append(ops.nodeDisp(2, 2))
    return {**out, "path": path}


@pytest.mark.parametrize("way", ["in place", "reopened"])
def test_a_kept_analysis_with_contact(way, tmp_path):
    straight, _ = _child("contact", tmp_path, way="straight")
    r, _ = _child("contact", tmp_path, way=way)
    assert straight["u at the save"] < -0.002, "no contact at the save: the deck shows nothing"
    assert H.off(r["path"], straight["path"]) <= 1.0e-9


# --------------------------------------------------------------------------- #
#  Classic Tcl                                                                #
# --------------------------------------------------------------------------- #

TCL_CHAIN = """
proc an {} { constraints Transformation; numberer RCM; system FullGeneral; test NormUnbalance 1e-9 50; algorithm Newton
  integrator Newmark 0.5 0.25; analysis Transient }
model basic -ndm 2 -ndf 2
foreach n {1 2 3 4} { node $n [expr $n-1.0] 0.0; mass $n 1.0 1.0; if {$n==1} {fix $n 1 1} else {fix $n 0 1} }
uniaxialMaterial Elastic 1 1.0e4
foreach e {1 2 3} { element truss $e $e [expr $e+1] 1.0 1 }
timeSeries Linear 1; pattern Plain 1 1 { load 4 300.0 0.0; load 2 60.0 0.0 }
an; eigen -fullGenLapack 2; analyze 3 0.01
database File a; save 1
analyze 5 0.01; puts "STRAIGHT [nodeDisp 2 1] [nodeDisp 4 1]"
"""
TCL_WAY = {"in place": "", "reopened": "database File $db", "changed": "node 99 99. 0."}
TCL_COMMAND = {"nothing": "", "integrator": "integrator Newmark 0.5 0.25", "algorithm": "algorithm KrylovNewton",
               "eigen": "eigen -fullGenLapack 2", "printA": "set refused [catch {printA -file A.txt}]",
               "printB": "set refused [catch {printB -file B.txt}]"}


@H.needs_tcl
@pytest.mark.parametrize("form", FORMS)
def test_tcl_every_form(form, tmp_path):
    out = H.tcl("".join("""
wipe
%s
%s
restore 1; set refused 0; puts "RESTORED %s"
%s
puts "REFUSED_%s $refused"
if {[analyze 5 0.01] != 0} { puts FAILED }
puts "AGAIN_%s [nodeDisp 2 1] [nodeDisp 4 1]"
""" % (TCL_CHAIN.replace("File a", "File [set db %s]" % c).replace("STRAIGHT", "STRAIGHT_" + c), TCL_WAY[form], c,
       TCL_COMMAND[c], c, c) for c in TCL_COMMAND) + "puts DECK-END\n", tmp_path)
    assert "FAILED" not in out
    for c in TCL_COMMAND:
        assert H.off(H.tcl_values(out, "AGAIN_" + c), H.tcl_values(out, "STRAIGHT_" + c)) <= 1.0e-10, c
        assert H.tcl_values(out, "REFUSED_" + c) == [float(form != "in place" and c.startswith("print"))], c


@H.needs_tcl
def test_tcl_a_state_that_was_given_by_hand(tmp_path):
    out = H.tcl("".join("""
wipe
%s
save 2; %s 3 1 %g -commit; integrator Newmark 0.5 0.25; restore 2
puts "RC [analyze 5 0.01]"; puts "HAND_%s [nodeDisp 2 1] [nodeDisp 4 1]"
restore 2
puts "RC [analyze 5 0.01]"; puts "RIGHT_%s [nodeDisp 2 1] [nodeDisp 4 1]"
""" % (TCL_CHAIN.replace("File a", "File " + c), c, value, c, c) for c, value in BY_HAND.items()) + "puts DECK-END\n", tmp_path)
    assert out.count("RC 0") == 2 * len(BY_HAND)
    for c in BY_HAND:
        assert H.off(H.tcl_values(out, "HAND_" + c), H.tcl_values(out, "RIGHT_" + c)) <= 1.0e-10, c


TCL_PARAMETER = """
model basic -ndm 2 -ndf 2
node 1 0. 0.; node 2 1. 0.; fix 1 1 1; fix 2 0 1
uniaxialMaterial Elastic 1 1.e4
element corotTruss 1 1 2 1. 1
proc said {name command} { puts "@@ $name"; flush stdout; set rc [catch $command m]; puts "$name $rc [string trim $m] END"; flush stdout }
"""


@H.needs_tcl
def test_tcl_the_value_of_a_parameter_that_is_not_there(tmp_path):
    """No Parameter comes out of a database (#1252), and `getParamValue` asked for the value of one that is not there: that was a
    number without a meaning, or the end of the process (#1630)."""
    out = H.tcl(TCL_PARAMETER + """
parameter 7 element 1 E; updateParameter 7 2.e4
said BEFORE {getParamValue 7}
database File a; save 1
wipe; model basic -ndm 2 -ndf 2; database File a; restore 1
said RESTORED {getParamValue 7}
said NEVER {getParamValue 4711}
parameter 7 element 1 E; updateParameter 7 3.e4
said AGAIN {getParamValue 7}
puts "@@ end"; puts DECK-END
""", tmp_path)
    answer = dict(re.findall(r"^(BEFORE|RESTORED|NEVER|AGAIN) (\d .*?) ?END", out, flags=re.M))
    assert [float(x) for x in answer["BEFORE"].split()] == [0.0, 2.0e4] and [float(x) for x in answer["AGAIN"].split()] == [0.0, 3.0e4]
    for name, tag in (("RESTORED", "7"), ("NEVER", "4711")):
        assert answer[name].split()[0] == "1", "%s: `getParamValue %s` answers %s" % (name, tag, answer[name])
        assert [s for s in H.lines(H.between(out, name), "WARNING") if re.search(r"\b%s\b" % tag, s)], \
            "the message does not name the tag:\n" + H.between(out, name)


@H.needs_tcl
@pytest.mark.parametrize("value", ["1.e25", "-1.e300", "-1.7976931348623157e308", "1.e-300", "2.e4"])
def test_tcl_the_value_of_a_parameter_with_many_digits(value, tmp_path):
    """The text of the number was written into 40 characters (#1630)."""
    out = H.tcl(TCL_PARAMETER + "parameter 7 element 1 E; updateParameter 7 %s\nsaid VALUE {getParamValue 7}\nputs DECK-END\n" % value,
                tmp_path)
    got, = re.findall(r"^VALUE 0 (\S+) END", out, flags=re.M)
    assert float(got) == pytest.approx(float(value), rel=1.0e-15, abs=1.0e-20)


@H.needs_tcl
def test_tcl_a_parameter_that_its_element_does_not_know(tmp_path):
    """Its value was what the memory held; a large one ended the process (#1630)."""
    out = H.tcl("""
set l {}
foreach round {1 2 3} {
  wipe; model basic -ndm 2 -ndf 2; for {set k 1} {$k <= 200} {incr k} { uniaxialMaterial Steel02 $k 1e25 1e25 1e25 1e25 1e25 1e25 }
  wipe""" + TCL_PARAMETER + """
  for {set k 1} {$k <= 200} {incr k} { parameter $k element 1 nonsense }
  puts "@@ values $round"; flush stdout
  for {set k 1} {$k <= 200} {incr k} { lappend l [string trim [getParamValue $k]] }
}
puts "VALUES $l END"
puts DECK-END
""", tmp_path)
    got, = re.findall(r"^VALUES (.*) END", out, flags=re.M)
    wrong = [x for x in got.split() if float(x) != 0.0]
    assert len(got.split()) == 600 and not wrong, "%d of 600 have a value that nobody gave, like %s" % (len(wrong), wrong[:3])


@H.needs_tcl
def test_tcl_a_restore_that_fails_half_way(tmp_path):
    out = H.tcl(TCL_CHAIN + """
database File b; file delete a.VECs.2.1; database File a
puts "FAILS [catch {restore 1}]"
catch {analyze 1 0.01}; catch {printA -file A.txt}; catch {integrator Newmark 0.5 0.25}; catch {analyze 1 0.01}
puts "SAVED [expr 1 - [catch {save 2}]]"
puts DECK-END
""", tmp_path)
    assert H.tcl_values(out, "FAILS") == [1.0]
    assert H.lines(out, *PART)
    assert H.tcl_values(out, "SAVED") == [0.0]


@H.needs_tcl
def test_tcl_an_earthquake_twice_from_one_gravity_stage(tmp_path):
    out = H.tcl("""
model basic -ndm 2 -ndf 3
node 1 0. 0.; node 2 1. 0.; fix 1 1 1 1; mass 2 1. 1. .01
geomTransf Linear 1; element elasticBeamColumn 1 1 2 1. 1.e3 .3 1
timeSeries Linear 1; pattern Plain 1 1 { load 2 0. -1. 0. }
constraints Plain; numberer RCM; system BandGeneral; test NormDispIncr 1e-12 40; algorithm Newton
integrator LoadControl .1; analysis Static; analyze 10; loadConst -time 0.
timeSeries Trig 2 0. 10. .4; pattern Plain 2 2 { load 2 0. 5. 0. }
database File a; save 1
proc tr {} { wipeAnalysis; constraints Plain; numberer RCM; system BandGeneral; test NormDispIncr 1e-12 40
  algorithm Newton; integrator Newmark .5 .25; analysis Transient }
tr; analyze 30 .01; puts "FIRST [nodeDisp 2 2]"
restore 1; puts "REST [nodeVel 2 2] [nodeAccel 2 2]"; analyze 30 .01; puts "KEPT [nodeDisp 2 2]"
restore 1; tr; analyze 30 .01; puts "BUILT [nodeDisp 2 2]"
puts DECK-END
""", tmp_path)
    assert H.tcl_values(out, "REST") == [0.0, 0.0]
    first, = H.tcl_values(out, "FIRST")
    for name in ("KEPT", "BUILT"):
        assert H.tcl_values(out, name) == [pytest.approx(first, rel=1.0e-9)], name
