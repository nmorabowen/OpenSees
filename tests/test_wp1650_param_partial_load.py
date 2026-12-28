"""updateParameter on the position of a beam load: it stays on the member, or it is an error (#1650).

aOverL and bOverL of a partial load, and x of a 2-D point load, are parameters. Any value was
stored, and the elements drop a load that is off the member, so the load was gone while
updateParameter() and analyze() succeeded. Now round-off counts as the member's end, a value
really outside is refused and the old one stays, and a pair that is reversed when the load is
applied fails the step.

Oracle: a cantilever is statically determinate, so the clamp reactions are the resultant and the
moment of the load on [a L, b L], whatever the element.
"""
import math
import os
import subprocess
import threading

import pytest

import test_eleload_refuse_dropped_partial as E
import test_wp1619_partial_load_position as S
from _testbed import ops
from _testbed.subprocess_run import pinned_child

pytestmark = [pytest.mark.zone_a]

L, UP, DOWN, W = S.L, S.UP, S.DOWN, S.TRAPEZOID
A, B = 1, 2                                   # parameter tags
BOTH = ["ElasticBeam2d", "ElasticBeam3d", "ForceBeamColumn2d", "ForceBeamColumn3d"]
REFUSED, NOT_APPLIED = "is not on the member (0 to 1)", "cannot be applied"


def _model(family, a, b, w=W):
    ndm = S._cantilever(family)
    S._load(ndm, w, a, b)
    ops.parameter(A, "loadPattern", 1, "elementLoad", 1, "aOverL")
    ops.parameter(B, "loadPattern", 1, "elementLoad", 1, "bOverL")
    return ndm


def _exact(ndm, a, b, w=W):
    return pytest.approx(S._statics(ndm, w, a, b), rel=1e-9, abs=1e-8)


def _static(integrator=("LoadControl", 1.0), algorithm="Newton"):
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1.0e-9, 20, 0)
    ops.algorithm(algorithm)
    ops.integrator(*integrator)
    ops.analysis("Static", "-noWarnings")


def _lines(capfd, text):
    return [s for s in capfd.readouterr().err.splitlines() if text in s]


# --------------------------------------------------------------------------
# on the member, and off it by round-off
# --------------------------------------------------------------------------
UPDATES = {
    "b-0.8": (B, 0.8, (0.5, 0.8)), "a-0.7": (A, 0.7, (0.7, 1.0)), "b-1": (B, 1.0, (0.5, 1.0)),
    "b-one-ulp": (B, UP, (0.5, 1.0)), "b-9e-10": (B, 1.0 + 9.0e-10, (0.5, 1.0)),
    "a-1e-17": (A, -1.0e-17, (0.0, 1.0)), "a-9e-10": (A, -9.0e-10, (0.0, 1.0)),
}


@pytest.mark.parametrize("case", UPDATES)
@pytest.mark.parametrize("family", S.FAMILIES)
def test_the_load_follows_the_parameter(family, case):
    tag, value, (a, b) = UPDATES[case]
    ndm = _model(family, 0.5, 1.0)
    ops.updateParameter(tag, value)
    assert ops.getParamValue(tag) == value                # what the user gave, not the snapped value
    assert S._clamp() == _exact(ndm, a, b)


@pytest.mark.parametrize("ndm", [2, 3])
def test_only_an_end_off_the_member_is_snapped(ndm):
    """An end on the member reaches the element to the last bit, also one ulp from its end."""
    first = 4 if ndm == 2 else 3                          # aOverL in getEleLoadData
    _model(f"ElasticBeam{ndm}d", 0.5, 1.0)
    for tag, value, seen in ((B, DOWN, DOWN), (A, 1.0e-300, 1.0e-300), (B, UP, 1.0), (A, -1.0e-17, 0.0)):
        ops.updateParameter(tag, value)
        assert ops.getEleLoadData(1)[first + tag - 1] == seen


# --------------------------------------------------------------------------
# really outside: refused, the old value stays
# --------------------------------------------------------------------------
OUTSIDE = [(B, 1.1), (B, 1.0 + 1.1e-9), (B, -0.1), (A, 1.2), (A, -1.1e-9), (A, math.nan),
           (B, math.nan), (B, math.inf), (A, -math.inf)]


@pytest.mark.parametrize("tag, value", OUTSIDE)
@pytest.mark.parametrize("family", BOTH)
def test_outside_is_refused(family, tag, value, capfd):
    ndm = _model(family, 0.5, 1.0)
    with pytest.raises(ops.OpenSeesError):
        ops.updateParameter(tag, value)
    lines = _lines(capfd, REFUSED)
    assert len(lines) == 1, lines
    assert "element 1 in load pattern 1" in lines[0]
    assert f"{'aOverL' if tag == A else 'bOverL'} = {value:.12g}" in lines[0]
    assert ops.getParamValue(tag) == (0.5 if tag == A else 1.0)
    assert S._clamp() == _exact(ndm, 0.5, 1.0)


@pytest.mark.parametrize("family", BOTH)
def test_a_refused_value_leaves_the_last_one(family):
    ndm = _model(family, 0.2, 0.4)
    ops.updateParameter(B, 0.7)
    with pytest.raises(ops.OpenSeesError):
        ops.updateParameter(B, 1.5)
    assert ops.getParamValue(B) == 0.7
    assert S._clamp() == _exact(ndm, 0.2, 0.7)


# --------------------------------------------------------------------------
# the pair is judged when the load is applied
# --------------------------------------------------------------------------
@pytest.mark.parametrize("start, end, order", [((0.2, 0.4), (0.6, 0.8), (A, B)), ((0.6, 0.8), (0.2, 0.4), (B, A)),
                                               ((0.2, 0.4), (0.6, 0.8), (B, A))])
@pytest.mark.parametrize("family", S.ISSUE)
def test_an_update_may_pass_through_a_reversed_pair(family, start, end, order, capfd):
    ndm = _model(family, *start)
    for tag in order:
        ops.updateParameter(tag, end[tag - 1])
    assert S._clamp() == _exact(ndm, *end)
    assert _lines(capfd, "ERROR") == []


@pytest.mark.parametrize("family", S.FAMILIES)
def test_a_reversed_pair_fails_the_step(family, capfd):
    """One message for each analyze, nothing committed, and the next update repairs it."""
    ndm = _model(family, 0.2, 0.4)
    assert S._clamp() == _exact(ndm, 0.2, 0.4)
    before = ops.getTime(), ops.nodeDisp(2)
    ops.updateParameter(A, 0.6)
    capfd.readouterr()
    for _ in range(2):
        assert ops.analyze(3) != 0
        lines = _lines(capfd, NOT_APPLIED)
        assert len(lines) == 1, lines                     # the revert applies the load again
        assert "load pattern 1" in lines[0] and "element 1 " in lines[0]
        assert "aOverL = 0.6, bOverL = 0.4" in lines[0]
        assert (ops.getTime(), ops.nodeDisp(2)) == before
    ops.updateParameter(B, 0.8)
    assert ops.analyze(1) == 0
    ops.reactions()
    assert ops.nodeReaction(1) == _exact(ndm, 0.6, 0.8)


@pytest.mark.parametrize("algorithm", ["Linear", "Newton"])
@pytest.mark.parametrize("integrator", [("LoadControl", 1.0), ("ArcLength", 1.0, 1.0), ("ArcLength1", 1.0, 1.0),
                                        ("HSConstraint", 1.0), ("DisplacementControl", 2, 3, -1.0e-3)],
                         ids=lambda a: a[0])
def test_static_drivers(integrator, algorithm, capfd):
    """ArcLength1 and HSConstraint ignore update()'s code: there the commit is refused."""
    _model("ElasticBeam3d", 0.2, 0.4)
    ops.load(2, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0)            # the reference load is not empty
    ops.updateParameter(A, 0.6)
    _static(integrator, algorithm)
    assert ops.analyze(1) != 0
    assert _lines(capfd, NOT_APPLIED)
    assert ops.nodeDisp(2) == [0.0] * 6


@pytest.mark.parametrize("bad", [True, False], ids=["bad", "control"])
@pytest.mark.parametrize("integrator", [("Newmark", 0.5, 0.25), ("HHT", 0.9), ("CentralDifference",),
                                        ("ExplicitBathe", 0.54), ("CentralDifferenceNoDamping",),
                                        ("CentralDifferenceAlternative",)], ids=lambda a: a[0])
def test_transient_drivers(integrator, bad, capfd):
    """The last two integrators ignore update()'s code: there the commit is refused."""
    _model("ElasticBeam3d", 0.2, 0.4)
    ops.mass(2, *[1.0e3] * 6)
    if bad:
        ops.updateParameter(A, 0.6)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1.0e-6, 20, 0)
    ops.algorithm("Linear")
    ops.integrator(*integrator)
    ops.analysis("Transient", "-noWarnings")
    assert (ops.analyze(2, 1.0e-6) != 0) is bad
    assert bool(_lines(capfd, NOT_APPLIED)) is bad


VARIABLE = """
import sys
from _testbed import ops
integrator, jd, bad = sys.argv[1], int(sys.argv[2]), sys.argv[3] == "bad"
ops.model("basic", "-ndm", 2, "-ndf", 3)
ops.node(1, 0.0, 0.0)
ops.node(2, 3.0, 0.0)
ops.fix(1, 1, 1, 1)
ops.mass(2, 1.0, 1.0, 1.0)
ops.geomTransf("Linear", 1)
ops.element("elasticBeamColumn", 1, 1, 2, 0.09, 2.5e7, 6.75e-4, 1)
ops.timeSeries("Constant", 1)
ops.pattern("Plain", 1, 1)
ops.eleLoad("-ele", 1, "-type", "-beamUniform", -10.0, 0.0, 0.2, 0.4)
ops.parameter(1, "loadPattern", 1, "elementLoad", 1, "aOverL")
ops.constraints("Plain")
ops.numberer("Plain")
ops.system("FullGeneral")
ops.test("NormUnbalance", 1.0e-6, 30, 0)
ops.algorithm("Linear")
ops.integrator(integrator, *((0.5, 0.25) if integrator == "Newmark" else ()))
ops.analysis("VariableTransient", "-noWarnings")
step = (2, 1.0e-6, 1.0e-7, 1.0e-6, jd)
assert ops.analyze(*step) == 0
before = ops.getTime(), ops.nodeDisp(2)
if bad:
    ops.updateParameter(1, 0.6)
    assert ops.analyze(*step) != 0
    assert (ops.getTime(), ops.nodeDisp(2)) == before
    ops.updateParameter(1, 0.3)
assert ops.analyze(*step) == 0
assert ops.getTime() > before[0]
print("DONE", flush=True)
"""


@pytest.mark.parametrize("state", ["bad", "control"])
@pytest.mark.parametrize("jd", [1, 5, 30])
@pytest.mark.parametrize("integrator", ["Newmark", "CentralDifferenceNoDamping"])
def test_variable_time_step(integrator, jd, state):
    """A shorter step does not repair the load, so there is one try. This analysis used to retry without end.

    In a child whose output is read up to a limit, because the endless loop also printed without end.
    """
    argv, env = pinned_child(["-u", "-c", VARIABLE, integrator, str(jd), state],
                             dict(os.environ, LADRUNO_OPENSEES_QUIET="1"))
    proc = subprocess.Popen(argv, env=env, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT)
    timer = threading.Timer(120, proc.kill)
    timer.start()
    try:
        out = proc.stdout.read(50000).decode("utf-8", "replace")
    finally:
        timer.cancel()
        proc.kill()
        proc.stdout.close()
        proc.wait()
    assert "DONE" in out, out[-2000:]
    assert out.count(NOT_APPLIED) == (state == "bad"), out


def test_threaded_update(capfd):
    """Domain::update has a threaded loop with its own error code."""
    S._cantilever("ForceBeamColumn3d")
    for i in range(3, 12):
        ops.node(i, L, float(i), 0.0)
        ops.element("forceBeamColumn", i, 1, i, 1, 1)
    S._load(3, W, 0.2, 0.4)
    ops.parameter(A, "loadPattern", 1, "elementLoad", 1, "aOverL")
    threads = ops.ladrunoThreads()
    try:
        ops.ladrunoThreads(2)
        if _lines(capfd, "built WITHOUT LADRUNO_OPENMP"):
            pytest.skip("this build has no threaded element loop")
        _static()
        assert ops.analyze(1) == 0
        assert _lines(capfd, "element update loop THREADED on 2 threads")
        ops.updateParameter(A, 0.6)
        assert ops.analyze(1) != 0
        assert len(_lines(capfd, NOT_APPLIED)) == 1
        ops.updateParameter(A, 0.3)
        assert ops.analyze(1) == 0
    finally:
        ops.ladrunoThreads(threads)


def test_the_pair_goes_bad_during_the_analysis(capfd):
    """A load held constant is applied in every step too."""
    ndm = _model("ForceBeamColumn3d", 0.2, 0.4)
    assert S._clamp() == _exact(ndm, 0.2, 0.4)
    ops.loadConst("-time", 0.0)
    ops.updateParameter(B, 0.1)
    assert ops.analyze(1) != 0
    assert len(_lines(capfd, NOT_APPLIED)) == 1
    ops.remove("loadPattern", 1)
    assert ops.analyze(1) == 0
    ops.reactions()
    assert ops.nodeReaction(1) == pytest.approx([0.0] * 6, abs=1e-12)


def test_wipe_clears_the_failure(capfd):
    _model("ElasticBeam2d", 0.6, 0.8)
    ops.updateParameter(B, 0.4)
    _static()
    assert ops.analyze(1) != 0
    ndm = S._cantilever("ElasticBeam2d")
    S._load(ndm, W, 0.2, 0.4)
    assert S._clamp() == _exact(ndm, 0.2, 0.4)


# --------------------------------------------------------------------------
# nothing is lost: nothing fails
# --------------------------------------------------------------------------
@pytest.mark.parametrize("a, b", [(0.4, 0.4), (0.4 + 1.0e-16, 0.4), (0.4 + 9.0e-10, 0.4), (1.0, 1.0), (0.0, 0.0)])
@pytest.mark.parametrize("family", BOTH)
def test_no_length_carries_nothing(family, a, b, capfd):
    ndm = _model(family, 0.2, 0.9)
    ops.updateParameter(A, a)
    ops.updateParameter(B, b)
    assert S._clamp() == pytest.approx([0.0] * (3 * (ndm - 1)), abs=1e-12)
    assert _lines(capfd, "ERROR") == []


@pytest.mark.parametrize("family", BOTH)
def test_a_reversed_load_of_zero_intensity_runs(family, capfd):
    ndm = _model(family, 0.2, 0.4, ((0.0,) * 3,) * 2)
    ops.updateParameter(A, 0.6)
    assert S._clamp() == pytest.approx([0.0] * (3 * (ndm - 1)), abs=1e-12)
    assert _lines(capfd, "ERROR") == []


def test_a_zero_load_factor_loses_nothing(capfd):
    _model("ElasticBeam3d", 0.2, 0.4)
    ops.timeSeries("Path", 7, "-time", 0.0, 1.0, 2.0, "-values", 0.0, 0.0, 1.0)
    ops.remove("loadPattern", 1)
    ops.pattern("Plain", 3, 7)
    S._load(3, W, 0.2, 0.4)
    ops.parameter(3, "loadPattern", 3, "elementLoad", 1, "aOverL")
    ops.updateParameter(3, 0.6)
    _static()
    assert ops.analyze(1) == 0
    assert _lines(capfd, "ERROR") == []
    assert ops.analyze(1) != 0
    assert len(_lines(capfd, NOT_APPLIED)) == 1
    assert ops.getTime() == 1.0


# --------------------------------------------------------------------------
# one parameter for several loads
# --------------------------------------------------------------------------
@pytest.mark.parametrize("ndm", [2, 3])
def test_one_parameter_for_the_loads_of_two_elements(ndm, capfd):
    S._cantilever(f"ElasticBeam{ndm}d")
    ops.node(3, *([0.0] * ndm))
    ops.node(4, L, *[0.0] * (ndm - 1))
    ops.fix(3, *[1] * (3 * (ndm - 1)))
    props = (0.04, 2.0e11, 8.0e10, 2.0e-4, 1.2e-4, 1.6e-4) if ndm == 3 else (0.04, 2.0e11, 1.6e-4)
    ops.element("elasticBeamColumn", 2, 3, 4, *props, 1)
    S._load(ndm, W, 0.5, 0.9, eles=(1, 2))
    ops.parameter(B, "loadPattern", 1, "elementLoad", 1, "bOverL")
    ops.addToParameter(B, "loadPattern", 1, "elementLoad", 2, "bOverL")

    with pytest.raises(ops.OpenSeesError):
        ops.updateParameter(B, 1.1)
    lines = _lines(capfd, REFUSED)
    assert [f"element {e} in" in s for e, s in zip((1, 2), lines)] == [True, True]
    assert ops.getParamValue(B) == 0.9
    for value, b in ((None, 0.9), (0.7, 0.7), (UP, 1.0)):
        if value is not None:
            ops.updateParameter(B, value)
        S._clamp()
        assert ops.nodeReaction(1) == _exact(ndm, 0.5, b)
        assert ops.nodeReaction(3) == _exact(ndm, 0.5, b)

    ops.updateParameter(B, 0.1)                           # both reversed: both named
    capfd.readouterr()
    assert ops.analyze(1) != 0
    assert len(_lines(capfd, NOT_APPLIED)) == 2


# --------------------------------------------------------------------------
# the 2-D point load
# --------------------------------------------------------------------------
@pytest.mark.parametrize("family", ["ElasticBeam2d", "ForceBeamColumn2d", "DispBeamColumn2d",
                                    "LadrunoForceBeamColumn2d"])
def test_point_load(family, capfd):
    S._cantilever(family)
    ops.eleLoad("-ele", 1, "-type", "-beamPoint", -10.0, 0.5, 3.0)
    ops.parameter(1, "loadPattern", 1, "elementLoad", 1, "x")
    for value, x in ((0.25, 0.25), (UP, 1.0), (1.0 + 9.0e-10, 1.0), (-1.0e-17, 0.0), (0.75, 0.75)):
        ops.updateParameter(1, value)
        assert ops.getParamValue(1) == value
        assert S._clamp() == pytest.approx([-3.0, 10.0, 10.0 * x * L], rel=1e-9, abs=1e-8)
    for value in (1.1, 1.0 + 1.1e-9, -0.1, math.nan):
        with pytest.raises(ops.OpenSeesError):
            ops.updateParameter(1, value)
        assert f"x = {value:.12g} {REFUSED}" in capfd.readouterr().err
        assert ops.getParamValue(1) == 0.75
        assert S._clamp() == pytest.approx([-3.0, 10.0, 7.5 * L], rel=1e-9)


# --------------------------------------------------------------------------
# what other parameters do is as before
# --------------------------------------------------------------------------
def test_the_other_parameters_of_the_load(capfd):
    ndm = _model("ElasticBeam3d", 0.5, 1.0)
    ops.parameter(3, "loadPattern", 1, "elementLoad", 1, "wya")
    ops.updateParameter(3, 1.0e6)
    w = ((W[0][0], 1.0e6, W[0][2]), W[1])
    assert S._clamp() == pytest.approx(S._statics(ndm, w, 0.5, 1.0), rel=1e-9, abs=1e-5)
    assert _lines(capfd, "ERROR") == []


def test_another_negative_code_is_still_ignored():
    """HystereticPoly takes the name `tol` and answers its update with -1. That was never an error."""
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 1.0)
    ops.uniaxialMaterial("HystereticPoly", 1, 2.0, 1.0, 0.5, 0.1, 0.1)
    ops.element("Truss", 1, 1, 2, 1.0, 1)
    ops.parameter(1, "element", 1, "material", "tol")
    ops.updateParameter(1, 2.0e-20)
    assert ops.getParamValue(1) == 2.0e-20


# --------------------------------------------------------------------------
# random variables
# --------------------------------------------------------------------------
def test_a_random_variable_is_refused_as_a_whole(capfd):
    """The random variable, its parameter and the load all keep the old value."""
    ops.wipeReliability()
    ndm = S._cantilever("ElasticBeam2d")
    S._load(ndm, W, 0.5, 0.9)
    ops.randomVariable(1, "normal", "-mean", 0.8, "-stdv", 0.01)
    ops.parameter(1, "randomVariable", 1, "loadPattern", 1, "elementLoad", 1, "bOverL")
    ops.updateParameter(1, 0.7)
    assert S._clamp() == _exact(ndm, 0.5, 0.7)
    with pytest.raises(ops.OpenSeesError):
        ops.updateParameter(1, 1.1)
    assert len(_lines(capfd, REFUSED)) == 1
    assert ops.getParamValue(1) == 0.7
    assert ops.getRVValue(1) == 0.7
    assert S._clamp() == _exact(ndm, 0.5, 0.7)


# --------------------------------------------------------------------------
# database
# --------------------------------------------------------------------------
@pytest.mark.parametrize("ndm", [2, 3])
def test_save_and_restore(ndm, tmp_path, capfd):
    """The record holds the value that was given; a restored load is judged when it is applied."""
    _model(f"ElasticBeam{ndm}d", 0.2, 0.4)
    ops.updateParameter(B, UP)
    assert S._clamp() == _exact(ndm, 0.2, 1.0)
    ops.database("File", str(tmp_path / "db"))
    ops.save(1)
    ops.updateParameter(A, 0.6)
    ops.updateParameter(B, 0.4)
    ops.save(2)

    ops.restore(1)
    assert S._clamp() == _exact(ndm, 0.2, 1.0)
    ops.restore(2)
    capfd.readouterr()
    _static()
    assert ops.analyze(1) != 0
    assert "aOverL = 0.6, bOverL = 0.4" in capfd.readouterr().err


# --------------------------------------------------------------------------
# classic Tcl
# --------------------------------------------------------------------------
@pytest.mark.skipif(E.TCL_EXE is None,
                    reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
@pytest.mark.parametrize("deck, marker", [("wp1650_param_partial_load", "WP1650_PARAM_PARTIAL_LOAD"),
                                          ("wp1650_random_partial_load", "WP1650_RANDOM_PARTIAL_LOAD")])
def test_tcl_deck(deck, marker, tmp_path):
    env = dict(os.environ, LADRUNO_OPENSEES_QUIET="1")
    proc = subprocess.run([E.TCL_EXE, str(E.REPO / "tests" / "tcl" / f"{deck}.tcl")], capture_output=True,
                          text=True, timeout=300, env=env, cwd=str(tmp_path), stdin=subprocess.DEVNULL)
    out = proc.stdout + proc.stderr
    assert f"{marker}: PASS" in out, out[-6000:]
