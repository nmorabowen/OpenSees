"""eleLoad -beamUniform on part of a member: the ends must be on the member (#1619).

Every beam's addLoad() returns 0 for a partial load whose end passes the member's
end, even by round-off, so the load was gone while analyze() returned 0. The ends
are now checked once, before any load is made: round-off is put back on the end of
the member and a position that is really outside is an error.

Oracle: a cantilever is statically determinate, so the clamp reactions are the
resultant and the moment of the load on [a L, b L], whatever the element.
"""
import math
import os
import re
import subprocess

import pytest

import test_eleload_refuse_dropped_partial as E
import test_partial_trapezoidal_beam_loads as P
from _testbed import ops

pytestmark = [pytest.mark.zone_a]

UNIFORM, PARTIAL = E.UNIFORM, E.PARTIAL
L = 3.0
UP, DOWN = math.nextafter(1.0, 2.0), math.nextafter(1.0, 0.0)
NAN, INF = math.nan, math.inf

# family -> (ndm, builder, the class name in the error)
FAMILIES = {name: (2, P._create_2d_element, name) for name in
            ("ElasticBeam2d", "ElasticTimoshenkoBeam2d", "DispBeamColumn2d",
             "ForceBeamColumn2d", "LadrunoDispBeamColumn2d", "LadrunoIMKBeam2d")}
FAMILIES.update({name: (3, P._create_3d_element, name) for name in
                 ("ElasticBeam3d", "ElasticTimoshenkoBeam3d", "DispBeamColumn3d",
                  "ForceBeamColumn3d", "ForceBeamColumnCBDI3d", "ModElasticBeam3d",
                  "LadrunoDispBeamColumn3d")})
FAMILIES["LadrunoIMKBeam3d"] = (3, P._create_3d_element, "LadrunoIMKBeam")


def _ladruno_force(ndm):
    def make(_family, _length):
        ops.geomTransf("Linear", 1, *((0.0, 0.0, 1.0) if ndm == 3 else ()))
        props = (2.0e11, 0.04, 1.6e-4) + ((1.2e-4, 8.0e10, 2.0e-4) if ndm == 3 else ())
        ops.section("Elastic", 1, *props)
        ops.beamIntegration("Lobatto", 1, 1, 10)
        ops.element("LadrunoForceBeamColumn", 1, 1, 2, 1, 1)
    return make


def _imk_end_zones(ndm):
    def make(_family, length):
        ops.geomTransf("Linear", 1, *((0.0, 0.0, 1.0) if ndm == 3 else ()))
        props = (0.04, 2.0e11) + ((8.0e10, 2.0e-4, 1.2e-4, 1.6e-4) if ndm == 3 else (1.0e-4,))
        ops.element("LadrunoIMKBeam", 1, 1, 2, *props, 1, "-endZones", 0.1 * length, 0.07 * length)
    return make


FAMILIES["LadrunoForceBeamColumn2d"] = (2, _ladruno_force(2), "LadrunoForceBeamColumn2d")
FAMILIES["LadrunoForceBeamColumn3d"] = (3, _ladruno_force(3), "LadrunoForceBeamColumn3d")
FAMILIES["LadrunoIMKBeam2d-endZones"] = (2, _imk_end_zones(2), "LadrunoIMKBeam2d")
FAMILIES["LadrunoIMKBeam3d-endZones"] = (3, _imk_end_zones(3), "LadrunoIMKBeam")
ISSUE = ("ElasticBeam3d", "ElasticTimoshenkoBeam3d", "ForceBeamColumn3d", "DispBeamColumn3d",
         "ElasticBeam2d", "ElasticTimoshenkoBeam2d", "ForceBeamColumn2d", "DispBeamColumn2d")


# loads: (wx, wy, wz) at a and at b
HALF = ((0.0, -10.0, 0.0), (0.0, -10.0, 0.0))           # the issue's 10 kN/m
TRAPEZOID = ((3.0, -10.0, 4.0), (5.0, -16.0, -2.0))


def _cantilever(family, length=L):
    ndm, make, _ = FAMILIES[family]
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", 3 * (ndm - 1))
    ops.node(1, *[0.0] * ndm)
    ops.node(2, length, *[0.0] * (ndm - 1))
    ops.fix(1, *[1] * (3 * (ndm - 1)))
    make(family, length)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    return ndm


def _load(ndm, w, a, b, eles=(1,)):
    (xa, ya, za), (xb, yb, zb) = w
    values = (ya, xa, a, b, yb, xb) if ndm == 2 else (ya, za, xa, a, b, yb, zb, xb)
    ops.eleLoad("-ele", *eles, "-type", "-beamUniform", *values)


def _clamp():
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1.0e-9, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static", "-noWarnings")
    assert ops.analyze(1) == 0
    ops.reactions()
    return ops.nodeReaction(1)


def _statics(ndm, w, a, b, length=L):
    """Clamp reactions that balance w(x), linear from w[0] at a L to w[1] at b L."""
    a, ell = a * length, (b - a) * length
    force = [0.5 * (p + q) * ell for p, q in zip(*w)]
    moment = [a * f + ell * ell * (p + 2.0 * q) / 6.0 for f, p, q in zip(force, *w)]
    if ndm == 2:
        return [-force[0], -force[1], -moment[1]]
    return [-force[0], -force[1], -force[2], 0.0, moment[2], -moment[1]]


def _classes():
    return list(ops.getEleLoadClassTags(1) or [])


# --------------------------------------------------------------------------
# round-off
# --------------------------------------------------------------------------
ROUND_OFF = {
    "b-one-ulp": ((0.5, UP), (0.5, 1.0)),
    "b-divided-lengths": ((0.5, (1.1 + 2.2) / 3.3), (0.5, 1.0)),
    "b-9e-10": ((0.5, 1.0 + 9.0e-10), (0.5, 1.0)),
    "a-negative": ((-1.0e-17, 0.5), (0.0, 0.5)),
    "a-9e-10": ((-9.0e-10, 0.5), (0.0, 0.5)),
    "both": ((-1.0e-16, UP), (0.0, 1.0)),
    "b-just-inside": ((0.5, DOWN), (0.5, 1.0)),
}


def test_the_divided_lengths_do_pass_one():
    assert (1.1 + 2.2) / 3.3 > 1.0


@pytest.mark.parametrize("case", ROUND_OFF)
@pytest.mark.parametrize("family", FAMILIES)
def test_round_off_counts_as_the_end_of_the_member(family, case):
    given, meant = ROUND_OFF[case]
    ndm = _cantilever(family)
    _load(ndm, TRAPEZOID, *given)
    got = _clamp()
    assert got == pytest.approx(_statics(ndm, TRAPEZOID, *meant), rel=1e-9, abs=1e-8)

    ndm = _cantilever(family)
    _load(ndm, TRAPEZOID, *meant)
    assert got == _clamp()                       # the same load, bit for bit


@pytest.mark.parametrize("family", ISSUE)
def test_the_cantilever_of_the_issue(family):
    """10 kN/m on the outer half of 3 m: 15 kN at 2.25 m."""
    ndm = _cantilever(family)
    _load(ndm, HALF, 0.5, UP)
    got = _clamp()
    assert got[1] == pytest.approx(15.0, rel=1e-9)
    assert got[-1] == pytest.approx(33.75, rel=1e-9)


@pytest.mark.parametrize("family", ["ElasticBeam3d", "ForceBeamColumn3d", "ElasticBeam2d"])
@pytest.mark.parametrize("length", [0.1, 0.3, 1.0 / 3.0, 0.7, 2.9999999999999996, 3.3, 7.1, 1234.567])
def test_elements_accept_every_end_on_the_member(family, length):
    """Elements compare b L with L: the last position below 1 must pass for any L."""
    for b in (DOWN, 1.0, UP, 1.0 - 2.0e-9):
        ndm = _cantilever(family, length)
        _load(ndm, HALF, 0.5, b)
        exact = _statics(ndm, HALF, 0.5, b, length)
        assert _clamp() == pytest.approx(exact, rel=1e-9, abs=1e-9)


@pytest.mark.parametrize("family", ["ElasticBeam2d", "ElasticBeam3d"])
def test_other_positions_are_not_moved(family):
    b = 1.0 - 2.0e-9                             # 6e-9 m short: 4e-9 of the force
    ndm = _cantilever(family)
    _load(ndm, HALF, 0.5, b)
    assert _clamp()[1] == pytest.approx(_statics(ndm, HALF, 0.5, b)[1], rel=1e-10)


@pytest.mark.parametrize("a, b", [(1.0e-9, 1.001e-9), (1.0e-9, 1.1e-9), (1.0e-9, 1.0e-6),
                                  (1.0 - 1.1e-9, 1.0 - 9.0e-10), (1.0 - 1.0e-6, 1.0 - 9.0e-10)])
@pytest.mark.parametrize("family", ISSUE)
def test_a_short_load_near_the_end_is_not_stretched(family, a, b):
    """Both ends are on the member: moving one to its end would add load, up to 1000 times."""
    w = -15.0 / ((b - a) * L)
    ndm = _cantilever(family)
    _load(ndm, ((0.0, w, 0.0), (0.0, w, 0.0)), a, b)
    assert _clamp()[1] == pytest.approx(15.0, rel=1e-5)


@pytest.mark.parametrize("a, b", [(1.0 - 1.0e-10, 1.0), (0.0, 1.0e-10), (1.0 - 1.0e-10, UP)])
@pytest.mark.parametrize("family", ["ElasticBeam2d", "ElasticBeam3d"])
def test_a_short_load_at_the_end_is_not_snapped_away(family, a, b):
    """15 kN on a length below the tolerance: moving both ends would lose it."""
    w = -15.0 / ((min(b, 1.0) - a) * L)
    ndm = _cantilever(family)
    _load(ndm, ((0.0, w, 0.0), (0.0, w, 0.0)), a, b)
    assert _clamp()[1] == pytest.approx(15.0, rel=1e-5)


# --------------------------------------------------------------------------
# no length on the member: accepted, carries nothing
# --------------------------------------------------------------------------
@pytest.mark.parametrize("a, b", [(0.4, 0.4), (1.0, 1.0), (0.0, 0.0), (0.4 + 1.0e-16, 0.4),
                                  (1.0, UP), (-1.0e-17, 0.0), (1.0 + 1.0e-10, 1.0 + 5.0e-10)])
@pytest.mark.parametrize("family", ["ElasticBeam2d", "ElasticBeam3d", "ForceBeamColumn3d"])
def test_a_load_of_no_length_carries_nothing(family, a, b):
    ndm = _cantilever(family)
    _load(ndm, TRAPEZOID, a, b)
    assert len(_classes()) == 1
    assert _clamp() == pytest.approx([0.0] * (3 * (ndm - 1)), abs=1e-12)


# --------------------------------------------------------------------------
# really outside: refused
# --------------------------------------------------------------------------
OUTSIDE = {
    "b-1.1": (0.5, 1.1), "b-just-over": (0.5, 1.0 + 1.1e-9), "a-negative": (-0.1, 0.5),
    "a-just-under": (-1.1e-9, 0.5), "both-below": (-0.5, -0.2), "both-above": (1.2, 1.5),
    "reversed": (0.6, 0.4), "reversed-just": (0.5 + 1.1e-9, 0.5), "a-nan": (NAN, 0.5),
    "b-nan": (0.5, NAN), "b-inf": (0.5, INF), "a-minus-inf": (-INF, 0.5),
}


@pytest.mark.parametrize("case", OUTSIDE)
@pytest.mark.parametrize("family", FAMILIES)
def test_outside_is_refused_and_nothing_left_behind(family, case, capfd):
    a, b = OUTSIDE[case]
    ndm = _cantilever(family)
    with pytest.raises(ops.OpenSeesError):
        _load(ndm, TRAPEZOID, a, b)
    err = capfd.readouterr().err
    assert f"element 1 ({FAMILIES[family][2]})" in err
    assert f"aOverL = {a:.12g}, bOverL = {b:.12g}" in err
    assert _classes() == []

    _load(ndm, TRAPEZOID, 0.5, 1.0)              # the model is still good
    assert _clamp() == pytest.approx(_statics(ndm, TRAPEZOID, 0.5, 1.0), rel=1e-9, abs=1e-8)


@pytest.mark.parametrize("ndm, values", [(2, (-10.0, 0.0, 0.0, 1.1)), (2, (-10.0, 0.0, -0.1)),
                                         (3, (-10.0, 0.0, 0.0, 0.0, 1.1)),
                                         (3, (-10.0, 0.0, 0.0, -0.1))])
def test_short_forms_are_checked_too(ndm, values):
    """In 2-D these became a full-span uniform load, without a message."""
    _cantilever(f"ElasticBeam{ndm}d")
    with pytest.raises(ops.OpenSeesError):
        ops.eleLoad("-ele", 1, "-type", "-beamUniform", *values)
    assert _classes() == []


@pytest.mark.parametrize("select", [("-ele", 1, 2, 3), ("-range", 1, 3)], ids=["ele", "range"])
def test_the_whole_command_is_refused(select, capfd):
    good = E.SUPPORTERS["elasticBeamColumn"]
    E._model(good, good, good)
    with pytest.raises(ops.OpenSeesError):
        ops.eleLoad(*select, "-type", "-beamUniform", 1.0, 2.0, 0.0, 0.5, 1.1)
    err = capfd.readouterr().err
    for tag in (1, 2, 3):
        assert f"element {tag} (ElasticBeam3d)" in err
    assert _classes() == []


def test_a_long_list_of_elements_is_cut(capfd):
    E._model(*[E.SUPPORTERS["elasticBeamColumn"]] * 14)
    with pytest.raises(ops.OpenSeesError):
        ops.eleLoad("-range", 1, 14, "-type", "-beamUniform", 1.0, 2.0, 0.0, 0.5, 1.1)
    err = capfd.readouterr().err
    assert err.count("(ElasticBeam3d)") == 10
    assert "4 more elements" in err


def test_an_element_that_does_not_exist_yet():
    """Its tag is in the message; good positions still only warn, as before."""
    E._model(E.SUPPORTERS["elasticBeamColumn"])
    with pytest.raises(ops.OpenSeesError):
        ops.eleLoad("-ele", 99, "-type", "-beamUniform", 1.0, 2.0, 0.0, 0.5, 1.1)
    assert _classes() == []
    ops.eleLoad("-ele", 99, "-type", "-beamUniform", 1.0, 2.0, 0.0, 0.5, UP)
    assert _classes() == [PARTIAL]


@pytest.mark.parametrize("a, b", [(-1.0e-16, UP), (1.0e-17, DOWN)])
def test_full_span_within_round_off_is_a_uniform_load(a, b):
    """An element that only knows the uniform load takes it, as it does for 0 and 1."""
    make, ndf = E.DROPPERS["MixedBeamColumn3d"]
    E._model(make, ndf=ndf)
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", *E.W, a, b)
    assert _classes() == [UNIFORM]
    assert E._resultant() == pytest.approx(E.UNIFORM_EXACT, rel=1e-8)


@pytest.mark.parametrize("ndm, values", [(2, (-10.0,)), (3, (-10.0, 0.0))])
@pytest.mark.parametrize("x", [UP, 1.1, -0.1])
def test_beam_point_outside_is_refused(ndm, values, x):
    """It always was, in both parsers; here so that it stays."""
    _cantilever(f"ElasticBeam{ndm}d")
    with pytest.raises(ops.OpenSeesError):
        ops.eleLoad("-ele", 1, "-type", "-beamPoint", *values, x)
    assert _classes() == []


# --------------------------------------------------------------------------
# classic Tcl
# --------------------------------------------------------------------------
@pytest.mark.skipif(E.TCL_EXE is None,
                    reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
def test_tcl_deck():
    env = dict(os.environ, LADRUNO_OPENSEES_QUIET="1")
    deck = E.REPO / "tests" / "tcl" / "wp1619_partial_load_position.tcl"
    proc = subprocess.run([E.TCL_EXE, str(deck)], capture_output=True, text=True,
                          timeout=300, env=env, cwd=str(E.REPO), stdin=subprocess.DEVNULL)
    out = proc.stdout + proc.stderr
    assert "WP1619_PARTIAL_LOAD_POSITION: PASS" in out, out[-6000:]
    assert "element 1 (ElasticTimoshenkoBeam3d)" in out


# --------------------------------------------------------------------------
# every place that makes a partial load
# --------------------------------------------------------------------------
def test_every_maker_checks_the_positions():
    """A C++ file that makes one with data must call the check: elements drop a bad one."""
    makes = re.compile(r"(new\s+|make_unique<\s*)Beam[23]dPartialUniformLoad\s*>?\s*\(\s*[^)\s]")
    makers = {}
    for path in (E.REPO / "SRC").rglob("*.cpp"):
        rel = path.relative_to(E.REPO / "SRC").as_posix()
        if rel.startswith("runtime/"):           # OpenSeesRT: no target builds it
            continue
        code = E._code(path)
        if "PartialUniformLoad" in code and makes.search(code):
            makers[rel] = re.search(r"\bladruno(CheckLoadSpan|SnapLoadSpan)\(", code) is not None
    assert makers == {
        "interpreter/OpenSeesPatternCommands.cpp": True,
        "modelbuilder/tcl/TclModelBuilder.cpp": True,
        "element/ladrunoMembrane/LadrunoMembrane.cpp": True,
    }


def test_the_membrane_fails_the_step_on_a_bad_position():
    """Its kernel clamps the positions, so no model reaches this: read the source instead."""
    code = E._code(E.REPO / "SRC/element/ladrunoMembrane/LadrunoMembrane.cpp")
    add_load = code[code.index("LadrunoMembrane::addLoad("):]
    before = add_load[:re.search(r"make_unique<Beam[23]dPartialUniformLoad>", add_load).start()]
    guard = before[before.index("ladrunoSnapLoadSpan(seg.aOverL, seg.bOverL) == 0"):]
    # good positions skip the rest of the loop; for the others the step fails
    assert re.match(r"[^{}]*\{\s*continue;\s*\}", guard)
    assert re.search(r"\n    refused = true;\s*\}\s*if \(refused\) \{\s*return -1;\s*\}", guard)
