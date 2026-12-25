"""LadrunoMembrane fails the step when a frame cannot carry its share of the slab load (#1546).

The membrane hands each -frames element a Beam3dPartialUniformLoad (2-D:
Beam2dPartialUniformLoad). Elements that only know the uniform load dropped it,
and analyze() returned 0 with reactions of zero. Now the step fails, with one
message that names the membrane and the frame.

Oracle: on fixed nodes the reactions sum to pressure x area, whatever the frames.
"""
import pytest

import test_eleload_refuse_dropped_partial as E
from _testbed import ops

pytestmark = [pytest.mark.zone_a]

LOST = "would be lost"
MEM = 50
PARTIAL_2D = 12                  # LOAD_TAG_Beam2dPartialUniformLoad

GOOD = E.SUPPORTERS["elasticBeamColumn"]
MIXED = E.DROPPERS["MixedBeamColumn3d"][0]
ELASTIC_FORCE = E.DROPPERS["ElasticForceBeamColumn3d"][0]


# --------------------------------------------------------------------------
# models
# --------------------------------------------------------------------------
def _panel(makers, *mem_args, size=4.0, ndf=6, free=()):
    """A size x size panel at z=0 on four frames, nodes fixed except `free`."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", ndf)
    corners = [(0.0, 0.0), (size, 0.0), (size, size), (0.0, size)]
    for n, (x, y) in enumerate(corners, 1):
        ops.node(n, x, y, 0.0)
        if n not in free:
            ops.fix(n, *([1] * ndf))
    for e, (make, (i, j)) in enumerate(zip(makers, [(1, 2), (2, 3), (3, 4), (4, 1)]), 1):
        make(e, i, j)
    ops.element("LadrunoMembrane", MEM, "-nodes", 1, 2, 3, 4, "-frames", 1, 2, 3, 4,
                *(mem_args or ("-pressure", -5.0)))


def _two_frames(make, ndf, *mem_args):
    """A panel on two frames along +x, the direction the builders assume."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", ndf)
    for n, (x, y) in enumerate([(0.0, 0.0), (E.L, 0.0), (E.L, 10.0), (0.0, 10.0)], 1):
        ops.node(n, x, y, 0.0)
        ops.fix(n, *([1] * ndf))
    make(1, 1, 2)
    make(2, 4, 3)
    ops.element("LadrunoMembrane", MEM, "-nodes", 1, 2, 3, 4, "-frames", 1, 2,
                *(mem_args or ("-pressure", -5.0)))


def _pattern(*load, tag=1, series="Linear"):
    ops.timeSeries(series, tag)
    ops.pattern("Plain", tag, tag)
    if load:
        ops.eleLoad("-ele", MEM, "-type", *load)


def _static(constraints="Plain", algorithm="Newton", integrator=("LoadControl", 1.0)):
    ops.constraints(constraints)
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1.0e-9, 20, 0)
    ops.algorithm(algorithm)
    ops.integrator(*integrator)
    ops.analysis("Static", "-noWarnings")


def _vertical():
    ops.reactions()
    return sum(ops.nodeReaction(n, 3) for n in ops.getNodeTags())


def _refused(capfd, *frames, times=1):
    """The console names the membrane and exactly these (tag, class) frames."""
    lines = [s for s in capfd.readouterr().err.splitlines() if LOST in s]
    assert len(lines) == times * len(frames), lines
    for tag, name in frames:
        hits = [s for s in lines if f"LadrunoMembrane {MEM} - frame {tag} ({name})" in s]
        assert len(hits) == times, lines
        assert "forceBeamColumn" in hits[0]      # what does support it


# --------------------------------------------------------------------------
# every class that drops the load, and those that carry it
# --------------------------------------------------------------------------
@pytest.mark.parametrize("name", E.DROPPERS)
def test_every_dropping_class_fails_the_step(name, capfd):
    make, ndf = E.DROPPERS[name]
    _two_frames(make, ndf)
    _pattern("-surfaceLoad")
    _static()
    assert ops.analyze(1) != 0
    _refused(capfd, (1, name), (2, name))


@pytest.mark.parametrize("name", E.DROPPERS)
def test_zero_load_on_a_dropping_class_is_fine(name, capfd):
    """Also the control for the test above: the model itself does solve."""
    make, ndf = E.DROPPERS[name]
    _two_frames(make, ndf)
    _pattern("-selfWeight", 0.0, 0.0, 0.0)
    _static()
    assert ops.analyze(1) == 0
    assert LOST not in capfd.readouterr().err


@pytest.mark.parametrize("make", [MIXED, ELASTIC_FORCE], ids=["mixed", "elasticForce"])
def test_the_reported_panel(make):
    _panel([make] * 4)
    _pattern("-surfaceLoad")
    _static()
    assert ops.analyze(1) != 0


@pytest.mark.parametrize("name", E.SUPPORTERS)
def test_supported_frames_carry_the_whole_load(name, capfd):
    _panel([E.SUPPORTERS[name]] * 4)
    _pattern("-surfaceLoad")
    _static()
    assert ops.analyze(1) == 0
    assert _vertical() == pytest.approx(80.0, rel=1e-12)
    assert LOST not in capfd.readouterr().err


# --------------------------------------------------------------------------
# one bad frame, and every load the membrane accepts
# --------------------------------------------------------------------------
@pytest.mark.parametrize("load", [("-surfaceLoad",), ("-selfWeight", 0.0, 0.0, 1.0),
                                  ("-beamUniform", 0.0, -5.0, 0.0)],
                         ids=["surfaceLoad", "selfWeight", "beamUniform"])
def test_one_bad_frame_among_good_ones(load, capfd):
    _panel([GOOD, GOOD, MIXED, GOOD])
    _pattern(*load)
    _static()
    assert ops.analyze(1) != 0
    _refused(capfd, (3, "MixedBeamColumn3d"))


def test_frame_not_in_the_table_is_caught_by_its_return_code(capfd):
    def truss(tag, i, j):
        ops.uniaxialMaterial("Elastic", tag, 1.0e6)
        ops.element("Truss", tag, i, j, 1.0, tag)
    _panel([GOOD, truss, GOOD, GOOD])
    _pattern("-surfaceLoad")
    _static()
    assert ops.analyze(1) != 0
    _refused(capfd, (2, "Truss"))


# --------------------------------------------------------------------------
# such a frame is fine when no slab load reaches it
# --------------------------------------------------------------------------
def test_membrane_used_only_for_its_in_plane_stiffness(capfd):
    def sway(*mem_args):
        _panel([MIXED] * 4, *mem_args, free=(3, 4))
        _pattern()
        ops.load(4, 100.0, 0.0, 0.0, 0.0, 0.0, 0.0)
        _static()
        assert ops.analyze(2) == 0
        return ops.nodeDisp(4, 1)
    bare = sway("-pressure", -5.0)
    braced = sway("-pressure", -5.0, "-thick", 0.2, "-E", 1.0e7, "-nu", 0.2)
    assert 0.0 < braced < 0.9 * bare
    assert LOST not in capfd.readouterr().err


def test_load_that_goes_only_to_support_nodes(capfd):
    _panel([MIXED] * 4)
    ops.remove("element", MEM)
    ops.element("LadrunoMembrane", MEM, "-nodes", 1, 2, 3, 4,
                "-supportNodes", 1, 2, 3, 4, "-pressure", -5.0)
    _pattern("-surfaceLoad")
    _static()
    assert ops.analyze(1) == 0
    assert _vertical() == pytest.approx(80.0, rel=1e-12)
    assert LOST not in capfd.readouterr().err


def test_frames_along_the_span_of_a_oneway_panel_carry_nothing(capfd):
    """Span along y: frames 1 and 3 take everything, 2 and 4 round-off."""
    _panel([GOOD, MIXED, GOOD, MIXED],
           "-method", "oneway", "-spanAxis", 0.0, 1.0, 0.0, "-pressure", -5.0)
    _pattern("-surfaceLoad")
    _static()
    assert ops.analyze(1) == 0
    assert _vertical() == pytest.approx(80.0, rel=1e-10)
    assert LOST not in capfd.readouterr().err


# --------------------------------------------------------------------------
# message count and recovery
# --------------------------------------------------------------------------
@pytest.mark.parametrize("series", ["Linear", "Constant"])
def test_one_message_per_failed_analyze(series, capfd):
    """With a constant load the revert applies the refused load again."""
    _panel([GOOD, MIXED, GOOD, GOOD])
    _pattern("-surfaceLoad", series=series)
    _static()
    for _ in range(2):
        assert ops.analyze(3) != 0
        _refused(capfd, (2, "MixedBeamColumn3d"))


def test_two_loads_on_the_membrane_one_message(capfd):
    _panel([GOOD, MIXED, GOOD, GOOD])
    _pattern("-surfaceLoad")
    _pattern("-selfWeight", 0.0, 0.0, 1.0, tag=2)
    _static()
    assert ops.analyze(1) != 0
    _refused(capfd, (2, "MixedBeamColumn3d"))


def test_recovery_after_removing_the_pattern(capfd):
    _panel([GOOD, MIXED, GOOD, GOOD])
    _pattern("-surfaceLoad", series="Constant")
    _static()
    assert ops.analyze(1) != 0
    _refused(capfd, (2, "MixedBeamColumn3d"))

    ops.remove("loadPattern", 1)
    assert ops.analyze(1) == 0
    assert _vertical() == pytest.approx(0.0, abs=1e-12)      # nothing left behind

    ops.timeSeries("Constant", 2)
    ops.pattern("Plain", 2, 2)
    ops.eleLoad("-ele", 1, 2, "-type", "-beamUniform", 0.0, -5.0, 0.0)
    assert ops.analyze(1) == 0
    assert _vertical() == pytest.approx(40.0, rel=1e-12)     # only the new load
    assert LOST not in capfd.readouterr().err


# --------------------------------------------------------------------------
# the ways a step can be driven
# --------------------------------------------------------------------------
@pytest.mark.parametrize("constraints", ["Plain", "Transformation"])
@pytest.mark.parametrize("algorithm", ["Linear", "Newton"])
@pytest.mark.parametrize("integrator", [("LoadControl", 1.0), ("ArcLength", 1.0, 1.0),
                                        ("ArcLength1", 1.0, 1.0),
                                        ("DisplacementControl", 3, 3, -1.0e-3)],
                         ids=lambda a: a[0])
def test_static_drivers(constraints, algorithm, integrator, capfd):
    """ArcLength1 ignores update()'s code: there the commit is refused."""
    _panel([GOOD, MIXED, GOOD, GOOD], free=(3,))
    _pattern("-surfaceLoad")
    ops.load(3, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0)   # the reference load is not empty
    _static(constraints, algorithm, integrator)
    assert ops.analyze(1) != 0
    assert f"LadrunoMembrane {MEM} - frame 2 (MixedBeamColumn3d)" in capfd.readouterr().err


@pytest.mark.parametrize("integrator", [("Newmark", 0.5, 0.25), ("CentralDifference",),
                                        ("ExplicitBathe", 0.54), ("CentralDifferenceNoDamping",),
                                        ("CentralDifferenceAlternative",)],
                         ids=lambda a: a[0])
@pytest.mark.parametrize("bad", [True, False], ids=["bad", "control"])
def test_transient_drivers(integrator, bad, capfd):
    """The last two integrators ignore update()'s code: there the commit is refused."""
    _panel([GOOD, MIXED if bad else GOOD, GOOD, GOOD], free=(3,))
    ops.mass(3, *([1.0] * 6))
    _pattern("-surfaceLoad", series="Constant")
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1.0e-6, 20, 0)
    ops.algorithm("Linear")
    ops.integrator(*integrator)
    ops.analysis("Transient", "-noWarnings")
    rc = ops.analyze(2, 1.0e-6)
    err = capfd.readouterr().err
    assert (rc != 0) is bad, err[-3000:]
    assert (LOST in err) is bad


# --------------------------------------------------------------------------
# 2-D
# --------------------------------------------------------------------------
def _section_2d(tag):
    ops.section("Elastic", tag, 1.0e6, 1.0, 1.0, 1.0e6, 0.8)
    ops.beamIntegration("Lobatto", tag, tag, 5)


def _rule_2d(command):
    def make(tag, i, j):
        ops.geomTransf("Linear", tag)
        _section_2d(tag)
        ops.element(command, tag, i, j, tag, tag)
    return make


def _thermal_2d(command):
    def make(tag, i, j):
        ops.geomTransf("Linear", tag)
        ops.uniaxialMaterial("ElasticThermal", tag, 1.0e6, 1.0e-5)
        ops.section("FiberThermal", tag)
        ops.patch("rect", tag, 4, 1, -0.5, -0.5, 0.5, 0.5)
        ops.beamIntegration("Lobatto", tag, tag, 5)
        ops.element(command, tag, i, j, tag, tag)
    return make


def _component_2d(tag, i, j):
    ops.geomTransf("Linear", tag)
    ops.element("componentElement", tag, i, j, 1.0, 1.0e6, 1.0, tag, "-k", 1.0e8, 1.0e8)


def _mod_elastic_2d(tag, i, j):
    ops.geomTransf("Linear", tag)
    ops.element("ModElasticBeam2d", tag, i, j, 1.0, 1.0e6, 1.0, 4.0, 4.0, 2.0, tag)


def _membrane_2d(tag, i, j):
    x, y = ops.nodeCoord(i)
    n = 100 * tag
    for k, dx in enumerate((E.L, 0.0), 1):
        ops.node(n + k, x + dx, y + 1.0)
        ops.fix(n + k, 1, 1, 1)
    ops.element("LadrunoMembrane", tag, "-nodes", i, j, n + 1, n + 2,
                "-supportNodes", i, j, n + 1, n + 2)


DROPPERS_2D = {
    "ComponentElement2d": _component_2d,
    "DispBeamColumn2dThermal": _thermal_2d("dispBeamColumnThermal"),
    "DispBeamColumn2dWithSensitivity": _rule_2d("dispBeamColumnWithSensitivity"),
    "DispBeamColumnNL2d": _rule_2d("dispBeamColumnNL"),
    "ElasticForceBeamColumn2d": _rule_2d("elasticForceBeamColumn"),
    "ElasticForceBeamColumnWarping2d": _rule_2d("elasticForceBeamColumnWarping"),
    "ForceBeamColumn2dThermal": _thermal_2d("forceBeamColumnThermal"),
    "ForceBeamColumnCBDI2d": _rule_2d("forceBeamColumnCBDI"),
    "LadrunoMembrane": _membrane_2d,
    "MixedBeamColumn2d": _rule_2d("mixedBeamColumn"),
    "ModElasticBeam2d": _mod_elastic_2d,
    "TimoshenkoBeamColumn2d": _rule_2d("timoshenkoBeamColumn"),
}
# listed from the source, not built here: AxEqDispBeamColumn2d has no Python
# command, DispBeamColumn2dInt needs a FiberInt section, ForceBeamColumnWarping2d
# needs ndf 4, for which geomTransf has no 2-D transform
NOT_BUILT_2D = {"AxEqDispBeamColumn2d", "DispBeamColumn2dInt", "ForceBeamColumnWarping2d"}
SUPPORTERS_2D = ["dispBeamColumn", "forceBeamColumn", "LadrunoDispBeamColumn",
                 "LadrunoForceBeamColumn"]


def _two_frames_2d(make):
    """A panel in the xy plane with in-plane load, on two frames along +x."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    for n, (x, y) in enumerate([(0.0, 0.0), (E.L, 0.0), (E.L, 10.0), (0.0, 10.0)], 1):
        ops.node(n, x, y)
        ops.fix(n, 1, 1, 1)
    make(1, 1, 2)
    make(2, 4, 3)
    ops.element("LadrunoMembrane", MEM, "-nodes", 1, 2, 3, 4, "-frames", 1, 2)


@pytest.mark.parametrize("name", DROPPERS_2D)
def test_2d_dropping_class_fails_the_step(name, capfd):
    _two_frames_2d(DROPPERS_2D[name])
    _pattern("-selfWeight", 0.0, 0.0, -5.0)       # out of plane: no frame load in 2-D
    _static()
    assert ops.analyze(1) == 0, "control: the model solves"
    assert LOST not in capfd.readouterr().err

    _pattern("-selfWeight", 0.0, -5.0, 0.0, tag=2)
    assert ops.analyze(1) != 0
    _refused(capfd, (1, name), (2, name))


@pytest.mark.parametrize("command", SUPPORTERS_2D)
def test_2d_supported_frames(command, capfd):
    _two_frames_2d(_rule_2d(command))
    _pattern("-selfWeight", 0.0, -5.0, 0.0)
    _static()
    assert ops.analyze(1) == 0
    ops.reactions()
    total = sum(ops.nodeReaction(n, 2) for n in ops.getNodeTags())
    assert total == pytest.approx(5.0 * E.L * 10.0, rel=1e-12)
    assert LOST not in capfd.readouterr().err


@pytest.mark.parametrize("name", DROPPERS_2D)
def test_2d_eleload_command_is_unchanged(name):
    """The 2-D rows are for the membrane: eleLoad still accepts the load there."""
    _two_frames_2d(DROPPERS_2D[name])
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", -4.0, 0.0, 0.2, 0.7, -8.0, 0.0)
    assert list(ops.getEleLoadClassTags(1)) == [PARTIAL_2D]
    _static()
    assert ops.analyze(1) == 0


def test_2d_builders_cover_the_table():
    """test_list_matches_sources ties the table to the sources; this ties it to the builders."""
    listed = {name for _, name in E.listed_classes("noBeam2dPartial")}
    assert listed == set(DROPPERS_2D) | NOT_BUILT_2D
