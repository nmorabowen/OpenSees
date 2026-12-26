"""eleLoad refuses a trapezoidal/partial 3-D beam load on an element that would drop it.

Sixteen elements know Beam3dUniformLoad but not Beam3dPartialUniformLoad. They
used to print "load type unknown", lose the load, and let analyze() return 0.
The command now stops with an error, adds nothing, and names the element. The
list lives in SRC/element/LadrunoElementLoadSupport.cpp; test_list_matches_sources
keeps it equal to what the element sources do.

Oracle: with both ends fixed, the reactions sum to minus the resultant of the
load whatever the element's stiffness.
"""
import math
import os
import re
import subprocess
from pathlib import Path

import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

REPO = Path(__file__).resolve().parents[1]
L = 2.0
UNIFORM, PARTIAL = 5, 121        # LOAD_TAG_Beam3dUniformLoad, ..PartialUniformLoad
W = (3.0, -2.0, 5.0)             # wy wz wx

TRAPEZOID = (0.0, 0.0, 0.0, 0.0, 1.0, 10.0, -4.0, 6.0)
PARTIAL_SPAN = (*W, 0.25, 0.75)
PARTIAL_TRAPEZOID = (*W, 0.2, 0.7, 8.0, 5.0, -4.0)


# --------------------------------------------------------------------------
# one builder per element command; each makes element `tag` between i and j
# --------------------------------------------------------------------------
def _section(tag):
    ops.section("Elastic", tag, 1.0e6, 1.0, 1.0, 1.0, 1.0e6, 1.0)
    ops.beamIntegration("Lobatto", tag, tag, 5)


def _rule(command):
    def make(tag, i, j):
        ops.geomTransf("Linear", tag, 0.0, 0.0, 1.0)
        _section(tag)
        ops.element(command, tag, i, j, tag, tag)
    return make


def _elastic(command, *props):
    def make(tag, i, j):
        ops.geomTransf("Linear", tag, 0.0, 0.0, 1.0)
        ops.element(command, tag, i, j, *props, tag)
    return make


def _timoshenko(tag, i, j):
    ops.geomTransf("Linear", tag, 0.0, 0.0, 1.0)
    ops.section("Elastic", tag, 1.0e6, 1.0, 1.0, 1.0, 1.0e6, 1.0, 0.8, 0.8)
    ops.beamIntegration("Lobatto", tag, tag, 5)
    ops.element("timoshenkoBeamColumn", tag, i, j, tag, tag)


def _fiber_patch(tag):
    ops.uniaxialMaterial("Elastic", tag, 1.0e6)
    ops.patch("rect", tag, 4, 4, -0.5, -0.5, 0.5, 0.5)


def _thermal(tag, i, j):
    ops.geomTransf("Linear", tag, 0.0, 0.0, 1.0)
    ops.uniaxialMaterial("ElasticThermal", tag, 1.0e6, 1.0e-5)
    ops.section("FiberThermal", tag, "-GJ", 1.0e6)
    ops.patch("rect", tag, 4, 4, -0.5, -0.5, 0.5, 0.5)
    ops.beamIntegration("Lobatto", tag, tag, 5)
    ops.element("dispBeamColumnThermal", tag, i, j, tag, tag)


def _asym(command):
    def make(tag, i, j):
        ops.geomTransf("Corotational", tag, 0.0, 0.0, 1.0)
        ops.section("FiberAsym", tag, 0.0, 0.0, "-GJ", 1.0e6)
        _fiber_patch(tag)
        ops.beamIntegration("Lobatto", tag, tag, 5)
        ops.element(command, tag, i, j, tag, tag)
    return make


def _elastic_warping(tag, i, j):
    ops.geomTransf("Corotational", tag, 0.0, 0.0, 1.0)
    ops.element("elasticBeamColumnWarping", tag, i, j,
                1.0, 1.0e6, 1.0e6, 1.0, 1.0, 1.0, tag, 1.0)


def _disp_warping(tag, i, j):
    ops.geomTransf("Corotational", tag, 0.0, 0.0, 1.0)
    ops.section("FiberWarping", tag, "-GJ", 1.0e6)
    _fiber_patch(tag)
    ops.beamIntegration("Lobatto", tag, tag, 5)
    ops.element("dispBeamColumnWarping", tag, i, j, tag, tag)


def _component(tag, i, j):
    ops.geomTransf("Linear", tag, 0.0, 0.0, 1.0)
    ops.element("componentElement", tag, i, j, 1.0, 1.0e6, 1.0e6, 1.0, 1.0, 1.0, tag,
                "-k", 1.0e8, 1.0e8, 1.0e8, 1.0e8)


def _pipe_props(tag):
    ops.uniaxialMaterial("Pipe", tag, 1, 0.0, 1.0e6, 0.3, 1.0e-5)
    ops.section("Pipe", tag, 0.5, 0.05)


def _pipe(tag, i, j):
    _pipe_props(tag)
    ops.element("pipe", tag, i, j, tag, tag)


def _curved_pipe(tag, i, j):
    _pipe_props(tag)
    # a quarter circle whose chord is the line i-j
    x, y, z = ops.nodeCoord(i)
    ops.element("CurvedPipe", tag, i, j, tag, tag, x + L / 2, y - L / 2, z)


def _cable(tag, i, j):
    ops.element("CatenaryCable", tag, i, j, 0.0, 1.0e6, 1.0, 1.05 * L, 0.0, 0.0, 0.0,
                1.0e-10, 50, 0)


def _membrane(tag, i, j):
    """L x 1 panel in the xy plane; local x along i-j, normal +z."""
    x, y, z = ops.nodeCoord(i)
    n = 100 * tag
    for k, (dx, dy) in enumerate(((L, 1.0), (0.0, 1.0)), 1):
        ops.node(n + k, x + dx, y + dy, z)
        ops.fix(n + k, 1, 1, 1, 1, 1, 1)
    ops.element("LadrunoMembrane", tag, "-nodes", i, j, n + 1, n + 2,
                "-supportNodes", i, j, n + 1, n + 2)


# class name -> (builder, ndf)
DROPPERS = {
    "CatenaryCable": (_cable, 3),
    "ComponentElement3d": (_component, 6),
    "CurvedPipe": (_curved_pipe, 6),
    "DispBeamColumn3dThermal": (_thermal, 6),
    "DispBeamColumn3dWithSensitivity": (_rule("dispBeamColumnWithSensitivity"), 6),
    "DispBeamColumnAsym3d": (_asym("dispBeamColumnAsym"), 6),
    "DispBeamColumnNL3d": (_rule("dispBeamColumnNL"), 6),
    "DispBeamColumnWarping3d": (_disp_warping, 7),
    "ElasticBeamWarping3d": (_elastic_warping, 7),
    "ElasticForceBeamColumn3d": (_rule("elasticForceBeamColumn"), 6),
    "LadrunoMembrane": (_membrane, 6),
    "MixedBeamColumn3d": (_rule("mixedBeamColumn"), 6),
    "MixedBeamColumnAsym3d": (_asym("mixedBeamColumnAsym"), 6),
    "Pipe": (_pipe, 6),
    "TimoshenkoBeamColumn3d": (_timoshenko, 6),
}
# `element dispBeamColumn3dID` never returns (its wrapper in
# OpenSeesElementCommands.cpp calls itself), so no script can hold one
CANNOT_BE_BUILT = {"DispBeamColumn3dID"}
# their transform ignores the element's end reactions, so even a plain uniform
# load has no net force: compared with the short form instead of with statics
NO_NET_FORCE = {"DispBeamColumnWarping3d", "ElasticBeamWarping3d"}
SUPPORTERS = {
    "elasticBeamColumn": _elastic("elasticBeamColumn", 1.0, 1.0e6, 1.0e6, 1.0, 1.0, 1.0),
    "dispBeamColumn": _rule("dispBeamColumn"),
    "forceBeamColumn": _rule("forceBeamColumn"),
    "LadrunoDispBeamColumn": _rule("LadrunoDispBeamColumn"),
    "LadrunoForceBeamColumn": _rule("LadrunoForceBeamColumn"),
}


def _model(*makers, ndf=6):
    """Element k+1 on its own pair of fixed nodes, along x; the pattern is open."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", ndf)
    for k, make in enumerate(makers):
        i, j = 2 * k + 1, 2 * k + 2
        for node, x in ((i, 0.0), (j, L)):
            ops.node(node, x, 5.0 * k, 0.0)
            ops.fix(node, *([1] * ndf))
        make(k + 1, i, j)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)


def _load(eles, *values):
    ops.eleLoad("-ele", *eles, "-type", "-beamUniform", *values)


def _classes():
    return list(ops.getEleLoadClassTags(1) or [])


def _resultant():
    """Minus the sum of all reactions, as (Fx, Fy, Fz)."""
    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormUnbalance", 1.0e-9, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    ops.reactions()
    return [-sum(ops.nodeReaction(n, d) for n in ops.getNodeTags()) for d in (1, 2, 3)]


def _exact(values):
    """Resultant (Fx, Fy, Fz) of the eleLoad values."""
    wy, wz, wx, a, b, wyb, wzb, wxb = values if len(values) == 8 else (*values, *values[:3])
    return [0.5 * (b - a) * L * (p + q) for p, q in ((wx, wxb), (wy, wyb), (wz, wzb))]


UNIFORM_EXACT = [W[2] * L, W[0] * L, W[1] * L]


def _check_uniform_only(name):
    """The model carries the uniform load W and nothing else."""
    got = _resultant()
    if name in NO_NET_FORCE:
        end_forces = ops.eleForce(1)
        make, ndf = DROPPERS[name]
        _model(make, ndf=ndf)
        _load([1], *W)
        _resultant()
        assert any(abs(f) > 0.1 for f in end_forces)
        assert end_forces == pytest.approx(ops.eleForce(1), rel=1e-12)
        return
    if name == "CatenaryCable":                  # global wx wy wz per unstretched length
        exact = [w * 1.05 * L for w in W]
    elif name == "CurvedPipe":                   # per unit length of the quarter circle
        exact = [f * math.pi / (2.0 * math.sqrt(2.0)) for f in UNIFORM_EXACT]
    else:
        exact = UNIFORM_EXACT
    assert got == pytest.approx(exact, rel=1e-8, abs=1e-8)


@pytest.mark.parametrize("name", DROPPERS)
@pytest.mark.parametrize("values", [TRAPEZOID, PARTIAL_SPAN, PARTIAL_TRAPEZOID],
                         ids=["trapezoid", "partial-span", "partial-trapezoid"])
def test_refused_and_nothing_left_behind(name, values, capfd):
    make, ndf = DROPPERS[name]
    _model(make, ndf=ndf)
    with pytest.raises(ops.OpenSeesError):
        _load([1], *values)
    err = capfd.readouterr().err
    assert f"element 1 ({name})" in err
    assert "would have been dropped" in err
    assert "forceBeamColumn" in err              # where it does work
    assert _classes() == []

    # the element still takes the plain uniform load, and only that acts
    _load([1], *W)
    assert _classes() == [UNIFORM]
    _check_uniform_only(name)


@pytest.mark.parametrize("name", DROPPERS)
@pytest.mark.parametrize("values", [(*W, 0.0), (*W, 0.0, 1.0), (*W, 0.0, 1.0, *W)],
                         ids=["4-values", "5-values", "8-values"])
def test_full_span_uniform_long_form_is_applied(name, values):
    """Python made a partial load of ANY call with more than 3 values."""
    make, ndf = DROPPERS[name]
    _model(make, ndf=ndf)
    _load([1], *values)
    assert _classes() == [UNIFORM]
    _check_uniform_only(name)


@pytest.mark.parametrize("name", SUPPORTERS)
@pytest.mark.parametrize("values", [TRAPEZOID, PARTIAL_SPAN, PARTIAL_TRAPEZOID,
                                    (*W, 0.0, 1.0, *W)],
                         ids=["trapezoid", "partial-span", "partial-trapezoid", "uniform8"])
def test_supported_elements_unchanged(name, values):
    _model(SUPPORTERS[name])
    _load([1], *values)
    assert _classes() == [PARTIAL]               # the same object as before
    assert _resultant() == pytest.approx(_exact(values), rel=1e-8, abs=1e-8)


@pytest.mark.parametrize("select", [("-ele", 1, 2, 3), ("-range", 1, 3)], ids=["ele", "range"])
def test_one_bad_element_refuses_the_whole_command(select, capfd):
    _model(SUPPORTERS["elasticBeamColumn"], SUPPORTERS["forceBeamColumn"],
           DROPPERS["MixedBeamColumn3d"][0])
    with pytest.raises(ops.OpenSeesError):
        ops.eleLoad(*select, "-type", "-beamUniform", *TRAPEZOID)
    assert "element 3 (MixedBeamColumn3d)" in capfd.readouterr().err
    assert _classes() == []

    # a full-span uniform load: each element gets the object it can carry
    ops.eleLoad(*select, "-type", "-beamUniform", *W, 0.0, 1.0)
    assert sorted(_classes()) == [UNIFORM, PARTIAL, PARTIAL]
    assert _resultant() == pytest.approx([3 * f for f in UNIFORM_EXACT], rel=1e-8)


def test_missing_element_is_not_refused():
    """eleLoad on a tag that does not exist (yet) warns and adds, as before."""
    _model(SUPPORTERS["elasticBeamColumn"])
    _load([99], *TRAPEZOID)
    assert _classes() == [PARTIAL]


# --------------------------------------------------------------------------
# classic Tcl
# --------------------------------------------------------------------------
def _find_exe():
    exe = os.environ.get("LADRUNO_TCL_EXE")
    if exe:
        return exe if Path(exe).exists() else None
    name = "OpenSees.exe" if os.name == "nt" else "OpenSees"
    for cand in (REPO / "dist" / "bin" / name,           # build.bat output
                 REPO / "build" / "Release" / name):     # Zone-A CI build tree
        if cand.exists():
            return str(cand)
    return None


TCL_EXE = _find_exe()


@pytest.mark.skipif(TCL_EXE is None,
                    reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
def test_tcl_deck():
    env = dict(os.environ, LADRUNO_OPENSEES_QUIET="1")
    deck = REPO / "tests" / "tcl" / "eleload_refuse_dropped_partial.tcl"
    proc = subprocess.run([TCL_EXE, str(deck)], capture_output=True, text=True,
                          timeout=300, env=env, cwd=str(REPO), stdin=subprocess.DEVNULL)
    out = proc.stdout + proc.stderr
    assert "ELELOAD_REFUSE_DROPPED_PARTIAL: PASS" in out, out[-6000:]
    assert "(MixedBeamColumn3d) does not support" in out


# --------------------------------------------------------------------------
# the list against the element sources
# --------------------------------------------------------------------------
def _code(path):
    text = path.read_text(encoding="utf-8", errors="replace")
    # one pass: a `//****` line does not open a block comment
    return re.sub(r"//[^\n]*|/\*.*?\*/", " ", text, flags=re.S)


SUPPORT = "LadrunoElementLoadSupport.cpp"
# drops the 2-D load too, but is built with ELE_TAG_ElasticBeam2d, so a class tag
# cannot tell it from the elasticBeamColumn that carries it; addLoad returns -1
SHARES_A_TAG = {"BeamColumnwLHNMYS"}


def listed_classes(array):
    """The (class tag, name) pairs of one array of the table."""
    code = _code(REPO / "SRC" / "element" / SUPPORT)
    body = re.search(array + r"\[\] = \{(.*?)\};", code, flags=re.S).group(1)
    return re.findall(r"\{ELE_TAG_(\w+), \"(\w+)\"\}", body)


def _droppers_in_sources(dim):
    droppers = set()
    for path in (REPO / "SRC" / "element").rglob("*.cpp"):
        if path.name == SUPPORT:
            continue
        code = _code(path)
        # handling it is a comparison: LadrunoMembrane.cpp also names the tag to ask the table
        if re.search(rf"\bLOAD_TAG_Beam{dim}UniformLoad\b", code) \
                and not re.search(rf"(==|\bcase)\s*LOAD_TAG_Beam{dim}PartialUniformLoad\b", code):
            droppers.add(path.stem)
    return droppers


@pytest.mark.parametrize("dim, exceptions", [("3d", set()), ("2d", SHARES_A_TAG)])
def test_list_matches_sources(dim, exceptions):
    """A new element with a uniform branch and no partial one must join the list;
    an element that learns the partial load must leave it."""
    listed = listed_classes(f"noBeam{dim}Partial")
    assert all(tag == name for tag, name in listed), listed
    assert len(set(listed)) == len(listed)
    assert _droppers_in_sources(dim) == {name for _, name in listed} | exceptions


def test_builders_cover_the_3d_list():
    listed = {name for _, name in listed_classes("noBeam3dPartial")}
    assert listed == set(DROPPERS) | CANNOT_BE_BUILT, "add a builder for the new element"


def test_shared_tag_exception_still_holds():
    code = _code(REPO / "SRC" / "element" / "LHMYS" / "BeamColumnwLHNMYS.cpp")
    assert re.search(r"Element\(tag,\s*ELE_TAG_ElasticBeam2d\)", code), "now it can join the list"
    add_load = code[code.index("::addLoad("):]
    assert "return -1;" in add_load[:add_load.index("::addInertiaLoadToUnbalance(")]
