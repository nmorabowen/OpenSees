"""eleLoad -selfWeight is refused on an element that has a density and would drop it (#1527).

No beam, no truss and most shells do not know LOAD_TAG_SelfWeight. They used to print
"load type unknown" (the walls printed nothing), lose the load, and let analyze() return 0.
The command now stops with an error, adds nothing, and says what to use instead. Elements
without a density are not refused: nothing is lost there, and a script may load a whole
-range. The list is noSelfWeight in SRC/element/LadrunoElementLoadSupport.cpp;
test_every_element_class_is_sorted keeps it complete.

Oracle: with every node fixed, minus the sum of the reactions is the load.
"""
import os
import re
import subprocess

import pytest

import test_eleload_refuse_dropped_partial as P
from _testbed import ops

pytestmark = [pytest.mark.zone_a]

SELF_WEIGHT = 10                 # LOAD_TAG_SelfWeight
G, RHO, L = 9.81, 2.4, 2.0
E, NU, THICK = 2.5e7, 0.2, 0.2


# --------------------------------------------------------------------------
# models: class name -> (ndf, node coordinates, builder of element `tag` on nodes n)
# --------------------------------------------------------------------------
LINE2, LINE3 = [(0, 0), (L, 0)], [(0, 0, 0), (L, 0, 0)]
SQUARE = [(0, 0), (2, 0), (2, 2), (0, 2)]
PLATE = [(x, y, 0) for x, y in SQUARE]
CUBE = [(x, y, z) for z in (0, 1) for x, y in SQUARE]
NINE = SQUARE + [(1, 0), (2, 1), (1, 2), (0, 1), (1, 1)]
GRID9 = [(x, y, 0) for x, y in NINE]


def _mat(tag):
    ops.nDMaterial("ElasticIsotropic", tag, E, NU, RHO)


def _transf(tag, kind="Linear"):
    ops.geomTransf(kind, tag, *(() if ops.getNDM()[0] == 2 else (0.0, 0.0, 1.0)))


def _elastic_section(tag, shear=()):
    if ops.getNDM()[0] == 2:
        ops.section("Elastic", tag, 1.0e6, 1.0, 1.0, *((1.0e6, *shear[:1]) if shear else ()))
    else:
        ops.section("Elastic", tag, 1.0e6, 1.0, 1.0, 1.0, 1.0e6, 1.0, *shear)
    ops.beamIntegration("Lobatto", tag, tag, 5)


def _rule(command, *shear):
    def make(tag, n):
        _transf(tag)
        _elastic_section(tag, shear)
        ops.element(command, tag, *n, tag, tag, "-mass", RHO)
    return make


def _elastic(command, *props, mass="-mass", tail=()):
    def make(tag, n):
        _transf(tag)
        ops.element(command, tag, *n, *props, tag, *tail, mass, RHO)
    return make


def _on(builder):
    """A builder of the partial-load test, make(tag, i, j)."""
    return lambda tag, n: builder(tag, *n)


def _thermal(command):
    def make(tag, n):
        _transf(tag)
        ops.uniaxialMaterial("ElasticThermal", tag, 1.0e6, 1.0e-5)
        ops.section("FiberThermal", tag, *(() if ops.getNDM()[0] == 2 else ("-GJ", 1.0e6)))
        ops.patch("rect", tag, 4, 4, -0.5, -0.5, 0.5, 0.5)
        ops.beamIntegration("Lobatto", tag, tag, 5)
        ops.element(command, tag, *n, tag, tag)
    return make


def _truss(command):
    def make(tag, n):
        ops.uniaxialMaterial("Elastic", tag, 1.0e6)
        ops.element(command, tag, *n, 1.0, tag, "-rho", RHO)
    return make


def _truss_section(command):
    def make(tag, n):
        _elastic_section(tag)
        ops.element(command, tag, *n, tag, "-rho", RHO)
    return make


def _shell(command):
    def make(tag, n):
        ops.section("ElasticMembranePlateSection", tag, E, NU, THICK, RHO)
        ops.element(command, tag, *n, tag)
    return make


def _solid(command, *before):
    def make(tag, n):
        _mat(tag)
        ops.element(command, tag, *n, *before, tag)
    return make


def _wall(command, *, sfi=False, tail=()):
    def make(tag, n):
        ops.uniaxialMaterial("Elastic", tag, 3.0e10)
        head = [n[0], n[1], 3, 0.4] if len(n) == 2 else [*n, 3]
        if command == "MVLEM":
            head.insert(0, RHO)
        fibers = ["-thick", *[0.2] * 3, "-width", *[0.8] * 3]
        if sfi:
            _mat(tag)
            mats = ["-mat", *[tag] * 3]
        else:
            mats = ["-rho", *[0.01] * 3, "-matConcrete", *[tag] * 3,
                    "-matSteel", *[tag] * 3, "-matShear", tag]
        ops.element(command, tag, *head, *fibers, *mats, *tail)
    return make


ELASTIC2 = (1.0, 1.0e6, 1.0)
ELASTIC3 = (1.0, 1.0e6, 1.0e6, 1.0, 1.0, 1.0)
WALL3 = [(0, 0, 0), (2.4, 0, 0), (2.4, 3, 0), (0, 3, 0)]

BEAMS = {
    "ComponentElement2d": (3, LINE2, _elastic("componentElement", *ELASTIC2,
                                              tail=("-k", 1.0e8, 1.0e8), mass="-rho")),
    "ComponentElement3d": (6, LINE3, _on(P._component)),
    "CurvedPipe": (6, LINE3, _on(P._curved_pipe)),
    "DispBeamColumn2d": (3, LINE2, _rule("dispBeamColumn")),
    "DispBeamColumn2dThermal": (3, LINE2, _thermal("dispBeamColumnThermal")),
    "DispBeamColumn2dWithSensitivity": (3, LINE2, _rule("dispBeamColumnWithSensitivity")),
    "DispBeamColumn3d": (6, LINE3, _rule("dispBeamColumn")),
    "DispBeamColumn3dThermal": (6, LINE3, _thermal("dispBeamColumnThermal")),
    "DispBeamColumn3dWithSensitivity": (6, LINE3, _rule("dispBeamColumnWithSensitivity")),
    "DispBeamColumnAsym3d": (6, LINE3, _on(P._asym("dispBeamColumnAsym"))),
    "DispBeamColumnNL2d": (3, LINE2, _rule("dispBeamColumnNL")),
    "DispBeamColumnNL3d": (6, LINE3, _rule("dispBeamColumnNL")),
    "ElasticBeam2d": (3, LINE2, _elastic("elasticBeamColumn", *ELASTIC2)),
    "ElasticBeam3d": (6, LINE3, _elastic("elasticBeamColumn", *ELASTIC3)),
    "ElasticForceBeamColumn2d": (3, LINE2, _rule("elasticForceBeamColumn")),
    "ElasticForceBeamColumn3d": (6, LINE3, _rule("elasticForceBeamColumn")),
    "ElasticTimoshenkoBeam2d": (3, LINE2, _elastic("ElasticTimoshenkoBeam", 1.0e6, 1.0e6, 1.0, 1.0, 0.8)),
    "ElasticTimoshenkoBeam3d": (6, LINE3, _elastic("ElasticTimoshenkoBeam", 1.0e6, 1.0e6, 1.0,
                                                   1.0, 1.0, 1.0, 0.8, 0.8)),
    "ForceBeamColumn2d": (3, LINE2, _rule("forceBeamColumn")),
    "ForceBeamColumn2dThermal": (3, LINE2, _thermal("forceBeamColumnThermal")),
    "ForceBeamColumn3d": (6, LINE3, _rule("forceBeamColumn")),
    "ForceBeamColumn3dThermal": (6, LINE3, _thermal("forceBeamColumnThermal")),
    "ForceBeamColumnCBDI2d": (3, LINE2, _rule("forceBeamColumnCBDI")),
    "ForceBeamColumnCBDI3d": (6, LINE3, _rule("forceBeamColumnCBDI")),
    "LadrunoDispBeamColumn2d": (3, LINE2, _rule("LadrunoDispBeamColumn")),
    "LadrunoDispBeamColumn3d": (6, LINE3, _rule("LadrunoDispBeamColumn")),
    "LadrunoForceBeamColumn2d": (3, LINE2, _rule("LadrunoForceBeamColumn")),
    "LadrunoForceBeamColumn3d": (6, LINE3, _rule("LadrunoForceBeamColumn")),
    "LadrunoIMKBeam": (6, LINE3, _elastic("LadrunoIMKBeam", *ELASTIC3)),
    "LadrunoIMKBeam2d": (3, LINE2, _elastic("LadrunoIMKBeam2d", *ELASTIC2)),
    "MixedBeamColumn2d": (3, LINE2, _rule("mixedBeamColumn")),
    "MixedBeamColumn3d": (6, LINE3, _rule("mixedBeamColumn")),
    "MixedBeamColumnAsym3d": (6, LINE3, _on(P._asym("mixedBeamColumnAsym"))),
    "ModElasticBeam2d": (3, LINE2, _elastic("ModElasticBeam2d", *ELASTIC2, 4.0, 4.0, 2.0, mass="-rho")),
    "ModElasticBeam3d": (6, LINE3, _elastic("ModElasticBeam3d", *ELASTIC3, 4.0, 4.0, 2.0, 4.0, 4.0, 2.0)),
    "Pipe": (6, LINE3, _on(P._pipe)),
    "TimoshenkoBeamColumn2d": (3, LINE2, _rule("timoshenkoBeamColumn", 0.8, 0.8)),
    "TimoshenkoBeamColumn3d": (6, LINE3, _rule("timoshenkoBeamColumn", 0.8, 0.8)),
}
OTHERS = {
    "ASDShellQ4": (6, PLATE, _shell("ASDShellQ4")),
    "ASDShellT3": (6, PLATE[:3], _shell("ASDShellT3")),
    "CatenaryCable": (3, LINE3, _on(P._cable)),
    "ConstantPressureVolumeQuad": (2, SQUARE, _solid("bbarQuad", 1.0)),
    "CorotTruss": (3, LINE3, _truss("corotTruss")),
    "CorotTruss2": (2, SQUARE, _truss("CorotTruss2")),
    "CorotTrussSection": (3, LINE3, _truss_section("corotTrussSection")),
    "DispBeamColumnWarping3d": (7, LINE3, _on(P._disp_warping)),
    "E_SFI": (3, [(0, 0), (0, 3)], _wall("E_SFI", sfi=True)),
    "ElasticBeamWarping3d": (7, LINE3, _on(P._elastic_warping)),
    "EnhancedQuad": (2, SQUARE, _solid("enhancedQuad", 1.0, "PlaneStrain")),
    "LadrunoSolidShell": (3, CUBE, _solid("LadrunoSolidShell")),
    "MVLEM": (3, [(0, 0), (0, 3)], _wall("MVLEM")),
    "MVLEM_3D": (6, WALL3, _wall("MVLEM_3D", tail=("-Density", RHO))),
    "N4BiaxialTruss": (3, PLATE, _truss("N4BiaxialTruss")),
    "NineNodeMixedQuad": (2, NINE, _solid("nineNodeMixedQuad")),
    "SFI_MVLEM": (3, [(0, 0), (0, 3)], _wall("SFI_MVLEM", sfi=True)),
    "SFI_MVLEM_3D": (6, WALL3, _wall("SFI_MVLEM_3D", sfi=True)),
    "ShellDKGQ": (6, PLATE, _shell("ShellDKGQ")),
    "ShellMITC4Thermal": (6, PLATE, _shell("ShellMITC4Thermal")),
    "ShellMITC9": (6, GRID9, _shell("ShellMITC9")),
    "ShellNLDKGQ": (6, PLATE, _shell("ShellNLDKGQ")),
    "ShellNLDKGQThermal": (6, PLATE, _shell("ShellNLDKGQThermal")),
    "ShellNLDKGT": (6, PLATE[:3], _shell("ShellNLDKGT")),
    "ShellNLDKGTThermal": (6, PLATE[:3], _shell("ShellNLDKGTThermal")),
    "Truss": (3, LINE3, _truss("Truss")),
    "Truss2": (2, SQUARE, _truss("Truss2")),
    "TrussSection": (3, LINE3, _truss_section("trussSection")),
    "UpdatedLagrangianBeam2D": (3, LINE2, lambda tag, n: ops.element(
        "elastic2dGNL", tag, *n, 1.0, 1.0e6, 1.0)),
}
DROPPERS = {**BEAMS, **OTHERS}


def _model(*items):
    """Element k+1 of each (ndf, coords, make) on its own fixed nodes; the pattern is open."""
    ops.wipe()
    ops.model("basic", "-ndm", len(items[0][1][0]), "-ndf", items[0][0])
    node = 0
    for k, (ndf, coords, make) in enumerate(items):
        n = []
        for x in coords:
            node += 1
            n.append(node)
            ops.node(node, float(x[0]), x[1] + 10.0 * k, *map(float, x[2:]))
            ops.fix(node, *([1] * ndf))
        make(k + 1, n)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)


def _gravity(g=-G):
    """Factors of a load along the last axis."""
    return (0.0, g) if ops.getNDM()[0] == 2 else (0.0, 0.0, g)


def _self_weight(*eles, g=-G):
    ops.eleLoad("-ele", *eles, "-type", "-selfWeight", *_gravity(g))


def _vertical():
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1.0e-6, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static", "-noWarnings")
    assert ops.analyze(1) == 0
    ops.reactions()
    return -sum(ops.nodeReaction(n, ops.getNDM()[0]) for n in ops.getNodeTags())


# --------------------------------------------------------------------------
@pytest.mark.parametrize("name", DROPPERS)
def test_refused_and_nothing_left_behind(name, capfd):
    _model(DROPPERS[name])
    capfd.readouterr()
    with pytest.raises(ops.OpenSeesError):
        _self_weight(1)
    err = capfd.readouterr().err
    assert f"element 1 ({name}) does not support a -selfWeight load" in err
    assert "would have been dropped; " in err    # followed by what to use instead
    assert ("-beamUniform" in err) == (name in BEAMS or name == "CatenaryCable")
    assert P._classes() == []


@pytest.mark.parametrize("name", BEAMS)
def test_beam_uniform_carries_the_weight(name):
    """What the message says to use instead: the weight per length in local axes."""
    _model(BEAMS[name])
    w = -RHO * G
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", *((w,) if ops.getNDM()[0] == 2 else (0.0, w)))
    length = L if name != "CurvedPipe" else L * 3.141592653589793 / (2 * 2 ** 0.5)
    assert _vertical() == pytest.approx(w * length, rel=1e-8)


def _brick(tag, n):
    _mat(tag)
    ops.element("stdBrick", tag, *n, tag, 0.0, 0.0, -RHO * G)


BRICK = (3, CUBE, _brick)
BRICK_WEIGHT = -RHO * G * 4.0


def _spring(tag, n):
    ops.uniaxialMaterial("Elastic", tag, 1.0)
    ops.element("zeroLength", tag, *n, "-mat", tag, "-dir", 1)


def _link(tag, n):
    ops.uniaxialMaterial("Elastic", tag, 1.0)
    ops.element("twoNodeLink", tag, *n, "-mat", tag, "-dir", 1)


def test_range_over_elements_without_density_still_runs():
    _model(BRICK, (3, [(0, 0, 0), (0, 0, 0)], _spring), (3, LINE3, _link))
    ops.eleLoad("-range", 1, 3, "-type", "-selfWeight", *_gravity(1.0))
    assert P._classes() == [SELF_WEIGHT] * 3
    assert _vertical() == pytest.approx(BRICK_WEIGHT, rel=1e-12)


@pytest.mark.parametrize("select", [("-ele", 1, 2), ("-range", 1, 2)], ids=["ele", "range"])
def test_one_bad_element_refuses_the_whole_command(select, capfd):
    _model(BRICK, DROPPERS["Truss"])
    with pytest.raises(ops.OpenSeesError):
        ops.eleLoad(*select, "-type", "-selfWeight", *_gravity(1.0))
    err = capfd.readouterr().err
    assert "element 2 (Truss)" in err and "element 1 " not in err
    assert P._classes() == []
    _self_weight(1, g=1.0)
    assert _vertical() == pytest.approx(BRICK_WEIGHT, rel=1e-12)


def test_long_list_is_capped(capfd):
    _model(*[DROPPERS["Truss"]] * 25)
    with pytest.raises(ops.OpenSeesError):
        ops.eleLoad("-range", 1, 25, "-type", "-selfWeight", *_gravity())
    lines = capfd.readouterr().err.splitlines()
    assert sum("(Truss)" in line for line in lines) == 10
    assert sum("and 15 more elements" in line for line in lines) == 1


def test_zero_factors_lose_nothing():
    _model(DROPPERS["Truss"])
    _self_weight(1, g=0.0)
    assert P._classes() == [SELF_WEIGHT]


def test_missing_element_is_not_refused():
    """eleLoad on a tag that does not exist (yet, or on this rank) warns and adds, as before."""
    _model(DROPPERS["Truss"])
    _self_weight(99)
    assert P._classes() == [SELF_WEIGHT]


def _membrane_on(frame):
    """A 2 x 1 LadrunoMembrane (rho*t) on two frames along x, every node fixed."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    for n, (x, y) in enumerate([(0, 0), (L, 0), (L, 1), (0, 1)], 1):
        ops.node(n, float(x), float(y), 0.0)
        ops.fix(n, 1, 1, 1, 1, 1, 1)
    frame(1, [1, 2])
    frame(2, [4, 3])
    ops.element("LadrunoMembrane", 3, "-nodes", 1, 2, 3, 4, "-frames", 1, 2,
                "-rho", RHO, "-thick", THICK)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)


def test_membrane_still_loads_its_frames():
    """The membrane turns -selfWeight into frame loads itself; eleLoad must not refuse it."""
    _membrane_on(_rule("forceBeamColumn"))
    _self_weight(3)
    assert _vertical() == pytest.approx(-RHO * THICK * L * G, rel=1e-8)
    assert abs(ops.eleForce(1)[2]) > 0.1         # through the frame, not only the nodes

    with pytest.raises(ops.OpenSeesError):       # the frames themselves are refused
        _self_weight(1, 2, 3)
    assert P._classes() == [SELF_WEIGHT]


# --------------------------------------------------------------------------
# classic Tcl
# --------------------------------------------------------------------------
@pytest.mark.skipif(P.TCL_EXE is None,
                    reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
def test_tcl_deck():
    deck = P.REPO / "tests" / "tcl" / "eleload_refuse_dropped_selfweight.tcl"
    proc = subprocess.run([P.TCL_EXE, str(deck)], capture_output=True, text=True, timeout=300,
                          env=dict(os.environ, LADRUNO_OPENSEES_QUIET="1"), cwd=str(P.REPO),
                          stdin=subprocess.DEVNULL)
    out = proc.stdout + proc.stderr
    assert "ELELOAD_REFUSE_DROPPED_SELFWEIGHT: PASS" in out, out[-6000:]
    assert "element 2 (Truss) does not support a -selfWeight load" in out


# --------------------------------------------------------------------------
# the list against the element sources
# --------------------------------------------------------------------------
# Elements that lose nothing: they have no density. Those with a mass get it as a
# total, for the device (bearings, links), or it is not a weight (penalty mass,
# fluid pressure, absorbing layers).
NO_DENSITY = set("""
    ASDAbsorbingBoundary2D ASDAbsorbingBoundary3D ASDEmbeddedNodeElement
    AC3D8HexWithSensitivity ASI3D8QuadWithSensitivity AV3D4QuadWithSensitivity VS3D4QuadWithSensitivity
    Adapter BeamColumnJoint2d BeamColumnJoint3d BeamContact2D BeamContact2Dp BeamContact3D BeamContact3Dp
    BeamEndContact3D BeamEndContact3Dp BeamGT Brick8FiberOverlay CoupledZeroLength ElasticTubularJoint
    ElastomericBearingBoucWen2d ElastomericBearingBoucWen3d ElastomericBearingBoucWenMod3d
    ElastomericBearingPlasticity2d ElastomericBearingPlasticity3d ElastomericBearingUFRP2d ElastomericX
    EmbeddedBeamInterfaceL EmbeddedBeamInterfaceP EmbeddedEPBeamInterface FPBearingPTV
    FSIFluidBoundaryElement2D FSIFluidElement2D FSIInterfaceElement2D FlatSliderSimple2d FlatSliderSimple3d
    GradientInelasticBeamColumn2d GradientInelasticBeamColumn3d HDR IGAKLShell_BendingStrip Inerter
    InertiaTruss Inno3DPnPJoint Joint2D Joint3D KikuchiBearing LadrunoAEMInterface2D LadrunoAEMInterface3D
    LadrunoDistributingCoupling LadrunoEmbeddedNode LadrunoEmbeddedRebar LadrunoKinematicCoupling
    LadrunoMPMSeamTie LadrunoRigidBody LeadRubberX LehighJoint2d LinearElasticSpring LysmerTriangle
    MasonPan12 MasonPan3D MultiFP2d MultipleNormalSpring MultipleShearSpring
    PFEMContact2D PFEMContact3D PML2D PML2DVISCOUS PML2D_12 PML2D_3 PML2D_5 PML3D PML3DVISCOUS PY_Macro2D
    PileToe3D PlanarTruss Quad4FiberOverlay QuadBeamEmbedContact RJWatsonEQS2d RJWatsonEQS3d RockingBC
    SimpleContact2D SimpleContact3D SingleFPSimple2d SingleFPSimple3d SurfaceLoad TFP_Bearing TFP_Bearing2d
    TPB1D TripleFrictionPendulum TripleFrictionPendulumX TriSurfaceLoad TwoNodeLink TwoNodeLinkSection
    WheelRail YamamotoBiaxialHDR ZeroLength ZeroLengthContact2D ZeroLengthContact3D
    ZeroLengthContactASDimplex ZeroLengthContactNTS2D ZeroLengthImpact3D ZeroLengthInterface2D ZeroLengthND
    ZeroLengthRocking ZeroLengthSection ZeroLengthVG_HG
""".split())
# The class could take a density, but no command gives it one, or no command makes it.
NO_COMMAND = set("""
    AxEqDispBeamColumn2d NewElement PFEMElement3Dmini WrapperElement beam2d02 beam2d03 beam2d04 beam3d01
    beam3d02 fElement fElmt02 fElmt05
""".split())
# The load goes to code or elements this table cannot see.
FORWARDS = {"ActorSubdomain", "ExternalElement", "GenericClient", "GenericCopy", "IGASurfacePatch",
            "Subdomain"}
ABSTRACT = {"LadrunoUndampedElement"}
# built with a listed class tag
SAME_TAG = {"BeamColumnwLHNMYS": "ElasticBeam2d", "Elastic2dGNL": "UpdatedLagrangianBeam2D",
            "Inelastic2DYS01": "UpdatedLagrangianBeam2D", "Inelastic2DYS02": "UpdatedLagrangianBeam2D",
            "Inelastic2DYS03": "UpdatedLagrangianBeam2D", "InelasticYS2DGNL": "UpdatedLagrangianBeam2D"}


def _listed():
    body = re.search(r"noSelfWeight\[\] = \{(.*?)\};",
                     P._code(P.REPO / "SRC" / "element" / P.SUPPORT), flags=re.S).group(1)
    return re.findall(r"\{ELE_TAG_(\w+), \"(\w+)\", (\w+)\}", body)


def _element_classes():
    """(every class derived from Element, those whose .cpp handles the load)."""
    base, applies = {}, set()
    for path in (P.REPO / "SRC").rglob("*"):
        if path.suffix not in (".h", ".hpp", ".cpp") or "runtime" in path.parts:
            continue
        code = P._code(path)
        for name, parent in re.findall(r"\bclass\s+(\w+)\s*(?:final\s*)?:\s*public\s+(\w+)", code):
            base.setdefault(name, parent)
        if path.suffix == ".cpp" and re.search(r"(==|\bcase)\s*LOAD_TAG_SelfWeight\b", code):
            applies |= set(re.findall(r"\b(\w+)\s*::\s*addLoad\s*\(\s*ElementalLoad\b", code))

    def is_element(name):
        seen = set()
        while name in base and name not in seen:
            seen.add(name)
            name = base[name]
            if name == "Element":
                return True
        return False
    return {name for name in base if is_element(name)}, applies


def test_every_element_class_is_sorted():
    """A new element class must handle the load, join the list, or be put in a group above."""
    classes, applies = _element_classes()
    assert len(classes) > 200 and len(applies) > 30
    listed = {name for _, name, _ in _listed()}
    applies -= NO_DENSITY                         # IGAKLShell_BendingStrip reads it, has no mass
    groups = [applies, listed, NO_DENSITY, NO_COMMAND, FORWARDS, ABSTRACT, set(SAME_TAG)]
    known = set().union(*groups)
    assert classes - known == set(), "sort the new element class(es)"
    assert known - classes == set(), "no such element class any more"
    assert sum(map(len, groups)) == len(known), "a class is in two groups"
    assert set(SAME_TAG.values()) <= listed


def test_list_is_well_formed():
    rows = _listed()
    names = [name for _, name, _ in rows]
    assert all(tag == name for tag, name, _ in rows)
    assert len(set(names)) == len(names)
    # -beamUniform is only recommended where the test above has checked it, or cannot build it
    beams = {name for _, name, instead in rows if instead == "useBeamUniform"}
    assert beams - set(BEAMS) == {"DispBeamColumn2dInt", "DispBeamColumn3dID",
                                  "ElasticForceBeamColumnWarping2d", "ForceBeamColumnWarping2d"}
    assert set(DROPPERS) <= set(names)
