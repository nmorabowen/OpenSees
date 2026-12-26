"""#1563: UniformExcitation was ignored on the element's own mass.

The beam-columns, walls, corotTruss2, CatenaryCable, TriSurfaceLoad and MEFI listed
here applied no ground load (MEFI: only the last pattern's; TenNodeTetrahedron: a
wrong one). analyze() returned 0.

Gates:
  g1  every node fixed: the reactions under UniformExcitation are M*r*a_g, M the
      element's own matrix.
  g2  history on a fixed base: UniformExcitation equals the nodal loads -M*r*a_g(t).
  g3  history against an element that was already right.
  g4  several patterns add up.
  g5  removing the patterns removes the load.
"""
import math

import pytest

from _testbed import ops

pytestmark = pytest.mark.zone_a

LINE2 = [(0.0, 0.0), (3.0, 4.0)]
LINE3 = [(0.0, 0.0, 0.0), (2.0, 3.0, 6.0)]
WALL2 = [(0.0, 0.0), (0.0, 3.0)]
PANEL2 = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.5), (0.0, 1.5)]
WALL3 = [(0, 0, 0), (1, 0, 0), (1, 0, 1.5), (0, 0, 1.5)]
TRI = [(0, 0, 0), (2, 0, 0), (0, 1, 1)]
_P = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
TET10 = _P + [tuple((_P[a][k] + _P[b][k]) / 2 for k in range(3))
              for a, b in ((0, 1), (1, 2), (2, 0), (0, 3), (2, 3), (1, 3))]


# -- builders: each creates material/section and the element on nodes 1..n -----
def _beam(kind, *extra):
    def make(ndm):
        if ndm == 2:
            ops.section("Elastic", 1, 2.0e7, 0.09, 6.75e-4)
            ops.geomTransf("Linear", 1)
        else:
            ops.section("Elastic", 1, 2.0e7, 0.09, 6.75e-4, 6.75e-4, 8.0e6, 1.1e-3)
            ops.geomTransf("Linear", 1, 1.0, 0.0, 0.0)
        ops.beamIntegration("Lobatto", 1, 1, 5)
        ops.element(kind, 1, 1, 2, 1, 1, "-mass", 2.0, *extra)
    return make


def _asym(kind):
    """With its own section: under section Elastic the asymmetric beam reads memory it
    never set (NaN reactions under MALLOC_PERTURB_, with or without ground motion)."""
    def make(ndm):
        ops.uniaxialMaterial("Elastic", 1, 2.0e7)
        ops.section("FiberAsym", 1, 0.0, 0.0, "-GJ", 8800.0)
        for y in (-0.15, 0.15):
            for z in (-0.15, 0.15):
                ops.fiber(y, z, 0.0225, 1)
        ops.geomTransf("Linear", 1, 1.0, 0.0, 0.0)
        ops.beamIntegration("Lobatto", 1, 1, 5)
        ops.element(kind, 1, 1, 2, 1, 1, "-mass", 2.0)
    return make


def _warping(kind):
    def make(ndm):
        ops.section("Elastic", 1, 2.0e7, 0.09, 6.75e-4)
        ops.geomTransf("Corotational", 1)  # the warping transformation under -ndf 4
        ops.beamIntegration("Lobatto", 1, 1, 3)
        if kind.startswith("elastic"):  # its parser asks for -ndf 3, its nodes for 4 DOF
            ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.element(kind, 1, 1, 2, 1, 1, "-mass", 2.0)
    return make


def _truss(kind):
    def make(ndm):
        ops.uniaxialMaterial("Elastic", 1, 2.0e7)
        nodes = (1, 2) if kind == "corotTruss" else (1, 2, 1, 2)
        ops.element(kind, 1, *nodes, 0.09, 1, "-rho", 2.0)
    return make


def _cable(ndm):
    ops.element("CatenaryCable", 1, 1, 2, 1.0e-3, 1.0e6, 0.1, 7.5, 0.0, 0.0, 2.0, 1.0e-10,
                100, 1)


def _tet(ndm):
    ops.nDMaterial("ElasticIsotropic", 1, 2.0e5, 0.2, 2.4)
    ops.element("TenNodeTetrahedron", 1, *range(1, 11), 1)


def _tri_surface(ndm):
    ops.element("TriSurfaceLoad", 1, 1, 2, 3, 0.0, 2.0)


def _wall(kind):
    def make(ndm):
        if kind in ("E_SFI", "E_SFI_MVLEM_3D"):  # FSAM panels only
            ops.uniaxialMaterial("SteelMPF", 1, 450.0, 450.0, 2.0e5, 0.02, 0.02, 20.0, 0.925,
                                 0.15)
            ops.uniaxialMaterial("ConcreteCM", 2, -40.0, -0.002, 3.0e4, 7.0, 1.035, 2.0,
                                 1.0e-4, 1.2, 10000)
            ops.nDMaterial("FSAM", 4, 2.4, 1, 1, 2, 0.01, 0.01, 0.2, 0.01)
        else:
            ops.nDMaterial("ElasticIsotropic", 4, 3.0e4, 0.2, 2.4)
        ops.uniaxialMaterial("Elastic", 11, 3.0e4)
        ops.uniaxialMaterial("Elastic", 12, 2.0e5)
        ops.uniaxialMaterial("Elastic", 13, 1.0e3)
        two = ("-thick", 0.2, 0.2, "-width", 0.5, 0.5)
        fibres = ("-rho", 0.01, 0.01, "-matConcrete", 11, 11, "-matSteel", 12, 12,
                  "-matShear", 13)
        if kind == "MVLEM":
            ops.element(kind, 1, 2.4, 1, 2, 2, 0.4, *two, *fibres)
        elif kind in ("SFI_MVLEM", "E_SFI"):
            ops.element(kind, 1, 1, 2, 2, 0.4, *two, "-mat", 4, 4)
        elif kind == "MVLEM_3D":
            ops.element(kind, 1, 1, 2, 3, 4, 2, *two, *fibres, "-Density", 2.4)
        elif kind == "MEFI":
            ops.section("ElasticMembraneSection", 7, 3.0e4, 0.2, 0.2, 2.4)
            ops.element(kind, 1, 1, 2, 3, 4, 2, "-width", 0.5, 0.5, "-sec", 7, 7)
        else:  # SFI_MVLEM_3D, E_SFI_MVLEM_3D
            ops.element(kind, 1, 1, 2, 3, 4, 2, *two, "-mat", 4, 4, "-Density", 2.4)
    return make


# name -> (ndm, ndf, coords, builder, ground directions, fixed base nodes, total mass)
BEAM2 = (2, 3, LINE2)
BEAM3 = (3, 6, LINE3)
CASES = {}
for _k in ("elasticForceBeamColumn", "forceBeamColumnCBDI", "mixedBeamColumn"):
    CASES[_k + "2d"] = (*BEAM2, _beam(_k), (1, 2), (1,), 10.0)
    CASES[_k + "3d"] = (*BEAM3, _beam(_k), (1, 2, 3), (1,), 14.0)
CASES["forceBeamColumnThermal2d"] = (*BEAM2, _beam("forceBeamColumnThermal"), (1, 2), (1,), 10.0)
CASES["mixedBeamColumnAsym3d"] = (*BEAM3, _asym("mixedBeamColumnAsym"), (1, 2, 3), (1,), 14.0)
CASES["corotTruss2_2d"] = (2, 2, LINE2, _truss("CorotTruss2"), (1, 2), (1,), 10.0)
CASES["corotTruss2_3d"] = (3, 3, LINE3, _truss("CorotTruss2"), (1, 2, 3), (1,), 14.0)
CASES["CatenaryCable"] = (3, 3, LINE3, _cable, (1, 2, 3), (1,), 15.0)
CASES["TenNodeTetrahedron"] = (3, 3, TET10, _tet, (1, 2, 3), (1, 2, 3, 5, 6, 7), 0.4)
CASES["TriSurfaceLoad"] = (3, 3, TRI, _tri_surface, (1, 2, 3), (1,), 2.0 * math.sqrt(2.0))
for _k in ("MVLEM", "SFI_MVLEM", "E_SFI"):
    _mass = 2.4 * 1.0 * 0.2 * 3.0
    CASES[_k] = (2, 3, WALL2, _wall(_k), (1, 2), (1,), _mass)
for _k in ("MVLEM_3D", "SFI_MVLEM_3D", "E_SFI_MVLEM_3D"):
    CASES[_k] = (3, 6, WALL3, _wall(_k), (1, 2, 3), (1, 2), 2.4 * 1.0 * 0.2 * 1.5)
CASES["MEFI"] = (2, 3, PANEL2, _wall("MEFI"), (1, 2), (1, 2), None)  # section's own density

# The mass matrix of the two warping elements assumes 3 DOF per node while they have 4,
# so node j gets no mass in y. The ground load follows that matrix; no total is asserted
# and no history is run (their DOFs without stiffness make it singular).
WARPING = ("forceBeamColumnWarping", "elasticForceBeamColumnWarping")
for _k in WARPING:
    CASES[_k] = (2, 4, LINE2, _warping(_k), (1, 2), (1,), None)

ALL = [(name, d) for name, c in CASES.items() for d in c[4]]
# The asymmetric mixed beam did not get a history to run with either section.
NO_HISTORY = WARPING + ("mixedBeamColumnAsym3d",)
HISTORY = [(name, d) for name, d in ALL if name not in NO_HISTORY]
def model(name, fix_all=False, fix_base=True):
    ndm, ndf, coords, make, _dirs, base, _mass = CASES[name]
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", ndf)
    for i, x in enumerate(coords, 1):
        ops.node(i, *map(float, x))
    make(ndm)
    fixed = ops.getNodeTags() if fix_all else (base if fix_base else ())
    for n in fixed:
        ops.fix(n, *([1] * len(ops.nodeDisp(n))))


def linear_system():
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")


def mass_times_direction(name, d):
    """{node: M*r for ground direction d}, M the element's own matrix."""
    model(name, fix_base=False)
    linear_system()
    ops.integrator("GimmeMCK", 1.0, 0.0, 0.0)
    ops.algorithm("Linear")
    ops.analysis("Transient", "-noWarnings")
    ops.analyze(1, 0.0)  # massless DOFs make M singular; only the matrix is wanted
    flat = ops.printA("-ret")
    n = math.isqrt(len(flat))
    eq = {node: ops.nodeDOFs(node) for node in ops.getNodeTags()}
    ground = [q[d - 1] for q in eq.values() if d <= len(q)]
    return {node: [sum(flat[i * n + j] for j in ground) for i in q] for node, q in eq.items()}


def reactions(name, patterns):
    """Reactions of the all-fixed model, less those without any excitation."""
    out = []
    for active in ((), patterns):
        model(name, fix_all=True)
        ops.timeSeries("Constant", 1)
        for tag, (d, a) in enumerate(active, 1):
            ops.pattern("UniformExcitation", tag, d, "-accel", 1, "-fact", a)
        linear_system()
        ops.integrator("LoadControl", 1.0)
        ops.algorithm("Linear")
        ops.analysis("Static", "-noWarnings")
        ops.analyze(1)
        ops.reactions()
        out.append({n: list(ops.nodeReaction(n)) for n in ops.getNodeTags()})
    return {n: [b - a for a, b in zip(out[0][n], out[1][n])] for n in out[0]}


def flat(values):
    return [v for n in sorted(values) for v in values[n]]


@pytest.mark.parametrize("name,d", ALL)
def test_reactions_are_mass_times_ground_acceleration(name, d):
    expected = mass_times_direction(name, d)
    got = reactions(name, [(d, 1.0)])
    total = sum(v[d - 1] for v in got.values() if len(v) >= d)
    if CASES[name][6] is not None:
        assert total == pytest.approx(CASES[name][6], rel=1.0e-9)
    assert total > 0.0
    assert flat(got) == pytest.approx(flat(expected), rel=1.0e-9, abs=1.0e-9)


DT, STEPS = 0.01, 20


def ramp(t):
    return 0.05 * math.sin(2.0 * math.pi * 4.0 * t)


def history(name, d, loads=None):
    model(name)
    ops.timeSeries("Path", 1, "-dt", DT, "-values", *[ramp(i * DT) for i in range(STEPS + 2)])
    if loads is None:
        ops.pattern("UniformExcitation", 1, d, "-accel", 1)
    else:
        ops.pattern("Plain", 1, 1)
        for node, v in loads.items():
            if node not in CASES[name][5] and any(v):
                ops.load(node, *[-x for x in v])
    linear_system()
    if name.startswith("SFI_"):  # inexact tangent: one solve per step in both runs
        ops.algorithm("Linear")
    else:
        ops.test("NormDispIncr", 1.0e-13, 30)
        ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient", "-noWarnings")
    out = []
    for _ in range(STEPS):
        assert ops.analyze(1, DT) == 0
        out += [v for n in ops.getNodeTags() for v in ops.nodeDisp(n)]
    return out


@pytest.mark.parametrize("name,d", HISTORY)
def test_history_equals_nodal_loads_from_the_element_mass(name, d):
    loads = mass_times_direction(name, d)
    direct = history(name, d)
    nodal = history(name, d, loads)
    peak = max(map(abs, nodal))
    assert peak > 0.0
    assert direct == pytest.approx(nodal, abs=1.0e-6 * peak)


PAIRS = [(n, d) for n, d in ALL
         if n.startswith(("elasticForceBeamColumn", "forceBeamColumnCBDI",
                          "forceBeamColumnThermal", "mixedBeamColumn", "corotTruss2"))
         and n not in NO_HISTORY]


@pytest.mark.parametrize("name,d", PAIRS)
def test_history_matches_a_reference_element(name, d):
    ref = "ref_" + name
    if name.startswith("corotTruss2"):
        make = _truss("corotTruss")
    else:
        make = _beam("forceBeamColumn")
    CASES[ref] = (*CASES[name][:3], make, *CASES[name][4:])
    try:
        right = history(ref, d)
        got = history(name, d)
    finally:
        del CASES[ref]
    peak = max(map(abs, right))
    assert got == pytest.approx(right, abs=2.0e-3 * peak)


@pytest.mark.parametrize("name", list(CASES))
def test_two_patterns_add_up(name):
    a, b = CASES[name][4][0], CASES[name][4][1]
    one = flat(reactions(name, [(a, 1.0)]))
    two = flat(reactions(name, [(b, 1.0)]))
    both = flat(reactions(name, [(a, 1.0), (a, 2.0), (b, 1.0)]))
    assert both == pytest.approx([3.0 * x + y for x, y in zip(one, two)], abs=1.0e-9)


@pytest.mark.parametrize("name", list(CASES))
def test_removing_the_pattern_removes_the_load(name):
    d = CASES[name][4][0]
    model(name, fix_all=True)
    ops.timeSeries("Constant", 1)
    linear_system()
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Linear")
    ops.analysis("Static", "-noWarnings")

    def now():
        ops.analyze(1)
        ops.reactions()
        return [v for n in ops.getNodeTags() for v in ops.nodeReaction(n)]

    before = now()
    ops.pattern("UniformExcitation", 1, d, "-accel", 1)
    loaded = now()
    assert max(abs(x - y) for x, y in zip(loaded, before)) > 0.0
    again = now()
    assert again == pytest.approx(loaded, abs=1.0e-12), "the load must not accumulate over steps"
    ops.remove("loadPattern", 1)
    assert now() == pytest.approx(before, abs=1.0e-12)


def test_tri_surface_load_inertia_is_mass_times_acceleration():
    """A nodal load on a free TriSurfaceLoad node gives a = F/m. Its inertia term was
    -M*a (with the node number as the direction), so the mass acted as negative."""
    model("TriSurfaceLoad", fix_base=False)
    mass = CASES["TriSurfaceLoad"][6] / 3.0
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, 3.0 * mass, 0.0)
    ops.load(1, mass, 0.0, 0.0)
    ops.load(3, 0.0, 0.0, 2.0 * mass)
    linear_system()
    ops.test("NormDispIncr", 1.0e-12, 10)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient", "-noWarnings")
    for _ in range(3):
        assert ops.analyze(1, 0.01) == 0
    u = [ops.nodeDisp(1, 1), ops.nodeDisp(2, 2), ops.nodeDisp(3, 3)]
    assert u[0] > 0.0
    assert [v / u[0] for v in u] == pytest.approx([1.0, 3.0, 2.0])
    assert ops.nodeDisp(2, 1) == pytest.approx(0.0, abs=1.0e-12 * u[1])
