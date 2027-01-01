"""A section inside a section keeps its own numbers (#1752).

Every `SectionAggregator` kept its strains, forces, stiffness and flexibility in one static array,
and so did every `ParallelSection`. An aggregator inside an aggregator lost its bending stiffness:
most models stopped, some ran to the end with a wrong answer and `analyze` 0. `ParallelSection`
did not even have to be nested: all of them had the component codes and the deformations of the
last one.

Oracles: the stiffness put in, component by component; beam formulas; the sum over the five
Lobatto points for a bilinear section; central differences for the sensitivities; and one flat
aggregator with the same components in the same order, which must give the same bits.
"""
import os
import subprocess

import pytest
from _tcl_exe import tcl_exe
from _testbed import ops

pytestmark = [pytest.mark.zone_a]

EA, EI, EIY, GA, GAZ, GJ = 6.0e6, 4.5e4, 3.0e4, 2.0e6, 1.5e6, 2.5e4
K = {"P": EA, "Mz": EI, "My": EIY, "Vy": GA, "Vz": GAZ, "T": GJ}
TAG = {"P": 1, "Mz": 2, "My": 3, "Vy": 4, "Vz": 5, "T": 6}
L = 3.0
MY, B = 90.0, 0.03                                  # of the bilinear components: 0.002 of curvature

# The components from the inside out, one tuple per aggregator; a name in front is another section.
# T has nothing to do in the plane, it only makes one more level.
NESTS = {
    "2d-two": (2, (("P", "Mz"), ("Vy",))),
    "2d-three": (2, (("P",), ("Mz",), ("Vy",))),
    "2d-elastic": (2, ("Elastic", ("Vy",), ("T",))),
    "2d-fiber": (2, ("Fiber", ("Vy",), ("T",))),
    "3d-two": (3, (("P", "Mz", "My"), ("T",))),
    "3d-three": (3, (("P", "Mz"), ("My", "T"), ("Vy", "Vz"))),
    "3d-four": (3, (("P",), ("Mz", "My"), ("T",), ("Vy", "Vz"))),
    "3d-elastic": (3, ("Elastic", ("Vy",), ("Vz",))),
    "3d-fiber": (3, ("Fiber", ("Vy",), ("Vz",))),
}
ELEMENTS = ("forceBeamColumn", "dispBeamColumn")


def begin(ndm):
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", 3 * (ndm - 1))


def materials(bilinear=False, b=B, fy=MY):
    for name, tag in TAG.items():
        if bilinear and name in ("Mz", "My"):
            ops.uniaxialMaterial("Steel01", tag, fy * K[name] / EI, K[name], b)
        else:
            ops.uniaxialMaterial("Elastic", tag, K[name])


def base_section(kind, ndm, tag, bilinear):
    """An elastic section, or a fiber section that is not symmetric: P and Mz are coupled."""
    if kind == "Elastic":
        ops.section("Elastic", tag, 1.0, EA, EI, *((EIY, 1.0, GJ) if ndm == 3 else ()))
        return
    if bilinear:
        ops.uniaxialMaterial("Steel01", 20, 3.0e5, 2.0e8, B)
    else:
        ops.uniaxialMaterial("Elastic", 20, 2.0e8)
    ops.section("Fiber", tag, *(("-GJ", GJ) if ndm == 3 else ()))
    ops.patch("rect", 20, 8, 1 if ndm == 2 else 4, -0.15, -0.05, 0.15, 0.05)
    ops.fiber(0.2, 0.0, 0.004, 20)


def sections(name, flat, bilinear=False, **kw):
    """The section `name`, nested or in one aggregator; the tag of the outermost one."""
    ndm, levels = NESTS[name]
    levels = list(levels)
    materials(bilinear, **kw)
    tag, last = 100, None
    if isinstance(levels[0], str):
        base_section(levels[0], ndm, tag, bilinear)
        last, levels = tag, levels[1:]
    if flat:
        levels = [sum(levels, ())]
    for level in levels:
        tag += 1
        args = [x for c in level for x in (TAG[c], c)]
        ops.section("Aggregator", tag, *args, *(("-section", last) if last else ()))
        last = tag
    return last


def at_a_point(section, tag=1, nodes=(1, 2)):
    ops.element("zeroLengthSection", tag, *nodes, section)


def response(what, tag=1):
    return ops.eleResponse(tag, "section", what)


def two_nodes_in_one_place(ndm):
    begin(ndm)
    ops.node(1, *([0.0] * ndm))
    ops.node(2, *([0.0] * ndm))
    ops.fix(1, *([1] * (3 * (ndm - 1))))


def cantilever(name, flat, element, rule="Lobatto", **kw):
    ndm, _ = NESTS[name]
    begin(ndm)
    ops.node(1, *([0.0] * ndm))
    ops.node(2, L, *([0.0] * (ndm - 1)))
    ops.fix(1, *([1] * (3 * (ndm - 1))))
    ops.geomTransf("Linear", 1, *((0.0, 0.0, 1.0) if ndm == 3 else ()))
    ops.beamIntegration(rule, 1, sections(name, flat, **kw), 5)
    ops.element(element, 1, 1, 2, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    return ndm


def static(integrator, algorithm=("Newton",), tol=1.0e-9, iters=50, handler="Plain"):
    ops.constraints(handler)
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", tol, iters)
    ops.algorithm(*algorithm)
    ops.integrator(*integrator)
    ops.analysis("Static", "-noWarnings")


def state(ndm):
    """Everything the two forms of one model have in common."""
    dofs = range(1, 3 * (ndm - 1) + 1)
    out = [ops.nodeDisp(2, d) for d in dofs] + list(ops.eleForce(1))
    for i in "1", "3", "5":
        for what in "deformation", "force", "stiffness", "flexibility":
            out += ops.eleResponse(1, "section", i, what)
    return out


# ---------------------------------------------------------------- the section itself
@pytest.mark.parametrize("name", [n for n, (_, lev) in NESTS.items() if not isinstance(lev[0], str)])
def test_stiffness_and_flexibility_are_those_of_the_components(name):
    ndm, levels = NESTS[name]
    two_nodes_in_one_place(ndm)
    at_a_point(sections(name, flat=False))
    want = [K[c] for level in levels for c in level]
    n = len(want)
    k, f = response("stiffness"), response("flexibility")
    for i in range(n):
        for j in range(n):
            assert k[i * n + j] == (want[i] if i == j else 0.0), (i, j)
            assert f[i * n + j] == (1.0 / want[i] if i == j else 0.0), (i, j)


@pytest.mark.parametrize("name", NESTS)
def test_same_section_as_one_flat_aggregator(name):
    ndm, _ = NESTS[name]
    got = []
    for flat in True, False:
        two_nodes_in_one_place(ndm)
        at_a_point(sections(name, flat))
        got.append([response(what) for what in ("code", "stiffness", "flexibility")])
    assert got[0] == got[1]
    assert any(v != 0.0 for v in got[0][1])


# ---------------------------------------------------------------- members, elastic
@pytest.mark.parametrize("algorithm", [("Newton",), ("Newton", "-initial")], ids=["tangent", "initial"])
@pytest.mark.parametrize("element", ELEMENTS)
@pytest.mark.parametrize("name", ["2d-two", "2d-three", "3d-two", "3d-three", "3d-four"])
def test_elastic_cantilever(name, element, algorithm):
    ndm, levels = NESTS[name]
    cantilever(name, False, element)
    has = {c for level in levels for c in level}
    n, v, w, t = 300.0, 10.0, 7.0, 4.0
    ops.load(2, *((n, v, 0.0) if ndm == 2 else (n, v, w, t, 0.0, 0.0)))
    static(("LoadControl", 1.0), algorithm)
    assert ops.analyze(1) == 0
    # forceBeamColumn takes the shear flexibility, dispBeamColumn does not
    shear = {c: (L / K[c] if c in has and element == "forceBeamColumn" else 0.0) for c in ("Vy", "Vz")}
    assert ops.nodeDisp(2, 1) == pytest.approx(n * L / EA, rel=1e-9)
    assert ops.nodeDisp(2, 2) == pytest.approx(v * (L ** 3 / 3 / EI + shear["Vy"]), rel=1e-9)
    if ndm == 3:
        assert ops.nodeDisp(2, 3) == pytest.approx(w * (L ** 3 / 3 / EIY + shear["Vz"]), rel=1e-9)
        assert ops.nodeDisp(2, 4) == pytest.approx(t * L / GJ, rel=1e-9)
    assert ops.testIter() <= 2


@pytest.mark.parametrize("name", ["2d-two", "2d-three"])
def test_prescribed_tip_displacement(name):
    """Before #1697 this ended with `analyze` 0 and no force in the member."""
    cantilever(name, False, "forceBeamColumn")
    ops.sp(2, 1, 0.01)
    ops.sp(2, 2, 0.02)
    static(("LoadControl", 0.25), handler="Transformation")
    for step in range(1, 5):
        assert ops.analyze(1) == 0
        force = ops.eleForce(1)
        assert force[3] == pytest.approx(0.0025 * step * EA / L, rel=1e-9)
        assert force[4] == pytest.approx(0.005 * step / (L ** 3 / 3 / EI + L / GA), rel=1e-9)
        assert force[2] == pytest.approx(-force[4] * L, rel=1e-9)


@pytest.mark.parametrize("name", ["2d-two", "2d-three"])
def test_the_silent_one(name):
    """It ended with `analyze` 0 and a tip displacement 45,000 times too large."""
    cantilever(name, False, "elasticForceBeamColumn")
    ops.load(2, 0.0, 10.0, 0.0)
    static(("LoadControl", 1.0), ("KrylovNewton",), tol=1.0e-6)
    assert ops.analyze(1) == 0
    assert ops.nodeDisp(2, 2) == pytest.approx(10.0 * (L ** 3 / 3 / EI + L / GA), rel=1e-9)


# ---------------------------------------------------------------- members, nonlinear
LOBATTO = ((0.0, 0.05), (0.5 - (3 / 28) ** 0.5, 49 / 180), (0.5, 16 / 45), (0.5 + (3 / 28) ** 0.5, 49 / 180),
           (1.0, 0.05))


@pytest.mark.parametrize("name", ["2d-two", "2d-three", "3d-two", "3d-three"])
def test_bilinear_cantilever_against_my_own_sum(name):
    """Force control: the moments are known, so the tip is a sum over the five points."""
    ndm, levels = NESTS[name]
    cantilever(name, False, "forceBeamColumn", bilinear=True)
    ops.load(2, 0.0, 1.0, *([0.0] * (3 * (ndm - 1) - 2)))
    static(("LoadControl", 3.0), tol=1.0e-8)
    shear = L / GA if any("Vy" in level for level in levels) else 0.0
    for step in range(1, 21):
        assert ops.analyze(1) == 0
        p = 3.0 * step
        tip = p * shear
        for x, weight in LOBATTO:
            m = p * L * (1 - x)
            curvature = m / EI if m <= MY else MY / EI + (m - MY) / (B * EI)
            tip += weight * L * curvature * L * (1 - x)
        assert ops.nodeDisp(2, 2) == pytest.approx(tip, rel=1e-7), step
    assert p * L > 1.9 * MY


def cyclic(name, flat, element, steps=((20, 1), (40, -1), (30, 1))):
    ndm = cantilever(name, flat, element, bilinear=True)
    ops.load(2, 0.0, 1.0, *((0.4, 0.1, 0.0, 0.0) if ndm == 3 else (0.0,)))
    static(("DisplacementControl", 2, 2, 0.0025), tol=1.0e-8)
    out = []
    for n, sign in steps:
        ops.integrator("DisplacementControl", 2, 2, 0.0025 * sign)
        for _ in range(n):
            out.append((ops.analyze(1), ops.testIter(), state(ndm)))
    return out


@pytest.mark.parametrize("element", ELEMENTS)
@pytest.mark.parametrize("name", NESTS)
def test_cyclic_cantilever_same_bits_as_flat(name, element):
    flat, nested = (cyclic(name, f, element) for f in (True, False))
    assert all(rc == 0 for rc, _, _ in flat)
    assert nested == flat


# ---------------------------------------------------------------- database
@pytest.mark.parametrize("element", ELEMENTS)
@pytest.mark.parametrize("name", ["2d-two", "2d-fiber", "3d-three", "3d-fiber"])
def test_restore_in_a_new_model(name, element, tmp_path):
    """Saved in the plastic range; a new domain goes on as the old one did."""
    def go_on(n, sign):
        out = []
        ops.integrator("DisplacementControl", 2, 2, 0.0025 * sign)
        for _ in range(n):
            out.append((ops.analyze(1), state(ndm)))
        return out

    ndm = cantilever(name, False, element, bilinear=True)
    ops.load(2, 0.0, 1.0, *((0.4, 0.1, 0.0, 0.0) if ndm == 3 else (0.0,)))
    static(("DisplacementControl", 2, 2, 0.0025), tol=1.0e-8)
    go_on(20, 1)
    ops.database("File", str(tmp_path / "db"))
    ops.save(1)
    want = go_on(20, -1)
    ops.wipe()
    begin(ndm)
    ops.database("File", str(tmp_path / "db"))
    ops.restore(1)
    static(("DisplacementControl", 2, 2, -0.0025), tol=1.0e-8)
    got = go_on(20, -1)
    assert all(rc == 0 for rc, _ in want + got)
    for (_, a), (_, b) in zip(want, got):
        assert b == pytest.approx(a, rel=1e-7, abs=1e-9)
    ops.wipe()


# ---------------------------------------------------------------- sensitivities
def tip_and_gradient(name, element, parameter, fy, flat=False, steps=12):
    ndm = cantilever(name, flat, element, bilinear=True, fy=fy)
    ops.load(2, 0.0, 1.0, *([0.0] * (3 * (ndm - 1) - 2)))
    ops.parameter(1, "element", 1, parameter)
    static(("LoadControl", 4.0), tol=1.0e-9)
    ops.sensitivityAlgorithm("-computeAtEachStep")
    out = []
    for _ in range(steps):
        assert ops.analyze(1) == 0
        out.append((ops.nodeDisp(2, 2), ops.sensNodeDisp(2, 2, 1)))
    return out


@pytest.mark.parametrize("element", ELEMENTS)
@pytest.mark.parametrize("name", ["2d-two", "2d-three", "3d-two", "3d-three"])
def test_gradient_of_the_tip(name, element):
    """DDM for Fy of the bending component, which is in an inner aggregator."""
    h = MY * 1.0e-5
    ddm = tip_and_gradient(name, element, "Fy", MY)
    up, down = (tip_and_gradient(name, element, "Fy", MY + s * h) for s in (1, -1))
    for (_, g), (u, _), (d, _) in zip(ddm, up, down):
        assert g == pytest.approx((u - d) / (2 * h), rel=1e-4, abs=1e-9)
    assert abs(ddm[-1][1]) > 1.0e-4
    assert ddm == tip_and_gradient(name, element, "Fy", MY, flat=True)


@pytest.mark.parametrize("element", ELEMENTS)
def test_elastic_gradient_closed_form(element):
    cantilever("2d-two", False, element)
    p = 10.0
    ops.load(2, 0.0, p, 0.0)
    ops.parameter(1, "element", 1, "E")             # of all components at once
    static(("LoadControl", 1.0))
    ops.sensitivityAlgorithm("-computeAtEachStep")
    assert ops.analyze(1) == 0
    want = -p * L ** 3 / 3 / EI ** 2 - (p * L / GA ** 2 if element == "forceBeamColumn" else 0.0)
    assert ops.sensNodeDisp(2, 2, 1) == pytest.approx(want, rel=1e-8)


# ---------------------------------------------------------------- more than one section in a model
def test_a_component_is_found_in_its_own_section():
    """The codes were shared too: 'material Vy' went by those of the section asked last."""
    two_nodes_in_one_place(3)
    materials()
    ops.section("Aggregator", 1, TAG["P"], "P", TAG["Vy"], "Vy", TAG["T"], "T")
    ops.section("Aggregator", 2, TAG["T"], "T", TAG["Vz"], "Vz", TAG["P"], "P")
    for e in 1, 2:
        at_a_point(e, tag=e)
    for e, code in ((1, "Vy"), (2, "Vz"), (1, "P"), (2, "P"), (1, "T"), (2, "T")):
        assert ops.eleResponse(e, "section", "material", code, "tangent") == [K[code]]


def test_threads_give_the_same_bits():
    """The section does not declare itself safe for threads, and no thread reads another's numbers."""
    def frame(threads):
        begin(2)
        section = sections("2d-three", flat=False, bilinear=True)
        ops.geomTransf("Linear", 1)
        ops.beamIntegration("Lobatto", 1, section, 5)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        for i in range(1, 121):
            ops.node(i, 0.0, float(i))
            ops.node(1000 + i, L, float(i))
            ops.fix(i, 1, 1, 1)
            ops.element(("forceBeamColumn", "LadrunoDispBeamColumn", "LadrunoForceBeamColumn")[i % 3], i, i, 1000 + i, 1, 1)
            ops.load(1000 + i, 0.0, 20.0 + 0.2 * i, 0.0)
        ops.ladrunoThreads(threads)
        static(("LoadControl", 0.1), tol=1.0e-7)
        rc = [ops.analyze(1) for _ in range(10)]
        return rc, [ops.nodeDisp(1000 + i, 2) for i in range(1, 121)]

    try:
        one, four = frame(1), frame(4)
    finally:
        ops.ladrunoThreads(1)
    assert one[0] == [0] * 10
    assert four == one


# ---------------------------------------------------------------- ParallelSection
def square(values):
    n = len(values)
    return [values[i] if i == j else 0.0 for i in range(n) for j in range(n)]


def test_parallel_sections_keep_their_own_codes_and_deformations():
    """No nesting: three ParallelSections with different components in one model."""
    begin(2)
    materials()
    ops.section("Aggregator", 1, TAG["P"], "P", TAG["Mz"], "Mz")
    ops.section("Aggregator", 2, TAG["Vy"], "Vy", TAG["P"], "P")
    ops.section("Aggregator", 3, TAG["Mz"], "Mz")
    ops.section("Parallel", 11, 1, 1)
    ops.section("Parallel", 12, 1, 2)
    ops.section("Parallel", 13, 3, 3, 3)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    want = {1: (2 * EA, 2 * EI), 2: (2 * EA, EI, GA), 3: (3 * EI,)}
    load = {1: (30.0, 5.0), 2: (40.0, 6.0, 9.0), 3: (7.0,)}
    for e in want:
        ops.node(2 * e, 0.0, 0.0)
        ops.node(2 * e + 1, 0.0, 0.0)
        ops.fix(2 * e, 1, 1, 1)
        ops.fix(2 * e + 1, *((0, 1, 0), (0, 0, 0), (1, 1, 0))[e - 1])
        at_a_point(10 + e, e, (2 * e, 2 * e + 1))
        ops.load(2 * e + 1, *((30.0, 0.0, 5.0), (40.0, 9.0, 6.0), (0.0, 0.0, 7.0))[e - 1])
    static(("LoadControl", 1.0))
    assert ops.analyze(1) == 0
    for e, k in want.items():
        assert list(response("code", e)) == [[2, 1], [2, 1, 3], [1]][e - 1]      # P, Mz, Vy
        assert list(response("stiffness", e)) == pytest.approx(square(k), rel=1e-12)
        assert list(response("force", e)) == pytest.approx(load[e], rel=1e-9)
        assert list(response("deformation", e)) == pytest.approx([f / s for f, s in zip(load[e], k)], rel=1e-9)


@pytest.mark.parametrize("element", ELEMENTS)
def test_parallel_and_aggregator_inside_each_other(element):
    """Aggregator around Parallel around Parallel around Aggregator."""
    begin(2)
    materials()
    ops.section("Aggregator", 1, TAG["P"], "P", TAG["Mz"], "Mz")
    ops.section("Parallel", 2, 1, 1)
    ops.section("Parallel", 3, 2, 1)
    ops.section("Aggregator", 4, TAG["Vy"], "Vy", "-section", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.geomTransf("Linear", 1)
    ops.beamIntegration("Lobatto", 1, 4, 5)
    ops.element(element, 1, 1, 2, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 300.0, 10.0, 0.0)
    static(("LoadControl", 1.0))
    assert ops.analyze(1) == 0
    assert list(ops.eleResponse(1, "section", "2", "stiffness")) == pytest.approx(square((3 * EA, 3 * EI, GA)), rel=1e-12)
    shear = L / GA if element == "forceBeamColumn" else 0.0
    assert ops.nodeDisp(2, 1) == pytest.approx(300.0 * L / 3 / EA, rel=1e-9)
    assert ops.nodeDisp(2, 2) == pytest.approx(10.0 * (L ** 3 / 9 / EI + shear), rel=1e-9)


@pytest.mark.parametrize("new_domain", [False, True], ids=["same-domain", "new-domain"])
def test_parallel_restore(new_domain, tmp_path):
    """The five sections come back with five deformations, not with those of the last one."""
    def strains():
        return [ops.eleResponse(1, "section", i, "deformation") for i in "12345"]

    begin(2)
    materials(bilinear=True)
    ops.section("Aggregator", 1, TAG["P"], "P", TAG["Mz"], "Mz")
    ops.section("Aggregator", 2, TAG["Vy"], "Vy", TAG["Mz"], "Mz")
    ops.section("Parallel", 3, 1, 2)
    ops.section("Parallel", 4, 3, 1)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.geomTransf("Linear", 1)
    ops.beamIntegration("Lobatto", 1, 4, 5)
    ops.element("forceBeamColumn", 1, 1, 2, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, 1.0, 0.0)
    static(("LoadControl", 10.0), tol=1.0e-8)
    assert ops.analyze(12) == 0
    want = strains()
    # three bilinear springs side by side; the moment at section i is known from statics
    for (x, _), (_, curvature, _) in zip(LOBATTO, want):
        m = 120.0 * L * (1 - x) / 3
        assert curvature == pytest.approx(m / EI if m <= MY else MY / EI + (m - MY) / (B * EI), rel=1e-7, abs=1e-12)
    ops.database("File", str(tmp_path / "db"))
    ops.save(1)
    if new_domain:
        ops.wipe()
        begin(2)
        ops.database("File", str(tmp_path / "db"))
    else:
        assert ops.analyze(2) == 0
    ops.restore(1)
    for got, was in zip(strains(), want):
        assert got == pytest.approx(was, rel=1e-9, abs=1e-15)
    ops.wipe()


# ---------------------------------------------------------------- classic Tcl
TCL = f"""
model basic -ndm 2 -ndf 3
node 1 0. 0.; node 2 {L} 0.; fix 1 1 1 1
uniaxialMaterial Elastic 1 {EA}; uniaxialMaterial Elastic 2 {EI}; uniaxialMaterial Elastic 4 {GA}
section Aggregator 1 1 P 2 Mz
section Aggregator 2 4 Vy -section 1
geomTransf Linear 1
element forceBeamColumn 1 1 2 1 "Lobatto 2 5"
timeSeries Linear 1
pattern Plain 1 1 {{ load 2 0. 10. 0. }}
constraints Plain; numberer Plain; system FullGeneral; test NormUnbalance 1e-9 20; algorithm Newton
integrator LoadControl 1.; analysis Static
puts "RESULT [analyze 1] [nodeDisp 2 2]"
"""


def test_classic_tcl(tmp_path):
    exe = tcl_exe()
    if exe is None:
        pytest.skip("classic Tcl program not built")
    script = tmp_path / "nested.tcl"
    script.write_text(TCL)
    run = subprocess.run([exe, str(script)], capture_output=True, text=True, timeout=120, env=dict(os.environ),
                         cwd=tmp_path, check=False)
    lines = [x for x in (run.stdout + run.stderr).splitlines() if x.startswith("RESULT")]
    assert lines, run.stdout + run.stderr
    _, rc, tip = lines[0].split()
    assert int(rc) == 0
    assert float(tip) == pytest.approx(10.0 * (L ** 3 / 3 / EI + L / GA), rel=1e-5)
