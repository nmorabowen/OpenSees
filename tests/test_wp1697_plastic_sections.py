"""forceBeamColumn with sections that have no stiffness left (#1697).

Once every fibre of a section is on its plateau the section stiffness is singular, and what
getSectionFlexibility returned then was the stiffness itself, or noise. The element took such a
section for a rigid one: a pushover went on beyond the plastic moment with `analyze` 0. Now the
section is soft, so the element finds the state on the plateau, and where there is none it fails.

Oracle, by hand: the plastic moment of a rectangle, Mp (1 - n^2) with an axial force n = N/Np;
statics for the section forces; elastic unloading for what is left afterwards. Every accepted
state is checked for the three things it has to satisfy: the sections carry the forces of the
member, their deformations add up to those of the nodes, and the free nodes are in balance.
"""
import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

H, E, FY, DEPTH, WIDTH, LAYERS = 3.0, 2.0e8, 3.0e5, 0.3, 0.1, 10
NP = FY * DEPTH * WIDTH
MP = FY * WIDTH * DEPTH ** 2 / 4
EI = E * WIDTH * DEPTH ** 3 / 12 * (1 - 1 / LAYERS ** 2)       # of the layers, not of the rectangle
STEELS = ("ElasticPP", "Steel01")


def steel(kind, tag=1, b=0.0):
    if kind == "ElasticPP":
        ops.uniaxialMaterial("ElasticPP", tag, E, FY / E)
    else:
        ops.uniaxialMaterial("Steel01", tag, FY, E, b)


def begin(ndm):
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", 3 * (ndm - 1))


def rectangle(ndm, kind, hardening_flanges=False):
    steel(kind)
    ops.section("Fiber", 1, *(("-GJ", 1.0e5) if ndm == 3 else ()))
    across = 1 if ndm == 2 else 2
    if not hardening_flanges:
        ops.patch("rect", 1, LAYERS, across, -DEPTH / 2, -WIDTH / 2, DEPTH / 2, WIDTH / 2)
        return
    steel("Steel01", 2, 0.02)
    flange = DEPTH / 2 - DEPTH / LAYERS
    ops.patch("rect", 1, LAYERS - 2, across, -flange, -WIDTH / 2, flange, WIDTH / 2)
    ops.patch("rect", 2, 1, across, -DEPTH / 2, -WIDTH / 2, -flange, WIDTH / 2)
    ops.patch("rect", 2, 1, across, flange, -WIDTH / 2, DEPTH / 2, WIDTH / 2)


def member(ndm, rule="Lobatto", far=None, points=5):
    """Along x; end 2 may move in the plane x-y, or `far` says what is fixed there."""
    ops.node(1, *([0.0] * ndm))
    ops.node(2, H, *([0.0] * (ndm - 1)))
    ops.fix(1, *([1] * (3 * (ndm - 1))))
    far = far or (0, 0, 0)
    fixed = far if ndm == 2 else (far[0], far[1], 1, 1, 1, far[2])
    if any(fixed):
        ops.fix(2, *fixed)
    ops.geomTransf("Linear", 1, *((0.0, 0.0, 1.0) if ndm == 3 else ()))
    ops.beamIntegration(rule, 1, 1, points)
    ops.element("forceBeamColumn", 1, 1, 2, 1, 1)


def analysis(algorithm="Newton", tol=1e-6):
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.test("NormUnbalance", tol, 40)
    ops.algorithm(algorithm)
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static", "-noWarnings")


def nodal_load(ndm, fx=0.0, fy=0.0, mz=0.0):
    ops.load(2, *((fx, fy, mz) if ndm == 2 else (fx, fy, 0.0, 0.0, 0.0, mz)))


def element_errors(tag, length, moment, force, span=0.0):
    """Section forces against the member, over moment and force; section deformations against the nodes."""
    q, v = ops.eleResponse(tag, "basicForce"), ops.eleResponse(tag, "basicDeformation")
    xi = [x / length for x in ops.sectionLocation(tag)]
    weights = ops.sectionWeight(tag)
    forces = [ops.eleResponse(tag, "section", i + 1, "force") for i in range(len(xi))]
    strains = [ops.eleResponse(tag, "section", i + 1, "deformation") for i in range(len(xi))]
    balance = max(max(abs(f[0] - q[0]) / force,
                      abs(f[1] - ((x - 1) * q[1] + x * q[2] + span * x * (1 - x) / 2)) / moment)
                  for f, x in zip(forces, xi))
    fit = [sum(w * e[0] for w, e in zip(weights, strains)) - v[0]]
    fit += [sum(w * (x - a) * e[1] for w, x, e in zip(weights, xi, strains)) - v[i] for i, a in ((1, 1), (2, 0))]
    return balance, max(map(abs, fit)) / (max(map(abs, v[:3])) + 1e-6)


def check(ndm, span=0.0):
    balance, fit = element_errors(1, H, MP, NP, span)
    assert balance < 1e-4, ("the sections do not carry the forces of the member", balance)
    assert fit < 1e-3, ("the sections do not deform with the nodes", fit)


def base_moment():
    return abs(ops.eleResponse(1, "section", 1, "force")[1])


def tip():
    return ops.nodeDisp(2, 2)


def push(ndm, by, steps):
    """Displacement control at the tip; each step has to converge to a right state."""
    ops.integrator("DisplacementControl", 2, 2, by / steps)
    for _ in range(steps):
        assert ops.analyze(1) == 0
        check(ndm)
        assert base_moment() <= MP * (1 + 1e-6)


def advance(dof, by, right):
    """One step of node 2, cut in 4, 16 and 64 when it fails; `right` judges each accepted state."""
    left = 1.0
    for cut in (1, 4, 16, 64):
        ops.integrator("DisplacementControl", 2, dof, by / cut)
        while left > 1e-9 and ops.analyze(1) == 0:
            left -= 1.0 / cut
            right()
        if left <= 1e-9:
            return True
    return False


# ------------------------------------------------------------------------------ nodal loads
@pytest.mark.parametrize("ndm", (2, 3))
@pytest.mark.parametrize("kind", STEELS)
@pytest.mark.parametrize("rule", ("Lobatto", "Legendre"))
@pytest.mark.parametrize("steps", (4, 40))
def test_a_pushover_ends_on_the_plastic_moment(ndm, kind, rule, steps):
    begin(ndm)
    rectangle(ndm, kind)
    member(ndm, rule)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    nodal_load(ndm, fy=1.0)
    analysis()
    push(ndm, 0.1 * H, steps)
    first = 1.0 - ops.sectionLocation(1)[0] / H                 # the first section, as a part of H
    assert ops.getLoadFactor(1) * H * first == pytest.approx(MP, rel=1e-6)

    # from the plateau the member unloads elastically: this much takes the load away
    push(ndm, -ops.getLoadFactor(1) * H ** 3 / (3 * EI), 1)
    assert abs(ops.getLoadFactor(1)) * H < 1e-4 * MP
    push(ndm, -0.2 * H, 2 * steps)
    assert ops.getLoadFactor(1) * H * first == pytest.approx(-MP, rel=1e-6)


@pytest.mark.parametrize("ndm", (2, 3))
@pytest.mark.parametrize("kind", STEELS)
def test_the_axial_force_takes_its_part_of_the_plastic_moment(ndm, kind):
    begin(ndm)
    rectangle(ndm, kind)
    member(ndm)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    nodal_load(ndm, fx=-0.2 * NP)
    analysis()
    assert ops.analyze(1) == 0
    ops.loadConst("-time", 0.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    nodal_load(ndm, fy=1.0)
    push(ndm, 0.06 * H, 30)
    assert ops.getLoadFactor(2) * H == pytest.approx(MP * (1 - 0.2 ** 2), rel=1e-6)


@pytest.mark.parametrize("ndm", (2, 3))
@pytest.mark.parametrize("kind", STEELS)
@pytest.mark.parametrize("algorithm", ("Newton", "KrylovNewton"))
def test_a_load_beyond_the_plastic_moment_fails_openly(ndm, kind, algorithm):
    begin(ndm)
    rectangle(ndm, kind)
    member(ndm)
    ops.timeSeries("Path", 1, "-time", 0.0, 1.0, 2.0, "-values", 0.0, 0.9, 1.1)
    ops.pattern("Plain", 1, 1)
    nodal_load(ndm, fy=MP / H)
    analysis(algorithm)
    assert ops.analyze(1) == 0
    check(ndm)
    before = tip()
    assert ops.analyze(1) != 0                                 # no state carries 1.1 Mp
    assert tip() == before
    ops.integrator("LoadControl", 0.25)                        # 0.95 Mp is there
    assert ops.analyze(1) == 0
    check(ndm)
    assert base_moment() == pytest.approx(0.95 * MP, rel=1e-6)


@pytest.mark.parametrize("ndm", (2, 3))
@pytest.mark.parametrize("section", ("fibres", "hinge law"))
@pytest.mark.parametrize("rule", ("Lobatto", "Legendre"))
@pytest.mark.parametrize("factor", (1.2, 2.0))
def test_an_unbounded_rotation_does_not_hide_the_unbalance(ndm, section, rule, factor):
    """KrylovNewton runs to rotations of 1e16, where the energy of the section forces has no meaning."""
    for steps in (1, 2, 3, 5):
        begin(ndm)
        if section == "fibres":
            rectangle(ndm, "ElasticPP")
        else:
            ops.uniaxialMaterial("Steel01", 1, MP, EI, 0.0)
            ops.uniaxialMaterial("Elastic", 2, E * WIDTH * DEPTH)
            ops.uniaxialMaterial("Elastic", 3, EI)
            ops.section("Aggregator", 1, 2, "P", 1, "Mz", *((3, "My", 3, "T") if ndm == 3 else ()))
        member(ndm, rule, far=(0, 1, 0))
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        nodal_load(ndm, mz=factor * MP)
        analysis("KrylovNewton")
        ops.integrator("LoadControl", 1.0 / steps)
        done = 0
        while done < steps and ops.analyze(1) == 0:
            done += 1
            check(ndm)
        assert done < steps                                    # the last section, 5 % from the end at most, is beyond Mp


@pytest.mark.parametrize("ndm", (2, 3))
@pytest.mark.parametrize("steps", (4, 40))
def test_fibres_that_harden_carry_on(ndm, steps):
    """Only the flanges harden: the moment rises beyond that of the perfectly plastic section."""
    begin(ndm)
    rectangle(ndm, "ElasticPP", hardening_flanges=True)
    member(ndm)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    nodal_load(ndm, fy=1.0)
    analysis()
    ops.integrator("DisplacementControl", 2, 2, 0.1 * H / steps)
    for _ in range(steps):
        assert ops.analyze(1) == 0
        check(ndm)
    assert base_moment() > 1.1 * MP


# ------------------------------------------------------------------------------ a component without any stiffness
DEAD_2D = (("T",), ("My", "T"), ("Vz",))


def pushed(ndm, section, dead=()):
    """A cantilever pushed at its tip; `dead` are components of the section with an Elastic of E = 0."""
    begin(ndm)
    ops.uniaxialMaterial("Elastic", 5, 0.0)
    extra = [x for code in dead for x in (5, code)]
    if section == "hinge law":
        ops.uniaxialMaterial("Steel01", 1, MP, EI, 0.0)
        ops.uniaxialMaterial("Elastic", 2, E * WIDTH * DEPTH)
        ops.uniaxialMaterial("Elastic", 3, EI)
        ops.section("Aggregator", 1, 2, "P", 1, "Mz", *((3, "My") if ndm == 3 else ()), *extra)
    else:
        steel("Steel01" if section == "hardening fibres" else "ElasticPP", b=0.02)
        ops.section("Fiber", 2 if dead else 1, *(("-GJ", 1.0e5) if ndm == 3 else ()))
        ops.patch("rect", 1, LAYERS, 1 if ndm == 2 else 2, -DEPTH / 2, -WIDTH / 2, DEPTH / 2, WIDTH / 2)
        if dead:
            ops.section("Aggregator", 1, *extra, "-section", 2)
    member(ndm)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    nodal_load(ndm, fy=1.0)
    analysis()


def moments(turns, steps=20):
    """Base moment by statics after each step to the drifts `turns`."""
    history, position = [], 0.0
    for turn in turns:
        ops.integrator("DisplacementControl", 2, 2, (turn - position) * H / steps)
        position = turn
        for _ in range(steps):
            assert ops.analyze(1) == 0
            check(2)                                            # the plane of bending, also in 3-D
            history.append(ops.getLoadFactor(1) * H)
    return history


@pytest.mark.parametrize("ndm, section, dead", [(2, section, dead) for section in ("fibres", "hinge law") for dead in DEAD_2D]
                         + [(3, "hinge law", ("T",))])
@pytest.mark.parametrize("turns", ((0.04,), (0.04, -0.04, 0.04)), ids=("once", "cyclic"))
def test_a_component_without_stiffness_does_not_hide_the_plateau(ndm, section, dead, turns):
    """E = 0 leaves a zero row in the initial stiffness too, so that alone cannot make the section soft."""
    pushed(ndm, section, dead)
    history = moments(turns)
    for k, turn in enumerate(turns, 1):
        assert history[20 * k - 1] == pytest.approx(MP if turn > 0 else -MP, rel=1e-6)


def test_fibres_in_space_without_shear_stiffness_stay_in_balance():
    """Vz belongs to the member here, so round-off in its force can stop the run. What is accepted has to be right."""
    pushed(3, "fibres", ("Vz",))
    largest = 0.0

    def right():
        nonlocal largest
        check(3)
        largest = max(largest, ops.getLoadFactor(1) * H)

    for _ in range(20):
        if not advance(2, 0.002 * H, right):
            break
    assert 0.9 * MP < largest <= MP * (1 + 1e-6)


@pytest.mark.parametrize("dead", DEAD_2D)
def test_a_component_without_stiffness_leaves_hardening_fibres_alone(dead):
    turns = (0.04, -0.04)
    pushed(2, "hardening fibres")
    alone = moments(turns)
    pushed(2, "hardening fibres", dead)
    assert moments(turns) == pytest.approx(alone, rel=1e-9)


# ------------------------------------------------------------------------------ member loads
@pytest.mark.parametrize("ndm", (2, 3))
@pytest.mark.parametrize("kind", STEELS)
def test_a_clamped_member_carries_its_load_up_to_the_mechanism(ndm, kind):
    """No node of the member moves. The mechanism needs w = 16 Mp / L^2; before it the ends stay on Mp."""
    begin(ndm)
    rectangle(ndm, kind)
    member(ndm, far=(1, 1, 1))
    ndf = 3 * (ndm - 1)
    ops.node(9, *([5.0] * ndm))
    ops.node(10, *([5.0] * ndm))
    ops.fix(9, 0, *([1] * (ndf - 1)))
    ops.fix(10, *([1] * ndf))
    ops.uniaxialMaterial("Elastic", 9, 100.0)
    ops.element("zeroLength", 9, 9, 10, "-mat", 9, "-dir", 1)
    w = 16 * MP / H ** 2
    levels = (0.5, 0.97, 0.0, 1.1)
    ops.timeSeries("Path", 1, "-time", *map(float, range(5)), "-values", 0.0, *levels)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", -w, *((0.0,) if ndm == 3 else ()))
    analysis()
    ends = []
    for level in levels[:3]:
        assert ops.analyze(1) == 0
        check(ndm, span=level * w * H ** 2)
        ends.append(abs(ops.eleResponse(1, "section", 1, "force")[1]))
    assert ends[0] == pytest.approx(0.5 * w * H ** 2 / 12, rel=1e-3)
    assert ends[1] == pytest.approx(MP, rel=5e-3)
    assert ends[2] == pytest.approx(0.97 * w * H ** 2 / 12 - ends[1], rel=1e-3)
    assert ops.analyze(1) != 0                                 # beyond the mechanism there is no state


def propped_rotation(ndm, fy, gradient=False):
    """End rotation of a propped cantilever, and its derivative by DDM, with a full hinge at the support."""
    begin(ndm)
    ops.uniaxialMaterial("Steel01", 1, fy, E, 0.0)
    ops.section("Fiber", 1, *(("-GJ", 1.0e5) if ndm == 3 else ()))
    ops.patch("rect", 1, 4, 1 if ndm == 2 else 2, -DEPTH / 2, -WIDTH / 2, DEPTH / 2, WIDTH / 2)
    member(ndm, far=(0, 1, 0))
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", -11.2 * MP / H ** 2, *((0.0,) if ndm == 3 else ()))
    analysis(tol=1e-8)
    ops.integrator("LoadControl", 0.1)
    if gradient:
        ops.parameter(1, "element", 1, "Fy")
        ops.sensitivityAlgorithm("-computeAtEachStep")
    assert ops.analyze(10) == 0
    assert base_moment() == pytest.approx(MP * fy / FY, rel=1e-6)
    dof = 3 * (ndm - 1)
    return ops.nodeDisp(2, dof), ops.sensNodeDisp(2, dof, 1) if gradient else None


@pytest.mark.parametrize("ndm", (2, 3))
def test_the_sensitivity_on_the_plateau_is_that_of_finite_differences(ndm):
    step = 1e-5
    slope = (propped_rotation(ndm, FY * (1 + step))[0] - propped_rotation(ndm, FY * (1 - step))[0]) / (2 * step * FY)
    assert propped_rotation(ndm, FY, gradient=True)[1] == pytest.approx(slope, rel=1e-4)


# ------------------------------------------------------------------------------ concrete
def concrete(tag, unit=1.0):
    s = 1.0 / unit
    ops.uniaxialMaterial("Concrete02", tag, -3.0e4 * s, -0.002, -6.0e3 * s, -0.006, 0.1, 2.5e3 * s, 2.0e6 * s)


@pytest.mark.parametrize("ndm", (2, 3))
@pytest.mark.parametrize("points", (5, 7))
def test_a_cracked_section_with_yielded_bars_deforms_with_the_nodes(ndm, points):
    """Cracked through and with its perfectly plastic bars yielded, the member has hardly any stiffness."""
    begin(ndm)
    steel("ElasticPP")
    concrete(2)
    ops.section("Fiber", 1, *(("-GJ", 1.0e5) if ndm == 3 else ()))
    ops.patch("rect", 2, 16, 1 if ndm == 2 else 2, -0.2, -0.2, 0.2, 0.2)
    for y in (-0.16, 0.16):
        ops.layer("straight", 1, 2, 4.0e-4, y, -0.1, y, 0.1)
    member(ndm, points=points)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    nodal_load(ndm, fy=1.0)
    analysis()

    def right():
        balance, fit = element_errors(1, H, 200.0, 4800.0)
        assert balance < 1e-4 and fit < 1e-3, (balance, fit)

    targets = [0.004 * k for k in range(1, 11)] + [0.04 - 0.008 * k for k in range(1, 11)]
    done = 0
    for target, start in zip(targets, [0.0] + targets):        # the cracking itself snaps, so it may stop
        if not advance(2, (target - start) * H, right):
            break
        done += 1
    assert done >= 10


def test_a_portal_of_concrete_accepts_no_section_without_balance():
    """Concrete02 with Steel01 (b = 0.01), N-mm, KrylovNewton, failed steps cut."""
    begin(2)
    unit = 1.0e3
    concrete(1, unit)
    ops.uniaxialMaterial("Steel01", 2, 420.0, 2.0e5, 0.01)
    ops.section("Fiber", 1)
    ops.patch("rect", 1, 16, 1, -200.0, -200.0, 200.0, 200.0)
    for y in (-160.0, 160.0):
        ops.fiber(y, 0.0, 800.0, 2)
    ops.section("Elastic", 5, 3.0e4, 1.6e5, 2.0e9)
    ops.beamIntegration("HingeRadau", 1, 1, 300.0, 1, 300.0, 5)
    ops.geomTransf("Corotational", 1)
    height, span = 3000.0, 5000.0
    for tag, x, y in ((1, 0, 0), (5, 0, height / 2), (2, 0, height), (3, span, 0), (6, span, height / 2),
                      (4, span, height), (7, span / 2, height)):
        ops.node(tag, float(x), float(y))
    ops.fix(1, 1, 1, 1)
    ops.fix(3, 1, 1, 1)
    members = ((1, 5, height), (5, 2, height), (3, 6, height), (6, 4, height), (2, 7, span), (7, 4, span))
    for tag, (i, j, _) in enumerate(members, 1):
        ops.element("forceBeamColumn", tag, i, j, 1, 1, "-iter", 50, 1e-10)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for node in (2, 4):
        ops.load(node, 0.0, -0.35 * 4.8e6, 0.0)
    analysis(tol=1e-2)
    ops.integrator("LoadControl", 0.1)
    assert ops.analyze(10) == 0
    ops.loadConst("-time", 0.0)
    ops.pattern("Plain", 2, 1)
    ops.load(2, 1.0e3, 0.0, 0.0)
    ops.test("EnergyIncr", 1e-3, 30)
    ops.algorithm("KrylovNewton")
    states = 0

    def right():
        nonlocal states
        states += 1
        for tag, (_, _, length) in enumerate(members, 1):
            balance, fit = element_errors(tag, length / 2, 4.8e7, 4.8e6)
            assert balance < 1e-3 and fit < 1e-2, (states, tag, balance, fit)

    drifts = [0.01, 0.0, -0.01, 0.0, 0.01, 0.02, 0.01, 0.0, -0.01, -0.02]
    for target, start in zip(drifts, [0.0] + drifts):
        if not advance(1, (target - start) * height, right):
            break
    assert states >= 5
