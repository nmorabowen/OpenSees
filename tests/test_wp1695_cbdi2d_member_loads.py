"""Member loads on forceBeamColumnCBDI and forceBeamColumnCSBDI in 2-D (#1695).

The element took a member load as end reactions only. Its sections never saw the moment, shear and axial force of the
load between the ends, so a cantilever with a uniform load deflected w L^4 / 6 E I instead of w L^4 / 8 E I.

Oracles: statics for the section forces; closed forms; for loads with a kink the 5-point Lobatto rule applied here to the
forces from statics; second-order beam-column theory; central differences for the DDM and the tangent; forceBeamColumn for
indeterminate members that yield.

Signs: M as in the other force-based beams (sagging under an upward load is negative), and V = -dM/dx, which is the
opposite of forceBeamColumn. The element has always had this shear sign for nodal loads.
"""
import os
import subprocess

import numpy as np
import pytest

from _tcl_exe import REPO, tcl_exe
from _testbed import ops

pytestmark = [pytest.mark.zone_a]

L = 3.0
E, A, I, G, ALPHA = 2.0e8, 0.09, 6.75e-4, 8.0e7, 5.0 / 6.0
EI, EA, GA = E * I, E * A, G * A * ALPHA
BEAMS = ["forceBeamColumnCBDI", "forceBeamColumnCSBDI"]
TIGHT = ("-iter", 100, 1e-22)

LOBATTO = (1.0 + np.array([-1.0, -np.sqrt(3.0 / 7.0), 0.0, np.sqrt(3.0 / 7.0), 1.0])) / 2.0
WEIGHTS = np.array([0.1, 49.0 / 90.0, 32.0 / 45.0, 49.0 / 90.0, 0.1]) / 2.0

# wy, wx and the same with the ends of a trapezoid; P, x/L, N
LOADS = {
    "uniform": ("-beamUniform", -10.0, 4.0),
    "trapezoid": ("-beamUniform", -10.0, 4.0, 0.0, 1.0, -3.0, 7.0),
    "partial": ("-beamUniform", -10.0, 4.0, 0.23, 0.71, -3.0, 7.0),
    "point": ("-beamPoint", -12.0, 0.4, 5.0),
}


# --------------------------------------------------------------------------
# statics
# --------------------------------------------------------------------------
def _beyond(load, x):
    """Resultants of the part of the load beyond x: axial, transverse, and the moment of the latter about x."""
    if load[0] == "-beamPoint":
        on = load[2] * L > x
        return on * load[3], on * load[1], on * load[1] * (load[2] * L - x)
    wy, wx, a, b, wyb, wxb = load[1:] if len(load) == 7 else (*load[1:], 0.0, 1.0, *load[1:])
    a, b = a * L, b * L
    lo = min(max(a, x), b)
    nodes, weights = np.polynomial.legendre.leggauss(3)
    s = (lo + b) / 2.0 + (b - lo) / 2.0 * nodes
    ds = weights * (b - lo) / 2.0
    line = lambda p, q: p + (q - p) * (s - a) / (b - a)
    return ds @ line(wx, wxb), ds @ line(wy, wyb), ds @ (line(wy, wyb) * (s - x))


def _cantilever_forces(load, shear):
    """P, Mz and Vy of a cantilever, clamp at 0, at the sections"""
    out = []
    for x in LOBATTO * L:
        n, v, m = _beyond(load, x)
        out.append([n, m, v][:3 if shear else 2])
    return np.array(out)


# --------------------------------------------------------------------------
# models
# --------------------------------------------------------------------------
def _section(shear=False):
    """shear: False, True, or the two moduli"""
    e, g = (E, G) if isinstance(shear, bool) else shear
    ops.section("Elastic", 1, e, A, I, *((g, ALPHA) if shear else ()))


def _model(name, fixities, members=1, length=L, direction=(1.0, 0.0), section=_section, points=5, options=TIGHT):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    for k in range(members + 1):
        ops.node(k, *(k * length / members * np.array(direction)))
    for node, fixity in zip((0, members), fixities):
        ops.fix(node, *fixity)
    section()
    ops.beamIntegration("Lobatto", 1, 1, points)
    ops.geomTransf("Linear", 1)
    for k in range(1, members + 1):
        ops.element(name, k, k - 1, k, 1, 1, *options)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)


def _spring():
    """One equation for models whose member has none"""
    ops.node(90, 0.0, 9.0)
    ops.node(91, 1.0, 9.0)
    ops.fix(90, 1, 1, 1)
    ops.fix(91, 0, 1, 1)
    ops.uniaxialMaterial("Elastic", 90, 1.0)
    ops.element("truss", 90, 90, 91, 1.0, 90)


def _static(factor=1.0, algorithm=("Newton",), tol=1e-9, ddm=False):
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", tol, 50, 0)
    ops.algorithm(*algorithm)
    ops.integrator("LoadControl", factor)
    ops.analysis("Static", "-noWarnings")
    if ddm:
        ops.sensitivityAlgorithm("-computeAtEachStep")


def _solve(steps=1, **kwargs):
    _static(**kwargs)
    assert ops.analyze(steps) == 0


def _load(load, *elements):
    ops.eleLoad("-ele", *(elements or (1,)), "-type", *load)


def _forces(element=1, sections=5):
    return np.array([ops.eleResponse(element, "section", k, "force") for k in range(1, sections + 1)])


def _equal(got, want, rel=1e-8, scale=None):
    want = np.asarray(want, dtype=float)
    np.testing.assert_allclose(got, want, rtol=rel, atol=rel * (np.abs(want).max() if scale is None else scale))


CLAMP, ROLLER, PIN, FREE = (1, 1, 1), (0, 1, 0), (1, 1, 0), (0, 0, 0)


# --------------------------------------------------------------------------
# first order
# --------------------------------------------------------------------------
@pytest.mark.parametrize("shear", [False, True], ids=["bending", "shear"])
@pytest.mark.parametrize("load", LOADS)
@pytest.mark.parametrize("name", BEAMS)
def test_cantilever_section_forces_and_tip(name, load, shear, capfd):
    """A cantilever has its forces from statics, and its tip from the curvatures, strains and shear of the sections."""
    factor = 1.6e-3          # small: the bent axis shortens with the square of the load
    _model(name, (CLAMP, FREE), section=lambda: _section(shear))
    _load(LOADS[load])
    _solve(factor=factor / 2, steps=2, tol=1e-13)
    want = factor * _cantilever_forces(LOADS[load], shear)
    _equal(_forces(), want)

    ds, x = WEIGHTS * L, LOBATTO * L
    tip = [ds @ want[:, 0] / EA, ds @ (want[:, 1] * (L - x)) / EI, ds @ want[:, 1] / EI]
    if shear:
        # the 5-point rule also integrates the shear; w' = theta + gamma
        tip[1] += ds @ want[:, 2] / GA
    _equal(ops.nodeDisp(1)[1:], tip[1:])
    _equal(ops.nodeDisp(1, 1), tip[0], rel=1e-4)
    n, v, m = factor * np.array(_beyond(LOADS[load], -1e-12))
    ops.reactions()
    _equal(ops.nodeReaction(0), [-n, -v, -m], rel=1e-9)
    assert "load type unknown" not in capfd.readouterr().err


@pytest.mark.parametrize("members", [1, 4])
@pytest.mark.parametrize("name", BEAMS)
def test_closed_forms_of_a_uniform_load(name, members):
    """Exact with any number of members; before, the error was 1/(3 n^2) of the cantilever's tip."""
    w, wx = -0.01, 0.006
    every = range(1, members + 1)
    axis, across = np.array((0.8, 0.6)), np.array((-0.6, 0.8))
    _model(name, (CLAMP, FREE), members, direction=axis)
    _load(("-beamUniform", w, wx), *every)
    _solve(tol=1e-12)
    tip = np.array(ops.nodeDisp(members))
    _equal([tip[:2] @ across, tip[2]], [w * L ** 4 / (8 * EI), w * L ** 3 / (6 * EI)], rel=1e-7)
    _equal(tip[:2] @ axis, wx * L ** 2 / (2 * EA), rel=1e-4)

    _model(name, (PIN, ROLLER), members)
    _load(("-beamUniform", w, 0.0), *every)
    _solve()
    _equal([ops.nodeDisp(0, 3), ops.nodeDisp(members, 3)], [w * L ** 3 / (24 * EI), -w * L ** 3 / (24 * EI)], rel=1e-7)
    if members > 1:
        _equal(ops.nodeDisp(members // 2, 2), 5 * w * L ** 4 / (384 * EI), rel=1e-7)

    _model(name, (CLAMP, (0, 1, 1)), members)
    _load(("-beamUniform", w, 0.0), *every)
    _solve()
    ops.reactions()
    _equal(ops.nodeReaction(0)[1:], [-w * L / 2, -w * L ** 2 / 12], rel=1e-7)
    _equal(ops.nodeReaction(members)[1:], [-w * L / 2, w * L ** 2 / 12], rel=1e-7)
    if members > 1:
        _equal(ops.nodeDisp(members // 2, 2), w * L ** 4 / (384 * EI), rel=1e-7)


@pytest.mark.parametrize("load", LOADS)
@pytest.mark.parametrize("name", BEAMS)
def test_propped_cantilever_with_uneven_shear_stiffness(name, load):
    """Each section has another shear stiffness, so the shear of the load turns the ends. With the load's shear of the
    wrong sign, or left out, the prop reaction is another one. Flexibility method on the section forces of statics."""
    soft = GA * np.array([2e-3, 5e-3, 1e-2, 4e-3, 1e-3])

    def sections():
        for k, ga in enumerate(soft, 1):
            ops.section("Elastic", k, E, A, I, ga / A / ALPHA, ALPHA)

    _model(name, (CLAMP, (0, 1, 0)), section=sections)
    # a rule with a section of its own at each point
    ops.remove("ele", 1)
    ops.beamIntegration("UserDefined", 2, 5, 1, 2, 3, 4, 5, *LOBATTO, *WEIGHTS)
    ops.element(name, 1, 0, 1, 1, 2, *TIGHT)
    _load(LOADS[load])
    _solve()

    free = _cantilever_forces(LOADS[load], True)
    unit = np.array([[0.0, L - x, 1.0] for x in LOBATTO * L])        # a force of 1 upwards at the prop
    flexibility = np.column_stack([np.full(5, 1 / EA), np.full(5, 1 / EI), 1 / soft]) * (WEIGHTS * L)[:, None]
    prop = -np.sum(free * flexibility * unit) / np.sum(unit * flexibility * unit)
    ops.reactions()
    _equal(ops.nodeReaction(1, 2), prop, rel=1e-6)
    _equal(_forces(), free + prop * unit, rel=1e-6)


def test_the_loads_of_two_patterns_add_up():
    _model(BEAMS[0], (CLAMP, FREE))
    _load(LOADS["uniform"])
    _load(LOADS["point"])
    ops.timeSeries("Constant", 2, "-factor", -0.5)
    ops.pattern("Plain", 2, 2)
    _load(LOADS["partial"])
    _solve()
    want = sum(c * _cantilever_forces(LOADS[k], False) for k, c in (("uniform", 1), ("point", 1), ("partial", -0.5)))
    _equal(_forces(), want)


# --------------------------------------------------------------------------
# the state of the element
# --------------------------------------------------------------------------
@pytest.mark.parametrize("name", BEAMS)
def test_the_load_goes_to_zero_and_the_nodes_do_not_move(name):
    """Through its time series. After `remove loadPattern` update() returns at once and the sections keep the forces of
    the load until a node moves, as in forceBeamColumn: not repaired here."""
    _model(name, (CLAMP, CLAMP))
    _spring()
    ops.timeSeries("Path", 2, "-time", 0.0, 1.0, 2.0, "-values", 0.0, 1.0, 0.0)
    ops.pattern("Plain", 2, 2)
    _load(LOADS["uniform"])
    _solve()
    loaded = np.abs(_forces()).max()
    assert loaded > 1.0
    assert ops.analyze(1) == 0
    ops.reactions()
    assert np.abs(_forces()).max() < 1e-9 * loaded
    assert np.abs(ops.nodeReaction(0)).max() < 1e-9 * loaded


@pytest.mark.parametrize("name", BEAMS)
def test_revert_to_start_and_again(name):
    _model(name, (CLAMP, (0, 1, 0)))
    _load(LOADS["partial"])
    _solve()
    first = np.append(_forces(), ops.nodeDisp(1))
    ops.reset()
    assert ops.nodeDisp(1, 3) == 0.0
    assert ops.analyze(1) == 0
    _equal(np.append(_forces(), ops.nodeDisp(1)), first, rel=1e-9)


@pytest.mark.parametrize("name", BEAMS)
def test_database_restore(name, tmp_path):
    """Saved with the load on, restored after the load has changed."""
    _model(name, (CLAMP, (0, 1, 0)))
    _load(LOADS["partial"])
    _solve()
    saved = np.append(_forces(), ops.nodeDisp(1))
    ops.database("File", str(tmp_path / "state"))
    ops.save(1)
    assert ops.analyze(2) == 0
    assert abs(ops.nodeDisp(1, 3)) > 2.5 * abs(saved[-1])
    ops.restore(1)
    _equal(np.append(_forces(), ops.nodeDisp(1)), saved, rel=1e-9)
    assert ops.analyze(1) == 0
    _equal(np.append(_forces(), ops.nodeDisp(1)), 2.0 * saved, rel=1e-4)      # the bent axis adds a little


@pytest.mark.parametrize("load", LOADS)
@pytest.mark.parametrize("name", BEAMS)
def test_no_plastic_deformation_in_an_elastic_member(name, load):
    """Chord rotation less that of the end moments and of the load. It had the load's part with the wrong sign."""
    _model(name, (CLAMP, (0, 1, 0)), section=lambda: _section(True))
    _load(LOADS[load])
    _solve()
    chord = ops.eleResponse(1, "chordRotation")
    plastic = ops.eleResponse(1, "plasticDeformation")
    assert abs(chord[2]) > 1e-6
    assert np.abs(plastic).max() < 1e-4 * abs(chord[2])


@pytest.mark.parametrize("name", BEAMS)
def test_displacements_along_the_member(name):
    """sectionDisplacements and cbdiDisplacements come from the curvatures: w x (L^3 - 2 L x^2 + x^3) / 24 E I."""
    w = -10.0
    _model(name, (PIN, ROLLER))
    _load(("-beamUniform", w, 0.0))
    _solve()
    x = LOBATTO * L
    got = np.array(ops.eleResponse(1, "sectionDisplacements")).reshape(5, 3)[:, 1]
    _equal(got, w * x * (L ** 3 - 2 * L * x ** 2 + x ** 3) / (24 * EI), rel=1e-7)


# --------------------------------------------------------------------------
# second order inside the member
# --------------------------------------------------------------------------
@pytest.mark.parametrize("sign", [-1.0, 1.0], ids=["compression", "tension"])
@pytest.mark.parametrize("name", BEAMS)
def test_beam_column(name, sign):
    """Simply supported, one member, uniform load and axial force: the moment has N w(x), and w the bending of the load.
    Compression of 0.4 of the Euler load makes the midspan moment 1.7 times that of first order."""
    w, N = -10.0, sign * 0.4 * np.pi ** 2 * EI / L ** 2
    _model(name, (PIN, ROLLER), points=9)
    ops.load(1, N, 0.0, 0.0)
    _load(("-beamUniform", w, 0.0))
    _solve()
    k = np.sqrt(abs(N) / EI)
    u = k * L / 2
    if sign < 0:
        moment, rotation = 2 * (1 / np.cos(u) - 1) / u ** 2, 3 * (np.tan(u) - u) / u ** 3
    else:
        moment, rotation = 2 * (1 - 1 / np.cosh(u)) / u ** 2, 3 * (u - np.tanh(u)) / u ** 3
    _equal(_forces(sections=9)[4, 1], -w * L ** 2 / 8 * moment, rel=1e-6)
    _equal(ops.nodeDisp(0, 3), w * L ** 3 / (24 * EI) * rotation, rel=1e-6)


# --------------------------------------------------------------------------
# sections that yield
# --------------------------------------------------------------------------
FY, DEPTH, WIDTH = 300.0e3, 0.3, 0.1


def _fibres():
    ops.uniaxialMaterial("Steel01", 1, FY, E, 0.05)
    ops.section("Fiber", 1)
    ops.patch("rect", 1, 8, 1, -DEPTH / 2, -WIDTH / 2, DEPTH / 2, WIDTH / 2)


def _bilinear_curvature(moment):
    """Curvature of the fibre section, by bisection on its 8 fibres (monotonic bending)"""
    y = (np.arange(8) + 0.5) / 8 * DEPTH - DEPTH / 2
    area = DEPTH * WIDTH / 8

    def resisted(kappa):
        strain = kappa * y
        plastic = np.sign(strain) * (FY + 0.05 * E * (np.abs(strain) - FY / E))
        return area * y @ np.where(np.abs(strain) < FY / E, E * strain, plastic)

    lo, hi = 0.0, 1.0
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if resisted(mid) < abs(moment) else (lo, mid)
    return np.sign(moment) * lo


@pytest.mark.parametrize("load", [("-beamUniform", -160.0, 0.0), ("-beamPoint", -600.0, 0.4, 0.0)],
                         ids=["uniform", "point"])
@pytest.mark.parametrize("name", BEAMS)
def test_cantilever_that_yields(name, load):
    """The moments follow from statics, the curvatures from the section: the tip is a hand calculation."""
    _model(name, (CLAMP, FREE), section=_fibres)
    _load(load)
    _solve(factor=0.05, steps=20, tol=1e-7)
    moment = _cantilever_forces(load, False)[:, 1]
    kappa = np.array([_bilinear_curvature(m) for m in moment])
    elastic = moment * 12 / (E * WIDTH * DEPTH ** 3)
    assert abs(kappa[0]) > 1.5 * abs(elastic[0]), "the section at the clamp has to yield"
    _equal(_forces()[:, 1], moment, rel=1e-6)
    _equal(ops.nodeDisp(1, 2), WEIGHTS * L @ (kappa * L * (1 - LOBATTO)), rel=1e-6)


@pytest.mark.parametrize("name", BEAMS)
def test_propped_member_that_yields_up_and_down(name):
    """Against forceBeamColumn, which has the same rule and sections. The axial force stays 0, so there is no second
    order to tell them apart."""
    def run(beam, options):
        _model(beam, (CLAMP, (0, 1, 0)), section=_fibres, options=options)
        ops.timeSeries("Path", 2, "-time", 0.0, 1.0, 2.0, 3.0, "-values", 0.0, 1.0, -0.9, 1.1)
        ops.pattern("Plain", 2, 2)
        _load(("-beamUniform", -800.0, 0.0))
        _static(0.05, tol=1e-7)
        out = []
        for _ in range(60):
            assert ops.analyze(1) == 0
            out.append([ops.nodeDisp(1, 3) * 1e4, *_forces()[:, 1]])
        return np.array(out)

    want = run("forceBeamColumn", ("-iter", 200, 1e-20))
    assert np.abs(want[19, 0]) > 1.2 * np.abs(want[0, 0] * 20), "the member has to yield"
    _equal(run(name, ("-iter", 200, 1e-20)), want, rel=1e-6, scale=np.abs(want).max())


# --------------------------------------------------------------------------
# tangent and DDM, by central differences
# --------------------------------------------------------------------------
SECOND_ORDER = [(name, load) for name in BEAMS for load in LOADS]


def _beam_column(name, load, e=E, shear=2.0e-2 * G, intensity=None, tip=(-1.2e4, 15.0, 8.0), ddm=False, length=L):
    """Cantilever with a large axial force and a soft web: N w and N w' matter."""
    _model(name, (CLAMP, FREE), length=length, section=lambda: _section((e, shear)))
    ops.load(1, *tip)
    values = list(LOADS[load])
    values[1] = 40.0 * values[1] if intensity is None else intensity
    _load(values)
    _static(tol=1e-8, ddm=ddm)


@pytest.mark.parametrize("name, load", SECOND_ORDER)
def test_tangent(name, load):
    """The stiffness times the flexibility by differences of the tip forces is the identity."""
    tip = np.array([-1.2e4, 15.0, 8.0])

    def run(values):
        _beam_column(name, load, tip=values)
        assert ops.analyze(1) == 0
        return np.array(ops.nodeDisp(1))

    flexibility = []
    for k, step in enumerate((10.0, 1.0, 1.0)):
        move = step * np.eye(3)[k]
        flexibility.append((run(tip + move) - run(tip - move)) / (2 * step))
    run(tip)
    stiffness = np.array(ops.printA("-ret")).reshape(3, 3).T        # by columns
    product = stiffness @ np.array(flexibility).T
    np.testing.assert_allclose(product, np.eye(3), atol=2e-5)


PARAMETERS = {
    "E": ("element", 1, "E"),
    "G": ("element", 1, "G"),
    "load": ("loadPattern", 1, "elementLoad", 1),
    "coord": ("node", 1, "coord", 1),
}


@pytest.mark.parametrize("parameter", PARAMETERS)
@pytest.mark.parametrize("name, load", SECOND_ORDER)
def test_ddm(name, load, parameter, capfd):
    """Tip displacements and the moment in a section. The axial force is there: the sensitivity of w(x) needs the load."""
    intensity = 40.0 * LOADS[load][1]
    key = {"E": "e", "G": "shear", "load": "intensity", "coord": "length"}[parameter]
    value, step = {"E": (E, 1e-4 * E), "G": (2e-2 * G, 2e-6 * G), "load": (intensity, 1e-2 * abs(intensity)),
                   "coord": (L, 1e-4)}[parameter]
    quantity = {"point": "P", "uniform": "wy"}.get(load, "wya")

    def run(value, ddm):
        _beam_column(name, load, ddm=ddm, **{key: value})
        if ddm:
            ops.parameter(1, *PARAMETERS[parameter], *((quantity,) if parameter == "load" else ()))
        assert ops.analyze(1) == 0
        if ddm:
            return [*(ops.sensNodeDisp(1, dof, 1) for dof in (1, 2, 3)), ops.sensSectionForce(1, 1, 2, 1)[0]]
        return np.append(ops.nodeDisp(1), _forces()[0, 1])

    got = run(value, True)
    want = (run(value + step, False) - run(value - step, False)) / (2 * step)
    # CSBDI with a shear section has another fault in the axial displacement, with and without a member load
    first = 1 if name == "forceBeamColumnCSBDI" else 0
    _equal(got[first:3], want[first:3], rel=1e-5)
    _equal(got[3], want[3], rel=1e-5, scale=np.abs(_forces()[:, 1]).max() / abs(value))
    warned = "WARNING sensitivity" in capfd.readouterr().err
    assert warned is (parameter == "load" and first == 1)


# --------------------------------------------------------------------------
# classic Tcl
# --------------------------------------------------------------------------
TCL = """
foreach name {forceBeamColumnCBDI forceBeamColumnCSBDI} {
  foreach {kind load} {uniform {-beamUniform -10.0 0.0} axial {-beamUniform 0.0 6.0}
                       split {-beamUniform -10.0 0.0 0.0 1.0 -10.0 0.0}} {
    wipe
    model basic -ndm 2 -ndf 3
    node 1 0.0 0.0
    node 2 3.0 0.0
    fix 1 1 1 1
    section Elastic 1 2.0e8 0.09 6.75e-4
    geomTransf Linear 1
    element $name 1 1 2 5 1 1
    pattern Plain 1 Linear { eval eleLoad -ele 1 -type $load }
    constraints Plain
    numberer Plain
    system FullGeneral
    test NormUnbalance 1e-9 50
    algorithm Newton
    integrator LoadControl 1.0
    analysis Static
    set ok [analyze 1]
    puts "WP1695 $name $kind $ok [nodeDisp 2 1] [nodeDisp 2 2]"
  }
}
"""


@pytest.mark.skipif(tcl_exe() is None, reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
def test_classic_tcl(tmp_path):
    deck = tmp_path / "deck.tcl"
    deck.write_text(TCL, encoding="utf-8")
    proc = subprocess.run([tcl_exe(), str(deck)], capture_output=True, text=True, timeout=120, cwd=str(REPO),
                          env=dict(os.environ, LADRUNO_OPENSEES_QUIET="1"), stdin=subprocess.DEVNULL)
    out = proc.stdout + proc.stderr
    rows = {tuple(r[1:3]): r[3:] for r in (line.split() for line in out.splitlines() if line.startswith("WP1695"))}
    assert len(rows) == 6, out[-4000:]
    bent, stretched = -10.0 * L ** 4 / (8 * EI), 6.0 * L ** 2 / (2 * EA)
    for name in BEAMS:
        assert [rows[name, kind][0] for kind in ("uniform", "axial", "split")] == ["0"] * 3
        assert float(rows[name, "uniform"][2]) == pytest.approx(bent, rel=1e-5)
        assert float(rows[name, "split"][2]) == pytest.approx(bent, rel=1e-5)
        assert float(rows[name, "axial"][1]) == pytest.approx(stretched, rel=1e-5)
