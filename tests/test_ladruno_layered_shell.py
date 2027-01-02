"""Section LadrunoLayeredShell (#1765) against LayeredShell on the same layers.

The new section gets its concrete from one block and one sum per step, so its answers are those of LayeredShell to
round-off, not to the bit: everything is compared at TOL of the cracking force or stress. What has to be the same bits is
said so (threads, a run again after `reset`).

    models     a patch of four shells whose free node moves and whose edge follows a random path, seven layups
    section    the questions that need one section alone, asked when the build has the command SectionTest (#1764)
    sums       tests/ladruno_layered_shell_check.cpp: no OpenSees, needs g++
Each C++ check is broken on purpose by MUTANTS. The faults planted in the section itself, and which tests see them:
Ladruno_implementation/ledger/implementations/WP-1765-ladruno-layered-shell.md.
"""
import os
import re
import shutil
import subprocess

import numpy as np
import pytest

from _cxx import cxx_runtime_flags
from _testbed import ops

pytestmark = [pytest.mark.zone_a]

OLD, NEW = "LayeredShell", "LadrunoLayeredShell"
TOL = 1e-8
FT, FY, ES = 3e3, 420e3, 200e6
CURVES = ("-Ce", 0, 5e-4, 2e-3, 1e-2, "-Cs", 0, 15e3, 30e3, 6e3, "-Cd", 0, 0, 0, .8,
          "-Te", 0, 1e-4, 2e-3, "-Ts", 0, FT, 3e2, "-Td", 0, 0, .9)

# ---------------------------------------------------------------- layers


def concrete(tag, *options, E=3e7, v=.2, rho=2.4):
    ops.nDMaterial("ASDConcrete3D", tag, E, v, "-rho", rho, *CURVES, "-implex", "-nativePlaneStress", *options)
    ops.nDMaterial("PlateFromPlaneStress", tag + 1, tag, 1.25e7)


def steel(kind, tag=3):
    if kind == "Steel02":
        ops.uniaxialMaterial("Steel02", tag, FY, ES, .02, 18., .925, .15)
    elif kind == "Steel01":                                          # does not promise stored answers
        ops.uniaxialMaterial("Steel01", tag, FY, ES, .02)
    elif kind == "ASDSteel1D":
        ops.uniaxialMaterial("ASDSteel1D", tag, ES, FY, 600e3, .12, "-implex")
    else:
        ops.uniaxialMaterial("Hysteretic", tag, FY, .0021, 600e3, .05, -FY, -.0021, -600e3, -.05, 1., 1., 0., 0., 0.)
    for k, angle in enumerate((0., 90., 30.)):
        ops.nDMaterial("PlateRebar", 4 + k, tag, angle)


def wall(*options, bar="Steel02", **more):
    concrete(1, *options, **more)
    steel(bar)
    return [2, .04, 4, .0008, 5, .0008, 2, .1168, 5, .0008, 4, .0008, 2, .04]


def mixed():
    """Nothing symmetric: two concretes, bars at 30 degrees, an elastic layer."""
    concrete(1, "-crackPlanes", 4, 4, 45.)
    steel("Steel02")
    concrete(11, "-crackPlanes", 2, 2, 20., "-shearRetention", .2, 1e-3)
    ops.nDMaterial("ElasticIsotropic", 21, 1e7, .25, 1.)
    ops.nDMaterial("PlateFromPlaneStress", 22, 21, 4e6)
    return [2, .03, 4, .001, 12, .05, 6, .0015, 22, .02, 2, .06, 5, .0008, 12, .0367]


OWNER = "-crackPlanes", 4, 4, 45.
LAYUPS = {
    "planes, ASDSteel1D": lambda: wall(*OWNER, bar="ASDSteel1D"),
    "isotropic, Steel02": lambda: wall(),
    "Hysteretic": lambda: wall(*OWNER, bar="Hysteretic"),
    "Steel01": lambda: wall(*OWNER, bar="Steel01"),
    "clock step": lambda: wall(*OWNER, "-implexClock", "step"),
    "regularized": lambda: wall(*OWNER, "-autoRegularization", .4),
    "mixed": mixed,
}


def section(name, layers, tag=10):
    ops.section(name, tag, len(layers) // 2, *layers)


# ---------------------------------------------------------------- a patch of four shells, the edge on a random path
STEPS = 12


def patch(name, layup, seed, element="ASDShellQ4", steps=STEPS + 4, options=(), modifier=()):
    """Nodes 1..9 on a grid of 3 x 3; all but the middle one follow strains, curvatures and noise. Time step 1."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    section(name, LAYUPS[layup]() if isinstance(layup, str) else layup(), 9 if modifier else 10)
    if modifier:
        ops.section("LadrunoShellModifier", 10, 9, *modifier)
    r = np.random.default_rng(seed)
    a, b, c = (r.uniform(-1, 1, 8) for _ in range(3))
    grow = np.arange(steps + 1)[:, None] / STEPS
    strain = np.array([1.5e-3] * 3 + [1.5e-2] * 3 + [3e-4] * 2) * (a * grow + .5 * b * np.sin(4 * grow) + c * grow ** 2)
    for n in range(9):
        x, y = .5 * (n % 3) + (.04 if n == 4 else 0), .5 * (n // 3) - (.03 if n == 4 else 0)
        ops.node(n + 1, x, y, 0.)
        if n == 4:
            continue
        ex, ey, gx, kx, ky, kxy, gxz, gyz = strain.T
        u = np.array([ex * x + gx / 2 * y, gx / 2 * x + ey * y, gxz * x + gyz * y - (kx * x * x + ky * y * y + kxy * x * y) / 2,
                      -(ky * y + kxy / 2 * x), kx * x + kxy / 2 * y, 0 * x * ex])
        u += r.uniform(-1, 1, (6, 1)) * 2e-5 * grow.T
        for d in range(6):
            s = 10 * (n + 1) + d
            ops.timeSeries("Path", s, "-dt", 1., "-values", *u[d], "-useLast")
            ops.pattern("Plain", s, s)
            ops.sp(n + 1, d + 1, 1.)
    quads = [(n, n + 1, n + 4, n + 3) for n in (1, 2, 4, 5)]
    if element == "ASDShellT3":
        quads = [t for a, b, c, d in quads for t in ((a, b, c), (a, c, d))]
    for e, nodes in enumerate(quads):
        ops.element(element, e + 1, *nodes, 10, *options)
    analysis()


def analysis():
    ops.wipeAnalysis()
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1e-11, 40, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.)
    ops.analysis("Static", "-noWarnings")


def fibers(n, what):
    return np.array([ops.eleResponse(e, "section", str(g), "fiber", str(k + 1), what)
                     for e in (1, 2, 3, 4) for g in (1, 2, 3, 4) for k in range(n)], dtype=object)


def answers():
    """What a user reads, in units of the cracking force, the cracking stress and the cracking strain."""
    out = []
    for e in ops.getEleTags():
        out.append(np.array(ops.eleForce(e)) / (FT * .1))
        for g in "1234":
            out.append(np.array(ops.eleResponse(e, "section", g, "force")) / (FT * .2))
            for k in range(1, 9):                       # one of them has eight layers; no answer from the eighth of seven
                out.append(np.array(ops.eleResponse(e, "section", g, "fiber", str(k), "stress")) / FT)
                out.append(np.array(ops.eleResponse(e, "section", g, "fiber", str(k), "strain")) / 1e-4)
    return np.concatenate([np.ravel(x) for x in out])


def go(n):
    out = []
    for _ in range(n):
        assert ops.analyze(1) == 0
        out.append(answers())
    return np.array(out)


def apart(a, b):
    assert a.shape == b.shape
    d = np.abs(a - b).max()
    return float("inf") if d != d else d


def damaged():
    return max(x for e in ops.getEleTags() for g in "1234" for x in ops.eleResponse(e, "section", g, "fiber", "1", "damage") or [])


def update(value, *words, elements=None):
    """A parameter of all elements, by its words behind `element n`."""
    first = max(ops.getParamTags() or [0]) + 1
    for k, e in enumerate(elements or ops.getEleTags()):
        ops.parameter(first + k, "element", e, *words)
        ops.updateParameter(first + k, value)


@pytest.mark.parametrize("element", ["ASDShellQ4", "ShellMITC4", "ASDShellT3"])
@pytest.mark.parametrize("layup", list(LAYUPS))
def test_equal_to_LayeredShell(layup, element):
    """Random paths of strain, curvature and shear: forces, stresses and strains of every layer."""
    yields = 0
    for seed in range(1, 4):
        patch(OLD, layup, seed, element)
        ref = go(STEPS)
        assert damaged() > .3, "the path does not crack the concrete"
        yields += max(abs(x[0]) for x in fibers(8, "strain") if len(x)) > FY / ES
        patch(NEW, layup, seed, element)
        assert apart(ref, go(STEPS)) < TOL, seed
        assert ops.eleResponse(1, "section", "1", "answersStored")[0] == (layup != "Steel01"), "the layup for bars without a promise"
    assert yields, "no layer passes the yield strain"


def test_inside_a_shell_modifier():
    got = []
    for name in (OLD, NEW):
        patch(name, "mixed", 1, modifier=("-f11", .7, "-m11", .5, "-v13", .9))
        got.append(go(STEPS))
    assert got[0].max() > 1 and apart(*got) < TOL


@pytest.mark.parametrize("layup", ["planes, ASDSteel1D", "clock step", "mixed", "Hysteretic", "Steel01"])
def test_steps_of_uneven_length(layup):
    """The law extrapolates with the ratio of two steps, so the sums of a step belong to one ratio. A step is cut in two, and repeated."""
    got = {}
    for name in (OLD, NEW):
        patch(name, layup, 2)
        out = []
        for dt in (1., .5, .5, 2., .25, 1.5, 1., 3.):
            ops.integrator("LoadControl", dt)
            out.append(go(1)[0])
        fail()
        for dt in (.5, .125, 1.):
            ops.integrator("LoadControl", dt)
            out.append(go(1)[0])
        got[name] = np.array(out)
    assert apart(got[OLD], got[NEW]) < TOL


@pytest.mark.parametrize("what", ["stress", "strain", "damage", "equivalentPlasticStrain", "material", "stresses", "tangent", "crackPattern",
                                  "crushPattern", "crackStrain", "implexError", "time", "nonsense"])
def test_outputs_of_a_layer(what):
    """The same names give the same answers, and a name that LayeredShell does not know is not known here."""
    got = {}
    for name in (OLD, NEW):
        patch(name, "planes, ASDSteel1D", 2)
        go(5)
        got[name] = [ops.eleResponse(1, "section", "2", "fiber", str(k), what) for k in range(1, 8)]
        if what == "material":
            got[name] = [ops.eleResponse(1, "section", "2", "fiber", str(k), what, "stress") for k in range(1, 8)]
    a, b = got[OLD], got[NEW]
    assert [len(x or []) for x in a] == [len(x or []) for x in b]
    for x, y in zip(a, b):
        if x:
            assert np.allclose(x, y, rtol=1e-8, atol=1e-8 * max(1., np.abs(x).max()))


def test_recorder_over_a_revert(tmp_path):
    """A recorder asks the layers at each commit."""
    rows = {}
    for name in (OLD, NEW):
        patch(name, "mixed", 1)
        f = str(tmp_path / (name + ".txt"))
        ops.recorder("Element", "-file", f, "-precision", 14, "-time", "-eleRange", 1, 4, "section", "3", "fiber", "3", "stress")
        go(3)
        fail()
        go(3)
        ops.wipe()
        rows[name] = np.loadtxt(f)
    assert rows[OLD].shape[0] == 6 and apart(rows[OLD] / FT, rows[NEW] / FT) < TOL


@pytest.mark.parametrize("kind", ["mpco", "ladruno"])
def test_recorder_files(kind, tmp_path):
    """These recorders find the layers by asking for them: the same groups, shapes, labels and values."""
    h5py = pytest.importorskip("h5py")
    got = []
    for name in (OLD, NEW):
        patch(name, "mixed", 1)
        f = str(tmp_path / (name + "." + kind))
        ops.recorder(kind, f, "-N", "displacement", "-E", "section.force", "section.fiber.stress", "section.fiber.strain", "section.fiber.damage")
        go(4)
        ops.remove("recorders")
        ops.wipe()
        items = []
        with h5py.File(f, "r") as h:
            # the numbers of the steps count on over the whole process
            h.visititems(lambda n, o: items.append((re.sub(r"STEP_\d+", "STEP", n), o[()] if hasattr(o, "shape") else None,
                                                    {k: str(v) for k, v in o.attrs.items() if k not in ("STEP", "RUN_ID")})))
        got.append(items)
    old, new = got
    assert [(n, a) for n, _, a in old] == [(n, a) for n, _, a in new]
    layers = 0
    for (n, x, _), (_, y, _) in zip(old, new):
        if x is None:
            continue
        assert np.shape(x) == np.shape(y), n
        if np.asarray(x).dtype.kind != "f":
            assert np.array_equal(x, y) or "STEP" in n, n
        elif "ON_ELEMENTS" in n and np.size(x):
            assert np.abs(x - y).max() <= TOL * max(1., np.abs(x).max()), n
            layers += "fiber.stress" in n
    assert layers


def fail():
    """A step that is far too large and does not converge: the domain goes back to the last commit."""
    ops.test("NormDispIncr", 1e-30, 2, 0)
    ops.integrator("LoadControl", 3.)
    assert ops.analyze(1) != 0
    ops.test("NormDispIncr", 1e-11, 40, 0)
    ops.integrator("LoadControl", 1.)


@pytest.mark.parametrize("layup", ["planes, ASDSteel1D", "clock step", "mixed", "Steel01"])
def test_revert(layup):
    """A step that failed leaves nothing behind."""
    patch(NEW, layup, 1)
    ref = go(STEPS)
    patch(NEW, layup, 1)
    go(6)
    fail()
    assert apart(ref[6:], go(STEPS - 6)) < TOL


@pytest.mark.parametrize("layup", ["planes, ASDSteel1D", "mixed", "Steel01"])
def test_start_again(layup):
    """`reset` is a virgin section: the same bits again."""
    patch(NEW, layup, 1)
    ref = go(6)
    ops.reset()
    assert np.array_equal(ref, go(6))


@pytest.mark.parametrize("live,element", [(False, "ASDShellQ4"), (True, "ShellMITC4")])
@pytest.mark.parametrize("layup", ["planes, ASDSteel1D", "clock step", "regularized", "mixed", "Steel01"])
def test_restore(layup, live, element, tmp_path, monkeypatch):
    """`save` and `restore`, into a new model and into the running one. The second not with ASDShellQ4 or ASDShellT3: there a live
    restore crashes with any section, also with one elastic element (#1581)."""
    monkeypatch.chdir(tmp_path)
    patch(NEW, layup, 3, element)
    ref = go(STEPS)
    patch(NEW, layup, 3, element)
    go(6)
    ops.database("File", "state")
    ops.save(1)
    if live:
        assert apart(ref[6:9], go(3)) < TOL
    else:
        patch(NEW, layup, 3, element)
        ops.database("File", "state")
    ops.restore(1)
    ops.setTime(6.)
    analysis()
    assert apart(ref[6:], go(STEPS - 6)) < 1e-6


def test_used_section_is_copied_with_its_state():
    """An element takes copies of the section of the model. That one is never used, so an element gets virgin ones: two elements
    made one after the other, with steps between them, do not feel each other."""
    patch(NEW, "mixed", 1)
    ref = go(4)
    patch(NEW, "mixed", 1)
    go(4)
    patch(NEW, "mixed", 1)
    assert np.array_equal(ref, go(4))


def test_start_again_with_the_clock_of_the_domain():
    """A time step given as a parameter holds until `reset`, and no longer."""
    got = {}
    for name in (OLD, NEW):
        patch(name, "planes, ASDSteel1D", 2)
        go(2)
        update(.3, "dTime")
        out = [go(2)]
        ops.reset()
        for dt in (1., 1., 2., .5, 1.):
            ops.integrator("LoadControl", dt)
            out.append(go(1))
        got[name] = np.concatenate(out)
    assert apart(got[OLD], got[NEW]) < TOL


@pytest.mark.parametrize("words,value", [(("E",), 2e7), (("v",), .1), (("fiber", "4", "E"), 2e7), (("fiber", "1", "E"), 2e7), (("fiber", "2", "fy"), 5e4),
                                         (("fiber", "1", "nonsense"), 1.), (("dTime",), .3), (("dTimeCommit",), .3)])
def test_parameter(words, value):
    """A parameter reaches the layers it reaches in LayeredShell, before the first step and in the middle of a path."""
    layup, effect = "isotropic, Steel02", 0
    for before in (0, 6):
        got = {}
        for name in (OLD, NEW):
            patch(name, layup, 1)
            if before:
                go(before)
            update(value, *words)
            got[name] = go(4)
        assert apart(got[OLD], got[NEW]) < TOL, before
        patch(NEW, layup, 1)
        effect = max(effect, apart(got[NEW], go(before + 4)[before:]))
    assert effect == 0 if "nonsense" in words else effect > 1e-3, "the parameter does nothing"


@pytest.mark.parametrize("bar", ["Steel01", "Steel02"])
@pytest.mark.parametrize("words", [("E",), ("fiber", "4", "E")])
@pytest.mark.parametrize("element,options", [("ASDShellQ4", ("-noeas", "-drillingNL")), ("ASDShellT3", ())])
def test_initial_tangent_after_a_parameter(element, options, words, bar):
    """The nonlinear drilling takes the initial tangent for its stiffness, so an old one changes the forces; and Newton with the
    initial stiffness needs the same number of iterations. Whether the bars promise stored answers or not."""
    got, count = [], []
    for name in (OLD, NEW):
        patch(name, lambda: wall(*OWNER, bar=bar), 1, element, options=options)
        go(2)
        update(3e6, *words)
        got.append(go(3))
        ops.test("NormDispIncr", 1e-8, 600, 0)
        ops.algorithm("Newton", "-initial")
        got[-1] = np.concatenate([got[-1], go(1)])
        count.append(ops.testIter())
    assert apart(*got) < 1e-5 and apart(got[0][:3], got[1][:3]) < TOL
    assert count[0] == count[1]


@pytest.mark.parametrize("bar", ["Steel01", "Steel02"])
def test_damping_with_the_initial_tangent_after_a_parameter(bar):
    got = []
    for value in (3e7, 1.5e7):
        for name in (OLD, NEW):
            patch(name, lambda: wall(*OWNER, bar=bar), 1)
            ops.wipeAnalysis()
            analysis()
            ops.rayleigh(0., 0., .5, 0.)
            ops.integrator("Newmark", .5, .25)
            ops.analysis("Transient", "-noWarnings")
            u = []
            for k in range(6):
                if k == 2:
                    update(value, "fiber", "1", "E")
                assert ops.analyze(1, 1.) == 0
                u.append(np.concatenate([np.array(ops.nodeDisp(5)) / 1e-4, answers()]))
            got.append(np.array(u))
    assert apart(got[0], got[1]) < TOL and apart(got[2], got[3]) < TOL and apart(got[1], got[3]) > 1e-3


def test_one_clock(capfd):
    """The time step of one concrete layer is refused, as a parameter and when it comes with the material."""
    patch(NEW, "mixed", 1)
    ref = go(3)
    patch(NEW, "mixed", 1)
    capfd.readouterr()
    update(.3, "fiber", "1", "dTime")
    assert "one clock" in capfd.readouterr().err
    assert np.array_equal(ref, go(3))

    def two(both):
        ops.nDMaterial("ASDConcrete3D", 1, 3e7, .2, *CURVES, "-implex", "-nativePlaneStress")
        ops.nDMaterial("ASDConcrete3D", 11, 3e7, .2, *CURVES, "-implex", "-nativePlaneStress")
        for tag in (1, 11) if both else (11,):
            ops.NDTest("UpdateDoubleParameter", tag, 2000, .3)
        for tag in (1, 11):
            ops.nDMaterial("PlateFromPlaneStress", tag + 1, tag, 1.25e7)
        return [2, .07, 2, .07, 12, .06]
    got = []
    for name in (OLD, NEW):
        patch(name, lambda: two(True), 1)
        got.append(go(6))
    assert apart(*got) < TOL
    capfd.readouterr()
    with pytest.raises(Exception):
        patch(NEW, lambda: two(False), 1)
    text = capfd.readouterr().err
    assert "layer 3, material 12" in text and "one clock" in text


def test_parameter_of_an_elastic_layer():
    got = {}
    for name in (OLD, NEW):
        patch(name, "mixed", 1)
        go(2)
        update(3e7, "fiber", "5", "E")
        got[name] = go(3)
    assert apart(got[OLD], got[NEW]) < TOL


@pytest.mark.parametrize("words", [("rho",), ("fiber", "1", "rho"), ("fiber", "5", "rho")])
def test_mass(words):
    """The density comes from the layers, also after a parameter of all of them, of a concrete or of the elastic one."""
    got = {}
    for name in (OLD, NEW):
        patch(name, "mixed", 1)
        before = ops.eigen("-fullGenLapack", 2)
        update(9., *words)
        got[name] = before, ops.eigen("-fullGenLapack", 2)
    assert np.allclose(got[OLD], got[NEW], rtol=1e-9)
    assert got[NEW][1][0] < .9 * got[NEW][0][0]


@pytest.mark.parametrize("element,algorithm", [("ShellDKGQ", "Newton"), ("ShellDKGQ", "Linear"), ("ShellMITC4", "Newton"), ("ASDShellQ4", "Newton")])
def test_a_strain_that_is_not_a_number_fails_the_step(element, algorithm):
    """ShellDKGQ drops the code of the section, so the answer has to say it; Linear asks nobody, so the commit has to."""
    patch(NEW, "isotropic, Steel02", 1, element)
    go(2)
    ops.setNodeDisp(5, 1, float("nan"), "-commit")
    ops.test("NormDispIncr", 1e-6, 10, 0)
    ops.algorithm(algorithm)
    assert ops.analyze(1) != 0


@pytest.mark.parametrize("limit", [1e-9, .5])
def test_implex_control(limit):
    """-implexControl is handled: a step whose error is too large is refused, where LayeredShell refuses it."""
    got = {}
    for name in (OLD, NEW):
        patch(name, lambda: wall(*OWNER, "-implexControl", limit, 0.), 1)
        codes = [ops.analyze(1) for _ in range(6)]
        got[name] = [c == 0 for c in codes], ops.getTime()
    assert got[OLD] == got[NEW]
    assert all(got[NEW][0]) == (limit == .5)


# ---------------------------------------------------------------- refusals
def _plate_fiber():
    ops.nDMaterial("ASDConcrete3D", 1, 3e7, .2, *CURVES, "-implex")
    ops.nDMaterial("PlateFiber", 2, 1)


def _not_native():
    ops.nDMaterial("ASDConcrete3D", 1, 3e7, .2, *CURVES, "-implex")
    ops.nDMaterial("PlateFromPlaneStress", 2, 1, 1.25e7)


def _strained():
    wall()
    ops.NDTest("CommitState", 2)   # alone: after a wipe, SetStrain reads the element that was active before it, which is gone (#1494)


def _solid():
    ops.nDMaterial("ElasticIsotropic", 2, 3e7, .2)


REFUSED = {
    "a search across": (_plate_fiber, (2, 2, .1, 2, .1), ("layer 1", "PlateFiber", "PlateFromPlaneStress")),
    "not native": (_not_native, (2, 2, .1, 2, .1), ("layer 1", "plane-stress view of material 1", "-implex -nativePlaneStress")),
    "strained before": (_strained, (2, 2, .1, 2, .1), ("layer 1, material 2", "strained already")),
    "a solid law": (_solid, (1, 2, .1), ("layer 1", "PlateFromPlaneStress over ElasticIsotropic", "section LayeredShell")),
    "the second layer": (lambda: (wall(), _solid_at(40)), (2, 2, .1, 40, .1), ("layer 2, material 40",)),
    "no material": (wall, (2, 2, .1, 77, .1), ("layer 2, material 77", "no nDMaterial")),
    "a thickness below zero": (wall, (2, 2, .1, 2, -.1), ("layer 2", "thickness")),
    "no thickness at all": (wall, (2, 2, 0., 4, 0.), ("no thickness",)),
    "a word missing": (wall, (3, 2, .1, 2, .1), ("one material and one thickness",)),
    "a word too many": (wall, (1, 2, .1, 2), ("one material and one thickness",)),
    "no layer": (wall, (0, 2, .1), ("one layer",)),
}


def _solid_at(tag):
    ops.nDMaterial("ElasticIsotropic", tag, 3e7, .2)


@pytest.mark.parametrize("case", list(REFUSED))
def test_refused_with_a_reason(case, capfd):
    make, words, said = REFUSED[case]
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    make()
    capfd.readouterr()
    with pytest.raises(Exception):
        ops.section(NEW, 10, *words)
    text = capfd.readouterr().err
    for word in said:
        assert word in text, text
    assert "UnknownMovableObject" not in text


def test_layer_of_no_thickness():
    """A parametric deck can have bars of no area: as LayeredShell, the section takes the layer, and it does not count."""
    got = []
    for name, t in ((OLD, 0.), (NEW, 0.), (NEW, None)):
        patch(name, lambda: wall(*OWNER) and [2, .05, 2, .05, *((4, t) if t is not None else ()), 2, .05], 1)
        got.append([x for _ in range(6) if ops.analyze(1) == 0 for x in ops.eleForce(1)])
    assert len(got[0]) == 6 * 24 and np.allclose(got[0], got[1], rtol=1e-10, atol=1e-8) and np.allclose(got[1], got[2], rtol=1e-10, atol=1e-8)


def test_short_form():
    """tag, number of layers, one material, the whole thickness."""
    got = []
    for layers in ([2, .05] * 4, None):
        patch(NEW, lambda: wall(*OWNER) and (layers or [2, .05] * 4), 1)
        if layers is None:
            ops.section(NEW, 99, 4, 2, .2)
            for e in (1, 2, 3, 4):
                ops.remove("element", e)
            for e, n in enumerate((1, 2, 4, 5)):
                ops.element("ASDShellQ4", e + 1, n, n + 1, n + 4, n + 3, 99)
        out = []
        for _ in range(4):
            assert ops.analyze(1) == 0
            out.append(ops.eleForce(1))
        got.append(out)
    assert np.allclose(got[0], got[1], rtol=1e-12)


# ---------------------------------------------------------------- threads
@pytest.mark.parametrize("layup", ["planes, ASDSteel1D", "Hysteretic", "mixed"])
def test_threads(layup):
    """The same bits with one and with four threads, and the section says what its bars say."""
    many = min(4, ops.ladrunoThreads(1024))
    ops.ladrunoThreads(1)
    if many < 2:
        pytest.skip("one hardware thread, or a build without OpenMP")
    got = []
    for n in (1, many):
        patch(NEW, layup, 2)
        ops.ladrunoThreads(n)
        try:
            got.append(go(6))
        finally:
            ops.ladrunoThreads(1)
    assert np.array_equal(*got)


# ---------------------------------------------------------------- one section alone, if the build can hold one (#1764)
alone = pytest.mark.skipif(not hasattr(ops, "SectionTest"), reason="this build has no SectionTest (#1764)")
SIZE = np.array([FT * .2] * 3 + [FT * .2 ** 2 / 6] * 3 + [FT * .2] * 2)
K0 = np.sqrt(np.array([3e7 * .2] * 3 + [3e7 * .2 ** 3 / 12] * 3 + [1.25e7 * .2] * 2))
FULL = np.array([1.5e-3] * 3 + [1.5e-2] * 3 + [3e-4] * 2)


class One:
    def __init__(self, name=None, layup=None, h=None):
        if h is None:
            ops.wipe()
            ops.model("basic", "-ndm", 3, "-ndf", 6)
            section(name, LAYUPS[layup]() if isinstance(layup, str) else layup())
            h = ops.SectionTest("new", 10)
        self.h = h

    def __getattr__(self, verb):
        def ask(*a):
            r = ops.SectionTest(verb, self.h, *a)
            return np.array(r) if verb in ("force", "tangent", "initial") or (verb == "strain" and not a) else r
        return ask

    def step(self, e):
        assert self.strain(*e) == 0
        f = self.force(), self.tangent()
        assert self.commit() == 0
        return f

    def walk(self, p):
        r = [self.step(e) for e in p]
        return np.array([x / SIZE for x, _ in r]), np.array([x.reshape(8, 8) / np.outer(K0, K0) for _, x in r])


def path(seed, n=STEPS + 3):
    t = np.arange(1, n + 1)[:, None] / STEPS
    r = np.random.default_rng(seed)
    a, b, c = (r.uniform(-1, 1, 8) for _ in range(3))
    return FULL * (a * t + .5 * b * np.sin(4 * t) + c * t * t)


@alone
@pytest.mark.parametrize("layup", [x for x in LAYUPS if x != "regularized"])
def test_section_equal(layup):
    for seed in range(1, 9):
        f, D = One(OLD, layup).walk(path(seed))
        g, B = One(NEW, layup).walk(path(seed))
        assert apart(f, g) < 1e-10 and apart(D, B) < 1e-10


@alone
@pytest.mark.parametrize("seed", [1, 2, 3])
@pytest.mark.parametrize("layup", ["planes, ASDSteel1D", "isotropic, Steel02", "clock step", "mixed", "Steel01"])
def test_section_state(layup, seed):
    """Rules B, C and D: the initial tangent, the answers at once after a revert, after a start and after a restore, and a copy."""
    p = path(seed)
    s = One(NEW, layup)
    k0 = s.initial()
    assert np.allclose(k0, One(OLD, layup).initial(), rtol=1e-12)
    s = One(NEW, layup)
    ref = s.walk(p)[0]
    assert np.array_equal(s.initial(), k0), "the initial tangent is that of virgin layers"

    s = One(NEW, layup)
    s.walk(p[:STEPS])
    held = One(h=ops.SectionTest("new", 10))                         # the same walk, not a copy: getCopy of Steel02 is virgin
    held.walk(p[:STEPS])
    e, rec = s.strain(), s.save()
    assert held.strain(*e, "-held") == 0
    f, D = held.force() / SIZE, held.tangent()                       # the committed point of the next step, no time passed
    s.strain(*(4 * p[STEPS]))
    s.force()
    s.revert()
    assert np.array_equal(s.strain(), e)
    assert apart(s.force() / SIZE, f) < 1e-12 and np.allclose(s.tangent(), D, rtol=1e-12, atol=1e-6)
    assert s.strain(*(float("nan") if i == 3 else x for i, x in enumerate(e))) != 0, "a strain that is not a number is refused"
    assert np.array_equal(s.strain(), e), "and leaves the strain as it was"
    assert np.isnan(s.force()).all() and np.isnan(s.tangent()).all(), "but there is no answer to it"
    s.revert()
    assert apart(s.force() / SIZE, f) < 1e-12 and np.allclose(s.tangent(), D, rtol=1e-12, atol=1e-6)
    assert s.strain(*(float("inf"), *e[1:])) != 0                    # and the next finite strain is one like any other
    assert apart(s.walk(p[STEPS:])[0], ref[STEPS:]) < 1e-9

    n = One(h=ops.SectionTest("restore", rec))
    assert np.array_equal(n.strain(), e) and apart(n.force() / SIZE, f) < 1e-12 and np.allclose(n.tangent(), D, rtol=1e-12, atol=1e-6)
    assert np.array_equal(n.initial(), k0)
    assert apart(n.walk(p[STEPS:])[0], ref[STEPS:]) < 1e-9
    assert ops.SectionTest("restore", rec, s.h) == s.h
    assert apart(s.walk(p[STEPS:])[0], ref[STEPS:]) < 1e-9

    s.start()
    assert not s.force().any() and np.allclose(s.tangent(), k0, rtol=1e-12)
    assert np.array_equal(s.walk(p)[0], ref)

    s = One(NEW, layup)
    s.walk(p[:STEPS])
    c = One(h=s.copy())
    s.walk(-p[:3])
    c = c.walk(p[STEPS:])[0]
    if "ASDSteel1D" in layup:                                        # a copy of Steel02 is virgin, whatever holds it
        assert np.array_equal(c, ref[STEPS:])


@alone
def test_section_codes():
    """Rule D: LADRUNO_MATERIAL_REFUSED is for a strain that no layer gets. The limit of -implexControl keeps its own code."""
    codes = []
    for name in (OLD, NEW):
        s = One(name, lambda: wall(*OWNER, "-implexControl", .2, 0.))
        codes.append([(s.strain(*e), s.commit())[0] for e in path(1)])
    assert set(codes[1]) == {0, -10}
    assert [c != 0 for c in codes[0]] == [c != 0 for c in codes[1]], "LayeredShell gives the sum over its layers, at the same steps"
    assert s.strain(*[float("nan")] * 8) == -33086


@alone
@pytest.mark.parametrize("bar", ["Steel02", "Steel01"])
def test_section_parameter(bar):
    """Rule B: the initial tangent follows the modulus, in both forms of the parameter; the copies keep theirs."""
    for words, value, new, changed in ((("v",), .1, {"v": .1}, (0, 3, 6)), (("fiber", "1", "E"), 2e7, {"E": 2e7}, (0,))):
        fresh = One(NEW, lambda: _other(changed, new, bar)).initial()
        s = One(NEW, lambda: wall(bar=bar))
        k0, c = s.initial(), One(h=s.copy())
        s.walk(path(1)[:STEPS])
        ops.SectionTest("update", s.parameter(*words), value)
        assert np.allclose(s.initial(), fresh, rtol=1e-12, atol=1e-6) and not np.allclose(k0, fresh, rtol=1e-2)
        assert np.array_equal(c.initial(), k0)


def _other(changed, new, bar):
    layers = wall(bar=bar)
    concrete(31, **new)
    for k in changed:
        layers[2 * k] = 32
    return layers


@alone
def test_section_shares_no_answer():
    a = One(NEW, "mixed")
    a.walk(path(1)[:5])
    b = One(h=ops.SectionTest("new", 10))
    b.strain(*path(2)[3])
    assert not any(ops.SectionTest("shared", a.h, b.h))


# ---------------------------------------------------------------- the sums, without OpenSees
_HERE = os.path.dirname(os.path.abspath(__file__))
_SRC = os.path.join(os.path.dirname(_HERE), "SRC", "material")
_LAYERS = os.path.join(_SRC, "section", "LadrunoLayerKernel.h")
_POINT = os.path.join(_SRC, "nD", "LadrunoASDConcretePSKernel.h")
MUTANTS = {   # name: (header, text, its replacement, the check that has to fail)
    "moment_without_arm": (_LAYERS, "N[i] += f; M[i] += z * f; }\n  }\n  void addBar", "N[i] += f; M[i] += f; }\n  }\n  void addBar", "fold"),
    "fold_from_zero": (_LAYERS, "d[i] = E[i] - En[i];", "d[i] = E[i];", "fold"),
    "curvature_sign": (_LAYERS, "K[i + 8 * (j + 3)] = -B[k];", "K[i + 8 * (j + 3)] = B[k];", "tangent"),
    "inclined_bar_as_axis": (_LAYERS, "C[3 * i + j] = E * m[i] * m[j];", "C[3 * i + j] = i == j ? E * m[i] * m[j] : 0.0;", "tangent"),
    "drive_ignored": (_POINT, "if (drive) {", "if (false) {", "the damage of the strain from outside"),
    "drive_of_the_other": (_POINT, "o.xtTrial = drive[0];", "o.xtTrial = drive[1];", "own driving strain handed in, steps that differ"),
}


@pytest.mark.parametrize("name", ["as it is", *MUTANTS])
def test_sums_and_drive(name, tmp_path):
    gpp = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if name in MUTANTS:
        header, old, new, fails = MUTANTS[name]
        with open(header, encoding="utf-8", newline="") as fh:
            src = fh.read().replace("\r\n", "\n")
        assert src.count(old) == 1, (name, src.count(old))
        (tmp_path / os.path.basename(header)).write_text(src.replace(old, new), encoding="utf-8")
    if gpp is None:
        pytest.skip("no C++ compiler available")
    exe = str(tmp_path / "check.exe")
    cc = subprocess.run([gpp, "-O1", "-std=c++17", "-Wall", "-Werror", "-ffp-contract=off", "-I", str(tmp_path), "-I", os.path.join(_SRC, "nD"),
                         "-I", os.path.join(_SRC, "section"), os.path.join(_HERE, "ladruno_layered_shell_check.cpp"), "-o", exe, *cxx_runtime_flags()],
                        stdin=subprocess.DEVNULL, capture_output=True, text=True)
    assert cc.returncode == 0, cc.stderr[-3000:]
    rr = subprocess.run([exe], stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=120)
    bad = [x for x in rr.stdout.splitlines() if x.startswith("FAIL ")]
    if name in MUTANTS:
        assert rr.returncode != 0 and any(fails in x for x in bad), rr.stdout
    else:
        assert rr.returncode == 0 and not bad and "LAYERED SHELL CHECK: PASS" in rr.stdout, rr.stdout
