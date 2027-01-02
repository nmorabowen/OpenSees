"""WP-1776: `-nativePlaneStress` on LadrunoRCConcrete, inside OpenSees.

With the option, the PlaneStress view has the stress across the layer equal to zero by construction
(LadrunoRCPlaneStressKernel.h) and does not search for the strain across. Without it nothing changes, so both views run
in one build and one process.

The law is compared point by point by tests/test_wp1776_rc_plane_form_cpp.py. Here: the way in (parser, copies, sections,
elements), the responses, revert, a refused trial, the database, reset, the tangent switch, threads and a wall.

A state with a zero principal stress has no unique tangent (round-off picks the sign), so the strain paths below stay
away from uniaxial stress.
"""
import glob
import math
import os
import re
import struct
import subprocess

import pytest

from _testbed import ops
from _testbed import rc_implex_decks as decks
from _testbed.subprocess_run import pinned_child

pytestmark = [pytest.mark.zone_a]

E, FT = decks.E, decks.FT
NATIVE = ("-nativePlaneStress",)
# the compression curve of the shared decks, and a tension curve that falls fast, so that tension stiffening has something to carry
_TE, _TS = [0.0, FT / E, 5.0e-4, 4.0e-3], [0.0, FT, 0.5, 0.05]
LAWS = [*decks.LAWS[:decks.LAWS.index("-Te")], "-Te", *_TE, "-Ts", *_TS, "-Td", 0.0, 0.0, *(1.0 - y / (E * x) for x, y in zip(_TE[2:], _TS[2:]))]
TS = ("-tensStiff", "vc")
SHEAR = ("-crackSpacing", 120.0, "-agg", 16.0)
OPTIONS = {
    "plain": (),
    "beta": ("-beta", "-lublinerReduced"),
    "floor": ("-beta", *TS, "-crackedNu", 0.0),
    "floor_strain_gate": ("-beta", "-tensStiff", "cm", "-crackGate", "strain"),
    "interlock": ("-beta", "-interlock", *SHEAR),
    "xcrack": ("-beta", *TS, "-xcrack", *SHEAR),
    "vc": ("-beta", *TS, "-crackShearLaw", "vc", *SHEAR),
    "length": ("-beta", "-autoRegularization", 50.0),
    "implex": ("-implex", "-beta", "-autoRegularization", 50.0),
    "implex_floor": ("-implex", "-beta", *TS),
    "implex_step": ("-implex", "-implexClock", "step", *TS, "-cyclic", *SHEAR),
}
NAMES = ("stress", "strain", "tangent", "damage", "beta", "eps1", "betaShear", "crackState", "crackShear", "xcrackState", "implexError",
         "nuCracked", "tangentMode")
XY = [(0.0, 0.0), (150.0, 0.0), (150.0, 150.0), (0.0, 150.0)]
SCHED = [1.0] * 12 + [0.25] * 4 + [2.0] * 3 + [-1.0] * 8 + [0.97] * 8
# changes of size, unloading, reloading. It does not come back to the largest strain exactly: there round-off chooses the tangent


def _concrete(tag, extra, unit=1.0, laws=LAWS):
    """unit: stresses are in MPa / unit."""
    stress, out = False, []
    for v in laws:
        if isinstance(v, str):
            stress = v in ("-Cs", "-Ts")
        out.append(v / unit if stress and not isinstance(v, str) else v)
    ops.nDMaterial("LadrunoRCConcrete", tag, E / unit, decks.NU, *out, *extra)


def _analysis(tol=1.0e-11):
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", tol, 60, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def _panel(extra, unit=1.0):
    """A 150 mm quad, base fixed, one top corner driven in shear and tension; the other corner is free."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    _concrete(1, extra, unit)
    for i, xy in enumerate(XY, 1):
        ops.node(i, *xy)
    ops.fix(1, 1, 1)
    ops.fix(2, 1, 1)
    ops.element("quad", 1, 1, 2, 3, 4, 200.0, "PlaneStress", 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.sp(3, 1, 0.004)
    ops.sp(3, 2, 0.002)
    ops.pattern("Plain", 2, 1)      # apart from the sp's: a pattern with both cannot be restored from a database
    ops.load(4, 2.0e3 / unit, -5.0e3 / unit)
    _analysis()


def _answers(names=NAMES):
    return {(gp, n): [float(v) for v in ops.eleResponse(1, "material", str(gp), n)] for gp in (1, 2, 3, 4) for n in names}


def _gap(a, b, skip=()):
    """Largest difference: stress in ft, tangent in E, strains in ft / E, the rest as it is."""
    unit = {"stress": FT, "tangent": E, "strain": FT / E, "eps1": FT / E}
    assert a.keys() == b.keys() and all(len(a[k]) == len(b[k]) > 0 for k in a)
    worst = (0.0, "")
    for k in a:
        if k[1] in skip:
            continue
        for x, y in zip(a[k], b[k]):
            size = FT if k[1] == "crackShear" else unit.get(k[1], 1.0)
            worst = max(worst, (abs(x - y) / size, str(k)))
    return worst


def _run(extra, sched=SCHED, *, db=None, save_at=None, reset=False, tag_taken=False, hook=None, names=NAMES):
    _panel(extra)
    if reset:
        assert ops.analyze(6) == 0
        ops.reset()
        ops.setTime(0.0)
        ops.wipeAnalysis()
        _analysis()
    rows = []
    for i, d in enumerate(sched):
        if hook:
            hook(i)
        if i == save_at:                 # into an empty model: the materials come from the broker and recvSelf alone
            ops.database("File", db)
            ops.save(1)
            ops.wipe()
            ops.model("basic", "-ndm", 2, "-ndf", 2)
            if tag_taken:                # by a concrete with another law
                _concrete(1, ("-nativePlaneStress", "-betaC", 400.0, "-beta"), laws=[v * 1.3 if isinstance(v, float) and v > 1 else v for v in LAWS])
            ops.database("File", db)
            ops.restore(1)
            _analysis()
        ops.integrator("LoadControl", d)
        assert ops.analyze(1) == 0, (extra, i)
        rows.append({**_answers(names), (0, "disp"): ops.nodeDisp(4)})
    ops.wipe()
    return rows


def _worst(a, b, skip=()):
    assert len(a) == len(b) > 0
    return max(_gap(x, y, skip) for x, y in zip(a, b))


# ------------------------------------------------------------------------------------------------ one element
@pytest.mark.parametrize("options", sorted(OPTIONS))
def test_panel_equals_the_view_with_the_search(options):
    """Every response. The tangent is compared with -dualTangent, where both are the derivative of the law; the secants differ
    in the rotation of the principal axes."""
    for dual in ((), ("-dualTangent",)):
        a = _run((*OPTIONS[options], *dual))
        b = _run((*OPTIONS[options], *dual, *NATIVE))
        assert max(v[0] for r in a for k, v in r.items() if k[1] == "damage") > 0.5, "the panel does not crack"
        # today's view leaves the tangent of the implicit law after a commit of -implex in the default mode, and its crack shear
        # below 1e-9 ft is not a number to compare
        worst = _worst(a, b, skip=() if dual else ("tangent",))
        assert worst[0] < 1.0e-6, (dual, worst)


def test_the_option_is_in_use():
    """The default secant of the two views differs once the principal axes turn."""
    a, b = _run(OPTIONS["beta"]), _run((*OPTIONS["beta"], *NATIVE))
    assert max(abs(x - y) / E for p, q in zip(a, b) for g in (1, 2, 3, 4) for x, y in zip(p[g, "tangent"], q[g, "tangent"])) > 1.0e-3


@pytest.mark.parametrize("options", ["floor", "xcrack", "implex_floor", "length"])
@pytest.mark.parametrize("save_at", [0, 7, 21])           # 0: saved before the curves are scaled to the element (`length`)
@pytest.mark.parametrize("tag_taken", [False, True], ids=["empty", "tag_taken"])
def test_database_round_trip(options, save_at, tag_taken, tmp_path):
    a = _run((*OPTIONS[options], *NATIVE))
    b = _run((*OPTIONS[options], *NATIVE), db=str(tmp_path / "db"), save_at=save_at, tag_taken=tag_taken)
    worst = _worst(a, b)               # the restored domain is assembled in another order, so round-off, not bits
    assert worst[0] < 1.0e-8, worst


def test_a_saved_state_has_its_own_version(tmp_path):
    """The record has the size of the other views and another meaning, so a build from before the option must refuse it: the version,
    the first number of the record, is 100 higher with the option."""
    seen = {}
    for name, extra in (("off", ()), ("on", NATIVE)):
        _panel((*OPTIONS["floor"], *extra))
        assert ops.analyze(3) == 0
        ops.database("File", str(tmp_path / name))
        ops.save(1)
        ops.wipe()
        for path in glob.glob(str(tmp_path / name) + ".VECs.*.1"):
            n = int(path.split(".")[-2])
            with open(path, "rb") as fh:
                raw = fh.read()
            for at in range(4, len(raw), 4 + 8 * n):                           # after one integer: an integer tag and the vector
                v = struct.unpack_from(f"{min(n, 6)}d", raw, at + 4)
                if n > 200 and v[1] == 1.0 and v[4] == E:                      # tag and modulus of the material
                    seen.setdefault(name, []).append(v[0])
    assert len(seen["off"]) == len(seen["on"]) == 4, seen
    assert len(set(seen["off"])) == 1 and {v + 100.0 for v in seen["off"]} == set(seen["on"]), seen


def test_restored_points_share_their_constants(tmp_path, capfd):
    """Into memory that another model has used. Points that do not find the constants of an equal point make their own, and the time
    of a restore then grows with the square of their number."""
    def quads():
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        _concrete(1, (*OPTIONS["floor"], *NATIVE))
        for j in range(21):
            for i in range(21):
                ops.node(1 + i + 21 * j, float(i), float(j))
        for j in range(20):
            for i in range(20):
                a = 1 + i + 21 * j
                ops.element("quad", 1 + i + 20 * j, a, a + 1, a + 22, a + 21, 1.0, "PlaneStress", 1)
    ops.wipe()
    quads()
    ops.database("File", str(tmp_path / "db"))
    ops.save(1)
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    _concrete(7, OPTIONS["xcrack"])
    ops.section("LayeredShell", 7, 3, 7, 50.0, 7, 50.0, 7, 50.0)
    for j in range(11):
        for i in range(11):
            ops.node(1 + i + 21 * j, float(i), float(j), 0.0)
    for j in range(10):
        for i in range(10):
            a = 1 + i + 21 * j
            ops.element("ASDShellQ4", 1 + i + 20 * j, a, a + 1, a + 22, a + 21, 7)
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.database("File", str(tmp_path / "db"))
    ops.restore(1)
    shared = []
    for e in (1, 200, 400):
        capfd.readouterr()
        ops.printModel("-ele", e)
        out = capfd.readouterr()
        shared += re.findall(r"constants shared by (\d+) points", out.out + out.err)
    ops.wipe()
    assert shared == ["1600"] * 3


def test_restore_gives_back_the_committed_stress(tmp_path):
    """After the restore the Domain sends the committed strain once more. So neither -implex, where that is a new extrapolation,
    nor -xcrack, where the wear of a step acts in the next one, can be compared here; the test above covers them."""
    for options in ("floor", "vc"):
        _panel((*OPTIONS[options], *NATIVE))
        assert ops.analyze(15) == 0
        names = [n for n in NAMES if n != "tangent"]
        before = _answers(names)
        ops.database("File", str(tmp_path / options))
        ops.save(1)
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.database("File", str(tmp_path / options))
        ops.restore(1)
        assert _gap(before, _answers(names))[0] < 1.0e-12
    ops.wipe()


@pytest.mark.parametrize("options", ["floor", "implex"])
def test_reset_starts_again(options):
    a = _run((*OPTIONS[options], *NATIVE))
    b = _run((*OPTIONS[options], *NATIVE), reset=True)
    assert _worst(a, b)[0] < 1.0e-9


@pytest.mark.parametrize("options", ["floor", "vc", "implex"])
def test_a_refused_step_leaves_nothing(options):
    """A strain of 1e10 and more is refused, the step fails, and the run goes on as if it had not been tried. The stress read after
    the failed step is the committed one."""
    seen = []

    def hook(i):
        if i in (9, 20):
            before = _answers(("stress", "crackState", "damage"))
            ops.integrator("LoadControl", 1.0e15 if i == 9 else -1.0e15)
            assert ops.analyze(1) != 0
            seen.append(_gap(before, _answers(("stress", "crackState", "damage")))[0])

    a = _run((*OPTIONS[options], *NATIVE, "-implexClock", "step") if "-implex" in OPTIONS[options] else (*OPTIONS[options], *NATIVE))
    b = _run((*OPTIONS[options], *NATIVE, "-implexClock", "step") if "-implex" in OPTIONS[options] else (*OPTIONS[options], *NATIVE), hook=hook)
    assert len(seen) == 2 and max(seen) < 1.0e-9, seen
    assert _worst(a, b)[0] < 1.0e-8


@pytest.mark.parametrize("element", ["quad", "SSPquad"])
def test_a_refusal_fails_the_step_by_itself(element, capfd):
    """Every displacement is given and the test accepts any iterate, so nothing but the refusal can fail the step. The quad passes
    on the code of the trial. SSPquad drops it, and the Domain drops the code of a commit: there the refusal must be declared."""
    _panel((*OPTIONS["floor"], *NATIVE))
    ops.remove("element", 1)
    ops.element(element, 1, 1, 2, 3, 4, *((200.0, "PlaneStress", 1) if element == "quad" else (1, "PlaneStress", 200.0)))
    ops.remove("loadPattern", 2)
    ops.fix(4, 1, 1)
    ops.node(5, 0.0, 0.0)
    ops.node(6, 0.0, 0.0)
    ops.fix(5, 1, 1)
    ops.fix(6, 0, 1)
    ops.uniaxialMaterial("Elastic", 9, 1.0)
    ops.element("zeroLength", 2, 5, 6, "-mat", 9, "-dir", 1)                # one equation
    ops.wipeAnalysis()
    _analysis()
    ops.test("FixedNumIter", 2)
    where = ("material", "1") if element == "quad" else ()

    def stress():
        return [float(v) for v in ops.eleResponse(1, *where, "stress")]
    assert ops.analyze(3) == 0
    before = stress()
    capfd.readouterr()
    ops.integrator("LoadControl", 1.0e15)
    assert ops.analyze(1) != 0
    err = capfd.readouterr().err
    assert ("REFUSED this commit" in err) == (element == "SSPquad"), err
    assert stress() == pytest.approx(before, rel=1.0e-9)
    ops.integrator("LoadControl", 1.0)
    assert ops.analyze(1) == 0 and stress() != pytest.approx(before, rel=1.0e-3)
    ops.wipe()


@pytest.mark.parametrize("options", ["xcrack", "implex"])
def test_a_step_that_does_not_converge_is_taken_back(options):
    """ShellMITC4 sends no strain after a failed step, so what is read is what the material took back itself."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    _concrete(1, (*OPTIONS[options], "-dualTangent", *NATIVE))
    ops.nDMaterial("PlateFromPlaneStress", 2, 1, E / 2.4)
    _shell(2, element=("ShellMITC4",))
    for _ in range(8):
        ops.integrator("LoadControl", 0.5)
        assert ops.analyze(1) == 0

    def read():
        return {(f, n): [float(v) for v in ops.eleResponse(1, "material", "1", "fiber", f, n)]
                for f in ("1", "6") for n in ("stress", "strain", "damage", "crackState", "eps1")}
    before = read()
    ops.test("NormDispIncr", 1.0e-30, 2, 0)
    ops.integrator("LoadControl", 1.0)
    assert ops.analyze(1) != 0
    after = read()
    ops.wipe()
    for k in before:
        if k[1] != "strain":                     # the section gives the strain of its last trial
            assert before[k][:3] == after[k][:3], (k, before[k], after[k])      # the two stresses after these are of the wrapper


def test_a_failed_step_after_a_restore_gives_back_the_saved_stress(tmp_path):
    """The stress is saved too: under -implex it is not the one that the committed strain gives in a new trial."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    _concrete(1, (*OPTIONS["implex"], "-implexClock", "step", *NATIVE))
    ops.nDMaterial("PlateFromPlaneStress", 2, 1, E / 2.4)
    _shell(2, element=("ShellMITC4",))
    for d in (0.5,) * 8:
        ops.integrator("LoadControl", d)
        assert ops.analyze(1) == 0

    def read():
        return [float(v) for f in ("1", "6") for v in ops.eleResponse(1, "material", "1", "fiber", f, "stress")[:3]]
    before = read()
    ops.database("File", str(tmp_path / "db"))
    ops.save(1)
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.database("File", str(tmp_path / "db"))
    ops.restore(1)
    _analysis(1.0e-30)
    ops.integrator("LoadControl", 1.0)
    ops.test("NormDispIncr", 1.0e-30, 2, 0)
    assert ops.analyze(1) != 0
    after = read()
    ops.wipe()
    assert max(map(abs, before)) > 0.1 * FT and after == before


def test_the_error_control_of_implex_speaks(capfd):
    _panel((*OPTIONS["implex"], "-implexControl", 1.0e-3, 0.01, *NATIVE))
    capfd.readouterr()
    assert ops.analyze(12) == 0
    worst = max(ops.eleResponse(1, "material", str(g), "implexError")[0] for g in (1, 2, 3, 4))
    err = capfd.readouterr().err
    ops.wipe()
    assert "IMPL-EX error" in err and "reduce the step size" in err, (worst, err[-500:])


def test_the_tangent_switch():
    """`setParameter ... dualTangent`: on and off in mid history, against the view with the search. The answer does not move."""
    def run(extra):
        def hook(i):
            if i in (5, 16):
                ops.setParameter("-val", 1.0 if i == 5 else 0.0, "-ele", 1, "dualTangent")
        return _run(extra, hook=hook)
    a, b = run(OPTIONS["floor"]), run((*OPTIONS["floor"], *NATIVE))
    assert _worst(a, b, skip=("tangent",))[0] < 1.0e-6
    assert _worst(a[5:16], b[5:16])[0] < 1.0e-6            # the tangents too while it is on
    assert b[10][1, "tangentMode"] == [1.0, 3.0] and b[20][1, "tangentMode"] == [0.0, 0.0]


# ------------------------------------------------------------------------------------------------ units
@pytest.mark.parametrize("native", [(), NATIVE], ids=["search", "plane"])
@pytest.mark.parametrize("sides", ["free", "sheared"])
def test_the_same_answer_in_pascals(native, sides):
    """#1775: the limit on the tensile measure was 1e-9 in whatever unit. With free sides the stress along them is zero but for
    round-off, which in Pa is above 1e-9, and the compressed concrete cracked."""
    def run(unit):
        _panel(("-beta", *TS, "-dualTangent", *native), unit)
        if sides == "free":
            ops.wipe()
            ops.model("basic", "-ndm", 2, "-ndf", 2)
            _concrete(1, ("-beta", *TS, "-dualTangent", *native), unit)
            for k, xy in enumerate(XY, 1):
                ops.node(k, *xy)
                ops.fix(k, int(xy[0] == 0.0), int(xy[1] == 0.0))
            ops.element("quad", 1, 1, 2, 3, 4, 200.0, "PlaneStress", 1)
            ops.timeSeries("Linear", 1)
            ops.pattern("Plain", 1, 1)
            ops.sp(2, 1, 0.01)
            ops.sp(3, 1, 0.01)
            _analysis(1.0e-12)
        rows = []
        for d in [-1.0] * 20 if sides == "free" else [-1.0] * 10 + [1.0] * 24:
            ops.integrator("LoadControl", d)
            assert ops.analyze(1) == 0
            rows.append({k: [x * unit for x in v] for k, v in _answers(("stress",)).items()} | _answers(("damage",)))
        ops.wipe()
        return rows
    assert _worst(run(1.0), run(1.0e-6))[0] < 1.0e-6


# ------------------------------------------------------------------------------------------------ parser
def _make(*extra):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    _concrete(1, extra)


def test_parser(capfd):
    _make(*NATIVE)
    _make(*NATIVE, "-addonPlane", "membrane")
    for order in ((*NATIVE, "-addonPlane", "spatial"), ("-addonPlane", "spatial", *NATIVE)):
        capfd.readouterr()
        with pytest.raises(Exception):
            _make(*order)
        err = capfd.readouterr().err
        assert "-nativePlaneStress" in err and "-addonPlane spatial" in err, err
    _make("-addonPlane", "spatial")
    ops.wipe()


def test_a_curve_with_an_infinite_effective_stress_is_refused(capfd):
    """Flat at the strength, then down to zero with damage 1. The elastic branch ends at the strength only to round-off, and where the
    two differ by a few bits the last effective stress is infinite. The search takes the curve and returns nan past its end."""
    def make(e, ft, last, *extra):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.nDMaterial("LadrunoRCConcrete", 1, e, 0.2, *LAWS[:LAWS.index("-Te")], "-Te", ft / e, 5.0e-4, 2.0e-3, 8.0e-3, "-Ts", ft, ft, 0.3 * ft, 0.0,
                       "-Td", 0.0, 0.0, 0.5, last, *extra)
    for e, ft in ((25000.0, 3.2), (28000.0, 3.8), (30000.0, 3.9)):
        make(e, ft, 1.0)
        make(e, ft, 0.999, *NATIVE)
        capfd.readouterr()
        with pytest.raises(Exception):
            make(e, ft, 1.0, *NATIVE)
        err = capfd.readouterr().err
        assert "infinite effective stress" in err and "last damage below 1" in err, err
    make(25000.0, 3.0, 1.0, *NATIVE)                          # the same shape where no round-off is left
    ops.wipe()


# ------------------------------------------------------------------------------------------------ shells
def _shell(mat, strip=(2.0e-4, 1.0e-3), element=("ASDShellQ4", "-noeas")):
    """One ASDShellQ4 in membrane tension, shear and bending, on a layered section with bars."""
    for i, (x, y) in enumerate(XY, 1):
        ops.node(i, x, y, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(4, 1, 1, 1, 1, 1, 1)
    ops.uniaxialMaterial("Hysteretic", 9, *decks.HYST)
    ops.nDMaterial("PlateRebar", 8, 9, 0.0)
    ops.section("LayeredShell", 1, 6, mat, 30.0, 8, 1.0, mat, 30.0, mat, 30.0, 8, 1.0, mat, 30.0)
    ops.element(element[0], 1, 1, 2, 3, 4, 1, *element[1:])
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n in (2, 3):
        ops.fix(n, 0, 0, 0, 1, 0, 1)
        ops.sp(n, 1, 0.15 * strip[0] * 100)
        ops.sp(n, 5, strip[1])
    ops.load(3, 0.0, 6.0e3, 0.0, 0.0, 0.0, 0.0)
    _analysis(1.0e-8)


def _shell_run(extra, wrap, sched=(0.5,) * 12 + (-0.5,) * 6 + (0.48,) * 6):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    _concrete(1, (*extra, "-dualTangent"), laws=decks.LAWS)        # with LAWS the step at which it cracks through has two equilibria
    if wrap:
        ops.nDMaterial("PlateFromPlaneStress", 2, 1, E / 2.4)
    _shell(2 if wrap else 1)
    rows = []
    for d in sched:
        ops.integrator("LoadControl", d)
        assert ops.analyze(1) == 0
        rows.append({(g, f"stress {f}"): [float(v) for v in ops.eleResponse(1, "material", str(g), "fiber", str(f), "stress")]
                     for g in (1, 3) for f in (1, 3, 4, 6)})
    stored = {ops.eleResponse(1, "material", str(g), "answersStored")[0] for g in (1, 2, 3, 4)}
    cracked = max(ops.eleResponse(1, "material", str(g), "fiber", "1", "damage")[0] for g in (1, 2, 3, 4))
    ops.wipe()
    return rows, stored, cracked


@pytest.mark.parametrize("options", ["beta", "xcrack", "implex"])
def test_layered_shell_through_plate_from_plane_stress(options):
    a, _, _ = _shell_run(OPTIONS[options], True)
    b, stored, cracked = _shell_run((*OPTIONS[options], *NATIVE), True)
    assert stored == {1.0}, "the element cannot use the stored answers of the section (WP-308)"
    assert cracked > 0.5
    worst = _worst(a, b)
    assert worst[0] / FT < 1.0e-6, worst


_COPY = """
import opensees as ops
from _testbed import rc_implex_decks as decks
import test_wp1776_rc_native_plane_stress as t
import sys
opts = {"implicit": ["-beta", "-tensStiff", "vc"], "implex": ["-implex", "-beta"],
        "length": ["-beta", "-autoRegularization", 50.0, "-lch", 100.0]}[sys.argv[1]]
ops.model("basic", "-ndm", 3, "-ndf", 6)
ops.nDMaterial("LadrunoRCConcrete", 1, decks.E, decks.NU, *t.LAWS, *opts, "-nativePlaneStress")
ops.nDMaterial("PlateFromPlaneStress", 2, 1, 12500.0)
def point(k):
    ops.NDTest("SetStrain", 2, 6.0e-5 * k, -2.0e-5 * k, 3.0e-5 * k, 0.0, 0.0, 0.0)
ops.node(5, 0.0, 0.0, 0.0)
ops.node(6, 0.0, 0.0, 0.0)
ops.uniaxialMaterial("Elastic", 9, 1.0)
ops.element("zeroLength", 2, 5, 6, "-mat", 9, "-dir", 1)              # one equation
ops.fix(5, 1, 1, 1, 1, 1, 1)
ops.fix(6, 0, 1, 1, 1, 1, 1)
def analysis():
    ops.constraints("Transformation"); ops.numberer("Plain"); ops.system("FullGeneral"); ops.test("NormDispIncr", 1e-12, 30, 0)
    ops.algorithm("Newton"); ops.integrator("LoadControl", 1.0); ops.analysis("Static")
def clock(dt):                                             # the material reads the time step of the last analysis
    ops.integrator("LoadControl", dt)
    assert ops.analyze(1) == 0
analysis()
for k, dt in ((2, 1.0), (4, 1.0), (6, 1.0), (8, 1.0), (9, 0.5), (3, 2.0), (10, 0.5)):       # loaded, partly unloaded, and on
    clock(dt)
    point(k)
    ops.NDTest("CommitState", 2)
ops.section("LayeredShell", 1, 3, 2, 50.0, 2, 50.0, 2, 50.0)          # copies of a point that has cracked
xy = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
for i, (x, y) in enumerate(xy, 1):
    ops.node(i, x, y, 0.0)
ops.element("ASDShellQ4", 1, 1, 2, 3, 4, 1, "-noeas")
ops.timeSeries("Constant", 1)
ops.pattern("Plain", 1, 1)
for i, (x, y) in enumerate(xy, 1):
    for dof, v in ((1, 6.0e-5 * x), (2, 3.0e-5 * x - 2.0e-5 * y), (3, 0.0), (4, 0.0), (5, 0.0), (6, 0.0)):
        ops.sp(i, dof, 3.5 * v)
ops.wipeAnalysis()
analysis()
clock(0.375)                                               # 0.75 of the step before the copies were made
point(3.5)                                                 # inside what it has seen: a virgin copy gives another stress
ops.NDTest("CommitState", 2)
def show(name, stress, *rest): print(name, *[repr(float(v)) for v in (*stress[:3], *rest)], flush=True)
show("COMMIT", ops.NDTest("GetStress", 2), *ops.NDTest("GetResponse", 2, "damage"), *ops.NDTest("GetResponse", 2, "implexError"))
show("SHELL", *[ops.eleResponse(1, "material", "1", "fiber", "1", "stress")], *ops.eleResponse(1, "material", "1", "fiber", "1", "damage"),
     *ops.eleResponse(1, "material", "1", "fiber", "1", "implexError"))
"""


@pytest.mark.parametrize("case", ["implicit", "implex", "length"])
def test_a_copy_carries_the_state(case):
    """In a fresh process, because `NDTest` is a driver of its own. Copies of a point that has cracked, under -implex with time steps
    that change (the clock of the extrapolation is state too: it shows in the error of -implex), and with curves already scaled."""
    argv, env = pinned_child(["-c", _COPY, case])
    env["PYTHONPATH"] = os.pathsep.join([os.path.dirname(os.path.abspath(__file__)), env["PYTHONPATH"]])
    p = subprocess.run(argv, stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding="utf-8", errors="replace", env=env, timeout=300)
    row = {ln.split()[0]: [float(v) for v in ln.split()[1:]] for ln in p.stdout.splitlines() if ln.split()[:1] and ln.split()[0] in ("COMMIT", "SHELL")}
    assert p.returncode == 0 and len(row) == 2, (p.stdout, p.stderr[-2000:])
    assert max(map(abs, row["COMMIT"][:3])) > 0.1 and row["COMMIT"][3] > 0.1 and (row["COMMIT"][5] > 1.0e-4) == (case == "implex"), row
    # a copy that had begun as a virgin would give the elastic stress or another crack history
    assert all(abs(x - y) < 1.0e-9 for x, y in zip(row["SHELL"], row["COMMIT"])), row


def test_a_plate_fiber_copy_keeps_the_search_and_says_so():
    """LayeredShell on the material itself: PlateFiber points, one message, and the answers of the material without the option."""
    script = ("import test_wp1776_rc_native_plane_stress as t\n"
              "a, _, _ = t._shell_run(t.OPTIONS['beta'], False)\nb, _, _ = t._shell_run((*t.OPTIONS['beta'], *t.NATIVE), False)\n"
              "print('GAP', t._worst(a, b)[0] / t.FT)\n")
    argv, env = pinned_child(["-c", script])
    env["PYTHONPATH"] = os.pathsep.join([os.path.dirname(os.path.abspath(__file__)), env["PYTHONPATH"]])
    p = subprocess.run(argv, stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding="utf-8", errors="replace", env=env, timeout=300)
    gap = [float(ln.split()[1]) for ln in p.stdout.splitlines() if ln.startswith("GAP ")]
    assert p.returncode == 0 and len(gap) == 1, (p.stdout, p.stderr[-2000:])
    assert gap[0] < 1.0e-2              # the search starts elsewhere with the option (`nativePS` in LadrunoRCKernel.h), so not round-off
    assert p.stderr.count("This PlateFiber copy still searches") == 1, p.stderr[-2000:]


# ------------------------------------------------------------------------------------------------ a slab, bent both ways
def strip(extra, tol=1.0e-7, amps=(-6.0, 4.0, -14.0, 0.0), step=0.2):
    """Half of a strip clamped at both ends, 2.4 m x 0.3 m x 160 mm, four ASDShellQ4 with twelve layers, pushed down and pulled up at
    its middle. Returns the force of every step [kN], the iterations and the largest tensile damage."""
    fc, ft, e = 32.0, 2.6, 27000.0
    ce, cs = [0.0, 0.45 * fc / e, 0.0012, 0.0021, 0.007, 0.02], [0.0, 0.45 * fc, 0.8 * fc, fc, 0.3 * fc, 0.1 * fc]
    te, ts = [0.0, ft / e, 5.0e-4, 2.5e-3, 1.0e-2], [0.0, ft, 0.4 * ft, 0.1 * ft, 0.01 * ft]
    dam = [[0.0, 0.0, *(0.7 * (1.0 - y / (e * x)) for x, y in zip(a[2:], b[2:]))] for a, b in ((ce, cs), (te, ts))]
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.nDMaterial("LadrunoRCConcrete", 1, e, 0.18, "-Ce", *ce, "-Cs", *cs, "-Cd", *dam[0], "-Te", *te, "-Ts", *ts, "-Td", *dam[1],
                   "-beta", "-crackedNu", 0.0, "-crackGate", "damage", *extra)
    ops.nDMaterial("PlateFromPlaneStress", 2, 1, e / 2.36)
    ops.uniaxialMaterial("Steel02", 3, 430.0, 2.0e5, 0.01, 20.0, 0.925, 0.15)
    ops.nDMaterial("PlateRebar", 4, 3, 0.0)
    ops.nDMaterial("PlateRebar", 5, 3, 90.0)
    layers = [(2, 20.0), (4, 1.0), (5, 0.6), *[(2, 20.0)] * 6, (5, 0.6), (4, 1.0), (2, 20.0)]
    ops.section("LayeredShell", 1, len(layers), *[x for ly in layers for x in ly])
    for j in range(2):
        for i in range(5):
            ops.node(1 + i + 5 * j, 300.0 * i, 300.0 * j, 0.0)
    for i in range(4):
        ops.element("ASDShellQ4", 1 + i, 1 + i, 2 + i, 7 + i, 6 + i, 1, "-noeas", "-local", 1.0, 0.0, 0.0)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n in (1, 6):
        ops.fix(n, 1, 1, 1, 1, 1, 1)
    for n in (5, 10):
        ops.fix(n, 1, 0, 0, 0, 1, 1)
        ops.sp(n, 3, 1.0)
    _analysis(tol)
    at, force, its = 0.0, [], 0
    for target in amps:
        for k in range(round(abs(target - at) / step)):
            ops.integrator("LoadControl", math.copysign(step, target - at))
            assert ops.analyze(1) == 0, (extra, tol, len(force))
            its += ops.testIter()
            ops.reactions()
            force.append(2.0e-3 * (ops.nodeReaction(5, 3) + ops.nodeReaction(10, 3)))
        at = target
    damage = max(ops.eleResponse(e, "material", str(g), "fiber", str(f), "damage")[0] for e in (1, 4) for g in (1, 2, 3, 4) for f in (1, 12))
    ops.wipe()
    return force, its, damage


def test_a_slab_gives_one_answer_for_every_tolerance_and_tangent():
    """With -implex, where a converged step has one answer. Without the option this strip gives others: up to 3.4e-3 of the largest force at
    step 58, as the tolerance and the tangent change, because the search can leave a tensile threshold at a compressed point (quirk
    WP-1776, absolute limit). Nothing shows it at that step, only the extrapolation of the next ones."""
    runs = [strip(("-implex", "-implexClock", "step", *NATIVE, *tangent), tol) for tol in (1.0e-4, 1.0e-8) for tangent in ((), ("-dualTangent",))]
    ref, _, damage = runs[-1]
    assert damage > 0.5 and len(ref) == 240
    for force, _, _ in runs:
        assert max(abs(x - y) for x, y in zip(force, ref)) < 1.0e-6 * max(map(abs, ref))


# ------------------------------------------------------------------------------------------------ wall
@pytest.mark.parametrize("opts", ["dual", "full"])
def test_wall(opts):
    a = decks.wall(ops, decks.WALLS[opts], "step", nsteps=12)
    b = decks.wall(ops, [*decks.WALLS[opts], *NATIVE], "step", nsteps=12)
    assert a["ok"] and b["ok"] and b["damage"] > 0.9
    for i, (x, y) in enumerate(zip(a["shear"], b["shear"]), 1):
        assert y == pytest.approx(x, rel=1.0e-5), (i, a["shear"], b["shear"])


def test_wall_threads_equal_serial():
    """The same bits on 4 element threads as on 1 (MKL on one thread, in fresh processes), and the loop ran on 4."""
    script = ("import sys\nfrom _testbed import ops\nfrom _testbed import rc_implex_decks as d\n"
              "print('DIGEST', d.wall(ops, [*d.WALLS['full'], '-nativePlaneStress'], 'step', threads=int(sys.argv[1]), nsteps=6)['digest'])\n")
    digest, log = {}, {}
    for threads in (1, 4):
        argv, env = pinned_child(["-c", script, str(threads)])
        env["PYTHONPATH"] = os.pathsep.join([os.path.dirname(os.path.abspath(__file__)), env["PYTHONPATH"]])
        env["MKL_NUM_THREADS"] = "1"
        p = subprocess.run(argv, stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding="utf-8", errors="replace", env=env, timeout=600)
        out = [ln.split()[1] for ln in p.stdout.splitlines() if ln.startswith("DIGEST ")]
        assert p.returncode == 0 and len(out) == 1, (p.stdout[-1500:], p.stderr[-3000:])
        digest[threads], log[threads] = out[0], p.stderr
    if "built WITHOUT LADRUNO_OPENMP" in log[4]:
        pytest.skip("binary built with LADRUNO_OPENMP=OFF")
    if (os.cpu_count() or 1) < 4:
        pytest.skip("fewer than 4 hardware threads")
    assert "element update loop THREADED on 4 threads" in log[4], log[4][-3000:]
    assert digest[4] == digest[1]
