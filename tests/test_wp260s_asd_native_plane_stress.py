"""WP-260s: `-nativePlaneStress` on ASDConcrete3D -implex, inside OpenSees.

With the flag, `getCopy("PlaneStress")` returns LadrunoASDConcretePS, which evaluates the same law without the
out-of-plane iterations of the generic wrapper. `nDMaterial PlaneStress $tag $asd3d` still builds the wrapper, flag or
not, so both run in one build and one process.

The law itself is compared over some 10^5 commits by tests/test_wp260s_asd_ps_kernel_cpp.py. Here: the way in (parser,
copies, sections, elements), the clocks, the database, reset, threads, and a wall.

A state with a zero principal stress has no unique tangent (round-off picks the sign), so the strain paths below stay
away from uniaxial stress.
"""
import os
import random
import subprocess
import sys

import pytest

_DIST_BIN = os.environ.get("LADRUNO_DIST_BIN") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "dist", "bin")
if os.path.isdir(_DIST_BIN) and _DIST_BIN not in sys.path:
    sys.path.insert(0, _DIST_BIN)

from _testbed import ops                              # noqa: E402
from _testbed import asd_implex_decks as decks        # noqa: E402
from _testbed.subprocess_run import pinned_child      # noqa: E402

pytestmark = [pytest.mark.zone_a]

FT = 3.64
NATIVE = ("-nativePlaneStress",)
CLOCKS = [None, "step"]
OPTIONS = {
    "deck": ("-crackPlanes", 4, 4, 45.0, "-autoRegularization", 6.37755),
    "isotropic": ("-autoRegularization", 6.37755, "-cdf", 0.4),
    "viscous": ("-crackPlanes", 3, 5, 30.0, "-eta", 0.3, "-implexAlpha", 0.8),
}
XY = [(0.0, 0.0), (150.0, 0.0), (150.0, 150.0), (0.0, 150.0)]


def _concrete(tag, *extra, clock=None, implex=True):
    ops.nDMaterial("ASDConcrete3D", tag, decks.E_C, 0.2, *decks.LAWS,
                   *(["-implex", *decks.clock_args(clock)] if implex else []), *extra)


def _analysis():
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-11, 60, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def _panel(view, extra, clock):
    """A 150 mm quad, base fixed, one top corner driven in shear and tension; the other corner is free."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    _concrete(1, *extra, *(NATIVE if view == "native" else ()), clock=clock)
    mat = 1
    if view != "native":
        ops.nDMaterial("PlaneStress", 2, 1)
        mat = 2
    for i, xy in enumerate(XY, 1):
        ops.node(i, *xy)
    ops.fix(1, 1, 1)
    ops.fix(2, 1, 1)
    ops.element("quad", 1, 1, 2, 3, 4, 200.0, "PlaneStress", mat)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.sp(3, 1, 0.004)
    ops.sp(3, 2, 0.002)
    ops.pattern("Plain", 2, 1)      # apart from the sp's: a pattern with both cannot be restored from a database
    ops.load(4, 2.0e3, -5.0e3)
    _analysis()


def _answers(names=("stress", "tangent", "damage", "equivalentPlasticStrain", "cw", "implexError")):
    return {(gp, n): [float(v) for v in ops.eleResponse(1, "material", str(gp), n)] for gp in (1, 2, 3, 4) for n in names}


def _gap(a, b):
    """Largest difference: stress in ft, tangent in E, the rest as it is."""
    unit = {"stress": FT, "tangent": decks.E_C}
    assert a.keys() == b.keys() and all(len(a[k]) == len(b[k]) > 0 for k in a)
    return max(abs(x - y) / unit.get(k[1], 1.0) for k in a for x, y in zip(a[k], b[k]))


def _run_panel(view, extra, clock, sched, *, db=None, save_at=None, reset=False, tag_taken=False):
    _panel(view, extra, clock)
    if reset:
        assert ops.analyze(6) == 0
        ops.reset()
        ops.setTime(0.0)
        ops.wipeAnalysis()
        _analysis()
    rows = []
    for i, d in enumerate(sched):
        if i == save_at:                 # into an empty model: the materials come from the broker and recvSelf alone
            ops.database("File", db)
            ops.save(1)
            ops.wipe()
            ops.model("basic", "-ndm", 2, "-ndf", 2)
            if tag_taken:                # by a concrete with another law
                ops.nDMaterial("ASDConcrete3D", 1, decks.E_C, 0.2, "-Te", *decks.TE, "-Ts", *decks.TS[:3],
                               *(1.5 * t for t in decks.TS[3:]), "-Td", *decks.TD, "-Ce", *decks.CE, "-Cs", *decks.CS,
                               "-Cd", *decks.CD, "-implex", *extra)
            ops.database("File", db)
            ops.restore(1)
            _analysis()
        ops.integrator("LoadControl", d)
        assert ops.analyze(1) == 0, (view, clock, i)
        rows.append({**_answers(), (0, "disp"): ops.nodeDisp(4)})
    ops.wipe()
    return rows


SCHED = [1.0] * 12 + [0.25] * 4 + [2.0] * 3 + [-1.0] * 8 + [1.0] * 8      # changes of size, unloading, reloading


@pytest.mark.parametrize("clock", CLOCKS)
@pytest.mark.parametrize("options", sorted(OPTIONS))
def test_panel_equals_the_wrapper(options, clock):
    a = _run_panel("wrapper", OPTIONS[options], clock, SCHED)
    b = _run_panel("native", OPTIONS[options], clock, SCHED)
    assert max(v[0] for r in a for k, v in r.items() if k[1] == "damage") > 0.5, "the panel does not crack"
    worst = max(_gap(x, y) for x, y in zip(a, b))
    assert worst < 1.0e-6, worst


@pytest.mark.parametrize("clock", CLOCKS)
@pytest.mark.parametrize("save_at", [7, 14, 21])
def test_database_round_trip(clock, save_at, tmp_path):
    a = _run_panel("native", OPTIONS["deck"], clock, SCHED)
    b = _run_panel("native", OPTIONS["deck"], clock, SCHED, db=str(tmp_path / "db"), save_at=save_at)
    # the restored domain is assembled in another order, so round-off, not bits
    assert max(_gap(x, y) for x, y in zip(a, b)) < 1.0e-9


@pytest.mark.parametrize("view", ["wrapper", "native"])
def test_restore_keeps_the_law_of_the_file(view, tmp_path):
    """The model that reads the database already has another concrete under the same tag. With `-autoRegularization` the
    3D law finds its original by tag in a table of the process, and the native point did so too."""
    a = _run_panel(view, OPTIONS["deck"], "step", SCHED)
    b = _run_panel(view, OPTIONS["deck"], "step", SCHED, db=str(tmp_path / "db"), save_at=14, tag_taken=True)
    assert max(_gap(x, y) for x, y in zip(a, b)) < 1.0e-9


def test_reset_starts_again():
    a = _run_panel("native", OPTIONS["deck"], "step", SCHED)
    b = _run_panel("native", OPTIONS["deck"], "step", SCHED, reset=True)
    assert max(_gap(x, y) for x, y in zip(a, b)) < 1.0e-9


def test_the_flag_is_in_use_and_its_outputs_say_so():
    """`-avg` averages over all the planes of the 3D law. The native material does not have them and refuses."""
    _panel("native", OPTIONS["deck"], "step")
    assert ops.analyze(12) == 0
    assert len(ops.eleResponse(1, "material", "1", "damage")) == 2
    assert not ops.eleResponse(1, "material", "1", "damage", "-avg")
    assert not ops.eleResponse(1, "material", "1", "crackInfo", 1.0, 0.0, 1.0)
    assert len(ops.eleResponse(1, "material", "1", "crackPattern")) == 9
    _panel("wrapper", OPTIONS["deck"], "step")
    assert ops.analyze(12) == 0
    assert len(ops.eleResponse(1, "material", "1", "damage", "-avg")) == 2
    ops.wipe()


def test_parameters_reach_the_material():
    """E and the time increments, updated in mid history, as in the wrapper."""
    def run(view):
        _panel(view, OPTIONS["viscous"], None)
        ops.parameter(1, "element", 1, "E")
        ops.parameter(2, "element", 1, "dTime")
        rows = []
        for i in range(16):
            if i == 5:
                ops.updateParameter(1, 0.8 * decks.E_C)
            if i > 9:
                ops.updateParameter(2, 1.0 + 0.1 * i)
            assert ops.analyze(1) == 0
            rows.append(_answers())
        ops.wipe()
        return rows
    a, b = run("wrapper"), run("native")
    assert max(_gap(x, y) for x, y in zip(a, b)) < 1.0e-6


# ------------------------------------------------------------------------------------------------ parser
def _make(*opts, implex=True):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    _concrete(1, *opts, implex=implex)


def test_parser():
    _make(*NATIVE)
    with pytest.raises(Exception):
        _make(*NATIVE, implex=False)
    ops.wipe()


_HISTORY = """
import opensees as ops
from _testbed import asd_implex_decks as decks
ops.model("basic", "-ndm", 3, "-ndf", 6)
ops.nDMaterial("ASDConcrete3D", 1, decks.E_C, 0.2, *decks.LAWS, "-implex", "-nativePlaneStress")
ops.nDMaterial("PlateFromPlaneStress", 2, 1, 11910.0)
print("VIRGIN accepted")
ops.NDTest("SetStrain", 1, 1.0e-6, 0.0, 0.0, 0.0, 0.0, 0.0)
ops.NDTest("CommitState", 1)
try:
    ops.nDMaterial("PlateFromPlaneStress", 3, 1, 11910.0)
except Exception:
    print("LOADED refused")
"""


def test_a_point_with_a_history_is_refused():
    """A plane-stress copy starts from zero. Of a 3D material that `NDTest` has loaded it is refused, and
    `PlateFromPlaneStress` passes that on: it used to keep a null pointer, and the first section crashed. In a fresh
    process, because `NDTest` on this material crashes after a `wipe` (#1494)."""
    argv, env = pinned_child(["-c", _HISTORY])
    p = subprocess.run(argv, stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding="utf-8", errors="replace",
                       env=env, timeout=300)
    assert "VIRGIN accepted" in p.stdout and "LOADED refused" in p.stdout and p.returncode == 0, (p.stdout, p.stderr[-2000:])


# ------------------------------------------------------------------------------------------------ Tcl point driver
def _tcl_exe():
    exe = os.environ.get("LADRUNO_TCL_EXE") or os.path.join(_DIST_BIN, "OpenSees.exe" if os.name == "nt" else "OpenSees")
    return exe if os.path.isfile(exe) else None


def _tcl(tmp_path, text):
    deck = tmp_path / "point.tcl"
    deck.write_text(text, encoding="ascii")
    p = subprocess.run([_tcl_exe(), str(deck)], stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding="utf-8",
                       errors="replace", timeout=300, cwd=str(tmp_path), env=dict(os.environ, LADRUNO_OPENSEES_QUIET="1"))
    return p.stdout + "\n" + p.stderr


@pytest.mark.skipif(_tcl_exe() is None, reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
def test_point_driver_and_views(tmp_path):
    """Random strain paths through `ndTest`, the wrapper beside the native material; and the other views of a flagged
    material: the generic ones, with one warning, and none at all from the plane-stress copy."""
    rnd = random.Random(260)
    law = f"{decks.E_C} 0.2 " + " ".join(map(str, decks.LAWS)) + " -implex -implexClock step -crackPlanes 4 4 45.0"
    text = ["model testNDMaterial", f"nDMaterial ASDConcrete3D 1 {law} -nativePlaneStress", "nDMaterial PlaneStress 2 1",
            "nDMaterial PlateFromPlaneStress 3 1 11910.0", "nDMaterial PlateFromPlaneStress 4 2 11910.0"]
    for path in range(12):
        e, strains = [0.0] * 3, []
        for k in range(40):
            if k % 10 == 0:
                d = [rnd.gauss(0.0, 2.0e-5) for _ in range(3)]
            e = [x + y for x, y in zip(e, d)]
            strains.append(" ".join(repr(x) for x in e))
        for tag, view, tail in ((1, "PlaneStress", ""), (2, "PlaneStress", ""), (3, "PlateFiber", " 0.0 0.0"),
                                (4, "PlateFiber", " 0.0 0.0")):
            text.append(f"ndTest material {tag} {view}")
            for s in strains:
                text += [f"ndTest strain {s}{tail}", f'puts "OUT {tag} [ndTest getStress] [ndTest getTangent]"',
                         "ndTest commit", f'puts "OUT {tag} [ndTest getStress]"']
    text += ['puts "ORDER [ndTest material 1 ThreeDimensional] [ndTest material 1 PlaneStress2D]"',
             "ndTest material 1 PlateFiber", "ndTest material 1 PlateFiber", 'puts "DONE"']
    out = _tcl(tmp_path, "\n".join(text) + "\n")
    rows = {t: [[float(x) for x in ln.split()[2:]] for ln in out.splitlines() if ln.startswith(f"OUT {t} ")] for t in range(1, 5)}
    assert "DONE" in out and "ORDER 6 3" in out, out[-2000:]
    for a, b, n in ((1, 2, 3), (3, 4, 5)):
        assert len(rows[a]) == len(rows[b]) == 12 * 80, out[-2000:]
        worst = 0.0
        for x, y in zip(rows[a], rows[b]):
            assert len(x) == len(y)
            worst = max(worst, *(abs(p - q) / (FT if i < n else decks.E_C) for i, (p, q) in enumerate(zip(x, y))))
        assert worst < 1.0e-6, (a, b, worst)
    assert max(abs(r[0]) for r in rows[1]) > 1.0, "the paths do not load the point"
    assert out.count("'-nativePlaneStress' has no effect here") == 1, out[-2000:]


@pytest.mark.skipif(_tcl_exe() is None, reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
@pytest.mark.parametrize("use, warns", [
    ("ndTest material 1 PlaneStress", 0), ("nDMaterial PlateFromPlaneStress 2 1 11910.0", 0),
    ("ndTest material 1 BeamFiber2dPS", 0),                                       # made from a plane-stress copy
    ("ndTest material 1 BeamFiber", 1), ("nDMaterial InitStrain 2 1 0.0", 1), ("nDMaterial PlateFiber 2 1", 1),
    ("ndTest material 1 ThreeDimensional", 1)])
def test_warning_where_the_flag_does_nothing(tmp_path, use, warns):
    law = f"{decks.E_C} 0.2 " + " ".join(map(str, decks.LAWS)) + " -implex"
    out = _tcl(tmp_path, "\n".join(["model testNDMaterial", f"nDMaterial ASDConcrete3D 1 {law} -nativePlaneStress", use,
                                    use.replace(" 2 1", " 3 1"), "puts DONE", ""]))      # twice: one warning is enough
    assert "DONE" in out and out.count("'-nativePlaneStress' has no effect here") == warns, out[-2000:]


# ------------------------------------------------------------------------------------------------ wall
@pytest.mark.parametrize("drilling, band", [((), 1.0e-6), (("-drillingNL",), 0.01)], ids=["linear", "nonlinear"])
def test_wall(drilling, band):
    """The WP-260 wall in ASDShellQ4 + LayeredShell + PlateFromPlaneStress. With `-drillingNL` the base shear of the
    wrapper itself moves by up to 1.2 % when the preload changes in the tenth digit: the element forms a damage from the
    ratio of two round-off errors (#1415). Hence the two bands."""
    seen = {}

    def flags(o, n):
        seen["stored"] = {o.eleResponse(e, "material", str(g), "answersStored")[0] for e in range(1, n + 1) for g in range(1, 5)}

    shell = ("-noeas", *drilling)
    a = decks.wall(ops, "step", nsteps=12, shell=shell)
    b = decks.wall(ops, "step", nsteps=12, shell=shell, extra=NATIVE, after_preload=flags)
    assert seen["stored"] == {1.0}, "the element cannot use the stored answers of the section (WP-308)"
    assert max(b["its"]) <= 3, b["its"]
    assert b["damage"] > 0.9
    for i, (x, y) in enumerate(zip(a["shear"], b["shear"]), 1):
        assert y == pytest.approx(x, rel=band), (i, a["shear"], b["shear"])


def test_wall_threads_equal_serial():
    """The same bits on 4 element threads as on 1 (MKL on one thread, in fresh processes), and the loop ran on 4."""
    here = os.path.dirname(os.path.abspath(ops.__file__))
    script = os.path.join(os.path.dirname(os.path.abspath(decks.__file__)), "asd_implex_decks.py")
    digest, log = {}, {}
    for threads in (1, 4):
        argv, env = pinned_child([script, here, "wall_native", str(threads), "step"])
        env.pop("LADRUNO_EXPECT_OPENSEES", None)          # the script checks the directory itself
        env["MKL_NUM_THREADS"] = "1"
        p = subprocess.run(argv, stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding="utf-8",
                           errors="replace", env=env, timeout=600)
        out = [ln.split()[1] for ln in p.stdout.splitlines() if ln.startswith("DIGEST ")]
        assert p.returncode == 0 and len(out) == 1, (p.stdout[-1500:], p.stderr[-3000:])
        digest[threads], log[threads] = out[0], p.stderr
    if "built WITHOUT LADRUNO_OPENMP" in log[4]:
        pytest.skip("binary built with LADRUNO_OPENMP=OFF")
    if (os.cpu_count() or 1) < 4:
        pytest.skip("fewer than 4 hardware threads")
    assert "element update loop THREADED on 4 threads" in log[4], log[4][-3000:]
    assert digest[4] == digest[1]
