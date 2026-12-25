"""#1510: a debug hook leaves a matrix-free host as it found it.

`mpm debug tangentCheck`, `affineCheck`, `particleBlocks` and `assemble` look at the particle elements of the
assembled solver. A matrix-free host has none; the hook made them, with their grid nodes, and left them in the
Domain. From then on every `save` was refused until `mpm reset`, and the trial stress of the hook stayed in the
materials. The hook now works on copies of the materials and takes its elements and nodes away again.

The run with a hook is the run without it, bit for bit; so is a run restored from a save after the hook.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ladruno_mpm_admission_harness import _l, _named, _ops, _state, _try  # noqa: E402

pytestmark = pytest.mark.zone_a

E, NU, RHO = 2.0e6, 0.25, 1700.0
K, G = E / (3 * (1 - 2 * NU)), E / (2 * (1 + NU))
DT = {"implicit": 0.02, "quasiStatic": 0.1}
FIXED = 900                                              # an FE node outside the grid: the Domain is not only the host
MATERIALS = {
    "elastic": ("ElasticIsotropic", 1, E, NU),
    "DruckerPrager": ("DruckerPrager", 1, K, G, 2.0e3, 0.2, 0.1, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, RHO),
    "J2": ("LadrunoJ2", 1, K, G, "-iso", "voce", 4.0e3, 0.0, 0.0, 1.0e5),
}
# kN and t: the staged column of test_ladruno_mpm_matrixfree.py
SOILS = {
    "HS": ("LadrunoHS", 1, 35000.0, 35000.0, 105000.0, 0.5, 10.0, 38.0, 8.0,
           "-nu", 0.2, "-pref", 100.0, "-Rf", 0.9, "-OCR", 1.5, "-stage", 0),
    "SANISAND": ("LadrunoSANISAND", 1, 264.32, 0.3129, 0.6944, 1.3309, 0.71, 0.027, 0.83, 0.45, 101.0, 0.005,
                 1.3, 0.968, 3.5, 0.05, 5.75, 12.5, 1100.0, 2.0, "-Presidual", 10.0, "-maxSubsteps", 1000),
}


@pytest.fixture
def ops():
    o = _ops()
    yield o
    o.wipe()
    o.ladrunoThreads(1)


def _solver(ops, mode, matrix_free):
    if matrix_free:
        ops.mpm("mode", mode, "-matrixFree")
        ops.mpm("solver", "matrixFree", "-tol", 1.0e-10, "-newmark", 0.5, 0.25)
    else:
        ops.mpm("mode", mode)
    ops.wipeAnalysis()                                   # `assemble` reads it on either host
    ops.system("UmfPack")
    ops.numberer("RCM")
    ops.constraints("Transformation")
    ops.test("NormUnbalance", 1.0e-7, 40)
    ops.algorithm("Newton")
    if mode == "implicit":
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")
    else:
        ops.integrator("LoadControl", DT[mode])
        ops.analysis("Static")


def _deck(ops, mode="implicit", material="DruckerPrager", matrix_free=True, fbar=True):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.node(FIXED, 50.0, 50.0)
    ops.fix(FIXED, 1, 1)
    ops.nDMaterial(*MATERIALS[material])
    ops.timeSeries("Linear", 7)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.25, "-cells", 8, 6, "-basis", "gimp")
    ops.mpm("body", 1, "box", 0.0, 0.0, 1.5, 1.0, "-ppc", 2, "-mat", 1, "-rho", RHO)
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("fix", "xmin", "x")
    ops.mpm("gravity", 2.0, -9.81)
    if fbar:
        ops.mpm("antiLocking", "fbar")
    ops.mpm("gridvel", "foot", "box", 0.24, 0.99, 0.76, 1.01, "v", 0.0, -0.02)
    if mode == "quasiStatic":
        ops.mpm("timeSeries", 7)
    _solver(ops, mode, matrix_free)


def _steps(ops, mode, n):
    if ops.mpm("analyze", n, DT[mode]) != 0:
        raise RuntimeError("mpm analyze failed")


HOOKS = ("tangentCheck", "affineCheck", "particleBlocks", "assemble")


def _hook(ops, which, tmp, mode="implicit", s=1.0e-3):
    """The numbers of one hook. `s` sets its strains: 1e-3 is past the yield of MATERIALS."""
    path = str(Path(tmp) / "hook.json")
    if which == "tangentCheck":
        return _l(ops.mpm("debug", which, s, 1.0e-8))
    if which == "affineCheck":
        return _l(ops.mpm("debug", which, 2 * s, 4 * s, 0.0, -3 * s, 0.0, 0.0))
    if which == "particleBlocks":
        ops.mpm("debug", which, 5, path, s, 0.0, 0.0, 0.0, 0.0, 0.0)
    else:
        ops.mpm("debug", which, path, DT[mode])
    return json.loads(Path(path).read_text())


def _seen(ops):
    """Everything a script can read of the host and of the Domain."""
    s = _state(ops)
    for f in ("sigZZ", "antiLocking", "opening", "a", "R", "epsHat"):
        s[f] = _l(ops.mpm("particleData", f))
    s["condForce"] = _l(ops.mpm("condForce", "foot"))
    for w in ("acceptedSteps", "retries", "domainChanges", "connectivityChanges", "gridNodes", "g2p",
              "mfNewtonIters", "mfKrylovIters", "mfResEvals", "mfFdFallbacks", "failDump"):
        s[w] = ops.mpm("info", w)
    s["nodes"], s["elements"] = ops.getNodeTags(), ops.getEleTags()
    s["bounds"] = ops.nodeBounds()
    return s


def _wipe_and_restore(ops, db):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.database("File", db)
    ops.restore(1)


# --------------------------------------------------------------------------- #
#  The run and the save                                                       #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("hook", HOOKS)
@pytest.mark.parametrize("mode,material", [("implicit", m) for m in MATERIALS] + [("quasiStatic", "DruckerPrager")])
def test_the_run_does_not_see_the_hook(ops, mode, material, hook, tmp_path):
    """Before the first step and in the middle: nothing a script can read moved, the save works, the next steps are
    the ones of a run without the hook, and so are the steps after a restore."""
    if hook == "assemble" and mode == "quasiStatic":
        pytest.skip("`mpm debug assemble` needs mode implicit")
    n = 4 if mode == "implicit" else 2                   # the quasi-static block collapses at t = 0.55
    _deck(ops, mode, material)
    _steps(ops, mode, n)
    middle = _seen(ops)
    _steps(ops, mode, 2)
    end = _seen(ops)
    _deck(ops, mode, material)
    virgin = _seen(ops)
    _hook(ops, hook, tmp_path, mode)
    assert _seen(ops) == virgin
    _steps(ops, mode, n)
    assert _seen(ops) == middle
    _hook(ops, hook, tmp_path, mode)
    assert _seen(ops) == middle
    db = str(tmp_path / "db")
    ops.database("File", db)
    err, text = _try(lambda: ops.save(1))
    assert err is None, text
    _steps(ops, mode, 2)
    assert _seen(ops) == end
    _wipe_and_restore(ops, db)
    _steps(ops, mode, 2)
    after = _seen(ops)
    assert {k: after[k] for k in _state(ops)} == {k: end[k] for k in _state(ops)}


@pytest.mark.parametrize("material", list(SOILS))
@pytest.mark.parametrize("threads", [1, 4])
def test_the_soils_with_their_own_registers(ops, material, threads, tmp_path):
    """LadrunoHS counts its copies by tag and SANISAND has a class-wide stage: the hook makes and deletes copies of
    every particle, before and after the stage."""
    def run(hooks):
        ops.wipe()
        ops.ladrunoThreads(threads)
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.nDMaterial(*SOILS[material])
        ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.5, "-cells", 4, 6, "-basis", "bspline2")
        ops.mpm("body", 1, "box", 0.0, 0.0, 2.0, 3.0, "-ppc", 2, "-mat", 1, "-rho", 2.0)
        ops.mpm("fix", "xmin", "x")
        ops.mpm("fix", "xmax", "x")
        ops.mpm("fix", "ymin", "xy")
        ops.mpm("gravity", 0.0, -9.81)
        ops.mpm("massCutoff", 1.0e-6)
        _solver(ops, "implicit", True)
        assert ops.mpm("analyze", 3, 0.2) == 0
        if hooks:
            for h in HOOKS:
                _hook(ops, h, tmp_path, s=1.0e-5)
        ops.mpm("stage", 1, 1)
        ops.mpm("gridvel", "foot", "box", 0.5, 2.99, 1.5, 3.01, "v", 0.0, -0.002)
        assert ops.mpm("analyze", 1, 0.005) == 0
        if hooks:
            for h in HOOKS:
                _hook(ops, h, tmp_path, s=1.0e-5)
            ops.database("File", str(tmp_path / "db"))
            assert _try(lambda: ops.save(1))[0] is None
        assert ops.mpm("analyze", 2, 0.005) == 0
        return _seen(ops)

    end = run(False)
    assert run(True) == end
    _wipe_and_restore(ops, str(tmp_path / "db"))
    assert ops.mpm("analyze", 2, 0.005) == 0
    assert _state(ops) == {k: end[k] for k in _state(ops)}


# --------------------------------------------------------------------------- #
#  The hook                                                                   #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("hook", HOOKS)
@pytest.mark.parametrize("material", list(MATERIALS))
def test_the_numbers_are_those_of_the_assembled_host(ops, material, hook, tmp_path):
    """Before the first step the two hosts are in one state: the same bits. After some steps they agree to the
    tolerance of the two solvers, which they would not if the hook read a material without its history.
    (`assemble` gives no strain increment: a point on the yield surface is elastic or plastic there by a rounding.)"""
    first, later = {}, {}
    for mf in (True, False):
        _deck(ops, material=material, matrix_free=mf)
        first[mf] = _hook(ops, hook, tmp_path)
        _deck(ops, material=material, matrix_free=mf)
        _steps(ops, "implicit", 6)
        later[mf] = _hook(ops, hook, tmp_path)
        again = _hook(ops, hook, tmp_path)
        assert not mf or again == later[mf]
    if hook == "assemble" and material != "elastic":
        assert first[True] == first[False]
        return
    keys = ("K",) if hook == "particleBlocks" else ("A",) if hook == "assemble" else None
    if keys is None:
        assert first[True] == first[False]
        a, b = later[True], later[False]
        if hook == "tangentCheck":                       # the norm of the worst element, and how many there are
            a, b = [a[4], a[7]], [b[4], b[7]]
    else:
        first = {mf: [v for k in keys for row in d[k] for v in row] for mf, d in first.items()}
        assert first[True] == first[False]
        a, b = ([v for k in keys for row in d[k] for v in row] for d in (later[True], later[False]))
    top = max(map(abs, b))
    assert top > 0.0 and max(abs(x - y) for x, y in zip(a, b)) < 1.0e-4 * top


def test_the_hook_reads_the_history_of_J2(ops, tmp_path):
    """LadrunoJ2's own copy starts without its plastic strain; the hook must not use it. After yield the forces of an
    element that does not move are those of its particle's stress, which such a copy would not give."""
    _deck(ops, material="J2", fbar=False)
    _steps(ops, "implicit", 6)
    s = _state(ops)
    sig, n = s["sig"], len(s["sig"]) // len(s["V"])
    mises = [math.hypot(sig[n * p] - sig[n * p + 1], 2.0 * sig[n * p + n - 1]) for p in range(len(s["V"]))]
    p = mises.index(max(mises))
    assert mises[p] > 6.0e3                              # well past the first yield stress, 4e3
    before = _seen(ops)
    path = tmp_path / "blocks.json"
    ops.mpm("debug", "particleBlocks", p, str(path), *[0.0] * 6)
    assert _seen(ops) == before
    d = json.loads(path.read_text())
    sx, sy, t = sig[n * p], sig[n * p + 1], sig[n * p + n - 1]
    want = [f for (gx, gy), w in zip(d["dS"], d["S"])    # and the particle's weight
            for f in (d["V"] * (sx * gx + t * gy) - w * d["m"] * 2.0, d["V"] * (t * gx + sy * gy) + w * d["m"] * 9.81)]
    top = max(map(abs, want))
    assert max(abs(x - y) for x, y in zip(d["R_static"], want)) < 1.0e-9 * top


def test_a_hook_that_fails_leaves_nothing_either(ops, tmp_path):
    _deck(ops)
    _steps(ops, "implicit", 2)
    before = _seen(ops)
    err, _ = _try(lambda: ops.mpm("debug", "particleBlocks", 5, str(tmp_path / "no" / "such.json"), *[0.0] * 6))
    assert err is not None
    assert _seen(ops) == before
    ops.database("File", str(tmp_path / "db"))
    assert _try(lambda: ops.save(1))[0] is None
    _steps(ops, "implicit", 1)


# --------------------------------------------------------------------------- #
#  What hangs on the Domain                                                   #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("hook", HOOKS[:3])
def test_a_restore_in_place_still_reaches_the_live_host(ops, hook, tmp_path):
    """The Domain's stamp is the one before the hook, so a restore without `wipe` keeps the live objects, and with
    them the Parameters and recorders. (`assemble` links the user's analysis to its nodes: there it changes.)"""
    _deck(ops)
    _steps(ops, "implicit", 2)
    ops.database("File", str(tmp_path / "db"))
    ops.save(1)
    saved = _state(ops)
    ops.parameter(1, "loadPattern", 1, "nonassociativeTerm")
    _steps(ops, "implicit", 1)
    _hook(ops, hook, tmp_path)
    err, text = _try(lambda: ops.restore(1))
    assert err is None, text
    calls, released = _l(ops.mpm("debug", "restoreProbe"))
    assert (calls, released) == (1.0, float(len(saved["x"]) // 2)), text
    assert ops.getParamTags() == [1]
    assert _state(ops) == saved
    ops.updateParameter(1, 0.2)
    _steps(ops, "implicit", 1)


def test_a_plain_analysis_after_assemble(ops, tmp_path):
    """`assemble` numbers the grid nodes of the hook with the user's analysis. They are gone afterwards: the
    analysis must build its links again before it touches one."""
    _deck(ops)
    ops.node(901, 51.0, 50.0)
    ops.fix(901, 1, 1)
    ops.uniaxialMaterial("Elastic", 5, 1.0e3)
    ops.element("Truss", 1, FIXED, 901, 1.0, 5)
    _hook(ops, "assemble", tmp_path)
    _try(lambda: ops.analyze(1, 0.01))                   # no free DOF: it may refuse, and must not crash
    _hook(ops, "assemble", tmp_path)
    assert ops.getNodeTags() == [FIXED, 901] and ops.getEleTags() == [1]
    ops.remove("sp", 901, 1)
    ops.mass(901, 1.0, 1.0)
    ops.pattern("Plain", 5, 7)
    ops.load(901, 1.0, 0.0)
    assert ops.analyze(2, 0.01) == 0
    assert ops.nodeDisp(901, 1) != 0.0


@pytest.mark.parametrize("how", ["solver", "mode"])
def test_an_assembled_host_gives_its_elements_up(ops, how, tmp_path):
    """The other way to a matrix-free host with particle elements: a hook before the first step, while the host
    is assembled, and then `mpm solver matrixFree`."""
    _deck(ops)
    _steps(ops, "implicit", 3)
    ref = _state(ops)
    _deck(ops, matrix_free=False)
    _hook(ops, "tangentCheck", tmp_path)
    assert ops.getEleTags() != []                        # an assembled host keeps them: its step needs them
    if how == "mode":
        ops.mpm("mode", "implicit", "-matrixFree")
    ops.mpm("solver", "matrixFree", "-tol", 1.0e-10, "-newmark", 0.5, 0.25)
    assert ops.getEleTags() == [] and ops.getNodeTags() == [FIXED]
    _steps(ops, "implicit", 3)
    assert _state(ops) == ref
    ops.database("File", str(tmp_path / "db"))
    assert _try(lambda: ops.save(1))[0] is None


def test_two_phase_and_seam_rows_too(ops, tmp_path):
    """Neither can run matrix-free, but both take another path through the hook: it must clean that up as well."""
    _deck(ops)
    ops.mpm("twoPhase", 1, "-Kf", 2.2e7, "-poro", 0.4, "-rhoF", 1000.0, "-perm", 1.0e-6, 1.0e-6)
    ops.mpm("traction", "side", "xmax", 1.0, 0.0, 2.1, 1.0, 10.0, 0.0)
    before = _seen(ops)
    for h in HOOKS[:3]:
        _try(lambda: _hook(ops, h, tmp_path))            # noqa: B023  (refused or not)
        assert _seen(ops) == before, h
    _deck(ops)
    ops.node(901, 0.55, 0.55)
    ops.fix(901, 1, 1)
    ops.mpm("seam", "s", "-nodes", 901)
    before = _seen(ops), _l(ops.mpm("debug", "seam"))
    for h in HOOKS[:3]:
        assert _try(lambda: _hook(ops, h, tmp_path))[0] is None       # noqa: B023
        assert (_seen(ops), _l(ops.mpm("debug", "seam"))) == before, h


def test_mode_cannot_change_under_restored_elements(ops, tmp_path):
    """A pack saved after a hook and before the first step of an assembled host: the elements it brings hold the
    materials, so `mpm mode explicit` is refused, and `mpm solver matrixFree` takes them back first."""
    _deck(ops, matrix_free=False)
    _hook(ops, "tangentCheck", tmp_path)
    db = str(tmp_path / "db")
    ops.database("File", db)
    err, text = _try(lambda: ops.save(1))
    if err is not None:
        pytest.skip("this build does not save an assembled host before its first step: " + text[-200:])
    _wipe_and_restore(ops, db)
    err, text = _try(lambda: ops.mpm("mode", "explicit"))
    assert err is not None and _named(text, "mpm reset"), text
    ops.mpm("solver", "matrixFree", "-tol", 1.0e-10, "-newmark", 0.5, 0.25)
    assert ops.getEleTags() == []
    _steps(ops, "implicit", 3)
    got = _state(ops)
    _deck(ops)
    _steps(ops, "implicit", 3)
    assert _state(ops) == got
