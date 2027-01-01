"""WP-1483 (#1483): `mpm solver matrixFree -precond twoLevel`, node blocks around a coarse-grid correction.

The option changes how the linear systems are solved and nothing else, so a run with it must land where the run
without it does. The C++ half (tests/test_mpm_matrixfree_core_cpp.py) repeats the matrix check over every basis,
odd cell counts and a singular coarse matrix.
"""
from __future__ import annotations

import math
import os
import sys
from pathlib import Path

import numpy as np
import pytest

pytestmark = pytest.mark.zone_a

REPO = Path(__file__).resolve().parent.parent
BIN_DIR = Path(os.environ.get("LADRUNO_BIN", REPO / "dist" / "bin"))
if str(BIN_DIR) not in sys.path:
    sys.path.insert(0, str(BIN_DIR))

import opensees as ops

TWO = ("-precond", "twoLevel")
FROM_START = (*TWO, "-coarseAfter", 0)
FIELDS = ("x", "v", "V", "F", "R", "epsHat", "sigHat", "sig")
COUNTS = ("mfNewtonIters", "mfKrylovIters", "mfMatVecs", "mfResEvals", "mfCoarseBuilds", "mfCoarseFallbacks",
          "mfCoarseDofs")


def _slope(*opts, tol=1e-8):
    """An undrained 2D slope (LadrunoJ2, F-bar, 13 cells high): yielding spreads as its weight grows."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    E, h = 5.0e4, 1.25
    s = h / 2
    ops.nDMaterial("LadrunoJ2", 1, E / 1.2, E / 2.6, "-iso", "voce", math.sqrt(3.0) * 50.0, 0.0, 0.0, 0.0)
    ops.timeSeries("Path", 7, "-time", 0.0, 300.0, 1.0e9, "-values", 0.0, 1.0, 1.0)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", h, "-cells", 32, 14, "-basis", "gimp")
    ops.mpm("mode", "quasiStatic", "-matrixFree")
    ops.mpm("solver", "matrixFree", "-tol", tol, "-maxIter", 40, "-krylov", 150, *opts)
    n = 0
    for i in range(64):
        x = (i + 0.5) * s
        top = 15.0 if x <= 15.0 else 5.0 if x >= 25.0 else 30.0 - x
        k = 0
        while (k + 0.5) * s < top:
            n += 1
            ops.mpm("particle", n, 1, 1, 2.0, s * s, "-x", x, (k + 0.5) * s, "-lp", s / 2, s / 2)
            k += 1
    ops.mpm("fix", "xmin", "x"); ops.mpm("fix", "xmax", "x"); ops.mpm("fix", "ymin", "xy")
    ops.mpm("gravity", 0.0, -30.0); ops.mpm("timeSeries", 7); ops.mpm("antiLocking", "fbar")
    ops.mpm("cut", 2.0, 0)


def _footing3d(*opts):
    """A rigid footing pressed into Drucker-Prager soil (non-associated: unsymmetric tangent), F-bar, inertia."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    E, nu = 1.0e7, 0.3
    ops.nDMaterial("DruckerPrager", 1, E / (3 * (1 - 2 * nu)), E / (2 * (1 + nu)), 2.0e4, 0.25, 0.0,
                   0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1900.0)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, 0.0, "-h", 0.5, "-cells", 5, 4, 3, "-basis", "gimp")
    ops.mpm("body", 1, "box", 0.0, 0.0, 0.0, 2.5, 2.0, 1.5, "-ppc", 2, "-mat", 1, "-rho", 1900.0)
    ops.mpm("fix", "xmin", "x"); ops.mpm("fix", "xmax", "x")
    ops.mpm("fix", "ymin", "y"); ops.mpm("fix", "ymax", "y"); ops.mpm("fix", "zmin", "xyz")
    ops.mpm("gravity", 0.0, 0.0, -9.81); ops.mpm("antiLocking", "fbar")
    ops.mpm("gridvel", "foot", "box", 0.49, 0.49, 1.49, 1.51, 1.51, 1.51, "v", 0.0, 0.0, -0.2)
    ops.mpm("mode", "implicit", "-matrixFree")
    ops.mpm("solver", "matrixFree", "-tol", 1e-9, "-newmark", 0.5, 0.25, *opts)


def _slope3d(*opts):
    """A 3D J2 slope, 2.5 m cells with 2 particles along each edge, 2 cells wide, in the frame of its base."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    E, h = 5.0e4, 2.5
    s = h / 2
    ops.nDMaterial("LadrunoJ2", 1, E / 1.2, E / 2.6, "-iso", "voce", math.sqrt(3.0) * 50.0, 0.0, 0.0, 0.0)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, 0.0, "-h", h, "-cells", 16, 2, 7, "-basis", "gimp")
    ops.mpm("mode", "implicit", "-matrixFree")
    ops.mpm("solver", "matrixFree", "-tol", 1e-5, "-maxIter", 60, "-krylov", 200, "-newmark", 0.5, 0.25, *opts)
    n = 0
    for i in range(32):
        x = (i + 0.5) * s
        top = 15.0 if x <= 15.0 else 5.0 if x >= 25.0 else 30.0 - x
        k = 0
        while (k + 0.5) * s < top:
            for j in range(4):
                n += 1
                ops.mpm("particle", n, 1, 1, 2.0, s ** 3, "-x", x, (j + 0.5) * s, (k + 0.5) * s,
                        "-lp", s / 2, s / 2, s / 2)
            k += 1
    for face, comps in (("xmin", "x"), ("xmax", "x"), ("ymin", "y"), ("ymax", "y"), ("zmin", "xyz")):
        ops.mpm("fix", face, comps)
    ops.mpm("antiLocking", "fbar"); ops.mpm("massCutoff", 1e-6)


def _info():
    return {k: int(ops.mpm("info", k)) for k in COUNTS}


def _state():
    return {f: tuple(ops.mpm("particleData", f)) for f in FIELDS}


def _run(steps):
    """Newton iterations per step and the mean settlement after each."""
    y0 = np.array(ops.mpm("particleData", "x"))[1::2]
    newton, settle = [], []
    for dt in steps:
        a = _info()["mfNewtonIters"]
        assert ops.mpm("analyze", 1, dt) == 0
        newton.append(_info()["mfNewtonIters"] - a)
        settle.append(float(np.mean(y0 - np.array(ops.mpm("particleData", "x"))[1::2])))
    return newton, settle


def _yielded(model):
    """The share of the particles whose stress is on the yield surface, to 1 %."""
    if model is _slope:
        xx, yy, xy = np.array(ops.mpm("particleData", "sig")).reshape(-1, 3).T
        return float(np.mean(np.hypot(0.5 * (xx - yy), xy) > 0.99 * 50.0))
    t = np.array(ops.mpm("particleData", "sig")).reshape(-1, 6)
    i1 = t[:, :3].sum(axis=1)
    dev = np.sqrt((t[:, :3] ** 2).sum(axis=1) - i1 ** 2 / 3.0 + 2.0 * (t[:, 3:] ** 2).sum(axis=1))
    limit = math.sqrt(2.0 / 3.0) * 2.0e4 - 0.25 * i1
    return float(np.mean(dev > 0.99 * limit))


def test_same_run_with_fewer_iterations():
    """Newton within one iteration a step, settlements within 1e-5, and a third of the Krylov iterations."""
    steps = (50.0, 50.0, 25.0)
    _slope()
    n0, s0 = _run(steps)
    c0 = _info()
    assert c0["mfCoarseBuilds"] == 0 and c0["mfCoarseDofs"] == 0
    for opts, with_increments in ((FROM_START, True), ((*FROM_START, "-coarseIncrements", 0), False)):
        _slope(*opts)
        n1, s1 = _run(steps)
        c1 = _info()
        print(f"[WP-1483 slope {opts}] Newton {n0} -> {n1}, Krylov {c0['mfKrylovIters']} -> {c1['mfKrylovIters']}")
        assert all(abs(a - b) <= 1 for a, b in zip(n0, n1)), (n0, n1)
        assert np.allclose(s1, s0, rtol=1e-5, atol=0.0), (s0, s1)
        assert 3 * c1["mfKrylovIters"] < c0["mfKrylovIters"], (c0, c1)
        # WP-1500: one build serves several Newton iterates, and every step begins with its own
        assert len(steps) <= c1["mfCoarseBuilds"] < c1["mfNewtonIters"] and c1["mfCoarseFallbacks"] == 0, c1
        dofs = c1["mfCoarseDofs"]
        if with_increments:
            top = dofs
        else:
            assert dofs == top - 2                       # the two steps accepted before the last one
        assert int(ops.mpm("info", "mfWallCoarseUs")) > 0


@pytest.mark.parametrize("model, dt, ghost", [(_slope, 50.0, None), (_slope, 50.0, 0.01), (_footing3d, 0.02, None)])
def test_coarse_matrix_is_the_projected_product(model, dt, ghost):
    """Every entry of the assembled P^T K P against P^T (K (P x)) with the matrix-free product, yielded and F-bar.
    The check assembles without folding (WP-1500); the C++ check compares the folded matrix with this one."""
    model(*FROM_START)
    if ghost is not None:
        ops.mpm("emptyNodes", "ghost", ghost)
    assert ops.mpm("debug", "coarseCheck")[0] == -1.0
    ops.mpm("debug", "coarseCheck", 1)
    assert ops.mpm("analyze", 3, dt) == 0
    err = ops.mpm("debug", "coarseCheck")[0]
    print(f"[WP-1483 coarse matrix {model.__name__} ghost={ghost}] relative error {err:.1e}, yielded {_yielded(model):.2f}, {_info()}")
    assert _info()["mfCoarseBuilds"] >= 3 and 0.0 <= err < 1e-12       # one a step at least
    assert _yielded(model) > 0.02


def test_small_steps_after_sliding():
    """The merge of #1484 was held for this: in short dynamic steps the mass holds almost every mode of D^-1 K near
    1, a few light nodes at the moved surface stay near 2, and a damping that misses them makes the sweeps amplify
    (7 to 25 Krylov iterations per Newton iteration here, against 5 with node blocks and 2 with the right damping)."""
    per_newton = {}
    for name, opts in (("node blocks", ()), ("twoLevel", FROM_START)):
        _slope3d(*opts)
        for q in range(4):                               # the slope slides about 0.7 m under its own weight
            ops.mpm("gravity", 0.0, 0.0, -7.5 * (q + 1))
            assert ops.mpm("analyze", 1, 0.5) == 0
        per_newton[name] = []
        for q in range(6):
            ops.mpm("gravity", 9.0 * math.sin(4.0 * math.pi * 0.02 * (q + 1)), 0.0, -30.0)
            a = _info()
            assert ops.mpm("analyze", 1, 0.02) == 0
            b = _info()
            per_newton[name].append((b["mfKrylovIters"] - a["mfKrylovIters"])
                                    / (b["mfNewtonIters"] - a["mfNewtonIters"]))
        assert ops.mpm("info", "retries") == 0           # a lost attempt would enter the ratio (#1590)
    print(f"[WP-1483 small steps] Krylov per Newton {per_newton}")
    assert all(two <= off for two, off in zip(per_newton["twoLevel"], per_newton["node blocks"])), per_newton


def test_the_mode_decides_when_nothing_is_given():
    """#1625: at once in `quasiStatic`, after 80 iterations in `implicit`, bit for bit the run with that number. A given
    number holds in both modes, also when it is set again between two steps."""
    after = lambda: ops.mpm("debug", "matrixFreeConfig")[18]
    for model, dt, default, other in ((_slope, 50.0, 0, 80), (_slope3d, 0.5, 80, 0)):
        got = {}
        for name, opts in (("default", TWO), ("same", (*TWO, "-coarseAfter", default)), ("other", (*TWO, "-coarseAfter", other))):
            model(*opts)
            if model is _slope3d:
                ops.mpm("gravity", 0.0, 0.0, -30.0)
            assert after() == (other if name == "other" else default)
            assert ops.mpm("analyze", 1, dt) == 0
            got[name] = (_state(), _info())
        assert got["default"] == got["same"] and got["default"][1] != got["other"][1], (model.__name__, got["default"][1], got["other"][1])
    # still the 3D slope, dynamic, at 0: one build a step at least; at 80 again, short steps make none
    c0 = _info()["mfCoarseBuilds"]
    ops.mpm("solver", "matrixFree", "-coarseAfter", 80)
    assert after() == 80
    assert ops.mpm("analyze", 2, 0.005) == 0
    c1 = _info()["mfCoarseBuilds"]
    ops.mpm("solver", "matrixFree", "-coarseAfter", 0)
    assert ops.mpm("analyze", 2, 0.005) == 0
    assert c0 > 0 and c1 == c0 and _info()["mfCoarseBuilds"] >= c1 + 2


@pytest.mark.parametrize("given", [None, 80, 7])
def test_a_restored_run_keeps_what_was_given(tmp_path, given):
    """#1625: a pack carries the number that was given, or that none was. A build from before the split by mode always
    wrote a number, 80 for its default, so its pack is the one of `-coarseAfter 80` here and goes on with 80."""
    _slope(*TWO, *(() if given is None else ("-coarseAfter", given)))
    assert ops.mpm("analyze", 2, 50.0) == 0
    ops.database("File", str(tmp_path / "after"))
    assert ops.save(1) in (0, None)
    assert ops.mpm("analyze", 1, 25.0) == 0
    ref = (_state(), _info(), tuple(ops.mpm("debug", "matrixFreeConfig")))
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.database("File", str(tmp_path / "after"))
    assert ops.restore(1) in (0, None)
    assert ops.mpm("debug", "matrixFreeConfig")[18] == (0 if given is None else given)
    assert ops.mpm("analyze", 1, 25.0) == 0
    assert (_state(), _info(), tuple(ops.mpm("debug", "matrixFreeConfig"))) == ref
    # not the number in force: `mpm reset` frees the mode, and then the default is the one of the new mode
    ops.mpm("reset")
    ops.mpm("mode", "implicit")
    assert ops.mpm("debug", "matrixFreeConfig")[18] == (80 if given is None else given)
    ops.wipe()


def test_an_easy_step_never_builds_it():
    """In `implicit` the default leaves a step alone until one solve has spent 80 iterations: bit for bit the same run."""
    _footing3d()
    assert ops.mpm("analyze", 2, 0.02) == 0
    ref, c0 = _state(), _info()
    _footing3d(*TWO)
    assert ops.mpm("analyze", 2, 0.02) == 0
    assert _state() == ref and _info() == c0 and c0["mfCoarseBuilds"] == 0


def test_a_gmres_restart_does_not_condemn_a_build():
    """#1625: the first direction after a restart often amplifies in a sound cycle. Counted, two restarts gave an aged
    build up (15 builds here at 6 vectors), and ten a fresh one, until the solves ran on node blocks (48 of them, and
    14,800 iterations in place of 580, at 3 vectors)."""
    got = {}
    for m in (150, 6, 3):
        _slope(*FROM_START)
        ops.mpm("solver", "matrixFree", "-krylov", m, "-restarts", 100, "-maxIter", 60)
        for dt in (50.0, 50.0, 25.0, 10.0, 4.0):         # close to collapse: solves of up to 40 iterations
            assert ops.mpm("analyze", 1, dt) == 0
        got[m] = _info()
    print(f"[#1625 restarts] {got}")
    assert got[6]["mfCoarseBuilds"] <= got[150]["mfCoarseBuilds"] + 1, got
    assert got[3]["mfCoarseFallbacks"] == 0 and got[3]["mfKrylovIters"] < 2 * got[150]["mfKrylovIters"], got


@pytest.mark.parametrize("model, steps, krylov", [(_slope, (50.0,) * 3, 150), (_footing3d, (0.02,) * 3, 40),
                                                  (_slope, (50.0, 50.0, 25.0, 10.0), 6)])    # with restarts (#1625)
def test_bit_identical_across_threads(model, steps, krylov):
    hw = int(ops.ladrunoThreads(1024))
    ops.ladrunoThreads(1)
    if hw < 2:
        pytest.skip("one hardware thread")
    out = {}
    try:
        for nt in sorted({1, 2, min(5, hw), min(12, hw)}):
            ops.ladrunoThreads(nt)
            model(*FROM_START)
            ops.mpm("solver", "matrixFree", "-krylov", krylov, "-restarts", 100)
            for dt in steps:
                assert ops.mpm("analyze", 1, dt) == 0
            out[nt] = (_state(), _info())
    finally:
        ops.ladrunoThreads(1)
    assert 0 < out[1][1]["mfCoarseBuilds"] < out[1][1]["mfNewtonIters"]       # aged builds are in it too
    for nt, got in out.items():
        assert got == out[1], f"{nt} threads differ from 1"


def test_reset_forgets_the_increments():
    _slope(*FROM_START)
    assert ops.mpm("analyze", 2, 50.0) == 0
    first, c1 = _state(), _info()
    ops.mpm("reset")
    ops.setTime(0.0)
    assert _info()["mfCoarseBuilds"] == 0 and _info()["mfCoarseDofs"] == 0
    assert ops.mpm("analyze", 2, 50.0) == 0
    assert _state() == first and _info() == c1


def test_restart_continues_bit_for_bit(tmp_path):
    """The increments travel in the restart pack, so the restored run takes the same iterations."""
    _slope(*FROM_START)
    assert ops.mpm("analyze", 2, 50.0) == 0
    ops.database("File", str(tmp_path / "coarse"))
    assert ops.save(1) in (0, None)
    assert ops.mpm("analyze", 1, 25.0) == 0
    ref, c0 = _state(), _info()
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.database("File", str(tmp_path / "coarse"))
    assert ops.restore(1) in (0, None)
    assert ops.mpm("debug", "matrixFreeConfig")[15] == 2.0
    assert ops.mpm("analyze", 1, 25.0) == 0
    assert _state() == ref and _info() == c0
    assert c0["mfCoarseBuilds"] < c0["mfNewtonIters"]     # with builds reused: none of them outlives its step
    ops.wipe()


def _refused(*args):
    try:
        return ops.mpm(*args) not in (0, None)
    except Exception:
        return True


def test_refusals():
    _footing3d()
    assert _refused("solver", "matrixFree", *TWO, "-jvp", "fd")           # no tangent, no coarse matrix
    assert _refused("solver", "matrixFree", "-coarseAfter", 10)           # options of a preconditioner not asked for
    assert _refused("solver", "matrixFree", "-coarseIncrements", 1)
    assert _refused("solver", "direct", *TWO)
    assert _refused("solver", "matrixFree", *TWO, "-coarseAfter", -1)
    assert _refused("solver", "matrixFree", *TWO, "-coarseIncrements", 2)
    assert _refused("solver", "matrixFree", "-precond", "threeLevel")
    assert ops.mpm("debug", "matrixFreeConfig")[15] == 1.0                # none of them changed the solver
    ops.mpm("solver", "matrixFree", *TWO)
    assert _refused("solver", "matrixFree", "-jvp", "fd")
    ops.mpm("solver", "matrixFree", "-precond", "block", "-jvp", "fd")    # and it can be left
    assert ops.mpm("analyze", 1, 0.02) == 0


def test_two_phase_is_refused(capfd):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e4, 0.3)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.5, "-cells", 4, 4, "-basis", "gimp")
    ops.mpm("body", 1, "box", 0.0, 0.0, 2.0, 2.0, "-ppc", 2, "-mat", 1, "-rho", 2.0)
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("twoPhase", 1, "-Kf", 2.0e5, "-poro", 0.4, "-rhoF", 1.0, "-perm", 1.0e-4, 1.0e-4)
    try:                                                  # at the setting or at the step, but never run
        ops.mpm("mode", "implicit", "-matrixFree")
        ops.mpm("solver", "matrixFree", "-newmark", 0.5, 0.25, *TWO)
    except Exception:
        pass
    assert _refused("analyze", 1, 0.01)
    assert int(ops.mpm("info", "acceptedSteps")) == 0
    assert "single-phase" in capfd.readouterr().err      # WP-1435 words the refusal of the table
    ops.wipe()


def test_a_loose_piece_over_a_gap_keeps_the_coarse_grid():
    """WP-1500: four particles above a gap hang on one row of nodes. Folding cancelled their gradients, and the sparse
    solver returned corrections 1e30 too large without calling the matrix singular."""
    x, it = {}, {}
    for name, opts in (("blocks", ()), ("two", FROM_START)):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.nDMaterial("LadrunoJ2", 1, 1.0e7 / 1.2, 1.0e7 / 2.6, "-iso", "voce", 1.0e9, 0.0, 0.0, 0.0)
        ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 1.0, "-cells", 12, 9, "-basis", "gimp")
        ops.mpm("mode", "quasiStatic", "-matrixFree")
        ops.mpm("solver", "matrixFree", "-tol", 1e-6, *opts)
        at = [(0.5 * (i + 0.5), 3.97 - 0.5 * k) for i in range(24) for k in range(8)]
        at += [(6.05 + 0.45 * i, 6.03 + 0.45 * k) for i in range(2) for k in range(2)]
        for n, (a, b) in enumerate(at):
            ops.mpm("particle", n + 1, 1, 1, 1900.0, 0.25, "-x", a, b, "-lp", 0.25, 0.25)
        ops.mpm("fix", "xmin", "x"); ops.mpm("fix", "xmax", "x"); ops.mpm("fix", "ymin", "xy")
        ops.mpm("gravity", 0.0, -9.81); ops.mpm("massCutoff", 0.05)
        assert ops.mpm("analyze", 1, 0.02) == 0, name
        x[name], it[name] = np.array(ops.mpm("particleData", "x")), _info()
    assert it["two"]["mfCoarseBuilds"] > 0 and it["two"]["mfCoarseFallbacks"] == 0, it
    assert it["two"]["mfKrylovIters"] < it["blocks"]["mfKrylovIters"], it
    assert np.abs(x["two"] - x["blocks"]).max() < 1e-5
