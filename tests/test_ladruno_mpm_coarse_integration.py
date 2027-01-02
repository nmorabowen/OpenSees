"""WP-1483's two-level preconditioner beside WP-318, WP-320, WP-319, WP-232n and WP-1435 in one engine.

test_ladruno_mpm_coarse_grid.py holds the preconditioner alone. Here:

- a coarse matrix, when it is built, is P^T K P of the product of that Newton iterate, under both settings of `mpm tangent`,
  with F-bar, with particles that open and close (`mpm opening closed`), and beside a body a thousand times
  denser, where the cut-off compares weights;
- it changes the way to the answer, not the answer, in each of these;
- its record closes the restart pack, after the blocks of versions 8 to 13, and every layout from 7 on restores.

What each driver does with the options is a row of mpm_admission_matrix.txt.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ladruno_mpm_opening_harness as OH  # noqa: E402
from ladruno_mpm_admission_harness import _l, _named, _ops, _state, _try  # noqa: E402

pytestmark = pytest.mark.zone_a

TWO = ("-precond", "twoLevel", "-coarseAfter", 0)        # the coarse grid from the first iteration
CURRENT = 13                                             # the pack version this build writes
TANGENT = 10                                             # the first one with `mpm tangent`
TANGENTS = ["full", "reduced"]


@pytest.fixture
def ops():
    o = _ops()
    o.wipe()
    o.model("basic", "-ndm", 2, "-ndf", 2)
    o.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.5, "-cells", 4, 4)
    o.mpm("mode", "implicit", "-matrixFree")
    for c in (("tangent", "full"), ("opening", "off"), ("solver", "matrixFree", *TWO)):
        if _try(lambda: o.mpm(*c))[0] is not None:       # noqa: B023
            pytest.skip("this opensees build has no `mpm %s`" % " ".join(map(str, c)))
    yield o
    o.wipe()


# --------------------------------------------------------------------------- #
#  The decks: build(ops, tangent, *solver options), then steps of dt          #
# --------------------------------------------------------------------------- #

def _slope(ops, tangent, *opts, fbar=True):
    """An undrained J2 slope, 6 cells high, whose weight grows until it yields."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    E, h = 5.0e4, 2.5
    s = h / 2
    ops.nDMaterial("LadrunoJ2", 1, E / 1.2, E / 2.6, "-iso", "voce", math.sqrt(3.0) * 50.0, 0.0, 0.0, 0.0)
    ops.timeSeries("Path", 7, "-time", 0.0, 300.0, 1.0e9, "-values", 0.0, 1.0, 1.0)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", h, "-cells", 16, 7)
    ops.mpm("mode", "quasiStatic", "-matrixFree")
    n = 0
    for i in range(32):
        x = (i + 0.5) * s
        top = 15.0 if x <= 15.0 else 5.0 if x >= 25.0 else 30.0 - x
        k = 0
        while (k + 0.5) * s < top:
            n += 1
            ops.mpm("particle", n, 1, 1, 2.0, s * s, "-x", x, (k + 0.5) * s, "-lp", s / 2, s / 2)
            k += 1
    ops.mpm("fix", "xmin", "x")
    ops.mpm("fix", "xmax", "x")
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("gravity", 0.0, -30.0)
    ops.mpm("timeSeries", 7)
    if fbar:
        ops.mpm("antiLocking", "fbar")
    ops.mpm("tangent", tangent)
    ops.mpm("solver", "matrixFree", "-tol", 1.0e-9, "-maxIter", 40, "-krylov", 150, *opts)


def _slope_standard(ops, tangent, *opts):
    _slope(ops, tangent, *opts, fbar=False)


def _footing(ops, tangent, *opts):
    """A rigid footing on non-associated Drucker-Prager soil, F-bar, with inertia: an unsymmetric matrix."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    E, nu = 1.0e7, 0.3
    ops.nDMaterial("DruckerPrager", 1, E / (3 * (1 - 2 * nu)), E / (2 * (1 + nu)), 2.0e4, 0.25, 0.0,
                   0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1900.0)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.25, "-cells", 11, 7)
    ops.mpm("body", 1, "box", 0.0, 0.0, 2.75, 1.5, "-ppc", 2, "-mat", 1, "-rho", 1900.0)
    ops.mpm("mode", "implicit", "-matrixFree")
    ops.mpm("fix", "xmin", "x")
    ops.mpm("fix", "xmax", "x")
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("gravity", 0.0, -9.81)
    ops.mpm("antiLocking", "fbar")
    ops.mpm("gridvel", "foot", "box", 0.9, 1.49, 1.6, 1.51, "v", 0.0, -0.2)
    ops.mpm("tangent", tangent)
    ops.mpm("solver", "matrixFree", "-tol", 1.0e-9, "-newmark", 0.5, 0.25, *opts)


def _bounce(ops, tangent, *opts, fbar=False):
    """WP-320's block thrown up: it opens in flight and closes when it lands."""
    OH.bounce_build(ops, "MF", "closed", antilocking=fbar)
    ops.mpm("tangent", tangent)
    ops.mpm("solver", "matrixFree", "-newmark", 0.6, 0.3025, "-tol", 1.0e-9, *opts)


def _bounce_fbar(ops, tangent, *opts):
    _bounce(ops, tangent, *opts, fbar=True)


def _light(ops, tangent, *opts, dense=True):
    """A block of J2 soil and, one cell away, one a thousand times denser on stiff ground. By mass no node of
    the light block passes the cut-off; by weight, the rule of mode A, every one does."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("LadrunoJ2", 1, 2.0e6, 1.0e6, "-iso", "voce", 1.0e4, 0.0, 0.0, 0.0)
    ops.nDMaterial("ElasticIsotropic", 2, 2.0e10, 0.25)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.25, "-cells", 12, 5)
    ops.mpm("mode", "implicit", "-matrixFree")
    ops.mpm("body", 1, "box", 0.0, 0.0, 1.5, 1.0, "-ppc", 2, "-mat", 1, "-rho", 1700.0)
    if dense:
        ops.mpm("body", 2, "box", 2.0, 0.0, 3.0, 0.5, "-ppc", 2, "-mat", 2, "-rho", 1.7e6)
    ops.mpm("massCutoff", 1.0e-2)
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("gravity", 6.0, -9.81)
    ops.mpm("tangent", tangent)
    ops.mpm("solver", "matrixFree", "-newmark", 0.5, 0.25, "-tol", 1.0e-9, *opts)


GROW = [50.0, 50.0, 25.0, 10.0]                          # the slope yields; two more steps of 50 would make it slide
# name: (deck, its steps, length of a cell)
DECKS = {"slope": (_slope, GROW, 2.5), "slope-standard": (_slope_standard, GROW, 2.5),
         "footing": (_footing, [0.02] * 4, 0.25), "opening": (_bounce, [5.0e-3] * 60, 0.125),
         "opening-fbar": (_bounce_fbar, [5.0e-3] * 60, 0.125), "light-beside-dense": (_light, [0.02] * 4, 0.25)}


def _i(ops, key):
    return int(ops.mpm("info", key))


def _counts(ops):
    return {k: _i(ops, k) for k in ("mfNewtonIters", "mfKrylovIters", "mfCoarseBuilds", "mfCoarseFallbacks",
                                    "mfCoarseDofs")}


def _all(ops):
    s = _state(ops)
    s["gap"] = _l(ops.mpm("particleData", "opening"))
    s["counts"] = _counts(ops)
    return s


def _steps(ops, steps):
    """The Newton iterations of each step, and how many particles were open after one and closed after a later one."""
    newton, was_open, closed_again = [], False, False
    for dt in steps:
        a = _i(ops, "mfNewtonIters")
        ops.mpm("analyze", 1, dt)
        newton.append(_i(ops, "mfNewtonIters") - a)
        is_open = np.array(_l(ops.mpm("particleData", "opening"))) > 0.0
        was_open, closed_again = was_open | is_open, closed_again | (was_open & ~is_open)
    return newton, int(np.sum(closed_again))


# --------------------------------------------------------------------------- #
#  One tangent for the product and for the coarse matrix                      #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("tangent", TANGENTS)
@pytest.mark.parametrize("deck", DECKS)
def test_the_coarse_matrix_is_that_of_the_current_tangent(ops, deck, tangent):
    """Every entry of the assembled P^T K P against P^T (K (P x)), at every build of the run. One build serves
    several Newton iterates (WP-1500), so the others are not compared."""
    build, steps, _ = DECKS[deck]
    build(ops, tangent, *TWO)
    ops.mpm("debug", "coarseCheck", 1)
    newton, switched = _steps(ops, steps)
    err, c = float(_l(ops.mpm("debug", "coarseCheck"))[0]), _counts(ops)
    print(f"[coarse matrix {deck} {tangent}] error {err:.1e}, Newton {sum(newton)}, closed again {switched}, {c}")
    assert 0.0 <= err < 1.0e-12
    assert c["mfCoarseBuilds"] >= len(steps) and c["mfCoarseFallbacks"] == 0 and c["mfCoarseDofs"] > 6
    assert (switched >= 64) == deck.startswith("opening"), switched


@pytest.mark.parametrize("how", [("ghost", 1.0e-3), ("exclude",)], ids=lambda v: v[0])
@pytest.mark.parametrize("tangent", TANGENTS)
def test_empty_nodes_enter_the_coarse_matrix(ops, tangent, how):
    _footing(ops, tangent, *TWO)
    ops.mpm("emptyNodes", *how)
    ops.mpm("debug", "coarseCheck", 1)
    _steps(ops, [0.02] * 3)
    assert 0.0 <= float(_l(ops.mpm("debug", "coarseCheck"))[0]) < 1.0e-12 and _i(ops, "mfCoarseBuilds") >= 3


# --------------------------------------------------------------------------- #
#  The same answer                                                            #
# --------------------------------------------------------------------------- #

_PAIRS = {}                                              # (deck, tangent): the run with node blocks, the run with TWO


def _pair(ops, deck, tangent):
    if (deck, tangent) not in _PAIRS:
        build, steps, h = DECKS[deck]
        got = []
        for opts in ((), TWO):
            build(ops, tangent, *opts)
            x0 = np.array(_l(ops.mpm("particleData", "x")))
            newton, _ = _steps(ops, steps)
            got.append((newton, (np.array(_l(ops.mpm("particleData", "x"))) - x0) / h, _counts(ops)))
        _PAIRS[deck, tangent] = got
    return _PAIRS[deck, tangent]


@pytest.mark.parametrize("tangent", TANGENTS)
@pytest.mark.parametrize("deck", DECKS)
def test_the_answer_does_not_change(ops, deck, tangent):
    """The displacements agree within 1e-6 cells: each step stops at a relative residual of 1e-9, and the
    run adds up what each one leaves."""
    (n0, u, c0), (n1, w, c1) = _pair(ops, deck, tangent)
    moved, apart = float(np.abs(u).max()), float(np.abs(u - w).max())
    print(f"[same answer {deck} {tangent}] Newton {sum(n0)} -> {sum(n1)}, Krylov {c0['mfKrylovIters']} -> "
          f"{c1['mfKrylovIters']}, moved {moved:.1e} h, apart {apart:.1e} h")
    assert c0["mfCoarseBuilds"] == 0 and c1["mfCoarseBuilds"] > 0
    assert moved > 1.0e-3 and apart < 1.0e-6
    assert c1["mfKrylovIters"] < c0["mfKrylovIters"]


# A miss, measured 2026-12-27 with WP-1500: with particles that open and close, 26 of the 240 steps differ by more
# than one, 4 of them by 3 or more, the largest by 5 (opening-fbar, reduced). The law has a kink where a particle
# opens or closes, so the path of a step depends on what each linear solve leaves: `-precond diag` against `block`,
# with no coarse grid at all, differed by up to 3 in one step as well (2026-12-24).
_KINK = pytest.mark.xfail(strict=True, reason="WP-1483 with `mpm opening closed`: up to 5 Newton iterations a step apart")


@pytest.mark.parametrize("tangent", TANGENTS)
@pytest.mark.parametrize("deck", [pytest.param(d, marks=_KINK) if d.startswith("opening") else d for d in DECKS])
def test_newton_stays_within_one_iteration_a_step(ops, deck, tangent):
    (n0, _, _), (n1, _, _) = _pair(ops, deck, tangent)
    assert max(abs(a - b) for a, b in zip(n0, n1)) <= 1, (n0, n1)


def test_the_tangent_acts_with_the_coarse_grid(ops):
    """The two settings must not solve the same systems, or the checks above would prove one of them twice."""
    n = {}
    for tangent in TANGENTS:
        _slope(ops, tangent, *TWO)
        _steps(ops, GROW)
        n[tangent] = (_i(ops, "mfNewtonIters"), _i(ops, "mfKrylovIters"))
    print(f"[tangent] (Newton, Krylov) {n}")
    assert n["full"][1] != n["reduced"][1], n


# --------------------------------------------------------------------------- #
#  The restart pack                                                           #
# --------------------------------------------------------------------------- #

def _restored(ops, db):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.database("File", db)
    return _try(lambda: ops.restore(1))


@pytest.mark.parametrize("record", [False, True], ids=["node-blocks", "twoLevel"])
@pytest.mark.parametrize("ask,opening,written", [
    (7, False, 7), (8, False, 8), (9, False, 9), (10, False, 10), (11, False, 11), (12, False, 12),
    (CURRENT, False, CURRENT),
    (9, True, 9), (10, True, 10), (CURRENT, True, CURRENT), (8, True, CURRENT)])
def test_every_layout_restores_with_and_without_the_record(ops, ask, opening, written, record, tmp_path):
    """The layouts are 7, + the tie rows (8), + the gaps (9), + the tangent (10), + the contact tallies (11),
    + the rows of `mpm baseAcceleration` (12), + the tied sides of `mpm tie` (13), and the record of the preconditioner
    after the last block of each. The restored run goes on to the bits of the other, its iteration counts included. Below
    10 mode A restores with `reduced`."""
    db = str(tmp_path / "db")
    before, after = ([5.0e-3] * 22, [5.0e-3] * 22) if opening else (GROW[:2], GROW[2:])
    (_bounce if opening else _slope)(ops, "reduced", *(TWO if record else ()))
    _steps(ops, before)
    ops.mpm("debug", "packVersion", ask)
    ops.database("File", db)
    err, text = _try(lambda: ops.save(1))
    assert err is None, text
    assert len(_named(text, "writing version %d" % CURRENT, "WARNING")) == int(written != ask), text
    saved = _all(ops)
    assert (max(saved["gap"]) > 0.0) == opening and (saved["counts"]["mfCoarseBuilds"] > 0) == record
    _steps(ops, after)
    end = _all(ops)
    err, text = _restored(ops, db)
    assert err is None, text
    assert len(_named(text, "carries no tangent setting", "WARNING")) == int(written < TANGENT), text
    assert _l(ops.mpm("debug", "matrixFreeConfig"))[15] == (2.0 if record else 1.0)
    assert _all(ops) == saved
    _steps(ops, after)
    assert _all(ops) == end


def test_a_change_of_tangent_leaves_no_coarse_matrix_behind(ops, tmp_path):
    """A coarse matrix serves several Newton iterates (WP-1500) but never a later step, so after `mpm tangent` the
    run goes on to the bits of a restored one, whose engine has never held a matrix of the other tangent."""
    db = str(tmp_path / "db")
    _slope(ops, "full", *TWO)
    _steps(ops, GROW[:3])
    ops.database("File", db)
    err, text = _try(lambda: ops.save(1))
    assert err is None, text
    ends = []
    for restored in (False, True):
        if restored:
            err, text = _restored(ops, db)
            assert err is None, text
        assert _i(ops, "tangent") == 1
        ops.mpm("tangent", "reduced")
        before = _i(ops, "mfCoarseBuilds")
        _steps(ops, GROW[3:])
        assert _i(ops, "mfCoarseBuilds") > before
        ends.append(_all(ops))
    assert ends[0] == ends[1]


@pytest.mark.parametrize("deck", ["slope", "footing", "opening-fbar"])
def test_the_current_layout_carries_everything(ops, deck, tmp_path):
    """As above with `mpm tangent full`, the default, F-bar, and options away from their defaults."""
    db = str(tmp_path / "db")
    build, steps, _ = DECKS[deck]
    half = len(steps) // 2
    build(ops, "full", "-precond", "twoLevel", "-coarseAfter", 3, "-coarseIncrements", int(deck != "footing"))
    _steps(ops, steps[:half])
    ops.database("File", db)
    err, text = _try(lambda: ops.save(1))
    assert err is None and _named(text, "restart pack") == [], text
    _steps(ops, steps[half:])
    end = _all(ops)
    assert end["counts"]["mfCoarseBuilds"] > 0
    err, text = _restored(ops, db)
    assert err is None and _named(text, "restart pack") == [], text
    assert _i(ops, "tangent") == 1
    _steps(ops, steps[half:])
    assert _all(ops) == end


def _payload(folder, name):
    """The host's pack as FileDatastore writes it: the longest vector, after two integers of its own."""
    f = max(folder.glob(name + ".VECs.*"), key=lambda p: int(p.name.split(".")[-2]))
    return np.frombuffer(f.read_bytes(), dtype="<f8", offset=8)


def test_nothing_follows_the_record(ops, tmp_path):
    """A build from before WP-1483 reads the blocks of its version and stops there, so the record has to begin
    where the pack without it ends. The coarse grid never starts here: the two runs are the same run."""
    never = 987654
    pack = {}
    for name, opts in (("off", ()), ("two", ("-precond", "twoLevel", "-coarseAfter", never))):
        _slope(ops, "full", *opts)
        _steps(ops, GROW[:2])
        ops.database("File", str(tmp_path / name))
        ops.save(1)
        pack[name] = _payload(tmp_path, name)
    off, two = pack["off"], pack["two"]
    assert off[0] == two[0] == CURRENT and len(two) > len(off) + 2
    assert list(two[len(off):len(off) + 2]) == [1.0, never]            # -coarseIncrements, -coarseAfter
    other = [(a, b) for a, b in zip(off, two[:len(off)]) if a != b]
    assert (1.0, 2.0) in other and len(other) <= 4, other              # the preconditioner; three wall clocks
