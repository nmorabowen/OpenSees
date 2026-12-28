"""#1590: a step that the matrix-free solver cuts is reported, and its work is counted.

`mpm analyze` with the matrix-free solver used to halve a failed step without a word, and the counters of `mpm info`
left the lost work out, although it can be most of the run. Now every cut prints one line, and `mfNewtonIters`,
`mfKrylovIters`, `mfResEvals`, `mfMatVecs`, `mfFdFallbacks`, `mfNonMonotone`, `mfCoarseBuilds`, `mfCoarseFallbacks` and
the `mfWall*` times mean work done, whatever became of the attempt.

The exact check repeats a run with cuts one attempt at a time, each attempt in a `mpm analyze` of its own with
`mpm cut 2 0`: the counters of the run are those of its failed attempts plus those of its accepted ones.
"""
from __future__ import annotations

import re
import struct
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_ladruno_mpm_coarse_grid as C  # noqa: E402
import test_ladruno_mpm_matrixfree as M  # noqa: E402
from ladruno_mpm_admission_harness import _l, _ops, _try  # noqa: E402
from test_ladruno_mpm_soil_refusal import HS, SAN, _commands, _confine_steps  # noqa: E402

pytestmark = pytest.mark.zone_a

COUNTS = ("mfNewtonIters", "mfKrylovIters", "mfResEvals", "mfMatVecs", "mfFdFallbacks", "mfNonMonotone",
          "mfCoarseBuilds", "mfCoarseFallbacks")
WALLS = ("mfWallP2GUs", "mfWallResUs", "mfWallMatVecUs", "mfWallCoarseUs")
ACCEPTED = ("g2p", "acceptedSteps", "gridNodes", "mfCoarseDofs")     # these describe accepted steps
NUM = r"([-+.\deE]+)"
# The part that both solvers print, and that other programs read: a change here breaks them
HEAD = rf"-- the step failed before commit at t = {NUM}; retried with dt = {NUM} \(cut (\d+) of (\d+)\)"
LOST = rf"\. Work lost: (\d+) Newton iterations, (\d+) Krylov iterations, {NUM} s"
CUT = re.compile(rf"^mpm analyze \(matrixFree\) {HEAD}: (.+){LOST}$", re.M)
LAST = re.compile(rf"^ERROR mpm analyze \(matrixFree\) -- step failed at t = {NUM}: (.+){LOST}$", re.M)


@pytest.fixture
def ops():
    o = _ops()
    yield o
    o.wipe()
    o.ladrunoThreads(1)


@pytest.fixture(params=(1, 2))
def threads(ops, request):
    if int(ops.ladrunoThreads(request.param)) != request.param:
        pytest.skip("one hardware thread")
    return request.param


def _info(ops, names=COUNTS):
    return {k: int(ops.mpm("info", k)) for k in names}


def _minus(a, b):
    return {k: a[k] - b[k] for k in a}


def _plus(rows):
    return {k: sum(r[k] for r in rows) for k in COUNTS}


def _analyze(ops, n, dt):
    """(accepted, what the call added to the counters, what it printed)"""
    a = _info(ops)
    err, text = _try(lambda: ops.mpm("analyze", n, dt))
    return err is None, _minus(_info(ops), a), text


# --------------------------------------------------------------------------- #
#  The decks: each leaves the host before a step that fails at first          #
# --------------------------------------------------------------------------- #

def _yielding_slope(ops):
    """The coarse grid from the start; 6 Newton iterations and 6 Krylov iterations a solve are too few for 64 s."""
    C._slope(*C.FROM_START, tol=1e-6)
    assert ops.mpm("analyze", 1, 48.0) == 0
    ops.mpm("solver", "matrixFree", "-maxIter", 6, "-krylov", 6, "-restarts", 1)


def _sand(ops):
    """SANISAND with an elastic tangent: finite differences, and steps that let the residual grow."""
    M._run_2d_sanisand_cap()
    ops.mpm("solver", "matrixFree", "-maxIter", 8)


def _loose(ops):
    """Four particles in the air of a quasi-static model: nothing holds them, so no cut helps, the coarse matrix is
    singular, and the solves are left to node blocks."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("LadrunoJ2", 1, 1.0e7 / 1.2, 1.0e7 / 2.6, "-iso", "voce", 1.0e9, 0.0, 0.0, 0.0)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 1.0, "-cells", 12, 12, "-basis", "gimp")
    ops.mpm("mode", "quasiStatic", "-matrixFree")
    ops.mpm("solver", "matrixFree", "-tol", 1e-6, "-maxIter", 6, *C.FROM_START)
    at = [(0.5 * (i + 0.5), 0.25 + 0.5 * k) for i in range(24) for k in range(6)]
    at += [(6.25 + 0.5 * i, 8.25 + 0.5 * k) for i in range(2) for k in range(2)]
    for n, (a, b) in enumerate(at):
        ops.mpm("particle", n + 1, 1, 1, 1900.0, 0.25, "-x", a, b, "-lp", 0.25, 0.25)
    ops.mpm("fix", "ymin", "xy"); ops.mpm("gravity", 0.0, -9.81); ops.mpm("massCutoff", 1e-6)


def _shear(ops, material, gamma):
    """The block of test_ladruno_mpm_soil_refusal.py with the matrix-free solver, before one step of shear."""
    for name, args in _commands(material, "A", 1.0):
        if name in ("wipe", "model", "nDMaterial", "mpm"):
            getattr(ops, name)(*(args + ["-matrixFree"] if args[:1] == ["mode"] else args))
    for L in _confine_steps(1.0):
        ops.mpm("gridvel", "all", "setAffine", *L)
        assert ops.mpm("analyze", 1, 1.0) == 0
    ops.mpm("stage", 1, 1)
    ops.mpm("gridvel", "all", "setAffine", 0.0, gamma, 0.0, 0.0)


# name: (deck, step, is it accepted in the end, the counters that a lost attempt must move)
DECKS = {
    "slope": (_yielding_slope, 64.0, True, ("mfNewtonIters", "mfKrylovIters", "mfResEvals", "mfMatVecs", "mfCoarseBuilds")),
    "sand": (_sand, 0.16, True, ("mfNewtonIters", "mfKrylovIters", "mfResEvals", "mfFdFallbacks", "mfNonMonotone")),
    "loose": (_loose, 0.25, False, ("mfNewtonIters", "mfFdFallbacks", "mfCoarseFallbacks")),
}


@pytest.mark.parametrize("deck", DECKS)
def test_the_counters_are_the_failed_attempts_plus_the_accepted_ones(ops, deck):
    build, dt, lands, moved = DECKS[deck]
    build(ops)
    ops.mpm("cut", 2.0, 4)
    t0, done, retries = ops.getTime(), len(_l(ops.mpm("info", "dtHistory"))), _info(ops, ("retries",))["retries"]
    ok, run, text = _analyze(ops, 1, dt)
    cuts = CUT.findall(text)
    state = C._state()
    assert ok == lands and cuts and _info(ops, ("retries",))["retries"] - retries == len(cuts), text

    # the attempts in their order: at each time the step is what the last cut left of it
    accepted = _l(ops.mpm("info", "dtHistory"))[done:]
    lost_at = [float(c[0]) for c in cuts]
    attempts, t, h = [], t0, dt
    while accepted or lost_at:
        if lost_at and lost_at[0] == pytest.approx(t, rel=1e-5):
            attempts.append((h, False))
            lost_at.pop(0)
            h /= 2.0
        else:
            assert accepted, (t, lost_at)
            attempts.append((accepted.pop(0), True))
            t += attempts[-1][0]
    if not lands:
        attempts.append((h, False))                      # the one after the last cut

    build(ops)
    ops.mpm("cut", 2.0, 0)
    lost, kept = [], []
    for h, passes in attempts:
        ok, work, said = _analyze(ops, 1, h)
        assert ok == passes and "retried" not in said, (h, passes, said)
        (kept if passes else lost).append(work)
    a, c = _plus(lost), _plus(kept)
    print(f"[#1590 {deck}] cuts {len(cuts)}, A (failed) {tuple(a.values())}, C (accepted) {tuple(c.values())}, "
          f"B (one call) {tuple(run.values())}")
    assert run == {k: a[k] + c[k] for k in COUNTS}
    assert C._state() == state                           # the counting and the message leave the solution alone
    assert all(a[k] > 0 for k in moved), a

    # against the solver's own numbers, which the message prints: once each, not twice
    assert [(int(n), int(k)) for *_, n, k, _ in cuts] == [(w["mfNewtonIters"], w["mfKrylovIters"]) for w in lost[:len(cuts)]]
    if deck == "slope":
        assert all(w["mfNewtonIters"] == 6 for w in lost)              # -maxIter


def test_one_line_a_cut(ops):
    """Time, new step, which cut of how many, the reason and the lost work; nothing where nothing is cut."""
    _yielding_slope(ops)
    ops.mpm("cut", 4.0, 3)
    ok, work, text = _analyze(ops, 1, 64.0)
    cuts = CUT.findall(text)
    assert ok and text.count("retried") == len(cuts) == 1, text
    t, dt, k, n, why, newton, krylov, seconds = cuts[0]
    assert (float(t), float(dt), int(k), int(n), int(newton)) == (48.0, 16.0, 1, 3, 6)
    assert "did not converge in 6 Newton iters" in why
    assert 0 < int(krylov) < work["mfKrylovIters"] and float(seconds) > 0.0

    C._slope(*C.FROM_START)
    ok, _, text = _analyze(ops, 1, 48.0)
    assert ok and "retried" not in text and "Work lost" not in text


def test_both_solvers_begin_the_line_alike(ops):
    """The assembled solver prints the same words up to `(cut k of n)`, and nothing after them."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e7, 0.3)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.5, "-cells", 4, 4, "-basis", "gimp")
    ops.mpm("body", 1, "box", 0.0, 0.0, 2.0, 1.0, "-ppc", 2, "-mat", 1, "-rho", 2000.0)
    ops.mpm("fix", "ymin", "xy"); ops.mpm("gravity", 0.0, -10.0); ops.mpm("mode", "quasiStatic")
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
    ops.test("NormUnbalance", 1e-6, 25); ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0); ops.analysis("Static")
    ops.mpm("debug", "failAttempt", 1, 1)
    ok, _, text = _analyze(ops, 1, 1.0)
    assert ok and re.findall(rf"^mpm analyze {HEAD}$", text, re.M) == [("0", "0.5", "1", "4")], text

    _shear(ops, HS, 10.0)
    ops.mpm("cut", 2.0, 4)
    ok, _, text = _analyze(ops, 1, 1.0)
    assert ok and re.findall(rf"^mpm analyze \(matrixFree\) {HEAD}: ", text, re.M) == [("10", "0.5", "1", "4")], text


def test_the_times_do_not_end_after_36_minutes(ops, tmp_path):
    """2^31 microseconds are 36 minutes. The times of a saved run are raised by 3e9 in the file; the restored run
    reports them and adds to them."""
    C._slope(*C.FROM_START)
    assert ops.mpm("analyze", 1, 48.0) == 0
    walls = _info(ops, WALLS)
    ops.database("File", str(tmp_path / "db"))
    assert ops.save(1) in (0, None)
    ops.wipe()
    for run in (WALLS[:3], WALLS[3:]):                   # the two places of the pack
        old, new = (struct.pack(f"={len(run)}d", *(walls[k] + more for k in run)) for more in (0, 3e9))
        holds = [f for f in tmp_path.iterdir() if old in f.read_bytes()]
        assert len(holds) == 1 and holds[0].read_bytes().count(old) == 1, (run, walls, holds)
        holds[0].write_bytes(holds[0].read_bytes().replace(old, new))
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.database("File", str(tmp_path / "db"))
    assert ops.restore(1) in (0, None)
    long_run = _info(ops, WALLS)
    assert long_run == {k: v + 3 * 10**9 for k, v in walls.items()}
    assert ops.mpm("analyze", 1, 16.0) == 0
    assert all(v > long_run[k] for k, v in _info(ops, WALLS).items())


def test_a_refusing_particle_is_named(ops):
    """HS refuses the trial of a shear of 10 and takes one of 5."""
    _shear(ops, HS, 10.0)
    ops.mpm("cut", 2.0, 4)
    done = len(_l(ops.mpm("info", "dtHistory")))
    ok, work, text = _analyze(ops, 1, 1.0)
    cuts = CUT.findall(text)
    assert ok and len(cuts) == 1 and "LadrunoHS" in cuts[0][4] and "tag 1" in cuts[0][4], text
    assert _l(ops.mpm("info", "dtHistory"))[done:] == [0.5, 0.5]
    assert work["mfResEvals"] >= 1 + 2 * 2               # the refusal, and a first and a last for each accepted one


@pytest.mark.parametrize("max_iter, why, named", [(3, "did not converge in 3 Newton iters", []),
                                                  (8, "line search failed", ["48"])])
def test_only_the_refusal_that_ended_the_attempt_is_named(ops, max_iter, why, named):
    """SANISAND refuses long trials here and the line search goes on with shorter ones. A step that then runs out of
    iterations was not ended by that particle. A line search that fails names the particle that refused its first trial
    (48 for every dt from 0.32 to 1.28), not that of its last and shortest one (60). The cap is of a thread-safe
    material, so that the material calls are threaded: the text is the same."""
    said = []
    for n in (1, 2):
        ops.ladrunoThreads(n)
        M._run_2d_sanisand_cap(cap=("DruckerPrager", 2, 5.0e4 / 1.2, 5.0e4 / 2.6, 1.0e9, 0.25, 0.0,
                                    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0))
        ops.mpm("solver", "matrixFree", "-maxIter", max_iter); ops.mpm("cut", 2.0, 0)
        ok, _, text = _analyze(ops, 1, 0.64)
        last = LAST.findall(text)
        assert not ok and len(last) == 1 and why in last[0][1], text
        assert re.findall(r"particle id (\d+), nDMaterial LadrunoSANISAND", last[0][1]) == named, text
        assert last[0][1].count("particle id") == len(named), text
        said.append(last[0][:-1])                        # all but the seconds
    assert said[0] == said[1]


def test_every_step_begins_with_the_full_dt(ops):
    """Unlike the assembled solver, whose cut dt holds to the end of the call. The load jumps in the first and the
    third step and rests in the second and the fourth, which are not cut; the third counts its cuts from 1 again."""
    _yielding_slope(ops)
    ops.timeSeries("Path", 8, "-time", 0.0, 48.0, 64.0, 80.0, 96.0, 1.0e9, "-values", 0.0, 0.16, 0.37, 0.37, 0.42, 0.42)
    ops.mpm("timeSeries", 8); ops.mpm("cut", 2.0, 6)
    done = len(_l(ops.mpm("info", "dtHistory")))
    ok, _, text = _analyze(ops, 4, 16.0)
    cuts = CUT.findall(text)
    h = _l(ops.mpm("info", "dtHistory"))[done:]
    ends = [48.0 + sum(h[:i + 1]) for i in range(len(h))]
    assert ok and {64.0, 80.0, 96.0, 112.0} <= set(ends), (h, text)
    in_step = [[c for c in cuts if a <= float(c[0]) < a + 16.0] for a in (48.0, 64.0, 80.0, 96.0)]
    assert in_step[0] and not in_step[1] and in_step[2] and not in_step[3], text
    assert all([int(c[2]) for c in s] == list(range(1, len(s) + 1)) for s in in_step), text
    assert h[ends.index(80.0)] == h[-1] == 16.0, h


def test_the_cuts_run_out(ops):
    """The last attempt counts too, with its times; what describes an accepted step stays as it was."""
    _loose(ops)
    ops.mpm("cut", 2.0, 2)
    before = _info(ops, ACCEPTED)
    ok, work, text = _analyze(ops, 1, 0.25)
    assert not ok and len(CUT.findall(text)) == 2 and text.count("step failed at t =") == 1, text
    assert int(ops.mpm("info", "retries")) == 2          # the attempts after a cut
    # dt does not enter this quasi-static step under a constant load, so every attempt does the same work: one alone,
    # which is a last attempt and nothing else, is a third of it
    ops.mpm("cut", 2.0, 0)
    walls = _info(ops, WALLS)
    ok, single, alone = _analyze(ops, 1, 0.25)
    assert not ok and "retried" not in alone and work == {k: 3 * v for k, v in single.items()}, (work, single)
    assert all(v > 0 for v in _minus(_info(ops, WALLS), walls).values())
    for said in (text, alone):                           # the ERROR line gives the work of the last attempt
        assert [(int(n), int(k)) for *_, n, k, _ in LAST.findall(said)] == [(single["mfNewtonIters"], single["mfKrylovIters"])], said
    assert _info(ops, ACCEPTED) == before


def test_an_attempt_that_ends_before_newton_reports_its_time(ops, threads):
    """A particle that no node carries ends the attempt in the transfer to the grid, and so do two conditions that
    contradict each other; the second is no matter of dt and is not cut."""
    C._slope()
    ops.mpm("particle", 5000, 1, 1, 2.0, 0.39, "-x", 35.625, 11.875, "-lp", 0.3, 0.3)
    ops.mpm("massCutoff", 0.5); ops.mpm("cut", 2.0, 1)
    ok, work, text = _analyze(ops, 1, 1.0)
    cuts = CUT.findall(text)
    assert not ok and len(cuts) == 1 and "particle 5000 has no active support node" in cuts[0][4], text
    assert not any(work.values()) and _info(ops, WALLS)["mfWallP2GUs"] > 0

    C._slope()
    ops.mpm("gridvel", "bad", "box", -1.0, -0.01, 40.0, 0.01, "v", 0.0, -0.5)
    ok, work, text = _analyze(ops, 1, 1.0)
    assert not ok and "prescribe different values" in text and "retried" not in text, text
    assert int(ops.mpm("info", "retries")) == 0 and not any(work.values()) and _info(ops, WALLS)["mfWallP2GUs"] > 0


def test_an_aborted_run_counts_its_last_attempt(ops):
    """SANISAND refuses its commit: no cut, the run stops until `mpm reset`, and the attempt is in the counters."""
    _shear(ops, SAN, 1e-3)
    ops.mpm("cut", 2.0, 4)
    ok, work, text = _analyze(ops, 1, 1.0)
    assert not ok and int(ops.mpm("debug", "aborted")) == 1 and "retried" not in text, text
    assert work["mfResEvals"] >= 2, work
