"""WP-260r: `-implexClock step|pseudo` on ASDConcrete3D, ASDConcrete1D and ASDSteel1D.

Under `-implex` these materials extrapolate their internal variable with `dtime_n / dtime_n_commit`, and
`dtime_n` is `ops_Dt`, read at every trial. Under DisplacementControl (and arc-length) `ops_Dt` is the
load-factor increment, part of the solution, so the stress law moved at every Newton iterate and no tangent
could follow it. The opt-in clock (`LadrunoImplexClockOption`, SRC/material/uniaxial/LadrunoImplexClock.h):

  no flag   the old expression;
  step      ratio 1;
  pseudo    ratio dt/dt_n with dt latched at the first trial of the step, no cap.

What each test compares against:

  * no flag: numbers and digests of the build before the change (`ae0ecd659`). The numbers run everywhere;
    the bit comparison needs that build: set LADRUNO_REF_BIN to its dist/bin.
  * step: the iteration count of a cracking layered wall (2 at every step), with the no-flag count as control.
  * cut-back: the implicit solution. The equivalent strain x of the concrete law includes the elastic part, so
    on a uniform strain ramp x is linear in time and the right ratio extrapolates it exactly, through
    cracking too: `implexError` then measures the ratio alone.
"""
import os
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

TRUSS_MATS = decks.MATS[1:]
CUT = decks.CUT
I_CUT, I_BACK = 20, 25          # first step of the 1/10 cut, first restored step

# From the build before WP-260r (ae0ecd659, win32), no flag. Bar in series with a spring: u2 and the load
# factor at the last DisplacementControl step, u2 at the end of the cut and of the whole path. Wall: base shear
# per step (kN).
PIN_SERIES = {
    "concrete1d": (0.0001490432521384163, 3.7134357337126405, 0.0007041266197805421, 0.0011141398777060798),
    "steel1d": (0.003857867181141603, 628.4265637716794, 0.01769578122159322, 0.027576003292393195),
    "steel1d_buckling": (-0.005255612709267077, -548.8774581465844, -0.01841388692612251, -0.028599692227835347),
}
PIN_WALL = {
    "hysteretic": [228.086600, 458.552548, 677.185979, 819.964142, 911.344068, 899.139394, 925.137560, 986.126299,
        1112.583954, 1199.452698, 1229.286634, 1199.832595],
    "asd": [228.709860, 457.826183, 675.618801, 819.652630, 911.197921, 898.994315, 925.453445, 986.852900,
        1112.994407, 1199.837470, 1231.201601, 1197.273465],
}


# ------------------------------------------------------------------------------------------------ no flag
@pytest.mark.parametrize("mat", TRUSS_MATS)
def test_no_flag_series_numbers(mat):
    dc = decks.dc_series(ops, mat, None, decks.DC_STEPS[mat])
    sp = decks.sp_series(ops, mat, None, CUT)
    got = (dc[-1][0], dc[-1][2], sp[I_BACK - 1][0], sp[-1][0])
    assert got == pytest.approx(PIN_SERIES[mat], rel=1e-7), mat


@pytest.mark.parametrize("rebar", sorted(PIN_WALL))
def test_no_flag_wall_numbers(rebar):
    """The band is 1 %, not round-off: in plane stress the sign of a normal stress of about 1e-17 decides
    the frozen tension projector of ASDConcrete3D, so a 1e-10 change of the preload, or another BLAS thread
    count, moves this base shear by up to 0.5 % in any build. The clock moves it by more than 2.5 %. The
    exact comparison is test_no_flag_is_bit_identical_to_the_unmodified_build."""
    r = decks.wall(ops, rebar=rebar)
    assert r["shear"] == pytest.approx(PIN_WALL[rebar], rel=1e-2)
    on = decks.wall(ops, "step", rebar=rebar)
    assert max(abs(a / b - 1.0) for a, b in zip(on["shear"], PIN_WALL[rebar])) > 2.5e-2


def _child_digest(bindir, case, threads, clock=None):
    """The digest of `case` in a fresh process on the engine in `bindir`, MKL on one thread."""
    script = os.path.join(os.path.dirname(os.path.abspath(decks.__file__)), "asd_implex_decks.py")
    argv, env = pinned_child([script, bindir, case, str(threads)] + ([clock] if clock else []))
    env.pop("LADRUNO_EXPECT_OPENSEES", None)          # the script checks `bindir` itself
    env["MKL_NUM_THREADS"] = "1"
    p = subprocess.run(argv, stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding="utf-8",
                       errors="replace", env=env, timeout=600)
    out = [ln.split()[1] for ln in p.stdout.splitlines() if ln.startswith("DIGEST ")]
    assert p.returncode == 0 and len(out) == 1, (case, p.stdout[-1500:], p.stderr[-3000:])
    return out[0]


@pytest.mark.skipif(not os.environ.get("LADRUNO_REF_BIN"),
                    reason="LADRUNO_REF_BIN is not set to the dist/bin of an unmodified build")
@pytest.mark.parametrize("case", decks.CASES)
def test_no_flag_is_bit_identical_to_the_unmodified_build(case):
    ref = _child_digest(os.environ["LADRUNO_REF_BIN"], case, 1)
    here = os.path.dirname(os.path.abspath(ops.__file__))
    for threads in (1, 4) if case.startswith("wall") else (1,):
        assert _child_digest(here, case, threads) == ref, (case, threads)


@pytest.mark.parametrize("clock", [None, "step", "pseudo"])
def test_wall_threads_equal_serial(clock):
    """The latch is a member of each material point, so 4 element threads give the bits of 1."""
    hw = ops.ladrunoThreads(4)
    ops.ladrunoThreads(1)
    if hw < 4:
        pytest.skip("fewer than 4 threads")
    here = os.path.dirname(os.path.abspath(ops.__file__))
    assert _child_digest(here, "wall_asdsteel", 4, clock) == _child_digest(here, "wall_asdsteel", 1, clock)


# ------------------------------------------------------------------------------------------------ step
@pytest.mark.parametrize("rebar", ["hysteretic", "asd"])
def test_step_wall_takes_two_iterations_at_every_step(rebar):
    r = decks.wall(ops, "step", rebar=rebar)
    assert r["damage"] > 0.9, "the wall did not crack"
    assert r["its"] == [2] * len(r["its"]), r["its"]
    off = decks.wall(ops, None, rebar=rebar)
    assert max(off["its"]) >= 8, ("the control lost the defect", off["its"])


@pytest.mark.parametrize("mat", TRUSS_MATS)
def test_step_series_under_displacement_control(mat):
    """Plain Newton: the no-flag law needs many iterations or fails, the frozen one is piecewise linear."""
    rows = decks.dc_series(ops, mat, "step", 30)
    assert max(r[-1] for r in rows) <= 2, [r[-1] for r in rows]


# ------------------------------------------------------------------------------------------------ cut-back
def _err(rows, i, j):
    return max(r[-1] for r in rows[i:j])


@pytest.mark.parametrize("mat", ["concrete3d", "concrete1d", "steel1d"])
def test_cut_step_is_wrong_and_pseudo_is_right(mat):
    """LoadControl, 20 steps, a cut to 1/10 for 5 steps, then the full step again."""
    st, ct = decks.run_point(ops, mat, "step", CUT)
    ps, cp = decks.run_point(ops, mat, "pseudo", CUT)
    assert [c[0] for c in ct] == [1.0] * len(CUT) and [c[0] for c in cp] == [2.0] * len(CUT)
    assert [c[1] for c in ct] == [1.0] * len(CUT)
    want = [1.0] * len(CUT)
    want[I_CUT], want[I_BACK] = 0.1, 10.0             # the restore needs 10: no cap
    assert [c[1] for c in cp] == pytest.approx(want, rel=1e-9)
    print(mat, "step", _err(st, I_CUT, I_CUT + 1), _err(st, I_BACK, I_BACK + 1),
          "pseudo", _err(ps, I_CUT, I_BACK + 1))
    assert _err(ps, I_CUT, I_BACK + 1) < 0.02 * min(_err(st, I_CUT, I_CUT + 1), _err(st, I_BACK, I_BACK + 1))


@pytest.mark.parametrize("mat", TRUSS_MATS)
def test_cut_in_a_structure(mat):
    """The same cut with a free node: distance of u2 to the implicit solution, in step increments."""
    ref = decks.sp_series(ops, mat, None, CUT, implex=False)

    def dist(clock):
        rows = decks.sp_series(ops, mat, clock, CUT)
        return max(abs(a[0] - b[0]) for a, b in list(zip(rows, ref))[I_CUT:I_BACK + 1]) / abs(decks.UNIT[mat])
    st, ps = dist("step"), dist("pseudo")
    print(mat, "u2 error, step", st, "pseudo", ps)
    assert st > 0.1 and ps < 0.1 * st, (mat, st, ps)


@pytest.mark.parametrize("mat", TRUSS_MATS)
def test_pseudo_is_the_no_flag_law_under_loadcontrol(mat):
    """ops_Dt is fixed inside a LoadControl step, so latching it changes nothing: the same bits, through a cut,
    its restore and two refused steps (Domain::revertToLastCommit updates with ops_Dt = 0 after each)."""
    a = decks.sp_series(ops, mat, None, CUT, fail_at=(12, 28))
    b = decks.sp_series(ops, mat, "pseudo", CUT, fail_at=(12, 28))
    assert [[v.hex() for v in r[:3]] for r in a] == [[v.hex() for v in r[:3]] for r in b]


@pytest.mark.parametrize("mat", TRUSS_MATS)
def test_refused_step_latches_its_own_dt(mat):
    """A step of size 1 is refused and retried as two halves: the retried step has ratio 0.5, not the 1 of a
    latch taken from the revert's zero-dt update (quirk WP-291-implex-clock-latches-the-revert-update)."""
    sched = [1.0] * 15 + [0.5, 0.5] + [1.0] * 5
    forced = decks.sp_series(ops, mat, "pseudo", sched, fail_at=(15,))
    planned = decks.sp_series(ops, mat, "pseudo", sched)
    assert [r[3] for r in forced[14:18]] == pytest.approx([1.0, 0.5, 1.0, 2.0], rel=1e-9)
    for f, p in zip(forced, planned):
        assert f[0] == pytest.approx(p[0], rel=1e-9)


# ------------------------------------------------------------------------------------------------ the rest of dtime_n
@pytest.mark.parametrize("mat", ["concrete3d", "concrete1d"])
def test_viscosity_keeps_its_time(mat):
    """`eta` uses dtime_n in the implicit pass only. On a prescribed strain the committed (implicit) stress does
    not depend on the ratio, so it is the same bits in every mode, and it does depend on eta."""
    s = {c: [r[0].hex() for r in decks.run_point(ops, mat, c, CUT, extra=("-eta", 2.0))[0]]
         for c in (None, "step", "pseudo")}
    assert s[None] == s["step"] == s["pseudo"]
    assert s[None] != [r[0].hex() for r in decks.run_point(ops, mat, None, CUT)[0]]


@pytest.mark.parametrize("mat", ["concrete3d", "concrete1d"])
def test_alpha_multiplies_the_ratio(mat):
    """-implexAlpha 0 with `step` extrapolates nothing: the bits of `-implexAlpha 0` without the flag, whose
    ratio is multiplied by zero; and it differs from alpha 1."""
    zero = decks.run_point(ops, mat, "step", CUT, extra=("-implexAlpha", 0.0))[0]
    assert zero == decks.run_point(ops, mat, None, CUT, extra=("-implexAlpha", 0.0))[0]
    assert _err(zero, 0, 20) > 10.0 * _err(decks.run_point(ops, mat, "step", CUT)[0], 0, 20)


@pytest.mark.parametrize("mat", TRUSS_MATS)
def test_dtime_parameters(mat):
    """dTime / dTimeCommit replace ops_Dt in the material. `pseudo` forms its ratio from them; `step` does not
    read them."""
    for clock, want in (("step", 1.0), ("pseudo", 0.25)):
        decks.point(ops, mat, clock)
        assert ops.analyze(10) == 0
        ops.setParameter("-val", 0.5, "-ele", 1, "dTime")
        ops.setParameter("-val", 2.0, "-ele", 1, "dTimeCommit")
        ops.integrator("LoadControl", 0.7)
        assert ops.analyze(1) == 0
        assert decks.resp(ops, mat, "implexClock")[1] == want, (mat, clock)
        assert decks.resp(ops, mat, "time")[:2] == [0.5, 0.5]       # dtime_n as before, committed
        ops.wipe()


# ------------------------------------------------------------------------------------------------ state
@pytest.mark.parametrize("clock", [None, "step", "pseudo"])
@pytest.mark.parametrize("mat", decks.MATS)
def test_database_round_trip_keeps_the_mode(mat, clock, tmp_path):
    """Saved, wiped and restored into an empty model just before the cut: the broker makes the material, so the
    mode and dtime_n_commit must come from recvSelf, or the ratio of the next step is wrong."""
    want, cw = decks.run_point(ops, mat, clock, CUT)
    got, cg = decks.run_point(ops, mat, clock, CUT, save_at=I_CUT, db=str(tmp_path / "db"))
    assert cg == cw
    for k, (a, b) in enumerate(zip(got, want)):
        assert a == pytest.approx(b, rel=1e-9, abs=1e-9), (mat, clock, k)


@pytest.mark.parametrize("clock", ["step", "pseudo"])
@pytest.mark.parametrize("mat", decks.MATS)
def test_reset_keeps_the_mode(mat, clock):
    want = decks.run_point(ops, mat, clock, CUT)
    decks.point(ops, mat, clock)
    assert ops.analyze(15) == 0
    ops.reset()
    rows, clk = [], []
    for d in CUT:
        ops.integrator("LoadControl", d)
        assert ops.analyze(1) == 0
        rows.append(decks.resp(ops, mat, "stress") + decks.resp(ops, mat, "tangent")
                    + decks.resp(ops, mat, "implexError"))
        clk.append(decks.resp(ops, mat, "implexClock"))
    ops.wipe()
    assert clk == want[1]
    for a, b in zip(rows, want[0]):
        assert a == pytest.approx(b, rel=1e-9, abs=1e-9)


# ------------------------------------------------------------------------------------------------ parser
def _make(kind, *opts):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    if kind == "ASDConcrete3D":
        ops.nDMaterial(kind, 1, decks.E_C, 0.2, *decks.LAWS, *opts)
    elif kind == "ASDConcrete1D":
        ops.uniaxialMaterial(kind, 1, decks.E_C, *decks.LAWS, *opts)
    else:
        ops.uniaxialMaterial(kind, 1, *decks.STEEL, *opts)


@pytest.mark.parametrize("kind", ["ASDConcrete3D", "ASDConcrete1D", "ASDSteel1D"])
def test_parser(kind):
    _make(kind, "-implex", "-implexClock", "step")
    _make(kind, "-implexClock", "pseudo", "-implex")          # any order
    for bad in (("-implexClock", "step"), ("-implex", "-implexClock", "real"), ("-implex", "-implexClock")):
        with pytest.raises(Exception):
            _make(kind, *bad)
    ops.wipe()
