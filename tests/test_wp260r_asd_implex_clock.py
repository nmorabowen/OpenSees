"""WP-260r: `-implexClock step` on ASDConcrete3D, ASDConcrete1D and ASDSteel1D.

Under `-implex` these materials extrapolate their internal variable with the ratio `dtime_n / dtime_n_commit`, and
`dtime_n` is `ops_Dt`, read at every trial. Under DisplacementControl (and arc-length) `ops_Dt` is the
load-factor increment, part of the solution, so the stress law moved at every Newton iterate and no tangent
could follow it. With `-implexClock step` the ratio is 1.

What each test compares against:

  * no flag: numbers and digests of the build before the change (`ae0ecd659`). The numbers run everywhere;
    the bit comparison needs that build: set LADRUNO_REF_BIN to its dist/bin.
  * step under DisplacementControl: at most 2 iterations at every step, with the no-flag count as control.
  * step through a cut-back: the implicit solution. The equivalent strain x of the concrete law includes the
    elastic part, so on a uniform strain ramp x is linear in time and the ratio of the step sizes extrapolates
    it exactly, through cracking too: `implexError` then measures the ratio alone. Under LoadControl that ratio
    is the no-flag rule, so there no flag is right and `step` is off for one step after each change of size.
"""
import math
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

# From builds without WP-260r (ae0ecd659, and fc7702e4f for the DisplacementControl pair of the buckling bar;
# win32), no flag. Bar in series with a spring: u2 and the load factor at the last DisplacementControl step, u2 at
# the end of the cut and of the whole path. Wall: base shear per step (kN).
PIN_SERIES = {
    "concrete1d": (0.0001490432521384163, 3.7134357337126405, 0.0007041266197805421, 0.0011141398777060798),
    "steel1d": (0.003857867181141603, 628.4265637716794, 0.01769578122159322, 0.027576003292393195),
    "steel1d_buckling": (-0.0038715423769730443, 625.6915246053911, -0.01841388692612251, -0.028599692227835347),
}
# The wall was pinned again by WP-1499 (linux): it uses -drillingNL, whose damage came from round-off in
# the elastic steps (#1415) and from the current tangent (#1331). That moved the shear by up to 1.2 %; without
# -drillingNL the wall is bit-identical before and after, with and without the clock.
PIN_WALL = {
    "hysteretic": [229.941272, 459.882539, 679.783243, 821.665818, 910.360317, 902.819282, 936.620339, 991.782401,
        1102.432622, 1190.395738, 1240.989112, 1193.905766],
    "asd": [229.941272, 459.882539, 679.783243, 821.665818, 910.360317, 902.819282, 936.620339, 991.782391,
        1102.432618, 1190.395736, 1240.989108, 1193.905594],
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
    """The band is 1 %, not round-off, from the time when the `-drillingNL` of these shells formed a damage from
    the ratio of two round-off errors (#1415): a 1e-12 change of the preload, or another BLAS thread count, moved
    this base shear by up to 1 %. Since WP-1499 it moves by 1e-7 (linux; not measured on Windows, so the band
    stays). `step` moves it by 3.7 % (measured, step 5, both walls), so the band can tell the two apart. The exact
    comparison is test_no_flag_is_bit_identical_to_the_unmodified_build."""
    r = decks.wall(ops, rebar=rebar)
    assert r["shear"] == pytest.approx(PIN_WALL[rebar], rel=1e-2)
    on = decks.wall(ops, "step", rebar=rebar)
    assert max(abs(a / b - 1.0) for a, b in zip(on["shear"], r["shear"])) > 2.5e-2


def _child_digest(bindir, case, threads, clock=None, *, knows_flag=True):
    """The digest of `case` in a fresh process on the engine in `bindir`, MKL on one thread, and its stderr.
    `knows_flag`: whether `-implexClock step` must do something in that engine."""
    script = os.path.join(os.path.dirname(os.path.abspath(decks.__file__)), "asd_implex_decks.py")
    argv, env = pinned_child([script, bindir, case, str(threads)] + ([clock] if clock else []))
    env.pop("LADRUNO_EXPECT_OPENSEES", None)          # the script checks `bindir` itself
    env["MKL_NUM_THREADS"] = "1"
    p = subprocess.run(argv, stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding="utf-8",
                       errors="replace", env=env, timeout=600)
    out = [ln.split()[1] for ln in p.stdout.splitlines() if ln.startswith("DIGEST ")]
    assert p.returncode == 0 and len(out) == 1, (case, p.stdout[-1500:], p.stderr[-3000:])
    assert f"FLAG {int(knows_flag)}" in p.stdout.splitlines(), (bindir, "knows_flag", knows_flag, p.stdout[-1500:])
    return out[0], p.stderr


@pytest.mark.skipif(not os.environ.get("LADRUNO_REF_BIN"),
                    reason="LADRUNO_REF_BIN is not set to the dist/bin of an unmodified build")
@pytest.mark.parametrize("case", decks.CASES)
def test_no_flag_is_bit_identical_to_the_unmodified_build(case):
    ref, _ = _child_digest(os.environ["LADRUNO_REF_BIN"], case, 1, knows_flag=False)
    here = os.path.dirname(os.path.abspath(ops.__file__))
    for threads in (1, 4) if case.startswith("wall") else (1,):
        assert _child_digest(here, case, threads)[0] == ref, (case, threads)


@pytest.mark.parametrize("mat", decks.MATS)
def test_no_flag_ratio_is_one_on_a_falling_load_factor(mat):
    """The old rule forms its ratio only if the last committed increment is positive. The same strain path driven
    by a falling load factor therefore extrapolates with 1 at every step, as `step` does."""
    falling = decks.run_point(ops, mat, None, [-d for d in CUT], sign=-1.0)
    for a, b in zip(falling, decks.run_point(ops, mat, "step", CUT)):
        assert a == pytest.approx(b, rel=1e-9, abs=1e-9)


@pytest.mark.parametrize("clock", [None, "step"])
def test_wall_threads_equal_serial(clock):
    """The wall gives the same bits on 4 element threads as on 1, and the loop really ran on 4."""
    here = os.path.dirname(os.path.abspath(ops.__file__))
    four, log = _child_digest(here, "wall_asdsteel", 4, clock)
    if "built WITHOUT LADRUNO_OPENMP" in log:
        pytest.skip("binary built with LADRUNO_OPENMP=OFF")
    if (os.cpu_count() or 1) < 4:
        pytest.skip("fewer than 4 hardware threads")
    assert "element update loop THREADED on 4 threads" in log, log[-3000:]
    assert four == _child_digest(here, "wall_asdsteel", 1, clock)[0]


# ------------------------------------------------------------------------------------------------ step
@pytest.mark.parametrize("rebar", ["hysteretic", "asd"])
def test_step_wall_takes_two_iterations_at_every_step(rebar):
    """Two at most: the elastic steps before the first crack take one (WP-1499)."""
    r = decks.wall(ops, "step", rebar=rebar)
    assert r["damage"] > 0.9, "the wall did not crack"
    assert max(r["its"]) == 2 and r["its"][2:] == [2] * len(r["its"][2:]), r["its"]
    off = decks.wall(ops, None, rebar=rebar)
    assert max(off["its"]) >= 8, ("the control lost the defect", off["its"])


@pytest.mark.parametrize("mat", TRUSS_MATS)
def test_step_series_under_displacement_control(mat):
    """Plain Newton: with `step` the law is piecewise linear inside a step. Without the flag it moves with the
    iterate, and Newton needs many iterations or fails."""
    def worst(clock):
        try:
            return max(r[-1] for r in decks.dc_series(ops, mat, clock, 30))
        except AssertionError:                            # a step did not converge in 100 iterations
            return math.inf
    assert worst("step") <= 2
    assert worst(None) > 4, "the control lost the defect"


@pytest.mark.parametrize("mat", decks.MATS)
def test_a_failed_step_shows_the_committed_state(mat):
    """After a refused step the Domain updates every element once more at the committed strain. The ratio must be 0
    there: with 1 the stress, the tangent and the reactions read after analyze() fails are one extrapolation
    ahead of the last converged state. Without the flag ops_Dt = 0 gives the 0."""
    before, after = decks.after_a_failed_step(ops, mat, "step")
    assert after == pytest.approx(decks.after_a_failed_step(ops, mat, None)[1], rel=1e-9, abs=1e-9)
    if mat.startswith("concrete"):                        # ASDSteel1D reports its extrapolated stress at a commit
        assert after[0] == pytest.approx(before[0], rel=1e-9)


# ------------------------------------------------------------------------------------------------ no time passes
@pytest.mark.parametrize("element", decks.SHELLS)
def test_forces_read_between_steps_are_those_of_the_converged_step(element, tmp_path):
    """Three of these shells have no update(): every force request evaluates the materials again at the committed
    strain. No time passes then, so `step` must use the ratio 0, or the force is one extrapolation ahead (3.29
    instead of 3.57 per unit area of concrete here). The reference is `reactions` without the flag on a rising load
    factor, which sets ops_Dt = 0 and with it the no-flag ratio."""
    want = decks.shell_forces(ops, element, None, str(tmp_path))["reactions"]
    got = decks.shell_forces(ops, element, "step", str(tmp_path))
    assert got == {k: pytest.approx(want, rel=2.0e-5) for k in got}, (element, want)


@pytest.mark.parametrize("element", decks.SHELLS)
def test_eigen_and_modal_increments_between_steps(element, tmp_path):
    """`eigen` makes DisplacementControl rebuild its reference load from the unbalance at lambda and at lambda + 1. Both
    must see the same law, the committed one: the forces read afterwards do not move, and neither do the iterations and
    the forces of the later steps. A response-spectrum mode of zero amplitude gives the committed force too."""
    plain, mode = decks.shell_dc(ops, element, "step")
    with_eigen, _ = decks.shell_dc(ops, element, "step", eigen_at=15)
    for k, (a, b) in enumerate(zip(with_eigen, plain)):
        assert a == pytest.approx(b, rel=1.0e-9), (element, k + 1)
    for its, force, reaction in plain:
        assert its <= 2 and force == pytest.approx(reaction, rel=1.0e-7), (element, its, force, reaction)
    want = decks.shell_forces(ops, "ASDShellQ4", None, str(tmp_path))["eleForce"]       # 15 steps, the same strains
    assert plain[14][1] == pytest.approx(want, rel=2.0e-4), element
    assert mode == pytest.approx(plain[-1][1], rel=1.0e-7), element


@pytest.mark.parametrize("integrator", sorted(decks.TRANSIENT))
def test_step_equals_the_default_law_on_equal_time_steps(integrator):
    """On equal steps the no-flag ratio is 1 inside a step and 0 where an integrator goes back to the old time
    (KRAlphaExplicit_TP does so in every step, CentralDifferenceLadruno in its first). `step` must give the same."""
    off, on = (decks.transient(ops, c, integrator) for c in (None, "step"))
    assert off[-1][2] > off[0][2] + 0.05, "the bar did not soften in the transient part"
    for k, (a, b) in enumerate(zip(on, off)):
        assert a == pytest.approx(b, rel=1.0e-7, abs=1.0e-12), (integrator, k + 1)


@pytest.mark.parametrize("element", decks.SHELLS)
def test_round_off_in_the_time_is_not_a_step(element):
    """The load factor does not always come back from `domainChanged()` to the last bit (`after_an_eigen`). With an exact
    `dT == 0` the ratio was 1 from there to the next commit: force -6.6 %, eigenvalue -6.8 %, held pass +6 % in u. The
    state does not depend on the size of the reference load, so p = 1, where it comes back, is the reference."""
    small, one = (decks.after_an_eigen(ops, element, "step", p) for p in (1000.0, 1.0))
    print(element, small, one)
    assert small["time shift"] != 0.0 == one["time shift"], "the deck lost the round-off"
    for got in (small, one):
        assert got["force after"] == pytest.approx(got["force before"], rel=1.0e-9)
        assert got["eigenvalue"] == pytest.approx(one["eigenvalue"], rel=1.0e-7)
        assert got["u, held / before"] == pytest.approx(1.0, rel=1.0e-4)


@pytest.mark.parametrize("held", [("LoadControl", 0.0), ("LadrunoLoadControl", 0.0), ("HarmonicSteadyState", 0.0, 1.0)],
                         ids=lambda h: h[0])
def test_a_held_load_extrapolates_nothing(held):
    """A step of size 0, which contact augmentation sweeps use: no time passes, so the ratio is 0. After a rising load
    the first such pass has the ratio 0 without the flag too."""
    def last(clock):
        decks._sp_series(ops, "concrete1d", clock)
        assert ops.analyze(15) == 0
        ops.integrator(*held)
        assert ops.analyze(1) == 0
        row = [ops.nodeDisp(2, 1)] + [decks.resp(ops, "concrete1d", k)[0] for k in ("stress", "implexError")]
        ops.wipe()
        return row
    on, off = last("step"), last(None)
    assert on == pytest.approx(off, rel=1.0e-9, abs=1.0e-12) and on[-1] < 1.0e-3, (on, off)


def test_displacement_control_extrapolates_at_a_zero_load_increment():
    """Under DisplacementControl the load factor is an unknown: an iterate can land on an increment of exactly 0, and
    the law must not change inside the step. Here the control step itself is 0, so the first evaluation of the step
    has that increment. The ratio stays 1: the law is the extrapolated one from the first iterate on, and Newton
    still needs two."""
    decks.series(ops, "concrete1d", "step")
    ops.load(3, 1.0)
    decks._analysis(ops, 1.0e-10)
    ops.integrator("DisplacementControl", 3, 1, 2.0 * decks.UNIT["concrete1d"])
    ops.analysis("Static")
    assert ops.analyze(15) == 0
    ops.integrator("DisplacementControl", 3, 1, 0.0)
    assert ops.analyze(1) == 0
    its, error = ops.testIter(), decks.resp(ops, "concrete1d", "implexError")[0]
    ops.wipe()
    assert its <= 2 and error > 1.0e-2, (its, error)
    # ShellMITC4 evaluates its materials when the solver asks for the residual, ASDShellQ4 in update()
    (before, mitc4), (_, asdq4) = (decks.zero_control_step(ops, e, "step") for e in ("ShellMITC4", "ASDShellQ4"))
    assert mitc4 == pytest.approx(asdq4, rel=1.0e-6) and mitc4 < 0.95 * before, (before, mitc4, asdq4)


@pytest.mark.parametrize("curve", [decks.tester_curve, decks.nd_tester_curve], ids=["uniaxial", "nd"])
def test_the_material_tester_is_not_a_held_load(curve):
    """The tester strains a material while no Domain time passes; after an analysis it must still extrapolate."""
    off, on = (curve(ops, c) for c in (None, "step"))
    assert on == pytest.approx(off, rel=1.0e-9)


def _tcl_exe():
    exe = os.environ.get("LADRUNO_TCL_EXE") or os.path.join(_DIST_BIN, "OpenSees.exe" if os.name == "nt" else "OpenSees")
    return exe if os.path.isfile(exe) else None


@pytest.mark.skipif(_tcl_exe() is None, reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
@pytest.mark.parametrize("tester", sorted(decks.TCL_TESTERS))
def test_the_tcl_testers_are_not_a_held_load(tester, tmp_path):
    """The same in the four Tcl testers: the curve after an analysis is the one of a fresh process, where nothing is
    committed yet. `ndTest revert` goes back to the committed state, so there the ratio is 0."""
    def run(prefix, clock):
        deck = tmp_path / "tester.tcl"
        deck.write_text(prefix + decks.TCL_TESTERS[tester].replace("@", clock), encoding="ascii")
        p = subprocess.run([_tcl_exe(), str(deck)], stdin=subprocess.DEVNULL, capture_output=True, text=True,
                           encoding="utf-8", errors="replace", timeout=300, cwd=str(tmp_path),
                           env=dict(os.environ, LADRUNO_OPENSEES_QUIET="1"))
        lines = [ln.split() for ln in (p.stdout + "\n" + p.stderr).splitlines()]
        out = [float(ln[1]) for ln in lines if ln and ln[0] == "OUT"]
        assert len(out) == 15, (p.stdout + p.stderr)[-2000:]
        return out, {ln[0]: float(ln[1]) for ln in lines if ln and ln[0] in ("COMMITTED", "REVERTED")}
    fresh, _ = run("", "-implexClock step")
    after, state = run(decks.TCL_ANALYSIS, "-implexClock step")
    assert after == pytest.approx(fresh, rel=1.0e-9)
    if tester == "nd":
        assert state["REVERTED"] == pytest.approx(state["COMMITTED"], rel=1.0e-9), state


# ------------------------------------------------------------------------------------------------ cut-back
def _err(rows, i, j):
    return max(r[-1] for r in rows[i:j])


@pytest.mark.parametrize("mat", ["concrete3d", "concrete1d", "steel1d"])
def test_step_is_off_after_a_change_of_step_size(mat):
    """LoadControl, 20 steps, a cut to 1/10 for 5 steps, then the full step again. The limit of `step` that the
    guide states: it misses at the first small step and at the first restored one. The no-flag ratio, 0.1 and
    10 there, does not miss, which also says that nothing caps it."""
    off, on = (decks.run_point(ops, mat, c, CUT) for c in (None, "step"))
    print(mat, "step", _err(on, I_CUT, I_CUT + 1), _err(on, I_BACK, I_BACK + 1),
          "no flag", _err(off, I_CUT, I_BACK + 1))
    assert min(_err(on, I_CUT, I_CUT + 1), _err(on, I_BACK, I_BACK + 1)) > 1.0e-2      # 0.020 or more
    assert _err(off, I_CUT, I_BACK + 1) < 1.0e-4                                      # 3e-5 or less


@pytest.mark.parametrize("mat", TRUSS_MATS)
def test_change_of_step_size_in_a_structure(mat):
    """The same path with a free node: distance of u2 to the implicit solution, in step increments."""
    ref = decks.sp_series(ops, mat, None, CUT, implex=False)

    def dist(clock):
        rows = decks.sp_series(ops, mat, clock, CUT)
        return max(abs(a[0] - b[0]) for a, b in list(zip(rows, ref))[I_CUT:I_BACK + 1]) / abs(decks.UNIT[mat])
    on, off = dist("step"), dist(None)
    print(mat, "u2 error, step", on, "no flag", off)
    assert on > 0.1 and off < 0.1 * on, (mat, on, off)


# ------------------------------------------------------------------------------------------------ the rest of dtime_n
@pytest.mark.parametrize("mat", ["concrete3d", "concrete1d"])
def test_viscosity_keeps_its_time(mat):
    """`eta` uses dtime_n in the implicit pass only. On a prescribed strain the committed (implicit) stress does
    not depend on the ratio, so the flag does not change it; `eta` does. The tolerance is for the brick, whose
    lateral displacements are free: 2e-16 there, 0 in the bar."""
    def stress(clock, *extra):
        return [r[0] for r in decks.run_point(ops, mat, clock, CUT, extra=extra)]
    off = stress(None, "-eta", 2.0)
    assert stress("step", "-eta", 2.0) == pytest.approx(off, rel=1e-13)
    assert max(abs(a / b - 1.0) for a, b in zip(off, stress(None))) > 0.1       # 0.25


@pytest.mark.parametrize("mat", ["concrete3d", "concrete1d"])
def test_alpha_multiplies_the_ratio(mat):
    """-implexAlpha 0 with `step` extrapolates nothing: the bits of `-implexAlpha 0` without the flag, whose
    ratio is multiplied by zero; and it differs from alpha 1."""
    zero = decks.run_point(ops, mat, "step", CUT, extra=("-implexAlpha", 0.0))
    assert zero == decks.run_point(ops, mat, None, CUT, extra=("-implexAlpha", 0.0))
    assert _err(zero, 0, 20) > 10.0 * _err(decks.run_point(ops, mat, "step", CUT), 0, 20)


@pytest.mark.parametrize("mat", decks.MATS)
def test_step_ignores_the_dtime_parameters(mat):
    """dTime / dTimeCommit replace ops_Dt in the material, so without the flag they set the ratio (here 0.25 on
    a uniform ramp). `step` does not read them; dtime_n itself still follows them."""
    def last(clock, parameters):
        decks.point(ops, mat, clock)
        assert ops.analyze(10) == 0
        if parameters:
            ops.setParameter("-val", 0.5, "-ele", 1, "dTime")
            ops.setParameter("-val", 2.0, "-ele", 1, "dTimeCommit")
        assert ops.analyze(1) == 0
        out = [decks.resp(ops, mat, k) for k in ("stress", "tangent", "implexError")]
        assert decks.resp(ops, mat, "time")[:2] == ([0.5, 0.5] if parameters else [1.0, 1.0])
        ops.wipe()
        return out
    assert last("step", True) == last("step", False)
    assert last(None, True)[2][0] > last(None, False)[2][0] + 1.0e-2


# ------------------------------------------------------------------------------------------------ state
@pytest.mark.parametrize("clock", [None, "step"])
@pytest.mark.parametrize("mat", decks.MATS)
def test_database_round_trip_keeps_the_flag(mat, clock, tmp_path):
    """Saved, wiped and restored into an empty model just before the cut: the broker makes the material, so the
    flag and dtime_n_commit must come from recvSelf, or the ratio of the next step (1 or 0.1) is wrong."""
    want = decks.run_point(ops, mat, clock, CUT)
    got = decks.run_point(ops, mat, clock, CUT, save_at=I_CUT, db=str(tmp_path / "db"))
    for k, (a, b) in enumerate(zip(got, want)):
        assert a == pytest.approx(b, rel=1e-9, abs=1e-9), (mat, clock, k)


@pytest.mark.parametrize("mat", decks.MATS)
def test_reset_keeps_the_flag(mat):
    want = decks.run_point(ops, mat, "step", CUT)
    decks.point(ops, mat, "step")
    assert ops.analyze(15) == 0
    ops.reset()
    rows = []
    for d in CUT:
        ops.integrator("LoadControl", d)
        assert ops.analyze(1) == 0
        rows.append(decks.resp(ops, mat, "stress") + decks.resp(ops, mat, "tangent")
                    + decks.resp(ops, mat, "implexError"))
    ops.wipe()
    for a, b in zip(rows, want):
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
    _make(kind, "-implexClock", "step", "-implex")            # any order
    for bad in (("-implexClock", "step"), ("-implex", "-implexClock", "pseudo"), ("-implex", "-implexClock")):
        with pytest.raises(Exception):
            _make(kind, *bad)
    ops.wipe()
