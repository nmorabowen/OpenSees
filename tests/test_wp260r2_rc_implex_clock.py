"""WP-260r2: `-implexClock step` on LadrunoRCConcrete (3D, plate-fibre, plane-stress and beam-fibre views) and on
LadrunoRCFiniteStrain. The same option as WP-260r gave the three ASD materials.

Under `-implex` both materials extrapolate the damage thresholds and the plastic strains with `ops_Dt / dt_commit`,
bounded to (0, 2]. Under DisplacementControl `ops_Dt` is the load-factor increment, an unknown, so the law moves at
every iterate. `step` makes the ratio 1 (times `-implexAlpha`), and 0 where no time passes.

These materials also recompute the stress split and the crack-shear terms at the current strain in every iterate, so a
fixed ratio does not give two iterations per step as it does for ASDConcrete3D. It pays with `-dualTangent` and plain
Newton, which is the pair the wall tests use.

What the tests compare against: the no-flag law on the same displacement path driven by LoadControl, where `ops_Dt` is
constant and both ratios are 1; and, for the bits without the flag, an unmodified build (LADRUNO_REF_BIN).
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
from _testbed import asd_implex_decks as asd          # noqa: E402
from _testbed import rc_implex_decks as decks         # noqa: E402
from _testbed.subprocess_run import pinned_child      # noqa: E402

pytestmark = [pytest.mark.zone_a]

CUT = decks.CUT
I_CUT, I_BACK = 20, 25          # first step of the 1/10 cut, first restored step


def _same(a, b, tol=1e-9):
    assert len(a) == len(b)
    for k, (x, y) in enumerate(zip(a, b)):
        assert x == pytest.approx(y, rel=tol, abs=tol), k


# ------------------------------------------------------------------------------------------------ no flag
def _child(bindir, case, threads, clock=None, *, knows_flag=True):
    """The digest of `case` in a fresh process on the engine in `bindir`, MKL on one thread, and its stderr.
    `knows_flag`: whether `-implexClock step` must do something in that engine."""
    script = os.path.join(os.path.dirname(os.path.abspath(decks.__file__)), "rc_implex_decks.py")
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
    ref, _ = _child(os.environ["LADRUNO_REF_BIN"], case, 1, knows_flag=False)
    here = os.path.dirname(os.path.abspath(ops.__file__))
    for threads in (1, 4) if case.startswith("wall") else (1,):
        assert _child(here, case, threads)[0] == ref, (case, threads)


@pytest.mark.parametrize("clock", [None, "step"])
def test_wall_threads_equal_serial(clock):
    here = os.path.dirname(os.path.abspath(ops.__file__))
    four, log = _child(here, "wall_full", 4, clock)
    if "built WITHOUT LADRUNO_OPENMP" in log:
        pytest.skip("binary built with LADRUNO_OPENMP=OFF")
    if (os.cpu_count() or 1) < 4:
        pytest.skip("fewer than 4 hardware threads")
    assert "element update loop THREADED on 4 threads" in log, log[-3000:]
    assert four == _child(here, "wall_full", 1, clock)[0]


# ------------------------------------------------------------------------------------------------ step
@pytest.mark.parametrize("view", decks.VIEWS)
def test_step_is_the_ratio_one_in_every_view(view):
    """On equal LoadControl steps the no-flag ratio is 1, so both laws are the same; after a cut to 1/10 the no-flag
    ratio is 0.1 and `step` stays at 1. Both classes and the three reduced views must take the flag."""
    off, on = (decks.run_point(ops, view, c, CUT) for c in (None, "step"))
    _same(on[:I_CUT], off[:I_CUT])
    print(view, "implexError at the cut: step", on[I_CUT][-1], "no flag", off[I_CUT][-1],
          "| at the restored step: step", on[I_BACK][-1], "no flag", off[I_BACK][-1])
    assert on[I_CUT][-1] > 1.0e-2 and off[I_CUT][-1] < 1.0e-6


@pytest.mark.parametrize("opts", sorted(decks.WALLS))
def test_step_wall_under_displacement_control(opts):
    """The clock is gone from the law: DisplacementControl gives the base shear of the same path driven by LoadControl,
    where the no-flag ratio is 1, and takes as many iterations. Without the flag the same Newton needs many more
    or fails."""
    on = decks.wall(ops, decks.WALLS[opts], "step")
    ref = decks.wall(ops, decks.WALLS[opts], None, drive="sp")
    off = decks.wall(ops, decks.WALLS[opts], None)
    print(opts, "step", sum(on["its"]), on["its"], "| LoadControl path", sum(ref["its"]), ref["its"],
          "| no flag", off["ok"], sum(off["its"]), off["its"])
    assert on["ok"] and ref["ok"] and on["damage"] > 0.9, on
    # round-off (a preload changed by 1e-12, MKL threads) moves the shear by up to 0.5 % while the first cracks form,
    # and by up to 0.12 % after step 5
    assert on["shear"][:5] == pytest.approx(ref["shear"][:5], rel=1.0e-2)
    assert on["shear"][5:] == pytest.approx(ref["shear"][5:], rel=3.0e-3)
    assert max(on["its"]) <= 8
    assert not off["ok"] or sum(off["its"]) > 1.5 * sum(on["its"]), "the control lost the defect"


@pytest.mark.parametrize("view", decks.VIEWS)
def test_a_failed_step_shows_the_committed_state(view):
    """After a refused step the committed strain is evaluated once more. LadrunoRCFiniteStrain reports the extrapolated
    stress of a step until then, the others the implicit one, so there the two differ by the IMPL-EX error (1e-6)."""
    before, after = decks.after_a_failed_step(ops, view, "step")
    assert abs(before[0]) > 1.0
    assert after == pytest.approx(before, rel=1e-5 if view == "finite" else 1e-6, abs=1e-6), view
    assert abs(decks.after_a_failed_step(ops, view, None)[1][0] / before[0] - 1.0) > 0.05, "the control lost the fault"


@pytest.mark.parametrize("last", [3.0, 0.1])
@pytest.mark.parametrize("view", decks.VIEWS)
def test_a_failed_step_after_a_step_of_another_size(view, last):
    """As above, after a step of another size, where the IMPL-EX error is large. The stress after the refused step is the
    implicit one of the last step in every view: LadrunoRCConcrete reported it already (the beam fibre solves its
    lateral strain again, 0.1 %), LadrunoRCFiniteStrain reported the extrapolated one until then."""
    want = decks.after_a_failed_step(ops, "3d", "step", last=last)[0][0]
    before, after = decks.after_a_failed_step(ops, view, "step", last=last)
    assert after[0] == pytest.approx(want, rel=3.0e-3), view
    if view == "finite":
        assert abs(before[0] / after[0] - 1.0) > 0.05, "LadrunoRCFiniteStrain now reports the implicit stress: fix the guide, 7.1"
    else:
        assert after == pytest.approx(before, rel=2.0e-3 if view == "beamfiber" else 1.0e-6, abs=1.0e-6), view


@pytest.mark.parametrize("element", asd.SHELLS)
def test_forces_read_between_steps_are_those_of_the_converged_step(element, tmp_path):
    """Three of these shells evaluate the material again whenever a force is asked for, also between steps. The
    reference is the force of ASDShellQ4, which keeps the converged stress, right after the step."""
    concrete = ("LadrunoRCConcrete", 1, decks.E, decks.NU, *decks.LAWS)
    want = asd.shell_forces(ops, "ASDShellQ4", None, str(tmp_path), concrete=concrete)["eleForce"]
    got = asd.shell_forces(ops, element, "step", str(tmp_path), concrete=concrete)
    assert got == {k: pytest.approx(want, rel=2.0e-4) for k in got}, (element, want)


@pytest.mark.parametrize("element", ["ASDShellQ4", "ShellMITC4"])
def test_eigen_between_steps_changes_nothing(element):
    """`eigen` makes DisplacementControl rebuild its reference load at the committed state (WP-260r). The forces read
    after it, and those of the later steps, are those of the run without it. The next step may take fewer iterations:
    with the default tangent a commit leaves the implicit one for the predictor, and `eigen` forms it again."""
    concrete = ("LadrunoRCConcrete", 1, decks.E, decks.NU, *decks.LAWS)
    plain, mode = asd.shell_dc(ops, element, "step", concrete=concrete)
    with_eigen, _ = asd.shell_dc(ops, element, "step", eigen_at=15, concrete=concrete)
    _same([r[1:] for r in with_eigen], [r[1:] for r in plain])
    assert all(a[0] <= b[0] for a, b in zip(with_eigen, plain)), (with_eigen, plain)
    assert mode == pytest.approx(plain[-1][1], rel=1.0e-7)


@pytest.mark.parametrize("view", ["3d", "finite"])
def test_alpha_multiplies_the_ratio(view):
    """-implexAlpha 0 extrapolates nothing, with or without the flag."""
    zero = decks.run_point(ops, view, "step", CUT, extra=("-implexAlpha", 0.0))
    _same(zero, decks.run_point(ops, view, None, CUT, extra=("-implexAlpha", 0.0)))
    assert max(r[-1] for r in zero[5:20]) > 1.0e-2
    half, one = (decks.run_point(ops, view, "step", CUT, extra=("-implexAlpha", a)) for a in (0.5, 1.0))
    assert half != one
    _same(one, decks.run_point(ops, view, "step", CUT))


# ------------------------------------------------------------------------------------------------ state
@pytest.mark.parametrize("clock", [None, "step"])
@pytest.mark.parametrize("view", decks.VIEWS)
def test_database_round_trip_keeps_the_flag(view, clock, tmp_path):
    """Saved, wiped and restored into an empty model just before the cut, where the two ratios differ (1 or 0.1)."""
    want = decks.run_point(ops, view, clock, CUT)
    _same(decks.run_point(ops, view, clock, CUT, save_at=I_CUT, db=str(tmp_path / "db")), want)


@pytest.mark.parametrize("view", decks.VIEWS)
def test_reset_keeps_the_flag(view):
    want = decks.run_point(ops, view, "step", CUT)
    decks.point(ops, view, "step")
    assert ops.analyze(15) == 0
    ops.reset()
    rows = []
    for d in CUT:
        ops.integrator("LoadControl", d)
        assert ops.analyze(1) == 0
        rows.append(decks.read(ops, view))
    ops.wipe()
    _same(rows, want)


# ------------------------------------------------------------------------------------------------ parser
@pytest.mark.parametrize("kind", ["LadrunoRCConcrete", "LadrunoRCFiniteStrain"])
def test_parser(kind):
    def make(*opts):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        ops.nDMaterial(kind, 1, decks.E, decks.NU, *decks.LAWS, *opts)
    make("-implex", "-implexClock", "step")
    make("-implexClock", "step", "-implex")            # any order
    for bad in (("-implexClock", "step"), ("-implex", "-implexClock", "pseudo"), ("-implex", "-implexClock")):
        with pytest.raises(Exception):
            make(*bad)
    ops.wipe()
