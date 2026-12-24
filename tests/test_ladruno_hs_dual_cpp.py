"""WP-268: dual-number IFT oracle and bit-identity lane for the LadrunoHS kernel.

Compiles tests/ladruno_hs_dual_check.cpp (pure: SRC/material/nD/LadrunoHSKernel.h,
which pulls in LadrunoDual.h) with g++ and gates, over 90 scenarios (the five return-map
regimes and the tension corner, Mohr-Coulomb and Matsuoka-Nakai, HS and HSsmall,
sigma3 and mean-p stiffness, a non-proportional committed path, the WP-210 states
q_tr -> 0 and the tension cutoff above the apex in all six modes (the hardening cap of WP-1368
with the trial below and above the cut), the tension cutoff at
the floored apex p_cut = p_min - a (WP-285 G07), the stress-free c' = 0 / c' = 1 apex point
and the c' = 0 point with a cap a hair above the apex (WP-285 part 3, SFAPEX), four dense dilatant steps
that return on the shear+cap corner (WP-1264), and states 1e-7 either side of every
regime switch found along ten strain rays). Every gate below is
ALSO applied inside the C++ check, which exits non-zero (FAILTOL lines) on any miss, so a
mutated kernel cannot print LADRUNO_HS_DUAL_OK (WP-268 review m4):

  * SENS: the hand-coded sens = d(p, q)/d(p_tr, q_tr, x, Ge) of regimes 1, 2, 3 and the
    tension corner equals the dual IFT sens -J_y^{-1} J_z of the templated residual to
    round-off (measured worst 1.9e-15). "resid" ties the residual to the solver: it
    vanishes at the solver's converged point;
  * FULL: the shipped 6x6 C_alg equals a Dual<8> chain (trial stress, invariants, Lode
    factors, IFT, radial reconstruction) to round-off for every hand regime (2.6e-15),
    and with `-cornerSens dual` for EVERY regime (7.7e-15), whose stress is bit-identical
    to the default's. At a fully detached tension return (modes 2 and 5: p and q both pinned
    at p_cut; before WP-1368 modes 2 and 3) the kernel ships the consistent tangent PLUS 1e-3 C_e (WP-285 G07 floor, owner
    decision), so those rows (floor=1) compare C_alg with the dual chain plus that floor;
    since WP-285 part 3 (owner decision 2026-12-10) also a return whose q_lim is exactly
    0 (the stress-free c' = 0 apex point; SFAPEX rows, the reconstruction transcription gated);
  * the corner regimes' shipped central-difference sens (the default): 2e-9 to 3e-8 away
    from regime switches, but 0.07-0.29 off a ONE-SIDED FD of the stress in a band just
    past the failure -> failure+cap switch (deps_v^pc < ~3e-11, the FD step straddles
    max(0, deps_v^pc)), while -cornerSens dual, which takes the active cap branch, is
    <= 1.1e-7 there, including at a round-off negative deps_v^pc (BAND lines; quirk
    WP-268-hs-corner-fd-sens-straddles-cap-kink);
  * DEGEN: near a cross-cluster repeated eigenvalue of the increment the reset-projector
    derivative is floored (kResetGapFloor): max|C| <= ~1.6 C_e over d/a 1e-1 .. 1e-13 and
    history x0.1-10 (without the floor 1.1e15 / 1.9e5), exact against FD above the floor;
  * LODE: the hand d(Theta, k3, Theta_sig, k1)/dx equal the dual Lode factors (1.3e-15),
    and the transcription's values are bit-identical to the kernel's;
  * GSEC: HSsmall G_sec and dG_sec/deps equal a dual form of the WP-323 measure written with the
    projectors of the strain increment (no eigenvectors, no hand derivative), in every reset class:
    1e-10 and 1e-9 (measured 1e-15 and 7.7e-12); the legs with a reversal also against a Richardson
    central FD (1e-5, measured 2.7e-6). Break-the-gate: the same form with the axes held fixed (the
    rotation term dropped) misses by 78-98 % after a partial reversal. A verbatim copy of the
    pre-WP-268 predictor, which measures the history by the norm of H, gives the same G_sec, H and
    gamma_hist_max on the proportional legs (1e-12, measured 8e-16) and another G_sec on the
    synthetic partial reversal (8 %). The state before the partial-reversal legs is reached in one
    committed step since WP-323: in two, the second no longer rejoins and the last step reverses
    nothing;
  * FDC: C_alg vs a Richardson FD of the whole return map on every HSsmall state
    (<= 3.3e-9; the shear+cap state carries the corner FD sens);
  * IMPLEX: the IMPL-EX tangent LadrunoHS ships (implex_predictor_3d_comp) equals the
    dual derivative of the extrapolated map, and the pre-WP-268 tangent C_e(G_sec) does
    NOT on HSsmall (18.5 % at first loading, 16-19 % after a reversal): break-the-gate;
  * MUT: dropping one sens term or symmetrizing C_alg misses by > 10x tol;
  * BITID: implex_predictor_3d_comp and the reconstruction transcription bit-identical;
  * QTR0VT / QTR0VD (WP-285 G15, issue 1201): at a gamma_p-virgin isotropic state (committed
    gamma_p <= 1e-12) an isotropic cap step has q_tr = 0, and any q > 0 activates shear there,
    so the one-sided limit of the tangent is the shear+cap return, not the cap-only one the
    isotropic branch shipped (10-26 % too stiff). Along TXC, the kernel's q = 0 Lode convention
    (x = +1), the fixed tangent equals the dual (<= 1e-6, measured 1.4e-7 on the prototype) and
    a one-sided FD2 of the stress (<= 1e-6); the old tangent misses by > 1e-2. Off x = +-1 no
    q_tr = 0 tangent is exact (an O(1) shear-normal Lode coupling, the printed iso_floor), so
    the criterion there is "no direction worse than the shipped tangent": strict for plain HS,
    non-strict for HSsmall, whose gamma_p-virgin point keeps an O(1) dGe/deps kink of its own.
    The QTR0V rows stay on shear 12 under the strict xfail (unattainable for any q_tr = 0 tangent).
  * ORIGIN (WP-285 G08): Masing splits of a flipped HSsmall point (small-strain origin
    e_dev_ref = dev(eps0) != 0) with no, full and partial reset: dGe_deps vs a Richardson FD
    (<= 1e-5, measured 7.6e-11), the flipped point against its -sig03 twin (<= 1e-12, 1.2e-15),
    and the pre-WP-268 transcription, which measures the rejoin from the strain origin, missing
    the twin (> 1e-3, measured >= 1.04); the same states join FDC (<= 1.6e-11).
  * plaxis_ rows (WP-310 G10): `-smallStrainMeasure plaxis` reads gamma_07 as gamma_07 * 2/sqrt3
    (HSParams::gamma07_k(); the transcriptions read it through the accessor too). The HSsmall states
    and increments again on the rescaled gamma, MC and MN: GSEC virgin and Masing cross,
    IMPLEX virgin (with the pre-WP-268 must-miss), FDC shear and Masing cross, under the gates above.

The bit-identity lane compiles tests/ladruno_hs_bitid_dump.cpp. Of the plain HS sets it compares
every record bit for bit (every double printed %a), with the exceptions below. WP-323 changed how
HSsmall measures the strain history on a turning path, so the HSsmall sets are compared only where
the two measures are the same number: the single steps from H = 0 and the first step of each
committed path, 3,801 "S" records, numerically (1e-9 relative; 1e-6 for the tangent of the two
corner regimes, whose shipped sens is a central difference with h = 1e-8 that turns a last-bit
change into 1e-7; with -cornerSens dual those agree to 3e-13). The 84 HSsmall paths that go on stop
there ("K wp323"); their later steps are covered by GSEC, FDC, ORIGIN and
tests/test_wp323_hssmall_axis_history_cpp.py. The exceptions: WP-285 G07 changed the return of every
trial with p_cut at the floored apex and p_tr <= p_cut, so those 1,208 trials print a "g07"
placeholder (on a K path the first one ends the path, since every later committed state inherits the
change). WP-1368 lets the cap harden at the mean cut: the 29 trials whose q the committed cap held there
(the old corner mode 3; 22 plain HS, 7 HSsmall) print a "w1368" placeholder. The 6x6 tangent of 311
records is skipped, the state columns still compared: 160 gamma_p-virgin isotropic cap states with
q_tr = 0, whose tangent WP-285 G15 corrected, and 151 fully detached tension returns above the floored
apex (tension corner mode 2), whose tangent carries the 1e-3 C_e floor of WP-285 G07. Before WP-323
the HSsmall paths ran to their end: 9,552 records, 1,232 "g07" placeholders and, before WP-1368, 448
skipped tangents (104 of them partial history resets, WP-268; 184 detached returns, modes 2 and 3).
The lane also compiles the pre-existing
tests/ladruno_hs_kernel_check.cpp twice -- against `git show PRE_SHA:<kernel>` on a first
-I and against the current header -- and requires byte-identical output. Skipped when the
pre-WP-268 commit is not in the clone (shallow CI checkouts). The old build defines
LADRUNO_HS_CHECK_PRE_WP268_KERNEL, which compiles out the kernel_check admissibility checks
added after WP-268 (WP-282 G22: finalize refuses c < 0); they print nothing to stdout.
"""
import os
import re
import shutil
import subprocess
import tempfile

import pytest

from _cxx import cxx_runtime_flags  # WP-199: static GCC runtime on Windows

pytestmark = [pytest.mark.zone_a, pytest.mark.t1]

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.normpath(os.path.join(_HERE, ".."))
_SRC_ND = os.path.join(_REPO, "SRC", "material", "nD")
PRE_SHA = "abdcf10262496bca4a14d4e7ec4d8781c272f362"   # origin/ladruno when WP-268 branched
_KERNEL_REL = "SRC/material/nD/LadrunoHSKernel.h"

TOL_HAND = 1e-12      # hand sens and hand-regime C_alg vs dual (measured <= 2.6e-15)
TOL_DUALOPT = 1e-12   # -cornerSens dual C_alg vs dual chain, all regimes (measured 7.7e-15)
TOL_RESID = 1e-11     # templated residual at the solver's converged point (measured 1.0e-12)
TOL_FD_OFFBAND = 1e-6  # corner FD sens away from the cap kink (measured <= 3e-8)
TOL_IMPLEX = 1e-12    # IMPL-EX tangent vs dual derivative of the executed map (1.3e-15)
TOL_IMPLEX_FD = 1e-5  # ... vs central FD where the eigen-solver forbids a dual (7.5e-7)
GAP_MIN = 1e-3        # the pre-WP-268 HSsmall IMPL-EX tangent must miss by at least this


def _gxx():
    g = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if g is None:
        pytest.skip("no C++ compiler available")
    return g


def _build_run(src, includes, td, name, defines=()):
    exe = os.path.join(td, name + ".exe")
    cmd = [_gxx(), "-O2", "-std=c++17", "-ffp-contract=off"]
    for d in defines:
        cmd += ["-D" + d]
    for inc in includes:
        cmd += ["-I", inc]
    cmd += [src, "-o", exe, *cxx_runtime_flags()]
    cc = subprocess.run(cmd, stdin=subprocess.DEVNULL, capture_output=True, text=True)
    assert cc.returncode == 0, f"g++ failed:\n{cc.stderr}"
    rr = subprocess.run([exe], stdin=subprocess.DEVNULL, capture_output=True, text=True)
    return rr


@pytest.fixture(scope="module")
def oracle():
    with tempfile.TemporaryDirectory() as td:
        rr = _build_run(os.path.join(_HERE, "ladruno_hs_dual_check.cpp"), [_SRC_ND], td, "hsdual")
    assert rr.returncode == 0, f"oracle failed:\n{rr.stdout[-4000:]}\n{rr.stderr}"
    rows = {}
    for line in rr.stdout.splitlines():
        p = line.split()
        if p:
            rows.setdefault(p[0], []).append(line)
    return rr.stdout, rows


def _kv(line):
    return {k: v for k, v in re.findall(r"(\w+)=(\S+)", line)}


def test_oracle_ok(oracle):
    out, rows = oracle
    assert "LADRUNO_HS_DUAL_OK" in out
    assert not any(k.startswith("FAIL") for k in rows), [k for k in rows if k.startswith("FAIL")]
    m = re.search(r"scenarios=(\d+)", out)
    assert m and int(m.group(1)) >= 60


def test_lode_factors(oracle):
    (line,) = oracle[1]["LODE"]
    kv = _kv(line)
    assert kv["value_bitid"] == "1"
    assert float(kv["err"]) <= 1e-13


def test_hand_sens_equal_dual_ift(oracle):
    rows = oracle[1]["SENS"]
    regimes = set()
    for line in rows:
        p, kv = line.split(), _kv(line)
        assert float(kv["resid"]) <= TOL_RESID, line
        if kv["src"] == "hand":
            regimes.add(p[2])
            assert float(kv["err"]) <= TOL_HAND, line
    assert {"shear", "failure", "cap", "tension"} <= regimes


def test_full_tangent_equals_dual_chain(oracle):
    rows = oracle[1]["FULL"]
    seen = set()
    for line in rows:
        p, kv = line.split(), _kv(line)
        seen.add(p[2])
        assert kv["stress_bitid"] == "1" and kv["recon_bitid"] == "1", line
        assert float(kv["err_dualopt"]) <= TOL_DUALOPT, line
        assert float(kv["sig"]) <= 1e-13, line
        if p[2] not in ("shear_cap", "failure_cap"):
            assert float(kv["err"]) <= TOL_HAND, line
    assert {"shear", "failure", "cap", "shear_cap", "failure_cap", "tension"} <= seen
    # the gate can tell a symmetrized tangent: the non-associated states are unsymmetric
    assert max(float(_kv(l)["asym"]) for l in rows) > 0.1


def test_corner_fd_sens_measured(oracle):
    rows = oracle[1]["SENS"]
    corner = [l for l in rows if _kv(l)["src"] == "fd"]
    assert len(corner) >= 10
    # off the cap-hardening kink the shipped FD is good to ~1e-8
    off = [l for l in corner if float(_kv(l)["deps_v_pc"]) > 1e-9]
    assert off and all(float(_kv(l)["err"]) <= TOL_FD_OFFBAND for l in off)
    rows = oracle[1]["BAND"]
    assert len(rows) >= 8
    for line in rows:
        kv = _kv(line)
        if int(kv["dirs"]) == 0:
            continue
        # -cornerSens dual vs a one-sided FD of the stress: right everywhere in the band
        assert float(kv["err_dual"]) <= 1e-5, line
        if float(kv["deps_v_pc"]) > 1e-9:
            assert float(kv["err_fd"]) <= TOL_FD_OFFBAND, line


def test_qtr_zero_limit(oracle):
    # with the shear surface inactive (gamma_p = 0.05): O(q_tr) at q_tr = 6.5e-5
    for line in oracle[1]["QTR0"]:
        assert float(_kv(line)["err"]) <= 1e-6, line


@pytest.mark.xfail(strict=True, reason="unattainable for ANY isotropic q_tr = 0 tangent (WP-285 "
                   "G15): along shear 12 the one-sided limit at a gamma_p-virgin isotropic state "
                   "carries an O(1) shear-normal Lode coupling (C[3][0], C[3][2]) that every "
                   "isotropic tangent leaves at zero, a floor of 4.94e-2 (MC) / 6.50e-2 (MN) on "
                   "this row's err (QTR0VD iso_floor). G15 gave the branch the shear+cap limit "
                   "at x = +1, gated along TXC in test_qtr_zero_limit_virgin_txc. WP-268 review "
                   "m2; issue 1201; quirk WP-285-hs-isotropic-tangent-is-a-directional-limit")
def test_qtr_zero_limit_virgin(oracle):
    for line in oracle[1]["QTR0V"]:
        assert float(_kv(line)["err"]) <= 1e-6, line


def test_qtr_zero_limit_virgin_txc(oracle):
    """WP-285 G15 (issue 1201): the gamma_p-virgin isotropic cap tangent along TXC (x = +1, the
    kernel's q = 0 convention) equals the one-sided limit. Tolerance 1e-6 = the WP-268 QTR0 one,
    not moved: the gap to the dual at q_tr = 6.5e-5 is O(q_tr). Break-the-gate: the pre-WP-285
    cap-only tangent misses by > 1e-2 (measured 8.3e-2 to 9.6e-2)."""
    rows = oracle[1]["QTR0VT"]
    assert len(rows) == 8, rows   # MC/MN x sigma3/mean-p x c 5/0
    for line in rows:
        kv = _kv(line)
        assert kv["regime_at_qtr"] == "shear_cap", line
        assert float(kv["err"]) <= 1e-6, line
        assert float(kv["err_fd2"]) <= 1e-6, line
        assert float(kv["err_old"]) > 1e-2, line


def test_qtr_zero_virgin_no_direction_worse(oracle):
    """WP-285 G15: off x = +-1 no q_tr = 0 tangent is exact; the fixed criterion is that no
    direction gets worse than with the shipped pre-WP-285 tangent (error along the direction):
    strictly better for plain HS, not worse for HSsmall (its own O(1) dGe/deps kink at gamma = 0
    dominates both, ~1.0)."""
    rows = oracle[1]["QTR0VD"]
    sets = {}
    for line in rows:
        p, kv = line.split(), _kv(line)
        sets.setdefault(p[1], []).append(p[2])
        new, old = float(kv["err_new"]), float(kv["err_old"])
        if p[1].startswith("hss_"):
            assert new <= old, line
        else:
            assert new < old, line
    assert sorted(sets) == ["hs_mc", "hs_mn", "hss_mc", "hss_mn"], sets
    for dirs in sets.values():
        assert len(dirs) == 12 and {"txe", "d12", "x0", "mix"} <= set(dirs), dirs


def test_reset_projector_floor(oracle):
    rows = oracle[1]["DEGEN"]
    assert len(rows) >= 60
    for line in rows:
        if "worst" in line:
            assert float(line.split("max|C|/C_e=")[1].split()[0]) <= 3.0, line
            continue
        kv = _kv(line)
        fd = float(line.split("dGe_vs_fd=")[1])
        if fd >= 0.0:   # above the floor: the exact derivative is kept
            assert fd <= 1e-5, line


def test_floored_apex_tension_matches_dual(oracle):
    """WP-285 (G07): the tension cutoff at the floored apex (p_cut = p_min - a: sigma_t = 10 c cot
    phi, the T5 deck c 0.02 / phi 27.47 and c = 0, MC and MN) goes through solve_tension_corner, so
    its hand sens and its C_alg equal the dual to TOL_HAND (1e-12, this file's hand-sens bar, not
    moved); a fully detached row (mode 2 or 5) is compared with the dual chain plus the G07 floor
    (1e-3 C_e, owner decision), as every detached row (test_detached_tension_rows_carry_the_floor).
    Before WP-285 the kernel collapsed these trials to sigma = p_cut I with 1e-3 C_e and no
    lambda_t test, reported as an APEX row and not gated (FAILSOLVE where solve_tension_corner says
    lambda_t < 0, FAILRECON / full_hand 0.98-1.06 on the rest)."""
    out, rows = oracle
    assert "APEX" not in rows, rows.get("APEX")
    sens = [ln for ln in rows["SENS"] if ln.split()[1].startswith("tension_apex")]
    full = [ln for ln in rows["FULL"] if ln.split()[1].startswith("tension_apex")]
    for lode in ("mc", "mn"):
        assert any(ln.split()[1].endswith("_" + lode) for ln in sens), (lode, sens)
        assert any(ln.split()[1].endswith("_" + lode) for ln in full), (lode, full)
    assert {ln.split()[1] for ln in sens} == {ln.split()[1] for ln in full}, (sens, full)
    for line in sens:
        kv = _kv(line)
        assert kv["src"] == "hand" and float(kv["err"]) <= TOL_HAND, line
    for line in full:
        kv = _kv(line)
        assert kv["recon_bitid"] == "1" and kv["stress_bitid"] == "1", line
        assert float(kv["err"]) <= TOL_HAND and float(kv["err_dualopt"]) <= TOL_DUALOPT, line


# WP-285 (G07 floor, owner decision 2026-12-10): the FULL rows of fully detached tension returns
# (solve_tension_corner modes 2 and 3) above the floored apex, declared before the run from the tmode
# column of the pre-floor oracle (HEAD 153841d50): these four carry the floor. Since WP-285 G07 the
# floored-apex rows (tension_apex*) go through the corner too; their detached ones carry it as well
# (declared before the G07 run: the tension_apex* rows with tmode 2/3, at least one per lode shape).
# WP-1368: with the hardening cap the old mode-3 rows (tension_m3_*) are mode 5, failure line and cap, still
# detached (tension_m5_*); modes 3 and 4 keep a deviatoric stiffness and carry no floor.
DETACHED_ROWS = {"tension_m2_mc", "tension_m5_mc", "tension_m2_mn", "tension_m5_mn"}
CUT_ROWS = {f"tension_cut_{h}_m{m}_{s}_{lode}": m for h in ("hs", "hss") for m in (3, 4, 5)
            for s in ("direct", "over") for lode in ("mc", "mn")}


def test_detached_tension_rows_carry_the_floor(oracle):
    """WP-285 G07 floor ("keep a 1e-3*C_e tangent floor at a fully detached tension point ... Only
    the tangent changes"): a tension return in mode 2 (failure line at p_cut) or 5 (failure line and cap, WP-1368)
    ships C_alg = (consistent tangent) + 1e-3 C_e. Its FULL row is gated against the dual chain plus
    that floor at the file's hand bar (TOL_HAND 1e-12, not moved), its stress and the reconstruction
    transcription (which adds the same floor) bit for bit; every other tension row (modes 0, 1, 3, 4)
    carries no floor. Before the floor the four declared rows miss by ~1e-3 (FAILTOL full_hand)."""
    out, rows = oracle
    tmode = {ln.split()[1]: int(_kv(ln)["tmode"]) for ln in rows["SENS"]}
    floored = set()
    for line in rows["FULL"]:
        name, reg, kv = line.split()[1], line.split()[2], _kv(line)
        if kv["floor"] == "1":
            floored.add(name)
            assert reg == "tension" and tmode[name] in (2, 5), line
            assert kv["recon_bitid"] == "1" and kv["stress_bitid"] == "1", line
            assert float(kv["err"]) <= TOL_HAND and float(kv["err_dualopt"]) <= TOL_DUALOPT, line
        elif reg == "tension":
            assert tmode[name] in (0, 1, 3, 4), line
    assert DETACHED_ROWS <= floored, sorted(floored)
    cut5 = {n for n, m in CUT_ROWS.items() if m == 5}
    assert cut5 <= floored, sorted(floored)
    apex = floored - DETACHED_ROWS - cut5
    assert all(n.startswith("tension_apex") for n in apex), sorted(apex)
    for lode in ("mc", "mn"):
        assert any(n.endswith("_" + lode) for n in apex), (lode, sorted(apex))


def test_hardening_cap_at_the_mean_cut_matches_dual(oracle):
    """WP-1368 (issue 1368): solve_tension_corner modes 3 (cap), 4 (shear and cap) and 5 (failure line and cap) on
    HS and HSsmall, MC and MN, each reached with the trial mean stress below the cut (direct) and above it (over: the
    cone return ends below the cut and is handed to the corner). The hand sens and C_alg equal the dual chain on the
    harness's own transcription of the cap equation, at this file's bars (1e-12); dropping one sens term of a mode-4
    row misses."""
    out, rows = oracle
    sens = {ln.split()[1]: _kv(ln) for ln in rows["SENS"]}
    full = {ln.split()[1]: _kv(ln) for ln in rows["FULL"]}
    assert "FAILROW" not in out
    for name, m in CUT_ROWS.items():
        assert int(sens[name]["tmode"]) == m, (name, sens[name])
        assert float(sens[name]["err"]) <= TOL_HAND and float(sens[name]["resid"]) <= 1.0e-11, (name, sens[name])
        assert float(full[name]["err"]) <= TOL_HAND and full[name]["recon_bitid"] == "1", (name, full[name])
    muts = [ln for ln in rows["MUT"] if ln.split()[1].startswith("tension_cut_")]
    assert any(" drop_dq_dqtr " in ln and "caught=1" in ln for ln in muts), muts


def test_stress_free_c0_apex_point_carries_the_floor(oracle):
    """WP-285 G07 floor at the stress-free c' = 0 apex point (owner decision 2026-12-10, part 3:
    "Floor it: floor mode 0 only where q_lim = 0, the stress-free c' = 0 point. That keeps the old
    apex floor as 'keep' said."). The trigger: a tension-corner return in mode 0 whose q_lim (the
    solver's own min(q_fail, q_cap), the value its mode test compared q_tr with) is exactly 0.0, i.e.
    the cap has collapsed to the apex at p_cut; q_tr == 0 there and every q_tr > 0 is mode 3, already
    floored. Bars, fixed before the first run (commit dbba1d893): the G14 sand from the
    stress-free state at zero strain (the first tangent of a stress-free stage-1 point), MC and MN:
    c' = 0 is tmode 0, qlim0 1, floor 1; c' = 1 (q_lim > 0) is tmode 0, qlim0 0, floor 0; every row
    recon_bitid 1 (the kernel's C_alg equals the reconstruction transcription plus the predicate's
    floor, bit for bit; the C++ check also fails FAILRECON / FAILSFAPEX). Before part 3 the c' = 0
    rows FAILRECON (the kernel shipped the unfloored 2 G I_dev) and the oracle exits non-zero.
    The boundary of the rule (review round 1, bars fixed before the run): the c' = 0 point at
    sigma = (3/32) I with p_p = p_min (1 + 1e-12) (_hard_) or nextafter(p_min) (_ulp_), the cap not
    collapsed, is tmode 0, qlim0 0, floor 0, 0 < qlim < 1e-6 / 1e-8: a toleranced trigger in the
    kernel (q_lim < 1e-6: both; < 1e-8: _ulp_) fails FAILRECON there."""
    out, rows = oracle
    got = {ln.split()[1]: _kv(ln) for ln in rows.get("SFAPEX", [])}
    want = {f"tension_sf_c{c}_zero_{lode}" for c in (0, 1) for lode in ("mc", "mn")}
    want |= {f"tension_sf_c0_{v}_{lode}" for v in ("hard", "ulp") for lode in ("mc", "mn")}
    assert set(got) == want, sorted(got)
    for name, kv in got.items():
        assert kv["tmode"] == "0" and kv["recon_bitid"] == "1", (name, kv)
        edge = "_hard_" in name or "_ulp_" in name
        c0 = "_c0_" in name and not edge
        assert kv["qlim0"] == ("1" if c0 else "0") and kv["floor"] == ("1" if c0 else "0"), (name, kv)
        if edge:
            assert 0.0 < float(kv["qlim"]) < (1.0e-8 if "_ulp_" in name else 1.0e-6), (name, kv)


def test_mutants_are_caught(oracle):
    rows = oracle[1]["MUT"]
    assert len(rows) >= 20
    for line in rows:
        kv = _kv(line)
        if "drop_dq_dGe" in line and not line.split()[1].startswith("hss"):
            continue   # dG/deps = 0 without HSsmall: the Ge column multiplies zero
        assert kv["caught"] == "1", line


def test_hssmall_dgsec(oracle):
    partial = prop = 0
    for line in oracle[1]["GSEC"]:
        kv = _kv(line)
        assert float(kv["value"]) <= 1e-10, line          # G_sec against the dual form (WP-323)
        assert float(kv["err"]) <= 1e-9, line             # dG_sec/deps against the dual form
        assert float(kv["err_fd"]) <= 1e-5, line          # against the FD (-1: not run on this leg)
        if kv["prop"] == "1":
            # proportional path: the pre-WP-323 rule (the norm of H) gives the same G_sec, H,
            # virgin flag and gamma_hist_max
            prop += 1
            assert float(kv["old_dev"]) <= 1e-12, line
        if line.split()[1].startswith("partial_"):
            # break-the-gate: the derivative without the rotation of the increment's axes
            partial += 1
            assert kv["kept"] in ("1", "2"), line
            assert float(kv["err_fixed_axes"]) > 0.1, line
        if line.split()[1].startswith("partial_synthetic"):
            assert float(kv["old_dG"]) > 1e-3, line       # and the old rule gives another G_sec
    assert partial >= 4 and prop >= 10


def test_hssmall_strain_origin(oracle):
    """WP-285 (G08): Masing splits (reload past gamma_hist_max) of a flipped HSsmall point, whose
    small-strain origin e_dev_ref = dev(eps0) is not zero, in each reset class (none, full, partial
    with one and two directions kept). Bars fixed 2026-12-10 before the first run, the same as the
    C++ gates: dGe_deps vs the Richardson FD <= 1e-5 (the GSEC FD bar); the flipped point against
    its -sig03 twin (G_sec, H_new, gamma_hist_max, virgin) <= 1e-12; the pre-WP-268 transcription,
    which measures the rejoin from the strain origin as the kernel did before WP-285, misses the
    twin by > 1e-3 (break-the-gate). The same states join FDC (test_return_map_tangent_vs_fd)."""
    rows = oracle[1].get("ORIGIN", [])
    assert len(rows) >= 3, rows
    kept = set()
    for line in rows:
        kv = _kv(line)
        assert kv["split"] == "1", line
        assert float(kv["err"]) <= 1e-5, line
        assert float(kv["twin"]) <= 1e-12, line
        assert float(kv["twin_pre"]) > 1e-3, line
        kept.add(int(kv["kept"]))
    assert {0, 3} <= kept and (kept & {1, 2}), kept   # no reset, full reset and a partial reset
    fdc = [ln for ln in oracle[1]["FDC"] if ln.split()[1].startswith("origin_")]
    assert len(fdc) == len(rows), fdc


def test_return_map_tangent_vs_fd(oracle):
    # C_alg vs a Richardson central FD of the whole return map: independent of every hand
    # term (this is the leg that sees the partial-reversal defect; measured <= 3.3e-9)
    rows = oracle[1]["FDC"]
    assert len(rows) >= 14
    for line in rows:
        assert float(_kv(line)["err"]) <= 1e-7, line


def test_implex_identity_gate(oracle):
    rows = oracle[1]["IMPLEX"]
    assert len(rows) >= 10
    for line in rows:
        kv = _kv(line)
        assert kv["bitid"] == "1", line
        tol = TOL_IMPLEX if kv["ref"] == "dual" else TOL_IMPLEX_FD
        assert float(kv["err_shipped"]) <= tol, line
        if kv["small"] == "1" and "continue" not in line:
            # break-the-gate: the pre-WP-268 tangent C_e(G_sec) drops dG_sec/deps
            assert float(kv["err_pre_wp268"]) > GAP_MIN, line


def test_g10_plaxis_measure_rows(oracle):
    """WP-310 (G10): the plaxis_ legs ran (per Lode shape 2 GSEC, 1 IMPLEX, 2 FDC) and are judged by the
    gates of test_hssmall_dgsec, test_implex_identity_gate and test_return_map_tangent_vs_fd (bars unchanged;
    repeated here so a missing row cannot pass)."""
    rows = oracle[1]
    g = [ln for ln in rows["GSEC"] if ln.split()[1].startswith("plaxis_")]
    i = [ln for ln in rows["IMPLEX"] if ln.split()[1].startswith("plaxis_")]
    f = [ln for ln in rows["FDC"] if ln.split()[1].startswith("plaxis_")]
    assert len(g) == 4 and len(i) == 2 and len(f) == 4, (g, i, f)
    for line in g:
        kv = _kv(line)
        assert float(kv["value"]) <= 1e-10 and float(kv["err"]) <= 1e-9 and float(kv["err_fd"]) <= 1e-5, line
    for line in i:
        kv = _kv(line)
        assert kv["bitid"] == "1" and kv["small"] == "1", line
        assert float(kv["err_shipped"]) <= TOL_IMPLEX and float(kv["err_pre_wp268"]) > GAP_MIN, line
    for line in f:
        assert float(_kv(line)["err"]) <= 1e-7, line


def test_g11_contractant_rows(oracle):
    """WP-310 (G11): the contract_ scenarios (`-contractancy psi` at psi -3 in regimes 1 inside / above the ramp, 2,
    4 inside / above the ramp, 5; liDafalias on a till-like set in regimes 1 and 4, on the plateau of the rule and,
    WP-324, on its slope; MC and MN) ran through every leg of probe() and pass its gates (bars unchanged; repeated here
    so a missing row cannot pass), and the gamma_p-virgin isotropic TXC limit under liDafalias (QTR0VTC, the QTR0VT
    bars) holds. Bars: wave-c/G11/declarations_after.md T6."""
    rows = oracle[1]
    sens = [ln for ln in rows["SENS"] if ln.split()[1].startswith("contract_")]
    full = [ln for ln in rows["FULL"] if ln.split()[1].startswith("contract_")]
    assert len(sens) == 20 and len(full) == 20, (sens, full)
    regimes = set()
    for line in sens:
        p, kv = line.split(), _kv(line)
        regimes.add(p[2])
        assert float(kv["resid"]) <= TOL_RESID, line
        if kv["src"] == "hand":
            assert float(kv["err"]) <= TOL_HAND, line
        elif float(kv["deps_v_pc"]) > 1e-9:
            assert float(kv["err"]) <= TOL_FD_OFFBAND, line
    assert regimes == {"shear", "failure", "shear_cap", "failure_cap"}, regimes
    for line in full:
        p, kv = line.split(), _kv(line)
        assert kv["stress_bitid"] == "1" and kv["recon_bitid"] == "1", line
        assert float(kv["err_dualopt"]) <= TOL_DUALOPT and float(kv["sig"]) <= 1e-13, line
        if p[2] not in ("shear_cap", "failure_cap"):
            assert float(kv["err"]) <= TOL_HAND, line
    # WP-324: solve_tension_corner modes 1 and 4 read the hand dv/ds of the rule; on its slope a wrong one shows
    cut = {ln.split()[1]: _kv(ln) for ln in rows["SENS"] if ln.split()[1].startswith("tension_ld_")}
    cut_full = {ln.split()[1]: _kv(ln) for ln in rows["FULL"] if ln.split()[1].startswith("tension_ld_")}
    want = {f"tension_ld_{leg}_{lode}": m for leg, m in (("m1_direct", 1), ("m4_direct", 4), ("m4_over", 4))
            for lode in ("mc", "mn")}
    assert set(cut) == set(cut_full) == set(want), sorted(cut)
    for name, m in want.items():
        assert int(cut[name]["tmode"]) == m and float(cut[name]["err"]) <= TOL_HAND, (name, cut[name])
        assert float(cut_full[name]["err"]) <= TOL_HAND and cut_full[name]["recon_bitid"] == "1", (name, cut_full[name])
    q = rows["QTR0VTC"]
    assert len(q) == 4, q   # MC/MN x c 5/0
    for line in q:
        kv = _kv(line)
        assert kv["regime_at_qtr"] == "shear_cap", line
        assert float(kv["err"]) <= 1e-6 and float(kv["err_fd2"]) <= 1e-6, line


def test_g05_rankine_rows(oracle):
    """WP-310 (G05): `-tension rankine`, every corner mode of solve_rankine_corner. Full-map rows (T0, TS, TSC, apex;
    MC and MN; default and `-contractancy psi` at psi -3): the shipped sens against an IFT on the templated
    rankine_residual with the Lode factors from this file's own templated transcription (1e-12), the residual at the
    shipped root (1e-11), the kernel's C_alg against the dual chain strain -> stress (+ 1e-3 C_e at the detached apex,
    1e-12), the stress (1e-13), and the shared reconstruction with the shipped sens == the kernel's C_alg bit for bit.
    Direct rows (TC, TF, TFC; trials back-computed from Rankine x the hardening cap): resid and sens. Bars:
    wave-c/G05/declarations_after.md (the existing TOL_RESID / TOL_HAND)."""
    rows = [ln for ln in oracle[1]["RANKINE"] if not ln.split()[1].startswith("rankine_hssmall_")]
    assert len(rows) == 22, rows
    seen_full, seen_direct = set(), set()
    for line in rows:
        p, kv = line.split(), _kv(line)
        assert float(kv["resid"]) <= TOL_RESID and float(kv["sens"]) <= TOL_HAND, line
        if kv["src"] == "full":
            seen_full.add(kv["mode"])
            assert kv["recon_bitid"] == "1", line
            assert float(kv["full"]) <= TOL_HAND and float(kv["sig"]) <= 1e-13, line
            assert kv["floor"] == ("1" if kv["mode"] == "apex" else "0"), line
        else:
            seen_direct.add(kv["mode"])
    assert seen_full == {"T0", "TS", "TSC", "apex"} and seen_direct == {"TC", "TF", "TFC"}, (seen_full, seen_direct)
    (summ,) = oracle[1]["RANKINESUM"]
    assert _kv(summ)["rows"] == "22", summ


def _hssmall_rows(oracle, tag):
    """The RANKINE and RANKINESMALL lines of one HSsmall row set (`tag` = the name prefix) and its summary."""
    def mine(ln):
        name = ln.split()[1]
        return name.startswith(tag) and (tag.endswith("g1e3_") or not name.startswith("rankine_hssmall_g1e3_"))
    rows = [ln for ln in oracle[1]["RANKINE"] if mine(ln)]
    small = [ln for ln in oracle[1]["RANKINESMALL"] if mine(ln)]
    (summ,) = [ln for ln in oracle[1]["RANKINESMALLSUM"] if _kv(ln)["set"] == tag]
    return rows, small, summ


@pytest.mark.parametrize("tag", ["rankine_hssmall_", "rankine_hssmall_g1e3_"])
def test_g05_rankine_hssmall_rows(oracle, tag):
    """WP-310 review round 1: `-tension rankine` on HSsmall, where Ge = G_sec(eps_new) and dGe/deps != 0 inside the
    small-strain range, so the Ge column of the corner sens (TS, TSC) reaches C_alg (on plain HS it is multiplied by
    0). One full-map row per mode (T0, TS, TSC, apex; MC and MN), found along fixed rays by the kernel's mode only;
    gamma07 1.5e-4 (declared first) and 1e-3 (declared after that run, owner question R1-A1, approved 2026-12-20). Bars (declared before
    each run): the 22 rows' gates (resid, sens, full chain 1e-12, stress 1e-13, the reconstruction bit for bit). The
    coverage gates are test_g05_rankine_hssmall_coverage."""
    rows, small, summ = _hssmall_rows(oracle, tag)
    assert len(rows) == 8 and len(small) == 8, (rows, small)
    seen = set()
    for line in rows:
        kv = _kv(line)
        seen.add((kv["mode"], line.split()[1].rsplit("_", 1)[1]))
        assert kv["src"] == "full" and kv["recon_bitid"] == "1", line
        assert float(kv["resid"]) <= TOL_RESID and float(kv["sens"]) <= TOL_HAND, line
        assert float(kv["full"]) <= TOL_HAND and float(kv["sig"]) <= 1e-13, line
    assert seen == {(m, lo) for m in ("T0", "TS", "TSC", "apex") for lo in ("mc", "mn")}, seen
    assert _kv(summ)["rows"] == "8" and _kv(summ)["bad"] == "0", summ


_COVERAGE_MISS = ("declared miss, reported (WP-310 review round 1): at gamma07 1.5e-4 the T0 and TS rays start "
                  "from a committed state whose HSsmall history is beyond the cut-off strain (2.85e-4), where the "
                  "increment's secant is Gur and dGe/deps = 0 at the chosen points, so those rows do not exercise the "
                  "Ge column; the gamma07 1e-3 rows do. Owner question R1-A1 (PR #1280)")


@pytest.mark.parametrize("tag", [
    pytest.param("rankine_hssmall_", marks=pytest.mark.xfail(strict=True, reason=_COVERAGE_MISS)),
    "rankine_hssmall_g1e3_"])
def test_g05_rankine_hssmall_coverage(oracle, tag):
    """WP-310 review round 1, declared before each run: dGe/deps != 0 on every HSsmall row, and on TS / TSC the
    Ge-column term of C_alg >= 1e-8 of max |C_alg| (so a dropped or wrong Ge column would miss the 1e-12 full-chain
    bar by four orders)."""
    _, small, summ = _hssmall_rows(oracle, tag)
    assert len(small) == 8, small
    for line in small:
        kv = _kv(line)
        assert float(kv["dge"]) > 0.0, line
        if kv["mode"] in ("TS", "TSC"):
            assert float(kv["ge_term"]) >= 1e-8, line
    assert _kv(summ)["cov_bad"] == "0", summ


def test_g13_phi0_rows(oracle):
    """WP-310 (G13): phi = 0 (solve_phi0_q), deck SU, mc and mn. Full-map rows (shear root at TXC and off it, failure,
    tension with q elastic / on a shear root / on failure): the shipped sens against an IFT on this file's own
    transcription of the phi = 0 hyperbola (s = 1, qa = 2c / Rf, c_gam = 3 k1) with the Lode factors of lode_T
    (1e-12), the kernel's C_alg against the dual chain strain -> stress (+ 1e-3 C_e at the detached tension mode 2,
    1e-12), the stress (1e-13), and the shared reconstruction with the shipped sens == the kernel's C_alg bit for bit.
    MUT rows (mc, failure and shear root off the meridians): the x column dropped must miss by > 1e-6. Bars:
    wave-c/G13/declarations_after.md (the existing TOL_HAND), with the owner amendments of 2026-12-12: A3, the rows
    exactly on a meridian (shear TXC, shear TXE) are full-only (the dual's clamp hs_min(1, x) cuts the x lane there;
    sens printed, not gated) and the sens rows sit off it (a 2e-6 gamma_xy); A2(a), phi0_shear_txc_mc,
    phi0_shear_txe_{mc,mn} and phi0_tension_q1_mc are the exact gate of the kernel_check FD rows at those states.
    18 rows: 9 per lode (the declaration's "16" was a count slip, erratum in the same file; the named list is 18)."""
    rows = oracle[1]["PHI0"]
    assert len(rows) == 18, rows
    full_only = {f"phi0_shear_{w}_{lode}" for w in ("txc", "txe") for lode in ("mc", "mn")}
    names = {line.split()[1] for line in rows}
    assert full_only | {f"phi0_shear_{w}_off_{lode}" for w in ("txc", "txe") for lode in ("mc", "mn")} <= names, names
    assert {"phi0_tension_q1_mc"} <= names, names
    seen = set()
    for line in rows:
        kv = _kv(line)
        gated = line.split()[1] not in full_only
        assert kv["sens_gated"] == ("1" if gated else "0"), line
        if gated:
            assert float(kv["sens"]) <= TOL_HAND, line
        assert float(kv["full"]) <= TOL_HAND and float(kv["sig"]) <= 1e-13, line
        assert kv["recon_bitid"] == "1", line
        assert kv["floor"] == ("1" if line.split()[1].startswith("phi0_tension_q2") else "0"), line
        seen.add((kv["regime"], kv["mode"]))
    assert seen == {("1", "1"), ("2", "2"), ("6", "0"), ("6", "1"), ("6", "2")}, seen
    mut = oracle[1]["PHI0MUT"]
    assert len(mut) == 2 and all(float(_kv(m)["miss"]) > 1e-6 for m in mut), mut
    (summ,) = oracle[1]["PHI0SUM"]
    assert _kv(summ)["rows"] == "18" and _kv(summ)["mut"] == "2", summ


def test_g13_phi0_iso_tension_one_sided(oracle):
    """WP-310 (G13, owner decision Q1(a) 2026-12-12, "Approve all five"): at an isotropic gamma_p-virgin tension trial
    the phi = 0 tangent is the one-sided limit along TXC, 1/(1 + A) on the deviatoric block, whatever mode
    solve_phi0_q takes (before, q_tr == 0 gave scale 1 and q_tr ~ 1e-15 gave 1/(1 + A) = 0.5517 on deck SU). The rows
    construct q_tr == 0.0 exactly (mode 0) and gate, as QTR0VT does for the cap: the kernel's tangent against the dual
    chain at a 1e-10 TXC strain (1e-6), against a one-sided FD2 of the kernel stress (1e-6), the pre-Q1 tangent
    (scale 1) missing by > 1e-2, and the step-4 transcription with the mirrored arm bit for bit. Bars:
    wave-c/G13/declarations_after.md, "Owner decisions 2 2026-12-12". Owner 2026-12-18 (G13R1-2, "Yes, print it
    only"): the dual-chain err is gated on mn only; on mc it is printed (err_gated=0), because the exact-TXC dual
    point's round-off Lode x, amplified by the mc smoothing, dominates it (7.3e-7 at 1e-10, 1.0e-6 at 0.7e-10), and
    the FD2 gate (4.0e-9) carries the mc tangent. Criteria: wave-c/part6/g13r12/declarations.md."""
    rows = oracle[1].get("PHI0ISO", [])
    assert sorted(line.split()[1] for line in rows) == ["phi0_iso_tension_mc", "phi0_iso_tension_mn"], rows
    for line in rows:
        kv = _kv(line)
        assert kv["regime"] == "6" and kv["mode"] == "0" and float(kv["q_tr"]) == 0.0, line
        assert kv["mode_txc"] == "1", line
        assert kv["err_gated"] == ("0" if line.split()[1].endswith("_mc") else "1"), line
        if kv["err_gated"] == "1":
            assert float(kv["err"]) <= 1e-6, line
        assert float(kv["err_fd2"]) <= 1e-6, line
        assert float(kv["err_old"]) > 1e-2, line
        assert kv["recon_bitid"] == "1", line


def _pre_header(td):
    git = shutil.which("git")
    if git is None:
        pytest.skip("git not available")
    r = subprocess.run([git, "-C", _REPO, "show", f"{PRE_SHA}:{_KERNEL_REL}"],
                       stdin=subprocess.DEVNULL, capture_output=True)
    if r.returncode != 0:
        pytest.skip(f"pre-WP-268 commit {PRE_SHA[:9]} not in this clone")
    d = os.path.join(td, "pre")
    os.makedirs(d)
    with open(os.path.join(d, "LadrunoHSKernel.h"), "wb") as f:
        f.write(r.stdout)
    return d


_S_GROUPS = {"sig": range(0, 6), "gamma_p": (6,), "p_p": (7,), "e": (8,), "gamma_hist_max": (9,), "H": range(10, 19)}


def _compare_dumps(old, new):
    """The bitid dump: "S" records (HSsmall, proportional; WP-323) to 1e-9 of the largest entry of each group, every
    other line as text. The tangent of the corner regimes 4 and 5 carries a central difference (h = 1e-8): the bar
    of that difference, TOL_FD_OFFBAND. Returns the number of S records."""
    a, b = old.splitlines(), new.splitlines()
    assert len(a) == len(b)
    count = 0
    for x, y in zip(a, b):
        if not x.startswith("S "):
            assert x == y, "double path of LadrunoHSKernel.h changed bits"
            continue
        count += 1
        p, q = x.split(), y.split()
        assert p[:2] == q[:2] and len(p) == len(q) and p[21] == q[21], (x, y)   # regime and virgin flag
        u, v = [float(s) for s in p[2:]], [float(s) for s in q[2:]]
        groups = dict(_S_GROUPS)
        if len(u) > 20:
            groups["C"] = range(20, len(u))
        for name, idx in groups.items():
            scale = max(max(abs(u[i]), abs(v[i])) for i in idx)
            tol = TOL_FD_OFFBAND if name == "C" and p[1] in ("4", "5") else 1e-9
            assert max(abs(u[i] - v[i]) for i in idx) <= tol * scale, (name, x, y)
    return count


@pytest.mark.parametrize("src", ["ladruno_hs_bitid_dump.cpp", "ladruno_hs_kernel_check.cpp"])
def test_double_path_bit_identical_to_pre_wp268(src):
    with tempfile.TemporaryDirectory() as td:
        pre = _pre_header(td)
        path = os.path.join(_HERE, src)
        # WP-282 (G22): the old build compiles out the harness's post-WP-268 admissibility
        # checks (finalize refuses c < 0), which the old header fails by design and which
        # print nothing to stdout; the comparison below is unchanged.
        old = _build_run(path, [pre, _SRC_ND], td, "old",
                         defines=("LADRUNO_HS_CHECK_PRE_WP268_KERNEL",))
        new = _build_run(path, [_SRC_ND], td, "new")
    assert old.returncode == 0 and new.returncode == 0
    assert len(new.stdout) > 0
    if src != "ladruno_hs_bitid_dump.cpp":
        assert new.stdout == old.stdout, "double path of LadrunoHSKernel.h changed bits"
    else:
        assert _compare_dumps(old.stdout, new.stdout) == 3801
        # accounting, not a gap gate: what the lane does not compare. Whole records: the 1208
        # floored-apex tension trials (WP-285 G07: "P g07" and "K g07" markers, a committed path
        # stopping at its first), whose return G07 changed on purpose, and the steps after the first
        # of 84 HSsmall paths ("K wp323"), whose history measure WP-323 changed, and the 29 old mode-3
        # records at the mean cut ("P w1368", 7 of them HSsmall: 3808 - 7 "S" records), where WP-1368 lets
        # the cap harden. Tangents of the records still compared: 160 gamma_p-virgin isotropic cap states
        # with q_tr = 0 (WP-285 G15) + 151 fully detached tension returns above the floored apex (WP-285
        # G07 floor: tension corner mode 2, the solver's own mode selection; 180 with the old mode 3) = 311.
        # Computed from the predicates on the pre-WP-268 header and on the header before WP-323 and
        # WP-1368, which print the same line, before the new header was run. A predicate that skipped more
        # would hide a moved record or tangent; one that skipped fewer fails the comparison.
        assert ("tangents_skipped=311 g07_skipped=1208 floor_detached=151 wp323_numeric=3801 wp323_stopped=84 "
                "w1368_skipped=29") in new.stdout, \
            new.stdout.splitlines()[-1]
