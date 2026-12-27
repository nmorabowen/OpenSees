"""WP-323: the HSsmall strain history measured in the axes of the strain increment, on the kernel itself.

Compiles tests/ladruno_hs_axis_history_check.cpp against SRC/material/nD/LadrunoHSKernel.h with g++ and holds the
bars below, all fixed before the first run. The last test builds the same file against the kernel before WP-323
(from git; skipped in a clone without that commit) and requires the failures the change removes.

  * loops: small shear loops after an oedometric strain ev of 0, 1e-4, 3e-4, 1e-3 and 5e-3 keep Masing's secant
    (0.9629 G0 at +-1e-5 with gamma07 = 1e-4; every leg of a growing series up to 1.25e-4 within 0.005 G0). Before:
    0.9629 / 0.836 / 0.617 / 0.333 / 0.333, worst leg 0.62 G0 too soft.
  * listing: the first shear leg after ev follows the published rule (Benz 2007, App. A): it starts softer than G0.
    The numbers are the secants of that algorithm at a shear strain of 1e-5, 1e-4 and 1e-3.
  * energy: 16000 closed strain cycles in random directions, none gives energy back. Before: 206, up to 1.01 G0
    gamma07^2 per round.
  * jumps: G_sec has no jump above 0.02 G0 over the direction of the increment (500 random 3D and 500 plane strain
    states). Before: 497 and 500 states with a jump, up to 0.67 G0. The 3D increments keep the volume. Mostly
    volumetric increments are not covered: there a step stays where a principal value passes zero (its bound is in
    the quirk WP-323-hssmall-history-norm-forgets-the-direction).
  * equal: G_sec does not depend on the mesh axes. The exception is an increment with two equal principal values,
    which has no unique axes: after a lateral strain of 3e-4 a uniform vertical increment in 3D gives 0.735 to 0.998
    G0, chosen by a perturbation of 1e-10. In plane strain the equal pair is out of the plane and nothing changes.
  * tangent, partial, small: dG_sec/deps and C_alg against central differences, in random states, in the step of the
    first partial reversal, and for increments of 1e-10 to 1e-7. States on a switch are set aside (two step sizes of
    the difference disagree); for the small increments also those where the round-off of the stress is too large.
  * noise: a volumetric step whose deviatoric part is round-off gets one G_sec, not one per random direction.
  * first: the first step from a zero history has the closed-form secant.
  * mirror: tests/ladruno_hs_reference.py gives the same G_sec, H, flags and dG_sec/deps on 2000 random
    states with increments of 1e-6 to 5e-4.
"""
import os
import re
import shutil
import subprocess

import numpy as np
import pytest

import ladruno_hs_reference as ref
from _cxx import cxx_runtime_flags  # WP-199: static GCC runtime on Windows

pytestmark = [pytest.mark.zone_a, pytest.mark.t1]

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.normpath(os.path.join(_HERE, ".."))
_SRC_ND = os.path.join(_REPO, "SRC", "material", "nD")
_SRC = os.path.join(_HERE, "ladruno_hs_axis_history_check.cpp")
PRE_SHA = "def96f84e"   # origin/ladruno when WP-323 branched


def _build(td, includes, name):
    gxx = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if gxx is None:
        pytest.skip("no C++ compiler available")
    exe = os.path.join(td, name + ".exe")
    cmd = [gxx, "-O2", "-std=c++17", "-ffp-contract=off"]
    for inc in includes:
        cmd += ["-I", inc]
    cc = subprocess.run(cmd + [_SRC, "-o", exe, *cxx_runtime_flags()], stdin=subprocess.DEVNULL,
                        capture_output=True, text=True)
    assert cc.returncode == 0, f"g++ failed:\n{cc.stderr}"
    return exe


@pytest.fixture(scope="module")
def exe(tmp_path_factory):
    return _build(str(tmp_path_factory.mktemp("wp323")), [_SRC_ND], "new")


def _run(program, check):
    r = subprocess.run([program, check], stdin=subprocess.DEVNULL, capture_output=True, text=True)
    assert r.returncode == 0 and f"DONE {check}" in r.stdout, (r.returncode, r.stdout[-2000:], r.stderr[-2000:])
    rows = [ln for ln in r.stdout.splitlines() if not ln.startswith("DONE")]
    return rows


def _kv(line):
    return dict(re.findall(r"([\w-]+)=(\S+)", line))


def _table(program, check):
    rows = _run(program, check)
    print("\n".join(rows))
    return [_kv(ln) for ln in rows]


def test_loops_after_a_static_strain(exe):
    rows = _table(exe, "loops")
    assert len(rows) == 5
    for r in rows:
        assert abs(float(r["G_loop"]) - 0.9629) <= 0.002, r
        assert abs(float(r["worst_growing"])) <= 0.005, r


# G / G0 of the first shear leg at 1e-5, 1e-4, 1e-3 after an oedometric strain (Benz 2007, App. A)
_LISTING = {1e-4: (0.902, 0.784, 0.415), 3e-4: (0.765, 0.679, 0.393), 1e-3: (0.469, 0.430, 0.345)}


def test_first_leg_follows_the_published_rule(exe):
    rows = _table(exe, "listing")
    assert len(rows) == len(_LISTING)
    for r in rows:
        got = [float(r[k]) for k in ("G_1e-5", "G_1e-4", "G_1e-3")]
        want = _LISTING[float(r["ev"])]
        assert max(abs(a - b) for a, b in zip(got, want)) <= 0.002, (r, want)


def test_no_closed_cycle_gives_energy_back(exe):
    rows = _table(exe, "energy")
    assert len(rows) == 4 and sum(int(r["cycles"]) for r in rows) == 16000
    for r in rows:
        assert int(r["negative"]) == 0 and float(r["lowest"]) > -1e-9, r


def test_no_jump_over_the_direction_of_the_increment(exe):
    rows = _table(exe, "jumps")
    assert {r["set"] for r in rows} == {"3d", "plane"}
    for r in rows:
        assert int(r["with_jump"]) == 0, r


def test_frame_and_equal_principal_values(exe):
    """The last assertion pins a known property of the published rule, not a wish: if it fails, the guide ("HSsmall
    after a surcharge") and the WP-323 quirk must change with the kernel."""
    rows = {r["case"]: r for r in _table(exe, "equal")}
    assert int(rows["frame"]["states"]) == 2000 and float(rows["frame"]["worst"]) <= 1e-9, rows["frame"]
    assert float(rows["plane"]["spread"]) <= 1e-6, rows["plane"]
    assert float(rows["3d"]["spread"]) >= 0.2, rows["3d"]


def test_tangent(exe):
    rows = _table(exe, "tangent")
    assert {r["what"] for r in rows} == {"dG", "C"}
    for r in rows:
        assert int(r["states"]) >= 3900 and int(r["aside"]) <= 0.03 * int(r["states"]), r
        assert float(r["p99"]) <= 1e-6 and float(r["worst"]) <= 1e-4, r


def test_tangent_of_the_first_partial_reversal(exe):
    (r,) = _table(exe, "partial")
    assert int(r["states"]) == 4000 and int(r["aside"]) <= 120, r
    assert float(r["p99"]) <= 1e-6 and float(r["worst"]) <= 1e-4, r


def test_tangent_of_very_small_increments(exe):
    (r,) = _table(exe, "small")
    assert int(r["aside"]) < 0.5 * int(r["states"]), r
    assert float(r["p99"]) <= 1e-4, r


def test_volumetric_step_with_round_off(exe):
    rows = _table(exe, "noise")
    assert len(rows) == 6
    for r in rows:
        assert float(r["spread"]) <= 0.01, r


def test_first_step_closed_form(exe):
    rows = _table(exe, "first")
    assert len(rows) == 9
    for r in rows:
        assert float(r["err"]) <= 1e-12, r


def test_python_mirror(exe):
    p = ref.HSParams(30000.0, 30000.0, 90000.0, 0.5, 5.0, 35.0, 5.0, use_small_strain=True, G0_ref=112500.0,
                     gamma_07=1e-4)
    rows = [ln for ln in _run(exe, "dump") if ln.startswith("STATE")]
    assert len(rows) == 2000
    for line in rows:
        x = np.array([float(s) for s in line.split()[1:]])
        cuts = np.cumsum([6, 9, 9, 9, 1, 1, 6, 1, 9, 1, 1])
        eps_n, e_dev, H, e_ref, virgin, ghm, eps, G, H1, virgin1, ghm1, dG = np.split(x, cuts)
        st = ref.HSState(eps=eps_n, e_dev=e_dev.reshape(3, 3), H_hist=H.reshape(3, 3), gamma_hist_max=float(ghm[0]),
                         is_virgin=bool(virgin[0]), e_dev_ref=e_ref.reshape(3, 3))
        g, _, h, gm, v, _, dg = ref._hssmall_predictor(p, st, eps, 1.0)
        assert abs(g - G[0]) <= 1e-10 * G[0], line
        assert bool(virgin1[0]) == bool(v), line
        assert abs(gm - ghm1[0]) <= 1e-10 * ghm1[0], line
        assert np.abs(h.ravel() - H1).max() <= 1e-10 * np.abs(H1).max(), line
        floor = 1e-3 * G[0] / np.abs(eps - eps_n).max()     # slopes below G / |de| / 1000 do not matter in de (x) dG
        assert np.abs(dg - dG).max() <= 1e-8 * max(np.abs(dG).max(), floor), line


def test_the_kernel_before_wp323_fails(tmp_path):
    """Break-the-gate: the norm of the history gives soft loops, energy from closed cycles and jumps of G_sec."""
    git = shutil.which("git")
    r = git and subprocess.run([git, "-C", _REPO, "show", f"{PRE_SHA}:SRC/material/nD/LadrunoHSKernel.h"],
                               stdin=subprocess.DEVNULL, capture_output=True)
    if not r or r.returncode != 0:
        pytest.skip(f"commit {PRE_SHA} not in this clone")
    pre = tmp_path / "pre"
    pre.mkdir()
    (pre / "LadrunoHSKernel.h").write_bytes(r.stdout)
    old = _build(str(tmp_path), [str(pre), _SRC_ND], "old")
    assert min(float(r["worst_growing"]) for r in _table(old, "loops")) < -0.5
    assert sum(int(r["negative"]) for r in _table(old, "energy")) > 100
    assert min(int(r["with_jump"]) for r in _table(old, "jumps")) > 400
