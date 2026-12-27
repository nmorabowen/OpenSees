"""WP-318 gates: the mode-A tangent, the collapse criterion and the mass cut-off.

Normative text: Ladruno_implementation/318_mpm_modea_tangent.md; the row names (T1 to T16) are those of its
section 4. Decks: ladruno_mpm_modea_tangent_harness.py. Oracle: mpm_modea_tangent_reference.py.

* `test_the_build_has_wp318` FAILS on a build or a source tree without the feature. The other tests that need
  it skip with that reason, so they cannot be skipped unseen.
* Several rows first check today's behaviour (`mpm tangent reduced`, the old cut-off set) against the same numpy
  code, so the decks and the oracle are proven on a build without the feature too.
* Long rows need LADRUNO_MPM_GATES=1 (T5, T8, the 16- and 32-cell finite element runs).
* T4 needs LADRUNO_MPM_BASE_BIN: the folder of an opensees module built from the commit before the C++ change.
"""
from __future__ import annotations

import copy
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS))
import ladruno_mpm_modea_tangent_harness as M  # noqa: E402
import mpm_modea_tangent_reference as T  # noqa: E402
import mpm_slope_collapse as C  # noqa: E402
from _cxx import cxx_runtime_flags  # noqa: E402

pytestmark = pytest.mark.zone_a

ROOT = TESTS.parent
KERNEL_DIR = ROOT / "SRC" / "element" / "solidTransformation"
MF_HEADER = ROOT / "SRC" / "domain" / "pattern" / "ladrunoMPM" / "LadrunoMPMMatrixFree.h"
GATES = pytest.mark.skipif(os.environ.get("LADRUNO_MPM_GATES") != "1", reason="long row: set LADRUNO_MPM_GATES=1")
NEEDS = "needs `mpm tangent` (WP-318), which this opensees build does not have"
BASES = ("gimp", "bspline2")
H = M.H


@pytest.fixture(scope="module")
def ops():
    try:
        from _testbed import ops as o
    except Exception as exc:  # pragma: no cover - environment
        pytest.skip(f"opensees module not importable: {exc}")
    if not hasattr(o, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
    return o


_HAS = []


def has(ops):
    if not _HAS:
        _HAS.append(M.has_tangent(ops))
    return _HAS[0]


def need(ops):
    if not has(ops):
        pytest.skip(NEEDS)


def said(call):
    """(refused, text): run `call`; the text is what the binary printed."""
    import ladruno_mpm_harness as H1
    refused = False
    with H1._StderrCapture() as cap:
        try:
            refused = (call() or 0) != 0
        except Exception:
            refused = True
    return refused, cap.text


def test_the_build_has_wp318(ops):
    assert has(ops), NEEDS
    assert "hypoSpatialModulus" in (KERNEL_DIR / "LadrunoHypoKernel.h").read_text(encoding="utf-8")
    assert "tangentFull" in MF_HEADER.read_text(encoding="utf-8")
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 1.0, "-cells", 2, 2)
    assert int(ops.mpm("info", "tangent")) == 1, "the default is `full`"
    ops.mpm("tangent", "reduced")
    assert int(ops.mpm("info", "tangent")) == 0
    ops.mpm("tangent", "full")
    assert int(ops.mpm("info", "tangent")) == 1
    refused, text = said(lambda: ops.mpm("tangent", "auto"))
    assert refused and "tangent full|reduced" in text, text
    assert int(ops.mpm("info", "tangent")) == 1
    ops.wipe()


# --------------------------------------------------------------------------- #
#  Section 1: the collapse criterion                                           #
# --------------------------------------------------------------------------- #
NS_FE = {8: 5.5657, 16: 5.5256, 32: 5.5041}          # the reference of the bands


def test_criterion_choice():
    """The stored finite element curves give ALPHA = 3 and the reference values of section 1."""
    curves = C.read_curves()
    assert C.choose_alpha(curves)[0] == C.ALPHA == 3
    for r, ns in NS_FE.items():
        assert abs(C.NS_PER_LAMBDA * C.collapse_load(*curves[f"fe_r{r}"]) - ns) < 6e-5
    lam, W = curves["fe_r8"]
    assert C.collapse_load(lam[:22], W[:22]) is None          # stopped at 1.1: not reached
    assert C.collapse_load([0.1, 0.2, 0.3], [1.0, 2.0, 9.0]) == pytest.approx(0.3)      # kappa hits 1/3 there


@pytest.mark.parametrize("r", [8, pytest.param(16, marks=GATES), pytest.param(32, marks=GATES)])
def test_criterion_finite_element_run(ops, r):
    lam, W, _ = C.fe_curve(ops, r, wall=1200.0)      # its default of 100 s cuts the 32-cell curve on a busy machine
    ops.wipe()
    assert C.NS_PER_LAMBDA * C.collapse_load(lam, W) == pytest.approx(NS_FE[r], rel=1e-4)


# --------------------------------------------------------------------------- #
#  Section 2: the numpy form, and the kernel                                   #
# --------------------------------------------------------------------------- #
def test_oracle_closed_form():
    """Section 2.3: the closed form is the complex-step derivative; every partial form is not."""
    t = T.table(seeds=range(1))
    for fb in (False, True):
        for inc in T.INCREMENTS:
            assert t["exact", fb, inc][1] <= 1e-13
            assert t["plain spin", fb, inc][1] >= 1e-4
            assert t["first brief", fb, inc][0] >= 5e-3
            assert t["reduced", fb, inc][0] >= 5e-3
        assert t["no midpoint terms", fb, 0.0][1] <= 1e-13
        assert t["no midpoint terms", fb, 1e-2][1] >= 1e-3
    assert min(t["WP-232j F-bar", True, inc][0] for inc in T.INCREMENTS) >= 1e-3


def test_oracle_product_and_cases():
    """The matrix-free form equals the matrix, and the kernel cases file is the one the oracle writes."""
    for d in (2, 3):
        for fb in (False, True):
            P, w = T.random_particle(7, d, True, fb, True)
            u, v = 1e-2 * w, np.random.default_rng(1).normal(size=w.shape)
            assert T.relerr(T.product_full(P, u, v).reshape(-1), T.tangent_full(P, u) @ v.reshape(-1)) <= 1e-13
    stored, fresh = T.read_cases(), T.kernel_cases()
    assert len(stored) == len(fresh) == 16
    for (d, *a), (e, *b) in zip(stored, fresh):
        assert d == e
        for x, y in zip(a, b):
            assert T.relerr(x.reshape(-1), y.reshape(-1)) <= 1e-13


def test_t11_kernel(ops, tmp_path):
    if "hypoSpatialModulus" not in (KERNEL_DIR / "LadrunoHypoKernel.h").read_text(encoding="utf-8"):
        pytest.skip("needs ladruno_hypo::hypoSpatialModulus (WP-318), which this source tree does not have")
    gpp = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if gpp is None:
        pytest.skip("no C++ compiler available")
    exe = tmp_path / "kernel_check.exe"
    cc = subprocess.run([gpp, "-O2", "-std=c++17", "-Wall", "-Wextra", "-I", str(KERNEL_DIR),
                         str(TESTS / "mpm_modea_tangent_kernel_check.cpp"), "-o", str(exe), *cxx_runtime_flags()],
                        stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert cc.returncode == 0, "compile failed:\n" + cc.stderr
    r = subprocess.run([str(exe), str(T.CASES)], stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=60)
    assert r.returncode == 0 and "cases 16 failed 0" in r.stdout, r.stdout + r.stderr


# --------------------------------------------------------------------------- #
#  T1, T2: the particle matrix of the binary                                   #
# --------------------------------------------------------------------------- #
STEPS = (1e-6 * H, 1e-2 * H)                         # the tiny and the finite trial step


def sample(m):
    """Every particle in 2D, every sixteenth in 3D."""
    return range(0, m["N"], 1 if m["d"] == 2 else 16)


def worst(ops, m, form):
    """The largest error of the binary's particle matrix against `form`, and of its force, over both steps."""
    k = f = 0.0
    for su in STEPS:
        for p in sample(m):
            P, u, K, R = M.particle(ops, m, p, su)
            k = max(k, T.relerr(K, form(P, u)))
            f = max(f, float(np.abs(T.residual(P, u).reshape(-1) - R).max() / np.abs(R).max()))
    return k, f


@pytest.mark.parametrize("level", [1e-3, 1e-2])
@pytest.mark.parametrize("mat", ["el", "j2e", "j2"])
@pytest.mark.parametrize("fbar", [0, 1], ids=["off", "fbar"])
@pytest.mark.parametrize("basis", BASES)
@pytest.mark.parametrize("d", [2, 3], ids=["2D", "3D"])
def test_t1_t2_particle_matrix(ops, d, basis, fbar, mat, level):
    m = M.block(ops, d, basis, fbar, mat, level)
    assert m["retries"] == 0 and m["level"] >= level and m["defgrad"] >= 2e-3, m
    if has(ops):
        ops.mpm("tangent", "reduced")
    k, f = worst(ops, m, T.tangent_reduced)          # section 2.4, on every build
    assert k <= 1e-12 and f <= 1e-11, (k, f)
    if not has(ops):
        pytest.skip("`reduced` agrees with the numpy form; the rest " + NEEDS)
    ops.mpm("tangent", "full")
    k, _ = worst(ops, m, T.tangent_full)
    assert k <= 1e-12, ("T2", k)
    for su in STEPS[1:] if mat == "j2" else STEPS:   # yielding J2 at a tiny step straddles the corner: T2 has it
        for eps in (1e-6 * H, 1e-7 * H):
            r = M.as_list(ops.mpm("debug", "tangentCheck", su, eps))
            assert r[4] == m["N"] and r[0] <= 1e-6, ("T1", su, eps, r)


@pytest.mark.parametrize("basis", BASES)
def test_t1_t2_two_phase_solid_block(ops, basis):
    m = M.block(ops, 2, basis, 0, "el", 1e-3, twophase=True)
    if has(ops):
        ops.mpm("tangent", "reduced")
    k, f = worst(ops, m, T.tangent_reduced)
    assert k <= 1e-12 and f <= 1e-11, (k, f)
    if not has(ops):
        pytest.skip("`reduced` agrees with the numpy form; the rest " + NEEDS)
    ops.mpm("tangent", "full")
    k, _ = worst(ops, m, T.tangent_full)
    assert k <= 1e-12, ("T2", k)
    for su in STEPS:
        for eps in (1e-6 * H, 1e-7 * H):
            r = M.as_list(ops.mpm("debug", "tangentCheck", su, eps))
            assert r[4] == m["N"] and r[0] <= 1e-6, ("T1", su, eps, r)


# --------------------------------------------------------------------------- #
#  T3: the answer does not depend on the setting                               #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("name", ["cantilever_qs_r1", "column_selfweight_qs", "reseed_bar_normal"])
def test_t3_same_answer_existing_decks(ops, name):
    need(ops)
    import ladruno_mpm_implicit_harness as I
    c = I.case_by_name(name)
    a, b = I.run_python(copy.deepcopy(c), ops), I.run_python(copy.deepcopy(c), M.Reduced(ops))
    x0, xa, xb = (np.array(v) for v in (a["init_x"], a["end_x"], b["end_x"]))
    assert a["stopped"] is None and b["stopped"] is None
    assert np.abs(xa - xb).max() <= 1e-8 * np.abs(xa - x0).max()


BLOCKS = [dict(d=2, basis="gimp", fbar=1, mat="j2"), dict(d=2, basis="bspline2", fbar=1, mat="j2"),
          dict(d=3, basis="gimp", fbar=1, mat="j2"), dict(d=2, basis="gimp", fbar=0, mat="el", betaK=0.02),
          dict(d=2, basis="bspline2", fbar=0, mat="el", twophase=True),
          dict(d=2, basis="bspline2", fbar=1, mat="j2", matrix_free=True)]


@pytest.mark.parametrize("kw", BLOCKS, ids=lambda k: "-".join(str(v) for v in k.values()))
def test_t3_same_answer_blocks(ops, kw):
    """F-bar, yielding J2, damping, a two-phase body, and the matrix-free solver (T12)."""
    need(ops)
    a, b = (M.block(ops, level=1e-3 if kw.get("twophase") else 1e-2, tangent=t, **kw) for t in ("full", "reduced"))
    assert a["retries"] == b["retries"] == 0
    assert np.abs(a["x"] - b["x"]).max() <= 1e-8 * np.abs(b["x"] - b["x0"]).max()


# --------------------------------------------------------------------------- #
#  T4: `reduced` has the bits of the build before                              #
# --------------------------------------------------------------------------- #
def test_t4_bits_of_the_base_build(ops, tmp_path):
    need(ops)
    base = os.environ.get("LADRUNO_MPM_BASE_BIN")
    if not base:
        pytest.skip("set LADRUNO_MPM_BASE_BIN to the folder of the opensees module built before the C++ change")
    out = []
    for k, folder in enumerate((base, None)):
        env = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
        if folder:
            env["PYTHONPATH"] = folder + os.pathsep + env.get("PYTHONPATH", "")
        f = tmp_path / f"bits{k}.json"
        r = subprocess.run([sys.executable, str(TESTS / "ladruno_mpm_modea_tangent_harness.py"), str(f)], env=env,
                           cwd=str(tmp_path), stdin=subprocess.DEVNULL, capture_output=True, text=True,
                           encoding="utf-8", errors="replace", timeout=600)
        assert r.returncode == 0, r.stderr[-2000:]
        out.append(json.loads(f.read_text(encoding="utf-8")))
    assert not out[0].pop("has_tangent"), "LADRUNO_MPM_BASE_BIN already has `mpm tangent`: not the base build"
    assert out[1].pop("has_tangent")
    assert len(out[0]) >= 40
    assert out[1] == out[0], [k for k in out[0] if out[0][k] != out[1][k]]


# --------------------------------------------------------------------------- #
#  T5, T6, T8: collapse                                                        #
# --------------------------------------------------------------------------- #
def _slope(ops, r, wall):
    s = M.slope(ops, r, "full", wall=wall, stop_ratio=C.FLAT * C.ALPHA)
    ops.wipe()
    lc = C.collapse_load(s["lam"], s["W"])
    print(f"\n{r} cells: lambda_c({C.ALPHA}) {lc}, lambda_c({C.FLAT * C.ALPHA:g}) "
          f"{C.collapse_load(s['lam'], s['W'], C.FLAT * C.ALPHA)}, last lambda {s['lam'][-1]}, "
          f"failed attempts {s['failed']}, {s['wall']:.0f} s")
    return lc, s


@GATES
def test_t5_t8_slope_8_cells(ops):
    need(ops)
    lc, s = _slope(ops, 8, 1200.0)
    assert lc is not None, "not reached"
    k = next(i for i, v in enumerate(s["lam"]) if v >= lc)
    assert s["failed_at"][k] <= 5, s["failed_at"][k]
    assert abs(C.NS_PER_LAMBDA * lc / NS_FE[8] - 1.0) <= 0.03


@GATES
@pytest.mark.parametrize("r", [16, 32])
def test_t8_slope(ops, r):
    need(ops)
    lc, _ = _slope(ops, r, 7200.0)
    if r == 32:                                      # reported; ±10 % is WP-308's band
        assert lc is None or abs(C.NS_PER_LAMBDA * lc / NS_FE[r] - 1.0) <= 0.10
    else:
        assert lc is not None and abs(C.NS_PER_LAMBDA * lc / NS_FE[r] - 1.0) <= 0.03


def test_t6_vertical_cut(ops):
    need(ops)
    r = M.vertical_cut(ops, tangent="full")
    f = M.vertical_cut(ops, fbar=True, tangent="full", wall=15.0)
    ops.wipe()
    print(f"\nvertical cut: gamma H / c_u {r['load']:.3f}, {r['failed']} failed attempts, {r['wall']:.1f} s; "
          f"F-bar (reported) {f['load']:.3f}, {f['failed']} failed")
    assert r["load"] >= 4.47 and r["failed"] <= 5, r


# --------------------------------------------------------------------------- #
#  T7: the mass cut-off                                                        #
# --------------------------------------------------------------------------- #
# case, offset (gimp, bspline2), density of the second block, density that makes all particle masses equal
CUTS = [("far", 0.25, 0.10, 1350.0, 1000.0), ("far", 0.25, 0.10, 4400.0, 1000.0),
        ("touch", 0.25, 0.10, 4400.0, 1000.0), ("touch", 0.25, 0.10, 300.0, 1000.0),
        ("size", 0.157, 0.10, 1000.0, 4000.0)]


@pytest.mark.parametrize("matrix_free", [False, True], ids=["assembled", "matrix-free"])
@pytest.mark.parametrize("basis", BASES)
@pytest.mark.parametrize("case", CUTS, ids=lambda c: f"{c[0]}-{c[3]:g}")
def test_t7_cutoff(ops, case, basis, matrix_free):
    name, og, ob, rho2, twin = case
    off = og if basis == "gimp" else ob
    a = M.cutoff(ops, name, basis, off, rho2, matrix_free)
    sets = {k: M.active_nodes(a["x"], a["lp"], a["m"], a["body"], basis, k) for k in ("weight", "global", "local")}
    assert len(sets["weight"]) > len(sets["global"]), "the deck does not tell the two rules apart"
    if name != "far" and basis == "bspline2":        # the rule of the first brief (mutant MCUTLOCAL)
        assert len(sets["weight"]) > len(sets["local"])
    if not has(ops):
        assert a["nodes"] == len(sets["global"])
        pytest.skip("the active nodes are today's, as numpy gives them; the rest " + NEEDS)
    b = M.cutoff(ops, name, basis, off, twin, matrix_free, bodies=1 if name == "far" else 2)
    n = len(b["sig"])
    assert a["nodes"] == len(sets["weight"])
    assert np.abs(a["sig"][:n] - b["sig"]).max() <= 1e-10 * np.abs(b["sig"]).max()


@pytest.mark.parametrize("rho_top", [600.0, 8000.0])
@pytest.mark.parametrize("basis", BASES)
def test_t16_two_phase_nodes(ops, basis, rho_top):
    r = M.twophase_cutoff(ops, basis, 0.25 if basis == "gimp" else 0.10, rho_top)
    tp = r["body"] == 1
    u, old = (M.active_nodes(r["x"], r["lp"], r["m"], r["body"], basis, k) for k in ("weight", "global"))
    p = M.active_nodes(r["x"][tp], r["lp"][tp], r["m"][tp], r["body"][tp], basis, "weight")
    assert r["p"] <= r["u"]
    if not has(ops):
        assert r["u"] == old
        pytest.skip("the active nodes are today's, as numpy gives them; the rest " + NEEDS)
    assert r["u"] == u and r["p"] == p


# --------------------------------------------------------------------------- #
#  T13, T14: symmetric systems, damping                                        #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("system", ["ProfileSPD", "BandSPD"])
def test_t13_symmetric_system(ops, system):
    need(ops)

    def step(**kw):
        kw = dict(dict(fbar=0, mat="el", level=1e-3), **kw)
        M.block(ops, 2, "gimp", system=system, run=False, **kw)
        return said(lambda: ops.mpm("analyze", 1, 1.0 / 16))

    for t in (None, "full"):
        refused, text = step(tangent=t)
        assert refused and "mpm tangent reduced" in text and "UmfPack" in text, text
    for kw in (dict(tangent="reduced"), dict(small=True)):
        refused, text = step(**kw)
        assert not refused, text
    for t in ("full", "reduced"):                    # F-bar: the older reason, which `reduced` does not lift
        refused, text = step(tangent=t, fbar=1)
        assert refused and "antiLocking fbar" in text and "mpm tangent reduced" not in text, text
    ops.wipe()


@pytest.mark.parametrize("twophase", [False, True], ids=["one-phase", "two-phase"])
@pytest.mark.parametrize("basis", BASES)
def test_t14_damping_matrix(ops, basis, twophase):
    need(ops)
    m = M.block(ops, 2, basis, 0, "el", 1e-3 if twophase else 1e-2, betaK=0.02, twophase=twophase)
    for p in range(0, m["N"], 5):
        J = {}
        for t in ("full", "reduced"):
            ops.mpm("tangent", t)
            J[t] = M.blocks_json(ops, p, 1e-2 * H, 1e-2)
        assert J["full"]["C"] == J["reduced"]["C"]
        assert T.relerr(np.array(J["full"]["K"]), np.array(J["reduced"]["K"])) > 1e-4
    ops.wipe()


# --------------------------------------------------------------------------- #
#  T15: restart                                                                #
# --------------------------------------------------------------------------- #
WARN = "carries no tangent setting"


@pytest.mark.parametrize("tangent", ["full", "reduced"])
def test_t15_restart_keeps_the_setting(ops, tmp_path, tangent):
    need(ops)
    db = str(tmp_path / "db")

    def state():
        return [M.data(ops, f).tobytes() for f in M.FIELDS]

    M.block(ops, 2, "bspline2", 1, "j2", 1e-2, tangent=tangent, run=False)
    ops.mpm("analyze", 12, 1.0 / 16)
    ref = state()
    M.block(ops, 2, "bspline2", 1, "j2", 1e-2, tangent=tangent, run=False)
    ops.mpm("analyze", 8, 1.0 / 16)
    ops.database("File", db)
    ops.save(1)
    ops.mpm("debug", "packVersion", 7)
    ops.save(2)
    for tag, want in ((1, int(tangent == "full")), (2, 0)):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.database("File", db)
        _, text = said(lambda t=tag: ops.restore(t) and 0)
        assert (WARN in text) == (tag == 2), text
        assert int(ops.mpm("info", "tangent")) == want
        M.analysis(ops)
        ops.mpm("analyze", 4, 1.0 / 16)
        if tag == 1 or tangent == "reduced":
            assert state() == ref
    ops.wipe()


def test_t15_old_pack_of_mode_f(ops, tmp_path):
    """Mode F never uses the setting: an old pack restores the default and says nothing about it."""
    need(ops)
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e4, 0.3)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", H, "-cells", 4, 4)
    ops.mpm("body", 1, "box", 0.0, 0.0, 1.0, 1.0, "-ppc", 2, "-mat", 1, "-rho", 1.0)
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("gravity", 0.0, -1.0)
    ops.mpm("analyze", 2, 1.0e-4)
    ops.mpm("debug", "packVersion", 7)
    ops.database("File", str(tmp_path / "f"))
    ops.save(1)
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.database("File", str(tmp_path / "f"))
    _, text = said(lambda: ops.restore(1) and 0)
    assert WARN not in text
    assert int(ops.mpm("info", "tangent")) == 1 and int(ops.mpm("info", "mode")) == 0
    ops.wipe()


def test_interface_lists_the_command(ops):
    """The usage line of a bare `mpm` names the new sub-command."""
    need(ops)
    _, text = said(lambda: ops.mpm())
    assert re.search(r"[|<]tangent[|>]", text), text
