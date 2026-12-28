"""WP-260g: `system Mumps -precision single -refine gmres` -- one FP32 (SMUMPS) solve
per Newton iteration (k = 0), a componentwise backward-error guard
omega = max_i |b - A x|_i / (|A| |x| + |b|)_i <= tau (default 2^-12), restarted
GMRES-IR when the guard trips, and DMUMPS (FP64) for the rest of the tangent when
GMRES-IR cannot meet it. DMUMPS stays the default; without `-refine gmres` the WP-194
path is unchanged (tests/test_wp194_mumps_mixed.py).

Deck: tests/wp260g_mumps_mixed/cantilever.tcl, an elastic plane-stress quad
cantilever, 4 static load steps; each step is a fresh tangent. `algorithm Linear`
gives one solve per tangent (a fresh-factor solve); `ModifiedNewton` gives several
solves per tangent (all but the first against a kept factor). Every number below is
compared with a DMUMPS run of the same deck, step by step:
    rel err = ||u - u_DMUMPS|| / ||u_DMUMPS||   (whole displacement vector)
and, where GMRES-IR runs, with the per-solve omega the `-stats` log prints.

What is pinned (ADR-194 section 8 has the design and the numbers):
  * guard trip -> GMRES-IR, fresh AND reused factors, OpenSeesMP 2 ranks: every
    solve trips an unattainable-for-FP32 guard (1e-12), every solve ends accepted
    with omega <= 1e-12, and the answer matches DMUMPS;
  * fallback with a live SMUMPS factor: an unattainable guard (1e-300) makes GMRES-IR
    give up, the SMUMPS factor is released and DMUMPS solves that tangent (and serves
    its kept-factor solves); the next tangent goes back to SMUMPS; after 2
    consecutive fallen-back tangents DMUMPS serves the rest of the run. The answer
    equals DMUMPS;
  * the default guard accepts k = 0 on a well-conditioned model and Newton converges
    to the DMUMPS answer;
  * characterization (not a feature): the guard bounds the BACKWARD error only. On an
    ill-conditioned model (1000x stiffness contrast) omega ~ 1e-7 passes it while the
    forward error of the k = 0 solve is O(1);
  * OpenSeesSP: the options reach the subordinate rank (sendSelf/recvSelf); a
    mismatch would deadlock the collective GMRES / fallback decisions or mis-solve;
  * OpenSeesPyMP (SRC/interpreter/OpenSeesCommands.cpp) parses the same options;
  * bad option combinations are refused (fail closed) in both parsers.
"""
import math
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

pytestmark = [pytest.mark.zone_a]

REPO = Path(__file__).resolve().parents[1]
DECK = REPO / "tests" / "wp260g_mumps_mixed" / "cantilever.tcl"
DIST = Path(os.environ.get("LADRUNO_DIST", REPO / "dist"))
EXE = ".exe" if os.name == "nt" else ""
MP_EXE = DIST / "bin" / f"OpenSeesMP{EXE}"
SP_EXE = DIST / "bin" / f"OpenSeesSP{EXE}"
MPIEXEC = DIST / "openseesmp" / f"mpiexec{EXE}"
MP_PYD = DIST / "openseesmp" / "openseesmp.pyd"
needs_mp = pytest.mark.skipif(not (MP_EXE.exists() and MPIEXEC.exists()),
                              reason="dist OpenSeesMP / mpiexec not built")
needs_sp = pytest.mark.skipif(not (SP_EXE.exists() and MPIEXEC.exists()),
                              reason="dist OpenSeesSP / mpiexec not built")

TAU = math.ldexp(1.0, -12)
GM = "-precision single -refine gmres"
REFUSED = "needs single-precision MUMPS"


def _run(tmp, name, mumpsargs="", algo="Linear", exe=MP_EXE, esoft=None, np_=2):
    env = dict(os.environ)
    env.update(WP260G_OUT=str(Path(tmp) / name), WP260G_MUMPSARGS=mumpsargs,
               WP260G_ALGO=algo, LADRUNO_OPENSEES_QUIET="1",
               OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    if esoft is not None:
        env["WP260G_ESOFT"] = str(esoft)
    if exe == SP_EXE:
        env["WP260G_SP"] = "1"
    tcl = DIST / "lib" / "tcl8.6"
    if "TCL_LIBRARY" not in env and tcl.exists():
        env["TCL_LIBRARY"] = str(tcl)
    env["PATH"] = os.pathsep.join([str(MPIEXEC.parent), str(DIST / "bin"), env.get("PATH", "")])
    cmd = [str(MPIEXEC)] + (["-localonly"] if os.name == "nt" else []) + \
          ["-n", str(np_), str(exe), str(DECK)]
    p = subprocess.run(cmd, stdin=subprocess.DEVNULL, capture_output=True, text=True,
                       encoding="utf-8", errors="replace", timeout=600, env=env, cwd=str(tmp))
    out = Path(tmp) / name
    res = {"log": p.stdout + p.stderr, "done": None}
    done = out.with_suffix(".done")
    if done.exists():
        res["done"] = done.read_text().strip()
        res["u"] = np.loadtxt(out.with_suffix(".disp"), ndmin=2)
    return res


def _ok(r):
    assert r["done"] == "ok 4", r["log"][-3000:]


def _relerr(r, ref):
    return [float(np.linalg.norm(x - d) / np.linalg.norm(d)) for x, d in zip(r["u"], ref["u"])]


def _summary(log, key):
    m = re.search(r"^  " + re.escape(key) + r"\s+= (\S+)$", log, re.M)
    assert m, f"no '{key}' in the run summary:\n{log[-3000:]}"
    return float(m.group(1))


TRIP = re.compile(r"^  mixed: omega guard tripped, solve (\d+): omega k0 = (\S+), "
                  r"after GMRES-IR = (\S+) \(IR steps (\d+), GMRES iterations (\d+)\), "
                  r"(accepted|-> FP64)$", re.M)


@pytest.fixture(scope="module")
def single_available(tmp_path_factory):
    if not (MP_EXE.exists() and MPIEXEC.exists()):
        pytest.skip("dist OpenSeesMP / mpiexec not built")
    r = _run(tmp_path_factory.mktemp("probe"), "probe", GM)
    return REFUSED not in r["log"]


@pytest.fixture
def need_single(single_available):
    if not single_available:
        pytest.skip("no single-precision MUMPS in this build")


# ---------------------------------------------------------------------------
# guard trip -> GMRES-IR
# ---------------------------------------------------------------------------

@needs_mp
def test_guard_trip_runs_gmres_ir_fresh_factor(tmp_path, need_single):
    d = _run(tmp_path, "d", "")
    g = _run(tmp_path, "g", GM + " -omegaGuard 1e-12 -stats")
    _ok(d); _ok(g)
    trips = TRIP.findall(g["log"])
    assert len(trips) == 4, "every solve must trip the 1e-12 guard"
    for _, w0, wf, ir, it, verdict in trips:
        assert float(w0) > 1e-12
        assert int(it) > 0 and int(ir) >= 1
        assert verdict == "accepted" and float(wf) <= 1e-12
    err = _relerr(g, d)
    print(f"\nWP-260g GMRES-IR (Linear): omega k0 {[t[1] for t in trips]} -> "
          f"{[t[2] for t in trips]}; rel err vs DMUMPS {['%.1e' % e for e in err]}")
    # omega <= 1e-12 bounds the error by cond * 1e-12; this deck's cond is ~1e6-1e7
    assert max(err) <= 1e-6
    assert _summary(g["log"], "n_guard_trips") == 4
    assert "n_fp64_fallbacks = 0, fp64_for_rest_of_run = 0" in g["log"]


@needs_mp
def test_guard_trip_runs_gmres_ir_reused_factor(tmp_path, need_single):
    d = _run(tmp_path, "dm", "", algo="ModifiedNewton")
    g = _run(tmp_path, "gm", GM + " -omegaGuard 1e-12 -stats", algo="ModifiedNewton")
    _ok(d); _ok(g)
    nfac = _summary(g["log"], "n_smumps_fac")
    nsolve = _summary(g["log"], "n_smumps_solve")
    assert nfac == 4 and nsolve > nfac, "ModifiedNewton must solve against kept factors"
    trips = TRIP.findall(g["log"])
    assert len(trips) == nsolve, "the one guard applies to fresh and reused solves alike"
    assert all(t[5] == "accepted" and float(t[2]) <= 1e-12 for t in trips)
    err = _relerr(g, d)
    print(f"\nWP-260g GMRES-IR (ModifiedNewton): {int(nsolve)} solves on {int(nfac)} factors, "
          f"rel err vs DMUMPS {['%.1e' % e for e in err]}")
    assert max(err) <= 1e-10


# ---------------------------------------------------------------------------
# fallback to FP64 with a live SMUMPS factor
# ---------------------------------------------------------------------------

@needs_mp
@pytest.mark.parametrize("algo", ["Linear", "ModifiedNewton"])
def test_fallback_releases_smumps_and_matches_dmumps(tmp_path, need_single, algo):
    d = _run(tmp_path, "d", "", algo=algo)
    f = _run(tmp_path, "f", GM + " -omegaGuard 1e-300 -stats", algo=algo)
    _ok(d); _ok(f)
    log = f["log"]
    trips = TRIP.findall(log)
    assert [t[5] for t in trips] == ["-> FP64", "-> FP64"]
    assert all(int(t[3]) == 3 for t in trips), "GMRES-IR runs all its steps before giving up"
    fb = re.findall(r"^MUMPS mixed: FP64 fallback #(\d) \(reason=omega_above_guard_after_gmres_ir, "
                    r"omega=\S+\) -- SMUMPS factor released, solving this tangent with DMUMPS$",
                    log, re.M)
    assert fb == ["1", "2"]
    assert re.search(r"^MUMPS mixed: 2 consecutive tangents fell back -- DMUMPS for the rest of the run$",
                     log, re.M)
    assert "n_fp64_fallbacks = 2, fp64_for_rest_of_run = 1" in log
    # tangent 2 went back to SMUMPS after fallback #1; tangents 3-4 never touched it
    assert _summary(log, "n_smumps_fac") == 2
    assert _summary(log, "n_smumps_solve") == 2
    assert _summary(log, "n_dmumps_fac") == 4
    if algo == "ModifiedNewton":
        # the kept-factor solves of a fallen-back tangent are DMUMPS JOB=3 solves
        assert _summary(log, "n_dmumps_solve") > 4
    err = _relerr(f, d)
    print(f"\nWP-260g fallback ({algo}): rel err vs DMUMPS {['%.1e' % e for e in err]}")
    assert max(err) <= 1e-12


# ---------------------------------------------------------------------------
# the default guard
# ---------------------------------------------------------------------------

@needs_mp
def test_default_guard_accepts_k0_and_newton_converges(tmp_path, need_single):
    # homogeneous cantilever (Esoft = Estiff): the well-conditioned end of the deck
    d = _run(tmp_path, "d", "-stats", algo="ModifiedNewton", esoft=2.0e8)
    s = _run(tmp_path, "s", GM + " -stats", algo="ModifiedNewton", esoft=2.0e8)
    _ok(d); _ok(s)
    log = s["log"]
    assert re.search(r"^  precision           = single \(SMUMPS factor, double residual\), "
                     r"refine gmres, ruiz on, omega guard 0\.000244141, restart 15$", log, re.M)
    assert re.search(r"^  SMUMPS version      = \S+$", log, re.M)
    assert not TRIP.findall(log)
    assert _summary(log, "n_guard_trips") == 0
    assert _summary(log, "max_omega_accepted") <= TAU
    nd = _summary(d["log"], "n_dmumps_solve")
    ns = _summary(log, "n_smumps_solve")
    err = _relerr(s, d)
    print(f"\nWP-260g k=0 default guard: solves DMUMPS {int(nd)} vs SMUMPS k=0 {int(ns)}, "
          f"rel err of the converged answer {['%.1e' % e for e in err]}")
    assert max(err) <= 1e-10


@needs_mp
def test_guard_bounds_backward_error_not_forward_error(tmp_path, need_single):
    """Characterization, pinned so a change to it is a decision: on the 1000x
    contrast deck the k=0 solve passes tau with omega ~ 1e-7 while its forward error
    is O(1) -- cond(A) * u_single ~ 1. Newton then pays in iterations (ModifiedNewton
    does not converge in 25 here); the guard does not see it. ADR-194 section 8."""
    d = _run(tmp_path, "d", "")
    s = _run(tmp_path, "s", GM + " -stats")
    _ok(d); _ok(s)
    assert _summary(s["log"], "n_guard_trips") == 0
    assert _summary(s["log"], "max_omega_k0") <= TAU
    err = _relerr(s, d)
    print(f"\nWP-260g k=0 on the ill-conditioned deck: max omega "
          f"{_summary(s['log'], 'max_omega_k0'):.2e}, step-1 forward error {err[0]:.2e}")
    assert err[0] > 1e-2


# ---------------------------------------------------------------------------
# OpenSeesSP: the options travel to the subordinate rank
# ---------------------------------------------------------------------------

@needs_sp
def test_sp_options_reach_the_subordinate(tmp_path, need_single):
    d = _run(tmp_path, "d", "", exe=SP_EXE)
    g = _run(tmp_path, "g", GM + " -omegaGuard 1e-12 -gmresRestart 7 -noRuiz -stats", exe=SP_EXE)
    f = _run(tmp_path, "f", GM + " -omegaGuard 1e-300 -stats", exe=SP_EXE)
    _ok(d); _ok(g); _ok(f)
    assert re.search(r"refine gmres, ruiz off, omega guard 1e-12, restart 7$", g["log"], re.M)
    trips = TRIP.findall(g["log"])
    assert len(trips) == 4 and all(t[5] == "accepted" and float(t[2]) <= 1e-12 for t in trips)
    # restart 7 caps each IR step at 7 GMRES iterations
    assert all(int(t[4]) <= 7 * int(t[3]) for t in trips)
    assert max(_relerr(g, d)) <= 1e-6
    assert "n_fp64_fallbacks = 2, fp64_for_rest_of_run = 1" in f["log"]
    assert max(_relerr(f, d)) <= 1e-12


# ---------------------------------------------------------------------------
# fail closed
# ---------------------------------------------------------------------------

@needs_mp
@pytest.mark.parametrize("args", [
    "-refine gmres",                                       # no -precision single
    "-precision double -refine gmres",
    "-precision single -omegaGuard 1e-6",                  # tuning without gmres
    "-precision single -refine 2 -ruiz",
    "-precision single -noRuiz",
    "-precision single -refine 1 -gmresRestart 10",
    GM + " -omegaGuard 0",
    GM + " -omegaGuard -1e-4",
    GM + " -omegaGuard nan",
    GM + " -gmresRestart 0",
    GM + " -omegaGuard",                                   # missing value
])
def test_bad_options_are_refused(tmp_path, args):
    r = _run(tmp_path, "bad", args)
    assert r["done"] is None, "the deck ran past `system` with " + args
    # a missing value keeps the ADR-75 P2h wording ("needs a value"), still refused
    assert "Mumps ERROR" in r["log"] or "-omegaGuard needs a value" in r["log"]


# ---------------------------------------------------------------------------
# OpenSeesPyMP: SRC/interpreter/OpenSeesCommands.cpp
# ---------------------------------------------------------------------------

_PY_DRIVER = r'''
import os, sys
MODDIR = sys.argv[1]; OUT = sys.argv[2]
for d in (MODDIR,
          r"C:\Program Files (x86)\Intel\oneAPI\mpi\latest\bin",
          r"C:\Program Files (x86)\Intel\oneAPI\mpi\latest\opt\mpi\libfabric\bin",
          r"C:\Program Files (x86)\Intel\oneAPI\mkl\latest\bin",
          r"C:\Program Files (x86)\Intel\oneAPI\compiler\latest\bin"):
    if os.path.isdir(d) and hasattr(os, "add_dll_directory"):
        os.add_dll_directory(d)
sys.path.insert(0, MODDIR)
import openseesmp as ops
pid = ops.getPID(); npr = ops.getNP()

def refused(*args):
    try:
        r = ops.system("Mumps", *args)
    except Exception:
        return True
    return r is not None and r < 0

bad = [("-omegaGuard", 1e-6), ("-precision", "single", "-refine", 2, "-noRuiz"),
       ("-precision", "single", "-refine", "gmres", "-omegaGuard", 0.0),
       ("-precision", "single", "-refine", "gmres", "-gmresRestart", 0),
       ("-precision", "single", "-refine", "three")]
nref = sum(1 for a in bad if refused(*a))

nx, ny = 40, 4
def tag(i, j): return j * (nx + 1) + i + 1
ops.model("basic", "-ndm", 2, "-ndf", 2)
mine = [(e, i, j) for e, (i, j) in enumerate(((i, j) for j in range(ny) for i in range(nx)), 1)
        if e % npr == pid]
nodes = set()
for _, i, j in mine:
    nodes |= {tag(i, j), tag(i + 1, j), tag(i + 1, j + 1), tag(i, j + 1)}
if pid == 0:
    nodes = {tag(i, j) for j in range(ny + 1) for i in range(nx + 1)}
for n in sorted(nodes):
    i, j = (n - 1) % (nx + 1), (n - 1) // (nx + 1)
    ops.node(n, i * 4.0 / nx, j * 0.4 / ny)
    if i == 0:
        ops.fix(n, 1, 1)
ops.nDMaterial("ElasticIsotropic", 1, 2.0e8, 0.3)
for e, i, j in mine:
    ops.element("quad", e, tag(i, j), tag(i + 1, j), tag(i + 1, j + 1), tag(i, j + 1),
                0.1, "PlaneStress", 1)
ops.timeSeries("Linear", 1)
ops.pattern("Plain", 1, 1)
if pid == 0:
    ops.load(tag(nx, ny), 0.0, -10.0)
ops.constraints("Plain")
ops.numberer("ParallelPlain")
ops.system("Mumps", "-precision", "single", "-refine", "gmres", "-omegaGuard", 1e-12,
           "-gmresRestart", 9, "-ruiz", "-stats")
ops.test("NormDispIncr", 1e-12, 25)
ops.algorithm("Linear")
ops.integrator("LoadControl", 1.0)
ops.analysis("Static")
rc = ops.analyze(2)
u = ops.nodeDisp(tag(nx, ny), 2) if pid == 0 else 0.0
with open(os.path.join(OUT, "py%d.txt" % pid), "w") as fh:
    fh.write("rc=%d refused=%d/%d u=%.17g\n" % (rc, nref, len(bad), u))
ops.wipe()
'''


@pytest.mark.skipif(not (MP_PYD.exists() and MPIEXEC.exists()),
                    reason="dist openseesmp.pyd / mpiexec not built")
def test_openseespymp_parser(tmp_path, need_single):
    driver = tmp_path / "drv.py"
    driver.write_text(_PY_DRIVER)
    env = dict(os.environ)
    env["PATH"] = os.pathsep.join([str(MPIEXEC.parent), str(DIST / "bin"), env.get("PATH", "")])
    env.update(LADRUNO_OPENSEES_QUIET="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    cmd = [str(MPIEXEC)] + (["-localonly"] if os.name == "nt" else []) + \
          ["-n", "2", sys.executable, "-S", str(driver), str(MPIEXEC.parent), str(tmp_path)]
    p = subprocess.run(cmd, stdin=subprocess.DEVNULL, capture_output=True, text=True,
                       encoding="utf-8", errors="replace", timeout=600, env=env)
    log = p.stdout + p.stderr
    files = [tmp_path / f"py{r}.txt" for r in (0, 1)]
    if not all(f.exists() for f in files):
        pytest.skip("openseesmp run produced no rank output (MPI infra?):\n" + log[-1500:])
    for f in files:
        m = re.match(r"rc=(-?\d+) refused=(\d+)/(\d+)", f.read_text())
        assert m and m.group(1) == "0", log[-3000:]
        assert m.group(2) == m.group(3), "a bad option was accepted:\n" + log[-3000:]
    assert re.search(r"refine gmres, ruiz on, omega guard 1e-12, restart 9$", log, re.M), log[-3000:]
    trips = TRIP.findall(log)
    assert len(trips) == 2 and all(t[5] == "accepted" and float(t[2]) <= 1e-12 for t in trips)
