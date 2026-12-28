"""
tests/test_model_change_state.py — Engine repairs for state over model changes (WP-1528).

Covers rules R1 to R5 (plain OpenSees models where no AEM is needed, plus AEM wall
coverage where specified):
  - R1: CentralDifferenceLadruno (and SMS subclasses) preserves half-step velocity,
        acceleration, dt_old, -divergence running-max KE, and -recompute step count
        across model changes when committed free-DOF (u, v) match bit for bit;
        works under Plain, Transformation, and LadrunoProjection (equalDOF) and
        is independent of numberer; starts anew on setNodeVel, new node, removed fix,
        reset, restore, or failed step.
  - R2: `reset` and `InitialStateAnalysis off` (Python and Tcl) split transient
        integrators into three groups when no static analysis is active: no-op
        after `reset` (and `domainChange` after `InitialStateAnalysis off`, which
        does not call `integrator->revertToStart()`) for Newmark, LadrunoHHT,
        LadrunoGeneralizedAlpha, and KRAlphaExplicit; a one-line command-named
        warning without domainChange for the thirteen multistep / TP integrators
        (TRBDF2, TRBDF3, BackwardEuler, Houbolt, ParkLMS3, HHT_TP,
        HHTGeneralized_TP, AlphaOS_TP, AlphaOSGeneralized_TP,
        HHTGeneralizedExplicit_TP, HHTHSIncrReduct_TP, HHTHSIncrLimit_TP,
        HHTHSFixedNumIter_TP); HHTExplicit_TP both announces and warns;
        domainChange for all others. `restore` with a kept analysis prints the
        same warning for those fourteen integrators. ModifiedNewton and
        ExpressNewton implement domainChanged() for -factorOnce.
  - R3: Database `restore` advances currentGeoTag to max(old, restored) + 1 while
        keeping a dedicated dbGeoTag for database model lists (#1540 kept analysis,
        #1541 within one run for Domain lists, repeated restores without rebuild,
        cross-process static gravity reuse, failed-restore recovery, reset/ISA-off
        not bumping dbGeoTag, and MPM debug hook dbGeoTag preservation).
  - R4: Domain monotonic serial counter (survives wipe and restore, stamped in
        Domain, PartitionedDomain::addElement/addSubdomain, and Subdomain) drives
        LadrunoRecorder::topologyFingerprint() and EnergyBalanceRecorder hourglass
        cache instead of pointer addresses.
  - R5: CentralDifferenceLadruno advances Vhalf over (dt_old + dt_new) / 2 when
        the step size changes (#1528), including across a model change (R1), and
        ignores failed steps and `initialize`.
"""

from __future__ import annotations

import ctypes
import json
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

# ci-coverage: portable Windows fallback paths for exe/mpiexec discovery; Linux PR CI uses build/Release and PATH
# ci-coverage: local-only -- MPI tests (OpenSeesSP / OpenSeesMP) run locally where MPI builds and mpiexec exist
pytestmark = pytest.mark.zone_a

REPO_ROOT = Path(__file__).resolve().parent.parent
_ENV_BIN = os.environ.get("OPENSEES_TEST_BIN") or os.environ.get("AEM_OPENSEES_BIN")
DIST_BIN = Path(_ENV_BIN) if _ENV_BIN else (REPO_ROOT / "dist" / "bin")
if DIST_BIN.exists():
    os.environ["LADRUNO_OPENSEES_QUIET"] = "1"
    if hasattr(os, "add_dll_directory"):
        os.add_dll_directory(str(DIST_BIN))
    if str(DIST_BIN) not in sys.path:
        sys.path.insert(0, str(DIST_BIN))

import opensees as ops


def _ops_dir() -> str:
    return os.path.dirname(os.path.abspath(ops.__file__))


def _find_exe(stem: str = "OpenSees") -> Path | None:
    if stem == "OpenSees":
        env_exe = os.environ.get("LADRUNO_TCL_EXE")
        if env_exe:
            p = Path(env_exe)
            return p if p.exists() else None
    exe_name = f"{stem}.exe" if os.name == "nt" else stem
    cands: list[Path] = []
    if _ENV_BIN:
        cands.append(Path(_ENV_BIN) / exe_name)
    cands.extend([
        REPO_ROOT / "dist" / "bin" / exe_name,
        REPO_ROOT / "build" / "Release" / exe_name,
        Path(_ops_dir()) / exe_name,
    ])
    for cand in cands:
        if cand.exists():
            return cand
    return None


def _tcl_env(exe: Path) -> dict[str, str]:
    env = os.environ.copy()
    env["LADRUNO_OPENSEES_QUIET"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    if not env.get("TCL_LIBRARY"):
        for cand in (
            exe.parent.parent / "lib" / "tcl8.6",
            REPO_ROOT / "dist" / "lib" / "tcl8.6",
        ):
            if cand.is_dir():
                env["TCL_LIBRARY"] = str(cand)
                break
    return env


def _find_mpiexec() -> Path | None:
    env_mpi = os.environ.get("LADRUNO_MPIEXEC")
    if env_mpi:
        p = Path(env_mpi)
        return p if p.exists() else None
    exe_name = "mpiexec.exe" if os.name == "nt" else "mpiexec"
    bundled = REPO_ROOT / "dist" / "openseesmp" / exe_name
    if bundled.exists():
        return bundled
    found = shutil.which("mpiexec")
    if found:
        return Path(found)
    return None


TCL_EXE = _find_exe("OpenSees")
SP_EXE = _find_exe("OpenSeesSP")
MP_EXE = _find_exe("OpenSeesMP")
MPIEXEC = _find_mpiexec()


def _run_in_job(
    cmd: list[str],
    env: dict[str, str],
    log_path: Path,
    timeout: int = 30,
) -> tuple[int | None, bool, str]:
    """Run a command (such as mpiexec + OpenSeesMP/SP) inside a Windows Job Object
    with JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE (or a POSIX process group), so on
    timeout every spawned proxy and rank process is terminated cleanly without
    affecting any unrelated process."""
    with open(log_path, "w", encoding="utf-8") as log_f:
        if os.name == "nt":
            from ctypes import wintypes as wt

            class _BasicLimit(ctypes.Structure):
                _fields_ = [
                    ("PerProcessUserTimeLimit", ctypes.c_int64),
                    ("PerJobUserTimeLimit", ctypes.c_int64),
                    ("LimitFlags", wt.DWORD),
                    ("MinimumWorkingSetSize", ctypes.c_size_t),
                    ("MaximumWorkingSetSize", ctypes.c_size_t),
                    ("ActiveProcessLimit", wt.DWORD),
                    ("Affinity", ctypes.c_size_t),
                    ("PriorityClass", wt.DWORD),
                    ("SchedulingClass", wt.DWORD),
                ]

            class _ExtLimit(ctypes.Structure):
                _fields_ = [
                    ("BasicLimitInformation", _BasicLimit),
                    ("IoInfo", ctypes.c_ulonglong * 6),
                    ("ProcessMemoryLimit", ctypes.c_size_t),
                    ("JobMemoryLimit", ctypes.c_size_t),
                    ("PeakProcessMemoryUsed", ctypes.c_size_t),
                    ("PeakJobMemoryUsed", ctypes.c_size_t),
                ]

            k32 = ctypes.WinDLL("kernel32", use_last_error=True)
            k32.CreateJobObjectW.restype = wt.HANDLE
            k32.AssignProcessToJobObject.argtypes = [wt.HANDLE, wt.HANDLE]
            k32.SetInformationJobObject.argtypes = [wt.HANDLE, ctypes.c_int, ctypes.c_void_p, wt.DWORD]
            k32.TerminateJobObject.argtypes = [wt.HANDLE, wt.UINT]
            k32.CloseHandle.argtypes = [wt.HANDLE]

            job = k32.CreateJobObjectW(None, None)
            if not job:
                raise OSError(ctypes.get_last_error(), "CreateJobObjectW failed")
            info = _ExtLimit()
            info.BasicLimitInformation.LimitFlags = 0x2000  # JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE
            k32.SetInformationJobObject(job, 9, ctypes.byref(info), ctypes.sizeof(info))
            proc = subprocess.Popen(
                cmd,
                stdout=log_f,
                stderr=subprocess.STDOUT,
                env=env,
                stdin=subprocess.DEVNULL,
                creationflags=0x08000000,  # CREATE_NO_WINDOW
            )
            timed_out = False
            rc: int | None = None
            try:
                if not k32.AssignProcessToJobObject(job, int(proc._handle)):
                    proc.kill()
                    raise OSError(ctypes.get_last_error(), "AssignProcessToJobObject failed")
                try:
                    rc = proc.wait(timeout=timeout)
                except subprocess.TimeoutExpired:
                    timed_out = True
            finally:
                k32.TerminateJobObject(job, 1)
                k32.CloseHandle(job)
                if proc.poll() is None:
                    proc.kill()
                    proc.wait(timeout=10)
        else:
            import signal

            proc = subprocess.Popen(
                cmd,
                stdout=log_f,
                stderr=subprocess.STDOUT,
                env=env,
                stdin=subprocess.DEVNULL,
                start_new_session=True,
            )
            timed_out = False
            rc = None
            try:
                rc = proc.wait(timeout=timeout)
            except subprocess.TimeoutExpired:
                timed_out = True
                try:
                    os.killpg(proc.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                proc.wait(timeout=10)
    out = log_path.read_text(encoding="utf-8", errors="replace")
    return rc, timed_out, out


def _run_py_sub(code: str, ops_dir: str | None = None, timeout: int = 60) -> subprocess.CompletedProcess:
    d = ops_dir if ops_dir is not None else _ops_dir()
    env = os.environ.copy()
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    env["LADRUNO_OPENSEES_QUIET"] = "1"
    script = (
        f"import json, math, os, sys\n"
        f"sys.path.insert(0, r'{d}')\n"
        f"if hasattr(os, 'add_dll_directory'): os.add_dll_directory(r'{d}')\n"
        f"import opensees as ops\n"
        + code
    )
    return subprocess.run(
        [sys.executable, "-c", script],
        capture_output=True,
        text=True,
        env=env,
        stdin=subprocess.DEVNULL,
        timeout=timeout,
    )


def _build_aem_wall(nx: int = 4, ny: int = 4, alpha_m: float = 0.0,
                    with_equal_dof: bool = False, handler: str = "Transformation",
                    numberer: str = "Plain", integrator_args=("CentralDifferenceLadruno",),
                    add_free_dummy_nodes: bool = False):
    """Build a small 2D Mode-A cracking AEM wall for explicit R1/R2/R3 checks."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    w, h, t = 0.05, 0.05, 0.1
    rho = 2400.0
    m = rho * w * h * t
    J = m * (w * w + h * h) / 12.0
    E, G = 30.0e9, 12.5e9

    def btag(i: int, j: int) -> int:
        return j * nx + i + 1

    for j in range(ny):
        for i in range(nx):
            nd = btag(i, j)
            ops.node(nd, (i + 0.5) * w, (j + 0.5) * h)
            if j == 0:
                ops.fix(nd, 1, 1, 1)
            else:
                ops.mass(nd, m, m, J)

    if add_free_dummy_nodes:
        # Two independent fixed nodes for a silent element that never touches blocks
        ops.node(9001, -1.0, 0.0)
        ops.node(9002, -1.0, 1.0)
        ops.fix(9001, 1, 1, 1)
        ops.fix(9002, 1, 1, 1)

    ele = 1
    for j in range(ny):
        for i in range(nx):
            if i + 1 < nx:
                x = (i + 1) * w
                ops.element(
                    "LadrunoAEMInterface2D", ele, btag(i, j), btag(i + 1, j),
                    x, j * h, x, (j + 1) * h, t, 5,
                    "-E", E, "-G", G,
                    "-concrete", 2.0e6, 30.0e6, 0.002, 0.003, 3.0e6, 0.7, 0.0, 0.10, 0.001,
                    "-wSep", 0.002,
                )
                ele += 1
            if j + 1 < ny:
                y = (j + 1) * h
                ops.element(
                    "LadrunoAEMInterface2D", ele, btag(i, j), btag(i, j + 1),
                    i * w, y, (i + 1) * w, y, t, 5,
                    "-E", E, "-G", G,
                    "-concrete", 2.0e6, 30.0e6, 0.002, 0.003, 3.0e6, 0.7, 0.0, 0.10, 0.001,
                    "-wSep", 0.002,
                )
                ele += 1

    if with_equal_dof:
        # Tie two top-course blocks together in x and y
        ops.equalDOF(btag(0, ny - 1), btag(1, ny - 1), 1, 2)

    if alpha_m > 0.0:
        ops.rayleigh(alpha_m, 0.0, 0.0, 0.0)

    ops.timeSeries("Linear", 1, "-factor", 8.0e5)
    ops.pattern("Plain", 1, 1)
    for i in range(nx):
        ops.load(btag(i, ny - 1), 1.0, 0.0, 0.0)
    ops.timeSeries("Constant", 2)
    ops.pattern("Plain", 2, 2)
    for i in range(nx):
        ops.load(btag(i, ny - 1), 0.0, -5.0e3, 0.0)

    ops.constraints(handler)
    ops.numberer(numberer)
    ops.system("Diagonal")
    ops.algorithm("Linear")
    ops.integrator(*integrator_args)
    ops.analysis("Transient", "-noWarnings")
    return nx * ny


# ---------------------------------------------------------------------------
# Test 2 (R1): CentralDifferenceLadruno preserves half-step velocity & accel
# across empty changes, silent elements, numberers, and LadrunoProjection
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("alpha_m", [0.0, 500.0])
def test_r1_cdl_preserves_state_across_changes_and_silent_elements(alpha_m):
    """R1 (#1591): empty domainChange() and silent element add/remove over 3000 steps
    (with active joint cracking / max damage > 0) give the exact same digits as an
    uninterrupted run, with and without mass damping, under Plain and RCM."""
    dt = 2.0e-6
    n_blocks = 30
    chunk = 100

    def run(mode: str, numberer: str = "Plain") -> tuple[np.ndarray, float]:
        n_nodes = _build_aem_wall(
            nx=4, ny=4, alpha_m=alpha_m, numberer=numberer,
            add_free_dummy_nodes=(mode == "silent"),
        )
        if mode == "silent":
            ops.uniaxialMaterial("Elastic", 9001, 0.0)
        present = False
        for k in range(n_blocks):
            if mode == "empty" and k > 0:
                ops.domainChange()
            elif mode == "silent" and k > 0:
                if present:
                    ops.remove("element", 9001)
                    present = False
                else:
                    ops.element("truss", 9001, 9001, 9002, 1.0, 9001)
                    present = True
            assert ops.analyze(chunk, dt) == 0
        max_dmg = 0.0
        for etag in ops.getEleTags():
            if etag == 9001:
                continue
            vals = ops.eleResponse(etag, "damage")
            if vals:
                max_dmg = max(max_dmg, max(vals))
        return np.array([ops.nodeDisp(t) for t in range(1, n_nodes + 1)], dtype=float), max_dmg

    try:
        ref_plain, dmg_plain = run("none", "Plain")
        u_empty, _ = run("empty", "Plain")
        u_silent, _ = run("silent", "Plain")
        ref_rcm, dmg_rcm = run("none", "RCM")
        u_empty_rcm, _ = run("empty", "RCM")
        u_silent_rcm, _ = run("silent", "RCM")

        assert float(np.max(np.abs(ref_plain))) > 1.0e-4
        assert dmg_plain > 0.0 and dmg_rcm > 0.0, (
            f"Expected active cracking in 3000-step AEM wall (dmg_plain={dmg_plain}, dmg_rcm={dmg_rcm})"
        )
        assert np.array_equal(u_empty, ref_plain), (
            f"empty domainChange drifted (alphaM={alpha_m}): "
            f"max_diff={np.max(np.abs(u_empty - ref_plain)):.3e}"
        )
        assert np.array_equal(u_silent, ref_plain), (
            f"silent element add/remove drifted (alphaM={alpha_m}): "
            f"max_diff={np.max(np.abs(u_silent - ref_plain)):.3e}"
        )
        assert np.array_equal(u_empty_rcm, ref_rcm), (
            f"RCM empty domainChange drifted (alphaM={alpha_m}): "
            f"max_diff={np.max(np.abs(u_empty_rcm - ref_rcm)):.3e}"
        )
        assert np.array_equal(u_silent_rcm, ref_rcm), (
            f"RCM silent element add/remove drifted (alphaM={alpha_m}): "
            f"max_diff={np.max(np.abs(u_silent_rcm - ref_rcm)):.3e}"
        )
    finally:
        ops.wipe()


def test_r1_cdl_preserves_state_under_ladruno_projection_equal_dof():
    """R1 (point 2): under constraints('LadrunoProjection') with equalDOF,
    buildMass is called before the first solve after a model change so ties hold
    and digits match the uninterrupted run."""
    dt = 2.0e-6
    n_blocks = 12
    chunk = 10

    def run(with_changes: bool) -> tuple[np.ndarray, float]:
        n_nodes = _build_aem_wall(
            nx=4, ny=4, alpha_m=200.0, with_equal_dof=True,
            handler="LadrunoProjection", numberer="Plain",
        )
        for k in range(n_blocks):
            if with_changes and k > 0:
                ops.domainChange()
            assert ops.analyze(chunk, dt) == 0
        disp = np.array([ops.nodeDisp(t) for t in range(1, n_nodes + 1)], dtype=float)
        # Tied pair: top-left nodes 13 and 14 (dofs 1, 2)
        tie_err = max(
            abs(ops.nodeDisp(13, 1) - ops.nodeDisp(14, 1)),
            abs(ops.nodeDisp(13, 2) - ops.nodeDisp(14, 2)),
        )
        return disp, tie_err

    try:
        ref, tie_ref = run(False)
        chg, tie_chg = run(True)
        assert float(np.max(np.abs(ref))) > 1.0e-6
        assert tie_ref < 1.0e-12
        assert tie_chg < 1.0e-12, f"LadrunoProjection tie lost after domainChange: err={tie_chg:.3e}"
        assert np.array_equal(chg, ref), (
            f"LadrunoProjection drifted across domainChange: max_diff={np.max(np.abs(chg - ref)):.3e}"
        )
    finally:
        ops.wipe()


@pytest.mark.parametrize("numberer", ["Plain", "RCM"])
def test_r1_cdl_preserves_state_under_transformation_equal_dof(numberer):
    """R1: under constraints('Transformation') with equalDOF, empty domainChange()
    every 10 steps keeps leap-frog state bit-identical and the tie holds."""
    dt = 2.0e-6
    n_blocks = 12
    chunk = 10

    def run(with_changes: bool) -> tuple[np.ndarray, float]:
        n_nodes = _build_aem_wall(
            nx=4, ny=4, alpha_m=200.0, with_equal_dof=True,
            handler="Transformation", numberer=numberer,
        )
        for k in range(n_blocks):
            if with_changes and k > 0:
                ops.domainChange()
            assert ops.analyze(chunk, dt) == 0
        disp = np.array([ops.nodeDisp(t) for t in range(1, n_nodes + 1)], dtype=float)
        tie_err = max(
            abs(ops.nodeDisp(13, 1) - ops.nodeDisp(14, 1)),
            abs(ops.nodeDisp(13, 2) - ops.nodeDisp(14, 2)),
        )
        return disp, tie_err

    try:
        ref, tie_ref = run(False)
        chg, tie_chg = run(True)
        assert float(np.max(np.abs(ref))) > 1.0e-6
        assert tie_ref < 1.0e-12
        assert tie_chg < 1.0e-12, f"Transformation equalDOF tie lost: err={tie_chg:.3e}"
        assert np.array_equal(chg, ref), (
            f"Transformation + equalDOF ({numberer}) drifted across domainChange: "
            f"max_diff={np.max(np.abs(chg - ref)):.3e}"
        )
    finally:
        ops.wipe()


def test_r1_cdl_added_fix_preserves_remaining_free_dofs():
    """R1: adding a `fix` mid-run (free -> fixed) keeps leap-frog state bit-identical
    on all remaining free DOFs (whereas removing a `fix`, fixed -> free, starts anew)."""
    dt = 1.0e-4

    def run(add_fix_midrun: bool) -> np.ndarray:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 1.0, 0.0)
        ops.node(3, 0.0, 1.0)
        ops.fix(1, 1, 1)
        ops.fix(2, 0, 1)
        ops.mass(2, 1.0, 1.0)
        ops.mass(3, 1.0, 1.0)
        ops.uniaxialMaterial("Elastic", 1, 1.0e5)
        ops.element("truss", 1, 1, 2, 1.0, 1)
        ops.element("truss", 2, 1, 3, 1.0, 1)
        ops.rayleigh(500.0, 0.0, 0.0, 0.0)
        ops.timeSeries("Linear", 1, "-factor", 1.0e4)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 1.0, 0.0)
        ops.load(3, 0.5, 1.0)
        ops.constraints("Transformation")
        ops.numberer("RCM")
        ops.system("Diagonal")
        ops.algorithm("Linear")
        ops.integrator("CentralDifferenceLadruno")
        ops.analysis("Transient", "-noWarnings")
        assert ops.analyze(20, dt) == 0
        if add_fix_midrun:
            # Constrain node 3 DOF 1 (free -> fixed) mid-run; node 2 (and node 3 DOF 2) stay free
            ops.fix(3, 1, 0)
        assert ops.analyze(20, dt) == 0
        return np.array([ops.nodeDisp(2, 1), ops.nodeVel(2, 1), ops.nodeAccel(2, 1)], dtype=float)

    try:
        ref = run(False)
        with_fix = run(True)
        assert abs(ref[0]) > 1.0e-9
        assert np.array_equal(with_fix, ref), (
            f"Adding fix mid-run drifted remaining free DOF: max_diff={np.max(np.abs(with_fix - ref)):.3e}"
        )
    finally:
        ops.wipe()


def test_r1_cdl_keeps_divergence_ke_and_recompute_cadence_and_sms():
    """R1: -divergence running-max KE, -recompute cadence, and SMS subclasses
    all keep state across empty domainChange()."""
    dt = 2.0e-6
    try:
        # 1. CentralDifferenceSMS inherits R1
        def run_sms(with_changes: bool) -> np.ndarray:
            n_nodes = _build_aem_wall(
                nx=3, ny=3, alpha_m=200.0,
                integrator_args=("CentralDifferenceSMS", 4.0e-6),
            )
            for k in range(8):
                if with_changes and k > 0:
                    ops.domainChange()
                assert ops.analyze(10, 4.0e-6) == 0
            return np.array([ops.nodeDisp(t) for t in range(1, n_nodes + 1)], dtype=float)

        ref_sms = run_sms(False)
        chg_sms = run_sms(True)
        assert np.array_equal(chg_sms, ref_sms)

        # 1b. CentralDifferenceSMSConsistent inherits R1
        def run_smsc(with_changes: bool) -> np.ndarray:
            n_nodes = _build_aem_wall(
                nx=3, ny=3, alpha_m=200.0,
                integrator_args=("CentralDifferenceSMSConsistent", 4.0e-6),
            )
            for k in range(8):
                if with_changes and k > 0:
                    ops.domainChange()
                assert ops.analyze(10, 4.0e-6) == 0
            return np.array([ops.nodeDisp(t) for t in range(1, n_nodes + 1)], dtype=float)

        ref_smsc = run_smsc(False)
        chg_smsc = run_smsc(True)
        assert np.array_equal(chg_smsc, ref_smsc)

        # 2. -divergence keeps prevKE across domainChange: start with v0 = 1.0 so
        # prevKE is seeded cleanly on step 1 (~0.5), stays steady for 4 steps, then
        # a sudden force jump pushes KE > 1.5 * prevKE on step 5. If domainChange()
        # zeroed prevKE, step 5 would NOT trip (it would silently accept the spike).
        def run_div(with_change: bool) -> int:
            ops.wipe()
            ops.model("basic", "-ndm", 1, "-ndf", 1)
            ops.node(1, 0.0)
            ops.node(2, 1.0)
            ops.fix(1, 1)
            ops.mass(2, 1.0)
            ops.uniaxialMaterial("Elastic", 1, 1.0e-6)
            ops.element("truss", 1, 1, 2, 1.0, 1)
            ops.setNodeVel(2, 1, 1.0, "-commit")
            ops.timeSeries("Path", 1, "-time", 0.0, 0.04, 0.045, 1.0, "-values", 0.0, 0.0, 100.0, 100.0)
            ops.pattern("Plain", 1, 1)
            ops.load(2, 1.0)
            ops.constraints("Plain")
            ops.numberer("Plain")
            ops.system("Diagonal")
            ops.algorithm("Linear")
            ops.integrator("CentralDifferenceLadruno", "-divergence", 1.5)
            ops.analysis("Transient", "-noWarnings")
            assert ops.analyze(4, 0.01) == 0
            if with_change:
                ops.domainChange()
            return ops.analyze(1, 0.01)

        rc_no_chg = run_div(False)
        rc_chg = run_div(True)
        assert rc_no_chg < 0, "Expected -divergence to trip without domainChange"
        assert rc_chg < 0, "Expected -divergence to keep prevKE and trip after domainChange"

        # 3. -recompute N keeps its step counter across domainChange: with -recompute 5
        # and -verbose, newStep() prints "critical time step (2/omega_max)" on step 1
        # and again on step 6 (never on step 4), even when domainChange() runs after step 3.
        def run_recompute_at(n_after: int, with_change: bool) -> int:
            chg_line = "ops.domainChange()\n" if with_change else ""
            code = f"""
ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
ops.node(1, 0.0); ops.node(2, 1.0); ops.fix(1, 1); ops.mass(2, 1.0)
ops.uniaxialMaterial('Elastic', 1, 100.0)
ops.element('truss', 1, 1, 2, 1.0, 1, '-rho', 2.0)
ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('Diagonal')
ops.algorithm('Linear')
ops.integrator('CentralDifferenceLadruno', '-recompute', 5, '-verbose')
ops.analysis('Transient', '-noWarnings')
assert ops.analyze(3, 0.01) == 0
{chg_line}assert ops.analyze({n_after}, 0.01) == 0
"""
            res = _run_py_sub(code)
            assert res.returncode == 0, res.stderr
            return res.stderr.count("critical time step (2/omega_max)")

        assert run_recompute_at(2, False) == 1   # steps 1..5: step 1 only
        assert run_recompute_at(3, False) == 2   # steps 1..6: steps 1 and 6
        assert run_recompute_at(2, True) == 1, "-recompute fired early after domainChange"
        assert run_recompute_at(3, True) == 2, "-recompute lost step count across domainChange"
    finally:
        ops.wipe()


# ---------------------------------------------------------------------------
# Test 3 (R1 fresh-start guards): setNodeVel, new node, removed fix, failed step
# ---------------------------------------------------------------------------

def test_r1_cdl_starts_anew_on_set_node_vel_new_node_unfix_and_failed_step():
    """R1: any committed free-DOF difference (setNodeVel -commit, new node,
    removed fix, or a failed step just before) starts the integrator anew."""
    try:
        # 1. setNodeVel -commit followed by domainChange: new velocity counts
        ops.wipe()
        ops.model("basic", "-ndm", 1, "-ndf", 1)
        ops.node(1, 0.0)
        ops.node(2, 1.0)
        ops.fix(1, 1)
        ops.mass(2, 1.0)
        ops.uniaxialMaterial("Elastic", 1, 1.0e-12)
        ops.element("truss", 1, 1, 2, 1.0, 1)
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system("Diagonal")
        ops.algorithm("Linear")
        ops.integrator("CentralDifferenceLadruno")
        ops.analysis("Transient", "-noWarnings")
        ops.setNodeVel(2, 1, 1.0, "-commit")
        assert ops.analyze(10, 0.01) == 0
        u_mid = ops.nodeDisp(2, 1)
        assert u_mid == pytest.approx(0.10, rel=1e-10)
        # Overwrite velocity to -3.0 m/s and announce a change
        ops.setNodeVel(2, 1, -3.0, "-commit")
        ops.domainChange()
        assert ops.analyze(10, 0.01) == 0
        assert ops.nodeVel(2, 1) == pytest.approx(-3.0, rel=1e-10)
        assert ops.nodeDisp(2, 1) == pytest.approx(u_mid - 0.30, rel=1e-10)

        # 2. Failed step (-cflAbort) followed by domainChange starts anew (dtOld cleared).
        # Mass damping distinguishes a true fresh start from wrongly keeping state.
        ops.wipe()
        ops.model("basic", "-ndm", 1, "-ndf", 1)
        ops.node(1, 0.0)
        ops.node(2, 1.0)
        ops.fix(1, 1)
        ops.mass(2, 1.0)
        ops.uniaxialMaterial("Elastic", 1, 100.0)
        ops.element("truss", 1, 1, 2, 1.0, 1, "-rho", 2.0)
        ops.rayleigh(2.0, 0.0, 0.0, 0.0)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 1.0)
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system("Diagonal")
        ops.algorithm("Linear")
        ops.integrator("CentralDifferenceLadruno", "-cflAbort")
        ops.analysis("Transient", "-noWarnings")
        assert ops.analyze(5, 0.05) == 0
        # Trigger -cflAbort (-2) with dt = 0.5 > dt_cr
        assert ops.analyze(1, 0.5) < 0
        ops.domainChange()
        assert ops.analyze(5, 0.02) == 0
        u_after_fail = ops.nodeDisp(2, 1)

        # Reference: fresh analysis from same committed state at dt = 0.02
        ops.wipe()
        ops.model("basic", "-ndm", 1, "-ndf", 1)
        ops.node(1, 0.0)
        ops.node(2, 1.0)
        ops.fix(1, 1)
        ops.mass(2, 1.0)
        ops.uniaxialMaterial("Elastic", 1, 100.0)
        ops.element("truss", 1, 1, 2, 1.0, 1, "-rho", 2.0)
        ops.rayleigh(2.0, 0.0, 0.0, 0.0)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 1.0)
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system("Diagonal")
        ops.algorithm("Linear")
        ops.integrator("CentralDifferenceLadruno", "-cflAbort")
        ops.analysis("Transient", "-noWarnings")
        assert ops.analyze(5, 0.05) == 0
        ops.wipeAnalysis()
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system("Diagonal")
        ops.algorithm("Linear")
        ops.integrator("CentralDifferenceLadruno", "-cflAbort")
        ops.analysis("Transient", "-noWarnings")
        assert ops.analyze(5, 0.02) == 0
        assert u_after_fail == pytest.approx(ops.nodeDisp(2, 1), rel=1e-12, abs=1e-15)

        # 3. Adding a new free node mid-run (with mass damping and a load on node 3)
        # starts the whole model anew — must match wipeAnalysis() from the same state.
        def run_new_node(wipe_anal: bool) -> tuple[float, float]:
            ops.wipe()
            ops.model("basic", "-ndm", 1, "-ndf", 1)
            ops.node(1, 0.0)
            ops.node(2, 1.0)
            ops.fix(1, 1)
            ops.mass(2, 1.0)
            ops.uniaxialMaterial("Elastic", 1, 100.0)
            ops.element("truss", 1, 1, 2, 1.0, 1)
            ops.rayleigh(2.0, 0.0, 0.0, 0.0)
            ops.timeSeries("Constant", 1)
            ops.pattern("Plain", 1, 1)
            ops.load(2, 10.0)
            ops.constraints("Plain")
            ops.numberer("Plain")
            ops.system("Diagonal")
            ops.algorithm("Linear")
            ops.integrator("CentralDifferenceLadruno")
            ops.analysis("Transient", "-noWarnings")
            assert ops.analyze(10, 0.02) == 0
            # Add a new free node 3 with mass, spring to fixed node 1, and load
            ops.node(3, 2.0)
            ops.mass(3, 1.0)
            ops.element("truss", 2, 1, 3, 1.0, 1)
            ops.timeSeries("Constant", 2)
            ops.pattern("Plain", 2, 2)
            ops.load(3, 10.0)
            if wipe_anal:
                ops.wipeAnalysis()
                ops.constraints("Plain")
                ops.numberer("Plain")
                ops.system("Diagonal")
                ops.algorithm("Linear")
                ops.integrator("CentralDifferenceLadruno")
                ops.analysis("Transient", "-noWarnings")
            assert ops.analyze(5, 0.01) == 0
            return float(ops.nodeDisp(2, 1)), float(ops.nodeDisp(3, 1))

        u2_keep, u3_keep = run_new_node(False)
        u2_fresh, u3_fresh = run_new_node(True)
        assert abs(u3_keep) > 1.0e-5, "New node 3 must move under its load"
        assert u2_keep == pytest.approx(u2_fresh, rel=1e-12, abs=1e-15)
        assert u3_keep == pytest.approx(u3_fresh, rel=1e-12, abs=1e-15)

        # 4. Removing a fix mid-run frees a direction without stored leap-frog state ->
        # starts anew and matches wipeAnalysis() from the same committed state.
        def run_unfix(wipe_anal: bool) -> tuple[float, float]:
            ops.wipe()
            ops.model("basic", "-ndm", 2, "-ndf", 2)
            ops.node(1, 0.0, 0.0)
            ops.node(2, 1.0, 0.0)
            ops.fix(1, 1, 1)
            ops.fix(2, 0, 1)
            ops.mass(2, 1.0, 1.0)
            ops.uniaxialMaterial("Elastic", 1, 100.0)
            ops.element("truss", 1, 1, 2, 1.0, 1)
            ops.rayleigh(2.0, 0.0, 0.0, 0.0)
            ops.timeSeries("Constant", 1)
            ops.pattern("Plain", 1, 1)
            ops.load(2, 10.0, 5.0)
            ops.constraints("Plain")
            ops.numberer("Plain")
            ops.system("Diagonal")
            ops.algorithm("Linear")
            ops.integrator("CentralDifferenceLadruno")
            ops.analysis("Transient", "-noWarnings")
            assert ops.analyze(10, 0.02) == 0
            ops.remove("sp", 2, 2)
            if wipe_anal:
                ops.wipeAnalysis()
                ops.constraints("Plain")
                ops.numberer("Plain")
                ops.system("Diagonal")
                ops.algorithm("Linear")
                ops.integrator("CentralDifferenceLadruno")
                ops.analysis("Transient", "-noWarnings")
            assert ops.analyze(5, 0.01) == 0
            return float(ops.nodeDisp(2, 1)), float(ops.nodeDisp(2, 2))

        ux_k, uy_k = run_unfix(False)
        ux_f, uy_f = run_unfix(True)
        assert abs(uy_k) > 1.0e-5
        assert ux_k == pytest.approx(ux_f, rel=1e-12, abs=1e-15)
        assert uy_k == pytest.approx(uy_f, rel=1e-12, abs=1e-15)
    finally:
        ops.wipe()


def test_r1_a3_failed_ic_projection_does_not_corrupt_vhalf():
    """R1 (#1591): if enforceIC() fails in domainChanged() (e.g. LadrunoProjection
    refusing an inconsistent equalDOF tie), removing the tie and continuing must
    start cleanly instead of mistaking the seeded full-step velocity for Vhalf."""
    dt = 0.01

    def run_case(add_bad_tie: bool) -> tuple[np.ndarray, np.ndarray]:
        ops.wipe()
        ops.model("basic", "-ndm", 1, "-ndf", 1)
        ops.node(1, 0.0)
        ops.node(2, 1.0)
        ops.node(3, 2.0)
        ops.fix(1, 1)
        ops.mass(2, 1.0)
        ops.mass(3, 1.0)
        ops.uniaxialMaterial("Elastic", 1, 100.0)
        ops.element("truss", 1, 1, 2, 1.0, 1)
        ops.element("truss", 2, 1, 3, 1.0, 1)  # L=2 -> k=50 != 100
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 10.0)
        ops.load(3, 10.0)
        ops.constraints("LadrunoProjection")
        ops.numberer("Plain")
        ops.system("Diagonal")
        ops.algorithm("Linear")
        ops.integrator("CentralDifferenceLadruno")
        ops.analysis("Transient", "-noWarnings")
        assert ops.analyze(20, dt) == 0
        if add_bad_tie:
            ops.equalDOF(2, 3, 1)
            assert ops.analyze(1, dt) < 0, "Conflicting equalDOF must be refused"
            ops.remove("mp", 3)
        u2_hist = []
        u3_hist = []
        for _ in range(100):
            assert ops.analyze(1, dt) == 0
            u2_hist.append(ops.nodeDisp(2, 1))
            u3_hist.append(ops.nodeDisp(3, 1))
        return np.asarray(u2_hist, dtype=float), np.asarray(u3_hist, dtype=float)

    try:
        u2_ref, u3_ref = run_case(False)
        u2_rec, u3_rec = run_case(True)
        assert float(np.max(np.abs(u2_rec - u2_ref))) <= 1.0e-12, (
            f"u2 drifted after refused tie: max_diff={np.max(np.abs(u2_rec - u2_ref)):.3e}"
        )
        assert float(np.max(np.abs(u3_rec - u3_ref))) <= 1.0e-12, (
            f"u3 drifted after refused tie: max_diff={np.max(np.abs(u3_rec - u3_ref)):.3e}"
        )
    finally:
        ops.wipe()


def test_r1_g1_initialize_after_refused_step_or_reset_does_not_arm_preservation():
    """R1 (#1591): `initialize` calls commit() with no step taken (firstStep is true).
    It must NOT set dtOld or hasLastCommitted, so after a refused step (-cflAbort)
    or `reset` + new node, `initialize` followed by `domainChange` starts anew
    instead of keeping full-step velocity as Vhalf."""
    def run_case(case: str, how: str) -> np.ndarray:
        ops.wipe()
        ops.model("basic", "-ndm", 1, "-ndf", 1)
        for i in range(1, 5):
            ops.node(i, float(i))
            ops.mass(i, 1.0)
        ops.fix(1, 1)
        ops.uniaxialMaterial("Elastic", 1, 100.0)
        for i in range(1, 4):
            ops.element("truss", i, i, i + 1, 1.0, 1, "-rho", 1.0)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(4, 1.0)
        ops.constraints("Plain")
        ops.numberer("RCM")
        ops.system("Diagonal")
        ops.algorithm("Linear")
        ops.integrator("CentralDifferenceLadruno", "-cflAbort")
        ops.analysis("Transient", "-noWarnings")
        assert ops.analyze(20, 0.03) == 0
        if case == "refused":
            assert ops.analyze(1, 0.5) < 0
            if how == "initialize":
                ops.initialize()
            ops.domainChange()
        else:
            ops.reset()
            ops.node(5, 5.0)
            ops.mass(5, 1.0)
            ops.element("truss", 4, 4, 5, 1.0, 1, "-rho", 1.0)
            if how == "initialize":
                ops.initialize()
            ops.domainChange()
        if how == "fresh":
            ops.integrator("CentralDifferenceLadruno")
        assert ops.analyze(20, 0.03) == 0
        return np.array([ops.nodeDisp(i, 1) for i in ops.getNodeTags()], dtype=float)

    try:
        for case in ("refused", "reset+node"):
            u_init = run_case(case, "initialize")
            u_fresh = run_case(case, "fresh")
            scale = float(np.max(np.abs(u_fresh)))
            assert scale > 1.0e-5
            rel_err = float(np.max(np.abs(u_init - u_fresh))) / scale
            assert rel_err <= 1.0e-12, f"initialize ({case}): initialize vs fresh rel_err={rel_err:.3e}"
    finally:
        ops.wipe()


def test_r1_b2_verbose_cfl_warning_after_kept_change():
    """R1 (#1591): stability warning rules after model changes:
    1. Without a dt_cr option (no options, or -verbose alone): 0 'expect INSTABILITY'
       lines even when dt > dt_cr and empty domainChanges run.
    2. With -cfl alone: prints exactly 1 warning when a stiffer element drops
       dt_cr below dt, and 0 extra warnings on 3 subsequent empty domainChanges
       at the same limit.
    3. With -cfl -verbose (and -recompute 500 -verbose): prints a warning after
       a stiffer element (including when a refused step dt < 0 lies in between),
       and with -cfl -verbose prints 3 more warnings on 3 subsequent empty
       domainChanges (4 total)."""
    # 1. No -cfl (no option or -verbose alone) -> 0 instability lines
    for opts in ("", "'-verbose'"):
        sep = f", {opts}" if opts else ""
        code = f"""
ops.wipe()
ops.model('basic', '-ndm', 1, '-ndf', 1)
for i in range(1, 6): ops.node(i, float(i))
ops.fix(1, 1); ops.uniaxialMaterial('Elastic', 1, 400.0)
for i in range(1, 5): ops.element('truss', i, i, i + 1, 1.0, 1, '-rho', 1.0)
ops.mass(3, 50.0)
ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1); ops.load(5, 1.0)
ops.constraints('Plain'); ops.numberer('RCM'); ops.system('Diagonal')
ops.algorithm('Linear')
ops.integrator('CentralDifferenceLadruno'{sep})
ops.analysis('Transient', '-noWarnings')
assert ops.analyze(3, 0.08) == 0
for _ in range(5):
    ops.domainChange()
    assert ops.analyze(3, 0.08) == 0
"""
        res = _run_py_sub(code)
        assert res.returncode == 0, res.stderr
        assert "expect INSTABILITY" not in res.stderr, (
            f"Unexpected instability warning without -cfl ({opts}):\n{res.stderr}"
        )

    # 2. -cfl alone: 1 warning when stiffer element arrives, 0 extra on 3 empty changes
    code_cfl = """
ops.wipe()
ops.model('basic', '-ndm', 1, '-ndf', 1)
ops.node(1, 0.0); ops.node(2, 1.0)
ops.fix(1, 1); ops.mass(2, 1.0)
ops.uniaxialMaterial('Elastic', 1, 1600.0)
ops.uniaxialMaterial('Elastic', 2, 70000.0)
ops.element('truss', 1, 1, 2, 1.0, 1, '-rho', 2.0)
ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('Diagonal')
ops.algorithm('Linear')
ops.integrator('CentralDifferenceLadruno', '-cfl')
ops.analysis('Transient', '-noWarnings')
assert ops.analyze(10, 0.03) == 0
ops.element('truss', 2, 1, 2, 1.0, 2, '-rho', 2.0)
assert ops.analyze(1, 0.03) == 0
for _ in range(3):
    ops.domainChange()
    assert ops.analyze(1, 0.03) == 0
"""
    res_cfl = _run_py_sub(code_cfl)
    assert res_cfl.returncode == 0, res_cfl.stderr
    n_warn = res_cfl.stderr.count("exceeds the central-difference stability limit")
    assert n_warn == 1, f"-cfl alone expected exactly 1 warning, got {n_warn}:\n{res_cfl.stderr}"

    # 3. -cfl -verbose (and -recompute 500 -verbose), including with a refused step between
    #    and 3 subsequent empty changes (3 extra warnings with -cfl -verbose -> 4 total).
    for extra, refused_between, empty_changes, want_warns in (
        ("'-cfl', '-verbose'", False, 3, 4),
        ("'-cfl', '-verbose'", True, 0, 1),
        ("'-recompute', 500, '-verbose'", False, 0, 1),
    ):
        refuse_line = "assert ops.analyze(1, -0.03) < 0\n" if refused_between else ""
        empty_block = (
            f"for _ in range({empty_changes}):\n"
            "    ops.domainChange()\n"
            "    assert ops.analyze(1, 0.03) == 0\n"
            if empty_changes
            else ""
        )
        code = f"""
ops.wipe()
ops.model('basic', '-ndm', 1, '-ndf', 1)
ops.node(1, 0.0); ops.node(2, 1.0)
ops.fix(1, 1); ops.mass(2, 1.0)
ops.uniaxialMaterial('Elastic', 1, 1600.0)
ops.uniaxialMaterial('Elastic', 2, 70000.0)
ops.element('truss', 1, 1, 2, 1.0, 1, '-rho', 2.0)
ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('Diagonal')
ops.algorithm('Linear')
ops.integrator('CentralDifferenceLadruno', {extra})
ops.analysis('Transient', '-noWarnings')
assert ops.analyze(40, 0.03) == 0
ops.element('truss', 2, 1, 2, 1.0, 2, '-rho', 2.0)
{refuse_line}assert ops.analyze(1, 0.03) == 0
{empty_block}"""
        res = _run_py_sub(code)
        assert res.returncode == 0, res.stderr
        got_warns = res.stderr.count("exceeds the central-difference stability limit")
        assert got_warns == want_warns, (
            f"Expected {want_warns} -verbose CFL warning(s) ({extra}, refused={refused_between}, "
            f"empty={empty_changes}), got {got_warns}:\n{res.stderr}"
        )


# ci-coverage: local-only -- needs OpenSeesMP and mpiexec
@pytest.mark.skipif(
    MP_EXE is None or MPIEXEC is None,
    reason="OpenSeesMP or mpiexec not found",
)
def test_r1_b1_parallel_soe_starts_anew_without_hanging(tmp_path):
    """R1 (#1591): with a parallel LinearSOE (system Mumps on 2 ranks) and uneven
    ghost nodes across ranks, an empty domainChange starts all ranks anew
    instead of letting one rank keep state while another runs the starter
    (which hung the parallel solve). Uses a Windows Job Object (or POSIX process
    group) so a hang never leaves orphaned OpenSeesMP ranks running."""
    deck = tmp_path / "mp2_ghost.tcl"
    deck.write_text(
        """
set np [getNP]; set pid [getPID]
model BasicBuilder -ndm 1 -ndf 1
set lo 1; set hi 5; set elo 1; set ehi 4
if {$np == 2} {
    if {$pid == 0} { set ehi 2 } else { set lo 3; set elo 3 }
}
for {set i $lo} {$i <= $hi} {incr i} { node $i [expr {$i - 1.0}] }
if {$lo == 1} { fix 1 1 }
if {$hi == 5} { fix 5 1 }
foreach n {2 3 4} {
    set c 0
    if {$np == 1} { set c 1.0 } elseif {$n >= $lo && $n <= $hi} {
        if {$n == 2} { set c 1.0 } else { set c 0.5 }
    }
    if {$c > 0} { mass $n $c }
}
uniaxialMaterial Elastic 1 100.0
for {set i $elo} {$i <= $ehi} {incr i} { element truss $i $i [expr {$i + 1}] 1.0 1 }
rayleigh 0.5 0.0 0.0 0.0
timeSeries Constant 1
pattern Plain 1 1 {
    if {$lo == 1} { load 2 10.0 }
    if {$lo == 3 || $np == 1} { load 4 -3.0 }
}
constraints Plain
numberer ParallelPlain
system Mumps
algorithm Linear
integrator CentralDifferenceLadruno
analysis Transient
analyze 20 0.01
domainChange
set rc [analyze 20 0.01]
if {$pid == 0} {
    puts "MP_RES $pid $rc [format %.17g [nodeDisp 2 1]]"
} else {
    puts "MP_RES $pid $rc [format %.17g [nodeDisp 4 1]]"
}
flush stdout
barrier
wipe
exit
""",
        encoding="utf-8",
    )
    mp_env = _tcl_env(MP_EXE)
    mp_env["PATH"] = str(MPIEXEC.parent) + os.pathsep + mp_env.get("PATH", "")
    log_path = tmp_path / "mp2_ghost.log"
    rc, timed_out, out = _run_in_job(
        [str(MPIEXEC), "-n", "2", str(MP_EXE), str(deck)],
        env=mp_env,
        log_path=log_path,
        timeout=30,
    )
    if timed_out:
        pytest.fail(f"OpenSeesMP hung (>30s) on empty domainChange:\n{out}")
    assert rc == 0, f"OpenSeesMP failed (rc={rc}):\n{out}"
    lines = [ln.strip() for ln in out.splitlines() if ln.strip().startswith("MP_RES ")]
    assert len(lines) == 2, f"Expected 2 rank reports, got:\n{out}"
    by_rank = {}
    for ln in lines:
        parts = ln.split()
        by_rank[int(parts[1])] = (int(parts[2]), float(parts[3]))
    assert by_rank[0][0] == 0 and by_rank[1][0] == 0, f"Rank failed: {by_rank}"
    assert by_rank[0][1] == pytest.approx(0.068624020826193302, rel=1e-10, abs=1e-12)


# ---------------------------------------------------------------------------
# Test 4 (R2): reset and InitialStateAnalysis off (Python & Tcl)
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("name,args,is_imp,n_steps,dt", [
    ("CentralDifferenceLadruno", (), False, 150, 2.0e-6),
    ("CentralDifferenceSMS", (4.0e-6,), False, 100, 4.0e-6),
    ("ExplicitBathe", (), False, 150, 2.0e-6),
    ("HHT", (0.9,), True, 40, 4.0e-5),
    ("GeneralizedAlpha", (1.0, 0.9), True, 40, 4.0e-5),
    ("WilsonTheta", (1.4,), True, 40, 4.0e-5),
    ("Newmark", (0.5, 0.25), True, 40, 4.0e-5),
    ("LadrunoHHT", (0.9,), True, 40, 4.0e-5),
])
def test_r2_reset_repeats_same_digits_for_repaired_transient_integrators(name, args, is_imp, n_steps, dt):
    """R2: ops.reset() followed by the same transient run reproduces the first run."""
    try:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 1.0, 0.0)
        ops.fix(1, 1, 1)
        ops.fix(2, 0, 1)
        ops.mass(2, 1.0, 1.0)
        ops.uniaxialMaterial("Elastic", 1, 1.0e7)
        ops.element("truss", 1, 1, 2, 1.0, 1)
        ops.rayleigh(50.0, 0.0, 0.0, 0.0)
        ops.timeSeries("Linear", 1, "-factor", 1.0e5)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 1.0, 0.0)
        ops.constraints("Plain")
        ops.numberer("Plain")
        if is_imp:
            ops.system("FullGeneral")
            ops.test("NormUnbalance", 1.0e-10, 25)
            ops.algorithm("Newton")
        else:
            ops.system("Diagonal")
            ops.algorithm("Linear")
        ops.integrator(name, *args)
        ops.analysis("Transient", "-noWarnings")

        assert ops.analyze(n_steps, dt) == 0
        u1 = ops.nodeDisp(2, 1)
        v1 = ops.nodeVel(2, 1)
        assert abs(u1) > 1.0e-10

        ops.reset()
        ops.setTime(0.0)
        assert ops.analyze(n_steps, dt) == 0
        u2 = ops.nodeDisp(2, 1)
        v2 = ops.nodeVel(2, 1)
        assert u2 == pytest.approx(u1, rel=1e-12, abs=1e-15), f"{name}: u2={u2} != u1={u1}"
        assert v2 == pytest.approx(v1, rel=1e-12, abs=1e-15), f"{name}: v2={v2} != v1={v1}"
    finally:
        ops.wipe()


@pytest.mark.parametrize("name,args,algo,base_u1,base_u2", [
    ("TRBDF2", (), "Newton", 0.0021865794837960784, 0.0028860054184841285),
    ("TRBDF3", (), "Newton", 0.0022247984623628312, 0.0029041367941218064),
    ("BackwardEuler", (), "Newton", 0.0022014640418846353, 0.0031069819870765446),
    ("Houbolt", (), "Newton", 0.0022100183143239924, 0.0031434223406512194),
    ("HHT_TP", (0.9,), "Newton", 0.0021852783877325515, 0.0029326272996291966),
    ("HHTGeneralized_TP", (0.9,), "Newton", 0.002183841595834558, 0.002910747989741981),
    ("AlphaOS_TP", (0.9,), "Linear", 0.00218527838773255, 0.002932627299629196),
    ("AlphaOSGeneralized_TP", (0.9,), "Linear", 0.0021838415958345585, 0.002910747989741981),
    ("HHTGeneralizedExplicit_TP", (0.9, 0.9), "Linear", 0.0021718337389453114, 0.002739336263217693),
    ("HHTHSIncrReduct_TP", (0.9, 0.8), "Newton", 0.002183841595834179, 0.002910747989741509),
    ("HHTHSIncrLimit_TP", (0.9, 1.0e-3), "Newton", 0.002183841595834558, 0.002910747989741981),
    ("HHTHSFixedNumIter_TP", (0.9,), "Linear", 0.0016343471552812468, 0.00462722661969624),
])
def test_r2_reset_warns_and_does_not_announce_for_multistep_integrators(
    name, args, algo, base_u1, base_u2
):
    """R2 (#1592): the twelve Python-reachable Group-2 integrators (out of
    thirteen, with ParkLMS3 unreachable from Python) do not announce a domain
    change on reset, print the one-line warning naming `reset`, match stored
    base digits over 25 steps (not a multiple of 2 or 3), and differ from a
    domainChange() control."""
    args_repr = repr(args)
    code = f"""
def run_once(announce_dc):
    ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
    ops.node(1, 0.0, 0.0); ops.node(2, 1.0, 0.0)
    ops.fix(1, 1, 1); ops.fix(2, 0, 1); ops.mass(2, 1.0, 1.0)
    ops.uniaxialMaterial('Elastic', 1, 1.0e5); ops.element('truss', 1, 1, 2, 1.0, 1)
    ops.timeSeries('Linear', 1, '-factor', 1.0e4); ops.pattern('Plain', 1, 1); ops.load(2, 1.0, 0.0)
    ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
    ops.test('NormUnbalance', 1.0e-10, 50); ops.algorithm('{algo}')
    ops.integrator('{name}', *{args_repr}); ops.analysis('Transient', '-noWarnings')
    assert ops.analyze(25, 1.0e-3) == 0
    u1 = ops.nodeDisp(2, 1)
    ops.reset()
    ops.setTime(0.0)
    if announce_dc:
        ops.domainChange()
    assert ops.analyze(25, 1.0e-3) == 0
    u2 = ops.nodeDisp(2, 1)
    return u1, u2

u1, u2 = run_once(False)
_, u2_dc = run_once(True)
print('RES', json.dumps({{'u1': u1, 'u2': u2, 'u2_dc': u2_dc}}))
"""
    res = _run_py_sub(code)
    assert res.returncode == 0, res.stderr
    assert "WARNING reset: integrator remembers older steps; build the analysis again after reset" in res.stderr, (
        f"{name} did not print exact reset rebuild warning:\n{res.stderr}"
    )
    data = json.loads(res.stdout.split("RES ", 1)[1])
    assert data["u1"] == pytest.approx(base_u1, rel=1e-12, abs=1e-15)
    assert data["u2"] == pytest.approx(base_u2, rel=1e-12, abs=1e-15), (
        f"{name}: u2={data['u2']} != base {base_u2}"
    )
    assert abs(data["u2_dc"] - data["u2"]) > 1.0e-5 * abs(data["u1"]), (
        f"{name}: domainChange control did not differ (u2={data['u2']}, u2_dc={data['u2_dc']})"
    )


def test_r2_g3_hht_explicit_tp_warns_and_announces(tmp_path):
    """R2/R3 (#1592, #1540): HHTExplicit_TP is mostly repaired by the announced change but
    not completely, so reset and InitialStateAnalysis off both announce the change
    AND print the rebuild warning, and kept-analysis restore prints the warning."""
    db_path = str(tmp_path / "g3_hht_exp_tp")
    code = f"""
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.node(1, 0.0, 0.0); ops.node(2, 1.0, 0.0)
ops.fix(1, 1, 1); ops.fix(2, 0, 1); ops.mass(2, 1.0, 1.0)
ops.uniaxialMaterial('Elastic', 1, 1.0e5); ops.element('truss', 1, 1, 2, 1.0, 1)
ops.timeSeries('Linear', 1, '-factor', 1.0e4); ops.pattern('Plain', 1, 1); ops.load(2, 1.0, 0.0)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
ops.test('NormUnbalance', 1.0e-10, 25); ops.algorithm('Linear')
ops.integrator('HHTExplicit_TP', 0.9); ops.analysis('Transient', '-noWarnings')
assert ops.analyze(25, 1.0e-3) == 0
u1 = ops.nodeDisp(2, 1)
ops.database('File', r'{db_path}'); ops.save(1)
ops.reset(); ops.setTime(0.0)
assert ops.analyze(25, 1.0e-3) == 0
u2 = ops.nodeDisp(2, 1)
ops.InitialStateAnalysis('on')
assert ops.analyze(5, 1.0e-3) == 0
ops.InitialStateAnalysis('off')
ops.restore(1)
ops.wipe()
print('HHT_EXP_TP', json.dumps({{'u1': u1, 'u2': u2}}))
"""
    res = _run_py_sub(code)
    assert res.returncode == 0, res.stderr
    assert "WARNING reset: integrator remembers older steps; build the analysis again after reset" in res.stderr
    assert (
        "WARNING InitialStateAnalysis off: integrator remembers older steps; "
        "build the analysis again after InitialStateAnalysis off"
    ) in res.stderr
    assert "WARNING restore: integrator remembers older steps; build the analysis again after restore" in res.stderr
    data = json.loads(res.stdout.split("HHT_EXP_TP ", 1)[1])
    # Must match the announced-change result (~u1), NOT base no-change (~0.002864)
    assert data["u2"] == pytest.approx(data["u1"], rel=1e-12, abs=1e-15)


def test_r2_group1_noop_static_guard_and_isa_command_name(tmp_path):
    """R2 (#1592):
    1. Group-1 integrators (Newmark, LadrunoHHT, LadrunoGeneralizedAlpha,
       KRAlphaExplicit) announce no domainChange on reset (MPCO stays at 1 stage)
       and print no warning.
    2. Switching to Static analysis after Houbolt without wipeAnalysis does NOT
       trigger the transient warning on reset.
    3. InitialStateAnalysis off with Houbolt names 'InitialStateAnalysis off'
       in its warning (not 'reset')."""
    mpco_prefix = str(tmp_path / "grp1_newmark")
    code = f"""
import h5py
for name, args, algo, sys_name in (
    ('Newmark', (0.5, 0.25), 'Newton', 'FullGeneral'),
    ('LadrunoHHT', (0.9,), 'Newton', 'FullGeneral'),
    ('LadrunoGeneralizedAlpha', (1.0, 0.9), 'Newton', 'FullGeneral'),
    ('KRAlphaExplicit', (0.9,), 'Linear', 'FullGeneral'),
):
    ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
    ops.node(1, 0.0, 0.0); ops.node(2, 1.0, 0.0)
    ops.fix(1, 1, 1); ops.fix(2, 0, 1); ops.mass(2, 1.0, 1.0)
    ops.uniaxialMaterial('Elastic', 1, 1.0e5); ops.element('truss', 1, 1, 2, 1.0, 1)
    ops.timeSeries('Linear', 1, '-factor', 1.0e4); ops.pattern('Plain', 1, 1); ops.load(2, 1.0, 0.0)
    ops.constraints('Plain'); ops.numberer('Plain'); ops.system(sys_name)
    ops.test('NormUnbalance', 1.0e-10, 25); ops.algorithm(algo)
    ops.integrator(name, *args); ops.analysis('Transient', '-noWarnings')
    if name == 'Newmark':
        ops.recorder('mpco', r'{mpco_prefix}', '-N', 'displacement')
    assert ops.analyze(10, 1.0e-3) == 0
    u1 = ops.nodeDisp(2, 1)
    ops.reset(); ops.setTime(0.0)
    assert ops.analyze(10, 1.0e-3) == 0
    u2 = ops.nodeDisp(2, 1)
    assert abs(u2 - u1) <= 1e-12 * max(abs(u1), 1.0), (name, u1, u2)
    ops.remove('recorders')

# Static analysis after Houbolt without wipeAnalysis: reset must NOT warn
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.node(1, 0.0, 0.0); ops.node(2, 1.0, 0.0)
ops.fix(1, 1, 1); ops.fix(2, 0, 1); ops.mass(2, 1.0, 1.0)
ops.uniaxialMaterial('Elastic', 1, 1.0e5); ops.element('truss', 1, 1, 2, 1.0, 1)
ops.timeSeries('Linear', 1, '-factor', 1.0e4); ops.pattern('Plain', 1, 1); ops.load(2, 1.0, 0.0)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
ops.test('NormUnbalance', 1.0e-10, 25); ops.algorithm('Newton')
ops.integrator('Houbolt'); ops.analysis('Transient', '-noWarnings')
assert ops.analyze(5, 1.0e-3) == 0
ops.integrator('LoadControl', 0.1); ops.analysis('Static')
ops.reset(); ops.setTime(0.0)
assert ops.analyze(5) == 0
ops.wipe()
"""
    res = _run_py_sub(code)
    assert res.returncode == 0, res.stderr
    assert "integrator remembers older steps" not in res.stderr, (
        f"Unexpected warning on Group-1 / Static reset:\n{res.stderr}"
    )
    mpco_file = Path(mpco_prefix + ".mpco")
    assert mpco_file.exists(), "MPCO file was not created"
    with h5py.File(mpco_file, "r") as hf:
        stages = [k for k in hf.keys() if k.startswith("MODEL_STAGE")]
    assert len(stages) == 1, f"Newmark reset opened extra MPCO stage: {stages}"

    # InitialStateAnalysis off with Houbolt must name 'InitialStateAnalysis off'
    code_isa = """
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.node(1, 0.0, 0.0); ops.node(2, 1.0, 0.0)
ops.fix(1, 1, 1); ops.fix(2, 0, 1); ops.mass(2, 1.0, 1.0)
ops.uniaxialMaterial('Elastic', 1, 1.0e5); ops.element('truss', 1, 1, 2, 1.0, 1)
ops.timeSeries('Linear', 1, '-factor', 1.0e4); ops.pattern('Plain', 1, 1); ops.load(2, 1.0, 0.0)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
ops.test('NormUnbalance', 1.0e-10, 25); ops.algorithm('Newton')
ops.integrator('Houbolt'); ops.analysis('Transient', '-noWarnings')
ops.InitialStateAnalysis('on')
assert ops.analyze(5, 1.0e-3) == 0
ops.InitialStateAnalysis('off')
ops.wipe()
"""
    res_isa = _run_py_sub(code_isa)
    assert res_isa.returncode == 0, res_isa.stderr
    expected = (
        "WARNING InitialStateAnalysis off: integrator remembers older steps; "
        "build the analysis again after InitialStateAnalysis off"
    )
    assert expected in res_isa.stderr, f"Wrong ISA warning:\n{res_isa.stderr}"


@pytest.mark.parametrize("algo_name,algo_args", [
    ("ModifiedNewton", ("-factorOnce",)),
    ("ExpressNewton", (2, 1.0, "-factorOnce")),
])
def test_r2_b4_modified_and_express_newton_factor_once_after_reset_and_restore(
    tmp_path, algo_name, algo_args
):
    """R2/R3 (#1592, #1540): ModifiedNewton -factorOnce and ExpressNewton -factorOnce reset
    factorOnce (2 -> 1) in domainChanged(), so reset (with HHT) and in-place
    restore (with Newmark) do not fail with a singular unformed matrix."""
    db_path = str(tmp_path / f"b4_{algo_name}")
    try:
        # 1. reset with HHT (announces domainChange)
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 1.0, 0.0)
        ops.fix(1, 1, 1)
        ops.fix(2, 0, 1)
        ops.mass(2, 1.0, 1.0)
        ops.uniaxialMaterial("Elastic", 1, 1.0e5)
        ops.element("truss", 1, 1, 2, 1.0, 1)
        ops.timeSeries("Linear", 1, "-factor", 1.0e4)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 1.0, 0.0)
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.test("NormDispIncr", 1.0e-12, 20)
        ops.algorithm(algo_name, *algo_args)
        ops.integrator("HHT", 0.9)
        ops.analysis("Transient", "-noWarnings")
        for _ in range(30):
            assert ops.analyze(1, 1.0e-3) == 0
        u1 = ops.nodeDisp(2, 1)
        ops.reset()
        ops.setTime(0.0)
        for _ in range(30):
            assert ops.analyze(1, 1.0e-3) == 0
        assert ops.nodeDisp(2, 1) == pytest.approx(u1, rel=1e-12, abs=1e-15)

        # 2. restore with kept Newmark analysis (announces domainChange via R3)
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 1.0, 0.0)
        ops.fix(1, 1, 1)
        ops.fix(2, 0, 1)
        ops.mass(2, 1.0, 1.0)
        ops.uniaxialMaterial("Elastic", 1, 1.0e5)
        ops.element("truss", 1, 1, 2, 1.0, 1)
        ops.timeSeries("Linear", 1, "-factor", 1.0e4)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 1.0, 0.0)
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.test("NormDispIncr", 1.0e-12, 20)
        ops.algorithm(algo_name, *algo_args)
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient", "-noWarnings")
        assert ops.analyze(10, 1.0e-3) == 0
        ops.database("File", db_path)
        ops.save(1)
        for _ in range(20):
            assert ops.analyze(1, 1.0e-3) == 0
        u_ref = ops.nodeDisp(2, 1)
        ops.restore(1)
        for _ in range(20):
            assert ops.analyze(1, 1.0e-3) == 0
        assert ops.nodeDisp(2, 1) == pytest.approx(u_ref, rel=1e-12, abs=1e-15)
    finally:
        ops.wipe()


@pytest.mark.parametrize("name,args,algo", [
    ("Newmark", (0.5, 0.25), "Newton"),
    ("LadrunoHHT", (0.9,), "Newton"),
    ("LadrunoGeneralizedAlpha", (1.0, 0.9), "Newton"),
    ("KRAlphaExplicit", (0.9,), "Linear"),
])
def test_r2_e2_initial_state_analysis_off_group1_python(name, args, algo):
    """R2 (#1592): InitialStateAnalysis off does not call integrator->revertToStart(),
    so the four Group-1 integrators (Newmark, LadrunoHHT, LadrunoGeneralizedAlpha,
    KRAlphaExplicit) must receive domainChange() and repeat the exact digits."""
    try:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 1.0, 0.0)
        ops.node(3, 2.0, 0.0)
        ops.fix(1, 1, 1)
        ops.fix(2, 0, 1)
        ops.fix(3, 0, 1)
        ops.mass(2, 1.0, 1.0)
        ops.mass(3, 1.0, 1.0)
        ops.uniaxialMaterial("Elastic", 1, 1.0e5)
        ops.element("truss", 1, 1, 2, 1.0, 1)
        ops.element("truss", 2, 2, 3, 1.0, 1)
        ops.rayleigh(5.0, 0.0, 0.0, 0.0)
        ops.timeSeries("Linear", 1, "-factor", 1.0e4)
        ops.pattern("Plain", 1, 1)
        ops.load(3, 1.0, 0.0)
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.test("NormUnbalance", 1.0e-10, 25)
        ops.algorithm(algo)
        ops.integrator(name, *args)
        ops.analysis("Transient", "-noWarnings")
        ops.InitialStateAnalysis("on")
        assert ops.analyze(25, 1.0e-3) == 0
        u1 = (ops.nodeDisp(2, 1), ops.nodeDisp(3, 1))
        assert abs(u1[1]) > 1.0e-6
        ops.InitialStateAnalysis("off")
        ops.setTime(0.0)
        assert ops.analyze(25, 1.0e-3) == 0
        u2 = (ops.nodeDisp(2, 1), ops.nodeDisp(3, 1))
        assert u2[0] == pytest.approx(u1[0], rel=1e-12, abs=1e-15), f"{name}: node 2 {u2[0]} != {u1[0]}"
        assert u2[1] == pytest.approx(u1[1], rel=1e-12, abs=1e-15), f"{name}: node 3 {u2[1]} != {u1[1]}"
    finally:
        ops.wipe()


@pytest.mark.skipif(
    TCL_EXE is None,
    reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)",
)
def test_r2_e2_initial_state_analysis_off_group1_tcl(tmp_path):
    """R2 (#1592, Tcl): InitialStateAnalysis off reproduces exact digits for all
    four Group-1 integrators (Newmark, LadrunoHHT, LadrunoGeneralizedAlpha,
    KRAlphaExplicit) in classic Tcl."""
    tcl_script = """
proc run_isa_case {label integ_cmd algo_cmd} {
    wipe
    model basic -ndm 2 -ndf 2
    node 1 0.0 0.0
    node 2 1.0 0.0
    node 3 2.0 0.0
    fix 1 1 1
    fix 2 0 1
    fix 3 0 1
    mass 2 1.0 1.0
    mass 3 1.0 1.0
    uniaxialMaterial Elastic 1 1.0e5
    element truss 1 1 2 1.0 1
    element truss 2 2 3 1.0 1
    rayleigh 5.0 0.0 0.0 0.0
    timeSeries Linear 1 -factor 1.0e4
    pattern Plain 1 1 { load 3 1.0 0.0 }
    constraints Plain
    numberer Plain
    system FullGeneral
    test NormUnbalance 1.0e-10 25
    eval $algo_cmd
    eval $integ_cmd
    analysis Transient -noWarnings
    InitialStateAnalysis on
    analyze 25 1.0e-3
    set u1 [nodeDisp 3 1]
    InitialStateAnalysis off
    setTime 0.0
    analyze 25 1.0e-3
    set u2 [nodeDisp 3 1]
    puts "E2_TCL $label [format %.17g $u1] [format %.17g $u2]"
}

run_isa_case Newmark {integrator Newmark 0.5 0.25} {algorithm Newton}
run_isa_case LadrunoHHT {integrator LadrunoHHT 0.9} {algorithm Newton}
run_isa_case LadrunoGeneralizedAlpha {integrator LadrunoGeneralizedAlpha 1.0 0.9} {algorithm Newton}
run_isa_case KRAlphaExplicit {integrator KRAlphaExplicit 0.9} {algorithm Linear}
wipe
exit
"""
    tcl_file = tmp_path / "r2_e2_group1_isa.tcl"
    tcl_file.write_text(tcl_script, encoding="utf-8")
    proc = subprocess.run(
        [str(TCL_EXE), str(tcl_file)],
        capture_output=True,
        text=True,
        env=_tcl_env(TCL_EXE),
        stdin=subprocess.DEVNULL,
        timeout=60,
    )
    out = proc.stdout + "\n" + proc.stderr
    assert proc.returncode == 0, f"Tcl ISA-off check failed:\n{out}"
    seen = {}
    for ln in out.splitlines():
        if ln.strip().startswith("E2_TCL "):
            _, lbl, s1, s2 = ln.strip().split()
            seen[lbl] = (float(s1), float(s2))
    assert set(seen.keys()) == {
        "Newmark",
        "LadrunoHHT",
        "LadrunoGeneralizedAlpha",
        "KRAlphaExplicit",
    }, f"Missing ISA-off Tcl results:\n{out}"
    for lbl, (u1, u2) in seen.items():
        assert abs(u1) > 1.0e-6
        assert u2 == pytest.approx(u1, rel=1e-12, abs=1e-15), f"Tcl {lbl}: u2={u2} != u1={u1}"


def test_r2_initial_state_analysis_off_python():
    """R2: InitialStateAnalysis off (Python) announces a change for transient
    integrators in Group 3 (CentralDifferenceLadruno)."""
    try:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 1.0, 0.0)
        ops.fix(1, 1, 1)
        ops.fix(2, 0, 1)
        ops.mass(2, 1.0, 1.0)
        ops.uniaxialMaterial("Elastic", 1, 1.0e7)
        ops.element("truss", 1, 1, 2, 1.0, 1)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 1.0e3, 0.0)
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system("Diagonal")
        ops.algorithm("Linear")
        ops.integrator("CentralDifferenceLadruno")
        ops.analysis("Transient", "-noWarnings")
        ops.InitialStateAnalysis("on")
        assert ops.analyze(50, 2.0e-5) == 0
        u1 = ops.nodeDisp(2, 1)
        ops.InitialStateAnalysis("off")
        ops.setTime(0.0)
        assert ops.analyze(50, 2.0e-5) == 0
        u2 = ops.nodeDisp(2, 1)
        assert u2 == pytest.approx(u1, rel=1e-12, abs=1e-15)
    finally:
        ops.wipe()


@pytest.mark.skipif(
    TCL_EXE is None,
    reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)",
)
def test_r2_tcl_reset_isa_and_restore_warnings(tmp_path):
    """R2/R3 (#1592, #1540): Tcl reset, InitialStateAnalysis off, and kept-analysis
    restore warnings for Group-2 integrators."""
    db_tcl = str((tmp_path / "tcl_b5_db").as_posix())
    tcl_script = f"""
model basic -ndm 2 -ndf 2
node 1 0.0 0.0
node 2 1.0 0.0
fix 1 1 1
fix 2 0 1
mass 2 1.0 1.0
uniaxialMaterial Elastic 1 1.0e7
element truss 1 1 2 1.0 1
rayleigh 50.0 0.0 0.0 0.0
timeSeries Linear 1 -factor 1.0e5
pattern Plain 1 1 {{ load 2 1.0 0.0 }}
constraints Plain
numberer Plain
system Diagonal
algorithm Linear
integrator CentralDifferenceLadruno
analysis Transient -noWarnings
analyze 100 2.0e-6
set u1 [nodeDisp 2 1]
reset
setTime 0.0
analyze 100 2.0e-6
set u2 [nodeDisp 2 1]
InitialStateAnalysis on
reset
setTime 0.0
analyze 100 2.0e-6
InitialStateAnalysis off
setTime 0.0
analyze 100 2.0e-6
set u3 [nodeDisp 2 1]
puts "TCL_RES $u1 $u2 $u3"
wipe

model basic -ndm 2 -ndf 2
node 1 0.0 0.0
node 2 1.0 0.0
fix 1 1 1
fix 2 0 1
mass 2 1.0 1.0
uniaxialMaterial Elastic 1 1.0e5
element truss 1 1 2 1.0 1
timeSeries Linear 1 -factor 1.0e4
pattern Plain 1 1 {{ load 2 1.0 0.0 }}
constraints Plain
numberer Plain
system FullGeneral
test NormUnbalance 1.0e-10 25
algorithm Newton
integrator Houbolt
analysis Transient -noWarnings
analyze 5 1.0e-3
database File "{db_tcl}"
save 1
analyze 5 1.0e-3
restore 1
reset
InitialStateAnalysis on
analyze 2 1.0e-3
InitialStateAnalysis off
wipe
"""
    tcl_file = tmp_path / "r2_reset_isa_restore.tcl"
    tcl_file.write_text(tcl_script, encoding="utf-8")
    proc = subprocess.run(
        [str(TCL_EXE), str(tcl_file)],
        capture_output=True,
        text=True,
        env=_tcl_env(TCL_EXE),
        stdin=subprocess.DEVNULL,
        timeout=60,
    )
    assert proc.returncode == 0, f"Tcl failed:\n{proc.stdout}\n{proc.stderr}"
    combined = (proc.stdout + "\n" + proc.stderr)
    lines = [ln for ln in combined.splitlines() if ln.strip().startswith("TCL_RES ")]
    assert lines, f"Missing TCL_RES in output:\n{combined}"
    u1, u2, u3 = [float(x) for x in lines[0].split()[1:4]]
    assert abs(u1) > 1.0e-10
    assert u2 == pytest.approx(u1, rel=1e-12, abs=1e-15)
    assert u3 == pytest.approx(u1, rel=1e-12, abs=1e-15)
    assert "WARNING restore: integrator remembers older steps; build the analysis again after restore" in combined
    assert "WARNING reset: integrator remembers older steps; build the analysis again after reset" in combined
    assert (
        "WARNING InitialStateAnalysis off: integrator remembers older steps; "
        "build the analysis again after InitialStateAnalysis off"
    ) in combined


# ---------------------------------------------------------------------------
# Test 5 & Test 6 (R3): restore without wipe (#1540 kept analysis, #1541,
# repeated restore without rebuild, save after restore)
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("n_changes_apart", [0, 1, 2, 3])
@pytest.mark.parametrize("integrator_kind", ["Newmark", "CDL_undamped", "CDL_damped"])
def test_r3_restore_kept_analysis_and_new_elements(tmp_path, n_changes_apart, integrator_kind):
    """R3 (Test 5): restore with a kept analysis (0, 1, 2, or 3 changes apart,
    Newmark and CentralDifferenceLadruno with/without mass damping), plus restore
    followed by new elements and analyze with the same analysis object."""
    db_path = str(tmp_path / f"db_{integrator_kind}_{n_changes_apart}")
    is_cdl = integrator_kind.startswith("CDL")
    alpha_m = 20.0 if integrator_kind == "CDL_damped" else 0.0
    dt = 2.0e-5 if is_cdl else 1.0e-2

    try:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 1.0, 0.0)
        ops.fix(1, 1, 1)
        ops.fix(2, 0, 1)
        ops.mass(2, 1.0, 1.0)
        ops.uniaxialMaterial("Elastic", 1, 1.0e3)
        ops.element("Truss", 1, 1, 2, 1.0, 1)
        if alpha_m > 0.0:
            ops.rayleigh(alpha_m, 0.0, 0.0, 0.0)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 1.0, 0.0)
        ops.constraints("Plain")
        ops.numberer("Plain")
        if is_cdl:
            ops.system("Diagonal")
            ops.algorithm("Linear")
            ops.integrator("CentralDifferenceLadruno")
        else:
            ops.system("FullGeneral")
            ops.test("NormUnbalance", 1.0e-12, 20)
            ops.algorithm("Newton")
            ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient", "-noWarnings")

        assert ops.analyze(50, dt) == 0
        ops.database("File", db_path)
        ops.save(1)

        # Reference continuation without restore
        u_ref = []
        for _ in range(200):
            assert ops.analyze(1, dt) == 0
            u_ref.append(ops.nodeDisp(2, 1))
        u_ref = np.asarray(u_ref, dtype=float)

        # Trigger 0..3 changes and a second save
        for c in range(n_changes_apart):
            ops.domainChange()
            ops.analyze(1, dt)
        ops.save(2)

        # Restore to save 1 with the SAME kept analysis object
        ops.restore(1)
        if alpha_m > 0.0 and n_changes_apart > 0:
            # Node::sendSelf does not serialize alphaM; a rebuild drops nodal alphaM
            ops.rayleigh(alpha_m, 0.0, 0.0, 0.0)
        u_res = []
        for _ in range(200):
            assert ops.analyze(1, dt) == 0
            u_res.append(ops.nodeDisp(2, 1))
        u_res = np.asarray(u_res, dtype=float)

        scale = max(float(np.max(np.abs(u_ref))), 1.0e-12)
        tol = 1.0e-6 if alpha_m > 0.0 else 1.0e-12
        err = float(np.max(np.abs(u_res - u_ref))) / scale
        assert err <= tol, f"{integrator_kind} (changes={n_changes_apart}): rel_err={err:.3e} > {tol}"

        # Restore to save 1, add a new element, and analyze with the SAME analysis object (no crash)
        ops.restore(1)
        ops.element("Truss", 2, 1, 2, 0.5, 1)
        assert ops.analyze(10, dt) == 0
    finally:
        ops.wipe()


def test_r3_restore_to_earlier_save_then_add_element_no_stamp_collision(tmp_path):
    """R3 (Test 5, stamp-collision case): save(1) -> change + analyze -> save(2) ->
    restore(1) -> add new element -> analyze with the SAME analysis object.
    Before R3, restore(1) reset currentGeoTag back to 1 while domainStamp was 2,
    so adding one element bumped currentGeoTag back to 2 == domainStamp and
    skipped domainChanged() (losing the new element or crashing)."""
    db_path = str(tmp_path / "db_stamp_collision")
    code = f"""
ops.wipe()
ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.node(1, 0.0, 0.0); ops.node(2, 1.0, 0.0)
ops.fix(1, 1, 1); ops.fix(2, 0, 1); ops.mass(2, 1.0, 1.0)
ops.uniaxialMaterial('Elastic', 1, 1.0e3)
ops.element('Truss', 1, 1, 2, 1.0, 1)
ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1); ops.load(2, 1.0, 0.0)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
ops.test('NormUnbalance', 1.0e-12, 20); ops.algorithm('Newton')
ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient', '-noWarnings')
assert ops.analyze(10, 1.0e-2) == 0
ops.database('File', r'{db_path}')
ops.save(1)
# Trigger 1 domain change + analyze so analysis domainStamp advances by 1
ops.domainChange()
assert ops.analyze(5, 1.0e-2) == 0
ops.save(2)
# Restore save(1) WITHOUT analyze in between, then add a very stiff element (k=1e5)
# and analyze with the SAME kept analysis object: must not crash and must feel ele 2!
ops.restore(1)
ops.element('Truss', 2, 1, 2, 100.0, 1)
assert ops.analyze(20, 1.0e-2) == 0
u_kept = ops.nodeDisp(2, 1)

# Reference: restore save(1) with a fresh analysis + same new element
ops.wipe()
ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.uniaxialMaterial('Elastic', 1, 1.0e3)
ops.database('File', r'{db_path}')
ops.restore(1)
ops.element('Truss', 2, 1, 2, 100.0, 1)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
ops.test('NormUnbalance', 1.0e-12, 20); ops.algorithm('Newton')
ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient', '-noWarnings')
assert ops.analyze(20, 1.0e-2) == 0
u_fresh = ops.nodeDisp(2, 1)
print('OUT', json.dumps({{'u_kept': u_kept, 'u_fresh': u_fresh}}))
"""
    res = _run_py_sub(code)
    assert res.returncode == 0, f"Crashed or failed:\n{res.stderr}"
    out = json.loads(res.stdout.split("OUT ", 1)[1])
    assert out["u_kept"] == pytest.approx(out["u_fresh"], rel=1e-12, abs=1e-15), (
        f"Stamp collision skipped new element: u_kept={out['u_kept']} != u_fresh={out['u_fresh']}"
    )


def test_r3_repeated_restore_no_rebuild_save_after_restore_and_1541(tmp_path):
    """R3 (Test 6):
      1. Restore same save 3 times with recorder & Parameter: no rebuild warning,
         no missing rows, Parameter survives.
      2. Restore -> save under a new number -> restore in a new subprocess:
         exact same model and digits.
      3. #1541 repro: save 1 -> add ele 2 -> save 2 -> restore 1 -> add/rm node 3 ->
         save 3 -> restore 2 gives back element 2."""
    db1 = str(tmp_path / "rep_db")
    rec_file = str(tmp_path / "rep_rec.txt")

    # 1 & 2 via subprocess so we can inspect stderr for any rebuild warning
    code1 = f"""
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.node(1, 0.0, 0.0); ops.node(2, 1.0, 0.0)
ops.fix(1, 1, 1); ops.fix(2, 0, 1); ops.mass(2, 1.0, 1.0)
ops.uniaxialMaterial('Elastic', 1, 1.0e3); ops.element('Truss', 1, 1, 2, 1.0, 1)
ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1); ops.load(2, 1.0, 0.0)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('Diagonal')
ops.algorithm('Linear'); ops.integrator('CentralDifferenceLadruno')
ops.analysis('Transient', '-noWarnings')
ops.recorder('Node', '-file', r'{rec_file}', '-node', 2, '-dof', 1, 'disp')
ops.parameter(7, 'node', 2, 'mass', 'x')
ops.database('File', r'{db1}')
assert ops.analyze(100, 1.0e-4) == 0
ops.save(1)
assert ops.analyze(100, 1.0e-4) == 0
ref = ops.nodeDisp(2, 1)
vals = []
param_tags = []
for _ in range(3):
    ops.restore(1)
    param_tags.append(ops.getParamTags())
    assert ops.analyze(100, 1.0e-4) == 0
    vals.append(ops.nodeDisp(2, 1))
# Now restore(1), save under new commitTag 10, and continue 50 steps
ops.restore(1)
ops.save(10)
assert ops.analyze(50, 1.0e-4) == 0
u50 = ops.nodeDisp(2, 1)
ops.wipe()
print('OUT', json.dumps({{'ref': ref, 'vals': vals, 'u50': u50, 'param_tags': param_tags}}))
"""
    r1 = _run_py_sub(code1)
    assert r1.returncode == 0, r1.stderr
    assert "rebuilds the domain" not in r1.stderr.lower(), (
        f"Unexpected Domain rebuild warning on repeated restore:\n{r1.stderr}"
    )
    out1 = json.loads(r1.stdout.split("OUT ", 1)[1])
    for v in out1["vals"]:
        assert v == pytest.approx(out1["ref"], rel=1e-12, abs=1e-15)
    assert out1["param_tags"] == [[7], [7], [7]], (
        f"Node Parameter lost across repeated restores: {out1['param_tags']}"
    )
    n_rows = sum(1 for _ in open(rec_file, "r", encoding="utf-8"))
    assert n_rows == 550, f"Expected 550 recorder rows (100+100+3*100+50), got {n_rows}"

    # Restore save(10) in a brand new subprocess
    code2 = f"""
ops.wipe()
ops.database('File', r'{db1}')
ops.restore(10)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('Diagonal')
ops.algorithm('Linear'); ops.integrator('CentralDifferenceLadruno')
ops.analysis('Transient', '-noWarnings')
assert ops.analyze(50, 1.0e-4) == 0
print('OUT2', json.dumps({{'nodes': ops.getNodeTags(), 'eles': ops.getEleTags(), 'u50': ops.nodeDisp(2, 1)}}))
"""
    r2 = _run_py_sub(code2)
    assert r2.returncode == 0, r2.stderr
    out2 = json.loads(r2.stdout.split("OUT2 ", 1)[1])
    assert out2["nodes"] == [1, 2]
    assert out2["eles"] == [1]
    assert out2["u50"] == pytest.approx(out1["u50"], rel=1e-12, abs=1e-15)

    # 3. Exact #1541 script
    db2 = str(tmp_path / "db_1541")
    try:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 1.0, 0.0)
        ops.fix(1, 1, 1)
        ops.uniaxialMaterial("Elastic", 1, 1.0e3)
        ops.element("Truss", 1, 1, 2, 1.0, 1)
        ops.database("File", db2)
        ops.save(1)
        ops.element("Truss", 2, 1, 2, 5.0, 1)
        ops.save(2)
        ops.restore(1)
        ops.node(3, 2.0, 0.0)
        ops.remove("node", 3)
        ops.save(3)
        ops.restore(2)
        assert ops.getNodeTags() == [1, 2]
        assert ops.getEleTags() == [1, 2], f"#1541 lost element 2: got {ops.getEleTags()}"
    finally:
        ops.wipe()


def test_r3_a1_cross_process_static_gravity_and_pattern_saves(tmp_path):
    """R3 (#1540, #1541): after a rebuilding restore in a new process, lastChannel stays 0
    so subsequent restores rebuild cleanly:
    1. Static gravity save -> another process restores 3x, runs same motion,
       removes pattern -> identical peak displacement all 3 times.
    2. Static gravity save -> another process restores 3x, adds a new motion
       without removing the previous one -> all 3 restores succeed.
    3. Process 1 save(1) -> Process 2 restore(1) + add pattern 5 + save(2) ->
       Process 3 restore(2) -> pattern 5 present and matching displacement."""
    db_grav = str(tmp_path / "a1_grav")
    # Process 1: static gravity save
    p1 = _run_py_sub(f"""
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
n = 1
for j in range(5):
    for i in range(2):
        ops.node(n, float(i), float(j)); ops.mass(n, 1.0, 1.0); n += 1
ops.fix(1, 1, 1); ops.fix(2, 1, 1)
ops.nDMaterial('ElasticIsotropic', 1, 2.0e4, 0.2)
for j in range(4):
    ops.element('quad', j + 1, 2*j + 1, 2*j + 2, 2*j + 4, 2*j + 3, 1.0, 'PlaneStrain', 1)
ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1)
ops.load(9, 0.0, -9.8); ops.load(10, 0.0, -9.8)
ops.constraints('Plain'); ops.numberer('RCM'); ops.system('BandGeneral')
ops.test('NormDispIncr', 1e-12, 30, 0); ops.algorithm('Newton')
ops.integrator('LoadControl', 0.1); ops.analysis('Static')
assert ops.analyze(10) == 0
ops.loadConst('-time', 0.0)
ops.database('File', r'{db_grav}')
ops.save(1)
ops.wipe()
""")
    assert p1.returncode == 0, p1.stderr

    # Case 1: another process, 3x (restore 1, same motion, 100 steps, remove pattern)
    p2a = _run_py_sub(f"""
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.database('File', r'{db_grav}')
peaks = []
for k in range(3):
    ops.restore(1)
    ops.timeSeries('Trig', 10 + k, 0.0, 100.0, 0.3, '-factor', 2.0)
    ops.pattern('UniformExcitation', 10 + k, 1, '-accel', 10 + k)
    ops.wipeAnalysis()
    ops.constraints('Plain'); ops.numberer('RCM'); ops.system('BandGeneral')
    ops.test('NormDispIncr', 1e-12, 30, 0); ops.algorithm('Newton')
    ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient', '-noWarnings')
    pk = 0.0
    for _ in range(100):
        assert ops.analyze(1, 0.01) == 0
        pk = max(pk, abs(ops.nodeDisp(9, 1)))
    ops.remove('loadPattern', 10 + k)
    peaks.append(pk)
print('PEAKS', json.dumps(peaks))
ops.wipe()
""")
    assert p2a.returncode == 0, p2a.stderr
    peaks = json.loads(p2a.stdout.split("PEAKS ", 1)[1])
    assert peaks[0] == pytest.approx(0.0303828620239251, rel=1e-10), f"cross-process case 1 ref mismatch: {peaks}"
    assert peaks[1] == pytest.approx(peaks[0], rel=1e-12, abs=1e-15), f"cross-process case 1 drifted: {peaks}"
    assert peaks[2] == pytest.approx(peaks[0], rel=1e-12, abs=1e-15), f"cross-process case 1 drifted: {peaks}"

    # Case 2: another process, 3x (restore 1, add distinct motion without removing)
    p2b = _run_py_sub(f"""
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.database('File', r'{db_grav}')
peaks = []
for k in range(3):
    ops.restore(1)
    ops.timeSeries('Trig', 10 + k, 0.0, 100.0, 0.3 + 0.1 * k, '-factor', 2.0)
    ops.pattern('UniformExcitation', 10 + k, 1, '-accel', 10 + k)
    ops.wipeAnalysis()
    ops.constraints('Plain'); ops.numberer('RCM'); ops.system('BandGeneral')
    ops.test('NormDispIncr', 1e-12, 30, 0); ops.algorithm('Newton')
    ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient', '-noWarnings')
    pk = 0.0
    for _ in range(100):
        assert ops.analyze(1, 0.01) == 0
        pk = max(pk, abs(ops.nodeDisp(9, 1)))
    peaks.append(pk)
print('PEAKS2', json.dumps(peaks))
ops.wipe()
""")
    assert p2b.returncode == 0, p2b.stderr
    peaks2 = json.loads(p2b.stdout.split("PEAKS2 ", 1)[1])
    for got, want in zip(
        peaks2,
        (0.0303828620239251, 0.04498630940935709, 0.059170052946170504),
    ):
        assert got == pytest.approx(want, rel=1e-10), f"cross-process case 2 peak mismatch: got {peaks2}"

    # Case 3: Process 1 save(1) -> Process 2 restore(1) + add pattern 5 + save(2) ->
    # Process 3 restore(2)
    db_pat = str(tmp_path / "a1_pat")
    q1 = _run_py_sub(f"""
ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
ops.uniaxialMaterial('Elastic', 1, 2000.0)
for i in range(3): ops.node(i, float(i)); ops.mass(i, 1.0)
ops.fix(0, 1); ops.element('Truss', 1, 0, 1, 1.0, 1); ops.element('Truss', 2, 1, 2, 1.0, 1)
ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
ops.constraints('Plain'); ops.numberer('RCM'); ops.system('BandGeneral')
ops.test('NormDispIncr', 1e-12, 30, 0); ops.algorithm('Newton')
ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient', '-noWarnings')
assert ops.analyze(5, 0.01) == 0
ops.database('File', r'{db_pat}'); ops.save(1); ops.wipe()
""")
    assert q1.returncode == 0, q1.stderr

    q2 = _run_py_sub(f"""
ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
ops.database('File', r'{db_pat}'); ops.restore(1)
ops.timeSeries('Constant', 5); ops.pattern('Plain', 5, 5); ops.load(2, 5.0)
ops.constraints('Plain'); ops.numberer('RCM'); ops.system('BandGeneral')
ops.test('NormDispIncr', 1e-12, 30, 0); ops.algorithm('Newton')
ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient', '-noWarnings')
assert ops.analyze(5, 0.01) == 0
ops.save(2)
u_at_2 = ops.nodeDisp(2, 1)
assert ops.analyze(5, 0.01) == 0
u_after = ops.nodeDisp(2, 1)
print('Q2', json.dumps({{'u_at_2': u_at_2, 'u_after': u_after}}))
ops.wipe()
""")
    assert q2.returncode == 0, q2.stderr
    q2_data = json.loads(q2.stdout.split("Q2 ", 1)[1])

    q3 = _run_py_sub(f"""
ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
ops.database('File', r'{db_pat}'); ops.restore(2)
pats = ops.getPatterns()
u_at_2 = ops.nodeDisp(2, 1)
ops.constraints('Plain'); ops.numberer('RCM'); ops.system('BandGeneral')
ops.test('NormDispIncr', 1e-12, 30, 0); ops.algorithm('Newton')
ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient', '-noWarnings')
assert ops.analyze(5, 0.01) == 0
u_after = ops.nodeDisp(2, 1)
print('Q3', json.dumps({{'pats': pats, 'u_at_2': u_at_2, 'u_after': u_after}}))
ops.wipe()
""")
    assert q3.returncode == 0, q3.stderr
    q3_data = json.loads(q3.stdout.split("Q3 ", 1)[1])
    assert sorted(q3_data["pats"]) == [1, 5]
    assert q3_data["u_at_2"] == pytest.approx(q2_data["u_at_2"], rel=1e-12, abs=1e-15)
    assert q3_data["u_after"] == pytest.approx(q2_data["u_after"], rel=1e-12, abs=1e-15)


@pytest.mark.parametrize("how", ["rebuilt", "kept"])
def test_r3_a2_failed_restore_followed_by_good_restore(tmp_path, how):
    """R3 (#1540, #1541): after a restore fails mid-rebuild, currentGeoTag >= max(old, restored)+1
    and lastChannel/dbGeoTag stay 0, so a subsequent good restore rebuilds cleanly
    with all patterns intact and does not crash a kept analysis."""
    db_path = str(tmp_path / f"a2_{how}")
    code = f"""
def ana():
    ops.wipeAnalysis()
    ops.constraints('Plain'); ops.numberer('RCM'); ops.system('BandGeneral')
    ops.test('NormDispIncr', 1e-12, 30, 0); ops.algorithm('Newton')
    ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient', '-noWarnings')

ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
ops.uniaxialMaterial('Elastic', 1, 2000.0)
for i in range(3): ops.node(i, float(i)); ops.mass(i, 1.0)
ops.fix(0, 1); ops.element('Truss', 1, 0, 1, 1.0, 1); ops.element('Truss', 2, 1, 2, 1.0, 1)
ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
ana(); assert ops.analyze(5, 0.01) == 0
ops.database('File', r'{db_path}'); ops.save(1)
assert ops.analyze(5, 0.01) == 0
u_ref = ops.nodeDisp(2, 1)
ops.timeSeries('Constant', 5); ops.pattern('Plain', 5, 5); ops.load(1, 1.0)
ops.save(2)
ops.element('Truss', 9, 0, 2, 1.0, 1)
if '{how}' == 'kept':
    assert ops.analyze(1, 0.01) == 0
failed_2 = False
try:
    ops.restore(2)
except Exception:
    failed_2 = True
assert failed_2, 'Expected restore(2) to fail'
ops.restore(1)
pats = ops.getPatterns()
eles = ops.getEleTags()
if '{how}' == 'rebuilt':
    ana()
assert ops.analyze(5, 0.01) == 0
u_got = ops.nodeDisp(2, 1)
print('FAIL_RESTORE', json.dumps({{'pats': pats, 'eles': eles, 'u_ref': u_ref, 'u_got': u_got}}))
ops.wipe()
"""
    res = _run_py_sub(code)
    assert res.returncode == 0, res.stderr
    data = json.loads(res.stdout.split("FAIL_RESTORE ", 1)[1])
    assert data["pats"] == [1], f"Missing pattern after good restore: {data}"
    assert sorted(data["eles"]) == [1, 2]
    assert data["u_got"] == pytest.approx(data["u_ref"], rel=1e-12, abs=1e-15)


@pytest.mark.parametrize("name,args", [
    ("Houbolt", ()),
    ("TRBDF3", ()),
    ("HHT_TP", (0.9,)),
])
def test_r3_b5_restore_warns_for_multistep_kept_analysis(tmp_path, name, args):
    """R3 (#1540): restore with a kept Group-2 transient analysis prints the
    one-line rebuild warning naming `restore`, and stays silent when a Static
    analysis is active."""
    db_path = str(tmp_path / f"b5_{name}")
    code = f"""
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.node(1, 0.0, 0.0); ops.node(2, 1.0, 0.0)
ops.fix(1, 1, 1); ops.fix(2, 0, 1); ops.mass(2, 1.0, 1.0)
ops.uniaxialMaterial('Elastic', 1, 1.0e5); ops.element('truss', 1, 1, 2, 1.0, 1)
ops.timeSeries('Linear', 1, '-factor', 1.0e4); ops.pattern('Plain', 1, 1); ops.load(2, 1.0, 0.0)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
ops.test('NormUnbalance', 1.0e-10, 25); ops.algorithm('Newton')
ops.integrator('{name}', *{repr(args)}); ops.analysis('Transient', '-noWarnings')
assert ops.analyze(5, 1.0e-3) == 0
ops.database('File', r'{db_path}'); ops.save(1)
assert ops.analyze(5, 1.0e-3) == 0
ops.restore(1)
ops.wipe()
"""
    res = _run_py_sub(code)
    assert res.returncode == 0, res.stderr
    assert "WARNING restore: integrator remembers older steps; build the analysis again after restore" in res.stderr, (
        f"Missing restore warning for {name}:\n{res.stderr}"
    )

    if name == "Houbolt":
        # Static analysis active after Houbolt must NOT print the transient warning
        code_st = f"""
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.node(1, 0.0, 0.0); ops.node(2, 1.0, 0.0)
ops.fix(1, 1, 1); ops.fix(2, 0, 1); ops.mass(2, 1.0, 1.0)
ops.uniaxialMaterial('Elastic', 1, 1.0e5); ops.element('truss', 1, 1, 2, 1.0, 1)
ops.timeSeries('Linear', 1, '-factor', 1.0e4); ops.pattern('Plain', 1, 1); ops.load(2, 1.0, 0.0)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
ops.test('NormUnbalance', 1.0e-10, 25); ops.algorithm('Newton')
ops.integrator('Houbolt'); ops.analysis('Transient', '-noWarnings')
assert ops.analyze(2, 1.0e-3) == 0
ops.integrator('LoadControl', 0.1); ops.analysis('Static')
ops.database('File', r'{db_path}_st'); ops.save(1)
assert ops.analyze(2) == 0
ops.restore(1)
ops.wipe()
"""
        res_st = _run_py_sub(code_st)
        assert res_st.returncode == 0, res_st.stderr
        assert "integrator remembers older steps" not in res_st.stderr


def test_r3_b7_mpm_debug_hook_keeps_db_geo_tag_across_restore(tmp_path):
    """R3 (#1540, #1541): MPM matrix-free debug hook (tangentCheck) restores both
    currentGeoTag and dbGeoTag, so save -> restore -> hook -> restore stays
    in place without rebuilding the Domain or losing recorder rows."""
    db_path = str(tmp_path / "b7_mpm")
    rec_file = str(tmp_path / "b7_mpm_rec.out")
    code = f"""
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.node(900, 50.0, 50.0); ops.fix(900, 1, 1)
ops.nDMaterial('ElasticIsotropic', 1, 2.0e6, 0.25); ops.timeSeries('Linear', 7)
ops.mpm('grid', 1, '-origin', 0.0, 0.0, '-h', 0.25, '-cells', 8, 6, '-basis', 'gimp')
ops.mpm('body', 1, 'box', 0.0, 0.0, 1.5, 1.0, '-ppc', 2, '-mat', 1, '-rho', 1700.0)
ops.mpm('fix', 'ymin', 'xy'); ops.mpm('fix', 'xmin', 'x'); ops.mpm('gravity', 2.0, -9.81)
ops.mpm('mode', 'implicit', '-matrixFree')
ops.mpm('solver', 'matrixFree', '-tol', 1e-10, '-newmark', 0.5, 0.25)
ops.constraints('Transformation'); ops.numberer('RCM'); ops.system('UmfPack')
ops.test('NormUnbalance', 1e-7, 40); ops.algorithm('Newton')
ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient', '-noWarnings')
ops.recorder('Node', '-file', r'{rec_file}', '-time', '-node', 900, '-dof', 1, 'disp')
assert ops.mpm('analyze', 3, 1.0e-3) == 0
ops.database('File', r'{db_path}'); ops.save(1)
ops.restore(1)
ops.mpm('debug', 'tangentCheck', 1.0e-3, 1.0e-8)
ops.restore(1)
assert ops.mpm('analyze', 3, 1.0e-3) == 0
ops.wipe()
"""
    res = _run_py_sub(code, timeout=120)
    assert res.returncode == 0, res.stderr
    assert "rebuilds the domain" not in res.stderr.lower(), (
        f"MPM hook disturbed dbGeoTag and caused Domain rebuild:\n{res.stderr}"
    )
    n_rows = sum(1 for _ in open(rec_file, "r", encoding="utf-8"))
    assert n_rows == 6, f"Expected 6 recorder rows (3 + 3), got {n_rows}"


@pytest.mark.parametrize("how", ["reset", "isa"])
@pytest.mark.parametrize("integ_kind", ["HHT", "CDL"])
def test_r3_g4_reset_and_isa_off_do_not_rebuild_domain_on_later_restore(
    tmp_path, how, integ_kind
):
    """R3 (#1540, #1541): `reset` and `InitialStateAnalysis off` announce an analysis
    change without moving dbGeoTag, so save -> reset/ISA-off -> restore stays in
    place (no Domain rebuild warning, Parameter survives, all recorder rows kept).
    A real change (adding an element) before OR after `reset` still moves dbGeoTag."""
    db_path = str(tmp_path / f"g4_{how}_{integ_kind}")
    rec_file = str(tmp_path / f"g4_{how}_{integ_kind}.out")
    is_cdl = integ_kind == "CDL"
    dt = 2.0e-4 if is_cdl else 1.0e-3
    ana_setup = (
        "ops.wipeAnalysis(); ops.constraints('Plain'); ops.numberer('Plain'); "
        "ops.system('Diagonal'); ops.algorithm('Linear'); "
        "ops.integrator('CentralDifferenceLadruno'); ops.analysis('Transient', '-noWarnings')"
        if is_cdl
        else
        "ops.wipeAnalysis(); ops.constraints('Plain'); ops.numberer('Plain'); "
        "ops.system('FullGeneral'); ops.test('NormUnbalance', 1e-12, 20); ops.algorithm('Newton'); "
        "ops.integrator('HHT', 0.9); ops.analysis('Transient', '-noWarnings')"
    )
    code = f"""
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.node(1, 0.0, 0.0); ops.node(2, 1.0, 0.0)
ops.fix(1, 1, 1); ops.fix(2, 0, 1); ops.mass(2, 1.0, 1.0)
ops.uniaxialMaterial('Elastic', 1, 1.0e4); ops.element('Truss', 1, 1, 2, 1.0, 1)
ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1); ops.load(2, 10.0, 0.0)
{ana_setup}
assert ops.analyze(5, {dt}) == 0
ops.database('File', r'{db_path}'); ops.save(1)
ops.parameter(7, 'node', 2, 'mass', 'x')
ops.recorder('Node', '-file', r'{rec_file}', '-time', '-node', 2, '-dof', 1, 'disp')
assert ops.analyze(10, {dt}) == 0
u_ref = ops.nodeDisp(2, 1)
ops.restore(1)
assert ops.analyze(10, {dt}) == 0
p1 = ops.getParamTags()
if '{how}' == 'reset':
    ops.reset()
else:
    ops.InitialStateAnalysis('on')
    ops.InitialStateAnalysis('off')
{ana_setup}
assert ops.analyze(4, {dt}) == 0
ops.restore(1)
{ana_setup}
assert ops.analyze(10, {dt}) == 0
u_after = ops.nodeDisp(2, 1)
p2 = ops.getParamTags()
ops.wipe()
print('INPLACE', json.dumps({{'u_ref': u_ref, 'u_after': u_after, 'p1': p1, 'p2': p2}}))
"""
    res = _run_py_sub(code)
    assert res.returncode == 0, res.stderr
    assert "rebuilds the domain" not in res.stderr.lower(), (
        f"in-place restore ({how}, {integ_kind}) needlessly rebuilt Domain:\n{res.stderr}"
    )
    data = json.loads(res.stdout.split("INPLACE ", 1)[1])
    assert data["p1"] == [7] and data["p2"] == [7], f"Parameter lost: {data}"
    assert data["u_after"] == pytest.approx(data["u_ref"], rel=1e-12, abs=1e-15)
    n_rows = sum(1 for _ in open(rec_file, "r", encoding="utf-8"))
    assert n_rows == 34, f"Expected 34 recorder rows (10+10+4+10), got {n_rows}"

    # Verify real change + reset (both orders) still moves dbGeoTag so save(2)/restore(1) rebuilds
    if how == "reset" and integ_kind == "HHT":
        for order in ("ele_then_reset", "reset_then_ele"):
            db2 = str(tmp_path / f"g4_{order}")
            try:
                ops.wipe()
                ops.model("basic", "-ndm", 2, "-ndf", 2)
                ops.node(1, 0.0, 0.0)
                ops.node(2, 1.0, 0.0)
                ops.fix(1, 1, 1)
                ops.fix(2, 0, 1)
                ops.mass(2, 1.0, 1.0)
                ops.uniaxialMaterial("Elastic", 1, 1.0e4)
                ops.element("Truss", 1, 1, 2, 1.0, 1)
                ops.timeSeries("Constant", 1)
                ops.pattern("Plain", 1, 1)
                ops.load(2, 10.0, 0.0)
                ops.constraints("Plain")
                ops.numberer("Plain")
                ops.system("FullGeneral")
                ops.test("NormUnbalance", 1.0e-12, 20)
                ops.algorithm("Newton")
                ops.integrator("HHT", 0.9)
                ops.analysis("Transient", "-noWarnings")
                assert ops.analyze(3, 1.0e-3) == 0
                ops.database("File", db2)
                ops.save(1)
                if order == "ele_then_reset":
                    ops.element("Truss", 9, 1, 2, 2.0, 1)
                    ops.reset()
                else:
                    ops.reset()
                    ops.element("Truss", 9, 1, 2, 2.0, 1)
                ops.save(2)
                ops.restore(1)
                assert ops.getEleTags() == [1], f"{order}: restore(1) kept ele 9: {ops.getEleTags()}"
                ops.restore(2)
                assert sorted(ops.getEleTags()) == [1, 9], f"{order}: restore(2) lost ele 9: {ops.getEleTags()}"
            finally:
                ops.wipe()


# ---------------------------------------------------------------------------
# Test 7 (R4): Domain monotonic serial numbers for LadrunoRecorder and
# EnergyBalanceRecorder
# ---------------------------------------------------------------------------

def test_r4_ladruno_recorder_detects_same_tag_replacements_by_serial(tmp_path):
    """R4 (Test 7): 20 same-tag element replacements (even when the allocator
    reuses the freed Element* address) must open 20 new stages in .ladruno
    without calling domainChange()."""
    rec_path = tmp_path / "r4_readdress.ladruno"
    try:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        for i in range(6):
            ops.node(i + 1, float(i), 0.0)
        ops.fix(1, 1, 1)
        for i in range(2, 7):
            ops.mass(i, 1.0, 1.0)
        ops.uniaxialMaterial("Elastic", 1, 1.0e4)
        for i in range(1, 5):
            ops.element("Truss", i, i, i + 1, 1.0, 1)
        ops.element("Truss", 100, 1, 2, 1.0, 1)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 10.0, 0.0)
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system("Diagonal")
        ops.algorithm("Linear")
        ops.integrator("CentralDifferenceLadruno")
        ops.analysis("Transient", "-noWarnings")
        ops.recorder("ladruno", str(rec_path), "-N", "displacement", "-E", "force")

        assert ops.analyze(2, 1.0e-4) == 0
        for k in range(20):
            ops.remove("element", 100)
            ops.element("Truss", 100, 1 + (k % 4), 2 + (k % 4), 1.0, 1)
            assert ops.analyze(2, 1.0e-4) == 0
        ops.remove("recorders")
    finally:
        ops.wipe()

    with h5py.File(rec_path, "r") as hf:
        stages = sorted(k for k in hf.keys() if k.startswith("MODEL_STAGE"))
    assert len(stages) == 21, (
        f"Expected 21 stages (initial + 20 same-tag replacements), got {len(stages)}: {stages}"
    )


def test_r4_energy_balance_recorder_hourglass_cache_same_tag_replacement(tmp_path):
    """R4 (#1595): EnergyBalanceRecorder -v2 hourglass cache checks the Domain serial
    counter (O(1) per step) rather than Element* pointers or only previously cached
    entries, so replacing uri -> stdBrick -> std -> uri under the same tag rebuilds
    hgCache and matches eleResponse(1, 'hourglassEnergy') on every URI row."""
    efile = str(tmp_path / "eb_hg_r4.txt")
    code = f"""
import numpy as np
ops.wipe()
ops.model('basic', '-ndm', 3, '-ndf', 3)
E, nu, rho = 2.0e7, 0.25, 2000.0
def nt(i, j, k):
    return 1 + i + 2 * j + 4 * k
for k in range(2):
    for j in range(2):
        for i in range(2):
            ops.node(nt(i, j, k), float(i), float(j), float(k))
            if i > 0:
                ops.mass(nt(i, j, k), 0.1, 0.1, 0.1)
for k in range(2):
    for j in range(2):
        ops.fix(nt(0, j, k), 1, 1, 1)
bnodes = (nt(0, 0, 0), nt(1, 0, 0), nt(1, 1, 0), nt(0, 1, 0),
          nt(0, 0, 1), nt(1, 0, 1), nt(1, 1, 1), nt(0, 1, 1))
ops.nDMaterial('ElasticIsotropic', 1, E, nu, rho)
ops.element('LadrunoBrick', 1, *bnodes, 1, '-formulation', 'uri', '-hourglass', 'stiffness')
for k in range(2):
    for j in range(2):
        ops.setNodeVel(nt(1, j, k), 3, 0.5, '-commit')
ops.recorder('EnergyBalance', '-file', r'{efile}', '-time', '-v2')
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
ops.test('NormDispIncr', 1e-10, 10); ops.algorithm('Linear')
ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient', '-noWarnings')
ele_hg = []
for _ in range(10):
    assert ops.analyze(1, 2.0e-3) == 0
    ele_hg.append(float(ops.eleResponse(1, 'hourglassEnergy')[0]))
# Repeatedly remove & immediately replace tag 1 (no analyze between remove and add,
# so element count stays 1): stdBrick -> std -> uri (repeated), verifying no crash/UAF
# and exact E_hg tracking whenever the URI brick returns.
for rep in range(10):
    ops.remove('element', 1)
    is_uri = (rep % 3 == 2)
    if rep % 3 == 0:
        ops.element('stdBrick', 1, *bnodes, 1)
    elif rep % 3 == 1:
        ops.element('LadrunoBrick', 1, *bnodes, 1, '-formulation', 'std')
    else:
        ops.element('LadrunoBrick', 1, *bnodes, 1, '-formulation', 'uri', '-hourglass', 'stiffness')
    for _ in range(2):
        assert ops.analyze(1, 2.0e-3) == 0
        if is_uri:
            ele_hg.append(float(ops.eleResponse(1, 'hourglassEnergy')[0]))
        else:
            ele_hg.append(0.0)
print('ELE_HG', json.dumps(ele_hg))
ops.wipe()
"""
    res = _run_py_sub(code)
    assert res.returncode == 0, res.stderr
    ele_hg = json.loads(res.stdout.split("ELE_HG ", 1)[1])
    data = np.atleast_2d(np.loadtxt(efile))
    assert np.all(np.isfinite(data)), "EnergyBalanceRecorder -v2 produced non-finite values"
    cols = None
    for line in res.stderr.splitlines():
        if "columns =" in line and "E_hg" in line:
            raw = line.split("columns =", 1)[1]
            raw = raw.replace("[model:", "").replace("[", "").replace("]", "")
            cols = raw.strip().split()
            break
    assert cols is not None and "E_hg" in cols, f"Missing E_hg header in:\n{res.stderr}"
    ehg = data[:, cols.index("E_hg")]
    assert len(ehg) == len(ele_hg) == 30
    base_hg = ele_hg[0] - float(ehg[0])
    assert float(np.max(np.abs(ehg[:10]))) > 0.0, "URI brick must produce nonzero E_hg"
    # Verify EVERY row, specifically including rows where the URI brick returns
    # after stdBrick and std under tag 1 (rep=2, 5, 8 -> rows 14-15, 20-21, 26-27)
    uri_return_rows = [14, 15, 20, 21, 26, 27]
    assert all(ele_hg[r] > 1.0e-6 for r in uri_return_rows), (
        f"Expected nonzero element hourglassEnergy on URI return rows: {[ele_hg[r] for r in uri_return_rows]}"
    )
    for idx in range(len(ele_hg)):
        expected = ele_hg[idx] - base_hg
        assert float(ehg[idx]) == pytest.approx(expected, rel=1e-5, abs=1e-7), (
            f"Row {idx}: recorder E_hg={ehg[idx]} != ele_hg-base_hg={expected}"
        )


# ci-coverage: local-only -- needs OpenSeesSP and mpiexec
@pytest.mark.skipif(
    SP_EXE is None or MPIEXEC is None,
    reason="OpenSeesSP or mpiexec not found",
)
def test_r4_a4_opensees_sp_same_tag_replacement_and_hourglass(tmp_path):
    """R4 (#1595): PartitionedDomain::addElement stamps serial numbers so OpenSeesSP
    handles same-tag element replacement under recorder ladruno and
    EnergyBalance -v2 without crashing or losing stages."""
    rec_path = tmp_path / "sp_r4.ladruno"
    eb_path = tmp_path / "sp_eb_r4.txt"

    # 1. recorder ladruno + 10 same-tag truss replacements -> 11 stages
    tcl1 = tmp_path / "sp_same.tcl"
    tcl1.write_text(
        f"""
model basic -ndm 2 -ndf 2
for {{set i 1}} {{$i <= 6}} {{incr i}} {{ node $i [expr {{$i - 1.0}}] 0.0 }}
fix 1 1 1
for {{set i 2}} {{$i <= 6}} {{incr i}} {{ mass $i 1.0 1.0 }}
uniaxialMaterial Elastic 1 1.0e4
for {{set i 1}} {{$i <= 4}} {{incr i}} {{ element Truss $i $i [expr {{$i + 1}}] 1.0 1 }}
element Truss 100 1 2 1.0 1
timeSeries Constant 1
pattern Plain 1 1 {{ load 2 10.0 0.0 }}
constraints Plain
numberer Plain
system Diagonal
algorithm Linear
integrator CentralDifferenceLadruno
analysis Transient -noWarnings
recorder ladruno "{rec_path.as_posix()}" -N displacement -E force
analyze 2 1.0e-4
for {{set k 0}} {{$k < 10}} {{incr k}} {{
    remove element 100
    set n1 [expr {{1 + ($k % 4)}}]
    set n2 [expr {{$n1 + 1}}]
    element Truss 100 $n1 $n2 1.0 1
    analyze 2 1.0e-4
}}
remove recorders
wipe
exit
""",
        encoding="utf-8",
    )
    sp_env = _tcl_env(SP_EXE)
    extra_dirs = [str(SP_EXE.parent)]
    if MPIEXEC is not None:
        extra_dirs.append(str(MPIEXEC.parent))
    mp_pkg = REPO_ROOT / "dist" / "openseesmp"
    if mp_pkg.is_dir():
        extra_dirs.append(str(mp_pkg))
    sp_env["PATH"] = os.pathsep.join(extra_dirs) + os.pathsep + sp_env.get("PATH", "")

    p1 = subprocess.run(
        [str(SP_EXE), str(tcl1)],
        capture_output=True,
        text=True,
        env=sp_env,
        stdin=subprocess.DEVNULL,
        timeout=60,
    )
    assert p1.returncode == 0, f"OpenSeesSP ladruno failed:\n{p1.stdout}\n{p1.stderr}"
    with h5py.File(rec_path, "r") as hf:
        stages = [k for k in hf.keys() if k.startswith("MODEL_STAGE")]
    assert len(stages) == 11, f"OpenSeesSP expected 11 stages, got {len(stages)}: {stages}"

    # 2. EnergyBalance -v2 + uri -> stdBrick -> uri replacement under same tag
    tcl2 = tmp_path / "sp_hg.tcl"
    tcl2.write_text(
        f"""
model basic -ndm 3 -ndf 3
for {{set k 0}} {{$k < 2}} {{incr k}} {{
    for {{set j 0}} {{$j < 2}} {{incr j}} {{
        for {{set i 0}} {{$i < 2}} {{incr i}} {{
            set t [expr {{1 + $i + 2*$j + 4*$k}}]
            node $t [expr {{double($i)}}] [expr {{double($j)}}] [expr {{double($k)}}]
            if {{$i > 0}} {{ mass $t 0.1 0.1 0.1 }}
        }}
    }}
}}
for {{set k 0}} {{$k < 2}} {{incr k}} {{
    for {{set j 0}} {{$j < 2}} {{incr j}} {{
        fix [expr {{1 + 2*$j + 4*$k}}] 1 1 1
    }}
}}
nDMaterial ElasticIsotropic 1 2.0e7 0.25 2000.0
element LadrunoBrick 1 1 2 4 3 5 6 8 7 1 -formulation uri -hourglass stiffness
for {{set k 0}} {{$k < 2}} {{incr k}} {{
    for {{set j 0}} {{$j < 2}} {{incr j}} {{
        setNodeVel [expr {{2 + 2*$j + 4*$k}}] 3 0.5 -commit
    }}
}}
recorder EnergyBalance -file "{eb_path.as_posix()}" -time -v2
constraints Plain
numberer Plain
system FullGeneral
test NormDispIncr 1.0e-10 10
algorithm Linear
integrator Newmark 0.5 0.25
analysis Transient -noWarnings
analyze 5 2.0e-3
remove element 1
element stdBrick 1 1 2 4 3 5 6 8 7 1
analyze 5 2.0e-3
remove element 1
element LadrunoBrick 1 1 2 4 3 5 6 8 7 1 -formulation uri -hourglass stiffness
analyze 5 2.0e-3
puts "SP_ELE_HG [lindex [eleResponse 1 hourglassEnergy] 0]"
wipe
exit
""",
        encoding="utf-8",
    )
    p2 = subprocess.run(
        [str(SP_EXE), str(tcl2)],
        capture_output=True,
        text=True,
        env=sp_env,
        stdin=subprocess.DEVNULL,
        timeout=60,
    )
    out2 = p2.stdout + "\n" + p2.stderr
    assert p2.returncode == 0, f"OpenSeesSP EnergyBalance failed:\n{out2}"
    data = np.atleast_2d(np.loadtxt(eb_path))
    assert data.shape[0] == 15 and np.all(np.isfinite(data))
    cols = None
    for line in out2.splitlines():
        if "columns =" in line and "E_hg" in line:
            raw = line.split("columns =", 1)[1]
            raw = raw.replace("[model:", "").replace("[", "").replace("]", "")
            cols = raw.strip().split()
            break
    assert cols is not None and "E_hg" in cols, f"Missing E_hg header:\n{out2}"
    ehg = data[:, cols.index("E_hg")]
    # Last row must differ from the constant zero-hourglass plateau (rows 5..9)
    assert abs(float(ehg[-1]) - float(ehg[7])) > 1.0e-6, (
        f"OpenSeesSP EnergyBalance missed returning URI brick: ehg[7]={ehg[7]}, ehg[-1]={ehg[-1]}"
    )


# ci-coverage: local-only -- needs OpenSeesSP and mpiexec
@pytest.mark.skipif(
    SP_EXE is None or MPIEXEC is None,
    reason="OpenSeesSP or mpiexec not found",
)
def test_r4_g5_opensees_sp_two_processes_fix_keeps_single_stage(tmp_path):
    """R4 (#1595): PartitionedDomain::addSubdomain stamps the subdomain serial so
    2-process OpenSeesSP does not open a needless MODEL_STAGE in process 0's
    .ladruno file when a fix is added mid-run."""
    rec_base = (tmp_path / "sp2_g5").as_posix()
    deck = tmp_path / "sp2_g5.tcl"
    deck.write_text(
        f"""
model basic -ndm 2 -ndf 2
for {{set j 0}} {{$j < 4}} {{incr j}} {{
    for {{set i 0}} {{$i < 9}} {{incr i}} {{
        node [expr {{1 + $i + 9*$j}}] [expr {{$i * 1.0}}] [expr {{$j * 1.0}}]
    }}
}}
for {{set j 0}} {{$j < 4}} {{incr j}} {{ fix [expr {{1 + 9*$j}}] 1 1 }}
nDMaterial ElasticIsotropic 1 1.0e4 0.2 1.0
set e 0
for {{set j 0}} {{$j < 3}} {{incr j}} {{
    for {{set i 0}} {{$i < 8}} {{incr i}} {{
        incr e
        set a [expr {{1 + $i + 9*$j}}]
        element quad $e $a [expr {{$a + 1}}] [expr {{$a + 10}}] [expr {{$a + 9}}] 1.0 PlaneStrain 1
    }}
}}
timeSeries Linear 1
pattern Plain 1 1 {{ load 36 1.0 0.0 }}
recorder ladruno "{rec_base}" -N displacement -E force
constraints Transformation
numberer Plain
system Mumps
test NormUnbalance 1.0e-8 10
algorithm Linear
integrator Newmark 0.5 0.25
analysis Transient
analyze 3 1.0e-3
fix 5 0 1
analyze 3 1.0e-3
remove recorders
wipe
exit
""",
        encoding="utf-8",
    )
    sp_env = _tcl_env(SP_EXE)
    sp_env["PATH"] = str(MPIEXEC.parent) + os.pathsep + str(SP_EXE.parent) + os.pathsep + sp_env.get("PATH", "")
    log_path = tmp_path / "sp2_g5.log"
    rc, timed_out, out = _run_in_job(
        [str(MPIEXEC), "-n", "2", str(SP_EXE), str(deck)],
        env=sp_env,
        log_path=log_path,
        timeout=30,
    )
    if timed_out:
        pytest.fail(f"2-process OpenSeesSP hung (>30s):\n{out}")
    assert rc == 0, f"2-process OpenSeesSP failed (rc={rc}):\n{out}"
    p0_candidates = sorted(tmp_path.glob("sp2_g5*.ladruno"))
    assert p0_candidates, f"No .ladruno output created:\n{out}"
    p0_file = next((p for p in p0_candidates if "part-0" in p.name or p.name == "sp2_g5.ladruno"), p0_candidates[0])
    with h5py.File(p0_file, "r") as hf:
        stages = [k for k in hf.keys() if k.startswith("MODEL_STAGE")]
    assert len(stages) == 1, f"Expected 1 MODEL_STAGE in {p0_file.name} after fix, got {len(stages)}: {stages}"


# ci-coverage: local-only -- needs OpenSeesSP and mpiexec
@pytest.mark.skipif(
    SP_EXE is None or MPIEXEC is None,
    reason="OpenSeesSP or mpiexec not found",
)
@pytest.mark.parametrize(
    "cmd_label,cmd_tcl",
    [
        ("reset", "reset"),
        ("isa_off", "InitialStateAnalysis on\nInitialStateAnalysis off"),
    ],
)
def test_r2_opensees_sp_two_processes_reset_and_isa_off(tmp_path, cmd_label, cmd_tcl):
    """R2 (#1592): PartitionedDomain::analysisStep propagates an analysis change
    from process 0 to all subdomains so 2-process OpenSeesSP with HHT does not
    hang after `reset` or `InitialStateAnalysis off`, and the second 5 steps
    reproduce the first 5 steps."""
    deck = tmp_path / f"sp2_{cmd_label}.tcl"
    deck.write_text(
        f"""
proc run_steps {{name}} {{
    set r {{}}
    for {{set k 0}} {{$k < 5}} {{incr k}} {{
        if {{[analyze 1 1.0e-3] != 0}} {{ puts "FAILED"; exit 1 }}
        lappend r [string trim [nodeDisp 36 1]]
    }}
    puts "ROW $name $r"
    flush stdout
}}
model basic -ndm 2 -ndf 2
for {{set k 0}} {{$k < 36}} {{incr k}} {{
    node [expr {{$k + 1}}] [expr {{double($k % 9)}}] [expr {{double($k / 9)}}]
}}
foreach n {{1 10 19 28}} {{ fix $n 1 1 }}
nDMaterial ElasticIsotropic 1 1.0e4 0.2 1.0
for {{set k 0}} {{$k < 24}} {{incr k}} {{
    set a [expr {{1 + $k % 8 + 9 * ($k / 8)}}]
    element quad [expr {{$k + 1}}] $a [expr {{$a + 1}}] [expr {{$a + 10}}] [expr {{$a + 9}}] 1.0 PlaneStrain 1
}}
timeSeries Constant 1
pattern Plain 1 1 {{ load 36 1.0 0.0 }}
constraints Transformation
numberer Plain
system Mumps
algorithm Linear
integrator HHT 0.9
analysis Transient
run_steps first
{cmd_tcl}
run_steps second
wipe
puts "DONE"
exit
""",
        encoding="utf-8",
    )
    sp_env = _tcl_env(SP_EXE)
    sp_env["PATH"] = str(MPIEXEC.parent) + os.pathsep + str(SP_EXE.parent) + os.pathsep + sp_env.get("PATH", "")
    log_path = tmp_path / f"sp2_{cmd_label}.log"
    rc, timed_out, out = _run_in_job(
        [str(MPIEXEC), "-n", "2", str(SP_EXE), str(deck)],
        env=sp_env,
        log_path=log_path,
        timeout=30,
    )
    if timed_out:
        pytest.fail(f"2-process OpenSeesSP ({cmd_label}) hung (>30s):\n{out}")
    assert rc == 0 and "DONE" in out, f"2-process OpenSeesSP ({cmd_label}) failed (rc={rc}):\n{out}"
    import re
    found = re.findall(r"ROW (\w+)((?: [-+.\de]+)+)", out)
    rows = {name: [float(x) for x in nums.split()] for name, nums in found}
    assert "first" in rows and "second" in rows and len(rows["first"]) == 5 and len(rows["second"]) == 5, (
        f"Missing ROW output ({cmd_label}):\n{out}"
    )
    ref_max = max(abs(x) for x in rows["first"])
    rel = max(abs(a - b) for a, b in zip(rows["first"], rows["second"])) / ref_max
    assert rel < 1.0e-9, f"2-process OpenSeesSP ({cmd_label}) mismatch rel={rel:.3e}: {rows}"


@pytest.mark.parametrize("kind", ["Truss", "TrussSection", "InertiaTruss"])
@pytest.mark.parametrize("order", ["oldfirst", "newfirst"])
def test_r3_truss_sendself_does_not_leak_initial_displacement(tmp_path, kind, order):
    """R3 (#1505): Truss, TrussSection, and InertiaTruss zero the initial-displacement
    slots in their static sendSelf buffer when an element has no initial displacement,
    so saving a truss added at a displaced node never leaks its offset into another
    truss in either save order."""
    db_path = (tmp_path / f"truss_{kind}_{order}").as_posix()
    code = f"""
import json, re, sys
ops.wipe()
ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.uniaxialMaterial('Elastic', 1, 100.0)
if {kind!r} == 'TrussSection':
    ops.section('Uniaxial', 1, 1, 'P')
for t, x in ((1, 0.0), (2, 1.0), (3, 0.0), (4, 1.0)):
    ops.node(t, x, 0.0 if t < 3 else 5.0)
for t in (1, 3):
    ops.fix(t, 1, 1)
for t in (2, 4):
    ops.fix(t, 0, 1)
old_tag, new_tag = (2, 1) if {order!r} == 'newfirst' else (1, 2)
def add_ele(tag, i, j):
    if {kind!r} == 'Truss':
        ops.element('Truss', tag, i, j, 1.0, 1)
    elif {kind!r} == 'TrussSection':
        ops.element('TrussSection', tag, i, j, 1)
    else:
        ops.element('InertiaTruss', tag, i, j, 2.0)
add_ele(old_tag, 3, 4)
ops.setNodeDisp(2, 1, 0.25, '-commit')
add_ele(new_tag, 1, 2)
ops.database('File', {db_path!r})
ops.save(1)
ops.wipe()
ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.database('File', {db_path!r})
ops.restore(1)
if {kind!r} in ('Truss', 'TrussSection'):
    ops.timeSeries('Constant', 1)
    ops.pattern('Plain', 1, 1)
    ops.load(2, 1.0, 0.0)
    ops.load(4, 1.0, 0.0)
    ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
    ops.algorithm('Newton'); ops.test('NormDispIncr', 1.0e-12, 20)
    ops.integrator('LoadControl', 1.0); ops.analysis('Static')
    assert ops.analyze(1) == 0
    print('RES', json.dumps({{'new': ops.nodeDisp(2, 1), 'old': ops.nodeDisp(4, 1)}}))
else:
    sys.stderr.write('<<OLD>>\\n'); sys.stderr.flush()
    ops.printModel('-ele', old_tag)
    sys.stderr.write('<<NEW>>\\n'); sys.stderr.flush()
    ops.printModel('-ele', new_tag)
    sys.stderr.write('<<END>>\\n'); sys.stderr.flush()
    print('RES', json.dumps({{'ok': True}}))
"""
    res = _run_py_sub(code)
    assert res.returncode == 0, res.stderr
    if kind in ("Truss", "TrussSection"):
        data = json.loads(res.stdout.split("RES ", 1)[1])
        assert data["new"] == pytest.approx(0.26, abs=1.0e-12), f"{kind} ({order}) new bar wrong: {data}"
        assert data["old"] == pytest.approx(0.01, abs=1.0e-12), f"{kind} ({order}) old bar leaked offset: {data}"
    else:
        old_blk = res.stderr.split("<<OLD>>", 1)[1].split("<<NEW>>", 1)[0]
        new_blk = res.stderr.split("<<NEW>>", 1)[1].split("<<END>>", 1)[0]
        assert "initialDisplacements: 0 0" in old_blk or "initialDisplacements:" not in old_blk, (
            f"InertiaTruss ({order}) old bar leaked initialDisplacements:\n{old_blk}"
        )
        assert "initialDisplacements: 0.25 0" in new_blk, (
            f"InertiaTruss ({order}) new bar lost initialDisplacements:\n{new_blk}"
        )


# ---------------------------------------------------------------------------
# Test 8 (R5): CentralDifferenceLadruno variable dt (#1528), including
# across a model change (R1)
# ---------------------------------------------------------------------------

def test_r5_cdl_variable_dt_and_across_model_change():
    """R5 (Test 8): #1528 script gives error < 1e-9 both directly and when an
    empty domainChange() occurs right before dt changes; a failed step never
    overwrites dt_old."""
    def run_pos(steps, change_before_second: bool = False) -> float:
        ops.wipe()
        ops.model("basic", "-ndm", 1, "-ndf", 1)
        ops.node(1, 0.0)
        ops.node(2, 1.0)
        ops.fix(1, 1)
        ops.mass(2, 2.0)
        ops.uniaxialMaterial("Elastic", 1, 1.0e-12)
        ops.element("truss", 1, 1, 2, 1.0, 1)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 2.0)
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system("Diagonal")
        ops.test("NormDispIncr", 1.0e-12, 1)
        ops.algorithm("Linear")
        ops.integrator("CentralDifferenceLadruno")
        ops.analysis("Transient", "-noWarnings")
        for idx, (n, dt) in enumerate(steps):
            if change_before_second and idx == 1:
                ops.domainChange()
            assert ops.analyze(n, dt) == 0
        return float(ops.nodeDisp(2, 1))

    try:
        u_same = run_pos([(20, 0.1)])
        u_chg = run_pos([(10, 0.1), (100, 0.01)], change_before_second=False)
        u_chg_dc = run_pos([(10, 0.1), (100, 0.01)], change_before_second=True)
        assert u_same == pytest.approx(2.0, abs=1e-9)
        assert abs(u_chg - u_same) < 1.0e-9, f"#1528 direct diff = {u_chg - u_same:+.6e}"
        assert abs(u_chg_dc - u_same) < 1.0e-9, f"#1528 + domainChange diff = {u_chg_dc - u_same:+.6e}"

        # Failed step (-cflAbort with dt=5.0) must NOT poison dt_old for the retry.
        # Mass damping distinguishes a clean fresh start from keeping dt_old=0.05 or 5.0.
        def run_abort(do_abort: bool) -> float:
            ops.wipe()
            ops.model("basic", "-ndm", 1, "-ndf", 1)
            ops.node(1, 0.0)
            ops.node(2, 1.0)
            ops.fix(1, 1)
            ops.mass(2, 1.0)
            ops.uniaxialMaterial("Elastic", 1, 100.0)
            ops.element("truss", 1, 1, 2, 1.0, 1, "-rho", 2.0)
            ops.rayleigh(2.0, 0.0, 0.0, 0.0)
            ops.timeSeries("Constant", 1)
            ops.pattern("Plain", 1, 1)
            ops.load(2, 1.0)
            ops.constraints("Plain")
            ops.numberer("Plain")
            ops.system("Diagonal")
            ops.algorithm("Linear")
            ops.integrator("CentralDifferenceLadruno", "-cflAbort")
            ops.analysis("Transient", "-noWarnings")
            assert ops.analyze(5, 0.05) == 0
            if do_abort:
                assert ops.analyze(1, 5.0) < 0  # aborted before commit; revertToLastStep clears dtOld
            else:
                ops.wipeAnalysis()
                ops.constraints("Plain")
                ops.numberer("Plain")
                ops.system("Diagonal")
                ops.algorithm("Linear")
                ops.integrator("CentralDifferenceLadruno", "-cflAbort")
                ops.analysis("Transient", "-noWarnings")
            assert ops.analyze(5, 0.02) == 0
            return float(ops.nodeDisp(2, 1))

        u_retry = run_abort(True)
        u_fresh = run_abort(False)
        assert u_retry == pytest.approx(u_fresh, rel=1e-12, abs=1e-15), (
            f"Retry after failed step drifted from fresh start: u_retry={u_retry} != u_fresh={u_fresh}"
        )
    finally:
        ops.wipe()
