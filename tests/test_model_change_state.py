"""
tests/test_model_change_state.py — Engine repairs for state over model changes (WP-1528).

Covers rules R1, R2, R4, and R5 (plain OpenSees models where no AEM is needed,
plus AEM wall coverage where specified; save-and-restore itself is owned by WP-1505):
  - R1: CentralDifferenceLadruno (and SMS subclasses) preserves half-step velocity,
        acceleration, dt_old, -divergence running-max KE, and -recompute step count
        across model changes when committed free-DOF (u, v) match bit for bit;
        works under Plain, Transformation, and LadrunoProjection (equalDOF) and
        is independent of numberer; starts anew on setNodeVel, new node, removed fix,
        reset, restore (including restore -> initialize -> analyze), or failed step.
  - R2: `reset` and `InitialStateAnalysis off` (Python and Tcl), when a transient
        analysis is active, call DirectIntegrationAnalysis::ladrunoDomainRestored(1, false)
        (after the integrator's own revertToStart() for `reset`), with no Domain
        counter bump, no extra MPCO stage, and no rebuild/unimplemented-revertToStart
        error. Nothing is done for a static analysis or when no transient analysis
        is active. Every transient integrator offered by Python and Tcl repeats the
        first run bit for bit (with the exceptions named in the WP-1528 quirk, such
        as the nine `_TP` integrators under a nonzero load at t = 0). ModifiedNewton
        and ExpressNewton implement domainChanged() for -factorOnce.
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
    if _ENV_BIN:
        for cand in (
            Path(_ENV_BIN).parent / "openseesmp" / exe_name,
            Path(_ENV_BIN) / exe_name,
        ):
            if cand.exists():
                return cand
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
    """Build a small 2D Mode-A cracking AEM wall for explicit R1/R2 checks."""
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
        # 1. CentralDifferenceSMS and CentralDifferenceSMSConsistent inherit R1
        #    with genuinely active mass scaling (truss chain with -rho so added mass > 0)
        def run_sms_chain(integ_args, with_changes: bool) -> tuple[np.ndarray, float]:
            ops.wipe()
            ops.model("basic", "-ndm", 2, "-ndf", 2)
            for i in range(1, 5):
                ops.node(i, float(i - 1), 0.0)
                ops.fix(i, 1 if i == 1 else 0, 1)
                if i > 1:
                    ops.mass(i, 1.0, 1.0)
            ops.uniaxialMaterial("Elastic", 1, 1.0e6)
            for i in range(1, 4):
                ops.element("Truss", i, i, i + 1, 1.0, 1, "-rho", 1.0)
            ops.rayleigh(5.0, 0.0, 0.0, 0.0)
            ops.timeSeries("Constant", 1)
            ops.pattern("Plain", 1, 1)
            ops.load(4, 1.0e4, 0.0)
            ops.constraints("Plain")
            ops.numberer("Plain")
            ops.system("Diagonal")
            ops.algorithm("Linear")
            ops.integrator(*integ_args)
            ops.analysis("Transient", "-noWarnings")
            for k in range(8):
                if with_changes and k > 0:
                    ops.domainChange()
                assert ops.analyze(10, 4.0e-4) == 0
            u = np.array([ops.nodeDisp(t, 1) for t in range(2, 5)], dtype=float)
            m2 = float(ops.nodeMass(2, 1))
            return u, m2

        # Element dt_cr for E=1e6, L=1, A=1, rho=1 is ~1.0e-3; dtTarget=2.5e-3 (~2.5x)
        ref_cdl, m2_cdl = run_sms_chain(("CentralDifferenceLadruno",), False)
        ref_sms, m2_sms = run_sms_chain(("CentralDifferenceSMS", 2.5e-3), False)
        chg_sms, _ = run_sms_chain(("CentralDifferenceSMS", 2.5e-3), True)
        assert m2_sms > m2_cdl + 0.5, f"CentralDifferenceSMS did not add mass: {m2_sms} vs {m2_cdl}"
        assert np.array_equal(chg_sms, ref_sms)

        ref_smsc, _ = run_sms_chain(("CentralDifferenceSMSConsistent", 2.5e-3), False)
        chg_smsc, _ = run_sms_chain(("CentralDifferenceSMSConsistent", 2.5e-3), True)
        assert float(np.max(np.abs(ref_smsc - ref_cdl))) > 1.0e-6 * float(np.max(np.abs(ref_cdl))), (
            "CentralDifferenceSMSConsistent matched unscaled CDL (no consistent mass added)"
        )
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


def test_r1_failed_ic_projection_does_not_corrupt_vhalf():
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


def test_r1_initialize_after_refused_step_or_reset_does_not_arm_preservation():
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


def test_r1_verbose_cfl_warning_after_kept_change():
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
def test_r1_parallel_soe_starts_anew_without_hanging(tmp_path):
    """R1 (#1591): with a parallel LinearSOE (system Mumps on 2 ranks) and uneven
    ghost nodes across ranks, an empty domainChange starts all ranks anew
    instead of letting one rank keep state while another runs the starter
    (which hung the parallel solve). Uses a Windows Job Object (or POSIX process
    group) so a hang never leaves orphaned OpenSeesMP ranks running."""
    deck = tmp_path / "mp2_ghost.tcl"
    out_prefix = (tmp_path / "mp2_ghost_rank").as_posix()
    deck.write_text(
        f"""
set np [getNP]; set pid [getPID]
model BasicBuilder -ndm 1 -ndf 1
set lo 1; set hi 5; set elo 1; set ehi 4
if {{$np == 2}} {{
    if {{$pid == 0}} {{ set ehi 2 }} else {{ set lo 3; set elo 3 }}
}}
for {{set i $lo}} {{$i <= $hi}} {{incr i}} {{ node $i [expr {{$i - 1.0}}] }}
if {{$lo == 1}} {{ fix 1 1 }}
if {{$hi == 5}} {{ fix 5 1 }}
foreach n {{2 3 4}} {{
    set c 0
    if {{$np == 1}} {{ set c 1.0 }} elseif {{$n >= $lo && $n <= $hi}} {{
        if {{$n == 2}} {{ set c 1.0 }} else {{ set c 0.5 }}
    }}
    if {{$c > 0}} {{ mass $n $c }}
}}
uniaxialMaterial Elastic 1 100.0
for {{set i $elo}} {{$i <= $ehi}} {{incr i}} {{ element truss $i $i [expr {{$i + 1}}] 1.0 1 }}
rayleigh 0.5 0.0 0.0 0.0
timeSeries Constant 1
pattern Plain 1 1 {{
    if {{$lo == 1}} {{ load 2 10.0 }}
    if {{$lo == 3 || $np == 1}} {{ load 4 -3.0 }}
}}
constraints Plain
numberer ParallelPlain
system Mumps
algorithm Linear
integrator CentralDifferenceLadruno
analysis Transient
analyze 20 0.01
domainChange
set rc [analyze 20 0.01]
set fd [open "{out_prefix}_${{pid}}.txt" w]
if {{$pid == 0}} {{
    puts $fd "MP_RES $pid $rc [format %.17g [nodeDisp 2 1]]"
}} else {{
    puts $fd "MP_RES $pid $rc [format %.17g [nodeDisp 4 1]]"
}}
close $fd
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
    by_rank = {}
    for pid in (0, 1):
        rank_file = tmp_path / f"mp2_ghost_rank_{pid}.txt"
        assert rank_file.exists(), f"Missing rank {pid} output file:\n{out}"
        lines = [
            ln.strip()
            for ln in rank_file.read_text(encoding="utf-8").splitlines()
            if ln.strip().startswith("MP_RES ")
        ]
        assert len(lines) == 1, f"Expected 1 rank {pid} report, got {lines}\n{out}"
        parts = lines[0].split()
        by_rank[int(parts[1])] = (int(parts[2]), float(parts[3]))
    assert by_rank[0][0] == 0 and by_rank[1][0] == 0, f"Rank failed: {by_rank}"
    assert by_rank[0][1] == pytest.approx(0.068624020826193302, rel=1e-10, abs=1e-12)


def test_r1_cdl_restore_and_initialize_starts_anew(tmp_path):
    """R1 (#1591): CentralDifferenceLadruno and its two mass-scaling subclasses
    (with active mass scaling from truss -rho) override ladrunoDomainRestored()
    so a restore starts anew even when the restored committed (u, v) match the
    prior commit bit for bit, including when `initialize` (before or after a
    model change) sits between `restore` and `analyze`. Saves AFTER step 1 so
    CentralDifferenceSMS's injected mass is part of the saved state."""
    # E=1000, A=1, L=1, rho=1 -> element dt_cr ~ 0.0316; dtTarget=0.08 (~2.5x)
    cases = [
        ("CentralDifferenceLadruno", ()),
        ("CentralDifferenceSMS", (0.08,)),
        ("CentralDifferenceSMSConsistent", (0.08,)),
    ]
    fresh_by_name = {}
    try:
        for integ_name, integ_args in cases:
            results = {}
            node_mass_after = None
            for mode in ("fresh", "restore_only", "restore_init", "restore_chg_init", "restore_init_chg"):
                db = str(tmp_path / f"cdl_rest_{integ_name}_{mode}")
                ops.wipe()
                ops.model("basic", "-ndm", 2, "-ndf", 2)
                ops.node(1, 0.0, 0.0)
                ops.node(2, 1.0, 0.0)
                ops.fix(1, 1, 1)
                ops.fix(2, 0, 1)
                ops.mass(2, 1.0, 1.0)
                ops.uniaxialMaterial("Elastic", 1, 1000.0)
                ops.element("Truss", 1, 1, 2, 1.0, 1, "-rho", 1.0)
                ops.timeSeries(
                    "Path", 1,
                    "-time", 0.0, 0.001, 0.002, 0.003, 0.004, 1.0,
                    "-values", 0.0, 0.0, 100.0, 0.0, 0.0, 0.0,
                )
                ops.pattern("Plain", 1, 1)
                ops.load(2, 1.0, 0.0)
                ops.constraints("Plain")
                ops.numberer("Plain")
                ops.system("Diagonal")
                ops.algorithm("Linear")
                ops.integrator(integ_name, *integ_args)
                ops.analysis("Transient", "-noWarnings")
                # Step 1 at zero load so domainChanged() (and SMS mass injection) runs before save
                assert ops.analyze(1, 0.001) == 0
                if mode == "fresh":
                    node_mass_after = float(ops.nodeMass(2, 1))
                ops.setTime(0.002)
                ops.database("File", db)
                ops.save(1)
                # Step at zero load: committed (u, v) = (0, 0) while firstStep=false, hasLastCommitted=true
                ops.setTime(0.003)
                assert ops.analyze(1, 0.001) == 0
                ops.restore(1)
                if mode == "fresh":
                    ops.wipeAnalysis()
                    ops.constraints("Plain")
                    ops.numberer("Plain")
                    ops.system("Diagonal")
                    ops.algorithm("Linear")
                    ops.integrator(integ_name, *integ_args)
                    ops.analysis("Transient", "-noWarnings")
                elif mode == "restore_init":
                    ops.initialize()
                elif mode == "restore_chg_init":
                    ops.node(99, 9.0, 0.0)
                    ops.fix(99, 1, 1)
                    ops.initialize()
                elif mode == "restore_init_chg":
                    ops.initialize()
                    ops.node(99, 9.0, 0.0)
                    ops.fix(99, 1, 1)
                assert ops.analyze(5, 0.001) == 0
                results[mode] = (ops.nodeDisp(2, 1), ops.nodeVel(2, 1), ops.nodeAccel(2, 1))
            ref = results["fresh"]
            fresh_by_name[integ_name] = ref
            assert abs(ref[0]) > 1.0e-5
            if integ_name == "CentralDifferenceSMS":
                assert node_mass_after > 1.5, f"SMS did not add nodal mass: {node_mass_after}"
            for mode in ("restore_only", "restore_init", "restore_chg_init", "restore_init_chg"):
                assert results[mode] == ref, f"{integ_name} ({mode}): got {results[mode]} != fresh {ref}"
        assert abs(fresh_by_name["CentralDifferenceSMSConsistent"][0] - fresh_by_name["CentralDifferenceLadruno"][0]) > 1.0e-6, (
            f"SMSConsistent matched unscaled CDL: {fresh_by_name}"
        )
    finally:
        ops.wipe()


# ---------------------------------------------------------------------------
# R2: reset and InitialStateAnalysis off (Python, Tcl, and OpenSeesMP)
# ---------------------------------------------------------------------------

_ALL_TRANSIENT_INTEGRATORS = [
    ("Newmark", ("Newmark", 0.5, 0.25), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("Newmark_ModN_f1", ("Newmark", 0.5, 0.25), True, ("ModifiedNewton", "-factorOnce"), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("Newmark_ExpN_f1", ("Newmark", 0.5, 0.25), True, ("ExpressNewton", 2, 1.0, "-initialTangent", "-factorOnce"), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("Newmark_Lin_f1", ("Newmark", 0.5, 0.25), True, ("Linear", "-factorOnce"), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("Newmark1", ("Newmark1", 0.5, 0.25), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("TRBDF2", ("TRBDF2",), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("TRBDF3", ("TRBDF3",), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("Houbolt", ("Houbolt",), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("BackwardEuler", ("BackwardEuler",), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("NewmarkExplicit", ("NewmarkExplicit", 0.5), True, ("Linear",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.0005, True),
    ("NewmarkHSIncrLimit", ("NewmarkHSIncrLimit", 0.5, 0.25, 1.0e3), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("NewmarkHSIncrReduct", ("NewmarkHSIncrReduct", 0.5, 0.25, 0.5), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("NewmarkHSFixedNumIter", ("NewmarkHSFixedNumIter", 0.5, 0.25, "-polyOrder", 3), False, ("Newton",), "BandGeneral", ("FixedNumIter", 2), 0.002, True),
    ("HHT", ("HHT", 0.8), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("LadrunoHHT", ("LadrunoHHT", 0.8), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("LadrunoGeneralizedAlpha", ("LadrunoGeneralizedAlpha", 0.9, 0.8), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("HHT_TP", ("HHT_TP", 0.8), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("HHTGeneralized", ("HHTGeneralized", 0.8), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("HHTGeneralized_TP", ("HHTGeneralized_TP", 0.8), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("HHTExplicit", ("HHTExplicit", 0.8), True, ("Linear",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.0005, True),
    ("HHTExplicit_TP", ("HHTExplicit_TP", 0.8), True, ("Linear",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.0005, True),
    ("HHTGeneralizedExplicit", ("HHTGeneralizedExplicit", 0.8, 0.6), True, ("Linear",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.0005, True),
    ("HHTGeneralizedExplicit_TP", ("HHTGeneralizedExplicit_TP", 0.8, 0.6), True, ("Linear",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.0005, True),
    ("HHTHSIncrLimit", ("HHTHSIncrLimit", 0.8, 1.0e3), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("HHTHSIncrLimit_TP", ("HHTHSIncrLimit_TP", 0.8, 1.0e3), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("HHTHSIncrReduct", ("HHTHSIncrReduct", 0.8, 0.5), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("HHTHSIncrReduct_TP", ("HHTHSIncrReduct_TP", 0.8, 0.5), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("HHTHSFixedNumIter", ("HHTHSFixedNumIter", 0.8, "-polyOrder", 3), False, ("Newton",), "BandGeneral", ("FixedNumIter", 2), 0.002, True),
    ("HHTHSFixedNumIter_TP", ("HHTHSFixedNumIter_TP", 0.8), True, ("Linear",), "BandGeneral", ("FixedNumIter", 2), 0.002, True),
    ("GeneralizedAlpha", ("GeneralizedAlpha", 0.9, 0.8), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("KRAlphaExplicit", ("KRAlphaExplicit", 0.8), True, ("Linear", "-factorOnce"), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.0005, True),
    ("KRAlphaExplicit_TP", ("KRAlphaExplicit_TP", 0.8), True, ("Linear",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.0005, True),
    ("AlphaOS", ("AlphaOS", 0.8), True, ("Linear",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.001, True),
    ("AlphaOS_TP", ("AlphaOS_TP", 0.8), True, ("Linear",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.001, True),
    ("AlphaOSGeneralized", ("AlphaOSGeneralized", 0.8), True, ("Linear",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.001, True),
    ("AlphaOSGeneralized_TP", ("AlphaOSGeneralized_TP", 0.8), True, ("Linear",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.001, True),
    ("Collocation", ("Collocation", 1.4), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("CollocationHSIncrReduct", ("CollocationHSIncrReduct", 1.4, 0.5), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("CollocationHSIncrLimit", ("CollocationHSIncrLimit", 1.4, 1.0e3), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("CollocationHSFixedNumIter", ("CollocationHSFixedNumIter", 1.4, "-polyOrder", 3), False, ("Newton",), "BandGeneral", ("FixedNumIter", 2), 0.002, True),
    ("WilsonTheta", ("WilsonTheta", 1.42), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("CentralDifference", ("CentralDifference",), True, ("Linear",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.0005, True),
    ("CentralDifferenceAlternative", ("CentralDifferenceAlternative",), True, ("Linear",), "Diagonal", ("NormDispIncr", 1.0e-12, 50), 0.0005, False),
    ("CentralDifferenceNoDamping", ("CentralDifferenceNoDamping",), True, ("Linear",), "Diagonal", ("NormDispIncr", 1.0e-12, 50), 0.0005, False),
    ("ExplicitDifference", ("ExplicitDifference",), True, ("Linear",), "Diagonal", ("NormDispIncr", 1.0e-12, 50), 0.0005, False),
    ("ExplicitBathe", ("ExplicitBathe", 0.54), True, ("Linear",), "Diagonal", ("NormDispIncr", 1.0e-12, 50), 0.0005, False),
    ("ExplicitBatheLNVD", ("ExplicitBatheLNVD", 0.54, 0.05), True, ("Linear",), "Diagonal", ("NormDispIncr", 1.0e-12, 50), 0.0005, False),
    ("CentralDifferenceLadruno", ("CentralDifferenceLadruno",), True, ("Linear",), "Diagonal", ("NormDispIncr", 1.0e-12, 50), 0.0005, True),
    ("CentralDifferenceSMS", ("CentralDifferenceSMS", 0.08), True, ("Linear",), "Diagonal", ("NormDispIncr", 1.0e-12, 50), 0.0005, True),
    ("CentralDifferenceSMSConsistent", ("CentralDifferenceSMSConsistent", 0.08), True, ("Linear",), "Diagonal", ("NormDispIncr", 1.0e-12, 50), 0.0005, True),
    ("ExplicitBatheSMS", ("ExplicitBatheSMS", 0.54, 0.08), True, ("Linear",), "Diagonal", ("NormDispIncr", 1.0e-12, 50), 0.0005, False),
    ("ExplicitBatheSMSConsistent", ("ExplicitBatheSMSConsistent", 0.54, 0.08), True, ("Linear",), "Diagonal", ("NormDispIncr", 1.0e-12, 50), 0.0005, False),
    ("ExplicitBatheLNVDSMS", ("ExplicitBatheLNVDSMS", 0.54, 0.05, 0.08), True, ("Linear",), "Diagonal", ("NormDispIncr", 1.0e-12, 50), 0.0005, False),
    ("ExplicitBatheLNVDSMSConsistent", ("ExplicitBatheLNVDSMSConsistent", 0.54, 0.05, 0.08), True, ("Linear",), "Diagonal", ("NormDispIncr", 1.0e-12, 50), 0.0005, False),
    ("LadrunoDynamicRelaxation", ("LadrunoDynamicRelaxation",), True, ("Linear",), "Diagonal", ("NormDispIncr", 1.0e-12, 50), 0.0005, False),
]

_PY_EXTRA_TRANSIENT_INTEGRATORS = [
    ("Bathe", ("Bathe",), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
    ("Bathe3", ("Bathe3",), False, ("Newton",), "BandGeneral", ("NormDispIncr", 1.0e-12, 50), 0.002, True),
]

_TCL_EXTRA_TRANSIENT_INTEGRATORS = [
    ("ExplicitDifferenceStatic", ("ExplicitDifferenceStatic",), True, ("Linear",), "Diagonal", ("NormDispIncr", 1.0e-12, 50), 0.0005, False),
]

# These nine _TP integrators form the unbalance at t = 0 before loads are applied,
# so under a nonzero load at t = 0 their first run begins wrong on every build.
_TP_ZERO_TIME_LOAD_EXCEPTIONS = {
    "HHT_TP",
    "HHTGeneralized_TP",
    "HHTExplicit_TP",
    "HHTGeneralizedExplicit_TP",
    "HHTHSIncrLimit_TP",
    "HHTHSIncrReduct_TP",
    "HHTHSFixedNumIter_TP",
    "AlphaOS_TP",
    "AlphaOSGeneralized_TP",
}


def test_r2_all_transient_integrators_repeat_first_run_python(tmp_path):
    """R2 (#1592): every transient integrator offered by Python (incl. Bathe,
    Bathe3, active SMS/SMSConsistent mass scaling, and -factorOnce algorithms),
    59 steps, both `reset` and `InitialStateAnalysis off`, with both a sine load
    (zero at t = 0) and a constant load (nonzero at t = 0): repeats the first
    run bit for bit (except the nine _TP integrators under a constant load,
    which are compared bit for bit against a fresh model that gets `reset`
    before its first step), emits neither 'ERROR' nor 'not yet implemented' nor
    'again', and keeps a single MPCO stage. CentralDifferenceNoDamping stays
    silent on reset/ISA off while still warning on restore. Static analysis and
    unused transient integrators are unaffected (and `reset` without an active
    transient analysis still prints the unimplemented-revertToStart line)."""
    mpco_dir = tmp_path / "mpco_py"
    mpco_dir.mkdir()
    db_cdnd = tmp_path / "db_cdnd"
    py_cases = _ALL_TRANSIENT_INTEGRATORS + _PY_EXTRA_TRANSIENT_INTEGRATORS
    cases_json = json.dumps(py_cases)
    tp_exc_json = json.dumps(sorted(_TP_ZERO_TIME_LOAD_EXCEPTIONS))
    code = f"""
import h5py
from pathlib import Path
CASES = json.loads({cases_json!r})
TP_EXC = set(json.loads({tp_exc_json!r}))
mpco_dir = Path({str(mpco_dir)!r})

def build_model(linear, damped, load_kind):
    ops.wipe()
    ops.model('basic', '-ndm', 2, '-ndf', 2)
    ops.node(1, 0.0, 0.0); ops.node(2, 1.0, 0.0); ops.node(3, 2.0, 0.0)
    ops.fix(1, 1, 1); ops.fix(2, 0, 1); ops.fix(3, 0, 1)
    ops.mass(2, 1.0, 1.0); ops.mass(3, 1.2, 1.0)
    if linear:
        ops.uniaxialMaterial('Elastic', 1, 1.0e3)
    else:
        ops.uniaxialMaterial('Steel01', 1, 15.0, 1.0e3, 0.05)
    ops.element('Truss', 1, 1, 2, 1.0, 1, '-rho', 1.0)
    ops.element('Truss', 2, 2, 3, 1.0, 1, '-rho', 1.0)
    if damped:
        ops.rayleigh(0.05, 0.0, 0.002, 0.0)
    if load_kind == 'sine':
        ops.timeSeries('Trig', 1, 0.0, 10.0, 0.5)
    else:
        ops.timeSeries('Constant', 1)
    ops.pattern('Plain', 1, 1)
    ops.load(2, 30.0, 0.0); ops.load(3, 50.0, 0.0)

def state_vec():
    return [
        ops.getTime(),
        ops.nodeDisp(2, 1), ops.nodeVel(2, 1), ops.nodeAccel(2, 1),
        ops.nodeDisp(3, 1), ops.nodeVel(3, 1), ops.nodeAccel(3, 1),
    ]

sine_last = {{}}
for load_kind in ('sine', 'constant'):
    for name, iargs, lin, aargs, sysname, targs, dt, damped in CASES:
        for cmd in ('reset', 'isa_off'):
            use_lin = True if cmd == 'isa_off' else lin
            build_model(use_lin, damped, load_kind)
            ops.constraints('Plain'); ops.numberer('Plain'); ops.system(sysname)
            ops.test(*targs); ops.algorithm(*aargs); ops.integrator(*iargs)
            ops.analysis('Transient', '-noWarnings')
            mpco_prefix = None
            if load_kind == 'sine' and name in ('Newmark', 'HHT', 'TRBDF3', 'HHT_TP', 'CentralDifferenceLadruno', 'CentralDifferenceNoDamping'):
                mpco_prefix = str(mpco_dir / f'{{name}}_{{cmd}}')
                ops.recorder('mpco', mpco_prefix, '-N', 'displacement')
            if cmd == 'isa_off':
                ops.InitialStateAnalysis('on')
            first = []
            for _ in range(59):
                assert ops.analyze(1, dt) == 0, (load_kind, name, cmd, 'first')
                first.append(state_vec())
            if load_kind == 'sine' and cmd == 'reset':
                if name == 'CentralDifferenceSMS':
                    assert ops.nodeMass(2, 1) > 1.5, f'SMS added no mass: {{ops.nodeMass(2, 1)}}'
                if name in ('CentralDifferenceLadruno', 'CentralDifferenceSMSConsistent'):
                    sine_last[name] = first[-1][1]
            if cmd == 'reset':
                ops.reset()
            else:
                ops.InitialStateAnalysis('off')
            ops.setTime(0.0)
            second = []
            for _ in range(59):
                assert ops.analyze(1, dt) == 0, (load_kind, name, cmd, 'second')
                second.append(state_vec())
            if load_kind == 'constant' and name in TP_EXC:
                # Reference: fresh model that receives `reset` before its first step
                build_model(use_lin, damped, load_kind)
                ops.constraints('Plain'); ops.numberer('Plain'); ops.system(sysname)
                ops.test(*targs); ops.algorithm(*aargs); ops.integrator(*iargs)
                ops.analysis('Transient', '-noWarnings')
                ops.reset()
                ops.setTime(0.0)
                ref_tp = []
                for _ in range(59):
                    assert ops.analyze(1, dt) == 0, (load_kind, name, cmd, 'tp_ref')
                    ref_tp.append(state_vec())
                assert second == ref_tp, f'{{name}} ({{cmd}}, constant) != fresh-after-reset'
            else:
                assert first == second, f'{{name}} ({{cmd}}, {{load_kind}}) not bit-identical'
            ops.wipe()
            if mpco_prefix is not None:
                with h5py.File(mpco_prefix + '.mpco', 'r') as hf:
                    stages = [k for k in hf.keys() if k.startswith('MODEL_STAGE')]
                assert len(stages) == 1, f'{{name}} ({{cmd}}) opened {{len(stages)}} MPCO stages'

assert abs(sine_last['CentralDifferenceSMSConsistent'] - sine_last['CentralDifferenceLadruno']) > 1.0e-6, (
    f'SMSConsistent matched unscaled CDL: {{sine_last}}'
)
print('PY_ALL_OK', len(CASES))
"""
    res = _run_py_sub(code, timeout=240)
    assert res.returncode == 0, f"Python all-integrators failed:\n{res.stdout}\n{res.stderr}"
    assert f"PY_ALL_OK {len(py_cases)}" in res.stdout
    err_low = res.stderr.lower()
    assert "error" not in err_low, f"Unexpected ERROR in stderr:\n{res.stderr}"
    assert "not yet implemented" not in err_low, f"Unexpected unimplemented message in stderr:\n{res.stderr}"
    assert "again" not in err_low, f"Unexpected 'again' message in stderr:\n{res.stderr}"
    assert "warning restore" not in err_low, f"Unexpected restore warning:\n{res.stderr}"
    assert "a database does not hold its velocity at half a step" not in err_low, (
        f"CentralDifferenceNoDamping warned on reset/ISA off:\n{res.stderr}"
    )

    # Unused transient integrator or static analysis active: reset prints the hint
    # when revertToStart() is unimplemented (Houbolt) and stays clean for static steps
    code_unhandled = """
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.node(1, 0.0, 0.0); ops.node(2, 1.0, 0.0)
ops.fix(1, 1, 1); ops.fix(2, 0, 1); ops.mass(2, 1.0, 1.0)
ops.uniaxialMaterial('Elastic', 1, 1.0e3); ops.element('Truss', 1, 1, 2, 1.0, 1)
ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(2, 10.0, 0.0)
ops.integrator('Houbolt')
ops.reset()
ops.InitialStateAnalysis('on'); ops.InitialStateAnalysis('off')
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('BandGeneral')
ops.test('NormDispIncr', 1.0e-12, 20); ops.algorithm('Newton')
ops.integrator('LoadControl', 0.1); ops.analysis('Static')
assert ops.analyze(3) == 0
ops.reset(); ops.setTime(0.0)
assert ops.analyze(3) == 0
ops.wipe()
"""
    res_unh = _run_py_sub(code_unhandled)
    assert res_unh.returncode == 0, res_unh.stderr
    assert res_unh.stderr.count("ERROR: revertToStart() method not yet implemented ") == 2, (
        f"Expected unimplemented-revertToStart line twice (no analysis + static analysis):\n{res_unh.stderr}"
    )

    # Confirm CentralDifferenceNoDamping STILL emits its exact warning on restore
    code_cdnd = f"""
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.node(1, 0.0, 0.0); ops.node(2, 1.0, 0.0)
ops.fix(1, 1, 1); ops.fix(2, 0, 1); ops.mass(2, 1.0, 1.0)
ops.uniaxialMaterial('Elastic', 1, 1.0e3); ops.element('Truss', 1, 1, 2, 1.0, 1)
ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1); ops.load(2, 1.0, 0.0)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('Diagonal')
ops.algorithm('Linear'); ops.integrator('CentralDifferenceNoDamping')
ops.analysis('Transient', '-noWarnings')
assert ops.analyze(5, 0.001) == 0
ops.database('File', {str(db_cdnd)!r}); ops.save(1)
assert ops.analyze(5, 0.001) == 0
ops.restore(1)
ops.wipe()
"""
    res_cdnd = _run_py_sub(code_cdnd)
    assert res_cdnd.returncode == 0, res_cdnd.stderr
    assert (
        "WARNING restore - CentralDifferenceNoDamping: a database does not hold its velocity at half a step."
        " The run goes on with the committed nodal velocity in its place"
    ) in res_cdnd.stderr


@pytest.mark.skipif(
    TCL_EXE is None,
    reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)",
)
def test_r2_all_transient_integrators_repeat_first_run_tcl(tmp_path):
    """R2 (#1592, Tcl): every transient integrator offered by classic Tcl (incl.
    ExplicitDifferenceStatic, active SMS/SMSConsistent mass scaling, and
    -factorOnce algorithms), 59 steps, both `reset` and `InitialStateAnalysis off`,
    under both sine and constant loads: repeats bit for bit (with the nine _TP
    constant-load exceptions compared against a fresh model with `reset` before
    step 1), emits neither 'ERROR' nor 'not yet implemented' nor 'again', and
    keeps a single MPCO stage."""
    mpco_dir = tmp_path / "mpco_tcl"
    mpco_dir.mkdir()
    tcl_cases = _ALL_TRANSIENT_INTEGRATORS + _TCL_EXTRA_TRANSIENT_INTEGRATORS
    tp_list = " ".join(sorted(_TP_ZERO_TIME_LOAD_EXCEPTIONS))
    lines = [
        f"set TP_EXC {{{tp_list}}}",
        "proc build_model {linear damped load_kind} {",
        "    wipe",
        "    model basic -ndm 2 -ndf 2",
        "    node 1 0.0 0.0; node 2 1.0 0.0; node 3 2.0 0.0",
        "    fix 1 1 1; fix 2 0 1; fix 3 0 1",
        "    mass 2 1.0 1.0; mass 3 1.2 1.0",
        "    if {$linear} { uniaxialMaterial Elastic 1 1.0e3 } else { uniaxialMaterial Steel01 1 15.0 1.0e3 0.05 }",
        "    element Truss 1 1 2 1.0 1 -rho 1.0",
        "    element Truss 2 2 3 1.0 1 -rho 1.0",
        "    if {$damped} { rayleigh 0.05 0.0 0.002 0.0 }",
        '    if {$load_kind eq "sine"} { timeSeries Trig 1 0.0 10.0 0.5 } else { timeSeries Constant 1 }',
        "    pattern Plain 1 1 { load 2 30.0 0.0; load 3 50.0 0.0 }",
        "}",
        "proc state_str {} {",
        '    return [format "%.17g %.17g %.17g %.17g %.17g %.17g %.17g" [getTime] [nodeDisp 2 1] [nodeVel 2 1] [nodeAccel 2 1] [nodeDisp 3 1] [nodeVel 3 1] [nodeAccel 3 1]]',
        "}",
        "set u_cdl_sine 0.0",
        "set u_smsc_sine 0.0",
        "proc run_case {label integ_cmd lin algo_cmd sys_cmd test_cmd dt damped mpco_base} {",
        "    global TP_EXC u_cdl_sine u_smsc_sine",
        '    foreach load_kind {sine constant} {',
        '        foreach cmd {reset isa_off} {',
        '            set use_lin [expr {$cmd eq "isa_off" ? 1 : $lin}]',
        "            build_model $use_lin $damped $load_kind",
        "            constraints Plain; numberer Plain",
        "            eval $sys_cmd; eval $test_cmd; eval $algo_cmd; eval $integ_cmd",
        "            analysis Transient -noWarnings",
        '            if {$load_kind eq "sine" && $mpco_base ne ""} { recorder mpco "${mpco_base}_${cmd}" -N displacement }',
        '            if {$cmd eq "isa_off"} { InitialStateAnalysis on }',
        "            set first {}",
        "            for {set k 0} {$k < 59} {incr k} {",
        '                if {[analyze 1 $dt] != 0} { puts "FAIL1 $label $load_kind $cmd $k"; exit 2 }',
        "                lappend first [state_str]",
        "            }",
        '            if {$load_kind eq "sine" && $cmd eq "reset"} {',
        '                if {$label eq "CentralDifferenceSMS"} {',
        '                    if {[nodeMass 2 1] <= 1.5} { puts "SMS_NO_MASS [nodeMass 2 1]"; exit 5 }',
        "                }",
        '                if {$label eq "CentralDifferenceLadruno"} { set u_cdl_sine [nodeDisp 2 1] }',
        '                if {$label eq "CentralDifferenceSMSConsistent"} { set u_smsc_sine [nodeDisp 2 1] }',
        "            }",
        '            if {$cmd eq "reset"} { reset } else { InitialStateAnalysis off }',
        "            setTime 0.0",
        "            set second {}",
        "            for {set k 0} {$k < 59} {incr k} {",
        '                if {[analyze 1 $dt] != 0} { puts "FAIL2 $label $load_kind $cmd $k"; exit 3 }',
        "                lappend second [state_str]",
        "            }",
        '            if {$load_kind eq "constant" && [lsearch -exact $TP_EXC $label] >= 0} {',
        "                build_model $use_lin $damped $load_kind",
        "                constraints Plain; numberer Plain",
        "                eval $sys_cmd; eval $test_cmd; eval $algo_cmd; eval $integ_cmd",
        "                analysis Transient -noWarnings",
        "                reset; setTime 0.0",
        "                set ref_tp {}",
        "                for {set k 0} {$k < 59} {incr k} {",
        '                    if {[analyze 1 $dt] != 0} { puts "FAIL_TP $label $cmd $k"; exit 6 }',
        "                    lappend ref_tp [state_str]",
        "                }",
        "                if {$second ne $ref_tp} {",
        '                    puts "MISMATCH_TP $label $cmd"',
        "                    exit 4",
        "                }",
        "            } else {",
        "                if {$first ne $second} {",
        '                    puts "MISMATCH $label $load_kind $cmd"',
        "                    exit 4",
        "                }",
        "            }",
        "            wipe",
        "        }",
        "    }",
        "}",
    ]
    mpco_checked = []
    for name, iargs, lin, aargs, sysname, targs, dt, damped in tcl_cases:
        icmd = "integrator " + " ".join(str(x) for x in iargs)
        acmd = "algorithm " + " ".join(str(x) for x in aargs)
        tcmd = "test " + " ".join(str(x) for x in targs)
        scmd = f"system {sysname}"
        mpco_base = ""
        if name in ("Newmark", "HHT", "TRBDF3", "HHT_TP", "CentralDifferenceLadruno", "CentralDifferenceNoDamping"):
            mpco_base = (mpco_dir / name).as_posix()
            mpco_checked.append(name)
        lines.append(
            f'run_case {name} {{{icmd}}} {1 if lin else 0} {{{acmd}}} {{{scmd}}} {{{tcmd}}} {dt} {1 if damped else 0} "{mpco_base}"'
        )
    lines.append('if {abs($u_smsc_sine - $u_cdl_sine) <= 1.0e-6} { puts "SMSC_NO_DIFF $u_smsc_sine $u_cdl_sine"; exit 7 }')
    lines.append(f'puts "TCL_ALL_OK {len(tcl_cases)}"')
    lines.append("exit")

    tcl_file = tmp_path / "r2_all_transient_tcl.tcl"
    tcl_file.write_text("\n".join(lines) + "\n", encoding="utf-8")
    proc = subprocess.run(
        [str(TCL_EXE), str(tcl_file)],
        capture_output=True,
        text=True,
        env=_tcl_env(TCL_EXE),
        stdin=subprocess.DEVNULL,
        timeout=240,
    )
    combined = proc.stdout + "\n" + proc.stderr
    assert proc.returncode == 0, f"Tcl all-integrators failed (rc={proc.returncode}):\n{combined}"
    assert f"TCL_ALL_OK {len(tcl_cases)}" in combined
    comb_low = combined.lower()
    assert "error" not in comb_low, f"Unexpected ERROR in Tcl output:\n{combined}"
    assert "not yet implemented" not in comb_low, f"Unexpected unimplemented message in Tcl:\n{combined}"
    assert "again" not in comb_low, f"Unexpected 'again' message in Tcl:\n{combined}"
    assert "warning restore" not in comb_low, f"Unexpected restore warning in Tcl:\n{combined}"
    assert "a database does not hold its velocity at half a step" not in comb_low
    for name in mpco_checked:
        for cmd in ("reset", "isa_off"):
            with h5py.File(mpco_dir / f"{name}_{cmd}.mpco", "r") as hf:
                stages = [k for k in hf.keys() if k.startswith("MODEL_STAGE")]
            assert len(stages) == 1, f"Tcl {name} ({cmd}) opened {len(stages)} MPCO stages"

    # Tcl unhandled reset (no active transient analysis + Houbolt) still prints the exact hint
    tcl_unh = tmp_path / "r2_unhandled_tcl.tcl"
    tcl_unh.write_text(
        """
model basic -ndm 2 -ndf 2
node 1 0.0 0.0; node 2 1.0 0.0
fix 1 1 1; fix 2 0 1; mass 2 1.0 1.0
uniaxialMaterial Elastic 1 1.0e3; element Truss 1 1 2 1.0 1
integrator Houbolt
reset
wipe
exit
""",
        encoding="utf-8",
    )
    p_unh = subprocess.run(
        [str(TCL_EXE), str(tcl_unh)],
        capture_output=True,
        text=True,
        env=_tcl_env(TCL_EXE),
        stdin=subprocess.DEVNULL,
        timeout=30,
    )
    unh_out = p_unh.stdout + "\n" + p_unh.stderr
    assert p_unh.returncode == 0, unh_out
    assert "ERROR: revertToStart() method not yet implemented " in unh_out


def test_r2_aem_principal_after_reset_matches_fresh_model():
    """R2 (#1592): an AEM model with -principal repeats a fresh model bit for bit
    after `reset` without needing Domain::domainChange() or markDirty()."""
    def run_aem(do_reset: bool):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        L = 0.2
        t = 0.2
        V = L * L * t
        for n, (x, y) in {1: (0.0, 0.0), 2: (L, 0.0), 3: (0.0, L), 4: (L, L)}.items():
            ops.node(n, x, y)
            ops.mass(n, 2.4e-3 * V, 2.4e-3 * V, 4.0e-4 * V)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 1, 1, 1)
        E, G = 30.0e9, 12.5e9
        ft, fc, tau0, mu = 2.5e6, 90.0e6, 6.0e6, 0.7
        conc = [
            "-E", E, "-G", G,
            "-concrete", ft, fc, fc / E, 0.02, tau0, mu, 0.0, 0.5, 0.002,
            "-gf", 120.0, "-gfII", 1200.0, "-principal", V, V, "-noCorot",
        ]
        ops.element("LadrunoAEMInterface2D", 1, 1, 2, 0.5 * L, -0.5 * L, 0.5 * L, 0.5 * L, t, 2, *conc)
        ops.element("LadrunoAEMInterface2D", 2, 3, 4, 0.5 * L, 0.5 * L, 0.5 * L, 1.5 * L, t, 2, *conc)
        ops.element("LadrunoAEMInterface2D", 3, 1, 3, -0.5 * L, 0.5 * L, 0.5 * L, 0.5 * L, t, 2, *conc)
        ops.element("LadrunoAEMInterface2D", 4, 2, 4, 0.5 * L, 0.5 * L, 1.5 * L, 0.5 * L, t, 2, *conc)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(3, 2.0e4, 8.0e4, 0.0)
        ops.load(4, 2.0e4, 8.0e4, 0.0)
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system("BandGeneral")
        ops.test("NormDispIncr", 1.0e-10, 40)
        ops.algorithm("Newton")
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient", "-noWarnings")
        if do_reset:
            assert ops.analyze(10, 0.01) == 0
            ops.reset()
            ops.setTime(0.0)
        hist = []
        for _ in range(10):
            assert ops.analyze(1, 0.01) == 0
            hist.append((
                ops.nodeDisp(3, 1), ops.nodeDisp(3, 2), ops.nodeDisp(4, 1), ops.nodeDisp(4, 2),
                tuple(tuple(ops.eleResponse(e, "sigma2")) for e in (1, 2, 3, 4)),
            ))
        return hist

    try:
        fresh = run_aem(False)
        after_reset = run_aem(True)
        assert after_reset == fresh
        assert abs(after_reset[-1][4][1][0]) > 1.0e3
    finally:
        ops.wipe()


@pytest.mark.parametrize("how", ["reset", "isa"])
@pytest.mark.parametrize("integ_kind", ["HHT", "CDL"])
def test_r2_repeated_reset_and_isa_off_mpco_single_stage(tmp_path, how, integ_kind):
    """R2 (#1592): 5 steps followed by `reset` (or `InitialStateAnalysis off`),
    repeated 10 times with an MPCO recorder, keeps a single MODEL_STAGE, opens
    cleanly in HDF5, and does not crash."""
    mpco_prefix = str(tmp_path / f"mpco_10x_{how}_{integ_kind}")
    is_cdl = integ_kind == "CDL"
    dt = 2.0e-4 if is_cdl else 1.0e-3
    ana_setup = (
        "ops.constraints('Plain'); ops.numberer('Plain'); ops.system('Diagonal'); "
        "ops.algorithm('Linear'); ops.integrator('CentralDifferenceLadruno'); "
        "ops.analysis('Transient', '-noWarnings')"
        if is_cdl
        else
        "ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral'); "
        "ops.test('NormUnbalance', 1e-12, 20); ops.algorithm('Newton'); "
        "ops.integrator('HHT', 0.9); ops.analysis('Transient', '-noWarnings')"
    )
    code = f"""
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.node(1, 0.0, 0.0); ops.node(2, 1.0, 0.0)
ops.fix(1, 1, 1); ops.fix(2, 0, 1); ops.mass(2, 1.0, 1.0)
ops.uniaxialMaterial('Elastic', 1, 1.0e4); ops.element('Truss', 1, 1, 2, 1.0, 1)
ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1); ops.load(2, 10.0, 0.0)
{ana_setup}
ops.recorder('mpco', {mpco_prefix!r}, '-N', 'displacement')
u_ref = None
for k in range(10):
    if {how!r} == 'isa':
        ops.InitialStateAnalysis('on')
    assert ops.analyze(5, {dt}) == 0
    u_k = ops.nodeDisp(2, 1)
    if u_ref is None:
        u_ref = u_k
    else:
        assert u_k == u_ref, (k, u_k, u_ref)
    if {how!r} == 'reset':
        ops.reset()
    else:
        ops.InitialStateAnalysis('off')
    ops.setTime(0.0)
assert ops.analyze(5, {dt}) == 0
assert ops.nodeDisp(2, 1) == u_ref
ops.wipe()
"""
    res = _run_py_sub(code)
    assert res.returncode == 0, f"10x {how} ({integ_kind}) failed:\n{res.stderr}"
    mpco_file = Path(mpco_prefix + ".mpco")
    assert mpco_file.exists()
    with h5py.File(mpco_file, "r") as hf:
        stages = [k for k in hf.keys() if k.startswith("MODEL_STAGE")]
        assert len(stages) == 1, f"Expected 1 MODEL_STAGE after 10x {how} ({integ_kind}), got {len(stages)}: {stages}"
        st = hf[stages[0]]
        assert "RESULTS" in st


# ci-coverage: local-only -- needs OpenSeesMP and mpiexec
@pytest.mark.skipif(
    MP_EXE is None or MPIEXEC is None or TCL_EXE is None,
    reason="OpenSeesMP, OpenSees, or mpiexec not found",
)
@pytest.mark.parametrize("how", ["reset", "isa"])
def test_r2_opensees_mp_reset_two_ranks_mumps(tmp_path, how):
    """R2 (#1592): OpenSeesMP on 2 ranks with `system Mumps` and `reset` (or
    `InitialStateAnalysis off`) on both ranks repeats the first run and matches
    a single-process serial run."""
    cmd_on = "InitialStateAnalysis on" if how == "isa" else ""
    cmd_off = "InitialStateAnalysis off" if how == "isa" else "reset"
    deck_body = f"""
set np [getNP]; set pid [getPID]
model BasicBuilder -ndm 1 -ndf 1
set lo 1; set hi 5; set elo 1; set ehi 4
if {{$np == 2}} {{
    if {{$pid == 0}} {{ set hi 3; set ehi 2 }} else {{ set lo 3; set elo 3 }}
}}
for {{set i $lo}} {{$i <= $hi}} {{incr i}} {{ node $i [expr {{$i - 1.0}}] }}
if {{$lo == 1}} {{ fix 1 1 }}
foreach n {{2 3 4 5}} {{
    set c 0.0
    if {{$np == 1}} {{ set c 1.0 }} elseif {{$n >= $lo && $n <= $hi}} {{
        if {{$n == 3}} {{ set c 0.5 }} else {{ set c 1.0 }}
    }}
    if {{$c > 0.0}} {{ mass $n $c }}
}}
uniaxialMaterial Elastic 1 200.0
for {{set i $elo}} {{$i <= $ehi}} {{incr i}} {{ element truss $i $i [expr {{$i + 1}}] 1.0 1 }}
rayleigh 0.2 0.0 0.002 0.0
timeSeries Trig 1 0.0 10.0 0.5
pattern Plain 1 1 {{
    if {{$np == 1 || $pid == 1}} {{ load 5 25.0 }}
}}
constraints Plain
if {{$np == 2}} {{ numberer ParallelPlain; system Mumps }} else {{ numberer Plain; system BandGeneral }}
test NormDispIncr 1.0e-12 30
algorithm Newton
integrator HHT 0.8
analysis Transient -noWarnings
{cmd_on}
if {{[analyze 25 0.005] != 0}} {{ exit 2 }}
set u1 [expr {{($np == 1 || $pid == 1) ? [nodeDisp 5 1] : 0.0}}]
set v1 [expr {{($np == 1 || $pid == 1) ? [nodeVel 5 1] : 0.0}}]
{cmd_off}
setTime 0.0
if {{[analyze 25 0.005] != 0}} {{ exit 3 }}
if {{$np == 1 || $pid == 1}} {{
    set u2 [nodeDisp 5 1]
    set v2 [nodeVel 5 1]
    set a2 [nodeAccel 5 1]
    puts "MP_RESET $np [format %.17g $u1] [format %.17g $u2] [format %.17g $v1] [format %.17g $v2] [format %.17g $a2]"
}}
flush stdout
if {{$np == 2}} {{ barrier }}
wipe
exit
"""
    deck_serial = tmp_path / f"serial_{how}.tcl"
    deck_mp = tmp_path / f"mp2_{how}.tcl"
    # Serial OpenSees.exe has no getNP/getPID; stub them for serial run
    deck_serial.write_text(
        "proc getNP {} { return 1 }\nproc getPID {} { return 0 }\n" + deck_body,
        encoding="utf-8",
    )
    deck_mp.write_text(deck_body, encoding="utf-8")

    p_ser = subprocess.run(
        [str(TCL_EXE), str(deck_serial)],
        capture_output=True,
        text=True,
        env=_tcl_env(TCL_EXE),
        stdin=subprocess.DEVNULL,
        timeout=30,
    )
    ser_out = p_ser.stdout + "\n" + p_ser.stderr
    assert p_ser.returncode == 0, f"Serial {how} failed:\n{ser_out}"
    ser_lines = [ln.strip() for ln in ser_out.splitlines() if ln.strip().startswith("MP_RESET ")]
    assert len(ser_lines) == 1, ser_out
    _, _, su1, su2, sv1, sv2, sa2 = ser_lines[0].split()
    su1, su2, sv1, sv2, sa2 = float(su1), float(su2), float(sv1), float(sv2), float(sa2)
    assert su2 == pytest.approx(su1, rel=1e-12, abs=1e-15)

    mp_env = _tcl_env(MP_EXE)
    mp_env["PATH"] = str(MPIEXEC.parent) + os.pathsep + mp_env.get("PATH", "")
    rc, timed_out, out = _run_in_job(
        [str(MPIEXEC), "-n", "2", str(MP_EXE), str(deck_mp)],
        env=mp_env,
        log_path=tmp_path / f"mp2_{how}.log",
        timeout=30,
    )
    if timed_out:
        pytest.fail(f"OpenSeesMP ({how}) hung (>30s):\n{out}")
    assert rc == 0, f"OpenSeesMP ({how}) failed (rc={rc}):\n{out}"
    mp_lines = [ln.strip() for ln in out.splitlines() if ln.strip().startswith("MP_RESET ")]
    assert len(mp_lines) == 1, f"Missing MP_RESET line:\n{out}"
    _, _, mu1, mu2, mv1, mv2, ma2 = mp_lines[0].split()
    mu1, mu2, mv1, mv2, ma2 = float(mu1), float(mu2), float(mv1), float(mv2), float(ma2)
    assert mu2 == pytest.approx(mu1, rel=1e-12, abs=1e-15)
    assert mu2 == pytest.approx(su2, rel=1e-12, abs=1e-15)
    assert mv2 == pytest.approx(sv2, rel=1e-12, abs=1e-15)
    assert ma2 == pytest.approx(sa2, rel=1e-12, abs=1e-15)


# ci-coverage: local-only -- needs OpenSeesMP and mpiexec
@pytest.mark.skipif(
    MP_EXE is None or MPIEXEC is None or TCL_EXE is None,
    reason="OpenSeesMP, OpenSees, or mpiexec not found",
)
@pytest.mark.parametrize("how", ["reset", "isa", "three_resets"])
def test_r2_opensees_mp_reset_two_ranks_mpidiagonal(tmp_path, how):
    """R2 (#1592, #1638): OpenSeesMP on 2 ranks with `system MPIDiagonal`,
    `numberer ParallelPlain`, `algorithm Linear`, `integrator CentralDifferenceLadruno`,
    and a kept analysis reproduces the exact digits of (u, v, a) on both ranks
    across `reset`, `InitialStateAnalysis on/off`, and three consecutive `reset`
    cycles, with every return code 0 and matching serial `system Diagonal`."""
    n_repeats = 3 if how == "three_resets" else 1
    cmd_on = "InitialStateAnalysis on" if how == "isa" else ""
    cmd_off = "InitialStateAnalysis off" if how == "isa" else "reset"
    ser_out_path = (tmp_path / f"mp_diag_{how}_ser.txt").as_posix()
    mp_out_prefix = (tmp_path / f"mp_diag_{how}_rank").as_posix()
    deck_body = f"""
set np [getNP]; set pid [getPID]
model BasicBuilder -ndm 1 -ndf 1
set lo 1; set hi 5; set elo 1; set ehi 4
if {{$np == 2}} {{
    if {{$pid == 0}} {{ set hi 3; set ehi 2 }} else {{ set lo 3; set elo 3 }}
}}
for {{set i $lo}} {{$i <= $hi}} {{incr i}} {{ node $i [expr {{$i - 1.0}}] }}
if {{$lo == 1}} {{ fix 1 1 }}
foreach n {{2 3 4 5}} {{
    set c 0.0
    if {{$np == 1}} {{ set c 1.0 }} elseif {{$n >= $lo && $n <= $hi}} {{
        if {{$n == 3}} {{ set c 0.5 }} else {{ set c 1.0 }}
    }}
    if {{$c > 0.0}} {{ mass $n $c }}
}}
uniaxialMaterial Elastic 1 200.0
for {{set i $elo}} {{$i <= $ehi}} {{incr i}} {{ element truss $i $i [expr {{$i + 1}}] 1.0 1 }}
rayleigh 0.2 0.0 0.0 0.0
timeSeries Trig 1 0.0 10.0 0.5
pattern Plain 1 1 {{
    if {{$np == 1 || $pid == 1}} {{ load 5 25.0 }}
}}
constraints Plain
if {{$np == 2}} {{ numberer ParallelPlain; system MPIDiagonal }} else {{ numberer Plain; system Diagonal }}
algorithm Linear
integrator CentralDifferenceLadruno
analysis Transient -noWarnings
set out_file [expr {{$np == 2 ? "{mp_out_prefix}_${{pid}}.txt" : "{ser_out_path}"}}]
set fd [open $out_file w]
proc emit_state {{fd pid run_idx rc nodes}} {{
    set vals [list]
    foreach n $nodes {{
        lappend vals [format %.17g [nodeDisp $n 1]]
        lappend vals [format %.17g [nodeVel $n 1]]
        lappend vals [format %.17g [nodeAccel $n 1]]
    }}
    puts $fd "MP_DIAG $pid $run_idx $rc [join $vals {{ }}]"
}}
if {{$np == 1}} {{ set my_nodes {{2 3 4 5}} }} elseif {{$pid == 0}} {{ set my_nodes {{2 3}} }} else {{ set my_nodes {{3 4 5}} }}
{cmd_on}
set rc0 [analyze 40 0.005]
emit_state $fd $pid 0 $rc0 $my_nodes
if {{$rc0 != 0}} {{ close $fd; exit 2 }}
for {{set r 1}} {{$r <= {n_repeats}}} {{incr r}} {{
    {cmd_off}
    setTime 0.0
    set rc [analyze 40 0.005]
    emit_state $fd $pid $r $rc $my_nodes
    if {{$rc != 0}} {{ close $fd; exit [expr {{10 + $r}}] }}
}}
close $fd
if {{$np == 2}} {{ barrier }}
wipe
exit
"""
    deck_serial = tmp_path / f"serial_diag_{how}.tcl"
    deck_mp = tmp_path / f"mp2_diag_{how}.tcl"
    deck_serial.write_text(
        "proc getNP {} { return 1 }\nproc getPID {} { return 0 }\n" + deck_body,
        encoding="utf-8",
    )
    deck_mp.write_text(deck_body, encoding="utf-8")

    def _parse_files(paths):
        out = {}
        for p in paths:
            for ln in Path(p).read_text(encoding="utf-8").splitlines():
                s = ln.strip()
                if s.startswith("MP_DIAG "):
                    parts = s.split()
                    pid = int(parts[1])
                    run_idx = int(parts[2])
                    rc = int(parts[3])
                    vals = [float(x) for x in parts[4:]]
                    out[(pid, run_idx)] = (rc, vals)
        return out

    p_ser = subprocess.run(
        [str(TCL_EXE), str(deck_serial)],
        capture_output=True,
        text=True,
        env=_tcl_env(TCL_EXE),
        stdin=subprocess.DEVNULL,
        timeout=30,
    )
    ser_out = p_ser.stdout + "\n" + p_ser.stderr
    assert p_ser.returncode == 0, f"Serial Diagonal ({how}) failed:\n{ser_out}"
    ser = _parse_files([ser_out_path])
    assert len(ser) == n_repeats + 1, ser_out
    ser_rc0, ser_v0 = ser[(0, 0)]
    assert ser_rc0 == 0 and max(abs(x) for x in ser_v0) > 1.0e-3
    for r in range(1, n_repeats + 1):
        rc_r, v_r = ser[(0, r)]
        assert rc_r == 0 and v_r == ser_v0

    mp_env = _tcl_env(MP_EXE)
    mp_env["PATH"] = str(MPIEXEC.parent) + os.pathsep + mp_env.get("PATH", "")
    rc, timed_out, out = _run_in_job(
        [str(MPIEXEC), "-n", "2", str(MP_EXE), str(deck_mp)],
        env=mp_env,
        log_path=tmp_path / f"mp2_diag_{how}.log",
        timeout=30,
    )
    if timed_out:
        pytest.fail(f"OpenSeesMP MPIDiagonal ({how}) hung (>30s):\n{out}")
    assert rc == 0, f"OpenSeesMP MPIDiagonal ({how}) failed (rc={rc}):\n{out}"
    rank_files = [tmp_path / f"mp_diag_{how}_rank_{pid}.txt" for pid in (0, 1)]
    for rf in rank_files:
        assert rf.exists(), f"Missing {rf}:\n{out}"
    got = _parse_files(rank_files)
    # Rank 0 reports nodes 2, 3 (indices 0..5 of serial 2..5); rank 1 reports 3, 4, 5 (indices 3..11)
    expected_slices = {0: ser_v0[0:6], 1: ser_v0[3:12]}
    for pid in (0, 1):
        assert (pid, 0) in got, f"Missing rank {pid} run 0:\n{out}"
        rc0, base_vals = got[(pid, 0)]
        assert rc0 == 0
        assert len(base_vals) == len(expected_slices[pid])
        assert max(abs(x) for x in base_vals) > 1.0e-3
        assert base_vals == pytest.approx(expected_slices[pid], rel=1e-12, abs=1e-15), (
            f"Rank {pid} run 0 != serial Diagonal: {base_vals} vs {expected_slices[pid]}"
        )
        for r in range(1, n_repeats + 1):
            assert (pid, r) in got, f"Missing rank {pid} run {r}:\n{out}"
            rc_r, vals_r = got[(pid, r)]
            assert rc_r == 0, f"Rank {pid} run {r} rc={rc_r}"
            assert vals_r == base_vals, (
                f"Rank {pid} run {r} ({how}) digits changed:\n  got ={vals_r}\n  want={base_vals}"
            )


# ci-coverage: local-only -- needs OpenSeesMP and mpiexec
@pytest.mark.skipif(
    MP_EXE is None or MPIEXEC is None or TCL_EXE is None,
    reason="OpenSeesMP, OpenSees, or mpiexec not found",
)
def test_r1_mpidiagonal_keeps_half_step_matches_serial_to_rounding(tmp_path):
    """WP-1528 follow-up: under `system MPIDiagonal`, `CentralDifferenceLadruno`
    keeps its half-step velocity across a mid-run model change (equal digits
    with one process). Adding an element under load matches serial `Diagonal`
    to rounding both before and after the change at all three step sizes."""
    mp_env = _tcl_env(MP_EXE)
    mp_env["PATH"] = str(MPIEXEC.parent) + os.pathsep + mp_env.get("PATH", "")

    def run_dt(dt: float):
        n1 = int(round(0.04 / dt))
        n2 = int(round(0.08 / dt))
        tag = f"dt_{str(dt).replace('.', 'p')}"
        ser_out_path = (tmp_path / f"{tag}_ser.txt").as_posix()
        mp_out_prefix = (tmp_path / f"{tag}_rank").as_posix()
        deck = f"""
set is_mp %(is_mp)d
if {{$is_mp}} {{ set pid [getPID] }} else {{ set pid -1 }}
model BasicBuilder -ndm 1 -ndf 1
uniaxialMaterial Elastic 1 1.0e4
if {{!$is_mp || $pid == 0}} {{
    node 1 0.0; fix 1 1
    node 2 1.0; mass 2 1.0
    node 3 2.0; mass 3 [expr {{$is_mp ? 0.5 : 1.0}}]
    element truss 1 1 2 1.0 1 -rho 1.0
    element truss 2 2 3 1.0 1 -rho 1.0
}}
if {{!$is_mp || $pid == 1}} {{
    if {{$is_mp}} {{ node 3 2.0; mass 3 0.5 }}
    node 4 3.0; mass 4 1.0
    node 5 4.0; mass 5 1.0
    element truss 3 3 4 1.0 1 -rho 1.0
    element truss 4 4 5 1.0 1 -rho 1.0
}}
if {{!$is_mp || $pid == 1}} {{
    timeSeries Constant 1
    pattern Plain 1 1 {{ load 5 100.0 }}
}}
constraints Plain
if {{$is_mp}} {{ numberer ParallelPlain; system MPIDiagonal }} else {{ numberer Plain; system Diagonal }}
algorithm Linear
integrator CentralDifferenceLadruno
analysis Transient -noWarnings
set out_file [expr {{$is_mp ? "{mp_out_prefix}_${{pid}}.txt" : "{ser_out_path}"}}]
set fd [open $out_file w]
if {{[analyze {n1} {dt}] != 0}} {{ close $fd; exit 2 }}
if {{!$is_mp || $pid == 1}} {{
    puts $fd "BEFORE [format %%.17g [nodeDisp 5 1]] [format %%.17g [nodeVel 5 1]]"
}}
if {{!$is_mp || $pid == 0}} {{ element truss 10 2 3 2.0 1 -rho 1.0 }} else {{ domainChange }}
if {{[analyze {n2} {dt}] != 0}} {{ close $fd; exit 3 }}
if {{!$is_mp || $pid == 1}} {{
    puts $fd "AFTER [format %%.17g [nodeDisp 5 1]] [format %%.17g [nodeVel 5 1]]"
}}
close $fd
if {{$is_mp}} {{ barrier }}
wipe
exit
"""
        f_ser = tmp_path / f"{tag}_ser.tcl"
        f_mp = tmp_path / f"{tag}_mp.tcl"
        f_ser.write_text(deck % {"is_mp": 0}, encoding="utf-8")
        f_mp.write_text(deck % {"is_mp": 1}, encoding="utf-8")

        p_ser = subprocess.run(
            [str(TCL_EXE), str(f_ser)],
            capture_output=True,
            text=True,
            env=_tcl_env(TCL_EXE),
            stdin=subprocess.DEVNULL,
            timeout=30,
        )
        assert p_ser.returncode == 0, f"Serial dt={dt} failed:\n{p_ser.stdout}\n{p_ser.stderr}"

        rc, timed_out, mp_out = _run_in_job(
            [str(MPIEXEC), "-n", "2", str(MP_EXE), str(f_mp)],
            env=mp_env,
            log_path=tmp_path / f"{tag}_mp.log",
            timeout=30,
        )
        assert not timed_out, f"OpenSeesMP dt={dt} hung (>30s):\n{mp_out}"
        assert rc == 0, f"OpenSeesMP dt={dt} failed (rc={rc}):\n{mp_out}"

        def parse(path: Path):
            vals = {}
            for ln in path.read_text(encoding="utf-8").splitlines():
                parts = ln.strip().split()
                if len(parts) == 3 and parts[0] in ("BEFORE", "AFTER"):
                    vals[parts[0]] = (float(parts[1]), float(parts[2]))
            return vals

        r_ser = parse(Path(ser_out_path))
        r_mp = parse(tmp_path / f"{tag}_rank_1.txt")
        assert set(r_ser) == {"BEFORE", "AFTER"} and set(r_mp) == {"BEFORE", "AFTER"}
        rel_before = abs(r_mp["BEFORE"][0] - r_ser["BEFORE"][0]) / max(abs(r_ser["BEFORE"][0]), 1.0e-30)
        rel_after_u = abs(r_mp["AFTER"][0] - r_ser["AFTER"][0]) / max(abs(r_ser["AFTER"][0]), 1.0e-30)
        rel_after_v = abs(r_mp["AFTER"][1] - r_ser["AFTER"][1]) / max(abs(r_ser["AFTER"][1]), 1.0e-30)
        return rel_before, rel_after_u, rel_after_v

    for dt in (0.002, 0.001, 0.0005):
        rel_before, rel_after_u, rel_after_v = run_dt(dt)
        assert rel_before <= 1.0e-12, f"Before change dt={dt}: rel_before={rel_before:.3e}"
        assert rel_after_u <= 1.0e-12, f"After change disp dt={dt}: rel_after_u={rel_after_u:.3e}"
        assert rel_after_v <= 1.0e-12, f"After change vel dt={dt}: rel_after_v={rel_after_v:.3e}"


# ci-coverage: local-only -- needs OpenSeesMP and mpiexec
@pytest.mark.skipif(
    MP_EXE is None or MPIEXEC is None or TCL_EXE is None,
    reason="OpenSeesMP, OpenSees, or mpiexec not found",
)
def test_r1_other_parallel_soe_mumps_still_starts_anew(tmp_path):
    """WP-1528 follow-up: parallel systems other than `MPIDiagonal` (here `Mumps`)
    still start anew on every model change, matching a serial fresh start to
    rounding and differing from a serial kept run at a stiffness jump."""
    mp_env = _tcl_env(MP_EXE)
    mp_env["PATH"] = str(MPIEXEC.parent) + os.pathsep + mp_env.get("PATH", "")

    def build_deck(is_mp: int, serial_fresh: bool, out_path: str) -> str:
        fresh_cmd = (
            "wipeAnalysis; constraints Plain; numberer Plain; system BandGeneral; "
            "algorithm Linear; integrator CentralDifferenceLadruno; analysis Transient -noWarnings"
            if (not is_mp and serial_fresh)
            else ""
        )
        return f"""
set is_mp {is_mp}
if {{$is_mp}} {{ set pid [getPID] }} else {{ set pid -1 }}
model BasicBuilder -ndm 1 -ndf 1
uniaxialMaterial Elastic 1 1.0e4
if {{!$is_mp || $pid == 0}} {{
    node 1 0.0; fix 1 1
    node 2 1.0; mass 2 1.0
    node 3 2.0; mass 3 [expr {{$is_mp ? 0.5 : 1.0}}]
    element truss 1 1 2 1.0 1 -rho 1.0
    element truss 2 2 3 1.0 1 -rho 1.0
}}
if {{!$is_mp || $pid == 1}} {{
    if {{$is_mp}} {{ node 3 2.0; mass 3 0.5 }}
    node 4 3.0; mass 4 1.0
    node 5 4.0; mass 5 1.0
    element truss 3 3 4 1.0 1 -rho 1.0
    element truss 4 4 5 1.0 1 -rho 1.0
}}
if {{!$is_mp || $pid == 1}} {{
    timeSeries Constant 1
    pattern Plain 1 1 {{ load 5 100.0 }}
}}
constraints Plain
if {{$is_mp}} {{ numberer ParallelPlain; system Mumps }} else {{ numberer Plain; system BandGeneral }}
algorithm Linear
integrator CentralDifferenceLadruno
analysis Transient -noWarnings
set out_file [expr {{$is_mp ? "{out_path}_${{pid}}.txt" : "{out_path}.txt"}}]
set fd [open $out_file w]
if {{[analyze 20 0.002] != 0}} {{ close $fd; exit 2 }}
if {{!$is_mp || $pid == 1}} {{ puts $fd "BEFORE [format %.17g [nodeDisp 5 1]]" }}
if {{!$is_mp || $pid == 0}} {{ element truss 10 2 3 2.0 1 -rho 1.0 }} else {{ domainChange }}
{fresh_cmd}
if {{[analyze 40 0.002] != 0}} {{ close $fd; exit 3 }}
if {{!$is_mp || $pid == 1}} {{ puts $fd "AFTER [format %.17g [nodeDisp 5 1]]" }}
close $fd
if {{$is_mp}} {{ barrier }}
wipe
exit
"""

    def parse(path: Path):
        out = {}
        for ln in path.read_text(encoding="utf-8").splitlines():
            p = ln.strip().split()
            if len(p) == 2 and p[0] in ("BEFORE", "AFTER"):
                out[p[0]] = float(p[1])
        return out

    f_kept = tmp_path / "mumps_ser_kept.tcl"
    f_fresh = tmp_path / "mumps_ser_fresh.tcl"
    f_mp = tmp_path / "mumps_mp.tcl"
    p_kept = (tmp_path / "mumps_ser_kept").as_posix()
    p_fresh = (tmp_path / "mumps_ser_fresh").as_posix()
    p_mp = (tmp_path / "mumps_mp").as_posix()
    f_kept.write_text(build_deck(0, False, p_kept), encoding="utf-8")
    f_fresh.write_text(build_deck(0, True, p_fresh), encoding="utf-8")
    f_mp.write_text(build_deck(1, False, p_mp), encoding="utf-8")

    for f in (f_kept, f_fresh):
        r = subprocess.run(
            [str(TCL_EXE), str(f)],
            capture_output=True,
            text=True,
            env=_tcl_env(TCL_EXE),
            stdin=subprocess.DEVNULL,
            timeout=30,
        )
        assert r.returncode == 0, f"{f.name} failed:\n{r.stdout}\n{r.stderr}"

    rc, timed_out, mp_out = _run_in_job(
        [str(MPIEXEC), "-n", "2", str(MP_EXE), str(f_mp)],
        env=mp_env,
        log_path=tmp_path / "mumps_mp.log",
        timeout=30,
    )
    assert not timed_out and rc == 0, f"Mumps MP failed (rc={rc}):\n{mp_out}"

    r_kept = parse(Path(p_kept + ".txt"))
    r_fresh = parse(Path(p_fresh + ".txt"))
    r_mp = parse(Path(p_mp + "_1.txt"))
    assert abs(r_mp["BEFORE"] - r_fresh["BEFORE"]) / abs(r_fresh["BEFORE"]) <= 1.0e-12
    assert abs(r_mp["AFTER"] - r_fresh["AFTER"]) / abs(r_fresh["AFTER"]) <= 1.0e-12
    assert abs(r_mp["AFTER"] - r_kept["AFTER"]) / abs(r_kept["AFTER"]) > 1.0e-4


def _run_mpidiagonal_chain_pair(
    tmp_path: Path,
    tag: str,
    np_ranks: int,
    *,
    rayleigh_cmd: str = "",
    integ_cmd: str = "integrator CentralDifferenceLadruno",
    dt: float = 0.001,
    n_before: int = 15,
    n_after: int = 25,
    extra_init_tcl: str = "",
    change_tcl: str = "",
    serial_extra_change_tcl: str = "",
    serial_integ_cmd: str | None = None,
):
    """Run a 2- or 3-rank `system MPIDiagonal` chain (2 elements per rank,
    nodes 1..2*np+1) against serial `system Diagonal` using per-rank files."""
    n_nodes = 2 * np_ranks + 1
    ser_out = (tmp_path / f"{tag}_np{np_ranks}_ser.txt").as_posix()
    mp_prefix = (tmp_path / f"{tag}_np{np_ranks}_rank").as_posix()
    ser_integ = serial_integ_cmd if serial_integ_cmd is not None else integ_cmd

    def build_deck(is_mp: int) -> str:
        icmd = integ_cmd if is_mp else ser_integ
        chg = change_tcl + ("\n" + serial_extra_change_tcl if (not is_mp and serial_extra_change_tcl) else "")
        return f"""
set is_mp {is_mp}
set target_np {np_ranks}
set n_nodes {n_nodes}
if {{$is_mp}} {{ set pid [getPID] }} else {{ set pid -1 }}
model BasicBuilder -ndm 1 -ndf 1
uniaxialMaterial Elastic 1 1.0e4
uniaxialMaterial Elastic 2 0.0
if {{$is_mp}} {{
    set e_lo [expr {{2 * $pid + 1}}]
    set e_hi [expr {{2 * $pid + 2}}]
    set n_lo $e_lo
    set n_hi [expr {{$e_hi + 1}}]
}} else {{
    set e_lo 1
    set e_hi [expr {{2 * $target_np}}]
    set n_lo 1
    set n_hi $n_nodes
}}
for {{set n $n_lo}} {{$n <= $n_hi}} {{incr n}} {{
    node $n [expr {{double($n - 1)}}]
    if {{$n == 1}} {{
        fix $n 1
    }} else {{
        set is_shared [expr {{$is_mp && (($n == $n_lo && $pid > 0) || ($n == $n_hi && $pid < $target_np - 1))}}]
        mass $n [expr {{$is_shared ? 0.5 : 1.0}}]
    }}
}}
for {{set e $e_lo}} {{$e <= $e_hi}} {{incr e}} {{
    element truss $e $e [expr {{$e + 1}}] 1.0 1 -rho 1.0
}}
{extra_init_tcl}
if {{!$is_mp || $pid == ($target_np - 1)}} {{
    timeSeries Constant 1
    pattern Plain 1 1 {{ load $n_nodes 100.0 }}
}}
{rayleigh_cmd}
constraints Plain
if {{$is_mp}} {{ numberer ParallelPlain; system MPIDiagonal }} else {{ numberer Plain; system Diagonal }}
algorithm Linear
{icmd}
analysis Transient -noWarnings
set out_file [expr {{$is_mp ? "{mp_prefix}_${{pid}}.txt" : "{ser_out}"}}]
set fd [open $out_file w]
set rc1 [analyze {n_before} {dt}]
if {{$rc1 != 0}} {{ close $fd; exit 2 }}
for {{set n $n_lo}} {{$n <= $n_hi}} {{incr n}} {{
    if {{$n != 1}} {{
        puts $fd "B $n [format %.17g [nodeDisp $n 1]] [format %.17g [nodeVel $n 1]] [format %.17g [nodeAccel $n 1]]"
    }}
}}
{chg}
set rc2 [analyze {n_after} {dt}]
if {{$rc2 != 0}} {{ close $fd; exit 3 }}
for {{set n $n_lo}} {{$n <= $n_hi}} {{incr n}} {{
    if {{$n != 1}} {{
        puts $fd "A $n [format %.17g [nodeDisp $n 1]] [format %.17g [nodeVel $n 1]] [format %.17g [nodeAccel $n 1]]"
    }}
}}
close $fd
if {{$is_mp}} {{ barrier }}
wipe
exit
"""

    f_ser = tmp_path / f"{tag}_np{np_ranks}_ser.tcl"
    f_mp = tmp_path / f"{tag}_np{np_ranks}_mp.tcl"
    f_ser.write_text(build_deck(0), encoding="utf-8")
    f_mp.write_text(build_deck(1), encoding="utf-8")

    p_ser = subprocess.run(
        [str(TCL_EXE), str(f_ser)],
        capture_output=True,
        text=True,
        env=_tcl_env(TCL_EXE),
        stdin=subprocess.DEVNULL,
        timeout=30,
    )
    assert p_ser.returncode == 0, f"{tag} np={np_ranks} serial failed:\n{p_ser.stdout}\n{p_ser.stderr}"

    mp_env = _tcl_env(MP_EXE)
    mp_env["PATH"] = str(MPIEXEC.parent) + os.pathsep + mp_env.get("PATH", "")
    rc, timed_out, mp_out = _run_in_job(
        [str(MPIEXEC), "-n", str(np_ranks), str(MP_EXE), str(f_mp)],
        env=mp_env,
        log_path=tmp_path / f"{tag}_np{np_ranks}_mp.log",
        timeout=30,
    )
    assert not timed_out, f"{tag} np={np_ranks} MP hung (>30s):\n{mp_out}"
    assert rc == 0, f"{tag} np={np_ranks} MP failed (rc={rc}):\n{mp_out}"

    def parse_files(paths):
        out = {}
        for p in paths:
            for ln in Path(p).read_text(encoding="utf-8").splitlines():
                parts = ln.strip().split()
                if len(parts) == 5 and parts[0] in ("B", "A"):
                    key = (parts[0], int(parts[1]))
                    val = (float(parts[2]), float(parts[3]), float(parts[4]))
                    if key in out:
                        for a, b in zip(out[key], val):
                            assert abs(a - b) <= 1.0e-12 * max(1.0, abs(a)), (
                                f"{tag} np={np_ranks} rank mismatch at {key}: {out[key]} vs {val}"
                            )
                    else:
                        out[key] = val
        return out

    ser_map = parse_files([ser_out])
    mp_files = [tmp_path / f"{tag}_np{np_ranks}_rank_{r}.txt" for r in range(np_ranks)]
    for mf in mp_files:
        assert mf.exists(), f"Missing {mf}"
    mp_map = parse_files(mp_files)
    assert set(ser_map.keys()) == set(mp_map.keys())

    def max_rel(phase: str):
        keys = [k for k in ser_map if k[0] == phase]
        scale_u = max(max(abs(ser_map[k][0]) for k in keys), 1.0e-30)
        scale_v = max(max(abs(ser_map[k][1]) for k in keys), 1.0e-30)
        scale_a = max(max(abs(ser_map[k][2]) for k in keys), 1.0e-30)
        ru = max(abs(mp_map[k][0] - ser_map[k][0]) for k in keys) / scale_u
        rv = max(abs(mp_map[k][1] - ser_map[k][1]) for k in keys) / scale_v
        ra = max(abs(mp_map[k][2] - ser_map[k][2]) for k in keys) / scale_a
        return ru, rv, ra

    return max_rel("B"), max_rel("A")


# ci-coverage: local-only -- needs OpenSeesMP and mpiexec
@pytest.mark.skipif(
    MP_EXE is None or MPIEXEC is None or TCL_EXE is None,
    reason="OpenSeesMP, OpenSees, or mpiexec not found",
)
@pytest.mark.parametrize("np_ranks", [2, 3])
def test_r1_mpidiagonal_2_and_3_ranks_new_load_matches_serial(tmp_path, np_ranks):
    """WP-1528 follow-up: adding a load mid-run on 2 and 3 ranks with
    `system MPIDiagonal` keeps the half-step velocity and matches one process
    to rounding (fails on base build where ranks start anew)."""
    change = """
if {!$is_mp || $pid == 0} {
    timeSeries Constant 2
    pattern Plain 2 2 { load 2 250.0 }
}
domainChange
"""
    (bu, bv, ba), (au, av, aa) = _run_mpidiagonal_chain_pair(
        tmp_path, "new_load", np_ranks, dt=0.002, n_before=15, n_after=25, change_tcl=change
    )
    assert max(bu, bv, ba) <= 1.0e-12
    assert max(au, av, aa) <= 1.0e-12, f"np={np_ranks} after new load: u={au:.3e} v={av:.3e} a={aa:.3e}"


# ci-coverage: local-only -- needs OpenSeesMP and mpiexec
@pytest.mark.skipif(
    MP_EXE is None or MPIEXEC is None or TCL_EXE is None,
    reason="OpenSeesMP, OpenSees, or mpiexec not found",
)
@pytest.mark.parametrize("np_ranks", [2, 3])
def test_r1_mpidiagonal_2_and_3_ranks_damped_unstressed_removal_matches_serial(tmp_path, np_ranks):
    """WP-1528 follow-up: removing an unstressed element in a mass-damped run
    on 2 and 3 ranks with `system MPIDiagonal` keeps the half-step velocity and
    matches one process to rounding (fails on base build where damping makes a
    fresh start drift)."""
    extra_init = """
if {!$is_mp || $pid == 0} { element truss 90 2 3 1.0 2 }
"""
    change = """
if {!$is_mp || $pid == 0} { remove element 90 } else { domainChange }
"""
    (bu, bv, ba), (au, av, aa) = _run_mpidiagonal_chain_pair(
        tmp_path,
        "damped_silent",
        np_ranks,
        rayleigh_cmd="rayleigh 5.0 0.0 0.0 0.0",
        dt=0.002,
        n_before=15,
        n_after=25,
        extra_init_tcl=extra_init,
        change_tcl=change,
    )
    assert max(bu, bv, ba) <= 1.0e-12
    assert max(au, av, aa) <= 1.0e-12, f"np={np_ranks} damped silent removal: u={au:.3e} v={av:.3e} a={aa:.3e}"


# ci-coverage: local-only -- needs OpenSeesMP and mpiexec
@pytest.mark.skipif(
    MP_EXE is None or MPIEXEC is None or TCL_EXE is None,
    reason="OpenSeesMP, OpenSees, or mpiexec not found",
)
@pytest.mark.parametrize("np_ranks", [2, 3])
def test_r1_mpidiagonal_2_and_3_ranks_new_node_in_one_rank_all_start_anew(tmp_path, np_ranks):
    """WP-1528 follow-up: when one rank adds a new node (and element) while the
    other ranks have unchanged nodes, `ladrunoAllAgree` makes all ranks start
    anew together without hanging, matching serial `Diagonal` to rounding."""
    change = """
if {!$is_mp || $pid == 0} {
    node 900 1.5
    mass 900 1.0
    element truss 901 2 900 1.0 1 -rho 1.0
} else {
    domainChange
}
"""
    (bu, bv, ba), (au, av, aa) = _run_mpidiagonal_chain_pair(
        tmp_path, "new_node_one_rank", np_ranks, dt=0.002, n_before=15, n_after=25, change_tcl=change
    )
    assert max(bu, bv, ba) <= 1.0e-12
    assert max(au, av, aa) <= 1.0e-12, f"np={np_ranks} new node in one rank: u={au:.3e} v={av:.3e} a={aa:.3e}"


# ci-coverage: local-only -- needs OpenSeesMP and mpiexec
@pytest.mark.skipif(
    MP_EXE is None or MPIEXEC is None or TCL_EXE is None,
    reason="OpenSeesMP, OpenSees, or mpiexec not found",
)
@pytest.mark.parametrize("np_ranks", [2, 3])
def test_r1_mpidiagonal_2_and_3_ranks_one_rank_reissues_integrator_then_change(tmp_path, np_ranks):
    """WP-1528 follow-up: one rank re-issues `integrator CentralDifferenceLadruno`
    (calling domainChanged() locally without setSize()), followed by a common
    `domainChange`. All ranks agree to start anew together without hanging and
    match a serial run that also re-issued the integrator."""
    change = """
if {!$is_mp || $pid == 0} {
    integrator CentralDifferenceLadruno
}
domainChange
"""
    (bu, bv, ba), (au, av, aa) = _run_mpidiagonal_chain_pair(
        tmp_path,
        "one_rank_integrator",
        np_ranks,
        rayleigh_cmd="rayleigh 5.0 0.0 0.0 0.0",
        dt=0.002,
        n_before=15,
        n_after=25,
        change_tcl=change,
    )
    assert max(bu, bv, ba) <= 1.0e-12
    assert max(au, av, aa) <= 1.0e-12, f"np={np_ranks} one-rank integrator: u={au:.3e} v={av:.3e} a={aa:.3e}"


# ci-coverage: local-only -- needs OpenSeesMP and mpiexec
@pytest.mark.skipif(
    MP_EXE is None or MPIEXEC is None or TCL_EXE is None,
    reason="OpenSeesMP, OpenSees, or mpiexec not found",
)
@pytest.mark.parametrize("np_ranks", [2, 3])
def test_r1_mpidiagonal_2_and_3_ranks_divergence_quiet_rank_no_hang(tmp_path, np_ranks):
    """WP-1528 follow-up: with `-divergence` and a quiet rank whose local KE
    jumps when a new load arrives with a model change, resetting per-rank
    `prevKE` under `MPIDiagonal` prevents the quiet rank from aborting alone
    and hanging the collective solve."""
    # Give every non-tip rank a tiny initial load (0.1 vs 100 on the last rank)
    # so quiet ranks stay smooth during the first 10 steps (never tripping
    # -divergence 100.0), then apply a large load (5000.0) on rank 0 with
    # domainChange at step 11. Without the `|| joint` prevKE reset, rank 0's
    # KE jump (>1000x) aborts rank 0 alone and hangs the other ranks.
    extra_init = """
if {!$is_mp} {
    timeSeries Constant 9
    pattern Plain 9 9 {
        for {set p 0} {$p < $target_np - 1} {incr p} {
            load [expr {2 * $p + 2}] 0.1
        }
    }
} elseif {$pid < $target_np - 1} {
    timeSeries Constant 9
    pattern Plain 9 9 [list load [expr {2 * $pid + 2}] 0.1]
}
"""
    change = """
if {!$is_mp || $pid == 0} {
    timeSeries Constant 2
    pattern Plain 2 2 { load 2 5000.0 }
}
domainChange
"""
    (bu, bv, ba), (au, av, aa) = _run_mpidiagonal_chain_pair(
        tmp_path,
        "div_quiet_rank",
        np_ranks,
        integ_cmd="integrator CentralDifferenceLadruno -divergence 100.0",
        serial_integ_cmd="integrator CentralDifferenceLadruno",
        dt=0.002,
        n_before=10,
        n_after=15,
        extra_init_tcl=extra_init,
        change_tcl=change,
    )
    assert max(bu, bv, ba) <= 1.0e-12
    assert max(au, av, aa) <= 1.0e-12, f"np={np_ranks} divergence quiet rank: u={au:.3e} v={av:.3e} a={aa:.3e}"


# ci-coverage: local-only -- needs OpenSeesMP and mpiexec
@pytest.mark.skipif(
    MP_EXE is None or MPIEXEC is None or TCL_EXE is None,
    reason="OpenSeesMP, OpenSees, or mpiexec not found",
)
@pytest.mark.parametrize("np_ranks", [2, 3])
def test_r1_mpidiagonal_2_and_3_ranks_sms_matches_serial(tmp_path, np_ranks):
    """WP-1528 follow-up: `CentralDifferenceSMS` (with active mass scaling) on
    2 and 3 ranks with `system MPIDiagonal` keeps its half-step velocity across
    an element addition under load and matches serial `Diagonal` to rounding
    (fails on base build where ranks start anew)."""
    change = """
if {!$is_mp || $pid == 0} { element truss 90 2 3 2.0 1 -rho 1.0 } else { domainChange }
"""
    (bu, bv, ba), (au, av, aa) = _run_mpidiagonal_chain_pair(
        tmp_path,
        "sms_keep",
        np_ranks,
        integ_cmd="integrator CentralDifferenceSMS 0.02 -maxAddedMass 1e3",
        dt=0.01,
        n_before=10,
        n_after=20,
        change_tcl=change,
    )
    assert max(bu, bv, ba) <= 1.0e-12
    assert max(au, av, aa) <= 1.0e-12, f"np={np_ranks} SMS keep: u={au:.3e} v={av:.3e} a={aa:.3e}"


@pytest.mark.parametrize("name,args,is_imp,n_steps,dt", [
    ("CentralDifferenceLadruno", (), False, 150, 2.0e-5),
    ("CentralDifferenceSMS", (8.0e-4,), False, 150, 2.0e-5),
    ("CentralDifferenceSMSConsistent", (8.0e-4,), False, 150, 2.0e-5),
    ("ExplicitBathe", (), False, 150, 2.0e-5),
    ("HHT", (0.9,), True, 40, 4.0e-5),
    ("GeneralizedAlpha", (1.0, 0.9), True, 40, 4.0e-5),
    ("WilsonTheta", (1.4,), True, 40, 4.0e-5),
    ("Newmark", (0.5, 0.25), True, 40, 4.0e-5),
    ("LadrunoHHT", (0.9,), True, 40, 4.0e-5),
])
def test_r2_reset_repeats_same_digits_for_repaired_transient_integrators(name, args, is_imp, n_steps, dt):
    """R2: ops.reset() followed by the same transient run reproduces the first run
    (with active truss -rho mass scaling for SMS and SMSConsistent)."""
    def run_one(integ_name, integ_args):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 1.0, 0.0)
        ops.fix(1, 1, 1)
        ops.fix(2, 0, 1)
        ops.mass(2, 1.0, 1.0)
        ops.uniaxialMaterial("Elastic", 1, 1.0e7)
        ops.element("truss", 1, 1, 2, 1.0, 1, "-rho", 1.0)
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
        ops.integrator(integ_name, *integ_args)
        ops.analysis("Transient", "-noWarnings")

        assert ops.analyze(n_steps, dt) == 0
        u1 = ops.nodeDisp(2, 1)
        v1 = ops.nodeVel(2, 1)
        m2 = float(ops.nodeMass(2, 1))
        assert abs(u1) > 1.0e-10

        ops.reset()
        ops.setTime(0.0)
        assert ops.analyze(n_steps, dt) == 0
        u2 = ops.nodeDisp(2, 1)
        v2 = ops.nodeVel(2, 1)
        return u1, v1, u2, v2, m2

    try:
        u1, v1, u2, v2, m2 = run_one(name, args)
        assert u2 == pytest.approx(u1, rel=1e-12, abs=1e-15), f"{name}: u2={u2} != u1={u1}"
        assert v2 == pytest.approx(v1, rel=1e-12, abs=1e-15), f"{name}: v2={v2} != v1={v1}"
        if name == "CentralDifferenceSMS":
            assert m2 > 1.5, f"CentralDifferenceSMS did not add mass: nodeMass={m2}"
        if name == "CentralDifferenceSMSConsistent":
            u1_cdl, _, _, _, _ = run_one("CentralDifferenceLadruno", ())
            assert abs(u1 - u1_cdl) > 1.0e-6 * abs(u1_cdl), (
                f"CentralDifferenceSMSConsistent matched unscaled CDL: {u1} vs {u1_cdl}"
            )
    finally:
        ops.wipe()


@pytest.mark.parametrize("algo_name,algo_args,sys_name", [
    ("ModifiedNewton", ("-factorOnce",), "BandGeneral"),
    ("ModifiedNewton", ("-initial", "-factorOnce"), "BandGeneral"),
    ("ExpressNewton", (2, 1.0, "-factorOnce"), "BandGeneral"),
    ("ModifiedNewton", ("-factorOnce",), "Diagonal"),
    ("ModifiedNewton", ("-initial", "-factorOnce"), "Diagonal"),
])
def test_r2_factor_once_real_model_change(algo_name, algo_args, sys_name):
    """WP-1528: ModifiedNewton::domainChanged() and ExpressNewton::domainChanged()
    re-arm -factorOnce (2 -> 1) across real mid-run model changes (stiffer
    element added, element removed, fix added). Without those overrides,
    BandGeneral fails with rc = -3 and Diagonal returns a silent wrong answer."""
    def run_sequence(a_name, a_args, s_name):
        ops.wipe()
        ops.model("basic", "-ndm", 1, "-ndf", 1)
        # Three independent 1-DOF trusses -> strictly diagonal K so Diagonal SOE is exact
        for base in (1, 3, 5):
            ops.node(base, 0.0)
            ops.node(base + 1, 1.0)
            ops.fix(base, 1)
            ops.mass(base + 1, 1.0)
        ops.uniaxialMaterial("Elastic", 1, 1.0e3)
        ops.element("Truss", 1, 1, 2, 1.0, 1)
        ops.element("Truss", 2, 3, 4, 1.0, 1)
        ops.element("Truss", 3, 5, 6, 1.0, 1)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 50.0)
        ops.load(4, 30.0)
        ops.load(6, 20.0)
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system(s_name)
        ops.test("NormDispIncr", 1.0e-12, 30)
        ops.algorithm(a_name, *a_args)
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient", "-noWarnings")

        assert ops.analyze(5, 0.01) == 0
        # 1. Add a much stiffer element on DOF 2
        ops.element("Truss", 10, 1, 2, 20.0, 1)
        assert ops.analyze(5, 0.01) == 0
        s1 = (ops.nodeDisp(2, 1), ops.nodeVel(2, 1), ops.nodeDisp(4, 1))
        # 2. Remove that element
        ops.remove("element", 10)
        assert ops.analyze(5, 0.01) == 0
        s2 = (ops.nodeDisp(2, 1), ops.nodeVel(2, 1), ops.nodeDisp(4, 1))
        # 3. Add a fix on node 6 (changes equation count)
        ops.fix(6, 1)
        assert ops.analyze(5, 0.01) == 0
        s3 = (ops.nodeDisp(2, 1), ops.nodeVel(2, 1), ops.nodeDisp(4, 1))
        return s1, s2, s3

    try:
        ref = run_sequence("Newton", (), "BandGeneral")
        got = run_sequence(algo_name, algo_args, sys_name)
        for stage, (g, r) in enumerate(zip(got, ref), start=1):
            assert g == pytest.approx(r, rel=1e-10, abs=1e-12), (
                f"{algo_name} {algo_args} ({sys_name}) stage {stage}: {g} != Newton {r}"
            )
    finally:
        ops.wipe()


@pytest.mark.parametrize("algo_name,algo_args", [
    ("ModifiedNewton", ("-factorOnce",)),
    ("ExpressNewton", (2, 1.0, "-factorOnce")),
])
def test_r2_modified_and_express_newton_factor_once_after_reset_and_restore(
    tmp_path, algo_name, algo_args
):
    """R2 (#1592): ModifiedNewton -factorOnce and ExpressNewton -factorOnce
    re-arm factorOnce via ladrunoDomainRestored() across reset (with HHT) and
    in-place restore (with Newmark). Real model changes (which exercise
    domainChanged()) are covered by test_r2_factor_once_real_model_change."""
    db_path = str(tmp_path / f"factor_once_{algo_name}")
    try:
        # 1. reset with HHT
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

        # 2. restore with kept Newmark analysis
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


def test_r2_initial_state_analysis_off_python():
    """R2 (#1592): InitialStateAnalysis off (Python) with CentralDifferenceLadruno
    repeats the first run."""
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


# ---------------------------------------------------------------------------
# Restore integration checks (save/restore behavior is owned by WP-1505)
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("n_changes_apart", [0, 1, 2, 3])
@pytest.mark.parametrize("integrator_kind", ["Newmark", "CDL_undamped", "CDL_damped"])
def test_restore_kept_analysis_and_new_elements(tmp_path, n_changes_apart, integrator_kind):
    """Restore integration: restore with a kept analysis (0, 1, 2, or 3 changes
    apart, Newmark and CentralDifferenceLadruno with/without mass damping), plus
    restore followed by new elements and analyze with the same analysis object."""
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


def test_restore_to_earlier_save_then_add_element_no_stamp_collision(tmp_path):
    """Restore integration (stamp-collision case): save(1) -> change + analyze ->
    save(2) -> restore(1) -> add new element -> analyze with the same kept
    analysis object."""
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


def test_restore_repeated_no_rebuild_save_after_restore_and_1541(tmp_path):
    """Restore integration:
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


def test_restore_cross_process_static_gravity_and_pattern_saves(tmp_path):
    """Save/restore integration (#1540, #1541): cross-process static gravity reuse
    and multi-process load-pattern saves."""
    db_grav = str(tmp_path / "cross_grav")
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
    db_pat = str(tmp_path / "cross_pat")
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


def test_mpm_debug_hook_stays_in_place_across_restore(tmp_path):
    """MPM matrix-free debug hook (tangentCheck) restores the Domain stamp, so
    save -> restore -> hook -> restore stays in place without rebuilding the
    Domain or losing recorder rows."""
    db_path = str(tmp_path / "hook_mpm")
    rec_file = str(tmp_path / "hook_mpm_rec.out")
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
        f"MPM hook caused unexpected Domain rebuild:\n{res.stderr}"
    )
    n_rows = sum(1 for _ in open(rec_file, "r", encoding="utf-8"))
    assert n_rows == 6, f"Expected 6 recorder rows (3 + 3), got {n_rows}"


@pytest.mark.parametrize("how", ["reset", "isa"])
@pytest.mark.parametrize("integ_kind", ["HHT", "CDL"])
@pytest.mark.parametrize("keep_analysis", [True, False], ids=["kept", "rebuilt"])
def test_r2_save_reset_or_isa_off_then_restore_stays_in_place(
    tmp_path, how, integ_kind, keep_analysis
):
    """R2 (#1592): `reset` and `InitialStateAnalysis off` do not bump the Domain
    stamp, so save -> reset/ISA-off -> restore stays in place (recorders keep
    writing, Parameters survive, no rebuild message) with either a kept or a
    rebuilt analysis. A real change (adding an element) before or after `reset`
    still causes a rebuild."""
    db_path = str(tmp_path / f"inplace_{how}_{integ_kind}_{keep_analysis}")
    rec_file = str(tmp_path / f"inplace_{how}_{integ_kind}_{keep_analysis}.out")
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
    rebuild_line = "" if keep_analysis else ana_setup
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
{rebuild_line}
assert ops.analyze(4, {dt}) == 0
ops.restore(1)
{rebuild_line}
assert ops.analyze(10, {dt}) == 0
u_after = ops.nodeDisp(2, 1)
p2 = ops.getParamTags()
ops.wipe()
print('INPLACE', json.dumps({{'u_ref': u_ref, 'u_after': u_after, 'p1': p1, 'p2': p2}}))
"""
    res = _run_py_sub(code)
    assert res.returncode == 0, res.stderr
    assert "rebuilds the domain" not in res.stderr.lower(), (
        f"in-place restore ({how}, {integ_kind}, kept={keep_analysis}) rebuilt Domain:\n{res.stderr}"
    )
    assert "warning domain::recvself" not in res.stderr.lower(), (
        f"in-place restore warned:\n{res.stderr}"
    )
    data = json.loads(res.stdout.split("INPLACE ", 1)[1])
    assert data["p1"] == [7] and data["p2"] == [7], f"Parameter lost: {data}"
    assert data["u_after"] == pytest.approx(data["u_ref"], rel=1e-12, abs=1e-15)
    n_rows = sum(1 for _ in open(rec_file, "r", encoding="utf-8"))
    assert n_rows == 34, f"Expected 34 recorder rows (10+10+4+10), got {n_rows}"

    # Real change + reset (both orders) still moves Domain stamp so save(2)/restore(1) rebuilds
    if how == "reset" and integ_kind == "HHT" and keep_analysis:
        for order in ("ele_then_reset", "reset_then_ele"):
            db2 = str(tmp_path / f"realchg_{order}")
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
    """R4 (#1595): 60 same-tag element replacements must open 60 new stages in
    .ladruno without calling domainChange(), even when the allocator reuses a
    freed Element* address (note: triggering pointer reuse on an unfixed build
    depends on the host allocator; 60 repetitions make reuse reliable on typical
    heaps, though a non-reusing allocator can still miss)."""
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
        for k in range(60):
            ops.remove("element", 100)
            ops.element("Truss", 100, 1 + (k % 4), 2 + (k % 4), 1.0, 1)
            assert ops.analyze(2, 1.0e-4) == 0
        ops.remove("recorders")
    finally:
        ops.wipe()

    with h5py.File(rec_path, "r") as hf:
        stages = sorted(k for k in hf.keys() if k.startswith("MODEL_STAGE"))
    assert len(stages) == 61, (
        f"Expected 61 stages (initial + 60 same-tag replacements), got {len(stages)}: {stages}"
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
def test_r4_opensees_sp_same_tag_replacement_and_hourglass(tmp_path):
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
def test_r4_opensees_sp_two_processes_fix_keeps_single_stage(tmp_path):
    """R4 (#1595): PartitionedDomain::addSubdomain stamps the subdomain serial so
    2-process OpenSeesSP does not open a needless MODEL_STAGE in process 0's
    .ladruno file when a fix is added mid-run."""
    rec_base = (tmp_path / "sp2_fix").as_posix()
    deck = tmp_path / "sp2_fix.tcl"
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
    log_path = tmp_path / "sp2_fix.log"
    rc, timed_out, out = _run_in_job(
        [str(MPIEXEC), "-n", "2", str(SP_EXE), str(deck)],
        env=sp_env,
        log_path=log_path,
        timeout=30,
    )
    if timed_out:
        pytest.fail(f"2-process OpenSeesSP hung (>30s):\n{out}")
    assert rc == 0, f"2-process OpenSeesSP failed (rc={rc}):\n{out}"
    p0_candidates = sorted(tmp_path.glob("sp2_fix*.ladruno"))
    assert p0_candidates, f"No .ladruno output created:\n{out}"
    p0_file = next((p for p in p0_candidates if "part-0" in p.name or p.name == "sp2_fix.ladruno"), p0_candidates[0])
    with h5py.File(p0_file, "r") as hf:
        stages = [k for k in hf.keys() if k.startswith("MODEL_STAGE")]
    assert len(stages) == 1, f"Expected 1 MODEL_STAGE in {p0_file.name} after fix, got {len(stages)}: {stages}"


@pytest.mark.parametrize("kind", ["Truss", "TrussSection", "InertiaTruss"])
@pytest.mark.parametrize("order", ["oldfirst", "newfirst"])
def test_restore_truss_sendself_does_not_leak_initial_displacement(tmp_path, kind, order):
    """Restore integration (#1505): Truss, TrussSection, and InertiaTruss zero
    the initial-displacement slots in their static sendSelf buffer when an
    element has no initial displacement, so saving a truss added at a displaced
    node never leaks its offset into another truss in either save order."""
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
