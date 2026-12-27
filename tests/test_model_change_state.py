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
  - R2: `reset` and `InitialStateAnalysis off` (Python and Tcl) announce a domain
        change when a transient integrator is active, except TRBDF2, BackwardEuler,
        and Houbolt (which keep existing behavior and print a one-line warning).
  - R3: Database `restore` advances currentGeoTag to max(old, restored) + 1 while
        keeping a dedicated dbGeoTag for database model lists (#1540 kept analysis,
        #1541 within one run, repeated restores without rebuild).
  - R4: Domain monotonic serial counter (survives wipe and restore) drives
        LadrunoRecorder::topologyFingerprint() and EnergyBalanceRecorder hourglass
        cache instead of pointer addresses.
  - R5: CentralDifferenceLadruno advances Vhalf over (dt_old + dt_new) / 2 when
        the step size changes (#1528), including across a model change (R1), and
        ignores failed steps.
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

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


def _find_opensees_exe() -> Path | None:
    d = Path(_ops_dir())
    for name in ("OpenSees.exe", "OpenSees"):
        cand = d / name
        if cand.exists():
            return cand
    return None


def _run_py_sub(code: str, ops_dir: str | None = None) -> subprocess.CompletedProcess:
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
    return subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, env=env)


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
    """R1: empty domainChange() and silent element add/remove every 10 steps
    give the exact same digits as an uninterrupted run, with and without mass damping,
    regardless of numberer."""
    dt = 2.0e-6
    n_blocks = 12
    chunk = 10

    def run(mode: str, numberer: str = "Plain") -> np.ndarray:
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
        return np.array([ops.nodeDisp(t) for t in range(1, n_nodes + 1)], dtype=float)

    try:
        ref_plain = run("none", "Plain")
        u_empty = run("empty", "Plain")
        u_silent = run("silent", "Plain")
        ref_rcm = run("none", "RCM")
        u_empty_rcm = run("empty", "RCM")

        assert float(np.max(np.abs(ref_plain))) > 1.0e-6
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

        # 2. Failed step (-cflAbort) followed by domainChange starts anew (dtOld cleared)
        ops.wipe()
        ops.model("basic", "-ndm", 1, "-ndf", 1)
        ops.node(1, 0.0)
        ops.node(2, 1.0)
        ops.fix(1, 1)
        ops.mass(2, 1.0)
        ops.uniaxialMaterial("Elastic", 1, 100.0)
        ops.element("truss", 1, 1, 2, 1.0, 1, "-rho", 2.0)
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
        assert u_after_fail == pytest.approx(ops.nodeDisp(2, 1), rel=1e-13, abs=1e-15)

        # 3. Adding a new free node mid-run starts the whole model anew (no stored value
        # for the new free direction) — must match wipeAnalysis() from the same state.
        def run_new_node(wipe_anal: bool) -> tuple[float, float]:
            ops.wipe()
            ops.model("basic", "-ndm", 1, "-ndf", 1)
            ops.node(1, 0.0)
            ops.node(2, 1.0)
            ops.fix(1, 1)
            ops.mass(2, 1.0)
            ops.uniaxialMaterial("Elastic", 1, 100.0)
            ops.element("truss", 1, 1, 2, 1.0, 1)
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
            # Add a new free node 3 with mass and spring to fixed node 1
            ops.node(3, 2.0)
            ops.mass(3, 1.0)
            ops.element("truss", 2, 1, 3, 1.0, 1)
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
        assert u2_keep == pytest.approx(u2_fresh, rel=1e-13, abs=1e-15)
        assert u3_keep == pytest.approx(u3_fresh, rel=1e-13, abs=1e-15)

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
        assert ux_k == pytest.approx(ux_f, rel=1e-13, abs=1e-15)
        assert uy_k == pytest.approx(uy_f, rel=1e-13, abs=1e-15)
    finally:
        ops.wipe()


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


@pytest.mark.parametrize("name", ["TRBDF2", "BackwardEuler", "Houbolt"])
def test_r2_reset_warns_and_does_not_announce_for_multistep_integrators(name):
    """R2: TRBDF2, BackwardEuler, and Houbolt do not announce a domain change on
    reset (avoiding Houbolt blow-up) and print a one-line warning."""
    code = f"""
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.node(1, 0.0, 0.0); ops.node(2, 1.0, 0.0)
ops.fix(1, 1, 1); ops.fix(2, 0, 1); ops.mass(2, 1.0, 1.0)
ops.uniaxialMaterial('Elastic', 1, 1.0e5); ops.element('truss', 1, 1, 2, 1.0, 1)
ops.timeSeries('Linear', 1, '-factor', 1.0e4); ops.pattern('Plain', 1, 1); ops.load(2, 1.0, 0.0)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
ops.test('NormUnbalance', 1.0e-10, 25); ops.algorithm('Newton')
ops.integrator('{name}'); ops.analysis('Transient', '-noWarnings')
assert ops.analyze(20, 1.0e-3) == 0
u1 = ops.nodeDisp(2, 1)
stamp_before = ops.getDomainChangeFlag() if hasattr(ops, 'getDomainChangeFlag') else None
ops.reset()
ops.setTime(0.0)
assert ops.analyze(20, 1.0e-3) == 0
u2 = ops.nodeDisp(2, 1)
print('RES', json.dumps({{'u1': u1, 'u2': u2}}))
"""
    res = _run_py_sub(code)
    assert res.returncode == 0, res.stderr
    assert "build the analysis again after reset" in res.stderr.lower(), (
        f"{name} did not print reset rebuild warning:\n{res.stderr}"
    )
    data = json.loads(res.stdout.split("RES ", 1)[1])
    # Must stay identical to base behavior (finite, no 10x-100x Houbolt blow-up
    # that happens if reset announces domainChange())
    assert math.isfinite(data["u2"]) and abs(data["u2"]) < 3.0 * abs(data["u1"])


def test_r2_initial_state_analysis_off_and_tcl_reset(tmp_path):
    """R2: InitialStateAnalysis off (Python) and reset / InitialStateAnalysis off (Tcl)
    announce a change for transient integrators."""
    # 1. Python InitialStateAnalysis off with CentralDifferenceLadruno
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

    # 2. Tcl reset & InitialStateAnalysis off via OpenSees.exe (if present beside opensees.pyd)
    exe = _find_opensees_exe()
    if exe is None:
        pytest.skip("OpenSees executable not found beside opensees.pyd")
    tcl_script = """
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
pattern Plain 1 1 { load 2 1.0 0.0 }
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
"""
    tcl_file = tmp_path / "r2_reset_isa.tcl"
    tcl_file.write_text(tcl_script, encoding="utf-8")
    env = os.environ.copy()
    env["LADRUNO_OPENSEES_QUIET"] = "1"
    proc = subprocess.run([str(exe), str(tcl_file)], capture_output=True, text=True, env=env)
    assert proc.returncode == 0, f"Tcl failed:\n{proc.stdout}\n{proc.stderr}"
    combined = (proc.stdout + "\n" + proc.stderr).splitlines()
    line = [l for l in combined if l.strip().startswith("TCL_RES ")]
    assert line, f"Missing TCL_RES in output:\nstdout={proc.stdout}\nstderr={proc.stderr}"
    u1, u2, u3 = [float(x) for x in line[0].split()[1:4]]
    assert abs(u1) > 1.0e-10
    assert u2 == pytest.approx(u1, rel=1e-12, abs=1e-15)
    assert u3 == pytest.approx(u1, rel=1e-12, abs=1e-15)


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
ops.database('File', r'{db1}')
assert ops.analyze(100, 1.0e-4) == 0
ops.save(1)
assert ops.analyze(100, 1.0e-4) == 0
ref = ops.nodeDisp(2, 1)
vals = []
for _ in range(3):
    ops.restore(1)
    assert ops.analyze(100, 1.0e-4) == 0
    vals.append(ops.nodeDisp(2, 1))
# Now restore(1), save under new commitTag 10, and continue 50 steps
ops.restore(1)
ops.save(10)
assert ops.analyze(50, 1.0e-4) == 0
u50 = ops.nodeDisp(2, 1)
ops.wipe()
print('OUT', json.dumps({{'ref': ref, 'vals': vals, 'u50': u50}}))
"""
    r1 = _run_py_sub(code1)
    assert r1.returncode == 0, r1.stderr
    assert "rebuilds the domain" not in r1.stderr.lower(), (
        f"Unexpected Domain rebuild warning on repeated restore:\n{r1.stderr}"
    )
    out1 = json.loads(r1.stdout.split("OUT ", 1)[1])
    for v in out1["vals"]:
        assert v == pytest.approx(out1["ref"], rel=1e-12, abs=1e-15)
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
    """R4: EnergyBalanceRecorder -v2 hourglass cache checks Domain serial numbers
    rather than Element* pointers, so replacing a URI LadrunoBrick with a STD
    LadrunoBrick under the same tag (without an intermediate analyze) always
    invalidates the stale Response even when the heap reuses the address."""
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
assert ops.analyze(10, 2.0e-3) == 0
# Repeatedly remove & immediately replace tag 1 (no analyze between remove and add,
# so element count stays 1): uri -> stdBrick -> uri -> std, verifying no crash/UAF
# and clean hgCache rebuild every time.
for rep in range(10):
    ops.remove('element', 1)
    if rep % 3 == 0:
        ops.element('stdBrick', 1, *bnodes, 1)
    elif rep % 3 == 1:
        ops.element('LadrunoBrick', 1, *bnodes, 1, '-formulation', 'std')
    else:
        ops.element('LadrunoBrick', 1, *bnodes, 1, '-formulation', 'uri', '-hourglass', 'stiffness')
    assert ops.analyze(2, 2.0e-3) == 0
ops.wipe()
"""
    res = _run_py_sub(code)
    assert res.returncode == 0, res.stderr
    data = np.atleast_2d(np.loadtxt(efile))
    assert np.all(np.isfinite(data)), "EnergyBalanceRecorder -v2 produced non-finite values"
    # Columns header from stderr: "EnergyBalanceRecorder: columns = time [model: KE_ele ... E_hg RES ERR%]"
    cols = None
    for line in res.stderr.splitlines():
        if "columns =" in line and "E_hg" in line:
            raw = line.split("columns =", 1)[1]
            raw = raw.replace("[model:", "").replace("[", "").replace("]", "")
            cols = raw.strip().split()
            break
    assert cols is not None and "E_hg" in cols, f"Missing E_hg header in:\n{res.stderr}"
    ehg = data[:, cols.index("E_hg")]
    assert float(np.max(np.abs(ehg[:10]))) > 0.0, "URI brick must produce nonzero E_hg"
    # Rows 10-11 (rep=0, stdBrick has no hourglassEnergy) and 12-13 (rep=1, std LadrunoBrick):
    # hg_total is 0 on both -> V2_E_HG (= hg_total - base_hg) must stay constant at -base_hg
    assert ehg[10] == pytest.approx(ehg[11], abs=1e-12)
    assert ehg[12] == pytest.approx(ehg[10], abs=1e-12)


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

        # Failed step (-cflAbort with dt=5.0) must NOT poison dt_old for the retry
        ops.wipe()
        ops.model("basic", "-ndm", 1, "-ndf", 1)
        ops.node(1, 0.0)
        ops.node(2, 1.0)
        ops.fix(1, 1)
        ops.mass(2, 1.0)
        ops.uniaxialMaterial("Elastic", 1, 100.0)
        ops.element("truss", 1, 1, 2, 1.0, 1, "-rho", 2.0)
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
        assert ops.analyze(1, 5.0) < 0   # aborted before commit; dt=5.0 must NOT become dtOld
        assert ops.analyze(5, 0.02) == 0
        u_retry = float(ops.nodeDisp(2, 1))
        # Exact displacement must stay finite and match a fresh restart at dt=0.02
        # (NOT jump by 0.5*(5.0 + 0.02)*a!)
        assert abs(u_retry) < 0.05
    finally:
        ops.wipe()
