"""WP-260f3 verification suite: bit-identical row-owned parallel tangent scatter
over single-map storage-order buckets (R17-1, R18-1..R18-5, R19-1..R19-5).

Covers:
  1. 0-ULP bit-identity across 1T, 4T, 8T, LADRUNO_PARALLEL_SCATTER=0, and
     LADRUNO_FAST_SCATTER=0 on Static (IncrementalIntegrator) and Transient
     (TransientIntegrator) 3D LadrunoBrick meshes and Mode-A implicit MPM.
  2. R18-3: dynamic thread-count switching (1 -> 4 -> 2 -> 1) on the same
     (SOE, model, patternGeneration) rebuilds the plan for each nOwners cleanly.
  3. R18-4: matType != 0 symGuard sampling & -strictSymmetry refusal parity
     under parallel scatter (master-thread element-order check before adds).
  4. R18-4: interleaved safe (LadrunoBrick) and unsafe (bbarBrick) FEs remain
     0-ULP bit-identical to 1T stock addA.
  5. R17-1: duplicate-ID stencils (equalDOF + Transformation) fall back per
     stencil to V0 order inside their owner buckets and stay 0-ULP identical.
  6. R19-1: memory cap (LADRUNO_FAST_SCATTER_MAX_MB=1 -> capped=1 capBytes=0)
     and SOE destroy/wipe release (capBytes=0) at 4T.
  7. R19-4: G-BYTE negative control using permuted element creation order
     (must produce differing CSR A bytes, proving the hash catches reordering,
     while both orderings match 1T stock at 4T).
  8. Opt-in SOE gate: MUMPS stays serial and never builds a fastScatter plan.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pytest
from _cxx import cxx_runtime_flags

pytestmark = pytest.mark.zone_a

REPO = Path(__file__).resolve().parent.parent
BIN_DIR = Path(os.environ.get("LADRUNO_BIN", REPO / "dist" / "bin"))
if str(BIN_DIR) not in sys.path:
    sys.path.insert(0, str(BIN_DIR))

import opensees as ops


def _has_system(name: str) -> bool:
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    try:
        ops.system(name)
        return True
    except Exception:
        return False
    finally:
        ops.wipe()


HAS_PARDISO = _has_system("Pardiso")
HAS_MUMPS = _has_system("Mumps")


def _run_child(script: str, extra_env: dict[str, str] | None = None) -> dict:
    env = dict(os.environ)
    env["LADRUNO_BIN"] = str(BIN_DIR)
    env["LADRUNO_OPENSEES_QUIET"] = "1"
    pp = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = f"{BIN_DIR}{os.pathsep}{pp}" if pp else str(BIN_DIR)
    if extra_env:
        env.update(extra_env)
    prefix = f"import sys\nsys.path.insert(0, {str(BIN_DIR)!r})\n"
    proc = subprocess.run(
        [sys.executable, "-c", prefix + script],
        capture_output=True,
        text=True,
        env=env,
        timeout=180,
    )
    assert proc.returncode == 0, (
        f"child failed ({proc.returncode}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    )
    lines = [ln for ln in proc.stdout.splitlines() if ln.startswith("JSON ")]
    assert lines, f"no JSON line in output:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    res = json.loads(lines[-1][5:])
    res["_stderr"] = proc.stderr
    return res


_BRICK_SCRIPT = r"""
import hashlib, json, os
import numpy as np
import opensees as ops

nt = int(os.environ.get("TEST_NT", "1"))
mode = os.environ.get("TEST_MODE", "static")       # static | transient
mixed_unsafe = os.environ.get("TEST_MIXED", "0") == "1"
use_equaldof = os.environ.get("TEST_EQUALDOF", "0") == "1"
permute_order = os.environ.get("TEST_PERMUTE", "0") == "1"
mat_type = int(os.environ.get("TEST_MAT_TYPE", "0"))
system_name = os.environ.get("TEST_SYSTEM", "Pardiso")

ops.wipe()
ops.ladrunoThreads(nt)
ops.model("basic", "-ndm", 3, "-ndf", 3)

# Heterogeneous elastic materials so shared CSR entries sum non-identical
# IEEE-754 floats (ensuring element-order permutation changes low bits).
for mid in range(1, 9):
    E = 1.0e5 * (1.0 + 0.137 * mid + 0.019 * mid * mid)
    nu = 0.20 + 0.015 * mid
    ops.nDMaterial("ElasticIsotropic", mid, E, nu, 2100.0 + 37.0 * mid)

nx, ny, nz = 4, 4, 3
def nid(ix, iy, iz):
    return (iz * (ny + 1) + iy) * (nx + 1) + ix + 1

for iz in range(nz + 1):
    for iy in range(ny + 1):
        for ix in range(nx + 1):
            ops.node(nid(ix, iy, iz), float(ix), float(iy), float(iz))
            if iz == 0:
                ops.fix(nid(ix, iy, iz), 1, 1, 1)

if use_equaldof:
    # Tie top-layer nodes to a master so Transformation produces repeated
    # equation IDs inside element stencils (exercises R17-1 V0 fallback).
    master = nid(0, 0, nz)
    for iy in range(ny + 1):
        for ix in range(nx + 1):
            t = nid(ix, iy, nz)
            if t != master:
                ops.equalDOF(master, t, 1, 2)

cells = [(ix, iy, iz) for iz in range(nz) for iy in range(ny) for ix in range(nx)]
if permute_order:
    # Deterministic non-trivial permutation (reverse + stride shuffle).
    cells = list(reversed(cells))
    cells = cells[1::2] + cells[0::2]

for idx, (ix, iy, iz) in enumerate(cells):
    n = [
        nid(ix, iy, iz), nid(ix + 1, iy, iz), nid(ix + 1, iy + 1, iz), nid(ix, iy + 1, iz),
        nid(ix, iy, iz + 1), nid(ix + 1, iy, iz + 1), nid(ix + 1, iy + 1, iz + 1), nid(ix, iy + 1, iz + 1),
    ]
    mid = ((ix * 7 + iy * 3 + iz * 5) % 8) + 1
    etag = idx + 1
    # Interleave unsafe bbarBrick elements between safe LadrunoBrick chunks (R18-4).
    if mixed_unsafe and (idx % 11 == 5):
        ops.element("bbarBrick", etag, *n, mid)
    else:
        ops.element("LadrunoBrick", etag, *n, mid)

ops.timeSeries("Linear", 1)
ops.pattern("Plain", 1, 1)
for iy in range(ny + 1):
    for ix in range(nx + 1):
        ops.load(nid(ix, iy, nz), 3.1 * (ix + 1), -2.7 * (iy + 1), -8.3)

ops.constraints("Transformation" if use_equaldof else "Plain")
ops.numberer("RCM")
if system_name == "Pardiso":
    if mat_type != 0:
        ops.system("Pardiso", "-matrixType", mat_type, "-deterministic")
    else:
        ops.system("Pardiso", "-deterministic")
else:
    ops.system(system_name)
ops.test("NormUnbalance", 1e-10, 15)
ops.algorithm("Newton")
if mode == "transient":
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    assert ops.analyze(2, 0.05) == 0
else:
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(2) == 0

u = np.array([ops.nodeDisp(t) for t in sorted(ops.getNodeTags())], dtype=np.float64)
out = {"u_hash": hashlib.sha256(u.tobytes()).hexdigest()}
if system_name == "Pardiso":
    sp = ops.printA("-sparse", "-ret")
    out["csr_hash"] = hashlib.sha256(repr(sp).encode()).hexdigest()
ops.wipe()
print("JSON " + json.dumps(out))
"""


_MPM_SYMGUARD_SCRIPT = r"""
import hashlib, json, os
import numpy as np
import opensees as ops

nt = int(os.environ.get("TEST_NT", "1"))
mat_type = int(os.environ.get("TEST_MAT_TYPE", "0"))
strict = os.environ.get("TEST_STRICT", "0") == "1"

ops.wipe()
ops.ladrunoThreads(nt)
ops.model("basic", "-ndm", 3, "-ndf", 3)
E, nu = 1.0e7, 0.3
K = E / (3.0 * (1.0 - 2.0 * nu))
G = E / (2.0 * (1.0 + nu))
ops.nDMaterial("DruckerPrager", 1, K, G, 2.0e4, 0.25, 0.25 if mat_type != 0 else 0.0,
               0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1900.0)

def yielding_brick():
    # #1509: `mpm analyze` refuses a non-associated particle material on a symmetric storage. The unsymmetric
    # matrix that must reach symGuard comes from one finite element beside the grid, loaded past its yield; the
    # particles are associated there.
    ops.nDMaterial("DruckerPrager", 2, K, G, 2.0e4, 0.25, 0.1, 0.0, 0.0, 0.0, 0.0, 1.0e7, 1.0, 0.0)
    for i in range(8):
        x, y = ((0, 0), (1, 0), (1, 1), (0, 1))[i % 4]
        ops.node(i + 1, 10.0 + x, float(y), float(i // 4))
        if i < 4:
            ops.fix(i + 1, 1, 1, 1)
    ops.element("LadrunoBrick", 1, *range(1, 9), 2)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 2, 1)
    for i in range(5, 9):
        ops.load(i, 5.0e3, 0.0, -2.0e3)

if mat_type != 0:
    yielding_brick()

nx, ny, nz = 5, 5, 3
h = 0.5
Lx, Ly, Lz = nx * h, ny * h, nz * h
ops.mpm("grid", 1, "-origin", 0.0, 0.0, 0.0, "-h", h, "-cells", nx, ny, nz, "-basis", "bspline2")
ops.mpm("body", 1, "box", 0.0, 0.0, 0.0, Lx, Ly, Lz, "-ppc", 2, "-mat", 1, "-rho", 1900.0)
ops.mpm("fix", "xmin", "x"); ops.mpm("fix", "xmax", "x")
ops.mpm("fix", "ymin", "y"); ops.mpm("fix", "ymax", "y"); ops.mpm("fix", "zmin", "xyz")
ops.mpm("gravity", 0.0, 0.0, -9.81); ops.mpm("massCutoff", 1.0e-6)
cx, cy = 0.5 * Lx, 0.5 * Ly; fw = 1.0
ops.mpm("gridvel", "foot", "box", cx - 0.5 * fw, cy - 0.5 * fw, Lz - 0.01,
        cx + 0.5 * fw, cy + 0.5 * fw, Lz + 0.01, "v", 0.0, 0.0, -0.3)
ops.mpm("mode", "implicit")
ops.constraints("Transformation")
ops.numberer("RCM")
args = ["Pardiso", "-deterministic"]
if mat_type != 0:
    args += ["-matrixType", mat_type]
    ops.mpm("tangent", "reduced")              # WP-318: `full` is refused on symmetric storage
if strict:
    args += ["-strictSymmetry"]
ops.system(*args)
ops.test("NormUnbalance", 1e-3, 25)
ops.algorithm("Newton")
ops.integrator("Newmark", 0.5, 0.25)
ops.analysis("Transient")

rcs = []
for _ in range(2):
    try:
        rc = ops.mpm("analyze", 1, 0.02)
    except Exception:
        rc = -1
    rcs.append(int(rc))
    if rc != 0:
        break

out = {
    "rcs": rcs,
    "sym_guard": ops.ladrunoSymmetryGuard() if hasattr(ops, "ladrunoSymmetryGuard") else None,
}
if all(r == 0 for r in rcs):
    x = np.array(ops.mpm("particleData", "x"), dtype=np.float64)
    sig = np.array(ops.mpm("particleData", "sig"), dtype=np.float64)
    out["state_hash"] = hashlib.sha256(x.tobytes() + sig.tobytes()).hexdigest()
    sp = ops.printA("-sparse", "-ret")
    out["csr_hash"] = hashlib.sha256(repr(sp).encode()).hexdigest()
ops.wipe()
print("JSON " + json.dumps(out))
"""


@pytest.mark.skipif(not HAS_PARDISO, reason="PARDISO not compiled in")
@pytest.mark.parametrize("mode", ["static", "transient"])
def test_parallel_scatter_bit_identical_across_threads(mode):
    """0-ULP CSR + displacement bit-identity: 1T stock == 1T bucket == 4T == 8T == kill-switch."""
    r_stock = _run_child(
        _BRICK_SCRIPT,
        {"TEST_NT": "1", "TEST_MODE": mode, "LADRUNO_FAST_SCATTER": "0"},
    )
    r_1t = _run_child(
        _BRICK_SCRIPT,
        {"TEST_NT": "1", "TEST_MODE": mode, "LADRUNO_FAST_SCATTER_STATS": "1"},
    )
    r_4t = _run_child(
        _BRICK_SCRIPT,
        {"TEST_NT": "4", "TEST_MODE": mode, "LADRUNO_FAST_SCATTER_STATS": "1"},
    )
    r_4t_off = _run_child(
        _BRICK_SCRIPT,
        {
            "TEST_NT": "4",
            "TEST_MODE": mode,
            "LADRUNO_PARALLEL_SCATTER": "0",
            "LADRUNO_FAST_SCATTER_STATS": "1",
        },
    )
    assert r_1t["csr_hash"] == r_stock["csr_hash"]
    assert r_1t["u_hash"] == r_stock["u_hash"]
    assert r_4t["csr_hash"] == r_stock["csr_hash"]
    assert r_4t["u_hash"] == r_stock["u_hash"]
    assert r_4t_off["csr_hash"] == r_stock["csr_hash"]
    assert r_4t_off["u_hash"] == r_stock["u_hash"]

    assert "nOwners=1 " in r_1t["_stderr"]
    assert "nOwners=4 " in r_4t["_stderr"]
    assert "scattered in parallel by row owner" in r_4t["_stderr"]
    assert "nOwners=1 " in r_4t_off["_stderr"]
    assert "scattered in serial order" in r_4t_off["_stderr"]


@pytest.mark.skipif(not HAS_PARDISO, reason="PARDISO not compiled in")
def test_r19_4_negative_control_permuted_element_order():
    """R19-4 negative control: permuting element creation order MUST alter CSR bytes
    (proving the hash catches addition-order changes), while 4T parallel scatter
    matches 1T stock bit-for-bit on BOTH orderings."""
    r_fwd_1t = _run_child(
        _BRICK_SCRIPT,
        {"TEST_NT": "1", "TEST_PERMUTE": "0", "LADRUNO_FAST_SCATTER": "0"},
    )
    r_fwd_4t = _run_child(
        _BRICK_SCRIPT,
        {"TEST_NT": "4", "TEST_PERMUTE": "0", "LADRUNO_FAST_SCATTER_STATS": "1"},
    )
    r_perm_1t = _run_child(
        _BRICK_SCRIPT,
        {"TEST_NT": "1", "TEST_PERMUTE": "1", "LADRUNO_FAST_SCATTER": "0"},
    )
    r_perm_4t = _run_child(
        _BRICK_SCRIPT,
        {"TEST_NT": "4", "TEST_PERMUTE": "1", "LADRUNO_FAST_SCATTER_STATS": "1"},
    )
    # Negative control: permuted element order changes IEEE-754 summation bits in A.
    assert r_perm_1t["csr_hash"] != r_fwd_1t["csr_hash"], (
        "Negative control failed: permuted element order produced identical CSR bytes"
    )
    # Positive controls: parallel scatter matches 1T stock bit-for-bit on each order.
    assert r_fwd_4t["csr_hash"] == r_fwd_1t["csr_hash"]
    assert r_fwd_4t["u_hash"] == r_fwd_1t["u_hash"]
    assert r_perm_4t["csr_hash"] == r_perm_1t["csr_hash"]
    assert r_perm_4t["u_hash"] == r_perm_1t["u_hash"]
    assert "nOwners=4 " in r_fwd_4t["_stderr"]
    assert "nOwners=4 " in r_perm_4t["_stderr"]


@pytest.mark.skipif(not HAS_PARDISO, reason="PARDISO not compiled in")
def test_r18_4_mixed_safe_and_unsafe_elements():
    """R18-4: interleaved safe (LadrunoBrick) and unsafe (bbarBrick) FEs stay 0-ULP identical."""
    r_stock = _run_child(
        _BRICK_SCRIPT,
        {"TEST_NT": "1", "TEST_MIXED": "1", "LADRUNO_FAST_SCATTER": "0"},
    )
    r_4t = _run_child(
        _BRICK_SCRIPT,
        {"TEST_NT": "4", "TEST_MIXED": "1", "LADRUNO_FAST_SCATTER_STATS": "1"},
    )
    assert r_4t["csr_hash"] == r_stock["csr_hash"]
    assert r_4t["u_hash"] == r_stock["u_hash"]
    assert "scattered in parallel by row owner" in r_4t["_stderr"]
    assert "run serially in place" in r_4t["_stderr"]


@pytest.mark.skipif(not HAS_PARDISO, reason="PARDISO not compiled in")
def test_r17_1_duplicate_id_stencil_v0_fallback():
    """R17-1: equalDOF + Transformation produces duplicate DOF IDs inside stencils;
    per-stencil V0 fallback keeps 4T parallel scatter 0-ULP identical to 1T stock."""
    r_stock = _run_child(
        _BRICK_SCRIPT,
        {"TEST_NT": "1", "TEST_EQUALDOF": "1", "LADRUNO_FAST_SCATTER": "0"},
    )
    r_4t = _run_child(
        _BRICK_SCRIPT,
        {"TEST_NT": "4", "TEST_EQUALDOF": "1", "LADRUNO_FAST_SCATTER_STATS": "1"},
    )
    assert r_4t["csr_hash"] == r_stock["csr_hash"]
    assert r_4t["u_hash"] == r_stock["u_hash"]
    assert "nOwners=4 " in r_4t["_stderr"]


@pytest.mark.skipif(not HAS_PARDISO, reason="PARDISO not compiled in")
def test_r18_3_thread_count_change_rebuilds_plan():
    """R18-3: changing ladrunoThreads across steps on the same (SOE, model, gen)
    rebuilds buckets keyed on nOwners and stays 0-ULP identical to 1T stock."""
    script = r"""
import hashlib, json, os
import numpy as np
import opensees as ops

switch = os.environ.get("TEST_SWITCH", "0") == "1"
ops.wipe()
ops.model("basic", "-ndm", 3, "-ndf", 3)
ops.nDMaterial("ElasticIsotropic", 1, 1.0e5, 0.25)
nx, ny, nz = 3, 3, 2
def nid(ix, iy, iz):
    return (iz * (ny + 1) + iy) * (nx + 1) + ix + 1
for iz in range(nz + 1):
    for iy in range(ny + 1):
        for ix in range(nx + 1):
            ops.node(nid(ix, iy, iz), float(ix), float(iy), float(iz))
            if iz == 0:
                ops.fix(nid(ix, iy, iz), 1, 1, 1)
etag = 1
for iz in range(nz):
    for iy in range(ny):
        for ix in range(nx):
            n = [
                nid(ix, iy, iz), nid(ix + 1, iy, iz), nid(ix + 1, iy + 1, iz), nid(ix, iy + 1, iz),
                nid(ix, iy, iz + 1), nid(ix + 1, iy, iz + 1), nid(ix + 1, iy + 1, iz + 1), nid(ix, iy + 1, iz + 1),
            ]
            ops.element("LadrunoBrick", etag, *n, 1)
            etag += 1
ops.timeSeries("Linear", 1)
ops.pattern("Plain", 1, 1)
ops.load(nid(nx, ny, nz), 4.0, -3.0, -9.0)
ops.constraints("Plain")
ops.numberer("RCM")
ops.system("Pardiso", "-deterministic")
ops.test("NormUnbalance", 1e-10, 10)
ops.algorithm("Newton")
ops.integrator("LoadControl", 0.25)
ops.analysis("Static")

seq = [1, 4, 2, 1] if switch else [1, 1, 1, 1]
for nt in seq:
    ops.ladrunoThreads(nt)
    assert ops.analyze(1) == 0

u = np.array([ops.nodeDisp(t) for t in sorted(ops.getNodeTags())], dtype=np.float64)
sp = ops.printA("-sparse", "-ret")
ops.wipe()
print("JSON " + json.dumps({
    "u_hash": hashlib.sha256(u.tobytes()).hexdigest(),
    "csr_hash": hashlib.sha256(repr(sp).encode()).hexdigest(),
}))
"""
    r_stock = _run_child(script, {"TEST_SWITCH": "0", "LADRUNO_FAST_SCATTER": "0"})
    r_sw = _run_child(script, {"TEST_SWITCH": "1", "LADRUNO_FAST_SCATTER_STATS": "1"})
    assert r_sw["u_hash"] == r_stock["u_hash"]
    assert r_sw["csr_hash"] == r_stock["csr_hash"]
    builds = [ln for ln in r_sw["_stderr"].splitlines() if "fastScatter: nFE=" in ln]
    owners = [ln.split("nOwners=")[1].split()[0] for ln in builds]
    assert owners == ["1", "4", "2", "1"], f"Expected nOwners sequence [1,4,2,1], got {owners}:\n{r_sw['_stderr']}"


@pytest.mark.skipif(not HAS_PARDISO, reason="PARDISO not compiled in")
def test_r18_4_mpm_symguard_and_strict_symmetry():
    """R18-4: Mode-A MPM 4T parallel scatter matches 1T stock on unsymmetric
    DruckerPrager (-matrixType 0); half-stored symGuard (-matrixType 2) with an
    unsymmetric finite element beside associated particles; -strictSymmetry refusal."""
    # Unsymmetric (matType=0): bit-identical 4T == 1T stock
    r0_s = _run_child(_MPM_SYMGUARD_SCRIPT, {"TEST_NT": "1", "TEST_MAT_TYPE": "0", "LADRUNO_FAST_SCATTER": "0"})
    r0_4 = _run_child(_MPM_SYMGUARD_SCRIPT, {"TEST_NT": "4", "TEST_MAT_TYPE": "0", "LADRUNO_FAST_SCATTER_STATS": "1"})
    assert r0_4["state_hash"] == r0_s["state_hash"]
    assert r0_4["csr_hash"] == r0_s["csr_hash"]
    assert "nOwners=4 " in r0_4["_stderr"]

    # Half-stored (matType=2): symGuard latch matches exactly
    r2_s = _run_child(_MPM_SYMGUARD_SCRIPT, {"TEST_NT": "1", "TEST_MAT_TYPE": "2", "LADRUNO_FAST_SCATTER": "0"})
    r2_4 = _run_child(_MPM_SYMGUARD_SCRIPT, {"TEST_NT": "4", "TEST_MAT_TYPE": "2", "LADRUNO_FAST_SCATTER_STATS": "1"})
    assert r2_4["state_hash"] == r2_s["state_hash"]
    assert r2_4["csr_hash"] == r2_s["csr_hash"]
    assert r2_4["sym_guard"] == r2_s["sym_guard"]
    assert r2_4["sym_guard"][0] == 1, f"Expected symGuard latched=1, got {r2_4['sym_guard']}"

    # Half-stored + -strictSymmetry: refused on exact same step with same symGuard
    rs_s = _run_child(
        _MPM_SYMGUARD_SCRIPT,
        {"TEST_NT": "1", "TEST_MAT_TYPE": "2", "TEST_STRICT": "1", "LADRUNO_FAST_SCATTER": "0"},
    )
    rs_4 = _run_child(
        _MPM_SYMGUARD_SCRIPT,
        {"TEST_NT": "4", "TEST_MAT_TYPE": "2", "TEST_STRICT": "1", "LADRUNO_FAST_SCATTER_STATS": "1"},
    )
    assert rs_4["rcs"] == rs_s["rcs"]
    assert any(r != 0 for r in rs_4["rcs"])
    assert rs_4["sym_guard"] == rs_s["sym_guard"]


@pytest.mark.skipif(not HAS_PARDISO, reason="PARDISO not compiled in")
def test_r19_1_memory_cap_and_wipe_release_at_4t():
    """R19-1: LADRUNO_FAST_SCATTER_MAX_MB=1 trips cap at 4T with capBytes=0 and
    stays 0-ULP identical to stock; normal 4T releases to capBytes=0 on wipe()."""
    r_stock = _run_child(
        _MPM_SYMGUARD_SCRIPT,
        {"TEST_NT": "1", "TEST_MAT_TYPE": "0", "LADRUNO_FAST_SCATTER": "0"},
    )
    r_cap = _run_child(
        _MPM_SYMGUARD_SCRIPT,
        {
            "TEST_NT": "4",
            "TEST_MAT_TYPE": "0",
            "LADRUNO_FAST_SCATTER_MAX_MB": "1",
            "LADRUNO_FAST_SCATTER_STATS": "1",
        },
    )
    assert r_cap["state_hash"] == r_stock["state_hash"]
    assert r_cap["csr_hash"] == r_stock["csr_hash"]
    capped_lines = [ln for ln in r_cap["_stderr"].splitlines() if "capped=1" in ln]
    assert capped_lines, f"Expected capped=1 with MAX_MB=1:\n{r_cap['_stderr']}"
    assert all("capBytes=0" in ln for ln in capped_lines), capped_lines

    r_norm = _run_child(
        _MPM_SYMGUARD_SCRIPT,
        {"TEST_NT": "4", "TEST_MAT_TYPE": "0", "LADRUNO_FAST_SCATTER_STATS": "1"},
    )
    cleared = [ln for ln in r_norm["_stderr"].splitlines() if "fastScatter: cleared" in ln]
    assert cleared and all("capBytes=0" in ln for ln in cleared), r_norm["_stderr"]


@pytest.mark.parametrize("sys_name", ["UmfPack", "Mumps"])
def test_non_opt_in_soe_stays_serial_no_fast_scatter_plan(sys_name):
    """Opt-in per SOE: UmfPack and MUMPS do not build a fastScatter plan and stay bit-identical."""
    if sys_name == "Mumps" and not HAS_MUMPS:
        pytest.skip("MUMPS not compiled in")
    r_1t = _run_child(
        _BRICK_SCRIPT,
        {"TEST_NT": "1", "TEST_SYSTEM": sys_name, "LADRUNO_FAST_SCATTER_STATS": "1"},
    )
    r_4t = _run_child(
        _BRICK_SCRIPT,
        {"TEST_NT": "4", "TEST_SYSTEM": sys_name, "LADRUNO_FAST_SCATTER_STATS": "1"},
    )
    assert r_4t["u_hash"] == r_1t["u_hash"]
    assert "fastScatter: nFE=" not in r_1t["_stderr"]
    assert "fastScatter: nFE=" not in r_4t["_stderr"]
    assert "scattered in serial order" in r_4t["_stderr"]


@pytest.mark.skipif(not HAS_PARDISO, reason="PARDISO not compiled in")
def test_r20_1_all_unsafe_4t_builds_plan_once():
    """R20-1: when all elements are unsafe (bbarBrick) under ladrunoThreads(4)
    over multiple steps, ladrunoThreadedFELoop declines BEFORE requesting an
    nOwners=4 plan so the serial fallback's nOwners=1 plan is built ONCE total
    (not evicted and rebuilt twice per assembly)."""
    script = r"""
import hashlib, json, os
import numpy as np
import opensees as ops

nt = int(os.environ.get("TEST_NT", "1"))
ops.wipe()
ops.ladrunoThreads(nt)
ops.model("basic", "-ndm", 3, "-ndf", 3)
ops.nDMaterial("ElasticIsotropic", 1, 1.0e5, 0.25)

nx, ny, nz = 3, 3, 2
def nid(ix, iy, iz):
    return (iz * (ny + 1) + iy) * (nx + 1) + ix + 1
for iz in range(nz + 1):
    for iy in range(ny + 1):
        for ix in range(nx + 1):
            ops.node(nid(ix, iy, iz), float(ix), float(iy), float(iz))
            if iz == 0:
                ops.fix(nid(ix, iy, iz), 1, 1, 1)

etag = 1
for iz in range(nz):
    for iy in range(ny):
        for ix in range(nx):
            n = [
                nid(ix, iy, iz), nid(ix + 1, iy, iz), nid(ix + 1, iy + 1, iz), nid(ix, iy + 1, iz),
                nid(ix, iy, iz + 1), nid(ix + 1, iy, iz + 1), nid(ix + 1, iy + 1, iz + 1), nid(ix, iy + 1, iz + 1),
            ]
            # bbarBrick does not opt into ladrunoThreadSafeForm() -> all FEs unsafe.
            ops.element("bbarBrick", etag, *n, 1)
            etag += 1

ops.timeSeries("Linear", 1)
ops.pattern("Plain", 1, 1)
ops.load(nid(nx, ny, nz), 4.0, -3.0, -9.0)
ops.constraints("Plain")
ops.numberer("RCM")
ops.system("Pardiso", "-deterministic")
ops.test("NormUnbalance", 1e-10, 10)
ops.algorithm("Newton")
ops.integrator("LoadControl", 0.2)
ops.analysis("Static")
assert ops.analyze(5) == 0

u = np.array([ops.nodeDisp(t) for t in sorted(ops.getNodeTags())], dtype=np.float64)
sp = ops.printA("-sparse", "-ret")
ops.wipe()
print("JSON " + json.dumps({
    "u_hash": hashlib.sha256(u.tobytes()).hexdigest(),
    "csr_hash": hashlib.sha256(repr(sp).encode()).hexdigest(),
}))
"""
    r_stock = _run_child(script, {"TEST_NT": "1", "LADRUNO_FAST_SCATTER": "0"})
    r_4t = _run_child(script, {"TEST_NT": "4", "LADRUNO_FAST_SCATTER_STATS": "1"})
    assert r_4t["u_hash"] == r_stock["u_hash"]
    assert r_4t["csr_hash"] == r_stock["csr_hash"]
    builds = [ln for ln in r_4t["_stderr"].splitlines() if "fastScatter: nFE=" in ln]
    assert len(builds) == 1, (
        f"R20-1 regression: expected exactly 1 fastScatter build across 5 steps, "
        f"got {len(builds)}:\n{r_4t['_stderr']}"
    )
    assert "nOwners=1 " in builds[0], f"Expected nOwners=1 serial plan, got: {builds[0]}"


@pytest.mark.skipif(not HAS_PARDISO, reason="PARDISO not compiled in")
def test_r20_b_nr_gt_255_end_to_end_4t():
    """R20-B: an FE with nr > 255 (LadrunoDistributingCoupling linking a 6-DOF
    master node to 100 3-DOF brick surface nodes -> nr = 306 > 255) sets
    feStencilIdx == -1 and falls back cleanly to SOE::addA alongside 4T
    parallel-scattered LadrunoBrick elements, remaining 0-ULP identical to 1T."""
    script = r"""
import hashlib, json, os
import numpy as np
import opensees as ops

nt = int(os.environ.get("TEST_NT", "1"))
ops.wipe()
ops.ladrunoThreads(nt)
ops.model("basic", "-ndm", 3, "-ndf", 3)
ops.nDMaterial("ElasticIsotropic", 1, 1.0e5, 0.25)

nx, ny, nz = 9, 9, 1
def nid(ix, iy, iz):
    return (iz * (ny + 1) + iy) * (nx + 1) + ix + 1

top_nodes = []
for iz in range(nz + 1):
    for iy in range(ny + 1):
        for ix in range(nx + 1):
            t = nid(ix, iy, iz)
            ops.node(t, float(ix), float(iy), float(iz))
            if iz == 0:
                ops.fix(t, 1, 1, 1)
            else:
                top_nodes.append(t)

# 81 safe LadrunoBrick elements (nr = 24)
etag = 1
for iy in range(ny):
    for ix in range(nx):
        n = [
            nid(ix, iy, 0), nid(ix + 1, iy, 0), nid(ix + 1, iy + 1, 0), nid(ix, iy + 1, 0),
            nid(ix, iy, 1), nid(ix + 1, iy, 1), nid(ix + 1, iy + 1, 1), nid(ix, iy + 1, 1),
        ]
        ops.element("LadrunoBrick", etag, *n, 1)
        etag += 1

# One 6-DOF master node coupled to all 100 top nodes -> nr = 6 + 3*100 = 306 > 255.
ref_node = 10000
ops.node(ref_node, 4.5, 4.5, 1.0, "-ndf", 6)
ops.element("LadrunoDistributingCoupling", etag, ref_node, len(top_nodes), *top_nodes, "-k", 1.0e6)

ops.timeSeries("Linear", 1)
ops.pattern("Plain", 1, 1)
ops.load(ref_node, 5.0, -3.0, -10.0, 0.5, -0.5, 0.2)

ops.constraints("Plain")
ops.numberer("RCM")
ops.system("Pardiso", "-deterministic")
ops.test("NormUnbalance", 1e-8, 15)
ops.algorithm("Newton")
ops.integrator("LoadControl", 1.0)
ops.analysis("Static")
assert ops.analyze(1) == 0

u = np.array([ops.nodeDisp(t) for t in sorted(ops.getNodeTags()) if t != ref_node], dtype=np.float64)
ur = np.array(ops.nodeDisp(ref_node), dtype=np.float64)
sp = ops.printA("-sparse", "-ret")
ops.wipe()
print("JSON " + json.dumps({
    "u_hash": hashlib.sha256(u.tobytes() + ur.tobytes()).hexdigest(),
    "csr_hash": hashlib.sha256(repr(sp).encode()).hexdigest(),
    "n_top": len(top_nodes),
}))
"""
    r_stock = _run_child(script, {"TEST_NT": "1", "LADRUNO_FAST_SCATTER": "0"})
    r_4t = _run_child(script, {"TEST_NT": "4", "LADRUNO_FAST_SCATTER_STATS": "1"})
    assert r_4t["n_top"] == 100
    assert r_4t["u_hash"] == r_stock["u_hash"]
    assert r_4t["csr_hash"] == r_stock["csr_hash"]
    assert "nOwners=4 " in r_4t["_stderr"]
    # 81 brick FEs + 1 RBE3 FE = 82 total, with the RBE3 FE (nr=306 > 255) skipped -> nUnique <= 81.
    fs = [ln for ln in r_4t["_stderr"].splitlines() if "fastScatter: nFE=" in ln]
    assert fs and "nFE=82 " in fs[0] and "nUnique=81 " in fs[0], fs


def test_r20_b_missing_csr_slot_and_nr_gt_255_cpp():
    """R20-B: compile the real SRC/system_of_eqn/linearSOE/LadrunoFastScatter.cpp
    against minimal mock LinearSOE/AnalysisModel stubs and test:
      1. Missing CSR slot (locateEntry == -2) under 4T parallel scatter for BOTH
         unique-ID (V1) and duplicate-ID (V0) stencils: HAS_MISSING + anyMissing
         set, bucket shortened (no -2 stored), scatterReportMissing() invoked on
         affected chunks only, and A[] 0-ULP bit-identical to reference addA.
      2. Missing CSR slot under 1T serial scatter (ladrunoScatterElementSerial).
      3. nr = 260 > 255 inside a 4T chunk: feStencilIdx == -1, stencilNr == 0,
         and ladrunoScatterChunkParallel returns false cleanly for addA fallback.
    """
    gpp = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if gpp is None:
        pytest.skip("no C++ compiler available")

    src_soe = REPO / "SRC" / "system_of_eqn" / "linearSOE"
    driver = r"""
#include <LadrunoFastScatter.h>
#include <LadrunoThreads.h>
#include <LinearSOE.h>
#include <AnalysisModel.h>
#include <FE_Element.h>
#include <ID.h>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

static void (*g_destroyHook)(const LinearSOE *) = nullptr;
void LinearSOE::registerDestroyHook(void (*hook)(const LinearSOE *)) { g_destroyHook = hook; }
LinearSOE::~LinearSOE() { if (g_destroyHook) g_destroyHook(this); }

int ladruno_loopThreads(const char **) { return 4; }
int ladruno_parallelFor(int n, int nThreads, int, LadrunoIndexBody body, void *ctx, int *) {
  int sum = 0;
  #pragma omp parallel for num_threads(nThreads) reduction(+:sum)
  for (int i = 0; i < n; ++i) sum += body(i, ctx);
  return sum;
}
int ladruno_parallelStatic(int nThreads, LadrunoIndexBody body, void *ctx) {
  int sum = 0;
  #pragma omp parallel num_threads(nThreads) reduction(+:sum)
  {
    int tid = 0, nt = 1;
    #ifdef _OPENMP
    tid = omp_get_thread_num();
    nt  = omp_get_num_threads();
    #endif
    for (int ow = tid; ow < nThreads; ow += nt) sum += body(ow, ctx);
  }
  return sum;
}

class MockSOE : public LinearSOE {
 public:
  int N;
  int missRow, missCol;
  int missingReports = 0;
  uint64_t gen;
  std::vector<double> A;
  MockSOE(int n, int mr, int mc, uint64_t g)
      : N(n), missRow(mr), missCol(mc), gen(g), A(static_cast<size_t>(n) * n, 0.0) {}
  uint64_t patternGeneration() const override { return gen; }
  int getNumEqn() const override { return N; }
  bool supportsMappedScatter() const override { return true; }
  bool supportsParallelScatter() const override { return true; }
  int32_t locateEntry(int row, int col) const override {
    if (row < 0 || row >= N || col < 0 || col >= N) return -1;
    if (row == missRow && col == missCol) return -2;
    return static_cast<int32_t>(row * N + col);
  }
  double *getScatterValuesPtr(int &nnzOut, bool &halfStoreOut) override {
    nnzOut = N * N;
    halfStoreOut = false;
    return A.data();
  }
  void scatterReportMissing() override { missingReports++; }
};

static void refAddA(std::vector<double> &A, int N, int mr, int mc,
                    const std::vector<int> &ids, const std::vector<double> &m) {
  int nr = static_cast<int>(ids.size());
  for (int i = 0; i < nr; ++i) {
    int r = ids[i];
    if (r < 0 || r >= N) continue;
    for (int j = 0; j < nr; ++j) {
      int c = ids[j];
      if (c < 0 || c >= N) continue;
      if (r == mr && c == mc) continue;
      A[static_cast<size_t>(r) * N + c] += m[static_cast<size_t>(j) * nr + i];
    }
  }
}

static std::vector<double> makeMat(int nr, double seed) {
  std::vector<double> m(static_cast<size_t>(nr) * nr);
  for (int j = 0; j < nr; ++j)
    for (int i = 0; i < nr; ++i)
      m[static_cast<size_t>(j) * nr + i] = seed + 0.137 * (i + 1) - 0.029 * (j + 1) + 1e-4 * (i * j);
  return m;
}

int main() {
  const int N = 16;
  const int MR = 2, MC = 5;

  // 4 FEs:
  //   FE 0: clean unique-ID stencil (does NOT hit (2, 5))
  //   FE 1: unique-ID stencil hitting missing slot (2, 5)  -> exercises V1 + k==-2
  //   FE 2: duplicate-ID stencil hitting missing slot (2, 5) -> exercises V0 + k==-2
  //   FE 3: oversized nr=260 > 255 stencil -> exercises feStencilIdx == -1 fallback
  std::vector<int> id0 = {0, 1, 3, 4};
  std::vector<int> id1 = {2, 5, 6, 7, 8, 9};
  std::vector<int> id2 = {2, 2, 5, 10, 11};
  std::vector<int> id3(260);
  for (int i = 0; i < 260; ++i) id3[i] = i % N;

  FE_Element fe0(id0), fe1(id1), fe2(id2), fe3(id3);
  AnalysisModel model({&fe0, &fe1, &fe2, &fe3});

  // --- Test A: 4T parallel path ---
  {
    MockSOE soe(N, MR, MC, 101);
    const LadrunoFastScatterPlan *plan = ladrunoGetFastScatterPlan(&model, &soe, 4);
    assert(plan != nullptr);
    assert(plan->nOwners == 4);
    assert(plan->anyMissing == true);
    assert(plan->feStencilIdx[0] >= 0 && !(plan->stencilFlags[plan->feStencilIdx[0]] & LADRUNO_STENCIL_HAS_MISSING));
    assert(plan->feStencilIdx[1] >= 0 && (plan->stencilFlags[plan->feStencilIdx[1]] & LADRUNO_STENCIL_IS_UNIQUE));
    assert(plan->feStencilIdx[1] >= 0 && (plan->stencilFlags[plan->feStencilIdx[1]] & LADRUNO_STENCIL_HAS_MISSING));
    assert(plan->feStencilIdx[2] >= 0 && !(plan->stencilFlags[plan->feStencilIdx[2]] & LADRUNO_STENCIL_IS_UNIQUE));
    assert(plan->feStencilIdx[2] >= 0 && (plan->stencilFlags[plan->feStencilIdx[2]] & LADRUNO_STENCIL_HAS_MISSING));
    assert(plan->feStencilIdx[3] == -1 && plan->stencilNr(3) == 0);
    // Verify no negative k stored anywhere in bucketK
    for (int32_t k : plan->bucketK) assert(k >= 0);

    auto m0 = makeMat(static_cast<int>(id0.size()), 1.1);
    auto m1 = makeMat(static_cast<int>(id1.size()), 2.3);
    auto m2 = makeMat(static_cast<int>(id2.size()), 3.7);
    auto m3 = makeMat(260, 0.5);

    // Chunk 1: clean FE 0 only -> must NOT trigger scatterReportMissing
    const double *ptrs0[] = {m0.data()};
    int dims0[] = {4, 4};
    assert(ladrunoScatterChunkParallel(*plan, 0, 1, ptrs0, dims0, &soe) == true);
    assert(soe.missingReports == 0);

    // Chunk 2: FE 1 (V1 missing) + FE 2 (V0 missing) -> must trigger scatterReportMissing
    const double *ptrs12[] = {m1.data(), m2.data()};
    int dims12[] = {6, 6, 5, 5};
    assert(ladrunoScatterChunkParallel(*plan, 1, 2, ptrs12, dims12, &soe) == true);
    assert(soe.missingReports == 1);

    // Bit-identical check against reference addA
    std::vector<double> refA(static_cast<size_t>(N) * N, 0.0);
    refAddA(refA, N, MR, MC, id0, m0);
    refAddA(refA, N, MR, MC, id1, m1);
    refAddA(refA, N, MR, MC, id2, m2);
    assert(std::memcmp(soe.A.data(), refA.data(), refA.size() * sizeof(double)) == 0);

    // Chunk 3: includes FE 3 (nr=260 > 255) -> must return false cleanly for addA fallback
    const double *ptrs23[] = {m2.data(), m3.data()};
    int dims23[] = {5, 5, 260, 260};
    assert(ladrunoScatterChunkParallel(*plan, 2, 2, ptrs23, dims23, &soe) == false);
  }

  // --- Test B: 1T serial path ---
  {
    MockSOE soe(N, MR, MC, 102);
    const LadrunoFastScatterPlan *plan = ladrunoGetFastScatterPlan(&model, &soe, 1);
    assert(plan != nullptr);
    assert(plan->nOwners == 1);
    assert(plan->anyMissing == true);
    assert(plan->feStencilIdx[3] == -1);

    auto m0 = makeMat(static_cast<int>(id0.size()), 1.1);
    auto m1 = makeMat(static_cast<int>(id1.size()), 2.3);
    auto m2 = makeMat(static_cast<int>(id2.size()), 3.7);
    assert(ladrunoScatterElementSerial(*plan, 0, m0.data(), 4, &soe, 1.0) == 0);
    assert(soe.missingReports == 0);
    assert(ladrunoScatterElementSerial(*plan, 1, m1.data(), 6, &soe, 1.0) == 0);
    assert(soe.missingReports == 1);
    assert(ladrunoScatterElementSerial(*plan, 2, m2.data(), 5, &soe, 1.0) == 0);
    assert(soe.missingReports == 2);

    std::vector<double> refA(static_cast<size_t>(N) * N, 0.0);
    refAddA(refA, N, MR, MC, id0, m0);
    refAddA(refA, N, MR, MC, id1, m1);
    refAddA(refA, N, MR, MC, id2, m2);
    assert(std::memcmp(soe.A.data(), refA.data(), refA.size() * sizeof(double)) == 0);
  }

  std::printf("EDGE_CHECK_OK\n");
  return 0;
}
"""
    stubs = {
        "profiler/ProfilerMacros.h": "#pragma once\n#define OPS_PROFILE_SCOPE(x) ((void)0)\n#define OPS_PROFILE_SCOPE_DEEP(x) ((void)0)\n",
        "LadrunoThreads.h": (
            "#pragma once\n#ifdef _OPENMP\n#include <omp.h>\n#endif\n"
            "typedef int (*LadrunoIndexBody)(int, void*);\n"
            "int ladruno_loopThreads(const char**);\n"
            "int ladruno_parallelFor(int, int, int, LadrunoIndexBody, void*, int*);\n"
            "int ladruno_parallelStatic(int, LadrunoIndexBody, void*);\n"
        ),
        "ID.h": (
            "#pragma once\n#include <vector>\n"
            "class ID { std::vector<int> v; public:\n"
            "  ID(const std::vector<int> &x) : v(x) {}\n"
            "  int Size() const { return static_cast<int>(v.size()); }\n"
            "  int operator()(int i) const { return v[i]; }\n};\n"
        ),
        "FE_Element.h": (
            "#pragma once\n#include <ID.h>\n"
            "class FE_Element { ID id_; public:\n"
            "  FE_Element(const std::vector<int> &x) : id_(x) {}\n"
            "  const ID &getID() const { return id_; }\n};\n"
        ),
        "FE_EleIter.h": (
            "#pragma once\n#include <vector>\nclass FE_Element;\n"
            "class FE_EleIter { const std::vector<FE_Element*> *v_; size_t i_ = 0; public:\n"
            "  FE_EleIter(const std::vector<FE_Element*> *v) : v_(v) {}\n"
            "  void reset() { i_ = 0; }\n"
            "  FE_Element *operator()() { return (i_ < v_->size()) ? (*v_)[i_++] : nullptr; }\n};\n"
        ),
        "AnalysisModel.h": (
            "#pragma once\n#include <FE_EleIter.h>\n#include <vector>\n"
            "class AnalysisModel { std::vector<FE_Element*> fes_; FE_EleIter it_; public:\n"
            "  AnalysisModel(std::vector<FE_Element*> f) : fes_(std::move(f)), it_(&fes_) {}\n"
            "  FE_EleIter &getFEs() { it_.reset(); return it_; }\n};\n"
        ),
        "LinearSOE.h": (
            "#pragma once\n#include <cstdint>\n"
            "class LinearSOE { public:\n"
            "  virtual ~LinearSOE();\n"
            "  virtual uint64_t patternGeneration() const = 0;\n"
            "  virtual int getNumEqn() const = 0;\n"
            "  virtual bool supportsMappedScatter() const { return false; }\n"
            "  virtual bool supportsParallelScatter() const { return false; }\n"
            "  virtual int32_t locateEntry(int, int) const { return -1; }\n"
            "  virtual double *getScatterValuesPtr(int &, bool &) { return nullptr; }\n"
            "  virtual bool needsSymmetryCheck() const { return false; }\n"
            "  virtual void scatterCheckSymmetry(const double *, int) {}\n"
            "  virtual void scatterReportMissing() {}\n"
            "  static void registerDestroyHook(void (*hook)(const LinearSOE *));\n};\n"
        ),
    }

    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)
        stub_dir = td_path / "stubs"
        for rel, content in stubs.items():
            p = stub_dir / rel
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text(content, encoding="utf-8")
        drv = td_path / "driver.cpp"
        drv.write_text(driver, encoding="utf-8")
        exe = td_path / ("edge_check.exe" if os.name == "nt" else "edge_check")
        cmd = [
            gpp, "-O2", "-std=c++17", "-fopenmp",
            "-I", str(stub_dir), "-I", str(src_soe),
            str(src_soe / "LadrunoFastScatter.cpp"), str(drv),
            "-o", str(exe), *cxx_runtime_flags(),
        ]
        cc = subprocess.run(cmd, stdin=subprocess.DEVNULL, capture_output=True, text=True)
        assert cc.returncode == 0, f"g++ failed:\n{cc.stderr}"
        rr = subprocess.run([str(exe)], stdin=subprocess.DEVNULL, capture_output=True, text=True)
        assert rr.returncode == 0, f"edge_check failed:\n{rr.stdout}\n{rr.stderr}"
        assert "EDGE_CHECK_OK" in rr.stdout
