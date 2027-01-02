"""constraints Transformation keeps its memory when the domain changes at every step (#1725).

An element above 64 DOFs that touches a constrained node has a matrix and a vector of its own in
TransformationFE. setID() runs twice for each set-up of the analysis and made a new pair at each call: one
pair was lost at every change of the domain, 8 n^2 + 8 n + 56 bytes for n DOFs.

Two models that lose 27 and 55 MB or more between the two readings without the repair: one finite element with
`domainChange` before each step, and particles in the implicit MPM, which changes the domain by itself.

Each model runs in a child process, so that memory freed by an earlier test cannot hide the growth. The
number read is the memory that belongs to the process alone (Windows: private bytes; Linux: anonymous pages
in memory and in swap). It does not fall when the system moves pages out, as the resident memory does.

`constraints Auto` makes no such matrix, so it is the handler to take in an older build. With a moving
`mpm gridvel` it gives the same bits as Transformation for particles alone, and the message that refuses
Plain names it.
"""
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from _testbed import ops
from _testbed.subprocess_run import pinned_child

pytestmark = [pytest.mark.zone_a]

LIMIT = 5.0          # MB between the two readings; 27 and 55 or more without the repair, below 1 with it
SHARED = 64          # MAX_NUM_DOF of TransformationFE.cpp: up to here all elements share one matrix for each size


def private_mb():
    """Memory of this process alone, in MB (2^20 bytes)."""
    if sys.platform == "win32":      # ci-coverage: portable both branches read the same quantity, with two system calls
        import ctypes
        size_t = ctypes.c_size_t
        k32 = ctypes.WinDLL("kernel32")
        k32.GetCurrentProcess.restype = ctypes.c_void_p
        k32.K32GetProcessMemoryInfo.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_uint32]
        counters = (size_t * 10)()                       # PROCESS_MEMORY_COUNTERS_EX: 2 DWORD, then 9 SIZE_T
        assert k32.K32GetProcessMemoryInfo(k32.GetCurrentProcess(), counters, ctypes.sizeof(counters))
        return counters[9] / 2**20                       # PrivateUsage
    status = dict(line.split(":", 1) for line in Path("/proc/self/status").read_text().splitlines())
    return sum(int(status[key].split()[0]) for key in ("RssAnon", "VmSwap")) / 1024


def one_brick():
    """One 20_8_BrickUP (68 DOFs) on a fixed base, loaded by its weight, `domainChange` before each step."""
    corners = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
    middles = [(.5, 0, 0), (1, .5, 0), (.5, 1, 0), (0, .5, 0), (.5, 0, 1), (1, .5, 1), (.5, 1, 1), (0, .5, 1),
               (0, 0, .5), (1, 0, .5), (1, 1, .5), (0, 1, .5)]
    for first, ndf, points in ((1, 4, corners), (9, 3, middles)):        # the corners carry the pressure
        ops.model("basic", "-ndm", 3, "-ndf", ndf)
        for tag, (x, y, z) in enumerate(points, first):
            ops.node(tag, float(x), float(y), float(z))
            if z == 0:
                ops.fix(tag, 1, 1, 1, *[0] * (ndf - 3))
            elif z == 1 and ndf == 4:
                ops.fix(tag, 0, 0, 0, 1)
    ops.nDMaterial("ElasticIsotropic", 1, 2e6, 0.3, 1.7)
    ops.element("20_8_BrickUP", 1, *range(1, 21), 1, 2.2e6, 1.0, 1e-6, 1e-6, 1e-6, 0.0, 0.0, -9.81)
    analysis(20)

    def step():
        ops.domainChange()
        return ops.analyze(1, 1e-3)
    return step, 250, 1000, lambda: ops.nodeDisp(7, 3)


def mpm_block():
    """A block of 64 particles on a fixed base in the assembled implicit MPM: up to 27 nodes (81 DOFs) each."""
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("ElasticIsotropic", 1, 2e6, 0.3)
    ops.mpm("grid", 1, "-origin", 0., 0., 0., "-h", 0.25, "-cells", 3, 3, 4, "-basis", "bspline2")
    ops.mpm("mode", "implicit")
    ops.mpm("body", 1, "box", 0., 0., 0., 0.5, 0.5, 0.5, "-ppc", 2, "-mat", 1, "-rho", 1700.)
    ops.mpm("fix", "zmin", "xyz")
    ops.mpm("gravity", 0., 0., -9.81)
    analysis(40)
    return (lambda: ops.mpm("analyze", 1, 2.0**-9)), 20, 60, lambda: ops.mpm("particleData", "x")[-1] - 0.4375


def analysis(iterations, handler="Transformation"):
    ops.constraints(handler)
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1e-6, iterations)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient", "-noWarnings")


def child(model):
    ops.wipe()
    step, first, last, settlement = {"brick": one_brick, "mpm": mpm_block}[model]()
    read = {}
    for k in range(1, last + 1):
        rc = step()
        assert rc == 0, f"step {k}: {rc}"
        if k in (first, last):
            read[k] = private_mb()
    fixed = set(ops.getFixedNodes())
    dofs = [sum(ops.getNDF(n)[0] for n in ops.eleNodes(e)) for e in ops.getEleTags() if fixed & set(ops.eleNodes(e))]
    result = dict(read=[read[first], read[last]], dofs=dofs, settlement=settlement())
    ops.wipe()
    print("RESULT " + json.dumps(result), flush=True)


@pytest.mark.parametrize("model", ["brick", "mpm"])
def test_memory_stays_with_a_domain_change_at_every_step(model):
    if model == "mpm" and not hasattr(ops, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
    argv, env = pinned_child(["-u", str(Path(__file__).resolve()), model],
                             dict(os.environ, LADRUNO_OPENSEES_QUIET="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1"))
    run = subprocess.run(argv, env=env, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         text=True, encoding="utf-8", errors="replace", timeout=300)
    found = [line for line in run.stdout.splitlines() if line.startswith("RESULT ")]
    assert run.returncode == 0 and len(found) == 1, f"exit code {run.returncode}\n{run.stdout[-2000:]}"
    result = json.loads(found[0][7:])
    # the model does what it is for: elements above the limit at constrained nodes, and it moves
    assert result["dofs"] and max(result["dofs"]) > SHARED, result["dofs"]
    assert result["settlement"] < 0.0
    first, last = result["read"]
    assert last - first < LIMIT, f"the memory grew by {last - first:.1f} MB (from {first:.1f} to {last:.1f})"


def moving_base(handler):
    """A block of 64 particles on a base that moves by `mpm gridvel`, 15 steps: every number of the answer."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("ElasticIsotropic", 1, 2e6, 0.3)
    ops.mpm("grid", 1, "-origin", 0., 0., 0., "-h", 0.25, "-cells", 4, 3, 4, "-basis", "gimp")
    ops.mpm("mode", "implicit")
    ops.mpm("body", 1, "box", 0., 0., 0., 0.5, 0.5, 0.5, "-ppc", 2, "-mat", 1, "-rho", 1700.)
    ops.mpm("gridvel", "base", "box", -9., -9., -9., 9., 9., 0.01, "v", 0.2, -0.1, 0.)
    ops.mpm("gravity", 0., 0., -9.81)
    analysis(40, handler)
    try:
        assert ops.mpm("analyze", 15, 2.0**-9) == 0
        answer = [ops.mpm("particleData", field) for field in ("x", "v", "a", "F", "sig")]
        return answer + [ops.mpm("condForce", "base")] + [ops.nodeVel(tag) for tag in ops.getNodeTags()]
    finally:
        ops.wipe()


def test_auto_gives_the_bits_of_transformation_with_a_moving_gridvel(capfd):
    if not hasattr(ops, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
    answer = moving_base("Transformation")
    assert max(abs(v) for v in answer[4]) > 0.0 and max(answer[1]) > 0.1          # it has stresses, and it moves
    assert moving_base("Auto") == answer
    capfd.readouterr()
    with pytest.raises(Exception):
        moving_base("Plain")
    said = capfd.readouterr()
    assert "needs `constraints Transformation`, `Auto`, `Penalty` or `Lagrange`" in said.out + said.err


if __name__ == "__main__":
    child(sys.argv[1])
