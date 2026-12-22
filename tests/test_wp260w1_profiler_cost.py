"""WP-260w1 (#1242): what the coarse profiler costs, pinned at the binary level.

The WP-260 baseline table (#1158) found the coarse profiler was ~78 % of the
d1a deck's wall time at 1 thread. Two causes, two gates here:

1. Every scope read process CPU time (getrusage(RUSAGE_SELF) on Linux,
   GetProcessTimes on Windows) at entry and exit: a system call, 250-770 ns,
   growing with the thread count on Linux, against ~20 ns for the wall clock.
   Per-scope CPU is now opt-in (`profiler start -cpu`); without it every node's
   cpu_ns is 0 and the run-level cpu_ms_total is still measured.
2. d1a ran 204 M scopes, almost all SANISAND SAS-ME sub-stages called per
   Gauss point per substep. Five of them (stateDependent, stageArithmetic,
   stages, alphaCheck, drift) are now DEEP-only; update, predictor, substeps
   and tangent stay coarse (the WP-260 summarizer reads substeps).

The model is a small d1a: LadrunoBrick (bbar) + LadrunoSANISAND SAS-ME, a soil
column shaken at its base, so SAS-ME substeps run on every step.
"""
import math

import pytest

from _testbed import ops

pytestmark = pytest.mark.zone_a

DEEP_ONLY = ("stateDependent", "stageArithmetic", "stages", "alphaCheck", "drift")
NX, NY, NZ, NSTEPS = 1, 1, 4, 6


def _nid(ix, iy, iz):
    return 1 + ix + (NX + 1) * (iy + (NY + 1) * iz)


def _build(nsteps=NSTEPS):
    """The d1a deck of the WP-260 table at 1x1x4 elements."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    lx, ly, lz = 1.0, 1.0, 4.0
    for iz in range(NZ + 1):
        for iy in range(NY + 1):
            for ix in range(NX + 1):
                ops.node(_nid(ix, iy, iz), lx * ix / NX, ly * iy / NY, lz * iz / NZ)
    for iz in range(NZ + 1):
        for iy in range(NY + 1):
            for ix in range(NX + 1):
                nd = _nid(ix, iy, iz)
                if iz == 0:
                    ops.fix(nd, 1, 1, 1)
                elif iy in (0, NY):
                    ops.fix(nd, 0, 1, 0)
    for iz in range(1, NZ + 1):
        master = _nid(0, 0, iz)
        for iy in range(NY + 1):
            for ix in range(NX + 1):
                nd = _nid(ix, iy, iz)
                if nd != master:
                    ops.equalDOF(master, nd, 1, 3)

    rho = 2.0
    san = [264.32, 0.3129, 0.6944, 1.33090, 0.71, 0.027, 0.83, 0.45, 101.0,
           0.005, 1.3, 0.968, 3.5, 0.05, 5.75, 12.5, 1100.0, rho]
    ops.nDMaterial("LadrunoSANISAND", 1, *san, 129, 0, 1, 1e-7, 1e-4)
    tag = 1
    for iz in range(NZ):
        for iy in range(NY):
            for ix in range(NX):
                conn = (_nid(ix, iy, iz), _nid(ix + 1, iy, iz), _nid(ix + 1, iy + 1, iz),
                        _nid(ix, iy + 1, iz), _nid(ix, iy, iz + 1), _nid(ix + 1, iy, iz + 1),
                        _nid(ix + 1, iy + 1, iz + 1), _nid(ix, iy + 1, iz + 1))
                ops.element("LadrunoBrick", tag, *conn, 1, "-formulation", "bbar",
                            "-b", 0.0, 0.0, -rho * 9.81)
                tag += 1

    ops.updateMaterialStage("-material", 1, "-stage", 0)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    f = -100.0 * (lx / NX) * (ly / NY) / 4.0
    for iy in range(NY):
        for ix in range(NX):
            for nd in (_nid(ix, iy, NZ), _nid(ix + 1, iy, NZ),
                       _nid(ix + 1, iy + 1, NZ), _nid(ix, iy + 1, NZ)):
                ops.load(nd, 0.0, 0.0, f)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormDispIncr", 1e-8, 25)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0, "gravity stage failed"

    ops.updateMaterialStage("-material", 1, "-stage", 1)
    ops.loadConst("-time", 0.0)
    ops.wipeAnalysis()
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormDispIncr", 1e-6, 45)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    dt = 0.01
    ts_t = [i * dt for i in range(nsteps + 4)]
    ts_a = [3.5 * math.sin(2.0 * math.pi * 2.0 * t) for t in ts_t]
    ops.timeSeries("Path", 2, "-time", *ts_t, "-values", *ts_a)
    ops.pattern("UniformExcitation", 2, 1, "-accel", 2)
    return dt


def _profiled(tmp_path, run_id, *flags, nsteps=NSTEPS):
    """Build, profile the shaking stage with `flags`, and return the report path."""
    dt = _build(nsteps)
    ops.profiler("reset")
    ops.profiler("start", *flags)
    ok = ops.analyze(nsteps, dt)
    ops.profiler("stop")
    h5 = tmp_path / f"{run_id}.h5"
    ops.profiler("report", str(h5), "-run", run_id)
    ops.profiler("reset")
    ops.wipe()
    assert ok == 0, f"{run_id}: analysis failed"
    return h5


def test_sasme_substage_scopes_are_deep_only(tmp_path):
    """A coarse run reports SAS-ME's update/substeps but none of the five
    per-substep sub-stages; a deep run reports the sub-stages (so their absence
    from the coarse run is not vacuous). Names are HDF5 group names, so the raw
    bytes show presence without h5py."""
    coarse = _profiled(tmp_path, "coarse").read_bytes()
    deep = _profiled(tmp_path, "deep", "-deep").read_bytes()

    for name in ("update", "substeps"):
        assert f"sanisand.sasME.{name}".encode() in coarse, (
            f"coarse scope sanisand.sasME.{name} missing (the WP-260 summarizer reads substeps)")
    for name in ("stageArithmetic", "stages", "stateDependent"):
        assert f"sanisand.sasME.{name}".encode() in deep, (
            f"deep run lacks sanisand.sasME.{name}: the model no longer reaches SAS-ME substeps")
    for name in DEEP_ONLY:
        assert f"sanisand.sasME.{name}".encode() not in coarse, (
            f"sanisand.sasME.{name} is per-substep and must be DEEP-only (#1242)")


def _cpu_ns_of_nodes(h5path, run_id):
    h5py = pytest.importorskip("h5py")
    vals = {}
    with h5py.File(h5path, "r") as f:
        run = f["runs"][run_id]
        cpu_total = float(run.attrs["cpu_ms_total"])
        wall_total = float(run.attrs["wall_ms_total"])

        def visit(name, obj):
            if isinstance(obj, h5py.Group) and "cpu_ns" in obj.attrs:
                vals[name] = int(obj.attrs["cpu_ns"])
        run["rollup"].visititems(visit)
    return vals, cpu_total, wall_total


# Windows accounts process CPU in ~15.6 ms quanta, so a shorter run can read 0
# CPU honestly; the positive CPU checks need a run several quanta long.
MEASURABLE_MS = 100.0
LONG_NSTEPS = 60   # ~0.2 s on the Windows build: several CPU quanta


def test_no_scope_reads_cpu_without_the_flag(tmp_path):
    """Without -cpu no scope reads CPU time: every node's cpu_ns is 0, and the
    run total is still measured."""
    nodes, total, wall = _cpu_ns_of_nodes(
        _profiled(tmp_path, "wall_only", nsteps=LONG_NSTEPS), "wall_only")
    assert nodes, "no rollup nodes in the report"
    assert all(v == 0 for v in nodes.values()), (
        "a scope read CPU time without -cpu: "
        + ", ".join(k for k, v in nodes.items() if v)[:300])
    if wall >= MEASURABLE_MS:
        assert total > 0.0, "the run-level cpu_ms_total must still be measured"



def test_cpu_flag_restores_scope_cpu(tmp_path):
    """With -cpu the scopes carry CPU time again."""
    nodes, total, wall = _cpu_ns_of_nodes(
        _profiled(tmp_path, "with_cpu", "-cpu", nsteps=LONG_NSTEPS), "with_cpu")
    if wall < MEASURABLE_MS:
        pytest.skip(f"run too short ({wall:.0f} ms) to measure CPU time on this platform")
    assert total > 0.0
    assert any(v > 0 for v in nodes.values()), "-cpu given but no scope carries CPU time"
