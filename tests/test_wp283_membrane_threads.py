"""WP-283 -- LadrunoMembrane on the WP-192 threaded element loops.

A LadrunoMembrane loads the frames it rests on: in addLoad() it builds partial
trapezoidal beam loads and calls frame->addLoad(). WP-283 makes that safe to
thread and removes the cached Element* that used to carry it:

* the cross-element write happens only in addLoad(), on the serial
  Domain::applyLoad path -- never inside the threaded update / tangent /
  residual / commit loops;
* the membrane opts in (ladrunoThreadSafeUpdate/Form) only once its transfer
  is resolved, so the lazy resolveAndBuildTransfer() (Domain lookups, frame
  setResponse("localAxes"), opserr) always runs serially in its place;
* the frames are looked up by TAG at every addLoad(), so a frame removed and
  re-added with the same tag (the YOO RevB beam-hinge replay) receives its
  slab load instead of a write into the freed element.

Test: a 3 x 2 bay floor of membranes on forceBeamColumn frames and columns,
gravity (static) + ground motion (transient) + a remove-and-re-add of a loaded
interior beam (as a different class, so the old block is not reused) + a
static stage after it. The full-field digest (disp, vel, reactions every step,
and the re-added frame's force) is the SAME at 1 / 2 / 4 threads; the floor
is in vertical equilibrium after the re-add (the slab load reached the new
frame); and before the re-add every element ran threaded.

See the WP-283 addendum of
`Ladruno_implementation/192_ladruno_threaded_element_loops_adr.md`.
"""
import hashlib
import math
import os
import sys

import pytest

_DIST_BIN = os.environ.get("LADRUNO_DIST_BIN") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "dist", "bin")
if os.path.isdir(_DIST_BIN) and _DIST_BIN not in sys.path:
    sys.path.insert(0, _DIST_BIN)

from _testbed import ops                        # noqa: E402
from _testbed.subprocess_run import run_python_script   # noqa: E402


_OPENMP_PROBE = (
    "import sys; sys.path.insert(0, %r)\n"
    "import opensees as ops\n"
    "print('LADRUNO_PROBE_HW', ops.ladrunoThreads(1 << 20))\n"
)
_OPENMP_ABSENT_MARKER = "built WITHOUT LADRUNO_OPENMP"


def _probe():
    try:
        code, out = run_python_script(_OPENMP_PROBE % _DIST_BIN)
    except Exception:
        return True, ""
    if code != 0 or "LADRUNO_PROBE_HW" not in out:
        return True, ""
    if _OPENMP_ABSENT_MARKER in out:
        return False, "binary built with LADRUNO_OPENMP=OFF: nothing to thread"
    return True, ""


_OPENMP_IN, _SKIP_WHY = _probe()

pytestmark = [
    pytest.mark.zone_a,
    pytest.mark.skipif(not _OPENMP_IN, reason=_SKIP_WHY),
]

NX, NY = 3, 2
LX, LY, H = 6.0, 5.0, 3.0
Q = 5.0                      # slab pressure, kN/m2 (-pressure)
E, NU, G = 30.0e6, 0.2, 12.5e6
A, J, IY, IZ = 0.18, 0.002, 0.003, 0.003
REPLAYED = None              # the interior beam that is removed and re-added


def _threads_available():
    hw = ops.ladrunoThreads(1024)
    ops.ladrunoThreads(1)
    return [n for n in (1, 2, 4) if n <= hw]


def _floor():
    """3 x 2 bays: forceBeamColumn columns (fixed bases) and beams, one
    LadrunoMembrane per bay with in-plane stiffness and mass."""
    global REPLAYED
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)      # beams
    ops.geomTransf("Linear", 2, 1.0, 0.0, 0.0)      # columns
    ops.section("Elastic", 1, E, A, IZ, IY, G, J)
    ops.beamIntegration("Lobatto", 1, 1, 5)

    top, base = {}, {}
    t = 1
    for i in range(NX + 1):
        for j in range(NY + 1):
            top[(i, j)] = t
            ops.node(t, i * LX, j * LY, H)
            ops.mass(t, 0.5, 0.5, 0.5, 0.0, 0.0, 0.0)
            base[(i, j)] = 1000 + t
            ops.node(1000 + t, i * LX, j * LY, 0.0)
            ops.fix(1000 + t, 1, 1, 1, 1, 1, 1)
            t += 1

    e = 1
    for (i, j), n in sorted(top.items()):
        ops.element("forceBeamColumn", 5000 + n, base[(i, j)], n, 2, 1)
    xbeam, ybeam = {}, {}
    for j in range(NY + 1):
        for i in range(NX):
            xbeam[(i, j)] = 100 + e
            ops.element("forceBeamColumn", 100 + e, top[(i, j)], top[(i + 1, j)], 1, 1)
            e += 1
    for i in range(NX + 1):
        for j in range(NY):
            ybeam[(i, j)] = 100 + e
            ops.element("forceBeamColumn", 100 + e, top[(i, j)], top[(i, j + 1)], 1, 1)
            e += 1
    # an interior beam shared by two bays: the one the hinge replay re-adds
    REPLAYED = xbeam[(1, 1)]

    mem = []
    for i in range(NX):
        for j in range(NY):
            tag = 2000 + 10 * i + j
            ops.element("LadrunoMembrane", tag,
                        "-nodes", top[(i, j)], top[(i + 1, j)],
                        top[(i + 1, j + 1)], top[(i, j + 1)],
                        "-frames", xbeam[(i, j)], ybeam[(i + 1, j)],
                        xbeam[(i, j + 1)], ybeam[(i, j)],
                        "-method", "tributary",
                        "-pressure", Q,
                        "-stiff", E, NU, 0.15,
                        "-rho", 2.4 / 9.81)
            mem.append(tag)
    return top, base, mem


def _readd_as_elastic(tag, ni, nj):
    ops.remove("element", tag)
    ops.element("elasticBeamColumn", tag, ni, nj, A, E, G, J, IY, IZ, 1)


def _run(nthreads, capfd):
    top, base, mem = _floor()
    ops.ladrunoThreads(nthreads)
    logs = {}
    try:
        hh = hashlib.md5()
        rcs = []

        def snap(extra_ele=None):
            ops.reactions()
            for k in sorted(top.values()):
                hh.update(("%d|%s|%s" % (k, repr(ops.nodeDisp(k)),
                                         repr(ops.nodeVel(k)))).encode())
            for k in sorted(base.values()):
                hh.update(("%d|%s" % (k, repr(ops.nodeReaction(k)))).encode())
            if extra_ele is not None:
                hh.update(repr(list(ops.eleResponse(extra_ele, "force"))).encode())

        # --- A: gravity through the slabs (static)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        for m in mem:
            ops.eleLoad("-ele", m, "-type", "-surfaceLoad", 1.0)
        ops.constraints("Plain")
        ops.numberer("RCM")
        ops.system("UmfPack")
        ops.test("NormDispIncr", 1.0e-10, 30, 0)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 0.5)
        ops.analysis("Static")
        for _ in range(2):
            rcs.append(ops.analyze(1))
            snap(REPLAYED)
        ops.loadConst("-time", 0.0)
        ops.wipeAnalysis()

        # --- B: ground motion (transient, Rayleigh)
        ops.rayleigh(0.1, 0.0, 0.002, 0.0)
        ops.timeSeries("Path", 2, "-dt", 0.01,
                       "-values", *[0.0, 2.0, -3.0, 4.0, -2.0, 1.0, 0.0] * 2)
        ops.pattern("UniformExcitation", 2, 1, "-accel", 2)
        ops.constraints("Plain")
        ops.numberer("RCM")
        ops.system("UmfPack")
        ops.test("NormDispIncr", 1.0e-10, 30, 0)
        ops.algorithm("Newton")
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")
        for _ in range(6):
            rcs.append(ops.analyze(1, 0.01))
            snap(REPLAYED)
        logs["before"] = capfd.readouterr().err

        # --- C: the hinge replay -- remove a loaded beam, re-add it under the
        # same tag as another class (the freed block is not the new one), and
        # keep shaking: every step's applyLoad re-emits the slab load
        ops.wipeAnalysis()
        ni, nj = top[(1, 1)], top[(2, 1)]
        _readd_as_elastic(REPLAYED, ni, nj)
        ops.constraints("Plain")
        ops.numberer("RCM")
        ops.system("UmfPack")
        ops.test("NormDispIncr", 1.0e-10, 30, 0)
        ops.algorithm("Newton")
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")
        for _ in range(4):
            rcs.append(ops.analyze(1, 0.01))
            snap(REPLAYED)

        # --- D: static after the replay; gravity (constant) must still reach
        # the supports in full through the re-added beam
        ops.remove("loadPattern", 2)
        ops.wipeAnalysis()
        ops.rayleigh(0.0, 0.0, 0.0, 0.0)
        ops.constraints("Plain")
        ops.numberer("RCM")
        ops.system("UmfPack")
        ops.test("NormDispIncr", 1.0e-10, 30, 0)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 0.0)
        ops.analysis("Static")
        rcs.append(ops.analyze(1))
        snap(REPLAYED)
        sum_rz = sum(ops.nodeReaction(k, 3) for k in base.values())
        frame_force = list(ops.eleResponse(REPLAYED, "force"))
        logs["after"] = capfd.readouterr().err
        return hh.hexdigest(), rcs, sum_rz, frame_force, logs
    finally:
        ops.ladrunoThreads(1)


def test_membrane_threaded_equal_serial_with_frame_replay(capfd):
    counts = _threads_available()
    if len(counts) < 2:
        pytest.skip("single hardware thread")
    capfd.readouterr()
    digests = {}
    q_total = Q * (NX * LX) * (NY * LY)
    for n in counts:
        d, rcs, sum_rz, frame_force, logs = _run(n, capfd)
        assert all(rc == 0 for rc in rcs), (n, rcs)
        digests[n] = d
        # the slab load reached the supports after the replay: nothing was
        # written into the freed frame (WP-283 tag lookup)
        # (-pressure acts along the membrane normal, +z here: reactions are -q A)
        assert math.isclose(-sum_rz, q_total, rel_tol=1e-6), (n, sum_rz, q_total)
        # ...and the re-added beam carries its share (end shears, local z/y)
        assert max(abs(v) for v in frame_force) > 1.0, (n, frame_force)
        if n > 1:
            before = logs["before"]
            # every element, membranes included, threaded before the replay
            assert "element update loop THREADED" in before, before
            assert "element tangent loop threaded" in before, before
            assert "element residual loop threaded" in before, before
            assert "PARTLY threaded" not in before, before
            assert "run serially in place" not in before, before
    assert len(set(digests.values())) == 1, digests
