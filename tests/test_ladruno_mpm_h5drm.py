"""#1639: the domain reduction patterns beside an MPM model.

`pattern H5DRM` loads the nodes of finite elements. Nothing ties the particles to them, so an MPM model with the pattern ran
to the end at rest, without a word: refused now. With a tie row of `mpm seam` in mode implicit the nodes are solved with the
particles, and the motion reaches them. A `-free` row ties nothing.

The model: a box of bricks, 12 x 12 x 6 m, fixed outside. Its outer layer is loaded with the motion of a vertical shear wave
in a half-space. Particles of the same soil fill a hole of 4 x 4 x 4 m in the middle, tied to the bricks around it. The
answer is then the wave itself, at every particle: the incident one and its reflection from the surface.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
h5py = pytest.importorskip("h5py")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from ladruno_mpm_admission_harness import _l, _named, _ops, _try  # noqa: E402
from test_ladruno_mpm_arguments import _run_tcl, _tcl_exe  # noqa: E402

pytestmark = pytest.mark.zone_a

H, C, RHO, NU = 2.0, 200.0, 2000.0, 0.25
E = 2.0 * RHO * C * C * (1.0 + NU)
DT, STEPS, F0, PEAK = 0.005, 100, 5.0, 0.01
XY, Z = [-6.0 + H * k for k in range(7)], [-6.0 + H * k for k in range(4)]
DEEP = 4.0
# particles that touch nothing. The bottom of the grid, its cells in y, the box of the body
FAR = (-8.0, 4, (4.5, -0.5, 3.0, 5.5, 0.5, 4.0))         # 3 m above the edge of the bricks
NEAR = (-8.5, 6, (4.0, 4.0, 0.5, 6.0, 6.0, 1.5))         # 0.5 m above a corner: its cell ends 0.5 m deep in the loaded layer


def _wave(t, z):
    """The displacement at the height z: a Ricker pulse that goes up, and down again from the surface z = 0"""
    q = [(math.pi * F0 * (s - 0.25)) ** 2 for s in (t - z / C, t + z / C)]
    return PEAK * sum((1.0 - 2.0 * a) * math.exp(-a) for a in q)


@pytest.fixture(scope="module")
def motion(tmp_path_factory):
    """The file of the pattern: the stations are the nodes of the outer layer of bricks"""
    path = tmp_path_factory.mktemp("drm") / "box.h5drm"
    near = [(x, y, z) for x in XY for y in XY for z in Z if max(abs(x), abs(y)) > 3.9 or z < -3.9]
    t = np.arange(2 * STEPS) * DT
    u = np.zeros((3 * len(near), len(t)))
    for i, (_, _, z) in enumerate(near):
        u[3 * i] = [_wave(s, z) for s in t]
    v = np.gradient(u, DT, axis=1)
    with h5py.File(path, "w") as f:
        d, m = f.create_group("DRM_Data"), f.create_group("DRM_Metadata")
        d["xyz"] = np.array(near)
        d["internal"] = np.array([max(abs(x), abs(y)) < 5.9 and z > -5.9 for x, y, z in near])
        d["data_location"] = (3 * np.arange(len(near))).astype(np.int32)
        d["displacement"], d["velocity"], d["acceleration"] = u, v, np.gradient(v, DT, axis=1)
        m["dt"], m["tstart"], m["tend"], m["drmbox_x0"] = DT, 0.0, len(t) * DT, np.zeros(3)
        for k, q in (("xmin", XY[0]), ("xmax", XY[-1]), ("ymin", XY[0]), ("ymax", XY[-1]), ("zmin", Z[0]), ("zmax", 0.0)):
            m["drmbox_" + k] = q
    return str(path)


@pytest.fixture
def ops():
    o = _ops()
    yield o
    o.wipe()


def _ground(ops, seam=True, mode="implicit", loose=None):
    """The box with the particles in its hole. The tags of the nodes. seam "-free": the row ties nothing. loose: FAR or NEAR"""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("ElasticIsotropic", 1, E, NU, RHO)
    ops.nDMaterial("ElasticIsotropic", 2, E, NU)
    tags = {}
    for p in [(x, y, z) for x in XY for y in XY for z in Z]:
        if max(abs(p[0]), abs(p[1])) > 1.0 or p[2] < 1.0 - DEEP:
            tags[p] = len(tags) + 1
            ops.node(tags[p], *p)
            if max(abs(p[0]), abs(p[1])) > 5.9 or p[2] < -5.9:
                ops.fix(tags[p], 1, 1, 1)
    at, n = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)], 0
    for x in XY[:-1]:
        for y in XY[:-1]:
            for z in Z[:-1]:
                if max(abs(x + 1.0), abs(y + 1.0)) > 2.0 or z < -DEEP:
                    n += 1
                    ops.element("stdBrick", n, *[tags[x + H * a, y + H * b, z + H * c] for a, b, c in at], 1)
    bottom, rows, box = loose or FAR
    ops.mpm("grid", 7, "-origin", -4.0, -4.0, bottom, "-h", H, "-cells", 6, rows, 8)
    ops.mpm("mode", mode)
    ops.mpm("body", 1, "box", -2.0, -2.0, -DEEP, 2.0, 2.0, 0.0, "-ppc", 2, "-mat", 2, "-rho", RHO)
    if loose:
        ops.mpm("body", 2, "box", *box, "-ppc", 2, "-mat", 2, "-rho", RHO)
    if loose is NEAR:                                    # `mpm analyze` asks for it: these nodes lie in the cell of the body
        ops.mpm("seam", "under", "-nodes", *[n for (x, y, z), n in tags.items() if x > 3.9 and y > 3.9 and z > -0.1], "-free")
    if seam:                                             # one node per cell of the grid
        ops.mpm("seam", "s", "-nodes", *[n for (x, y, z), n in tags.items() if max(abs(x), abs(y)) < 2.1 and z > -4.1],
                *([seam] if seam == "-free" else []))
    return tags


def _drm(ops, path):
    ops.pattern("H5DRM", 9, path, 1.0, 1.0, 0.01, 1, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0)


def _analysis(ops, static=False):
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1.0e-4, 30)
    ops.algorithm("Newton")
    if static:
        ops.integrator("LoadControl", DT)
        ops.analysis("Static")
    else:
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")


def test_a_seam_carries_the_motion_to_the_particles(ops, motion):
    _ground(ops)
    _drm(ops, motion)
    _analysis(ops)
    x0 = np.array(_l(ops.mpm("particleData", "x"))).reshape(-1, 3)
    off = all_ = 0.0
    for k in range(STEPS):
        assert ops.mpm("analyze", 1, DT) == 0
        u = np.array(_l(ops.mpm("particleData", "x"))).reshape(-1, 3) - x0
        want = np.zeros_like(u)
        want[:, 0] = [_wave(DT * (k + 1), z) for z in x0[:, 2]]
        off, all_ = off + ((u - want) ** 2).sum(), all_ + (want ** 2).sum()
    print("the particles against the wave: %.4f" % (off / all_) ** 0.5)
    assert all_ > 0.1 * len(x0) * STEPS * PEAK ** 2 and (off / all_) ** 0.5 < 0.03


@pytest.mark.parametrize("loose", [FAR, NEAR], ids=["far", "near"])
def test_particles_that_touch_nothing_stay_at_rest(ops, motion, loose):
    """The pattern takes the elements of the bodies that are joined to its layer (#1647). The near body touches nothing, but
    its cell reaches into the box and holds a station, so that rule on joined bodies takes it too: only the line that
    leaves out the elements of an MPM host keeps it at rest. Without that line it went with the soil, without a message."""
    _ground(ops, loose=loose)
    _drm(ops, motion)
    _analysis(ops)
    above = np.array(_l(ops.mpm("particleData", "x"))).reshape(-1, 3)[:, 2] > 0.0
    fastest = [0.0, 0.0]
    for _ in range(STEPS):
        assert ops.mpm("analyze", 1, DT) == 0
        v = np.array(_l(ops.mpm("particleData", "v"))).reshape(-1, 3)
        fastest = [max(m, float(abs(v[where]).max())) for m, where in zip(fastest, (~above, above))]
    print("the soil %.3f m/s, the loose particles %.1e m/s" % tuple(fastest))
    assert fastest[0] > 0.1 and fastest[1] < 1e-6, fastest    # the tolerance of the solve


@pytest.mark.parametrize("mode,seam,says", [
    ("explicit", False, "loads the nodes of finite elements only, and nothing ties the particles to them"),
    ("implicit", False, "loads the nodes of finite elements only, and nothing ties the particles to them"),
    ("implicit", "-free", "loads the nodes of finite elements only, and nothing ties the particles to them"),
    ("quasiStatic", True, "is a motion in time, and a quasi-static step has no inertia")])
def test_the_pattern_is_refused_where_it_cannot_shake_the_particles(ops, motion, mode, seam, says):
    tags = _ground(ops, seam=seam, mode=mode)
    if mode == "quasiStatic":
        ops.timeSeries("Constant", 7)
        ops.mpm("timeSeries", 7)
    if not seam:
        for tag in tags.values():                        # no free FE DOF, which has a refusal of its own
            ops.remove("sp", tag, 1), ops.remove("sp", tag, 2), ops.remove("sp", tag, 3)
            ops.fix(tag, 1, 1, 1)
    _drm(ops, motion)
    _analysis(ops, static=mode == "quasiStatic")
    before = _l(ops.mpm("particleData", "x"))
    err, text = _try(lambda: ops.mpm("analyze", 1, 1.0e-3))
    said = _named(text, "`pattern H5DRM 9` " + says, "ERROR")
    assert err is not None and len(said) == 1, text
    assert ("honoured by: assembled implicit" if seam is True else "it needs a tie row of `mpm seam`") in said[0], text
    assert seam is True or "`mpm baseAcceleration <x|y|z> <tsTag>`" in said[0], text
    assert _l(ops.mpm("particleData", "x")) == before


@pytest.mark.parametrize("seam", ["", "mpm seam s -nodes 100 -free", "mpm seam s -nodes 100"])
def test_the_older_pattern_is_refused(ops, seam, tmp_path):
    """`pattern DRMLoadPattern` exists in classic Tcl only. Its files are read at the first load, which never comes."""
    exe = _tcl_exe()
    if exe is None:
        pytest.skip("no OpenSees.exe (dist/bin or LADRUNO_TCL_EXE)")
    out = _run_tcl(exe, [
        "model basic -ndm 3 -ndf 3", "nDMaterial ElasticIsotropic 2 2.0e6 0.25",
        "mpm grid 1 -origin 0.0 0.0 0.0 -h 0.25 -cells 6 6 6", "mpm mode implicit",
        "mpm body 1 box 0.5 0.5 0.5 1.0 1.0 1.0 -ppc 2 -mat 2 -rho 1700.0", "node 100 0.7 0.7 0.7", "fix 100 1 1 1",
        seam, "pattern DRMLoadPattern 9 -dt 0.01 -factor 1.0 {}",
        "constraints Transformation; numberer RCM; system UmfPack; test NormUnbalance 1.0e-6 20; algorithm Newton",
        "integrator Newmark 0.5 0.25; analysis Transient", "puts \"DONE [catch {mpm analyze 1 0.001}]\""], tmp_path)
    assert "DONE 1" in out, out
    assert "`pattern DRMLoadPattern 9` " + ("was never tested with `mpm seam`" if seam[-3:] == "100" else "loads the nodes") in out, out
