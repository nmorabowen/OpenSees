"""#1669, `mpm tie`: soil that goes through a tied side, and what the run writes and saves (T4, T5, T10, T11 and the saved
deck of T14 of the issue's test plan).

T4, the block: it slides along x through a grid of 16 cells, and again through one of 100 cells without a tie. Both grids
have the same origin and the position of a particle is never moved back, so the explicit run has the same bits. T5, its
output file. T10, a base that is held by `mpm gridvel`. T11, threads and restart. The numbers of a level site are in
test_ladruno_mpm_tie.py, the messages in test_ladruno_mpm_tie_messages.py.
"""
from __future__ import annotations

import math
import struct
import sys
from pathlib import Path

import numpy as np
import pytest

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS))
sys.path.insert(0, str(TESTS.parent / "Ladruno_scripts" / "ladruno_recorder_tests"))
import ladruno_restore_harness as H  # noqa: E402
from ladruno_mpm_admission_harness import _l, _mode, _named, _ops, _refused, _state, _try  # noqa: E402
from test_ladruno_mpm_base_acceleration import _threads  # noqa: E402

pytestmark = pytest.mark.zone_a


@pytest.fixture
def ops():
    o = _ops()
    yield o
    o.wipe()
    o.ladrunoThreads(1)


ME = "test_ladruno_mpm_tie_io"
RHO, K, G = 2000.0, 1.2380952e7, 5.714286e6              # compression waves of 100 m/s, Poisson's ratio 0.3
SOIL = {"elastic": ("ElasticIsotropic", 1, 9 * K * G / (3 * K + G), (3 * K - 2 * G) / (2 * (3 * K + G)), RHO),
        "yields": ("DruckerPrager", 1, K, G, 6.0e4, 0.0816496581, *[0.0] * 7, RHO)}
DT = {"explicit": 2.5e-3, "mfImplicit": 5.0e-3, "implicit": 5.0e-3}
MOVING = list(DT)                                        # the drivers with inertia
BASES = [("gimp", False), ("linear", False), ("gimp", True)]                      # the basis, and F-bar
BLOCK, BEFORE_THE_SIDE, COLUMN = (2.0, 3.3, 8.0, 7.3), (9.0, 3.3, 15.0, 7.3), (0.0, 3.3, 1.0, 7.3)


def _exact(v):
    """Without the last digits, which depend on the platform's sine"""
    return round(v * 2.0 ** 20) / 2.0 ** 20


def _block(ops, drv, soil="elastic", basis="gimp", fbar=False, cells=16, axes="x", box=BLOCK, v0=(20.0, 0.0), sled=None):
    """A block that flies, without gravity, and vibrates. h = 1. axes: the tied ones, or None. sled: the right end of a
    `gridvel` box that holds the grid line below the block and moves along with it."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial(*SOIL[soil])
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 1.0, "-cells", cells, 10, "-basis", basis)
    _mode(ops, drv)
    ops.mpm("body", 1, "box", *box, "-ppc", 2, "-mat", 1, "-rho", RHO)
    if fbar:
        ops.mpm("antiLocking", "fbar")
    if axes:
        ops.mpm("tie", axes)
    x = _l(ops.mpm("particleData", "x"))
    v = []
    for a, b in zip(x[::2], x[1::2]):
        v += [v0[0] + _exact(math.sin(math.pi * (a - 0.5 * (box[0] + box[2])) / 6.0)),
              v0[1] + _exact(0.5 * math.sin(math.pi * (b - 5.3) / 4.0))]
    ops.mpm("particleVelocity", *v)
    if sled is not None:
        ops.mpm("gridvel", "sled", "box", 1.9, 2.9, sled, 3.1, "v", *v0, "start", 0.0, "translate", "x")
    if drv != "explicit":
        ops.mpm("cut", 2.0, 0)                           # a step that fails is an error, not a shorter step
    _solver(ops, drv)


def _solid(ops, drv, cells, axes, v0, box=(-1.0, 1.0, 2.0, 0.5, 2.5, 5.0)):
    """The same in 3D: a yielding block with F-bar on a grid that starts at (-2, 0, 1). It is 1.5 m wide: from 2 m on, a
    block and its copies share nodes when the period is 4 m."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial(*SOIL["yields"])
    ops.mpm("grid", 1, "-origin", -2.0, 0.0, 1.0, "-h", 1.0, "-cells", *cells)
    _mode(ops, drv)
    ops.mpm("body", 1, "box", *box, "-ppc", 2, "-mat", 1, "-rho", RHO)
    ops.mpm("antiLocking", "fbar")
    if axes:
        ops.mpm("tie", axes)
    x = _l(ops.mpm("particleData", "x"))
    v = []
    for a, b, c in zip(x[::3], x[1::3], x[2::3]):
        v += [v0[0] + _exact(0.7 * math.sin(a + c)), v0[1] + _exact(0.7 * math.cos(b - c)), v0[2] + _exact(2.0 * math.sin(c))]
    ops.mpm("particleVelocity", *v)
    if drv != "explicit":
        ops.mpm("cut", 2.0, 0)
    _solver(ops, drv)


def _solver(ops, drv, gamma=0.5, beta=0.25, tol=1.0e-10, unbalance=1.0e-6):
    if drv == "mfImplicit":
        ops.mpm("solver", "matrixFree", "-newmark", gamma, beta, "-tol", tol, "-maxIter", 100)
    elif drv == "mfQuasiStatic":
        ops.mpm("solver", "matrixFree", "-tol", tol, "-maxIter", 100)
    elif drv != "explicit":
        ops.wipeAnalysis()
        ops.constraints("Transformation")
        ops.numberer("RCM")
        ops.system("UmfPack")
        ops.test("NormUnbalance", unbalance, 60)
        ops.algorithm("Newton")
        if drv == "quasiStatic":
            ops.integrator("LoadControl", STEP)
            ops.analysis("Static")
        else:
            ops.integrator("Newmark", gamma, beta)
            ops.analysis("Transient")


def _tied(ops):
    return _l(ops.mpm("info", "tie"))


def _x(ops):
    return np.array(_l(ops.mpm("particleData", "x"))).reshape(-1, 2)


def _far(a, b, start):
    """The largest difference of two runs: stress and velocity over their largest value, position over h"""
    assert a["time"] == b["time"]
    d = {f: float(np.abs(np.subtract(a[f], b[f])).max() / np.abs(b[f]).max()) for f in ("v", "sig")}
    d["x - x(0)"] = float(np.abs(np.subtract(a["x"], start[0]) - np.subtract(b["x"], start[1])).max())
    return d


# --------------------------------------------------------------------------- #
#  T4: the block goes through the side                                        #
# --------------------------------------------------------------------------- #

def _fly(ops, drv, parts, n, **deck):
    """(the states at the start and after each part of n steps, whether every step was taken whole)"""
    _block(ops, drv, **deck)
    out = [_state(ops)]
    for _ in range(parts):
        ops.mpm("analyze", n, DT[drv])
        out.append(_state(ops))
    return out, _l(ops.mpm("info", "retries"))[0] == 0.0


@pytest.mark.parametrize("basis,fbar", BASES, ids=["gimp", "linear", "gimp-fbar"])
@pytest.mark.parametrize("soil", list(SOIL))
@pytest.mark.parametrize("drv,parts,n", [("explicit", 8, 200), ("mfImplicit", 8, 100), ("implicit", 6, 50)], ids=MOVING)
def test_t4_a_tied_side_is_no_side(ops, drv, parts, n, soil, basis, fbar):
    """Five periods of 16 m, and almost two with the assembled solver, which is slower. The same bits in the explicit run;
    1e-6 in the implicit ones, where the unknowns stand in another order."""
    deck = dict(soil=soil, basis=basis, fbar=fbar)
    tied, whole = _fly(ops, drv, parts, n, **deck)
    plastic = _l(ops.mpm("particleResponse", "state"))[3::5] if soil == "yields" else [1.0]
    wide, wide_whole = _fly(ops, drv, parts, n, cells=100, axes=None, **deck)
    assert whole and wide_whole and max(plastic) > 1.0e-3
    period, reach = 16.0, wide[-1]["x"][::2]
    assert min(reach) > (5 if drv != "implicit" else 1.9) * period, "the block did not go around"
    if drv == "explicit":
        assert tied == wide
        return
    worst = {}
    for a, b in zip(tied[1:], wide[1:]):
        for f, d in _far(a, b, (tied[0]["x"], wide[0]["x"])).items():
            worst[f] = max(worst.get(f, 0.0), d)
    print(drv, soil, basis, fbar, worst)
    assert max(worst.values()) <= 1.0e-6, worst


@pytest.mark.parametrize("basis,fbar", BASES, ids=["gimp", "linear", "gimp-fbar"])
@pytest.mark.parametrize("drv,n", [("explicit", 640), ("mfImplicit", 320), ("implicit", 160)], ids=MOVING)
def test_t4_a_block_that_lies_across_the_side(ops, drv, n, basis, fbar):
    """Its two halves are seeded at the two sides of the grid, 0 to 3 m and 13 to 16 m, and are one block of 6 m. The same
    block in one piece flies over a grid without a tie. This is the block that sees a wrong period: its halves would part."""
    r = []
    for cells, axes, x0 in ((16, "x", 0.0), (64, None, -16.0)):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.nDMaterial(*SOIL["elastic"])
        ops.mpm("grid", 1, "-origin", x0, 0.0, "-h", 1.0, "-cells", cells, 10, "-basis", basis)
        _mode(ops, drv)
        at = [(0.25 + 0.5 * i, 3.25 + 0.5 * k) for i in range(-6, 6) for k in range(8)]
        for tag, (a, b) in enumerate(at, 1):
            ops.mpm("particle", tag, 1, 1, RHO, 0.25, "-x", a + 16.0 if axes and a < 0.0 else a, b, "-lp", 0.25, 0.25)
        if fbar:
            ops.mpm("antiLocking", "fbar")
        if axes:
            ops.mpm("tie", axes)
        ops.mpm("particleVelocity", *[q for a, b in at for q in (20.0 + _exact(math.sin(math.pi * a / 6.0)),
                                                                 _exact(0.5 * math.sin(math.pi * (b - 5.3) / 4.0)))])
        if drv != "explicit":
            ops.mpm("cut", 2.0, 0)
        _solver(ops, drv)
        start = _l(ops.mpm("particleData", "x"))
        ops.mpm("analyze", n, DT[drv])
        r.append((start, _state(ops)))
    (a0, tied), (b0, whole) = r
    assert min(whole["x"][::2]) > 12.0 and np.abs(whole["sig"]).max() > 1.0e4, "the block did not go around, or is at rest"
    worst = _far(tied, whole, (a0, b0))
    print(drv, basis, fbar, worst)
    assert max(worst.values()) <= 1.0e-6, worst


@pytest.mark.parametrize("drv,n", [("explicit", 200), ("mfImplicit", 100), ("implicit", 100)], ids=MOVING)
def test_t4_three_dimensions(ops, drv, n):
    """Two and a half periods along x and one along y: the shortest period with more than one node, 4 cells, on both"""
    r = []
    for cells, axes in (((4, 4, 6), "xy"), ((24, 14, 6), None)):
        _solid(ops, drv, cells, axes, (20.0, 10.0, 0.0))
        start = _l(ops.mpm("particleData", "x"))
        ops.mpm("analyze", n, DT[drv])
        r.append((start, _state(ops)))
    (x0, tied), (y0, wide) = r
    assert min(wide["x"][::3]) > 8.0 and min(wide["x"][1::3]) > 4.0
    assert max(_l(ops.mpm("particleResponse", "state"))[3::5]) > 1.0e-3, "the soil does not yield"
    x = np.array(wide["x"]).reshape(-1, 3)
    assert max(np.ptp(x, axis=0)[:2]) + 0.5 < 2.0, "the block has become so wide that it meets its copies"
    worst = _far(tied, wide, (x0, y0))
    print(drv, worst)
    assert tied == wide if drv == "explicit" else max(worst.values()) <= 1.0e-6, worst


# --------------------------------------------------------------------------- #
#  T5: the output file                                                        #
# --------------------------------------------------------------------------- #

def _file(path, stage=0):
    """One stage of a file that follows the contract: its tied axes or None, the names of its fields, and per output the
    positions, the crossings and the true positions"""
    h5py = pytest.importorskip("h5py")
    import ladruno_format as lf
    import mpm_contracts as mc
    assert lf.validate(str(path)) == [] and mc.validate_particle_results(str(path)) == []
    with h5py.File(path, "r") as f:
        grid = f["MODEL_STAGE[%d]/MODEL/PARTICLES/GRID" % stage].attrs
        on = f["MODEL_STAGE[%d]/RESULTS/ON_PARTICLES" % stage]
        nd = len(grid["NUM_CELLS"])
        period, ends = grid["NUM_CELLS"] * grid["CELL_SIZE"], on["OFFSETS"][...]
        x = on["POSITION/DATA"][...].reshape(len(ends) - 1, -1, nd)
        r = {"tied": None, "fields": {k for k in on if hasattr(on[k], "keys")}, "x": x,
             "inside": bool(np.all((x >= grid["ORIGIN"]) & (x <= grid["ORIGIN"] + period)))}
        if "TIED_AXES" in grid:
            assert grid["TIED_AXES"].dtype == np.dtype("<i4")
            r["tied"] = grid["TIED_AXES"].tolist()
            k = on["SIDE_CROSSINGS"]
            assert k["DATA"].dtype == np.dtype("<f8") and ("DIMENSION" not in k.attrs or lf._attr(k, "DIMENSION") == "")
            assert lf._attr(k, "COMPONENTS") == "nx,ny,nz"[:3 * nd - 1]
            r["n"] = k["DATA"][...].reshape(x.shape)
            r["true"] = x + r["n"] * period
        return r


@pytest.mark.parametrize("drv", MOVING)
def test_t5_the_file_has_the_position_in_the_box_and_the_crossings(ops, drv, tmp_path):
    """Every step is written. POSITION jumps back by the period when a particle crosses, POSITION + SIDE_CROSSINGS * L does
    not, and it is what `mpm particleData x` gives."""
    path, want = tmp_path / "block.ladruno", []
    _block(ops, drv, "yields", box=BEFORE_THE_SIDE)
    ops.mpm("output", str(path), "-every", 1)
    want.append(_x(ops))
    for _ in range(int(round(1.0 / DT[drv]))):
        ops.mpm("analyze", 1, DT[drv])
        want.append(_x(ops))
    ops.mpm("output", "-close")
    r, want = _file(path), np.array(want)
    assert len(r["x"]) == len(want) and r["tied"] == [1, 0] and r["inside"]
    assert set(np.unique(r["n"][..., 0])) == {0.0, 1.0, 2.0} and not r["n"][..., 1].any()
    assert np.abs(r["true"] - want).max() <= 1.0e-12 * want.max()
    assert np.abs(np.diff(r["true"], axis=0)).max() < 1.0 < 14.0 < np.abs(np.diff(r["x"], axis=0)).max()
    first = r["n"] == 0.0
    assert first.any() and np.array_equal(r["x"][first], want[first]), "a position that needs no change was changed"


def test_t5_the_other_way_around_both_axes(ops, tmp_path):
    """To the left and down: the crossings are negative, and each axis has its own."""
    path = tmp_path / "back.ladruno"
    _block(ops, "explicit", axes="xy", v0=(-20.0, -15.0))
    ops.mpm("output", str(path), "-every", 20)
    ops.mpm("analyze", 400, DT["explicit"])
    ops.mpm("output", "-close")
    r, x = _file(path), _x(ops)
    assert r["tied"] == [1, 1] and r["inside"] and [r["n"][-1, :, d].min() for d in (0, 1)] == [-2.0, -2.0]
    assert x.max() < 0.0 and np.abs(r["true"][-1] - x).max() <= 1.0e-12 * np.abs(x).max()


def test_t5_three_dimensions(ops, tmp_path):
    """x and z tied: three columns, and no crossing on the axis that is not tied"""
    path = tmp_path / "solid.ladruno"
    _solid(ops, "explicit", (4, 5, 6), "xz", (20.0, 1.0, -30.0))
    assert _tied(ops) == [1.0, 0.0, 1.0]
    ops.mpm("output", str(path), "-every", 10)
    ops.mpm("analyze", 120, DT["explicit"])
    ops.mpm("output", "-close")
    r, x = _file(path), np.array(_l(ops.mpm("particleData", "x"))).reshape(-1, 3)
    assert r["tied"] == [1, 0, 1] and r["inside"] and not r["n"][..., 1].any()
    assert r["n"][..., 0].max() >= 1.0 and r["n"][..., 2].min() <= -1.0
    assert np.abs(r["true"][-1] - x).max() <= 1.0e-12 * np.abs(x).max()


@pytest.mark.parametrize("fields", [("VELOCITY",), ("POSITION", "STRESS")], ids="-".join)
def test_t5_the_field_comes_with_any_list_of_fields(ops, fields, tmp_path):
    """Without it a reader could not tell that the positions were brought into the box."""
    path = tmp_path / "list.ladruno"
    _block(ops, "explicit", box=BEFORE_THE_SIDE)
    ops.mpm("output", str(path), "-every", 50, "-fields", *fields)
    ops.mpm("analyze", 100, DT["explicit"])
    ops.mpm("output", "-close")
    r = _file(path)
    assert r["fields"] == {"POSITION", *fields, "SIDE_CROSSINGS"} and r["n"].max() == 1.0
    assert np.array_equal(r["n"][-1, :, 0], np.floor(_x(ops)[:, 0] / 16.0))


@pytest.mark.parametrize("axes", ["x", None])
def test_t5_the_field_is_not_for_a_list(ops, axes, tmp_path):
    _block(ops, "explicit", axes=axes)
    path = tmp_path / "no.ladruno"
    text = _refused(ops, lambda: ops.mpm("output", str(path), "-fields", "POSITION", "SIDE_CROSSINGS"), "SIDE_CROSSINGS")
    assert "output -- SIDE_CROSSINGS is written by itself when sides are tied" in text and not path.exists()


def test_t5_a_stage_has_the_field_when_its_model_has_a_tie(ops, tmp_path):
    """Three stages of one file: without a tie, with one, and without it again. `mpm reset` starts each."""
    path = tmp_path / "stages.ladruno"
    _block(ops, "explicit", axes=None)
    ops.mpm("output", str(path), "-every", 5)
    for k, axes in enumerate((None, "x", "off")):
        if k:
            ops.mpm("reset")
            ops.setTime(0.0)
            ops.mpm("tie", axes)
        ops.mpm("analyze", 10, DT["explicit"])
    ops.mpm("output", "-close")
    plain = {"POSITION", "VELOCITY", "STRESS", "VOLUME"}
    got = [_file(path, k) for k in range(3)]
    assert [(r["tied"], r["fields"]) for r in got] == [(None, plain), ([1, 0], plain | {"SIDE_CROSSINGS"}), (None, plain)]
    assert np.array_equal(got[0]["x"], got[1]["x"]) and np.array_equal(got[0]["x"], got[2]["x"])


# --------------------------------------------------------------------------- #
#  T10: a base held by `mpm gridvel`                                          #
# --------------------------------------------------------------------------- #

HIGH, STEP, RAMP = 4, 1.0e3, 6                           # the ground; a step is long against the time of its waves
HELD = ["implicit", "quasiStatic", "mfImplicit", "mfQuasiStatic"]


def _site(ops, drv, cells, basis="gimp", fbar=False, box=None, per_step=0.0, gravity=9.81):
    """A level site of HIGH cells on a base at the grid line y = 0, half a cell below it. box: the ends of the `gridvel`
    box that holds the base, None for `mpm fix`. per_step: how far the base moves along x in a step of STEP."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, 2.0e7, 0.3, RHO)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 1.0, "-cells", cells, HIGH + 2, "-basis", basis)
    _mode(ops, drv)
    ops.mpm("body", 1, "box", 0.0, 0.5, float(cells), HIGH + 0.5, "-ppc", 2, "-mat", 1, "-rho", RHO)
    if fbar:
        ops.mpm("antiLocking", "fbar")
    ops.mpm("tie", "x")
    if box is None:
        ops.mpm("fix", "ymin", "xy")
    else:
        ops.mpm("gridvel", "base", "box", box[0], -0.01, box[1], 0.01, "v", per_step / STEP, 0.0,
                *(("start", 0.0, "translate", "x") if per_step else ()))
    ops.mpm("gravity", 0.0, -gravity)
    if drv != "explicit":
        ops.timeSeries("Path", 7, "-time", 0.0, RAMP * STEP, 1.0e9, "-values", 0.0, 1.0, 1.0)
        ops.mpm("timeSeries", 7)
        ops.mpm("cut", 2.0, 0)
        if drv in ("implicit", "mfImplicit"):
            ops.mpm("flip", 0.0)
        _solver(ops, drv, 1.0, 0.5625, 1.0e-11, 1.0e-5)


def _hat(r, basis):
    """The weight of a node at the distance r of a particle of half length 1/4; h = 1"""
    r, lp = abs(r), 0.25
    if basis == "linear":
        return max(0.0, 1.0 - r)
    if r < lp:
        return 1.0 - (r * r + lp * lp) / (2.0 * lp)
    return 1.0 - r if r < 1.0 - lp else max(0.0, 1.0 + lp - r) ** 2 / (4.0 * lp)


def _at_rest(x, cells, basis, box):
    """What `condForce` has to give, over the weight of the site: 1, less the part that the held nodes carry themselves.
    The command does not count that part (it is in the guide)."""
    held = {i % cells for i in range(math.ceil(box[0] - 1.0e-9), math.floor(box[1] + 1.0e-9) + 1)}
    own = 0.0
    for a, b in x:
        near = range(math.floor(a) - 2, math.floor(a) + 4)
        own += sum(_hat(a - i, basis) for i in near if i % cells in held) * _hat(b, basis)
    return 1.0 - own / len(x)


def _pressed(ops, drv, cells, basis, fbar, box, per_step, steps):
    """The weight on the base, over what it has to be, in each step after the ramp; the force along x; the end"""
    _site(ops, drv, cells, basis, fbar, box, per_step)
    weight, out, along = RHO * 9.81 * HIGH * cells, [], []
    for k in range(steps):
        x, s = _x(ops), k * per_step
        ops.mpm("analyze", 1, STEP)
        f = _l(ops.mpm("condForce", "base"))
        if k >= RAMP:
            out.append(f[1] / weight - _at_rest(x, cells, basis, (box[0] + s, box[1] + s)))
            along.append(f[0] / weight)
    return max(map(abs, out)), max(map(abs, along)), _state(ops)


@pytest.mark.parametrize("cells", [1, 4])
@pytest.mark.parametrize("drv", HELD)
def test_t10_the_base_carries_the_weight_once(ops, drv, cells):
    """A box over the whole width touches x = 0 and x = L, which are one node; a box at one of them holds that node. With
    nothing else that holds the site, the force along x is zero."""
    for basis, fbar in BASES:
        r = {name: _pressed(ops, drv, cells, basis, fbar, box, 0.0, 12) for name, box in
             (("whole", (-0.01, cells + 0.01)), ("x = L", (cells - 0.01, cells + 0.01)), ("x = 0", (-0.01, 0.01)))}
        print(drv, cells, basis, fbar, {k: "%.1e %.1e" % v[:2] for k, v in r.items()})
        assert max(max(v[:2]) for v in r.values()) <= 1.0e-8, (basis, fbar)
        assert r["x = L"] == r["x = 0"] and (r["whole"][2] == r["x = 0"][2]) == (cells == 1)


@pytest.mark.parametrize("cells", [1, 4])
@pytest.mark.parametrize("drv", HELD)
def test_t10_a_base_that_moves_through_the_side(ops, drv, cells):
    """0.3 m in a step, the soil with it. One box is as wide as the site, one holds two or three of its four nodes. The
    box goes on beyond the grid, and its nodes are those that stand for it there."""
    for basis, fbar in BASES:
        for width in (cells + 0.02, 2.5)[:1 if cells == 1 else 2]:
            off, along, end = _pressed(ops, drv, cells, basis, fbar, (-0.01, width - 0.01), 0.3, 24)
            print(drv, cells, basis, fbar, width, "%.1e %.1e" % (off, along))
            assert min(end["x"][::2]) > cells + 1.0, "the soil did not go along"
            assert off <= 1.0e-8 and along <= 1.0e-6, (basis, fbar, width)


@pytest.mark.parametrize("cells", [1, 4])
def test_t10_the_explicit_base(ops, cells):
    """`condForce` is of the implicit step, so here the runs are compared: the whole width is `mpm fix ymin xy`, and the
    nodes at x = 0 and x = L are one. The soil falls on the base and comes back."""
    for basis, fbar in BASES:
        r = {}
        for name, box in (("fix", None), ("whole", (-0.01, cells + 0.01)), ("wider", (-7.0, 11.0)),
                          ("x = L", (cells - 0.01, cells + 0.01)), ("x = 0", (-0.01, 0.01))):
            _site(ops, "explicit", cells, basis, fbar, box)
            ops.mpm("analyze", 140, 2.0e-3)
            r[name] = _state(ops)
        assert r["fix"] == r["whole"] == r["wider"] and r["x = L"] == r["x = 0"]
        assert (r["whole"] == r["x = 0"]) == (cells == 1) and max(map(abs, r["fix"]["sig"])) > 5.0e4


@pytest.mark.parametrize("sled", [5.1, 8.1])
@pytest.mark.parametrize("drv,n", [("explicit", 1000), ("mfImplicit", 300), ("implicit", 200)], ids=MOVING)
def test_t10_a_sled_under_the_block(ops, drv, n, sled):
    """T4 with a `gridvel` box that moves through the side under half of the block, or under all of it"""
    r = []
    for cells, axes in ((16, "x"), (100, None)):
        _block(ops, drv, fbar=True, cells=cells, axes=axes, sled=sled)
        start, force = _l(ops.mpm("particleData", "x")), []
        for _ in range(10):
            ops.mpm("analyze", n // 10, DT[drv])
            if drv != "explicit":
                force.append(_l(ops.mpm("condForce", "sled")))
        r.append((start, _state(ops), np.array(force)))
    (x0, tied, f), (y0, wide, g) = r
    assert min(wide["x"][::2]) > 16.0, "the block did not go through the side"
    if drv == "explicit":
        assert tied == wide
        return
    worst = {**_far(tied, wide, (x0, y0)), "force": float(np.abs(f - g).max() / np.abs(g).max())}
    print(drv, sled, worst)
    assert np.abs(g).max() > 1.0e3 and max(worst.values()) <= 1.0e-6, worst


# --------------------------------------------------------------------------- #
#  T11: threads                                                               #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("drv,n", [("explicit", 400), ("mfImplicit", 200), ("implicit", 120)], ids=MOVING)
def test_t11_threads_give_the_same_bits(ops, drv, n):
    """The block, and a column on a grid of one cell, where the two corners of a cell are one node. Both yield and have
    F-bar, and both go through the side."""
    counts = _threads(ops)
    for deck in (dict(), dict(cells=1, box=COLUMN), dict(cells=1, box=COLUMN, axes="xy")):
        r = []
        for t in counts:
            ops.ladrunoThreads(t)
            _block(ops, drv, "yields", fbar=True, **deck)
            ops.mpm("analyze", n, DT[drv])
            r.append(_state(ops))
        assert all(q == r[0] for q in r), (deck, counts)
        assert max(r[0]["x"][::2]) > 2.0 * deck.get("cells", 8)


@pytest.mark.parametrize("drv,n", [("explicit", 200), ("mfImplicit", 100), ("implicit", 100)], ids=MOVING)
def test_t11_threads_on_a_column_in_three_dimensions(ops, drv, n):
    """1 x 1 cells: four corners of a cell are one node."""
    r = []
    for t in _threads(ops):
        ops.ladrunoThreads(t)
        _solid(ops, drv, (1, 1, 6), "xy", (20.0, 10.0, 0.0), box=(-2.0, 0.0, 2.0, -1.0, 1.0, 5.0))
        ops.mpm("analyze", n, DT[drv])
        r.append(_state(ops))
    assert all(q == r[0] for q in r) and min(r[0]["x"][::3]) > 6.0


# --------------------------------------------------------------------------- #
#  T11: the restart                                                           #
# --------------------------------------------------------------------------- #

HALF = {drv: int(round(0.2 / DT[drv])) for drv in DT}    # 4 m: the block is half through the side
SHAPES = {"block": dict(box=BEFORE_THE_SIDE), "column": dict(cells=1, box=COLUMN)}


def _yields(ops, drv, shape="block", axes="x", **other):
    """The fixed FE node makes the Domain stamp a change, or a restore in place would build it anew."""
    _block(ops, drv, "yields", fbar=True, axes=axes, **{**SHAPES[shape], **other})
    ops.node(100, 1.6, 0.6)
    ops.fix(100, 1, 1)


def _steps(ops, drv, n):
    _solver(ops, drv)
    ops.mpm("analyze", n, DT[drv])


def deck_save(ops, tmp, drv, shape):
    """The whole run, saved in the middle; then the same host goes back and runs the second half again"""
    _yields(ops, drv, shape)
    _steps(ops, drv, HALF[drv])
    ops.database("File", str(tmp / "db"))
    ops.save(1)
    out = {"half": _state(ops)}
    _steps(ops, drv, HALF[drv])
    out["end"] = _state(ops)
    ops.restore(1)
    out["back"], out["tie"] = _state(ops), _tied(ops)
    _steps(ops, drv, HALF[drv])
    out["end again"] = _state(ops)
    return out


def deck_go_on(ops, tmp, drv):
    """A new process: the database and nothing else. A second save, by the restored host, gives the same run."""
    out = {}
    for tag in (1, 2):
        H.fresh(ops, tmp / "db")
        ops.restore(tag)
        out["half %d" % tag], out["tie %d" % tag] = _state(ops), _tied(ops)
        out["off"] = H.ok(ops.mpm, "tie", "off")
        if tag == 1:
            ops.save(2)
        ops.mpm("output", str(tmp / ("after%d.ladruno" % tag)), "-every", 1)
        _steps(ops, drv, HALF[drv])
        ops.mpm("output", "-close")
        out["end %d" % tag] = _state(ops)
    return out


@pytest.mark.parametrize("shape", list(SHAPES))
@pytest.mark.parametrize("drv", MOVING)
def test_t11_a_saved_run_goes_on_in_a_new_process(drv, shape, tmp_path):
    """Saved with particles on both sides of x = L; a column of one cell has gone around four times by then."""
    a = H.child(ME, "save", tmp_path, drv=drv, shape=shape)[0]
    b = H.child(ME, "go_on", tmp_path, drv=drv)[0]
    x = a["half"]["x"][::2]
    assert (min(x) < 16.0 < max(x)) if shape == "block" else min(x) > 3.0
    assert a["back"] == b["half 1"] == b["half 2"] == a["half"] != a["end"]
    assert a["end again"] == b["end 1"] == b["end 2"] == a["end"]
    assert a["tie"] == b["tie 1"] == b["tie 2"] == [1.0, 0.0]
    assert b["off"] is False, "the tie of a model that has made steps cannot change"
    for tag in (1, 2):
        r = _file(tmp_path / ("after%d.ladruno" % tag))
        assert r["tied"] == [1, 0] and r["inside"]
        assert np.abs(r["true"][-1].ravel() - a["end"]["x"]).max() <= 1.0e-12 * max(a["end"]["x"])


def _kept(ops):
    """Did the last `restore` keep the host (and its particle elements), or did the Domain build it anew?"""
    return _l(ops.mpm("debug", "restoreProbe"))[1] > 0


@pytest.mark.parametrize("live", [None, "y", "xy"])
@pytest.mark.parametrize("drv", ["explicit", "mfImplicit"])
def test_t11_a_live_host_takes_the_saved_tie(ops, drv, live, tmp_path):
    """Whatever the host had: the tie is in the pack. Saved before the first step, because the tie cannot change later, and
    after `mpm reset` the Domain builds the host anew. The assembled solver cannot save that early."""
    _yields(ops, drv)
    ops.database("File", str(tmp_path / "db"))
    ops.save(1)
    saved = _state(ops)
    _steps(ops, drv, HALF[drv])
    end = _state(ops)
    _yields(ops, drv)
    ops.database("File", str(tmp_path / "db2"))
    ops.save(1)
    ops.mpm("tie", "off")
    if live:
        ops.mpm("tie", live)
    _steps(ops, drv, 3)
    assert _tied(ops) == [float(live == "xy"), float(live is not None)]
    err, text = _try(lambda: ops.restore(1))
    assert err is None and _kept(ops) and not _named(text, "mpm tie", "WARNING"), text
    assert _tied(ops) == [1.0, 0.0] and _state(ops) == saved
    _steps(ops, drv, HALF[drv])
    assert _state(ops) == end and max(end["x"][::2]) > 16.0


@pytest.mark.parametrize("live", [None, "y", "xy"])
@pytest.mark.parametrize("drv", MOVING)
def test_t11_a_host_that_is_built_anew_takes_the_saved_tie(ops, drv, live, tmp_path):
    """The same, with a save in the middle of the run and `mpm reset` between."""
    _yields(ops, drv)
    _steps(ops, drv, HALF[drv])
    ops.database("File", str(tmp_path / "db"))
    ops.save(1)
    saved = _state(ops)
    _steps(ops, drv, HALF[drv])
    end = _state(ops)
    ops.mpm("reset")
    ops.setTime(0.0)
    ops.mpm("tie", "off")
    if live:
        ops.mpm("tie", live)
    _steps(ops, drv, 3)
    ops.restore(1)
    assert _tied(ops) == [1.0, 0.0] and _state(ops) == saved
    _steps(ops, drv, HALF[drv])
    assert _state(ops) == end


@pytest.mark.parametrize("ask", [None, 12])
@pytest.mark.parametrize("drv", ["explicit", "mfImplicit"])
def test_t11_a_tie_that_gets_lost_is_told(ops, drv, ask, tmp_path):
    """The saved model has no tie, or its pack is older than the command. With free sides the run would look right. Only a
    host that is kept can tell: the save is before the first step."""
    _yields(ops, drv, axes=None, v0=(2.0, 0.0))
    saved = _state(ops)
    _steps(ops, drv, 5)
    end = _state(ops)
    for steps in (0, 3):
        _yields(ops, drv, axes=None, v0=(2.0, 0.0))
        if ask:
            ops.mpm("debug", "packVersion", ask)
        ops.database("File", str(tmp_path / ("db%d" % steps)))
        ops.save(1)
        ops.mpm("tie", "x")
        if steps:
            _steps(ops, drv, steps)
        assert _tied(ops) == [1.0, 0.0]
        err, text = _try(lambda: ops.restore(1))
        assert err is None and _kept(ops), text
        said = _named(text, "mpm restart pack -- the saved model has no mpm tie: the tie on x is removed; give it again after"
                            " mpm reset", "WARNING")
        assert len(said) == 1, text
        assert _tied(ops) == [0.0, 0.0] and _state(ops) == saved
        _steps(ops, drv, 5)
        assert _state(ops) == end


@pytest.mark.parametrize("drv", MOVING)
def test_t11_an_older_layout_cannot_hold_the_tie(ops, drv, tmp_path):
    """`mpm debug packVersion`: refused with a tie, and not written when the tie came after it."""
    _yields(ops, drv)
    _steps(ops, drv, 1)
    text = _refused(ops, lambda: ops.mpm("debug", "packVersion", 12), "version 13")
    assert "needs version 13 (the tied sides)" in text, text
    _yields(ops, drv, axes=None)
    ops.mpm("debug", "packVersion", 12)                  # no tie yet
    ops.mpm("tie", "x")
    _steps(ops, drv, HALF[drv])
    ops.database("File", str(tmp_path / "db"))
    err, text = _try(lambda: ops.save(1))
    said = _named(text, "needs version 13 \\(the tied sides\\)", "WARNING")
    assert err is None and len(said) == 1 and "writing version 13" in said[0], text
    saved = _state(ops)
    H.fresh(ops, tmp_path / "db")
    ops.restore(1)
    assert _tied(ops) == [1.0, 0.0] and _state(ops) == saved


def _pack(folder, tag):
    """(the file of save `tag` that holds the host, its numbers): the longest vector of the database"""
    path = max((p for p in folder.iterdir() if p.name.startswith("db.VECs.") and p.name.endswith(".%d" % tag)),
               key=lambda p: p.stat().st_size)
    return path, np.frombuffer(path.read_bytes(), "<f8", offset=8)


def deck_damaged(ops, tmp, cells, axes, mask):
    """A sound save 1 and a save 2 with another mask, the last number of the host's pack"""
    deck = dict(axes=axes) if axes else dict(axes=None, cells=cells, box=(0.0, 3.3, 3.0, 7.3), v0=(0.0, 0.0))
    _yields(ops, "explicit", **deck)
    _steps(ops, "explicit", 10)
    ops.database("File", str(tmp / "db"))
    ops.save(1)
    out = {"saved": _state(ops)}
    _steps(ops, "explicit", 10)
    out["want"] = _state(ops)
    ops.restore(1)
    ops.save(2)
    path, v = _pack(tmp, 2)
    out["was"] = float(v[-1])
    path.write_bytes(path.read_bytes()[:-8] + struct.pack("<d", mask))
    H.fresh(ops, tmp / "db")
    H.mark("damaged")
    out["restore 2"] = H.ok(ops.restore, 2)
    H.mark("sound")
    out["restore 1"] = H.ok(ops.restore, 1)
    out["state"] = _state(ops)
    _steps(ops, "explicit", 10)
    out["end"] = _state(ops)
    return out


@pytest.mark.parametrize("cells,axes,mask", [(16, "x", 4.0), (16, "x", 0.5), (3, None, 1.0)],
                         ids=["an-axis-too-many", "half-an-axis", "three-cells"])
def test_t11_a_mask_that_no_command_gives_is_refused(cells, axes, mask, tmp_path):
    got, text = H.child(ME, "damaged", tmp_path, cells=cells, axes=axes, mask=mask)
    assert got["was"] == float(axes is not None), "the mask is not the last number of the pack"
    said = H.between(text, "damaged")
    assert "tied axes" in said and "refused as corrupt" in said, said[-3000:]
    assert got["restore 2"] is False and got["restore 1"] is True
    assert got["state"] == got["saved"] and got["end"] == got["want"]


# --------------------------------------------------------------------------- #
#  T14: a model without the command                                           #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("drv", MOVING)
def test_t14_the_pack_of_a_model_without_a_tie_only_gains_a_zero(ops, drv, tmp_path):
    """Versions 12 and 13 of one state: the same numbers but the version, and a 0 at the end. The older one goes on."""
    _yields(ops, drv, axes=None, v0=(2.0, 0.0))
    _steps(ops, drv, 5)
    ops.database("File", str(tmp_path / "db"))
    saved = _state(ops)
    for tag, version in ((1, 12), (2, 13)):
        ops.mpm("debug", "packVersion", version)
        ops.save(tag)
    old, new = (_pack(tmp_path, tag)[1] for tag in (1, 2))
    assert (old[0], new[0], new[-1]) == (12.0, 13.0, 0.0) and old[1:].tobytes() == new[1:-1].tobytes()
    _steps(ops, drv, 5)
    end = _state(ops)
    for tag in (1, 2):
        H.fresh(ops, tmp_path / "db")
        ops.restore(tag)
        assert _tied(ops) == [0.0, 0.0] and _state(ops) == saved
        _steps(ops, drv, 5)
        assert _state(ops) == end


PLAIN = {
    "explicit": [7.738954033448999, 5.247442212424333, 20.023701170254288, -0.06860650294992049,
                 -12600.033611951725, -25719.730145563295, -10119.385976515978],
    "mfImplicit": [12.740962307335376, 5.247514495611073, 20.026300138289887, -0.008540631567835837,
                   3001.217298313538, 10149.682101544558, -388.17253447864124],
    "implicit": [12.740962307369776, 5.247514495656204, 20.02630014051716, -0.008540629731272623,
                 3001.2171827355155, 10149.681968673409, -388.17262277677185]}


@pytest.mark.parametrize("drv", MOVING)
def test_t14_a_model_without_a_tie_is_what_it_was(ops, drv):
    """x, v and the stress of one particle after 100 steps of a yielding block with F-bar on a sled, in the build before
    the command. Equal in every bit on the machine where it was recorded; another compiler may change the last digits."""
    _block(ops, drv, "yields", fbar=True, cells=100, axes=None, sled=5.1)
    ops.mpm("analyze", 100, DT[drv])
    s, p = _state(ops), 37
    got = s["x"][2 * p:2 * p + 2] + s["v"][2 * p:2 * p + 2] + s["sig"][3 * p:3 * p + 3]
    print(drv, "every bit" if got == PLAIN[drv] else "not every bit", got)
    assert H.off(got[:4], PLAIN[drv][:4]) <= 1.0e-9 and H.off(got[4:], PLAIN[drv][4:]) <= 1.0e-7
