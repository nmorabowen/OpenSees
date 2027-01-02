"""#1639: a run with `mpm baseAcceleration` stops, goes on and is read back (A10 and A11 of the issue's test plan).

A10, the database: the run without a stop is the answer, bit for bit, the velocity of the base included. The restored run
is in a new process, where `restore` builds the model: a host that is still alive has its rows anyway. A11, the output
file: two series in RESULTS/ON_DOMAIN. The physics of the command is in test_ladruno_mpm_base_acceleration.py.
"""
from __future__ import annotations

import shutil
import struct
import sys
from pathlib import Path

import pytest

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS))
sys.path.insert(0, str(TESTS.parent / "Ladruno_scripts" / "ladruno_recorder_tests"))
import ladruno_restore_harness as H  # noqa: E402
from ladruno_mpm_admission_harness import _analysis, _build, _l, _named, _ops, _state, _try  # noqa: E402
from test_ladruno_mpm_base_acceleration import DT, N, SHAKEN, _info, _record, _refuses, _series, _under_a_lid  # noqa: E402

pytestmark = pytest.mark.zone_a


@pytest.fixture
def ops():
    o = _ops()
    yield o
    o.wipe()


ME, HALF = "test_ladruno_mpm_base_acceleration_io", 10


# --------------------------------------------------------------------------- #
#  A10: the restart                                                           #
# --------------------------------------------------------------------------- #

def _shaken(ops, drv):
    """Two rows, with series of two classes, a factor each, and one start after 0. The fixed FE node makes the Domain stamp a
    change, or a restore in place would build it anew."""
    dt = DT[drv]
    _build(ops, drv)
    ops.node(100, 1.6, 0.6)
    ops.fix(100, 1, 1)
    ops.mpm("gravity", 0.0, -9.81)
    if drv == "mfImplicit":                              # the record of this preconditioner stays the last of the pack
        ops.mpm("solver", "matrixFree", "-precond", "twoLevel", "-coarseAfter", 0)
    _series(ops, 21, _record(), dt)
    ops.timeSeries("Path", 22, "-time", 0.0, 5 * dt, 11.5 * dt, 14 * dt, 40 * dt, "-values", 1.0, -2.0, 3.0, -1.0, 2.0)
    ops.mpm("baseAcceleration", "y", 22, "-factor", -0.75)
    ops.mpm("baseAcceleration", "x", 21, "-factor", 0.5, "-start", 3 * dt)


def _steps(ops, drv, n):
    ops.wipeAnalysis()
    _analysis(ops, drv)
    ops.mpm("analyze", n, DT[drv])


def _all(ops):
    return {**_state(ops), "base": _info(ops)}


def _again(ops, drv):
    ops.mpm("reset")
    ops.setTime(0.0)
    _steps(ops, drv, N)
    return _all(ops)


def deck_save(ops, tmp, drv, threads):
    """The whole run, saved in the middle. Then the same host is restored in place, twice, with other rows by then."""
    ops.ladrunoThreads(threads)
    _shaken(ops, drv)
    _steps(ops, drv, HALF)
    ops.database("File", str(tmp / "db"))
    ops.save(1)
    out = {"half": _all(ops)}
    ops.timeSeries("Constant", 9)
    ops.mpm("baseAcceleration", "x", 9)                   # no step since the save: the particle elements are the same too
    ops.restore(1)
    out["back at once"] = _all(ops)
    _steps(ops, drv, N - HALF)
    out["end"] = _all(ops)
    ops.mpm("baseAcceleration", "off")
    ops.restore(1)
    out["released"] = _l(ops.mpm("debug", "restoreProbe"))[1]
    out["back from the end"] = _all(ops)
    _steps(ops, drv, N - HALF)
    out["end again"] = _all(ops)
    out["from the start"] = _again(ops, drv)
    return out


def deck_go_on(ops, tmp, drv, threads):
    """A new process: the database and nothing else. A second save, by the restored host, gives the same run."""
    ops.ladrunoThreads(threads)
    out = {}
    for tag in (1, 2):
        H.fresh(ops, tmp / "db")
        ops.restore(tag)
        out["half %d" % tag] = _all(ops)
        if tag == 1:
            ops.save(2)
        ops.mpm("output", str(tmp / ("after%d.ladruno" % tag)), "-every", 1)
        _steps(ops, drv, N - HALF)
        ops.mpm("output", "-close")
        out["end %d" % tag] = _all(ops)
    out["from the start"] = _again(ops, drv)
    return out


@pytest.mark.parametrize("drv", SHAKEN)
def test_a10_a_run_that_stops_in_the_middle_of_the_record(ops, drv, tmp_path):
    from test_ladruno_mpm_base_acceleration import _threads
    ran = []
    for n in _threads(ops):
        tmp = tmp_path / str(n)
        tmp.mkdir()
        ran.append(H.child(ME, "save", tmp, drv=drv, threads=n)[0])
        half, end = ran[-1]["half"], ran[-1]["end"]
        acc, vel = end["base"]
        assert min(map(abs, acc + vel + half["base"][1])) > 1e-4, "a row does nothing: the test means nothing"
        assert max(map(abs, half["v"])) > 1e-3
        for name, want in (("back at once", half), ("back from the end", half), ("end again", end), ("from the start", end)):
            assert ran[-1][name] == want, name
        assert drv == "implicit" or ran[-1]["released"] > 0, "the restore built the model anew"
        got, text = H.child(ME, "go_on", tmp, drv=drv, threads=n)
        for name, want in (("half 1", half), ("half 2", half), ("end 1", end), ("end 2", end), ("from the start", end)):
            assert got[name] == want, name
        assert "read as the motion of the base" in text and "is read from its time" not in text, \
            "the restore entered the rows anew"
        for tag in (1, 2):
            t, a, v = _file(tmp / ("after%d.ladruno" % tag))
            assert (a[0], v[0]) == tuple(half["base"]) and (a[-1], v[-1]) == tuple(end["base"])
            assert len(t) == N - HALF + 1 and v == _trapezoid(t, a, v[0])
    assert all(r == ran[0] for r in ran)


SERIES = {
    "Path": ("Path", "-dt", 0.1, "-values", 1.0, -2.0, 0.5, 3.0, "-factor", 1.3, "-startTime", 0.05, "-useLast"),
    "PathTime": ("Path", "-time", 0.0, 0.1, 0.17, 0.9, "-values", 1.0, -2.0, 0.5, 3.0, "-factor", 0.7, "-useLast"),
    "Constant": ("Constant", "-factor", 1.25), "Linear": ("Linear", "-factor", 2.5),
    "Rectangular": ("Rectangular", 0.1, 0.3, "-factor", 1.5),
    "Triangle": ("Triangle", 0.0, 0.8, 0.31, "-factor", 1.5, "-shift", 0.02),
    "Trig": ("Trig", 0.0, 0.8, 0.31, "-factor", 1.5, "-shift", 0.2),
    "MPAcc": ("MPAcc", 0.0, 0.8, 0.31, "-AFactor", 1.5, "-gammaMP", 1.2, "-nuMP", 30.0),
    "Pulse": ("Pulse", 0.1, 0.8, 0.31, "-width", 0.4, "-shift", 0.05, "-factor", 1.5, "-zeroShift", 0.25),
    "Ramp": ("Ramp", 0.1, 0.4, "-offset", 0.5, "-smooth", 0.6, "-factor", 1.5),
}


def _sampled(ops):
    """The row at 17 times"""
    out = []
    for k in range(17):
        ops.setTime(0.05 * k)
        out.append(_info(ops)[0][0])
    return out


def deck_series(ops, tmp, names, restore):
    """restore: only read the databases"""
    out = {}
    for name in names:
        if restore:
            H.fresh(ops, tmp / name)
            ops.restore(1)
        else:
            _build(ops, "explicit")
            kind, *args = SERIES[name]
            ops.timeSeries(kind, 21, *args)
            ops.mpm("baseAcceleration", "x", 21, "-factor", 2.0, "-start", 0.125)
            ops.database("File", str(tmp / name))
            ops.save(1)
        out[name] = _sampled(ops)
    return out


def test_a10_every_class_of_series_that_a_database_gives_back(tmp_path):
    want, _ = H.child(ME, "series", tmp_path, names=list(SERIES), restore=False)
    got, _ = H.child(ME, "series", tmp_path, names=list(SERIES), restore=True)
    for name in SERIES:
        assert len(set(want[name])) > 1 and want[name][:3] == [0.0] * 3, (name, want[name])
        assert got[name] == want[name], name


def deck_gravity_by_a_ramp(ops, tmp, drv, restore):
    """The usual deck: gravity grows with a Ramp, `loadConst` holds it, a record shakes. restore: only go on"""
    if restore:
        H.fresh(ops, tmp / "db")
        ops.restore(1)
    else:
        dt = DT[drv]
        _build(ops, drv)
        ops.mpm("gravity", 0.0, -9.81)
        ops.timeSeries("Ramp", 23, 0.0, 8 * dt)
        ops.mpm("timeSeries", 23)
        _steps(ops, drv, 10)
        ops.loadConst("-time", 0.0)
        _series(ops, 21, _record(), dt)
        ops.mpm("baseAcceleration", "x", 21)
        _steps(ops, drv, HALF)
        ops.database("File", str(tmp / "db"))
        ops.save(1)
    out = [_all(ops)]
    _steps(ops, drv, 6)
    return out + [_all(ops)]


@pytest.mark.parametrize("drv", ["explicit", "implicit", "mfImplicit"])
def test_a10_a_ramp_that_scales_gravity_comes_back(drv, tmp_path):
    """No restore could make a Ramp, and the save of it said nothing: the model was lost."""
    want, _ = H.child(ME, "gravity_by_a_ramp", tmp_path, drv=drv, restore=False)
    assert abs(want[0]["base"][1][0]) > 1e-4 and max(map(abs, want[0]["sig"])) > 1e3
    assert H.child(ME, "gravity_by_a_ramp", tmp_path, drv=drv, restore=True)[0] == want


@pytest.mark.parametrize("whose", ["mpm baseAcceleration x", "mpm timeSeries"])
@pytest.mark.parametrize("drv", ["explicit", "implicit"])
def test_a10_a_series_that_no_database_gives_back_is_not_saved(ops, drv, whose, tmp_path):
    """The restore would be refused. Said at the save, where the model is still there; the run goes on."""
    def give(tag):
        ops.mpm(*whose.split()[1:], tag)

    _shaken(ops, drv)
    _try(lambda: ops.spectrum(1, "narrowband", 1.0, 10.0, 1.0))      # it outlives `wipe`: there already in the next case
    ops.timeSeries("SimulatedRandomProcess", 23, 1, 1.0, 8)
    give(23)
    _steps(ops, drv, 3)
    ops.database("File", str(tmp_path / "db"))
    _refuses(ops, lambda: ops.save(1), "database save refused: the time series of `%s` (class" % whose,
             "cannot be restored from a database. Give it as a Path series")
    ops.mpm("analyze", 1, DT[drv])
    give(21)
    ops.save(1)
    saved = _all(ops)
    H.fresh(ops, tmp_path / "db")
    ops.restore(1)
    assert _all(ops) == saved


@pytest.mark.parametrize("drv", ["explicit", "implicit", "mfImplicit"])
def test_a10_a_model_without_rows_takes_them_from_a_live_host(ops, drv, tmp_path):
    """The saved model has no rows and its base still moves, or the pack is of a build that had none. The host that is kept,
    not built anew, says that its rows are gone."""
    for ask in (None, 11):
        _shaken(ops, drv)
        if ask:
            ops.mpm("baseAcceleration", "off")
        _steps(ops, drv, 5)
        ops.mpm("baseAcceleration", "off")
        base = _info(ops)
        assert base[0] == [0.0, 0.0] and (min(map(abs, base[1])) > 1e-3) == (ask is None)
        if ask:
            ops.mpm("debug", "packVersion", ask)
        ops.database("File", str(tmp_path / ("db%s" % ask)))
        ops.save(1)
        saved = _all(ops)
        ops.mpm("baseAcceleration", "x", 21)
        ops.mpm("baseAcceleration", "y", 22)
        if drv != "implicit":                            # there a restore after a step builds the host anew
            _steps(ops, drv, 3)
            assert min(map(abs, _info(ops)[1])) > 1e-4, "the live base does not move"
        err, text = _try(lambda: ops.restore(1))
        assert err is None and _all(ops) == saved, text
        said = _named(text, "the saved model has no `mpm baseAcceleration`: the rows on x, y are removed", "WARNING")
        assert len(said) == 1, text


@pytest.mark.parametrize("coast", [False, True])
def test_a10_an_older_layout_cannot_hold_the_rows(ops, coast, tmp_path):
    """`mpm debug packVersion`: refused with a row, and not written when the row came after it. coast: the row is off by
    then, and the base goes on with the velocity that it left behind."""
    _shaken(ops, "explicit")
    says = "refused with `mpm baseAcceleration`: the restart pack needs version 12 (its rows and the velocity of the base)"
    _refuses(ops, lambda: ops.mpm("debug", "packVersion", 11), says)
    ops.mpm("baseAcceleration", "off")
    ops.mpm("debug", "packVersion", 11)                  # the base has not moved: that is a model without the command
    ops.mpm("baseAcceleration", "x", 21)
    _steps(ops, "explicit", 5)
    if coast:
        ops.mpm("baseAcceleration", "off")
        _refuses(ops, lambda: ops.mpm("debug", "packVersion", 11), says)
    ops.database("File", str(tmp_path / "db"))
    err, text = _try(lambda: ops.save(1))
    assert err is None and len(_named(text, "velocity of the base\\): writing version 13", "WARNING")) == 1, text
    saved = _all(ops)
    H.fresh(ops, tmp_path / "db")
    ops.restore(1)
    assert _all(ops) == saved and (saved["base"][0][0] != 0.0) != coast and saved["base"][1][0] != 0.0


@pytest.mark.parametrize("drv", ["explicit", "implicit", "mfImplicit"])
def test_a10_version_12_holds_the_rows(ops, drv, tmp_path):
    """The layout before `mpm tie` (13): written as asked, and the run goes on with the same bits."""
    _shaken(ops, drv)
    _steps(ops, drv, 5)
    ops.mpm("debug", "packVersion", 12)
    ops.database("File", str(tmp_path / "db"))
    err, text = _try(lambda: ops.save(1))
    assert err is None and "writing version" not in text, text
    saved = _all(ops)
    _steps(ops, drv, 5)
    end = _all(ops)
    H.fresh(ops, tmp_path / "db")
    ops.restore(1)
    assert _all(ops) == saved and min(map(abs, saved["base"][1])) > 1e-4
    _steps(ops, drv, 5)
    assert _all(ops) == end


def deck_damaged(ops, tmp, drv, what, live):
    """A sound save 1 and a damaged save 2. What the engine answers to each command after the restore of 2, then of 1"""
    _shaken(ops, drv)
    _steps(ops, drv, 5)
    ops.database("File", str(tmp / "db"))
    ops.save(1)
    before = set(tmp.iterdir())
    ops.save(2)                                           # no step in between: the particle elements are the same
    new = sorted(set(tmp.iterdir()) - before)
    if what == "row":                                     # axis, factor and start of the row on y, in the pack
        good, bad = struct.pack("<3d", 1.0, -0.75, 0.0), struct.pack("<3d", 7.0, -0.75, 0.0)
        path, = [p for p in new if good in p.read_bytes()]
        path.write_bytes(path.read_bytes().replace(good, bad))
    else:                                                 # the values of the series on x, the second row: y has come by then
        path, = [p for p in new if struct.pack("<3d", *_record()[1:4]) in p.read_bytes()]
        path.unlink()
    if not live:
        H.fresh(ops, tmp / "db")
    H.mark("damaged")
    out = {"restore 2": H.ok(ops.restore, 2)}
    H.mark("after")
    out["analyze"], out["reset"] = H.ok(ops.mpm, "analyze", 1, DT[drv]), H.ok(ops.mpm, "reset")
    if live:
        out["rows"] = _info(ops)[0]
    H.mark("sound")
    out["restore 1"] = H.ok(ops.restore, 1)
    out["state"] = _all(ops)
    _steps(ops, drv, 5)
    out["end"] = _all(ops)
    return out


@pytest.mark.parametrize("live", [True, False], ids=["live-host", "new-model"])
@pytest.mark.parametrize("what,says", [
    ("row", "row 0 of `mpm baseAcceleration` (axis 7, factor -0.75, start 0) is not a valid row: refused as corrupt"),
    ("series", "the time series of `mpm baseAcceleration x` (class 4) failed to receive itself")], ids=["row", "series"])
def test_a10_a_damaged_save_is_refused_and_the_host_recovers(what, says, live, tmp_path):
    """All rows or none: a host that got a part of them takes no step until a restore succeeds."""
    got, text = H.child(ME, "damaged", tmp_path, drv="explicit", what=what, live=live)
    assert says in H.between(text, "damaged"), text[-4000:]
    assert [got[k] for k in ("restore 2", "analyze", "reset", "restore 1")] == [False, False, False, True], got
    assert not live or got["rows"] == [0.0, 0.0]
    whole = tmp_path / "whole"
    whole.mkdir()
    want = H.child(ME, "sound", whole, drv="explicit")[0]
    assert got["state"] == want["state"] and got["end"] == want["end"]


def deck_sound(ops, tmp, drv):
    _shaken(ops, drv)
    _steps(ops, drv, 5)
    out = {"state": _all(ops)}
    _steps(ops, drv, 5)
    return {**out, "end": _all(ops)}


# --------------------------------------------------------------------------- #
#  A11: the output file                                                       #
# --------------------------------------------------------------------------- #

def _file(path, stage=0):
    """(times, base accelerations, base velocities) of a file that follows the contract"""
    h5py = pytest.importorskip("h5py")
    import ladruno_format as lf
    import mpm_contracts as mc
    assert lf.validate(str(path)) == [] and mc.validate_particle_results(str(path)) == []
    with h5py.File(path, "r") as f:
        od = f["MODEL_STAGE[%d]/RESULTS/ON_DOMAIN" % stage]
        if "baseAcceleration" not in od:
            assert "baseVelocity" not in od
            return None
        a, v = od["baseAcceleration"], od["baseVelocity"]
        nd = a["DATA"].shape[2]
        assert lf._attr(a, "COMPONENTS") == "ax,ay,az"[:3 * nd - 1] and lf._attr(a, "DIMENSION") == "L/t^2"
        assert lf._attr(v, "COMPONENTS") == "vbx,vby,vbz"[:4 * nd - 1] and lf._attr(v, "DIMENSION") == "L/t"
        assert a["TIME"][...].tolist() == v["TIME"][...].tolist()
        return a["TIME"][...].tolist(), a["DATA"][:, 0, :].tolist(), v["DATA"][:, 0, :].tolist()


def _trapezoid(t, a, v0):
    """In the order of the engine: the sum is exact to the last bit"""
    v = [list(v0)]
    for k in range(1, len(t)):
        v.append([w + 0.5 * (t[k] - t[k - 1]) * (p + q) for w, p, q in zip(v[-1], a[k - 1], a[k])])
    return v


@pytest.mark.parametrize("drv", SHAKEN)
def test_a11_the_file_has_the_motion_of_the_base(ops, drv, tmp_path):
    """Every accepted step, from the state before the first. After `off` the base coasts, after `mpm reset` a new stage
    starts at rest."""
    dt, path = DT[drv], tmp_path / "shaken.ladruno"
    _shaken(ops, drv)
    ops.mpm("output", str(path), "-every", 1)
    _steps(ops, drv, 4)
    _steps(ops, drv, 8)
    coast = _info(ops)[1]
    ops.mpm("baseAcceleration", "off")
    _steps(ops, drv, 3)
    ops.mpm("baseAcceleration", "x", 21)
    ops.mpm("reset")
    ops.setTime(0.0)
    _steps(ops, drv, 6)
    ops.mpm("output", "-close")
    t, a, v = _file(path)
    assert t == [k * dt for k in range(16)]
    late = _record()
    assert [q[0] for q in a[:13]] == [0.0] * 3 + [0.5 * q for q in late[:10]]
    assert a[0][1] == -0.75 and a[5][1] == 1.5 and a[13:] == [[0.0, 0.0]] * 3
    assert v[:13] == _trapezoid(t[:13], a[:13], [0.0, 0.0]) and v[12:] == [coast] * 4 and min(map(abs, coast)) > 1e-3
    t, a, v = _file(path, stage=1)
    assert t == [k * dt for k in range(7)] and a == [[q, 0.0] for q in late[:7]]
    assert v == _trapezoid(t, a, [0.0, 0.0]) and v[-1][0] != 0.0


@pytest.mark.parametrize("drv", ["explicit", "implicit", "mfImplicit"])
def test_a11_the_velocity_counts_the_steps_that_are_not_written(ops, drv, tmp_path):
    """The rows of a file with `-every 3` are those of the file with `-every 1`: the engine adds up the velocity, not the
    writer."""
    rows = []
    for every in (1, 3):
        path = tmp_path / ("every%d.ladruno" % every)
        _shaken(ops, drv)
        ops.mpm("output", str(path), "-every", every)
        _steps(ops, drv, 18)
        ops.mpm("output", "-close")
        rows.append(list(zip(*_file(path))))
    assert len(rows[0]) == 19 and rows[1] == rows[0][::3]
    assert min(abs(q[2][0]) for q in rows[1][2:]) > 1e-4


def test_a11_a_file_that_opens_while_the_base_coasts(ops, tmp_path):
    """Shaken, then `off`, then a new file: without the velocity in it, the absolute motion cannot be put together. After
    `mpm reset` the base is at rest and the next stage has no series."""
    dt, path = DT["explicit"], tmp_path / "coast.ladruno"
    _shaken(ops, "explicit")
    _steps(ops, "explicit", 8)
    ops.mpm("baseAcceleration", "off")
    coast = _info(ops)[1]
    ops.mpm("output", str(path), "-every", 1)
    _steps(ops, "explicit", 3)
    ops.mpm("reset")
    ops.setTime(0.0)
    _steps(ops, "explicit", 2)
    ops.mpm("output", "-close")
    assert min(map(abs, coast)) > 1e-3
    assert _file(path) == ([k * dt for k in range(8, 12)], [[0.0, 0.0]] * 4, [coast] * 4)
    assert _file(path, stage=1) is None


def test_a11_the_velocity_adds_up_over_the_parts_of_a_cut_step(ops, tmp_path):
    path = tmp_path / "cut.ladruno"
    _under_a_lid(ops, [0.0, 40.0, 40.0], 0.01)
    ops.mpm("output", str(path), "-every", 1)
    ops.mpm("analyze", 1, 0.01)
    ops.mpm("output", "-close")
    parts = _l(ops.mpm("info", "dtHistory"))
    t, a, v = _file(path)
    assert len(parts) > 1 and len(t) == len(parts) + 1
    assert v == _trapezoid(t, a, [0.0, 0.0]) and v[-1] == _info(ops)[1] and v[-1][0] == pytest.approx(0.2, rel=1e-12)


def test_a11_three_axes(ops, tmp_path):
    path = tmp_path / "3d.ladruno"
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("ElasticIsotropic", 1, 2.0e6, 0.25)
    ops.timeSeries("Constant", 8)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, 0.0, "-h", 0.25, "-cells", 4, 4, 4)
    ops.mpm("body", 1, "box", 0.25, 0.25, 0.25, 0.75, 0.75, 0.75, "-ppc", 2, "-mat", 1, "-rho", 1700.0)
    ops.mpm("baseAcceleration", "z", 8, "-factor", 4.0)
    ops.mpm("output", str(path), "-every", 1)
    ops.mpm("analyze", 2, 2.0 ** -10)
    ops.mpm("output", "-close")
    _, a, v = _file(path)
    assert a == [[0.0, 0.0, 4.0]] * 3 and v[-1] == [0.0, 0.0, 2.0 ** -7]


@pytest.mark.parametrize("drv", ["explicit", "implicit", "mfImplicit"])
def test_a11_a_row_that_comes_after_the_stage_opened(ops, drv, tmp_path):
    """`mpm output` before the row is fine: the stage opens with the first step. After it, the file cannot take the series
    any more, and that is said once per stage."""
    said = []
    for early in (True, False):
        path = tmp_path / ("early%d.ladruno" % early)
        _build(ops, drv)
        ops.mpm("output", str(path), "-every", 1)
        for give in (early, not early):
            if give:
                ops.mpm("baseAcceleration", "x", 8)
            _, text = _try(lambda: _steps(ops, drv, 2))
            said.append(len(_named(text, "`mpm baseAcceleration` was given after this output stage opened", "WARNING")))
        _, text = _try(lambda: _steps(ops, drv, 2))
        assert "after this output stage opened" not in text
        ops.mpm("reset")
        ops.setTime(0.0)
        _, text = _try(lambda: _steps(ops, drv, 2))
        assert "after this output stage opened" not in text
        ops.mpm("output", "-close")
        assert (_file(path) is not None) == early and _file(path, stage=1) is not None
    assert said == [0, 0, 0, 1]


def test_a11_the_validator_wants_the_pair(ops, tmp_path):
    h5py = pytest.importorskip("h5py")
    import ladruno_format as lf
    path = tmp_path / "pair.ladruno"
    _shaken(ops, "explicit")
    ops.mpm("output", str(path), "-every", 1)
    _steps(ops, "explicit", 2)
    ops.mpm("output", "-close")
    assert lf.validate(str(path)) == []

    def spoiled(change):
        bad = tmp_path / "bad.ladruno"
        shutil.copy(path, bad)
        with h5py.File(bad, "r+") as f:
            change(f["MODEL_STAGE[0]/RESULTS/ON_DOMAIN"])
        return [p for p in lf.validate(str(bad)) if p.startswith("C2-GLOB")]

    def attr(series, name, value):
        return lambda od: od[series].attrs.__setitem__(name, value)

    for name in ("baseAcceleration", "baseVelocity"):
        assert any("come together" in p for p in spoiled(lambda od: od.__delitem__(name)))
        assert spoiled(attr(name, "COMPONENTS", "x,y")) and spoiled(attr(name, "DIMENSION", "L"))
        assert spoiled(attr(name, "DATA_TYPE", 0))
