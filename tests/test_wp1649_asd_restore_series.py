"""WP-1649: ASDAbsorbingBoundary3D keeps each input series through a save and a restore.

`recvSelf` made the vertical series (-fz) with the class tag and the database tag of the
-fy series. After a restore the base was therefore shaken along z by the record of y, with no
message; with -fz and no -fy the restore failed.

Each case shakes one brick on one bottom element, saves, runs on, restores into a new model
and runs the same steps again: every velocity must be the same to 1e-9 of the peak (round-off:
a restored model may number its equations in another order).

  * the cases cover each subset of (-fx, -fy, -fz) that holds -fz, and -fx -fy as control;
  * the series of y and z are once of one class with different data (a wrong database tag
    shows), once of different classes (a wrong class tag shows);
  * the three series have different periods, so a swapped pair is always visible: the tests
    also require that swapping the records of y and z changes the motion of the run itself;
  * the 2D element, whose code was right, is held by the same test.

Measured wall time: about 2 s.
"""
import math

import pytest

import opensees as ops

pytestmark = [pytest.mark.zone_a]

RHO, VS, NU = 2000.0, 200.0, 0.25
G = RHO * VS ** 2
DT = 0.002
PERIOD = {"x": 0.071, "y": 0.10, "z": 0.037}
TAG = {"x": 1, "y": 2, "z": 3}


def _series(kinds, period=PERIOD):
    """One series per direction: 'trig' or 'path' (two classes), each with its own record."""
    for d, kind in kinds.items():
        if kind == "trig":
            ops.timeSeries("Trig", TAG[d], 0.0, 9.0, period[d], "-factor", 0.3)
        else:
            values = [0.3 * math.sin(2 * math.pi * i * DT / period[d]) for i in range(400)]
            ops.timeSeries("Path", TAG[d], "-dt", DT, "-values", *values)


def _model_3d(kinds, period=PERIOD):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("ElasticIsotropic", 1, 2 * G * (1 + NU), NU, RHO)
    _series(kinds, period)
    for k in range(3):
        for i, (x, y) in enumerate([(0, 0), (1, 0), (1, 1), (0, 1)]):
            ops.node(4 * k + i + 1, float(x), float(y), float(k - 1))
    ops.element("stdBrick", 1, *range(5, 13), 1)
    flags = [a for d in kinds for a in ("-f" + d, TAG[d])]
    ops.element("ASDAbsorbingBoundary3D", 2, *range(1, 9), G, NU, RHO, "B", *flags)


def _model_2d(kinds, period=PERIOD):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, 2 * G * (1 + NU), NU, RHO)
    _series(kinds, period)
    for k in range(3):
        for i, x in enumerate((0.0, 1.0)):
            ops.node(2 * k + i + 1, x, float(k - 1))
    ops.element("quad", 1, 3, 4, 6, 5, 1.0, "PlaneStrain", 1)
    flags = [a for d in kinds for a in ("-f" + d, TAG[d])]
    ops.element("ASDAbsorbingBoundary2D", 2, 1, 2, 4, 3, G, NU, RHO, 1.0, "B", *flags)


def _run(n, nodes, ndf):
    ops.wipeAnalysis()
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1e-6, 20)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    out = []
    for _ in range(n):
        assert ops.analyze(1, DT) == 0
        out.append([ops.nodeVel(i, d) for i in nodes for d in range(1, ndf + 1)])
    return out


def _check(straight, again):
    """The same motion, to round-off, and a motion worth comparing."""
    flat = [v for row in straight for v in row]
    peak = max(map(abs, flat))
    assert peak > 0.05, "the base is not shaken"
    assert [v for row in again for v in row] == pytest.approx(flat, rel=0.0, abs=1e-9 * peak)


def _case(tmp_path, build, kinds, nodes, ndf, live=False):
    """The steps after a save, run on and run again after a restore."""
    build(kinds)
    _run(2, nodes, ndf)
    ops.setParameter("-val", 1, "-ele", 2, "stage")
    _run(40, nodes, ndf)
    ops.database("File", str(tmp_path / "db"))
    ops.save(1)
    straight = _run(20, nodes, ndf)
    if not live:
        ops.wipe()
        ops.model("basic", "-ndm", ndf, "-ndf", ndf)
        ops.database("File", str(tmp_path / "db"))
    ops.restore(1)
    assert ops.getTime() == pytest.approx(42 * DT, rel=1e-12)
    again = _run(20, nodes, ndf)
    ops.wipe()
    return straight, again


SETS_3D = {
    "y, z same class": {"y": "trig", "z": "trig"},
    "y, z two classes": {"y": "trig", "z": "path"},
    "y, z two classes, other way": {"y": "path", "z": "trig"},
    "z alone": {"z": "trig"},
    "x and z": {"x": "path", "z": "trig"},
    "x, y and z": {"x": "trig", "y": "path", "z": "path"},
    "x and y (control)": {"x": "trig", "y": "path"},
}


@pytest.mark.parametrize("live", [False, True], ids=["new model", "live model"])
@pytest.mark.parametrize("name", SETS_3D)
def test_3d_base_keeps_each_record_through_a_restore(tmp_path, name, live):
    straight, again = _case(tmp_path, _model_3d, SETS_3D[name], (5, 11), 3, live)
    _check(straight, again)


@pytest.mark.parametrize("name", ["y, z same class", "y, z two classes"])
def test_the_records_of_y_and_z_are_different_enough(name):
    """A restore that swaps them cannot pass: with the record of y on both, z moves otherwise."""
    kinds, swapped = SETS_3D[name], dict(PERIOD, z=PERIOD["y"])
    motion = []
    for period in (PERIOD, swapped):
        _model_3d(kinds, period)
        _run(2, (5,), 3)
        ops.setParameter("-val", 1, "-ele", 2, "stage")
        motion.append([row[2] for row in _run(60, (5,), 3)])
    ops.wipe()
    peak = max(map(abs, motion[0]))
    assert max(abs(a - b) for a, b in zip(*motion)) > 0.5 * peak


@pytest.mark.parametrize("kinds", [{"x": "trig", "y": "trig"}, {"x": "path", "y": "trig"}, {"y": "path"}],
                         ids=["same class", "two classes", "y alone"])
def test_2d_base_keeps_each_record_through_a_restore(tmp_path, kinds):
    straight, again = _case(tmp_path, _model_2d, kinds, (3, 6), 2)
    _check(straight, again)
