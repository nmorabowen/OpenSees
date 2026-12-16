"""Ladruno recorder, threaded element collect (WP-307).

`ElementResultSource::evaluate` fills one buffer row per element of a bucket, and rows
never overlap, so running opted-in rows on worker threads writes the same bytes as the
serial walk. A row is threaded only when its response is an ElementResponse and its
element answers `Element::ladrunoThreadSafeResponse(id)` (stdBrick: force, stresses,
strains, stress3D6, strain3D6 over form-safe, strain-safe materials). Gates:

  * every stdBrick element result under `ladrunoThreads 4` and `8` is bit-identical to
    `ladrunoThreads 1` (decoded arrays and stored chunk bytes);
  * the threaded path really ran (its one-line announcement), so the equality is not
    the serial path compared with itself;
  * rows that are not opted in stay serial: a material-level response, and an element
    over a material that is not thread-safe.

Speed: the WP-251 bench deck, reported on the PR, not gated here.
"""
import os

import pytest

from _testbed import ops
from test_ladruno_recorder_compress_threads import _assert_same, _block, _transient

h5py = pytest.importorskip("h5py")
pytestmark = [pytest.mark.zone_a]

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")

ELEMENT_RESULTS = ["-E", "force", "stresses", "strains", "stress3D6", "strain3D6"]
ANNOUNCE = "rows in parallel (WP-307)"


def _run(path, threads, results, steps=20):
    try:
        ops.ladrunoThreads(threads)
        _transient(_block())
        ops.recorder("ladruno", path, *results)
        assert ops.analyze(steps, 0.01) == 0
        ops.wipe()
    finally:
        ops.ladrunoThreads(1)


@pytest.mark.parametrize("threads", [4, 8])
def test_threaded_collect_is_bit_identical(tmp_path, capfd, threads):
    serial, threaded = str(tmp_path / "t1.ladruno"), str(tmp_path / f"t{threads}.ladruno")
    _run(serial, 1, ELEMENT_RESULTS)
    assert ANNOUNCE not in capfd.readouterr().err
    _run(threaded, threads, ELEMENT_RESULTS)
    err = capfd.readouterr().err
    # one announcement per result (one stdBrick bucket each): all five went threaded
    assert err.count(ANNOUNCE) == len(ELEMENT_RESULTS) - 1, err
    _assert_same(serial, threaded)


def test_material_level_responses_stay_serial(tmp_path, capfd):
    path = str(tmp_path / "m.ladruno")
    _run(path, 4, ["-E", "material.1.stress"], steps=3)
    assert ANNOUNCE not in capfd.readouterr().err


def test_unsafe_material_stays_serial(tmp_path, capfd):
    # J2Plasticity answers ladrunoThreadSafeForm false, so stdBrick opts no row in
    path = str(tmp_path / "j2.ladruno")
    try:
        ops.ladrunoThreads(4)
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        ops.nDMaterial("J2Plasticity", 1, 2.0e7, 1.0e7, 1.0e9, 1.0e9, 0.0, 0.0)
        n = 3

        def nid(i, j, k):
            return 1 + i + (n + 1) * (j + (n + 1) * k)

        for k in range(n + 1):
            for j in range(n + 1):
                for i in range(n + 1):
                    ops.node(nid(i, j, k), float(i), float(j), float(k))
                    if k == 0:
                        ops.fix(nid(i, j, k), 1, 1, 1)
        e = 0
        for k in range(n):
            for j in range(n):
                for i in range(n):
                    e += 1
                    ops.element("stdBrick", e, nid(i, j, k), nid(i + 1, j, k),
                                nid(i + 1, j + 1, k), nid(i, j + 1, k), nid(i, j, k + 1),
                                nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1),
                                nid(i, j + 1, k + 1), 1)
        top = [nid(i, j, n) for j in range(n + 1) for i in range(n + 1)]
        _transient(top)
        ops.recorder("ladruno", path, "-E", "stresses")
        assert ops.analyze(3, 0.01) == 0
        ops.wipe()
    finally:
        ops.ladrunoThreads(1)
    assert ANNOUNCE not in capfd.readouterr().err
