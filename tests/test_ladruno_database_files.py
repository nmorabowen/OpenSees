"""`database File`: a save is whole or refused, and no save changes another one (#1505, #1541, #1577).

Before the repair a file with its end missing, a save that was killed or could not be written, and a save after a
refused one came back without a message, often with a mixture of two states (#1505, #1577). A save after a `restore`
of an earlier one could overwrite the lists of a third one (#1541). Now each save holds all it needs under its own
number, every byte is checked, and a small file `<database>.save.<number>` says `unfinished` until the last file is
closed.

Databases of older builds have no such file and are read as before: `data/wp1505_old_db` has some, among them numbers
that were saved again after a save that was refused, where the files hold records twice.

Every answer is compared with the run that was never saved, or with a number known by hand. Decks run in a child
process, because a fault here can end it.
"""
from __future__ import annotations

import os
import re
import shutil
import struct
import subprocess
import sys
import time
from pathlib import Path

import pytest

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS))
import ladruno_restore_harness as H                                                               # noqa: E402

pytestmark = pytest.mark.zone_a

ME = "test_ladruno_database_files"
OLD_DB = TESTS / "data" / "wp1505_old_db"


def _child(deck, tmp, **args):
    return H.child(ME, deck, tmp, **args)


def _files(folder, tag=None):
    """The record files of a database (of the save `tag`), without the marks."""
    return sorted(f for f in os.listdir(folder)
                  if re.search(r"\.(IDs|VECs|MATs)\.\d+\.%s$" % (r"-?\d+" if tag is None else tag), f))


def _bytes(folder):
    return {f: (Path(folder) / f).read_bytes() for f in os.listdir(folder)}


# --------------------------------------------------------------------------- #
#  The models                                                                 #
# --------------------------------------------------------------------------- #

def _analysis(ops, *integrator, handler="Plain"):
    ops.wipeAnalysis()
    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints(handler)
    ops.test("NormUnbalance", 1.0e-9, 30)
    ops.algorithm("Newton")
    ops.integrator(*integrator)
    ops.analysis("Static" if integrator[0] == "LoadControl" else "Transient")


def _steps(ops, n, *dt):
    for _ in range(n):
        if ops.analyze(1, *dt) != 0:
            raise RuntimeError("analyze failed")


def _block(ops):
    """Nine elastic quads, held at the bottom and pushed at the top, with bars of steel that yield along the sides."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for j in range(4):
        for i in range(4):
            ops.node(1 + i + 4 * j, float(i), float(j))
            ops.mass(1 + i + 4 * j, 1.0, 1.0)
    for i in range(4):
        ops.fix(1 + i, 1, 1)
    ops.nDMaterial("ElasticIsotropic", 1, 1000.0, 0.25)
    ops.uniaxialMaterial("Steel02", 2, 0.2, 1000.0, 0.02, 15.0, 0.925, 0.15)
    for j in range(3):
        for i in range(3):
            a = 1 + i + 4 * j
            ops.element("quad", 1 + i + 3 * j, a, a + 1, a + 5, a + 4, 1.0, "PlaneStrain", 1)
    for j in range(3):
        ops.element("Truss", 10 + j, 1 + 4 * j, 5 + 4 * j, 1.0, 2)
        ops.element("Truss", 13 + j, 4 + 4 * j, 8 + 4 * j, 1.0, 2)
    ops.timeSeries("Trig", 1, 0.0, 10.0, 0.5)
    ops.pattern("Plain", 1, 1)
    for i in range(4):
        ops.load(13 + i, 3.0, -4.0)


def _saved_block(ops, db):
    """Ten steps, save 1, five more: the end state is the answer."""
    _block(ops)
    _analysis(ops, "Newmark", 0.5, 0.25)
    _steps(ops, 10, 0.02)
    ops.database("File", str(db))
    ops.save(1)
    return _block_end(ops)


def _block_end(ops):
    """Five steps with a new analysis, then the state of the nodes and the steel."""
    _analysis(ops, "Newmark", 0.5, 0.25)
    _steps(ops, 5, 0.02)
    return [u for n in range(1, 17) for u in (*ops.nodeDisp(n), *ops.nodeVel(n))] \
        + [s for e in range(10, 16) for s in ops.eleResponse(e, "material", "stressStrain")]


def _bars(ops):
    """Three nodes in a line, the middle one free along it and loaded with 1; one spring of stiffness 1 on it."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for n in (1, 2, 3):
        ops.node(n, float(n - 1), 0.0)
        ops.fix(n, 0 if n == 2 else 1, 1)
    ops.uniaxialMaterial("Elastic", 1, 1.0)
    ops.element("Truss", 1, 1, 2, 1.0, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0, 0.0)


def _stiffness(ops):
    """What the load on node 2 feels: the sum of the springs that hold it."""
    _analysis(ops, "LoadControl", 1.0)
    ops.setTime(0.0)
    _steps(ops, 1)
    return 1.0 / ops.nodeDisp(2, 1)


# --------------------------------------------------------------------------- #
#  #1505: a file that is not whole                                            #
# --------------------------------------------------------------------------- #

def _cut(path, how):
    data = path.read_bytes()
    kind, size = path.name.split(".")[-3:-1]
    record = 4 + int(size) * (4 if kind == "IDs" else 8)
    if how == "the whole file":
        path.unlink()
    else:
        path.write_bytes(data[:len(data) - {"one byte": 1, "eight bytes": 8, "the last record": record}[how]])


def deck_damage(ops, tmp, how):
    (tmp / "good").mkdir()
    want, out = _saved_block(ops, tmp / "good" / "a"), {}
    ops.wipe()
    for k, name in enumerate(_files(tmp / "good", 1) + ["nothing"]):
        case = tmp / ("case%d" % k)
        shutil.copytree(tmp / "good", case)
        if name != "nothing":
            _cut(case / name, how)
        H.mark(name)
        H.fresh(ops, case / "a")
        out[name] = H.ok(ops.restore, 1)
    H.mark("end")
    out["off"] = H.off(_block_end(ops), want)
    return out


@pytest.mark.parametrize("how", ["one byte", "eight bytes", "the last record", "the whole file"])
def test_a_file_with_its_end_missing_is_refused_by_name(how, tmp_path):
    r, text = _child("damage", tmp_path, how=how)
    assert r.pop("nothing") and r.pop("off") <= 1.0e-10, "the undamaged save does not come back"
    assert len(r) >= 10, r
    assert [name for name in r if r[name]] == [], "accepted without its last bytes"
    for name in r:
        said = H.between(text, name)
        assert name in said, "the message does not name the file %s:\n%s" % (name, said)


def deck_lost_file_of_the_nodes(ops, tmp):
    """A column of u-p elements in free vibration: only the nodes have records of 3 numbers."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    for i in range(4):
        for j in range(2):
            ops.node(10 * i + j, float(j), float(i))
    ops.fix(0, 1, 1, 0)
    ops.fix(1, 1, 1, 0)
    for i in range(1, 4):
        ops.equalDOF(10 * i, 10 * i + 1, 1, 2)
    ops.nDMaterial("ElasticIsotropic", 1, 3.0e4, 0.3, 2.0)
    for i in range(3):
        ops.element("SSPquadUP", i + 1, 10 * i, 10 * i + 1, 10 * i + 11, 10 * i + 10, 1, 1.0, 2.2e6, 1.0,
                    1.0e-3, 1.0e-3, 0.6, 1.0e-5)
    for i in range(1, 4):
        ops.setNodeVel(10 * i, 1, 0.1 * i, "-commit")
        ops.setNodeVel(10 * i + 1, 1, 0.1 * i, "-commit")
    ops.wipeAnalysis()
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormDispIncr", 1.0e-8, 30)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    _steps(ops, 10, 0.01)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    u = ops.nodeDisp(30, 1)
    H.fresh(ops, tmp / "a", ndf=3)
    whole = H.ok(ops.restore, 1) and ops.nodeDisp(30, 1) == u
    ops.wipe()
    ops.database("File", str(tmp / "other"))               # lets the files of `a` go
    (tmp / "a.VECs.3.1").unlink()
    H.fresh(ops, tmp / "a", ndf=3)
    H.mark("lost")
    return {"whole": whole, "u": u, "accepted": H.ok(ops.restore, 1)}


def test_a_lost_file_of_nodal_displacements_is_refused(tmp_path):
    r, text = _child("lost_file_of_the_nodes", tmp_path)
    assert r["whole"] and abs(r["u"]) > 1.0e-6, r
    assert not r["accepted"], "the nodes came back with zero displacement"
    assert "a.VECs.3.1" in H.between(text, "lost")


def deck_a_record_that_may_be_missing(ops, tmp):
    """Quads of LadrunoSANISAND. Its second record was added later (WP-301), so a restore goes on without it: nobody but the
    file itself can say that the end is gone. In save 2 the last record has not the largest tag: element 1 came last."""
    def quad(e):
        for k, (x, y) in enumerate(((0, 0), (1, 0), (1, 1), (0, 1))):
            ops.node(10 * e + k, 2.0 * e + x, float(y))
            ops.fix(10 * e + k, 1, 1)
        ops.element("quad", e, *(10 * e + k for k in range(4)), 1.0, "PlaneStrain", 1)

    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("LadrunoSANISAND", 1, 264.32, 0.3129, 0.6944, 1.3309, 0.71, 0.027, 0.83, 0.45, 101.0, 0.005,
                   1.3, 0.968, 3.5, 0.05, 5.75, 12.5, 1100.0, 2.0)
    quad(2)
    quad(3)
    (tmp / "good").mkdir()
    ops.database("File", str(tmp / "good" / "a"))
    ops.save(1)
    quad(1)
    ops.save(2)
    ops.wipe()
    record = {f: 4 + 8 * int(f.split(".")[-2]) for f in _files(tmp / "good") if ".VECs." in f}
    points = {n: [f for f in record if f.endswith(".%d" % n) and (tmp / "good" / f).stat().st_size == 4 + 4 * q * record[f]]
              for n, q in ((1, 2), (2, 3))}
    out = {}
    for tag, how in ((1, "the last record"), (2, "one byte")):
        for name in points[tag]:                           # the files with one record for each material point
            case = tmp / (name + how[:3])
            shutil.copytree(tmp / "good", case)
            _cut(case / name, how)
            H.mark(name)
            H.fresh(ops, case / "a")
            out[name] = H.ok(ops.restore, tag)
            ops.wipe()
            (case / name).unlink()
            H.mark(name + ", without it")
            H.fresh(ops, case / "a")
            out[name + ", without it"] = H.ok(ops.restore, tag)
    H.mark("end")
    return out


def test_a_record_that_may_be_missing_and_a_file_that_is_cut(tmp_path):
    r, text = _child("a_record_that_may_be_missing", tmp_path)
    free = [name for name in r if name.endswith(", without it") and r[name]]
    assert sorted(name[-len("1, without it"):][0] for name in free) == ["1", "2"], \
        "one file in each save may be missing (a database of before WP-301 has none): %s" % r
    for name in r:
        if not name.endswith(", without it"):
            assert not r[name], "%s: accepted without its end" % name
            assert name in H.between(text, name)


def deck_two_saves(ops, tmp):
    _bars(ops)
    ops.uniaxialMaterial("Elastic", 2, 10.0)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    ops.element("Truss", 2, 1, 2, 1.0, 2)
    ops.save(2)


def deck_last_tag(ops, tmp, size):
    """`a.IDs.1.0` holds the last tag that was given, for all the saves, and nothing of a state."""
    deck_two_saves(ops, tmp)
    ops.database("File", str(tmp / "other"))               # lets the file go
    f = tmp / "a.IDs.1.0"
    data, out = f.read_bytes(), {}
    f.write_bytes(data[:size])
    for tag in (1, 2):
        for way in ("in a new process", "in place"):
            if way != "in place":
                H.fresh(ops, tmp / "a")
            name = "%d, %s" % (tag, way)
            H.mark(name)
            out[name] = _stiffness(ops) if H.ok(ops.restore, tag) else "refused"
    H.mark("end")
    return [len(data), out]


@pytest.mark.parametrize("size", [0, 5, 11])
def test_a_cut_file_of_the_last_tag(size, tmp_path):
    """Every number was refused, for a file that a restore can do without: the saves are right when it is gone."""
    (whole, r), text = _child("last_tag", tmp_path, size=size)
    assert whole == 12, "the file has another length: cut it at another place"
    for name in r:
        assert r[name] != "refused", "save %s:\n%s" % (name, H.between(text, name))
        assert r[name] == pytest.approx({"1": 1.0, "2": 11.0}[name[0]], rel=1.0e-9), name


def deck_tag_of_another_save(ops, tmp, size):
    """The file of the last tag is lost, and the first of two saves is the one that is restored and goes on."""
    H.fresh(ops, tmp / "other")
    f = tmp / "a.IDs.1.0"
    if size < 0:
        f.unlink()
    else:
        f.write_bytes(f.read_bytes()[:size])
    H.fresh(ops, tmp / "a")
    ops.restore(1)
    ops.uniaxialMaterial("Elastic", 3, 100.0)
    ops.element("Truss", 2, 1, 3, 1.0, 3)                  # between the held nodes; the bar 2 of save 2 holds node 2
    ops.save(3)
    out = {}
    for way in ("in place", "in a new process"):
        for tag in (2, 3, 1):
            if way != "in place":
                H.fresh(ops, tmp / "a")
            H.mark("%d, %s" % (tag, way))
            out["%d, %s" % (tag, way)] = [_stiffness(ops), [ops.eleNodes(e) for e in ops.getEleTags()]] \
                if H.ok(ops.restore, tag) else "refused"
    return out


@pytest.mark.parametrize("size", [99, -1, 0, 5, 11], ids=["whole", "gone", "0", "5", "11"])
def test_a_tag_of_a_save_that_was_not_restored(size, tmp_path):
    """The tags of the restored save are not all that are in use: the new bar got the one of the bar of save 2, and
    `restore 2` took it for that one, without a message."""
    want = {1: [1.0, [[1, 2]]], 2: [11.0, [[1, 2], [1, 2]]], 3: [1.0, [[1, 2], [1, 3]]]}
    _child("two_saves", tmp_path)
    r, _ = _child("tag_of_another_save", tmp_path, size=size)
    for name, got in r.items():
        k, nodes = want[int(name[0])]
        assert got == [pytest.approx(k, rel=1.0e-9), nodes], "save %s: %s for %s" % (name, got, [k, nodes])


# --------------------------------------------------------------------------- #
#  The mark of a save                                                         #
# --------------------------------------------------------------------------- #

def deck_marks(ops, tmp):
    (tmp / "good").mkdir()
    _saved_block(ops, tmp / "good" / "a")
    ops.wipe()
    out = {"marks": {f: (tmp / "good" / f).read_text() for f in os.listdir(tmp / "good") if ".save." in f}}
    for k, (name, word) in enumerate((("whole", None), ("unfinished", b"unfinished\n"), ("cut", b"finished  "),
                                      ("empty", b""), ("lost", 0))):
        case = tmp / ("case%d" % k)
        shutil.copytree(tmp / "good", case)
        if word == 0:
            (case / "a.save.1").unlink(missing_ok=True)
        elif word is not None:
            (case / "a.save.1").write_bytes(word)
        _bars(ops)                                         # another model: a refusal must leave it alone
        ops.setTime(0.25)
        ops.database("File", str(case / "a"))
        H.mark(name)
        out[name] = [H.ok(ops.restore, 1), len(ops.getNodeTags()), round(ops.getTime(), 9)]
    H.mark("end")
    return out


def test_the_mark_of_a_save(tmp_path):
    r, text = _child("marks", tmp_path)
    assert list(r["marks"]) == ["a.save.1"] and r["marks"]["a.save.1"].split() == ["finished"], r["marks"]
    assert r["whole"] == [True, 16, 0.2]
    for name in ("unfinished", "cut", "empty"):
        assert r[name] == [False, 3, 0.25], "%s: %s. Accepted, or the live model was touched" % (name, r[name])
        assert H.lines(H.between(text, name), "ERROR", "a.save.1", "save 1"), H.between(text, name)
    # a lost mark takes the protection away, so it is said; a save of an older build has none and gives no such line
    assert r["lost"] == [True, 16, 0.2]
    assert len(H.lines(H.between(text, "lost"), "WARNING", "a.save.1")) == 1, H.between(text, "lost")
    assert not H.lines(H.between(text, "whole"), "a.save.1")


# ci-coverage: portable -- a write that fails is made with a locked range on Windows and with RLIMIT_FSIZE elsewhere; this
# one test needs a file that can be made and not written, which only RLIMIT_FSIZE gives, so it runs on Linux alone
@pytest.mark.skipif(os.name == "nt", reason="needs a file that can be made and not written: RLIMIT_FSIZE, POSIX only")
def test_a_mark_that_cannot_be_written_leaves_the_old_save_alone(tmp_path):
    """A full disk at the first byte: an empty mark beside a good save of an older build would refuse it."""
    r, _ = _child("no_room_for_the_mark", tmp_path)
    assert r["saved"] is False and r["new files"] == [] and r["untouched"], r
    assert r["K"] == pytest.approx(11.0, rel=1.0e-9)


def deck_no_room_for_the_mark(ops, tmp):
    import resource
    _old(tmp, "fe")
    H.fresh(ops, tmp / "fe")
    ops.restore(9)
    before = _bytes(tmp)
    soft, hard = resource.getrlimit(resource.RLIMIT_FSIZE)
    resource.setrlimit(resource.RLIMIT_FSIZE, (0, hard))
    saved = H.ok(ops.save, 9)
    resource.setrlimit(resource.RLIMIT_FSIZE, (soft, hard))
    after = _bytes(tmp)
    H.fresh(ops, tmp / "fe")
    ops.restore(9)
    return {"saved": saved, "new files": sorted(set(after) - set(before)), "K": _stiffness(ops),
            "untouched": all(after[f] == before[f] for f in before)}


# --------------------------------------------------------------------------- #
#  A save that fails, is refused or is killed                                 #
# --------------------------------------------------------------------------- #

class _NoRoom:
    """No byte can be written into `path` behind its first 4: a stand-in for a full disk.

    Windows: another handle locks the range. POSIX: the process may not make a file longer than `path` minus one
    byte, so `path` and every longer file fail."""

    def __init__(self, path, size):
        self.path, self.size = path, size

    def __enter__(self):
        if os.name == "nt":
            import msvcrt
            self.path.write_bytes(struct.pack("<i", 0))
            self.file = open(self.path, "r+b")
            self.file.seek(4)
            msvcrt.locking(self.file.fileno(), msvcrt.LK_NBLCK, 1 << 20)
        else:
            import resource
            self.old = resource.getrlimit(resource.RLIMIT_FSIZE)
            resource.setrlimit(resource.RLIMIT_FSIZE, (self.size - 1, self.old[1]))

    def __exit__(self, *_):
        if os.name == "nt":
            import msvcrt
            self.file.seek(4)
            msvcrt.locking(self.file.fileno(), msvcrt.LK_UNLCK, 1 << 20)
            self.file.close()
        else:
            import resource
            resource.setrlimit(resource.RLIMIT_FSIZE, self.old)


NO_ROOM = ["VECs.2", "VECs.7", "MATs.4", "IDs.12", "IDs.19"]


def deck_no_room(ops, tmp):
    want, out = _saved_block(ops, tmp / "a"), {}
    for k, name in enumerate(NO_ROOM):
        tag = 10 + k
        H.mark(name)
        with _NoRoom(tmp / ("a.%s.%d" % (name, tag)), (tmp / ("a.%s.1" % name)).stat().st_size):
            saved = H.ok(ops.save, tag)
        H.mark(name + ", restore")
        H.fresh(ops, tmp / "a")
        restored = H.ok(ops.restore, tag)
        H.fresh(ops, tmp / "a")
        ops.restore(1)                                     # the other number is whole, and the run goes on from it
        again = H.ok(ops.save, tag)
        H.fresh(ops, tmp / "a")
        out[name] = [saved, restored, again and H.ok(ops.restore, tag) and H.off(_block_end(ops), want) <= 1.0e-10]
    H.mark("end")
    return out


def test_a_save_that_cannot_be_written_fails(tmp_path):
    r, text = _child("no_room", tmp_path)
    for k, name in enumerate(NO_ROOM):
        saved, restored, again = r[name]
        assert not saved, "%s: `save` says that it wrote a file that it could not write" % name
        assert re.search(r"could not write file \S*a\.\S+\.%d\b" % (10 + k), H.between(text, name)), \
            H.between(text, name)
        assert not restored, "%s: a part of a save is accepted" % name
        assert again, "%s: the number cannot be used again" % name


def _steel(ops, refused):
    """Two quads in plane stress under a load. `refused`: and a third one of a material that no database takes."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for n in range(6):
        ops.node(n + 1, float(n % 3), float(n // 3))
        ops.mass(n + 1, 1.0, 1.0)
    ops.fix(1, 1, 1)
    ops.fix(4, 1, 1)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e3, 0.3)
    ops.element("quad", 1, 1, 2, 5, 4, 1.0, "PlaneStress", 1)
    ops.element("quad", 2, 2, 3, 6, 5, 1.0, "PlaneStress", 1)
    if refused:
        ops.nDMaterial("UVCplanestress", 2, 1.0e3, 0.3, 50.0, 10.0, 5.0, 0.0, 1.0, 1, 100.0, 10.0)
        ops.element("quad", 3, 2, 3, 6, 5, 0.1, "PlaneStress", 2)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(3, 0.0, 1.0)
    _analysis(ops, "Newmark", 0.5, 0.25)


def _steel_state(ops):
    return [u for n in (2, 3, 5, 6) for u in (*ops.nodeDisp(n), *ops.nodeVel(n))]


REFUSED_AT, GOOD_EVERY = 5, 10


def deck_steel(ops, tmp, step, good=0, db="a", tag=4):
    """The run whose save is refused after most of its records are written, the run that saves the same number, the
    reader, and the run without a save. The first two are processes of their own: their records get the same tags."""
    path = str(tmp / db)
    if step == "refused":
        _steel(ops, True)
        ops.database("File", path)
        _steps(ops, REFUSED_AT, 0.01)
        if H.ok(ops.save, tag):
            raise RuntimeError("the save with UVCplanestress was not refused: the deck shows nothing")
        return _steel_state(ops)
    if step == "good":
        _steel(ops, False)
        ops.database("File", path)
        for _ in range(good):
            _steps(ops, GOOD_EVERY, 0.01)
            ops.save(tag)
        return _steel_state(ops)
    if step == "straight":
        _steel(ops, False)
        _steps(ops, good, 0.01)
        return _steel_state(ops)
    H.fresh(ops, path)
    H.mark("restore")
    restored = H.ok(ops.restore, tag)
    H.mark("end")
    got = _steel_state(ops) if restored else None
    if restored:                                           # a new save makes the number whole, in every build
        ops.save(tag)
        H.fresh(ops, path)
        H.mark("a new save")
        ops.restore(tag)
        H.mark("a new save, end")
        assert _steel_state(ops) == got
    return got


@pytest.mark.parametrize("good, tag", [(1, 4), (2, 4), (3, 4), (1, 1)])
def test_a_good_save_after_a_refused_one_with_the_same_number(good, tag, tmp_path):
    """#1577. The good save put its records behind the ones of the refused save, and the reader takes the first. The
    second good save went over the first copy: two and three were right before. Number 1 was refused: the lists of the
    two models were in the same file, for their stamp is 1 too."""
    _child("steel", tmp_path, step="refused", tag=tag)
    want, _ = _child("steel", tmp_path, step="good", good=good, tag=tag)
    got, text = _child("steel", tmp_path, step="read", tag=tag)
    assert got is not None, "the good save cannot be read"
    assert got == want
    assert not H.lines(H.between(text, "restore"), "WARNING"), H.between(text, "restore")


# A kill cannot be placed exactly, so there are several, each a little later in the save.
MANY = 6000
WAITS = (0.0, 0.004, 0.012, 0.03)


def _many(ops, value):
    for n in range(1, MANY + 1):
        ops.setNodeDisp(n, 1, value, "-commit")
        ops.setNodeVel(n, 1, 10.0 * value, "-commit")


def _values(ops):
    """Every displacement and velocity that some node has. One of each: one state."""
    return [sorted({round(get(n, 1), 9) for n in range(1, MANY + 1)}) for get in (ops.nodeDisp, ops.nodeVel)]


def deck_kill_writer(ops, tmp, over):
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    for n in range(1, MANY + 1):
        ops.node(n, float(n))
        ops.mass(n, 1.0)
    ops.database("File", str(tmp / "a"))
    _many(ops, 1.0)
    ops.save(1)
    _many(ops, 2.0)
    if over:
        ops.save(2)
        _many(ops, 3.0)
    H.mark("saving")
    ops.save(2)
    H.mark("saved")


def deck_kill_reader(ops, tmp):
    def back(tag):
        H.fresh(ops, tmp / "a", 1, 1)
        return _values(ops) if H.ok(ops.restore, tag) else "refused"
    out = {"2": back(2), "1": back(1)}
    _many(ops, 4.0)
    ops.save(2)
    out["2 again"] = back(2)
    return out


def _kill_in_save(tmp, over, wait):
    """Start the writer and kill it `wait` seconds after its save 2 began. False: it had ended before."""
    script = ("import sys; sys.path.insert(0, %r); import ladruno_restore_harness as H; H._main(sys.argv[1:])"
              % str(TESTS))
    p = subprocess.Popen([sys.executable, "-u", "-c", script, ME, "kill_writer", '{"over": %d}' % over, str(tmp)],
                         stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, cwd=str(tmp),
                         encoding="utf-8", errors="replace")
    try:
        for line in p.stdout:
            if line.startswith("@@ saving"):
                break
        else:
            raise AssertionError("the writer ended early")
        word, end = tmp / "a.save.2", time.time() + 0.05           # a build without the mark: 0.05 s after the start
        while time.time() < end and p.poll() is None:
            try:
                if word.read_bytes().startswith(b"unfinished"):
                    break
            except OSError:
                pass
        time.sleep(wait)
    finally:
        p.kill()
        rest, _ = p.communicate()
    return "@@ saved" not in rest


@pytest.mark.parametrize("over", [0, 1], ids=["the first save", "over a good save"])
def test_a_save_that_is_killed(over, tmp_path):
    refused = 0
    for k, wait in enumerate(WAITS):
        tmp = tmp_path / str(k)
        tmp.mkdir()
        if not _kill_in_save(tmp, over, wait):
            continue
        r, _ = _child("kill_reader", tmp)
        new = 3.0 if over else 2.0
        assert r["2"] in ("refused", [[new], [10.0 * new]]), "killed %g s into the save: %s" % (wait, r["2"])
        assert r["1"] == [[1.0], [10.0]], "the other save: %s" % r["1"]
        assert r["2 again"] == [[4.0], [40.0]], "saved again after the kill: %s" % r["2 again"]
        refused += r["2"] == "refused"
    assert refused > 0, "no kill came inside a save, or a part of a save was accepted each time"


# --------------------------------------------------------------------------- #
#  Numbers and databases                                                      #
# --------------------------------------------------------------------------- #

def deck_missing_number(ops, tmp):
    _bars(ops)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    ops.setTime(0.5)
    before = sorted(os.listdir(tmp))
    H.mark("missing")
    accepted = H.ok(ops.restore, 7)
    H.mark("end")
    out = {"accepted": accepted, "new files": sorted(set(os.listdir(tmp)) - set(before)), "time": ops.getTime(),
           "nodes": ops.getNodeTags(), "K": _stiffness(ops)}
    ops.restore(1)
    return {**out, "K of 1": _stiffness(ops)}


def test_a_number_that_was_never_saved(tmp_path):
    r, text = _child("missing_number", tmp_path)
    assert not r["accepted"]
    assert r["new files"] == [], "a refused `restore` left files behind"
    assert (r["time"], r["nodes"], r["K"], r["K of 1"]) == (0.5, [1, 2, 3], 1.0, 1.0)
    assert re.search(r"\b7\b", H.between(text, "missing"))


def deck_numbers(ops, tmp):
    """Save 0; one number twice, the second time with a smaller model; two databases in turns."""
    out = {}
    _bars(ops)
    ops.uniaxialMaterial("Elastic", 2, 10.0)
    ops.element("Truss", 2, 1, 2, 1.0, 2)
    ops.database("File", str(tmp / "a"))
    ops.save(0)
    ops.save(5)
    ops.remove("element", 2)
    ops.save(5)
    ops.save(6)
    ops.element("Truss", 3, 2, 3, 100.0, 1)
    ops.database("File", str(tmp / "b"))
    ops.save(5)
    for db, tag in (("a", 0), ("a", 5), ("b", 5), ("a", 6), ("b", 5), ("a", 0), ("a", 0)):
        H.fresh(ops, tmp / db) if db == "b" else ops.database("File", str(tmp / db))
        ops.restore(tag)
        out.setdefault("%s%d" % (db, tag), []).append(_stiffness(ops))
    return out


def test_save_0_a_number_twice_and_two_databases(tmp_path):
    r, _ = _child("numbers", tmp_path)
    want = {"a0": 11.0, "a5": 1.0, "a6": 1.0, "b5": 101.0}
    assert set(r) == set(want)
    for k in want:
        assert r[k] == pytest.approx([want[k]] * len(r[k]), rel=1.0e-9), k


def deck_path_series(ops, tmp, how):
    """A Path series went only with its first save: the others needed the files of that one."""
    _bars(ops)
    ops.remove("loadPattern", 1)
    ops.timeSeries("Path", 2, "-dt", 1.0, "-values", 0.0, 1.0, 4.0, 9.0)
    ops.pattern("Plain", 2, 2)
    ops.load(2, 1.0, 0.0)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    if how == "second database":
        ops.database("File", str(tmp / "b"))
    ops.save(2)
    H.fresh(ops, tmp / "other")
    if how == "files of the first save lost":
        for f in os.listdir(tmp):
            if re.match(r"a\..*\.1$", f):
                (tmp / f).unlink()
    H.fresh(ops, tmp / ("b" if how == "second database" else "a"))
    if not H.ok(ops.restore, 2):
        return {"u": "refused"}
    _analysis(ops, "LoadControl", 1.0)
    ops.setTime(1.0)
    _steps(ops, 1)
    return {"u": ops.nodeDisp(2, 1)}


@pytest.mark.parametrize("how", ["second database", "files of the first save lost"])
def test_every_save_has_its_path_series(how, tmp_path):
    r, _ = _child("path_series", tmp_path, how=how)
    assert r["u"] == pytest.approx(4.0, rel=1.0e-9)                    # the series at 2, on a spring of 1


@pytest.mark.parametrize("name", ["with a blank", "\u00d1and\u00fa"], ids=["blank", "accents"])
def test_a_database_with_such_a_name(name, tmp_path):
    r, _ = _child("name", tmp_path, name=name)
    assert r == {"saved": True, "K": pytest.approx(1.0), "again": True}


def deck_name(ops, tmp, name):
    _bars(ops)
    ops.database("File", str(tmp / name))
    saved = H.ok(ops.save, 1)
    H.fresh(ops, tmp / name)
    ops.restore(1)
    return {"saved": saved, "K": _stiffness(ops), "again": H.ok(ops.save, 1)}


# --------------------------------------------------------------------------- #
#  #1541: a material that was not received whole                               #
# --------------------------------------------------------------------------- #

BACKBONE = {2: (300.0, 0.0015, 330.0, 0.02), 3: (300.0, 0.0015, 330.0, 0.02, 340.0, 0.1)}
#: points of the backbone; pinchX, pinchY, damfc1, damfc2, beta
HYSTERETIC = {"three points, damage of the energy": (3, (1.0, 1.0, 0.0, 0.5, 0.0)),
              "two points, damage of the energy": (2, (1.0, 1.0, 0.0, 0.5, 0.0)),
              "damage of the ductility": (3, (1.0, 1.0, 0.05, 0.0, 0.0)),
              "no damage": (3, (0.8, 0.5, 0.0, 0.0, 0.4))}
CYCLES = {"reloads": ((0.004, -0.008), (0.007, -0.012, 0.020)), "far out": ((0.03, -0.05, 0.045), (0.03, -0.09, 0.09))}


def _bar_in_cycles(ops, material, n=1):
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 1.0)
    ops.fix(1, 1)
    material()
    for e in range(1, n + 1):
        ops.element("corotTruss", e, 1, 2, 1.0, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0)


def _cycles(ops, way):
    """The load of every step, eight to each turn."""
    out = []
    for du in way:
        _analysis(ops, "LoadControl", 1.0)
        ops.integrator("DisplacementControl", 2, 1, du / 8)
        for _ in range(8):
            _steps(ops, 1)
            out.append(ops.getTime())
    return out


def deck_hysteretic(ops, tmp, name, cycles, step):
    """The loads after `save 1`. The bar of a new model lies where other materials were."""
    points, rest = HYSTERETIC[name]

    def hysteretic(tag=1, scale=1.0):
        side = [x * (1.0 if k % 2 else scale) for k, x in enumerate(BACKBONE[points])]
        ops.uniaxialMaterial("Hysteretic", tag, *side, *(-x for x in side), *rest)

    before, after = CYCLES[cycles]
    if step == "restore":
        H.fresh(ops, tmp / "a", 1, 1)
        ops.restore(1)
        return {"in a new process": _cycles(ops, after)}
    _bar_in_cycles(ops, hysteretic)
    _cycles(ops, before)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    out = {"right": _cycles(ops, after)}
    ops.restore(1)
    out["in place"] = _cycles(ops, after)
    for scale in (3.0, 1.0e-3):
        ops.wipe()
        ops.model("basic", "-ndm", 1, "-ndf", 1)
        for tag in range(1, 61):
            hysteretic(tag, scale)
        H.fresh(ops, tmp / "a", 1, 1)
        ops.restore(1)
        out["after others, %g" % scale] = _cycles(ops, after)
    return out


def _wrong_loads(r):
    right = r.pop("right")
    assert max(right) > 5.0 and min(right) < -5.0, "the bar does not go to and fro: the deck shows nothing"
    wrong = [way for way in r if r[way] != pytest.approx(right, rel=1.0e-9, abs=1.0e-9)]
    assert not wrong, "%s: the first loads are %s for %s" % (wrong, r[wrong[0]][:10], right[:10])


@pytest.mark.parametrize("cycles", list(CYCLES))
@pytest.mark.parametrize("name", list(HYSTERETIC))
def test_the_energy_of_a_hysteretic_material(name, cycles, tmp_path):
    """A `Hysteretic` that was received did not have the energy under its backbone, by which it divides the one it has
    dissipated: the damage was what the memory held, and with a 0 there also a material without damage went wrong."""
    r, _ = _child("hysteretic", tmp_path, name=name, cycles=cycles, step="save")
    r.update(_child("hysteretic", tmp_path, name=name, cycles=cycles, step="restore")[0])
    _wrong_loads(r)


def deck_hysteretic_sm(ops, tmp, more, cycles):
    def material(*rest):
        side = BACKBONE[3]
        ops.uniaxialMaterial("HystereticSM", 1, "-posEnv", *side, "-negEnv", *(-x for x in side), "-pinch", 0.8, 0.5, *rest)

    before, after = CYCLES[cycles]
    _bar_in_cycles(ops, lambda: material(*more))
    _cycles(ops, before)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    out = {"right": _cycles(ops, after)}
    ops.restore(1)
    out["in place"] = _cycles(ops, after)
    _bar_in_cycles(ops, lambda: material("-damage", 0.2, 0.2, "-degEnv", 0.5, 0.5), 60)
    _cycles(ops, (0.03, -0.05, 0.045, -0.06))              # their peaks of damage stay in the memory
    H.fresh(ops, tmp / "a", 1, 1)
    ops.restore(1)
    out["after damaged ones"] = _cycles(ops, after)
    return out


@pytest.mark.parametrize("cycles", list(CYCLES))
@pytest.mark.parametrize("more", [(), ("-beta", 0.4), ("-rotY", 0.001)], ids=["plain", "beta", "rotY"])
def test_a_hysteretic_sm_material_without_damage(more, cycles, tmp_path):
    """It took the size of the damage from the memory. (With `-damage` its peak is not in the record: a known limit.)"""
    _wrong_loads(_child("hysteretic_sm", tmp_path, more=more, cycles=cycles)[0])


def deck_hysteretic_sm_before_damage(ops, tmp, damfc1):
    """Saved while the bar is elastic: there is no damage yet, so the record has all that a new bar needs."""
    side = BACKBONE[3]
    options = ("-pinch", 0.8, 0.5, "-damage", damfc1, 0.1, "-degEnv", 0.2, 0.2, "-rotY", 0.001)

    def bars(n):
        _bar_in_cycles(ops, lambda: ops.uniaxialMaterial("HystereticSM", 1, "-posEnv", *side, "-negEnv", *(-x for x in side),
                                                         *options), n)

    after = (0.004, -0.008, 0.012, -0.018, 0.02)
    bars(20)                                               # more than one: which memory a new bar gets is chance
    _cycles(ops, (0.0005, -0.0005))
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    out = {"right": _cycles(ops, after)}
    for before in ((), (0.02, -0.03)):                     # bars without and with damage leave their numbers in the memory
        bars(60)
        _cycles(ops, before)
        H.fresh(ops, tmp / "a", 1, 1)
        ops.restore(1)
        out["after bars that went to %s" % (before,)] = _cycles(ops, after)
    return out


@pytest.mark.parametrize("damfc1", [0.02, -0.02], ids=["one side", "both sides"])
def test_a_hysteretic_sm_material_that_was_saved_before_its_damage(damfc1, tmp_path):
    _wrong_loads(_child("hysteretic_sm_before_damage", tmp_path, damfc1=damfc1)[0])


# --------------------------------------------------------------------------- #
#  #1541: the lists of one save and the changes of another                    #
# --------------------------------------------------------------------------- #

def deck_lists(ops, tmp, change):
    """Save 1; a second bar; save 2; back to 1 and another change; save 3. Then each save, first the one whose stamp
    the last save had taken."""
    db, out = tmp / "a", {}
    _bars(ops)
    ops.uniaxialMaterial("Elastic", 2, 10.0)
    ops.database("File", str(db))
    ops.save(1)
    ops.element("Truss", 2, 1, 2, 1.0, 2)                              # save 2: 1 + 10
    ops.save(2)
    ops.restore(1)
    if change == "less":                                               # the script of the issue
        ops.node(4, 2.0, 0.0)
        ops.remove("node", 4)
    elif change == "more":
        ops.node(4, 2.0, 0.0)
        ops.fix(4, 1, 1)
        ops.element("Truss", 3, 2, 4, 100.0, 1)
    elif change == "same tags":                                        # element 2 is another bar now
        ops.element("Truss", 2, 2, 3, 100.0, 1)
    ops.save(3)
    for how in ("in this process", "in a new one"):
        for tag in (2, 1, 3, 2, 1, 3):
            if how == "in a new one":
                H.fresh(ops, db)
            out.setdefault(str(tag), []).append(_stiffness(ops) if H.ok(ops.restore, tag) else "refused")
    return out


@pytest.mark.parametrize("change", ["less", "more", "same tags"])
def test_a_save_after_going_back_leaves_the_others_alone(change, tmp_path):
    r, _ = _child("lists", tmp_path, change=change)
    want = {"1": 1.0, "2": 11.0, "3": {"less": 1.0, "more": 101.0, "same tags": 101.0}[change]}
    for tag in want:
        assert "refused" not in r[tag], "save %s: %s" % (tag, r[tag])
        assert r[tag] == pytest.approx([want[tag]] * len(r[tag]), rel=1.0e-9), "save %s" % tag


def deck_loads(ops, tmp):
    """The same with the loads of a pattern, which has a stamp of its own. Three springs of 1 in a row."""
    db, out = tmp / "a", {}
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.uniaxialMaterial("Elastic", 1, 1.0)
    for n in range(1, 5):
        ops.node(n, float(n), 0.0)
        ops.fix(n, int(n == 1), 1)
        if n > 1:
            ops.element("Truss", n, n - 1, n, 1.0, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0, 0.0)
    ops.database("File", str(db))
    ops.save(1)
    ops.load(3, 10.0, 0.0)
    ops.save(2)
    ops.restore(1)
    ops.load(4, 100.0, 0.0)
    ops.save(3)
    for how in ("in this process", "in a new one"):
        for tag in (1, 2, 3):
            if how == "in a new one":
                H.fresh(ops, db)
            if not H.ok(ops.restore, tag):
                out.setdefault(str(tag), []).append("refused")
                continue
            _analysis(ops, "LoadControl", 1.0)
            ops.setTime(0.0)
            _steps(ops, 1)
            out.setdefault(str(tag), []).append([round(ops.nodeDisp(n, 1), 9) for n in (2, 3, 4)])
    return out


def test_the_loads_of_a_pattern_after_going_back(tmp_path):
    r, _ = _child("loads", tmp_path)
    assert r == {"1": [[1.0, 1.0, 1.0]] * 2, "2": [[11.0, 21.0, 21.0]] * 2, "3": [[101.0, 201.0, 301.0]] * 2}


def deck_a_held_node(ops, tmp):
    """`sp` in the pattern, save 3, a node more, restore 3: refused, its list was under another number."""
    _bars(ops)
    ops.sp(3, 1, 0.5)
    ops.database("File", str(tmp / "a"))
    ops.save(3)
    ops.node(50, 9.0, 9.0)
    restored = H.ok(ops.restore, 3)
    return {"restored": restored, "nodes": ops.getNodeTags()}


def test_a_held_node_in_a_pattern_and_a_change_after_the_save(tmp_path):
    r, _ = _child("a_held_node", tmp_path)
    assert r == {"restored": True, "nodes": [1, 2, 3]}


def deck_mixed_pattern(ops, tmp):
    """The script of #1544: a load and an `sp` in one pattern, against one pattern for each."""
    out = {}
    for name in ("one pattern", "two patterns"):
        db = tmp / name.replace(" ", "_")
        ops.wipe()
        ops.model("basic", "-ndm", 1, "-ndf", 1)
        ops.uniaxialMaterial("Elastic", 1, 100.0)
        for n in (1, 2, 3):
            ops.node(n, float(n - 1))
        ops.fix(1, 1)
        ops.element("Truss", 1, 1, 2, 1.0, 1)
        ops.element("Truss", 2, 2, 3, 1.0, 1)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.sp(3, 1, 0.1)
        if name == "two patterns":
            ops.pattern("Plain", 2, 1)
        ops.load(2, 1.0)
        ops.database("File", str(db))
        ops.save(1)
        H.fresh(ops, db, 1, 1)
        if H.ok(ops.restore, 1):
            _analysis(ops, "LoadControl", 1.0, handler="Transformation")
            _steps(ops, 1)
            out[name] = [ops.nodeDisp(n, 1) for n in (2, 3)]
    return out


def test_a_load_and_a_held_node_in_one_pattern(tmp_path):
    """#1544. The loads that came back raised the stamp of the pattern, and the list of the `sp` was asked for under it."""
    r, _ = _child("mixed_pattern", tmp_path)
    want = pytest.approx([0.055, 0.1], rel=1.0e-9)         # u2 = (0.1 + 1 / 100) / 2
    assert r == {"one pattern": want, "two patterns": want}


# --------------------------------------------------------------------------- #
#  Tags of the database, a part of a model, contact                           #
# --------------------------------------------------------------------------- #

def deck_tags(ops, tmp, how, step):
    """Nodes with four records each: one that got a tag of another one has its displacement, or cannot be read."""
    def nodes(first, last):
        for i in range(first, last + 1):
            ops.node(i, float(i), 0.0)
        for i in range(1, last + 1):
            ops.setNodeDisp(i, 1, 100.0 + i, "-commit")

    H.fresh(ops, tmp / "a")
    if step == "write":
        nodes(1, 20)
        ops.save(1)
        if how != "the files of one save were copied":
            nodes(21, 60)
            ops.save(2)
    elif step == "write again":                            # the same deck, stopped after its first save
        nodes(1, 20)
        ops.save(1)
    elif step == "go on":
        if how == "the files of one save were copied":     # those with its number: a.IDs.1.0 stays behind
            (tmp / "a.IDs.1.0").unlink()
        if how.startswith("the file of the last tag has"):
            (tmp / "a.IDs.1.0").write_bytes((tmp / "a.IDs.1.0").read_bytes()[:int(how.split()[7])])
        ops.restore(1 if how == "the files of one save were copied" else 2)
        nodes(len(ops.getNodeTags()) + 1, 100)
        ops.save(3)
    elif step == "read":
        if not H.ok(ops.restore, 3):
            return "refused"
        tags = ops.getNodeTags()
        return {"nodes": len(tags), "wrong": [i for i in tags if ops.nodeDisp(i, 1) != 100.0 + i]}


@pytest.mark.parametrize("how, steps", [
    ("the deck was started again", ("write", "write again", "go on")),
    ("the files of one save were copied", ("write", "go on")),
    *(("the file of the last tag has %d bytes of 12" % size, ("write", "go on")) for size in (0, 5, 11))])
def test_no_tag_is_given_twice(how, steps, tmp_path):
    """The largest tag is stored once in a database, by the last save of whatever process, so a process that restored
    a larger model gave tags that were in use. The save went well and could not be restored."""
    for step in steps:
        _child("tags", tmp_path, how=how, step=step)
    r, _ = _child("tags", tmp_path, how=how, step="read")
    assert r == {"nodes": 100, "wrong": []}


def deck_part(ops, tmp):
    """`restore 1` fails at the second pattern: what is in memory is a part of the model."""
    _bars(ops)
    ops.timeSeries("Path", 2, "-dt", 0.1, "-values", *[float(i) for i in range(30)])
    ops.pattern("Plain", 2, 2)
    ops.load(2, 5.0, 0.0)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    ops.database("File", str(tmp / "other"))
    lost = tmp / "a.VECs.30.1"
    data = lost.read_bytes()
    lost.unlink()
    H.fresh(ops, tmp / "a")
    out = {"restore": H.ok(ops.restore, 1)}
    before = sorted(os.listdir(tmp))
    H.mark("save of the part")
    out["save"] = H.ok(ops.save, 2)
    H.mark("end")
    out["new files"] = sorted(set(os.listdir(tmp)) - set(before))
    lost.write_bytes(data)
    out["restore, file back"] = H.ok(ops.restore, 1)       # whole again: it may be saved
    out["save of the whole"] = H.ok(ops.save, 3)
    ops.database("File", str(tmp / "other"))
    lost.unlink()
    H.fresh(ops, tmp / "a")
    H.ok(ops.restore, 1)
    _bars(ops)                                             # `wipe` and a new model
    ops.database("File", str(tmp / "a"))
    out["save after wipe"] = H.ok(ops.save, 4)
    return out


def test_a_part_of_a_model_is_not_saved(tmp_path):
    r, text = _child("part", tmp_path)
    assert not r["restore"]
    assert not r["save"], "the part that a refused `restore` left was saved as if it were the model"
    assert r["new files"] == []
    said = H.between(text, "save of the part")
    assert H.lines(said, "ERROR") and re.search(r"\bsave [12]\b", said), said
    assert r["restore, file back"] and r["save of the whole"] and r["save after wipe"], r


def deck_part_of_the_present_state(ops, tmp, how):
    """`restore` of the number that was just saved. The analysis has nothing to learn from it; the model can lose its loads."""
    _bars(ops)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    ops.save(2)
    lists, whole = tmp / "a.IDs.2.1", tmp / "a.IDs.19.2"
    if how in ("half way", "half way, then refused"):
        lists.write_bytes(lists.read_bytes()[:-12])        # the last record: the nodal loads of the pattern
    elif how == "a file is cut":
        whole.write_bytes(whole.read_bytes()[:-8])         # the first file that a restore reads
    elif how == "not finished":
        (tmp / "a.save.2").write_bytes(b"unfinished\n")
    number = {"half way": 1, "never saved": 7}.get(how, 2)
    if how == "half way, then refused":
        H.ok(ops.restore, 1)
        number = 7
    H.mark("restore")
    out = {"restore": H.ok(ops.restore, number)}
    H.mark("end")
    out["save"] = H.ok(ops.save, 3)
    _analysis(ops, "LoadControl", 1.0)
    _steps(ops, 1)
    return {**out, "u": ops.nodeDisp(2, 1)}


@pytest.mark.parametrize("how, part, says", [
    ("half way", True, True), ("half way, then refused", True, False),
    ("never saved", False, False), ("not finished", False, False), ("a file is cut", False, False)])
def test_a_restore_of_the_present_state_that_fails(how, part, says, tmp_path):
    """Half way: the load is gone and the next step runs, so the message has to say it. Refused before it begins: nothing has changed."""
    r, text = _child("part_of_the_present_state", tmp_path, how=how)
    assert not r["restore"]
    assert r["u"] == pytest.approx(0.0 if part else 1.0, abs=1.0e-12), "the deck is not the one that it says"
    assert r["save"] is not part
    said = H.lines(H.between(text, "restore"), "ERROR restore", "part of the save")
    assert len(said) == says, H.between(text, "restore")


def deck_contact(ops, tmp, when):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.node(1, 0.0, 1.05)
    ops.node(2, 0.0, 0.05)
    ops.fix(1, 1, 1)
    ops.fix(2, 1, 0)
    ops.uniaxialMaterial("Elastic", 1, 10.0)
    ops.element("Truss", 1, 1, 2, 1.0, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, -1.0)

    def contact():
        ops.contactSurface(1, "-slave", 2)
        ops.contactPlane(1, 1, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0e6)

    if when == "before the save":
        contact()
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    if when == "after the save":
        contact()
    H.mark("restore")
    ops.restore(1)
    H.mark("end")


@pytest.mark.parametrize("when", ["after the save", "before the save", "never"])
def test_a_contact_that_the_save_does_not_have(when, tmp_path):
    """It stays after `restore`, and the run is another one than after a restore in a new process: say so."""
    _, text = _child("contact", tmp_path, when=when)
    said = H.lines(H.between(text, "restore"), "WARNING", "contact definitions")
    assert len(said) == (1 if when == "after the save" else 0), H.between(text, "restore")


# --------------------------------------------------------------------------- #
#  Databases of older builds                                                  #
# --------------------------------------------------------------------------- #

def _old(tmp, name):
    for f in os.listdir(OLD_DB):
        if f.startswith(name + "."):
            shutil.copy(OLD_DB / f, tmp / f)


def write_parameters(folder):
    """The `par` files: save 9 was made with two Parameters of elements alive, save 8 with two of a pattern."""
    from _testbed import ops
    _bars(ops)
    ops.uniaxialMaterial("Elastic", 2, 10.0)
    ops.element("Truss", 2, 1, 2, 1.0, 2)
    ops.database("File", str(Path(folder).resolve() / "par"))
    for tag, what in ((9, (("element", 1, "E"), ("element", 2, "E"))), (8, (("loadPattern", 1, "loadAtNode", 2, 1),) * 2)):
        for k in (0, 1):
            ops.parameter(3 + k, *what[k])
        ops.save(tag)
        for k in (0, 1):
            ops.remove("parameter", 3 + k)
    ops.wipe()


def write_fixture(folder):
    """data/wp1505_old_db, without its `mpm` files: only a build without this repair can write it. See its README."""
    from _testbed import ops
    folder = Path(folder).resolve()
    _bars(ops)                                             # save 9; its lists are in *.1, the stamp of the Domain
    ops.uniaxialMaterial("Elastic", 2, 10.0)
    ops.element("Truss", 2, 1, 2, 1.0, 2)
    ops.database("File", str(folder / "fe"))
    ops.save(9)
    if (folder / "fe.save.9").exists():
        raise RuntimeError("this build writes marks: it is no old build")
    ops.wipe()
    write_parameters(folder)
    for good in (1, 2, 3):                                 # save 4, saved so many times after a save that was refused
        for step in ("refused", "good"):
            _child("steel", folder, step=step, good=good, db="steel%d" % good)


def deck_old(ops, tmp):
    """Save 9 has 1 + 10 on node 2 and its lists in *.1. A new save 1 must not touch them."""
    _old(tmp, "fe")
    before, out = _bytes(tmp), {}
    H.fresh(ops, tmp / "fe")
    H.mark("restore 9")
    ops.restore(9)
    H.mark("on")
    out["untouched"] = _bytes(tmp) == before
    out["K"] = [_stiffness(ops)]
    ops.restore(9)
    ops.uniaxialMaterial("Elastic", 3, 90.0)
    ops.element("Truss", 3, 2, 3, 1.0, 3)
    ops.save(1)
    for tag in (1, 9, 1, 9):
        H.fresh(ops, tmp / "fe")
        ops.restore(tag)
        out["K"].append(_stiffness(ops))
    return out


def test_a_database_of_an_older_build(tmp_path):
    r, text = _child("old", tmp_path)
    assert r["K"] == pytest.approx([11.0, 101.0, 11.0, 101.0, 11.0], rel=1.0e-9)
    assert r["untouched"], "`restore` changed the files of the database, or added one"
    assert not H.lines(H.between(text, "restore 9"), "WARNING")


def deck_old_parameters(ops, tmp, tag):
    _old(tmp, "par")
    H.fresh(ops, tmp / "par")
    H.mark("restore")
    if not H.ok(ops.restore, tag):
        return {"K": "refused"}
    H.mark("on")
    out = {"tags": ops.getParamTags(), "K": _stiffness(ops)}
    ops.parameter(3, "element", 2, "E")
    ops.updateParameter(3, 90.0)
    out["K, updated"] = _stiffness(ops)
    H.mark("again")
    ops.restore(tag)                                       # a Parameter is a change of the model: made anew, with a WARNING
    H.mark("end")
    return {**out, "tags again": ops.getParamTags(), "K again": _stiffness(ops)}


@pytest.mark.parametrize("tag", [9, 8], ids=["of elements", "of a pattern"])
def test_an_old_database_with_two_parameters(tag, tmp_path):
    """#1252. The older build accepted the save, and no build could open it: the second Parameter had the tag of the first."""
    r, text = _child("old_parameters", tmp_path, tag=tag)
    assert r["K"] != "refused", "the save cannot be opened:\n" + H.between(text, "restore")
    assert r == {"tags": [], "K": pytest.approx(11.0, rel=1.0e-9), "K, updated": pytest.approx(91.0, rel=1.0e-9),
                 "tags again": [], "K again": pytest.approx(11.0, rel=1.0e-9)}
    assert H.lines(H.between(text, "again"), "WARNING Domain::recvSelf", "(tags 3)")


def deck_old_and_a_killed_save(ops, tmp):
    """A new save 1 that was killed writes into *.1, where the old save 9 has its lists: what the kill leaves is put
    there by hand, a piece of a record, a header of records that never came, and the mark."""
    _old(tmp, "fe")
    for f in _files(tmp, 1):
        data = (tmp / f).read_bytes()
        (tmp / f).write_bytes(struct.pack("<i", 100000) + data[4:] + b"\x07\x00\x00\x00\x01")
    (tmp / "fe.save.1").write_bytes(b"unfinished\n")
    out = []
    for tag in (9, 1):
        H.fresh(ops, tmp / "fe")
        out.append(H.ok(ops.restore, tag) and _stiffness(ops))
    return out


def test_a_killed_new_save_leaves_the_old_ones_readable(tmp_path):
    r, _ = _child("old_and_a_killed_save", tmp_path)
    assert r == [pytest.approx(11.0, rel=1.0e-9), False]


@pytest.mark.parametrize("good", [1, 2, 3])
def test_an_old_number_that_was_saved_after_a_refused_save(good, tmp_path):
    """The files hold the records of the refused save twice. The second good save of the older build went over the first
    copy, so the first copy is the state; after one good save it is the refused one. The files do not tell which: the
    answer is the one of before, with a message."""
    db = "steel%d" % good
    _old(tmp_path, db)
    want, _ = _child("steel", tmp_path, step="refused", db="other") if good == 1 else \
        _child("steel", tmp_path, step="straight", good=GOOD_EVERY * good)
    got, text = _child("steel", tmp_path, step="read", db=db)
    assert H.off(got, want) <= 1.0e-12
    said = H.lines(H.between(text, "restore"), "WARNING", db, "older build")
    assert len(said) == 1 and re.search(r"\b4\b", said[0]), H.between(text, "restore")
    assert not H.lines(H.between(text, "a new save"), "WARNING"), "a number that this build has saved is whole"


# --------------------------------------------------------------------------- #
#  Classic Tcl                                                                #
# --------------------------------------------------------------------------- #

TCL_BARS = """
model basic -ndm 2 -ndf 2
node 1 0. 0.; node 2 1. 0.; node 3 2. 0.; fix 1 1 1; fix 2 0 1; fix 3 1 1
uniaxialMaterial Elastic 1 1.0; uniaxialMaterial Elastic 2 10.0
element truss 1 1 2 1.0 1
timeSeries Linear 1; pattern Plain 1 1 { load 2 1.0 0.0 }
proc K {} {
  wipeAnalysis; system BandGeneral; numberer Plain; constraints Plain; test NormUnbalance 1e-9 30; algorithm Newton
  integrator LoadControl 1.0; analysis Static; setTime 0.0
  if {[analyze 1] != 0} { return -1 }
  return [expr 1.0/[nodeDisp 2 1]]
}
proc anew {} { wipe; model basic -ndm 2 -ndf 2; database File a }
proc back {tag} { if {[catch {restore $tag}]} { return 0 }; return [K] }
database File a
"""


@H.needs_tcl
def test_tcl_a_save_after_going_back(tmp_path):
    out = H.tcl(TCL_BARS + """
save 1; element truss 2 1 2 1.0 2; save 2; restore 1
node 4 2. 0.; remove node 4; save 3
puts "HERE [back 2] [back 1] [back 3]"
anew; set a [back 2]; anew; set b [back 1]; anew; set c [back 3]; puts "ANEW $a $b $c"
puts DECK-END
""", tmp_path)
    for name in ("HERE", "ANEW"):
        assert H.tcl_values(out, name) == pytest.approx([11.0, 1.0, 1.0], rel=1.0e-9), name


@H.needs_tcl
def test_tcl_a_cut_file_and_an_unfinished_save(tmp_path):
    """`restore` is an error of Tcl then: `catch` sees it, a deck without `catch` stops."""
    out = H.tcl(TCL_BARS + """
save 1; save 2; anew
set f [open a.VECs.2.1 r+]; fconfigure $f -translation binary; set size [file size a.VECs.2.1]
chan truncate $f [expr $size - 8]; close $f
set f [open a.save.2 w]; fconfigure $f -translation binary; puts -nonewline $f "unfinished\\n"; close $f
puts "CUT [catch {restore 1}]"; anew
puts "UNFINISHED [catch {restore 2}]"; anew
puts "MISSING [catch {restore 7}] [llength [glob -nocomplain a.*.7]]"
puts DECK-END
""", tmp_path)
    assert "a.VECs.2.1" in out
    assert H.tcl_values(out, "CUT") == [1.0]
    assert H.tcl_values(out, "UNFINISHED") == [1.0]
    assert H.tcl_values(out, "MISSING") == [1.0, 0.0]
