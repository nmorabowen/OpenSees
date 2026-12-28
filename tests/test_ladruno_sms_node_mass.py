"""#1648: the mass that a lumped mass scaling adds to the nodes, and the others who write a node mass.

`CentralDifferenceSMS` and `ExplicitBathe` with `-sms` add mass to the nodes at the set-up of the analysis and take it
off at the next set-up or at their end. `restore`, `mass` and a node that is made again write the node mass too. Before
the repair the integrator subtracted what it had added once: the added mass was missing, there twice, or the node mass
was negative, with return code 0. And `save` wrote the added part into the database.

Now the integrator keeps the mass it found and the one it wrote, and puts the first one back only where the node has the
second one bit for bit. A database holds the bare masses.

"Before" in a test says what the build before the repair (67b580bc7) gives there, for nodes with `mass` 0.05. A chain without
`mass` gives the same with 0 for 0.05. "The last digits" is 0.04999999999999982 for 0.05: 0.05 + 3.4 - 3.4.

Every node mass here is compared with `==`. So is every run after a restore, with a run that has a set-up of the analysis
at the same step: the save holds all the state of these runs (elastic). A run that went on over the save without a set-up
differs in the last digits, because a set-up of `CentralDifferenceSMS` makes the velocity at half a step anew from the
committed velocity and acceleration: `CLOSE` is for these.

The chain: 6 trusses of stiffness 1e4 and mass 0.6 each, step 0.018 s. Without added mass the limit is 0.0077 s.
"""
from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

import pytest

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS))
import ladruno_restore_harness as H                                                               # noqa: E402

pytestmark = pytest.mark.zone_a

ME = "test_ladruno_sms_node_mass"
INTEGRATORS = {
    "CentralDifferenceSMS": ("CentralDifferenceSMS", 0.02, "-maxAddedMass", 0.0),
    "ExplicitBatheSMS": ("ExplicitBatheSMS", 0.54, 0.02, "-maxAddedMass", 0.0),
    "ExplicitBatheLNVDSMS": ("ExplicitBatheLNVDSMS", 0.54, 0.1, 0.02, "-maxAddedMass", 0.0),
}
NODES = range(7)
DT = 0.018
CLOSE = 1.0e-12


def _child(deck, tmp, **args):
    return H.child(ME, deck, tmp, **args)


# --------------------------------------------------------------------------- #
#  The chain                                                                  #
# --------------------------------------------------------------------------- #

def _model(ops, own):
    """`own`: the `mass` of every node; 0: no `mass` command, all the mass is in the trusses."""
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.uniaxialMaterial("Elastic", 1, 1.0e4)
    for q in NODES:
        ops.node(q, float(q))
        if own:
            ops.mass(q, own)
    ops.fix(0, 1)
    for q in NODES[1:]:
        _truss(ops, q)
    ops.timeSeries("Trig", 1, 0.0, 1.0e9, 0.3)
    ops.pattern("Plain", 1, 1)
    ops.load(6, 60.0)


def _truss(ops, q):
    ops.element("Truss", q, q - 1, q, 1.0, 1, "-rho", 0.6)


def _analysis(ops, name):
    ops.wipeAnalysis()
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("Diagonal")
    ops.algorithm("Linear")
    ops.integrator(*INTEGRATORS[name])
    ops.analysis("Transient")


def _start(ops, name, own, db):
    _model(ops, own)
    ops.database("File", str(db))
    _analysis(ops, name)


def _go(ops, n):
    """n steps: the displacement and the velocity of three nodes after each one."""
    out = []
    for _ in range(n):
        if ops.analyze(1, DT) != 0:
            return out + ["analyze failed"]
        out.append([get(q, 1) for get in (ops.nodeDisp, ops.nodeVel) for q in (1, 3, 6)])
    return out


def _masses(ops):
    return [ops.nodeMass(q, 1) for q in NODES]


def _flat(run):
    return [x for step in run for x in step]


def _added(ops, name):
    """What the mass scaling adds to each node: all of its mass in a chain without `mass`."""
    _model(ops, 0.0)
    _analysis(ops, name)
    _go(ops, 1)
    return _masses(ops)


# --------------------------------------------------------------------------- #
#  The rows of the issue                                                      #
# --------------------------------------------------------------------------- #

def deck_rows(ops, tmp, name, own):
    out = {"added": _added(ops, name)}

    # A, B: `save` before the first step
    _start(ops, name, own, tmp / "a")
    ops.save(1)
    first = _go(ops, 60)
    ops.restore(1)
    out["A"] = [first, _go(ops, 60)]
    out["A mass"] = _masses(ops)
    ops.wipeAnalysis()
    out["A end"] = _masses(ops)

    _start(ops, name, own, tmp / "b")
    ops.save(1)
    _go(ops, 60)
    ops.restore(1)
    ops.wipeAnalysis()
    out["B wipeAnalysis"] = _masses(ops)

    _start(ops, name, own, tmp / "b2")
    ops.save(1)
    _go(ops, 60)
    ops.restore(1)
    ops.system("BandGeneral")
    ops.integrator("Newmark", 0.5, 0.25)
    out["B Newmark rc"] = ops.analyze(5, 0.001)
    out["B Newmark"] = _masses(ops)

    # C, D: `save` in mid run, `restore` under a new analysis
    for how in ("wipeAnalysis", "wipe"):
        _start(ops, name, own, tmp / how)
        _go(ops, 20)
        ops.save(1)
        went_on = _go(ops, 60)
        if how == "wipe":
            H.fresh(ops, tmp / how, 1, 1)
        else:
            ops.wipeAnalysis()
        ops.restore(1)
        out["C %s bare" % how] = _masses(ops)
        out["D %s" % how] = ops.eigen("-fullGenLapack", 3)
        ops.restore(1)
        _analysis(ops, name)
        again = _go(ops, 60)
        out["C %s mass" % how] = _masses(ops)
        ops.wipeAnalysis()
        out["C %s end" % how] = _masses(ops)
        _start(ops, name, own, tmp / (how + "0"))          # never saved, with a new analysis at the same step
        _go(ops, 20)
        _analysis(ops, name)
        out["C %s" % how] = [_go(ops, 60), again]
        out["C %s, went on" % how] = went_on
    _model(ops, own)
    out["D right"] = ops.eigen("-fullGenLapack", 3)

    # E, F: `mass` in mid run
    _start(ops, name, own, tmp / "e")
    _go(ops, 20)
    ops.mass(3, 0.1)
    ops.domainChange()
    _go(ops, 1)
    out["E"] = _masses(ops)
    ops.wipeAnalysis()
    out["E end"] = _masses(ops)
    _start(ops, name, own, tmp / "f")
    _go(ops, 20)
    ops.mass(3, 0.1)
    ops.wipeAnalysis()
    out["F"] = _masses(ops)

    # G: node 3 is removed and made again. The two trusses take their length from the moved nodes, so the added mass is
    # another one: the one that a new analysis adds
    _start(ops, name, own, tmp / "g")
    _go(ops, 20)
    for q in (3, 4):
        ops.remove("element", q)
    ops.remove("node", 3)
    ops.node(3, 3.0)
    ops.mass(3, 0.07)
    for q in (3, 4):
        _truss(ops, q)
    _go(ops, 1)
    out["G"] = _masses(ops)
    ops.wipeAnalysis()
    out["G end"] = _masses(ops)
    _analysis(ops, name)
    _go(ops, 1)
    out["G right"] = _masses(ops)

    # H: the node that is made again has another number of DOFs
    _start(ops, name, own, tmp / "h")
    _go(ops, 20)
    for q in (3, 4):
        ops.remove("element", q)
    ops.remove("node", 3)
    ops.model("basic", "-ndm", 1, "-ndf", 2)
    ops.node(3, 3.0)
    ops.mass(3, 0.2, 0.3)
    ops.wipeAnalysis()
    out["H"] = [ops.nodeMass(3, 1), ops.nodeMass(3, 2)] + _masses(ops)
    return out


@pytest.fixture(scope="module", params=[(n, own) for n in INTEGRATORS for own in (0.0, 0.05)],
                ids=lambda p: "%s-%s" % (p[0], "mass" if p[1] else "no mass"))
def rows(request, tmp_path_factory):
    name, own = request.param
    r, _ = _child("rows", tmp_path_factory.mktemp("rows"), name=name, own=own)
    r["bare"] = [own] * len(NODES)
    r["written"] = [own + x for x in r["added"]]
    assert min(r["added"]) > 0.0, "nothing was scaled: the deck shows nothing"
    return r


def _same_run(two):
    first, again = two
    assert len(first) == len(again) == 60 and "analyze failed" not in first
    assert max(abs(x) for x in first[-1]) > 1.0e-4, "nothing moves"
    assert again == first


def test_save_before_the_first_step_and_restore(rows):
    """Before: 1.6e69 for 0.038 with CentralDifferenceSMS, 1e49 and more with the others, return code 0. The restored nodes
    had no added mass, and the set-up took it off once more: the run had mass 0.05 for 3.45, and -3.35 stayed at its end."""
    _same_run(rows["A"])
    assert rows["A mass"] == rows["written"]
    assert rows["A end"] == rows["bare"]


@pytest.mark.parametrize("then", ["wipeAnalysis", "Newmark"])
def test_no_negative_mass_after_a_restore(rows, then):
    """Before: -3.35 for 0.05, and Newmark went on with it, return code 0."""
    assert rows["B " + then] == rows["bare"]
    assert rows["B Newmark rc"] == 0


@pytest.mark.parametrize("how", ["wipeAnalysis", "wipe"])
def test_save_in_mid_run_and_a_new_analysis(rows, how):
    """Before: the added mass was in the database (3.45 for 0.05), and the new analysis added it again: 6.85 for 3.45 in the
    run, the displacements off by 1.4 to 1.6 times the largest one, 3.45 for 0.05 at the end."""
    assert rows["C %s bare" % how] == rows["bare"]
    _same_run(rows["C " + how])
    assert H.off(_flat(rows["C " + how][1]), _flat(rows["C %s, went on" % how])) <= CLOSE
    assert rows["C %s mass" % how] == rows["written"]
    assert rows["C %s end" % how] == rows["bare"]


@pytest.mark.parametrize("how", ["wipeAnalysis", "wipe"])
def test_eigenvalues_after_a_restore(rows, how):
    """Before: the eigenvalues of the chain with added mass, the first one 0.162 of the right one."""
    assert rows["D " + how] == rows["D right"]


def test_mass_command_in_the_run(rows):
    """Before: 0.1 for 3.5 in the run, and -3.3 for 0.1 at the end, with and without a step in between."""
    want = list(rows["bare"])
    want[3] = 0.1
    assert rows["E"] == [a + b for a, b in zip(want, rows["added"])]
    assert rows["E end"] == want
    assert rows["F"] == want


def test_node_removed_and_made_again(rows):
    """Before: -3.33 for 0.07 at the end, and -3.2 for 0.2 where the new node has two DOFs."""
    want = list(rows["bare"])
    want[3] = 0.07
    assert rows["G end"] == want
    assert rows["G"] == rows["G right"]
    assert rows["G"][3] > 1.0
    want[3] = 0.2
    assert rows["H"] == [0.2, 0.3] + want


# --------------------------------------------------------------------------- #
#  Saves and restores in the run                                              #
# --------------------------------------------------------------------------- #

def deck_in_the_run(ops, tmp, name, own):
    """One run with saves in it. The restores keep the analysis."""
    _model(ops, own)
    _analysis(ops, name)
    want = _go(ops, 40)
    written = _masses(ops)
    out = {"want": want, "written": written}

    _start(ops, name, own, tmp / "a")                      # save, restore, no step between: nothing is set up again
    got = _go(ops, 20)
    ops.save(1)
    m = [_masses(ops)]
    ops.restore(1)
    m.append(_masses(ops))
    out["present state"] = got + _go(ops, 20)
    m.append(_masses(ops))
    ops.wipeAnalysis()
    out["present state, masses"] = m
    out["present state, end"] = _masses(ops)

    _start(ops, name, own, tmp / "b")                      # three saves, and back to each of them
    ops.save(1)
    got = _go(ops, 10)
    ops.save(2)
    got += _go(ops, 10)
    ops.save(3)
    out["saves"] = got + _go(ops, 20)
    m = []
    for tag, at in ((2, 10), (3, 20), (1, 0), (3, 20), (2, 10)):
        ops.restore(tag)
        m.append(_masses(ops))
        out["back to %d after %d" % (tag, len(m))] = [at, _go(ops, 40 - at)]
        m.append(_masses(ops))
    out["saves, masses"] = m
    ops.wipeAnalysis()
    out["saves, end"] = _masses(ops)
    for at in (10, 20):                                    # never saved, with a set-up at the same step
        _model(ops, own)
        _analysis(ops, name)
        _go(ops, at)
        ops.domainChange()
        out["set up at %d" % at] = _go(ops, 40 - at)
    return out


@pytest.mark.parametrize("own", [0.0, 0.05])
@pytest.mark.parametrize("name", INTEGRATORS)
def test_saves_and_restores_that_keep_the_analysis(name, own, tmp_path):
    """Before: a restore of save 1, from before the first step, blew up (1e33 and more). The other runs were right, the bare
    mass at the end but for the last digits."""
    r, _ = _child("in_the_run", tmp_path, name=name, own=own)
    want = r["want"]
    assert len(want) == 40 and "analyze failed" not in want
    assert r["present state"] == want
    assert r["present state, masses"] == [r["written"]] * 3
    assert r["saves"] == want, "a save changes the run"
    back = {k: v for k, v in r.items() if k.startswith("back to")}
    assert len(back) == 5
    for k, (at, got) in back.items():
        assert got == (r["set up at %d" % at] if at else want), k
        assert H.off(_flat(got), _flat(want[at:])) <= CLOSE, k
    assert r["saves, masses"] == [r["written"]] * 10
    assert r["present state, end"] == r["saves, end"] == [own] * len(NODES)


def deck_another_bare_mass(ops, tmp, name):
    """Save 1 has mass 0.05 at node 3, save 2 has 0.1."""
    _start(ops, name, 0.05, tmp / "a")
    _go(ops, 5)
    ops.save(1)
    ops.mass(3, 0.1)
    ops.domainChange()
    _go(ops, 5)
    ops.save(2)
    out = [ops.nodeMass(3, 1)]
    for tag in (1, 2, 1):
        ops.restore(tag)
        _go(ops, 1)
        out.append(ops.nodeMass(3, 1))
    ops.wipeAnalysis()
    return out + [ops.nodeMass(3, 1)] + _added(ops, name)[3:4]


@pytest.mark.parametrize("name", INTEGRATORS)
def test_two_saves_with_different_masses(name, tmp_path):
    """Before: the run after `mass 3 0.1` and after `restore 2` had 0.1 for 3.5."""
    r, _ = _child("another_bare_mass", tmp_path, name=name)
    added = r.pop()
    assert r == [0.1 + added, 0.05 + added, 0.1 + added, 0.05 + added, 0.05]


def deck_bytes(ops, tmp, name, own):
    """The same state saved with the analysis and after it: 1 and 2."""
    _start(ops, name, own, tmp / "a")
    _go(ops, 20)
    ops.save(1)
    ops.wipeAnalysis()
    ops.save(2)
    ops.wipe()
    return sorted(os.listdir(tmp))


@pytest.mark.parametrize("own", [0.0, 0.05])
@pytest.mark.parametrize("name", INTEGRATORS)
def test_a_database_holds_the_bare_masses(name, own, tmp_path):
    """Before: the two files of the node masses differ."""
    files, _ = _child("bytes", tmp_path, name=name, own=own)
    one = [f for f in files if ".MATs." in f and f.endswith(".1")]
    assert one, files
    for f in one:
        assert (tmp_path / f).read_bytes() == (tmp_path / (f[:-1] + "2")).read_bytes(), f


def deck_new_process(ops, tmp, name, step):
    if step == "save":
        _start(ops, name, 0.05, tmp / "a")
        _go(ops, 20)
        ops.save(1)
        _analysis(ops, name)                               # the other process makes one too
        return [_go(ops, 60), _masses(ops)]
    H.fresh(ops, tmp / "a", 1, 1)
    ops.restore(1)
    bare = _masses(ops)
    _analysis(ops, name)
    out = [_go(ops, 60), _masses(ops), bare]
    ops.wipeAnalysis()
    return out + [_masses(ops)]


@pytest.mark.parametrize("name", INTEGRATORS)
def test_a_new_process_reads_the_save(name, tmp_path):
    """Before: as in `test_save_in_mid_run_and_a_new_analysis`."""
    (first, m), _ = _child("new_process", tmp_path, name=name, step="save")
    (again, m2, bare, end), _ = _child("new_process", tmp_path, name=name, step="restore")
    _same_run([first, again])
    assert m2 == m and m[3] > 1.0
    assert bare == end == [0.05] * len(NODES)


def deck_older_build(ops, tmp, name):
    """A database with the added mass in it, as a build before #1648 made it in mid run. The restore keeps the analysis."""
    _start(ops, name, 0.05, tmp / "a")
    _go(ops, 20)
    written = _masses(ops)
    ops.wipeAnalysis()
    for q in NODES:
        ops.mass(q, written[q])
    ops.save(1)
    for q in NODES:
        ops.mass(q, 0.05)
    _analysis(ops, name)
    first = _go(ops, 30)
    ops.restore(1)
    out = [written, _masses(ops)]
    again = _go(ops, 30)
    out.append(_masses(ops))
    ops.wipeAnalysis()
    return [first, again], out, _masses(ops)


@pytest.mark.parametrize("name", INTEGRATORS)
def test_a_database_of_an_older_build_with_the_analysis_kept(name, tmp_path):
    """Right before the repair too, but for the last digits of the bare mass."""
    ((first, again), m, end), _ = _child("older_build", tmp_path, name=name)
    assert again == first and "analyze failed" not in first
    assert m[0] == m[1] == m[2] and m[0][3] > 1.0
    assert end == [0.05] * len(NODES)


# --------------------------------------------------------------------------- #
#  Saves and restores that fail                                               #
# --------------------------------------------------------------------------- #

def deck_save_fails(ops, tmp, name, how):
    _model(ops, 0.05)
    _analysis(ops, name)
    want = _go(ops, 40)
    (tmp / "db").mkdir()
    _start(ops, name, 0.05, tmp / "db" / "a")
    got = _go(ops, 20)
    before = _masses(ops)
    if how == "no folder":
        shutil.rmtree(tmp / "db")
    else:
        (tmp / "db" / "a.MATs.1.1").mkdir()                # the file of the node masses cannot be opened
    saved = H.ok(ops.save, 1)
    after = _masses(ops)
    got += _go(ops, 20)
    ops.wipeAnalysis()
    return {"saved": saved, "want": want, "got": got, "before": before, "after": after, "end": _masses(ops)}


@pytest.mark.parametrize("how", ["no folder", "half way"])
@pytest.mark.parametrize("name", INTEGRATORS)
def test_a_save_that_fails_leaves_the_added_mass(name, how, tmp_path):
    """Right before the repair too: `save` did not touch the nodes. Only the last digits of the bare mass were off."""
    r, _ = _child("save_fails", tmp_path, name=name, how=how)
    assert not r["saved"], "the save did not fail: the deck shows nothing"
    assert r["after"] == r["before"] and r["before"][3] > 1.0
    assert r["got"] == r["want"] and "analyze failed" not in r["want"]
    assert r["end"] == [0.05] * len(NODES)


def deck_restore_fails(ops, tmp, name, way, where):
    """`in place`: the live nodes receive. `anew`: the database was opened again, so the nodes are made anew."""
    _start(ops, name, 0.05, tmp / "a")
    ops.save(1)
    _go(ops, 20)
    before = _masses(ops)
    if where == "the nodes":                               # no node has its mass back when it fails
        f = tmp / "a.MATs.1.1"
    else:                                                  # all of them have
        f = tmp / "a.VECs.13.1"
    f.write_bytes(f.read_bytes()[:f.stat().st_size // 2])
    if way == "anew":
        ops.database("File", str(tmp / "a"))
    restored = H.ok(ops.restore, 1)
    tags = ops.getNodeTags()
    after = [ops.nodeMass(q, 1) for q in tags]
    ops.wipeAnalysis()
    end = [ops.nodeMass(q, 1) for q in tags]
    return {"restored": restored, "tags": tags, "before": before, "after": after, "end": end}


@pytest.mark.parametrize("where", ["the nodes", "the trusses"])
@pytest.mark.parametrize("way", ["in place", "anew"])
@pytest.mark.parametrize("name", INTEGRATORS)
def test_a_restore_that_fails(name, way, where, tmp_path):
    """Before: 0.05 for 3.45 after the restore and -3.35 for 0.05 at the end, where it failed in the trusses: the nodes had
    their mass back. Where it failed in the nodes it was right, in place but for the last digits."""
    r, _ = _child("restore_fails", tmp_path, name=name, way=way, where=where)
    assert not r["restored"], "the restore did not fail: the deck shows nothing"
    assert len(r["tags"]) == (0 if (way, where) == ("anew", "the nodes") else 7)
    assert r["after"] == [r["before"][q] for q in r["tags"]]
    assert r["end"] == [0.05] * len(r["tags"])


def deck_no_such_number(ops, tmp, name):
    _start(ops, name, 0.05, tmp / "a")
    first = _go(ops, 20)
    before = _masses(ops)
    restored = H.ok(ops.restore, 7)
    out = [restored, before, _masses(ops), first + _go(ops, 20)]
    _model(ops, 0.05)
    _analysis(ops, name)
    return out + [_go(ops, 40)]


@pytest.mark.parametrize("name", INTEGRATORS)
def test_a_restore_of_a_number_that_is_not_there(name, tmp_path):
    """Right before the repair too."""
    (restored, before, after, got, want), _ = _child("no_such_number", tmp_path, name=name)
    assert not restored
    assert after == before and before[3] > 1.0
    assert got == want and "analyze failed" not in want


# --------------------------------------------------------------------------- #
#  Many set-ups, other nodes, other integrators                               #
# --------------------------------------------------------------------------- #

def deck_set_ups(ops, tmp, name, own):
    _model(ops, own)
    _analysis(ops, name)
    _go(ops, 1)
    first, other = _masses(ops), 0
    for _ in range(200):
        ops.domainChange()
        _go(ops, 1)
        other += _masses(ops) != first
    ops.wipeAnalysis()
    return [other, _masses(ops)]


@pytest.mark.parametrize("own", [0.0, 0.05])
@pytest.mark.parametrize("name", INTEGRATORS)
def test_many_set_ups_give_the_bare_mass_exactly(name, own, tmp_path):
    """Before: the last digits (1.8e-16) for 0.05, right for 0."""
    r, _ = _child("set_ups", tmp_path, name=name, own=own)
    assert r == [0, [own] * len(NODES)]


def deck_frame(ops, tmp, name):
    """A cantilever of 4 beams, 3 DOFs in a node. Node 1 has no `mass`, node 2 a mass on two DOFs only, node 3 on the rotation."""
    own = {1: [0.0, 0.0, 0.0], 2: [0.05, 0.0, 0.06], 3: [0.0, 0.0, 0.1], 4: [0.3, 0.7, 0.11]}

    def model():
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        for q in range(5):
            ops.node(q, float(q), 0.0)
        ops.fix(0, 1, 1, 1)
        ops.fix(1, 0, 0, 1)                                # no mass there, and `system Diagonal` needs one
        for q in (2, 3, 4):
            ops.mass(q, *own[q])
        ops.geomTransf("Linear", 1)
        for q in range(1, 5):
            ops.element("elasticBeamColumn", q, q - 1, q, 1.0, 1.0e4, 0.1, 1, "-mass", 0.6)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(4, 1.0, 1.0, 0.0)

    def go(n):
        out = []
        for _ in range(n):
            rc = ops.analyze(1, 0.002)
            out.append([rc] + [x for q in range(1, 5) for x in (*ops.nodeDisp(q), *ops.nodeVel(q))])
        return out

    def masses():
        return [[ops.nodeMass(q, k) for k in (1, 2, 3)] for q in range(1, 5)]

    model()
    ops.database("File", str(tmp / "a"))
    _analysis(ops, name)
    ops.save(1)
    out = {"own": [own[q] for q in range(1, 5)], "first": go(30)}
    out["written"] = masses()
    ops.save(2)
    out["second"] = go(30)
    ops.restore(1)
    out["first again"] = go(30)
    ops.restore(2)
    out["second again"] = go(30)
    out["written again"] = masses()
    ops.wipeAnalysis()
    out["end"] = masses()
    ops.restore(2)
    out["restored"] = masses()
    return out


@pytest.mark.parametrize("name", INTEGRATORS)
def test_three_dofs_and_masses_on_some_of_them(name, tmp_path):
    """Before: the run after `restore 1` was off by 1.6 times the largest value, and the database gave the added mass back."""
    r, _ = _child("frame", tmp_path, name=name)
    assert all(step[0] == 0 for step in r["first"] + r["second"])
    assert max(abs(x) for x in r["second"][-1]) > 1.0e-6
    assert all(w[k] > o[k] + 0.1 for w, o in zip(r["written"], r["own"]) for k in (0, 1)), r["written"]
    assert r["first again"] == r["first"]
    assert H.off(_flat(r["second again"]), _flat(r["second"])) <= CLOSE
    assert r["written again"] == r["written"]
    assert r["end"] == r["restored"] == r["own"]


def deck_change_of_integrator(ops, tmp, name):
    """The other mass scaling takes the place of this one in the run, with a restore before and after the change."""
    other = [n for n in INTEGRATORS if n != name][0]
    _start(ops, name, 0.05, tmp / "a")
    ops.save(1)
    _go(ops, 10)
    ops.restore(1)
    ops.integrator(*INTEGRATORS[other])
    m = [_masses(ops)]
    _go(ops, 10)
    m.append(_masses(ops))
    ops.save(2)
    ops.restore(1)
    _go(ops, 10)
    m.append(_masses(ops))
    ops.wipeAnalysis()
    m.append(_masses(ops))
    ops.restore(2)
    return m + [_masses(ops)], _added(ops, other)


@pytest.mark.parametrize("name", INTEGRATORS)
def test_another_mass_scaling_in_its_place(name, tmp_path):
    """Before: -3.35, 0.05, 0.05, -3.35, 0.05 for 0.05, 3.45, 3.45, 0.05, 0.05."""
    (m, added), _ = _child("change_of_integrator", tmp_path, name=name)
    bare, written = [0.05] * len(NODES), [0.05 + x for x in added]
    assert m == [bare, written, written, bare, bare]


# --------------------------------------------------------------------------- #
#  The energy recorder and classic Tcl                                        #
# --------------------------------------------------------------------------- #

def deck_energy(ops, tmp, name, how):
    """The columns of `recorder EnergyBalance -v2`. The save numbers are above the number of steps (#1617)."""
    _start(ops, name, 0.05, tmp / "a")
    ops.recorder("EnergyBalance", "-file", str(tmp / "e.txt"), "-time", "-v2", "-precision", 17)
    H.mark("run")
    for k in range(4):
        if "analyze failed" in _go(ops, 10):
            raise RuntimeError("analyze failed")
        if how != "no save":
            ops.save(1000 + k)
        if how == "save and restore":
            ops.restore(1000 + k)
    H.mark("end")
    ops.wipe()
    return [[float(x) for x in line.split()] for line in (tmp / "e.txt").read_text().splitlines()]


@pytest.mark.parametrize("name", INTEGRATORS)
def test_the_energy_of_the_added_mass_with_saves_in_the_run(name, tmp_path):
    """Right before the repair too: the recorder must not see the bare masses of the save."""
    table = {}
    for how in ("no save", "save", "save and restore"):
        (tmp_path / how).mkdir()
        table[how], out = _child("energy", tmp_path / how, name=name, how=how)
        assert "KE_ms" in out
    want = table["no save"]
    assert len(want) == 40 and len(set(map(len, want))) == 1
    assert table["save"] == table["save and restore"] == want


TCL = """
proc chain {} {
    wipe
    model basic -ndm 1 -ndf 1
    uniaxialMaterial Elastic 1 1.0e4
    for {set q 0} {$q < 7} {incr q} {node $q [expr double($q)]; mass $q 0.05}
    fix 0 1
    for {set q 1} {$q < 7} {incr q} {element truss $q [expr $q - 1] $q 1.0 1 -rho 0.6}
    timeSeries Trig 1 0.0 1.0e9 0.3
    pattern Plain 1 1 {load 6 60.0}
}
proc analysis_ {} {
    wipeAnalysis
    constraints Plain; numberer Plain; system Diagonal; algorithm Linear
    integrator INTEGRATOR
    analysis Transient
}
proc run {name n} {
    set rc [analyze $n 0.018]
    puts "$name $rc [nodeDisp 6 1] [nodeVel 6 1] [nodeDisp 3 1] [nodeMass 3 1]"
}
chain
database File a
analysis_
save 1
run A1 60
restore 1
run A2 60
restore 1
wipeAnalysis
puts "B [nodeMass 3 1]"
chain
database File c
analysis_
run C0 20
save 1
analysis_
run C1 60
wipeAnalysis
wipe
model basic -ndm 1 -ndf 1
database File c
restore 1
puts "Cbare [nodeMass 3 1]"
analysis_
run C2 60
mass 3 0.1
wipeAnalysis
puts "F [nodeMass 3 1]"
puts DECK-END
"""


@H.needs_tcl
@pytest.mark.parametrize("name", INTEGRATORS)
def test_classic_tcl(name, tmp_path):
    """Before: the process ended in `run A2`: `nodeDisp` prints into 40 characters, and the run had blown up. Without that
    -3.35 for 0.05 (B), 6.85 for 3.45 (C2) and -3.3 for 0.1 (F)."""
    out = H.tcl(TCL.replace("INTEGRATOR", " ".join(map(str, INTEGRATORS[name]))), tmp_path)
    v = {k: H.tcl_values(out, k) for k in ("A1", "A2", "B", "C1", "Cbare", "C2", "F")}
    assert v["A1"][0] == 0 and abs(v["A1"][1]) > 1.0e-4 and v["A1"][4] > 1.0
    assert v["A2"] == v["A1"]
    assert v["C2"] == v["C1"]
    assert v["B"] == v["Cbare"] == [0.05]
    assert v["F"] == [0.1]
