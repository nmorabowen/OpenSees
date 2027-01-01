"""#1648: the mass that a lumped mass scaling adds to the nodes, and the others who write a node mass.

`CentralDifferenceSMS` and `ExplicitBathe` with `-sms` add mass to the nodes at the set-up of the analysis and take it
off at the next set-up or at their end. `restore`, `mass` and a node that is made again write the node mass too. Before
the repair the integrator subtracted what it had added once: the added mass was missing, there twice, or the node mass
was negative, with return code 0. And `save` wrote the added part into the database.

Now the integrator keeps the mass it found and the one it wrote, for each direction of each node, and puts the first one back
only where the direction has the second one, to 1e-20. After a restore every node of a run that goes on gets its added part again,
also where the save has another bare mass. A database holds the bare masses.

"Before" in a test says what the build before the repair (67b580bc7) gives there, for nodes with `mass` 0.05. A chain without
`mass` gives the same with 0 for 0.05. "The last digits" is 0.04999999999999982 for 0.05: 0.05 + 3.4 - 3.4.

Every node mass here is compared with `==`, but where the test says 1e-12. Every run after a restore
is compared with `==` too, with a run that has a new analysis at the same step: the save holds all the state of these
runs (elastic). A run that went on over the save without a restore or new analysis differs in the last digits, because a restore
or a new analysis of `CentralDifferenceSMS` makes the velocity at half a step anew from the committed velocity and acceleration
(a change of the model alone keeps it since WP-1528): `CLOSE` is for these.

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
PLAIN = {                                                  # the same without mass scaling
    "CentralDifferenceSMS": ("CentralDifferenceLadruno",),
    "ExplicitBatheSMS": ("ExplicitBathe", 0.54),
    "ExplicitBatheLNVDSMS": ("ExplicitBathe", 0.54, "-lnvd", 0.1),
}
CONSISTENT = {                                             # no mass on the nodes
    "CentralDifferenceSMSConsistent": ("CentralDifferenceSMSConsistent", 0.02, "-maxAddedMass", 0.0),
    "ExplicitBathe-consistent": ("ExplicitBathe", 0.54, "-sms", 0.02, "-consistent", "-maxAddedMass", 0.0),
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
    ops.integrator(*{**INTEGRATORS, **CONSISTENT}[name])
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


def _newmark(ops):
    ops.wipeAnalysis()
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.algorithm("Linear")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")


def _eigen(ops, n):
    e = ops.eigen("-fullGenLapack", n)
    print(flush=True)                                      # its warning has no end of line, and the result has to start one
    return e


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
    run, the displacements off by 1.3 to 1.9 times the largest one, 3.45 for 0.05 at the end."""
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
    for at in (10, 20):                                    # never saved, with a new analysis at the same step (starts anew like restore)
        _model(ops, own)
        _analysis(ops, name)
        _go(ops, at)
        _analysis(ops, name)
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


def deck_older_build(ops, tmp, name, by):
    """A database with the added mass in it, as a build before #1648 made it in mid run. The restore keeps the analysis.
    `by`: the rounding in the saved masses, relative."""
    _start(ops, name, 0.05, tmp / "a")
    _go(ops, 20)
    written = _masses(ops)
    ops.wipeAnalysis()
    for q in NODES:
        ops.mass(q, written[q] * (1.0 + by))
    ops.save(1)
    for q in NODES:
        ops.mass(q, 0.05)
    _analysis(ops, name)
    first = _go(ops, 30)
    ops.restore(1)
    out = [written]
    again = _go(ops, 30)
    out.append(_masses(ops))
    ops.wipeAnalysis()
    return [first, again], out, _masses(ops)


@pytest.mark.parametrize("by", [0.0, 2.0e-15, 1.0e-13])
@pytest.mark.parametrize("name", INTEGRATORS)
def test_a_database_of_an_older_build_with_the_analysis_kept(name, by, tmp_path):
    """Right before the repair too, but for the last digits of the masses. Such a build left them in the database where it had
    another added mass before (0.5100000000000008 for 0.51). Compared bit for bit they gave the added mass twice."""
    ((first, again), m, end), _ = _child("older_build", tmp_path, name=name, by=by)
    assert again == first and "analyze failed" not in first
    assert m[0] == m[1] and m[0][3] > 1.0
    assert end == [0.05] * len(NODES)


def deck_rounding(ops, tmp, name, by):
    """Before each operation the masses are off by the factor 1 + `by`: the ones with the added part, or the bare ones."""
    def off(m):
        for q in NODES:
            ops.mass(q, m[q] * (1.0 + by))

    out, bare = {}, [0.05] * len(NODES)
    _start(ops, name, 0.05, tmp / "a")
    _go(ops, 20)
    out["written"] = written = _masses(ops)
    off(written)
    ops.wipeAnalysis()
    out["at the end"] = _masses(ops)

    _start(ops, name, 0.05, tmp / "b")
    _go(ops, 20)
    off(written)
    ops.save(1)
    out["after the save"] = _masses(ops)
    ops.wipeAnalysis()
    ops.restore(1)
    out["in the database"] = _masses(ops)

    for key, m in (("bare", bare), ("scaled", written)):
        _start(ops, name, 0.05, tmp / key)
        _go(ops, 20)
        off(m)
        ops.save(1)
        ops.restore(1)
        out[key + ", restored"] = _masses(ops)
        ops.wipeAnalysis()
        out[key + ", end"] = _masses(ops)
    return out


@pytest.mark.parametrize("by", [1.0e-13, -1.0e-13, 1.0e-10])
@pytest.mark.parametrize("name", INTEGRATORS)
def test_rounding_is_not_another_mass(name, by, tmp_path):
    """Only a restore allows for rounding, 1e-12 relative for each entry, because of the databases of older builds: what it puts
    on the node is exact. The added part is taken off only where the mass is the scaled one to 1e-20, for masses like these the
    very same number; the last digits of a `mass` are the user's. Before: 0.05000000000034 at the end, and the restored mass was what the file has, without the added part."""
    r, _ = _child("rounding", tmp_path, name=name, by=by)
    bare, written = [0.05] * len(NODES), r["written"]
    added = _child("added", tmp_path, name=name)[0]
    other, other_bare = [x * (1.0 + by) for x in written], [x * (1.0 + by) for x in bare]
    assert other != written and other_bare != bare
    assert r["at the end"] == r["after the save"] == r["in the database"] == other
    if abs(by) < 1.0e-12:
        assert r["bare, restored"] == r["scaled, restored"] == written
        assert r["bare, end"] == r["scaled, end"] == bare
    else:
        assert r["bare, restored"] == [a + b for a, b in zip(other_bare, added)]
        assert r["scaled, restored"] == [a + b for a, b in zip(other, added)]
        assert r["bare, end"] == other_bare and r["scaled, end"] == other


def deck_added(ops, tmp, name):
    return _added(ops, name)


def deck_next_to_the_scaled_mass(ops, tmp, name):
    """`mass 3 3.45` in the run, where `nodeMass 3` is 3.450000000000001."""
    _model(ops, 0.05)
    _analysis(ops, name)
    _go(ops, 20)
    was = ops.nodeMass(3, 1)
    new = round(was, 9)
    ops.mass(3, new)
    ops.domainChange()
    _go(ops, 1)
    m = ops.nodeMass(3, 1)
    ops.wipeAnalysis()
    return [was, new, m, ops.nodeMass(3, 1), _added(ops, name)[3]]


@pytest.mark.parametrize("name", INTEGRATORS)
def test_a_mass_command_with_nearly_the_scaled_mass(name, tmp_path):
    """The new mass is the user's, also where it is the scaled one but for rounding. Before: 3.45 for 6.85 in the run, and
    0.05 for 3.45 at the end."""
    (was, new, m, end, added), _ = _child("next_to_the_scaled_mass", tmp_path, name=name)
    assert was != new and abs(was - new) < 1.0e-12 * new, "the deck shows nothing"
    assert m == new + added
    assert end == new


def deck_another_mass_before_the_restore(ops, tmp, name, how):
    """Save, `mass 3 0.9`, a set-up with it, restore of the save, no step in between. The analysis is kept."""
    def look():
        if how == "eigen":
            _eigen(ops, 1)
        else:
            ops.integrator(*INTEGRATORS[name])

    _start(ops, name, 0.05, tmp / "a")
    _go(ops, 20)
    written = _masses(ops)
    look()
    want = _go(ops, 40)
    _start(ops, name, 0.05, tmp / "b")
    _go(ops, 20)
    ops.save(1)
    ops.mass(3, 0.9)
    look()
    m = [_masses(ops)]
    ops.restore(1)
    m.append(_masses(ops))
    got = _go(ops, 40)
    m.append(_masses(ops))
    ops.wipeAnalysis()
    m.append(_masses(ops))
    return written, want, got, m


@pytest.mark.parametrize("how", ["eigen", "integrator"])
@pytest.mark.parametrize("name", INTEGRATORS)
def test_a_restore_after_a_look_at_another_mass(name, how, tmp_path):
    """The restore makes no new set-up here, because the model of the save is the present one: node 3 needs its added part at
    once, on another bare mass than at the last set-up. Without it: mass 0.05 for 3.45, 1e50 for 0.008 with
    CentralDifferenceSMS, return code 0. Before: the set-up had 0.9 for 4.3. The restore was right, with the added part in the
    database, but for the last digits at the end."""
    (written, want, got, m), _ = _child("another_mass_before_the_restore", tmp_path, name=name, how=how)
    bare = [0.05] * len(NODES)
    assert m[0][3] == pytest.approx(0.9 + written[3] - 0.05, rel=1.0e-12)
    assert m[1] == m[2] == written
    assert m[3] == bare
    assert got == want and "analyze failed" not in want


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


def deck_after_a_restore(ops, tmp, name):
    """What `nodeMass` and `eigen` see: after a restore that keeps the analysis, and after `wipeAnalysis`."""
    _model(ops, 0.05)
    right = _eigen(ops, 1)
    ops.database("File", str(tmp / "a"))
    _analysis(ops, name)
    ops.save(1)
    _go(ops, 20)
    written = _masses(ops)
    ops.restore(1)
    out = [right, written, _masses(ops), _eigen(ops, 1)]
    ops.wipeAnalysis()
    return out + [_masses(ops), _eigen(ops, 1)]


@pytest.mark.parametrize("name", INTEGRATORS)
def test_the_added_mass_is_there_until_wipe_analysis(name, tmp_path):
    """The analysis is there, and so is its added mass, also after a save from before the first step. For the eigenvalues of
    the model give `wipeAnalysis` first. Before: the bare masses after the restore, and -3.35 for 0.05 after `wipeAnalysis`."""
    (right, written, m, e, end, e_end), _ = _child("after_a_restore", tmp_path, name=name)
    assert m == written and m[3] > 1.0
    assert e[0] < 0.2 * right[0]
    assert end == [0.05] * len(NODES)
    assert e_end == right


# --------------------------------------------------------------------------- #
#  An integrator that outlives its analysis                                   #
# --------------------------------------------------------------------------- #

def deck_another_model(ops, tmp, name, scaled):
    """A model without mass scaling, after one with it in the same process, or alone."""
    if scaled:
        _model(ops, 0.05)
        _analysis(ops, name)
        _go(ops, 20)
        ops.system("BandGeneral")
        ops.analysis("Static")                             # deletes the transient analysis, not its integrator
        if ops.analyze(1) != 0 or ops.nodeMass(3, 1) < 1.0:
            raise RuntimeError("the deck shows nothing")
    _model(ops, 0.05)
    ops.database("File", str(tmp / "a"))
    ops.recorder("EnergyBalance", "-file", str(tmp / "e.txt"), "-time", "-v2", "-precision", 17)
    _newmark(ops)
    out = [_go(ops, 20)]
    ops.save(1001)
    out.append(_go(ops, 60))
    ops.restore(1001)
    out.append(_masses(ops))
    out.append(_go(ops, 60))
    ops.wipeAnalysis()
    out += [_masses(ops), _eigen(ops, 3)]
    ops.wipe()
    return out + [(tmp / "e.txt").read_text()]


@pytest.mark.parametrize("name", INTEGRATORS)
def test_the_added_mass_ends_with_the_model(name, tmp_path):
    """`restore` must not put the added mass of the model that is gone on the nodes of this one, and no KE_ms of it is left.
    Before: the masses were right, but the energy table had one column more, KE_ms of the old added mass."""
    r = {}
    for scaled in (False, True):
        (tmp_path / str(scaled)).mkdir()
        r[scaled], _ = _child("another_model", tmp_path / str(scaled), name=name, scaled=scaled)
    assert r[True] == r[False]
    assert "analyze failed" not in r[True][0] + r[True][1] + r[True][3]
    assert r[True][2] == r[True][4] == [0.05] * len(NODES)


def deck_static_in_between(ops, tmp, name):
    _model(ops, 0.05)
    right = _eigen(ops, 1)
    ops.database("File", str(tmp / "a"))
    _analysis(ops, name)
    ops.save(1)
    _go(ops, 20)
    m = [_masses(ops)]
    ops.analysis("Static")
    m.append(_masses(ops))
    ops.analysis("Transient")                              # takes the same integrator again
    run = _go(ops, 20)
    m.append(_masses(ops))
    ops.analysis("Static")
    ops.restore(1)
    m.append(_masses(ops))
    ops.wipeAnalysis()
    m.append(_masses(ops))
    e = _eigen(ops, 1)
    _analysis(ops, name)
    _go(ops, 5)
    m.append(_masses(ops))
    ops.wipeAnalysis()
    m.append(_masses(ops))
    _model(ops, 0.05)
    _analysis(ops, name)
    _go(ops, 20)
    ops.domainChange()
    return m, [_go(ops, 20), run], [right, e]


@pytest.mark.parametrize("name", INTEGRATORS)
def test_analysis_static_after_the_mass_scaling(name, tmp_path):
    """`analysis Static` keeps the added mass, `wipeAnalysis` takes it off. Before: 0.05 for 3.45 after the restore. The end was
    right by chance, because of that restore; test_classic_tcl_an_integrator_that_nobody_deletes has the same without one."""
    (m, (want, run), (right, e)), _ = _child("static_in_between", tmp_path, name=name)
    bare, written = [0.05] * len(NODES), m[0]
    assert written[3] > 1.0
    assert m == [written, written, written, written, bare, written, bare]
    assert run == want and "analyze failed" not in run
    assert e == right


def deck_consistent(ops, tmp, name, scaled):
    """The energy table of a model without mass scaling, after one with a consistent mass scaling in the same process, or alone."""
    if scaled:
        _model(ops, 0.05)
        _analysis(ops, name)
        if "analyze failed" in _go(ops, 20):
            raise RuntimeError("analyze failed")
        ops.system("BandGeneral")
        ops.analysis("Static")
        if ops.analyze(1) != 0:
            raise RuntimeError("the deck shows nothing")
    _model(ops, 0.05)
    ops.recorder("EnergyBalance", "-file", str(tmp / "e.txt"), "-time", "-v2", "-precision", 17)
    _newmark(ops)
    run = _go(ops, 20)
    ops.wipe()
    return [run, (tmp / "e.txt").read_text()]


@pytest.mark.parametrize("name", CONSISTENT)
def test_a_consistent_mass_scaling_ends_with_the_model(name, tmp_path):
    """It has no mass on the nodes, but the energy recorder asks for its part of the kinetic energy. Before: KE_ele of the next
    model was 0.0192 for 0.0106, and there was a column KE_ms."""
    r = {}
    for scaled in (False, True):
        (tmp_path / str(scaled)).mkdir()
        r[scaled], _ = _child("consistent", tmp_path / str(scaled), name=name, scaled=scaled)
    assert "analyze failed" not in r[False][0] and len(r[False][1].splitlines()) == 20
    assert r[True] == r[False]


# --------------------------------------------------------------------------- #
#  Others who read a node mass, change it and write it back                   #
# --------------------------------------------------------------------------- #

def deck_collapse(ops, tmp, name):
    """Four beams in a row, node mass 0.5. Element 2 goes in the run and takes half of its mass, 0.1, from its two nodes."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    for q in range(5):
        ops.node(q, float(q), 0.0, 0.0)
        ops.mass(q, 0.5, 0.5, 0.5, 0.01, 0.01, 0.01)
    for q in (0, 4):
        ops.fix(q, 1, 1, 1, 1, 1, 1)
    ops.uniaxialMaterial("Elastic", 1, 1.0e4)
    ops.section("Elastic", 1, 1.0e4, 0.04, 1.0e-3, 1.0e-3, 4.0e3, 1.0e-3)
    ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
    ops.beamIntegration("Lobatto", 1, 1, 3)
    for q in range(1, 5):
        ops.element("forceBeamColumn", q, q - 1, q, 1, 1, "-mass", 1.0)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    _analysis(ops, name)
    ops.integrator(*(0.5 if x == 0.02 else x for x in INTEGRATORS[name]))      # 0.02 scales nothing here
    rc = [ops.analyze(1, 1.0e-4)]
    m = [ops.nodeMass(2, 1)]
    ops.recorder("Collapse", "-ele", 2, "-sec", 1, "-crit", "maxStrain", -1.0, "-mass", 0.2,
                 "-file", str(tmp / "collapse.txt"), "-time")
    # after Collapse in the list, so its row of this step sees the masses that Collapse left
    ops.recorder("EnergyBalance", "-file", str(tmp / "e.txt"), "-time", "-v2", "-precision", 17)
    H.mark("columns")
    rc.append(ops.analyze(1, 1.0e-4))
    H.mark("end")
    v = [ops.nodeVel(q, 1) for q in range(5)]
    rc += [ops.analyze(1, 1.0e-4) for _ in range(2)]
    m.append(ops.nodeMass(2, 1))
    left = ops.getEleTags()
    ops.wipeAnalysis()
    end = [ops.nodeMass(q, 1) for q in range(5)]
    ops.wipe()
    return rc, left, m, end, v, [float(x) for x in (tmp / "e.txt").read_text().splitlines()[0].split()]


@pytest.mark.parametrize("name", INTEGRATORS)
def test_recorder_collapse_takes_mass_from_the_model(name, tmp_path):
    """The recorder reads a node mass, changes it and writes it back. Without the added mass being off meanwhile: 148.9 for 49.9
    in the run and 99.4 for 0.4 at the end. A recorder that comes after it has to see the added part in the step of the removal:
    KE_nod is the energy of the bare masses and KE_ms. Without it was 6.5e-7 for 1.6e-4 in one deck.
    Before, when the added part was subtracted at the end: right but for the last digits."""
    (rc, left, m, end, v, row), out = _child("collapse", tmp_path, name=name)
    assert rc == [0] * 4 and left == [1, 3, 4], "nothing was removed: the deck shows nothing"
    assert m == pytest.approx([99.5, 49.9], rel=1.0e-12)
    assert end == [0.5, 0.4, 0.4, 0.5, 0.5]
    columns = H.between(out, "columns").split("[model: ")[1].split("]")[0].split()
    e = dict(zip(columns, row[1:], strict=True))
    assert e["KE_ms"] > 0.0
    assert e["KE_nod"] == pytest.approx(e["KE_ms"] + sum(0.5 * a * b * b for a, b in zip(end, v)), rel=1.0e-12, abs=0.0)


def deck_one_direction(ops, tmp, name, how, nodes):
    """A cantilever of 6 beams, 3 DOFs in a node. Only the two translations get an added part. In the run the rotational mass of
    `nodes` becomes 0.03. Then the same without mass scaling, with bare and added mass given by hand."""
    def start(integrator, mass):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        for q in NODES:
            ops.node(q, float(q), 0.0)
            ops.mass(q, *mass)
        ops.fix(0, 1, 1, 1)
        ops.geomTransf("Linear", 1)
        for q in NODES[1:]:
            ops.element("elasticBeamColumn", q, q - 1, q, 0.5, 1.0e4, 0.02, 1, "-mass", 0.6)
        ops.timeSeries("Trig", 1, 0.0, 1.0e9, 0.1)
        ops.pattern("Plain", 1, 1)
        ops.load(6, 5.0, 10.0, 0.0)
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system("BandGeneral")
        ops.algorithm("Linear")
        ops.integrator(*(0.012 if x == 0.02 else x for x in integrator))
        ops.analysis("Transient")

    def go(n):
        out = []
        for _ in range(n):
            if ops.analyze(1, 0.002) != 0:
                raise RuntimeError("analyze failed")
            out += ops.nodeDisp(6)
        return out

    def masses():
        return [[ops.nodeMass(q, k) for k in (1, 2, 3)] for q in NODES]

    start(INTEGRATORS[name], (0.2, 0.2, 0.01))
    ops.database("File", str(tmp / "a"))
    for q in nodes:
        ops.parameter(q, "node", q, "mass", 3)
    run = go(20)
    out = {"run": masses()}
    for q in nodes:
        if how == "parameter":
            ops.updateParameter(q, 0.03)
        else:
            ops.mass(q, ops.nodeMass(q, 1), ops.nodeMass(q, 2), 0.03)
    out["changed"] = masses()
    ops.save(1)
    out["after the save"] = masses()
    ops.domainChange()
    run += go(40)
    out["next set-up"] = masses()
    ops.wipeAnalysis()
    out["end"] = masses()
    ops.restore(1)
    out["in the database"] = masses()

    start(PLAIN[name], (0.2, 0.2, 0.01))
    for q, m in zip(NODES, out["run"]):
        ops.mass(q, *m)
    want = go(20)
    for q in nodes:
        ops.mass(q, *out["run"][q][:2], 0.03)
    ops.domainChange()
    return out, run, want + go(40)


@pytest.mark.parametrize("nodes", [[3], [1, 2, 3, 4, 5, 6]], ids=["one node", "all nodes"])
@pytest.mark.parametrize("how", ["parameter", "mass"])
@pytest.mark.parametrize("name", INTEGRATORS)
def test_one_direction_of_a_node_mass_changed_in_the_run(name, how, nodes, tmp_path):
    """Each direction stands for itself. `parameter` writes one of them; `mass` writes the other two as `nodeMass` gives them, with
    the added part. Before: right, but the database had the added part. With one comparison for the whole node the added part of
    the other two stayed in the model: 0.44 for 0.32 in the run, 0.32 for 0.2 at the end, and for all nodes the displacement at
    the tip was 10 % off."""
    (m, run, want), _ = _child("one_direction", tmp_path, name=name, how=how, nodes=nodes)

    def with_rotation(mass):
        return [[*row[:2], 0.03 if q in nodes else 0.01] for q, row in zip(NODES, mass)]

    bare = [[0.2, 0.2, 0.01]] * len(NODES)
    assert all(row[0] == row[1] > 0.25 and row[2] == 0.01 for row in m["run"]), m["run"]
    assert m["changed"] == m["after the save"] == m["next set-up"] == with_rotation(m["run"])
    assert m["end"] == m["in the database"] == with_rotation(bare)
    assert max(map(abs, want)) > 1.0e-3
    assert H.off(run, want) <= CLOSE


BODY_NODES = {1: (0.0, 0.0), 2: (1.0, 0.0), 3: (1.0, 1.0), 4: (0.0, 1.0)}


def deck_rigid_body(ops, tmp, name, own):
    """Four nodes with mass `own` on twelve bars. A LadrunoRigidBody of the four nodes is made in the run and removed again.
    `own` None: as much as the mass scaling adds to each of them."""
    def model():
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        ops.uniaxialMaterial("Elastic", 1, 1.0e4)
        for q, (x, y) in BODY_NODES.items():
            ops.node(q, x, y, 1.0)
            ops.mass(q, own, own, own)
            ops.node(10 + q, x, y, 0.0)
            ops.fix(10 + q, 1, 1, 1)
        e = 0
        for by in (0, 1, 3):
            for q in BODY_NODES:
                e += 1
                ops.element("Truss", e, q, 11 + (q - 1 + by) % 4, 1.0, 1, "-rho", 0.6)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(1, 1.0, 2.0, 3.0)

    def analysis():
        ops.wipeAnalysis()
        ops.constraints("Transformation")
        ops.numberer("RCM")
        ops.system("BandGeneral")
        ops.algorithm("Linear")
        ops.integrator(*INTEGRATORS[name])
        ops.analysis("Transient")

    def go(n):
        out = []
        for _ in range(n):
            if ops.analyze(1, 0.003) != 0:
                raise RuntimeError("analyze failed")
            out.append([x for q in BODY_NODES for x in ops.nodeDisp(q)])
        return out

    def masses():
        return [ops.nodeMass(q, 1) for q in ops.getNodeTags() if q in BODY_NODES or q > 100]      # the body's own node is the last

    def body():
        ops.element("LadrunoRigidBody", 100, 4, *BODY_NODES)

    if own is None:
        own = 0.0
        model()
        analysis()
        go(1)
        own = masses()[0]
    out = {"own": own}

    model()
    analysis()
    go(10)
    out["before"] = masses()
    body()
    out["made"] = masses()
    out["run"] = go(20)
    out["with the body"] = masses()
    ops.remove("element", 100)
    out["removed"] = masses()
    go(5)
    out["without the body"] = masses()
    ops.wipeAnalysis()
    out["end"] = masses()

    model()                                                # the same with a new analysis for the body
    analysis()
    go(10)
    ops.wipeAnalysis()
    body()
    analysis()
    out["want"] = go(20)
    ops.wipeAnalysis()
    out["body, end"] = masses()
    ops.remove("element", 100)
    out["body, end, removed"] = masses()

    model()                                                # made and removed without a step between
    analysis()
    go(10)
    body()
    ops.remove("element", 100)
    out["at once"] = masses()
    ops.wipeAnalysis()
    out["at once, end"] = masses()
    return out


@pytest.mark.parametrize("own", [0.5, None], ids=["0.5", "the added part"])
@pytest.mark.parametrize("name", INTEGRATORS)
def test_a_rigid_body_made_and_removed_in_the_run(name, own, tmp_path):
    """The body takes the masses of its nodes and gives them back at its end: the bare ones. The added part stays on the nodes until
    the next set-up, which adds nothing at the nodes of a body. Before, for 0.5: 16.7 for 2.0 in the body, -3.68 for 0 at its nodes
    after the next set-up, and 4.18 for 0.5 at the end.
    A node mass equal to the added part: with the body the scaled mass of a node is the added part alone, and the body gives back
    the same number. That is the bare mass, and not the scaled one: 7.36, not 3.68, where the body is removed at once."""
    r, _ = _child("rigid_body", tmp_path, name=name, own=own)
    bare, scaled, body = r["own"], r["before"][0], r["body, end"][4]
    if own is None:
        assert scaled == 2.0 * bare, "the deck shows nothing"
    assert scaled - bare > 3.0 and r["before"] == [scaled] * 4
    assert body == 4.0 * bare
    assert r["made"][4] == body and r["made"][:4] == pytest.approx([scaled - bare] * 4, rel=1.0e-12)
    assert r["with the body"] == r["body, end"] == [0.0] * 4 + [body]
    assert r["run"] == r["want"] and max(map(abs, r["run"][-1])) > 1.0e-5
    assert r["without the body"] == r["at once"] == r["before"]
    assert r["removed"] == r["end"] == r["body, end, removed"] == r["at once, end"] == [bare] * 4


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


TCL_CHAIN = """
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
proc mass_ {name} {puts "$name [nodeMass 3 1]"}
"""

TCL = TCL_CHAIN + """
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


TCL_LOOK = TCL_CHAIN + """
proc look {how} {
    if {$how == "eigen"} {eigen -fullGenLapack 1} else {integrator INTEGRATOR}
}
foreach how {eigen integrator} {
    chain
    analysis_
    analyze 20 0.018
    look $how
    run "want-$how" 40
    chain
    database File $how
    analysis_
    analyze 20 0.018
    save 1
    mass 3 0.9
    look $how
    mass_ "other-$how"
    restore 1
    mass_ "back-$how"
    run "got-$how" 40
    wipeAnalysis
    mass_ "end-$how"
}
puts DECK-END
"""


@H.needs_tcl
@pytest.mark.parametrize("name", INTEGRATORS)
def test_classic_tcl_a_restore_after_a_look_at_another_mass(name, tmp_path):
    """As `test_a_restore_after_a_look_at_another_mass`. Without the added part at node 3 the process ended with
    CentralDifferenceSMS: `nodeDisp` prints into 40 characters, and the run had blown up."""
    out = H.tcl(TCL_LOOK.replace("INTEGRATOR", " ".join(map(str, INTEGRATORS[name]))), tmp_path)
    for how in ("eigen", "integrator"):
        v = {k: H.tcl_values(out, "%s-%s" % (k, how)) for k in ("want", "other", "back", "got", "end")}
        assert v["other"] == pytest.approx([0.9 + v["want"][4] - 0.05], rel=1.0e-12)
        assert v["got"] == v["want"] and v["want"][0] == 0
        assert v["back"][0] == v["want"][4] > 1.0
        assert v["end"] == [0.05]


TCL_CONSISTENT = TCL_CHAIN + """
proc lose {} {
    chain
    analysis_
    analyze 20 0.018
    integrator LoadControl 0.0
    system BandGeneral
    analysis Static
    analyze 1
}
proc table {file} {
    recorder EnergyBalance -file $file -time -v2 -precision 17
    constraints Plain; numberer Plain; system BandGeneral; algorithm Linear
    integrator Newmark 0.5 0.25
    analysis Transient
    analyze 20 0.018
    wipe
}
chain; table alone.txt
lose; chain; table wipe.txt
lose; wipeAnalysis; table wipeAnalysis.txt
lose; table integrator.txt
puts DECK-END
"""


@H.needs_tcl
@pytest.mark.parametrize("name", CONSISTENT)
def test_classic_tcl_a_consistent_mass_scaling_that_nobody_ends(name, tmp_path):
    """`wipe`, `wipeAnalysis` and another transient `integrator`. Before: a column KE_ms in all three tables."""
    H.tcl(TCL_CONSISTENT.replace("INTEGRATOR", " ".join(map(str, CONSISTENT[name]))), tmp_path)
    t = {f.stem: [line.split() for line in f.read_text().splitlines()] for f in tmp_path.glob("*.txt")}
    assert len(t) == 4 and {len(v) for v in t.values()} == {20}
    assert t["wipe"] == t["alone"]
    assert {k: {len(row) for row in v} for k, v in t.items()} == dict.fromkeys(t, {len(t["alone"][0])})


TCL_LOST = TCL_CHAIN + """
proc lose {} {
    chain
    analysis_
    analyze 20 0.018
    integrator LoadControl 0.0
    system BandGeneral
    analysis Static
    analyze 1
}
lose
mass_ S1
wipeAnalysis
mass_ S2
analysis_
analyze 5 0.018
mass_ S3
wipeAnalysis
mass_ S4
lose
integrator INTEGRATOR
mass_ I1
system Diagonal
analysis Transient
analyze 5 0.018
mass_ I2
wipeAnalysis
mass_ I3
lose
catch {integrator NoSuchIntegrator}
mass_ R1
analysis Transient
wipeAnalysis
mass_ R2
lose
chain
database File a
constraints Plain; numberer Plain; system BandGeneral; algorithm Linear
integrator Newmark 0.5 0.25
analysis Transient
analyze 20 0.018
save 1
run N1 60
restore 1
mass_ N2
run N3 60
puts DECK-END
"""


@H.needs_tcl
@pytest.mark.parametrize("name", INTEGRATORS)
def test_classic_tcl_an_integrator_that_nobody_deletes(name, tmp_path):
    """S: `wipeAnalysis` after `analysis Static`. I: another integrator after it; the old one is lost there. R: the same with an
    integrator that is refused, so the old one stays. N: `wipe` and a model without mass scaling, which `restore` must not
    give the old added mass. Before: 3.45 for 0.05 in S2, S4, I1 and I3, 6.85 for 3.45 in S3 and I2. N was right."""
    out = H.tcl(TCL_LOST.replace("INTEGRATOR", " ".join(map(str, INTEGRATORS[name]))), tmp_path)
    v = {k: H.tcl_values(out, k) for k in ("S1", "S2", "S3", "S4", "I1", "I2", "I3", "R1", "R2", "N1", "N2", "N3")}
    assert v["S1"][0] > 1.0
    assert v["S3"] == v["I2"] == v["R1"] == v["S1"]
    assert v["S2"] == v["S4"] == v["I1"] == v["I3"] == v["R2"] == v["N2"] == [0.05]
    assert v["N1"][0] == 0 and abs(v["N1"][1]) > 1.0e-4
    assert v["N3"] == v["N1"] and v["N1"][4] == 0.05


TCL_ONE_DIRECTION = """
proc start {m} {
    wipe
    model basic -ndm 2 -ndf 3
    for {set q 0} {$q < 7} {incr q} {node $q [expr double($q)] 0.0; eval mass $q $m 0.01}
    fix 0 1 1 1
    geomTransf Linear 1
    for {set q 1} {$q < 7} {incr q} {element elasticBeamColumn $q [expr $q - 1] $q 0.5 1.0e4 0.02 1 -mass 0.6}
    timeSeries Trig 1 0.0 1.0e9 0.1
    pattern Plain 1 1 {load 6 5.0 10.0 0.0}
    for {set q 1} {$q < 7} {incr q} {parameter $q node $q mass 3}
    constraints Plain; numberer Plain; system BandGeneral; algorithm Linear
}
proc run {name} {
    global m
    analysis Transient
    puts "$name-rc [analyze 20 0.002]"
    set m "[nodeMass 3 1] [nodeMass 3 2]"
    puts "$name-run $m [nodeMass 3 3]"
    for {set q 1} {$q < 7} {incr q} {updateParameter $q 0.03}
    domainChange
    puts "$name-rc2 [analyze 40 0.002]"
    puts "$name-next [nodeMass 3 1] [nodeMass 3 2] [nodeMass 3 3]"
    puts "$name-tip [nodeDisp 6 2]"
    wipeAnalysis
    puts "$name-end [nodeMass 3 1] [nodeMass 3 2] [nodeMass 3 3]"
}
start "0.2 0.2"
integrator SCALED
run scaled
start $m
# nodes 0 and 6 have half of the added part of the others, and 0 is fixed
mass 6 [expr 0.5*([lindex $m 0] + 0.2)] [expr 0.5*([lindex $m 1] + 0.2)] 0.01
integrator PLAIN
run plain
puts DECK-END
"""


@H.needs_tcl
@pytest.mark.parametrize("name", INTEGRATORS)
def test_classic_tcl_one_direction_of_a_node_mass(name, tmp_path):
    """As `test_one_direction_of_a_node_mass_changed_in_the_run`, for all nodes and `parameter`. Right before the repair too."""
    scaled = " ".join(str(0.012 if x == 0.02 else x) for x in INTEGRATORS[name])
    out = H.tcl(TCL_ONE_DIRECTION.replace("SCALED", scaled).replace("PLAIN", " ".join(map(str, PLAIN[name]))), tmp_path)
    v = {(k, j): H.tcl_values(out, "%s-%s" % (k, j))
         for k in ("scaled", "plain") for j in ("rc", "rc2", "run", "next", "tip", "end")}
    assert v["scaled", "rc"] == v["scaled", "rc2"] == v["plain", "rc"] == v["plain", "rc2"] == [0.0]
    assert v["scaled", "run"][0] > 0.25 and v["scaled", "run"][2] == 0.01
    assert v["scaled", "next"] == v["plain", "next"] == v["scaled", "run"][:2] + [0.03]
    assert v["scaled", "end"] == [0.2, 0.2, 0.03]
    assert abs(v["plain", "tip"][0]) > 1.0e-3
    assert v["scaled", "tip"] == pytest.approx(v["plain", "tip"], rel=1.0e-10)


TCL_SMALL_MASSES = """
proc masses {q} {
    set m {}
    for {set k 1} {$k <= NDF} {incr k} {lappend m [nodeMass $q $k]}
    return [join $m]
}
proc start {translations} {
    wipe
    model basic -ndm NDM -ndf NDF
    for {set q 0} {$q < 7} {incr q} {node $q [expr double($q)] OFFSET; eval mass $q $translations ROTATIONS}
    fix 0 FIXED
    geomTransf Linear 1 AXIS
    for {set q 1} {$q < 7} {incr q} {element elasticBeamColumn $q [expr $q - 1] $q SECTION 1 -mass 6.0e-7}
    timeSeries Trig 1 0.0 1.0e9 0.1
    pattern Plain 1 1 {load 6 FORCES}
    constraints Plain; numberer Plain; system BandGeneral; algorithm Linear
}
proc run {name} {
    global inner tip
    analysis Transient
    puts "$name-rc [analyze 20 0.002]"
    puts "$name-run [masses 3]"
    set inner [lrange [masses 3] 0 [expr NDM - 1]]
    set tip [lrange [masses 6] 0 [expr NDM - 1]]
    for {set q 1} {$q < 7} {incr q} {eval mass $q [lrange [masses $q] 0 end-1] 3.0e-8}
    domainChange
    puts "$name-rc2 [analyze 40 0.002]"
    puts "$name-next [masses 3]"
    puts "$name-tip [nodeDisp 6 2]"
    wipeAnalysis
    puts "$name-end [masses 3]"
}
start "BARE"
integrator SCALED
run scaled
start $inner
eval mass 6 $tip ROTATIONS
integrator PLAIN
run plain
puts DECK-END
"""
SMALL_FRAMES = {                                           # the beams have mass in the translations only
    "2D": {"NDM": "2", "NDF": "3", "OFFSET": "0.0", "FIXED": "1 1 1", "AXIS": "", "SECTION": "0.5 1.0e-2 0.02",
           "BARE": "2.0e-7 2.0e-7", "ROTATIONS": "1.0e-8", "FORCES": "5.0e-6 1.0e-5 0.0"},
    "3D": {"NDM": "3", "NDF": "6", "OFFSET": "0.0 0.0", "FIXED": "1 1 1 1 1 1", "AXIS": "0.0 0.0 1.0",
           "SECTION": "0.5 1.0e-2 4.0e-3 0.03 0.02 0.01", "BARE": "2.0e-7 2.0e-7 2.0e-7",
           "ROTATIONS": "1.0e-8 1.0e-8 1.0e-8", "FORCES": "5.0e-6 1.0e-5 0.0 0.0 0.0 0.0"},
}


@H.needs_tcl
@pytest.mark.parametrize("frame", SMALL_FRAMES)
@pytest.mark.parametrize("name", INTEGRATORS)
def test_classic_tcl_small_masses_read_and_written_back(name, frame, tmp_path):
    """As the test before, with masses times 1e-6 (N, mm, t), and `mass` with what `nodeMass` prints for all directions but the
    last one. Classic Tcl prints 20 decimals, so 3.2e-7 comes back with other last digits; the added part has to be taken off all
    the same. Before: right. Where only the very same number was taken for the scaled one, the added part was there twice:
    4.4e-7 for 3.2e-7 in the run, 3.2e-7 for 2.0e-7 at the end, and the displacement at the tip was 10 % off."""
    deck = TCL_SMALL_MASSES.replace("SCALED", " ".join(str(0.012 if x == 0.02 else x) for x in INTEGRATORS[name]))
    for key, value in {**SMALL_FRAMES[frame], "PLAIN": " ".join(map(str, PLAIN[name]))}.items():
        deck = deck.replace(key, value)
    out = H.tcl(deck, tmp_path)
    v = {(k, j): H.tcl_values(out, "%s-%s" % (k, j))
         for k in ("scaled", "plain") for j in ("rc", "rc2", "run", "next", "tip", "end")}
    n = int(SMALL_FRAMES[frame]["NDM"])
    assert v["scaled", "rc"] == v["scaled", "rc2"] == v["plain", "rc"] == v["plain", "rc2"] == [0.0]
    assert min(v["scaled", "run"][:n]) > 2.5e-7 and v["scaled", "run"][n:] == [1.0e-8] * (len(v["scaled", "run"]) - n)
    assert v["scaled", "next"] == v["scaled", "run"][:-1] + [3.0e-8]
    assert v["scaled", "end"] == [2.0e-7] * n + [1.0e-8] * (len(v["scaled", "run"]) - n - 1) + [3.0e-8]
    assert abs(v["plain", "tip"][0]) > 1.0e-3
    assert v["scaled", "tip"] == pytest.approx(v["plain", "tip"], rel=1.0e-10)
