"""WP-1389: a recorder must survive the removal of an element that it records.

The element recorders keep Response objects that point into the elements they were made by. `remove element` deletes the
element, so the next record() read freed memory: the process died (Windows: access violation, Linux: exit 139), or it
wrote whatever was there. The repair (SRC/recorder/LadrunoRecordedElements) drops the responses of an element that has
left the Domain, keeps its columns, writes nan there, and says so once.

Every case runs in a child process: a crash is a failed test and does not take pytest with it. The model is a fan of
five trusses on one free node, so that any three of them can go. The child reports what `eleResponse` says after each
step; the file must say the same, to the last digit, for every element that is there.

Cases through the classic Tcl program cover the recorders that OpenSeesPy has no command for (NormElement,
NormEnvelopeElement, ElementRMS, ElementDamage). There a run that ends at the removal is the reference for what the
columns of the removed element must keep.
"""
from __future__ import annotations

import json
import math
import os
import re
import struct
import subprocess
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _engine import NOT_BUILT, bind_worktree_engine, engine_dir   # noqa: E402
from _tcl_exe import tcl_exe                                      # noqa: E402

pytestmark = pytest.mark.zone_a
NAN = float("nan")
FACTORS = [0.0, 1.0, -0.5, 2.0, -3.0, 2.5, 4.0, -1.0, -5.0, 3.0, 6.0]   # the load at t = 0, 0.1, 0.2, ...


# ---------------------------------------------------------------- the child
class Model:
    """Trusses 1..5 from fixed nodes to node 2; quad nodes 21..24 for a new element of another type."""

    def __init__(self, ops):
        self.ops, self.log, self.resp = ops, [], ("force",)
        ops.wipe()
        self.build()

    def build(self):
        ops = self.ops
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.node(2, 1.0, 0.0)
        for k, y in enumerate((0.0, 1.0, -1.0, 2.0, -2.0), start=1):
            ops.node(10 + k, 0.0, y)
            ops.fix(10 + k, 1, 1)
        for n, (x, y) in enumerate(((0.0, 5.0), (1.0, 5.0), (1.0, 6.0), (0.0, 6.0)), start=21):
            ops.node(n, x, y)
            ops.fix(n, 1, 1)
        ops.uniaxialMaterial("Elastic", 1, 1000.0)
        ops.nDMaterial("ElasticIsotropic", 5, 1000.0, 0.2)
        for k in range(1, 6):
            self.truss(k)
        ops.timeSeries("Path", 1, "-dt", 0.1, "-values", *FACTORS)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 1.0, 0.5)

    def analysis(self):
        ops = self.ops
        ops.system("BandGen")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.integrator("LoadControl", 0.1)
        ops.algorithm("Linear")
        ops.analysis("Static")

    def truss(self, k):
        self.ops.element("truss", k, 10 + k, 2, 0.5 + 0.25 * k, 1)

    def note(self):
        ops = self.ops
        there = ops.getEleTags()
        self.log.append([ops.getTime(), {e: list(ops.eleResponse(e, *self.resp)) for e in (1, 2, 3) if e in there}])

    def step(self, n=1):
        for _ in range(n):
            assert self.ops.analyze(1) == 0
            self.note()

    def record(self, kind, name, *opts, eles=(1, 2, 3), stream="-file"):
        return self.ops.recorder(kind, stream, name, *opts, "-ele", *eles, *self.resp)


def remove(m, *tags):
    for t in tags:
        m.ops.remove("ele", t)


def case_element(m, stream="-file", opts=(), gone=(2,), resp=("force",), again=None, name="o.txt"):
    """Two steps, the removal, three steps; `again` makes a new element with tag 2."""
    m.resp = tuple(resp)
    m.analysis()
    tag = m.record("Element", name, *opts, stream=stream)
    m.step(2)
    remove(m, *gone)
    if again == "truss":
        m.truss(2)
    elif again == "quad":
        m.ops.element("quad", 2, 21, 22, 23, 24, 1.0, "PlaneStrain", 5)
    elif again == "zeroLength":
        m.ops.element("zeroLength", 2, 12, 11, "-mat", 1, "-dir", 1)
    m.step(3)
    return {"tag": tag}


def case_twice(m):
    """Two recorders with two responses; elements 2, then 3, then 1 removed in three stages, one of them comes back."""
    m.analysis()
    tags = [m.record("Element", "o.txt", "-time", "-precision", 17),
            m.ops.recorder("Element", "-file", "p.txt", "-precision", 17, "-ele", 1, 2, 3, "axialForce")]
    m.step(2)
    remove(m, 2)
    m.step(1)
    remove(m, 3)
    m.step(1)
    m.truss(3)
    m.step(1)
    remove(m, 1)
    m.step(2)
    return {"tags": tags}


def case_no_analysis(m):
    """`record` straight after the removal: no analysis step has told anybody that the domain changed."""
    m.analysis()
    tag = m.record("Element", "o.txt", "-time", "-precision", 17)
    etag = m.record("EnvelopeElement", "e.txt", "-precision", 17)
    m.step(2)
    remove(m, 2)
    m.ops.record()
    m.note()
    m.ops.record()
    m.note()
    return {"tag": tag, "etag": etag}


def case_before_first(m):
    """Removed before the recorder ever recorded: no columns, as for a tag that never existed."""
    m.analysis()
    m.record("Element", "o.txt", "-time", "-precision", 17)
    remove(m, 2)
    m.step(2)


def case_wipe(m):
    m.analysis()
    m.record("Element", "o.txt", "-time", "-precision", 17)
    m.record("EnvelopeElement", "e.txt", "-precision", 17)
    m.step(2)
    remove(m, 2)


def case_remove_recorder(m):
    m.analysis()
    a = m.record("Element", "o.txt", "-time", "-precision", 17)
    b = m.record("EnvelopeElement", "e.txt", "-precision", 17)
    m.step(2)
    remove(m, 2)
    m.ops.remove("recorder", a)
    m.ops.remove("recorder", b)
    m.step(1)


def case_envelope(m, opts=(), again=None, reset=False):
    m.analysis()
    tag = m.record("EnvelopeElement", "e.txt", "-precision", 17, *opts)
    m.step(3)
    remove(m, 2)
    if again:
        m.truss(2)
    m.step(4)
    if reset:
        m.ops.reset()
        m.log.append("reset")
        m.step(2)
    return {"tag": tag}


def case_reset(m):
    m.analysis()
    m.record("Element", "o.txt", "-time", "-precision", 17)
    m.step(2)
    remove(m, 2)
    m.ops.reset()
    m.step(3)


def case_reset_before_first(m):
    """`reset` with an envelope that has recorded nothing yet."""
    m.analysis()
    m.record("EnvelopeElement", "e.txt", "-precision", 17)
    remove(m, 2)
    m.ops.reset()
    m.step(2)


def case_restore_in_place(m):
    """The model saved is the model that is there: restore keeps the recorders, before and after a removal."""
    m.analysis()
    m.record("Element", "o.txt", "-time", "-precision", 17)
    m.ops.database("File", "db")
    m.step(1)
    m.ops.save(1)
    m.step(1)
    m.ops.restore(1)
    m.step(1)
    remove(m, 2)
    m.step(1)
    m.ops.save(2)
    m.step(1)
    m.ops.restore(2)
    m.step(2)


def case_restore_rebuilds(m):
    """The saved model still has element 2: restore rebuilds the Domain and deletes the recorders with the old one."""
    m.analysis()
    m.record("Element", "o.txt", "-time", "-precision", 17)
    m.record("EnvelopeElement", "e.txt", "-precision", 17)
    m.ops.database("File", "db")
    m.step(2)
    m.ops.save(1)
    remove(m, 2)
    m.step(1)
    m.ops.restore(1)
    m.log.append("restore")
    m.record("Element", "p.txt", "-time", "-precision", 17)
    m.step(2)
    remove(m, 2)
    m.step(1)


def case_collapse(m):
    """`recorder Collapse` takes the element out of the Domain itself, inside the commit of a step."""
    ops = m.ops
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(2, 0.0, 0.0, 3.0)
    for k, x in ((1, -1.0), (2, 0.0), (3, 1.0)):
        ops.node(10 + k, x, 0.0, 0.0)
        ops.fix(10 + k, 1, 1, 1, 1, 1, 1)
    ops.section("Elastic", 1, 1000.0, 1.0, 0.1, 0.2, 400.0, 0.1)
    ops.geomTransf("Linear", 1, 0.0, 1.0, 0.0)
    ops.beamIntegration("Lobatto", 1, 1, 3)
    for k in (1, 2, 3):
        ops.element("forceBeamColumn", k, 10 + k, 2, 1, 1)
    ops.timeSeries("Path", 1, "-dt", 0.1, "-values", *FACTORS)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0, 0.5, 2.0, 0.0, 0.0, 0.0)
    m.analysis()
    ops.algorithm("Newton")
    ops.test("NormDispIncr", 1e-10, 10)
    tag = m.record("Element", "o.txt", "-time", "-precision", 17)
    m.step(2)
    ops.recorder("Collapse", "-ele", 2, "-sec", 1, "-crit", "maxStrain", -1.0, "-file", "collapse.txt")
    m.step(1)        # the Element recorder writes, then the Collapse recorder removes element 2
    m.step(2)
    return {"tag": tag, "left": sorted(ops.getEleTags())}


def case_mesh(m):
    """`remesh` clears the elements of a mesh and makes new ones (Mesh::clearEles; the PFEM route)."""
    ops = m.ops
    for k, (x, y) in enumerate(((3.0, 0.0), (4.0, 0.0), (4.0, 1.0), (3.0, 1.0)), start=31):
        ops.node(k, x, y)
    for k in range(4):
        ops.mesh("line", 1 + k, 2, 31 + k, 31 + (k + 1) % 4, -1, 2, 2.0)
    before = set(ops.getEleTags())
    ops.mesh("tri", 5, 4, 1, 2, 3, 4, -1, 2, 2.0, "tri31", 1.0, "PlaneStrain", 5)
    made = sorted(set(ops.getEleTags()) - before)
    ops.fix(31, 1, 1)
    ops.fix(32, 1, 1)
    ops.load(33, 1.0, 0.0)
    m.analysis()
    tag = ops.recorder("Element", "-file", "o.txt", "-precision", 17, "-ele", 1, *made, "force")
    m.step(2)
    nodes = set(ops.getNodeTags())
    ops.remesh(2.0)
    for n in set(ops.getNodeTags()) - nodes:            # pressure nodes that no element here uses
        ops.fix(n, *[1] * ops.getNDF(n)[0])
    new = sorted(set(ops.getEleTags()) - before)
    m.step(2)
    return {"tag": tag, "made": made, "new": new}


def case_vtkhdf(m):
    ops = m.ops
    for t, x in ((31, 3.0), (32, 4.0), (33, 5.0)):
        ops.node(t, x, 5.0)
        ops.node(t + 10, x, 6.0)
        ops.fix(t, 1, 1)
    ops.element("SSPquad", 7, 31, 32, 42, 41, 5, "PlaneStrain", 1.0)
    ops.element("SSPquad", 8, 32, 33, 43, 42, 5, "PlaneStrain", 1.0)
    ops.load(42, 1.0, 0.0)
    m.analysis()
    tag = ops.recorder("VTKHDF", "o.vtkhdf", "disp", "stress2D3")
    s = []
    for k in range(5):
        if k == 2:
            ops.remove("ele", 8)
            ops.fix(43, 1, 1)
        m.step(1)
        s.append({e: list(ops.eleResponse(e, "stress2D3")) for e in (7, 8) if e in ops.getEleTags()})
    return {"tag": tag, "stress": s}


def child(argv):
    ops = bind_worktree_engine(engine_dir())
    name, kwargs = argv[0], json.loads(argv[1])
    m = Model(ops)
    out = globals()["case_" + name](m, **kwargs) or {}
    out["log"] = m.log
    ops.wipe()                       # closes the files
    print("RESULT " + json.dumps(out), flush=True)


# --------------------------------------------------------------- the parent
def _env():
    return dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", LADRUNO_THREADS="1", LADRUNO_OPENSEES_QUIET="1")


def _run(tmp_path, case, **kwargs):
    if engine_dir() is None:
        pytest.skip(NOT_BUILT)
    p = subprocess.run([sys.executable, os.path.abspath(__file__), case, json.dumps(kwargs)], cwd=tmp_path, env=_env(),
                       capture_output=True, text=True, errors="replace", timeout=120)
    got = [x for x in p.stdout.splitlines() if x.startswith("RESULT ")]
    assert p.returncode == 0 and got, (
        f"the process ended with {p.returncode & 0xffffffff:#x}\n{p.stdout[-1500:]}\n{p.stderr[-3000:]}")
    res = json.loads(got[0][7:])
    res["log"] = [x if isinstance(x, str) else [x[0], {int(k): v for k, v in x[1].items()}] for x in res["log"]]
    res["err"] = p.stderr + p.stdout
    return res


def _table(path):
    text = path.read_text()
    sep = "," if path.suffix == ".csv" else None
    return [[float(x) for x in line.split(sep) if x.strip()] for line in text.splitlines() if line.strip()]


def _same(a, b):
    return a == b or (math.isnan(a) and math.isnan(b))


def _check(got, want):
    assert len(got) == len(want), (len(got), len(want))
    for i, (g, w) in enumerate(zip(got, want)):
        assert len(g) == len(w), f"row {i}: {len(g)} columns, not {len(w)}"
        assert all(_same(x, y) for x, y in zip(g, w)), f"row {i}:\n{g}\n{w}"


def _rows(log, ncol=4, gone=None, time=True, pick=None):
    """The rows the file must have: what eleResponse said, nan for an element that is not there.
    `gone` = {tag: index in the log from which a (new) element with this tag does not count}."""
    out = []
    for i, (t, r) in enumerate(log):
        row = [t] if time else []
        for e in (1, 2, 3):
            v = None if gone and i >= gone.get(e, 10 ** 9) else r.get(e)
            v = [NAN] * ncol if v is None else v
            row += v if pick is None else [v[j] for j in pick]
        out.append(row)
    return out


def _told(res, kind, tag, ele):
    """One warning for the element: with the recorder, its tag and the element."""
    n = len(re.findall(rf"WARNING recorder {kind} \(tag {tag}\): element {ele} was removed", res["err"]))
    assert n == 1, f"{n} warnings for element {ele} of recorder {kind} {tag}\n{res['err'][-3000:]}"


def _not_told(res):
    assert "was removed" not in res["err"], res["err"][-3000:]


P17 = ("-precision", 17)


@pytest.mark.parametrize("gone", [(2,), (1,), (3,), (1, 2, 3)], ids=lambda g: "remove" + "".join(map(str, g)))
def test_element(tmp_path, gone):
    r = _run(tmp_path, "element", opts=("-time",) + P17, gone=gone)
    _check(_table(tmp_path / "o.txt"), _rows(r["log"]))
    for e in gone:
        _told(r, "Element", r["tag"], e)
    assert r["err"].count("was removed") == len(gone)


@pytest.mark.parametrize("again", ["truss", "zeroLength", "quad"])
def test_element_new_element_with_the_tag(tmp_path, again):
    """Another element: other type, other number of components (quad: 8, truss: 4). It does not take the columns over."""
    r = _run(tmp_path, "element", opts=("-time",) + P17, again=again)
    assert 2 in r["log"][-1][1]                     # the new element is there and answers
    _check(_table(tmp_path / "o.txt"), _rows(r["log"], gone={2: 2}))
    _told(r, "Element", r["tag"], 2)


def test_element_no_time(tmp_path):
    r = _run(tmp_path, "element", opts=P17)
    _check(_table(tmp_path / "o.txt"), _rows(r["log"], time=False))


def test_element_dof(tmp_path):
    r = _run(tmp_path, "element", opts=("-time", "-dof", 1, 3) + P17)
    _check(_table(tmp_path / "o.txt"), _rows(r["log"], pick=(0, 2)))


def test_element_dT(tmp_path):
    """-dT 0.2 writes the steps 1, 3 and 5; the removal is between two of them."""
    r = _run(tmp_path, "element", opts=("-time", "-dT", 0.2) + P17)
    _check(_table(tmp_path / "o.txt"), _rows(r["log"])[::2])
    _told(r, "Element", r["tag"], 2)


def test_element_material_response(tmp_path):
    r = _run(tmp_path, "element", opts=("-time",) + P17, resp=("material", "1", "stressStrain"))
    _check(_table(tmp_path / "o.txt"), _rows(r["log"], ncol=2))


@pytest.mark.parametrize("opts", [("-scientific",), ("-closeOnWrite",)], ids=lambda o: o[0][1:])
def test_element_file_options(tmp_path, opts):
    r = _run(tmp_path, "element", opts=("-time",) + P17 + opts)
    got = _table(tmp_path / "o.txt")
    want = _rows(r["log"])
    assert [len(x) for x in got] == [13] * 5
    for g, w in zip(got, want):
        assert all((math.isnan(a) and math.isnan(b)) or abs(a - b) <= 1e-12 * abs(b) for a, b in zip(g, w))


def test_element_csv(tmp_path):
    r = _run(tmp_path, "element", stream="-csv", name="o.csv", opts=("-time",) + P17)
    _check(_table(tmp_path / "o.csv"), _rows(r["log"]))


def test_element_binary(tmp_path):
    r = _run(tmp_path, "element", stream="-binary", name="o.bin", opts=("-time",))
    raw = (tmp_path / "o.bin").read_bytes()
    assert len(raw) == 5 * (13 * 8 + 1)                 # the stream ends each row with a newline
    v = struct.unpack("<" + "13dx" * 5, raw)
    _check([list(v[13 * i:13 * i + 13]) for i in range(5)], _rows(r["log"]))


def test_element_xml(tmp_path):
    """The header names 1 + 3*4 columns, each row has them, and no tag of a new element lands among the rows."""
    r = _run(tmp_path, "element", stream="-xml", name="o.xml", opts=("-time",) + P17, again="truss")
    text = (tmp_path / "o.xml").read_text()
    assert text.count("<ResponseType>") == 13
    body = re.search(r"<Data>(.*)</Data>", text, re.S).group(1)
    assert "<" not in body
    got = [[float(x) for x in line.split()] for line in body.splitlines() if line.strip()]
    want = _rows(r["log"], gone={2: 2})
    assert [len(x) for x in got] == [13] * 5
    for g, w in zip(got, want):
        assert all((math.isnan(a) and math.isnan(b)) or abs(a - b) <= 1e-5 * abs(b) for a, b in zip(g, w))


def test_element_in_stages_two_recorders(tmp_path):
    r = _run(tmp_path, "twice")
    gone = {2: 2, 3: 3, 1: 5}
    _check(_table(tmp_path / "o.txt"), _rows(r["log"], gone=gone))
    p = _table(tmp_path / "p.txt")
    assert [[math.isnan(x) for x in row] for row in p] == [[i >= gone[e] for e in (1, 2, 3)] for i in range(7)]
    for tag in r["tags"]:
        for e in (1, 2, 3):
            _told(r, "Element", tag, e)


def test_record_without_an_analysis(tmp_path):
    r = _run(tmp_path, "no_analysis")
    _check(_table(tmp_path / "o.txt"), _rows(r["log"]))
    _check(_table(tmp_path / "e.txt"), _envelope(r["log"], {2: 2}))
    _told(r, "Element", r["tag"], 2)
    _told(r, "EnvelopeElement", r["etag"], 2)


def test_removed_before_the_first_record(tmp_path):
    """As for a tag that never existed: no columns, and no warning."""
    r = _run(tmp_path, "before_first")
    want = [[t] + v[1] + v[3] for t, v in r["log"]]
    _check(_table(tmp_path / "o.txt"), want)
    _not_told(r)


@pytest.mark.parametrize("name", ["wipe", "remove_recorder"])
def test_removed_then_the_recorder_goes(tmp_path, name):
    r = _run(tmp_path, name)
    _check(_table(tmp_path / "o.txt"), _rows(r["log"][:2]))
    _check(_table(tmp_path / "e.txt"), _envelope(r["log"][:2], {}))
    _not_told(r)


def _envelope(log, gone, time=False):
    """min, max and largest absolute value of each column, over the steps that the element was there for."""
    rows = [[], [], []]
    for e in (1, 2, 3):
        part = [(t, v[e]) for i, (t, v) in enumerate(log) if i < gone.get(e, 10 ** 9) and e in v]
        for j in range(4):
            if not part:
                t3, v3 = (log[0][0],) * 3, (NAN,) * 3
            else:
                s = [(v[j], t) for t, v in part]
                lo, hi = min(s, key=lambda x: x[0]), max(s, key=lambda x: x[0])
                ab = max(((abs(v), t) for v, t in s), key=lambda x: x[0])
                v3, t3 = (lo[0], hi[0], ab[0]), (lo[1], hi[1], ab[1])
            for k in range(3):
                rows[k] += [t3[k], v3[k]] if time else [v3[k]]
    return rows


@pytest.mark.parametrize("again", [None, "truss"], ids=["gone", "replaced"])
@pytest.mark.parametrize("time", [False, True], ids=["plain", "time"])
def test_envelope_keeps_what_was_reached(tmp_path, time, again):
    r = _run(tmp_path, "envelope", opts=("-time",) if time else (), again=again)
    want = _envelope(r["log"], {2: 3}, time)
    # the later steps are larger: an envelope that went on would differ
    assert want != _envelope([[t, {**v, 2: v[1]}] for t, v in r["log"]], {}, time)
    _check(_table(tmp_path / "e.txt"), want)
    _told(r, "EnvelopeElement", r["tag"], 2)


def test_envelope_close_on_write(tmp_path):
    r = _run(tmp_path, "envelope", opts=("-closeOnWrite",))
    _check(_table(tmp_path / "e.txt")[-3:], _envelope(r["log"], {2: 3}))


def test_envelope_after_reset(tmp_path):
    """reset starts the envelope again; the removed element has no value in it."""
    r = _run(tmp_path, "envelope", reset=True)
    log = r["log"][r["log"].index("reset") + 1:]
    _check(_table(tmp_path / "e.txt"), _envelope(log, {2: 0}))


def test_reset_after_the_removal(tmp_path):
    r = _run(tmp_path, "reset")
    _check(_table(tmp_path / "o.txt"), _rows(r["log"]))


def test_reset_before_the_first_record(tmp_path):
    r = _run(tmp_path, "reset_before_first")
    want = [row[:4] + row[8:] for row in _envelope(r["log"], {})]
    _check(_table(tmp_path / "e.txt"), want)


def test_restore_in_place(tmp_path):
    r = _run(tmp_path, "restore_in_place")
    assert [round(t, 9) for t, _ in r["log"]] == [0.1, 0.2, 0.2, 0.3, 0.4, 0.4, 0.5]
    _check(_table(tmp_path / "o.txt"), _rows(r["log"]))


def test_restore_that_rebuilds_the_domain(tmp_path):
    r = _run(tmp_path, "restore_rebuilds")
    k = r["log"].index("restore")
    old, new = r["log"][:k], r["log"][k + 1:]
    _check(_table(tmp_path / "o.txt"), _rows(old))
    _check(_table(tmp_path / "e.txt"), _envelope(old, {2: 2}))
    _check(_table(tmp_path / "p.txt"), _rows(new))
    assert 2 in new[0][1] and 2 not in new[-1][1]


def test_removed_by_the_collapse_recorder(tmp_path):
    r = _run(tmp_path, "collapse")
    assert r["left"] == [1, 3]
    got, log = _table(tmp_path / "o.txt"), r["log"]
    log[2][1][2] = got[2][13:25]           # the step of the collapse: written before the element went
    assert not any(map(math.isnan, got[2]))
    _check(got, _rows(log, ncol=12))
    _told(r, "Element", r["tag"], 2)


def test_removed_by_remesh(tmp_path):
    r = _run(tmp_path, "mesh")
    got = _table(tmp_path / "o.txt")
    n = len(r["made"])
    assert n == 2 and len(r["new"]) == 2
    assert [len(x) for x in got] == [4 + 6 * n] * 4
    for i, row in enumerate(got):
        assert row[:4] == r["log"][i][1][1]
        assert [math.isnan(x) for x in row[4:]] == [i >= 2] * (6 * n)
    for e in r["made"]:
        _told(r, "Element", r["tag"], e)


def test_vtkhdf_cell_stress(tmp_path):
    h5py = pytest.importorskip("h5py")
    r = _run(tmp_path, "vtkhdf")
    with h5py.File(tmp_path / "o.vtkhdf", "r") as f:
        s = f["VTKHDF/CellData/stress2D3"][()]
    cells = s.reshape(5, -1, 3)
    for i, there in enumerate(r["stress"]):
        rows = [list(x) for x in cells[i]]
        for e in there:
            assert there[e] in rows, (i, e, there[e], rows)
        assert sum(all(map(math.isnan, x)) for x in rows) == (0 if i < 2 else 1), (i, rows)
    _told(r, "VTKHDF", r["tag"], 8)


# ------------------------------------------------- the classic Tcl program
_TCL = """
wipe
model basic -ndm 2 -ndf 2
node 2 1.0 0.0
foreach {k y} {1 0.0 2 1.0 3 -1.0 4 2.0 5 -2.0} { node [expr 10+$k] 0.0 $y; fix [expr 10+$k] 1 1 }
uniaxialMaterial Elastic 1 1000.0
foreach k {1 2 3 4 5} { element truss $k [expr 10+$k] 2 [expr 0.5+0.25*$k] 1 }
timeSeries Path 1 -dt 0.1 -values {%s}
pattern Plain 1 1 { load 2 1.0 0.5 }
system BandGen; numberer Plain; constraints Plain
integrator LoadControl 0.1; algorithm Linear; analysis Static
%s
if {[analyze 3] != 0} { puts "FAILED"; exit 3 }
%s
wipe
puts "DONE"
exit 0
"""
_GO_ON = "remove element 2\n%s\nif {[analyze 4] != 0} { puts \"FAILED\"; exit 3 }"


def _tcl(tmp_path, name, recorder, after, deck=_TCL):
    exe = tcl_exe()
    if exe is None:
        pytest.skip("the classic Tcl program is not built")
    d = tmp_path / name
    d.mkdir()
    (d / "deck.tcl").write_text(deck % (" ".join(map(str, FACTORS)), recorder, after))
    p = subprocess.run([exe, "deck.tcl"], cwd=d, env=_env(), capture_output=True, text=True, errors="replace",
                       timeout=120, stdin=subprocess.DEVNULL)
    err = p.stdout + p.stderr
    assert p.returncode == 0 and "DONE" in err, f"the process ended with {p.returncode & 0xffffffff:#x}\n{err[-3000:]}"
    return _table(d / "o.txt"), err


@pytest.mark.parametrize("again", ["", "element truss 2 12 2 1.0 1"], ids=["gone", "replaced"])
@pytest.mark.parametrize("kind,width", [("Element", 4), ("NormElement", 1)])
def test_tcl_steps(tmp_path, kind, width, again):
    """Before the removal as in a run without one; then nan for element 2, and for 1 and 3 what they have alone."""
    rec = f"recorder {kind} -file o.txt -precision 17 -time -ele %s force"
    got, err = _tcl(tmp_path, "got", rec % "1 2 3", _GO_ON % again)
    first, _ = _tcl(tmp_path, "first", rec % "1 2 3", "")
    alone, _ = _tcl(tmp_path, "alone", rec % "1 3", _GO_ON % again)
    w = width
    assert len(first) == 3 and len(alone) == 7
    _check(got, first + [a[:1 + w] + [NAN] * w + a[1 + w:] for a in alone[3:]])
    assert len(re.findall(rf"WARNING recorder {kind} \(tag \d+\): element 2 was removed", err)) == 1


@pytest.mark.parametrize("again", ["", "element truss 2 12 2 1.0 1"], ids=["gone", "replaced"])
@pytest.mark.parametrize("kind,width", [("EnvelopeElement", 4), ("NormEnvelopeElement", 1)])
def test_tcl_envelopes(tmp_path, kind, width, again):
    """The first row only: NormEnvelopeElement writes three rows of a table that has one."""
    rec = f"recorder {kind} -file o.txt -precision 17 -ele %s force"
    got, err = _tcl(tmp_path, "got", rec % "1 2 3", _GO_ON % again)
    first, _ = _tcl(tmp_path, "first", rec % "1 2 3", "")
    alone, _ = _tcl(tmp_path, "alone", rec % "1 3", _GO_ON % again)
    w = width
    assert first[0] != alone[0][:w] + first[0][w:2 * w] + alone[0][w:] or kind.startswith("Norm")
    _check(got[:1], [alone[0][:w] + first[0][w:2 * w] + alone[0][w:]])
    assert len(re.findall(rf"WARNING recorder {kind} \(tag \d+\): element 2 was removed", err)) == 1


def test_tcl_all_elements(tmp_path):
    """No -ele: every element of the model is recorded."""
    rec = "recorder Element -file o.txt -precision 17 -time axialForce"
    got, _ = _tcl(tmp_path, "got", rec, _GO_ON % "")
    assert [len(x) for x in got] == [6] * 7
    assert [[j for j, x in enumerate(row) if math.isnan(x)] for row in got] == [[]] * 3 + [[2]] * 4


def test_tcl_rms(tmp_path):
    """The root mean square of the steps that the element was there for, not of all steps."""
    rec = "recorder ElementRMS -file o.txt -precision 17 -ele %s axialForce"
    got, _ = _tcl(tmp_path, "got", rec % "2", _GO_ON % "")
    first, _ = _tcl(tmp_path, "first", rec % "2", "")
    assert got == first and got[0][0] > 0.0


def test_tcl_rms_of_more_elements_than_response_words(tmp_path):
    """The recorder used the element's place in the list as the place of a response word, and read past the words."""
    rec = "recorder ElementRMS -file o.txt -precision 17 -ele %s axialForce"
    whole, _ = _tcl(tmp_path, "whole", rec % "1 2 3 4 5", "")
    got, err = _tcl(tmp_path, "got", rec % "1 2 3 4 5", _GO_ON % "")
    alone = [_tcl(tmp_path, f"alone{k}", rec % k, _GO_ON % "")[0][0][0] for k in (1, 2, 3, 4, 5)]
    assert len(whole[0]) == 5 and min(whole[0]) > 0.0
    _check(got[:1], [alone])
    assert got[0][1] == whole[0][1]
    assert len(re.findall(r"WARNING recorder ElementRMS \(tag \d+\): element 2 was removed", err)) == 1


_TCL_DAMAGE = """
wipe
model basic -ndm 2 -ndf 3
node 1 0.0 0.0; node 2 0.0 1.0; fix 1 1 1 1
section Elastic 1 1000.0 1.0 0.1
geomTransf Linear 1
beamIntegration Legendre 1 1 3
element elasticForceBeamColumn 1 1 2 1 1
element elasticForceBeamColumn 2 1 2 1 1
timeSeries Path 1 -dt 0.1 -values {%s}
pattern Plain 1 1 { load 2 0.2 0.0 0.0 }
system BandGen; numberer Plain; constraints Plain
test NormDispIncr 1.0e-10 50
integrator LoadControl 0.1; algorithm Newton; analysis Static
damageModel Mehanny 1 1.0 1.0 1.0 1.0 -1.0
%s
if {[analyze 3] != 0} { puts "FAILED"; exit 3 }
%s
wipe
puts "DONE"
exit 0
"""


def test_tcl_damage(tmp_path):
    rec = "recorder ElementDamage 2 -time -file o.txt -section 1 -dof 1 -damage 1"
    got, err = _tcl(tmp_path, "got", rec, _GO_ON % "", deck=_TCL_DAMAGE)
    first, _ = _tcl(tmp_path, "first", rec, "", deck=_TCL_DAMAGE)
    assert [len(x) for x in got] == [2] * 7
    _check(got[:3], first)
    assert all(math.isnan(x[1]) for x in got[3:])
    assert len(re.findall(r"WARNING recorder ElementDamage \(tag \d+\): element 2 was removed", err)) == 1


if __name__ == "__main__":
    child(sys.argv[1:])
