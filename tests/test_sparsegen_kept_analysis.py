"""#1576: `system SparseGEN` with a kept analysis, after the model changed under it.

`SuperLU::setSize()` called `sp_preorder()` while `options.Fact` still said SamePattern from the last factorization.
`sp_preorder()` makes the elimination tree only for DOFACT, so the new system was factorized with the tree of the old
one, or with memory that was never set if it had grown. A second set-up on the same graph was enough: `domainChange`, or
`eigen` after a step, on a model that never changes. What followed was a wrong answer with return code 0 (`algorithm Linear`), a step that did not converge (`Newton`), a crash,
or a run that never came back. `-symm` failed at the second factorization even without a change: `dgstrf()` read a
`GlobalLU_t` that nobody had set.

Every run makes its analysis once and keeps it. SparseGEN has to give the displacements of UmfPack, which has a test of
its own for such changes (WP-197), and the static decks need reactions that balance the load. In the MPM decks the body
moves over the grid, so the active nodes, and with them the equations, change by themselves.

Each run is a process of its own with a time limit, because the fault could end the process or hang it. All of them
together take about 7 s on the Windows box.
"""
from __future__ import annotations

import functools
import json
import subprocess
import sys
from pathlib import Path

import pytest

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS))

pytestmark = pytest.mark.zone_a

LIMIT = 60.0                                            # seconds; a run takes less than one
TOL = 1.0e-9                                            # relative to the largest value
N = 12                                                  # elements in a row, and rows at the start


# --------------------------------------------------------------------------- #
#  The child                                                                  #
# --------------------------------------------------------------------------- #

class Mesh:
    """A block of quads on a fixed base, with one loaded node at mid height, so that rows can come and go on top."""

    def __init__(self, ops, spec):
        self.ops, self.n, self.skew = ops, spec.get("n", N), spec.get("skew", 0.1)
        self.top, self.loaded = -1, spec.get("loaded", self.n//2)
        self.eigen = [1.0]                              # until `modes`
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.nDMaterial("ElasticIsotropic", 1, 1.0e3, 0.3)
        ops.uniaxialMaterial("Elastic", 2, 1.0e3)
        for _ in range(self.n + 1):
            self.grow()
        for i in range(self.n + 1):
            ops.fix(self.tag(i, 0), 1, 1)
        ops.timeSeries(spec.get("series", "Linear"), 1)
        ops.pattern("Plain", 1, 1)
        ops.load(self.tag(self.n, self.loaded), 1.0, -2.0)

    def tag(self, i, j):
        return 1 + i + (self.n + 1)*j

    def grow(self):
        self.top += 1
        j, tag = self.top, self.tag
        for i in range(self.n + 1):
            self.ops.node(tag(i, j), float(i), j + self.skew*(i % 2))
        for i in range(self.n if j else 0):
            self.ops.element("quad", 1 + i + self.n*(j - 1), tag(i, j - 1), tag(i + 1, j - 1), tag(i + 1, j),
                             tag(i, j), 1.0, "PlaneStrain", 1, 0.0, 1.0)

    def shrink(self):
        for i in range(self.n):
            self.ops.remove("element", 1 + i + self.n*(self.top - 1))
        for i in range(self.n + 1):
            self.ops.remove("node", self.tag(i, self.top))
        self.top -= 1

    def link(self):
        """A truss between two far nodes: as many equations, another graph."""
        self.ops.element("truss", 10001, self.tag(0, 1), self.tag(self.n, self.n//2), 1.0, 2)

    def relink(self):
        """The truss goes and another comes: as many equations and as many entries, another graph."""
        self.ops.remove("element", 10001)
        self.ops.element("truss", 10001, self.tag(self.n, 1), self.tag(0, self.n//2), 1.0, 2)

    def signal(self):
        """The system is set up again, on the graph it has."""
        self.ops.domainChange()

    def modes(self):
        """The model stays as it is; `eigen` sets the system up again and solves with it."""
        self.eigen = self.ops.eigen(3)

    def nothing(self):
        pass

    def state(self, rc):
        ops = self.ops
        ops.reactions()
        return {"rc": rc, "size": ops.systemSize(), "time": ops.getTime(), "eigen": self.eigen,
                "u": [ops.nodeDisp(t, d) for t in sorted(ops.getNodeTags()) for d in (1, 2)],
                "reaction": sum(ops.nodeReaction(self.tag(i, 0), 2) for i in range(self.n + 1))}


def _mesh(ops, spec):
    mesh, static = Mesh(ops, spec), spec["analysis"] == "static"
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system(*spec["system"])
    if static:                                          # Linear: nothing but the result tells a wrong solution
        ops.algorithm("Linear")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
    else:
        ops.test("NormUnbalance", 1.0e-9, 20)
        ops.algorithm("Newton")
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")
    out = []
    for change in ("nothing", *spec["changes"]):
        getattr(mesh, change)()
        # two steps: a factorization of the new system, and one more of the same pattern
        rc = ops.analyze(2) if static else ops.analyze(2, 1.0)
        out.append(mesh.state(rc))
        print("SOLVED after %s, rc %s" % (change, rc), flush=True)
    return out


def _body(ops, spec):
    """An elastic block on the floor of an MPM grid, sheared by a strip that slides on its top."""
    quasi = spec["mode"] == "quasiStatic"
    dt = 0.1 if quasi else 0.01
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, 2.0e6, 0.25)
    ops.timeSeries("Linear", 7)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.25, "-cells", 8, 6, "-basis", "gimp")
    ops.mpm("mode", spec["mode"])
    ops.mpm("body", 1, "box", 0.0, 0.0, 1.5, 1.0, "-ppc", 2, "-mat", 1, "-rho", 1700.0)
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("fix", "xmin", "x")
    ops.mpm("gravity", 0.0, -9.81)
    if quasi:
        ops.mpm("timeSeries", 7)
    ops.mpm("gridvel", "foot", "box", 0.24, 0.99, 0.51, 1.01, "v", 0.4 if quasi else 4.0, 0.0,
            "translate", "x", "start", 0.0)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system(*spec["system"])
    ops.test("NormUnbalance", 1.0e-5, 40)
    ops.algorithm("Newton")
    if quasi:
        ops.integrator("LoadControl", dt)
        ops.analysis("Static")
    else:
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")
    out = []
    for step in range(12):
        rc = ops.mpm("analyze", 1, dt)
        out.append({"rc": rc, "size": ops.systemSize(), "x": list(ops.mpm("particleData", "x")),
                    "sig": list(ops.mpm("particleData", "sig"))})
        print("SOLVED step %d, rc %s" % (step + 1, rc), flush=True)
    return out


def child(spec):
    from _testbed import ops
    out = (_body if "mode" in spec else _mesh)(ops, spec)
    ops.wipe()
    print("JSON " + json.dumps(out), flush=True)


# --------------------------------------------------------------------------- #
#  The gates                                                                  #
# --------------------------------------------------------------------------- #

@functools.lru_cache(maxsize=None)
def _run(text):
    from _testbed import ops
    from _testbed.subprocess_run import pinned_child
    spec = json.loads(text)
    if "mode" in spec and not hasattr(ops, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
    args, env = pinned_child(["-u", str(Path(__file__).resolve()), text])
    try:
        p = subprocess.run(args, env=env, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           text=True, encoding="utf-8", errors="replace", timeout=LIMIT)
        rc, said = p.returncode, p.stdout
    except subprocess.TimeoutExpired as exc:
        rc, said = "no end after %g s" % LIMIT, exc.stdout or ""
    said = said if isinstance(said, str) else said.decode("utf-8", "replace")
    if rc != 0:
        solved = [s for s in said.splitlines() if s.startswith("SOLVED")]
        return {"died": "%s, last: %s\n%s" % (rc, solved[-1:], said[-1500:])}
    line, = [s for s in said.splitlines() if s.startswith("JSON ")]
    return {"states": json.loads(line[5:])}


def _pair(spec, options=()):
    """The states of the same deck with SparseGEN and with UmfPack."""
    got = _run(json.dumps({**spec, "system": ["SparseGEN", *options]}))
    ref = _run(json.dumps({**spec, "system": ["UmfPack"]}))
    assert "died" not in ref, "UmfPack: %s" % ref["died"]
    assert "died" not in got, "SparseGEN: the process ended with %s" % got["died"]
    return got["states"], ref["states"]


def _same(got, ref, fields, names):
    assert len(got) == len(ref) == len(names)
    for name, a, b in zip(names, got, ref):
        assert b["rc"] == 0, "UmfPack, after %s: return code %s" % (name, b["rc"])
        assert a["rc"] == 0, "after %s: return code %s" % (name, a["rc"])
        assert a["size"] == b["size"], "after %s: %d equations instead of %d" % (name, a["size"], b["size"])
        for f in fields:
            off = max(abs(x - y) for x, y in zip(a[f], b[f], strict=True))/max(map(abs, b[f]))
            assert off <= TOL, "after %s: %s is %.1e off UmfPack" % (name, f, off)


def _mesh_follows(analysis, changes, options=(), **more):
    got, ref = _pair({"analysis": analysis, "changes": changes, **more}, options)
    _same(got, ref, ("u", "eigen"), ["the start", *changes])
    row = 2*(more.get("n", N) + 1)
    steps = [b["size"] - a["size"] for a, b in zip(got, got[1:])]
    assert steps == [{"grow": row, "shrink": -row}.get(c, 0) for c in changes], "the deck did not change as it says"
    if analysis == "static":
        for s in got:                                   # independent of any other solver; the load is 2 times time
            factor = 1.0 if more.get("series") == "Constant" else s["time"]
            assert abs(s["reaction"] - 2.0*factor) <= TOL*2.0*factor, "reactions %r for %r" % (s["reaction"], factor)
    return got


CHANGES = {
    "the same graph": ["signal"],
    "eigen": ["modes"],                                 # nothing changes; the first value was 60.1 instead of 3.21
    "another graph": ["link", "relink"],                # the number of equations stays
    "it grows": ["grow"],
    "it shrinks": ["shrink"],
    "one after the other": ["grow", "link", "shrink", "shrink", "relink", "signal", "grow", "grow", "shrink"],
}
MANY = CHANGES["one after the other"]


@pytest.mark.parametrize("changes", list(CHANGES))
@pytest.mark.parametrize("analysis", ["static", "transient"])
def test_the_kept_analysis_follows_the_model(analysis, changes):
    _mesh_follows(analysis, CHANGES[changes])


def test_the_script_of_the_issue():
    """4 x 4 quads, solved, one more row, solved again: it gave -0.0079838 and reactions of 2.0602 for a load of 2."""
    last = _mesh_follows("static", ["grow"], n=4, skew=0.0, loaded=4, series="Constant")[-1]
    at = 2*(5*4 + 4) + 1                                # the vertical displacement of the loaded node
    assert abs(last["u"][at] + 0.0112686) < 1.0e-6


@pytest.mark.parametrize("perm", [0, 1, 2, 3])
def test_every_column_ordering_follows_the_model(perm):
    """-permSpec chooses the ordering. The serial solver reads -np, -npRow and -npCol and does not use them."""
    _mesh_follows("static", MANY, ["-np", 2, "-npRow", 1, "-npCol", 2, "-permSpec", perm])


@pytest.mark.parametrize("changes", [["nothing"], ["grow"], MANY], ids=["no change", "it grows", "one after the other"])
@pytest.mark.parametrize("analysis", ["static", "transient"])
def test_symmetric_mode_factorizes_more_than_once(analysis, changes):
    """-symm keeps the row permutation and the memory of the factors from one factorization to the next."""
    _mesh_follows(analysis, changes, ["-symm"])


@pytest.mark.parametrize("mode", ["implicit", "quasiStatic"])
def test_a_body_that_moves_over_the_grid(mode):
    got, ref = _pair({"mode": mode})
    _same(got, ref, ("x", "sig"), ["step %d" % (k + 1) for k in range(len(ref))])
    sizes = [s["size"] for s in got]
    assert len(set(sizes)) > 3, "the active grid did not change: %s" % sizes


if __name__ == "__main__":
    child(json.loads(sys.argv[-1]))
