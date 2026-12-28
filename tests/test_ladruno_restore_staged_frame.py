"""#1541: a frame that is built in stages comes back from a database as it was.

A beam that is added to a node that has moved keeps the displacement of that node as its origin. The 2D `Linear` and
`PDelta` transformations sent three numbers for node I and received two: the rotation was what the memory held, and a
restore that makes the model anew gave a frame that moves another way, without a message. The 2D `Corotational` one for
four degrees of freedom took the numbers of node J from the wrong place.

The 3D `Corotational` one loses more, and in every frame: `initialize` writes the undeformed triads of the nodes over
the ones that were received, while the rotations they belong to stay. Forces and displacements are wrong from there on.

`Truss` and `TrussSection` keep the displacement of the node in the same way. `sendSelf` wrote it only for the bars that
have one, into a record that all bars share: the others were saved with the origin of the bar before them.

The save, two steps: the answer is the run that goes on. `node I`, `node J`: the end of the new beam that has moved;
`one stage`: both beams are there from the start.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS))
import ladruno_restore_harness as H                                                               # noqa: E402

pytestmark = pytest.mark.zone_a

ME = "test_ladruno_restore_staged_frame"
FRAMES = {"2D Linear": (2, 3, "Linear"), "2D PDelta": (2, 3, "PDelta"), "2D Corotational": (2, 3, "Corotational"),
          "3D Linear": (3, 6, "Linear"), "3D PDelta": (3, 6, "PDelta"), "3D Corotational": (3, 6, "Corotational")}
ELEMENTS = ["elasticBeamColumn", "dispBeamColumn", "forceBeamColumn"]


def _steps(ops, n, new=False):
    if new:
        ops.wipeAnalysis()
        ops.constraints("Transformation")
        ops.numberer("RCM")
        ops.system("BandGeneral")
        ops.test("NormDispIncr", 1.0e-10, 50)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 0.1)
        ops.analysis("Static")
    if ops.analyze(n) != 0:
        raise RuntimeError("analyze failed")


def _state(ops):
    return [[*ops.nodeDisp(2), *ops.nodeDisp(3)], list(ops.eleForce(2))]


def _frame(ops, frame, element, moved):
    """A column of one beam, loaded; then a second beam on its top, loaded; one step more. Or both at once."""
    ndm, ndf, transf = FRAMES[frame]
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", ndf)
    ops.geomTransf(transf, 1, *((1.0, 0.0, 0.0) if ndm == 3 else ()))
    ops.section("Elastic", 1, 2.0e5, 0.04, 1.3e-4, *((1.3e-4, 8.0e4, 2.2e-4) if ndm == 3 else ()))
    ops.beamIntegration("Lobatto", 1, 1, 3)

    def beam(tag, i, j):
        if element != "elasticBeamColumn":
            ops.element(element, tag, i, j, 1, 1)
        elif ndm == 2:
            ops.element(element, tag, i, j, 0.04, 2.0e5, 1.3e-4, 1)
        else:
            ops.element(element, tag, i, j, 0.04, 2.0e5, 8.0e4, 2.2e-4, 1.3e-4, 1.3e-4, 1)

    def push(tag, node, *force):
        ops.timeSeries("Linear", tag)
        ops.pattern("Plain", tag, tag)
        ops.load(node, *(force if ndm == 3 else (force[0], force[2], force[4])))

    ops.node(1, *([0.0] * ndm))
    ops.node(2, *([0.0] * (ndm - 1)), 1.0)
    ops.fix(1, *([1] * ndf))
    beam(1, 1, 2)
    push(1, 2, 2.0, 0.7, -1.0, 0.0, 0.3, 0.2)
    if moved != "one stage":
        _steps(ops, 5, new=True)
    ops.node(3, *([0.0] * (ndm - 1)), 2.0)
    beam(2, *((3, 2) if moved == "node J" else (2, 3)))
    push(2, 3, 0.5, -0.4, 0.0, 0.0, 0.1, 0.0)
    _steps(ops, *((5, True) if moved == "one stage" else (1,)))


def deck_frame(ops, tmp, frame):
    out = {}
    for element in ELEMENTS:
        for moved in ("one stage", "node I", "node J"):
            name = "%s, %s" % (element, moved)
            db = tmp / name.replace(", ", "_").replace(" ", "_")
            H.mark(name)
            _frame(ops, frame, element, moved)
            ops.database("File", str(db))
            ops.save(1)
            _steps(ops, 2)
            straight = _state(ops)
            ops.restore(1)
            _steps(ops, 2)
            in_place = _state(ops)
            H.fresh(ops, db, *FRAMES[frame][:2])
            ops.restore(1)
            _steps(ops, 2, new=True)
            out[name] = {"straight": straight, "in place": in_place, "wipe": _state(ops)}
    return out


@pytest.mark.parametrize("frame", list(FRAMES))
def test_a_beam_on_a_node_that_has_moved(frame, tmp_path):
    r, _ = H.child(ME, "frame", tmp_path, frame=frame)
    wrong = {}
    for name, ways in r.items():
        assert max(map(abs, ways["straight"][0])) > 1.0e-3, "nothing moves: the deck shows nothing"
        for way in ("in place", "wipe"):
            d = max(H.off(a, b) for a, b in zip(ways[way], ways["straight"]))
            if not d <= 1.0e-8:
                wrong["%s, %s" % (name, way)] = "%.1e" % d
    assert not wrong, wrong


def deck_warping(ops, tmp, moved):
    """Four degrees of freedom a node: the only way to this transformation. In place: no database makes its section."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 4)
    ops.geomTransf("Corotational", 1)
    ops.section("ElasticWarpingShear", 1, 2.0e5, 0.04, 1.3e-4, 8.0e4, 0.8, 1.0e-4, 1.0e-5, 1.0e-5)
    ops.beamIntegration("Lobatto", 1, 1, 5)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 0.0, 1.0)
    ops.fix(1, 1, 1, 1, 1)
    ops.element("forceBeamColumnWarping", 1, 1, 2, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 2.0, -1.0, 0.0, 0.0)
    _steps(ops, 5, new=True)
    ops.node(3, 0.0, 2.0)
    ops.element("forceBeamColumnWarping", 2, *((2, 3) if moved == "node I" else (3, 2)), 1, 1)
    _steps(ops, 1)
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    out = []
    for back in (0, 1):
        if back:
            ops.restore(1)
        _steps(ops, 2)
        out.append([*ops.nodeDisp(2), *ops.nodeDisp(3)])
    return out


@pytest.mark.parametrize("moved", ["node I", "node J"])
def test_a_beam_with_warping_on_a_node_that_has_moved(moved, tmp_path):
    (straight, got), _ = H.child(ME, "warping", tmp_path, moved=moved)
    assert max(map(abs, straight)) > 1.0e-3
    assert H.off(got, straight) <= 1.0e-8


def deck_bars(ops, tmp, element, saves, step):
    """Two bars in a line, the second one put in after the node between them has moved. Its tag is above or below."""
    def bar(tag, i, j):
        ops.element(element, tag, i, j, *((1,) if element == "TrussSection" else (1.0, 1)))

    def state():
        return [ops.nodeDisp(2, 1), *(ops.eleResponse(e, "axialForce")[0] for e in sorted(ops.getEleTags()))]

    out = {}
    for moved in ("the first bar", "the second bar"):
        a, b = (2, 1) if moved == "the first bar" else (1, 2)
        db = tmp / moved.replace(" ", "_")
        if step == "restore":
            H.fresh(ops, db, 2, 2)
            ops.restore(1)
            _steps(ops, 10, new=True)
            out[moved + ", in a new process"] = state()
            continue
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        for n in (1, 2, 3):
            ops.node(n, float(n - 1), 0.0)
            ops.fix(n, 0 if n == 2 else 1, 1)
        ops.uniaxialMaterial("Elastic", 1, 1.0e6)
        ops.section("Elastic", 1, 1.0e6, 1.0, 1.0)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 10.0, 0.0)
        bar(a, 1, 2)
        _steps(ops, 10, new=True)
        bar(b, 2, 3)
        _steps(ops, 10, new=True)
        ops.database("File", str(db))
        for _ in range(saves):
            ops.save(1)
        _steps(ops, 10)
        out[moved] = state()
        ops.restore(1)
        _steps(ops, 10, new=True)
        out[moved + ", in place"] = state()
    return out


@pytest.mark.parametrize("saves", [1, 2])
@pytest.mark.parametrize("element", ["Truss", "TrussSection"])
def test_a_bar_on_a_node_that_has_moved(element, saves, tmp_path):
    """The bar that was there from the start came back with the origin of the other one, if that one was saved before it."""
    r = {**H.child(ME, "bars", tmp_path, element=element, saves=saves, step="save")[0],
         **H.child(ME, "bars", tmp_path, element=element, saves=saves, step="restore")[0]}
    for moved, forces in (("the first bar", [-10.0, 20.0]), ("the second bar", [20.0, -10.0])):
        # 10 on the bar that was there, then 20 more on both of them
        assert r[moved] == pytest.approx([2.0e-5, *forces], rel=1.0e-4), "the deck is not what it says"
        # a new process takes the length of the bar from the nodes as they were at first: 1.0e-5 of it here
        for way, tol in (("in place", 1.0e-9), ("in a new process", 1.0e-4)):
            got = r["%s, %s" % (moved, way)]
            assert got == pytest.approx(r[moved], rel=tol, abs=0.0), \
                "%s is the new one, %s: the bars hold %s, not %s" % (moved, way, got[1:], r[moved][1:])


def deck_inertia(ops, tmp):
    """Its initial displacement goes into no answer, only into what `print` says of it."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for n in (1, 2, 3):
        ops.node(n, float(n), 0.0)
    ops.element("InertiaTruss", 2, 1, 2, 1.0)
    ops.setNodeDisp(2, 1, 0.25, "-commit")
    ops.element("InertiaTruss", 1, 2, 3, 1.0)               # it has the lower tag: it is the first one in a save
    ops.database("File", str(tmp / "a"))
    ops.save(1)
    H.fresh(ops, tmp / "a", 2, 2)
    ops.restore(1)
    out = {}
    for e in (1, 2):
        ops.printModel("-file", str(tmp / ("%d.txt" % e)), "-ele", "-flag", 0, e)
        out[str(e)] = (tmp / ("%d.txt" % e)).read_text()
    return out


def test_an_inertia_truss_on_a_node_that_has_moved(tmp_path):
    r = H.child(ME, "inertia", tmp_path)[0]
    said = {e: [float(x) for x in r[e].split("initialDisplacements:")[1].split()[:2]] for e in r}
    assert said == {"1": [-0.25, 0.0], "2": [0.0, 0.0]}


@H.needs_tcl
def test_tcl_a_beam_on_a_node_that_has_moved(tmp_path):
    out = H.tcl("""
proc an {} { wipeAnalysis; constraints Transformation; numberer RCM; system BandGeneral; test NormDispIncr 1e-10 50
  algorithm Newton; integrator LoadControl 0.1; analysis Static }
foreach t {Linear PDelta} {
  wipe; model basic -ndm 2 -ndf 3; geomTransf $t 1
  node 1 0. 0.; node 2 0. 1.; fix 1 1 1 1; element elasticBeamColumn 1 1 2 .04 2.e5 1.3e-4 1
  timeSeries Linear 1; pattern Plain 1 1 { load 2 2. -1. 0. }
  an; analyze 5; node 3 0. 2.; element elasticBeamColumn 2 2 3 .04 2.e5 1.3e-4 1; analyze 1
  database File $t; save 1
  analyze 2; puts "STRAIGHT_$t [nodeDisp 2] [nodeDisp 3]"
  wipe; model basic -ndm 2 -ndf 3; database File $t; restore 1
  an; analyze 2; puts "WIPE_$t [nodeDisp 2] [nodeDisp 3]"
}
puts DECK-END
""", tmp_path)
    for t in ("Linear", "PDelta"):
        assert H.off(H.tcl_values(out, "WIPE_" + t), H.tcl_values(out, "STRAIGHT_" + t)) <= 1.0e-8, t
