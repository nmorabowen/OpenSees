"""#1539: a `restore` without `wipe` and with no step since the `save` reaches the live MPM host.

The Domain has not changed, so it sends the record into the objects it holds. The host then forgot which grid
conditions it had put into its pattern and left them there: the next step added its own beside them. Where a
`gridvel` moved or ended, the old ones went on holding the nodes, and the answer was wrong without a message;
`Lagrange` got every equation twice, and after a following `mpm reset` the process ended on a node that was gone.

Every route goes back to one saved state and runs on from it. All give the same conditions, states and number of
equations, bit for bit. With a seam the routes that make the Domain anew sum the first matrix in another order, so
they differ from the others by rounding; the live host gives the bits of the run without a restore there too.
A child process runs the routes, because the fault could end the process.
"""
from __future__ import annotations

import json
import struct
import sys
import tempfile
from pathlib import Path

import pytest

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS))

pytestmark = pytest.mark.zone_a

FE = 100                                                 # the FE nodes: 101 .. 104
HANDLERS = {"T": ["Transformation"], "P": ["Penalty", 1.0e12, 1.0e12], "L": ["Lagrange"]}
SAVE_AT, STEPS = 3, 6


# --------------------------------------------------------------------------- #
#  The child                                                                  #
# --------------------------------------------------------------------------- #

def _model(ops, c):
    """A block on the floor. `foot`: a strip on its top that slides, or one whose motion ends with the save."""
    E, nu, rho = 2.0e6, 0.25, 1700.0
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, E, nu)
    ops.timeSeries("Linear", 7)
    if c.get("seam"):
        for k, (x, y) in enumerate(((0.7, 0.9), (1.1, 0.9), (1.1, 1.3), (0.7, 1.3))):
            ops.node(FE + 1 + k, x, y)
            ops.mass(FE + 1 + k, 50.0, 50.0)
        ops.element("quad", 1, *range(FE + 1, FE + 5), 1.0, "PlaneStrain", 1)
        ops.pattern("Plain", 5, 7)
        ops.load(FE + 3, 200.0, -400.0)
        ops.load(FE + 4, 200.0, -400.0)
    if c.get("stray"):                      # a host without grid nodes: the Domain needs a change to be live
        ops.node(FE, 60.0, 60.0)
        ops.fix(FE, 1, 1)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.25, "-cells", *_cells(c), "-basis", "gimp")
    ops.mpm("mode", c.get("mode", "implicit"))
    ops.mpm("body", 1, "box", 0.0, 0.0, 1.5, 1.0, "-ppc", 2, "-mat", 1, "-rho", rho)
    if c.get("matrixFree"):
        ops.mpm("solver", "matrixFree")
    if c.get("two"):
        ops.mpm("twoPhase", 1, "-Kf", 2.2e7, "-poro", 0.4, "-rhoF", 1000.0, "-perm", 1.0e-6, 1.0e-6)
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("fix", "xmin", "x")
    ops.mpm("gravity", 0.0, -9.81)
    if c.get("mode") == "quasiStatic":
        ops.mpm("timeSeries", 7)
    if c.get("foot") == "slides":
        ops.mpm("gridvel", "slide", "box", 0.24, 0.99, 0.51, 1.01, "v", c.get("v", 4.0), 0.0,
                "translate", "x", "start", 0.0)
    if c.get("foot") == "ends":
        ops.mpm("gridvel", "press", "box", 0.24, 0.99, 0.51, 1.01, "v", 0.0, -0.2,
                "profile", 0.0, 0.0, SAVE_AT * c["dt"])
    if c.get("plate"):
        ops.mpm("plate", "ymax", 500.0)
        ops.mpm("traction", "side", "xmin", 0.0, 0.0, 0.0, 1.0, 50.0, 0.0)
    if c.get("seam"):
        ops.mpm("seam", "s", "-nodes", FE + 1, FE + 2)


def _cells(c):
    return (8, 4) if c.get("plate") else (8, 6)          # the plate lies on the top face of the grid


def _analysis(ops, c):
    if c.get("mode") == "explicit":
        return
    ops.wipeAnalysis()
    ops.constraints(*HANDLERS[c["handler"]])
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1.0e-6, 40)
    ops.algorithm("Newton")
    if c.get("mode") == "quasiStatic":
        ops.integrator("LoadControl", c["dt"])
        ops.analysis("Static")
    else:
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")


def _conditions(ops):
    """Every (node, component) that a single-point constraint holds, one entry per constraint."""
    return [[n, d] for n in ops.getFixedNodes() for d in ops.getFixedDOFs(n)]


def _state(ops, c):
    v = {"time": [ops.getTime()]}
    for f in ("x", "v", "a", "sig", "F", "p"):
        v[f] = list(ops.mpm("particleData", f))
    if c.get("seam"):
        for f, get in (("nodeDisp", ops.nodeDisp), ("nodeVel", ops.nodeVel)):
            v[f] = [u for n in range(FE + 1, FE + 5) for u in get(n)]
    return v


def _route(ops, c, name, tmp):
    """Three steps, `save`, back to the saved state by the route `name`, six steps: one entry per step."""
    dt = c["dt"]
    db = str(Path(tmp) / name.replace(",", "").replace(" ", "_"))

    def step(n=1, h=dt):
        if ops.mpm("analyze", n, h) != 0:
            raise RuntimeError("mpm analyze failed")

    _model(ops, c)
    _analysis(ops, c)
    step(SAVE_AT)
    ops.database("File", db)
    ops.save(1)
    at_save = _conditions(ops)
    if name in ("at once", "at once, kept"):
        ops.restore(1)
    elif name == "twice":
        ops.restore(1)
        ops.restore(1)
    elif name == "step":
        step()
        ops.restore(1)
    elif name == "wipe":
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.database("File", db)
        ops.restore(1)
    elif name == "plain analyze, kept":          # it refuses, and reads the conditions the analysis was built on
        ops.restore(1)
        if _runs(lambda: _zero(ops.analyze(1, *([] if c.get("mode") == "quasiStatic" else [dt])))):
            raise RuntimeError("a plain `analyze` moved the particle elements")
    elif name in ("after a bad record", "after a foreign record"):
        ops.save(2)
        foreign = name == "after a foreign record"
        _damage(db, 2, c, foreign)
        if _runs(lambda: ops.restore(2)):
            raise RuntimeError("the damaged record was accepted")
        if _conditions(ops) != at_save:
            raise RuntimeError("the failed restore changed the grid conditions")
        if not foreign:                          # refused after the host began to change: it needs another one
            if _runs(step):
                raise RuntimeError("a step ran after the failed restore")
            ops.restore(1)
    elif name == "another path, same number":    # the stamp agrees, the conditions of the live host do not
        step()
        ops.save(2)
        ops.restore(1)
        _analysis(ops, c)
        step(1, 0.5 * dt)
        ops.restore(2)
    elif name == "a series after the save":      # the saved host has none: it must not stay
        ops.mpm("timeSeries", 7)
        ops.restore(1)
    if name != "straight" and not name.endswith("kept"):
        _analysis(ops, c)
    first = 1 if name == "another path, same number" else 0
    out = {"at_save": at_save, "restored": _conditions(ops), "conditions": [], "states": [None] * first}
    if name != "straight":
        out["probe"] = list(ops.mpm("debug", "restoreProbe"))
    if c["handler"] == "L" and "mode" not in c:
        path = str(Path(tmp) / "k.json")
        ops.mpm("debug", "assemble", path, dt)
        out["equations"] = json.loads(Path(path).read_text())["n"]
    for _ in range(first, STEPS):
        step()
        out["conditions"].append(_conditions(ops))
        out["states"].append(_state(ops, c))
    ops.mpm("reset")                              # Penalty and Lagrange: the process ended here
    ops.setTime(0.0)
    step(2)
    out["after reset"] = _state(ops, c)
    return out


def _runs(command):
    try:
        command()
        return True
    except Exception:
        return False


def _zero(rc):
    if rc != 0:
        raise RuntimeError("it returned %s" % rc)


def _damage(db, tag, c, foreign):
    """The host's record under `tag` gets a version no build has, checked before the host changes, or such a basis,
    read after it began to."""
    start = struct.pack("<9d", 13.0, 2.0, 0.0, 0.0, 0.0, 0.25, *map(float, _cells(c)), 0.0)  # version, ndm, x0, h, n
    hits = [(f, b, b.find(start)) for f in Path(db).parent.glob("%s.VECs.*.%d" % (Path(db).name, tag))
            for b in (f.read_bytes(),) if b.find(start) >= 0]
    (f, b, at), = hits
    at += 0 if foreign else len(start)
    f.write_bytes(b[:at] + struct.pack("<d", 99.0) + b[at + 8:])


def child(argv):
    c, names = json.loads(argv[0]), json.loads(argv[1])
    from _testbed import ops
    out = {}
    with tempfile.TemporaryDirectory(dir=argv[2]) as tmp:
        for name in names:
            print("ROUTE %s" % name, flush=True)
            try:
                out[name] = _route(ops, c, name, tmp)
            except Exception as exc:              # a loud failure of one route: the others still say something
                out[name] = {"failed": str(exc)}
        ops.wipe()
    print("JSON " + json.dumps(out), flush=True)


# --------------------------------------------------------------------------- #
#  The gates                                                                  #
# --------------------------------------------------------------------------- #

def _run(c, names, tmp):
    from _testbed import ops
    if not hasattr(ops, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
    from _testbed.subprocess_run import run_python_script
    script = ("import sys; sys.path.insert(0, %r); import test_ladruno_mpm_restore_live_host as T;"
              " T.child(sys.argv[1:])" % str(TESTS))
    rc, out = run_python_script(script, cwd=str(tmp), timeout=600, merge_stderr=True,
                                argv=(json.dumps(c), json.dumps(names), str(tmp)))
    last = [s for s in out.splitlines() if s.startswith("ROUTE")][-1:]
    said = "\n".join(dict.fromkeys(out.splitlines()[-60:]))             # each line once
    assert rc == 0, "the child ended with %s in %s\n%s" % (rc, last, said)
    line, = [s for s in out.splitlines() if s.startswith("JSON ")]
    return json.loads(line[5:])


def _off(a, b):
    """The largest difference of two states, each field relative to its largest value."""
    return max(max(abs(x - y) for x, y in zip(a[f], b[f])) / max(max(map(abs, b[f])), 1.0e-300)
               for f in b if b[f])


def _check(r, names, tol):
    ref = r["wipe"]
    assert "failed" not in ref, ref
    for name in names:
        got = r[name]
        assert "failed" not in got, "%s: %s" % (name, got)
        assert got.get("equations") == ref.get("equations"), "%s: another number of equations" % name
        skip = got["states"].count(None)
        many, want = [len(s) for s in got["conditions"]], [len(s) for s in ref["conditions"][skip:]]
        assert many == want, "%s: %s conditions per step instead of %s" % (name, many, want)
        assert got["conditions"] == ref["conditions"][skip:], "%s: other conditions" % name
        for k in range(skip, STEPS):
            off = _off(got["states"][k], ref["states"][k])
            assert off <= tol, "%s: step %d is %.1e off the run through `wipe`" % (name, k + 1, off)
        off = _off(got["after reset"], ref["after reset"])
        assert off <= tol, "%s: %.1e off after `mpm reset`" % (name, off)


LIVE = ["at once", "at once, kept", "plain analyze, kept", "twice", "after a bad record", "after a foreign record"]
ROUTES = ["straight", "step", *LIVE, "another path, same number"]
SLIDES = {"foot": "slides", "dt": 0.01}
DECKS = {
    "slides": SLIDES,
    "ends": {"foot": "ends", "dt": 0.01},
    "quasiStatic": {"mode": "quasiStatic", "foot": "slides", "v": 0.4, "dt": 0.1},
    "seam": {**SLIDES, "seam": 1},
    "two-phase": {**SLIDES, "two": 1},
    "plate": {"plate": 1, "dt": 0.01},
    "two-phase-plate": {"two": 1, "plate": 1, "dt": 0.01},
}


@pytest.mark.parametrize("handler", list(HANDLERS))
@pytest.mark.parametrize("deck", list(DECKS))
def test_every_way_back_to_the_save_gives_one_run(deck, handler, tmp_path):
    r = _run({**DECKS[deck], "handler": handler}, ["wipe", *ROUTES], tmp_path)
    _check(r, ROUTES, 1.0e-10 if deck == "seam" else 0.0)
    for name in LIVE:
        for what in ("states", "after reset"):
            assert r[name][what] == r["straight"][what], "%s: not the bits of the run without a restore" % name
    # not vacuous: the restore reached the live host, which still had the conditions of its last step
    assert r["twice"]["probe"][0] == 2, "the second restore made a new host"
    for name in ("at once", "at once, kept", "twice"):
        assert r[name]["restored"] == r[name]["at_save"] != [], name
    if DECKS[deck].get("foot") == "slides":
        gone = [s for s in r["wipe"]["at_save"] if s not in r["wipe"]["conditions"][-1]]
        assert gone, "the strip never left a node: an old condition would do no harm"


SERIES = {
    "assembled": {"dt": 0.01},
    "matrix-free": {"mode": "implicit", "matrixFree": 1, "stray": 1, "dt": 0.01},
    "explicit": {"mode": "explicit", "stray": 1, "dt": 2.0e-4},
}


@pytest.mark.parametrize("deck", list(SERIES))
def test_a_time_series_given_after_the_save_goes(deck, tmp_path):
    """The saved host had no series (factor 1); the live one kept the new one, and its weight with it."""
    r = _run({**SERIES[deck], "handler": "T"}, ["wipe", "a series after the save"], tmp_path)
    _check(r, ["a series after the save"], 0.0)
