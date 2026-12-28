"""#1512: `restore` without `wipe`, then `mpm analyze` with the analysis the script already had.

It ended in a segmentation fault when exactly one step had followed the save. The Domain counts its changes, and
an analysis rebuilds its links when that number is not the one it stored. A restore makes new nodes and elements
and sets the number back; the next step counts up to the number the analysis holds, which saw no change and wrote
to deleted nodes. The host now counts once more in that case.

Every sequence runs in a child process, once with the analysis kept and once with a new one after every restore.
The two end on the same bits. Where the sequence walks the path of a run without a restore, on the bits of
that run too; with a seam to rounding (below 1e-12), which was so before for a new analysis.
"""
from __future__ import annotations

import hashlib
import json
import sys
import tempfile
from pathlib import Path

import pytest

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS))

pytestmark = pytest.mark.zone_a

DT = {"implicit": 0.01, "quasiStatic": 0.1}
FE = 100                                                 # the FE nodes: 101 .. 104


# --------------------------------------------------------------------------- #
#  The child                                                                  #
# --------------------------------------------------------------------------- #

def _model(ops, c):
    """A block on the floor under inclined gravity; with `seam` a loaded FE quad tied to its top."""
    E, nu, rho = 2.0e6, 0.25, 1700.0
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.ladrunoThreads(c.get("threads", 1))
    ops.nDMaterial("ElasticIsotropic", 1, E, nu)
    ops.nDMaterial("DruckerPrager", 2, E / (3 * (1 - 2 * nu)), E / (2 * (1 + nu)), 3.0e3, 0.2, 0.1,
                   0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, rho)
    ops.timeSeries("Linear", 7)
    ops.timeSeries("Constant", 8)
    if c.get("seam"):
        for k, (x, y) in enumerate(((0.3, 0.9), (0.7, 0.9), (0.7, 1.3), (0.3, 1.3))):
            ops.node(FE + 1 + k, x, y)
            ops.mass(FE + 1 + k, 50.0, 50.0)
        ops.element("quad", 1, *range(FE + 1, FE + 5), 1.0, "PlaneStrain", 1)
        ops.pattern("Plain", 5, 7)
        ops.load(FE + 3, 200.0, -400.0)
        ops.load(FE + 4, 200.0, -400.0)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.25, "-cells", 8, 6, "-basis", "gimp")
    ops.mpm("mode", c["mode"])
    ops.mpm("body", 1, "box", 0.0, 0.0, 1.0, 1.0, "-ppc", 2, "-mat", 2 if c.get("dp") else 1, "-rho", rho)
    if c.get("two"):
        ops.mpm("twoPhase", 1, "-Kf", 2.2e7, "-poro", 0.4, "-rhoF", 1000.0, "-perm", 1.0e-6, 1.0e-6)
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("fix", "xmin", "x")
    ops.mpm("gravity", 2.0, -9.81)
    if c["mode"] == "quasiStatic":
        ops.mpm("timeSeries", 7)
    if c.get("seam"):
        ops.mpm("seam", "s", "-nodes", FE + 1, FE + 2)


def _analysis(ops, c):
    ops.wipeAnalysis()
    ops.constraints(*c.get("handler", ("Transformation",)))
    ops.numberer("RCM")
    ops.system(c.get("system", "UmfPack"))
    ops.test("NormUnbalance", 1.0e-5, 40)
    ops.algorithm("Newton")
    ops.integrator(*c.get("integrator", ("Newmark", 0.5, 0.25) if c["mode"] == "implicit"
                          else ("LoadControl", DT["quasiStatic"])))
    ops.analysis("Transient" if c["mode"] == "implicit" else "Static")


def _state(ops, c):
    v = {"time": [ops.getTime()]}
    for f in ("x", "v", "sig", "F", "V", "p"):
        v[f] = list(ops.mpm("particleData", f))
    if c.get("seam"):
        for f, get in (("nodeDisp", ops.nodeDisp), ("nodeVel", ops.nodeVel), ("nodeAccel", ops.nodeAccel)):
            v[f] = [u for n in range(FE + 1, FE + 5) for u in get(n)]
        v["ties"] = list(ops.mpm("debug", "seam", "ties"))[4:17]
    return v


def _sequence(ops, c, name, kept, tmp):
    """The states a sequence passes, by the number of steps on the straight path (or a name off it)."""
    dt = DT[c["mode"]]
    out = {}

    def step(n=1, h=dt):
        if ops.mpm("analyze", n, h) != 0:
            raise RuntimeError("mpm analyze failed")

    def restore(tag=1):
        ops.restore(tag)
        if not kept:
            _analysis(ops, c)

    _model(ops, c)
    _analysis(ops, c)
    ops.database("File", str(Path(tmp) / ("%s_%d" % (name, kept))))
    step(2)
    ops.save(1)
    out["2"] = _state(ops, c)
    if name == "straight":
        for k in ("3", "4", "5"):
            step()
            out[k] = _state(ops, c)
    elif name == "one":
        step()
        restore()
        out["2 again"] = _state(ops, c)
        step()
        out["3"] = _state(ops, c)
        step()
        out["4"] = _state(ops, c)
    elif name == "two in a row":
        step()
        ops.restore(1)
        restore()
        step()
        out["3"] = _state(ops, c)
    elif name == "again after a step":
        for _ in range(3):
            step()
            restore()
        step(2)
        out["4"] = _state(ops, c)
    elif name == "two steps after the save":          # the numbers differed: it always ran
        step(2)
        restore()
        step()
        out["3"] = _state(ops, c)
    elif name == "no step after the save":
        restore()
        step()
        out["3"] = _state(ops, c)
    elif name == "another path in between":
        step()
        ops.save(2)
        restore()
        step(1, 0.5 * dt)
        out["other"] = _state(ops, c)
        restore(2)
        step()
        out["4"] = _state(ops, c)
    elif name == "reset after":                       # the step counter of `mpm reset` starts again
        step()
        restore()
        ops.mpm("reset")
        ops.setTime(0.0)
        step(2)
        out["after reset"] = _state(ops, c)
    elif name == "reset before":
        step()
        ops.mpm("reset")
        restore()
        step()
        out["3"] = _state(ops, c)
    elif name == "assemble first":
        step()
        restore()
        path = str(Path(tmp) / ("k%d.json" % kept))
        ops.mpm("debug", "assemble", path, dt)
        out["K"] = {"file": hashlib.sha256(Path(path).read_bytes()).hexdigest()}
        step()
        out["3"] = _state(ops, c)
    return out


def child(argv):
    c, names = json.loads(argv[0]), json.loads(argv[1])
    from _testbed import ops
    with tempfile.TemporaryDirectory(dir=argv[2]) as tmp:
        out = {}
        for name in names:
            for kept in ((0,) if name == "straight" else (0, 1)):
                print("SEQUENCE %s, %s" % (name, "kept" if kept else "rebuilt"), flush=True)
                out["%s/%d" % (name, kept)] = _sequence(ops, c, name, kept, tmp)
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
    script = ("import sys; sys.path.insert(0, %r); import test_ladruno_mpm_restore_kept_analysis as T;"
              " T.child(sys.argv[1:])" % str(TESTS))
    rc, out = run_python_script(script, cwd=str(tmp), timeout=600, merge_stderr=True,
                                argv=(json.dumps(c), json.dumps(["straight", *names]), str(tmp)))
    last = [s for s in out.splitlines() if s.startswith("SEQUENCE")][-1:]
    said = "\n".join(dict.fromkeys(out.splitlines()[-60:]))             # each line once
    assert rc == 0, "the child ended with %s in %s\n%s" % (rc, last, said)
    line, = [s for s in out.splitlines() if s.startswith("JSON ")]
    return json.loads(line[5:])


def _check(r, names, tol=0.0):
    straight = r["straight/0"]
    for name in names:
        rebuilt, kept = r[name + "/0"], r[name + "/1"]
        assert kept == rebuilt, "%s: the kept analysis gives another answer than a new one" % name
        for k in kept:
            ref = straight.get(k.split()[0]) if k[0].isdigit() else None
            for f in ref or ():
                off = max(abs(x - y) for x, y in zip(kept[k][f], ref[f]))
                assert off <= tol * max(map(abs, ref[f])), \
                    "%s: %s at step %s is %.1e off the run without a restore" % (name, f, k, off)


SEQUENCES = ["one", "two in a row", "again after a step", "two steps after the save", "no step after the save",
             "another path in between", "reset after", "reset before"]


@pytest.mark.parametrize("name", SEQUENCES + ["assemble first"])
def test_every_sequence(name, tmp_path):
    c = {"mode": "implicit"}
    _check(_run(c, [name], tmp_path), [name])


SEAM = {"mode": "implicit", "seam": 1}
DECKS = {
    "quasiStatic": {"mode": "quasiStatic"},
    "seam": SEAM,
    "seam-quasiStatic": {"mode": "quasiStatic", "seam": 1},
    "seam-4-threads": {**SEAM, "threads": 4},
    "4-threads": {"mode": "implicit", "threads": 4, "dp": 1},
    "quasiStatic-4-threads": {"mode": "quasiStatic", "threads": 4, "dp": 1},
    "yielding": {"mode": "implicit", "dp": 1},
    "two-phase": {"mode": "implicit", "two": 1},
    "HHT": {**SEAM, "integrator": ["HHT", 0.9]},
    "GeneralizedAlpha": {**SEAM, "integrator": ["GeneralizedAlpha", 0.9, 0.8]},
    "DisplacementControl": {"mode": "quasiStatic", "seam": 1,
                            "integrator": ["DisplacementControl", FE + 3, 2, -1.0e-4]},
    "Penalty": {**SEAM, "handler": ["Penalty", 1.0e12, 1.0e12]},
    "Lagrange": {**SEAM, "handler": ["Lagrange"]},
}


@pytest.mark.parametrize("deck", list(DECKS))
def test_every_kind_of_run(deck, tmp_path):
    names = ["one", "two in a row", "another path in between", "reset after"]
    _check(_run(DECKS[deck], names, tmp_path), names, 1.0e-10 if DECKS[deck].get("seam") else 0.0)
