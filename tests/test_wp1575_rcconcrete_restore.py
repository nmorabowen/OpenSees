"""WP-1575 (#1495) -- LadrunoRCConcrete and LadrunoRCFiniteStrain in a database.

`sendSelf` sends the 32 points a backbone can have, and only those the user gave were ever set. The rest was whatever the
stack of the parser held: two runs of one script saved different bytes, which hides a real change of the record.

* the record: two processes write the same files, and the points nobody gave are 0;
* what must not change: a restored run is the run that was never stopped, in every view, with the state of the crack
  (slip, wear, width), of the ties and of `-implex`; in a new process, in place, or over another material with that tag;
  also from a database of a build that filled the slots at random.

Run as a script it is the child process of the first group.
"""
import glob
import json
import os
import struct
import subprocess
import sys

import pytest

from _testbed import ops
from _testbed import rc_implex_decks as decks
from _testbed.subprocess_run import pinned_child

pytestmark = [pytest.mark.zone_a]

VIEWS = decks.VIEWS                         # 3d, platefiber, planestress, beamfiber; finite is the other material
MAXPTS = 32                                 # of LadrunoRCKernel.h
MM = ("-crackSpacing", 100.0)
OPTIONS = {
    "plain": (),
    "implex": ("-implex",),
    "implex-step-dual": ("-implex", "-implexClock", "step", "-dualTangent"),
    "beta-nu": ("-beta", "-crackedNu", 0.05),
    "stiffening": ("-beta", "-tensStiff", "vc"),
    "implex-stiffening": ("-implex", "-beta", "-tensStiff", "vc"),
    "xcrack": ("-beta", "-xcrack", *MM),
    "implex-xcrack": ("-implex", "-xcrack", *MM),
    "vc": ("-crackShearLaw", "vc", "-agg", 16.0, *MM),
    "regularized": ("-autoRegularization", 0.6, "-lch", 1.0, "-secant"),
}
SHEAR = ("xcrack", "implex-xcrack", "vc")   # fixed cracks, an x-y law: not in a beam fibre
CASES = [(view, name) for view in VIEWS for name in OPTIONS
         if not (view == "beamfiber" and name in SHEAR) and not (view == "finite" and name == "vc")]


# --- one element, moved at one end ------------------------------------------------------------------------------------

def _path():
    """(time step, strain, shear strain) of every step: cracks, slips back and forth on the crack, crushes, opens again.
    The time steps differ, because -implex without -implexClock extrapolates with their ratio."""
    eps = [2.3e-5 * k for k in range(1, 16)]                                    # tension, 3.5 times ft / E
    eps += [eps[-1] - 1.7e-4 * k for k in range(1, 16)]                         # to 1.1 times the strain at fc
    eps += [eps[-1] + 2.1e-4 * k for k in range(1, 15)]                         # and back into tension
    shear = [(1.3e-5 * k if k < 15 else 1.95e-4 - 2.9e-5 * (k - 15) if k < 30 else -2.4e-4 + 3.1e-5 * (k - 30))
             for k in range(len(eps))]
    return [(0.5 + 0.25 * (k % 3), e, g) for k, (e, g) in enumerate(zip(eps, shear))]


PATH = _path()
SAVE_AT = (12, 26, 38)                      # cracked; crushing; opening again


def _last(view, options):
    """Tension stiffening does not follow a closing crack: Newton fails after the reversal in these two views."""
    return 15 if "-tensStiff" in options and view in ("beamfiber", "finite") else len(PATH)


def _build(view, options):
    solid = view in ("3d", "finite")
    fibre = view == "beamfiber"
    flat = view == "planestress"
    ndm, ndf = (2, 2) if flat else (3, 3) if solid else (3, 6)
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", ndf)
    if fibre:                               # bars so weak that the concrete makes them yield
        options = ("-ties", 0.004, 0.003, 6.0, 2.0e5, "-tieHardening", 0.01, *options)
    decks.material(ops, view, implex=False, extra=options)
    if fibre:
        for n in (1, 2, 3):
            ops.node(n, 0.0, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 0, 0, 1, 1, 1, 1)
        ops.fix(3, 0, 1, 1, 1, 1, 1)
        ops.section("NDFiber", 1, "-GJ", 1.0e12)
        ops.fiber(0.0, 0.0, 1.0, 1)
        ops.element("zeroLengthSection", 1, 1, 2, 1)
        ops.uniaxialMaterial("Elastic", 9, 1.0)
        ops.element("zeroLength", 2, 2, 3, "-mat", 9, "-dir", 1)        # else there is no equation
        moved = [2]
    else:
        corners = decks.CUBE if solid else decks.CUBE[:4]
        for n, (x, y, z) in enumerate(corners, 1):
            ops.node(n, *map(float, (x, y, z)[:ndm]))
            # the end x = 0 is held, and free to contract; the other one is moved
            ops.fix(n, 0 if x else 1, 0 if x or y else 1, *([1] * 4 if ndf == 6 else [0 if z else 1] if solid else []))
        if view == "3d":
            ops.element("stdBrick", 1, *range(1, 9), 1)
        elif view == "finite":
            ops.element("LadrunoBrick", 1, *range(1, 9), 1, "-formulation", "std", "-geom", "finite")
        elif flat:
            ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStress", 1)
        else:
            ops.section("LayeredShell", 1, 4, *[1, 0.25] * 4)
            ops.element("ShellMITC4", 1, 1, 2, 3, 4, 1)
        moved = [n for n, c in enumerate(corners, 1) if c[0]]
    times = [0.0]
    for dt, _, _ in PATH:
        times.append(times[-1] + dt)
    for dof in (1, 2):
        ops.timeSeries("Path", dof, "-time", *times, "-values", 0.0, *(step[dof] for step in PATH))
        ops.pattern("Plain", dof, dof)
        for n in moved:
            ops.sp(n, dof, 1.0)
    decks.analysis(ops, 1.0e-11)


WHAT = ("stress", "strain", "damage", "implexError", "crackState", "crackShear", "xcrackState", "nuCracked", "beta")


def _read(view):
    names = [w for w in WHAT if not (view == "finite" and w == "nuCracked")]
    row = {w: decks.resp(ops, view, w) for w in names}
    if view == "beamfiber":
        row["tieStress"] = decks.resp(ops, view, "tieStress")
    row["u"] = [u for n in sorted(ops.getNodeTags()) for u in ops.nodeDisp(n)]
    return row


def _go_on(view, steps):
    rows = []
    for dt, _, _ in PATH[steps]:
        ops.integrator("LoadControl", dt)
        assert ops.analyze(1) == 0, (view, steps, len(rows))
        rows.append(_read(view))
    return rows


def _apart(a, b):
    """The largest difference of two runs over the largest value of that quantity."""
    assert len(a) == len(b)
    worst = 0.0
    for what in a[0]:
        size = max(abs(x) for row in a for x in row[what])
        gap = max((abs(x - y) if x == x and y == y else float("inf")) for p, q in zip(a, b) for x, y in zip(p[what], q[what]))
        worst = max(worst, gap / size if size > 1e-25 else gap)
    return worst


def _whole_run(view, options, _done={}):
    """The run that is never stopped (once for every case)."""
    if (view, options) not in _done:
        _build(view, options)
        _done[view, options] = _go_on(view, slice(_last(view, options)))
    return _done[view, options]


def _save(folder):
    os.makedirs(folder, exist_ok=True)
    ops.database("File", os.path.join(folder, "db"))
    ops.save(1)


def _restore(folder, view=None):
    """Into the model that is there, or into an empty one for `view`."""
    if view:
        ops.wipe()
        ndm, ndf = {"planestress": (2, 2), "3d": (3, 3), "finite": (3, 3)}.get(view, (3, 6))
        ops.model("basic", "-ndm", ndm, "-ndf", ndf)
        ops.database("File", os.path.join(folder, "db"))
    ops.restore(1)
    decks.analysis(ops, 1.0e-11)


# --- the record ---------------------------------------------------------------------------------------------------------

def _records(folder):
    """(file, offset, values) of every concrete in a database: the vector with the two backbones in it. The layout is not
    written down here; n and the strains of the tension backbone find it, and those of the other one confirm it."""
    found = []
    tension, compression = ([float(len(x)), *x] for x in (decks.TE, decks.CE))
    for path in sorted(glob.glob(os.path.join(folder, "db.VECs.*"))):
        size = int(os.path.basename(path).split(".")[2])
        with open(path, "rb") as f:
            data = f.read()
        for start in range(8, len(data), 4 + 8 * size):             # int: number of records; then int tag, doubles
            values = struct.unpack_from("<%dd" % size, data, start)
            for i in range(size - 2 * (1 + 3 * MAXPTS) + 1):
                j = i + 1 + 3 * MAXPTS
                if list(values[i:i + 5]) == tension and list(values[j:j + 5]) == compression:
                    found.append((path, start, i, values))
    return found


def _behind_the_last_point(i):
    """Positions in the vector of the points nobody gave, for backbones that start at i."""
    return [b + 1 + MAXPTS * part + k for b in (i, i + 1 + 3 * MAXPTS) for part in range(3) for k in range(4, MAXPTS)]


POINTS = {"3d": 8, "platefiber": 16, "planestress": 4, "beamfiber": 1, "finite": 8}


def _another_material_first(view, seed):
    """30 points. The parser of the next material finds them on the stack: before #1495 more than half of its free slots
    held numbers of this one."""
    x = [1e-4 * k * seed for k in range(30)]
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("LadrunoRCFiniteStrain" if view == "finite" else "LadrunoRCConcrete", 77, decks.E, decks.NU,
                   "-Ce", *x, "-Cs", *(seed * (1.0 + k) for k in range(30)),
                   "-Te", *x, "-Ts", *(0.1 * seed * (1.0 + k) for k in range(30)))


@pytest.mark.parametrize("name", ["plain", "implex"])
@pytest.mark.parametrize("view", VIEWS)
def test_points_nobody_gave_are_zero(view, name, tmp_path):
    for steps in (1, 20):                                           # elastic, cracked
        _another_material_first(view, 1.0 + steps)
        _build(view, OPTIONS[name])
        _go_on(view, slice(steps))
        _save(str(tmp_path / str(steps)))
        records = _records(str(tmp_path / str(steps)))
        assert len(records) == POINTS[view]
        for _, _, i, values in records:
            assert [values[p] for p in _behind_the_last_point(i) if values[p] != 0.0][:4] == []
    ops.wipe()


CHILD_STEPS = (1, 26)


def _child(mode, folder, out):
    """save: every case, and the rows of the steps after it. go-on: the same from the databases in `folder`."""
    seed = float(os.environ["MALLOC_PERTURB_"])
    rows = {}
    for view in VIEWS:
        for name in ("plain", "implex"):
            for steps in CHILD_STEPS:
                key = "%s-%s-%d" % (view, name, steps)
                _another_material_first(view, seed)
                if mode == "save":
                    _build(view, OPTIONS[name])
                    _go_on(view, slice(steps))
                    _save(os.path.join(folder, key))
                else:
                    _restore(os.path.join(folder, key), view)
                rows[key] = _go_on(view, slice(steps, steps + 8))
    ops.wipe()
    with open(out, "w") as f:
        json.dump(rows, f)


@pytest.fixture(scope="module")
def processes(tmp_path_factory):
    """Two processes save the same models, and a third one goes on from what the first has saved. glibc fills new memory
    with MALLOC_PERTURB_, which differs, once its cache of small blocks is off; elsewhere the variables do nothing."""
    base = tmp_path_factory.mktemp("rc_processes")
    for run, mode, folder, fill in (("a", "save", "a", 85), ("b", "save", "b", 170), ("c", "go-on", "a", 42)):
        argv, env = pinned_child([os.path.abspath(__file__), mode, str(base / folder), str(base / (run + ".json"))])
        env.update(MALLOC_PERTURB_=str(fill), GLIBC_TUNABLES="glibc.malloc.tcache_count=0", MKL_NUM_THREADS="1", MKL_CBWR="COMPATIBLE")
        p = subprocess.run(argv, stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding="utf-8",
                           errors="replace", env=env, timeout=300)
        assert p.returncode == 0, (run, p.returncode, p.stdout[-1000:], p.stderr[-3000:])
    return base


@pytest.mark.parametrize("steps", CHILD_STEPS)
@pytest.mark.parametrize("name", ["plain", "implex"])
@pytest.mark.parametrize("view", VIEWS)
def test_two_processes_save_the_same_bytes(view, name, steps, processes):
    """Every file of the database, also what the elements and sections write."""
    a, b = (processes / run / ("%s-%s-%d" % (view, name, steps)) for run in "ab")
    files = sorted(f.name for f in a.iterdir())
    assert len(files) > 5 and files == sorted(f.name for f in b.iterdir())
    assert [f for f in files if (a / f).read_bytes() != (b / f).read_bytes()] == []


@pytest.mark.parametrize("steps", CHILD_STEPS)
@pytest.mark.parametrize("name", ["plain", "implex"])
@pytest.mark.parametrize("view", VIEWS)
def test_a_new_process_goes_on(view, name, steps, processes):
    a, b, c = (json.loads((processes / (run + ".json")).read_text())["%s-%s-%d" % (view, name, steps)] for run in "abc")
    assert _apart(a, b) < 1e-10                                     # the memory changes no result
    assert _apart(a, c) < 1e-10


# --- a restored run -------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("view, name", CASES)
def test_restored_run_is_the_whole_run(view, name, tmp_path):
    """`quad` moves its Gauss points by the last digit when it is restored (#1268), so not every view comes back exactly."""
    options = OPTIONS[name]
    whole, last = _whole_run(view, options), _last(view, options)
    # the path visits the state it is there for
    assert whole[-1]["damage"][0] > 0.3 and (last == 15 or max(r["damage"][1] for r in whole) > 0.05)
    if name in SHEAR:
        assert whole[-1]["crackState"][0] == 1.0
    if "xcrack" in name:
        assert whole[-1]["xcrackState"][1] > 1e-4
    if view == "beamfiber" and last > 15:
        assert max(abs(s) for r in whole for s in r["tieStress"]) > 6.0         # they yield
    for at in [n for n in SAVE_AT if n < last]:
        for how in ("empty model", "in place", "another material"):
            folder = str(tmp_path / ("%d %s" % (at, how)))
            _build(view, options)
            _go_on(view, slice(at))
            _save(folder)
            if how == "in place":
                _go_on(view, slice(at, at + 3))                      # the state that is there is a later one
                _restore(folder)
            elif how == "empty model":
                _restore(folder, view)
            else:                                                    # other laws and another history under the same tag
                other = OPTIONS["implex-stiffening" if name != "implex-stiffening" else "regularized"]
                _build(view, other)
                _go_on(view, slice(3))
                ops.database("File", os.path.join(folder, "db"))
                _restore(folder)
            assert _apart(whole[at:], _go_on(view, slice(at, last))) < 1e-10, (at, how)
    ops.wipe()


@pytest.mark.parametrize("view, name", [c for c in CASES if c[1] in ("beta-nu", "stiffening", "xcrack")])
def test_a_restored_material_saves_the_same_record(view, name, tmp_path):
    """Nothing that is sent is lost on the way back. (-implex sends the time step of its last trial too: that is another
    one after a restore, and the next trial sets it.)"""
    _build(view, OPTIONS[name])
    _go_on(view, slice(min(26, _last(view, OPTIONS[name]) - 1)))
    _save(str(tmp_path / "1"))
    _restore(str(tmp_path / "1"), view)
    _save(str(tmp_path / "2"))
    ops.wipe()
    first, second = ([struct.pack("<%dd" % len(r[3]), *r[3]) for r in _records(str(tmp_path / f))] for f in "12")
    assert len(first) == POINTS[view]
    assert first == second


@pytest.mark.parametrize("view", VIEWS)
def test_database_of_an_older_build(view, tmp_path):
    """Its free slots hold any number. They must not reach a result."""
    at, folder = 12, str(tmp_path)
    for name in ("plain", "implex-stiffening"):
        whole = _whole_run(view, OPTIONS[name])
        _build(view, OPTIONS[name])
        _go_on(view, slice(at))
        _save(os.path.join(folder, name))
        ops.wipe()
        for path, start, i, _ in _records(os.path.join(folder, name)):
            with open(path, "r+b") as f:
                for k, p in enumerate(_behind_the_last_point(i)):
                    f.seek(start + 8 * p)
                    f.write(struct.pack("<d", (float("nan"), 1e300, -7.0, float("inf"))[k % 4]))
        _restore(os.path.join(folder, name), view)
        assert _apart(whole[at:], _go_on(view, slice(at, len(whole)))) < 1e-10
    ops.wipe()


if __name__ == "__main__":
    _child(*sys.argv[1:])
