"""#1614: `mpm traction` beside `mpm antiLocking fbar` in assembled mode A.

Until #1614 one traction, also one of 0 Pa, took a single-phase model from the step path that has the F-bar to the one
that has none, without a message. Now a traction adds nodal forces and nothing else. The rows:

* a traction of 0 changes no bit of a run with the F-bar, under every setting (T1, T9), after a mid-run start (T6),
  a restart (T7), a reset and a failed attempt (T8); the counts say that the F-bar was on;
* the load itself: linear in t (T2), the stress patch (T3), the impulse of a free block (T3b), the forces of the base
  and of the loaded row, the load factor (T9), a two-phase body and a plate, which stay on the general path (T12);
* the answer: a strip load on a nearly incompressible block against a numpy solution (T4), the tangent (T5);
* a pack written by a build that left the F-bar off says so once (T10); what stays refused, and the words (T11);
* a traction beside `mpm baseAcceleration` (#1639, T13): the momentum and the stress against closed forms, the same record
  as a particle body force, the explicit mode, both of them 0, a restart, `loadConst`, and what is refused.

Most rows run in both drivers, in 2D and 3D, on the GIMP and the linear basis. The file takes
about 70 seconds (69 and 82 s measured).
"""
from __future__ import annotations

import itertools
import re
import struct
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mpm_traction_reference as R  # noqa: E402

pytestmark = pytest.mark.zone_a

H, RHO, G = 0.25, 1700.0, 9.81
DT = {"implicit": 0.005, "quasiStatic": 0.2}
FIELDS = ("x", "v", "a", "F", "sig", "sigHat", "V", "epsHat", "sigZZ")
BASES = ("gimp", "linear")
ALL = list(itertools.product(("implicit", "quasiStatic"), (2, 3), BASES))
IDS = ["%s-%dd-%s" % k for k in ALL]
every = pytest.mark.parametrize("mode,nd,basis", ALL, ids=IDS)
SPACE = list(itertools.product((2, 3), BASES))
space = pytest.mark.parametrize("nd,basis", SPACE, ids=["%dd-%s" % k for k in SPACE])


@pytest.fixture(scope="module")
def ops():
    from _testbed import ops as o
    if not hasattr(o, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
    yield o
    o.wipe()


# --------------------------------------------------------------------------- #
#  The deck: a block of 1 m on a floor (or free), 2 particles per axis         #
# --------------------------------------------------------------------------- #
def lst(v):
    return [float(q) for q in v] if hasattr(v, "__len__") else [float(v)]


def traction(ops, nd, t, name="q", face="xmin", lo=None, hi=None):
    ops.mpm("traction", name, face, *(lo or [0.0] * nd), *(hi or [1.0] * nd),
            *(t if hasattr(t, "__len__") else [t] + [0.0] * (nd - 1)))


def analysis(ops, mode, dt=None, tol=1e-6, handler=("Transformation",), integ=("Newmark", .5, .25)):
    ops.constraints(*handler)
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", tol, 40)
    ops.algorithm("Newton")
    if mode == "quasiStatic":
        ops.integrator("LoadControl", dt or DT[mode])
        ops.analysis("Static", "-noWarnings")
    else:
        ops.integrator(*integ)
        ops.analysis("Transient", "-noWarnings")


def build(ops, mode, nd, basis, fbar=True, t=None, nu=.49, mat="elastic", cells=None, box=None, before=(), fix=True,
          gravity=True, more=(), at=None, **k):
    ops.wipe()
    at = at or [0.] * nd                                                       # the origin of the grid, and of the body
    ops.model("basic", "-ndm", nd, "-ndf", nd)
    E = 2.0e6
    if mat == "elastic":
        ops.nDMaterial("ElasticIsotropic", 1, E, nu)
    elif mat == "j2":
        ops.nDMaterial("LadrunoJ2", 1, E / (3 * (1 - 2 * nu)), E / (2 * (1 + nu)), "-iso", "voce", 1.5e4, 0., 0., 1e5)
    else:
        ops.nDMaterial("DruckerPrager", 1, E / (3 * (1 - 2 * nu)), E / (2 * (1 + nu)), 1.3e4, .21, .063, 0., 0., 0., 0.,
                       1.0 if mat == "dp" else 0.0, 0., 1.7)
    ops.timeSeries("Linear", 7)
    ops.timeSeries("Constant", 8)
    ops.mpm("grid", 1, "-origin", *at, "-h", H, "-cells", *(cells or ([6, 6] if nd == 2 else [5, 5, 5])),
            "-basis", basis)
    ops.mpm("mode", mode)
    ops.mpm("body", 1, "box", *(box or [*at, *[c + 1. for c in at]]), "-ppc", 2, "-mat", 1, "-rho", RHO)
    for a in before:
        ops.mpm(*a)
    if fix:
        ops.mpm("fix", "ymin" if nd == 2 else "zmin", "xyz"[:nd])
    if gravity:
        ops.mpm("gravity", *[0.] * (nd - 1), -G)
    ops.mpm("timeSeries", 7 if mode == "quasiStatic" else 8)
    if fbar:
        ops.mpm("antiLocking", "fbar")
    for a in more:
        ops.mpm(*a)
    if t is not None:
        traction(ops, nd, t, lo=at, hi=[c + 1. for c in at])
    analysis(ops, mode, **k)


def go(ops, mode, n, dt=None):
    for _ in range(n):
        assert ops.mpm("analyze", 1, dt or DT[mode]) == 0


def state(ops):
    return {f: lst(ops.mpm("particleData", f)) for f in FIELDS}


def bits(ops):
    s = state(ops)
    return {f: struct.pack("%dd" % len(s[f]), *s[f]) for f in s}


def run(ops, n, mode, nd, basis, **k):
    build(ops, mode, nd, basis, **k)
    go(ops, mode, n)
    return bits(ops)


def counts(ops):
    return lst(ops.mpm("info", "antiLockingCounts"))


def changed(a, b):
    return [f for f in a if a[f] != b[f]]


def data(ops, field, width):
    return np.array(lst(ops.mpm("particleData", field))).reshape(-1, width)


# --------------------------------------------------------------------------- #
#  A traction adds a load and changes nothing else                             #
# --------------------------------------------------------------------------- #
@every
def test_t1_a_traction_of_zero_changes_no_bit(ops, mode, nd, basis):
    a = run(ops, 4, mode, nd, basis)
    n = counts(ops)
    assert n == [4 * 8 ** nd, 0]
    assert changed(a, run(ops, 4, mode, nd, basis, t=0.0)) == [] and counts(ops) == n


@every
def test_t2_the_answer_is_linear_in_a_small_traction(ops, mode, nd, basis):
    s = []
    for t in (None, 5.0, 10.0):
        run(ops, 3, mode, nd, basis, t=t, tol=1e-7)
        s.append((data(ops, "x", nd), data(ops, "sig", 1)))
    d1, d2 = s[1][0] - s[0][0], s[2][0] - s[0][0]
    assert d1[:, 0].mean() > 0.0
    assert abs(d2 - 2 * d1).max() < 1e-5 * abs(d2).max()
    assert abs(s[1][1] - s[0][1]).max() < 1e-3 * abs(s[0][1]).max()          # the old jump: 0.86 to 2.04


@pytest.mark.parametrize("fbar", [False, True], ids=["off", "fbar"])
@space
def test_t3_patch(ops, nd, basis, fbar):
    """A block that fills the grid on rollers, normal tractions on the other faces, one static step to 3.5 % (2D) and
    5.6 % (3D): the first Piola stress is t in every particle."""
    t = [-1.0e5, -2.0e5, -0.5e5][:nd]
    roll = [("fix", f, a) for f, a in zip(("xmin", "ymin", "zmin"), "xyz")][:nd]
    load = [("traction", "t%d" % d, ("xmax", "ymax", "zmax")[d], *[0.] * nd, *[1.] * nd,
             *[t[d] if a == d else 0. for a in range(nd)]) for d in range(nd)]
    build(ops, "quasiStatic", nd, basis, fbar=fbar, cells=[4] * nd, fix=False, gravity=False, more=roll + load, dt=1.,
          tol=1e-5)
    go(ops, "quasiStatic", 1, 1.0)
    F, q = data(ops, "F", nd * nd).reshape(-1, nd, nd), data(ops, "sig", nd + len(R.SHEAR[nd]))
    S = np.zeros_like(F)
    for d in range(nd):
        S[:, d, d] = q[:, d]
    for k, (i, j) in enumerate(R.SHEAR[nd]):
        S[:, i, j] = S[:, j, i] = q[:, nd + k]
    P = np.linalg.det(F)[:, None, None] * S @ np.linalg.inv(F).transpose(0, 2, 1)
    assert abs(P - np.diag(t)).max() < 1e-9 * max(map(abs, t))
    assert min(F[0].diagonal()) < 0.97 and counts(ops) == [8 ** nd if fbar else 0, 0]


@pytest.mark.parametrize("fbar", [False, True], ids=["off", "fbar"])
@space
def test_t3b_impulse_of_a_free_block(ops, nd, basis, fbar):
    """sum m v = t A (T - dt/2): Newmark 1/2 starts from a = 0. The F-bar's forces add nothing."""
    run(ops, 10, "implicit", nd, basis, fbar=fbar, fix=False, gravity=False, t=2.0e4, cells=[8] + [4] * (nd - 1))
    mv = data(ops, "v", nd).sum(0) * RHO * (H / 2) ** nd
    want = 2.0e4 * (10 - .5) * DT["implicit"]
    assert abs(mv[0] / want - 1) < 1e-12 and abs(mv[1:]).max() < 1e-12 * want
    assert counts(ops) == [10 * 8 ** nd if fbar else 0, 0]


# --------------------------------------------------------------------------- #
#  The answer: against numpy, and the tangent                                  #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("fbar", [False, True], ids=["off", "fbar"])
@space
def test_t4_strip_load_against_numpy(ops, nd, basis, fbar):
    """nu 0.499, one static step. The block is narrower than the grid and moved along the surface, so that GIMP is
    not the linear basis. The driver with the F-bar gives the solution with the strain of the cell centre, and is far
    from the one without it (before #1614 it gave that one)."""
    n, body, off = (([6, 4], [4, 4], [.04, 0.]) if nd == 2 else ([5, 5, 3], [3, 3, 3], [.04, .09, 0.]))
    top, q, nu = nd - 1, 10.0, .499
    force = [.3 * q] + [0.] * (nd - 2) + [-q]
    load = {}
    for x in itertools.product(*[range(k + 1) for k in n]):
        f = np.prod([R.hat(x[e] * H, H, .25, .5) for e in range(nd - 1)]) if x[top] == n[top] else 0.
        if f:
            load[x] = [f * c for c in force]
    ref = {bar: R.solve(nd, n, H, 2, 2.0e6, nu, basis, bar, load, lambda x, a: x[top] <= 0, body, off)
           for bar in (False, True)}
    face = ("traction", "q", "ymax" if nd == 2 else "zmax", *[.25] * (nd - 1), 0., *[.5] * (nd - 1), n[top] * H, *force)
    build(ops, "quasiStatic", nd, basis, fbar=fbar, nu=nu, cells=n, box=[0.] * nd + [k * H for k in body], gravity=False,
          before=[("massCutoff", 1e-9), ("shift", 1, *off)], more=[face], dt=1.)
    x0 = data(ops, "x", nd)
    go(ops, "quasiStatic", 1, 1.0)
    s = data(ops, "sig", nd + len(R.SHEAR[nd]))
    r = {bar: np.array([ref[bar][tuple(np.round(x, 9))] for x in x0]) for bar in ref}
    assert abs(s - r[fbar]).max() < 1e-5 * abs(r[fbar]).max()
    assert abs(s - r[not fbar]).max() > 0.5 * abs(r[fbar]).max()
    assert counts(ops) == [len(x0) if fbar else 0, 0]


@every
def test_t4b_a_grid_away_from_the_origin(ops, mode, nd, basis):
    """The traction of `xmin` and one on a part of the top, with the whole model moved: the same answer."""
    out = []
    for at in ([0., 0., 0.][:nd], [-3., 2.5, -7.25][:nd]):
        lo, hi = [c + .1 for c in at], [c + .8 for c in at]
        lo[-1], hi[-1] = at[-1], at[-1] + 1.
        top = ("traction", "top", "ymax" if nd == 2 else "zmax", *lo, *hi, 1e3, *[0.] * (nd - 2), -4e3)
        build(ops, mode, nd, basis, t=2e4, at=at, more=[top], cells=[6, 4] if nd == 2 else [6, 6, 4], tol=1e-8)
        go(ops, mode, 3)
        s = state(ops)
        s["x"] = [x - at[i % nd] for i, x in enumerate(s["x"])]
        out.append({f: np.array(s[f]) for f in ("x", "v", "F", "sig")})
    for f in out[0]:
        assert abs(out[0][f] - out[1][f]).max() <= 1e-8 * abs(out[0][f]).max(), f
    assert out[0]["x"].reshape(-1, nd)[:, 0].mean() > .5 + 1e-5


@every
def test_t5_tangent(ops, mode, nd, basis):
    N = 8 ** nd
    build(ops, mode, nd, basis, t=2.0e4)
    its = []
    for _ in range(3):
        go(ops, mode, 1)
        its.append(ops.testIter())
    assert max(its) <= 3 and counts(ops) == [3 * N, 0]
    full = lst(ops.mpm("debug", "tangentCheck", 1e-4, 1e-7))
    ops.mpm("tangent", "reduced")
    reduced = lst(ops.mpm("debug", "tangentCheck", 1e-4, 1e-7))
    assert full[0] < 1e-8 < 1e-4 < reduced[0]                                 # reduced has no F-bar terms
    A = [1e-3, 2e-3, -1e-3, 3e-3] if nd == 2 else [1e-3, 2e-3, 0., -1e-3, 3e-3, 0., 1e-3, 0., -2e-3]
    assert lst(ops.mpm("debug", "affineCheck", *A, *[0.] * nd))[2] == N       # every element has the F-bar path


# --------------------------------------------------------------------------- #
#  Mid-run start, restart, reset, a failed attempt                             #
# --------------------------------------------------------------------------- #
@every
def test_t6_a_traction_that_comes_in_the_run(ops, mode, nd, basis):
    N = 8 ** nd
    run(ops, 3, mode, nd, basis)
    traction(ops, nd, 2000.)
    go(ops, mode, 3)
    late = bits(ops)
    assert counts(ops) == [6 * N, 0] and set(lst(ops.mpm("particleData", "antiLocking"))) == {1.0}
    run(ops, 3, mode, nd, basis, t=0.0)                                       # on this path from the start
    traction(ops, nd, 2000., name="q2")
    go(ops, mode, 3)
    assert changed(late, bits(ops)) == []


def reopen(ops, folder, nd, mode):
    ops.wipe()
    ops.model("basic", "-ndm", nd, "-ndf", nd)
    ops.database("File", str(folder))
    ops.restore(1)
    analysis(ops, mode)


@every
def test_t7_restart(ops, tmp_path, mode, nd, basis):
    ref = run(ops, 6, mode, nd, basis, t=2000.)
    n = counts(ops)
    assert n == [6 * 8 ** nd, 0]
    run(ops, 3, mode, nd, basis, t=2000.)
    ops.database("File", str(tmp_path / "db"))
    ops.save(1)
    go(ops, mode, 2)
    ops.restore(1)
    go(ops, mode, 3)
    assert changed(ref, bits(ops)) == [] and counts(ops) == n
    reopen(ops, tmp_path / "db", nd, mode)
    go(ops, mode, 3)
    assert changed(ref, bits(ops)) == [] and counts(ops) == n


@every
def test_t8_reset_and_a_failed_attempt(ops, mode, nd, basis):
    ref = run(ops, 3, mode, nd, basis, t=2000.)
    n = counts(ops)
    assert n == [3 * 8 ** nd, 0]
    ops.mpm("reset")
    ops.setTime(0.0)
    go(ops, mode, 3)
    assert changed(ref, bits(ops)) == [] and counts(ops) == n
    build(ops, mode, nd, basis, t=2000.)
    ops.mpm("debug", "failAttempt", 2, 1, "afterTrial")
    go(ops, mode, 2)                                                          # the second step is cut in two
    assert ops.mpm("info", "retries") == 1 and counts(ops) == [ops.mpm("info", "acceptedSteps") * 8 ** nd, 0] == n


# --------------------------------------------------------------------------- #
#  The other settings, and the forces                                          #
# --------------------------------------------------------------------------- #
def lid(nd):
    return ("gridvel", "lid", "box", *([-.1, .99, .55, 1.01] if nd == 2 else [-.1, -.1, .99, .55, 1.1, 1.01]), "v",
            *[0.] * (nd - 1), -.05)


SETTINGS = {
    "tangent-reduced": lambda nd: dict(more=[("tangent", "reduced")]),
    "kinematics-small": lambda nd: dict(more=[("kinematics", "small")]),
    "emptyNodes-exclude": lambda nd: dict(more=[("emptyNodes", "exclude")]),
    "emptyNodes-ghost": lambda nd: dict(more=[("emptyNodes", "ghost", 1e-3)]),
    "penalty": lambda nd: dict(handler=("Penalty", 1e9, 1e9)),
    "gridvel": lambda nd: dict(more=[lid(nd)]),
    "J2": lambda nd: dict(mat="j2"),
    "DruckerPrager": lambda nd: dict(mat="dp"),
    "opening": lambda nd: dict(mat="dp0", more=[("opening", "closed")]),
    "failed-attempt": lambda nd: dict(more=[("debug", "failAttempt", 2, 1, "afterTrial")]),
    "HHT": lambda nd: dict(integ=("HHT", .9)),
    "GeneralizedAlpha": lambda nd: dict(integ=("GeneralizedAlpha", 1., .8)),
    "rayleigh": lambda nd: dict(more=[("rayleigh", 2., 1e-4)]),
    "flip": lambda nd: dict(more=[("flip", .9)]),
    "baseAcceleration": lambda nd: dict(more=[("baseAcceleration", "x", 8, "-factor", 3.)]),
}
DYNAMIC = ("HHT", "GeneralizedAlpha", "rayleigh", "flip", "baseAcceleration")
ROWS = [(m, nd, s) for m in DT for nd in (2, 3) for s in SETTINGS if m == "implicit" or s not in DYNAMIC]


@pytest.mark.parametrize("mode,nd,setting", ROWS, ids=["%s-%dd-%s" % r for r in ROWS])
def test_t9_a_traction_of_zero_under_every_setting(ops, mode, nd, setting):
    k = dict(cells=[6, 4] if nd == 2 else [5, 5, 4], tol=1e-5, **SETTINGS[setting](nd))
    a = run(ops, 3, mode, nd, "gimp", **k)
    n = counts(ops)
    assert n[0] > 0
    assert changed(a, run(ops, 3, mode, nd, "gimp", t=0.0, **k)) == [] and counts(ops) == n


def base_force(ops, nd):
    """The sum of the reactions of the floor, and of the free nodes of the row x = 0 (there: the traction itself)."""
    ops.reactions()
    tags = ops.getNodeTags()
    r = np.array([[ops.nodeReaction(q, a + 1) for a in range(nd)] for q in tags])
    x = np.array([ops.nodeCoord(q) for q in tags])
    floor = abs(x[:, -1]) < 1e-9
    return r[floor].sum(0), r[~floor & (abs(x[:, 0]) < 1e-9)].sum(0)


@space
def test_t9_forces_and_load_factor(ops, nd, basis):
    """The floor's node of the loaded row takes its share t A h/2 directly, so the row and the floor hold 1 - h/2."""
    T, W = 2.0e4, RHO * G
    run(ops, 2, "quasiStatic", nd, basis, t=T, tol=1e-7)
    lam = ops.getTime()
    floor, row = base_force(ops, nd)
    assert lam == pytest.approx(.4)
    assert floor[0] == pytest.approx(-lam * T * (1 - H / 2), rel=1e-10) and row[0] == pytest.approx(-floor[0], rel=1e-10)
    assert floor[-1] == pytest.approx(lam * W, rel=1e-10)
    out = []
    for t, dl in ((T / 2, .2), (T, .1)):
        build(ops, "quasiStatic", nd, basis, t=t, tol=1e-7, gravity=False, dt=dl)
        go(ops, "quasiStatic", 1, dl)
        out.append(bits(ops))
    assert changed(*out) == []


GENERAL = [("implicit", True, False), ("implicit", True, True), ("implicit", False, True), ("quasiStatic", False, True)]


@pytest.mark.parametrize("mode,two,plate", GENERAL, ids=["two-phase", "two-phase-plate", "plate", "plate-quasiStatic"])
@space
def test_t12_the_general_path_carries_the_traction(ops, nd, basis, mode, two, plate):
    """A two-phase body and a plate stay on the general step path, whose grid nodes have a pressure too. The sum of the
    floor's forces is the traction (as above), the weight and the plate's force. `implicit` with one very long step of
    backward differences is the static answer."""
    T, F, W = 2.0e4, 500., RHO * G
    more = [("twoPhase", 1, "-Kf", 2.2e7, "-poro", .4, "-rhoF", 1000., "-perm", *[1e-6] * nd)] if two else []
    more += [("plate", "ymax" if nd == 2 else "zmax", F)] if plate else []
    build(ops, mode, nd, basis, fbar=False, nu=.3, t=T, more=more, cells=[6, 4] if nd == 2 else [5, 5, 4],
          integ=("Newmark", 1., .5), dt=1.)
    go(ops, mode, 1, 1.0 if mode == "quasiStatic" else 1e4)
    floor, _ = base_force(ops, nd)
    assert floor[0] == pytest.approx(-T * (1 - H / 2), rel=1e-9)
    assert floor[-1] == pytest.approx(W + (F if plate else 0.), rel=1e-9)


# --------------------------------------------------------------------------- #
#  Old packs                                                                   #
# --------------------------------------------------------------------------- #
ODD = 1.2345678901234e-9            # the last particle body force: the pack's next number is the F-bar switch


def fbar_on_in_the_pack(folder):
    """An old build ran F-bar and a traction with the F-bar off, and saved the switch as on. The same state comes from
    a run without F-bar, once its switch is turned in the record."""
    hits = 0
    for f in folder.glob("db.VECs.*"):
        raw = bytearray(f.read_bytes())
        at = raw.find(struct.pack("d", ODD))
        if at < 0:
            continue
        assert struct.unpack_from("d", raw, at + 8) == (0.0,) and raw.count(struct.pack("d", ODD)) == 1
        struct.pack_into("d", raw, at + 8, 1.0)
        f.write_bytes(raw)
        hits += 1
    assert hits == 1


def pack(ops, folder, mode, fbar, t, old=False, version=None, late=False, step=True):
    force = [0.] * (2 * 64 - 1) + [ODD]
    build(ops, mode, 2, "gimp", fbar=fbar, t=t, more=[("particleBodyForce", *force)] if old else [])
    if step:
        go(ops, mode, 3)
    else:                                                 # the hook makes the elements that a save needs, and no flags
        ops.mpm("debug", "tangentCheck", 1e-4, 1e-7)
    if late:
        traction(ops, 2, 2000.)
        go(ops, mode, 1)
    if version:
        ops.mpm("debug", "packVersion", version)
    ops.database("File", str(folder / "db"))
    ops.save(1)
    if old:
        fbar_on_in_the_pack(folder)


def warned(capfd):
    return len(re.findall(r"WARNING mpm restart pack -- [^\n]*#1614", capfd.readouterr().err))


@pytest.mark.parametrize("mode", list(DT))
def test_t10_a_pack_of_a_build_without_the_fbar_warns_once(ops, capfd, tmp_path, mode):
    pack(ops, tmp_path, mode, False, 2000., old=True)
    reopen(ops, tmp_path / "db", 2, mode)
    assert warned(capfd) == 0 and ops.mpm("info", "antiLocking") == 1
    go(ops, mode, 1)
    assert warned(capfd) == 1
    go(ops, mode, 1)
    assert warned(capfd) == 0 and counts(ops) == [2 * 64, 0]


def test_t10_debug_assemble_first_warns_too(ops, capfd, tmp_path):
    pack(ops, tmp_path, "implicit", False, 2000., old=True)
    reopen(ops, tmp_path / "db", 2, "implicit")
    warned(capfd)
    ops.mpm("debug", "assemble", str(tmp_path / "k.txt"), DT["implicit"])
    assert warned(capfd) == 1
    go(ops, "implicit", 2)
    assert warned(capfd) == 0


QUIET = {"both": dict(fbar=True, t=2000.), "fbar-only": dict(fbar=True, t=None), "traction-only": dict(fbar=False, t=2000.),
         "traction-late": dict(fbar=True, t=None, late=True), "version-6": dict(fbar=True, t=2000., version=6),
         "version-5": dict(fbar=True, t=2000., version=5),         # 5: such a pack has no flags, so nothing is said
         "no-step": dict(fbar=True, t=2000., step=False),          # no flags either, and nothing was wrong
         "no-step-implicit": dict(fbar=True, t=2000., step=False, mode="implicit")}


@pytest.mark.parametrize("case", list(QUIET))
def test_t10_no_warning_for_the_packs_of_this_build(ops, capfd, tmp_path, case):
    k = {"mode": "quasiStatic", **QUIET[case]}
    pack(ops, tmp_path, **k)
    reopen(ops, tmp_path / "db", 2, k["mode"])
    go(ops, k["mode"], 2)
    assert warned(capfd) == 0


# --------------------------------------------------------------------------- #
#  What stays refused                                                          #
# --------------------------------------------------------------------------- #
def refused(ops, capfd, mode, words, dt=None):
    before = bits(ops)
    capfd.readouterr()
    with pytest.raises(Exception):
        ops.mpm("analyze", 1, dt or DT[mode])
    text = " ".join(capfd.readouterr().err.split())
    assert words in text, text
    assert changed(before, bits(ops)) == []


TWO = ("twoPhase", 1, "-Kf", 2.2e7, "-poro", .4, "-rhoF", 1000., "-perm", 1e-6, 1e-6)
REFUSED = {
    "plate": ("quasiStatic", ("plate", "ymax", 100.),
              "`mpm antiLocking fbar` is refused with a two-phase body or a plate (no tested composition with the u-p"
              " coupling"),
    "two-phase": ("implicit", TWO, "`mpm antiLocking fbar` is refused with a two-phase body or a plate"),
    "route-S": ("explicit", ("flip", 1.0),
                "`mpm antiLocking fbar` is refused with a two-phase body, a plate, pfix or a traction in route S"),
    "matrix-free": ("quasiStatic", ("solver", "matrixFree"), "`mpm traction`: the matrix-free step has no traction"),
}


@pytest.mark.parametrize("case", list(REFUSED))
def test_t11_refusals(ops, capfd, case):
    mode, setting, words = REFUSED[case]
    build(ops, "implicit" if mode == "explicit" else mode, 2, "gimp", t=2000., nu=.3, more=[setting], cells=[6, 4])
    if mode == "explicit":
        ops.wipeAnalysis()
        ops.mpm("mode", "explicit")
    refused(ops, capfd, mode, words, 1e-5 if mode == "explicit" else None)


@pytest.mark.parametrize("mode", list(DT))
def test_t11_a_load_of_the_user_on_a_grid_node(ops, capfd, mode):
    """Also with a traction, and without the F-bar (before #1614 that step did not look, and the load acted on the grid)."""
    build(ops, mode, 2, "gimp", fbar=False, t=2000.)
    go(ops, mode, 1)
    node = min(ops.getNodeTags(), key=lambda n: sum(abs(c - 1.) for c in ops.nodeCoord(n)))
    ops.pattern("Plain", 50, 8)
    ops.load(node, 1000., 0.)
    refused(ops, capfd, mode, "belong to the MPM host")


@pytest.mark.parametrize("tie", [True, False], ids=["seam-row", "free-FE-DOF"])
def test_t11_no_traction_beside_free_fe_dofs(ops, capfd, tie):
    """A choice until a test holds it: the reason is no longer another step path."""
    build(ops, "quasiStatic", 2, "gimp", t=2000.)
    ops.node(9001, .55, .65)
    if tie:
        ops.mpm("seam", "s", "-nodes", 9001)
    else:                                                 # a spring keeps the node, so that only its DOFs are the reason
        ops.node(9002, .55, .65)
        ops.fix(9002, 1, 1)
        ops.uniaxialMaterial("Elastic", 5, 1e3)
        ops.element("zeroLength", 1, 9002, 9001, "-mat", 5, 5, "-dir", 1, 2)
    refused(ops, capfd, "quasiStatic", "no test holds it with a traction")


# --------------------------------------------------------------------------- #
#  T13: with the acceleration of the base (#1639)                              #
# --------------------------------------------------------------------------- #
# The load factor (traction, weight) and the record at the ends of the steps: multiples of 1/64, as the steps are
SDT = 2.0 ** -8
LAM = [0., .5, 1., .75, .25, 1.25, 1., .5, 1.5]
REC = [0., 3., -2., 4., 5., -1., 2., 3., -4.]
STEPS = len(REC) - 1
STILL = [0.] * (STEPS + 1)
AXES = {2: [1., -.5], 3: [1., -.5, .25]}                                       # the factor of the record on each axis
PUSH = {2: [2.0e4, -5.0e3], 3: [2.0e4, -5.0e3, 2.5e3]}
fbars = pytest.mark.parametrize("fbar", [False, True], ids=["off", "fbar"])


def shake(ops, nd, rec=REC):
    """After build(): the load factor is LAM, and every axis takes the record with its factor. None: no record"""
    ops.timeSeries("Path", 20, "-dt", SDT, "-values", *LAM, 0.)
    ops.mpm("timeSeries", 20)
    if rec is not None:
        ops.timeSeries("Path", 21, "-dt", SDT, "-values", *rec, 0.)
        for d, f in enumerate(AXES[nd]):
            ops.mpm("baseAcceleration", "xyz"[d], 21, "-factor", f)


def base(ops):
    """(a, v) of the base, one value per axis each"""
    q = lst(ops.mpm("info", "baseAcceleration"))
    return q[:len(q) // 2], q[len(q) // 2:]


def end(ops):
    return bits(ops), counts(ops), base(ops), ops.getTime()


FREE = {"block": [], "plate": [("plate", "ymin", 1.2e4)],
        "two-phase": [("twoPhase", 1, "-Kf", 2.2e7, "-poro", .4, "-rhoF", 1000., "-perm", 1e-6, 1e-6)]}


@pytest.mark.parametrize("nd,basis,fbar,what", [(nd, b, f, "block") for nd, b in SPACE for f in (False, True)]
                         + [(2, b, False, w) for b in BASES for w in ("plate", "two-phase")])
def test_t13_only_the_traction_gives_a_free_body_momentum(ops, nd, basis, fbar, what):
    """Nothing holds the body. Seen from the ground its momentum is the impulse of the traction, with the load factor, and
    of the plate; the base moves away below it. Newmark 1/2, 1/4 moves the centre of mass by the trapezoidal rule. A plate
    and a two-phase body are on the general step path."""
    y = 0. if what == "plate" else .5
    push = np.array([2.0e4, 0.] if what == "plate" else PUSH[nd])              # a plate takes its nodes' share (#1681)
    lo, hi = [0.] + [y] * (nd - 1), [1.] + [y + 1.] * (nd - 1)
    build(ops, "implicit", nd, basis, fbar=fbar, nu=.3, fix=False, gravity=False, cells=[8] * nd, box=lo + hi,
          more=FREE[what] + [("traction", "q", "xmin", *lo, *hi, *push)], tol=1e-7)
    shake(ops, nd)
    x0 = data(ops, "x", nd).mean(0)
    go(ops, "implicit", STEPS, SDT)
    push = push + (np.array([0., 1.2e4]) if what == "plate" else 0.)
    ground, v, x = np.outer(LAM, push / RHO), np.zeros(nd), np.zeros(nd)
    acc = ground - np.outer(REC, AXES[nd])
    for p, q in zip(acc, acc[1:]):
        x += SDT * v + .25 * SDT ** 2 * (p + q)
        v += .5 * SDT * (p + q)
    got = data(ops, "v", nd).mean(0)
    most = (1e-5 if what == "plate" else 1e-9) * abs(v).max()                  # a plate on GIMP: 3e-6
    assert abs(got - v).max() < most
    assert abs(data(ops, "x", nd).mean(0) - x0 - x).max() < most * STEPS * SDT
    assert abs(got + base(ops)[1] - SDT * (ground.sum(0) - .5 * (ground[0] + ground[-1]))).max() < most
    assert counts(ops) == [STEPS * 8 ** nd if fbar else 0, 0]


@fbars
@space
def test_t13_a_traction_that_carries_the_block_with_the_base(ops, nd, basis, fbar):
    """t = rho L a on one end gives the block the acceleration of the base, so it does not move in the frame of the base,
    and the force in its section at x is rho a (L - x). Both grow in 1/2 s, slowly against its longest period of 0.06 s."""
    a, n = 4.0, 48
    lo, hi = [0.] + [.25] * (nd - 1), [1.] + [.75] * (nd - 1)
    build(ops, "implicit", nd, basis, fbar=fbar, nu=.3, fix=False, gravity=False, cells=[6] + [4] * (nd - 1), box=lo + hi,
          more=[("rayleigh", 20., 0.), ("traction", "q", "xmin", *lo, *hi, RHO * a, *[0.] * (nd - 1))], tol=1e-7)
    ops.timeSeries("Path", 20, "-time", 0., .5, 1e9, "-values", 0., 1., 1.)
    ops.mpm("timeSeries", 20)
    ops.mpm("baseAcceleration", "x", 20, "-factor", a)
    x0 = data(ops, "x", nd)
    go(ops, "implicit", n, 4 * SDT)
    way = a * (.5 ** 2 / 6 + .5 * .5 * .25 + .5 * .25 ** 2)                    # of the base
    assert base(ops)[1][0] == pytest.approx(.5 * a)
    dx = data(ops, "x", nd) - x0
    assert abs(dx.mean(0)).max() < 1e-9 * way and abs(dx).max() < .01 * way
    s, cell = data(ops, "sig", nd + len(R.SHEAR[nd]))[:, 0], (x0[:, 0] // H).astype(int)
    N = np.array([s[cell == c].mean() for c in range(4)])
    assert abs(N + RHO * a * (1. - (np.arange(4) + .5) * H)).max() < .01 * RHO * a


@fbars
@pytest.mark.parametrize("basis", BASES)
def test_t13_a_load_has_no_inertia_and_stays_at_its_place_in_the_grid(ops, capfd, basis, fbar):
    """A block on a smooth floor under 1.2 times its weight as a traction. The base runs away below it at a: the block falls
    behind by all of a, and the load stays above the same point of the floor. The run ends with an error when less than
    99 % of the load is over material, which is after 0.19 m and before 0.25 m, one cell. With the F-bar the floor's force
    swings when particles change their cell, at constant speed without a record too: here by up to 8 % on GIMP and 1.7 % on
    the linear basis, and its centre by up to 0.03 m and 0.06 m. The bound of 6 % holds at the two steps that the row reads,
    1 and 20, and not at every step."""
    a, dt = 4.0, 1.0 / 64
    near = .06 if fbar else .01
    build(ops, "implicit", 2, basis, fbar=fbar, nu=.3, fix=False, gravity=False, cells=[12, 4], box=[1., 0., 2., 1.],
          more=[("fix", "ymin", "y"), ("rayleigh", 30., 0.), ("traction", "q", "ymax", 1., 0., 2., 1., 0., -2.0e4)], tol=1e-7)
    ops.timeSeries("Path", 20, "-time", 0., .25, 1e9, "-values", 0., 1., 1.)
    ops.mpm("timeSeries", 20)
    go(ops, "implicit", 60, dt)
    ops.mpm("rayleigh", 0., 0.)
    ops.loadConst("-time", 0.)
    ops.mpm("baseAcceleration", "x", 8, "-factor", a)
    assert counts(ops) == [60 * 64 if fbar else 0, 0]
    at = []
    for n in (1, 19):
        go(ops, "implicit", n, dt)
        ops.reactions()
        r = np.array([(ops.nodeCoord(q)[0], ops.nodeReaction(q, 2)) for q in ops.getNodeTags() if abs(ops.nodeCoord(q)[1]) < 1e-9])
        at.append((data(ops, "x", 2)[:, 0].mean(), r.prod(1).sum() / r[:, 1].sum()))
        assert r[:, 1].sum() == pytest.approx(2.0e4, rel=near)
    assert abs(data(ops, "v", 2)[:, 0].mean() + a * 19.5 * dt) < 1e-9 * a
    assert at[1][0] - at[0][0] == pytest.approx(-.1857, rel=.01) and abs(at[1][1] - at[0][1]) < near
    capfd.readouterr()
    with pytest.raises(Exception):
        ops.mpm("analyze", 3, dt)
    assert "`mpm traction` 'q' on ymax" in (said := capfd.readouterr().err) and "99 % is required" in said
    assert at[0][0] - data(ops, "x", 2)[:, 0].mean() < H


@fbars
@space
def test_t13_the_record_is_a_particle_body_force(ops, nd, basis, fbar):
    """The block on its floor, with its weight and the traction under a load factor that changes at every step. The same
    record as `mpm particleBodyForce`, given anew before each step: the same bits."""
    out = []
    for by in ("record", "force", "nothing"):
        build(ops, "implicit", nd, basis, fbar=fbar, t=PUSH[nd])
        shake(ops, nd, REC if by == "record" else None)
        for k in range(1, STEPS + 1):
            if by == "force":
                ops.mpm("particleBodyForce", *[-f * REC[k] for f in AXES[nd]] * 8 ** nd)
            go(ops, "implicit", 1, SDT)
        out.append((bits(ops), counts(ops), data(ops, "v", nd)))
    assert out[0][:2] == out[1][:2]
    assert abs(out[2][2] - out[0][2]).max() > .05 * abs(out[0][2]).max()


@space
def test_t13_the_explicit_mode_gives_the_same_motion(ops, nd, basis):
    """A traction puts the explicit mode in route S, which has no F-bar. The load and the record are half waves."""
    out, T = [], 1.0 / 8
    for mode, dt in (("implicit", 2.0 ** -8), ("explicit", 2.0 ** -11)):
        build(ops, mode, nd, basis, fbar=False, nu=.3, t=PUSH[nd], tol=1e-7)
        ops.timeSeries("Trig", 20, 0., 1., 4 * T)
        ops.timeSeries("Trig", 21, 0., 1., 2 * T)
        ops.mpm("timeSeries", 20)
        for d, f in enumerate(AXES[nd]):
            ops.mpm("baseAcceleration", "xyz"[d], 21, "-factor", 10. * f)
        x0 = data(ops, "x", nd)
        ops.mpm("analyze", round(T / dt), dt)
        out.append((data(ops, "x", nd) - x0, data(ops, "v", nd).mean(0)))
    for a, b in zip(*out):
        assert abs(a - b).max() < .03 * abs(a).max()


@space
def test_t13_a_traction_and_a_record_of_zero_change_no_bit(ops, nd, basis):
    def ends(t, rec):
        build(ops, "implicit", nd, basis, t=t)
        shake(ops, nd, rec)
        go(ops, "implicit", STEPS, SDT)
        return bits(ops), counts(ops)

    none, shaken, pushed = ends(None, None), ends(None, REC), ends(PUSH[nd], None)
    assert ends(0., STILL) == none and ends(0., REC) == shaken and ends(PUSH[nd], STILL) == pushed
    assert none[1] == [STEPS * 8 ** nd, 0] and none[0] != shaken[0] != pushed[0] != none[0]


@space
def test_t13_restart(ops, tmp_path, nd, basis):
    """A save in the middle of the record, read back in place and in a model made anew."""
    def start(n):
        build(ops, "implicit", nd, basis, t=PUSH[nd])
        shake(ops, nd)
        go(ops, "implicit", n, SDT)
        return end(ops)

    ref = start(STEPS)
    assert ref[1] == [STEPS * 8 ** nd, 0] and min(map(abs, ref[2][0] + ref[2][1])) > 0.
    half = start(3)
    ops.database("File", str(tmp_path / "db"))
    ops.save(1)
    go(ops, "implicit", 2, SDT)
    for again in (lambda: ops.restore(1), lambda: reopen(ops, tmp_path / "db", nd, "implicit")):
        again()
        assert end(ops) == half
        go(ops, "implicit", STEPS - 3, SDT)
        assert end(ops) == ref


@space
def test_t13_loadconst_holds_the_traction_and_not_the_record(ops, nd, basis):
    """Weight and traction grow, `loadConst -time 0`, the base shakes: the run whose load factor stays at 1 anyway."""
    out = []
    for hold in (True, False):
        build(ops, "implicit", nd, basis, t=PUSH[nd])
        ops.timeSeries("Path", 20, "-time", 0., 8 * SDT, 1e9, "-values", 0., 1., 1.)
        ops.timeSeries("Path", 21, "-dt", SDT, "-values", *REC, 0.)
        ops.mpm("timeSeries", 20)
        go(ops, "implicit", 8, SDT)
        if hold:
            ops.loadConst("-time", 0.)
        ops.mpm("baseAcceleration", "x", 21, *(() if hold else ("-start", 8 * SDT)))
        go(ops, "implicit", STEPS, SDT)
        out.append(end(ops)[:3])
    assert out[0] == out[1] and out[0][2][1][0] != 0.


NO_FBAR = "`mpm antiLocking fbar` is refused with a two-phase body"
BOTH = {
    "quasiStatic": ("quasiStatic", [], "`mpm baseAcceleration` has no meaning in mode quasiStatic"),
    "matrix-free": ("implicit", [("solver", "matrixFree")], "`mpm traction`: the matrix-free step has no traction"),
    "plate": ("implicit", [("plate", "ymax", 100.)], NO_FBAR), "two-phase": ("implicit", [TWO], NO_FBAR),
    "explicit": ("explicit", [], NO_FBAR),
    "seam-row": ("implicit", [], "no test holds it with a traction"),
    "free-FE-DOF": ("implicit", [], "`mpm baseAcceleration` acts on the particles only; the FE nodes would not be shaken"),
}


@pytest.mark.parametrize("case", list(BOTH))
def test_t13_refusals(ops, capfd, case):
    """What one of the two refuses stays refused with the other."""
    mode, more, words = BOTH[case]
    build(ops, mode, 2, "gimp", t=2000., nu=.3, cells=[6, 4], more=[*more, ("baseAcceleration", "x", 8)])
    if case in ("seam-row", "free-FE-DOF"):
        ops.node(9001, .55, .65)
        ops.mass(9001, 1., 1.)
    if case == "seam-row":
        ops.mpm("seam", "s", "-nodes", 9001)
    refused(ops, capfd, mode, words, 1e-5)
