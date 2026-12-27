"""WP-319 (program #1075, issue #1330), gate N17: a held component that is the contact normal, mode F.

Rule: Amendments 4 and 5 of tests/mpm_contact_interface.md. Decks, sizes, bands and tiers: sections 10 (a to h) and
12 (i to l, particles of different size) of Ladruno_implementation/319_mpm_contact_normal.md, registered before the
engine had the rules; no band is set here. Decks and measures: tests/mpm_contact_normal_decks.py. The
record-by-record comparison with the oracle is C0's cases c0_held*. This file is apart from
test_ladruno_mpm_contact_normal.py so that the mutant floors of that file do not move; the mutant HELDNOISE (A3.5 as
committed at the held nodes) is scored here.

The oracle half is numpy only and always runs: A5.2 under swap and reordering and beside A4.2, the nodes of A4.7 and
A5.6, one node for each of N17's mutants. The engine half fails (never skips) when the binary does not return 22
tallies.

Always on: a gimp 0.5 and bspline2 1 cell, b gimp, c gimp 0.5 (mu 0), d gimp 15, e gimp 0.5, f pile gimp, h,
i1 gimp, i2 bspline2, j2 gimp, l, and the rows for tallies, messages, restart and refused steps. The rest needs
LADRUNO_MPM_GATES=1.
"""
from __future__ import annotations

import itertools
import math
import os
import re
import sys
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")

TESTS = Path(__file__).resolve().parent
if str(TESTS) not in sys.path:
    sys.path.insert(0, str(TESTS))

import mpm_contact_normal_decks as D  # noqa: E402
import mpm_contact_reference as C  # noqa: E402

pytestmark = pytest.mark.zone_a
GATES = os.environ.get("LADRUNO_MPM_GATES") == "1"
long_deck = pytest.mark.skipif(not GATES, reason="long WP-319 deck: set LADRUNO_MPM_GATES=1 (the warrant)")

BAND = 0.03                   # N1's
ANGLE, TURN = 10.0, 5.0       # N14's, degrees
BASES = ("gimp", "linear", "bspline2", "bspline3")
PER_STEP = (2, 3, 4, 5, 7, 8, 9, 14, 15, 16, 18, 19, 21)      # the tallies of one attempt (A4.5)
CUMULATIVE = (10, 11, 12, 13, 17, 20)
FRICTION = re.compile(r"WARNING mpm contact -- friction is not carried at (\d+) pair node\(s\) on a face held by "
                      r"`fix` \(step to t = ([-+0-9.eE]+)\):.*`mpm reset`.*value 21")
RESTART = re.compile(r"WARNING mpm restart pack -- version (\d+) is older than (\d+) and carries (\d+) contact row\(s\):"
                     r".*closest-point contact normal.*contact tallies 16 to 21 start at 0")


def _cases(always, rest):
    """Parameter sets: the first list always runs, the second needs LADRUNO_MPM_GATES=1."""
    return [pytest.param(*c) for c in always] + [pytest.param(*c, marks=long_deck) for c in rest if c not in always]


# --------------------------------------------------------------------------- #
#  Runners and measures                                                        #
# --------------------------------------------------------------------------- #
def _ops():
    try:
        from _testbed import ops
    except Exception as exc:  # pragma: no cover - environment
        pytest.skip(f"opensees module not importable: {exc}")
    if not hasattr(ops, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
    return ops


def _l(x):
    return [float(v) for v in x] if isinstance(x, (list, tuple)) else [float(x)]


@pytest.fixture(autouse=True)
def _one_thread_after():
    yield
    try:
        from _testbed import ops
        ops.ladrunoThreads(1)
    except Exception:
        pass


def _build(d, more=()):
    ops = _ops()
    for name, args in [*D.commands(d), *more]:
        getattr(ops, name)(*args)
    D.require_amendment3(ops)
    return ops


def _tally(ops):
    return _l(ops.mpm("debug", "contact"))


def _refused(ops, dt):
    """One step that the engine must refuse."""
    with pytest.raises(Exception):  # noqa: B017 - the Python shell raises its own error type
        ops.mpm("analyze", 1, dt)


class Held:
    """What N17 asks of the pair-node dump of every step. `on`: the grid nodes of the fixed plane (or axis)."""

    def __init__(self, d, on):
        self.d, self.on = d, on
        self.first = self.first_on = None      # the first step that corrects a node; one of the plane
        self.corrected_on = self.flag5 = 0     # node-steps
        self.normals = []                      # the normals of the corrected nodes of the plane
        self.track = D.NormalTracker(d.n_ref)

    def step(self, k, nodes):
        nd = self.d.nd
        r = np.asarray(nodes, float).reshape(-1, 13 + 9 * nd)
        hit = (r[:, 5] == 2.0) | (r[:, 5] == 3.0)
        on = hit & self.on[r[:, 0].astype(int)]
        self.flag5 += int((r[:, 5] == 5.0).sum())
        if hit.any() and self.first is None:
            self.first = k
        if on.any():
            self.first_on = self.first_on or k
            self.corrected_on += int(on.sum())
            self.normals.append(r[on, 8 + 2 * nd:8 + 3 * nd])
        self.track.step(k, r, nd)


def plane(d, *faces):
    """The nodes that lie on every one of the faces, ghost layers included."""
    ijk = D.node_index(d)
    on = np.ones(len(ijk), bool)
    for f in faces:
        a = "xyz".index(f[0])
        on &= ijk[:, a] <= 0 if f.endswith("min") else ijk[:, a] >= d.cells[a]
    return on


def drive(d, on, nthreads=1):
    """The deck on the engine, one step per `mpm analyze`."""
    ops = _build(d)
    ops.ladrunoThreads(nthreads)
    ops.mpm("debug", "contact", "record", "on")
    m = Held(d, on)
    for k in range(d.steps):
        ops.mpm("analyze", 1, d.dt)
        m.step(k + 1, _l(ops.mpm("debug", "contact", "nodes")))
    m.x = np.array(_l(ops.mpm("particleData", "x"))).reshape(-1, d.nd)
    m.v = np.array(_l(ops.mpm("particleData", "v"))).reshape(-1, d.nd)
    m.nodes, m.tally = _l(ops.mpm("debug", "contact", "nodes")), _tally(ops)
    ops.ladrunoThreads(1)
    assert np.isfinite(m.x).all() and np.isfinite(m.v).all()
    assert m.tally[1] == 1.0 and m.tally[10] == d.steps, m.tally
    return m


def oracle(d, on, rule="a5", steps=None):
    """The deck on the oracle (gimp and linear), under Amendment 5 or one of N17's mutants."""
    e = C.build_engine(D.case_lines(d))
    e.held_rule = rule
    m = Held(d, on)
    for k in range(steps or d.steps):
        e.step(d.dt)
        m.step(k + 1, e.nodes_dump)
    m.x, m.v, m.tally = e.x.copy(), e.v.copy(), e.tally.copy()
    return m


def falls(d, m, what, band=BAND):
    """a, f: the closed form, and no corrected node on the fixed plane in any step."""
    s = D.mean_disp(d, m.x)
    print(f"\n{what}: fall {s:.5f} m over {d.slide:.5f} = {s / d.slide:.4f}; corrected on the plane "
          f"{m.corrected_on} (first step {m.first_on}); flag-5 node-steps {m.flag5}; fallbacks {m.tally[20]:.0f}")
    assert m.corrected_on == 0, (what, m.first_on)
    assert abs(s / d.slide - 1.0) <= band, (what, s / d.slide)


def recorded_miss(d, m, what, band=BAND):
    """A deck whose fall is known to stay outside the band for another reason than the rule at the held nodes: no node
    of the plane is corrected, and the miss is a miss. If the fall comes into the band the test fails, so that the deck
    is moved to its row."""
    s = D.mean_disp(d, m.x) / d.slide
    print(f"\n{what}: fall {s:.4f}, corrected on the plane {m.corrected_on} (first step {m.first_on}); flag-5 node-steps "
          f"{m.flag5}; fallbacks {m.tally[20]:.0f}")
    assert m.corrected_on == 0, (what, m.first_on)
    assert abs(s - 1.0) > band, f"{what}: {s:.4f} is inside the band now"
    pytest.xfail(f"recorded miss, {what}: fall {s:.4f} of the closed form, band {band:.0%}")


def meets(d, m, t1, what, on_too=True):
    """d, d', e: the first corrected step is the one of the closed form, to two steps."""
    print(f"\n{what}: first corrected step {m.first}, on the plane {m.first_on}; closed form {t1 / d.dt:.1f}")
    for first in (m.first, m.first_on)[:1 + on_too]:
        assert first is not None and abs(first * d.dt - t1) <= 2.0 * d.dt + 1e-12, (what, first)


def rollers(d):
    return plane(d, "ymin") | plane(d, "ymax")


# --------------------------------------------------------------------------- #
#  The oracle half: h and the mutants                                          #
# --------------------------------------------------------------------------- #
def test_n17h_held_flat_is_exact_under_swap_and_reordering():
    """A5.2, A5.3: on random and on lattice sets, straight and turned, of particles of similar and of very different
    size, with every choice of held components: the swap negates e and changes nothing else, the order of the entries
    changes nothing, both bit for bit; and where the test holds the bodies are apart, by at least q."""
    rng = np.random.default_rng(1475)
    seen = set()
    for t in range(3000):
        nd = 2 + t % 2
        nA, nB = rng.integers(1, 12, 2)
        if t % 3:
            A, B = 0.05 * rng.integers(0, 4, (nA, nd)), 0.05 * rng.integers(0, 4, (nB, nd))
            B[:, 0] += 0.05 * rng.integers(0, 5)
        else:
            A, B = 0.2 * rng.random((nA, nd)), 0.2 * rng.random((nB, nd)) + 0.15 * rng.normal(size=nd)
        if t % 5 == 0:
            Q = np.linalg.qr(rng.normal(size=(nd, nd)))[0]
            A, B = A @ Q, B @ Q
        lA, lB = 0.02 + 0.01 * rng.random((nA, nd)), 0.02 + 0.01 * rng.random((nB, nd))
        if t % 7 < 3:
            lA, lB = lA * 0.5 ** rng.integers(0, 4, (nA, 1)), lB * 0.5 ** rng.integers(0, 4, (nB, 1))
        VA, VB = np.prod(2 * lA, 1), np.prod(2 * lB, 1)
        for held in itertools.product((False, True), repeat=nd):
            h = np.array(held)
            f, q, e = C.held_flat(A, lA, VA, B, lB, VB, h, 0.1)
            f2, q2, e2 = C.held_flat(B, lB, VB, A, lA, VA, h, 0.1)
            assert (f2, q2) == (f, q) and (e is None) == (e2 is None), t
            assert e is None or tuple(-c for c in e2) == tuple(e), t
            i, j = rng.permutation(nA), rng.permutation(nB)
            assert C.held_flat(A[i], lA[i], VA[i], B[j], lB[j], VB[j], h, 0.1) == (f, q, e), t
            seen.add((nd, sum(held), bool(f)))
            if f and e is not None:
                y, _ = C.closest_vector(A, B, 0.1)
                assert y is not None and np.linalg.norm(y) >= q * (1 - 1e-12), t
    want = {(nd, n, f) for nd in (2, 3) for n in range(1, nd) for f in (False, True)}
    assert seen == want | {(nd, 0, False) for nd in (2, 3)} | {(nd, nd, True) for nd in (2, 3)}, seen


def test_n17i_equal_particles_give_the_older_test():
    """A5.1: with particles of one size at the node A5.2 is A4.2 up to round-off. With others it holds wherever A4.2
    did, and at more nodes."""
    rng = np.random.default_rng(1330)
    more = same = 0
    for t in range(2000):
        nd = 2 + t % 2
        nA, nB = rng.integers(1, 9, 2)
        A, B = 0.12 * rng.random((nA, nd)), 0.12 * rng.random((nB, nd)) + 0.08 * rng.random(nd)
        one = t % 4 < 2
        lA, lB = (np.full((n, nd), 0.02) if one else np.full((n, nd), 0.025) * 0.5 ** rng.integers(0, 4, (n, 1))
                  for n in (nA, nB))
        VA, VB = np.prod(2 * lA, 1), np.prod(2 * lB, 1)
        for held in itertools.product((False, True), repeat=nd):
            f, q, _ = C.held_flat(A, lA, VA, B, lB, VB, np.array(held), 0.1)
            g = C.held_flat(A, lA, VA, B, lB, VB, np.array(held), 0.1, "largest")[0]
            if one:
                assert f == g or abs(q) <= 1e-15, t
                same += f
            else:
                assert f or not g, t
                more += f and not g
    assert same > 200 and more > 100, (same, more)


def _face_rows(sizes, start, side):
    """Particles of the given widths side by side along x on one side of the face y = 0: (n, 3), x, y, half-extent."""
    x = start + np.concatenate([[0.0], np.cumsum(sizes)[:-1]]) + 0.5 * np.array(sizes)
    return np.column_stack([x, side * 0.5 * np.array(sizes), 0.5 * np.array(sizes)])


def test_n17j_sizes_graded_along_the_face():
    """The limit of A5.5. Two held components, so the direction of the test joins particle centres: rows of touching
    particles whose sizes differ ALONG the face. Up to a size ratio of 2 at the node every pair is held-flat (the
    direction leans by at most atan(1/3)); at 4 some are not. With one held component none is missed."""
    rng = np.random.default_rng(5)
    H2, h = np.array([True, True, False]), 0.1
    got = {1: [0, 0], 2: [0, 0], 4: [0, 0]}
    for t in range(1500):
        sets = []
        for side in (-1, 1):
            w = [0.05 * 0.5 ** int(rng.integers(0, 1 + t % 3)) for _ in range(40)]
            q = _face_rows(w, -0.25 + 0.03 * rng.random(), side)
            sets.append(q[np.abs(q[:, 0]) < 0.12])
        (A, B), size = sets, np.concatenate([q[:, 2] for q in sets])
        z = [np.column_stack([q[:, :2], np.zeros(len(q))]) for q in sets]
        lp = [np.repeat(q[:, 2:], 3, 1) for q in sets]
        V = [np.prod(2 * c, 1) for c in lp]
        f, _, e = C.held_flat(z[0], lp[0], V[0], z[1], lp[1], V[1], H2, h)
        k = got[round(size.max() / size.min())]
        k[0], k[1] = k[0] + 1, k[1] + (not f)
        assert abs(math.degrees(math.atan2(e[0], e[1]))) <= 18.5 or size.max() / size.min() > 2.1
        assert C.held_flat(z[0], lp[0], V[0], z[1], lp[1], V[1], np.array([False, True, False]), h)[0]
    print(f"\nsizes graded along the face, two held components: {got} (size ratio: pairs, not held-flat)")
    assert min(k[0] for k in got.values()) > 200 and got[1][1] == got[2][1] == 0 < got[4][1] < 0.1 * got[4][0]


def _one_node(A, B, fix, rule="a5", sides=None):
    """One oracle step of a few particles (h 0.1, side lengths 0.05 or `sides`, a list per body) around the node
    (0, 0.5) or (0, 0, 0.5) of a fixed plane or axis, body 1 closing on body 2 along the last component: that node's
    record."""
    nd = len(A[0])
    x0 = np.array([0.0] * (nd - 1) + [0.5])
    d = D.Deck(nd, 0.1, (4,) * (nd - 1) + (10,), 1.0e-4, 1.0e-4, 0.3, fix=fix)
    for b, pts, v in ((1, A, -1.0), (2, B, 1.0)):
        for k, x in enumerate(pts):
            d.add(b, 1000.0, x0 + np.array(x), sides[b - 1][k] if sides else 0.05, [0.0] * (nd - 1) + [v])
    e = C.build_engine(D.case_lines(d))
    e.held_rule = rule
    e.step(d.dt)
    i = int(e.grid.node_id([0] * (nd - 1) + [5]))
    rec = [r for r in e.nodes_dump if int(r[0]) == i]
    assert len(rec) == 1
    return rec[0]


COS35, SIN35 = math.cos(math.radians(35.0)), math.sin(math.radians(35.0))
A47 = ([(0.025, -0.04), (0.025, 0.01)], [(0.0748, -0.025), (0.0747, -0.075)])
A56 = ([(0.0375, -0.04), (0.0375, 0.01)], [(0.0562, -0.0375), (0.0561, -0.0875), (0.1249, -0.05)])
S56 = ([0.025, 0.025], [0.0125, 0.0125, 0.05])
XMIN, AXIS = (("xmin", "x"),), (("xmin", "x"), ("ymin", "y"))
ONE = {   # mutant: sets, fix, does A5.2 hold? (side lengths)
    "largest": (A56, XMIN, True, S56),
    # C0's corner: a small square column beside the axis, a wall of finer particles at 35 degrees, a coarse one behind
    "largest, axis": (([(0.02, 0.017, 0.03), (0.02, 0.017, 0.08)],
                       [*((0.0468 * COS35 - t * SIN35, 0.0468 * SIN35 + t * COS35, z)
                          for z in (0.0295, -0.0205) for t in (-0.024, -0.012, 0.0, 0.012, 0.024)),
                        (0.0828 * COS35, 0.0828 * SIN35, 0.0295)]), AXIS, True, ([0.03] * 2, [0.012] * 10 + [0.06])),
    "a35": (A47, XMIN, True),
    "fallback": (A47, XMIN, True),
    # the end of the sheet above the block's edge: the closest points are 0.4 off the held axis, no slope at all
    "angle": (([(0.025, 0.02), (0.025, 0.07)], [(0.075, 0.0), (0.075, -0.05)]), XMIN, True),
    # the axis of the quarter pile, at the pile's lower end: 0.0145 apart along x and along y, 0.049 along the radius
    "one_axis": (([(0.0142, 0.0142, 0.03), (0.0142, 0.0142, 0.08)],
                  [(0.0693, 0.0287, 0.0295), (0.0287, 0.0693, 0.0295), (0.0693, 0.0287, -0.0205),
                   (0.0287, 0.0693, -0.0205)]), AXIS, True),
    # one column under the other, 0.001 to the side: a real normal along the free axis
    "touch": (([(0.025, 0.03)], [(0.026, -0.015)]), XMIN, False),
}


def test_n17h_the_worked_node():
    """A4.7: y* = (0.0497698, -0.0000995), its free part 0.0020 of it; A3.5 took (0, -1) and a closed gap from
    that; the centres are 0.0497 apart, 0.0247 after A5.2 has moved them: flag 5, and zeros in the record except vcm."""
    A, B = (np.array(p) for p in A47)
    y, _ = C.closest_vector(A, B, 0.1)
    assert np.abs(np.array(y) - (0.0497698, -0.0000995)).max() <= 5e-8
    lp, V0 = np.full((2, 2), 0.025), np.full(2, 0.0025)
    flat, q, e = C.held_flat(A, lp, V0, B, lp, V0, np.array([True, False]), 0.1)
    assert flat and e == (1.0, 0.0) and math.isclose(q, 0.0622 - 0.0375, rel_tol=1e-12)
    r = _one_node(*A47, XMIN)
    assert r[5] == 5.0 and not r[12:14].any() and not r[20:25].any() and not r[29:31].any()
    assert np.array_equal(r[25:27], r[14:16]) and np.array_equal(r[27:29], r[16:18]) and r[19] != 0.0
    old = _one_node(*A47, XMIN, "a35")
    assert int(old[5]) in (2, 3) and tuple(old[12:14]) == (0.0, -1.0) and abs(old[-1] + 0.00023) <= 1e-6


def test_n17i_the_graded_worked_node():
    """A5.6: y* = (0.0186949, -0.0000374). Against the coarse particle behind B's face the centres are too close
    (0.0186 < 0.01875) and the node gets (0, -1) with a closed gap; with their own half-extents 0.052975 > 0.04375."""
    A, B = (np.array(p) for p in A56)
    y, _ = C.closest_vector(A, B, 0.1)
    assert np.abs(np.array(y) - (0.0186949, -0.0000374)).max() <= 5e-8
    lA, lB = (np.repeat(np.array(c)[:, None] / 2, 2, 1) for c in S56)
    got = {r: C.held_flat(A, lA, np.prod(2 * lA, 1), B, lB, np.prod(2 * lB, 1), np.array([True, False]), 0.1, r)
           for r in ("a5", "largest")}
    assert got["a5"][0] and math.isclose(got["a5"][1], 0.052975 - 0.04375, rel_tol=1e-12)
    assert not got["largest"][0] and math.isclose(got["largest"][1], 0.0186 - 0.01875, rel_tol=1e-10)
    r, old = _one_node(*A56, XMIN, sides=S56), _one_node(*A56, XMIN, "largest", S56)
    assert r[5] == 5.0 and int(old[5]) in (2, 3) and tuple(old[12:14]) == (0.0, -1.0) and -1e-4 < old[-1] < 0.0


@pytest.mark.parametrize("case", list(ONE))
def test_n17_mutants_are_caught_at_one_node(case):
    """Each of N17's mutants gives another verdict than A5.2 at a node built for it. The decks that catch them are
    in the long tier."""
    (A, B), fix, flat, *sides = ONE[case]
    rule, sides = case.split(",")[0], sides[0] if sides else None
    r, m = _one_node(A, B, fix, sides=sides), _one_node(A, B, fix, rule, sides)
    nd = len(A[0])
    n = lambda q: q[8 + 2 * nd:8 + 3 * nd]  # noqa: E731
    down = [0.0] * (nd - 1) + [-1.0]
    assert (r[5] == 5.0) == flat and (m[5] == 5.0) != flat, (r[5], m[5])
    assert (np.abs(n(m)) if flat else n(r)).tolist() == (np.abs(down).tolist() if flat else down)
    assert not (n(r) if flat else n(m)).any()


def test_oracle_tallies_of_refused_steps():
    """A4.5 on the oracle: a step refused before the attempt starts leaves every value and both dumps."""
    d = D.thin("gimp", 1)
    e = C.build_engine(D.case_lines(d))
    for _ in range(3):
        e.step(d.dt)
    t, nodes = e.tally.copy(), [r.copy() for r in e.nodes_dump]
    assert t[21] > 0 and t[1] == 1.0
    with pytest.raises(C.R.StepRefused):
        e.step(1.0)
    assert np.array_equal(e.tally, t) and np.array_equal(np.array(e.nodes_dump), np.array(nodes))


ORACLE_DECKS = {
    "a gimp 0.5": lambda: D.sheet("gimp", 1), "a linear 1": lambda: D.sheet("linear", 2),
    "b gimp 0.5": lambda: D.sheet("gimp", 1, clear=-0.025, T=0.2),
    "c gimp 0.5": lambda: D.thin("gimp", 1, 0.0), "c linear 1 mu": lambda: D.thin("linear", 2, 0.3),
    "d gimp 10": lambda: D.wedge("gimp", 10.0), "d linear 15": lambda: D.wedge("linear", 15.0),
    "d gimp -20": lambda: D.mirror(D.wedge("gimp", 20.0)),
    "e gimp 0.5": lambda: D.sheet("gimp", 1, cover=1, phase=1.0, T=0.2),
    "f pile gimp": lambda: D.pile3("gimp"), "f sheet linear 0.5": lambda: D.sheet3("linear", 1),
    "i1 gimp": lambda: graded("i1", "gimp"), "i2 linear": lambda: graded("i2", "linear"),
    "i3 gimp": lambda: graded("i3", "gimp"), "j1 gimp": lambda: graded("j1", "gimp"),
    "j2 gimp": lambda: graded("j2", "gimp"), "k linear": lambda: graded("k", "linear"),
    "k gimp mu 0": lambda: graded("k0", "gimp")}


def _plane_of(name, d):
    return (rollers(d) if name[0] == "d" else plane(d, "ymin") if name[0] in "ck"
            else plane(d, "xmin", "ymin") if "pile" in name or name[0] == "j" else plane(d, "xmin"))


@long_deck
@pytest.mark.parametrize("name", list(ORACLE_DECKS))
def test_oracle_passes_n17(name):
    """N17's decks on the oracle, with the assertions of the engine's rows."""
    d = ORACLE_DECKS[name]()
    m = oracle(d, _plane_of(name, d))
    ROW[name[0]](d, m, "oracle " + name)


MUTANT_DECKS = [("a35", "a gimp 0.5", None), ("fallback", "a gimp 0.5", None), ("angle", "b gimp 0.5", None),
                ("one_axis", "f pile gimp", None), ("touch", "d gimp 10", None),
                *(("largest", n, None) for n in ("i1 gimp", "i3 gimp", "j1 gimp", "j2 gimp"))]


@long_deck
@pytest.mark.parametrize("rule,name,steps", MUTANT_DECKS)
def test_n17_mutants_fail_their_deck(rule, name, steps):
    """The tables of sections 10 and 12: each mutant on the deck that must catch it."""
    d = ORACLE_DECKS[name]()
    m = oracle(d, _plane_of(name, d), rule, steps)
    with pytest.raises(AssertionError):
        ROW[name[0]](d, m, f"mutant {rule}, {name}")


# --------------------------------------------------------------------------- #
#  The engine half: a to g                                                     #
# --------------------------------------------------------------------------- #
def _row_a(d, m, what):
    falls(d, m, what)
    if d.parts[0][3][0] == max(p[3][0] for p in d.parts if p[0] == 1):     # one column: 0.5 cell
        assert m.flag5 > 0, what


def _row_b(d, m, what):
    s = D.mean_disp(d, m.x) / d.slide
    print(f"\n{what}: fall {s:.4f} (no band); corrected on the plane {m.corrected_on} (first step {m.first_on}); "
          f"flag-5 node-steps {m.flag5}")
    assert m.corrected_on == 0, (what, m.first_on)


def _row_c(d, m, what, asserted=True):
    s, t = D.mean_disp(d, m.x), m.track
    print(f"\n{what}: slide {s:.5f} m over {d.slide:.5f} = {s / d.slide:.4f}; normal error max {t.ang:.2f} deg, mean "
          f"{t.mean:.3f}, turn {t.turn:.2f}; flag-5 node-steps {m.flag5}; fallbacks {m.tally[20]:.0f}")
    if asserted:
        assert abs(s / d.slide - 1.0) <= BAND, (what, s / d.slide)
        assert t.J > 0.0 and t.ang <= ANGLE and t.turn <= TURN, (what, t.ang, t.turn)


def _row_d(d, m, what):
    meets(d, m, 0.02, what)
    n = np.concatenate(m.normals)
    assert np.all(np.abs(n[:, 0]) == 1.0) and not n[:, 1].any(), what


def _row_e(d, m, what):
    meets(d, m, 0.1, what)
    v = D.mean_vel(d, m.v, 1)[1] - D.mean_vel(d, m.v, 2)[1]
    print(f"relative speed at the end {v:.3f} m/s")
    assert v >= 0.0, (what, v)


ROW = {"a": _row_a, "b": _row_b, "c": _row_c, "d": _row_d, "e": _row_e, "f": falls, "i": falls, "j": falls,
       "k": _row_c}
F4, HH = D.FINE4, (0.5, 0.5)
SHEETS = {   # widths of the columns: the sheet's from the plane, the block's from the contact face; start below the top
    "i1": ((0.25, 0.25), F4, 0.0), "i2": ((0.5, 0.25), (0.25, 0.25), 0.0), "i3": ((0.5, *F4), F4, 1.0),
    "i4": ((0.5, *F4), (0.5,), 0.0), "i5": ((*F4, 0.5), (0.5, *F4), 0.0),
    "i' 0.125": ((0.5, *F4), F4, 0.0), "i' 0.25": ((0.5, 0.25, 0.25), (0.25, 0.25), 0.0)}
PILES = {    # widths of the rings: the pile's from the axis, the collar's from its hole; the clearance of the hole
    "j1": ((0.235, *F4), (*F4, *HH), 0.265), "j2": ((0.5,), (*F4, 0.5, *HH), 0.0)}
SLABS = {    # widths of the rows from the roller base, on the advised thickness
    "gimp": (0.5, 0.25, 0.25), "linear": (0.5, 0.25, 0.25), "bspline2": (*HH, 0.25, 0.25),
    "bspline3": (*HH, 0.5, 0.25, 0.25)}


def graded(row, basis):
    if row in SHEETS:
        return D.graded_sheet(basis, *SHEETS[row])
    if row in PILES:
        return D.graded_pile(basis, *PILES[row])
    return D.graded_slab(basis, SLABS[basis], (0.25, 0.25)) if row == "k" else D.graded_slab(
        basis, (0.25, 0.25), F4, 0.0)


@pytest.mark.parametrize("basis,cols", _cases([("gimp", 1), ("bspline2", 2)], itertools.product(BASES, (1, 2, 3, 4))))
def test_n17a_half_sheet_on_its_symmetry_plane(basis, cols):
    d = D.sheet(basis, cols)
    _row_a(d, drive(d, plane(d, "xmin")), f"N17a {basis} {cols / 2} cell")


@pytest.mark.parametrize("basis,cols", _cases([("gimp", 1)], [("bspline2", 2)]))
def test_n17b_pressed_sheet(basis, cols):
    d = D.sheet(basis, cols, clear=-0.025, T=0.2)
    _row_b(d, drive(d, plane(d, "xmin")), f"N17b {basis} {cols / 2} cell")


@pytest.mark.parametrize("basis,rows,mu", _cases([("gimp", 1, 0.0)], [
    *((b, n, 0.0) for b in BASES for n in (1, 2, 3)),
    ("gimp", 2, 0.3), ("linear", 2, 0.3), ("bspline2", 3, 0.3), ("bspline3", 4, 0.3)]))
def test_n17c_thin_slab_on_a_roller_base(basis, rows, mu):
    d = D.thin(basis, rows, mu)
    _row_c(d, drive(d, plane(d, "ymin")), f"N17c {basis} {rows / 2} cell mu {mu}")


@pytest.mark.parametrize("basis,rows", _cases([], [*((b, 1) for b in BASES), ("bspline2", 2), ("bspline3", 2)]))
def test_n17c_friction_that_the_support_takes(basis, rows):
    """c': the stated limit of A4.6 (#1475). Printed, not judged; the run must only finish."""
    d = D.thin(basis, rows, 0.3)
    _row_c(d, drive(d, plane(d, "ymin")), f"N17c' {basis} {rows / 2} cell mu 0.3", asserted=False)


@pytest.mark.parametrize("basis,phi", _cases([("gimp", 15.0)], [
    *itertools.product(BASES, (15.0, 20.0, 30.0, 45.0)), ("gimp", 10.0), ("bspline2", 10.0), ("bspline3", 10.0),
    ("gimp", -20.0), ("bspline2", -20.0)]))
def test_n17d_inclined_face_meets_a_fixed_face(basis, phi):
    d = D.wedge(basis, phi) if phi > 0 else D.mirror(D.wedge(basis, -phi))
    _row_d(d, drive(d, rollers(d)), f"N17d {basis} {phi} deg")


@pytest.mark.parametrize("basis", [pytest.param(b, marks=long_deck) for b in BASES])
def test_n17d_five_degrees(basis):
    d = D.wedge(basis, 5.0)
    m = drive(d, rollers(d))
    meets(d, m, 0.02, f"N17d' {basis} 5 deg", on_too=False)
    print(f"faces {D.face_depth(d, m.x):.3f} of a spacing apart at the end")


@pytest.mark.parametrize("basis,cols", _cases([("gimp", 1)], itertools.product(BASES, (1, 2))))
def test_n17e_ledge(basis, cols):
    d = D.sheet(basis, cols, cover=1, phase=1.0, T=0.2)
    _row_e(d, drive(d, plane(d, "xmin")), f"N17e {basis} {cols / 2} cell")


@pytest.mark.parametrize("basis,cols", _cases([], itertools.product(BASES, (1, 2))))
def test_n17f_half_sheet_3d(basis, cols):
    d = D.sheet3(basis, cols)
    falls(d, drive(d, plane(d, "xmin")), f"N17f sheet {basis} {cols / 2} cell")


@pytest.mark.parametrize("basis", [pytest.param(b, marks=[] if b == "gimp" else [long_deck]) for b in BASES])
def test_n17f_quarter_pile(basis):
    d = D.pile3(basis)
    falls(d, drive(d, plane(d, "xmin", "ymin")), f"N17f pile {basis}")


@pytest.mark.parametrize("row,basis", _cases([("i1", "gimp"), ("i2", "bspline2")],
                                             itertools.product(("i1", "i2", "i3", "i4", "i5"), BASES)))
def test_n17i_graded_half_sheet(row, basis):
    """Particles of different size on a fixed face: finer at the contact in the block (i1), in both bodies (i2, i3), in
    the sheet alone (i4); coarser there (i5)."""
    d = graded(row, basis)
    m = drive(d, plane(d, "xmin"))
    falls(d, m, f"N17{row} {basis}")
    assert row != "i1" or m.flag5 > 0


@long_deck
@pytest.mark.parametrize("row", ["i' 0.125", "i' 0.25"])
def test_n17i_graded_sheet_that_starts_at_the_edge(row):
    """i': the rule holds (no node of the plane is corrected), the fall misses the 3 %: recorded, not widened. The
    sheet's lower end passes the upper edge of a block that hangs a little into its way, and with fine particles the
    corner directions there lean far (A5.5; section 12 has where the impulse comes from)."""
    d = graded(row, "gimp")
    recorded_miss(d, drive(d, plane(d, "xmin")), f"N17{row} gimp")


@pytest.mark.parametrize("row,basis", _cases([("j2", "gimp")], itertools.product(PILES, BASES)))
def test_n17j_graded_quarter_pile(row, basis):
    """Two held components. The axis clause everywhere. The fall in j1, and in j2 with gimp: the collar of j2 reaches
    into the pile's hull, and what that costs at the free nodes is the round pile of A5.5, not this rule. j1 in bspline2
    is a recorded miss for that reason too: 97 % of what brakes it is at the nodes one level above the collar's rim, and
    with the rim half a cell higher it falls freely."""
    d = graded(row, basis)
    m = drive(d, plane(d, "xmin", "ymin"))
    (recorded_miss if (row, basis) == ("j1", "bspline2") else falls if row == "j1" or basis == "gimp" else _row_b)(
        d, m, f"N17{row} {basis}")


ROUND = {"gimp 0.5 cell, rim at 1/4": ("gimp", (0.5,), (*HH, *HH), 0.0, 0.25),
         "linear 0.5 cell, rim at 1/2": ("linear", (0.5,), (*HH, *HH), 0.0, 0.5),
         "bspline2 0.5 cell, rim at 0": ("bspline2", (0.5,), (*HH, *HH)),
         "bspline2 0.5 cell, rim at 1/2": ("bspline2", (0.5,), (*HH, *HH), 0.0, 0.5),
         "gimp j2, rim at 1/4": ("gimp", *PILES["j2"], 0.25),
         "bspline2 0.5 cell, 4 per cell": ("bspline2", (0.25,) * 2, (0.25,) * 8),
         "bspline2 1 cell, 4 per cell": ("bspline2", (0.25,) * 4, (0.25,) * 6),
         "bspline3 1 cell, 4 per cell": ("bspline3", (0.25,) * 4, (0.25,) * 6),
         "gimp 0.5 cell, 8 per cell": ("gimp", F4, (*F4, *F4, *HH))}


@long_deck
@pytest.mark.parametrize("name", list(ROUND))
def test_n17j_round_pile_in_a_full_hole(name):
    """j': the limits of A5.5: the place of the collar's rim in the grid, and fine particles. Printed, not judged; the
    run must only finish."""
    d = D.graded_pile(*ROUND[name])
    m = drive(d, plane(d, "xmin", "ymin"))
    print(f"\nN17j' {name}: fall {D.mean_disp(d, m.x) / d.slide:.4f}; corrected on the axis {m.corrected_on} (first step "
          f"{m.first_on}); flag-5 node-steps {m.flag5}; fallbacks {m.tally[20]:.0f}")


@pytest.mark.parametrize("row,basis", _cases([], [*(("k", b) for b in BASES), ("k0", "gimp"), ("k0", "bspline2")]))
def test_n17k_graded_slab_on_a_roller_base(row, basis):
    """Friction on the advised thickness (k), none on half a cell (k0), finer particles at the contact."""
    d = graded(row, basis)
    _row_c(d, drive(d, plane(d, "ymin")), f"N17{row} {basis}")


SAME = {"sheet gimp": lambda: D.sheet("gimp", 1), "sheet bspline2": lambda: D.sheet("bspline2", 2),
        "pile gimp": lambda: D.pile3("gimp"), "graded sheet bspline2": lambda: graded("i2", "bspline2"),
        "graded pile gimp": lambda: graded("j2", "gimp")}


@long_deck
@pytest.mark.parametrize("name", list(SAME))
def test_n17g_exchanged_bodies_and_threads(name):
    """The body tags exchanged: the same positions, bit for bit. 2 and 4 threads: everything as with one."""
    d = SAME[name]()
    on = plane(d, "xmin")
    ref, sw = drive(d, on), D.exchange(d)
    other = drive(sw, on)
    assert np.array_equal(other.x, ref.x) and np.array_equal(other.v, ref.v)
    assert other.flag5 == ref.flag5 and other.tally[21] == ref.tally[21]
    ops = _ops()
    hw = int(ops.ladrunoThreads(4))
    ops.ladrunoThreads(1)
    if hw < 2:
        pytest.skip("one hardware thread: exchanged bodies checked, threads not")
    for n in (2, 4):
        if n <= hw:
            m = drive(d, on, nthreads=n)
            assert np.array_equal(m.x, ref.x) and np.array_equal(m.v, ref.v), n
            assert m.tally == ref.tally and m.nodes == ref.nodes, n


# --------------------------------------------------------------------------- #
#  A4.5: the 22nd tally, the pack, the refused step                            #
# --------------------------------------------------------------------------- #
def test_nheldflat_counts_the_flag_5_records():
    """Value 21 is the number of flag-5 nodes of the last attempt, and these are neither zero normals nor
    fallbacks; a flag-5 record has only the masses, the gradients and the velocities; `mpm reset` zeroes it."""
    d = D.thin("gimp", 1)
    ops = _build(d)
    assert _tally(ops)[21] == 0.0
    ops.mpm("debug", "contact", "record", "on")
    for _ in range(20):
        ops.mpm("analyze", 1, d.dt)
        r, q = np.array(_l(ops.mpm("debug", "contact", "nodes"))).reshape(-1, 31), _tally(ops)
        five = r[r[:, 5] == 5.0]
        assert q[21] == len(five) > 0 and q[5] == np.count_nonzero(r[:, 5] == 0.0)
        assert q[15] == np.count_nonzero(r[:, 5] == 4.0) and q[3] == np.count_nonzero((r[:, 5] == 2) | (r[:, 5] == 3))
        assert not five[:, 12:14].any() and not five[:, 20:25].any() and not five[:, 29:31].any()
        assert np.array_equal(five[:, 25:29], five[:, 14:18]) and five[:, 18].any()
        mA, mB = five[:, 6:7], five[:, 7:8]
        vcm = (mA * five[:, 14:16] + mB * five[:, 16:18]) / (mA + mB)
        assert np.abs(five[:, 18:20] - vcm).max() <= 1e-12 * np.abs(five[:, 14:18]).max()
    assert q[20] == 0.0
    ops.mpm("contact", "-clear")
    assert _tally(ops)[21] == q[21]
    ops.mpm("reset")
    assert all(v == 0.0 for v in _tally(ops)[2:])


def _save(ops, d, db, version=None):
    if version is not None:
        ops.mpm("debug", "packVersion", version)
    ops.database("File", db)
    ops.save(1)


def _restore(ops, d, db):
    ops.wipe()
    ops.model("basic", "-ndm", d.nd, "-ndf", d.nd)
    ops.database("File", db)
    ops.restore(1)


def test_restart_keeps_nheldflat(tmp_path, capfd):
    """The current pack carries the 22nd value: save after 50 steps, restore, 50 more: tallies and particles as
    without the stop, bit for bit, and no restart warning."""
    d = D.thin("gimp", 1)
    ops = _build(d)
    db = str(tmp_path / "wp319")
    ops.mpm("analyze", 50, d.dt)
    _save(ops, d, db)
    mid = _tally(ops)
    ops.mpm("analyze", 50, d.dt)
    ref = {f: _l(ops.mpm("particleData", f)) for f in ("x", "v", "F", "sig")} | {"t": _tally(ops)}
    capfd.readouterr()
    _restore(ops, d, db)
    text = "".join(capfd.readouterr())
    assert _tally(ops) == mid and mid[21] > 0.0, mid
    assert "WARNING mpm restart pack" not in text, text
    ops.mpm("analyze", 50, d.dt)
    for f in ("x", "v", "F", "sig"):
        assert _l(ops.mpm("particleData", f)) == ref[f], f
    assert _tally(ops) == ref["t"]
    ops.wipe()


@pytest.mark.parametrize("version", [6, 7])
@pytest.mark.parametrize("rows", [0, 1, 2])
def test_restart_warning_of_an_older_pack(version, rows, tmp_path, capfd):
    """An older pack with contact rows restores 16 to 21 as zeros and says once that the run goes on with
    another normal; without rows it says nothing about contact."""
    d = D.overlap(1.0, shift=0.13)
    ops = _build(d)
    if rows == 0:
        ops.mpm("contact", "-clear")
    if rows == 2:
        s = d.h / 2
        ops.mpm("particle", len(d.parts), 3, 1, 1000.0, s * s, "-x", 0.1, 0.1, "-lp", s / 2, s / 2)
        ops.mpm("contact", 1, 3, "-mu", 0.0)
    if rows:
        ops.mpm("analyze", 5, d.dt)
    db = str(tmp_path / "wp319")
    _save(ops, d, db, version)
    mid = _tally(ops)
    capfd.readouterr()
    _restore(ops, d, db)
    text = "".join(capfd.readouterr())
    said = [m for m in map(RESTART.search, text.splitlines()) if m]
    assert len(said) == text.count("closest-point contact normal") == (1 if rows else 0), text
    if rows:
        assert (int(said[0][1]), int(said[0][3])) == (version, rows) and int(said[0][2]) > version, text
        assert _tally(ops) == mid[:16] + [0.0] * 6
    ops.wipe()


def test_refused_attempt_keeps_the_values_of_the_attempt(capfd):
    """A4.5: a step whose trial fails has the values of that attempt (the same that the step has when it is then
    accepted) with accepted = 0, and changes no cumulative one."""
    d = D.thin("gimp", 1)
    ops = _build(d)
    ops.mpm("analyze", 20, d.dt)
    a = _tally(ops)
    ops.mpm("debug", "failTrial", 5)
    _refused(ops, d.dt)
    b = _tally(ops)
    ops.mpm("debug", "failTrial", "off")
    ops.mpm("analyze", 1, d.dt)
    c = _tally(ops)
    assert (a[1], b[1], c[1]) == (1.0, 0.0, 1.0)
    assert [b[k] for k in PER_STEP] == [c[k] for k in PER_STEP] and b[21] > 0.0 and b[7] != 0.0, (b, c)
    assert [b[k] for k in CUMULATIVE] == [a[k] for k in CUMULATIVE], (a, b)


def test_step_refused_for_its_dt_leaves_every_value():
    d = D.thin("gimp", 1)
    ops = _build(d)
    ops.mpm("debug", "contact", "record", "on")
    ops.mpm("analyze", 5, d.dt)
    a, nodes = _tally(ops), _l(ops.mpm("debug", "contact", "nodes"))
    _refused(ops, 1.0)
    assert _tally(ops) == a and a[1] == 1.0 and a[21] > 0.0, a
    assert _l(ops.mpm("debug", "contact", "nodes")) == nodes


def _beside(d):
    """A block of body 3 on the slab of `thin`, 0.3 behind body 1."""
    s = d.h / 2
    top = min(p[3][1] for p in d.parts if p[0] == 1) - 0.5 * s
    k = len(d.parts)
    return [("mpm", ["particle", k + 8 * j + i, 3, 1, 1000.0, s * s, "-x", 1.8 + (i + 0.5) * s, top + (j + 0.5) * s,
                     "-lp", s / 2, s / 2]) for j in range(4) for i in range(8)]


def test_pair_without_a_row_zeroes_the_values_of_the_step():
    """K6a after accepted steps: nothing of the last step is left except nRefused; the cumulative values stay."""
    d = D.thin("gimp", 1)
    ops = _build(d, [*_beside(d), ("mpm", ["contact", 2, 3, "-mu", 0.0])])
    ops.mpm("analyze", 10, d.dt)
    a = _tally(ops)
    assert a[1] == 1.0 and a[21] > 0.0, a
    ops.mpm("contact", "-clear")
    ops.mpm("contact", 1, 2, "-mu", 0.3)
    _refused(ops, d.dt)
    b = _tally(ops)
    assert b[1] == 0.0 and b[6] > 0.0 and all(b[k] == 0.0 for k in PER_STEP), b
    assert [b[k] for k in CUMULATIVE] == [a[k] for k in CUMULATIVE], (a, b)


def test_particle_that_leaves_the_grid():
    """A7: the attempt's values, except nApproach2: the step stops before the second projection."""
    d = D.overlap(1.0, shift=0.13)
    d.add(1, 1000.0, (1.55, 0.05), 0.05, (20.0, 0.0))
    ops = _build(d)
    a = _tally(ops)
    for _ in range(200):
        try:
            ops.mpm("analyze", 1, d.dt)
        except Exception:  # noqa: BLE001 - the Python shell raises its own error type
            break
        a = _tally(ops)
    else:
        pytest.fail("the particle never left the grid")
    b = _tally(ops)
    assert (a[1], b[1]) == (1.0, 0.0) and b[2] > 0.0 and b[7] != 0.0 and b[14] == 0.0, b
    assert [b[k] for k in CUMULATIVE] == [a[k] for k in CUMULATIVE] and a[10] > 0.0, (a, b)


# --------------------------------------------------------------------------- #
#  A4.5, A5.4: the friction warning                                            #
# --------------------------------------------------------------------------- #
def _said(capfd):
    text = "".join(capfd.readouterr())
    got = [(int(m[1]), float(m[2])) for m in map(FRICTION.search, text.splitlines()) if m]
    assert len(got) == text.count("friction is not carried"), text        # every one of them in the agreed form
    return got


def _dump(ops, nd=2):
    return np.array(_l(ops.mpm("debug", "contact", "nodes"))).reshape(-1, 13 + 9 * nd)


def _lose(d, r, pair=(1, 2), more=()):
    """A5.4 from the pair-node dump r: the flag-5 nodes of the pair with a free component at which both bodies have more
    than 1e-3 of one of their own particles. For bodies whose particles have one mass; `more`: (body, mass) of bodies
    that are not in the deck."""
    held = np.zeros((len(D.node_index(d)), d.nd), bool)
    for face, axes in d.fix:
        for c in axes:
            held[plane(d, face), "xyz".index(c)] = True
    m = []
    for b in pair:
        one = {p[1] * p[2] for p in d.parts if p[0] == b} | {q for c, q in more if c == b}
        assert max(one) - min(one) <= 1e-12 * max(one), b
        m.append(max(one))
    return int(((r[:, 5] == 5.0) & (r[:, 3] == pair[0]) & (r[:, 4] == pair[1]) & ~held[r[:, 0].astype(int)].all(1)
                & (r[:, 6] > 1e-3 * m[0]) & (r[:, 7] > 1e-3 * m[1])).sum())


@pytest.mark.parametrize("nthreads", [1, 4])
def test_friction_warning_is_said_once_per_epoch(nthreads, capfd):
    """Once at the first accepted step with a node that counts (A5.4), with their number and the step's time;
    not again in 40 steps, after a changed mu, or after `-clear` and a new row; once more after `mpm reset`."""
    d = D.thin("gimp", 1)
    ops = _build(d)
    ops.ladrunoThreads(nthreads)
    ops.mpm("debug", "contact", "record", "on")
    capfd.readouterr()
    for again in (False, True):
        ops.mpm("analyze", 1, d.dt)
        n = _lose(d, _dump(ops))
        got = _said(capfd)
        assert len(got) == 1 and got[0][0] == n > 0, (again, got, n)
        # `mpm reset` leaves the Domain clock alone (guide), so the second epoch starts after 41 steps
        assert math.isclose(got[0][1], (42 if again else 1) * d.dt, rel_tol=1e-3), (again, got)
        ops.mpm("analyze", 20, d.dt)
        ops.mpm("contact", 1, 2, "-mu", 0.4)
        ops.mpm("analyze", 10, d.dt)
        ops.mpm("contact", "-clear")
        ops.mpm("contact", 1, 2, "-mu", 0.3)
        ops.mpm("analyze", 10, d.dt)
        assert _tally(ops)[21] > 0.0 and _said(capfd) == []
        ops.mpm("reset")


def test_friction_warning_is_silent_without_friction(capfd):
    """Nothing with mu 0, though the nodes are there; the first step after mu becomes 0.3 says it."""
    d = D.thin("gimp", 1, 0.0)
    ops = _build(d)
    capfd.readouterr()
    ops.mpm("analyze", 20, d.dt)
    assert _tally(ops)[21] > 0.0 and _said(capfd) == []
    ops.mpm("contact", 1, 2, "-mu", 0.3)
    ops.mpm("analyze", 1, d.dt)
    assert len(_said(capfd)) == 1


def test_friction_warning_is_silent_away_from_a_fixed_face(capfd):
    """N1's slab, 4 cells thick: no flag-5 node, no warning."""
    d = D.flat()
    ops = _build(d)
    capfd.readouterr()
    ops.mpm("analyze", 50, d.dt)
    q = _tally(ops)
    assert q[2] > 0.0 and q[21] == 0.0 and _said(capfd) == []


def test_friction_warning_counts_the_rows_with_friction(capfd):
    """Two pairs on the same slab, one with mu 0: only the nodes of the other one are counted."""
    d = D.thin("gimp", 1, 0.0)
    ops = _build(d, [*_beside(d), ("mpm", ["contact", 2, 3, "-mu", 0.3])])
    ops.mpm("debug", "contact", "record", "on")
    capfd.readouterr()
    ops.mpm("analyze", 1, d.dt)
    r = np.array(_l(ops.mpm("debug", "contact", "nodes"))).reshape(-1, 31)
    n = _lose(d, r, (2, 3), [(3, 2.5)])
    assert 0 < n < _tally(ops)[21] == np.count_nonzero(r[:, 5] == 5.0) and _lose(d, r) > 0
    assert [g[0] for g in _said(capfd)] == [n]


def test_friction_warning_waits_for_an_accepted_step(capfd):
    """A refused step says nothing and does not use the message up."""
    d = D.thin("gimp", 1)
    ops = _build(d)
    ops.mpm("debug", "failTrial", 5)
    capfd.readouterr()
    _refused(ops, d.dt)
    assert _tally(ops)[21] > 0.0 and _said(capfd) == []
    ops.mpm("debug", "failTrial", "off")
    ops.mpm("analyze", 1, d.dt)
    assert len(_said(capfd)) == 1


def test_friction_warning_after_a_restart(tmp_path, capfd):
    """The mark is not packed: the restored run says it once again."""
    d = D.thin("gimp", 1)
    ops = _build(d)
    capfd.readouterr()
    ops.mpm("analyze", 5, d.dt)
    assert len(_said(capfd)) == 1
    db = str(tmp_path / "wp319")
    _save(ops, d, db)
    _restore(ops, d, db)
    ops.mpm("analyze", 5, d.dt)
    assert len(_said(capfd)) == 1
    ops.wipe()


@pytest.mark.parametrize("basis", BASES)
def test_friction_warning_is_silent_where_nothing_can_slide(basis, capfd):
    """A5.4, l: a wall beside its backfill on `fix ymin xy`. The face has flag-5 nodes from the first step on, value 21
    counts them, and no friction is lost there: no message."""
    d = D.backfill(basis)
    ops = _build(d)
    ops.mpm("debug", "contact", "record", "on")
    capfd.readouterr()
    ops.mpm("analyze", 1, d.dt)
    r = _dump(ops)
    five = r[r[:, 5] == 5.0]
    assert _tally(ops)[21] == len(five) > 0 and plane(d, "ymin")[five[:, 0].astype(int)].all()
    ops.mpm("analyze", d.steps - 1, d.dt)
    assert _tally(ops)[21] > 0.0 and _said(capfd) == []


def test_friction_warning_is_left_for_the_loss_that_comes_later(capfd):
    """A5.4, l: the same wall and backfill, and a block that reaches half a sheet of half a cell on the roller x = 0
    after 0.15 s. It is that loss which is reported, with its own nodes and its own step."""
    d = D.backfill("gimp", late=True)
    ops = _build(d, [("mpm", ["contact", 3, 4, "-mu", 0.3])])
    ops.mpm("debug", "contact", "record", "on")
    capfd.readouterr()
    for k in range(d.steps):
        ops.mpm("analyze", 1, d.dt)
        r = _dump(ops)
        n = _lose(d, r, (3, 4))
        got = _said(capfd)
        assert _tally(ops)[21] > n and _lose(d, r) == 0
        assert [g[0] for g in got] == ([n] if n else []), (k, n, got)
        if n:
            break
    assert k > 100 and math.isclose(got[0][1], (k + 1) * d.dt, rel_tol=1e-3), (k, got)
    ops.mpm("analyze", 100, d.dt)
    assert _said(capfd) == []


def test_friction_warning_is_silent_on_one_cell_of_gimp(capfd):
    """A5.4, l: N17 c's slab of exactly 1 cell. The block only touches the support of the nodes of the base, with less
    than 1e-5 of a particle, and its slide is right: value 21 counts the nodes, and the whole run brings no message."""
    d = D.thin("gimp", 2)
    ops = _build(d)
    ops.mpm("debug", "contact", "record", "on")
    capfd.readouterr()
    most = 0.0
    for _ in range(d.steps // 25):
        ops.mpm("analyze", 25, d.dt)
        r = _dump(ops)
        five = r[r[:, 5] == 5.0]
        if len(five):
            most = max(most, float(five[:, 6:8].min(1).max()) / (1000.0 * 0.05 ** 2))
        assert _lose(d, r) == 0
    print(f"\nthe smaller body has at most {most:.2e} of a particle at a flag-5 node")
    assert 0.0 < most < 1e-5 and _said(capfd) == []


@pytest.mark.parametrize("basis,rows", [("gimp", 1), ("linear", 1), ("bspline2", 1), ("bspline3", 1), ("bspline2", 2),
                                        ("bspline3", 2), ("bspline3", 3)])
def test_friction_warning_where_friction_is_lost(basis, rows, capfd):
    """A5.4, l: the seven slabs of section 11 that lose friction. Said at the first step with a node that counts, with
    the number that the dump gives."""
    d = D.thin(basis, rows)
    ops = _build(d)
    ops.mpm("debug", "contact", "record", "on")
    capfd.readouterr()
    for _ in range(50):
        ops.mpm("analyze", 1, d.dt)
        n, got = _lose(d, _dump(ops)), _said(capfd)
        assert [g[0] for g in got] == ([n] if n else []), (n, got)
        if n:
            return
    pytest.fail("no node counts in 50 steps")


@pytest.mark.parametrize("ratio", [1.0e-3, 1.0e3])
def test_friction_warning_measures_each_body_by_its_own_particle(ratio, capfd):
    """A5.4: a block 1000 times lighter, or heavier, than its slab loses its friction at the same nodes, and it is said
    with the same number. (Against the largest particle of the model the light one would be passed over.)"""
    got = []
    for q in (1.0, ratio):
        d = D.thin("gimp", 1, ratio=q)
        ops = _build(d)
        capfd.readouterr()
        ops.mpm("analyze", 1, 1.0e-6)
        got.append([g[0] for g in _said(capfd)])
    assert got[0] == got[1] and len(got[0]) == 1 and got[0][0] > 5, got


def _few(points, fix, cells=(8, 10)):
    """A handful of particles of side 0.05 at rest: (body, density, x, y)."""
    d = D.Deck(2, 0.1, cells, 1.0e-5, 1.0e-5, 0.3, fix=fix)
    for b, rho, x, y in points:
        d.add(b, rho, (x, y), 0.05)
    return d


EDGE = {f"{w:g} of a particle": (w, n) for w, n in ((0.9e-3, 0), (1.1e-3, 1))}


@pytest.mark.parametrize("name", list(EDGE))
def test_friction_warning_limit_and_its_scale(name, capfd):
    """A5.4 to the letter: one particle of body 1 has 0.9e-3 or 1.1e-3 of its mass at the only pair node of a fixed
    face. A particle of the same body that is 1000 times heavier and does not see the node changes nothing."""
    w, n = EDGE[name]
    y = 0.5 + 0.125 - math.sqrt(w / (1.0 - 0.026 / 0.1) * 4.0 * 0.1 * 0.025)     # gimp: the edge of the support along y
    d = _few([(1, 1000.0, 0.026, y), (2, 1000.0, 0.077, 0.45), (1, 1.0e6, 0.5, 0.85)], (("xmin", "x"),))
    e = C.build_engine(D.case_lines(d))
    e.step(d.dt)
    five = [r for r in e.nodes_dump if r[5] == 5.0]
    assert len(five) == 1 and math.isclose(five[0][6], w * 2.5, rel_tol=1e-6) and e.n_lost == n
    ops = _build(d)
    capfd.readouterr()
    ops.mpm("analyze", 1, d.dt)
    assert _tally(ops)[21] == 1.0 and [g[0] for g in _said(capfd)] == [n] * n


def test_friction_warning_does_not_count_a_corner_of_two_rollers(capfd):
    """A5.4: at the node x = y = 0 of `fix xmin x` and `fix ymin y` both components are held. It is in value 21 and not
    in the number of the message."""
    d = _few([(1, 1000.0, 0.026, 0.026), (1, 1000.0, 0.072, 0.026), (2, 1000.0, 0.026, 0.077),
              (2, 1000.0, 0.072, 0.077)], (("xmin", "x"), ("ymin", "y")))
    e = C.build_engine(D.case_lines(d))
    e.step(d.dt)
    corner = int(e.grid.node_id([0, 0]))
    five = [int(r[0]) for r in e.nodes_dump if r[5] == 5.0]
    assert corner in five and e.n_lost == len(five) - 1 > 0
    ops = _build(d)
    capfd.readouterr()
    ops.mpm("analyze", 1, d.dt)
    assert _tally(ops)[21] == len(five) and [g[0] for g in _said(capfd)] == [e.n_lost]


def test_friction_warning_counts_graded_particles_as_the_oracle(capfd):
    """A5.4: half a cell of particles of 0.25 under a block of 0.125 with 0.25 behind them: the number of the message is
    the oracle's."""
    d = D.graded_slab("gimp", (0.25, 0.25), (0.125, 0.125, 0.25))
    e = C.build_engine(D.case_lines(d))
    e.step(d.dt)
    ops = _build(d)
    capfd.readouterr()
    ops.mpm("analyze", 1, d.dt)
    assert [g[0] for g in _said(capfd)] == [e.n_lost] and e.n_lost > 5
