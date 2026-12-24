"""WP-319 (program #1075, issue #1330): the closest-point contact normal, mode F -- the gates.

Rule: Amendment 3 of tests/mpm_contact_interface.md; the nodes of a fixed face (Amendment 4, gate N17) have
their own file, test_ladruno_mpm_contact_held.py. Gates and bands: the table in
Ladruno_implementation/319_mpm_contact_normal.md §3; no band is set here. Decks and measures:
tests/mpm_contact_normal_decks.py. The record-by-record comparison with the oracle is C0
(tests/test_ladruno_mpm_contact_c0.py), which also holds the cases for edge-edge and face-interior
closest points, unequal half-lengths and the two fallbacks.

Two halves. The oracle half is numpy only and always runs: the closest-point algorithm against a
brute-force search over the features of the two hulls, the exact numbers of the leading-edge node,
and the two mutants of N10 on the oracle. The engine half runs the decks through the documented
commands; it skips with a reason while neither the build nor the source has the rule, and fails
(never skips) once the source has it (`require_amendment3`).

The default run is one or two cases per row. The rest of each row (the full 48-case N1 matrix, the
slopes at 1 s, h/2, 3D, the rolling disc) needs LADRUNO_MPM_GATES=1.

Time of the default run: 44 s (2026-12-23, engine 28606e7d3, Windows workstation, 51 s of CPU time, 8 s of
it the oracle half); the limit is two minutes. The same run took 198 s and 627 s when Windows held the process on
the busy efficiency cores (background processes of a loaded machine), so compare CPU times, not wall
times. LADRUNO_MPM_GATES is the only switch: nothing here measures the clock, because a wall-clock assertion
goes red on a busy machine. If the default run passes two minutes, mark these long_deck, in this order: the
thread check's "tilted" (2.6 s), N9's slide (2.2 s), N16 (1.8 s), N1 (0.0, 2.0, 0.3, gimp) (1.5 s), N9 at rest
with dt/2 (1.0 s), N13 "mixed" (0.9 s). N1, N2, N5 and N12 keep a short deck: the mutants of N10 need them.
"""
from __future__ import annotations

import itertools
import math
import os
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

BAND = 0.03            # N1, N2, N5, N13: slide over the closed form (V5's band)
BAND_DISC = 0.05       # N4
ANGLE, TURN = 10.0, 5.0       # N14, degrees


# --------------------------------------------------------------------------- #
#  The engine                                                                  #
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


def _build(d):
    ops = _ops()
    for name, args in D.commands(d):
        getattr(ops, name)(*args)
    D.require_amendment3(ops)
    return ops


def _energy(ops, d, x, v):
    """Kinetic + strain + gravitational energy (elastic, no initial stress)."""
    q = d.arrays()
    V = np.array(_l(ops.mpm("particleData", "V")))
    sh = np.array(_l(ops.mpm("particleData", "sigHat"))).reshape(V.size, -1)
    eh = np.array(_l(ops.mpm("particleData", "epsHat"))).reshape(V.size, -1)
    e = 0.5 * math.fsum(q["m"] * (v * v).sum(1)) + 0.5 * math.fsum(V * (sh * eh).sum(1))
    return e - math.fsum(q["m"] * (x @ np.array(d.gravity or [0.0] * d.nd)))


def drive(d, track=True, nthreads=1):
    """Run a deck; every step is one `mpm analyze` when `track` (normals from the dump, momentum)."""
    ops = _build(d)
    ops.ladrunoThreads(nthreads)
    a = d.arrays()
    p0, scale = D.momentum(d, a["v"])
    out = {"drift": 0.0, "scale": scale, "E0": _energy(ops, d, a["x"], a["v"]), "track": D.NormalTracker(d.n_ref)}
    if track:
        ops.mpm("debug", "contact", "record", "on")
        for k in range(d.steps):
            ops.mpm("analyze", 1, d.dt)
            out["track"].step(k + 1, _l(ops.mpm("debug", "contact", "nodes")), d.nd)
            if d.gravity is None:
                p, _ = D.momentum(d, _l(ops.mpm("particleData", "v")))
                out["drift"] = max(out["drift"], float(np.abs(p - p0).max()))
    else:
        ops.mpm("analyze", d.steps, d.dt)
    out["x"] = np.array(_l(ops.mpm("particleData", "x"))).reshape(-1, d.nd)
    out["v"] = np.array(_l(ops.mpm("particleData", "v"))).reshape(-1, d.nd)
    out["E1"] = _energy(ops, d, out["x"], out["v"])
    out["nodes"] = _l(ops.mpm("debug", "contact", "nodes"))
    out["tally"] = dict(zip(C.TALLY_NAMES, _l(ops.mpm("debug", "contact"))))
    ops.ladrunoThreads(1)
    assert np.isfinite(out["x"]).all() and np.isfinite(out["v"]).all()
    assert out["tally"]["accepted"] == 1.0 and out["tally"]["nSteps"] == d.steps, out["tally"]
    return out


def _slide(d, r, band, what):
    s = D.mean_disp(d, r["x"])
    t = r["track"]
    normal = (f"normal error max {t.ang:.2f} deg, mean {t.mean:.3f}, turn {t.turn:.2f}" if t.J > 0.0
              else "normals not tracked")
    print(f"\n{what}: slide {s:.5f} m over {d.slide:.5f} = {s / d.slide:.4f}; {normal}; "
          f"fallbacks {r['tally']['nFallbackCum']:.0f}")
    assert abs(s / d.slide - 1.0) <= band, (what, s, d.slide)


def _normals(r):
    """N14: the normal on a plane surface."""
    t = r["track"]
    assert t.J > 0.0, "no node was corrected"
    assert t.ang <= ANGLE, t.ang
    assert t.turn <= TURN, t.turn


# --------------------------------------------------------------------------- #
#  The oracle half                                                             #
# --------------------------------------------------------------------------- #
def brute(A, B):
    """The shortest vector from conv(A) to conv(B) by enumeration: every pair of a feature of A and a
    feature of B (point, segment, triangle; at most nd + 1 points together), each solved by least
    squares, the shortest kept; and how many points of A and of B carry it. (None, None) when the
    optimality test y.(b - a) >= |y|^2 fails for a pair, i.e. when the hulls meet."""
    nd = A.shape[1]
    q, y, kind = math.inf, None, None
    for ka in range(1, nd + 1):
        for kb in range(1, nd + 2 - ka):
            for ia in itertools.combinations(range(len(A)), ka):
                for ib in itertools.combinations(range(len(B)), kb):
                    a, b = A[ia[0]], B[ib[0]]
                    M = np.array([a - A[i] for i in ia[1:]] + [B[i] - b for i in ib[1:]]).reshape(-1, nd).T
                    z = b - a
                    if M.shape[1]:
                        c, _, rank, _ = np.linalg.lstsq(M, a - b, rcond=1e-10)
                        if rank < M.shape[1] or (c < 0).any() or c[:ka - 1].sum() > 1 or c[ka - 1:].sum() > 1:
                            continue
                        z = z + M @ c
                    if z @ z < q * (1 - 1e-12):
                        q, y, kind = float(z @ z), z, (ka, kb)
    pairs = (B[None] - A[:, None]).reshape(-1, nd)
    return (None, None) if q < 1e-20 or (pairs @ y).min() < q * (1 - 1e-9) - 1e-14 else (y, kind)


def test_oracle_closest_points_against_brute_force():
    """600 random pairs of small sets, 2D and 3D: the same vector to 1e-12, the same verdict on overlap,
    and every kind of contact between two hulls present."""
    rng = np.random.default_rng(319)
    kinds = set()
    for t in range(600):
        nd = 2 + t % 2
        A = rng.random((rng.integers(1, 6), nd))
        B = rng.random((rng.integers(1, 6), nd)) + 0.6 * rng.normal(size=nd)
        y, kind = brute(A, B)
        z, _ = C.closest_vector(A, B, 1.0)
        assert (y is None) == (z is None), (t, y, z)
        kinds.add((nd, kind))
        if y is not None:
            assert np.abs(y - np.array(z)).max() <= 1e-12 * max(1.0, 1.0 / np.linalg.norm(y)), (t, y, z)
    want = {(2, k) for k in ((1, 1), (1, 2), (2, 1), None)} | {
        (3, k) for k in ((1, 1), (1, 2), (2, 1), (2, 2), (1, 3), (3, 1), None)}
    assert kinds == want, kinds ^ want


def test_oracle_closest_points_are_exact_under_swap_and_reordering():
    """A3.3: swapping the bodies negates the vector and reordering the entries changes nothing, both bit
    for bit; on the lattice sets a contact node really sees, ties included."""
    rng = np.random.default_rng(7)
    most = 0
    for t in range(400):
        nd = 2 + t % 2
        A = 0.05 * rng.integers(0, 4, (rng.integers(1, 40), nd))
        B = 0.05 * rng.integers(0, 4, (rng.integers(1, 40), nd))
        B[:, 0] += 0.2
        if t % 4 > 1:                                  # turned: the ties become near-ties
            Q = np.linalg.qr(rng.normal(size=(nd, nd)))[0]
            A, B = A @ Q, B @ Q
        y, it = C.closest_vector(A, B, 0.1)
        z, _ = C.closest_vector(B, A, 0.1)
        w, _ = C.closest_vector(A[rng.permutation(len(A))], B[rng.permutation(len(B))], 0.1)
        assert y is not None and tuple(-c for c in z) == y and w == y, t
        most = max(most, it)
    assert most <= 20, most                            # far from the limit of 64


def test_oracle_leading_edge_node_numbers():
    """The node ahead of the leading edge (flat slab, top on the grid line y = 0.4; block front row at x =
    1.476 after 1 mm of slide): the closest points are 44.4 degrees off the vertical, the box extents close
    the gap there and A3.6's extents leave it open. A 4 % compression of the rows closes the gap only for
    directions within 16.3 degrees of the normal."""
    lp = np.array([[0.025, 0.025]])
    A = np.array([[1.476, 0.425]]) - (1.6, 0.4)
    B = np.array([[1.525, 0.375], [1.575, 0.375], [1.625, 0.375], [1.525, 0.325]]) - (1.6, 0.4)
    y, _ = C.closest_vector(A, B, 0.1)
    n = np.array(y) / math.hypot(*y)
    assert math.isclose(math.hypot(*y), 0.070007, rel_tol=1e-4)
    assert math.isclose(math.degrees(math.atan2(n[0], -n[1])), 44.42, abs_tol=0.01)
    r = C.half_extents(lp, np.array([0.0025]), n)[0]
    box = 0.025 * np.abs(n).sum()
    assert r == 0.025
    assert math.hypot(*y) - 2 * box < 0.0 < math.hypot(*y) - 2 * r
    assert math.isclose(math.hypot(*y) - 2 * r, 0.0200, abs_tol=1e-4)
    assert math.isclose(math.degrees(math.acos(0.96)), 16.26, abs_tol=0.01)


def test_oracle_half_extents():
    lp = np.array([[0.2, 0.2], [0.1, 0.3], [0.0, 0.3]])
    u = np.array([0.6, 0.8])
    r = C.half_extents(lp, np.array([0.16, 0.12, 0.09]), u)
    assert r[0] == 0.2                                 # equal: lp itself, no round-off
    assert math.isclose(r[1], math.hypot(0.06, 0.24), rel_tol=1e-15)
    assert math.isclose(r[2], 0.15, rel_tol=1e-15)     # a zero half-length: half of sqrt(V0)
    assert math.isclose(C.half_extents(lp[1:2], np.array([0.12]), np.array([0.0, 1.0]))[0], 0.3, rel_tol=1e-15)


def _oracle(d, steps=None, rule="closest", fallback=True):
    e = C.build_engine(D.case_lines(d))
    e.rule, e.fallback = rule, fallback
    t = D.NormalTracker(d.n_ref)
    for k in range(steps or d.steps):
        e.step(d.dt)
        t.step(k + 1, np.array(e.nodes_dump), d.nd)
    return e, t


def test_oracle_old_normal_brakes_on_a_flat_slab():
    """N10 on the oracle: 0.16 s of N1's case with the slab top off the grid line. The new rule keeps the
    normal within 10 degrees and the block slides; K4'' turns it by more than 30 and takes more than half of
    the block's speed."""
    d = D.flat(off=0.5, X=2.0, L=0.5, ramp=0.0, mu=0.0)
    d.dt, n = 4.0e-4, 400
    free = 10.0 * math.sin(math.radians(30.0)) * n * d.dt
    new, tn = _oracle(d, n)
    old, to = _oracle(d, n, rule="gradient")
    vn, vo = D.mean_vel(d, new.v)[0] / free, D.mean_vel(d, old.v)[0] / free
    print(f"\noracle: speed over free sliding {vn:.4f} (A3), {vo:.4f} (K4''); angle {tn.ang:.1f}, {to.ang:.1f} deg")
    assert abs(vn - 1.0) <= BAND and tn.ang <= ANGLE
    assert vo < 0.5 and to.ang > 30.0


def test_oracle_fallback_separates_overlapping_blocks():
    """N10's second mutant and N12 on the oracle: two blocks that start with their faces one cell into each
    other. With the fallback they part with less than the closing speed; without it they do not part."""
    d = D.overlap(1.0, shift=0.0)
    new, _ = _oracle(d)
    off, _ = _oracle(d, fallback=False)
    vr = [float(D.mean_vel(d, e.v, 2)[0] - D.mean_vel(d, e.v, 1)[0]) for e in (new, off)]
    print(f"\noracle: closing speed -1 -> {vr[0]:.3f} with the fallback, {vr[1]:.3f} without")
    assert 0.0 < vr[0] <= 1.0 and new.tally[20] > 0
    assert not 0.0 < vr[1] <= 1.0, vr[1]


# --------------------------------------------------------------------------- #
#  N1 to N3, N14: planes in 2D                                                 #
# --------------------------------------------------------------------------- #
N1 = [(o, r, m, b) for o in (0.0, 0.25, 0.5, 0.75) for r in (0.5, 1.0, 2.0) for m in (0.0, 0.3)
      for b in ("gimp", "bspline2")]
N1_FAST = [(0.5, 1.0, 0.3, "gimp"), (0.0, 2.0, 0.3, "gimp"), (0.75, 2.0, 0.3, "bspline2")]


@pytest.mark.parametrize("off,ratio,mu,basis", N1_FAST + [
    pytest.param(*c, marks=long_deck) for c in N1 if c not in N1_FAST])
def test_n1_flat_matrix(off, ratio, mu, basis):
    d = D.flat(off, ratio, mu, basis)
    r = drive(d)
    _slide(d, r, BAND, f"N1 off {off} rho {ratio} mu {mu} {basis}")
    _normals(r)


N2 = [(5, 0.0, 0.1), (20, 0.0, 0.1), (20, 0.3, 0.1), (25, 0.0, 0.1), (25, 0.3, 0.1), (30, 0.0, 0.1), (30, 0.3, 0.1),
      (45, 0.0, 0.1), (45, 0.3, 0.1), (30, 0.0, 0.05), (30, 0.3, 0.05)]


@long_deck
@pytest.mark.parametrize("basis", ["gimp", "bspline2"])
@pytest.mark.parametrize("deg,mu,h", N2)
def test_n2_slopes(deg, mu, h, basis):
    if h < 0.1 and basis != "gimp":
        pytest.skip("h/2 is registered at 30 degrees on gimp")
    d = D.slope(deg, mu, basis, h)
    r = drive(d)
    _slide(d, r, BAND, f"N2 {deg} deg mu {mu} h {h} {basis}")
    _normals(r)


def test_n2_slope_short():
    """The 30-degree slope with friction for 0.5 s; the registered 1 s runs are the long rows."""
    d = D.slope(30, 0.3, T=0.5, X=4.0)
    r = drive(d)
    _slide(d, r, BAND, "N2 30 deg mu 0.3, 0.5 s")
    _normals(r)


@pytest.mark.parametrize("deck", ["flat", pytest.param("slope", marks=long_deck)])
def test_n3_stick(deck):
    """mu 0.7 > tan 30 sticks (1 s, at most 0.01 m), and the same deck with mu 0.3 slides (0.5 s)."""
    make = (lambda mu, T: D.flat(0.5, mu=mu, T=T)) if deck == "flat" else (lambda mu, T: D.slope(30, mu, T=T))
    d, e = make(0.7, 1.0), make(0.3, 0.5)
    s, m = (D.mean_disp(q, drive(q, track=False)["x"]) for q in (d, e))
    print(f"\nN3 {deck}: mu 0.7 {s:.5f} m, mu 0.3 {m:.5f} m")
    assert abs(s) <= 0.01 and m > 0.9 * e.slide


# --------------------------------------------------------------------------- #
#  N4: the disc                                                                #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("basis", ["gimp", pytest.param("bspline2", marks=long_deck)])
def test_n4_disc_slides_without_friction(basis):
    d = D.disc(basis=basis)
    _slide(d, drive(d), BAND_DISC, f"N4 sliding disc {basis}")


@pytest.mark.parametrize("basis", ["gimp", pytest.param("bspline2", marks=long_deck)])
def test_n16_frictionless_disc_keeps_its_speed_and_energy(basis):
    """N16: thrown along a level slab at 1 m/s without friction: the horizontal momentum and the total
    energy change by at most 2 % of the initial momentum and kinetic energy in 0.8 s (8 cells)."""
    d = D.disc(basis=basis, deg=0.0, v=1.0, T=0.8)
    r = drive(d, track=False)
    ke = 0.5 * d.arrays()["m"][d.arrays()["body"] == 1].sum()
    v = D.mean_vel(d, r["v"])[0]
    print(f"\nN16 {basis}: v {v:.5f}, energy change {(r['E1'] - r['E0']) / ke:+.4f} KE0, Ed {r['tally']['EdCum'] / ke:.4f}")
    assert abs(v - 1.0) <= 0.02
    assert abs(r["E1"] - r["E0"]) <= 0.02 * ke
    assert abs(r["tally"]["EdCum"]) <= 0.02 * ke


COARSE_DISC = pytest.mark.xfail(strict=True, reason="a recorded miss: the rolling disc is too slow below 16 cells per "
                                "radius (engine 28606e7d3, gimp / bspline2: R/h 4 0.594 / 0.521, R/h 8 0.879 / 0.924)")


@long_deck
@pytest.mark.parametrize("basis", ["gimp", "bspline2"])
@pytest.mark.parametrize("R,h", [(0.8, 0.05), pytest.param(0.4, 0.1, marks=COARSE_DISC),
                                 pytest.param(0.8, 0.1, marks=COARSE_DISC)])
def test_n4_disc_rolls(R, h, basis):
    """mu 0.5, 20 degrees: 2/3 g sin 20 within 5 %. The gate is the disc with 16 cells per radius; the two
    coarser ones are the registered row's misses."""
    d = D.disc(R=R, mu=0.5, h=h, basis=basis)
    _slide(d, drive(d), BAND_DISC, f"N4 rolling disc R {R} h {h} {basis}")


# --------------------------------------------------------------------------- #
#  N5: 3D                                                                      #
# --------------------------------------------------------------------------- #
N5 = {"aligned": lambda b: D.flat3(0.0, basis=b), "raised": lambda b: D.flat3(0.5, basis=b),
      "dense": lambda b: D.flat3(0.0, 2.0, basis=b), "tilted": lambda b: D.tilt3(basis=b)}


@long_deck
@pytest.mark.parametrize("basis", ["gimp", "bspline2"])
@pytest.mark.parametrize("deck", sorted(N5))
def test_n5_3d(deck, basis):
    d = N5[deck](basis)
    r = drive(d)
    _slide(d, r, BAND, f"N5 {deck} {basis}")
    _normals(r)


def test_n5_3d_tilted_short():
    """The plane of normal (1, 1, 2) for 0.24 s at twice the step; the registered 0.4 s runs are the long rows."""
    d = D.tilt3(T=0.24, ramp=0.08, dt=4.0e-4)
    r = drive(d)
    _slide(d, r, BAND, "N5 tilted, 0.24 s")
    _normals(r)


# --------------------------------------------------------------------------- #
#  N6: corners                                                                 #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("basis", ["gimp", "bspline2"])
def test_n6_corner_to_corner(basis):
    d = D.corner(basis)
    r = drive(d)
    print(f"\nN6 corner {basis}: momentum {r['drift'] / r['scale']:.2e}, JnCum {r['tally']['JnCum']:.3g}, "
          f"fallbacks {r['tally']['nFallbackCum']:.0f}")
    assert r["tally"]["JnCum"] > 0.0
    assert r["drift"] <= 1e-12 * r["scale"]


def test_n6_block_slides_off_an_edge():
    """Finite, no refusal (the run ends), and each step's exchange is equal and opposite."""
    d = D.edge()
    r = drive(d)
    assert r["tally"]["JnCum"] > 0.0
    x = r["x"][d.arrays()["body"] == 1]
    print(f"\nN6 edge: the block's centre ends at ({x[:, 0].mean():.3f}, {x[:, 1].mean():.3f})")
    assert x[:, 0].mean() > 1.3                          # past the slab's end at x = 1.2


# --------------------------------------------------------------------------- #
#  N9: the dissipated energy                                                   #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("dt", [2.0e-4, 1.0e-4])
def test_n9_block_at_rest_dissipates_nothing(dt):
    d = D.flat(0.5, deg=0.0, T=0.3, X=2.0)
    d.dt = dt
    r = drive(d, track=False)
    M = d.arrays()["m"][d.arrays()["body"] == 1].sum()
    print(f"\nN9 rest dt {dt}: EdCum {r['tally']['EdCum']:.4g} J, WCum {r['tally']['WCum']:.4g} J, M g h {M * D.G * d.h:.4g} J")
    assert r["tally"]["JnCum"] > 0.0 and r["tally"]["WCum"] > 0.0
    assert abs(r["tally"]["EdCum"]) <= 0.01 * M * D.G * d.h


HALF_SECOND = pytest.mark.xfail(strict=True, reason="a recorded miss: over 0.5 s instead of 1 s the ratio is 0.9643 "
                                "(engine 28606e7d3; 0.9713 with dt 2e-4, 1.0006 with the slab on a grid line)")


@pytest.mark.parametrize("off,dt,T", [(0.5, 2.0e-4, 1.0), pytest.param(0.0, 2.0e-4, 1.0, marks=long_deck),
                                      pytest.param(0.5, 1.0e-4, 1.0, marks=long_deck),
                                      pytest.param(0.5, 1.0e-4, 0.5, marks=[long_deck, HALF_SECOND])])
def test_n9_sliding_block_dissipates_the_friction_work(off, dt, T):
    d = D.flat(off, T=T)
    d.dt = dt
    r = drive(d, track=False)
    M = d.arrays()["m"][d.arrays()["body"] == 1].sum()
    a = 10.0 * (math.sin(math.radians(30.0)) - 0.3 * math.cos(math.radians(30.0)))
    w = D.friction_work(M, d.mu, 30.0, D.mean_disp(d, r["x"]), a, d.ramp)
    print(f"\nN9 slide off {off} dt {dt} T {T}: EdCum {r['tally']['EdCum']:.5g} J, friction work {w:.5g} J, ratio "
          f"{r['tally']['EdCum'] / w:.4f} (WCum {r['tally']['WCum'] / w:.4f})")
    assert abs(r["tally"]["EdCum"] / w - 1.0) <= 0.03


# --------------------------------------------------------------------------- #
#  N12, N13, N15                                                               #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("nd,basis,shift", [(2, "gimp", 0.0), (2, "bspline2", 0.0),
                                            pytest.param(2, "gimp", 0.3, marks=long_deck),
                                            pytest.param(3, "gimp", 0.0, marks=long_deck)])
def test_n12_deep_overlap_separates(nd, basis, shift):
    """Faces one cell into each other, closing at 1 m/s: the fallback parts the blocks with at most the closing
    speed, the faces never go deeper than 1.1 cells, and they are apart after 0.25 s."""
    d = D.overlap(1.0, nd, basis, shift=shift, T=0.25)
    r = drive(d)
    a = d.arrays()
    s = {b: a["body"] == b for b in (1, 2)}
    face = lambda x: ((x[s[1], 0] + 0.25 * d.h).max() - (x[s[2], 0] - 0.25 * d.h).min()) / d.h  # noqa: E731
    v = D.mean_vel(d, r["v"], 2)[0] - D.mean_vel(d, r["v"], 1)[0]
    print(f"\nN12 {nd}D {basis} {shift}: relative speed -1 -> {v:.3f}, overlap {face(a['x']):.2f} -> {face(r['x']):.2f} h, "
          f"fallbacks {r['tally']['nFallbackCum']:.0f}, momentum {r['drift'] / r['scale']:.1e}")
    assert r["tally"]["nFallbackCum"] > 0
    assert 0.0 < v <= 1.0
    assert face(r["x"]) <= 0.1
    assert r["drift"] <= 1e-12 * r["scale"]


N13 = {"tall": ((0.05, 0.1), (0.05, 0.1)), "flat": ((0.1, 0.05), (0.1, 0.05)), "mixed": ((0.025, 0.05), (0.1, 0.05)),
       "fine_on_coarse": ((0.1 / 3, 0.1 / 3), (0.05, 0.05))}


@pytest.mark.parametrize("off", [0.5, pytest.param(0.0, marks=long_deck)])   # at 0.0 the older rule passes too
@pytest.mark.parametrize("name", ["tall", "mixed", pytest.param("flat", marks=long_deck),
                                  pytest.param("fine_on_coarse", marks=long_deck)])
def test_n13_unequal_and_anisotropic_half_lengths(name, off):
    d1, d2 = N13[name]
    d = D.flat(off, d1=d1, d2=d2)
    _slide(d, drive(d, track=False), BAND, f"N13 {name} off {off}")


@pytest.mark.parametrize("wedge,basis", [(30.0, "gimp"), (-30.0, "bspline2"), pytest.param(-30.0, "gimp", marks=long_deck),
                                         pytest.param(30.0, "bspline2", marks=long_deck)])
def test_n15_contact_beside_a_fixed_face_starts_when_the_sides_meet(wedge, basis):
    """Two blocks with leaning sides on a roller floor. Their sides meet at t1 = ((gap h + s) cos w - s) /
    (v cos w), s the particle spacing; the first corrected step is t1's, to two steps, also at the nodes of
    the held face; and no corrected normal at the floor has a y part."""
    d = D.floor(wedge, basis)
    s, c = d.h / 2, math.cos(math.radians(wedge))
    t1 = ((0.5 * d.h + s) * c - s) / c
    r = drive(d)
    first = r["track"].first
    print(f"\nN15 wedge {wedge} {basis}: first correction at {first * d.dt:.4f} s, sides meet at {t1:.4f} s")
    assert abs(first * d.dt - t1) <= 2.0 * d.dt + 1e-12
    rec = np.array(r["nodes"]).reshape(-1, 13 + 9 * 2)
    held = rec[(rec[:, 5] >= 1.0) & (rec[:, 5] <= 4.0) & (rec[:, 13] == 0.0)]     # flags 0 and 5 have no normal
    assert len(held) and np.all(np.abs(held[:, 12]) == 1.0)


# --------------------------------------------------------------------------- #
#  A3.9, A3.3: counts, restart, threads                                        #
# --------------------------------------------------------------------------- #
def test_new_tallies_reset_and_refresh():
    """The per-step values are the last attempt's; the cumulative ones add up; `mpm reset` zeroes them."""
    d = D.overlap(1.0, shift=0.0)
    ops = _build(d)
    q = _l(ops.mpm("debug", "contact"))
    assert q[1] == -1.0 and q[16:] == [0.0] * 6, q
    ed, fb = 0.0, 0.0
    for _ in range(20):
        ops.mpm("analyze", 1, d.dt)
        q = _l(ops.mpm("debug", "contact"))
        ed, fb = ed + q[16], fb + q[5] + q[18] + q[19]
        assert q[18] + q[19] + q[5] <= q[2]
    assert q[17] == ed and q[20] == fb > 0.0, q
    ops.mpm("reset")
    q = _l(ops.mpm("debug", "contact"))
    assert q[1] == -1.0 and all(v == 0.0 for v in q[2:]), q


def test_restart_keeps_the_new_tallies(tmp_path):
    """A3.9: save and restore after 100 steps, then 100 more: every tally and every particle as in the run
    without a stop, bit for bit."""
    d = D.overlap(1.0, shift=0.0)
    ops = _build(d)
    fields = ("x", "v", "V", "F", "sig")
    db = str(tmp_path / "wp319")
    ops.mpm("analyze", 100, d.dt)
    ops.database("File", db)
    ops.save(1)
    mid = _l(ops.mpm("debug", "contact"))
    ops.mpm("analyze", 100, d.dt)
    ref = {f: _l(ops.mpm("particleData", f)) for f in fields} | {"t": _l(ops.mpm("debug", "contact"))}
    ops.wipe()
    ops.model("basic", "-ndm", d.nd, "-ndf", d.nd)
    ops.database("File", db)
    ops.restore(1)
    assert _l(ops.mpm("debug", "contact")) == mid and mid[20] > 0.0 and mid[17] != 0.0, mid
    ops.mpm("analyze", 100, d.dt)
    for f in fields:
        assert _l(ops.mpm("particleData", f)) == ref[f], f
    assert _l(ops.mpm("debug", "contact")) == ref["t"]
    ops.wipe()


@pytest.mark.parametrize("version", [6, 7])
def test_an_older_pack_restores_the_new_tallies_as_zeros(version, tmp_path, capfd):
    """A4.5: a pack that does not carry the values 16 to 21 restores them as zeros and says once that its run had
    another normal; the other tallies and the motion are those of the run without a stop."""
    d = D.overlap(1.0, shift=0.0)
    ops = _build(d)
    db = str(tmp_path / "wp319")
    ops.mpm("debug", "packVersion", version)
    ops.mpm("analyze", 100, d.dt)
    ops.database("File", db)
    ops.save(1)
    mid = _l(ops.mpm("debug", "contact"))
    assert mid[17] != 0.0 and mid[20] > 0.0, mid
    ops.mpm("analyze", 100, d.dt)
    ref, end = {f: _l(ops.mpm("particleData", f)) for f in ("x", "v", "sig")}, _l(ops.mpm("debug", "contact"))
    ops.wipe()
    capfd.readouterr()
    ops.model("basic", "-ndm", d.nd, "-ndf", d.nd)
    ops.database("File", db)
    ops.restore(1)
    text = "".join(capfd.readouterr())
    assert text.count("WARNING") == 1 and "ERROR" not in text, text
    assert f"WARNING mpm restart pack -- version {version} is older than" in text, text
    assert _l(ops.mpm("debug", "contact")) == mid[:16] + [0.0] * 6
    ops.mpm("analyze", 100, d.dt)
    for f, v in ref.items():
        assert _l(ops.mpm("particleData", f)) == v, f
    q = _l(ops.mpm("debug", "contact"))
    assert q[:17] == end[:17] and q[18:20] == end[18:20] and q[20] == end[20] - mid[20] and q[21] == end[21]
    assert math.isclose(q[17], end[17] - mid[17], rel_tol=1e-12, abs_tol=1e-12 * abs(end[17]))
    ops.wipe()


@pytest.mark.parametrize("deck", ["overlap3", "tilted"])
def test_threads_are_bit_identical(deck):
    """The closest points and the fallbacks inside the threaded pair loop: 2, 4 and 8 threads equal 1."""
    ops = _ops()
    hw = int(ops.ladrunoThreads(8))
    ops.ladrunoThreads(1)
    if hw < 2:
        pytest.skip("one hardware thread")
    d = D.overlap(1.0, 3, T=0.02) if deck == "overlap3" else D.tilt3(T=0.02, ramp=0.0)
    ref = drive(d)
    for n in (2, 4, 8):
        if n <= hw:
            r = drive(d, nthreads=n)
            assert np.array_equal(r["x"], ref["x"]) and np.array_equal(r["v"], ref["v"]), n
            assert r["tally"] == ref["tally"] and r["nodes"] == ref["nodes"], n
