"""#1669: `mpm tie <axes>`, tied sides. What leaves the model on the right is its own left neighbour, so a level site is an
endless layer. This file checks the numbers; the refusals, the messages, the file and the restart have files of their own.

The names T1 to T17 are those of the test plan of the issue. Decks A to E are in mpm_tie_decks.py: A friction soil, B soil
without friction, C the same on a slope of 12 degrees that slides 2 m, D friction soil that compacts, E the same for longer.
The reference numbers were not made with this code. They come from a separate implicit MPM program, written for the study
behind the issue, which gives the numbers of this solver to 2e-9 of the largest stress on blocks without a tie.
"Right" in a docstring is what the finished code gives.

Mutants (-DLADRUNO_MUTATE_FAMILY=MPM -DLADRUNO_MUTATE_MODE=<name>) that the tests are meant to catch:

  | name      | wrong version                                              | tests                                      |
  |-----------|------------------------------------------------------------|--------------------------------------------|
  | TIEDROP   | the support beyond the side is dropped and renormalised    | T1, T3, T7, T9 and the explicit, on 4      |
  |           |                                                            | cells                                      |
  | TIEPERIOD | node numbers modulo n + 1                                  | T1, T3, T6 to T9, T16, T17 on 4 cells, and |
  |           |                                                            | T2 with F-bar on one cell                  |
  | TIECORNER | the corner n of a cell is not mapped to node 0             | T1, T2, T3 and T9 with F-bar               |
  | TIEONE    | on one cell only one of the two corners of a node counts   | the tangent; with F-bar the assembled step |
  |           |                                                            | and the explicit one on 2 threads          |

TIEONE is not for T1 and T2: the matrix-free step uses none of the three places that it changes. The explicit step uses one
of them, only with 2 threads. A lone block that goes through the side does not see TIEPERIOD, because it is shorter than the
ring; T4 in test_ladruno_mpm_tie_io.py has a block that lies across the side for it. A milder mistake than TIEDROP, only the
node beyond the side is lost, changes the settlement of deck A by 6e-5 and the spread of stress within a row by 1e-2 (in
the program of the study), so the spread is the sharp measure (T3). T15 to T17 are the independent numbers: soil that
compacts for long, and two closed forms.

Left out because it catches nothing new: 8 cells, except for deck C with F-bar, whose particles cross the side (T1); `linear`
with F-bar, which is `linear` on these decks; 4 x 4 cells in 3D, because 4 x 5 also tell the two axes apart (T9); F-bar in
T16, where 4 cells lose the uniform state. Mass and momentum are no test of a tie: the wrong versions keep them too.

Every run is made once and shared. The whole file takes about a minute with 2 threads.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mpm_tie_decks as D  # noqa: E402

pytestmark = pytest.mark.zone_a

GIMP, LINEAR, FBAR = ("gimp", False), ("linear", False), ("gimp", True)
BASES = pytest.mark.parametrize("base", [GIMP, LINEAR, FBAR], ids=["gimp", "linear", "gimp-fbar"])
CELLS = pytest.mark.parametrize("cells", [1, 4])

# settlement mm, sideways m, surface velocity m/s, sigma_h Pa, tau Pa
TABLE = {
    ("A", *GIMP): (5.504458771, 0.005982852, 0.432446704, -191656.630, 39205.543),
    ("A", *LINEAR): (5.603173654, 0.005881488, 0.433163436, -192391.800, 38179.385),
    ("A", *FBAR): (5.568030498, 0.005894050, 0.432513314, -192097.282, 39275.955),
    ("B", *GIMP): (3.964293551, -0.003259214, 0.364684127, -195533.906, -28733.720),
    ("B", *LINEAR): (3.963905497, -0.003182419, 0.364569309, -195365.573, -28497.606),
    ("B", *FBAR): (3.964724975, -0.003270041, 0.364695275, -195344.436, -28733.422),
    ("C", *GIMP): (0.386625937, 1.980734043, 0.474074146, -46797.189, 17460.950),
    ("C", *LINEAR): (0.388037618, 1.981732175, 0.475356432, -46941.549, 17796.964),
    ("C", *FBAR): (0.386770393, 1.980734131, 0.474073806, -46770.872, 17460.557),
    ("D", *GIMP): (10.519000170, 0.005236654, 0.439041989, -172110.947, 30004.370),
    ("D", *LINEAR): (10.204388384, 0.007235844, 0.439639633, -173864.318, 40030.628),
    ("D", *FBAR): (13.044202172, -0.001945057, 0.439229100, -174791.763, -3373.476),
    ("E", *LINEAR): (67.166907722, 0.004480634, 0.516887254, -188706.046, -39817.841),
}
# deck A in 3D, shaken along x and y: settlement mm, surface velocity along x, y and z, sigma_x, sigma_y
TABLE_3D = {
    GIMP: (5.755455943, 0.341745508, 0.482713962, 0.041853310, -196629.826, -196577.069),
    FBAR: (5.731258267, 0.341375013, 0.480453767, 0.041660377, -196409.117, -196355.423),
}


def _ops():
    try:
        from _testbed import ops
    except Exception as exc:  # pragma: no cover - environment
        pytest.skip(f"opensees module not importable: {exc}")
    if not hasattr(ops, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
    return ops


@pytest.fixture(scope="module")
def ops():
    o = _ops()
    o.ladrunoThreads(min(2, int(o.ladrunoThreads(1 << 10))))
    yield o
    o.wipe()
    o.ladrunoThreads(1)


@pytest.fixture(scope="module")
def site(ops):
    """site(deck, cells, basis, fbar, ...): the results of mpm_tie_decks.run, made once and kept for the next test"""
    done = {}

    def get(deck, cells=1, basis="gimp", fbar=False, **kw):
        key = (deck, cells, basis, fbar, tuple(sorted(kw.items())))
        if key not in done:
            done[key] = D.run(ops, deck, cells, basis, fbar, **kw)
            assert done[key]["retries"] == 0
        return done[key]

    return get


def _off(a, b):
    """The largest relative difference of two lists of numbers"""
    return float(np.max(np.abs(np.asarray(a) / np.asarray(b) - 1.0)))


def _differ(a, b, name):
    """The largest difference of a field at the end of two runs of one model, over the largest value of the field"""
    p, q = a["end"][name], b["end"][name]
    return float(np.abs(p - q).max() / np.abs(q).max())


def _ratio(r, over, under, want, stage="weight"):
    """The largest relative error of a ratio of two stresses, over all particles"""
    s = r[stage]["sig"]
    return float(np.abs(s[:, over] / s[:, under] / want - 1.0).max())


# --------------------------------------------------------------------------- #
#  T1 to T3: a level site has no length                                       #
# --------------------------------------------------------------------------- #

@BASES
@pytest.mark.parametrize("deck", ["A", "B", "C", "D"])
def test_t1_one_cell_is_the_site_of_any_length(site, deck, base):
    """The same five numbers with 1 and 4 cells (deck C with F-bar: 8 too). Right: 3e-8 or less."""
    one = D.numbers(site(deck, 1, *base))
    for cells in (4, 8) if (deck, base) == ("C", FBAR) else (4,):
        w = _off(D.numbers(site(deck, cells, *base)), one)
        assert w <= 1e-6, (cells, w)


@BASES
@pytest.mark.parametrize("deck", ["A", "B", "C", "D"])
def test_t2_the_numbers_of_the_reference_program(site, deck, base):
    """Something wrong in the same way for every length would pass T1. Right: 2e-7, the digits of the table."""
    got = D.numbers(site(deck, 1, *base))
    assert _off(got, TABLE[(deck, *base)]) <= 1e-5, got


@BASES
@pytest.mark.parametrize("deck", ["A", "B", "C"])
def test_t3_the_particles_of_one_row_are_alike(site, deck, base):
    """The sharp test of the tie. On 4 cells the particles of a row stand at other places in their cells and at other
    distances from the sides, but carry the same stress: right 5e-11 of the largest one, a wrong tie 3e-3 to 0.9. Deck D is
    left out, because its rows drift to 1e-6 in a right program too. On one cell nothing depends on x, so there a row is
    equal bit for bit."""
    w = D.row_spread(site(deck, 4, *base))
    assert w <= 1e-6, w
    one = site(deck, 1, *base)
    for row in D.rows(one, "sig") + D.rows(one, "v") + [x[:, 1:] for x in D.rows(one, "x")]:
        assert len(row) == D.PPC and (row == row[0]).all(), row


# --------------------------------------------------------------------------- #
#  T6, T7: the weight alone                                                   #
# --------------------------------------------------------------------------- #

@BASES
@CELLS
def test_t6_the_weight_gives_k0(site, cells, base):
    """Tied from the start, the lateral stress is nu / (1 - nu) = 0.5 of the vertical one in every particle, without a
    pressure by hand. F-bar has an error of its own, 9e-3 in the upper row, also between rollers."""
    w = _ratio(site("A", cells, *base), 0, 1, 0.5)
    assert w <= (2e-2 if base == FBAR else 1e-6), w


@pytest.mark.parametrize("driver", ["implicit", "mfQuasiStatic", "quasiStatic"])
@CELLS
def test_t6_with_the_other_drivers(site, cells, driver):
    """The same weight by the assembled step and by the two quasi-static ones"""
    w = _ratio(site("A", cells, driver=driver, steps=0), 0, 1, 0.5)
    assert w <= 1e-6, w


@BASES
@CELLS
def test_t7_inclined_gravity_is_an_endless_slope(site, cells, base):
    """Elastic soil at rest under gravity at 12 degrees: tau / sigma_n = tan(12 degrees) at every depth. A side that carries
    a part of the shear breaks it. Right: 1e-7, with F-bar 3e-3."""
    w = _ratio(site("slope", cells, *base), 2, 1, -math.tan(D.SLOPE))
    assert w <= (5e-3 if base == FBAR else 1e-5), w


# --------------------------------------------------------------------------- #
#  T8, T9: 3D                                                                 #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("axis", ["x", "y"])
def test_t8_a_slice_in_3d_is_plane_strain(site, axis):
    """Shaken and tied along one axis, one cell thick along the other with its normal fixed: deck A in 2D. Against one cell,
    because a wrong tie is as wrong on 4 cells in 2D. Right: 3e-9."""
    cells, other = {"x": ((4, 1), "y"), "y": ((1, 4), "x")}[axis]
    r = site("A", cells, shaken=axis, ties=axis, held=other)
    assert _off(D.numbers(r), D.numbers(site("A", 1))) <= 1e-6


def _both(r):
    """Settlement, surface velocity along x, y and z, sigma_x and sigma_y at mid-height"""
    return np.array([r["settlement"], *r["surface"], *r["end"]["sig"][r["mid"]][:, :2].mean(0)])


@pytest.mark.parametrize("base", [GIMP, FBAR], ids=["gimp", "gimp-fbar"])
def test_t9_shaken_along_both_axes(site, base):
    """Deck A in 3D, x at 2 Hz and y at 2.6 Hz, both pairs tied. 1 x 1 cells give the numbers of the reference program and
    wider models those of 1 x 1 cells. 4 x 5 cells need the corner column of the model as one node (wrong: 0.1 to 0.5, with
    F-bar 5e-3); 4 x 1 and 1 x 4 cells have one axis of each kind, which F-bar must tell apart. Right: 2e-9."""
    kw = dict(shaken="xy", ties="xy")
    one = _both(site("A", (1, 1), *base, **kw))
    assert _off(one, TABLE_3D[base]) <= 1e-5, one
    for cells in ((4, 5), (4, 1), (1, 4)) if base == FBAR else ((4, 5),):
        r = site("A", cells, *base, **kw)
        w = _off(_both(r), one)
        assert w <= 1e-6 and D.row_spread(r) <= 1e-6, (cells, w, D.row_spread(r))


# --------------------------------------------------------------------------- #
#  T15 to T17: compaction                                                     #
# --------------------------------------------------------------------------- #

def test_t15_the_column_has_one_answer(ops, site):
    """Deck E, soil that compacts under 0.2 g for 15 s. On 4 cells the rows lose their uniform state and the settlement
    depends on round-off: 83 and 87 mm. One cell has one answer, also when every particle starts up to 1e-9 m off its
    place. Right: 6e-9 between the two."""
    a = D.numbers(site("E", 1, *LINEAR))
    assert _off(a, TABLE[("E", *LINEAR)]) <= 1e-5, a
    shift = 1.0e-9 * np.random.default_rng(5).uniform(-1.0, 1.0, (40, 2))
    moved = D.run(ops, "E", 1, *LINEAR, shift=shift)
    assert np.abs(moved["X"] - site("E", 1, *LINEAR)["X"]).max() > 0.5e-9, "the particles did not move"
    assert moved["retries"] == 0 and _off(D.numbers(moved), a) <= 1e-6, D.numbers(moved)


@CELLS
def test_t16_cyclic_shear_closes_the_gap_to_the_hydrostatic_state(site, cells):
    """Friction soil that keeps its volume in plastic flow. In a closed column the shaking raises the lateral stress from K0
    to 1 times the vertical one, so the mean stress grows by 2 (1 - K0) / 3 of it, and the surface settles by
    (1 - K0) rho g H^2 / (3 K) = 6.131 mm. Right: 6.073 mm. No F-bar: with it 4 cells lose the uniform state."""
    r, d = site("closed", cells), D.DECKS["closed"]
    want = 1.0e3 * 0.5 * D.RHO * D.GRAVITY * d["H"] ** 2 / (3.0 * D.K)
    assert want == pytest.approx(6.131, abs=1e-3)
    assert r["settlement"] == pytest.approx(want, rel=2e-2)
    s = r["end"]["sig"][r["mid"]].mean(0)
    assert s[0] / s[1] == pytest.approx(1.0, abs=1e-2)   # the assumption of the closed form: 0.999


@pytest.mark.parametrize("basis", ["gimp", "linear"])
@CELLS
def test_t17_a_loss_of_volume_settles_in_full(site, cells, basis):
    """An initial stress s in elastic soil acts as a loss of volume: with its weight, ln(stretch) at the depth d is
    -(rho g d + s) / (lambda + 2 G). Right: 109.433 (`linear` 109.484) for 109.445 mm. Sides that give way: 81.19 mm."""
    r, d = site("volume", cells, basis), D.DECKS["volume"]
    z = np.linspace(0.0, r["X"][:, 1].max(), 20001)
    f = 1.0 - np.exp(-(D.RHO * D.GRAVITY * (d["H"] - z) + d["stress"]) / (D.K + 4.0 * D.G / 3.0))
    want = 1.0e3 * float(np.sum(0.5 * (f[1:] + f[:-1]))) * (z[1] - z[0])
    assert want == pytest.approx(109.445, abs=1e-3)
    got = 1.0e3 * (r["X"] - r["end"]["x"])[r["top"], 1].mean()
    assert got == pytest.approx(want, rel=1e-3)


# --------------------------------------------------------------------------- #
#  The other drivers                                                          #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("base", [GIMP, FBAR], ids=["gimp", "gimp-fbar"])
@CELLS
def test_the_assembled_step_is_the_matrix_free_one(site, cells, base):
    """Deck A, its weight and the first 0.8 s of the shaking. Right: 1e-10."""
    a, b = (site("A", cells, *base, driver=d, steps=40) for d in ("implicit", "mfImplicit"))
    assert D.numbers(b)[2] > 0.05, "the soil does not move"
    assert _differ(a, b, "sig") <= 1e-8 and _differ(a, b, "v") <= 1e-7
    assert np.abs(a["end"]["x"] - b["end"]["x"]).max() <= 1e-9


@pytest.mark.parametrize("base", [GIMP, LINEAR, FBAR], ids=["gimp", "linear", "gimp-fbar"])
def test_the_explicit_step(ops, site, base):
    """300 explicit steps of an elastic site that stands under its weight: 1 and 4 cells agree, the rows are alike, and one
    thread gives the bits of two. With F-bar on one cell the threads have a corner loop of their own."""
    one, four = (site("explicit", c, *base, driver="explicit") for c in (1, 4))
    assert D.numbers(one)[2] > 0.05, "the soil does not move"
    assert _off(D.numbers(four), D.numbers(one)) <= 1e-6
    assert D.row_spread(four) <= 1e-8 and D.row_spread(one) == 0.0
    threads = int(ops.ladrunoThreads())                  # with a number it gives that number back
    try:
        ends = []
        for n in (1, 2):
            assert int(ops.ladrunoThreads(n)) == n
            ends.append(D.run(ops, "explicit", 1, *base, driver="explicit")["end"])
    finally:
        ops.ladrunoThreads(threads)
    for f in ("x", "v", "sig"):
        assert (ends[0][f] == ends[1][f]).all(), f


@pytest.mark.parametrize("light", ["renormalize", "exclude"])
def test_a_surface_between_two_grid_lines(ops, light):
    """Deck A raised by 0.14 h: the row of nodes above the surface gets almost no weight, and each treatment of such nodes
    that one cell allows gives the site of 4 cells. `ghost` does not, 1.5 % in the settlement, and is refused on one cell."""
    r = []
    for cells in (1, 4):
        up = np.tile([0.0, 0.28], (40 * cells, 1))
        r.append(D.numbers(D.run(ops, "A", cells, shift=up, light=light, steps=50)))
    assert _off(r[1], r[0]) <= 1e-6


# --------------------------------------------------------------------------- #
#  The tangent of the particle element with F-bar on one cell                 #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("deck", ["slope", "C"], ids=["elastic", "yielding"])
@pytest.mark.parametrize("cells", [1, (1, 1), (4, 1), (1, 4)], ids=["2D", "1x1", "4x1", "1x4"])
def test_the_tangent_of_the_element_on_one_cell(ops, cells, deck):
    """`mpm debug tangentCheck`: the matrix against central differences of the force. On one cell two corners of the cell
    (four on 1 x 1) are one node, whose terms are sums. `full` is the derivative of the force, with the limit of gate T1 of
    test_ladruno_mpm_modea_tangent.py; yielding soil only at the finite trial step, as there. Right: 1e-8. `reduced` leaves
    out terms of the size of the strain: right 2e-6 before the first step, and 8e-4 in elastic soil under its weight."""
    ties = "x" if cells == 1 else "xy"
    h = D.DECKS[deck]["h"]

    def check(step, eps):
        r = [float(q) for q in ops.mpm("debug", "tangentCheck", step * h, eps * h)]
        assert r[4] == int(ops.mpm("info", "numParticles")), r
        return r[0]

    D.build(ops, D.DECKS[deck], cells, "gimp", True, driver="implicit", ties=ties)
    for kind, limit in (("full", 1e-6), ("reduced", 1e-5)):
        ops.mpm("tangent", kind)
        assert check(1e-6, 1e-7) <= limit, kind
    ops.mpm("tangent", "full")
    ops.mpm("analyze", 30, 10.0)
    for step in (1e-6, 1e-2) if deck == "slope" else (1e-2,):
        for eps in (1e-6, 1e-7):
            assert check(step, eps) <= 1e-6, (step, eps)
    if deck == "slope":
        ops.mpm("tangent", "reduced")
        assert check(1e-6, 1e-7) <= 5e-3
