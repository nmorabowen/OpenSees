"""#1669: what `mpm tie <axes> | off` refuses, and what the run says about tied sides.

`mpm tie x` makes one side of xmin and xmax: the soil repeats for ever along x. T12: the messages at the first step of an
epoch. Each has its silent counterpart, because a warning on a right model is as bad as one that is missing. T13: what
the command refuses, in both orders, and when it is too late. The numbers of a tied model are in test_ladruno_mpm_tie.py.

The site of most tests is a layer 20 m deep of friction soil on a fixed base, 6 cells of 2 m along x, with 2 particles per
cell and axis. What the checks read is there before the first step, so one short explicit step says it all.
"""
from __future__ import annotations

import itertools
import math
import random
import re
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ladruno_restore_harness as R  # noqa: E402
from ladruno_mpm_admission_harness import (  # noqa: E402
    E, HC, NU, RHO, STATIC, TWO_PHASE, _analysis, _l, _mode, _model, _named, _ops, _state, _try)
from test_ladruno_mpm_arguments import _run_tcl, _tcl_exe  # noqa: E402

pytestmark = pytest.mark.zone_a

DT = {"explicit": 1.0e-4, "implicit": 0.01, "mfImplicit": 0.01, "quasiStatic": 0.25, "mfQuasiStatic": 0.25}
TIED = tuple(DT)                                         # the drivers that take a tie
IMPLICIT = TIED[1:]                                      # these open the output stage before they check the first step
K, G, SOIL, GRAV = 2.133333333e8, 8.0e7, 2000.0, 9.81

LINE = "%s: %smin and %smax are one side; period %s (%s cell%s)"
GAP = ("%s: a gap of %s (%s h) stays between the soil at %smax and its copy at %smin, so the sides are free there and a"
       " level site settles wrongly. Give the grid the length of the soil")
STEP_UP = ("%s: the ground at %s is %s higher than at %s (%s %% of its thickness). They are one side, so this is a step in"
           " the ground, and it spoils the settlement (a step of 5 %% more than doubles it beside the step). Let the"
           " ground come back to the same height")
TOO_HIGH = ("%s: the ground at %s is %s higher than at %s (%s %% of its thickness, %s cells), and they are one side: a step"
            " that high in the ground would collapse. Move a structure or a trench along %s until level ground is at both"
            " sides. For an endless slope keep the surface level and incline mpm gravity")
LAYER = ("x: between heights %s and %s the soil at xmin and xmax is not the same. A layer that jumps by one cell makes the"
         " settlement wrong by half or more, and nothing else will show it")
LESS = ("x: between heights %s and %s the soil at %s has %s %% less mass than at %s: a hole, another density, or particles"
        " that are unequal or do not fit the cells")
FLOWS = ("x: nothing holds ymin and ymax, so level ground flows out there. Tie y too, or fix ymin y and ymax y. A dam that"
         " ends in its own slopes needs neither")
HOLDS = "x: %s also holds x, so the soil cannot move with the wave. Fix only y there, or tie y"
FALLS = "y: gravity points along a tied axis, so nothing stops the soil"
OUTSIDE = "x: particle 5000 starts at x = %s, outside the grid (0 to 8). Place it at %s"
FAR = ("x: a particle moved %s cells along x in the step that ended at t = %s. Nothing stops the soil there, or the step is"
       " too large")
OPENED = ". Output 0 is already in the file: call mpm reset before you change the soil"
END = "; step refused, nothing changed"
NOTHING = "Refused, nothing changed"
USAGE = "tie <axes> | off: axes is a string over x, y[, z], for example xy"
LATE = "tie -- the tie belongs to the model and cannot change after the first step (mpm reset first)"


@pytest.fixture
def ops():
    o = _ops()
    yield o
    o.wipe()


# --------------------------------------------------------------------------- #
#  The decks                                                                  #
# --------------------------------------------------------------------------- #

def _start(ops, cells, h, basis="gimp"):
    """An empty grid. Material 1 is friction soil, 2 a softer one, 3 elastic."""
    nd = len(cells)
    ops.wipe()
    ops.model("basic", "-ndm", nd, "-ndf", nd)
    for tag, f in ((1, 1.0), (2, 0.36)):
        ops.nDMaterial("DruckerPrager", tag, f * K, f * G, 2.0e3, 0.2449489743, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, SOIL)
    ops.nDMaterial("ElasticIsotropic", 3, 9.0 * K * G / (3.0 * K + G), (3.0 * K - 2.0 * G) / (6.0 * K + 2.0 * G))
    ops.timeSeries("Linear", 7)
    ops.timeSeries("Constant", 8)
    ops.mpm("grid", 1, "-origin", *[0.0] * nd, "-h", h, "-cells", *cells, "-basis", basis)


def _seed(ops, cells, h, ppc, high, edit, turned=False, lp=None):
    """One particle at a time, on the lattice of `mpm body`, up to the height `high`. edit(x[, y], z) gives what is
    different at a particle: its height z, x, mat or rho; None leaves it out."""
    s, nd, tag = h / ppc, len(cells), 0
    for at in itertools.product(*[range(c * ppc) for c in cells[:-1]], range(round(high / s))):
        at = [(k + 0.5) * s for k in at]
        new = edit(*at) if edit else {}
        if new is None:
            continue
        tag += 1
        at[0], at[-1] = new.get("x", at[0]), new.get("z", at[-1])
        ops.mpm("particle", tag, 1, new.get("mat", 1), new.get("rho", SOIL), s ** nd, "-x", *(at[::-1] if turned else at),
                "-lp", *[lp or 0.5 * s] * nd)


def _drive(ops, drv, g):
    """The loads and the analysis. The soil is stiff and heavy, so the test of the assembled solver is in its units."""
    ops.mpm("gravity", *g)
    if drv in STATIC:
        ops.mpm("timeSeries", 7)
    _analysis(ops, drv)
    if drv in ("implicit", "quasiStatic"):
        ops.test("NormUnbalance", 1.0e-2, 40)


def _site(ops, edit=None, drv="explicit", nx=6, h=2.0, high=20.0, ppc=2, spare=1, basis="gimp", lp=None, tie="x",
          g=(0.0, -GRAV), fix=(("ymin", "xy"),), turned=False):
    """A layer on a fixed base. spare: empty rows of cells above it. turned: x is the height, and the ground is along y."""
    cells = (nx, round(high / h) + spare)
    _start(ops, cells[::-1] if turned else cells, h, basis)
    _mode(ops, drv)
    _seed(ops, cells, h, ppc, high, edit, turned, lp)
    for f in fix:
        ops.mpm("fix", *f)
    if tie:
        ops.mpm("tie", tie)
    _drive(ops, drv, g)


TURNED = {"turned": True, "tie": "y", "g": (-GRAV, 0.0), "fix": (("xmin", "xy"),)}
SIDES = (("ymin", "y"), ("ymax", "y"))


def _box(ops, edit=None, tie="x", fix=SIDES, walls=(), cells=(4, 4), g=(0.0, 0.0, -GRAV)):
    """The same in 3D: 4 m deep, cells of 1 m"""
    cells = (*cells, 5)
    _start(ops, cells, 1.0)
    _seed(ops, cells, 1.0, 2, 4.0, edit)
    for f in (("zmin", "xyz"), *fix):
        ops.mpm("fix", *f)
    for w in walls:
        ops.mpm("wall", *w)
    ops.mpm("tie", tie)
    ops.mpm("gravity", *g)


def _flying(ops, drv, v, tie="x"):
    """A block that flies in an empty box of 8 by 10 cells of 1 m. Nothing holds it."""
    _start(ops, (8, 10), 1.0)
    _mode(ops, drv)
    ops.mpm("body", 1, "box", 2.0, 2.0, 5.0, 4.0, "-ppc", 2, "-mat", 3, "-rho", SOIL)
    ops.mpm("velocity", 1, "uniform", *v)
    ops.mpm("tie", tie)
    _analysis(ops, drv)


def _small(ops, drv, tie="x", stack=False):
    """A block of soft elastic soil that fills a grid of 4 cells of 0.25 m: for what depends on the settings"""
    _model(ops, cells=(4, 4))
    _mode(ops, drv)
    for b, lo, hi in ((1, 0.0, 0.5), (2, 0.5, 1.0)) if stack else ((1, 0.0, 1.0),):
        ops.mpm("body", b, "box", 0.0, lo, 1.0, hi, "-ppc", 2, "-mat", 1, "-rho", RHO)
    ops.mpm("fix", "ymin", "xy")
    if tie:
        ops.mpm("tie", tie)
    ops.mpm("gravity", 1.0, -9.81)
    if drv in STATIC:
        ops.mpm("timeSeries", 7)
    _analysis(ops, drv)


# --------------------------------------------------------------------------- #
#  What was said                                                              #
# --------------------------------------------------------------------------- #

def _tie(ops):
    return _l(ops.mpm("info", "tie"))


def _said(text):
    """(the lines on the period, the warnings): each without `mpm tie ` in front. No other form is known."""
    lines, warnings = [], []
    for ln in text.splitlines():
        m = re.search(r"\bmpm tie ([xyz]: .*)", ln)
        if m is None:
            continue
        if re.match(r"[xyz]: [xyz]min and [xyz]max are one side; period", m.group(1)):
            assert not re.search("WARNING|ERROR", ln), ln
            lines.append(m.group(1).strip())
        else:
            assert ln.lstrip().startswith("WARNING"), "neither the line on the period nor a WARNING: " + ln
            warnings.append(m.group(1).strip())
    return lines, warnings


def _period(ax, length, cells):
    return LINE % (ax, ax, ax, length, cells, "s" if cells != "1" else "")


def _run(ops, drv="explicit", n=1, dt=None):
    err, text = _try(lambda: ops.mpm("analyze", n, dt or DT[drv]))
    assert err is None, text
    return text


def _warns(ops, *texts, **step):
    """One step that is accepted, with these warnings about the tie and no other. Returns the lines on the period."""
    lines, warnings = _said(_run(ops, **step))
    left = list(warnings)
    for t in texts:
        hit = [w for w in left if t in w]
        assert len(hit) == 1, "expected once: %s\nthe run says: %s" % (t, warnings)
        left.remove(hit[0])
    assert left == [], "not expected: %s" % left
    return lines


def _refuses(ops, f, *texts):
    """f() fails with these texts. The particles, the time, the tie and the count of steps are what they were."""
    def now():
        return _state(ops), _tie(ops), int(ops.mpm("info", "acceptedSteps")), int(ops.mpm("info", "epoch"))
    before = now()
    err, text = _try(f)
    assert err is not None, "accepted; expected: " + str(texts)
    assert now() == before, "the refusal changed the model"
    for t in texts:
        assert t in text, text
    return text


def _analyze(ops, drv="explicit"):
    return lambda: ops.mpm("analyze", 1, DT[drv])


# --------------------------------------------------------------------------- #
#  T12: the line on the period, and models that are right                     #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("drv", TIED)
def test_t12_the_period_is_said_once(ops, drv):
    """The first call of an epoch says it, the next ones are silent, and `mpm reset` begins a new epoch."""
    _site(ops, lambda x, z: {"mat": 3}, drv)
    want = [_period("x", "12", "6")]
    assert _warns(ops, drv=drv, n=2) == want
    assert _warns(ops, drv=drv, n=2) == []
    ops.mpm("reset")
    ops.setTime(0.0)
    assert _warns(ops, drv=drv) == want


def test_t12_one_line_for_each_tied_axis(ops):
    _box(ops, tie="xy", fix=())
    assert sorted(_warns(ops)) == [_period("x", "4", "4"), _period("y", "4", "4")]


@pytest.mark.parametrize("turned", [False, True], ids=["x", "y"])
def test_t12_one_cell_is_silent(ops, turned):
    """The column of the endless layer. Its first and its last column of cells are one."""
    _site(ops, nx=1, **(TURNED if turned else {}))
    assert _warns(ops) == [_period("xy"[turned], "2", "1")]


def _irregular(seed, top):
    """20 % of the spacing of 1 m. top: the surface too, or it stays level"""
    r = random.Random(seed)

    def edit(x, z):
        dx, dz = (r.uniform(-0.2, 0.2) for _ in range(2))
        return {"x": x + dx, "z": z + dz if top or z < 19.0 else z}
    return edit


def _high(x, z, lens=(4.0, 8.0)):
    """Soil 2 that jumps by one cell inside the model and back"""
    return {"mat": 2 if z > (12.0 if lens[0] < x < lens[1] else 14.0) else 1}


RIGHT = {
    "4 particles per axis": dict(ppc=4),
    "4 cells": dict(nx=4),
    "linear, whose lp is not read": dict(basis="linear", lp=0.01),
    "an endless slope": dict(g=(3.0, -9.0)),
    "turned": TURNED,
    "the lid holds x": dict(fix=(("ymin", "xy"), ("ymax", "x"))),
    "an embankment in the middle": dict(high=24.0, edit=lambda x, z: {} if z < 20.0 or 4.0 < x < 8.0 else None),
    "a trench in the middle": dict(edit=lambda x, z: None if z > 16.0 and 4.0 < x < 8.0 else {}),
    "a layer": dict(edit=lambda x, z: {"mat": 2 if 8.0 < z < 12.0 else 1}),
    "a layer that jumps and comes back": dict(edit=_high),
    "5 % more mass at one side": dict(edit=lambda x, z: {"rho": 1.05 * SOIL if x > 10.0 else SOIL}),
    "0.095 % of the depth": dict(edit=lambda x, z: {"z": z - 0.019 if x > 10.0 and z > 19.0 else z}),
    "0.2 h between the sides": dict(edit=lambda x, z: {"x": x + 0.2 if x < 1.0 else x - 0.2 if x > 11.0 else x}),
    "the soil lies across the side": dict(edit=lambda x, z: {"x": x + 0.4}),
    "irregular 1": dict(edit=_irregular(1, False)),
    "irregular 2": dict(edit=_irregular(2, False)),
}


@pytest.mark.parametrize("name", RIGHT)
def test_t12_a_right_model_is_silent(ops, name):
    _site(ops, **RIGHT[name])
    assert len(_warns(ops)) == 1


def test_t12_without_gravity_only_the_period_is_said(ops):
    """A block that fills nothing: there is no ground then, and no settlement."""
    _flying(ops, "explicit", (20.0, 0.5))
    assert _warns(ops) == [_period("x", "8", "8")]


# --------------------------------------------------------------------------- #
#  T12: a gap across the side                                                 #
# --------------------------------------------------------------------------- #

def _between(lo, hi):
    return lambda x, z: {} if lo < x < hi else None


def _left_out(z0, z1):
    """Only the rows between two heights have a gap"""
    return lambda x, z: None if x > 11.0 and z0 < z < z1 else {}


@pytest.mark.parametrize("deck,gap,cells", [
    (dict(edit=_between(1.0, 11.0)), "2", "1"),                       # half a cell empty at both sides
    (dict(edit=_between(2.0, 10.0)), "4", "2"),                       # a whole cell at both sides: no ground there at all
    (dict(edit=_between(0.0, 10.0)), "2", "1"),                       # a whole cell at one side
    (dict(edit=_between(1.0, 11.0), basis="linear", lp=0.01), "2", "1"),      # the size comes from the volume
    (dict(edit=_between(1.0, 2.0), nx=1), "1", "0.5"),
    (dict(edit=lambda x, z: {"x": x - 0.52 if x > 11.0 else x}), "0.52", "0.26"),
    (dict(edit=_between(1.0, 11.0), **TURNED), "2", "1")],
    ids=["half-both", "whole-both", "whole-one", "linear", "one-cell", "0.26h", "turned"])
def test_t12_a_gap_across_the_side(ops, deck, gap, cells):
    """Equal at both sides, so a comparison of the two sides would not see it."""
    ax = deck.get("tie", "x")
    _site(ops, **deck)
    _warns(ops, GAP % (ax, gap, cells, ax, ax))


@pytest.mark.parametrize("edit,gap,cells", [(_between(0.0, 11.0), "1", "0.5"), (_left_out(0.0, 2.0), "1", "0.5"),
                                            (_left_out(8.0, 9.0), None, None)],
                         ids=["half-one", "lowest-row", "a-hole"])
def test_t12_a_gap_at_one_side_only(ops, edit, gap, cells):
    """The column beside it has half the mass, and a warning says so. A hole that leaves another particle of its row of cells
    at the side is no gap."""
    _site(ops, edit)
    said = _said(_run(ops))[1]
    assert sum((GAP % ("x", gap, cells, "x", "x") if gap else "a gap of") in w for w in said) == (1 if gap else 0), said
    assert len([w for w in said if "a gap of" in w]) == (1 if gap else 0), said
    assert all("a gap of" in w or "less mass than at" in w for w in said), said


@pytest.mark.parametrize("seed", range(3))
def test_t12_irregular_particles_leave_no_gap(ops, seed):
    """20 % of the spacing, the surface too. Its warning is fair, since the surface is not level; one on a gap is not."""
    _site(ops, _irregular(seed, True))
    said = _said(_run(ops))[1]
    assert all("the ground at" in w for w in said), said


# --------------------------------------------------------------------------- #
#  T12: the ground at the two sides                                           #
# --------------------------------------------------------------------------- #

def _lower(by, side="xmax", top=20.0):
    """The ground is lower by `by` in the column of cells at one side"""
    return lambda x, z: None if z > top - by and (x > 10.0 if side == "xmax" else x < 2.0) else {}


def _falls_by(d):
    return lambda x, z: {"z": z - d if x > 10.0 and z > 19.0 else z}


@pytest.mark.parametrize("deck,hi,dh,lo,part", [
    (dict(edit=_lower(1.0)), "xmin", "1", "xmax", "5"),
    (dict(edit=_lower(1.0, "xmin")), "xmax", "1", "xmin", "5"),
    (dict(edit=_lower(0.5), ppc=4), "xmin", "0.5", "xmax", "2.5"),
    (dict(edit=_falls_by(0.021)), "xmin", "0.021", "xmax", "0.105"),
    (dict(edit=lambda x, z: _lower(0.5)(x, z) if z > 10.0 else None, ppc=4), "xmin", "0.5", "xmax", "5"),
    (dict(edit=lambda x, z: None if x > 1.5 and z > 19.5 else {}, h=0.5, nx=4), "xmin", "0.5", "xmax", "2.5"),
    (dict(edit=_lower(1.0), **TURNED), "ymin", "1", "ymax", "5"),
    (dict(edit=_lower(1.0), basis="linear", lp=0.01), "xmin", "1", "xmax", "5")],
    ids=["5%", "5%-xmin", "2.5%", "0.105%", "of-the-soil", "one-cell", "turned", "linear"])
def test_t12_a_small_step_in_the_ground_warns(ops, deck, hi, dh, lo, part):
    """From 0.1 % of the depth of the soil up to 5 % of it, or up to one cell when that is less. The row of cells that the
    surface cuts is not compared, or there would be a second warning."""
    ax = deck.get("tie", "x")
    _site(ops, **deck)
    _warns(ops, STEP_UP % (ax, hi, dh, lo, part))


@pytest.mark.parametrize("deck,hi,dh,lo,part,cells", [
    (dict(edit=_lower(2.0)), "xmin", "2", "xmax", "10", "1"),
    (dict(edit=_lower(3.0, "xmin")), "xmax", "3", "xmin", "15", "1.5"),
    (dict(edit=_lower(1.5), ppc=4), "xmin", "1.5", "xmax", "7.5", "0.75"),
    (dict(edit=lambda x, z: None if x > 1.5 and z > 19.25 else {}, h=0.5, nx=4), "xmin", "0.75", "xmax", "3.75", "1.5"),
    (dict(edit=_lower(2.0), **TURNED), "ymin", "2", "ymax", "10", "1")],
    ids=["10%", "15%-xmin", "7.5%", "more-than-a-cell", "turned"])
def test_t12_a_large_step_in_the_ground_is_refused(ops, deck, hi, dh, lo, part, cells):
    ax = deck.get("tie", "x")
    _site(ops, **deck)
    _refuses(ops, _analyze(ops), "mpm tie " + TOO_HIGH % (ax, hi, dh, lo, part, cells, ax) + END)


@pytest.mark.parametrize("at,hi,lo", [(0.0, "xmin", "xmax"), (8.0, "xmax", "xmin"), (2.0, None, None), (4.0, None, None)])
def test_t12_a_structure_at_the_side_is_moved(ops, at, hi, lo):
    """4 m wide and 4 m high, of another material. The place of the side is free, so the same model runs as soon as level
    ground is at both sides, and the message says so."""
    _site(ops, lambda x, z: {"mat": 3 if z > 20.0 else 1} if z < 20.0 or at < x < at + 4.0 else None, high=24.0)
    if hi:
        _refuses(ops, _analyze(ops), "mpm tie " + TOO_HIGH % ("x", hi, "4", lo, "16.67", "2", "x") + END)
    else:
        assert len(_warns(ops)) == 1


def test_t12_one_cell_has_no_step_in_the_ground(ops):
    """Its first and its last column of cells are the same."""
    _site(ops, lambda x, z: None if x > 1.0 and z > 19.0 else {}, nx=1)
    assert len(_warns(ops)) == 1


# --------------------------------------------------------------------------- #
#  T12: the soil at the two sides                                             #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("edit,ppc", [
    (lambda x, z: {"mat": 2 if z > (12.0 if x < 6.0 else 14.0) else 1}, 2),     # a layer that jumps by one cell
    (lambda x, z: {"mat": 2 if x > 10.0 and 12.0 < z < 13.0 else 1}, 2),        # half of the last cell
    (lambda x, z: {"mat": 2, "rho": 0.5 * SOIL} if x > 10.0 and 12.0 < z < 14.0 else {}, 2),        # lighter as well
    (lambda x, z: {"mat": 2 if x > 11.5 and 12.0 < z < 13.0 else 1}, 4)],
    ids=["layer", "half-a-cell", "lighter-layer", "12.5%"])
def test_t12_other_soil_at_the_other_side(ops, edit, ppc):
    _site(ops, edit, ppc=ppc)
    _warns(ops, LAYER % ("12", "14"))


@pytest.mark.parametrize("edit,side,part,other", [
    (lambda x, z: {"rho": 1.2 * SOIL if x < 2.0 and 12.0 < z < 14.0 else SOIL}, "xmax", "16.67", "xmin"),
    (lambda x, z: None if 10.0 < x < 11.0 and 12.0 < z < 13.0 else {}, "xmax", "25", "xmin"),
    (lambda x, z: None if x < 1.0 and 12.0 < z < 13.0 else {}, "xmin", "25", "xmax")],
    ids=["20%-mass", "a-hole", "a-hole-at-xmin"])
def test_t12_less_mass_at_one_side(ops, edit, side, part, other):
    """The same soil, but less of it: the warning does not speak of a layer, which would be the wrong place to look."""
    _site(ops, edit)
    _warns(ops, LESS % ("12", "14", side, part, other))


def test_t12_a_layer_and_a_hole_are_two_warnings(ops):
    """The larger difference does not hide the other one."""
    def edit(x, z):
        return None if x > 10.0 and z < 1.0 else {"mat": 2 if x > 11.5 and 12.0 < z < 13.0 else 1}
    _site(ops, edit, ppc=4)
    _warns(ops, LAYER % ("12", "14"), LESS % ("0", "2", "xmax", "50", "xmin"))


def test_t12_a_sixteenth_of_a_cell_is_not_another_soil(ops):
    """6 % of the mass of the row of cells, under the limit of 10 %"""
    _site(ops, lambda x, z: {"mat": 2 if x > 11.5 and 12.0 < z < 12.5 else 1}, ppc=4)
    assert len(_warns(ops)) == 1


# --------------------------------------------------------------------------- #
#  T12: particles on the grid lines                                           #
# --------------------------------------------------------------------------- #

def _lattice(ops, nx, h, ppc, first, noise=0.0, lower=None):
    """Columns of particles at first + k h / ppc along x, 8 cells deep; `mpm body` never puts one on a grid line. noise: in
    the heights, whose rows are on grid lines too. lower: the column k that has so many rows less."""
    _start(ops, (nx, 9), h)
    s, r, tag = h / ppc, random.Random(7), 0
    for k in range(nx * ppc):
        for m in range(1, 8 * ppc + 1 - (2 if k == lower else 0)):
            tag += 1
            ops.mpm("particle", tag, 1, 1, SOIL, s * s, "-x", first + k * s, m * s + noise * r.uniform(-1.0, 1.0),
                    "-lp", 0.5 * s, 0.5 * s)
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("tie", "x")
    _drive(ops, "explicit", (0.0, -GRAV))


@pytest.mark.parametrize("nx,h,ppc,first,noise", [(4, 0.35, 2, 0.0, 0.0), (4, 0.7, 2, 0.0, 0.0), (10, 1.0, 2, 0.5, 0.0),
                                                  (4, 0.35, 2, 0.175, 0.0), (4, 2.0, 2, 1.0, 0.0), (10, 1.0, 1, 1.0, 0.0),
                                                  (4, 1.0, 2, 0.25, 1e-15)],
                         ids=["from-xmin-0.35", "from-xmin-0.7", "to-xmax-1", "to-xmax-0.35", "to-xmax-2", "one-to-xmax",
                              "rows-with-noise"])
def test_t12_uniform_soil_on_the_grid_lines_is_silent(ops, nx, h, ppc, first, noise):
    """The last digit of a position decides on which side of a line a particle lies, and one on xmax is one on xmin."""
    _lattice(ops, nx, h, ppc, first, noise)
    assert len(_warns(ops, dt=1.0e-5)) == 1


@pytest.mark.parametrize("nx,h,first", [(10, 1.0, 1.0), (4, 0.35, 0.35), (4, 0.35, 0.0)])
def test_t12_a_step_between_columns_on_the_grid_lines_is_refused(ops, nx, h, first):
    """One particle per cell: when the last digit empties a cell at the side, nobody compares the two grounds."""
    _lattice(ops, nx, h, 1, first, lower=nx - 1)
    lo, hi = ("xmin", "xmax") if first else ("xmax", "xmin")
    _refuses(ops, lambda: ops.mpm("analyze", 1, 1.0e-5),
             "mpm tie x: the ground at %s is %s higher than at %s (25 %% of its thickness, 2 cells)" % (hi, "%g" % (2 * h), lo))


# --------------------------------------------------------------------------- #
#  T12: 3D, and where gravity points                                          #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("deck,lines", [
    (dict(), 1), (dict(tie="xy", fix=()), 2), (dict(tie="xy", fix=(), cells=(1, 1)), 2), (dict(cells=(4, 1)), 1),
    (dict(fix=(), walls=(("ymin", 0.0), ("ymax", 0.0))), 1),          # no friction: they hold y and nothing else
    (dict(edit=lambda x, y, z: None if z > 3.0 and y > 2.0 else {}), 1),        # a step across y, equal at both sides of x
    (dict(edit=lambda x, y, z: None if 1.0 < y < 2.0 else {}), 1),              # a column of cells with no soil at all
    (dict(fix=(*SIDES, ("zmax", "x"))), 1)],                          # the top, not a side
    ids=["y-held", "both-tied", "one-cell", "one-cell-thick", "walls", "bank-along-x", "canyon-along-x", "lid"])
def test_t12_a_right_model_in_3d_is_silent(ops, deck, lines):
    _box(ops, **deck)
    assert len(_warns(ops)) == lines


@pytest.mark.parametrize("fix,free", [((), "ymin and ymax"), ((("ymin", "z"), ("ymax", "z")), "ymin and ymax"),
                                      ((("ymin", "y"),), "ymax"), ((("ymax", "y"),), "ymin")],
                         ids=["both", "held-in-z-only", "ymax", "ymin"])
def test_t12_free_sides_across_the_other_axis(ops, fix, free):
    _box(ops, fix=fix)
    _warns(ops, FLOWS.replace("ymin and ymax, so", free + ", so"))


def test_t12_sides_held_by_a_gridvel(ops):
    """A rigid wall over the whole side holds it as `fix` does. A box at its foot, as of a moving base, does not."""
    for top, texts in ((5.1, ()), (0.1, (FLOWS,))):
        _box(ops, fix=())
        for name, y in (("a", 0.0), ("b", 4.0)):
            ops.mpm("gridvel", name, "box", -0.1, y - 0.1, -0.1, 4.1, y + 0.1, top, "v", "free", 0.0, "free")
        _warns(ops, *texts)


@pytest.mark.parametrize("deck,faces", [(dict(fix=(("ymin", "xy"), ("ymax", "y"))), ["ymin"]),
                                        (dict(fix=(("ymin", "y"), ("ymax", "xyz"))), ["ymax"]),
                                        (dict(fix=(("ymax", "y"),), walls=(("ymin", 0.3),)), ["ymin"]),
                                        (dict(fix=(("ymin", "xy"), ("ymax", "xy"))), ["ymin", "ymax"])],
                         ids=["ymin", "ymax", "friction", "both"])
def test_t12_a_side_that_holds_the_tied_direction(ops, deck, faces):
    """The habit `fix the sides in xy`: the soil could not move with the wave, and nothing else shows it."""
    _box(ops, **deck)
    _warns(ops, *(HOLDS % f for f in faces))


@pytest.mark.parametrize("what", ["ground", "ground-refused", "gap", "layer"])
def test_t12_each_column_of_cells_across_the_other_axis(ops, what):
    """One of the four columns along y is wrong, and its numbers are said: a mean would hide it."""
    def edit(x, y, z):
        last = x > 3.0 and 2.0 < y < 3.0
        if what == "ground":
            return {"z": z - 0.1 if last and z > 3.5 else z - 0.05 if x > 3.0 and y < 1.0 and z > 3.5 else z}
        if what == "ground-refused":
            return None if last and z > 3.0 or x > 3.0 and y < 1.0 and z > 3.5 else {}
        if what == "gap":
            return {"x": x - 0.3 if last and x > 3.5 and z < 1.0 else x}
        return {"mat": 2 if last and 1.0 < z < 2.0 else 1}
    _box(ops, edit)
    if what == "ground-refused":
        _refuses(ops, _analyze(ops), "mpm tie " + TOO_HIGH % ("x", "xmin", "1", "xmax", "25", "1", "x"))
    else:
        _warns(ops, {"ground": STEP_UP % ("x", "xmin", "0.1", "xmax", "2.5"), "gap": GAP % ("x", "0.3", "0.3", "x", "x"),
                     "layer": LAYER % ("1", "2")}[what])


@pytest.mark.parametrize("deep,shallow,says", [(0.059, 0.014, ("0.014", "0.28")), (0.061, 0.004, ("0.061", "0.1017"))],
                         ids=["the-shallow-one", "the-deep-one"])
def test_t12_a_step_that_is_allowed_hides_no_other(ops, deep, shallow, says):
    """Two canyons along x, 60 and 5 m deep. 0.1 % of the depth is silent, so 0.059 m is nothing in the deep one; the
    0.014 m of the shallow one is less, and too much there."""
    _start(ops, (4, 2, 61), 1.0)
    tag = 0
    for i, j in itertools.product(range(4), range(2)):
        top = (60, 5)[j]
        for k in range(top):
            tag += 1
            z = k + 0.5 - ((deep, shallow)[j] if i == 3 and k == top - 1 else 0.0)
            ops.mpm("particle", tag, 1, 1, SOIL, 1.0, "-x", i + 0.5, j + 0.5, z, "-lp", 0.5, 0.5, 0.5)
    for f in (("zmin", "xyz"), *SIDES):
        ops.mpm("fix", *f)
    ops.mpm("tie", "x")
    ops.mpm("gravity", 0.0, 0.0, -GRAV)
    _warns(ops, STEP_UP % ("x", "xmin", says[0], "xmax", says[1]))


@pytest.mark.parametrize("tie,lines", [("y", 1), ("xy", 2)])
def test_t12_gravity_along_a_tied_axis(ops, tie, lines):
    """The soil fills the grid from side to side, and falls for ever."""
    _site(ops, tie=tie, fix=(), spare=0)
    assert len(_warns(ops, FALLS)) == lines


def test_t12_a_steep_slope_is_still_a_slope(ops):
    """44 degrees: the largest component is the one across the ground. 46 degrees: it is not."""
    for deg, texts in ((44.0, ()), (46.0, (FALLS.replace("y:", "x:"),))):
        b = math.radians(deg)
        _site(ops, g=(GRAV * math.sin(b), -GRAV * math.cos(b)))
        _warns(ops, *texts)


# --------------------------------------------------------------------------- #
#  T12: a particle outside the grid                                           #
# --------------------------------------------------------------------------- #

def _with_5000(ops, x, drv="explicit", g=(0.0, -GRAV)):
    """A layer of 4 m in a grid of 8 cells of 1 m, and one particle of body 2 at x"""
    _start(ops, (8, 6), 1.0)
    _mode(ops, drv)
    _seed(ops, (8, 6), 1.0, 2, 4.0, lambda x, z: {"mat": 3})
    ops.mpm("particle", 5000, 2, 3, SOIL, 0.25, "-x", x, 4.25, "-lp", 0.25, 0.25)
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("tie", "x")
    _drive(ops, drv, g)


@pytest.mark.parametrize("x,to,drv,g", [(9.25, "1.25", "explicit", -GRAV), (-1.75, "6.25", "explicit", -GRAV),
                                        (17.25, "1.25", "explicit", -GRAV), (9.25, "1.25", "explicit", 0.0),
                                        *((9.25, "1.25", d, -GRAV) for d in IMPLICIT)],
                         ids=["right", "left", "two-periods", "no-gravity", *IMPLICIT])
def test_t12_a_particle_outside_the_grid_is_refused(ops, x, to, drv, g):
    """Before the tie the box caught a wrong coordinate. Now the particle would land on other soil without a word. The
    refusal comes again at the next call, and the model that is put right runs as the one that was right."""
    _with_5000(ops, x, drv, (0.0, g))
    for _ in range(2):
        _refuses(ops, _analyze(ops, drv), "mpm tie " + OUTSIDE % ("%g" % x, to) + END)
    ops.mpm("shift", 2, float(to) - x, 0.0)
    text = _run(ops, drv)
    end = _state(ops)
    assert "particle 5000" not in text, text
    _with_5000(ops, float(to), drv, (0.0, g))
    _run(ops, drv)
    assert end == _state(ops)


def test_t12_a_body_shifted_out_of_the_grid_is_refused(ops):
    _with_5000(ops, 1.25)
    ops.mpm("shift", 1, 3.0, 0.0)
    text = _refuses(ops, _analyze(ops), "mpm tie x: particle ")
    assert re.search(r"particle \d+ starts at x = \S+, outside the grid \(0 to 8\)\. Place it at ", text), text


# --------------------------------------------------------------------------- #
#  T12: how often, and what a refusal leaves behind                           #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("drv", TIED)
def test_t12_a_refusal_comes_again_and_changes_nothing(ops, drv):
    """Three times the same. Then, without the tie, the run is the one of a model that never had it, bit for bit."""
    def deck(tie):
        _site(ops, lambda x, z: None if x > 10.0 and z > 18.0 else {"mat": 3}, drv, tie=tie)

    deck("x")
    texts = [_refuses(ops, _analyze(ops, drv), "mpm tie " + TOO_HIGH % ("x", "xmin", "2", "xmax", "10", "1", "x") + END)
             for _ in range(3)]
    assert sum(len(_said("\n".join(ln for ln in t.splitlines() if "ERROR" not in ln))[0]) for t in texts) <= 1, texts
    ops.mpm("tie", "off")
    assert _warns(ops, drv=drv, n=2) == []
    end = _state(ops)
    deck(None)
    _run(ops, drv, 2)
    assert end == _state(ops)


def test_t12_a_warning_is_said_once_in_an_epoch(ops):
    _site(ops, _between(1.0, 11.0))
    gap = GAP % ("x", "2", "1", "x", "x")
    _warns(ops, gap, n=2)
    _warns(ops)
    ops.mpm("reset")
    ops.setTime(0.0)
    _warns(ops, gap)


@pytest.mark.parametrize("drv", ["explicit", "implicit", "mfImplicit"])
def test_t12_nothing_is_said_after_a_restore(ops, drv, tmp_path):
    """A saved model has begun: its particles may be beyond the side by now, and its warnings were said."""
    _site(ops, lambda x, z: {"mat": 3} if 1.0 < x < 11.0 else None, drv)
    ops.database("File", str(tmp_path / "db"))
    _run(ops, drv, 2)
    ops.save(1)
    ops.restore(1)                                       # the same host
    assert _tie(ops) == [1.0, 0.0] and _said(_run(ops, drv)) == ([], [])
    R.fresh(ops, tmp_path / "db")
    ops.restore(1)
    _analysis(ops, drv)
    if drv == "implicit":
        ops.test("NormUnbalance", 1.0e-2, 40)
    assert _tie(ops) == [1.0, 0.0] and _said(_run(ops, drv)) == ([], [])
    _refuses(ops, lambda: ops.mpm("tie", "off"), LATE)


def test_t12_a_block_that_crosses_the_side_is_silent(ops):
    """It starts inside, leaves at xmax and goes on. Position and displacement are no error then."""
    _flying(ops, "explicit", (20.0, 0.5))
    x0 = _l(ops.mpm("particleData", "x"))[0::2]
    said = [_said(_run(ops, n=75, dt=1.0e-3)) for _ in range(4)]
    x = _l(ops.mpm("particleData", "x"))[0::2]
    assert min(x) > 8.0 and max(abs(p - q - 6.0) for p, q in zip(x, x0)) < 1e-9, "it did not cross"
    assert said == [([_period("x", "8", "8")], [])] + [([], [])] * 3


# --------------------------------------------------------------------------- #
#  T12: a step that is much too large                                         #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("drv", ["implicit", "mfImplicit"])
@pytest.mark.parametrize("v,cells", [((24.0, 0.0), "1.5"), ((-24.0, 0.0), "1.5"), ((14.0, 0.0), None), ((0.0, 24.0), None)],
                         ids=["right", "left", "0.875-cells", "along-y"])
def test_t12_a_particle_that_moves_more_than_a_cell(ops, drv, v, cells):
    """A tied axis has no end that stops it. Said once; no refusal, because a body may slide fast. An axis that is not tied
    has its box."""
    _flying(ops, drv, v)
    dt = 0.0625
    far = [FAR % (cells, "0.0625")] if cells else []
    assert len(_warns(ops, *far, dt=dt)) == 1
    _warns(ops, dt=dt)
    ops.mpm("reset")
    ops.setTime(0.0)
    _warns(ops, *far, dt=dt)


@pytest.mark.parametrize("cells", [1, 4])
def test_t12_a_slope_that_cannot_stand(ops, cells):
    """15 degrees with a strength of 40 kPa, 8 m deep, in steps of 10 s: the steps fail, or the one that throws the soil over
    more than a cell says so. By hand the lowest row of cells yields at 182 s, so nothing may fail before 150 s."""
    _start(ops, (cells, 9), 1.0)
    ops.nDMaterial("LadrunoJ2", 4, K, G, "-iso", "voce", 4.0e4, 0.0, 0.0, 0.0)
    ops.mpm("mode", "implicit", "-matrixFree")
    ops.mpm("solver", "matrixFree", "-newmark", 1.0, 0.5625, "-tol", 1.0e-9, "-maxIter", 60)
    ops.mpm("flip", 0.0)
    ops.mpm("cut", 2.0, 0)
    ops.mpm("body", 1, "box", 0.0, 0.0, float(cells), 8.0, "-ppc", 2, "-mat", 4, "-rho", SOIL)
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("tie", "x")
    b = math.radians(15.0)
    ops.mpm("gravity", GRAV * math.sin(b), -GRAV * math.cos(b))
    ops.timeSeries("Path", 9, "-time", 0.0, 300.0, 1.0e9, "-values", 0.0, 1.0, 1.0)
    ops.mpm("timeSeries", 9)
    far, x = False, _l(ops.mpm("particleData", "x"))[0::2]
    for k in range(50):
        err, text = _try(lambda: ops.mpm("analyze", 1, 10.0))
        new = _l(ops.mpm("particleData", "x"))[0::2]
        most = max(abs(p - q) for p, q in zip(new, x))
        x, said = new, _said("\n".join(ln for ln in text.splitlines() if "ERROR" not in ln))[1]
        if err is not None:
            assert "step failed at t" in text and ops.getTime() >= 150.0, text
            break
        assert said == ([FAR % ("%.4g" % most, "%.4g" % ops.getTime())] if most > 1.0 and not far else []), (k, most)
        far = far or most > 1.0
    assert err is not None or far, "50 steps, and nobody said that the slope slides"


# --------------------------------------------------------------------------- #
#  T12: the base acceleration                                                 #
# --------------------------------------------------------------------------- #

def test_t12_sides_that_hold_the_shaking_name_the_tie(ops):
    """The end of an older warning"""
    for ax in "xy":
        _start(ops, (4, 4, 5), 1.0)
        _seed(ops, (4, 4, 5), 1.0, 2, 4.0, None)
        ops.mpm("fix", "zmin", "xyz")
        ops.mpm("fix", ax + "max", ax)
        ops.mpm("gravity", 0.0, 0.0, -GRAV)
        ops.mpm("baseAcceleration", ax, 8)
        said, = _named(_run(ops), "holds the shaking direction", "WARNING")
        assert said.startswith("WARNING mpm analyze -- %smax holds the shaking direction %s," % (ax, ax)), said
        assert "also at the centre of a model 10 heights long. For a level site use mpm tie " + ax in said, said


@pytest.mark.parametrize("drv", ["explicit", "implicit", "mfImplicit"])
def test_t12_a_tied_site_that_is_shaken_is_silent(ops, drv):
    _site(ops, lambda x, z: {"mat": 3}, drv)
    ops.mpm("baseAcceleration", "x", 8)
    text = _run(ops, drv, 2)
    assert _said(text) == ([_period("x", "12", "6")], [])
    assert "read as the motion of the base (WITHIN record), because ymin fixes x" in text
    assert "holds" not in text, text


# --------------------------------------------------------------------------- #
#  T13: what the command refuses                                              #
# --------------------------------------------------------------------------- #

def _command(ops, args, *texts):
    """`mpm <args>` is refused with these texts, all in one message that ends as every refusal of a command does."""
    text = _refuses(ops, lambda: ops.mpm(*args), *texts)
    said = [m for m in _named(text, r"\bmpm %s\b" % args[0], "WARNING") if all(t in m for t in texts)]
    assert len(said) == 1 and NOTHING in said[0], text
    return said[0]


@pytest.mark.parametrize("args,text", [
    ((), USAGE), (("z",), USAGE), (("xz",), USAGE), (("X",), USAGE), (("xmin",), USAGE), (("x,y",), USAGE), ((1,), USAGE),
    (("",), "empty"), (("x", "y"), "not understood"), (("off", "x"), "not understood"), (("x", 2), "not understood")],
    ids=["nothing", "z-in-2D", "xz", "X", "a-face", "a-comma", "a-number", "empty", "two-words", "off-x", "one-more"])
def test_t13_a_bad_command_changes_nothing(ops, args, text):
    """The tie that is there stays."""
    _model(ops, cells=(4, 4))
    ops.mpm("tie", "y")
    _command(ops, ("tie", *args), text)
    assert _tie(ops) == [0.0, 1.0]


def test_t13_no_grid(ops):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for args in (("tie", "x"), ("tie", "off")):
        err, text = _try(lambda: ops.mpm(*args))         # noqa: B023
        assert err is not None and _named(text, "mpm tie -- define the grid first", "WARNING"), text


@pytest.mark.parametrize("n", range(1, 7))
def test_t13_the_length_of_a_tied_axis(ops, n):
    """One cell, or four and more. The axis beside it stays tied, and both letters in one command change nothing."""
    _model(ops, cells=(n, 4))
    ops.mpm("tie", "y")
    if n in (2, 3):
        _command(ops, ("tie", "x"), "mpm tie x -- the grid has %d cells along x; a tied axis takes 1 cell, for a level site,"
                                    " or at least 4" % n)
        ops.mpm("tie", "off")
        _command(ops, ("tie", "yx"), "the grid has %d cells along x" % n)
        assert _tie(ops) == [0.0, 0.0]
    else:
        ops.mpm("tie", "x")
        assert _tie(ops) == [1.0, 1.0]


@pytest.mark.parametrize("basis", ["bspline2", "bspline3"])
def test_t13_a_bspline_basis(ops, basis):
    _model(ops, cells=(4, 4), basis=basis)
    _command(ops, ("tie", "x"), "mpm tie -- needs -basis gimp or linear")
    assert _tie(ops) == [0.0, 0.0]


ON_A_FACE = {"fix": lambda f: ("fix", f, "y"), "wall": lambda f: ("wall", f, 0.0), "pfix": lambda f: ("pfix", f, 0.0),
             "plate": lambda f: ("plate", f, 500.0),
             "traction": lambda f: ("traction", "q", f, 0.0, 0.0, 1.0, 1.0, 0.0, -500.0)}


@pytest.mark.parametrize("face", ["xmin", "xmax"])
@pytest.mark.parametrize("what", ON_A_FACE)
def test_t13_a_face_that_carries_something_is_no_tied_side(ops, what, face):
    """The condition comes first. `fix` counts with any component, and a wall without friction is a wall."""
    _small(ops, "explicit", tie=None)
    ops.mpm(*ON_A_FACE[what](face))
    _command(ops, ("tie", "x"), "mpm tie x -- mpm %s acts on %s, and a tied side has no face" % (what, face))
    assert _tie(ops) == [0.0, 0.0]


def test_t13_one_face_of_two_axes(ops):
    """`tie xy` on a fixed ymin ties nothing, not even x."""
    _small(ops, "explicit", tie=None)
    _command(ops, ("tie", "xy"), "-- mpm fix acts on ymin, and a tied side has no face")
    assert _tie(ops) == [0.0, 0.0]
    ops.mpm("tie", "x")


@pytest.mark.parametrize("face", ["xmin", "xmax"])
@pytest.mark.parametrize("what", ON_A_FACE)
def test_t13_a_tied_side_is_no_face(ops, what, face):
    """The tie comes first. The refused condition leaves nothing: the run is the one without it, bit for bit."""
    other = {"xmin": "xmax", "xmax": "xmin"}[face]
    ends = []
    for give in (True, False):
        _small(ops, "explicit")
        if give:
            _command(ops, ON_A_FACE[what](face),
                     "mpm %s -- %s is tied to %s (mpm tie x): it is no longer a face" % (what, face, other))
        _run(ops, n=10)
        ends.append(_state(ops))
    assert ends[0] == ends[1]


def test_t13_the_other_faces_stay_faces(ops):
    """Also the tied ones, once the tie is off."""
    _small(ops, "explicit")
    ops.mpm("fix", "ymax", "x")
    ops.mpm("wall", "ymax", 0.3)
    _command(ops, ("fix", "xmin", "x"), "no longer a face")
    ops.mpm("tie", "off")
    ops.mpm("fix", "xmin", "x")
    _command(ops, ("tie", "x"), "mpm fix acts on xmin")


@pytest.mark.parametrize("nd", [2, 3])
def test_t13_calls_add_up(ops, nd):
    """`tie x`, then `tie y`, is `tie xy`, and `off` removes all. `mpm info tie` answers one number per axis."""
    def tied(*calls):
        for a in calls:
            ops.mpm("tie", a)
        return "".join(ax for ax, q in zip("xyz"[:nd], _tie(ops)) if q == 1.0)

    _start(ops, (4, 5, 1)[:nd], 1.0)
    assert _tie(ops) == [0.0] * nd and tied("off") == ""
    assert tied("x") == "x" and tied("y") == "xy" and tied("x") == "xy" and tied("off") == ""
    assert tied("yx") == "xy" and tied("off", "y") == "y"
    if nd == 3:
        assert tied("z") == "yz" and tied("x") == "xyz" and tied("off", "zx") == "xz"
    ops.mpm("tie", "off")
    _start(ops, (4, 4, 4)[:nd], 1.0)
    assert _tie(ops) == [0.0] * nd, "a new grid has no tie"


# --------------------------------------------------------------------------- #
#  T13: when it is too late                                                   #
# --------------------------------------------------------------------------- #

def _output(ops, folder):
    ops.mpm("output", str(folder / "p.ladruno"), "-every", 1)


@pytest.mark.parametrize("output", [False, True], ids=["", "output"])
@pytest.mark.parametrize("drv", TIED)
def test_t13_not_after_the_first_step(ops, drv, output, tmp_path):
    """`mpm reset` keeps the tie, as it keeps `fix`, and allows the change. With an output file too: its stage of the epoch
    before is still open then."""
    _site(ops, lambda x, z: {"mat": 3}, drv)
    if output:
        _output(ops, tmp_path)
    _run(ops, drv)
    for args in (("off",), ("x",)):
        _command(ops, ("tie", *args), "mpm " + LATE)
    _command(ops, ("fix", "xmin", "x"), "mpm fix -- xmin is tied to xmax (mpm tie x): it is no longer a face")
    _run(ops, drv)
    ops.mpm("reset")
    ops.setTime(0.0)
    assert _tie(ops) == [1.0, 0.0]
    ops.mpm("tie", "off")
    assert _tie(ops) == [0.0, 0.0]
    assert _said(_run(ops, drv)) == ([], [])
    _command(ops, ("tie", "x"), "mpm " + LATE)           # the same the other way round
    ops.mpm("reset")
    ops.setTime(0.0)
    ops.mpm("tie", "x")
    assert len(_warns(ops, drv=drv)) == 1


@pytest.mark.parametrize("drv", TIED)
def test_t13_a_first_step_that_is_refused_has_opened_the_output(ops, drv, tmp_path):
    """The implicit drivers write output 0 before they look at the step, and what it says of the sides must stay true. So
    `tie off` waits for `mpm reset` then. The explicit one opens the file with the first step that it accepts."""
    _site(ops, lambda x, z: None if x > 10.0 and z > 18.0 else {"mat": 3}, drv)
    _output(ops, tmp_path)
    text = _refuses(ops, _analyze(ops, drv), "the ground at xmin is 2 higher than at xmax", END)
    assert (OPENED + END in text) == (drv in IMPLICIT), text
    if drv in IMPLICIT:
        _command(ops, ("tie", "off"), "mpm " + LATE)
        ops.mpm("reset")
        assert _tie(ops) == [1.0, 0.0]
    ops.mpm("tie", "off")
    assert _warns(ops, drv=drv) == []


@pytest.mark.parametrize("drv", TIED)
def test_t13_the_soil_is_put_right_after_mpm_reset(ops, drv, tmp_path):
    """What the message says works: the run goes on and the last stage of the file begins with the soil that was put right."""
    h5py = pytest.importorskip("h5py")
    _with_5000(ops, 9.25, drv)
    _output(ops, tmp_path)
    text = _refuses(ops, _analyze(ops, drv), "mpm tie " + OUTSIDE % ("9.25", "1.25"))
    assert (OPENED + END in text) == (drv in IMPLICIT), text
    ops.mpm("reset")
    ops.mpm("shift", 2, -8.0, 0.0)
    _run(ops, drv, 2)
    ops.mpm("output", "-close")
    with h5py.File(tmp_path / "p.ladruno", "r") as f:
        stages = sorted(k for k in f if k.startswith("MODEL_STAGE"))
        assert len(stages) == (2 if drv in IMPLICIT else 1)
        on = f[stages[-1] + "/RESULTS/ON_PARTICLES"]
        assert len(on["OFFSETS"]) == 4 and not on["SIDE_CROSSINGS/DATA"][...].any()


# --------------------------------------------------------------------------- #
#  T13: what `mpm analyze` refuses                                            #
# --------------------------------------------------------------------------- #

LOADS = "`mpm tie` is not built for two-phase bodies, plates and tractions yet"
NOT_BUILT = {
    "twoPhase": (lambda ops: ops.mpm("twoPhase", 1, *TWO_PHASE), LOADS, ("explicit", "implicit")),
    "plate": (lambda ops: ops.mpm("plate", "ymax", 500.0), LOADS, ("explicit", "implicit", "quasiStatic")),
    "traction": (lambda ops: ops.mpm("traction", "q", "ymax", 0.0, 0.9, 1.0, 1.1, 0.0, -500.0), LOADS,
                 ("explicit", "implicit", "quasiStatic")),
    "contact": (lambda ops: ops.mpm("contact", 1, 2, "-mu", 0.3), "`mpm tie` is not built for `mpm contact` yet",
                ("explicit",)),
    "twoLevel": (lambda ops: ops.mpm("solver", "matrixFree", "-precond", "twoLevel"),
                 "`mpm tie` is not built for `-precond twoLevel`; use `-precond block`, with `-krylov 150` for the weight",
                 ("mfImplicit", "mfQuasiStatic")),
    "seam": (lambda ops: (ops.node(100, 0.55, 0.55), ops.fix(100, 1, 1), ops.mpm("seam", "s", "-nodes", 100)),
             "`mpm tie` is refused with `mpm seam`: the seam does not look for particles across a tied side",
             ("implicit", "quasiStatic")),
}
UNDO = {"contact": ("contact", "-clear"), "twoLevel": ("solver", "matrixFree", "-precond", "block"),
        "seam": ("seam", "s", "-remove")}


@pytest.mark.parametrize("what,drv", [(w, d) for w, (_, _, drvs) in NOT_BUILT.items() for d in drvs])
def test_t13_what_is_not_built_with_a_tie(ops, what, drv):
    """The loads are on ymax, which is not tied. The refusal comes at every call; without the setting the run goes on."""
    give, text, _ = NOT_BUILT[what]
    _small(ops, drv, stack=what == "contact")
    give(ops)
    for _ in range(2):
        _refuses(ops, _analyze(ops, drv), text)
    if what in UNDO:
        ops.mpm(*UNDO[what])
    else:
        ops.mpm("tie", "off")
    _warns(ops, drv=drv)


@pytest.mark.parametrize("drv", TIED)
def test_t13_ghost_springs_on_one_cell(ops, drv):
    """`mpm emptyNodes ghost` adds a spring per node that a particle reaches. On one cell two or three of them are one, and
    the column would not be that of a longer model. The explicit step has no such nodes and only says so."""
    for nx, deck in ((1, {}), (4, {}), (1, TURNED)):
        for args in (("ghost", 1.0e-3), ("exclude",), ("renormalize",)):
            _site(ops, nx=nx, drv=drv, **deck)
            ops.mpm("emptyNodes", *args)
            if nx == 1 and args[0] == "ghost" and drv != "explicit":
                for _ in range(2):
                    _refuses(ops, _analyze(ops, drv), "`mpm tie` on one cell is refused with `mpm emptyNodes ghost`",
                             "use `mpm emptyNodes renormalize` (the default) or `exclude`")
                ops.mpm("emptyNodes", "exclude")
            assert len(_warns(ops, drv=drv)) == 1


TOP = ("gridvel", "g", "box", -0.1, 0.9, 1.1, 1.1, "affine")
AFFINE = "`mpm tie x`: gridvel 'g' has another velocity at xmin than at xmax, and they are one side"


@pytest.mark.parametrize("L", [(0.1, 0.0, 0.0, 0.0), (0.0, 0.0, 0.1, 0.0), (1e-3, 0.1, 0.0, -0.1)],
                         ids=["xx", "yx", "one-of-three"])
@pytest.mark.parametrize("drv", TIED)
def test_t13_an_affine_gridvel_that_changes_along_the_tie(ops, drv, L):
    """L is v_a = L_ab (x_b - ref_b), so the column of the tied axis has to be zero."""
    _small(ops, drv)
    ops.mpm(*TOP, *L)
    for _ in range(2):
        _refuses(ops, _analyze(ops, drv), AFFINE)


@pytest.mark.parametrize("drv", TIED)
def test_t13_an_affine_gridvel_that_is_constant_along_the_tie(ops, drv):
    """Shear and compression across the ground are accepted and act. A new matrix between two steps is checked too."""
    _small(ops, drv)
    _run(ops, drv)
    plain = _state(ops)["x"]
    _small(ops, drv)
    ops.mpm(*TOP, 0.0, 0.1, 0.0, -0.1)
    assert len(_warns(ops, drv=drv)) == 1
    assert _state(ops)["x"] != plain
    ops.mpm("gridvel", "g", "setAffine", 0.0, 0.0, 0.1, 0.0)
    _refuses(ops, _analyze(ops, drv), AFFINE)
    ops.mpm("gridvel", "g", "setAffine", 0.0, 0.05, 0.0, 0.0)
    _warns(ops, drv=drv)


@pytest.mark.parametrize("tie,col,ax", [("x", 1, None), ("x", 2, None), ("xy", 2, None), ("xy", 1, "y"), ("y", 1, "y")])
def test_t13_the_axis_of_the_affine_gridvel_in_3d(ops, tie, col, ax):
    """Only a gradient along an axis that is tied counts, and the message names that axis. col: the axis of the gradient."""
    _box(ops, tie=tie, fix=() if "y" in tie else SIDES)
    L = [0.0] * 9
    L[col] = 0.1                                         # v_x changes along this axis
    ops.mpm("gridvel", "g", "box", -0.1, -0.1, 3.9, 4.1, 4.1, 4.1, "affine", *L)
    if ax is None:
        _run(ops)
    else:
        _refuses(ops, _analyze(ops), AFFINE.replace("x`", ax + "`").replace("xm", ax + "m"))


@pytest.mark.parametrize("drv", ["explicit", "implicit", "mfImplicit"])
def test_t13_the_affine_check_has_no_meaning(ops, drv):
    """A velocity that is linear in x is not one velocity at a side that is two. Without the refusal the assembled solver
    answered with wrong numbers."""
    _small(ops, drv)
    ops.mpm("antiLocking", "fbar")
    text = _refuses(ops, lambda: ops.mpm("debug", "affineCheck", 1.0e-3, 0.0, 0.0, 0.0, 0.0, 0.0),
                    "a linear velocity is not the same at both ends of a tie")
    assert _named(text, r"debug affineCheck\b", "WARNING"), text
    if drv == "explicit":
        ops.mpm("tie", "off")
        ops.mpm("debug", "affineCheck", 1.0e-3, 0.0, 0.0, 0.0, 0.0, 0.0)


# --------------------------------------------------------------------------- #
#  Classic Tcl                                                                #
# --------------------------------------------------------------------------- #

def test_t13_classic_tcl(tmp_path):
    """The command, its refusals, both orders, and the messages of the first step"""
    exe = _tcl_exe()
    if exe is None:
        pytest.skip("no OpenSees.exe (dist/bin or LADRUNO_TCL_EXE)")
    head = ["wipe", "model basic -ndm 2 -ndf 2", "nDMaterial ElasticIsotropic 1 %r %r" % (E, NU)]
    grid = ["mpm grid 1 -origin 0.0 0.0 -h %r -cells 6 5" % HC]
    body = "mpm body 1 box %s %s -ppc 2 -mat 1 -rho 1700.0"
    asks = [(0, "mpm tie x", "mpm tie -- define the grid first"), (1, None, None),
            (1, "mpm tie xz", USAGE), (1, "mpm tie", USAGE), (1, "mpm tie x y", NOTHING),
            (1, "mpm tie y", "mpm tie y -- mpm fix acts on ymin, and a tied side has no face"),
            (1, "mpm tie x", None),
            (1, "mpm fix xmax x", "mpm fix -- xmax is tied to xmin (mpm tie x): it is no longer a face"),
            (1, "mpm analyze 1 1.0e-4", "mpm tie " + TOO_HIGH % ("x", "xmin", "0.25", "xmax", "25", "1", "x")),
            (1, "mpm analyze 1 1.0e-4", "the ground at xmin is 0.25 higher than at xmax"),
            (1, "mpm tie off", None), (1, "mpm analyze 1 1.0e-4", None), (1, "mpm tie x", LATE),
            (1, "mpm reset; mpm tie x", None)]
    lines = [*head]
    for k, (has_grid, ask, _) in enumerate(asks):
        if ask is None:
            lines += [*grid, body % ("0.0 0.0", "1.25 1.0"), body % ("1.25 0.0", "1.5 0.75"), "mpm fix ymin xy",
                      "mpm gravity 0.0 -9.81"]
            continue
        lines += ['puts "ASK %d"' % k, "set bad [catch {%s}]" % ask,
                  'puts "ROW %d $bad %s"' % (k, "[mpm info tie]" if has_grid else "")]
    lines += [*head, *grid, body % ("0.125 0.0", "1.375 1.0"), "mpm fix ymin xy", "mpm gravity 0.0 -9.81", "mpm tie x",
              'puts "FIRST"', "mpm analyze 1 1.0e-4", 'puts "SECOND"', "mpm analyze 1 1.0e-4", 'puts "LAST"']
    out = _run_tcl(exe, lines, tmp_path)
    tied = False
    for k, (has_grid, ask, text) in enumerate(asks):
        if ask is None:
            continue
        said, row = re.search(r"ASK %d\n(.*?)ROW %d ([^\n]*)" % (k, k), out, re.S).groups()
        row = [float(q) for q in row.split()]
        assert row[0] == (text is not None), (ask, said)
        assert text is None or text in said, (ask, said)
        if text is None and "tie" in ask:
            tied = "off" not in ask
        assert row[1:] == ([float(tied), 0.0] if has_grid else []), ask
    first, second = (re.search(r"%s\n(.*?)%s" % w, out, re.S).group(1) for w in (("FIRST", "SECOND"), ("SECOND", "LAST")))
    assert _said(first) == ([_period("x", "1.5", "6")], [GAP % ("x", "0.25", "1", "x", "x")]), first
    assert _said(second) == ([], []), second
