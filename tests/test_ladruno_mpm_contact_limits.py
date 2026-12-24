"""WP-319 (program #1075): the known limits of the contact normal that a user can walk into, as tests.

Texts: A5.2 and A5.5 of tests/mpm_contact_interface.md, section 14 of Ladruno_implementation/319_mpm_contact_normal.md.
Each limit is a strict xfail with its issue and its number, beside the same deck where the rule works. When a limit is
repaired its test fails, and the texts and the guide change with it. Decks: tests/mpm_contact_normal_decks.py. This file
is apart from the gate files so that their mutant floors do not move; no mutant is scored here.

Always on: the ledge and the long particles. The round piles need LADRUNO_MPM_GATES=1.
"""
from __future__ import annotations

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

pytestmark = pytest.mark.zone_a
long_deck = pytest.mark.skipif(os.environ.get("LADRUNO_MPM_GATES") != "1",
                               reason="long WP-319 deck: set LADRUNO_MPM_GATES=1 (the warrant)")

ISSUE_LEDGE = "issue to be opened"
ISSUE_ASPECT = "issue to be opened"
ISSUE_CORNER = "#1480"

DEPTH = 0.1                   # N12's: faces overlap by at most 0.1 h
PASSES = 0.02                 # the sheet with long particles
BAND = 0.03                   # N17's, for the piles
F2, F4, F8 = (0.25,) * 2, (0.25,) * 4, (0.25,) * 8


def _miss(issue, text):
    return pytest.mark.xfail(strict=True, raises=AssertionError, reason=f"known limit ({issue}): {text}")


def _build(d):
    try:
        from _testbed import ops
    except Exception as exc:  # pragma: no cover - environment
        pytest.skip(f"opensees module not importable: {exc}")
    if not hasattr(ops, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
    for name, args in D.commands(d):
        getattr(ops, name)(*args)
    D.require_amendment3(ops)
    return ops


def _x(ops):
    return np.array([float(c) for c in ops.mpm("particleData", "x")])


def _fall(d):
    ops = _build(d)
    ops.mpm("analyze", d.steps, d.dt)
    x = _x(ops)
    assert np.isfinite(x).all()
    return x, D.mean_disp(d, x) / d.slide


# --------------------------------------------------------------------------- #
#  A ledge thinner than a quarter of the two particle widths together          #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("fine", [
    pytest.param(0.5, id="ratio 1"), pytest.param(0.25, id="ratio 2"),
    pytest.param(0.125, id="ratio 4", marks=_miss(
        ISSUE_LEDGE, "the sheet falls 3.13 cells in 0.25 s, freely, through one full column of particles"))])
@pytest.mark.parametrize("basis", ["gimp", "linear"])
def test_a_ledge_of_one_column_stops_a_sheet_between_two_rollers(basis, fine):
    """A sheet of 0.5-cell particles meets a ledge that is one column of the block's particles wide, after a fall of half
    a cell. Every node holds x, so A5.2 decides alone: the bodies count as flat while the ledge is shorter than a quarter
    of the two particle widths together, and a full column is that short once the sizes differ by more than 3 to 1. The
    sheet may go at most 0.1 h into the ledge (N12)."""
    drop = 0.5
    d = D.channel_ledge(basis, (0.5,), (fine, 0.5), drop)
    ops = _build(d)
    q = d.arrays()
    low, top = q["body"] == 1, q["body"] == 2
    first, deepest = None, 0.0
    for k in range(d.steps):
        ops.mpm("analyze", 1, d.dt)
        if first is None and ops.mpm("debug", "contact")[3] > 0.0:
            first = k + 1
        if k % 5 == 4:                       # the sheet's lowest face against the block's highest one, in cells
            y = _x(ops).reshape(-1, 2)[:, 1]
            deepest = max(deepest, float((y + q["lp"][:, 1])[top].max() - (y - q["lp"][:, 1])[low].min()) / d.h)
    t1 = math.sqrt(2.0 * drop * d.h / D.G)
    print(f"\nledge {basis}, size ratio {0.5 / fine:g}: first corrected step {first}, the faces meet at {t1 / d.dt:.0f}; "
          f"the faces overlap by {deepest:.3f} h at most, {d.slide / d.h - drop:.3f} h in free fall")
    assert deepest <= DEPTH, deepest


# --------------------------------------------------------------------------- #
#  Particles longer along the contact face than across it                      #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("long", [
    pytest.param(1.0, id="square"),
    pytest.param(2.0, id="twice as long", marks=_miss(
        ISSUE_ASPECT, "fall over free fall 0.056 (gimp), 0.091 (bspline2)"))])
@pytest.mark.parametrize("basis", ["gimp", "bspline2"])
def test_a_sheet_passes_the_edge_of_its_neighbour(basis, long):
    """N17 i's half sheet, without friction, starts with its lower end at the block's upper edge and falls past it: two
    columns of 0.25 cell on the plane, four in the block. `long`: length along the face over width across it."""
    d = D.graded_sheet(basis, F2, F4, long=long)
    s = _fall(d)[1]
    print(f"\nsheet {basis}, particles {long:g} times as long as wide: fall {s:.4f} of the free fall")
    assert abs(s - 1.0) <= PASSES, s


# --------------------------------------------------------------------------- #
#  Round piles                                                                 #
# --------------------------------------------------------------------------- #
PILES = {
    "quarter, radius 2 cells, 4 per cell, clearance 0.3 h, bspline3": lambda: D.graded_pile("bspline3", F8, F8, 0.3),
    "full, N17 f's pile, gimp": lambda: D.unfold(D.pile3("gimp", T=0.1))}


@long_deck
@pytest.mark.parametrize("name", [
    pytest.param(n, marks=_miss(ISSUE_CORNER, f"fall over free fall {v}")) for n, v in zip(PILES, (0.066, 0.017))])
def test_a_round_pile_falls_through_its_hole_without_friction(name):
    """The first falls freely with 2 particles per cell. The second is N17 f's quarter pile, which falls freely in all
    four bases, with its mirror images in place of the two symmetry planes."""
    d = PILES[name]()
    x, s = _fall(d)
    D.collar_stays(d, x)
    print(f"\nround pile, {name}: fall {s:.4f} of the free fall")
    assert abs(s - 1.0) <= BAND, s
