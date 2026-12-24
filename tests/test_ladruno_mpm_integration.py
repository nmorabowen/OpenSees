"""WP-232n, WP-318, WP-320 and WP-1435 in one engine: what no gate of one package can see.

test_ladruno_mpm_seam_tangent.py holds the seam with the tangent alone. Here:

- one restart pack carries the tie rows, the gaps and the tangent, and every older layout still restores;
- the load checks of WP-1435 use the active-node rule of the driver that runs (WP-318: mode A compares
  weights, the explicit drivers masses);
- the matrix-free step refuses a free FE DOF, which the assembled step admits since WP-232n;
- the refusal of a symmetric system offers `mpm tangent reduced` only where that would help;
- `mpm seam` reads or refuses each of its arguments.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ladruno_mpm_admission_harness import (  # noqa: E402
    HC, RHO, STEP, _analysis, _build, _l, _mode, _model, _named, _ops, _refused, _state, _try)

pytestmark = pytest.mark.zone_a

FE = 100
CURRENT = 11                                             # the pack version this build writes
TANGENT = 10                                             # the first one with `mpm tangent`


@pytest.fixture
def ops():
    o = _ops()
    _build(o, "implicit")
    for c in (("tangent", "full"), ("opening", "off"), ("debug", "seam")):
        if _try(lambda: o.mpm(*c))[0] is not None:       # noqa: B023
            pytest.skip("this opensees build has no `mpm %s`" % " ".join(c))
    yield o
    o.wipe()


# --------------------------------------------------------------------------- #
#  The restart pack                                                           #
# --------------------------------------------------------------------------- #

def _pulled(ops, drv="quasiStatic", seam=False, opening=False, tangent="full"):
    """The block of the harness, its top pulled up. Under `mpm opening closed` it is DruckerPrager and opens.
    A tie holds one point of it; without the tie an open block is a mechanism, so every node is moved then,
    in proportion to its height."""
    _build(ops, drv, mat=2 if opening else 1)
    if opening:
        ops.mpm("opening", "closed")
    if drv != "explicit":
        ops.mpm("tangent", tangent)
    n, dt = STEP[drv]
    if opening and not seam:
        ops.mpm("gridvel", "all", "box", -0.1, -0.1, 2.1, 1.1, "affine", 0.0, 0.0, 0.0, 0.01 / (n * dt),
                "ref", 0.0, 0.0)
    else:
        ops.mpm("gridvel", "lid", "box", -0.1, 0.99, 1.1, 1.01, "v", "free", 0.004 / (n * dt))
    if seam:
        ops.node(FE, 0.55, 0.55)
        ops.fix(FE, 1, 1)
        ops.mpm("seam", "s", "-nodes", FE)
    _analysis(ops, drv)


def _all(ops, seam):
    s = _state(ops)
    s["gap"] = _l(ops.mpm("particleData", "opening"))
    if seam:
        s["tie"] = _l(ops.mpm("debug", "seam", "ties"))[4:17]          # K, s, lambda, g, t
    return s


def _restored(ops, db, tag):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.database("File", db)
    return _try(lambda: ops.restore(tag))


@pytest.mark.parametrize("tangent", ["full", "reduced"])
def test_one_pack_carries_the_rows_the_gaps_and_the_tangent(ops, tangent, tmp_path):
    """Saved in the middle of a run that uses all three. The restored run ends on the bits of the other."""
    db = str(tmp_path / "db")
    _pulled(ops, seam=True, opening=True, tangent=tangent)
    dt = STEP["quasiStatic"][1]
    ops.mpm("analyze", 1, dt)
    ops.database("File", db)
    err, text = _try(lambda: ops.save(1))
    assert err is None and _named(text, "restart pack") == [], text
    saved = _all(ops, True)
    ops.mpm("analyze", 1, dt)
    end = _all(ops, True)
    assert max(saved["gap"]) > 0.0 and any(saved["tie"][1:3])
    err, text = _restored(ops, db, 1)
    assert err is None and _named(text, "restart pack") == [], text
    assert int(ops.mpm("info", "tangent")) == int(tangent == "full")
    assert _l(ops.mpm("particleData", "opening")) == saved["gap"]
    _analysis(ops, "quasiStatic")
    ops.mpm("analyze", 1, dt)
    assert _all(ops, True) == end


@pytest.mark.parametrize("ask,seam,opening,written", [
    (7, False, False, 7), (8, False, False, 8), (9, False, False, 9), (10, False, False, 10),
    (CURRENT, False, False, CURRENT),
    (8, True, False, 8), (9, True, False, 9), (9, False, True, 9), (9, True, True, 9),
    (10, True, True, 10),
    (7, False, True, CURRENT), (8, True, True, CURRENT)])
def test_every_older_pack_restores(ops, ask, seam, opening, written, tmp_path):
    """The layouts are 7 + the tie rows (8) + the gaps (9) + the tangent (10) + the contact tallies (11).
    A version that cannot hold what the host has is not written: the current one is, with a WARNING. Below 10
    mode A restores with `reduced`, and says so."""
    db = str(tmp_path / "db")
    _pulled(ops, seam=seam, opening=opening, tangent="reduced")
    dt = STEP["quasiStatic"][1]
    ops.mpm("analyze", 1, dt)
    ops.mpm("debug", "packVersion", ask)
    ops.database("File", db)
    err, text = _try(lambda: ops.save(1))
    assert err is None, text
    assert len(_named(text, "writing version %d" % CURRENT, "WARNING")) == int(written != ask), text
    ops.mpm("analyze", 1, dt)
    end = _all(ops, seam)
    assert (max(end["gap"]) > 0.0) == opening
    err, text = _restored(ops, db, 1)
    assert err is None, text
    said = _named(text, "carries no tangent setting", "WARNING")
    assert len(said) == int(written < TANGENT), text
    assert all("version %d carries" % written in s for s in said), text
    _analysis(ops, "quasiStatic")
    ops.mpm("analyze", 1, dt)
    assert _all(ops, seam) == end


@pytest.mark.parametrize("ask", [7, 8, 9, 10, CURRENT])
def test_an_older_explicit_pack_brings_no_warning_about_the_tangent(ops, ask, tmp_path):
    """The explicit step has no matrix: the restore must not set `reduced`, which `mpm analyze` would then
    warn about as a setting that the user never gave."""
    db = str(tmp_path / "db")
    _pulled(ops, "explicit")
    dt = STEP["explicit"][1]
    ops.mpm("analyze", 5, dt)
    ops.mpm("debug", "packVersion", ask)
    ops.database("File", db)
    ops.save(1)
    ops.mpm("analyze", 5, dt)
    end = _state(ops)
    err, text = _restored(ops, db, 1)
    assert err is None and "tangent" not in text, text
    err, text = _try(lambda: ops.mpm("analyze", 5, dt))
    assert err is None and "tangent" not in text, text
    assert _state(ops) == end


@pytest.mark.parametrize("v", [0, CURRENT + 1])
def test_an_unknown_layout_is_refused(ops, v):
    text = _refused(ops, lambda: ops.mpm("debug", "packVersion", v), "version")
    assert "known: 1 to %d" % CURRENT in text, text


# --------------------------------------------------------------------------- #
#  The load checks and the mass cut-off                                       #
# --------------------------------------------------------------------------- #

def _light_and_dense(ops, drv, dense=True):
    """A light block under the grid's top face and, 0.5 m away, one a thousand times denser. The cut-off
    lies between the two: by mass no node of the light block is active, by weight every one is."""
    _model(ops)
    _mode(ops, drv)
    opt = ("-ppc", 2, "-mat", 1, "-rho")
    ops.mpm("body", 1, "box", 0.0, 0.0, 0.5, 1.0, *opt, RHO)
    if dense:
        ops.mpm("body", 2, "box", 1.0, 0.0, 1.5, 0.5, *opt, 1000.0 * RHO)
    ops.mpm("massCutoff", 1.0e-2)
    ops.mpm("fix", "ymin", "xy")


MODE_A = ["implicit", "quasiStatic", "mfImplicit", "mfQuasiStatic"]


@pytest.mark.parametrize("dense", [False, True], ids=["alone", "beside-a-dense-body"])
@pytest.mark.parametrize("drv", ["implicit", "quasiStatic"])
def test_a_traction_on_a_light_body_acts_in_mode_a(ops, drv, dense):
    """R7 of WP-1435 counts the load that reaches active nodes, by the rule of the step."""
    _light_and_dense(ops, drv, dense)
    ops.mpm("traction", "q", "ymax", 0.0, 0.9, 0.5, 1.1, 0.0, -1000.0)
    _analysis(ops, drv)
    x = _state(ops)["x"]
    err, text = _try(lambda: ops.mpm("analyze", *STEP[drv]))
    assert err is None and _named(text, "traction") == [], text
    y = _state(ops)["x"]
    assert max(a - b for a, b in zip(x[1:64:2], y[1:64:2])) > 1.0e-5, "the load did not act"


def test_a_traction_on_a_light_body_is_refused_in_route_s(ops):
    """The explicit drivers keep the nodal mass, and so does their check: the load would act on nodes that
    the step leaves out."""
    _light_and_dense(ops, "explicit")
    ops.mpm("traction", "q", "ymax", 0.0, 0.9, 0.5, 1.1, 0.0, -1000.0)
    text = _refused(ops, lambda: ops.mpm("analyze", 1, 1.0e-3), "traction")
    assert "99 % is required" in text, text


@pytest.mark.parametrize("drv", ["explicit", *MODE_A])
def test_a_box_over_a_light_body_holds_nodes(ops, drv):
    """R4 of WP-1435: `none of its grid nodes carries mass` is said where it is true."""
    _light_and_dense(ops, drv)
    ops.mpm("gridvel", "lid", "box", -0.1, 0.99, 0.6, 1.01, "v", "free", -0.05)
    _analysis(ops, drv)
    x = _state(ops)["x"]
    n, dt = STEP[drv]
    err, text = _try(lambda: ops.mpm("analyze", n, dt / 10 if drv == "explicit" else dt))
    assert err is None, text
    said = _named(text, "gridvel", "WARNING")
    assert len(said) == int(drv == "explicit"), text
    moved = max(abs(a - b) for a, b in zip(x[1:64:2], _state(ops)["x"][1:64:2]))
    assert (moved > 0.0) == (drv != "explicit"), moved


# --------------------------------------------------------------------------- #
#  The matrix-free step and the FE domain                                     #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("drv", ["mfImplicit", "mfQuasiStatic"])
@pytest.mark.parametrize("where", [(0.55, 0.55), (5.0, 5.0)], ids=["inside", "far-away"])
def test_matrix_free_refuses_a_free_fe_dof(ops, drv, where):
    _build(ops, drv)
    ops.node(FE, *where)
    ops.fix(FE, 1, 0)
    _analysis(ops, drv)
    text = _refused(ops, lambda: ops.mpm("analyze", *STEP[drv]), "free FE DOF")
    assert "matrixFree implicit mode has no FE-MPM seam (free FE DOF: " in text, text
    assert "use default direct mode A for coupled FE-MPM" in text, text
    ops.fix(FE, 0, 1)
    err, text = _try(lambda: ops.mpm("analyze", *STEP[drv]))
    assert err is None, text


# --------------------------------------------------------------------------- #
#  A symmetric system                                                         #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("opening,tangent,refused,offers", [
    (False, "full", True, True), (False, "reduced", False, False),
    (True, "full", True, False), (True, "reduced", True, False)])
def test_a_symmetric_system(ops, opening, tangent, refused, offers):
    """`mpm opening closed` makes the matrix unsymmetric under both settings of `mpm tangent`, so its
    refusal does not send the user to `reduced`."""
    _pulled(ops, opening=opening, tangent=tangent)
    ops.system("ProfileSPD")
    go = lambda: ops.mpm("analyze", 1, 0.25)             # noqa: E731
    if not refused:
        err, text = _try(go)
        assert err is None, text
        return
    text = _refused(ops, go, "unsymmetric")
    assert ("mpm tangent reduced" in text) == offers, text
    assert opening == bool(re.search(r"\bopening\b", text)) and "UmfPack" in text, text


# --------------------------------------------------------------------------- #
#  The arguments of `mpm seam`                                                #
# --------------------------------------------------------------------------- #

def _seam_deck(ops):
    _build(ops, "implicit")
    ops.node(FE, 0.55, 0.55)
    ops.fix(FE, 1, 1)


EMPTY = {"seam <name>": ("", "-nodes", FE), "seam <option>": ("s", "-nodes", FE, "-free", ""),
         "seam -nodes <tag>": ("s", "-nodes", ""), "seam -dofs <d>": ("s", "-nodes", FE, "-dofs", ""),
         "seam -k <auto | K>": ("s", "-nodes", FE, "-k", ""),
         "seam -alpha <a>": ("s", "-nodes", FE, "-alpha", ""),
         "seam -enforce <penalty | al>": ("s", "-nodes", FE, "-enforce", "")}


@pytest.mark.parametrize("slot", EMPTY)
def test_an_empty_text_in_a_seam_command_is_refused(ops, slot):
    _seam_deck(ops)
    text = _refused(ops, lambda: ops.mpm("seam", *EMPTY[slot]), "empty")
    assert slot in text, text
    assert _l(ops.mpm("debug", "seam"))[1:3] == [0.0, 0.0], "refused, and a row is there"


@pytest.mark.parametrize("args,stray", [(("s", "-nodes", FE, "stray"), "stray"),
                                        (("s", "-nodes", FE, "-k", "auto", 7.5), "7.5"),
                                        (("s", "-nodes", FE, "-k", 1.0e6, 2.0e6), "2000000"),
                                        (("s", "-nodes", FE, "-free", 101), "101"),
                                        (("s", "-nodes", FE, "-enforce", "al", "penalty"), "penalty")])
def test_a_stray_value_in_a_seam_command_is_named(ops, args, stray):
    _seam_deck(ops)
    text = _refused(ops, lambda: ops.mpm("seam", *args), "seam")
    assert "argument(s) not understood: `%s" % stray in text, text
    assert _l(ops.mpm("debug", "seam"))[1:3] == [0.0, 0.0], "refused, and a row is there"


@pytest.mark.parametrize("args,says", [(("s", "-nodes", FE, "-kk", 1.0), "unknown option '-kk'"),
                                       (("s", "-nodes", FE, "-rot"), "rotation ties are not offered"),
                                       (("s", "-nodes", FE, "-k", 0.0), "-k needs `auto` or a positive"),
                                       (("s", "-dofs", 1), "seam <name> -nodes")])
def test_the_seams_own_refusals_keep_their_words(ops, args, says):
    _seam_deck(ops)
    assert says in _refused(ops, lambda: ops.mpm("seam", *args), "seam")


@pytest.mark.parametrize("scale", ["", "abc"])
def test_seam_check_takes_a_number(ops, scale):
    """An empty scale was read as 0."""
    _seam_deck(ops)
    ops.mpm("seam", "s", "-nodes", FE)
    _refused(ops, lambda: ops.mpm("debug", "seamCheck", scale), "seamCheck")
