"""WP-232n, WP-318, WP-319, WP-320 and WP-1435 in one engine: what no gate of one package can see.

test_ladruno_mpm_seam_tangent.py holds the seam with the tangent alone. Here:

- one restart pack carries the tie rows, the gaps and the tangent, and every older layout still restores;
- the load checks of WP-1435 use the active-node rule of the driver that runs (WP-318: mode A compares
  weights, the explicit drivers masses);
- the matrix-free step refuses a free FE DOF, which the assembled step admits since WP-232n;
- the refusal of a symmetric system offers `mpm tangent reduced` only where that would help;
- `mpm seam` reads or refuses each of its arguments;
- contact with WP-319's normal runs without WP-1435's old warning, beside tie rows, gaps and F-bar: every driver
  refuses one of the two kinds of row, one pack carries both, and the output file has WP-319's tallies.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ladruno_mpm_admission_harness import (  # noqa: E402
    HC, RHO, STEP, _analysis, _build, _l, _messages, _mode, _model, _named, _ops, _refused, _state, _try)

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


# --------------------------------------------------------------------------- #
#  Contact (WP-319) with the other packages                                   #
# --------------------------------------------------------------------------- #

FRICTION = r"mpm contact -- friction is not carried"
OTHER_NORMAL = "the run goes on with the closest-point contact normal"


def _tally(ops):
    q = _l(ops.mpm("debug", "contact"))
    assert len(q) == 22, q
    return q


def _pressed(ops):
    """The two blocks of the harness in DruckerPrager soil with `mpm opening closed` and F-bar, one on the other.
    The upper one comes down and slides while its top is pulled up for the first ten steps, so it opens and presses
    at the same time, and its gaps then close again: only there does `mpm opening` change the stresses."""
    _build(ops, "contact", mat=2)
    ops.mpm("opening", "closed")
    ops.mpm("antiLocking", "fbar")
    ops.mpm("velocity", 2, "uniform", 0.5, -0.5)
    ops.mpm("gridvel", "lid", "box", -0.1, 0.99, 1.1, 1.01, "v", "free", 0.5, "profile", 0.0, 1.0e-3,
            10 * STEP["contact"][1])


def _tie(ops):
    ops.node(FE, 0.55, 0.30)
    ops.fix(FE, 1, 1)
    ops.mpm("seam", "s", "-nodes", FE)


def _everything(ops):
    s = _state(ops)
    s["gap"] = _l(ops.mpm("particleData", "opening"))
    s["fbar"] = _l(ops.mpm("particleData", "antiLocking"))
    s["contact"] = _tally(ops)
    s["rows"] = _l(ops.mpm("debug", "contact", "rows"))
    return s


def _acts(s):
    """Contact, the gaps and F-bar all take part: a combination that never happens tests nothing."""
    q = s["contact"]
    assert q[10] > 0.0 and q[11] > 0.0 and q[17] != 0.0, q
    assert max(s["gap"]) > 1.0e-4 and 1.0 in s["fbar"]


def test_a_contact_run_warns_about_nothing(ops):
    """WP-1435 warned at every contact row, because of the normal that WP-319 replaced (#1330)."""
    _build(ops, "contact")
    for _ in range(2):
        err, text = _try(lambda: ops.mpm("analyze", *STEP["contact"]))
        assert err is None and _messages(text) == [], text
    assert _tally(ops)[10] == 2.0 * STEP["contact"][0]


def test_the_two_kinds_of_warning_are_each_said_once(ops):
    """WP-319 says where a `fix` face takes the friction, WP-1435 names the ignored control. Neither uses up the
    other's turn, and `mpm reset` brings back both."""
    _model(ops)
    opt = ("-ppc", 2, "-mat", 1, "-rho", RHO)
    ops.mpm("body", 1, "box", 0.0, 0.0, 1.5, 0.5 * HC, *opt)
    ops.mpm("body", 2, "box", 0.5, 0.5 * HC, 1.0, 0.5 * HC + 0.5, *opt)
    ops.mpm("contact", 1, 2, "-mu", 0.3)
    ops.mpm("fix", "ymin", "y")
    ops.mpm("gravity", 2.0, -9.81)
    ops.mpm("tangent", "reduced")
    for _ in range(2):
        said = []
        for _ in range(2):
            err, text = _try(lambda: ops.mpm("analyze", *STEP["contact"]))
            assert err is None, text
            said.append([len(_named(text, w, "WARNING")) for w in (FRICTION, r"mpm tangent reduced")])
        assert said == [[1, 1], [0, 0]]
        ops.mpm("reset")
        ops.setTime(0.0)


def test_f_bar_the_gaps_and_contact_on_threads(ops):
    """The same bits on 1, 2 and 4 threads."""
    hw = int(ops.ladrunoThreads(4))
    out = {}
    try:
        for n in [k for k in (1, 2, 4) if k <= max(hw, 1)]:
            ops.ladrunoThreads(n)
            _pressed(ops)
            ops.mpm("analyze", *STEP["contact"])
            out[n] = _everything(ops)
    finally:
        ops.ladrunoThreads(1)
    _acts(out[1])
    assert all(s == out[1] for s in out.values())


@pytest.mark.parametrize("off", [("opening", "off"), ("antiLocking", "off"), ("contact", "-clear")], ids=lambda c: c[0])
def test_each_of_the_three_changes_the_run(ops, off):
    """None of F-bar, the gaps and contact is dropped when the other two are there."""
    ends = []
    for c in (None, off):
        _pressed(ops)
        if c:
            ops.mpm(*c)
        ops.mpm("analyze", *STEP["contact"])
        ends.append(_state(ops)["sig"])
    scale = max(map(abs, ends[0]))
    assert max(abs(a - b) for a, b in zip(*ends)) > 1.0e-6 * scale


@pytest.mark.parametrize("ask", [7, 8, 9, 10, CURRENT])
@pytest.mark.parametrize("seam", [False, True], ids=["contact", "contact-and-a-tie"])
def test_a_pack_with_contact_rows(ops, ask, seam, tmp_path):
    """An explicit run with contact, F-bar and gaps, saved in the middle. A pack that holds the gaps (9 and
    above) is written as asked, with a tie row too. Every version brings the contact row back. The tallies 16 to
    21 come back from version 11 only; an older pack says once that its run had another contact normal. The motion
    goes on bit for bit."""
    db, dt = str(tmp_path / "db"), STEP["contact"][1]
    _pressed(ops)
    ops.mpm("analyze", 10, dt)
    if seam:
        if ask < 8:
            pytest.skip("a version below 8 is refused with a seam row (test_ladruno_mpm_seam.py)")
        _tie(ops)
    ops.mpm("debug", "packVersion", ask)
    ops.database("File", db)
    err, text = _try(lambda: ops.save(1))
    assert err is None, text
    written = ask if ask >= 9 else CURRENT
    assert len(_named(text, "writing version %d" % CURRENT, "WARNING")) == int(written != ask), text
    mid = _everything(ops)
    if seam:
        ops.mpm("seam", "s", "-remove")
    ops.mpm("analyze", 10, dt)
    end = _everything(ops)
    _acts(end)

    err, text = _restored(ops, db, 1)
    assert err is None, text
    said = _named(text, OTHER_NORMAL, "WARNING")
    assert len(said) == int(written < CURRENT) and "tangent" not in text, text
    assert all("version %d is older than 11 and carries 1 contact row(s)" % written in s for s in said), text
    got = _everything(ops)
    if written < CURRENT:
        assert got["contact"] == mid["contact"][:16] + [0.0] * 6
        mid.pop("contact"), got.pop("contact")
    assert got == mid
    if seam:                                             # the refusal shows that the tie row came back
        text = _refused(ops, lambda: ops.mpm("analyze", 1, dt), "seam")
        ops.mpm("seam", "s", "-remove")
    err, text = _try(lambda: ops.mpm("analyze", 10, dt))
    assert err is None and _messages(text) == [], text
    got = _everything(ops)
    if written < CURRENT:                                # the cumulative ones count from the restore
        assert got["contact"][:16] == end["contact"][:16] and got["contact"][17] != end["contact"][17]
        end.pop("contact"), got.pop("contact")
    assert got == end


@pytest.mark.parametrize("drv", ["explicit", *MODE_A])
def test_a_tie_row_and_a_contact_row_in_one_model(ops, drv):
    """No driver honours both kinds of row. The refusal names the one that this driver cannot honour, and the run
    starts when that one is gone. Matrix-free honours neither."""
    _build(ops, drv, stack=True)
    _tie(ops)
    ops.mpm("contact", 1, 2, "-mu", 0.3)
    _analysis(ops, drv)
    go = lambda: ops.mpm("analyze", *STEP[drv])          # noqa: E731
    bad = {"explicit": ["seam"], "implicit": ["contact"], "quasiStatic": ["contact"]}.get(drv, ["contact", "seam"])
    for word in bad:
        text = _refused(ops, go, word)
        assert _named(text, r"mpm contact|mpm seam|FE-MPM seam", "ERROR"), text
        ops.mpm(*(("contact", "-clear") if word == "contact" else ("seam", "s", "-remove")))
    err, text = _try(go)
    assert err is None, text
    assert _l(ops.mpm("debug", "contact", "rows")) == ([1.0, 2.0, 0.3] if drv == "explicit" else [])
    assert _l(ops.mpm("debug", "seam"))[1] == float(drv in ("implicit", "quasiStatic"))


def test_the_output_file_of_a_contact_run_with_gaps_and_f_bar(ops, tmp_path):
    """WP-319's two series are in the file of a run that is restored from a version 10 pack, and equal the tallies
    of `mpm debug contact` at each output. They start at 0 there."""
    h5py = pytest.importorskip("h5py")
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "Ladruno_scripts" / "ladruno_recorder_tests"))
    import ladruno_format as lf

    db, out, dt = str(tmp_path / "db"), tmp_path / "run.ladruno", STEP["contact"][1]
    _pressed(ops)
    ops.mpm("units", "m", "N", "s")
    ops.mpm("analyze", 10, dt)
    ops.mpm("debug", "packVersion", 10)
    ops.database("File", db)
    ops.save(1)
    err, text = _restored(ops, db, 1)
    assert err is None, text
    ops.mpm("units", "m", "N", "s")
    ops.mpm("output", str(out), "-every", 1)
    want = [_tally(ops)]
    assert want[0][10] == 10.0 and want[0][16:] == [0.0] * 6
    for _ in range(10):
        ops.mpm("analyze", 1, dt)
        want.append(_tally(ops))
    ops.mpm("output", "-close")
    assert lf.validate(str(out)) == []
    with h5py.File(out, "r") as f:
        on = f["MODEL_STAGE[0]/RESULTS/ON_DOMAIN"]
        got = {k: on[k]["DATA"][:, 0, :].tolist() for k in ("contactWork", "contactDissipation", "contactFallback")}
    assert want[-1][17] != 0.0
    assert got == {"contactWork": [[q[9], q[13]] for q in want], "contactDissipation": [q[16:18] for q in want],
                   "contactFallback": [q[18:21] for q in want]}
