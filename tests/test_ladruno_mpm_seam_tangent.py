"""WP-232n with WP-318: the FE-MPM seam and the exact mode-A tangent in one engine.

Normative text: tests/mpm_seam_interface.md, section 14. Each work package has its own gates
(test_ladruno_mpm_seam.py, test_ladruno_mpm_modea_tangent.py). This file holds only what neither can see:

- the restart pack carries the seam rows and the tangent setting; a version-8 pack has the rows alone;
- `-k auto` reads a stiffness that `mpm tangent` does not touch;
- the tie and the step checks use the cut-off of the particles, which compares weights, so a denser body
  elsewhere changes neither;
- a seam deck on a symmetric system is refused by default, after the tie-row refusals;
- `mpm reset` keeps the rows and the setting.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.zone_a

sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_ladruno_mpm_seam as S  # noqa: E402

FE, N0_SCALE = S.FE, S.SCALE
WARN = "carries no tangent setting"
FIELDS = ("x", "sig", "F")


@pytest.fixture
def ops(capfd):
    o = S._ops()
    try:
        o.mpm("tangent", "full")
    except Exception:
        pass
    if "unknown sub-command" in capfd.readouterr().err:
        pytest.skip("this opensees build has no `mpm tangent` command (WP-318)")
    yield o
    o.wipe()


def _model(ops, tangent, row=True, system="UmfPack"):
    """A 3 x 3 block (4 particles a cell, gimp) under its weight, with a tied FE node that carries a load.
    Quasi-static, Newton to 1e-10 kN: the strains reach a few per cent, where the two matrices differ."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, 1000.0, 0.25, 1.0)
    ops.mpm("grid", S.TAG, "-origin", 0.0, 0.0, "-h", 1.0, "-cells", 5, 5, "-basis", "gimp")
    ops.mpm("mode", "quasiStatic")
    ops.mpm("tangent", tangent)
    ops.mpm("body", 1, "box", 1.0, 0.0, 4.0, 3.0, "-ppc", 2, "-mat", 1, "-rho", 1.0)
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("gravity", 0.0, -9.81)
    ops.timeSeries("Linear", 1)
    ops.mpm("timeSeries", 1)
    ops.node(FE, 2.2, 2.6)
    if row:
        ops.mpm("seam", "s", "-nodes", FE)
    ops.pattern("Plain", 1, 1)
    ops.load(FE, 8.0, -20.0)
    _solver(ops, system)


def _solver(ops, system="UmfPack"):
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system(system)
    ops.test("NormUnbalance", 1e-10, 40)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.125)
    ops.analysis("Static")


def _state(ops):
    out = {f: S._as_list(ops.mpm("particleData", f)) for f in FIELDS}
    out["u"] = [ops.nodeDisp(FE, d) for d in (1, 2)]
    ties = S._as_list(ops.mpm("debug", "seam", "ties"))
    out["tie"] = ties[4:17]                       # K, s, lambda, g, t: the tags are labels
    return out


@pytest.mark.parametrize("tangent", ["full", "reduced"])
def test_pack_holds_the_rows_and_the_setting(ops, tangent, tmp_path, capfd):
    """Saved at step 4 of 8 in the current layout and in version 8. The current one goes on with the bits of
    the run without a restart, under both settings. Version 8 brings the row back, warns once and goes on
    with `reduced`: with the same bits if that was the setting, else with the same answer."""
    db = str(tmp_path / "db")
    _model(ops, tangent)
    ops.mpm("analyze", 4, 0.125)
    ops.database("File", db)
    ops.save(1)
    ops.mpm("debug", "packVersion", 8)
    ops.save(2)
    ops.mpm("analyze", 4, 0.125)
    ref = _state(ops)
    assert max(abs(v) for v in ref["tie"][1:3]) > 0.0 and abs(ref["u"][1]) > 0.02
    for tag, setting in ((1, int(tangent == "full")), (2, 0)):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.database("File", db)
        capfd.readouterr()
        ops.restore(tag)
        err = capfd.readouterr().err
        assert err.count(WARN) == (tag == 2), err
        assert "version 8 carries" in err or tag == 1, err
        assert int(ops.mpm("info", "tangent")) == setting
        _solver(ops)
        ops.mpm("analyze", 4, 0.125)
        assert S._as_list(ops.mpm("debug", "seam"))[1:3] == [1.0, 1.0]
        got = _state(ops)
        if setting == int(tangent == "full"):
            assert got == ref
        else:
            assert S._rel(got["u"], ref["u"]) <= 1e-8 and S._rel(got["tie"], ref["tie"]) <= 1e-8
            assert S._rel(got["x"], ref["x"]) <= 1e-8


def test_an_unknown_pack_version_is_refused(ops, capfd):
    """8, 9 (`mpm opening`, WP-320), 10, 11 (the contact tallies, WP-319), 12 (`mpm baseAcceleration`, #1639) and 13
    (`mpm tie`, #1669) are known; the next number is not."""
    _model(ops, "full", row=False)
    for v in (8, 9, 10, 11, 12, 13):
        ops.mpm("debug", "packVersion", v)
    capfd.readouterr()
    with pytest.raises(Exception):
        ops.mpm("debug", "packVersion", 14)
    err = capfd.readouterr().err
    assert "version 14 is not a version this build knows" in err and "known: 1 to 13" in err, err


def test_pack_asked_below_8_before_the_row(ops, tmp_path, capfd):
    """Version 7 is asked for, then a row is added: the save writes the current layout and says so. Version 8
    would hold the row and lose the setting."""
    _model(ops, "full", row=False)
    ops.mpm("seam", "off", "-nodes", FE, "-free")
    ops.fix(FE, 1, 1)
    ops.mpm("analyze", 1, 0.125)
    ops.mpm("seam", "off", "-remove")
    ops.mpm("debug", "packVersion", 7)
    ops.mpm("seam", "s", "-nodes", FE)
    db = str(tmp_path / "db")
    ops.database("File", db)
    capfd.readouterr()
    ops.save(1)
    err = capfd.readouterr().err
    assert "seam rows need version 8: writing version 13" in err, err
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.database("File", db)
    ops.restore(1)
    assert WARN not in capfd.readouterr().err and int(ops.mpm("info", "tangent")) == 1
    _solver(ops)
    ops.mpm("analyze", 1, 0.125)
    assert S._as_list(ops.mpm("debug", "seam"))[1:3] == [1.0, 1.0]


def test_k_auto_does_not_see_the_setting(ops):
    """A row born at step 5, on strained particles: K has the same bits under both settings when the
    state it is born in has."""
    K = {}
    for tangent in ("full", "reduced"):
        _model(ops, "reduced", row=False)
        ops.mpm("seam", "off", "-nodes", FE, "-free")
        ops.fix(FE, 1, 1)
        ops.mpm("analyze", 4, 0.125)
        ops.mpm("seam", "off", "-remove")
        ops.mpm("tangent", tangent)
        ops.mpm("seam", "s", "-nodes", FE)
        t, = S._parse_check(S._as_list(ops.mpm("debug", "seamCheck", N0_SCALE)))
        K[tangent] = (t["K"], t["ids"], t["N"])
    assert K["full"] == K["reduced"] and K["full"][0] > 0.0


def _light(ops, dense, **kw):
    """The harness of section 8 of the interface: one particle of 1 t a cell; `dense` adds a body of 100 t a
    cell, five cells away."""
    S._deck(ops, cells=(12, 3), **kw)
    if dense:
        ops.mpm("body", 9, "box", 9.0, 0.0, 12.0, 3.0, "-ppc", 1, "-mat", 1, "-rho", 100.0)
    ops.mpm("fix", "ymin", "xy")


@pytest.mark.parametrize("basis", ["linear", "gimp", "bspline2"])
def test_a_dense_body_elsewhere_leaves_the_tie_alone(ops, basis):
    got = {}
    for dense in (False, True):
        _light(ops, dense, basis=basis)
        ops.mpm("seam", "s", "-nodes", FE)
        got[dense], = S._parse_check(S._as_list(ops.mpm("debug", "seamCheck", N0_SCALE)))
    assert got[True] == got[False] and got[True]["M"] >= 4


@pytest.mark.parametrize("dense", [False, True])
def test_a_dense_body_elsewhere_hides_no_untied_node(ops, dense, capfd):
    """The step check (d) of the interface, section 4.3: a free FE node inside the light body, in no row."""
    _light(ops, dense)
    S._analysis(ops)
    S._refused(ops, capfd, "FE node 100 (dof 1 free) lies inside the particles at step 1", "analyze", 1, 0.01)
    ops.mpm("seam", "s", "-nodes", FE, "-free")
    ops.fix(FE, 1, 1)
    assert ops.mpm("analyze", 1, 0.01) in (0, None)
    assert S._as_list(ops.mpm("debug", "seam"))[4] == 1.0       # the free-row node counts as inside


def test_symmetric_system_with_a_tie(ops, capfd):
    """`full` on ProfileSPD is refused before any step; `reduced` runs there. A tie-row refusal comes first."""
    _model(ops, "full", system="ProfileSPD")
    err = S._refused(ops, capfd, "makes the particle tangent unsymmetric in general", "analyze", 1, 0.125)
    assert "`mpm tangent reduced`" in err and "UmfPack" in err, err
    ops.mpm("emptyNodes", "exclude")
    S._refused(ops, capfd, "needs `mpm emptyNodes renormalize`", "analyze", 1, 0.125)
    ops.mpm("emptyNodes", "renormalize")
    ops.mpm("tangent", "reduced")
    ops.mpm("analyze", 4, 0.125)
    sym = _state(ops)
    _model(ops, "full")
    ops.mpm("analyze", 4, 0.125)
    ref = _state(ops)
    for f in ("x", "u", "tie"):
        assert S._rel(sym[f], ref[f]) <= 1e-8, f


@pytest.mark.parametrize("tangent", ["full", "reduced"])
def test_reset_keeps_the_rows_and_the_setting(ops, tangent):
    _model(ops, tangent)
    ops.mpm("analyze", 4, 0.125)
    first = _state(ops)
    ops.mpm("reset")
    ops.reset()
    ops.setTime(0.0)
    assert int(ops.mpm("info", "tangent")) == int(tangent == "full")
    ops.mpm("analyze", 4, 0.125)
    assert _state(ops) == first
