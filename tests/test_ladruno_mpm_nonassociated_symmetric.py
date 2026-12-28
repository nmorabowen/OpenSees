"""#1509: a symmetric solver is refused when a body has a non-associated DruckerPrager soil.

The assembled mode A already refused the systems that store one triangle for LadrunoSANISAND and LadrunoHS.
DruckerPrager with rhoBar different from rho has an unsymmetric tangent for the same reason, and was admitted:
the solver used the upper triangle as if it were the whole matrix, and Newton cut steps or stopped.

- refused: both drivers, plane strain and 3D, every symmetric system, `mpm tangent reduced`, `mpm tangent full`
  and `mpm kinematics small`, whatever brought the material in (a body, a parameter, a body added after
  `mpm reset`, a restore);
- admitted: rhoBar equal to rho up to rounding, rho = rhoBar = 0 included. The run yields, and gives the
  answer of an unsymmetric solver;
- not concerned: unsymmetric solvers, the matrix-free solver, mode explicit.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ladruno_mpm_admission_harness import (  # noqa: E402
    E, HC, NU, RHO, STEP, _build, _l, _mode, _named, _ops, _refused, _state, _try)

pytestmark = pytest.mark.zone_a

K, G = E / (3 * (1 - 2 * NU)), E / (2 * (1 + NU))
SOIL = 3
# the systems every build has; None: a deck that names no system gets ProfileSPD
SYMMETRIC = [("ProfileSPD",), ("BandSPD",), ("SProfileSPD",), ("SparseSYM",), None]
CAUSE = r"DruckerPrager %d with rhoBar" % SOIL


@pytest.fixture
def ops():
    o = _ops()
    yield o
    o.wipe()


def _soil(ops, rho, rho_bar, sig_y=2.0e3, tag=SOIL):
    ops.nDMaterial("DruckerPrager", tag, K, G, sig_y, rho, rho_bar, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, RHO)


def _deck(ops, drv="quasiStatic", soils=((0.2, 0.0),), ndm=2, sig_y=2.0e3):
    """A block on the floor, or one block per entry of `soils` side by side, under inclined gravity. An entry
    is (rho, rhoBar), or None for an elastic block."""
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", ndm)
    ops.nDMaterial("ElasticIsotropic", 1, E, NU)
    ops.timeSeries("Linear", 7)
    n = max(4, 2 * len(soils) + 2)
    cells = (n, 4) if ndm == 2 else (n, 2, 4)
    ops.mpm("grid", 1, "-origin", *[0.0] * ndm, "-h", HC, "-cells", *cells, "-basis", "gimp")
    _mode(ops, drv)
    for i, s in enumerate(soils):
        mat = 1
        if s is not None:
            mat = SOIL + i
            _soil(ops, *s, sig_y=sig_y, tag=mat)
        lo, hi = [0.5 * i, 0.0], [0.5 * (i + 1), 0.5]
        if ndm == 3:
            lo, hi = [lo[0], 0.0, 0.0], [hi[0], 0.5, 0.5]
        ops.mpm("body", 1 + i, "box", *lo, *hi, "-ppc", 2, "-mat", mat, "-rho", RHO)
    ops.mpm("fix", "ymin" if ndm == 2 else "zmin", "xy" if ndm == 2 else "xyz")
    ops.mpm("fix", "xmin", "x")
    if ndm == 3:
        ops.mpm("fix", "ymin", "y")
        ops.mpm("fix", "ymax", "y")
    ops.mpm("gravity", 6.0, *[0.0] * (ndm - 2), -9.81)
    if "tatic" in drv:
        ops.mpm("timeSeries", 7)


def _solver(ops, drv, system):
    ops.wipeAnalysis()
    ops.constraints("Transformation")
    ops.numberer("RCM")
    if system is not None:
        ops.system(*system)
    ops.test("NormUnbalance", 1.0e-4, 40)               # the block weighs 4 kN
    ops.algorithm("Newton")
    if "tatic" in drv:
        ops.integrator("LoadControl", STEP[drv][1])
        ops.analysis("Static")
    else:
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")


def _step(ops, drv="quasiStatic", n=1):
    if ops.mpm("analyze", n, STEP[drv][1]) != 0:
        raise RuntimeError("mpm analyze failed")


def _stopped(ops, drv="quasiStatic", cause=CAUSE):
    """The step is refused: the cause, the two numbers and the solvers that work, and nothing else to do."""
    text = _refused(ops, lambda: _step(ops, drv), cause)
    said, = _named(text, cause)
    for word in ("different from rho", "non-associated", "unsymmetric", "UmfPack", "SparseGEN", "FullGeneral",
                 r"matType 0"):
        assert word in said, "%r is not in\n%s" % (word, said)
    assert "mpm tangent reduced" not in said, "offers a setting that does not lift the refusal:\n%s" % said
    return said


# --------------------------------------------------------------------------- #
#  Refused                                                                    #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("ndm", [2, 3], ids=["plane-strain", "3D"])
@pytest.mark.parametrize("drv", ["implicit", "quasiStatic"])
def test_a_non_associated_soil_stops_on_every_symmetric_system(ops, drv, ndm):
    """`mpm tangent reduced` is what #1509 is about; `kinematics small` takes the same matrix."""
    for setting in (("tangent", "reduced"), ("kinematics", "small"), ("tangent", "full")):
        for system in SYMMETRIC:
            _deck(ops, drv, ndm=ndm)
            ops.mpm(*setting)
            _solver(ops, drv, system)
            _stopped(ops, drv)
            _solver(ops, drv, ("UmfPack",))              # the same deck, the solver that the message names
            _step(ops, drv)


@pytest.mark.parametrize("rho,rho_bar", [(0.2, 0.1), (0.2, 0.25), (0.0, 0.2), (0.2, 0.2 * (1 + 1e-9))])
def test_any_difference_counts(ops, rho, rho_bar):
    """Dilatancy above the friction, and a von Mises surface with dilatancy, are unsymmetric as well."""
    _deck(ops, soils=((rho, rho_bar),))
    ops.mpm("tangent", "reduced")
    _solver(ops, "quasiStatic", ("ProfileSPD",))
    said = _stopped(ops)
    assert "rhoBar %.15g different from rho %.15g" % (rho_bar, rho) in said, said


@pytest.mark.parametrize("soils", [((0.2, 0.2), (0.2, 0.0)), (None, (0.2, 0.0))],
                         ids=["associated-first", "elastic-first"])
def test_the_second_body_counts(ops, soils):
    _deck(ops, soils=soils)
    ops.mpm("tangent", "reduced")
    _solver(ops, "quasiStatic", ("ProfileSPD",))
    _stopped(ops, cause=r"DruckerPrager %d with rhoBar" % (SOIL + 1))


# --------------------------------------------------------------------------- #
#  Admitted                                                                   #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("ndm", [2, 3], ids=["plane-strain", "3D"])
@pytest.mark.parametrize("rho,rho_bar", [(0.2, 0.2), (0.0, 0.0), (0.3, 0.1 + 0.2)],
                         ids=["cone", "von-Mises", "equal-to-rounding"])
def test_an_associated_soil_runs_and_gives_the_answer_of_umfpack(ops, rho, rho_bar, ndm):
    """The matrix is symmetric on the cone, so half of it is enough: the same steps and the same stresses."""
    assert rho_bar == rho or abs(rho_bar - rho) < 1e-15   # 0.1 + 0.2 is not 0.3
    end = {}
    for system in SYMMETRIC[:4] + [("UmfPack",)]:
        _deck(ops, soils=((rho, rho_bar),), ndm=ndm, sig_y=3.0e3)
        ops.mpm("tangent", "reduced")
        _solver(ops, "quasiStatic", system)
        _step(ops, n=4)
        end[system[0]] = _state(ops)
        end[system[0]]["cuts"] = _l(ops.mpm("info", "dtHistory"))
    ref = end.pop("UmfPack")
    # it yielded: the stress is off the elastic one by much more than the solvers can differ
    _deck(ops, soils=(None,), ndm=ndm)
    ops.mpm("tangent", "reduced")
    _solver(ops, "quasiStatic", ("UmfPack",))
    _step(ops, n=4)
    top = max(map(abs, ref["sig"]))
    assert max(abs(a - b) for a, b in zip(ref["sig"], _state(ops)["sig"])) > 0.02 * top
    for name, s in end.items():
        assert s["cuts"] == ref["cuts"], name
        assert max(abs(a - b) for a, b in zip(s["sig"], ref["sig"])) < 1e-5 * top, name


def test_full_still_offers_reduced_to_an_associated_soil_only(ops):
    """The message for `mpm tangent full` said `reduced` with a condition on the material. The material is
    known there, so it says one thing or the other."""
    for rho_bar, offered in ((0.2, True), (0.0, False)):
        _deck(ops, soils=((0.2, rho_bar),))
        _solver(ops, "quasiStatic", ("ProfileSPD",))
        text = _refused(ops, lambda: _step(ops), "unsymmetric")
        assert ("mpm tangent reduced" in text) == offered, text
        assert ("rhoBar" in text) == (not offered), text
        ops.mpm("tangent", "reduced")
        assert (_try(lambda: _step(ops))[0] is None) == offered


# --------------------------------------------------------------------------- #
#  The other ways in                                                          #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("name,value", [("nonassociativeTerm", 0.05), ("frictionalStrength", 0.3)])
def test_a_parameter_can_move_it_out_and_back(ops, name, value):
    """`parameter` changes the particles' materials in the middle of a run: the check is at every call."""
    _deck(ops, soils=((0.2, 0.2),))
    ops.mpm("tangent", "reduced")
    _solver(ops, "quasiStatic", ("ProfileSPD",))
    _step(ops)
    ops.parameter(1, "loadPattern", 1, name)
    ops.updateParameter(1, value)
    _stopped(ops)
    ops.updateParameter(1, 0.2)
    _step(ops)


def test_a_body_added_after_a_reset(ops):
    """While a run is on no body can be added; after `mpm reset` one can, with any soil."""
    _deck(ops, soils=((0.2, 0.2),))
    ops.mpm("tangent", "reduced")
    _solver(ops, "quasiStatic", ("ProfileSPD",))
    _step(ops)
    _soil(ops, 0.2, 0.0, tag=SOIL + 1)
    add = ("body", 9, "box", 0.5, 0.0, 1.0, 0.5, "-ppc", 2, "-mat", SOIL + 1, "-rho", RHO)
    assert _try(lambda: ops.mpm(*add))[0] is not None
    ops.mpm("reset")
    ops.setTime(0.0)
    ops.mpm(*add)
    _stopped(ops, cause=r"DruckerPrager %d with rhoBar" % (SOIL + 1))


@pytest.mark.parametrize("wipe", [True, False], ids=["wipe", "in-place"])
@pytest.mark.parametrize("first", ["analyze", "assemble"])
def test_a_restore_brings_it_back(ops, first, wipe, tmp_path):
    """After a restore the materials are in the particle elements: the check must read them there, also when
    `mpm debug assemble` is the first command."""
    db, drv = str(tmp_path / "db"), "implicit"
    _deck(ops, drv)
    ops.mpm("tangent", "reduced")
    _solver(ops, drv, ("UmfPack",))
    _step(ops, drv)
    ops.database("File", db)
    ops.save(1)
    if wipe:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.database("File", db)
    ops.restore(1)
    _solver(ops, drv, ("ProfileSPD",))
    if first == "analyze":
        _stopped(ops, drv)
    else:
        err, text = _try(lambda: ops.mpm("debug", "assemble", str(tmp_path / "k.json"), STEP[drv][1]))
        assert err is not None and _named(text, CAUSE), text


def test_a_wrapped_soil_does_not_get_in(ops):
    """No wrapper reaches a particle, so the class tag of the particle's material tells what it is."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    _soil(ops, 0.2, 0.0)
    ops.nDMaterial("InitialStateAnalysisWrapper", 8, SOIL, 2)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", HC, "-cells", 4, 4)
    err, text = _try(lambda: ops.mpm("body", 1, "box", 0.0, 0.0, 0.5, 0.5, "-ppc", 2, "-mat", 8, "-rho", RHO))
    assert err is not None and "not admitted at MPM particles" in text, text


# --------------------------------------------------------------------------- #
#  Not concerned                                                              #
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("drv", ["mfImplicit", "mfQuasiStatic"])
@pytest.mark.parametrize("tangent", ["reduced", "full"])
def test_the_matrix_free_solver_has_no_matrix_to_store(ops, drv, tangent):
    """It reads Newmark's numbers from the analysis, and never its system: the answer has the same bits."""
    end = []
    for system in (("ProfileSPD",), ("UmfPack",)):
        _deck(ops, drv)
        ops.mpm("tangent", tangent)
        _solver(ops, drv, system)
        _step(ops, drv)
        end.append(_state(ops))
    assert end[0] == end[1]


def test_mode_explicit_is_not_concerned(ops):
    _build(ops, "explicit", mat=2)                        # the harness's material 2: rho 0.2, rhoBar 0
    _solver(ops, "implicit", ("ProfileSPD",))
    _step(ops, "explicit", STEP["explicit"][0])
