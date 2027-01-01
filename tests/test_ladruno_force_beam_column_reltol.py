"""Zone-A gates for WP-299: `LadrunoForceBeamColumn -relTol` (unit-free element convergence) and
the element-state failure diagnostic.

1. Unit-free test. The nested state determination accepted on `|dW| < tol`, an absolute energy:
   the default 1e-12 is sensible in kN-m and a million times stricter in N-mm. `-relTol r` accepts
   on `|dW| <= r * W_ref`, `W_ref = sum |q_k| (|v_k| + |v_s,k|)`. The same RC cantilever pushover,
   built in kN-m and in N-mm, must give the same history under `-relTol` (global test
   `FixedNumIter`, so only the element criterion can differ between the two).

2. Diagnostic. A failed state determination names the likely cause from the failed iterate's
   section tangents (scaled smallest eigenvalue), reports it in `eleResponse convDiag`, and prints
   it thinned per element (failures 1, 2, 3, 10, 100, ...).
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
BIN = ROOT / "dist" / "bin"
if str(BIN) not in sys.path:
    sys.path.insert(0, str(BIN))

import opensees as ops  # noqa: E402

pytestmark = pytest.mark.zone_a

# convDiag cause codes (LadrunoFBCConvergence.h)
STALL, INCOMPATIBLE, FLAT, SOFTENING, SET_TRIAL, ELEMENT_FLEX, NONFINITE = range(1, 8)


# --------------------------------------------------------------------------------------------
# 1. kN-m vs N-mm
# --------------------------------------------------------------------------------------------

def _rc_cantilever(units, ndm, elargs, nsteps=40, drift=0.03):
    """3 m RC cantilever (400 x 400, 4 bars), P = 0.2 f'c Ag, then a lateral pushover.

    Returns (rc, [(tip u, base shear)] in kN-m, convDiag)."""
    if units == "kNm":
        lf, ff = 1.0, 1.0            # m, kN
    else:
        lf, ff = 1.0e3, 1.0e3        # mm, N
    sf = ff / lf ** 2                # stress: kPa -> MPa
    L, b, cov = 3.0 * lf, 0.4 * lf, 0.05 * lf
    fc, fy, Es = 30.0e3 * sf, 420.0e3 * sf, 200.0e6 * sf
    Ab = 5.1e-4 * lf ** 2
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", 3 if ndm == 2 else 6)
    ops.uniaxialMaterial("Concrete01", 1, -fc, -0.002, -0.2 * fc, -0.006)
    ops.uniaxialMaterial("Steel02", 2, fy, Es, 0.01, 18.0, 0.925, 0.15)
    y = b / 2 - cov
    if ndm == 2:
        ops.node(1, 0.0, 0.0)
        ops.node(2, 0.0, L)
        ops.fix(1, 1, 1, 1)
        ops.section("Fiber", 1)
        ops.patch("rect", 1, 12, 1, -b / 2, -b / 2, b / 2, b / 2)
        for yy in (-y, y):
            ops.fiber(yy, 0.0, 2 * Ab, 2)
        ops.geomTransf("PDelta", 1)
    else:
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, 0.0, 0.0, L)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        GJ = 1.0e4 * ff * lf          # 1e4 kN m^2
        ops.section("Fiber", 1, "-GJ", GJ)
        ops.patch("rect", 1, 8, 8, -b / 2, -b / 2, b / 2, b / 2)
        for yy in (-y, y):
            for zz in (-y, y):
                ops.fiber(yy, zz, Ab, 2)
        ops.geomTransf("PDelta", 1, 1.0, 0.0, 0.0)
    ops.beamIntegration("Lobatto", 1, 1, 5)
    ops.element("LadrunoForceBeamColumn", 1, 1, 2, 1, 1, *elargs)

    P = 0.2 * fc * b * b
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, *((0.0, -P, 0.0) if ndm == 2 else (0.0, 0.0, -P, 0.0, 0.0, 0.0)))
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("FixedNumIter", 6)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.25)
    ops.analysis("Static")
    rc = ops.analyze(4)
    hist = []
    if rc == 0:
        ops.loadConst("-time", 0.0)
        ops.pattern("Plain", 2, 1)
        ops.load(2, *((1.0, 0.0, 0.0) if ndm == 2 else (1.0, 0.0, 0.0, 0.0, 0.0, 0.0)))
        ops.integrator("DisplacementControl", 2, 1, drift * L / nsteps)
        for _ in range(nsteps):
            rc = ops.analyze(1)
            if rc != 0:
                break
            hist.append((ops.nodeDisp(2, 1) / lf, ops.getLoadFactor(2) / ff))
    return rc, hist, list(ops.eleResponse(1, "convDiag"))


# (ndm, element iterations, drift). In 3D, 2 tangent iterations leave the element on its
# linearly convergent initial-flexibility branches, where the absolute tol's unit dependence bites.
CASES = [(2, 20, 0.03), (3, 2, 0.012)]


@pytest.mark.parametrize("ndm,iters,drift", CASES, ids=["2d", "3d"])
def test_reltol_kNm_and_Nmm_histories_match(ndm, iters, drift):
    """Under -relTol the kN-m and N-mm models converge identically (same history to round-off)."""
    args = ("-iter", iters, 1.0e-12, "-relTol", 1.0e-14)
    rc_k, h_k, cd_k = _rc_cantilever("kNm", ndm, args, drift=drift)
    rc_n, h_n, cd_n = _rc_cantilever("Nmm", ndm, args, drift=drift)
    assert rc_k == 0 and rc_n == 0, (cd_k, cd_n)
    assert len(h_k) == len(h_n) == 40
    peak = max(abs(f) for _, f in h_k)
    assert peak > 50.0                      # the column yielded: element iterations did work
    for (uk, fk), (un, fn) in zip(h_k, h_n):
        assert un == pytest.approx(uk, rel=1e-12, abs=1e-15)   # displacement control
        assert fn == pytest.approx(fk, rel=1e-8)    # round-off of the unit conversion, amplified post-peak
    assert cd_k[0] == 0 and cd_n[0] == 0    # no element failure in either


def test_absolute_tol_is_unit_dependent():
    """The bug -relTol fixes, kept as the default: the absolute test (1e-12) completes the 3D
    pushover in kN-m and stalls in N-mm, where the same number is a million times stricter."""
    args = ("-iter", 2, 1.0e-12)
    rc_k, h_k, _ = _rc_cantilever("kNm", 3, args, drift=0.012)
    rc_n, h_n, cd_n = _rc_cantilever("Nmm", 3, args, drift=0.012)
    assert rc_k == 0 and len(h_k) == 40
    assert rc_n != 0 and len(h_n) < 40
    assert cd_n[0] >= 1


def test_crushed_column_reports_section_softening(capfd):
    """A real softening section: the 3D column pushed to 3 % drift under 0.2 f'c Ag crushes the
    base concrete (Concrete01 descending branch). The state determination fails there under
    either test, and the warning names it: section softening at IP 1, EA < 0, lambda_min < 0."""
    rc, h, cd = _rc_cantilever("Nmm", 3, ("-iter", 20, 1.0e-12, "-relTol", 1.0e-14), drift=0.03)
    assert rc != 0 and 10 < len(h) < 40
    assert int(cd[1]) == SOFTENING
    assert int(cd[2]) == 1                  # the base section
    assert cd[3] < 0.0
    text = "".join(capfd.readouterr())
    assert "likely cause: section softening at IP 1 (negative tangent, EA < 0)" in text
    assert "|dW|/W:" in text


def test_parser_rejects_bad_reltol():
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 0.0, 1.0)
    ops.section("Elastic", 1, 3.0e7, 0.1, 1.0e-3)
    ops.geomTransf("Linear", 1)
    ops.beamIntegration("Lobatto", 1, 1, 3)
    for bad in (("-relTol",), ("-relTol", 0.0), ("-relTol", -1.0), ("-relTol", 1e-10, -1.0)):
        with pytest.raises(Exception):
            ops.element("LadrunoForceBeamColumn", 1, 1, 2, 1, 1, *bad)
    # the optional floor, and flags after it
    ops.element("LadrunoForceBeamColumn", 1, 1, 2, 1, 1, "-relTol", 1e-10, 1e-20, "-iter", 5, 1e-12)
    ops.element("LadrunoForceBeamColumn", 2, 1, 2, 1, 1, "-relTol", 1e-10, "-subdivide", 2)


# --------------------------------------------------------------------------------------------
# 2. Failure diagnostic
# --------------------------------------------------------------------------------------------

def _negative_section_cantilever(ndm, E_sign, iter_args):
    """Cantilever whose fibres have tangent E_sign * E: E_sign < 0 is a softening section."""
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", 3 if ndm == 2 else 6)
    ops.uniaxialMaterial("Elastic", 1, E_sign * 2.0e5)
    if ndm == 2:
        ops.node(1, 0.0, 0.0)
        ops.node(2, 0.0, 1000.0)
        ops.fix(1, 1, 1, 1)
        ops.section("Fiber", 1)
        ops.patch("rect", 1, 4, 1, -50.0, -50.0, 50.0, 50.0)
        ops.geomTransf("Linear", 1)
    else:
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, 0.0, 0.0, 1000.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.section("Fiber", 1, "-GJ", 1.0e10)
        ops.patch("rect", 1, 4, 4, -50.0, -50.0, 50.0, 50.0)
        ops.geomTransf("Linear", 1, 1.0, 0.0, 0.0)
    ops.beamIntegration("Lobatto", 1, 1, 3)
    ops.element("LadrunoForceBeamColumn", 1, 1, 2, 1, 1, *iter_args)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, 0.5)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-8, 2, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


@pytest.mark.parametrize("ndm", [2, 3])
def test_softening_section_is_named(ndm, capfd):
    """An element that cannot converge (-iter 1 1e-300) while its sections have a negative
    tangent: the warning says 'section softening at IP k', convDiag carries cause 4 and a
    negative scaled eigenvalue."""
    _negative_section_cantilever(ndm, -1.0, ("-iter", 1, 1.0e-300, "-subdivide", 1))
    assert ops.analyze(1) != 0
    cd = list(ops.eleResponse(1, "convDiag"))
    assert cd[0] >= 1
    assert int(cd[1]) == SOFTENING
    assert 1 <= int(cd[2]) <= 3
    assert cd[3] == pytest.approx(-1.0, rel=1e-6)
    err = capfd.readouterr()
    text = err.out + err.err
    assert "likely cause: section softening at IP" in text
    assert "lambda_min(K_s)/K_s0" in text


@pytest.mark.parametrize("ndm", [2, 3])
def test_stall_on_well_conditioned_section_says_stall(ndm, capfd):
    """Same failure with a healthy (positive) section: 'tolerance not reached (stall)', with the
    -relTol hint because the test was absolute."""
    _negative_section_cantilever(ndm, 1.0, ("-iter", 1, 1.0e-300, "-subdivide", 1))
    assert ops.analyze(1) != 0
    cd = list(ops.eleResponse(1, "convDiag"))
    assert int(cd[1]) == STALL
    assert cd[3] == pytest.approx(1.0, rel=1e-6)
    text = "".join(capfd.readouterr())
    assert "likely cause: tolerance not reached (stall)" in text
    assert "consider -relTol" in text


def test_failure_warnings_are_thinned(capfd):
    """25 failures of one element print 4 detailed warnings (failures 1, 2, 3, 10)."""
    _negative_section_cantilever(2, 1.0, ("-iter", 1, 1.0e-300, "-subdivide", 1))
    capfd.readouterr()
    for _ in range(40):
        ops.analyze(1)
        if ops.eleResponse(1, "convDiag")[0] >= 25:
            break
    n = int(ops.eleResponse(1, "convDiag")[0])
    assert n >= 25
    text = "".join(capfd.readouterr())
    printed = text.count("failed to get compatible element forces & deformations for element: 1 ")
    expected = sum(1 for k in range(1, n + 1) if k <= 3 or (k % 10 == 0 and str(k).rstrip("0") == "1"))
    assert printed == expected
    assert "repeats thinned" in text
