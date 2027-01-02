"""LadrunoConcrete3D: peak strength under constant side pressure against seven triaxial tests.

One 50 mm stdBrick: the side pressure first, held constant, then the axial strain driven past the peak. The largest total
axial stress has to lie within 5 % of the measured one.

Tests: Imran, I. & Pantazopoulou, S.J. (1996), "Experimental study of plain concrete under triaxial stress", ACI Materials
Journal 93(6):589-601, the series with fc 47.4 MPa. The peaks were not read in that paper but in two later ones that plot
its points. Values used: the markers of Fig. 21 of Basche et al. (2027), IJSS 344:114440, doi 10.1016/j.ijsolstr.2026.114440,
taken from the vector drawing of the PDF (centre of the highest marker of each series, axes scaled by their grid lines).
Check: the markers of Fig. 11 of Grassl et al. (2013), the CDPM2 paper, read the same way (47.4, 57.7, 66.8, 84.6, 120.3, 162.0,
204.5 MPa) agree within 0.8 %. E, nu, fc, ft, As and eps_fc are the ones Grassl et al. give for these tests.

ft is 0.10 fc on purpose. The friction of the surface follows fc/ft, so ft moves the confined strength: with ft = 0.074 fc
(3.5 MPa) the six peaks under side pressure come out 7 to 15 % too high and their cases fail. This file guards the strength
at ft = 0.10 fc; it says nothing about other values of ft.

Peaks in MPa (model / test) when the file was written, side pressure 0 to 43 MPa: 47.4 / 47.3, 59.5 / 57.5, 70.1 / 67.3,
88.6 / 84.8, 120.0 / 120.2, 159.7 / 161.8, 194.8 / 203.8. The margins are smallest at 8.6 MPa (+4.5 %) and 43 MPa (-4.4 %).
Measured wall time: 0.5 to 8 s for the seven cases, depending on what else the PC runs.
"""
import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

_L = 50.0                                       # mm; N, mm, MPa
_E, _NU, _FC, _FT = 30000.0, 0.2, 47.4, 4.74
_GF = 0.146                                     # N/mm; shapes the softening, not the peak
_GC = 250.0 * _GF                               # required, but not used with -epsFc
_EPS_FC, _AS = 1.0e-4, 15.0                     # Grassl et al. -epsFc also skips the Gc table, seconds per material here
_DE = 1.0e-4                                    # axial strain per step; half of it moves no peak by more than 0.1 %
_TOL = 0.05
_FORCE_TOL = 1.0e-3 * _FC                       # MPa, on the side stress and on the axial reaction

# side pressure: measured peak (MPa)
_PEAKS = {0.0: 47.3, 2.15: 57.5, 4.3: 67.3, 8.6: 84.8, 17.2: 120.2, 30.1: 161.8, 43.0: 203.8}

_CUBE = {1: (0, 0, 0), 2: (1, 0, 0), 3: (1, 1, 0), 4: (0, 1, 0),
         5: (0, 0, 1), 6: (1, 0, 1), 7: (1, 1, 1), 8: (0, 1, 1)}


def _advance(du, cuts=6):
    """One axial displacement increment, cut in three where a step is refused."""
    ops.integrator("DisplacementControl", 5, 3, -du)
    if ops.analyze(1) == 0:
        return True
    return cuts > 0 and all(_advance(du / 3.0, cuts - 1) for _ in range(3))


def _peak(p, ft=_FT, de=_DE):
    """(largest axial stress, strain there), compression positive. Checks the force balance at every step and returns
    only once the stress has fallen 0.5 % below the peak, so a run that stops early is never read as a peak."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for t, c in _CUBE.items():
        ops.node(t, *(_L * x for x in c))
        ops.fix(t, *(int(x == 0) for x in c))
    ops.nDMaterial("LadrunoConcrete3D", 1, _E, _NU, _FC, ft, _GF, _GC, "-lch", _L,
                   "-epsFc", _EPS_FC, "-As", _AS)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1.0e-5 * _L * _L, 60)
    ops.algorithm("Newton")
    if p > 0.0:
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        for t, c in _CUBE.items():
            ops.load(t, *(-p * _L * _L / 4.0 * x for x in c))
        ops.integrator("LoadControl", 0.05)
        ops.analysis("Static")
        assert ops.analyze(20) == 0, f"side pressure {p:g} MPa: the preload did not converge"
        ops.loadConst("-time", 0.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    for t in (5, 6, 7, 8):
        ops.load(t, 0.0, 0.0, -1.0)
    for t in (6, 7, 8):
        ops.equalDOF(5, t, 3)
    if p == 0.0:
        ops.integrator("DisplacementControl", 5, 3, -de * _L)
        ops.analysis("Static")
    u0 = ops.nodeDisp(5, 3)
    top, at = 0.0, 0.0
    for _ in range(round(0.06 / de)):
        strain = (u0 - ops.nodeDisp(5, 3)) / _L
        assert _advance(de * _L), f"side pressure {p:g} MPa: stopped at strain {strain:.4g}, largest stress {top:.1f} MPa"
        s = ops.eleResponse(1, "material", 1, "stress")
        ops.reactions()
        r = sum(ops.nodeReaction(t, 3) for t in (1, 2, 3, 4)) / (_L * _L)
        assert max(abs(s[0] + p), abs(s[1] + p), abs(s[2] + r)) < _FORCE_TOL, (
            f"side pressure {p:g} MPa: stresses {s[0]:.4f}, {s[1]:.4f}, {s[2]:.4f} MPa, axial reaction {r:.4f} MPa")
        if -s[2] > top:
            top, at = -s[2], (u0 - ops.nodeDisp(5, 3)) / _L
        elif -s[2] < 0.995 * top:
            return top, at
    raise AssertionError(f"side pressure {p:g} MPa: no peak up to a strain of 0.06, largest stress {top:.1f} MPa")


@pytest.mark.parametrize("p", list(_PEAKS))
def test_peak_under_side_pressure(p):
    top, at = _peak(p)
    want = _PEAKS[p]
    assert abs(top / want - 1.0) <= _TOL, (
        f"side pressure {p:g} MPa: peak {top:.1f} MPa at strain {at:.4f}, measured {want:.1f} MPa ({top / want - 1.0:+.1%})")
