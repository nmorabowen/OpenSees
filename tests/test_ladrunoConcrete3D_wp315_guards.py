"""LadrunoConcrete3D guards: fail loudly, and independently of the unit system (WP-315).

  * condensation-units: the sigma_22 = 0 loop of the condensed views measures its residual against ft, not against the
    number 1 in the user's stress unit. In Pa a tension-dead point was refused that MPa accepted.
  * large-element: lch above E Gf / ft^2 (tension) or above the Gc table's end (compression) prints ONE warning per
    material tag, with lch, the limit and the over-dissipation. The response does not change.
  * implex-control-sign: -implexControl refuses on its error rule whatever the sign of d(lambda).
  * fiber-tier1: the BeamFiber view says once per tag that it ignores -implex / -eta, with or without -hoop.
  * non-finite: a trial that overflows is refused in every view, tier and damage state (#1285). A tension-dead point
    accepted NaN and a crushed one inf; under -implex the plane-stress loop accepted any sigma_22 once |sigma| overflowed.
"""
import math
import re

import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

_CUBE = {1: (0, 0, 0), 2: (1, 0, 0), 3: (1, 1, 0), 4: (0, 1, 0),
         5: (0, 0, 1), 6: (1, 0, 1), 7: (1, 1, 1), 8: (0, 1, 1)}
_QUAD = {1: (0, 0), 2: (1, 0), 3: (1, 1), 4: (0, 1)}


def _units(s, l):
    """The same concrete with 1 MPa = s stress units and 1 mm = l length units."""
    return dict(E=30000.0 * s, nu=0.2, fc=30.0 * s, ft=3.0 * s, Gf=0.12 * s * l, Gc=30.0 * s * l, lch=100.0 * l, s=s)


_MM = _units(1.0, 1.0)


def _mat(tag, u, *opts, **over):
    p = dict(u, **over)
    ops.nDMaterial("LadrunoConcrete3D", tag, p["E"], p["nu"], p["fc"], p["ft"], p["Gf"], p["Gc"], "-lch", p["lch"], *opts)


def _analysis(algo="Linear", dlam=1.0):
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-9, 50, 0)
    ops.algorithm(algo)
    ops.integrator("LoadControl", dlam)
    ops.analysis("Static")


def _quad(path, u, *opts, view="PlaneStress"):
    """One vanilla quad with every dof prescribed: path = [(exx, eyy, gxy)]. Returns (stress per step in MPa, refused step)."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    L = u["lch"]
    for i, (x, y) in _QUAD.items():
        ops.node(i, L * x, L * y)
    _mat(1, u, *opts)
    ops.element("quad", 1, 1, 2, 3, 4, L, view, 1)
    P = [(0.0, 0.0, 0.0)] + list(path)
    times = [float(i) for i in range(len(P))]
    tag = 0
    for i, (x, y) in _QUAD.items():
        for d, vals in enumerate(([L * (p[0] * x + 0.5 * p[2] * y) for p in P], [L * (0.5 * p[2] * x + p[1] * y) for p in P])):
            tag += 1
            ops.timeSeries("Path", tag, "-time", *times, "-values", *vals)
            ops.pattern("Plain", tag, tag)
            ops.sp(i, d + 1, 1.0)
    _analysis()
    out = []
    for k in range(len(path)):
        if ops.analyze(1) != 0:
            return out, k
        out.append([q / u["s"] for q in ops.eleResponse(1, "material", 1, "stress")])
    return out, None


def _cube(path, u, *opts):
    """One LadrunoBrick with every dof prescribed: path = [(exx, eyy, ezz)]. Same returns as _quad."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, c in _CUBE.items():
        ops.node(i, *c)
    _mat(1, u, *opts)
    ops.element("LadrunoBrick", 1, *range(1, 9), 1)
    P = [(0.0, 0.0, 0.0)] + list(path)
    times = [float(i) for i in range(len(P))]
    tag = 0
    for i, c in _CUBE.items():
        for d in range(3):
            tag += 1
            ops.timeSeries("Path", tag, "-time", *times, "-values", *[p[d] * c[d] for p in P])
            ops.pattern("Plain", tag, tag)
            ops.sp(i, d + 1, 1.0)
    _analysis()
    out = []
    for k in range(len(path)):
        if ops.analyze(1) != 0:
            return out, k
        out.append([q / u["s"] for q in ops.eleResponse(1, "material", 1, "stress")])
    return out, None


# ------------------------------------------------------------------------------------------------ condensation-units
@pytest.mark.parametrize("opts", [(), ("-noDead",)], ids=["default", "noDead"])
@pytest.mark.parametrize("unit,nstep", [("Pa-m", 200), ("Pa-m", 500), ("Pa-m", 2000), ("kPa-m", 500), ("GPa-mm", 500),
                                        ("psi-in", 500)])
def test_condensation_units(unit, nstep, opts):
    """Equal biaxial tension to 2 % in plane stress gives the MPa-mm answer in any unit system, with no refusal."""
    u = {"Pa-m": _units(1.0e6, 1.0e-3), "kPa-m": _units(1.0e3, 1.0e-3), "GPa-mm": _units(1.0e-3, 1.0),
         "psi-in": _units(145.0377, 1.0 / 25.4)}[unit]
    path = [(2.0e-2 * (k + 1) / nstep, 2.0e-2 * (k + 1) / nstep, 0.0) for k in range(nstep)]
    ref, f0 = _quad(path, _MM, *opts)
    got, f1 = _quad(path, u, *opts)
    assert f0 is None and f1 is None, (f0, f1)
    err = max(abs(a - b) for r, g in zip(ref, got) for a, b in zip(r, g))
    assert err < 1.0e-6, err                                             # MPa
