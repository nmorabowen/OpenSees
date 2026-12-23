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


# ------------------------------------------------------------------------------------------------ large-element
def _err(capfd):
    c = capfd.readouterr()
    return c.err + c.out


_BIG = dict(E=30000.0, nu=0.2, fc=30.0, ft=3.0, Gf=0.1, Gc=15.0, lch=100.0, s=1.0)   # E Gf / ft^2 = 333.3 mm


def _uniaxial_energy(u, sign, emax, n):
    """Energy per unit area of one brick in uniaxial stress, lch * area under the stress-strain curve: (total, post-peak
    inelastic). The brick is 100 mm whatever lch is, so the response is the material's."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    L = 100.0
    for i, (x, y, z) in _CUBE.items():
        ops.node(i, L * x, L * y, L * z)
        ops.fix(i, int(x == 0), int(y == 0), int(z == 0))
    _mat(1, u)
    ops.element("LadrunoBrick", 1, *range(1, 9), 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for i in (5, 6, 7, 8):
        ops.sp(i, 3, sign * emax * L / n)
    _analysis("Newton")
    e, s = [0.0], [0.0]
    for k in range(n):
        assert ops.analyze(1) == 0, k
        e.append(emax * (k + 1) / n)
        s.append(sign * ops.eleResponse(1, "material", 1, "stress")[2])
    ip = max(range(n + 1), key=lambda i: s[i])
    ei = [a - b / u["E"] for a, b in zip(e, s)]
    tot = sum(0.5 * (s[i] + s[i - 1]) * (e[i] - e[i - 1]) for i in range(1, n + 1))
    post = sum(0.5 * (s[i] + s[i - 1]) * (ei[i] - ei[i - 1]) for i in range(ip + 1, n + 1))
    return u["lch"] * tot, u["lch"] * post


_LCH_RE = re.compile(r"\(tag (\d+)\): lch = (\S+) is above the crack-band limit E\*Gf/ft\^2 = ([\d.e+-]+): "
                     r"the element dissipates about ([\d.e+-]+) times Gf")


@pytest.mark.parametrize("lch", [500.0, 1000.0, 4000.0])
def test_large_element_tension_warns_once_per_tag(lch, capfd):
    """Eight Gauss points, one line, whose over-dissipation is the one the element shows."""
    u = dict(_BIG, lch=lch)
    _err(capfd)
    tot, _ = _uniaxial_energy(u, 1.0, max(4.444 * 0.1 / 3.0 / lch * 1.2, 4.0e-4), 800)
    hits = _LCH_RE.findall(_err(capfd))
    assert len(hits) == 1, hits
    tag, l, lim, ratio = hits[0]
    assert tag == "1" and float(l) == lch and float(lim) == pytest.approx(1000.0 / 3.0, rel=1.0e-3)
    assert float(ratio) == pytest.approx(tot / u["Gf"], rel=0.03)


def test_large_element_warning_scope(capfd):
    """Silent below the limit; one line per TAG, not per element or point; a wiped model warns again."""
    _err(capfd)
    _uniaxial_energy(dict(_BIG, lch=300.0), 1.0, 1.0e-4, 2)
    assert "crack-band limit" not in _err(capfd)
    for _ in range(2):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        for i in range(4):
            ops.node(2 * i + 1, 100.0 * i, 0.0)
            ops.node(2 * i + 2, 100.0 * i, 100.0)
        _mat(7, _BIG, lch=1000.0)
        _mat(8, _BIG, lch=1000.0)
        for i, m in enumerate((7, 7, 8)):
            ops.element("quad", i + 1, 2 * i + 1, 2 * i + 3, 2 * i + 4, 2 * i + 2, 1.0, "PlaneStrain", m)
        for i in range(1, 9):
            ops.fix(i, 1, 1)
        _analysis()
        assert ops.analyze(2) == 0
        assert sorted(h[0] for h in _LCH_RE.findall(_err(capfd))) == ["7", "8"]


def test_large_element_compression_warns_once_per_tag(capfd):
    """Gc / lch below the table: one line per tag with the limit and the post-peak over-dissipation the element shows."""
    u = dict(_BIG, lch=100.0, Gc=0.5)
    _err(capfd)
    _, post = _uniaxial_energy(u, -1.0, 8.0e-3, 800)
    hits = re.findall(r"\(tag 1\): Gc/lch = .* is BELOW .*lch = (\S+) is above the compressive crack-band limit "
                      r"([\d.e+-]+): the element dissipates about ([\d.e+-]+) times Gc", _err(capfd))
    assert len(hits) == 1, hits
    l, lim, ratio = map(float, hits[0])
    assert l == 100.0 and lim < 100.0 and ratio == pytest.approx(l / lim, rel=1.0e-3)
    assert ratio == pytest.approx(post / u["Gc"], rel=0.1)


# ------------------------------------------------------------------------------------------------ implex-control-sign
def _implex_tension(dlam, *opts, nstep=120, de=5.0e-6):
    """Uniaxial-strain tension, |d(lambda)| per step, the load factor rising (dlam > 0) or falling (dlam < 0).
    Returns (first refused step or None, the largest committed IMPL-EX error)."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, c in _CUBE.items():
        ops.node(i, *[100.0 * q for q in c])
    _mat(1, _BIG, "-implex", *opts)
    ops.element("LadrunoBrick", 1, *range(1, 9), 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    sg = math.copysign(1.0, dlam)
    for i, c in _CUBE.items():
        ops.sp(i, 1, sg * de * 100.0 * c[0])
        ops.sp(i, 2, 0.0)
        ops.sp(i, 3, 0.0)
    _analysis(dlam=dlam)
    worst = 0.0
    for k in range(nstep):
        if ops.analyze(1) != 0:
            return k + 1, worst
        worst = max(worst, ops.eleResponse(1, "material", 1, "implexError")[0])
    return None, worst


@pytest.mark.parametrize("dlam", [1.0, -1.0])
def test_implex_control_refuses_for_both_signs(dlam):
    """The rule refuses at the first step whose error exceeds tol, accepts everything under a loose tol, and stops refusing
    once |dt| < tmin |dt0|."""
    free, err = _implex_tension(dlam)
    assert free is None and err > 1.0e-2                                 # the deck does exceed the tolerance below
    step, worst = _implex_tension(dlam, "-implexControl", 1.0e-3, 0.0)
    assert step == 20 and worst <= 1.0e-3
    assert _implex_tension(dlam, "-implexControl", 0.5, 0.0)[0] is None
    assert _implex_tension(dlam, "-implexControl", 1.0e-3, 1.5)[0] is None   # |dt| = |dt0| < 1.5 |dt0|: never refuses


# ------------------------------------------------------------------------------------------------ fiber-tier1
def _fiber_section(*opts, tag=1):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    _mat(tag, _BIG, *opts)
    ops.section("NDFiber", 1)
    for y in (-10.0, 0.0, 10.0):
        ops.fiber(y, 0.0, 1.0, tag)


@pytest.mark.parametrize("opts,named", [(("-implex",), "-implex"), (("-eta", 0.1), "-eta"),
                                        (("-implexControl", 0.05, 0.0), "-implexControl"),
                                        (("-implex", "-hoop", 100.0), "-implex"),
                                        (("-implex", "-eta", 0.1), "-implex and -eta")],
                         ids=["implex", "eta", "implexControl", "implex-hoop", "implex-eta"])
def test_fiber_view_says_it_ignores_the_tier(opts, named, capfd):
    """Three fibres, one line, naming the ignored option."""
    _err(capfd)
    _fiber_section(*opts)
    hits = re.findall(r"WARNING LadrunoConcrete3D \(tag 1\): the BeamFiber \(confined-fiber\) view ignores (.*?):", _err(capfd))
    assert hits == [named]


def test_fiber_view_silent_without_tier_options(capfd):
    _err(capfd)
    _fiber_section("-hoop", 100.0)
    assert "ignores" not in _err(capfd)


# ------------------------------------------------------------------------------------------------ non-finite
_STATES = ("elastic", "tension-dead", "crushed")


def _to_state(state, host):
    """The strain path and extra options that take the point to `state`."""
    if state == "elastic":
        return [(-1.0e-4, 0.0, 0.0)], ()
    if state == "tension-dead":
        return [(2.0e-5 * (k + 1), 0.0, 0.0) for k in range(300)], ()
    r = 0.2 if host == "PlaneStress" else 0.8                            # lateral expansion, brittle compressive law
    z = r if host == "ThreeDimensional" else 0.0
    return [(-5.0e-5 * (k + 1), 5.0e-5 * r * (k + 1), 5.0e-5 * z * (k + 1)) for k in range(400)], ("-epsFc", 1.0e-6)


def _run_host(host, path, *opts):
    if host == "ThreeDimensional":
        return _cube(path, _MM, *opts)
    return _quad(path, dict(_MM, lch=1.0, Gf=0.12e-2, Gc=0.3), *opts, view=host)   # _quad's side is lch: 1e305 * L is finite


@pytest.mark.parametrize("state", _STATES)
@pytest.mark.parametrize("opts", [(), ("-implex",), ("-implexControl", 1.0e300, 0.0)], ids=["implicit", "implex", "control"])
@pytest.mark.parametrize("host", ["PlaneStress", "PlaneStrain", "ThreeDimensional"])
def test_non_finite_trial_refuses(host, opts, state):
    """A strain of 1e305 overflows the elastic predictor: the step is refused, not accepted with a zero, NaN or infinite
    stress, and the point goes back to its finite committed state."""
    pre, extra = _to_state(state, host)
    out, refused = _run_host(host, pre, *opts, *extra)
    assert refused is None
    dead = ops.eleResponse(1, "material", 1, "dead")                     # the path reaches the state the case names
    assert dead[1] == (1.0 if state == "crushed" else 0.0) and (state != "tension-dead" or dead[0] == 1.0), dead
    out, refused = _run_host(host, pre + [(1.0e305, 0.0, 0.0)], *opts, *extra)
    assert refused == len(pre), (refused, out[-1])
    assert all(math.isfinite(q) for q in ops.eleResponse(1, "material", 1, "stress"))


@pytest.mark.parametrize("amp", [5.0e303, 1.0e200])
def test_overflowing_stress_norm_refuses_plane_stress_implex(amp):
    """The stress is finite but its norm is not, so sigma_22 = 0 cannot be checked: refused, not accepted as converged."""
    out, refused = _run_host("PlaneStress", [(-1.0e-4, 0.0, 0.0), (amp, 0.0, 0.0)], "-implex")
    assert refused == 1, out[-1]
