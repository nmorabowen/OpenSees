"""LadrunoConcrete3D guards: fail loudly, and independently of the unit system (WP-315).

  * condensation-units: the sigma_22 = 0 loop of the condensed views measures its residual against ft, not against the
    number 1 in the user's stress unit. In Pa a tension-dead point was refused that MPa accepted.
  * large-element: lch above E Gf / ft^2 (tension) or above the Gc table's end (compression) prints ONE warning per
    material tag, with lch, the limit, the over-dissipation of an element of size lch, and a remedy that depends on
    where lch came from (the element, or -lch and its default). The response does not change.
  * implex-control-sign: -implexControl refuses on its error rule whatever the sign of d(lambda).
  * fiber-tier1: the BeamFiber view says once per tag that it ignores -implex / -eta, with or without -hoop.
  * out-of-range: a trial whose elastic stress is NaN or above 1e30 fc is refused before the kernel, in every view, tier,
    damage state and unit system (#1285). A tension-dead point accepted 1e100 and came back undamaged. A plane-stress
    retry after a refusal starts from the committed eps_22.
"""
import math
import os
import re
import subprocess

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
    lch = () if p["lch"] is None else ("-lch", p["lch"])                 # None: the default, 1.0
    ops.nDMaterial("LadrunoConcrete3D", tag, p["E"], p["nu"], p["fc"], p["ft"], p["Gf"], p["Gc"], *lch, *opts)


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
def _same_in_any_unit(unit, nstep, opts):
    u = {"Pa-m": _units(1.0e6, 1.0e-3), "kPa-m": _units(1.0e3, 1.0e-3), "GPa-mm": _units(1.0e-3, 1.0),
         "psi-in": _units(145.0377, 1.0 / 25.4)}[unit]
    path = [(2.0e-2 * (k + 1) / nstep, 2.0e-2 * (k + 1) / nstep, 0.0) for k in range(nstep)]
    ref, f0 = _quad(path, _MM, *opts)
    got, f1 = _quad(path, u, *opts)
    assert f0 is None and f1 is None, (f0, f1)
    err = max(abs(a - b) for r, g in zip(ref, got) for a, b in zip(r, g))
    assert err < 1.0e-6, err                                             # MPa


@pytest.mark.parametrize("nstep,opts", [(500, ()), (2000, ()), (200, ("-noDead",)), (500, ("-noDead",)), (2000, ("-noDead",))])
def test_condensation_units(nstep, opts):
    """Equal biaxial tension to 2 % in plane stress gives in Pa-m the MPa-mm answer, with no refusal."""
    _same_in_any_unit("Pa-m", nstep, opts)


@pytest.mark.parametrize("unit,opts", [("kPa-m", ()), ("GPa-mm", ()), ("psi-in", ("-noDead",))])
def test_regression_condensation_units(unit, opts):
    """REGRESSION ONLY: these units ran before WP-315 too."""
    _same_in_any_unit(unit, 500, opts)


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
                     r"an element of size lch dissipates about ([\d.e+-]+) times Gf")


@pytest.mark.parametrize("lch", [500.0, 1000.0, 4000.0])
def test_large_element_tension_warns_once_per_tag(lch, capfd):
    """Eight Gauss points, one line, whose over-dissipation is the one an element of size lch shows (lch times the area under
    the curve of a 100 mm brick; test_dissipation_message_is_for_an_element_of_size_lch takes it from the reactions)."""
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
    """Gc / lch below the table: one line per tag with the limit and the post-peak over-dissipation of an element of size lch."""
    u = dict(_BIG, lch=100.0, Gc=0.5)
    _err(capfd)
    _, post = _uniaxial_energy(u, -1.0, 8.0e-3, 800)
    hits = re.findall(r"\(tag 1\): Gc/lch = .* is BELOW .*lch = (\S+) is above the compressive crack-band limit "
                      r"([\d.e+-]+): an element of size lch dissipates about ([\d.e+-]+) times Gc", _err(capfd))
    assert len(hits) == 1, hits
    l, lim, ratio = map(float, hits[0])
    assert l == 100.0 and lim < 100.0 and ratio == pytest.approx(l / lim, rel=1.0e-3)
    assert ratio == pytest.approx(post / u["Gc"], rel=0.1)


def _reaction_energy(u, h, *opts, n=800):
    """External work per unit crack area over Gf of a cubic brick of side h pulled to full softening. The force is the sum of
    the base reactions, so neither lch nor the material's stress output enters."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, (x, y, z) in _CUBE.items():
        ops.node(i, h * x, h * y, h * z)
        ops.fix(i, int(x == 0), int(y == 0), int(z == 0))
    _mat(1, u, *opts)
    ops.element("LadrunoBrick", 1, *range(1, 9), 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    lch = h if "-autoRegularization" in opts else 1.0 if u["lch"] is None else u["lch"]
    du = h * max(1.2 * 4.444 * u["Gf"] / u["ft"] / lch, 4.0 * u["ft"] / u["E"]) / n
    for i in (5, 6, 7, 8):
        ops.sp(i, 3, du)
    _analysis("Newton")
    work = f0 = f1 = 0.0
    for k in range(n):
        assert ops.analyze(1) == 0, k
        ops.reactions()
        f1 = -sum(ops.nodeReaction(i, 3) for i in (1, 2, 3, 4))
        work += 0.5 * (f0 + f1) * du
        f0 = f1
    assert abs(f1) < 0.02 * u["ft"] * h * h                              # softened to zero
    return work / (h * h * u["Gf"])


_PAM = dict(E=30000.0e6, nu=0.2, fc=30.0e6, ft=3.0e6, Gf=100.0, Gc=15000.0, lch=None, s=1.0e6)   # Pa-m, limit 0.333 m


@pytest.mark.parametrize("h", [0.1, 0.25, 1.0])
def test_dissipation_message_is_for_an_element_of_size_lch(h, capfd):
    """No -lch in Pa-m: lch = 1 m whatever the brick. The line is the same for every brick, and the brick dissipates h / lch
    times what the line gives, so the line may not say it of "the element"."""
    _err(capfd)
    got = _reaction_energy(_PAM, h)
    text = _err(capfd)
    (tag, l, lim, ratio), = _LCH_RE.findall(text)
    assert float(l) == 1.0 and float(lim) == pytest.approx(1.0 / 3.0, rel=1.0e-3)
    assert got == pytest.approx(float(ratio) * h, rel=0.03)
    assert "the element dissipates" not in text


def test_regression_remedies_named_by_the_message_work(capfd):
    """REGRESSION ONLY: the 0.1 m brick with -lch 0.1 or -autoRegularization dissipates Gf and prints no line."""
    _err(capfd)
    assert _reaction_energy(dict(_PAM, lch=0.1), 0.1) == pytest.approx(1.02, abs=0.02)
    assert _reaction_energy(_PAM, 0.1, "-autoRegularization") == pytest.approx(1.02, abs=0.02)
    assert "crack-band limit" not in _err(capfd)


_FROM_ELEMENT = "Use smaller elements."
_FROM_INPUT = "This lch is the -lch value (default 1.0), it is not read from the element: set -lch to the element size"
_NO_SIZE = "-autoRegularization found no element size here"


def _brick_step(*opts, h=1.0, lch=None):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, c in _CUBE.items():
        ops.node(i, *[h * q for q in c])
        ops.fix(i, 1, 1, 1)
    _mat(1, _PAM, *opts, lch=lch, Gc=300.0)                              # above both limits, tension and compression
    ops.element("LadrunoBrick", 1, *range(1, 9), 1)
    _analysis()
    assert ops.analyze(1) == 0


def _zero_length_step(*opts):
    """An NDFiber section on a zeroLengthSection: the element has no size, so lch is the default with either option."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 0.0, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(2, 0, 1, 1, 1, 1, 1)
    _mat(1, _PAM, *opts, Gc=300.0)
    ops.section("NDFiber", 1)
    for y in (-0.1, 0.0, 0.1):
        ops.fiber(y, 0.0, 0.01, 1)
    ops.element("zeroLengthSection", 1, 1, 2, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, 1.0e-6)
    _analysis()
    assert ops.analyze(1) == 0


@pytest.mark.parametrize("run,said", [
    (lambda: _brick_step("-autoRegularization"), _FROM_ELEMENT),
    (lambda: _brick_step(lch=1.0), _FROM_INPUT),
    (lambda: _brick_step(h=0.1), _FROM_INPUT),
    (lambda: _zero_length_step(), _FROM_INPUT),
    (lambda: _zero_length_step("-autoRegularization"), _NO_SIZE)],
    ids=["element", "lch", "default", "zero-length", "zero-length-auto"])
def test_crack_band_remedy_follows_the_source_of_lch(run, said, capfd):
    """Both lines, tension and compression, name the remedy that works for the lch they report, and no other."""
    _err(capfd)
    run()
    lines = [ln for ln in _err(capfd).splitlines() if "crack-band limit" in ln]
    assert sorted("Gc after the peak" in ln for ln in lines) == [False, True], lines
    for ln in lines:
        assert said in ln and "not the worst" in ln, ln
        assert not any(o in ln for o in (_FROM_ELEMENT, _FROM_INPUT, _NO_SIZE) if o != said), ln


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


def _control_steps(dlams, tol, tmin, strain=lambda t: t, de=5.0e-6):
    """The same deck with the axial strain de * strain(t) and the load steps `dlams`. Returns the first refused step or None."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, c in _CUBE.items():
        ops.node(i, *[100.0 * q for q in c])
    _mat(1, _BIG, "-implexControl", tol, tmin)
    ops.element("LadrunoBrick", 1, *range(1, 9), 1)
    t = [float(q) for q in range(-200, 201)]
    ops.timeSeries("Path", 1, "-time", *t, "-values", *[strain(q) for q in t])
    ops.pattern("Plain", 1, 1)
    for i, c in _CUBE.items():
        ops.sp(i, 1, de * 100.0 * c[0])
        ops.sp(i, 2, 0.0)
        ops.sp(i, 3, 0.0)
    _analysis()
    for k, d in enumerate(dlams):
        ops.integrator("LoadControl", d)
        if ops.analyze(1) != 0:
            return k + 1
    return None


def test_implex_control_refuses_on_a_falling_load_factor():
    """d(lambda) < 0 from the start: refused at the step where the same deck with d(lambda) > 0 is, and only past tol."""
    free, err = _implex_tension(-1.0)
    assert free is None and err > 1.0e-2                                 # the deck does exceed the tolerance below
    step, worst = _implex_tension(-1.0, "-implexControl", 1.0e-3, 0.0)
    assert step == 20 and worst <= 1.0e-3
    assert _implex_tension(-1.0, "-implexControl", 0.5, 0.0)[0] is None


def test_implex_control_refuses_after_a_load_reversal():
    """lambda rises 5 steps (dt0 = +1), then falls for good: the point unloads to lambda = 0 and cracks at lambda < 0.
    |dt| = |dt0|, so the rule is still in force after the reversal."""
    steps = [1.0] * 5 + [-1.0] * 60
    assert _control_steps(steps, 0.5, 0.5, strain=abs) is None
    step = _control_steps(steps, 1.0e-3, 0.5, strain=abs)
    assert step is not None and step > 5, step


def test_implex_control_accepts_a_cut_step_on_a_falling_load_factor():
    """tmin = 0.5: the full step past the peak is refused, the same step cut to 0.4 |dt0| is accepted whatever its error."""
    full = _control_steps([-1.0] * 40, 1.0e-6, 0.5, strain=abs)
    assert full is not None
    assert _control_steps([-1.0] * (full - 1) + [-0.4] * 40, 1.0e-6, 0.5, strain=abs) is None


def test_regression_implex_control_rising_load_factor():
    """REGRESSION ONLY: d(lambda) > 0, which worked before WP-315: the refusal, and the cut step that is accepted."""
    step, worst = _implex_tension(1.0, "-implexControl", 1.0e-3, 0.0)
    assert step == 20 and worst <= 1.0e-3
    full = _control_steps([1.0] * 40, 1.0e-6, 0.5)
    assert full is not None and _control_steps([1.0] * (full - 1) + [0.4] * 40, 1.0e-6, 0.5) is None


# ------------------------------------------------------------------------------------------------ fiber-tier1
def _fiber_section(*opts, tag=1):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    _mat(tag, _BIG, *opts)
    ops.section("NDFiber", 1)
    for y in (-10.0, 0.0, 10.0):
        ops.fiber(y, 0.0, 1.0, tag)


@pytest.mark.parametrize("opts,named,used", [
    (("-implex",), "-implex", "-implex."), (("-eta", 0.1), "-eta", "-eta."),
    (("-implexControl", 0.05, 0.0), "-implexControl", "-implexControl."),
    (("-implex", "-hoop", 100.0), "-implex", "-implex."),
    (("-implex", "-eta", 0.1), "-implex and -eta", "-implex; with it they ignore -eta too.")],
                         ids=["implex", "eta", "implexControl", "implex-hoop", "implex-eta"])
def test_fiber_view_says_it_ignores_the_tier(opts, named, used, capfd):
    """Three fibres, one line, naming the ignored option and the one the other views really use: with -implex they ignore
    -eta too (test_regression_eta_is_inert_under_implex_in_the_other_views)."""
    _err(capfd)
    _fiber_section(*opts)
    hits = re.findall(r"WARNING LadrunoConcrete3D \(tag 1\): the BeamFiber \(confined-fiber\) view ignores (.*?): .*"
                      r"The 3D and plane views of this material still use (.*)", _err(capfd))
    assert [(a, b.strip()) for a, b in hits] == [(named, used)]


def test_regression_eta_is_inert_under_implex_in_the_other_views():
    """REGRESSION ONLY: what the line above says. -eta moves the implicit answer and leaves the -implex one alone."""
    path = [(1.0e-5 * (k + 1), 0.0, 0.0) for k in range(60)]
    for view in ("PlaneStress", "PlaneStrain"):
        assert _quad(path, _MM, "-implex", "-eta", 5.0, view=view) == _quad(path, _MM, "-implex", view=view)
        assert _quad(path, _MM, "-eta", 5.0, view=view) != _quad(path, _MM, view=view)


def test_regression_fiber_view_silent_without_tier_options(capfd):
    """REGRESSION ONLY: no option, no warning."""
    _err(capfd)
    _fiber_section("-hoop", 100.0)
    assert "ignores" not in _err(capfd)


# ------------------------------------------------------------------------------------------------ out-of-range
# A trial whose elastic stress is NaN or above 1e30 fc is refused in every view, tier, damage state and unit system. Three
# drivers: NDTest (3D, trial by trial), a fully prescribed quad (plane views in the element) and the classic exe's ndTest
# (every other view, and trials that are not reverted; skipped where the exe is not built).
_DIST = os.environ.get("LADRUNO_DIST_BIN") or os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "dist", "bin")
_EXE = os.environ.get("LADRUNO_TCL_EXE") or os.path.join(_DIST, "OpenSees.exe" if os.name == "nt" else "OpenSees")
_needs_exe = pytest.mark.skipif(not os.path.exists(_EXE), reason="classic OpenSees exe not built")

_TIERS = {"implicit": (), "implex": ("-implex",), "control": ("-implexControl", 1.0e300, 0.0)}
_GPA = _units(1.0e-3, 1.0)
_INF, _NAN = float("inf"), float("nan")


def _to_state(state, host):
    """The strain path and extra options that take the point to `state`."""
    if state == "elastic":
        return [(-1.0e-4, 0.0, 0.0)], ()
    if state == "tension-dead":
        return [(2.0e-5 * (k + 1), 0.0, 0.0) for k in range(300)], ()
    r = 0.2 if host in ("PlaneStress", "PlateFiber") else 0.8            # lateral expansion, brittle compressive law
    z = r if host == "ThreeDimensional" else 0.0
    return [(-5.0e-5 * (k + 1), 5.0e-5 * r * (k + 1), 5.0e-5 * z * (k + 1)) for k in range(400)], ("-epsFc", 1.0e-6)


def _response(name):
    return ops.NDTest("GetResponse", 1, name)


def _point(state, tier, u=_MM):
    """The 3D point of nDMaterial 1 committed at `state`; checks that the path reached it."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    path, extra = _to_state(state, "ThreeDimensional")
    _mat(1, u, *_TIERS[tier], *extra)
    for e in path:
        ops.NDTest("SetStrain", 1, *e, 0.0, 0.0, 0.0)
        ops.NDTest("CommitState", 1)
    assert _response("dead") == [float(state == "tension-dead"), float(state == "crushed")] or state == "crushed"
    assert state != "crushed" or _response("dead")[1] == 1.0
    return path[-1]


def _commits(strain):
    """Trial + commit of the 3D point: True when the trial was accepted. A refused commit restores the committed strain."""
    old = ops.NDTest("GetStrain", 1)
    ops.NDTest("SetStrain", 1, *strain)
    ops.NDTest("CommitState", 1)
    return ops.NDTest("GetStrain", 1) != old


@pytest.mark.parametrize("state", ["tension-dead", "crushed"])
@pytest.mark.parametrize("tier", list(_TIERS))
@pytest.mark.parametrize("unit,amp", [("MPa", 1.0e100), ("MPa", 1.0e200), ("GPa", 1.0e305)])
def test_out_of_range_trial_refuses_3d(unit, amp, tier, state):
    """Finite but absurd: a tension-dead point returned success, committed NaN histories and came back undamaged."""
    _point(state, tier, _MM if unit == "MPa" else _GPA)
    sig = ops.NDTest("GetStress", 1)
    assert not _commits((amp, 0.0, 0.0, 0.0, 0.0, 0.0))
    assert ops.NDTest("GetStress", 1) == sig


@pytest.mark.parametrize("state", ["tension-dead", "crushed"])
@pytest.mark.parametrize("tier", list(_TIERS))
@pytest.mark.parametrize("amp", [1.0e305, _INF, _NAN], ids=["1e305", "inf", "nan"])
def test_out_of_range_refusal_leaves_a_usable_point(amp, tier, state):
    """The refusal comes before the kernel: the trial's stress and tangent are finite for an element that ignores the code,
    no return-map failure is counted, and the next ordinary step gives what it gives without the refused trial."""
    e = _point(state, tier)
    nxt = tuple(1.01 * q for q in e) + (0.0, 0.0, 0.0)
    assert _commits(nxt)
    want = ops.NDTest("GetStress", 1)
    _point(state, tier)
    fails = _response("returnFailures")
    ops.NDTest("SetStrain", 1, amp, 0.0, 0.0, 0.0, 0.0, 0.0)
    assert all(map(math.isfinite, ops.NDTest("GetStress", 1) + ops.NDTest("GetTangentStiffness", 1)))
    assert _response("returnFailures") == fails
    ops.NDTest("CommitState", 1)
    assert _commits(nxt)
    assert ops.NDTest("GetStress", 1) == want


@pytest.mark.parametrize("tier", list(_TIERS))
def test_regression_large_trial_below_the_bound_is_integrated(tier):
    """REGRESSION ONLY, the other side of the bound: 1e20, the largest strain of the wild-trial tests, is still integrated, and a tension-dead point stays dead."""
    _point("tension-dead", tier)
    assert _commits((1.0e20, 0.0, 0.0, 0.0, 0.0, 0.0))
    assert _response("dead")[0] == 1.0 and _response("damage")[0] > 0.998


def _quad_after(host, state, tier, amp):
    pre, extra = _to_state(state, host)
    u = dict(_MM, lch=1.0, Gf=0.12e-2, Gc=0.3)                           # _quad's side is lch: 1e305 * L is finite
    out, refused = _quad(pre + [(amp, 0.0, 0.0)], u, *_TIERS[tier], *extra, view=host)
    assert all(math.isfinite(q) for q in ops.eleResponse(1, "material", 1, "stress"))
    return refused == len(pre)


_HOSTS = ("PlaneStress", "PlaneStrain")
_QUAD_GUARD = ([(h, s, t, a) for h in _HOSTS for s in ("tension-dead", "crushed") for t in _TIERS for a in (1.0e100, 1.0e200)]
               + [(h, "elastic", "implex", 1.0e200) for h in _HOSTS]
               + [(h, "crushed", t, 1.0e305) for h in _HOSTS for t in _TIERS]
               + [("PlaneStrain", "tension-dead", t, 1.0e305) for t in ("implicit", "control")]
               + [("PlaneStrain", "crushed", t, a) for t in _TIERS for a in (_INF, _NAN)])


@pytest.mark.parametrize("host,state,tier,amp", _QUAD_GUARD)
def test_out_of_range_trial_refuses_quad(host, state, tier, amp):
    """The step fails in the element and the point goes back to its finite committed state. Every case was accepted before."""
    assert _quad_after(host, state, tier, amp)


@pytest.mark.parametrize("host,state,tier,amp", [(h, *c) for h in _HOSTS for c in (
    ("elastic", "implicit", 1.0e305), ("elastic", "implex", 1.0e305), ("elastic", "control", _NAN),
    ("tension-dead", "implex", 1.0e305), ("tension-dead", "implicit", _NAN))])
def test_regression_out_of_range_trial_refuses_quad(host, state, tier, amp):
    """REGRESSION ONLY: refused before WP-315 too, by a NaN stress or a failed return map. The first two are #1285's."""
    assert _quad_after(host, state, tier, amp)


# ---- the views only the exe reaches
_ORDER = {"PlaneStrain": 3, "AxiSymmetric": 4, "PlaneStress": 3, "PlateFiber": 5, "BeamFiber": 3}


def _ndtest(tmp_path, view, tier, script, u=_MM):
    """Runs strain tuples and "commit" on one point: [(accepted, stress)] of the strains after the dead path, in order."""
    n = _ORDER[view]
    pre, _ = _to_state("tension-dead", view)
    lines = ["wipe", "model testNDMaterial", "nDMaterial LadrunoConcrete3D 1 " + " ".join(
        repr(u[k]) for k in ("E", "nu", "fc", "ft", "Gf", "Gc")) + " -lch %r " % u["lch"] + " ".join(map(str, _TIERS[tier])),
        "ndTest material 1 " + view]
    for e in pre:
        lines += ["ndTest strain " + " ".join(map(repr, (e[0],) + (0.0,) * (n - 1))), "ndTest commit"]
    for e in script:
        lines.append("if {[catch {ndTest strain %s}]} {set r R} else {set r T}" % " ".join(map(repr, e + (0.0,) * (n - len(e)))))
        lines.append('puts "@ $r [ndTest getStress]"')
    path = os.path.join(str(tmp_path), "view.tcl")
    with open(path, "w") as f:
        f.write("\n".join(lines) + '\nputs "@ DONE"\n')
    p = subprocess.run([_EXE, path], capture_output=True, text=True, timeout=300, stdin=subprocess.DEVNULL,
                       cwd=str(tmp_path), env=dict(os.environ, LADRUNO_OPENSEES_QUIET="1"))
    got = [ln.split()[1:] for ln in (p.stdout + p.stderr).splitlines() if ln.startswith("@ ")]
    assert got and got[-1] == ["DONE"], p.stdout[-2000:] + p.stderr[-2000:]
    return [(g[0] == "T", [float(q) for q in g[1:]]) for g in got[:-1]]


@_needs_exe
@pytest.mark.parametrize("tier", list(_TIERS))
@pytest.mark.parametrize("view", ["AxiSymmetric", "PlateFiber", "BeamFiber"])
def test_out_of_range_trial_refuses_other_views(view, tier, tmp_path):
    (ok, s), = _ndtest(tmp_path, view, tier, [(1.0e100,)])
    assert not ok and all(map(math.isfinite, s))


@_needs_exe
@pytest.mark.parametrize("tier,amp", [("implicit", 1.0e10), ("implicit", 1.0e20), ("implex", 1.0e151), ("control", 1.0e151)])
@pytest.mark.parametrize("view", ["PlaneStress", "PlateFiber"])
def test_refused_trial_does_not_poison_the_retry(view, tier, amp, tmp_path):
    """No revert between trials. A wild trial left eps_22 far away and every later trial of the step started there: the
    implicit and -implexControl ones were all refused, and the -implex ones were accepted with a wrong stress (about -2e154
    MPa). Now a refusal sends the next one back to the committed eps_22, so at most the first retry is lost."""
    (_, want), = _ndtest(tmp_path, view, tier, [(6.1e-3,)])
    got = _ndtest(tmp_path, view, tier, [(amp,), (6.1e-3,), (6.1e-3,), (6.1e-3,)])
    assert got[2][0] and got[3][0], got
    assert got[2][1] == want and got[3][1] == want
