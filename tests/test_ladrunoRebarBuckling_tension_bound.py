"""WP-1423: a buckled bar that goes back into tension never returns more stress than the bare bar.

Before WP-1423 the wrapper carried an ADDITIVE raise g = sigma - sigma_bare through zero
stress and only then faded it, so a Steel02 bar (fy 420) cycled between +-2 % and +-3 %
reached 746 MPa with s/d 10 (-model dm) where the bare bar reaches 469. The wrapper now
carries the ratio r = sigma/sigma_bare in [0, 1]: held up to the start of the straightening
window, 1 again at the anchor crossing (ADR 14, section 10).

  * the bound: symmetric cycles and random histories, both laws, both -restraighten options,
    s/d 1 to 25; tolerance _TOL = 1e-9 MPa over the bare bar's tension at the same history;
  * the bar rejoins the bare curve (the bound is not met by staying weak);
  * stress continuous and tangent = finite difference on all three branches, the
    re-compression carry included (its old tangent had the wrong sign);
  * a monotonic push and the whole history up to the first reversal keep the values of the
    build before the change;
  * -lsr 0 is the bare bar bit for bit;
  * the trial is a pure function of the committed state: a fiber replayed without the
    section's Newton iterations gives the same stress;
  * an RC section under cyclic curvature never gets a higher peak moment from buckling bars.

setStrain commits, so a finite difference replays the committed path to eps and eps +- h.
"""
import math
import random

import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a, pytest.mark.t1]

_FY, _E = 420.0, 200000.0
_TOL = 1.0e-9                                   # MPa
_LAWS = ("dm", "ga")
_SPANS = (("c", 1.0), ("c", 0.5), ("lambda", None))
_SYM = (0.02, -0.02, 0.03, -0.03, 0.03)         # the history of the report


def _bar(tag):
    ops.uniaxialMaterial("Steel02", tag, _FY, _E, 0.01, 20.0, 0.925, 0.15)


def _wrap(tag, bar, law, lsr, span, extra=()):
    args = ["LadrunoRebarBuckling", tag, bar, "-lsr", float(lsr), "-model", law,
            "-fy", _FY, "-E", _E, "-restraighten", span[0]]
    if span[0] == "c":
        args.append(span[1])
    ops.uniaxialMaterial(*args, *extra)


def _path(peaks, de):
    out, cur = [], 0.0
    for p in peaks:
        n = max(1, int(math.ceil(abs(p - cur) / de)))
        out += [cur + (p - cur) * (k + 1) / n for k in range(n)]
        cur = p
    return out


def _run(cfg, path):
    """cfg = None (bare bar) or (law, lsr, span[, extra]); [(stress, tangent)] along the path."""
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    _bar(1)
    if cfg is not None:
        _wrap(2, 1, *cfg)
    ops.testUniaxialMaterial(1 if cfg is None else 2)
    out = []
    for e in path:
        ops.setStrain(e)
        out.append((ops.getStress(), ops.getTangent()))
    return out


def _end(cfg, path, last):
    """(stress, tangent) after committing the path and one more step to `last`."""
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    _bar(1)
    if cfg is not None:
        _wrap(2, 1, *cfg)
    ops.testUniaxialMaterial(1 if cfg is None else 2)
    for e in path:
        ops.setStrain(e)
    ops.setStrain(last)
    return ops.getStress(), ops.getTangent()


def _first_reversal(cfg, path):
    """Index of the first step that leaves a buckled state towards tension (len(path): never)."""
    law, eY = cfg[0], _FY / _E
    bare = _run(None, path)
    emax = smax = 0.0
    buckled = False
    for i, (e, (s, _)) in enumerate(zip(path, bare)):
        if buckled and e > path[i - 1]:
            return i
        if e > emax:
            emax, smax = e, s
        off = e - (emax - smax / _E)
        buckled = buckled or (off < 0.0 if law == "ga" else off < -eY)
    return len(path)


def _excess(cfg, path):
    """Largest tension over the bare bar's, from the first reversal out of buckling on."""
    i0 = _first_reversal(cfg, path)
    wrap, bare = _run(cfg, path)[i0:], _run(None, path)[i0:]
    return max((sw - max(sb, 0.0) for (sw, _), (sb, _k) in zip(wrap, bare) if sw > 0.0), default=0.0)


# ---------------------------------------------------------------------------------------
#  the bound
# ---------------------------------------------------------------------------------------
@pytest.mark.parametrize("span", _SPANS, ids=lambda s: s[0] + (str(s[1]) if s[1] else ""))
@pytest.mark.parametrize("lsr", [6.0, 10.0, 15.0])
@pytest.mark.parametrize("law", _LAWS)
def test_symmetric_cycles_never_exceed_the_bare_bar(law, lsr, span):
    path = _path(_SYM, 1.0e-4)
    assert _excess((law, lsr, span), path) <= _TOL
    # and the last excursion does rejoin the bare curve: its peak is the bare peak
    sw, sb = _run((law, lsr, span), path)[-1], _run(None, path)[-1]
    assert sw[0] == pytest.approx(sb[0], abs=1.0e-9)
    assert sb[0] == pytest.approx(468.7, abs=0.1)
    # the bar did buckle and is weaker than bare on the way back into tension
    e_half = 0.0
    k = max(i for i, e in enumerate(path) if e <= e_half and path[i - 1] < e)
    assert _run((law, lsr, span), path)[k][0] < _run(None, path)[k][0] - 20.0


def _random_case(rng):
    law, span = rng.choice(_LAWS), rng.choice(_SPANS + (("c", 0.1), ("c", 2.0)))
    lsr = rng.choice([1.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 15.0, 25.0])
    extra = ("-fsufrac", rng.choice([0.5, rng.uniform(0.0, 1.0)]), "-reduction", rng.choice([0.0, rng.uniform(0.0, 0.8)]))
    amp = rng.choice([0.006, 0.012, 0.03, 0.05])
    peaks = [rng.uniform(-amp, amp) * rng.choice([1.0, 1.0, 0.15]) for _ in range(9)]
    return (law, lsr, span, extra if law == "ga" else ()), peaks


@pytest.mark.parametrize("seed", range(6))
def test_random_histories_never_exceed_the_bare_bar(seed):
    rng = random.Random(1423 + seed)
    worst = max((_excess(cfg, _path(peaks, 2.0e-4)), cfg, peaks)
                for cfg, peaks in (_random_case(rng) for _ in range(40)))
    assert worst[0] <= _TOL, worst


# ---------------------------------------------------------------------------------------
#  continuity and tangent, by path replay
# ---------------------------------------------------------------------------------------
# peaks, then the strain where the state is probed: straightening before and inside the
# window, a re-compression that carries, a second reversal inside the carry
_PROBES = {
    "straighten_compression": ([0.02, -0.02], -0.008),
    "straighten_near_crossing": ([0.02, -0.02], 0.0165),
    "carry_tension_side": ([0.02, -0.02, 0.0165], 0.0145),
    "carry_compression_side": ([0.02, -0.02, 0.012], -0.006),
    "second_straightening": ([0.02, -0.02, 0.012, -0.004], 0.009),
    "back_on_the_law": ([0.02, -0.02, 0.012], -0.024),
}


@pytest.mark.parametrize("span", _SPANS, ids=lambda s: s[0] + (str(s[1]) if s[1] else ""))
@pytest.mark.parametrize("law", _LAWS)
@pytest.mark.parametrize("name", sorted(_PROBES))
def test_tangent_is_the_slope_of_the_stress(name, law, span):
    peaks, eps = _PROBES[name]
    path = _path(peaks, 2.0e-4)
    path += [path[-1] + (eps - path[-1]) * (k + 1) / 40 for k in range(39)]     # stop one step short of eps
    cfg, h = (law, 10.0, span), 1.0e-7
    s, k = _end(cfg, path, eps)
    sp, sm = _end(cfg, path, eps + h)[0], _end(cfg, path, eps - h)[0]
    assert (sp - sm) / (2.0 * h) == pytest.approx(k, rel=1.0e-4, abs=20.0), (s, k)   # 1e-4 E
    assert abs(sp - s) < 5.0 * _E * h and abs(s - sm) < 5.0 * _E * h                 # no jump


def test_random_states_continuous_with_consistent_tangent():
    rng, h, bad, n = random.Random(7), 1.0e-8, [], 0
    for _ in range(120):
        cfg, peaks = _random_case(rng)
        path = _path(peaks, 4.0e-4)
        path = path[:rng.randrange(len(path) // 3, len(path))]
        eps = path.pop()
        (s, k), (sp, kp), (sm, km) = (_end(cfg, path, e) for e in (eps, eps + h, eps - h))
        if abs(kp - km) > 1.0e-3 * _E:          # a kink inside the stencil (onset, zero stress, bare yield)
            continue
        n += 1
        if abs((sp - sm) / (2.0 * h) - k) > 2.0e-3 * _E or abs(sp - sm) > 1.0e-3 * _E * 1.0e-3:
            bad.append((cfg, peaks, eps, k, (sp - sm) / (2.0 * h)))
    assert n > 90 and not bad, (n, bad[:3])


# ---------------------------------------------------------------------------------------
#  what must not move
# ---------------------------------------------------------------------------------------
# (stress, tangent) of the build before WP-1423 (5444bed77) at the strains of _GOLDEN_EPS on two
# paths of step 2e-4: a virgin compression, and the first compression after +2 %
_GOLDEN_EPS = (-0.004, -0.012, -0.025, -0.04)
_GOLDEN = {
    ("dm", 6.0, "virgin"): (
        (-422.3576208254514, 1234.3362522780158),
        (-432.00098916688177, 1176.7549577399743),
        (-446.69337101462054, 1083.6114803737123),
        (-462.1414938968647, 976.1382372588232)),
    ("dm", 6.0, "tension"): (
        (-391.00469594558797, 2518.7944588371092),
        (-407.4587842448778, 1723.719879418502),
        (-426.3086271454023, 1255.0779636329967),
        (-438.5789145591432, -1850.13646295589)),
    ("dm", 10.0, "virgin"): (
        (-411.0688687757596, -4760.393167582638),
        (-370.95995901288467, -5266.591067031863),
        (-324.41745371506033, -2758.300314438779),
        (-279.0325121592368, -3293.0252263377083)),
    ("dm", 10.0, "tension"): (
        (-294.0865410255825, -1171.1733404931774),
        (-280.51973510444424, -2104.9757068588074),
        (-247.60115310634882, -2890.168011918638),
        (-199.27594804177284, -3533.0267174185933)),
    ("dm", 15.0, "virgin"): (
        (-398.7580151529525, -11297.894927863972),
        (-304.39217686093923, -12293.327893466772),
        (-240.16819683893303, -3153.8779833254725),
        (-188.81690040441487, -3692.9615412769563)),
    ("dm", 15.0, "tension"): (
        (-220.88597636216713, -1808.0538389593446),
        (-202.83967110251342, -2611.1193454869576),
        (-163.85223359287204, -3331.913193077944),
        (-109.08035329362451, -3955.1221000952305)),
    ("ga", 6.0, "virgin"): (
        (-423.7999473934306, 2000.263032497073),
        (-396.8701300753353, -4548.0614060594025),
        (-351.73421791035315, -2419.113936379298),
        (-330.59141835210863, -732.991754470168)),
    ("ga", 6.0, "tension"): (
        (-269.65016653121137, -3952.357723534151),
        (-244.94119607499357, -2385.081944522323),
        (-223.19900949519132, -1126.2846941470782),
        (-212.02629199163164, -443.52609050741785)),
    ("ga", 10.0, "virgin"): (
        (-388.0506261983648, -16293.527785747632),
        (-307.24869599896147, -5296.475584772712),
        (-273.1471974128786, -1184.801695160912),
        (-264.46151767793185, -173.128386015434)),
    ("ga", 10.0, "tension"): (
        (-155.04974431792118, -1923.0317234477907),
        (-143.34701459265585, -1081.5499175000512),
        (-134.44759346540133, -376.8744844639343),
        (-132.0701387928233, 14.990809844322484)),
    ("ga", 15.0, "virgin"): (
        (-320.01919932777406, -20833.633065368103),
        (-253.69913066597428, -3308.761500959582),
        (-233.85368716414123, -567.6455745517194),
        (-231.39656734084343, 106.803298211933)),
    ("ga", 15.0, "tension"): (
        (-97.749533211276, -908.3687234046106),
        (-92.54992385148694, -429.78390398891565),
        (-90.07188545050627, -2.1693796223621575),
        (-92.09206219341911, 244.24926002019254)),
}


@pytest.mark.parametrize("key", sorted(_GOLDEN), ids=lambda k: "-".join(map(str, k)))
def test_values_up_to_the_first_reversal_are_unchanged(key):
    law, lsr, first = key
    path = _path([0.02, -0.04] if first == "tension" else [-0.04], 2.0e-4)
    got = _run((law, lsr, ("c", 1.0)), path)
    for eps, (s, k) in zip(_GOLDEN_EPS, _GOLDEN[key]):
        i = min(range(len(path)), key=lambda j: abs(path[j] - eps) + (path[j] > path[j - 1]))
        assert got[i][0] == pytest.approx(s, rel=1.0e-11), (key, eps)
        assert got[i][1] == pytest.approx(k, rel=1.0e-9, abs=1.0e-6), (key, eps)


@pytest.mark.parametrize("law", _LAWS)
def test_lsr_zero_is_the_bare_bar_bit_for_bit(law):
    rng = random.Random(3)
    for _ in range(5):
        path = _path([rng.uniform(-0.04, 0.04) for _ in range(8)], 2.0e-4)
        assert _run((law, 0.0, ("c", 1.0)), path) == _run(None, path)


# ---------------------------------------------------------------------------------------
#  an RC section: 500 x 500 mm, 8 bars of 491 mm2, axial load 0.1 fc Ag
# ---------------------------------------------------------------------------------------
_H, _COV, _YS = 500.0, 50.0, 185.0


def _section(cfg, peaks, dk=1.0e-6):
    """Cyclic curvature under DisplacementControl; [(half cycle, moment, bar strain, bar stress)]."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 0.0, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.fix(2, 0, 1, 0)
    _bar(2)
    if cfg is not None:
        _wrap(1, 2, *cfg)
    bar = 2 if cfg is None else 1
    ops.uniaxialMaterial("Concrete02", 3, -30.0, -0.002, -3.0, -0.006, 0.1, 2.5, 1500.0)     # cover
    ops.uniaxialMaterial("Concrete02", 4, -39.0, -0.005, -30.0, -0.03, 0.1, 2.5, 1500.0)     # core
    y, c = _H / 2.0, _H / 2.0 - _COV
    ops.section("Fiber", 1)
    ops.patch("rect", 3, 4, 1, -y, -y, -c, y)
    ops.patch("rect", 3, 4, 1, c, -y, y, y)
    ops.patch("rect", 3, 32, 1, -c, -y, c, -c)
    ops.patch("rect", 3, 32, 1, -c, c, c, y)
    ops.patch("rect", 4, 32, 1, -c, -c, c, c)
    for yb, nb in ((_YS, 3), (0.0, 2), (-_YS, 3)):
        ops.fiber(yb, 0.0, nb * 491.0, bar)
    ops.element("zeroLengthSection", 1, 1, 2, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, -0.1 * 30.0 * _H * _H, 0.0, 0.0)
    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-11, 100, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    assert ops.analyze(10) == 0
    ops.loadConst("-time", 0.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.load(2, 0.0, 0.0, 1.0)
    out, cur = [], 0.0
    for i, p in enumerate(peaks):
        m = max(1, int(round(abs(p - cur) / dk)))
        ops.integrator("DisplacementControl", 2, 3, (p - cur) / m)
        for _ in range(m):
            assert ops.analyze(1) == 0, (cfg, i, ops.nodeDisp(2, 3))
            ss = ops.eleResponse(1, "section", "fiber", _YS, 0.0, bar, "stressStrain")
            out.append((i, ops.getTime(), ss[1], ss[0]))
        cur = p
    return out


_KY = 2.0 * _FY / _E / _H                       # about the yield curvature
_CURV = [_KY * m for m in (3, -3, 6, -6, 9, -9, 12, -12, 12)]


@pytest.fixture(scope="module")
def bare_section():
    return _section(None, _CURV)


@pytest.mark.parametrize("span", [("c", 1.0), ("lambda", None)], ids=["c", "lambda"])
@pytest.mark.parametrize("lsr", [6.0, 10.0])
@pytest.mark.parametrize("law", _LAWS)
def test_rc_section_peak_moment_not_above_bare_bars(law, lsr, span, bare_section):
    got = _section((law, lsr, span), _CURV)
    peak = max(abs(m) for _, m, _e, _s in got) / max(abs(m) for _, m, _e, _s in bare_section)
    assert peak <= 1.0 + 1.0e-6
    # the trial is pure: the fiber's committed strains replayed on a lone bar, with none of the
    # section's Newton iterations, give the fiber's stresses
    lone = _run((law, lsr, span), [e for _, _m, e, _s in got])
    assert max(abs(a[3] - b[0]) for a, b in zip(got, lone)) < 1.0e-6
