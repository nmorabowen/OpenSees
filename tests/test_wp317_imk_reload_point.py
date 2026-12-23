"""WP-317: a hinge law that loses its reload point climbs the elastic line past its strength.

After a reversal, `Bilin`, `ModIMKPeakOriented` and `HystereticMaterial` could aim their reload at a
point that was stale, not yet found or moved back, and return a moment many times the strength with a
success code. `Bilin` gave 10,944 for a capping moment of 660 at 49 to 52 steps per leg, and the right
answer at 20, 100 or 200 (10,944 at 50, 10,729 to 10,852 at the others).

The expected values are worked by hand from each law's own lines, not recorded from a run. Every test
fails on ladruno 747f83bae, except the three that say they guard a right answer.
`setStrain` commits, so each step is one state determination from the committed state.
"""
import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

SIDES = pytest.mark.parametrize("side", [1.0, -1.0])


def _legs(peaks, n):
    """n equal steps per leg; the last one lands on the peak exactly."""
    out, x = [], 0.0
    for p in peaks:
        out.append([p if k == n else x + (p - x) * k / n for k in range(1, n + 1)])
        x = p
    return out


def _run(name, args, strains, side=1.0):
    ops.wipe()
    ops.uniaxialMaterial(name, 1, *args)
    ops.testUniaxialMaterial(1)
    out = []
    for e in strains:
        ops.setStrain(side * e)
        out.append(side * ops.getStress())
    ops.wipe()
    return out


def _bilin(hard=0.02, tpc=0.1, tu=0.4):
    """Ke 1e5, My 600, theta_p 0.03, residual 0.3, no deterioration."""
    return [1e5, hard, hard, 600.0, -600.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0,
            0.03, 0.03, tpc, tpc, 0.3, 0.3, tu, tu, 1.0, 1.0]


def _peak_oriented(lam_s=0.0, lam_k=0.0):
    """Ke 12000, My 60 (yield at 0.005), no hardening."""
    return [12000.0, 0.0, 0.0, 60.0, -60.0, lam_s, 0.0, 0.0, lam_k, 1.0, 1.0, 1.0, 1.0,
            0.08, 0.08, 0.3, 0.3, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0]


@SIDES
def test_bilin_reversal_after_the_residual_stays_under_the_cap(side):
    """The reported case. The last leg ends on the cap line: 660 - 6600 (0.058 - 0.036) = 514.8."""
    for n in (20, 41, 45, 49, 50, 51, 52, 60, 100, 200, 1000):
        m = _run("Bilin", _bilin(), sum(_legs([0.146, -0.113, 0.058], n), []), side)
        assert max(abs(v) for v in m) <= 660.0 + 1e-6, n
        assert m[-1] == pytest.approx(514.8, abs=1e-6), n


@SIDES
def test_bilin_pulses_back_to_zero(side):
    """The reload point falls at rotation 0, which the law read as 'none found yet'."""
    want = [648.0, -588.0, 412.0, -588.0, 613.0]
    for n in (10, 37, 50, 100, 1000):
        m = _run("Bilin", _bilin(), sum(_legs([0.03, 0.0, 0.01, 0.0, 0.0125], n), []), side)
        assert m[n - 1::n] == pytest.approx(want, abs=1e-3), n


@SIDES
def test_bilin_unloads_from_the_cap_line_without_a_jump(side):
    """Turned back at 340 on the cap line: elastic to zero, then zero up to the other side's line."""
    m = _run("Bilin", _bilin(0.05, 0.3, 1.0), [0.001 * k for k in range(1, 201)] +
             [0.2 - 0.001 * k for k in range(1, 81)], side)
    assert m[199] == pytest.approx(340.0, abs=1e-6)
    assert m[200:] == pytest.approx([max(0.0, 340.0 - 100.0 * k) for k in range(1, 81)], abs=1e-6)


@SIDES
def test_bilin_reloads_from_the_rotations_without_force(side):
    """Zero force at 0.15; turned up there it is the elastic line, 100 per 0.001, and no jump to the cap line."""
    for n in (4, 50, 1000):
        m = _run("Bilin", _bilin(0.05, 0.3, 1.0), sum(_legs([0.2, 0.15], n), []) + [0.151, 0.152, 0.153], side)
        assert m[-4:] == pytest.approx([0.0, 100.0, 200.0, 300.0], abs=1e-6), n


@SIDES
def test_bilin_small_reversal_before_the_rotations_without_force(side):
    """A guard, right before WP-317 too. The reload point of the reversal at 0.2395 is not used again: 750 - 2500 (0.207 - 0.036) = 322.5."""
    for n in (4, 50, 1000):
        m = _run("Bilin", _bilin(0.05, 0.3, 1.0), sum(_legs([0.24, 0.2395, 0.24, 0.2, 0.207], n), []), side)
        assert m[-1] == pytest.approx(322.5, abs=1e-6), n


@SIDES
def test_bilin_turned_back_as_the_moment_changes_sign(side):
    """With deterioration. One elastic step of 1e-7, at most 0.01; it went from about 0 to 634."""
    args = _bilin()
    args[5] = args[6] = args[8] = 1.0
    down = [0.03 * k / 100 for k in range(1, 101)] + [0.03 - 0.03 * k / 100 for k in range(1, 101)]
    k = next(i for i, v in enumerate(_run("Bilin", args, down, side)) if v < 0.0)
    m = _run("Bilin", args, down[:k + 1] + [down[k] + 1e-7], side)
    assert 0.0 <= m[-1] - m[-2] <= 0.0101


@SIDES
def test_bilin_without_hardening_keeps_its_strength(side):
    """Elastic and perfectly plastic through small cycles across zero: -600 at the end."""
    for n in (5, 10, 60, 300):
        m = _run("Bilin", _bilin(hard=0.0), sum(_legs([0.03, -0.0001, 0.01, -0.0001, -0.0021], n), []), side)
        assert m[-1] == pytest.approx(-600.0, abs=1e-6), n


@pytest.mark.parametrize("name,args,peaks,strength,last", [
    ("Bilin", _bilin(), [0.146, -0.113, 0.058], 660.0, 514.8),
    ("ModIMKPeakOriented", _peak_oriented(lam_s=0.02), [0.05, -0.01, 0.049], 60.0, 59.0),
])
def test_hinge_in_an_element_follows_the_material(name, args, peaks, strength, last):
    """Through a zeroLength copy and a static analysis (trials, commits): the material's moments."""
    path = sum(_legs(peaks, 50), [])
    want = _run(name, args, path)
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 0.0)
    ops.fix(1, 1)
    ops.uniaxialMaterial(name, 1, *args)
    ops.element("zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1)
    ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, *path, path[-1])
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, 1.0)
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.test("NormUnbalance", 1e-6, 10)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static", "-noWarnings")
    got = []
    for _ in path:
        assert ops.analyze(1) == 0
        got.append(ops.eleResponse(1, "material", 1, "stress")[0])
    ops.wipe()
    assert got == pytest.approx(want, abs=1e-6)
    assert max(abs(m) for m in got) <= strength + 1e-6
    assert got[-1] == pytest.approx(last, abs=1e-6)


@SIDES
def test_peak_oriented_side_without_strength_reloads_from_where_it_turns(side):
    """It slides at exactly zero force to -0.01 and turns: a straight line from there to (0.05, 60)."""
    down, up = [0.05, 0.0451, 0.04, 0.02, 0.0, -0.01], [-0.009, 0.0, 0.02, 0.049]
    m = _run("ModIMKPeakOriented", _peak_oriented(lam_s=0.02), down + up, side)
    assert m[len(down):] == pytest.approx([60.0 * (e + 0.01) / 0.06 for e in up], abs=1e-9)


@SIDES
def test_peak_oriented_unloading_stiffness_is_never_negative(side):
    """A half cycle that overspends the stiffness capacity: the moment stays at 60, it does not rise to 150."""
    m = _run("ModIMKPeakOriented", _peak_oriented(lam_k=0.035),
             [0.055 * k / 50 for k in range(1, 51)] + [0.05, 0.04], side)
    assert m[-3:] == pytest.approx([60.0, 60.0, 0.0], abs=1e-9)


@SIDES
def test_peak_oriented_reloads_through_strain_zero(side):
    """A guard, right before WP-317 too: +3, -1, +3 yield strains, the last leg a line to the peak."""
    dy = 0.005
    for n in (4, 8, 20, 40):
        x, path = 0.0, []
        for p in (3 * dy, -dy, 3 * dy):
            path += [x + (p - x) * k / n for k in range(1, n + 1)]
            x = p
        m = _run("ModIMKPeakOriented", _peak_oriented(), path, side)[2 * n:]
        assert m[n // 4 - 1::n // 4] == pytest.approx([0.0, 20.0, 40.0, 60.0], abs=1e-3), n


def test_hysteretic_negative_energy_is_no_healing():
    """Strength +8/-2: a step across both plateaus gives a negative energy. The peak stays at 40 u."""
    u = 2.0 ** -10
    args = [8.0, u, 8.0, 16 * u, 8.0, 64 * u, -2.0, -u, -2.0, -16 * u, -2.0, -64 * u, 1.0, 1.0, 0.0, 0.1, 0.0]
    m = _run("Hysteretic", args, [40 * u, -63 * u, 39.5 * u])
    assert m == pytest.approx([8.0, -2.0, 8.0 * 101.5 / 102.0], abs=1e-12)


def test_hysteretic_positive_energy_is_unchanged():
    """A guard, right before WP-317 too: with a positive energy the damage still moves the reload point out."""
    u = 2.0 ** -10
    args = [8.0, u, 8.0, 16 * u, 8.0, 64 * u, -8.0, -u, -8.0, -16 * u, -8.0, -64 * u, 1.0, 1.0, 0.0, 0.1, 0.0]
    path = sum(_legs([20 * u, -20 * u, 20 * u], 40), [])
    m = _run("Hysteretic", args, path)
    assert 0.0 < m[-1] < 8.0 * 0.99
