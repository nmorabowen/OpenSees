"""WP-1741 -- the strain across a layer, at which the stress across it is zero (#1741, #1644).

PlaneStressMaterial, PlateFiberMaterial and BeamFiberMaterial search that strain around a 3D law.
Their loop ended when the stress across was below an absolute 1e-8, or after 21 passes, and it
returned success in both cases.

#1741  Concrete that has lost its tension strength carries nothing at any strain across. The loop
       took its first evaluation, at the strain of the trial before, sooner in kN-mm than in N-mm.
#1644  With shear across the layer and a secant tangent its steps are far too small. 21 of them end
       anywhere, and 400 too. A slab lost its whole reaction.

The reference is an own search on the bare 3D law, which shares no code with the wrappers. Concrete that softens can have
several strains across without stress. Both searches then nearly always take the nearest one, but not always: in 2 of 1000
paths of the kind used here they part, and both are right. The seeds below are free of such states.

`test_wp1741_search_cpp.py` tests the search itself on laws whose zeros are known.
"""
import math
import os
import random
import subprocess
import sys

import pytest
from _testbed import ops

pytestmark = [pytest.mark.zone_a]

UNITS = {'N-mm': 1.0, 'kN-mm': 1e-3, 'kN-m': 1e3, 'N-m': 1e6}      # of 1 MPa
# tension law: strain, stress, damage
ZERO = ([0.0, 1e-4, 1e-3, 4e-3], [0.0, 3.0, 0.5, 0.0], [0.0, 0.0, 0.9, 0.999])       # ends at zero
REST = ([0.0, 1e-4, 1e-3, 4e-3], [0.0, 3.0, 0.5, 0.3], [0.0, 0.0, 0.9, 0.9])         # keeps 10 %
FT = 3.0


def _concrete(tag, unit, tension=ZERO, *options):
    strain, stress, damage = tension
    ops.nDMaterial('ASDConcrete3D', tag, 30000.0 * unit, 0.2,
                   '-Ce', 0.0, 7e-4, 2e-3, 1e-2, '-Cs', *[x * unit for x in (0.0, 24.0, 30.0, 5.0)],
                   '-Cd', 0.0, 0.0, 0.25, 0.889,
                   '-Te', *strain, '-Ts', *[x * unit for x in stress], '-Td', *damage, *options)


def _begin(law=True):
    """A new model. For a law alone it holds one truss as well: ASDConcrete3D asks the last element for its size, and after
    a wipe that one is deleted (#1494, a crash)."""
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    if law:
        ops.node(9001, 0.0, 0.0, 0.0)
        ops.node(9002, 1.0, 0.0, 0.0)
        ops.uniaxialMaterial('Elastic', 9001, 1.0)
        ops.element('Truss', 9001, 9001, 9002, 1.0, 9001)


def _ask(tag, strain, unit, commit=False):
    """One trial, and the stress in MPa."""
    ops.NDTest('SetStrain', tag, *strain, *[0.0] * (6 - len(strain)))
    stress = [s / unit for s in ops.NDTest('GetStress', tag)[:len(strain)]]
    if commit:
        ops.NDTest('CommitState', tag)
    return stress


# --- #1741: it does not depend on the units ------------------------------------------------

@pytest.mark.parametrize('unit', UNITS)
@pytest.mark.parametrize('wrapper, zeros', [('PlaneStress', 1), ('PlateFiber', 3)])
def test_the_first_trial_is_right_in_every_unit(wrapper, zeros, unit):
    """The layer opens in both directions, then it is closed in one. The case of the issue: in kN-mm
    the first trial gave -4.83 MPa, and the second one the right -10.67."""
    u = UNITS[unit]
    _begin()
    _concrete(1, u)
    ops.nDMaterial(wrapper, 2, 1)
    for k in range(1, 11):
        _ask(2, [2e-4 * k, 1e-4 * k] + [0.0] * zeros, u, commit=True)
    answers = [_ask(2, [6e-3, -2e-4] + [0.0] * zeros, u)[1] for _ in range(6)]
    assert answers == pytest.approx([-10.6656] * 6, rel=1e-4)


# --- #1644: shear across the layer -----------------------------------------------------------

def test_shear_across_with_a_residual_strength():
    _begin()
    _concrete(1, 1.0, REST)
    ops.nDMaterial('PlateFiber', 2, 1)
    step = [-2.5e-4, -3.7e-4, -2.1e-4, -1e-4, -3.7e-4]
    _ask(2, step, 1.0, commit=True)
    answer = _ask(2, [2.0 * x for x in step], 1.0)              # it was -13.514, -18.288
    assert answer[:2] == pytest.approx([-11.825, -16.620], rel=1e-3)


@pytest.mark.parametrize('unit', UNITS)
def test_shear_across_with_a_law_that_ends_at_zero(unit):
    """The old loop gave -29.4 MPa for practically nothing. 400 passes instead of 21 did not help: -28.6 MPa."""
    u = UNITS[unit]
    _begin()
    _concrete(1, u)
    ops.nDMaterial('PlateFiber', 2, 1)
    for k in range(1, 4):
        _ask(2, [4e-4 * k * x for x in (3, -2, 1, 0, 1)], u, commit=True)
    assert abs(_ask(2, [4e-4 * 4 * x for x in (3, -2, 1, 0, 1)], u)[1]) < 0.03


# --- against an own search on the 3D law -------------------------------------------------------

def _path(rng, steps, size, shear):
    """Sums of sines: 11, 22, 12 and, scaled by `shear`, 23, 31."""
    waves = [[(rng.gauss(0, 1) / k, rng.uniform(0.5, 1.5) * k, rng.uniform(0, 6.28)) for k in (1, 2, 4)]
             for _ in range(5)]
    raw = [[sum(a * (math.sin(w * 6.28 * t / 60 + p) - math.sin(p)) for a, w, p in wave) for wave in waves]
           for t in range(1, steps + 1)]
    most = max(abs(x) for row in raw for x in row[:3])
    return [[x * size / most * (shear if i > 2 else 1.0) for i, x in enumerate(row)] for row in raw]


def _search(tag, e, start):
    """The strain across, by steps from `start` that grow, and then 60 halvings. The stress of the 3D law
    in the plane is left in it. None: no change of sign within 1."""
    def across(z):
        ops.NDTest('SetStrain', tag, e[0], e[1], z, e[2], e[3], e[4])
        return ops.NDTest('GetStress', tag)[2]
    a, fa = start, across(start)
    if fa == 0.0:
        return start
    step = 1e-8
    while True:
        b = a - math.copysign(step, fa)
        fb = across(b)
        if fb == 0.0:
            return b
        if (fb > 0) != (fa > 0):
            break
        a, fa = b, fb
        step *= 1.3
        if step > 0.3:
            return None
    for _ in range(60):
        m = 0.5 * (a + b)
        fm = across(m)
        if fm == 0.0 or m in (a, b):
            return m
        if (fm > 0) == (fa > 0):
            a, fa = m, fm
        else:
            b = m
    across(a)
    return a


SETS = [(w, law, shear) for law in ('zero', 'rest', 'zero-tangent', 'rest-tangent')
        for w, shear in (('PlateFiber', 0.0), ('PlateFiber', 0.3), ('PlateFiber', 1.0), ('PlaneStress', 0.0))]


@pytest.mark.parametrize('wrapper, law, shear', SETS)
@pytest.mark.parametrize('unit', UNITS)
def test_a_layer_against_an_own_search(unit, wrapper, law, shear):
    """After every step the stress in the layer is that of the 3D law at the strain across of an own search.
    Each of the two has its own history, so an error would stay and grow."""
    u, n = UNITS[unit], {'PlaneStress': 3, 'PlateFiber': 5}[wrapper]
    options = ('-tangent',) if law.endswith('tangent') else ()
    compared, worst = 0, 0.0
    for seed in range(4):
        rng = random.Random(f'{law} {shear} {seed}')          # the same path in every unit
        _begin()
        for tag in (1, 3):
            _concrete(tag, u, REST if law.startswith('rest') else ZERO, *options)
        ops.nDMaterial(wrapper, 2, 1)
        across = 0.0
        for e in _path(rng, 40, 10 ** rng.uniform(-3.3, -2.3), shear):
            across = _search(3, e, across)
            if across is None:
                break
            s = [x / u for x in ops.NDTest('GetStress', 3)]
            want = [s[0], s[1], s[3], s[4], s[5]]
            got = _ask(2, e[:n], u)
            worst = max(worst, max(abs(a - b) for a, b in zip(got, want)) / FT)
            compared += 1
            ops.NDTest('CommitState', 2)
            ops.NDTest('CommitState', 3)
    print('LAYER', unit, wrapper, law, shear, 'steps', compared, 'worst / ft', worst)
    assert compared > 100
    assert worst < 1e-2


# --- a trial does not depend on the trials before it --------------------------------------------

def _after_wild_trials(wrapper, unit, options, seed):
    """A layer gets trials at strains up to some 3 before each step, as a global iteration that overshoots gives
    them. Number of steps, and the largest difference from an own search on the 3D law."""
    u, n = UNITS[unit], {'PlaneStress': 3, 'PlateFiber': 5, 'BeamFiber': 3}[wrapper]
    rng = random.Random(f'wild {wrapper} {options} {seed}')
    _begin()
    for tag in (1, 3):
        _concrete(tag, u, ZERO, *options)
    ops.nDMaterial(wrapper, 2, 1)
    steps, worst, across = 0, 0.0, [0.0, 0.0, 0.0] if wrapper == 'BeamFiber' else 0.0
    for e in _path(rng, 30, 10 ** rng.uniform(-3.3, -1.8), 0.0):
        for _ in range(rng.randint(1, 3)):
            size = 10 ** rng.uniform(-3, 0.5)
            _ask(2, [x + size * rng.gauss(0, 1) for x in e[:3]] + [0.0] * (n - 3), u)
        got = _ask(2, e[:n], u, commit=True)
        across = _beam_search(3, e[:3], across, u) if wrapper == 'BeamFiber' else _search(3, e, across)
        if across is None:
            break
        s = [x / u for x in ops.NDTest('GetStress', 3)]
        ops.NDTest('CommitState', 3)
        want = [s[0], s[3], s[5]] if wrapper == 'BeamFiber' else [s[0], s[1], s[3]]
        worst = max(worst, max(abs(a - b) for a, b in zip(got, want)) / FT)
        steps += 1
    return steps, worst


@pytest.mark.parametrize('unit', UNITS)
@pytest.mark.parametrize('options', [(), ('-tangent',)], ids=['secant', 'tangent'])
@pytest.mark.parametrize('wrapper', ['PlaneStress', 'PlateFiber', 'BeamFiber'])
def test_a_wild_trial_leaves_nothing_behind(wrapper, options, unit):
    """The search started where the last trial had ended. After a wild one that is far away, and with the
    exact tangent the strain across could go to 1e17, where round-off makes the stress across zero."""
    runs = [_after_wild_trials(wrapper, unit, options, seed) for seed in range(12)]
    steps, worst = sum(r[0] for r in runs), max(r[1] for r in runs)
    print('WILD', wrapper, options, unit, steps, worst)
    assert steps > 100
    assert worst < 1e-2


@pytest.mark.parametrize('unit', UNITS)
@pytest.mark.parametrize('wrapper', ['PlaneStress', 'PlateFiber', 'BeamFiber'])
def test_a_committed_layer_gives_the_same_stress_again(wrapper, unit):
    """A restored model asks each layer once more for the strain of the last step. The stress has to belong to
    the strain across that was kept, not to the one before a last correction. With LadrunoJ2, because
    ASDConcrete3D and J2Plasticity themselves give another stress after a commit."""
    u, n = UNITS[unit], {'PlaneStress': 3, 'PlateFiber': 5, 'BeamFiber': 3}[wrapper]
    worst = 0.0
    for seed in range(20):
        rng = random.Random(f'again {wrapper} {seed}')
        _begin()
        ops.nDMaterial('LadrunoJ2', 1, 166667.0 * u, 76923.0 * u, '-iso', 'voce', 300.0 * u, 100.0 * u, 20.0, 500.0 * u)
        ops.nDMaterial(wrapper, 2, 1)
        for e in _path(rng, 30, 10 ** rng.uniform(-2.5, -1.5), 0.0 if wrapper == 'PlaneStress' else 0.5):
            kept, again = _ask(2, e[:n], u, commit=True), _ask(2, e[:n], u)
            worst = max(worst, max(abs(a - b) for a, b in zip(kept, again)) / 300.0)
    print('AGAIN', wrapper, unit, worst)
    assert worst < 1e-11                            # the law alone: 2e-12; with the last correction added: 5e-11


# --- what was right stays ----------------------------------------------------------------------

@pytest.mark.parametrize('unit', UNITS)
def test_an_elastic_layer_is_exact(unit):
    u, E, nu = UNITS[unit], 30000.0, 0.2
    e = [3e-4, -1e-4, 2e-4, 1e-4, -5e-5]
    _begin()
    ops.nDMaterial('ElasticIsotropic', 1, E * u, nu)
    c, g = E / (1 - nu ** 2), E / (2 * (1 + nu))
    for tag, wrapper, want in (
            (2, 'PlaneStress', [c * (e[0] + nu * e[1]), c * (e[1] + nu * e[0]), g * e[2]]),
            (3, 'PlateFiber', [c * (e[0] + nu * e[1]), c * (e[1] + nu * e[0]), g * e[2], g * e[3], g * e[4]]),
            (4, 'BeamFiber', [E * e[0], g * e[1], g * e[2]])):
        ops.nDMaterial(wrapper, tag, 1)
        assert _ask(tag, e[:len(want)], u) == pytest.approx(want, rel=1e-12)


# --- beams: three strains across ---------------------------------------------------------------

def _beam_search(tag, e, x, unit):
    """The strains 22, 33 and 23 at which their stresses are zero, by steps with the elastic tangent: slow
    and safe. The 3D law is left there."""
    E, nu = 30000.0 * unit, 0.2
    lam, mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
    det = (lam + 2 * mu) ** 2 - lam ** 2
    for _ in range(3000):
        ops.NDTest('SetStrain', tag, e[0], x[0], x[1], e[1], x[2], e[2])
        s = ops.NDTest('GetStress', tag)
        if max(abs(s[1]), abs(s[2]), abs(s[4])) < 1e-10 * unit:
            return x
        x = [x[0] - ((lam + 2 * mu) * s[1] - lam * s[2]) / det,
             x[1] - ((lam + 2 * mu) * s[2] - lam * s[1]) / det, x[2] - s[4] / mu]
    return None                                                # near a dead layer these steps are too slow


@pytest.mark.parametrize('law', ['zero', 'rest', 'zero-tangent', 'rest-tangent'])
@pytest.mark.parametrize('unit', UNITS)
def test_beam_fiber_against_an_own_search(unit, law):
    """With shear 21 passes were too few: the first trial of a step was off by 2 % of the strength. With the exact
    tangent the strains across ran off to 1e3 and more in 1 of 12 paths. The fiber then carried nothing, and the step
    counted as done."""
    u, compared, worst = UNITS[unit], 0, 0.0
    options = ('-tangent',) if law.endswith('tangent') else ()
    for seed in range(14):
        rng = random.Random(f'beam {law} {seed}')
        _begin()
        for tag in (1, 3):
            _concrete(tag, u, REST if law.startswith('rest') else ZERO, *options)
        ops.nDMaterial('BeamFiber', 2, 1)
        x = [0.0, 0.0, 0.0]
        for row in _path(rng, 25, 10 ** rng.uniform(-3.3, -2.0), 1.0):
            e = [row[0], row[3], row[4]]                       # 11, 12, 13
            x = _beam_search(3, e, x, u)
            if x is None:
                break
            s = [v / u for v in ops.NDTest('GetStress', 3)]
            got = _ask(2, e, u)
            worst = max(worst, max(abs(a - b) for a, b in zip(got, (s[0], s[3], s[5]))) / FT)
            compared += 1
            ops.NDTest('CommitState', 2)
            ops.NDTest('CommitState', 3)
    print('BEAM', unit, law, compared, worst)
    assert compared > 100
    assert worst < 1e-2


# --- a law that refuses ------------------------------------------------------------------------

@pytest.mark.parametrize('unit', ['N-mm', 'kN-m', 'N-m'])
def test_a_refused_strain_is_not_the_start_of_the_next_trial(unit):
    """J2 that refuses a strain above 0.02. PlaneStress goes on from the strain across of the last trial. Once that is
    a refused one, every trial after it was refused as well."""
    u = UNITS[unit]
    answers = []
    for wild in (False, True):
        _begin()
        ops.nDMaterial('LadrunoJ2', 1, 166667.0 * u, 76923.0 * u, '-iso', 'voce', 420.0 * u, 0.0, 0.0, 20.0 * u)
        ops.nDMaterial('StagedStrain', 2, 1, '-noInit', '-maxStrain', 0.02)
        ops.nDMaterial('PlaneStress', 3, 2)
        _ask(3, [0.004, 0.001, 0.0], u, commit=True)
        if wild:
            _ask(3, [0.018, 0.016, 0.0], u)                     # refused: across it needs -0.034
        answers.append(_ask(3, [0.008, 0.002, 0.001], u))
    assert answers[1] == pytest.approx(answers[0], rel=1e-9)


HIDDEN = [
    ('PlateFiber', [[-0.00054, -0.00089, 0.00049, -0.0013, 0.0003]]),
    ('PlateFiber', [[-0.00036, -0.0011, -0.00022, 0.0013, -0.00017]]),
    ('BeamFiber', [[-0.00086, -0.0012, -0.00028]]),
    ('PlaneStress', [[-0.0013, -0.0012, -0.0013], [-0.001, -0.00063, -0.0004]]),
    ('PlaneStress', [[-0.00043, -0.00048, -0.00042], [4.9e-05, -0.00013, -9.7e-05]]),
]


@pytest.mark.parametrize('wrapper, path', HIDDEN)
def test_a_refusal_that_parallel_hides(wrapper, path):
    """Parallel3D answers -1 where one of its laws refuses, and adds up the old stress of that law. A search that took it
    for a stress ended at one that no strain across has, and PlaneStress stopped at the first refusal on its way. The answer
    lies inside the cap, so the law without the cap has the same one."""
    answers = []
    for cap in (False, True):
        _begin()
        _concrete(1, 1.0, REST, '-tangent')
        ops.nDMaterial('StagedStrain', 2, 1, '-noInit', '-maxStrain', 0.006)
        ops.nDMaterial('ElasticIsotropic', 3, 300.0, 0.2)
        ops.nDMaterial('Parallel3D', 4, 2 if cap else 1, 3, '-weights', 0.99, 0.01)
        ops.nDMaterial(wrapper, 5, 4)
        answers.append([_ask(5, strain, 1.0, commit=True) for strain in path][-1])
    assert answers[1] == pytest.approx(answers[0], abs=1e-3)


@pytest.mark.parametrize('tangent', [False, True])
@pytest.mark.parametrize('strain', [[0.0013, -0.00054, 0.00087], [0.001, -0.00085, -0.001], [-0.0016, 0.00097, 0.0012]])
def test_a_wall_that_needs_shear_strain_across(strain, tangent):
    """InitStrain with a shear strain across: PlaneStress has to take it back. The search for the normal strain alone leaves
    a shear stress across, and it was taken for the answer once that was no larger than the stress the loop had left."""
    option = ('-tangent',) if tangent else ()
    answers = []
    for shear in (0.0, 5.0e-4):
        _begin()
        _concrete(1, 1.0, REST, *option)
        ops.nDMaterial('InitStrain', 2, 1, 0.0, 0.0, 0.0, 0.0, shear, 0.4 * shear)
        ops.nDMaterial('PlaneStress', 3, 2)
        answers.append(_ask(3, strain, 1.0))
    assert answers[1] == pytest.approx(answers[0], abs=1e-3)


def test_a_law_that_gives_both_tangents_in_one_matrix():
    """LadrunoConcrete3D, like many laws, answers getTangent() and getInitialTangent() in the same Matrix. PlateFiber kept the
    start of the next trials from the second where it meant the first, and the layer then closed at a far zero, without a
    warning. Parallel3D has a Matrix for each, so around the same law it shows what is right."""
    for seed in range(12):
        rng = random.Random(f'one matrix {seed}')
        _begin()
        ops.nDMaterial('LadrunoConcrete3D', 1, 30000.0, 0.2, 30.0, 3.0, 0.1, 25.0, '-lch', 100.0)
        ops.nDMaterial('Parallel3D', 2, 1, '-weights', 1.0)
        ops.nDMaterial('PlateFiber', 3, 1)
        ops.nDMaterial('PlateFiber', 4, 2)
        for step, strain in enumerate(_path(rng, 25, 10 ** rng.uniform(-3.5, -2.3), 0.3)):
            one, two = (_ask(tag, strain, 1.0, commit=True) for tag in (3, 4))
            assert one == pytest.approx(two, abs=1e-3), (seed, step)


@pytest.mark.parametrize("wrapper, n", [("PlateFiber", 5), ("PlaneStress", 3), ("BeamFiber", 3)])
def test_a_law_without_an_initial_tangent(wrapper, n):
    """Simplified3DJ2 answers getInitialTangent() with zero before its first trial, and Parallel3D keeps that zero. Nothing
    is a small part of zero, so no layer counted as closed, and walls and beam fibers went back to where they had started."""
    _begin()
    ops.nDMaterial('Simplified3DJ2', 1, 2e5 / 2.6, 2e5 / 1.2, 300.0, 1000.0, 500.0)
    ops.nDMaterial('Parallel3D', 2, 1, '-weights', 1.0)
    ops.nDMaterial(wrapper, 3, 1)
    ops.nDMaterial(wrapper, 4, 2)
    for step in range(1, 41):
        strain = [1e-4 * step * x for x in (1.0, -0.35, 0.5, 0.2, 0.3)[:n]]
        one, two = (_ask(tag, strain, 1.0, commit=True) for tag in (3, 4))
        assert two == pytest.approx(one, abs=1e-5), step


@pytest.mark.parametrize("seed, step", [(1, 12), (31, 14), (49, 23)])
def test_a_fiber_that_has_let_go_stays_that_way(seed, step):
    """The fiber is cracked through and carried next to nothing in the step before. In this one the crack opens by more than
    the search could go: with a tangent that is made to rise each step was a small one, and 200 of them ended half way, with
    0.3, 5.8 and 12.2 MPa. Now they double while the stress keeps its sign. (Steps with the elastic tangent go the same way,
    but 20000 of them are not enough.)"""
    rng = random.Random(f'grow {seed}')
    _begin()
    _concrete(1, 1.0, ZERO, '-tangent')
    ops.nDMaterial('BeamFiber', 2, 1)
    stress = [_ask(2, (row[0], row[3], row[4]), 1.0, commit=True) for row in _path(rng, 25, 10 ** rng.uniform(-3.3, -1.9), 0.3)[:step]]
    assert max(abs(s) for s in stress[-2]) < 0.01
    assert max(abs(s) for s in stress[-1]) < 0.01


def _shell_forces(fail):
    """One ShellMITC4 in compression and shear across. With `fail` a step to some 8 % of strain comes in between, fails and is
    taken back, and initialize() commits. This shell computes nothing in between, so its layers are committed as they are."""
    _begin(law=False)
    for i, (x, y) in enumerate(((0, 0), (100, 0), (100, 100), (0, 100)), 1):
        ops.node(i, float(x), float(y), 0.0)
        ops.fix(i, int(i in (1, 4)), int(i == 1), int(i in (1, 4)), 1, 1, 1)
    _concrete(1, 1.0, REST)
    ops.section('LayeredShell', 1, 3, 1, 40.0, 1, 20.0, 1, 40.0)
    ops.element('ShellMITC4', 1, 1, 2, 3, 4, 1)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    for n in (2, 3):
        ops.sp(n, 1, -0.02)
        ops.sp(n, 3, 0.02)

    def analysis(step, iterations):
        ops.wipeAnalysis()
        ops.constraints('Transformation')
        ops.numberer('Plain')
        ops.system('FullGeneral')
        ops.test('NormDispIncr', 1e-9, iterations, 0)
        ops.algorithm('Newton')
        ops.integrator('LoadControl', step)
        ops.analysis('Static', '-noWarnings')
    analysis(1.0, 50)
    assert ops.analyze(5) == 0
    if fail:
        analysis(400.0, 1)
        assert ops.analyze(1) != 0
        ops.initialize()
        analysis(1.0, 50)
    forces = []
    for _ in range(5):
        assert ops.analyze(1) == 0
        forces.append(ops.eleForce(1)[:3])
    return [f for step in forces for f in step]


def test_a_failed_step_is_not_the_start_of_the_next_one():
    assert _shell_forces(True) == pytest.approx(_shell_forces(False), rel=1e-6, abs=1.0)


def _compressed(wrapper, steps, *control):
    """One shell of IMPL-EX concrete, compressed to -0.003 in equal steps. Steps done, and the last force."""
    _begin(law=False)
    for i, (x, y) in enumerate(((0, 0), (100, 0), (100, 100), (0, 100)), 1):
        ops.node(i, float(x), float(y), 0.0)
        ops.fix(i, int(i in (1, 4)), int(i == 1), 1, 1, 1, 1)
    _concrete(1, 1.0, REST, '-implex', *control)
    layer = 1                            # LayeredShell puts a PlateFiber around it
    if wrapper == 'PlaneStress':
        ops.nDMaterial('PlaneStress', 2, 1)
        ops.nDMaterial('PlateFromPlaneStress', 3, 2, 10000.0)
        layer = 3
    ops.section('LayeredShell', 1, 3, layer, 40.0, layer, 20.0, layer, 40.0)
    ops.element('ASDShellQ4', 1, 1, 2, 3, 4, 1, '-noeas')
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    for n in (2, 3):
        ops.sp(n, 1, -0.3)
    ops.constraints('Transformation')
    ops.numberer('Plain')
    ops.system('FullGeneral')
    ops.test('NormDispIncr', 1e-10, 30, 0)
    ops.algorithm('Newton')
    ops.integrator('LoadControl', 1.0 / steps)
    ops.analysis('Static', '-noWarnings')
    done = 0
    while done < steps and ops.analyze(1) == 0:
        done += 1
    ops.reactions()
    return done, ops.nodeReaction(1, 1)


@pytest.mark.parametrize('wrapper', ['PlateFiber', 'PlaneStress'])
@pytest.mark.parametrize('steps', [16, 80])
def test_the_error_of_implex_counts_where_the_layer_is_closed(steps, wrapper):
    """ASDConcrete3D with -implexControl refuses a strain with too large an IMPL-EX error. The first strain across that
    was tried is not the answer, and its error stopped this shell at step 5 of 16, and at step 35 of 80."""
    done, force = _compressed(wrapper, steps, '-implexControl', 0.05, 0.01)
    assert done == steps
    assert force == pytest.approx(_compressed(wrapper, steps)[1], rel=1e-8)


# --- a layer that cannot be closed ---------------------------------------------------------------

def _open_layers():
    """An initial strain across of -3 would need a strain across of 3. In its own process: the warning comes once in a
    model, and again in the next one."""
    _begin()
    ops.nDMaterial('ElasticIsotropic', 1, 1000.0, 0.2)
    ops.nDMaterial('InitStrain', 2, 1, 0.0, -3.0, -3.0, 0.0, 0.0, 0.0)
    ops.nDMaterial('StagedStrain', 11, 1, '-maxStrain', 5.0, '-eps0', *[0.0] * 6)
    ops.nDMaterial('InitStrain', 12, 11, 0.0, -3.0, -3.0, 0.0, 0.0, 0.0)
    for tag, wrapper, n in ((3, 'PlateFiber', 5), (4, 'BeamFiber', 3), (5, 'PlaneStress', 3)):
        ops.nDMaterial(wrapper, tag + 10, 12)                   # open, then refused: nothing to tell at the commit
        print('REFUSED', wrapper, file=sys.stderr, flush=True)
        _ask(tag + 10, [1e-4] + [0.0] * (n - 1), 1.0)
        _ask(tag + 10, [10.0] + [0.0] * (n - 1), 1.0, commit=True)
        ops.nDMaterial(wrapper, tag, 2)
        for again in (False, False, True, True):
            print('COMMIT' if again else 'TRIAL', wrapper, file=sys.stderr, flush=True)
            _ask(tag, [1e-4] + [0.0] * (n - 1), 1.0, commit=again)


def test_a_layer_left_open_is_told_once_and_only_when_it_is_committed():
    done = subprocess.run([sys.executable, '-c', f'import {__name__.rsplit(".")[-1]} as t; t._open_layers(); t._open_layers()'],
                          env={**os.environ, 'PYTHONPATH': os.pathsep.join([os.path.dirname(__file__), *sys.path])},
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=120)
    assert done.returncode == 0, done.stdout[-1500:]
    told, now = [], None
    for line in done.stdout.splitlines():
        if line.startswith(('TRIAL', 'COMMIT', 'REFUSED')):
            now = line
        elif 'the stress across the layer is not zero' in line:
            told.append((now, line.split()[1]))
    assert told == [(f'COMMIT {w}', f'{w}Material') for w in 2 * ('PlateFiber', 'BeamFiber', 'PlaneStress')], done.stdout[-1500:]


# --- a large step ----------------------------------------------------------------------------------
@pytest.mark.parametrize('unit', UNITS)
@pytest.mark.parametrize('before', [None, [-0.055, 0.0, 0.0, 0.0, -0.02], [-0.05501, 0.0, 0.0, 0.0, -0.04]], ids=['first', 'after a far one', 'after a near one'])
def test_a_large_strain_is_searched_whatever_came_before(unit, before):
    """The first seven steps end 2 MPa beside the answer here. A search that runs for some trials of an iteration and not
    for others, by how far the trial before was, makes Newton go round in circles."""
    strain, unit = [-0.055, 0.0, 0.0, 0.0, -0.04], UNITS[unit]
    _begin()
    _concrete(1, unit, REST)
    ops.nDMaterial('PlateFiber', 2, 1)
    _concrete(3, unit, REST)
    if before:
        _ask(2, before, unit)
    found = _ask(2, strain, unit)
    low, high = 0.0, 0.1
    for _ in range(80):
        middle = 0.5 * (low + high)
        low, high = (middle, high) if _ask(3, strain[:2] + [middle] + strain[2:], unit)[2] < 0.0 else (low, middle)
    bare = _ask(3, strain[:2] + [low] + strain[2:], unit)
    assert abs(bare[2]) < 1e-6
    assert max(abs(a - b) for a, b in zip(found, bare[:2] + bare[3:])) < 1e-4


@pytest.mark.parametrize('sides', ['held', 'free'])
@pytest.mark.parametrize('element', ['ShellMITC4', 'ASDShellQ4'])
def test_a_large_step_of_a_shell_does_not_depend_on_a_step_without_load(element, sides):
    """5.5 % compression in one step. With free sides the iteration has to find the strain along them."""
    forces = []
    for empty in (False, True):
        _begin(False)
        _concrete(1, 1.0, REST)
        ops.nDMaterial('PlateFiber', 2, 1)
        ops.section('LayeredShell', 10, 3, 2, 4.0, 2, 4.0, 2, 4.0)
        for n, x, y in ((1, 0, 0), (2, 100, 0), (3, 100, 100), (4, 0, 100)):
            ops.node(n, x, y, 0.0)
            ops.fix(n, *((1, int(sides == 'held' or y == 0), 1, 1, 1, 1) if x == 0 else (0, int(sides == 'held'), 0, 1, 1, 1)))
        ops.element(element, 1, 1, 2, 3, 4, 10)
        ops.constraints('Transformation')
        ops.numberer('Plain')
        ops.system('FullGeneral')
        ops.test('NormDispIncr', 1e-8, 60)
        ops.algorithm('Newton')
        ops.integrator('LoadControl', 0.0)
        ops.analysis('Static')
        if empty:
            assert ops.analyze(1) == 0
        ops.timeSeries('Linear', 1)
        ops.pattern('Plain', 1, 1)
        for n in (2, 3):
            ops.sp(n, 1, -5.5)
            ops.sp(n, 3, -4.0)
        ops.integrator('LoadControl', 1.0)
        assert ops.analyze(1) == 0
        forces.append(ops.eleForce(1))
    assert max(abs(a - b) for a, b in zip(*forces)) < 1e-4 * max(abs(f) for f in forces[0]), forces


# --- a zero where the stress falls ---------------------------------------------------------------

def test_round_off_does_not_pick_the_answer():
    """The steps run onto a strain across at which the stress is zero but falls. What is left there is 1e-16, and its sign sent
    the layer to one of two answers: 3 MPa or 298 MPa for strains that differ in the last digit."""
    before = [0.006789002089306454, 6.015734099952241e-05, -0.002634152713784476, 0.003071127140988811, 0.0003911981283335226]
    strain = [0.015454832044432355, -0.03458718974390209, 0.0007950789056963871, 0.0002665416139871507, -0.0035172768099264915]
    _begin()
    ops.nDMaterial('LadrunoConcrete3D', 1, 30000.0, 0.2, 30.0, 3.0, 0.1, 25.0, '-lch', 50.0)
    ops.nDMaterial('PlateFiber', 2, 1)
    _ask(2, before, 1.0, commit=True)
    rng = random.Random(1)
    found = [_ask(2, [e * (1.0 + 1e-15 * rng.uniform(-1, 1)) for e in strain], 1.0) for _ in range(60)]
    assert max(abs(f[1] - found[0][1]) for f in found) < 1e-3, sorted({round(f[1], 1) for f in found})
    assert found[0][1] == pytest.approx(-3.06, abs=0.05)


def test_the_law_is_left_at_the_strain_of_the_answer():
    """The first trial of a layer, with an exact tangent. The search found the strain across, asked the law once more a
    little farther on and left it there: -0.14 and -0.05 MPa in a layer that carries nothing. In 1.8 of 100 steps of such a
    law the state was not that of the strain, nearly always by less than 1e-4 MPa."""
    strain = [0.02105361550902638, -0.0029755946137656804, -0.018345144534349104, 0.0011765528260457383, 0.0009757283480469408]
    _begin()
    _concrete(1, 1.0, ZERO, '-tangent')
    ops.nDMaterial('PlateFiber', 2, 1)
    found = _ask(2, strain, 1.0)
    assert max(abs(found[1]), abs(found[2])) < 1e-3, found


# --- a crack that opens without end --------------------------------------------------------------

def test_a_crack_that_opens_without_end():
    """No strain across makes the stress across zero in this state. It falls towards zero as the crack opens, so the stress in
    the layer is that of the open crack. A search that gives up and goes back to an early point is off by 1 MPa."""
    unit, e = 1.0, [-0.000965401, 2.20299e-05, 0.000355958, 0.000311567, 0.000718739]
    _begin()
    for tag in (1, 2):
        ops.nDMaterial('ASDConcrete3D', tag, 30000.0, 0.0,
                       '-Ce', 0.0, 0.00128670962, 0.00321677405, 0.0120560934, '-Cs', 0.0, 38.6012886, 48.2516108, 12.8215558,
                       '-Cd', 0.0, 0.0, 0.25602023, 0.94682541, '-Te', 0.0, 0.000134931793, 0.000819319951, 0.00666225636,
                       '-Ts', 0.0, 4.04795379, 0.0402873931, 0.0, '-Td', 0.0, 0.0, 0.998524335, 0.99999998, '-Kc', 1.0, '-tangent')
    ops.nDMaterial('PlateFiber', 3, 1)
    got = _ask(3, e, unit)
    ops.NDTest('SetStrain', 2, e[0], e[1], 1.0, *e[2:])
    wide = ops.NDTest('GetStress', 2)
    assert abs(wide[2]) < 1e-5
    assert got == pytest.approx([wide[i] for i in (0, 1, 3, 4, 5)], abs=0.05)


# --- a force-based column ------------------------------------------------------------------------

def _column(*options):
    """A short reinforced column, one force-based element, pushed to 0.5 % drift. Steps done of 20, and the force in N."""
    _begin(law=False)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 0.0, 0.0, 825.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    _concrete(1, 1.0, REST, *options)
    ops.nDMaterial('ElasticIsotropic', 2, 2e5, 0.3)
    ops.section('NDFiber', 1, '-GJ', 1e13)
    ops.patch('rect', 1, 8, 2, -250.0, -150.0, 250.0, 150.0)
    for y in (-210.0, 210.0):
        for z in (-110.0, 110.0):
            ops.fiber(y, z, 500.0, 2)
    ops.geomTransf('Linear', 1, 0.0, 1.0, 0.0)
    ops.beamIntegration('Lobatto', 1, 1, 3)
    ops.element('forceBeamColumn', 1, 1, 2, 1, 1, '-iter', 20, 0.1)
    ops.constraints('Transformation')
    ops.numberer('Plain')
    ops.system('FullGeneral')
    ops.test('NormDispIncr', 1e-6, 30, 0)
    ops.algorithm('KrylovNewton')
    ops.timeSeries('Constant', 1)
    ops.pattern('Plain', 1, 1)
    ops.load(2, 0.0, 0.0, -225e3, 0.0, 0.0, 0.0)
    ops.integrator('LoadControl', 0.0)
    ops.analysis('Static', '-noWarnings')
    assert ops.analyze(1) == 0
    ops.timeSeries('Linear', 2)
    ops.pattern('Plain', 2, 2)
    ops.sp(2, 1, 0.005 * 825.0)
    ops.integrator('LoadControl', 0.05)
    done = 0
    while done < 20 and ops.analyze(1) == 0:
        done += 1
    ops.reactions()
    return done, ops.nodeReaction(1, 1)


def test_a_force_based_column_with_an_exact_tangent():
    """Its fibers lost their stress in the iterations of the element, and the element did not get through."""
    done, force = _column('-tangent')
    assert done == 20
    assert force == pytest.approx(_column()[1], rel=5e-3)


# --- a slab -------------------------------------------------------------------------------------

def _slab(unit, length, element, steps, last):
    """A short cantilever strip, 600 x 300 x 200 mm, with bars, in bending and shear across: 4 x 2 shells,
    eight layers of the 3D law. Base force in kN after each step of the deflection `last` (mm)."""
    u, L, kN = UNITS[unit], length, UNITS[unit] * 1e3 * length ** 2
    _begin(law=False)

    def n(i, j):
        return 1 + i + 5 * j
    for j in range(3):
        for i in range(5):
            ops.node(n(i, j), 150.0 * i * L, 150.0 * j * L, 0.0)
            ops.fix(n(i, j), *((1,) * 6 if i == 0 else (0, 0, 0, 0, 0, 1)))
    _concrete(10, u, ZERO, '-Kc', 2.0 / 3.0)
    ops.uniaxialMaterial('Steel02', 13, 420.0 * u, 2e5 * u, 0.01, 18.0, 0.925, 0.15)
    ops.nDMaterial('PlateRebar', 14, 13, 90.0)
    ops.nDMaterial('PlateRebar', 15, 13, 0.0)
    layers = [14, 0.8 * L, 15, 0.6 * L] + [10, 25.0 * L] * 8 + [15, 0.6 * L, 14, 0.8 * L]
    ops.section('LayeredShell', 1, len(layers) // 2, *layers)
    for j in range(2):
        for i in range(4):
            ops.element(element, 1 + i + 4 * j, n(i, j), n(i + 1, j), n(i + 1, j + 1), n(i, j + 1), 1)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    for j in range(3):
        ops.sp(n(4, j), 3, L)
    ops.constraints('Transformation')
    ops.numberer('RCM')
    ops.system('UmfPack')
    ops.integrator('LoadControl', 1.0)
    ops.analysis('Static', '-noWarnings')
    force = []
    for _ in range(steps):
        left = part = 64                         # a step that does not close is cut in half
        while left and part:
            ops.integrator('LoadControl', last / steps * part / 64)
            for algorithm, most in (('Newton', 20), ('KrylovNewton', 60)):
                ops.test('NormDispIncr', 1e-6 * L, most, 0)
                ops.algorithm(algorithm)
                if ops.analyze(1) == 0:
                    left -= part
                    part = min(part, left)
                    break
            else:
                part //= 2
        if left:
            break
        ops.reactions()
        force.append(-sum(ops.nodeReaction(n(0, j), 3) for j in range(3)) / kN)
    return force


@pytest.mark.parametrize('unit, length', [('N-mm', 1.0), ('kN-mm', 1.0), ('kN-m', 1e-3)])
def test_a_slab_does_not_lose_its_reaction(unit, length):
    """It fell from 27.7 kN at 0.9 mm to 4e-5 kN at 1.0 mm, and the step converged. In kN-mm it held before as well."""
    force = _slab(unit, length, 'ShellMITC4', 15, 1.5)
    print('SLAB', unit, ' '.join(f'{x:.4g}' for x in force))
    assert len(force) == 15
    assert force[5] == pytest.approx(25.88, rel=1e-3)
    assert min(force[5:]) > 20.0
