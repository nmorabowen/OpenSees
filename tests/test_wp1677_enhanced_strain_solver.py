"""WP-1677 -- the cheaper solve of the enhanced strains of the default ASDShellQ4 (#1677).

In the trials of that solve PlaneStressMaterial starts its out-of-plane strains from its last tangent
and from the strain of its last call. A revert does not put that strain back. It may be used only because
every update brings the sections to its strains before the solve.
What the solve closes on (energy of a softening bar, threads, interruptions) is in test_wp1573_enhanced_strains.
The start itself, also after a strain that the law refused, is in ladruno_asd_ps_kernel_check.cpp. If the tangents
that the solve learns were lost, only the time would show it: no test here fails.
"""
import pytest
from _testbed import ops

from test_wp1573_enhanced_strains import _prescribed_shell

pytestmark = [pytest.mark.zone_a]
np = pytest.importorskip('numpy')

REFUSED = 'setTrialStrain in material failed'


def _controlled_shell(seed, tolerance, parts=1):
    """One distorted concrete shell with prescribed displacements, whose law refuses an IMPL-EX error above `tolerance`."""
    _prescribed_shell(seed, '-implex', '-implexControl', tolerance, 0.01)
    ops.test('FixedNumIter', 3)
    ops.algorithm('Newton')
    ops.integrator('LoadControl', 1 / 60 / parts)
    ops.analysis('Static', '-noWarnings')


def _state():
    return np.concatenate([ops.eleResponse(1, 'stresses'), ops.eleResponse(1, 'strains')])


@pytest.mark.parametrize('refusals', [1, 2])
@pytest.mark.parametrize('seed', [53, 175, 183, 216, 264])
def test_a_refused_step_leaves_the_same_bits(seed, refusals):
    """Smaller steps after a refused one, against the path that never tried it. The refused step leaves the layers
    at strains far from those of the commit."""
    _controlled_shell(seed, 0.05)
    steps = 0
    while ops.analyze(1) == 0:
        steps += 1
        assert steps < 20
    paths = []
    for refused in (0, refusals):
        _controlled_shell(seed, 0.05)
        assert ops.analyze(steps) == 0
        assert all(ops.analyze(1) != 0 for _ in range(refused))
        ops.integrator('LoadControl', 1 / 60 / 8)
        paths.append([])
        for _ in range(8):
            assert ops.analyze(1) == 0
            paths[-1].append(_state())
    assert (np.array(paths[0]) == np.array(paths[1])).all()


@pytest.mark.parametrize('steps', [127, 157, 250])
def test_a_softening_bar_reaches_its_end(steps, monkeypatch):
    """The softening bar of test_ladrunoRCConcrete_meshobj, here with 4 cells of ASDConcrete3D straight in the section. In
    the first version of this solve 27 of 600 pushes ended early, these three among them: a step of the solve took layers
    to strains of 1e9, where their loop for the thickness strain closes on a state without stress, and they did not come
    back. Now learned steps follow only a step that converged slowly (3 of 4200 pushes, 81 with WP-1573)."""
    import test_ladrunoRCConcrete_meshobj as bar
    material = ops.nDMaterial
    monkeypatch.setattr(bar.ops, 'nDMaterial', lambda kind, *a: material('ASDConcrete3D' if kind == 'LadrunoRCConcrete' else kind, *a))
    _, energy, done = bar._run_bar(4, 2, 25.0, True, nsteps=steps)
    assert done == steps
    assert energy == pytest.approx(540.0, rel=0.05)


@pytest.mark.parametrize('iterations', [1, 5])
def test_layers_with_shear_across(iterations):
    """The forces of PlateFiber layers of concrete in a shell that is sheared across its thickness, against the same
    layers alone, set to the strains of each step until nothing changes. Their loop for the strain across the layer can
    need more passes than it has (#1741), and closes only because each call goes on where the last one ended. A version of
    this solve that put that strain back between its trials finished these steps with layers off by 5e-3 ft, without a
    message."""
    ft, z = 3.0, (-75.0, -25.0, 25.0, 75.0)
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    for n, (x, y) in enumerate(((0.0, 0.0), (1000.0, 0.0), (1000.0, 1000.0), (0.0, 1000.0)), 1):
        ops.node(n, x, y, 0.0)
    ops.nDMaterial('ASDConcrete3D', 1, 30000.0, 0.2, '-Ce', 0.0, 7e-4, 2e-3, 1e-2, '-Cs', 0.0, 24.0, 30.0, 5.0,
                   '-Cd', 0.0, 0.0, 0.25, 0.889, '-Te', 0.0, 1e-4, 2e-3, '-Ts', 0.0, ft, 0.1 * ft, '-Td', 0.0, 0.0, 0.9)
    ops.section('LayeredShell', 1, 4, *[1, 50.0] * 4)
    ops.element('ASDShellQ4', 1, 1, 2, 3, 4, 1)
    for k in range(16):
        ops.nDMaterial('PlateFiber', 100 + k, 1)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    moved = {(3, 3): 5.0, (4, 3): 5.0, (3, 2): 0.25}
    for n in range(1, 5):
        for d in range(1, 7):
            ops.sp(n, d, moved.get((n, d), 0.0))
    ops.system('FullGeneral')
    ops.numberer('Plain')
    ops.constraints('Transformation')
    ops.test('FixedNumIter', iterations)
    ops.algorithm('Newton')
    ops.integrator('LoadControl', 0.1)
    ops.analysis('Static', '-noWarnings')
    for step in range(10):
        assert ops.analyze(1) == 0
        for g, e in enumerate(np.reshape(ops.eleResponse(1, 'strains'), (4, 8))):
            for i in range(4):
                v = (e[0] - z[i] * e[3], e[1] - z[i] * e[4], e[2] - z[i] * e[5], e[7], e[6], 0.0)
                for _ in range(100):
                    ops.NDTest('SetStrain', 100 + 4 * g + i, *map(float, v))
                alone = np.array(ops.NDTest('GetStress', 100 + 4 * g + i)[:5])
                ops.NDTest('CommitState', 100 + 4 * g + i)
                layer = np.array(ops.eleResponse(1, 'material', str(g + 1), 'fiber', str(i + 1), 'stress'))
                assert abs(layer - alone).max() < 1e-6 * ft, (step, g, i)


@pytest.mark.parametrize('seed, tolerance', [(30, 0.05), (32, 0.05), (58, 0.05), (16, 0.02), (52, 0.02)])
def test_no_trial_of_an_accepted_step_is_refused(seed, tolerance, capfd):
    """A trial that kept the out-of-plane strains of the one before gave the law a strain that is not that of the
    layer. `-implexControl` refused some of them, though their step was good (19 of 3383 steps; 60 such shells, 4 settings each).
    The state of each step is that of a law that refuses nothing."""
    _controlled_shell(seed, 1e9, parts=2)
    free = []
    for _ in range(40):
        assert ops.analyze(1) == 0
        free.append(_state())
    _controlled_shell(seed, tolerance, parts=2)
    for step in range(40):
        capfd.readouterr()
        if ops.analyze(1) != 0:
            assert REFUSED in capfd.readouterr().err     # the text that this test looks for
            break
        assert REFUSED not in capfd.readouterr().err, step
        assert abs(_state() - free[step]).max() < 1e-12 * abs(free[step]).max()
    assert step > 10        # two of the five shells pass all 40, the others end at the step where they ended before WP-1677
