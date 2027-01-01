"""WP-1677 -- the cheaper solve of the enhanced strains of the default ASDShellQ4 (#1677).

In the trials of that solve PlaneStressMaterial starts its out-of-plane strains from its last tangent
and from the strain of its last call. That strain is not put back by a revert or a restore. It may be
used only because every update brings the sections to its strains before the solve.
What the solve closes on (energy of a softening bar, threads, interruptions) is in test_wp1573_enhanced_strains.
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


@pytest.mark.parametrize('seed, tolerance', [(30, 0.05), (32, 0.05), (58, 0.05), (16, 0.02), (52, 0.02)])
def test_no_trial_of_an_accepted_step_is_refused(seed, tolerance, capfd):
    """A trial that kept the out-of-plane strains of the one before gave the law a strain that is not that of the
    layer. `-implexControl` refused some of them, though their step was good (19 of 3383 steps of 240 such shells).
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
    assert step > 10        # two of the five shells pass all 40, the others end where the balanced error is too large
