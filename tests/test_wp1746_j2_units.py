"""WP-1746 -- J2Plasticity must yield in any unit.

The return mapping ran `while (fabs(resid) > 1e-8*sigma_0)` from `resid = 1.0`. From a yield stress of 1e8 on, every steel in
Pa, it did not run once: no plastic strain, 9.5 times the strength at a strain of 2 %, and no message. The plate fiber view
closed its stress across the layer to 1e-8 in any unit, which is below the round-off in Pa: 26 passes and a warning.
J2PlasticityThermal has the same return mapping. It is tested cold: with a temperature its hardening is that of steel in Pa.
"""
import numpy as np
import pytest

from _testbed._ops import ops

pytestmark = pytest.mark.zone_a

E, NU, PULL, STEPS = 2.0e5, 0.3, 0.02, 20                       # MPa; the strain at the end
UNITS = {'MPa': 1.0, 'kPa': 1e3, 'Pa': 1e6}
# view: strength over the yield stress for a pull with free sides, and the area the force acts on
VIEWS = {'3D': (1.0, 1.0), 'PlaneStrain': (2.0 / np.sqrt(3.0), 1.0), 'PlaneStress': (1.0, 1.0), 'AxiSymmetric': (1.0, 0.5),
         'PlateFiber': (1.0, 0.1), 'Thermal': (1.0, 0.1)}


def _element(view, law):
    """A unit cube or square that stands on y = 0, with its sides free. Returns the nodes at the top."""
    flat = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
    if view == '3D':
        ops.model('basic', '-ndm', 3, '-ndf', 3)
        law()
        for n, (x, y) in enumerate(flat, 1):
            for m, z in ((n, 0.0), (n + 4, 1.0)):
                ops.node(m, x, y, z)
                ops.fix(m, int(x == 0.0), int(y == 0.0), int(z == 0.0))
        ops.element('stdBrick', 1, *range(1, 9), 1)
        return [3, 4, 7, 8]
    if view in ('PlateFiber', 'Thermal'):
        ops.model('basic', '-ndm', 3, '-ndf', 6)
        law()
        if view == 'Thermal':
            ops.nDMaterial('PlateFiberThermal', 2, 1)
            ops.section('PlateFiberThermal', 1, 2, 0.1)
        else:
            ops.section('PlateFiber', 1, 1, 0.1)
        for n, (x, y) in enumerate(flat, 1):
            ops.node(n, x, y, 0.0)
            ops.fix(n, int(x == 0.0), int(y == 0.0), 1, 1, 1, 1)
        ops.element('shellMITC4Thermal' if view == 'Thermal' else 'ShellMITC4', 1, 1, 2, 3, 4, 1)
        return [3, 4]
    ops.model('basic', '-ndm', 2, '-ndf', 2)
    law()
    for n, (x, y) in enumerate(flat, 1):
        ops.node(n, x, y)
        ops.fix(n, int(x == 0.0), int(y == 0.0))
    if view == 'AxiSymmetric':
        ops.element('LadrunoQuad', 1, 1, 2, 3, 4, 1, '-type', view)
    else:
        ops.element('quad', 1, 1, 2, 3, 4, 1.0, view, 1)
    return [3, 4]


def _pull(view, strength, unit, hardening=0.0):
    """Stress of every step over the yield stress."""
    ops.wipe()
    e, s0 = E * unit, strength * unit

    def law():
        ops.nDMaterial('J2PlasticityThermal' if view == 'Thermal' else 'J2Plasticity', 1,
                       e / (3.0 * (1.0 - 2.0 * NU)), e / (2.0 * (1.0 + NU)), s0, s0, 0.0, hardening * e)

    top = _element(view, law)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    for n in top:
        ops.sp(n, 2, PULL)
    ops.constraints('Transformation')
    ops.numberer('Plain')
    ops.system('FullGeneral')
    ops.test('NormDispIncr', 1e-11, 30)
    ops.algorithm('Newton')
    ops.integrator('LoadControl', 1.0 / STEPS)
    ops.analysis('Static', '-noWarnings')
    stress = []
    for step in range(STEPS):
        assert ops.analyze(1) == 0, f'{view} in step {step}'
        ops.reactions()
        stress.append(sum(ops.nodeReaction(n, 2) for n in top) / VIEWS[view][1] / s0)
    ops.wipe()
    return np.array(stress)


@pytest.mark.parametrize('strength', [99.0, 101.0, 420.0])      # 99 MPa is below 1e8 Pa, and was right
@pytest.mark.parametrize('view', VIEWS)
def test_steel_yields_in_every_unit(view, strength, capfd):
    limit = VIEWS[view][0]
    runs = {name: _pull(view, strength, unit) for name, unit in UNITS.items()}
    said = ''.join(capfd.readouterr())
    for name, stress in runs.items():
        assert abs(stress[-1] / limit - 1.0) < 1e-6, (name, stress[-1])
        assert np.abs(stress - runs['MPa']).max() < 1e-6, name
    assert 'More than' not in said, said[:300]


@pytest.mark.parametrize('view', VIEWS)
def test_hardening_is_the_same_in_every_unit(view):
    runs = [_pull(view, 355.0, unit, hardening=0.01) for unit in UNITS.values()]
    assert runs[0][-1] > 1.05 * VIEWS[view][0]
    for stress in runs[1:]:
        assert np.abs(stress - runs[0]).max() < 1e-6


def _cycle(amplitude, unit):
    """A shell strained in both directions: out, back to zero, to the other side and back. In-plane force of every step."""
    ops.wipe()
    e, nu, s0 = E * unit, 0.2, 99.0 * unit
    top = _element('PlateFiber', lambda: ops.nDMaterial('J2Plasticity', 1, e / (3.0 * (1.0 - 2.0 * nu)),
                                                        e / (2.0 * (1.0 + nu)), s0, s0, 0.0, 0.0))
    ops.remove('sp', top[0], 6)                                 # one free drilling rotation: the solver needs an equation
    path = [0.0] + [k / 5.0 for k in (1, 2, 3, 4, 5, 4, 3, 2, 1, 0, -1, -2, -3, -4, -5, -4, -3, -2, -1, 0)]
    ops.timeSeries('Path', 1, '-dt', 1.0, '-values', *path, 0.0)
    ops.pattern('Plain', 1, 1)
    for n, d in ((2, 1), (3, 1), (3, 2), (4, 2)):
        ops.sp(n, d, amplitude)
    ops.constraints('Transformation')
    ops.numberer('Plain')
    ops.system('FullGeneral')
    ops.test('NormDispIncr', 1e-11, 30)
    ops.algorithm('Newton')
    ops.integrator('LoadControl', 1.0)
    ops.analysis('Static', '-noWarnings')
    force = []
    for step in range(20):
        assert ops.analyze(1) == 0, step
        ops.reactions()
        force.append(sum(ops.nodeReaction(n, 2) for n in top) / 0.1 / s0)
    ops.wipe()
    return np.array(force)


def test_shell_back_at_zero_strain_is_closed_in_pa(capfd):
    """Back at zero strain the round-off of the stress comes from the plastic strain, so it must count in the stop."""
    for amplitude in np.linspace(0.001, 0.025, 25):
        assert np.abs(_cycle(amplitude, 1e6) - _cycle(amplitude, 1.0)).max() < 1e-6, amplitude
    said = ''.join(capfd.readouterr())
    assert 'More than' not in said, f"{said.count('More than')} trials took all their passes"
