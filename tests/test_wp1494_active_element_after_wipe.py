"""WP-1494 -- a material that is tried after `wipe` or `remove element` must not ask the deleted element for its size.

`ops_TheActiveElement` kept pointing to the last element that was updated. The materials with a crack band, and ASDSteel1D,
read the size of the element through it on their first trial. The testers of materials (`testUniaxialMaterial`, `NDTest`)
then crashed the process, or went on with a size out of freed memory. Each case runs in a process of its own, and has to
give the stress of a process that never had an element.
"""
import os

import pytest

from _testbed.subprocess_run import run_python_script

_CHILD = r"""
import sys
from _testbed._ops import ops
law, before = sys.argv[1:3]
SIZE = 250.0                                                  # of the truss: a stress with its size would differ

def material(tag):
    if law == 'ASDSteel1D':
        ops.uniaxialMaterial(law, tag, 200000.0, 491.0, 652.3, 0.10)
    elif law == 'ASDConcrete1D':
        ops.uniaxialMaterial(law, tag, 30000.0, '-Te', 0.0, 1e-4, 1e-3, '-Ts', 0.0, 3.0, 0.3, '-Td', 0.0, 0.0, 0.9,
                             '-Ce', 0.0, 1e-3, 4e-3, '-Cs', 0.0, 30.0, 6.0, '-Cd', 0.0, 0.0, 0.8, '-autoRegularization', 100.0)
    else:
        ops.nDMaterial(law, tag, 30000.0, 0.2, '-Te', 0.0, 1e-4, 1e-3, '-Ts', 0.0, 3.0, 0.3, '-Td', 0.0, 0.0, 0.9,
                       '-Ce', 0.0, 1e-3, 4e-3, '-Cs', 0.0, 30.0, 6.0, '-Cd', 0.0, 0.0, 0.8, '-autoRegularization', 100.0)

def stress(tag):
    if law == 'ASDConcrete3D':
        ops.NDTest('SetStrain', tag, 6e-4, 0.0, 0.0, 0.0, 0.0, 0.0)
        return ops.NDTest('GetStress', tag)[0]
    ops.testUniaxialMaterial(tag); ops.setStrain(6e-4)
    return ops.getStress()

ops.model('basic', '-ndm', 1, '-ndf', 1)
if before != 'nothing':
    ops.uniaxialMaterial('Elastic', 1, 1000.0)
    for n in range(4):
        ops.node(n, n*SIZE); ops.element('Truss', n, n-1, n, 1.0, 1) if n else ops.fix(0, 1)
    ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(3, 0.1)
    ops.constraints('Plain'); ops.numberer('Plain'); ops.system('BandGeneral'); ops.test('NormDispIncr', 1e-10, 20)
    ops.algorithm('Newton'); ops.integrator('LoadControl', 1.0); ops.analysis('Static')
    assert ops.analyze(2) == 0
    if before == 'wipe':
        ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
    else:
        for n in (1, 2, 3):                                   # the last one updated is the one that counts
            ops.remove('element', n)
material(7)
print('STRESS %.17g' % stress(7))
"""


def _stress(law, before):
    code, out = run_python_script(_CHILD, argv=[law, before], cwd=os.path.dirname(os.path.abspath(__file__)), timeout=120)
    found = [line.split()[1] for line in out.splitlines() if line.startswith('STRESS ')]
    assert code == 0 and len(found) == 1, f'{law} after {before}: the process ended with {code}\n{out[-1500:]}'
    return float(found[0])


@pytest.mark.zone_a
@pytest.mark.parametrize('law', ['ASDSteel1D', 'ASDConcrete1D', 'ASDConcrete3D'])
def test_a_material_after_the_last_element_is_gone(law):
    fresh = _stress(law, 'nothing')
    assert abs(fresh) > 0.1
    for before in ('wipe', 'remove element'):
        assert _stress(law, before) == fresh, before
