"""WP-1575 (#1497) -- the J2 materials in a database.

What a restored J2 material did not get back, each one with the test that shows it:

* the tangent. It is not in the record, and nothing set it: memory nobody had written (J2ThreeDimensional) or zeros (the other
  views). A shell that asks its section for a tangent before the first strain -- ShellMITC4 and ShellMITC9 take their drilling
  stiffness from it in setDomain(), and a `PlateFiber` section has no initial tangent of its own -- was another shell then.
  Now it is the elastic tangent until the first strain comes in, as in a new material.
* the class tag. J2PlaneStrain, J2PlaneStress, J2AxiSymm and J2PlateFiber came back with class tag 0, so the next `save` wrote a
  database that no restore could read.
* the trial hardening of J2BeamFiber2d. An elastic step commits it as it is, so the first one after a restore set it to zero.
* the out-of-plane strain of J2PlaneStress was not set before the first commit: a refused first step, or a save before the first
  step, went on from what was in the memory.

The record is the same as before, so an older database still restores. What must not change: a run that is not restored.

Run as a script it is the child process of the memory tests.
"""
import json
import os
import subprocess
import sys

import pytest

from _testbed import ops
from _testbed.subprocess_run import pinned_child

np = pytest.importorskip('numpy')

pytestmark = [pytest.mark.zone_a]

E, NU, SY = 30000.0, 0.2, 30.0
J2 = (E / 3 / (1 - 2 * NU), E / 2 / (1 + NU), SY, 1.5 * SY, 50.0, 0.02 * E)      # K, G, sig0, sigInf, delta, H


def elastic(view, e=E, nu=NU):
    """The elastic matrix of a view, from E and nu."""
    g, lam = e / 2 / (1 + nu), e * nu / (1 + nu) / (1 - 2 * nu)
    size, normal = {'PlaneStrain': (3, 2), 'PlaneStress': (3, 2), 'PlateFiber': (5, 2), 'AxiSymm': (4, 3)}[view]
    d = np.zeros((size, size))
    for i in range(size):
        d[i, i] = g
    a, b = (e / (1 - nu * nu), nu * e / (1 - nu * nu)) if view in ('PlaneStress', 'PlateFiber') else (lam + 2 * g, lam)
    d[:normal, :normal] = b
    for i in range(normal):
        d[i, i] = a
    return d


# --- the models: one element (two triangles), and how far to load it ----------------------------------------------------------

QUAD = {1: (1.0, 0.0), 2: (2.0, 0.0), 3: (2.1, 1.0), 4: (1.0, 1.1)}
NINE = {1: (1, 0), 2: (2, 0), 3: (2, 1), 4: (1, 1), 5: (1.5, 0), 6: (2, .5), 7: (1.5, 1), 8: (1, .5), 9: (1.5, .5)}
CUBE = {1: (0, 0, 0), 2: (1, 0, 0), 3: (1, 1, 0), 4: (0, 1, 0), 5: (0, 0, 1), 6: (1, 0, 1.1), 7: (1, 1.1, 1), 8: (0, 1, 1)}


def _plane(element, *options, xy=QUAD, held=(1, 2), load=(12.0, 7.2)):
    def build():
        ops.nDMaterial('J2Plasticity', 1, *J2)
        for n, x in xy.items():
            ops.node(n, *map(float, x))
        for n in held:
            ops.fix(n, 1, 1)
        ops.element(element, 1, *xy, *options)
        return 3, load
    return 2, 2, build


def _brick(load=(4.9, 0.0, 3.5)):
    def build():
        ops.nDMaterial('J2Plasticity', 1, *J2)
        for n, x in CUBE.items():
            ops.node(n, *map(float, x))
        for n in (1, 2, 3, 4):
            ops.fix(n, 1, 1, 1)
        ops.element('stdBrick', 1, *CUBE, 1)
        return 7, load
    return 3, 3, build


LAYERS = {
    'PlateFiber': (('PlateFiber', 11, 1),),                                          # J2ThreeDimensional
    'PlaneStress': (('PlaneStress', 10, 1), ('PlateFromPlaneStress', 11, 10, J2[1])),  # J2ThreeDimensional
    'J2PlateFiber': (),                                                              # the J2 in its own view
    'J2PlaneStress': (('PlateFromPlaneStress', 11, 1, J2[1]),),
}


def _layer(kind, first=0, material=J2):
    """The material of a shell layer; returns its tag."""
    if kind == 'J2PlateFibre':
        ops.nDMaterial('J2PlateFibre', first + 1, E, NU, SY, 0.02 * E, 0.0)
        return first + 1
    ops.nDMaterial('J2Plasticity', first + 1, *material)
    for name, tag, *args in LAYERS[kind]:
        ops.nDMaterial(name, first + tag, first + args[0], *args[1:])
    return first + (11 if LAYERS[kind] else 1)


LOADS = {'ShellMITC4': 88.0, 'ShellMITC9': 48.0, 'ShellDKGQ': 76.0, 'ASDShellQ4': 76.0, 'ASDShellT3': 56.0}


def _shell(element, layer, section, *options):
    """A plate of 10 x 10 x 1, held at one side."""
    def build():
        mat = _layer(layer)
        if section == 'plate':
            ops.section('PlateFiber', 1, mat, 1.0)
        else:
            ops.section('LayeredShell', 1, 3, mat, 0.4, mat, 0.2, mat, 0.4)
        xy = NINE if element == 'ShellMITC9' else {n: NINE[n] for n in (1, 2, 3, 4)}
        for n, (x, y) in xy.items():
            ops.node(n, 10.0 * x, 10.0 * y, 0.0)
            if y == 0:
                ops.fix(n, 1, 1, 1, 1, 1, 1)
        for e, nodes in enumerate([(1, 2, 3), (1, 3, 4)] if element == 'ASDShellT3' else [tuple(xy)], 1):
            ops.element(element, e, *nodes, 1, *options)
        load = LOADS[element]
        return 4, (load, 0.0, 0.01 * load, 0.0, 0.0, 0.0)
    return 3, 6, build


def _beam(ndm, element='dispBeamColumn', load=4.4):
    """A cantilever of NDFiber sections."""
    def build():
        ops.nDMaterial('J2BeamFiber', 1, E, NU, SY, 0.02 * E, 0.0)
        ops.node(1, *[0.0] * ndm)
        ops.node(2, 5.0, *[0.0] * (ndm - 1))
        ops.fix(1, *[1] * (3 if ndm == 2 else 6))
        ops.section('NDFiber', 1)
        ops.patch('rect', 1, 4, 1 if ndm == 2 else 2, -0.5, -0.5, 0.5, 0.5)
        ops.geomTransf('Linear', 1, *(() if ndm == 2 else (0, 0, 1)))
        ops.beamIntegration('Legendre', 1, 1, 3)
        ops.element(element, 1, 1, 2, 1, 1)
        return 2, (load, 0.25 * load, *[0.0] * (1 if ndm == 2 else 4))
    return ndm, 3 if ndm == 2 else 6, build


MODELS = {
    'J2PlaneStrain': _plane('quad', 1.0, 'PlaneStrain', 1),
    'J2PlaneStress': _plane('quad', 1.0, 'PlaneStress', 1),
    'J2AxiSymm': _plane('bbarQuad', 1.0, 1, load=(11.0, 6.6)),
    'J2AxiSymm-LadrunoQuad': _plane('LadrunoQuad', 1, '-thick', 1.0, '-type', 'AxiSymmetric', load=(32.5, 19.5)),
    'J2ThreeDimensional': _brick(),
    'J2PlateFiber': _shell('ShellMITC4', 'J2PlateFiber', 'layered'),
    'J2PlaneStress-shell': _shell('ShellMITC4', 'J2PlaneStress', 'layered'),
    'J2PlateFibre': _shell('ShellMITC4', 'J2PlateFibre', 'layered'),
    'J2BeamFiber2d': _beam(2),
    'J2BeamFiber3d': _beam(3),
    'J2BeamFiber2d-force': _beam(2, 'forceBeamColumn'),
}
PATH = (0.5, 1.0, 1.3, 1.1, 0.9, 1.4, 1.5)      # load factors: yields, unloads a little, yields further


def _start(model):
    ndm, ndf, build = model
    ops.wipe()
    ops.model('basic', '-ndm', ndm, '-ndf', ndf)
    node, load = build()
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    ops.load(node, *load)
    _analysis()


def _analysis(iterations=50):
    ops.wipeAnalysis()
    ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
    # the plane stress of J2PlaneStress is closed to 1e-8 of the yield stress: below that Newton only walks around. The shells
    # are ten times as large as the others.
    ops.test('NormDispIncr', 1e-9 if len(ops.nodeDisp(1)) == 6 else 1e-10, iterations, 0)
    ops.algorithm('Newton')
    ops.integrator('LoadControl', 1.0)
    ops.analysis('Static', '-noWarnings')


def _state():
    return [v for n in ops.getNodeTags() for v in ops.nodeDisp(n)], [v for e in ops.getEleTags() for v in ops.eleForce(e)]


def _go(first, last=len(PATH), path=PATH):
    """The steps first..last-1: iterations, displacements, forces of each."""
    rows = []
    for k in range(first, last):
        ops.integrator('LoadControl', path[k] - (path[k - 1] if k else 0.0))
        assert ops.analyze(1) == 0, 'step %d' % k
        rows.append((ops.testIter(), *_state()))
    return rows


def _save(name):
    ops.database('File', str(name))
    ops.save(1)


def _restore(name, model, how='wipe'):
    if how == 'wipe':
        ops.wipe()
        ops.model('basic', '-ndm', model[0], '-ndf', model[1])
    elif how == 'other':                        # another material holds the tag
        ops.wipe()
        ops.model('basic', '-ndm', model[0], '-ndf', model[1])
        ops.nDMaterial('J2Plasticity', 1, 1.0, 0.5, 1e-3, 1e-3, 0.0, 0.0)
    ops.database('File', str(name))
    ops.restore(1)
    _analysis()


def _apart(a, b):
    """Largest difference over the largest value, displacements and forces by themselves, the worst of the rows."""
    assert len(a) == len(b) > 0
    worst = 0.0
    for k in (-2, -1):
        x, y = (np.array([r[k] for r in rows]) for rows in (a, b))
        assert np.isfinite(x).all()
        worst = max(worst, np.abs(x - y).max() / np.abs(x).max()) if np.isfinite(y).all() else np.inf
    return worst


def _yields(rows):
    """The step to 1.3 is not the elastic answer, or there is no history to lose."""
    u1, u3 = (np.array(rows[k][1]) for k in (0, 2))
    assert np.abs(u3 / PATH[2] * PATH[0] - u1).max() > 1e-3 * np.abs(u1).max()


# --- shells on the J2 layers ---------------------------------------------------------------------------------------------------

# ASDShellQ4 with its enhanced strains, its default, comes back to these limits since #1613 (#1573)
SHELLS = {
    'ShellMITC4': (), 'ShellMITC9': (), 'ShellDKGQ': (), 'ASDShellQ4': (), 'ASDShellQ4 -noeas': ('-noeas',),
    'ASDShellT3': (),
}


@pytest.mark.parametrize('section', ['plate', 'layered'])
@pytest.mark.parametrize('layer', LAYERS)
@pytest.mark.parametrize('element', SHELLS)
def test_a_shell_goes_on_after_a_restore(element, layer, section, tmp_path):
    model = _shell(element.split()[0], layer, section, *SHELLS[element])
    _start(model)
    whole = _go(0)
    _yields(whole)
    for saved in (3, 5):
        _start(model)
        _go(0, saved)
        before = [_state()]
        _save(tmp_path / str(saved))
        _restore(tmp_path / str(saved), model)
        # a PlateFiber section answers its present tangent when it is asked for the initial one, and ASDShellT3 takes the
        # thickness for its shear stabilization from that: in a yielding step another one than the elastic tangent gives
        if (element, section, saved) != ('ASDShellT3', 'plate', 3):
            assert _apart(before, [_state()]) < 1e-7
        rest = _go(saved)
        assert _apart(whole[saved:], rest) < 1e-7
        if element in ('ShellMITC4', 'ShellMITC9'):         # they ask for everything again in every iteration
            assert [r[0] for r in rest] == [r[0] for r in whole[saved:]]


# --- the tangent before the first strain -----------------------------------------------------------------------------------------

def _tangent(element=1, fiber=True):
    d = np.array(ops.eleResponse(element, 'material', '1', *(('fiber', '1') if fiber else ()), 'tangent'))
    return d.reshape((int(round(len(d) ** 0.5)),) * 2)


TANGENTS = {
    # elements that do not evaluate when they are restored, so this is what the material itself came back with
    'J2ThreeDimensional-PlateFiber': (_shell('ShellMITC4', 'PlateFiber', 'layered'), 'PlateFiber'),
    'J2PlateFiber': (_shell('ShellMITC4', 'J2PlateFiber', 'layered'), 'PlateFiber'),
    'J2PlaneStress': (_shell('ShellMITC4', 'J2PlaneStress', 'layered'), 'PlateFiber'),
    'J2PlaneStress-enhancedQuad': (_plane('enhancedQuad', 1.0, 'PlaneStress', 1), 'PlaneStress'),
    'J2PlaneStrain-enhancedQuad': (_plane('enhancedQuad', 1.0, 'PlaneStrain', 1), 'PlaneStrain'),
    'J2AxiSymm-nineNodeMixedQuad': (_plane('nineNodeMixedQuad', 1, xy=NINE, held=(1, 2, 5)), 'AxiSymm'),
}


@pytest.mark.parametrize('case', TANGENTS)
def test_the_tangent_is_elastic_until_the_first_strain(case, tmp_path):
    model, view = TANGENTS[case]
    _start(model)
    _go(0, 1)                                   # elastic, and the enhanced quad converges
    _save(tmp_path / 'db')
    _restore(tmp_path / 'db', model)
    d = _tangent(fiber=model[1] == 6)
    assert d == pytest.approx(elastic(view), rel=1e-12, abs=1e-9 * E)


@pytest.mark.parametrize('view', ['PlateFiber', 'PlaneStress'])
def test_a_material_without_stiffness(view, tmp_path):
    """The plane stress views divide by a stiffness: K = G = 0 comes back as zeros, not as 0/0."""
    plate = view == 'PlateFiber'

    def build():
        ops.nDMaterial('J2Plasticity', 1, 0.0, 0.0, *J2[2:])
        for n, x in QUAD.items():
            ops.node(n, *x, *([0.0] if plate else []))
        if plate:
            ops.section('LayeredShell', 1, 3, 1, 0.4, 1, 0.2, 1, 0.4)
            ops.element('ShellMITC4', 1, *QUAD, 1)
        else:
            ops.element('enhancedQuad', 1, *QUAD, 1.0, view, 1)
        return 3, [0.0] * (6 if plate else 2)

    model = (3, 6, build) if plate else (2, 2, build)
    _start(model)
    _save(tmp_path / 'db')
    _restore(tmp_path / 'db', model)
    d = _tangent(fiber=plate)
    assert np.array_equal(d, np.zeros_like(d))


def test_two_j2_materials_keep_their_own_tangents(tmp_path):
    """The initial tangent of the J2 classes is one array for all of them: the material restored last must not leave its
    numbers in the others."""
    other = (2 * J2[0], 2 * J2[1], *J2[2:])

    def build():
        for first, material in ((0, J2), (100, other)):
            tag = _layer('PlateFiber', first, material)
            ops.section('PlateFiber', first + 1, tag, 1.0)
            for n in (1, 2, 3, 4):
                x, y = NINE[n]
                ops.node(first + n, 10.0 * x, 10.0 * y, float(first))
                if y == 0:
                    ops.fix(first + n, 1, 1, 1, 1, 1, 1)
            ops.element('ShellMITC4', first + 1, *(first + n for n in (1, 2, 3, 4)), first + 1)
        ops.rigidLink('bar', 4, 104)
        return 4, (180.0, 0.0, 0.0, 0.0, 0.0, 0.0)

    model = 3, 6, build

    def start():
        _start(model)
        ops.constraints('Transformation')

    start()
    whole = _go(0)
    _yields(whole)
    start()
    _go(0, 3)
    _save(tmp_path / 'db')
    _restore(tmp_path / 'db', model)
    ops.constraints('Transformation')
    assert _tangent(1) == pytest.approx(elastic('PlateFiber'), rel=1e-12, abs=1e-9 * E)
    assert _tangent(101) == pytest.approx(elastic('PlateFiber', 2 * E), rel=1e-12, abs=1e-9 * E)
    assert _apart(whole[3:], _go(3)) < 1e-7


# --- every class: restored once, twice, in place ---------------------------------------------------------------------------------

@pytest.mark.parametrize('saved', [0, 3, 4])
@pytest.mark.parametrize('how', ['wipe', 'other', 'in place'])
@pytest.mark.parametrize('name', MODELS)
def test_restored_run_is_the_whole_run(name, how, saved, tmp_path):
    """Saved before the first step, in a step that yields, and in one that unloads, where the next step is elastic too."""
    model = MODELS[name]
    _start(model)
    whole = _go(0)
    _yields(whole)
    _start(model)
    _go(0, saved)
    _save(tmp_path / 'db')
    if how == 'in place':
        assert _go(saved) == whole[saved:]      # the save changes nothing, to the last bit
    _restore(tmp_path / 'db', model, how)
    assert _apart(whole[saved:], _go(saved)) < 1e-7


@pytest.mark.parametrize('name', MODELS)
def test_a_restored_model_can_be_saved_and_restored(name, tmp_path):
    """The second database is written by the restored materials."""
    model = MODELS[name]
    _start(model)
    whole = _go(0)
    _start(model)
    _go(0, 3)
    _save(tmp_path / 'one')
    _restore(tmp_path / 'one', model)
    _save(tmp_path / 'two')                     # as it came back
    _go(3, 5)
    _save(tmp_path / 'three')                   # and two steps later
    _restore(tmp_path / 'two', model)
    assert _apart(whole[3:], _go(3)) < 1e-7
    _restore(tmp_path / 'three', model)
    assert _apart(whole[5:], _go(5)) < 1e-7


RECORDS = {'J2PlaneStrain': 19, 'J2AxiSymm': 19, 'J2ThreeDimensional': 19, 'J2PlaneStress': 20, 'J2PlateFiber': 20,
           'J2PlateFibre': 14, 'J2BeamFiber2d': 9, 'J2BeamFiber3d': 10}


@pytest.mark.parametrize('name', RECORDS)
def test_the_record_keeps_its_length(name, tmp_path):
    """A database finds a vector by its length, so another length is a database that older builds and newer ones cannot share."""
    _start(MODELS[name])
    _save(tmp_path / 'db')
    lengths = {int(f.name.split('.')[-2]) for f in tmp_path.iterdir() if '.VECs.' in f.name}
    assert RECORDS[name] in lengths


# --- memory that nobody has written ------------------------------------------------------------------------------------------------

def _child():
    """Every answer that must not depend on what was in the memory. J2PlaneStress: a first step that is refused, and a save before
    the first step. J2ThreeDimensional: the drilling stiffness and the tangent of a restored shell."""
    import tempfile
    out = {}
    plane, shell = MODELS['J2PlaneStress'], _shell('ShellMITC4', 'PlateFiber', 'plate')
    path = (0.5, 1.0)
    _start(plane)
    out['plane'] = _go(0, 2, path)
    _start(plane)
    _analysis(iterations=1)
    ops.integrator('LoadControl', 2.0)
    assert ops.analyze(1) != 0
    _analysis()
    out['plane refused'] = _go(0, 2, path)
    with tempfile.TemporaryDirectory() as folder:
        _start(plane)
        _save(os.path.join(folder, 'plane'))
        _restore(os.path.join(folder, 'plane'), plane)
        out['plane saved'] = _go(0, 2, path)
        _start(shell)
        _go(0, 3)
        _save(os.path.join(folder, 'shell'))
        out['shell'] = [_state()]
        _restore(os.path.join(folder, 'shell'), shell)
        out['shell restored'] = [_state()]
        layered = _shell('ShellMITC4', 'PlateFiber', 'layered')
        _start(layered)
        _save(os.path.join(folder, 'layered'))
        _restore(os.path.join(folder, 'layered'), layered)
        out['tangent'] = _tangent().tolist()
        ops.wipe()
    print('ROWS ' + json.dumps(out))


@pytest.mark.parametrize('fill', [1, 85])
def test_the_memory_does_not_matter(fill):
    """glibc fills new memory with a byte that we choose, once its thread cache is off; elsewhere the variables do nothing. 1 makes
    -5.3e303 of a double, 85 makes -3.7e-103."""
    argv, env = pinned_child([os.path.abspath(__file__), 'child'])
    env.update(MALLOC_PERTURB_=str(fill), GLIBC_TUNABLES='glibc.malloc.tcache_count=0')
    p = subprocess.run(argv, stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding='utf-8', errors='replace',
                       env=env, timeout=120)
    rows = [line for line in p.stdout.splitlines() if line.startswith('ROWS ')]
    assert p.returncode == 0 and rows, (p.returncode, p.stdout[-1000:], p.stderr[-3000:])
    out = json.loads(rows[0][5:])
    assert _apart(out['plane'], out['plane refused']) < 1e-9
    assert _apart(out['plane'], out['plane saved']) < 1e-9
    assert _apart(out['shell'], out['shell restored']) < 1e-9
    assert np.array(out['tangent']) == pytest.approx(elastic('PlateFiber'), rel=1e-12, abs=1e-9 * E)


if __name__ == '__main__':
    _child()
