"""WP-1571 -- ASDShellQ4 and ASDShellT3 after a database restore, and their damping output.

#1571  `-pDelta`: its block of the record was written over the initial displacements.
#1572  `-corotational`: the reference centre and the rotation vectors came back as z, y, x
       (three `pos++` in the arguments of one call).
#1581  A restore into a model that is still in memory crashed: the new coordinate
       transformation had no nodes, and nobody calls setDomain() again.
#1624  `dampingStresses` of ASDShellQ4 wrote its four Gauss points into the same eight places.
With them: `-damp` crashed in the first step after any restore, because setDomain() skipped
the damping of a received element.

What the user keeps over a restore into the live model has to go on: recorders, Parameters. So the
sections stay, and they have to take a record that does not fit them: another number of layers,
another place in the database.

The restored state is compared with the saved one, and the steps after it with those of a run
that was never interrupted. The nodes carry displacements before the shells are made: an
element takes them as its zero, and #1571 wrote over them.
"""
import os
import subprocess
import sys

import pytest
import test_wp1499_asdshell_state as cracked
import test_wp1573_enhanced_strains as held
from _testbed import ops

np = pytest.importorskip('numpy')

pytestmark = [pytest.mark.zone_a]

OPTIONS = {
    'default': (),
    'pDelta': ('-pDelta',),
    'corotational': ('-corotational',),
    'drillingNL': ('-drillingNL',),
    'pDelta-drillingNL': ('-pDelta', '-drillingNL'),
}
SHELLS = ['ASDShellQ4', 'ASDShellT3']
CASES = [(shell, option) for shell in SHELLS for option in OPTIONS] + [
    ('ASDShellT3', 'reducedIntegration'), ('ASDShellT3', 'reducedIntegration-drillingNL')]
OPTIONS.update({'reducedIntegration': ('-reducedIntegration',),
                'reducedIntegration-drillingNL': ('-reducedIntegration', '-drillingNL')})      # ASDShellT3 only
NX, NZ = 2, 4
TOP = (NX + 1) * NZ + 1


def _begin():
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)


def _four_layers():
    ops.nDMaterial('ElasticIsotropic', 1, 3e4, 0.2)
    ops.nDMaterial('PlateFiber', 2, 1)
    ops.section('LayeredShell', 1, 4, 2, 0.05, 2, 0.05, 2, 0.05, 2, 0.05)


def _strip(shell, options=(), damp=None, mass=0.0, start=True, section=_four_layers, first=1):
    """Elastic layered cantilever, 1 m wide, 4 m high, off the axes and the origin. `first`: the section
    of the first element."""
    _begin()
    e1, e2 = np.array([0.8, 0.6, 0.0]), np.array([0.0, 0.0, 1.0])
    for k in range(NZ + 1):
        for i in range(NX + 1):
            n = 1 + i + k * (NX + 1)
            ops.node(n, *map(float, np.array([3.0, -2.0, 1.0]) + e1 * i / NX + e2 * k))
            if k == 0:
                ops.fix(n, 1, 1, 1, 1, 1, 1)
            elif mass:
                ops.mass(n, mass, mass, mass, 0.0, 0.0, 0.0)
            if start and k:          # every value another one, so that an exchange shows
                for d in range(1, 7):
                    ops.setNodeDisp(n, d, 1e-3 * (n + 0.1 * d), '-commit')
    section()
    if damp:
        ops.damping(damp[0], 1, *damp[1:])
        options = (*options, '-damp', 1)
    e = 0
    for k in range(NZ):
        for i in range(NX):
            a, b, c, d = (1 + i + k * (NX + 1), 2 + i + k * (NX + 1),
                          2 + i + (k + 1) * (NX + 1), 1 + i + (k + 1) * (NX + 1))
            for nodes in [(a, b, c), (a, c, d)] if shell == 'ASDShellT3' else [(a, b, c, d)]:
                e += 1
                ops.element(shell, e, *nodes, first if e == 1 else 1, *options)


def _load():
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    for n in range(TOP, TOP + NX + 1):
        ops.load(n, 0.01, 0.03, -0.3, 0.0, 0.0, 0.0)


def _static(steps):
    ops.wipeAnalysis()
    ops.constraints('Plain')
    ops.numberer('Plain')
    ops.system('UmfPack')
    ops.test('NormDispIncr', 1e-12, 50, 0)
    ops.algorithm('Newton')
    ops.integrator('LoadControl', 0.1)
    ops.analysis('Static', '-noWarnings')
    out = []
    for _ in range(steps):
        assert ops.analyze(1) == 0
        out.append([ops.nodeDisp(TOP, d) for d in range(1, 7)])
    return np.array(out)


def _state():
    return {what: np.array([v for e in ops.getEleTags() for v in ops.eleResponse(e, what)])
            for what in ('strains', 'stresses', 'forces')}


def _apart(a, b):
    return max(abs(a[k] - b[k]).max() / abs(a[k]).max() for k in a)


def _save(folder):
    ops.database('File', str(folder / 'db'))
    ops.save(1)


def _restore(live, folder):
    if not live:
        _begin()
        ops.database('File', str(folder / 'db'))
    ops.restore(1)


def _refused():
    """A step that is not accepted: the model goes back to the last commit."""
    _static(0)
    ops.test('NormDispIncr', 1e-30, 1, 0)
    assert ops.analyze(1) != 0


@pytest.mark.parametrize('live', [False, True], ids=['wipe', 'live'])
@pytest.mark.parametrize('shell, option', CASES)
def test_restore_brings_back_the_state_and_the_path(shell, option, live, tmp_path):
    _strip(shell, OPTIONS[option])
    _load()
    _static(4)
    whole = _static(4)

    _strip(shell, OPTIONS[option])
    _load()
    _static(4)
    saved = _state()
    _save(tmp_path)
    if live:
        _static(3)                   # leave the saved state, then come back to it
        assert _apart(saved, _state()) > 0.1
    _restore(live, tmp_path)
    assert _apart(saved, _state()) < 1e-10
    _refused()                       # the committed values of the transformation have to be right too
    assert abs(_static(4) - whole).max() < 1e-9 * abs(whole).max()


@pytest.mark.parametrize('live', [False, True], ids=['wipe', 'live'])
@pytest.mark.parametrize('when', ['before loadConst', 'after loadConst'])
@pytest.mark.parametrize('shell', SHELLS)
def test_pdelta_keeps_its_frozen_forces(shell, when, live, tmp_path):
    """After `loadConst` the axial forces of -pDelta are frozen. They follow the initial
    displacements in the record, so both have to come back; and a state from before has them free."""
    def lateral(tag):
        ops.timeSeries('Linear', tag)
        ops.pattern('Plain', tag, tag)
        ops.load(TOP, 0.0, 0.02, 0.0, 0.0, 0.0, 0.0)

    def run(option, interrupted=False):
        _strip(shell, option)
        _load()
        if when == 'before loadConst':
            lateral(2)
        _static(6)
        if when == 'after loadConst':
            ops.loadConst('-time', 0.0)
            lateral(2)
            _static(2)
        if interrupted:
            saved = _state()
            _save(tmp_path)
            if live:
                if when == 'before loadConst':
                    ops.loadConst('-time', 0.0)
                _static(2)
                if when == 'after loadConst':
                    assert _apart(saved, _state()) > 1e-3
            _restore(live, tmp_path)
            assert _apart(saved, _state()) < 1e-10
        return _static(3)

    want = run(('-pDelta',))
    assert abs(want - run(())).max() > 1e-3 * abs(want).max()            # the axial forces matter
    assert abs(run(('-pDelta',), interrupted=True) - want).max() < 1e-9 * abs(want).max()


@pytest.mark.parametrize('shell', ['Q4', 'Q4-noeas', 'Q4-drillingNL', 'T3', 'T3-reduced-drillingNL'])
def test_a_cracked_wall_comes_back_into_the_live_model(shell, tmp_path):
    """The stiffness of the first iteration, then the path. With a wall that cracks the damage of -drillingNL and
    the enhanced strains count. Three of these shells go on as if nothing had happened; in the two others the
    concrete itself gives another stress when it is asked again, so there only both restores are the same."""
    out = []
    for how in ('no restore', 'wipe', 'live'):
        top = cracked._wall(cracked.ALL[shell])
        cracked._push(top, 8)
        if how != 'no restore':
            folder = tmp_path / how
            folder.mkdir()
            saved = cracked._state()
            _save(folder)
            if how == 'live':
                cracked._push(top, 4, 3e-4)
                assert cracked._apart(saved, cracked._state()) > 0.1
            _restore(how == 'live', folder)
        cracked._analysis(('DisplacementControl', top[0], 1, 1e-4))
        ops.algorithm('Linear')                  # one step with the restored stiffness, whatever it leaves over
        assert ops.analyze(1) == 0
        out.append((np.array(ops.nodeDisp(top[1])), cracked._push(top, 3), cracked._read('stresses')))
    exact = shell not in ('Q4-noeas', 'T3')
    for a, b in [(out[1], out[2])] + ([(out[0], out[1])] if exact else []):
        for x, y in zip(a, b):
            assert abs(x - y).max() < 1e-9 * abs(x).max()


# --- a live section gets a record that does not fit it -----------------------------

def _layers(n, kind='LayeredShell'):
    def section():
        ops.nDMaterial('ElasticIsotropic', 1, 3e4, 0.2)
        ops.nDMaterial('PlateFiber', 2, 1)
        ops.section(kind, 1, n, *[x for k in range(n) for x in (2, 0.03 + 0.01 * k)])
    return section


def _first_layered():
    ops.nDMaterial('ElasticIsotropic', 11, 2e4, 0.2)
    ops.nDMaterial('PlateFiber', 12, 11)
    ops.section('LayeredShell', 9, 3, 12, 0.05, 12, 0.1, 12, 0.05)


def _first_plain():
    ops.section('ElasticMembranePlateSection', 9, 2e4, 0.2, 0.2, 0.0)


def _modified():
    ops.section('ElasticMembranePlateSection', 5, 3e4, 0.2, 0.2, 0.0)
    ops.section('LadrunoShellModifier', 1, 5, '-f11', 0.5, '-m11', 0.3)


def _parallel_bars(n):
    def section():
        ops.nDMaterial('ElasticIsotropic', 1, 3e4, 0.2)
        ops.nDMaterial('PlateFiber', 2, 1)
        for k in range(n):
            ops.uniaxialMaterial('Elastic', 20 + k, 2e5 / (k + 1))
        ops.uniaxialMaterial('Parallel', 3, *[20 + k for k in range(n)])
        ops.nDMaterial('PlateRebar', 4, 3, 90.0)
        ops.section('LayeredShell', 1, 4, 2, 0.1, 4, 0.002, 4, 0.002, 2, 0.1)
    return section


SECTIONS = {        # the sections of the save, and those of the model it comes into
    '5 layers into 3': ((_layers(5),), (_layers(3),)),
    '3 layers into 5': ((_layers(3),), (_layers(5),)),
    '5 thermal layers into 3': ((_layers(5, 'LayeredShellThermal'),), (_layers(3, 'LayeredShellThermal'),)),
    '3 thermal layers into 9': ((_layers(3, 'LayeredShellThermal'),), (_layers(9, 'LayeredShellThermal'),)),
    '9 thermal layers into 3': ((_layers(9, 'LayeredShellThermal'),), (_layers(3, 'LayeredShellThermal'),)),
    'modified section, moved record': ((_modified, _first_layered), (_modified, _first_plain)),
    'parallel bars, moved record': ((_parallel_bars(2), _first_layered), (_parallel_bars(2), _first_plain)),
    '4 parallel bars into 2': ((_parallel_bars(4),), (_parallel_bars(2),)),
    'layers into a plain section': ((_four_layers,), (lambda: ops.section('ElasticMembranePlateSection', 1, 2e4, 0.2, 0.2, 0.0),)),
}


def _with_sections(shell, case, live, options=()):
    define = SECTIONS[case][live] if case in SECTIONS else (_four_layers,)
    _strip(shell, options, section=lambda: [f() for f in define], first=9 if len(define) > 1 else 1)
    _load()


def _write(shell, case, folder, options=()):
    """In a process of its own: the path to the end, with a save after four steps."""
    _with_sections(shell, case, False, options)
    _static(4)
    saved = _state()
    ops.database('File', os.path.join(folder, 'db'))
    ops.save(1)
    np.savez(os.path.join(folder, 'want.npz'), path=_static(4), **saved)


def _read_into(shell, case, folder, options=()):
    """In a process of its own: the save comes into a model with the other sections. Its elements are the
    same, and it was saved too, so the restore keeps them."""
    _with_sections(shell, case, True, options)
    _static(2)
    ops.database('File', os.path.join(folder, 'db'))
    ops.save(2)
    _static(2)
    ops.restore(1)
    want = np.load(os.path.join(folder, 'want.npz'))
    kept = ('forces',) if shell == 'ShellMITC4' else ('strains', 'stresses', 'forces')      # the others come with a step
    assert _apart({k: want[k] for k in kept}, _state()) < 1e-10
    assert abs(_static(4) - want['path']).max() < 1e-9 * abs(want['path']).max()


def _own_process(call):
    done = subprocess.run([sys.executable, '-c', f'import {__name__.rsplit(".")[-1]} as t; t.{call}'],
                          env={**os.environ, 'PYTHONPATH': os.pathsep.join([os.path.dirname(__file__), *sys.path])},
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=120)
    assert done.returncode == 0, done.stdout[-1500:]
    assert 'makes the model anew' not in done.stdout and 'rebuil' not in done.stdout, done.stdout[-1500:]


@pytest.mark.parametrize('case', SECTIONS)
@pytest.mark.parametrize('shell', [*SHELLS, 'ShellMITC4'])
def test_a_live_section_takes_another_record(shell, case, tmp_path):
    """Once the shells kept their sections, five layers were written over three: the end of the process. Two of the
    objects inside read at the place of their last save: an error, or the values of another one."""
    _own_process(f'_write({shell!r}, {case!r}, {str(tmp_path)!r})')
    _own_process(f'_read_into({shell!r}, {case!r}, {str(tmp_path)!r})')


@pytest.mark.parametrize('saved, live', [('-corotational', ''), ('', '-corotational')], ids=['into linear', 'into corotational'])
@pytest.mark.parametrize('shell', SHELLS)
def test_a_live_shell_takes_another_transformation(shell, saved, live, tmp_path):
    _own_process(f'_write({shell!r}, "", {str(tmp_path)!r}, {tuple(saved.split())!r})')
    _own_process(f'_read_into({shell!r}, "", {str(tmp_path)!r}, {tuple(live.split())!r})')


# --- what the user keeps over a restore into the live model ------------------------

@pytest.mark.parametrize('shell', SHELLS)
def test_recorders_go_on_after_a_restore_in_place(shell, tmp_path):
    """recvSelf() made new sections, and a recorder went on with the deleted ones: layers of another
    Gauss point in the file, without a message, or a crash."""
    _strip(shell)
    _load()
    _static(4)
    elements = ops.getEleTags()
    what = {(g, k): ('material', str(g), 'fiber', str(k), 'stresses')
            for g in range(1, 5 if shell == 'ASDShellQ4' else 4) for k in range(1, 5)}
    what[0] = ('material', '1', 'force')
    for i, w in enumerate(what.values()):
        ops.recorder('Element', '-file', str(tmp_path / str(i)), '-precision', 17, '-ele', *elements, *w)
    _save(tmp_path)
    truth = []
    for steps in (2, 3):
        for _ in range(steps):
            _static(1)
            truth.append([[v for e in elements for v in ops.eleResponse(e, *w)] for w in what.values()])
        if steps == 2:
            ops.restore(1)
    ops.remove('recorders')
    for i, w in enumerate(what.values()):
        file, want = np.loadtxt(tmp_path / str(i)), np.array([row[i] for row in truth])
        assert file.shape == want.shape
        assert abs(file - want).max() < 1e-12 * abs(want).max(), w


@pytest.mark.parametrize('what', [('E',), ('fiber', '3', 'E')], ids=['section', 'layer'])
@pytest.mark.parametrize('shell', SHELLS)
def test_parameters_go_on_after_a_restore_in_place(shell, what, tmp_path):
    def run(how):
        _strip(shell, start=False)
        _load()
        for e in ops.getEleTags():
            ops.parameter(e, 'element', e, *what)
        _static(4)
        if how == 'restore':
            _save(tmp_path)
            _static(2)
            ops.restore(1)
        if how != 'unchanged':
            for e in ops.getEleTags():
                ops.updateParameter(e, 1.5e4)
        return _static(3)
    want = run('no restore')
    assert abs(want - run('unchanged')).max() > 1e-2 * abs(want).max()
    assert abs(run('restore') - want).max() < 1e-9 * abs(want).max()


@pytest.mark.parametrize('damp, words, value', [
    (('SecStif', 0.002), ('damp', 'dampingFactor'), 0.01),               # as the frame elements have it
    (('SecStif', 0.002), ('dampingFactor', 'x'), 0.01),                  # all that was heard before WP-1571
    (('Uniform', 0.05, 0.5, 50.0), ('damping', 'dampingRatio'), 0.2),
    (('Uniform', 0.05, 0.5, 50.0), ('dampingRatio',), 0.2)], ids=['SecStif', 'SecStif-and-a-word', 'Uniform-damping', 'Uniform'])
@pytest.mark.parametrize('shell', SHELLS)
def test_a_damping_parameter_goes_on_after_a_restore_in_place(shell, damp, words, value, tmp_path):
    def run(live, change=True):
        folder = tmp_path / f'{live}{change}'
        folder.mkdir()
        _damped(shell, damp)
        parameter = lambda: [ops.parameter(e, 'element', e, *words) for e in ops.getEleTags()]
        if live:
            parameter()
        _vibrate(5)
        _save(folder)
        if live:
            _vibrate(3)
        _restore(live, folder)
        if not live:
            parameter()
        if change:
            for e in ops.getEleTags():
                ops.updateParameter(e, value)
        return _vibrate(5)
    want = run(False)
    assert abs(run(True, change=False) - want).max() > 1e-3 * abs(want).max()
    assert abs(run(True) - want).max() < 1e-9 * abs(want).max()


def _parameter_without_a_name(shell):
    _strip(shell)
    try:
        ops.parameter(1, 'element', 1)
    except ops.OpenSeesError:
        pass


@pytest.mark.parametrize('shell', SHELLS)
def test_a_parameter_without_a_name_is_refused(shell):
    _own_process(f'_parameter_without_a_name({shell!r})')         # it ended the process


@pytest.mark.parametrize('live', [False, True], ids=['wipe', 'live'])
@pytest.mark.parametrize('seed, steps', [(58, 7), (167, 4)])
def test_a_held_shell_comes_back_held(seed, steps, live, tmp_path):
    """The forces of a held ASDShellQ4 (WP-1573) are those of its sections. That it is held was not in the
    record, and until the next step its forces were off by 9 and 37 %."""
    held._plastic_shell(10, *held._random_shell(seed))
    assert ops.analyze(steps) == 0
    assert held._open_residual() > 1e-3
    saved = np.array(ops.eleResponse(1, 'forces'))
    _save(tmp_path)
    if live:
        assert ops.analyze(1) == 0
    _restore(live, tmp_path)
    assert abs(np.array(ops.eleResponse(1, 'forces')) - saved).max() < 1e-12 * abs(saved).max()
    ops.save(2)                      # and once more, from the restored shell
    _begin()
    ops.database('File', str(tmp_path / 'db'))
    ops.restore(2)
    assert abs(np.array(ops.eleResponse(1, 'forces')) - saved).max() < 1e-12 * abs(saved).max()


def test_the_warning_about_a_held_shell_belongs_to_its_state(tmp_path, capfd):
    """It is printed in the step after the one that was accepted, once in a model. After a restore into the live
    model it came in the first step of the restored state, and not again when the shell was held again."""
    def said():
        return 'a step was accepted with this shell out of balance' in capfd.readouterr().err

    held._plastic_shell(10, *held._random_shell(58))
    assert ops.analyze(3) == 0
    _save(tmp_path)
    for _ in range(2):
        said()
        assert ops.analyze(3) == 0               # held in the last one of them
        assert not said()
        ops.restore(1)
        assert ops.analyze(1) == 0 and not said()
        ops.restore(1)
    for _ in range(2):
        assert ops.analyze(4) == 0
        assert said()
        ops.restore(1)


# --- damping -------------------------------------------------------------------

DT = 0.005


def _vibrate(steps):
    ops.wipeAnalysis()
    ops.constraints('Plain')
    ops.numberer('Plain')
    ops.system('UmfPack')
    ops.test('NormDispIncr', 1e-12, 50, 0)
    ops.algorithm('Newton')
    ops.integrator('Newmark', 0.5, 0.25)
    ops.analysis('Transient', '-noWarnings')
    out = []
    for _ in range(steps):
        assert ops.analyze(1, DT) == 0
        out.append([ops.nodeDisp(TOP, d) for d in range(1, 7)])
    return np.array(out)


def _damped(shell, damp):
    _strip(shell, damp=damp, mass=1e-3, start=False)
    ops.timeSeries('Constant', 1)
    ops.pattern('Plain', 1, 1)
    ops.load(TOP, 0.02, 0.05, 0.0, 0.0, 0.0, 0.0)


@pytest.mark.parametrize('damp', [('Uniform', 0.05, 0.5, 50.0), ('SecStif', 0.002)], ids=['Uniform', 'SecStif'])
@pytest.mark.parametrize('shell', SHELLS)
def test_damped_shell_goes_on_after_a_restore(shell, damp, tmp_path):
    """It crashed. The memory of the filters is not in the record (#1742), so the path is not that of a run
    without a restore, only near it; but it is the same after a `wipe` and in a live model."""
    _damped(shell, damp)
    _vibrate(10)
    whole = _vibrate(10)
    _damped(shell, None)
    _vibrate(10)
    undamped = _vibrate(10)
    paths = []
    for live in (False, True):
        folder = tmp_path / str(live)
        folder.mkdir()
        _damped(shell, damp)
        _vibrate(10)
        _save(folder)
        if live:
            _vibrate(5)
        _restore(live, folder)
        paths.append(_vibrate(10))
    size = abs(whole).max()
    assert size > 1e-4
    assert abs(paths[1] - paths[0]).max() < 1e-9 * size
    assert abs(paths[0] - whole).max() < 0.03 * size < abs(undamped - whole).max()


@pytest.mark.parametrize('damp', [('Uniform', 0.05, 0.5, 50.0), ('SecStif', 0.01)], ids=['Uniform', 'SecStif'])
@pytest.mark.parametrize('shell', SHELLS)
def test_a_damping_without_a_factor_into_one_that_has_it(shell, damp, tmp_path):
    """The live damping kept its `-factor`, here 0: forces 14 % off."""
    paths = []
    for live in (False, True):
        folder = tmp_path / str(live)
        folder.mkdir()
        _damped(shell, damp)
        _vibrate(5)
        _save(folder)
        if live:
            ops.timeSeries('Constant', 7, '-factor', 0.0)
            ops.damping(damp[0], 2, *damp[1:], '-factor', 7)
            ops.region(1, '-ele', *ops.getEleTags(), '-damp', 2)
            _vibrate(3)
        _restore(live, folder)
        paths.append(_vibrate(5))
    assert abs(paths[1] - paths[0]).max() < 1e-9 * abs(paths[0]).max()


@pytest.mark.parametrize('shell', [*SHELLS, 'ShellMITC4'])
def test_rayleigh_with_the_committed_stiffness_after_it_was_off(shell, tmp_path):
    """`rayleigh 0 0 0 0` deletes the stiffness of the last commit, and the restored factor asks for it: the end
    of the process in the next step. In every element that leaves its damping to Element; eight do not (#1667)."""
    paths = []
    for live in (False, True):
        folder = tmp_path / str(live)
        folder.mkdir()
        _damped(shell, None)
        ops.rayleigh(0.0, 0.0, 0.0, 0.01)
        _vibrate(5)
        _save(folder)
        if live:
            ops.rayleigh(0.0, 0.0, 0.0, 0.0)
            _vibrate(3)
        _restore(live, folder)
        paths.append(_vibrate(5))
    assert abs(paths[1] - paths[0]).max() < 1e-9 * abs(paths[0]).max()


@pytest.mark.parametrize('shell', SHELLS)
def test_damping_stresses_of_every_gauss_point(shell):
    """SecStif damping is beta/dt times the change of the stress in the step, point by point."""
    beta = 0.002
    _damped(shell, ('SecStif', beta))
    _vibrate(1)
    before = {e: np.array(ops.eleResponse(e, 'stresses')) for e in ops.getEleTags()}
    _vibrate(1)
    points = 4 if shell == 'ASDShellQ4' else 3
    for e in ops.getEleTags():
        now = np.array(ops.eleResponse(e, 'stresses'))
        got = np.array(ops.eleResponse(e, 'dampingStresses'))
        want = beta / DT * (now - before[e])
        assert got.size == 8 * points
        assert abs(got - want).max() < 1e-9 * abs(want).max()
    rows = want.reshape(points, 8)
    assert abs(rows - rows[0]).max() > 1e-3 * abs(want).max()      # the points do differ

@pytest.mark.parametrize('shell', SHELLS)
def test_a_shell_without_damping_can_be_asked_for_it(shell, tmp_path):
    """Both ended the process: the question about the array `m_damping` was always true."""
    _strip(shell, mass=1e-3)
    assert not ops.eleResponse(1, 'dampingStresses')
    ops.parameter(1, 'element', 1, 'dampingFactor', 'x')


@pytest.mark.parametrize('shell', SHELLS)
def test_a_state_without_damping_into_a_model_that_has_it(shell, tmp_path):
    """A recorder of the damping lives through the restore, the damping does not."""
    def build():
        _strip(shell, mass=1e-3, start=False)
        ops.timeSeries('Constant', 1)
        ops.pattern('Plain', 1, 1)
        ops.load(TOP, 0.02, 0.05, 0.0, 0.0, 0.0, 0.0)
        _vibrate(5)
    build()
    whole = _vibrate(5)
    build()
    _save(tmp_path)
    ops.damping('SecStif', 1, 0.002)
    ops.region(1, '-ele', *ops.getEleTags(), '-damp', 1)
    ops.recorder('Element', '-file', str(tmp_path / 'damping'), '-ele', 1, 'dampingStresses')
    _vibrate(3)
    ops.restore(1)
    assert abs(_vibrate(5) - whole).max() < 1e-9 * abs(whole).max()
    ops.remove('recorders')
    rows = np.loadtxt(tmp_path / 'damping')
    assert abs(rows[:3]).max() > 0.0 and not rows[3:].any()
