"""WP-1571 -- ASDShellQ4 and ASDShellT3 after a database restore, and their damping output.

#1571  `-pDelta`: its block of the record was written over the initial displacements.
#1572  `-corotational`: the reference centre and the rotation vectors came back as z, y, x
       (three `pos++` in the arguments of one call).
#1581  A restore into a model that is still in memory crashed: the new coordinate
       transformation had no nodes, and nobody calls setDomain() again.
#1624  `dampingStresses` of ASDShellQ4 wrote its four Gauss points into the same eight places.
With them: `-damp` crashed in the first step after any restore, because setDomain() skipped
the damping of a received element.

The restored state is compared with the saved one, and the steps after it with those of a run
that was never interrupted. The nodes carry displacements before the shells are made: an
element takes them as its zero, and they are what #1571 and #1572 lose.
"""
import pytest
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
NX, NZ = 2, 4
TOP = (NX + 1) * NZ + 1


def _begin():
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)


def _strip(shell, options=(), damp=None, mass=0.0, start=True):
    """Elastic layered cantilever, 1 m wide, 4 m high, off the axes and the origin."""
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
    ops.nDMaterial('ElasticIsotropic', 1, 3e4, 0.2)
    ops.nDMaterial('PlateFiber', 2, 1)
    ops.section('LayeredShell', 1, 4, 2, 0.05, 2, 0.05, 2, 0.05, 2, 0.05)
    if damp:
        ops.damping(damp[0], 1, *damp[1:])
        options = (*options, '-damp', 1)
    e = 0
    for k in range(NZ):
        for i in range(NX):
            a, b, c, d = (1 + i + k * (NX + 1), 2 + i + k * (NX + 1),
                          2 + i + (k + 1) * (NX + 1), 1 + i + (k + 1) * (NX + 1))
            for nodes in [(a, b, c, d)] if shell == 'ASDShellQ4' else [(a, b, c), (a, c, d)]:
                e += 1
                ops.element(shell, e, *nodes, 1, *options)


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


@pytest.mark.parametrize('live', [False, True], ids=['wipe', 'live'])
@pytest.mark.parametrize('option', OPTIONS)
@pytest.mark.parametrize('shell', SHELLS)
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
    assert abs(_static(4) - whole).max() < 1e-9 * abs(whole).max()


@pytest.mark.parametrize('live', [False, True], ids=['wipe', 'live'])
@pytest.mark.parametrize('shell', SHELLS)
def test_pdelta_keeps_its_frozen_forces(shell, live, tmp_path):
    """After `loadConst` the axial forces of -pDelta are frozen. They follow the initial
    displacements in the record, so both have to come back. The frozen forces shall matter."""
    def first(option):
        _strip(shell, option)
        _load()
        _static(6)
        ops.loadConst('-time', 0.0)
        _static(1)

    def second():
        ops.timeSeries('Linear', 2)
        ops.pattern('Plain', 2, 2)
        ops.load(TOP, 0.0, 0.02, 0.0, 0.0, 0.0, 0.0)
        return _static(3)

    first(())
    without = second()
    first(('-pDelta',))
    whole = second()
    assert abs(whole - without).max() > 1e-3 * abs(whole).max()
    first(('-pDelta',))
    _save(tmp_path)
    if live:
        _static(2)
    _restore(live, tmp_path)
    assert abs(second() - whole).max() < 1e-9 * abs(whole).max()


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
    without a restore; but it is the same after a `wipe` and in a live model."""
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
    size = abs(paths[0]).max()
    assert size > 1e-4
    assert abs(paths[1] - paths[0]).max() < 1e-9 * size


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
