"""WP-1499 -- four bugs of ASDShellQ4 (and ASDShellT3) on layered sections.

#1498  `-noeas` built its drilling term at the centre with the Jacobian that the
       last shell computed on the thread had left: the result of a shell depended
       on shells it is not connected to.
#1499  After a refused step, `reset` or a database restore the element was not back
       at its committed state. Three causes: the static condensation data of the
       enhanced strains (Q4, default) were those of the rejected iteration, so the
       update() that follows moved the internal DOFs away from the committed ones;
       `-drillingNL` took the rejected strain as its new committed reference; and a
       restored element forgot that it was `-drillingNL`.
#1331  LayeredShellFiberSection::getInitialTangent() returned the current tangent,
       so `betaK0`, `Newton -initial`, the `-drillingNL` predictor and the thickness
       ASDShellT3 stabilizes its shear with followed the damage.
#1415  `-drillingNL` read a damage from the ratio of two round-off errors.
#1580  Since #1331 a layered section asks its layers for their initial tangent. The J2
       materials gave the 3D one in plane stress, and FSAM overwrote its current one.
"""
import pytest
from _testbed import ops

np = pytest.importorskip('numpy')

pytestmark = [pytest.mark.zone_a]

LAWS = ('-Te', 0, 1e-4, 2e-3, '-Ts', 0, 3e3, 3e2, '-Td', 0, 0, 0.9,
        '-Ce', 0, 5e-4, 2e-3, 1e-2, '-Cs', 0, 15e3, 30e3, 6e3, '-Cd', 0, 0, 0, 0.8)
SHELLS = {
    'Q4': ('ASDShellQ4', ()),
    'Q4-noeas': ('ASDShellQ4', ('-noeas',)),
    'Q4-drillingNL': ('ASDShellQ4', ('-drillingNL',)),
    'Q4-noeas-drillingNL': ('ASDShellQ4', ('-noeas', '-drillingNL')),
    'T3': ('ASDShellT3', ()),
    'T3-reduced': ('ASDShellT3', ('-reducedIntegration',)),
    'T3-reduced-drillingNL': ('ASDShellT3', ('-reducedIntegration', '-drillingNL')),
}
COROTATIONAL = {
    'Q4-corotational': ('ASDShellQ4', ('-corotational',)),
    'Q4-corotational-drillingNL': ('ASDShellQ4', ('-corotational', '-drillingNL')),
    'T3-corotational': ('ASDShellT3', ('-corotational',)),
}
ALL = {**SHELLS, **COROTATIONAL}


def _cracking():
    """Concrete that cracks, bars that yield."""
    ops.nDMaterial('ASDConcrete3D', 1, 3e7, 0.2, *LAWS)
    ops.nDMaterial('PlateFromPlaneStress', 2, 1, 1.25e7)
    ops.uniaxialMaterial('Steel02', 3, 420e3, 200e6, 0.02, 18.0, 0.925, 0.15)


def _elastic(E=3e7):
    ops.nDMaterial('ElasticIsotropic', 1, E, 0.2)
    ops.nDMaterial('PlateFiber', 2, 1)
    ops.uniaxialMaterial('Elastic', 3, 200e6)


BARS_IN = (2, 0.04, 4, 0.0008, 5, 0.0008, 2, 0.1, 4, 0.0008, 2, 0.04)


def _wall(shell, material=_cracking, nx=2, nz=4, width=2.0, height=4.0, rho=0.0, layers=BARS_IN,
          mirror=False):
    """Layered cantilever wall in the XZ plane, unit loads along X at the top; `mirror`:
    triangles on the other diagonal. Returns the top nodes."""
    element, options = shell
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)

    def tag(i, k):
        return 1 + i + k * (nx + 1)

    for k in range(nz + 1):
        for i in range(nx + 1):
            ops.node(tag(i, k), width * i / nx, 0.0, height * k / nz)
            if k == 0:
                ops.fix(tag(i, k), 1, 1, 1, 1, 1, 1)
            elif rho:
                m = rho * 0.2 * width * height / nx / nz
                ops.mass(tag(i, k), m, m, m, 0.0, 0.0, 0.0)
    material()
    ops.nDMaterial('PlateRebar', 4, 3, 0.0)
    ops.nDMaterial('PlateRebar', 5, 3, 90.0)
    ops.section('LayeredShell', 10, len(layers) // 2, *layers)
    e = 0
    for k in range(nz):
        for i in range(nx):
            a, b, c, d = tag(i, k), tag(i + 1, k), tag(i + 1, k + 1), tag(i, k + 1)
            for nodes in ([(a, b, c, d)] if element != 'ASDShellT3'
                          else [(a, b, d), (d, b, c)] if mirror else [(a, b, c), (a, c, d)]):
                e += 1
                ops.element(element, e, *nodes, 10, *options)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    top = [tag(i, nz) for i in range(nx + 1)]
    for n in top:
        ops.load(n, 1.0, 0, 0, 0, 0, 0)
    return top


def _analysis(integrator, tol=1e-10, iterations=50, kind='Static'):
    ops.wipeAnalysis()
    ops.system('UmfPack'); ops.numberer('RCM'); ops.constraints('Plain')
    ops.test('NormDispIncr', tol, iterations, 0)
    ops.algorithm('Newton')
    ops.integrator(*integrator)
    ops.analysis(kind, '-noWarnings')


def _push(top, steps, du=1e-4):
    """Displacement-controlled steps. Returns the load factor after each."""
    _analysis(('DisplacementControl', top[0], 1, du))
    out = []
    for _ in range(steps):
        assert ops.analyze(1) == 0
        out.append(ops.getTime())
    return np.array(out)


def _read(what):
    return np.array([v for e in ops.getEleTags() for v in ops.eleResponse(e, what)])


def _state():
    return {what: _read(what) for what in ('strains', 'stresses', 'forces')}


def _apart(a, b):
    """Largest difference over the largest value, the worst of the responses."""
    if not isinstance(a, dict):
        a, b = {0: a}, {0: b}
    return max(abs(a[k] - b[k]).max() / max(abs(a[k]).max(), 1e-300) for k in a)


# --- #1498: a shell does not see the others ------------------------------------

def _one_shell(options, other=None):
    """One elastic shell under a load, and perhaps another one 100 m away with
    neither load nor connection. Returns the displacements of the loaded one."""
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    ops.section('ElasticMembranePlateSection', 1, 3e7, 0.2, 0.2, 0.0)
    corners = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
    for first, w, x0 in [(1, 1.0, 0.0)] + ([(11, other, 100.0)] if other else []):
        for i, (x, z) in enumerate(corners):
            ops.node(first + i, x0 + w * x, 0.0, z)
        for i in (0, 1):
            ops.fix(first + i, 1, 1, 1, 1, 1, 1)
        ops.element('ASDShellQ4', first, *range(first, first + 4), 1, *options)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    ops.load(4, 1.0, 0.5, 0.0, 0.0, 0.0, 0.0)
    _analysis(('LoadControl', 1.0))
    assert ops.analyze(2) == 0
    return ops.nodeDisp(3) + ops.nodeDisp(4)


@pytest.mark.parametrize('options', [(), ('-noeas',), ('-noeas', '-drillingStab', 0.4), ('-noeas', '-drillingNL')],
                         ids=lambda o: ' '.join(map(str, o)) or 'default')
@pytest.mark.parametrize('width', [4.0, 0.1])
def test_an_unconnected_shell_changes_nothing(options, width):
    alone = np.array(_one_shell(options))
    # another solution order may move the last digit, not the fifth
    assert _apart(alone, np.array(_one_shell(options, other=width))) < 1e-14


@pytest.mark.parametrize('options', [(), ('-noeas',), ('-noeas', '-drillingNL')], ids=lambda o: ' '.join(o) or 'default')
def test_a_rotated_shell_feels_nothing(options):
    """Distorted, so its Jacobian is another one at every point: the drilling matrix of the
    centre needs that of the centre. Held at one node, which a moment turns against a
    spring; the others must follow with no strain."""
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    ops.section('ElasticMembranePlateSection', 1, 3e7, 0.2, 0.2, 0.0)
    corners = {1: (0.0, 0.0), 2: (1.3, 0.2), 3: (0.9, 1.4), 4: (-0.2, 0.7)}
    for n, (x, y) in corners.items():
        ops.node(n, x, y, 0.0)
    ops.node(9, 0.0, 0.0, 0.0)
    ops.fix(9, 1, 1, 1, 1, 1, 1)
    ops.fix(1, 1, 1, 1, 1, 1, 0)
    ops.uniaxialMaterial('Elastic', 9, 1e3)
    ops.element('zeroLength', 9, 9, 1, '-mat', 9, '-dir', 6)
    ops.element('ASDShellQ4', 1, 1, 2, 3, 4, 1, *options)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    ops.load(1, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0)
    _analysis(('LoadControl', 1.0))
    assert ops.analyze(1) == 0
    for n, (x, y) in corners.items():
        assert ops.nodeDisp(n) == pytest.approx([-1e-3 * y, 1e-3 * x, 0, 0, 0, 1e-3], abs=1e-11)


# --- #1499: back at the committed state ----------------------------------------

def _open_residual(shell):
    """Newton never closes the internal equilibrium of the enhanced strains, but with
    -corotational (#1573). The forces then depend on the section tangent, and that of
    cracking concrete is another one when it is asked again at its committed strain: they
    come back 2e-3 to 5e-3 away, strains and stresses exactly (1e-2 before #1499)."""
    return shell in ('Q4', 'Q4-drillingNL')


def _back(shell, steps, a, b):
    """State b is the committed state a."""
    if steps > 8 and _open_residual(shell):
        a, b = ({k: x[k] for k in ('strains', 'stresses')} for x in (a, b))
    limit = 1e-9 if 'corotational' in shell else 1e-12
    assert _apart(a, b) < limit


def _same_path(shell, steps, paths):
    # and the wall did crack on the way, else there is nothing to forget
    assert paths[0][-1] < 0.95 * len(paths[0]) * paths[0][0]
    limit = 5e-4 if steps > 8 and _open_residual(shell) else 1e-7
    assert abs(paths[1] / paths[0] - 1).max() < limit


def _more(shell, steps):
    return 15 - steps if 'corotational' in shell else 10      # Newton gives up later on there


def _refuse(top):
    _analysis(('DisplacementControl', top[0], 1, 1e-3), 1e-14, 2)
    assert ops.analyze(1) != 0


STEPS = [8, 12]       # the concrete cracks from step 9 on


@pytest.mark.parametrize('steps', STEPS)
@pytest.mark.parametrize('shell', ALL)
def test_refused_step_leaves_the_committed_state(shell, steps):
    top = _wall(ALL[shell])
    _push(top, steps)
    before = _state()
    _refuse(top)
    _back(shell, steps, before, _state())


@pytest.mark.parametrize('steps', STEPS)
@pytest.mark.parametrize('shell', ALL)
def test_path_after_a_refused_step(shell, steps):
    """The steps after a refused one are those of a run that never tried it."""
    paths = []
    for refuse in (False, True):
        top = _wall(ALL[shell])
        a = _push(top, steps)
        if refuse:
            _refuse(top)
            _refuse(top)
        paths.append(np.concatenate([a, _push(top, _more(shell, steps))]))
    _same_path(shell, steps, paths)


@pytest.mark.parametrize('shell', ['Q4', 'Q4-drillingNL', 'Q4-noeas-drillingNL', 'T3-reduced-drillingNL'])
@pytest.mark.parametrize('integrator, updated', [(('Newmark', 0.5, 0.25), True), (('HHT', 0.8), True), (('Newmark', 0.5, 0.25), False)],
                         ids=['Newmark', 'HHT', 'Newmark-not-updated'])
def test_transient_path_after_a_refused_step(shell, integrator, updated):
    """These integrators update the elements before they ask for a force, so the
    condensation data of the last commit are read again in the next step. The step is
    refused after some iterations, or before the elements hear of it."""
    paths = []
    for refuse in (False, True):
        top = _wall(ALL[shell], rho=2.4)
        for n in top:
            ops.load(n, 500.0, 0, 0, 0, 0, 0)
        _analysis(integrator, kind='Transient')
        u = []
        for step in range(30):
            if refuse and step == 25:
                if updated:
                    _analysis(integrator, 1e-30, 1, kind='Transient')
                    assert ops.analyze(1, 0.02) != 0
                else:
                    _analysis(('DisplacementControl', 1, 1, 1e-3))      # node 1 is fixed
                    assert ops.analyze(1) != 0
                _analysis(integrator, kind='Transient')
            assert ops.analyze(1, 0.004) == 0
            u.append(ops.nodeDisp(top[0], 1))
        paths.append(np.array(u))
    assert _apart(*paths) < 1e-7


@pytest.mark.parametrize('shell', ALL)
def test_reset_is_a_new_model(shell):
    top = _wall(ALL[shell])
    first = _push(top, 10)
    size = abs(_read('stresses')).max()
    ops.reset()
    # the corotational transformation keeps the last digits of its rotations
    assert abs(_read('stresses')).max() <= (1e-8 * size if 'corotational' in shell else 0.0)
    again = _push(top, 10)
    if 'corotational' in shell:
        assert abs(again / first - 1).max() < 1e-7
    else:
        assert (again == first).all()


def _save_wipe_restore(folder):
    ops.database('File', str(folder / 'db'))
    ops.save(1)
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    ops.database('File', str(folder / 'db'))
    ops.restore(1)


@pytest.mark.parametrize('steps', STEPS)
@pytest.mark.parametrize('shell', SHELLS)      # -corotational has a bug of its own there, #1572
def test_restore_brings_back_the_saved_state(shell, steps, tmp_path):
    top = _wall(SHELLS[shell])
    _push(top, steps)
    saved = _state()
    _save_wipe_restore(tmp_path)
    _back(shell, steps, saved, _state())


@pytest.mark.parametrize('steps', STEPS)
@pytest.mark.parametrize('shell', SHELLS)
def test_path_after_a_restore(shell, steps, tmp_path):
    paths = []
    for restore in (False, True):
        top = _wall(SHELLS[shell])
        a = _push(top, steps)
        if restore:
            _save_wipe_restore(tmp_path)
        paths.append(np.concatenate([a, _push(top, _more(shell, steps))]))
    _same_path(shell, steps, paths)


# --- #1331: the initial tangent is the initial one -----------------------------

def _matrix(m, c, k):
    """m M + c C + k K of the model as it stands."""
    ops.wipeAnalysis()
    ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
    ops.test('NormDispIncr', 1.0, 1, 0)
    ops.algorithm('Linear')
    ops.integrator('GimmeMCK', m, c, k)
    ops.analysis('Transient', '-noWarnings')
    ops.analyze(1, 0.0)
    a = np.array(ops.printA('-ret'))
    n = round(len(a) ** 0.5)
    return a.reshape(n, n)


def _initial_stiffness():
    """As the elements hand it to `betaK0` damping."""
    ops.rayleigh(0.0, 0.0, 1.0, 0.0)
    k0 = _matrix(0.0, 1.0, 0.0)
    ops.rayleigh(0.0, 0.0, 0.0, 0.0)
    return k0


@pytest.mark.parametrize('shell', [*SHELLS, 'ShellMITC4'])
def test_initial_stiffness_does_not_follow_the_damage(shell):
    shell = SHELLS.get(shell, (shell, ()))
    _wall(shell)
    new, tangent = _initial_stiffness(), _matrix(0.0, 0.0, 1.0)
    size = abs(new).max()
    assert size > 1e3
    # one definition: on a new model the initial tangent is the tangent
    assert abs(new - tangent).max() < 1e-12 * size
    top = _wall(shell)                          # some elements keep their first answer
    _push(top, 20)
    assert abs(_matrix(0.0, 0.0, 1.0) - tangent).max() > 0.02 * size    # it cracked
    assert (_initial_stiffness() == new).all()


@pytest.mark.parametrize('shell', ['Q4', 'Q4-noeas'])
def test_newton_on_the_initial_tangent(shell):
    """It converges to the answer of Newton: the internal DOFs must not move with the
    initial tangent. KrylovNewton gives another one, 5e-3 away with the default (#1573)."""
    paths = []
    for algorithm in (('Newton',), ('Newton', '-initial')):
        top = _wall(SHELLS[shell])
        _analysis(('DisplacementControl', top[0], 1, 1e-4), 1e-9, 400)
        ops.algorithm(*algorithm)
        a = []
        for _ in range(15):
            assert ops.analyze(1) == 0
            a.append(ops.getTime())
        paths.append(np.array(a))
    assert abs(paths[1] / paths[0] - 1).max() < 1e-4


class _PlateFiber:
    """The interpreter, with section 10 a PlateFiber of J2: its initial tangent is not
    that of #1331."""

    def __init__(self, real):
        self._real = real

    def __getattr__(self, name):
        return getattr(self._real, name)

    def section(self, *args):
        self._real.nDMaterial('J2Plasticity', 52, 1.6e7, 1.2e7, 3e3, 3e3, 0.0, 1e5)
        self._real.section('PlateFiber', 10, 52, 0.1)


def test_initial_stiffness_leaves_no_residual_behind(monkeypatch):
    """With betaK0 the elements form their initial stiffness in every residual. The one of
    the internal DOFs stays cleared after it, as after a tangent; if it survives, the first
    update of the next step applies it, and Newton ends 9 % away from KrylovNewton."""
    peak = []
    for algorithm in ('Newton', 'KrylovNewton'):
        monkeypatch.setitem(globals(), 'ops', _PlateFiber(ops))
        top = _wall(SHELLS['Q4'], rho=2.4)
        monkeypatch.undo()
        for n in top:
            ops.load(n, 200.0, 0, 0, 0, 0, 0)
        ops.rayleigh(0.0, 0.0, 2e-4, 0.0)
        _analysis(('Newmark', 0.5, 0.25), 1e-9, 100, kind='Transient')
        ops.algorithm(algorithm)
        u = []
        for _ in range(60):
            assert ops.analyze(1, 0.004) == 0
            u.append(ops.nodeDisp(top[0], 1))
        peak.append(np.array(u))
    assert abs(peak[0]).max() > 5 * 0.00184          # far past yield (elastic peak 0.00184)
    assert _apart(peak[1], peak[0]) < 1e-4


def test_initial_stiffness_follows_a_parameter():
    """The section keeps its initial tangent, but not past a parameter."""
    def stored():
        return ops.eleResponse(1, 'section', 1, 'answersStored')
    _wall(SHELLS['Q4'], _elastic, layers=(1, 0.05) * 4)
    assert stored() == [1.0]                    # else it keeps nothing, and there is no test
    before = _initial_stiffness()
    for e in ops.getEleTags():
        ops.parameter(e, 'element', e, 'fiber', 'E')
        ops.updateParameter(e, 6e7)
    assert stored() == [0.0]
    after = _initial_stiffness()
    assert abs(after - before).max() > 0.1 * abs(before).max()
    assert (after == _matrix(0.0, 0.0, 1.0)).all()              # the layers are elastic


# --- #1580: the initial tangent of the layers ----------------------------------

PLANE_STRESS = {
    'J2Plasticity': ('J2Plasticity', 1, 1.6e7, 1.2e7, 3e3, 3e3, 0.0, 1e5),
    'LadrunoJ2': ('LadrunoJ2', 1, 1.6e7, 1.2e7, '-iso', 'voce', 3e3, 0.0, 0.0, 0.0),
    # it condenses where it builds the matrix: a second time would divide zero by zero
    'LadrunoHS': ('LadrunoHS', 1, 35e3, 35e3, 105e3, 0.5, 25.0, 42.0, 12.0, '-sig0', 50.0),
}


def _fsam():
    ops.uniaxialMaterial('SteelMPF', 11, 400e3, 400e3, 200e6, 0.02, 0.02, 20.0, 0.925, 0.15)
    ops.uniaxialMaterial('ConcreteCM', 12, -30e3, -0.002, 3e7, 7.0, 1.035, 3e3, 1e-4, 1.2, 1e4)
    ops.nDMaterial('FSAM', 1, 0.0, 11, 11, 12, 0.004, 0.004, 0.5, 0.01)


def _panels(kind, material, plate=False, rho=0.0):
    """Cantilever of 2 x 4 plane-stress quads, or of shells with that material in every
    layer (`plate`: through PlateFromPlaneStress). Returns the top nodes."""
    if kind == 'shell':
        def layers():
            material()
            if plate:
                ops.nDMaterial('PlateFromPlaneStress', 2, 1, 1.25e7)
            ops.uniaxialMaterial('Elastic', 3, 200e6)       # _wall defines its bars with it
        return _wall(SHELLS['Q4'], layers, rho=rho, layers=(2 if plate else 1, 0.1) * 3)
    ops.wipe()
    ops.model('basic', '-ndm', 2, '-ndf', 2)
    for k in range(5):
        for i in range(3):
            ops.node(1 + i + 3 * k, 1.0 * i, 1.0 * k)
            if k == 0:
                ops.fix(1 + i, 1, 1)
            elif rho:
                ops.mass(1 + i + 3 * k, 0.2 * rho, 0.2 * rho)
    material()
    for e in range(8):
        a = 1 + e % 2 + 3 * (e // 2)
        ops.element('quad', 1 + e, a, a + 1, a + 4, a + 3, 0.2, 'PlaneStress', 1)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    for n in (13, 14, 15):
        ops.load(n, 1.0, 0.0)
    return [13, 14, 15]


def _initial_stiffness_past(top, steps, du, new):
    """The initial stiffness is still `new` on a softened model. It is asked for the first
    time within a step, while the layers flow: `quad` keeps its first answer, and between
    two steps the tangent of a layer can be the elastic one."""
    path = _push(top, steps, du)
    assert path[-1] - path[-2] < 0.5 * path[0]
    ops.algorithm('Newton', '-initial')
    ops.analyze(1)                                      # whether it converges or not
    assert abs(_initial_stiffness() - new).max() < 1e-12 * abs(new).max()


@pytest.mark.parametrize('kind', ['quad', 'shell'])
@pytest.mark.parametrize('material', PLANE_STRESS)
def test_initial_tangent_in_plane_stress(material, kind):
    """On a new model it is the tangent: E/(1 - nu^2), not the lambda + 2 mu of 3D."""
    _panels(kind, lambda: ops.nDMaterial(*PLANE_STRESS[material]))
    new, tangent = _initial_stiffness(), _matrix(0.0, 0.0, 1.0)
    size = abs(tangent).max()
    assert size > 1e3
    assert abs(new - tangent).max() < 1e-12 * size                      # false for a nan
    if material == 'LadrunoHS':
        return                                  # its elastic stiffness follows the stress
    bulk, shear = PLANE_STRESS[material][2:4]
    young = 9 * bulk * shear / (3 * bulk + shear)
    _panels(kind, lambda: ops.nDMaterial('ElasticIsotropic', 1, young, young / 2 / shear - 1))
    assert abs(new - _matrix(0.0, 0.0, 1.0)).max() < 1e-12 * size
    top = _panels(kind, lambda: ops.nDMaterial(*PLANE_STRESS[material]))
    _initial_stiffness_past(top, 15, 2e-4, new)


@pytest.mark.parametrize('kind', ['quad', 'shell'])
def test_initial_tangent_of_fsam(kind):
    """That of the uncracked panel, before and after it cracks. A new FSAM has no other
    tangent to compare with: it starts from this one. So compare with the response."""
    top = _panels(kind, _fsam, plate=True)
    new = _initial_stiffness()
    load = np.zeros(len(new))
    load[[ops.nodeDOFs(n)[0] for n in top]] = 1.0
    softness = np.linalg.solve(new, load)[ops.nodeDOFs(top[0])[0]]
    assert _push(top, 1, 1e-7)[0] * softness == pytest.approx(1e-7, rel=1e-2)
    _initial_stiffness_past(_panels(kind, _fsam, plate=True), 10, 1e-4, new)


def test_reading_the_initial_tangent_leaves_the_current_one():
    """With betaK0 the shell reads the initial tangent in every residual. A damping too
    small to matter must not cost iterations."""
    runs = []
    for beta in (0.0, 1e-14):
        top = _panels('shell', _fsam, plate=True, rho=2.4)
        for n in top:
            ops.load(n, 100.0, 0, 0, 0, 0, 0)
        ops.rayleigh(0.0, 0.0, beta, 0.0)
        _analysis(('Newmark', 0.5, 0.25), 1e-9, 100, kind='Transient')
        u, its = [], []
        for _ in range(20):
            assert ops.analyze(1, 0.002) == 0
            u.append(ops.nodeDisp(top[0], 1))
            its.append(ops.testIter())
        runs.append((np.array(u), its))
    assert max(runs[0][1]) > 2                          # it left the elastic range
    assert _apart(runs[1][0], runs[0][0]) < 1e-6
    assert runs[1][1] == runs[0][1]


# --- #1415: no damage from round-off -------------------------------------------

DRILLING_NL = {k: v for k, v in SHELLS.items() if 'drillingNL' in k}


def _elastic_path(shell, scale=1.0):
    # equal layers: no bending in a wall loaded in its plane, but for round-off
    top = _wall(shell, _elastic, nx=6, nz=6, width=3.0, height=3.0, layers=(2, 0.05) * 4)
    _analysis(('LoadControl', 100.0 * scale), 1e-12, 20)
    u = []
    for i in range(6):
        assert ops.analyze(1) == 0
        u.append(ops.nodeDisp(top[0], 1) / (i + 1) / scale)
    return np.array(u) / u[0], u[0]


@pytest.mark.parametrize('shell', DRILLING_NL)
def test_elastic_wall_has_no_drilling_damage(shell):
    """Every layer elastic: the answer is linear, and it is that of the same
    element without the option."""
    element, options = DRILLING_NL[shell]
    linear = tuple(o for o in options if o != '-drillingNL')
    if element == 'ASDShellQ4':
        linear += ('-drillingStab', 1.0)        # what -drillingNL starts from
    path, first = _elastic_path((element, linear))
    assert abs(path - 1).max() < 1e-11
    for scale in (1.0, 1.0 + 1e-10):
        path, start = _elastic_path(DRILLING_NL[shell], scale)
        assert abs(start / first - 1) < 1e-9
        assert abs(path - 1).max() < 1e-9


@pytest.mark.parametrize('shell', DRILLING_NL)
def test_cracked_wall_still_softens_its_drilling_stiffness(shell):
    """The guard must not switch the option off."""
    element, options = DRILLING_NL[shell]
    linear = tuple(o for o in options if o != '-drillingNL')
    if element == 'ASDShellQ4':
        linear += ('-drillingStab', 1.0)
    stiff = _push(_wall((element, linear)), 20)
    soft = _push(_wall(DRILLING_NL[shell]), 20)
    assert abs(soft[-1] / stiff[-1] - 1) > 1e-3


def _bent_strip(shell, sign):
    """One flat shell with equal bars near both faces, bent past their yield. Returns
    its twist about the normal under a small moment, which shows the drilling stiffness."""
    element, options = shell
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    for n, (x, y) in enumerate([(0, 0), (1, 0), (1, 1), (0, 1)], 1):
        ops.node(n, float(x), float(y), 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(2, 1, 1, 1, 1, 1, 1)
    ops.nDMaterial('ElasticIsotropic', 1, 3e6, 0.0)
    ops.nDMaterial('PlateFiber', 2, 1)
    ops.uniaxialMaterial('Steel02', 3, 400e3, 200e6, 0.01, 18.0, 0.925, 0.15)
    ops.nDMaterial('PlateRebar', 4, 3, 0.0)
    ops.nDMaterial('PlateRebar', 5, 3, 90.0)
    ops.section('LayeredShell', 10, 5, 4, 0.004, 5, 0.004, 2, 0.184, 5, 0.004, 4, 0.004)
    if element == 'ASDShellT3':
        ops.element(element, 1, 1, 2, 3, 10, *options)
        ops.element(element, 2, 1, 3, 4, 10, *options)
    else:
        ops.element(element, 1, 1, 2, 3, 4, 10, *options)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    for n in (3, 4):
        ops.load(n, 0, 0, 0, 1.0, 0, 0)
    _analysis(('DisplacementControl', 3, 4, sign * 1e-3), 1e-10, 100)
    for _ in range(40):
        assert ops.analyze(1) == 0
    ops.loadConst('-time', 0.0)
    ops.timeSeries('Linear', 2)
    ops.pattern('Plain', 2, 2)
    for n in (3, 4):
        ops.load(n, 0, 0, 0, 0, 0, 1e-3)
    before = ops.nodeDisp(3, 6)
    _analysis(('LoadControl', 1.0), 1e-12, 100)
    assert ops.analyze(1) == 0
    return ops.nodeDisp(3, 6) - before


@pytest.mark.parametrize('shell, softer', [
    ('Q4-drillingNL', 20), ('Q4-noeas-drillingNL', 20), ('T3-reduced-drillingNL', 1.1)])
def test_bending_softens_the_drilling_stiffness(shell, softer):
    """The bars yielded, 0.99 of the bending stiffness is gone; whichever face is in
    tension. Two triangles resist the twist mostly with their membrane."""
    element, options = DRILLING_NL[shell]
    linear = tuple(o for o in options if o != '-drillingNL')
    if element == 'ASDShellQ4':
        linear += ('-drillingStab', 1.0)
    stiff = _bent_strip((element, linear), 1)
    soft = [_bent_strip(DRILLING_NL[shell], sign) for sign in (1, -1)]
    assert soft[0] > softer * stiff > 0
    assert abs(soft[1] / soft[0] - 1) < 1e-6


@pytest.mark.parametrize('shell', DRILLING_NL)
def test_a_push_from_the_other_side_is_the_mirror_image(shell):
    paths = []
    for du in (1e-4, -1e-4):
        top = _wall(DRILLING_NL[shell], mirror=du < 0)
        paths.append(_push([top[1]], 18, du))            # the node on the axis of the wall
    assert paths[0][-1] < 0.95 * 18 * paths[0][0]        # it cracked
    assert abs(paths[1] / paths[0] + 1).max() < 1e-7


def _linear(shell):
    """The same element with a drilling stiffness that stays."""
    element, options = DRILLING_NL[shell]
    options = tuple(o for o in options if o != '-drillingNL')
    return element, options + (('-drillingStab', 1.0) if element == 'ASDShellQ4' else ())


def _twist_stiffness(nodes, dof):
    """Tangent of the rotations about the normal (dof 5 of the walls), one value per node."""
    k = np.diag(_matrix(0.0, 0.0, 1.0))
    return np.array([k[ops.nodeDOFs(n)[dof - 1]] for n in nodes])


def _strained(shell, material, layers, field, steps=10):
    """One shell with its nodes led to the displacements field(x, y) by stiff springs, which
    makes one strain in all of it. Returns its twist stiffness."""
    element, options = shell
    corners = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)][:3 if element == 'ASDShellT3' else 4]
    nodes = range(1, 1 + len(corners))
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    material()
    ops.section('LayeredShell', 10, len(layers) // 2, *layers)
    ops.uniaxialMaterial('Elastic', 90, 1e12)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    for n, (x, y) in zip(nodes, corners):
        ops.node(n, x, y, 0.0)
        ops.node(10 + n, x, y, 0.0)
        ops.fix(10 + n, 1, 1, 1, 1, 1, 1)
        ops.element('zeroLength', 10 + n, 10 + n, n, '-mat', *[90] * 6, '-dir', *range(1, 7))
        ops.load(n, *(1e12 * u for u in field(x, y)), 0.0)
    ops.element(element, 1, *nodes, 10, *options)
    _analysis(('LoadControl', 1.0 / steps), 1e-12, 50)
    assert ops.analyze(steps) == 0
    return _twist_stiffness(nodes, 6) - 1e12


ONE_STRAIN = {      # displacements and two rotations that make one component of the section strain
    'membrane-x': lambda x, y, e: (e * x, 0, 0, 0, 0),
    'membrane-y': lambda x, y, e: (0, e * y, 0, 0, 0),
    'membrane-xy': lambda x, y, e: (e * y / 2, e * x / 2, 0, 0, 0),
    'bending-x': lambda x, y, e: (0, 0, -5 * e * x * x, 0, 10 * e * x),
    'bending-y': lambda x, y, e: (0, 0, 5 * e * y * y, 10 * e * y, 0),
    'bending-xy': lambda x, y, e: (0, 0, -10 * e * x * y, -10 * e * x, 10 * e * y),
    'shear-xz': lambda x, y, e: (0, 0, e * x, 0, 0),
    'shear-yz': lambda x, y, e: (0, 0, e * y, 0, 0),
}


@pytest.mark.parametrize('shell', DRILLING_NL)
def test_every_strain_softens_the_drilling_stiffness(shell):
    """J2 layers strained far past yield, one component at a time and either way."""
    def material():         # with no hardening the enhanced strains would have no stiffness
        ops.nDMaterial('LadrunoJ2', 1, 1.6e7, 1.2e7, '-iso', 'voce', 3e3, 0.0, 0.0, 1e6)
    lost = {}
    for name, field in ONE_STRAIN.items():
        for e in (5e-3, -5e-3):
            stiff, soft = (_strained(s, material, (1, 0.05) * 4, lambda x, y: field(x, y, e))
                           for s in (_linear(shell), DRILLING_NL[shell]))
            lost[name, e > 0] = (stiff - soft).sum() / stiff.sum()
        assert lost[name, True] == pytest.approx(lost[name, False], rel=1e-4)
    assert max(lost.values()) > (0.9 if 'Q4' in shell else 0.01)       # the membrane of T3 twists too
    assert min(lost.values()) > 0.9 * max(lost.values())


@pytest.mark.parametrize('shell', DRILLING_NL)
@pytest.mark.parametrize('share, counts', [(1e-5, True), (1e-8, False)])
def test_share_of_the_work_that_counts(shell, share, counts):
    """The bars along Y yield, all else is elastic, and most of the work is along X."""
    ex = 1e-2
    ey = ex * (share * 0.16 * 3e7 / (0.16 * 3e7 + 0.04 * 200e6)) ** 0.5

    def material():
        ops.nDMaterial('ElasticIsotropic', 1, 3e7, 0.0)
        ops.uniaxialMaterial('ElasticPP', 2, 200e6, 0.15 * ey)
        ops.nDMaterial('PlateRebar', 3, 2, 90.0)

    stiff, soft = (_strained(s, material, (1, 0.04, 3, 0.02, 1, 0.08, 3, 0.02, 1, 0.04),
                             lambda x, y: (ex * x, ey * y, 0, 0, 0))
                   for s in (_linear(shell), DRILLING_NL[shell]))
    lost = (stiff - soft).sum() / stiff.sum()
    assert lost > 0.01 if counts else abs(lost) < 1e-6


@pytest.mark.parametrize('shell', DRILLING_NL)
def test_a_rejected_iterate_leaves_no_damage(shell):
    """Springs that lock after 1e-12: the first iterate cracks the shell, the step ends at a
    strain near 1e-11, too small to read a damage from."""
    top = _wall(DRILLING_NL[shell], nx=1, nz=1, width=1.0, height=1.0)
    for i, n in enumerate(top):
        ops.node(100 + i, *ops.nodeCoord(n))
        ops.fix(100 + i, 1, 1, 1, 1, 1, 1)
        ops.uniaxialMaterial('ElasticMultiLinear', 50 + i, '-strain', -1.0, -1e-12, 1e-12, 1.0,
                             '-stress', -1e14, -1.0, 1.0, 1e14)
        ops.element('zeroLength', 100 + i, 100 + i, n, '-mat', 50 + i, '-dir', 1)
    new = _twist_stiffness(top, 5)
    _analysis(('LoadControl', 400.0), 1e-16)
    assert ops.analyze(1) == 0
    assert ops.testIter() > 1 and 0 < abs(_read('strains')).max() < 5e-11
    assert abs(_twist_stiffness(top, 5) / new - 1).max() < 1e-6
