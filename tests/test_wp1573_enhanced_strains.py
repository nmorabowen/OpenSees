"""WP-1573 -- the enhanced strains of the default ASDShellQ4 reach their equilibrium (#1573).

The element condenses four internal DOFs. Their residual was cleared by every call of the
element and formed only by one that asks for forces. `Newton` asks for the tangent right
before it updates, so it corrected the internal DOFs with a residual of zero: the converged
answer depended on the algorithm, on `betaK0`, on a refused step and on a restore. Now the
element solves them itself in every update, at the displacements it is given.

Two measures: the residual itself, integrated here from the stresses that the element reports,
and the same analysis with other algorithms or with an interruption.
"""
import subprocess
import sys

import pytest
from _testbed import ops

np = pytest.importorskip('numpy')

pytestmark = [pytest.mark.zone_a]

LAWS = ('-Te', 0, 1e-4, 2e-3, '-Ts', 0, 3e3, 3e2, '-Td', 0, 0, 0.9,
        '-Ce', 0, 5e-4, 2e-3, 1e-2, '-Cs', 0, 15e3, 30e3, 6e3, '-Cd', 0, 0, 0, 0.8)
MESHES = {
    'uniform': [(0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (2, 1), (0, 2), (1, 2), (2, 2)],
    'distorted': [(0, 0), (1.1, 0), (2, 0), (0.1, 1.2), (0.8, 0.9), (2.1, 1.1), (0, 2), (1.15, 2.05), (2, 2)],
}
QUADS = [(1, 2, 5, 4), (2, 3, 6, 5), (4, 5, 8, 7), (5, 6, 9, 8)]
TOP = (7, 8, 9)
STEP = {'j2': 2e-4, 'concrete': 1e-4, 'elastic': 2e-4}       # m, at the top of a 2 x 2 m wall
STEPS = {'j2': 10, 'concrete': 12, 'elastic': 4}
ALGORITHMS = ['KrylovNewton', 'ModifiedNewton', 'NewtonLineSearch']


def _section(layers, steel=('Steel02', 420e3, 200e6, 0.02, 18.0, 0.925, 0.15)):
    if layers == 'j2':
        ops.nDMaterial('LadrunoJ2', 1, 1.6e7, 1.2e7, '-iso', 'voce', 3e3, 0.0, 0.0, 1e5)
        pack = (1, 0.05) * 4
    elif layers == 'elastic':
        ops.nDMaterial('ElasticIsotropic', 1, 3e7, 0.2)
        pack = (1, 0.05) * 4
    elif layers == 'thin in x':         # concrete in the middle, y bars in both faces, nothing against bending in x but it
        ops.nDMaterial('ASDConcrete3D', 1, 3e7, 0.2, *LAWS)
        ops.nDMaterial('PlateFromPlaneStress', 2, 1, 1.25e7)
        ops.uniaxialMaterial(steel[0], 3, *steel[1:])
        ops.nDMaterial('PlateRebar', 5, 3, 90.0)
        pack = (5, 0.0011, 2, 0.1, 5, 0.0011)
    elif layers == 'orthotropic':       # x bars in the middle plane, y bars outside, a filler of 1 kN/m2 between
        ops.uniaxialMaterial('Steel02', 1, 200e3, 200e6, 0.01, 18.0, 0.925, 0.15)
        ops.uniaxialMaterial('Elastic', 2, 200e6)
        ops.nDMaterial('PlateRebar', 3, 1, 0.0)
        ops.nDMaterial('PlateRebar', 4, 2, 90.0)
        ops.nDMaterial('ElasticIsotropic', 5, 1.0, 0.0)
        ops.nDMaterial('PlateFiber', 6, 5)
        pack = (4, 0.02, 6, 0.07, 3, 0.02, 6, 0.07, 4, 0.02)
    else:
        ops.nDMaterial('ASDConcrete3D', 1, 3e7, 0.2, *LAWS)
        ops.nDMaterial('PlateFromPlaneStress', 2, 1, 1.25e7)
        ops.uniaxialMaterial(steel[0], 3, *steel[1:])
        ops.nDMaterial('PlateRebar', 4, 3, 0.0)
        ops.nDMaterial('PlateRebar', 5, 3, 90.0)
        pack = (2, 0.04, 4, 0.0008, 5, 0.0008, 2, 0.1, 4, 0.0008, 2, 0.04)
    ops.section('LayeredShell', 10, len(pack) // 2, *pack)


def _wall(mesh, layers, options=(), rho=0.0):
    """2 x 2 shells in the XZ plane, fixed base, unit loads along X at the top."""
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    for tag, (x, z) in enumerate(MESHES[mesh], 1):
        ops.node(tag, float(x), 0.0, float(z))
        if tag < 4:
            ops.fix(tag, 1, 1, 1, 1, 1, 1)
        elif rho:
            ops.mass(tag, rho, rho, rho, 0.0, 0.0, 0.0)
    _section(layers)
    if '-damp' in options:
        ops.damping('Uniform', 1, 0.05, 1.0, 100.0)
    for tag, nodes in enumerate(QUADS, 1):
        ops.element('ASDShellQ4', tag, *nodes, 10, *options)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    for n in TOP:
        ops.load(n, 1.0, 0, 0, 0, 0, 0)


def _analysis(integrator, algorithm='Newton', kind='Static', tol=1e-11, iterations=400):
    ops.wipeAnalysis()
    ops.system('UmfPack'); ops.numberer('RCM'); ops.constraints('Plain')
    ops.test('NormDispIncr', tol, iterations, 0)
    ops.algorithm(algorithm)
    ops.integrator(*integrator)
    ops.analysis(kind, '-noWarnings')


def _push(layers, steps, algorithm='Newton', out=None):
    """Displacement-controlled steps. Appends the load factors to `out`."""
    out = [] if out is None else out
    _analysis(('DisplacementControl', TOP[0], 1, STEP[layers]), algorithm)
    for step in range(steps):
        assert ops.analyze(1) == 0, (algorithm, step)
        out.append(ops.getTime())
    return out


def _state(path):
    def read(what):
        return np.array([ops.eleResponse(e, what) for e in ops.getEleTags()])
    return {'path': np.array(path), 'disp': np.array([ops.nodeDisp(n) for n in ops.getNodeTags()]),
            'strains': read('strains'), 'stresses': read('stresses')}


def _apart(a, b):
    """Largest difference over the largest value, the worst of the quantities."""
    return max(abs(a[k] - b[k]).max() / abs(a[k]).max() for k in a)


def _open_residual(bending=0.0):
    """The residual of the internal DOFs, the integral of BQ^T N over each shell, over the same
    integral with every term positive. BQ after the paper of AGQ6-I: area coordinates, minus its mean.
    `bending`: the terms count the largest moment too, times this (1/m)."""
    G = 1.0 / 3.0 ** 0.5
    worst = 0.0
    for e in ops.getEleTags():
        P = np.array([ops.nodeCoord(n) for n in ops.eleNodes(e)])
        e3 = np.cross(P[2] - P[0], P[3] - P[1]); e3 /= np.linalg.norm(e3)
        e1 = P[1] + P[2] - P[0] - P[3]; e1 /= np.linalg.norm(e1)       # the axis of the stresses
        X = (P - P.mean(axis=0)) @ np.array([e1, np.cross(e3, e1)]).T
        x, y = X[:, 0], X[:, 1]
        b = [y[(i + 1) % 4] - y[(i + 2) % 4] for i in range(4)]
        c = [x[(i + 2) % 4] - x[(i + 1) % 4] for i in range(4)]

        def triangle(i, j, k):
            return 0.5 * ((x[j] - x[i]) * (y[k] - y[i]) - (x[k] - x[i]) * (y[j] - y[i]))

        area = triangle(0, 1, 2) + triangle(0, 2, 3)
        g1, g2 = triangle(0, 1, 3) / area, triangle(0, 1, 2) / area
        g = [g1, g2, 1.0 - g1, 1.0 - g2]
        BQ, dA = [], []
        for xi, eta in ((-G, -G), (G, -G), (G, G), (-G, G)):
            dN = 0.25 * np.array([[-(1 - eta), 1 - eta, 1 + eta, -(1 + eta)], [-(1 - xi), -(1 + xi), 1 + xi, 1 - xi]])
            dA.append(np.linalg.det(dN @ X))
            L = [0.25 * (1 - xi) * (g[1] * (1 - eta) + g[2] * (1 + eta)), 0.25 * (1 - eta) * (g[3] * (1 - xi) + g[2] * (1 + xi)),
                 0.25 * (1 + xi) * (g[0] * (1 - eta) + g[3] * (1 + eta)), 0.25 * (1 + eta) * (g[0] * (1 - xi) + g[1] * (1 + xi))]
            B = np.zeros((3, 4))
            for i in range(2):
                k = i + 2
                nx = (b[i] * L[k] + b[k] * L[i]) / area / 2.0
                ny = (c[i] * L[k] + c[k] * L[i]) / area / 2.0
                B[:, 2 * i:2 * i + 2] = [[nx, 0.0], [0.0, ny], [ny, nx]]
            BQ.append(B)
        mean = sum(B * a for B, a in zip(BQ, dA)) / sum(dA)
        S = np.array(ops.eleResponse(e, 'stresses')).reshape(4, 8)
        terms = [((B - mean).T * n * a) for B, n, a in zip(BQ, S[:, :3], dA)]
        size = sum(abs(t).sum(axis=1) for t in terms)
        size = size + bending * sum(abs(B - mean).sum(axis=0) * m * a for B, m, a in zip(BQ, abs(S[:, 3:6]).max(axis=1), dA))
        worst = max(worst, abs(sum(t.sum(axis=1) for t in terms)).max() / size.max())
    return worst


@pytest.mark.parametrize('options, algorithm', [
    *(((), a) for a in ('Newton', *ALGORITHMS)), (('-drillingNL',), 'Newton'), (('-corotational',), 'Newton')],
    ids=['Newton', *ALGORITHMS, 'Newton-drillingNL', 'Newton-corotational'])
@pytest.mark.parametrize('layers', STEP)
@pytest.mark.parametrize('mesh', MESHES)
def test_the_internal_residual_is_closed(mesh, layers, options, algorithm):
    """It was 2 to 5 % with Newton and NewtonLineSearch, and closed with the others."""
    _wall(mesh, layers, options)
    _push(layers, STEPS[layers], algorithm)
    assert _open_residual() < 1e-7


def test_the_measure_sees_an_open_residual():
    """Without enhanced strains nothing closes it: the stresses of `-noeas` do not satisfy the condition."""
    _wall('distorted', 'elastic', ('-noeas',))
    _push('elastic', 1)
    assert _open_residual() > 1e-2


@pytest.mark.parametrize('algorithm', ALGORITHMS)
@pytest.mark.parametrize('layers', STEP)
@pytest.mark.parametrize('mesh', MESHES)
def test_algorithms_agree_static(mesh, layers, algorithm):
    states = []
    for a in ('Newton', algorithm):
        _wall(mesh, layers)
        states.append(_state(_push(layers, STEPS[layers], a)))
    assert _apart(*states) < 1e-5           # KrylovNewton stops 2e-6 away on the cracked wall


def _shake(mesh, layers, algorithm, rayleigh=(0.0, 0.0), options=(), steps=30):
    """A lateral force that grows in time and cracks or yields the wall, Newmark. Returns the top displacement of
    every step and the last state."""
    _wall(mesh, layers, options, rho=0.5)
    for n in TOP:
        ops.load(n, 999.0, 0, 0, 0, 0, 0)
    ops.rayleigh(0.0, 0.0, *rayleigh)
    _analysis(('Newmark', 0.5, 0.25), algorithm, 'Transient')
    out = []
    for step in range(steps):
        assert ops.analyze(1, 0.004) == 0, (algorithm, step)
        out.append(ops.nodeDisp(TOP[0], 1))
    return _state(out)


@pytest.mark.parametrize('rayleigh', [(0.0, 0.0), (1e-4, 0.0), (0.0, 1e-4)], ids=['undamped', 'betaK0', 'betaKc'])
@pytest.mark.parametrize('layers', ['j2', 'concrete'])
@pytest.mark.parametrize('mesh', MESHES)
def test_algorithms_agree_transient(mesh, layers, rayleigh):
    ref = _shake(mesh, layers, 'Newton', rayleigh)
    for algorithm in ('KrylovNewton', 'ModifiedNewton'):
        assert _apart(ref, _shake(mesh, layers, algorithm, rayleigh)) < 1e-6, algorithm


@pytest.mark.parametrize('layers', ['j2', 'concrete'])
def test_algorithms_agree_with_a_damping_object(layers):
    """`-damp` adds a force of its own to the stresses, and so to the internal residual."""
    a, b = (_shake('distorted', layers, algorithm, options=('-damp', 1)) for algorithm in ('Newton', 'KrylovNewton'))
    assert _apart(a, b) < 1e-6
    assert _apart(a, _shake('distorted', layers, 'KrylovNewton')) > 1e-3, 'the damping does nothing'


@pytest.mark.parametrize('algorithm', ['Newton', 'KrylovNewton'])
@pytest.mark.parametrize('layers', ['j2', 'concrete'])
def test_no_damping_is_no_damping(layers, algorithm):
    """`betaK0` = 1e-15 damps nothing, but it asks for the initial stiffness with every force."""
    assert _apart(_shake('distorted', layers, algorithm, (0.0, 0.0)), _shake('distorted', layers, algorithm, (1e-15, 0.0))) < 1e-6


def _save_wipe_restore(folder):
    ops.database('File', str(folder / 'db'))
    ops.save(1)
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    ops.database('File', str(folder / 'db'))
    ops.restore(1)


@pytest.mark.parametrize('event', ['refused', 'restored'])
@pytest.mark.parametrize('algorithm', ['Newton', 'KrylovNewton'])
@pytest.mark.parametrize('layers', ['j2', 'concrete'])
@pytest.mark.parametrize('mesh', MESHES)
def test_an_interruption_leaves_no_trace(mesh, layers, algorithm, event, tmp_path):
    """A step that is refused, or a restore. The path after it is that of a run without it."""
    states = []
    for interrupted in (False, True):
        _wall(mesh, layers)
        path = _push(layers, STEPS[layers], algorithm)
        if interrupted and event == 'refused':
            _analysis(('DisplacementControl', TOP[0], 1, 10 * STEP[layers]), tol=1e-14, iterations=2)
            assert ops.analyze(1) != 0
        elif interrupted:
            _save_wipe_restore(tmp_path)
        states.append(_state(_push(layers, 3, algorithm, path)))
    assert _apart(*states) < 1e-6


@pytest.mark.parametrize('cells, size, steps, limit', [
    (2, 50.0, 400, 0.01), (2, 50.0, 550, 0.01), (4, 25.0, 200, 0.01), (4, 25.0, 400, 0.01), (8, 12.5, 425, 0.05)])
def test_a_softening_bar_dissipates_its_fracture_energy(cells, size, steps, limit, monkeypatch):
    """Implicit, with the default tangent. The bar of test_ladrunoRCConcrete_meshobj cracks in its weak
    end. Its energy is that of the same bar without the enhanced strains, which is the fracture energy
    that the law was given. With Newton the default shells gave twice that (1081 against 540): their
    enhanced strains stood still at a residual of up to 7e-2. Several numbers of steps, for the solver
    has to find its way out of the uniform state, which balances but is not stable: one that stays there
    gives 884 or 1081 with some. With 8 cells it scatters with the number of steps, by up to 3.4 % of
    the 540 here."""
    import test_ladrunoRCConcrete_meshobj as bar
    energy = []
    for options in ((), ('-noeas',)):
        element = ops.element
        with monkeypatch.context() as m:
            m.setattr(bar.ops, 'element', lambda kind, tag, *a: element(kind, tag, *a, *options))
            _, e, done = bar._run_bar(cells, cells // 2, size, True, nsteps=steps)
        assert done == steps
        energy.append(e)
    print('ENERGY', cells, steps, energy)
    assert energy[0] == pytest.approx(energy[1], rel=limit)


def test_prescribed_displacements_do_not_hide_the_residual():
    """One shell of cracking concrete with every displacement prescribed, all but uniform. The global
    system has nothing to solve, so no global iteration can correct the enhanced strains and no
    convergence test sees them: the element has to."""
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    for n, (x, z) in enumerate(((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)), 1):
        ops.node(n, x, 0.0, z)
    _section('concrete')
    ops.element('ASDShellQ4', 1, 1, 2, 3, 4, 10)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    move = {1: (0.0, 0.0), 2: (0.0, 0.0), 3: (9e-4, 1.1e-3), 4: (1e-3, 8e-4)}
    for n, (u, w) in move.items():
        for dof, v in enumerate((u, 0.0, w, 0.0, 0.0, 0.0), 1):
            ops.sp(n, dof, v)
    ops.system('FullGeneral'); ops.numberer('Plain'); ops.constraints('Transformation')
    ops.test('NormDispIncr', 1e-9, 50); ops.algorithm('Newton')
    ops.integrator('LoadControl', 0.05); ops.analysis('Static')
    worst = 0.0
    for _ in range(20):
        assert ops.analyze(1) == 0
        worst = max(worst, _open_residual())
    assert worst < 1e-7           # open: 8e-2


def _forces(e=1):
    return np.array(ops.eleResponse(e, 'stresses')).reshape(4, 8)


def test_a_uniform_shell_stays_uniform():
    """A square shell pulled uniformly past its peak and to 90 % of damage. Uniform enhanced strains are zero, so
    it is the shell without them. The solver must not make a crack out of round-off."""
    answers = []
    for options in ((), ('-noeas',)):
        ops.wipe()
        ops.model('basic', '-ndm', 3, '-ndf', 6)
        for n, (x, z) in enumerate(((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)), 1):
            ops.node(n, x, 0.0, z)
        _section('concrete')
        ops.element('ASDShellQ4', 1, 1, 2, 3, 4, 10, *options)
        ops.timeSeries('Linear', 1)
        ops.pattern('Plain', 1, 1)
        for n in (1, 2, 3, 4):
            for dof in range(1, 7):
                ops.sp(n, dof, 3e-3 if dof == 3 and n > 2 else 0.0)
        ops.system('FullGeneral'); ops.numberer('Plain'); ops.constraints('Transformation')
        ops.test('NormDispIncr', 1e-9, 50); ops.algorithm('Newton')
        ops.integrator('LoadControl', 0.02); ops.analysis('Static')
        path = []
        for _ in range(50):
            assert ops.analyze(1) == 0
            path.append(_forces())
        answers.append(np.array(path))
    with_eas, without = answers
    size = abs(without).max()
    assert abs(with_eas - with_eas[:, :1, :]).max() < 1e-9 * size
    assert abs(with_eas - without).max() < 1e-9 * size


def _cyclic_wall(algorithm, crack_planes, monkeypatch, parts=1, tol=1e-5, iterations=50):
    """The wall of test_wp308_asdshellq4_layered_cache, +-4 mm and 7 mm in steps of 1 mm / `parts`: base shear of every step."""
    import test_wp308_asdshellq4_layered_cache as deck
    material = ops.nDMaterial

    def law(kind, tag, *a):
        if '-crackPlanes' in a and not crack_planes:
            a = a[:a.index('-crackPlanes')] + a[a.index('-crackPlanes') + 4:]
        return material(kind, tag, *a)

    with monkeypatch.context() as m:
        m.setattr(deck.ops, 'nDMaterial', law)
        top = deck._build(nx=deck.TNX, nz=deck.TNZ)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    for n in top:
        ops.load(n, 1.0, 0, 0, 0, 0, 0)
    ops.system('UmfPack'); ops.numberer('RCM'); ops.constraints('Plain')
    ops.test('NormDispIncr', tol, iterations, 0); ops.algorithm(algorithm)
    shear = []
    for steps, du in ((4, 1e-3), (8, -1e-3), (11, 1e-3)):
        ops.integrator('DisplacementControl', top[0], 1, du / parts)
        ops.analysis('Static', '-noWarnings')
        for _ in range(steps * parts):
            assert ops.analyze(1) == 0, (algorithm, len(shear) + 1)
            shear.append(ops.getTime())
    return np.array(shear)


def test_a_cyclic_wall_does_not_depend_on_the_algorithm(monkeypatch):
    """The end shear was 2.8 % apart, 216.5 kN with Newton and 210.6 with KrylovNewton. In quarter steps: a step
    of 1 mm can end in more than one balanced state here, and the two then differ by 6e-3 at any tolerance."""
    a, b = (_cyclic_wall(algorithm, False, monkeypatch, 4, 1e-10, 300) for algorithm in ('Newton', 'KrylovNewton'))
    print('APART', abs(a - b).max() / abs(a).max())
    assert abs(a - b).max() < 1e-6 * abs(a).max()


def _prescribed_shell(seed, *law):
    """One distorted concrete shell, all its displacements prescribed."""
    rng = np.random.default_rng(seed)
    P = np.array([[0, 0, 0], [1, 0, 0], [1, 0, 1], [0, 0, 1]], float)
    P[:, [0, 2]] += 0.12 * rng.uniform(-1, 1, (4, 2))
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    for n, p in enumerate(P, 1):
        ops.node(n, *map(float, p))
    ops.nDMaterial('ASDConcrete3D', 1, 3e7, 0.2, *LAWS, *law)
    ops.nDMaterial('PlateFromPlaneStress', 2, 1, 1.25e7)
    ops.section('LayeredShell', 10, 4, *(2, 0.05) * 4)
    ops.element('ASDShellQ4', 1, 1, 2, 3, 4, 10)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    for n in range(1, 5):
        for dof in range(1, 7):
            ops.sp(n, dof, float(2e-3 * rng.uniform(-1, 1)) if dof in (1, 3) else 0.0)
    ops.system('FullGeneral'); ops.numberer('Plain'); ops.constraints('Transformation')


def _refusing_shell(seed, tolerance, algorithm='Newton'):
    """The shell above in 20 steps up to the first that is refused. The largest IMPL-EX error of each accepted step."""
    _prescribed_shell(seed, '-implex', '-implexControl', tolerance, 0.01)
    ops.test('FixedNumIter', 3)
    ops.algorithm(algorithm)
    ops.integrator('LoadControl', 1 / 60)
    ops.analysis('Static', '-noWarnings')
    errors = []
    while len(errors) < 20 and ops.analyze(1) == 0:
        errors.append(max(ops.eleResponse(1, 'material', str(g), 'fiber', str(k), 'implexError')[0]
                          for g in range(1, 5) for k in range(1, 5)))
    return errors


@pytest.mark.parametrize('algorithm', ['Newton', 'ModifiedNewton'])
@pytest.mark.parametrize('seed', [53, 175, 183, 216, 264])
def test_a_refusal_of_the_law_refuses_the_step(seed, algorithm):
    """`-implexControl` refuses a strain whose IMPL-EX error is too large, and asks for a shorter step so. The
    solver backs off from such a strain. If it cannot balance the shell before it, the step is refused: it was
    accepted with an open residual, an error just below the tolerance and strains up to 11 % off."""
    balanced = _refusing_shell(seed, 1e9)
    first = next(k for k, e in enumerate(balanced) if e > 0.05)
    assert first >= 2 and balanced[first] > 0.06
    print('SEED', seed, algorithm, first, [round(e, 4) for e in balanced[:first + 1]])
    assert len(_refusing_shell(seed, 0.05, algorithm)) == first
    # and a tolerance that the balanced shell keeps refuses nothing
    assert _refusing_shell(seed, 1.5 * max(balanced[:first + 1]), algorithm)[:first + 1] == pytest.approx(balanced[:first + 1], rel=1e-6)


def test_an_open_shell_is_left_at_its_internal_strains():
    """Where the law jumps, a solve can end out of balance. The sections and the internal DOFs have to be those of the
    same state. After a refused step the shell makes its strains from its internal DOFs alone, so they must be the
    strains of the open state."""
    left = []
    for seed in (22, 35, 97, 117, 120, 123):
        _prescribed_shell(seed, '-crackPlanes', 8, 8, 45.0)
        ops.test('FixedNumIter', 1)
        ops.algorithm('Linear')
        ops.integrator('LoadControl', 1 / 20)
        ops.analysis('Static', '-noWarnings')
        for _ in range(20):
            assert ops.analyze(1) == 0
            if _open_residual() > 1e-8:
                break
        left.append(_open_residual())
        strains = np.array(ops.eleResponse(1, 'strains'))
        ops.algorithm('Newton')
        ops.test('NormDispIncr', -1.0, 2, 0)        # no step passes
        assert ops.analyze(1) != 0
        assert abs(np.array(ops.eleResponse(1, 'strains')) - strains).max() < 1e-12 * abs(strains).max()
    print('OPEN', left)
    assert sum(r > 1e-4 for r in left) >= 3         # or this test tests nothing


def test_a_law_that_jumps_does_not_stop_the_wall(monkeypatch):
    """With `-crackPlanes` the stress of ASDConcrete3D jumps where the nearest crack plane changes (#1623). No
    enhanced strain balances a shell there. The element stays before the jump, and KrylovNewton goes on. Newton
    does not: it alternates between two states in step 5 and refuses it."""
    shear = _cyclic_wall('KrylovNewton', True, monkeypatch)
    assert len(shear) == 23 and np.isfinite(shear).all()


def test_the_axes_of_the_section_do_not_matter():
    """`-local` turns the axes of the section. With isotropic layers nothing else may change."""
    states = []
    for options in ((), ('-local', 0.6, 0.0, 0.8)):
        _wall('distorted', 'j2', options)
        state = _state(_push('j2', STEPS['j2']))
        states.append({k: state[k] for k in ('path', 'disp')})
    assert _apart(*states) < 1e-8


def test_the_threads_give_the_same_bits(monkeypatch, capfd):
    """The update asks the sections for their forces and tangents now, and it runs on the threads. With
    ASDSteel1D: the model runs its element loops serially if one layer is not known to be safe, as Steel02."""
    if ops.ladrunoThreads(4) < 4:
        ops.ladrunoThreads(1)
        pytest.skip('fewer than 4 threads')
    section = _section
    monkeypatch.setitem(globals(), '_section', lambda layers: section(layers, ('ASDSteel1D', 200e6, 420e3, 600e3, 0.15)))
    states = []
    try:
        for threads in (1, 4):
            _wall('distorted', 'concrete')
            ops.ladrunoThreads(threads)
            capfd.readouterr()
            states.append(_state(_push('concrete', STEPS['concrete'])))
    finally:
        ops.ladrunoThreads(1)
    text = capfd.readouterr().err
    if 'WITHOUT LADRUNO_OPENMP' not in text:
        assert 'element update loop THREADED' in text and 'SERIAL' not in text, text
    assert _apart(*states) == 0.0


def test_a_slab_does_not_iterate_on_round_off():
    """A flat 8 x 8 slab in bending past yield. Its membrane forces are what the layers leave over, round-off. A
    solver that measures its residual by them alone never ends, and the noise grows: 8e-10 of the moments."""
    n, side = 8, 6.0
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    for j in range(n + 1):
        for i in range(n + 1):
            edge = i in (0, n) or j in (0, n)
            dx, dy = (0.0, 0.0) if edge else (0.02 * ((7 * i + 3 * j) % 5 - 2), 0.02 * ((3 * i + 5 * j) % 7 - 3))
            ops.node(1 + i + j * (n + 1), side * i / n + dx, side * j / n + dy, 0.0)
            if edge:
                ops.fix(1 + i + j * (n + 1), 1, 1, 1, 0, 0, 0)
    ops.nDMaterial('LadrunoJ2', 1, 1.6e7, 1.2e7, '-iso', 'voce', 3e3, 0.0, 0.0, 1e5)
    ops.section('LayeredShell', 10, 6, *(1, 0.03) * 6)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    for j in range(n):
        for i in range(n):
            a = 1 + i + j * (n + 1)
            ops.element('ASDShellQ4', 1 + i + j * n, a, a + 1, a + n + 2, a + n + 1, 10)
            if i and j:
                ops.load(a, 0, 0, -56.0, 0, 0, 0)
    _analysis(('LoadControl', 0.03), tol=1e-9)
    for _ in range(10):
        assert ops.analyze(1) == 0
    N, M = (np.concatenate([_forces(e)[:, k:k + 3] for e in ops.getEleTags()]) for k in (0, 3))
    assert abs(N).max() < 3e-11 * abs(M).max(), abs(N).max() / abs(M).max()


@pytest.mark.parametrize('layers', ['concrete', 'j2', 'orthotropic'])
def test_bending_does_not_hide_the_residual(layers):
    """Distorted shells with random displacements and rotations, far past cracking or yield. The solver ends at 1e-9 of
    the terms of the membrane forces and of the moments, the moments times 3 / h, or up to 4 times that. The h comes
    from the stiffness of the section in x. The orthotropic one has next to none in bending: with a limit of 400
    times in place of 4 some of its shells are left open by 2e-7, without a limit by 6e-6."""
    worst = []
    for seed in range(12):
        rng = np.random.default_rng(seed)
        ops.wipe()
        ops.model('basic', '-ndm', 3, '-ndf', 6)
        for n, (x, z) in enumerate(((0, 0), (1, 0), (1, 1), (0, 1)), 1):
            dx, dz = 0.12 * rng.uniform(-1, 1, 2)
            ops.node(n, float(x + dx), 0.0, float(z + dz))
        _section(layers)
        ops.element('ASDShellQ4', 1, 1, 2, 3, 4, 10)
        ops.timeSeries('Linear', 1)
        ops.pattern('Plain', 1, 1)
        for n in range(1, 5):
            for dof, size in enumerate((2e-3, 0.0, 2e-3, 0.1, 0.0, 0.1), 1):
                ops.sp(n, dof, float(size * rng.uniform(-1, 1)))
        ops.system('FullGeneral'); ops.numberer('Plain'); ops.constraints('Transformation')
        ops.test('NormDispIncr', 1e-12, 50, 0); ops.algorithm('Newton')
        ops.integrator('LoadControl', 0.1); ops.analysis('Static', '-noWarnings')
        worst.append(0.0)
        for step in range(10):
            assert ops.analyze(1) == 0, (seed, step)
            worst[-1] = max(worst[-1], _open_residual(bending=4 * 3 / 0.2))
        strains = np.array(ops.eleResponse(1, 'strains')).reshape(4, 8)
        assert abs(strains[:, :3]).max() > 1e-3 and abs(strains[:, 3:6]).max() > 0.02, seed    # they were applied
    print('BENT', layers, ' '.join('%.0e' % w for w in worst))
    assert max(worst) < 5e-9


@pytest.mark.parametrize('algorithm', ['Newton', 'KrylovNewton'])
def test_a_wall_bent_out_of_its_plane_closes_its_membrane_forces(algorithm):
    """A cracking wall with bars in both faces that is pushed in its plane and a little out of it. Measured with the
    moments, without the limit on their part, its shells are left open by 0.11 of their membrane forces."""
    _wall('distorted', 'thin in x')
    for n in TOP:
        ops.load(n, 0.0, 0.05, 0, 0, 0, 0)
    _analysis(('DisplacementControl', TOP[0], 1, 1e-4), algorithm, tol=1e-9)
    worst = 0.0
    for step in range(10):
        assert ops.analyze(1) == 0, step
        worst = max(worst, _open_residual())
    print('BENT WALL', algorithm, worst, max(abs(_forces(e)[:, 3:6]).max() for e in ops.getEleTags()))
    assert worst < 1e-6


@pytest.mark.parametrize('integrator, algorithm', [(('Newmark', 0.5, 0.25), 'Linear'), (('HHT', 0.7), 'Newton')])
def test_the_solver_does_not_update_the_damping_object(integrator, algorithm):
    """These two update the shells after the last call for forces. A damping object that follows that update
    commits another history than its forces had (1.8 % and 0.4 % of the displacement). A chain of elastic shells
    in uniform strain: its enhanced strains are zero, so it is the chain without them."""
    ends = []
    for options in ((), ('-noeas',)):
        ops.wipe()
        ops.model('basic', '-ndm', 3, '-ndf', 6)
        for i in range(4):
            for j in range(2):
                n = 1 + 2 * i + j
                ops.node(n, float(i), 0.0, float(j))
                ops.mass(n, 0.5, 0.5, 0.5, 0, 0, 0)
                ops.fix(n, int(i == 0), 1, 1, 1, 1, 1)
        _section('elastic')
        ops.damping('Uniform', 1, 0.05, 1.0, 100.0)
        for i in range(3):
            ops.element('ASDShellQ4', i + 1, 1 + 2 * i, 3 + 2 * i, 4 + 2 * i, 2 + 2 * i, 10, '-damp', 1, *options)
        ops.timeSeries('Linear', 1)
        ops.pattern('Plain', 1, 1)
        for n in (7, 8):
            ops.load(n, 999.0, 0, 0, 0, 0, 0)
        _analysis(integrator, algorithm, 'Transient')
        path = []
        for _ in range(20):
            assert ops.analyze(1, 0.004) == 0
            path.append(ops.nodeDisp(7, 1))
        ends.append(np.array(path))
    assert abs(ends[0] - ends[1]).max() < 1e-10 * abs(ends[1]).max()


@pytest.mark.parametrize('between', ['nothing', 'reactions'])
def test_the_stiffness_follows_a_new_modulus(between):
    """The element keeps its condensation matrices while the section tangents are the same. A modulus that changes
    between two calls, with no update in between, must reach the next stiffness."""
    def step(modulus, change=None):
        _wall('distorted', 'elastic')
        for e in ops.getEleTags():
            ops.parameter(e, 'element', e, 'E')
            ops.updateParameter(e, modulus)
        _analysis(('LoadControl', 100.0), 'Linear')
        assert ops.analyze(1) == 0
        if change:
            ops.reactions()
            for e in ops.getEleTags():
                ops.updateParameter(e, change)
            if between == 'reactions':
                ops.reactions()
            ops.integrator('LoadControl', 0.0)
            assert ops.analyze(1) == 0
        return np.array([ops.nodeDisp(n) for n in ops.getNodeTags()])

    old, new, changed = step(3e7), step(1e7), step(3e7, 1e7)
    assert abs(old - new).max() > 0.5 * abs(new).max()
    assert abs(changed - new).max() < 1e-9 * abs(new).max()


def test_an_elastic_wall_pushed_in_one_step_has_its_stresses():
    """Prescribed displacements in one step of `Newton`: the older builds left the enhanced strains out of the first
    step. Displacements and reactions were right, the stresses 11 to 27 % off (walls of 4 x 4 and 12 x 12 shells)."""
    answers = []
    for algorithm in ('Newton', 'KrylovNewton'):
        _wall('distorted', 'elastic')
        for n in TOP:
            for dof in range(1, 7):
                ops.sp(n, dof, 2e-3 if dof == 1 else 0.0)
        ops.system('UmfPack'); ops.numberer('RCM'); ops.constraints('Transformation')
        ops.test('NormDispIncr', 1e-11, 50, 0); ops.algorithm(algorithm)
        ops.integrator('LoadControl', 1.0); ops.analysis('Static', '-noWarnings')
        assert ops.analyze(1) == 0
        assert ops.nodeDisp(TOP[0], 1) == pytest.approx(2e-3)
        assert _open_residual() < 1e-9, algorithm
        answers.append(np.array([_forces(e) for e in ops.getEleTags()]))
    assert abs(answers[0] - answers[1]).max() < 1e-9 * abs(answers[1]).max()


def test_an_imperfect_panel_has_one_curve_after_its_peak(monkeypatch):
    """PV27 of Vecchio and Collins on one shell, one node moved by 1e-4 of the side. After the peak the panel opens one
    crack. Before, `Newton` stayed uniform (3.73 MPa at a shear strain of 0.012) and `KrylovNewton` did not (0.71)."""
    import test_ladrunoRCConcrete_wp316_guards as panel
    node, algorithm = ops.node, ops.algorithm
    curves = []
    for name in ('Newton', 'KrylovNewton'):
        with monkeypatch.context() as m:
            m.setattr(panel.ops, 'node', lambda n, x, y, z: node(n, x * (1.0001 if n == 3 else 1.0), y, z))
            m.setattr(panel.ops, 'algorithm', lambda *a: algorithm(name))
            path, done = panel._panel('PV27', panel.MCFT + ['-crackedNu', 0.0], 240)
        assert done, (name, path[-1])
        curves.append(np.array(path)[:, 1])
    print('PANEL', [c.max() for c in curves], [c[-1] for c in curves])
    assert curves[0].max() > 6.0
    assert abs(curves[0] - curves[1]).max() < 0.01 * curves[0].max()
    assert max(c[-1] for c in curves) < 1.0


@pytest.mark.xfail(strict=True, raises=AssertionError, reason='with -implex a softening shell dissipates too much, less so '
                   'with smaller steps: 921 with 500, 669 with 4000 (ledger quirk of WP-1499)')
def test_a_softening_bar_with_implex(monkeypatch):
    """The bar above with -implex. Before WP-1573 it dissipated 1116 with 500 steps and 1084 with 4000; `-noeas` gives
    574 and 542."""
    import test_ladrunoRCConcrete_meshobj as bar
    material, element = ops.nDMaterial, ops.element
    monkeypatch.setattr(bar.ops, 'nDMaterial', lambda kind, tag, *a: material(kind, tag, *a, '-implex'))
    energy = []
    for options in ((), ('-noeas',)):
        monkeypatch.setattr(bar.ops, 'element', lambda kind, tag, *a, o=options: element(kind, tag, *a, *o))
        _, e, done = bar._run_bar(8, 4, 12.5, True, nsteps=500)
        if done != 500:
            pytest.fail('the push stopped at step %d' % done)
        energy.append(e)
    print('ENERGY', 'implex', energy)
    if max(energy) > 1000.0:
        pytest.fail('the energy is that of before WP-1573: %.0f' % max(energy))
    assert energy[0] == pytest.approx(energy[1], rel=0.05)


EXACT = pytest.mark.xfail(strict=True, raises=AssertionError, reason='with the exact tangent a softening shell can stay in '
                          'its uniform state and dissipate up to twice its fracture energy (ledger quirk of WP-1499)')


def _bar_with_the_exact_tangent(law, cells, size, steps, uneven, monkeypatch):
    """The bar above with the tangent that belongs to the stresses, which is not positive definite once the concrete
    softens. A step with it stays in the uniform state, balanced but not stable: 720 to 941 in place of 540. The energy
    is right with the default tangent, or with `-noeas`. `uneven`: the nodes inside the bar are moved by up to this
    part of a cell. Returns the energy and the steps that were passed."""
    import test_ladrunoRCConcrete_meshobj as bar
    material, node = ops.nDMaterial, ops.node
    random = np.random.default_rng(1)

    def moved(tag, x, y, z):
        dx, dy = uneven * size * random.uniform(-1.0, 1.0, 2)
        node(tag, x + dx * (0.0 < x < cells * size), y + dy * (0.0 < y < cells // 2 * size), z)

    def exact(kind, tag, *a):
        return material(law, tag, *a, '-dualTangent' if law == 'LadrunoRCConcrete' else '-tangent')
    with monkeypatch.context() as patch:
        patch.setattr(bar.ops, 'node', moved)
        patch.setattr(bar.ops, 'nDMaterial', exact)
        _, energy, done = bar._run_bar(cells, cells // 2, size, True, nsteps=steps)
    print('ENERGY', law, cells, steps, energy, 'stopped at step %d' % done if done != steps else '')
    if done == steps and energy > 1000.0:
        pytest.fail('the energy is that of before WP-1573: %.0f' % energy)
    return energy, done


@EXACT
@pytest.mark.parametrize('law, cells, size, steps, uneven', [
    ('LadrunoRCConcrete', 4, 25.0, 400, 0.0), ('ASDConcrete3D', 8, 12.5, 400, 1e-4)])
def test_a_softening_bar_with_the_exact_tangent(law, cells, size, steps, uneven, monkeypatch):
    energy, done = _bar_with_the_exact_tangent(law, cells, size, steps, uneven, monkeypatch)
    if done != steps:
        pytest.fail('the push stopped at step %d' % done)
    assert energy == pytest.approx(540.0, rel=0.1)


@EXACT
def test_softening_bars_with_the_exact_tangent(monkeypatch):
    """8 cells, a fixed set of 11 pushes in place of the two with 400 and 500 steps (WP-1677). Where this bar stops is
    chance. Of the 21 step counts from 300 to 500, every 10, six stop always. Of the pushes with the others 110 of 765
    stop with WP-1573 and 104 with WP-1677 (gcc 14), 107 and 106 with gcc 11, on 51 meshes whose nodes differ by less
    than 1e-10 of a cell. A test of one push fails with the next compiler, so the set is judged as a whole: at least 4
    reach the end. That is the fewest of WP-1573 in 102 such sets; with its rates it would be fewer in 1 of 530. The
    energy is wrong in all that do, 748 at the lowest of 5100 pushes, so the test reports it as soon as one is right,
    within 10 % of 540."""
    pushes = [_bar_with_the_exact_tangent('LadrunoRCConcrete', 8, 12.5, n, 0.0, monkeypatch) + (n,)
              for n in range(300, 501, 20)]
    energies = [energy for energy, done, n in pushes if done == n]
    if len(energies) < 4:
        pytest.fail('only %d of %d pushes reached the end: %s' % (len(energies), len(pushes), [p[1:] for p in pushes]))
    assert any(energy == pytest.approx(540.0, rel=0.1) for energy in energies)


SHAPE = ((0.0, 0.0), (1.3, 0.12), (1.0, 1.22), (-0.15, 0.92))
PUSH = ((5e-3, 5e-3), (-5e-3, 5e-3), (8e-3, -5e-3), (-8e-3, -5e-3))


def _random_shell(seed):
    """Corners and displacements for `_shell_of_bars`."""
    rng = np.random.default_rng(seed)
    corners = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float) + rng.uniform(-0.15, 0.15, (4, 2))
    push = [[float(rng.uniform(-8e-3, 8e-3)) for _ in range(2)] for _ in range(4)]
    return corners.tolist(), push


def _shell_of_bars(shape, push, tag=1, scale=1.0):
    """One shell of bars without hardening in four directions, all its displacements prescribed."""
    at = 10 * tag
    for n, (x, y) in enumerate(shape, at + 1):
        ops.node(n, x, y, 5.0 * tag)
    ops.uniaxialMaterial('ElasticPP', at + 3, 200e6, 5e-4)
    layers = []
    for bar, angle in enumerate((0.0, 90.0, 45.0, -45.0), at + 4):
        ops.nDMaterial('PlateRebar', bar, at + 3, angle)
        layers += [bar, 0.05]
    ops.section('LayeredShell', at, 4, *layers)
    ops.element('ASDShellQ4', tag, at + 1, at + 2, at + 3, at + 4, at)
    for n, (u, v) in enumerate(push, at + 1):
        for dof, value in enumerate((scale * u, scale * v, 0.0, 0.0, 0.0, 0.0), 1):
            ops.sp(n, dof, value)


def _plastic_shell(steps, shape=SHAPE, push=PUSH):
    """The shell above, pushed far onto the plateau of its bars."""
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    _shell_of_bars(shape, push)
    ops.system('FullGeneral'); ops.numberer('Plain'); ops.constraints('Transformation')
    ops.test('NormDispIncr', 1e-12, 50); ops.algorithm('Newton')
    ops.integrator('LoadControl', 1.0 / steps); ops.analysis('Static', '-noWarnings')


@pytest.mark.parametrize('steps', [5, 40])
def test_a_shell_of_yielded_bars_balances(steps):
    """With all bars on their plateau there is no stiffness left to iterate with. In these steps the shell balances,
    where the builds before WP-1573 ended with strains of 1e14. Not every shape does: about one in fifteen stays open,
    and one step for the whole push leaves this one open by 0.3. A hardening of 1e-4 or concrete closes them."""
    _plastic_shell(steps)
    worst = 0.0
    for _ in range(steps):
        assert ops.analyze(1) == 0
        worst = max(worst, _open_residual())
    strains = abs(np.array(ops.eleResponse(1, 'strains'))).max()
    print('YIELDED', steps, worst, strains)
    assert worst < 1e-6
    assert strains < 0.1


@pytest.mark.parametrize('seed', [1, 6, 58])
def test_enhanced_strains_that_run_away_are_held(seed):
    """In these shapes the solver finds no balance in one iteration, and its strains grow by a constant factor. They were
    accepted at 1e6 to 1e14. Held at those of the last commit, the next iteration balances the first two shapes. The third
    stays open, with strains like those of the others."""
    _plastic_shell(10, *_random_shell(seed))
    for step in range(10):
        assert ops.analyze(1) == 0, step
        strains = abs(np.array(ops.eleResponse(1, 'strains'))).max()
        print('HELD', seed, step, strains, _open_residual())
        assert strains < 0.03
    if seed != 58:
        assert _open_residual() < 1e-6


@pytest.mark.parametrize('seed', [6, 17, 161])
def test_a_held_shell_is_not_thrown_by_a_false_force(seed):
    """Explicit analysis: a free shell of bars with one update per step, its forces read after each, as a recorder does.
    Then the next update starts from an extrapolation with a nearly singular matrix, the strains run away, and the shell
    is held. Its forces are those of its sections: the residual gave up to 1e10 kN with that matrix, and velocities of
    7000 to 20,000 times those with `-noeas`. Shells that stay open without being held can still get such a force."""
    largest = {}
    for options in ((), ('-noeas',)):
        ops.wipe()
        ops.model('basic', '-ndm', 3, '-ndf', 6)
        shape, push = _random_shell(seed)
        ops.uniaxialMaterial('ElasticPP', 13, 200e6, 5e-4)
        layers = []
        for bar, angle in enumerate((0.0, 90.0, 45.0, -45.0), 14):
            ops.nDMaterial('PlateRebar', bar, 13, angle)
            layers += [bar, 0.05]
        ops.section('LayeredShell', 10, 4, *layers)
        for n, ((x, y), (u, v)) in enumerate(zip(shape, push), 1):
            ops.node(n, x, y, 5.0)
            ops.mass(n, *[50.0] * 6)
            ops.setNodeVel(n, 1, 100 * u, '-commit')
            ops.setNodeVel(n, 2, 100 * v, '-commit')
        ops.element('ASDShellQ4', 1, 1, 2, 3, 4, 10, *options)
        ops.system('Diagonal'); ops.numberer('Plain'); ops.constraints('Plain'); ops.algorithm('Linear')
        ops.integrator('ExplicitDifference'); ops.analysis('Transient', '-noWarnings')
        largest[options] = 0.0
        for _ in range(1500):
            assert ops.analyze(1, 2e-5) == 0
            ops.eleResponse(1, 'forces')
            largest[options] = max(largest[options], *(abs(ops.nodeVel(n, d)) for n in range(1, 5) for d in (1, 2)))
    print('THROWN', seed, largest)
    assert largest[()] < 1.3 * largest[('-noeas',)]


@pytest.mark.parametrize('seed, steps', [(58, 7), (167, 4), (186, 4)])
def test_the_tangent_of_a_held_shell_is_that_of_its_forces(seed, steps):
    """A step accepted with a held shell, then one of 1e-7 of the push, in which it is held again. Its internal DOFs do
    not move, so its forces change by the tangent without the condensation. The condensed one is off by 90 % or more."""
    def state():
        return (np.array(ops.eleResponse(1, 'forces')),
                np.array([ops.nodeDisp(n, d) for n in range(11, 15) for d in range(1, 7)]))
    _plastic_shell(10, *_random_shell(seed))
    assert ops.analyze(steps) == 0
    before = _open_residual()
    assert before > 1e-3                          # held, and not balanced
    forces, moved = state()
    ops.wipeAnalysis()
    ops.system('FullGeneral'); ops.numberer('Plain'); ops.constraints('Lagrange')      # the whole matrix of the shell
    ops.test('NormDispIncr', 1e-9, 5, 0); ops.algorithm('Linear')
    ops.integrator('LoadControl', 1e-7); ops.analysis('Static', '-noWarnings')
    assert ops.analyze(1) == 0
    assert _open_residual() == pytest.approx(before, rel=1e-3)
    after = state()
    forces, moved = after[0] - forces, after[1] - moved
    matrix = np.array(ops.printA('-ret'))
    matrix = matrix.reshape(int(round(len(matrix) ** 0.5)), -1)
    rows = [e for n in range(11, 15) for e in ops.nodeDOFs(n)]
    error = abs(matrix[np.ix_(rows, rows)] @ moved - forces).max() / abs(forces).max()
    print('TANGENT', seed, steps, before, error)
    assert error < 1e-6


@pytest.mark.parametrize('models', [1, 2])
def test_a_step_accepted_with_a_held_shell_is_told(models):
    """The warning, in a process of its own since it is printed once for each model. The third shape above stays open."""
    code = ("import sys; sys.path[:0] = %r\n" % sys.path +
            "import test_wp1573_enhanced_strains as t\n"
            "for _ in range(%d):\n" % models +
            "    t._plastic_shell(10, *t._random_shell(58))\n"
            "    assert t.ops.analyze(10) == 0\n")
    run = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True, timeout=120)
    assert run.returncode == 0, run.stderr[-2000:]
    said = (run.stdout + run.stderr).count('WARNING ASDShellQ4 (tag 1, time 0.')
    print('TOLD', said)
    assert said == models


@pytest.mark.xfail(strict=True, raises=AssertionError, reason='a step that is too large can break every bar of a shell of '
                   'bars only, and the step is accepted (ledger quirk of WP-1499)')
@pytest.mark.parametrize('seed', [26, 28, 32])
def test_a_shell_of_bars_that_break_keeps_its_load(seed):
    """A cantilever, one shell of bars with a hardening of 1e-2 that break at a strain of 0.05, pushed by 4 mm. In steps of
    0.5 mm no bar breaks. In the second step of 2 mm the iteration throws the free nodes to strains of 0.2 to 1.2, every
    bar breaks, and without forces everything is in balance. With unbreakable bars that step is refused."""
    loads = []
    for steps in (8, 2):
        ops.wipe()
        ops.model('basic', '-ndm', 3, '-ndf', 6)
        for n, (x, y) in enumerate(_random_shell(seed)[0], 1):
            ops.node(n, x, y, 0.0)
            ops.fix(n, *((1,) * 6 if n < 3 else (0, 0, 1, 1, 1, 0)))
        ops.uniaxialMaterial('Steel01', 2, 1e5, 200e6, 1e-2)
        ops.uniaxialMaterial('MinMax', 3, 2, '-min', -0.05, '-max', 0.05)
        layers = []
        for bar, angle in enumerate((0.0, 90.0, 45.0, -45.0), 4):
            ops.nDMaterial('PlateRebar', bar, 3, angle)
            layers += [bar, 0.05]
        ops.section('LayeredShell', 10, 4, *layers)
        ops.element('ASDShellQ4', 1, 1, 2, 3, 4, 10)
        ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1)
        for n in (3, 4):
            ops.load(n, 1.0, 0, 0, 0, 0, 0)
        ops.system('FullGeneral'); ops.numberer('Plain'); ops.constraints('Plain')
        ops.test('NormDispIncr', 1e-10, 50); ops.algorithm('Newton')
        ops.integrator('DisplacementControl', 3, 1, 4e-3 / steps); ops.analysis('Static', '-noWarnings')
        if ops.analyze(steps) != 0:
            pytest.fail('the push stopped')
        loads.append(ops.getTime())
    print('BROKEN', seed, loads)
    if not loads[0] > 1000.0:
        pytest.fail('the load is lost with small steps too')
    assert loads[1] == pytest.approx(loads[0], rel=0.1)


def test_a_held_shell_does_not_hide_a_refusal_of_the_law():
    """Beside a shell whose law refuses its fourth step (`-implexControl`) stands one of bars that runs away before it.
    It is held and refuses nothing, and the refusal of the other one stays."""
    accepted = {}
    for bars in (False, True):
        _prescribed_shell(53, '-implex', '-implexControl', 0.05, 0.01)
        if bars:
            _shell_of_bars(*_random_shell(1), tag=2, scale=20.0)
        ops.test('FixedNumIter', 3)
        ops.algorithm('Newton')
        ops.integrator('LoadControl', 1 / 60)
        ops.analysis('Static', '-noWarnings')
        accepted[bars] = 0
        while accepted[bars] < 20 and ops.analyze(1) == 0:
            accepted[bars] += 1
            if bars:
                strains = abs(np.array(ops.eleResponse(2, 'strains'))).max()
                print('BESIDE', accepted[bars], strains)
                assert strains < 0.03
    assert accepted == {False: 3, True: 3}


def test_the_initial_stiffness_can_be_asked_for_twice():
    """`Newton -initial` with betaK0 asks a cracked wall for its initial stiffness twice in a row. A second one made of
    the matrices of the first and the tangents of the cracked state took 541 iterations instead of 522."""
    _wall('distorted', 'concrete', rho=0.5)
    for n in TOP:
        ops.load(n, 6000.0, 0, 0, 0, 0, 0)
    ops.rayleigh(0.0, 0.0, 1e-3, 0.0)
    _analysis(('Newmark', 0.5, 0.25), 'Newton', 'Transient', 1e-9, 4000)
    ops.algorithm('Newton', '-initial')
    iterations = 0
    for step in range(24):
        assert ops.analyze(1, 0.004) == 0, step
        iterations += ops.testIter()
    print('ITERATIONS', iterations)
    assert iterations <= 525
