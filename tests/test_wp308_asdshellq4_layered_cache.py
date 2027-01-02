"""WP-308 -- ASDShellQ4 on LayeredShell sections: state-determination speed-up.

WP-308 made the element faster without changing a single bit of its results:

  * LayeredShellFiberSection caches its stress resultant and tangent for the
    current trial state (the element asks for each more than once per update:
    residual, tangent, -drillingNL reference, Rayleigh Kc refresh). Every call
    that moves the state invalidates the cache (setTrialSectionDeformation,
    commit, revert, revertToStart, updateParameter, recvSelf). It is on
    only if every layer declares Material::ladrunoResponseStored(). The section
    response `answersStored` (1 / 0) tells which. A parameter of a layer
    switched it off for good before WP-1797; now the section hears of every
    update.
  * ASDShellQ4 caches its lumped mass, guarded by the four section densities
    and the twelve nodal coordinates (the LadrunoMassCache.h idea).
  * ASDShellQ4 skips structural zeros in T, B and the section rotation, adding
    the remaining terms in the same order (a sum starting at +0 that skips
    exact +-0 terms gives the same bits).

So the oracle is EQUALITY of full-field digests, never a tolerance:

  * cracking + yielding wall, cache on == cache off (a layer without thickness
    that declares nothing switches it off), implicit Newton and IMPL-EX Linear
  * eigen after setNodeCoord == a fresh model built at the new coordinates
    (the mass guard sees the new geometry), and the same for a new density
  * the same wall on the WP-192 threaded element loops (all shells threaded,
    none serial in place): static and transient (mass, alphaM + betaKc, so
    getMass and the commit-time Kc refresh run on the threads) digests equal
    at 1 / 2 / 4 threads

The production gate (OZIEL push, 34 599 nodes, 8 steps, bitwise identical
displacements) is in `Ladruno_implementation/308_ladruno_asdshellq4_layered_perf.md`.
"""
import hashlib
import os
import subprocess

import pytest
from _testbed import ops
from _testbed.subprocess_run import run_python_script

pytestmark = [pytest.mark.zone_a]

NX, NZ, B = 2, 4, 2.0


def _tag(i, k, nx=NX):
    return 1 + i + k * (nx + 1)


def _stored():
    """May the sections answer from their last result? The same for all."""
    flags = {ops.eleResponse(e, 'material', g, 'answersStored')[0]
             for e in ops.getEleTags() for g in ('1', '4')}
    assert len(flags) == 1, flags
    return flags.pop() == 1


def _switch_off():
    """One layer more, of a law that does not declare its answers stored: the section asks
    every time. It has no thickness, so it adds zeros and no result moves by a bit."""
    ops.nDMaterial('ElasticIsotropic', 98, 3e7, 0.2)
    ops.nDMaterial('PlateFiber', 99, 98)
    return 99, 0.0


def _build(height=4.0, implex=False, nocache=False, rho=2.4, nx=NX, nz=NZ, ft=3e3, planes=True):
    """Cantilever wall strip in the XZ plane: concrete (ASDConcrete3D,
    crack planes) + two rebar curtains each way, -drillingNL."""
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    for k in range(nz + 1):
        for i in range(nx + 1):
            ops.node(_tag(i, k, nx), i * B / nx, 0.0, k * height / nz)
            if k == 0:
                ops.fix(_tag(i, k, nx), 1, 1, 1, 1, 1, 1)
    conc = ['-fc', 30e3 if ft < 1e5 else 1e9, '-ft', ft, '-rho', rho]
    if planes:
        conc += ['-crackPlanes', 4, 4, 45.0]
    if implex:
        conc.append('-implex')
    ops.nDMaterial('ASDConcrete3D', 1, 30e6, 0.2, *conc)
    ops.nDMaterial('PlateFromPlaneStress', 2, 1, 12.5e6)
    ops.uniaxialMaterial('ASDSteel1D', 3, 200e6, 420e3, 540e3, 0.10)
    ops.nDMaterial('PlateRebar', 4, 3, 0.0)
    ops.nDMaterial('PlateRebar', 5, 3, 90.0)
    layers = (2, 0.04, 4, 0.0008, 5, 0.0008, 2, 0.1, 4, 0.0008, 2, 0.04, *(_switch_off() if nocache else ()))
    ops.section('LayeredShell', 10, len(layers) // 2, *layers)
    e = 1
    for k in range(nz):
        for i in range(nx):
            ops.element('ASDShellQ4', e, _tag(i, k, nx), _tag(i + 1, k, nx),
                        _tag(i + 1, k + 1, nx), _tag(i, k + 1, nx), 10, '-drillingNL')
            e += 1
    assert _stored() == (not nocache)
    return [_tag(i, nz, nx) for i in range(nx + 1)]


def _push(top, algorithm='Newton', nx=NX, tol=1e-5):
    """Cyclic displacement-controlled push; digest of every nodal
    displacement and element 1's forces at every step, plus return codes."""
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    for n in top:
        ops.load(n, 1.0, 0, 0, 0, 0, 0)
    ops.system('UmfPack'); ops.numberer('RCM'); ops.constraints('Plain')
    ops.test('NormDispIncr', tol, 50)
    ops.algorithm(algorithm)
    h = hashlib.sha256()
    rcs, shear = [], []
    du = 1e-3
    for target in (0.004, -0.004, 0.007):      # not 0.008: Newton passed the peak there before
                                               # WP-1499 (but not with half steps), and does not since
        d = ops.nodeDisp(top[0], 1)
        n = round(abs(target - d) / du)
        ops.integrator('DisplacementControl', top[0], 1, (target - d) / n)
        ops.analysis('Static')
        for _ in range(n):
            rc = ops.analyze(1)
            rcs.append(rc)
            h.update(repr(rc).encode())
            for nd in ops.getNodeTags():
                h.update(repr(ops.nodeDisp(nd)).encode())
            f = ops.eleResponse(1, 'forces')
            h.update(repr(f).encode())
            ops.reactions()
            shear.append((ops.nodeDisp(top[0], 1),
                          -sum(ops.nodeReaction(_tag(i, 0, nx), 1) for i in range(nx + 1))))
    return h.hexdigest(), rcs, shear


def _secant(shear, i):
    u, v = shear[i]
    return v / u


@pytest.mark.parametrize('implex,algorithm', [(False, 'Newton'), (True, 'Linear')])
def test_cache_on_equals_off(implex, algorithm):
    on, rcs, shear = _push(_build(implex=implex), algorithm)
    assert all(rc == 0 for rc in rcs), rcs
    # the history is nonlinear (cracking): the last peak is far softer than
    # the first step, so the cached paths really ran on a changing state
    assert _secant(shear, -1) < 0.8 * _secant(shear, 0)
    off, rcs_off, _ = _push(_build(implex=implex, nocache=True), algorithm)
    assert rcs_off == rcs
    assert on == off


def _eigen():
    ops.system('UmfPack'); ops.numberer('RCM'); ops.constraints('Plain')
    return ops.eigen('-fullGenLapack', 3)


def test_mass_and_stiffness_follow_setNodeCoord():
    _build(height=4.0)
    before = _eigen()
    for k in range(NZ + 1):
        for i in range(NX + 1):
            c = ops.nodeCoord(_tag(i, k))
            ops.setNodeCoord(_tag(i, k), 3, c[2] * 1.5)
    moved = _eigen()
    _build(height=6.0)
    fresh = _eigen()
    assert moved != before
    assert moved == fresh


# --- WP-192 threaded element loops -------------------------------------------
# Every change above adds per-instance state (the section cache, the element's
# mass cache) or per-thread scratch; nothing is shared between elements. The
# proof is the digest at 1 / 2 / 4 threads, static (update, tangent, residual
# loops) and transient with mass and betaKc Rayleigh (getMass in the threaded
# residual loop, the Kc refresh in the threaded commit loop).

_DIST_BIN = os.environ.get("LADRUNO_DIST_BIN") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "dist", "bin")
_OPENMP_PROBE = (
    "import sys; sys.path.insert(0, %r)\n"
    "import opensees as ops\n"
    "print('LADRUNO_PROBE_HW', ops.ladrunoThreads(1 << 20))\n"
)


def _openmp_in():
    try:
        code, out = run_python_script(_OPENMP_PROBE % _DIST_BIN)
    except (OSError, subprocess.SubprocessError):
        return True
    if code != 0 or "LADRUNO_PROBE_HW" not in out:
        return True
    return "built WITHOUT LADRUNO_OPENMP" not in out


TNX, TNZ = 6, 8          # 48 elements: enough to spread over 4 threads


def _thread_counts():
    hw = ops.ladrunoThreads(1024)
    ops.ladrunoThreads(1)
    return [n for n in (1, 2, 4) if n <= hw]


def _transient(top, nx):
    """Sine force at the top, Newmark, mass from the section densities,
    Rayleigh alphaM + betaKc; digest of every displacement and velocity."""
    ops.rayleigh(0.1, 0.0, 0.0, 1.0e-3)
    ops.timeSeries('Trig', 2, 0.0, 10.0, 0.25)
    ops.pattern('Plain', 2, 2)
    for n in top:
        ops.load(n, 200.0 / len(top), 0, 0, 0, 0, 0)
    ops.system('UmfPack'); ops.numberer('RCM'); ops.constraints('Plain')
    ops.test('NormDispIncr', 1e-6, 50)
    ops.algorithm('Newton')
    ops.integrator('Newmark', 0.5, 0.25)
    ops.analysis('Transient')
    h = hashlib.sha256()
    rcs = []
    for _ in range(40):
        rc = ops.analyze(1, 0.01)
        rcs.append(rc)
        h.update(repr(rc).encode())
        for nd in ops.getNodeTags():
            h.update(repr(ops.nodeDisp(nd)).encode())
            h.update(repr(ops.nodeVel(nd)).encode())
    return h.hexdigest(), rcs, max(abs(ops.nodeDisp(n, 1)) for n in top)


def _threaded(nthreads, kind):
    top = _build(nx=TNX, nz=TNZ, planes=kind != 'static')     # the static push: the test below
    ops.ladrunoThreads(nthreads)
    try:
        if kind == 'static':
            d, rcs, _ = _push(top, nx=TNX)
            return d, rcs
        d, rcs, _ = _transient(top, TNX)
        return d, rcs
    finally:
        ops.ladrunoThreads(1)


@pytest.mark.skipif(not _openmp_in(), reason="binary built with LADRUNO_OPENMP=OFF")
@pytest.mark.parametrize('kind', ['static', 'transient'])
def test_threaded_equal_serial(kind, capfd):
    counts = _thread_counts()
    if len(counts) < 2:
        pytest.skip("single hardware thread")
    capfd.readouterr()
    digests = {}
    for n in counts:
        d, rcs = _threaded(n, kind)
        assert all(rc == 0 for rc in rcs), (n, rcs)
        digests[n] = d
    text = capfd.readouterr().err
    assert len(set(digests.values())) == 1, digests
    # the shells really ran on the threads, none left serial in place
    assert "element update loop THREADED" in text, text
    assert "PARTLY threaded" not in text, text


@pytest.mark.xfail(strict=True, raises=AssertionError, reason='#1623: the stress of -crackPlanes jumps where the nearest '
                   'plane changes')
def test_static_push_with_crack_planes():
    """The static push above with `-crackPlanes`. In step 5 one shell sits at such a jump and has no balanced state, so
    `Newton` alternates between two states. It passed while the default ASDShellQ4 did not see that (WP-1573)."""
    _, rcs, _ = _push(_build(nx=TNX, nz=TNZ), nx=TNX)
    assert all(rc == 0 for rc in rcs), rcs


def test_transient_is_nonlinear():
    """The transient deck cracks the wall (else the threaded test would only
    exercise elastic layers): its peak drift is far from the elastic one."""
    _, rcs, peak = _transient(_build(nx=TNX, nz=TNZ), TNX)
    assert all(rc == 0 for rc in rcs), rcs
    # same deck with concrete that cannot crack or crush
    _, _, peak_el = _transient(_build(nx=TNX, nz=TNZ, ft=1e9), TNX)
    assert abs(peak - peak_el) > 0.1 * peak_el, (peak, peak_el)


# --- what may be cached, and what must not (review of #1334) ------------------

def _strip(material, bars=None, nocache=False, element='ASDShellQ4'):
    """Two shells side by side. `material` makes the PlateFiber layer 11, `bars`
    the uniaxial material 3 of two bar layers."""
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    material()
    layers = [11, 0.1, 11, 0.1, 11, 0.1]
    if bars:
        bars()
        ops.nDMaterial('PlateRebar', 21, 3, 0.0)
        ops.nDMaterial('PlateRebar', 22, 3, 90.0)
        layers[2:2] = [21, 0.001, 22, 0.001]
    if nocache:
        layers += _switch_off()
    ops.section('LayeredShell', 1, len(layers) // 2, *layers)
    for i in range(3):
        ops.node(1 + i, float(i), 0.0, 0.0)
        ops.node(11 + i, float(i), 0.0, 1.0)
        ops.fix(1 + i, 1, 1, 1, 1, 1, 1)
    for i in range(2):
        ops.element(element, 1 + i, 1 + i, 2 + i, 12 + i, 11 + i, 1)


def _hs():
    ops.nDMaterial('LadrunoHS', 11, 35000., 35000., 105000., 0.5, 5.0, 42., 12.,
                   '-pref', 100., '-sig0', 25., '-rho', 2.0, '-stage', 0)


def _elastic(E=3e7, rho=2.4):
    ops.nDMaterial('ElasticIsotropic', 11, E, 0.2, rho)


def test_material_stage_reaches_every_shell():
    """updateMaterialStage calls setParameter on the elements until ONE takes it;
    the soils of the others pick the stage up when they are next asked. A
    section may keep only answers that its layers promise are stored
    (Material::ladrunoResponseStored)."""
    freq = {}
    for nocache in (False, True):
        _strip(_hs, nocache=nocache)
        assert not _stored()
        before = ops.eigen('-fullGenLapack', 2)      # the sections answer once, at stage 0
        ops.updateMaterialStage('-material', 11, '-stage', 1)
        freq[nocache] = ops.eigen('-fullGenLapack', 2)
        assert abs(freq[nocache][0] / before[0] - 1) > 1e-3, (before, freq)
    assert freq[False] == freq[True]


@pytest.mark.parametrize('name,new', [('E', 6e7), ('rho', 4.8)])
def test_parameter_reaches_the_answers(name, new):
    """A real parameter of a layer, changed after the section (E) and the mass
    (rho) have answered: the same as a model built with the new value."""
    _strip(_elastic)
    assert _stored()
    before = ops.eigen('-fullGenLapack', 2)
    for e in ops.getEleTags():
        ops.parameter(e, 'element', e, name)
    assert _stored()                                 # the section hears of an update: no need to switch off
    assert ops.eigen('-fullGenLapack', 2) == before
    for e in ops.getEleTags():
        ops.updateParameter(e, new)
    changed = ops.eigen('-fullGenLapack', 2)
    _strip(lambda: _elastic(**{name: new}))
    # not the same bits for E: the element reads its drilling stiffness once
    assert ops.eigen('-fullGenLapack', 2) == pytest.approx(changed, rel=1e-6)
    assert abs(changed[0] / before[0] - 1) > 0.1


def _step(tol=1e-5, iterations=50):
    ops.test('NormDispIncr', tol, iterations, 0)
    return ops.analyze(1)


def _setup(top, du, algorithm='Newton'):
    ops.wipeAnalysis()
    ops.system('UmfPack'); ops.numberer('RCM'); ops.constraints('Plain')
    ops.test('NormDispIncr', 1e-5, 50, 0)
    ops.algorithm(algorithm)
    ops.integrator('DisplacementControl', top[0], 1, du)
    ops.analysis('Static', '-noWarnings')


def _load(top, tag=1):
    ops.timeSeries('Linear', tag)
    ops.pattern('Plain', tag, tag)
    for n in top:
        ops.load(n, 1.0, 0, 0, 0, 0, 0)


def _all():
    out = [ops.getTime()]
    for n in ops.getNodeTags():
        out += ops.nodeDisp(n)
    for e in ops.getEleTags():
        out += ops.eleResponse(e, 'forces')
        for g in ('1', '2', '3', '4'):
            out += ops.eleResponse(e, 'material', g, 'forces')
    return out


LAWS = ('-Te', 0, 1e-4, 2e-3, '-Ts', 0, 3e3, 3e2, '-Td', 0, 0, 0.9,
        '-Ce', 0, 5e-4, 2e-3, 1e-2, '-Cs', 0, 15e3, 30e3, 6e3, '-Cd', 0, 0, 0, 0.8)


def _asd(view, *options):
    ops.nDMaterial('ASDConcrete3D', 1, 3e7, 0.2, *LAWS, *options)
    if view == 'PlateFiber':
        ops.nDMaterial('PlateFiber', 11, 1)
    else:
        ops.nDMaterial('PlateFromPlaneStress', 11, 1, 1.25e7)


CONCRETE = {
    'ASDConcrete3D-PlaneStress': lambda: _asd('PlaneStress'),
    'ASDConcrete3D-implex': lambda: _asd('PlaneStress', '-implex'),
    'ASDConcrete3D-PlateFiber': lambda: _asd('PlateFiber'),
    'LadrunoRCConcrete': lambda: ops.nDMaterial('LadrunoRCConcrete', 11, 3e7, 0.2, *LAWS, '-beta'),
    'ElasticIsotropic': _elastic,
}
BARS = {
    'ASDSteel1D': lambda: ops.uniaxialMaterial('ASDSteel1D', 3, 200e6, 420e3, 540e3, 0.10),
    'Steel02': lambda: ops.uniaxialMaterial('Steel02', 3, 420e3, 200e6, 0.02, 18.0, 0.925, 0.15),
    'Hysteretic': lambda: ops.uniaxialMaterial(
        'Hysteretic', 3, 420e3, 2.1e-3, 540e3, 0.1, -420e3, -2.1e-3, -540e3, -0.1, 0.8, 0.2, 0.0, 0.0, 0.0),
    'Elastic': lambda: ops.uniaxialMaterial('Elastic', 3, 200e6),
}


@pytest.mark.parametrize('concrete,bars', [(c, 'Steel02') for c in CONCRETE] + [('ASDConcrete3D-PlaneStress', b) for b in BARS if b != 'Steel02'])
def test_every_declared_material(concrete, bars):
    """Each material that declares its answers stored: on, and equal to off over
    a push, an unloading and a push back, read between the steps. The IMPL-EX
    case is the one that needs the commit to drop the cache: with Newton the
    section has answered since its last trial, and the commit then replaces the
    stress it iterated on by the implicit one."""
    out = {}
    for nocache in (False, True):
        _strip(CONCRETE[concrete], BARS[bars], nocache=nocache)
        assert _stored() == (not nocache)
        top = (11, 12, 13)
        _load(top)
        seen = []
        for du in (4e-5, -4e-5, -4e-5, 4e-5):
            _setup(top, du)
            for _ in range(5):
                assert _step(1e-9) == 0
                seen.append(_all())
        out[nocache] = seen
    assert out[False] == out[True]


@pytest.mark.parametrize('material', [_hs, lambda: (ops.nDMaterial('ElasticIsotropic', 1, 3e7, 0.2), ops.nDMaterial('PlateFiber', 11, 1))],
                         ids=['LadrunoHS', 'undeclared-behind-PlateFiber'])
def test_undeclared_material_is_asked_every_time(material):
    _strip(material)
    assert not _stored()


@pytest.mark.parametrize('implex', [False, True])
@pytest.mark.parametrize('event', ['refused', 'reset'])
def test_cache_forgets_with_the_layers(event, implex):
    """A refused step (revertToLastCommit) and a reset drop the cache. Read
    before AND after the event, so that a stale value would be there to be
    found."""
    algorithm = 'Linear' if implex else 'Newton'
    out = {}
    for nocache in (False, True):
        top = _build(implex=implex, nocache=nocache)
        _load(top)
        _setup(top, 1e-3, algorithm)
        seen = []
        for _ in range(4):
            assert _step() == 0
            seen.append(_all())
        if event == 'refused':
            ops.algorithm('Newton')
            ops.integrator('DisplacementControl', top[0], 1, 4e-3)
            assert _step(1e-30, 2) != 0
            seen.append(_all())
        elif event == 'reset':
            ops.reset()
            seen.append(_all())
        _setup(top, 1e-3, algorithm)
        for _ in range(3):
            assert _step() == 0
            seen.append(_all())
        out[nocache] = seen
    assert out[False] == out[True]


def test_reset_reaches_a_shell_without_update():
    """ShellMITC4 sets the section strain only when it is asked for forces, so
    after reset nothing but revertToStart tells the section."""
    for nocache in (False, True):
        _strip(CONCRETE['ASDConcrete3D-PlaneStress'], BARS['Steel02'], nocache=nocache, element='ShellMITC4')
        assert _stored() == (not nocache)
        _load((11, 12, 13))
        _setup((11, 12, 13), 4e-5)
        for _ in range(4):
            assert _step(1e-9) == 0
        assert max(map(abs, ops.eleResponse(1, 'stresses'))) > 1.0
        ops.reset()
        assert max(map(abs, ops.eleResponse(1, 'stresses'))) == 0.0


def test_a_parameter_still_reaches_the_answers_after_a_restore(tmp_path):
    """ShellMITC4 keeps its sections in a restore over the live model, and the
    sections their layers, so a parameter still points at both."""
    freq = {}
    for restore in (False, True):
        _strip(_elastic, element='ShellMITC4')
        for e in ops.getEleTags():
            ops.parameter(e, 'element', e, 'E')
        if restore:
            ops.database('File', str(tmp_path / 'db'))
            ops.save(1)
            ops.restore(1)
        assert _stored()
        before = ops.eigen('-fullGenLapack', 2)
        for e in ops.getEleTags():
            ops.updateParameter(e, 6e7)
        freq[restore] = ops.eigen('-fullGenLapack', 2)
        assert abs(freq[restore][0] / before[0] - 1) > 0.1
        ops.wipe()
    assert freq[False] == freq[True]


def test_cache_after_restore(tmp_path):
    """A restored model (sections built by the broker, state by recvSelf) reads
    and goes on the same with the cache and without. Its stresses are not
    compared with the saved ones: they differ on this element (#1499)."""
    out = {}
    for nocache in (False, True):
        top = _build(nocache=nocache)
        _load(top)
        _setup(top, 1e-3)
        for _ in range(4):
            assert _step() == 0
        saved = [ops.nodeDisp(n) for n in ops.getNodeTags()]
        name = str(tmp_path / ('off' if nocache else 'on'))
        ops.database('File', name)
        ops.save(1)
        ops.wipe()                                   # a restore over a live model: #1008
        ops.model('basic', '-ndm', 3, '-ndf', 6)
        ops.database('File', name)
        ops.restore(1)
        assert _stored() == (not nocache)
        back = _all()
        assert [ops.nodeDisp(n) for n in ops.getNodeTags()] == saved
        _load(top, 9)
        _setup(top, 1e-3)
        seen = [back]
        for _ in range(3):
            assert _step() == 0
            seen.append(_all())
        out[nocache] = seen
        ops.wipe()
    assert out[False] == out[True]


# --- the kernels that skip zeros ---------------------------------------------
# On and off the cache the same kernels run, so the tests above cannot see a term
# that is skipped by mistake. Mechanics can: no force for a rigid motion, a
# symmetric elastic stiffness, forces in balance on a warped shell, and the same
# in the deformed position with -corotational.

FLAT = [(0.0, 0.0, 0.0), (1.1, 0.1, 0.0), (1.3, 1.2, 0.0), (-0.1, 0.9, 0.0)]
WARPED = [(0.0, 0.0, 0.0), (1.1, 0.1, 0.12), (1.3, 1.2, -0.05), (-0.1, 0.9, 0.15)]
OPTIONS = {'default': (), 'noeas': ('-noeas',), 'local': ('-local', 0.6, 0.5, 0.2),
           'drillingStab': ('-drillingStab', 0.4), 'drillingNL': ('-drillingNL',)}


def _one(nodes, options, fixed=()):
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    ops.nDMaterial('ElasticIsotropic', 1, 3.0e4, 0.2)
    ops.nDMaterial('PlateFiber', 2, 1)
    ops.nDMaterial('ElasticIsotropic', 3, 9.0e4, 0.1)
    ops.nDMaterial('PlateFiber', 4, 3)
    # unsymmetric through the thickness: membrane and bending are coupled
    ops.section('LayeredShell', 1, 3, 2, 0.05, 4, 0.02, 2, 0.13)
    for i, x in enumerate(nodes):
        ops.node(i + 1, *x)
    for i in fixed:
        ops.fix(i, 1, 1, 1, 1, 1, 1)
    ops.element('ASDShellQ4', 1, 1, 2, 3, 4, 1, *options)


def _forces():
    f = ops.eleResponse(1, 'forces')
    return [f[6 * i:6 * i + 6] for i in range(4)]


def _unbalanced(position):
    """Resultant force and moment of the element's nodal forces."""
    r = [0.0] * 6
    for (x, y, z), (fx, fy, fz, mx, my, mz) in zip(position, _forces()):
        for k, v in enumerate((fx, fy, fz, mx + y * fz - z * fy, my + z * fx - x * fz, mz + x * fy - y * fx)):
            r[k] += v
    return max(map(abs, r))


@pytest.mark.parametrize('shape', [FLAT, WARPED], ids=['flat', 'warped'])
@pytest.mark.parametrize('option', OPTIONS)
def test_stiffness_is_symmetric_and_free_of_rigid_motions(shape, option):
    np = pytest.importorskip('numpy')
    _one(shape, OPTIONS[option])
    ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
    ops.test('NormDispIncr', 1.0, 1, 0)
    ops.algorithm('Linear')
    ops.integrator('GimmeMCK', 0.0, 0.0, 1.0)
    ops.analysis('Transient', '-noWarnings')
    ops.analyze(1, 0.0)
    K = np.array(ops.printA('-ret')).reshape(24, 24)
    size = abs(K).max()
    assert size > 1.0
    assert abs(K - K.T).max() < 1e-10 * size
    rigid = np.zeros((24, 6))
    for i in range(4):
        x, y, z = shape[i]
        dofs = ops.nodeDOFs(i + 1)
        rigid[dofs[:3], :3] = np.eye(3)
        rigid[dofs[3:], 3:] = np.eye(3)
        rigid[dofs[:3], 3:] = [[0, z, -y], [-z, 0, x], [y, -x, 0]]
    assert abs(K @ rigid).max() < 1e-9 * size
    # and nothing else is free: 24 - 6 stiff modes
    values = np.linalg.eigvalsh(0.5 * (K + K.T))
    assert values[6] > 1e-6 * values[-1]
    assert abs(values[:6]).max() < 1e-9 * values[-1]


@pytest.mark.parametrize('shape', [FLAT, WARPED], ids=['flat', 'warped'])
@pytest.mark.parametrize('option,kinematics', [(o, k) for o in OPTIONS for k in ('linear', 'corotational')])
def test_forces_balance(shape, option, kinematics):
    corotational = kinematics == 'corotational'
    _one(shape, OPTIONS[option] + (('-corotational',) if corotational else ()), fixed=(1, 2))
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    load = 12.0 if corotational else 1.0
    ops.load(3, 0.3 * load, -0.2 * load, load, 0.05 * load, 0.02 * load, -0.01 * load)
    ops.load(4, -0.1 * load, 0.4 * load, 0.8 * load, 0.0, -0.03 * load, 0.02 * load)
    ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
    ops.test('NormUnbalance', 1e-9, 15, 0)
    ops.algorithm('Newton')
    ops.integrator('LoadControl', 0.1)
    ops.analysis('Static', '-noWarnings')
    worst = 0
    for _ in range(10):
        assert ops.analyze(1) == 0
        worst = max(worst, ops.testIter())
    # the tangent belongs to the forces: one correction if linear, a few if not
    assert worst <= (7 if corotational else 2), worst
    moved = [[a + b for a, b in zip(x, ops.nodeDisp(i + 1)[:3])] for i, x in enumerate(shape)]
    if corotational:
        assert max(abs(v) for v in ops.nodeDisp(3)[:3]) > 0.1        # the rotation is finite
    size = max(abs(v) for f in _forces() for v in f)
    assert _unbalanced(moved if corotational else shape) < 1e-7 * size
