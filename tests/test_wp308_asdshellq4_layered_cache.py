"""WP-308 -- ASDShellQ4 on LayeredShell sections: state-determination speed-up.

WP-308 made the element faster without changing a single bit of its results:

  * LayeredShellFiberSection caches its stress resultant and tangent for the
    current trial state (the element asks for each more than once per update:
    residual, tangent, -drillingNL reference, Rayleigh Kc refresh). Every call
    that moves the state invalidates the cache (setTrialSectionDeformation,
    commit, revert, revertToStart, updateParameter, recvSelf); a setParameter
    registered on the section switches it off for good, because a parameter
    that reaches a layer updates the layer behind the section's back.
  * ASDShellQ4 caches its lumped mass, guarded by the four section densities
    and the twelve nodal coordinates (the LadrunoMassCache.h idea).
  * ASDShellQ4 skips structural zeros in T, B and the section rotation, adding
    the remaining terms in the same order (a sum starting at +0 that skips
    exact +-0 terms gives the same bits).

So the oracle is EQUALITY of full-field digests, never a tolerance:

  * cracking + yielding wall, cache on == cache off (setParameter switches
    it off), implicit Newton and IMPL-EX Linear
  * eigen after setNodeCoord == a fresh model built at the new coordinates
    (the mass guard and the section caches see the new geometry)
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


def _build(height=4.0, implex=False, nocache=False, rho=2.4, nx=NX, nz=NZ, ft=3e3):
    """Cantilever wall strip in the XZ plane: concrete (ASDConcrete3D,
    crack planes) + two rebar curtains each way, -drillingNL."""
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    for k in range(nz + 1):
        for i in range(nx + 1):
            ops.node(_tag(i, k, nx), i * B / nx, 0.0, k * height / nz)
            if k == 0:
                ops.fix(_tag(i, k, nx), 1, 1, 1, 1, 1, 1)
    conc = ['-fc', 30e3 if ft < 1e5 else 1e9, '-ft', ft, '-rho', rho, '-crackPlanes', 4, 4, 45.0]
    if implex:
        conc.append('-implex')
    ops.nDMaterial('ASDConcrete3D', 1, 30e6, 0.2, *conc)
    ops.nDMaterial('PlateFromPlaneStress', 2, 1, 12.5e6)
    ops.uniaxialMaterial('ASDSteel1D', 3, 200e6, 420e3, 540e3, 0.10)
    ops.nDMaterial('PlateRebar', 4, 3, 0.0)
    ops.nDMaterial('PlateRebar', 5, 3, 90.0)
    ops.section('LayeredShell', 10, 6, 2, 0.04, 4, 0.0008, 5, 0.0008,
                2, 0.1, 4, 0.0008, 2, 0.04)
    e = 1
    for k in range(nz):
        for i in range(nx):
            ops.element('ASDShellQ4', e, _tag(i, k, nx), _tag(i + 1, k, nx),
                        _tag(i + 1, k + 1, nx), _tag(i, k + 1, nx), 10, '-drillingNL')
            e += 1
    if nocache:
        # any parameter reaching the sections switches their cache off
        for j in range(1, e):
            ops.parameter(j, 'element', j, 'wp308')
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
    for target in (0.004, -0.004, 0.008):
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
    top = _build(nx=TNX, nz=TNZ)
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


def test_transient_is_nonlinear():
    """The transient deck cracks the wall (else the threaded test would only
    exercise elastic layers): its peak drift is far from the elastic one."""
    _, rcs, peak = _transient(_build(nx=TNX, nz=TNZ), TNX)
    assert all(rc == 0 for rc in rcs), rcs
    # same deck with concrete that cannot crack or crush
    _, _, peak_el = _transient(_build(nx=TNX, nz=TNZ, ft=1e9), TNX)
    assert abs(peak - peak_el) > 0.1 * peak_el, (peak, peak_el)
