"""#1621: a mode's force from `responseSpectrumPerMode` is linear in the mode.

ADR: Ladruno_implementation/214_ladruno_rsa_per_mode_output_adr.md, D11.

The command returned F(c + u) - F(c). With geomTransf PDelta members that holds
the mode's own axial force times the mode's own lean, dP x dDelta: quadratic in
the mode and blind to its sign. It returns the odd part (F(c + u) - F(c - u)) / 2
now, which keeps the first-order terms P0 x dDelta and dP x Delta0.

The answers here do not come from the code under test:
  * a symmetric portal: each column takes half of m Sa, by statics;
  * a static solve of the same model under the mode's inertia forces;
  * a 3-D frame: the first-order end forces written out from beam theory
    (12 x 12 stiffness + P0 dDelta / L + dP Delta0 / L), the first-order free
    body of every column and the balance of every joint.
`-oneSided` is the old quantity. Its bit identity with the old default is the
golden test of tests/test_wp223_rsa_per_mode_linear.py.
"""
import os
import subprocess
from pathlib import Path

import numpy as np
import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

ROOT = Path(__file__).resolve().parent.parent
G = 9.81
SCALES = (1.0, 0.5, 0.01, 20.0)


@pytest.fixture(autouse=True)
def _quiet(monkeypatch):
    monkeypatch.setenv('LADRUNO_OPENSEES_QUIET', '1')


def _run(Sa, *args):
    out = ops.responseSpectrumPerMode('-Tn', 0.0, 100.0, '-Sa', Sa, Sa, *args)
    shape = [int(v) for v in out['shape']]
    return {k: (np.array(v).reshape(shape) if ':' in k or k == 'reactions' else np.array(v))
            for k, v in out.items()}


def _static(pushes):
    """analysis objects + one committed load step, held constant"""
    ops.constraints('Transformation'); ops.numberer('RCM'); ops.system('UmfPack')
    ops.test('NormDispIncr', 1e-13, 50); ops.algorithm('Newton')
    ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1)
    for n, f in pushes:
        ops.load(n, *f)
    ops.integrator('LoadControl', 1.0); ops.analysis('Static')
    assert ops.analyze(1) == 0
    ops.loadConst('-time', 0.0)


# ------------------------------------------------------------------- 2-D portal
M, L, P = 60.0, 3.5, 600.0


def _portal(transf='PDelta', kind='elasticBeamColumn', P=P, H=0.0, nmodes=1):
    """one storey, two equal columns, mass M and load P on each of them"""
    E, A, Iz, k = 3.0e7, 0.16, 2.1e-3, 1.2e7
    ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 3)
    for i, (x, y) in enumerate(((0.0, 0.0), (6.0, 0.0), (0.0, L), (6.0, L)), start=1):
        ops.node(i, x, y)
    ops.fix(1, 1, 1, 1); ops.fix(2, 1, 1, 1)
    for n in (3, 4):
        ops.mass(n, M, 0.0, 0.0)
    ops.geomTransf(transf, 1); ops.geomTransf('Linear', 2)
    ops.section('Elastic', 1, E, A, Iz)
    ops.beamIntegration('Lobatto', 1, 1, 5)
    for e, i, j in ((1, 1, 3), (2, 2, 4)):
        if kind == 'elasticBeamColumn':
            ops.element(kind, e, i, j, A, E, Iz, 1)
        elif kind == 'ElasticTimoshenkoBeam':
            nl = ['-geomNonlinear'] if transf == 'PDelta' else []     # P-Delta is this flag here
            ops.element(kind, e, i, j, E, k, A, Iz, 0.13, 1, *nl)
        else:
            ops.element(kind, e, i, j, 1, 1)
    ops.element('elasticBeamColumn', 3, 3, 4, 0.24, E, 7.0e-3, 2)
    _static([(n, (H, -P, 0.0)) for n in (3, 4)])
    ops.eigen('-fullGenLapack', nmodes)
    ops.modalProperties('-unorm')


PORTAL = ['-dir', 1, '-reactions', '-reactionSet', 'b1', 1,
          '-eleGroup', 'c1', '-ele', 1, '-cut', 3, '-eleGroup', 'c2', '-ele', 2, '-cut', 4,
          '-eleGroup', 'c1base', '-ele', 1, '-cut', 1]


@pytest.mark.parametrize('kind', ['elasticBeamColumn', 'dispBeamColumn', 'forceBeamColumn',
                                  'ElasticTimoshenkoBeam'])
@pytest.mark.parametrize('transf', ['Linear', 'PDelta'])
def test_portal_column_shears_are_half_the_inertia_at_any_amplitude(transf, kind):
    """symmetric, one lateral mode with all the mass: V = M Sa in each column"""
    _portal(transf, kind)
    for f in SCALES:
        out = _run(G * f, *PORTAL)
        for key in ('ele:c1', 'ele:c2'):
            assert out[key][0, 0, 0] / f == pytest.approx(M * G, rel=1e-9), (key, f)
        assert out['reactions'][0, 0, 0] / f == pytest.approx(-2.0 * M * G, rel=1e-9)
        # the column at the support is the reaction there
        np.testing.assert_allclose(out['ele:c1base'], out['reaction:b1'], rtol=1e-12)


@pytest.mark.parametrize('kind', ['elasticBeamColumn', 'dispBeamColumn', 'ElasticTimoshenkoBeam'])
def test_portal_forces_equal_a_static_solve_under_the_inertia_forces(kind):
    """push the preloaded portal with eps x the mode's inertia forces M Sa; the
    push is small, so its own second-order part (~ eps) is below the tolerance"""
    _portal('PDelta', kind)
    out = _run(G, *PORTAL)
    F0 = {e: np.array(ops.eleForce(e)) for e in (1, 2)}
    eps = 1.0e-3
    ops.timeSeries('Linear', 2); ops.pattern('Plain', 2, 2)
    for n in (3, 4):
        ops.load(n, eps * M * G, 0.0, 0.0)
    assert ops.analyze(1) == 0
    for e, key in ((1, 'ele:c1'), (2, 'ele:c2')):
        want = (np.array(ops.eleForce(e)) - F0[e])[3:] / eps
        np.testing.assert_allclose(out[key][0, 0], want, rtol=2e-5)


def test_one_sided_is_the_stock_increment_and_holds_the_quadratic_part():
    """the option keeps the old quantity: what -mode k -increment leaves"""
    _portal()
    F0 = np.array(ops.eleForce(1))
    gap = {}
    for f in (1.0, 0.5):
        one, odd = _run(G * f, *PORTAL, '-oneSided'), _run(G * f, *PORTAL)
        ops.responseSpectrumAnalysis(1, '-Tn', 0.0, 100.0, '-Sa', G * f, G * f,
                                     '-mode', 1, '-increment')
        loop = (np.array(ops.eleForce(1)) - F0)[3:]
        ops.responseSpectrumAnalysis('-revert')
        np.testing.assert_allclose(one['ele:c1'][0, 0], loop, rtol=1e-12)
        gap[f] = one['ele:c1'][0, 0, 0] - odd['ele:c1'][0, 0, 0]
    # dP x dDelta / L of the column, by hand: dP from its axial force, dDelta
    # from the stiffness-free balance u = Sa / w^2
    out = _run(G, *PORTAL)
    lam = (2.0 * np.pi / out['period'][0]) ** 2
    dP = out['ele:c1'][0, 0, 1]                   # axial force of the mode, tension +
    assert gap[1.0] == pytest.approx(dP * (G / lam) / L, rel=1e-6)
    assert gap[1.0] / gap[0.5] == pytest.approx(4.0, rel=1e-6)


@pytest.mark.parametrize('kind', ['elasticBeamColumn', 'dispBeamColumn', 'forceBeamColumn',
                                  'ElasticTimoshenkoBeam'])
def test_linear_accepts_the_pdelta_portal(kind):
    """the odd part scales, so -linear has nothing to refuse; with -oneSided the
    quadratic part is back and the check refuses it"""
    _portal(kind=kind, H=20.0)                            # over a committed lean too
    off = _run(G, *PORTAL)
    on = _run(G, *PORTAL, '-linear', '-linearCheck', 'all')
    assert on['linearCheckError'][0] < 1e-9
    for k in ('reactions', 'ele:c1', 'ele:c2'):
        assert np.array_equal(on[k], off[k]), k           # one direction: the same passes
    with pytest.raises(Exception):
        _run(G, *PORTAL, '-linear', '-oneSided')
    again = _run(G, *PORTAL)                              # the domain was left committed
    for k in off:
        assert np.array_equal(off[k], again[k]), k


# ------------------------------------------- another stiffness each way from c
K0, KH, FY = 1000.0, 50.0, 100.0           # Steel01: elastic, hardening, yield force


def _springs(H, *mats):
    """a mass on zeroLength springs, all between nodes 1 and 2, under a held load
    H; returns the call of one mode with the displacement u"""
    ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 3)
    ops.node(1, 0.0, 0.0); ops.node(2, 0.0, 0.0)
    ops.fix(1, 1, 1, 1); ops.fix(2, 0, 1, 1); ops.mass(2, 10.0, 0.0, 0.0)
    ops.uniaxialMaterial('Steel01', 1, FY, K0, KH / K0)
    ops.uniaxialMaterial('Elastic', 2, K0)
    ops.uniaxialMaterial('ENT', 3, 500.0)
    ops.uniaxialMaterial('InitStrainMaterial', 4, 1, 0.2)       # yielded in tension
    ops.uniaxialMaterial('InitStrainMaterial', 5, 1, -0.2)      # ... in compression
    for e, m in enumerate(mats, start=1):
        ops.element('zeroLength', e, 1, 2, '-mat', m, '-dir', 1)
    _static([(2, (H, 0.0, 0.0))])
    lam = ops.eigen('-fullGenLapack', 1)[0]
    ops.modalProperties('-unorm')
    u = 0.02
    return u, [u * lam, '-dir', 1, '-reactions', '-eleGroup', 's', '-ele',
               *range(1, len(mats) + 1), '-cut', 2]


@pytest.mark.parametrize('H, mats, k', [
    (105.0, (1,), (KH + K0) / 2),           # past yield: loads at KH, unloads at K0
    (-105.0, (1,), (KH + K0) / 2),
    (0.0, (2, 3), K0 + 250.0),              # no-tension spring at zero force
    (0.0, (4, 5), KH + K0),                 # one unloads, one loads: the sum is
], ids=['yielded', 'yielded-', 'no-tension', 'opposite'])   # the same for both signs
def test_linear_refuses_a_kink_at_the_committed_state(H, mats, k):
    """the odd part of a kink scales with the amplitude, but it is the mean of two
    stiffnesses, no response of the member; the default gives it, -linear refuses.
    -oneSided checks the sums only, as before, so the opposite pair passes there"""
    u, call = _springs(H, *mats)
    off = _run(*call)
    assert off['ele:s'][0, 0, 0] == pytest.approx(k * u, rel=1e-9)
    for extra in ([], ['-oneSided']) if mats != (4, 5) else ([],):
        with pytest.raises(Exception):
            _run(*call, '-linear', *extra)
    again = _run(*call)                                   # the domain was left committed
    for key in off:
        assert np.array_equal(off[key], again[key]), key
    loose = _run(*call, '-linear', '-linearTol', 1.0)     # the explicit opt-out
    assert np.array_equal(loose['ele:s'], off['ele:s'])
    # half the difference of the two stiffnesses over the response, by terms
    gap = {(1,): (K0 - KH) / 2, (2, 3): 250.0, (4, 5): K0 - KH}[mats]
    assert loose['linearCheckError'][0] == pytest.approx(gap / k, rel=1e-6)


@pytest.mark.parametrize('kind', ['elasticBeamColumn', 'dispBeamColumn'])
def test_linear_accepts_a_corotational_portal_at_a_small_amplitude(kind):
    """the shortening of the leaning columns is even and has no first-order part to
    be measured against: it must not refuse a response that scales"""
    _portal('Corotational', kind)
    call = [G * 1e-2, '-dir', 1, '-reactions', '-reactionSet', 'b1', 1, '-reactionSet', 'b2', 2,
            '-eleGroup', 'both', '-ele', 1, 2, '-cut', 3, 4]
    assert _run(*call, '-linear')['linearCheckError'][0] < 1e-6
    with pytest.raises(Exception):
        _run(G, *call[1:], '-linear')


@pytest.mark.parametrize('H, ok', [(50.0, True), (105.0, False)])
def test_linear_check_falls_back_to_a_mode_that_moves(H, ok):
    """-linearCheck names the y mode, which -dir 1 does not excite: the x mode is
    checked instead, after the loop over the modes"""
    ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 3)
    ops.node(1, 0.0, 0.0); ops.node(2, 0.0, 0.0)
    ops.fix(1, 1, 1, 1); ops.fix(2, 0, 0, 1); ops.mass(2, 10.0, 10.0, 0.0)
    ops.uniaxialMaterial('Steel01', 1, FY, K0, KH / K0)
    ops.uniaxialMaterial('Elastic', 2, KH / 10)
    ops.element('zeroLength', 1, 1, 2, '-mat', 1, 2, '-dir', 1, 2)
    _static([(2, (H, 0.0, 0.0))])
    ops.eigen('-fullGenLapack', 2)
    ops.modalProperties('-unorm')
    call = [0.5, '-dir', 1, '-reactions', '-linear', '-linearCheck', 1]
    if ok:
        out = _run(*call)
        assert out['gamma'][0] == 0.0 and list(out['linearCheckModes']) == [2]
        assert out['linearCheckError'][0] < 1e-9
    else:
        with pytest.raises(Exception):
            _run(*call)


def test_linear_accepts_a_yielding_spring_held_below_yield():
    u, call = _springs(50.0, 1)
    out = _run(*call, '-linear')
    assert out['ele:s'][0, 0, 0] == pytest.approx(K0 * u, rel=1e-9)
    assert out['linearCheckError'][0] < 1e-9


@pytest.mark.parametrize('H, ok', [(20.0, True), (60.0, False)])
def test_linear_and_a_fiber_column_held_below_and_past_yield(H, ok):
    """cantilever, steel fibers, PDelta, axial load; yields at the base for
    H = (Fy - P/A) S / L = 44.8"""
    b, L3, Pa = 0.2, 3.0, 400.0
    ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 3)
    ops.node(1, 0.0, 0.0); ops.node(2, 0.0, L3); ops.fix(1, 1, 1, 1)
    ops.mass(2, 50.0, 0.0, 0.0)
    ops.uniaxialMaterial('Steel01', 1, 1.1e5, 2.0e8, 0.05)
    ops.section('Fiber', 1); ops.patch('rect', 1, 40, 1, -b / 2, -b / 2, b / 2, b / 2)
    ops.geomTransf('PDelta', 1); ops.beamIntegration('Lobatto', 1, 1, 5)
    ops.element('forceBeamColumn', 1, 1, 2, 1, 1)
    _static([(2, (H, -Pa, 0.0))])
    lam = ops.eigen('-fullGenLapack', 1)[0]
    ops.modalProperties('-unorm')
    call = [1e-3 * lam, '-dir', 1, '-reactions', '-linear']      # u = 1 mm
    if ok:
        assert _run(*call)['linearCheckError'][0] < 1e-6
    else:
        with pytest.raises(Exception):
            _run(*call)


def test_corotational_keeps_only_a_cubic_error():
    """what the odd part does not remove: the error against the small-amplitude
    limit goes with the square of the amplitude (one-sided: with the amplitude)"""
    _portal('Corotational')
    lim = _run(G * 1e-2, *PORTAL)['ele:c1'][0, 0] / 1e-2
    err = [np.abs(_run(G * f, *PORTAL)['ele:c1'][0, 0] / f - lim).max() for f in (4.0, 8.0)]
    one = [np.abs(_run(G * f, *PORTAL, '-oneSided')['ele:c1'][0, 0] / f - lim).max() for f in (4.0, 8.0)]
    assert err[1] / err[0] == pytest.approx(4.0, rel=0.1)
    assert one[1] / one[0] == pytest.approx(2.0, rel=0.1)
    assert err[0] < 0.1 * one[0]


def test_a_failed_second_pass_leaves_the_domain_committed():
    """a finite-strain brick pulled to 2.2 of its height: c + u is fine, c - u
    turns it inside out and its update fails, so the call is refused"""
    ops.wipe(); ops.model('basic', '-ndm', 3, '-ndf', 3)
    cube = ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1))
    for n, x in enumerate(cube, start=1):
        ops.node(n, *map(float, x))
        ops.fix(n, 1, 1, 0 if x[2] else 1)
        if x[2]:
            ops.mass(n, 0.0, 0.0, 250.0)
    ops.nDMaterial('ElasticIsotropic', 1, 1.0e6, 0.2)
    ops.nDMaterial('LogStrain', 2, 1)
    ops.element('LadrunoBrick', 1, *range(1, 9), 2, '-formulation', 'std', '-geom', 'finite')
    for n in (6, 7, 8):
        ops.equalDOF(5, n, 3)
    _static([(n, (0.0, 0.0, -500.0)) for n in (5, 6, 7, 8)])
    lam = ops.eigen('-fullGenLapack', 1)[0]
    ops.modalProperties('-unorm')
    call = ['-dir', 3, '-reactions', '-reactionSet', 'b', 1, 2]
    small = _run(1e-3 * lam, *call)
    _run(1.2 * lam, *call, '-oneSided')                   # u = Sa / lambda = 1.2
    with pytest.raises(Exception):
        _run(1.2 * lam, *call)
    assert all(ops.nodeResponse(n, 3, 4) == 0.0 for n in (5, 6, 7, 8))    # trial = committed
    again = _run(1e-3 * lam, *call)
    for k in small:
        assert np.array_equal(small[k], again[k]), k


# -------------------------------------------------------------------- 3-D frame
E3, G3 = 30.0e9, 12.5e9
COL = (0.25, 0.009, 0.0052, 0.0040)        # A, J, Iy, Iz
XS, YS, H3 = (0.0, 6.0, 11.0), (0.0, 5.0), 3.0
NST, NM = 4, 6
P3 = 1.2e6
NXY = len(XS) * len(YS)


def _tag(i, j, s):
    return 1 + i + len(XS) * j + NXY * s


def _frame(lateral=0.0, transf='PDelta'):
    """3 x 2 columns, 4 storeys, unequal bays and an eccentric mass (torsion);
    `lateral` = share of the gravity load pushed in x and y and committed"""
    ops.wipe(); ops.model('basic', '-ndm', 3, '-ndf', 6)
    for s in range(NST + 1):
        for j, y in enumerate(YS):
            for i, x in enumerate(XS):
                n = _tag(i, j, s)
                ops.node(n, x, y, s * H3)
                if s == 0:
                    ops.fix(n, 1, 1, 1, 1, 1, 1)
                else:
                    m = 5.0e4 * (1.0 + 0.6 * i)
                    ops.mass(n, m, m, 0.0, 0.0, 0.0, 0.0)
    ops.geomTransf(transf, 1, 1.0, 0.0, 0.0)
    ops.geomTransf('Linear', 2, 0.0, 0.0, 1.0)
    A, J, Iy, Iz = COL
    cols, att, e = {}, {}, 0

    def member(a, b, props, tr):
        nonlocal e
        e += 1
        ops.element('elasticBeamColumn', e, a, b, props[0], E3, G3, *props[1:], tr)
        for n in (a, b):
            att.setdefault(n, []).append(e)
        return e

    for s in range(NST):
        for j in range(len(YS)):
            for i in range(len(XS)):
                a, b = _tag(i, j, s), _tag(i, j, s + 1)
                cols[member(a, b, COL, 1)] = (a, b)
    for s in range(1, NST + 1):
        for j in range(len(YS)):
            for i in range(len(XS)):
                if i + 1 < len(XS):
                    member(_tag(i, j, s), _tag(i + 1, j, s), (0.28, 0.006, 0.0114, 0.0037), 2)
                if j + 1 < len(YS):
                    member(_tag(i, j, s), _tag(i, j + 1, s), (0.28, 0.006, 0.0114, 0.0037), 2)
    free = [n for n in ops.getNodeTags() if n > NXY]
    _static([(n, (lateral * P3, 0.7 * lateral * P3, -P3, 0.0, 0.0, 0.0)) for n in free])
    lam = np.array(ops.eigen('-fullGenLapack', NM))
    ops.modalProperties('-unorm')
    return cols, att, free, lam


def _modal_disp(free, lam, Sa, dirs=(1, 2)):
    """u[d][k][node] = phi Gamma Sa / lambda from the eigenvectors and masses"""
    u = {}
    m = {n: np.array(ops.nodeMass(n)) for n in free}
    for k in range(1, NM + 1):
        phi = {n: np.array(ops.nodeEigenvector(n, k)) for n in free}
        gen = sum((m[n] * phi[n] ** 2).sum() for n in free)
        for d in dirs:
            gam = sum(m[n][d - 1] * phi[n][d - 1] for n in free) / gen
            u[d, k] = {n: phi[n] * gam * Sa / lam[k - 1] for n in free}
    return u, m


# column axes for vecxz = X: local x = Z, y = -Y, z = X
ROT = np.array([[0.0, 0.0, 1.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]])


def _beam12():
    """12 x 12 Euler-Bernoulli stiffness in local axes"""
    A, J, Iy, Iz = COL
    K = np.zeros((12, 12))
    for i, j, k in ((0, 6, E3 * A / H3), (3, 9, G3 * J / H3)):
        K[np.ix_((i, j), (i, j))] += k * np.array([[1.0, -1.0], [-1.0, 1.0]])
    for (v1, r1, v2, r2), EI, sg in (((1, 5, 7, 11), E3 * Iz, 1.0), ((2, 4, 8, 10), E3 * Iy, -1.0)):
        a, b = 12 * EI / H3 ** 3, sg * 6 * EI / H3 ** 2
        c, d = 4 * EI / H3, 2 * EI / H3
        K[np.ix_((v1, r1, v2, r2), (v1, r1, v2, r2))] += np.array(
            [[a, b, -a, b], [b, c, -b, d], [-a, -b, a, -b], [b, d, -b, c]])
    return K


def _first_order(ui, uj, vi, vj, lean=True):
    """global end forces of a column for the increment (ui, uj) about the
    committed (vi, vj): K du + P0 dDelta / L + dP Delta0 / L"""
    T = np.kron(np.eye(4), ROT)
    du = T @ np.concatenate((ui, uj))
    v = T @ np.concatenate((vi, vj))
    f = _beam12() @ du
    EA_L = E3 * COL[0] / H3
    P0, dP = EA_L * (v[6] - v[0]), EA_L * (du[6] - du[0])
    for c in (1, 2):
        q = (P0 * (du[c] - du[c + 6]) + (dP * (v[c] - v[c + 6]) if lean else 0.0)) / H3
        f[c] += q
        f[c + 6] -= q
    return T.T @ f


def _col_args(cols):
    args = []
    for e, (a, b) in cols.items():
        args += ['-eleGroup', f'{e}i', '-ele', e, '-cut', a, '-eleGroup', f'{e}j', '-ele', e, '-cut', b]
    return args


def _worst(got, want):
    """largest error over the largest value, forces and moments apart"""
    return max(np.abs(got[..., s] - want[..., s]).max() / np.abs(want[..., s]).max()
               for s in (slice(0, 3), slice(3, 6)))


def _hand(cols, u, lean=True):
    zero = np.zeros(6)
    v = {n: np.array(ops.nodeDisp(n)) for n in ops.getNodeTags()}
    f = np.zeros((len(cols), 2, NM, 12))
    for q, (a, b) in enumerate(cols.values()):
        for di, d in enumerate((1, 2)):
            for k in range(1, NM + 1):
                f[q, di, k - 1] = _first_order(u[d, k].get(a, zero), u[d, k][b], v[a], v[b], lean)
    return f


def _cols_of(out, cols):
    return np.array([np.concatenate((out[f'ele:{e}i'], out[f'ele:{e}j']), axis=2) for e in cols])


@pytest.mark.parametrize('lateral', [0.0, 0.03])
def test_frame_column_forces_are_the_first_order_forces(lateral):
    """against beam theory by hand, at every amplitude; with a committed lean the
    dP x Delta0 term has to be there"""
    cols, _, free, lam = _frame(lateral)
    u, _ = _modal_disp(free, lam, G)
    want = _hand(cols, u)
    args = ['-dir', 1, 2, *_col_args(cols)]
    for f in SCALES:
        got = _cols_of(_run(G * f, *args), cols) / f
        assert _worst(got[..., :6], want[..., :6]) < 1e-8, f
        assert _worst(got[..., 6:], want[..., 6:]) < 1e-8, f
    if lateral:
        assert _worst(_hand(cols, u, lean=False)[..., :6], want[..., :6]) > 1e-3   # not vacuous
    one = _cols_of(_run(G, *args, '-oneSided'), cols)
    assert _worst(one[..., :6], want[..., :6]) > 1e-3                        # nor is the fix
    on = _cols_of(_run(G, *args, '-linear', '-linearCheck', 'all'), cols)
    assert _worst(on[..., :6], want[..., :6]) < 1e-8


def test_frame_equilibrium_of_every_column_joint_and_support():
    """statics only, no stiffness: per mode and direction, to first order"""
    cols, att, free, lam = _frame()
    u, m = _modal_disp(free, lam, G)
    args = ['-dir', 1, 2, '-reactions', *_col_args(cols)]
    for n in range(1, NXY + 1):
        args += ['-reactionSet', f'n{n}', n]
    for n in free:
        args += ['-eleGroup', f'joint{n}', '-ele', *att[n], '-cut', n]
    F0 = {e: np.array(ops.eleForce(e)) for e in cols}
    v = {n: np.array(ops.nodeDisp(n)) for n in ops.getNodeTags()}
    out = _run(G, *args)
    zero = np.zeros(6)
    fmax = np.abs(out['reactions'][..., :3]).max()
    for di, d in enumerate((1, 2)):
        for k in range(1, NM + 1):
            uk = u[d, k]
            for e, (a, b) in cols.items():
                fi, fj = out[f'ele:{e}i'][di, k - 1], out[f'ele:{e}j'][di, k - 1]
                assert np.abs(fi[:3] + fj[:3]).max() < 1e-9 * fmax
                # moments about end i, horizontal axes: the end force at height
                # H3, and the axial force on the lean, first order in the mode
                d0, du = v[b] - v[a], uk[b] - uk.get(a, zero)
                Mx = fi[3] + fj[3] - H3 * fj[1] + du[1] * F0[e][8] + d0[1] * fj[2]
                My = fi[4] + fj[4] + H3 * fj[0] - du[0] * F0[e][8] - d0[0] * fj[2]
                assert max(abs(Mx), abs(My)) < 1e-8 * fmax * H3, (d, k, e)
                if a <= NXY:
                    np.testing.assert_allclose(fi, out[f'reaction:n{a}'][di, k - 1],
                                               rtol=1e-12, atol=1e-12 * fmax)
            for n in free:                          # K u = lambda M u at the joint
                f = out[f'ele:joint{n}'][di, k - 1]
                assert np.abs(f - lam[k - 1] * m[n] * uk[n]).max() < 1e-7 * fmax, (d, k, n)


# ------------------------------------------------------------------ classic Tcl
def test_classic_tcl(tmp_path):
    exe = ROOT / 'dist' / 'bin' / ('OpenSees.exe' if os.name == 'nt' else 'OpenSees')
    if not exe.exists():
        pytest.skip('dist/bin/OpenSees not built')
    (tmp_path / 'deck.tcl').write_text(f'''
model basic -ndm 2 -ndf 3
node 1 0 0; node 2 6 0; node 3 0 {L}; node 4 6 {L}
fix 1 1 1 1; fix 2 1 1 1
mass 3 {M} 0 0; mass 4 {M} 0 0
geomTransf PDelta 1; geomTransf Linear 2
element elasticBeamColumn 1 1 3 0.16 3e7 2.1e-3 1
element elasticBeamColumn 2 2 4 0.16 3e7 2.1e-3 1
element elasticBeamColumn 3 3 4 0.24 3e7 7e-3 2
timeSeries Linear 1
pattern Plain 1 1 {{ load 3 0 -{P} 0; load 4 0 -{P} 0 }}
constraints Transformation; numberer RCM; system UmfPack
test NormDispIncr 1e-13 50; algorithm Newton; integrator LoadControl 1.0; analysis Static
analyze 1; loadConst -time 0.0
eigen -fullGenLapack 1; modalProperties -unorm
set out [open res.txt w]
proc shears {{Sa args}} {{
  set r [responseSpectrumPerMode -Tn {{0.0 10.0}} -Sa [list $Sa $Sa] -dir 1 -eleGroup c1 -ele 1 -cut 3 -eleGroup c2 -ele 2 -cut 4 -inertia a_name_over_sixteen_characters 3 4 {{*}}$args]
  lappend ::keys [dict keys $r]
  return "[lindex [dict get $r ele:c1] 0] [lindex [dict get $r ele:c2] 0]"
}}
puts $out [shears 9.81]
puts $out [shears 0.0981]
for {{set i 0}} {{$i < 12}} {{incr i}} {{ shears 9.81 }}
puts $out [llength [lsort -unique $keys]]
flush $out
puts $out [shears 9.81 -oneSided]
wipe
model basic -ndm 2 -ndf 3
node 1 0 0; node 2 0 0; fix 1 1 1 1; fix 2 0 1 1; mass 2 10 0 0
uniaxialMaterial Steel01 1 {FY} {K0} {KH / K0}
element zeroLength 1 1 2 -mat 1 -dir 1
timeSeries Linear 1
pattern Plain 1 1 {{ load 2 105 0 0 }}
constraints Transformation; numberer RCM; system UmfPack
test NormDispIncr 1e-13 50; algorithm Newton; integrator LoadControl 1.0; analysis Static
analyze 1; loadConst -time 0.0
set Sa [expr 0.02*[eigen -fullGenLapack 1]]; modalProperties -unorm
set call [list responseSpectrumPerMode -Tn {{0.0 10.0}} -Sa [list $Sa $Sa] -dir 1 -reactions]
puts $out "[lindex [dict get [{{*}}$call] reactions] 0] [catch {{ {{*}}$call -linear }}]"
close $out
''')
    env = dict(os.environ, LADRUNO_OPENSEES_QUIET='1')
    subprocess.run([str(exe), 'deck.tcl'], cwd=tmp_path, env=env,
                   stdin=subprocess.DEVNULL, capture_output=True, timeout=120)
    rows = [np.array(x.split(), float) for x in (tmp_path / 'res.txt').read_text().splitlines()]
    np.testing.assert_allclose(rows[0], M * G, rtol=1e-9)
    np.testing.assert_allclose(rows[1], M * G * 0.01, rtol=1e-9)
    assert rows[2] == 1, 'the key order of the dict changes between calls'
    assert abs(rows[3][0] - rows[3][1]) > 5.0            # the old split between the columns
    # a spring held past yield: the mean of its two stiffnesses, and -linear refuses
    np.testing.assert_allclose(rows[4], [-0.02 * (K0 + KH) / 2, 1.0], rtol=1e-9)
