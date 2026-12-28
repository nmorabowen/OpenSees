"""#1651: `responseSpectrumAnalysis -increment -sign both` and the odd part of a mode.

`-increment` leaves and records the state committed + u. With geomTransf PDelta
members its forces less the committed ones hold dP x dDelta / L, quadratic in the
mode and blind to its sign, so that difference is not the mode's force.
`-sign both` records two rows per mode, at +u and then at -u: half their
difference, in any recorder, is the odd part.

The answers do not come from the command under test:
  * a symmetric portal: each column takes half of m Sa, by statics;
  * a 3-D frame: the balance of every joint with lambda M u, and the first-order
    end forces of every column from beam theory
    (12 x 12 stiffness + P0 dDelta / L + dP Delta0 / L).
"""
import os
import subprocess

import numpy as np
import pytest

import test_eleload_refuse_dropped_partial as E
from _testbed import ops

pytestmark = [pytest.mark.zone_a]

G = 9.81
BOTH = ('-increment', '-sign', 'both')


@pytest.fixture(autouse=True)
def _quiet(monkeypatch):
    monkeypatch.setenv('LADRUNO_OPENSEES_QUIET', '1')


def _rsa(Sa, *args, d=1):
    ops.responseSpectrumAnalysis(d, '-Tn', 0.0, 100.0, '-Sa', Sa, Sa, *args)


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


def _recorded(path, recorder, *calls):
    """what `recorder` writes to a text file during `calls`, one row per record"""
    ops.recorder(recorder[0], '-file', str(path), '-precision', 17, *recorder[1:])
    try:
        for call in calls:
            call()
    finally:
        ops.remove('recorders')
    return np.loadtxt(path, ndmin=2)


def _odd(rows):
    return (rows[0::2] - rows[1::2]) / 2


# ------------------------------------------------------------------- 2-D portal
M, L, P = 60.0, 3.5, 600.0
SHEARS = ('Element', '-ele', 1, 2, 'globalForce')


def _portal(transf='PDelta', kind='elasticBeamColumn', H=0.0):
    """one storey, two equal columns, mass M and load P on each of them; one mode"""
    Em, A, Iz = 3.0e7, 0.16, 2.1e-3
    ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 3)
    for i, (x, y) in enumerate(((0.0, 0.0), (6.0, 0.0), (0.0, L), (6.0, L)), start=1):
        ops.node(i, x, y)
    ops.fix(1, 1, 1, 1); ops.fix(2, 1, 1, 1)
    for n in (3, 4):
        ops.mass(n, M, 0.0, 0.0)
    ops.geomTransf(transf, 1); ops.geomTransf('Linear', 2)
    ops.section('Elastic', 1, Em, A, Iz); ops.beamIntegration('Lobatto', 1, 1, 5)
    for e, i, j in ((1, 1, 3), (2, 2, 4)):
        if kind == 'elasticBeamColumn':
            ops.element(kind, e, i, j, A, Em, Iz, 1)
        else:
            ops.element(kind, e, i, j, 1, 1)
    ops.element('elasticBeamColumn', 3, 3, 4, 0.24, Em, 7.0e-3, 2)
    _static([(n, (H, -P, 0.0)) for n in (3, 4)])
    ops.eigen('-fullGenLapack', 1)
    ops.modalProperties('-unorm')


def _committed_forces():
    return np.array([*ops.eleResponse(1, 'globalForce'), *ops.eleResponse(2, 'globalForce')])


@pytest.mark.parametrize('kind', ['elasticBeamColumn', 'dispBeamColumn', 'forceBeamColumn'])
@pytest.mark.parametrize('transf', ['Linear', 'PDelta'])
def test_portal_column_shears_are_half_the_inertia_at_any_amplitude(tmp_path, transf, kind):
    _portal(transf, kind)
    f0 = _committed_forces()
    for i, s in enumerate((1.0, 0.5, 0.01, 20.0)):
        rows = _recorded(tmp_path / f'{i}.out', SHEARS, lambda: _rsa(G * s, '-mode', 1, *BOTH))
        assert rows.shape == (2, 12)
        shear = _odd(rows)[0, [3, 9]] / s                   # top of each column
        np.testing.assert_allclose(shear, M * G, rtol=1e-9)
        one = (rows[0] - f0)[[3, 9]] / s                    # the +u row alone
        if transf == 'Linear':
            np.testing.assert_allclose(one, M * G, rtol=1e-9)
        elif s == 1.0:
            assert abs(one[0] - one[1]) > 0.01 * M * G      # the fault is there: not vacuous


def test_portal_even_part_is_dP_dDelta(tmp_path):
    """the mean of the rows less the committed state is the part that cannot be
    combined: dP dDelta / L, four times as large at twice the amplitude"""
    _portal()
    lam = ops.eigen('-fullGenLapack', 1)[0]
    ops.modalProperties('-unorm')
    f0 = _committed_forces()
    even = {}
    for s in (1.0, 2.0):
        rows = _recorded(tmp_path / f'{s}.out', SHEARS, lambda: _rsa(G * s, '-mode', 1, *BOTH))
        even[s] = (rows.mean(axis=0) - f0)[[3, 9]]
        dP = _odd(rows)[0, [4, 10]]                         # end j, up = tension
        np.testing.assert_allclose(even[s], dP * (G * s / lam) / L, rtol=1e-6)
    np.testing.assert_allclose(even[2.0], 4.0 * even[1.0], rtol=1e-6)


# ------------------------------------------------- the rows, the state, the time
def _shell_wall():
    """default ASDShellQ4: what it records depends on the sequence of updates (#1587)"""
    ops.wipe(); ops.model('basic', '-ndm', 3, '-ndf', 6)
    for k in range(5):
        for i in range(3):
            n = 1 + i + 3 * k
            ops.node(n, 0.5 * i, 0.0, 0.5 * k)
            if k:
                ops.mass(n, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0)
                ops.fix(n, 0, 1, 0, 1, 0, 1)                # in its plane only
            else:
                ops.fix(n, 1, 1, 1, 1, 1, 1)
    ops.section('ElasticMembranePlateSection', 1, 3.0e7, 0.2, 0.2, 0.0)
    for k in range(4):
        for i in range(2):
            a = 1 + i + 3 * k
            ops.element('ASDShellQ4', 1 + i + 2 * k, a, a + 1, a + 4, a + 3, 1, '-pDelta')
    _static([(n, (5.0, 0.0, -100.0, 0.0, 0.0, 0.0)) for n in (13, 14, 15)])
    ops.eigen('-fullGenLapack', 3)
    ops.modalProperties('-unorm')


@pytest.mark.parametrize('revert', [(), ('-revert',)], ids=['', 'revert'])
@pytest.mark.parametrize('build, recorder', [
    (lambda: _portal(H=20.0), SHEARS),
    (lambda: _portal(H=20.0), ('Node', '-time', '-node', 1, 3, '-dof', 1, 2, 3, 'reaction')),
    (_shell_wall, ('Element', '-eleRange', 1, 8, 'stresses')),
    (_shell_wall, ('Element', '-eleRange', 1, 8, 'forces')),
], ids=['frame', 'reaction', 'shell-stresses', 'shell-forces'])
def test_the_two_rows_are_those_of_two_calls(tmp_path, build, recorder, revert):
    """bit for bit: + first, then -, each from the committed state. One model for
    both: a second eigen solve may differ in the last bit"""
    build()
    _rsa(G, '-mode', 1, '-increment', '-revert')             # both start after a revert
    two = _recorded(tmp_path / 'two', recorder,
                    lambda: _rsa(G, '-mode', 1, '-increment', *revert),
                    lambda: _rsa(G, '-mode', 1, '-increment', '-sign', -1, *revert))
    ops.responseSpectrumAnalysis('-revert')
    both = _recorded(tmp_path / 'both', recorder, lambda: _rsa(G, '-mode', 1, *BOTH, *revert))
    assert two.shape[0] == 2 and np.abs(two[0] - two[1]).max() > 0
    np.testing.assert_array_equal(both, two)


def test_all_modes_in_one_call(tmp_path):
    """rows 2k-1 and 2k are mode k at +u and -u"""
    rec = ('Element', '-eleRange', 1, 8, 'forces')
    _shell_wall()
    each = [_recorded(tmp_path / f'{k}', rec, lambda: _rsa(G, '-mode', k, *BOTH)) for k in (1, 2, 3)]
    rows = _recorded(tmp_path / 'all', rec, lambda: _rsa(G, *BOTH))
    assert rows.shape[0] == 6
    np.testing.assert_allclose(rows, np.vstack(each), rtol=1e-12, atol=1e-10 * np.abs(rows).max())


def test_state_left_and_time_stamp(tmp_path):
    """the call leaves the state of its last row, -u; -revert returns to the
    committed one; nothing is committed; both rows carry the committed time"""
    _portal(H=20.0)
    f0, u0 = _committed_forces(), ops.nodeDisp(3)
    ops.loadConst('-time', 7.5)
    rec = ('Node', '-time', '-node', 3, '-dof', 1, 'disp')
    rows = _recorded(tmp_path / 'a', rec, lambda: _rsa(G, '-mode', 1, *BOTH))
    du = rows[0, 1] - u0[0]
    assert du != 0.0
    assert rows[1, 1] - u0[0] == pytest.approx(-du, rel=1e-12)
    assert list(rows[:, 0]) == [7.5, 7.5]
    assert ops.nodeResponse(3, 1, 4) == pytest.approx(-du, rel=1e-12)      # trial - committed
    assert ops.nodeDisp(3) == u0
    _rsa(G, '-mode', 1, *BOTH, '-revert')
    assert ops.nodeResponse(3, 1, 4) == 0.0
    np.testing.assert_allclose(_committed_forces(), f0, rtol=1e-12, atol=1e-9)
    # the last -sign wins, and a plain -increment still leaves +u
    _rsa(G, '-mode', 1, *BOTH, '-sign', 1)
    assert ops.nodeResponse(3, 1, 4) == pytest.approx(du, rel=1e-12)
    _rsa(G, '-mode', 1, '-increment')
    assert ops.nodeResponse(3, 1, 4) == pytest.approx(du, rel=1e-12)


@pytest.mark.parametrize('args', [
    ('-mode', 1, '-sign', 'both'),                            # needs -increment
    ('-mode', 1, '-increment', '-sign', 'Both'),
    ('-mode', 1, '-increment', '-sign', 2),
    ('-mode', 1, '-increment', '-sign'),
    (*BOTH, '-combine', 'SRSS'),
])
def test_refusals(tmp_path, args):
    _portal()
    ops.recorder('Element', '-file', str(tmp_path / 'r'), *SHEARS[1:])
    with pytest.raises(Exception):
        _rsa(G, *args)
    ops.remove('recorders')
    assert not (tmp_path / 'r').read_text().strip()          # refused before any row


def test_a_failed_second_sign_is_an_error_and_reverts(tmp_path, capfd):
    """a finite-strain brick pulled to 2.2 of its height: +u is fine, -u turns it
    inside out. The row of +u is written and has no pair; the call says so,
    returns an error and leaves the committed state"""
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
    # the participation factor has the sign of the mode, so u = +Sa / lambda
    rec = ('Node', '-node', 5, '-dof', 3, 'disp')

    def failing():
        with pytest.raises(Exception):
            _rsa(1.2 * lam, '-mode', 1, *BOTH, d=3)

    rows = _recorded(tmp_path / 'f', rec, failing)
    assert rows.shape == (1, 1) and rows[0, 0] == pytest.approx(1.2, abs=0.01)
    assert 'has no pair' in capfd.readouterr().err
    assert all(ops.nodeResponse(n, 3, 4) == 0.0 for n in (5, 6, 7, 8))
    rows = _recorded(tmp_path / 'g', rec, lambda: _rsa(1e-3 * lam, '-mode', 1, *BOTH, d=3))
    assert _odd(rows)[0, 0] == pytest.approx(1e-3, rel=1e-9)


# -------------------------------------------------------------------- 3-D frame
E3, G3 = 30.0e9, 12.5e9
COL = (0.25, 0.009, 0.0052, 0.0040)                         # A, J, Iy, Iz
BEAM = (0.28, 0.006, 0.0114, 0.0037)
XS, YS, H3, NST, NM = (0.0, 6.0, 11.0), (0.0, 5.0), 3.0, 3, 5
P3 = 1.2e6
NXY = len(XS) * len(YS)
ROT = np.array([[0.0, 0.0, 1.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]])    # columns, vecxz = X


def _frame(lateral=0.0, transf='PDelta'):
    """3 x 2 columns, 3 storeys, unequal bays and masses (the modes twist);
    `lateral`: share of the gravity load pushed in x and y and committed"""
    def tag(i, j, s):
        return 1 + i + len(XS) * j + NXY * s
    ops.wipe(); ops.model('basic', '-ndm', 3, '-ndf', 6)
    ops.geomTransf(transf, 1, 1.0, 0.0, 0.0); ops.geomTransf('Linear', 2, 0.0, 0.0, 1.0)
    cols, e = {}, 0
    for s in range(NST + 1):
        for j, y in enumerate(YS):
            for i, x in enumerate(XS):
                n, m = tag(i, j, s), 5.0e4 * (1.0 + 0.6 * i)
                ops.node(n, x, y, s * H3)
                if s:
                    ops.mass(n, m, m, 0.0, 0.0, 0.0, 0.0)
                else:
                    ops.fix(n, 1, 1, 1, 1, 1, 1)
    for s in range(1, NST + 1):
        for j in range(len(YS)):
            for i in range(len(XS)):
                b = tag(i, j, s)
                ends = [(b - NXY, b, COL, 1)]
                ends += [(b, b + 1, BEAM, 2)] if i + 1 < len(XS) else []
                ends += [(b, b + len(XS), BEAM, 2)] if j + 1 < len(YS) else []
                for p, q, sec, tr in ends:
                    e += 1
                    ops.element('elasticBeamColumn', e, p, q, sec[0], E3, G3, *sec[1:], tr)
                    if tr == 1:
                        cols[e] = (p, q)
    free = [n for n in ops.getNodeTags() if n > NXY]
    _static([(n, (lateral * P3, 0.7 * lateral * P3, -P3, 0.0, 0.0, 0.0)) for n in free])
    lam = np.array(ops.eigen('-fullGenLapack', NM))
    ops.modalProperties('-unorm')
    return cols, free, lam


def _modal(free, lam, Sa, d):
    """u and lambda M u of every mode, by node, from the eigenvectors and masses"""
    m = {n: np.array(ops.nodeMass(n)) for n in free}
    us, fs = [], []
    for k in range(1, NM + 1):
        phi = {n: np.array(ops.nodeEigenvector(n, k)) for n in free}
        gam = sum(m[n][d - 1] * phi[n][d - 1] for n in free) / sum((m[n] * phi[n] ** 2).sum() for n in free)
        us.append({n: phi[n] * gam * Sa / lam[k - 1] for n in free})
        fs.append({n: lam[k - 1] * m[n] * us[-1][n] for n in free})
    return us, fs


def _beam12():
    """12 x 12 Euler-Bernoulli stiffness in local axes"""
    A, J, Iy, Iz = COL
    K = np.zeros((12, 12))
    for i, j, k in ((0, 6, E3 * A / H3), (3, 9, G3 * J / H3)):
        K[np.ix_((i, j), (i, j))] += k * np.array([[1.0, -1.0], [-1.0, 1.0]])
    for dof, EI, sg in (((1, 5, 7, 11), E3 * Iz, 1.0), ((2, 4, 8, 10), E3 * Iy, -1.0)):
        a, b, c = 12 * EI / H3 ** 3, sg * 6 * EI / H3 ** 2, 2 * EI / H3
        K[np.ix_(dof, dof)] += np.array(
            [[a, b, -a, b], [b, 2 * c, -b, c], [-a, -b, a, -b], [b, c, -b, 2 * c]])
    return K


def _first_order(du, v, transf):
    """global end forces of a column for the increment du about the committed v
    (12 values each): K du + P0 dDelta / L + dP Delta0 / L"""
    T = np.kron(np.eye(4), ROT)
    du, v = T @ du, T @ v
    f = _beam12() @ du
    if transf == 'PDelta':
        EA_L = E3 * COL[0] / H3
        for c in (1, 2):
            q = EA_L * ((v[6] - v[0]) * (du[c] - du[c + 6]) + (du[6] - du[0]) * (v[c] - v[c + 6])) / H3
            f[c] += q
            f[c + 6] -= q
    return T.T @ f


@pytest.mark.parametrize('d', [1, 2])
@pytest.mark.parametrize('lateral, transf', [(0.0, 'PDelta'), (0.03, 'PDelta'), (0.03, 'Linear')])
def test_frame_forces_are_linear_in_the_mode(tmp_path, lateral, transf, d):
    """3-D frame over gravity, all modes in one call, forces and reactions from
    text recorders, at three sizes of the spectrum"""
    cols, free, lam = _frame(lateral, transf)
    us, fs = _modal(free, lam, G, d)
    zero = np.zeros(6)
    v = {n: np.array(ops.nodeDisp(n)) for n in ops.getNodeTags()}
    f0 = np.array([ops.eleResponse(e, 'globalForce') for e in cols])
    want = np.array([[_first_order(np.concatenate((u.get(a, zero), u[b])),
                                   np.concatenate((v[a], v[b])), transf)
                      for a, b in cols.values()] for u in us])
    big = np.abs(want).max()
    nodes = list(ops.getNodeTags())
    for s in (1.0, 0.1, 5.0):
        ops.recorder('Node', '-file', str(tmp_path / f'r{s}'), '-precision', 17,
                     '-node', *nodes, '-dof', *range(1, 7), 'reaction')
        rows = _recorded(tmp_path / f'f{s}', ('Element', '-ele', *cols, 'globalForce'),
                         lambda: _rsa(G * s, *BOTH, d=d))
        got = _odd(rows).reshape(NM, len(cols), 12) / s
        assert np.abs(got - want).max() < 1e-8 * big, s
        # the +u row alone: exact with Linear transformations, wrong with PDelta
        one = np.abs((rows[0::2].reshape(got.shape) - f0) / s - want).max() / big
        assert one < 1e-8 if transf == 'Linear' else (s < 1.0 or one > 1e-3), one
        # balance: at a free node the reaction recorder gives the element forces
        # less the loads, which is lambda M u; at the supports it is their sum
        R = _odd(np.loadtxt(tmp_path / f'r{s}', ndmin=2)).reshape(NM, len(nodes), 6) / s
        if lateral and transf == 'PDelta':
            continue           # the tangent, and so eigen, lacks dP x Delta0 (#1621)
        for k in range(NM):
            for q, n in enumerate(nodes):
                if n in fs[k]:
                    assert np.abs(R[k, q] - fs[k][n]).max() < 1e-7 * big, (s, k, n)
            base = sum(R[k, q, :3] for q, n in enumerate(nodes) if n not in fs[k])
            np.testing.assert_allclose(base, -sum(fs[k][n][:3] for n in free), atol=1e-7 * big)


# ------------------------------------------------------------- .ladruno recorder
def test_ladruno_recorder_keeps_both_rows(tmp_path):
    h5py = pytest.importorskip('h5py')
    _portal()
    path = tmp_path / 'r.ladruno'
    ops.recorder('ladruno', str(path), '-E', 'force')
    _rsa(G, '-mode', 1, *BOTH)
    ops.wipe()
    with h5py.File(path, 'r') as h5:
        force = h5['MODEL_STAGE[1]/RESULTS/ON_ELEMENTS/force']
        (table,) = force.values()                            # one class of element
        data = table['DATA'][()][:, [list(table['ID'][:, 0]).index(e) for e in (1, 2)]]
    assert data.shape == (2, 2, 6)
    np.testing.assert_allclose(_odd(data)[0, :, 3], M * G, rtol=1e-9)


# ------------------------------------------------------------------ classic Tcl
@pytest.mark.skipif(E.TCL_EXE is None,
                    reason='classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)')
def test_classic_tcl(tmp_path):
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
recorder Element -file f.txt -precision 17 -ele 1 2 globalForce
set call {{responseSpectrumAnalysis 1 -Tn {{0.0 10.0}} -Sa {{9.81 9.81}} -mode 1}}
{{*}}$call -increment -sign both
set out [open res.txt w]
puts $out "refused [catch {{ {{*}}$call -sign both }}] [catch {{ {{*}}$call -increment -sign two }}]"
{{*}}$call -increment -sign -1
{{*}}$call -increment
close $out
''')
    subprocess.run([str(E.TCL_EXE), 'deck.tcl'], cwd=tmp_path,
                   env=dict(os.environ, LADRUNO_OPENSEES_QUIET='1'),
                   stdin=subprocess.DEVNULL, capture_output=True, timeout=120)
    assert (tmp_path / 'res.txt').read_text().split() == ['refused', '1', '1']
    rows = np.loadtxt(tmp_path / 'f.txt')
    assert rows.shape == (4, 12)                             # nothing recorded by the refused calls
    np.testing.assert_allclose(_odd(rows[:2])[0, [3, 9]], M * G, rtol=1e-9)
    np.testing.assert_allclose(rows[:2], rows[[3, 2]], rtol=1e-12, atol=1e-9)
