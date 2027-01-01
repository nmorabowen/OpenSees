"""`eigen` (default solver, ARPACK) does not skip a copy of a repeated mode (#1557).

ARPACK can report full convergence and still have skipped a copy of a repeated mode, with the
next higher one in its place: one sway mode of a symmetric building, for instance. `eigen` now
searches what is left beside the modes found and puts a skipped one in. `-noSkipCheck` leaves
the search out.

ARPACK's start vectors are a fixed sequence per process, so each case runs in a fresh process.
Each one also counts the skips that were repaired: without them it would prove nothing.
"""
import hashlib
import os
import re
import subprocess
import sys

import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

_HERE = os.path.dirname(os.path.abspath(__file__))


def _chain():
    """20 DOFs; 240 is 10-fold (modes 3 to 12)."""
    ops.wipe()
    ops.model('basic', '-ndm', 2, '-ndf', 2)
    ops.uniaxialMaterial('Elastic', 1, 3000.0)
    ops.node(0, 0.0, 0.0)
    ops.fix(0, 1, 1)
    for i in range(1, 11):
        ops.node(i, 10.0 * i, 0.0)
        ops.mass(i, 5.0, 5.0)
        ops.element('Truss', i, i - 1, i, 10.0, 1)
        ops.node(100 + i, 10.0 * i, 10.0)
        ops.fix(100 + i, 1, 1)
        ops.element('Truss', 100 + i, 100 + i, i, 4.0, 1)


_E, _G, _B = 2.5e7, 1.0e7, 0.5
_A, _J, _I = _B * _B, 0.141 * _B ** 4, _B ** 4 / 12.0


def _tower(floors, bays):
    """Square plan, square members: the X and Y sway modes are exact pairs."""
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    ops.geomTransf('Linear', 1, 1.0, 0.0, 0.0)
    ops.geomTransf('Linear', 2, 0.0, 0.0, 1.0)
    n = bays + 1

    def tag(k, i, j):
        return 1 + k * 100 + i * 10 + j

    for k in range(floors + 1):
        for i in range(n):
            for j in range(n):
                ops.node(tag(k, i, j), 6.0 * i, 6.0 * j, 3.0 * k)
                if k == 0:
                    ops.fix(tag(k, i, j), 1, 1, 1, 1, 1, 1)
                else:
                    ops.mass(tag(k, i, j), 20.0, 20.0, 20.0, 1.0, 1.0, 1.0)
    e = 0
    for k in range(1, floors + 1):
        for i in range(n):
            for j in range(n):
                ends = [(tag(k - 1, i, j), tag(k, i, j), 1)]
                if i < bays:
                    ends.append((tag(k, i, j), tag(k, i + 1, j), 2))
                if j < bays:
                    ends.append((tag(k, i, j), tag(k, i, j + 1), 2))
                for a, b, transf in ends:
                    e += 1
                    ops.element('elasticBeamColumn', e, a, b, _A, _E, _G, _J, _I, _I, transf)


def _columns(count=12, height=6):
    """Identical free-standing square columns: each bending mode is 24-fold."""
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    ops.geomTransf('Linear', 1, 1.0, 0.0, 0.0)
    e = 0
    for c in range(count):
        for k in range(height + 1):
            t = 1 + 100 * c + k
            ops.node(t, 5.0 * c, 0.0, 1.0 * k)
            if k == 0:
                ops.fix(t, 1, 1, 1, 1, 1, 1)
            else:
                ops.mass(t, 2.0, 2.0, 2.0, 0.1, 0.1, 0.1)
                e += 1
                ops.element('elasticBeamColumn', e, t - 1, t, _A, _E, _G, _J, _I, _I, 1)


def _vectors(nev):
    """Mode shapes scaled by sqrt(mass): orthonormal rows."""
    tags = [t for t in ops.getNodeTags() if any(ops.nodeMass(t))]
    out = []
    for m in range(1, nev + 1):
        row = []
        for t in tags:
            row += [p * q ** 0.5 for p, q in zip(ops.nodeEigenvector(t, m), ops.nodeMass(t))]
        out.append(row)
    return out


def _check(nev, calls):
    ref = ops.eigen('-fullGenLapack', nev)
    for call in range(calls):
        lam = ops.eigen(nev)
        assert len(lam) == nev
        for a, b in zip(lam, ref):
            assert abs(a - b) <= 1.0e-8 * b, (nev, call, lam, ref)
        if call < 30:
            phi = _vectors(nev)
            for i in range(nev):
                for j in range(i + 1):
                    dot = sum(p * q for p, q in zip(phi[i], phi[j]))
                    assert abs(dot - (i == j)) < 1.0e-10, (nev, call, i, j, dot)


def _case_chain():
    _chain()
    for nev in (5, 6, 7):
        _check(nev, 200)


def _case_small_tower():
    _tower(2, 1)
    for nev in (7, 11):
        _check(nev, 800)


def _case_tower():
    _tower(4, 3)
    _check(10, 300)


def _case_columns():
    _columns()
    _check(10, 150)
    _check(30, 60)


def _case_nothing_left():
    """All the modes that ARPACK can give, few masses, and one mode."""
    for masses, nevs in ((range(1, 21), (1, 18, 19)), ((5, 10, 15, 20), (1, 2)), ((20, 19, 18), (1,))):
        ops.wipe()
        ops.model('basic', '-ndm', 1, '-ndf', 1)
        ops.uniaxialMaterial('Elastic', 1, 3000.0)
        ops.node(0, 0.0)
        ops.fix(0, 1)
        for i in range(1, 21):
            ops.node(i, 10.0 * i)
            if i in masses:
                ops.mass(i, 5.0)
            ops.element('Truss', i, i - 1, i, 10.0, 1)
        for nev in nevs:
            ref = ops.eigen('-fullGenLapack', nev)
            lam = ops.eigen(nev)
            assert all(abs(a - b) <= 1.0e-8 * b for a, b in zip(lam, ref)), (masses, nev, lam, ref)


def _bits(*option):
    """No mode is skipped here; nev 3 goes through some retries of #1555."""
    _chain()
    h = hashlib.sha1()
    for nev in (3, 4):
        for _ in range(300):
            h.update(repr(ops.eigen(*option, nev)).encode())
            h.update(repr([ops.nodeEigenvector(i, m) for i in range(1, 11)
                           for m in range(1, nev + 1)]).encode())
    print('BITS', h.hexdigest())


def _case_bits_on():
    _bits()


def _case_bits_off():
    _bits('-noSkipCheck')


def _case_off():
    """The option gives what ARPACK gives: here mostly not the lowest modes."""
    _chain()
    ref = ops.eigen('-fullGenLapack', 6)
    wrong = sum(any(abs(a - b) > 1.0e-6 * b for a, b in zip(ops.eigen('-noSkipCheck', 6), ref))
                for _ in range(100))
    assert wrong > 0
    _check(6, 20)     # the option holds for its own call only


def _run(case):
    code = f'import test_eigen_skipped_modes as t; t._case_{case}(); print("CASE-OK")'
    env = dict(os.environ)
    env['PYTHONPATH'] = os.pathsep.join([_HERE] + [p for p in sys.path if p])
    p = subprocess.run([sys.executable, '-c', code], cwd=_HERE, env=env, timeout=300,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    out = p.stdout.decode('utf-8', 'replace')
    assert p.returncode == 0 and 'CASE-OK' in out, out[-3000:]
    return out


@pytest.mark.parametrize('case, repaired', [('chain', 100), ('small_tower', 20), ('tower', 1), ('columns', 5)])
def test_no_mode_is_skipped(case, repaired):
    out = _run(case)
    assert out.count('ARPACK had skipped') >= repaired, out[-3000:]


def test_nothing_left_to_find():
    assert 'ARPACK had skipped' not in _run('nothing_left')


def test_same_bits_when_nothing_was_skipped():
    on, off = _run('bits_on'), _run('bits_off')
    assert 'ARPACK had skipped' not in on
    assert re.search(r'BITS (\w+)', on).group(1) == re.search(r'BITS (\w+)', off).group(1)


def test_option_turns_the_search_off():
    _run('off')


_TCL = """
model basic -ndm 2 -ndf 2
uniaxialMaterial Elastic 1 3000.0
node 0 0.0 0.0
fix 0 1 1
for {set i 1} {$i <= 10} {incr i} {
    node $i [expr 10.0*$i] 0.0
    mass $i 5.0 5.0
    element Truss $i [expr $i-1] $i 10.0 1
    node [expr 100+$i] [expr 10.0*$i] 10.0
    fix [expr 100+$i] 1 1
    element Truss [expr 100+$i] [expr 100+$i] $i 4.0 1
}
proc wrong {args} {
    set n 0
    for {set c 0} {$c < 100} {incr c} {
        if {abs([lindex [eigen {*}$args 6] 5] - 240.0) > 1.0e-6} { incr n }
    }
    return $n
}
set on [wrong]
set off [wrong -noSkipCheck]
puts "CASE on=$on off=[expr {$off > 0}]"
"""


def _tcl_exe():
    root = os.path.dirname(_HERE)
    exe = '.exe' if os.name == 'nt' else ''
    for p in (os.environ.get('LADRUNO_SERIAL_EXE', ''), os.environ.get('LADRUNO_TCL_EXE', ''),
              os.path.join(root, 'build', 'Release', 'OpenSees' + exe),
              os.path.join(root, 'build', 'build', 'Release', 'OpenSees' + exe),
              os.path.join(root, 'dist', 'bin', 'OpenSees' + exe)):
        if p and os.path.isfile(p):
            return p
    return None


def test_tcl(tmp_path):
    exe = _tcl_exe()
    if exe is None:
        pytest.skip('OpenSees (Tcl) not found')
    (tmp_path / 'deck.tcl').write_text(_TCL)
    p = subprocess.run([exe, 'deck.tcl'], cwd=str(tmp_path), timeout=300,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    out = p.stdout.decode('utf-8', 'replace')
    assert 'CASE on=0 off=1' in out, out[-3000:]
