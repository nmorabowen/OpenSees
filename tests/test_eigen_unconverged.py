"""`eigen` (default solver, ARPACK) never returns a mode ARPACK did not compute (#1555).

ARPACK can stop with fewer converged modes than requested. The solver printed a line,
returned success and left the missing values as whatever the memory held (0, a denormal,
a negative number). Now it tries again and, if modes are still missing, `eigen` fails and
no mode of that or of an earlier `eigen` can be read.

Two models, both on the public commands:
  * `_chain_2d`, the model of test_eigen_repeat.py. Its third mode is 10-fold (240), and
    about 1 solve in 100 stops with 2 of 3 modes. ARPACK's start vectors are a fixed
    sequence per process, so each case runs in a fresh process and is reproducible.
  * `_chain_1d` with `-findLargest`, which does not converge from any start vector.
"""
import os
import subprocess
import sys

import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

_HERE = os.path.dirname(os.path.abspath(__file__))


def _chain_2d():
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


def _chain_1d(n, first_mass=1):
    ops.wipe()
    ops.model('basic', '-ndm', 1, '-ndf', 1)
    ops.uniaxialMaterial('Elastic', 1, 3000.0)
    ops.node(0, 0.0)
    ops.fix(0, 1)
    for i in range(1, n + 1):
        ops.node(i, 10.0 * i)
        if i >= first_mass:
            ops.mass(i, 5.0)
        ops.element('Truss', i, i - 1, i, 10.0, 1)


def _lowest(nev):
    _chain_2d()
    return ops.eigen('-fullGenLapack', nev)


def _case_retry():
    """3000 solves, compared with LAPACK: values, order and eigenvectors."""
    ref = _lowest(3)
    _chain_2d()
    for call in range(3000):
        lam = ops.eigen(3)
        assert len(lam) == 3, (call, lam)
        for a, b in zip(lam, ref):
            assert abs(a - b) <= 1.0e-8 * b, (call, lam, ref)
        # K phi = lam M phi at a free node: x is the chain, y is 1200 = 240*5
        for m in range(3):
            u = [0.0] + [ops.nodeEigenvector(i, m + 1, 1) for i in range(1, 11)]
            w = [ops.nodeEigenvector(i, m + 1, 2) for i in range(1, 11)]
            big = max(map(abs, u + w))
            assert big > 0.0, (call, m)
            for i in range(1, 11):
                right = u[i + 1] if i < 10 else u[i]
                r = 3000.0 * (2.0 * u[i] - u[i - 1] - right) - lam[m] * 5.0 * u[i]
                assert abs(r) <= 1.0e-6 * 3000.0 * big, (call, m, i, r)
                assert abs(1200.0 - lam[m] * 5.0) * abs(w[i - 1]) <= 1.0e-6 * 1200.0 * big


def _refused(command, *args):
    try:
        value = command(*args)
    except Exception:
        return
    raise AssertionError(f'{command.__name__}{args} gave {value!r}')


def _case_fail():
    """A solve that cannot converge fails, and takes the earlier modes with it."""
    _chain_1d(200)
    good = ops.eigen(3)
    ops.modalProperties()
    assert ops.nodeEigenvector(200, 1, 1) != 0.0
    _refused(ops.eigen, '-findLargest', 3)
    for mode in (1, 2, 3):
        _refused(ops.nodeEigenvector, 200, mode, 1)
    _refused(ops.modalProperties)
    _refused(ops.modalDamping, 0.02)
    # and the solver is usable again
    again = ops.eigen(3)
    assert all(abs(a - b) <= 1.0e-9 * b for a, b in zip(again, good)), (again, good)
    ops.modalProperties()
    assert ops.nodeEigenvector(200, 1, 1) != 0.0


def _case_first_eigen_fails():
    """Nothing was ever computed: an error, not the end of the process."""
    _chain_1d(200)
    _refused(ops.eigen, '-findLargest', 3)
    _refused(ops.nodeEigenvector, 200, 1, 1)
    _refused(ops.modalProperties)


def _case_error_then_same_size():
    """An ARPACK error used to free arrays that the next eigen then used."""
    _chain_1d(20, first_mass=18)          # 3 masses: ncv = 4 cannot be built
    _refused(ops.eigen, 2)
    for i in range(1, 18):
        ops.mass(i, 5.0)
    lam = ops.eigen(2)
    ref = ops.eigen('-fullGenLapack', 2)
    assert all(abs(a - b) <= 1.0e-8 * b for a, b in zip(lam, ref)), (lam, ref)


def _case_model_grows():
    """More equations, same number of modes: the work arrays must follow."""
    _chain_1d(5)
    ops.constraints('Plain')
    ops.numberer('RCM')
    ops.system('BandGen')
    ops.test('NormDispIncr', 1.0e-8, 10)
    ops.algorithm('Newton')
    ops.integrator('Newmark', 0.5, 0.25)
    ops.analysis('Transient')
    ops.eigen(2)
    for i in range(6, 2001):
        ops.node(i, 10.0 * i)
        ops.mass(i, 5.0)
        ops.element('Truss', i, i - 1, i, 10.0, 1)
    lam = ops.eigen(2)
    from math import pi, sin
    ref = [2400.0 * sin((2 * k - 1) * pi / 8002.0) ** 2 for k in (1, 2)]
    assert all(abs(a - b) <= 1.0e-6 * b for a, b in zip(lam, ref)), (lam, ref)


def _run(case):
    code = f'import test_eigen_unconverged as t; t._case_{case}(); print("CASE-OK")'
    env = dict(os.environ)
    env['PYTHONPATH'] = os.pathsep.join([_HERE] + [p for p in sys.path if p])
    p = subprocess.run([sys.executable, '-c', code], cwd=_HERE, env=env, timeout=300,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    out = p.stdout.decode('utf-8', 'replace')
    assert p.returncode == 0 and 'CASE-OK' in out, out[-3000:]
    return out


def test_missing_modes_are_computed_again():
    out = _run('retry')
    # without this the case would pass by never meeting an unconverged solve
    assert out.count('2 of 3 modes converged') >= 5, out[-3000:]


def test_unconverged_eigen_fails_and_leaves_no_modes():
    out = _run('fail')
    assert 'of the 3 requested modes converged after' in out, out[-3000:]


@pytest.mark.parametrize('case', ['first_eigen_fails', 'error_then_same_size', 'model_grows'])
def test_solver_state(case):
    _run(case)


_TCL = """
model basic -ndm 1 -ndf 1
uniaxialMaterial Elastic 1 3000.0
node 0 0.0
fix 0 1
for {set i 1} {$i <= 200} {incr i} {
    node $i [expr 10.0*$i]
    mass $i 5.0
    element Truss $i [expr $i-1] $i 10.0 1
}
if {[llength [eigen 3]] != 3} { puts "BAD first"; exit 1 }
if {![catch {eigen -findLargest 3} r]} { puts "BAD eigen returned '$r'"; exit 1 }
if {![catch {nodeEigenvector 200 1 1} r]} { puts "BAD stale mode '$r'"; exit 1 }
if {![catch {modalProperties} r]} { puts "BAD modalProperties"; exit 1 }
if {[llength [eigen 3]] != 3} { puts "BAD last"; exit 1 }
puts "CASE-OK"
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


def test_tcl_eigen_reports_the_failure(tmp_path):
    exe = _tcl_exe()
    if exe is None:
        pytest.skip('OpenSees (Tcl) not found')
    deck = tmp_path / 'deck.tcl'
    deck.write_text(_TCL)
    p = subprocess.run([exe, str(deck)], cwd=str(tmp_path), timeout=300,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    out = p.stdout.decode('utf-8', 'replace')
    assert p.returncode == 0 and 'CASE-OK' in out, out[-3000:]
