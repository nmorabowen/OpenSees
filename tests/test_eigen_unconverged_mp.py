"""#1555 on two OpenSeesMP ranks: the retry and the failure of `eigen` are taken by all of them.

With `system Mumps` the ranks run ARPACK in lockstep (M*v is merged and every request is
compared), so a rank that retried or gave up alone would leave the other one waiting. The
serial behaviour is in test_eigen_unconverged.py. Run with `Ladruno_scripts/build.sh test-mpi`.
"""
import os
import re
import subprocess
import sys

import pytest

_MP = os.environ.get("LADRUNO_MP_EXE", "")
_MPIEXEC = os.environ.get("LADRUNO_MPIEXEC", "")

# ci-coverage: local-only needs the Linux MPI build, which PR CI does not make; run by build.sh test-mpi
pytestmark = [
    pytest.mark.zone_a,
    pytest.mark.skipif(sys.platform == "win32" or not (os.path.isfile(_MP) and os.path.isfile(_MPIEXEC)),
                       reason="needs the Linux MPI build (build.sh test-mpi)"),
]

# The chain of test_eigen_repeat.py cut in two: node 5 is on both ranks, its mass and its
# lateral spring on rank 0 only.
_RETRY = """
set pid [getPID]
model basic -ndm 2 -ndf 2
uniaxialMaterial Elastic 1 3000.0
set lo [expr {$pid == 0 ? 1 : 6}]
set hi [expr {$pid == 0 ? 5 : 10}]
node [expr $lo-1] [expr 10.0*($lo-1)] 0.0
if {$pid == 0} { fix 0 1 1 }
for {set i $lo} {$i <= $hi} {incr i} {
    node $i [expr 10.0*$i] 0.0
    mass $i 5.0 5.0
    element Truss $i [expr $i-1] $i 10.0 1
    node [expr 100+$i] [expr 10.0*$i] 10.0
    fix [expr 100+$i] 1 1
    element Truss [expr 100+$i] [expr 100+$i] $i 4.0 1
}
constraints Transformation
numberer ParallelPlain
system Mumps
set bad 0
for {set c 0} {$c < 600} {incr c} {
    set lam [eigen 3]
    foreach a $lam b {13.403008529845852 118.83735851709719 240.0} {
        if {$a eq "" || abs($a-$b) > 1.0e-8*$b} { incr bad }
    }
}
puts "RANK$pid-DONE bad=$bad END"
"""

_FAIL = """
set pid [getPID]
model basic -ndm 1 -ndf 1
uniaxialMaterial Elastic 1 3000.0
set lo [expr {$pid == 0 ? 1 : 101}]
set hi [expr {$pid == 0 ? 100 : 200}]
node [expr $lo-1] [expr 10.0*($lo-1)]
if {$pid == 0} { fix 0 1 }
for {set i $lo} {$i <= $hi} {incr i} {
    node $i [expr 10.0*$i]
    mass $i 5.0
    element Truss $i [expr $i-1] $i 10.0 1
}
constraints Transformation
numberer ParallelPlain
system Mumps
set first [llength [eigen 3]]
set failed [catch {eigen -findLargest 3}]
set stale [catch {nodeEigenvector $hi 1 1}]
set last [llength [eigen 3]]
puts "RANK$pid-DONE first=$first failed=$failed stale=$stale last=$last END"
"""


def _two_ranks(deck, cwd):
    (cwd / "deck.tcl").write_text(deck)
    # a rank left waiting shows up as this timeout
    p = subprocess.run([_MPIEXEC, "-n", "2", _MP, "deck.tcl"], cwd=cwd, stdin=subprocess.DEVNULL,
                       capture_output=True, text=True, timeout=120)
    out = p.stdout + p.stderr
    done = dict(re.findall(r"RANK(\d)-DONE (.*?) END", out))
    assert sorted(done) == ["0", "1"], out[-3000:]
    return done, out


def test_two_ranks_retry_together(tmp_path):
    done, out = _two_ranks(_RETRY, tmp_path)
    assert done == {"0": "bad=0", "1": "bad=0"}, out[-3000:]
    # without this the case would pass by never meeting an unconverged solve
    assert "of 3 modes converged with" in out, out[-3000:]


def test_two_ranks_fail_together(tmp_path):
    done, out = _two_ranks(_FAIL, tmp_path)
    want = "first=3 failed=1 stale=1 last=3"
    assert done == {"0": want, "1": want}, out[-3000:]
