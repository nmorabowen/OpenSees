"""#1557 on two ranks of OpenSeesMP: the search for skipped modes is taken together.

The model is the chain of test_eigen_skipped_modes.py, cut in two. ARPACK alone gets its six
lowest modes wrong in most solves. Run with `Ladruno_scripts/build.sh test-mpi`.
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

# One rank builds the whole chain, two ranks half of it each; node 5 is on both, its mass and
# its lateral spring on rank 0 only.
_DECK = """
set pid [getPID]
set np [getNP]
model basic -ndm 2 -ndf 2
uniaxialMaterial Elastic 1 3000.0
set lo [expr {$pid == 0 ? 1 : 6}]
set hi [expr {$pid == 0 && $np == 2 ? 5 : 10}]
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
for {set c 0} {$c < 200} {incr c} {
    foreach nev {5 6 7} {
        set k 0
        foreach a [eigen $nev] {
            set b [lindex {13.403008529845852 118.83735851709719} $k]
            if {$b eq ""} { set b 240.0 }
            if {abs($a-$b) > 1.0e-8*$b} { incr bad }
            incr k
        }
        if {$k != $nev} { incr bad }
    }
}
puts "RANK$pid-DONE bad=$bad END"
"""


@pytest.mark.parametrize("ranks", [1, 2])
def test_no_mode_is_skipped(ranks, tmp_path):
    (tmp_path / "deck.tcl").write_text(_DECK)
    # a rank left waiting shows up as this timeout
    p = subprocess.run([_MPIEXEC, "-n", str(ranks), _MP, "deck.tcl"], cwd=tmp_path, stdin=subprocess.DEVNULL,
                       capture_output=True, text=True, timeout=120)
    out = p.stdout + p.stderr
    done = dict(re.findall(r"RANK(\d)-DONE (.*?) END", out))
    assert done == {str(r): "bad=0" for r in range(ranks)}, out[-3000:]
    assert out.count("ARPACK had skipped") >= 20, out[-3000:]
