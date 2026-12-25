"""#1550: OpenSeesMP, OpenSeesSP and openseesmp started without a launcher run as one rank.

The bundled Intel MPI defaults to the shm:ofi fabric and finds libfabric only through variables that
ladruno-mpiexec sets, so a direct start crashed in MPI_Init. MPI_MachineBroker now asks for shared
memory only, for that MPI_Init, when no launcher started the process.

Linux only: the Windows build has no wrappers and takes its MPI from the machine. Run with
`Ladruno_scripts/build.sh test-mpi`.
"""
import os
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

_EXES = ("OpenSeesMP", "OpenSeesSP")
# What a launcher or ladruno-mpiexec would set: a direct start must not need any of it.
_MPI_PREFIXES = ("I_MPI_", "FI_", "PMI", "HYDRA_", "MPIR_")

# A free truss: one Mumps solve, so the one rank does more than start.
_DECK = """
puts "NP [getNP] PID [getPID]"
model basic -ndm 1 -ndf 1
node 1 0.0
node 2 1.0
fix 1 1
uniaxialMaterial Elastic 1 100.0
element truss 1 1 2 2.0 1
timeSeries Linear 1
pattern Plain 1 1 { load 2 10.0 }
system Mumps
numberer RCM
constraints Plain
integrator LoadControl 1.0
algorithm Linear
analysis Static
puts "OK [analyze 1]"
puts "DISP [format %.6f [nodeDisp 2 1]]"
"""


def _env(**extra):
    env = {k: v for k, v in os.environ.items() if not k.startswith(_MPI_PREFIXES)}
    env.pop("LD_LIBRARY_PATH", None)
    env.update(extra)
    return env


def _run(cmd, cwd, deck=None, stdin=None, env=None):
    if deck is not None:
        (cwd / "deck.tcl").write_text(deck)
        cmd = list(cmd) + ["deck.tcl"]
    p = subprocess.run(cmd, cwd=cwd, env=env or _env(), capture_output=True, text=True, timeout=120,
                       **({"input": stdin} if stdin is not None else {"stdin": subprocess.DEVNULL}))
    return p.returncode, p.stdout + p.stderr


def _exe(name):
    return os.path.join(os.path.dirname(_MP), name)


@pytest.mark.parametrize("name", _EXES)
def test_direct_start_runs_as_one_rank(name, tmp_path):
    rc, out = _run([_exe(name)], tmp_path, deck=_DECK)
    assert rc == 0, out
    assert "NP 1 PID 0" in out, out
    assert "OK 0" in out and "DISP 0.050000" in out, out


@pytest.mark.parametrize("name", _EXES)
def test_direct_start_passes_exit_code(name, tmp_path):
    rc, out = _run([_exe(name)], tmp_path, deck="exit 3\n")
    assert rc == 3, out


@pytest.mark.parametrize("name", _EXES)
def test_direct_start_reads_stdin(name, tmp_path):
    rc, out = _run([_exe(name)], tmp_path, stdin="puts ANS[expr {6*7}]\nexit 4\n")
    assert rc == 4 and "ANS42" in out, out


@pytest.mark.parametrize("name", _EXES)
def test_direct_start_ignores_a_multi_machine_fabric_and_keeps_it_for_children(name, tmp_path):
    """One rank needs no fabric; the user's setting comes back after MPI_Init, and an unset one stays unset."""
    deck = 'puts "FAB [exec sh -c {echo ${I_MPI_FABRICS-unset}}]"\nexit 0\n'
    for extra, want in (({"I_MPI_FABRICS": "shm:ofi"}, "shm:ofi"), ({}, "unset")):
        rc, out = _run([_exe(name)], tmp_path, deck=deck, env=_env(**extra))
        assert rc == 0 and f"FAB {want}" in out, out


# Enough elements for OpenSeesSP to partition.  A 2-rank OpenSeesSP run that never partitions hangs
# at the end of the script (rank 1 is never told to stop), with and without this fix.
_CHAIN = """
puts "NP [getNP]"
model basic -ndm 1 -ndf 1
for {set i 1} {$i <= 9} {incr i} { node $i $i.0 }
fix 1 1
uniaxialMaterial Elastic 1 100.0
for {set i 1} {$i <= 8} {incr i} { element truss $i $i [expr {$i+1}] 2.0 1 }
timeSeries Linear 1
pattern Plain 1 1 { load 9 10.0 }
system Mumps
numberer RCM
constraints Plain
integrator LoadControl 1.0
algorithm Linear
analysis Static
puts "OK [analyze 1]"
"""


@pytest.mark.parametrize("name,deck", [("OpenSeesMP", 'puts "NP [getNP]"\n'), ("OpenSeesSP", _CHAIN)],
                         ids=_EXES)
def test_two_ranks_are_still_two(name, deck, tmp_path):
    rc, out = _run([_MPIEXEC, "-n", "2", _exe(name)], tmp_path, deck=deck)
    assert rc == 0 and "NP 2" in out, out
    if name == "OpenSeesSP":
        assert "OK 0" in out and "Process Terminating 1" in out, out


def test_python_import_without_a_launcher(tmp_path):
    code = "import openseesmp as ops; print('RANKS', ops.getPID(), ops.getNP())"
    path = os.path.dirname(_MPIEXEC)
    rc, out = _run([sys.executable, "-c", code], tmp_path, env=_env(PYTHONPATH=path))
    assert rc == 0 and "RANKS 0 1" in out, out
    rc, out = _run([_MPIEXEC, "-n", "2", sys.executable, "-c", code], tmp_path, env=_env(PYTHONPATH=path))
    assert rc == 0 and "RANKS 0 2" in out and "RANKS 1 2" in out, out
