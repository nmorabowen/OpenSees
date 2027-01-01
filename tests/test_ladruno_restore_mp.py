"""#1540 on two OpenSeesMP ranks: after a `restore` all of them set their analysis up again, or none does.

The set-up has calls that every rank has to enter (numberer, system). `restore` tells the analysis of its own rank only:
where one rank made its model anew and the other one found nothing changed, the first waited in the set-up and the second
one in the step, for ever. Now a restore on OpenSeesMP leads to a new set-up on every rank.

`system MPIDiagonal` can be set up only once (#950), so for it nothing changes where the restore changed nothing, and in
the other cases a message asks for `wipeAnalysis`.

Each deck runs with a time limit, which is what a rank that waits looks like. The serial tests are in
test_ladruno_restore_kept_analysis_fe.py. Run with `Ladruno_scripts/build.sh test-mpi`, or with LADRUNO_MP_EXE and
LADRUNO_MPIEXEC set.
"""
from __future__ import annotations

import os
import re
import signal
import subprocess
import uuid
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
MP_EXE = os.environ.get("LADRUNO_MP_EXE", "")
MPIEXEC = os.environ.get("LADRUNO_MPIEXEC", "")

# ci-coverage: local-only needs OpenSeesMP, which PR CI does not make; run by build.sh test-mpi
pytestmark = [
    pytest.mark.zone_a,
    pytest.mark.skipif(not (os.path.isfile(MP_EXE) and os.path.isfile(MPIEXEC)),
                       reason="needs OpenSeesMP and mpiexec: set LADRUNO_MP_EXE and LADRUNO_MPIEXEC"),
]

LIMIT = 60.0                                               # a deck takes two seconds


def _two_ranks(tmp, name, deck):
    """Run the deck on two ranks: {rank: numbers of its line `RESULT<rank> ...`}, and all that was printed."""
    folder = Path(tmp) / name
    folder.mkdir()
    own = "restore_%s.tcl" % uuid.uuid4().hex              # _stop() finds the ranks of this run by it
    (folder / own).write_text(deck, encoding="ascii")
    env = dict(os.environ, LADRUNO_OPENSEES_QUIET="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
               PATH=str(Path(MPIEXEC).parent) + os.pathsep + os.environ.get("PATH", ""))
    lib = REPO / "dist" / "lib" / "tcl8.6"
    if "TCL_LIBRARY" not in env and lib.exists():
        env["TCL_LIBRARY"] = str(lib)
    log = folder / "out.txt"                               # a file: a rank that is left over cannot hold a pipe open
    with open(log, "wb") as out:
        p = subprocess.Popen([MPIEXEC, "-n", "2", MP_EXE, own], cwd=str(folder), env=env, stdin=subprocess.DEVNULL,
                             stdout=out, stderr=subprocess.STDOUT, start_new_session=os.name != "nt")
        try:
            code = p.wait(LIMIT)
        except subprocess.TimeoutExpired:
            code = None
            _stop(p, own)
    text = log.read_text(encoding="utf-8", errors="replace")
    assert code is not None, "%s: a rank waits for the other one, stopped after %g s\n%s" % (name, LIMIT, text[-2000:])
    got = {int(m[1]): [float(v) for v in m[2].split()] for m in re.finditer(r"RESULT(\d) (.*?) END", text)}
    assert code == 0 and sorted(got) == [0, 1], "%s: exit code %s\n%s" % (name, code, text[-3000:])
    return got, text


def _stop(p, deck):
    """mpiexec and what it started, and no other OpenSeesMP."""
    if os.name == "nt":
        # `taskkill /T` does not reach the ranks: the process between them and mpiexec is gone by then
        subprocess.run(["powershell", "-NoProfile", "-Command",
                        "$r = @(Get-CimInstance Win32_Process -Filter \"CommandLine LIKE '%%%s%%'\" |"
                        " Where-Object { $_.Name -like 'OpenSees*' -or $_.Name -eq 'mpiexec.exe' });"
                        " $x = @(Get-CimInstance Win32_Process -Filter \"Name = 'hydra_pmi_proxy.exe'\" |"
                        " Where-Object { $r.ParentProcessId -contains $_.ProcessId });"
                        " @($r) + @($x) | ForEach-Object { Stop-Process -Id $_.ProcessId -Force"
                        " -ErrorAction SilentlyContinue }" % deck], stdin=subprocess.DEVNULL, capture_output=True)
        p.kill()
    else:
        for sig in (signal.SIGTERM, signal.SIGKILL):       # the first one lets mpiexec stop its ranks itself
            try:
                os.killpg(p.pid, sig)
                p.wait(10)
            except (ProcessLookupError, subprocess.TimeoutExpired):
                pass
    p.wait(30)


#: A bar of four elements in a row, cut at node 3. `load` pulls at its end, which is on rank 1.
BAR = """
set pid [getPID]
proc an {} { constraints Transformation; numberer ParallelPlain; system Mumps; test NormUnbalance 1e-9 50
  algorithm %(algorithm)s; %(integrator)s }
model basic -ndm 2 -ndf 2
uniaxialMaterial Elastic 1 1.0e4
foreach n [expr {$pid == 0 ? {1 2 3} : {3 4 5}}] {
  node $n [expr $n-1.0] 0.0; fix $n [expr {$n == 1}] 1
  if {$n != 3 || $pid == 0} { mass $n 1.0 1.0 }
}
foreach e [expr {$pid == 0 ? {1 2} : {3 4}}] { element truss $e $e [expr $e+1] 1.0 1 }
timeSeries Linear 1
pattern Plain 1 1 { if {$pid == 1} { load 5 300.0 0.0 } }
an
if {[analyze 3 %(dt)s] != 0} { puts FAILED }
database File rank$pid
save 1
%(between)s
set rc [analyze 5 %(dt)s]
puts "RESULT$pid $rc [nodeDisp 3 1] [nodeDisp [expr {$pid ? 5 : 2}] 1] END"
exit
"""
TRANSIENT = "integrator Newmark 0.5 0.25; analysis Transient"
STATIC = "integrator LoadControl 0.01; analysis Static"


def _off(got, want):
    """The largest relative difference of the displacements on the two ranks."""
    assert all(row[0] == 0.0 for r in (got, want) for row in r.values()), "a step failed: %s, %s" % (got, want)
    return max(abs(a - b) / abs(b) for rank in want for a, b in zip(got[rank][1:], want[rank][1:]))


@pytest.mark.parametrize("steps", [2, 0], ids=["steps since the save", "restored at once"])
@pytest.mark.parametrize("kind", ["transient", "static"])
def test_one_rank_makes_its_model_anew(kind, steps, tmp_path):
    """Rank 1 has one element more than the save, so its restore makes the model anew. Rank 0 restores in place."""
    integrator, dt = (TRANSIENT, "0.01") if kind == "transient" else (STATIC, "")
    between = "analyze %d %s\n" % (steps, dt) if steps else ""
    between += "if {$pid == 1} { element truss 9 4 5 1.0e-6 1 }\nrestore 1"
    deck = {"algorithm": "Newton", "integrator": integrator, "dt": dt}
    want, _ = _two_ranks(tmp_path, "straight", BAR % {**deck, "between": ""})
    got, _ = _two_ranks(tmp_path, "restored", BAR % {**deck, "between": between})
    assert abs(want[1][2]) > 1.0e-3, "the bar does not move: the deck shows nothing"
    assert _off(got, want) <= 1.0e-10


@pytest.mark.parametrize("integrator", ["Houbolt", "TRBDF2"])
def test_a_restore_at_once_leaves_the_integrator_its_past(integrator, tmp_path):
    """No rank changed anything since the save. The new set-up is no reason to start again: no database holds the steps before."""
    deck = {"algorithm": "Newton", "integrator": "integrator %s; analysis Transient" % integrator, "dt": "0.002"}
    want, _ = _two_ranks(tmp_path, "straight", BAR % {**deck, "between": ""})
    got, _ = _two_ranks(tmp_path, "restored", BAR % {**deck, "between": "restore 1"})
    assert _off(got, want) <= 1.0e-10


@pytest.mark.parametrize("algorithm", ["ModifiedNewton -factorOnce", "ExpressNewton 2 1.0 -initialTangent -factorOnce"])
@pytest.mark.parametrize("kind", ["transient", "static"])
def test_a_restore_at_once_and_a_matrix_that_is_made_once(kind, algorithm, tmp_path):
    """The new set-up empties the matrix, so the algorithm has to make it again."""
    integrator, dt = (TRANSIENT, "0.01") if kind == "transient" else (STATIC, "")
    deck = {"algorithm": algorithm, "integrator": integrator, "dt": dt}
    want, _ = _two_ranks(tmp_path, "straight", BAR % {**deck, "between": ""})
    got, _ = _two_ranks(tmp_path, "restored", BAR % {**deck, "between": "restore 1"})
    assert _off(got, want) <= 1.0e-10


#: Eight elements, cut at node 5, which has half of its mass on each rank. Explicit.
EXPLICIT = """
set pid [getPID]
proc an {} { constraints Plain; numberer ParallelPlain; system %(system)s; algorithm Linear
  integrator CentralDifferenceLadruno; analysis Transient }
model basic -ndm 1 -ndf 1
uniaxialMaterial Elastic 1 1.0e4
set a [expr {$pid ? 5 : 1}]; set b [expr {$pid ? 9 : 5}]
for {set n $a} {$n <= $b} {incr n} { node $n [expr $n-1.0]; mass $n [expr {$n == 5 ? 0.5 : 1.0}] }
if {$pid == 0} { fix 1 1 }
for {set e $a} {$e < $b} {incr e} { element truss $e $e [expr $e+1] 1.0 1 }
timeSeries Linear 1
pattern Plain 1 1 { if {$pid == 1} { load 9 300.0 } }
an
analyze 5 0.001
database File rank$pid
save 1
%(between)s
puts "RESULT$pid [analyze 20 0.001] [nodeDisp 5 1] [nodeDisp [expr {$pid ? 9 : 2}] 1] END"
exit
"""


def _said(text):
    return [s for s in text.splitlines() if "WARNING" in s and "restore" in s and "MPIDiagonal" in s]


@pytest.mark.parametrize("way", ["restored at once", "an analysis that is built again"])
def test_mpi_diagonal_after_a_restore(way, tmp_path):
    """It cannot be set up twice (#950): a wrong answer, or the end of the process. These two ways do not ask for it."""
    between = "restore 1" if way == "restored at once" else "analyze 5 0.001\nrestore 1\nwipeAnalysis\nan"
    want, _ = _two_ranks(tmp_path, "straight", EXPLICIT % {"system": "MPIDiagonal", "between": ""})
    for k in range(3):                                     # a second set-up was right by chance in some runs
        got, text = _two_ranks(tmp_path, "restored %d" % k, EXPLICIT % {"system": "MPIDiagonal", "between": between})
        assert _off(got, want) <= 1.0e-10
        if way == "restored at once":
            assert not _said(text), "nothing was changed: %s" % _said(text)


@pytest.mark.parametrize("change", ["analyze 5 0.001", "if {$pid == 1} { element truss 99 8 9 1.0e-6 1 }"],
                         ids=["in place", "made anew"])
def test_mpi_diagonal_says_that_a_kept_analysis_cannot_go_on(change, tmp_path):
    """No step after the restore here: it can end the process."""
    between = change + '\nputs "AT $pid"; flush stdout\nrestore 1\nputs "RESULT$pid 0 1 1 END"; exit'
    _, text = _two_ranks(tmp_path, "restored", EXPLICIT % {"system": "MPIDiagonal", "between": between})
    said = _said(text)
    assert said and all("wipeAnalysis" in s for s in said), text[-2000:]
    _, text = _two_ranks(tmp_path, "another system", EXPLICIT % {"system": "Mumps", "between": between})
    assert not _said(text), "this one can be set up again"


@pytest.mark.parametrize("integrator, change, restores, says", [
    ("CentralDifferenceNoDamping", "", 1, 1),
    ("CentralDifferenceNoDamping", "", 2, 2),
    ("CentralDifferenceNoDamping", "if {$pid == 1} { element truss 99 8 9 1.0e-6 1 }", 1, 1),
    ("CentralDifferenceNoDamping", "analyze 5 0.001", 1, 1),
    ("CentralDifferenceLadruno", "", 1, 0),
], ids=["restored at once", "twice at once", "made anew on rank 1", "after steps", "another integrator"])
def test_the_velocity_at_half_a_step_is_lost_on_every_rank(integrator, change, restores, says, tmp_path):
    """Every rank sets up again, also where its restore changed nothing, so each one has lost it and says so, once in a restore."""
    deck = EXPLICIT.replace("CentralDifferenceLadruno", integrator) % {
        "system": "Mumps", "between": change + "\nlogFile said$pid.txt" + "\nrestore 1" * restores}
    _two_ranks(tmp_path, "restored", deck)
    for rank in (0, 1):
        text = (tmp_path / "restored" / ("said%d.txt" % rank)).read_text(encoding="utf-8", errors="replace")
        said = [s for s in text.splitlines() if "WARNING restore" in s and "velocity at half a step" in s]
        assert len(said) == says, "rank %d says it %d times in %d restores\n%s" % (rank, len(said), restores, text)


#: The chain of test_ladruno_sms_node_mass.py, cut at node 3: three trusses on each rank. The `mass` of node 3 is on rank 0.
SCALED = """
set pid [getPID]
set n [expr {$pid ? 6 : 2}]
proc chain {} {
  global pid
  wipe
  model basic -ndm 1 -ndf 1
  uniaxialMaterial Elastic 1 1.0e4
  set a [expr 3*$pid]
  for {set q $a} {$q <= $a+3} {incr q} { node $q [expr double($q)]; if {$pid == 0 || $q > 3} { mass $q 0.05 } }
  if {$pid == 0} { fix 0 1 }
  for {set q [expr $a+1]} {$q <= $a+3} {incr q} { element truss $q [expr $q-1] $q 1.0 1 -rho 0.6 }
  timeSeries Trig 1 0.0 1.0e9 0.3
  pattern Plain 1 1 { if {$pid == 1} { load 6 60.0 } }
}
proc an {} {
  wipeAnalysis
  constraints Plain; numberer ParallelPlain; system MPIDiagonal; algorithm Linear
  integrator INTEGRATOR
  analysis Transient
}
proc run {k} {
  global n
  return "[analyze $k 0.018] [nodeDisp 3 1] [nodeDisp $n 1] [nodeVel 3 1] [nodeVel $n 1] [nodeMass 3 1] [nodeMass $n 1]"
}
chain
database File a$pid
an
save 1
set out [run 60]
restore 1; append out " [nodeMass 3 1]"; an; append out " [run 60]"
restore 1; an; append out " [run 60]"
restore 1; wipeAnalysis
append out " [nodeMass 3 1] [nodeMass $n 1]"
chain
database File b$pid
an
run 20
save 1
an; append out " [run 60]"
wipeAnalysis
restore 1
append out " [nodeMass 3 1] [nodeMass $n 1]"
an; append out " [run 60]"
wipeAnalysis
puts "RESULT$pid $out [nodeMass 3 1] [nodeMass $n 1] END"
exit
"""


@pytest.mark.parametrize("integrator", ["CentralDifferenceSMS 0.02", "ExplicitBatheSMS 0.54 0.02"])
def test_the_added_mass_of_a_shared_node(integrator, tmp_path):
    """#1648. Each rank adds the part of its own elements to its own node 3, and takes off, saves and restores that part only.
    The analysis is built again after each restore, because `system MPIDiagonal` cannot be set up twice (#950).
    Before: no added mass at the nodes after the first restore, and the run after it blew up: the process ended where it printed
    the displacement."""
    got, _ = _two_ranks(tmp_path, "scaled", SCALED.replace("INTEGRATOR", integrator + " -maxAddedMass 0"))
    for rank, own in ((0, 0.05), (1, 0.0)):                # the `mass` of node 3 on this rank
        v, parts = got[rank], []
        for k in (7, 1, 7, 7, 2, 7, 2, 7, 2):
            parts.append(v[:k])
            v = v[k:]
        first, restored, again, once_more, end, middle, bare, middle_again, middle_end = parts
        assert first[0] == middle[0] == 0.0 and abs(first[2]) > 1.0e-3 and not v
        assert restored == first[5:6]                      # the analysis is still there, and so is its added mass
        assert again == once_more == first
        assert middle_again == middle
        assert first[5:] == middle[5:] == pytest.approx([own + 1.7, 0.05 + (1.7 if rank else 3.4)], rel=1.0e-12)
        assert end == bare == middle_end == [own, 0.05]


def test_another_system_goes_on_after_steps(tmp_path):
    want, _ = _two_ranks(tmp_path, "straight", EXPLICIT % {"system": "Mumps", "between": ""})
    got, _ = _two_ranks(tmp_path, "restored", EXPLICIT % {"system": "Mumps", "between": "analyze 5 0.001\nrestore 1"})
    assert _off(got, want) <= 1.0e-10
