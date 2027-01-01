"""#1549: a process that exits with a live LadrunoMembrane must not write into freed memory.

The membrane's transfer memo (WP-222) was held in function-local statics. exit() destroys those
before the global `theDomain`, and `~Domain` deletes the membranes; the last ~LadrunoMembrane then
cleared a dead store. OpenSeesMP reaches that path with any deck that ends without `wipe` or `exit`
(its main does not empty the Domain). Serial OpenSees does empty it in its own `exit` command, but
not in the `exit` of a child interpreter, which is Tcl's own: the serial test uses that.

#1551 is the same defect in relativeMassDamping, whose file-level map ~Domain clears; the last tests cover it.

What fails without the fix: the process dies at exit. Two glibc settings make that certain, and both
are needed: GLIBC_TUNABLES turns off the thread cache, which hides the damage, and MALLOC_PERTURB_
overwrites freed memory (without it the relativeMassDamping tests pass on the broken build). Other
platforms ignore both, so there the serial tests check only the exit code.
"""
import os
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]

PANEL = """
model basic -ndm 3 -ndf 6
foreach {n x y} {1 0 0 2 4 0 3 4 4 4 0 4} { node $n $x $y 0.; if {$n != 3} {fix $n 1 1 1 1 1 1} }
geomTransf Linear 1 0 0 1
foreach {e i j} {1 1 2 2 2 3 3 3 4 4 4 1} { element elasticBeamColumn $e $i $j 0.01 2.0e8 8e7 1e-5 5e-5 1e-4 1 }
element LadrunoMembrane 100 -nodes 1 2 3 4 -frames 1 2 3 4 -pressure -5.0
timeSeries Linear 1
pattern Plain 1 1 { load 3 0 0 1. 0 0 0 }
RECORDER
constraints Transformation; numberer Plain; system BandGeneral; test NormUnbalance 1e-9 10; algorithm Newton
integrator LoadControl 0.1; analysis Static
puts "ANALYZE [analyze 10]"; flush stdout
"""

RMD = """
model basic -ndm 2 -ndf 2
node 1 0 0; node 2 1 0 -mass 1. 1.; fix 1 1 1; fix 2 0 1
uniaxialMaterial Elastic 1 100.
element truss 1 1 2 1. 1
timeSeries Linear 1
relativeMassDamping 1 -vel 1 1 -node 2
rayleigh 0.5 0 0 0
constraints Plain; numberer Plain; system ProfileSPD; test NormUnbalance 1e-9 10; algorithm Linear
integrator Newmark 0.5 0.25; analysis Transient
puts "ANALYZE [analyze 3 0.01]"; flush stdout
"""


def _env():
    return dict(os.environ, LADRUNO_OPENSEES_QUIET="1", GLIBC_TUNABLES="glibc.malloc.tcache_count=0",
                MALLOC_PERTURB_="165")


def _serial_exe():
    exe = os.environ.get("LADRUNO_SERIAL_EXE") or os.environ.get("LADRUNO_TCL_EXE")
    if exe:
        return exe if Path(exe).exists() else None
    name = "OpenSees.exe" if os.name == "nt" else "OpenSees"
    for cand in (REPO / "dist" / "bin" / name, REPO / "build" / "Release" / name):
        if cand.exists():
            return str(cand)
    return None


def _mp():
    exe, mpi = os.environ.get("LADRUNO_MP_EXE"), os.environ.get("LADRUNO_MPIEXEC")
    if exe and mpi and Path(exe).exists() and Path(mpi).exists():
        return exe, mpi
    return None


def _run_serial(tmp_path, body):
    deck = tmp_path / "deck.tcl"
    deck.write_text(body + "interp create child\nchild eval {exit 7}\n")
    p = subprocess.run([_serial_exe(), str(deck)], capture_output=True, text=True, timeout=300,
                       env=_env(), cwd=tmp_path, stdin=subprocess.DEVNULL)
    out = p.stdout + p.stderr
    assert "ANALYZE 0" in out, out
    assert p.returncode == 7, f"rc {p.returncode}\n{out}"


def _run_mp(tmp_path, body, ranks):
    exe, mpi = _mp()
    deck = tmp_path / "deck.tcl"
    deck.write_text(body)
    p = subprocess.run([mpi, "-n", str(ranks), exe, str(deck)], capture_output=True, text=True,
                       timeout=300, env=_env(), cwd=tmp_path, stdin=subprocess.DEVNULL)
    out = p.stdout + p.stderr
    assert out.count("ANALYZE 0") == ranks, out
    assert p.returncode == 0, f"rc {p.returncode}\n{out}"
    assert "BAD TERMINATION" not in out, out


needs_serial = pytest.mark.skipif(_serial_exe() is None, reason="classic OpenSees exe not found")
needs_mp = pytest.mark.skipif(
    _mp() is None, reason="OpenSeesMP / mpiexec not found (set LADRUNO_MP_EXE / LADRUNO_MPIEXEC)")


@pytest.mark.zone_a
@needs_serial
def test_exit_with_a_live_membrane_serial(tmp_path):
    _run_serial(tmp_path, PANEL.replace("RECORDER", ""))


@needs_mp
@pytest.mark.parametrize("ranks", [1, 2])
def test_opensees_mp_deck_without_wipe(tmp_path, ranks):
    # The crash came before ~Domain closed the recorders, so an XML file could stay empty.
    _run_mp(tmp_path, PANEL.replace(
        "RECORDER", "recorder Node -xml disp_[getPID].xml -time -node 3 -dof 1 2 3 disp"), ranks)
    for r in range(ranks):
        assert "</OpenSees>" in (tmp_path / f"disp_{r}.xml").read_text(), f"rank {r}: incomplete file"


@pytest.mark.zone_a
@needs_serial
def test_exit_with_relative_mass_damping_serial(tmp_path):
    _run_serial(tmp_path, RMD)


@needs_mp
@pytest.mark.parametrize("ranks", [1, 2])
def test_opensees_mp_relative_mass_damping_without_wipe(tmp_path, ranks):
    _run_mp(tmp_path, RMD, ranks)
