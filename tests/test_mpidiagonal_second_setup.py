"""WP-1161 (#950, #1161) — OpenSeesMP `system MPIDiagonal` second-setup regression suite.

Verifies that `MPIDiagonalSOE::setSize()`, `MPIDiagonalSolver::setSize()`, and
`MPIDiagonalSolver::solve()` survive mid-run `domainChanged()` and resized
`wipeAnalysis` setups across 2, 3, and 4 ranks, matching serial `OpenSees`
(`system Diagonal`) to rel <= 1e-10 on both nodal displacements and nodal
accelerations.

These tests are about the system of equations. Under WP-1528 (R1),
`CentralDifferenceLadruno` (and its SMS subclasses) keeps its half-step
velocity across mid-run model changes in one process, while with a parallel
system of equations it always starts anew. To compare the same time-integration
trajectory, the serial reference adds an uncoupled loose node (`start_anew`,
tags from 9001 on, away from the chain, one direction fixed, mass 1, no element,
untracked) at each model-change step so the serial integrator starts anew too
(without `wipeAnalysis`, which hits #1648 in lumped mass scaling). Modes `h`
and `i` change nothing in the model and stay untouched.

Cases covered for np in (2, 3, 4):
  a. element removed mid-run
  b. element added mid-run
  c. new node + new equation added mid-run
  d. `fix` removes an equation mid-run
  e. neighbour graph changes both ways (non-neighbours start sharing a node,
     and existing neighbours stop sharing a node)
  f. `wipeAnalysis` + new analysis with a different number of equations
  g. three consecutive model changes in one run
  h. `domainChange` with no topology change
  i. `system MPIDiagonal` re-issued in a running analysis without another change
  j. `system MPIDiagonal` re-issued in a running analysis together with a new element
  steady: control without any model change

Integrators:
  - `CentralDifferenceLadruno` for all cases (a..h and steady)
  - `ExplicitBathe`, `CentralDifferenceSMS`, and `CentralDifferenceSMSConsistent`
    for cases a, c, and g.

Where it runs:
  - Runs automatically on a local 4/5-target build (`dist/bin/OpenSeesMP` +
    `dist/openseesmp/mpiexec` + `dist/bin/OpenSees`) or via `LADRUNO_MP_EXE`,
    `LADRUNO_MPIEXEC`, `LADRUNO_SERIAL_EXE`.
  - Zone-A Ubuntu CI builds only serial targets, so `@needs_mp` skips cleanly.

# ci-coverage: local-only -- needs OpenSeesMP, mpiexec, and OpenSees
"""
import ctypes
import os
import shutil
import signal
import subprocess
from pathlib import Path

import numpy as np
import pytest

pytestmark = [pytest.mark.zone_a]

REPO = Path(__file__).resolve().parents[1]


def _find_binaries():
    mp_exe = os.environ.get("LADRUNO_MP_EXE")
    mpiexec = os.environ.get("LADRUNO_MPIEXEC")
    ser_exe = os.environ.get("LADRUNO_SERIAL_EXE")
    if not mp_exe:
        cand = REPO / "dist" / "bin" / ("OpenSeesMP.exe" if os.name == "nt" else "OpenSeesMP")
        mp_exe = str(cand) if cand.exists() else None
    if not mpiexec:
        cand = REPO / "dist" / "openseesmp" / ("mpiexec.exe" if os.name == "nt" else "mpiexec")
        mpiexec = str(cand) if cand.exists() else shutil.which("mpiexec")
    if not ser_exe:
        cand = REPO / "dist" / "bin" / ("OpenSees.exe" if os.name == "nt" else "OpenSees")
        ser_exe = str(cand) if cand.exists() else None
    return mp_exe, mpiexec, ser_exe


MP_EXE, MPIEXEC, SER_EXE = _find_binaries()
needs_mp = pytest.mark.skipif(
    MP_EXE is None or MPIEXEC is None or SER_EXE is None,
    reason="needs OpenSeesMP, mpiexec, and OpenSees (4/5-target build or LADRUNO_*_EXE)",
)


def _run_in_job(cmd, env, timeout=30):
    """Run cmd with a hard timeout and kill the ENTIRE process tree (including
    mpiexec + hydra_pmi_proxy + OpenSeesMP ranks) if it hangs."""
    if os.name == "nt":
        k32 = ctypes.windll.kernel32
        k32.CreateJobObjectW.restype = ctypes.c_void_p
        k32.CreateJobObjectW.argtypes = [ctypes.c_void_p, ctypes.c_wchar_p]
        k32.SetInformationJobObject.argtypes = [
            ctypes.c_void_p,
            ctypes.c_int,
            ctypes.c_void_p,
            ctypes.c_uint32,
        ]
        k32.AssignProcessToJobObject.argtypes = [ctypes.c_void_p, ctypes.c_void_p]
        k32.TerminateJobObject.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
        k32.CloseHandle.argtypes = [ctypes.c_void_p]

        class _IO_COUNTERS(ctypes.Structure):
            _fields_ = [(n, ctypes.c_uint64) for n in ("r", "w", "o", "rb", "wb", "ob")]

        class _BASIC_LIMIT(ctypes.Structure):
            _fields_ = [
                ("PerProcessUserTimeLimit", ctypes.c_int64),
                ("PerJobUserTimeLimit", ctypes.c_int64),
                ("LimitFlags", ctypes.c_uint32),
                ("MinimumWorkingSetSize", ctypes.c_size_t),
                ("MaximumWorkingSetSize", ctypes.c_size_t),
                ("ActiveProcessLimit", ctypes.c_uint32),
                ("Affinity", ctypes.c_size_t),
                ("PriorityClass", ctypes.c_uint32),
                ("SchedulingClass", ctypes.c_uint32),
            ]

        class _EXTENDED_LIMIT(ctypes.Structure):
            _fields_ = [
                ("BasicLimitInformation", _BASIC_LIMIT),
                ("IoInfo", _IO_COUNTERS),
                ("ProcessMemoryLimit", ctypes.c_size_t),
                ("JobMemoryLimit", ctypes.c_size_t),
                ("PeakProcessMemoryUsed", ctypes.c_size_t),
                ("PeakJobMemoryUsed", ctypes.c_size_t),
            ]

        job = k32.CreateJobObjectW(None, None)
        info = _EXTENDED_LIMIT()
        info.BasicLimitInformation.LimitFlags = 0x2000  # JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE
        k32.SetInformationJobObject(job, 9, ctypes.byref(info), ctypes.sizeof(info))

        proc = subprocess.Popen(
            cmd,
            env=env,
            stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        k32.AssignProcessToJobObject(job, ctypes.c_void_p(int(proc._handle)))
        timed_out = False
        try:
            stdout, stderr = proc.communicate(timeout=timeout)
            rc = proc.returncode
        except subprocess.TimeoutExpired:
            timed_out = True
            k32.TerminateJobObject(job, 1)
            stdout, stderr = proc.communicate(timeout=10)
            rc = -9
        finally:
            k32.CloseHandle(job)
        return rc, timed_out, stdout + "\n" + stderr

    proc = subprocess.Popen(
        cmd,
        env=env,
        stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        start_new_session=True,
    )
    timed_out = False
    try:
        stdout, stderr = proc.communicate(timeout=timeout)
        rc = proc.returncode
    except subprocess.TimeoutExpired:
        timed_out = True
        try:
            os.killpg(proc.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        stdout, stderr = proc.communicate(timeout=10)
        rc = -9
    return rc, timed_out, stdout + "\n" + stderr


def _base_env(exe_path: str):
    env = os.environ.copy()
    env["LADRUNO_OPENSEES_QUIET"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    tcl_lib = REPO / "dist" / "lib" / "tcl8.6"
    if tcl_lib.is_dir():
        env["TCL_LIBRARY"] = str(tcl_lib)
    extra = [str(Path(exe_path).parent)]
    if MPIEXEC:
        extra.append(str(Path(MPIEXEC).parent))
    mp_pkg = REPO / "dist" / "openseesmp"
    if mp_pkg.is_dir():
        extra.append(str(mp_pkg))
    env["PATH"] = os.pathsep.join(extra) + os.pathsep + env.get("PATH", "")
    return env


INTEGRATOR_SPECS = {
    "CDL": ("integrator CentralDifferenceLadruno", 0.001),
    "ExplicitBathe": ("integrator ExplicitBathe", 0.001),
    "SMS": ("integrator CentralDifferenceSMS 0.006 -maxAddedMass 1e3", 0.005),
    "SMSConsistent": ("integrator CentralDifferenceSMSConsistent 0.006 -maxAddedMass 1e3", 0.005),
}


_CHAIN_TCL = r"""
set is_mp %(is_mp)d
set target_np %(np)d
set mode "%(mode)s"
set dt %(dt)g

if {$is_mp} {
    set pid [getPID]
    set np  [getNP]
    if {$np != $target_np} {
        puts stderr "ERROR expected np=$target_np, got $np"
        exit 2
    }
} else {
    set pid -1
    set np  $target_np
}

model BasicBuilder -ndm 2 -ndf 2
uniaxialMaterial Elastic 1 1.0e4
uniaxialMaterial Elastic 2 2.5e4

# Build 3*target_np elements: each rank p owns elements 3p+1..3p+3 and nodes 3p+1..3p+4.
# Element 3p+3 has L=0.25 so SMS/SMSConsistent scales boundary-straddling elements too.
set xs {0.0}
set acc 0.0
for {set p 0} {$p < $target_np} {incr p} {
    foreach L {1.0 1.0 0.25} {
        set acc [expr {$acc + $L}]
        lappend xs $acc
    }
}
set n_total [expr {3 * $target_np + 1}]

if {$is_mp} {
    set e_start [expr {$pid * 3 + 1}]
    set e_end   [expr {($pid + 1) * 3}]
    set n_start $e_start
    set n_end   [expr {$e_end + 1}]
} else {
    set e_start 1
    set e_end   [expr {3 * $target_np}]
    set n_start 1
    set n_end   $n_total
}

for {set n $n_start} {$n <= $n_end} {incr n} {
    node $n [lindex $xs [expr {$n - 1}]] 0.0
    if {$n == 1} {
        fix $n 1 1
    } else {
        fix $n 0 1
    }
}
for {set e $e_start} {$e <= $e_end} {incr e} {
    element truss $e $e [expr {$e + 1}] 1.0 1 -rho 1.0
}

if {$mode eq "a"} {
    if {!$is_mp || $pid == 0} { element truss 101 2 3 0.5 2 -rho 1.0 }
    if {!$is_mp || $pid == ($target_np - 1)} {
        set ea [expr {3 * $target_np - 2}]
        set eb [expr {3 * $target_np - 1}]
        element truss 102 $ea $eb 0.5 2 -rho 1.0
    }
}

if {!$is_mp || $pid == ($target_np - 1)} {
    timeSeries Constant 1
    pattern Plain 1 1 {
        load $n_total 50.0 0.0
    }
}

proc setup_analysis {is_mp} {
    constraints Transformation
    if {$is_mp} {
        numberer ParallelRCM
        system MPIDiagonal
    } else {
        numberer Plain
        system Diagonal
    }
    test NormDispIncr 1.0e-12 1
    algorithm Linear
    %(integrator_cmd)s
    analysis Transient
}

setup_analysis $is_mp

set loose_tag 9000
proc start_anew {} {
    global is_mp loose_tag
    if {$is_mp} { return }
    incr loose_tag
    node $loose_tag 1000.0 0.0
    fix $loose_tag 0 1
    mass $loose_tag 1.0 1.0
}

set out_prefix "%(out_prefix)s"
set out_file [expr {$is_mp ? "${out_prefix}_rank${pid}.txt" : "${out_prefix}_serial.txt"}]
set fd [open $out_file w]
set tracked_nodes {}
for {set n $n_start} {$n <= $n_end} {incr n} { lappend tracked_nodes $n }

set n_steps [expr {$mode eq "g" ? 18 : 14}]
set has_node_900 0

for {set step 1} {$step <= $n_steps} {incr step} {
    if {$mode eq "a" && $step == 7} {
        if {!$is_mp || $pid == 0} { remove element 101 }
        if {!$is_mp || $pid == ($target_np - 1)} { remove element 102 }
        if {$is_mp && $pid != 0 && $pid != ($target_np - 1)} { domainChange }
        start_anew
    } elseif {$mode eq "b" && $step == 7} {
        if {!$is_mp || $pid == 0} { element truss 201 2 3 0.5 2 -rho 1.0 }
        if {!$is_mp || $pid == ($target_np - 1)} {
            set ea [expr {3 * $target_np - 2}]
            set eb [expr {3 * $target_np - 1}]
            element truss 202 $ea $eb 0.5 2 -rho 1.0
        }
        if {$is_mp && $pid != 0 && $pid != ($target_np - 1)} { domainChange }
        start_anew
    } elseif {$mode eq "c" && $step == 7} {
        if {!$is_mp || $pid == ($target_np - 1)} {
            set x_new [expr {[lindex $xs end] + 1.0}]
            node 900 $x_new 0.0
            fix 900 0 1
            element truss 301 $n_total 900 1.0 1 -rho 1.0
            set has_node_900 1
            lappend tracked_nodes 900
        }
        if {$is_mp && $pid != ($target_np - 1)} { domainChange }
        start_anew
    } elseif {$mode eq "d" && $step == 7} {
        if {!$is_mp || $pid == 0} { fix 2 1 0 }
        if {$is_mp && $pid != 0} { domainChange }
        start_anew
    } elseif {$mode eq "f" && $step == 7} {
        wipeAnalysis
        if {!$is_mp || $pid == ($target_np - 1)} {
            set x_new [expr {[lindex $xs end] + 1.0}]
            node 900 $x_new 0.0
            fix 900 0 1
            element truss 301 $n_total 900 1.0 1 -rho 1.0
            set has_node_900 1
            lappend tracked_nodes 900
        }
        setup_analysis $is_mp
    } elseif {$mode eq "g"} {
        if {$step == 5} {
            if {!$is_mp || $pid == 0} { element truss 201 2 3 0.5 2 -rho 1.0 }
            if {$is_mp && $pid != 0} { domainChange }
            start_anew
        } elseif {$step == 9} {
            if {!$is_mp || $pid == ($target_np - 1)} {
                set x_new [expr {[lindex $xs end] + 1.0}]
                node 900 $x_new 0.0
                fix 900 0 1
                element truss 301 $n_total 900 1.0 1 -rho 1.0
                set has_node_900 1
                lappend tracked_nodes 900
            }
            if {$is_mp && $pid != ($target_np - 1)} { domainChange }
            start_anew
        } elseif {$step == 13} {
            if {!$is_mp || $pid == 0} { remove element 201 }
            if {$is_mp && $pid != 0} { domainChange }
            start_anew
        }
    } elseif {$mode eq "h" && $step == 7} {
        domainChange
    } elseif {$mode eq "i" && $step == 7} {
        if {$is_mp} { system MPIDiagonal } else { system Diagonal }
    } elseif {$mode eq "j" && $step == 7} {
        if {!$is_mp || $pid == 0} { element truss 201 2 3 0.5 2 -rho 1.0 }
        if {!$is_mp || $pid == ($target_np - 1)} {
            set ea [expr {3 * $target_np - 2}]
            set eb [expr {3 * $target_np - 1}]
            element truss 202 $ea $eb 0.5 2 -rho 1.0
        }
        if {$is_mp} { system MPIDiagonal } else { system Diagonal }
        start_anew
    }

    set ok [analyze 1 $dt]
    if {$ok != 0} {
        puts stderr "ERROR analyze failed step=$step ok=$ok pid=$pid"
        close $fd
        exit 3
    }
    foreach n $tracked_nodes {
        set u [nodeDisp $n 1]
        set a [nodeAccel $n 1]
        puts $fd [format "%%d %%d %%.17g %%.17g" $step $n $u $a]
    }
}
close $fd
wipe
exit 0
"""


# Case e: neighbour graph changes BOTH ways (non-neighbours start sharing a node,
# and existing neighbours stop sharing a node) for np in (2, 3, 4).
_NEIGHBOR_SWITCH_TCL = r"""
set is_mp %(is_mp)d
set target_np %(np)d
set dt %(dt)g

if {$is_mp} {
    set pid [getPID]
    set np  [getNP]
    if {$np != $target_np} {
        puts stderr "ERROR expected np=$target_np, got $np"
        exit 2
    }
} else {
    set pid -1
    set np  $target_np
}

model BasicBuilder -ndm 2 -ndf 2
uniaxialMaterial Elastic 1 1.0e4
uniaxialMaterial Elastic 2 2.0e4

set tracked_nodes {}

if {$target_np == 2} {
    # Initially disconnected: rank 0 has 1..4 (fixed at 1), rank 1 has 11..14 (fixed at 11).
    # Change 1 (step 6): both ranks add shared node 50 + connecting trusses -> 0 and 1 BECOME neighbours.
    # Change 2 (step 11): rank 1 removes its truss to 50 and node 50 -> 0 and 1 STOP being neighbours.
    if {!$is_mp || $pid == 0} {
        foreach {n x} {1 0.0 2 1.0 3 2.0 4 3.0} {
            node $n $x 0.0
            if {$n == 1} { fix $n 1 1 } else { fix $n 0 1 }
            lappend tracked_nodes $n
        }
        element truss 1 1 2 1.0 1 -rho 1.0
        element truss 2 2 3 1.0 1 -rho 1.0
        element truss 3 3 4 1.0 1 -rho 1.0
        timeSeries Constant 1
        pattern Plain 1 1 { load 4 40.0 0.0 }
    }
    if {!$is_mp || $pid == 1} {
        foreach {n x} {11 5.0 12 6.0 13 7.0 14 8.0} {
            node $n $x 0.0
            if {$n == 11} { fix $n 1 1 } else { fix $n 0 1 }
            lappend tracked_nodes $n
        }
        element truss 11 11 12 1.0 1 -rho 1.0
        element truss 12 12 13 1.0 1 -rho 1.0
        element truss 13 13 14 1.0 1 -rho 1.0
        timeSeries Constant 2
        pattern Plain 2 2 { load 14 -30.0 0.0 }
    }
} else {
    # np == 3 or 4:
    # Initially rank 0 (1..4) and rank 1 (4..7, fixed at 7) SHARE node 4.
    # Ranks p >= 2 own independent chains (10*p+1..10*p+4) NOT sharing with rank 0.
    # Change 1 (step 6):
    #   - rank 0 and rank (target_np-1) START sharing node 50 (0 <-> last become neighbours)
    #   - rank 1 removes element 4 (4-5) and node 4 (0 <-> 1 STOP being neighbours)
    # Change 2 (step 11):
    #   - rank (target_np-1) removes its link to 50 and node 50 (0 <-> last STOP being neighbours)
    if {!$is_mp || $pid == 0} {
        foreach {n x} {1 0.0 2 1.0 3 2.0 4 3.0} {
            node $n $x 0.0
            if {$n == 1} { fix $n 1 1 } else { fix $n 0 1 }
            lappend tracked_nodes $n
        }
        element truss 1 1 2 1.0 1 -rho 1.0
        element truss 2 2 3 1.0 1 -rho 1.0
        element truss 3 3 4 1.0 1 -rho 1.0
        timeSeries Constant 1
        pattern Plain 1 1 { load 4 40.0 0.0 }
    }
    if {!$is_mp || $pid == 1} {
        if {$is_mp} {
            node 4 3.0 0.0
            fix 4 0 1
        }
        foreach {n x} {5 4.0 6 5.0 7 6.0} {
            node $n $x 0.0
            if {$n == 7} { fix $n 1 1 } else { fix $n 0 1 }
            lappend tracked_nodes $n
        }
        element truss 4 4 5 1.0 1 -rho 1.0
        element truss 5 5 6 1.0 1 -rho 1.0
        element truss 6 6 7 1.0 1 -rho 1.0
        timeSeries Constant 2
        pattern Plain 2 2 { load 5 -25.0 0.0 }
    }
    for {set p 2} {$p < $target_np} {incr p} {
        if {!$is_mp || $pid == $p} {
            set base [expr {10 * $p}]
            for {set k 1} {$k <= 4} {incr k} {
                set n [expr {$base + $k}]
                node $n [expr {10.0 * $p + $k}] 0.0
                if {$k == 1} { fix $n 1 1 } else { fix $n 0 1 }
                lappend tracked_nodes $n
            }
            element truss [expr {$base + 1}] [expr {$base + 1}] [expr {$base + 2}] 1.0 1 -rho 1.0
            element truss [expr {$base + 2}] [expr {$base + 2}] [expr {$base + 3}] 1.0 1 -rho 1.0
            element truss [expr {$base + 3}] [expr {$base + 3}] [expr {$base + 4}] 1.0 1 -rho 1.0
            timeSeries Constant [expr {$p + 1}]
            pattern Plain [expr {$p + 1}] [expr {$p + 1}] [list load [expr {$base + 4}] 35.0 0.0]
        }
    }
}

constraints Transformation
if {$is_mp} {
    numberer ParallelRCM
    system MPIDiagonal
} else {
    numberer Plain
    system Diagonal
}
test NormDispIncr 1.0e-12 1
algorithm Linear
%(integrator_cmd)s
analysis Transient

set loose_tag 9000
proc start_anew {} {
    global is_mp loose_tag
    if {$is_mp} { return }
    incr loose_tag
    node $loose_tag 1000.0 0.0
    fix $loose_tag 0 1
    mass $loose_tag 1.0 1.0
}

set out_prefix "%(out_prefix)s"
set out_file [expr {$is_mp ? "${out_prefix}_rank${pid}.txt" : "${out_prefix}_serial.txt"}]
set fd [open $out_file w]
set last_p [expr {$target_np - 1}]
set last_attach [expr {$target_np == 2 ? 12 : (10 * $last_p + 2)}]

for {set step 1} {$step <= 15} {incr step} {
    if {$step == 6} {
        if {!$is_mp} {
            node 50 4.0 0.0
            fix 50 0 1
            element truss 501 4 50 1.0 2 -rho 1.0
            element truss 502 50 $last_attach 1.0 2 -rho 1.0
            lappend tracked_nodes 50
            if {$target_np >= 3} {
                remove element 4
            }
        } else {
            if {$pid == 0} {
                node 50 4.0 0.0
                fix 50 0 1
                element truss 501 4 50 1.0 2 -rho 1.0
                lappend tracked_nodes 50
            } elseif {$pid == $last_p} {
                node 50 4.0 0.0
                fix 50 0 1
                element truss 502 50 $last_attach 1.0 2 -rho 1.0
            } elseif {$pid == 1 && $target_np >= 3} {
                remove element 4
                remove node 4
            } else {
                domainChange
            }
        }
        start_anew
    } elseif {$step == 11} {
        if {!$is_mp} {
            remove element 502
        } else {
            if {$pid == $last_p} {
                remove element 502
                remove node 50
            } else {
                domainChange
            }
        }
        start_anew
    }

    set ok [analyze 1 $dt]
    if {$ok != 0} {
        puts stderr "ERROR analyze failed step=$step ok=$ok pid=$pid"
        close $fd
        exit 3
    }
    foreach n $tracked_nodes {
        set u [nodeDisp $n 1]
        set a [nodeAccel $n 1]
        puts $fd [format "%%d %%d %%.17g %%.17g" $step $n $u $a]
    }
}
close $fd
wipe
exit 0
"""


def _parse_records(paths):
    """Parse (step, node) -> (u, a) records from one or more rank output files.
    Shared nodes reported by multiple ranks must agree across ranks too."""
    out = {}
    for p in paths:
        for line in Path(p).read_text(encoding="utf-8").splitlines():
            parts = line.split()
            if len(parts) != 4:
                continue
            key = (int(parts[0]), int(parts[1]))
            val = (float(parts[2]), float(parts[3]))
            if key in out:
                u0, a0 = out[key]
                assert abs(u0 - val[0]) <= 1.0e-12 * max(1.0, abs(u0)), (
                    f"Rank disagreement on disp at step={key[0]} node={key[1]}: {u0} vs {val[0]}"
                )
                assert abs(a0 - val[1]) <= 1.0e-12 * max(1.0, abs(a0)), (
                    f"Rank disagreement on accel at step={key[0]} node={key[1]}: {a0} vs {val[1]}"
                )
            else:
                out[key] = val
    return out


def _run_pair(tmp_path: Path, mode: str, np_ranks: int, integ_key: str, mp_exe=None, ser_exe=None):
    mp_bin = mp_exe or MP_EXE
    ser_bin = ser_exe or SER_EXE
    integ_cmd, dt = INTEGRATOR_SPECS[integ_key]
    tmpl = _NEIGHBOR_SWITCH_TCL if mode == "e" else _CHAIN_TCL
    out_prefix = (tmp_path / f"{mode}_np{np_ranks}_{integ_key}").as_posix()

    ser_tcl = tmp_path / f"{mode}_np{np_ranks}_{integ_key}_ser.tcl"
    ser_tcl.write_text(
        tmpl % {"is_mp": 0, "np": np_ranks, "mode": mode, "dt": dt, "integrator_cmd": integ_cmd, "out_prefix": out_prefix},
        encoding="utf-8",
    )
    rc_s, to_s, out_s = _run_in_job([str(ser_bin), str(ser_tcl)], env=_base_env(ser_bin), timeout=30)
    assert not to_s and rc_s == 0, f"Serial failed ({mode}, np={np_ranks}, {integ_key}, rc={rc_s}):\n{out_s[-1200:]}"

    mp_tcl = tmp_path / f"{mode}_np{np_ranks}_{integ_key}_mp.tcl"
    mp_tcl.write_text(
        tmpl % {"is_mp": 1, "np": np_ranks, "mode": mode, "dt": dt, "integrator_cmd": integ_cmd, "out_prefix": out_prefix},
        encoding="utf-8",
    )
    rc_m, to_m, out_m = _run_in_job(
        [str(MPIEXEC), "-n", str(np_ranks), str(mp_bin), str(mp_tcl)],
        env=_base_env(mp_bin),
        timeout=30,
    )
    assert not to_m, f"MP timed out ({mode}, np={np_ranks}, {integ_key}):\n{out_m[-1200:]}"
    assert rc_m == 0, f"MP failed ({mode}, np={np_ranks}, {integ_key}, rc={rc_m}):\n{out_m[-1200:]}"

    ser_rec = _parse_records([f"{out_prefix}_serial.txt"])
    mp_rec = _parse_records([f"{out_prefix}_rank{r}.txt" for r in range(np_ranks)])
    assert set(ser_rec.keys()) == set(mp_rec.keys()), (
        f"Tracked (step, node) mismatch: ser={len(ser_rec)} mp={len(mp_rec)}"
    )

    u_ser = np.array([ser_rec[k][0] for k in sorted(ser_rec)], dtype=float)
    u_mp = np.array([mp_rec[k][0] for k in sorted(ser_rec)], dtype=float)
    a_ser = np.array([ser_rec[k][1] for k in sorted(ser_rec)], dtype=float)
    a_mp = np.array([mp_rec[k][1] for k in sorted(ser_rec)], dtype=float)

    assert np.all(np.isfinite(u_mp)) and np.all(np.isfinite(a_mp)), "Non-finite MP output"
    u_scale = max(float(np.max(np.abs(u_ser))), 1.0e-30)
    a_scale = max(float(np.max(np.abs(a_ser))), 1.0e-30)
    u_rel = float(np.max(np.abs(u_mp - u_ser))) / u_scale
    a_rel = float(np.max(np.abs(a_mp - a_ser))) / a_scale
    return u_rel, a_rel, mp_rec


# ci-coverage: local-only -- needs OpenSeesMP, mpiexec, and OpenSees
@needs_mp
@pytest.mark.parametrize("np_ranks", [2, 3, 4])
@pytest.mark.parametrize("mode", ["a", "b", "c", "d", "e", "f", "g", "h"])
def test_mpidiagonal_second_setup_cdl(tmp_path, mode, np_ranks):
    """CentralDifferenceLadruno across all 8 second-setup cases (a..h) and 2, 3, 4 ranks."""
    u_rel, a_rel, _ = _run_pair(tmp_path, mode, np_ranks, "CDL")
    assert u_rel < 1.0e-10, f"CDL mode={mode} np={np_ranks} disp rel={u_rel:.3e}"
    assert a_rel < 1.0e-10, f"CDL mode={mode} np={np_ranks} accel rel={a_rel:.3e}"


# ci-coverage: local-only -- needs OpenSeesMP, mpiexec, and OpenSees
@needs_mp
@pytest.mark.parametrize("np_ranks", [2, 3, 4])
@pytest.mark.parametrize("mode", ["a", "c", "g"])
@pytest.mark.parametrize("integ_key", ["ExplicitBathe", "SMS", "SMSConsistent"])
def test_mpidiagonal_second_setup_other_integrators(tmp_path, integ_key, mode, np_ranks):
    """ExplicitBathe, CentralDifferenceSMS, and CentralDifferenceSMSConsistent for cases a, c, g."""
    u_rel, a_rel, _ = _run_pair(tmp_path, mode, np_ranks, integ_key)
    assert u_rel < 1.0e-10, f"{integ_key} mode={mode} np={np_ranks} disp rel={u_rel:.3e}"
    assert a_rel < 1.0e-10, f"{integ_key} mode={mode} np={np_ranks} accel rel={a_rel:.3e}"


# ci-coverage: local-only -- needs OpenSeesMP, mpiexec, and OpenSees
@needs_mp
@pytest.mark.parametrize("np_ranks", [2, 3])
@pytest.mark.parametrize("mode", ["i", "j"])
def test_mpidiagonal_reissued_system_in_running_analysis(tmp_path, mode, np_ranks):
    """Point 4 of #1161: `system MPIDiagonal` given again in a running analysis,
    alone (mode i) and together with a new element (mode j), across 2 and 3 ranks."""
    u_rel, a_rel, _ = _run_pair(tmp_path, mode, np_ranks, "CDL")
    assert u_rel < 1.0e-10, f"reissued system mode={mode} np={np_ranks} disp rel={u_rel:.3e}"
    assert a_rel < 1.0e-10, f"reissued system mode={mode} np={np_ranks} accel rel={a_rel:.3e}"


# ci-coverage: local-only -- needs OpenSeesMP, mpiexec, and OpenSees
@needs_mp
@pytest.mark.parametrize("np_ranks", [2, 3, 4])
def test_mpidiagonal_steady_control(tmp_path, np_ranks):
    """Control without a model change matches serial Diagonal to rel < 1e-10."""
    u_rel, a_rel, _ = _run_pair(tmp_path, "steady", np_ranks, "CDL")
    assert u_rel < 1.0e-10, f"steady np={np_ranks} disp rel={u_rel:.3e}"
    assert a_rel < 1.0e-10, f"steady np={np_ranks} accel rel={a_rel:.3e}"
