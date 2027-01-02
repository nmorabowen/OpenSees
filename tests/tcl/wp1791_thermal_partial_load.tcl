# Classic Tcl: forceBeamColumnThermal and dispBeamColumnThermal carry a partial or trapezoidal uniform
# load in 2-D (#1791, see tests/test_wp1791_thermal_partial_load.py).
#
# Cantilever of 4 m, elastic. The reactions follow from statics, also in a fire:
# 1. 3 kN/m from L/4 to 3L/4: shear 6, moment 12.
# 2. 2 to 6 kN/m along the member from 1 m to 4 m, with 1 to 3 kN/m along the axis: shear 12, moment 33, axial 6.
# 3. Both loads at once.
# Terminal marker: "WP1791_THERMAL_PARTIAL_LOAD: PASS" or "... FAIL".

set nFail 0
set nCheck 0

proc check {ok what} {
    global nFail nCheck
    incr nCheck
    if {$ok} { puts "PASS $what" } else { puts "FAIL $what"; incr nFail }
}

set middle {-3. 0. 0.25 0.75}
set slope {-2. 1. 0.25 1. -6. 3.}
foreach type {forceBeamColumnThermal dispBeamColumnThermal} {
    foreach {name loads N V M} [list middle [list $middle] 0. 6. 12.  slope [list $slope] 6. 12. 33. \
                                     both [list $middle $slope] 6. 18. 45.] {
        foreach order {load fire} {
            wipe
            model BasicBuilder -ndm 2 -ndf 3
            node 1 0. 0.
            node 2 4. 0.
            fix 1 1 1 1
            geomTransf Linear 1
            uniaxialMaterial ElasticThermal 1 2.e8 1.2e-5
            section FiberThermal 1 { patch rect 1 12 1 -0.2 -0.1 0.2 0.1 }
            element $type 1 1 2 5 1 1
            # the first of the two comes at time 1, the other at time 2
            timeSeries Path 1 -time {0. 1. 9.} -values {0. 1. 1.}
            timeSeries Path 2 -time {0. 1. 2. 9.} -values {0. 0. 1. 1.}
            if {$order eq "load"} { set s {1 2} } else { set s {2 1} }
            set rc 0
            pattern Plain 1 [lindex $s 0] {
                foreach load $loads { incr rc [catch {eval eleLoad -ele 1 -type -beamUniform $load}] }
            }
            pattern Plain 2 [lindex $s 1] { eleLoad -ele 1 -type -beamThermal 300. -0.2 100. 0.2 }
            constraints Plain
            numberer Plain
            system FullGeneral
            test NormUnbalance 1.e-7 20 0
            algorithm Newton
            integrator LoadControl 1.
            analysis Static
            foreach time {1 2} {
                incr rc [analyze 1]
                reactions
                set f [expr {$order eq "load" || $time == 2}]
                set worst 0.
                foreach dof {1 2 3} wanted [list [expr {-$N}] $V $M] {
                    set worst [expr {max($worst, abs([nodeReaction 1 $dof] - $f*$wanted))}]
                }
                check [expr {$rc == 0 && $worst < 1.e-6}] "$type, $name, $order first, time $time: rc $rc, off by $worst"
            }
        }
    }
}

puts "checks $nCheck, failed $nFail"
puts "WP1791_THERMAL_PARTIAL_LOAD: [expr {$nFail == 0 && $nCheck == 24 ? {PASS} : {FAIL}}]"
