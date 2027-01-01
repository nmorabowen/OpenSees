# Classic Tcl: forceBeamColumnThermal accepts a state only if its sections carry the forces of the
# member (#1754, see tests/test_wp1754_thermal_section_balance.py). In 2-D and in 3-D:
#
# 1. Clamped member, heated by 400 degrees in two steps: each section carries -E A alpha T.
# 2. Free member, heated the same way: it gets longer and no section carries anything.
# 3. Cantilever of 3 m with a bilinear section, tip load to 1.5 times the yield moment and then
#    down by 10 %: the step fails, or the section at the support carries the moment of statics.
# Terminal marker: "WP1754_THERMAL_SECTION_BALANCE: PASS" or "... FAIL".

set nFail 0
set nCheck 0

proc check {ok what} {
    global nFail nCheck
    incr nCheck
    if {$ok} { puts "PASS $what" } else { puts "FAIL $what"; incr nFail }
}

proc space {ndm clamped} {
    wipe
    if {$ndm == 2} {
        model BasicBuilder -ndm 2 -ndf 3
        node 1 0. 0.
        node 2 3. 0.
        fix 1 1 1 1
        if {$clamped} { fix 2 1 1 1 }
        geomTransf Linear 1
    } else {
        model BasicBuilder -ndm 3 -ndf 6
        node 1 0. 0. 0.
        node 2 3. 0. 0.
        fix 1 1 1 1 1 1 1
        if {$clamped} { fix 2 1 1 1 1 1 1 }
        geomTransf Linear 1 0. 0. 1.
    }
}

proc go {} {
    constraints Plain
    numberer Plain
    system FullGeneral
    test NormUnbalance 1.e-6 60 0
    algorithm Newton
    integrator LoadControl 1.
    analysis Static
}

set E 2.e8
set alpha 1.2e-5
foreach ndm {2 3} {
    foreach clamped {1 0} {
        space $ndm $clamped
        if {$clamped} {
            # a free node, so that there is something to solve
            uniaxialMaterial Elastic 9 1.
            if {$ndm == 2} { node 3 9. 0.; fix 3 0 1 1; node 4 9. 0.; fix 4 1 1 1
            } else { node 3 9. 0. 0.; fix 3 0 1 1 1 1 1; node 4 9. 0. 0.; fix 4 1 1 1 1 1 1 }
            element zeroLength 9 3 4 -mat 9 -dir 1
        }
        uniaxialMaterial ElasticThermal 1 $E $alpha
        set fibres {
            foreach y {-0.15 -0.05 0.05 0.15} { foreach z {-0.05 0.05} { fiber $y $z 0.01 1 } }
        }
        if {$ndm == 2} { section FiberThermal 1 $fibres } else { section FiberThermal 1 -GJ 1.e4 $fibres }
        element forceBeamColumnThermal 1 1 2 5 1 1
        pattern Plain 1 Linear { eleLoad -ele 1 -type -beamThermal 200. -0.25 200. 0.25 }
        go
        foreach t {200. 400.} {
            set rc [analyze 1]
            set right [expr {$clamped ? -$E*0.08*$alpha*$t : 0.}]
            set worst 0.
            foreach s {1 2 3 4 5} {
                set n [lindex [eleResponse 1 section $s force] 0]
                set worst [expr {max($worst, abs($n - $right))}]
            }
            check [expr {$rc == 0 && $worst < 1.}] "$ndm-D clamped $clamped, $t degrees: rc $rc, N off by $worst of $right"
            if {!$clamped} {
                set u [nodeDisp 2 1]
                check [expr {abs($u - $alpha*$t*3.) < 1.e-9}] "$ndm-D free, $t degrees: elongation $u"
            }
        }
    }

    space $ndm 0
    uniaxialMaterial Steel01 1 6. 30. 0.02
    uniaxialMaterial Elastic 2 1.e5
    if {$ndm == 2} { section Aggregator 1 2 P 1 Mz } else { section Aggregator 1 2 P 1 Mz 1 My 2 T }
    element forceBeamColumnThermal 1 1 2 5 1 1
    timeSeries Path 1 -time {0. 1. 2. 3. 4. 5.} -values {0. 2. 2.5 3. 2.7 2.7}
    pattern Plain 1 1 { eval "load 2 0. 1. [lrange {0. 0. 0. 0.} 0 [expr {$ndm == 2 ? 0 : 3}]]" }
    go
    for {set k 1} {$k <= 4} {incr k} {
        if {[analyze 1] != 0} { break }
        set m [lindex [eleResponse 1 section 1 force] 1]
        set right [expr {3.*[lindex {0. 2. 2.5 3. 2.7} $k]}]
        check [expr {abs($m - $right) < 1.e-6}] "$ndm-D tip load, step $k: section $m, statics $right"
    }
    check [expr {$k >= 4}] "$ndm-D tip load: the way up is solved"
}

puts "checks $nCheck, failed $nFail"
puts "WP1754_THERMAL_SECTION_BALANCE: [expr {$nFail == 0 && $nCheck >= 18 ? {PASS} : {FAIL}}]"
