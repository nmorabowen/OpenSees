# Classic Tcl: DDM sensitivity to the parameters of element loads (#1674, see tests/test_wp1674_ddm_element_loads.py).
#
# Tip deflection of a cantilever: closed forms of beam theory, at load factor 1.6.
# Terminal marker: "WP1674_DDM_ELEMENT_LOADS: PASS" or "... FAIL".
# OpenSees exits 0 on a Tcl error, so only the marker proves the deck ran.

reliability       ;# classic Tcl has no sensitivityAlgorithm without it

set nFail 0
set nCheck 0
set L 3.0
set EI [expr {2.5e7 * 6.75e-4}]

proc check {name got want} {
    global nFail nCheck
    incr nCheck
    if {abs($got - $want) <= 1e-9 * abs($want)} {
        puts "PASS $name"
    } else {
        puts "FAIL $name: $got, not $want"
        incr nFail
    }
}

# deflection of the tip under a unit load at s
proc influence {s} {
    global L EI
    return [expr {$s * $s * (3.0 * $L - $s) / (6.0 * $EI)}]
}

proc sensitivity {ele load name} {
    global L
    wipe
    model BasicBuilder -ndm 2 -ndf 3
    node 1 0. 0.
    node 2 $L 0.
    fix 1 1 1 1
    geomTransf Linear 1
    if {$ele eq "timoshenkoBeamColumn"} {
        section Elastic 1 2.5e7 0.09 6.75e-4 1.0e7 0.8
    } else {
        section Elastic 1 2.5e7 0.09 6.75e-4
    }
    if {$ele eq "elasticBeamColumn"} {
        element $ele 1 1 2 0.09 2.5e7 6.75e-4 1
    } else {
        element $ele 1 1 2 5 1 1
    }
    timeSeries Linear 1
    pattern Plain 1 1 {
        eval eleLoad -ele 1 -type $load
    }
    parameter 1 loadPattern 1 elementLoad 1 [lindex $name 0]
    foreach other [lrange $name 1 end] {
        addToParameter 1 loadPattern 1 elementLoad 1 $other
    }
    constraints Plain
    numberer Plain
    system FullGeneral
    test NormUnbalance 1e-10 20 0
    algorithm Newton
    integrator LoadControl 0.8
    analysis Static
    sensitivityAlgorithm -computeAtEachStep
    if {[analyze 2] != 0} { return "analyze failed" }
    return [sensNodeDisp 2 2 1]
}

set a [expr {0.25 * $L}]
set b [expr {0.75 * $L}]
set p [expr {0.4 * $L}]
# integral of the influence from a to b
set span [expr {(($b**3 - $a**3) * $L - ($b**4 - $a**4) / 4.0) / (6.0 * $EI)}]

foreach ele {elasticBeamColumn dispBeamColumn} {
    check "$ele uniform wy" [sensitivity $ele {-beamUniform -10. 0.} wy] [expr {1.6 * $L**4 / (8.0 * $EI)}]
    check "$ele point P" [sensitivity $ele {-beamPoint -10. 0.4} P] [expr {1.6 * [influence $p]}]
    check "$ele point x" [sensitivity $ele {-beamPoint -10. 0.4} x] \
        [expr {1.6 * -10.0 * $L * (6.0 * $L * $p - 3.0 * $p * $p) / (6.0 * $EI)}]
    check "$ele partial wy" [sensitivity $ele {-beamUniform -10. 0. 0.25 0.75} wy] [expr {1.6 * $span}]
    check "$ele partial wya and wyb" [sensitivity $ele {-beamUniform -10. 0. 0.25 0.75} {wya wyb}] \
        [expr {1.6 * $span}]
    check "$ele partial aOverL" [sensitivity $ele {-beamUniform -10. 0. 0.25 0.75} aOverL] \
        [expr {1.6 * 10.0 * $L * [influence $a]}]
    check "$ele partial bOverL" [sensitivity $ele {-beamUniform -10. 0. 0.25 0.75} bOverL] \
        [expr {1.6 * -10.0 * $L * [influence $b]}]
}

# the force-based beam: 5 Lobatto points, M(x) (L - x) / E I
proc lobatto {moment} {
    global L EI
    set sum 0.0
    set r [expr {sqrt(3.0 / 7.0)}]
    foreach xi [list -1.0 -$r 0.0 $r 1.0] w [list 0.1 [expr {49.0/90.0}] [expr {32.0/45.0}] [expr {49.0/90.0}] 0.1] {
        set x [expr {$L * (1.0 + $xi) / 2.0}]
        set sum [expr {$sum + $w * $L / 2.0 * ($L - $x) * [$moment $x] / $EI}]
    }
    return $sum
}
proc pos {v} { return [expr {$v > 0.0 ? $v : 0.0}] }
proc momentW {x} { global a b; return [expr {([pos [expr {$b - $x}]]**2 - [pos [expr {$a - $x}]]**2) / 2.0}] }
proc momentB {x} { global b L; return [expr {-10.0 * $L * [pos [expr {$b - $x}]]}] }
set ele forceBeamColumn
check "$ele partial wy" [sensitivity $ele {-beamUniform -10. 0. 0.25 0.75} wy] [expr {1.6 * [lobatto momentW]}]
check "$ele partial bOverL" [sensitivity $ele {-beamUniform -10. 0. 0.25 0.75} bOverL] [expr {1.6 * [lobatto momentB]}]

# left out by the element: a warning and 0
check "timoshenkoBeamColumn" [expr {1.0 + [sensitivity timoshenkoBeamColumn {-beamUniform -10. 0.} wy]}] 1.0

if {$nFail == 0 && $nCheck == 17} {
    puts "WP1674_DDM_ELEMENT_LOADS: PASS ($nCheck checks)"
} else {
    puts "WP1674_DDM_ELEMENT_LOADS: FAIL ($nFail of $nCheck checks)"
}
