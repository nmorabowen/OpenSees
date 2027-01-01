# Classic Tcl: updateParameter on the ends of a partial -beamUniform (#1650, see
# tests/test_wp1650_param_partial_load.py).
#
# Cantilever of 3 m with 10 kN/m from 0.5 L to L: shear and moment at the clamp from statics.
# Terminal marker: "WP1650_PARAM_PARTIAL_LOAD: PASS" or "... FAIL".
# OpenSees exits 0 on a Tcl error, so only the marker proves the deck ran.

set nFail 0
set nCheck 0
set up 1.0000000000000002

proc check {ok what} {
    global nFail nCheck
    incr nCheck
    if {$ok} { puts "PASS $what" } else { puts "FAIL $what"; incr nFail }
}

# parameter 1 is aOverL, 2 is bOverL
proc cantilever {ndm} {
    set E 2.5e7; set G 1.0e7; set A 0.09; set I 6.75e-4; set J 1.1e-3
    wipe
    if {$ndm == 3} {
        model BasicBuilder -ndm 3 -ndf 6
        node 1 0. 0. 0.
        node 2 3. 0. 0.
        fix 1 1 1 1 1 1 1
        geomTransf Linear 1 0. 0. 1.
        element elasticBeamColumn 1 1 2 $A $E $G $J $I $I 1
    } else {
        model BasicBuilder -ndm 2 -ndf 3
        node 1 0. 0.
        node 2 3. 0.
        fix 1 1 1 1
        geomTransf Linear 1
        element elasticBeamColumn 1 1 2 $A $E $I 1
    }
    timeSeries Constant 1
    pattern Plain 1 1 {
        if {$ndm == 3} {
            eleLoad -ele 1 -type -beamUniform -10. 0. 0. 0.5 1.0
        } else {
            eleLoad -ele 1 -type -beamUniform -10. 0. 0.5 1.0
        }
    }
    parameter 1 loadPattern 1 elementLoad 1 aOverL
    parameter 2 loadPattern 1 elementLoad 1 bOverL
    constraints Plain
    numberer Plain
    system FullGeneral
    test NormUnbalance 1e-9 20 0
    algorithm Newton
    integrator LoadControl 1.0
    analysis Static
}

# 1 when analyze works and the clamp carries 10 kN/m from a L to b L
proc carries {ndm a b} {
    if {[analyze 1] != 0} { return 0 }
    reactions
    set V [nodeReaction 1 2]
    set M [nodeReaction 1 [expr {$ndm == 3 ? 6 : 3}]]
    set V0 [expr {30.0 * ($b - $a)}]
    set M0 [expr {$V0 * 1.5 * ($a + $b)}]
    return [expr {abs($V - $V0) < 1e-7 && abs($M - $M0) < 1e-7}]
}

foreach ndm {3 2} {
    foreach {tag value a b} [list 2 0.8 0.5 0.8  2 $up 0.5 1.0  1 -1e-17 0.0 1.0  1 0.7 0.7 1.0] {
        cantilever $ndm
        set rc [catch {updateParameter $tag $value}]
        check [expr {$rc == 0 && [carries $ndm $a $b]}] "$ndm-D parameter $tag to $value"
    }
    foreach {tag value} {2 1.1  1 1.2  1 -0.1} {
        cantilever $ndm
        set rc [catch {updateParameter $tag $value}]
        check [expr {$rc == 1 && [carries $ndm 0.5 1.0]}] "$ndm-D parameter $tag to $value is refused: rc $rc"
    }
    # through a reversed pair, then stopped there
    cantilever $ndm
    updateParameter 2 0.2
    updateParameter 1 0.1
    check [carries $ndm 0.1 0.2] "$ndm-D to 0.1-0.2, through 0.5-0.2"
    updateParameter 1 0.6
    check [expr {[analyze 1] != 0}] "$ndm-D a reversed pair fails the step"
    updateParameter 2 0.8
    check [carries $ndm 0.6 0.8] "$ndm-D and runs again"
}

if {$nFail == 0 && $nCheck == 20} {
    puts "WP1650_PARAM_PARTIAL_LOAD: PASS"
} else {
    puts "WP1650_PARAM_PARTIAL_LOAD: FAIL ($nFail of $nCheck checks)"
}
