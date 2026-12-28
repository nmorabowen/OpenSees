# Classic Tcl: the ends of a partial -beamUniform must be on the member (#1619,
# see tests/test_wp1619_partial_load_position.py).
#
# Cantilever of 3 m with 10 kN/m on its outer half: 15 kN and 33.75 kNm at the clamp.
# Terminal marker: "WP1619_PARTIAL_LOAD_POSITION: PASS" or "... FAIL".
# OpenSees exits 0 on a Tcl error, so only the marker proves the deck ran.

set nFail 0
set nCheck 0
set up 1.0000000000000002

proc check {ok what} {
    global nFail nCheck
    incr nCheck
    if {$ok} { puts "PASS $what" } else { puts "FAIL $what"; incr nFail }
}

proc cantilever {ndm type} {
    set E 2.5e7; set G 1.0e7; set A 0.09; set I 6.75e-4; set J 1.1e-3
    wipe
    if {$ndm == 3} {
        model BasicBuilder -ndm 3 -ndf 6
        node 1 0. 0. 0.
        node 2 3. 0. 0.
        fix 1 1 1 1 1 1 1
        geomTransf Linear 1 0. 0. 1.
        section Elastic 1 $E $A $I $I $G $J
    } else {
        model BasicBuilder -ndm 2 -ndf 3
        node 1 0. 0.
        node 2 3. 0.
        fix 1 1 1 1
        geomTransf Linear 1
        section Elastic 1 $E $A $I
    }
    beamIntegration Lobatto 1 1 5
    if {$type eq "elasticBeamColumn"} {
        if {$ndm == 3} {
            element $type 1 1 2 $A $E $G $J $I $I 1
        } else {
            element $type 1 1 2 $A $E $I 1
        }
    } elseif {$type eq "ElasticTimoshenkoBeam"} {
        if {$ndm == 3} {
            element $type 1 1 2 $E $G $A $J $I $I 0.075 0.075 1
        } else {
            element $type 1 1 2 $E $G $A $I 0.075 1
        }
    } else {
        element $type 1 1 2 1 1
    }
    timeSeries Constant 1
}

# {shear moment} at the clamp
proc clamp {ndm} {
    constraints Plain
    numberer Plain
    system FullGeneral
    test NormUnbalance 1e-9 20 0
    algorithm Newton
    integrator LoadControl 1.0
    analysis Static
    if {[analyze 1] != 0} { return {nan nan} }
    reactions
    return [list [nodeReaction 1 2] [nodeReaction 1 [expr {$ndm == 3 ? 6 : 3}]]]
}

proc near {got exact} {
    foreach g $got e $exact { if {!(abs($g - $e) < 1.0e-7)} { return 0 } }
    return 1
}

# 2-D: wy wx a b; 3-D: wy wz wx a b
proc values {ndm a b} {
    if {$ndm == 3} { return [list -10. 0. 0. $a $b] }
    return [list -10. 0. $a $b]
}

foreach ndm {3 2} {
    foreach type {elasticBeamColumn ElasticTimoshenkoBeam forceBeamColumn dispBeamColumn} {
        foreach {a b exact} [list 0.5 1.0 {15.0 33.75}  0.5 $up {15.0 33.75} \
                                  -1e-16 0.5 {15.0 11.25}  -1e-16 $up {30.0 45.0} \
                                  0.4 0.4 {0.0 0.0}] {
            cantilever $ndm $type
            set rc 1
            pattern Plain 1 1 {
                set rc [catch {eval eleLoad -ele 1 -type -beamUniform [values $ndm $a $b]}]
            }
            set R [clamp $ndm]
            check [expr {$rc == 0 && [near $R $exact]}] "$ndm-D $type $a to $b: $R"
        }
        foreach {a b} {0.5 1.1  -0.1 0.5  0.0 1.1  0.6 0.4} {
            cantilever $ndm $type
            set rc 0
            pattern Plain 1 1 {
                set rc [catch {eval eleLoad -ele 1 -type -beamUniform [values $ndm $a $b]}]
            }
            set left [llength [getEleLoadTags 1]]
            check [expr {$rc == 1 && $left == 0}] "$ndm-D $type refuses $a to $b: rc $rc, left $left"
        }
    }
    # a short load next to the end, 15 kN in all: moving its near end to 0 gives 165 kN
    cantilever $ndm elasticBeamColumn
    set w [expr {-15.0 / ((1.1e-9 - 1.0e-9) * 3.0)}]
    pattern Plain 1 1 {
        eval eleLoad -ele 1 -type -beamUniform [lreplace [values $ndm 1.0e-9 1.1e-9] 0 0 $w]
    }
    set V [lindex [clamp $ndm] 0]
    check [expr {abs($V - 15.0) < 1.0e-6}] "$ndm-D short load next to the end: $V"
    # -beamPoint always refused it
    cantilever $ndm elasticBeamColumn
    set rc 0
    pattern Plain 1 1 {
        set P [expr {$ndm == 3 ? {-10. 0.} : {-10.}}]
        set rc [catch {eval eleLoad -ele 1 -type -beamPoint $P 1.1}]
    }
    set left [llength [getEleLoadTags 1]]
    check [expr {$rc == 1 && $left == 0}] "$ndm-D -beamPoint at 1.1: rc $rc, left $left"
}

if {$nFail == 0 && $nCheck == 76} {
    puts "WP1619_PARTIAL_LOAD_POSITION: PASS"
} else {
    puts "WP1619_PARTIAL_LOAD_POSITION: FAIL ($nFail of $nCheck checks)"
}
