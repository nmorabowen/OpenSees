# Classic Tcl: eleLoad refuses a trapezoidal/partial 3-D -beamUniform on an
# element that would drop it (see tests/test_eleload_refuse_dropped_partial.py).
#
# Elements between fixed nodes, so the reactions sum to minus the resultant.
# Terminal marker: "ELELOAD_REFUSE_DROPPED_PARTIAL: PASS" or "... FAIL".
# OpenSees exits 0 on a Tcl error, so only the marker proves the deck ran.

set nFail 0
set nCheck 0
set L 2.0

proc check {ok what} {
    global nFail nCheck
    incr nCheck
    if {$ok} { puts "PASS $what" } else { puts "FAIL $what"; incr nFail }
}

# element k+1 of type [lindex $types k] on its own pair of fixed nodes, along x
proc build {types} {
    global L
    wipe
    model BasicBuilder -ndm 3 -ndf 6
    geomTransf Linear 1 0. 0. 1.
    geomTransf Corotational 2 0. 0. 1.
    section Elastic 1 1.0e6 1.0 1.0 1.0 1.0e6 1.0
    section Elastic 2 1.0e6 1.0 1.0 1.0 1.0e6 1.0 0.8 0.8
    beamIntegration Lobatto 1 1 5
    beamIntegration Lobatto 2 2 5
    timeSeries Linear 1
    set tag 0
    foreach type $types {
        set i [expr {2*$tag + 1}]
        set j [expr {2*$tag + 2}]
        node $i 0. [expr {5.0*$tag}] 0.
        node $j $L [expr {5.0*$tag}] 0.
        fix $i 1 1 1 1 1 1
        fix $j 1 1 1 1 1 1
        incr tag
        switch $type {
            elasticBeamColumn { element $type $tag $i $j 1.0 1.0e6 1.0e6 1.0 1.0 1.0 1 }
            timoshenkoBeamColumn { element $type $tag $i $j 1 2 }
            default { element $type $tag $i $j 1 1 }
        }
    }
}

# {Fx Fy Fz} carried by the supports
proc resultant {} {
    constraints Plain
    numberer Plain
    system BandGeneral
    test NormUnbalance 1e-9 50 0
    algorithm Newton
    integrator LoadControl 1.0
    analysis Static
    if {[analyze 1] != 0} { return {nan nan nan} }
    reactions
    set out {}
    foreach dof {1 2 3} {
        set sum 0.0
        foreach n [getNodeTags] { set sum [expr {$sum - [nodeReaction $n $dof]}] }
        lappend out $sum
    }
    return $out
}

proc near {got exact} {
    foreach g $got e $exact { if {!(abs($g - $e) < 1.0e-8)} { return 0 } }
    return 1
}

set refused {
    {0 0 0 0.0 1.0 10 -4 6}
    {3 -2 5 0.25 0.75}
    {3 -2 5 0.2 0.7 8 5 -4}
}

foreach type {mixedBeamColumn elasticForceBeamColumn dispBeamColumnWithSensitivity
              timoshenkoBeamColumn} {
    foreach values $refused {
        build $type
        pattern Plain 1 1 {
            set rc [catch {eval eleLoad -ele 1 -type -beamUniform $values}]
            set left [llength [getEleLoadTags 1]]
            eleLoad -ele 1 -type -beamUniform 3 -2 5
        }
        check [expr {$rc == 1 && $left == 0}] "$type refuses {$values}: rc $rc, loads left $left"
        set F [resultant]
        check [near $F {10.0 6.0 -4.0}] "$type then carries the uniform load: $F"
    }
    build $type
    pattern Plain 1 1 { eleLoad -ele 1 -type -beamUniform 3 -2 5 0.0 1.0 3 -2 5 }
    set F [resultant]
    check [near $F {10.0 6.0 -4.0}] "$type uniform, 8 values: $F"
}

# one bad element refuses the whole command
foreach select {{-ele 1 2 3} {-range 1 3}} {
    build {elasticBeamColumn forceBeamColumn mixedBeamColumn}
    pattern Plain 1 1 {
        set rc [catch {eval eleLoad $select -type -beamUniform 0 0 0 0.0 1.0 10 -4 6}]
    }
    set left [llength [getEleLoadTags 1]]
    check [expr {$rc == 1 && $left == 0}] "mixed list $select: rc $rc, loads left $left"
}

# supported elements still carry it
foreach type {elasticBeamColumn dispBeamColumn forceBeamColumn ladrunoDispBeamColumn
              ladrunoForceBeamColumn} {
    build $type
    pattern Plain 1 1 { eleLoad -ele 1 -type -beamUniform 0 0 0 0.0 1.0 10 -4 6 }
    set F [resultant]
    check [near $F {6.0 10.0 -4.0}] "$type carries the trapezoid: $F"
}

if {$nFail == 0 && $nCheck == 35} {
    puts "ELELOAD_REFUSE_DROPPED_PARTIAL: PASS"
} else {
    puts "ELELOAD_REFUSE_DROPPED_PARTIAL: FAIL ($nFail of $nCheck checks)"
}
