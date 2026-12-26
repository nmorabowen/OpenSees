# Classic Tcl: eleLoad refuses -selfWeight on an element that has a density and
# would drop it (see tests/test_eleload_refuse_dropped_selfweight.py, #1527).
#
# Every node is fixed, so the reactions sum to minus the load.
# Terminal marker: "ELELOAD_REFUSE_DROPPED_SELFWEIGHT: PASS" or "... FAIL".
# OpenSees exits 0 on a Tcl error, so only the marker proves the deck ran.

set nFail 0
set nCheck 0

proc check {ok what} {
    global nFail nCheck
    incr nCheck
    if {$ok} { puts "PASS $what" } else { puts "FAIL $what"; incr nFail }
}

# minus the sum of the vertical reactions
proc vertical {} {
    constraints Plain
    numberer Plain
    system FullGeneral
    test NormUnbalance 1e-6 20 0
    algorithm Newton
    integrator LoadControl 1.0
    analysis Static
    if {[analyze 1] != 0} { return nan }
    reactions
    set sum 0.0
    foreach n [getNodeTags] { set sum [expr {$sum - [nodeReaction $n 3]}] }
    return $sum
}

proc near {got exact} { expr {abs($got - $exact) < 1.0e-8} }

# ---- beams: refused; the weight per length as -beamUniform is carried
foreach type {elasticBeamColumn dispBeamColumn forceBeamColumn LadrunoForceBeamColumn} {
    wipe
    model BasicBuilder -ndm 3 -ndf 6
    node 1 0. 0. 0.
    node 2 2. 0. 0.
    fix 1 1 1 1 1 1 1
    fix 2 1 1 1 1 1 1
    geomTransf Linear 1 0. 0. 1.
    section Elastic 1 1.0e6 1.0 1.0 1.0 1.0e6 1.0
    beamIntegration Lobatto 1 1 5
    if {$type eq "elasticBeamColumn"} {
        element $type 1 1 2 1.0 1.0e6 1.0e6 1.0 1.0 1.0 1 -mass 2.4
    } else {
        element $type 1 1 2 1 1 -mass 2.4
    }
    timeSeries Linear 1
    pattern Plain 1 1 {
        set rc [catch {eleLoad -ele 1 -type -selfWeight 0. 0. -9.81}]
        set left [llength [getEleLoadTags 1]]
        eleLoad -ele 1 -type -beamUniform 0. [expr {-2.4*9.81}]
    }
    check [expr {$rc == 1 && $left == 0}] "$type refuses: rc $rc, loads left $left"
    set F [vertical]
    check [near $F [expr {-2.4*9.81*2.0}]] "$type carries -beamUniform: $F"
}

# ---- brick (1), truss (2) and spring (3): the truss refuses the whole command
wipe
model BasicBuilder -ndm 3 -ndf 3
set n 0
foreach z {0. 1.} { foreach {x y} {0. 0. 2. 0. 2. 2. 0. 2.} { node [incr n] $x $y $z } }
node 9 0. 9. 0.
node 10 2. 9. 0.
node 11 2. 9. 0.
for {set i 1} {$i <= 11} {incr i} { fix $i 1 1 1 }
nDMaterial ElasticIsotropic 1 2.5e7 0.2 2.4
uniaxialMaterial Elastic 1 1.0e6
element stdBrick 1 1 2 3 4 5 6 7 8 1 0. 0. [expr {-2.4*9.81}]
element truss 2 9 10 1.0 1 -rho 2.4
element zeroLength 3 10 11 -mat 1 -dir 1
timeSeries Linear 1
pattern Plain 1 1 {
    set rc1 [catch {eleLoad -ele 1 2 3 -type -selfWeight 0. 0. 1.}]
    set rc2 [catch {eleLoad -range 1 3 -type -selfWeight 0. 0. 1.}]
    set left [llength [getEleLoadTags 1]]
    set rc3 [catch {eleLoad -ele 1 3 -type -selfWeight 0. 0. 1.}]
}
check [expr {$rc1 == 1 && $rc2 == 1 && $left == 0}] "mixed list: rc $rc1 $rc2, loads left $left"
set F [vertical]
check [expr {$rc3 == 0 && [near $F [expr {-2.4*9.81*4.0}]]}] "brick and spring: rc $rc3, load $F"

if {$nFail == 0 && $nCheck == 10} {
    puts "ELELOAD_REFUSE_DROPPED_SELFWEIGHT: PASS"
} else {
    puts "ELELOAD_REFUSE_DROPPED_SELFWEIGHT: FAIL ($nFail of $nCheck checks)"
}
