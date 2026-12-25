# Classic Tcl: a full-span (aL=0, bL=1) 3-D trapezoidal `-beamUniform` keeps its end values.
#
# The classic-Tcl eleLoad built a Beam3dPartialUniformLoad only when aL > 0 or
# bL < 1, so a full-span trapezoid became a Beam3dUniformLoad of the START
# values, silently. Oracle: cantilever of length L along x (local y = global Y,
# local z = global Z), fixed at node 1; reactions of a load w(x) = a + (b-a)x/L
# are fixed by statics: force (a+b)L/2, moment about the support L^2 (a+2b)/6.
# A full-span UNIFORM load must still be a Beam3dUniformLoad: mixedBeamColumn
# accepts that class only (eleLoad refuses a partial load on it), so it checks the type.
# Terminal marker: "BEAM3D_FULL_SPAN_TRAPEZOID: PASS" or "... FAIL (n checks)".
# OpenSees.exe exits 0 on a Tcl error, so only the marker proves the deck ran.

set nFail 0
set nCase 0
set L 2.0

# w = {wy wz wx} at the start, wEnd the same at the free end, args the eleLoad values
proc run {eleType label w wEnd args} {
    global nFail nCase L
    incr nCase
    wipe
    model BasicBuilder -ndm 3 -ndf 6
    node 1 0. 0. 0.
    node 2 $L 0. 0.
    fix 1 1 1 1 1 1 1
    geomTransf Linear 1 0. 0. 1.
    section Elastic 1 1.0e6 1.0 1.0 1.0 1.0e6 1.0
    beamIntegration Lobatto 1 1 5
    if {$eleType eq "elasticBeamColumn"} {
        element elasticBeamColumn 1 1 2 1.0 1.0e6 1.0e6 1.0 1.0 1.0 1
    } else {
        element $eleType 1 1 2 1 1
    }
    timeSeries Linear 1
    pattern Plain 1 1 { eval eleLoad -ele 1 -type -beamUniform $args }
    constraints Plain
    numberer Plain
    system BandGeneral
    # NormUnbalance, not NormDispIncr: an axial element load puts nothing on the
    # free node of a forceBeamColumn until it iterates, so a zero increment would
    # pass out of equilibrium
    test NormUnbalance 1e-9 20 0
    algorithm Newton
    integrator LoadControl 1.0
    analysis Static
    if {[analyze 1] != 0} {
        puts "FAIL $eleType $label: analyze failed"
        incr nFail
        return
    }
    reactions
    foreach c {0 1 2} {
        set a [lindex $w $c]
        set b [lindex $wEnd $c]
        set F($c) [expr {($a + $b)*$L/2.0}]
        set M($c) [expr {$L*$L*($a + 2.0*$b)/6.0}]
    }
    # Rx Ry Rz Mx My Mz at node 1; c = 0 (wy), 1 (wz), 2 (wx)
    set exact [list [expr {-$F(2)}] [expr {-$F(0)}] [expr {-$F(1)}] 0.0 $M(1) [expr {-$M(0)}]]
    set got {}
    set ok 1
    foreach dof {1 2 3 4 5 6} r $exact {
        set v [nodeReaction 1 $dof]
        lappend got $v
        if {abs($v - $r) > 1.0e-8} { set ok 0 }
    }
    if {$ok} {
        puts "PASS $eleType $label"
    } else {
        puts "FAIL $eleType $label: reactions $got, exact $exact"
        incr nFail
    }
}

foreach e {elasticBeamColumn dispBeamColumn forceBeamColumn} {
    #   label        start          end           wy  wz  wx  aL  bL  wyb wzb wxb
    run $e wy-up     {0 0 0}   {10 0 0}    0  0 0 0.0 1.0  10 0 0
    run $e wy-down   {10 0 0}  {0 0 0}    10  0 0 0.0 1.0   0 0 0
    run $e wz-up     {0 0 0}   {0 10 0}    0  0 0 0.0 1.0   0 10 0
    run $e wz-down   {0 10 0}  {0 0 0}     0 10 0 0.0 1.0   0 0 0
    run $e wx-up     {0 0 0}   {0 0 10}    0  0 0 0.0 1.0   0 0 10
    run $e wx-down   {0 0 10}  {0 0 0}     0  0 10 0.0 1.0  0 0 0
    run $e all-mixed {2 -3 1}  {8 5 4}     2 -3 1 0.0 1.0   8 5 4
    run $e uniform8  {3 -2 5}  {3 -2 5}    3 -2 5 0.0 1.0   3 -2 5
    run $e short     {3 -2 5}  {3 -2 5}    3 -2 5
}
run mixedBeamColumn uniform8 {3 -2 5} {3 -2 5}  3 -2 5 0.0 1.0 3 -2 5
run mixedBeamColumn short    {3 -2 5} {3 -2 5}  3 -2 5

if {$nFail == 0 && $nCase == 29} {
    puts "BEAM3D_FULL_SPAN_TRAPEZOID: PASS"
} else {
    puts "BEAM3D_FULL_SPAN_TRAPEZOID: FAIL ($nFail checks, $nCase cases)"
}
