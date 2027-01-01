# 1620: w = g*x without rotations on a skewed quad is a constant shear, |Q| = 5/6*G*h*g at every
# integration point. Run by tests/test_wp1620_mitc4_shear.py.
set failed 0
set E 3.0e7; set nu 0.2; set h 0.3; set g 1.0e-7
set exact [expr {5.0/6.0*$E/2.0/(1.0+$nu)*$h*$g}]
foreach shell {ASDShellQ4 ShellMITC4 ShellMITC4Thermal} {
    wipe
    model basic -ndm 3 -ndf 6
    section ElasticMembranePlateSection 1 $E $nu $h 0.0
    set i 0
    foreach {x y} {0.0 0.0  2.0 0.2  1.7 1.6  0.3 1.2} {
        incr i
        node $i $x $y 0.0
        fix $i 1 1 0 1 1 1
    }
    # a free node on a spring, so that there is an equation
    node 5 0.0 0.0 0.0
    node 6 0.0 0.0 0.0
    fix 5 0 1 1 1 1 1
    fix 6 1 1 1 1 1 1
    uniaxialMaterial Elastic 1 1.0
    element zeroLength 2 5 6 -mat 1 -dir 1
    element $shell 1 1 2 3 4 1
    timeSeries Constant 1
    pattern Plain 1 1 {
        sp 1 3 0.0
        sp 2 3 [expr {2.0*$g}]
        sp 3 3 [expr {1.7*$g}]
        sp 4 3 [expr {0.3*$g}]
    }
    constraints Transformation
    numberer Plain
    system FullGeneral
    integrator LoadControl 1.0
    algorithm Linear
    analysis Static
    set ok [analyze 1]
    set s [eleResponse 1 stresses]
    set ratios {}
    foreach p {0 1 2 3} {
        set r [expr {hypot([lindex $s [expr {8*$p+6}]], [lindex $s [expr {8*$p+7}]])/$exact}]
        lappend ratios $r
        if {$ok != 0 || abs($r - 1.0) > 1.0e-6} {set failed 1}
    }
    puts "$shell Q over the exact value by point: $ratios"
}
if {$failed} {
    puts "SELF-TEST: FAIL"
    exit 1
}
puts "SELF-TEST: PASS"
exit 0
