# 1559: eleLoad -selfWeight 0 0 -9.81 on a shell pushes down with rho*h*A*9.81.
# Run by tests/test_wp1559_shell_selfweight.py.
set failed 0
foreach {shell nodes area} {ShellMITC4 {1 2 3 4} 4.0  ShellDKGT {1 2 3} 2.0} {
    wipe
    model basic -ndm 3 -ndf 6
    node 1 0.0 0.0 0.0
    node 2 2.0 0.0 0.0
    node 3 2.0 2.0 0.0
    if {[llength $nodes] == 4} {node 4 0.0 2.0 0.0}
    section ElasticMembranePlateSection 1 2.5e7 0.2 0.2 2.4
    eval element $shell 1 $nodes 1
    fix 1 1 1 1 1 1 1
    fix 2 1 1 1 1 1 1
    timeSeries Linear 1
    pattern Plain 1 1 {
        eleLoad -ele 1 -type -selfWeight 0.0 0.0 -9.81
    }
    constraints Plain
    numberer Plain
    system FullGeneral
    integrator LoadControl 1.0
    algorithm Linear
    analysis Static
    analyze 1
    reactions
    set rz [expr {[nodeReaction 1 3] + [nodeReaction 2 3]}]
    set w [expr {2.4*0.2*$area*9.81}]
    set uz [nodeDisp 3 3]
    puts "$shell reaction $rz weight $w uz $uz"
    if {abs($rz - $w) > 1.0e-8 || $uz >= 0.0} {set failed 1}
}
if {$failed} {
    puts "SELF-TEST: FAIL"
    exit 1
}
puts "SELF-TEST: PASS"
exit 0
