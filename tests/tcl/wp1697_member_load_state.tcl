# Classic Tcl: forceBeamColumn and a load on the member that changes or goes (#1697,
# see tests/test_wp1697_member_load_state.py).
#
# 1. Cantilever of 3 m, bilinear section, uniform load to 2.25 times the yield moment and then
#    down by 10 %: the step fails, or the section at the support carries w L^2 / 2.
# 2. Clamped at both ends: no force is left after `remove loadPattern`.
# 3. Cantilever with perfectly plastic fibres, pushed by displacement: it ends on the plastic moment.
# Terminal marker: "WP1697_MEMBER_LOAD_STATE: PASS" or "... FAIL".

set nFail 0
set nCheck 0

proc check {ok what} {
    global nFail nCheck
    incr nCheck
    if {$ok} { puts "PASS $what" } else { puts "FAIL $what"; incr nFail }
}

proc member {ndm b clamped} {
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
    uniaxialMaterial Steel01 1 6. 30. $b
    uniaxialMaterial Elastic 2 1.e4
    if {$ndm == 2} {
        section Aggregator 1 2 P 1 Mz
    } else {
        section Aggregator 1 2 P 1 Mz 1 My 2 T
    }
    element forceBeamColumn 1 1 2 5 1 1
    if {$clamped} {
        # a free node, so that there is something to solve
        if {$ndm == 2} { node 3 9. 0.; fix 3 0 1 1; node 4 9. 0.; fix 4 1 1 1
        } else { node 3 9. 0. 0.; fix 3 0 1 1 1 1 1; node 4 9. 0. 0.; fix 4 1 1 1 1 1 1 }
        element zeroLength 2 3 4 -mat 2 -dir 1
    }
}

proc go {} {
    constraints Plain
    numberer Plain
    system FullGeneral
    test NormUnbalance 1.e-10 60 0
    algorithm Newton
    integrator LoadControl 1.
    analysis Static
}

foreach ndm {2 3} {
    if {$ndm == 2} { set load {-beamUniform -3.} } else { set load {-beamUniform -3. 0.} }
    foreach b {0.02 0.05} {
        member $ndm $b 0
        set values {0. .1 .2 .3 .4 .5 .6 .7 .8 .9 1. .9}
        timeSeries Path 1 -time {0. 1. 2. 3. 4. 5. 6. 7. 8. 9. 10. 11.} -values $values
        pattern Plain 1 1 { eval eleLoad -ele 1 -type $load }
        go
        check [expr [analyze 10] == 0] "$ndm-D hardening $b: loading"
        set ok [analyze 1]
        set m [lindex [eleResponse 1 section 1 force] 1]
        check [expr $ok != 0 || abs(abs($m) - 12.15) < 1.e-6] "$ndm-D hardening $b: analyze $ok, moment $m, statics 12.15"
    }
    member $ndm 0.05 1
    timeSeries Constant 1
    pattern Plain 1 1 { eval eleLoad -ele 1 -type $load }
    go
    check [expr [analyze 1] == 0] "$ndm-D clamped: loaded"
    set m [lindex [eleResponse 1 section 1 force] 1]
    check [expr abs(abs($m) - 2.25) < 1.e-9] "$ndm-D clamped: moment $m, w L^2 / 12 = 2.25"
    remove loadPattern 1
    check [expr [analyze 1] == 0] "$ndm-D clamped: pattern removed"
    set m [lindex [eleResponse 1 section 1 force] 1]
    check [expr abs($m) < 1.e-10] "$ndm-D clamped: moment $m after the load is gone"
}

# Mp = 3e5 0.1 0.3^2 / 4 = 675
foreach ndm {2 3} {
    wipe
    model BasicBuilder -ndm $ndm -ndf [expr 3*($ndm-1)]
    uniaxialMaterial ElasticPP 1 2.e8 1.5e-3
    if {$ndm == 2} {
        node 1 0. 0.
        node 2 3. 0.
        fix 1 1 1 1
        geomTransf Linear 1
        section Fiber 1 { patch rect 1 10 1 -.15 -.05 .15 .05 }
    } else {
        node 1 0. 0. 0.
        node 2 3. 0. 0.
        fix 1 1 1 1 1 1 1
        geomTransf Linear 1 0. 0. 1.
        section Fiber 1 -GJ 1.e5 { patch rect 1 10 2 -.15 -.05 .15 .05 }
    }
    element forceBeamColumn 1 1 2 5 1 1
    timeSeries Linear 1
    if {$ndm == 2} { pattern Plain 1 1 { load 2 0. 1. 0. } } else { pattern Plain 1 1 { load 2 0. 1. 0. 0. 0. 0. } }
    go
    test NormUnbalance 1.e-6 40 0
    integrator DisplacementControl 2 2 0.03
    check [expr [analyze 10] == 0] "$ndm-D plastic: pushed to a drift of 10 %"
    set m [lindex [eleResponse 1 section 1 force] 1]
    set f [expr 3.*[getLoadFactor 1]]
    check [expr abs(abs($m) - 675.) < 1.e-3 && abs($f - 675.) < 1.e-3] "$ndm-D plastic: moment $m, by statics $f, Mp 675"
}

if {$nFail == 0 && $nCheck == 20} {
    puts "WP1697_MEMBER_LOAD_STATE: PASS"
} else {
    puts "WP1697_MEMBER_LOAD_STATE: FAIL ($nFail of $nCheck)"
}
wipe
