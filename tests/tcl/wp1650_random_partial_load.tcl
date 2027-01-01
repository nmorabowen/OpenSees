# The end of a partial -beamUniform as a random variable (#1650, see tests/test_wp1650_param_partial_load.py).
# Only classic Tcl has a function evaluator.
#
# Cantilever of 3 m with 10 kN/m from 0.5 L to b L, b normal: V = 30 (b - 0.5), so its standard deviation is
# 30 times that of b. A value of b beyond the member has no answer: the run must stop without a result.
# These commands return TCL_OK whatever happens, so the result files tell.
# Terminal marker: "WP1650_RANDOM_PARTIAL_LOAD: PASS" or "... FAIL".

set nFail 0
set nCheck 0

proc check {ok what} {
    global nFail nCheck
    incr nCheck
    if {$ok} { puts "PASS $what" } else { puts "FAIL $what"; incr nFail }
}

# parameter 1 is the end `name`; random variable 2 moves nothing, SORM only wants two
proc model_of {name mean stdv lsf} {
    wipe
    wipeReliability
    model BasicBuilder -ndm 2 -ndf 3
    node 1 0. 0.
    node 2 3. 0.
    fix 1 1 1 1
    geomTransf Linear 1
    element elasticBeamColumn 1 1 2 0.09 2.5e7 6.75e-4 1
    timeSeries Linear 1
    pattern Plain 1 1 { eleLoad -ele 1 -type -beamUniform -10. 0. 0.5 0.9 }
    constraints Plain
    numberer Plain
    system FullGeneral
    test NormUnbalance 1e-9 20 0
    algorithm Newton
    integrator LoadControl 1.0
    analysis Static

    reliability
    randomVariable 1 normal -mean $mean -stdv $stdv
    parameter 1 randomVariable 1 loadPattern 1 elementLoad 1 $name
    randomVariable 2 normal -mean 10.0 -stdv 1.0
    parameter 2 randomVariable 2
    performanceFunction 1 $lsf
    randomNumberGenerator CStdLib
    probabilityTransformation Nataf
    reliabilityConvergenceCheck Standard -e1 1.0e-4 -e2 1.0e-4 -print 0
    functionEvaluator Tcl -file {analyze 1; reactions; set V [nodeReaction 1 2]}
    gradientEvaluator FiniteDifference -pert 1000
    hessianEvaluator FiniteDifference -pert 1000
    searchDirection iHLRF
    meritFunctionCheck AdkZhang -multi 2.0 -add 10.0 -factor 0.5
    stepSizeRule Fixed -stepSize 1.0
    startPoint Mean
    findDesignPoint StepSearch -maxNumIter 20
}

proc text {name} {
    if {![file exists $name]} { return "" }
    set f [open $name]
    set s [read $f]
    close $f
    return $s
}

# the number after "key: ....", or "none"
proc value {name key} {
    if {[regexp "$key: *\\.* +(\[-+0-9.e\]+)" [text $name] -> v]} { return $v }
    return none
}

foreach {n mean ok} {1 0.8 1  2 1.0 0  3 1.2 0} {
    model_of bOverL $mean 0.01 {$V}
    runFOSMAnalysis fosm$n.out
    set s [value fosm$n.out "Estimated standard deviation"]
    if {$ok} {
        check [expr {$s ne "none" && abs($s - 0.3) < 1e-3}] "FOSM at $mean: standard deviation $s, exact 0.3"
    } else {
        check [expr {$s eq "none"}] "FOSM at $mean has no result: $s"
    }
}

# the design point is b = 0.98, 3 standard deviations from the mean, and then b = 1.01
foreach {n V0 ok} {1 14.4 1  2 15.3 0} {
    model_of bOverL 0.95 0.01 "$V0 - \$V"
    runFORMAnalysis form$n.out
    set beta [value form$n.out "Reliability index beta"]
    set lost [string match "*No convergence!*" [text form$n.out]]
    check [expr {$ok ? !$lost && abs($beta - 3.0) < 1e-3 : $lost}] "FORM for V = $V0: beta $beta, no convergence $lost"
}

# the samples of b have a standard deviation of 0.01
foreach {n mean ok} {1 0.8 1  2 0.99 0} {
    model_of bOverL $mean 0.01 {$V}
    runImportanceSamplingAnalysis is$n.out -type failureProbability -variance 1.0 -maxNum 50 -targetCOV 0.01 -print 0
    set done [string match "*SAMPLING ANALYSIS RESULTS*" [text is$n.out]]
    check [expr {$done == $ok}] "importance sampling at $mean: result $done"
}

# the Hessian steps to both sides: at a = 0 the backward step leaves the member
foreach {n mean ok} {1 0.2 1  2 0.0 0} {
    model_of aOverL $mean 0.01 {$par(2) - 8.0}
    runFORMAnalysis form.out
    findCurvatures curvatureFitting
    runSORMAnalysis sorm$n.out
    set done [string match "*SORM ANALYSIS RESULTS*" [text sorm$n.out]]
    check [expr {$done == $ok}] "SORM at a = $mean: result $done"
}

if {$nFail == 0 && $nCheck == 9} {
    puts "WP1650_RANDOM_PARTIAL_LOAD: PASS"
} else {
    puts "WP1650_RANDOM_PARTIAL_LOAD: FAIL ($nFail of $nCheck checks)"
}
