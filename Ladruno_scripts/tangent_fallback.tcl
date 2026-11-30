# analyze_with_tangent_fallback -- exact tangent first, robust tangent on a failed step (WP-274).
#
# The Tcl twin of Ladruno_scripts/tangent_fallback.py (read its docstring for the rationale and
# the caveats: DDM sensitivities of a step that commits on the robust tangent are wrong; a refused
# switch is an error). Usage:
#
#   source <fork>/Ladruno_scripts/tangent_fallback.tcl
#   set nfb [analyze_with_tangent_fallback 100 {} {{all exactTangent} {contact 1}}]
#
# targets: a list of
#   {ele {tags} token}     setParameter -val v -ele <tags> token
#   {range lo hi token}    setParameter -val v -eleRange lo hi token
#   {all token}            setParameter -val v token
#   {contact tag}          contactTangent tag exact|robust
# dt: {} (or 0) = static (analyze 1), else transient (analyze 1 dt).
# cutback: {} or an int >= 2; retry r runs the step in cutback**r sub-steps. A static cutback
# needs setIncrement, a command prefix called with the scale (1/n before, 1.0 after).
# Returns the number of fallbacks; a step that fails on every retry is an error. A REFUSED switch
# is an error too, with no retry: under DDM sensitivities the engine refuses every switch to the
# robust tangent (WP-274 D-B), so a failed step there is an error at once.

proc tangent_fallback_switch {targets value} {
    foreach t $targets {
        set kind [lindex $t 0]
        switch -- $kind {
            ele     { setParameter -val $value -ele {*}[lindex $t 1] [lindex $t 2] }
            range   { setParameter -val $value -eleRange [lindex $t 1] [lindex $t 2] [lindex $t 3] }
            all     { setParameter -val $value [lindex $t 1] }
            contact { contactTangent [lindex $t 1] [expr {$value ? "exact" : "robust"}] }
            default { error "unknown tangent target kind '$kind' (ele|range|all|contact)" }
        }
    }
}

proc tangent_fallback_step {dt nsub setIncrement} {
    if {$dt eq "" || $dt == 0} {
        if {$nsub == 1} { return [analyze 1] }
        {*}$setIncrement [expr {1.0 / $nsub}]
        set code [analyze $nsub]
        {*}$setIncrement 1.0
        return $code
    }
    return [analyze $nsub [expr {double($dt) / $nsub}]]
}

proc analyze_with_tangent_fallback {nsteps dt targets {robust 0} {exact 1} {maxRetry 1} {cutback {}} {setIncrement {}}} {
    if {$cutback ne ""} {
        if {$cutback < 2} { error "cutback must be an int >= 2 (or {})" }
        if {($dt eq "" || $dt == 0) && $setIncrement eq ""} {
            error "a static cutback needs setIncrement (the proc cannot read the load increment)"
        }
    }
    tangent_fallback_switch $targets $exact
    set fallbacks 0
    for {set k 0} {$k < $nsteps} {incr k} {
        set code [tangent_fallback_step $dt 1 $setIncrement]
        if {$code == 0} { continue }
        if {[catch {tangent_fallback_switch $targets $robust} msg]} {
            tangent_fallback_switch $targets $exact
            error "analyze_with_tangent_fallback: step $k failed (analyze -> $code); the switch to\
                   the robust tangent was REFUSED ($msg; see the WARNING on stderr). Under DDM\
                   sensitivities every switch to robust is refused by design (WP-274, D-B)"
        }
        for {set r 1} {$r <= $maxRetry} {incr r} {
            incr fallbacks
            set nsub [expr {$cutback ne "" ? int(pow($cutback, $r)) : 1}]
            set code [tangent_fallback_step $dt $nsub $setIncrement]
            if {$code == 0} { break }
        }
        tangent_fallback_switch $targets $exact
        if {$code != 0} {
            error "analyze_with_tangent_fallback: step $k failed (analyze -> $code) after $fallbacks fallback(s)"
        }
    }
    return $fallbacks
}
