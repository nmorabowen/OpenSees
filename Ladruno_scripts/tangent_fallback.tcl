# analyze_with_tangent_fallback -- exact tangent first, robust tangent on a failed step (WP-274).
#
# The Tcl twin of Ladruno_scripts/tangent_fallback.py (read its docstring for the rationale and
# the caveats). Usage:
#
#   source <fork>/Ladruno_scripts/tangent_fallback.tcl
#   set nfb [analyze_with_tangent_fallback 100 {} {{all exactTangent} {contact 1}}]
#
# targets: a list of
#   {ele {tags} token}     setParameter -val v -ele <tags> token   (an empty tag list is an error)
#   {range lo hi token}    setParameter -val v -eleRange lo hi token
#   {all token}            setParameter -val v token
#   {contact tag}          contactTangent tag exact|robust
# dt: {} (or 0) = static (analyze 1), else transient (analyze 1 dt).
# cutback: {} or an int >= 2; retry r runs what is LEFT of the step in cutback**r equal sub-steps,
# one analyze at a time (converged sub-steps stay committed, so the next retry covers only the
# remainder and the step ends on the grid). A static cutback needs setIncrement, a command prefix
# called with the scale of the nominal increment (h before the sub-steps, 1.0 after).
# Returns the number of fallbacks. Errors (all start "analyze_with_tangent_fallback:"):
#   * a step that fails on every retry -- the message says how much of the step is COMMITTED;
#   * a REFUSED switch, with no retry: under DDM sensitivities the engine refuses every switch to
#     the robust tangent (WP-274 D-B), so a failed step there is an error at once. Targets listed
#     before the refusing one are switched back.

proc tangent_fallback_switch {targets value} {
    foreach t $targets {
        set kind [lindex $t 0]
        switch -- $kind {
            ele     {
                if {[llength [lindex $t 1]] == 0} {
                    error "tangent target '$t': an empty element list (setParameter would switch EVERY element)"
                }
                setParameter -val $value -ele {*}[lindex $t 1] [lindex $t 2]
            }
            range   { setParameter -val $value -eleRange [lindex $t 1] [lindex $t 2] [lindex $t 3] }
            all     { setParameter -val $value [lindex $t 1] }
            contact { contactTangent [lindex $t 1] [expr {$value ? "exact" : "robust"}] }
            default { error "unknown tangent target kind '$kind' (ele|range|all|contact)" }
        }
    }
}

# the fraction `frac` of the nominal step as `nsub` equal sub-steps, one analyze each;
# returns {code committedFraction}
proc tangent_fallback_substeps {dt nsub setIncrement frac} {
    set h [expr {double($frac) / $nsub}]
    set static [expr {$dt eq "" || $dt == 0}]
    set scaled [expr {$static && $h != 1.0}]
    if {$scaled} { {*}$setIncrement $h }
    set code 0
    for {set i 0} {$i < $nsub} {incr i} {
        if {$static} { set code [analyze 1] } else { set code [analyze 1 [expr {$dt * $h}]] }
        if {$code != 0} { break }
    }
    if {$scaled} { {*}$setIncrement 1.0 }
    return [list $code [expr {$code == 0 ? $frac : $i * $h}]]
}

proc tangent_fallback_switch_or_error {targets value back k code fallbacks} {
    if {[catch {tangent_fallback_switch $targets $value} msg]} {
        if {$back ne ""} { tangent_fallback_switch $targets $back }
        error "analyze_with_tangent_fallback: step $k failed (analyze -> $code) after $fallbacks\
               fallback(s); the switch of the targets to $value was REFUSED ($msg; see the WARNING\
               on stderr). Under DDM sensitivities every switch to the robust tangent is refused by\
               design (WP-274, D-B), so no fallback was attempted"
    }
}

proc analyze_with_tangent_fallback {nsteps dt targets {robust 0} {exact 1} {maxRetry 1} {cutback {}} {setIncrement {}}} {
    if {$cutback ne ""} {
        if {$cutback < 2} { error "cutback must be an int >= 2 (or {})" }
        if {($dt eq "" || $dt == 0) && $setIncrement eq ""} {
            error "a static cutback needs setIncrement (the proc cannot read the load increment)"
        }
    }
    tangent_fallback_switch_or_error $targets $exact {} -1 0 0
    set fallbacks 0
    for {set k 0} {$k < $nsteps} {incr k} {
        set code [lindex [tangent_fallback_substeps $dt 1 $setIncrement 1.0] 0]
        if {$code == 0} { continue }
        tangent_fallback_switch_or_error $targets $robust $exact $k $code $fallbacks
        set done 0.0
        for {set r 1} {$r <= $maxRetry} {incr r} {
            incr fallbacks
            set nsub [expr {$cutback ne "" ? int(pow($cutback, $r)) : 1}]
            lassign [tangent_fallback_substeps $dt $nsub $setIncrement [expr {1.0 - $done}]] code now
            set done [expr {$done + $now}]
            if {$code == 0} { break }
        }
        tangent_fallback_switch $targets $exact
        if {$code != 0} {
            error "analyze_with_tangent_fallback: step $k failed (analyze -> $code) after $fallbacks\
                   fallback(s); $done of the step is COMMITTED (converged cut-back sub-steps): the\
                   model is at t_n + $done * dt"
        }
    }
    return $fallbacks
}
