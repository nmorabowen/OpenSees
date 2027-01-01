# #1652: classic Tcl has its own parser of geomTransf. Run by tests/test_wp1652_pdelta_full_tangent.py.
proc start {ndm} {
    wipe
    model basic -ndm $ndm -ndf [expr {$ndm == 2 ? 3 : 6}]
}

set refused {}
set taken {}
foreach ndm {2 3} vec {{} {1. 0. 0.}} off {{.1 0. 0. .1} {.1 0. 0. 0. 0. .1}} {
    foreach {type options} [list PDelta "-fullTangent" PDelta "-jntOffset $off -fullTangent" \
                                PDelta "-fullTangent -jntOffset $off" LinearWithPDelta "-fullTangent" PDelta {} \
                                Linear "-jntOffset $off" Corotational "-jntOffset $off"] {
        start $ndm
        lappend taken [expr {[catch {eval geomTransf $type 1 $vec $options}] == 0}]
    }
    foreach {type options} [list PDelta "-fullTangnet" Linear "-fullTangent" Corotational "-jntOffset $off -fullTangent"] {
        start $ndm
        lappend refused [catch {eval geomTransf $type 1 $vec $options}]
    }
}
puts "refused $refused"
puts "taken $taken"

proc column {ndm full sys} {
    start $ndm
    set opt [expr {$full ? "-fullTangent" : ""}]
    if {$ndm == 2} {
        eval geomTransf PDelta 1 $opt
        node 1 0. 0.
        node 2 0. 3.5
        fix 1 1 1 1
        element elasticBeamColumn 1 1 2 .16 3.e7 2.1e-3 1
        timeSeries Linear 1
        pattern Plain 1 1 { load 2 60. -600. 0. }
    } else {
        eval geomTransf PDelta 1 1. 0. 0. $opt
        node 1 0. 0. 0.
        node 2 0. 0. 3.5
        fix 1 1 1 1 1 1 1
        element elasticBeamColumn 1 1 2 .16 3.e7 1.25e7 3.6e-3 2.1e-3 2.1e-3 1
        timeSeries Linear 1
        pattern Plain 1 1 { load 2 60. 40. -600. 0. 0. 0. }
    }
    constraints Plain
    numberer Plain
    system $sys
    test NormDispIncr 1.e-13 60 0
    algorithm Newton
    integrator LoadControl 1.
    analysis Static
    if {[analyze 1] != 0} { error "analyze failed" }
}

foreach ndm {2 3} {
    foreach full {0 1} {
        column $ndm $full FullGeneral
        puts "run${ndm}_$full [testIter] [nodeDisp 2]"
    }
    printA -file wp1652_A.out
    set f [open wp1652_A.out]
    set rows {}
    foreach line [split [read $f] "\n"] { if {[llength $line] > 1} { lappend rows $line } }
    close $f
    puts "entry$ndm [lindex $rows 0 [expr {$ndm - 1}]] [lindex $rows [expr {$ndm - 1}] 0]"
}
puts "@@ half"
column 2 1 BandSPD
