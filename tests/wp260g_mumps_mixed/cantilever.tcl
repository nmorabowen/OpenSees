# WP-260g test deck: a plane-stress quad cantilever (elastic, nx x ny quads), a tip
# shear plus an axial load, solved in NSTEP static load steps. Every step is one fresh
# tangent; the algorithm decides how many solves each tangent gets.
#
# Driven by environment variables (OpenSeesMP and OpenSeesSP alike):
#   WP260G_OUT       output prefix (required). Rank 0 writes <out>.disp: one line per
#                    step, the full displacement vector (every node, both DOFs), and
#                    <out>.done ("ok <steps>" or "fail <step>").
#   WP260G_MUMPSARGS extra `system Mumps` args, e.g.
#                    "-precision single -refine gmres -omegaGuard 1e-12 -stats"
#   WP260G_ALGO      Linear | ModifiedNewton (ModifiedNewton: one factor per step,
#                    several solves against it)                     (default Linear)
#   WP260G_NX/NY     mesh                                           (default 80 / 6)
#   WP260G_NSTEP     load steps                                     (default 4)
#   WP260G_ESOFT     modulus of the soft bands; the stiff bands are 2e8, so the
#                    default 2e5 makes a 1000x contrast and an ill-conditioned
#                    matrix (kappa * u_single ~ 1); 2e8 is homogeneous  (default 2e5)
#
#   WP260G_SP        1 under OpenSeesSP: only rank 0 runs the script and builds the
#                    whole model (OpenSeesSP partitions it); getNP there still
#                    reports every rank, so the MP split below must be off
#
# Under OpenSeesMP each rank builds the quads e with e % np == rank; rank 0 holds every
# node and the loads, the others only the nodes they use.

proc envOr {name def} {
    global env
    if {[info exists env($name)] && $env($name) ne ""} { return $env($name) }
    return $def
}

set out   [envOr WP260G_OUT ""]
set margs [envOr WP260G_MUMPSARGS ""]
set algo  [envOr WP260G_ALGO Linear]
set nx    [envOr WP260G_NX 80]
set ny    [envOr WP260G_NY 6]
set nStep [envOr WP260G_NSTEP 4]
set eSoft [envOr WP260G_ESOFT 2.0e5]
if {$out eq ""} { puts "WP260G_OUT not set"; exit 2 }

set pid 0
set np 1
if {[envOr WP260G_SP 0] != 1 && [info commands getNP] ne ""} { set np [getNP]; set pid [getPID] }

model BasicBuilder -ndm 2 -ndf 2

set L 8.0
set H 0.6
proc nodeTag {i j} { global nx; return [expr {$j*($nx+1) + $i + 1}] }

set mine {}
set e 0
for {set j 0} {$j < $ny} {incr j} {
    for {set i 0} {$i < $nx} {incr i} {
        incr e
        if {($e % $np) == $pid} {
            lappend mine [list $e [nodeTag $i $j] [nodeTag [expr {$i+1}] $j] \
                              [nodeTag [expr {$i+1}] [expr {$j+1}]] [nodeTag $i [expr {$j+1}]]]
        }
    }
}
set myNodes {}
if {$pid == 0} {
    for {set j 0} {$j <= $ny} {incr j} { for {set i 0} {$i <= $nx} {incr i} { lappend myNodes [nodeTag $i $j] } }
} else {
    foreach row $mine { foreach n [lrange $row 1 4] { lappend myNodes $n } }
    set myNodes [lsort -integer -unique $myNodes]
}
foreach n $myNodes {
    set i [expr {($n - 1) % ($nx + 1)}]
    set j [expr {($n - 1) / ($nx + 1)}]
    node $n [expr {$i*$L/$nx}] [expr {$j*$H/$ny}]
    if {$i == 0} { fix $n 1 1 }
}

# two materials in alternating bands of ten columns (WP260G_ESOFT above)
nDMaterial ElasticIsotropic 1 2.0e8 0.3
nDMaterial ElasticIsotropic 2 $eSoft 0.3
foreach row $mine {
    lassign $row t n1 n2 n3 n4
    set col [expr {($t - 1) % $nx}]
    set m [expr {(($col / 10) % 2) == 0 ? 1 : 2}]
    element quad $t $n1 $n2 $n3 $n4 0.1 PlaneStress $m
}

timeSeries Linear 1
pattern Plain 1 1 {
    if {$pid == 0} {
        load [nodeTag $nx $ny] 50.0 -10.0
        load [nodeTag $nx 0] 0.0 -10.0
        load [nodeTag [expr {$nx/2}] $ny] 0.0 -5.0
    }
}

constraints Plain
# OpenSeesMP needs one DOF numbering across ranks
if {$np > 1} { numberer ParallelPlain } else { numberer Plain }
system Mumps {*}$margs
test NormDispIncr 1.0e-12 25
if {$algo eq "ModifiedNewton"} {
    algorithm ModifiedNewton
} else {
    algorithm Linear
}
integrator LoadControl 1.0
analysis Static

set nodes {}
for {set j 0} {$j <= $ny} {incr j} { for {set i 0} {$i <= $nx} {incr i} { lappend nodes [nodeTag $i $j] } }

if {$pid == 0} { set fh [open "$out.disp" w] }
set status "ok $nStep"
for {set s 1} {$s <= $nStep} {incr s} {
    set ok [analyze 1]
    if {$ok != 0} { set status "fail $s"; break }
    if {$pid == 0} {
        set row {}
        foreach n $nodes { lappend row [format %.17g [nodeDisp $n 1]] [format %.17g [nodeDisp $n 2]] }
        puts $fh [join $row " "]
    }
}
if {$pid == 0} {
    close $fh
    set fd [open "$out.done" w]
    puts $fd $status
    close $fd
}
# tear the analysis down so the run summaries (MUMPS solve tail, the WP-260g mixed
# summary, the FP64 fallback count) print while MPI is still up
wipe
