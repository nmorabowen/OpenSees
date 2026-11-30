# WP-274 (review of #1207, M5): the runtime tangent switch under OpenSeesSP.
#
# Run it twice and compare (the orchestrator; there is no pytest wrapper for mpiexec):
#   dist\bin\OpenSees.exe tests\_testbed\wp274_sp_deck.tcl                      (sequential)
#   mpiexec -n 3 dist\bin\OpenSeesSP.exe tests\_testbed\wp274_sp_deck.tcl       (2 partitions)
#
# What it shows. Under OpenSeesSP the elements live in the subdomains after the first analyze,
# which only PartitionedDomain::addParameter reaches, so `setParameter` takes the vanilla
# ElementStateParameter transport for the WP-274 tokens there (D-B still checked on the master;
# an object's refusal is NOT surfaced under SP). `contactTangent` is refused by name under SP.
# Expected:
#   RES-iters-v2 <4 counts>, then RES-switch 0, then RES-iters-consistent <4 counts>: the
#     consistent counts SMALLER than the v2 ones of the sequential run's same steps, and the SP
#     and sequential lines EQUAL (the switch reached the subdomains);
#   RES-tip: equal between the two runs to the solve tolerance;
#   RES-contactTangent 1 (refused: the sequential run refuses too, there is no contact 1);
#   RES-ddm-robust 1 (refused) once a parameter exists (DDM-capable domain).

model basic -ndm 3 -ndf 3
set t 1
for {set k 0} {$k <= 6} {incr k} {
  foreach xy {{0 0} {1 0} {1 1} {0 1}} {
    node $t [lindex $xy 0] [lindex $xy 1] $k
    incr t
  }
}
nDMaterial ElasticIsotropic 1 200.0 0.3
for {set k 0} {$k < 6} {incr k} {
  set b [expr {4*$k + 1}]
  element LadrunoBrick [expr {$k+1}] $b [expr {$b+1}] [expr {$b+2}] [expr {$b+3}] \
      [expr {$b+4}] [expr {$b+5}] [expr {$b+6}] [expr {$b+7}] 1 -geom corot
}
foreach n {1 2 3 4} { fix $n 1 1 1 }
timeSeries Linear 1
pattern Plain 1 1 { foreach n {25 26 27 28} { load $n 0.25 0.0 0.0 } }

set np 1
if {[info commands getNP] ne ""} { set np [getNP] }
constraints Transformation
if {$np > 1} {
  numberer ParallelPlain
  system Mumps
} else {
  numberer RCM
  system UmfPack
}
test NormUnbalance 1.0e-8 50 0
algorithm Newton
integrator LoadControl 0.1
analysis Static

proc wp274_steps {n} {
  set its {}
  for {set i 0} {$i < $n} {incr i} {
    if {[analyze 1] != 0} { lappend its FAIL; break }
    lappend its [testIter]
  }
  return $its
}

puts "RES-np $np"
puts "RES-iters-v2 [wp274_steps 4]"
puts "RES-switch [catch {setParameter -val 1 corotTangent} msg]"
puts "RES-iters-consistent [wp274_steps 4]"
puts "RES-tip [nodeDisp 25 1]"
puts "RES-contactTangent [catch {contactTangent 1 exact}]"
parameter 9
puts "RES-ddm-robust [catch {setParameter -val 0 corotTangent}]"
