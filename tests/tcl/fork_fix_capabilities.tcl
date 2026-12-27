# ladrunoSchema v1 fork-fix capabilities keep their promises in classic Tcl.
#
# Classic-Tcl twin of tests/test_fork_fix_capabilities.py.
# Usage: OpenSees tests/tcl/fork_fix_capabilities.tcl <has_feast: 0|1>
# Terminal marker: "FORK_FIX_CAPS: PASS" or "FORK_FIX_CAPS: FAIL ...".
# OpenSees exits 0 on a Tcl error, so only the marker proves the deck ran.

set hasFeast 0
if {[llength $argv] >= 1} {
    set hasFeast [lindex $argv 0]
}

set nFail 0
proc check {cond msg} {
    global nFail
    if {$cond} {
        puts "PASS $msg"
    } else {
        puts "FAIL $msg"
        incr nFail
    }
}

proc approx {got exp {rel 1e-9} {absTol 1e-12}} {
    if {![string is double -strict $got]} { return 0 }
    set diff [expr {abs($got - $exp)}]
    set lim [expr {max($absTol, $rel * max(abs($got), abs($exp)))}]
    return [expr {$diff <= $lim}]
}

# --- 0. All five capabilities are listed in [ladrunoSchema] -------------------
set schema [ladrunoSchema]
set capsFound {}
if {[regexp {"capabilities":\[([^\]]*)\]} $schema -> capList]} {
    set capsFound [split $capList ,]
}
foreach cap {asdShellPDelta beam3dPartialLoad feastModalProperties forceBeamPartialLoad membraneDiaphragmOptions} {
    check [expr {[lsearch -exact $capsFound "\"$cap\""] >= 0}] "schema lists $cap"
}

# --- 1. asdShellPDelta: ASDShellQ4/T3 -pDelta (WP-205, WP-209) ----------------
proc runShellCantilever {el opt pfac tri} {
    set E 25.0e6; set nu 0.2; set t 0.3; set B 1.0; set H 30.0; set M 100.0
    set pi [expr {acos(-1.0)}]
    set pcr [expr {$pi * $pi * $E * ($B * $t * $t * $t / 12.0) / (4.0 * $H * $H)}]
    set nx 2; set nz 16
    wipe
    model BasicBuilder -ndm 3 -ndf 6
    for {set k 0} {$k <= $nz} {incr k} {
        for {set i 0} {$i <= $nx} {incr i} {
            set nid [expr {1 + $i + $k * ($nx + 1)}]
            node $nid [expr {$i * $B / double($nx)}] 0.0 [expr {$k * $H / double($nz)}]
            if {$k == 0} { fix $nid 1 1 1 1 1 1 }
        }
    }
    section ElasticMembranePlateSection 1 $E $nu $t 0.0
    set e 1
    for {set k 0} {$k < $nz} {incr k} {
        for {set i 0} {$i < $nx} {incr i} {
            set a [expr {1 + $i + $k * ($nx + 1)}]
            set b [expr {1 + ($i + 1) + $k * ($nx + 1)}]
            set c [expr {1 + ($i + 1) + ($k + 1) * ($nx + 1)}]
            set d [expr {1 + $i + ($k + 1) * ($nx + 1)}]
            if {$tri} {
                element $el $e $a $b $c 1 {*}$opt; incr e
                element $el $e $a $c $d 1 {*}$opt; incr e
            } else {
                element $el $e $a $b $c $d 1 {*}$opt; incr e
            }
        }
    }
    set nTop [expr {$nx + 1}]
    for {set i 0} {$i <= $nx} {incr i} {
        set nid [expr {1 + $i + $nz * ($nx + 1)}]
        mass $nid [expr {$M / double($nTop)}] [expr {$M / double($nTop)}] 0.0 0.0 0.0 0.0
    }
    timeSeries Linear 1
    pattern Plain 1 1 {
        for {set i 0} {$i <= $nx} {incr i} {
            set nid [expr {1 + $i + $nz * ($nx + 1)}]
            load $nid 0.0 0.0 [expr {-$pfac * $pcr / double($nTop)}] 0.0 0.0 0.0
        }
    }
    system UmfPack; numberer RCM; constraints Plain
    integrator LoadControl 1.0
    test NormDispIncr 1.0e-10 50
    algorithm Newton; analysis Static
    if {[analyze 1] != 0} { return -1.0 }
    loadConst -time 0.0
    set lam [lindex [eigen -fullGenLapack 1] 0]
    return [expr {2.0 * $pi / sqrt($lam)}]
}

foreach pair {{ASDShellQ4 0} {ASDShellT3 1}} {
    set el [lindex $pair 0]; set tri [lindex $pair 1]
    set t0 [runShellCantilever $el {-pDelta} 0.0 $tri]
    set tp [runShellCantilever $el {-pDelta} 0.5 $tri]
    set tlin [runShellCantilever $el {} 0.5 $tri]
    set ratio [expr {$tp / $t0}]
    set linRatio [expr {$tlin / $t0}]
    check [approx $ratio [expr {sqrt(2.0)}] 1.5e-2 1e-6] "$el -pDelta period ratio=$ratio"
    check [approx $linRatio 1.0 1.0e-3 1e-6] "$el linear baseline ratio=$linRatio"
}

# --- 2. feastModalProperties: WP-203 eigen -feast + modalProperties -----------
proc buildFeastFrame {} {
    wipe
    model BasicBuilder -ndm 3 -ndf 6
    set E 25.0e6; set G 10.0e6
    for {set k 0} {$k < 3} {incr k} {
        for {set j 0} {$j < 2} {incr j} {
            for {set i 0} {$i < 2} {incr i} {
                set nid [expr {1 + $i + 2 * $j + 4 * $k}]
                node $nid [expr {6.0 * $i}] [expr {5.0 * $j}] [expr {3.0 * $k}]
                if {$k == 0} { fix $nid 1 1 1 1 1 1 }
            }
        }
    }
    geomTransf Linear 1 1.0 0.0 0.0
    geomTransf Linear 2 0.0 0.0 1.0
    set e 0
    for {set k 1} {$k < 3} {incr k} {
        for {set j 0} {$j < 2} {incr j} {
            for {set i 0} {$i < 2} {incr i} {
                incr e
                set n1 [expr {1 + $i + 2 * $j + 4 * ($k - 1)}]
                set n2 [expr {1 + $i + 2 * $j + 4 * $k}]
                element elasticBeamColumn $e $n1 $n2 0.25 $E $G 0.009 0.0052 0.0052 1
            }
        }
        for {set j 0} {$j < 2} {incr j} {
            incr e
            set n1 [expr {1 + 0 + 2 * $j + 4 * $k}]
            set n2 [expr {1 + 1 + 2 * $j + 4 * $k}]
            element elasticBeamColumn $e $n1 $n2 0.12 $E $G 0.002 0.0016 0.0036 2
        }
        for {set i 0} {$i < 2} {incr i} {
            incr e
            set n1 [expr {1 + $i + 0 + 4 * $k}]
            set n2 [expr {1 + $i + 2 + 4 * $k}]
            element elasticBeamColumn $e $n1 $n2 0.12 $E $G 0.002 0.0016 0.0036 2
        }
        set master [expr {100 + $k}]
        node $master 3.0 2.5 [expr {3.0 * $k}]
        fix $master 0 0 1 1 1 0
        mass $master 40.0 40.0 0.0 0.0 0.0 [expr {40.0 * (36.0 + 25.0) / 12.0}]
        set slaves {}
        for {set j 0} {$j < 2} {incr j} {
            for {set i 0} {$i < 2} {incr i} {
                lappend slaves [expr {1 + $i + 2 * $j + 4 * $k}]
            }
        }
        rigidDiaphragm 3 $master {*}$slaves
    }
    constraints Transformation
    numberer RCM
    system UmfPack
    integrator LoadControl 1.0
    algorithm Linear
    analysis Static
}

buildFeastFrame
set lamRef [eigen -fullGenLapack 6]
set pi [expr {acos(-1.0)}]
set fCut [expr {0.5 * (sqrt([lindex $lamRef 2]) + sqrt([lindex $lamRef 3])) / (2.0 * $pi)}]
buildFeastFrame
if {$hasFeast} {
    set lamF [eigen -feast 0.0 $fCut]
    check [expr {[llength $lamF] == 3}] "FEAST found 3 modes (got [llength $lamF])"
    for {set m 0} {$m < 3} {incr m} {
        check [approx [lindex $lamF $m] [lindex $lamRef $m] 1e-7 1e-9] \
              "FEAST mode [expr {$m+1}] matches LAPACK"
    }
    set rcMP [catch {modalProperties} mpErr]
    check [expr {$rcMP == 0}] "modalProperties succeeds after eigen -feast ($mpErr)"
    set rcExtra [catch {nodeEigenvector 102 4}]
    check [expr {$rcExtra != 0}] "nodeEigenvector beyond found modes rejected"
} else {
    set rcStub [catch {eigen -feast 0.0 $fCut}]
    check [expr {$rcStub != 0}] "non-MKL build refuses eigen -feast cleanly"
}

# --- 3. membraneDiaphragmOptions (WP-204 + WP-208) ----------------------------
set S 2.0; set E 30.0e6; set nu 0.2; set T 0.25; set eps 1.0e-4
set pts {{0.0 0.0} {0.5 0.0} {1.0 0.0} {1.5 0.0}
         {2.0 0.0} {2.0 0.5} {2.0 1.0} {2.0 1.5}
         {2.0 2.0} {1.5 2.0} {1.0 2.0} {0.5 2.0}
         {0.0 2.0} {0.0 1.5} {0.0 1.0} {0.0 0.5}}
wipe
model BasicBuilder -ndm 3 -ndf 6
set rightNodes {}
set allNodes {}
set k 0
foreach p $pts {
    incr k
    set x [lindex $p 0]; set y [lindex $p 1]
    node $k $x $y 0.0
    set fx [expr {abs($x) < 1e-12 ? 1 : 0}]
    set fy [expr {$k == 1 ? 1 : 0}]
    fix $k $fx $fy 1 1 1 1
    lappend allNodes $k
    if {abs($x - $S) < 1e-12} { lappend rightNodes $k }
}
element LadrunoMembrane 100 -nodes {*}$allNodes -stiff $E $nu $T -meshSize 0.25
timeSeries Linear 1
pattern Plain 1 1 {
    foreach rn $rightNodes { sp $rn 1 [expr {$eps * $S}] }
}
system UmfPack; numberer RCM; constraints Transformation
integrator LoadControl 1.0; algorithm Linear; analysis Static
check [expr {[analyze 1] == 0}] "WP-208 membrane patch solve converged"
reactions
set Rsum 0.0
foreach rn $rightNodes { set Rsum [expr {$Rsum + [nodeReaction $rn 1]}] }
set Rexp [expr {$E * $T * $eps * $S}]
check [approx $Rsum $Rexp 1e-9 1e-9] "WP-208 patch reaction R=$Rsum exp=$Rexp"

# WP-204 -diaphragmNodes + -f11/-f22/-f12
wipe
model BasicBuilder -ndm 3 -ndf 6
set exx 1.0e-4; set eyy -3.0e-5; set gxy 6.0e-5
set f11 0.5; set f22 0.3; set f12 0.4
set hole {{0.5 0.5} {1.0 0.5} {1.0 1.0} {0.5 1.0}}
set dia  {{1.5 1.25} {0.25 0.0}}
set allPts [concat $pts $hole $dia]
set k 0
foreach p $allPts {
    incr k
    node $k [lindex $p 0] [lindex $p 1] 0.0
    fix $k 0 0 1 1 1 1
}
element LadrunoMembrane 101 \
    -nodes 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 \
    -hole 17 18 19 20 \
    -diaphragmNodes 21 22 \
    -stiff $E $nu $T -meshSize 0.25 \
    -f11 $f11 -f22 $f22 -f12 $f12
timeSeries Linear 1
pattern Plain 1 1 {
    set k 0
    foreach p $allPts {
        incr k
        set x [lindex $p 0]; set y [lindex $p 1]
        sp $k 1 [expr {$exx * $x + 0.5 * $gxy * $y}]
        sp $k 2 [expr {0.5 * $gxy * $x + $eyy * $y}]
    }
}
system UmfPack; numberer RCM; constraints Transformation
integrator LoadControl 1.0; algorithm Linear; analysis Static
check [expr {[analyze 1] == 0}] "WP-204 diaphragm options solve converged"
set meanN [eleResponse 101 meanMembraneForce]
set c [expr {$E / (1.0 - $nu * $nu)}]
set s1 [expr {sqrt($f11)}]; set s2 [expr {sqrt($f22)}]; set s3 [expr {sqrt($f12)}]
set expN11 [expr {$T * ($s1 * $s1 * $c * $exx + $s1 * $s2 * $nu * $c * $eyy)}]
set expN22 [expr {$T * ($s2 * $s1 * $nu * $c * $exx + $s2 * $s2 * $c * $eyy)}]
set expN12 [expr {$T * ($s3 * $s3 * 0.5 * (1.0 - $nu) * $c * $gxy)}]
check [approx [lindex $meanN 0] $expN11 1e-7 1e-6] "WP-204 meanMembraneForce N11"
check [approx [lindex $meanN 1] $expN22 1e-7 1e-6] "WP-204 meanMembraneForce N22"
check [approx [lindex $meanN 2] $expN12 1e-7 1e-6] "WP-204 meanMembraneForce N12"

# --- 4. beam3dPartialLoad (partial-span [0.2, 0.8] trapezoid across 6 beams) --
proc exactTrapMoments {wa wb a b L} {
    set ell [expr {$b - $a}]
    set J0 [expr {0.5 * $ell * ($wa + $wb)}]
    set J1 [expr {$ell * $ell / 6.0 * ($wa + 2.0 * $wb)}]
    set J2 [expr {$ell * $ell * $ell / 12.0 * ($wa + 3.0 * $wb)}]
    set J3 [expr {$ell * $ell * $ell * $ell / 20.0 * ($wa + 4.0 * $wb)}]
    set I0 $J0
    set I1 [expr {$a * $J0 + $J1}]
    set I2 [expr {$a * $a * $J0 + 2.0 * $a * $J1 + $J2}]
    set I3 [expr {$a * $a * $a * $J0 + 3.0 * $a * $a * $J1 + 3.0 * $a * $J2 + $J3}]
    set V2 [expr {$I1 / $L}]
    set V1 [expr {$I0 - $V2}]
    set M1 [expr {-$I1 + (2.0 / $L) * $I2 - (1.0 / ($L * $L)) * $I3}]
    set M2 [expr {(1.0 / $L) * $I2 - (1.0 / ($L * $L)) * $I3}]
    return [list $V1 $V2 $M1 $M2]
}

proc exact3dFef {wya wyb wza wzb waa wab aL bL L {phiZ 0.0} {phiY 0.0}} {
    set a [expr {$aL * $L}]; set b [expr {$bL * $L}]; set ell [expr {$b - $a}]
    lassign [exactTrapMoments $wya $wyb $a $b $L] Vy1 Vy2 M1y M2y
    lassign [exactTrapMoments $wza $wzb $a $b $L] Vz1 Vz2 M1z M2z
    set P  [expr {0.5 * $ell * ($waa + $wab)}]
    set PJ [expr {($a * $P + ($ell * $ell / 6.0) * ($waa + 2.0 * $wab)) / $L}]
    set PI [expr {$P - $PJ}]
    set Mz1 [expr {($M1y + 0.5 * $phiZ * ($M1y - $M2y)) / (1.0 + $phiZ)}]
    set Mz2 [expr {($M2y - 0.5 * $phiZ * ($M1y - $M2y)) / (1.0 + $phiZ)}]
    set My1 [expr {-($M1z + 0.5 * $phiY * ($M1z - $M2z)) / (1.0 + $phiY)}]
    set My2 [expr {-($M2z - 0.5 * $phiY * ($M1z - $M2z)) / (1.0 + $phiY)}]
    set dVy [expr {($Mz1 + $Mz2) / $L}]
    set dVz [expr {($My1 + $My2) / $L}]
    return [list [expr {-$PI}] [expr {-$Vy1 + $dVy}] [expr {-$Vz1 - $dVz}] 0.0 $My1 $Mz1 \
                 [expr {-$PJ}] [expr {-$Vy2 - $dVy}] [expr {-$Vz2 + $dVz}] 0.0 $My2 $Mz2]
}

set L 5.0
set Eb 2.0e11; set Gb 8.0e10; set Ab 0.04; set Jx 2.0e-4; set Iy 1.2e-4; set Iz 1.6e-4
set Avy 0.015; set Avz 0.012
set wya -10.0e3; set wyb -26.0e3; set wza 6.0e3; set wzb -18.0e3; set waa 3.0e3; set wab 7.0e3
set aL 0.2; set bL 0.8

foreach fam {ElasticBeam3d ModElasticBeam3d ElasticTimoshenkoBeam3d DispBeamColumn3d LadrunoDispBeamColumn3d LadrunoIMKBeam} {
    wipe
    model BasicBuilder -ndm 3 -ndf 6
    node 1 0.0 0.0 0.0; fix 1 1 1 1 1 1 1
    node 2 $L  0.0 0.0; fix 2 1 1 1 1 1 1
    geomTransf Linear 1 0.0 0.0 1.0
    if {$fam eq "ElasticBeam3d"} {
        element elasticBeamColumn 1 1 2 $Ab $Eb $Gb $Jx $Iy $Iz 1
    } elseif {$fam eq "ModElasticBeam3d"} {
        element ModElasticBeam3d 1 1 2 $Ab $Eb $Gb $Jx $Iy $Iz 4.0 2.0 4.0 4.0 2.0 4.0 1
    } elseif {$fam eq "ElasticTimoshenkoBeam3d"} {
        element ElasticTimoshenkoBeam 1 1 2 $Eb $Gb $Ab $Jx $Iy $Iz $Avy $Avz 1
    } elseif {$fam eq "DispBeamColumn3d"} {
        section Elastic 1 $Eb $Ab $Iz $Iy $Gb $Jx
        beamIntegration Lobatto 1 1 5
        element dispBeamColumn 1 1 2 1 1
    } elseif {$fam eq "LadrunoDispBeamColumn3d"} {
        section Elastic 1 $Eb $Ab $Iz $Iy $Gb $Jx
        beamIntegration Lobatto 1 1 5
        element ladrunoDispBeamColumn 1 1 2 1 1
    } elseif {$fam eq "LadrunoIMKBeam"} {
        element LadrunoIMKBeam 1 1 2 $Ab $Eb $Gb $Jx $Iy $Iz 1
    }
    timeSeries Linear 1
    pattern Plain 1 1 {
        eleLoad -ele 1 -type -beamUniform $wya $wza $waa $aL $bL $wyb $wzb $wab
    }
    system BandGeneral; numberer Plain; constraints Plain
    integrator LoadControl 1.0; algorithm Linear; analysis Static
    check [expr {[analyze 1] == 0}] "beam3dPartialLoad $fam solve converged"
    set phiZ [expr {$fam eq "ElasticTimoshenkoBeam3d" ? 12.0*$Eb*$Iz/($L*$L*$Gb*$Avy) : 0.0}]
    set phiY [expr {$fam eq "ElasticTimoshenkoBeam3d" ? 12.0*$Eb*$Iy/($L*$L*$Gb*$Avz) : 0.0}]
    set expFef [exact3dFef $wya $wyb $wza $wzb $waa $wab $aL $bL $L $phiZ $phiY]
    set gotFef [eleForce 1]
    set allOk 1
    for {set c 0} {$c < 12} {incr c} {
        if {![approx [lindex $gotFef $c] [lindex $expFef $c] 1e-10 1e-10]} {
            set allOk 0
        }
    }
    check $allOk "beam3dPartialLoad $fam FEF exact"
}

# --- 4b. beam3dPartialLoad: ONE eleLoad targeting a mix of elasticBeamColumn + forceBeamColumn
wipe
model BasicBuilder -ndm 3 -ndf 6
node 1 0.0 0.0 0.0; fix 1 1 1 1 1 0 0
node 2 $L  0.0 0.0; fix 2 0 1 1 1 0 0
node 3 0.0 2.0 0.0; fix 3 1 1 1 1 0 0
node 4 $L  2.0 0.0; fix 4 0 1 1 1 0 0
geomTransf Linear 1 0.0 0.0 1.0
element elasticBeamColumn 1 1 2 $Ab $Eb $Gb $Jx $Iy $Iz 1
section Elastic 1 $Eb $Ab $Iz $Iy $Gb $Jx
beamIntegration Lobatto 1 1 7
element forceBeamColumn 2 3 4 1 1
timeSeries Linear 1
pattern Plain 1 1 {
    eleLoad -ele 1 2 -type -beamUniform $wya $wza $waa $aL $bL $wyb $wzb $wab
}
system BandGeneral; numberer Plain; constraints Plain
integrator LoadControl 1.0; algorithm Newton; analysis Static
check [expr {[analyze 1] == 0}] "beam3dPartialLoad mixed eleLoad solve converged"
set a [expr {$aL * $L}]; set b [expr {$bL * $L}]; set ell [expr {$b - $a}]
lassign [exactTrapMoments $wya $wyb $a $b $L] Vy1 Vy2 _ _
lassign [exactTrapMoments $wza $wzb $a $b $L] Vz1 Vz2 _ _
set Fa [expr {0.5 * $ell * ($waa + $wab)}]
foreach eid {1 2} {
    set ef [eleForce $eid]
    check [expr {[approx [lindex $ef 0] [expr {-$Fa}] 1e-10 1e-10] && \
                 [approx [lindex $ef 1] [expr {-$Vy1}] 1e-10 1e-10] && \
                 [approx [lindex $ef 2] [expr {-$Vz1}] 1e-10 1e-10] && \
                 [approx [lindex $ef 7] [expr {-$Vy2}] 1e-10 1e-10] && \
                 [approx [lindex $ef 8] [expr {-$Vz2}] 1e-10 1e-10]}] \
          "beam3dPartialLoad mixed eleLoad ele $eid reactions exact"
}

# --- 5. forceBeamPartialLoad (forceBeamColumn + LadrunoForceBeamColumn) -------
foreach fcmd {forceBeamColumn LadrunoForceBeamColumn} {
    wipe
    model BasicBuilder -ndm 3 -ndf 6
    node 1 0.0 0.0 0.0; fix 1 1 1 1 1 0 0
    node 2 $L  0.0 0.0; fix 2 0 1 1 1 0 0
    geomTransf Linear 1 0.0 0.0 1.0
    section Elastic 10 $Eb $Ab $Iz $Iy $Gb $Jx
    uniaxialMaterial Elastic 20 [expr {$Gb * $Ab}]
    section Aggregator 1 20 Vy 20 Vz -section 10
    beamIntegration Lobatto 1 1 7
    element $fcmd 1 1 2 1 1
    timeSeries Linear 1
    pattern Plain 1 1 {
        eleLoad -ele 1 -type -beamUniform $wya $wza $waa $aL $bL $wyb $wzb $wab
    }
    system BandGeneral; numberer Plain; constraints Plain
    integrator LoadControl 1.0; algorithm Newton; analysis Static
    check [expr {[analyze 1] == 0}] "forceBeamPartialLoad $fcmd solve converged"

    set ef [eleForce 1]
    check [expr {[approx [lindex $ef 0] [expr {-$Fa}] 1e-10 1e-10] && \
                 [approx [lindex $ef 1] [expr {-$Vy1}] 1e-10 1e-10] && \
                 [approx [lindex $ef 2] [expr {-$Vz1}] 1e-10 1e-10] && \
                 [approx [lindex $ef 7] [expr {-$Vy2}] 1e-10 1e-10] && \
                 [approx [lindex $ef 8] [expr {-$Vz2}] 1e-10 1e-10]}] \
          "forceBeamPartialLoad $fcmd reactions exact"

    # Check midspan section (section 4 of 7 Lobatto points = x = 0.5*L = 2.5, inside [1.0, 4.0])
    set x [expr {0.5 * $L}]
    set dx [expr {$x - $a}]
    set wyy [expr {$wya + ($wyb - $wya) / $ell * $dx}]
    set wzz [expr {$wza + ($wzb - $wza) / $ell * $dx}]
    set expP  [expr {$Fa - $waa * $dx - 0.5 * ($wab - $waa) / $ell * $dx * $dx}]
    set expMz [expr {-$Vy1 * $x + 0.5 * $wya * $dx * $dx + 0.5 * ($wyy - $wya) * $dx * $dx / 3.0}]
    set expMy [expr {$Vz1 * $x - 0.5 * $wza * $dx * $dx - 0.5 * ($wzz - $wza) * $dx * $dx / 3.0}]
    set expVy [expr {-$Vy1 + $wya * $dx + 0.5 * ($wyy - $wya) * $dx}]
    set expVz [expr {$Vz1 - $wza * $dx - 0.5 * ($wzz - $wza) * $dx}]
    set sf [eleResponse 1 section 4 forces]
    check [expr {[approx [lindex $sf 0] $expP  1e-10 1e-8] && \
                 [approx [lindex $sf 1] $expMz 1e-10 1e-8] && \
                 [approx [lindex $sf 2] $expMy 1e-10 1e-8] && \
                 [approx [lindex $sf 4] $expVy 1e-10 1e-8] && \
                 [approx [lindex $sf 5] $expVz 1e-10 1e-8]}] \
          "forceBeamPartialLoad $fcmd midspan section forces (incl. Vz sign)"
}

if {$nFail == 0} {
    puts "FORK_FIX_CAPS: PASS"
} else {
    puts "FORK_FIX_CAPS: FAIL ($nFail checks)"
}
