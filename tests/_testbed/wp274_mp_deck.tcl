# WP-274 under OpenSeesMP (classic Tcl, OpenSeesMP.exe): the Tcl twin of wp274_mp_check.py.
#
#   <fork>\dist\openseesmp\mpiexec.exe -n 2 <fork>\dist\bin\OpenSeesMP.exe ^
#       <fork>\tests\_testbed\wp274_mp_deck.tcl <fork>\Ladruno_scripts <outdir>
#
# argv: the Ladruno_scripts folder (for tangent_fallback.tcl) and an output folder. Each rank
# writes <outdir>/wp274_mp_tcl_rank<pid>.txt. Expected RES- lines: as in wp274_mp_check.py (both
# ranks unless said otherwise), asserted by tests/test_wp274_mp.py.

set HELPER [lindex $argv 0]
set OUT [lindex $argv 1]
source [file join $HELPER tangent_fallback.tcl]

set pid [getPID]
set np [getNP]
set LOCAL [expr {$pid == 0 ? {1 2 3} : {4 5 6}}]
set lines {}
proc R {key val} { global lines; lappend lines "RES-$key $val" }

proc build {{maxit 50}} {
  global pid LOCAL
  wipe
  model basic -ndm 3 -ndf 3
  set ks [expr {$pid == 0 ? {0 1 2 3} : {3 4 5 6}}]
  foreach k $ks {
    set i 0
    foreach xy {{0 0} {1 0} {1 1} {0 1}} {
      node [expr {4*$k + $i + 1}] [lindex $xy 0] [lindex $xy 1] $k
      incr i
    }
  }
  nDMaterial ElasticIsotropic 1 200.0 0.3
  foreach e $LOCAL {
    set b [expr {4*($e - 1) + 1}]
    element LadrunoBrick $e $b [expr {$b+1}] [expr {$b+2}] [expr {$b+3}] \
        [expr {$b+4}] [expr {$b+5}] [expr {$b+6}] [expr {$b+7}] 1 -geom corot
  }
  if {$pid == 0} { foreach n {1 2 3 4} { fix $n 1 1 1 } }
  timeSeries Linear 1
  pattern Plain 1 1 {
    if {[getPID] == 1} { foreach n {25 26 27 28} { load $n 0.25 0.0 0.0 } }
  }
  constraints Transformation
  numberer ParallelPlain
  system Mumps -ICNTL14 200
  test NormUnbalance 1.0e-8 $maxit 0
  algorithm Newton
  integrator LoadControl 0.1
  analysis Static
}

R np $np
build
R switch-all [catch {setParameter -val 1 corotTangent}]
R mode-local [lindex [eleResponse [lindex $LOCAL 0] tangentMode] 0]
R umbrella [catch {setParameter -val 1 exactTangent}]
R refusal-ele2 [catch {setParameter -val 1 -ele 2 corotTangent}]

setParameter -val 0 -ele {*}$LOCAL corotTangent
set rcs {}; set its {}
for {set s 0} {$s < 6} {incr s} {
  if {$s == 3} { setParameter -val 1 -ele {*}$LOCAL corotTangent }
  lappend rcs [analyze 1]
  lappend its [testIter]
}
R rc $rcs
R iters $its

build 4
if {[catch {analyze_with_tangent_fallback 4 {} [list [list ele $LOCAL corotTangent]] 1 0} n]} {
  set n "ERROR $n"
}
R recipe-fallbacks $n
R recipe-u13 [nodeDisp 13 1]

build 4
set tok [expr {$pid == 0 ? "corotTangent" : "dualTangent"}]
if {[catch {analyze_with_tangent_fallback 2 {} [list [list ele $LOCAL $tok]]} msg]} {
  R recipe-rank-refusal raised
} else {
  R recipe-rank-refusal not-raised
}

build
reliability
sensitivityAlgorithm -computeAtEachStep
R ddm-robust [catch {setParameter -val 0 -ele {*}$LOCAL corotTangent}]
R done 1

set fh [open [file join $OUT "wp274_mp_tcl_rank$pid.txt"] w]
puts $fh [join $lines "\n"]
close $fh
foreach ln $lines { puts "\[rank $pid\] $ln" }
barrier
wipe
