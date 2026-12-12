# WP-274: OpenSeesSP is NOT supported (owner, 2026-11-30: the fork runs OpenSeesMP). This deck
# only checks that the switch is refused by name there:
#   mpiexec -n 3 dist\bin\OpenSeesSP.exe tests\_testbed\wp274_sp_deck.tcl
# Expected: RES-sp-setParameter 1 and RES-sp-contactTangent 1, each with the message
#   "... not supported under OpenSeesSP; use OpenSees or OpenSeesMP".
# (Sequential OpenSees.exe on the same deck: RES-sp-setParameter 0, RES-sp-contactTangent 1 --
#  there is no contact 1.)

model basic -ndm 3 -ndf 3
set t 1
for {set k 0} {$k <= 1} {incr k} {
  foreach xy {{0 0} {1 0} {1 1} {0 1}} {
    node $t [lindex $xy 0] [lindex $xy 1] $k
    incr t
  }
}
nDMaterial ElasticIsotropic 1 200.0 0.3
element LadrunoBrick 1 1 2 3 4 5 6 7 8 1 -geom corot
foreach n {1 2 3 4} { fix $n 1 1 1 }
puts "RES-sp-setParameter [catch {setParameter -val 1 corotTangent}]"
puts "RES-sp-contactTangent [catch {contactTangent 1 exact}]"
