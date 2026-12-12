# Ladruno WP-263 (review m2): the -dualTangent tangent of the IMPL-EX EXPLICIT pass, observed directly.
#
# `model testNDMaterial` / `ndTest` (WP-248) sets trial strains without committing, so the trial tangent
# is the explicit-pass one and a central FD of trial stresses is the derivative of the explicit map
# (committed history fixed). For LadrunoRCConcrete -implex, ThreeDimensional and PlaneStress views:
#   TAN <view> <mode> <rel err of getTangent vs FD of the trial map>
#   POST <view> <mode> <rel diff of the post-commit tangent vs the trial tangent at the same strain>
# mode 3 = -dualTangent (must match the FD; after commit it keeps the explicit tangent, review m1);
# mode 0 = default (the frozen-damage secant: must MISS the FD).
#
# Run standalone:  dist\bin\OpenSees.exe tests\tcl\wp263_rc_dual_implex.tcl
# Driven by:       tests/test_ladrunoRCConcrete_dual.py::test_implex_explicit_pass_tangent_ndtest

set E 30000.0
set nu 0.2
set bb [list -Ce 0.0 0.0007 0.0020 0.0100 -Cs 0.0 24.0 30.0 5.0 -Cd 0.0 0.0 0.25 0.8888888888888888 \
            -Te 0.0 0.0001 0.0010 0.0040 -Ts 0.0 3.0 0.5 0.0 -Td 0.0 0.0 0.9 0.999 -Kc 0.6666666666666666]

wipe
model testNDMaterial
eval nDMaterial LadrunoRCConcrete 1 $E $nu $bb -implex -beta
eval nDMaterial LadrunoRCConcrete 3 $E $nu $bb -implex -beta -dualTangent

proc relnorm {A B} {
    set num 0.0; set den 0.0
    foreach a $A b $B { set num [expr {$num + ($a - $b) * ($a - $b)}]; set den [expr {$den + $b * $b}] }
    expr {sqrt($num) / (sqrt($den) + 1e-300)}
}
# FD of the trial map (no commit): column j = (s(e + h e_j) - s(e - h e_j)) / 2h, row-major like getTangent
proc fdTangent {e h} {
    set n [llength $e]
    set cols {}
    for {set j 0} {$j < $n} {incr j} {
        set ep $e; set em $e
        lset ep $j [expr {[lindex $e $j] + $h}]
        lset em $j [expr {[lindex $e $j] - $h}]
        eval ndTest strain $ep; set sp [ndTest getStress]
        eval ndTest strain $em; set sm [ndTest getStress]
        set c {}
        foreach a $sp b $sm { lappend c [expr {($a - $b) / (2.0 * $h)}] }
        lappend cols $c
    }
    set T {}
    for {set i 0} {$i < $n} {incr i} { for {set j 0} {$j < $n} {incr j} { lappend T [lindex $cols $j $i] } }
    return $T
}

foreach view {ThreeDimensional PlaneStress} {
    foreach mode {0 3} {
        set tag [expr {$mode == 3 ? 3 : 1}]
        ndTest material $tag $view
        # tension + shear past the crack, committed step by step (the IMPL-EX history: xt_old, xt)
        set nstep 8
        for {set k 1} {$k <= $nstep} {incr k} {
            set t [expr {$k / double($nstep)}]
            if {$view eq "ThreeDimensional"} {
                set e [list [expr {6.0e-4 * $t}] [expr {-1.0e-4 * $t}] [expr {-1.2e-4 * $t}] [expr {5.0e-4 * $t}] 0.0 0.0]
            } else {
                set e [list [expr {6.0e-4 * $t}] [expr {-1.0e-4 * $t}] [expr {5.0e-4 * $t}]]
            }
            eval ndTest strain $e
            ndTest commit
        }
        # the explicit-pass trial at the next step: tangent vs FD of the trial map
        set t [expr {($nstep + 1) / double($nstep)}]
        if {$view eq "ThreeDimensional"} {
            set e [list [expr {6.0e-4 * $t}] [expr {-1.0e-4 * $t}] [expr {-1.2e-4 * $t}] [expr {5.0e-4 * $t}] 0.0 0.0]
        } else {
            set e [list [expr {6.0e-4 * $t}] [expr {-1.0e-4 * $t}] [expr {5.0e-4 * $t}]]
        }
        eval ndTest strain $e
        set C [ndTest getTangent]
        set Cfd [fdTangent $e 1.0e-8]
        puts "TAN $view $mode [relnorm $C $Cfd]"
        # back to the trial strain, commit, and read the tangent the next step starts from
        eval ndTest strain $e
        set Ctr [ndTest getTangent]
        ndTest commit
        set Cpost [ndTest getTangent]
        puts "POST $view $mode [relnorm $Cpost $Ctr]"
    }
}
puts "WP263-NDTEST: DONE"
