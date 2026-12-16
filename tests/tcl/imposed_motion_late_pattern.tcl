# imposedMotion added AFTER an analysis exists must be enforced.
#
# `pattern MultipleSupport` is added to the domain before its { } body runs,
# so Domain::addLoadPattern sees no SPs and does not flag domainChange().
# `imposedMotion` used to hand its ImposedMotionSP straight to the pattern
# (LoadPattern::addSP_Constraint flags nothing), so the constraint handler
# was never re-run: the dof stayed free and the node did not follow the
# ground motion. The fix routes the SP through Domain::addSP_Constraint(sp,
# patternTag), which calls domainChange() like the plain `sp` command does.
#
# Three cases, each on a fresh model (1-dof mass on a truss spring, no loads,
# so a free node stays at 0 while the prescribed displacement is c*t):
#   late       pattern added after `analyze`, ImposedMotionSP
#   late-other pattern added after `analyze`, ImposedMotionSP1 (-other)
#   early      pattern defined before the first `analyze` (must be unchanged)
#
# Runnable by hand: OpenSees.exe imposed_motion_late_pattern.tcl
# Prints "SELF-TEST: PASS" and exits 0 on success.

set c   1.0e-3   ;# prescribed displacement rate: u(t) = c * t
set dt  0.01
set nPre  5      ;# steps before the pattern exists (late cases)
set nPost 10     ;# steps with the pattern active

proc buildModel {} {
    wipe
    model basic -ndm 1 -ndf 1
    node 1 0.0
    node 2 1.0
    fix 1 1
    mass 2 1.0
    uniaxialMaterial Elastic 1 100.0
    element truss 1 1 2 1.0 1
}

proc setupAnalysis {} {
    constraints Transformation
    numberer Plain
    system BandGeneral
    test NormDispIncr 1.0e-12 10 0
    algorithm Newton
    integrator Newmark 0.5 0.25
    analysis Transient
}

proc addMotionPattern {other} {
    global c
    timeSeries Linear   11 -factor $c
    timeSeries Constant 12 -factor $c
    timeSeries Constant 13 -factor 0.0
    pattern MultipleSupport 7 {
        groundMotion 1 Plain -disp 11 -vel 12 -accel 13
        if {$other} {
            imposedMotion 2 1 1 -other
        } else {
            imposedMotion 2 1 1
        }
    }
}

# returns the worst |u - c*t| over the steps with the pattern active
proc runCase {name late other} {
    global c dt nPre nPost
    buildModel
    if {$late} {
        setupAnalysis
        if {[analyze $nPre $dt] != 0} {
            puts "FAIL $name: pre-pattern analyze failed"
            return 1.0e30
        }
        addMotionPattern $other      ;# no wipeAnalysis, no explicit domainChange
    } else {
        addMotionPattern $other
        setupAnalysis
    }
    set worst 0.0
    for {set i 0} {$i < $nPost} {incr i} {
        if {[analyze 1 $dt] != 0} {
            puts "FAIL $name: analyze failed at step $i"
            return 1.0e30
        }
        set t [getTime]
        set u [nodeDisp 2 1]
        set err [expr {abs($u - $c * $t)}]
        if {$err > $worst} { set worst $err }
    }
    puts [format "%-11s t=%.4f  u=%.6e  target=%.6e  max|err|=%.3e" \
              $name $t $u [expr {$c * $t}] $worst]
    return $worst
}

set tol 1.0e-12
set failed 0
foreach {name late other} {late 1 0  late-other 1 1  early 0 0  early-other 0 1} {
    set worst [runCase $name $late $other]
    if {$worst > $tol} {
        puts "FAIL $name: node 2 does not follow the imposed displacement (max|err| = $worst)"
        set failed 1
    }
}

wipe
if {$failed} {
    puts "SELF-TEST: FAIL"
    exit 1
}
puts "SELF-TEST: PASS"
exit 0
