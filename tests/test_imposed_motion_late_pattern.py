"""`imposedMotion` added after an analysis exists must be enforced.

THE DEFECT (found 2026-12-16 in the TIMs drainage-law study, a footing push
that stages a `pattern MultipleSupport` mid-analysis without `wipeAnalysis`):
the footing did not move (s ~ 1e-7 m against a 4e-4 m path) and carried a
spurious damping reaction.  The `pattern` command adds the pattern to the
domain BEFORE its body runs, so `Domain::addLoadPattern` sees no SPs and does
not call `domainChange()` (upstream f4af972cd).  `imposedMotion` then handed
its `ImposedMotionSP` straight to the pattern, and `LoadPattern::addSP_Constraint`
flags nothing, so the constraint handler was never re-run and the dof stayed
free.  A plain `sp` was unaffected: it goes through
`Domain::addSP_Constraint(sp, patternTag)`, which calls `domainChange()`.

THE FIX routes both `imposedMotion` commands (classic Tcl
`TclCommand_addImposedMotionSP`, openseespy/interpreter `OPS_ImposedMotionSP`)
through `Domain::addSP_Constraint(sp, patternTag)`.

Model: 1-dof mass on a truss spring, no loads, so a free node stays at 0 while
the prescribed displacement is c*t.  Cases: pattern added after `analyze`
(ImposedMotionSP and the `-other` ImposedMotionSP1), and the pattern defined
before the first `analyze`, which must be unchanged.

Deck: tests/tcl/imposed_motion_late_pattern.tcl (also runnable by hand).
"""
import os
import subprocess
from pathlib import Path

import pytest

pytestmark = [pytest.mark.zone_a]

REPO = Path(__file__).resolve().parents[1]
DECK = REPO / "tests" / "tcl" / "imposed_motion_late_pattern.tcl"

C = 1.0e-3
DT = 0.01
N_PRE = 5
N_POST = 10
TOL = 1.0e-12


def _find_exe():
    exe = os.environ.get("LADRUNO_TCL_EXE")
    if exe:
        return exe if Path(exe).exists() else None
    cand = REPO / "dist" / "bin" / ("OpenSees.exe" if os.name == "nt" else "OpenSees")
    return str(cand) if cand.exists() else None


TCL_EXE = _find_exe()
needs_exe = pytest.mark.skipif(
    TCL_EXE is None,
    reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)",
)


@needs_exe
def test_classic_tcl_imposed_motion_after_analyze_is_enforced():
    env = dict(os.environ, LADRUNO_OPENSEES_QUIET="1")
    # stdin=DEVNULL + utf-8/replace: the Windows capture traps recorded in
    # tests/_testbed/subprocess_run.py.
    proc = subprocess.run(
        [TCL_EXE, str(DECK)],
        cwd=str(DECK.parent),
        env=env,
        stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        encoding="utf-8",
        errors="replace",
        timeout=300,
    )
    out = proc.stdout
    assert "SELF-TEST: PASS" in out and proc.returncode == 0, (
        f"imposedMotion late-pattern deck failed (rc={proc.returncode}):\n{out}"
    )


# --------------------------------------------------------------------------
# openseespy mirror: OPS_ImposedMotionSP is a second code path.
# --------------------------------------------------------------------------

def _ops():
    from _testbed import ops
    return ops


def _run_py(ops, late, other):
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 1.0)
    ops.fix(1, 1)
    ops.mass(2, 1.0)
    ops.uniaxialMaterial("Elastic", 1, 100.0)
    ops.element("truss", 1, 1, 2, 1.0, 1)

    def analysis():
        ops.constraints("Transformation")
        ops.numberer("Plain")
        ops.system("BandGeneral")
        ops.test("NormDispIncr", 1.0e-12, 10, 0)
        ops.algorithm("Newton")
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")

    def pattern():
        ops.timeSeries("Linear", 11, "-factor", C)
        ops.timeSeries("Constant", 12, "-factor", C)
        ops.timeSeries("Constant", 13, "-factor", 0.0)
        ops.pattern("MultipleSupport", 7)
        ops.groundMotion(1, "Plain", "-disp", 11, "-vel", 12, "-accel", 13)
        if other:
            ops.imposedMotion(2, 1, 1, "-other")
        else:
            ops.imposedMotion(2, 1, 1)

    if late:
        analysis()
        assert ops.analyze(N_PRE, DT) == 0
        pattern()  # no wipeAnalysis, no explicit domainChange
    else:
        pattern()
        analysis()

    worst = 0.0
    for _ in range(N_POST):
        assert ops.analyze(1, DT) == 0
        worst = max(worst, abs(ops.nodeDisp(2, 1) - C * ops.getTime()))
    ops.wipe()
    return worst


@pytest.mark.parametrize("late", [True, False], ids=["late", "early"])
@pytest.mark.parametrize("other", [False, True], ids=["sp", "sp1-other"])
def test_openseespy_imposed_motion_follows_the_ground_motion(late, other):
    ops = _ops()
    worst = _run_py(ops, late, other)
    assert worst <= TOL, (
        f"node 2 does not follow the imposed displacement "
        f"(late={late}, other={other}): max|u - c t| = {worst:.3e}"
    )
