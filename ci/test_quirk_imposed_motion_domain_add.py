"""Self-test for quirk-lint rule `imposed-motion-domain-add`.

One file per rule (WP-162). Run: pytest -q ci/test_quirk_imposed_motion_domain_add.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _quirk_testkit as kit  # noqa: E402
import check_quirk_patterns as cq  # noqa: E402

TCL, TCL_FN = cq.IMPOSED_MOTION_SITES[0]
PY, PY_FN = cq.IMPOSED_MOTION_SITES[1]

# a forward declaration first: the rule must read the definition, not the next body
DECL = """
int
TclCommand_addImposedMotionSP(ClientData clientData, Tcl_Interp *interp, int argc,
                              TCL_Char **argv);

int TclCommand_other(ClientData clientData)
{
  thePattern->addSP_Constraint(theSP);   // another command, out of scope
  return 0;
}
"""
TCL_BAD = DECL + """
int
TclCommand_addImposedMotionSP(ClientData clientData, Tcl_Interp *interp, int argc,
                              TCL_Char **argv)
{
  MultiSupportPattern *thePattern = theTclMultiSupportPattern;
  int loadPatternTag = thePattern->getTag();
  SP_Constraint *theSP = new ImposedMotionSP(nodeId, dofId, loadPatternTag, gMotionID);
  if (thePattern->addSP_Constraint(theSP) == false) {
    delete theSP;
    return TCL_ERROR;
  }
  return TCL_OK;
}
"""
TCL_GOOD = TCL_BAD.replace(
    "if (thePattern->addSP_Constraint(theSP) == false)",
    "// thePattern->addSP_Constraint(theSP) flagged nothing\n"
    "  if (theTclDomain->addSP_Constraint(theSP, loadPatternTag) == false)")
PY_BAD = """
int OPS_ImposedMotionSP()
{
    Domain* theDomain = OPS_GetDomain();
    if (thePattern->addSP_Constraint(theSP) == false) {
	delete theSP;
	return -1;
    }
    return 0;
}
"""
PY_GOOD = PY_BAD.replace("thePattern->addSP_Constraint(theSP)",
                         "theDomain->addSP_Constraint(theSP, loadPatternTag)")


def _run(tmp_path, files):
    root = kit.tree(tmp_path, files)
    return cq.check_imposed_motion_domain_add(root, kit.rel(root))


def test_flags_a_direct_pattern_add_in_both_commands(tmp_path):
    out = _run(tmp_path, {TCL: TCL_BAD, PY: PY_BAD})
    assert len(out) == 2, out
    assert out[0].startswith(f"imposed-motion-domain-add {TCL}:") and TCL_FN in out[0], out
    assert out[1].startswith(f"imposed-motion-domain-add {PY}:5:") and PY_FN in out[1], out


def test_domain_add_is_clean_and_other_functions_are_out_of_scope(tmp_path):
    assert _run(tmp_path, {TCL: TCL_GOOD, PY: PY_GOOD}) == []


def test_flags_a_renamed_function(tmp_path):
    out = _run(tmp_path, {TCL: TCL_GOOD.replace(TCL_FN, "TclCommand_renamed"), PY: PY_GOOD})
    assert len(out) == 1 and "definition not found" in out[0], out


def test_missing_files_are_skipped(tmp_path):
    assert _run(tmp_path, {"SRC/other.cpp": "int x;\n"}) == []


def test_the_live_tree_is_clean():
    root = Path(__file__).resolve().parents[1]
    assert cq.check_imposed_motion_domain_add(root, kit.rel(root)) == []
