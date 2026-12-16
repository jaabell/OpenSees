"""Self-test for quirk-lint rule `tcl-integrator-install` (WP-171 follow-up).

One file per rule (WP-162). Run: pytest -q ci/test_quirk_tcl_integrator_install.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _quirk_testkit as kit  # noqa: E402
import check_quirk_patterns as cq  # noqa: E402

HEAD = """
static int
ladrunoSpecifyIntegratorImpl(ClientData clientData, Tcl_Interp *interp, int argc,
		  TCL_Char **argv)
{
  if (argc < 2) {
      return TCL_ERROR;
  }
"""
TAIL = """
  else {
    return TCL_ERROR;
  }
  return TCL_OK;
}

int
specifyIntegrator(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  theTransientIntegrator = 0;
  return 0;
}
"""
GOOD_STATIC = """
  if (strcmp(argv[1],"LoadControl") == 0) {
      theStaticIntegrator = new LoadControl(1.0, 1, 1.0, 1.0);
  if (theStaticAnalysis != 0)
    ladrunoSetIntegratorIfAny(theStaticAnalysis, theStaticIntegrator);
  }
"""
GOOD_TRANSIENT = """
  else if (strcmp(argv[1],"Newmark") == 0) {
    theTransientIntegrator = (TransientIntegrator*)OPS_Newmark();
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);
  }
"""
# the stock shape of the five defective branches
BAD = """
  else if ((strcmp(argv[1],"TRBDF2") == 0) || (strcmp(argv[1],"Bathe") == 0)) {
    theTransientIntegrator = new TRBDF2();
  }
"""
COMMENTED = """
  /*else if (strcmp(argv[1],"ParkLMS3") == 0) {
      theTransientIntegrator = new ParkLMS3();
  }*/
"""
# reset-then-build (the stock `Transient` / `Static` branches): `= 0;` is no build
RESET_ONLY = """
  else if (strcmp(argv[1],"Transient") == 0) {
    theTransientIntegrator = 0;
    if (theTransientIntegrator == 0) {
      return TCL_ERROR;
    }
  }
"""


def _run(tmp_path, *branches):
    root = kit.tree(tmp_path, {cq.TCL_INTEGRATOR_FILE: HEAD + "".join(branches) + TAIL})
    return cq.check_tcl_integrator_install(root, kit.rel(root))


def test_flags_a_branch_that_never_installs(tmp_path):
    out = _run(tmp_path, GOOD_STATIC, BAD, GOOD_TRANSIENT)
    assert len(out) == 1, out
    assert out[0].startswith("tcl-integrator-install SRC/tcl/commands.cpp:") and "'TRBDF2'" in out[0], out


def test_passes_installing_branches_and_ignores_comments(tmp_path):
    assert _run(tmp_path, GOOD_STATIC, COMMENTED, GOOD_TRANSIENT, RESET_ONLY) == []


def test_assignments_after_the_impl_are_out_of_scope(tmp_path):
    # the `specifyIntegrator` wrapper in TAIL restores the globals; not a branch
    assert _run(tmp_path, GOOD_STATIC) == []


def test_renamed_impl_is_a_finding(tmp_path):
    root = kit.tree(tmp_path, {cq.TCL_INTEGRATOR_FILE: "int specifyIntegrator() { return 0; }\n"})
    out = cq.check_tcl_integrator_install(root, kit.rel(root))
    assert len(out) == 1 and "not found" in out[0], out


def test_the_fork_installs_every_integrator():
    root = Path(__file__).resolve().parent.parent
    assert cq.check_tcl_integrator_install(root, kit.rel(root)) == []
