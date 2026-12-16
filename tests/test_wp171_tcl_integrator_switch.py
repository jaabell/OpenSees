"""WP-171 follow-up -- every classic-Tcl `integrator` branch installs on a live analysis.

Stock `specifyIntegrator` (renamed `ladrunoSpecifyIntegratorImpl` in WP-171) has
six transient branches that build the integrator but never hand it to an
existing analysis: TRBDF2/Bathe, TRBDF3/Bathe3, Houbolt, BackwardEuler and
GimmeMCK/ZZTop. Switched after `analysis Transient`, the command returned TCL_OK,
printed nothing, and the analysis kept integrating with the OLD integrator
(`analysis Transient` cannot recover it: it returns at once when a transient
analysis exists). Found downstream when a `BackwardEuler` push gave Newmark's
results to the eighth digit.

openseespy never had the hole: `OPS_Integrator` installs every factory result
through `OpenSeesCommands::setTransientIntegrator`. The parity tests below pin
that premise.

OBSERVABLE: an undamped 1-DOF oscillator (k = 39.48, m = 1, constant load 1,
T = 1 s) runs Newmark 0.5 0.25 for 2 steps of 0.1, switches, then runs 40 more.
The trapezoidal rule keeps the amplitude; the L-stable / dissipative
integrators damp it. The switched run must match a `wipeAnalysis` + full rebuild
with the same integrator, and must differ from staying on Newmark.
"""
import os
import subprocess
from pathlib import Path

import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

DT = 0.1
N_PRE, N_POST = 2, 40

# (integrator args, Tcl spelling) -- the six branches that were missing the
# install, under both of their names where they have two.
SWITCHED = [
    pytest.param(("TRBDF2",), id="TRBDF2"),
    pytest.param(("Bathe",), id="Bathe"),
    pytest.param(("TRBDF3",), id="TRBDF3"),
    pytest.param(("Bathe3",), id="Bathe3"),
    pytest.param(("Houbolt",), id="Houbolt"),
    pytest.param(("BackwardEuler",), id="BackwardEuler"),
    pytest.param(("BackwardEuler", 1), id="BackwardEuler-1"),
    # premise: a branch that always installed
    pytest.param(("HHT", 0.7), id="HHT-premise"),
]


# --- classic Tcl ---------------------------------------------------------------
REPO = Path(__file__).resolve().parents[1]


def _find_exe():
    exe = os.environ.get("LADRUNO_TCL_EXE")
    if exe:
        return exe if Path(exe).exists() else None
    cand = REPO / "dist" / "bin" / ("OpenSees.exe" if os.name == "nt" else "OpenSees")
    return str(cand) if cand.exists() else None


TCL_EXE = _find_exe()

TCL_MODEL = """
model basic -ndm 1 -ndf 1
node 1 0.0; node 2 0.0; fix 1 1; mass 2 1.0
uniaxialMaterial Elastic 1 39.48
element zeroLength 1 1 2 -mat 1 -dir 1
timeSeries Constant 1; pattern Plain 1 1 { load 2 1.0 }
"""
TCL_SETUP = """
constraints Plain; numberer Plain; system BandGeneral
test NormDispIncr 1e-12 20 0; algorithm Newton
"""
TCL_RUN = """
set amp 0.0
for {set i 0} {$i < %d} {incr i} {
  if {[analyze 1 %g] != 0} { puts "ANALYZE-FAILED"; break }
  if {$i >= %d} { set a [expr {abs([nodeDisp 2 1] - 1.0/39.48)}]; if {$a > $amp} { set amp $a } }
}
puts "AMP $amp"
puts "DISP [nodeDisp 2 1]"
""" % (N_POST, DT, N_POST // 2)


def _tcl_deck(switch, mode):
    """mode: 'switch' (plain integrator call), 'rebuild' (wipeAnalysis first),
    'stay' (keep Newmark)."""
    integ = "integrator " + " ".join(str(a) for a in switch)
    deck = TCL_MODEL + TCL_SETUP + "integrator Newmark 0.5 0.25\nanalysis Transient\n"
    deck += "analyze %d %g\n" % (N_PRE, DT)
    if mode == "switch":
        deck += 'puts "RC [catch {%s} m]"\n' % integ
    elif mode == "rebuild":
        deck += "wipeAnalysis\n" + TCL_SETUP + integ + "\nanalysis Transient\n"
    deck += TCL_RUN + 'puts "DECK-DONE"\n'
    return deck


def _run_tcl(deck_text, tmp_path, name):
    deck = tmp_path / f"{name}.tcl"
    deck.write_text(deck_text)
    env = dict(os.environ, LADRUNO_OPENSEES_QUIET="1")
    # stdin=DEVNULL: see tests/test_wp103_getstringfromall_tcl.py (WinError 6).
    proc = subprocess.run([TCL_EXE, str(deck)], capture_output=True, text=True,
                          timeout=120, env=env, cwd=str(tmp_path),
                          stdin=subprocess.DEVNULL)
    out = proc.stdout + proc.stderr
    assert proc.returncode == 0, f"exit {proc.returncode}:\n{out}"
    assert "DECK-DONE" in out and "ANALYZE-FAILED" not in out, out

    def val(tag):
        return [float(ln.split()[1]) for ln in out.splitlines() if ln.startswith(tag + " ")][0]

    return out, val("AMP"), val("DISP")


@pytest.mark.skipif(TCL_EXE is None,
                    reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
@pytest.mark.parametrize("switch", SWITCHED)
def test_classic_tcl_switch_installs_on_live_analysis(switch, tmp_path):
    out, amp_sw, disp_sw = _run_tcl(_tcl_deck(switch, "switch"), tmp_path, "switch")
    assert "RC 0" in out, out
    _, amp_rb, disp_rb = _run_tcl(_tcl_deck(switch, "rebuild"), tmp_path, "rebuild")
    _, amp_nm, _ = _run_tcl(_tcl_deck(switch, "stay"), tmp_path, "stay")
    assert amp_sw == pytest.approx(amp_rb, rel=1e-9, abs=1e-12), (
        f"switched run {amp_sw} != rebuilt run {amp_rb} (Newmark: {amp_nm}):\n{out}")
    assert disp_sw == pytest.approx(disp_rb, rel=1e-9, abs=1e-12)
    # Rebuilt amplitudes on this model: TRBDF2/HHT 0.7 ~0.93 x Newmark, the
    # L-stable ones 0.56-0.65 x; a 2 % margin separates all of them.
    assert amp_sw < 0.98 * amp_nm, (
        f"{switch[0]} did not damp the oscillator ({amp_sw} vs Newmark {amp_nm}): "
        "the analysis kept the previous integrator")


@pytest.mark.skipif(TCL_EXE is None,
                    reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
@pytest.mark.parametrize("name", ["GimmeMCK", "ZZTop"])
def test_classic_tcl_gimmemck_switch_installs(name, tmp_path):
    """GimmeMCK is a matrix-extraction integrator, not a time stepper, so the
    oscillator amplitude is no observable. Its `newStep` announces itself
    whenever dt > 0 ("dT will be ignored"): that line appears only when the
    analysis actually calls the new integrator."""
    deck = TCL_MODEL + TCL_SETUP + "integrator Newmark 0.5 0.25\nanalysis Transient\n"
    deck += "analyze 1 %g\n" % DT
    deck += 'puts "RC [catch {integrator %s 1.0 0.0 0.0} m]"\n' % name
    deck += 'catch {analyze 1 %g}\nputs "DECK-DONE"\n' % DT
    tdeck = tmp_path / "mck.tcl"
    tdeck.write_text(deck)
    proc = subprocess.run([TCL_EXE, str(tdeck)], capture_output=True, text=True,
                          timeout=120, env=dict(os.environ, LADRUNO_OPENSEES_QUIET="1"),
                          cwd=str(tmp_path), stdin=subprocess.DEVNULL)
    out = proc.stdout + proc.stderr
    assert proc.returncode == 0 and "DECK-DONE" in out, out
    assert "RC 0" in out, out
    assert "GimmeMCK::newStep() - dT will be ignored" in out, (
        "the analysis kept integrating with Newmark:\n" + out)


# --- openseespy parity (premise: always installed) ------------------------------
def _py_run(switch, rebuild):
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 0.0)
    ops.fix(1, 1)
    ops.mass(2, 1.0)
    ops.uniaxialMaterial("Elastic", 1, 39.48)
    ops.element("zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0)

    def setup():
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system("BandGeneral")
        ops.test("NormDispIncr", 1e-12, 20, 0)
        ops.algorithm("Newton")

    setup()
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    assert ops.analyze(N_PRE, DT) == 0
    if rebuild:
        ops.wipeAnalysis()
        setup()
        ops.integrator(*switch)
        ops.analysis("Transient")
    else:
        ops.integrator(*switch)
    amp = 0.0
    for i in range(N_POST):
        assert ops.analyze(1, DT) == 0
        if i >= N_POST // 2:
            amp = max(amp, abs(ops.nodeDisp(2, 1) - 1.0 / 39.48))
    return amp


@pytest.mark.parametrize("switch", SWITCHED)
def test_openseespy_switch_matches_rebuild(switch):
    assert _py_run(switch, False) == pytest.approx(_py_run(switch, True), rel=1e-9, abs=1e-12)
