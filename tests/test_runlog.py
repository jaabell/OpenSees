"""Optional run record (SRC/utility/RunLog): one JSON file per run, schema
esmeralda-run/1, written only when ESMERALDA_RUNLOG_DIR and SLURM_JOB_ID are set.

Every case runs a separate process, because the record is set up at start-up.
Tcl cases need OPENSEES_EXE (the Tcl OpenSees executable); the OpenSeesMP case
needs OPENSEESMP_EXE and mpiexec (on PATH or in MPIEXEC). The Python case uses
the opensees module found by this interpreter.
"""
import glob
import hashlib
import json
import os
import shutil
import stat
import subprocess
import sys

import pytest

EXE = os.environ.get("OPENSEES_EXE")
MP_EXE = os.environ.get("OPENSEESMP_EXE")
MPIEXEC = os.environ.get("MPIEXEC") or shutil.which("mpiexec")

needs_tcl = pytest.mark.skipif(not EXE or not os.path.isfile(EXE),
                               reason="OPENSEES_EXE is unset or does not name a file")

SECRET = "runlog-test-secret-7f3a"

TCL_MODEL = """
wipe
model basic -ndm 2 -ndf 2
node 1 0 0; node 2 1 0; node 3 1 1; node 4 0 1
fix 1 1 1; fix 2 0 1
nDMaterial ElasticIsotropic 1 1000 0.25
uniaxialMaterial Steel01 2 10 1000 0.01
element quad 1 1 2 3 4 1.0 PlaneStrain 1
element truss 2 1 3 1.0 2
recorder Node -file disp.out -node 3 -dof 1 2 disp
pattern Plain 1 Linear { load 3 1 0 }
system UmfPack; numberer RCM; constraints Plain
test NormDispIncr 1e-8 20 0; algorithm Newton
integrator LoadControl 0.1
analysis Static
analyze 10
loadConst -time 0.0
wipeAnalysis
system BandGen; numberer Plain; constraints Transformation
test EnergyIncr 1e-10 10; algorithm Newton
integrator Newmark 0.5 0.25
analysis Transient
for {set i 0} {$i < 5} {incr i} { analyze 2 0.01 }
"""

# the truss yields at 10; a load of 30 with a 3-iteration cap fails to converge
TCL_FAILING = """
wipe
model basic -ndm 1 -ndf 1
node 1 0; node 2 1
fix 1 1
uniaxialMaterial Steel01 1 10 1000 0.001
element zeroLength 1 1 2 -mat 1 -dir 1
pattern Plain 1 Linear { load 2 1 }
system UmfPack; numberer Plain; constraints Plain
test NormDispIncr 1e-14 3 0; algorithm Newton
integrator LoadControl 30.0
analysis Static
set ok [analyze 1]
"""


def env_for(spool, job="4242", step="1", extra=None):
    env = {k: v for k, v in os.environ.items()
           if not k.startswith("SLURM_") and k != "ESMERALDA_RUNLOG_DIR"}
    env["RUNLOG_TEST_SECRET"] = SECRET
    if spool is not None:
        env["ESMERALDA_RUNLOG_DIR"] = str(spool)
    if job is not None:
        env["SLURM_JOB_ID"] = job
        env["SLURM_STEP_ID"] = step
        env["SLURM_JOB_NODELIST"] = "node[01-02],gpu7"
        env["SLURM_NTASKS"] = "1"
    if extra:
        env.update(extra)
    return env


def run_tcl(tmp_path, text, env, name="model.tcl"):
    script = tmp_path / name
    script.write_text(text)
    proc = subprocess.run([EXE, name], cwd=tmp_path, env=env, capture_output=True,
                          text=True, timeout=120)
    return proc, script


def records(spool):
    return sorted(glob.glob(os.path.join(str(spool), "*")))


def load_one(spool):
    files = records(spool)
    assert len(files) == 1, files
    with open(files[0]) as f:
        text = f.read()
    return files[0], text, json.loads(text)


@needs_tcl
def test_record_tcl(tmp_path):
    spool = tmp_path / "spool"
    spool.mkdir()
    proc, script = run_tcl(tmp_path, TCL_MODEL, env_for(spool))
    assert proc.returncode == 0, proc.stderr

    path, text, rec = load_one(spool)
    name = os.path.basename(path)
    assert name.startswith("4242.1.opensees.") and name.endswith(".json")
    assert not name.endswith(".tmp")
    assert stat.S_IMODE(os.stat(path).st_mode) == 0o600

    # no environment content beyond the Slurm fields
    assert SECRET not in text
    assert str(tmp_path) not in text          # no absolute paths

    assert rec["schema"] == "esmeralda-run/1" and rec["app"] == "opensees"
    assert rec["slurm"]["job_id"] == 4242 and rec["slurm"]["step_id"] == 1
    assert rec["slurm"]["nodes"] == ["node01", "node02", "gpu7"]
    assert rec["exit"] == "ok" and rec["final"] is True
    assert rec["interpreter"] == "tcl"
    assert rec["input"]["script"] == "model.tcl"
    assert rec["input"]["script_sha256"] == hashlib.sha256(script.read_bytes()).hexdigest()

    m = rec["model"]
    assert (m["ndm"], m["ndf"], m["n_nodes"], m["n_elements"], m["n_equations"]) == (2, 2, 4, 2, 5)
    assert m["element_types"] == {"FourNodeQuad": 1, "Truss": 1}
    assert m["material_types"] == {"ElasticIsotropicMaterial": 1, "Steel01": 1}

    static, transient = rec["analysis"]
    assert static["kind"] == "Static" and static["analyze_calls"] == 1 and static["steps"] == 10
    assert static["options"] == {"system": "UmfPack", "numberer": "RCM", "constraints": "Plain",
                                 "test": "NormDispIncr", "test_tol": 1e-8, "algorithm": "Newton",
                                 "integrator": "LoadControl", "analysis": "Static"}
    assert static["dt_min"] == pytest.approx(0.1) and static["dt_max"] == pytest.approx(0.1)
    assert static["iterations_total"] >= static["steps"] and static["iterations_max"] >= 1
    assert static["convergence_failures"] == 0 and static["failed_calls"] == 0

    # five analyze calls with the same options make one segment
    assert transient["kind"] == "Transient" and transient["analyze_calls"] == 5
    assert transient["steps"] == 10 and transient["dt_min"] == pytest.approx(0.01)
    assert transient["options"]["test"] == "EnergyIncr" and transient["options"]["test_tol"] == 1e-10
    assert rec["options"] == transient["options"]

    for seg in rec["analysis"]:
        ph = seg["phases_s"]
        assert set(ph) == {"assemble", "solve", "io"} and min(ph.values()) >= 0
        assert sum(ph.values()) == pytest.approx(seg["wall_s"], rel=1e-6, abs=1e-9)

    assert rec["io"]["recorders"] == 1 and rec["io"]["files_written"] == 1
    assert rec["io"]["bytes_written"] == os.path.getsize(tmp_path / "disp.out")
    assert rec["peak_rss_kb"] > 0


@needs_tcl
def test_convergence_failure_counted(tmp_path):
    spool = tmp_path / "spool"
    spool.mkdir()
    proc, _ = run_tcl(tmp_path, TCL_FAILING, env_for(spool))
    assert proc.returncode == 0, proc.stderr
    _, _, rec = load_one(spool)
    (seg,) = rec["analysis"]
    assert seg["convergence_failures"] == 1 and seg["failed_calls"] == 1 and seg["steps"] == 0
    assert seg["iterations_max"] == 3


@needs_tcl
def test_script_error_is_recorded(tmp_path):
    spool = tmp_path / "spool"
    spool.mkdir()
    proc, _ = run_tcl(tmp_path, "model basic -ndm 1 -ndf 1\nnot_a_command\n", env_for(spool))
    _, _, rec = load_one(spool)
    assert rec["exit"] == "error" and rec["analysis"] == []


@needs_tcl
@pytest.mark.parametrize("spool_set,job_set", [(False, True), (True, False)])
def test_disabled_writes_nothing(tmp_path, spool_set, job_set):
    spool = tmp_path / "spool"
    spool.mkdir()
    env = env_for(spool if spool_set else None, job="4242" if job_set else None)
    proc, _ = run_tcl(tmp_path, TCL_MODEL, env)
    assert proc.returncode == 0, proc.stderr
    assert records(spool) == []


@needs_tcl
def test_unwritable_spool_does_not_stop_the_run(tmp_path):
    proc, _ = run_tcl(tmp_path, TCL_MODEL + 'puts "FINISHED [nodeDisp 3 1]"\n',
                      env_for(tmp_path / "does-not-exist"))
    assert proc.returncode == 0
    assert "FINISHED" in proc.stdout + proc.stderr
    assert proc.stderr.count("could not write") == 1


def test_record_python(tmp_path):
    pytest.importorskip("opensees")
    spool = tmp_path / "spool"
    spool.mkdir()
    script = tmp_path / "model.py"
    script.write_text(
        "import opensees as ops\n"
        "ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)\n"
        "for i, (x, y) in enumerate([(0, 0), (1, 0), (1, 1), (0, 1)], 1): ops.node(i, x, y)\n"
        "ops.fix(1, 1, 1); ops.fix(2, 0, 1)\n"
        "ops.nDMaterial('ElasticIsotropic', 1, 1000, 0.25)\n"
        "ops.element('quad', 1, 1, 2, 3, 4, 1.0, 'PlaneStrain', 1)\n"
        "ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(3, 1, 0)\n"
        "ops.system('UmfPack'); ops.numberer('RCM'); ops.constraints('Plain')\n"
        "ops.test('NormUnbalance', 1e-6, 10); ops.algorithm('Newton')\n"
        "ops.integrator('LoadControl', 0.25); ops.analysis('Static')\n"
        "assert ops.analyze(4) == 0\n"
        "ops.test('FixedNumIter', 5)\n"
        "print('DONE')\n")
    proc = subprocess.run([sys.executable, "model.py"], cwd=tmp_path, env=env_for(spool, job="77", step="0"),
                          capture_output=True, text=True, timeout=120)
    assert proc.returncode == 0 and "DONE" in proc.stdout, proc.stderr
    _, text, rec = load_one(spool)
    assert SECRET not in text
    assert rec["interpreter"] == "python" and "exit" not in rec and rec["final"] is True
    assert rec["input"]["script"] == "model.py"
    (seg,) = rec["analysis"]
    assert seg["steps"] == 4 and seg["options"]["test_tol"] == 1e-6
    # test FixedNumIter after the analysis has no tolerance, and the
    # argument parsing of the command is unaffected
    assert rec["options"]["test"] == "NormUnbalance"


@pytest.mark.skipif(not MP_EXE or not os.path.isfile(MP_EXE) or not MPIEXEC,
                    reason="set OPENSEESMP_EXE (and have mpiexec on PATH or in MPIEXEC)")
def test_record_openseesmp(tmp_path):
    spool = tmp_path / "spool"
    spool.mkdir()
    deck = tmp_path / "deck.tcl"
    deck.write_text(TCL_MODEL.replace("recorder Node -file disp.out",
                                      "recorder Node -file disp[getPID].out"))
    proc = subprocess.run([MPIEXEC, "-n", "2", MP_EXE, "deck.tcl"], cwd=tmp_path,
                          env=env_for(spool), capture_output=True, text=True, timeout=300)
    assert proc.returncode == 0, proc.stderr
    _, _, rec = load_one(spool)                 # rank 0 only
    assert rec["slurm"]["mpi_ranks"] == 2 and rec["mpi_reduced"] is True
    assert rec["exit"] == "ok" and rec["final"] is True
    assert rec["io"]["files_written"] == 2 and rec["io"]["recorders"] == 2
    assert rec["model"]["n_elements_all_ranks"] == 4
    assert [s["steps"] for s in rec["analysis"]] == [10, 10]
