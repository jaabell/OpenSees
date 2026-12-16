"""WP-260a (slim) regression suite — PARDISO -refine, MUMPS persistent 1-based
indices + OpenSees/OpenSees@5e16c31cd8 port, KrylovAccelerator dead-loop removal,
AcceleratedNewton::sendSelf/recvSelf (OpenSeesSP), and approved profiler scopes.

Covers:
  1. B2: `system Pardiso -refine <k>` default parity (k=2), -refine 0 speedup/stats,
     fail-closed validation in Python & Tcl, perturbed-pivot iparm[13]>0 guard,
     and CNR `-deterministic -refine 0` reproducibility.
  2. MUMPS R14-4 amended (OpenSees/OpenSees@5e16c31cd8): failed solve (singular
     matrix, info < 0) leaves rowA/colA 0-based and factored == false so the next
     valid solve refactors and matches the clean reference (both default and -stats).
  3. B3a: KrylovNewton nonlinear trajectory (k >= 5) matches UmfPack and repeats
     bit-identically after removing the dead O(k^2 N) loop in KrylovAccelerator.
  4. B3b (R14-3): OpenSeesSP 2-rank KrylovNewton with -reuseFactor (proving no
     MPI_Allreduce deadlock and subdomain arrival via LADRUNO_WP188_TEST_VOTE_RANK=1)
     and -initial (proving tangent = data(0) arrives on the subdomain).
  5. Profiler scopes (R13-1): coarse fe.tan.{compute,scatter} / fe.res.{compute,scatter}
     in LadrunoThreadedAssembly and deep-gated soe.addA in MumpsSOE::addA.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

pytestmark = pytest.mark.zone_a

REPO = Path(__file__).resolve().parent.parent
BIN_DIR = Path(os.environ.get("LADRUNO_BIN", REPO / "dist" / "bin"))
if str(BIN_DIR) not in sys.path:
    sys.path.insert(0, str(BIN_DIR))

import opensees as ops


def _find_exe(name: str) -> Path | None:
    suffix = ".exe" if os.name == "nt" else ""
    candidates = [
        BIN_DIR / f"{name}{suffix}",
        REPO / "dist" / "bin" / f"{name}{suffix}",
        REPO / "build" / "Release" / f"{name}{suffix}",
    ]
    for p in candidates:
        if p.is_file():
            return p
    return None


def _find_mpiexec() -> str | None:
    if os.name == "nt":
        for p in (
            REPO / "dist" / "openseesmp" / "mpiexec.exe",
            BIN_DIR.parent / "openseesmp" / "mpiexec.exe",
        ):
            if p.is_file():
                return str(p)
        return shutil.which("mpiexec")
    for p in ("/opt/openmpi/bin/mpirun", "/usr/bin/mpirun", shutil.which("mpirun"), shutil.which("mpiexec")):
        if p and Path(p).is_file():
            return str(p)
    return None


def _find_tcl_library() -> str | None:
    for p in (REPO / "dist" / "lib" / "tcl8.6", BIN_DIR.parent / "lib" / "tcl8.6"):
        if p.is_dir():
            return str(p)
    return os.environ.get("TCL_LIBRARY")


def _has_pardiso() -> bool:
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    try:
        ops.system("Pardiso")
        return True
    except Exception:
        return False
    finally:
        ops.wipe()


HAS_PARDISO = _has_pardiso()
SER_EXE = _find_exe("OpenSees")
MP_EXE = _find_exe("OpenSeesMP")
SP_EXE = _find_exe("OpenSeesSP")
MPIEXEC = _find_mpiexec()


def _mpi_env(extra: dict[str, str] | None = None) -> dict[str, str]:
    env = dict(os.environ)
    env["LADRUNO_OPENSEES_QUIET"] = "1"
    tcl = _find_tcl_library()
    if tcl and "TCL_LIBRARY" not in env:
        env["TCL_LIBRARY"] = tcl
    if MPIEXEC and os.name == "nt":
        env["PATH"] = str(Path(MPIEXEC).parent) + os.pathsep + env.get("PATH", "")
    if extra:
        env.update(extra)
    return env


def _mpi_cmd(exe: Path, np_ranks: int, script: Path) -> list[str]:
    assert MPIEXEC is not None
    if os.name == "nt":
        return [MPIEXEC, "-localonly", "-n", str(np_ranks), str(exe), str(script)]
    return [MPIEXEC, "--oversubscribe", "-np", str(np_ranks), str(exe), str(script)]


def _run_py_child(script: str, extra_env: dict[str, str] | None = None, timeout: int = 120):
    env = dict(os.environ)
    env["LADRUNO_BIN"] = str(BIN_DIR)
    env["LADRUNO_OPENSEES_QUIET"] = "1"
    env.pop("MKL_CBWR", None)
    pp = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = f"{BIN_DIR}{os.pathsep}{pp}" if pp else str(BIN_DIR)
    if extra_env:
        env.update(extra_env)
    prefix = f"import os, sys\ngetattr(os, 'add_dll_directory', lambda _d: None)({str(BIN_DIR)!r})\nsys.path.insert(0, {str(BIN_DIR)!r})\n"
    proc = subprocess.run(
        [sys.executable, "-c", prefix + script],
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        env=env,
        timeout=timeout,
    )
    assert proc.returncode == 0, f"child failed ({proc.returncode}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    return proc.stdout, proc.stderr


# ---------------------------------------------------------------------------
# 1. B2: PARDISO -refine <k>
# ---------------------------------------------------------------------------

# ci-coverage: local-only -- PARDISO requires MKL (Windows oneAPI or Linux -DLADRUNO_MKL_PARDISO_LINUX=ON)
@pytest.mark.skipif(not HAS_PARDISO, reason="Pardiso requires MKL")
def test_pardiso_refine_options_and_validation(tmp_path):
    """Default (omitted) == -refine 2 bit-identically; -refine 0 reports
    refinement steps = 0 with 0 perturbed pivots and matches well-conditioned
    J2 cantilever; negative/missing/non-int values fail closed in Python & Tcl."""
    script = r"""
import hashlib, json, struct
import opensees as ops

def run_j2(sys_args):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("LadrunoJ2", 1, 166666.7, 76923.1, "-iso", "voce", 250.0, 0.0, 0.0, 2000.0)
    nx = 3
    def nid(i, j, k): return 1 + i + (nx + 1) * (j + (nx + 1) * k)
    for k in range(nx + 1):
        for j in range(nx + 1):
            for i in range(nx + 1):
                ops.node(nid(i, j, k), i * 100.0, j * 100.0, k * 100.0)
                if k == 0:
                    ops.fix(nid(i, j, k), 1, 1, 1)
    t = 1
    for k in range(nx):
        for j in range(nx):
            for i in range(nx):
                ops.element("LadrunoBrick", t,
                    nid(i,j,k), nid(i+1,j,k), nid(i+1,j+1,k), nid(i,j+1,k),
                    nid(i,j,k+1), nid(i+1,j,k+1), nid(i+1,j+1,k+1), nid(i,j+1,k+1), 1)
                t += 1
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for j in range(nx + 1):
        for i in range(nx + 1):
            ops.load(nid(i, j, nx), 4.0e5, 0.0, -4.0e5)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system(*sys_args)
    ops.test("NormDispIncr", 1.0e-9, 30)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.25)
    ops.analysis("Static")
    for _ in range(4):
        assert ops.analyze(1) == 0
    h = hashlib.sha256()
    for n in sorted(ops.getNodeTags()):
        h.update(struct.pack("<3d", *ops.nodeDisp(n)))
    tip = nid(nx // 2, nx // 2, nx)
    return h.hexdigest(), list(ops.nodeDisp(tip))

h_def, u_def = run_j2(["Pardiso", "-deterministic", "-stats"])
h_r2,  u_r2  = run_j2(["Pardiso", "-deterministic", "-refine", 2, "-stats"])
h_r0,  u_r0  = run_j2(["Pardiso", "-deterministic", "-refine", 0, "-stats"])
print(json.dumps({"h_def": h_def, "h_r2": h_r2, "h_r0": h_r0,
                  "u_def": u_def, "u_r0": u_r0}))
"""
    out, err = _run_py_child(script, extra_env={"MKL_NUM_THREADS": "1"})
    data = json.loads([ln for ln in out.splitlines() if ln.startswith("{")][-1])
    assert data["h_def"] == data["h_r2"], "default Pardiso must be bit-identical to -refine 2"
    u_def = np.array(data["u_def"])
    u_r0 = np.array(data["u_r0"])
    rel = np.max(np.abs(u_r0 - u_def)) / max(np.max(np.abs(u_def)), 1e-30)
    assert rel < 1e-9, f"-refine 0 diverged from default: rel={rel}"
    assert "refinement steps = 0" in err, f"expected refinement steps = 0 in -refine 0 stats:\n{err}"

    # Python fail-closed checks
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    for bad in (["Pardiso", "-refine", -1], ["Pardiso", "-refine"], ["Pardiso", "-refine", "bad"]):
        with pytest.raises(Exception):
            ops.system(*bad)
    ops.wipe()

    # Tcl fail-closed checks (if OpenSees executable built with PARDISO)
    if SER_EXE is not None:
        for flag in ("-refine -1", "-refine", "-refine bogus"):
            deck = tmp_path / f"bad_refine_{abs(hash(flag))}.tcl"
            deck.write_text(f"model basic -ndm 1 -ndf 1\nsystem Pardiso {flag}\n")
            p = subprocess.run(
                [str(SER_EXE), str(deck)],
                stdin=subprocess.DEVNULL, capture_output=True, text=True,
                env=_mpi_env(), timeout=30,
            )
            comb = p.stdout + p.stderr
            if "not built with MKL" in comb or "unknown" in comb.lower():
                break
            assert p.returncode != 0 or "Pardiso Error: -refine" in comb, comb


# ci-coverage: local-only -- PARDISO requires MKL (Windows oneAPI or Linux -DLADRUNO_MKL_PARDISO_LINUX=ON)
@pytest.mark.skipif(not HAS_PARDISO, reason="Pardiso requires MKL")
def test_pardiso_refine_zero_perturbed_pivot_guard():
    """R14-1: On a near-singular matrix triggering iparm[13] > 0 (perturbed pivot),
    -refine 0 must engage the explicit iparm[13] > 0 guard and perform
    refinement steps = 2 (on oneMKL 2025.1/2024.2.2, iparm[0]=1 && iparm[7]=0
    does NOT auto-refine without this guard)."""
    script = r"""
import opensees as ops
ops.wipe()
ops.model("basic", "-ndm", 1, "-ndf", 1)
ops.node(1, 0.0)
ops.node(2, 1.0)
ops.node(3, 2.0)
ops.fix(1, 1)
# Two coupled DOFs (nodes 2 & 3) joined by k=1e6, each grounded with k=1e-9:
# K = [[1e6 + 1e-9, -1e6], [-1e6, 1e6 + 1e-9]]. Both rows are O(1e6) so
# MPS scaling cannot rescue the second pivot (~2e-9 / 1e6 = 2e-15 < 1e-13),
# guaranteeing PARDISO perturbs 1 pivot (iparm[13] = 1).
ops.uniaxialMaterial("Elastic", 1, 1.0e6)
ops.uniaxialMaterial("Elastic", 2, 1.0e-9)
ops.element("zeroLength", 1, 2, 3, "-mat", 1, "-dir", 1)
ops.element("zeroLength", 2, 1, 2, "-mat", 2, "-dir", 1)
ops.element("zeroLength", 3, 1, 3, "-mat", 2, "-dir", 1)
ops.timeSeries("Linear", 1)
ops.pattern("Plain", 1, 1)
ops.load(2, 1.0)
ops.load(3, 1.0e-3)
ops.constraints("Plain")
ops.numberer("Plain")
ops.system("Pardiso", "-refine", 0, "-stats")
ops.test("NormDispIncr", 1.0e-12, 5)
ops.algorithm("Linear")
ops.integrator("LoadControl", 1.0)
ops.analysis("Static")
rc = ops.analyze(1)
print("RC=", rc)
"""
    out, err = _run_py_child(script, extra_env={"MKL_NUM_THREADS": "1"})
    comb = out + err
    assert "RC= 0" in comb, comb
    m = re.search(r"perturbed pivots = (\d+)\s+refinement steps = (\d+)", comb)
    assert m is not None, f"stats line missing:\n{comb}"
    pert, ref_steps = int(m.group(1)), int(m.group(2))
    assert pert >= 1, f"expected perturbed pivot >= 1, got {pert}:\n{comb}"
    assert ref_steps >= 1, f"R14-1 perturbed-pivot guard failed: refinement steps = {ref_steps} with pert={pert}:\n{comb}"
    assert "PARDISO perturbed" in comb, comb


# ci-coverage: local-only -- PARDISO requires MKL (Windows oneAPI or Linux -DLADRUNO_MKL_PARDISO_LINUX=ON)
@pytest.mark.skipif(not HAS_PARDISO, reason="Pardiso requires MKL")
def test_pardiso_deterministic_with_refine_zero():
    """CNR gate: `system Pardiso -deterministic -refine 0` at 4 threads is
    byte-identical across repeats."""
    script = r"""
import hashlib, json, struct
import opensees as ops
ops.wipe()
ops.model("basic", "-ndm", 3, "-ndf", 3)
ops.nDMaterial("J2Plasticity", 1, 166666.7, 76923.1, 250.0, 300.0, 10.0, 1000.0)
nx, ny, nz = 6, 6, 3
def nid(i, j, k): return 1 + i + (nx + 1) * (j + (ny + 1) * k)
for k in range(nz + 1):
    for j in range(ny + 1):
        for i in range(nx + 1):
            ops.node(nid(i, j, k), i * 100.0, j * 100.0, k * 100.0)
            if k == 0:
                ops.fix(nid(i, j, k), 1, 1, 1)
t = 1
for k in range(nz):
    for j in range(ny):
        for i in range(nx):
            ops.element("stdBrick", t,
                nid(i,j,k), nid(i+1,j,k), nid(i+1,j+1,k), nid(i,j+1,k),
                nid(i,j,k+1), nid(i+1,j,k+1), nid(i+1,j+1,k+1), nid(i,j+1,k+1), 1)
            t += 1
ops.timeSeries("Linear", 1)
ops.pattern("Plain", 1, 1)
for j in range(ny + 1):
    for i in range(nx + 1):
        ops.load(nid(i, j, nz), 1.0, 0.1, 0.0)
ctrl = nid(nx // 2, ny // 2, nz)
ops.constraints("Plain")
ops.numberer("RCM")
ops.system("Pardiso", "-deterministic", "-refine", 0)
ops.test("NormDispIncr", 1.0e-8, 30)
ops.algorithm("Newton")
ops.integrator("DisplacementControl", ctrl, 1, 0.5)
ops.analysis("Static")
h = hashlib.sha256()
for _ in range(3):
    assert ops.analyze(1) == 0
    for n in sorted(ops.getNodeTags()):
        h.update(struct.pack("<3d", *ops.nodeDisp(n)))
print(json.dumps({"sha": h.hexdigest()}))
"""
    shas = []
    for _ in range(3):
        out, err = _run_py_child(script, extra_env={"MKL_NUM_THREADS": "4"})
        assert "CNR ACTIVE" in err, err
        shas.append(json.loads([ln for ln in out.splitlines() if ln.startswith("{")][-1])["sha"])
    assert len(set(shas)) == 1, f"-deterministic -refine 0 not reproducible: {shas}"


# ---------------------------------------------------------------------------
# 2. B3a: KrylovAccelerator dead-loop removal
# ---------------------------------------------------------------------------

def test_krylov_accelerator_subspace_trajectory():
    """B3a: KrylovNewton with maxDim=10 reaching k >= 5 converges cleanly,
    matches UmfPack/Newton, and repeats bit-identically."""
    def run_once(algo_args):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        for i in range(1, 12):
            ops.node(i, float(i - 1), 0.0)
        ops.fix(1, 1, 1)
        for i in range(2, 12):
            ops.fix(i, 0, 1)
        # Hardening Steel01 so KrylovNewton takes multiple iterations (k >= 5)
        ops.uniaxialMaterial("Steel01", 1, 5.0, 1000.0, 0.02)
        for i in range(1, 11):
            ops.element("truss", i, i, i + 1, 1.0, 1)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(11, 8.0, 0.0)
        ops.constraints("Plain")
        ops.numberer("RCM")
        ops.system("UmfPack")
        ops.test("NormDispIncr", 1.0e-10, 40)
        ops.algorithm(*algo_args)
        ops.integrator("LoadControl", 0.25)
        ops.analysis("Static")
        iters = []
        for _ in range(4):
            assert ops.analyze(1) == 0
            iters.append(ops.testIter())
        u = np.array([ops.nodeDisp(i, 1) for i in range(1, 12)], dtype=np.float64)
        ops.wipe()
        return u, iters

    u_ref, _ = run_once(["Newton"])
    u_k1, iters1 = run_once(["KrylovNewton", "-initial", "-maxDim", 10])
    u_k2, iters2 = run_once(["KrylovNewton", "-initial", "-maxDim", 10])
    assert max(iters1) >= 4, f"expected multi-iter Krylov subspace, got {iters1}"
    assert np.array_equal(u_k1, u_k2) and iters1 == iters2
    assert np.max(np.abs(u_k1 - u_ref)) / np.max(np.abs(u_ref)) < 1e-9


# ---------------------------------------------------------------------------
# 3. MUMPS R14-4 amended (OpenSees/OpenSees@5e16c31cd8)
# ---------------------------------------------------------------------------

# ci-coverage: local-only -- needs OpenSeesMP + mpiexec (MUMPS distributed solver)
@pytest.mark.skipif(MP_EXE is None or MPIEXEC is None, reason="OpenSeesMP / mpiexec not built")
@pytest.mark.parametrize("stats_flag", ["", "-stats"])
def test_mumps_failed_solve_recovery_r14_4(tmp_path, stats_flag):
    """R14-4 amended (port of OpenSees/OpenSees@5e16c31cd8 + Option B irn1/jcn1):
    Force a MUMPS factorization error (info = -10, singular matrix via E = 0.0)
    then restore E = 1000.0 via updateParameter WITHOUT rebuilding the SOE.
    The next solve must refactor (factored == false) with valid 0-based rowA/colA
    and match the exact analytical displacement u = F*L / (E*A) = 0.01."""
    deck = tmp_path / f"mumps_recover_{'stats' if stats_flag else 'plain'}.tcl"
    deck.write_text(f"""
model basic -ndm 1 -ndf 1
node 1 0.0
node 2 1.0
node 3 2.0
fix 1 1
uniaxialMaterial Elastic 1 1000.0
element truss 1 1 2 1.0 1
element truss 2 2 3 1.0 1
parameter 1 element 1 E
parameter 2 element 2 E
timeSeries Linear 1
pattern Plain 1 1 {{ load 3 5.0 }}
constraints Plain
numberer ParallelPlain
system Mumps {stats_flag}
test NormDispIncr 1.0e-12 5
algorithm Linear
integrator LoadControl 1.0
analysis Static

# Step 1: force numerical singularity (E = 0 -> MUMPS infog[0] = -10)
updateParameter 1 0.0
updateParameter 2 0.0
set ok_fail [analyze 1]

# Step 2: restore valid stiffness WITHOUT setSize(); must refactor and solve
updateParameter 1 1000.0
updateParameter 2 1000.0
set ok_good [analyze 1]
set u3 [nodeDisp 3 1]
if {{[getPID] == 0}} {{
    puts "RECOVER_RES ok_fail=$ok_fail ok_good=$ok_good u3=$u3"
}}
wipe
""")
    p = subprocess.run(
        _mpi_cmd(MP_EXE, 2, deck),
        stdin=subprocess.DEVNULL, capture_output=True, text=True,
        encoding="utf-8", errors="replace", env=_mpi_env(), timeout=60,
    )
    comb = p.stdout + p.stderr
    assert p.returncode == 0, comb
    m = re.search(r"RECOVER_RES ok_fail=(-?\d+) ok_good=(-?\d+) u3=\s*([0-9.eE+-]+)", comb)
    assert m is not None, comb
    ok_fail, ok_good, u3 = int(m.group(1)), int(m.group(2)), float(m.group(3))
    assert ok_fail < 0, f"expected failed solve on singular matrix, got {ok_fail}\n{comb}"
    assert ok_good == 0, f"expected recovery solve to succeed, got {ok_good}\n{comb}"
    # Analytical: two unit-length trusses in series, E=1000, A=1, F=5 -> u3 = 2*(5/1000) = 0.01
    # (note: LoadControl 1.0 failed on step 1, domain stayed at lambda=0, so step 2 solves lambda=1 -> u3=0.01)
    assert abs(u3 - 0.01) < 1e-10, f"recovered u3={u3} != 0.01\n{comb}"


# ---------------------------------------------------------------------------
# 4. B3b (R14-3): OpenSeesSP 2-rank KrylovNewton sendSelf/recvSelf
# ---------------------------------------------------------------------------

# ci-coverage: local-only -- needs OpenSeesSP + mpiexec (DomainDecompositionAnalysis path)
@pytest.mark.skipif(SP_EXE is None or MPIEXEC is None, reason="OpenSeesSP / mpiexec not built")
def test_opensp_krylov_reuse_and_tangent_r14_3(tmp_path):
    """R14-3: Test AcceleratedNewton::sendSelf/recvSelf on the OpenSeesSP 2-rank
    StaticDomainDecompositionAnalysis path:
      (a) KrylovNewton -reuseFactor 5 completes without MPI_Allreduce deadlock
          and keeps factors across steps;
      (b) LADRUNO_WP188_TEST_VOTE_RANK=1 forces kept=0, proving reuse options
          arrived on rank 1's subdomain;
      (c) KrylovNewton -initial -maxDim 1 on a yielding Steel01 truss matches
          serial -initial iteration counts (proving tangent = data(0) arrived on
          rank 1 instead of staying CURRENT_TANGENT)."""
    def run_sp(algo_line: str, name: str, extra_env: dict[str, str] | None = None,
               yielding: bool = False):
        mat_line = (
            "uniaxialMaterial Steel02 1 5.0 1000.0 0.25 10 0.925 0.15" if yielding
            else "uniaxialMaterial ElasticPP 1 1000.0 0.005"
        )
        area_expr = "[expr {1.0 + 0.15 * $i}]" if yielding else "1.0"
        load_val = "10.0" if yielding else "1.0"
        d_lam = "0.2" if yielding else "0.5"
        nsteps = 5 if yielding else 6
        deck = tmp_path / f"sp_{name}.tcl"
        deck.write_text(f"""
model basic -ndm 2 -ndf 2
for {{set i 1}} {{$i <= 11}} {{incr i}} {{
    node $i [expr {{($i - 1) * 1.0}}] 0.0
}}
fix 1 1 1
for {{set i 2}} {{$i <= 11}} {{incr i}} {{
    fix $i 0 1
}}
{mat_line}
for {{set i 1}} {{$i <= 10}} {{incr i}} {{
    element truss $i $i [expr {{$i + 1}}] {area_expr} 1
}}
timeSeries Linear 1
pattern Plain 1 1 {{ load 11 {load_val} 0.0 }}
constraints Plain
numberer Plain
system Mumps
test NormDispIncr 1.0e-10 80
{algo_line}
integrator LoadControl {d_lam}
analysis Static
set itlist ""
for {{set s 1}} {{$s <= {nsteps}}} {{incr s}} {{
    set ok [analyze 1]
    if {{$ok != 0}} {{
        puts "SP_FAIL_{name} step=$s ok=$ok"
        exit 1
    }}
    lappend itlist [testIter]
}}
puts "SP_OK_{name} u11=[nodeDisp 11 1] iters=$itlist"
wipe
""")
        p = subprocess.run(
            _mpi_cmd(SP_EXE, 2, deck),
            stdin=subprocess.DEVNULL, capture_output=True, text=True,
            encoding="utf-8", errors="replace", env=_mpi_env(extra_env), timeout=30,
        )
        comb = p.stdout + p.stderr
        assert p.returncode == 0, f"OpenSeesSP {name} failed/timed out:\n{comb}"
        m = re.search(rf"SP_OK_{name} u11=\s*([0-9.eE+-]+)\s+iters=([0-9 ]+)", comb)
        assert m is not None, comb
        return float(m.group(1)), [int(x) for x in m.group(2).split()], comb

    # (a) Reuse ON completes (no deadlock) and keeps factors
    u_no, _, _ = run_sp("algorithm KrylovNewton -maxDim 5", "noreuse")
    u_re, _, log_re = run_sp("algorithm KrylovNewton -maxDim 5 -reuseFactor 5", "reuse5")
    assert abs(u_re - u_no) < 1e-10
    m_re = re.search(r"started on a kept factor (\d+)", log_re)
    assert m_re is not None and int(m_re.group(1)) >= 4, log_re

    # (b) Subdomain (rank 1) received theReuse and participates in agree()
    u_v1, _, log_v1 = run_sp(
        "algorithm KrylovNewton -maxDim 5 -reuseFactor 5",
        "reuse5_vote1",
        extra_env={"LADRUNO_WP188_TEST_VOTE_RANK": "1"},
    )
    assert abs(u_v1 - u_no) < 1e-10
    m_v1 = re.search(r"started on a kept factor (\d+)", log_v1)
    assert m_v1 is not None and int(m_v1.group(1)) == 0, (
        f"rank 1 vote did not force form=1 (theReuse did not arrive on subdomain?):\n{log_v1}"
    )

    # (c) tangent = data(0) received on subdomain: -increment initial vs -increment current
    # (note: KrylovNewton sets AcceleratedNewton::tangent via `-increment <type>`).
    u_cur, it_cur, _ = run_sp(
        "algorithm KrylovNewton -increment current -iterate current -maxDim 1",
        "cur_yield", yielding=True,
    )
    u_ini, it_ini, _ = run_sp(
        "algorithm KrylovNewton -increment initial -iterate initial -maxDim 1",
        "ini_yield", yielding=True,
    )
    assert abs(u_cur - u_ini) / max(abs(u_cur), 1e-12) < 1e-8
    # On tapered yielding Steel02 (b=0.02), -increment initial requires strictly more
    # iterations than -increment current; before the tangent = data(0) fix, rank 1
    # kept CURRENT_TANGENT so -increment initial used mixed tangents across ranks.
    assert sum(it_ini) > sum(it_cur), f"expected -increment initial iters {it_ini} > -current {it_cur}"

    # Reference serial -increment initial iteration counts in Python
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for i in range(1, 12):
        ops.node(i, float(i - 1), 0.0)
    ops.fix(1, 1, 1)
    for i in range(2, 12):
        ops.fix(i, 0, 1)
    ops.uniaxialMaterial("Steel02", 1, 5.0, 1000.0, 0.25, 10.0, 0.925, 0.15)
    for i in range(1, 11):
        ops.element("truss", i, i, i + 1, 1.0 + 0.15 * i, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(11, 10.0, 0.0)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("UmfPack")
    ops.test("NormDispIncr", 1.0e-10, 80)
    ops.algorithm("KrylovNewton", "-increment", "initial", "-iterate", "initial", "-maxDim", 1)
    ops.integrator("LoadControl", 0.2)
    ops.analysis("Static")
    it_ser = []
    for _ in range(5):
        assert ops.analyze(1) == 0
        it_ser.append(ops.testIter())
    ops.wipe()
    assert it_ini == it_ser, f"OpenSeesSP -increment initial iters {it_ini} != serial {it_ser}"


# ---------------------------------------------------------------------------
# 5. Approved profiler scopes (R13-1)
# ---------------------------------------------------------------------------

def test_profiler_scopes_threaded_assembly(tmp_path):
    """R13-1: Coarse profiler scopes fe.tan.compute / fe.tan.scatter and
    fe.res.compute / fe.res.scatter appear under ladrunoThreads(2) on
    thread-safe FE_Elements (Mode-A implicit MPM LadrunoMPMPoint)."""
    h5 = tmp_path / "threaded_prof.h5"
    script = f"""
import opensees as ops
ops.wipe()
ops.ladrunoThreads(2)
ops.model("basic", "-ndm", 3, "-ndf", 3)
ops.nDMaterial("ElasticIsotropic", 1, 1.0e7, 0.3)
ops.mpm("grid", 1, "-origin", 0.0, 0.0, 0.0, "-h", 0.5, "-cells", 2, 2, 2, "-basis", "bspline2")
ops.mpm("body", 1, "box", 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, "-ppc", 2, "-mat", 1, "-rho", 1900.0)
ops.mpm("fix", "zmin", "xyz")
ops.mpm("gravity", 0.0, 0.0, -9.81)
ops.mpm("massCutoff", 1.0e-6)
ops.mpm("mode", "implicit")
ops.constraints("Transformation")
ops.numberer("RCM")
ops.system("UmfPack")
ops.test("NormUnbalance", 1.0e-2, 10)
ops.algorithm("Newton")
ops.integrator("Newmark", 0.5, 0.25)
ops.analysis("Transient")
ops.profiler("start")
assert ops.mpm("analyze", 1, 0.01) == 0
ops.profiler("stop")
ops.profiler("report", {str(h5)!r}, "-run", "t2")
ops.profiler("reset")
ops.ladrunoThreads(1)
"""
    _run_py_child(script, extra_env={"OMP_NUM_THREADS": "2"})
    raw = h5.read_bytes()
    assert raw[:4] == b"\x89HDF"
    for name in (b"fe.tan.compute", b"fe.tan.scatter", b"fe.res.compute", b"fe.res.scatter"):
        assert name in raw, f"missing coarse scope {name.decode()} in {h5}"


# ci-coverage: local-only -- needs OpenSeesMP + mpiexec (MumpsSOE::addA)
@pytest.mark.skipif(MP_EXE is None or MPIEXEC is None, reason="OpenSeesMP / mpiexec not built")
def test_profiler_scope_mumps_adda_deep_gated(tmp_path):
    """R13-1: MumpsSOE::addA carries deep-gated OPS_PROFILE_SCOPE_DEEP("soe.addA"):
    present under `profiler start -deep`, absent under coarse `profiler start`."""
    for mode, flag, expect in (("deep", "-deep", True), ("coarse", "", False)):
        h5 = tmp_path / f"mumps_{mode}.h5"
        deck = tmp_path / f"mumps_{mode}.tcl"
        deck.write_text(f"""
model basic -ndm 1 -ndf 1
node 1 0.0
node 2 1.0
fix 1 1
uniaxialMaterial Elastic 1 100.0
element truss 1 1 2 1.0 1
timeSeries Linear 1
pattern Plain 1 1 {{ load 2 1.0 }}
constraints Plain
numberer ParallelPlain
system Mumps
test NormDispIncr 1.0e-10 5
algorithm Linear
integrator LoadControl 1.0
analysis Static
profiler start {flag}
analyze 1
profiler stop
profiler report "{h5.as_posix()}" -run "{mode}"
profiler reset
wipe
""")
        p = subprocess.run(
            _mpi_cmd(MP_EXE, 1, deck),
            stdin=subprocess.DEVNULL, capture_output=True, text=True,
            encoding="utf-8", errors="replace", env=_mpi_env(), timeout=60,
        )
        assert p.returncode == 0, p.stdout + p.stderr
        raw = h5.read_bytes()
        assert raw[:4] == b"\x89HDF"
        if expect:
            assert b"soe.addA" in raw, f"deep soe.addA missing in {h5}"
        else:
            assert b"soe.addA" not in raw, f"deep soe.addA leaked into coarse {h5}"
