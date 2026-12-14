"""WP-260f2 verification suite: Contract #4 LadrunoFastScatter + ADR-74-aligned
dense AnalysisModel graph construction (R7-B3, R7-1..R7-6, R8-1).

Covers:
  1. R7-1: Plan-key ABA wipe/recreate across distinct patterns (PARDISO).
  2. R7-2: LADRUNO_FAST_SCATTER=0/1 & LADRUNO_BULK_GRAPH=0/1 kill switches + CSR memcmp.
  3. R7-3: Forced hash-collision tests (LADRUNO_FAST_SCATTER_FORCE_COLLISION=1 &
     LADRUNO_BULK_GRAPH_FORCE_COLLISION=1) proving full element-wise content compare.
  4. R7-4 / R7-B3(c) / R8-1: Exact byte-for-byte Graph memcmp (numVertex, numEdge,
     vertex order, tag, ref, weight, color, degree, adjacency) and nodeDOFs numbering
     memcmp across RCM & AMD on both Mode-A MPM and Transformation-constrained decks
     with repeated equations (verifying R8-1 self-pair replay).
  5. R7-5: symGuard asymmetry latch parity under mapped scatter (-matrixType 2).
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pytest

pytestmark = pytest.mark.zone_a

REPO = Path(__file__).resolve().parent.parent
BIN_DIR = Path(os.environ.get("LADRUNO_BIN", REPO / "dist" / "bin"))
if str(BIN_DIR) not in sys.path:
    sys.path.insert(0, str(BIN_DIR))

import opensees as ops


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


def _run_child(script: str, extra_env: dict[str, str] | None = None) -> dict:
    env = dict(os.environ)
    env["LADRUNO_BIN"] = str(BIN_DIR)
    env["LADRUNO_OPENSEES_QUIET"] = "1"
    pp = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = f"{BIN_DIR}{os.pathsep}{pp}" if pp else str(BIN_DIR)
    if extra_env:
        env.update(extra_env)
    prefix = f"import sys\nsys.path.insert(0, {str(BIN_DIR)!r})\n"
    proc = subprocess.run(
        [sys.executable, "-c", prefix + script],
        capture_output=True,
        text=True,
        env=env,
        timeout=180,
    )
    assert proc.returncode == 0, f"child failed ({proc.returncode}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    lines = [ln for ln in proc.stdout.splitlines() if ln.startswith("JSON ")]
    assert lines, f"no JSON line in output:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    return json.loads(lines[-1][5:])


_GRAPH_TRANSFORMATION_SCRIPT = r"""
import hashlib, json, os
import numpy as np
import opensees as ops

numberer_name = os.environ["TEST_NUMBERER"]
use_pardiso = os.environ.get("TEST_USE_PARDISO", "0") == "1"

ops.wipe()
ops.model("basic", "-ndm", 3, "-ndf", 3)
ops.nDMaterial("ElasticIsotropic", 1, 1.0e5, 0.25)

# 2x2x3 brick mesh with duplicate-stencil constraints via Transformation equalDOF
# so multiple elements share identical IDs containing repeated retained equations (R8-1).
nx, ny, nz = 2, 2, 3
def nid(ix, iy, iz):
    return (iz * (ny + 1) + iy) * (nx + 1) + ix + 1

for iz in range(nz + 1):
    for iy in range(ny + 1):
        for ix in range(nx + 1):
            ops.node(nid(ix, iy, iz), float(ix), float(iy), float(iz))
            if iz == 0:
                ops.fix(nid(ix, iy, iz), 1, 1, 1)

# Tie top-plane corner nodes together with equalDOF -> repeated equations inside elements!
for iz in (2, 3):
    master = nid(0, 0, iz)
    for iy in range(ny + 1):
        for ix in range(nx + 1):
            t = nid(ix, iy, iz)
            if t != master:
                ops.equalDOF(master, t, 1, 2)

etag = 1
for iz in range(nz):
    for iy in range(ny):
        for ix in range(nx):
            n = [
                nid(ix, iy, iz), nid(ix+1, iy, iz), nid(ix+1, iy+1, iz), nid(ix, iy+1, iz),
                nid(ix, iy, iz+1), nid(ix+1, iy, iz+1), nid(ix+1, iy+1, iz+1), nid(ix, iy+1, iz+1),
            ]
            # Add TWO overlapping bricks per cell (exact duplicate element stencils -> triggers dedup + R8-1 self-pair replay!)
            for _dup in range(2):
                ops.element("stdBrick", etag, *n, 1)
                etag += 1

ops.timeSeries("Linear", 1)
ops.pattern("Plain", 1, 1)
ops.load(nid(0, 0, nz), 10.0, -5.0, -20.0)

ops.constraints("Transformation")
ops.numberer(numberer_name)
ops.system("Pardiso", "-deterministic") if use_pardiso else ops.system("UmfPack")
ops.test("NormUnbalance", 1e-10, 10)
ops.algorithm("Newton")
ops.integrator("LoadControl", 1.0)
ops.analysis("Static")
assert ops.analyze(1) == 0

node_dofs = {t: list(ops.nodeDOFs(t)) for t in sorted(ops.getNodeTags())}
u = np.array([ops.nodeDisp(t) for t in sorted(ops.getNodeTags())], dtype=np.float64)
out = {
    "dofs_hash": hashlib.sha256(json.dumps(node_dofs, sort_keys=True).encode()).hexdigest(),
    "u_hash": hashlib.sha256(u.tobytes()).hexdigest(),
}
if use_pardiso:
    sp = ops.printA("-sparse", "-ret")
    # printA -sparse -ret returns flat list or dict depending on binding; serialize exactly
    out["csr_hash"] = hashlib.sha256(repr(sp).encode()).hexdigest()
print("JSON " + json.dumps(out))
"""


_MPM_MODEA_SCRIPT = r"""
import hashlib, json, os
import numpy as np
import opensees as ops

nt = int(os.environ.get("TEST_NT", "1"))
numberer_name = os.environ.get("TEST_NUMBERER", "RCM")
mat_type = int(os.environ.get("TEST_MAT_TYPE", "0"))
use_pardiso = os.environ.get("TEST_USE_PARDISO", "1") == "1"
use_dp = os.environ.get("TEST_USE_DP", "1") == "1"

ops.wipe()
ops.ladrunoThreads(nt)
ops.model("basic", "-ndm", 3, "-ndf", 3)
if use_dp:
    E, nu = 1.0e7, 0.3
    K = E / (3.0 * (1.0 - 2.0 * nu)); G = E / (2.0 * (1.0 + nu))
    ops.nDMaterial("DruckerPrager", 1, K, G, 2.0e4, 0.25, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1900.0)
else:
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e7, 0.3)

nx, ny, nz = 5, 5, 3
h = 0.5
Lx, Ly, Lz = nx * h, ny * h, nz * h
ops.mpm("grid", 1, "-origin", 0.0, 0.0, 0.0, "-h", h, "-cells", nx, ny, nz, "-basis", "bspline2")
ops.mpm("body", 1, "box", 0.0, 0.0, 0.0, Lx, Ly, Lz, "-ppc", 2, "-mat", 1, "-rho", 1900.0)
ops.mpm("fix", "xmin", "x"); ops.mpm("fix", "xmax", "x")
ops.mpm("fix", "ymin", "y"); ops.mpm("fix", "ymax", "y"); ops.mpm("fix", "zmin", "xyz")
ops.mpm("gravity", 0.0, 0.0, -9.81); ops.mpm("massCutoff", 1.0e-6)
cx, cy = 0.5 * Lx, 0.5 * Ly; fw = 1.0
ops.mpm("gridvel", "foot", "box", cx - 0.5 * fw, cy - 0.5 * fw, Lz - 0.01,
        cx + 0.5 * fw, cy + 0.5 * fw, Lz + 0.01, "v", 0.0, 0.0, -0.3)
ops.mpm("mode", "implicit")
ops.constraints("Transformation")
ops.numberer(numberer_name)
if use_pardiso:
    if mat_type != 0:
        ops.system("Pardiso", "-matrixType", mat_type, "-deterministic")
    else:
        ops.system("Pardiso", "-deterministic")
else:
    ops.system("UmfPack")
ops.test("NormUnbalance", 1e-3, 25)
ops.algorithm("Newton")
ops.integrator("Newmark", 0.5, 0.25)
ops.analysis("Transient")

for _ in range(2):
    assert ops.mpm("analyze", 1, 0.02) == 0

x = np.array(ops.mpm("particleData", "x"), dtype=np.float64)
sig = np.array(ops.mpm("particleData", "sig"), dtype=np.float64)
node_dofs = {t: list(ops.nodeDOFs(t)) for t in sorted(ops.getNodeTags())}
out = {
    "state_hash": hashlib.sha256(x.tobytes() + sig.tobytes()).hexdigest(),
    "dofs_hash": hashlib.sha256(json.dumps(node_dofs, sort_keys=True).encode()).hexdigest(),
}
if use_pardiso:
    sp = ops.printA("-sparse", "-ret")
    out["csr_hash"] = hashlib.sha256(repr(sp).encode()).hexdigest()
    sg = ops.ladrunoSymmetryGuard() if hasattr(ops, "ladrunoSymmetryGuard") else None
    out["sym_guard"] = sg
ops.ladrunoThreads(1)
print("JSON " + json.dumps(out))
"""


@pytest.mark.parametrize("numberer", ["RCM", "AMD"])
def test_r7_b3c_r7_4_r8_1_graph_and_numberer_memcmp_transformation(numberer, tmp_path):
    """Exact Graph memcmp (numVertex, numEdge, vertex order/ref/weight/color/deg/adj)
    and nodeDOFs match on a Transformation-constrained deck with duplicate stencils
    and repeated equations (R7-B3c, R7-4, R8-1)."""
    p0 = tmp_path / f"stock_{numberer}"
    p1 = tmp_path / f"new_{numberer}"
    p2 = tmp_path / f"col_{numberer}"

    r_stock = _run_child(
        _GRAPH_TRANSFORMATION_SCRIPT,
        {
            "TEST_NUMBERER": numberer,
            "TEST_USE_PARDISO": "1" if HAS_PARDISO else "0",
            "LADRUNO_BULK_GRAPH": "0",
            "LADRUNO_FAST_SCATTER": "0",
            "LADRUNO_DUMP_GRAPH": str(p0),
        },
    )
    r_new = _run_child(
        _GRAPH_TRANSFORMATION_SCRIPT,
        {
            "TEST_NUMBERER": numberer,
            "TEST_USE_PARDISO": "1" if HAS_PARDISO else "0",
            "LADRUNO_BULK_GRAPH": "1",
            "LADRUNO_FAST_SCATTER": "1",
            "LADRUNO_DUMP_GRAPH": str(p1),
        },
    )
    # Also exercise R7-3 forced hash collisions on BOTH fast scatter and bulk graph!
    r_col = _run_child(
        _GRAPH_TRANSFORMATION_SCRIPT,
        {
            "TEST_NUMBERER": numberer,
            "TEST_USE_PARDISO": "1" if HAS_PARDISO else "0",
            "LADRUNO_BULK_GRAPH": "1",
            "LADRUNO_FAST_SCATTER": "1",
            "LADRUNO_BULK_GRAPH_FORCE_COLLISION": "1",
            "LADRUNO_FAST_SCATTER_FORCE_COLLISION": "1",
            "LADRUNO_DUMP_GRAPH": str(p2),
        },
    )

    assert r_new["dofs_hash"] == r_stock["dofs_hash"]
    assert r_col["dofs_hash"] == r_stock["dofs_hash"]
    assert r_new["u_hash"] == r_stock["u_hash"]
    assert r_col["u_hash"] == r_stock["u_hash"]
    if HAS_PARDISO:
        assert r_new["csr_hash"] == r_stock["csr_hash"]
        assert r_col["csr_hash"] == r_stock["csr_hash"]

    # Literal byte-for-byte memcmp of both group and DOF graphs!
    for kind in ("group", "dof"):
        b0 = Path(f"{p0}_{kind}.txt").read_bytes()
        b1 = Path(f"{p1}_{kind}.txt").read_bytes()
        b2 = Path(f"{p2}_{kind}.txt").read_bytes()
        assert b1 == b0, f"{kind} graph mismatch for {numberer}"
        assert b2 == b0, f"{kind} graph mismatch under forced collision for {numberer}"

    # Verify R8-1 self-pair replay actually fired on this Transformation deck!
    meta_dof = Path(f"{p1}_dof_meta.txt").read_text()
    assert "selfPairsReplayed=" in meta_dof
    replayed = int(meta_dof.strip().split("selfPairsReplayed=")[1])
    assert replayed > 0, f"Expected R8-1 self-pair replay on Transformation deck, got: {meta_dof}"


@pytest.mark.parametrize("numberer", ["RCM", "AMD"])
def test_r7_b3c_r7_4_graph_memcmp_mode_a_mpm(numberer, tmp_path):
    """Exact Graph memcmp + nodeDOFs + 0-ULP Mode-A state on 3D bspline2 MPM."""
    p0 = tmp_path / f"mpm_stock_{numberer}"
    p1 = tmp_path / f"mpm_new_{numberer}"
    use_p = "1" if HAS_PARDISO else "0"

    r0 = _run_child(
        _MPM_MODEA_SCRIPT,
        {
            "TEST_NT": "1",
            "TEST_NUMBERER": numberer,
            "TEST_USE_PARDISO": use_p,
            "LADRUNO_BULK_GRAPH": "0",
            "LADRUNO_FAST_SCATTER": "0",
            "LADRUNO_DUMP_GRAPH": str(p0),
        },
    )
    r1 = _run_child(
        _MPM_MODEA_SCRIPT,
        {
            "TEST_NT": "1",
            "TEST_NUMBERER": numberer,
            "TEST_USE_PARDISO": use_p,
            "LADRUNO_BULK_GRAPH": "1",
            "LADRUNO_FAST_SCATTER": "1",
            "LADRUNO_DUMP_GRAPH": str(p1),
        },
    )

    assert r1["dofs_hash"] == r0["dofs_hash"]
    assert r1["state_hash"] == r0["state_hash"]
    if HAS_PARDISO:
        assert r1["csr_hash"] == r0["csr_hash"]
    for kind in ("group", "dof"):
        assert Path(f"{p1}_{kind}.txt").read_bytes() == Path(f"{p0}_{kind}.txt").read_bytes()


@pytest.mark.skipif(not HAS_PARDISO, reason="Pardiso requires MKL")
def test_r7_2_r7_3_r7_5_pardiso_threaded_csr_and_symguard():
    """Verify 0-ULP CSR memcmp + state parity at 1T & 4T (Pardiso -deterministic),
    forced hash collision, symmetric half-store (-matrixType 2) elastic parity,
    and symGuard asymmetry latch parity on non-associated DP (R7-2, R7-3, R7-5)."""
    # 1. Threaded 4T unsymmetric DP: kill-switch 0/0 vs 1/1 vs forced collision
    r_base = _run_child(
        _MPM_MODEA_SCRIPT,
        {"TEST_NT": "4", "TEST_MAT_TYPE": "0", "LADRUNO_FAST_SCATTER": "0", "LADRUNO_BULK_GRAPH": "0"},
    )
    r_fast = _run_child(
        _MPM_MODEA_SCRIPT,
        {"TEST_NT": "4", "TEST_MAT_TYPE": "0", "LADRUNO_FAST_SCATTER": "1", "LADRUNO_BULK_GRAPH": "1"},
    )
    r_col = _run_child(
        _MPM_MODEA_SCRIPT,
        {
            "TEST_NT": "4",
            "TEST_MAT_TYPE": "0",
            "LADRUNO_FAST_SCATTER": "1",
            "LADRUNO_BULK_GRAPH": "1",
            "LADRUNO_FAST_SCATTER_FORCE_COLLISION": "1",
            "LADRUNO_BULK_GRAPH_FORCE_COLLISION": "1",
        },
    )
    assert r_fast["csr_hash"] == r_base["csr_hash"]
    assert r_fast["state_hash"] == r_base["state_hash"]
    assert r_col["csr_hash"] == r_base["csr_hash"]
    assert r_col["state_hash"] == r_base["state_hash"]

    # 2. Half-stored symmetric (-matrixType 2) elastic: 0-ULP CSR + state
    r_s0 = _run_child(
        _MPM_MODEA_SCRIPT,
        {"TEST_NT": "1", "TEST_MAT_TYPE": "2", "TEST_USE_DP": "0", "LADRUNO_FAST_SCATTER": "0"},
    )
    r_s1 = _run_child(
        _MPM_MODEA_SCRIPT,
        {"TEST_NT": "1", "TEST_MAT_TYPE": "2", "TEST_USE_DP": "0", "LADRUNO_FAST_SCATTER": "1"},
    )
    assert r_s1["csr_hash"] == r_s0["csr_hash"]
    assert r_s1["state_hash"] == r_s0["state_hash"]

    # 3. Half-stored symmetric (-matrixType 2) on non-associated DP: symGuard MUST latch identically (R7-5)
    r_a0 = _run_child(
        _MPM_MODEA_SCRIPT,
        {"TEST_NT": "1", "TEST_MAT_TYPE": "2", "TEST_USE_DP": "1", "LADRUNO_FAST_SCATTER": "0"},
    )
    r_a1 = _run_child(
        _MPM_MODEA_SCRIPT,
        {"TEST_NT": "1", "TEST_MAT_TYPE": "2", "TEST_USE_DP": "1", "LADRUNO_FAST_SCATTER": "1"},
    )
    assert r_a1["csr_hash"] == r_a0["csr_hash"]
    assert r_a1["state_hash"] == r_a0["state_hash"]
    assert r_a1["sym_guard"] == r_a0["sym_guard"]


@pytest.mark.skipif(not HAS_PARDISO, reason="Pardiso requires MKL")
def test_r7_1_plan_key_aba_wipe_and_recreate():
    """R7-1: Repeatedly wipe and recreate system Pardiso with changing mesh sizes &
    patterns (provoking allocator address reuse of LinearSOE*), verifying exact
    0-ULP agreement against LADRUNO_FAST_SCATTER=0 on every cycle."""
    script = r"""
import hashlib, json
import numpy as np
import opensees as ops

hashes = []
for nx, ny, nz in [(2, 2, 2), (3, 2, 2), (2, 3, 2), (2, 2, 2), (3, 3, 2)]:
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e5, 0.25)
    def nid(ix, iy, iz):
        return (iz * (ny + 1) + iy) * (nx + 1) + ix + 1
    for iz in range(nz + 1):
        for iy in range(ny + 1):
            for ix in range(nx + 1):
                ops.node(nid(ix, iy, iz), float(ix), float(iy), float(iz))
                if iz == 0:
                    ops.fix(nid(ix, iy, iz), 1, 1, 1)
    etag = 1
    for iz in range(nz):
        for iy in range(ny):
            for ix in range(nx):
                n = [
                    nid(ix, iy, iz), nid(ix+1, iy, iz), nid(ix+1, iy+1, iz), nid(ix, iy+1, iz),
                    nid(ix, iy, iz+1), nid(ix+1, iy, iz+1), nid(ix+1, iy+1, iz+1), nid(ix, iy+1, iz+1),
                ]
                ops.element("stdBrick", etag, *n, 1)
                etag += 1
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(nid(nx, ny, nz), 5.0, -3.0, -10.0)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("Pardiso", "-deterministic")
    ops.test("NormUnbalance", 1e-10, 10)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    u = np.array([ops.nodeDisp(t) for t in sorted(ops.getNodeTags())], dtype=np.float64)
    sp = ops.printA("-sparse", "-ret")
    hashes.append([
        hashlib.sha256(u.tobytes()).hexdigest(),
        hashlib.sha256(repr(sp).encode()).hexdigest(),
    ])
print("JSON " + json.dumps({"hashes": hashes}))
"""
    r0 = _run_child(script, {"LADRUNO_FAST_SCATTER": "0", "LADRUNO_BULK_GRAPH": "0"})
    r1 = _run_child(script, {"LADRUNO_FAST_SCATTER": "1", "LADRUNO_BULK_GRAPH": "1"})
    assert r1["hashes"] == r0["hashes"]
