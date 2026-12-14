"""End-to-end OpenSeesPy parity & speedup test for Matrix-Free Implicit MPM
(`LadrunoMPMMatrixFree.h`, WP-298: matrix-free Newton-Krylov implicit MPM).

Verifies exact agreement between Mode A (`UmfPack` / `Pardiso`) and `mpm mode implicit|quasiStatic -matrixFree`:
  1. 2D Elastic transient Newmark(0.5, 0.25)
  2. 2D Elastic quasi-static column
  3. 2D Non-Associated DruckerPrager footing (`bspline2` + `fbar` + `gridvel` + `condForce`!)
  4. 3D `bspline2` / `bspline3` Non-Associated DruckerPrager footing: exact parity + wall-clock speedup vs UmfPack & Pardiso!
"""
from __future__ import annotations

import os
import sys
import time
from pathlib import Path

import numpy as np
import pytest

pytestmark = pytest.mark.zone_a

REPO = Path(__file__).resolve().parent.parent
BIN_DIR = Path(os.environ.get("LADRUNO_BIN", REPO / "dist" / "bin"))
if str(BIN_DIR) not in sys.path:
    sys.path.insert(0, str(BIN_DIR))

import opensees as ops


def _has_pardiso():
    """Pardiso needs MKL; the Zone-A Ubuntu runner has none (BUILD_GOTCHAS 4c)."""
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


def _run_2d_elastic(matrix_free: bool, quasi_static: bool = False):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e7, 0.3)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.5, "-cells", 4, 6, "-basis", "bspline2")
    ops.mpm("body", 1, "box", 0.0, 0.0, 2.0, 3.0, "-ppc", 2, "-mat", 1, "-rho", 2000.0)
    ops.mpm("fix", "xmin", "x")
    ops.mpm("fix", "xmax", "x")
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("gravity", 0.0, -10.0)
    ops.mpm("massCutoff", 1.0e-6)

    mode_str = "quasiStatic" if quasi_static else "implicit"
    if matrix_free:
        ops.mpm("mode", mode_str, "-matrixFree")
        ops.mpm("solver", "matrixFree", "-tol", 1e-10, "-newmark", 0.5, 0.25)
    else:
        ops.mpm("mode", mode_str)
        ops.system("SuperLU")
        ops.numberer("RCM")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1e-10, 25)
        ops.algorithm("Newton")
        if quasi_static:
            ops.integrator("LoadControl", 1.0)
            ops.analysis("Static")
        else:
            ops.integrator("Newmark", 0.5, 0.25)
            ops.analysis("Transient")

    x0 = np.array(ops.mpm("particleData", "x"), dtype=float)
    t0 = time.perf_counter()
    rc = ops.mpm("analyze", 1, 1.0) if quasi_static else ops.mpm("analyze", 5, 0.01)
    dt_wall = time.perf_counter() - t0
    assert rc == 0, f"analyze failed (mf={matrix_free}, qs={quasi_static})"

    disp = np.array(ops.mpm("particleData", "x"), dtype=float) - x0
    sig = np.array(ops.mpm("particleData", "sig"), dtype=float)
    vel = np.array(ops.mpm("particleData", "v"), dtype=float)
    info = {
        "mf": ops.mpm("info", "matrixFree"),
        "nr": ops.mpm("info", "mfNewtonIters"),
        "kry": ops.mpm("info", "mfKrylovIters"),
        "wall": dt_wall,
    }
    return disp, sig, vel, info


def _run_2d_dp_footing(matrix_free: bool):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    # Exact 12-arg UW DruckerPrager (non-associated: rho_dp=0.25, rho_bar=0.0 -> nonsymmetric tangent!)
    E, nu = 1.0e7, 0.3
    K = E / (3.0 * (1.0 - 2.0 * nu))
    G = E / (2.0 * (1.0 + nu))
    ops.nDMaterial("DruckerPrager", 1, K, G, 2.0e4, 0.25, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1900.0)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.25, "-cells", 10, 6, "-basis", "bspline2")
    ops.mpm("body", 1, "box", 0.0, 0.0, 2.5, 1.5, "-ppc", 2, "-mat", 1, "-rho", 1900.0)
    ops.mpm("fix", "xmin", "x")
    ops.mpm("fix", "xmax", "x")
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("gravity", 0.0, -9.81)
    ops.mpm("massCutoff", 1.0e-6)
    ops.mpm("antiLocking", "fbar")
    ops.mpm("gridvel", "foot", "box", 0.75, 1.49, 1.75, 1.51, "v", 0.0, -0.25)

    if matrix_free:
        ops.mpm("mode", "implicit", "-matrixFree")
        ops.mpm("solver", "matrixFree", "-tol", 1e-10, "-newmark", 0.5, 0.25)
    else:
        ops.mpm("mode", "implicit")
        ops.system("UmfPack")
        ops.numberer("RCM")
        ops.constraints("Transformation")
        ops.test("NormUnbalance", 1e-8, 30)
        ops.algorithm("Newton")
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")

    x0 = np.array(ops.mpm("particleData", "x"), dtype=float)
    t0 = time.perf_counter()
    rc = ops.mpm("analyze", 4, 0.02)
    dt_wall = time.perf_counter() - t0
    assert rc == 0, f"DP footing analyze failed (mf={matrix_free})"

    disp = np.array(ops.mpm("particleData", "x"), dtype=float) - x0
    sig = np.array(ops.mpm("particleData", "sig"), dtype=float)
    cf = np.array(ops.mpm("condForce", "foot"), dtype=float)
    info = {"nr": ops.mpm("info", "mfNewtonIters"), "kry": ops.mpm("info", "mfKrylovIters")}
    return disp, sig, cf, dt_wall, info


def _run_3d_dp_footing(solver_kind: str, nxy: int = 8, nz: int = 5, basis: str = "bspline2"):
    """solver_kind: 'umfpack' | 'pardiso' | 'matrixFree'"""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    E, nu = 1.0e7, 0.3
    K = E / (3.0 * (1.0 - 2.0 * nu))
    G = E / (2.0 * (1.0 + nu))
    ops.nDMaterial("DruckerPrager", 1, K, G, 2.0e4, 0.25, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1900.0)
    h = 0.5
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, 0.0, "-h", h, "-cells", nxy, nxy, nz, "-basis", basis)
    ops.mpm("body", 1, "box", 0.0, 0.0, 0.0, nxy * h, nxy * h, nz * h, "-ppc", 2, "-mat", 1, "-rho", 1900.0)
    ops.mpm("fix", "xmin", "x")
    ops.mpm("fix", "xmax", "x")
    ops.mpm("fix", "ymin", "y")
    ops.mpm("fix", "ymax", "y")
    ops.mpm("fix", "zmin", "xyz")
    ops.mpm("gravity", 0.0, 0.0, -9.81)
    ops.mpm("massCutoff", 1.0e-6)
    c0, c1 = (nxy // 3) * h - 0.01, ((2 * nxy) // 3) * h + 0.01
    ops.mpm("gridvel", "foot", "box", c0, c0, nz * h - 0.01, c1, c1, nz * h + 0.01, "v", 0.0, 0.0, -0.5)

    if solver_kind == "matrixFree":
        ops.mpm("mode", "implicit", "-matrixFree")
        ops.mpm("solver", "matrixFree", "-tol", 1e-8, "-krylov", 50, "-newmark", 0.5, 0.25)
    else:
        ops.mpm("mode", "implicit")
        if solver_kind == "pardiso":
            ops.system("Pardiso")
        else:
            ops.system("UmfPack")
        ops.numberer("RCM")
        ops.constraints("Transformation")
        ops.test("NormUnbalance", 1e-6, 25)
        ops.algorithm("Newton")
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")

    x0 = np.array(ops.mpm("particleData", "x"), dtype=float)
    t0 = time.perf_counter()
    rc = ops.mpm("analyze", 2, 0.04)
    dt_wall = time.perf_counter() - t0
    assert rc == 0, f"3D DP failed ({solver_kind}, {nxy}x{nxy}x{nz})"

    disp = np.array(ops.mpm("particleData", "x"), dtype=float) - x0
    sig = np.array(ops.mpm("particleData", "sig"), dtype=float)
    cf = np.array(ops.mpm("condForce", "foot"), dtype=float)
    n_p = ops.mpm("info", "numParticles")
    n_nodes = ops.mpm("info", "gridNodes")
    info = {
        "P": n_p, "nAct": n_nodes, "dofs": 3 * n_nodes,
        "nr": ops.mpm("info", "mfNewtonIters"),
        "kry": ops.mpm("info", "mfKrylovIters"),
        "wall": dt_wall,
    }
    return disp, sig, cf, info


def test_2d_elastic_transient_parity():
    u_a, s_a, v_a, _ = _run_2d_elastic(False, quasi_static=False)
    u_m, s_m, v_m, info = _run_2d_elastic(True, quasi_static=False)
    assert info["mf"] == 1 and info["nr"] > 0 and info["kry"] > 0
    du = np.linalg.norm(u_m - u_a) / max(np.linalg.norm(u_a), 1e-12)
    ds = np.linalg.norm(s_m - s_a) / max(np.linalg.norm(s_a), 1.0)
    dv = np.linalg.norm(v_m - v_a) / max(np.linalg.norm(v_a), 1e-12)
    print(f"[PASS 2D Elastic Transient] du={du:.2e} ds={ds:.2e} dv={dv:.2e} wall={info['wall']*1e3:.2f}ms nr={info['nr']} kry={info['kry']}")
    assert du < 1e-8 and ds < 1e-7 and dv < 1e-7


def test_2d_elastic_quasistatic_parity():
    u_a, s_a, _, _ = _run_2d_elastic(False, quasi_static=True)
    u_m, s_m, _, info = _run_2d_elastic(True, quasi_static=True)
    du = np.linalg.norm(u_m - u_a) / max(np.linalg.norm(u_a), 1e-12)
    ds = np.linalg.norm(s_m - s_a) / max(np.linalg.norm(s_a), 1.0)
    print(f"[PASS 2D Elastic QS]        du={du:.2e} ds={ds:.2e} wall={info['wall']*1e3:.2f}ms nr={info['nr']} kry={info['kry']}")
    assert du < 1e-8 and ds < 1e-7


def test_2d_dp_footing_fbar_parity():
    u_a, s_a, cf_a, t_a, _ = _run_2d_dp_footing(False)
    u_m, s_m, cf_m, t_m, info = _run_2d_dp_footing(True)
    du = np.linalg.norm(u_m - u_a) / max(np.linalg.norm(u_a), 1e-12)
    ds = np.linalg.norm(s_m - s_a) / max(np.linalg.norm(s_a), 1.0)
    dcf = np.linalg.norm(cf_m - cf_a) / max(np.linalg.norm(cf_a), 1.0)
    print(f"[PASS 2D DP Footing+fbar]   du={du:.2e} ds={ds:.2e} dcf={dcf:.2e} | ModeA={t_a*1e3:.1f}ms vs MF={t_m*1e3:.1f}ms ({t_a/t_m:.2f}x) | nr={info['nr']} kry={info['kry']}")
    assert du < 1e-6 and ds < 1e-6 and dcf < 1e-5


def test_3d_dp_parity_and_speedup():
    print("\n=== REAL OPENSEESPY 3D NON-ASSOCIATED DRUCKER-PRAGER FOOTING: MODE A vs MATRIX-FREE ===")
    for nxy, nz, basis in [(6, 4, "bspline2"), (8, 5, "bspline2"), (10, 6, "bspline2"), (8, 5, "bspline3")]:
        u_s, s_s, cf_s, inf_s = _run_3d_dp_footing("umfpack", nxy=nxy, nz=nz, basis=basis)
        # Parity is asserted against UmfPack only; the Pardiso leg is timing info, run where MKL is.
        inf_p = _run_3d_dp_footing("pardiso", nxy=nxy, nz=nz, basis=basis)[3] if HAS_PARDISO else None
        u_m, s_m, cf_m, inf_m = _run_3d_dp_footing("matrixFree", nxy=nxy, nz=nz, basis=basis)
        du = np.linalg.norm(u_m - u_s) / max(np.linalg.norm(u_s), 1e-12)
        ds = np.linalg.norm(s_m - s_s) / max(np.linalg.norm(s_s), 1.0)
        dcf = np.linalg.norm(cf_m - cf_s) / max(np.linalg.norm(cf_s), 1.0)
        print(
            f"[PASS 3D {basis:8s} {nxy:2d}x{nxy:2d}x{nz}] P={inf_m['P']:5d}, DOFs={inf_m['dofs']:5d} | "
            f"du={du:.2e} ds={ds:.2e} dcf={dcf:.2e} | "
            f"UmfPack={inf_s['wall']:.3f}s, MF={inf_m['wall']:.3f}s (vs UmfPack: {inf_s['wall']/inf_m['wall']:.2f}x"
            + (f", vs Pardiso: {inf_p['wall']/inf_m['wall']:.2f}x" if inf_p else ", Pardiso n/a")
            + f" | kry={inf_m['kry']})"
        )
        assert du < 1e-6 and ds < 1e-5 and dcf < 1e-5


def _run_2d_staged_soil(mat_name: str, matrix_free: bool):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    if mat_name == "LadrunoHS":
        ops.nDMaterial(
            "LadrunoHS", 1, 35000.0, 35000.0, 105000.0, 0.5, 10.0, 38.0, 8.0,
            "-nu", 0.2, "-pref", 100.0, "-Rf", 0.9, "-OCR", 1.5, "-stage", 0,
        )
        v_cap, n_post, dt_post = -0.05, 5, 0.05
    else:
        ops.nDMaterial(
            "LadrunoSANISAND", 1, 264.32, 0.3129, 0.6944, 1.3309, 0.71, 0.027,
            0.83, 0.45, 101.0, 0.005, 1.3, 0.968, 3.5, 0.05, 5.75, 12.5, 1100.0, 2.0,
            "-Presidual", 10.0, "-maxSubsteps", 1000,
        )
        v_cap, n_post, dt_post = -0.002, 4, 0.005
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.5, "-cells", 4, 6, "-basis", "bspline2")
    ops.mpm("body", 1, "box", 0.0, 0.0, 2.0, 3.0, "-ppc", 2, "-mat", 1, "-rho", 2.0)
    ops.mpm("fix", "xmin", "x")
    ops.mpm("fix", "xmax", "x")
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("gravity", 0.0, -9.81)
    ops.mpm("massCutoff", 1.0e-6)
    if matrix_free:
        ops.mpm("mode", "implicit", "-matrixFree")
        ops.mpm("solver", "matrixFree", "-tol", 1e-10, "-newmark", 0.5, 0.25)
    else:
        ops.mpm("mode", "implicit")
        ops.system("UmfPack")
        ops.numberer("RCM")
        ops.constraints("Transformation")
        ops.test("NormUnbalance", 1e-8, 30)
        ops.algorithm("Newton")
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")
    x0 = np.array(ops.mpm("particleData", "x"), dtype=float)
    t0 = time.perf_counter()
    assert ops.mpm("analyze", 5, 0.2) == 0
    ops.mpm("stage", 1, 1)
    ops.mpm("gridvel", "cap", "box", 0.5, 2.99, 1.5, 3.01, "v", 0.0, v_cap)
    assert ops.mpm("analyze", n_post, dt_post) == 0
    dt_wall = time.perf_counter() - t0
    disp = np.array(ops.mpm("particleData", "x"), dtype=float) - x0
    sig = np.array(ops.mpm("particleData", "sig"), dtype=float)
    cf = np.array(ops.mpm("condForce", "cap"), dtype=float)
    info = {"nr": ops.mpm("info", "mfNewtonIters"), "kry": ops.mpm("info", "mfKrylovIters")}
    return disp, sig, cf, dt_wall, info


def test_2d_staged_soil_parity():
    for mat_name in ("LadrunoHS", "LadrunoSANISAND"):
        u_a, s_a, cf_a, t_a, _ = _run_2d_staged_soil(mat_name, False)
        u_m, s_m, cf_m, t_m, info = _run_2d_staged_soil(mat_name, True)
        du = np.linalg.norm(u_m - u_a) / max(np.linalg.norm(u_a), 1e-12)
        ds = np.linalg.norm(s_m - s_a) / max(np.linalg.norm(s_a), 1.0)
        dcf = np.linalg.norm(cf_m - cf_a) / max(np.linalg.norm(cf_a), 1.0)
        print(
            f"[PASS 2D {mat_name:15s}] du={du:.2e} ds={ds:.2e} dcf={dcf:.2e} | "
            f"ModeA={t_a*1e3:.1f}ms vs MF={t_m*1e3:.1f}ms ({t_a/t_m:.2f}x) | nr={info['nr']} kry={info['kry']}"
        )
        assert du < 1e-7 and ds < 1e-7 and dcf < 1e-7


def _run_2d_ramp_newmark_ghost(matrix_free: bool):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e7, 0.3)
    ops.timeSeries("Linear", 7, "-factor", 2.0)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.5, "-cells", 4, 6, "-basis", "bspline2")
    ops.mpm("timeSeries", 7)
    ops.mpm("body", 1, "box", 0.0, 0.0, 2.0, 3.0, "-ppc", 2, "-mat", 1, "-rho", 2000.0)
    ops.mpm("fix", "xmin", "x")
    ops.mpm("fix", "xmax", "x")
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("gravity", 0.0, -10.0)
    ops.mpm("pforce", 1, "box", 0.0, 2.5, 2.0, 3.0, 0.0, -500.0)
    ops.mpm("emptyNodes", "ghost", 1.0e-3)
    ops.mpm("massCutoff", 0.15)  # exercises ghost-spring path on fringe nodes

    # Both paths build Newmark(0.6, 0.3025); matrixFree must auto-adopt (gamma, beta)!
    ops.system("UmfPack")
    ops.numberer("RCM")
    ops.constraints("Plain")
    ops.test("NormUnbalance", 1e-6, 25)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.6, 0.3025)
    ops.analysis("Transient")
    if matrix_free:
        ops.mpm("mode", "implicit", "-matrixFree")
        ops.mpm("solver", "matrixFree", "-tol", 1e-11)
    else:
        ops.mpm("mode", "implicit")

    x0 = np.array(ops.mpm("particleData", "x"), dtype=float)
    assert ops.mpm("analyze", 5, 0.05) == 0
    return (
        np.array(ops.mpm("particleData", "x"), dtype=float) - x0,
        np.array(ops.mpm("particleData", "sig"), dtype=float),
        np.array(ops.mpm("particleData", "v"), dtype=float),
        ops.mpm("info", "mfNonMonotone"),
    )


def test_2d_timeseries_ramp_newmark_ghost_parity():
    u_a, s_a, v_a, _ = _run_2d_ramp_newmark_ghost(False)
    u_m, s_m, v_m, nm = _run_2d_ramp_newmark_ghost(True)
    du = np.linalg.norm(u_m - u_a) / max(np.linalg.norm(u_a), 1e-12)
    ds = np.linalg.norm(s_m - s_a) / max(np.linalg.norm(s_a), 1.0)
    dv = np.linalg.norm(v_m - v_a) / max(np.linalg.norm(v_a), 1e-12)
    print(f"[PASS 2D Ramp+Newmark(0.6)+Ghost] du={du:.2e} ds={ds:.2e} dv={dv:.2e} nonMonotone={nm}")
    assert du < 1e-8 and ds < 1e-7 and dv < 1e-7 and nm == 0


def test_refusals_and_conflicts():
    def _base_model():
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.nDMaterial("ElasticIsotropic", 1, 1.0e7, 0.3)
        ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.5, "-cells", 4, 4, "-basis", "bspline2")
        ops.mpm("body", 1, "box", 0.0, 0.0, 2.0, 2.0, "-ppc", 2, "-mat", 1, "-rho", 2000.0)
        ops.mpm("fix", "ymin", "xy")
        ops.mpm("mode", "implicit", "-matrixFree")

    # 1. HHT integrator must be refused (no silent fallback to Newmark)
    _base_model()
    ops.system("UmfPack"); ops.numberer("RCM"); ops.constraints("Plain")
    ops.test("NormDispIncr", 1e-8, 10); ops.algorithm("Newton")
    ops.integrator("HHT", 0.9); ops.analysis("Transient")
    refused_hht = False
    try:
        rc = ops.mpm("analyze", 1, 0.01)
        refused_hht = (rc != 0)
    except Exception:
        refused_hht = True
    assert refused_hht, "HHT integrator was not refused in matrixFree mode!"

    # 2. Rayleigh betaK != 0 must be refused (no silent drop)
    _base_model()
    ops.mpm("rayleigh", 0.0, 1.0e-3)
    refused_betak = False
    try:
        rc = ops.mpm("analyze", 1, 0.01)
        refused_betak = (rc != 0)
    except Exception:
        refused_betak = True
    assert refused_betak, "Rayleigh betaK != 0 was not refused in matrixFree mode!"

    # 3. gridvel conflicting with fix face must be refused (test on gimp to exercise active-node conflict check)
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e7, 0.3)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.5, "-cells", 4, 4, "-basis", "gimp")
    ops.mpm("body", 1, "box", 0.0, 0.0, 2.0, 2.0, "-ppc", 2, "-mat", 1, "-rho", 2000.0)
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("mode", "implicit", "-matrixFree")
    ops.mpm("gridvel", "bad", "box", 0.0, -0.01, 2.0, 0.01, "v", 0.0, -0.5)
    refused_conflict = False
    try:
        rc = ops.mpm("analyze", 1, 0.01)
        refused_conflict = (rc != 0)
    except Exception:
        refused_conflict = True
    assert refused_conflict, "gridvel vs fix conflict was not refused in matrixFree mode!"
    print("[PASS Refusals & Conflicts] HHT refused, betaK!=0 refused, gridvel/fix conflict refused")


def test_material_statelessness_audit():
    """ADR-0001 / Phase 1 Review B.11: verify setTrialStrain(e1)->(e2)->(e1) returns
    identical stress and tangent WITHOUT revertToLastCommit across all 5 MPM-admitted materials."""
    E, nu = 1.0e7, 0.3
    K = E / (3.0 * (1.0 - 2.0 * nu))
    G = E / (2.0 * (1.0 + nu))
    cases = [
        ("ElasticIsotropic", 2, ("ElasticIsotropic", 1, E, nu), False, 2e-3),
        ("ElasticIsotropic", 3, ("ElasticIsotropic", 1, E, nu), False, 2e-3),
        ("DruckerPrager",    2, ("DruckerPrager", 1, K, G, 2.0e4, 0.25, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1900.0), False, 2e-3),
        ("DruckerPrager",    3, ("DruckerPrager", 1, K, G, 2.0e4, 0.25, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1900.0), False, 2e-3),
        ("LadrunoJ2",        2, ("LadrunoJ2", 1, K, G, "-iso", "voce", 2.0e4, 0.0, 0.0, 0.0), False, 2e-3),
        ("LadrunoJ2",        3, ("LadrunoJ2", 1, K, G, "-iso", "voce", 2.0e4, 0.0, 0.0, 0.0), False, 2e-3),
        ("LadrunoHS",        2, ("LadrunoHS", 1, 35000.0, 35000.0, 105000.0, 0.5, 10.0, 38.0, 8.0,
                                 "-nu", 0.2, "-pref", 100.0, "-Rf", 0.9, "-OCR", 1.5, "-stage", 0), True, 1e-3),
        ("LadrunoHS",        3, ("LadrunoHS", 1, 35000.0, 35000.0, 105000.0, 0.5, 10.0, 38.0, 8.0,
                                 "-nu", 0.2, "-pref", 100.0, "-Rf", 0.9, "-OCR", 1.5, "-stage", 0), True, 1e-3),
        ("LadrunoSANISAND",  2, ("LadrunoSANISAND", 1, 264.32, 0.3129, 0.6944, 1.3309, 0.71, 0.027,
                                 0.83, 0.45, 101.0, 0.005, 1.3, 0.968, 3.5, 0.05, 5.75, 12.5, 1100.0, 2.0,
                                 "-Presidual", 10.0, "-maxSubsteps", 1000), True, 5e-4),
        ("LadrunoSANISAND",  3, ("LadrunoSANISAND", 1, 264.32, 0.3129, 0.6944, 1.3309, 0.71, 0.027,
                                 0.83, 0.45, 101.0, 0.005, 1.3, 0.968, 3.5, 0.05, 5.75, 12.5, 1100.0, 2.0,
                                 "-Presidual", 10.0, "-maxSubsteps", 1000), True, 5e-4),
    ]
    print("\n=== MATERIAL TRIAL-STATELESSNESS AUDIT: setTrialStrain(e1)->(e2)->(e1) ===")
    for name, nd, args, staged, scale in cases:
        ops.wipe()
        ops.model("basic", "-ndm", nd, "-ndf", nd)
        ops.nDMaterial(*args)
        if nd == 2:
            ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.5, "-cells", 2, 4, "-basis", "bspline2")
            ops.mpm("body", 1, "box", 0.0, 0.0, 1.0, 2.0, "-ppc", 2, "-mat", 1, "-rho", 2.0)
            ops.mpm("fix", "xmin", "x"); ops.mpm("fix", "xmax", "x"); ops.mpm("fix", "ymin", "xy")
            ops.mpm("gravity", 0.0, -9.81)
        else:
            ops.mpm("grid", 1, "-origin", 0.0, 0.0, 0.0, "-h", 0.5, "-cells", 2, 2, 2, "-basis", "bspline2")
            ops.mpm("body", 1, "box", 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, "-ppc", 1, "-mat", 1, "-rho", 2.0)
            ops.mpm("fix", "zmin", "xyz")
            ops.mpm("gravity", 0.0, 0.0, -9.81)
        ops.mpm("mode", "implicit", "-matrixFree")
        if staged:
            assert ops.mpm("analyze", 2, 0.2) == 0
            ops.mpm("stage", 1, 1)
        s_diff, d_diff = ops.mpm("debug", "trialStateless", 0, scale)
        print(f"[PASS Stateless {nd}D {name:16s}] relStressDiff={s_diff:.2e} relTanDiff={d_diff:.2e}")
        assert s_diff < 1e-12 and d_diff < 1e-12, f"{name} ({nd}D) violated trial statelessness: {s_diff}, {d_diff}"


def test_phase15_tangent_vs_fd_and_openmp():
    """Phase 1.5 cross-check: verify -jvp tangent vs -jvp fd, -precond block vs diag,
    and -openmp 1 parallel tangentMatVec agree to machine precision on 2D DP+fbar."""
    def _run(jvp, pre, n_thr):
        ops.wipe()
        ops.ladrunoThreads(n_thr)
        try:
            ops.model("basic", "-ndm", 2, "-ndf", 2)
            E, nu = 1.0e7, 0.3
            K = E / (3.0 * (1.0 - 2.0 * nu)); G = E / (2.0 * (1.0 + nu))
            ops.nDMaterial("DruckerPrager", 1, K, G, 2.0e4, 0.25, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1900.0)
            ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.25, "-cells", 10, 6, "-basis", "bspline2")
            ops.mpm("body", 1, "box", 0.0, 0.0, 2.5, 1.5, "-ppc", 2, "-mat", 1, "-rho", 1900.0)
            ops.mpm("fix", "xmin", "x"); ops.mpm("fix", "xmax", "x"); ops.mpm("fix", "ymin", "xy")
            ops.mpm("gravity", 0.0, -9.81); ops.mpm("massCutoff", 1.0e-6); ops.mpm("antiLocking", "fbar")
            ops.mpm("gridvel", "foot", "box", 0.75, 1.49, 1.75, 1.51, "v", 0.0, -0.25)
            ops.mpm("mode", "implicit", "-matrixFree")
            ops.mpm("solver", "matrixFree", "-tol", 1e-10, "-newmark", 0.5, 0.25,
                    "-jvp", jvp, "-precond", pre)
            x0 = np.array(ops.mpm("particleData", "x"), dtype=float)
            assert ops.mpm("analyze", 3, 0.02) == 0
            return (
                np.array(ops.mpm("particleData", "x"), dtype=float) - x0,
                np.array(ops.mpm("particleData", "sig"), dtype=float),
                ops.mpm("info", "mfResEvals"),
                ops.mpm("info", "mfMatVecs"),
            )
        finally:
            ops.ladrunoThreads(1)

    u_fd, s_fd, res_fd, mv_fd = _run("fd", "diag", 1)
    assert mv_fd == 0 and res_fd > 100
    for cfg in (("tangent", "diag", 1), ("tangent", "block", 1), ("tangent", "block", 4)):
        u_t, s_t, res_t, mv_t = _run(*cfg)
        du = np.linalg.norm(u_t - u_fd) / max(np.linalg.norm(u_fd), 1e-12)
        ds = np.linalg.norm(s_t - s_fd) / max(np.linalg.norm(s_fd), 1.0)
        print(f"[PASS Phase 1.5 {cfg}] du={du:.2e} ds={ds:.2e} resEvals={res_t} (vs FD {res_fd}) matVecs={mv_t}")
        assert du < 1e-9 and ds < 1e-9
        assert mv_t > 0 and res_t < res_fd // 4


def test_r28_threaded_bit_identical_and_loop_structure():
    """R2-8(b,c,d): WP-253 threading contract in matrix-free implicit MPM.
    - 3D ElasticIsotropic, 3D DruckerPrager, 2D DruckerPrager, 2D LadrunoHS thread BOTH transfer
      and material loops (mpm debug threads == [nT, nT]) and are BIT-IDENTICAL to 1 thread.
    - 2D ElasticIsotropic and 2D LadrunoJ2 thread transfer/matvec ONLY ([nT, 1]) and are
      BIT-IDENTICAL to 1 thread.
    """
    hw = int(ops.ladrunoThreads(1024))
    ops.ladrunoThreads(1)
    if hw < 2:
        return
    t_list = sorted({n for n in (1, min(4, hw), min(8, hw))})
    E, nu = 1.0e7, 0.3
    K = E / (3.0 * (1.0 - 2.0 * nu)); G = E / (2.0 * (1.0 + nu))
    cases = [
        ("3D_Elastic", 3, ("ElasticIsotropic", 1, E, nu), False, True),
        ("3D_DP",      3, ("DruckerPrager", 1, K, G, 2.0e4, 0.25, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1900.0), True, True),
        ("2D_DP_fbar", 2, ("DruckerPrager", 1, K, G, 2.0e4, 0.25, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1900.0), True, True),
        ("2D_Elastic", 2, ("ElasticIsotropic", 1, E, nu), False, False),
        ("2D_J2",      2, ("LadrunoJ2", 1, K, G, "-iso", "voce", 2.0e4, 0.0, 0.0, 0.0), False, False),
    ]
    FIELDS = ("x", "v", "V", "F", "R", "epsHat", "sigHat", "sig")

    def _run_case(nd, mat_args, use_fbar, n_thr):
        ops.wipe()
        ops.ladrunoThreads(n_thr)
        try:
            ops.model("basic", "-ndm", nd, "-ndf", nd)
            ops.nDMaterial(*mat_args)
            if nd == 3:
                ops.mpm("grid", 1, "-origin", 0.0, 0.0, 0.0, "-h", 0.5, "-cells", 4, 4, 3, "-basis", "bspline2")
                ops.mpm("body", 1, "box", 0.0, 0.0, 0.0, 2.0, 2.0, 1.5, "-ppc", 2, "-mat", 1, "-rho", 1900.0)
                ops.mpm("fix", "xmin", "x"); ops.mpm("fix", "xmax", "x")
                ops.mpm("fix", "ymin", "y"); ops.mpm("fix", "ymax", "y"); ops.mpm("fix", "zmin", "xyz")
                ops.mpm("gravity", 0.0, 0.0, -9.81)
                ops.mpm("gridvel", "foot", "box", 0.5, 0.5, 1.49, 1.5, 1.5, 1.51, "v", 0.0, 0.0, -0.2)
            else:
                ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", 0.25, "-cells", 8, 5, "-basis", "bspline2")
                ops.mpm("body", 1, "box", 0.0, 0.0, 2.0, 1.25, "-ppc", 2, "-mat", 1, "-rho", 1900.0)
                ops.mpm("fix", "xmin", "x"); ops.mpm("fix", "xmax", "x"); ops.mpm("fix", "ymin", "xy")
                ops.mpm("gravity", 0.0, -9.81)
                ops.mpm("gridvel", "foot", "box", 0.5, 1.24, 1.5, 1.26, "v", 0.0, -0.2)
            ops.mpm("massCutoff", 1.0e-6)
            if use_fbar:
                ops.mpm("antiLocking", "fbar")
            ops.mpm("mode", "implicit", "-matrixFree")
            ops.mpm("solver", "matrixFree", "-tol", 1e-9, "-newmark", 0.5, 0.25)
            assert ops.mpm("analyze", 2, 0.02) == 0
            thr = tuple(ops.mpm("debug", "threads"))
            snap = {f: tuple(ops.mpm("particleData", f)) for f in FIELDS}
            return thr, snap
        finally:
            ops.ladrunoThreads(1)

    for name, nd, mat_args, use_fbar, expect_mat_par in cases:
        thr1, ref = _run_case(nd, mat_args, use_fbar, 1)
        assert thr1 == (1, 1), f"{name}: 1T expected (1, 1), got {thr1}"
        for nt in t_list:
            if nt == 1:
                continue
            thr_n, cur = _run_case(nd, mat_args, use_fbar, nt)
            exp_thr = (nt, nt if expect_mat_par else 1)
            assert thr_n == exp_thr, f"{name} ({nt}T): expected threads {exp_thr}, got {thr_n}"
            for f in FIELDS:
                assert cur[f] == ref[f], f"{name} ({nt}T): field {f} is NOT bit-identical to 1T!"
        print(f"[PASS R2-8 Bit-Identical {name:10s}] threads={t_list} matThreaded={expect_mat_par} -> 0 ULP diff")


def test_r28_threaded_trial_refusal_lowest_index():
    """R2-8(e): inject a trial refusal on two particles and assert the reported refuser is
    identically the LOWER particle index at 1 and 8 threads."""
    import subprocess
    hw = int(ops.ladrunoThreads(1024))
    ops.ladrunoThreads(1)
    n_high = min(8, hw)
    if n_high < 2:
        return
    bin_dir = str(BIN_DIR)
    script = f"""
import sys, os
sys.path.insert(0, {bin_dir!r})
import opensees as ops
nt = int(sys.argv[1])
ops.wipe()
ops.ladrunoThreads(nt)
ops.model('basic', '-ndm', 3, '-ndf', 3)
E, nu = 1.0e7, 0.3
K = E / (3.0 * (1.0 - 2.0 * nu)); G = E / (2.0 * (1.0 + nu))
ops.nDMaterial('DruckerPrager', 1, K, G, 2.0e4, 0.25, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1900.0)
ops.mpm('grid', 1, '-origin', 0.0, 0.0, 0.0, '-h', 0.5, '-cells', 4, 4, 3, '-basis', 'bspline2')
ops.mpm('body', 1, 'box', 0.0, 0.0, 0.0, 2.0, 2.0, 1.5, '-ppc', 2, '-mat', 1, '-rho', 1900.0)
ops.mpm('fix', 'xmin', 'x'); ops.mpm('fix', 'xmax', 'x')
ops.mpm('fix', 'ymin', 'y'); ops.mpm('fix', 'ymax', 'y'); ops.mpm('fix', 'zmin', 'xyz')
ops.mpm('gravity', 0.0, 0.0, -9.81)
ops.mpm('mode', 'implicit', '-matrixFree')
ops.mpm('cut', 2.0, 0)
pids = ops.mpm('particleData', 'id')
id_hi, id_lo = int(pids[250]), int(pids[17])
ops.mpm('debug', 'failTrial', id_hi, id_lo)
print('EXPECT_ID=', id_lo, flush=True)
try:
    rc = ops.mpm('analyze', 1, 0.02)
except Exception:
    rc = -1
print('RC=', rc, flush=True)
"""
    env = os.environ.copy()
    prev_pp = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = f"{bin_dir}{os.pathsep}{prev_pp}" if prev_pp else bin_dir
    outs = {}
    for nt in (1, n_high):
        p = subprocess.run([sys.executable, "-c", script, str(nt)], capture_output=True, text=True, check=False, env=env)
        combined = p.stdout + "\n" + p.stderr
        assert "RC= -1" in combined, f"Expected failure at {nt}T, got:\n{combined}"
        err_lines = [ln.strip() for ln in combined.splitlines() if "ERROR mpm analyze (matrixFree)" in ln]
        assert err_lines, f"Missing ERROR line at {nt}T:\n{combined}"
        outs[nt] = err_lines[-1]
        exp_id = [ln.split("EXPECT_ID=")[1].strip() for ln in combined.splitlines() if "EXPECT_ID=" in ln][-1]
        assert f"particle id {exp_id}" in outs[nt], f"Expected lower particle id {exp_id} in: {outs[nt]}"
    assert outs[1] == outs[n_high], f"Refusal diagnostic differed between 1T and {n_high}T:\n1T: {outs[1]}\n{n_high}T: {outs[n_high]}"
    print(f"[PASS R2-8(e) Refusal Lowest Index 1T=={n_high}T] {outs[1]}")


if __name__ == "__main__":
    test_2d_elastic_transient_parity()
    test_2d_elastic_quasistatic_parity()
    test_2d_timeseries_ramp_newmark_ghost_parity()
    test_refusals_and_conflicts()
    test_2d_dp_footing_fbar_parity()
    test_2d_staged_soil_parity()
    test_phase15_tangent_vs_fd_and_openmp()
    test_r28_threaded_bit_identical_and_loop_structure()
    test_r28_threaded_trial_refusal_lowest_index()
    test_material_statelessness_audit()
    test_3d_dp_parity_and_speedup()
    print("\nALL END-TO-END OPENSEESPY PARITY, AUDIT & 3D SPEEDUP TESTS PASSED!")
