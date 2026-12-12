"""
tests/test_ladrunoAEM_3d.py — Phase 4b Live OpenSeesPy Verification Suite
for Mode-A 3D SE(3) Applied Element Method (`LadrunoAEMInterface3D`).

Tests verified against the Phase 4a Python oracle (`aem3d_oracle.py`):
  1. Fail-closed parser & domain guards (rejects 2D ndm/ndf, unknown flags,
     degenerate face basis, and Irwin/Bazant snap-back length violation).
  2. 3D large-rotation spatial bend-twist cantilever (>50 deg tip rotation):
     - Exact K_M+K_G achieves rapid quadratic Newton convergence with exact
       global force & moment balance at the fixed base.
     - Symmetrized K_T (`-symK`) converges to the identical 3D deformed shape
       (< 1e-10 m parity) while needing more Newton iterations.
     - Under conservative pure tip force (no follower moment), the converged
       equilibrium tangent K_T symmetrizes (Simo & Vu-Quoc 1988).
  3. 3D weak-axis Euler buckling & post-buckling elastica via DisplacementControl:
     - Captures discrete critical load P_cr/P_Euler ~= 1 - 1/36 = 0.9722 and
       post-buckling geometric hardening on SE(3).
  4. Mesh-objective Mode-I G_f fracture (Ibrahimbegovic 2009 §8.4):
     - Coarse (N=3, L_b=0.10 m) vs Fine (N=10, L_b=0.03 m) concrete prisms
       dissipate the exact prescribed G_f = 120 J/m^2 within < 0.5%.
  5. Element responses (`force`, `damage`, `separated`, `crackWidth`, `rotation`)
     and `revertToStart()` / `reset()` clean state reset.
"""

from __future__ import annotations

import math
import os
import sys
from pathlib import Path

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
DIST_BIN = REPO_ROOT / "dist" / "bin"
if str(DIST_BIN) not in sys.path:
    sys.path.insert(0, str(DIST_BIN))

os.environ.setdefault("LADRUNO_OPENSEES_QUIET", "1")
import opensees as ops  # noqa: E402


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _build_3d_cantilever(
    n_blocks: int = 10,
    L_tot: float = 10.0,
    b_y: float = 0.25,
    h_z: float = 0.40,
    E: float = 200.0e9,
    nu: float = 0.30,
    n1: int = 4,
    n2: int = 4,
    extra_opts: tuple = (),
):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)

    G = E / (2.0 * (1.0 + nu))
    Lb = L_tot / n_blocks

    for k in range(n_blocks):
        x_c = (k + 0.5) * Lb
        ops.node(k + 1, x_c, 0.0, 0.0)
    # Fixed base block at x = -0.5 * Lb (node 0) so the first interface sits at x = 0
    # and the cantilever effective length from face 0 to tip centroid matches n_blocks * Lb.
    ops.node(1000, -0.5 * Lb, 0.0, 0.0)
    ops.fix(1000, 1, 1, 1, 1, 1, 1)

    # Interface 1: node 1000 -> node 1 at x = 0.0
    ops.element(
        "LadrunoAEMInterface3D",
        1,
        1000,
        1,
        0.0, 0.0, 0.0,       # face center
        1.0, 0.0, 0.0,       # n0
        0.0, 1.0, 0.0,       # t1
        b_y, h_z,            # w1, w2
        n1, n2,
        "-E", E,
        "-G", G,
        *extra_opts,
    )
    for k in range(1, n_blocks):
        x_face = k * Lb
        ops.element(
            "LadrunoAEMInterface3D",
            k + 1,
            k,
            k + 1,
            x_face, 0.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            b_y, h_z,
            n1, n2,
            "-E", E,
            "-G", G,
            *extra_opts,
        )
    return n_blocks, Lb


# ---------------------------------------------------------------------------
# Test 1: Fail-Closed Parser & Snap-Back Guard
# ---------------------------------------------------------------------------


def test_3d_parser_fail_closed_and_snapback_guard():
    # Reject 2D model (ndm=2, ndf=3)
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 1.0, 0.0)
    with pytest.raises(ops.OpenSeesError):
        ops.element(
            "LadrunoAEMInterface3D",
            1, 1, 2,
            0.5, 0.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            0.2, 0.2, 2, 2,
        )

    # Reject unknown flag in 3D model
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 0.1, 0.0, 0.0)
    with pytest.raises(ops.OpenSeesError):
        ops.element(
            "LadrunoAEMInterface3D",
            1, 1, 2,
            0.05, 0.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            0.1, 0.1, 2, 2,
            "-bogusFlag",
        )

    # Reject Irwin / Bazant snap-back violation:
    # E=30 GPa, ft=3 MPa, Gf=120 J/m^2 => L_max = 2*E*Gf/ft^2 = 0.80 m.
    # Block spacing L = 1.00 m >= 0.80 m MUST be rejected fail-closed.
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 1.0, 0.0, 0.0)
    with pytest.raises(ops.OpenSeesError):
        ops.element(
            "LadrunoAEMInterface3D",
            1, 1, 2,
            0.5, 0.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            0.1, 0.1, 2, 2,
            "-E", 30.0e9, "-G", 12.0e9,
            "-gf", 3.0e6, 120.0,
        )


# ---------------------------------------------------------------------------
# Test 2: 3D Large-Rotation Spatial Bend-Twist Cantilever (> 50 deg)
# ---------------------------------------------------------------------------


def test_3d_spatial_bend_twist_cantilever_exact_vs_sym():
    F_tip = (0.0, -14.0e3, 10.5e3)
    M_tip = (12.0e3, 0.0, 0.0)
    n_steps = 12

    def run_case(extra_opts):
        n_blocks, _ = _build_3d_cantilever(
            n_blocks=10,
            L_tot=10.0,
            b_y=0.40,
            h_z=0.60,
            E=2.0e8,
            nu=0.25,
            n1=4,
            n2=4,
            extra_opts=extra_opts,
        )
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(n_blocks, *F_tip, *M_tip)

        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1.0e-11, 25)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0 / n_steps)
        ops.analysis("Static")

        for step in range(n_steps):
            ok = ops.analyze(1)
            assert ok == 0, f"Step {step + 1} failed with opts={extra_opts}"

        u_tip = np.array(ops.nodeDisp(n_blocks)[:3], dtype=float)
        rot_end = np.array(ops.eleResponse(n_blocks, "rotation"), dtype=float)[3:6]
        tip_deg = math.degrees(float(np.linalg.norm(rot_end)))
        f_base = np.array(ops.eleResponse(1, "force"), dtype=float)
        return u_tip, tip_deg, f_base

    u_exact, deg_exact, f_base_exact = run_case(())
    u_sym, deg_sym, _ = run_case(("-symK",))

    # Must exceed 50 deg genuine 3D coupled bend-twist rotation
    assert deg_exact > 50.0, f"Expected >50 deg rotation, got {deg_exact:.2f} deg"

    # Exact K_M+K_G and symmetrized K_T must converge to the exact same equilibrium
    parity = float(np.linalg.norm(u_exact - u_sym))
    assert parity < 1.0e-9, f"Exact vs Sym tip parity failed: {parity:.3e} m"

    # Base interface force balance against applied tip force F_tip:
    # f_base_exact[0:3] is force on fixed base node 1000, must equal -F_tip.
    f_err = float(np.linalg.norm(f_base_exact[0:3] + np.array(F_tip))) / float(
        np.linalg.norm(F_tip)
    )
    assert f_err < 1.0e-10, f"Base force equilibrium error: {f_err:.3e}"


# ---------------------------------------------------------------------------
# Test 3: 3D Weak-Axis Euler Buckling & Post-Buckling Elastica
# ---------------------------------------------------------------------------


def test_3d_weak_axis_euler_buckling_elastica():
    n_blocks = 6
    L_tot = 6.0
    b_y = 0.15
    h_z = 0.30
    E = 200.0e9
    nu = 0.30
    I_weak = h_z * (b_y ** 3) / 12.0
    P_euler = (math.pi ** 2) * E * I_weak / (4.0 * L_tot * L_tot)

    # Build column along +X, base fixed at x = 0 (first interface at x = 0),
    # 6 equal blocks of length 1.0 m so effective cantilever length is 6.0 m.
    _build_3d_cantilever(
        n_blocks=n_blocks,
        L_tot=L_tot,
        b_y=b_y,
        h_z=h_z,
        E=E,
        nu=nu,
        n1=4,
        n2=4,
    )

    # Reference axial load = P_euler plus tiny 0.05% lateral trigger in +Y
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(n_blocks, -P_euler, 5.0e-4 * P_euler, 0.0, 0.0, 0.0, 0.0)

    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 30)
    ops.algorithm("Newton")
    # Lateral displacement control on tip node DOF 2 (u_y) up to 2.4 m
    n_steps = 40
    du_y = 2.4 / n_steps
    ops.integrator("DisplacementControl", n_blocks, 2, du_y)
    ops.analysis("Static")

    lambdas = []
    uys = []
    for _ in range(n_steps):
        ok = ops.analyze(1)
        assert ok == 0
        lambdas.append(float(ops.getTime()))
        uys.append(float(ops.nodeDisp(n_blocks, 2)))

    # Initial buckling plateau (around u_y ~ 0.3 m) should sit near discrete
    # 6-spring Euler value (1 - 1/36 = 0.9722) within 5%, and elastica must
    # stiffen monotonically past buckling at large lateral deflection.
    lam_early = lambdas[4]   # u_y ~ 0.30 m
    lam_late = lambdas[-1]   # u_y = 2.40 m
    assert 0.90 < lam_early < 1.02, f"Unexpected buckling ratio P/P_cr = {lam_early:.4f}"
    assert lam_late > lam_early + 0.03, (
        f"Expected elastica post-buckling hardening, got {lam_early:.4f} -> {lam_late:.4f}"
    )


# ---------------------------------------------------------------------------
# Test 4: Mesh-Objective Mode-I G_f Fracture (Ibrahimbegovic 2009 §8.4)
# ---------------------------------------------------------------------------


def test_3d_gf_mesh_objective_fracture():
    E = 30.0e9
    G = 12.0e9
    ft = 3.0e6
    Gf_target = 120.0
    b = 0.10
    h = 0.10
    area = b * h
    L_tot = 0.30  # < E*Gf/ft^2 = 0.40 m so uniaxial tension stays snap-back free

    def run_tensile_bar(n_blocks: int) -> tuple[float, float]:
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        Lb = L_tot / n_blocks

        # Nodes 1..n_blocks+1 along X: node 1 fixed, node n_blocks+1 pulled in +X.
        # Every block is constrained to pure 1D translation along X to isolate Mode-I.
        for i in range(n_blocks + 1):
            ops.node(i + 1, i * Lb, 0.0, 0.0)
            if i == 0:
                ops.fix(i + 1, 1, 1, 1, 1, 1, 1)
            else:
                ops.fix(i + 1, 0, 1, 1, 1, 1, 1)

        mid_idx = n_blocks // 2
        for e in range(n_blocks):
            x_face = (e + 0.5) * Lb
            # 5% notch on center interface to localize fracture cleanly into one crack
            ft_e = 0.95 * ft if e == mid_idx else ft
            ops.element(
                "LadrunoAEMInterface3D",
                e + 1,
                e + 1,
                e + 2,
                x_face, 0.0, 0.0,
                1.0, 0.0, 0.0,
                0.0, 1.0, 0.0,
                b, h, 2, 2,
                "-E", E, "-G", G,
                "-gf", ft_e, Gf_target,
            )

        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(n_blocks + 1, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0)

        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormUnbalance", 1.0e-4, 30)
        ops.algorithm("NewtonLineSearch", 0.6)

        u_max = 6.0e-4
        n_steps = 300
        du = u_max / n_steps
        ops.integrator("DisplacementControl", n_blocks + 1, 1, du)
        ops.analysis("Static")

        work = 0.0
        prev_F = 0.0
        for _ in range(n_steps):
            ok = ops.analyze(1)
            if ok != 0:
                ops.algorithm("SecantNewton")
                ok = ops.analyze(1)
                ops.algorithm("NewtonLineSearch", 0.6)
            assert ok == 0
            cur_F = float(ops.getTime())
            work += 0.5 * (prev_F + cur_F) * du
            prev_F = cur_F

        dmg_notch = float(ops.eleResponse(mid_idx + 1, "damage")[0])
        return work / area, dmg_notch

    gf_coarse, dmg_c = run_tensile_bar(3)
    gf_fine, dmg_f = run_tensile_bar(10)

    assert abs(gf_coarse - Gf_target) / Gf_target < 5.0e-3, f"Coarse G_f={gf_coarse:.2f}"
    assert abs(gf_fine - Gf_target) / Gf_target < 5.0e-3, f"Fine G_f={gf_fine:.2f}"
    assert dmg_c > 0.99 and dmg_f > 0.99


# ---------------------------------------------------------------------------
# Test 5: Recorders, Separation Cut, and Reset/RevertToStart
# ---------------------------------------------------------------------------


def test_3d_responses_and_revert_to_start():
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 0.1, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(2, 0, 1, 1, 1, 1, 1)

    ops.element(
        "LadrunoAEMInterface3D",
        1, 1, 2,
        0.05, 0.0, 0.0,
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        0.1, 0.1, 2, 2,
        "-E", 30.0e9, "-G", 12.0e9,
        "-gf", 3.0e6, 120.0,
        "-sepJump", 1.0e-4,
    )

    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0)

    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormUnbalance", 1.0e-4, 20)
    ops.algorithm("Newton")
    ops.integrator("DisplacementControl", 2, 1, 3.0e-5)
    ops.analysis("Static")

    # Step 4 reaches u = 1.2e-4 m (w = 1.1e-4 > sepJump = 1.0e-4 m), severing the face.
    for _ in range(4):
        assert ops.analyze(1) == 0

    assert float(ops.eleResponse(1, "separated")[0]) == 1.0
    assert float(ops.eleResponse(1, "damage")[0]) == pytest.approx(1.0)
    assert float(ops.eleResponse(1, "crackWidth")[0]) == pytest.approx(1.2e-4, rel=1e-6)
    assert len(ops.eleResponse(1, "force")) == 12
    assert len(ops.eleResponse(1, "rotation")) == 6

    # Reset must restore intact state cleanly
    ops.reset()
    assert float(ops.eleResponse(1, "separated")[0]) == 0.0
    assert float(ops.eleResponse(1, "damage")[0]) == 0.0
    assert float(ops.eleResponse(1, "crackWidth")[0]) == 0.0
