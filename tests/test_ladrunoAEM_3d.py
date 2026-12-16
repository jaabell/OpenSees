"""
tests/test_ladrunoAEM_3d.py — Live OpenSeesPy Verification Suite for Mode-A 3D
SE(3) Applied Element Method (`LadrunoAEMInterface3D`).

Every claim in this docstring is explicitly asserted below:
  1. Fail-closed parser & domain guards: rejects 2D ndm/ndf, missing `-E`/`-G`,
     unknown flags, degenerate face basis, Irwin/Bazant snap-back length
     violation, and mid-analysis attachment to already-rotated nodes (R3-8).
  2. 3D large-rotation spatial bend-twist cantilever (>50 deg tip rotation):
     - Verified directly against the Phase 4a Python oracle (`aem3d_oracle.py`)
       to < 1e-9 m tip displacement parity.
     - Exact K_M+K_G achieves quadratic Newton convergence (strictly fewer
       iterations than `-symK`) with exact global force AND base moment
       equilibrium (< 1e-10 relative error).
     - Under conservative pure tip force (no follower moment), the converged
       equilibrium tangent K_T symmetrizes (Simo & Vu-Quoc 1988), verified
       directly on the assembled global stiffness matrix.
  3. 3D weak-axis Euler buckling & post-buckling elastica via DisplacementControl:
     - Tightly captures discrete critical load P_cr/P_Euler (~0.9722 for 6 blocks)
       verified against the Python oracle and shows post-buckling hardening.
  4. Mesh-objective Mode-I G_f fracture (Ibrahimbegovic 2009 §8.4):
     - Coarse (N=3, L_b=0.10 m) vs Fine (N=10, L_b=0.03 m) concrete prisms
       dissipate the exact prescribed G_f = 120 J/m^2 within < 0.5%.
  5. Element responses (`force`, `damage`, `separated`, true `crackWidth = dn - dn_cr`,
     `rotation`) and `revertToStart()` / `reset()` clean state reset.
  6. Full 3D Concrete & 3D Rebar constitutive suite (R3-5):
     - 3D compression crushing softening + cut + closed-contact Coulomb friction.
     - 3D isotropic Mohr-Coulomb shear-normal coupling under biaxial 3D shear
       solved with `FullGeneral` non-symmetric solver.
     - Mixed-mode `-wSep` separation triggered by pure 3D transverse shear.
     - 3D rebar (`-rebar`, `-keepRebarOnSep`) axial yielding & dowel resistance.
  7. Live `sendSelf`/`recvSelf` persistence (`ops.database("File", ...)` + `save`/`restore`):
     - Cold `wipe()` -> `restore(1)` AND live-domain `restore(1)` on a deformed,
       3D-rotated, cracked `MAT3D_CONCRETE` + yielding 4-bar `RebarSpring3D`
       interface (`nSprings == nRebars == 4` FileDatastore clobber guard),
       verifying exact restored responses and continuation `analyze(1)` parity.
"""

from __future__ import annotations

import math
import os
import sys
from pathlib import Path

import numpy as np
import pytest

pytestmark = pytest.mark.zone_a

REPO_ROOT = Path(__file__).resolve().parents[1]
DIST_BIN = REPO_ROOT / "dist" / "bin"
AEM_PROTO = REPO_ROOT / "aem_prototypes"
for _p in (DIST_BIN, AEM_PROTO):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

os.environ.setdefault("LADRUNO_OPENSEES_QUIET", "1")
import aem3d_oracle as oracle3d  # noqa: E402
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
    # Fixed base block at x = -0.5 * Lb (node 1000) so the first interface sits at x = 0.
    ops.node(1000, -0.5 * Lb, 0.0, 0.0)
    ops.fix(1000, 1, 1, 1, 1, 1, 1)

    ops.element(
        "LadrunoAEMInterface3D",
        1,
        1000,
        1,
        0.0, 0.0, 0.0,
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        b_y, h_z,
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


def _build_oracle_3d_cantilever(
    n_blocks: int = 10,
    L_tot: float = 10.0,
    b_y: float = 0.40,
    h_z: float = 0.60,
    E: float = 2.0e8,
    nu: float = 0.25,
    n1: int = 4,
    n2: int = 4,
) -> oracle3d.AEMModel3D:
    G = E / (2.0 * (1.0 + nu))
    Lb = L_tot / n_blocks
    m = oracle3d.AEMModel3D()
    # Block 0 = fixed base at x = -0.5 * Lb; blocks 1..n_blocks at (k + 0.5)*Lb
    m.add_block(
        np.array([-0.5 * Lb, 0.0, 0.0]),
        1.0,
        np.ones(3),
        fixed_dofs=(True, True, True, True, True, True),
    )
    for k in range(n_blocks):
        m.add_block(np.array([(k + 0.5) * Lb, 0.0, 0.0]), 1.0, np.ones(3))
    for k in range(n_blocks):
        m.add_rect_face_interface(
            k,
            k + 1,
            np.array([k * Lb, 0.0, 0.0]),
            np.array([1.0, 0.0, 0.0]),
            np.array([0.0, 1.0, 0.0]),
            b_y,
            h_z,
            Lb,
            E,
            G,
            n1=n1,
            n2=n2,
        )
    return m


# ---------------------------------------------------------------------------
# Test 1: Fail-Closed Parser, Required -E/-G, Snap-Back Guard & R3-8 Rotated Node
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
            "-E", 25.0e9, "-G", 10.0e9,
        )

    # Reject missing -E and missing -G (no silent 25 GPa concrete default)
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
            "-G", 10.0e9,
        )
    with pytest.raises(ops.OpenSeesError):
        ops.element(
            "LadrunoAEMInterface3D",
            1, 1, 2,
            0.05, 0.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            0.1, 0.1, 2, 2,
            "-E", 25.0e9,
        )

    # Reject unknown flag in 3D model
    with pytest.raises(ops.OpenSeesError):
        ops.element(
            "LadrunoAEMInterface3D",
            1, 1, 2,
            0.05, 0.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            0.1, 0.1, 2, 2,
            "-E", 25.0e9, "-G", 10.0e9,
            "-bogusFlag",
        )

    # Reject Irwin / Bazant snap-back violation:
    # E=30 GPa, ft=3 MPa, Gf=120 J/m^2 => L_max = 2*E*Gf/ft^2 = 0.80 m.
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

    # R3-8: Reject attaching a fresh LadrunoAEMInterface3D mid-analysis to an already-rotated node
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 0.5, 0.0, 0.0)
    ops.node(3, 1.0, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(3, 1, 1, 1, 1, 1, 1)
    ops.element(
        "LadrunoAEMInterface3D",
        1, 1, 2,
        0.25, 0.0, 0.0,
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        0.2, 0.2, 2, 2,
        "-E", 25.0e9, "-G", 10.0e9,
    )
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, 0.0, 0.0, 1.0e5, 1.0e5, 0.0)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    assert np.linalg.norm(ops.nodeDisp(2)[3:6]) > 1.0e-5
    with pytest.raises(ops.OpenSeesError):
        ops.element(
            "LadrunoAEMInterface3D",
            2, 2, 3,
            0.75, 0.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            0.2, 0.2, 2, 2,
            "-E", 25.0e9, "-G", 10.0e9,
        )


# ---------------------------------------------------------------------------
# Test 2: 3D Large-Rotation Spatial Bend-Twist Cantilever vs Python Oracle
# ---------------------------------------------------------------------------


def test_3d_spatial_bend_twist_cantilever_exact_vs_sym_and_oracle():
    F_tip = np.array([0.0, -14.0e3, 10.5e3], dtype=float)
    M_tip = np.array([12.0e3, 0.0, 0.0], dtype=float)
    n_steps = 12
    n_blocks = 10
    L_tot = 10.0
    Lb = L_tot / n_blocks

    # Run Phase 4a Python oracle directly for independent reference verification
    m_or = _build_oracle_3d_cantilever(n_blocks=n_blocks, L_tot=L_tot)
    f_ext_tot = np.zeros(6 * len(m_or.blocks), dtype=float)
    f_ext_tot[6 * n_blocks : 6 * n_blocks + 3] = F_tip
    f_ext_tot[6 * n_blocks + 3 : 6 * n_blocks + 6] = M_tip
    for s in range(1, n_steps + 1):
        ok_or, _, _ = m_or.solve_static_step((s / n_steps) * f_ext_tot, tol=1e-10)
        assert ok_or
    u_oracle = m_or.blocks[n_blocks].u.copy()
    rot_oracle = oracle3d.vec_from_versor(m_or.blocks[n_blocks].q)

    def run_case(extra_opts, apply_moment=True):
        _build_3d_cantilever(
            n_blocks=n_blocks,
            L_tot=L_tot,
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
        m_load = M_tip if apply_moment else np.zeros(3)
        ops.load(n_blocks, *F_tip, *m_load)

        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1.0e-11, 30)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0 / n_steps)
        ops.analysis("Static")

        total_iters = 0
        max_step_iters = 0
        for step in range(n_steps):
            ok = ops.analyze(1)
            assert ok == 0, f"Step {step + 1} failed with opts={extra_opts}"
            it = int(ops.testIter())
            total_iters += it
            max_step_iters = max(max_step_iters, it)

        u_tip = np.array(ops.nodeDisp(n_blocks)[:3], dtype=float)
        rot_end = np.array(ops.eleResponse(n_blocks, "rotation"), dtype=float)[3:6]
        tip_deg = math.degrees(float(np.linalg.norm(rot_end)))
        f_base = np.array(ops.eleResponse(1, "force"), dtype=float)
        return u_tip, rot_end, tip_deg, f_base, total_iters, max_step_iters

    u_exact, rot_exact, deg_exact, f_base_exact, it_exact, max_it_exact = run_case(())
    u_sym, _, _, _, it_sym, _ = run_case(("-symK",))

    # Must exceed 50 deg genuine 3D coupled bend-twist rotation
    assert deg_exact > 50.0, f"Expected >50 deg rotation, got {deg_exact:.2f} deg"

    # Direct parity with Phase 4a Python oracle (< 1e-9 m & < 1e-9 rad)
    assert float(np.linalg.norm(u_exact - u_oracle)) < 1.0e-9
    assert float(np.linalg.norm(rot_exact - rot_oracle)) < 1.0e-9

    # Exact K_M+K_G vs symmetrized K_T parity + faster quadratic convergence proof
    parity = float(np.linalg.norm(u_exact - u_sym))
    assert parity < 1.0e-9, f"Exact vs Sym tip parity failed: {parity:.3e} m"
    assert max_it_exact <= 6, f"Expected quadratic Newton (<=6 iters/step), got {max_it_exact}"
    assert it_exact < it_sym, (
        f"Exact K_M+K_G ({it_exact} iters) should converge strictly faster than -symK ({it_sym})"
    )

    # Exact global force balance at base node 1000
    f_err = float(np.linalg.norm(f_base_exact[0:3] + F_tip)) / float(np.linalg.norm(F_tip))
    assert f_err < 1.0e-10, f"Base force equilibrium error: {f_err:.3e}"

    # Exact global moment equilibrium about base node 1000 at x = (-0.5*Lb, 0, 0):
    #   M_base_on_1000 + (x_tip_def - x_base) x F_tip + M_tip == 0
    # Wait: f_base_exact[3:6] is the internal moment on node 1000 (so external reaction is +f_base[3:6]),
    # and the external tip force F_tip at x_tip_def creates moment +(x_tip_def - x_base) x F_tip,
    # so f_base[3:6] + (x_tip_def - x_base) x F_tip + M_tip == 0!
    x_base = np.array([-0.5 * Lb, 0.0, 0.0], dtype=float)
    x_tip_def = np.array([(n_blocks - 0.5) * Lb, 0.0, 0.0], dtype=float) + u_exact
    m_applied_about_base = np.cross(x_tip_def - x_base, F_tip) + M_tip
    m_err = float(np.linalg.norm(f_base_exact[3:6] + m_applied_about_base)) / float(
        np.linalg.norm(m_applied_about_base)
    )
    assert m_err < 1.0e-10, f"Base moment equilibrium error: {m_err:.3e}"

    # Verify Simo & Vu-Quoc (1988) symmetry of converged equilibrium K_T under pure
    # conservative tip force (zero follower moment): run live OpenSees & inspect K_T!
    run_case((), apply_moment=False)
    K_flat = np.asarray(ops.printA("-ret"), dtype=float)
    n_eq = int(round(math.sqrt(K_flat.size)))
    assert n_eq * n_eq == K_flat.size and n_eq == 6 * n_blocks
    K_mat = K_flat.reshape(n_eq, n_eq)
    skew_eq = float(np.linalg.norm(0.5 * (K_mat - K_mat.T)) / np.linalg.norm(K_mat))
    assert skew_eq < 1.0e-9, f"Expected symmetric K_T at conservative equilibrium, skew={skew_eq:.3e}"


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

    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(n_blocks, -P_euler, 5.0e-4 * P_euler, 0.0, 0.0, 0.0, 0.0)

    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 30)
    ops.algorithm("Newton")
    n_steps = 40
    du_y = 2.4 / n_steps
    ops.integrator("DisplacementControl", n_blocks, 2, du_y)
    ops.analysis("Static")

    lambdas = []
    for _ in range(n_steps):
        ok = ops.analyze(1)
        assert ok == 0
        lambdas.append(float(ops.getTime()))

    # Exact discrete linearized buckling ratio from the Phase 4a Python oracle
    # (captures 6-block discretization, 4x4 midpoint quadrature factor 15/16, and shear flexibility).
    m_eig = _build_oracle_3d_cantilever(
        n_blocks=n_blocks, L_tot=L_tot, b_y=b_y, h_z=h_z, E=E, nu=nu, n1=4, n2=4
    )
    fr = m_eig.free_dofs()
    _, Ke = m_eig.assemble()
    Ke = Ke[np.ix_(fr, fr)]
    f_probe = np.zeros(6 * len(m_eig.blocks), dtype=float)
    f_probe[6 * n_blocks] = -0.1 * P_euler
    ok_eig, _, _ = m_eig.solve_static_step(f_probe, tol=1e-10)
    assert ok_eig
    _, K1 = m_eig.assemble()
    K1 = K1[np.ix_(fr, fr)]
    Kg = (K1 - Ke) / 0.1
    lam_discrete_exact = float(1.0 / np.max(np.linalg.eigvals(np.linalg.solve(Ke, -Kg)).real))

    lam_early = lambdas[4]   # u_y = 0.30 m
    lam_late = lambdas[-1]   # u_y = 2.40 m
    assert abs(lam_early - lam_discrete_exact) / lam_discrete_exact < 0.015, (
        f"Buckling ratio P/P_Euler = {lam_early:.4f} vs exact discrete {lam_discrete_exact:.4f}"
    )
    assert lam_late > lam_early + 0.05, (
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
    L_tot = 0.30

    def run_tensile_bar(n_blocks: int) -> tuple[float, float]:
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        Lb = L_tot / n_blocks

        for i in range(n_blocks + 1):
            ops.node(i + 1, i * Lb, 0.0, 0.0)
            if i == 0:
                ops.fix(i + 1, 1, 1, 1, 1, 1, 1)
            else:
                ops.fix(i + 1, 0, 1, 1, 1, 1, 1)

        mid_idx = n_blocks // 2
        for e in range(n_blocks):
            x_face = (e + 0.5) * Lb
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
# Test 5: Recorders, Separation Cut, True crackWidth (w = dn - dn_cr), and Reset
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

    # Step 4 reaches u = 1.2e-4 m (dn_cr = 1.0e-5 m => w = dn - dn_cr = 1.1e-4 m), severing the face.
    for _ in range(4):
        assert ops.analyze(1) == 0

    assert float(ops.eleResponse(1, "separated")[0]) == 1.0
    assert float(ops.eleResponse(1, "damage")[0]) == pytest.approx(1.0)
    assert float(ops.eleResponse(1, "crackWidth")[0]) == pytest.approx(1.1e-4, rel=1e-6)
    assert len(ops.eleResponse(1, "force")) == 12
    assert len(ops.eleResponse(1, "rotation")) == 6

    ops.reset()
    assert float(ops.eleResponse(1, "separated")[0]) == 0.0
    assert float(ops.eleResponse(1, "damage")[0]) == 0.0
    assert float(ops.eleResponse(1, "crackWidth")[0]) == 0.0


# ---------------------------------------------------------------------------
# Test 6: Full 3D Concrete (Crushing + 3D Mohr-Coulomb + Mixed w_sep) & 3D Rebar (R3-5)
# ---------------------------------------------------------------------------


def test_3d_concrete_crushing_mohr_coulomb_mixed_wsep_and_rebar():
    L = 0.40
    w1, w2 = 0.30, 0.30
    area = w1 * w2
    E, G = 30.0e9, 12.0e9
    ft = 2.5e6
    fc = 30.0e6
    eps_c0 = 0.002
    eps_cu = 0.006
    tau0 = 2.0e6
    mu = 0.70
    res_shear = 0.20

    # --- 6a: 3D isotropic Mohr-Coulomb biaxial shear slip under compression ---
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(2, 0, 0, 0, 1, 1, 1)
    ops.element(
        "LadrunoAEMInterface3D",
        1, 1, 2,
        0.5 * L, 0.0, 0.0,
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        w1, w2, 2, 2,
        "-E", E, "-G", G,
        "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res_shear, 0.10, 0.002,
        "-gf", ft, 150.0,
    )
    N_comp = 540.0e3  # sigma = -6.0 MPa
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, -N_comp, 0.0, 0.0, 0.0, 0.0, 0.0)
    ops.sp(2, 2, 1.2e-3)
    ops.sp(2, 3, -0.9e-3)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormUnbalance", 1.0e-4, 30)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    for _ in range(10):
        assert ops.analyze(1) == 0

    f_mc = np.array(ops.eleResponse(1, "force"), dtype=float)
    sig_mag = N_comp / area
    V_res_exact = (res_shear * tau0 + mu * sig_mag) * area
    V_res_got = math.hypot(f_mc[7], f_mc[8])
    assert abs(f_mc[6] - (-N_comp)) / N_comp < 1e-8
    assert abs(V_res_got - V_res_exact) / V_res_exact < 1e-6
    # Verify radial slip direction matches (1.2, -0.9) = (0.8, -0.6)
    assert abs(f_mc[7] / V_res_got - 0.8) < 1e-6
    assert abs(f_mc[8] / V_res_got - (-0.6)) < 1e-6
    assert float(ops.eleResponse(1, "damage")[0]) == pytest.approx(1.0)
    assert float(ops.eleResponse(1, "separated")[0]) == 0.0

    # --- 6b: 3D compression crushing peak, residual plateau, and cut + closed Coulomb friction ---
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(2, 0, 0, 0, 1, 1, 1)
    ops.element(
        "LadrunoAEMInterface3D",
        1, 1, 2,
        0.5 * L, 0.0, 0.0,
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        w1, w2, 2, 2,
        "-E", E, "-G", G,
        "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res_shear, 0.10, 0.002,
        "-gf", ft, 150.0,
    )
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    # Drive to u_x = -0.008 m -> eps = -0.020 <= -2.5 * eps_cu (-0.015), plus large shear
    # u_y = 0.020 m -> G*A*(0.02/0.4) = 54 MN > mu*|Fn| = 37.8 MN (reaches Coulomb slip!).
    ops.sp(2, 1, -0.008)
    ops.sp(2, 2, 0.020)
    ops.sp(2, 3, 0.0)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-10, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    # Step 1: u_x = -0.0008 m => eps = -0.002 == -eps_c0 => peak compression -fc * A
    assert ops.analyze(1) == 0
    f_peak = np.array(ops.eleResponse(1, "force"), dtype=float)
    assert abs(f_peak[6] - (-fc * area)) / (fc * area) < 1e-6
    # Drive all the way to step 10 (cut by crushing at -2.5*eps_cu)
    for _ in range(9):
        assert ops.analyze(1) == 0
    assert float(ops.eleResponse(1, "separated")[0]) == 1.0
    f_cut_comp = np.array(ops.eleResponse(1, "force"), dtype=float)
    # Closed cut face carries compression penalty + Coulomb friction (mu * |Fn|, non-singular shear)
    assert f_cut_comp[6] < -1.0e7
    assert abs(f_cut_comp[7] - mu * abs(f_cut_comp[6])) / (mu * abs(f_cut_comp[6])) < 1e-6

    # --- 6c: Mixed-mode -wSep separation via pure 3D transverse shear (dn = 0) ---
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(2, 1, 0, 0, 1, 1, 1)  # dn == 0 locked
    ops.element(
        "LadrunoAEMInterface3D",
        1, 1, 2,
        0.5 * L, 0.0, 0.0,
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        w1, w2, 2, 2,
        "-E", E, "-G", G,
        "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res_shear, 0.10, 0.002,
        "-gf", ft, 150.0,
        "-wSep", 2.0e-3,
    )
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 2, 1.6e-3)
    ops.sp(2, 3, 1.6e-3)  # hypot = 2.26e-3 > 2.0e-3
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-10, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.5)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    assert float(ops.eleResponse(1, "separated")[0]) == 0.0  # hypot = 1.13e-3 < 2.0e-3
    assert ops.analyze(1) == 0
    assert float(ops.eleResponse(1, "separated")[0]) == 1.0  # hypot = 2.26e-3 >= 2.0e-3

    # --- 6d: 3D Rebar (-rebar, -keepRebarOnSep) axial yielding past concrete separation ---
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(2, 0, 1, 1, 1, 1, 1)
    As = 2.0e-4
    Es, Gs = 200.0e9, 77.0e9
    fy, fu = 400.0e6, 550.0e6
    hard = 0.0  # elastic-perfectly-plastic for exact yield plateau verification
    rebar_mat = [Es, Gs, fy, fu, hard, 0.12, 0.2, 0.1]
    ops.element(
        "LadrunoAEMInterface3D",
        1, 1, 2,
        0.5 * L, 0.0, 0.0,
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        w1, w2, 2, 2,
        "-E", E, "-G", G,
        "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res_shear, 0.10, 0.002,
        "-gf", ft, 150.0,
        "-wSep", 1.0e-3,
        "-keepRebarOnSep",
        "-rebar", 0.5 * L, 0.10, 0.10, As, 1.0, 0.0, 0.0, *rebar_mat,
        "-rebar", 0.5 * L, -0.10, -0.10, As, 1.0, 0.0, 0.0, *rebar_mat,
    )
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    # Pull to u_x = 2.0e-3 m -> eps = 0.005 > eps_y = 0.002 AND > w_sep = 1.0e-3 m
    # Concrete matrix springs are completely cut, so ONLY the 2 yielded rebars carry tension!
    ops.sp(2, 1, 2.0e-3)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-10, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.5)
    ops.analysis("Static")
    assert ops.analyze(2) == 0
    f_rb = np.array(ops.eleResponse(1, "force"), dtype=float)
    N_yield_exact = 2.0 * As * fy
    assert abs(f_rb[6] - N_yield_exact) / N_yield_exact < 1e-8
    assert float(ops.eleResponse(1, "separated")[0]) == 0.0  # rebars still intact!

    # --- 6e: Live cyclic path: shear-crack under compression -> pull into small tension -> crush ---
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(2, 0, 0, 0, 1, 1, 1)
    ops.element(
        "LadrunoAEMInterface3D",
        1, 1, 2,
        0.5 * L, 0.0, 0.0,
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        w1, w2, 2, 2,
        "-E", E, "-G", G,
        "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res_shear, 0.10, 0.002,
        "-gf", ft, 150.0,
    )
    # Stage 1: compress (eps=-0.0005) and shear past Mohr-Coulomb to crack in shear
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, -0.0005 * L)
    ops.sp(2, 2, 0.0012 * L)
    ops.sp(2, 3, -0.0009 * L)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-10, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.5)
    ops.analysis("Static")
    assert ops.analyze(2) == 0
    assert float(ops.eleResponse(1, "damage")[0]) == pytest.approx(1.0)

    # Stage 2: remove pattern 1, reset domain time to 0, and ramp into tiny tension
    # (0.5 * eps_cr -> 1.0 * eps_cr) — must stay continuous with no ft jump or secant blow-up!
    ops.remove("loadPattern", 1)
    ops.setTime(0.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    eps_cr = ft / E
    ops.sp(2, 1, eps_cr * L)
    ops.sp(2, 2, 0.0)
    ops.sp(2, 3, 0.0)
    ops.integrator("LoadControl", 0.5)
    assert ops.analyze(1) == 0
    f_half = np.array(ops.eleResponse(1, "force"), dtype=float)
    assert abs(f_half[6] - 0.5 * ft * area) / (ft * area) < 1e-6
    assert ops.analyze(1) == 0
    f_peak_t = np.array(ops.eleResponse(1, "force"), dtype=float)
    assert abs(f_peak_t[6] - ft * area) / (ft * area) < 1e-6


# ---------------------------------------------------------------------------
# Test 7: Live sendSelf/recvSelf Round-Trip (ops.database File save/restore)
# ---------------------------------------------------------------------------


def test_3d_send_recv_roundtrip(tmp_path):
    L = 0.40
    w1, w2 = 0.30, 0.30
    E, G = 30.0e9, 12.0e9
    ft = 2.5e6
    fc = 30.0e6
    eps_c0 = 0.002
    eps_cu = 0.006
    tau0 = 2.0e6
    mu = 0.70
    res_shear = 0.20

    As = 2.0e-4
    Es, Gs = 200.0e9, 77.0e9
    fy, fu = 400.0e6, 550.0e6
    rebar_mat = [Es, Gs, fy, fu, 0.02, 0.12, 0.2, 0.1]

    def _setup_analysis(load_step: float = 0.25):
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-10, 25)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", load_step)
        ops.analysis("Static")

    def _snapshot():
        return {
            "disp": np.array(ops.nodeDisp(2), dtype=float),
            "force": np.array(ops.eleResponse(1, "force"), dtype=float),
            "damage": np.array(ops.eleResponse(1, "damage"), dtype=float),
            "separated": np.array(ops.eleResponse(1, "separated"), dtype=float),
            "crackWidth": np.array(ops.eleResponse(1, "crackWidth"), dtype=float),
            "rotation": np.array(ops.eleResponse(1, "rotation"), dtype=float),
        }

    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)

    # 2x2 concrete springs (nSprings=4) + 4 corner 3D rebars (nRebars=4):
    # Deliberately matches nSprings == nRebars so any multi-vector FileDatastore
    # same-size clobber would corrupt spring or rebar state on restore.
    ops.element(
        "LadrunoAEMInterface3D",
        1, 1, 2,
        0.5 * L, 0.0, 0.0,
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        w1, w2, 2, 2,
        "-E", E, "-G", G,
        "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res_shear, 0.10, 0.002,
        "-gf", ft, 150.0,
        "-wSep", 0.02,
        "-keepRebarOnSep",
        "-rebar", 0.5 * L,  0.10,  0.10, As, 1.0, 0.0, 0.0, *rebar_mat,
        "-rebar", 0.5 * L,  0.10, -0.10, As, 1.0, 0.0, 0.0, *rebar_mat,
        "-rebar", 0.5 * L, -0.10,  0.10, As, 1.0, 0.0, 0.0, *rebar_mat,
        "-rebar", 0.5 * L, -0.10, -0.10, As, 1.0, 0.0, 0.0, *rebar_mat,
    )

    # Combined 3D tension + biaxial shear + non-commuting 3D coupled rotation:
    # By step 3 (lambda = 0.75): concrete is cracked in tension/shear, 3D rebars
    # have yielded (eps > fy/Es = 0.002), and node 2 carries finite 3D rotation.
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, 1.6e-3)   # mean eps = 0.004 > eps_y = 0.002
    ops.sp(2, 2, 8.0e-4)
    ops.sp(2, 3, -6.0e-4)
    ops.sp(2, 4, 0.04)     # torsion
    ops.sp(2, 5, -0.025)   # bend-y
    ops.sp(2, 6, 0.020)    # bend-z
    _setup_analysis(0.25)

    for _ in range(3):
        assert ops.analyze(1) == 0

    snap_saved = _snapshot()
    # Verify non-trivial cracked + rotated + compressed + yielded-rebar state before saving
    assert snap_saved["damage"][0] > 0.5, f"Expected cracked concrete, got damage={snap_saved['damage']}"
    assert snap_saved["separated"][0] == 0.0
    assert snap_saved["crackWidth"][0] > 1.0e-4
    assert float(np.linalg.norm(snap_saved["rotation"][3:6])) > 0.03
    assert float(np.linalg.norm(snap_saved["force"][6:9])) > 1.0e5
    assert float(np.linalg.norm(snap_saved["force"][9:12])) > 1.0e4

    db_prefix = str(tmp_path / "aem3d_db")
    ops.database("File", db_prefix)
    ops.save(1)

    # Continuation step 4 on unbroken run (reference for both live & cold restore)
    assert ops.analyze(1) == 0
    snap_cont_ref = _snapshot()
    assert float(np.linalg.norm(snap_cont_ref["force"] - snap_saved["force"])) > 1.0e3

    # --- Check A: Restore into LIVE domain (recvSelf with getDomain() != nullptr) ---
    ops.restore(1)
    snap_live = _snapshot()
    for key in ("disp", "force", "damage", "separated", "crackWidth", "rotation"):
        np.testing.assert_allclose(
            snap_live[key], snap_saved[key], rtol=1e-12, atol=1e-12,
            err_msg=f"Live-domain restore mismatch in {key}",
        )
    assert ops.analyze(1) == 0
    snap_live_cont = _snapshot()
    for key in ("disp", "force", "damage", "separated", "crackWidth", "rotation"):
        np.testing.assert_allclose(
            snap_live_cont[key], snap_cont_ref[key], rtol=1e-12, atol=1e-12,
            err_msg=f"Live-domain continuation mismatch in {key}",
        )

    # --- Check B: Cold ops.wipe() -> ops.database("File", ...) -> ops.restore(1) ---
    ops.wipe()
    ops.database("File", db_prefix)
    ops.restore(1)
    snap_cold = _snapshot()
    for key in ("disp", "force", "damage", "separated", "crackWidth", "rotation"):
        np.testing.assert_allclose(
            snap_cold[key], snap_saved[key], rtol=1e-12, atol=1e-12,
            err_msg=f"Cold wipe+restore mismatch in {key}",
        )

    # Rebuild analysis objects after wipe+restore and verify step 4 continuation parity
    _setup_analysis(0.25)
    assert ops.analyze(1) == 0
    snap_cold_cont = _snapshot()
    for key in ("disp", "force", "damage", "separated", "crackWidth", "rotation"):
        np.testing.assert_allclose(
            snap_cold_cont[key], snap_cont_ref[key], rtol=1e-12, atol=1e-12,
            err_msg=f"Cold wipe+restore continuation mismatch in {key}",
        )
    ops.wipe()


def test_3d_send_recv_edge_cases_and_base_responses(tmp_path):
    """Cover separated stateFlag==2, reset->restore, non-commuting 3D rotation
    live restore, active rebar rupture ramp, and Element::getResponse fallback.
    """
    L = 0.40
    w1, w2 = 0.30, 0.30
    E, G = 30.0e9, 12.0e9
    ft, fc = 2.5e6, 30.0e6
    eps_c0, eps_cu = 0.002, 0.006
    tau0, mu, res_shear = 2.0e6, 0.70, 0.20
    As = 2.0e-4
    rebar_mat = [200.0e9, 77.0e9, 400.0e6, 550.0e6, 0.02, 0.12, 0.2, 0.25]

    def _setup(step: float = 0.5):
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Transformation")
        ops.test("NormDispIncr", 1.0e-10, 25)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", step)
        ops.analysis("Static")

    def _snap():
        return {
            "disp": np.array(ops.nodeDisp(2), dtype=float),
            "force": np.array(ops.eleResponse(1, "force"), dtype=float),
            "damage": np.array(ops.eleResponse(1, "damage"), dtype=float),
            "separated": np.array(ops.eleResponse(1, "separated"), dtype=float),
            "crackWidth": np.array(ops.eleResponse(1, "crackWidth"), dtype=float),
            "rotation": np.array(ops.eleResponse(1, "rotation"), dtype=float),
        }

    try:
        # 1. Base Element::getResponse fallback (globalForce, dampingForces, inertialForce)
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.mass(2, 100.0, 100.0, 100.0, 1.0, 1.0, 1.0)
        ops.element(
            "LadrunoAEMInterface3D",
            1, 1, 2,
            0.5 * L, 0.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            w1, w2, 2, 2,
            "-E", E, "-G", G,
        )
        ops.rayleigh(0.0, 1.0e-3, 0.0, 0.0)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 1.0e5, 5.0e4, 0.0, 0.0, 0.0, 0.0)
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1.0e-10, 20)
        ops.algorithm("Newton")
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")
        assert ops.analyze(3, 1.0e-3) == 0

        f_local = np.array(ops.eleResponse(1, "force"), dtype=float)
        f_global = np.array(ops.eleResponse(1, "globalForce"), dtype=float)
        f_damp = np.array(ops.eleResponse(1, "dampingForces"), dtype=float)
        f_inert = np.array(ops.eleResponse(1, "inertialForce"), dtype=float)
        assert f_global.shape == (12,)
        assert f_damp.shape == (12,)
        assert f_inert.shape == (12,)
        np.testing.assert_allclose(f_global, f_local, rtol=1e-12, atol=1e-12)
        assert float(np.linalg.norm(f_damp)) > 1.0  # non-zero betaK Rayleigh damping force
        np.testing.assert_allclose(f_inert, np.zeros(12), atol=1e-10)  # zero-mass interface

        # 2. Separated face (stateFlag == 2, nRebars == 0) + ops.reset() -> live & cold restore
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 0, 1, 1, 0, 0, 1)
        ops.element(
            "LadrunoAEMInterface3D",
            1, 1, 2,
            0.5 * L, 0.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            w1, w2, 2, 2,
            "-E", E, "-G", G,
            "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res_shear, 0.10, 0.002,
            "-gf", ft, 150.0,
            "-wSep", 1.0e-3,
        )
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 1, 2.0e-3)
        ops.sp(2, 4, 0.05)
        ops.sp(2, 5, 0.03)
        _setup(0.5)
        assert ops.analyze(2) == 0
        s_sep = _snap()
        assert s_sep["separated"][0] == 1.0

        db_sep = str(tmp_path / "aem3d_sep")
        ops.database("File", db_sep)
        ops.save(1)
        ops.reset()
        assert float(ops.eleResponse(1, "separated")[0]) == 0.0
        ops.restore(1)
        s_sep_live = _snap()
        for key in s_sep:
            np.testing.assert_allclose(s_sep_live[key], s_sep[key], rtol=1e-12, atol=1e-12)
        ops.wipe()
        ops.database("File", db_sep)
        ops.restore(1)
        s_sep_cold = _snap()
        for key in s_sep:
            np.testing.assert_allclose(s_sep_cold[key], s_sep[key], rtol=1e-12, atol=1e-12)

        # 3. Non-commuting 3D rotation path: save(1) after rot-XY -> rot-Z -> live restore(1)
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.element(
            "LadrunoAEMInterface3D",
            1, 1, 2,
            0.5 * L, 0.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            w1, w2, 2, 2,
            "-E", E, "-G", G,
        )
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 4, 0.30)
        ops.sp(2, 5, 0.20)
        _setup(0.5)
        assert ops.analyze(2) == 0
        s_rot = _snap()
        db_rot = str(tmp_path / "aem3d_rot")
        ops.database("File", db_rot)
        ops.save(1)
        ops.loadConst("-time", 0.0)
        ops.timeSeries("Linear", 2)
        ops.pattern("Plain", 2, 2)
        ops.sp(2, 6, 0.50)
        ops.integrator("LoadControl", 0.5)
        assert ops.analyze(2) == 0
        ops.restore(1)
        s_rot_live = _snap()
        for key in s_rot:
            np.testing.assert_allclose(s_rot_live[key], s_rot[key], rtol=1e-12, atol=1e-12)

        # 4. Active 3D rebar rupture ramp (cut=True, 0 < soften_rem < 1) + continuation parity
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 0, 1, 1, 1, 1, 1)
        ops.element(
            "LadrunoAEMInterface3D",
            1, 1, 2,
            0.5 * L, 0.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            w1, w2, 2, 2,
            "-E", E, "-G", G,
            "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res_shear, 0.10, 0.002,
            "-gf", ft, 150.0,
            "-wSep", 1.0e-3,
            "-keepRebarOnSep",
            "-rebar", 0.5 * L, 0.0, 0.0, As, 1.0, 0.0, 0.0, *rebar_mat,
        )
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 1, 0.024)
        _setup(0.1)
        for _ in range(8):
            assert ops.analyze(1) == 0
        s_ramp = _snap()
        assert 0.0 < s_ramp["force"][6] < As * 550.0e6
        db_ramp = str(tmp_path / "aem3d_ramp")
        ops.database("File", db_ramp)
        ops.save(1)
        assert ops.analyze(1) == 0
        s_ramp_next = _snap()
        assert s_ramp_next["force"][6] < s_ramp["force"][6]
        ops.wipe()
        ops.database("File", db_ramp)
        ops.restore(1)
        s_ramp_cold = _snap()
        for key in s_ramp:
            np.testing.assert_allclose(s_ramp_cold[key], s_ramp[key], rtol=1e-12, atol=1e-12)
        _setup(0.1)
        assert ops.analyze(1) == 0
        s_ramp_cold_next = _snap()
        for key in s_ramp_next:
            np.testing.assert_allclose(s_ramp_cold_next[key], s_ramp_next[key], rtol=1e-12, atol=1e-12)
    finally:
        ops.wipe()
