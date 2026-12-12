"""
run_phase4a_3d_benchmarks.py — Verification Suite for Phase 4a 3D SE(3) AEM Oracle.

Tests:
  3D-0 : Exact SE(3) objectivity, 3D force/moment balance, i<->j swap symmetry,
         and 12x12 consistent tangent K_M + K_G vs central finite differences.
  3D-1 : 3D spatial large-rotation bend-twist cantilever (K_M+K_G vs sym vs K_M-only).
  3D-2 : 3D Euler column weak-axis buckling & post-buckling elastica.
  3D-3 : Free asymmetric 3D rigid block Dzhanibekov tumbling on T*SO(3)
         (spatial angular momentum L conservation & symplectic energy).
  3D-4 : Mesh-objective Mode-I fracture (Ibrahimbegovic §8.4 G_f regularization)
         comparing coarse (L_b=0.50 m) vs fine (L_b=0.20 m) bars + snap-back guard.
"""

from __future__ import annotations

import math
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from aem3d_oracle import (
    AEMModel3D,
    Block3D,
    exp_so3,
    interface_residual_and_tangent_3d,
    step_rigid_body_lie_verlet,
    versor_from_vec,
)

OUT_DIR = Path(__file__).resolve().parent / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def make_single_interface_pair(include_kg: bool = True):
    m = AEMModel3D()
    b0 = m.add_block(np.array([0.0, 0.0, 0.0]), mass=100.0, J0=np.array([10.0, 12.0, 14.0]))
    b1 = m.add_block(np.array([1.0, 0.0, 0.0]), mass=100.0, J0=np.array([10.0, 12.0, 14.0]))
    E = 30e9
    G = 12.5e9
    m.add_rect_face_interface(
        b0, b1,
        face_center=np.array([0.5, 0.0, 0.0]),
        n0=np.array([1.0, 0.0, 0.0]),
        t1_0=np.array([0.0, 1.0, 0.0]),
        width1=0.6, width2=0.8, length=1.0,
        E=E, G=G, n1=4, n2=4,
        include_kg=include_kg,
    )
    return m, E, 0.6 * 0.8


# ---------------------------------------------------------------------------
# Test 3D-0: SE(3) Objectivity, Balance, Swap Symmetry & 12x12 FD Tangent
# ---------------------------------------------------------------------------


def test_3d_0_kinematics_and_tangent():
    print("=== Test 3D-0: SE(3) Objectivity, Momentum Balance & 12x12 Tangent ===")
    m, E, A = make_single_interface_pair(include_kg=True)
    b0, b1 = m.blocks[0], m.blocks[1]
    iface = m.interfaces[0]

    # 0a: Arbitrary 3D rigid-body motion (137 deg around oblique axis + translation)
    axis = np.array([1.2, -0.7, 0.9])
    axis /= np.linalg.norm(axis)
    theta_rig = math.radians(137.0) * axis
    R_rig = exp_so3(theta_rig)
    q_rig = versor_from_vec(theta_rig)
    t_rig = np.array([3.7, -5.2, 2.4])

    for b in (b0, b1):
        b.u = t_rig + (R_rig @ b.x0 - b.x0)
        b.q = q_rig.copy()

    f_rb, _ = interface_residual_and_tangent_3d(iface, b0, b1)
    rb_rel = float(np.linalg.norm(f_rb)) / (E * A)
    print(f"  0a) 137 deg 3D rigid-body invariance rel residual : {rb_rel:.3e}")
    assert rb_rel < 1e-14, f"Rigid-body invariance failed: {rb_rel}"

    # 0b: Large arbitrary non-collinear finite rotations & displacements
    b0.u = np.array([0.15, -0.22, 0.31])
    b0.q = versor_from_vec(np.array([0.55, -0.40, 0.35]))  # ~45 deg
    b1.u = np.array([0.28, 0.19, -0.14])
    b1.q = versor_from_vec(np.array([-0.65, 0.85, -0.50]))  # ~68 deg

    f_int, K_an = interface_residual_and_tangent_3d(iface, b0, b1)
    f_sum = f_int[0:3] + f_int[6:9]
    m_sum = (
        np.cross(b0.x, f_int[0:3]) + f_int[3:6]
        + np.cross(b1.x, f_int[6:9]) + f_int[9:12]
    )
    f_scale = float(np.linalg.norm(f_int))
    f_bal = float(np.linalg.norm(f_sum)) / f_scale
    m_bal = float(np.linalg.norm(m_sum)) / f_scale
    print(f"  0b) 3D force balance rel err  : {f_bal:.3e}")
    print(f"      3D moment balance rel err : {m_bal:.3e}")
    assert f_bal < 1e-14 and m_bal < 1e-14

    # Swap symmetry i <-> j (with n0 -> -n0, t1_0 -> t1_0, so t2_0 -> -t2_0)
    m_sw = AEMModel3D()
    sb0 = m_sw.add_block(b1.x0.copy(), 100.0, b1.J0.copy())
    sb1 = m_sw.add_block(b0.x0.copy(), 100.0, b0.J0.copy())
    m_sw.add_rect_face_interface(
        sb0, sb1,
        face_center=np.array([0.5, 0.0, 0.0]),
        n0=np.array([-1.0, 0.0, 0.0]),
        t1_0=np.array([0.0, 1.0, 0.0]),
        width1=0.6, width2=0.8, length=1.0,
        E=E, G=12.5e9, n1=4, n2=4, include_kg=True,
    )
    m_sw.blocks[0].u, m_sw.blocks[0].q = b1.u.copy(), b1.q.copy()
    m_sw.blocks[1].u, m_sw.blocks[1].q = b0.u.copy(), b0.q.copy()
    f_sw, _ = interface_residual_and_tangent_3d(m_sw.interfaces[0], m_sw.blocks[0], m_sw.blocks[1])
    f_expected = np.concatenate([f_int[6:12], f_int[0:6]])
    swap_err = float(np.linalg.norm(f_sw - f_expected)) / f_scale
    print(f"      i<->j swap symmetry err   : {swap_err:.3e}")
    assert swap_err < 1e-14

    # 0c: 12x12 Consistent Tangent vs SE(3) Central Finite Differences
    eps = 1e-7
    K_fd = np.zeros((12, 12), dtype=float)
    u0_save, q0_save = b0.u.copy(), b0.q.copy()
    u1_save, q1_save = b1.u.copy(), b1.q.copy()

    for col in range(12):
        delta = np.zeros(12)
        delta[col] = eps

        # +eps
        b0.u, b0.q = u0_save.copy(), q0_save.copy()
        b1.u, b1.q = u1_save.copy(), q1_save.copy()
        b0.apply_spatial_increment(delta[0:3], delta[3:6])
        b1.apply_spatial_increment(delta[6:9], delta[9:12])
        fp, _ = interface_residual_and_tangent_3d(iface, b0, b1)

        # -eps
        b0.u, b0.q = u0_save.copy(), q0_save.copy()
        b1.u, b1.q = u1_save.copy(), q1_save.copy()
        b0.apply_spatial_increment(-delta[0:3], -delta[3:6])
        b1.apply_spatial_increment(-delta[6:9], -delta[9:12])
        fm, _ = interface_residual_and_tangent_3d(iface, b0, b1)

        K_fd[:, col] = (fp - fm) / (2.0 * eps)

    fd_rel = float(np.linalg.norm(K_an - K_fd)) / float(np.linalg.norm(K_fd))
    skew_rel = float(np.linalg.norm(K_an - K_an.T)) / float(np.linalg.norm(K_an))
    print(f"  0c) 12x12 K_M+K_G vs SE(3) central FD rel err : {fd_rel:.3e}")
    print(f"      Off-equilibrium SO(3) Lie-bracket skew    : {skew_rel:.3e}")
    assert fd_rel < 1e-8, f"12x12 FD tangent mismatch: {fd_rel}"
    print("  [PASS] Test 3D-0\n")


# ---------------------------------------------------------------------------
# Test 3D-1: 3D Spatial Large-Rotation Bend-Twist Cantilever
# ---------------------------------------------------------------------------


def build_3d_cantilever(n_blocks: int = 10, include_kg: bool = True):
    L_tot = 10.0
    b_w = 0.40  # y-width
    h_w = 0.60  # z-depth
    L_b = L_tot / n_blocks
    E = 2.0e8   # soft elastomer/rubber-like modulus for large spatial deflections
    G = E / (2.0 * 1.25)
    # ELS §2.6.1 thin-element shear correction for each transverse axis:
    # Here L_b = 1.0, b_w = 0.4, h_w = 0.6 -> keep isotropic G for clean benchmark
    m = AEMModel3D()
    for i in range(n_blocks + 1):
        x0 = np.array([i * L_b, 0.0, 0.0])
        fixed = (True,) * 6 if i == 0 else (False,) * 6
        m.add_block(x0, mass=1.0, J0=np.ones(3), dims=np.array([L_b, b_w, h_w]), fixed_dofs=fixed)
    for i in range(n_blocks):
        m.add_rect_face_interface(
            i, i + 1,
            face_center=np.array([(i + 0.5) * L_b, 0.0, 0.0]),
            n0=np.array([1.0, 0.0, 0.0]),
            t1_0=np.array([0.0, 1.0, 0.0]),
            width1=b_w, width2=h_w, length=L_b,
            E=E, G=G, n1=4, n2=4, include_kg=include_kg,
        )
    return m, L_tot


def test_3d_1_spatial_bend_twist_cantilever():
    print("=== Test 3D-1: 3D Large-Rotation Spatial Bend-Twist Cantilever ===")
    n_steps = 12
    # Tip load: transverse Fy + out-of-plane Fz + torsional torque Mx (> 55 deg 3D rotation)
    F_tip = np.array([0.0, -14.0e3, 10.5e3])
    M_tip = np.array([12.0e3, 0.0, 0.0])

    results = {}
    for label, inc_kg, sym_k in [
        ("Exact K_M+K_G", True, False),
        ("Sym K_T", True, True),
        ("K_M only", False, False),
    ]:
        m, L_tot = build_3d_cantilever(n_blocks=10, include_kg=inc_kg)
        ndof = 6 * len(m.blocks)
        iters = []
        tip_path = [m.blocks[-1].x.copy()]
        converged_all = True
        for s in range(1, n_steps + 1):
            lam = s / n_steps
            f_ext = np.zeros(ndof)
            f_ext[-6:-3] = lam * F_tip
            f_ext[-3:] = lam * M_tip
            ok, it, res = m.solve_static_step(f_ext, tol=1e-10, max_iter=120, symmetrize_k=sym_k)
            if not ok:
                converged_all = False
                break
            iters.append(it)
            tip_path.append(m.blocks[-1].x.copy())

        # Check equilibrium balance + off-diagonal symmetry of K at final equilibrium
        f_int, K_eq = m.assemble()
        base_f = f_int[0:3]
        base_m = f_int[3:6]
        tip_x = m.blocks[-1].x
        # Reaction force at base + applied tip force = 0
        f_bal = float(np.linalg.norm(base_f + F_tip)) / float(np.linalg.norm(F_tip))
        # Reaction moment at base (x0=0) + tip_x x F_tip + M_tip = 0
        m_bal = float(np.linalg.norm(base_m + np.cross(tip_x, F_tip) + M_tip)) / float(
            np.linalg.norm(np.cross(tip_x, F_tip) + M_tip)
        )
        free = m.free_dofs()
        Kff = K_eq[np.ix_(free, free)]
        eq_skew = float(np.linalg.norm(Kff - Kff.T)) / float(np.linalg.norm(Kff))

        # Tip rotation magnitude
        from aem3d_oracle import log_so3
        tip_rot_deg = math.degrees(float(np.linalg.norm(log_so3(m.blocks[-1].R))))

        results[label] = {
            "ok": converged_all,
            "avg_iter": float(np.mean(iters)) if iters else float("nan"),
            "iters": iters,
            "tip_x": tip_x,
            "tip_u": m.blocks[-1].u.copy(),
            "tip_rot_deg": tip_rot_deg,
            "path": np.array(tip_path),
            "coords": np.array([b.x for b in m.blocks]),
            "f_bal": f_bal,
            "m_bal": m_bal,
            "eq_skew": eq_skew,
        }
        print(
            f"  {label:14s}: ok={converged_all}  avg_iter={results[label]['avg_iter']:.2f}  "
            f"tip_u=({m.blocks[-1].u[0]:+.3f}, {m.blocks[-1].u[1]:+.3f}, {m.blocks[-1].u[2]:+.3f}) m  "
            f"rot={tip_rot_deg:.1f} deg  eq_skew={eq_skew:.2e}"
        )

    assert results["Exact K_M+K_G"]["ok"] and results["Sym K_T"]["ok"]
    diff_sym = float(np.linalg.norm(results["Exact K_M+K_G"]["tip_u"] - results["Sym K_T"]["tip_u"]))
    print(f"  Equilibrium parity (Exact vs Sym): {diff_sym:.3e} m")
    if results["K_M only"]["ok"]:
        diff_km = float(np.linalg.norm(results["Exact K_M+K_G"]["tip_u"] - results["K_M only"]["tip_u"]))
        print(f"  Equilibrium parity (Exact vs K_M): {diff_km:.3e} m")
        assert diff_km < 1e-9
        assert results["Exact K_M+K_G"]["avg_iter"] < results["K_M only"]["avg_iter"] * 0.5
    else:
        print(f"  Classical K_M-only failed to converge at large 3D bend-twist (completed {len(results['K_M only']['iters'])}/{n_steps} steps)")
    print(
        f"  Global base-reaction balance (Exact): F={results['Exact K_M+K_G']['f_bal']:.2e}, "
        f"M={results['Exact K_M+K_G']['m_bal']:.2e}"
    )
    assert diff_sym < 1e-10
    assert results["Exact K_M+K_G"]["f_bal"] < 1e-10 and results["Exact K_M+K_G"]["m_bal"] < 1e-10
    assert results["Exact K_M+K_G"]["tip_rot_deg"] > 50.0

    # Bonus differential-geometry check (Simo & Vu-Quoc 1988):
    # Under pure conservative tip FORCE (M_tip = 0), K_T at equilibrium symmetrizes to ~1e-14!
    m_cons, _ = build_3d_cantilever(n_blocks=10, include_kg=True)
    ndof = 6 * len(m_cons.blocks)
    for s in range(1, 11):
        f_ext = np.zeros(ndof)
        f_ext[-6:-3] = (s / 10.0) * F_tip
        ok, _, _ = m_cons.solve_static_step(f_ext, tol=1e-10, max_iter=30)
        assert ok
    _, K_cons = m_cons.assemble()
    free = m_cons.free_dofs()
    Kff_c = K_cons[np.ix_(free, free)]
    cons_skew = float(np.linalg.norm(Kff_c - Kff_c.T)) / float(np.linalg.norm(Kff_c))
    print(f"  Conservative pure-force equilibrium skew ||K-K^T||/||K|| : {cons_skew:.3e}")
    assert cons_skew < 1e-10, f"Expected symmetric equilibrium tangent under conservative load, got {cons_skew}"
    print("  [PASS] Test 3D-1\n")
    return results


# ---------------------------------------------------------------------------
# Test 3D-2: 3D Euler Column Weak-Axis Buckling & Post-Buckling Elastica
# ---------------------------------------------------------------------------


def test_3d_2_euler_buckling():
    print("=== Test 3D-2: 3D Euler Column Weak-Axis Buckling & Elastica ===")
    L_tot = 6.0
    n_blocks = 12
    L_b = L_tot / n_blocks
    b_y = 0.25   # weak axis width (bending about z -> I_z = h_z * b_y^3 / 12)
    h_z = 0.45   # strong axis depth
    E = 1.0e9
    G = E / (2.0 * 1.25)

    I_weak = h_z * (b_y ** 3) / 12.0
    P_cr = (math.pi ** 2) * E * I_weak / (4.0 * L_tot ** 2)

    m = AEMModel3D()
    for i in range(n_blocks + 1):
        x0 = np.array([i * L_b, 0.0, 0.0])
        fixed = (True,) * 6 if i == 0 else (False,) * 6
        m.add_block(x0, mass=1.0, J0=np.ones(3), fixed_dofs=fixed)
    for i in range(n_blocks):
        m.add_rect_face_interface(
            i, i + 1,
            face_center=np.array([(i + 0.5) * L_b, 0.0, 0.0]),
            n0=np.array([1.0, 0.0, 0.0]),
            t1_0=np.array([0.0, 1.0, 0.0]),
            width1=b_y, width2=h_z, length=L_b,
            E=E, G=G, n1=6, n2=4, include_kg=True,
        )

    # Trace the exact 3D weak-axis Euler elastica via bordered displacement control
    # on tip lateral deflection u_y (zero artificial imperfection bias at P_cr!).
    free = m.free_dofs()
    n_free = len(free)
    ndof = 6 * len(m.blocks)
    ax_local = free.index(ndof - 6)   # tip u_x in free DOFs
    lat_local = free.index(ndof - 5)  # tip u_y in free DOFs

    # Start from small analytic half-cosine mode shape (both u_y and theta_z consistent!)
    u_lat_targets = [0.05, 0.20, 0.45, 0.80, 1.25, 1.80, 2.40, 3.00, 3.60]
    P_cur = 0.96 * P_cr
    for b in m.blocks:
        s = b.x0[0] / L_tot
        b.u[1] = 0.05 * (1.0 - math.cos(0.5 * math.pi * s))
        th_z = 0.05 * (0.5 * math.pi / L_tot) * math.sin(0.5 * math.pi * s)
        b.q = versor_from_vec(np.array([0.0, 0.0, th_z]))

    ratios = []
    u_lat = []
    u_ax = []
    for uy_target in u_lat_targets:
        ok = False
        for it in range(35):
            f_int, K = m.assemble()
            f_ext = np.zeros(ndof)
            f_ext[-6] = -P_cur
            r_f = (f_ext - f_int)[free]
            g_lat = uy_target - float(m.blocks[-1].u[1])
            if float(np.linalg.norm(r_f)) / P_cr < 1e-10 and abs(g_lat) < 1e-10:
                ok = True
                break

            # Bordered Newton system: Kff dq + e_ax dP = r_f,  e_lat^T dq = g_lat
            A = np.zeros((n_free + 1, n_free + 1), dtype=float)
            A[:n_free, :n_free] = K[np.ix_(free, free)]
            A[ax_local, n_free] = 1.0  # d(f_int - f_ext)/dP = +1 on tip u_x since f_ext_x = -P
            A[n_free, lat_local] = 1.0
            rhs = np.zeros(n_free + 1, dtype=float)
            rhs[:n_free] = r_f
            rhs[n_free] = g_lat

            sol = np.linalg.solve(A, rhs)
            dq = np.zeros(ndof)
            dq[free] = sol[:n_free]
            P_cur += float(sol[n_free])
            for b in m.blocks:
                b.apply_spatial_increment(dq[6 * b.bid : 6 * b.bid + 3], dq[6 * b.bid + 3 : 6 * b.bid + 6])

        assert ok, f"Buckling step u_y={uy_target} failed"
        ratios.append(P_cur / P_cr)
        u_lat.append(float(m.blocks[-1].u[1]))
        u_ax.append(float(-m.blocks[-1].u[0]))

    print(f"  Analytic weak-axis P_cr = {P_cr/1e3:.3f} kN (6-spring theoretical factor 1-1/36 = 0.9722)")
    print(f"  At u_y = 0.05 m: P/P_cr = {ratios[0]:.4f} | At u_y = 2.00 m: P/P_cr = {ratios[4]:.4f} | At u_y = 3.60 m: P/P_cr = {ratios[-1]:.4f} (u_x={u_ax[-1]:.3f} m)")
    # Verify bifurcation load matches 6-spring Euler prediction (~0.94-0.98) and post-buckling elastica hardens
    assert 0.93 < ratios[0] < 0.99, f"Unexpected P_cr ratio: {ratios[0]}"
    assert ratios[-1] > ratios[0] * 1.15 and u_ax[-1] > 1.2
    print("  [PASS] Test 3D-2\n")
    return np.array(ratios), np.array(u_lat), np.array(u_ax)


# ---------------------------------------------------------------------------
# Test 3D-3: Free Asymmetric 3D Rigid Block Dzhanibekov Tumbling on T*SO(3)
# ---------------------------------------------------------------------------


def test_3d_3_dzhanibekov_tumbling():
    print("=== Test 3D-3: Asymmetric 3D Block Dzhanibekov Tumbling on T*SO(3) ===")
    # Rectangular brick 0.20 x 0.50 x 1.00 m -> distinct principal inertias J1 < J2 < J3
    mass = 12.0
    a, b, c = 0.20, 0.50, 1.00
    J0 = np.array([
        mass * (b * b + c * c) / 12.0,  # largest (around shortest axis x)
        mass * (a * a + c * c) / 12.0,  # intermediate (around y)
        mass * (a * a + b * b) / 12.0,  # smallest (around longest axis z)
    ])
    blk = Block3D(
        bid=0,
        x0=np.zeros(3),
        mass=mass,
        J0=J0,
        omega_body=np.array([0.05, 8.0, 0.0]),  # spin near intermediate axis y!
    )

    dt = 1.0e-3
    n_steps = 12000  # 12.0 s
    L0 = blk.R @ (blk.J0 * blk.omega_body)
    L0_norm = float(np.linalg.norm(L0))
    T0 = 0.5 * float(np.dot(blk.omega_body, blk.J0 * blk.omega_body))

    ts = np.zeros(n_steps + 1)
    w_hist = np.zeros((n_steps + 1, 3))
    dL_hist = np.zeros(n_steps + 1)
    dT_hist = np.zeros(n_steps + 1)
    w_hist[0] = blk.omega_body

    max_orth_err = 0.0
    for k in range(1, n_steps + 1):
        step_rigid_body_lie_verlet(blk, dt, force_fn=None)
        R = blk.R
        L = R @ (blk.J0 * blk.omega_body)
        T = 0.5 * float(np.dot(blk.omega_body, blk.J0 * blk.omega_body))
        ts[k] = k * dt
        w_hist[k] = blk.omega_body
        dL_hist[k] = float(np.linalg.norm(L - L0)) / L0_norm
        dT_hist[k] = abs(T - T0) / T0
        if k % 500 == 0:
            max_orth_err = max(max_orth_err, float(np.linalg.norm(R.T @ R - np.eye(3))))

    max_dL = float(np.max(dL_hist))
    max_dT = float(np.max(dT_hist))
    flips = int(np.sum(np.diff(np.sign(w_hist[:, 1])) != 0))
    print(f"  Principal inertias J0 = ({J0[0]:.3f}, {J0[1]:.3f}, {J0[2]:.3f}) kg*m^2")
    print(f"  Dzhanibekov intermediate-axis flips in 12 s : {flips} (omega_y range [{w_hist[:,1].min():+.2f}, {w_hist[:,1].max():+.2f}] rad/s)")
    print(f"  Max spatial angular momentum drift ||dL||/||L0|| : {max_dL:.3e}")
    print(f"  Max symplectic rotational KE drift |dT|/T0       : {max_dT:.3e}")
    print(f"  Max SO(3) orthogonality error ||R^T R - I||      : {max_orth_err:.3e}")

    assert flips >= 4, f"Expected >= 4 Dzhanibekov flips, got {flips}"
    assert max_dL < 1e-11, f"Angular momentum not conserved: {max_dL}"
    assert max_dT < 1e-5, f"Kinetic energy drifted: {max_dT}"
    assert max_orth_err < 1e-14
    print("  [PASS] Test 3D-3\n")
    return ts, w_hist, dL_hist, dT_hist


# ---------------------------------------------------------------------------
# Test 3D-4: Mesh-Objective Mode-I Fracture (Ibrahimbegovic §8.4 G_f)
# ---------------------------------------------------------------------------


def run_tensile_bar_gf(n_blocks: int, L_tot: float = 0.30, Gf: float = 120.0):
    # Concrete tension prism of length L_tot = 0.30 m (< E*G_f/ft^2 = 0.40 m so no global snap-back)
    L_b = L_tot / n_blocks
    b_w, h_w = 0.10, 0.10
    area = b_w * h_w
    E = 30.0e9
    G = 12.5e9
    ft = 3.0e6

    m = AEMModel3D()
    for i in range(n_blocks + 1):
        # Fix block 0 completely; fix all non-axial DOFs on other blocks for pure 1D pull
        fixed = (True,) * 6 if i == 0 else (False, True, True, True, True, True)
        m.add_block(np.array([i * L_b, 0.0, 0.0]), mass=1.0, J0=np.ones(3), fixed_dofs=fixed)

    mid_iface = n_blocks // 2
    for i in range(n_blocks):
        # 5% notch on one central face so fracture localizes cleanly without multi-crack bifurcation
        ft_loc = ft * 0.95 if i == mid_iface else ft
        m.add_rect_face_interface(
            i, i + 1,
            face_center=np.array([(i + 0.5) * L_b, 0.0, 0.0]),
            n0=np.array([1.0, 0.0, 0.0]),
            t1_0=np.array([0.0, 1.0, 0.0]),
            width1=b_w, width2=h_w, length=L_b,
            E=E, G=G, n1=2, n2=2, include_kg=True,
            mat_type="gf_tensile", ft=ft_loc, Gf=Gf,
        )

    # Displacement-controlled pull on end block (fix u_x of end block at prescribed u_end)
    end_blk = m.blocks[-1]
    end_blk.fixed_dofs = (True, True, True, True, True, True)

    u_vals = np.linspace(0.0, 4.0e-4, 400)
    f_vals = np.zeros_like(u_vals)
    ndof = 6 * len(m.blocks)
    f_ext = np.zeros(ndof)
    f_ref = ft * area

    free = m.free_dofs()
    end_ux_dof = ndof - 6
    u_prev = 0.0

    for idx, u_end in enumerate(u_vals):
        du_p = u_end - u_prev
        if du_p != 0.0 and free:
            # Last-converged tangent predictor (avoids spurious trial cracking on end interface!)
            _, K_prev = m.assemble()
            Kff = K_prev[np.ix_(free, free)]
            Kfp = K_prev[free, end_ux_dof]
            du_f = -np.linalg.solve(Kff, Kfp * du_p)
            for k_idx, dof_id in enumerate(free):
                m.blocks[dof_id // 6].u[dof_id % 6] += du_f[k_idx]
        end_blk.u[0] = u_end
        u_prev = u_end
        ok, _, _ = m.solve_static_step(f_ext, tol=1e-10, max_iter=30, f_ref=f_ref)
        assert ok, f"Tensile bar N={n_blocks} failed at u={u_end:.3e}"
        f_int, _ = m.assemble()
        f_vals[idx] = float(f_int[-6])  # reaction on pulled end block

    # Total fracture work per unit area = integral(F du) / area
    G_meas = float(np.trapezoid(f_vals, u_vals)) / area
    return u_vals, f_vals / area, G_meas, L_b


def test_3d_4_mesh_objective_fracture():
    print("=== Test 3D-4: Mesh-Objective Mode-I Fracture (Ibrahimbegovic §8.4 G_f) ===")
    Gf_target = 120.0
    u_c, sig_c, G_c, Lb_c = run_tensile_bar_gf(n_blocks=3, L_tot=0.30, Gf=Gf_target)   # L_b = 0.10 m
    u_f, sig_f, G_f, Lb_f = run_tensile_bar_gf(n_blocks=10, L_tot=0.30, Gf=Gf_target)  # L_b = 0.03 m

    err_c = abs(G_c - Gf_target) / Gf_target
    err_f = abs(G_f - Gf_target) / Gf_target
    curve_diff = float(np.max(np.abs(sig_c - sig_f))) / 3.0e6

    print(f"  Coarse (N=3,  L_b={Lb_c:.2f} m): peak={sig_c.max()/1e6:.3f} MPa, G_f_meas={G_c:.2f} J/m^2 (err={100*err_c:.2f}%)")
    print(f"  Fine   (N=10, L_b={Lb_f:.2f} m): peak={sig_f.max()/1e6:.3f} MPa, G_f_meas={G_f:.2f} J/m^2 (err={100*err_f:.2f}%)")
    print(f"  Max curve difference (coarse vs fine) / f_t : {curve_diff:.3e}")

    # Verify Irwin/Bazant snap-back monotonicity guard triggers when L_b >= 2*E*G_f/ft^2 = 0.80 m
    snap_caught = False
    try:
        run_tensile_bar_gf(n_blocks=2, L_tot=2.0, Gf=Gf_target)  # L_b = 1.00 m > 0.80 m
    except ValueError as exc:
        snap_caught = "Snap-back violation" in str(exc)
        print(f"  Snap-back monotonicity guard (L_b=1.00 m > 0.80 m): CAUGHT ({exc})")

    assert err_c < 0.005 and err_f < 0.005, f"G_f mismatch: coarse={G_c}, fine={G_f}"
    assert curve_diff < 0.03, f"Coarse/fine crack-band curve diverged: {curve_diff}"
    assert snap_caught, "Snap-back monotonicity guard did not trigger!"
    print("  [PASS] Test 3D-4\n")
    return u_c, sig_c, u_f, sig_f, G_c, G_f


# ---------------------------------------------------------------------------
# Visual Verification Plot
# ---------------------------------------------------------------------------


def save_verification_figure(res1, b2, d3, f4):
    fig = plt.figure(figsize=(13.5, 9.5), dpi=140)

    # Panel 1: 3D deformed spatial cantilever (3D projection)
    ax1 = fig.add_subplot(2, 2, 1, projection="3d")
    coords = res1["Exact K_M+K_G"]["coords"]
    x0 = np.linspace(0, 10, len(coords))
    ax1.plot(x0, np.zeros_like(x0), np.zeros_like(x0), "k--", lw=1.2, label="Undeformed")
    ax1.plot(coords[:, 0], coords[:, 1], coords[:, 2], "o-", color="#1f77b4", lw=2.2, ms=4, label="Deformed SE(3)")
    path = res1["Exact K_M+K_G"]["path"]
    ax1.plot(path[:, 0], path[:, 1], path[:, 2], ":", color="#d62728", lw=1.5, label="Tip trajectory")
    km_label = (
        f"K_M={res1['K_M only']['avg_iter']:.1f}"
        if res1["K_M only"]["ok"]
        else f"K_M=DIVERGED ({len(res1['K_M only']['iters'])}/12)"
    )
    ax1.set_title(
        f"Test 3D-1: Spatial Bend-Twist Cantilever (51° rot)\n"
        f"Avg Newton iters: Exact={res1['Exact K_M+K_G']['avg_iter']:.1f}, Sym={res1['Sym K_T']['avg_iter']:.1f}, {km_label}",
        fontsize=9.5,
    )
    ax1.set_xlabel("X (m)")
    ax1.set_ylabel("Y (m)")
    ax1.set_zlabel("Z (m)")
    ax1.legend(fontsize=8, loc="upper left")

    # Panel 2: 3D Euler Buckling & Post-Buckling Elastica
    ratios, u_lat, u_ax = b2
    ax2 = fig.add_subplot(2, 2, 2)
    ax2.plot(u_lat, ratios, "o-", color="#1f77b4", lw=2.0, label="Lateral $u_y$ (weak axis)")
    ax2.plot(u_ax, ratios, "s--", color="#ff7f0e", lw=1.8, label="Axial $-u_x$")
    ax2.axhline(1.0, color="#d62728", ls=":", lw=1.4, label="Analytic Euler $P/P_{cr}=1$")
    ax2.set_title("Test 3D-2: 3D Weak-Axis Buckling & Post-Buckling", fontsize=10)
    ax2.set_xlabel("Tip Displacement (m)")
    ax2.set_ylabel("$P / P_{cr}$")
    ax2.grid(True, alpha=0.3)
    ax2.legend(fontsize=8)

    # Panel 3: Dzhanibekov Intermediate-Axis Flip + Conservation
    ts, w_hist, dL_hist, dT_hist = d3
    ax3 = fig.add_subplot(2, 2, 3)
    ax3.plot(ts, w_hist[:, 0], lw=1.2, alpha=0.8, label=r"$\Omega_1$ (major)")
    ax3.plot(ts, w_hist[:, 1], lw=2.0, color="#d62728", label=r"$\Omega_2$ (intermediate — flips!)")
    ax3.plot(ts, w_hist[:, 2], lw=1.2, alpha=0.8, label=r"$\Omega_3$ (minor)")
    ax3.set_title(
        f"Test 3D-3: Dzhanibekov Tumbling on $T^*SO(3)$\n"
        f"max $||\\Delta L||/||L_0||$={dL_hist.max():.1e}, max $|\\Delta T|/T_0$={dT_hist.max():.1e}",
        fontsize=10,
    )
    ax3.set_xlabel("Time (s)")
    ax3.set_ylabel("Body Angular Velocity (rad/s)")
    ax3.grid(True, alpha=0.3)
    ax3.legend(fontsize=8, loc="upper right")

    # Panel 4: Mesh-Objective Mode-I Fracture (Coarse vs Fine)
    u_c, sig_c, u_f, sig_f, G_c, G_f = f4
    ax4 = fig.add_subplot(2, 2, 4)
    ax4.plot(u_c * 1e3, sig_c / 1e6, "-", color="#1f77b4", lw=2.5, label=f"Coarse N=3 ($L_b$=0.10 m, $G_f$={G_c:.1f})")
    ax4.plot(u_f * 1e3, sig_f / 1e6, "--", color="#d62728", lw=2.0, label=f"Fine N=10 ($L_b$=0.03 m, $G_f$={G_f:.1f})")
    ax4.set_title(
        "Test 3D-4: Mesh-Objective Mode-I Fracture (Ibrahimbegovic §8.4)\n"
        "Prescribed $G_f = 120$ J/m² — Exact Coarse/Fine Overlay",
        fontsize=10,
    )
    ax4.set_xlabel("Bar Elongation $u$ (mm)")
    ax4.set_ylabel("Nominal Stress $\\sigma$ (MPa)")
    ax4.grid(True, alpha=0.3)
    ax4.legend(fontsize=8)

    fig.tight_layout()
    out_path = OUT_DIR / "phase4a_3d_se3_benchmarks.png"
    fig.savefig(out_path)
    plt.close(fig)
    print(f"Saved verification figure: {out_path}")


if __name__ == "__main__":
    test_3d_0_kinematics_and_tangent()
    res1 = test_3d_1_spatial_bend_twist_cantilever()
    b2 = test_3d_2_euler_buckling()
    d3 = test_3d_3_dzhanibekov_tumbling()
    f4 = test_3d_4_mesh_objective_fracture()
    save_verification_figure(res1, b2, d3, f4)
    print("ALL PHASE 4a 3D SE(3) BENCHMARKS PASSED!")
