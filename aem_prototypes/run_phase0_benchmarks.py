"""
Phase 0 Verification Suite for the 2D AEM Python/NumPy Oracle.

Runs:
  Test 0: Unit/algebra verification (frame indifference, angular momentum, K_fd parity)
  Test 1: Meguro & Tagel-Din (2000) elastic cantilever + spring-count error law -1/(2n)^2
  Test 2: Meguro & Tagel-Din (2002) large-displacement rubber beam (small vs corot, K_M vs K_M+K_G)
  Test 3: Meguro & Tagel-Din (2002) Euler column buckling & elastica post-buckling
  Test 4: ELS §6.4 drop-and-rebound verification (r = 1/sqrt(n))
  Test 5: End-to-end 2D RC/masonry portal frame sudden column removal -> separation -> debris collision
  Test 6: apeGmsh FEMData -> 2D AEM dual-mesh extraction smoke test

Saves verification figures into `aem_prototypes/outputs/`.
"""

from __future__ import annotations

import math
import os
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as MplPolygon
from matplotlib.collections import PatchCollection
import numpy as np

# Ensure local import works from any CWD
THIS_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(THIS_DIR))

from aem2d_oracle import (
    AEMModel2D,
    Block2D,
    ContactEngine2D,
    MatrixMaterial2D,
    RebarMaterial2D,
    build_rect_grid_model,
    interface_residual_and_tangent,
    rot2,
)

OUT_DIR = THIS_DIR / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# Test 0: Kinematics, Conservation & Exact Tangent Verification
# ---------------------------------------------------------------------------

def test_0_kinematics_and_tangent() -> None:
    print("\n=== Test 0: Frame Indifference, Momentum Balance & Exact Consistent Tangent ===")
    mat = MatrixMaterial2D(E=30e9, G=12.5e9, kind="elastic")
    model, grid = build_rect_grid_model(2, 1, lx=2.0, ly=1.0, thickness=0.3, rho=2400.0, mat=mat, n_springs=6)
    iface = model.interfaces[0]

    # 0a. Rigid-body finite rotation by 73 deg + translation
    th = math.radians(73.0)
    u_shift = np.array([3.4, -1.7])
    R = rot2(th)
    b0, b1 = model.blocks[0], model.blocks[1]
    q0 = np.array([u_shift[0] + ((R - np.eye(2)) @ b0.centroid0)[0],
                   u_shift[1] + ((R - np.eye(2)) @ b0.centroid0)[1], th])
    q1 = np.array([u_shift[0] + ((R - np.eye(2)) @ b1.centroid0)[0],
                   u_shift[1] + ((R - np.eye(2)) @ b1.centroid0)[1], th])
    f_rb, _ = interface_residual_and_tangent(iface, q0, q1, include_kg=True, corotational=True)
    rb_norm = float(np.linalg.norm(f_rb))
    rb_scale = mat.E * iface.b * b0.thickness
    print(f"  [0a] Rigid-body 73 deg residual norm   = {rb_norm:.3e} N  (rel={rb_norm/rb_scale:.3e}, expect < 1e-14)")
    assert rb_norm / rb_scale < 1e-14

    # 0b. Global linear + angular momentum balance & FD tangent check at large arbitrary deformation
    q_i = np.array([0.12, -0.07, 0.55])
    q_j = np.array([0.23, 0.09, -0.31])
    f_int, K_ana = interface_residual_and_tangent(iface, q_i, q_j, include_kg=True, corotational=True)
    f_sum = f_int[:2] + f_int[3:5]
    c_i_cur = b0.centroid0 + q_i[:2]
    c_j_cur = b1.centroid0 + q_j[:2]
    m_total = (
        (c_i_cur[0] * f_int[1] - c_i_cur[1] * f_int[0]) + f_int[2]
        + (c_j_cur[0] * f_int[4] - c_j_cur[1] * f_int[3]) + f_int[5]
    )
    f_scale = float(np.linalg.norm(f_int))
    print(f"  [0b] Global force balance |sum F|/|f|  = {np.linalg.norm(f_sum)/f_scale:.3e}")
    print(f"  [0b] Global moment balance |sum M|/|f| = {abs(m_total)/f_scale:.3e}")
    assert np.linalg.norm(f_sum) / f_scale < 1e-14
    assert abs(m_total) / f_scale < 1e-14

    # 0c. Central finite-difference tangent verification
    q_pair = np.concatenate([q_i, q_j])
    K_fd = np.zeros((6, 6), dtype=float)
    eps = 1e-7
    for c in range(6):
        qp = q_pair.copy()
        qm = q_pair.copy()
        qp[c] += eps
        qm[c] -= eps
        fp, _ = interface_residual_and_tangent(iface, qp[:3], qp[3:], include_kg=True, corotational=True)
        fm, _ = interface_residual_and_tangent(iface, qm[:3], qm[3:], include_kg=True, corotational=True)
        K_fd[:, c] = (fp - fm) / (2.0 * eps)
    rel_err = float(np.linalg.norm(K_ana - K_fd) / np.linalg.norm(K_fd))
    sym_err = float(np.linalg.norm(K_ana - K_ana.T) / np.linalg.norm(K_ana))
    print(f"  [0c] Consistent K vs central FD error  = {rel_err:.3e}  (sym_err={sym_err:.3e})")
    assert rel_err < 1e-7
    assert sym_err < 1e-14
    print("  PASS Test 0")


# ---------------------------------------------------------------------------
# Test 1: Meguro & Tagel-Din (2000) Elastic Cantilever + Spring-Count Law
# ---------------------------------------------------------------------------

def test_1_elastic_cantilever() -> Dict[str, object]:
    print("\n=== Test 1: Meguro & Tagel-Din (2000) Elastic Cantilever & Spring-Count Error ===")
    # Single-interface rotational stiffness test (exact Table 3 of Meguro & Tagel-Din 2000)
    E = 21e9
    G = E / 2.0  # nu = 0
    T = 0.25
    b = 1.0
    mat = MatrixMaterial2D(E=E, G=G, kind="elastic")
    kr_exact = E * T * (b ** 3) / (12.0 * b)  # E T b^2 / 12 (for L = b)
    spring_counts = [2, 4, 6, 8, 10, 20]
    rot_errs = []
    for ns in spring_counts:
        m_tmp, _ = build_rect_grid_model(2, 1, lx=2.0 * b, ly=b, thickness=T, rho=2400.0, mat=mat, n_springs=ns)
        _, K = interface_residual_and_tangent(m_tmp.interfaces[0], np.zeros(3), np.zeros(3), corotational=False)
        # Pure relative rotation: K_rr from normal springs only is -K[2,5] when shear is zero;
        # extract rotational stiffness with G=0 directly:
        mat_n = MatrixMaterial2D(E=E, G=0.0, kind="elastic")
        m_n, _ = build_rect_grid_model(2, 1, lx=2.0 * b, ly=b, thickness=T, rho=2400.0, mat=mat_n, n_springs=ns)
        _, Kn = interface_residual_and_tangent(m_n.interfaces[0], np.zeros(3), np.zeros(3), corotational=False)
        kr_num = float(Kn[2, 2])
        err_pct = (kr_num / kr_exact - 1.0) * 100.0
        exact_law_pct = -(1.0 / (ns ** 2)) * 100.0
        rot_errs.append((ns, err_pct, exact_law_pct))
        print(f"  [1a] 2n={ns:2d} springs: rot stiff err = {err_pct:7.3f}%  (analytic -1/(2n)^2 = {exact_law_pct:7.3f}%)")
        assert abs(err_pct - exact_law_pct) < 1e-10

    # Cantilever beam L = 6.0 m, h = 1.0 m, T = 0.25 m, P = 10 kN (Meguro & Tagel-Din 2000 Fig. 5)
    # Note: fix left column of blocks (base), apply load P at right end centroid; effective clear span L_eff
    L_total = 6.0
    h = 1.0
    P = 10e3
    I_sec = T * h ** 3 / 12.0
    A_sec = T * h
    kappa = 5.0 / 6.0

    meshes = [(12, 2), (24, 4), (36, 6), (48, 8)]
    mesh_results = []
    for nx, ny in meshes:
        model, grid = build_rect_grid_model(nx, ny, lx=L_total, ly=h, thickness=T, rho=2400.0, mat=mat, n_springs=10)
        # Fix left-most column of blocks (ix = 0)
        for iy in range(ny):
            model.fix_block(int(grid[0, iy]), ux=True, uy=True, th=True)
        # Effective span from fixed-block right face (x = dx) to tip centroid (x = L - dx/2)
        dx = L_total / nx
        L_eff = (nx - 1.5) * dx
        f_ext = np.zeros(model.ndof)
        for iy in range(ny):
            f_ext[3 * int(grid[nx - 1, iy]) + 1] = -P / ny
        model.solve_static_load_control(f_ext, n_steps=1, corotational=False)
        u_tip = float(np.mean([model.q[3 * int(grid[nx - 1, iy]) + 1] for iy in range(ny)]))
        # Timoshenko analytical deflection at load centroid (from cantilever fixed at face x=dx)
        # Wait: first active interface is at x=dx; half of block 0 is rigid so support is at x=dx!
        # Centroid of tip block is at x = L - dx/2 -> lever arm L_load = L - 1.5*dx.
        # Actually springs span between centroid 0 (dx/2) and centroid 1 (1.5*dx), so effective clamp is at x = dx/2 + dx/2 = dx!
        # Let's compare against span from centroid of fixed block (dx/2) to centroid of tip (L - dx/2) = (nx-1)*dx
        L_cc = (nx - 1.0) * dx
        u_timo = -(P * L_cc ** 3 / (3.0 * E * I_sec) + P * L_cc / (kappa * G * A_sec))
        err_rel = abs((u_tip - u_timo) / u_timo) * 100.0
        mesh_results.append((nx, ny, abs(u_tip) * 1e3, abs(u_timo) * 1e3, err_rel))
        print(f"  [1b] Mesh {nx:2d}x{ny}: |u_tip|={abs(u_tip)*1e3:.4f} mm vs Timoshenko={abs(u_timo)*1e3:.4f} mm (err={err_rel:.2f}%)")

    assert mesh_results[-1][4] < 2.0
    print("  PASS Test 1")
    return {"rot_errs": rot_errs, "mesh_results": mesh_results}


# ---------------------------------------------------------------------------
# Test 2: Meguro & Tagel-Din (2002) §3.2 Large-Displacement Rubber Beam
# ---------------------------------------------------------------------------

def test_2_rubber_beam() -> Dict[str, object]:
    print("\n=== Test 2: Meguro & Tagel-Din (2002) Large-Displacement Rubber Beam ===")
    L = 12.0
    h = 1.0
    T = 1.0
    E = 210e6
    G = E / 2.0
    mat = MatrixMaterial2D(E=E, G=G, kind="elastic")
    nx, ny = 24, 2

    def make_beam():
        m, g = build_rect_grid_model(nx, ny, lx=L, ly=h, thickness=T, rho=1200.0, mat=mat, n_springs=8)
        # Pin at left bottom block, roller (uy=0) at right bottom block
        m.fix_block(int(g[0, 0]), ux=True, uy=True, th=False)
        m.fix_block(int(g[nx - 1, 0]), ux=False, uy=True, th=False)
        f = np.zeros(m.ndof)
        # Apply vertical load split across the two center top blocks
        f[3 * int(g[nx // 2 - 1, ny - 1]) + 1] = -0.5
        f[3 * int(g[nx // 2, ny - 1]) + 1] = -0.5
        return m, g, f

    P_max = 2.0e6  # large load -> ~3.3 m vertical deflection on 12 m rubber beam (linear ~4.1 m)

    # 2a. Linear (small displacement)
    m_lin, g_lin, f_pat = make_beam()
    m_lin.solve_static_load_control(P_max * f_pat, n_steps=1, corotational=False)
    roller_ux_lin = float(m_lin.q[3 * int(g_lin[nx - 1, 0]) + 0])
    mid_uy_lin = float(m_lin.q[3 * int(g_lin[nx // 2, 0]) + 1])

    # 2b. Corotational with exact K_M + K_G
    m_kg, g_kg, f_pat = make_beam()
    hist_kg = m_kg.solve_static_load_control(P_max * f_pat, n_steps=15, corotational=True, include_kg=True, tol=1e-9)
    iters_kg = [h[2] for h in hist_kg]
    roller_ux_kg = float(m_kg.q[3 * int(g_kg[nx - 1, 0]) + 0])
    mid_uy_kg = float(m_kg.q[3 * int(g_kg[nx // 2, 0]) + 1])

    # 2c. Corotational with K_M only (Meguro & Tagel-Din 2002 no-K_G)
    m_nokg, g_nokg, f_pat = make_beam()
    hist_nokg = m_nokg.solve_static_load_control(
        P_max * f_pat, n_steps=15, corotational=True, include_kg=False, tol=1e-9, max_iter=150
    )
    iters_nokg = [h[2] for h in hist_nokg]
    diff_q = float(np.linalg.norm(m_kg.q - m_nokg.q) / np.linalg.norm(m_kg.q))

    print(f"  [2a] Small-disp:   mid uy = {mid_uy_lin:+.3f} m, roller ux = {roller_ux_lin:+.4f} m (unphysical!)")
    print(f"  [2b] Corot + K_G:  mid uy = {mid_uy_kg:+.3f} m, roller ux = {roller_ux_kg:+.4f} m, avg Newton iters = {np.mean(iters_kg):.1f}")
    print(f"  [2c] Corot no K_G: parity diff = {diff_q:.3e}, avg Newton iters = {np.mean(iters_nokg):.1f}")
    assert abs(roller_ux_kg) > 0.5  # significant horizontal pull-in
    assert diff_q < 1e-7            # identical equilibrium solution!
    assert np.mean(iters_kg) < np.mean(iters_nokg)  # K_G accelerates convergence dramatically!
    print("  PASS Test 2")
    return {
        "m_lin": m_lin,
        "m_kg": m_kg,
        "iters_kg": iters_kg,
        "iters_nokg": iters_nokg,
    }


# ---------------------------------------------------------------------------
# Test 3: Meguro & Tagel-Din (2002) Euler Column Buckling & Post-Buckling
# ---------------------------------------------------------------------------

def test_3_euler_buckling() -> Dict[str, object]:
    print("\n=== Test 3: Euler Column Buckling & Elastica Post-Buckling ===")
    L = 10.0
    h = 0.4
    T = 0.4
    E = 200e9
    G = E / 2.6
    mat = MatrixMaterial2D(E=E, G=G, kind="elastic")
    ny_col = 25
    nx_col = 1
    model, grid = build_rect_grid_model(
        nx_col, ny_col, lx=h, ly=L, thickness=T, rho=7850.0, mat=mat, n_springs=10
    )
    # Fix base block completely
    model.fix_block(int(grid[0, 0]), ux=True, uy=True, th=True)
    # Effective free column height from clamped top of block 0 (y = dy) to centroid of top block (y = L - dy/2):
    # Centroid-to-centroid span from fixed centroid 0 (dy/2) to top centroid (L - dy/2) = (ny-1)*dy
    dy = L / ny_col
    L_eff = (ny_col - 1.0) * dy
    I_sec = T * h ** 3 / 12.0
    P_euler = (math.pi ** 2) * E * I_sec / (4.0 * L_eff ** 2)

    top_bid = int(grid[0, ny_col - 1])
    f_pat = np.zeros(model.ndof)
    f_pat[3 * top_bid + 1] = -1.0        # axial compression
    f_pat[3 * top_bid + 0] = 0.002       # 0.2% lateral imperfection (Meguro & Tagel-Din 2002 §3.1)

    ctrl_dof = 3 * top_bid + 0  # lateral tip displacement control
    hist = model.solve_static_disp_control(
        ctrl_dof=ctrl_dof,
        u_target=4.0,  # 40% of column height lateral deflection!
        f_pattern=f_pat,
        n_steps=40,
        corotational=True,
        include_kg=True,
        tol=1e-8,
    )
    u_lat = np.array([h_i[0] for h_i in hist])
    P_hist = np.array([h_i[1] for h_i in hist])
    # Buckling load read at u_lat ~ 0.1*L (small elastica amplitude where P ~ P_cr * (1 + (pi/8)*(u/L)^2))
    idx_ref = int(np.argmin(np.abs(u_lat - 0.5)))
    P_ratio = P_hist[idx_ref] / P_euler
    print(f"  [3] Analytical P_euler (L_eff={L_eff:.2f} m) = {P_euler/1e6:.3f} MN")
    print(f"  [3] AEM P(u_lat={u_lat[idx_ref]:.2f} m)       = {P_hist[idx_ref]/1e6:.3f} MN (P/P_euler = {P_ratio:.4f})")
    print(f"  [3] Post-buckling hardening at u_lat={u_lat[-1]:.2f} m: P/P_euler = {P_hist[-1]/P_euler:.4f}")
    assert 0.96 <= P_ratio <= 1.04
    assert P_hist[-1] > P_hist[idx_ref]  # true elastica stiffening at large lateral swing
    print("  PASS Test 3")
    return {"model": model, "u_lat": u_lat, "P_ratio": P_hist / P_euler, "P_euler": P_euler}


# ---------------------------------------------------------------------------
# Test 4: ELS §6.4 Rigid Block Drop & Hysteretic Rebound (r = 1/sqrt(n))
# ---------------------------------------------------------------------------

def test_4_contact_rebound() -> Dict[str, object]:
    print("\n=== Test 4: ELS §6.4 Contact Energy Dissipation & Rebound (r = 1/sqrt(n)) ===")
    g_acc = 9.81
    h0 = 2.0  # initial clear gap above ground y=0
    size = 0.4
    results = []

    for n_reb in [1.0, 2.0, 4.0, 9.0]:
        model = AEMModel2D()
        verts = np.array([
            [-size / 2, h0],
            [size / 2, h0],
            [size / 2, h0 + size],
            [-size / 2, h0 + size],
        ])
        model.add_block(
            Block2D.from_polygon(
                bid=0, verts_world=verts, thickness=0.4, rho=2400.0,
                E_contact=25e9, G_contact=10e9, mu_contact=0.5, rebound_n=n_reb
            )
        )
        model.contact = ContactEngine2D(
            model.blocks,
            nf=5e-3,
            sf=5e-4,
            ground_y=0.0,
            ground_E=25e9,
            ground_mu=0.5,
            ground_rebound_n=n_reb,
            visc_ratio=0.0,  # pure hysteretic ELS rebound!
        )
        fg = model.gravity_vector(-g_acc)
        dt = 5e-5
        res = model.run_explicit(t_end=1.4, dt=dt, f_ext_fn=lambda t: fg, record_every=10)
        y_bot = res["q"][:, 1] + h0  # bottom face height above y=0
        # Find first impact (min y_bot < 0) and peak rebound height after it
        i_imp = int(np.argmin(y_bot[: len(y_bot) // 2 + 100]))
        h1 = float(np.max(y_bot[i_imp:]))
        # Exact ELS §6.4 velocity restitution measured from pre-impact & post-liftoff peak heights
        # (including penetration offset delta_max = -y_bot[i_imp])
        d_max = max(-float(y_bot[i_imp]), 0.0)
        # Spring energy balance: h1 = (h0 + d_max)/n - ((n-1)/n)*d_max -> r_num = sqrt((h1 + (n-1)/n*d_max)/(h0 + d_max))
        r_num = math.sqrt(max(h1 + ((n_reb - 1.0) / n_reb) * d_max, 0.0) / (h0 + d_max))
        r_exact = 1.0 / math.sqrt(n_reb)
        err_pct = abs(r_num - r_exact) / r_exact * 100.0
        results.append((n_reb, r_num, r_exact, err_pct, res["t"], y_bot))
        print(f"  [4] n={n_reb:4.1f}: h1/h0={h1/h0:.4f}, d_max={d_max*1e3:.2f} mm, r_num={r_num:.4f} vs 1/sqrt(n)={r_exact:.4f} (err={err_pct:.2f}%)")
        assert err_pct < 1.0

    print("  PASS Test 4")
    return {"cases": results, "h0": h0}


# ---------------------------------------------------------------------------
# Test 5: End-to-End 2D RC/Masonry Portal Frame Sudden Column Removal Collapse
# ---------------------------------------------------------------------------

def test_5_portal_collapse() -> Dict[str, object]:
    print("\n=== Test 5: 2D Portal Frame Sudden Column Removal -> Separation -> Debris Collision ===")
    # 2-bay, 1-story portal frame (span = 2 x 2.0 m = 4.0 m, column clear height = 2.0 m,
    # beam/col depth = 0.4 m) with right column suddenly removed at t = 0!
    # Concrete matrix springs + longitudinal top/bottom rebar in beam & columns.
    b_size = 0.4
    T = 0.3
    rho = 2400.0
    # Softened concrete / masonry-like fracture parameters so collapse develops crisply in ~1.2 s
    mat_c = MatrixMaterial2D(
        E=20e9,
        G=8.3e9,
        kind="concrete",
        ft=1.2e6,
        fc=25e6,
        eps_c0=0.002,
        eps_cu=0.005,
        tau0=1.8e6,
        mu=0.65,
        res_shear_factor=0.2,
        eps_sep=0.04,
        tension_softening_eps=0.0015,
    )
    mat_s = RebarMaterial2D(
        Es=200e9,
        Gs=77e9,
        fy=350e6,
        fu=420e6,
        hardening=0.005,
        eps_u=0.035,
        shear_weight=0.25,
        softening_factor=0.2,
    )

    model = AEMModel2D()
    # Grid of 0.4 m x 0.4 m blocks:
    #   Left column:   ix = 0, iy = 0..5   (x in [0, 0.4], y in [0, 2.4])
    #   Center column: ix = 5, iy = 0..5   (x in [2.0, 2.4], y in [0, 2.4])
    #   Right column:  REMOVED at t=0! (was at ix = 10, iy = 0..4)
    #   Beam:          ix = 0..10, iy = 5  (x in [0, 4.4], y in [2.0, 2.4])
    #   Plus a heavy roof parapet / surcharge layer on beam (iy = 6, ix = 0..10) so gravity drives real fracture!
    coords_to_bid: Dict[Tuple[int, int], int] = {}
    occupied = set()
    # Left column
    for iy in range(0, 6):
        occupied.add((0, iy))
    # Center column
    for iy in range(0, 6):
        occupied.add((5, iy))
    # Beam (full width ix = 0..10 at iy = 5)
    for ix in range(0, 11):
        occupied.add((ix, 5))
    # Right corner stub hanging over removed column (ix = 10, iy = 4)
    occupied.add((10, 4))

    for ix, iy in sorted(occupied):
        xa, xb = ix * b_size, (ix + 1) * b_size
        ya, yb = iy * b_size, (iy + 1) * b_size
        verts = np.array([[xa, ya], [xb, ya], [xb, yb], [xa, yb]], dtype=float)
        # Heavy gravity surcharge on beam blocks (simulating tributary slab dead+live load)
        blk_rho = rho * 8.0 if iy == 5 else rho
        bid = len(model.blocks)
        model.add_block(
            Block2D.from_polygon(
                bid=bid, verts_world=verts, thickness=T, rho=blk_rho,
                E_contact=mat_c.E, G_contact=mat_c.G, mu_contact=0.6, rebound_n=6.0,
                tag="beam" if iy == 5 else "col",
            )
        )
        coords_to_bid[(ix, iy)] = bid

    # Fix column bases (ix=0, iy=0) and (ix=5, iy=0)
    model.fix_block(coords_to_bid[(0, 0)], ux=True, uy=True, th=True)
    model.fix_block(coords_to_bid[(5, 0)], ux=True, uy=True, th=True)

    # Connect all adjacent occupied cells with matrix springs + light reinforcement (2#10 bars top/bot)
    A_bar = 1.0e-4  # ~100 mm^2 light bar so cantilever over removed column fractures cleanly
    cover = 0.05
    for (ix, iy), bi in sorted(coords_to_bid.items()):
        # Right neighbor -> vertical face
        if (ix + 1, iy) in coords_to_bid:
            bj = coords_to_bid[(ix + 1, iy)]
            xf = (ix + 1) * b_size
            ya, yb = iy * b_size, (iy + 1) * b_size
            rebars = [
                (np.array([xf, ya + cover]), A_bar, np.array([1.0, 0.0]), mat_s),
                (np.array([xf, yb - cover]), A_bar, np.array([1.0, 0.0]), mat_s),
            ]
            model.add_interface(
                bi, bj, np.array([xf, ya]), np.array([xf, yb]),
                n_springs=6, mat=mat_c, rebars=rebars, cut_rebar_on_matrix_sep=True,
            )
        # Top neighbor -> horizontal face
        if (ix, iy + 1) in coords_to_bid:
            bj = coords_to_bid[(ix, iy + 1)]
            yf = (iy + 1) * b_size
            xa, xb = ix * b_size, (ix + 1) * b_size
            rebars = [
                (np.array([xa + cover, yf]), A_bar, np.array([0.0, 1.0]), mat_s),
                (np.array([xb - cover, yf]), A_bar, np.array([0.0, 1.0]), mat_s),
            ]
            model.add_interface(
                bi, bj, np.array([xa, yf]), np.array([xb, yf]),
                n_springs=6, mat=mat_c, rebars=rebars, cut_rebar_on_matrix_sep=True,
            )

    # Enable open-universe rigid-block contact with ground at y = 0
    model.contact = ContactEngine2D(
        model.blocks,
        nf=2e-3,
        sf=5e-4,
        ground_y=0.0,
        ground_E=20e9,
        ground_mu=0.6,
        ground_rebound_n=6.0,
        visc_ratio=0.15,  # mild impact damping so debris settles cleanly
    )

    dt_crit = model.estimate_critical_dt()
    dt = min(0.35 * dt_crit, 5e-5)
    t_end = 1.15
    print(f"  [5] Portal: {len(model.blocks)} blocks, {len(model.interfaces)} interfaces, dt_crit={dt_crit:.2e} s, dt={dt:.2e} s")

    fg = model.gravity_vector(-9.81)
    # Zero mass damping (ELS §3.1.11 so debris falls at true g!) + tiny stiffness damping for high-mode noise
    res = model.run_explicit(
        t_end=t_end,
        dt=dt,
        f_ext_fn=lambda t: fg,
        mass_damping=0.0,
        stiff_damping=2e-5,
        record_every=max(1, int(round(0.01 / dt))),
        corotational=True,
    )

    n_sep_final = int(res["n_sep"][-1])
    max_con = int(np.max(res["n_con"]))
    tip_bid = coords_to_bid[(10, 5)]
    tip_uy_final = float(res["q"][-1, 3 * tip_bid + 1])
    tip_y_final = model.blocks[tip_bid].centroid0[1] + tip_uy_final
    print(f"  [5] Separated faces = {n_sep_final}/{len(model.interfaces)}, peak active contacts = {max_con}")
    print(f"  [5] Cantilever tip centroid y: {model.blocks[tip_bid].centroid0[1]:.2f} m -> {tip_y_final:.2f} m (ground=0.00 m)")
    assert n_sep_final >= 1, "Expected beam separation after sudden column removal"
    assert max_con >= 1, "Expected falling debris to collide with ground/blocks"
    assert tip_y_final < 1.2 and tip_y_final > 0.05, f"Debris should rest above ground, got y={tip_y_final}"
    print("  PASS Test 5")
    return {"model": model, "res": res, "coords_to_bid": coords_to_bid}


# ---------------------------------------------------------------------------
# Test 6: apeGmsh FEMData -> 2D AEM Dual-Graph Extraction Proof
# ---------------------------------------------------------------------------

def test_6_apegmsh_dual_mesh_proof() -> None:
    print("\n=== Test 6: apeGmsh FEMData -> 2D AEM Dual-Mesh Extraction Smoke Test ===")
    os.environ["LADRUNO_OPENSEES_QUIET"] = "1"
    from apeGmsh import apeGmsh

    with apeGmsh(model_name="aem_dual_smoke", units="N_m_s") as g:
        g.model.geometry.add_rectangle(0.0, 0.0, 0.0, 4.0, 1.0, label="wall")
        g.physical.add_surface("wall", name="Wall")
        g.mesh.recipe.structured("wall", size=0.5, recombine=True)  # 8x2 structured quads
        g.mesh.generation.generate(dim=2)
        fem = g.mesh.queries.get_fem_data(dim=2)

    # Extract quad elements & nodes directly from apeGmsh FEMData -> AEM dual graph!
    coords = fem.nodes.coords[:, :2]
    node_ids = fem.nodes.ids
    id_to_idx = {int(nid): i for i, nid in enumerate(node_ids)}
    quad_conn = fem.elements.select(element_type="quad4").connectivity

    mat = MatrixMaterial2D(E=25e9, G=10.4e9, kind="elastic")
    aem = AEMModel2D()
    edge_owners: Dict[Tuple[int, int], List[int]] = {}

    for bid, qnodes in enumerate(quad_conn):
        pts = np.array([coords[id_to_idx[int(n)]] for n in qnodes], dtype=float)
        aem.add_block(Block2D.from_polygon(bid=bid, verts_world=pts, thickness=0.25, rho=2400.0))
        nn = len(qnodes)
        for k in range(nn):
            n1, n2 = int(qnodes[k]), int(qnodes[(k + 1) % nn])
            ekey = (n1, n2) if n1 < n2 else (n2, n1)
            edge_owners.setdefault(ekey, []).append(bid)

    for (n1, n2), owners in edge_owners.items():
        if len(owners) == 2:
            p1 = coords[id_to_idx[n1]]
            p2 = coords[id_to_idx[n2]]
            aem.add_interface(owners[0], owners[1], p1, p2, n_springs=6, mat=mat)

    print(f"  [6] apeGmsh quad4 mesh ({len(quad_conn)} quads) -> AEM dual graph: {len(aem.blocks)} rigid blocks, {len(aem.interfaces)} interfaces")
    assert len(aem.blocks) == 16
    assert len(aem.interfaces) == 22  # 7*2 vertical + 8*1 horizontal = 22
    print("  PASS Test 6")


# ---------------------------------------------------------------------------
# Plotting & Visual Inspection Helpers
# ---------------------------------------------------------------------------

def plot_benchmarks(t1: Dict, t2: Dict, t3: Dict, t4: Dict) -> Path:
    fig, axes = plt.subplots(2, 2, figsize=(13, 9.5), dpi=150)

    # Panel A: Test 1 — Spring-count rotational error & mesh convergence
    ax = axes[0, 0]
    ns = [r[0] for r in t1["rot_errs"]]
    err_num = [abs(r[1]) for r in t1["rot_errs"]]
    err_ana = [abs(r[2]) for r in t1["rot_errs"]]
    ax.loglog(ns, err_num, "o-", lw=2, ms=7, label="AEM Oracle |err| (%)")
    ax.loglog(ns, err_ana, "k--", lw=1.5, label=r"Analytic $1/(2n)^2 \times 100\%$")
    ax.set_xlabel("Number of springs per face (2n)")
    ax.set_ylabel("Rotational stiffness error (%)")
    ax.set_title("Test 1: Meguro & Tagel-Din (2000) Spring-Count Law")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()

    # Panel B: Test 2 — Large-displacement rubber beam (small vs corotational)
    ax = axes[0, 1]
    for m_obj, color, lbl, alpha in [
        (t2["m_lin"], "#c0392b", "Small-disp (volume grows!)", 0.35),
        (t2["m_kg"], "#2980b9", f"Corotational AEM (avg {np.mean(t2['iters_kg']):.1f} vs {np.mean(t2['iters_nokg']):.1f} iters)", 0.75),
    ]:
        patches = [MplPolygon(b.world_verts(m_obj.q[3 * i : 3 * i + 3]), closed=True) for i, b in enumerate(m_obj.blocks)]
        pc = PatchCollection(patches, facecolor=color, edgecolor="k", lw=0.4, alpha=alpha)
        ax.add_collection(pc)
        ax.plot([], [], color=color, lw=6, alpha=alpha, label=lbl)
    ax.axhline(0, color="gray", ls=":", lw=0.8)
    ax.set_xlim(-0.8, 12.8)
    ax.set_ylim(-5.2, 1.8)
    ax.set_aspect("equal")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_title("Test 2: Meguro & Tagel-Din (2002) Rubber Beam")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="lower left", fontsize=8.5)

    # Panel C: Test 3 — Euler column buckling & elastica post-buckling
    ax = axes[1, 0]
    ax.plot(t3["u_lat"], t3["P_ratio"], "o-", color="#16a085", lw=2, ms=4, label="AEM Corotational (0.2% imp.)")
    ax.axhline(1.0, color="k", ls="--", lw=1.2, label=r"Euler $P_{cr} = \pi^2 EI / (4 L^2)$")
    ax.set_xlabel("Lateral tip displacement u_x (m)")
    ax.set_ylabel(r"Normalized axial load $P / P_{cr}$")
    ax.set_title("Test 3: Euler Buckling & Elastica Post-Buckling")
    ax.set_ylim(0.0, 1.35)
    ax.grid(True, alpha=0.3)
    ax.legend()

    # Panel D: Test 4 — ELS §6.4 Drop & Rebound
    ax = axes[1, 1]
    colors = ["#2c3e50", "#2980b9", "#e67e22", "#c0392b"]
    for idx, (n_reb, r_num, r_ex, err_p, t_arr, y_bot) in enumerate(t4["cases"]):
        ax.plot(t_arr, y_bot, color=colors[idx], lw=1.8, label=f"n={n_reb:.0f}: r={r_num:.3f} (exact {r_ex:.3f})")
        ax.axhline(t4["h0"] / n_reb, color=colors[idx], ls=":", lw=0.9, alpha=0.7)
    ax.axhline(0.0, color="k", lw=1.2)
    ax.set_xlabel("Time t (s)")
    ax.set_ylabel("Block bottom height y (m)")
    ax.set_title(r"Test 4: ELS §6.4 Rebound ($r = 1/\sqrt{n}$, $h_1/h_0 = 1/n$)")
    ax.set_ylim(-0.15, 2.2)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.5)

    fig.tight_layout()
    out_path = OUT_DIR / "phase0_benchmarks_1_to_4.png"
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    return out_path


def plot_portal_collapse(t5: Dict) -> Path:
    model: AEMModel2D = t5["model"]
    res = t5["res"]
    t_arr = res["t"]
    q_arr = res["q"]

    snap_times = [0.0, 0.25, 0.50, 0.72, 0.90, 1.15]
    fig, axes = plt.subplots(2, 3, figsize=(14, 7.5), dpi=150)
    axes_flat = axes.ravel()

    for ax, ts in zip(axes_flat, snap_times):
        idx = int(np.argmin(np.abs(t_arr - ts)))
        q = q_arr[idx]
        patches_col = []
        patches_beam = []
        for i, b in enumerate(model.blocks):
            poly = MplPolygon(b.world_verts(q[3 * i : 3 * i + 3]), closed=True)
            if b.tag == "beam":
                patches_beam.append(poly)
            else:
                patches_col.append(poly)
        ax.add_collection(PatchCollection(patches_col, facecolor="#7f8c8d", edgecolor="#2c3e50", lw=0.8))
        ax.add_collection(PatchCollection(patches_beam, facecolor="#d35400", edgecolor="#2c3e50", lw=0.8, alpha=0.9))
        # Ground line
        ax.axhline(0.0, color="#1e272e", lw=2.0)
        ax.fill_between([-0.8, 5.4], -0.35, 0.0, color="#dcdde1", hatch="///", edgecolor="#7f8fa6", lw=0.0)
        ax.set_xlim(-0.5, 5.2)
        ax.set_ylim(-0.3, 2.8)
        ax.set_aspect("equal")
        ax.set_title(f"t = {t_arr[idx]:.2f} s  |  sep={res['n_sep'][idx]}, con={res['n_con'][idx]}", fontsize=10)
        ax.grid(True, alpha=0.25)

    fig.suptitle("Test 5: 2D AEM Portal Frame — Sudden Right-Column Removal, Separation & Ground Collision", fontsize=12, fontweight="bold")
    fig.tight_layout()
    out_path = OUT_DIR / "phase0_portal_collapse.png"
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    return out_path


def main() -> None:
    test_0_kinematics_and_tangent()
    t1 = test_1_elastic_cantilever()
    t2 = test_2_rubber_beam()
    t3 = test_3_euler_buckling()
    t4 = test_4_contact_rebound()
    t5 = test_5_portal_collapse()
    test_6_apegmsh_dual_mesh_proof()

    p1 = plot_benchmarks(t1, t2, t3, t4)
    p2 = plot_portal_collapse(t5)
    print(f"\nSaved plots:\n  {p1}\n  {p2}")
    print("\nALL PHASE 0 TESTS PASSED!")


if __name__ == "__main__":
    main()
