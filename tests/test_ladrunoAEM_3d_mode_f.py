"""Phase 4c Mode-F 3D SE(3) explicit AEM test suite (LadrunoAEMPattern3D).

Verifies:
  1. Dzhanibekov / tennis-racket symplectic tumbling on T*SO(3):
     spatial angular momentum conservation (< 1e-10), symplectic kinetic energy
     conservation (< 1e-5), repeated intermediate-axis flips, and reset determinism.
  2. 3D Z-up ground drop & Walton-Braun hysteretic rebound r = 1/sqrt(n).
  3. 3D aligned cube-cube SAT 4-point contact manifold (zero pass-through,
     zero spurious rotation, exact energy conservation).
  4. 3D RC space-frame sudden corner-column removal collapse:
     dynamic relaxation (-noDamage) -> removeBlock -> biaxial/torsional 3D
     collapse + ground impact -> Contract 2 `.ladruno` (SPATIAL_DIM=3) export
     validated against `aem_contracts.validate_aem_results`.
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
if str(DIST_BIN) not in sys.path:
    sys.path.insert(0, str(DIST_BIN))
if str(Path(__file__).resolve().parent) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parent))

os.environ.setdefault("LADRUNO_OPENSEES_QUIET", "1")
import opensees as ops  # noqa: E402
import aem_contracts as ac  # noqa: E402


def test_mode_f_3d_dzhanibekov_symplectic_tumbling():
    """Asymmetric 3D block spinning near intermediate axis flips periodically
    while conserving spatial angular momentum L and rotational KE symplectically."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)

    ops.aem(
        "init", 1,
        "-nf", 0.0, "-sf", 0.0,
        "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", 0.0, 0.0, 0.0,
    )
    # Asymmetric box: dx=0.8 (smallest Jx), dy=0.4 (intermediate Jy), dz=0.2 (largest Jz)
    #Wait: Jx = m*(dy^2+dz^2)/12 = m*0.20/12 (min), Jy = m*(dx^2+dz^2)/12 = m*0.68/12 (mid),
    #      Jz = m*(dx^2+dy^2)/12 = m*0.80/12 (max). Spin mainly about Y (intermediate)!
    ops.aem(
        "block", 0, 2400.0,
        "-box", 0.0, 0.0, 0.0, 0.8, 0.4, 0.2,
        "-vel", 0.0, 0.0, 0.0, 0.05, 8.0, 0.02,
    )

    L0 = np.asarray(ops.aem("info", "angularMomentum"), dtype=float)
    L0_norm = float(np.linalg.norm(L0))
    ke0 = float(ops.aem("info", "kineticEnergy"))
    assert L0_norm > 0.0 and ke0 > 0.0

    dt = 1.0e-3
    flips = 0
    prev_wy_sign = 1.0
    max_dL = 0.0
    max_dKE = 0.0

    for _ in range(120):
        assert ops.aem("analyze", 100, dt) == 0  # 0.1 s per chunk -> 12 s total
        L = np.asarray(ops.aem("info", "angularMomentum"), dtype=float)
        ke = float(ops.aem("info", "kineticEnergy"))
        max_dL = max(max_dL, float(np.linalg.norm(L - L0)) / L0_norm)
        max_dKE = max(max_dKE, abs(ke - ke0) / ke0)

        # Compute body-frame omega_y from versor & spatial velocity
        qv = np.asarray(ops.aem("blockData", "versor", 0), dtype=float)
        vel = np.asarray(ops.aem("blockData", "vel", 0), dtype=float)
        w_sp = vel[3:6]
        w, x, y, z = qv
        # Second column of R is body +Y axis in world frame
        e2 = np.array([2.0 * (x * y - w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z + w * x)])
        wy_body = float(np.dot(e2, w_sp))
        if abs(wy_body) > 4.0:
            sgn = 1.0 if wy_body > 0.0 else -1.0
            if sgn != prev_wy_sign:
                flips += 1
                prev_wy_sign = sgn

    assert flips >= 4, f"Expected >= 4 Dzhanibekov flips in 12 s, got {flips}"
    assert max_dL < 1.0e-10, f"Spatial angular momentum drifted: {max_dL:.3e}"
    assert max_dKE < 1.0e-5, f"Symplectic rotational KE drifted: {max_dKE:.3e}"
    # R4-9: energyResidual subtracts initial KE0, so a torque-free top reports ~0 residual
    er = float(ops.aem("info", "energyResidual"))
    assert abs(er) < 1.0e-4 * ke0, f"Torque-free top energyResidual left out KE0: {er:.4e} (KE0={ke0:.2f})"

    # Verify reset determinism by actually re-running a chunk and comparing trajectory
    ops.aem("reset")
    L_reset = np.asarray(ops.aem("info", "angularMomentum"), dtype=float)
    assert np.allclose(L_reset, L0, atol=1e-12, rtol=1e-12)
    assert ops.aem("analyze", 500, dt) == 0
    qv_run1 = np.asarray(ops.aem("blockData", "versor", 0), dtype=float)
    ops.aem("reset")
    assert ops.aem("analyze", 500, dt) == 0
    qv_run2 = np.asarray(ops.aem("blockData", "versor", 0), dtype=float)
    assert np.allclose(qv_run1, qv_run2, atol=1e-14, rtol=1e-14)
    ops.wipe()


@pytest.mark.parametrize("rebound_n,expected_r", [(1.0, 1.0), (4.0, 0.5), (9.0, 1.0 / 3.0)])
def test_mode_f_3d_ground_rebound_walton_braun(rebound_n: float, expected_r: float):
    """3D cube dropped onto Z=0 ground plane reproduces ELS r = 1/sqrt(n)."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)

    ops.aem(
        "init", 1,
        "-nf", 2.0e-3, "-sf", 0.0,
        "-ground", 0.0, 20.0e9, 0.0, rebound_n,
        "-groundAxis", 2,
        "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", 0.0, 0.0, -9.81,
    )
    h0 = 0.5
    ops.aem(
        "block", 0, 2400.0,
        "-box", 0.0, 0.0, h0 + 0.2, 0.4, 0.4, 0.4,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", rebound_n,
    )

    dt = 5.0e-5
    hit = False
    z_peak = 0.0
    for _ in range(300):
        assert ops.aem("analyze", 50, dt) == 0
        nc = int(ops.aem("info", "lastContacts"))
        if nc > 0:
            hit = True
        c = ops.aem("blockData", "centroid", 0)
        v = ops.aem("blockData", "vel", 0)
        z_bot = c[2] - 0.2
        if hit and nc == 0:
            if z_bot > z_peak:
                z_peak = z_bot
            if v[2] < 0.0 and z_peak > 0.01:
                break

    r_num = math.sqrt(max(z_peak, 0.0) / h0)
    assert abs(r_num - expected_r) < 0.015, f"n={rebound_n}: r_num={r_num:.4f} vs {expected_r:.4f}"
    disp = np.asarray(ops.aem("blockData", "disp", 0), dtype=float)
    assert np.linalg.norm(disp[3:6]) < 1e-12
    assert int(ops.aem("info", "peakContacts")) == 4
    ops.wipe()


def test_mode_f_3d_cube_cube_sat_face_impact_no_pass_through():
    """Aligned equal-height 3D cubes sliding along +X collide cleanly on a
    4-point SAT contact manifold with zero pass-through and zero spurious torque."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)

    b = 0.4
    ops.aem(
        "init", 1,
        "-nf", 1.0e-2, "-sf", 0.0,
        "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", 20.0, 0.0, 0.0,
    )
    ops.aem(
        "block", 0, 2400.0,
        "-boxMinMax", 0.0, 0.0, 0.0, b, b, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
    )
    ops.aem(
        "block", 1, 2400.0,
        "-boxMinMax", b + 0.01, 0.0, 0.0, 2.0 * b + 0.01, b, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
    )
    ops.aem("fix", 1, 1, 1, 1, 1, 1, 1)

    dt = 2.0e-5
    assert ops.aem("analyze", 4000, dt) == 0

    disp = np.asarray(ops.aem("blockData", "disp", 0), dtype=float)
    assert disp[0] < 0.012, f"3D aligned cube passed through fixed cube: ux={disp[0]:.4f} m"
    assert disp[0] > -0.002
    assert abs(disp[1]) < 1e-12 and abs(disp[2]) < 1e-12
    assert np.linalg.norm(disp[3:6]) < 1e-12
    assert int(ops.aem("info", "peakContacts")) == 4

    gw = float(ops.aem("info", "gravityWork"))
    er = float(ops.aem("info", "energyResidual"))
    assert abs(er) < 1e-4 * max(abs(gw), 1.0)
    ops.wipe()


def test_mode_f_3d_rc_frame_column_removal_collapse_and_contract2(tmp_path):
    """3D L-shaped RC corner frame (2 columns + 2 orthogonal beams meeting at a
    corner joint) under sudden corner-column removal:
      - Dynamic relaxation (-noDamage) reaches static gravity equilibrium
      - Sudden column removal triggers 3D biaxial bending + torsion + fracture
      - Detached debris tumbles onto Z=0 ground plane with energy balance < 1e-4
      - Exported Contract 2 `.ladruno` (SPATIAL_DIM=3) passes `validate_aem_results`."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)

    b = 0.4
    rho = 2400.0
    ops.aem(
        "init", 1,
        "-nf", 5.0e-3, "-sf", 1.0e-3,
        "-ground", 0.0, 20.0e9, 0.6, 6.0,
        "-groundAxis", 2,
        "-visc", 0.15, "-stiffDamp", 0.0, "-massDamp", 0.2,
        "-gravity", 0.0, 0.0, -9.81,
    )

    # 3D 2-column + cantilevered L-beam structure (Z-up):
    #   Col A at (0, 0, iz=0..4)  [fixed base]
    #   Beam X along (ix=0..5, 0, iz=4) [heavy roof slab mass -> 6*rho]
    #   Orthogonal Beam Y at (ix=5, iy=1..3, iz=4) [creates 3D torsion on Beam X!]
    #   Corner column B at (5, 0, iz=0..3) [present during relax, REMOVED suddenly!]
    cells = sorted(set(
        [(0, 0, iz) for iz in range(5)]
        + [(5, 0, iz) for iz in range(4)]
        + [(ix, 0, 4) for ix in range(6)]
        + [(5, iy, 4) for iy in range(1, 4)]
    ))
    c2b: dict[tuple[int, int, int], int] = {}
    for bid, (ix, iy, iz) in enumerate(cells):
        blk_rho = rho * 6.0 if iz == 4 else rho
        ops.aem(
            "block", bid, blk_rho,
            "-boxMinMax", ix * b, iy * b, iz * b, (ix + 1) * b, (iy + 1) * b, (iz + 1) * b,
            "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.6, "-reboundN", 6.0,
        )
        c2b[(ix, iy, iz)] = bid

    ops.aem("fix", c2b[(0, 0, 0)], 1, 1, 1, 1, 1, 1)
    ops.aem("fix", c2b[(5, 0, 0)], 1, 1, 1, 1, 1, 1)

    A_bar = 1.0e-4
    cov = 0.05
    conc_args = [
        "-concrete", 1.2e6, 25.0e6, 0.002, 0.005, 1.8e6, 0.65, 0.2, 0.04, 0.0015,
        "-gf", 120.0, "-wSep", 0.016,
    ]
    rb_tail = [200.0e9, 77.0e9, 350.0e6, 420.0e6, 0.005, 0.035, 0.25, 0.2]

    for (ix, iy, iz), bi in sorted(c2b.items()):
        # +X face
        if (ix + 1, iy, iz) in c2b:
            bj = c2b[(ix + 1, iy, iz)]
            fc = [(ix + 1) * b, (iy + 0.5) * b, (iz + 0.5) * b]
            rb_args = []
            for sy in (-0.5 * b + cov, 0.5 * b - cov):
                for sz in (-0.5 * b + cov, 0.5 * b - cov):
                    rb_args.extend(["-rebar", fc[0], fc[1] + sy, fc[2] + sz, A_bar, 1.0, 0.0, 0.0, *rb_tail])
            ops.aem("interface", bi, bj, *fc, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, b, b, 3, 3,
                    "-E", 20.0e9, "-G", 8.3e9, *conc_args, *rb_args)
        # +Y face
        if (ix, iy + 1, iz) in c2b:
            bj = c2b[(ix, iy + 1, iz)]
            fc = [(ix + 0.5) * b, (iy + 1) * b, (iz + 0.5) * b]
            rb_args = []
            for sx in (-0.5 * b + cov, 0.5 * b - cov):
                for sz in (-0.5 * b + cov, 0.5 * b - cov):
                    rb_args.extend(["-rebar", fc[0] + sx, fc[1], fc[2] + sz, A_bar, 0.0, 1.0, 0.0, *rb_tail])
            ops.aem("interface", bi, bj, *fc, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, b, b, 3, 3,
                    "-E", 20.0e9, "-G", 8.3e9, *conc_args, *rb_args)
        # +Z face
        if (ix, iy, iz + 1) in c2b:
            bj = c2b[(ix, iy, iz + 1)]
            fc = [(ix + 0.5) * b, (iy + 0.5) * b, (iz + 1) * b]
            rb_args = []
            for sx in (-0.5 * b + cov, 0.5 * b - cov):
                for sy in (-0.5 * b + cov, 0.5 * b - cov):
                    rb_args.extend(["-rebar", fc[0] + sx, fc[1] + sy, fc[2], A_bar, 0.0, 0.0, 1.0, *rb_tail])
            ops.aem("interface", bi, bj, *fc, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, b, b, 3, 3,
                    "-E", 20.0e9, "-G", 8.3e9, *conc_args, *rb_args)

    dt_crit = float(ops.aem("criticalTimeStep"))
    assert 1.0e-5 < dt_crit < 2.0e-4
    dt = min(0.45 * dt_crit, 4.0e-5)

    # 1. Dynamic relaxation under gravity with intact corner column (-noDamage)
    steps_rel = int(ops.aem("relax", 40000, dt, "-tol", 1.0e-3, "-noDamage"))
    assert steps_rel > 0
    assert int(ops.aem("info", "numSeparated")) == 0

    # 2. Sudden corner column removal (remove all 4 blocks of Col B)
    for iz in range(4):
        ops.aem("removeBlock", c2b[(5, 0, iz)])

    # 3. Export Contract 2 3D .ladruno and simulate 0.90 s collapse + ground impact
    out_path = tmp_path / "frame3d_collapse.ladruno"
    n_steps = int(round(0.90 / dt))
    every = max(1, n_steps // 30)
    ops.aem("output", "-file", str(out_path), "-every", every, "-compress", 1)
    assert ops.aem("analyze", n_steps, dt) == 0
    ops.aem("output", "-close")

    # Verify real 3D collapse: torsional rotation (rx != 0), separation, ground contact, energy balance
    n_sep = int(ops.aem("info", "numSeparated"))
    peak_con = int(ops.aem("info", "peakContacts"))
    assert n_sep >= 5  # 4 removed-col interfaces + at least 1 fractured beam/joint face
    assert peak_con >= 4  # detached wing hits Z=0 ground plane

    wing_tip_disp = np.asarray(ops.aem("blockData", "disp", c2b[(5, 3, 4)]), dtype=float)
    assert wing_tip_disp[2] < -1.0, f"Expected 3D wing tip to fall > 1.0 m, got uz={wing_tip_disp[2]:.3f}"
    # Wing tip tumbles in 3D and settles on Z=0 with substantial yaw (|rot| > 0.2 rad);
    # mid-collapse biaxial/torsional tumble (rx, ry) is verified on the recorded trajectory below.
    assert float(np.linalg.norm(wing_tip_disp[3:6])) > 0.20

    gw = float(ops.aem("info", "gravityWork"))
    er = float(ops.aem("info", "energyResidual"))
    assert gw > 10.0e3
    assert abs(er) / abs(gw) < 1.0e-4, f"3D collapse energy residual too large: {er} / {gw}"

    # 4. Validate Contract 2 3D .ladruno against executable spec + R4-9 file-only energy closure
    problems = ac.validate_aem_results(str(out_path))
    assert problems == [], f"3D Contract 2 validation failed: {problems}"
    import h5py
    with h5py.File(out_path, "r") as f:
        rb = f["MODEL_STAGE[0]/RESULTS/ON_AEM_BLOCKS"]
        disp_hist = np.asarray(rb["DISPLACEMENT"][...], dtype=float)
        wt_hist = disp_hist[:, c2b[(5, 3, 4)], :]
        # Genuine 3D biaxial + torsional tumble during collapse before flat ground settlement
        assert float(np.max(np.abs(wt_hist[:, 3]))) > 0.05
        assert float(np.max(np.abs(wt_hist[:, 4]))) > 0.50
        en = np.asarray(rb["ENERGY"][...], dtype=float)
        eb = np.asarray(rb["ENERGY_BALANCE"][...], dtype=float)
        # (kinetic - initialKE) + internal + contactWork + dampingWork + removedEnergy - gravityWork == residual
        closed_res = (en[-1, 0] - eb[-1, 2]) + en[-1, 1] + en[-1, 3] + eb[-1, 0] + eb[-1, 1] - en[-1, 2]
        assert abs(closed_res - eb[-1, 3]) < 1.0e-9
        assert abs(closed_res) / abs(en[-1, 2]) < 1.0e-4
    ops.wipe()


def test_mode_f_3d_partial_rotational_fixity_conserves_energy():
    """R4-1 regression: non-spherical 0.8x0.4x0.2 box with rz fixed only and
    w0=(5, 3, 0) under zero torque over 10 s must conserve KE and keep |wz| < 1e-12."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.aem(
        "init", 1,
        "-nf", 0.0, "-sf", 0.0,
        "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", 0.0, 0.0, 0.0,
    )
    ops.aem(
        "block", 0, 2400.0,
        "-box", 0.0, 0.0, 0.0, 0.8, 0.4, 0.2,
        "-vel", 0.0, 0.0, 0.0, 5.0, 3.0, 0.0,
    )
    ops.aem("fix", 0, 1, 1, 1, 0, 0, 1)  # rz fixed only!

    ke0 = float(ops.aem("info", "kineticEnergy"))
    assert ke0 > 10.0

    dt = 1.0e-3
    max_dke = 0.0
    max_wz = 0.0
    for _ in range(100):
        assert ops.aem("analyze", 100, dt) == 0  # 10 s total
        ke = float(ops.aem("info", "kineticEnergy"))
        vel = np.asarray(ops.aem("blockData", "vel", 0), dtype=float)
        max_dke = max(max_dke, abs(ke - ke0) / ke0)
        max_wz = max(max_wz, abs(float(vel[5])))

    assert max_dke < 1.0e-4, f"R4-1 partial fixity KE drifted: {max_dke:.3e}"
    assert max_wz < 1.0e-12, f"R4-1 fixed wz leaked: {max_wz:.3e}"
    er = float(ops.aem("info", "energyResidual"))
    assert abs(er) / ke0 < 1.0e-4
    ops.wipe()


@pytest.mark.parametrize("yaw_deg", [1.0, 5.0, 10.0, 15.0, 30.0, 45.0])
def test_mode_f_3d_yawed_cube_drop_centered_manifold(yaw_deg: float):
    """R5-2 / R4-3 regression: 1, 5, 10, 15, 30, and 45 deg yawed cube-on-cube face
    drops use exact dual-area full-polygon weighting so contact stays centered with
    zero spurious wobble at every yaw angle."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    b = 0.4
    ops.aem(
        "init", 1,
        "-nf", 5.0e-3, "-sf", 0.0,
        "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", 0.0, 0.0, -9.81,
    )
    ops.aem(
        "block", 0, 2400.0,
        "-box", 0.0, 0.0, 0.2, b, b, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
    )
    ops.aem("fix", 0, 1, 1, 1, 1, 1, 1)
    # Give top cube initial yaw via brief torque-free spin before dropping onto base cube
    yaw_rad = math.radians(yaw_deg)
    ops.aem(
        "block", 1, 2400.0,
        "-box", 0.0, 0.0, 0.6 + 0.05, b, b, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
        "-vel", 0.0, 0.0, 0.0, 0.0, 0.0, yaw_rad / 0.1,
    )
    # At t = 0.1 s, free-fall dz = 0.5*9.81*0.01 = 0.04905 m -> contacts right near yaw_deg!
    dt = 2.0e-5
    assert ops.aem("analyze", 9000, dt) == 0  # 0.18 s (through impact + rebound)
    vel = np.asarray(ops.aem("blockData", "vel", 1), dtype=float)
    w_xy = math.hypot(float(vel[3]), float(vel[4]))
    assert int(ops.aem("info", "peakContacts")) == 8
    assert w_xy < 1.0e-10, f"R5-2/R4-3 yaw={yaw_deg} deg induced wobble |w_xy|={w_xy:.3e}"
    ops.wipe()


def test_mode_f_3d_tilted_drop_continuous_contact():
    """R4-2 regression in 3D: slight tilt (0.002 rad) elastic cube drop onto a
    fixed cube conserves energy across 1 -> 2 -> 4 -> 2 -> 1 point transitions."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    b = 0.4
    ops.aem(
        "init", 1,
        "-nf", 2.0e-3, "-sf", 0.0,
        "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", 0.0, 0.0, -9.81,
    )
    ops.aem(
        "block", 0, 2400.0,
        "-box", 0.0, 0.0, 0.2, b, b, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
    )
    ops.aem("fix", 0, 1, 1, 1, 1, 1, 1)
    # Spin gently about X so block arrives at ~0.002 rad tilt on impact
    ops.aem(
        "block", 1, 2400.0,
        "-box", 0.0, 0.0, 0.6 + 0.02, b, b, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
        "-vel", 0.0, 0.0, 0.0, 0.03, 0.0, 0.0,
    )
    dt = 2.0e-5
    assert ops.aem("analyze", 10000, dt) == 0  # 0.20 s through impact + bounce
    assert int(ops.aem("info", "peakContacts")) >= 2
    gw = float(ops.aem("info", "gravityWork"))
    ke = float(ops.aem("info", "kineticEnergy"))
    er = float(ops.aem("info", "energyResidual"))
    e_scale = max(abs(gw), abs(ke), 30.0)
    assert abs(er) / e_scale < 1.0e-4, f"R4-2 3D tilted drop energy drift: {er:.4e} / {e_scale:.2f}"
    ops.wipe()


def test_mode_f_3d_crush_offset_ref_flip_no_energy_spike():
    """R5-1 live regression in 3D: crushing a concrete interface while block 1 has a
    tiny angular velocity (~0.1 rad/s -> ~1e-4 rad tilt across separation) flips SAT
    ref/inc; the canonical pair crush offset must prevent a kn*maxPen energy spike."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    b = 0.4
    rho = 2400.0
    ops.aem(
        "init", 1,
        "-nf", 1.0e-2, "-sf", 0.0,
        "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", 0.0, 0.0, -2000.0,  # m*g = 307 kN >> fc*A = 80 kN -> crushes cleanly past 2.5*eps_cu
    )
    ops.aem(
        "block", 0, rho,
        "-box", 0.0, 0.0, 0.2, b, b, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
    )
    ops.aem("fix", 0, 1, 1, 1, 1, 1, 1)
    ops.aem(
        "block", 1, rho,
        "-box", 0.0, 0.0, 0.6, b, b, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
        "-vel", 0.0, 0.0, 0.0, 0.1, -0.05, 0.0,
    )
    ops.aem(
        "interface", 0, 1,
        0.0, 0.0, 0.4, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, b, b, 2, 2,
        "-E", 20.0e9, "-G", 8.3e9,
        "-concrete", 0.5e6, 0.5e6, 0.0005, 0.002, 0.5e6, 0.0, 0.0, 0.1, 0.001,
    )
    dt = 1.0e-5
    assert ops.aem("analyze", 900, dt) == 0
    assert int(ops.aem("info", "numSeparated")) == 1
    gw = float(ops.aem("info", "gravityWork"))
    ke = float(ops.aem("info", "kineticEnergy"))
    er = float(ops.aem("info", "energyResidual"))
    # An un-offset kn*2mm spike injects > 150 J of spurious kinetic energy (er >> 0)
    e_scale = max(abs(gw), abs(ke), 100.0)
    assert abs(er) / e_scale < 0.01, f"R5-1 3D crush handoff energy spike: er={er:.3e}, gw={gw:.3e}, ke={ke:.3e}"
    ops.wipe()
