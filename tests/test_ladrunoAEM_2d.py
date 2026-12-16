"""
Live OpenSees (Ladruno fork) verification suite for 2D AEM:
  - Mode A: `element LadrunoAEMInterface2D` (ELE_TAG 33027)
      * Rigid-body invariance, spring-count rotational stiffness law -1/(2n)^2
      * Elastic cantilever vs Timoshenko
      * Meguro & Tagel-Din (2002) 12 m rubber beam (corot + K_G vs no-K_G parity & iter speedup)
      * Meguro & Tagel-Din (2002) Euler column buckling & post-buckling via DisplacementControl
      * Concrete cracking + Mohr-Coulomb + rebar rupture + separation response channels
      * Fail-closed parser checks on unknown tokens / degenerate geometry
  - Mode F: `aem` LoadPattern-hosted explicit collapse engine (PATTERN_TAG 33028)
      * ELS §6.4 drop-and-rebound (r = 1/sqrt(n) across n = 1, 2, 4, 9)
      * Full 22-block 2D RC portal frame sudden right-column removal -> separation -> collision
      * `aem reset` determinism & fail-closed parser checks
"""

from __future__ import annotations

import math
import os
import sys
from pathlib import Path

import numpy as np
import pytest

pytestmark = pytest.mark.zone_a

# Always load the freshly built worktree dist\bin\opensees.pyd (never a stale system install)
REPO_ROOT = Path(__file__).resolve().parent.parent
DIST_BIN = REPO_ROOT / "dist" / "bin"
if DIST_BIN.exists():
    os.environ["LADRUNO_OPENSEES_QUIET"] = "1"
    if hasattr(os, "add_dll_directory"):
        os.add_dll_directory(str(DIST_BIN))
    if str(DIST_BIN) not in sys.path:
        sys.path.insert(0, str(DIST_BIN))

import opensees as ops


# ---------------------------------------------------------------------------
# Mode A: LadrunoAEMInterface2D (OpenSees Element, implicit + explicit)
# ---------------------------------------------------------------------------

def _build_mode_a_rect_grid(
    nx: int,
    ny: int,
    lx: float,
    ly: float,
    thickness: float,
    E: float,
    G: float,
    n_springs: int = 10,
    corot: bool = True,
    include_kg: bool = True,
) -> np.ndarray:
    """Create a 2D structured nx x ny rigid-block grid using Mode-A LadrunoAEMInterface2D."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    dx = lx / nx
    dy = ly / ny
    grid = np.empty((nx, ny), dtype=int)
    ntag = 1
    for ix in range(nx):
        for iy in range(ny):
            cx = (ix + 0.5) * dx
            cy = (iy + 0.5) * dy
            ops.node(ntag, cx, cy)
            grid[ix, iy] = ntag
            ntag += 1

    extra = []
    if not corot:
        extra.append("-noCorot")
    if not include_kg:
        extra.append("-noKg")

    etag = 1
    # Vertical interfaces
    for ix in range(nx - 1):
        for iy in range(ny):
            xf = (ix + 1) * dx
            ya, yb = iy * dy, (iy + 1) * dy
            ops.element(
                "LadrunoAEMInterface2D", etag,
                int(grid[ix, iy]), int(grid[ix + 1, iy]),
                xf, ya, xf, yb, thickness, n_springs,
                "-E", E, "-G", G, *extra,
            )
            etag += 1
    # Horizontal interfaces
    for ix in range(nx):
        for iy in range(ny - 1):
            yf = (iy + 1) * dy
            xa, xb = ix * dx, (ix + 1) * dx
            ops.element(
                "LadrunoAEMInterface2D", etag,
                int(grid[ix, iy]), int(grid[ix, iy + 1]),
                xa, yf, xb, yf, thickness, n_springs,
                "-E", E, "-G", G, *extra,
            )
            etag += 1
    return grid


def test_mode_a_spring_count_law_and_cantilever():
    E = 21.0e9
    G = E / 2.0
    T = 0.25
    b = 1.0
    kr_exact = E * T * (b ** 2) / 12.0

    # Verify -1/(2n)^2 exact rotational stiffness error law via unit moment on 2-block interface
    for ns in (2, 4, 6, 10, 20):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.5, 0.5)
        ops.node(2, 1.5, 0.5)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 1, 1, 0)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            1.0, 0.0, 1.0, 1.0, T, ns,
            "-E", E, "-G", 0.0, "-noCorot",
        )
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 0.0, 0.0, 1.0e6)
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.integrator("LoadControl", 1.0)
        ops.algorithm("Linear")
        ops.analysis("Static")
        assert ops.analyze(1) == 0
        th = ops.nodeDisp(2, 3)
        kr_num = 1.0e6 / th
        err_pct = (kr_num / kr_exact - 1.0) * 100.0
        ana_pct = -(1.0 / (ns ** 2)) * 100.0
        assert abs(err_pct - ana_pct) < 1e-8

    # Elastic cantilever 24x4 vs Timoshenko
    nx, ny = 24, 4
    L_tot, h, P = 6.0, 1.0, 10.0e3
    grid = _build_mode_a_rect_grid(nx, ny, L_tot, h, T, E, G, n_springs=10, corot=False)
    for iy in range(ny):
        ops.fix(int(grid[0, iy]), 1, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for iy in range(ny):
        ops.load(int(grid[nx - 1, iy]), 0.0, -P / ny, 0.0)
    ops.system("BandGeneral")
    ops.numberer("RCM")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Linear")
    ops.analysis("Static")
    assert ops.analyze(1) == 0

    u_tip = float(np.mean([ops.nodeDisp(int(grid[nx - 1, iy]), 2) for iy in range(ny)]))
    L_cc = (nx - 1.0) * (L_tot / nx)
    I_sec = T * h ** 3 / 12.0
    u_timo = -(P * L_cc ** 3 / (3.0 * E * I_sec) + P * L_cc / ((5.0 / 6.0) * G * T * h))
    assert abs((u_tip - u_timo) / u_timo) < 0.02


def test_mode_a_large_disp_rubber_beam_and_kg_parity():
    L, h, T, E = 12.0, 1.0, 1.0, 210.0e6
    G = E / 2.0
    nx, ny = 24, 2
    P_max = 2.0e6

    def run_beam(include_kg: bool):
        grid = _build_mode_a_rect_grid(nx, ny, L, h, T, E, G, n_springs=8, corot=True, include_kg=include_kg)
        ops.fix(int(grid[0, 0]), 1, 1, 0)
        ops.fix(int(grid[nx - 1, 0]), 0, 1, 0)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(int(grid[nx // 2 - 1, ny - 1]), 0.0, -0.5 * P_max, 0.0)
        ops.load(int(grid[nx // 2, ny - 1]), 0.0, -0.5 * P_max, 0.0)
        ops.system("BandGeneral")
        ops.numberer("RCM")
        ops.constraints("Plain")
        ops.test("NormUnbalance", 1.0e-5, 120)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0 / 15.0)
        ops.analysis("Static")
        assert ops.analyze(15) == 0
        mid_uy = ops.nodeDisp(int(grid[nx // 2, 0]), 2)
        rol_ux = ops.nodeDisp(int(grid[nx - 1, 0]), 1)
        return mid_uy, rol_ux

    uy_kg, ux_kg = run_beam(include_kg=True)
    uy_no, ux_no = run_beam(include_kg=False)

    # Matches Phase 0 Python oracle: mid uy ~ -2.983 m, roller pull-in ~ -1.576 m
    assert abs(uy_kg - (-2.983)) < 0.01
    assert abs(ux_kg - (-1.5756)) < 0.01
    # Exact equilibrium parity between K_M+K_G and K_M-only
    assert abs(uy_kg - uy_no) < 1e-6
    assert abs(ux_kg - ux_no) < 1e-6


def test_mode_a_euler_buckling_and_post_buckling():
    L, h, T, E = 10.0, 0.4, 0.4, 200.0e9
    G = E / 2.6
    ny = 25
    grid = _build_mode_a_rect_grid(1, ny, h, L, T, E, G, n_springs=10, corot=True, include_kg=True)
    ops.fix(int(grid[0, 0]), 1, 1, 1)
    top = int(grid[0, ny - 1])

    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(top, 0.002e6, -1.0e6, 0.0)  # 0.2% lateral imperfection, unit = 1 MN

    ops.system("BandGeneral")
    ops.numberer("RCM")
    ops.constraints("Plain")
    ops.test("NormUnbalance", 1.0e-4, 60)
    ops.algorithm("Newton")
    ops.integrator("DisplacementControl", top, 1, 0.1)
    ops.analysis("Static")

    L_eff = (ny - 1.0) * (L / ny)
    P_euler = (math.pi ** 2) * E * (T * h ** 3 / 12.0) / (4.0 * L_eff ** 2)

    p_at_05 = None
    for step in range(1, 41):
        assert ops.analyze(1) == 0
        ux = ops.nodeDisp(top, 1)
        P_cur = ops.getTime() * 1.0e6
        if step == 5:
            p_at_05 = P_cur
    p_final = ops.getTime() * 1.0e6

    assert p_at_05 is not None
    assert 0.95 <= (p_at_05 / P_euler) <= 1.04
    assert p_final > p_at_05  # elastica post-buckling hardening


def test_mode_a_concrete_separation_and_responses():
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 1.0, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.fix(2, 0, 1, 1)
    ops.element(
        "LadrunoAEMInterface2D", 1, 1, 2,
        0.5, -0.5, 0.5, 0.5, 0.25, 4,
        "-E", 25.0e9, "-G", 10.0e9,
        "-concrete", 2.0e6, 30.0e6, 0.002, 0.005, 3.0e6, 0.7, 0.2, 0.05, 0.002,
    )
    # Drive node 2 via prescribed sp (Transformation) so post-separation K=0 stays well-posed
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, 0.07)

    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormUnbalance", 1.0e-6, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0 / 7.0)  # 0.01 m/step -> crosses eps_sep=0.05 at step 5
    ops.analysis("Static")

    assert ops.analyze(1) == 0
    assert ops.eleResponse(1, "separated")[0] == 0.0
    assert ops.eleResponse(1, "damage")[0] > 0.0
    assert abs(ops.eleResponse(1, "crackWidth")[0] - 0.01) < 1e-9

    # Push past separation strain (u = 0.06 m > 0.05 m)
    assert ops.analyze(6) == 0
    assert ops.eleResponse(1, "separated")[0] == 1.0
    assert ops.eleResponse(1, "damage")[0] == 1.0
    forces = ops.eleResponse(1, "forces")
    assert max(abs(x) for x in forces) < 1e-10


def test_mode_a_dynamic_rayleigh_and_explicit():
    """Verify Mode-A LadrunoAEMInterface2D under transient Rayleigh damping and explicit dynamics."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 1.0, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.mass(2, 1000.0, 1000.0, 200.0)
    ops.element(
        "LadrunoAEMInterface2D", 1, 1, 2,
        0.5, -0.5, 0.5, 0.5, 0.25, 6,
        "-E", 25.0e9, "-G", 10.0e9,
    )
    ops.rayleigh(0.0, 1.0e-4, 0.0, 0.0)  # betaK != 0 Rayleigh regression check
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, -50.0e3, 0.0)

    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormUnbalance", 1.0e-6, 20)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    assert ops.analyze(20, 1.0e-3) == 0
    assert ops.nodeDisp(2, 2) < 0.0


# ---------------------------------------------------------------------------
# Mode F: `aem` LoadPattern-Hosted Explicit Collapse Engine
# ---------------------------------------------------------------------------

def test_mode_f_els_rebound_law():
    g_acc = 9.81
    h0 = 2.0
    sz = 0.4
    T = 0.4
    rho = 2400.0
    dt = 5.0e-5

    for n_reb in (1.0, 2.0, 4.0, 9.0):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.aem(
            "init", 1,
            "-nf", 5.0e-3, "-sf", 5.0e-4,
            "-ground", 0.0, 25.0e9, 0.5, n_reb,
            "-visc", 0.0, "-gravity", 0.0, -g_acc,
        )
        ops.aem(
            "block", 0, T, rho,
            "-verts", 4,
            -sz / 2, h0, sz / 2, h0, sz / 2, h0 + sz, -sz / 2, h0 + sz,
            "-E", 25.0e9, "-G", 10.0e9, "-mu", 0.5, "-reboundN", n_reb,
        )

        # Sample in chunks of 50 steps so we capture exact min impact & peak rebound
        n_chunks = int(round(1.4 / (50 * dt)))
        y_hist = [h0]
        for _ in range(n_chunks):
            assert ops.aem("analyze", 50, dt) == 0
            d0 = ops.aem("blockData", "disp", 0)
            y_hist.append(h0 + d0[1])

        y_arr = np.array(y_hist)
        i_imp = int(np.argmin(y_arr[: len(y_arr) // 2 + 20]))
        h1 = float(np.max(y_arr[i_imp:]))
        d_max = max(-float(y_arr[i_imp]), 0.0)
        r_num = math.sqrt(max(h1 + ((n_reb - 1.0) / n_reb) * d_max, 0.0) / (h0 + d_max))
        r_exact = 1.0 / math.sqrt(n_reb)
        err_pct = abs(r_num - r_exact) / r_exact * 100.0
        assert err_pct < 0.8, f"n={n_reb}: r_num={r_num:.4f} vs {r_exact:.4f} ({err_pct:.2f}%)"


def test_mode_f_portal_frame_sudden_column_removal_collapse():
    """2D RC portal-frame collapse regression & drift detector.

    The frozen ``tests/golden/aem2d_portal_collapse.npz`` snapshot is a
    deterministic drift detector generated from ``opensees.pyd`` (not an
    independent oracle); physical invariants (non-interpenetration < 10 mm,
    energy closure < 1e-4, resting tip height, reset determinism) are checked
    independently below.
    """
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)

    b_size = 0.4
    T = 0.3
    rho = 2400.0
    ops.aem(
        "init", 1,
        "-nf", 2.0e-3, "-sf", 5.0e-4,
        "-ground", 0.0, 20.0e9, 0.6, 6.0,
        "-visc", 0.15, "-stiffDamp", 2.0e-5, "-massDamp", 0.0,
        "-gravity", 0.0, -9.81,
    )

    occupied = sorted(
        set([(0, iy) for iy in range(6)] + [(5, iy) for iy in range(6)] + [(ix, 5) for ix in range(11)] + [(10, 4)])
    )
    c2b = {}
    for bid, (ix, iy) in enumerate(occupied):
        xa, xb = ix * b_size, (ix + 1) * b_size
        ya, yb = iy * b_size, (iy + 1) * b_size
        blk_rho = rho * 8.0 if iy == 5 else rho
        ops.aem(
            "block", bid, T, blk_rho,
            "-verts", 4, xa, ya, xb, ya, xb, yb, xa, yb,
            "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.6, "-reboundN", 6.0,
        )
        c2b[(ix, iy)] = bid

    ops.aem("fix", c2b[(0, 0)], 1, 1, 1)
    ops.aem("fix", c2b[(5, 0)], 1, 1, 1)

    A_bar = 1.0e-4
    cover = 0.05
    conc_args = ["-concrete", 1.2e6, 25.0e6, 0.002, 0.005, 1.8e6, 0.65, 0.2, 0.04, 0.0015]
    rebar_tail = [200.0e9, 77.0e9, 350.0e6, 420.0e6, 0.005, 0.035, 0.25, 0.2]

    for (ix, iy), bi in sorted(c2b.items()):
        if (ix + 1, iy) in c2b:
            bj = c2b[(ix + 1, iy)]
            xf, ya, yb = (ix + 1) * b_size, iy * b_size, (iy + 1) * b_size
            ops.aem(
                "interface", bi, bj, xf, ya, xf, yb, 6,
                "-E", 20.0e9, "-G", 8.3e9, *conc_args,
                "-rebar", xf, ya + cover, A_bar, 1.0, 0.0, *rebar_tail,
                "-rebar", xf, yb - cover, A_bar, 1.0, 0.0, *rebar_tail,
            )
        if (ix, iy + 1) in c2b:
            bj = c2b[(ix, iy + 1)]
            yf, xa, xb = (iy + 1) * b_size, ix * b_size, (ix + 1) * b_size
            ops.aem(
                "interface", bi, bj, xa, yf, xb, yf, 6,
                "-E", 20.0e9, "-G", 8.3e9, *conc_args,
                "-rebar", xa + cover, yf, A_bar, 0.0, 1.0, *rebar_tail,
                "-rebar", xb - cover, yf, A_bar, 0.0, 1.0, *rebar_tail,
            )

    dt_crit = ops.aem("criticalTimeStep")
    # Conservative per-block Gershgorin bound (incl. multi-neighbour & stiffDamp)
    assert 3.0e-5 < dt_crit < 1.2e-4
    dt = min(0.50 * dt_crit, 5.0e-5)
    total_steps = int(round(1.15 / dt))

    # R2-5: Tight golden trajectory verification at 4 checkpoints (replaces loose bands)
    golden_path = Path(__file__).resolve().parent / "golden" / "aem2d_portal_collapse.npz"
    golden = np.load(golden_path)
    checkpoints = [int(x) for x in golden["checkpoints"]]
    assert checkpoints[-1] == total_steps
    assert abs(float(golden["dt"]) - dt) < 1e-12

    # Per-checkpoint cross-platform displacement/rotation bands (~2x measured
    # Ubuntu 24.04 GCC/glibc drift vs the Windows MSVC/libmmt golden):
    #   cp 0 (10,666 steps), cp 1 (21,333 steps): measured <1e-10 (pre-impact)
    #   cp 2 (31,999 steps, run 49475397306): measured max |du|=0.000377 m, max |dth|=0.001994 rad
    #   cp 3 (42,666 steps, run 49504491599): measured max |du|=0.030994 m, max |dth|=0.062567 rad
    linux_post_impact_bands = {
        2: (1.0e-3, 4.5e-3),
        3: (6.5e-2, 1.3e-1),
    }

    done = 0
    for idx, cp in enumerate(checkpoints):
        assert ops.aem("analyze", cp - done, dt) == 0
        done = cp
        disp_cur = np.asarray(ops.aem("blockData", "disp"), dtype=float)
        vel_cur = np.asarray(ops.aem("blockData", "vel"), dtype=float)
        # ci-coverage: local-only Windows MSVC/libmmt 1e-10 post-impact drift check runs locally; Ubuntu PR CI runs pre-impact 1e-10 and per-checkpoint ~2x measured post-impact bands.
        strict = sys.platform == "win32" or idx < 2
        if strict:
            assert np.allclose(disp_cur, golden["disps"][idx], atol=1e-10, rtol=1e-10)
            assert np.allclose(vel_cur, golden["vels"][idx], atol=1e-9, rtol=1e-9)
            assert int(ops.aem("info", "peakContacts")) == int(golden["peak_contacts"][idx])
        else:
            u_atol, th_atol = linux_post_impact_bands[idx]
            cur_2d = disp_cur.reshape(-1, 3)
            ref_2d = golden["disps"][idx].reshape(-1, 3)
            assert np.allclose(cur_2d[:, :2], ref_2d[:, :2], atol=u_atol, rtol=0.0)
            assert np.allclose(cur_2d[:, 2], ref_2d[:, 2], atol=th_atol, rtol=0.0)
            # Instantaneous mid-collision bounce velocities shift with a sub-ms
            # impact phase offset across MSVC/libmmt vs GCC/glibc, so cross-platform
            # velocity is checked pre-impact (idx < 2) while physical invariants
            # (SAT overlap, energy balance, resting height, reset determinism)
            # gate the post-impact state strictly on every platform.
            assert abs(int(ops.aem("info", "peakContacts")) - int(golden["peak_contacts"][idx])) <= 2
        assert int(ops.aem("info", "numSeparated")) == int(golden["num_separated"][idx])

    n_sep = int(ops.aem("info", "numSeparated"))
    tip_c = ops.aem("blockData", "centroid", c2b[(10, 5)])
    # Under N4 weight-split 2D contact damping (c_k = 0.5*c_face instead of over-damped
    # sqrt(0.5)*c_face), the lower contact dissipation yields 4 separated interfaces
    # (matching aem2d_cpp_parity.cpp Test 5).
    assert n_sep == 4
    # Tip block (height 0.40 m, 8x tributary mass) rests on y = 0 with Walton-Braun
    # ground indentation (~20 mm at nf=2e-3, reboundN=6)
    assert 0.15 < tip_c[1] < 0.28

    # Exact SAT non-interpenetration guard: no block pair may pass through another (< 15 mm
    # on 400 mm blocks at soft penalty nf=2e-3 and exact N4 viscRatio=0.15; old pass-through was 400 mm)
    local_v = np.array([[-0.2, -0.2], [0.2, -0.2], [0.2, 0.2], [-0.2, 0.2]])
    final_disp = np.asarray(ops.aem("blockData", "disp"), dtype=float).reshape(-1, 3)
    polys = []
    for bid, (ix, iy) in enumerate(occupied):
        c0 = np.array([(ix + 0.5) * b_size, (iy + 0.5) * b_size])
        ux, uy, th = final_disp[bid]
        c_th, s_th = math.cos(th), math.sin(th)
        R = np.array([[c_th, -s_th], [s_th, c_th]])
        polys.append((local_v @ R.T) + c0 + np.array([ux, uy]))
    max_ov = 0.0
    for i in range(len(polys)):
        for j in range(i + 1, len(polys)):
            min_ax = float("inf")
            for poly in (polys[i], polys[j]):
                for e_idx in range(len(poly)):
                    edge = poly[(e_idx + 1) % len(poly)] - poly[e_idx]
                    ax = np.array([edge[1], -edge[0]], dtype=float)
                    ax /= float(np.linalg.norm(ax))
                    pa, pb = polys[i] @ ax, polys[j] @ ax
                    ov = min(float(pa.max()), float(pb.max())) - max(float(pa.min()), float(pb.min()))
                    if ov <= 0.0:
                        min_ax = 0.0
                        break
                    if ov < min_ax:
                        min_ax = ov
                if min_ax == 0.0:
                    break
            if min_ax > max_ov:
                max_ov = min_ax
    assert max_ov < 0.015, f"Portal collapse block interpenetration too large: {max_ov * 1000:.2f} mm"

    # R2-4: Full collapse energy balance including dampingWork, contactWork, cracking & separation
    gw = float(ops.aem("info", "gravityWork"))
    dw = float(ops.aem("info", "dampingWork"))
    er = float(ops.aem("info", "energyResidual"))
    assert gw > 50.0e3 and dw > 1.0e3
    assert abs(er) / abs(gw) < 1.0e-4, f"Portal collapse energy balance residual too large: {er} / {gw}"

    # Verify reset determinism
    ops.aem("reset")
    assert int(ops.aem("info", "numSeparated")) == 0
    assert abs(ops.aem("info", "time")) < 1e-15
    assert ops.aem("analyze", total_steps, dt) == 0
    assert int(ops.aem("info", "numSeparated")) == n_sep
    tip_c2 = ops.aem("blockData", "centroid", c2b[(10, 5)])
    assert abs(tip_c2[1] - tip_c[1]) < 1e-12


def test_fail_closed_parsers():
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 1.0, 0.0)
    with pytest.raises(Exception):
        ops.element("LadrunoAEMInterface2D", 1, 1, 2, 0.5, -0.5, 0.5, 0.5, 0.25, 4, "-bogusFlag")
    with pytest.raises(Exception):
        ops.aem("bogusSubcommand")

    # Must-Fix #5: LadrunoAEMInterface2D must reject ndm=3, ndf=6 models (fail closed!)
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 1.0, 0.0, 0.0)
    with pytest.raises(Exception):
        ops.element("LadrunoAEMInterface2D", 1, 1, 2, 0.5, -0.5, 0.5, 0.5, 0.25, 4)


def test_mode_f_gershgorin_critical_dt_1d_chain():
    """Must-Fix #1: Verify conservative per-block Gershgorin dt_crit on a 1D chain."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    E = 1.0e9
    G = 0.0  # pure axial 1D chain
    sz = 1.0
    T = 1.0
    rho = 1000.0
    m = rho * sz * sz * T          # 1000 kg
    k_ax = E * (sz * T) / sz       # 1e9 N/m
    # Analytic max eigenvalue of an infinite/interior 1D chain: omega_max = 2*sqrt(k/m)
    # => exact critical dt = 2 / omega_max = sqrt(m / k) = 1.0e-3 s.
    dt_exact = math.sqrt(m / k_ax)

    ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-gravity", 0.0, 0.0)
    for i in range(4):
        xa, xb = i * sz, (i + 1) * sz
        ops.aem(
            "block", i, T, rho,
            "-verts", 4, xa, -0.5 * sz, xb, -0.5 * sz, xb, 0.5 * sz, xa, 0.5 * sz,
            "-E", E, "-G", G,
        )
        # Fix transverse & rotational DOFs so only axial x-chain vibrates
        ops.aem("fix", i, 0, 1, 1)
    for i in range(3):
        xf = (i + 1) * sz
        ops.aem("interface", i, i + 1, xf, -0.5 * sz, xf, 0.5 * sz, 2, "-E", E, "-G", G)

    dt_crit = ops.aem("criticalTimeStep")
    assert dt_crit <= dt_exact * (1.0 + 1e-12), f"Unconservative dt_crit={dt_crit} > exact={dt_exact}"
    assert abs(dt_crit - dt_exact) / dt_exact < 1e-10

    # Verify stiffness-proportional damping beta_K shrinks dt_crit conservatively
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-stiffDamp", 2.0e-4, "-gravity", 0.0, 0.0)
    for i in range(4):
        xa, xb = i * sz, (i + 1) * sz
        ops.aem("block", i, T, rho, "-verts", 4, xa, -0.5 * sz, xb, -0.5 * sz, xb, 0.5 * sz, xa, 0.5 * sz, "-E", E, "-G", G)
        ops.aem("fix", i, 0, 1, 1)
    for i in range(3):
        xf = (i + 1) * sz
        ops.aem("interface", i, i + 1, xf, -0.5 * sz, xf, 0.5 * sz, 2, "-E", E, "-G", G)
    dt_damped = ops.aem("criticalTimeStep")
    assert dt_damped < dt_crit * 0.85


def test_mode_a_compression_contact_after_crushing_cut():
    """Must-Fix #2: Mode-A cut/crushed interface retains compression-only penalty."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 1.0, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.fix(2, 0, 1, 1)

    E = 25.0e9
    G = 10.4e9
    eps_cu = 0.005
    # Crushing cut threshold = -2.5 * eps_cu = -0.0125 (L = 1.0 m -> u_x = -0.0125 m)
    ops.element(
        "LadrunoAEMInterface2D", 1, 1, 2, 0.5, -0.25, 0.5, 0.25, 0.5, 4,
        "-E", E, "-G", G,
        "-concrete", 2.5e6, 30.0e6, 0.002, eps_cu, 3.0e6, 0.7, 0.25, 0.05, 0.001,
    )
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, -0.020)  # drives past -2.5*eps_cu = -0.0125 m
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-10, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.25)
    ops.analysis("Static")

    for _ in range(4):
        assert ops.analyze(1) == 0

    assert int(round(ops.eleResponse(1, "separated")[0])) == 1
    forces_comp = ops.eleResponse(1, "forces")
    # Still carries compressive penalty resistance (~ E * A * (-0.020) = -1.25e8 N)
    assert forces_comp[3] < -1.0e8, f"Expected compressive contact after cut, got Fx={forces_comp[3]}"

    # Now pull back into tension: separated interface carries ZERO tension
    ops.remove("loadPattern", 1)
    ops.pattern("Plain", 2, 1)
    ops.sp(2, 1, 0.030)  # net u_x = +0.010 m > 0
    ops.integrator("LoadControl", 1.0)
    assert ops.analyze(1) == 0
    forces_tens = ops.eleResponse(1, "forces")
    assert abs(forces_tens[3]) < 1e-6, f"Expected zero tension after cut, got Fx={forces_tens[3]}"


def test_mode_f_velocity_verlet_dt_change_immunity_and_multi_interface_pair():
    """Verify Mode-F velocity-Verlet immunity to dt changes + Should-Fix #8 multi-interface pair count."""
    # 1. Free-fall under changing dt: y(t) = -0.5 * g * t^2 exact across dt1 -> dt2
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    g = 9.81
    ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-gravity", 0.0, -g)
    ops.aem("block", 0, 0.5, 2400.0, "-verts", 4, 0.0, 5.0, 0.5, 5.0, 0.5, 5.5, 0.0, 5.5)
    assert ops.aem("analyze", 200, 1.0e-3) == 0  # t = 0.20 s
    assert ops.aem("analyze", 600, 5.0e-4) == 0  # t = 0.50 s (dt halved mid-run!)
    d0 = ops.aem("blockData", "disp", 0)
    v0 = ops.aem("blockData", "vel", 0)
    y_exact = -0.5 * g * (0.50 ** 2)
    v_exact = -g * 0.50
    assert abs(d0[1] - y_exact) < 1e-10
    assert abs(v0[1] - v_exact) < 1e-10

    # 2. Should-Fix #8: two collinear interfaces between blocks (0, 1); cutting one leaves pair bonded!
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1, "-nf", 1.0e-2, "-sf", 2.0e-3, "-gravity", 0.0, 0.0)
    ops.aem("block", 0, 1.0, 2400.0, "-verts", 4, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0)
    ops.aem("block", 1, 1.0, 2400.0, "-verts", 4, 1.0, 0.0, 2.0, 0.0, 2.0, 1.0, 1.0, 1.0)
    ops.aem("fix", 0, 1, 1, 1)
    # Two interfaces on same pair (0, 1): one weak (epsSep=1e-9), one strong elastic
    ops.aem("interface", 0, 1, 1.0, 0.0, 1.0, 0.5, 2, "-E", 1e9, "-G", 4e8,
            "-concrete", 1e3, 1e7, 0.002, 0.005, 1e3, 0.5, 0.2, 1e-9, 1e-9)
    ops.aem("interface", 0, 1, 1.0, 0.5, 1.0, 1.0, 2, "-E", 1e9, "-G", 4e8)
    assert ops.aem("analyze", 10, 1.0e-5) == 0
    assert int(ops.aem("info", "numInterfaces")) == 2
    assert int(ops.aem("info", "lastContacts")) == 0


def test_mode_f_dynamic_relaxation_column_removal_and_energy_balance():
    """Should-Fix #7: Verify `aem relax` static gravity equilibrium + `aem removeBlock` + energy balance."""
    # 1. Undamped elastic 4-block vertical column under gravity: verify relax + energy conservation
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    E = 1.0e8
    G = 4.0e7
    sz = 0.5
    T = 0.5
    rho = 2400.0
    g = 9.81

    ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-gravity", 0.0, -g)
    for iy in range(4):
        ya, yb = iy * sz, (iy + 1) * sz
        ops.aem("block", iy, T, rho, "-verts", 4, 0.0, ya, sz, ya, sz, yb, 0.0, yb, "-E", E, "-G", G)
    ops.aem("fix", 0, 1, 1, 1)
    for iy in range(3):
        yf = (iy + 1) * sz
        ops.aem("interface", iy, iy + 1, 0.0, yf, sz, yf, 4, "-E", E, "-G", G)

    dt = 0.35 * ops.aem("criticalTimeStep")
    # Dynamic release first -> check undamped energy balance: KE + U_int - W_g == 0
    assert ops.aem("analyze", 400, dt) == 0
    ke = ops.aem("info", "kineticEnergy")
    u_int = ops.aem("info", "internalEnergy")
    w_grav = ops.aem("info", "gravityWork")
    e_res = ops.aem("info", "energyResidual")
    assert w_grav > 0.0 and u_int > 0.0
    assert abs(e_res) / w_grav < 2.0e-3, f"Energy balance residual too large: {e_res} / {w_grav}"

    # Reset and run kinetic-damping dynamic relaxation -> exact static gravity equilibrium!
    ops.aem("reset")
    steps_rel = int(ops.aem("relax", 4000, dt, "-tol", 1.0e-5))
    assert 0 < steps_rel <= 4000
    assert abs(ops.aem("info", "time")) < 1e-15
    assert ops.aem("info", "kineticEnergy") == 0.0
    # Analytic static shortening of 3 free blocks (masses m each, spring stiffness k = E*A/L):
    # u_1 = -3mg/k, u_2 = -(3+2)mg/k, u_3 = -(3+2+1)mg/k = -6mg/k
    m_blk = rho * sz * sz * T
    k_ax = E * (sz * T) / sz
    u3_exact = -6.0 * m_blk * g / k_ax
    d3 = ops.aem("blockData", "disp", 3)
    assert abs(d3[1] - u3_exact) / abs(u3_exact) < 1.0e-4, f"Relaxed u3={d3[1]} vs exact {u3_exact}"

    # Sudden removal of block 1 -> blocks 2 & 3 detach and free-fall cleanly from relaxed state!
    ops.aem("removeBlock", 1)
    assert int(ops.aem("info", "numSeparated")) == 2
    y3_before = ops.aem("blockData", "centroid", 3)[1]
    assert ops.aem("analyze", 400, dt) == 0
    y3_after = ops.aem("blockData", "centroid", 3)[1]
    assert y3_after < y3_before - 0.005


def test_mode_f_hdf5_contract1_to_contract2_roundtrip(tmp_path):
    """End-to-end live C++ test: Contract 1 `.aem.h5` -> `aem model -file` -> Mode F ->
    Contract 2 SWMR `.ladruno` minor v3 -> validated by `aem_contracts` & `ladruno_format`."""
    import h5py
    import aem_contracts as ac

    model_path = tmp_path / "deck.aem.h5"
    out_path = tmp_path / "deck.ladruno"

    ac.write_valid_aem_model(model_path, ndm=2, include_rebars=True, compress=1)
    assert ac.validate_aem_model(str(model_path)) == []

    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1, "-nf", 5.0e-3, "-sf", 1.0e-3, "-gravity", 0.0, -9.81)
    ops.aem("model", "-file", str(model_path))
    assert int(ops.aem("info", "numBlocks")) == 2
    assert int(ops.aem("info", "numInterfaces")) == 1

    ops.aem("output", "-file", str(out_path), "-every", 20, "-compress", 1)
    dt = 0.35 * ops.aem("criticalTimeStep")
    assert ops.aem("analyze", 100, dt) == 0

    # Reset and run a second stage -> verifies multi-stage SWMR reopen + MODEL_STAGE[0..1]
    ops.aem("reset")
    assert ops.aem("analyze", 60, dt) == 0
    ops.aem("output", "-close")

    # Validate the C++-emitted .ladruno file against the full executable Contract 2 spec!
    problems = ac.validate_aem_results(str(out_path))
    assert problems == [], f"C++ Contract 2 .ladruno violations: {problems}"

    with h5py.File(out_path, "r") as f:
        assert int(f["INFO"].attrs["FORMAT_MINOR_VERSION"][0]) == 3
        assert "MODEL_STAGE[0]" in f and "MODEL_STAGE[1]" in f
        disp0 = f["MODEL_STAGE[0]/RESULTS/ON_AEM_BLOCKS/DISPLACEMENT"][...]
        assert disp0.shape == (6, 2, 3)  # step 0 + 5 outputs (steps 20,40,60,80,100)
        assert disp0[-1, 1, 1] < 0.0     # block 1 compressed downward under gravity
        disp1 = f["MODEL_STAGE[1]/RESULTS/ON_AEM_BLOCKS/DISPLACEMENT"][...]
        assert disp1.shape == (4, 2, 3)  # step 0 + 3 outputs (steps 20,40,60)

    # Verify fail-closed C++ Contract 1 validation on a malformed .aem.h5 file
    bad_path = tmp_path / "bad.aem.h5"
    ac.write_valid_aem_model(bad_path, ndm=2, include_rebars=False)
    with h5py.File(bad_path, "r+") as f:
        f.attrs["FORMAT"] = "wrong-format"
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1)
    with pytest.raises(Exception):
        ops.aem("model", "-file", str(bad_path))

    # R3-1: Verify Contract 1 14-column G_f snap-back guard fails closed on load
    # (E=25e9, ft=2.5e6, L=1.0 m => L_max = 2*25e9*80/(2.5e6)^2 = 0.64 m < 1.0 m)
    snap_path = tmp_path / "snap.aem.h5"
    ac.write_valid_aem_model(snap_path, ndm=2, include_rebars=False, gf=80.0, w_sep=1.0e-3)
    assert ac.validate_aem_model(str(snap_path)) == []
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1)
    with pytest.raises(Exception):
        ops.aem("model", "-file", str(snap_path))

    # Mode-F final state note: when nSteps % every != 0 (50 steps, every=7),
    # Contract 2 MUST include the final step (50) and stay fully valid.
    tail_out = tmp_path / "tail_every7.ladruno"
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1, "-nf", 5.0e-3, "-sf", 1.0e-3, "-gravity", 0.0, -9.81)
    ops.aem("model", "-file", str(model_path))
    ops.aem("output", "-file", str(tail_out), "-every", 7, "-compress", 1)
    assert ops.aem("analyze", 50, dt) == 0
    ops.aem("output", "-close")
    assert ac.validate_aem_results(str(tail_out)) == []
    with h5py.File(tail_out, "r") as f:
        steps = f["MODEL_STAGE[0]/RESULTS/ON_AEM_BLOCKS/STEP"][...]
        assert list(steps) == [0, 7, 14, 21, 28, 35, 42, 49, 50]


# ---------------------------------------------------------------------------
# Claude Round-2 Review Gates (R2-1, R2-2, R2-3, R2-4)
# ---------------------------------------------------------------------------


def test_mode_a_2d_gf_mesh_objective_fracture_and_wsep():
    """R2-1: Mesh-objective Ibrahimbegovic §8.4 G_f Mode-I fracture + block-size-independent
    w_sep separation + fail-closed Irwin/Bazant snap-back guard in 2D C++ kernel."""
    E = 30.0e9
    G = 12.0e9
    ft = 3.0e6
    Gf_target = 120.0
    h = 0.10
    t = 0.10
    area = h * t
    L_tot = 0.30  # < E*Gf/ft^2 = 0.40 m so uniaxial tension stays snap-back free

    def run_tensile_prism(n_blocks: int) -> tuple[float, float]:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        Lb = L_tot / n_blocks
        for i in range(n_blocks + 1):
            ops.node(i + 1, i * Lb, 0.0)
            if i == 0:
                ops.fix(i + 1, 1, 1, 1)
            else:
                ops.fix(i + 1, 0, 1, 1)

        mid_idx = n_blocks // 2
        for e in range(n_blocks):
            xf = (e + 0.5) * Lb
            ft_e = 0.95 * ft if e == mid_idx else ft
            ops.element(
                "LadrunoAEMInterface2D",
                e + 1, e + 1, e + 2,
                xf, -0.5 * h, xf, 0.5 * h, t, 4,
                "-E", E, "-G", G,
                "-concrete", ft_e, 30.0e6, 0.002, 0.006, 3.0e6, 0.7, 0.25, 0.10, 0.0,
                "-gf", Gf_target,
            )

        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(n_blocks + 1, 1.0, 0.0, 0.0)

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

        # Verify single-face localization: only mid_idx cracked, others stayed intact
        for e in range(n_blocks):
            dmg = float(ops.eleResponse(e + 1, "damage")[0])
            if e == mid_idx:
                assert dmg == pytest.approx(1.0)
            else:
                assert dmg == 0.0
        return work / area, float(ops.eleResponse(mid_idx + 1, "crackWidth")[0])

    gf_coarse, cw_c = run_tensile_prism(3)
    gf_fine, cw_f = run_tensile_prism(10)
    assert abs(gf_coarse - Gf_target) / Gf_target < 5.0e-3, f"Coarse 2D G_f={gf_coarse:.2f}"
    assert abs(gf_fine - Gf_target) / Gf_target < 5.0e-3, f"Fine 2D G_f={gf_fine:.2f}"
    assert abs(cw_c - cw_f) < 1.0e-5

    # Fail-closed snap-back guard in both Mode A and Mode F (L=1.0 m >= L_max=0.80 m)
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 1.0, 0.0)
    with pytest.raises(ops.OpenSeesError):
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5, -0.05, 0.5, 0.05, 0.10, 4,
            "-E", E, "-G", G,
            "-concrete", ft, 30.0e6, 0.002, 0.006, 3.0e6, 0.7, 0.25, 0.10, 0.0,
            "-gf", Gf_target,
        )

    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1)
    ops.aem("block", 0, 0.1, 2400.0, "-verts", 4, 0.0, 0.0, 1.0, 0.0, 1.0, 0.1, 0.0, 0.1)
    ops.aem("block", 1, 0.1, 2400.0, "-verts", 4, 1.0, 0.0, 2.0, 0.0, 2.0, 0.1, 1.0, 0.1)
    with pytest.raises(Exception):
        ops.aem(
            "interface", 0, 1, 1.0, 0.0, 1.0, 0.1, 4,
            "-E", E, "-G", G,
            "-concrete", ft, 30.0e6, 0.002, 0.006, 3.0e6, 0.7, 0.25, 0.10, 0.0,
            "-gf", Gf_target,
        )

    # Physical opening separation w_sep = 1.0 mm must sever at u = 1.0 mm for BOTH L=0.1 m and L=0.5 m
    for L_test in (0.10, 0.50):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L_test, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 0, 1, 1)
        ops.element(
            "LadrunoAEMInterface2D", 1, 1, 2,
            0.5 * L_test, -0.05, 0.5 * L_test, 0.05, 0.10, 4,
            "-E", E, "-G", G,
            "-concrete", ft, 30.0e6, 0.002, 0.006, 3.0e6, 0.7, 0.25, 0.10, 0.0,
            "-gf", Gf_target, "-wSep", 1.0e-3,
        )
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 1, 1.5e-3)
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Transformation")
        ops.test("NormUnbalance", 1.0e-4, 20)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 0.2)  # 0.3 mm/step -> intact at 0.9 mm (step 3), cut at 1.2 mm (step 4)
        ops.analysis("Static")
        assert ops.analyze(3) == 0
        assert float(ops.eleResponse(1, "separated")[0]) == 0.0
        assert ops.analyze(1) == 0
        assert float(ops.eleResponse(1, "separated")[0]) == 1.0


def test_mode_a_cracked_closed_mohr_coulomb_nonsymmetric_analyze():
    """R2-2: Real OpenSeesPy analyze cracking a compressed concrete Mode-A face in shear
    using a non-symmetric solver (FullGeneral), exercising the coupled d(tau)/d(eps) tangent."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    L = 0.50
    h = 0.40
    t = 0.25
    area = h * t
    E = 25.0e9
    G = 10.0e9
    fc = 30.0e6
    eps_c0 = 0.002
    tau0 = 2.0e6
    mu = 0.70
    res_shear = 0.20

    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.fix(2, 0, 0, 1)  # allow axial compression & transverse shear, lock rotation
    ops.element(
        "LadrunoAEMInterface2D", 1, 1, 2,
        0.5 * L, -0.5 * h, 0.5 * L, 0.5 * h, t, 4,
        "-E", E, "-G", G,
        "-concrete", 2.5e6, fc, eps_c0, 0.006, tau0, mu, res_shear, 0.10, 0.002,
        "-noCorot",
    )

    # Apply combined axial compression (-600 kN -> sigma = -6 MPa) and shear displacement (3 mm)
    N_comp = 600.0e3
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, -N_comp, 0.0, 0.0)
    ops.sp(2, 2, 3.0e-3)

    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormUnbalance", 1.0e-5, 25)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")

    for _ in range(10):
        assert ops.analyze(1) == 0

    forces = ops.eleResponse(1, "forces")
    # At full load: normal force Fx_j == -N_comp, cracked-closed Mohr-Coulomb shear caps at
    # V_res = (res_shear * tau0 + mu * |sigma|) * A
    sig_mag = N_comp / area
    V_res_exact = (res_shear * tau0 + mu * sig_mag) * area
    assert abs(forces[3] - (-N_comp)) / N_comp < 1e-8
    assert abs(forces[4] - V_res_exact) / V_res_exact < 1e-6
    assert float(ops.eleResponse(1, "damage")[0]) == pytest.approx(1.0)
    assert float(ops.eleResponse(1, "separated")[0]) == 0.0


def test_mode_f_relax_no_damage_and_removed_energy_balance():
    """R2-3 & R2-4: Verify `aem relax -noDamage` prevents transient cracking, `relaxCracked`/
    `relaxCut` report damage cleanly, and mid-flight `removeBlock` tracks `removedEnergy` +
    `dampingWork` for a tight total energy residual."""
    # Part A (R2-3): Short horizontal concrete cantilever whose static tip moment stays BELOW
    # cracking (sigma_max ~ 0.65 * ft) while undamped sudden gravity release overshoots ~2x (> ft).
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    E, G = 20.0e9, 8.0e9
    sz, T, rho = 0.5, 0.3, 2400.0
    g = 9.81
    # Static bending stress at top spring of fixed root of a 6-block cantilever is ~1.06 MPa.
    # Set ft = 1.10 MPa so true static equilibrium is intact, while transient overshoot in
    # default relax cracks a spring (relaxCracked > 0) and `relax -noDamage` stays intact (0)!
    ft_fragile = 1.10e6
    conc = ["-concrete", ft_fragile, 25.0e6, 0.002, 0.006, 2.0e6, 0.7, 0.25, 0.10, 0.002]

    def build_cantilever():
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-gravity", 0.0, -g)
        for ix in range(7):
            xa, xb = ix * sz, (ix + 1) * sz
            ops.aem("block", ix, T, rho, "-verts", 4, xa, 0.0, xb, 0.0, xb, sz, xa, sz, "-E", E, "-G", G)
        ops.aem("fix", 0, 1, 1, 1)
        for ix in range(6):
            xf = (ix + 1) * sz
            ops.aem("interface", ix, ix + 1, xf, 0.0, xf, sz, 6, "-E", E, "-G", G, *conc)

    # 1. Default relax commits transient overshoot cracking -> relaxCracked > 0
    build_cantilever()
    dt = 0.35 * ops.aem("criticalTimeStep")
    steps_def = int(ops.aem("relax", 25000, dt, "-tol", 1.0e-4))
    assert steps_def > 0
    cracked_def = int(ops.aem("info", "relaxCracked"))
    assert cracked_def > 0, "Expected transient overshoot to crack at least 1 spring in default relax"

    # 2. `relax -noDamage` defers commit until converged -> zero spurious cracking!
    build_cantilever()
    steps_nd = int(ops.aem("relax", 25000, dt, "-tol", 1.0e-4, "-noDamage"))
    assert steps_nd > 0
    assert int(ops.aem("info", "relaxCracked")) == 0
    assert int(ops.aem("info", "relaxCut")) == 0

    # Part B (R2-4): Damped free-fall + mid-flight block removal -> dampingWork & removedEnergy
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1, "-nf", 0.0, "-sf", 0.0, "-gravity", 0.0, -g, "-massDamp", 1.5)
    ops.aem("block", 0, T, rho, "-verts", 4, 0.0, 2.0, sz, 2.0, sz, 2.0 + sz, 0.0, 2.0 + sz, "-E", E, "-G", G)
    ops.aem("block", 1, T, rho, "-verts", 4, 2.0, 2.0, 2.0 + sz, 2.0, 2.0 + sz, 2.0 + sz, 2.0, 2.0 + sz, "-E", E, "-G", G)
    assert ops.aem("analyze", 200, 1.0e-3) == 0
    assert float(ops.aem("info", "dampingWork")) > 0.0
    # Remove block 1 mid-flight while it has non-zero kinetic energy
    ops.aem("removeBlock", 1)
    assert float(ops.aem("info", "removedEnergy")) > 0.0
    assert ops.aem("analyze", 200, 1.0e-3) == 0
    gw = float(ops.aem("info", "gravityWork"))
    er = float(ops.aem("info", "energyResidual"))
    assert abs(er) / abs(gw) < 5.0e-3, f"Damped + removed-block energy residual too large: {er} / {gw}"


def test_mode_a_2d_send_recv_roundtrip(tmp_path):
    """Live FileDatastore save/restore on 2D concrete + 7 rebars / 8 springs.

    Deliberately sets nSprings=8 and nRebars=7 (where old multi-vector sendSelf
    produced two size-56 vectors and FileDatastore silently clobbered concrete
    spring state with rebar state, corrupting restored forces by ~763 kN).
    """
    L = 0.40
    E, G = 30.0e9, 12.0e9
    ft, fc = 2.5e6, 30.0e6
    eps_c0, eps_cu = 0.002, 0.006
    tau0, mu, res_shear = 2.0e6, 0.70, 0.20
    rebar_mat = [200.0e9, 77.0e9, 400.0e6, 550.0e6, 0.02, 0.12, 0.2, 0.1]

    def _setup(step: float = 0.25):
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
        }

    try:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.fix(1, 1, 1, 1)

        rebar_args = []
        for k in range(7):
            y = -0.12 + k * 0.04
            rebar_args += ["-rebar", 0.5 * L, y, 1.0e-4, 1.0, 0.0, *rebar_mat]

        ops.element(
            "LadrunoAEMInterface2D",
            1, 1, 2,
            0.5 * L, -0.15, 0.5 * L, 0.15, 0.30, 8,
            "-E", E, "-G", G,
            "-concrete", ft, fc, eps_c0, eps_cu, tau0, mu, res_shear, 0.10, 0.002,
            "-gf", 150.0,
            "-wSep", 0.02,
            "-keepRebarOnSep",
            *rebar_args,
        )

        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.sp(2, 1, 1.2e-3)
        ops.sp(2, 2, 4.0e-4)
        ops.sp(2, 3, 0.02)
        _setup(0.25)

        for _ in range(3):
            assert ops.analyze(1) == 0

        snap_saved = _snap()
        assert snap_saved["damage"][0] > 0.5
        assert snap_saved["separated"][0] == 0.0
        assert float(np.linalg.norm(snap_saved["force"])) > 1.0e5

        db_prefix = str(tmp_path / "aem2d_db")
        ops.database("File", db_prefix)
        ops.save(1)

        assert ops.analyze(1) == 0
        snap_cont_ref = _snap()
        assert float(np.linalg.norm(snap_cont_ref["force"] - snap_saved["force"])) > 1.0e3

        # Live-domain restore after reset (revertToStart -> restore)
        ops.reset()
        ops.restore(1)
        snap_live = _snap()
        for key in snap_saved:
            np.testing.assert_allclose(
                snap_live[key], snap_saved[key], rtol=1e-12, atol=1e-12,
                err_msg=f"2D live restore mismatch in {key}",
            )
        assert ops.analyze(1) == 0
        snap_live_cont = _snap()
        for key in snap_cont_ref:
            np.testing.assert_allclose(
                snap_live_cont[key], snap_cont_ref[key], rtol=1e-12, atol=1e-12,
                err_msg=f"2D live continuation mismatch in {key}",
            )

        # Cold wipe -> restore -> continuation
        ops.wipe()
        ops.database("File", db_prefix)
        ops.restore(1)
        snap_cold = _snap()
        for key in snap_saved:
            np.testing.assert_allclose(
                snap_cold[key], snap_saved[key], rtol=1e-12, atol=1e-12,
                err_msg=f"2D cold restore mismatch in {key}",
            )
        _setup(0.25)
        assert ops.analyze(1) == 0
        snap_cold_cont = _snap()
        for key in snap_cont_ref:
            np.testing.assert_allclose(
                snap_cold_cont[key], snap_cont_ref[key], rtol=1e-12, atol=1e-12,
                err_msg=f"2D cold continuation mismatch in {key}",
            )
    finally:
        ops.wipe()


def test_mode_f_equal_height_face_impact_and_no_pass_through():
    """SAT + 2-point manifold regression: equal-height aligned blocks sliding
    horizontally into each other must collide cleanly without pass-through,
    preserve linear momentum, and generate zero spurious rotation."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)

    b = 0.4
    T = 0.3
    rho = 2400.0
    ops.aem(
        "init", 1,
        "-nf", 1.0e-2, "-sf", 0.0,
        "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", 20.0, 0.0,
    )
    # Block 0 at x=[0.0, 0.4], y=[0.0, 0.4]; Block 1 at x=[0.41, 0.81], y=[0.0, 0.4]
    # Identical height y=[0, 0.4] -> corners lie on sd == 0 of top/bottom edges.
    ops.aem(
        "block", 0, T, rho,
        "-verts", 4, 0.0, 0.0, b, 0.0, b, b, 0.0, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
    )
    ops.aem(
        "block", 1, T, rho,
        "-verts", 4, b + 0.01, 0.0, 2.0 * b + 0.01, 0.0, 2.0 * b + 0.01, b, b + 0.01, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
    )
    ops.aem("fix", 1, 1, 1, 1)
    dt = 2.0e-5
    # Distance to impact = 0.01 m -> impact time t = sqrt(2*0.01/20) = 0.0316 s, v_imp = 0.632 m/s.
    # Run to t = 0.08 s (well past impact and full elastic rebound).
    assert ops.aem("analyze", 4000, dt) == 0

    disp = np.asarray(ops.aem("blockData", "disp"), dtype=float).reshape(-1, 3)
    vel = np.asarray(ops.aem("blockData", "vel"), dtype=float).reshape(-1, 3)
    # Block 0 must NEVER pass through Block 1 (max ux <= 0.01 m gap + ~1 mm elastic indentation)
    assert disp[0, 0] < 0.012, f"Equal-height block passed through fixed block: ux={disp[0, 0]:.4f} m"
    assert disp[0, 0] > -0.002, f"Unexpected large backward displacement: ux={disp[0, 0]:.4f} m"
    # Zero spurious vertical drift or rotation on symmetric flat-face impact
    assert abs(disp[0, 1]) < 1e-12
    assert abs(disp[0, 2]) < 1e-12
    assert abs(vel[0, 2]) < 1e-12
    assert int(ops.aem("info", "peakContacts")) == 2
    # Elastic rebound (reboundN=1.0, visc=0.0): exact energy conservation
    gw = float(ops.aem("info", "gravityWork"))
    er = float(ops.aem("info", "energyResidual"))
    assert abs(er) < 1e-3 * max(abs(gw), 1.0)
    ops.wipe()


def test_mode_f_2d_tilted_drop_and_rocking_energy_conservation():
    """R4-2 regression: elastic 0.002 rad tilted block drop onto a fixed block
    (1 -> 2 -> 1 manifold transitions, mu=0, reboundN=1, visc=0) conserves
    mechanical energy to < 1e-4 with zero stiffness-jump loss or rocking injection."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)

    b = 0.4
    T = 0.3
    rho = 2400.0
    ops.aem(
        "init", 1,
        "-nf", 2.0e-3, "-sf", 0.0,
        "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", 0.0, -9.81,
    )
    # Fixed base block at y in [0.0, 0.4]
    ops.aem(
        "block", 0, T, rho,
        "-verts", 4, 0.0, 0.0, b, 0.0, b, b, 0.0, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
    )
    ops.aem("fix", 0, 1, 1, 1)

    # Dropped block slightly tilted by 0.002 rad, starting 20 mm above base block
    th = 0.002
    c, s = math.cos(th), math.sin(th)
    cx, cy = 0.2, 0.4 + 0.02 + 0.2
    lv = [(-0.2, -0.2), (0.2, -0.2), (0.2, 0.2), (-0.2, 0.2)]
    wv = []
    for lx, ly in lv:
        wv.extend([cx + c * lx - s * ly, cy + s * lx + c * ly])
    ops.aem(
        "block", 1, T, rho,
        "-verts", 4, *wv,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
    )

    dt = 2.0e-5
    # Run through multiple bounce/rocking cycles (0.35 s = 17,500 steps)
    assert ops.aem("analyze", 17500, dt) == 0
    assert int(ops.aem("info", "peakContacts")) == 2
    ke = float(ops.aem("info", "kineticEnergy"))
    gw = float(ops.aem("info", "gravityWork"))
    er = float(ops.aem("info", "energyResidual"))
    # Total mechanical energy scale ~ m*g*h ~ 115.2 * 9.81 * 0.02 ~ 22.6 J
    e_scale = max(abs(gw), abs(ke), 22.6)
    assert abs(er) / e_scale < 1.0e-4, f"R4-2 tilted drop/rocking energy drift: er={er:.4e}, scale={e_scale:.2f}"
    ops.wipe()


def test_mode_f_2d_contract1_gf_changes_response(tmp_path):
    """R3-1 live regression: loading two Contract 1 .aem.h5 files that differ
    ONLY in fracture energy G_f produces measurably different post-peak tensile
    response and separation timing in Mode-F."""
    import aem_contracts as ac

    def _run_pull(gf_val: float) -> tuple[int, float]:
        h5_path = tmp_path / f"pull_gf_{int(gf_val)}.aem.h5"
        ac.write_valid_aem_model(
            h5_path, ndm=2, include_rebars=False, gf=gf_val, w_sep=0.02
        )
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.aem(
            "init", 1,
            "-nf", 0.0, "-sf", 0.0,
            "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
            "-gravity", 0.0, 2000.0,  # strong upward pull > ft*A/m to drive past cracking
        )
        ops.aem("model", "-file", str(h5_path))
        dt = 1.0e-5
        assert ops.aem("analyze", 1200, dt) == 0
        n_sep = int(ops.aem("info", "numSeparated"))
        disp = np.asarray(ops.aem("blockData", "disp", 1), dtype=float)
        ops.wipe()
        return n_sep, float(disp[1])

    sep_low, uy_low = _run_pull(150.0)
    sep_high, uy_high = _run_pull(2000.0)
    # Higher G_f absorbs more fracture energy -> smaller upward displacement at same time
    assert uy_low > uy_high * 1.05, (
        f"Contract 1 G_f had no measurable effect: uy(Gf=150)={uy_low:.6e}, uy(Gf=2000)={uy_high:.6e}, "
        f"sep=({sep_low}, {sep_high})"
    )


def test_mode_f_2d_crush_offset_ref_flip_no_energy_spike():
    """R5-1 live regression: a concrete interface crushed under compression with a
    tiny rotational perturbation (~1e-4 rad) flips SAT ref/inc right after handoff;
    the pair crush offset must survive the flip without injecting elastic energy."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    b = 0.4
    T = 0.3
    rho = 2400.0
    ops.aem(
        "init", 1,
        "-nf", 1.0e-2, "-sf", 0.0,
        "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", 0.0, -2000.0,  # m*g = 230 kN >> fc*A = 60 kN -> crushes cleanly past 2.5*eps_cu
    )
    ops.aem(
        "block", 0, T, rho,
        "-verts", 4, 0.0, 0.0, b, 0.0, b, b, 0.0, b,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
    )
    ops.aem("fix", 0, 1, 1, 1)
    # Give block 1 a slight 1e-4 rad tilt on a slightly offset face so SAT ref/inc flips
    # during post-crush motion.
    th0 = 0.5e-4
    c0, s0 = math.cos(th0), math.sin(th0)
    cx1, cy1 = 0.2, 0.6
    wv1 = []
    for lx, ly in [(-0.2, -0.2), (0.2, -0.2), (0.2, 0.2), (-0.2, 0.2)]:
        wv1.extend([cx1 + c0 * lx - s0 * ly, cy1 + s0 * lx + c0 * ly])
    ops.aem(
        "block", 1, T, rho,
        "-verts", 4, *wv1,
        "-E", 20.0e9, "-G", 8.3e9, "-mu", 0.0, "-reboundN", 1.0,
    )
    # Concrete with low fc=0.5 MPa, eps_cu=0.002 -> crushes at 2.5*eps_cu*0.4 = 2.0 mm overlap
    ops.aem(
        "interface", 0, 1, 0.0, b, b, b, 4,
        "-E", 20.0e9, "-G", 8.3e9,
        "-concrete", 0.5e6, 0.5e6, 0.0005, 0.002, 0.5e6, 0.0, 0.0, 0.1, 0.001,
    )
    dt = 1.0e-5
    # Advance through crushing separation and post-separation rocking/ref-flip
    assert ops.aem("analyze", 800, dt) == 0
    assert int(ops.aem("info", "numSeparated")) == 1
    gw = float(ops.aem("info", "gravityWork"))
    ke = float(ops.aem("info", "kineticEnergy"))
    er = float(ops.aem("info", "energyResidual"))
    # An un-offset kn*2mm spike (~240 J) would blow up KE and energyResidual;
    # with the R5-1 fix, energy balance stays bounded well below 1% of work scale.
    e_scale = max(abs(gw), abs(ke), 100.0)
    assert abs(er) / e_scale < 0.01, f"R5-1 2D crush handoff energy spike: er={er:.3e}, gw={gw:.3e}, ke={ke:.3e}"
    ops.wipe()


@pytest.mark.parametrize("n_reb", [1.0, 4.0])
def test_mode_f_2d_analytic_two_block_impact_rebound(n_reb: float):
    """R5-3 / R4-7 independent closed-form verification: a free block dropped from
    height h0 onto a fixed identical block (2-point SAT face-on-face contact,
    zero friction/damping) compared against the exact hand-derived Walton-Braun
    solutions for peak penetration d_max, rebound height h1, and dissipated contact
    work W_con."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    b = 0.4
    T = 0.3
    rho = 2400.0
    E = 20.0e9
    nf = 2.0e-3
    g = 9.81
    h0 = 0.05

    m = rho * b * b * T
    kn = E * nf * T
    # Exact closed-form peak penetration from 0.5*kn*d^2 = m*g*(h0 + d)
    mg_kn = (m * g) / kn
    d_max_exact = mg_kn + math.sqrt(mg_kn * mg_kn + 2.0 * mg_kn * h0)
    # Exact closed-form rebound height from unloading work (1/(2n))*kn*d_max^2 = m*g*(h1 + d_max)
    h1_exact = (h0 - (n_reb - 1.0) * d_max_exact) / n_reb
    w_con_exact = m * g * (h0 - h1_exact)

    ops.aem(
        "init", 1,
        "-nf", nf, "-sf", 0.0,
        "-visc", 0.0, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", 0.0, -g,
    )
    ops.aem(
        "block", 0, T, rho,
        "-verts", 4, 0.0, 0.0, b, 0.0, b, b, 0.0, b,
        "-E", E, "-G", 8.3e9, "-mu", 0.0, "-reboundN", n_reb,
    )
    ops.aem("fix", 0, 1, 1, 1)
    y0_bot = b + h0
    ops.aem(
        "block", 1, T, rho,
        "-verts", 4, 0.0, y0_bot, b, y0_bot, b, y0_bot + b, 0.0, y0_bot + b,
        "-E", E, "-G", 8.3e9, "-mu", 0.0, "-reboundN", n_reb,
    )

    dt = 2.0e-5
    y_min = h0
    y_reb_max = -1.0
    hit = False
    for _ in range(250):  # 0.25 s total (drop ~0.101 s, rebound apex ~0.15-0.20 s)
        assert ops.aem("analyze", 50, dt) == 0
        uy = float(ops.aem("blockData", "disp", 1)[1])
        gap = h0 + uy
        if gap < y_min:
            y_min = gap
        if gap < 0.0:
            hit = True
        if hit and gap > y_reb_max:
            y_reb_max = gap
            if float(ops.aem("blockData", "vel", 1)[1]) < 0.0 and gap > 0.005:
                break

    d_max_num = -y_min
    w_con_num = float(ops.aem("info", "contactWork"))
    er = float(ops.aem("info", "energyResidual"))
    assert hit and int(ops.aem("info", "peakContacts")) == 2
    assert abs(d_max_num - d_max_exact) / d_max_exact < 5.0e-3
    assert abs(y_reb_max - h1_exact) / max(h1_exact, 1e-6) < 5.0e-3
    if n_reb > 1.0:
        assert abs(w_con_num - w_con_exact) / w_con_exact < 5.0e-3
    else:
        assert abs(w_con_num) < 1.0e-3 * (m * g * h0)
    assert abs(er) / (m * g * h0) < 1.0e-3
    ops.wipe()


def test_mode_f_2d_oracle_vs_cpp_elastic_parity():
    """N5 / R5-3 true round-off parity: elastic 3-block cantilever + free-falling
    block-block impact (with N4 contact damping viscRatio=0.1) where Python
    aem2d_oracle.py and live C++ opensees.pyd share identical constitutive and
    contact laws -> match to machine-precision / round-off (~1e-10)."""
    import sys
    from pathlib import Path

    proto_dir = str(Path(__file__).resolve().parents[1] / "aem_prototypes")
    if proto_dir not in sys.path:
        sys.path.insert(0, proto_dir)
    import aem2d_oracle as ora

    b = 0.4
    T = 0.3
    rho = 2400.0
    E, G = 20.0e9, 8.3e9
    gx, gy = 0.0, -9.81
    dt = 2.0e-5
    n_steps = 800

    # 3-block elastic cantilever (blocks 0-1-2) plus an unbonded block 3 falling onto block 2
    polys = [
        np.array([[0.0, 0.8], [b, 0.8], [b, 1.2], [0.0, 1.2]]),
        np.array([[b, 0.8], [2*b, 0.8], [2*b, 1.2], [b, 1.2]]),
        np.array([[2*b, 0.8], [3*b, 0.8], [3*b, 1.2], [2*b, 1.2]]),
        np.array([[2*b, 1.201], [3*b, 1.201], [3*b, 1.601], [2*b, 1.601]]),
    ]

    # 1. Python oracle
    m_ora = ora.AEMModel2D()
    blks = [m_ora.add_block(ora.Block2D.from_polygon(i, p, T, rho, E, G, 0.5, 4.0)) for i, p in enumerate(polys)]
    m_ora.fix_block(blks[0])
    mat_el = ora.MatrixMaterial2D(kind="elastic", E=E, G=G)
    m_ora.add_interface(blks[0], blks[1], np.array([b, 0.8]), np.array([b, 1.2]), 4, mat_el)
    m_ora.add_interface(blks[1], blks[2], np.array([2*b, 0.8]), np.array([2*b, 1.2]), 4, mat_el)
    m_ora.contact = ora.ContactEngine2D(
        m_ora.blocks, nf=5.0e-3, sf=1.0e-3, ground_y=0.0,
        ground_E=E, ground_mu=0.5, ground_rebound_n=4.0, visc_ratio=0.1,
    )
    fg_ora = m_ora.gravity_vector(gy)
    m_ora.run_explicit(
        t_end=n_steps * dt, dt=dt, f_ext_fn=lambda _t: fg_ora,
        mass_damping=0.0, stiff_damping=0.0, record_every=n_steps,
    )
    q_ora = m_ora.q.copy()
    v_ora = m_ora.v.copy()

    # 2. Live C++ opensees.pyd
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem(
        "init", 1,
        "-nf", 5.0e-3, "-sf", 1.0e-3,
        "-ground", 0.0, E, 0.5, 4.0,
        "-visc", 0.1, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", gx, gy,
    )
    for i, p in enumerate(polys):
        flat = [float(x) for pt in p for x in pt]
        ops.aem("block", i, T, rho, "-verts", 4, *flat, "-E", E, "-G", G, "-mu", 0.5, "-reboundN", 4.0)
    ops.aem("fix", 0, 1, 1, 1)
    ops.aem("interface", 0, 1, b, 0.8, b, 1.2, 4, "-E", E, "-G", G)
    ops.aem("interface", 1, 2, 2*b, 0.8, 2*b, 1.2, 4, "-E", E, "-G", G)
    assert ops.aem("analyze", n_steps, dt) == 0
    q_cpp = np.asarray(ops.aem("blockData", "disp"), dtype=float)
    v_cpp = np.asarray(ops.aem("blockData", "vel"), dtype=float)
    peak_c = int(ops.aem("info", "peakContacts"))
    ops.wipe()

    assert peak_c >= 2, "Falling block 3 must impact block 2 to exercise block-block + N4 damping parity"
    assert np.allclose(q_cpp, q_ora, atol=1.0e-11, rtol=1.0e-10), f"Elastic parity disp diff: {np.max(np.abs(q_cpp - q_ora)):.3e}"
    assert np.allclose(v_cpp, v_ora, atol=1.0e-10, rtol=1.0e-10), f"Elastic parity vel diff: {np.max(np.abs(v_cpp - v_ora)):.3e}"


def test_mode_f_2d_oracle_vs_cpp_cracking_agreement():
    """R5-3 / N5 cross-check: run a 3-block concrete cracking + separating +
    ground-impacting trajectory in Phase-0 Python aem2d_oracle.py and live C++
    opensees.pyd, verifying qualitative & quantitative agreement (~2-3%) across
    the Phase-0 vs R3/R4 concrete-law refinements."""
    import sys
    from pathlib import Path

    proto_dir = str(Path(__file__).resolve().parents[1] / "aem_prototypes")
    if proto_dir not in sys.path:
        sys.path.insert(0, proto_dir)
    import aem2d_oracle as ora

    b = 0.4
    T = 0.3
    rho = 2400.0
    E, G = 20.0e9, 8.3e9
    gx, gy = 0.0, -300.0  # strong gravity fractures cantilever & separates root interface
    dt = 2.0e-5
    n_steps = 1000

    # 1. Python oracle model
    m_ora = ora.AEMModel2D()
    b0 = m_ora.add_block(ora.Block2D.from_polygon(0, np.array([[0.0, 0.8], [b, 0.8], [b, 1.2], [0.0, 1.2]]), T, rho, E, G, 0.5, 4.0))
    b1 = m_ora.add_block(ora.Block2D.from_polygon(1, np.array([[b, 0.8], [2*b, 0.8], [2*b, 1.2], [b, 1.2]]), T, rho, E, G, 0.5, 4.0))
    b2 = m_ora.add_block(ora.Block2D.from_polygon(2, np.array([[2*b, 0.8], [3*b, 0.8], [3*b, 1.2], [2*b, 1.2]]), T, rho, E, G, 0.5, 4.0))
    m_ora.fix_block(b0)
    mat_c = ora.MatrixMaterial2D(
        kind="concrete", E=E, G=G, ft=1.0e6, fc=25.0e6, eps_c0=0.002, eps_cu=0.006,
        tau0=1.5e6, mu=0.65, res_shear_factor=0.2, eps_sep=0.01, tension_softening_eps=0.001,
    )
    m_ora.add_interface(b0, b1, np.array([b, 0.8]), np.array([b, 1.2]), 4, mat_c)
    m_ora.add_interface(b1, b2, np.array([2*b, 0.8]), np.array([2*b, 1.2]), 4, mat_c)
    m_ora.contact = ora.ContactEngine2D(
        m_ora.blocks, nf=5.0e-3, sf=1.0e-3, ground_y=0.0,
        ground_E=E, ground_mu=0.5, ground_rebound_n=4.0, visc_ratio=0.1,
    )
    fg_ora = m_ora.gravity_vector(gy)
    m_ora.run_explicit(
        t_end=n_steps * dt, dt=dt, f_ext_fn=lambda _t: fg_ora,
        mass_damping=0.0, stiff_damping=0.0, record_every=n_steps,
    )
    q_ora = m_ora.q.copy()
    v_ora = m_ora.v.copy()
    sep_ora = sum(1 for ifc in m_ora.interfaces if ifc.separated)

    # 2. Live C++ opensees.pyd model (identical inputs)
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem(
        "init", 1,
        "-nf", 5.0e-3, "-sf", 1.0e-3,
        "-ground", 0.0, E, 0.5, 4.0,
        "-visc", 0.1, "-stiffDamp", 0.0, "-massDamp", 0.0,
        "-gravity", gx, gy,
    )
    ops.aem("block", 0, T, rho, "-verts", 4, 0.0, 0.8, b, 0.8, b, 1.2, 0.0, 1.2, "-E", E, "-G", G, "-mu", 0.5, "-reboundN", 4.0)
    ops.aem("block", 1, T, rho, "-verts", 4, b, 0.8, 2*b, 0.8, 2*b, 1.2, b, 1.2, "-E", E, "-G", G, "-mu", 0.5, "-reboundN", 4.0)
    ops.aem("block", 2, T, rho, "-verts", 4, 2*b, 0.8, 3*b, 0.8, 3*b, 1.2, 2*b, 1.2, "-E", E, "-G", G, "-mu", 0.5, "-reboundN", 4.0)
    ops.aem("fix", 0, 1, 1, 1)
    c_args = ["-concrete", 1.0e6, 25.0e6, 0.002, 0.006, 1.5e6, 0.65, 0.2, 0.01, 0.001]
    ops.aem("interface", 0, 1, b, 0.8, b, 1.2, 4, "-E", E, "-G", G, *c_args)
    ops.aem("interface", 1, 2, 2*b, 0.8, 2*b, 1.2, 4, "-E", E, "-G", G, *c_args)
    assert ops.aem("analyze", n_steps, dt) == 0
    q_cpp = np.asarray(ops.aem("blockData", "disp"), dtype=float)
    v_cpp = np.asarray(ops.aem("blockData", "vel"), dtype=float)
    sep_cpp = int(ops.aem("info", "numSeparated"))
    ops.wipe()

    assert sep_cpp >= 1 and sep_cpp == sep_ora
    # Phase-0 Python oracle uses the original concrete spring law (before C++ R3/R4
    # eps_cut_c & shear-crack secant refinements), so across 1000 nonlinear fracture +
    # post-separation contact steps the two independent implementations agree within ~2%
    # on displacements and tip fall velocity.
    assert np.allclose(q_cpp, q_ora, atol=2.0e-3, rtol=0.05), f"Oracle vs C++ disp diff: {np.max(np.abs(q_cpp - q_ora)):.3e}"
    assert np.allclose(v_cpp, v_ora, atol=0.4, rtol=0.08), f"Oracle vs C++ vel diff: {np.max(np.abs(v_cpp - v_ora)):.3e}"
    assert abs(v_cpp[7] - v_ora[7]) / abs(v_ora[7]) < 0.03
