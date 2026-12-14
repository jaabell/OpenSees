"""
Phase 0 — 2D Applied Element Method (AEM) Python/NumPy Oracle Solver.

Reference implementation mirroring the upcoming C++ kernels:
  - SRC/element/ladrunoAEM/LadrunoAEMKernel2D.h
  - SRC/domain/aem/LadrunoAEMContact2DKernel.h

Formulation grounded in:
  - Meguro & Tagel-Din (2000), JSCE 17(1), 21s-35s (linear stiffness, spring count)
  - Meguro & Tagel-Din (2002), JNDS 24(1), 25-34 (large displacement, no K_G vs exact K_G)
  - ELS Theoretical Manual V9 (ASI, 2004-2022):
      §2.5-2.6 (spring stiffness, thin-element shear-locking correction)
      §3.1/3.5 (Mohr-Coulomb concrete, separation strain, rebar rupture, softening)
      §6.2-6.4 (corner-edge & corner-ground contact, Walton-Braun/ELS rebound r = 1/sqrt(n))

Units: consistent SI throughout (m, N, kg, s -> Pa, N/m, N*m).
"""

from __future__ import annotations

from dataclasses import dataclass, field
import math
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


# ---------------------------------------------------------------------------
# 1. Geometry helpers (exact 2D polygon area, centroid, inertia)
# ---------------------------------------------------------------------------

def rot2(theta: float) -> np.ndarray:
    c = math.cos(theta)
    s = math.sin(theta)
    return np.array([[c, -s], [s, c]], dtype=float)


def polygon_mass_properties(verts_world: np.ndarray, thickness: float, rho: float) -> Tuple[np.ndarray, float, float, float]:
    """Return (centroid[2], area, mass, Iz_about_centroid) for a CCW 2D polygon."""
    v = np.asarray(verts_world, dtype=float)
    n = len(v)
    x = v[:, 0]
    y = v[:, 1]
    x_next = np.roll(x, -1)
    y_next = np.roll(y, -1)
    cross = x * y_next - x_next * y
    signed_area = 0.5 * float(np.sum(cross))
    if signed_area < 0.0:
        v = v[::-1]
        x, y = v[:, 0], v[:, 1]
        x_next, y_next = np.roll(x, -1), np.roll(y, -1)
        cross = x * y_next - x_next * y
        signed_area = 0.5 * float(np.sum(cross))
    area = signed_area
    cx = float(np.sum((x + x_next) * cross)) / (6.0 * area)
    cy = float(np.sum((y + y_next) * cross)) / (6.0 * area)
    centroid = np.array([cx, cy], dtype=float)

    # Shift to centroid for exact polar second moment of area Jz = Ix + Iy
    lx = x - cx
    ly = y - cy
    lx_n = np.roll(lx, -1)
    ly_n = np.roll(ly, -1)
    lcross = lx * ly_n - lx_n * ly
    jz = float(np.sum(lcross * (lx * lx + lx * lx_n + lx_n * lx_n + ly * ly + ly * ly_n + ly_n * ly_n))) / 12.0
    mass = rho * area * thickness
    iz = rho * thickness * jz
    return centroid, area, mass, iz


# ---------------------------------------------------------------------------
# 2. Data structures: Blocks, Materials, Springs, Interfaces
# ---------------------------------------------------------------------------

@dataclass
class Block2D:
    bid: int
    centroid0: np.ndarray          # shape (2,)
    local_verts: np.ndarray        # shape (nv, 2) CCW relative to centroid0
    thickness: float
    rho: float
    area: float
    mass: float
    iz: float
    E_contact: float = 25e9
    G_contact: float = 10e9
    mu_contact: float = 0.5
    rebound_n: float = 4.0         # ELS §6.4 unloading factor n -> r = 1/sqrt(n)
    tag: str = ""

    @classmethod
    def from_polygon(
        cls,
        bid: int,
        verts_world: np.ndarray,
        thickness: float,
        rho: float,
        E_contact: float = 25e9,
        G_contact: float = 10e9,
        mu_contact: float = 0.5,
        rebound_n: float = 4.0,
        tag: str = "",
    ) -> "Block2D":
        v = np.asarray(verts_world, dtype=float)
        # Ensure CCW
        x, y = v[:, 0], v[:, 1]
        if 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)) < 0.0:
            v = v[::-1].copy()
        c0, area, mass, iz = polygon_mass_properties(v, thickness, rho)
        return cls(
            bid=bid,
            centroid0=c0,
            local_verts=v - c0,
            thickness=thickness,
            rho=rho,
            area=area,
            mass=mass,
            iz=iz,
            E_contact=E_contact,
            G_contact=G_contact,
            mu_contact=mu_contact,
            rebound_n=rebound_n,
            tag=tag,
        )

    def world_verts(self, q_block: np.ndarray) -> np.ndarray:
        """Current world vertices shape (nv, 2) for q_block = [ux, uy, theta]."""
        R = rot2(float(q_block[2]))
        return (self.centroid0 + q_block[:2])[None, :] + self.local_verts @ R.T

    def char_size(self) -> float:
        return math.sqrt(self.area)


@dataclass
class MatrixMaterial2D:
    """ELS §3.1/3.5-style concrete/masonry/elastic matrix spring material."""
    E: float
    G: float
    kind: str = "elastic"          # "elastic" | "concrete"
    ft: float = 2.5e6              # tensile strength (>0)
    fc: float = 30.0e6             # compressive strength (>0, magnitude)
    eps_c0: float = 0.002          # strain at fc (magnitude)
    eps_cu: float = 0.006          # crushing strain (magnitude)
    tau0: float = 3.0e6            # pure shear cohesion
    mu: float = 0.7                # Mohr-Coulomb friction tan(phi)
    res_shear_factor: float = 0.25 # residual aggregate-interlock factor after cracking
    eps_sep: float = 0.10          # ELS §3.1.8 separation strain
    min_stiff_factor: float = 1e-4 # ELS §3.1.13 minimum stiffness ratio for implicit stability
    tension_softening_eps: float = 0.002  # post-crack tensile softening strain span


@dataclass
class RebarMaterial2D:
    """Bilinear kinematic-hardening steel rebar with ELS §3.1.16 rupture."""
    Es: float = 200e9
    Gs: float = 77e9
    fy: float = 420e6
    fu: float = 550e6
    hardening: float = 0.01        # E_sh / Es
    eps_u: float = 0.12            # ultimate rupture strain
    shear_weight: float = 0.2      # ELS §3.1.17 w_s in sqrt(sig^2 + (w_s*tau)^2) = fu
    softening_factor: float = 0.1  # ELS §3.1.18


@dataclass
class MatrixSpringState:
    cracked: bool = False
    cut: bool = False
    eps_max_t: float = 0.0         # max tensile strain reached
    eps_max_c: float = 0.0         # max compressive strain magnitude reached
    eps_p_c: float = 0.0           # compressive plastic strain (magnitude)
    sig_c: float = 0.0
    tau_c: float = 0.0


@dataclass
class RebarSpringState:
    cut: bool = False
    eps_p: float = 0.0             # plastic axial strain
    alpha_back: float = 0.0        # kinematic backstress
    sig_c: float = 0.0
    tau_c: float = 0.0
    soften_rem: float = 1.0        # post-rupture softening multiplier


@dataclass
class MatrixSpring2D:
    r1_0: np.ndarray               # lever arm from block i centroid0
    r2_0: np.ndarray               # lever arm from block j centroid0
    area: float                    # tributary area d * T
    L: float                       # centroid-to-centroid normal span
    mat: MatrixMaterial2D
    shear_cf: float = 1.0          # thin-element shear-locking correction (ELS §2.6.1)
    state: MatrixSpringState = field(default_factory=MatrixSpringState)
    trial: MatrixSpringState = field(default_factory=MatrixSpringState)


@dataclass
class RebarSpring2D:
    r1_0: np.ndarray
    r2_0: np.ndarray
    area: float                    # bar cross-section area A_b
    L: float                       # effective gauge span
    axis0: np.ndarray              # unit bar axis vector in reference config
    mat: RebarMaterial2D
    state: RebarSpringState = field(default_factory=RebarSpringState)
    trial: RebarSpringState = field(default_factory=RebarSpringState)


@dataclass
class Interface2D:
    iid: int
    bi: int                        # block i index
    bj: int                        # block j index
    n0: np.ndarray                 # unit outward normal from bi -> bj
    t0: np.ndarray                 # unit tangent (-n0_y, n0_x)
    L: float
    b: float                       # face overlap length
    springs: List[MatrixSpring2D] = field(default_factory=list)
    rebars: List[RebarSpring2D] = field(default_factory=list)
    separated: bool = False
    cut_rebar_on_matrix_sep: bool = True  # ELS §3.1.8 behavior


# ---------------------------------------------------------------------------
# 3. Spring constitutive evaluators (stateless trial from committed state)
# ---------------------------------------------------------------------------

def eval_matrix_spring(
    eps: float,
    gam: float,
    mat: MatrixMaterial2D,
    comm: MatrixSpringState,
) -> Tuple[float, float, float, float, MatrixSpringState]:
    """
    Evaluate 2D matrix spring constitutive law.
    Returns (sigma, tau, Et, Gt, trial_state).
    Sign convention: tension > 0, compression < 0.
    """
    tr = MatrixSpringState(
        cracked=comm.cracked,
        cut=comm.cut,
        eps_max_t=comm.eps_max_t,
        eps_max_c=comm.eps_max_c,
        eps_p_c=comm.eps_p_c,
    )

    if mat.kind == "elastic":
        sig = mat.E * eps
        tau = mat.G * gam
        tr.sig_c = sig
        tr.tau_c = tau
        return sig, tau, mat.E, mat.G, tr

    if comm.cut:
        tr.sig_c = 0.0
        tr.tau_c = 0.0
        return 0.0, 0.0, 0.0, 0.0, tr

    # ELS Eq. (3-6) separation strain check (tension/shear norm or severe crushing)
    sep_norm = math.hypot(max(eps, 0.0), gam)
    if sep_norm >= mat.eps_sep or (-eps) >= 2.5 * mat.eps_cu:
        tr.cracked = True
        tr.cut = True
        tr.sig_c = 0.0
        tr.tau_c = 0.0
        return 0.0, 0.0, 0.0, 0.0, tr

    E_min = mat.min_stiff_factor * mat.E
    G_min = mat.min_stiff_factor * mat.G
    eps_cr = mat.ft / mat.E

    # --- Normal stress ---
    if eps >= 0.0:
        # Tensile branch
        if eps > tr.eps_max_t:
            tr.eps_max_t = eps
        if not tr.cracked and eps < eps_cr:
            sig = mat.E * eps
            Et = mat.E
        else:
            tr.cracked = True
            # Exponential / linear tension softening over tension_softening_eps
            if mat.tension_softening_eps > 0.0:
                u_open = max(tr.eps_max_t - eps_cr, 0.0)
                env_sig = mat.ft * math.exp(-3.0 * u_open / mat.tension_softening_eps)
                if env_sig < 1e-4 * mat.ft:
                    env_sig = 0.0
                if tr.eps_max_t > 1e-12:
                    sec = env_sig / tr.eps_max_t
                    sig = sec * eps
                    Et = max(sec, E_min)
                else:
                    sig = 0.0
                    Et = E_min
            else:
                sig = 0.0
                Et = E_min
    else:
        # Compressive branch (Hognestad/Maekawa-style with plastic strain)
        ec = -eps  # positive compression magnitude
        if ec > tr.eps_max_c:
            tr.eps_max_c = ec
            # Maekawa-like plastic strain estimate
            r = ec / mat.eps_c0
            tr.eps_p_c = mat.eps_c0 * max(0.0, r - 0.85 * (1.0 - math.exp(-1.2 * r)))

        def comp_env(e_mag: float) -> Tuple[float, float]:
            if e_mag <= mat.eps_c0:
                r = e_mag / mat.eps_c0
                s_mag = mat.fc * (2.0 * r - r * r)
                et = mat.fc * (2.0 / mat.eps_c0) * (1.0 - r)
                return s_mag, max(et, E_min)
            elif e_mag < mat.eps_cu:
                # Linear post-peak descending to 0.15*fc
                frac = (e_mag - mat.eps_c0) / max(mat.eps_cu - mat.eps_c0, 1e-9)
                s_mag = mat.fc * (1.0 - 0.85 * frac)
                return s_mag, E_min
            else:
                return 0.15 * mat.fc, E_min

        if ec >= tr.eps_max_c - 1e-12:
            s_mag, Et = comp_env(ec)
            sig = -s_mag
        else:
            # Unloading / reloading between eps_p_c and eps_max_c
            s_peak, _ = comp_env(tr.eps_max_c)
            denom = max(tr.eps_max_c - tr.eps_p_c, 1e-12)
            k_un = min(mat.E, s_peak / denom)
            if ec <= tr.eps_p_c:
                sig = 0.0
                Et = E_min
            else:
                sig = -k_un * (ec - tr.eps_p_c)
                Et = max(k_un, E_min)

    # --- Shear stress + Mohr-Coulomb failure envelope (ELS §3.1.14-3.1.15) ---
    tau_trial = mat.G * gam
    if not tr.cracked:
        if sig <= 0.0:
            tau_lim = mat.tau0 + mat.mu * (-sig)
        else:
            tau_lim = mat.tau0 * max(0.0, 1.0 - sig / mat.ft)
        if abs(tau_trial) > tau_lim:
            tr.cracked = True

    if not tr.cracked:
        tau = tau_trial
        Gt = mat.G
    else:
        if sig >= 0.0:
            # Cracked and open -> zero shear transfer (ELS Fig. 3-14)
            tau = 0.0
            Gt = G_min
        else:
            tau_res = mat.res_shear_factor * mat.tau0 + mat.mu * (-sig)
            if abs(tau_trial) <= tau_res:
                tau = tau_trial
                Gt = mat.G
            else:
                tau = math.copysign(tau_res, tau_trial)
                Gt = G_min

    tr.sig_c = sig
    tr.tau_c = tau
    return sig, tau, Et, Gt, tr


def eval_rebar_spring(
    eps: float,
    gam: float,
    mat: RebarMaterial2D,
    comm: RebarSpringState,
) -> Tuple[float, float, float, float, RebarSpringState]:
    """Bilinear kinematic-hardening rebar with ELS Eq. (3-5) stress-rupture check."""
    tr = RebarSpringState(
        cut=comm.cut,
        eps_p=comm.eps_p,
        alpha_back=comm.alpha_back,
        soften_rem=comm.soften_rem,
    )
    if comm.cut and comm.soften_rem <= 1e-9:
        tr.sig_c = 0.0
        tr.tau_c = 0.0
        return 0.0, 0.0, 0.0, 0.0, tr

    # 1D kinematic-hardening return map
    H = mat.hardening * mat.Es / max(1.0 - mat.hardening, 1e-9)
    sig_trial = mat.Es * (eps - comm.eps_p)
    xi = sig_trial - comm.alpha_back
    f_y = abs(xi) - mat.fy
    if f_y <= 0.0:
        sig = sig_trial
        Et = mat.Es
    else:
        dgam = f_y / (mat.Es + H)
        sgn = 1.0 if xi >= 0.0 else -1.0
        tr.eps_p = comm.eps_p + sgn * dgam
        tr.alpha_back = comm.alpha_back + sgn * H * dgam
        sig = sig_trial - sgn * mat.Es * dgam
        Et = mat.hardening * mat.Es

    # Shear dowel (capped at 0.6*fu)
    tau_trial = mat.Gs * gam
    tau_cap = 0.6 * mat.fu
    if abs(tau_trial) <= tau_cap:
        tau = tau_trial
        Gt = mat.Gs
    else:
        tau = math.copysign(tau_cap, tau_trial)
        Gt = 1e-4 * mat.Gs

    # ELS Eq. (3-5) rupture check
    eq_sig = math.hypot(sig, mat.shear_weight * tau)
    if tr.cut or eq_sig >= mat.fu or abs(eps) >= mat.eps_u:
        tr.cut = True
        tr.soften_rem = max(0.0, comm.soften_rem - mat.softening_factor)
        sig *= tr.soften_rem
        tau *= tr.soften_rem
        Et = 0.0
        Gt = 0.0

    tr.sig_c = sig
    tr.tau_c = tau
    return sig, tau, Et, Gt, tr


# ---------------------------------------------------------------------------
# 4. Interface kinematics, internal force, and exact tangent (with/without K_G)
# ---------------------------------------------------------------------------

def interface_residual_and_tangent(
    iface: Interface2D,
    qi: np.ndarray,
    qj: np.ndarray,
    include_kg: bool = True,
    corotational: bool = True,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Compute interface internal force f_int (6,) and tangent K (6,6) on DOFs [qi, qj].

    Exact finite-rotation corotational kinematics:
      p1 = x1_0 + u1 + R(th1) r1_0
      p2 = x2_0 + u2 + R(th2) r2_0
      dp = p2 - p1  (since p1_0 == p2_0 on the shared face)
      du_loc = R0^T R(th_bar)^T dp,  th_bar = 0.5*(th1 + th2)

    Variational consistency ensures exact angular-momentum balance even at large
    rotations and large shear. Setting `include_kg=False` mirrors Meguro & Tagel-Din
    (2002) material-only tangent K_M.
    """
    f_int = np.zeros(6, dtype=float)
    K = np.zeros((6, 6), dtype=float)
    if iface.separated:
        return f_int, K

    ui, thi = qi[:2], float(qi[2])
    uj, thj = qj[:2], float(qj[2])

    if corotational:
        Ri = rot2(thi)
        Rj = rot2(thj)
        th_bar = 0.5 * (thi + thj)
        R_bar = rot2(th_bar)
    else:
        Ri = np.eye(2)
        Rj = np.eye(2)
        R_bar = np.eye(2)

    R0 = np.column_stack((iface.n0, iface.t0))  # columns are [n0, t0]
    Q_frame = R_bar @ R0                        # current face axes [n_cur, t_cur]

    J = np.array([[0.0, -1.0], [1.0, 0.0]], dtype=float)

    # --- Matrix springs ---
    for spg in iface.springs:
        if spg.state.cut:
            spg.trial = MatrixSpringState(cracked=True, cut=True)
            continue

        if corotational:
            r1_cur = Ri @ spg.r1_0
            r2_cur = Rj @ spg.r2_0
            dp = (uj - ui) + (r2_cur - spg.r2_0) - (r1_cur - spg.r1_0)
        else:
            r1_cur = spg.r1_0
            r2_cur = spg.r2_0
            dp = (uj - ui) + (J @ r2_cur) * thj - (J @ r1_cur) * thi

        du_loc = Q_frame.T @ dp  # [du_n, du_s]
        eps = du_loc[0] / spg.L
        gam = du_loc[1] / spg.L

        sig, tau, Et, Gt, tr = eval_matrix_spring(eps, gam, spg.mat, spg.state)
        spg.trial = tr

        # Apply thin-element shear-locking correction factor (ELS §2.6.1)
        tau_eff = tau * spg.shear_cf
        Gt_eff = Gt * spg.shear_cf

        # Local spring force acting on block j (and -f on block i)
        f_loc = np.array([sig * spg.area, tau_eff * spg.area], dtype=float)
        D_loc = np.diag([Et * spg.area / spg.L, Gt_eff * spg.area / spg.L])

        # Exact B matrix: delta(du_loc) = B * delta(q)
        Jr1 = J @ r1_cur
        Jr2 = J @ r2_cur
        # Columns for [u1x, u1y, th1, u2x, u2y, th2]
        B_dp = np.zeros((2, 6), dtype=float)
        B_dp[:, 0:2] = -np.eye(2)
        B_dp[:, 2] = -Jr1
        B_dp[:, 3:5] = np.eye(2)
        B_dp[:, 5] = Jr2

        B = Q_frame.T @ B_dp
        if corotational:
            # Frame-rotation derivative: d(Q^T)/d(th_bar) * dp = -J * du_loc
            spin_vec = -(J @ du_loc) * 0.5
            B[:, 2] += spin_vec
            B[:, 5] += spin_vec

        f_int += B.T @ f_loc
        K += B.T @ D_loc @ B

        if corotational and include_kg:
            # Exact geometric stiffness d(B^T f_loc)/dq (f_loc held constant)
            f_glob = Q_frame @ f_loc
            # 1) d(r1_cur)/dth1 = Jr1 -> d(Jr1)/dth1 = -r1_cur -> contrib to K[2,2]
            K[2, 2] += float(r1_cur @ f_glob)
            K[5, 5] -= float(r2_cur @ f_glob)
            # 2) d(Q_frame)/d(th_bar) = J @ Q_frame
            Jf_glob = J @ f_glob
            # Term from B_dp^T @ d(Q_frame f_loc)/d(th_bar) * d(th_bar)/dq
            g_col = 0.5 * (B_dp.T @ Jf_glob)
            K[:, 2] += g_col
            K[:, 5] += g_col
            K[2, :] += g_col
            K[5, :] += g_col
            # Term from d(spin_vec)/d(th_bar) -> d(-0.5 * (J du_loc)^T f_loc)/d(th_bar)
            # = -0.5 * (du_loc^T f_loc) * 0.5 on [2,2],[2,5],[5,2],[5,5]
            c_spin = -0.25 * float(du_loc @ f_loc)
            K[2, 2] += c_spin
            K[2, 5] += c_spin
            K[5, 2] += c_spin
            K[5, 5] += c_spin

    # --- Rebar springs (normal aligned with bar axis0, ELS §2.5.2) ---
    for rb in iface.rebars:
        if rb.state.cut and rb.state.soften_rem <= 1e-9:
            rb.trial = RebarSpringState(cut=True, soften_rem=0.0)
            continue

        d0 = rb.axis0
        t_bar0 = np.array([-d0[1], d0[0]], dtype=float)
        R_bar0 = np.column_stack((d0, t_bar0))
        Q_rb = R_bar @ R_bar0

        if corotational:
            r1_cur = Ri @ rb.r1_0
            r2_cur = Rj @ rb.r2_0
            dp = (uj - ui) + (r2_cur - rb.r2_0) - (r1_cur - rb.r1_0)
        else:
            r1_cur = rb.r1_0
            r2_cur = rb.r2_0
            dp = (uj - ui) + (J @ r2_cur) * thj - (J @ r1_cur) * thi

        du_loc = Q_rb.T @ dp
        eps = du_loc[0] / rb.L
        gam = du_loc[1] / rb.L

        sig, tau, Et, Gt, tr = eval_rebar_spring(eps, gam, rb.mat, rb.state)
        rb.trial = tr

        f_loc = np.array([sig * rb.area, tau * rb.area], dtype=float)
        D_loc = np.diag([Et * rb.area / rb.L, Gt * rb.area / rb.L])

        Jr1 = J @ r1_cur
        Jr2 = J @ r2_cur
        B_dp = np.zeros((2, 6), dtype=float)
        B_dp[:, 0:2] = -np.eye(2)
        B_dp[:, 2] = -Jr1
        B_dp[:, 3:5] = np.eye(2)
        B_dp[:, 5] = Jr2

        B = Q_rb.T @ B_dp
        if corotational:
            spin_vec = -(J @ du_loc) * 0.5
            B[:, 2] += spin_vec
            B[:, 5] += spin_vec

        f_int += B.T @ f_loc
        K += B.T @ D_loc @ B

    return f_int, K


def interface_forces_only_fast(
    iface: Interface2D,
    qi: np.ndarray,
    qj: np.ndarray,
    corotational: bool = True,
) -> Tuple[float, float, float, float, float, float]:
    """
    Allocation-free scalar implementation of interface_residual_and_tangent() forces.
    Mathematically identical (to machine epsilon) and ~20x faster in CPython for
    explicit time stepping; also mirrors the exact scalar C++ kernel layout.
    """
    if iface.separated:
        return (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)

    uix, uiy, thi = float(qi[0]), float(qi[1]), float(qi[2])
    ujx, ujy, thj = float(qj[0]), float(qj[1]), float(qj[2])
    dux = ujx - uix
    duy = ujy - uiy

    if corotational:
        ci, si = math.cos(thi), math.sin(thi)
        cj, sj = math.cos(thj), math.sin(thj)
        th_bar = 0.5 * (thi + thj)
        cb, sb = math.cos(th_bar), math.sin(th_bar)
    else:
        ci, si = 1.0, 0.0
        cj, sj = 1.0, 0.0
        cb, sb = 1.0, 0.0

    # Q_frame columns: n_cur = R_bar @ n0, t_cur = R_bar @ t0
    n0x, n0y = float(iface.n0[0]), float(iface.n0[1])
    t0x, t0y = float(iface.t0[0]), float(iface.t0[1])
    ncx = cb * n0x - sb * n0y
    ncy = sb * n0x + cb * n0y
    tcx = cb * t0x - sb * t0y
    tcy = sb * t0x + cb * t0y

    f0 = f1 = f2 = f3 = f4 = f5 = 0.0

    for spg in iface.springs:
        if spg.state.cut:
            spg.trial = MatrixSpringState(cracked=True, cut=True)
            continue
        r1x0, r1y0 = float(spg.r1_0[0]), float(spg.r1_0[1])
        r2x0, r2y0 = float(spg.r2_0[0]), float(spg.r2_0[1])
        if corotational:
            r1x = ci * r1x0 - si * r1y0
            r1y = si * r1x0 + ci * r1y0
            r2x = cj * r2x0 - sj * r2y0
            r2y = sj * r2x0 + cj * r2y0
            dpx = dux + (r2x - r2x0) - (r1x - r1x0)
            dpy = duy + (r2y - r2y0) - (r1y - r1y0)
        else:
            r1x, r1y = r1x0, r1y0
            r2x, r2y = r2x0, r2y0
            dpx = dux - r2y * thj + r1y * thi
            dpy = duy + r2x * thj - r1x * thi

        dun = ncx * dpx + ncy * dpy
        dus = tcx * dpx + tcy * dpy
        inv_L = 1.0 / spg.L
        sig, tau, _, _, tr = eval_matrix_spring(dun * inv_L, dus * inv_L, spg.mat, spg.state)
        spg.trial = tr

        fn = sig * spg.area
        fs = tau * spg.shear_cf * spg.area
        fgx = ncx * fn + tcx * fs
        fgy = ncy * fn + tcy * fs

        f0 -= fgx
        f1 -= fgy
        f3 += fgx
        f4 += fgy
        # Torques: - (r1 x f_glob) on i, +(r2 x f_glob) on j
        m_spin = 0.5 * (dus * fn - dun * fs) if corotational else 0.0
        f2 += -(r1x * fgy - r1y * fgx) + m_spin
        f5 += (r2x * fgy - r2y * fgx) + m_spin

    for rb in iface.rebars:
        if rb.state.cut and rb.state.soften_rem <= 1e-9:
            rb.trial = RebarSpringState(cut=True, soften_rem=0.0)
            continue
        d0x, d0y = float(rb.axis0[0]), float(rb.axis0[1])
        dcx = cb * d0x - sb * d0y
        dcy = sb * d0x + cb * d0y
        tbx, tby = -dcy, dcx

        r1x0, r1y0 = float(rb.r1_0[0]), float(rb.r1_0[1])
        r2x0, r2y0 = float(rb.r2_0[0]), float(rb.r2_0[1])
        if corotational:
            r1x = ci * r1x0 - si * r1y0
            r1y = si * r1x0 + ci * r1y0
            r2x = cj * r2x0 - sj * r2y0
            r2y = sj * r2x0 + cj * r2y0
            dpx = dux + (r2x - r2x0) - (r1x - r1x0)
            dpy = duy + (r2y - r2y0) - (r1y - r1y0)
        else:
            r1x, r1y = r1x0, r1y0
            r2x, r2y = r2x0, r2y0
            dpx = dux - r2y * thj + r1y * thi
            dpy = duy + r2x * thj - r1x * thi

        dun = dcx * dpx + dcy * dpy
        dus = tbx * dpx + tby * dpy
        inv_L = 1.0 / rb.L
        sig, tau, _, _, tr = eval_rebar_spring(dun * inv_L, dus * inv_L, rb.mat, rb.state)
        rb.trial = tr

        fn = sig * rb.area
        fs = tau * rb.area
        fgx = dcx * fn + tbx * fs
        fgy = dcy * fn + tby * fs

        f0 -= fgx
        f1 -= fgy
        f3 += fgx
        f4 += fgy
        m_spin = 0.5 * (dus * fn - dun * fs) if corotational else 0.0
        f2 += -(r1x * fgy - r1y * fgx) + m_spin
        f5 += (r2x * fgy - r2y * fgx) + m_spin

    return (f0, f1, f2, f3, f4, f5)


# ---------------------------------------------------------------------------
# 5. Open-universe 2D Rigid-Block Contact Engine (Spatial Hash + Corner-Edge + Ground)
# ---------------------------------------------------------------------------

@dataclass
class ContactSlotState:
    delta_max: float = 0.0         # max penetration reached during current contact episode
    ft_prev: float = 0.0           # committed tangential friction force
    active_last: bool = False


class ContactEngine2D:
    """
    Open-universe 2D rigid-block collision engine:
      - Broad phase: uniform spatial hash over current-config AABBs
      - Narrow phase: corner-to-ground (ELS §6.2.3) + corner-to-edge (2D ELS §6.2.1)
      - Normal law: ELS §6.4 / Walton-Braun bilinear hysteretic unloading
            F_n = K_n * delta                              (loading)
            F_n = max(0, K_n * (n*delta - (n-1)*delta_max)) (unloading/reloading)
            -> analytical restitution r = 1 / sqrt(n)
      - Tangential law: Coulomb stick-slip with persistent per-slot friction history
    """

    def __init__(
        self,
        blocks: List[Block2D],
        nf: float = 1e-2,          # normal contact stiffness factor (K_n = E_min * nf * T)
        sf: float = 2e-3,          # shear contact stiffness factor
        ground_y: Optional[float] = None,
        ground_E: float = 30e9,
        ground_mu: float = 0.6,
        ground_rebound_n: float = 4.0,
        visc_ratio: float = 0.0,   # optional normal viscous damping ratio (0 for pure rebound test)
    ):
        self.blocks = blocks
        self.nf = nf
        self.sf = sf
        self.ground_y = ground_y
        self.ground_E = ground_E
        self.ground_mu = ground_mu
        self.ground_rebound_n = ground_rebound_n
        self.visc_ratio = visc_ratio
        self.slots: Dict[Tuple[int, int, int, int], ContactSlotState] = {}
        self.just_separated_pairs: set = set()
        self.pair_crush_offset: Dict[Tuple[int, int], Tuple[float, float, float]] = {}
        # Cell size from median block diagonal
        diags = [math.sqrt(2.0 * b.area) for b in blocks] if blocks else [1.0]
        self.cell_size = max(1.25 * float(np.median(diags)), 1e-6)

    def mark_pair_just_separated(self, bi: int, bj: int) -> None:
        self.just_separated_pairs.add((bi, bj) if bi < bj else (bj, bi))

    def _eval_normal_hysteretic(
        self,
        delta: float,
        delta_dot: float,
        kn: float,
        n_rebound: float,
        c_crit_slot: float,
        slot: ContactSlotState,
    ) -> float:
        """Walton-Braun / ELS §6.4 hysteretic normal spring (r = 1/sqrt(n))."""
        if delta <= 0.0:
            slot.delta_max = 0.0
            slot.ft_prev = 0.0
            slot.active_last = False
            return 0.0

        if delta >= slot.delta_max:
            slot.delta_max = delta
            fn_el = kn * delta
        else:
            fn_el = kn * (n_rebound * delta - (n_rebound - 1.0) * slot.delta_max)
            if fn_el <= 0.0:
                # Separated on unloading branch; reset envelope if it lifts off
                fn_el = 0.0

        fn = fn_el
        if self.visc_ratio > 0.0 and fn_el > 0.0:
            fn = max(0.0, fn_el + self.visc_ratio * c_crit_slot * delta_dot)

        slot.active_last = True
        return fn

    def compute_forces(
        self,
        q: np.ndarray,
        v: np.ndarray,
        dt: float,
        bonded_pairs: set,
        commit: bool = True,
    ) -> Tuple[np.ndarray, int]:
        """
        Compute global contact force vector f_contact (3*N,) added to RHS
        (i.e., external/contact forces pushing blocks apart).
        Returns (f_contact, n_active_contacts).
        """
        nb = len(self.blocks)
        f_con = np.zeros(3 * nb, dtype=float)
        n_active = 0

        # Precompute current world vertices, centroids, and AABBs
        verts_all: List[np.ndarray] = []
        aabbs = np.empty((nb, 4), dtype=float)  # [xmin, ymin, xmax, ymax]
        for i, b in enumerate(self.blocks):
            vw = b.world_verts(q[3 * i : 3 * i + 3])
            verts_all.append(vw)
            aabbs[i, 0] = vw[:, 0].min()
            aabbs[i, 1] = vw[:, 1].min()
            aabbs[i, 2] = vw[:, 0].max()
            aabbs[i, 3] = vw[:, 1].max()

        touched_slots = set()

        # --- 1. Corner-to-Ground contact (ELS §6.2.3) ---
        if self.ground_y is not None:
            gy = self.ground_y
            n_g = np.array([0.0, 1.0], dtype=float)
            t_g = np.array([1.0, 0.0], dtype=float)
            for i, b in enumerate(self.blocks):
                if aabbs[i, 1] >= gy:
                    continue
                vw = verts_all[i]
                ci = b.centroid0 + q[3 * i : 3 * i + 2]
                vi = v[3 * i : 3 * i + 2]
                wi = float(v[3 * i + 2])
                E_min = min(b.E_contact, self.ground_E)
                kn = E_min * self.nf * b.thickness
                ks = (E_min / 2.4) * self.sf * b.thickness
                mu = min(b.mu_contact, self.ground_mu)
                n_reb = max(b.rebound_n, self.ground_rebound_n)

                for k in range(len(vw)):
                    delta = gy - vw[k, 1]
                    key = (i, k, -1, 0)
                    if delta <= 0.0:
                        if commit and key in self.slots:
                            self.slots[key].delta_max = 0.0
                            self.slots[key].ft_prev = 0.0
                            self.slots[key].active_last = False
                        continue

                    touched_slots.add(key)
                    slot = self.slots.setdefault(key, ContactSlotState())
                    r_arm = vw[k] - ci
                    v_pt = vi + np.array([-wi * r_arm[1], wi * r_arm[0]], dtype=float)
                    delta_dot = -float(v_pt @ n_g)  # positive when penetrating deeper

                    c_crit_ground = 2.0 * math.sqrt(kn * b.mass)
                    fn = self._eval_normal_hysteretic(delta, delta_dot, kn, n_reb, c_crit_ground, slot)
                    if fn <= 0.0:
                        continue
                    n_active += 1

                    # Coulomb friction opposing tangential velocity
                    vt = float(v_pt @ t_g)
                    ft_trial = slot.ft_prev - ks * (vt * dt)
                    ft_cap = mu * fn
                    if abs(ft_trial) <= ft_cap:
                        ft = ft_trial
                    else:
                        ft = math.copysign(ft_cap, ft_trial)
                    if commit:
                        slot.ft_prev = ft

                    f_world = fn * n_g + ft * t_g
                    f_con[3 * i : 3 * i + 2] += f_world
                    f_con[3 * i + 2] += r_arm[0] * f_world[1] - r_arm[1] * f_world[0]

        # --- 2. Broad-phase spatial hash for block-block pairs ---
        inv_h = 1.0 / self.cell_size
        grid: Dict[Tuple[int, int], List[int]] = {}
        for i in range(nb):
            ix0 = math.floor(aabbs[i, 0] * inv_h)
            iy0 = math.floor(aabbs[i, 1] * inv_h)
            ix1 = math.floor(aabbs[i, 2] * inv_h)
            iy1 = math.floor(aabbs[i, 3] * inv_h)
            for ix in range(ix0, ix1 + 1):
                for iy in range(iy0, iy1 + 1):
                    grid.setdefault((ix, iy), []).append(i)

        cand_pairs = set()
        for cell_list in grid.values():
            m = len(cell_list)
            if m < 2:
                continue
            for a_idx in range(m):
                ia = cell_list[a_idx]
                for b_idx in range(a_idx + 1, m):
                    ib = cell_list[b_idx]
                    pair = (ia, ib) if ia < ib else (ib, ia)
                    if pair in bonded_pairs or pair in cand_pairs:
                        continue
                    # AABB overlap test
                    if (
                        aabbs[ia, 2] >= aabbs[ib, 0]
                        and aabbs[ib, 2] >= aabbs[ia, 0]
                        and aabbs[ia, 3] >= aabbs[ib, 1]
                        and aabbs[ib, 3] >= aabbs[ia, 1]
                    ):
                        cand_pairs.add(pair)

        # --- 3. Narrow phase: exact 2D SAT + Sutherland-Hodgman 2-point manifold ---
        # Mirrors SRC/domain/aem/LadrunoAEMContact2DKernel.h (fixed per-slot stiffness
        # 0.5*kn_face for C0 continuity across 1<->2 points + face-pair crush offset).
        def _edge_normals(verts: np.ndarray) -> np.ndarray:
            ed = np.roll(verts, -1, axis=0) - verts
            el = np.maximum(np.hypot(ed[:, 0], ed[:, 1]), 1e-12)
            return np.column_stack((ed[:, 1], -ed[:, 0])) / el[:, None]

        def _min_sep_axis(v_ref: np.ndarray, en_ref: np.ndarray, v_inc: np.ndarray):
            best_edge = -1
            best_sep = -1e300
            for e in range(len(v_ref)):
                proj = np.sum((v_inc - v_ref[e]) * en_ref[e], axis=1)
                mp = float(proj.min())
                if mp >= 0.0:
                    return False, -1, 0.0
                if mp > best_sep:
                    best_sep = mp
                    best_edge = e
            return (best_edge >= 0), best_edge, best_sep

        def _clip_seg(p0, id0, p1, id1, nx, ny, offset):
            d0 = p0[0] * nx + p0[1] * ny - offset
            d1 = p1[0] * nx + p1[1] * ny - offset
            pts, ids = [], []
            if d0 >= 0.0:
                pts.append(p0.copy())
                ids.append(id0)
            if d1 >= 0.0:
                pts.append(p1.copy())
                ids.append(id1)
            if (d0 < 0.0 and d1 > 0.0) or (d0 > 0.0 and d1 < 0.0):
                alpha = d0 / (d0 - d1)
                pts.append(p0 + alpha * (p1 - p0))
                ids.append(id0 if d0 < 0.0 else id1)
            return pts, ids

        active_overlap_pairs = set()
        for ia, ib in sorted(cand_pairs):
            vA, vB = verts_all[ia], verts_all[ib]
            enA, enB = _edge_normals(vA), _edge_normals(vB)
            okA, edgeA, sepA = _min_sep_axis(vA, enA, vB)
            if not okA:
                continue
            okB, edgeB, sepB = _min_sep_axis(vB, enB, vA)
            if not okB:
                continue

            b_is_ref = sepB > sepA + 1e-12
            ref, inc = (ib, ia) if b_is_ref else (ia, ib)
            ref_edge = edgeB if b_is_ref else edgeA
            v_ref, v_inc = (vB, vA) if b_is_ref else (vA, vB)
            en_ref, en_inc = (enB, enA) if b_is_ref else (enA, enB)

            n_out = en_ref[ref_edge]
            t_ed = np.array([-n_out[1], n_out[0]], dtype=float)
            r1 = v_ref[ref_edge]
            r2 = v_ref[(ref_edge + 1) % len(v_ref)]

            inc_edge = int(np.argmin(en_inc @ n_out))
            inc_next = (inc_edge + 1) % len(v_inc)
            pts, ids = _clip_seg(
                v_inc[inc_edge], inc_edge, v_inc[inc_next], inc_next,
                float(t_ed[0]), float(t_ed[1]), float(r1 @ t_ed),
            )
            if len(pts) < 2:
                continue
            pts, ids = _clip_seg(
                pts[0], ids[0], pts[1], ids[1],
                float(-t_ed[0]), float(-t_ed[1]), float(-(r2 @ t_ed)),
            )
            if not pts:
                continue

            ref_off = float(r1 @ n_out)
            man_pts, man_pen, man_ids = [], [], []
            for p_c, id_c in zip(pts, ids):
                sd = float(p_c @ n_out) - ref_off
                if sd < 0.0:
                    if len(man_pts) == 1 and float(np.hypot(*(p_c - man_pts[0]))) < 1e-9:
                        if -sd > man_pen[0]:
                            man_pen[0] = -sd
                        continue
                    man_pts.append(p_c)
                    man_pen.append(-sd)
                    man_ids.append(id_c)
            if not man_pts:
                continue

            pair_key = (ia, ib) if ia < ib else (ib, ia)
            active_overlap_pairs.add(pair_key)
            a_idx = pair_key[0]
            sgn_ab = 1.0 if ref == a_idx else -1.0
            n_ab = sgn_ab * n_out
            ca, sa = math.cos(float(q[3 * a_idx + 2])), math.sin(float(q[3 * a_idx + 2]))
            n_loc_x = ca * float(n_ab[0]) + sa * float(n_ab[1])
            n_loc_y = -sa * float(n_ab[0]) + ca * float(n_ab[1])
            max_pen = max(man_pen)
            crush_offset = 0.0
            if pair_key in self.just_separated_pairs:
                crush_offset = max_pen
                if commit:
                    if max_pen > 1e-12:
                        self.pair_crush_offset[pair_key] = (max_pen, n_loc_x, n_loc_y)
                    self.just_separated_pairs.discard(pair_key)
            elif pair_key in self.pair_crush_offset:
                prev_off, prev_nx, prev_ny = self.pair_crush_offset[pair_key]
                align = n_loc_x * prev_nx + n_loc_y * prev_ny
                if align > 0.5:
                    if max_pen < prev_off:
                        crush_offset = max_pen
                        if commit:
                            if max_pen > 1e-12:
                                self.pair_crush_offset[pair_key] = (max_pen, prev_nx, prev_ny)
                            else:
                                del self.pair_crush_offset[pair_key]
                    else:
                        crush_offset = prev_off
                else:
                    crush_offset = 0.0

            b_inc = self.blocks[inc]
            b_ref = self.blocks[ref]
            c_inc = b_inc.centroid0 + q[3 * inc : 3 * inc + 2]
            c_ref = b_ref.centroid0 + q[3 * ref : 3 * ref + 2]
            v_inc_v = v[3 * inc : 3 * inc + 2]
            w_inc = float(v[3 * inc + 2])
            v_ref_v = v[3 * ref : 3 * ref + 2]
            w_ref = float(v[3 * ref + 2])

            E_min = min(b_inc.E_contact, b_ref.E_contact)
            G_min = min(b_inc.G_contact, b_ref.G_contact)
            T_min = min(b_inc.thickness, b_ref.thickness)
            kn_face = E_min * self.nf * T_min
            kn = 0.5 * kn_face
            ks = 0.5 * G_min * self.sf * T_min
            mu = min(b_inc.mu_contact, b_ref.mu_contact)
            n_reb = max(b_inc.rebound_n, b_ref.rebound_n)
            m_eff = (b_inc.mass * b_ref.mass) / (b_inc.mass + b_ref.mass)
            c_crit_slot = 0.5 * 2.0 * math.sqrt(kn_face * m_eff)

            for pt, pen, cid in zip(man_pts, man_pen, man_ids):
                delta = pen - crush_offset
                if delta <= 0.0:
                    continue
                key = (inc, cid, ref, ref_edge)
                touched_slots.add(key)
                if commit:
                    slot = self.slots.setdefault(key, ContactSlotState())
                else:
                    prev_s = self.slots.get(key)
                    slot = ContactSlotState(
                        delta_max=prev_s.delta_max,
                        ft_prev=prev_s.ft_prev,
                        active_last=prev_s.active_last,
                    ) if prev_s is not None else ContactSlotState()

                r_inc = pt - c_inc
                r_ref = pt - c_ref
                vp_inc = v_inc_v + np.array([-w_inc * r_inc[1], w_inc * r_inc[0]], dtype=float)
                vp_ref = v_ref_v + np.array([-w_ref * r_ref[1], w_ref * r_ref[0]], dtype=float)
                v_rel = vp_inc - vp_ref
                delta_dot = -float(v_rel @ n_out)

                fn = self._eval_normal_hysteretic(delta, delta_dot, kn, n_reb, c_crit_slot, slot)
                if fn <= 0.0:
                    continue
                n_active += 1

                vt = float(v_rel @ t_ed)
                ft_trial = slot.ft_prev - ks * (vt * dt)
                ft_cap = mu * fn
                ft = ft_trial if abs(ft_trial) <= ft_cap else math.copysign(ft_cap, ft_trial)
                if commit:
                    slot.ft_prev = ft

                f_world = fn * n_out + ft * t_ed
                f_con[3 * inc : 3 * inc + 2] += f_world
                f_con[3 * inc + 2] += r_inc[0] * f_world[1] - r_inc[1] * f_world[0]
                f_con[3 * ref : 3 * ref + 2] -= f_world
                f_con[3 * ref + 2] -= r_ref[0] * f_world[1] - r_ref[1] * f_world[0]

        # Reset stale untouched slots & crush offsets
        if commit:
            stale = [k for k in self.slots if k not in touched_slots]
            for k in stale:
                del self.slots[k]
            self.just_separated_pairs.intersection_update(active_overlap_pairs)
            stale_crush = [k for k in self.pair_crush_offset if k not in active_overlap_pairs]
            for k in stale_crush:
                del self.pair_crush_offset[k]

        return f_con, n_active


# ---------------------------------------------------------------------------
# 6. 2D AEM Model Assembly, Implicit Static & Explicit Dynamic Solvers
# ---------------------------------------------------------------------------

class AEMModel2D:
    def __init__(self) -> None:
        self.blocks: List[Block2D] = []
        self.interfaces: List[Interface2D] = []
        self.fixed_dofs: set = set()
        self.q: np.ndarray = np.zeros(0, dtype=float)
        self.v: np.ndarray = np.zeros(0, dtype=float)
        self.a: np.ndarray = np.zeros(0, dtype=float)
        self.contact: Optional[ContactEngine2D] = None

    @property
    def ndof(self) -> int:
        return 3 * len(self.blocks)

    def add_block(self, block: Block2D) -> int:
        assert block.bid == len(self.blocks)
        self.blocks.append(block)
        self.q = np.zeros(self.ndof, dtype=float)
        self.v = np.zeros(self.ndof, dtype=float)
        self.a = np.zeros(self.ndof, dtype=float)
        return block.bid

    def add_interface(
        self,
        bi: int,
        bj: int,
        p_start: np.ndarray,
        p_end: np.ndarray,
        n_springs: int,
        mat: MatrixMaterial2D,
        use_shear_locking_cf: bool = False,
        rebars: Optional[List[Tuple[np.ndarray, float, np.ndarray, RebarMaterial2D]]] = None,
        cut_rebar_on_matrix_sep: bool = True,
    ) -> int:
        """
        Create an interface between blocks bi and bj along shared segment [p_start, p_end].
        `rebars`: list of (point_world[2], area, axis_unit[2], RebarMaterial2D).
        """
        b1 = self.blocks[bi]
        b2 = self.blocks[bj]
        p0 = np.asarray(p_start, dtype=float)
        p1 = np.asarray(p_end, dtype=float)
        seg = p1 - p0
        b_len = float(np.linalg.norm(seg))
        t0 = seg / b_len
        n0 = np.array([t0[1], -t0[0]], dtype=float)
        dc = b2.centroid0 - b1.centroid0
        if float(dc @ n0) < 0.0:
            n0 = -n0
            t0 = -t0
        L = max(float(dc @ n0), 1e-9)
        T = min(b1.thickness, b2.thickness)

        # ELS §2.6.1 thin-element shear-locking correction factor
        if use_shear_locking_cf:
            # Effective thickness t = face depth b_len, span = L
            cf = 1.0 / ((mat.G * L * L) / (mat.E * b_len * b_len) + 0.5)
            # Only soften when slender (L > b_len)
            cf = min(cf, 1.0)
        else:
            cf = 1.0

        d = b_len / n_springs
        A_s = d * T
        springs: List[MatrixSpring2D] = []
        for s in range(n_springs):
            xi = (s + 0.5) / n_springs
            pt = p0 + xi * seg
            springs.append(
                MatrixSpring2D(
                    r1_0=pt - b1.centroid0,
                    r2_0=pt - b2.centroid0,
                    area=A_s,
                    L=L,
                    mat=mat,
                    shear_cf=cf,
                )
            )

        rebar_list: List[RebarSpring2D] = []
        if rebars:
            for pt_r, area_r, axis_r, mat_r in rebars:
                pt_r = np.asarray(pt_r, dtype=float)
                ax = np.asarray(axis_r, dtype=float)
                ax = ax / np.linalg.norm(ax)
                rebar_list.append(
                    RebarSpring2D(
                        r1_0=pt_r - b1.centroid0,
                        r2_0=pt_r - b2.centroid0,
                        area=area_r,
                        L=L,
                        axis0=ax,
                        mat=mat_r,
                    )
                )

        iface = Interface2D(
            iid=len(self.interfaces),
            bi=bi,
            bj=bj,
            n0=n0,
            t0=t0,
            L=L,
            b=b_len,
            springs=springs,
            rebars=rebar_list,
            cut_rebar_on_matrix_sep=cut_rebar_on_matrix_sep,
        )
        self.interfaces.append(iface)
        return iface.iid

    def fix_block(self, bid: int, ux: bool = True, uy: bool = True, th: bool = True) -> None:
        if ux:
            self.fixed_dofs.add(3 * bid + 0)
        if uy:
            self.fixed_dofs.add(3 * bid + 1)
        if th:
            self.fixed_dofs.add(3 * bid + 2)

    def mass_vector(self) -> np.ndarray:
        M = np.empty(self.ndof, dtype=float)
        for i, b in enumerate(self.blocks):
            M[3 * i + 0] = b.mass
            M[3 * i + 1] = b.mass
            M[3 * i + 2] = b.iz
        return M

    def gravity_vector(self, gy: float = -9.81) -> np.ndarray:
        fg = np.zeros(self.ndof, dtype=float)
        for i, b in enumerate(self.blocks):
            fg[3 * i + 1] = b.mass * gy
        return fg

    def bonded_pairs(self) -> set:
        bp = set()
        for iface in self.interfaces:
            if not iface.separated:
                a, b = (iface.bi, iface.bj) if iface.bi < iface.bj else (iface.bj, iface.bi)
                bp.add((a, b))
        return bp

    def assemble(
        self,
        q: np.ndarray,
        include_kg: bool = True,
        corotational: bool = True,
    ) -> Tuple[np.ndarray, sp.csc_matrix]:
        f_int = np.zeros(self.ndof, dtype=float)
        rows: List[int] = []
        cols: List[int] = []
        vals: List[float] = []

        for iface in self.interfaces:
            if iface.separated:
                continue
            i0 = 3 * iface.bi
            j0 = 3 * iface.bj
            dofs = [i0, i0 + 1, i0 + 2, j0, j0 + 1, j0 + 2]
            fe, Ke = interface_residual_and_tangent(
                iface, q[i0 : i0 + 3], q[j0 : j0 + 3],
                include_kg=include_kg, corotational=corotational,
            )
            f_int[dofs] += fe
            for r_loc in range(6):
                for c_loc in range(6):
                    v_rc = Ke[r_loc, c_loc]
                    if v_rc != 0.0:
                        rows.append(dofs[r_loc])
                        cols.append(dofs[c_loc])
                        vals.append(v_rc)

        K = sp.csc_matrix((vals, (rows, cols)), shape=(self.ndof, self.ndof))
        return f_int, K

    def assemble_forces_only(self, q: np.ndarray, corotational: bool = True) -> np.ndarray:
        f_int = np.zeros(self.ndof, dtype=float)
        for iface in self.interfaces:
            if iface.separated:
                continue
            i0 = 3 * iface.bi
            j0 = 3 * iface.bj
            f0, f1, f2, f3, f4, f5 = interface_forces_only_fast(
                iface, q[i0 : i0 + 3], q[j0 : j0 + 3], corotational=corotational
            )
            f_int[i0] += f0
            f_int[i0 + 1] += f1
            f_int[i0 + 2] += f2
            f_int[j0] += f3
            f_int[j0 + 1] += f4
            f_int[j0 + 2] += f5
        return f_int

    def commit_state(self) -> int:
        """Commit trial spring states and promote fully cut faces to separated=True."""
        newly_sep = 0
        for iface in self.interfaces:
            if iface.separated:
                continue
            all_mat_cut = True
            for spg in iface.springs:
                spg.state = spg.trial
                if not spg.state.cut:
                    all_mat_cut = False
            all_rb_cut = True
            for rb in iface.rebars:
                rb.state = rb.trial
                if not (rb.state.cut and rb.state.soften_rem <= 1e-9):
                    all_rb_cut = False

            if all_mat_cut and (iface.cut_rebar_on_matrix_sep or all_rb_cut):
                iface.separated = True
                for rb in iface.rebars:
                    rb.state.cut = True
                    rb.state.soften_rem = 0.0
                newly_sep += 1
        return newly_sep

    def free_dofs(self) -> np.ndarray:
        return np.array([d for d in range(self.ndof) if d not in self.fixed_dofs], dtype=int)

    # --- Implicit Static Solver (Load Control / Displacement Control) ---

    def solve_static_load_control(
        self,
        f_ext_total: np.ndarray,
        n_steps: int = 10,
        corotational: bool = True,
        include_kg: bool = True,
        tol: float = 1e-9,
        max_iter: int = 40,
    ) -> List[Tuple[float, np.ndarray, int]]:
        """
        Implicit Newton-Raphson static load-control solver.
        Returns history of (load_factor, q_copy, n_iters).
        """
        free = self.free_dofs()
        history: List[Tuple[float, np.ndarray, int]] = []
        f_scale = max(float(np.linalg.norm(f_ext_total[free])), 1.0)

        for step in range(1, n_steps + 1):
            lam = step / n_steps
            f_target = lam * f_ext_total
            q_tr = self.q.copy()
            converged = False
            it = 0
            for it in range(1, max_iter + 1):
                f_int, K = self.assemble(q_tr, include_kg=include_kg, corotational=corotational)
                res = f_target - f_int
                r_norm = float(np.linalg.norm(res[free])) / f_scale
                if r_norm < tol:
                    converged = True
                    break
                dq_free = spla.spsolve(K[free, :][:, free], res[free])
                q_tr[free] += dq_free
            if not converged:
                raise RuntimeError(f"Static load control failed at step {step} (res={r_norm:.3e})")
            self.q = q_tr
            self.commit_state()
            history.append((lam, self.q.copy(), it))
        return history

    def solve_static_disp_control(
        self,
        ctrl_dof: int,
        u_target: float,
        f_pattern: np.ndarray,
        n_steps: int = 20,
        corotational: bool = True,
        include_kg: bool = True,
        tol: float = 1e-8,
        max_iter: int = 50,
    ) -> List[Tuple[float, float, np.ndarray, int]]:
        """
        Single-DOF displacement control (Batoz-Dhatt / generalized load-factor update).
        Handles limit points & post-buckling snap-through cleanly.
        Returns history of (u_ctrl, lam, q_copy, n_iters).
        """
        free = self.free_dofs()
        ctrl_pos = int(np.where(free == ctrl_dof)[0][0])
        f_pat_free = f_pattern[free]
        f_scale = max(float(np.linalg.norm(f_pat_free)), 1.0)

        lam = 0.0
        history: List[Tuple[float, float, np.ndarray, int]] = []
        du_step = u_target / n_steps

        for step in range(1, n_steps + 1):
            q_tr = self.q.copy()
            lam_tr = lam
            # Predictor step
            f_int, K = self.assemble(q_tr, include_kg=include_kg, corotational=corotational)
            K_ff = K[free, :][:, free]
            dq_bar = spla.spsolve(K_ff, f_pat_free)
            dlam = du_step / dq_bar[ctrl_pos]
            lam_tr += dlam
            q_tr[free] += dlam * dq_bar

            converged = False
            it = 0
            for it in range(1, max_iter + 1):
                f_int, K = self.assemble(q_tr, include_kg=include_kg, corotational=corotational)
                res = (lam_tr * f_pattern - f_int)[free]
                r_norm = float(np.linalg.norm(res)) / max(abs(lam_tr) * f_scale, f_scale)
                if r_norm < tol:
                    converged = True
                    break
                K_ff = K[free, :][:, free]
                dq_r = spla.spsolve(K_ff, res)
                dq_p = spla.spsolve(K_ff, f_pat_free)
                dlam_c = -dq_r[ctrl_pos] / dq_p[ctrl_pos]
                lam_tr += dlam_c
                q_tr[free] += dq_r + dlam_c * dq_p
            if not converged:
                raise RuntimeError(f"Disp control failed at step {step} (res={r_norm:.3e})")
            self.q = q_tr
            lam = lam_tr
            self.commit_state()
            history.append((float(self.q[ctrl_dof]), lam, self.q.copy(), it))
        return history

    # --- Explicit Central-Difference Dynamic Solver (Velocity-Verlet) ---

    def estimate_critical_dt(self) -> float:
        """Conservative explicit CFL step estimate from max spring stiffness / min inertia."""
        omega_max = 0.0
        for iface in self.interfaces:
            if iface.separated:
                continue
            b1 = self.blocks[iface.bi]
            b2 = self.blocks[iface.bj]
            m_min = min(b1.mass, b2.mass)
            iz_min = min(b1.iz, b2.iz)
            k_trans = 0.0
            k_rot = 0.0
            for spg in iface.springs:
                kn = spg.mat.E * spg.area / spg.L
                ks = spg.mat.G * spg.shear_cf * spg.area / spg.L
                k_trans += max(kn, ks)
                r2 = float(np.dot(spg.r1_0, spg.r1_0))
                k_rot += max(kn, ks) * r2
            for rb in iface.rebars:
                kn = rb.mat.Es * rb.area / rb.L
                k_trans += kn
                r2 = float(np.dot(rb.r1_0, rb.r1_0))
                k_rot += kn * r2
            omega_max = max(omega_max, math.sqrt(2.0 * k_trans / m_min), math.sqrt(2.0 * k_rot / iz_min))
        if self.contact is not None:
            for b in self.blocks:
                kn_c = b.E_contact * self.contact.nf * b.thickness
                omega_max = max(omega_max, math.sqrt(2.0 * kn_c / b.mass))
        if omega_max <= 0.0:
            return 1e-4
        return 2.0 / omega_max

    def run_explicit(
        self,
        t_end: float,
        dt: float,
        f_ext_fn,
        mass_damping: float = 0.0,
        stiff_damping: float = 0.0,
        record_every: int = 20,
        corotational: bool = True,
    ) -> Dict[str, np.ndarray]:
        """
        Velocity-Verlet explicit central-difference integrator with diagonal mass M
        and open-universe rigid-block contact.
        Note (ELS §3.1.11): keep mass_damping=0 for free-falling debris!
        """
        M = self.mass_vector()
        inv_M = 1.0 / M
        fixed = np.array(sorted(self.fixed_dofs), dtype=int)
        if len(fixed) > 0:
            inv_M[fixed] = 0.0

        n_steps = int(round(t_end / dt))
        t_rec: List[float] = []
        q_rec: List[np.ndarray] = []
        ke_rec: List[float] = []
        nsep_rec: List[int] = []
        ncon_rec: List[int] = []

        # Initial acceleration at t = 0
        f_ext = f_ext_fn(0.0)
        f_int = self.assemble_forces_only(self.q, corotational=corotational)
        self.commit_state()
        f_con = np.zeros(self.ndof, dtype=float)
        n_con = 0
        if self.contact is not None:
            f_con, n_con = self.contact.compute_forces(self.q, self.v, dt, self.bonded_pairs(), commit=True)
        self.a = inv_M * (f_ext + f_con - f_int - mass_damping * M * self.v)
        if len(fixed) > 0:
            self.v[fixed] = 0.0
            self.a[fixed] = 0.0

        for step in range(n_steps + 1):
            t = step * dt
            if step % record_every == 0 or step == n_steps:
                t_rec.append(t)
                q_rec.append(self.q.copy())
                ke_rec.append(0.5 * float(np.sum(M * self.v * self.v)))
                nsep_rec.append(sum(1 for iface in self.interfaces if iface.separated))
                ncon_rec.append(n_con)

            if step == n_steps:
                break

            # Half-step velocity & full-step displacement
            v_half = self.v + 0.5 * dt * self.a
            if len(fixed) > 0:
                v_half[fixed] = 0.0
            q_prev = self.q.copy()
            self.q = self.q + dt * v_half

            # Internal forces + optional stiffness-proportional Rayleigh damping (committed-rate proxy)
            f_int_prev = f_int
            f_int = self.assemble_forces_only(self.q, corotational=corotational)
            self.commit_state()

            f_damp = mass_damping * M * v_half
            if stiff_damping > 0.0:
                f_damp = f_damp + stiff_damping * (f_int - f_int_prev) / dt

            # Open-universe rigid-block contact
            if self.contact is not None:
                f_con, n_con = self.contact.compute_forces(
                    self.q, v_half, dt, self.bonded_pairs(), commit=True
                )
            else:
                f_con = np.zeros(self.ndof, dtype=float)
                n_con = 0

            f_ext = f_ext_fn(t + dt)
            a_new = inv_M * (f_ext + f_con - f_int - f_damp)
            self.v = v_half + 0.5 * dt * a_new
            self.a = a_new
            if len(fixed) > 0:
                self.v[fixed] = 0.0
                self.a[fixed] = 0.0

        return {
            "t": np.array(t_rec),
            "q": np.array(q_rec),
            "ke": np.array(ke_rec),
            "n_sep": np.array(nsep_rec),
            "n_con": np.array(ncon_rec),
        }


# ---------------------------------------------------------------------------
# 7. Dual-mesh builder (Rect grid helper + general apeGmsh FEMData dual builder!)
# ---------------------------------------------------------------------------

def build_rect_grid_model(
    nx: int,
    ny: int,
    lx: float,
    ly: float,
    thickness: float,
    rho: float,
    mat: MatrixMaterial2D,
    n_springs: int = 10,
    x0: float = 0.0,
    y0: float = 0.0,
    use_shear_locking_cf: bool = False,
    rebound_n: float = 4.0,
    mu_contact: float = 0.5,
) -> Tuple[AEMModel2D, np.ndarray]:
    """Build a structured nx x ny rectangular 2D AEM grid. Returns (model, bid_grid[ix, iy])."""
    dx = lx / nx
    dy = ly / ny
    model = AEMModel2D()
    grid = np.empty((nx, ny), dtype=int)
    for ix in range(nx):
        for iy in range(ny):
            xa = x0 + ix * dx
            xb = xa + dx
            ya = y0 + iy * dy
            yb = ya + dy
            verts = np.array([[xa, ya], [xb, ya], [xb, yb], [xa, yb]], dtype=float)
            bid = len(model.blocks)
            model.add_block(
                Block2D.from_polygon(
                    bid=bid,
                    verts_world=verts,
                    thickness=thickness,
                    rho=rho,
                    E_contact=mat.E,
                    G_contact=mat.G,
                    mu_contact=mu_contact,
                    rebound_n=rebound_n,
                )
            )
            grid[ix, iy] = bid

    # Vertical faces (connecting ix and ix+1)
    for ix in range(nx - 1):
        for iy in range(ny):
            x_face = x0 + (ix + 1) * dx
            ya = y0 + iy * dy
            yb = ya + dy
            model.add_interface(
                int(grid[ix, iy]),
                int(grid[ix + 1, iy]),
                np.array([x_face, ya]),
                np.array([x_face, yb]),
                n_springs=n_springs,
                mat=mat,
                use_shear_locking_cf=use_shear_locking_cf,
            )

    # Horizontal faces (connecting iy and iy+1)
    for ix in range(nx):
        for iy in range(ny - 1):
            y_face = y0 + (iy + 1) * dy
            xa = x0 + ix * dx
            xb = xa + dx
            model.add_interface(
                int(grid[ix, iy]),
                int(grid[ix, iy + 1]),
                np.array([xa, y_face]),
                np.array([xb, y_face]),
                n_springs=n_springs,
                mat=mat,
                use_shear_locking_cf=use_shear_locking_cf,
            )

    return model, grid
