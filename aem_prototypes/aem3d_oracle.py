"""
aem3d_oracle.py — Phase 4a 3D SE(3) Differential-Geometry AEM Oracle.

Implements the exact SO(3)/SE(3) geodesic mid-plane interface formulation
documented in ADR 0004 (grounded in Ibrahimbegovic 2009, Ibrahimbegovic &
Mikdad 1998, and Ladruno OpenSees's SRC/matrix/GroupSO3.h & Versor.h):

1. Lie-group primitives on SO(3):
   - Unit quaternion Versor (exact orthogonality, zero gimbal lock)
   - ExpSO3, LogSO3, TanSO3_L/R, dLogSO3_L/R (Maclaurin-protected at theta->0)
2. Geodesic mid-plane interface kinematics:
   - theta_ij = LogSO3(R_i^T R_j),  R_mid = R_i ExpSO3(0.5 * theta_ij)
   - Exact closed-form mid-frame spin operators:
       H_j = 0.5*I - gamma(theta)*Hat(w),  H_i = I - H_j
       gamma(theta) = tan(theta/4) / (2*theta)
   - Exact 3D variational frame-spin couple -> 1e-16 angular momentum balance
   - Exact 12x12 consistent tangent K_M + K_G verified against SE(3) central FD
3. Mesh-objective Mode-I fracture regularization (Ibrahimbegovic 2009 §8.4):
   - Exponential traction-separation parameterized by fracture energy G_f
     with Irwin/Bazant snap-back monotonicity guard L < 2*E*G_f / f_t^2.
4. Symplectic Lie-Verlet rigid-body integrator on T*SO(3):
   - McLachlan/Reich principal-axis splitting for Euler's gyroscopic equation
   - Conserves spatial angular momentum L = R J_0 Omega to machine precision
     and preserves rotational kinetic energy symplectically (Dzhanibekov test).

Units: SI (N, m, kg, s, Pa).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import List, Optional, Tuple

import numpy as np


# ---------------------------------------------------------------------------
# 1. SO(3) / Versor Differential-Geometry Primitives (mirrors GroupSO3.h)
# ---------------------------------------------------------------------------


def hat(v: np.ndarray) -> np.ndarray:
    """Skew-symmetric matrix Hat(v) such that Hat(v) @ x == cross(v, x)."""
    return np.array(
        [
            [0.0, -v[2], v[1]],
            [v[2], 0.0, -v[0]],
            [-v[1], v[0], 0.0],
        ],
        dtype=float,
    )


def vee(S: np.ndarray) -> np.ndarray:
    """Axial vector Vee(S) inverse of hat."""
    return np.array([S[2, 1], S[0, 2], S[1, 0]], dtype=float)


def versor_identity() -> np.ndarray:
    """Unit quaternion stored as [w, x, y, z] (scalar-first)."""
    return np.array([1.0, 0.0, 0.0, 0.0], dtype=float)


def versor_normalize(q: np.ndarray) -> np.ndarray:
    n = float(np.linalg.norm(q))
    if n < 1e-15 or not math.isfinite(n):
        return versor_identity()
    return q / n


def versor_mul(q1: np.ndarray, q2: np.ndarray) -> np.ndarray:
    w1, x1, y1, z1 = q1
    w2, x2, y2, z2 = q2
    return np.array(
        [
            w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2,
            w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
            w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2,
            w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2,
        ],
        dtype=float,
    )


def versor_conj(q: np.ndarray) -> np.ndarray:
    return np.array([q[0], -q[1], -q[2], -q[3]], dtype=float)


def versor_from_vec(theta: np.ndarray) -> np.ndarray:
    """Quaternion exp(theta/2) matching Versor::from_vector."""
    th2 = float(np.dot(theta, theta))
    if th2 <= 1e-12:
        c = 1.0 - th2 * (1.0 / 8.0 - th2 / 384.0)
        s = 0.5 - th2 * (1.0 / 48.0 - th2 / 3840.0)
    else:
        th = math.sqrt(th2)
        c = math.cos(0.5 * th)
        s = math.sin(0.5 * th) / th
    return np.array([c, s * theta[0], s * theta[1], s * theta[2]], dtype=float)


def matrix_from_versor(q: np.ndarray) -> np.ndarray:
    """Proper orthogonal matrix R in SO(3) from unit quaternion [w, x, y, z]."""
    w, x, y, z = q
    return np.array(
        [
            [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - w * z), 2.0 * (x * z + w * y)],
            [2.0 * (x * y + w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - w * x)],
            [2.0 * (x * z - w * y), 2.0 * (y * z + w * x), 1.0 - 2.0 * (x * x + y * y)],
        ],
        dtype=float,
    )


def versor_from_matrix(R: np.ndarray) -> np.ndarray:
    """Shepperd's method: numerically stable R in SO(3) -> unit quaternion."""
    tr = R[0, 0] + R[1, 1] + R[2, 2]
    if tr > 0.0:
        s = math.sqrt(tr + 1.0) * 2.0
        q = np.array(
            [0.25 * s, (R[2, 1] - R[1, 2]) / s, (R[0, 2] - R[2, 0]) / s, (R[1, 0] - R[0, 1]) / s]
        )
    elif R[0, 0] > R[1, 1] and R[0, 0] > R[2, 2]:
        s = math.sqrt(1.0 + R[0, 0] - R[1, 1] - R[2, 2]) * 2.0
        q = np.array(
            [(R[2, 1] - R[1, 2]) / s, 0.25 * s, (R[0, 1] + R[1, 0]) / s, (R[0, 2] + R[2, 0]) / s]
        )
    elif R[1, 1] > R[2, 2]:
        s = math.sqrt(1.0 + R[1, 1] - R[0, 0] - R[2, 2]) * 2.0
        q = np.array(
            [(R[0, 2] - R[2, 0]) / s, (R[0, 1] + R[1, 0]) / s, 0.25 * s, (R[1, 2] + R[2, 1]) / s]
        )
    else:
        s = math.sqrt(1.0 + R[2, 2] - R[0, 0] - R[1, 1]) * 2.0
        q = np.array(
            [(R[1, 0] - R[0, 1]) / s, (R[0, 2] + R[2, 0]) / s, (R[1, 2] + R[2, 1]) / s, 0.25 * s]
        )
    return versor_normalize(q)


def vec_from_versor(q: np.ndarray) -> np.ndarray:
    """Principal rotation vector theta in R^3 (||theta|| <= pi) from Versor."""
    q0 = float(q[0])
    qv = q[1:4]
    qn = float(np.linalg.norm(qv))
    if qn == 0.0:
        return np.zeros(3, dtype=float)
    sign = 1.0
    if q0 < 0.0:
        q0 = -q0
        sign = -1.0
    if qn < q0:
        factor = sign * 2.0 * math.asin(min(1.0, qn)) / qn
    else:
        factor = sign * 2.0 * math.acos(min(1.0, q0)) / qn
    return qv * factor


def exp_so3(theta: np.ndarray) -> np.ndarray:
    """Rodrigues exponential map ExpSO3(theta) = I + a1*Hat + a2*Hat^2."""
    th2 = float(np.dot(theta, theta))
    if th2 <= 1e-12:
        a1 = 1.0 - th2 * (1.0 / 6.0 - th2 * (1.0 / 120.0 - th2 / 5040.0))
        a2 = 0.5 - th2 * (1.0 / 24.0 - th2 * (1.0 / 720.0 - th2 / 40320.0))
    else:
        th = math.sqrt(th2)
        a1 = math.sin(th) / th
        a2 = (1.0 - math.cos(th)) / th2
    S = hat(theta)
    return np.eye(3) + a1 * S + a2 * (S @ S)


def log_so3(R: np.ndarray) -> np.ndarray:
    """Logarithm map LogSO3(R) via Shepperd quaternion (matches GroupSO3.h)."""
    return vec_from_versor(versor_from_matrix(R))


def dlog_so3(w: np.ndarray, side: str = "L") -> np.ndarray:
    """
    Inverse of left/right exponential differential on SO(3):
      T_L^{-1}(w) = I - 0.5*Hat(w) + eta(theta)*Hat(w)^2
      T_R^{-1}(w) = I + 0.5*Hat(w) + eta(theta)*Hat(w)^2
    """
    th2 = float(np.dot(w, w))
    if th2 <= 1e-4:
        th4 = th2 * th2
        th6 = th4 * th2
        eta = 1.0 / 12.0 + th2 / 720.0 + th4 / 30240.0 + th6 / 1209600.0
    else:
        th = math.sqrt(th2)
        half = 0.5 * th
        a1 = half / math.tan(half)
        eta = (1.0 - a1) / th2
    S = hat(w)
    sign = -0.5 if side == "L" else 0.5
    return np.eye(3) + sign * S + eta * (S @ S)


def mid_spin_coeffs(th2: float) -> Tuple[float, float]:
    """
    Exact coefficients for the geodesic midpoint spin operator on SO(3):
      H_j = 0.5*I - gamma(th)*Hat(w),   H_i = 0.5*I + gamma(th)*Hat(w)
    where:
      gamma(th) = tan(th/4) / (2*th)
      beta(th)  = gamma'(th) / th = ((th/4)*sec^2(th/4) - tan(th/4)) / (2*th^3)
    """
    if th2 <= 1e-4:
        th4 = th2 * th2
        th6 = th4 * th2
        gamma = (
            1.0 / 8.0
            + th2 / 384.0
            + th4 / 15360.0
            + 17.0 * th6 / 10321920.0
        )
        beta = (
            1.0 / 192.0
            + th2 / 3840.0
            + 17.0 * th4 / 1720320.0
            + 31.0 * th6 / 82575360.0
        )
    else:
        th = math.sqrt(th2)
        q = 0.25 * th
        t = math.tan(q)
        sec2 = 1.0 + t * t
        gamma = t / (2.0 * th)
        beta = (q * sec2 - t) / (2.0 * th * th2)
    return gamma, beta


# ---------------------------------------------------------------------------
# 2. Data Structures (3D Rigid Blocks, Springs, Interfaces)
# ---------------------------------------------------------------------------


@dataclass
class Spring3D:
    """Single 3D matrix spring on a shared face between blocks i and j."""

    r1_0: np.ndarray  # (3,) lever arm in block i body frame
    r2_0: np.ndarray  # (3,) lever arm in block j body frame
    area: float       # tributary area A_s (m^2)
    length: float     # effective length L (m)
    E: float          # normal modulus (Pa)
    G: float          # effective shear modulus G* (Pa)
    # Optional Mode-I G_f-regularized tensile fracture parameters
    mat_type: str = "elastic"  # "elastic" or "gf_tensile"
    ft: float = 0.0            # tensile strength (Pa)
    Gf: float = 0.0            # Mode-I fracture energy (J/m^2)
    # Committed internal state (for gf_tensile)
    w_max: float = 0.0         # maximum achieved crack opening jump (m)
    cracked: bool = False
    # Trial state (copied to committed on commit())
    _trial_w_max: float = 0.0
    _trial_cracked: bool = False


@dataclass
class Block3D:
    """Rigid 3D polyhedral/box block with configuration (x, q) in SE(3)."""

    bid: int
    x0: np.ndarray          # (3,) initial centroid
    mass: float             # scalar mass (kg)
    J0: np.ndarray          # (3,) principal body inertia moments [J1, J2, J3]
    dims: np.ndarray = field(default_factory=lambda: np.ones(3))
    # Dynamic / static state
    u: np.ndarray = field(default_factory=lambda: np.zeros(3))
    q: np.ndarray = field(default_factory=versor_identity)
    v: np.ndarray = field(default_factory=lambda: np.zeros(3))
    omega_body: np.ndarray = field(default_factory=lambda: np.zeros(3))
    fixed_dofs: Tuple[bool, ...] = (False, False, False, False, False, False)

    @property
    def x(self) -> np.ndarray:
        return self.x0 + self.u

    @property
    def R(self) -> np.ndarray:
        return matrix_from_versor(self.q)

    def apply_spatial_increment(self, du: np.ndarray, dtheta: np.ndarray) -> None:
        """Multiplicative SE(3) update: x += du, R <- exp(Hat(dtheta)) R."""
        self.u = self.u + du
        dq = versor_from_vec(dtheta)
        self.q = versor_normalize(versor_mul(dq, self.q))


@dataclass
class Interface3D:
    """Shared face connecting block i and block j via distributed 3D springs."""

    iid: int
    bi: int
    bj: int
    R0: np.ndarray  # (3, 3) initial face basis [n0, t1_0, t2_0] as columns
    springs: List[Spring3D]
    include_kg: bool = True


# ---------------------------------------------------------------------------
# 3. 3D Spring Constitutive Law (Elastic & Ibrahimbegovic §8.4 G_f-Objective)
# ---------------------------------------------------------------------------


def eval_spring_3d(
    sp: Spring3D, d_loc: np.ndarray
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Evaluate local spring force f_loc = [Fn, Ft1, Ft2] and local 3x3 tangent D_loc
    from local jump d_loc = [dn, dt1, dt2] in the geodesic mid-plane frame.
    """
    kn = sp.E * sp.area / sp.length
    ks = sp.G * sp.area / sp.length

    if sp.mat_type == "elastic":
        f_loc = np.array([kn * d_loc[0], ks * d_loc[1], ks * d_loc[2]], dtype=float)
        D_loc = np.diag([kn, ks, ks])
        return f_loc, D_loc

    if sp.mat_type == "gf_tensile":
        # Ibrahimbegovic (2009) §8.4 distributional strong discontinuity Γ_s:
        #   sigma(w) = ft * exp(-w / w_c) on opening jump w = dn - dn_cr
        #   total Mode-I work per unit area = 0.5*ft*dn_cr + ft*w_c = G_f
        #   => w_c = G_f / ft - ft * L / (2 * E)  (monotonicity guard: w_c > 0)
        dn = float(d_loc[0])
        dn_cr = sp.ft * sp.length / sp.E
        w_c = sp.Gf / sp.ft - 0.5 * dn_cr
        if w_c <= 0.0:
            raise ValueError(
                f"Snap-back violation: block length L={sp.length:.4g} >= "
                f"2*E*G_f/ft^2={2.0 * sp.E * sp.Gf / (sp.ft * sp.ft):.4g}"
            )

        on_softening_envelope = False
        if dn <= 0.0:
            # Compression: full intact stiffness (crack closes)
            fn = kn * dn
            d_nn = kn
            sp._trial_w_max = sp.w_max
            sp._trial_cracked = sp.cracked
        else:
            w_cur = dn - dn_cr
            if not sp.cracked and w_cur <= 0.0:
                fn = kn * dn
                d_nn = kn
                sp._trial_w_max = sp.w_max
                sp._trial_cracked = False
            else:
                # Cracked or newly cracking
                w_trial = max(sp.w_max, max(0.0, w_cur))
                sp._trial_cracked = True
                sp._trial_w_max = w_trial
                if w_cur >= sp.w_max and w_cur > 0.0:
                    # On exponential softening envelope
                    on_softening_envelope = True
                    sig = sp.ft * math.exp(-w_cur / w_c)
                    fn = sig * sp.area
                    d_nn = -(sig / w_c) * sp.area
                else:
                    # Secant unloading to origin (damage mechanics)
                    dn_max = dn_cr + sp.w_max
                    sig_max = sp.ft * math.exp(-sp.w_max / w_c)
                    k_sec = (sig_max * sp.area) / max(dn_max, 1e-15)
                    fn = k_sec * dn
                    d_nn = k_sec

        # Shear degrades with tensile damage factor; include exact d(ks_eff)/d(dn)
        # cross-coupling terms on the active softening envelope (matches LadrunoAEMKernel3D.h).
        res_shear_min = 1e-4
        ks_eff = ks
        d_ks_ddn = 0.0
        if sp._trial_cracked:
            intact = math.exp(-sp._trial_w_max / w_c)
            if intact > res_shear_min:
                ks_eff = ks * intact
                if on_softening_envelope:
                    d_ks_ddn = -(ks * intact) / w_c
            else:
                ks_eff = ks * res_shear_min
        f_loc = np.array([fn, ks_eff * d_loc[1], ks_eff * d_loc[2]], dtype=float)
        D_loc = np.array(
            [
                [d_nn, 0.0, 0.0],
                [d_ks_ddn * d_loc[1], ks_eff, 0.0],
                [d_ks_ddn * d_loc[2], 0.0, ks_eff],
            ],
            dtype=float,
        )
        return f_loc, D_loc

    raise ValueError(f"Unknown spring mat_type: {sp.mat_type}")


# ---------------------------------------------------------------------------
# 4. Exact SE(3) Geodesic Mid-Plane Interface Residual & 12x12 Tangent
# ---------------------------------------------------------------------------


def interface_residual_and_tangent_3d(
    iface: Interface3D, bi: Block3D, bj: Block3D
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Compute exact 12-DOF internal force vector f_int and 12x12 consistent
    tangent K_T = K_M + K_G for a 3D AEM interface on SE(3).

    DOF ordering: [u_i (0:3), theta_i (3:6), u_j (6:9), theta_j (9:12)],
    where virtual/incremental rotations are spatial spins delta(R_a) = Hat(dtheta_a) R_a.
    """
    Ri = bi.R
    Rj = bj.R
    xi = bi.x
    xj = bj.x

    # Geodesic midpoint on SO(3): R_ij = R_i^T R_j = exp(Hat(theta_ij))
    R_ij = Ri.T @ Rj
    theta_ij = log_so3(R_ij)
    R_half = exp_so3(0.5 * theta_ij)
    R_mid = Ri @ R_half
    Q_mid = R_mid @ iface.R0  # convected face frame [n, t1, t2]

    # Spatial relative rotation vector w = R_i theta_ij = R_mid theta_ij = R_j theta_ij
    w = Ri @ theta_ij
    th2 = float(np.dot(w, w))
    gamma, beta = mid_spin_coeffs(th2)
    Sw = hat(w)

    # Exact mid-frame spin operators: delta(theta_mid) = H_i dtheta_i + H_j dtheta_j
    H_j = 0.5 * np.eye(3) - gamma * Sw
    H_i = 0.5 * np.eye(3) + gamma * Sw

    # Inverse exponential differentials for delta(w) = -T_R^{-1}(w) dtheta_i + T_L^{-1}(w) dtheta_j
    dLog_L = dlog_so3(w, side="L")
    dLog_R = dlog_so3(w, side="R")

    f_int = np.zeros(12, dtype=float)
    K_M = np.zeros((12, 12), dtype=float)
    K_G = np.zeros((12, 12), dtype=float)

    # Accumulate total spring couple m_tot = sum_s (dp_s x f_g_s) for the
    # interface-wide d(H_a^T)/d(theta) geometric stiffness term (computed once!)
    m_tot = np.zeros(3, dtype=float)

    for sp in iface.springs:
        r1 = Ri @ sp.r1_0
        r2 = Rj @ sp.r2_0
        dp = (xj + r2) - (xi + r1)
        d_loc = Q_mid.T @ dp

        f_loc, D_loc = eval_spring_3d(sp, d_loc)
        f_g = Q_mid @ f_loc

        Sr1 = hat(r1)
        Sr2 = hat(r2)
        Sdp = hat(dp)
        Sf = hat(f_g)

        # Kinematic matrix B_s (3x12): delta(d_loc) = B_s delta(q)
        B = np.zeros((3, 12), dtype=float)
        B[:, 0:3] = -Q_mid.T
        B[:, 3:6] = Q_mid.T @ (Sr1 + Sdp @ H_i)
        B[:, 6:9] = Q_mid.T
        B[:, 9:12] = Q_mid.T @ (-Sr2 + Sdp @ H_j)

        # Internal force: f_int += B^T f_loc
        # Explicitly:
        #   f_ui = -f_g
        #   f_ti = -r1 x f_g - H_i^T (dp x f_g)
        #   f_uj = +f_g
        #   f_tj = +r2 x f_g - H_j^T (dp x f_g)
        f_int += B.T @ f_loc
        K_M += B.T @ D_loc @ B

        if iface.include_kg:
            m_s = np.cross(dp, f_g)
            m_tot += m_s

            # df_g = -Sf @ (H_i dtheta_i + H_j dtheta_j)
            # 1) Translational rows: d(f_ui) = -df_g, d(f_uj) = +df_g
            d_fg_ti = -Sf @ H_i
            d_fg_tj = -Sf @ H_j

            K_G[0:3, 3:6] -= d_fg_ti
            K_G[0:3, 9:12] -= d_fg_tj
            K_G[6:9, 3:6] += d_fg_ti
            K_G[6:9, 9:12] += d_fg_tj

            # 2) Direct lever-arm moment terms:
            #   d(-r1 x f_g) = -dr1 x f_g - r1 x df_g
            #                = Sf @ dr1 - Sr1 @ df_g
            #                = -Sf @ Sr1 dtheta_i - Sr1 @ d_fg_ti dtheta_i - Sr1 @ d_fg_tj dtheta_j
            K_G[3:6, 3:6] += -(Sf @ Sr1) - (Sr1 @ d_fg_ti)
            K_G[3:6, 9:12] += -(Sr1 @ d_fg_tj)

            #   d(+r2 x f_g) = +dr2 x f_g + r2 x df_g
            #                = -Sf @ dr2 + Sr2 @ df_g
            #                = +Sf @ Sr2 dtheta_j + Sr2 @ d_fg_ti dtheta_i + Sr2 @ d_fg_tj dtheta_j
            K_G[9:12, 3:6] += Sr2 @ d_fg_ti
            K_G[9:12, 9:12] += (Sf @ Sr2) + (Sr2 @ d_fg_tj)

            # 3) Frame-spin couple variation at fixed H_a: -H_a^T d(m_s)
            #   d(dp) = -du_i + Sr1 dtheta_i + du_j - Sr2 dtheta_j
            #   d(m_s) = d(dp) x f_g + dp x df_g = -Sf d(dp) + Sdp df_g
            dm_ui = Sf
            dm_uj = -Sf
            dm_ti = -(Sf @ Sr1) + (Sdp @ d_fg_ti)
            dm_tj = (Sf @ Sr2) + (Sdp @ d_fg_tj)

            H_iT = H_i.T
            H_jT = H_j.T

            K_G[3:6, 0:3] -= H_iT @ dm_ui
            K_G[3:6, 3:6] -= H_iT @ dm_ti
            K_G[3:6, 6:9] -= H_iT @ dm_uj
            K_G[3:6, 9:12] -= H_iT @ dm_tj

            K_G[9:12, 0:3] -= H_jT @ dm_ui
            K_G[9:12, 3:6] -= H_jT @ dm_ti
            K_G[9:12, 6:9] -= H_jT @ dm_uj
            K_G[9:12, 9:12] -= H_jT @ dm_tj

    if iface.include_kg:
        # 4) Variation of H_a^T itself acting on total spring couple m_tot:
        #   f_ti contains -H_i^T m_tot = -0.5 m_tot + gamma(th) (w x m_tot)
        #   f_tj contains -H_j^T m_tot = -0.5 m_tot - gamma(th) (w x m_tot)
        #   d(gamma(th) (w x m)) = [-gamma*Hat(m) + beta*(w x m) outer w] @ dw
        #   with dw = -dLog_R dtheta_i + dLog_L dtheta_j
        wxm = np.cross(w, m_tot)
        G_w = -gamma * hat(m_tot) + beta * np.outer(wxm, w)
        d_ti = -G_w @ dLog_R
        d_tj = G_w @ dLog_L

        K_G[3:6, 3:6] += d_ti
        K_G[3:6, 9:12] += d_tj
        K_G[9:12, 3:6] -= d_ti
        K_G[9:12, 9:12] -= d_tj

    return f_int, K_M + K_G


# ---------------------------------------------------------------------------
# 5. Model Container + Implicit SE(3) Newton Solver
# ---------------------------------------------------------------------------


class AEMModel3D:
    """3D SE(3) AEM structural model with multiplicative Newton-Raphson solver."""

    def __init__(self) -> None:
        self.blocks: List[Block3D] = []
        self.interfaces: List[Interface3D] = []

    def add_block(
        self,
        x0: np.ndarray,
        mass: float,
        J0: np.ndarray,
        dims: Optional[np.ndarray] = None,
        fixed_dofs: Tuple[bool, ...] = (False,) * 6,
    ) -> int:
        bid = len(self.blocks)
        self.blocks.append(
            Block3D(
                bid=bid,
                x0=np.asarray(x0, dtype=float),
                mass=float(mass),
                J0=np.asarray(J0, dtype=float),
                dims=np.ones(3) if dims is None else np.asarray(dims, dtype=float),
                fixed_dofs=fixed_dofs,
            )
        )
        return bid

    def add_rect_face_interface(
        self,
        bi: int,
        bj: int,
        face_center: np.ndarray,
        n0: np.ndarray,
        t1_0: np.ndarray,
        width1: float,
        width2: float,
        length: float,
        E: float,
        G: float,
        n1: int = 4,
        n2: int = 4,
        include_kg: bool = True,
        mat_type: str = "elastic",
        ft: float = 0.0,
        Gf: float = 0.0,
    ) -> int:
        """Create an n1 x n2 midpoint-quadrature spring grid on a rectangular face."""
        n0 = np.asarray(n0, dtype=float)
        n0 = n0 / np.linalg.norm(n0)
        t1_0 = np.asarray(t1_0, dtype=float)
        t1_0 = t1_0 - np.dot(t1_0, n0) * n0
        t1_0 = t1_0 / np.linalg.norm(t1_0)
        t2_0 = np.cross(n0, t1_0)
        R0 = np.column_stack([n0, t1_0, t2_0])

        fc = np.asarray(face_center, dtype=float)
        xi0 = self.blocks[bi].x0
        xj0 = self.blocks[bj].x0

        d1 = width1 / n1
        d2 = width2 / n2
        area_s = d1 * d2

        springs: List[Spring3D] = []
        for i1 in range(n1):
            s1 = -0.5 * width1 + (i1 + 0.5) * d1
            for i2 in range(n2):
                s2 = -0.5 * width2 + (i2 + 0.5) * d2
                pt = fc + s1 * t1_0 + s2 * t2_0
                springs.append(
                    Spring3D(
                        r1_0=pt - xi0,
                        r2_0=pt - xj0,
                        area=area_s,
                        length=length,
                        E=E,
                        G=G,
                        mat_type=mat_type,
                        ft=ft,
                        Gf=Gf,
                    )
                )

        iid = len(self.interfaces)
        self.interfaces.append(
            Interface3D(iid=iid, bi=bi, bj=bj, R0=R0, springs=springs, include_kg=include_kg)
        )
        return iid

    def commit(self) -> None:
        for iface in self.interfaces:
            for sp in iface.springs:
                sp.w_max = sp._trial_w_max
                sp.cracked = sp._trial_cracked

    def assemble(self) -> Tuple[np.ndarray, np.ndarray]:
        ndof = 6 * len(self.blocks)
        f_int = np.zeros(ndof, dtype=float)
        K = np.zeros((ndof, ndof), dtype=float)
        for iface in self.interfaces:
            bi = self.blocks[iface.bi]
            bj = self.blocks[iface.bj]
            fe, ke = interface_residual_and_tangent_3d(iface, bi, bj)
            idx = list(range(6 * iface.bi, 6 * iface.bi + 6)) + list(
                range(6 * iface.bj, 6 * iface.bj + 6)
            )
            f_int[idx] += fe
            K[np.ix_(idx, idx)] += ke
        return f_int, K

    def free_dofs(self) -> List[int]:
        free: List[int] = []
        for b in self.blocks:
            for k in range(6):
                if not b.fixed_dofs[k]:
                    free.append(6 * b.bid + k)
        return free

    def solve_static_step(
        self,
        f_ext: np.ndarray,
        tol: float = 1e-10,
        max_iter: int = 30,
        symmetrize_k: bool = False,
        f_ref: Optional[float] = None,
    ) -> Tuple[bool, int, float]:
        """
        Multiplicative SE(3) Newton-Raphson step.
        Note: uses spatial spin increments dq_rot; each block updates via
              R <- exp(Hat(dtheta)) R.
        """
        free = self.free_dofs()
        f_ext_norm = float(np.linalg.norm(f_ext[free])) if free else 0.0
        res_norm = 0.0

        for it in range(1, max_iter + 1):
            f_int, K = self.assemble()
            r = f_ext - f_int
            f_scale = (
                f_ref
                if f_ref is not None
                else (f_ext_norm if f_ext_norm > 0.0 else max(float(np.linalg.norm(f_int)), 1.0))
            )
            res_norm = float(np.linalg.norm(r[free])) / f_scale if free else 0.0
            if res_norm < tol:
                self.commit()
                return True, it - 1, res_norm

            Kff = K[np.ix_(free, free)]
            if symmetrize_k:
                Kff = 0.5 * (Kff + Kff.T)

            try:
                dq_f = np.linalg.solve(Kff, r[free])
            except np.linalg.LinAlgError:
                return False, it, res_norm

            dq = np.zeros(6 * len(self.blocks), dtype=float)
            dq[free] = dq_f
            for b in self.blocks:
                du = dq[6 * b.bid : 6 * b.bid + 3]
                dth = dq[6 * b.bid + 3 : 6 * b.bid + 6]
                b.apply_spatial_increment(du, dth)

            if float(np.linalg.norm(dq_f)) < 1e-13:
                f_int, _ = self.assemble()
                f_scale = (
                f_ref
                if f_ref is not None
                else (f_ext_norm if f_ext_norm > 0.0 else max(float(np.linalg.norm(f_int)), 1.0))
            )
                res_norm = float(np.linalg.norm((f_ext - f_int)[free])) / f_scale
                if res_norm < tol:
                    self.commit()
                    return True, it, res_norm

        return False, max_iter, res_norm


# ---------------------------------------------------------------------------
# 6. Symplectic Lie-Verlet Integrator on T*SO(3) (Free/Forced Rigid Body)
# ---------------------------------------------------------------------------


def _euler_axis_drift(q: np.ndarray, Pi: np.ndarray, J0: np.ndarray, axis: int, tau: float) -> Tuple[np.ndarray, np.ndarray]:
    """
    Exact elementary rotation around principal body axis `axis` in {0, 1, 2}
    for the McLachlan (1993) / Reich (1994) symplectic splitting of Euler's
    rigid-body equations on T*SO(3):
      alpha = tau * Pi[axis] / J0[axis]
      q_new  = q * exp_q(alpha * e_axis)
      Pi_new = exp(-alpha * Hat(e_axis)) @ Pi
    Preserves R(q) @ Pi (spatial angular momentum L) identically to machine precision!
    """
    alpha = tau * Pi[axis] / J0[axis]
    c = math.cos(alpha)
    s = math.sin(alpha)
    ch = math.cos(0.5 * alpha)
    sh = math.sin(0.5 * alpha)

    dq = np.array([ch, 0.0, 0.0, 0.0], dtype=float)
    dq[1 + axis] = sh
    q_new = versor_mul(q, dq)

    Pi_new = Pi.copy()
    if axis == 0:
        Pi_new[1] = c * Pi[1] + s * Pi[2]
        Pi_new[2] = -s * Pi[1] + c * Pi[2]
    elif axis == 1:
        Pi_new[0] = c * Pi[0] - s * Pi[2]
        Pi_new[2] = s * Pi[0] + c * Pi[2]
    else:
        Pi_new[0] = c * Pi[0] + s * Pi[1]
        Pi_new[1] = -s * Pi[0] + c * Pi[1]
    return q_new, Pi_new


def step_rigid_body_lie_verlet(
    block: Block3D,
    dt: float,
    force_fn=None,
) -> None:
    """
    Second-order symplectic Lie-Verlet step on T*SE(3) for a single rigid block.
    Uses McLachlan's 5-stage Strang splitting on T*SO(3):
      Phi_1(dt/2) o Phi_2(dt/2) o Phi_3(dt) o Phi_2(dt/2) o Phi_1(dt/2).
    """
    if force_fn is None:
        F0 = np.zeros(3)
        M0 = np.zeros(3)
    else:
        F0, M0 = force_fn(block)

    # Half kick: translational velocity & spatial angular momentum L = R J0 Omega
    v_half = block.v + 0.5 * dt * (F0 / block.mass)
    R0 = block.R
    L_half = R0 @ (block.J0 * block.omega_body) + 0.5 * dt * M0
    Pi = R0.T @ L_half

    # Full drift: translation + exact 5-stage Euler-Poinsot splitting on SO(3)
    block.u = block.u + dt * v_half
    q = block.q.copy()
    q, Pi = _euler_axis_drift(q, Pi, block.J0, 0, 0.5 * dt)
    q, Pi = _euler_axis_drift(q, Pi, block.J0, 1, 0.5 * dt)
    q, Pi = _euler_axis_drift(q, Pi, block.J0, 2, dt)
    q, Pi = _euler_axis_drift(q, Pi, block.J0, 1, 0.5 * dt)
    q, Pi = _euler_axis_drift(q, Pi, block.J0, 0, 0.5 * dt)
    block.q = versor_normalize(q)

    # Second half kick
    if force_fn is None:
        F1 = np.zeros(3)
        M1 = np.zeros(3)
    else:
        F1, M1 = force_fn(block)

    block.v = v_half + 0.5 * dt * (F1 / block.mass)
    R1 = block.R
    L1 = R1 @ Pi + 0.5 * dt * M1
    block.omega_body = (R1.T @ L1) / block.J0
