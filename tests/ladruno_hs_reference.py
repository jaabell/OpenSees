"""Reference (oracle) for the LadrunoHS / LadrunoHSSmall double-hardening soil model.

Pure-numpy reference implementation of SRC/material/nD/LadrunoHSKernel.h:
  * Schanz, Vermeer & Bonnier (1999) Hardening Soil (HS) 4-surface model:
      - Surface 1 (f^s): Hyperbolic shear-hardening cone with Rowe (1962)
        stress-dilatancy and optional e >= e_max dilatancy cutoff.
      - Surface 2 (f^f): Ultimate failure truncation at q_tilde = M_c * (p + a).
      - Surface 3 (f^c): Circular-q elliptical volumetric cap with exact 3D associated
        flow in (p', q) space and exact constructor auto-calibration of (alpha, beta)
        from (E_oed^ref, K_0^nc).
      - Surface 4 (f^t): mean-stress tension cutoff p >= p_cut = max(p_min - a, -sigma_t).
  * Dual Lode-angle formulations (-lodeShape mc | mn):
      - 'mc': Mohr-Coulomb hexagon (Schanz et al. 1999 / PLAXIS HS / FLAC PH)
        with C^infinity endpoint-preserving corner smoothing at sin(3*theta) = +-1.
      - 'mn': Panteghini & Lagioia (2014) strictly convex Matsuoka-Nakai locus
        (I1*I2/I3 = m_MN), coinciding identically with 'mc' at triaxial
        compression (theta = +pi/6) and triaxial extension (theta = -pi/6) while
        strictly circumscribing 'mc' at intermediate Lode angles (PlaneStrain).
  * Benz (2007) / Benz, Vermeer & Schwab (2009) HSsmall overlay (-smallStrain):
      - 6-component deviatoric strain-history tensor H updated via spectral
        projection in the principal frame of d(e), with exact step-integrated
        Hardin-Drnevich secant/tangent modulus G_t(gamma_hist) in [G_ur, G_0]
        and Masing's 2nd rule upon strain reversal.

Sign convention inside the kernel:
  * Compression-positive effective stress (p = tr(sigma)/3 > 0 in compression)
    and compression-positive strain (eps_v = tr(eps) > 0 in compression).
  * External OpenSees interface negates stress and strain at the wrapper boundary
    (leaving the 6x6 tangent matrix C^alg unchanged in sign).
  * Voigt order (6-component): [11, 22, 33, 12, 23, 31], with engineering shear
    strains [eps_11, eps_22, eps_33, gamma_12, gamma_23, gamma_31].

No OpenSees / openseespy dependency — numpy only.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import math
from typing import Tuple

import numpy as np


# --------------------------------------------------------------------------- #
#  Voigt <-> 3x3 symmetric tensor helpers (OpenSees order: 11,22,33,12,23,31) #
# --------------------------------------------------------------------------- #
_VOIGT_I = (0, 1, 2, 0, 1, 2)
_VOIGT_J = (0, 1, 2, 1, 2, 0)
_I3 = np.eye(3, dtype=float)
_I6_M = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 0.0], dtype=float)
_IDEV6 = np.diag([1.0, 1.0, 1.0, 0.5, 0.5, 0.5]) - np.outer(_I6_M, _I6_M) / 3.0


def stress_voigt_to_tensor(sig6: np.ndarray) -> np.ndarray:
    """Convert 6-component stress [s11, s22, s33, s12, s23, s31] to 3x3 matrix."""
    T = np.zeros((3, 3), dtype=float)
    for k in range(6):
        i, j = _VOIGT_I[k], _VOIGT_J[k]
        T[i, j] = sig6[k]
        T[j, i] = sig6[k]
    return T


def stress_tensor_to_voigt(T: np.ndarray) -> np.ndarray:
    """Convert symmetric 3x3 stress tensor to [s11, s22, s33, s12, s23, s31]."""
    return np.array([T[_VOIGT_I[k], _VOIGT_J[k]] for k in range(6)], dtype=float)


def strain_voigt_to_tensor(eps6: np.ndarray) -> np.ndarray:
    """Convert 6-component engineering strain [e11, e22, e33, g12, g23, g31] to 3x3 tensor."""
    T = np.zeros((3, 3), dtype=float)
    for k in range(3):
        T[k, k] = eps6[k]
    for k in range(3, 6):
        i, j = _VOIGT_I[k], _VOIGT_J[k]
        T[i, j] = 0.5 * eps6[k]
        T[j, i] = 0.5 * eps6[k]
    return T


def strain_tensor_to_voigt(T: np.ndarray) -> np.ndarray:
    """Convert symmetric 3x3 strain tensor to engineering Voigt [e11, e22, e33, g12, g23, g31]."""
    return np.array(
        [T[0, 0], T[1, 1], T[2, 2], 2.0 * T[0, 1], 2.0 * T[1, 2], 2.0 * T[2, 0]],
        dtype=float,
    )


# --------------------------------------------------------------------------- #
#  Parameters & Constructor Auto-Calibration of (alpha, beta_cap)             #
# --------------------------------------------------------------------------- #
@dataclass
class HSParams:
    E50_ref: float
    Eoed_ref: float
    Eur_ref: float
    m: float
    c: float
    phi_deg: float
    psi_deg: float
    nu_ur: float = 0.20
    p_ref: float = 100.0
    Rf: float = 0.90
    K0nc: float = -1.0          # <= 0 means auto: 1 - sin(phi)
    sigma_t: float = 0.0        # Rankine tensile strength >= 0
    OCR: float = 1.0
    pop: float = 0.0            # Pre-overburden pressure >= 0
    e0: float = 0.50
    emax: float = -1.0          # <= 0 means dilatancy cutoff inactive
    use_small_strain: bool = False
    G0_ref: float = 0.0
    gamma_07: float = 1.0e-4
    lode_shape: str = "mc"      # "mc" (Mohr-Coulomb) or "mn" (Matsuoka-Nakai)
    stiff_stress: str = "sigma3"  # "sigma3" (PLAXIS HS) or "p" (mean stress GHS)
    alpha_cap: float = -1.0     # <= 0 means auto-calibrate from (Eoed_ref, K0nc)
    beta_cap: float = -1.0      # <= 0 means auto-calibrate from (Eoed_ref, K0nc)
    p_min_ratio: float = 1.0e-3
    # WP-282 (G03): "k0nc" | "radial" | "auto_iso" (mirror of OcrPath in LadrunoHSKernel.h; the
    # material's parser resolves `-ocrPath auto` with ocr_path_default). After p_min_ratio:
    # callers build HSParams positionally.
    ocr_path: str = "k0nc"
    # (HSParams::vertical_axis, `-vertical`, has no mirror: the material resolves sigma_v and passes
    # it as sig_v, which initialize_state_with_history below takes as an argument.)
    # WP-282 (G06): mirror of HSParams::zero_step_return (the material's strength-reduction mode):
    # a zero strain increment still returns a stress outside the surfaces. False = the nil-step
    # shortcut. HSParams::user_K0nc has no mirror: the oracle has no runtime-update path.
    zero_step_return: bool = False

    # Derived constants populated in __post_init__
    phi: float = field(init=False)
    psi: float = field(init=False)
    sin_phi: float = field(init=False)
    cos_phi: float = field(init=False)
    sin_psi: float = field(init=False)
    sin_phicv: float = field(init=False)
    calib_flags: int = field(init=False, default=0)
    a_apex: float = field(init=False)
    p_hat_ref: float = field(init=False)
    p_min: float = field(init=False)
    M_c: float = field(init=False)
    delta_lode: float = field(init=False)
    gamma_mn: float = field(init=False)
    c0_mn: float = field(init=False)
    gamma_mc: float = field(init=False)
    th_max_mc: float = field(init=False)
    Ei_ref: float = field(init=False)
    Gur_ref: float = field(init=False)
    Kur_ref: float = field(init=False)

    def __post_init__(self) -> None:
        if self.E50_ref <= 0.0 or self.Eoed_ref <= 0.0 or self.Eur_ref <= 0.0:
            raise ValueError("Reference moduli E50_ref, Eoed_ref, Eur_ref must be > 0.")
        if not (0.0 <= self.m <= 1.0):
            raise ValueError("Power exponent m must be in [0, 1].")
        if not (0.0 < self.phi_deg < 89.0):
            raise ValueError("Friction angle phi_deg must be in (0, 89) deg.")
        if not (0.0 <= self.psi_deg <= self.phi_deg + 1.0e-12):
            raise ValueError("Dilatancy angle psi_deg must be in [0, phi_deg].")
        if not (-1.0 < self.nu_ur < 0.495):
            raise ValueError("Poisson ratio nu_ur must be in (-1, 0.495).")
        if not (0.0 < self.Rf < 1.0):
            raise ValueError("Failure ratio Rf must be in (0, 1).")
        # WP-282 (G22), mirror of HSParams::finalize: c < 0 puts the apex on the compressive
        # side; `not (c >= 0)` refuses NaN too.
        if not (self.c >= 0.0):
            raise ValueError("Cohesion c must be >= 0.")

        self.phi = math.radians(self.phi_deg)
        self.psi = math.radians(self.psi_deg)
        self.sin_phi = math.sin(self.phi)
        self.cos_phi = math.cos(self.phi)
        self.sin_psi = math.sin(self.psi)
        self.sin_phicv = max(
            0.0, (self.sin_phi - self.sin_psi) / (1.0 - self.sin_phi * self.sin_psi)
        )
        if self.K0nc <= 0.0:
            self.K0nc = 1.0 - self.sin_phi
        self.a_apex = self.c * (self.cos_phi / self.sin_phi) if self.sin_phi > 1e-12 else 0.0
        self.p_hat_ref = self.p_ref + self.a_apex
        self.p_min = max(1.0e-6, self.p_min_ratio * self.p_ref)

        self.M_c = 6.0 * self.sin_phi / (3.0 - self.sin_phi)
        self.delta_lode = (3.0 + self.sin_phi) / (3.0 - self.sin_phi)

        # Panteghini & Lagioia (2014) Eq. (18) exact Matsuoka-Nakai constants:
        s2 = self.sin_phi * self.sin_phi
        self.gamma_mn = (9.0 - s2) * self.sin_phi / ((3.0 + s2) ** 1.5)
        self.c0_mn = math.cos(math.acos(-self.gamma_mn) / 3.0)

        # Endpoint-preserving C^infinity Mohr-Coulomb smoothing constant:
        self.gamma_mc = 1.0 - 1.0e-7
        self.th_max_mc = math.asin(self.gamma_mc) / 3.0

        self.Ei_ref = 2.0 * self.E50_ref / (2.0 - self.Rf)
        if self.Eur_ref < 1.001 * self.Ei_ref:
            raise ValueError(
                f"Eur_ref ({self.Eur_ref}) must exceed Ei_ref = 2*E50_ref/(2-Rf) ({self.Ei_ref})."
            )
        self.Gur_ref = self.Eur_ref / (2.0 * (1.0 + self.nu_ur))
        self.Kur_ref = self.Eur_ref / (3.0 * (1.0 - 2.0 * self.nu_ur))

        self.lode_shape = self.lode_shape.lower()
        if self.lode_shape not in ("mc", "mn"):
            raise ValueError(f"Unknown lode_shape '{self.lode_shape}' (expected 'mc' or 'mn').")
        self.stiff_stress = self.stiff_stress.lower()
        if self.stiff_stress not in ("sigma3", "p"):
            raise ValueError(f"Unknown stiff_stress '{self.stiff_stress}' (expected 'sigma3' or 'p').")
        if self.ocr_path not in ("k0nc", "radial", "auto_iso"):
            raise ValueError(f"Unknown ocr_path '{self.ocr_path}' (expected 'k0nc', 'radial' or 'auto_iso').")

        if self.K0nc >= 1.0:
            raise ValueError("K0nc must be < 1.")
        self.calib_flags = 0
        if self.alpha_cap <= 0.0 or self.beta_cap <= 0.0:
            alpha_cal, beta_cal = calibrate_cap_parameters(self)
            if self.alpha_cap <= 0.0:
                self.alpha_cap = alpha_cal
            if self.beta_cap <= 0.0:
                self.beta_cap = beta_cal


PSI_RAMP_FRAC = 0.05  # mirrors HSParams::kPsiRampFrac


def mobilised_sin_psi(p: HSParams, s_phim: float) -> Tuple[float, float]:
    """PLAXIS HS mobilised dilatancy: (sin psi_m, d sin psi_m / d sin phi_m).

    psi_m = 0 for sin phi_m < 3/4 sin phi or psi = 0; otherwise max(Rowe, 0), ramped in
    linearly over the first 5 % of sin phi above the threshold (C0). Mirrors
    HSParams::mobilised_sin_psi in LadrunoHSKernel.h (no contractant branch).
    """
    s_t = 0.75 * p.sin_phi
    if p.sin_psi <= 0.0 or s_phim < s_t:
        return 0.0, 0.0
    den = 1.0 - s_phim * p.sin_phicv
    rowe = (s_phim - p.sin_phicv) / den
    if rowe <= 0.0:
        return 0.0, 0.0
    drowe = (1.0 - p.sin_phicv ** 2) / (den * den)
    delta = PSI_RAMP_FRAC * p.sin_phi
    if s_phim < s_t + delta:
        r = (s_phim - s_t) / delta
        return rowe * r, drowe * r + rowe / delta
    return rowe, drowe


def calibrate_cap_parameters(p: HSParams) -> Tuple[float, float]:
    """Closed-form calibration of (alpha_cap, beta_cap) from (Eoed_ref, K0nc).

    Guarantees that along virgin 1D oedometric compression (d_eps2 = d_eps3 = 0)
    on the K0nc normal-consolidation ray (hat_sig3 = K0nc * hat_sig1):
      1. Lateral stress ratio remains hat_sig3 / hat_sig1 = K0nc at all stresses, and
      2. Axial tangent stiffness satisfies d(sig1)/d(eps1) = Eoed_ref * (hat_sig1 / p_hat_ref)^m.
    """
    K0 = p.K0nc
    kp = (1.0 + 2.0 * K0) / 3.0
    kq = 1.0 - K0
    eta_K0 = kq / kp

    r_K0 = p.Rf * ((1.0 - K0) / K0) * ((1.0 - p.sin_phi) / (2.0 * p.sin_phi))
    if r_K0 >= 0.99:
        raise ValueError(
            f"K0nc = {K0} puts the K0nc path at the hyperbolic shear limit (r = {r_K0:.3f} >= 0.99)."
        )

    s_phim_K0 = (1.0 - K0) / (1.0 + K0)
    s_psim_K0, _ = mobilised_sin_psi(p, s_phim_K0)

    s_K0 = (K0 ** p.m) if p.stiff_stress == "sigma3" else (kp ** p.m)

    # Rate of plastic shear strain d(gamma^p)/d(sig1) along the virgin K0nc ray:
    d_gam_p = (1.0 - p.m) * kq * (
        2.0 / (p.Ei_ref * s_K0 * (1.0 - r_K0)) - 2.0 / (p.Eur_ref * s_K0)
    )

    Av = 1.0 / p.Eoed_ref - kp / (p.Kur_ref * s_K0) + s_psim_K0 * d_gam_p
    # PLAXIS gamma^p on the (TXC-like, k1 = 2/3) K0nc path: d(eps_q^p) = dgam (1 - sin psi_m/3)/2
    Aq = 2.0 / (3.0 * p.Eoed_ref) - kq / (3.0 * p.Gur_ref * s_K0) - 0.5 * (1.0 - s_psim_K0 / 3.0) * d_gam_p

    # Guard admissible positive cap compliances:
    floor = 1.0e-3 / p.Eoed_ref
    flags = 0
    if Av < floor:
        flags |= 2
    if Aq < floor:
        flags |= 4
    Av_eff = max(Av, floor)
    Aq_eff = max(Aq, floor)

    alpha_raw = math.sqrt(eta_K0 * Av_eff / Aq_eff)
    alpha = max(0.20, min(5.0, alpha_raw))
    if alpha != alpha_raw:
        flags |= 1
    p.calib_flags = flags
    kpp = kp * math.sqrt(1.0 + (eta_K0 / alpha) ** 2)
    beta_cap = Av_eff * (kpp ** (p.m - 1.0))
    return alpha, beta_cap


# --------------------------------------------------------------------------- #
#  Lode Shape Function Theta(x), Minor Principal Stress Factor k3(x),         #
#  and Principal Stress Difference Factor Theta_sigma(x)                      #
#  where x = sin(3 * theta_c) = 13.5 * J3 / q^3 in [-1, +1]                   #
# --------------------------------------------------------------------------- #
def lode_theta_and_deriv(p: HSParams, x: float) -> Tuple[float, float]:
    """Return (Theta(x), dTheta/dx) normalized so Theta(+1)=1 (TXC) and Theta(-1)=delta (TXE)."""
    x_clamped = max(-1.0, min(1.0, float(x)))
    if p.lode_shape == "mn":
        # Panteghini & Lagioia (2014) Eq. (17)-(19):
        arg = -p.gamma_mn * x_clamped
        psi = math.acos(arg) / 3.0
        Theta = math.cos(psi) / p.c0_mn
        denom = math.sqrt(max(1.0e-30, 1.0 - arg * arg))
        dpsi_dx = p.gamma_mn / (3.0 * denom)
        dTheta_dx = -math.sin(psi) * dpsi_dx / p.c0_mn
        return Theta, dTheta_dx
    else:
        # Endpoint-exact C^infinity Mohr-Coulomb hexagon:
        arg = p.gamma_mc * x_clamped
        th = math.asin(arg) / 3.0
        c_max = math.cos(p.th_max_mc)
        s_max = math.sin(p.th_max_mc)
        A_c = 3.0 / c_max
        B_s = p.sin_phi / s_max
        inv_denom = 1.0 / (3.0 - p.sin_phi)
        Theta = (A_c * math.cos(th) - B_s * math.sin(th)) * inv_denom
        dth_dx = p.gamma_mc / (3.0 * math.sqrt(max(1.0e-30, 1.0 - arg * arg)))
        dTheta_dx = (-A_c * math.sin(th) - B_s * math.cos(th)) * inv_denom * dth_dx
        return Theta, dTheta_dx


def lode_factors_and_derivs(
    p: HSParams, x: float
) -> Tuple[float, float, float, float, float, float]:
    """Return (Theta, dTheta_dx, k3, dk3_dx, Theta_sig, dTheta_sig_dx).

    Here:
      * hat_sig3 = p_hat - k3(x) * q  (with k3(+1) = 1/3 in TXC, k3(-1) = 2/3 in TXE)
      * q_sigma  = Theta_sig(x) * q   (with Theta_sig(+-1) = 1, and q_sigma = sig1 - sig3 for MC)
    """
    x_clamped = max(-1.0, min(1.0, float(x)))
    Theta, dTheta_dx = lode_theta_and_deriv(p, x_clamped)

    arg = p.gamma_mc * x_clamped
    th = math.asin(arg) / 3.0
    c_max = math.cos(p.th_max_mc)
    s_max = math.sin(p.th_max_mc)
    dth_dx = p.gamma_mc / (3.0 * math.sqrt(max(1.0e-30, 1.0 - arg * arg)))

    c_ratio = math.cos(th) / c_max
    dc_dx = (-math.sin(th) / c_max) * dth_dx
    s_norm = math.sin(th) / s_max
    ds_dx = (math.cos(th) / s_max) * dth_dx

    k3 = 0.5 * (c_ratio - (1.0 / 3.0) * s_norm)
    dk3_dx = 0.5 * (dc_dx - (1.0 / 3.0) * ds_dx)

    inv_alpha_phi = (3.0 - p.sin_phi) / (3.0 * (1.0 - p.sin_phi))
    Theta_sig = (Theta - p.M_c * k3) * inv_alpha_phi
    dTheta_sig_dx = (dTheta_dx - p.M_c * dk3_dx) * inv_alpha_phi
    return Theta, dTheta_dx, k3, dk3_dx, Theta_sig, dTheta_sig_dx


def k1_and_deriv(p: HSParams, x: float) -> Tuple[float, float]:
    """Major principal deviator factor s_1 = k1(x) q (k1(+1) = 2/3 TXC, k1(-1) = 1/3 TXE)."""
    x_clamped = max(-1.0, min(1.0, float(x)))
    arg = p.gamma_mc * x_clamped
    th = math.asin(arg) / 3.0
    c_max = math.cos(p.th_max_mc)
    s_max = math.sin(p.th_max_mc)
    dth_dx = p.gamma_mc / (3.0 * math.sqrt(max(1.0e-30, 1.0 - arg * arg)))
    c_ratio = math.cos(th) / c_max
    dc_dx = (-math.sin(th) / c_max) * dth_dx
    s_norm = math.sin(th) / s_max
    ds_dx = (math.cos(th) / s_max) * dth_dx
    return 0.5 * (c_ratio + (1.0 / 3.0) * s_norm), 0.5 * (dc_dx + (1.0 / 3.0) * ds_dx)


def gamma_factor(k1: float, dk1_dx: float, s_psim: float) -> Tuple[float, float, float]:
    """PLAXIS gamma^p = eps1^p - eps2^p - eps3^p (Schanz et al. 1999, Eq. 12).

    d(gamma^p) = c_gam d(eps_q^p), c_gam = 3 k1 / (1 - sin(psi_m)/3); returns
    (c_gam, d c_gam/dx, d c_gam/d sin psi_m). Mirrors gamma_factor in LadrunoHSKernel.h.
    """
    w = 1.0 - s_psim / 3.0
    return 3.0 * k1 / w, 3.0 * dk1_dx / w, k1 / (w * w)


def invariants_and_lode_grad(
    p: HSParams, sig6: np.ndarray, return_dx: bool = False
):
    """Compute (p_mean, q, x_sin3, Theta, dq_dsig6, dTheta_dsig6[, dx_dsig6]) in Voigt space.

    Note: gradient wrt Voigt stress [s11, s22, s33, s12, s23, s31] includes the
    factor of 2 on shear components so d(f)/d(sig6) . d(sig6) = df.
    """
    p_mean = (sig6[0] + sig6[1] + sig6[2]) / 3.0
    s0 = sig6[0] - p_mean
    s1 = sig6[1] - p_mean
    s2 = sig6[2] - p_mean
    s3, s4, s5 = sig6[3], sig6[4], sig6[5]

    J2 = 0.5 * (s0 * s0 + s1 * s1 + s2 * s2) + s3 * s3 + s4 * s4 + s5 * s5
    q = math.sqrt(3.0 * J2)
    if q < 1.0e-12:
        if return_dx:
            return p_mean, 0.0, 1.0, 1.0, np.zeros(6), np.zeros(6), np.zeros(6)
        return p_mean, 0.0, 1.0, 1.0, np.zeros(6), np.zeros(6)

    # Voigt gradient of q = sqrt(3*J2): dq/dsig = (3/(2*q)) * s_voigt_weight
    s_vec_w = np.array([s0, s1, s2, 2.0 * s3, 2.0 * s4, 2.0 * s5], dtype=float)
    dq_dsig = (1.5 / q) * s_vec_w

    # J3 = det(s) and its Voigt gradient dJ3/dsig = dev(s^2)
    J3 = (
        s0 * s1 * s2
        + 2.0 * s3 * s4 * s5
        - s0 * s4 * s4
        - s1 * s5 * s5
        - s2 * s3 * s3
    )
    # s^2 components:
    t00 = s0 * s0 + s3 * s3 + s5 * s5
    t11 = s3 * s3 + s1 * s1 + s4 * s4
    t22 = s5 * s5 + s4 * s4 + s2 * s2
    t01 = s0 * s3 + s3 * s1 + s5 * s4
    t12 = s3 * s5 + s1 * s4 + s4 * s2
    t20 = s5 * s0 + s4 * s3 + s2 * s5
    tr_t = (t00 + t11 + t22) / 3.0  # == (2/3) * J2
    dJ3_dsig = np.array(
        [
            t00 - tr_t,
            t11 - tr_t,
            t22 - tr_t,
            2.0 * t01,
            2.0 * t12,
            2.0 * t20,
        ],
        dtype=float,
    )

    q3 = q * q * q
    x_raw = 13.5 * J3 / q3
    x_sin3 = max(-1.0, min(1.0, x_raw))
    Theta, dTheta_dx = lode_theta_and_deriv(p, x_sin3)

    # dx/dsig = (13.5 / q^3) * dJ3/dsig - (3 * x / q) * dq/dsig
    dx_dsig = (13.5 / q3) * dJ3_dsig - (3.0 * x_sin3 / q) * dq_dsig
    dTheta_dsig = dTheta_dx * dx_dsig
    if return_dx:
        return p_mean, q, x_sin3, Theta, dq_dsig, dTheta_dsig, dx_dsig
    return p_mean, q, x_sin3, Theta, dq_dsig, dTheta_dsig


# --------------------------------------------------------------------------- #
#  Internal State                                                             #
# --------------------------------------------------------------------------- #
@dataclass
class HSState:
    sig: np.ndarray = field(default_factory=lambda: np.zeros(6, dtype=float))
    eps: np.ndarray = field(default_factory=lambda: np.zeros(6, dtype=float))
    gamma_p: float = 0.0
    p_p: float = 100.0
    void_ratio: float = 0.50
    # HSsmall deviatoric strain history state:
    e_dev: np.ndarray = field(default_factory=lambda: np.zeros((3, 3), dtype=float))
    H_hist: np.ndarray = field(default_factory=lambda: np.zeros((3, 3), dtype=float))
    gamma_hist_max: float = 0.0
    is_virgin: bool = True
    # WP-285 (G08): the deviatoric strain at the last small-strain reset (0 at the start, dev(eps)
    # at the 0 -> 1 flip and at resetSmallStrain); the extended-Masing rejoin measures from it.
    # The LAST field, so a positional construction is unchanged.
    e_dev_ref: np.ndarray = field(default_factory=lambda: np.zeros((3, 3), dtype=float))

    def copy(self) -> "HSState":
        return HSState(
            sig=self.sig.copy(),
            eps=self.eps.copy(),
            gamma_p=float(self.gamma_p),
            p_p=float(self.p_p),
            void_ratio=float(self.void_ratio),
            e_dev=self.e_dev.copy(),
            H_hist=self.H_hist.copy(),
            gamma_hist_max=float(self.gamma_hist_max),
            is_virgin=bool(self.is_virgin),
            e_dev_ref=self.e_dev_ref.copy(),
        )


def initialize_state_from_stress(
    p: HSParams, sig0_comp: np.ndarray, ocr: float = -1.0, pop: float = -1.0
) -> HSState:
    """Initialize a consistent committed HSState from an initial compressive stress sig0_comp."""
    st = HSState(
        sig=np.array(sig0_comp, dtype=float).copy(),
        eps=np.zeros(6, dtype=float),
        void_ratio=p.e0,
    )
    p_mean, q, x_sin3, Theta, _, _ = invariants_and_lode_grad(p, st.sig)
    _, _, k3, _, Th_sig, _ = lode_factors_and_derivs(p, x_sin3)
    q_tilde = Theta * q
    p_hat = max(p.p_min, p_mean + p.a_apex)

    # Equivalent preconsolidation pressure on the circular-in-pi-plane cap passing through (p_mean, q):
    p_eq = math.sqrt(p_hat * p_hat + (q / p.alpha_cap) ** 2) - p.a_apex
    ocr_use = p.OCR if ocr <= 0.0 else ocr
    pop_use = p.pop if pop < 0.0 else pop
    st.p_p = max(p.p_min, max(p_eq * ocr_use, p_eq + pop_use))

    # Mobilized shear hardening parameter gamma_p on the initial stress state:
    if q > 1.0e-12:
        st.gamma_p = max(0.0, _phi_shear(p, p_mean, q, k3, Th_sig)[0])
    else:
        st.gamma_p = 0.0
    return st


# --------------------------------------------------------------------------- #
#  WP-282 (G03): the overconsolidated initial state of every route            #
#  (mirror of ocr_path_default / ocr_path_for_route /                         #
#   initialize_state_with_history in LadrunoHSKernel.h, operation for         #
#   operation; sigma_1 from numpy eigvalsh: exact on a diagonal input, ~1e-16 #
#   from the kernel's Jacobi otherwise)                                       #
# --------------------------------------------------------------------------- #
OC_TOL = 1.0e-12  # HSParams::overconsolidated()


def overconsolidated(p: HSParams) -> bool:
    return p.OCR > 1.0 + OC_TOL or p.pop > OC_TOL


def ocr_path_default(has_sig0: bool, sig0) -> str:
    """The parser's `-ocrPath auto`: "auto_iso" for an isotropic -sig0/-sig03, else "k0nc"."""
    s = [float(v) for v in sig0]
    iso = has_sig0 and s[0] == s[1] == s[2] and s[3] == 0.0 and s[4] == 0.0 and s[5] == 0.0
    return "auto_iso" if iso else "k0nc"


def ocr_path_for_route(ocr_path: str, stage_flip: bool) -> str:
    """auto_iso stays auto_iso at the start (the pre-WP-282 arithmetic) and is k0nc at the stage
    0 -> 1 flip."""
    if ocr_path == "auto_iso":
        return "k0nc" if stage_flip else "auto_iso"
    return ocr_path


def initialize_state_with_history(
    p: HSParams, sig0_comp: np.ndarray, path: str = None, sig_v: float = None
) -> HSState:
    """OCR/POP initial state of the start route (path None: p.ocr_path at the start).

    NC, and "auto_iso" (an isotropic -sig0/-sig03 start, WP-282 review finding 3): the primitive
    with p.OCR / p.pop, the pre-WP-282 arithmetic bit for bit. "radial": p_p = lam p_eq(current),
    lam = max(OCR, 1 + POP/sigma_1), gamma_p at the current stress. "k0nc" (PLAXIS MMM 2015 Eqs
    2.41-2.46): sigma_p = max(OCR sigma_v, sigma_v + POP), sigma_v = sig_v when given (>= 0: a
    named vertical axis, 0 included, review finding 1) else sigma_1, cap and cone through the unshifted K0nc
    pre-state (sigma_p, K0nc sigma_p, K0nc sigma_p); p_p and gamma_p are the max of the current and
    pre-state values.
    """
    s = np.array(sig0_comp, dtype=float).copy()
    if path is None:
        path = ocr_path_for_route(p.ocr_path, False)
    if not overconsolidated(p) or path == "auto_iso":
        return initialize_state_from_stress(p, s)
    sig1 = float(np.max(np.linalg.eigvalsh(stress_voigt_to_tensor(s))))
    if path == "radial" and (sig1 > p.p_min or not (p.pop > 0.0)):
        lam = p.OCR
        if p.pop > 0.0:
            lam = max(lam, 1.0 + p.pop / sig1)
        return initialize_state_from_stress(p, s, ocr=lam, pop=0.0)
    st = initialize_state_from_stress(p, s, ocr=1.0, pop=0.0)
    sv = sig_v if (sig_v is not None and sig_v >= 0.0) else max(0.0, sig1)
    sp = max(p.OCR * sv, sv + p.pop)
    pre = np.array([sp, p.K0nc * sp, p.K0nc * sp, 0.0, 0.0, 0.0])
    p_pre, q_pre, x_pre, Th_pre, _, _ = invariants_and_lode_grad(p, pre)
    _, _, k3_pre, _, Ths_pre, _ = lode_factors_and_derivs(p, x_pre)
    p_hat_pre = max(p.p_min, p_pre + p.a_apex)
    p_eq_pre = math.sqrt(p_hat_pre * p_hat_pre + (q_pre / p.alpha_cap) * (q_pre / p.alpha_cap)) - p.a_apex
    st.p_p = max(st.p_p, p_eq_pre)
    q_seed = min(q_pre, 0.95 * p.M_c * p_hat_pre / Th_pre)
    if q_seed > 1.0e-12:
        st.gamma_p = max(st.gamma_p, max(0.0, _phi_shear(p, p_pre, q_seed, k3_pre, Ths_pre)[0]))
    return st


def stage_transition_state(p: HSParams, sig: np.ndarray, eps0: np.ndarray = None) -> HSState:
    """State part of LadrunoHS::applyStageTransition (stage 0 -> 1) from the stage-0 stress `sig`:
    initialize_state_with_history on the flip's path, then (normally consolidated only) gamma_p
    capped at the failure line through the current stress.

    WP-285 (G08): with `eps0`, the committed stage-0 strain (kernel 6-vector, compression
    positive), also the flip's restore and its new line: eps = eps0, e_dev = dev(eps0) and the
    small-strain origin e_dev_ref = dev(eps0), in the kernel's arithmetic (eps_i - (eps_0 + eps_1 +
    eps_2) / 3 on the diagonal, 0.5 gamma off it). The void ratio is left to the caller. Without
    `eps0` (G03's calls) nothing changes."""
    st = initialize_state_with_history(p, sig, path=ocr_path_for_route(p.ocr_path, True))
    if eps0 is not None:
        e = np.array(eps0, dtype=float).copy()
        ev = (e[0] + e[1] + e[2]) / 3.0
        ed = np.array([[e[0] - ev, 0.5 * e[3], 0.5 * e[5]],
                       [0.5 * e[3], e[1] - ev, 0.5 * e[4]],
                       [0.5 * e[5], 0.5 * e[4], e[2] - ev]])
        st.eps = e
        st.e_dev = ed
        st.e_dev_ref = ed.copy()
    if not overconsolidated(p):
        p_n, q_n, x_n, Th_n, _, _ = invariants_and_lode_grad(p, st.sig)
        _, _, k3_n, _, Ths_n, _ = lode_factors_and_derivs(p, x_n)
        if q_n > 1.0e-12:
            p_hat_n = max(p.p_min, p_n + p.a_apex)
            q_cap = min(q_n, p.M_c * p_hat_n / Th_n)
            st.gamma_p = min(st.gamma_p, max(0.0, _phi_shear(p, p_n, q_cap, k3_n, Ths_n)[0]))
    return st


def reset_small_strain(st: HSState) -> HSState:
    """WP-282 (G19) / WP-285 (G08): LadrunoHS::resetSmallStrainHistory on a committed state, in
    place: H = 0, is_virgin, gamma_hist_max = 0 and the small-strain origin e_dev_ref = e_dev."""
    st.H_hist = np.zeros((3, 3), dtype=float)
    st.is_virgin = True
    st.gamma_hist_max = 0.0
    st.e_dev_ref = st.e_dev.copy()
    return st


# --------------------------------------------------------------------------- #
#  Constitutive Helper Functions in (p, q, x_sin3) Space                      #
# --------------------------------------------------------------------------- #
def _stiffness_scale_and_derivs(
    p: HSParams, p_mean: float, q: float, k3: float = 1.0 / 3.0
) -> Tuple[float, float, float]:
    """Return (s, ds/dp, ds/dq) for stress-dependent stiffness scaling."""
    p_hat = p_mean + p.a_apex
    if p.stiff_stress == "sigma3":
        sig3_hat = p_hat - k3 * q
        if sig3_hat <= p.p_min:
            s = (p.p_min / p.p_hat_ref) ** p.m
            return s, 0.0, 0.0
        ratio = sig3_hat / p.p_hat_ref
        s = ratio ** p.m
        ds_dsig3 = (p.m / p.p_hat_ref) * (ratio ** (p.m - 1.0)) if p.m > 0.0 else 0.0
        return s, ds_dsig3, -k3 * ds_dsig3
    else:
        if p_hat <= p.p_min:
            s = (p.p_min / p.p_hat_ref) ** p.m
            return s, 0.0, 0.0
        ratio = p_hat / p.p_hat_ref
        s = ratio ** p.m
        ds_dp = (p.m / p.p_hat_ref) * (ratio ** (p.m - 1.0)) if p.m > 0.0 else 0.0
        return s, ds_dp, 0.0


def _phi_shear(
    p: HSParams,
    p_mean: float,
    q: float,
    k3: float = 1.0 / 3.0,
    Theta_sig: float = 1.0,
    dk3_dx: float = 0.0,
    dTheta_sig_dx: float = 0.0,
    return_dx: bool = False,
):
    """Return (Phi_s, dPhi_s/dp, dPhi_s/dq[, dPhi_s/dx]) for the hyperbolic shear cone f^s."""
    p_hat = max(p.p_min, p_mean + p.a_apex)
    sig3_raw = p_hat - k3 * q
    sig3_hat = max(p.p_min, sig3_raw)
    dsig3_dp = 1.0 if sig3_raw > p.p_min else 0.0
    dsig3_dq = -k3 if sig3_raw > p.p_min else 0.0
    dsig3_dx = -dk3_dx * q if sig3_raw > p.p_min else 0.0

    q_sig = max(0.0, Theta_sig * q)
    dqsig_dq = Theta_sig if (Theta_sig * q >= 0.0) else 0.0
    dqsig_dx = dTheta_sig_dx * q if (Theta_sig * q >= 0.0) else 0.0

    kf = 2.0 * p.sin_phi / (1.0 - p.sin_phi)
    qa = (kf / p.Rf) * sig3_hat
    dqa_dp = (kf / p.Rf) * dsig3_dp
    dqa_dq = (kf / p.Rf) * dsig3_dq
    dqa_dx = (kf / p.Rf) * dsig3_dx

    r_raw = q_sig / qa
    r = min(0.9999, max(0.0, r_raw))
    if 0.0 < r_raw < 0.9999:
        dr_dp = -(q_sig / (qa * qa)) * dqa_dp
        dr_dq = (dqsig_dq / qa) - (q_sig / (qa * qa)) * dqa_dq
        dr_dx = (dqsig_dx / qa) - (q_sig / (qa * qa)) * dqa_dx
    else:
        dr_dp = 0.0
        dr_dq = 0.0
        dr_dx = 0.0

    one_m_r = 1.0 - r
    c_hyp_raw = 2.0 / (p.Ei_ref * one_m_r) - 2.0 / p.Eur_ref
    c_hyp = max(0.0, c_hyp_raw)
    dc_dr = (2.0 / (p.Ei_ref * one_m_r * one_m_r)) if c_hyp_raw > 0.0 else 0.0
    dc_dp = dc_dr * dr_dp
    dc_dq = dc_dr * dr_dq
    dc_dx = dc_dr * dr_dx

    s, ds_dp, ds_dq = _stiffness_scale_and_derivs(p, p_mean, q, k3)
    ds_dx = (-ds_dp * dk3_dx * q) if (p.stiff_stress == "sigma3" and sig3_raw > p.p_min) else 0.0

    Phi_s = c_hyp * q_sig / s
    dPhi_dp = (dc_dp * q_sig) / s - (Phi_s / s) * ds_dp
    dPhi_dq = (dc_dq * q_sig + c_hyp * dqsig_dq) / s - (Phi_s / s) * ds_dq
    if return_dx:
        dPhi_dx = (dc_dx * q_sig + c_hyp * dqsig_dx) / s - (Phi_s / s) * ds_dx
        return Phi_s, dPhi_dp, dPhi_dq, dPhi_dx
    return Phi_s, dPhi_dp, dPhi_dq


def _rowe_dilatancy(
    p: HSParams,
    p_mean: float,
    q: float,
    void_ratio: float,
    k3: float = 1.0 / 3.0,
    Theta_sig: float = 1.0,
    dk3_dx: float = 0.0,
    dTheta_sig_dx: float = 0.0,
    return_dx: bool = False,
):
    """Return (sin_psi_m, d(sin_psi_m)/dp, d(sin_psi_m)/dq[, d(sin_psi_m)/dx]) per Rowe (1962)."""
    p_hat = max(p.p_min, p_mean + p.a_apex)
    sig3_raw = p_hat - k3 * q
    sig3_hat = max(p.p_min, sig3_raw)
    dsig3_dp = 1.0 if sig3_raw > p.p_min else 0.0
    dsig3_dq = -k3 if sig3_raw > p.p_min else 0.0
    dsig3_dx = -dk3_dx * q if sig3_raw > p.p_min else 0.0

    q_sig = max(0.0, Theta_sig * q)
    dqsig_dq = Theta_sig if (Theta_sig * q >= 0.0) else 0.0
    dqsig_dx = dTheta_sig_dx * q if (Theta_sig * q >= 0.0) else 0.0

    denom_raw = 2.0 * sig3_hat + q_sig
    denom = max(p.p_min, denom_raw)
    s_phim = min(0.995, max(0.0, q_sig / denom))
    if 0.0 < q_sig / denom < 0.995 and denom_raw > p.p_min:
        inv_d2 = 1.0 / (denom * denom)
        dsphim_dp = -2.0 * q_sig * dsig3_dp * inv_d2
        dsphim_dq = (2.0 * sig3_hat * dqsig_dq - 2.0 * q_sig * dsig3_dq) * inv_d2
        dsphim_dx = (2.0 * sig3_hat * dqsig_dx - 2.0 * q_sig * dsig3_dx) * inv_d2
    else:
        dsphim_dp = 0.0
        dsphim_dq = 0.0
        dsphim_dx = 0.0

    s_psim, dspsim_dsphim = mobilised_sin_psi(p, s_phim)

    # Dilatancy cutoff when void_ratio >= emax and soil attempts to dilate (s_psim > 0):
    if p.emax > 0.0 and void_ratio >= p.emax and s_psim > 0.0:
        if return_dx:
            return 0.0, 0.0, 0.0, 0.0
        return 0.0, 0.0, 0.0

    dspsi_dp = dspsim_dsphim * dsphim_dp
    dspsi_dq = dspsim_dsphim * dsphim_dq
    dspsi_dx = dspsim_dsphim * dsphim_dx

    if return_dx:
        return s_psim, dspsi_dp, dspsi_dq, dspsi_dx
    return s_psim, dspsi_dp, dspsi_dq


def _cap_pp_and_deriv(p: HSParams, p_p_n: float, deps_v_pc: float) -> Tuple[float, float]:
    """Return (p_p_new, dp_p_new / d(deps_v_pc)) from exact integrated cap hardening law."""
    pp_hat_n = max(p.p_min, p_p_n + p.a_apex)
    if deps_v_pc <= 0.0:
        return p_p_n, 0.0

    if abs(1.0 - p.m) > 1.0e-8:
        om = 1.0 - p.m
        base_n = (pp_hat_n / p.p_hat_ref) ** om
        inc = om * deps_v_pc / (p.beta_cap * p.p_hat_ref)
        val = max(1.0e-12, base_n + inc)
        pp_hat_new = p.p_hat_ref * (val ** (1.0 / om))
        dpp_ddeps = (1.0 / p.beta_cap) * ((pp_hat_new / p.p_hat_ref) ** p.m)
        return pp_hat_new - p.a_apex, dpp_ddeps
    else:
        # m == 1 logarithmic Cam-Clay limit:
        arg = deps_v_pc / (p.beta_cap * p.p_hat_ref)
        pp_hat_new = pp_hat_n * math.exp(min(50.0, arg))
        dpp_ddeps = pp_hat_new / (p.beta_cap * p.p_hat_ref)
        return pp_hat_new - p.a_apex, dpp_ddeps


# --------------------------------------------------------------------------- #
#  Benz (2007) HSsmall Paraelastic Predictor & Exact Fourth-Order Tangent     #
# --------------------------------------------------------------------------- #
def _phi_hssmall_integral(
    G0: float, Gur: float, c_h: float, gam: float
) -> Tuple[float, float]:
    """Return (Phi(gam) = int_0^gam G_t(s) ds, G_t(gam))."""
    if G0 <= Gur or c_h <= 0.0:
        return Gur * gam, Gur
    gam_cut = (math.sqrt(G0 / Gur) - 1.0) / c_h
    if gam <= gam_cut:
        op = 1.0 + c_h * gam
        return G0 * gam / op, G0 / (op * op)
    else:
        op_c = 1.0 + c_h * gam_cut
        val = G0 * gam_cut / op_c + Gur * (gam - gam_cut)
        return val, Gur


def _hssmall_predictor(
    p: HSParams, st_n: HSState, eps_new: np.ndarray, s_n: float
) -> Tuple[float, np.ndarray, np.ndarray, float, bool, np.ndarray, np.ndarray]:
    """Evaluate Benz (2007) HSsmall shear modulus G_e, updated history
    (e_dev, H_hist, gamma_hist_max, is_virgin), 6x6 paraelastic tangent
    C_e_alg = d(sig_tr)/d(eps_new) with non-auxetic K_e = (Kur_ref/Gur_ref)*G_e,
    and 6-vector dGe/d(eps_new).
    """
    Gur = p.Gur_ref * s_n
    Kur = p.Kur_ref * s_n
    kappa_KG = p.Kur_ref / p.Gur_ref
    e_new = strain_voigt_to_tensor(eps_new)
    eps_v_new = np.trace(e_new)
    e_dev_new = e_new - (eps_v_new / 3.0) * _I3
    de_dev = e_dev_new - st_n.e_dev
    # WP-285 (G08): the deviatoric strain since the last small-strain reset; the rejoin test, its
    # gamma_hist_max and the H re-seed measure it (de_dev and the returned e_dev_new do not)
    e_rel = e_dev_new - st_n.e_dev_ref
    deps_v = float((eps_new[0] - st_n.eps[0]) + (eps_new[1] - st_n.eps[1]) + (eps_new[2] - st_n.eps[2]))

    if (not p.use_small_strain) or p.G0_ref <= p.Gur_ref:
        C_e = Kur * np.outer(_I6_M, _I6_M) + 2.0 * Gur * _IDEV6
        return Gur, e_dev_new, st_n.H_hist.copy(), st_n.gamma_hist_max, st_n.is_virgin, C_e, np.zeros(6)

    G0 = p.G0_ref * s_n
    vals, vecs = np.linalg.eigh(de_dev)
    H_hat = vecs.T @ st_n.H_hist @ vecs
    w = np.ones(3, dtype=float)
    reversed_any = False
    for a in range(3):
        if vals[a] * H_hat[a, a] < -1.0e-16:
            w[a] = 0.0
            if abs(vals[a]) > 1.0e-12 and abs(H_hat[a, a]) > 1.0e-12:
                reversed_any = True

    virgin_new = st_n.is_virgin and (not reversed_any)
    W_mat = np.sqrt(np.outer(w, w))
    H0_hat = W_mat * H_hat
    H1_hat = H0_hat + np.diag(vals)
    H0 = vecs @ H0_hat @ vecs.T
    H1 = vecs @ H1_hat @ vecs.T

    gam0 = math.sqrt(max(0.0, 2.0 * float(np.sum(H0 * H0))))
    gam1 = math.sqrt(max(0.0, 2.0 * float(np.sum(H1 * H1))))
    dgam = gam1 - gam0
    gam_cur = math.sqrt(max(0.0, 2.0 * float(np.sum(e_rel * e_rel))))

    H1_voigt = stress_tensor_to_voigt(H1 - (np.trace(H1) / 3.0) * _I3)
    edev_voigt = stress_tensor_to_voigt(e_rel)
    de_voigt = stress_tensor_to_voigt(de_dev)

    # Extended Masing rule: when reloading exceeds the historical maximum
    # deviatoric strain norm since the last small-strain reset (gam_cur =
    # |e_dev_new - e_dev_ref| > gamma_hist_max, WP-285 G08), split the step at
    # gamma_hist_max so the loop closes on Masing (m_fac=2) and rejoins the
    # virgin backbone (m_fac=1) beyond gamma_hist_max; H is re-seeded with e_rel.
    if (
        (not virgin_new)
        and st_n.gamma_hist_max > 0.0
        and gam_cur > st_n.gamma_hist_max + 1.0e-12
        and dgam > 1.0e-12
        and gam1 > 1.0e-14
    ):
        c_h_m = 0.385 / (2.0 * max(1.0e-12, p.gamma_07))
        c_h_v = 0.385 / max(1.0e-12, p.gamma_07)

        gam_v0 = max(st_n.gamma_hist_max, gam_cur - dgam)
        dgam_v = max(0.0, gam_cur - gam_v0)
        dgam_m = max(0.0, dgam - dgam_v)
        gam_m1 = gam0 + dgam_m

        phi_m1, gt_m1 = _phi_hssmall_integral(G0, Gur, c_h_m, gam_m1)
        phi_m0, _ = _phi_hssmall_integral(G0, Gur, c_h_m, gam0)
        phi_v1, gt_v1 = _phi_hssmall_integral(G0, Gur, c_h_v, gam_cur)
        phi_v0, gt_v0 = _phi_hssmall_integral(G0, Gur, c_h_v, gam_v0)

        dphi = (phi_m1 - phi_m0) + (phi_v1 - phi_v0)
        G_sec = max(Gur, min(G0, dphi / dgam))
        K_sec = kappa_KG * G_sec

        if gam_cur - dgam < st_n.gamma_hist_max:
            coef_gam1 = (gt_m1 - G_sec) / dgam
            coef_gcur = (gt_v1 - gt_m1) / dgam
        else:
            coef_gam1 = (gt_v0 - G_sec) / dgam
            coef_gcur = (gt_v1 - gt_v0) / dgam

        dGe_deps = coef_gam1 * (2.0 / gam1) * H1_voigt + coef_gcur * (2.0 / gam_cur) * edev_voigt
        virgin_new = True
        H1 = e_rel.copy()
        gam_hist_max_new = max(st_n.gamma_hist_max, gam_cur)
        C_e = (
            K_sec * np.outer(_I6_M, _I6_M)
            + 2.0 * G_sec * _IDEV6
            + 2.0 * np.outer(de_voigt, dGe_deps)
            + kappa_KG * deps_v * np.outer(_I6_M, dGe_deps)
        )
        return G_sec, e_dev_new, H1, gam_hist_max_new, virgin_new, C_e, dGe_deps

    gam_hist_max_new = max(st_n.gamma_hist_max, gam_cur)

    m_fac = 1.0 if virgin_new else 2.0
    c_h = 0.385 / (m_fac * max(1.0e-12, p.gamma_07))

    phi1, gt1 = _phi_hssmall_integral(G0, Gur, c_h, gam1)
    phi0, _ = _phi_hssmall_integral(G0, Gur, c_h, gam0)

    if abs(dgam) > 1.0e-12 and gam1 > 1.0e-14:
        G_sec = (phi1 - phi0) / dgam
        K_sec = kappa_KG * G_sec
        dGsec_dgam1 = (gt1 - G_sec) / dgam
        dgam1_deps = (2.0 / gam1) * H1_voigt
        dGe_deps = dGsec_dgam1 * dgam1_deps
        C_e = (
            K_sec * np.outer(_I6_M, _I6_M)
            + 2.0 * G_sec * _IDEV6
            + 2.0 * np.outer(de_voigt, dGe_deps)
            + kappa_KG * deps_v * np.outer(_I6_M, dGe_deps)
        )
        return G_sec, e_dev_new, H1, gam_hist_max_new, virgin_new, C_e, dGe_deps
    else:
        K_t1 = kappa_KG * gt1
        C_e = K_t1 * np.outer(_I6_M, _I6_M) + 2.0 * gt1 * _IDEV6
        return gt1, e_dev_new, H1, gam_hist_max_new, virgin_new, C_e, np.zeros(6)


# --------------------------------------------------------------------------- #
#  2D (p, q) Return-Map Solvers + Analytical Sensitivity d(p,q)/d(p_tr,q_tr,x,Ge)#
# --------------------------------------------------------------------------- #
def _solve_regime1_shear(
    p: HSParams,
    p_tr: float,
    q_tr: float,
    x_sin3: float,
    Ke: float,
    Ge: float,
    gamma_p_n: float,
    void_ratio: float,
) -> Tuple[bool, float, float, float, np.ndarray]:
    """Solve Regime 1 (Hyperbolic shear cone f^s = 0 only, dlambda_c = 0).

    Unknowns y = [p, q]. With e = (q_tr - q)/(3 Ge) and the PLAXIS plastic shear strain
    dgam = c_gam(x, sin_psi_m(p, q)) * e (see gamma_factor):
    R0(p, q) = p - p_tr - Ke * sin_psi_m(p, q, x) * dgam = 0
    R1(p, q) = Phi_s(p, q, x) - gamma_p_n - dgam = 0
    """
    Theta, _, k3, dk3_dx, Th_sig, dTh_sig_dx = lode_factors_and_derivs(p, x_sin3)
    k1, dk1_dx = k1_and_deriv(p, x_sin3)
    inv_3Ge = 1.0 / (3.0 * Ge)
    p_min_val = p.p_min - p.a_apex
    p_cur = max(1.0001 * p.p_min - p.a_apex, p_tr)
    q_max_fail = p.M_c * max(p.p_min, p_cur + p.a_apex) / Theta
    q_cur = min(q_tr, 0.98 * q_max_fail)
    c_max, _, _ = gamma_factor(k1, dk1_dx, max(0.0, p.sin_psi))

    def evaluate(p_v: float, q_v: float):
        s_psim, dspsi_dp, dspsi_dq, dspsi_dx = _rowe_dilatancy(
            p, p_v, q_v, void_ratio, k3, Th_sig, dk3_dx, dTh_sig_dx, return_dx=True
        )
        Phi_s, dPhi_dp, dPhi_dq, dPhi_dx = _phi_shear(
            p, p_v, q_v, k3, Th_sig, dk3_dx, dTh_sig_dx, return_dx=True
        )
        cg, dcg_dx, dcg_ds = gamma_factor(k1, dk1_dx, s_psim)
        e = inv_3Ge * (q_tr - q_v)
        dgam = cg * e
        dg_dp = e * dcg_ds * dspsi_dp
        dg_dq = -cg * inv_3Ge + e * dcg_ds * dspsi_dq
        dg_dx = e * (dcg_dx + dcg_ds * dspsi_dx)
        dg_dqt = cg * inv_3Ge
        R0 = p_v - p_tr - Ke * s_psim * dgam
        R1 = Phi_s - gamma_p_n - dgam
        J_y = np.array(
            [
                [1.0 - Ke * (dspsi_dp * dgam + s_psim * dg_dp), -Ke * (dspsi_dq * dgam + s_psim * dg_dq)],
                [dPhi_dp - dg_dp, dPhi_dq - dg_dq],
            ],
            dtype=float,
        )
        # d/d(p_tr, q_tr, x, Ge); Ke * dgam is independent of Ge (Ke = (Kur/Gur) Ge, e ~ 1/Ge).
        J_tr = np.array(
            [
                [-1.0, -Ke * s_psim * dg_dqt, -Ke * (dspsi_dx * dgam + s_psim * dg_dx), 0.0],
                [0.0, -dg_dqt, dPhi_dx - dg_dx, dgam / Ge],
            ],
            dtype=float,
        )
        return R0, R1, dgam, J_y, J_tr

    def finalize_sens(p_sol: float, q_sol: float):
        _, _, dgam, J_y, J_tr = evaluate(p_sol, q_sol)
        if dgam < -1.0e-12:
            return False, p_sol, q_sol, 0.0, np.zeros((2, 4))
        if (Theta * q_sol) > p.M_c * (p_sol + p.a_apex) + 1.0e-10:
            return False, p_sol, q_sol, 0.0, np.zeros((2, 4))
        sens = -np.linalg.solve(J_y, J_tr)
        return True, p_sol, q_sol, max(0.0, dgam), sens

    for _ in range(45):
        p_hat = p_cur + p.a_apex
        if p_hat <= 0.5 * p.p_min:
            break
        R0, R1, _, J_y, _ = evaluate(p_cur, q_cur)
        if max(abs(R0) / max(1.0, p.p_ref), abs(R1)) < 1.0e-13:
            ok_f, p_f, q_f, dg_f, sens_f = finalize_sens(p_cur, q_cur)
            if ok_f:
                return True, p_f, q_f, dg_f, sens_f
            break
        J00, J01, J10, J11 = J_y[0, 0], J_y[0, 1], J_y[1, 0], J_y[1, 1]
        det = J00 * J11 - J01 * J10
        if abs(det) < 1.0e-30:
            break
        dp = -(J11 * R0 - J01 * R1) / det
        dq = -(-J10 * R0 + J00 * R1) / det

        alpha_ls = 1.0
        for _ in range(12):
            p_next = p_cur + alpha_ls * dp
            q_next = max(0.0, min(q_tr, q_cur + alpha_ls * dq))
            if (p_next + p.a_apex) > 0.99 * p.p_min and (
                Theta * q_next
            ) < 1.00001 * p.M_c * max(p.p_min, p_next + p.a_apex):
                p_cur, q_cur = p_next, q_next
                break
            alpha_ls *= 0.5
        else:
            break

    # 1D bracketed Newton-bisection fallback on q in [0, q_tr]:
    def solve_p_for_q(q_val: float) -> float:
        e = inv_3Ge * (q_tr - q_val)
        p_lo = p_min_val
        p_hi = max(p_lo, p_tr + Ke * max(0.0, p.sin_psi) * c_max * e)
        p_est = max(p_lo, min(p_hi, p_tr))
        for _ in range(35):
            s_psim, dspsi_dp, _ = _rowe_dilatancy(p, p_est, q_val, void_ratio, k3, Th_sig)
            cg, _, dcg_ds = gamma_factor(k1, dk1_dx, s_psim)
            r0 = p_est - p_tr - Ke * s_psim * cg * e
            if abs(r0) / max(1.0, p.p_ref) < 1.0e-14:
                break
            if r0 > 0.0:
                p_hi = min(p_hi, p_est)
            else:
                p_lo = max(p_lo, p_est)
            dr0 = 1.0 - Ke * e * dspsi_dp * (cg + s_psim * dcg_ds)
            pn = (p_est - r0 / dr0) if abs(dr0) > 1.0e-30 else 0.5 * (p_lo + p_hi)
            p_est = pn if (p_lo < pn < p_hi) else 0.5 * (p_lo + p_hi)
        return p_est

    def eval_r1_at_q(q_val: float) -> Tuple[float, float]:
        p_sol = solve_p_for_q(q_val)
        _, R1, _, _, _ = evaluate(p_sol, q_val)
        return R1, p_sol

    q_lo, q_hi = 0.0, q_tr
    p_at_tr = solve_p_for_q(q_tr)
    if Theta * q_tr > p.M_c * (p_at_tr + p.a_apex):
        ql, qh = 0.0, q_tr
        for _ in range(35):
            qm = 0.5 * (ql + qh)
            pm = solve_p_for_q(qm)
            if Theta * qm <= p.M_c * (pm + p.a_apex):
                ql = qm
            else:
                qh = qm
        q_hi = ql

    r1_hi, p_hi_sol = eval_r1_at_q(q_hi)
    if r1_hi < -1.0e-13:
        return False, p_cur, q_cur, 0.0, np.zeros((2, 4))
    if abs(r1_hi) < 1.0e-13:
        return finalize_sens(p_hi_sol, q_hi)

    r1_lo, _ = eval_r1_at_q(q_lo)
    if r1_lo > 1.0e-13:
        return False, p_cur, q_cur, 0.0, np.zeros((2, 4))

    q_est = 0.5 * (q_lo + q_hi)
    for _ in range(50):
        r1, p_est = eval_r1_at_q(q_est)
        if abs(r1) < 1.0e-13:
            return finalize_sens(p_est, q_est)
        if r1 > 0.0:
            q_hi, r1_hi = q_est, r1
        else:
            q_lo, r1_lo = q_est, r1
        q_sec = (
            (q_lo - r1_lo * (q_hi - q_lo) / (r1_hi - r1_lo))
            if abs(r1_hi - r1_lo) > 1.0e-30
            else 0.5 * (q_lo + q_hi)
        )
        q_est = (
            q_sec
            if (q_lo + 0.05 * (q_hi - q_lo) < q_sec < q_hi - 0.05 * (q_hi - q_lo))
            else 0.5 * (q_lo + q_hi)
        )

    return False, p_cur, q_cur, 0.0, np.zeros((2, 4))


def _solve_regime2_failure(
    p: HSParams,
    p_tr: float,
    q_tr: float,
    x_sin3: float,
    Ke: float,
    Ge: float,
    void_ratio: float,
) -> Tuple[bool, float, float, float, np.ndarray]:
    """Closed-form solution for Regime 2 (Ultimate failure truncation f^f = 0 only)."""
    Theta, dTheta_dx = lode_theta_and_deriv(p, x_sin3)
    k1, dk1_dx = k1_and_deriv(p, x_sin3)
    s_psi = 0.0 if (p.emax > 0.0 and void_ratio >= p.emax and p.sin_psi > 0.0) else p.sin_psi
    # q = q_tr - 3 Ge d(eps_q^p) = q_tr - g Ge dgam, g = 3 / c_gam (= 1.5 in TXC, psi = 0)
    cg, dcg_dx, _ = gamma_factor(k1, dk1_dx, s_psi)
    g = 3.0 / cg
    dg_dx = -3.0 * dcg_dx / (cg * cg)
    denom = g * Ge * Theta + p.M_c * Ke * s_psi
    dgam = (Theta * q_tr - p.M_c * (p_tr + p.a_apex)) / denom
    if dgam < -1.0e-12:
        return False, p_tr, q_tr, 0.0, np.zeros((2, 4))
    dgam = max(0.0, dgam)
    p_new = p_tr + Ke * s_psi * dgam
    q_new = max(0.0, q_tr - g * Ge * dgam)
    if (p_new + p.a_apex) <= p.p_min:
        return False, p_new, q_new, dgam, np.zeros((2, 4))

    # Exact derivatives of (p_new, q_new) wrt (p_tr, q_tr, x_sin3, Ge):
    # Note: since Ke = (Kur_ref/Gur_ref)*Ge, denom is proportional to Ge, so Ke*dgam and Ge*dgam
    # are independent of Ge (d(p_new)/dGe = 0, d(q_new)/dGe = 0)!
    ddgam_dptr = -p.M_c / denom
    ddgam_dqtr = Theta / denom
    ddgam_dx = (dTheta_dx * (q_tr - g * Ge * dgam) - dgam * Ge * Theta * dg_dx) / denom
    sens = np.array(
        [
            [
                1.0 + Ke * s_psi * ddgam_dptr,
                Ke * s_psi * ddgam_dqtr,
                Ke * s_psi * ddgam_dx,
                0.0,
            ],
            [
                -g * Ge * ddgam_dptr,
                1.0 - g * Ge * ddgam_dqtr,
                -Ge * (dg_dx * dgam + g * ddgam_dx),
                0.0,
            ],
        ],
        dtype=float,
    )
    return True, p_new, q_new, dgam, sens


def _solve_regime3_cap(
    p: HSParams,
    p_tr: float,
    q_tr: float,
    x_sin3: float,
    Ke: float,
    Ge: float,
    p_p_n: float,
) -> Tuple[bool, float, float, float, float, np.ndarray]:
    """Solve Regime 3 (Elliptical volumetric cap f^c = 0 only, dgam_p = 0)."""
    _ = x_sin3
    alpha2 = p.alpha_cap * p.alpha_cap
    p_lo = p.p_min - p.a_apex
    p_hi = p_tr
    p_cur = max(p_lo, min(p_tr, p_p_n))
    q_cur = q_tr

    p_scale = max(p.p_hat_ref, p_p_n + p.a_apex, p_tr + p.a_apex)
    scale_c = p_scale * p_scale

    for _ in range(50):
        p_hat = max(p.p_min, p_cur + p.a_apex)
        deps_v_pc = max(0.0, (p_tr - p_cur) / Ke)
        c_q = 1.0 + (3.0 * Ge / alpha2) * (deps_v_pc / p_hat)
        q_cur = q_tr / c_q
        pp_new, dpp_ddeps = _cap_pp_and_deriv(p, p_p_n, deps_v_pc)
        pp_hat = pp_new + p.a_apex

        R = (q_cur * q_cur) / alpha2 + p_hat * p_hat - pp_hat * pp_hat
        if abs(R) / scale_c < 1.0e-13 or (
            abs(p_hi - p_lo) <= 1.0e-14 * max(1.0, abs(p_cur)) and abs(R) / scale_c < 1.0e-9
        ):
            # Note: since Ke = kappa_KG * Ge, Ge * deps_v_pc = (p_tr - p_cur) / kappa_KG is independent of Ge,
            # while d(deps_v_pc)/dGe = -deps_v_pc / Ge in the cap hardening equation!
            dcq_dp = (3.0 * Ge / alpha2) * (
                -(1.0 / (Ke * p_hat)) - (deps_v_pc / (p_hat * p_hat))
            )
            dcq_dptr = (3.0 * Ge / alpha2) * (1.0 / (Ke * p_hat))

            J00 = q_cur * dcq_dp
            J01 = c_q
            J10 = 2.0 * p_hat + 2.0 * pp_hat * dpp_ddeps * (1.0 / Ke)
            J11 = 2.0 * q_cur / alpha2
            J_y = np.array([[J00, J01], [J10, J11]], dtype=float)
            J_tr = np.array(
                [
                    [q_cur * dcq_dptr, -1.0, 0.0, 0.0],
                    [
                        -2.0 * pp_hat * dpp_ddeps * (1.0 / Ke),
                        0.0,
                        0.0,
                        2.0 * pp_hat * dpp_ddeps * (deps_v_pc / Ge),
                    ],
                ],
                dtype=float,
            )
            sens = -np.linalg.solve(J_y, J_tr)
            return True, p_cur, q_cur, pp_new, deps_v_pc, sens

        if R > 0.0:
            p_hi = min(p_hi, p_cur)
        else:
            p_lo = max(p_lo, p_cur)
        dcq_dp = (3.0 * Ge / alpha2) * (
            -(1.0 / (Ke * p_hat)) - (deps_v_pc / (p_hat * p_hat))
        )
        dq_dp = -(q_cur / c_q) * dcq_dp
        dR_dp = (
            (2.0 * q_cur / alpha2) * dq_dp
            + 2.0 * p_hat
            + 2.0 * pp_hat * dpp_ddeps * (1.0 / Ke)
        )
        p_next = p_cur - R / dR_dp
        if p_next <= p_lo or p_next >= p_hi:
            p_cur = 0.5 * (p_lo + p_hi)
        else:
            p_cur = p_next

    return False, p_cur, q_cur, p_p_n, 0.0, np.zeros((2, 4))


def _solve_regime4_corner(
    p: HSParams,
    p_tr: float,
    q_tr: float,
    x_sin3: float,
    Ke: float,
    Ge: float,
    gamma_p_n: float,
    p_p_n: float,
    void_ratio: float,
    failure_mode: bool = False,
    force_1d_fallback: bool = False,
) -> Tuple[bool, float, float, float, float, np.ndarray]:
    """Solve Regime 4 (Simultaneous Shear [f^s or f^f] + Cap [f^c] corner)."""
    alpha2 = p.alpha_cap * p.alpha_cap
    kappa_KG = p.Kur_ref / p.Gur_ref
    Theta_0, dTheta_dx, k3_0, dk3_dx, Theta_sig_0, dTheta_sig_dx = lode_factors_and_derivs(p, x_sin3)
    k1_0, dk1_dx = k1_and_deriv(p, x_sin3)
    c_max, _, _ = gamma_factor(k1_0, dk1_dx, max(0.0, p.sin_psi))
    p_cur = max(p.p_min - p.a_apex, min(p_tr, max(p_p_n, 0.7 * p_tr)))
    q_cur = (
        (p.M_c * max(p.p_min, p_cur + p.a_apex) / Theta_0)
        if failure_mode
        else min(q_tr, 0.8 * p.M_c * max(p.p_min, p_cur + p.a_apex) / Theta_0)
    )
    p_scale = max(p.p_hat_ref, p_p_n + p.a_apex, p_tr + p.a_apex)
    scale0 = max(1.0, p_scale) if failure_mode else 1.0
    scale1 = p_scale * p_scale

    def eval_residuals(
        p_val: float,
        q_val: float,
        p_tr_v: float,
        q_tr_v: float,
        Th_v: float,
        k3_v: float,
        Th_sig_v: float,
        k1_v: float,
        Ke_v: float,
        Ge_v: float,
    ):
        p_hat = max(p.p_min, p_val + p.a_apex)
        q_tilde = Th_v * q_val
        deps_v_p = (p_tr_v - p_val) / Ke_v
        deps_q_p = (q_tr_v - q_val) / (3.0 * Ge_v)
        if failure_mode:
            s_psim = 0.0 if (p.emax > 0.0 and void_ratio >= p.emax and p.sin_psi > 0.0) else p.sin_psi
        else:
            s_psim, _, _ = _rowe_dilatancy(p, p_val, q_val, void_ratio, k3_v, Th_sig_v)

        k_cap = q_val / (alpha2 * p_hat)
        # d(eps_q^p) = dgam / c_gam + k_cap d(eps_v^pc) (PLAXIS gamma^p, see gamma_factor);
        # s_psim >= 0, k_cap >= 0 -> denom >= 1 / c_gam > 0
        c_gam, _, _ = gamma_factor(k1_v, 0.0, s_psim)
        denom = 1.0 / c_gam + k_cap * s_psim
        dgam_p = (deps_q_p - k_cap * deps_v_p) / denom
        deps_v_pc = deps_v_p + s_psim * dgam_p

        pp_new, _ = _cap_pp_and_deriv(p, p_p_n, max(0.0, deps_v_pc))
        pp_hat = pp_new + p.a_apex

        if failure_mode:
            R0 = q_tilde - p.M_c * p_hat
        else:
            Phi_s, _, _ = _phi_shear(p, p_val, q_val, k3_v, Th_sig_v)
            R0 = Phi_s - gamma_p_n - dgam_p
        R1 = (q_val * q_val) / alpha2 + p_hat * p_hat - pp_hat * pp_hat
        return R0, R1, dgam_p, deps_v_pc, pp_new

    def finalize_r4_sens(
        p_sol: float, q_sol: float, dgam_p: float, deps_v_pc: float, pp_new: float
    ):
        if dgam_p < -1.0e-10 or deps_v_pc < -1.0e-10:
            return False, p_sol, q_sol, 0.0, p_p_n, np.zeros((2, 4))
        if not failure_mode and (Theta_0 * q_sol) > p.M_c * (p_sol + p.a_apex) + 1.0e-10:
            return False, p_sol, q_sol, 0.0, p_p_n, np.zeros((2, 4))
        J_y = np.zeros((2, 2), dtype=float)
        J_tr = np.zeros((2, 4), dtype=float)
        hp = max(1.0e-8, 1.0e-8 * abs(p_sol))
        hq = max(1.0e-8, 1.0e-8 * max(1.0, abs(q_sol)))
        hx = 1.0e-8
        hge = max(1.0e-6, 1.0e-8 * Ge)
        r0p, r1p, _, _, _ = eval_residuals(p_sol + hp, q_sol, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        r0m, r1m, _, _, _ = eval_residuals(p_sol - hp, q_sol, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        J_y[0, 0] = (r0p - r0m) / (2.0 * hp)
        J_y[1, 0] = (r1p - r1m) / (2.0 * hp)

        r0p, r1p, _, _, _ = eval_residuals(p_sol, q_sol + hq, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        r0m, r1m, _, _, _ = eval_residuals(p_sol, q_sol - hq, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        J_y[0, 1] = (r0p - r0m) / (2.0 * hq)
        J_y[1, 1] = (r1p - r1m) / (2.0 * hq)

        r0p, r1p, _, _, _ = eval_residuals(p_sol, q_sol, p_tr + hp, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        r0m, r1m, _, _, _ = eval_residuals(p_sol, q_sol, p_tr - hp, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        J_tr[0, 0] = (r0p - r0m) / (2.0 * hp)
        J_tr[1, 0] = (r1p - r1m) / (2.0 * hp)

        r0p, r1p, _, _, _ = eval_residuals(p_sol, q_sol, p_tr, q_tr + hq, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        r0m, r1m, _, _, _ = eval_residuals(p_sol, q_sol, p_tr, q_tr - hq, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        J_tr[0, 1] = (r0p - r0m) / (2.0 * hq)
        J_tr[1, 1] = (r1p - r1m) / (2.0 * hq)

        r0p, r1p, _, _, _ = eval_residuals(
            p_sol, q_sol, p_tr, q_tr,
            Theta_0 + hx * dTheta_dx, k3_0 + hx * dk3_dx, Theta_sig_0 + hx * dTheta_sig_dx, k1_0 + hx * dk1_dx,
            Ke, Ge,
        )
        r0m, r1m, _, _, _ = eval_residuals(
            p_sol, q_sol, p_tr, q_tr,
            Theta_0 - hx * dTheta_dx, k3_0 - hx * dk3_dx, Theta_sig_0 - hx * dTheta_sig_dx, k1_0 - hx * dk1_dx,
            Ke, Ge,
        )
        J_tr[0, 2] = (r0p - r0m) / (2.0 * hx)
        J_tr[1, 2] = (r1p - r1m) / (2.0 * hx)

        r0p, r1p, _, _, _ = eval_residuals(p_sol, q_sol, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, kappa_KG * (Ge + hge), Ge + hge)
        r0m, r1m, _, _, _ = eval_residuals(p_sol, q_sol, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, kappa_KG * (Ge - hge), Ge - hge)
        J_tr[0, 3] = (r0p - r0m) / (2.0 * hge)
        J_tr[1, 3] = (r1p - r1m) / (2.0 * hge)

        sens = -np.linalg.solve(J_y, J_tr)
        return True, p_sol, q_sol, max(0.0, dgam_p), pp_new, sens

    for _ in range(0 if force_1d_fallback else 40):
        R0, R1, dgam_p, deps_v_pc, pp_new = eval_residuals(p_cur, q_cur, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        if max(abs(R0) / scale0, abs(R1) / scale1) < 1.0e-12:
            ok_f, p_f, q_f, dg_f, pp_f, sens_f = finalize_r4_sens(
                p_cur, q_cur, dgam_p, deps_v_pc, pp_new
            )
            if ok_f:
                return True, p_f, q_f, dg_f, pp_f, sens_f
            break

        hp = max(1.0e-7, 1.0e-7 * abs(p_cur))
        hq = max(1.0e-7, 1.0e-7 * max(1.0, abs(q_cur)))
        r0p, r1p, _, _, _ = eval_residuals(p_cur + hp, q_cur, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        r0m, r1m, _, _, _ = eval_residuals(p_cur - hp, q_cur, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        J00 = (r0p - r0m) / (2.0 * hp)
        J10 = (r1p - r1m) / (2.0 * hp)
        r0p, r1p, _, _, _ = eval_residuals(p_cur, q_cur + hq, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        r0m, r1m, _, _, _ = eval_residuals(p_cur, q_cur - hq, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge)
        J01 = (r0p - r0m) / (2.0 * hq)
        J11 = (r1p - r1m) / (2.0 * hq)
        det = J00 * J11 - J01 * J10
        if abs(det) < 1.0e-30:
            break
        dp = -(J11 * R0 - J01 * R1) / det
        dq = -(-J10 * R0 + J00 * R1) / det

        alpha_ls = 1.0
        for _ in range(12):
            p_next = p_cur + alpha_ls * dp
            q_next = max(0.0, q_cur + alpha_ls * dq)
            if (p_next + p.a_apex) > 0.99 * p.p_min and (
                failure_mode or (Theta_0 * q_next) < 1.00001 * p.M_c * max(p.p_min, p_next + p.a_apex)
            ):
                p_cur, q_cur = p_next, q_next
                break
            alpha_ls *= 0.5
        else:
            break

    if failure_mode:
        p_lo = p.p_min - p.a_apex
        p_hi = p_tr + Ke * max(0.0, p.sin_psi) * (c_max * q_tr / (3.0 * Ge))
        _, r1_lo, _, _, _ = eval_residuals(
            p_lo, (p.M_c / Theta_0) * (p_lo + p.a_apex), p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge
        )
        _, r1_hi, _, _, _ = eval_residuals(
            p_hi, (p.M_c / Theta_0) * (p_hi + p.a_apex), p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge
        )
        if r1_lo <= 0.0 and r1_hi >= 0.0:
            p_est = 0.5 * (p_lo + p_hi)
            for _ in range(50):
                q_est = (p.M_c / Theta_0) * (p_est + p.a_apex)
                R0, R1, dgam_p, deps_v_pc, pp_new = eval_residuals(
                    p_est, q_est, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge
                )
                res_norm = max(abs(R0) / scale0, abs(R1) / scale1)
                if res_norm < 1.0e-12 or (
                    abs(p_hi - p_lo) <= 1.0e-14 * max(1.0, abs(p_est)) and res_norm < 1.0e-9
                ):
                    return finalize_r4_sens(p_est, q_est, dgam_p, deps_v_pc, pp_new)
                if R1 > 0.0:
                    p_hi = p_est
                else:
                    p_lo = p_est
                p_est = 0.5 * (p_lo + p_hi)
    else:
        def solve_q_for_p(p_val: float):
            p_hat_v = max(p.p_min, p_val + p.a_apex)
            q_hi_v = min(q_tr, (p.M_c / Theta_0) * p_hat_v)
            q_lo_v = 0.0
            r0_lo, r1_lo, dg_lo, dv_lo, pp_lo = eval_residuals(
                p_val, q_lo_v, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge
            )
            r0_hi, r1_hi, dg_hi, dv_hi, pp_hi = eval_residuals(
                p_val, q_hi_v, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge
            )
            if r0_hi <= 0.0:
                return q_hi_v, r0_hi, r1_hi, dg_hi, dv_hi, pp_hi
            if r0_lo >= 0.0:
                return q_lo_v, r0_lo, r1_lo, dg_lo, dv_lo, pp_lo
            q_m = 0.5 * (q_lo_v + q_hi_v)
            for it_q in range(60):
                r0_m, r1_m, dg_m, dv_m, pp_m = eval_residuals(
                    p_val, q_m, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge
                )
                if abs(r0_m) / scale0 < 1.0e-14 or abs(q_hi_v - q_lo_v) <= 1.0e-14 * max(1.0, q_hi_v):
                    return q_m, r0_m, r1_m, dg_m, dv_m, pp_m
                if r0_m > 0.0:
                    q_hi_v, r0_hi = q_m, r0_m
                else:
                    q_lo_v, r0_lo = q_m, r0_m
                if (it_q % 2 == 0) and abs(r0_hi - r0_lo) > 1.0e-30:
                    q_sec = q_lo_v - r0_lo * (q_hi_v - q_lo_v) / (r0_hi - r0_lo)
                    q_m = (
                        q_sec
                        if (q_lo_v + 0.05 * (q_hi_v - q_lo_v) < q_sec < q_hi_v - 0.05 * (q_hi_v - q_lo_v))
                        else 0.5 * (q_lo_v + q_hi_v)
                    )
                else:
                    q_m = 0.5 * (q_lo_v + q_hi_v)
            r0_m, r1_m, dg_m, dv_m, pp_m = eval_residuals(
                p_val, q_m, p_tr, q_tr, Theta_0, k3_0, Theta_sig_0, k1_0, Ke, Ge
            )
            return q_m, r0_m, r1_m, dg_m, dv_m, pp_m

        p_lo = p.p_min - p.a_apex
        p_hi = p_tr + Ke * max(0.0, p.sin_psi) * (c_max * q_tr / (3.0 * Ge))
        _, _, r1_lo, _, _, _ = solve_q_for_p(p_lo)
        _, _, r1_hi, _, _, _ = solve_q_for_p(p_hi)
        if r1_lo <= 0.0 and r1_hi >= 0.0:
            p_est = 0.5 * (p_lo + p_hi)
            for it_p in range(60):
                q_est, R0, R1, dgam_p, deps_v_pc, pp_new = solve_q_for_p(p_est)
                res_norm = max(abs(R0) / scale0, abs(R1) / scale1)
                if res_norm < 1.0e-12 or (
                    abs(p_hi - p_lo) <= 1.0e-14 * max(1.0, abs(p_est)) and res_norm < 1.0e-9
                ):
                    return finalize_r4_sens(p_est, q_est, dgam_p, deps_v_pc, pp_new)
                if R1 > 0.0:
                    p_hi, r1_hi = p_est, R1
                else:
                    p_lo, r1_lo = p_est, R1
                if (it_p % 2 == 0) and abs(r1_hi - r1_lo) > 1.0e-30:
                    p_sec = p_lo - r1_lo * (p_hi - p_lo) / (r1_hi - r1_lo)
                    p_est = (
                        p_sec
                        if (p_lo + 0.05 * (p_hi - p_lo) < p_sec < p_hi - 0.05 * (p_hi - p_lo))
                        else 0.5 * (p_lo + p_hi)
                    )
                else:
                    p_est = 0.5 * (p_lo + p_hi)

    return False, p_cur, q_cur, 0.0, p_p_n, np.zeros((2, 4))


# --------------------------------------------------------------------------- #
#  Full 3D Return Map & 6x6 Consistent Algorithmic Tangent                    #
# --------------------------------------------------------------------------- #
def _solve_tension_corner(
    p: HSParams, p_cut: float, p_tr: float, q_tr: float, x: float,
    Ke: float, Ge: float, gamma_p_n: float, p_p_n: float, void_ratio: float,
):
    """Tension cutoff at and above the floored apex: p = p_cut, q continuous with the cone
    (WP-210 r4; at the floored apex p_cut = p_min - a since WP-285 G07).

    Mirrors LadrunoHSKernel.h solve_tension_corner. The shear-mechanism hardening is the
    PLAXIS measure dgam = c_gam(k1, sin psi_m(q)) (q_tr - q)/(3 Ge), as in regimes 1/2/4.
    Returns (ok, q, dgam, sens[2x4], mode, q_lim); ok is False when shear dilatancy alone lifts p
    above p_cut (tension inactive). mode (the kernel's mode_out, WP-285 G07 floor): 0 q = q_tr,
    1 shear root, 2 failure line at p_cut, 3 cap at p_cut; 2 and 3 are "fully detached". q_lim (the
    kernel's q_lim_out, WP-285 part 3): the min(q_fail, q_cap) the mode test compared q_tr with;
    mode 0 with q_lim == 0.0 (the stress-free c' = 0 apex point) is detached too.
    """
    Theta, dTheta_dx, k3, dk3_dx, Th_sig, dTh_sig_dx = lode_factors_and_derivs(p, x)
    k1, dk1_dx = k1_and_deriv(p, x)
    sens = np.zeros((2, 4))
    alpha2 = p.alpha_cap ** 2
    p_hat = max(p.p_min, p_cut + p.a_apex)
    q_fail = p.M_c * p_hat / Theta
    pp_hat = p_p_n + p.a_apex
    q_cap = math.sqrt(max(0.0, alpha2 * (pp_hat * pp_hat - p_hat * p_hat)))
    fail_binds = q_fail <= q_cap
    q_lim = min(q_fail, q_cap)
    i3G = 1.0 / (3.0 * Ge)

    def res(q):
        Phi, _, dPq = _phi_shear(p, p_cut, q, k3, Th_sig)
        sp, _, dsq = _rowe_dilatancy(p, p_cut, q, void_ratio, k3, Th_sig)
        cg, _, dcg_ds = gamma_factor(k1, dk1_dx, sp)
        e = (q_tr - q) * i3G
        return Phi - gamma_p_n - cg * e, dPq + cg * i3G - dcg_ds * dsq * e

    q_hi = min(q_tr, q_lim)
    R_hi, _ = res(q_hi)
    if R_hi <= 0.0:
        q = q_hi
        mode = 0 if q_tr <= q_lim else (2 if fail_binds else 3)
    else:
        lo, hi, q = 0.0, q_hi, q_hi
        for _ in range(100):
            R, Rq = res(q)
            if abs(R) < 1.0e-14 or (hi - lo) <= 1.0e-15 * max(1.0, hi):
                break
            if R > 0.0:
                hi = q
            else:
                lo = q
            qn = q - R / Rq if Rq > 0.0 else 0.5 * (lo + hi)
            q = qn if lo < qn < hi else 0.5 * (lo + hi)
        mode = 1

    if mode == 2:
        s_psim = 0.0 if (p.emax > 0.0 and void_ratio >= p.emax and p.sin_psi > 0.0) else p.sin_psi
    elif mode != 0:
        s_psim = _rowe_dilatancy(p, p_cut, q, void_ratio, k3, Th_sig)[0]
    else:
        s_psim = 0.0
    cg, dcg_dx, dcg_ds = gamma_factor(k1, dk1_dx, s_psim)
    dgam = 0.0 if mode == 0 else cg * (q_tr - q) * i3G
    if (p_cut - p_tr) / Ke - s_psim * dgam < 0.0:
        return False, 0.0, 0.0, sens, -1, q_lim

    if mode == 0:
        sens[1, 1] = 1.0
    elif mode == 1:
        _, _, dPq, dPx = _phi_shear(p, p_cut, q, k3, Th_sig, dk3_dx, dTh_sig_dx, return_dx=True)
        _, _, dsq, dsx = _rowe_dilatancy(p, p_cut, q, void_ratio, k3, Th_sig, dk3_dx, dTh_sig_dx, return_dx=True)
        e = (q_tr - q) * i3G
        Rq = dPq + cg * i3G - dcg_ds * dsq * e
        sens[1, 1] = (cg * i3G) / Rq
        sens[1, 2] = -(dPx - (dcg_dx + dcg_ds * dsx) * e) / Rq
        sens[1, 3] = -(cg * e / Ge) / Rq
    elif mode == 2:
        sens[1, 2] = -q / Theta * dTheta_dx
    return True, q, dgam, sens, mode, q_lim


def return_map_3d(
    p: HSParams, st_n: HSState, eps_new: np.ndarray, tension_floor: bool = True
) -> Tuple[HSState, np.ndarray, str]:
    """Perform the 4-surface Hardening Soil + HSsmall return map for strain eps_new.

    tension_floor (WP-285 G07 floor, mirrors HSReturnHooks::tension_floor): True, the kernel's
    default, adds 1e-3 C_e to the tangent at a fully detached tension return (tension corner mode
    2 or 3, and since WP-285 part 3 mode 0 with q_lim == 0.0, the stress-free c' = 0 apex point);
    False gives the consistent tangent there (the FD reference). Tangent only.

    Returns:
      (st_new, C_alg_6x6, regime_label)
    where regime_label is one of:
      'elastic', 'shear', 'failure', 'cap', 'shear_cap', 'failure_cap', 'tension'
    """
    st_new = st_n.copy()
    st_new.eps = np.array(eps_new, dtype=float).copy()
    deps = st_new.eps - st_n.eps
    deps_v = deps[0] + deps[1] + deps[2]

    # Void ratio update (compression-positive: deps_v > 0 decreases void ratio):
    st_new.void_ratio = st_n.void_ratio - (1.0 + st_n.void_ratio) * deps_v

    # Committed reference stress scale s_n using exact Lode minor principal stress factor k3_n:
    if float(np.dot(st_n.sig, st_n.sig)) <= 1.0e-24:
        s_n, _, _ = _stiffness_scale_and_derivs(p, 0.0, 0.0)
    else:
        p_n, q_n, x_n, _, _, _ = invariants_and_lode_grad(p, st_n.sig)
        _, _, k3_n, _, _, _ = lode_factors_and_derivs(p, x_n)
        s_n, _, _ = _stiffness_scale_and_derivs(p, p_n, q_n, k3_n)

    Ge, e_dev_new, H_new, gam_max_new, virgin_new, C_e_alg, dGe_deps = _hssmall_predictor(
        p, st_n, st_new.eps, s_n
    )
    Ke = (p.Kur_ref / p.Gur_ref) * Ge
    st_new.e_dev = e_dev_new
    st_new.H_hist = H_new
    st_new.gamma_hist_max = gam_max_new
    st_new.is_virgin = virgin_new

    deps_dev_sig = np.array(
        [
            deps[0] - deps_v / 3.0,
            deps[1] - deps_v / 3.0,
            deps[2] - deps_v / 3.0,
            0.5 * deps[3],
            0.5 * deps[4],
            0.5 * deps[5],
        ],
        dtype=float,
    )
    sig_tr = st_n.sig + Ke * deps_v * _I6_M + 2.0 * Ge * deps_dev_sig
    p_tr, q_tr, x_tr, Theta, dq_dsig_tr, _, dx_dsig_tr = invariants_and_lode_grad(
        p, sig_tr, return_dx=True
    )
    _, _, k3_tr, _, Th_sig_tr, _ = lode_factors_and_derivs(p, x_tr)

    # 1. Tension cutoff on the MEAN stress (Surface 4, p >= p_cut = max(p_min - a, -sigma_t)),
    #    mirrors the kernel: every p_tr <= p_cut trial goes through _solve_tension_corner, p = p_cut
    #    with q continuous with the cone at p_hat = max(p_min, p_cut + a), only while lambda_t >= 0
    #    (WP-210 r4 above the apex; WP-285 G07 at the floored apex p_cut = p_min - a too, where the
    #    pre-WP-285 kernel collapsed to p_cut I with a 1e-3 C_e tangent and no lambda_t test).
    #    In the corner's modes 2 and 3 (q pinned as well as p: fully detached) the tangent gets
    #    + 1e-3 C_e at the end (WP-285 G07 floor, owner decision; tangent only). WP-285 part 3 (owner
    #    decision 2026-12-10, "floor mode 0 only where q_lim = 0, the stress-free c' = 0 point"): so
    #    does mode 0 when the solver's q_lim is exactly 0.0 (the cap collapsed to the apex at p_cut).
    #    NOTE: this mirror's invariants return q = 0 below 1e-12 (the kernel does not), so here that
    #    mode-0 case covers q_tr < 1e-12, where the kernel is mode 3 (also floored).
    p_apex = p.p_min - p.a_apex
    p_cut = max(p_apex, -p.sigma_t)
    regime = "elastic"
    p_new, q_new = p_tr, q_tr
    sens = np.array([[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0]], dtype=float)
    solved = False
    detached = False
    if p_tr <= p_cut:
        okt, q_t, dgam_t, sens_t, mode_t, q_lim_t = _solve_tension_corner(
            p, p_cut, p_tr, q_tr, x_tr, Ke, Ge, st_n.gamma_p, st_n.p_p, st_n.void_ratio
        )
        if okt:
            p_new, q_new = p_cut, q_t
            st_new.gamma_p = st_n.gamma_p + dgam_t
            sens = sens_t
            regime = "tension"
            solved = True
            detached = mode_t in (2, 3) or (mode_t == 0 and q_lim_t == 0.0)

    # 2. Evaluate trial yield functions at (p_tr, q_tr, x_tr):
    q_tilde_tr = Theta * q_tr
    p_hat_tr = p_tr + p.a_apex
    f_fail_tr = q_tilde_tr - p.M_c * p_hat_tr
    if f_fail_tr < 0.0:
        Phi_s_tr, _, _ = _phi_shear(p, p_tr, q_tr, k3_tr, Th_sig_tr)
        f_shear_tr = Phi_s_tr - st_n.gamma_p
    else:
        f_shear_tr = 1.0

    pp_hat_n = st_n.p_p + p.a_apex
    f_cap_tr = (q_tr * q_tr) / (p.alpha_cap ** 2) + p_hat_tr * p_hat_tr - pp_hat_n * pp_hat_n

    # Nil-step shortcut, mirrors the kernel: off in the strength-reduction mode (WP-282 G06,
    # p.zero_step_return), where a committed stress outside the reduced surfaces is returned at deps = 0.
    if (not solved) and ((float(np.dot(deps, deps)) <= 1.0e-30 and not p.zero_step_return) or (
        f_shear_tr <= 1.0e-12 and f_fail_tr <= 1.0e-12 and f_cap_tr <= 1.0e-10
    )):
        st_new.sig = sig_tr
        return st_new, C_e_alg, "elastic"

    # 3. Koiter Active-Set Selection & Return Map in (p, q):

    # Try single-surface Shear (Regime 1) or Failure (Regime 2) first if shear is violated:
    # Note: e_max dilatancy cutoff is gated on st_n.void_ratio for C^1 Newton-Raphson smoothness.
    if (not solved) and (f_shear_tr > 1.0e-12 or f_fail_tr > 1.0e-12):
        ok1, p1, q1, dgam1, sens1 = _solve_regime1_shear(
            p, p_tr, q_tr, x_tr, Ke, Ge, st_n.gamma_p, st_n.void_ratio
        )
        if ok1:
            fc1 = (q1 ** 2) / (p.alpha_cap ** 2) + (p1 + p.a_apex) ** 2 - pp_hat_n ** 2
            if fc1 <= 1.0e-8:
                p_new, q_new, st_new.gamma_p, sens = p1, q1, st_n.gamma_p + dgam1, sens1
                regime = "shear"
                solved = True
        if not solved:
            ok2, p2, q2, dgam2, sens2 = _solve_regime2_failure(
                p, p_tr, q_tr, x_tr, Ke, Ge, st_n.void_ratio
            )
            if ok2:
                fc2 = (q2 ** 2) / (p.alpha_cap ** 2) + (p2 + p.a_apex) ** 2 - pp_hat_n ** 2
                if fc2 <= 1.0e-8:
                    p_new, q_new, st_new.gamma_p, sens = p2, q2, st_n.gamma_p + dgam2, sens2
                    regime = "failure"
                    solved = True

    # Try single-surface Cap (Regime 3) if not yet solved and cap is violated:
    if (not solved) and f_cap_tr > 1.0e-10:
        ok3, p3, q3, pp3, _, sens3 = _solve_regime3_cap(
            p, p_tr, q_tr, x_tr, Ke, Ge, st_n.p_p
        )
        if ok3:
            q_tilde3 = Theta * q3
            ff3 = q_tilde3 - p.M_c * (p3 + p.a_apex)
            fs3 = (_phi_shear(p, p3, q3, k3_tr, Th_sig_tr)[0] - st_n.gamma_p) if ff3 < 0.0 else 1.0
            if fs3 <= 1.0e-13 and ff3 <= 1.0e-13:
                p_new, q_new, st_new.p_p, sens = p3, q3, pp3, sens3
                regime = "cap"
                solved = True

    # Otherwise, solve Regime 4 (Simultaneous Shear + Cap Corner):
    if not solved:
        ok4, p4, q4, dgam4, pp4, sens4 = _solve_regime4_corner(
            p, p_tr, q_tr, x_tr, Ke, Ge, st_n.gamma_p, st_n.p_p, st_n.void_ratio, failure_mode=False
        )
        if ok4:
            p_new, q_new, st_new.gamma_p, st_new.p_p, sens = (
                p4,
                q4,
                st_n.gamma_p + dgam4,
                pp4,
                sens4,
            )
            regime = "shear_cap"
            solved = True
        else:
            ok4f, p4f, q4f, dgam4f, pp4f, sens4f = _solve_regime4_corner(
                p, p_tr, q_tr, x_tr, Ke, Ge, st_n.gamma_p, st_n.p_p, st_n.void_ratio, failure_mode=True
            )
            if ok4f:
                p_new, q_new, st_new.gamma_p, st_new.p_p, sens = (
                    p4f,
                    q4f,
                    st_n.gamma_p + dgam4f,
                    pp4f,
                    sens4f,
                )
                regime = "failure_cap"
                solved = True

    if not solved:
        return st_new, C_e_alg, "refused"

    # 4. Reconstruct 3D stress tensor & 6x6 Consistent Algorithmic Tangent:
    s_tr = sig_tr - p_tr * _I6_M
    if q_tr > 1.0e-12:
        scale_q = q_new / q_tr
        st_new.sig = p_new * _I6_M + scale_q * s_tr

        dp_tr_dsig = _I6_M / 3.0
        grad_p = (
            sens[0, 0] * dp_tr_dsig
            + sens[0, 1] * dq_dsig_tr
            + sens[0, 2] * dx_dsig_tr
        )
        grad_q = (
            sens[1, 0] * dp_tr_dsig
            + sens[1, 1] * dq_dsig_tr
            + sens[1, 2] * dx_dsig_tr
        )
        I_dev_stress = np.eye(6, dtype=float) - np.outer(_I6_M, _I6_M) / 3.0
        n_s = s_tr / q_tr
        dsig_dsig_tr = (
            np.outer(_I6_M, grad_p)
            + np.outer(n_s, grad_q)
            + scale_q * (I_dev_stress - np.outer(n_s, dq_dsig_tr))
        )
        C_alg = (
            dsig_dsig_tr @ C_e_alg
            + sens[0, 3] * np.outer(_I6_M, dGe_deps)
            + sens[1, 3] * np.outer(n_s, dGe_deps)
        )
    else:
        # Isotropic trial state: radial scale -> dq/dq_tr = sens[1, 1] (keeps shear stiffness).
        scale_q = max(0.0, min(1.0, float(sens[1, 1])))
        st_new.sig = p_new * _I6_M + scale_q * s_tr
        # WP-285 (G15, issue 1201), tangent only: at a gamma_p-virgin state (committed gamma_p
        # <= 1e-12) any q > 0 activates shear (Phi_s(p, q, 0) = q-proportional), so the one-sided
        # limit q_tr -> 0+ is the shear+cap return at s_psim = 0: 1/r_sc = 1/r_cap + A,
        # A = 3 Ge c_hyp0 Theta_sig / (s c_gam), c_hyp0 = max(0, 2/Ei - 2/Eur), c_gam = 3 k1,
        # s at (p_new, q = 0), Theta_sig and k1 at the trial Lode angle (x = +1 at q = 0).
        scale_t = scale_q
        if regime == "cap" and st_n.gamma_p <= 1.0e-12:
            s_v, _, _ = _stiffness_scale_and_derivs(p, p_new, 0.0)
            k1_v, dk1_v = k1_and_deriv(p, x_tr)
            c_gam, _, _ = gamma_factor(k1_v, dk1_v, 0.0)
            c_hyp0 = max(0.0, 2.0 / p.Ei_ref - 2.0 / p.Eur_ref)
            a_sh = 3.0 * Ge * c_hyp0 * Th_sig_tr / (s_v * c_gam)
            r_cap = float(sens[1, 1])
            scale_t = max(0.0, min(1.0, r_cap / (1.0 + a_sh * r_cap)))
        dp_tr_dsig = _I6_M / 3.0
        grad_p = sens[0, 0] * dp_tr_dsig
        I_dev_stress = np.eye(6, dtype=float) - np.outer(_I6_M, _I6_M) / 3.0
        dsig_dsig_tr = np.outer(_I6_M, grad_p) + scale_t * I_dev_stress
        C_alg = dsig_dsig_tr @ C_e_alg + sens[0, 3] * np.outer(_I6_M, dGe_deps)

    if detached and tension_floor:   # WP-285 G07 floor (kernel: after both reconstruction branches)
        C_alg = C_alg + 1.0e-3 * C_e_alg

    return st_new, C_alg, regime

