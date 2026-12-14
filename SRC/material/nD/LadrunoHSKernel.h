/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
** ****************************************************************** */

// LADRUNO-HEADER-START
// ==========================================================================
//
//   ▄█          ▄████████ ████████▄     ▄████████ ███    █▄  ███▄▄▄▄    ▄██████▄
//  ███         ███    ███ ███   ▀███   ███    ███ ███    ███ ███▀▀▀██▄ ███    ███
//  ███         ███    ███ ███    ███   ███    ███ ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███  ▄███▄▄▄▄██▀ ███    ███ ███   ███ ███    ███
//  ███       ▀███████████ ███    ███ ▀▀███▀▀▀▀▀   ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███ ▀███████████ ███    ███ ███   ███ ███    ███
//  ███▌    ▄   ███    ███ ███   ▄███   ███    ███ ███    ███ ███   ███ ███    ███
//  █████▄▄██   ███    █▀  ████████▀    ███    ███ ████████▀   ▀█   █▀   ▀██████▀
//  ▀                                   ███    ███
//
//  Ladruno — a research fork of OpenSees
//  Created by:  Nicolas Mora Bowen  ·  Patricio Palacios  ·  José Abell  ·  Guppi
//
// Header auto-stamped by Ladruno_scripts/stamp_headers.py (art: banner_ASCII.txt).
// Do not hand-edit between the markers; edit the script/art and re-run instead.
// ==========================================================================
// LADRUNO-HEADER-END

// Ladruno: LadrunoHSKernel.h -- OpenSees-free C++17 constitutive kernel for the
// Hardening Soil (HS, Schanz, Vermeer & Bonnier 1999) and Hardening Soil with
// Small-Strain Stiffness (HSsmall, Benz 2007) models with selectable Lode-angle
// cross-section (-lodeShape mc vs -lodeShape mn, Panteghini & Lagioia 2014).
//
// Sign convention inside the kernel (`return_map_3d_comp`):
//   Compression-positive soil mechanics:
//     p = (sig11 + sig22 + sig33) / 3 > 0 in compression,
//     eps_v = eps11 + eps22 + eps33 > 0 in compression.
//   Voigt ordering (order 6):
//     sig = [sig11, sig22, sig33, tau12, tau23, tau31]
//     eps = [eps11, eps22, eps33, gam12, gam23, gam31]  (engineering shear)
//   OpenSees continuum wrapper (`return_map_3d_opensees`) flips stress & strain
//   signs on entry/exit (`sig_ops = -sig_comp`, `eps_ops = -eps_comp`), while
//   the 6x6 tangent `d(sig_ops)/d(eps_ops) == d(sig_comp)/d(eps_comp)` is
//   invariant under simultaneous sign flip.
//
// See Ladruno_implementation/210_ladruno_hs_plan.md.
// Written: N. Mora-Bowen (Ladruno), 2026.

#ifndef LadrunoHSKernel_h
#define LadrunoHSKernel_h

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

#include "LadrunoDual.h"

namespace LadrunoHSKernel {

static constexpr double kPi = 3.141592653589793238462643383279502884;

// ---------------------------------------------------------------------------
//  Scalar-generic helpers (WP-268). The regime residuals and the functions they
//  call are templated on the scalar T (double or ladruno_dual::Dual<N>). The
//  double instantiation must be bit-identical to the pre-WP-268 code, so:
//    * hs_max / hs_min reproduce std::max / std::min EXACTLY (std::max(a, b) is
//      (a < b) ? b : a, std::min(a, b) is (b < a) ? b : a) and, for a Dual, pick
//      the active branch by value;
//    * math calls are unqualified (pow, exp, fabs): ::pow for double (the same
//      function std::pow(double, double) calls), ladruno_dual::pow by ADL;
//    * inputs are taken in a non-deduced context (hs_nd<T>::type), so T comes from
//      the output references and double arguments convert to T.
// ---------------------------------------------------------------------------
template <class T> struct hs_nd { typedef T type; };

inline double hs_max(double a, double b) { return std::max(a, b); }
inline double hs_min(double a, double b) { return std::min(a, b); }
template <class T> inline T hs_max(const T& a, const T& b) { return (a < b) ? b : a; }
template <class T> inline T hs_max(double a, const T& b) { return (a < b) ? b : T(a); }
template <class T> inline T hs_max(const T& a, double b) { return (a < b) ? T(b) : a; }
template <class T> inline T hs_min(const T& a, const T& b) { return (b < a) ? b : a; }
template <class T> inline T hs_min(double a, const T& b) { return (b < a) ? b : T(a); }
template <class T> inline T hs_min(const T& a, double b) { return (b < a) ? T(b) : a; }

enum LodeShape : int {
  LODE_MC = 0,  // Mohr-Coulomb (Schanz et al. 1999 / PLAXIS HS / FLAC PH)
  LODE_MN = 1   // Matsuoka-Nakai (Panteghini & Lagioia 2014 / numgeo)
};

enum StiffStress : int {
  STIFF_SIGMA3 = 0,  // minor principal stress sigma'_3 (PLAXIS HS default)
  STIFF_MEAN_P = 1   // mean effective stress p' (GHS / isotropic variant)
};

enum CornerSens : int {
  CORNER_SENS_FD   = 0,  // central difference of eval_regime4_residuals (shipped default)
  CORNER_SENS_DUAL = 1   // Dual<6> IFT pass on the converged residual (WP-268)
};

// Overconsolidated initial state (WP-282 G03, `-ocrPath k0nc|radial|auto`). The kernel function
// initialize_state_with_history() takes K0NC, RADIAL or AUTO_ISO; OCR_PATH_AUTO_ISO is the parser's
// resolution of `auto` for an isotropic -sig0/-sig03: at the start it is the pre-WP-282 arithmetic
// (the memory-free primitive with OCR and POP, review finding 3), at the stage 0 -> 1 flip K0NC
// (ocr_path_for_route). `auto` on any other deck resolves to K0NC.
enum OcrPath : int {
  OCR_PATH_K0NC     = 0,  // PLAXIS (MMM 2015 Eqs 2.41-2.46): sigma_p on the K0nc line
  OCR_PATH_RADIAL   = 1,  // FLAC3D-like: p_p = lam p_eq(current), no shear memory
  OCR_PATH_AUTO_ISO = 2   // isotropic -sig0/-sig03 start: max(OCR p_eq, p_eq + POP); k0nc at the flip
};

enum ActiveRegime : int {
  REGIME_REFUSED     = -1,
  REGIME_ELASTIC     = 0,
  REGIME_SHEAR       = 1,
  REGIME_FAILURE     = 2,
  REGIME_CAP         = 3,
  REGIME_SHEAR_CAP   = 4,
  REGIME_FAILURE_CAP = 5,
  REGIME_TENSION     = 6
};

struct HSParams {
  // Primary user parameters:
  double E50_ref  = 30000.0;
  double Eoed_ref = 30000.0;
  double Eur_ref  = 90000.0;
  double m        = 0.50;
  double c        = 0.0;
  double phi_deg  = 35.0;
  double psi_deg  = 5.0;
  double nu_ur    = 0.20;
  double p_ref    = 100.0;
  double Rf       = 0.90;
  double K0nc     = -1.0;     // <= 0 -> auto Jaky (1 - sin(phi))
  // Ladruno WP-282 G06: the user's -K0nc (> 0), or <= 0 = auto Jaky that follows phi; read only
  // by the material's update path (it resets K0nc to this before finalize), never by finalize().
  double user_K0nc = -1.0;
  double sigma_t  = 0.0;
  double OCR      = 1.0;
  double pop      = 0.0;
  // WP-282 (G03): how OCR/POP build the initial p_p and gamma_p (OcrPath). A parse-time
  // constant: no setParameter id changes it.
  int    ocr_path = OCR_PATH_K0NC;
  // WP-282 review (finding 1): `-vertical 2|3`, the vertical axis as a kernel stress index (1 y,
  // 2 z; 0 = not given, sigma_v = sigma_1). A parse-time constant read only by the material,
  // which hands sigma_v = sig[vertical_axis] to initialize_state_with_history (the K0nc branch);
  // no kernel function reads it.
  int    vertical_axis = 0;
  // The OC threshold of every initial-state route (applyStageTransition's test before G03).
  bool overconsolidated() const { return OCR > 1.0 + 1.0e-12 || pop > 1.0e-12; }
  double e0       = 0.50;
  double emax     = -1.0;     // <= 0 -> dilatancy cutoff disabled

  // Optional Benz (2007) HSsmall parameters:
  bool   use_small_strain = false;
  double G0_ref           = 0.0;
  double gamma_07         = 1.0e-4;

  // Formulation switches:
  int    lode_shape   = LODE_MC;
  int    stiff_stress = STIFF_SIGMA3;
  // Corner-regime (4/5) sensitivity matrix (WP-268): CORNER_SENS_FD = the shipped
  // central difference of eval_regime4_residuals (h = 1e-8); CORNER_SENS_DUAL = one
  // Dual<6> pass on the converged residual (implicit-function theorem, exact). Only the
  // tangent changes; the stress path is the same either way.
  int    corner_sens  = 0;
  // WP-282 G06: strength-reduction mode only. A zero strain increment still returns a committed
  // stress that violates the (reduced) surfaces. false = the shipped nil-step shortcut.
  bool   zero_step_return = false;
  // Ladruno WP-285 (G14): -substep <tol>, tol = 10^-substep_exp. 0 = off (the default map, one
  // return_map_3d_comp per call); k in 1..12 = modified-Euler substepping of the stiffness scale s
  // with local error control (return_map_3d_comp_substep). A parse-time constant (slot-30 bits 5-8
  // of the wire); nothing is derived from it.
  int    substep_exp = 0;

  // Cap parameters (<= 0 -> closed-form auto-calibration from Eoed_ref & K0nc):
  double alpha_cap      = -1.0;
  double beta_cap       = -1.0;
  double user_alpha_cap = -1.0;
  double user_beta_cap  = -1.0;
  double p_min_ratio    = 1.0e-3;

  // Derived constants populated by finalize():
  double phi        = 0.0;
  double psi        = 0.0;
  double sin_phi    = 0.0;
  double cos_phi    = 1.0;
  double sin_psi    = 0.0;
  double sin_phicv  = 0.0;
  double a_apex     = 0.0;
  double p_hat_ref  = 100.0;
  double p_min      = 0.1;
  double M_c        = 1.0;
  double delta_lode = 1.0;
  double gamma_mn   = 0.0;
  double c0_mn      = 1.0;
  double gamma_mc   = 1.0 - 1.0e-7;
  double th_max_mc  = 0.0;
  double Ei_ref     = 60000.0;
  double Gur_ref    = 37500.0;
  double Kur_ref    = 50000.0;

  // Cap auto-calibration diagnostics, rebuilt by every finalize() (not serialized:
  // derived from the parameters). Bit set => the closed form hit a guard and the
  // auto-calibrated cap does NOT reproduce (Eoed_ref, K0nc) exactly.
  enum CalibFlag : int {
    CALIB_ALPHA_CLAMPED = 1,  // alpha_cap clipped to [0.2, 5]
    CALIB_AV_FLOORED    = 2,  // volumetric cap plastic rate floored (Eoed_ref too stiff for Eur/E50)
    CALIB_AQ_FLOORED    = 4,  // deviatoric cap plastic rate floored
    CALIB_K0_AT_LIMIT   = 8   // K0nc path at/beyond the hyperbolic shear asymptote (K0nc too low)
  };
  int calib_flags = 0;

  // Mobilised friction ratio q/qa along the K0nc path (>= 0.99 means the K0nc state is
  // at the shear asymptote, i.e. K0nc is too low for phi and Rf):
  double r_k0_raw() const {
    double kf = 2.0 * sin_phi / (1.0 - sin_phi);
    return Rf * (1.0 - K0nc) / (K0nc * kf);
  }

  // Mobilised dilatancy, PLAXIS HS flow rule (Material Models Manual, HS "flow rule"):
  //   sin(phi_m) <  3/4 sin(phi)            -> psi_m = 0
  //   sin(phi_m) >= 3/4 sin(phi), psi > 0   -> sin(psi_m) = max(Rowe, 0)
  //   psi = 0                               -> psi_m = 0
  // Rowe's contractant branch (sin psi_m < 0) is NOT used: plastic compaction is the
  // cap's job, and a contractant shear flow parallel to the cap normal makes the
  // two-surface corner (regime 4) kinematically degenerate (0.5 + k*s_psim -> 0).
  // Returns sin(psi_m); dRowe_out (if given) is d sin(psi_m) / d sin(phi_m) (0 where clipped).
  //
  // Made C0 (WP-210 round 4): PLAXIS jumps from 0 to Rowe(3/4 sin phi) at the threshold whenever
  // sin(phi_cv) < 3/4 sin(phi). With d(gamma^p) = c_gam(sin psi_m) d(eps_q^p) (gamma_factor) that
  // jump leaves the shear return without a root, and it stalls Newton for psi = phi. Rowe is
  // ramped in linearly over the first kPsiRampFrac * sin(phi) above the threshold; outside that
  // band this is the PLAXIS rule.
  static constexpr double kPsiRampFrac = 0.05;
  template <class T>
  T mobilised_sin_psi(const T& s_phim, T* dRowe_out = nullptr) const {
    if (dRowe_out) *dRowe_out = T(0.0);
    double s_t = 0.75 * sin_phi;
    if (sin_psi <= 0.0 || s_phim < s_t) return T(0.0);
    T den  = 1.0 - s_phim * sin_phicv;
    T rowe = (s_phim - sin_phicv) / den;
    if (rowe <= 0.0) return T(0.0);
    T drowe = (1.0 - sin_phicv * sin_phicv) / (den * den);
    double delta = kPsiRampFrac * sin_phi;
    if (s_phim < s_t + delta) {
      T r = (s_phim - s_t) / delta;
      if (dRowe_out) *dRowe_out = drowe * r + rowe / delta;
      return rowe * r;
    }
    if (dRowe_out) *dRowe_out = drowe;
    return rowe;
  }

  bool finalize() {
    calib_flags = 0;
    if (E50_ref <= 0.0 || Eoed_ref <= 0.0 || Eur_ref <= 0.0) return false;
    if (Eur_ref < E50_ref) return false;
    if (m < 0.0 || m > 1.0) return false;
    if (phi_deg <= 0.0 || phi_deg >= 89.0) return false;
    if (psi_deg < 0.0 || psi_deg > phi_deg + 1.0e-12) return false;
    if (nu_ur <= -0.99 || nu_ur >= 0.499) return false;
    if (p_ref <= 0.0 || Rf <= 0.0 || Rf >= 1.0) return false;
    // Ladruno WP-282 (G22): c < 0 puts the apex a = c cot(phi) on the compressive side; PLAXIS
    // asks c >= 0. Written !(c >= 0) so NaN is refused too.
    if (!(c >= 0.0)) return false;
    if (use_small_strain && (G0_ref <= 0.0 || gamma_07 <= 0.0)) return false;
    if (substep_exp < 0 || substep_exp > 12) return false;   // Ladruno WP-285 (G14)

    phi     = phi_deg * (kPi / 180.0);
    psi     = psi_deg * (kPi / 180.0);
    sin_phi = std::sin(phi);
    cos_phi = std::cos(phi);
    sin_psi = std::sin(psi);

    // Rowe (1962) critical-state friction ratio sin(phi_cv):
    double num_cv = sin_phi - sin_psi;
    double den_cv = 1.0 - sin_phi * sin_psi;
    sin_phicv = std::max(0.0, num_cv / std::max(1.0e-12, den_cv));

    // Apex shift a = c * cot(phi'):
    a_apex    = (sin_phi > 1.0e-12) ? (c * cos_phi / sin_phi) : 0.0;
    p_hat_ref = p_ref + a_apex;
    p_min     = std::max(1.0e-6, p_min_ratio * p_ref);

    if (K0nc <= 0.0) {
      K0nc = std::max(0.15, 1.0 - sin_phi);
    }

    // Triaxial compression slope M_c and extension ratio delta:
    M_c        = 6.0 * sin_phi / (3.0 - sin_phi);
    delta_lode = (3.0 + sin_phi) / (3.0 - sin_phi);

    // Panteghini & Lagioia (2014) Eq. (18) Matsuoka-Nakai constants:
    // m_MN = (9 - sin^2(phi)) / (1 - sin^2(phi)) => m_MN - 3 = 2*(3 + sin^2(phi)) / (1 - sin^2(phi)).
    double s2   = sin_phi * sin_phi;
    double d_mn = 3.0 + s2;
    gamma_mn    = (9.0 - s2) * sin_phi / (d_mn * std::sqrt(d_mn));
    gamma_mn    = std::max(0.0, std::min(1.0 - 1.0e-14, gamma_mn));
    c0_mn       = std::cos(std::acos(-gamma_mn) / 3.0);

    // Endpoint-exact C^inf Mohr-Coulomb smoothing constants:
    gamma_mc  = 1.0 - 1.0e-7;
    th_max_mc = std::asin(gamma_mc) / 3.0;

    // Elastic and hyperbolic reference moduli (Schanz, Vermeer & Bonnier 1999):
    Ei_ref  = 2.0 * E50_ref / (2.0 - Rf);
    if (Eur_ref < 1.001 * Ei_ref) return false;
    Gur_ref = Eur_ref / (2.0 * (1.0 + nu_ur));
    Kur_ref = Eur_ref / (3.0 * (1.0 - 2.0 * nu_ur));

    if (K0nc >= 1.0) return false;  // eta_K0 = 0: the cap aspect ratio is undefined
    if (r_k0_raw() >= 0.99) calib_flags |= CALIB_K0_AT_LIMIT;

    if (user_alpha_cap > 0.0) alpha_cap = user_alpha_cap;
    if (user_beta_cap > 0.0)  beta_cap  = user_beta_cap;
    if (alpha_cap <= 0.0 || beta_cap <= 0.0) {
      // Fail closed: the closed form needs a K0nc path strictly inside the shear cone.
      if (calib_flags & CALIB_K0_AT_LIMIT) return false;
      calibrate_cap_closed_form();
    }
    return true;
  }

  void calibrate_cap_closed_form() {
    // 1D virgin oedometer path: sig_1 + a = p_hat_ref, sig_3 + a = K0nc * p_hat_ref
    double eta_k0 = 3.0 * (1.0 - K0nc) / (1.0 + 2.0 * K0nc);
    double s_k0   = (stiff_stress == STIFF_SIGMA3)
                        ? std::pow(K0nc, m)
                        : std::pow((1.0 + 2.0 * K0nc) / 3.0, m);

    double r_k0 = std::min(0.99, r_k0_raw());

    // Mobilised dilatancy on the K0nc line (same PLAXIS rule as rowe_dilatancy()):
    double s_phim_k0 = (1.0 - K0nc) / (1.0 + K0nc);
    double s_psim_k0 = mobilised_sin_psi(s_phim_k0);

    // Elastic strain rates per unit d(sig_1):
    double deps_v_e_d1 = (1.0 + 2.0 * K0nc) / (3.0 * Kur_ref * s_k0);
    double deps_q_e_d1 = (1.0 - K0nc) / (3.0 * Gur_ref * s_k0);

    // Shear-cone plastic multiplier rate d(gamma^p) / d(sig_1) along proportional K0nc path:
    double c_hyp = 2.0 / (Ei_ref * (1.0 - r_k0)) - 2.0 / Eur_ref;
    double dgam_p_d1 = std::max(0.0, (1.0 - m) * c_hyp * (1.0 - K0nc) / s_k0);

    // PLAXIS gamma^p on the (TXC-like, k1 = 2/3) K0nc path: d(eps_q^p) = dgam (1 - sin psi_m / 3) / 2.
    double deps_q_ps_d1 = 0.5 * (1.0 - s_psim_k0 / 3.0) * dgam_p_d1;
    double deps_v_ps_d1 = -s_psim_k0 * dgam_p_d1;

    // Total 1D oedometric strain rate per unit d(sig_1) is 1 / Eoed_ref:
    double deps1_d1     = 1.0 / Eoed_ref;
    double deps_v_pc_d1 = deps1_d1 - deps_v_e_d1 - deps_v_ps_d1;
    double deps_q_pc_d1 = (2.0 / 3.0) * deps1_d1 - deps_q_e_d1 - deps_q_ps_d1;

    double floor_rate = 1.0e-3 / Eoed_ref;
    if (deps_v_pc_d1 < floor_rate) calib_flags |= CALIB_AV_FLOORED;
    if (deps_q_pc_d1 < floor_rate) calib_flags |= CALIB_AQ_FLOORED;
    double Av_eff = std::max(deps_v_pc_d1, floor_rate);
    double Aq_eff = std::max(deps_q_pc_d1, floor_rate);

    if (alpha_cap <= 0.0) {
      double a_raw = std::sqrt(eta_k0 * Av_eff / Aq_eff);
      alpha_cap = std::max(0.20, std::min(5.0, a_raw));
      if (alpha_cap != a_raw) calib_flags |= CALIB_ALPHA_CLAMPED;
    }

    if (beta_cap <= 0.0) {
      double f_k0 = std::sqrt(1.0 + (eta_k0 / alpha_cap) * (eta_k0 / alpha_cap));
      double kpp  = ((1.0 + 2.0 * K0nc) / 3.0) * f_k0;
      beta_cap    = Av_eff * std::pow(kpp, m - 1.0);
    }
  }
};

struct HSState {
  double sig[6]         = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  double eps[6]         = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  double gamma_p        = 0.0;
  double p_p            = 100.0;
  double void_ratio     = 0.50;
  double e_dev[3][3]    = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
  double H_hist[3][3]   = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
  bool   is_virgin      = true;
  double gamma_hist_max = 0.0;
  // Ladruno WP-285 (G08): the deviatoric strain at the last small-strain reset (0 at the start;
  // dev(eps) at the 0 -> 1 flip and at resetSmallStrain). The extended-Masing rejoin measures
  // |e_dev - e_dev_ref| and re-seeds H with it, so strain from before a reset (stage-0 gravity)
  // never re-enters the history. Zero on every path without a reset: those keep their bits.
  double e_dev_ref[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
};

// ---------------------------------------------------------------------------
//  Symmetric 3x3 Jacobi Eigensolver (for Benz 2007 HSsmall strain history)
// ---------------------------------------------------------------------------
inline void sym_eigen_3x3(const double A[3][3], double vals[3], double vecs[3][3]) {
  double D[3][3];
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      D[i][j]    = A[i][j];
      vecs[i][j] = (i == j) ? 1.0 : 0.0;
    }
  }

  for (int iter = 0; iter < 50; ++iter) {
    // Find largest off-diagonal entry:
    int p = 0, q = 1;
    double max_off = std::abs(D[0][1]);
    if (std::abs(D[0][2]) > max_off) { max_off = std::abs(D[0][2]); p = 0; q = 2; }
    if (std::abs(D[1][2]) > max_off) { max_off = std::abs(D[1][2]); p = 1; q = 2; }
    if (max_off < 1.0e-16 * (std::abs(D[0][0]) + std::abs(D[1][1]) + std::abs(D[2][2]) + 1.0e-30)) {
      break;
    }

    double app = D[p][p];
    double aqq = D[q][q];
    double apq = D[p][q];
    double tau = (aqq - app) / (2.0 * apq);
    double t   = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                              : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
    double c   = 1.0 / std::sqrt(1.0 + t * t);
    double s   = t * c;

    D[p][p] = app - t * apq;
    D[q][q] = aqq + t * apq;
    D[p][q] = D[q][p] = 0.0;

    int r = 3 - p - q;
    double dpr = D[p][r];
    double dqr = D[q][r];
    D[p][r] = D[r][p] = c * dpr - s * dqr;
    D[q][r] = D[r][q] = s * dpr + c * dqr;

    for (int k = 0; k < 3; ++k) {
      double vkp = vecs[k][p];
      double vkq = vecs[k][q];
      vecs[k][p] = c * vkp - s * vkq;
      vecs[k][q] = s * vkp + c * vkq;
    }
  }

  vals[0] = D[0][0];
  vals[1] = D[1][1];
  vals[2] = D[2][2];

  // Sort eigenvalues ascending for deterministic ordering:
  for (int i = 0; i < 2; ++i) {
    for (int j = i + 1; j < 3; ++j) {
      if (vals[j] < vals[i]) {
        std::swap(vals[i], vals[j]);
        for (int k = 0; k < 3; ++k) {
          std::swap(vecs[k][i], vecs[k][j]);
        }
      }
    }
  }
}

// ---------------------------------------------------------------------------
//  Lode-Angle Shape Functions Theta(x), k3(x), Theta_sig(x) and Derivatives
// ---------------------------------------------------------------------------
inline void lode_theta_and_deriv(const HSParams& p, double x_sin3, double& Theta, double& dTheta_dx) {
  double x = std::max(-1.0, std::min(1.0, x_sin3));
  if (p.lode_shape == LODE_MN) {
    double u     = -p.gamma_mn * x;
    double phi3  = std::acos(u) / 3.0;
    Theta        = std::cos(phi3) / p.c0_mn;
    double denom = std::sqrt(std::max(1.0e-30, 1.0 - u * u));
    dTheta_dx    = -(p.gamma_mn / (3.0 * p.c0_mn)) * std::sin(phi3) / denom;
  } else {
    double u          = p.gamma_mc * x;
    double th_bar     = std::asin(u) / 3.0;
    double dth_dx     = (p.gamma_mc / 3.0) / std::sqrt(std::max(1.0e-30, 1.0 - u * u));
    double s_norm     = std::sin(th_bar) / std::sin(p.th_max_mc);
    double ds_dth     = std::cos(th_bar) / std::sin(p.th_max_mc);
    double c_ratio    = std::cos(th_bar) / std::cos(p.th_max_mc);
    double dc_dth     = -std::sin(th_bar) / std::cos(p.th_max_mc);
    double d          = p.delta_lode;
    Theta             = 0.5 * ((d + 1.0) * c_ratio - (d - 1.0) * s_norm);
    double dTheta_dth = 0.5 * ((d + 1.0) * dc_dth  - (d - 1.0) * ds_dth);
    dTheta_dx         = dTheta_dth * dth_dx;
  }
}

inline void lode_factors_and_derivs(
    const HSParams& p,
    double x_sin3,
    double& Theta,
    double& dTheta_dx,
    double& k3,
    double& dk3_dx,
    double& Theta_sig,
    double& dTheta_sig_dx) {
  lode_theta_and_deriv(p, x_sin3, Theta, dTheta_dx);
  double x       = std::max(-1.0, std::min(1.0, x_sin3));
  double u       = p.gamma_mc * x;
  double th_bar  = std::asin(u) / 3.0;
  double dth_dx  = (p.gamma_mc / 3.0) / std::sqrt(std::max(1.0e-30, 1.0 - u * u));
  double s_norm  = std::sin(th_bar) / std::sin(p.th_max_mc);
  double ds_dth  = std::cos(th_bar) / std::sin(p.th_max_mc);
  double c_ratio = std::cos(th_bar) / std::cos(p.th_max_mc);
  double dc_dth  = -std::sin(th_bar) / std::cos(p.th_max_mc);

  // Endpoint-exact C^infty minor principal stress factor:
  //   sig_3 = p - k3(x) * q, where k3(+1) = 1/3 (TXC) and k3(-1) = 2/3 (TXE)
  k3     = 0.5 * (c_ratio - (1.0 / 3.0) * s_norm);
  dk3_dx = 0.5 * (dc_dth  - (1.0 / 3.0) * ds_dth) * dth_dx;

  // Principal-stress-difference factor q_sig = Theta_sig(x) * q:
  //   For LODE_MC, Theta_sig(x) == c_ratio(x) so q_sig == sig_1 - sig_3 identically.
  //   For LODE_MN, Theta_sig(+1) = Theta_sig(-1) = 1 and q_sig = q_f(sig_3) on f^f = 0.
  double alpha_phi = 3.0 * (1.0 - p.sin_phi) / (3.0 - p.sin_phi);
  Theta_sig        = (Theta     - p.M_c * k3)     / alpha_phi;
  dTheta_sig_dx    = (dTheta_dx - p.M_c * dk3_dx) / alpha_phi;
}

// Major principal deviator factor s_1 = k1(x) * q (k1(+1) = 2/3 TXC, k1(-1) = 1/3 TXE):
// the mirror k1(x) = k3(-x) of the minor factor above, same endpoint-exact smoothing.
inline void k1_and_deriv(const HSParams& p, double x_sin3, double& k1, double& dk1_dx) {
  double x       = std::max(-1.0, std::min(1.0, x_sin3));
  double u       = p.gamma_mc * x;
  double th_bar  = std::asin(u) / 3.0;
  double dth_dx  = (p.gamma_mc / 3.0) / std::sqrt(std::max(1.0e-30, 1.0 - u * u));
  double s_norm  = std::sin(th_bar) / std::sin(p.th_max_mc);
  double ds_dth  = std::cos(th_bar) / std::sin(p.th_max_mc);
  double c_ratio = std::cos(th_bar) / std::cos(p.th_max_mc);
  double dc_dth  = -std::sin(th_bar) / std::cos(p.th_max_mc);
  k1     = 0.5 * (c_ratio + (1.0 / 3.0) * s_norm);
  dk1_dx = 0.5 * (dc_dth  + (1.0 / 3.0) * ds_dth) * dth_dx;
}

// PLAXIS plastic shear strain (Schanz, Vermeer & Bonnier 1999, Eq. 12):
//   gamma^p = eps_1^p - eps_2^p - eps_3^p = 2 eps_1^p - eps_v^p,  eps_v^p = -sin(psi_m) gamma^p.
// With the radial deviatoric flow at the trial Lode angle, e_1^p = (3/2) k1 d(eps_q^p), so
//   d(gamma^p) = c_gam * d(eps_q^p),  c_gam = 3 k1 / (1 - sin(psi_m) / 3).
// c_gam = 2 in TXC with psi_m = 0 (the previous 2 d(eps_q^p) everywhere); 1 in TXE (psi_m = 0).
template <class T>
inline void gamma_factor(const typename hs_nd<T>::type& k1, const typename hs_nd<T>::type& dk1_dx,
                         const typename hs_nd<T>::type& s_psim,
                         T& c_gam, T& dc_dx, T& dc_dspsi) {
  T w = 1.0 - s_psim / 3.0;
  c_gam    = 3.0 * k1 / w;
  dc_dx    = 3.0 * dk1_dx / w;
  dc_dspsi = k1 / (w * w);
}

inline void invariants_and_lode_grad(
    const HSParams& p,
    const double sig[6],
    double& p_mean,
    double& q,
    double& x_sin3,
    double& Theta,
    double dq_dsig[6],
    double dTheta_dsig[6],
    double* dx_dsig_out = nullptr) {
  p_mean = (sig[0] + sig[1] + sig[2]) / 3.0;
  double s0 = sig[0] - p_mean;
  double s1 = sig[1] - p_mean;
  double s2 = sig[2] - p_mean;
  double s3 = sig[3];
  double s4 = sig[4];
  double s5 = sig[5];

  double J2 = 0.5 * (s0 * s0 + s1 * s1 + s2 * s2) + s3 * s3 + s4 * s4 + s5 * s5;
  q = std::sqrt(std::max(0.0, 3.0 * J2));
  if (q < 1.0e-12) {
    x_sin3 = 1.0;
    Theta  = 1.0;
    for (int i = 0; i < 6; ++i) {
      dq_dsig[i]     = 0.0;
      dTheta_dsig[i] = 0.0;
      if (dx_dsig_out) dx_dsig_out[i] = 0.0;
    }
    return;
  }

  double inv_2q = 1.5 / q;
  dq_dsig[0] = inv_2q * s0;
  dq_dsig[1] = inv_2q * s1;
  dq_dsig[2] = inv_2q * s2;
  dq_dsig[3] = 3.0 * s3 / q;
  dq_dsig[4] = 3.0 * s4 / q;
  dq_dsig[5] = 3.0 * s5 / q;

  double J3 = s0 * (s1 * s2 - s4 * s4)
            - s3 * (s3 * s2 - s4 * s5)
            + s5 * (s3 * s4 - s1 * s5);

  double t00  = s0 * s0 + s3 * s3 + s5 * s5;
  double t11  = s3 * s3 + s1 * s1 + s4 * s4;
  double t22  = s5 * s5 + s4 * s4 + s2 * s2;
  double t01  = s0 * s3 + s3 * s1 + s5 * s4;
  double t12  = s3 * s5 + s1 * s4 + s4 * s2;
  double t20  = s5 * s0 + s4 * s3 + s2 * s5;
  double tr_t = (t00 + t11 + t22) / 3.0;

  double dJ3_dsig[6] = {
      t00 - tr_t,
      t11 - tr_t,
      t22 - tr_t,
      2.0 * t01,
      2.0 * t12,
      2.0 * t20
  };

  double q3    = q * q * q;
  double x_raw = 13.5 * J3 / q3;
  x_sin3       = std::max(-1.0, std::min(1.0, x_raw));
  double dTheta_dx = 0.0;
  lode_theta_and_deriv(p, x_sin3, Theta, dTheta_dx);

  for (int i = 0; i < 6; ++i) {
    double dx_dsig_i = (13.5 / q3) * dJ3_dsig[i] - (3.0 * x_sin3 / q) * dq_dsig[i];
    dTheta_dsig[i]   = dTheta_dx * dx_dsig_i;
    if (dx_dsig_out) dx_dsig_out[i] = dx_dsig_i;
  }
}

// ---------------------------------------------------------------------------
//  Constitutive Helper Functions in 3D Haigh-Westergaard Space (p, q, x)
// ---------------------------------------------------------------------------
template <class T>
inline void stiffness_scale_and_derivs(
    const HSParams& p, const typename hs_nd<T>::type& p_mean, const typename hs_nd<T>::type& q,
    T& s, T& ds_dp, T& ds_dq,
    const typename hs_nd<T>::type& k3 = T(1.0 / 3.0), T* ds_dk3_out = nullptr) {
  T p_hat = p_mean + p.a_apex;
  if (p.stiff_stress == STIFF_SIGMA3) {
    T sig3_hat = p_hat - k3 * q;
    if (sig3_hat <= p.p_min) {
      s     = T(std::pow(p.p_min / p.p_hat_ref, p.m));
      ds_dp = T(0.0);
      ds_dq = T(0.0);
      if (ds_dk3_out) *ds_dk3_out = T(0.0);
      return;
    }
    T ratio  = sig3_hat / p.p_hat_ref;
    s        = pow(ratio, p.m);
    T ds_ds3 = (p.m > 0.0) ? T((p.m / p.p_hat_ref) * pow(ratio, p.m - 1.0)) : T(0.0);
    ds_dp    = ds_ds3;
    ds_dq    = -k3 * ds_ds3;
    if (ds_dk3_out) *ds_dk3_out = -q * ds_ds3;
  } else {
    if (p_hat <= p.p_min) {
      s     = T(std::pow(p.p_min / p.p_hat_ref, p.m));
      ds_dp = T(0.0);
      ds_dq = T(0.0);
      if (ds_dk3_out) *ds_dk3_out = T(0.0);
      return;
    }
    T ratio = p_hat / p.p_hat_ref;
    s       = pow(ratio, p.m);
    ds_dp   = (p.m > 0.0) ? T((p.m / p.p_hat_ref) * pow(ratio, p.m - 1.0)) : T(0.0);
    ds_dq   = T(0.0);
    if (ds_dk3_out) *ds_dk3_out = T(0.0);
  }
}

template <class T>
inline void phi_shear(
    const HSParams& p, const typename hs_nd<T>::type& p_mean, const typename hs_nd<T>::type& q,
    T& Phi_s, T& dPhi_dp, T& dPhi_dq,
    const typename hs_nd<T>::type& k3 = T(1.0 / 3.0), const typename hs_nd<T>::type& Theta_sig = T(1.0),
    const typename hs_nd<T>::type& dk3_dx = T(0.0), const typename hs_nd<T>::type& dTheta_sig_dx = T(0.0),
    T* dPhi_dx_out = nullptr) {
  T p_hat          = hs_max(p.p_min, p_mean + p.a_apex);
  T s3_raw         = p_hat - k3 * q;
  T sig3_hat       = hs_max(p.p_min, s3_raw);
  double dsig3_dp  = (s3_raw > p.p_min && (p_mean + p.a_apex) > p.p_min) ? 1.0 : 0.0;
  T dsig3_dq       = (s3_raw > p.p_min) ? T(-k3) : T(0.0);
  T dsig3_dk3      = (s3_raw > p.p_min) ? T(-q)  : T(0.0);

  T q_sig      = Theta_sig * q;
  T dqsig_dq   = Theta_sig;
  T dqsig_dThs = q;

  double kf      = 2.0 * p.sin_phi / (1.0 - p.sin_phi);
  T qa           = (kf / p.Rf) * sig3_hat;
  double dqa_ds3 = kf / p.Rf;

  T r_raw    = q_sig / qa;
  T r        = hs_min(0.9999, hs_max(0.0, r_raw));
  T dr_ds3   = T(0.0);
  T dr_dqsig = T(0.0);
  if (r_raw > 0.0 && r_raw < 0.9999) {
    dr_ds3   = -(q_sig / (qa * qa)) * dqa_ds3;
    dr_dqsig = 1.0 / qa;
  }

  T one_m_r   = 1.0 - r;
  T c_hyp_raw = 2.0 / (p.Ei_ref * one_m_r) - 2.0 / p.Eur_ref;
  T c_hyp     = hs_max(0.0, c_hyp_raw);
  T dc_dr     = (c_hyp_raw > 0.0) ? T(2.0 / (p.Ei_ref * one_m_r * one_m_r)) : T(0.0);

  T s = T(1.0), ds_dp = T(0.0), ds_dq = T(0.0), ds_dk3 = T(0.0);
  stiffness_scale_and_derivs<T>(p, p_mean, q, s, ds_dp, ds_dq, k3, &ds_dk3);

  Phi_s = c_hyp * q_sig / s;

  T dc_dp = dc_dr * (dr_ds3 * dsig3_dp);
  T dc_dq = dc_dr * (dr_ds3 * dsig3_dq + dr_dqsig * dqsig_dq);
  dPhi_dp = (dc_dp * q_sig) / s - (Phi_s / s) * ds_dp;
  dPhi_dq = (dc_dq * q_sig + c_hyp * dqsig_dq) / s - (Phi_s / s) * ds_dq;

  if (dPhi_dx_out) {
    T dsig3_dx   = dsig3_dk3 * dk3_dx;
    T dqsig_dx   = dqsig_dThs * dTheta_sig_dx;
    T ds_dx      = ds_dk3 * dk3_dx;
    T dc_dx      = dc_dr * (dr_ds3 * dsig3_dx + dr_dqsig * dqsig_dx);
    *dPhi_dx_out = (dc_dx * q_sig + c_hyp * dqsig_dx) / s - (Phi_s / s) * ds_dx;
  }
}

template <class T>
inline void rowe_dilatancy(
    const HSParams& p, const typename hs_nd<T>::type& p_mean, const typename hs_nd<T>::type& q,
    double void_ratio,
    T& s_psim, T& dspsim_dp, T& dspsim_dq,
    const typename hs_nd<T>::type& k3 = T(1.0 / 3.0), const typename hs_nd<T>::type& Theta_sig = T(1.0),
    const typename hs_nd<T>::type& dk3_dx = T(0.0), const typename hs_nd<T>::type& dTheta_sig_dx = T(0.0),
    T* dspsim_dx_out = nullptr) {
  T p_hat          = hs_max(p.p_min, p_mean + p.a_apex);
  T s3_raw         = p_hat - k3 * q;
  T sig3_hat       = hs_max(p.p_min, s3_raw);
  double dsig3_dp  = (s3_raw > p.p_min && (p_mean + p.a_apex) > p.p_min) ? 1.0 : 0.0;
  T dsig3_dq       = (s3_raw > p.p_min) ? T(-k3) : T(0.0);
  T dsig3_dk3      = (s3_raw > p.p_min) ? T(-q)  : T(0.0);

  T q_sig      = Theta_sig * q;
  T dqsig_dq   = Theta_sig;
  T dqsig_dThs = q;

  T denom_raw    = 2.0 * sig3_hat + q_sig;
  T denom        = hs_max(p.p_min, denom_raw);
  T sp_raw       = q_sig / denom;
  T s_phim       = hs_min(0.995, hs_max(0.0, sp_raw));
  T dsphim_ds3   = T(0.0);
  T dsphim_dqsig = T(0.0);
  if (sp_raw > 0.0 && sp_raw < 0.995 && denom_raw > p.p_min) {
    dsphim_ds3   = -2.0 * q_sig / (denom * denom);
    dsphim_dqsig =  2.0 * sig3_hat / (denom * denom);
  }

  T dspsim_dsphim = T(0.0);
  s_psim = p.mobilised_sin_psi(s_phim, &dspsim_dsphim);

  if (p.emax > 0.0 && void_ratio >= p.emax && s_psim > 0.0) {
    s_psim    = T(0.0);
    dspsim_dp = T(0.0);
    dspsim_dq = T(0.0);
    if (dspsim_dx_out) *dspsim_dx_out = T(0.0);
    return;
  }
  dspsim_dp = dspsim_dsphim * (dsphim_ds3 * dsig3_dp);
  dspsim_dq = dspsim_dsphim * (dsphim_ds3 * dsig3_dq + dsphim_dqsig * dqsig_dq);
  if (dspsim_dx_out) {
    T dsig3_dx     = dsig3_dk3 * dk3_dx;
    T dqsig_dx     = dqsig_dThs * dTheta_sig_dx;
    *dspsim_dx_out = dspsim_dsphim * (dsphim_ds3 * dsig3_dx + dsphim_dqsig * dqsig_dx);
  }
}

template <class T>
inline void cap_pp_and_deriv(
    const HSParams& p, double p_p_n, const typename hs_nd<T>::type& deps_v_pc,
    T& p_p_new, T& dpp_ddeps, bool force_active = false) {
  double pp_hat_n = std::max(p.p_min, p_p_n + p.a_apex);
  if (!force_active && deps_v_pc <= 0.0) {
    p_p_new   = T(p_p_n);
    dpp_ddeps = T(0.0);
    return;
  }
  if (std::abs(1.0 - p.m) > 1.0e-8) {
    double om     = 1.0 - p.m;
    double base_n = std::pow(pp_hat_n / p.p_hat_ref, om);
    T inc         = om * deps_v_pc / (p.beta_cap * p.p_hat_ref);
    T val         = hs_max(1.0e-12, base_n + inc);
    T pp_hat_new  = p.p_hat_ref * pow(val, 1.0 / om);
    dpp_ddeps     = (1.0 / p.beta_cap) * pow(pp_hat_new / p.p_hat_ref, p.m);
    p_p_new       = pp_hat_new - p.a_apex;
  } else {
    T arg        = deps_v_pc / (p.beta_cap * p.p_hat_ref);
    T pp_hat_new = pp_hat_n * exp(hs_min(50.0, arg));
    dpp_ddeps    = pp_hat_new / (p.beta_cap * p.p_hat_ref);
    p_p_new      = pp_hat_new - p.a_apex;
  }
}

inline void initialize_state_from_stress(
    const HSParams& p, const double sig0_comp[6], HSState& st,
    double ocr = -1.0, double pop = -1.0) {
  for (int i = 0; i < 6; ++i) {
    st.sig[i] = sig0_comp[i];
    st.eps[i] = 0.0;
  }
  st.void_ratio = p.e0;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      st.e_dev[i][j]     = 0.0;
      st.H_hist[i][j]    = 0.0;
      st.e_dev_ref[i][j] = 0.0;   // Ladruno WP-285 (G08): the strain origin is the reset point
    }
  }
  st.is_virgin      = true;
  st.gamma_hist_max = 0.0;

  double p_mean = 0.0, q = 0.0, x_sin3 = 1.0, Theta = 1.0, dTheta_dx = 0.0;
  double k3 = 1.0 / 3.0, dk3_dx = 0.0, Theta_sig = 1.0, dTheta_sig_dx = 0.0;
  double dq_dsig[6], dTheta_dsig[6];
  invariants_and_lode_grad(p, st.sig, p_mean, q, x_sin3, Theta, dq_dsig, dTheta_dsig);
  lode_factors_and_derivs(p, x_sin3, Theta, dTheta_dx, k3, dk3_dx, Theta_sig, dTheta_sig_dx);
  double q_tilde = Theta * q;
  double p_hat   = std::max(p.p_min, p_mean + p.a_apex);

  double p_eq    = std::sqrt(p_hat * p_hat + (q / p.alpha_cap) * (q / p.alpha_cap)) - p.a_apex;
  double ocr_use = (ocr <= 0.0) ? p.OCR : ocr;
  double pop_use = (pop <  0.0) ? p.pop : pop;
  st.p_p         = std::max(p.p_min, std::max(p_eq * ocr_use, p_eq + pop_use));

  if (q > 1.0e-12) {
    double Phi_s = 0.0, dPhi_dp = 0.0, dPhi_dq = 0.0;
    phi_shear(p, p_mean, q, Phi_s, dPhi_dp, dPhi_dq, k3, Theta_sig);
    st.gamma_p = std::max(0.0, Phi_s);
  } else {
    st.gamma_p = 0.0;
  }
}

// ---------------------------------------------------------------------------
//  WP-282 (G03): the overconsolidated initial state of every route
// ---------------------------------------------------------------------------
// The parser's resolution of `-ocrPath auto` (the default), shared with recvSelf for a database
// written before WP-282: an isotropic -sig0/-sig03 (isotropic, lab-style consolidation history)
// gets OCR_PATH_AUTO_ISO, anything else (anisotropic -sig03, stress-free) OCR_PATH_K0NC. Decided
// once on the INPUT stress, never on an evolving state, so round-off cannot switch it.
inline int ocr_path_default(bool has_sig0, const double s[6]) {
  const bool iso = has_sig0 && s[0] == s[1] && s[1] == s[2] && s[3] == 0.0 && s[4] == 0.0 && s[5] == 0.0;
  return iso ? OCR_PATH_AUTO_ISO : OCR_PATH_K0NC;
}

// The path a route applies: OCR_PATH_AUTO_ISO stays AUTO_ISO at the start (constructor /
// revertToStart: the pre-WP-282 arithmetic) and is k0nc at the stage 0 -> 1 flip, whose stage-0
// stress is a gravity (K0) state.
inline int ocr_path_for_route(int ocr_path, bool stage_flip) {
  if (ocr_path == OCR_PATH_AUTO_ISO) return stage_flip ? OCR_PATH_K0NC : OCR_PATH_AUTO_ISO;
  return ocr_path;
}

// One construction for the start (-sig0/-sig03 and stress-free) and the stage 0 -> 1 flip.
// initialize_state_from_stress above stays the memory-free primitive. `path` is K0NC, RADIAL or
// AUTO_ISO (ocr_path_for_route). With sigma_1 the major principal stress of sig_in, and sigma_v =
// sig_v when the caller knows the vertical axis (sig_v >= 0: a K0y / K0z write, WP-282 G04, or
// `-vertical`, review finding 1; a zero vertical stress is sigma_v = 0), else sigma_1:
//   normally consolidated (!p.overconsolidated()), and AUTO_ISO (an isotropic -sig0/-sig03 start,
//     review finding 3): the primitive with p.OCR / p.pop, i.e. the pre-G03 call exactly, so
//     p_p = max(p_min, max(OCR p_eq, p_eq + POP)) bit for bit (radial's lam p_eq below equals it
//     only in exact arithmetic, and only for an isotropic stress: a condensed view starts at
//     (s, s, 0), and below p_min radial takes the K0nc line);
//   RADIAL (FLAC3D-like): p_p = lam p_eq(current), lam = max(OCR, 1 + POP / sigma_1), and
//     gamma_p = Phi_s(current), no shear memory. With POP = 0 this is the pre-G03 -sig0/-sig03
//     arithmetic bit for bit. A point with sigma_1 <= p_min and POP > 0 has no stress to scale and
//     takes the K0NC branch;
//   K0NC (PLAXIS 2015 Material Models Manual Eqs 2.41-2.46): sigma_p = max(OCR sigma_v,
//     sigma_v + POP) (sigma_v = sigma_1 is wrong when K0 > 1: pass sig_v there), the pre-state
//     sigma_1 = sigma_p, sigma_2 = sigma_3 = K0nc sigma_p on the UNSHIFTED line (Eq 2.45), and
//     p_p = max(p_eq(current), p_eq(pre)), gamma_p = max(Phi_s(current), Phi_s(pre)), the pre-state
//     q capped at 0.95 M_c p_hat / Theta as the stage route did. Stress-free with POP: sigma_v = 0, so
//     sigma_p = POP, which reproduces the pre-G03 stress-free p_p bit for bit.
inline void initialize_state_with_history(
    const HSParams& p, const double sig_in[6], HSState& st, int path, double sig_v = -1.0) {
  double s[6];
  for (int i = 0; i < 6; ++i) s[i] = sig_in[i];   // the stage route passes st.sig itself
  if (!p.overconsolidated() || path == OCR_PATH_AUTO_ISO) {
    initialize_state_from_stress(p, s, st);
    return;
  }
  const double A[3][3] = {{s[0], s[3], s[5]}, {s[3], s[1], s[4]}, {s[5], s[4], s[2]}};
  double vals[3], vecs[3][3];
  sym_eigen_3x3(A, vals, vecs);   // ascending; a diagonal input returns its diagonal exactly
  const double sig1 = vals[2];

  if (path == OCR_PATH_RADIAL && (sig1 > p.p_min || !(p.pop > 0.0))) {
    double lam = p.OCR;
    if (p.pop > 0.0) lam = std::max(lam, 1.0 + p.pop / sig1);
    initialize_state_from_stress(p, s, st, lam, 0.0);
    return;
  }

  initialize_state_from_stress(p, s, st, 1.0, 0.0);   // p_p = p_eq(current), gamma_p = Phi_s(current)
  const double sv    = (sig_v >= 0.0) ? sig_v : std::max(0.0, sig1);   // review: >= (sigma_v = 0)
  const double sp    = std::max(p.OCR * sv, sv + p.pop);
  const double pre[6] = {sp, p.K0nc * sp, p.K0nc * sp, 0.0, 0.0, 0.0};
  double p_pre = 0.0, q_pre = 0.0, x_pre = 1.0, Th_pre = 1.0, dTh_dx = 0.0;
  double k3_pre = 1.0 / 3.0, dk3_dx = 0.0, Ths_pre = 1.0, dThs_dx = 0.0;
  double dq[6], dTh[6];
  invariants_and_lode_grad(p, pre, p_pre, q_pre, x_pre, Th_pre, dq, dTh);
  lode_factors_and_derivs(p, x_pre, Th_pre, dTh_dx, k3_pre, dk3_dx, Ths_pre, dThs_dx);
  const double p_hat_pre = std::max(p.p_min, p_pre + p.a_apex);
  // the primitive's p_eq expression, operation for operation:
  const double p_eq_pre =
      std::sqrt(p_hat_pre * p_hat_pre + (q_pre / p.alpha_cap) * (q_pre / p.alpha_cap)) - p.a_apex;
  st.p_p = std::max(st.p_p, p_eq_pre);
  const double q_seed = std::min(q_pre, 0.95 * p.M_c * p_hat_pre / Th_pre);
  if (q_seed > 1.0e-12) {
    double Phi_pre = 0.0, d1 = 0.0, d2 = 0.0;
    phi_shear(p, p_pre, q_seed, Phi_pre, d1, d2, k3_pre, Ths_pre);
    st.gamma_p = std::max(st.gamma_p, std::max(0.0, Phi_pre));
  }
}

// ---------------------------------------------------------------------------
//  Benz (2007) HSsmall Paraelastic Predictor & Exact Fourth-Order Tangent
// ---------------------------------------------------------------------------
template <class T>
inline void phi_hssmall_integral(
    double G0, double Gur, double c_h, const typename hs_nd<T>::type& gam,
    T& phi_val, T& gt_val) {
  if (G0 <= Gur || c_h <= 0.0) {
    phi_val = Gur * gam;
    gt_val  = T(Gur);
    return;
  }
  double gam_cut = (std::sqrt(G0 / Gur) - 1.0) / c_h;
  if (gam <= gam_cut) {
    T op    = 1.0 + c_h * gam;
    phi_val = G0 * gam / op;
    gt_val  = G0 / (op * op);
  } else {
    double op_c = 1.0 + c_h * gam_cut;
    phi_val     = G0 * gam_cut / op_c + Gur * (gam - gam_cut);
    gt_val      = T(Gur);
  }
}

// G_sec as a function of the three strain norms the predictor uses (gam0 = |H0|,
// gam1 = |H1|, gam_dev_new = |e_dev_new - e_dev_ref|, the deviatoric strain since the last
// small-strain reset, WP-285 G08), with the branch decisions (Masing split, virgin) taken by the
// double path. Its double instantiation is the predictor's value formula; hssmall_dgsec_deps
// differentiates it (WP-268).
template <class T>
inline T hssmall_gsec_T(const HSParams& p, double G0, double Gur, bool split, bool virgin_new,
                        double gamma_hist_max, const T& gam0, const T& gam1, const T& gam_dev_new) {
  T dgam = gam1 - gam0;
  if (split) {
    double c_h_m = 0.385 / (2.0 * std::max(1.0e-12, p.gamma_07));
    double c_h_v = 0.385 / std::max(1.0e-12, p.gamma_07);
    T gam_v0 = hs_max(gamma_hist_max, gam_dev_new - dgam);
    T dgam_v = hs_max(0.0, gam_dev_new - gam_v0);
    T dgam_m = hs_max(0.0, dgam - dgam_v);
    T gam_m1 = gam0 + dgam_m;
    T phi_m1 = T(0.0), phi_m0 = T(0.0), phi_v1 = T(0.0), phi_v0 = T(0.0), gt = T(0.0);
    phi_hssmall_integral<T>(G0, Gur, c_h_m, gam_m1,      phi_m1, gt);
    phi_hssmall_integral<T>(G0, Gur, c_h_m, gam0,        phi_m0, gt);
    phi_hssmall_integral<T>(G0, Gur, c_h_v, gam_dev_new, phi_v1, gt);
    phi_hssmall_integral<T>(G0, Gur, c_h_v, gam_v0,      phi_v0, gt);
    T dphi = (phi_m1 - phi_m0) + (phi_v1 - phi_v0);
    return hs_max(Gur, hs_min(G0, dphi / dgam));
  }
  double m_fac = virgin_new ? 1.0 : 2.0;
  double c_h   = 0.385 / (m_fac * std::max(1.0e-12, p.gamma_07));
  T phi1 = T(0.0), gt1 = T(0.0), phi0 = T(0.0), gt0 = T(0.0);
  phi_hssmall_integral<T>(G0, Gur, c_h, gam1, phi1, gt1);
  phi_hssmall_integral<T>(G0, Gur, c_h, gam0, phi0, gt0);
  return hs_max(Gur, hs_min(G0, (phi1 - phi0) / dgam));
}

// Exact dG_sec/deps of hssmall_predictor (WP-268), by one Dual<6> pass over the six
// strains (the rejoin norm gdev = |E - e_dev_ref|, from the last small-strain reset, WP-285
// G08). The predictor resets the history along every eigen-direction of the strain
// increment that reverses (w_a = 0), so H0 = P_S H_hist P_S and H1 = H0 + de_dev, with
// P_S the projector onto the NON-reversed eigen-directions. P_S depends on eps through
// the eigenvectors of de_dev. Before WP-268 the hand-coded dGe_deps held H0 fixed, which
// is exact only when no direction or every direction reverses (P_S = I or 0): after a
// PARTIAL reversal it was wrong (measured: dG_sec/deps off by ~40x, C_alg by 6-13 %
// at a Gauss point; quirk WP-268-hssmall-dgsec-drops-the-reversal-projector).
// The eigen-solve stays in double; the projector's derivative is the spectral chain
// rule dP_S = sum_{a in S, b not in S} (P_a dA P_b + P_b dA P_a) / (l_a - l_b), never a
// dual through the Jacobi rotations (rule 6). Only cross-cluster pairs enter, so
// repeated eigenvalues inside S or inside its complement are harmless; a cross pair
// with l_a == l_b is where the reset itself is discontinuous, and its term is dropped.
// Conditioning floor of the reset-projector derivative (WP-268 review M2). A cross pair
// (a kept, b reset) with eigen-gap g = l_a - l_b rotates P_S by ~ dA / g, so it adds
// ~ |H_hist| / g to dgam/deps: the true LOCAL derivative, but of a map that jumps when the
// pair's reset flags swap, i.e. when the increment turns by ~ g / |de_dev|. Its share of
// the tangent therefore scales as |H_hist| / g, and the linearisation is valid only within
// a strain radius ~ g. The floor is relative to s = max(l_max, |H_hist|_F): below
// g = kResetGapFloor * s the pair's term is dropped (the pre-WP-268 hand form for that
// pair, the best a jump-straddling tangent can be). Measured (tests/ladruno_hs_dual_check.cpp,
// DEGEN lines; increment eigenvalues (2a, -a + d, -a - d), non-coaxial history x 0.1-10,
// a = 1e-4 and 1e-5): with the floor max|C| stays <= ~2.6 C_e; without it max|C| / C_e
// grows like 1 + 0.013 |H| / g (1.1e15 / 1.9e5 at d/a = 3e-12). At 1e-2 the predicted
// change of G over a strain step of 5e-4 |de_dev| is within 3 % of the true one; at 1e-4
// it is 3.4x too large. The measured partial reversals have g / s >= 0.4 and keep the
// exact derivative (FD-checked above the floor).
static constexpr double kResetGapFloor = 1.0e-2;

inline void hssmall_dgsec_deps(
    const HSParams& p, const HSState& st_n, const double eps_new[6],
    const double vals[3], const double vecs[3][3], const double w[3],
    double G0, double Gur, bool split, bool virgin_new, double dGe_deps[6]) {
  typedef ladruno_dual::Dual<6> D6;
  D6 e[6];
  for (int j = 0; j < 6; ++j) e[j] = D6::variable(eps_new[j], j);
  D6 ev = e[0] + e[1] + e[2];
  D6 E[3][3];
  E[0][0] = e[0] - ev / 3.0; E[1][1] = e[1] - ev / 3.0; E[2][2] = e[2] - ev / 3.0;
  E[0][1] = E[1][0] = 0.5 * e[3];
  E[1][2] = E[2][1] = 0.5 * e[4];
  E[0][2] = E[2][0] = 0.5 * e[5];
  D6 dE[3][3];
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) dE[i][j] = E[i][j] - st_n.e_dev[i][j];

  double P[3][3][3];
  for (int a = 0; a < 3; ++a)
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) P[a][i][j] = vecs[i][a] * vecs[j][a];
  double lmax = std::max(std::fabs(vals[0]), std::max(std::fabs(vals[1]), std::fabs(vals[2])));
  double hnorm = 0.0;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) hnorm += st_n.H_hist[i][j] * st_n.H_hist[i][j];
  const double gap_scale = std::max(lmax, std::sqrt(hnorm));
  D6 PS[3][3];
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      double v = 0.0;
      for (int a = 0; a < 3; ++a) if (w[a] > 0.0) v += P[a][i][j];
      PS[i][j] = D6(v);
    }
  for (int a = 0; a < 3; ++a) {
    if (!(w[a] > 0.0)) continue;
    for (int b = 0; b < 3; ++b) {
      if (w[b] > 0.0) continue;
      double gap = vals[a] - vals[b];
      // conditioning floor (WP-268 review M2): below it, drop this pair's term (the
      // hand form for that pair); see kResetGapFloor
      if (!(std::fabs(gap) > kResetGapFloor * gap_scale)) continue;
      for (int k = 0; k < 6; ++k) {
        double dA[3][3];
        for (int i = 0; i < 3; ++i)
          for (int j = 0; j < 3; ++j) dA[i][j] = dE[i][j].d[k];
        double PaA[3][3], PbA[3][3];
        for (int i = 0; i < 3; ++i)
          for (int j = 0; j < 3; ++j) {
            double s1 = 0.0, s2 = 0.0;
            for (int m = 0; m < 3; ++m) { s1 += P[a][i][m] * dA[m][j]; s2 += P[b][i][m] * dA[m][j]; }
            PaA[i][j] = s1;
            PbA[i][j] = s2;
          }
        for (int i = 0; i < 3; ++i)
          for (int j = 0; j < 3; ++j) {
            double s = 0.0;
            for (int m = 0; m < 3; ++m) s += PaA[i][m] * P[b][m][j] + PbA[i][m] * P[a][m][j];
            PS[i][j].d[k] += s / gap;
          }
      }
    }
  }
  D6 H0[3][3], H1[3][3];
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      D6 s = D6(0.0);
      for (int m = 0; m < 3; ++m)
        for (int n = 0; n < 3; ++n) s += PS[i][m] * st_n.H_hist[m][n] * PS[n][j];
      H0[i][j] = s;
      H1[i][j] = s + dE[i][j];
    }
  D6 s0 = D6(0.0), s1 = D6(0.0), sd = D6(0.0);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      s0 += H0[i][j] * H0[i][j];
      s1 += H1[i][j] * H1[i][j];
      const D6 er = E[i][j] - st_n.e_dev_ref[i][j];   // WP-285 (G08): since the last reset
      sd += er * er;
    }
  // sqrt at an exact zero norm (no history, or every direction reset) has a zero
  // derivative here, not 0 * inf
  D6 gam0 = (s0.v > 0.0) ? sqrt(2.0 * s0) : D6(0.0);
  D6 gam1 = (s1.v > 0.0) ? sqrt(2.0 * s1) : D6(0.0);
  D6 gdev = (sd.v > 0.0) ? sqrt(2.0 * sd) : D6(0.0);
  D6 G = hssmall_gsec_T<D6>(p, G0, Gur, split, virgin_new, st_n.gamma_hist_max, gam0, gam1, gdev);
  for (int j = 0; j < 6; ++j) dGe_deps[j] = std::isfinite(G.d[j]) ? G.d[j] : 0.0;
}

inline void build_isotropic_elastic_tangent(double Kur, double Gur, double C_e[6][6]) {
  static constexpr double I6_M[6] = {1.0, 1.0, 1.0, 0.0, 0.0, 0.0};
  static constexpr double IDEV6_DIAG[6] = {2.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0, 0.5, 0.5, 0.5};
  for (int i = 0; i < 6; ++i) {
    for (int j = 0; j < 6; ++j) {
      double id_ij = 0.0;
      if (i == j) {
        id_ij = IDEV6_DIAG[i];
      } else if (i < 3 && j < 3) {
        id_ij = -1.0 / 3.0;
      }
      C_e[i][j] = Kur * I6_M[i] * I6_M[j] + 2.0 * Gur * id_ij;
    }
  }
}

inline void hssmall_predictor(
    const HSParams& p,
    const HSState& st_n,
    const double eps_new[6],
    double s_n,
    double& G_sec,
    double e_dev_new[3][3],
    double H_new[3][3],
    bool& virgin_new,
    double C_e[6][6],
    double dGe_deps[6],
    double* gamma_hist_max_out = nullptr) {
  static constexpr double I6_M[6] = {1.0, 1.0, 1.0, 0.0, 0.0, 0.0};
  double Gur      = p.Gur_ref * s_n;
  double Kur      = p.Kur_ref * s_n;
  double kappa_KG = p.Kur_ref / p.Gur_ref;

  double eps_v_new = eps_new[0] + eps_new[1] + eps_new[2];
  double eps_v_n   = st_n.eps[0] + st_n.eps[1] + st_n.eps[2];
  double deps_v    = eps_v_new - eps_v_n;

  e_dev_new[0][0] = eps_new[0] - eps_v_new / 3.0;
  e_dev_new[1][1] = eps_new[1] - eps_v_new / 3.0;
  e_dev_new[2][2] = eps_new[2] - eps_v_new / 3.0;
  e_dev_new[0][1] = e_dev_new[1][0] = 0.5 * eps_new[3];
  e_dev_new[1][2] = e_dev_new[2][1] = 0.5 * eps_new[4];
  e_dev_new[0][2] = e_dev_new[2][0] = 0.5 * eps_new[5];

  for (int i = 0; i < 6; ++i) dGe_deps[i] = 0.0;

  if (!p.use_small_strain || p.G0_ref <= p.Gur_ref) {
    G_sec      = Gur;
    virgin_new = st_n.is_virgin;
    if (gamma_hist_max_out) *gamma_hist_max_out = st_n.gamma_hist_max;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        H_new[i][j] = st_n.H_hist[i][j];
    build_isotropic_elastic_tangent(Kur, Gur, C_e);
    return;
  }

  // Ladruno WP-285 (G08): e_rel = e_dev_new - e_dev_ref, the deviatoric strain since the last
  // small-strain reset (the start, the 0 -> 1 flip or resetSmallStrain). The rejoin test, its
  // gamma_hist_max and the H re-seed below measure it; de_dev, the stress update and the returned
  // e_dev_new (dev(eps)) do not. Keep the literal difference and this summation order: with
  // e_dev_ref = 0, x - 0.0 == x is the bit-identity argument of every path without a reset.
  double de_dev[3][3];
  double e_rel[3][3];
  double sum_edev_sq = 0.0;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      de_dev[i][j] = e_dev_new[i][j] - st_n.e_dev[i][j];
      e_rel[i][j]  = e_dev_new[i][j] - st_n.e_dev_ref[i][j];
      sum_edev_sq += e_rel[i][j] * e_rel[i][j];
    }
  }
  double gam_dev_new = std::sqrt(std::max(0.0, 2.0 * sum_edev_sq));

  double G0 = p.G0_ref * s_n;
  double vals[3];
  double vecs[3][3];
  sym_eigen_3x3(de_dev, vals, vecs);

  // H_hat = vecs^T * H_hist * vecs:
  double H_hat[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
  for (int a = 0; a < 3; ++a) {
    for (int b = 0; b < 3; ++b) {
      double sum = 0.0;
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          sum += vecs[i][a] * st_n.H_hist[i][j] * vecs[j][b];
      H_hat[a][b] = sum;
    }
  }

  double w[3] = {1.0, 1.0, 1.0};
  bool reversed_any = false;
  for (int a = 0; a < 3; ++a) {
    if (vals[a] * H_hat[a][a] < -1.0e-16) {
      w[a] = 0.0;
      if (std::abs(vals[a]) > 1.0e-12 && std::abs(H_hat[a][a]) > 1.0e-12) {
        reversed_any = true;
      }
    }
  }

  virgin_new = st_n.is_virgin && (!reversed_any);
  // WP-268: with SOME but not all directions reset, H0 = P_S H_hist P_S depends on eps
  // through the eigenvectors of de_dev and the hand dGe_deps below (H0 held fixed) is
  // wrong; hssmall_dgsec_deps differentiates the reset projector. With none or all reset
  // (P_S = I or 0) the hand form is exact and stays (rule 7).
  const int n_kept = (w[0] > 0.0 ? 1 : 0) + (w[1] > 0.0 ? 1 : 0) + (w[2] > 0.0 ? 1 : 0);
  const bool partial_reset = (n_kept > 0 && n_kept < 3);
  double H0_hat[3][3], H1_hat[3][3];
  for (int a = 0; a < 3; ++a) {
    for (int b = 0; b < 3; ++b) {
      H0_hat[a][b] = std::sqrt(w[a] * w[b]) * H_hat[a][b];
      H1_hat[a][b] = H0_hat[a][b] + ((a == b) ? vals[a] : 0.0);
    }
  }

  double H0[3][3];
  double sum_H0_sq = 0.0;
  double sum_H1_sq = 0.0;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      double s0 = 0.0, s1 = 0.0;
      for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
          s0 += vecs[i][a] * H0_hat[a][b] * vecs[j][b];
          s1 += vecs[i][a] * H1_hat[a][b] * vecs[j][b];
        }
      }
      H0[i][j]    = s0;
      H_new[i][j] = s1;
      sum_H0_sq  += s0 * s0;
      sum_H1_sq  += s1 * s1;
    }
  }

  double gam0 = std::sqrt(std::max(0.0, 2.0 * sum_H0_sq));
  double gam1 = std::sqrt(std::max(0.0, 2.0 * sum_H1_sq));
  double dgam = gam1 - gam0;

  double tr_H1 = (H_new[0][0] + H_new[1][1] + H_new[2][2]) / 3.0;
  double H1_dev_voigt[6] = {
      H_new[0][0] - tr_H1,
      H_new[1][1] - tr_H1,
      H_new[2][2] - tr_H1,
      H_new[0][1],
      H_new[1][2],
      H_new[0][2]
  };
  double edev_voigt[6] = {   // d gam_dev_new / d eps = (2 / gam_dev_new) edev_voigt (e_rel is traceless)
      e_rel[0][0], e_rel[1][1], e_rel[2][2],
      e_rel[0][1], e_rel[1][2], e_rel[0][2]
  };

  // Extended Masing rule (Masing's 2nd rule): when reloading exceeds the historical
  // maximum deviatoric strain norm since the last small-strain reset (gam_dev_new =
  // |e_dev_new - e_dev_ref| > gamma_hist_max, WP-285 G08), split the step at gamma_hist_max
  // so the loop closes on Masing (m_fac=2) and rejoins the virgin backbone (m_fac=1)
  // beyond gamma_hist_max; H is re-seeded with e_rel. Before WP-285 the norm and the re-seed
  // used the total e_dev_new, so the first rejoin after a flip loaded the stage-0 strain
  // into H (quirk WP-285-hssmall-rejoin-measured-from-strain-origin):
  if (!virgin_new && st_n.gamma_hist_max > 0.0 &&
      gam_dev_new > st_n.gamma_hist_max + 1.0e-12 && dgam > 1.0e-12 && gam1 > 1.0e-14) {
    double c_h_m = 0.385 / (2.0 * std::max(1.0e-12, p.gamma_07));
    double c_h_v = 0.385 / std::max(1.0e-12, p.gamma_07);

    double gam_v0 = std::max(st_n.gamma_hist_max, gam_dev_new - dgam);
    double dgam_v = std::max(0.0, gam_dev_new - gam_v0);
    double dgam_m = std::max(0.0, dgam - dgam_v);
    double gam_m1 = gam0 + dgam_m;

    double phi_m1 = 0.0, gt_m1 = Gur, phi_m0 = 0.0, gt_m0 = Gur;
    double phi_v1 = 0.0, gt_v1 = Gur, phi_v0 = 0.0, gt_v0 = Gur;
    phi_hssmall_integral(G0, Gur, c_h_m, gam_m1,      phi_m1, gt_m1);
    phi_hssmall_integral(G0, Gur, c_h_m, gam0,        phi_m0, gt_m0);
    phi_hssmall_integral(G0, Gur, c_h_v, gam_dev_new, phi_v1, gt_v1);
    phi_hssmall_integral(G0, Gur, c_h_v, gam_v0,      phi_v0, gt_v0);

    double dphi = (phi_m1 - phi_m0) + (phi_v1 - phi_v0);
    G_sec       = std::max(Gur, std::min(G0, dphi / dgam));

    if (partial_reset) {
      hssmall_dgsec_deps(p, st_n, eps_new, vals, vecs, w, G0, Gur, true, false, dGe_deps);
    } else {
      double coef_gam1 = 0.0, coef_gcur = 0.0;
      if (gam_dev_new - dgam < st_n.gamma_hist_max) {
        coef_gam1 = (gt_m1 - G_sec) / dgam;
        coef_gcur = (gt_v1 - gt_m1) / dgam;
      } else {
        coef_gam1 = (gt_v0 - G_sec) / dgam;
        coef_gcur = (gt_v1 - gt_v0) / dgam;
      }
      for (int i = 0; i < 6; ++i) {
        dGe_deps[i] = coef_gam1 * (2.0 / gam1) * H1_dev_voigt[i]
                    + coef_gcur * (2.0 / gam_dev_new) * edev_voigt[i];
      }
    }

    virgin_new = true;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        H_new[i][j] = e_rel[i][j];   // WP-285 (G08): the history since the last reset
    if (gamma_hist_max_out) *gamma_hist_max_out = std::max(st_n.gamma_hist_max, gam_dev_new);

    double de_sig[6] = {
        de_dev[0][0], de_dev[1][1], de_dev[2][2],
        de_dev[0][1], de_dev[1][2], de_dev[0][2]
    };
    double Ke_sec = kappa_KG * G_sec;
    build_isotropic_elastic_tangent(Ke_sec, G_sec, C_e);
    for (int i = 0; i < 6; ++i) {
      double dsig_tr_dGe_i = kappa_KG * deps_v * I6_M[i] + 2.0 * de_sig[i];
      for (int j = 0; j < 6; ++j) {
        C_e[i][j] += dsig_tr_dGe_i * dGe_deps[j];
      }
    }
    return;
  }

  if (gamma_hist_max_out) {
    *gamma_hist_max_out = std::max(st_n.gamma_hist_max, gam_dev_new);
  }

  double m_fac = virgin_new ? 1.0 : 2.0;
  double c_h   = 0.385 / (m_fac * std::max(1.0e-12, p.gamma_07));

  double phi1 = 0.0, gt1 = Gur, phi0 = 0.0, gt0 = Gur;
  phi_hssmall_integral(G0, Gur, c_h, gam1, phi1, gt1);
  phi_hssmall_integral(G0, Gur, c_h, gam0, phi0, gt0);

  if (std::abs(dgam) > 1.0e-12 && gam1 > 1.0e-14) {
    G_sec = std::max(Gur, std::min(G0, (phi1 - phi0) / dgam));
    if (partial_reset) {
      hssmall_dgsec_deps(p, st_n, eps_new, vals, vecs, w, G0, Gur, false, virgin_new, dGe_deps);
    } else {
      double dGsec_dgam1 = (gt1 - G_sec) / dgam;
      for (int i = 0; i < 6; ++i) {
        dGe_deps[i] = dGsec_dgam1 * (2.0 / gam1) * H1_dev_voigt[i];
      }
    }

    double de_sig[6] = {
        de_dev[0][0], de_dev[1][1], de_dev[2][2],
        de_dev[0][1], de_dev[1][2], de_dev[0][2]
    };
    double Ke_sec = kappa_KG * G_sec;
    build_isotropic_elastic_tangent(Ke_sec, G_sec, C_e);
    for (int i = 0; i < 6; ++i) {
      double dsig_tr_dGe_i = kappa_KG * deps_v * I6_M[i] + 2.0 * de_sig[i];
      for (int j = 0; j < 6; ++j) {
        C_e[i][j] += dsig_tr_dGe_i * dGe_deps[j];
      }
    }
  } else {
    G_sec = std::max(Gur, std::min(G0, gt0));
    build_isotropic_elastic_tangent(kappa_KG * G_sec, G_sec, C_e);
  }
}

// ---------------------------------------------------------------------------
//  2x2 Linear Solver Helper: sens (2x4) = - J_y^{-1} * J_tr
// ---------------------------------------------------------------------------
inline bool solve_2x4_neg(const double J_y[2][2], const double J_tr[2][4], double sens[2][4]) {
  double det = J_y[0][0] * J_y[1][1] - J_y[0][1] * J_y[1][0];
  if (std::abs(det) < 1.0e-30) return false;
  double inv_det = -1.0 / det;
  for (int col = 0; col < 4; ++col) {
    sens[0][col] = inv_det * ( J_y[1][1] * J_tr[0][col] - J_y[0][1] * J_tr[1][col]);
    sens[1][col] = inv_det * (-J_y[1][0] * J_tr[0][col] + J_y[0][0] * J_tr[1][col]);
  }
  return true;
}

// ---------------------------------------------------------------------------
//  Regime residuals templated on the scalar (WP-268)
// ---------------------------------------------------------------------------
//  Each one is the equation set its solver drives to zero, written in the local
//  unknowns y and the trial inputs z = (p_tr, q_tr, x, Ge). The Lode coordinate x
//  enters through (Theta, k3, Theta_sig, k1)(x), the elastic modulus through
//  (Ge, Ke = (Kur_ref / Gur_ref) Ge). A Dual pass seeded on (y, z) at the converged y
//  gives J_y and J_z, and sens = -J_y^{-1} J_z (implicit-function theorem). Used by
//  the dual oracle tests/ladruno_hs_dual_check.cpp for the hand sens matrices and,
//  for the corner regimes, by the optional production sens (HSParams::corner_sens).
//  The solvers below do not call them (regimes 1-3 and the tension corner keep their
//  hand-coded residuals and Jacobians); the oracle ties each one to its solver by
//  checking that it vanishes at the solver's converged y.

// Regime 1 (shear hardening), y = (p, q):
//   R0 = p - p_tr - Ke sin(psi_m) dgam,  R1 = Phi_s(p, q) - gamma_p_n - dgam,
//   dgam = c_gam(k1, sin psi_m(p, q)) (q_tr - q) / (3 Ge).
template <class T>
inline void eval_regime1_residuals(
    const HSParams& p,
    const typename hs_nd<T>::type& p_v, const typename hs_nd<T>::type& q_v,
    const typename hs_nd<T>::type& p_tr, const typename hs_nd<T>::type& q_tr,
    const typename hs_nd<T>::type& k3, const typename hs_nd<T>::type& Theta_sig,
    const typename hs_nd<T>::type& k1,
    const typename hs_nd<T>::type& Ke, const typename hs_nd<T>::type& Ge,
    double gamma_p_n, double void_ratio,
    T& R0, T& R1, T& dgam) {
  T s_psim = T(0.0), d1 = T(0.0), d2 = T(0.0);
  rowe_dilatancy<T>(p, p_v, q_v, void_ratio, s_psim, d1, d2, k3, Theta_sig);
  T Phi_s = T(0.0);
  phi_shear<T>(p, p_v, q_v, Phi_s, d1, d2, k3, Theta_sig);
  T cg = T(0.0), dc1 = T(0.0), dc2 = T(0.0);
  gamma_factor<T>(k1, T(0.0), s_psim, cg, dc1, dc2);
  T e  = (q_tr - q_v) / (3.0 * Ge);
  dgam = cg * e;
  R0   = p_v - p_tr - Ke * s_psim * dgam;
  R1   = Phi_s - gamma_p_n - dgam;
}

// Regime 2 (failure line), y = (p, q), constant sin(psi) (0 above e_max):
//   R0 = p - p_tr - Ke sin(psi) dgam,  R1 = Theta q - M_c (p + a),
//   dgam = (q_tr - q) / (g Ge),  g = 3 / c_gam(k1, sin psi).
template <class T>
inline void eval_regime2_residuals(
    const HSParams& p,
    const typename hs_nd<T>::type& p_v, const typename hs_nd<T>::type& q_v,
    const typename hs_nd<T>::type& p_tr, const typename hs_nd<T>::type& q_tr,
    const typename hs_nd<T>::type& Theta, const typename hs_nd<T>::type& k1,
    const typename hs_nd<T>::type& Ke, const typename hs_nd<T>::type& Ge,
    double void_ratio,
    T& R0, T& R1) {
  double s_psi = (p.emax > 0.0 && void_ratio >= p.emax && p.sin_psi > 0.0) ? 0.0 : p.sin_psi;
  T cg = T(0.0), dc1 = T(0.0), dc2 = T(0.0);
  gamma_factor<T>(k1, T(0.0), T(s_psi), cg, dc1, dc2);
  T g    = 3.0 / cg;
  T dgam = (q_tr - q_v) / (g * Ge);
  R0     = p_v - p_tr - Ke * s_psi * dgam;
  R1     = Theta * q_v - p.M_c * (p_v + p.a_apex);
}

// Regime 3 (associative cap), y = (p, q):
//   R0 = q - q_tr p_hat / (p_hat + c_q deps_v^pc),  R1 = q^2/alpha^2 + p_hat^2 - pp_hat^2,
//   deps_v^pc = (p_tr - p) / Ke,  c_q = 3 Ge / alpha^2,  pp from cap_pp_and_deriv.
template <class T>
inline void eval_regime3_residuals(
    const HSParams& p,
    const typename hs_nd<T>::type& p_v, const typename hs_nd<T>::type& q_v,
    const typename hs_nd<T>::type& p_tr, const typename hs_nd<T>::type& q_tr,
    const typename hs_nd<T>::type& Ke, const typename hs_nd<T>::type& Ge,
    double p_p_n,
    T& R0, T& R1, T& pp_new) {
  double alpha2 = p.alpha_cap * p.alpha_cap;
  T deps_pos    = hs_max(0.0, (p_tr - p_v) / Ke);
  T p_hat       = hs_max(p.p_min, p_v + p.a_apex);
  T dpp         = T(0.0);
  cap_pp_and_deriv<T>(p, p_p_n, deps_pos, pp_new, dpp);
  T pp_hat = pp_new + p.a_apex;
  T c_q    = (3.0 * Ge) / alpha2;
  R0       = q_v - q_tr * p_hat / (p_hat + c_q * deps_pos);
  R1       = (q_v * q_v) / alpha2 + p_hat * p_hat - pp_hat * pp_hat;
}

// Tension corner above the apex, shear-root mode, y = q (p = p_cut fixed):
//   R = Phi_s(p_cut, q) - gamma_p_n - c_gam(k1, sin psi_m(p_cut, q)) (q_tr - q) / (3 Ge).
template <class T>
inline void eval_tension_residual(
    const HSParams& p, double p_cut,
    const typename hs_nd<T>::type& q, const typename hs_nd<T>::type& q_tr,
    const typename hs_nd<T>::type& k3, const typename hs_nd<T>::type& Theta_sig,
    const typename hs_nd<T>::type& k1, const typename hs_nd<T>::type& Ge,
    double gamma_p_n, double void_ratio,
    T& R) {
  T Phi = T(0.0), d1 = T(0.0), d2 = T(0.0);
  phi_shear<T>(p, T(p_cut), q, Phi, d1, d2, k3, Theta_sig);
  T sp = T(0.0);
  rowe_dilatancy<T>(p, T(p_cut), q, void_ratio, sp, d1, d2, k3, Theta_sig);
  T cg = T(0.0), dc1 = T(0.0), dc2 = T(0.0);
  gamma_factor<T>(k1, T(0.0), sp, cg, dc1, dc2);
  R = Phi - gamma_p_n - cg * ((q_tr - q) / (3.0 * Ge));
}

// ---------------------------------------------------------------------------
//  Regime 1: Single-Surface Hyperbolic Shear Hardening (f^s = 0, q_tilde < q_f)
// ---------------------------------------------------------------------------
inline bool solve_regime1_shear(
    const HSParams& p,
    double p_tr, double q_tr,
    double Theta, double k3, double dk3_dx, double Theta_sig, double dTheta_sig_dx,
    double k1, double dk1_dx,
    double Ke, double Ge, double gamma_p_n, double void_ratio,
    double& p_out, double& q_out, double& dgam_out, double sens[2][4]) {
  // Unknowns (p, q). With e = (q_tr - q) / (3 Ge) the plastic deviatoric strain and
  // dgam = c_gam(x, sin psi_m(p, q)) * e the PLAXIS plastic shear strain increment:
  //   R0 = p - p_tr - Ke sin psi_m dgam,   R1 = Phi_s(p, q) - gamma_p_n - dgam.
  double inv_3Ge    = 1.0 / (3.0 * Ge);
  double p_min_val  = p.p_min - p.a_apex;
  double p_cur      = std::max(1.0001 * p.p_min - p.a_apex, p_tr);
  double q_max_fail = p.M_c * std::max(p.p_min, p_cur + p.a_apex) / Theta;
  double q_cur      = std::min(q_tr, 0.98 * q_max_fail);
  double c_max = 0.0, dc_tmp = 0.0, dcs_tmp = 0.0;
  gamma_factor(k1, dk1_dx, std::max(0.0, p.sin_psi), c_max, dc_tmp, dcs_tmp);

  // Residuals and their partial derivatives at (p, q):
  struct R1Eval {
    double R0, R1, dgam, s_psim;
    double J[2][2];
    double Jtr[2][4];
  };
  auto eval = [&](double p_v, double q_v, R1Eval& o) {
    double s_psim = 0.0, dspsi_dp = 0.0, dspsi_dq = 0.0, dspsi_dx = 0.0;
    rowe_dilatancy(p, p_v, q_v, void_ratio, s_psim, dspsi_dp, dspsi_dq,
                   k3, Theta_sig, dk3_dx, dTheta_sig_dx, &dspsi_dx);
    double Phi_s = 0.0, dPhi_dp = 0.0, dPhi_dq = 0.0, dPhi_dx = 0.0;
    phi_shear(p, p_v, q_v, Phi_s, dPhi_dp, dPhi_dq,
              k3, Theta_sig, dk3_dx, dTheta_sig_dx, &dPhi_dx);
    double cg = 0.0, dcg_dx = 0.0, dcg_ds = 0.0;
    gamma_factor(k1, dk1_dx, s_psim, cg, dcg_dx, dcg_ds);
    double e      = inv_3Ge * (q_tr - q_v);
    double dgam   = cg * e;
    double dg_dp  = e * dcg_ds * dspsi_dp;
    double dg_dq  = -cg * inv_3Ge + e * dcg_ds * dspsi_dq;
    double dg_dx  = e * (dcg_dx + dcg_ds * dspsi_dx);
    double dg_dqt = cg * inv_3Ge;
    o.R0 = p_v - p_tr - Ke * s_psim * dgam;
    o.R1 = Phi_s - gamma_p_n - dgam;
    o.dgam = dgam;
    o.s_psim = s_psim;
    o.J[0][0] = 1.0 - Ke * (dspsi_dp * dgam + s_psim * dg_dp);
    o.J[0][1] = -Ke * (dspsi_dq * dgam + s_psim * dg_dq);
    o.J[1][0] = dPhi_dp - dg_dp;
    o.J[1][1] = dPhi_dq - dg_dq;
    // d/d(p_tr, q_tr, x, Ge); Ke * dgam is independent of Ge (Ke = (Kur/Gur) Ge, e ~ 1/Ge).
    o.Jtr[0][0] = -1.0;
    o.Jtr[0][1] = -Ke * s_psim * dg_dqt;
    o.Jtr[0][2] = -Ke * (dspsi_dx * dgam + s_psim * dg_dx);
    o.Jtr[0][3] = 0.0;
    o.Jtr[1][0] = 0.0;
    o.Jtr[1][1] = -dg_dqt;
    o.Jtr[1][2] = dPhi_dx - dg_dx;
    o.Jtr[1][3] = dgam / Ge;
  };

  auto finalize_sens = [&](double p_sol, double q_sol) -> bool {
    R1Eval o;
    eval(p_sol, q_sol, o);
    if (o.dgam < -1.0e-12) return false;
    if ((Theta * q_sol) > p.M_c * (p_sol + p.a_apex) + 1.0e-10) return false;
    if (!solve_2x4_neg(o.J, o.Jtr, sens)) return false;
    p_out    = p_sol;
    q_out    = q_sol;
    dgam_out = std::max(0.0, o.dgam);
    return true;
  };

  for (int iter = 0; iter < 45; ++iter) {
    double p_hat = p_cur + p.a_apex;
    if (p_hat <= 0.5 * p.p_min) {
      break;
    }
    R1Eval o;
    eval(p_cur, q_cur, o);
    if (std::max(std::abs(o.R0) / std::max(1.0, p.p_ref), std::abs(o.R1)) < 1.0e-13) {
      if (finalize_sens(p_cur, q_cur)) return true;
      break;
    }
    double det = o.J[0][0] * o.J[1][1] - o.J[0][1] * o.J[1][0];
    if (std::abs(det) < 1.0e-30) break;
    double dp = -( o.J[1][1] * o.R0 - o.J[0][1] * o.R1) / det;
    double dq = -(-o.J[1][0] * o.R0 + o.J[0][0] * o.R1) / det;

    double alpha_ls = 1.0;
    bool accepted   = false;
    for (int ls = 0; ls < 12; ++ls) {
      double p_next = p_cur + alpha_ls * dp;
      double q_next = std::max(0.0, std::min(q_tr, q_cur + alpha_ls * dq));
      if ((p_next + p.a_apex) > 0.99 * p.p_min &&
          (Theta * q_next) < 1.00001 * p.M_c * std::max(p.p_min, p_next + p.a_apex)) {
        p_cur    = p_next;
        q_cur    = q_next;
        accepted = true;
        break;
      }
      alpha_ls *= 0.5;
    }
    if (!accepted) break;
  }

  // 1D bracketed Newton-bisection fallback on q in [0, q_tr]:
  auto solve_p_for_q = [&](double q_val) -> double {
    double e     = inv_3Ge * (q_tr - q_val);
    double p_lo  = p_min_val;
    double p_hi  = std::max(p_lo, p_tr + Ke * std::max(0.0, p.sin_psi) * c_max * e);
    double p_est = std::max(p_lo, std::min(p_hi, p_tr));
    for (int it = 0; it < 35; ++it) {
      double s_psim = 0.0, dspsi_dp = 0.0, dspsi_dq = 0.0;
      rowe_dilatancy(p, p_est, q_val, void_ratio, s_psim, dspsi_dp, dspsi_dq, k3, Theta_sig);
      double cg = 0.0, dcg_dx = 0.0, dcg_ds = 0.0;
      gamma_factor(k1, dk1_dx, s_psim, cg, dcg_dx, dcg_ds);
      double r0 = p_est - p_tr - Ke * s_psim * cg * e;
      if (std::abs(r0) / std::max(1.0, p.p_ref) < 1.0e-14) break;
      if (r0 > 0.0) p_hi = std::min(p_hi, p_est);
      else          p_lo = std::max(p_lo, p_est);
      double dr0 = 1.0 - Ke * e * dspsi_dp * (cg + s_psim * dcg_ds);
      double pn  = (std::abs(dr0) > 1.0e-30) ? (p_est - r0 / dr0) : 0.5 * (p_lo + p_hi);
      p_est      = (pn > p_lo && pn < p_hi) ? pn : 0.5 * (p_lo + p_hi);
    }
    return p_est;
  };

  auto eval_r1_at_q = [&](double q_val, double& p_sol) -> double {
    p_sol = solve_p_for_q(q_val);
    R1Eval o;
    eval(p_sol, q_val, o);
    return o.R1;
  };

  // Find upper bound q_hi <= q_tr such that Theta * q_hi <= M_c * (p(q_hi) + a_apex):
  double q_lo = 0.0, q_hi = q_tr, p_hi_sol = p_tr;
  double p_at_tr = solve_p_for_q(q_tr);
  if (Theta * q_tr > p.M_c * (p_at_tr + p.a_apex)) {
    double ql = 0.0, qh = q_tr;
    for (int it = 0; it < 35; ++it) {
      double qm = 0.5 * (ql + qh);
      double pm = solve_p_for_q(qm);
      if (Theta * qm <= p.M_c * (pm + p.a_apex)) ql = qm;
      else                                       qh = qm;
    }
    q_hi = ql;
  }
  double r1_hi = eval_r1_at_q(q_hi, p_hi_sol);
  if (r1_hi < -1.0e-13) return false;
  if (std::abs(r1_hi) < 1.0e-13) return finalize_sens(p_hi_sol, q_hi);

  double p_lo_sol = p_tr;
  double r1_lo    = eval_r1_at_q(q_lo, p_lo_sol);
  if (r1_lo > 1.0e-13) return false;

  double q_est = 0.5 * (q_lo + q_hi), p_est = p_hi_sol;
  for (int it = 0; it < 50; ++it) {
    double r1 = eval_r1_at_q(q_est, p_est);
    if (std::abs(r1) < 1.0e-13) {
      return finalize_sens(p_est, q_est);
    }
    if (r1 > 0.0) { q_hi = q_est; r1_hi = r1; }
    else          { q_lo = q_est; r1_lo = r1; }
    double q_sec = (std::abs(r1_hi - r1_lo) > 1.0e-30)
                       ? (q_lo - r1_lo * (q_hi - q_lo) / (r1_hi - r1_lo))
                       : 0.5 * (q_lo + q_hi);
    q_est = (q_sec > q_lo + 0.05 * (q_hi - q_lo) && q_sec < q_hi - 0.05 * (q_hi - q_lo))
                ? q_sec
                : 0.5 * (q_lo + q_hi);
  }
  return false;
}

// ---------------------------------------------------------------------------
//  Regime 2: Ultimate Failure Truncation (f^f = 0 only)
// ---------------------------------------------------------------------------
inline bool solve_regime2_failure(
    const HSParams& p,
    double p_tr, double q_tr, double Theta, double dTheta_dx,
    double k1, double dk1_dx,
    double Ke, double Ge, double void_ratio,
    double& p_out, double& q_out, double& dgam_out, double sens[2][4]) {
  double s_psi = (p.emax > 0.0 && void_ratio >= p.emax && p.sin_psi > 0.0) ? 0.0 : p.sin_psi;
  // q = q_tr - 3 Ge d(eps_q^p) = q_tr - g Ge dgam with g = 3 / c_gam (= 1.5 in TXC, psi = 0).
  double cg = 0.0, dcg_dx = 0.0, dcg_ds = 0.0;
  gamma_factor(k1, dk1_dx, s_psi, cg, dcg_dx, dcg_ds);
  double g     = 3.0 / cg;
  double dg_dx = -3.0 * dcg_dx / (cg * cg);
  double denom = g * Ge * Theta + p.M_c * Ke * s_psi;
  double dgam  = (Theta * q_tr - p.M_c * (p_tr + p.a_apex)) / denom;
  if (dgam < -1.0e-12) return false;
  dgam  = std::max(0.0, dgam);
  p_out = p_tr + Ke * s_psi * dgam;
  q_out = std::max(0.0, q_tr - g * Ge * dgam);
  if ((p_out + p.a_apex) <= p.p_min) return false;
  dgam_out = dgam;

  double ddgam_dptr = -p.M_c / denom;
  double ddgam_dqtr = Theta / denom;
  double ddgam_dx   = (dTheta_dx * (q_tr - g * Ge * dgam) - dgam * Ge * Theta * dg_dx) / denom;

  // Since Ke = (Kur_ref / Gur_ref) * Ge, both Ke*dgam and Ge*dgam are independent of Ge
  // at fixed (p_tr, q_tr, Theta), so sens[0][3] = sens[1][3] = 0.0.
  sens[0][0] = 1.0 + Ke * s_psi * ddgam_dptr;
  sens[0][1] = Ke * s_psi * ddgam_dqtr;
  sens[0][2] = Ke * s_psi * ddgam_dx;
  sens[0][3] = 0.0;

  sens[1][0] = -g * Ge * ddgam_dptr;
  sens[1][1] = 1.0 - g * Ge * ddgam_dqtr;
  sens[1][2] = -Ge * (dg_dx * dgam + g * ddgam_dx);
  sens[1][3] = 0.0;
  return true;
}

// ---------------------------------------------------------------------------
//  Regime 3: Elliptical Volumetric Cap Only (f^c = 0 only, Associative)
// ---------------------------------------------------------------------------
inline bool solve_regime3_cap(
    const HSParams& p,
    double p_tr, double q_tr, double Theta, double dTheta_dx,
    double Ke, double Ge, double p_p_n,
    double& p_out, double& q_out, double& pp_out, double sens[2][4]) {
  (void)Theta;
  (void)dTheta_dx;
  double p_lo   = p.p_min - p.a_apex;
  double p_hi   = p_tr;
  double p_cur  = std::max(p_lo, std::min(p_tr, p_p_n));
  double alpha2 = p.alpha_cap * p.alpha_cap;
  double c_q    = (3.0 * Ge) / alpha2;

  double p_scale = std::max(p.p_hat_ref, std::max(p_p_n + p.a_apex, p_tr + p.a_apex));
  double scale_c = p_scale * p_scale;

  for (int iter = 0; iter < 50; ++iter) {
    double deps_v_pc = (p_tr - p_cur) / Ke;
    if (deps_v_pc < -1.0e-12) return false;
    double deps_pos = std::max(0.0, deps_v_pc);
    double p_hat    = std::max(p.p_min, p_cur + p.a_apex);

    double pp_new = p_p_n, dpp_ddeps = 0.0;
    cap_pp_and_deriv(p, p_p_n, deps_pos, pp_new, dpp_ddeps);
    double pp_hat = pp_new + p.a_apex;

    // Note: Since Ke = (Kur_ref / Gur_ref) * Ge, c_q * deps_pos = (3*Ge/(Ke*alpha^2))*(p_tr - p_cur)
    // is independent of Ge, while d(deps_pos)/dGe = -deps_pos / Ge in the cap hardening law.
    double denom_q = p_hat + c_q * deps_pos;
    double q_cur   = q_tr * p_hat / denom_q;
    double dq_dp   = q_tr * c_q * (p_tr + p.a_apex) / (Ke * denom_q * denom_q);
    double dq_dptr = -q_tr * p_hat * c_q / (Ke * denom_q * denom_q);
    double dq_dqtr = p_hat / denom_q;
    double dq_dGe  = 0.0;

    double R = (q_cur * q_cur) / alpha2 + p_hat * p_hat - pp_hat * pp_hat;
    double dR_dp = (2.0 * q_cur / alpha2) * dq_dp
                 + 2.0 * p_hat
                 + (2.0 * pp_hat / Ke) * dpp_ddeps;

    if (std::abs(R) / scale_c < 1.0e-13 ||
        (std::abs(p_hi - p_lo) <= 1.0e-14 * std::max(1.0, std::abs(p_cur)) && std::abs(R) / scale_c < 1.0e-9)) {
      double dR_dptr = (2.0 * q_cur / alpha2) * dq_dptr - (2.0 * pp_hat / Ke) * dpp_ddeps;
      double dR_dqtr = (2.0 * q_cur / alpha2) * dq_dqtr;
      double dR_dGe  = (2.0 * q_cur / alpha2) * dq_dGe
                     + (2.0 * pp_hat * deps_pos / Ge) * dpp_ddeps;

      sens[0][0] = -dR_dptr / dR_dp;
      sens[0][1] = -dR_dqtr / dR_dp;
      sens[0][2] = 0.0;
      sens[0][3] = -dR_dGe  / dR_dp;

      sens[1][0] = dq_dptr + dq_dp * sens[0][0];
      sens[1][1] = dq_dqtr + dq_dp * sens[0][1];
      sens[1][2] = 0.0;
      sens[1][3] = dq_dGe  + dq_dp * sens[0][3];

      p_out  = p_cur;
      q_out  = q_cur;
      pp_out = pp_new;
      return true;
    }

    if (R > 0.0) {
      p_hi = std::min(p_hi, p_cur);
    } else {
      p_lo = std::max(p_lo, p_cur);
    }
    if (std::abs(dR_dp) < 1.0e-30) return false;
    double p_next = p_cur - R / dR_dp;
    if (p_next <= p_lo || p_next >= p_hi) {
      p_cur = 0.5 * (p_lo + p_hi);
    } else {
      p_cur = p_next;
    }
  }
  return false;
}

// ---------------------------------------------------------------------------
//  Regime 4: Two-Surface Corner Return Map (Shear/Failure + Cap Active)
// ---------------------------------------------------------------------------
template <class T>
inline void eval_regime4_residuals(
    const HSParams& p,
    const typename hs_nd<T>::type& p_val, const typename hs_nd<T>::type& q_val,
    const typename hs_nd<T>::type& p_tr_v, const typename hs_nd<T>::type& q_tr_v,
    const typename hs_nd<T>::type& Th_v, const typename hs_nd<T>::type& k3_v,
    const typename hs_nd<T>::type& Th_sig_v, const typename hs_nd<T>::type& k1_v,
    const typename hs_nd<T>::type& Ke_v, const typename hs_nd<T>::type& Ge_v,
    double gamma_p_n, double p_p_n, double void_ratio, bool failure_mode,
    T& R0, T& R1, T& dgam_p, T& deps_v_pc, T& pp_new, bool cap_active = false) {
  double alpha2 = p.alpha_cap * p.alpha_cap;
  T p_hat       = hs_max(p.p_min, p_val + p.a_apex);
  T q_tilde     = Th_v * q_val;
  T deps_v_p    = (p_tr_v - p_val) / Ke_v;
  T deps_q_p    = (q_tr_v - q_val) / (3.0 * Ge_v);

  T s_psim = T(0.0), d1 = T(0.0), d2 = T(0.0);
  if (failure_mode) {
    s_psim = T((p.emax > 0.0 && void_ratio >= p.emax && p.sin_psi > 0.0) ? 0.0 : p.sin_psi);
  } else {
    rowe_dilatancy<T>(p, p_val, q_val, void_ratio, s_psim, d1, d2, k3_v, Th_sig_v);
  }

  T k_cap = q_val / (alpha2 * p_hat);
  // d(eps_q^p) = dgam / c_gam + k_cap d(eps_v^pc), d(eps_v^p) = -s_psim dgam + d(eps_v^pc)
  // (PLAXIS gamma^p, see gamma_factor). s_psim >= 0 and k_cap >= 0, so the shear and cap
  // flow directions are never parallel and denom >= 1 / c_gam > 0.
  T c_gam = T(0.0), dc_dx_u = T(0.0), dc_ds_u = T(0.0);
  gamma_factor<T>(k1_v, T(0.0), s_psim, c_gam, dc_dx_u, dc_ds_u);
  T denom   = 1.0 / c_gam + k_cap * s_psim;
  dgam_p    = (deps_q_p - k_cap * deps_v_p) / denom;
  deps_v_pc = deps_v_p + s_psim * dgam_p;

  T dpp_ddeps = T(0.0);
  // cap_active (the dual sens pass only): the corner regimes ARE the cap-active branch;
  // finalize_r4_sens accepts a converged deps_v^pc >= -1e-10, and at a round-off negative
  // value max(0, .) would otherwise differentiate the inactive branch (WP-268 review m1)
  if (cap_active) cap_pp_and_deriv<T>(p, p_p_n, deps_v_pc, pp_new, dpp_ddeps, true);
  else            cap_pp_and_deriv<T>(p, p_p_n, hs_max(0.0, deps_v_pc), pp_new, dpp_ddeps);
  T pp_hat = pp_new + p.a_apex;

  if (failure_mode) {
    R0 = q_tilde - p.M_c * p_hat;
  } else {
    T Phi_s = T(0.0);
    phi_shear<T>(p, p_val, q_val, Phi_s, d1, d2, k3_v, Th_sig_v);
    R0 = Phi_s - gamma_p_n - dgam_p;
  }
  R1 = (q_val * q_val) / alpha2 + p_hat * p_hat - pp_hat * pp_hat;
}

// Corner-regime sens (2x4) by one Dual<6> pass on eval_regime4_residuals at the
// converged (p, q): directions 0,1 = (p, q), 2..5 = (p_tr, q_tr, x, Ge). Exact up to
// round-off; replaces the central difference of finalize_r4_sens when
// p.corner_sens == CORNER_SENS_DUAL. Touches the tangent only, never the stress.
inline bool regime4_sens_dual(
    const HSParams& p, double p_sol, double q_sol, double p_tr, double q_tr,
    double Theta, double dTheta_dx, double k3, double dk3_dx, double Theta_sig, double dTheta_sig_dx,
    double k1, double dk1_dx, double Ke, double Ge,
    double gamma_p_n, double p_p_n, double void_ratio, bool failure_mode, double sens[2][4]) {
  typedef ladruno_dual::Dual<6> D6;
  D6 pv  = D6::variable(p_sol, 0), qv = D6::variable(q_sol, 1);
  D6 ptr = D6::variable(p_tr, 2), qtr = D6::variable(q_tr, 3);
  D6 Th(Theta), k3d(k3), Thsd(Theta_sig), k1d(k1);
  Th.d[4] = dTheta_dx; k3d.d[4] = dk3_dx; Thsd.d[4] = dTheta_sig_dx; k1d.d[4] = dk1_dx;
  D6 Ged = D6::variable(Ge, 5);
  D6 Ked(Ke);
  Ked.d[5] = p.Kur_ref / p.Gur_ref;
  D6 R0, R1, dg, dv, pp;
  eval_regime4_residuals<D6>(p, pv, qv, ptr, qtr, Th, k3d, Thsd, k1d, Ked, Ged,
                             gamma_p_n, p_p_n, void_ratio, failure_mode, R0, R1, dg, dv, pp, true);
  double J_y[2][2]  = {{R0.d[0], R0.d[1]}, {R1.d[0], R1.d[1]}};
  double J_tr[2][4] = {{R0.d[2], R0.d[3], R0.d[4], R0.d[5]}, {R1.d[2], R1.d[3], R1.d[4], R1.d[5]}};
  for (int r = 0; r < 2; ++r) {
    if (!std::isfinite(J_y[r][0]) || !std::isfinite(J_y[r][1])) return false;
    for (int c = 0; c < 4; ++c)
      if (!std::isfinite(J_tr[r][c])) return false;
  }
  return solve_2x4_neg(J_y, J_tr, sens);
}

inline bool solve_regime4_corner(
    const HSParams& p,
    double p_tr, double q_tr,
    double Theta, double dTheta_dx, double k3, double dk3_dx, double Theta_sig, double dTheta_sig_dx,
    double k1, double dk1_dx,
    double Ke, double Ge, double gamma_p_n, double p_p_n, double void_ratio,
    bool failure_mode,
    double& p_out, double& q_out, double& dgam_s_out, double& pp_out, double sens[2][4],
    bool force_1d_fallback = false) {
  double p_cur    = std::max(p.p_min - p.a_apex, std::min(p_tr, std::max(p_p_n, 0.7 * p_tr)));
  double q_cur    = failure_mode
                        ? (p.M_c * std::max(p.p_min, p_cur + p.a_apex) / Theta)
                        : std::min(q_tr, 0.8 * p.M_c * std::max(p.p_min, p_cur + p.a_apex) / Theta);
  double kappa_KG = p.Kur_ref / p.Gur_ref;
  double p_scale  = std::max(p.p_hat_ref, std::max(p_p_n + p.a_apex, p_tr + p.a_apex));
  double scale0   = failure_mode ? std::max(1.0, p_scale) : 1.0;
  double scale1   = p_scale * p_scale;
  double c_max = 0.0, dcm_dx = 0.0, dcm_ds = 0.0;
  gamma_factor(k1, dk1_dx, std::max(0.0, p.sin_psi), c_max, dcm_dx, dcm_ds);

  auto finalize_r4_sens = [&](double p_sol, double q_sol, double dgam_p, double deps_v_pc, double pp_new) -> bool {
    if (dgam_p < -1.0e-10 || deps_v_pc < -1.0e-10) return false;
    if (!failure_mode && (Theta * q_sol) > p.M_c * (p_sol + p.a_apex) + 1.0e-10) return false;
    if (p.corner_sens == CORNER_SENS_DUAL) {
      // WP-268: exact IFT sens by one Dual<6> pass (tangent only; the stress is unchanged).
      if (!regime4_sens_dual(p, p_sol, q_sol, p_tr, q_tr, Theta, dTheta_dx, k3, dk3_dx,
                             Theta_sig, dTheta_sig_dx, k1, dk1_dx, Ke, Ge,
                             gamma_p_n, p_p_n, void_ratio, failure_mode, sens)) return false;
      p_out      = p_sol;
      q_out      = q_sol;
      dgam_s_out = std::max(0.0, dgam_p);
      pp_out     = pp_new;
      return true;
    }
    double J_y[2][2]  = {{0.0, 0.0}, {0.0, 0.0}};
    double J_tr[2][4] = {{0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0}};
    double hp  = std::max(1.0e-8, 1.0e-8 * std::abs(p_sol));
    double hq  = std::max(1.0e-8, 1.0e-8 * std::max(1.0, std::abs(q_sol)));
    double hx  = 1.0e-8;
    double hge = std::max(1.0e-6, 1.0e-8 * Ge);
    double r0p, r1p, r0m, r1m, g_tmp, e_tmp, pp_tmp;

    eval_regime4_residuals(p, p_sol + hp, q_sol, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0p, r1p, g_tmp, e_tmp, pp_tmp);
    eval_regime4_residuals(p, p_sol - hp, q_sol, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0m, r1m, g_tmp, e_tmp, pp_tmp);
    J_y[0][0] = (r0p - r0m) / (2.0 * hp);
    J_y[1][0] = (r1p - r1m) / (2.0 * hp);

    eval_regime4_residuals(p, p_sol, q_sol + hq, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0p, r1p, g_tmp, e_tmp, pp_tmp);
    eval_regime4_residuals(p, p_sol, q_sol - hq, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0m, r1m, g_tmp, e_tmp, pp_tmp);
    J_y[0][1] = (r0p - r0m) / (2.0 * hq);
    J_y[1][1] = (r1p - r1m) / (2.0 * hq);

    eval_regime4_residuals(p, p_sol, q_sol, p_tr + hp, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0p, r1p, g_tmp, e_tmp, pp_tmp);
    eval_regime4_residuals(p, p_sol, q_sol, p_tr - hp, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0m, r1m, g_tmp, e_tmp, pp_tmp);
    J_tr[0][0] = (r0p - r0m) / (2.0 * hp);
    J_tr[1][0] = (r1p - r1m) / (2.0 * hp);

    eval_regime4_residuals(p, p_sol, q_sol, p_tr, q_tr + hq, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0p, r1p, g_tmp, e_tmp, pp_tmp);
    eval_regime4_residuals(p, p_sol, q_sol, p_tr, q_tr - hq, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0m, r1m, g_tmp, e_tmp, pp_tmp);
    J_tr[0][1] = (r0p - r0m) / (2.0 * hq);
    J_tr[1][1] = (r1p - r1m) / (2.0 * hq);

    eval_regime4_residuals(p, p_sol, q_sol, p_tr, q_tr, Theta + hx * dTheta_dx, k3 + hx * dk3_dx, Theta_sig + hx * dTheta_sig_dx, k1 + hx * dk1_dx, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0p, r1p, g_tmp, e_tmp, pp_tmp);
    eval_regime4_residuals(p, p_sol, q_sol, p_tr, q_tr, Theta - hx * dTheta_dx, k3 - hx * dk3_dx, Theta_sig - hx * dTheta_sig_dx, k1 - hx * dk1_dx, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0m, r1m, g_tmp, e_tmp, pp_tmp);
    J_tr[0][2] = (r0p - r0m) / (2.0 * hx);
    J_tr[1][2] = (r1p - r1m) / (2.0 * hx);

    eval_regime4_residuals(p, p_sol, q_sol, p_tr, q_tr, Theta, k3, Theta_sig, k1, kappa_KG * (Ge + hge), Ge + hge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0p, r1p, g_tmp, e_tmp, pp_tmp);
    eval_regime4_residuals(p, p_sol, q_sol, p_tr, q_tr, Theta, k3, Theta_sig, k1, kappa_KG * (Ge - hge), Ge - hge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0m, r1m, g_tmp, e_tmp, pp_tmp);
    J_tr[0][3] = (r0p - r0m) / (2.0 * hge);
    J_tr[1][3] = (r1p - r1m) / (2.0 * hge);

    if (!solve_2x4_neg(J_y, J_tr, sens)) return false;
    p_out      = p_sol;
    q_out      = q_sol;
    dgam_s_out = std::max(0.0, dgam_p);
    pp_out     = pp_new;
    return true;
  };

  for (int iter = 0; !force_1d_fallback && iter < 40; ++iter) {
    double R0 = 0.0, R1 = 0.0, dgam_p = 0.0, deps_v_pc = 0.0, pp_new = p_p_n;
    eval_regime4_residuals(p, p_cur, q_cur, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge,
                           gamma_p_n, p_p_n, void_ratio, failure_mode,
                           R0, R1, dgam_p, deps_v_pc, pp_new);

    if (std::max(std::abs(R0) / scale0, std::abs(R1) / scale1) < 1.0e-12) {
      if (finalize_r4_sens(p_cur, q_cur, dgam_p, deps_v_pc, pp_new)) return true;
      break;
    }

    double hp = std::max(1.0e-7, 1.0e-7 * std::abs(p_cur));
    double hq = std::max(1.0e-7, 1.0e-7 * std::max(1.0, std::abs(q_cur)));
    double r0p, r1p, r0m, r1m, g_tmp, e_tmp, pp_tmp;
    eval_regime4_residuals(p, p_cur + hp, q_cur, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0p, r1p, g_tmp, e_tmp, pp_tmp);
    eval_regime4_residuals(p, p_cur - hp, q_cur, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0m, r1m, g_tmp, e_tmp, pp_tmp);
    double J00 = (r0p - r0m) / (2.0 * hp);
    double J10 = (r1p - r1m) / (2.0 * hp);

    eval_regime4_residuals(p, p_cur, q_cur + hq, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0p, r1p, g_tmp, e_tmp, pp_tmp);
    eval_regime4_residuals(p, p_cur, q_cur - hq, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge, gamma_p_n, p_p_n, void_ratio, failure_mode, r0m, r1m, g_tmp, e_tmp, pp_tmp);
    double J01 = (r0p - r0m) / (2.0 * hq);
    double J11 = (r1p - r1m) / (2.0 * hq);

    double det = J00 * J11 - J01 * J10;
    if (std::abs(det) < 1.0e-30) break;
    double dp = -( J11 * R0 - J01 * R1) / det;
    double dq = -(-J10 * R0 + J00 * R1) / det;

    double alpha_ls = 1.0;
    bool accepted   = false;
    for (int ls = 0; ls < 12; ++ls) {
      double p_next = p_cur + alpha_ls * dp;
      double q_next = std::max(0.0, q_cur + alpha_ls * dq);
      if ((p_next + p.a_apex) > 0.99 * p.p_min) {
        if (failure_mode || (Theta * q_next) < 1.00001 * p.M_c * std::max(p.p_min, p_next + p.a_apex)) {
          p_cur    = p_next;
          q_cur    = q_next;
          accepted = true;
          break;
        }
      }
      alpha_ls *= 0.5;
    }
    if (!accepted) break;
  }

  if (failure_mode) {
    // 1D bracketed root-finder along the exact failure line q(p) = (M_c / Theta) * (p + a_apex):
    double p_lo = p.p_min - p.a_apex;
    double p_hi = p_tr + Ke * std::max(0.0, p.sin_psi) * (c_max * q_tr / (3.0 * Ge));
    double R0_lo, R1_lo, dg_lo, dv_lo, pp_lo;
    double R0_hi, R1_hi, dg_hi, dv_hi, pp_hi;
    eval_regime4_residuals(p, p_lo, (p.M_c / Theta) * (p_lo + p.a_apex), p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge,
                           gamma_p_n, p_p_n, void_ratio, true, R0_lo, R1_lo, dg_lo, dv_lo, pp_lo);
    eval_regime4_residuals(p, p_hi, (p.M_c / Theta) * (p_hi + p.a_apex), p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge,
                           gamma_p_n, p_p_n, void_ratio, true, R0_hi, R1_hi, dg_hi, dv_hi, pp_hi);
    if (R1_lo <= 0.0 && R1_hi >= 0.0) {
      double p_est = 0.5 * (p_lo + p_hi);
      for (int it = 0; it < 50; ++it) {
        double q_est = (p.M_c / Theta) * (p_est + p.a_apex);
        double R0 = 0.0, R1 = 0.0, dgam_p = 0.0, deps_v_pc = 0.0, pp_new = p_p_n;
        eval_regime4_residuals(p, p_est, q_est, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge,
                               gamma_p_n, p_p_n, void_ratio, true, R0, R1, dgam_p, deps_v_pc, pp_new);
        double res_norm = std::max(std::abs(R0) / scale0, std::abs(R1) / scale1);
        if (res_norm < 1.0e-12 ||
            (std::abs(p_hi - p_lo) <= 1.0e-14 * std::max(1.0, std::abs(p_est)) && res_norm < 1.0e-9)) {
          return finalize_r4_sens(p_est, q_est, dgam_p, deps_v_pc, pp_new);
        }
        if (R1 > 0.0) { p_hi = p_est; R1_hi = R1; }
        else          { p_lo = p_est; R1_lo = R1; }
        p_est = 0.5 * (p_lo + p_hi);
      }
    }
  } else {
    // Nested 1D bracketed root-finder for REGIME_SHEAR_CAP (failure_mode == false):
    // For any candidate p in [p_min - a_apex, p_hi], R0(p, q) is strictly increasing in
    // q in [0, q_hi(p)] where q_hi(p) = min(q_tr, M_c * max(p_min, p + a_apex) / Theta).
    // An inner 60-step hybrid secant/bisection solver finds q*(p) uniquely, and an outer 60-step
    // hybrid secant/bisection solver solves R1(p, q*(p)) = 0 to < 1.0e-12.
    auto solve_q_for_p = [&](double p_val, double& q_sol, double& R0_out, double& R1_out,
                             double& dgam_out, double& deps_out, double& pp_out_v) {
      double p_hat_v = std::max(p.p_min, p_val + p.a_apex);
      double q_hi_v  = std::min(q_tr, (p.M_c / Theta) * p_hat_v);
      double q_lo_v  = 0.0;
      double r0_lo = 0.0, r1_lo = 0.0, dg_lo = 0.0, dv_lo = 0.0, pp_lo = p_p_n;
      eval_regime4_residuals(p, p_val, q_lo_v, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge,
                             gamma_p_n, p_p_n, void_ratio, false, r0_lo, r1_lo, dg_lo, dv_lo, pp_lo);
      double r0_hi = 0.0, r1_hi = 0.0, dg_hi = 0.0, dv_hi = 0.0, pp_hi = p_p_n;
      eval_regime4_residuals(p, p_val, q_hi_v, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge,
                             gamma_p_n, p_p_n, void_ratio, false, r0_hi, r1_hi, dg_hi, dv_hi, pp_hi);
      if (r0_hi <= 0.0) {
        q_sol    = q_hi_v;
        R0_out   = r0_hi;
        R1_out   = r1_hi;
        dgam_out = dg_hi;
        deps_out = dv_hi;
        pp_out_v = pp_hi;
        return;
      }
      if (r0_lo >= 0.0) {
        q_sol    = q_lo_v;
        R0_out   = r0_lo;
        R1_out   = r1_lo;
        dgam_out = dg_lo;
        deps_out = dv_lo;
        pp_out_v = pp_lo;
        return;
      }
      double q_m = 0.5 * (q_lo_v + q_hi_v);
      for (int it_q = 0; it_q < 60; ++it_q) {
        eval_regime4_residuals(p, p_val, q_m, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge,
                               gamma_p_n, p_p_n, void_ratio, false, R0_out, R1_out, dgam_out, deps_out, pp_out_v);
        if (std::abs(R0_out) / scale0 < 1.0e-14 || std::abs(q_hi_v - q_lo_v) <= 1.0e-14 * std::max(1.0, q_hi_v)) {
          q_sol = q_m;
          return;
        }
        if (R0_out > 0.0) { q_hi_v = q_m; r0_hi = R0_out; }
        else              { q_lo_v = q_m; r0_lo = R0_out; }
        if ((it_q % 2 == 0) && std::abs(r0_hi - r0_lo) > 1.0e-30) {
          double q_sec = q_lo_v - r0_lo * (q_hi_v - q_lo_v) / (r0_hi - r0_lo);
          q_m = (q_sec > q_lo_v + 0.05 * (q_hi_v - q_lo_v) && q_sec < q_hi_v - 0.05 * (q_hi_v - q_lo_v))
                    ? q_sec
                    : 0.5 * (q_lo_v + q_hi_v);
        } else {
          q_m = 0.5 * (q_lo_v + q_hi_v);
        }
      }
      eval_regime4_residuals(p, p_val, q_m, p_tr, q_tr, Theta, k3, Theta_sig, k1, Ke, Ge,
                             gamma_p_n, p_p_n, void_ratio, false, R0_out, R1_out, dgam_out, deps_out, pp_out_v);
      q_sol = q_m;
    };

    double p_lo = p.p_min - p.a_apex;
    double p_hi = p_tr + Ke * std::max(0.0, p.sin_psi) * (c_max * q_tr / (3.0 * Ge));
    double q_lo_s = 0.0, R0_lo = 0.0, R1_lo = 0.0, dg_lo = 0.0, dv_lo = 0.0, pp_lo = p_p_n;
    double q_hi_s = 0.0, R0_hi = 0.0, R1_hi = 0.0, dg_hi = 0.0, dv_hi = 0.0, pp_hi = p_p_n;
    solve_q_for_p(p_lo, q_lo_s, R0_lo, R1_lo, dg_lo, dv_lo, pp_lo);
    solve_q_for_p(p_hi, q_hi_s, R0_hi, R1_hi, dg_hi, dv_hi, pp_hi);
    if (R1_lo <= 0.0 && R1_hi >= 0.0) {
      double p_est = 0.5 * (p_lo + p_hi);
      for (int it_p = 0; it_p < 60; ++it_p) {
        double q_est = 0.0, R0 = 0.0, R1 = 0.0, dgam_p = 0.0, deps_v_pc = 0.0, pp_new = p_p_n;
        solve_q_for_p(p_est, q_est, R0, R1, dgam_p, deps_v_pc, pp_new);
        double res_norm = std::max(std::abs(R0) / scale0, std::abs(R1) / scale1);
        if (res_norm < 1.0e-12 ||
            (std::abs(p_hi - p_lo) <= 1.0e-14 * std::max(1.0, std::abs(p_est)) && res_norm < 1.0e-9)) {
          return finalize_r4_sens(p_est, q_est, dgam_p, deps_v_pc, pp_new);
        }
        if (R1 > 0.0) { p_hi = p_est; R1_hi = R1; }
        else          { p_lo = p_est; R1_lo = R1; }
        if ((it_p % 2 == 0) && std::abs(R1_hi - R1_lo) > 1.0e-30) {
          double p_sec = p_lo - R1_lo * (p_hi - p_lo) / (R1_hi - R1_lo);
          p_est = (p_sec > p_lo + 0.05 * (p_hi - p_lo) && p_sec < p_hi - 0.05 * (p_hi - p_lo))
                      ? p_sec
                      : 0.5 * (p_lo + p_hi);
        } else {
          p_est = 0.5 * (p_lo + p_hi);
        }
      }
    }
  }
  return false;
}

// ---------------------------------------------------------------------------
//  Tension-cutoff return (Surface 4 on the MEAN stress, p >= p_cut)
// ---------------------------------------------------------------------------
//  p is held at p_cut by the tension multiplier; q stays continuous with the cone
//  regimes: q = q_tr when (p_cut, q_tr) is inside the shear cone, the failure line
//  and the (non-hardening) cap; otherwise q solves the shear residual at p = p_cut,
//  R(q) = Phi_s(p_cut, q) - gamma_p_n - c_gam (q_tr - q) / (3 Ge) = 0, or sits on the
//  failure line / cap if those bind first. This is the single tension return, used above the
//  apex and at the floored apex p_cut = p_min - a alike (Ladruno WP-285 G07), where p_hat =
//  max(p_min, p_cut + a) = p_min keeps the disc q <= M_c p_min / Theta that the failure cone
//  admits there. Collapsing to the hydrostatic point (q = 0) instead was a stress jump of
//  ~M_c a_apex at p_tr = p_cut above the apex (WP-210 r4) and of O(q_tr) at the floored apex.
//  Returns false when the shear dilatancy alone lifts p back above p_cut
//  (lambda_t = (p_cut - p_tr)/Ke - sin(psi_m) dgamma < 0): the tension surface is then
//  not active and the ordinary regimes apply. sens rows: (p, q) wrt (p_tr, q_tr, x, Ge).
//  mode_out (Ladruno WP-285, G07 floor), written only on a true return: 0 q = q_tr, 1 shear root,
//  2 failure line, 3 cap. Modes 2 and 3 pin q as well as p (both independent of the trial), the
//  "fully detached" returns that get the tangent floor in return_map_3d_comp. q_lim_out (Ladruno
//  WP-285 part 3), written only on a true return: the q_lim = min(q_fail, q_cap) the mode test
//  compared q_tr with. It is exactly 0.0 when the cap has collapsed to the apex at p_cut (c' = 0
//  and p_p = p_min: the stress-free cohesionless point); mode 0 there means q_tr == 0 and every
//  q_tr > 0 is mode 3, so return_map_3d_comp floors that mode 0 too.
inline bool solve_tension_corner(
    const HSParams& p, double p_cut, double p_tr, double q_tr,
    double Theta, double dTheta_dx, double k3, double dk3_dx, double Theta_sig, double dTheta_sig_dx,
    double k1, double dk1_dx, double Ke, double Ge, double gamma_p_n, double p_p_n, double void_ratio,
    double& q_out, double& dgam_out, double sens[2][4], int* mode_out = nullptr,
    double* q_lim_out = nullptr) {
  for (int r = 0; r < 2; ++r) for (int c = 0; c < 4; ++c) sens[r][c] = 0.0;
  const double alpha2 = p.alpha_cap * p.alpha_cap;
  const double p_hat  = std::max(p.p_min, p_cut + p.a_apex);
  const double q_fail = p.M_c * p_hat / Theta;
  const double pp_hat = p_p_n + p.a_apex;
  const double q_cap  = std::sqrt(std::max(0.0, alpha2 * (pp_hat * pp_hat - p_hat * p_hat)));
  const bool fail_binds = q_fail <= q_cap;
  const double q_lim  = std::min(q_fail, q_cap);
  const double i3G    = 1.0 / (3.0 * Ge);

  // Shear-mechanism hardening increment (PLAXIS gamma^p, same measure as regimes 1/2/4):
  //   dgam(q) = c_gam(k1, sin psi_m(p_cut, q)) * (q_tr - q) / (3 Ge).
  // The tension multiplier's own volumetric strain does not harden the shear cone.
  auto shear_res = [&](double q, double& R, double& Rq) {
    double Phi = 0.0, dPp = 0.0, dPq = 0.0;
    phi_shear(p, p_cut, q, Phi, dPp, dPq, k3, Theta_sig);
    double sp = 0.0, dsp = 0.0, dsq = 0.0;
    rowe_dilatancy(p, p_cut, q, void_ratio, sp, dsp, dsq, k3, Theta_sig);
    double cg = 0.0, dcg_dx = 0.0, dcg_ds = 0.0;
    gamma_factor(k1, dk1_dx, sp, cg, dcg_dx, dcg_ds);
    double e = (q_tr - q) * i3G;
    R  = Phi - gamma_p_n - cg * e;
    Rq = dPq + cg * i3G - dcg_ds * dsq * e;
  };

  double q = 0.0;
  int mode = 0;  // 0: q = q_tr, 1: shear root, 2: failure line, 3: cap
  double q_hi = std::min(q_tr, q_lim);
  double R_hi = 0.0, Rq_hi = 0.0;
  shear_res(q_hi, R_hi, Rq_hi);
  if (R_hi <= 0.0) {
    q    = q_hi;
    mode = (q_tr <= q_lim) ? 0 : (fail_binds ? 2 : 3);
  } else {
    // R(0) = -gamma_p_n - c_gam q_tr/(3 Ge) < 0 < R(q_hi): safeguarded Newton on the bracket.
    double lo = 0.0, hi = q_hi;
    q = q_hi;
    for (int it = 0; it < 100; ++it) {
      double R = 0.0, Rq = 0.0;
      shear_res(q, R, Rq);
      if (std::abs(R) < 1.0e-14 || (hi - lo) <= 1.0e-15 * std::max(1.0, hi)) break;
      if (R > 0.0) hi = q; else lo = q;
      double qn = (Rq > 0.0) ? q - R / Rq : 0.5 * (lo + hi);
      q = (qn > lo && qn < hi) ? qn : 0.5 * (lo + hi);
    }
    mode = 1;
  }

  double s_psim = 0.0;
  if (mode == 2) {
    s_psim = (p.emax > 0.0 && void_ratio >= p.emax && p.sin_psi > 0.0) ? 0.0 : p.sin_psi;
  } else if (mode != 0) {
    double d1 = 0.0, d2 = 0.0;
    rowe_dilatancy(p, p_cut, q, void_ratio, s_psim, d1, d2, k3, Theta_sig);
  }
  double cg = 0.0, dcg_dx = 0.0, dcg_ds = 0.0;
  gamma_factor(k1, dk1_dx, s_psim, cg, dcg_dx, dcg_ds);
  double dgam = (mode == 0) ? 0.0 : cg * (q_tr - q) * i3G;

  // Tension multiplier >= 0? (shear dilatancy, eps_v^p = -sin(psi_m) dgam, can lift p above
  // p_cut by itself; then the tension surface is not active and the cone regimes apply.)
  if ((p_cut - p_tr) / Ke - s_psim * dgam < 0.0) return false;

  q_out    = q;
  dgam_out = dgam;
  if (mode_out) *mode_out = mode;
  if (q_lim_out) *q_lim_out = q_lim;
  if (mode == 0) {
    sens[1][1] = 1.0;
  } else if (mode == 1) {
    double Phi = 0.0, dPp = 0.0, dPq = 0.0, dPx = 0.0;
    phi_shear(p, p_cut, q, Phi, dPp, dPq, k3, Theta_sig, dk3_dx, dTheta_sig_dx, &dPx);
    double sp = 0.0, dsp = 0.0, dsq = 0.0, dsx = 0.0;
    rowe_dilatancy(p, p_cut, q, void_ratio, sp, dsp, dsq, k3, Theta_sig, dk3_dx, dTheta_sig_dx, &dsx);
    double e  = (q_tr - q) * i3G;
    double Rq = dPq + cg * i3G - dcg_ds * dsq * e;
    sens[1][1] = (cg * i3G) / Rq;                          // -dR/dq_tr / R_q
    sens[1][2] = -(dPx - (dcg_dx + dcg_ds * dsx) * e) / Rq;  // -dR/dx / R_q
    sens[1][3] = -(cg * e / Ge) / Rq;                      // dR/dGe = +c_gam (q_tr - q)/(3 Ge^2)
  } else if (mode == 2) {
    sens[1][2] = -q / Theta * dTheta_dx;
  }
  return true;
}

// ---------------------------------------------------------------------------
//  Ladruno WP-285 (G14): optional hooks of return_map_3d_comp, used only by the -substep driver
//  (return_map_3d_comp_substep below).
//    s_override   replaces the stiffness scale s_n of the committed stress;
//    ds_deps_ext  d(s)/d(eps_new) of that scale (6, Voigt, engineering shear). Ge (HS: Gur_ref s;
//                 HSsmall: G_sec, with G0 and Gur both proportional to s) is homogeneous of degree 1
//                 in s and Ke is proportional to Ge, so dGe/ds = Ge / s: dGe_deps gains
//                 (Ge / s) ds/deps and C_e the trial-stress term (kappa deps_v m + 2 deps_dev) (x)
//                 that, and the existing composition then returns the exact derivative of the map
//                 with s = s(eps_new), with -cornerSens fd or dual alike.
//  Default-constructed (both null) it is the default map, bit for bit: two null tests, no other
//  arithmetic. Taken by const REFERENCE, never as trailing pointers: WP-260c2 (PR #1233) adds
//  `bool doTangent = true` to this signature, and a pointer argument converts to bool silently, so
//  a call passing a pointer would bind it to doTangent and drop the override. A struct reference
//  does not convert to bool (nor a bool to it): a misbound call fails to compile. Merged order
//  (the merge of origin/ladruno 644e10fcb into wp/285-hs-numerics): (..., C_alg, doTangent,
//  hooks), so a hooks call names doTangent first (the -substep driver passes true).
//    tension_floor  Ladruno WP-285 (G07 floor): true (the default, and the only value the material
//                 and the -substep driver use) adds the 1e-3 C_e tangent floor at a fully detached
//                 tension return; false omits it, the no-floor reference of
//                 tests/ladruno_hs_kernel_check.cpp checks 33 (iv) and 34. Tangent only either way.
// ---------------------------------------------------------------------------
struct HSReturnHooks {
  const double* s_override  = nullptr;
  const double* ds_deps_ext = nullptr;
  bool tension_floor        = true;
};

// ---------------------------------------------------------------------------
//  Master 3D Constitutive Return Map (Compression-Positive Mechanics Sign)
// ---------------------------------------------------------------------------
// Ladruno WP-260c2: doTangent = false skips C_alg (left untouched) and nothing else -- the stress, the state and the
// regime are the same bits (the tangent is formed after them and feeds none of them). LadrunoHS -implex reports the
// IMPL-EX tangent, never this one, so its trial passes false.
inline ActiveRegime return_map_3d_comp(
    const HSParams& p,
    const HSState& st_n,
    const double eps_new[6],
    HSState& st_new,
    double C_alg[6][6],
    bool doTangent = true,
    const HSReturnHooks& hooks = HSReturnHooks()) {
  static constexpr double I6_M[6] = {1.0, 1.0, 1.0, 0.0, 0.0, 0.0};

  st_new = st_n;
  double deps[6];
  double norm_deps_sq = 0.0;
  for (int i = 0; i < 6; ++i) {
    if (!std::isfinite(eps_new[i])) {
      return REGIME_REFUSED;
    }
    st_new.eps[i] = eps_new[i];
    deps[i]       = eps_new[i] - st_n.eps[i];
    norm_deps_sq += deps[i] * deps[i];
  }
  // Refuse wild trial strain increments (|deps| > 5.0 = 500% strain in a single step):
  if (norm_deps_sq > 25.0) {
    return REGIME_REFUSED;
  }
  double deps_v = deps[0] + deps[1] + deps[2];

  // Void ratio update (compression-positive: deps_v > 0 decreases void ratio):
  st_new.void_ratio = st_n.void_ratio - (1.0 + st_n.void_ratio) * deps_v;

  // Committed reference stress scale s_n using true 3D minor principal stress factor k3_n:
  double norm_sig_n = 0.0;
  for (int i = 0; i < 6; ++i) norm_sig_n += st_n.sig[i] * st_n.sig[i];
  double s_n = 1.0;
  if (norm_sig_n > 1.0e-24) {
    double p_n = 0.0, q_n = 0.0, x_n = 1.0, Th_n = 1.0, dTh_dx_n = 0.0;
    double k3_n = 1.0 / 3.0, dk3_dx_n = 0.0, Th_sig_n = 1.0, dTh_sig_dx_n = 0.0;
    double dq_dummy[6], dTh_dummy[6];
    invariants_and_lode_grad(p, st_n.sig, p_n, q_n, x_n, Th_n, dq_dummy, dTh_dummy);
    lode_factors_and_derivs(p, x_n, Th_n, dTh_dx_n, k3_n, dk3_dx_n, Th_sig_n, dTh_sig_dx_n);
    double ds_dp = 0.0, ds_dq = 0.0;
    stiffness_scale_and_derivs(p, p_n, q_n, s_n, ds_dp, ds_dq, k3_n);
  } else {
    // Exactly stress-free state: use the same law at sigma = 0 (sigma3_hat = c cot(phi),
    // floored at p_min) instead of s = 1, so the stiffness is continuous at zero stress.
    double ds_dp = 0.0, ds_dq = 0.0;
    stiffness_scale_and_derivs(p, 0.0, 0.0, s_n, ds_dp, ds_dq);
  }
  if (hooks.s_override) s_n = *hooks.s_override;   // Ladruno WP-285 (G14): -substep only

  double Ge = p.Gur_ref * s_n;
  double C_e_alg[6][6];
  double dGe_deps[6];
  hssmall_predictor(
      p, st_n, st_new.eps, s_n, Ge,
      st_new.e_dev, st_new.H_hist, st_new.is_virgin,
      C_e_alg, dGe_deps, &st_new.gamma_hist_max);
  double Ke = (p.Kur_ref / p.Gur_ref) * Ge;
  if (hooks.ds_deps_ext) {
    // Ladruno WP-285 (G14): -substep only. s = s(eps_new) (the modified-Euler mean scale of pass 2):
    // dGe/deps += (Ge / s) ds/deps, d(sig_tr)/deps += (kappa deps_v m + 2 deps_dev) (x) that.
    const double kap = p.Kur_ref / p.Gur_ref;
    const double dd[6] = {deps[0] - deps_v / 3.0, deps[1] - deps_v / 3.0, deps[2] - deps_v / 3.0,
                          0.5 * deps[3], 0.5 * deps[4], 0.5 * deps[5]};
    for (int j = 0; j < 6; ++j) {
      const double g = (Ge / s_n) * hooks.ds_deps_ext[j];
      dGe_deps[j] += g;
      for (int i = 0; i < 6; ++i) C_e_alg[i][j] += (kap * deps_v * I6_M[i] + 2.0 * dd[i]) * g;
    }
  }

  double deps_dev_sig[6] = {
      deps[0] - deps_v / 3.0,
      deps[1] - deps_v / 3.0,
      deps[2] - deps_v / 3.0,
      0.5 * deps[3],
      0.5 * deps[4],
      0.5 * deps[5]
  };
  double sig_tr[6];
  for (int i = 0; i < 6; ++i) {
    sig_tr[i] = st_n.sig[i] + Ke * deps_v * I6_M[i] + 2.0 * Ge * deps_dev_sig[i];
  }

  double p_tr = 0.0, q_tr = 0.0, x_tr = 1.0, Theta = 1.0, dTheta_dx = 0.0;
  double k3 = 1.0 / 3.0, dk3_dx = 0.0, Theta_sig = 1.0, dTheta_sig_dx = 0.0;
  double dq_dsig_tr[6], dTheta_dsig_tr[6], dx_dsig_tr[6];
  invariants_and_lode_grad(p, sig_tr, p_tr, q_tr, x_tr, Theta, dq_dsig_tr, dTheta_dsig_tr, dx_dsig_tr);
  lode_factors_and_derivs(p, x_tr, Theta, dTheta_dx, k3, dk3_dx, Theta_sig, dTheta_sig_dx);
  double k1 = 2.0 / 3.0, dk1_dx = 0.0;
  k1_and_deriv(p, x_tr, k1, dk1_dx);

  // 1. Tension cutoff on the MEAN stress (Surface 4, p >= p_cut = max(p_min - a, -sigma_t)).
  //    This is NOT a principal-stress Rankine cutoff. One case: every trial with p_tr <= p_cut
  //    goes through solve_tension_corner, p = p_cut with q continuous with the cone regimes at
  //    p_hat = max(p_min, p_cut + a), and only while the tension multiplier lambda_t >= 0;
  //    otherwise the cone regimes below return it. Collapsing to q = 0 above the apex was a
  //    stress jump of ~M_c a_apex at p_tr = p_cut that stalled Newton in footing BVPs (WP-210
  //    round 4).
  //    Ladruno WP-285 (G07): this includes the FLOORED apex p_cut = p_min - a (sigma_t >= a - p_min,
  //    and the default whenever c cot phi <= p_min = pMinRatio p_ref, so every c = 0 deck). The
  //    admissible set there is the disc q <= M_c p_min / Theta, not a point. The old case (a)
  //    returned sigma = p_cut I for every such trial with a 1e-3 C_e tangent, booked the tension
  //    strain into gamma_p and never tested lambda_t: the update jumped by O(q_tr) at p_tr = p_cut
  //    for psi > 0 and Newton cycled (the T5 associated Prandtl-strip wall, quirk
  //    WP-285-hs-floored-apex-tension-skips-lambda-t). The tangent is now the consistent one of
  //    solve_tension_corner, floored as below.
  //    Ladruno WP-285 (G07 floor, owner decision 2026-12-10): in the corner's modes 2 (failure
  //    line at p_cut) and 3 (cap at p_cut) q is pinned as well as p, so the consistent tangent
  //    annihilates the meridional plane (along an axisymmetric deviator, e.g. an oedometer, every
  //    strain). At such a FULLY DETACHED point, at the floored apex and above it alike, the tangent
  //    gets 1e-3 * C_e (the old case-(a) floor) added to the consistent one at the end (TANGENT
  //    ONLY: stress, history and regime keep their bits; nothing when !doTangent).
  //    Ladruno WP-285 part 3 (owner decision 2026-12-10: "Floor it: floor mode 0 only where
  //    q_lim = 0, the stress-free c' = 0 point. That keeps the old apex floor as 'keep' said."):
  //    a mode-0 return whose q_lim (solve_tension_corner's own min(q_fail, q_cap)) is exactly 0.0
  //    -- the cap collapsed to the apex at p_cut, c' = 0 and p_p = p_min, q_tr == 0 -- is detached
  //    too. Its consistent tangent 2G I_dev has no bulk stiffness; the floor restores the bulk
  //    part 1e-3 K_e of the pre-G07 apex tangent (the first tangent of a stress-free cohesionless
  //    point). Mode 0 with q_lim > 0 (c' > 0, or a hardened cap) keeps its tangent bit for bit.
  const double p_apex = p.p_min - p.a_apex;
  double p_cut = std::max(p_apex, -p.sigma_t);
  ActiveRegime regime = REGIME_ELASTIC;
  double p_new = p_tr, q_new = q_tr;
  double sens[2][4] = {{1.0, 0.0, 0.0, 0.0}, {0.0, 1.0, 0.0, 0.0}};
  bool solved = false;
  bool detached = false;   // WP-285 G07 floor: tension corner mode 2 or 3, or 0 at q_lim == 0
  if (p_tr <= p_cut) {
    double q_t = 0.0, dgam_t = 0.0, sens_t[2][4];
    int mode_t = -1;
    double q_lim_t = -1.0;
    if (solve_tension_corner(p, p_cut, p_tr, q_tr, Theta, dTheta_dx, k3, dk3_dx, Theta_sig, dTheta_sig_dx,
                             k1, dk1_dx, Ke, Ge, st_n.gamma_p, st_n.p_p, st_n.void_ratio, q_t, dgam_t, sens_t,
                             &mode_t, &q_lim_t)) {
      p_new = p_cut; q_new = q_t; st_new.gamma_p = st_n.gamma_p + dgam_t;
      for (int r = 0; r < 2; ++r) for (int c = 0; c < 4; ++c) sens[r][c] = sens_t[r][c];
      regime = REGIME_TENSION;
      solved = true;
      detached = (mode_t == 2 || mode_t == 3) || (mode_t == 0 && q_lim_t == 0.0);
    }
  }

  // 2. Evaluate trial yield functions at (p_tr, q_tr, x_tr):
  double q_tilde_tr = Theta * q_tr;
  double p_hat_tr   = p_tr + p.a_apex;
  double f_fail_tr  = q_tilde_tr - p.M_c * p_hat_tr;
  double f_shear_tr = 1.0;
  if (f_fail_tr < 0.0) {
    double Phi_s_tr = 0.0, dPhi_dp = 0.0, dPhi_dq = 0.0;
    phi_shear(p, p_tr, q_tr, Phi_s_tr, dPhi_dp, dPhi_dq, k3, Theta_sig);
    f_shear_tr = Phi_s_tr - st_n.gamma_p;
  }

  double pp_hat_n = st_n.p_p + p.a_apex;
  double f_cap_tr = (q_tr * q_tr) / (p.alpha_cap * p.alpha_cap)
                  + p_hat_tr * p_hat_tr - pp_hat_n * pp_hat_n;

  // Nil-step shortcut: a zero strain increment returns the committed stress as elastic, whatever
  // the trial yield functions say (the tension cutoff above runs first). WP-282 G06: off in the
  // strength-reduction mode (p.zero_step_return), where a committed stress that the reduced
  // strength made inadmissible must be returned at the next step, also at deps = 0.
  if (!solved && ((norm_deps_sq <= 1.0e-30 && !p.zero_step_return) ||
      (f_shear_tr <= 1.0e-12 && f_fail_tr <= 1.0e-12 && f_cap_tr <= 1.0e-10))) {
    for (int i = 0; i < 6; ++i) {
      st_new.sig[i] = sig_tr[i];
      if (doTangent)
        for (int j = 0; j < 6; ++j) {
          C_alg[i][j] = C_e_alg[i][j];
        }
    }
    return REGIME_ELASTIC;
  }

  // 3. Koiter Active-Set Selection & Return Map in (p, q):
  double alpha2 = p.alpha_cap * p.alpha_cap;

  // Note: e_max dilatancy cutoff is intentionally gated on the committed void ratio
  // st_n.void_ratio so that the step return map remains C^1-smooth with respect to
  // trial volumetric strain during global Newton-Raphson iterations.
  if (!solved && (f_shear_tr > 1.0e-12 || f_fail_tr > 1.0e-12)) {
    double p1 = 0.0, q1 = 0.0, dgam1 = 0.0, sens1[2][4];
    if (solve_regime1_shear(p, p_tr, q_tr, Theta, k3, dk3_dx, Theta_sig, dTheta_sig_dx,
                            k1, dk1_dx, Ke, Ge, st_n.gamma_p, st_n.void_ratio,
                            p1, q1, dgam1, sens1)) {
      double fc1 = (q1 * q1) / alpha2 + (p1 + p.a_apex) * (p1 + p.a_apex) - pp_hat_n * pp_hat_n;
      if (fc1 <= 1.0e-8) {
        p_new = p1; q_new = q1; st_new.gamma_p = st_n.gamma_p + dgam1;
        for (int r = 0; r < 2; ++r) for (int c = 0; c < 4; ++c) sens[r][c] = sens1[r][c];
        regime = REGIME_SHEAR;
        solved = true;
      }
    }
    if (!solved) {
      double p2 = 0.0, q2 = 0.0, dgam2 = 0.0, sens2[2][4];
      if (solve_regime2_failure(p, p_tr, q_tr, Theta, dTheta_dx, k1, dk1_dx, Ke, Ge, st_n.void_ratio,
                                p2, q2, dgam2, sens2)) {
        double fc2 = (q2 * q2) / alpha2 + (p2 + p.a_apex) * (p2 + p.a_apex) - pp_hat_n * pp_hat_n;
        if (fc2 <= 1.0e-8) {
          p_new = p2; q_new = q2; st_new.gamma_p = st_n.gamma_p + dgam2;
          for (int r = 0; r < 2; ++r) for (int c = 0; c < 4; ++c) sens[r][c] = sens2[r][c];
          regime = REGIME_FAILURE;
          solved = true;
        }
      }
    }
  }

  if (!solved && f_cap_tr > 1.0e-10) {
    double p3 = 0.0, q3 = 0.0, pp3 = 0.0, sens3[2][4];
    if (solve_regime3_cap(p, p_tr, q_tr, Theta, dTheta_dx, Ke, Ge, st_n.p_p,
                          p3, q3, pp3, sens3)) {
      double q_tilde3 = Theta * q3;
      double ff3      = q_tilde3 - p.M_c * (p3 + p.a_apex);
      double fs3      = 1.0;
      if (ff3 < 0.0) {
        double Phi3 = 0.0, d1 = 0.0, d2 = 0.0;
        phi_shear(p, p3, q3, Phi3, d1, d2, k3, Theta_sig);
        fs3 = Phi3 - st_n.gamma_p;
      }
      if (fs3 <= 1.0e-13 && ff3 <= 1.0e-13) {
        p_new = p3; q_new = q3; st_new.p_p = pp3;
        for (int r = 0; r < 2; ++r) for (int c = 0; c < 4; ++c) sens[r][c] = sens3[r][c];
        regime = REGIME_CAP;
        solved = true;
      }
    }
  }

  if (!solved) {
    double p4 = 0.0, q4 = 0.0, dgam4 = 0.0, pp4 = 0.0, sens4[2][4];
    if (solve_regime4_corner(p, p_tr, q_tr, Theta, dTheta_dx, k3, dk3_dx, Theta_sig, dTheta_sig_dx, k1, dk1_dx,
                             Ke, Ge, st_n.gamma_p, st_n.p_p, st_n.void_ratio,
                             false, p4, q4, dgam4, pp4, sens4)) {
      p_new = p4; q_new = q4; st_new.gamma_p = st_n.gamma_p + dgam4; st_new.p_p = pp4;
      for (int r = 0; r < 2; ++r) for (int c = 0; c < 4; ++c) sens[r][c] = sens4[r][c];
      regime = REGIME_SHEAR_CAP;
      solved = true;
    } else if (solve_regime4_corner(p, p_tr, q_tr, Theta, dTheta_dx, k3, dk3_dx, Theta_sig, dTheta_sig_dx, k1, dk1_dx,
                                    Ke, Ge, st_n.gamma_p, st_n.p_p, st_n.void_ratio,
                                    true, p4, q4, dgam4, pp4, sens4)) {
      p_new = p4; q_new = q4; st_new.gamma_p = st_n.gamma_p + dgam4; st_new.p_p = pp4;
      for (int r = 0; r < 2; ++r) for (int c = 0; c < 4; ++c) sens[r][c] = sens4[r][c];
      regime = REGIME_FAILURE_CAP;
      solved = true;
    }
  }

  if (!solved) {
    return REGIME_REFUSED;
  }

  // 4. Reconstruct 3D stress tensor & 6x6 Consistent Algorithmic Tangent:
  double s_tr[6];
  for (int i = 0; i < 6; ++i) s_tr[i] = sig_tr[i] - p_tr * I6_M[i];

  if (q_tr > 1.0e-12) {
    double scale_q = q_new / q_tr;
    double n_s[6];
    for (int i = 0; i < 6; ++i) {
      st_new.sig[i] = p_new * I6_M[i] + scale_q * s_tr[i];
      n_s[i]        = s_tr[i] / q_tr;
    }
    if (!doTangent) return regime;                 // WP-260c2

    double grad_p[6], grad_q[6];
    for (int j = 0; j < 6; ++j) {
      double dp_tr_j = I6_M[j] / 3.0;
      grad_p[j] = sens[0][0] * dp_tr_j + sens[0][1] * dq_dsig_tr[j] + sens[0][2] * dx_dsig_tr[j];
      grad_q[j] = sens[1][0] * dp_tr_j + sens[1][1] * dq_dsig_tr[j] + sens[1][2] * dx_dsig_tr[j];
    }

    double dsig_dsig_tr[6][6];
    for (int i = 0; i < 6; ++i) {
      for (int j = 0; j < 6; ++j) {
        double i_dev_ij = ((i == j) ? 1.0 : 0.0) - (I6_M[i] * I6_M[j]) / 3.0;
        dsig_dsig_tr[i][j] = I6_M[i] * grad_p[j]
                           + n_s[i]  * grad_q[j]
                           + scale_q * (i_dev_ij - n_s[i] * dq_dsig_tr[j]);
      }
    }

    for (int i = 0; i < 6; ++i) {
      for (int j = 0; j < 6; ++j) {
        double sum = 0.0;
        for (int k = 0; k < 6; ++k) sum += dsig_dsig_tr[i][k] * C_e_alg[k][j];
        C_alg[i][j] = sum
                    + sens[0][3] * I6_M[i] * dGe_deps[j]
                    + sens[1][3] * n_s[i]  * dGe_deps[j];
      }
    }
  } else {
    // Isotropic trial state (q_tr ~ 0; in practice the cap regime under isotropic
    // compression). The radial map s = (q/q_tr) s_tr has the finite limit
    // q/q_tr -> dq/dq_tr = sens[1][1] (cap: p_hat / (p_hat + c_q deps_v^pc), in (0, 1]),
    // so the deviatoric block of d(sigma)/d(sigma_tr) is sens[1][1] * I_dev. Dropping it
    // (as before) gave a rank-1 volumetric tangent with ZERO shear stiffness, i.e. a
    // singular element matrix at the start of every isotropic (CIU/CID) consolidation.
    double scale_q = std::max(0.0, std::min(1.0, sens[1][1]));
    for (int i = 0; i < 6; ++i) st_new.sig[i] = p_new * I6_M[i] + scale_q * s_tr[i];
    if (!doTangent) return regime;                 // WP-260c2
    // Ladruno WP-285 (G15, issue 1201): TANGENT-ONLY scale; the stress above keeps scale_q, so
    // stress, history and regime are the same bits. sens[1][1] is the cap-only limit, right
    // while the shear surface stays inactive for small q > 0 (committed gamma_p > 0). At a
    // gamma_p-virgin state (committed gamma_p <= 1e-12, the q_tr guard's threshold; NOT
    // HSState::is_virgin, the HSsmall flag) Phi_s(p, q) - gamma_p_n = Phi_s > 0 for every q > 0,
    // so any deviatoric perturbation activates shear and the one-sided limit q_tr -> 0+ is the
    // shear+cap (regime 4) return at s_psim = 0, k_cap -> 0, dp/dq_tr -> 0. Its shear compliance
    // adds in series with the cap one:
    //   1/r_sc = 1/r_cap + A,  A = 3 Ge c_hyp0 Theta_sig / (s c_gam),
    //   c_hyp0 = max(0, 2/Ei - 2/Eur) (phi_shear's hyperbola slope at r = 0), c_gam = 3 k1
    //   (gamma_factor at s_psim = 0), s = the stiffness scale at (p_new, q = 0).
    // Theta_sig / (3 k1) depends on the Lode angle of the perturbation (1/2 TXC, 2/3 pure shear
    // MC, 1 TXE): the point is NOT differentiable, and off x = +-1 the one-sided limit is not even
    // linear (an O(1) shear-normal Lode coupling no isotropic tangent can carry). Theta_sig and
    // k1 here are at the trial Lode angle, which invariants_and_lode_grad resolves at q < 1e-12
    // to x = +1 (TXC): the limit along TXC is exact, every other direction is closer than the
    // cap-only scale (quirk WP-285-hs-isotropic-tangent-is-a-directional-limit). Computed after
    // the stress write and below WP-260c2's tangent-off return, which skips it.
    double scale_t = scale_q;
    if (regime == REGIME_CAP && st_n.gamma_p <= 1.0e-12) {
      double s_v = 1.0, ds_dp_v = 0.0, ds_dq_v = 0.0;
      stiffness_scale_and_derivs(p, p_new, 0.0, s_v, ds_dp_v, ds_dq_v);
      double c_gam = 0.0, dc_dx_v = 0.0, dc_ds_v = 0.0;
      gamma_factor<double>(k1, dk1_dx, 0.0, c_gam, dc_dx_v, dc_ds_v);
      double c_hyp0 = std::max(0.0, 2.0 / p.Ei_ref - 2.0 / p.Eur_ref);
      double a_sh = 3.0 * Ge * c_hyp0 * Theta_sig / (s_v * c_gam);
      scale_t = std::max(0.0, std::min(1.0, sens[1][1] / (1.0 + a_sh * sens[1][1])));
    }
    double grad_p[6];
    for (int j = 0; j < 6; ++j) grad_p[j] = sens[0][0] * (I6_M[j] / 3.0);
    double dsig_dsig_tr[6][6];
    for (int i = 0; i < 6; ++i) {
      for (int j = 0; j < 6; ++j) {
        double i_dev_ij = ((i == j) ? 1.0 : 0.0) - (I6_M[i] * I6_M[j]) / 3.0;
        dsig_dsig_tr[i][j] = I6_M[i] * grad_p[j] + scale_t * i_dev_ij;
      }
    }
    for (int i = 0; i < 6; ++i) {
      for (int j = 0; j < 6; ++j) {
        double sum = 0.0;
        for (int k = 0; k < 6; ++k) sum += dsig_dsig_tr[i][k] * C_e_alg[k][j];
        C_alg[i][j] = sum + sens[0][3] * I6_M[i] * dGe_deps[j];
      }
    }
  }

  // Ladruno WP-285 (G07 floor, owner decision 2026-12-10: "keep a 1e-3*C_e tangent floor at a
  // fully detached tension point ... Only the tangent changes"): C_alg = C_consistent + 1e-3 C_e at
  // a tension-corner return in mode 2 or 3, and (WP-285 part 3, owner decision 2026-12-10) in mode 0
  // at q_lim == 0, the stress-free c' = 0 point (see 1.); where the consistent tangent vanishes this
  // is the pre-G07 case-(a) apex tangent bit for bit, and at the mode-0 point its bulk part
  // 1e-3 K_e is restored. Both branches above returned already when !doTangent.
  // HSReturnHooks::tension_floor = false is the no-floor reference of kernel_check checks 33 and 34 only.
  if (detached && hooks.tension_floor) {
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) C_alg[i][j] += 1.0e-3 * C_e_alg[i][j];
  }

  return regime;
}

// ---------------------------------------------------------------------------
//  Ladruno WP-285 (G14): the stiffness scale s(sigma) and its gradient ds/dsigma
// ---------------------------------------------------------------------------
//  The same calls, in the same order, as return_map_3d_comp's committed-stress block, so s is
//  bitwise the kernel's s_n for the same stress (kernel_check's zero-increment and first-pass
//  identity gates assert it). grad (6, Voigt) has invariants_and_lode_grad's convention, the
//  derivative by the Voigt stress entry (dq[3] = 3 s3 / q):
//    grad = ds/dp m / 3 + ds/dq dq/dsig + ds/dk3 dk3/dx dx/dsig,
//  and 0 at the exactly stress-free state (the p_min floor, flat there).
inline double stiffness_scale_at(const HSParams& p, const double sig[6], double grad[6]) {
  static constexpr double I6_M[6] = {1.0, 1.0, 1.0, 0.0, 0.0, 0.0};
  double norm_sig = 0.0;
  for (int i = 0; i < 6; ++i) norm_sig += sig[i] * sig[i];
  double s = 1.0;
  for (int i = 0; i < 6; ++i) grad[i] = 0.0;
  if (norm_sig > 1.0e-24) {
    double p_m = 0.0, q = 0.0, x = 1.0, Th = 1.0, dTh_dx = 0.0;
    double k3 = 1.0 / 3.0, dk3_dx = 0.0, Th_sig = 1.0, dTh_sig_dx = 0.0;
    double dq[6], dTh[6], dx[6];
    invariants_and_lode_grad(p, sig, p_m, q, x, Th, dq, dTh, dx);
    lode_factors_and_derivs(p, x, Th, dTh_dx, k3, dk3_dx, Th_sig, dTh_sig_dx);
    double ds_dp = 0.0, ds_dq = 0.0, ds_dk3 = 0.0;
    stiffness_scale_and_derivs(p, p_m, q, s, ds_dp, ds_dq, k3, &ds_dk3);
    for (int i = 0; i < 6; ++i)
      grad[i] = ds_dp * I6_M[i] / 3.0 + ds_dq * dq[i] + ds_dk3 * dk3_dx * dx[i];
  } else {
    double ds_dp = 0.0, ds_dq = 0.0;
    stiffness_scale_and_derivs(p, 0.0, 0.0, s, ds_dp, ds_dq);
  }
  return s;
}

// ---------------------------------------------------------------------------
//  IMPL-EX elastic predictor (Oliver et al. 2008) of LadrunoHS::integrate3D
// ---------------------------------------------------------------------------
//  Moved here verbatim from LadrunoHS.cpp (WP-268) so the IMPL-EX identity gate
//  (tests/ladruno_hs_dual_check.cpp) differentiates the code the material runs.
//  The extrapolated stress the material exposes is sig_tr - dsig_p_n, with
//      sig_tr = sig_n + C_e(Ge) : (eps_new - eps_n),   Ke = (Kur_ref / Gur_ref) Ge,
//  and dsig_p_n the committed plastic correction (no time-step ratio: the
//  extrapolation is latched at the commit, so it is a constant here).
//    * C_iso   : C_e(Ge), the matrix the stress is computed with (unchanged);
//    * C_exact : d(sig_tr)/d(eps_new). For HS it equals C_iso (Ge = Gur_ref s_n
//      depends on the committed stress only). For HSsmall Ge = G_sec(eps_new), so
//      C_exact = C_iso + (kappa deps_v m + 2 deps_dev) (x) dG_sec/deps, which is the
//      predictor's own C_e. Before WP-268 the material shipped C_iso there and
//      dropped that term.
//  Ladruno WP-260c2: freezeGe (LadrunoHS -implexGe frozen, HSsmall only; G-OPT) evaluates Ge at the COMMITTED
//  strain (hssmall_predictor at a zero increment: the small-strain tangent modulus of the committed history, clamped to
//  [Gur, G0]) instead of G_sec(eps_new), so the predictor is linear in eps_new within the step and C_exact = C_iso.
inline void implex_predictor_3d_comp(
    const HSParams& p, const HSState& st_n, const double eps_new[6],
    double sig_tr[6], double C_iso[6][6], double C_exact[6][6], bool freezeGe = false) {
  double norm_sig_n = 0.0;
  for (int i = 0; i < 6; ++i) norm_sig_n += st_n.sig[i] * st_n.sig[i];
  double s_n = 1.0;
  if (norm_sig_n > 1.0e-24) {
    double p_n = 0.0, q_n = 0.0, x_n = 1.0, Th_n = 1.0, dTh_dx_n = 0.0;
    double k3_n = 1.0 / 3.0, dk3_dx_n = 0.0, Th_sig_n = 1.0, dTh_sig_dx_n = 0.0;
    double dq[6], dTh[6];
    invariants_and_lode_grad(p, st_n.sig, p_n, q_n, x_n, Th_n, dq, dTh);
    lode_factors_and_derivs(p, x_n, Th_n, dTh_dx_n, k3_n, dk3_dx_n, Th_sig_n, dTh_sig_dx_n);
    double ds1 = 0.0, ds2 = 0.0;
    stiffness_scale_and_derivs(p, p_n, q_n, s_n, ds1, ds2, k3_n);
  } else {
    double ds1 = 0.0, ds2 = 0.0;  // same zero-stress law as return_map_3d_comp
    stiffness_scale_and_derivs(p, 0.0, 0.0, s_n, ds1, ds2);
  }
  double Ge_implex = p.Gur_ref * s_n;
  bool small = false;
  if (p.use_small_strain && p.G0_ref > p.Gur_ref) {
    double e_dev_tmp[3][3], H_tmp[3][3], dGe_tmp[6];
    bool virgin_tmp = st_n.is_virgin;
    hssmall_predictor(
        p, st_n, freezeGe ? st_n.eps : eps_new, s_n, Ge_implex,
        e_dev_tmp, H_tmp, virgin_tmp, C_exact, dGe_tmp);
    small = !freezeGe;                               // WP-260c2: frozen Ge -> C_exact = C_iso below
  }
  double Ke_implex = (p.Gur_ref > 0.0)
                         ? ((p.Kur_ref / p.Gur_ref) * Ge_implex)
                         : (p.Kur_ref * s_n);
  build_isotropic_elastic_tangent(Ke_implex, Ge_implex, C_iso);
  double deps[6];
  for (int i = 0; i < 6; ++i) deps[i] = eps_new[i] - st_n.eps[i];
  for (int i = 0; i < 6; ++i) {
    double dsig_e = 0.0;
    for (int j = 0; j < 6; ++j) dsig_e += C_iso[i][j] * deps[j];
    sig_tr[i] = st_n.sig[i] + dsig_e;
  }
  if (!small) {
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) C_exact[i][j] = C_iso[i][j];
  }
}

// ---------------------------------------------------------------------------
//  Ladruno WP-285 (G14): -substep, modified-Euler substepping of the stiffness scale s
// ---------------------------------------------------------------------------
//  return_map_3d_comp freezes the elastic moduli at the committed stress (Ge = Gur_ref s_n): a
//  forward-Euler predictor on s, first order in the step size (soft-clay oedometer: 4-9 % at 16
//  steps, 0.25-0.63 % at 256). This driver splits the increment into substeps [T, Tb] of the
//  linear strain path and runs the unchanged return map twice per substep, from the substep's
//  start state S:
//    pass 1  s_a = s(sig_S)                         (forward Euler: the default map from S);
//    pass 2  s_m = (s_a + s(sig_1)) / 2             (modified Euler), with ds_m/deps;
//  err = max(|sig_2 - sig_1|, |p_p2 - p_p1|, 3 Gur_ref s_m |gamma_p2 - gamma_p1|) / max(|sig_2|, p_min),
//  accepted when err <= tol = 10^-substep_exp (Sloan et al. 2001, relative error with a stress
//  floor). Every evolved variable is in the error or cannot differ between the passes: p_p (a
//  stress) enters as is, gamma_p as the q error 3 G dgamma_p of the same size (its stress-free
//  regimes, failure and failure+cap, are where a stress-only test would miss it, WP-128); the void
//  ratio, e_dev, H, is_virgin and gamma_hist_max are functions of the strain path alone
//  (hssmall_predictor reads no s), identical in both passes. Step control: q = 0.9 sqrt(tol / err)
//  clamped to [0.1, 2], dT_min = 1/4096 of the increment, no step size remembered between calls
//  (the result depends on (st_n, eps_new) only: threads, restarts and call history cannot move it).
//  Traps designed out (quirks WP-285-hs-substep-dtmin-float-compare, -apex-absorption):
//    * a substep that still fails its error test at dT_min REFUSES the call (REGIME_REFUSED, the
//      global step is cut; HSSubstepInfo::min_refused = 1); it is never force-accepted (the
//      bounded-work rule: SANISAND ModifiedEuler force-accepted there, WP-127 finding C / WP-129;
//      WP-285 review round 1, the first G14 commit did force-accept and counted it);
//    * the realized h = (T + dT_min) - T can round to just above dT_min: the minimum is compared
//      with a 1e-9 relative slack, and more than 16384 attempts refuse;
//    * a committed stress outside the tension cutoff (p < p_cut: a stress-free cohesionless start),
//      and any committed stress in the strength-reduction mode (p.zero_step_return: the reduced
//      surfaces may exclude it), is first returned with a ZERO strain increment of the default map
//      (the nil step when it is admissible), else the first small substep lands at the apex and
//      absorbs a schedule-dependent part of the strain, or fails the error test at dT_min; a
//      projection that does not reach p >= p_cut refuses. A zero increment in the
//      strength-reduction mode is that projection alone: one default call, bit for bit.
//  Returned tangent: K = 1 substep, the exact derivative of pass 2 (ds_m/deps included, the hooks
//  of return_map_3d_comp); K > 1, the forward difference (h = 1e-7 max(|deps|, 1e-4)) of the whole
//  substepped map with the accepted schedule frozen, the numerical consistent tangent of
//  Perez-Foguet, Rodriguez-Ferran & Huerta (2000); if a perturbed run is refused, the last substep's
//  tangent is kept and counted (tangent_fallback). Cost: 2K return maps, plus 12K for the tangent
//  when K > 1. Everything is local (the schedule vector is allocated only when K > 1); nothing is
//  static, so the driver is re-entrant on different instances (WP-258).
//  doTangent (WP-260c2): true in every return map the driver calls. Pass 1's C1 gives ds_m/deps and
//  pass 2's C2 is the returned tangent, and the one caller that turns the tangent off, LadrunoHS
//  -implex, never reaches the driver (-substep and -implex refuse each other at parse time and in
//  recvSelf). The calls with hooks name it explicitly, the others take the default.
struct HSSubstepInfo {
  int accepted         = 0;  // substeps accepted, K
  int rejected         = 0;  // substeps rejected (err > tol, or a pass refused)
  int min_refused      = 0;  // 1: the call refused because a substep failed its error test at dT_min
  int projected        = 0;  // 1: the committed state was returned with a zero increment first
  int tangent_fallback = 0;  // 1: a frozen-schedule re-run was refused, last-substep tangent kept
};

// One substepped integration. fixed_T (the end points Tb of an accepted schedule, last = 1) replays
// that schedule with no error control (the frozen-schedule map of the tangent); used_T receives the
// accepted end points when K > 1 (left empty when the first substep is the whole increment).
inline ActiveRegime return_map_3d_comp_substep_run(
    const HSParams& p, const HSState& st_n, const double eps_new[6],
    HSState& st_new, double C_alg[6][6], HSSubstepInfo& info,
    const std::vector<double>* fixed_T, std::vector<double>* used_T) {
  const double tol    = std::pow(10.0, -static_cast<double>(p.substep_exp));
  const double dTmin  = 1.0 / 4096.0;
  const double at_min = dTmin * (1.0 + 1.0e-9);
  const int max_attempts = 16384;

  // (a) the default map's refusal of a wild increment (|deps| > 5, or NaN), here too: the
  //     substeps of such an increment would each pass the per-call guard.
  double deps[6];
  double norm_sq = 0.0;
  for (int i = 0; i < 6; ++i) {
    deps[i] = eps_new[i] - st_n.eps[i];
    norm_sq += deps[i] * deps[i];
  }
  if (!(norm_sq <= 25.0)) return REGIME_REFUSED;

  // Strength-reduction mode (p.zero_step_return, WP-282 G06), zero increment: the return of the
  // committed stress onto the reduced surfaces is not a strain path. Substepping it repeats the
  // same zero step at every Tb (the error cannot shrink with the substep) and ends on a nil
  // substep reported ELASTIC; one default call is the answer, bit for bit.
  if (p.zero_step_return && norm_sq <= 1.0e-30) {
    info.accepted = 1;
    return return_map_3d_comp(p, st_n, eps_new, st_new, C_alg);
  }

  // (b) admissibility projection at T = 0: a zero strain increment of the default map (its tension
  //     branch runs first; in the strength-reduction mode it also returns a stress the reduced
  //     surfaces exclude, and is the nil step when the stress is admissible). Without it the
  //     first substeps absorb a schedule-dependent part of the strain at the apex (quirk
  //     WP-285-hs-substep-apex-absorption).
  HSState S = st_n;
  const double p_n   = (st_n.sig[0] + st_n.sig[1] + st_n.sig[2]) / 3.0;
  const double p_cut = std::max(p.p_min - p.a_apex, -p.sigma_t);
  if (p_n < p_cut || p.zero_step_return) {
    double Cz[6][6];
    if (return_map_3d_comp(p, st_n, st_n.eps, S, Cz) == REGIME_REFUSED) return REGIME_REFUSED;
    const double p_s = (S.sig[0] + S.sig[1] + S.sig[2]) / 3.0;
    // the zero step can come back unprojected (no regime solves and the nil-step shortcut keeps
    // the committed stress): refuse rather than substep from an inadmissible stress
    if (!(p_s >= p_cut - 1.0e-12 * std::max(1.0, std::abs(p_cut)))) return REGIME_REFUSED;
    for (int i = 0; i < 6; ++i)
      if (S.sig[i] != st_n.sig[i]) info.projected = 1;
  }

  // (c) substeps
  double T = 0.0, dT = 1.0;
  ActiveRegime reg = REGIME_ELASTIC;
  std::size_t k = 0;
  int attempts = 0;
  while (T < 1.0) {
    if (++attempts > max_attempts) return REGIME_REFUSED;
    if (fixed_T && k >= fixed_T->size()) return REGIME_REFUSED;
    const double Tb = fixed_T ? (*fixed_T)[k] : std::min(1.0, T + dT);
    const double h  = Tb - T;
    double eb[6];
    for (int i = 0; i < 6; ++i) eb[i] = (Tb >= 1.0) ? eps_new[i] : st_n.eps[i] + Tb * deps[i];

    double g_a[6], g_1[6];
    const double s_a = stiffness_scale_at(p, S.sig, g_a);
    HSReturnHooks h1;
    h1.s_override = &s_a;
    HSState S1, S2;
    double C1[6][6], C2[6][6];
    ActiveRegime r1 = return_map_3d_comp(p, S, eb, S1, C1, true, h1);
    ActiveRegime r2 = REGIME_REFUSED;
    double s_m = s_a;
    if (r1 != REGIME_REFUSED) {
      const double s_1 = stiffness_scale_at(p, S1.sig, g_1);
      s_m = 0.5 * (s_a + s_1);
      double dsm[6];
      for (int j = 0; j < 6; ++j) {
        double acc = 0.0;
        for (int i = 0; i < 6; ++i) acc += g_1[i] * C1[i][j];
        dsm[j] = 0.5 * acc;
      }
      HSReturnHooks h2;
      h2.s_override  = &s_m;
      h2.ds_deps_ext = dsm;
      r2 = return_map_3d_comp(p, S, eb, S2, C2, true, h2);
    }
    if (r1 == REGIME_REFUSED || r2 == REGIME_REFUSED) {
      if (fixed_T || h <= at_min) return REGIME_REFUSED;
      ++info.rejected;
      dT = std::max(0.25 * h, dTmin);
      continue;
    }

    double d2 = 0.0, n2 = 0.0;
    for (int i = 0; i < 6; ++i) {
      const double d = S2.sig[i] - S1.sig[i];
      d2 += d * d;
      n2 += S2.sig[i] * S2.sig[i];
    }
    double e_abs = std::sqrt(d2);
    e_abs = std::max(e_abs, std::abs(S2.p_p - S1.p_p));
    e_abs = std::max(e_abs, 3.0 * p.Gur_ref * s_m * std::abs(S2.gamma_p - S1.gamma_p));
    const double err = e_abs / std::max(std::sqrt(n2), p.p_min);
    if (!std::isfinite(err)) return REGIME_REFUSED;

    if (!fixed_T && err > tol && h <= at_min) {
      // Ladruno WP-285 review round 1: the error test failed at the minimum substep. Refuse, so the
      // global step is cut; never force-accept (the result would silently miss tol).
      info.min_refused = 1;
      return REGIME_REFUSED;
    }
    if (fixed_T || err <= tol) {
      ++info.accepted;
      S   = S2;
      T   = Tb;
      reg = r2;
      for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) C_alg[i][j] = C2[i][j];
      if (used_T && !(k == 0 && Tb >= 1.0)) used_T->push_back(Tb);
      ++k;
      const double q = (err > 0.0) ? 0.9 * std::sqrt(tol / err) : 2.0;
      dT = std::max(dTmin, h * std::min(2.0, std::max(0.1, q)));
      if (T < 1.0) dT = std::min(dT, 1.0 - T);
    } else {
      ++info.rejected;
      dT = std::max(dTmin, h * std::max(0.1, 0.9 * std::sqrt(tol / err)));
    }
  }
  st_new = S;
  return reg;
}

// The material's entry point under -substep (LadrunoHS::integrate3D): one substepped
// integration, then the tangent (see the block comment above). used_T, if given, receives the
// accepted schedule when K > 1 (the kernel_check FD gates replay it).
inline ActiveRegime return_map_3d_comp_substep(
    const HSParams& p, const HSState& st_n, const double eps_new[6],
    HSState& st_new, double C_alg[6][6], HSSubstepInfo* info = nullptr,
    std::vector<double>* used_T = nullptr) {
  HSSubstepInfo loc;
  std::vector<double> sched_local;
  std::vector<double>& sched = used_T ? *used_T : sched_local;
  sched.clear();
  const ActiveRegime reg = return_map_3d_comp_substep_run(p, st_n, eps_new, st_new, C_alg, loc, nullptr, &sched);
  if (reg != REGIME_REFUSED && sched.size() > 1) {
    double n2 = 0.0;
    for (int i = 0; i < 6; ++i) n2 += (eps_new[i] - st_n.eps[i]) * (eps_new[i] - st_n.eps[i]);
    const double hfd = 1.0e-7 * std::max(std::sqrt(n2), 1.0e-4);
    double Cfd[6][6];
    bool ok = true;
    for (int j = 0; j < 6 && ok; ++j) {
      double ep[6];
      for (int i = 0; i < 6; ++i) ep[i] = eps_new[i];
      ep[j] += hfd;
      HSState sp;
      double Cp[6][6];
      HSSubstepInfo dummy;
      if (return_map_3d_comp_substep_run(p, st_n, ep, sp, Cp, dummy, &sched, nullptr) == REGIME_REFUSED) {
        ok = false;
        break;
      }
      for (int i = 0; i < 6; ++i) Cfd[i][j] = (sp.sig[i] - st_new.sig[i]) / hfd;
    }
    if (ok) {
      for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) C_alg[i][j] = Cfd[i][j];
    } else {
      loc.tangent_fallback = 1;
    }
  }
  if (info) *info = loc;
  return reg;
}

}  // namespace LadrunoHSKernel

#endif  // LadrunoHSKernel_h
