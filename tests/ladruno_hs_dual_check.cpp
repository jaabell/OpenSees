// WP-268: dual-number IFT oracle for the LadrunoHS stage-1 tangent.
//
// Compile (the pytest wrapper tests/test_ladruno_hs_dual_cpp.py does this):
//   g++ -O2 -std=c++17 -ffp-contract=off -I SRC/material/nD tests/ladruno_hs_dual_check.cpp
//
// LadrunoHSKernel.h builds the consistent tangent from hand-coded IFT sensitivity
// matrices sens[2][4] = d(p, q)/d(p_tr, q_tr, x, Ge), one per regime, and the corner
// regimes (shear+cap, failure+cap) build theirs by a central difference. This check
// differentiates the converged regime residuals (eval_regime*_residuals, templated in
// WP-268) with dual numbers and compares, per scenario:
//
//   SENS  the hand / FD sens with the dual IFT sens  -J_y^{-1} J_z  (Dual<6>: the two
//         local unknowns + (p_tr, q_tr, x, Ge)); "resid" is the residual at the
//         solver's y, which ties the templated residual to the equations the solver ran;
//   FULL  the shipped 6x6 C_alg with a Dual<8> chain that owns everything but the
//         residual: trial stress from the strain, invariants, Lode factors (a templated
//         transcription with a test-local dual asin/acos), the IFT and the radial
//         reconstruction. Also C_alg with -cornerSens dual (HSParams::corner_sens);
//   LODE  the hand dTheta/dx, dk3/dx, dTheta_sig/dx, dk1/dx with the dual Lode factors;
//   GSEC  HSsmall dG_sec/deps (hand) with a dual invariant form (no eigen-solver);
//   IMPLEX the IMPL-EX tangent (implex_predictor_3d_comp, the code LadrunoHS runs) with
//         the dual derivative of the extrapolated map; also the pre-WP-268 tangent C_iso;
//   MUT   break-the-gate mutants that must miss;
//   BITID bit-identity legs (verbatim transcriptions of moved / restructured code);
//   QTR0VT / QTR0VD  (WP-285 G15, issue 1201) the q_tr = 0 isotropic cap tangent at a
//         gamma_p-virgin state: exact along TXC (the kernel's x = +1 convention) against the dual
//         and a one-sided FD2, and no direction worse than the pre-WP-285 cap-only tangent.
//   ORIGIN (WP-285 G08) Masing splits of a flipped HSsmall point (e_dev_ref = dev(eps0) != 0), no
//         / full / partial reset: dGe_deps vs FD, the flipped point against its -sig03 twin, and
//         the pre-WP-268 transcription (which measures from the origin) missing the twin.
//
// Every metric is max|A - B| / max|B| (B the dual); sens entries are first scaled to
// (MPa of p, q) per relative change of (p_tr, q_tr, x, Ge).

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#include "LadrunoHSKernel.h"

using namespace LadrunoHSKernel;

// ---- test-local dual primitives (LadrunoDual.h has no asin / acos) -------------
namespace ladruno_dual {
template <int N, class S>
inline Dual<N, S> asin(const Dual<N, S>& a) {
  using ::asin; using ::sqrt;
  Dual<N, S> r(asin(a.v));
  const S k = S(1.0) / sqrt(S(1.0) - a.v * a.v);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i] * k;
  return r;
}
template <int N, class S>
inline Dual<N, S> acos(const Dual<N, S>& a) {
  using ::acos; using ::sqrt;
  Dual<N, S> r(acos(a.v));
  const S k = -S(1.0) / sqrt(S(1.0) - a.v * a.v);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i] * k;
  return r;
}
}  // namespace ladruno_dual

using ladruno_dual::Dual;
using ladruno_dual::value;
typedef Dual<6> D6;
typedef Dual<8> D8;

static const double I6[6] = {1.0, 1.0, 1.0, 0.0, 0.0, 0.0};

// ---- templated transcriptions (value parts verbatim from the kernel) ------------
// Lode factors (lode_theta_and_deriv + lode_factors_and_derivs + k1_and_deriv), values only.
template <class T>
static void lode_T(const HSParams& p, const T& x_in, T& Theta, T& k3, T& Theta_sig, T& k1) {
  T x = hs_max(-1.0, hs_min(1.0, x_in));
  if (p.lode_shape == LODE_MN) {
    T u    = -p.gamma_mn * x;
    T phi3 = acos(u) / 3.0;
    Theta  = cos(phi3) / p.c0_mn;
  } else {
    T u        = p.gamma_mc * x;
    T th_bar   = asin(u) / 3.0;
    T s_norm   = sin(th_bar) / sin(p.th_max_mc);
    T c_ratio  = cos(th_bar) / cos(p.th_max_mc);
    double d   = p.delta_lode;
    Theta      = 0.5 * ((d + 1.0) * c_ratio - (d - 1.0) * s_norm);
  }
  T u       = p.gamma_mc * x;
  T th_bar  = asin(u) / 3.0;
  T s_norm  = sin(th_bar) / sin(p.th_max_mc);
  T c_ratio = cos(th_bar) / cos(p.th_max_mc);
  k3        = 0.5 * (c_ratio - (1.0 / 3.0) * s_norm);
  double alpha_phi = 3.0 * (1.0 - p.sin_phi) / (3.0 - p.sin_phi);
  Theta_sig = (Theta - p.M_c * k3) / alpha_phi;
  k1        = 0.5 * (c_ratio + (1.0 / 3.0) * s_norm);
}

// invariants_and_lode_grad, values only (q > 1e-12 branch).
template <class T>
static void invariants_T(const T sig[6], T& p_mean, T& q, T& x) {
  p_mean = (sig[0] + sig[1] + sig[2]) / 3.0;
  T s0 = sig[0] - p_mean, s1 = sig[1] - p_mean, s2 = sig[2] - p_mean;
  T s3 = sig[3], s4 = sig[4], s5 = sig[5];
  T J2 = 0.5 * (s0 * s0 + s1 * s1 + s2 * s2) + s3 * s3 + s4 * s4 + s5 * s5;
  q    = sqrt(hs_max(0.0, 3.0 * J2));
  T J3 = s0 * (s1 * s2 - s4 * s4) - s3 * (s3 * s2 - s4 * s5) + s5 * (s3 * s4 - s1 * s5);
  T q3 = q * q * q;
  x    = hs_max(-1.0, hs_min(1.0, 13.5 * J3 / q3));
}

// HSsmall G_sec, invariant form of hssmall_predictor's NO-reversal, NO-Masing-split
// branch: with every weight w_a = 1, H_new = H_hist + de_dev exactly, so gam1 needs no
// eigenvectors (the kernel rotates there; at a repeated root a dual through the Jacobi
// rotations is meaningless, WP-264 lesson).
template <class T>
static T gsec_T(const HSParams& p, const HSState& st_n, const T eps[6], double s_n) {
  double Gur = p.Gur_ref * s_n, G0 = p.G0_ref * s_n;
  T ev = eps[0] + eps[1] + eps[2];
  T e[3][3];
  e[0][0] = eps[0] - ev / 3.0; e[1][1] = eps[1] - ev / 3.0; e[2][2] = eps[2] - ev / 3.0;
  e[0][1] = e[1][0] = 0.5 * eps[3];
  e[1][2] = e[2][1] = 0.5 * eps[4];
  e[0][2] = e[2][0] = 0.5 * eps[5];
  T s1 = T(0.0);
  double s0 = 0.0;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      T h1 = st_n.H_hist[i][j] + (e[i][j] - st_n.e_dev[i][j]);
      s1 += h1 * h1;
      s0 += st_n.H_hist[i][j] * st_n.H_hist[i][j];
    }
  T gam1 = sqrt(hs_max(0.0, 2.0 * s1));
  double gam0 = std::sqrt(std::max(0.0, 2.0 * s0));
  T dgam = gam1 - gam0;
  double m_fac = st_n.is_virgin ? 1.0 : 2.0;
  double c_h = 0.385 / (m_fac * std::max(1.0e-12, p.gamma_07));
  auto phi = [&](const T& g, T& gt) -> T {   // phi_hssmall_integral
    double gam_cut = (std::sqrt(G0 / Gur) - 1.0) / c_h;
    if (g <= gam_cut) {
      T op = 1.0 + c_h * g;
      gt   = G0 / (op * op);
      return G0 * g / op;
    }
    double op_c = 1.0 + c_h * gam_cut;
    gt = T(Gur);
    return G0 * gam_cut / op_c + Gur * (g - gam_cut);
  };
  T gt1, gt0;
  T phi1 = phi(gam1, gt1);
  T phi0 = phi(T(gam0), gt0);
  if (fabs(dgam) > 1.0e-12 && gam1 > 1.0e-14) return hs_max(Gur, hs_min(G0, (phi1 - phi0) / dgam));
  return hs_max(Gur, hs_min(G0, gt0));
}

// ---- verbatim transcription of the pre-WP-268 hssmall_predictor (git show abdcf1026) ------
// Its G_sec, H_new, virgin flag and gamma_hist_max must equal the current predictor's bit
// for bit (only dGe_deps and the C_e correction changed); its dGe_deps is the "before".
static void old_hssmall_predictor(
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

  double de_dev[3][3];
  double sum_edev_sq = 0.0;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      de_dev[i][j] = e_dev_new[i][j] - st_n.e_dev[i][j];
      sum_edev_sq += e_dev_new[i][j] * e_dev_new[i][j];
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
  double edev_voigt[6] = {
      e_dev_new[0][0], e_dev_new[1][1], e_dev_new[2][2],
      e_dev_new[0][1], e_dev_new[1][2], e_dev_new[0][2]
  };

  // Extended Masing rule (Masing's 2nd rule): when reloading exceeds the historical
  // maximum deviatoric strain norm (gam_dev_new > gamma_hist_max), split the step at
  // gamma_hist_max so the loop closes on Masing (m_fac=2) and rejoins the virgin
  // backbone (m_fac=1) beyond gamma_hist_max:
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

    virgin_new = true;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        H_new[i][j] = e_dev_new[i][j];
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
    double dGsec_dgam1 = (gt1 - G_sec) / dgam;

    for (int i = 0; i < 6; ++i) {
      dGe_deps[i] = dGsec_dgam1 * (2.0 / gam1) * H1_dev_voigt[i];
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

// ---- trial state exactly as return_map_3d_comp builds it --------------------------
struct Trial {
  double s_n, Ge, Ke, C_e[6][6], dGe[6], sig_tr[6];
  double p_tr, q_tr, x, Theta, dTheta_dx, k3, dk3_dx, Ths, dThs_dx, k1, dk1_dx;
  double dq_dsig[6], dTh_dsig[6], dx_dsig[6];
};

static void make_trial(const HSParams& p, const HSState& st_n, const double eps[6], Trial& t) {
  double deps[6];
  for (int i = 0; i < 6; ++i) deps[i] = eps[i] - st_n.eps[i];
  double deps_v = deps[0] + deps[1] + deps[2];
  double norm_sig_n = 0.0;
  for (int i = 0; i < 6; ++i) norm_sig_n += st_n.sig[i] * st_n.sig[i];
  t.s_n = 1.0;
  double ds_dp = 0.0, ds_dq = 0.0;
  if (norm_sig_n > 1.0e-24) {
    double p_n, q_n, x_n, Th_n, dTh_dx_n, k3_n, dk3_dx_n, Th_sig_n, dTh_sig_dx_n, dq[6], dTh[6];
    invariants_and_lode_grad(p, st_n.sig, p_n, q_n, x_n, Th_n, dq, dTh);
    lode_factors_and_derivs(p, x_n, Th_n, dTh_dx_n, k3_n, dk3_dx_n, Th_sig_n, dTh_sig_dx_n);
    stiffness_scale_and_derivs(p, p_n, q_n, t.s_n, ds_dp, ds_dq, k3_n);
  } else {
    stiffness_scale_and_derivs(p, 0.0, 0.0, t.s_n, ds_dp, ds_dq);
  }
  HSState tmp = st_n;
  double ghm = 0.0;
  t.Ge = p.Gur_ref * t.s_n;
  hssmall_predictor(p, st_n, eps, t.s_n, t.Ge, tmp.e_dev, tmp.H_hist, tmp.is_virgin, t.C_e, t.dGe, &ghm);
  t.Ke = (p.Kur_ref / p.Gur_ref) * t.Ge;
  double dd[6] = {deps[0] - deps_v / 3.0, deps[1] - deps_v / 3.0, deps[2] - deps_v / 3.0,
                  0.5 * deps[3], 0.5 * deps[4], 0.5 * deps[5]};
  for (int i = 0; i < 6; ++i) t.sig_tr[i] = st_n.sig[i] + t.Ke * deps_v * I6[i] + 2.0 * t.Ge * dd[i];
  invariants_and_lode_grad(p, t.sig_tr, t.p_tr, t.q_tr, t.x, t.Theta, t.dq_dsig, t.dTh_dsig, t.dx_dsig);
  lode_factors_and_derivs(p, t.x, t.Theta, t.dTheta_dx, t.k3, t.dk3_dx, t.Ths, t.dThs_dx);
  k1_and_deriv(p, t.x, t.k1, t.dk1_dx);
}

static double p_cut_of(const HSParams& p) { return std::max(p.p_min - p.a_apex, -p.sigma_t); }

// tension-corner mode, by the solver's own logic (solve_tension_corner); q_lim_out (WP-285 part 3)
// gets the q_lim the selection compared q_tr with
static int tension_mode(const HSParams& p, const HSState& st_n, const Trial& t, double* q_lim_out = nullptr) {
  double p_cut  = p_cut_of(p);
  double alpha2 = p.alpha_cap * p.alpha_cap;
  double p_hat  = std::max(p.p_min, p_cut + p.a_apex);
  double q_fail = p.M_c * p_hat / t.Theta;
  double pp_hat = st_n.p_p + p.a_apex;
  double q_cap  = std::sqrt(std::max(0.0, alpha2 * (pp_hat * pp_hat - p_hat * p_hat)));
  bool fail_binds = q_fail <= q_cap;
  double q_lim  = std::min(q_fail, q_cap);
  if (q_lim_out) *q_lim_out = q_lim;
  double q_hi   = std::min(t.q_tr, q_lim);
  double R = 0.0;
  eval_tension_residual<double>(p, p_cut, q_hi, t.q_tr, t.k3, t.Ths, t.k1, t.Ge, st_n.gamma_p, st_n.void_ratio, R);
  if (R <= 0.0) return (t.q_tr <= q_lim) ? 0 : (fail_binds ? 2 : 3);
  return 1;
}

// the shipped solver for the regime return_map_3d_comp picked, called with its arguments
static bool shipped_solve(const HSParams& p, const HSState& st_n, const Trial& t, int reg,
                          double& p_sol, double& q_sol, double sens[2][4]) {
  double dg = 0.0, pp = 0.0;
  switch (reg) {
    case REGIME_SHEAR:
      return solve_regime1_shear(p, t.p_tr, t.q_tr, t.Theta, t.k3, t.dk3_dx, t.Ths, t.dThs_dx, t.k1, t.dk1_dx,
                                 t.Ke, t.Ge, st_n.gamma_p, st_n.void_ratio, p_sol, q_sol, dg, sens);
    case REGIME_FAILURE:
      return solve_regime2_failure(p, t.p_tr, t.q_tr, t.Theta, t.dTheta_dx, t.k1, t.dk1_dx, t.Ke, t.Ge,
                                   st_n.void_ratio, p_sol, q_sol, dg, sens);
    case REGIME_CAP:
      return solve_regime3_cap(p, t.p_tr, t.q_tr, t.Theta, t.dTheta_dx, t.Ke, t.Ge, st_n.p_p, p_sol, q_sol, pp, sens);
    case REGIME_SHEAR_CAP:
    case REGIME_FAILURE_CAP:
      return solve_regime4_corner(p, t.p_tr, t.q_tr, t.Theta, t.dTheta_dx, t.k3, t.dk3_dx, t.Ths, t.dThs_dx,
                                  t.k1, t.dk1_dx, t.Ke, t.Ge, st_n.gamma_p, st_n.p_p, st_n.void_ratio,
                                  reg == REGIME_FAILURE_CAP, p_sol, q_sol, dg, pp, sens);
    case REGIME_TENSION: {
      p_sol = p_cut_of(p);
      return solve_tension_corner(p, p_sol, t.p_tr, t.q_tr, t.Theta, t.dTheta_dx, t.k3, t.dk3_dx, t.Ths,
                                  t.dThs_dx, t.k1, t.dk1_dx, t.Ke, t.Ge, st_n.gamma_p, st_n.p_p,
                                  st_n.void_ratio, q_sol, dg, sens);
    }
  }
  return false;
}

// the converged residual pair of a regime, on any dual. Tension: R0 = p - p_cut and R1 the
// shear root (mode 1) or q minus its explicit value (mode 0: q_tr, 2: failure line, 3: cap).
template <class D>
static void regime_residuals(const HSParams& p, const HSState& st_n, int reg, int tmode,
                             const D& pv, const D& qv, const D& ptr, const D& qtr, const D& Th,
                             const D& k3, const D& Ths, const D& k1, const D& Ke, const D& Ge,
                             D& R0, D& R1) {
  D dg, dv, pp;
  switch (reg) {
    case REGIME_SHEAR:
      eval_regime1_residuals<D>(p, pv, qv, ptr, qtr, k3, Ths, k1, Ke, Ge, st_n.gamma_p, st_n.void_ratio, R0, R1, dg);
      break;
    case REGIME_FAILURE:
      eval_regime2_residuals<D>(p, pv, qv, ptr, qtr, Th, k1, Ke, Ge, st_n.void_ratio, R0, R1);
      break;
    case REGIME_CAP:
      eval_regime3_residuals<D>(p, pv, qv, ptr, qtr, Ke, Ge, st_n.p_p, R0, R1, pp);
      break;
    case REGIME_SHEAR_CAP:
    case REGIME_FAILURE_CAP:
      eval_regime4_residuals<D>(p, pv, qv, ptr, qtr, Th, k3, Ths, k1, Ke, Ge, st_n.gamma_p, st_n.p_p,
                                st_n.void_ratio, reg == REGIME_FAILURE_CAP, R0, R1, dg, dv, pp);
      break;
    case REGIME_TENSION: {
      double p_cut = p_cut_of(p);
      R0 = pv - p_cut;
      if (tmode == 1) {
        eval_tension_residual<D>(p, p_cut, qv, qtr, k3, Ths, k1, Ge, st_n.gamma_p, st_n.void_ratio, R1);
      } else if (tmode == 0) {
        R1 = qv - qtr;
      } else if (tmode == 2) {
        double p_hat = std::max(p.p_min, p_cut + p.a_apex);
        R1 = qv - p.M_c * p_hat / Th;
      } else {   // mode 3: q on the non-hardening cap at p_cut
        double alpha2 = p.alpha_cap * p.alpha_cap;
        double p_hat  = std::max(p.p_min, p_cut + p.a_apex);
        double pp_hat = st_n.p_p + p.a_apex;
        R1 = qv - std::sqrt(std::max(0.0, alpha2 * (pp_hat * pp_hat - p_hat * p_hat)));
      }
      break;
    }
  }
}

// IFT: dy/dz = -J_y^{-1} J_z from the residual pair, directions 0,1 = y
template <int N>
static void ift(const Dual<N>& R0, const Dual<N>& R1, double dy[2][N - 2]) {
  double a = R0.d[0], b = R0.d[1], c = R1.d[0], d = R1.d[1];
  double det = a * d - b * c;
  for (int k = 0; k < N - 2; ++k) {
    dy[0][k] = -(d * R0.d[2 + k] - b * R1.d[2 + k]) / det;
    dy[1][k] = -(-c * R0.d[2 + k] + a * R1.d[2 + k]) / det;
  }
}

// dual sens (Dual<6>: y0, y1, p_tr, q_tr, x, Ge) and the residual value at the solver's y
static void dual_sens(const HSParams& p, const HSState& st_n, const Trial& t, int reg, int tmode,
                      double p_sol, double q_sol, double sens[2][4], double& resid) {
  D6 pv = D6::variable(p_sol, 0), qv = D6::variable(q_sol, 1);
  D6 ptr = D6::variable(t.p_tr, 2), qtr = D6::variable(t.q_tr, 3);
  D6 Th(t.Theta), k3(t.k3), Ths(t.Ths), k1(t.k1);
  Th.d[4] = t.dTheta_dx; k3.d[4] = t.dk3_dx; Ths.d[4] = t.dThs_dx; k1.d[4] = t.dk1_dx;
  D6 Ge = D6::variable(t.Ge, 5), Ke(t.Ke);
  Ke.d[5] = p.Kur_ref / p.Gur_ref;
  D6 R0, R1;
  regime_residuals<D6>(p, st_n, reg, tmode, pv, qv, ptr, qtr, Th, k3, Ths, k1, Ke, Ge, R0, R1);
  ift<6>(R0, R1, sens);
  double sc = std::max(p.p_hat_ref, std::fabs(t.p_tr) + p.a_apex);
  // residual scale: R in stress units (p, q rows), stress^2 (cap rows) or strain (shear rows)
  double s0 = (reg == REGIME_SHEAR || reg == REGIME_FAILURE || reg == REGIME_TENSION) ? sc : 1.0;
  double s1 = (reg == REGIME_CAP || reg == REGIME_SHEAR_CAP || reg == REGIME_FAILURE_CAP) ? sc * sc
              : (reg == REGIME_SHEAR ? 1.0 : sc);
  if (reg == REGIME_FAILURE_CAP) s0 = sc;
  if (reg == REGIME_SHEAR_CAP) s0 = 1.0;
  resid = std::max(std::fabs(value(R0)) / s0, std::fabs(value(R1)) / s1);
}

// full consistent tangent by Dual<8>: y0, y1, then the six strains
static void dual_full(const HSParams& p, const HSState& st_n, const double eps[6], const Trial& t, int reg,
                      int tmode, double p_sol, double q_sol, double Cd[6][6], double sig_d[6]) {
  D8 E[6], dep[6];
  for (int j = 0; j < 6; ++j) E[j] = D8::variable(eps[j], 2 + j);
  D8 Ge(t.Ge);
  for (int j = 0; j < 6; ++j) Ge.d[2 + j] = t.dGe[j];
  D8 Ke = (p.Kur_ref / p.Gur_ref) * Ge;
  for (int j = 0; j < 6; ++j) dep[j] = E[j] - st_n.eps[j];
  D8 dv = dep[0] + dep[1] + dep[2];
  D8 dd[6] = {dep[0] - dv / 3.0, dep[1] - dv / 3.0, dep[2] - dv / 3.0, 0.5 * dep[3], 0.5 * dep[4], 0.5 * dep[5]};
  D8 str[6];
  for (int i = 0; i < 6; ++i) str[i] = st_n.sig[i] + Ke * dv * I6[i] + 2.0 * Ge * dd[i];
  D8 sig[6];
  if (reg == REGIME_ELASTIC) {
    for (int i = 0; i < 6; ++i) sig[i] = str[i];
  } else {
    D8 ptr, qtr, x, Th, k3, Ths, k1;
    invariants_T(str, ptr, qtr, x);
    lode_T(p, x, Th, k3, Ths, k1);
    D8 pv = D8::variable(p_sol, 0), qv = D8::variable(q_sol, 1);
    D8 R0, R1;
    regime_residuals<D8>(p, st_n, reg, tmode, pv, qv, ptr, qtr, Th, k3, Ths, k1, Ke, Ge, R0, R1);
    double dy[2][6];
    ift<8>(R0, R1, dy);
    D8 P(p_sol), Q(q_sol);
    for (int j = 0; j < 6; ++j) { P.d[2 + j] = dy[0][j]; Q.d[2 + j] = dy[1][j]; }
    for (int i = 0; i < 6; ++i) sig[i] = P * I6[i] + (Q / qtr) * (str[i] - ptr * I6[i]);
  }
  for (int i = 0; i < 6; ++i) {
    sig_d[i] = value(sig[i]);
    for (int j = 0; j < 6; ++j) Cd[i][j] = sig[i].d[2 + j];
  }
}

// verbatim transcription of return_map_3d_comp's reconstruction (step 4). WP-285 (G15): the
// isotropic branch's tangent-only scale needs the parameters, the regime, the solved p and the
// committed gamma_p (p.Ei_ref / Eur_ref, stiffness_scale_and_derivs at (p_new, 0)).
static void reconstruct(const HSParams& p, const Trial& t, int regime, double gamma_p_n, double p_new,
                        double q_new, const double sens[2][4], double C[6][6]) {
  double s_tr[6];
  for (int i = 0; i < 6; ++i) s_tr[i] = t.sig_tr[i] - t.p_tr * I6[i];
  if (t.q_tr > 1.0e-12) {
    double scale_q = q_new / t.q_tr;
    double n_s[6];
    for (int i = 0; i < 6; ++i) n_s[i] = s_tr[i] / t.q_tr;
    double grad_p[6], grad_q[6];
    for (int j = 0; j < 6; ++j) {
      double dp_tr_j = I6[j] / 3.0;
      grad_p[j] = sens[0][0] * dp_tr_j + sens[0][1] * t.dq_dsig[j] + sens[0][2] * t.dx_dsig[j];
      grad_q[j] = sens[1][0] * dp_tr_j + sens[1][1] * t.dq_dsig[j] + sens[1][2] * t.dx_dsig[j];
    }
    double dsig_dsig_tr[6][6];
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) {
        double i_dev_ij = ((i == j) ? 1.0 : 0.0) - (I6[i] * I6[j]) / 3.0;
        dsig_dsig_tr[i][j] = I6[i] * grad_p[j] + n_s[i] * grad_q[j] + scale_q * (i_dev_ij - n_s[i] * t.dq_dsig[j]);
      }
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) {
        double sum = 0.0;
        for (int k = 0; k < 6; ++k) sum += dsig_dsig_tr[i][k] * t.C_e[k][j];
        C[i][j] = sum + sens[0][3] * I6[i] * t.dGe[j] + sens[1][3] * n_s[i] * t.dGe[j];
      }
  } else {
    double scale_q = std::max(0.0, std::min(1.0, sens[1][1]));
    double scale_t = scale_q;
    if (regime == REGIME_CAP && gamma_p_n <= 1.0e-12) {
      double s_v = 1.0, ds_dp_v = 0.0, ds_dq_v = 0.0;
      stiffness_scale_and_derivs(p, p_new, 0.0, s_v, ds_dp_v, ds_dq_v);
      double c_gam = 0.0, dc_dx_v = 0.0, dc_ds_v = 0.0;
      gamma_factor<double>(t.k1, t.dk1_dx, 0.0, c_gam, dc_dx_v, dc_ds_v);
      double c_hyp0 = std::max(0.0, 2.0 / p.Ei_ref - 2.0 / p.Eur_ref);
      double a_sh = 3.0 * t.Ge * c_hyp0 * t.Ths / (s_v * c_gam);
      scale_t = std::max(0.0, std::min(1.0, sens[1][1] / (1.0 + a_sh * sens[1][1])));
    }
    double grad_p[6];
    for (int j = 0; j < 6; ++j) grad_p[j] = sens[0][0] * (I6[j] / 3.0);
    double dsig_dsig_tr[6][6];
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) {
        double i_dev_ij = ((i == j) ? 1.0 : 0.0) - (I6[i] * I6[j]) / 3.0;
        dsig_dsig_tr[i][j] = I6[i] * grad_p[j] + scale_t * i_dev_ij;
      }
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) {
        double sum = 0.0;
        for (int k = 0; k < 6; ++k) sum += dsig_dsig_tr[i][k] * t.C_e[k][j];
        C[i][j] = sum + sens[0][3] * I6[i] * t.dGe[j];
      }
  }
}

// WP-285 (G15): the pre-WP-285 isotropic-branch tangent, the cap-only limit scale_q = dq/dq_tr
// of regime 3 on the whole deviatoric block, transcribed verbatim from the kernel before the fix.
// The QTR0VT / QTR0VD rows compare it with the shipped tangent (break-the-gate: it must miss).
static void old_isotropic_tangent(const Trial& t, const double sens[2][4], double C[6][6]) {
  double scale_q = std::max(0.0, std::min(1.0, sens[1][1]));
  double grad_p[6];
  for (int j = 0; j < 6; ++j) grad_p[j] = sens[0][0] * (I6[j] / 3.0);
  double dsig_dsig_tr[6][6];
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j) {
      double i_dev_ij = ((i == j) ? 1.0 : 0.0) - (I6[i] * I6[j]) / 3.0;
      dsig_dsig_tr[i][j] = I6[i] * grad_p[j] + scale_q * i_dev_ij;
    }
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j) {
      double sum = 0.0;
      for (int k = 0; k < 6; ++k) sum += dsig_dsig_tr[i][k] * t.C_e[k][j];
      C[i][j] = sum + sens[0][3] * I6[i] * t.dGe[j];
    }
}

// ---- metrics ------------------------------------------------------------------------
static double rel66(const double A[6][6], const double B[6][6]) {
  double num = 0.0, den = 0.0;
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j) {
      num = std::max(num, std::fabs(A[i][j] - B[i][j]));
      den = std::max(den, std::fabs(B[i][j]));
    }
  return num / std::max(den, 1.0e-300);
}
static double asym66(const double A[6][6]) {
  // Voigt with engineering shear: the tangent of a potential is symmetric as stored.
  double num = 0.0, den = 0.0;
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j) {
      num = std::max(num, std::fabs(A[i][j] - A[j][i]));
      den = std::max(den, std::fabs(A[i][j]));
    }
  return num / den;
}
static double rel_sens(const HSParams& p, const Trial& t, const double A[2][4], const double B[2][4]) {
  // scale columns to a relative change of (p_tr, q_tr, x, Ge); rows are stresses
  double ps = std::max(p.p_hat_ref, std::fabs(t.p_tr) + p.a_apex);
  double zc[4] = {ps, ps, 1.0, t.Ge};
  double num = 0.0, den = 0.0;
  for (int r = 0; r < 2; ++r)
    for (int c = 0; c < 4; ++c) {
      num = std::max(num, std::fabs(A[r][c] - B[r][c]) * zc[c]);
      den = std::max(den, std::fabs(B[r][c]) * zc[c]);
    }
  return num / std::max(den, 1.0e-300);
}

static const char* reg_name(int r) {
  switch (r) {
    case REGIME_ELASTIC: return "elastic";
    case REGIME_SHEAR: return "shear";
    case REGIME_FAILURE: return "failure";
    case REGIME_CAP: return "cap";
    case REGIME_SHEAR_CAP: return "shear_cap";
    case REGIME_FAILURE_CAP: return "failure_cap";
    case REGIME_TENSION: return "tension";
    default: return "refused";
  }
}

// ---- parameter sets and states (the existing kernel check's, plus variants) -----------
static HSParams base_params(int lode) {
  HSParams p;
  p.E50_ref = 37000.0; p.Eoed_ref = 29600.0; p.Eur_ref = 90000.0; p.m = 0.50; p.c = 5.0;
  p.phi_deg = 38.0; p.psi_deg = 10.0; p.K0nc = 0.38; p.lode_shape = lode;
  p.finalize();
  return p;
}
static HSParams hss_params(int lode) {
  HSParams p = base_params(lode);
  p.E50_ref = 30000.0; p.Eoed_ref = 30000.0; p.Eur_ref = 90000.0; p.m = 0.55; p.c = 0.0;
  p.phi_deg = 38.0; p.psi_deg = 8.0; p.use_small_strain = true; p.G0_ref = 112500.0;
  p.gamma_07 = 2.0e-4; p.alpha_cap = -1.0; p.beta_cap = -1.0; p.K0nc = 0.38;
  p.finalize();
  return p;
}

static const double SIG_OCR[6]  = {150.0, 95.0, 65.0, 12.0, -8.0, 5.0};
static const double SIG_FAIL[6] = {415.0, 95.0, 90.0, 12.0, -8.0, 5.0};
static const double SIG_ISO[6]  = {100.0, 100.0, 100.0, 0.0, 0.0, 0.0};
static const double SIG_K0[6]   = {100.0, 38.0, 38.0, 0.0, 0.0, 0.0};

static const double E_SH[6]  = {1.2e-3, -4.0e-4, -5.0e-4, 3.0e-4, -1.0e-4, 1.0e-4};
static const double E_FL[6]  = {2.5e-2, -1.2e-2, -1.2e-2, 3.0e-3, -1.0e-3, 1.0e-3};
static const double E_CP[6]  = {2.0e-3, 1.9e-3, 1.8e-3, 1.0e-4, -5.0e-5, 5.0e-5};
static const double E_SC[6]  = {1.5e-3, 0.0, 0.0, 1.0e-4, -5.0e-5, 3.0e-5};
static const double E_FC[6]  = {2.5e-2, -9.0e-3, -9.0e-3, 3.0e-3, -1.0e-3, 1.0e-3};
static const double E_TC[6]  = {-1.3e-3, -1.0e-3, -1.1e-3, 2.0e-3, -5.0e-4, 4.0e-4};
static const double E_ISO[6] = {2.0e-3, 2.0e-3, 2.0e-3, 0.0, 0.0, 0.0};

// A PARTIAL Masing reversal: two committed steps, then an increment that reverses along
// two of its three eigen-directions (Gauss point 8 of the hss_shear rig in
// tests/test_ladrunoHS_tangent_gate.py, rounded; compression-positive).
static const double PR_SIG0[6] = {120.0, 60.0, 60.0, 0.0, 0.0, 0.0};
static const double PR_E0[6] = {2.0e-3, 5.0e-4, 5.0e-4, -2.0e-3, 0.0, 0.0};
static const double PR_E1[6] = {3.0e-3, 1.0e-3, 8.0e-4, 0.0, 0.0, -1.5e-3};
static const double PR_E2[6] = {4.4013e-3, 5.7345e-4, 1.70718e-3, -3.57954e-3, -2.34673e-3, 1.49721e-3};
static HSParams pr_params(int lode) {
  HSParams p = hss_params(lode);
  p.psi_deg = 10.0;
  p.finalize();
  return p;
}

struct Scenario {
  std::string name;
  HSParams p;
  HSState st;      // committed state the probe starts from
  double eps[6];   // probe strain
  int expect;      // expected regime, or -2 = any plastic regime
};

static HSState init_state(const HSParams& p, const double sig[6], double ocr, double gamma_p = -1.0) {
  HSState s;
  initialize_state_from_stress(p, sig, s, ocr);
  if (gamma_p >= 0.0) s.gamma_p = gamma_p;
  return s;
}
static void scaled(const double a[6], double t, double out[6]) { for (int i = 0; i < 6; ++i) out[i] = t * a[i]; }
static HSState commit(const HSParams& p, const HSState& st, const double eps[6]) {
  HSState nx;
  double C[6][6];
  return_map_3d_comp(p, st, eps, nx, C);
  return nx;
}

// ---- one probe: every leg ----------------------------------------------------------------
static int n_fail = 0;
// m4 (WP-268 review): every gate is applied HERE, so a mutated kernel exits non-zero and
// never prints LADRUNO_HS_DUAL_OK; the pytest wrapper re-asserts the same numbers.
static void gate(bool ok, const char* what, const std::string& name, double v, double tol) {
  if (ok) return;
  ++n_fail;
  std::printf("FAILTOL %s %s value=%.3e tol=%.1e\n", what, name.c_str(), v, tol);
}
static double worst_sens = 0.0, worst_full = 0.0, worst_full_dualopt = 0.0, worst_resid = 0.0;
static double worst_fd_sens = 0.0, worst_fd_full = 0.0;

static void probe(const Scenario& sc) {
  HSState st_new;
  double C_k[6][6];
  int reg = return_map_3d_comp(sc.p, sc.st, sc.eps, st_new, C_k);
  if (sc.expect != -2 && reg != sc.expect) {
    std::printf("FAILREG %s got=%s want=%s\n", sc.name.c_str(), reg_name(reg), reg_name(sc.expect));
    ++n_fail;
    return;
  }
  if (sc.expect == -2 && (reg == REGIME_ELASTIC || reg == REGIME_REFUSED)) {
    std::printf("FAILREG %s got=%s want=plastic\n", sc.name.c_str(), reg_name(reg));
    ++n_fail;
    return;
  }
  Trial t;
  make_trial(sc.p, sc.st, sc.eps, t);
  // WP-285 (G07): no apex short-circuit any more. The tension cutoff at the floored apex (p_cut =
  // p_min - a) goes through solve_tension_corner like the case above it, so its hand sens and
  // C_alg are gated against the dual below (the pre-WP-285 collapse to p_cut I shipped 1e-3 C_e
  // and was only reported, as APEX); a detached return there carries the G07 floor like any other.
  double qlim_t = -1.0;
  int tmode = (reg == REGIME_TENSION) ? tension_mode(sc.p, sc.st, t, &qlim_t) : -1;
  // WP-285 (G07 floor, owner decision 2026-12-10): a fully detached tension return (modes 2 and 3:
  // p and q both pinned at p_cut) ships its consistent tangent PLUS 1e-3 C_e (tangent only). The
  // reconstruction transcription adds it as the kernel does, and the FULL rows compare C_alg with
  // the dual chain plus the same floor; every other row is compared exactly as before.
  // WP-285 part 3 (owner decision 2026-12-10: "floor mode 0 only where q_lim = 0, the stress-free
  // c' = 0 point"): a mode-0 return whose q_lim (the solver's own value) is exactly 0.0 is detached
  // too (the cap collapsed to the apex at p_cut; there q_tr == 0, and every q_tr > 0 is mode 3).
  const bool qlim0 = (reg == REGIME_TENSION) && tmode == 0 && qlim_t == 0.0;
  const bool detached = (reg == REGIME_TENSION) && (tmode == 2 || tmode == 3 || qlim0);
  double p_sol = t.p_tr, q_sol = t.q_tr;
  double sens_h[2][4] = {{1, 0, 0, 0}, {0, 1, 0, 0}};
  if (reg != REGIME_ELASTIC) {
    if (!shipped_solve(sc.p, sc.st, t, reg, p_sol, q_sol, sens_h)) {
      std::printf("FAILSOLVE %s %s\n", sc.name.c_str(), reg_name(reg));
      ++n_fail;
      return;
    }
  }
  // bit-identity of the reconstruction transcription with the kernel (shipped sens)
  double C_rec[6][6];
  reconstruct(sc.p, t, reg, sc.st.gamma_p, p_sol, q_sol, sens_h, C_rec);
  if (detached)
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) C_rec[i][j] += 1.0e-3 * t.C_e[i][j];
  bool rec_bitid = (reg == REGIME_ELASTIC) || std::memcmp(C_rec, C_k, sizeof(C_rec)) == 0;
  if (!rec_bitid) { std::printf("FAILRECON %s\n", sc.name.c_str()); ++n_fail; }
  if (sc.name.compare(0, 11, "tension_sf_") == 0) {
    // WP-285 part 3: the stress-free apex rows. c' = 0: mode 0 at q_lim == 0, floored; c' = 1: mode 0
    // with q_lim > 0, not floored. The gate is FAILRECON above (transcription + the predicate's floor
    // == the kernel's C_alg, bit for bit); here the declared class of each row. The boundary rows
    // (review round 1: c' = 0 with the cap not collapsed, _hard_ / _ulp_) are mode 0 with
    // 0 < q_lim < 1e-6 / 1e-8 and NOT floored: a toleranced trigger in the kernel fails FAILRECON.
    const bool edge = sc.name.find("_hard_") != std::string::npos || sc.name.find("_ulp_") != std::string::npos;
    const bool c0 = !edge && sc.name.find("_c0_") != std::string::npos;
    const double q_bar = sc.name.find("_ulp_") != std::string::npos ? 1.0e-8 : 1.0e-6;
    std::printf("SFAPEX %s tmode=%d qlim0=%d floor=%d recon_bitid=%d qlim=%.17g\n", sc.name.c_str(), tmode,
                (tmode == 0 && qlim_t == 0.0) ? 1 : 0, detached ? 1 : 0, rec_bitid ? 1 : 0, qlim_t);
    if (tmode != 0 || detached != c0 || (edge && !(qlim_t > 0.0 && qlim_t < q_bar))) {
      std::printf("FAILSFAPEX %s tmode=%d floor=%d\n", sc.name.c_str(), tmode, detached ? 1 : 0);
      ++n_fail;
    }
  }

  if (t.q_tr <= 1.0e-12) {
    // q_tr = 0: the kernel's isotropic branch (WP-210); the dual chain cannot go through
    // sqrt(0). Report the limit against the dual at a tiny q_tr in the caller.
    std::printf("ISO %s %s (kernel isotropic branch)\n", sc.name.c_str(), reg_name(reg));
    return;
  }

  double err_s = 0.0, resid = 0.0;
  if (reg != REGIME_ELASTIC) {
    double sens_d[2][4];
    dual_sens(sc.p, sc.st, t, reg, tmode, p_sol, q_sol, sens_d, resid);
    err_s = rel_sens(sc.p, t, sens_h, sens_d);
    bool corner = (reg == REGIME_SHEAR_CAP || reg == REGIME_FAILURE_CAP);
    double dvpc = 0.0;
    if (corner) {
      double r0, r1, g, pp;
      eval_regime4_residuals<double>(sc.p, p_sol, q_sol, t.p_tr, t.q_tr, t.Theta, t.k3, t.Ths, t.k1, t.Ke, t.Ge,
                                     sc.st.gamma_p, sc.st.p_p, sc.st.void_ratio, reg == REGIME_FAILURE_CAP,
                                     r0, r1, g, dvpc, pp);
    }
    std::printf("SENS %s %s tmode=%d err=%.3e resid=%.3e src=%s deps_v_pc=%.3e\n", sc.name.c_str(), reg_name(reg),
                tmode, err_s, resid, corner ? "fd" : "hand", dvpc);
    if (corner) worst_fd_sens = std::max(worst_fd_sens, err_s);
    else worst_sens = std::max(worst_sens, err_s);
    worst_resid = std::max(worst_resid, resid);
    gate(resid <= 1.0e-11, "resid", sc.name, resid, 1.0e-11);
    if (!corner) gate(err_s <= 1.0e-12, "sens_hand", sc.name, err_s, 1.0e-12);
    else if (dvpc > 1.0e-9) gate(err_s <= 1.0e-6, "sens_fd_offband", sc.name, err_s, 1.0e-6);
  }
  double Cd[6][6], sig_d[6];
  dual_full(sc.p, sc.st, sc.eps, t, reg, tmode, p_sol, q_sol, Cd, sig_d);
  if (detached)   // the dual consistent tangent + the declared floor (WP-285 G07 floor)
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) Cd[i][j] += 1.0e-3 * t.C_e[i][j];
  double err_f = rel66(C_k, Cd);
  double sig_err = 0.0, sig_den = 0.0;
  for (int i = 0; i < 6; ++i) {
    sig_err = std::max(sig_err, std::fabs(sig_d[i] - st_new.sig[i]));
    sig_den = std::max(sig_den, std::fabs(st_new.sig[i]));
  }
  // -cornerSens dual: C_alg against the dual chain; the stress must be bit-identical
  HSParams pd = sc.p;
  pd.corner_sens = CORNER_SENS_DUAL;
  HSState st_d;
  double C_dopt[6][6];
  int reg_d = return_map_3d_comp(pd, sc.st, sc.eps, st_d, C_dopt);
  bool stress_bitid = (reg_d == reg) && std::memcmp(st_d.sig, st_new.sig, sizeof(st_d.sig)) == 0 &&
                      st_d.gamma_p == st_new.gamma_p && st_d.p_p == st_new.p_p;
  double err_fo = rel66(C_dopt, Cd);
  double asym = asym66(Cd);
  bool corner = (reg == REGIME_SHEAR_CAP || reg == REGIME_FAILURE_CAP);
  std::printf("FULL %s %s err=%.3e err_dualopt=%.3e sig=%.3e asym=%.3e stress_bitid=%d recon_bitid=%d floor=%d\n",
              sc.name.c_str(), reg_name(reg), err_f, err_fo, sig_err / sig_den, asym,
              stress_bitid ? 1 : 0, rec_bitid ? 1 : 0, detached ? 1 : 0);
  if (!stress_bitid) { std::printf("FAILBITID %s -cornerSens dual changed the stress\n", sc.name.c_str()); ++n_fail; }
  if (corner) worst_fd_full = std::max(worst_fd_full, err_f);
  else worst_full = std::max(worst_full, err_f);
  worst_full_dualopt = std::max(worst_full_dualopt, err_fo);
  if (!corner) gate(err_f <= 1.0e-12, "full_hand", sc.name, err_f, 1.0e-12);
  gate(err_fo <= 1.0e-12, "full_dualopt", sc.name, err_fo, 1.0e-12);
  gate(sig_err / sig_den <= 1.0e-13, "sig", sc.name, sig_err / sig_den, 1.0e-13);
}

// ---- break-the-gate: mutants that must miss -----------------------------------------------
static void mutants(const Scenario& sc, double tol) {
  HSState st_new;
  double C_k[6][6];
  int reg = return_map_3d_comp(sc.p, sc.st, sc.eps, st_new, C_k);
  Trial t;
  make_trial(sc.p, sc.st, sc.eps, t);
  int tmode = (reg == REGIME_TENSION) ? tension_mode(sc.p, sc.st, t) : -1;
  double p_sol, q_sol, sens[2][4];
  shipped_solve(sc.p, sc.st, t, reg, p_sol, q_sol, sens);
  double Cd[6][6], sig_d[6];
  dual_full(sc.p, sc.st, sc.eps, t, reg, tmode, p_sol, q_sol, Cd, sig_d);
  struct M { const char* name; int r, c; };
  const M ms[] = {{"drop_dq_dx", 1, 2}, {"drop_dp_dx", 0, 2}, {"drop_dq_dqtr", 1, 1},
                  {"drop_dp_dptr", 0, 0}, {"drop_dq_dGe", 1, 3}};
  for (const M& m : ms) {
    double sm[2][4];
    std::memcpy(sm, sens, sizeof(sm));
    if (sm[m.r][m.c] == 0.0) continue;  // nothing to drop in this regime
    sm[m.r][m.c] = 0.0;
    double Cm[6][6];
    reconstruct(sc.p, t, reg, sc.st.gamma_p, p_sol, q_sol, sm, Cm);
    double e = rel66(Cm, Cd);
    bool caught = e > 10.0 * tol;
    std::printf("MUT %s %s %s err=%.3e caught=%d\n", sc.name.c_str(), reg_name(reg), m.name, e, caught ? 1 : 0);
    // a dropped Ge column only matters where dG/deps != 0 (HSsmall); every other drop must be caught
    double dgn = 0.0;
    for (int j = 0; j < 6; ++j) dgn = std::max(dgn, std::fabs(t.dGe[j]));
    if (!caught && !(m.c == 3 && dgn == 0.0)) { ++n_fail; std::printf("FAILMUT %s %s\n", sc.name.c_str(), m.name); }
  }
  double Cs[6][6];
  for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) Cs[i][j] = 0.5 * (C_k[i][j] + C_k[j][i]);
  double e = rel66(Cs, Cd);
  std::printf("MUT %s %s symmetrized err=%.3e caught=%d\n", sc.name.c_str(), reg_name(reg), e, e > 10.0 * tol ? 1 : 0);
  if (!(e > 10.0 * tol)) { ++n_fail; std::printf("FAILMUT %s symmetrized\n", sc.name.c_str()); }
}

// ---- verbatim transcription of the pre-WP-268 LadrunoHS::integrate3D IMPL-EX block ---------
static void old_implex_block(const HSParams& params_, const HSState& st_n_, const double epsComp[6],
                             double sig_tr_out[6], double Dtan_[6][6]) {
  double norm_sig_n = 0.0;
  for (int i = 0; i < 6; ++i) norm_sig_n += st_n_.sig[i] * st_n_.sig[i];
  double s_n = 1.0;
  if (norm_sig_n > 1.0e-24) {
    double p_n = 0.0, q_n = 0.0, x_n = 1.0, Th_n = 1.0, dTh_dx_n = 0.0;
    double k3_n = 1.0 / 3.0, dk3_dx_n = 0.0, Th_sig_n = 1.0, dTh_sig_dx_n = 0.0;
    double dq[6], dTh[6];
    invariants_and_lode_grad(params_, st_n_.sig, p_n, q_n, x_n, Th_n, dq, dTh);
    lode_factors_and_derivs(params_, x_n, Th_n, dTh_dx_n, k3_n, dk3_dx_n, Th_sig_n, dTh_sig_dx_n);
    double ds1 = 0.0, ds2 = 0.0;
    stiffness_scale_and_derivs(params_, p_n, q_n, s_n, ds1, ds2, k3_n);
  } else {
    double ds1 = 0.0, ds2 = 0.0;
    stiffness_scale_and_derivs(params_, 0.0, 0.0, s_n, ds1, ds2);
  }
  double Ge_implex = params_.Gur_ref * s_n;
  if (params_.use_small_strain && params_.G0_ref > params_.Gur_ref) {
    double e_dev_tmp[3][3], H_tmp[3][3], C_e_tmp[6][6], dGe_tmp[6];
    bool virgin_tmp = st_n_.is_virgin;
    hssmall_predictor(
        params_, st_n_, epsComp, s_n, Ge_implex,
        e_dev_tmp, H_tmp, virgin_tmp, C_e_tmp, dGe_tmp);
  }
  double Ke_implex = (params_.Gur_ref > 0.0)
                         ? ((params_.Kur_ref / params_.Gur_ref) * Ge_implex)
                         : (params_.Kur_ref * s_n);
  build_isotropic_elastic_tangent(Ke_implex, Ge_implex, Dtan_);
  double deps[6];
  for (int i = 0; i < 6; ++i) deps[i] = epsComp[i] - st_n_.eps[i];
  for (int i = 0; i < 6; ++i) {
    double dsig_e = 0.0;
    for (int j = 0; j < 6; ++j) dsig_e += Dtan_[i][j] * deps[j];
    sig_tr_out[i] = st_n_.sig[i] + dsig_e;
  }
}

// IMPL-EX identity: tangent shipped vs the dual derivative of the extrapolated map.
// invariant=true: G_sec(eps) by gsec_T (no reversal); false: central FD of the executed map.
static double worst_implex = 0.0, worst_implex_fd = 0.0;
static void implex_leg(const std::string& name, const HSParams& p, const HSState& st, const double eps[6], bool invariant) {
  double sig_tr[6], C_iso[6][6], C_ex[6][6], sig_o[6], C_o[6][6];
  implex_predictor_3d_comp(p, st, eps, sig_tr, C_iso, C_ex);
  old_implex_block(p, st, eps, sig_o, C_o);
  bool bitid = std::memcmp(sig_tr, sig_o, sizeof(sig_o)) == 0 && std::memcmp(C_iso, C_o, sizeof(C_o)) == 0;
  if (!bitid) { ++n_fail; std::printf("FAILBITID implex %s\n", name.c_str()); }
  double Cd[6][6];
  const char* how = "dual";
  bool small = p.use_small_strain && p.G0_ref > p.Gur_ref;
  if (invariant || !small) {
    // s_n as the predictor computes it
    Trial t;
    make_trial(p, st, eps, t);
    D6 E[6];
    for (int j = 0; j < 6; ++j) E[j] = D6::variable(eps[j], j);
    D6 G = small ? gsec_T<D6>(p, st, E, t.s_n) : D6(p.Gur_ref * t.s_n);
    if (small && std::fabs(value(G) - t.Ge) > 1.0e-10 * t.Ge) {
      ++n_fail;
      std::printf("FAILGSEC %s value %.17g vs kernel %.17g\n", name.c_str(), value(G), t.Ge);
    }
    D6 K = (p.Kur_ref / p.Gur_ref) * G;
    D6 dep[6];
    for (int j = 0; j < 6; ++j) dep[j] = E[j] - st.eps[j];
    D6 dv = dep[0] + dep[1] + dep[2];
    D6 dd[6] = {dep[0] - dv / 3.0, dep[1] - dv / 3.0, dep[2] - dv / 3.0, 0.5 * dep[3], 0.5 * dep[4], 0.5 * dep[5]};
    for (int i = 0; i < 6; ++i) {
      D6 s = st.sig[i] + K * dv * I6[i] + 2.0 * G * dd[i];
      for (int j = 0; j < 6; ++j) Cd[i][j] = s.d[j];
    }
  } else {
    how = "fd";
    const double h = 1.0e-8;
    for (int j = 0; j < 6; ++j) {
      double ep[6], em[6], sp[6], sm[6], c1[6][6], c2[6][6];
      for (int i = 0; i < 6; ++i) { ep[i] = eps[i]; em[i] = eps[i]; }
      ep[j] += h; em[j] -= h;
      implex_predictor_3d_comp(p, st, ep, sp, c1, c2);
      implex_predictor_3d_comp(p, st, em, sm, c1, c2);
      for (int i = 0; i < 6; ++i) Cd[i][j] = (sp[i] - sm[i]) / (2.0 * h);
    }
  }
  double e_ex = rel66(C_ex, Cd), e_iso = rel66(C_iso, Cd);
  std::printf("IMPLEX %s small=%d ref=%s err_shipped=%.3e err_pre_wp268=%.3e bitid=%d\n", name.c_str(),
              small ? 1 : 0, how, e_ex, e_iso, bitid ? 1 : 0);
  if (std::string(how) == "dual") worst_implex = std::max(worst_implex, e_ex);
  else worst_implex_fd = std::max(worst_implex_fd, e_ex);
  double tol_ex = (std::string(how) == "dual") ? 1.0e-12 : 1.0e-5;
  gate(e_ex <= tol_ex, "implex", name, e_ex, tol_ex);
  if (small && name.find("continue") == std::string::npos)
    gate(e_iso > 1.0e-3, "implex_pre_wp268_must_miss", name, e_iso, 1.0e-3);
}

// HSsmall dG_sec/deps: the shipped one vs a dual invariant form (no reversal) or a
// Richardson-extrapolated central FD (any reversal); also the pre-WP-268 hand form
static double fd_gsec(const HSParams& p, const HSState& st, const double eps[6], int j, double h) {
  double ep[6], em[6];
  for (int i = 0; i < 6; ++i) { ep[i] = eps[i]; em[i] = eps[i]; }
  ep[j] += h; em[j] -= h;
  Trial a, b;
  make_trial(p, st, ep, a);
  make_trial(p, st, em, b);
  return (a.Ge - b.Ge) / (2.0 * h);
}
static double worst_gsec = 0.0, worst_gsec_old = 0.0;
static void gsec_leg(const std::string& name, const HSParams& p, const HSState& st, const double eps[6], bool invariant) {
  Trial t;
  make_trial(p, st, eps, t);
  double ref[6];
  if (invariant) {
    D6 E[6];
    for (int j = 0; j < 6; ++j) E[j] = D6::variable(eps[j], j);
    D6 G = gsec_T<D6>(p, st, E, t.s_n);
    for (int j = 0; j < 6; ++j) ref[j] = G.d[j];
  } else {
    for (int j = 0; j < 6; ++j) {   // Richardson: (4 D(h/2) - D(h)) / 3
      double d1 = fd_gsec(p, st, eps, j, 2.0e-8), d2 = fd_gsec(p, st, eps, j, 1.0e-8);
      ref[j] = (4.0 * d2 - d1) / 3.0;
    }
  }
  // the pre-WP-268 predictor: values bit-identical, dGe_deps the "before"
  HSState o = st, n = st;
  double Go, Gn, Co[6][6], Cn[6][6], dgo[6], dgn[6], gho = 0.0, ghn = 0.0;
  old_hssmall_predictor(p, st, eps, t.s_n, Go, o.e_dev, o.H_hist, o.is_virgin, Co, dgo, &gho);
  hssmall_predictor(p, st, eps, t.s_n, Gn, n.e_dev, n.H_hist, n.is_virgin, Cn, dgn, &ghn);
  bool bitid = Go == Gn && gho == ghn && o.is_virgin == n.is_virgin &&
               std::memcmp(o.H_hist, n.H_hist, sizeof(o.H_hist)) == 0 &&
               std::memcmp(o.e_dev, n.e_dev, sizeof(o.e_dev)) == 0;
  if (!bitid) { ++n_fail; std::printf("FAILBITID predictor %s\n", name.c_str()); }
  double num = 0.0, num_o = 0.0, den = 0.0;
  for (int j = 0; j < 6; ++j) {
    num   = std::max(num, std::fabs(t.dGe[j] - ref[j]));
    num_o = std::max(num_o, std::fabs(dgo[j] - ref[j]));
    den   = std::max(den, std::fabs(ref[j]));
  }
  double e = num / std::max(den, 1e-300), eo = num_o / std::max(den, 1e-300);
  if (den == 0.0) { e = num; eo = num_o; }
  std::printf("GSEC %s ref=%s err=%.3e err_pre_wp268=%.3e |dG/deps|/G=%.3e virgin=%d bitid=%d\n", name.c_str(),
              invariant ? "dual" : "fd", e, eo, den / t.Ge, n.is_virgin ? 1 : 0, bitid ? 1 : 0);
  worst_gsec = std::max(worst_gsec, e);
  worst_gsec_old = std::max(worst_gsec_old, eo);
  double tol_g = invariant ? 1.0e-9 : 1.0e-5;
  gate(e <= tol_g, "gsec", name, e, tol_g);
  if (name.rfind("partial_", 0) == 0) gate(eo > 0.1, "gsec_pre_wp268_must_miss", name, eo, 0.1);
}

// C_alg vs a Richardson central FD of the return map (independent of every hand term;
// the leg that caught the partial-reversal dG_sec/deps defect)
static double worst_fdc = 0.0;
static void fdc_leg(const std::string& name, const HSParams& p, const HSState& st, const double eps[6]) {
  HSState sn;
  double C[6][6], Cfd[6][6];
  int reg = return_map_3d_comp(p, st, eps, sn, C);
  for (int j = 0; j < 6; ++j) {
    double col[2][6];
    for (int r = 0; r < 2; ++r) {
      double h = (r == 0) ? 2.0e-8 : 1.0e-8, ep[6], em[6];
      for (int i = 0; i < 6; ++i) { ep[i] = eps[i]; em[i] = eps[i]; }
      ep[j] += h; em[j] -= h;
      HSState a, b;
      double Ca[6][6], Cb[6][6];
      return_map_3d_comp(p, st, ep, a, Ca);
      return_map_3d_comp(p, st, em, b, Cb);
      for (int i = 0; i < 6; ++i) col[r][i] = (a.sig[i] - b.sig[i]) / (2.0 * h);
    }
    for (int i = 0; i < 6; ++i) Cfd[i][j] = (4.0 * col[1][i] - col[0][i]) / 3.0;
  }
  double e = rel66(C, Cfd);
  std::printf("FDC %s %s err=%.3e\n", name.c_str(), reg_name(reg), e);
  gate(e <= 1.0e-7, "fdc", name, e, 1.0e-7);
  worst_fdc = std::max(worst_fdc, e);
}

// ---- WP-285 (G08): the HSsmall Masing rejoin measured from the last small-strain reset -----
// A flipped point A (initialize_state_with_history on the flip's route + applyStageTransition's
// restore: eps = eps0, e_dev = e_dev_ref = dev(eps0)) and its -sig03 twin B (the start route,
// eps = 0) at the same K0 stress, OCR 20 and mean-p stiffness (paraelastic), take the same
// committed increments d1 then -0.6 d1 (a full reversal: both non-virgin, H = -1.6 dev d1,
// gamma_hist_max = |dev d1|). Each ORIGIN probe is a Masing split (reload past gamma_hist_max) of a
// given reset class. Per row, fixed before the first run (2026-12-10):
//   class   the reset class (n_kept directions kept) holds, the split fires, and the state sits
//           away from every switch the FD steps (1e-8, 2e-8) could cross: min |vals_a Hhat_aa|
//           > 1e-10 (the reset test is at 1e-16), gamma margin > 1e-6, and for a partial reset
//           every kept/reset eigen-gap > 5 x kResetGapFloor of its scale (the floor is a separate
//           question, a WP-285 follow-up);
//   err     dGe_deps vs the Richardson FD of G_sec: <= 1e-5 (the GSEC FD bar, measured <= 2.7e-6);
//   twin    G_sec, H_new, gamma_hist_max and virgin of A against B: <= 1e-12 (the two differ by a
//           constant strain; round-off of eps0 + d against d is ~1e-16 relative of H);
//   twin_pre the pre-WP-268 transcription (old_hssmall_predictor), which measures from the origin
//           as the kernel did before WP-285, on A against B: > 1e-3 (break-the-gate);
// and the same states join FDC (C_alg vs the FD of the return map, <= 1e-7).
static HSParams g08_params() {
  HSParams p;
  p.E50_ref = 40000.0; p.Eoed_ref = 40000.0; p.Eur_ref = 120000.0; p.m = 0.5; p.c = 1.0;
  p.phi_deg = 35.0; p.psi_deg = 5.0; p.use_small_strain = true; p.G0_ref = 150000.0;
  p.gamma_07 = 2.0e-4; p.OCR = 20.0; p.stiff_stress = STIFF_MEAN_P;
  p.finalize();
  return p;
}
static const double G08_SIG[6]  = {74.3447, 174.3447, 74.3447, 0.0, 0.0, 0.0};
static const double G08_EPS0[6] = {0.0, 1.0e-3, 0.0, 0.0, 0.0, 0.0};
static const double G08_D1[6]   = {2.0e-5, 1.0e-4, -5.0e-5, 8.0e-5, 3.0e-5, -2.0e-5};
static void g08_states(const HSParams& p, HSState& a, HSState& b) {
  initialize_state_with_history(p, G08_SIG, a, ocr_path_for_route(OCR_PATH_K0NC, true));
  for (int i = 0; i < 6; ++i) a.eps[i] = G08_EPS0[i];
  const double ev = (G08_EPS0[0] + G08_EPS0[1] + G08_EPS0[2]) / 3.0;
  a.e_dev[0][0] = G08_EPS0[0] - ev;
  a.e_dev[1][1] = G08_EPS0[1] - ev;
  a.e_dev[2][2] = G08_EPS0[2] - ev;
  a.e_dev[0][1] = a.e_dev[1][0] = 0.5 * G08_EPS0[3];
  a.e_dev[1][2] = a.e_dev[2][1] = 0.5 * G08_EPS0[4];
  a.e_dev[0][2] = a.e_dev[2][0] = 0.5 * G08_EPS0[5];
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) a.e_dev_ref[i][j] = a.e_dev[i][j];
  initialize_state_with_history(p, G08_SIG, b, ocr_path_for_route(ocr_path_default(true, G08_SIG), false));
  for (double t : {1.0, -0.6}) {
    double ea[6], eb[6];
    for (int i = 0; i < 6; ++i) { eb[i] = t * G08_D1[i]; ea[i] = G08_EPS0[i] + eb[i]; }
    a = commit(p, a, ea);
    b = commit(p, b, eb);
  }
}
static double g08_twin(double Ga, double Gb, const HSState& na, const HSState& nb, double gha, double ghb) {
  double hmax = 0.0, dh = 0.0;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      hmax = std::max(hmax, std::fabs(na.H_hist[i][j]));
      dh = std::max(dh, std::fabs(na.H_hist[i][j] - nb.H_hist[i][j]));
    }
  double t = std::fabs(Ga - Gb) / std::fabs(Ga);
  t = std::max(t, dh / std::max(hmax, 1e-300));
  t = std::max(t, std::fabs(gha - ghb) / std::max(std::fabs(gha), 1e-300));
  if (na.is_virgin != nb.is_virgin) t = std::max(t, 1.0);
  return t;
}
static double worst_origin = 0.0, worst_origin_twin = 0.0, least_origin_pre = 1e300;
static int n_origin = 0;
static void origin_leg(const std::string& name, const HSParams& p, const HSState& a, const HSState& b,
                       const double P[6], int want_kept) {
  double ea[6], eb[6];
  for (int i = 0; i < 6; ++i) { eb[i] = P[i]; ea[i] = G08_EPS0[i] + P[i]; }
  // class: the predictor's own reset test and the floor's gap scale, on A
  double ev = ea[0] + ea[1] + ea[2], e[3][3], de[3][3], er[3][3], sr = 0.0;
  e[0][0] = ea[0] - ev / 3.0; e[1][1] = ea[1] - ev / 3.0; e[2][2] = ea[2] - ev / 3.0;
  e[0][1] = e[1][0] = 0.5 * ea[3]; e[1][2] = e[2][1] = 0.5 * ea[4]; e[0][2] = e[2][0] = 0.5 * ea[5];
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      de[i][j] = e[i][j] - a.e_dev[i][j];
      er[i][j] = e[i][j] - a.e_dev_ref[i][j];
      sr += er[i][j] * er[i][j];
    }
  double vals[3], vecs[3][3], w[3];
  sym_eigen_3x3(de, vals, vecs);
  int kept = 0;
  double minprod = 1e300, hn = 0.0;
  for (int k = 0; k < 3; ++k) {
    double h = 0.0;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) h += vecs[i][k] * a.H_hist[i][j] * vecs[j][k];
    w[k] = (vals[k] * h < -1.0e-16) ? 0.0 : 1.0;
    kept += (w[k] > 0.0) ? 1 : 0;
    minprod = std::min(minprod, std::fabs(vals[k] * h));
  }
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) hn += a.H_hist[i][j] * a.H_hist[i][j];
  const double lmax = std::max(std::fabs(vals[0]), std::max(std::fabs(vals[1]), std::fabs(vals[2])));
  const double gscale = std::max(lmax, std::sqrt(hn));
  double gapmin = 1e300;
  for (int k = 0; k < 3; ++k)
    for (int l = 0; l < 3; ++l)
      if (w[k] > 0.0 && !(w[l] > 0.0)) gapmin = std::min(gapmin, std::fabs(vals[k] - vals[l]) / gscale);
  const double gmargin = std::sqrt(2.0 * sr) - a.gamma_hist_max;
  gate(kept == want_kept, "origin_class_kept", name, kept, want_kept);
  gate(minprod > 1.0e-10, "origin_class_reset_margin", name, minprod, 1.0e-10);
  gate(gmargin > 1.0e-6, "origin_class_split_margin", name, gmargin, 1.0e-6);
  if (kept > 0 && kept < 3) gate(gapmin > 5.0 * kResetGapFloor, "origin_class_gap", name, gapmin, 5.0 * kResetGapFloor);
  // dGe_deps vs the Richardson FD of G_sec
  Trial t, tb;
  make_trial(p, a, ea, t);
  make_trial(p, b, eb, tb);
  double num = 0.0, den = 0.0;
  for (int j = 0; j < 6; ++j) {
    double d1 = fd_gsec(p, a, ea, j, 2.0e-8), d2 = fd_gsec(p, a, ea, j, 1.0e-8);
    double ref = (4.0 * d2 - d1) / 3.0;
    num = std::max(num, std::fabs(t.dGe[j] - ref));
    den = std::max(den, std::fabs(ref));
  }
  const double err = num / std::max(den, 1e-300);
  // the twin, through the shipped predictor and the pre-WP-268 transcription
  HSState na = a, nb = b, oa = a, ob = b;
  double Ga, Gb, Goa, Gob, C[6][6], dg[6], gha = 0.0, ghb = 0.0, ghoa = 0.0, ghob = 0.0;
  hssmall_predictor(p, a, ea, t.s_n, Ga, na.e_dev, na.H_hist, na.is_virgin, C, dg, &gha);
  hssmall_predictor(p, b, eb, tb.s_n, Gb, nb.e_dev, nb.H_hist, nb.is_virgin, C, dg, &ghb);
  old_hssmall_predictor(p, a, ea, t.s_n, Goa, oa.e_dev, oa.H_hist, oa.is_virgin, C, dg, &ghoa);
  old_hssmall_predictor(p, b, eb, tb.s_n, Gob, ob.e_dev, ob.H_hist, ob.is_virgin, C, dg, &ghob);
  bool split = !a.is_virgin && na.is_virgin;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) split = split && (na.H_hist[i][j] == er[i][j]);
  gate(split, "origin_class_split", name, split ? 1.0 : 0.0, 1.0);
  const double twin = g08_twin(Ga, Gb, na, nb, gha, ghb);
  const double twin_pre = g08_twin(Goa, Gob, oa, ob, ghoa, ghob);
  std::printf("ORIGIN %s kept=%d split=%d err=%.3e twin=%.3e twin_pre=%.3e minprod=%.3e gapmin=%.3e "
              "gmargin=%.3e G=%.6g\n", name.c_str(), kept, split ? 1 : 0, err, twin, twin_pre, minprod,
              (gapmin > 1e299) ? 0.0 : gapmin, gmargin, Ga);
  gate(err <= 1.0e-5, "origin_gsec", name, err, 1.0e-5);
  gate(twin <= 1.0e-12, "origin_twin", name, twin, 1.0e-12);
  gate(twin_pre > 1.0e-3, "origin_pre_wp285_must_miss", name, twin_pre, 1.0e-3);
  worst_origin = std::max(worst_origin, err);
  worst_origin_twin = std::max(worst_origin_twin, twin);
  least_origin_pre = std::min(least_origin_pre, twin_pre);
  ++n_origin;
}

int main() {
  // ===== LODE: hand derivatives vs dual; value bit-identity of the transcription =====
  {
    double worst = 0.0;
    bool bitid = true;
    for (int lode : {LODE_MC, LODE_MN}) {
      HSParams p = base_params(lode);
      for (int k = -100; k <= 100; ++k) {
        double x = 0.0099 * k;  // inside (-1, 1)
        double Th, dTh, k3, dk3, Ths, dThs, k1, dk1;
        lode_factors_and_derivs(p, x, Th, dTh, k3, dk3, Ths, dThs);
        k1_and_deriv(p, x, k1, dk1);
        double Thv, k3v, Thsv, k1v;
        lode_T<double>(p, x, Thv, k3v, Thsv, k1v);
        if (Thv != Th || k3v != k3 || Thsv != Ths || k1v != k1) bitid = false;
        Dual<1> xd = Dual<1>::variable(x, 0), a, b, c, d;
        lode_T<Dual<1> >(p, xd, a, b, c, d);
        double h[4] = {dTh, dk3, dThs, dk1}, r[4] = {a.d[0], b.d[0], c.d[0], d.d[0]};
        for (int i = 0; i < 4; ++i) worst = std::max(worst, std::fabs(h[i] - r[i]) / std::max(1.0, std::fabs(r[i])));
      }
    }
    std::printf("LODE err=%.3e value_bitid=%d\n", worst, bitid ? 1 : 0);
    if (!bitid) ++n_fail;
    gate(worst <= 1.0e-13, "lode", "all", worst, 1.0e-13);
  }

  // ===== scenarios =====
  std::vector<Scenario> S;
  for (int lode : {LODE_MC, LODE_MN}) {
    const char* L = (lode == LODE_MC) ? "mc" : "mn";
    HSParams p = base_params(lode);
    HSState st_ocr = init_state(p, SIG_OCR, 15.0), st_fail = init_state(p, SIG_FAIL, 15.0);
    HSState st_iso = init_state(p, SIG_ISO, 1.0, 0.05), st_k0 = init_state(p, SIG_K0, 1.0);
    HSState st_fc = init_state(p, SIG_FAIL, 1.0);
    auto add = [&](const std::string& n, const HSParams& pp, const HSState& s, const double e[6], int ex) {
      Scenario sc; sc.name = n + "_" + L; sc.p = pp; sc.st = s; std::memcpy(sc.eps, e, sizeof(sc.eps)); sc.expect = ex;
      S.push_back(sc);
    };
    add("shear", p, st_ocr, E_SH, REGIME_SHEAR);
    add("failure", p, st_fail, E_FL, REGIME_FAILURE);
    add("cap", p, st_iso, E_CP, REGIME_CAP);
    add("shear_cap", p, st_k0, E_SC, REGIME_SHEAR_CAP);
    add("failure_cap", p, st_fc, E_FC, REGIME_FAILURE_CAP);
    add("tension_corner", p, st_ocr, E_TC, REGIME_TENSION);
    // WP-210 q_tr -> 0: isotropic cap with a 1e-9 shear (main branch) and exactly 0 (iso branch)
    double e_q[6]; std::memcpy(e_q, E_ISO, sizeof(e_q)); e_q[3] = 1.0e-9;
    add("cap_qtr_1e-9", p, st_iso, e_q, REGIME_CAP);
    add("cap_qtr_0", p, st_iso, E_ISO, REGIME_CAP);
    // WP-285 (G15): the same isotropic cap step from a gamma_p-virgin state (committed gamma_p 0):
    // the reconstruction transcription's shear+cap limit scale is held bit for bit (FAILRECON)
    add("cap_qtr_0_gpvirgin", p, init_state(p, SIG_ISO, 1.0), E_ISO, REGIME_CAP);
    // tension cutoff above the apex: the other modes along t * E_TC
    {
      bool seen[4] = {false, false, false, false};
      for (int k = 1; k <= 300; ++k) {
        double e[6]; scaled(E_TC, 1.5 * k / 300.0, e);
        HSState sn; double C[6][6];
        if (return_map_3d_comp(p, st_ocr, e, sn, C) != REGIME_TENSION) continue;
        Trial t; make_trial(p, st_ocr, e, t);
        int m = tension_mode(p, st_ocr, t);
        if (!seen[m]) { seen[m] = true; char nm[64]; std::snprintf(nm, sizeof(nm), "tension_mode%d", m); add(nm, p, st_ocr, e, REGIME_TENSION); }
      }
    }
    // tension cutoff above the apex, modes 0 (q = q_tr), 2 (failure line), 3 (cap): a large
    // committed gamma_p keeps the shear surface away, so q sits on the limit that binds first
    {
      const double e_m0[6] = {-2.0e-2, -2.0e-2, -2.0e-2, 1.0e-4, 0.0, 0.0};
      const double e_m2[6] = {-2.0e-2, -2.0e-2, -2.0e-2, 5.0e-3, -1.0e-3, 5.0e-4};
      const double sig_lo[6] = {1.0, 1.0, 1.0, 0.0, 0.0, 0.0};
      add("tension_m0", p, st_iso, e_m0, REGIME_TENSION);
      add("tension_m2", p, st_iso, e_m2, REGIME_TENSION);
      add("tension_m3", p, init_state(p, sig_lo, 1.0, 0.05), e_m2, REGIME_TENSION);
    }
    // non-proportional committed path: shear, then compression, then a mixed probe
    {
      const double e1[6] = {6.0e-4, -2.0e-4, -2.0e-4, 4.0e-4, 0.0, 0.0};
      const double e2[6] = {1.4e-3, 4.0e-4, 1.0e-4, 4.0e-4, 2.0e-4, 0.0};
      const double e3[6] = {2.3e-3, 3.0e-4, 6.0e-4, 1.0e-4, 3.0e-4, -2.0e-4};
      HSState s1 = commit(p, st_k0, e1), s2 = commit(p, s1, e2);
      add("nonprop", p, s2, e3, -2);
    }
    // stiffness on the mean stress (STIFF_MEAN_P)
    {
      HSParams pm = p; pm.stiff_stress = STIFF_MEAN_P; pm.alpha_cap = -1.0; pm.beta_cap = -1.0; pm.finalize();
      add("shear_pmean", pm, init_state(pm, SIG_OCR, 15.0), E_SH, REGIME_SHEAR);
      add("shear_cap_pmean", pm, init_state(pm, SIG_K0, 1.0), E_SC, -2);
    }
    // HSsmall
    {
      HSParams ph = hss_params(lode);
      HSState h0 = init_state(ph, SIG_OCR, 5.0);
      const double e_pre[6]  = {2.0e-4, -1.0e-4, -1.0e-4, 1.5e-4, 0.0, 0.0};
      const double e_next[6] = {1.4e-3, -6.0e-4, -5.0e-4, 4.0e-4, -1.0e-4, 1.0e-4};
      const double e_unl[6]  = {-2.0e-4, 1.0e-4, 1.0e-4, -1.5e-4, 0.0, 0.0};
      const double e_cross[6] = {3.2e-4, -1.4e-4, -1.5e-4, 2.5e-4, -2.0e-5, 1.0e-5};
      HSState h1 = commit(ph, h0, e_pre), hu = commit(ph, h1, e_unl);
      add("hss_shear", ph, h1, e_next, REGIME_SHEAR);
      add("hss_masing_cross", ph, hu, e_cross, REGIME_SHEAR);
      add("hss_cap", ph, init_state(ph, SIG_ISO, 1.0, 0.05), E_CP, REGIME_CAP);
      add("hss_cap_qtr_0_gpvirgin", ph, init_state(ph, SIG_ISO, 1.0), E_ISO, REGIME_CAP);   // WP-285 (G15)
      add("hss_shear_cap", ph, init_state(ph, SIG_K0, 1.0), E_SC, -2);
      HSParams pr = pr_params(lode);
      HSState r0 = init_state(pr, PR_SIG0, 8.0), r1 = commit(pr, r0, PR_E0), r2 = commit(pr, r1, PR_E1);
      add("hss_partial_reversal", pr, r2, PR_E2, REGIME_SHEAR);
    }
    // near regime boundaries: bisect each regime switch along a ray, probe at t*(1 -/+ 1e-7)
    {
      struct Ray { const char* n; HSState s; const double* e; double tmax; };
      const Ray rays[] = {{"ray_sh", st_ocr, E_SH, 1.0}, {"ray_sc", st_k0, E_SC, 1.0},
                          {"ray_fl", st_fail, E_FL, 1.0}, {"ray_fc", st_fc, E_FC, 1.0},
                          {"ray_cp", st_iso, E_CP, 1.0}, {"ray_tc", st_ocr, E_TC, 1.5},
                          {"ray_ocr_fl", st_ocr, E_FL, 1.0}, {"ray_iso_sh", st_iso, E_SH, 3.0},
                          {"ray_iso_sc", st_iso, E_SC, 3.0}, {"ray_k0_sh", st_k0, E_SH, 2.0}};
      for (const Ray& r : rays) {
        int prev = -9; double tp = 0.0;
        for (int k = 0; k <= 400; ++k) {
          double tk = r.tmax * k / 400.0, e[6]; scaled(r.e, tk, e);
          HSState sn; double C[6][6];
          int rg = return_map_3d_comp(p, r.s, e, sn, C);
          if (prev != -9 && rg != prev) {
            double lo = tp, hi = tk;
            for (int it = 0; it < 60; ++it) {
              double mid = 0.5 * (lo + hi), em[6]; scaled(r.e, mid, em);
              HSState sm; double Cm[6][6];
              if (return_map_3d_comp(p, r.s, em, sm, Cm) == prev) lo = mid; else hi = mid;
            }
            for (double f : {1.0 - 1.0e-7, 1.0 + 1.0e-7}) {
              double e2[6]; scaled(r.e, (f < 1.0 ? lo : hi) * f, e2);
              HSState s2; double C2[6][6];
              int r2 = return_map_3d_comp(p, r.s, e2, s2, C2);
              if (r2 == REGIME_ELASTIC || r2 == REGIME_REFUSED) continue;
              char nm[96]; std::snprintf(nm, sizeof(nm), "%s_%s_to_%s_%s", r.n, reg_name(prev), reg_name(rg), f < 1.0 ? "below" : "above");
              add(nm, p, r.s, e2, r2);
            }
          }
          prev = rg; tp = tk;
        }
      }
    }
  }
  // WP-285 (G07): tension at the floored apex (p_cut = p_min - a, the pre-WP-285 kernel case (a))
  // goes through solve_tension_corner like the case above it: the hand sens must equal the dual IFT
  // sens, and C_alg the dual chain, in every mode found. Three decks, each with MC and MN: sigma_t
  // = 10 c cot phi (the old APEX row's deck), the T5 deck (c 0.02, phi 27.47, psi = phi: c cot phi
  // = 0.0385 < p_min = 0.1) and c = 0 (every cohesionless deck); the modes are found along three
  // rays from a low-stress state (the first tension return of each mode is kept).
  {
    struct FA { const char* name; double c, phi, psi, sigt_mult; };
    const FA fas[] = {{"apex_sigt", 5.0, 38.0, 10.0, 10.0},
                      {"apex_t5", 0.02, 27.47, 27.47, 0.0},
                      {"apex_c0", 0.0, 38.0, 10.0, 0.0}};
    const double sig_lo[6] = {2.0, 1.5, 1.2, 0.3, -0.2, 0.1};
    const double dirs[3][6] = {{-1.0e-4, -0.8e-4, -0.9e-4, 2.0e-4, -5.0e-5, 4.0e-5},
                               {-2.0e-4, -2.0e-4, -2.0e-4, 1.0e-6, 0.0, 0.0},
                               {-2.0e-4, -2.0e-4, -2.0e-4, 5.0e-5, -1.0e-5, 5.0e-6}};
    for (const FA& fa : fas) {
      for (int lode : {LODE_MC, LODE_MN}) {
        HSParams pa = base_params(lode);
        pa.c = fa.c; pa.phi_deg = fa.phi; pa.psi_deg = fa.psi; pa.K0nc = -1.0;
        pa.alpha_cap = -1.0; pa.beta_cap = -1.0;
        pa.sigma_t = (fa.c > 0.0) ? fa.sigt_mult * fa.c / std::tan(fa.phi * kPi / 180.0) : 0.0;
        if (!pa.finalize()) { std::printf("FAILPARAMS %s\n", fa.name); ++n_fail; continue; }
        HSState s0 = init_state(pa, sig_lo, 15.0);
        bool seen[4] = {false, false, false, false};
        for (const auto& d : dirs) {
          for (int k = 1; k <= 400; ++k) {
            double e[6]; scaled(d, 3.0 * k / 400.0, e);
            HSState sn; double C[6][6];
            if (return_map_3d_comp(pa, s0, e, sn, C) != REGIME_TENSION) continue;
            Trial t; make_trial(pa, s0, e, t);
            if (t.q_tr <= 1.0e-12) continue;
            int m = tension_mode(pa, s0, t);
            if (seen[m]) continue;
            seen[m] = true;
            Scenario sc; char nm[96];
            std::snprintf(nm, sizeof(nm), "tension_%s_m%d_%s", fa.name, m, lode == LODE_MC ? "mc" : "mn");
            sc.name = nm; sc.p = pa; sc.st = s0; std::memcpy(sc.eps, e, sizeof(sc.eps)); sc.expect = REGIME_TENSION;
            S.push_back(sc);
          }
        }
      }
    }
  }
  // the pre-WP-285 APEX row's state (sigma_t = 10 c cot phi, a deep isotropic extension from st_ocr):
  // now a floored-apex tension return like the ones above, gated the same way
  {
    HSParams pa = base_params(LODE_MC);
    pa.sigma_t = 10.0 * pa.c / std::tan(pa.phi_deg * kPi / 180.0);
    pa.finalize();
    Scenario sc; sc.name = "tension_apex_mc"; sc.p = pa; sc.st = init_state(pa, SIG_OCR, 15.0);
    const double e_tn[6] = {-2.0e-2, -2.0e-2, -2.0e-2, 0.0, 0.0, 0.0};
    std::memcpy(sc.eps, e_tn, sizeof(sc.eps)); sc.expect = REGIME_TENSION;
    S.push_back(sc);
  }
  // WP-285 part 3 (owner decision 2026-12-10, "floor mode 0 only where q_lim = 0, the stress-free
  // c' = 0 point"): the G14 sand (30000/30000/90000 m 0.5 phi 35 psi 5 nu 0.2) from the stress-free
  // state at zero strain, the first tangent of a stress-free stage-1 point. c' = 0: tension mode 0
  // with q_lim == 0 (cap collapsed to the apex), floored; c' = 1: mode 0 with q_lim > 0, not floored;
  // and the c' = 0 boundary rows (_hard_, _ulp_), not floored.
  // q_tr = 0, so each row stops at ISO after the FAILRECON gate (SFAPEX prints its class).
  for (int lode : {LODE_MC, LODE_MN}) {
    for (double c : {0.0, 1.0}) {
      HSParams ps;
      ps.E50_ref = 30000.0; ps.Eoed_ref = 30000.0; ps.Eur_ref = 90000.0; ps.m = 0.5; ps.c = c;
      ps.phi_deg = 35.0; ps.psi_deg = 5.0; ps.nu_ur = 0.2; ps.p_ref = 100.0; ps.Rf = 0.9; ps.lode_shape = lode;
      if (!ps.finalize()) { std::printf("FAILPARAMS sf_c%g\n", c); ++n_fail; continue; }
      const double zero6[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
      Scenario sc;
      initialize_state_with_history(ps, zero6, sc.st, OCR_PATH_K0NC);
      char nm[64];
      std::snprintf(nm, sizeof(nm), "tension_sf_c%d_zero_%s", static_cast<int>(c), lode == LODE_MC ? "mc" : "mn");
      sc.name = nm; sc.p = ps; std::memcpy(sc.eps, zero6, sizeof(sc.eps)); sc.expect = REGIME_TENSION;
      S.push_back(sc);
      if (c != 0.0) continue;
      // the boundary of the rule (review round 1): the same c' = 0 point at sigma = (3/32) I (exactly
      // isotropic, below p_cut = p_min) with the cap NOT collapsed, p_p = p_min (1 + 1e-12) (q_lim
      // 2.4e-7) or nextafter(p_min) (the deck's smallest positive q_lim): mode 0, no floor
      for (int v = 0; v < 2; ++v) {
        Scenario se = sc;
        for (int i = 0; i < 3; ++i) se.st.sig[i] = 0.09375;
        se.st.p_p = (v == 0) ? ps.p_min * (1.0 + 1.0e-12) : std::nextafter(ps.p_min, 2.0 * ps.p_min);
        std::snprintf(nm, sizeof(nm), "tension_sf_c0_%s_%s", v == 0 ? "hard" : "ulp", lode == LODE_MC ? "mc" : "mn");
        se.name = nm;
        S.push_back(se);
      }
    }
  }

  for (const Scenario& sc : S) probe(sc);

  // q_tr -> 0 limit (WP-210): kernel isotropic branch vs the dual at q_tr from a 1e-9 shear
  for (int lode : {LODE_MC, LODE_MN}) {
    HSParams p = base_params(lode);
    HSState st_iso = init_state(p, SIG_ISO, 1.0, 0.05);
    HSState s0, s1; double C0[6][6], C1[6][6];
    return_map_3d_comp(p, st_iso, E_ISO, s0, C0);
    double e_q[6]; std::memcpy(e_q, E_ISO, sizeof(e_q)); e_q[3] = 1.0e-9;
    int reg = return_map_3d_comp(p, st_iso, e_q, s1, C1);
    Trial t; make_trial(p, st_iso, e_q, t);
    double ps, qs, sens[2][4], Cd[6][6], sd[6];
    shipped_solve(p, st_iso, t, reg, ps, qs, sens);
    dual_full(p, st_iso, e_q, t, reg, -1, ps, qs, Cd, sd);
    std::printf("QTR0 %s iso_branch_vs_dual_at_qtr=%.2e err=%.3e\n", lode == LODE_MC ? "mc" : "mn", t.q_tr, rel66(C0, Cd));
    gate(rel66(C0, Cd) <= 1.0e-6, "qtr0", "gamma_p_0.05", rel66(C0, Cd), 1.0e-6);
  }
  // m2 (WP-268 review): the same limit at a gamma_p-VIRGIN isotropic state (gamma_p from the
  // initial stress, 0 at q = 0), along shear 12. Any q > 0 activates shear hardening there, so
  // the one-sided limit of the tangent is the shear+cap one. Measured, NOT gated here (strict
  // pytest xfail, issue 1201). WP-285 (G15) gave the isotropic branch the shear+cap limit at the
  // kernel's q = 0 Lode convention x = +1 (TXC; QTR0VT below, gated), but along shear 12 the
  // dual tangent carries an O(1) shear-normal Lode coupling (C[3][0], C[3][2]) that every
  // isotropic tangent leaves at zero: the "iso_floor" printed in QTR0VD is a lower bound of err
  // for ANY q_tr = 0 tangent, so this row cannot reach 1e-6 (quirk
  // WP-285-hs-isotropic-tangent-is-a-directional-limit).
  for (int lode : {LODE_MC, LODE_MN}) {
    HSParams p = base_params(lode);
    HSState st_v = init_state(p, SIG_ISO, 1.0);
    HSState s0, s1; double C0[6][6], C1[6][6];
    return_map_3d_comp(p, st_v, E_ISO, s0, C0);
    double e_q[6]; std::memcpy(e_q, E_ISO, sizeof(e_q)); e_q[3] = 1.0e-9;
    int reg = return_map_3d_comp(p, st_v, e_q, s1, C1);
    Trial t; make_trial(p, st_v, e_q, t);
    double ps, qs, sens[2][4], Cd[6][6], sd[6];
    shipped_solve(p, st_v, t, reg, ps, qs, sens);
    dual_full(p, st_v, e_q, t, reg, -1, ps, qs, Cd, sd);
    std::printf("QTR0V %s virgin regime_at_qtr=%s err=%.3e C00_ratio=%.4f C22_ratio=%.4f C33_ratio=%.4f\n",
                lode == LODE_MC ? "mc" : "mn", reg_name(reg), rel66(C0, Cd),
                C0[0][0] / Cd[0][0], C0[2][2] / Cd[2][2], C0[3][3] / Cd[3][3]);
  }

  // WP-285 (G15, issue 1201): the gamma_p-virgin isotropic cap tangent along TXC, the direction
  // the kernel's q = 0 convention names (invariants_and_lode_grad resolves q < 1e-12 to x = +1,
  // Theta = 1, zero Lode gradients). There the one-sided limit is a linear map (dx/dsig = 0), and
  // the isotropic branch must equal it:
  //   err     kernel q_tr = 0 tangent vs the dual at q_tr from a 1e-9 TXC strain, <= 1e-6 (the
  //           WP-268 QTR0 tolerance; the gap is O(q_tr), 1.4e-8 for the gamma_p 0.05 QTR0 rows);
  //   err_fd2 kernel tangent . d vs an independent ONE-SIDED second-order FD of the stress along
  //           d = TXC, (-3 s0 + 4 s(h) - s(2h)) / 2h at h = 1e-7, <= 1e-6 (a central FD straddles
  //           the kink at q = 0);
  //   err_old the pre-WP-285 cap-only tangent (old_isotropic_tangent) vs the same dual: must
  //           miss by > 1e-2 (break-the-gate; it is the 10-26 % defect of issue 1201).
  // Plain HS, MC and MN, sigma3 and mean-p stiffness, c = 5 and 0. HSsmall is in QTR0VD only:
  // its gamma_p-virgin point has a second, O(1) kink of its own (dGe/deps at gamma = 0).
  for (int lode : {LODE_MC, LODE_MN})
    for (int stiff : {STIFF_SIGMA3, STIFF_MEAN_P})
      for (double c : {5.0, 0.0}) {
        HSParams p = base_params(lode);
        p.stiff_stress = stiff; p.c = c; p.alpha_cap = -1.0; p.beta_cap = -1.0; p.finalize();
        char nm[64];
        std::snprintf(nm, sizeof(nm), "%s_%s_c%g", lode == LODE_MC ? "mc" : "mn",
                      stiff == STIFF_SIGMA3 ? "sigma3" : "pmean", c);
        HSState st = init_state(p, SIG_ISO, 1.0);
        HSState s0; double C0[6][6];
        int reg0 = return_map_3d_comp(p, st, E_ISO, s0, C0);
        if (!(st.gamma_p <= 1.0e-12) || reg0 != REGIME_CAP) {
          std::printf("FAILSTATE qtr0vt %s gamma_p=%.3e regime=%s\n", nm, st.gamma_p, reg_name(reg0));
          ++n_fail;
          continue;
        }
        const double d_txc[6] = {2.0, -1.0, -1.0, 0.0, 0.0, 0.0};
        double e_q[6];
        for (int i = 0; i < 6; ++i) e_q[i] = E_ISO[i] + 1.0e-9 * d_txc[i];
        HSState s1; double C1[6][6];
        int reg = return_map_3d_comp(p, st, e_q, s1, C1);
        Trial t; make_trial(p, st, e_q, t);
        double ps, qs, sens[2][4], Cd[6][6], sd[6];
        shipped_solve(p, st, t, reg, ps, qs, sens);
        dual_full(p, st, e_q, t, reg, -1, ps, qs, Cd, sd);
        Trial t0; make_trial(p, st, E_ISO, t0);
        double ps0, qs0, sens0[2][4], C_old[6][6];
        shipped_solve(p, st, t0, REGIME_CAP, ps0, qs0, sens0);
        old_isotropic_tangent(t0, sens0, C_old);
        double err = rel66(C0, Cd), err_old = rel66(C_old, Cd);
        // one-sided FD2 of the stress along TXC from the q_tr = 0 point
        const double h = 1.0e-7;
        double e1[6], e2[6];
        for (int i = 0; i < 6; ++i) { e1[i] = E_ISO[i] + h * d_txc[i]; e2[i] = E_ISO[i] + 2.0 * h * d_txc[i]; }
        HSState sa, sb; double Ca[6][6], Cb[6][6];
        return_map_3d_comp(p, st, e1, sa, Ca);
        return_map_3d_comp(p, st, e2, sb, Cb);
        double num = 0.0, num_old = 0.0, den = 0.0;
        for (int i = 0; i < 6; ++i) {
          double fd = (-3.0 * s0.sig[i] + 4.0 * sa.sig[i] - sb.sig[i]) / (2.0 * h);
          double cd = 0.0, co = 0.0;
          for (int j = 0; j < 6; ++j) { cd += C0[i][j] * d_txc[j]; co += C_old[i][j] * d_txc[j]; }
          num = std::max(num, std::fabs(fd - cd));
          num_old = std::max(num_old, std::fabs(fd - co));
          den = std::max(den, std::fabs(fd));
        }
        double err_fd2 = num / den, err_old_fd2 = num_old / den;
        std::printf("QTR0VT %s regime_at_qtr=%s q_tr=%.2e err=%.3e err_fd2=%.3e err_old=%.3e err_old_fd2=%.3e "
                    "C33_ratio=%.4f C33_ratio_old=%.4f\n",
                    nm, reg_name(reg), t.q_tr, err, err_fd2, err_old, err_old_fd2,
                    C0[3][3] / Cd[3][3], C_old[3][3] / Cd[3][3]);
        gate(err <= 1.0e-6, "qtr0v_txc", nm, err, 1.0e-6);
        gate(err_fd2 <= 1.0e-6, "qtr0v_txc_fd2", nm, err_fd2, 1.0e-6);
        gate(err_old > 1.0e-2, "qtr0v_txc_old_must_miss", nm, err_old, 1.0e-2);
      }

  // WP-285 (G15): off x = +-1 no q_tr = 0 tangent is exact (the limit depends on the Lode angle
  // of the perturbation and carries an O(1) n_s (x) q_tr dk/dx term), so the criterion fixed
  // before the change is "no direction worse than the shipped pre-WP-285 tangent". Metric: the
  // error along the step direction itself (what Newton's first iterate sees),
  //   err = |C d - C_dual d| / |C_dual d|,  C_dual the dual at the 1e-9 perturbation along d,
  // for the kernel tangent (err_new) and old_isotropic_tangent (err_old). Directions: TXE, shear
  // 12, x = 0 (1, -1, 0), a mixed one and 8 fixed pseudo-random deviatoric ones (splitmix64,
  // seed 1201: the same on every compiler). Plain HS (MC, MN): err_new < err_old, STRICT.
  // HSsmall: err_new <= err_old (non-strict). Its gamma_p-virgin point keeps an O(1) kink
  // (dGe/deps = G'(gamma) (2/gamma1) H1_dev at gamma = 0) that no tangent removes, so both are
  // ~1 there; G15 claims only that it is not made worse. iso_floor: max over the entries an
  // isotropic tangent leaves at zero (shear-normal and shear-shear off-diagonal) of |C_dual| /
  // max|C_dual| -- a lower bound of rel66 for ANY q_tr = 0 tangent (why the QTR0V xfail stays).
  {
    struct SplitMix {
      unsigned long long s;
      double next() {   // uniform in [-1, 1)
        unsigned long long z = (s += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        z = z ^ (z >> 31);
        return 2.0 * (static_cast<double>(z >> 11) * (1.0 / 9007199254740992.0)) - 1.0;
      }
    };
    struct Dir { std::string n; double d[6]; };
    std::vector<Dir> dirs;
    dirs.push_back({"txe", {-2.0, 1.0, 1.0, 0.0, 0.0, 0.0}});
    dirs.push_back({"d12", {0.0, 0.0, 0.0, 1.0, 0.0, 0.0}});
    dirs.push_back({"x0", {1.0, -1.0, 0.0, 0.0, 0.0, 0.0}});
    dirs.push_back({"mix", {1.0, 0.2, -1.2, 0.3, -0.2, 0.1}});
    SplitMix rng{1201ULL};
    for (int k = 0; k < 8; ++k) {
      Dir r; r.n = "rnd" + std::to_string(k);
      for (int i = 0; i < 6; ++i) r.d[i] = rng.next();
      dirs.push_back(r);
    }
    for (Dir& dd : dirs) {   // deviatoric, unit norm
      double m = (dd.d[0] + dd.d[1] + dd.d[2]) / 3.0;
      for (int i = 0; i < 3; ++i) dd.d[i] -= m;
      double nn = 0.0;
      for (int i = 0; i < 6; ++i) nn += dd.d[i] * dd.d[i];
      nn = std::sqrt(nn);
      for (int i = 0; i < 6; ++i) dd.d[i] /= nn;
    }
    auto along = [](const double A[6][6], const double B[6][6], const double d[6]) {
      double num = 0.0, den = 0.0;
      for (int i = 0; i < 6; ++i) {
        double a = 0.0, b = 0.0;
        for (int j = 0; j < 6; ++j) { a += A[i][j] * d[j]; b += B[i][j] * d[j]; }
        num += (a - b) * (a - b);
        den += b * b;
      }
      return std::sqrt(num / den);
    };
    for (int small = 0; small < 2; ++small)
      for (int lode : {LODE_MC, LODE_MN}) {
        HSParams p = small ? hss_params(lode) : base_params(lode);
        std::string set = std::string(small ? "hss_" : "hs_") + (lode == LODE_MC ? "mc" : "mn");
        HSState st = init_state(p, SIG_ISO, 1.0);
        HSState s0; double C0[6][6];
        int reg0 = return_map_3d_comp(p, st, E_ISO, s0, C0);
        if (!(st.gamma_p <= 1.0e-12) || reg0 != REGIME_CAP) {
          std::printf("FAILSTATE qtr0vd %s gamma_p=%.3e regime=%s\n", set.c_str(), st.gamma_p, reg_name(reg0));
          ++n_fail;
          continue;
        }
        Trial t0; make_trial(p, st, E_ISO, t0);
        double ps0, qs0, sens0[2][4], C_old[6][6];
        shipped_solve(p, st, t0, REGIME_CAP, ps0, qs0, sens0);
        old_isotropic_tangent(t0, sens0, C_old);
        for (const Dir& dd : dirs) {
          double e_q[6];
          for (int i = 0; i < 6; ++i) e_q[i] = E_ISO[i] + 1.0e-9 * dd.d[i];
          HSState s1; double C1[6][6];
          int reg = return_map_3d_comp(p, st, e_q, s1, C1);
          Trial t; make_trial(p, st, e_q, t);
          double ps, qs, sens[2][4], Cd[6][6], sd[6];
          shipped_solve(p, st, t, reg, ps, qs, sens);
          dual_full(p, st, e_q, t, reg, -1, ps, qs, Cd, sd);
          double err_new = along(C0, Cd, dd.d), err_old = along(C_old, Cd, dd.d);
          double mx = 0.0, fl = 0.0;
          for (int i = 0; i < 6; ++i)
            for (int j = 0; j < 6; ++j) {
              mx = std::max(mx, std::fabs(Cd[i][j]));
              bool iso_zero = ((i < 3) != (j < 3)) || (i >= 3 && j >= 3 && i != j);
              if (iso_zero) fl = std::max(fl, std::fabs(Cd[i][j]));
            }
          std::printf("QTR0VD %s %s x=%+.3f regime_at_qtr=%s err_new=%.3e err_old=%.3e rel66_new=%.3e "
                      "rel66_old=%.3e iso_floor=%.3e\n",
                      set.c_str(), dd.n.c_str(), t.x, reg_name(reg), err_new, err_old, rel66(C0, Cd),
                      rel66(C_old, Cd), fl / mx);
          std::string nm = set + "_" + dd.n;
          if (small) gate(err_new <= err_old, "qtr0vd_hss_no_worse", nm, err_new, err_old);
          else gate(err_new < err_old, "qtr0vd_no_worse", nm, err_new, err_old);
        }
      }
  }

  // the corner sens across the cap-hardening kink max(0, deps_v^pc), just past the
  // failure -> failure+cap switch along E_FC. Reference: a second-order ONE-SIDED FD of the
  // stress, (-3 s0 + 4 s(h) - s(2h)) / 2h, along four directions that stay in failure+cap
  // (the review's band2.cpp), for the shipped FD sens and for -cornerSens dual
  {
    HSParams p = base_params(LODE_MC), pd = p;
    pd.corner_sens = CORNER_SENS_DUAL;
    HSState st = init_state(p, SIG_FAIL, 1.0);
    double lo = 0.0, hi = 1.0;
    for (int it = 0; it < 80; ++it) {
      double mid = 0.5 * (lo + hi), e[6]; scaled(E_FC, mid, e);
      HSState sn; double C[6][6];
      if (return_map_3d_comp(p, st, e, sn, C) == REGIME_FAILURE_CAP) hi = mid; else lo = mid;
    }
    const double dirs[4][6] = {{2.5e-2, -9.0e-3, -9.0e-3, 3.0e-3, -1.0e-3, 1.0e-3}, {1, 1, 1, 0, 0, 0},
                               {1, 0.2, 0.1, 0.3, -0.2, 0.1}, {0.5, 1, 0.2, -0.4, 0.1, 0.3}};
    for (double dl : {1.0e-12, 3.0e-12, 1.0e-11, 1.0e-10, 1.0e-9, 1.0e-8, 1.0e-7, 1.0e-6, 1.0e-5, 1.0e-4, 1.0e-2}) {
      double e[6]; scaled(E_FC, hi * (1.0 + dl), e);
      HSState s0, s1; double Cf[6][6], Cd[6][6];
      int r = return_map_3d_comp(p, st, e, s0, Cf);
      return_map_3d_comp(pd, st, e, s1, Cd);
      Trial t; make_trial(p, st, e, t);
      double ps, qs, sens[2][4], r0, rr1, g, dv = 0.0, pp;
      if (shipped_solve(p, st, t, r, ps, qs, sens) && r == REGIME_FAILURE_CAP)
        eval_regime4_residuals<double>(p, ps, qs, t.p_tr, t.q_tr, t.Theta, t.k3, t.Ths, t.k1, t.Ke, t.Ge,
                                       st.gamma_p, st.p_p, st.void_ratio, true, r0, rr1, g, dv, pp);
      double worst_f = 0.0, worst_d = 0.0;
      int used = 0;
      for (int k = 0; k < 4; ++k) {
        double nd = 0.0, d[6];
        for (int i = 0; i < 6; ++i) nd += dirs[k][i] * dirs[k][i];
        for (int i = 0; i < 6; ++i) d[i] = dirs[k][i] / std::sqrt(nd);
        double best_f = 1e300, best_d = 1e300;
        for (double h : {1.0e-7, 1.0e-8}) {
          double e1[6], e2[6];
          for (int i = 0; i < 6; ++i) { e1[i] = e[i] + h * d[i]; e2[i] = e[i] + 2.0 * h * d[i]; }
          HSState a1, a2; double C[6][6];
          if (return_map_3d_comp(p, st, e1, a1, C) != REGIME_FAILURE_CAP) continue;
          if (return_map_3d_comp(p, st, e2, a2, C) != REGIME_FAILURE_CAP) continue;
          double nf = 0.0, ndl = 0.0, den = 0.0;
          for (int i = 0; i < 6; ++i) {
            double fd = (-3.0 * s0.sig[i] + 4.0 * a1.sig[i] - a2.sig[i]) / (2.0 * h);
            double cf = 0.0, cd = 0.0;
            for (int j = 0; j < 6; ++j) { cf += Cf[i][j] * d[j]; cd += Cd[i][j] * d[j]; }
            nf = std::max(nf, std::fabs(cf - fd)); ndl = std::max(ndl, std::fabs(cd - fd)); den = std::max(den, std::fabs(fd));
          }
          best_f = std::min(best_f, nf / den); best_d = std::min(best_d, ndl / den);
        }
        if (best_d < 1e300) { ++used; worst_f = std::max(worst_f, best_f); worst_d = std::max(worst_d, best_d); }
      }
      std::printf("BAND failure_cap dt/t=%.0e regime=%s deps_v_pc=%.3e dirs=%d err_fd=%.3e err_dual=%.3e\n",
                  dl, reg_name(r), dv, used, worst_f, worst_d);
      char nm[32]; std::snprintf(nm, sizeof(nm), "dt/t=%.0e", dl);
      if (used > 0) gate(worst_d <= 1.0e-5, "band_dual_vs_onesided_fd", nm, worst_d, 1.0e-5);
    }
  }

  // M2 (WP-268 review): the reset-projector derivative near a CROSS-cluster repeated
  // eigenvalue. Increment eigenvalues (2a, -a + d, -a - d), a = 1e-4, the near-equal pair
  // with opposite reset flags, a non-coaxial history scaled by s. Without the floor
  // max|C| grew like 1/d (1.1e15 at d/a = 3e-12 against 1.9e5); with kResetGapFloor it
  // must stay a few x the isotropic C_e, and above the floor stay exact (vs FD of G_sec).
  {
    HSParams p = hss_params(LODE_MC);
    p.psi_deg = 0.0; p.alpha_cap = -1.0; p.beta_cap = -1.0;
    p.finalize();
    const double ang[3] = {0.7, 0.4, 1.1};
    double Rx[3][3] = {{1, 0, 0}, {0, std::cos(ang[0]), -std::sin(ang[0])}, {0, std::sin(ang[0]), std::cos(ang[0])}};
    double Ry[3][3] = {{std::cos(ang[1]), 0, std::sin(ang[1])}, {0, 1, 0}, {-std::sin(ang[1]), 0, std::cos(ang[1])}};
    double Rz[3][3] = {{std::cos(ang[2]), -std::sin(ang[2]), 0}, {std::sin(ang[2]), std::cos(ang[2]), 0}, {0, 0, 1}};
    double T[3][3], Q[3][3];
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { T[i][j] = 0.0; for (int k = 0; k < 3; ++k) T[i][j] += Rx[i][k] * Ry[k][j]; }
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { Q[i][j] = 0.0; for (int k = 0; k < 3; ++k) Q[i][j] += T[i][k] * Rz[k][j]; }
    const double Hh[3][3] = {{0.2e-4, 0.3e-4, -0.2e-4}, {0.3e-4, 0.5e-4, 0.25e-4}, {-0.2e-4, 0.25e-4, -0.7e-4}};
    double worst_ratio = 0.0;
    struct Case { double sH, a; };
    for (const Case cs : {Case{0.1, 1e-4}, Case{1.0, 1e-4}, Case{3.0, 1e-4}, Case{10.0, 1e-4}, Case{1.0, 1e-5}}) {
      const double sH = cs.sH;
      HSState st;
      for (int i = 0; i < 6; ++i) { st.sig[i] = (i < 3) ? 100.0 : 0.0; st.eps[i] = 0.0; }
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
          st.e_dev[i][j] = 0.0;
          double v = 0.0;
          for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) v += Q[i][a] * sH * Hh[a][b] * Q[j][b];
          st.H_hist[i][j] = v;
        }
      st.is_virgin = false;
      st.gamma_hist_max = 1.0;
      const double a = cs.a;
      double hn = 0.0;
      for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) hn += st.H_hist[i][j] * st.H_hist[i][j];
      const double floor_rel = kResetGapFloor * std::max(2.0 * a, std::sqrt(hn)) / (2.0 * a);  // in d/a
      for (double rel : {3e-1, 1e-1, 3e-2, 1.1e-2, 9e-3, 1e-3, 1e-4, 1e-6, 1e-8, 1e-10, 1e-11, 3e-12, 1e-13}) {
        double dd = rel * a, L[3] = {2.0 * a, -a + dd, -a - dd}, A[3][3];
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { double v = 0.0; for (int k = 0; k < 3; ++k) v += Q[i][k] * L[k] * Q[j][k]; A[i][j] = v; }
        const double e[6] = {A[0][0], A[1][1], A[2][2], 2.0 * A[0][1], 2.0 * A[1][2], 2.0 * A[0][2]};
        double G = 0.0, ed[3][3], Hn[3][3], C[6][6], dG[6];
        bool v = false;
        hssmall_predictor(p, st, e, 1.0, G, ed, Hn, v, C, dG);
        double cm = 0.0;
        for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) cm = std::max(cm, std::fabs(C[i][j]));
        double ratio = cm / ((p.Kur_ref / p.Gur_ref + 4.0 / 3.0) * G);
        worst_ratio = std::max(worst_ratio, ratio);
        double fd_err = -1.0;
        if (rel > 1.05 * floor_rel) {   // above the floor the derivative is kept and exact
          double num = 0.0, den = 0.0;
          for (int j = 0; j < 6; ++j) {
            double ep[6], em[6], Gp, Gm, d2[6];
            for (int i = 0; i < 6; ++i) { ep[i] = e[i]; em[i] = e[i]; }
            double h = 1.0e-3 * dd;
            ep[j] += h; em[j] -= h;
            hssmall_predictor(p, st, ep, 1.0, Gp, ed, Hn, v, C, d2);
            hssmall_predictor(p, st, em, 1.0, Gm, ed, Hn, v, C, d2);
            num = std::max(num, std::fabs((Gp - Gm) / (2.0 * h) - dG[j]));
            den = std::max(den, std::fabs(dG[j]));
          }
          // relative to max(|dG/deps|, 1e-6 G / a): on the Gur clamp dG/deps is round-off (s = 10)
          fd_err = num / std::max(den, 1.0e-6 * G / a);
          char nm[64]; std::snprintf(nm, sizeof(nm), "s=%.1f a=%.0e d/a=%.0e", sH, a, rel);
          gate(fd_err <= 1.0e-5, "degen_exact_above_floor", nm, fd_err, 1.0e-5);
        }
        std::printf("DEGEN s=%.1f a=%.0e d/a=%.1e floor_d/a=%.2e max|C|/C_e=%.4f dGe_vs_fd=%.3e\n", sH, a, rel,
                    floor_rel, ratio, fd_err);
      }
    }
    gate(worst_ratio <= 3.0, "degen_bounded", "all", worst_ratio, 3.0);
    std::printf("DEGEN worst max|C|/C_e=%.4f floor=%.0e\n", worst_ratio, kResetGapFloor);
  }

  // break-the-gate legs on the regimes that carry each term
  {
    HSParams p = base_params(LODE_MC);
    HSParams ph = hss_params(LODE_MC);
    HSState h0 = init_state(ph, SIG_OCR, 5.0);
    const double e_pre[6]  = {2.0e-4, -1.0e-4, -1.0e-4, 1.5e-4, 0.0, 0.0};
    const double e_next[6] = {1.4e-3, -6.0e-4, -5.0e-4, 4.0e-4, -1.0e-4, 1.0e-4};
    Scenario a; a.name = "shear_mc"; a.p = p; a.st = init_state(p, SIG_OCR, 15.0); std::memcpy(a.eps, E_SH, sizeof(a.eps));
    Scenario b; b.name = "failure_mc"; b.p = p; b.st = init_state(p, SIG_FAIL, 15.0); std::memcpy(b.eps, E_FL, sizeof(b.eps));
    Scenario c; c.name = "hss_shear_mc"; c.p = ph; c.st = commit(ph, h0, e_pre); std::memcpy(c.eps, e_next, sizeof(c.eps));
    Scenario d; d.name = "tension_corner_mc"; d.p = p; d.st = init_state(p, SIG_OCR, 15.0); std::memcpy(d.eps, E_TC, sizeof(d.eps));
    Scenario e; e.name = "cap_mc"; e.p = p; e.st = init_state(p, SIG_ISO, 1.0, 0.05); std::memcpy(e.eps, E_CP, sizeof(e.eps));
    for (const Scenario* s : {&a, &b, &c, &d, &e}) mutants(*s, 1.0e-10);
  }

  // HSsmall dG_sec/deps and the IMPL-EX identity gate
  for (int lode : {LODE_MC, LODE_MN}) {
    const char* L = (lode == LODE_MC) ? "mc" : "mn";
    HSParams ph = hss_params(lode), p = base_params(lode);
    HSState h0 = init_state(ph, SIG_OCR, 5.0);
    const double e_pre[6]  = {2.0e-4, -1.0e-4, -1.0e-4, 1.5e-4, 0.0, 0.0};
    const double e_pre2[6] = {3.0e-4, -1.5e-4, -1.5e-4, 2.25e-4, 0.0, 0.0};
    const double e_unl[6]  = {-2.0e-4, 1.0e-4, 1.0e-4, -1.5e-4, 0.0, 0.0};
    const double e_cross[6] = {3.2e-4, -1.4e-4, -1.5e-4, 2.5e-4, -2.0e-5, 1.0e-5};
    const double e_small[6] = {2.0e-5, -1.0e-5, -1.0e-5, 1.5e-5, 5.0e-6, 0.0};
    HSState h1 = commit(ph, h0, e_pre), hu = commit(ph, h1, e_unl);
    std::string s(L);
    gsec_leg("virgin_first_" + s, ph, h0, e_pre, true);
    gsec_leg("virgin_small_" + s, ph, h0, e_small, true);
    gsec_leg("virgin_continue_" + s, ph, h1, e_pre2, true);
    gsec_leg("reversal_" + s, ph, h1, e_unl, false);
    gsec_leg("masing_cross_" + s, ph, hu, e_cross, false);
    implex_leg("hs_" + s, p, init_state(p, SIG_OCR, 15.0), E_SH, true);
    implex_leg("hss_virgin_first_" + s, ph, h0, e_pre, true);
    implex_leg("hss_virgin_small_" + s, ph, h0, e_small, true);
    implex_leg("hss_virgin_continue_" + s, ph, h1, e_pre2, true);
    implex_leg("hss_reversal_" + s, ph, h1, e_unl, false);
    implex_leg("hss_masing_cross_" + s, ph, hu, e_cross, false);
    // partial reversal (the defect WP-268 fixed) and a synthetic one
    HSParams pr = pr_params(lode);
    HSState r0 = init_state(pr, PR_SIG0, 8.0), r1 = commit(pr, r0, PR_E0), r2 = commit(pr, r1, PR_E1);
    const double e_ps[6] = {2.0e-4, -1.0e-4, 3.0e-4, 1.5e-4, 2.0e-4, -1.0e-4};
    gsec_leg("partial_reversal_" + s, pr, r2, PR_E2, false);
    gsec_leg("partial_synthetic_" + s, ph, h1, e_ps, false);
    implex_leg("hss_partial_reversal_" + s, pr, r2, PR_E2, false);
    implex_leg("hss_partial_synthetic_" + s, ph, h1, e_ps, false);
    // C_alg vs a Richardson FD of the whole return map, every HSsmall state
    const double e_next[6] = {1.4e-3, -6.0e-4, -5.0e-4, 4.0e-4, -1.0e-4, 1.0e-4};
    fdc_leg("hss_shear_" + s, ph, h1, e_next);
    fdc_leg("hss_masing_cross_" + s, ph, hu, e_cross);
    fdc_leg("hss_cap_" + s, ph, init_state(ph, SIG_ISO, 1.0, 0.05), E_CP);
    fdc_leg("hss_shear_cap_" + s, ph, init_state(ph, SIG_K0, 1.0), E_SC);
    fdc_leg("hss_partial_reversal_" + s, pr, r2, PR_E2);
    fdc_leg("hss_partial_synthetic_" + s, ph, h1, e_ps);
    fdc_leg("hs_shear_" + s, p, init_state(p, SIG_OCR, 15.0), E_SH);
  }

  // WP-285 (G08): Masing splits after a reset with stage-0 strain (e_dev_ref != 0)
  {
    HSParams p = g08_params();
    HSState a, b;
    g08_states(p, a, b);
    double Pn[6], Pf[6];
    for (int i = 0; i < 6; ++i) { Pn[i] = -1.5 * G08_D1[i]; Pf[i] = 1.5 * G08_D1[i]; }
    const double P1[6] = {-3.3e-5, -2.5e-5, 6.4e-5, 3.0e-5, -8.0e-5, 1.84e-4};
    const double P2[6] = {-3.3e-5, -3.0e-6, 1.2e-4, -1.45e-4, -1.0e-5, 1.59e-4};
    struct Row { const char* name; const double* P; int kept; };
    const Row rows[4] = {{"noreset_split", Pn, 3}, {"fullreset_split", Pf, 0},
                         {"partial1_split", P1, 1}, {"partial2_split", P2, 2}};
    for (const Row& r : rows) {
      origin_leg(r.name, p, a, b, r.P, r.kept);
      double ea[6];
      for (int i = 0; i < 6; ++i) ea[i] = G08_EPS0[i] + r.P[i];
      fdc_leg(std::string("origin_") + r.name, p, a, ea);
    }
    std::printf("ORIGINSUM rows=%d worst_err=%.3e worst_twin=%.3e least_twin_pre=%.3e\n", n_origin, worst_origin,
                worst_origin_twin, least_origin_pre);
  }

  // timing: return_map_3d_comp at the shear+cap state, -cornerSens fd vs dual, and the sens alone
  {
    HSParams p = base_params(LODE_MC), pd = p;
    pd.corner_sens = CORNER_SENS_DUAL;
    HSState st = init_state(p, SIG_K0, 1.0), sn;
    double C[6][6];
    const int N = 20000;
    volatile double sink = 0.0;
    double tf = 1e300, td = 1e300;
    for (int rep = 0; rep < 5; ++rep) {
      auto t0 = std::chrono::steady_clock::now();
      for (int k = 0; k < N; ++k) { return_map_3d_comp(p, st, E_SC, sn, C); sink = sink + C[0][0]; }
      auto t1 = std::chrono::steady_clock::now();
      for (int k = 0; k < N; ++k) { return_map_3d_comp(pd, st, E_SC, sn, C); sink = sink + C[0][0]; }
      auto t2 = std::chrono::steady_clock::now();
      tf = std::min(tf, std::chrono::duration<double, std::micro>(t1 - t0).count() / N);
      td = std::min(td, std::chrono::duration<double, std::micro>(t2 - t1).count() / N);
    }
    Trial t; make_trial(p, st, E_SC, t);
    double ps, qs, sens[2][4];
    shipped_solve(p, st, t, REGIME_SHEAR_CAP, ps, qs, sens);
    double ts_fd = 1e300, ts_d = 1e300;
    const int M = 200000;
    for (int rep = 0; rep < 5; ++rep) {
      auto t0 = std::chrono::steady_clock::now();
      for (int k = 0; k < M; ++k) {
        double r0 = 0, r1 = 0, g = 0, e = 0, pp = 0;
        for (int f = 0; f < 10; ++f)   // the FD sens is 10 residual evaluations
          eval_regime4_residuals<double>(p, ps + 1e-9 * f, qs, t.p_tr, t.q_tr, t.Theta, t.k3, t.Ths, t.k1, t.Ke, t.Ge,
                                         st.gamma_p, st.p_p, st.void_ratio, false, r0, r1, g, e, pp);
        sink = sink + r0;
      }
      auto t1 = std::chrono::steady_clock::now();
      for (int k = 0; k < M; ++k) {
        regime4_sens_dual(p, ps, qs, t.p_tr, t.q_tr, t.Theta, t.dTheta_dx, t.k3, t.dk3_dx, t.Ths, t.dThs_dx,
                          t.k1, t.dk1_dx, t.Ke, t.Ge, st.gamma_p, st.p_p, st.void_ratio, false, sens);
        sink = sink + sens[0][0];
      }
      auto t2 = std::chrono::steady_clock::now();
      ts_fd = std::min(ts_fd, std::chrono::duration<double, std::micro>(t1 - t0).count() / M);
      ts_d = std::min(ts_d, std::chrono::duration<double, std::micro>(t2 - t1).count() / M);
    }
    std::printf("TIMING return_map_shear_cap_us fd=%.3f dual=%.3f sens_only_us fd=%.4f dual=%.4f\n", tf, td, ts_fd, ts_d);
  }

  std::printf("SUMMARY worst_sens_hand=%.3e worst_full_hand=%.3e worst_sens_fd=%.3e worst_full_fd=%.3e "
              "worst_full_dualopt=%.3e worst_resid=%.3e worst_implex=%.3e worst_implex_fd=%.3e "
              "worst_gsec=%.3e worst_gsec_pre_wp268=%.3e worst_fdc=%.3e scenarios=%d\n",
              worst_sens, worst_full, worst_fd_sens, worst_fd_full, worst_full_dualopt, worst_resid,
              worst_implex, worst_implex_fd, worst_gsec, worst_gsec_old, worst_fdc, (int)S.size());
  std::printf(n_fail == 0 ? "LADRUNO_HS_DUAL_OK\n" : "LADRUNO_HS_DUAL_FAIL %d\n", n_fail);
  return n_fail == 0 ? 0 : 1;
}
