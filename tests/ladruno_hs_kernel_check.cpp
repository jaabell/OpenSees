// Standalone C++17 verification harness for SRC/material/nD/LadrunoHSKernel.h.
// Compiles with zero OpenSees dependencies:
//   g++ -O2 -std=c++17 tests/ladruno_hs_kernel_check.cpp -I SRC/material/nD -o ladruno_hs_kernel_check
// or:
//   cl /EHsc /O2 /std:c++17 tests\ladruno_hs_kernel_check.cpp /I SRC\material\nD

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <iomanip>
#include <string>
#include <vector>

#include "LadrunoHSKernel.h"

using namespace LadrunoHSKernel;

static double frob_norm_diff(const double A[6][6], const double B[6][6]) {
  double s = 0.0;
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j) {
      double d = A[i][j] - B[i][j];
      s += d * d;
    }
  return std::sqrt(s);
}

static double frob_norm(const double A[6][6]) {
  double s = 0.0;
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j)
      s += A[i][j] * A[i][j];
  return std::sqrt(s);
}

static bool check_fd_tangent(
    const HSParams& p,
    const HSState& st_base,
    const double eps_target[6],
    ActiveRegime expected_reg,
    const char* label) {
  HSState st_alg;
  double C_alg[6][6];
  ActiveRegime reg = return_map_3d_comp(p, st_base, eps_target, st_alg, C_alg);
  if (reg != expected_reg) {
    std::fprintf(stderr, "FAIL [%s]: regime=%d != expected=%d\n",
                 label, static_cast<int>(reg), static_cast<int>(expected_reg));
    return false;
  }

  const double delta = 1.0e-7;
  double C_fd[6][6];
  for (int j = 0; j < 6; ++j) {
    double ep[6], em[6];
    for (int i = 0; i < 6; ++i) {
      ep[i] = eps_target[i];
      em[i] = eps_target[i];
    }
    ep[j] += delta;
    em[j] -= delta;
    HSState sp, sm;
    double Cp[6][6], Cm[6][6];
    return_map_3d_comp(p, st_base, ep, sp, Cp);
    return_map_3d_comp(p, st_base, em, sm, Cm);
    for (int i = 0; i < 6; ++i) {
      C_fd[i][j] = (sp.sig[i] - sm.sig[i]) / (2.0 * delta);
    }
  }

  double rel_err = frob_norm_diff(C_alg, C_fd) / std::max(1.0, frob_norm(C_fd));
  if (rel_err > 1.0e-7) {
    std::fprintf(stderr, "FAIL [%s]: FD rel_err=%.3e > 1e-7\n", label, rel_err);
    return false;
  }
  return true;
}

#ifndef LADRUNO_HS_CHECK_PRE_WP268_KERNEL
// WP-282 (G03): initialize_state_with_history, the one OCR/POP initial state of every route.
// Built only against the current header (the pre-WP-268 one has no such function) and printing
// only to stderr, so the WP-268 bit-identity lane, which compares this harness's stdout across
// the two headers, is unchanged (quirk "A new check in ladruno_hs_kernel_check.cpp ...").
//   * INITHIST <id> <p_p> <gamma_p> lines (stderr): parsed by test_ladruno_hs_kernel_cpp.py and
//     compared with tests/ladruno_hs_reference.py at rel 1e-12 (that file's bar for state fields).
//     The table is mirrored there as _G03_INITHIST: keep the two in step.
//   * exit 21 (G03's slot of the WP-282 allocation): the normally consolidated path, the radial
//     path with POP = 0, and the `auto` start at an isotropic -sig0/-sig03 with any OCR / POP
//     (review finding 3), are NOT bit-identical to the memory-free primitive; or a named vertical
//     axis with zero vertical stress does not give sigma_v = 0 (review finding 1).
static bool same_init_state(const HSState& a, const HSState& b) {
  if (std::memcmp(&a.p_p, &b.p_p, sizeof(double)) != 0) return false;
  if (std::memcmp(&a.gamma_p, &b.gamma_p, sizeof(double)) != 0) return false;
  if (std::memcmp(a.sig, b.sig, sizeof(a.sig)) != 0) return false;
  return std::memcmp(&a.void_ratio, &b.void_ratio, sizeof(double)) == 0;
}

static int check_g03_initialize_with_history() {
  struct Case { int id; double c, K0nc, OCR, pop; double sig[6]; int path; };
  const Case cases[] = {
      {1, 0.0, 0.5, 1.0, 50.0, {100.0, 50.0, 50.0, 0.0, 0.0, 0.0}, OCR_PATH_K0NC},        // A
      {2, 0.0, 0.5, 1.5, 0.0, {100.0, 50.0, 50.0, 0.0, 0.0, 0.0}, OCR_PATH_K0NC},         // B
      {3, 0.0, 0.5, 1.5, 0.0, {100.0, 70.0, 70.0, 0.0, 0.0, 0.0}, OCR_PATH_K0NC},         // D
      {4, 0.0, 0.5, 1.5, 0.0, {100.0, 70.0, 70.0, 0.0, 0.0, 0.0}, OCR_PATH_RADIAL},       // D radial
      {5, 0.0, 0.5, 1.0, 50.0, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, OCR_PATH_K0NC},            // E
      {6, 10.0, 0.4264, 2.5, 0.0, {95.0, 40.5, 40.5, 0.0, 0.0, 0.0}, OCR_PATH_K0NC},      // c 10 gravity
      {7, 0.0, -1.0, 2.5, 0.0, {100.0, 100.0, 100.0, 21.875, 0.0, 0.0}, OCR_PATH_K0NC},   // sheared: eigen
      {8, 0.0, 0.5, 1.0, 50.0, {100.0, 70.0, 70.0, 0.0, 0.0, 0.0}, OCR_PATH_RADIAL},      // radial, lam = 1.5
      {9, 0.0, -1.0, 2.5, 0.0, {100.0, 100.0, 100.0, 21.875, 0.0, 0.0}, OCR_PATH_RADIAL}, // sheared radial
      {10, 10.0, 0.4264, 1.0, 30.0, {95.0, 40.5, 40.5, 0.0, 0.0, 0.0}, OCR_PATH_RADIAL},  // c 10 radial, POP
      {11, 10.0, 0.4264, 1.0, 30.0, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, OCR_PATH_RADIAL},     // stress-free radial
      {12, 0.0, 0.5, 1.2, 50.0, {100.0, 50.0, 50.0, 0.0, 0.0, 0.0}, OCR_PATH_K0NC},       // OCR and POP
  };
  auto host = [](double c, double K0nc, double OCR, double pop) {
    HSParams p;
    p.E50_ref = 35000.0; p.Eoed_ref = 35000.0; p.Eur_ref = 105000.0; p.m = 0.5;
    p.c = c; p.phi_deg = 42.0; p.psi_deg = 12.0; p.K0nc = K0nc; p.OCR = OCR; p.pop = pop;
    return p;
  };
  for (const Case& cs : cases) {
    HSParams p = host(cs.c, cs.K0nc, cs.OCR, cs.pop);
    if (!p.finalize()) return 21;
    HSState st;
    initialize_state_with_history(p, cs.sig, st, cs.path);
    std::cerr << std::setprecision(17) << "INITHIST " << cs.id << " " << st.p_p << " "
              << st.gamma_p << "\n";
    // Aliasing: the stage route passes the state's own stress as the input.
    HSState st_alias;
    for (int i = 0; i < 6; ++i) st_alias.sig[i] = cs.sig[i];
    initialize_state_with_history(p, st_alias.sig, st_alias, cs.path);
    if (!same_init_state(st, st_alias)) {
      std::fprintf(stderr, "FAIL [g03 alias %d]: st.sig as the input changed the result\n", cs.id);
      return 21;
    }
  }

  // Bit-identity with the memory-free primitive: every NC input on both paths, and radial with
  // POP = 0 (the pre-G03 -sig0/-sig03 arithmetic, kept by -ocrPath radial).
  const double sigs[][6] = {{100.0, 50.0, 50.0, 0.0, 0.0, 0.0},
                            {120.0, 60.0, 60.0, 0.0, 0.0, 0.0},
                            {100.0, 80.0, 120.0, 0.0, 0.0, 0.0},
                            {150.0, 95.0, 65.0, 12.0, -8.0, 5.0},
                            {100.0, 100.0, 100.0, 21.875, 0.0, 0.0},
                            {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}};
  for (double c : {0.0, 10.0}) {
    for (const auto& s : sigs) {
      HSParams p_nc = host(c, 0.5, 1.0, 0.0);
      if (!p_nc.finalize()) return 21;
      for (int path : {OCR_PATH_K0NC, OCR_PATH_RADIAL}) {
        HSState a, b;
        initialize_state_with_history(p_nc, s, a, path);
        initialize_state_from_stress(p_nc, s, b);
        if (!same_init_state(a, b)) {
          std::fprintf(stderr, "FAIL [g03 NC bit-identity]: c=%g path=%d p_p %.17g vs %.17g\n", c, path,
                       a.p_p, b.p_p);
          return 21;
        }
      }
      for (double ocr : {1.5, 8.0}) {
        HSParams p_oc = host(c, 0.38, ocr, 0.0);
        if (!p_oc.finalize()) return 21;
        HSState a, b;
        initialize_state_with_history(p_oc, s, a, OCR_PATH_RADIAL);
        initialize_state_from_stress(p_oc, s, b);
        if (!same_init_state(a, b)) {
          std::fprintf(stderr, "FAIL [g03 radial bit-identity]: c=%g OCR=%g p_p %.17g vs %.17g\n", c,
                       ocr, a.p_p, b.p_p);
          return 21;
        }
      }
    }
  }

  // WP-282 review (finding 3): `-ocrPath auto` at an isotropic -sig0/-sig03 START is the pre-WP-282
  // arithmetic bit for bit, the primitive with OCR and POP, also with POP > 0, on the (s, s, 0)
  // start stress of a condensed view and below p_min; the flip takes k0nc.
  if (ocr_path_for_route(OCR_PATH_AUTO_ISO, false) != OCR_PATH_AUTO_ISO ||
      ocr_path_for_route(OCR_PATH_AUTO_ISO, true) != OCR_PATH_K0NC) {
    std::fprintf(stderr, "FAIL [g03 auto route]: ocr_path_for_route(AUTO_ISO)\n");
    return 21;
  }
  const double iso_sigs[][6] = {{73.1, 73.1, 73.1, 0.0, 0.0, 0.0},
                                {100.0, 100.0, 100.0, 0.0, 0.0, 0.0},
                                {73.1, 73.1, 0.0, 0.0, 0.0, 0.0},
                                {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}};
  const double oc_pairs[][2] = {{1.0, 50.0}, {1.2, 50.0}, {1.7, 0.0}};
  for (double c : {0.0, 10.0}) {
    for (const auto& s : iso_sigs) {
      for (const auto& op : oc_pairs) {
        HSParams p_oc = host(c, 0.5, op[0], op[1]);
        if (!p_oc.finalize()) return 21;
        HSState a, b;
        initialize_state_with_history(p_oc, s, a, OCR_PATH_AUTO_ISO);
        initialize_state_from_stress(p_oc, s, b);
        if (!same_init_state(a, b)) {
          std::fprintf(stderr, "FAIL [g03 auto bit-identity]: c=%g OCR=%g POP=%g s=%g,%g,%g p_p %.17g vs %.17g\n",
                       c, op[0], op[1], s[0], s[1], s[2], a.p_p, b.p_p);
          return 21;
        }
      }
    }
  }

  // WP-282 review (finding 1): a named vertical axis with zero vertical stress is sigma_v = 0, so
  // sigma_p = max(OCR 0, 0 + POP) = 0 with POP = 0: the current state, no OC memory (before, a
  // sig_v <= 0 fell back to sigma_1 and seeded sigma_p = OCR sigma_1).
  {
    const double s[6] = {100.0, 0.0, 100.0, 0.0, 0.0, 0.0};
    HSParams p_oc = host(0.0, 0.5, 4.0, 0.0);
    if (!p_oc.finalize()) return 21;
    HSState a, b;
    initialize_state_with_history(p_oc, s, a, OCR_PATH_K0NC, 0.0);
    initialize_state_from_stress(p_oc, s, b, 1.0, 0.0);
    if (!same_init_state(a, b)) {
      std::fprintf(stderr, "FAIL [g03 sig_v = 0]: p_p %.17g vs %.17g\n", a.p_p, b.p_p);
      return 21;
    }
  }
  return 0;
}

// WP-282 (G06): HSParams::zero_step_return, the strength-reduction mode's zero-step return. Built
// only against the current header (the pre-WP-268 one has no such field) and printing only to
// stderr, like the G03 block above.
//   * the Msf update of the material (tan(phi) and c divided by F = 1.5, psi = min(psi, phi), the
//     cap alpha / beta and K0nc kept because they are > 0) applied to a state that is admissible
//     at phi 35 and outside the reduced surfaces (OCR 2, so the cap is not active);
//   * flag off (the shipped default): a zero strain increment is the nil-step shortcut, ELASTIC
//     and the stress bit for bit; else exit 22;
//   * flag on: a non-elastic regime, Theta q - M_c (p + a) <= 1e-9 (p + a) and a finite C_alg;
//     else exit 23;
//   * ZEROSTEP <regime> <sig 6> <gamma_p> <p_p> (stderr): compared with the oracle's
//     return_map_3d on the same inputs by test_ladruno_hs_kernel_cpp.py (rel 1e-12). The inputs
//     are mirrored there as _G06_ZEROSTEP: keep the two in step.
static int check_g06_zero_step() {
  HSParams p;
  p.E50_ref = 35000.0; p.Eoed_ref = 35000.0; p.Eur_ref = 105000.0; p.m = 0.5;
  p.c = 5.0; p.phi_deg = 35.0; p.psi_deg = 5.0;
  if (!p.finalize()) return 22;
  const double sig[6] = {180.0, 80.0, 100.0, 40.0, 0.0, 0.0};
  HSState st;
  initialize_state_from_stress(p, sig, st, 2.0);
  const double F = 1.5;
  HSParams pr = p;
  pr.phi_deg = std::atan(std::tan(p.phi_deg * (kPi / 180.0)) / F) * (180.0 / kPi);
  pr.c       = p.c / F;
  pr.psi_deg = std::min(p.psi_deg, pr.phi_deg);
  if (!pr.finalize()) return 22;
  if (pr.alpha_cap != p.alpha_cap || pr.beta_cap != p.beta_cap || pr.K0nc != p.K0nc) {
    std::fprintf(stderr, "FAIL [g06 frozen cap]: finalize moved alpha, beta or K0nc\n");
    return 22;
  }

  HSState out;
  double C[6][6];
  ActiveRegime reg = return_map_3d_comp(pr, st, st.eps, out, C);
  if (reg != REGIME_ELASTIC || std::memcmp(out.sig, st.sig, sizeof(st.sig)) != 0) {
    std::fprintf(stderr, "FAIL [g06 nil step]: flag off gave regime %d or moved the stress\n",
                 static_cast<int>(reg));
    return 22;
  }

  pr.zero_step_return = true;
  reg = return_map_3d_comp(pr, st, st.eps, out, C);
  double pm = 0.0, q = 0.0, x = 1.0, Th = 1.0, dq[6], dTh[6];
  invariants_and_lode_grad(pr, out.sig, pm, q, x, Th, dq, dTh);
  const double p_hat = pm + pr.a_apex;
  const double f_fail = Th * q - pr.M_c * p_hat;
  bool finite = true;
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j) finite = finite && std::isfinite(C[i][j]);
  if (reg == REGIME_ELASTIC || reg == REGIME_REFUSED || !(f_fail <= 1.0e-9 * p_hat) || !finite) {
    std::fprintf(stderr, "FAIL [g06 zero-step return]: regime %d f_fail %.6e p_hat %.6e finite %d\n",
                 static_cast<int>(reg), f_fail, p_hat, static_cast<int>(finite));
    return 23;
  }
  std::cerr << std::setprecision(17) << "ZEROSTEP " << static_cast<int>(reg);
  for (int i = 0; i < 6; ++i) std::cerr << " " << out.sig[i];
  std::cerr << " " << out.gamma_p << " " << out.p_p << "\n";
  return 0;
}

// WP-285 (G15, issue 1201): the isotropic cap tangent at a gamma_p-virgin isotropic state (the
// base deck, sig 100 iso, OCR 1, so the committed gamma_p is 0) under the isotropic step
// {2e-3, 2e-3, 2e-3, 0, 0, 0}: q_tr = 0, the isotropic branch, and the tangent-only shear+cap limit
// scale. Prints only to stderr (the WP-268 lane compares stdout across headers), no exit code:
//   * QTR0V <lode> <regime> <36 C_alg entries row by row> (stderr): compared with the oracle's
//     return_map_3d on the same inputs by test_ladruno_hs_kernel_cpp.py (rel 1e-7, the file's
//     tangent-entry bar). The inputs are mirrored there as _G15_QTR0V: keep the two in step.
static void check_g15_qtr0v_tangent() {
  for (int lode : {LODE_MC, LODE_MN}) {
    HSParams p;
    p.E50_ref = 37000.0; p.Eoed_ref = 29600.0; p.Eur_ref = 90000.0; p.m = 0.50; p.c = 5.0;
    p.phi_deg = 38.0; p.psi_deg = 10.0; p.K0nc = 0.38; p.lode_shape = lode;
    if (!p.finalize()) continue;
    const double sig_iso[6] = {100.0, 100.0, 100.0, 0.0, 0.0, 0.0};
    const double e_iso[6]   = {2.0e-3, 2.0e-3, 2.0e-3, 0.0, 0.0, 0.0};
    HSState st, out;
    initialize_state_from_stress(p, sig_iso, st, 1.0);
    double C[6][6];
    ActiveRegime reg = return_map_3d_comp(p, st, e_iso, out, C);
    std::cerr << std::setprecision(17) << "QTR0V " << lode << " " << static_cast<int>(reg);
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) std::cerr << " " << C[i][j];
    std::cerr << "\n";
  }
}

// WP-285 (G08): the HSsmall extended-Masing rejoin measures the deviatoric strain since the last
// small-strain reset (HSState::e_dev_ref). Built only against the current header (the pre-WP-268
// one has no e_dev_ref) and printing only to stderr (the WP-268 lane compares stdout):
//   * exit 25 (G08's slots of the WP-285 allocation are 24-25): initialize_state_from_stress does
//     not zero e_dev_ref;
//   * exit 24: a staged point A (initialize_state_with_history on the flip's route, then the
//     flip's restore of LadrunoHS::applyStageTransition: eps = eps0, e_dev = e_dev_ref =
//     dev(eps0)) and its -sig03 twin B (the start route, eps = 0) at the same stress, driven by the
//     same strain increments through return_map_3d_comp, differ by more than 1e-10 relative
//     (max_k |sig_A - sig_B|_inf / max_k |sig_A|_inf; the oracle measures 0 and 4.8e-14);
//   * ORIGIN <id> <regime> <sig 6> <gamma_hist_max> <H 00 11 22 01 12 02> <is_virgin> (stderr):
//     A at the end of each path, compared with tests/ladruno_hs_reference.py by
//     test_ladruno_hs_kernel_cpp.py at rel 1e-12 (state values only). The inputs are mirrored
//     there as _G08_ORIGIN: keep the two in step.
// Paths (kernel sign, compression positive; the gamma grid g = a + (b - a) k / n, mirrored):
//   1  OCR 20, stiff p (paraelastic): gamma 0 -> 1e-4 (10) -> -1e-4 (20) -> 2e-4 (30), eps_yy fixed
//      (the T4 flip leg of tests/test_wp285_g08_hssmall_strain_origin.py);
//   2  normally consolidated: gamma 0 -> 1e-4 (10) -> -1e-4 (20) -> 1.5e-4 (25), eps_yy += 0.2 x
//      cumulative |dgamma| (the T1 compaction twin).
static int check_g08_strain_origin() {
  {
    HSParams p;
    p.E50_ref = 40000.0; p.Eoed_ref = 40000.0; p.Eur_ref = 120000.0; p.m = 0.5;
    p.c = 1.0; p.phi_deg = 35.0; p.psi_deg = 5.0;
    if (!p.finalize()) return 25;
    HSState st;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) st.e_dev_ref[i][j] = 1.0;
    const double sig[6] = {100.0, 50.0, 60.0, 5.0, 0.0, 0.0};
    initialize_state_from_stress(p, sig, st);
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        if (st.e_dev_ref[i][j] != 0.0) {
          std::fprintf(stderr, "FAIL [g08 init]: e_dev_ref[%d][%d] = %.3e after initialize_state_from_stress\n",
                       i, j, st.e_dev_ref[i][j]);
          return 25;
        }
  }
  const double sig[6]  = {74.3447, 174.3447, 74.3447, 0.0, 0.0, 0.0};
  const double eps0[6] = {0.0, 1.0e-3, 0.0, 0.0, 0.0, 0.0};
  for (int id : {1, 2}) {
    HSParams p;
    p.E50_ref = 40000.0; p.Eoed_ref = 40000.0; p.Eur_ref = 120000.0; p.m = 0.5;
    p.c = 1.0; p.phi_deg = 35.0; p.psi_deg = 5.0;
    p.use_small_strain = true; p.G0_ref = 150000.0; p.gamma_07 = 2.0e-4;
    if (id == 1) { p.OCR = 20.0; p.stiff_stress = STIFF_MEAN_P; }
    if (!p.finalize()) return 24;
    HSState a, b;
    initialize_state_with_history(p, sig, a, ocr_path_for_route(OCR_PATH_K0NC, true));
    for (int i = 0; i < 6; ++i) a.eps[i] = eps0[i];
    const double ev = (eps0[0] + eps0[1] + eps0[2]) / 3.0;
    a.e_dev[0][0] = eps0[0] - ev;
    a.e_dev[1][1] = eps0[1] - ev;
    a.e_dev[2][2] = eps0[2] - ev;
    a.e_dev[0][1] = a.e_dev[1][0] = 0.5 * eps0[3];
    a.e_dev[1][2] = a.e_dev[2][1] = 0.5 * eps0[4];
    a.e_dev[0][2] = a.e_dev[2][0] = 0.5 * eps0[5];
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) a.e_dev_ref[i][j] = a.e_dev[i][j];
    initialize_state_with_history(p, sig, b, ocr_path_for_route(ocr_path_default(true, sig), false));
    const double ga = 1.0e-4, cc = (id == 1) ? 0.0 : 0.2;
    const int n_leg[3] = {10, 20, (id == 1) ? 30 : 25};
    const double ends[4] = {0.0, ga, -ga, (id == 1) ? 2.0e-4 : 1.5e-4};
    double cum = 0.0, gp = 0.0, smax = 0.0, dmax = 0.0;
    ActiveRegime reg = REGIME_ELASTIC;
    for (int l = 0; l < 3; ++l) {
      const int n = n_leg[l];
      for (int k = 1; k <= n; ++k) {
        const double g = ends[l] + (ends[l + 1] - ends[l]) * k / n;
        cum += std::fabs(g - gp);
        gp = g;
        const double ea[6] = {0.0, eps0[1] + cc * cum, 0.0, g, 0.0, 0.0};
        const double eb[6] = {0.0, cc * cum, 0.0, g, 0.0, 0.0};
        HSState an, bn;
        double C[6][6];
        reg = return_map_3d_comp(p, a, ea, an, C);
        return_map_3d_comp(p, b, eb, bn, C);
        a = an;
        b = bn;
        for (int i = 0; i < 6; ++i) {
          smax = std::max(smax, std::fabs(a.sig[i]));
          dmax = std::max(dmax, std::fabs(a.sig[i] - b.sig[i]));
        }
      }
    }
    if (!(dmax <= 1.0e-10 * smax)) {
      std::fprintf(stderr, "FAIL [g08 twin %d]: max|sig_A - sig_B| = %.3e (rel %.3e > 1e-10)\n", id, dmax,
                   dmax / smax);
      return 24;
    }
    std::cerr << std::setprecision(17) << "ORIGIN " << id << " " << static_cast<int>(reg);
    for (int i = 0; i < 6; ++i) std::cerr << " " << a.sig[i];
    std::cerr << " " << a.gamma_hist_max << " " << a.H_hist[0][0] << " " << a.H_hist[1][1] << " "
              << a.H_hist[2][2] << " " << a.H_hist[0][1] << " " << a.H_hist[1][2] << " " << a.H_hist[0][2]
              << " " << (a.is_virgin ? 1 : 0) << "\n";
  }
  return 0;
}

// WP-285 (G14): -substep, the modified-Euler substepping of the stiffness scale with local error
// control (return_map_3d_comp_substep). Built only against the current header (the pre-WP-268 one
// has no driver) and printing only to stderr (the WP-268 lane compares stdout). Exit codes 26-29
// (the WP-285 allocation: G08 24-25, G14 26-29, G07 33). The bars of 26, 27, 28a and 29 are the G14
// spec's (fixed before any run, from its prototype g14_proto.cpp); 28b, 28c and the projection and
// wild-increment criteria were added for the critic's corrections and fixed 2026-12-10 on a
// scratch copy of the kernel, before the first run against the fork header:
//   26  K = 1: the returned tangent, the exact derivative of pass 2 with ds_m/deps, against a
//       central FD (delta 1e-7) of the one-substep map (schedule {1}), Frobenius relative <= 1e-6,
//       -cornerSens fd and dual; each case must take exactly one substep. Prototype 1.6e-10 to
//       4.0e-7; without the ds_m/deps term 7.6e-4 to 7.6e-3, so the bar discriminates. No
//       stress-free state and no |deps| < 1e-4 (the central FD truncation there is 6e-4).
//   27  K > 1: the returned forward-FD tangent against a central FD (delta 1e-7) of the map with
//       the accepted schedule frozen, Frobenius relative <= 1e-4; each case must take more than one
//       substep. Prototype 2.6e-8 to 3.1e-5 (regime 4, the error scales with the FD step); the
//       free-schedule derivative is 2.2e-3 to 1.8e-2 off and the last-substep tangent 6.5e-2 to 0.69.
//   28  identities, bit for bit (memcmp): (a) a ZERO increment gives return_map_3d_comp's stress,
//       tangent and regime (4 stresses x mc/mn x HS/HSsmall, zero_step_return off: with it on, a
//       zero step from an inadmissible stress is a real return, see (c)); (b) the
//       first pass of the first substep, return_map_3d_comp with s_override = stiffness_scale_at of
//       the committed stress, is return_map_3d_comp for nonzero increments too (the helper repeats
//       the kernel's s_n arithmetic; 16 states x 4 increments x fd/dual); (c) the strength-reduction
//       mode (check_g06_zero_step's state and reduction): a zero increment is the default map bit for
//       bit (the driver hands it over: substepping a zero step repeats it at every Tb, 13 substeps
//       and one forced on the scratch kernel, and ends on a nil substep reported ELASTIC); three
//       nonzero increments from the now inadmissible stress are projected first (projected = 1)
//       and never fail the error test at dT_min (min_refused = 0), end inside the reduced failure
//       surface (G06's bar Theta q - M_c (p + a) <= 1e-9 (p + a)) with a finite tangent. Without
//       the projection in this mode the first substep fails it at dT_min (forced = 1 on the
//       scratch kernel; since the review a refusal).
//   29  stress-free cohesionless sand (p_n = 0 < p_cut = p_min): every call projects first (zero
//       strain; p >= p_cut after it, the guard the driver refuses on), sigma_33(eps_33) on 25 points
//       in [5.8e-4, 6.4e-4] is continuous: max neighbour difference <= 2 x the mean (without the
//       projection the prototype gives about 25, a jump of 0.198 against 0.008, where K changes
//       from 89 to 95; 12 on the scratch kernel with this check's spacing); and a wild increment
//       (|deps| = 4.99, just under the default map's refusal at 5) ends, refused or finite, within 16384 attempts and 30 s wall clock (the worst case is
//       16384 attempts x 2 return maps plus 6 x 2 x 4097 frozen re-runs, about 82k maps; 30 s
//       catches a hang, not a slow machine). (e) review round 1: a substep that still fails its
//       error test at dT_min REFUSES (REGIME_REFUSED, min_refused = 1), never force-accepted (the
//       bounded-work rule; SANISAND WP-127 finding C / WP-129). Fixed before the run from the
//       pre-review kernel's counts (e86a8a3f8): the stress-free oedometer increments clay e33 = 0.12
//       (5 substeps forced) and sand e33 = 0.02 (11 forced) must refuse; clay 0.08 and sand 0.012
//       (none forced: their schedules never reach dT_min with err > tol) must be accepted with
//       min_refused = 0.
//   SUBSTEP <check> <case> <values> lines on stderr, read by test_ladruno_hs_kernel_cpp.py.
static bool g14_same_state(const HSState& a, const HSState& b) {
  return std::memcmp(a.sig, b.sig, sizeof(a.sig)) == 0 && std::memcmp(a.eps, b.eps, sizeof(a.eps)) == 0 &&
         std::memcmp(&a.gamma_p, &b.gamma_p, sizeof(double)) == 0 &&
         std::memcmp(&a.p_p, &b.p_p, sizeof(double)) == 0 &&
         std::memcmp(&a.void_ratio, &b.void_ratio, sizeof(double)) == 0 &&
         std::memcmp(a.e_dev, b.e_dev, sizeof(a.e_dev)) == 0 &&
         std::memcmp(a.H_hist, b.H_hist, sizeof(a.H_hist)) == 0 && a.is_virgin == b.is_virgin &&
         std::memcmp(&a.gamma_hist_max, &b.gamma_hist_max, sizeof(double)) == 0 &&
         std::memcmp(a.e_dev_ref, b.e_dev_ref, sizeof(a.e_dev_ref)) == 0;
}

static HSParams g14_clay(int corner, bool small) {
  HSParams p;
  p.E50_ref = 3000.0; p.Eoed_ref = 2000.0; p.Eur_ref = 12000.0; p.m = 1.0; p.c = 4.0;
  p.phi_deg = 23.0; p.psi_deg = 0.0; p.nu_ur = 0.2; p.p_ref = 100.0; p.Rf = 0.9; p.K0nc = 0.61;
  if (small) { p.use_small_strain = true; p.G0_ref = 30000.0; p.gamma_07 = 2.0e-4; }
  p.corner_sens = corner;
  p.substep_exp = 4;
  return p;
}

// central FD (delta 1e-7) of the substepped map with the schedule `sched` frozen
static void g14_central_fd(const HSParams& p, const HSState& st, const double eps[6],
                           const std::vector<double>& sched, double Cfd[6][6], bool& ok) {
  const double d = 1.0e-7;
  ok = true;
  for (int j = 0; j < 6; ++j) {
    double ep[6], em[6];
    for (int i = 0; i < 6; ++i) { ep[i] = eps[i]; em[i] = eps[i]; }
    ep[j] += d;
    em[j] -= d;
    HSState sp, sm;
    double Cp[6][6], Cm[6][6];
    HSSubstepInfo ip, im;
    if (return_map_3d_comp_substep_run(p, st, ep, sp, Cp, ip, &sched, nullptr) == REGIME_REFUSED ||
        return_map_3d_comp_substep_run(p, st, em, sm, Cm, im, &sched, nullptr) == REGIME_REFUSED) {
      ok = false;
      return;
    }
    for (int i = 0; i < 6; ++i) Cfd[i][j] = (sp.sig[i] - sm.sig[i]) / (2.0 * d);
  }
}

static int check_g14_substep() {
  std::cerr << std::setprecision(6);
  const double zero6[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  const double s200[6]  = {200.0, 122.0, 122.0, 0.0, 0.0, 0.0};
  const double s10[6]   = {10.0, 10.0, 10.0, 0.0, 0.0, 0.0};
  const double e_k1a[6] = {3e-5, -1e-5, 2e-4, 2e-5, -1e-5, 5e-6};
  const double e_k1b[6] = {-1e-5, 0.0, -2e-5, 1e-5, 0.0, 0.0};
  const double e_k1c[6] = {1e-4, 1e-4, 1e-4, 0.0, 0.0, 0.0};
  const double e_gen[6] = {3e-3, -1e-3, 2e-2, 2e-3, -1e-3, 5e-4};
  const double e_unl[6] = {-1e-3, 0.0, -2e-3, 1e-3, 0.0, 0.0};
  const double e_oed[6] = {0.0, 0.0, 2e-2, 0.0, 0.0, 0.0};

  // ---- 26: K = 1 --------------------------------------------------------------------------
  for (int corner : {CORNER_SENS_FD, CORNER_SENS_DUAL}) {
    HSParams p = g14_clay(corner, false), ps = g14_clay(corner, true);
    if (!p.finalize() || !ps.finalize()) return 26;
    HSState k0, k0s, i10;
    initialize_state_with_history(p, s200, k0, OCR_PATH_K0NC);
    initialize_state_with_history(ps, s200, k0s, OCR_PATH_K0NC);
    initialize_state_with_history(p, s10, i10, OCR_PATH_AUTO_ISO);
    struct Case { const char* name; const HSParams* p; const HSState* st; const double* e; };
    const Case cases[] = {{"k0_200_k1a", &p, &k0, e_k1a}, {"k0_200_k1b", &p, &k0, e_k1b},
                          {"k0_200_k1c", &p, &k0, e_k1c}, {"hss_k0_200_k1b", &ps, &k0s, e_k1b},
                          {"sig10_k1a", &p, &i10, e_k1a}};
    for (const Case& c : cases) {
      HSState out;
      double C[6][6], Cfd[6][6];
      HSSubstepInfo info;
      std::vector<double> sched;
      const ActiveRegime reg = return_map_3d_comp_substep(*c.p, *c.st, c.e, out, C, &info, &sched);
      if (reg == REGIME_REFUSED || info.accepted != 1) {
        std::fprintf(stderr, "FAIL [g14 26 %s corner %d]: regime %d, K = %d (want 1)\n", c.name, corner,
                     static_cast<int>(reg), info.accepted);
        return 26;
      }
      const std::vector<double> one(1, 1.0);
      bool ok = false;
      g14_central_fd(*c.p, *c.st, c.e, one, Cfd, ok);
      const double rel = ok ? frob_norm_diff(C, Cfd) / frob_norm(Cfd) : 1.0;
      std::cerr << "SUBSTEP 26 " << c.name << " " << corner << " " << static_cast<int>(reg) << " "
                << info.accepted << " " << rel << "\n";
      if (!(rel <= 1.0e-6)) {
        std::fprintf(stderr, "FAIL [g14 26 %s corner %d]: |C - FD| / |FD| = %.3e > 1e-6\n", c.name, corner, rel);
        return 26;
      }
    }
  }

  // ---- 27: K > 1 --------------------------------------------------------------------------
  {
    HSParams p = g14_clay(CORNER_SENS_FD, false), ps = g14_clay(CORNER_SENS_FD, true);
    if (!p.finalize() || !ps.finalize()) return 27;
    HSState fr, k0, k0s, i10;
    initialize_state_with_history(p, zero6, fr, OCR_PATH_K0NC);
    initialize_state_with_history(p, s200, k0, OCR_PATH_K0NC);
    initialize_state_with_history(ps, s200, k0s, OCR_PATH_K0NC);
    initialize_state_with_history(p, s10, i10, OCR_PATH_AUTO_ISO);
    struct Case { const char* name; const HSParams* p; const HSState* st; const double* e; };
    const Case cases[] = {{"free_oed", &p, &fr, e_oed},       {"sig10_oed", &p, &i10, e_oed},
                          {"sig10_gen", &p, &i10, e_gen},     {"k0_200_unl", &p, &k0, e_unl},
                          {"k0_200_gen", &p, &k0, e_gen},     {"hss_k0_200_gen", &ps, &k0s, e_gen},
                          {"hss_k0_200_unl", &ps, &k0s, e_unl}};
    for (const Case& c : cases) {
      HSState out;
      double C[6][6], Cfd[6][6];
      HSSubstepInfo info;
      std::vector<double> sched;
      const ActiveRegime reg = return_map_3d_comp_substep(*c.p, *c.st, c.e, out, C, &info, &sched);
      if (reg == REGIME_REFUSED || info.accepted < 2 || static_cast<int>(sched.size()) != info.accepted ||
          info.tangent_fallback != 0) {
        std::fprintf(stderr, "FAIL [g14 27 %s]: regime %d, K = %d, schedule %d, fallback %d\n", c.name,
                     static_cast<int>(reg), info.accepted, static_cast<int>(sched.size()), info.tangent_fallback);
        return 27;
      }
      bool ok = false;
      g14_central_fd(*c.p, *c.st, c.e, sched, Cfd, ok);
      const double rel = ok ? frob_norm_diff(C, Cfd) / frob_norm(Cfd) : 1.0;
      std::cerr << "SUBSTEP 27 " << c.name << " " << static_cast<int>(reg) << " " << info.accepted << " "
                << info.rejected << " " << rel << "\n";
      if (!(rel <= 1.0e-4)) {
        std::fprintf(stderr, "FAIL [g14 27 %s]: |C - FD| / |FD| = %.3e > 1e-4\n", c.name, rel);
        return 27;
      }
    }
  }

  // ---- 28: identities ---------------------------------------------------------------------
  {
    const double sigs[4][6] = {{150.0, 95.0, 65.0, 12.0, -8.0, 5.0}, {100.0, 38.0, 38.0, 0.0, 0.0, 0.0},
                               {100.0, 100.0, 100.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}};
    const double incs[4][6] = {{-1.0e-4, 5.0e-5, 5.0e-5, -2.0e-5, 1.0e-5, -1.0e-5},
                               {1.2e-3, -4.0e-4, -5.0e-4, 3.0e-4, -1.0e-4, 1.0e-4},
                               {2.0e-3, 1.9e-3, 1.8e-3, 1.0e-4, -5.0e-5, 5.0e-5},
                               {1.5e-3, 0.0, 0.0, 1.0e-4, -5.0e-5, 3.0e-5}};
    int n_zero = 0, n_first = 0;
    for (int lode : {LODE_MC, LODE_MN})
      for (int small : {0, 1})
        for (int corner : {CORNER_SENS_FD, CORNER_SENS_DUAL}) {
          HSParams p;
          p.E50_ref = 37000.0; p.Eoed_ref = 29600.0; p.Eur_ref = 90000.0; p.m = 0.5; p.c = 5.0;
          p.phi_deg = 38.0; p.psi_deg = 10.0; p.K0nc = 0.38; p.lode_shape = lode; p.corner_sens = corner;
          if (small) { p.use_small_strain = true; p.G0_ref = 150000.0; p.gamma_07 = 2.0e-4; }
          p.substep_exp = 4;
          if (!p.finalize()) return 28;
          for (const auto& sg : sigs) {
            HSState st;
            initialize_state_from_stress(p, sg, st, 1.5);
            if (corner == CORNER_SENS_FD) {   // (a) zero increment (no corner tangent there)
              HSState a, b;
              double Ca[6][6], Cb[6][6];
              const ActiveRegime ra = return_map_3d_comp(p, st, st.eps, a, Ca);
              HSSubstepInfo info;
              const ActiveRegime rb = return_map_3d_comp_substep(p, st, st.eps, b, Cb, &info);
              if (ra != rb || !g14_same_state(a, b) || std::memcmp(Ca, Cb, sizeof(Ca)) != 0 || info.accepted != 1) {
                std::fprintf(stderr, "FAIL [g14 28a lode %d small %d sig %g]: regime %d vs %d, K %d\n", lode, small,
                             sg[0], static_cast<int>(ra), static_cast<int>(rb), info.accepted);
                return 28;
              }
              ++n_zero;
            }
            for (const auto& de : incs) {   // (b) first pass == default map, nonzero increments
              double e[6];
              for (int i = 0; i < 6; ++i) e[i] = st.eps[i] + de[i];
              double g[6];
              const double s_a = stiffness_scale_at(p, st.sig, g);
              HSReturnHooks hk;
              hk.s_override = &s_a;
              HSState a, b;
              double Ca[6][6], Cb[6][6];
              const ActiveRegime ra = return_map_3d_comp(p, st, e, a, Ca);
              const ActiveRegime rb = return_map_3d_comp(p, st, e, b, Cb, true, hk);   // doTangent (WP-260c2), hooks
              if (ra != rb || !g14_same_state(a, b) || std::memcmp(Ca, Cb, sizeof(Ca)) != 0) {
                std::fprintf(stderr, "FAIL [g14 28b lode %d small %d corner %d sig %g]: regime %d vs %d\n", lode,
                             small, corner, sg[0], static_cast<int>(ra), static_cast<int>(rb));
                return 28;
              }
              ++n_first;
            }
          }
        }
    std::cerr << "SUBSTEP 28 identity " << n_zero << " " << n_first << "\n";
    // (c) the strength-reduction zero step, declared (check_g06_zero_step's state and reduction)
    HSParams p;
    p.E50_ref = 35000.0; p.Eoed_ref = 35000.0; p.Eur_ref = 105000.0; p.m = 0.5;
    p.c = 5.0; p.phi_deg = 35.0; p.psi_deg = 5.0;
    if (!p.finalize()) return 28;
    const double sig[6] = {180.0, 80.0, 100.0, 40.0, 0.0, 0.0};
    HSState st;
    initialize_state_from_stress(p, sig, st, 2.0);
    HSParams pr = p;
    pr.phi_deg = std::atan(std::tan(p.phi_deg * (kPi / 180.0)) / 1.5) * (180.0 / kPi);
    pr.c       = p.c / 1.5;
    pr.psi_deg = std::min(p.psi_deg, pr.phi_deg);
    pr.zero_step_return = true;
    pr.substep_exp = 4;
    if (!pr.finalize()) return 28;
    {   // zero increment: the default map, bit for bit
      HSState a, b;
      double Ca[6][6], Cb[6][6];
      HSSubstepInfo info;
      const ActiveRegime ra = return_map_3d_comp(pr, st, st.eps, a, Ca);
      const ActiveRegime rb = return_map_3d_comp_substep(pr, st, st.eps, b, Cb, &info);
      std::cerr << "SUBSTEP 28 srf_zero " << static_cast<int>(ra) << " " << static_cast<int>(rb) << " "
                << info.accepted << "\n";
      if (ra != rb || ra == REGIME_ELASTIC || !g14_same_state(a, b) || std::memcmp(Ca, Cb, sizeof(Ca)) != 0) {
        std::fprintf(stderr, "FAIL [g14 28c srf zero step]: regime %d vs %d\n", static_cast<int>(ra),
                     static_cast<int>(rb));
        return 28;
      }
    }
    for (const double* de : {e_k1a, e_k1b, e_unl}) {   // nonzero: projected first, no dT_min failure
      double e[6];
      for (int i = 0; i < 6; ++i) e[i] = st.eps[i] + de[i];
      HSState out;
      double C[6][6];
      HSSubstepInfo info;
      const ActiveRegime reg = return_map_3d_comp_substep(pr, st, e, out, C, &info);
      double pm = 0.0, q = 0.0, x = 1.0, Th = 1.0, dq[6], dTh[6];
      invariants_and_lode_grad(pr, out.sig, pm, q, x, Th, dq, dTh);
      const double p_hat = pm + pr.a_apex;
      const double f_fail = Th * q - pr.M_c * p_hat;
      bool finite = true;
      for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) finite = finite && std::isfinite(C[i][j]);
      std::cerr << "SUBSTEP 28 srf " << static_cast<int>(reg) << " " << info.accepted << " " << info.rejected
                << " " << info.min_refused << " " << info.projected << " " << f_fail / p_hat << "\n";
      if (reg == REGIME_REFUSED || info.projected != 1 || info.min_refused != 0 || !(f_fail <= 1.0e-9 * p_hat) ||
          !finite) {
        std::fprintf(stderr, "FAIL [g14 28c srf]: regime %d projected %d min_refused %d f_fail %.6e finite %d\n",
                     static_cast<int>(reg), info.projected, info.min_refused, f_fail, static_cast<int>(finite));
        return 28;
      }
    }
  }

  // ---- 29: stress-free sand, projection, continuity; wild increments ---------------------
  {
    HSParams p;
    p.E50_ref = 30000.0; p.Eoed_ref = 30000.0; p.Eur_ref = 90000.0; p.m = 0.5; p.c = 0.0;
    p.phi_deg = 35.0; p.psi_deg = 5.0; p.substep_exp = 4;
    if (!p.finalize()) return 29;
    HSState st;
    initialize_state_with_history(p, zero6, st, OCR_PATH_K0NC);
    const double p_cut = std::max(p.p_min - p.a_apex, -p.sigma_t);
    {
      HSState out;
      double C[6][6];
      HSSubstepInfo info;
      const ActiveRegime reg = return_map_3d_comp_substep(p, st, st.eps, out, C, &info);
      const double pm = (out.sig[0] + out.sig[1] + out.sig[2]) / 3.0;
      if (reg == REGIME_REFUSED || info.projected != 1 || !(pm >= p_cut - 1.0e-12 * std::max(1.0, std::abs(p_cut)))) {
        std::fprintf(stderr, "FAIL [g14 29 projection]: regime %d projected %d p %.6e p_cut %.6e\n",
                     static_cast<int>(reg), info.projected, pm, p_cut);
        return 29;
      }
    }
    double prev = 0.0, dmax = 0.0, dsum = 0.0;
    for (int k = 0; k < 25; ++k) {
      const double e33 = 5.8e-4 + (6.4e-4 - 5.8e-4) * k / 24.0;
      const double e[6] = {0.0, 0.0, e33, 0.0, 0.0, 0.0};
      HSState out;
      double C[6][6];
      HSSubstepInfo info;
      if (return_map_3d_comp_substep(p, st, e, out, C, &info) == REGIME_REFUSED || info.projected != 1) {
        std::fprintf(stderr, "FAIL [g14 29 continuity]: point %d refused or not projected\n", k);
        return 29;
      }
      if (k > 0) {
        const double d = std::fabs(out.sig[2] - prev);
        dmax = std::max(dmax, d);
        dsum += d;
      }
      prev = out.sig[2];
    }
    const double ratio = dmax / (dsum / 24.0);
    std::cerr << "SUBSTEP 29 continuity " << ratio << " " << dmax << "\n";
    if (!(ratio <= 2.0)) {
      std::fprintf(stderr, "FAIL [g14 29 continuity]: max/mean neighbour difference %.3f > 2\n", ratio);
      return 29;
    }

    HSParams pc = g14_clay(CORNER_SENS_FD, false);
    if (!pc.finalize()) return 29;
    HSState k0;
    initialize_state_with_history(pc, s200, k0, OCR_PATH_K0NC);
    const double a = 4.99, u = 1.0 / std::sqrt(6.0);
    const double wild[3][6] = {{0.0, 0.0, a, 0.0, 0.0, 0.0}, {a * u, -a * u, a * u, a * u, -a * u, a * u},
                               {0.0, 0.0, -a, 0.0, 0.0, 0.0}};
    const auto t0 = std::chrono::steady_clock::now();
    int w = 0;
    for (const auto& de : wild) {
      for (int base = 0; base < 2; ++base) {
        const HSParams& pp = base ? p : pc;
        const HSState& s0 = base ? st : k0;
        double e[6];
        for (int i = 0; i < 6; ++i) e[i] = s0.eps[i] + de[i];
        HSState out;
        double C[6][6];
        HSSubstepInfo info;
        const ActiveRegime reg = return_map_3d_comp_substep(pp, s0, e, out, C, &info);
        bool finite = true;
        for (int i = 0; i < 6; ++i) finite = finite && std::isfinite(out.sig[i]);
        std::cerr << "SUBSTEP 29 wild " << w << " " << base << " " << static_cast<int>(reg) << " " << info.accepted
                  << " " << info.rejected << " " << info.min_refused << "\n";
        if ((reg != REGIME_REFUSED && !finite) || info.accepted + info.rejected > 16384) {
          std::fprintf(stderr, "FAIL [g14 29 wild %d %d]: regime %d finite %d attempts %d\n", w, base,
                       static_cast<int>(reg), static_cast<int>(finite), info.accepted + info.rejected);
          return 29;
        }
      }
      ++w;
    }
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cerr << "SUBSTEP 29 wall " << secs << "\n";
    if (!(secs <= 30.0)) {
      std::fprintf(stderr, "FAIL [g14 29 wild]: %.1f s > 30 s\n", secs);
      return 29;
    }

    // (e) review round 1: the error test failed at dT_min refuses (see the block comment)
    HSState fr_c;
    initialize_state_with_history(pc, zero6, fr_c, OCR_PATH_K0NC);
    struct DtCase { const char* name; const HSParams* p; const HSState* s0; double e33; bool refuse; };
    const DtCase dcases[] = {{"clay_0.12", &pc, &fr_c, 0.12, true}, {"clay_0.08", &pc, &fr_c, 0.08, false},
                             {"sand_0.02", &p, &st, 0.02, true},    {"sand_0.012", &p, &st, 0.012, false}};
    for (const DtCase& c : dcases) {
      double e[6];
      for (int i = 0; i < 6; ++i) e[i] = c.s0->eps[i];
      e[2] += c.e33;
      HSState out;
      double C[6][6];
      HSSubstepInfo info;
      const ActiveRegime reg = return_map_3d_comp_substep(*c.p, *c.s0, e, out, C, &info);
      std::cerr << "SUBSTEP 29 dtmin " << c.name << " " << static_cast<int>(reg) << " " << info.accepted << " "
                << info.rejected << " " << info.min_refused << "\n";
      const bool refused = (reg == REGIME_REFUSED);
      if (refused != c.refuse || info.min_refused != (c.refuse ? 1 : 0)) {
        std::fprintf(stderr, "FAIL [g14 29 dtmin %s]: regime %d min_refused %d (want %s)\n", c.name,
                     static_cast<int>(reg), info.min_refused, c.refuse ? "a refusal at dT_min" : "accepted");
        return 29;
      }
    }
  }
  return 0;
}

// WP-285 (G07 floor, owner decision 2026-12-10: "keep a 1e-3*C_e tangent floor at a fully detached
// tension point, in both apex cases. Only the tangent changes"). A tension return of
// solve_tension_corner in mode 2 (q on the failure line at p_cut) or 3 (q on the cap at p_cut) pins p
// AND q independently of the trial, so its consistent tangent annihilates the meridional plane (bulk
// and radial deviator; along an axisymmetric deviator, e.g. an oedometer, every strain): that is
// "fully detached", and return_map_3d_comp adds 1e-3 C_e (the predictor tangent, the pre-G07 apex
// floor) to it. Modes 0 (q = q_tr) and 1 (shear root) keep a deviatoric stiffness and get nothing.
// Exit 34. Bars, fixed 2026-12-10 before the first run against the floored header:
//   (i)   every tension return of the scenarios below: regime and HSState (g14_same_state) bit for bit
//         equal to the no-floor computation (HSReturnHooks::tension_floor = false);
//   (ii)  detached (mode 2/3, by the solver's own selection copied here, tf_mode): C_alg[i][j] ==
//         C_nofloor[i][j] + 1e-3 * C_e[i][j] for all 36 entries (==, C_e from the kernel's trial
//         arithmetic copied call for call); not detached (mode 0/1): memcmp(C_alg, C_nofloor) == 0;
//   (iii) doTangent = false at a detached return leaves C_alg untouched (a sentinel survives) and gives
//         the same state;
//   (iv)  per lode shape, every mode 0..3 is exercised at least once (case b: p_cut above the floored
//         apex);
//   (v)   the WP-282 bare InitialStateAnalysis-off oedometer state with c' = 1 (30000/30000/90000 m 0.5
//         phi 35 psi 5 nu 0.2, gravity 100 kPa from the stress-free start in 10 steps, then the trial
//         at zero strain) is detached; its C_yy is printed with and without the floor;
//   (vi)  WP-285 G07 (bars fixed 2026-12-10 before the first G07 run): case (a), p_cut at the floored
//         apex p_min - a, which G07 routes through solve_tension_corner too -- the sigma_t = 10 c cot
//         phi deck (the old exit-7 states), the T5 deck (c 0.02, phi 27.47, psi 27.47 and 0: c cot phi
//         0.0385 < p_min 0.1) and c = 0 -- obeys (i) and (ii), with at least one detached return per
//         lode shape; and the same oedometer state with c' = 0 (the WP-282 deck itself) is detached.
//   (vii) WP-285 G07 floor at the stress-free c' = 0 apex point (owner decision 2026-12-10, part 3:
//         "Floor it: floor mode 0 only where q_lim = 0, the stress-free c' = 0 point"; bars fixed
//         before the first run). A mode-0 return whose q_lim (the solver's own min(q_fail, q_cap),
//         copied in tf_mode) is exactly 0.0 -- the cap collapsed to the apex at p_cut, so q_tr == 0
//         there and every q_tr > 0 is mode 3 -- is detached too. Rows from the stress-free state of the
//         (v)/(vi) decks: sf_c0_zero (c' = 0, zero increment: mode 0, q_lim == 0, detached, the floor
//         form exactly), sf_c0_isoe / sf_c0_isoc (isotropic extension / compression 1e-6: detached,
//         mode 0 at q_lim 0 or mode 3, as rounding gives), sf_c1_zero / sf_c1_isoe (c' = 1: mode 0 with
//         q_lim > 0, NOT detached, memcmp-unchanged), each also obeying (i). The boundary of the rule
//         (review round 1, bars fixed before the run): the c' = 0 deck at sigma = (3/32) I (exactly
//         isotropic, below p_cut = p_min) with the cap NOT collapsed, zero increment: sf_c0_hard
//         (p_p = p_min (1 + 1e-12): 0 < q_lim < 1e-6, 2.4e-7) and sf_c0_ulp (p_p = nextafter(p_min),
//         the smallest positive q_lim of the deck: 0 < q_lim < 1e-8), both mode 0, NOT detached,
//         memcmp-unchanged: a toleranced trigger (q_lim < 1e-6 or < 1e-8) floors them and exits 34.
// stderr: "TFLOOR row <lode> <name> <mode> <qlim0> <detached> <ok>" (qlim0: tf_mode's q_lim == 0.0),
// "TFLOOR modes <lode> <n0> <n1> <n2> <n3>", "TFLOOR casea <lode> <n_tension> <n_detached>",
// "TFLOOR oedo <lode> <mode> <C_yy no floor> <C_yy> <C_e_yy>" (c' = 1), "TFLOOR oedo_c0 <lode> ..."
// (c' = 0), "TFLOOR sf <lode> <name> <mode> <qlim0> <detached> <ok> <mCm/9 no floor> <mCm/9> <mC_em/9>
// <q_lim>",
// "TFLOOR dotangent <ok>", read back by test_ladruno_hs_kernel_cpp.py.
struct TFTrial {
  double Ge = 0.0, Ke = 0.0, C_e[6][6], dGe[6], p_tr = 0.0, q_tr = 0.0, x = 1.0;
  double Theta = 1.0, dTheta_dx = 0.0, k3 = 1.0 / 3.0, dk3_dx = 0.0, Ths = 1.0, dThs_dx = 0.0;
  double k1 = 2.0 / 3.0, dk1_dx = 0.0;
};

// return_map_3d_comp's trial arithmetic, call for call (as ladruno_hs_dual_check.cpp make_trial)
static void tf_trial(const HSParams& p, const HSState& st_n, const double eps[6], TFTrial& t) {
  static const double I6_M[6] = {1.0, 1.0, 1.0, 0.0, 0.0, 0.0};
  double deps[6];
  for (int i = 0; i < 6; ++i) deps[i] = eps[i] - st_n.eps[i];
  const double deps_v = deps[0] + deps[1] + deps[2];
  double norm_sig_n = 0.0;
  for (int i = 0; i < 6; ++i) norm_sig_n += st_n.sig[i] * st_n.sig[i];
  double s_n = 1.0, ds_dp = 0.0, ds_dq = 0.0;
  if (norm_sig_n > 1.0e-24) {
    double p_n = 0.0, q_n = 0.0, x_n = 1.0, Th_n = 1.0, dTh_dx_n = 0.0;
    double k3_n = 1.0 / 3.0, dk3_dx_n = 0.0, Th_sig_n = 1.0, dTh_sig_dx_n = 0.0, dq[6], dTh[6];
    invariants_and_lode_grad(p, st_n.sig, p_n, q_n, x_n, Th_n, dq, dTh);
    lode_factors_and_derivs(p, x_n, Th_n, dTh_dx_n, k3_n, dk3_dx_n, Th_sig_n, dTh_sig_dx_n);
    stiffness_scale_and_derivs(p, p_n, q_n, s_n, ds_dp, ds_dq, k3_n);
  } else {
    stiffness_scale_and_derivs(p, 0.0, 0.0, s_n, ds_dp, ds_dq);
  }
  HSState tmp = st_n;
  double ghm = 0.0;
  t.Ge = p.Gur_ref * s_n;
  hssmall_predictor(p, st_n, eps, s_n, t.Ge, tmp.e_dev, tmp.H_hist, tmp.is_virgin, t.C_e, t.dGe, &ghm);
  t.Ke = (p.Kur_ref / p.Gur_ref) * t.Ge;
  const double dd[6] = {deps[0] - deps_v / 3.0, deps[1] - deps_v / 3.0, deps[2] - deps_v / 3.0,
                        0.5 * deps[3], 0.5 * deps[4], 0.5 * deps[5]};
  double sig_tr[6], dq[6], dTh[6], dx[6];
  for (int i = 0; i < 6; ++i) sig_tr[i] = st_n.sig[i] + t.Ke * deps_v * I6_M[i] + 2.0 * t.Ge * dd[i];
  invariants_and_lode_grad(p, sig_tr, t.p_tr, t.q_tr, t.x, t.Theta, dq, dTh, dx);
  lode_factors_and_derivs(p, t.x, t.Theta, t.dTheta_dx, t.k3, t.dk3_dx, t.Ths, t.dThs_dx);
  k1_and_deriv(p, t.x, t.k1, t.dk1_dx);
}

// solve_tension_corner's mode selection, copied verbatim (q_lim, q_hi, the shear residual at q_hi);
// q_lim_out (WP-285 part 3) gets the q_lim the selection compared q_tr with
static int tf_mode(const HSParams& p, const HSState& st_n, const TFTrial& t, double* q_lim_out = nullptr) {
  const double p_cut  = std::max(p.p_min - p.a_apex, -p.sigma_t);
  const double alpha2 = p.alpha_cap * p.alpha_cap;
  const double p_hat  = std::max(p.p_min, p_cut + p.a_apex);
  const double q_fail = p.M_c * p_hat / t.Theta;
  const double pp_hat = st_n.p_p + p.a_apex;
  const double q_cap  = std::sqrt(std::max(0.0, alpha2 * (pp_hat * pp_hat - p_hat * p_hat)));
  const bool fail_binds = q_fail <= q_cap;
  const double q_lim  = std::min(q_fail, q_cap);
  if (q_lim_out) *q_lim_out = q_lim;
  const double q_hi   = std::min(t.q_tr, q_lim);
  double Phi = 0.0, dPp = 0.0, dPq = 0.0;
  phi_shear(p, p_cut, q_hi, Phi, dPp, dPq, t.k3, t.Ths);
  double sp = 0.0, dsp = 0.0, dsq = 0.0;
  rowe_dilatancy(p, p_cut, q_hi, st_n.void_ratio, sp, dsp, dsq, t.k3, t.Ths);
  double cg = 0.0, dcg_dx = 0.0, dcg_ds = 0.0;
  gamma_factor(t.k1, t.dk1_dx, sp, cg, dcg_dx, dcg_ds);
  const double R_hi = Phi - st_n.gamma_p - cg * ((t.q_tr - q_hi) * (1.0 / (3.0 * t.Ge)));
  if (R_hi <= 0.0) return (t.q_tr <= q_lim) ? 0 : (fail_binds ? 2 : 3);
  return 1;
}

static int check_tension_floor() {
  const double sig_ocr[6] = {150.0, 95.0, 65.0, 12.0, -8.0, 5.0};
  const double sig_iso[6] = {100.0, 100.0, 100.0, 0.0, 0.0, 0.0};
  const double sig_lo[6]  = {1.0, 1.0, 1.0, 0.0, 0.0, 0.0};
  const double e_tc[6]    = {-1.3e-3, -1.0e-3, -1.1e-3, 2.0e-3, -5.0e-4, 4.0e-4};
  const double e_m0[6]    = {-2.0e-2, -2.0e-2, -2.0e-2, 1.0e-4, 0.0, 0.0};
  const double e_m2[6]    = {-2.0e-2, -2.0e-2, -2.0e-2, 5.0e-3, -1.0e-3, 5.0e-4};
  const double zero6[6]   = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  bool dotangent_done = false;
  for (int lode : {LODE_MC, LODE_MN}) {
    // the kernel_check / dual_check deck (c 5, phi 38: case b) and an HSsmall twin with c 5
    HSParams p;
    p.E50_ref = 37000.0; p.Eoed_ref = 29600.0; p.Eur_ref = 90000.0; p.m = 0.5; p.c = 5.0;
    p.phi_deg = 38.0; p.psi_deg = 10.0; p.K0nc = 0.38; p.lode_shape = lode;
    HSParams ph;
    ph.E50_ref = 30000.0; ph.Eoed_ref = 30000.0; ph.Eur_ref = 90000.0; ph.m = 0.55; ph.c = 5.0;
    ph.phi_deg = 38.0; ph.psi_deg = 8.0; ph.K0nc = 0.38; ph.lode_shape = lode;
    ph.use_small_strain = true; ph.G0_ref = 112500.0; ph.gamma_07 = 2.0e-4;
    // the WP-282 bare InitialStateAnalysis-off deck with c' = 1 (c cot phi 1.43 > p_min: case b)
    HSParams po;
    po.E50_ref = 30000.0; po.Eoed_ref = 30000.0; po.Eur_ref = 90000.0; po.m = 0.5; po.c = 1.0;
    po.phi_deg = 35.0; po.psi_deg = 5.0; po.nu_ur = 0.2; po.p_ref = 100.0; po.Rf = 0.9; po.lode_shape = lode;
    if (!p.finalize() || !ph.finalize() || !po.finalize()) return 34;

    struct Row { std::string name; const HSParams* p; HSState st; double e[6]; };
    std::vector<Row> rows;
    auto add = [&](const std::string& n, const HSParams& pp, const HSState& s, const double e[6]) {
      Row r; r.name = n; r.p = &pp; r.st = s; std::memcpy(r.e, e, sizeof(r.e)); rows.push_back(r);
    };
    for (const HSParams* pp : {&p, &ph}) {
      const std::string tag = (pp == &p) ? "hs" : "hss";
      HSState st_ocr, st_iso, st_lo;
      initialize_state_from_stress(*pp, sig_ocr, st_ocr, 15.0);
      initialize_state_from_stress(*pp, sig_iso, st_iso, 1.0);
      st_iso.gamma_p = 0.05;
      initialize_state_from_stress(*pp, sig_lo, st_lo, 1.0);
      st_lo.gamma_p = 0.05;
      for (int k = 1; k <= 60; ++k) {   // the dual check's tension_corner ray, t in (0, 1.5]
        double e[6];
        for (int i = 0; i < 6; ++i) e[i] = (1.5 * k / 60.0) * e_tc[i];
        add(tag + "_ray_tc_" + std::to_string(k), *pp, st_ocr, e);
      }
      add(tag + "_m0", *pp, st_iso, e_m0);
      add(tag + "_m2", *pp, st_iso, e_m2);
      add(tag + "_m3", *pp, st_lo, e_m2);
      for (int k = 1; k <= 20; ++k) {   // the same deep extension, scaled
        double e[6];
        for (int i = 0; i < 6; ++i) e[i] = (0.1 * k) * e_m2[i];
        add(tag + "_iso_m2_" + std::to_string(k), *pp, st_iso, e);
        add(tag + "_lo_m2_" + std::to_string(k), *pp, st_lo, e);
      }
    }
    // (v) gravity 100 kPa in 10 steps on the oedometer (eps_yy only, compression positive) from the
    // stress-free start, then the trial at zero strain; (vi) the same with c' = 0
    HSParams po0 = po;
    po0.c = 0.0;
    if (!po0.finalize()) return 34;
    HSState so, so0, sf1, sf0;   // sf1 / sf0: the stress-free starts, kept for (vii)
    for (const HSParams* pp : {&po, &po0}) {
      HSState& sg = (pp == &po) ? so : so0;
      initialize_state_with_history(*pp, zero6, sg, OCR_PATH_K0NC);
      ((pp == &po) ? sf1 : sf0) = sg;
      double ey = 0.0;
      for (int k = 1; k <= 10; ++k) {
        HSState sn;
        double C[6][6];
        bool conv = false;
        for (int it = 0; it < 60; ++it) {
          const double e[6] = {0.0, ey, 0.0, 0.0, 0.0, 0.0};
          if (return_map_3d_comp(*pp, sg, e, sn, C) == REGIME_REFUSED) break;
          const double R = 10.0 * k - sn.sig[1];
          if (std::abs(R) <= 1.0e-10) { conv = true; break; }
          ey += R / C[1][1];
        }
        if (!conv) {
          std::fprintf(stderr, "FAIL [tfloor oedo c %g]: gravity step %d did not converge\n", pp->c, k);
          return 34;
        }
        sg = sn;
      }
    }
    add("oedo_c1_off", po, so, zero6);
    add("oedo_c0_off", po0, so0, zero6);
    // (vii) the stress-free apex point (WP-285 part 3): c' = 0 (q_lim = 0) and c' = 1 (q_lim > 0)
    {
      const double e_isoe[6] = {-1.0e-6, -1.0e-6, -1.0e-6, 0.0, 0.0, 0.0};
      const double e_isoc[6] = {1.0e-6, 1.0e-6, 1.0e-6, 0.0, 0.0, 0.0};
      add("sf_c0_zero", po0, sf0, zero6);
      add("sf_c0_isoe", po0, sf0, e_isoe);
      add("sf_c0_isoc", po0, sf0, e_isoc);
      add("sf_c1_zero", po, sf1, zero6);
      add("sf_c1_isoe", po, sf1, e_isoe);
      // the boundary of the rule (review round 1): c' = 0, the cap above the apex by a hair, so
      // mode 0 with 0 < q_lim << 1 and no floor; sigma = (3/32) I exactly (q_tr == 0, p_tr < p_cut)
      HSState sh = sf0, su = sf0;
      for (int i = 0; i < 3; ++i) sh.sig[i] = su.sig[i] = 0.09375;
      sh.p_p = po0.p_min * (1.0 + 1.0e-12);
      su.p_p = std::nextafter(po0.p_min, 2.0 * po0.p_min);
      add("sf_c0_hard", po0, sh, zero6);
      add("sf_c0_ulp", po0, su, zero6);
    }
    // (vi) case (a): the floored apex p_cut = p_min - a
    HSParams pa = p;
    pa.sigma_t = 10.0 * pa.c / std::tan(pa.phi_deg * kPi / 180.0);
    if (!pa.finalize()) return 34;
    {
      HSState st_ocr, st_iso, st_lo;
      initialize_state_from_stress(pa, sig_ocr, st_ocr, 15.0);
      initialize_state_from_stress(pa, sig_iso, st_iso, 1.0);
      st_iso.gamma_p = 0.05;
      initialize_state_from_stress(pa, sig_lo, st_lo, 1.0);
      st_lo.gamma_p = 0.05;
      const double e_tn[6] = {-2.0e-2, -2.0e-2, -2.0e-2, 0.0, 0.0, 0.0};
      const double e_ta[6] = {-2.0e-2, -1.9e-2, -2.1e-2, 2.0e-3, -5.0e-4, 4.0e-4};
      add("a_sigt_tn", pa, st_ocr, e_tn);
      add("a_sigt_ta", pa, st_ocr, e_ta);
      for (int k = 1; k <= 60; ++k) {
        double e[6];
        for (int i = 0; i < 6; ++i) e[i] = (1.5 * k / 60.0) * e_tc[i];
        add("a_sigt_ray_tc_" + std::to_string(k), pa, st_ocr, e);
      }
      add("a_sigt_m0", pa, st_iso, e_m0);
      add("a_sigt_m2", pa, st_iso, e_m2);
      add("a_sigt_m3", pa, st_lo, e_m2);
    }
    // the T5 deck (check_g07_floored_apex's material) and c = 0, from isotropic p0 = 0.5 (pop 1000),
    // q_tr 5 and 20, p_tr swept from p0 to -0.3 kPa in 41 points
    HSParams pt[3];
    const double t5[3][2] = {{0.02, 27.47}, {0.02, 0.0}, {0.0, 27.47}};
    for (int v = 0; v < 3; ++v) {
      HSParams& q5 = pt[v];
      q5.E50_ref = 45000.0; q5.Eoed_ref = 45000.0; q5.Eur_ref = 135000.0; q5.m = 0.0; q5.c = t5[v][0];
      q5.phi_deg = 27.47; q5.psi_deg = t5[v][1]; q5.nu_ur = 0.45; q5.p_ref = 100.0; q5.Rf = 0.9;
      q5.lode_shape = lode; q5.pop = 1000.0;
      if (!q5.finalize()) return 34;
    }
    for (int v = 0; v < 3; ++v) {
      const double sig0[6] = {0.5, 0.5, 0.5, 0.0, 0.0, 0.0};
      HSState st0;
      initialize_state_from_stress(pt[v], sig0, st0);
      for (double qt : {5.0, 20.0}) {
        const double g = qt / (std::sqrt(3.0) * pt[v].Gur_ref);
        for (int k = 0; k <= 40; ++k) {
          const double ptr = 0.5 + (k / 40.0) * (-0.3 - 0.5);
          const double ev = (ptr - 0.5) / pt[v].Kur_ref;
          const double e[6] = {ev / 2 + g / 2, ev / 2 - g / 2, 0.0, 0.0, 0.0, 0.0};
          add("a_t5_" + std::to_string(v) + "_q" + std::to_string(static_cast<int>(qt)) + "_" + std::to_string(k),
              pt[v], st0, e);
        }
      }
    }

    int n_mode[4] = {0, 0, 0, 0};
    int n_a_ten = 0, n_a_det = 0;
    for (const Row& r : rows) {
      const bool case_a = r.name.compare(0, 2, "a_") == 0;
      HSState s_on, s_off;
      double C_on[6][6], C_off[6][6];
      HSReturnHooks nofloor;
      nofloor.tension_floor = false;
      const ActiveRegime r_on  = return_map_3d_comp(*r.p, r.st, r.e, s_on, C_on);
      const ActiveRegime r_off = return_map_3d_comp(*r.p, r.st, r.e, s_off, C_off, true, nofloor);
      if (r_on != r_off || !g14_same_state(s_on, s_off)) {
        std::fprintf(stderr, "FAIL [tfloor %s]: the floor moved the state or the regime\n", r.name.c_str());
        return 34;
      }
      const bool sf = r.name.compare(0, 3, "sf_") == 0;   // (vii)
      if (r_on != REGIME_TENSION) {
        if (sf) {
          std::fprintf(stderr, "FAIL [tfloor %s]: regime %d, not tension\n", r.name.c_str(), static_cast<int>(r_on));
          return 34;
        }
        continue;
      }
      TFTrial t;
      tf_trial(*r.p, r.st, r.e, t);
      double q_lim = -1.0;
      const int m = tf_mode(*r.p, r.st, t, &q_lim);
      const bool qlim0 = q_lim == 0.0;
      // detached: modes 2/3, and (WP-285 part 3) mode 0 at q_lim == 0 (the stress-free c' = 0 apex)
      const bool det = (m == 2 || m == 3) || (m == 0 && qlim0);
      if (case_a) {
        ++n_a_ten;
        if (det) ++n_a_det;
      } else if (r.name != "oedo_c0_off" && !sf) {
        ++n_mode[m];
      }
      bool ok = true;
      if (det) {
        for (int i = 0; i < 6; ++i)
          for (int j = 0; j < 6; ++j) ok = ok && (C_on[i][j] == C_off[i][j] + 1.0e-3 * t.C_e[i][j]);
      } else {
        ok = std::memcmp(C_on, C_off, sizeof(C_on)) == 0;
      }
      std::cerr << "TFLOOR row " << lode << " " << r.name << " " << m << " " << (qlim0 ? 1 : 0) << " "
                << (det ? 1 : 0) << " " << (ok ? 1 : 0) << "\n";
      if (sf) {   // (vii): bulk m^T C m / 9 without and with the floor, and of C_e (%.17g)
        double b_off = 0.0, b_on = 0.0, b_e = 0.0;
        for (int i = 0; i < 3; ++i)
          for (int j = 0; j < 3; ++j) { b_off += C_off[i][j]; b_on += C_on[i][j]; b_e += t.C_e[i][j]; }
        std::fprintf(stderr, "TFLOOR sf %d %s %d %d %d %d %.17g %.17g %.17g %.17g\n", lode, r.name.c_str(), m,
                     qlim0 ? 1 : 0, det ? 1 : 0, ok ? 1 : 0, b_off / 9.0, b_on / 9.0, b_e / 9.0, q_lim);
        // sf_c0_hard / sf_c0_ulp: mode 0 with 0 < q_lim < 1e-6 / 1e-8, not detached (the boundary)
        const bool edge = r.name == "sf_c0_hard" || r.name == "sf_c0_ulp";
        const double q_bar = (r.name == "sf_c0_ulp") ? 1.0e-8 : 1.0e-6;
        const bool c0 = !edge && r.name.compare(0, 6, "sf_c0_") == 0;
        const bool want = edge ? (m == 0 && !qlim0 && !det && q_lim > 0.0 && q_lim < q_bar)
                        : c0   ? (det && (r.name != "sf_c0_zero" || (m == 0 && qlim0)))
                               : (m == 0 && !qlim0 && !det);
        if (!want) {
          std::fprintf(stderr, "FAIL [tfloor %s]: mode %d qlim0 %d detached %d, not the declared class\n",
                       r.name.c_str(), m, qlim0 ? 1 : 0, det ? 1 : 0);
          return 34;
        }
      }
      if (r.name == "oedo_c1_off" || r.name == "oedo_c0_off")   // %.17g: the reader's 1e-6 ratio bar
        std::fprintf(stderr, "TFLOOR %s %d %d %.17g %.17g %.17g\n", r.name == "oedo_c1_off" ? "oedo" : "oedo_c0",
                     lode, m, C_off[1][1], C_on[1][1], t.C_e[1][1]);
      if (!ok) {
        std::fprintf(stderr, "FAIL [tfloor %s mode %d]: C_alg is not the declared %s\n", r.name.c_str(), m,
                     det ? "floor form C_nofloor + 1e-3 C_e" : "no-floor tangent");
        return 34;
      }
      if ((r.name == "oedo_c1_off" || r.name == "oedo_c0_off") && !det) {
        std::fprintf(stderr, "FAIL [tfloor %s]: the bare-hold state is not detached (mode %d)\n", r.name.c_str(), m);
        return 34;
      }
      if (det && !dotangent_done) {   // (iii) doTangent = false: no floor work, C_alg untouched
        double C_s[6][6], C_ref[6][6];
        for (int i = 0; i < 6; ++i)
          for (int j = 0; j < 6; ++j) C_s[i][j] = C_ref[i][j] = 7.0 + i - 0.5 * j;
        HSState s_nt;
        const ActiveRegime r_nt = return_map_3d_comp(*r.p, r.st, r.e, s_nt, C_s, false);
        const bool ok_nt = r_nt == r_on && g14_same_state(s_nt, s_on) && std::memcmp(C_s, C_ref, sizeof(C_s)) == 0;
        std::cerr << "TFLOOR dotangent " << (ok_nt ? 1 : 0) << "\n";
        if (!ok_nt) {
          std::fprintf(stderr, "FAIL [tfloor %s]: doTangent = false touched C_alg or moved the state\n",
                       r.name.c_str());
          return 34;
        }
        dotangent_done = true;
      }
    }
    std::cerr << "TFLOOR modes " << lode << " " << n_mode[0] << " " << n_mode[1] << " " << n_mode[2] << " "
              << n_mode[3] << "\n";
    std::cerr << "TFLOOR casea " << lode << " " << n_a_ten << " " << n_a_det << "\n";
    if (n_a_det == 0) {
      std::fprintf(stderr, "FAIL [tfloor lode %d]: no detached case-(a) tension return\n", lode);
      return 34;
    }
    for (int m = 0; m < 4; ++m)
      if (n_mode[m] == 0) {
        std::fprintf(stderr, "FAIL [tfloor lode %d]: tension mode %d not exercised\n", lode, m);
        return 34;
      }
  }
  return 0;
}

// WP-285 (G07): the tension cutoff at the floored apex. p_cut = max(p_min - a, -sigma_t) is the
// floored apex p_min - a whenever sigma_t >= a - p_min (every c = 0 deck, and the T5 deck: c 0.02,
// phi 27.47, a = 0.0385 < p_min = 0.1). Before WP-285 every p_tr <= p_cut trial there collapsed to
// sigma = p_cut I with a 1e-3 C_e tangent and no lambda_t test (kernel case (a)); the failure cone
// admits the disc q <= M_c p_min / Theta at that p, so the update jumped by O(q_tr) for psi > 0 (the
// T5 associated wall). Now every such trial goes through solve_tension_corner. Exit 33. Bars, fixed
// 2026-12-10 before the first run against the fork header:
//   (i)   the T5 f4 material, one return from isotropic p0 (pop 1000, the binary deck of
//         test_wp285_hs_tension_apex.py) along a plane-strain trial with a fixed deviator (q_tr) and
//         p_tr swept from p0 to -0.3 kPa (401 points), for default / sigmat (= c cot phi) /
//         pmin5_sigmat / psi3 / c0 / psi0 x (p0, q_tr) = (0.5, 5) (0.5, 20) (2, 10): no neighbour
//         stress change > 100x the median AND > 0.01 kPa (apex_jump_sweep.py's criterion, fixed
//         before the T5 probe) and no refusal (with psi > 0 the returns may all stay on the cone,
//         lambda_t < 0; a psi = 0 sweep must reach tension);
//   (ii)  p = p_cut at every tension return, within 1e-9 max(1, |p_cut|);
//   (iii) psi = 0: q at the first tension point >= 0.5 x q at the last cone point (the old collapse
//         returned q = 0 exactly; a continuous map moves q by about one sweep step);
//   (iv)  the FD tangent (check_fd_tangent's delta and 1e-7 bar) at a floored-apex tension return of
//         this deck with sigma_t = 10 c cot phi (the old exit-7 state; the old 1e-3 C_e tangent misses
//         by ~1). That return is on the failure line, fully detached, so the shipped tangent carries
//         the G07 floor (owner decision 2026-12-10, check 34): the FD of the stress is compared with
//         the no-floor tangent (HSReturnHooks::tension_floor = false), and the shipped one must be
//         exactly that + 1e-3 C_e (memcmp-equal to it if the return were not detached).
// stderr: "G07 sweep <lode> <variant> <p0> <q_tr> <max> <median> <n_tension>",
// "G07 fd <lode> <rel_err>" and "G07 floor <lode> <mode> <detached> <ok>", read back by
// test_ladruno_hs_kernel_cpp.py.
static int check_g07_floored_apex(const HSParams& p_base, const HSState& st_ocr, int lode) {
  const double a_t5 = 0.02 / std::tan(27.47 * kPi / 180.0);
  struct V { double c, psi, pmr, sigt; const char* name; };
  const V vars[] = {{0.02, 27.47, 1.0e-3, 0.0, "default"}, {0.02, 27.47, 1.0e-3, a_t5, "sigmat"},
                    {0.02, 27.47, 1.0e-5, a_t5, "pmin5_sigmat"}, {0.02, 3.0, 1.0e-3, 0.0, "psi3"},
                    {0.0, 27.47, 1.0e-3, 0.0, "c0"}, {0.02, 0.0, 1.0e-3, 0.0, "psi0"}};
  const double cases[3][2] = {{0.5, 5.0}, {0.5, 20.0}, {2.0, 10.0}};
  for (const V& v : vars) {
    for (const auto& cs : cases) {
      HSParams p;
      p.E50_ref = 45000.0; p.Eoed_ref = 45000.0; p.Eur_ref = 135000.0; p.m = 0.0; p.c = v.c;
      p.phi_deg = 27.47; p.psi_deg = v.psi; p.nu_ur = 0.45; p.p_ref = 100.0; p.Rf = 0.9;
      p.lode_shape = LODE_MC; p.pop = 1000.0; p.p_min_ratio = v.pmr; p.sigma_t = v.sigt;
      if (!p.finalize()) return 33;
      const double p_cut = std::max(p.p_min - p.a_apex, -p.sigma_t);
      const double p0 = cs[0], g = cs[1] / (std::sqrt(3.0) * p.Gur_ref);
      const double sig0[6] = {p0, p0, p0, 0.0, 0.0, 0.0};
      HSState st0;
      initialize_state_from_stress(p, sig0, st0);
      const int n = 401;
      std::vector<double> d;
      double prev[6] = {0, 0, 0, 0, 0, 0}, q_last_cone = -1.0, q_first_ten = -1.0;
      int n_ten = 0;
      for (int k = 0; k < n; ++k) {
        const double ptr = p0 + (static_cast<double>(k) / (n - 1)) * (-0.3 - p0);
        const double ev = (ptr - p0) / p.Kur_ref;
        const double e[6] = {ev / 2 + g / 2, ev / 2 - g / 2, 0.0, 0.0, 0.0, 0.0};
        HSState sn;
        double C[6][6];
        const ActiveRegime reg = return_map_3d_comp(p, st0, e, sn, C);
        if (reg == REGIME_REFUSED) {
          std::fprintf(stderr, "FAIL [g07 %s p0 %g q %g]: refused at p_tr %.6g\n", v.name, p0, cs[1], ptr);
          return 33;
        }
        const double pm = (sn.sig[0] + sn.sig[1] + sn.sig[2]) / 3.0;
        double dd = 0.0;
        for (int i = 0; i < 3; ++i) dd += (sn.sig[i] - pm) * (sn.sig[i] - pm);
        for (int i = 3; i < 6; ++i) dd += 2.0 * sn.sig[i] * sn.sig[i];
        const double q = std::sqrt(1.5 * dd);
        if (reg == REGIME_TENSION) {
          ++n_ten;
          if (std::abs(pm - p_cut) > 1.0e-9 * std::max(1.0, std::abs(p_cut))) {
            std::fprintf(stderr, "FAIL [g07 %s]: tension p = %.9g != p_cut %.9g\n", v.name, pm, p_cut);
            return 33;
          }
          if (q_first_ten < 0.0) q_first_ten = q;
        } else if (q_first_ten < 0.0) {
          q_last_cone = q;
        }
        if (k > 0) {
          double s2 = 0.0;
          for (int i = 0; i < 6; ++i) s2 += (sn.sig[i] - prev[i]) * (sn.sig[i] - prev[i]);
          d.push_back(std::sqrt(s2));
        }
        for (int i = 0; i < 6; ++i) prev[i] = sn.sig[i];
      }
      std::vector<double> srt = d;
      std::nth_element(srt.begin(), srt.begin() + srt.size() / 2, srt.end());
      const double med = srt[srt.size() / 2];
      const double mx = *std::max_element(d.begin(), d.end());
      std::fprintf(stderr, "G07 sweep %d %s %g %g %.6e %.6e %d\n", lode, v.name, p0, cs[1], mx, med, n_ten);
      // the trial crosses p_cut by construction (p_tr ends at -0.3 < p_cut); with psi > 0 the
      // dilatancy can keep every return on the cone (lambda_t < 0), with psi = 0 it cannot
      if (v.psi == 0.0 && n_ten == 0) {
        std::fprintf(stderr, "FAIL [g07 %s p0 %g q %g]: psi = 0 never reaches tension\n", v.name, p0, cs[1]);
        return 33;
      }
      if (mx > 100.0 * std::max(med, 1.0e-15) && mx > 0.01) {
        std::fprintf(stderr, "FAIL [g07 %s p0 %g q %g]: stress jump %.4g kPa (median %.3g)\n", v.name, p0, cs[1], mx, med);
        return 33;
      }
      if (v.psi == 0.0 && q_last_cone > 0.0 && q_first_ten < 0.5 * q_last_cone) {
        std::fprintf(stderr, "FAIL [g07 %s p0 %g q %g]: q %.4g at the first tension point vs %.4g on the cone\n",
                     v.name, p0, cs[1], q_first_ten, q_last_cone);
        return 33;
      }
    }
  }
  // (iv) the FD tangent at a floored-apex tension return (sigma_t >= c cot phi, the old exit-7 deck)
  HSParams pa = p_base;
  pa.sigma_t = 10.0 * pa.c / std::tan(pa.phi_deg * kPi / 180.0);
  if (!pa.finalize()) return 33;
  const double e_ta[6] = {-2.0e-2, -1.9e-2, -2.1e-2, 2.0e-3, -5.0e-4, 4.0e-4};
  HSReturnHooks nofloor;
  nofloor.tension_floor = false;
  HSState s_on, s_off;
  double C_on[6][6], C_off[6][6];
  const ActiveRegime r_on  = return_map_3d_comp(pa, st_ocr, e_ta, s_on, C_on);
  const ActiveRegime r_off = return_map_3d_comp(pa, st_ocr, e_ta, s_off, C_off, true, nofloor);
  if (r_on != REGIME_TENSION || r_off != REGIME_TENSION) {
    std::fprintf(stderr, "FAIL [g07_floored_apex]: regime %d / %d, not tension\n", static_cast<int>(r_on),
                 static_cast<int>(r_off));
    return 33;
  }
  const double delta = 1.0e-7;   // check_fd_tangent's
  double C_fd[6][6];
  for (int j = 0; j < 6; ++j) {
    double ep[6], em[6];
    for (int i = 0; i < 6; ++i) ep[i] = em[i] = e_ta[i];
    ep[j] += delta;
    em[j] -= delta;
    HSState sp, sm;
    double Cp[6][6], Cm[6][6];
    return_map_3d_comp(pa, st_ocr, ep, sp, Cp);
    return_map_3d_comp(pa, st_ocr, em, sm, Cm);
    for (int i = 0; i < 6; ++i) C_fd[i][j] = (sp.sig[i] - sm.sig[i]) / (2.0 * delta);
  }
  const double rel = frob_norm_diff(C_off, C_fd) / std::max(1.0, frob_norm(C_fd));
  TFTrial t;
  tf_trial(pa, st_ocr, e_ta, t);
  double q_lim = -1.0;
  const int m = tf_mode(pa, st_ocr, t, &q_lim);
  const bool det = (m == 2 || m == 3) || (m == 0 && q_lim == 0.0);   // as check 34 (vii)
  bool ok_floor = true;
  if (det) {
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) ok_floor = ok_floor && (C_on[i][j] == C_off[i][j] + 1.0e-3 * t.C_e[i][j]);
  } else {
    ok_floor = std::memcmp(C_on, C_off, sizeof(C_on)) == 0;
  }
  std::fprintf(stderr, "G07 fd %d %.6e\n", lode, rel);
  std::fprintf(stderr, "G07 floor %d %d %d %d\n", lode, m, det ? 1 : 0, ok_floor ? 1 : 0);
  if (rel > 1.0e-7) {
    std::fprintf(stderr, "FAIL [g07_floored_apex]: FD rel_err=%.3e > 1e-7 (no-floor tangent)\n", rel);
    return 33;
  }
  if (!ok_floor) {
    std::fprintf(stderr, "FAIL [g07_floored_apex mode %d]: C_alg is not the declared floor form\n", m);
    return 33;
  }
  return 0;
}
#endif

int main() {
  for (int lode : {LODE_MC, LODE_MN}) {
    HSParams p;
    p.E50_ref    = 37000.0;
    p.Eoed_ref   = 29600.0;
    p.Eur_ref    = 90000.0;
    p.m          = 0.50;
    p.c          = 5.0;
    p.phi_deg    = 38.0;
    p.psi_deg    = 10.0;
    p.K0nc       = 0.38;
    p.lode_shape = lode;
    if (!p.finalize()) return 1;
#ifndef LADRUNO_HS_CHECK_PRE_WP268_KERNEL
    {
      // WP-282 (G22): finalize refuses c < 0 (the apex a = c cot(phi) would sit on the
      // compressive side). Exit code 20 (G22's slot of the WP-282 allocation). Prints nothing
      // to stdout. Not built when the WP-268 bit-identity lane (test_ladruno_hs_dual_cpp.py)
      // compiles this harness against the pre-WP-268 header, which accepts c < 0: that lane
      // compares the double path's stdout of the old and new builds and needs both to exit 0.
      HSParams pn = p;
      pn.c = -1.0;
      if (pn.finalize()) {
        std::fprintf(stderr, "FAIL [%s]: finalize accepted c = -1\n", lode == LODE_MC ? "mc" : "mn");
        return 20;
      }
    }
#endif

    HSState st_ocr, st_fail, st_iso, st_k0, st_fail_cap;
    const double sig_ocr[6]  = {150.0, 95.0, 65.0, 12.0, -8.0, 5.0};
    const double sig_fail[6] = {415.0, 95.0, 90.0, 12.0, -8.0, 5.0};
    const double sig_iso[6]  = {100.0, 100.0, 100.0, 0.0, 0.0, 0.0};
    const double sig_k0[6]   = {100.0, 38.0, 38.0, 0.0, 0.0, 0.0};
    initialize_state_from_stress(p, sig_ocr,  st_ocr,  15.0);
    initialize_state_from_stress(p, sig_fail, st_fail, 15.0);
    initialize_state_from_stress(p, sig_iso,  st_iso,  1.0);
    st_iso.gamma_p = 0.05;
    initialize_state_from_stress(p, sig_k0,   st_k0,   1.0);
    initialize_state_from_stress(p, sig_fail, st_fail_cap, 1.0);

    const double e_el[6]   = {-1.0e-4, 5.0e-5, 5.0e-5, -2.0e-5, 1.0e-5, -1.0e-5};
    const double e_sh[6]   = {1.2e-3, -4.0e-4, -5.0e-4, 3.0e-4, -1.0e-4, 1.0e-4};
    const double e_fl[6]   = {2.5e-2, -1.2e-2, -1.2e-2, 3.0e-3, -1.0e-3, 1.0e-3};
    const double e_cp[6]   = {2.0e-3, 1.9e-3, 1.8e-3, 1.0e-4, -5.0e-5, 5.0e-5};
    const double e_sc[6]   = {1.5e-3, 0.0, 0.0, 1.0e-4, -5.0e-5, 3.0e-5};
    const double e_fc[6]   = {2.5e-2, -9.0e-3, -9.0e-3, 3.0e-3, -1.0e-3, 1.0e-3};

    if (!check_fd_tangent(p, st_ocr,      e_el, REGIME_ELASTIC,     "elastic"))     return 2;
    if (!check_fd_tangent(p, st_ocr,      e_sh, REGIME_SHEAR,       "shear"))       return 3;
    if (!check_fd_tangent(p, st_fail,     e_fl, REGIME_FAILURE,     "failure"))     return 4;
    if (!check_fd_tangent(p, st_iso,      e_cp, REGIME_CAP,         "cap"))         return 5;
    if (!check_fd_tangent(p, st_k0,       e_sc, REGIME_SHEAR_CAP,   "shear_cap"))   return 6;
    if (!check_fd_tangent(p, st_fail_cap, e_fc, REGIME_FAILURE_CAP, "failure_cap")) return 10;
    // Purely isotropic cap loading (q_tr = 0): used to return a tangent with zero shear
    // stiffness; FD perturbs the shear strains, so a missing deviatoric block fails here.
    const double e_iso[6]  = {2.0e-3, 2.0e-3, 2.0e-3, 0.0, 0.0, 0.0};
    if (!check_fd_tangent(p, st_iso,      e_iso, REGIME_CAP,        "cap_isotropic")) return 17;

#ifndef LADRUNO_HS_CHECK_PRE_WP268_KERNEL
    // WP-285 (G07): the tension cutoff at the floored apex (p_cut = p_min - a: sigma_t >= a - p_min,
    // or c cot phi <= p_min, i.e. every c = 0 deck) goes through solve_tension_corner like the case
    // above the apex. It replaces the pre-WP-285 apex block (exit 7), which pinned sigma = p_cut I
    // for a deep isotropic trial. stderr only (the WP-268 bit-identity lane compares stdout). Exit 33.
    {
      const int rc_g07 = check_g07_floored_apex(p, st_ocr, lode);
      if (rc_g07 != 0) return rc_g07;
    }
#endif

    // Tension cutoff ABOVE the apex (default sigma_t = 0 with c > 0): p = p_cut, q kept
    // on the cone (WP-210 round 4). (i) consistent tangent in the shear-root mode;
    // (ii) no stress jump along a strain path that crosses p_tr = p_cut -- the old apex
    // collapse jumped q from ~M_c a_apex to 0 there and stalled Newton in footing BVPs.
    {
      const double e_tc[6] = {-1.3e-3, -1.0e-3, -1.1e-3, 2.0e-3, -5.0e-4, 4.0e-4};
      HSState s_t;
      double C_t[6][6];
      if (return_map_3d_comp(p, st_ocr, e_tc, s_t, C_t) != REGIME_TENSION) {
        std::fprintf(stderr, "FAIL [tension_corner]: e_tc is not in the tension regime\n");
        return 18;
      }
      const double pt = (s_t.sig[0] + s_t.sig[1] + s_t.sig[2]) / 3.0;
      const double p_cut = std::max(p.p_min - p.a_apex, -p.sigma_t);
      if (std::abs(pt - p_cut) > 1.0e-10 || !(s_t.gamma_p > st_ocr.gamma_p)) {
        std::fprintf(stderr, "FAIL [tension_corner]: p=%.6g (p_cut %.6g)\n", pt, p_cut);
        return 18;
      }
      if (!check_fd_tangent(p, st_ocr, e_tc, REGIME_TENSION, "tension_corner")) return 18;

      const int N = 4000;
      double s_prev[6] = {0, 0, 0, 0, 0, 0}, max_jump = 0.0, sum_jump = 0.0;
      int n_ten = 0;
      for (int k = 0; k <= N; ++k) {
        const double t = 1.5 * k / N;
        double e[6];
        for (int i = 0; i < 6; ++i) e[i] = t * e_tc[i];
        HSState s_k;
        double C_k[6][6];
        if (return_map_3d_comp(p, st_ocr, e, s_k, C_k) == REGIME_TENSION) ++n_ten;
        if (k > 0) {
          double d = 0.0;
          for (int i = 0; i < 6; ++i) d += (s_k.sig[i] - s_prev[i]) * (s_k.sig[i] - s_prev[i]);
          d = std::sqrt(d);
          max_jump = std::max(max_jump, d);
          sum_jump += d;
        }
        for (int i = 0; i < 6; ++i) s_prev[i] = s_k.sig[i];
      }
      const double mean_jump = sum_jump / N;
      if (n_ten == 0 || n_ten == N + 1 || max_jump > 20.0 * mean_jump) {
        std::fprintf(stderr, "FAIL [tension_continuity]: max |dsig| %.3e vs mean %.3e (%d tension pts)\n",
                     max_jump, mean_jump, n_ten);
        return 19;
      }
    }

    // 3D cap normality check at general Lode angle (theta != +/- pi/6):
    {
      HSState st_cap;
      double C_cap[6][6];
      ActiveRegime reg_cap = return_map_3d_comp(p, st_iso, e_cp, st_cap, C_cap);
      if (reg_cap != REGIME_CAP) return 13;
      double p_n = 0.0, q_n = 0.0, x_n = 1.0, Th_n = 1.0, dTh_dx_n = 0.0;
      double k3_n = 1.0 / 3.0, dk3_dx_n = 0.0, Th_sig_n = 1.0, dTh_sig_dx_n = 0.0;
      double dq_n[6], dTh_n[6], ds_dp = 0.0, ds_dq = 0.0, s_n = 1.0;
      invariants_and_lode_grad(p, st_iso.sig, p_n, q_n, x_n, Th_n, dq_n, dTh_n);
      lode_factors_and_derivs(p, x_n, Th_n, dTh_dx_n, k3_n, dk3_dx_n, Th_sig_n, dTh_sig_dx_n);
      stiffness_scale_and_derivs(p, p_n, q_n, s_n, ds_dp, ds_dq, k3_n);
      double Ke = p.Kur_ref * s_n;
      double Ge = p.Gur_ref * s_n;
      double dsig[6];
      for (int i = 0; i < 6; ++i) dsig[i] = st_cap.sig[i] - st_iso.sig[i];
      double dp = (dsig[0] + dsig[1] + dsig[2]) / 3.0;
      double deps_e[6] = {
          dp / (3.0 * Ke) + (dsig[0] - dp) / (2.0 * Ge),
          dp / (3.0 * Ke) + (dsig[1] - dp) / (2.0 * Ge),
          dp / (3.0 * Ke) + (dsig[2] - dp) / (2.0 * Ge),
          dsig[3] / Ge,
          dsig[4] / Ge,
          dsig[5] / Ge
      };
      double deps_p[6];
      for (int i = 0; i < 6; ++i) deps_p[i] = e_cp[i] - deps_e[i];
      double p_c = 0.0, q_c = 0.0, x_c = 1.0, Th_c = 1.0;
      double dq_c[6], dTh_c[6];
      invariants_and_lode_grad(p, st_cap.sig, p_c, q_c, x_c, Th_c, dq_c, dTh_c);
      double p_hat_c = p_c + p.a_apex;
      double grad_fc[6];
      for (int i = 0; i < 6; ++i) {
        double m_i = (i < 3) ? (1.0 / 3.0) : 0.0;
        grad_fc[i] = 2.0 * p_hat_c * m_i + (2.0 * q_c / (p.alpha_cap * p.alpha_cap)) * dq_c[i];
      }
      static const double w_t[6] = {1.0, 1.0, 1.0, 0.5, 0.5, 0.5};
      double dot = 0.0, np2 = 0.0, ng2 = 0.0;
      for (int i = 0; i < 6; ++i) {
        dot += w_t[i] * deps_p[i] * grad_fc[i];
        np2 += w_t[i] * deps_p[i] * deps_p[i];
        ng2 += w_t[i] * grad_fc[i] * grad_fc[i];
      }
      double cos_ang = dot / std::sqrt(np2 * ng2);
      if (std::abs(1.0 - cos_ang) > 1.0e-13) {
        std::fprintf(stderr, "FAIL [cap_normality]: 1 - cos_ang = %.3e\n", 1.0 - cos_ang);
        return 14;
      }
    }

    // HSsmall elastoplastic tangent check:
    HSParams p_hss = p;
    p_hss.E50_ref          = 30000.0;
    p_hss.Eoed_ref         = 30000.0;
    p_hss.Eur_ref          = 90000.0;
    p_hss.m                = 0.55;
    p_hss.c                = 0.0;
    p_hss.phi_deg          = 38.0;
    p_hss.psi_deg          = 8.0;
    p_hss.use_small_strain = true;
    p_hss.G0_ref           = 112500.0;
    p_hss.gamma_07         = 2.0e-4;
    p_hss.alpha_cap        = -1.0;
    p_hss.beta_cap         = -1.0;
    if (!p_hss.finalize()) return 8;

    HSState st_hss0, st_hss1, st_hss_unl, st_hss_iso;
    double C_tmp[6][6];
    initialize_state_from_stress(p_hss, sig_ocr, st_hss0, 5.0);
    const double e_pre[6]  = {2.0e-4, -1.0e-4, -1.0e-4, 1.5e-4, 0.0, 0.0};
    const double e_next[6] = {1.4e-3, -6.0e-4, -5.0e-4, 4.0e-4, -1.0e-4, 1.0e-4};
    return_map_3d_comp(p_hss, st_hss0, e_pre, st_hss1, C_tmp);
    if (!check_fd_tangent(p_hss, st_hss1, e_next, REGIME_SHEAR, "hss_shear")) return 9;

    const double e_unl[6]   = {-2.0e-4, 1.0e-4, 1.0e-4, -1.5e-4, 0.0, 0.0};
    const double e_cross[6] = {3.2e-4, -1.4e-4, -1.5e-4, 2.5e-4, -2.0e-5, 1.0e-5};
    return_map_3d_comp(p_hss, st_hss1, e_unl, st_hss_unl, C_tmp);
    if (!check_fd_tangent(p_hss, st_hss_unl, e_cross, REGIME_SHEAR, "hss_masing_cross")) return 11;

    initialize_state_from_stress(p_hss, sig_iso, st_hss_iso, 1.0);
    st_hss_iso.gamma_p = 0.05;
    if (!check_fd_tangent(p_hss, st_hss_iso, e_cp, REGIME_CAP, "hss_cap")) return 12;

    // Verify 1D fallback for failure_mode == false (REGIME_SHEAR_CAP) in solve_regime4_corner:
    {
      double Th_f = 1.0, dTh_f = 0.0, k3_f = 1.0 / 3.0, dk3_f = 0.0, Ths_f = 1.0, dThs_f = 0.0;
      lode_factors_and_derivs(p, 0.35, Th_f, dTh_f, k3_f, dk3_f, Ths_f, dThs_f);
      double k1_f = 2.0 / 3.0, dk1_f = 0.0;
      k1_and_deriv(p, 0.35, k1_f, dk1_f);
      double p_2d = 0.0, q_2d = 0.0, dg_2d = 0.0, pp_2d = 0.0, sens_2d[2][4];
      double p_1d = 0.0, q_1d = 0.0, dg_1d = 0.0, pp_1d = 0.0, sens_1d[2][4];
      bool ok2d = solve_regime4_corner(
          p, 110.0, 138.5, Th_f, dTh_f, k3_f, dk3_f, Ths_f, dThs_f, k1_f, dk1_f,
          p.Kur_ref, p.Gur_ref, st_k0.gamma_p, st_k0.p_p, st_k0.void_ratio,
          false, p_2d, q_2d, dg_2d, pp_2d, sens_2d, false);
      bool ok1d = solve_regime4_corner(
          p, 110.0, 138.5, Th_f, dTh_f, k3_f, dk3_f, Ths_f, dThs_f, k1_f, dk1_f,
          p.Kur_ref, p.Gur_ref, st_k0.gamma_p, st_k0.p_p, st_k0.void_ratio,
          false, p_1d, q_1d, dg_1d, pp_1d, sens_1d, true);
      if (!ok2d || !ok1d || std::abs(p_2d - p_1d) > 1.0e-10 || std::abs(q_2d - q_1d) > 1.0e-10) {
        std::fprintf(stderr, "FAIL [regime4_1d_fallback]: p_2d=%.12f p_1d=%.12f q_2d=%.12f q_1d=%.12f\n",
                     p_2d, p_1d, q_2d, q_1d);
        return 15;
      }

      // High-confinement / small-p_ref ULP scaling check for solve_regime4_corner:
      HSParams p_hi = p;
      p_hi.p_ref     = 0.1;
      p_hi.alpha_cap = -1.0;
      p_hi.beta_cap  = -1.0;
      if (!p_hi.finalize()) return 16;
      double p_hi2d = 0.0, q_hi2d = 0.0, dg_hi2d = 0.0, pp_hi2d = 0.0, sens_hi2d[2][4];
      double p_hi1d = 0.0, q_hi1d = 0.0, dg_hi1d = 0.0, pp_hi1d = 0.0, sens_hi1d[2][4];
      bool ok_hi2d = solve_regime4_corner(
          p_hi, 65000.0, 30000.0, Th_f, dTh_f, k3_f, dk3_f, Ths_f, dThs_f, k1_f, dk1_f,
          p_hi.Kur_ref, p_hi.Gur_ref, 1.0e-5, 50000.0, 0.65,
          false, p_hi2d, q_hi2d, dg_hi2d, pp_hi2d, sens_hi2d, false);
      bool ok_hi1d = solve_regime4_corner(
          p_hi, 65000.0, 30000.0, Th_f, dTh_f, k3_f, dk3_f, Ths_f, dThs_f, k1_f, dk1_f,
          p_hi.Kur_ref, p_hi.Gur_ref, 1.0e-5, 50000.0, 0.65,
          false, p_hi1d, q_hi1d, dg_hi1d, pp_hi1d, sens_hi1d, true);
      if (!ok_hi2d || !ok_hi1d ||
          std::abs(p_hi2d - p_hi1d) / p_hi2d > 1.0e-11 ||
          std::abs(q_hi2d - q_hi1d) / q_hi2d > 1.0e-11) {
        std::fprintf(stderr, "FAIL [regime4_hi_ulp]: ok2d=%d ok1d=%d p_2d=%.12f p_1d=%.12f\n",
                     static_cast<int>(ok_hi2d), static_cast<int>(ok_hi1d), p_hi2d, p_hi1d);
        return 17;
      }
    }

    // Emit machine-precision comparison row for Python parity test:
    HSState st_out;
    double C_out[6][6];
    ActiveRegime reg_out = return_map_3d_comp(p, st_k0, e_sc, st_out, C_out);
    std::cout << std::setprecision(17)
              << "PARITY " << lode << " " << static_cast<int>(reg_out) << " "
              << p.alpha_cap << " " << p.beta_cap << " "
              << st_out.sig[0] << " " << st_out.sig[1] << " " << st_out.sig[2] << " "
              << st_out.sig[3] << " " << st_out.sig[4] << " " << st_out.sig[5] << " "
              << st_out.gamma_p << " " << st_out.p_p << " "
              << C_out[0][0] << " " << C_out[0][1] << " " << C_out[3][3] << "\n";
  }
#ifndef LADRUNO_HS_CHECK_PRE_WP268_KERNEL
  {
    const int rc_g03 = check_g03_initialize_with_history();   // WP-282 (G03), stderr only
    if (rc_g03 != 0) return rc_g03;
    const int rc_g06 = check_g06_zero_step();                 // WP-282 (G06), stderr only
    if (rc_g06 != 0) return rc_g06;
    check_g15_qtr0v_tangent();                                 // WP-285 (G15), stderr only
    const int rc_g08 = check_g08_strain_origin();              // WP-285 (G08), stderr only
    if (rc_g08 != 0) return rc_g08;
    const int rc_g14 = check_g14_substep();                    // WP-285 (G14), stderr only
    if (rc_g14 != 0) return rc_g14;
    const int rc_tf = check_tension_floor();                   // WP-285 (G07 floor), stderr only
    if (rc_tf != 0) return rc_tf;
  }
#endif
  std::cout << "LADRUNO_HS_KERNEL_OK\n";
  return 0;
}
