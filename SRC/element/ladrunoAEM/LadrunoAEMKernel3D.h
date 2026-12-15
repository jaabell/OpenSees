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

// Ladruno: Pure-C++17 3D SE(3) Applied Element Method (AEM) kernel.
//
// Header-only and OpenSees-free so it can be shared between Mode-A 3D interface
// elements (LadrunoAEMInterface3D), future Mode-F 3D explicit engines, and
// standalone C++ parity / FD-tangent unit tests.
//
// Formulation (ADR 0004; Ibrahimbegovic 2009; Ibrahimbegovic & Mikdad 1998):
//   - Configuration of each rigid block on SE(3): (u_a, q_a) with unit versor q_a.
//   - Geodesic midpoint frame on SO(3):
//       theta_ij = LogSO3(R_i^T R_j),  R_mid = R_i ExpSO3(0.5 * theta_ij),
//       Q_mid = R_mid R_0,  w = R_i theta_ij = R_mid theta_ij.
//   - Exact closed-form mid-frame spin operators:
//       H_j = 0.5*I - gamma(theta)*Hat(w),   H_i = 0.5*I + gamma(theta)*Hat(w),
//       gamma(theta) = tan(theta/4) / (2*theta).
//   - Exact 12-DOF internal force f_int = sum_s B_s^T f_loc and exact 12x12
//     consistent tangent K_T = K_M + K_G with spatial spin increments
//     delta(R_a) = Hat(delta_theta_a) R_a.
//   - Mesh-objective Mode-I fracture regularization (Ibrahimbegovic 2009 §8.4):
//       sigma(w) = ft * exp(-w / w_c),  w_c = G_f / ft - ft * L / (2 * E) > 0,
//     with Irwin/Bazant snap-back guard L < 2 * E * G_f / ft^2.
//   - Symplectic 5-stage McLachlan/Reich Lie-Verlet rigid-body step on T*SO(3).

#ifndef LadrunoAEMKernel3D_h
#define LadrunoAEMKernel3D_h

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace LadrunoAEMKernel3D {

// ---------------------------------------------------------------------------
// 1. Small 3D Linear Algebra & SO(3) / Versor Lie-Group Primitives
// ---------------------------------------------------------------------------

struct Versor {
  double w = 1.0;
  double x = 0.0;
  double y = 0.0;
  double z = 0.0;
};

inline double dot3(const double a[3], const double b[3]) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

inline double norm3(const double a[3]) {
  return std::sqrt(dot3(a, a));
}

inline void cross3(const double a[3], const double b[3], double out[3]) {
  out[0] = a[1] * b[2] - a[2] * b[1];
  out[1] = a[2] * b[0] - a[0] * b[2];
  out[2] = a[0] * b[1] - a[1] * b[0];
}

inline void hat3(const double v[3], double S[9]) {
  S[0] =  0.0;   S[1] = -v[2];  S[2] =  v[1];
  S[3] =  v[2];  S[4] =  0.0;   S[5] = -v[0];
  S[6] = -v[1];  S[7] =  v[0];  S[8] =  0.0;
}

inline void mat3Mul(const double A[9], const double B[9], double C[9]) {
  for (int i = 0; i < 3; ++i) {
    const double a0 = A[3 * i + 0];
    const double a1 = A[3 * i + 1];
    const double a2 = A[3 * i + 2];
    C[3 * i + 0] = a0 * B[0] + a1 * B[3] + a2 * B[6];
    C[3 * i + 1] = a0 * B[1] + a1 * B[4] + a2 * B[7];
    C[3 * i + 2] = a0 * B[2] + a1 * B[5] + a2 * B[8];
  }
}

inline void mat3TMul(const double A[9], const double B[9], double C[9]) {
  // C = A^T * B
  for (int i = 0; i < 3; ++i) {
    const double a0 = A[0 + i];
    const double a1 = A[3 + i];
    const double a2 = A[6 + i];
    C[3 * i + 0] = a0 * B[0] + a1 * B[3] + a2 * B[6];
    C[3 * i + 1] = a0 * B[1] + a1 * B[4] + a2 * B[7];
    C[3 * i + 2] = a0 * B[2] + a1 * B[5] + a2 * B[8];
  }
}

inline void mat3Vec(const double A[9], const double v[3], double out[3]) {
  out[0] = A[0] * v[0] + A[1] * v[1] + A[2] * v[2];
  out[1] = A[3] * v[0] + A[4] * v[1] + A[5] * v[2];
  out[2] = A[6] * v[0] + A[7] * v[1] + A[8] * v[2];
}

inline void mat3TVec(const double A[9], const double v[3], double out[3]) {
  out[0] = A[0] * v[0] + A[3] * v[1] + A[6] * v[2];
  out[1] = A[1] * v[0] + A[4] * v[1] + A[7] * v[2];
  out[2] = A[2] * v[0] + A[5] * v[1] + A[8] * v[2];
}

inline Versor versorIdentity() {
  return Versor{1.0, 0.0, 0.0, 0.0};
}

inline Versor versorNormalize(const Versor& q) {
  const double n = std::sqrt(q.w * q.w + q.x * q.x + q.y * q.y + q.z * q.z);
  if (!(n > 1.0e-15) || !std::isfinite(n)) {
    return versorIdentity();
  }
  const double inv = 1.0 / n;
  return Versor{q.w * inv, q.x * inv, q.y * inv, q.z * inv};
}

inline Versor versorMul(const Versor& a, const Versor& b) {
  return Versor{
      a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z,
      a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
      a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
      a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w};
}

inline Versor versorConj(const Versor& q) {
  return Versor{q.w, -q.x, -q.y, -q.z};
}

inline Versor versorFromVec(const double theta[3]) {
  const double th2 = dot3(theta, theta);
  double c = 1.0;
  double s = 0.5;
  if (th2 <= 1.0e-12) {
    c = 1.0 - th2 * (1.0 / 8.0 - th2 / 384.0);
    s = 0.5 - th2 * (1.0 / 48.0 - th2 / 3840.0);
  } else {
    const double th = std::sqrt(th2);
    c = std::cos(0.5 * th);
    s = std::sin(0.5 * th) / th;
  }
  return Versor{c, s * theta[0], s * theta[1], s * theta[2]};
}

inline void matrixFromVersor(const Versor& q, double R[9]) {
  const double w = q.w, x = q.x, y = q.y, z = q.z;
  R[0] = 1.0 - 2.0 * (y * y + z * z);
  R[1] = 2.0 * (x * y - w * z);
  R[2] = 2.0 * (x * z + w * y);
  R[3] = 2.0 * (x * y + w * z);
  R[4] = 1.0 - 2.0 * (x * x + z * z);
  R[5] = 2.0 * (y * z - w * x);
  R[6] = 2.0 * (x * z - w * y);
  R[7] = 2.0 * (y * z + w * x);
  R[8] = 1.0 - 2.0 * (x * x + y * y);
}

inline Versor versorFromMatrix(const double R[9]) {
  // Shepperd's method for numerical stability across the full SO(3) manifold.
  const double tr = R[0] + R[4] + R[8];
  Versor q;
  if (tr > 0.0) {
    const double s = std::sqrt(tr + 1.0) * 2.0;
    q.w = 0.25 * s;
    q.x = (R[7] - R[5]) / s;
    q.y = (R[2] - R[6]) / s;
    q.z = (R[3] - R[1]) / s;
  } else if (R[0] > R[4] && R[0] > R[8]) {
    const double s = std::sqrt(1.0 + R[0] - R[4] - R[8]) * 2.0;
    q.w = (R[7] - R[5]) / s;
    q.x = 0.25 * s;
    q.y = (R[1] + R[3]) / s;
    q.z = (R[2] + R[6]) / s;
  } else if (R[4] > R[8]) {
    const double s = std::sqrt(1.0 + R[4] - R[0] - R[8]) * 2.0;
    q.w = (R[2] - R[6]) / s;
    q.x = (R[1] + R[3]) / s;
    q.y = 0.25 * s;
    q.z = (R[5] + R[7]) / s;
  } else {
    const double s = std::sqrt(1.0 + R[8] - R[0] - R[4]) * 2.0;
    q.w = (R[3] - R[1]) / s;
    q.x = (R[2] + R[6]) / s;
    q.y = (R[5] + R[7]) / s;
    q.z = 0.25 * s;
  }
  return versorNormalize(q);
}

inline void vecFromVersor(const Versor& q, double theta[3]) {
  double q0 = q.w;
  const double qn = std::sqrt(q.x * q.x + q.y * q.y + q.z * q.z);
  if (qn == 0.0) {
    theta[0] = 0.0;
    theta[1] = 0.0;
    theta[2] = 0.0;
    return;
  }
  double sign = 1.0;
  if (q0 < 0.0) {
    q0 = -q0;
    sign = -1.0;
  }
  double factor = 0.0;
  if (qn < q0) {
    factor = sign * 2.0 * std::asin(std::min(1.0, qn)) / qn;
  } else {
    factor = sign * 2.0 * std::acos(std::min(1.0, q0)) / qn;
  }
  theta[0] = q.x * factor;
  theta[1] = q.y * factor;
  theta[2] = q.z * factor;
}

inline void expSO3(const double theta[3], double R[9]) {
  const double th2 = dot3(theta, theta);
  double a1 = 1.0;
  double a2 = 0.5;
  if (th2 <= 1.0e-12) {
    a1 = 1.0 - th2 * (1.0 / 6.0 - th2 * (1.0 / 120.0 - th2 / 5040.0));
    a2 = 0.5 - th2 * (1.0 / 24.0 - th2 * (1.0 / 720.0 - th2 / 40320.0));
  } else {
    const double th = std::sqrt(th2);
    a1 = std::sin(th) / th;
    a2 = (1.0 - std::cos(th)) / th2;
  }
  double S[9];
  double S2[9];
  hat3(theta, S);
  mat3Mul(S, S, S2);
  for (int i = 0; i < 9; ++i) {
    R[i] = ((i % 4 == 0) ? 1.0 : 0.0) + a1 * S[i] + a2 * S2[i];
  }
}

inline void logSO3(const double R[9], double theta[3]) {
  vecFromVersor(versorFromMatrix(R), theta);
}

inline void dLogSO3(const double w[3], bool leftSide, double Tinv[9]) {
  const double th2 = dot3(w, w);
  double eta = 1.0 / 12.0;
  if (th2 <= 1.0e-4) {
    const double th4 = th2 * th2;
    const double th6 = th4 * th2;
    eta = 1.0 / 12.0 + th2 / 720.0 + th4 / 30240.0 + th6 / 1209600.0;
  } else {
    const double th = std::sqrt(th2);
    const double half = 0.5 * th;
    // Use cos(th/2)/sin(th/2) rather than 1/tan(th/2) so theta -> pi is
    // strictly singularity-free (sin(pi/2) = 1, cos(pi/2) = 0 -> a1 = 0).
    const double a1 = half * std::cos(half) / std::sin(half);
    eta = (1.0 - a1) / th2;
  }
  double S[9];
  double S2[9];
  hat3(w, S);
  mat3Mul(S, S, S2);
  const double sign = leftSide ? -0.5 : 0.5;
  for (int i = 0; i < 9; ++i) {
    Tinv[i] = ((i % 4 == 0) ? 1.0 : 0.0) + sign * S[i] + eta * S2[i];
  }
}

inline void midSpinCoeffs(double th2, double& gamma, double& beta) {
  if (th2 <= 1.0e-4) {
    const double th4 = th2 * th2;
    const double th6 = th4 * th2;
    gamma = 1.0 / 8.0 + th2 / 384.0 + th4 / 15360.0 + 17.0 * th6 / 10321920.0;
    beta = 1.0 / 192.0 + th2 / 3840.0 + 17.0 * th4 / 1720320.0 +
           31.0 * th6 / 82575360.0;
  } else {
    const double th = std::sqrt(th2);
    const double q = 0.25 * th;
    const double t = std::tan(q);
    const double sec2 = 1.0 + t * t;
    gamma = t / (2.0 * th);
    beta = (q * sec2 - t) / (2.0 * th * th2);
  }
}

// ---------------------------------------------------------------------------
// 2. 3D Material, Spring & Interface Data Structures
// ---------------------------------------------------------------------------

enum MatKind3D {
  MAT3D_ELASTIC = 0,
  MAT3D_GF_TENSILE = 1,
  MAT3D_CONCRETE = 2
};

struct MatrixMat3D {
  int kind = MAT3D_ELASTIC;
  double E = 25.0e9;
  double G = 10.0e9;
  // Mode-I fracture energy regularization (Ibrahimbegovic 2009 §8.4)
  double ft = 3.0e6;
  double Gf = 0.0;
  double resShearMin = 1.0e-4;
  // Optional physical mixed-mode separation opening jump threshold (> 0 cuts
  // spring once sqrt(max(dn,0)^2 + dt1^2 + dt2^2) >= sepJump).
  double sepJump = 0.0;
  // Full 3D concrete compression + Mohr-Coulomb shear-normal parameters
  // (MAT3D_CONCRETE; mirrors MatrixMat2D in LadrunoAEMKernel2D.h).
  double fc = 30.0e6;
  double eps_c0 = 0.002;
  double eps_cu = 0.006;
  double tau0 = 3.0e6;
  double mu = 0.7;
  double res_shear_factor = 0.25;
  double eps_sep = 0.10;
  double tension_softening_eps = 0.002;
  double w_sep = 0.0;
};

struct RebarMat3D {
  double Es = 200.0e9;
  double Gs = 77.0e9;
  double fy = 420.0e6;
  double fu = 550.0e6;
  double hardening = 0.01;
  double eps_u = 0.12;
  double shear_weight = 0.2;
  double softening_factor = 0.1;
};

struct Spring3DState {
  double w_max = 0.0;
  double eps_max_t = 0.0;
  double eps_max_c = 0.0;
  double eps_p_c = 0.0;
  double eps_cut_c = 0.0;  // exact compressive onset strain when cut (0 if cut in tension/shear)
  double sig_c = 0.0;
  double tau1_c = 0.0;
  double tau2_c = 0.0;
  bool cracked = false;
  bool cut = false;
};

struct RebarSpring3DState {
  bool cut = false;
  double eps_p = 0.0;
  double alpha_back = 0.0;
  double sig_c = 0.0;
  double tau1_c = 0.0;
  double tau2_c = 0.0;
  double soften_rem = 1.0;
  double eps_cut = 0.0;
  double eps_max_cut = 0.0;
};

struct Spring3D {
  double r1_0[3] = {0.0, 0.0, 0.0};
  double r2_0[3] = {0.0, 0.0, 0.0};
  double area = 0.0;
  double length = 0.0;
  Spring3DState state;
  Spring3DState trial;
};

struct RebarSpring3D {
  double r1_0[3] = {0.0, 0.0, 0.0};
  double r2_0[3] = {0.0, 0.0, 0.0};
  double area = 0.0;
  double length = 0.0;
  // Initial orthonormal rebar basis [axis0, b1_0, b2_0] stored row-major (columns).
  double R_bar0[9] = {1.0, 0.0, 0.0,
                      0.0, 1.0, 0.0,
                      0.0, 0.0, 1.0};
  RebarMat3D mat;
  RebarSpring3DState state;
  RebarSpring3DState trial;
};

struct Interface3DData {
  int bi = -1;
  int bj = -1;
  // Initial face orthonormal basis R0 = [n0, t1_0, t2_0] stored row-major:
  //   n0   = {R0[0], R0[3], R0[6]}
  //   t1_0 = {R0[1], R0[4], R0[7]}
  //   t2_0 = {R0[2], R0[5], R0[8]}
  double R0[9] = {1.0, 0.0, 0.0,
                  0.0, 1.0, 0.0,
                  0.0, 0.0, 1.0};
  // Undeformed world-space face quad corners [p0(3), p1(3), p2(3), p3(3)] for 3D visualization.
  double faceQuad0[12] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                          0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  double effectiveLength = 0.0;
  MatrixMat3D mat;
  std::vector<Spring3D> springs;
  std::vector<RebarSpring3D> rebars;
  bool separated = false;
  bool cut_rebar_on_matrix_sep = true;
};

// Irwin / Bazant snap-back monotonicity check: L < 2 * E * G_f / ft^2.
inline bool checkSnapBackGuard(
    double L, double E, double ft, double Gf, double* lMaxOut = nullptr) {
  if (!(E > 0.0) || !(ft > 0.0) || !(Gf > 0.0) || !(L > 0.0)) {
    if (lMaxOut != nullptr) {
      *lMaxOut = 0.0;
    }
    return false;
  }
  const double lMax = (2.0 * E * Gf) / (ft * ft);
  if (lMaxOut != nullptr) {
    *lMaxOut = lMax;
  }
  return (Gf / ft - 0.5 * (ft * L / E)) > 0.0;
}

inline bool buildFaceBasis3D(
    const double n0In[3], const double t1In[3], double R0[9]) {
  const double nNorm = norm3(n0In);
  if (!(nNorm > 1.0e-12)) {
    return false;
  }
  const double n0[3] = {n0In[0] / nNorm, n0In[1] / nNorm, n0In[2] / nNorm};

  const double proj = dot3(t1In, n0);
  double t1[3] = {
      t1In[0] - proj * n0[0],
      t1In[1] - proj * n0[1],
      t1In[2] - proj * n0[2]};
  const double t1Norm = norm3(t1);
  if (!(t1Norm > 1.0e-12)) {
    return false;
  }
  t1[0] /= t1Norm;
  t1[1] /= t1Norm;
  t1[2] /= t1Norm;

  double t2[3];
  cross3(n0, t1, t2);

  // Columns are [n0, t1, t2]
  R0[0] = n0[0]; R0[1] = t1[0]; R0[2] = t2[0];
  R0[3] = n0[1]; R0[4] = t1[1]; R0[5] = t2[1];
  R0[6] = n0[2]; R0[7] = t1[2]; R0[8] = t2[2];
  return true;
}

inline Interface3DData makeRectFaceInterface3D(
    const double ci[3],
    const double cj[3],
    const double faceCenter[3],
    const double n0In[3],
    const double t1In[3],
    double width1,
    double width2,
    int n1,
    int n2,
    const MatrixMat3D& mat,
    double overrideLength = 0.0) {
  Interface3DData iface;
  iface.mat = mat;
  iface.separated = false;

  if (!buildFaceBasis3D(n0In, t1In, iface.R0)) {
    return iface;
  }

  const double n0[3] = {iface.R0[0], iface.R0[3], iface.R0[6]};
  const double t1[3] = {iface.R0[1], iface.R0[4], iface.R0[7]};
  const double t2[3] = {iface.R0[2], iface.R0[5], iface.R0[8]};

  double L = overrideLength;
  if (!(L > 0.0)) {
    const double dCent[3] = {cj[0] - ci[0], cj[1] - ci[1], cj[2] - ci[2]};
    L = std::fabs(dot3(dCent, n0));
    if (!(L > 1.0e-12)) {
      L = norm3(dCent);
    }
  }
  iface.effectiveLength = L;

  if (n1 < 1 || n2 < 1 || !(width1 > 0.0) || !(width2 > 0.0) || !(L > 1.0e-12)) {
    return iface;
  }

  // Record the 4 CCW undeformed face corners for Contract 2 3D fracture rendering
  const double hw1 = 0.5 * width1;
  const double hw2 = 0.5 * width2;
  const double qSigns[4][2] = {{-hw1, -hw2}, {hw1, -hw2}, {hw1, hw2}, {-hw1, hw2}};
  for (int c = 0; c < 4; ++c) {
    iface.faceQuad0[3 * c + 0] = faceCenter[0] + qSigns[c][0] * t1[0] + qSigns[c][1] * t2[0];
    iface.faceQuad0[3 * c + 1] = faceCenter[1] + qSigns[c][0] * t1[1] + qSigns[c][1] * t2[1];
    iface.faceQuad0[3 * c + 2] = faceCenter[2] + qSigns[c][0] * t1[2] + qSigns[c][1] * t2[2];
  }

  const double d1 = width1 / static_cast<double>(n1);
  const double d2 = width2 / static_cast<double>(n2);
  const double areaS = d1 * d2;

  iface.springs.reserve(static_cast<size_t>(n1) * static_cast<size_t>(n2));
  for (int i1 = 0; i1 < n1; ++i1) {
    const double s1 = -0.5 * width1 + (static_cast<double>(i1) + 0.5) * d1;
    for (int i2 = 0; i2 < n2; ++i2) {
      const double s2 = -0.5 * width2 + (static_cast<double>(i2) + 0.5) * d2;
      const double pt[3] = {
          faceCenter[0] + s1 * t1[0] + s2 * t2[0],
          faceCenter[1] + s1 * t1[1] + s2 * t2[1],
          faceCenter[2] + s1 * t1[2] + s2 * t2[2]};
      Spring3D sp;
      sp.r1_0[0] = pt[0] - ci[0];
      sp.r1_0[1] = pt[1] - ci[1];
      sp.r1_0[2] = pt[2] - ci[2];
      sp.r2_0[0] = pt[0] - cj[0];
      sp.r2_0[1] = pt[1] - cj[1];
      sp.r2_0[2] = pt[2] - cj[2];
      sp.area = areaS;
      sp.length = L;
      iface.springs.push_back(sp);
    }
  }
  return iface;
}

inline bool addRebarSpring3D(
    Interface3DData& iface,
    const double ci[3],
    const double cj[3],
    const double pt[3],
    double area,
    const double axis[3],
    const RebarMat3D& rmat) {
  const double aNorm = norm3(axis);
  if (!(area > 0.0) || !(aNorm > 1.0e-12) || !(iface.effectiveLength > 1.0e-12)) {
    return false;
  }
  const double ax[3] = {axis[0] / aNorm, axis[1] / aNorm, axis[2] / aNorm};
  // Deterministic non-parallel helper vector to complete right-handed basis [ax, b1, b2]
  double helper[3] = {0.0, 0.0, 1.0};
  if (std::fabs(ax[2]) > 0.9) {
    helper[0] = 1.0;
    helper[1] = 0.0;
    helper[2] = 0.0;
  }
  RebarSpring3D rb;
  if (!buildFaceBasis3D(ax, helper, rb.R_bar0)) {
    return false;
  }
  rb.r1_0[0] = pt[0] - ci[0];
  rb.r1_0[1] = pt[1] - ci[1];
  rb.r1_0[2] = pt[2] - ci[2];
  rb.r2_0[0] = pt[0] - cj[0];
  rb.r2_0[1] = pt[1] - cj[1];
  rb.r2_0[2] = pt[2] - cj[2];
  rb.area = area;
  rb.length = iface.effectiveLength;
  rb.mat = rmat;
  iface.rebars.push_back(rb);
  return true;
}

// ---------------------------------------------------------------------------
// 3. 3D Spring Constitutive Laws
//    - MAT3D_ELASTIC
//    - MAT3D_GF_TENSILE (Ibrahimbegovic §8.4 Mode-I G_f + mixed-mode sepJump)
//    - MAT3D_CONCRETE (compression crushing, G_f / strain tension, 3D isotropic
//      Mohr-Coulomb shear-normal coupling, mixed-mode w_sep, post-cut friction)
//    - 3D Rebar (bilinear kinematic axial + isotropic 2D dowel + strain ramp)
// ---------------------------------------------------------------------------

// Helper: 2D isotropic radial shear cap in (t1, t2) plane with exact tangent.
// Given shear trial tauTrial = G * [gam1, gam2], radius tauCap >= 0, and
// dCap_dEps = d(tauCap)/d(eps), fills tau[2] and stress-strain tangent blocks
// dTau_dEps[2] and dTau_dGam[4] (2x2 row-major).
inline void evalRadialShearCap3D(
    double G,
    double gam1,
    double gam2,
    double tauCap,
    double dCap_dEps,
    double tauOut[2],
    double dTau_dEps[2],
    double dTau_dGam[4]) {
  const double t1 = G * gam1;
  const double t2 = G * gam2;
  const double r = std::hypot(t1, t2);
  if (!(tauCap > 0.0)) {
    tauOut[0] = 0.0;
    tauOut[1] = 0.0;
    dTau_dEps[0] = 0.0;
    dTau_dEps[1] = 0.0;
    dTau_dGam[0] = 0.0;
    dTau_dGam[1] = 0.0;
    dTau_dGam[2] = 0.0;
    dTau_dGam[3] = 0.0;
    return;
  }
  if (r <= tauCap || !(r > 1.0e-30)) {
    tauOut[0] = t1;
    tauOut[1] = t2;
    dTau_dEps[0] = 0.0;
    dTau_dEps[1] = 0.0;
    dTau_dGam[0] = G;
    dTau_dGam[1] = 0.0;
    dTau_dGam[2] = 0.0;
    dTau_dGam[3] = G;
    return;
  }
  const double u1 = t1 / r;
  const double u2 = t2 / r;
  tauOut[0] = tauCap * u1;
  tauOut[1] = tauCap * u2;
  dTau_dEps[0] = dCap_dEps * u1;
  dTau_dEps[1] = dCap_dEps * u2;
  const double fac = (tauCap / r) * G;
  // Exact 2D radial projection tangent: (tauCap / r) * G * (I_2 - u u^T)
  dTau_dGam[0] = fac * (1.0 - u1 * u1);
  dTau_dGam[1] = -fac * (u1 * u2);
  dTau_dGam[2] = -fac * (u1 * u2);
  dTau_dGam[3] = fac * (1.0 - u2 * u2);
}

inline void evalSpring3D(
    const MatrixMat3D& mat,
    Spring3D& sp,
    const double dLoc[3],
    double fLoc[3],
    double dLocMat[9],
    bool compressionContactAfterCut = true,
    double cutCompBarrierRatio = 0.0) {
  for (int i = 0; i < 9; ++i) {
    dLocMat[i] = 0.0;
  }

  const double invL = 1.0 / sp.length;
  const double kn = mat.E * sp.area * invL;
  const double ks = mat.G * sp.area * invL;

  if (mat.kind == MAT3D_ELASTIC) {
    fLoc[0] = kn * dLoc[0];
    fLoc[1] = ks * dLoc[1];
    fLoc[2] = ks * dLoc[2];
    dLocMat[0] = kn;
    dLocMat[4] = ks;
    dLocMat[8] = ks;
    sp.trial = sp.state;
    sp.trial.sig_c = mat.E * dLoc[0] * invL;
    sp.trial.tau1_c = mat.G * dLoc[1] * invL;
    sp.trial.tau2_c = mat.G * dLoc[2] * invL;
    return;
  }

  const double dn = dLoc[0];
  const double dt1 = dLoc[1];
  const double dt2 = dLoc[2];
  const double dnPos = (dn > 0.0) ? dn : 0.0;
  const double mixedSepDisp = std::sqrt(dnPos * dnPos + dt1 * dt1 + dt2 * dt2);
  const double wSepEff = (mat.w_sep > 0.0) ? mat.w_sep : mat.sepJump;

  // --- Full 3D Concrete (compression crushing + G_f/strain tension + 3D Mohr-Coulomb) ---
  if (mat.kind == MAT3D_CONCRETE) {
    const double eps = dn * invL;
    const double gam1 = dt1 * invL;
    const double gam2 = dt2 * invL;
    const double areaOverL = sp.area * invL;

    sp.trial = sp.state;

    auto emitCutConcrete = [&]() {
      sp.trial.cracked = true;
      sp.trial.cut = true;
      if (compressionContactAfterCut && eps < 0.0) {
        // Mode-A closed contact penalty with pure Coulomb friction (cohesion = 0)
        // so closed cut joints resist sliding and shear rows remain non-singular.
        const double sig = mat.E * eps;
        const double Et = mat.E;
        double tau[2] = {0.0, 0.0};
        double dTau_dEps[2] = {0.0, 0.0};
        double dTau_dGam[4] = {0.0, 0.0, 0.0, 0.0};
        if (mat.mu > 0.0 && mat.G > 0.0) {
          const double tauCap = mat.mu * (-sig);
          evalRadialShearCap3D(
              mat.G, gam1, gam2, tauCap, -mat.mu * Et, tau, dTau_dEps, dTau_dGam);
        }
        sp.trial.sig_c = sig;
        sp.trial.tau1_c = tau[0];
        sp.trial.tau2_c = tau[1];
        fLoc[0] = sig * sp.area;
        fLoc[1] = tau[0] * sp.area;
        fLoc[2] = tau[1] * sp.area;
        dLocMat[0] = Et * areaOverL;
        dLocMat[3] = dTau_dEps[0] * areaOverL;
        dLocMat[4] = dTau_dGam[0] * areaOverL;
        dLocMat[5] = dTau_dGam[1] * areaOverL;
        dLocMat[6] = dTau_dEps[1] * areaOverL;
        dLocMat[7] = dTau_dGam[2] * areaOverL;
        dLocMat[8] = dTau_dGam[3] * areaOverL;
      } else if (cutCompBarrierRatio > 0.0 && eps < 0.0) {
        // Mode-F continuous solid-body compression barrier on cut springs while
        // the parent interface is still bonded (zero stress at cut onset -eps_cut_c:
        // crushing records exact -eps, tension/shear cut records 0.0).
        const double eOver = (-eps) - sp.trial.eps_cut_c;
        if (eOver > 0.0) {
          const double eBar = cutCompBarrierRatio * mat.E;
          const double sig = -eBar * eOver;
          sp.trial.sig_c = sig;
          sp.trial.tau1_c = 0.0;
          sp.trial.tau2_c = 0.0;
          fLoc[0] = sig * sp.area;
          fLoc[1] = 0.0;
          fLoc[2] = 0.0;
          dLocMat[0] = eBar * areaOverL;
        } else {
          sp.trial.sig_c = 0.0;
          sp.trial.tau1_c = 0.0;
          sp.trial.tau2_c = 0.0;
          fLoc[0] = 0.0;
          fLoc[1] = 0.0;
          fLoc[2] = 0.0;
        }
      } else {
        sp.trial.sig_c = 0.0;
        sp.trial.tau1_c = 0.0;
        sp.trial.tau2_c = 0.0;
        fLoc[0] = 0.0;
        fLoc[1] = 0.0;
        fLoc[2] = 0.0;
      }
    };

    if (sp.state.cut) {
      emitCutConcrete();
      return;
    }

    const bool sepReached = (wSepEff > 0.0)
        ? (mixedSepDisp >= wSepEff)
        : ((mixedSepDisp * invL) >= mat.eps_sep);
    if (sepReached || (-eps) >= 2.5 * mat.eps_cu) {
      if ((-eps) >= 2.5 * mat.eps_cu) {
        sp.trial.eps_cut_c = -eps;
        if (sp.trial.eps_max_c < -eps) {
          sp.trial.eps_max_c = -eps;
        }
      } else {
        sp.trial.eps_cut_c = 0.0;
      }
      emitCutConcrete();
      return;
    }

    const double eps_cr = mat.ft / mat.E;
    double sig = 0.0;
    double Et = 0.0;

    if (eps >= 0.0) {
      if (eps > sp.trial.eps_max_t) {
        sp.trial.eps_max_t = eps;
      }
      if (!sp.state.cracked && eps < eps_cr) {
        sig = mat.E * eps;
        Et = mat.E;
      } else {
        sp.trial.cracked = true;
        const double wPos = (eps > eps_cr) ? ((eps - eps_cr) * sp.length) : 0.0;
        if (wPos > sp.trial.w_max) {
          sp.trial.w_max = wPos;
        }
        if (mat.Gf > 0.0 && mat.ft > 0.0) {
          const double dnCr = eps_cr * sp.length;
          const double wc = mat.Gf / mat.ft - 0.5 * dnCr;
          if (wc > 0.0) {
            const bool onEnvelope = (!sp.state.cracked || eps >= sp.state.eps_max_t) && (eps >= eps_cr);
            if (onEnvelope) {
              const double wCur = (eps - eps_cr) * sp.length;
              const double envSig = mat.ft * std::exp(-wCur / wc);
              sig = envSig;
              Et = -(envSig / wc) * sp.length;
            } else {
              const double epsRef = std::max(sp.state.eps_max_t, eps_cr);
              const double wMax = (epsRef > eps_cr)
                  ? ((epsRef - eps_cr) * sp.length)
                  : 0.0;
              const double envSig = mat.ft * std::exp(-wMax / wc);
              if (epsRef <= 1.0e-12) {
                sig = 0.0;
                Et = 0.0;
              } else {
                const double sec = envSig / epsRef;
                sig = sec * eps;
                Et = sec;
              }
            }
          } else {
            sig = 0.0;
            Et = 0.0;
          }
        } else if (mat.tension_softening_eps > 0.0) {
          const bool onEnvelope = (!sp.state.cracked || eps >= sp.state.eps_max_t) && (eps >= eps_cr);
          if (onEnvelope) {
            const double uOpen = eps - eps_cr;
            const double envSig = mat.ft * std::exp(-3.0 * uOpen / mat.tension_softening_eps);
            if (envSig < 1.0e-4 * mat.ft) {
              sig = 0.0;
              Et = 0.0;
            } else {
              sig = envSig;
              Et = -(3.0 / mat.tension_softening_eps) * envSig;
            }
          } else {
            const double epsRef = std::max(sp.state.eps_max_t, eps_cr);
            const double uOpen = (epsRef > eps_cr) ? (epsRef - eps_cr) : 0.0;
            const double envSig = mat.ft * std::exp(-3.0 * uOpen / mat.tension_softening_eps);
            if (envSig < 1.0e-4 * mat.ft || epsRef <= 1.0e-12) {
              sig = 0.0;
              Et = 0.0;
            } else {
              const double sec = envSig / epsRef;
              sig = sec * eps;
              Et = sec;
            }
          }
        } else {
          sig = 0.0;
          Et = 0.0;
        }
      }
    } else {
      // Maekawa / parabolic-linear-residual compression crushing law (matches 2D)
      const double ec = -eps;
      if (ec > sp.trial.eps_max_c) {
        sp.trial.eps_max_c = ec;
        const double r = ec / mat.eps_c0;
        const double pRatio = r - 0.85 * (1.0 - std::exp(-1.2 * r));
        sp.trial.eps_p_c = mat.eps_c0 * ((pRatio > 0.0) ? pRatio : 0.0);
      }

      auto compEnv = [&](double eMag, double& sMag, double& etOut) {
        if (eMag <= mat.eps_c0) {
          const double r = eMag / mat.eps_c0;
          sMag = mat.fc * (2.0 * r - r * r);
          etOut = mat.fc * (2.0 / mat.eps_c0) * (1.0 - r);
        } else if (eMag < mat.eps_cu) {
          double denom = mat.eps_cu - mat.eps_c0;
          if (denom < 1.0e-9) denom = 1.0e-9;
          const double frac = (eMag - mat.eps_c0) / denom;
          sMag = mat.fc * (1.0 - 0.85 * frac);
          etOut = -0.85 * mat.fc / denom;
        } else {
          sMag = 0.15 * mat.fc;
          etOut = 0.0;
        }
      };

      if (ec >= sp.state.eps_max_c) {
        double sMag = 0.0;
        compEnv(ec, sMag, Et);
        sig = -sMag;
      } else {
        double sPeak = 0.0;
        double dummyEt = 0.0;
        compEnv(sp.state.eps_max_c, sPeak, dummyEt);
        double denom = sp.state.eps_max_c - sp.state.eps_p_c;
        if (denom < 1.0e-12) denom = 1.0e-12;
        double kUn = sPeak / denom;
        if (kUn > mat.E) kUn = mat.E;
        if (ec <= sp.state.eps_p_c) {
          sig = 0.0;
          Et = 0.0;
        } else {
          sig = -kUn * (ec - sp.state.eps_p_c);
          Et = kUn;
        }
      }
    }

    // 3D isotropic Mohr-Coulomb shear-normal envelope in face plane (t1, t2)
    const double tau1Trial = mat.G * gam1;
    const double tau2Trial = mat.G * gam2;
    const double tauMag = std::hypot(tau1Trial, tau2Trial);
    if (!sp.trial.cracked) {
      double tauLim = 0.0;
      if (sig <= 0.0) {
        tauLim = mat.tau0 + mat.mu * (-sig);
      } else if (mat.ft > 0.0) {
        const double f = 1.0 - sig / mat.ft;
        tauLim = mat.tau0 * ((f > 0.0) ? f : 0.0);
      }
      if (tauMag > tauLim) {
        sp.trial.cracked = true;
      }
    }

    double tau[2] = {0.0, 0.0};
    double dTau_dEps[2] = {0.0, 0.0};
    double dTau_dGam[4] = {0.0, 0.0, 0.0, 0.0};
    if (!sp.trial.cracked) {
      tau[0] = tau1Trial;
      tau[1] = tau2Trial;
      dTau_dGam[0] = mat.G;
      dTau_dGam[3] = mat.G;
    } else if (sig >= 0.0) {
      // Cracked-open: zero shear stress and tangent
    } else {
      // Cracked-closed: radial return onto Mohr-Coulomb disk with exact coupled tangent
      const double tauRes = mat.res_shear_factor * mat.tau0 + mat.mu * (-sig);
      evalRadialShearCap3D(
          mat.G, gam1, gam2, tauRes, -mat.mu * Et, tau, dTau_dEps, dTau_dGam);
    }

    sp.trial.sig_c = sig;
    sp.trial.tau1_c = tau[0];
    sp.trial.tau2_c = tau[1];
    fLoc[0] = sig * sp.area;
    fLoc[1] = tau[0] * sp.area;
    fLoc[2] = tau[1] * sp.area;
    dLocMat[0] = Et * areaOverL;
    dLocMat[3] = dTau_dEps[0] * areaOverL;
    dLocMat[4] = dTau_dGam[0] * areaOverL;
    dLocMat[5] = dTau_dGam[1] * areaOverL;
    dLocMat[6] = dTau_dEps[1] * areaOverL;
    dLocMat[7] = dTau_dGam[2] * areaOverL;
    dLocMat[8] = dTau_dGam[3] * areaOverL;
    return;
  }

  // --- MAT3D_GF_TENSILE: Ibrahimbegovic (2009) §8.4 distributional strong discontinuity ---
  if (sp.state.cut) {
    sp.trial = sp.state;
    if (compressionContactAfterCut && dn < 0.0) {
      fLoc[0] = kn * dn;
      fLoc[1] = 0.0;
      fLoc[2] = 0.0;
      dLocMat[0] = kn;
    } else if (cutCompBarrierRatio > 0.0 && dn < 0.0) {
      const double kBar = cutCompBarrierRatio * kn;
      fLoc[0] = kBar * dn;
      fLoc[1] = 0.0;
      fLoc[2] = 0.0;
      dLocMat[0] = kBar;
    } else {
      fLoc[0] = 0.0;
      fLoc[1] = 0.0;
      fLoc[2] = 0.0;
    }
    const double invA = (sp.area > 0.0) ? (1.0 / sp.area) : 0.0;
    sp.trial.sig_c = fLoc[0] * invA;
    sp.trial.tau1_c = 0.0;
    sp.trial.tau2_c = 0.0;
    return;
  }

  const double dnCr = mat.ft * sp.length / mat.E;
  const double wc = mat.Gf / mat.ft - 0.5 * dnCr;
  if (!(wc > 0.0)) {
    // Caller should reject snap-back geometry at construction; fail safe to zero.
    fLoc[0] = 0.0;
    fLoc[1] = 0.0;
    fLoc[2] = 0.0;
    sp.trial = sp.state;
    return;
  }

  double fn = 0.0;
  double dNn = 0.0;
  bool onSofteningEnvelope = false;

  if (dn <= 0.0) {
    // Compression: full intact stiffness (crack closes cleanly).
    fn = kn * dn;
    dNn = kn;
    sp.trial = sp.state;
  } else {
    const double wCur = dn - dnCr;
    if (!sp.state.cracked && wCur <= 0.0) {
      fn = kn * dn;
      dNn = kn;
      sp.trial = sp.state;
      sp.trial.cracked = false;
    } else {
      const double wPos = (wCur > 0.0) ? wCur : 0.0;
      const double wTrial = std::max(sp.state.w_max, wPos);
      sp.trial = sp.state;
      sp.trial.cracked = true;
      sp.trial.w_max = wTrial;

      if (wCur >= sp.state.w_max && wCur > 0.0) {
        onSofteningEnvelope = true;
        const double sig = mat.ft * std::exp(-wCur / wc);
        fn = sig * sp.area;
        dNn = -(sig / wc) * sp.area;
      } else {
        const double dnMax = dnCr + sp.state.w_max;
        const double sigMax = mat.ft * std::exp(-sp.state.w_max / wc);
        const double kSec = (sigMax * sp.area) / std::max(dnMax, 1.0e-15);
        fn = kSec * dn;
        dNn = kSec;
      }
    }
  }

  // Mixed-mode separation threshold marks trial.cut for commitInterface3D while
  // keeping the smooth softening tangent non-singular during the crossing Newton step.
  if (wSepEff > 0.0 && mixedSepDisp >= wSepEff) {
    sp.trial.cracked = true;
    sp.trial.cut = true;
  }

  // Shear degrades with tensile damage factor; include exact d(ks_eff)/d(dn)
  // cross-coupling terms on the active softening branch so K_T matches FD.
  double ksEff = ks;
  double dKsDdn = 0.0;
  if (sp.trial.cracked) {
    const double intact = std::exp(-sp.trial.w_max / wc);
    if (intact > mat.resShearMin) {
      ksEff = ks * intact;
      if (onSofteningEnvelope) {
        dKsDdn = -(ks * intact) / wc;
      }
    } else {
      ksEff = ks * mat.resShearMin;
    }
  }

  fLoc[0] = fn;
  fLoc[1] = ksEff * dt1;
  fLoc[2] = ksEff * dt2;
  const double invA = (sp.area > 0.0) ? (1.0 / sp.area) : 0.0;
  sp.trial.sig_c = fLoc[0] * invA;
  sp.trial.tau1_c = fLoc[1] * invA;
  sp.trial.tau2_c = fLoc[2] * invA;

  dLocMat[0] = dNn;
  dLocMat[3] = dKsDdn * dt1;
  dLocMat[4] = ksEff;
  dLocMat[6] = dKsDdn * dt2;
  dLocMat[8] = ksEff;
}

inline void evalRebarSpring3D(
    RebarSpring3D& rb,
    const double dLoc[3],
    double fLoc[3],
    double dLocMat[9]) {
  for (int i = 0; i < 9; ++i) {
    dLocMat[i] = 0.0;
  }
  rb.trial = rb.state;
  if (rb.state.cut && rb.state.soften_rem <= 1.0e-9) {
    rb.trial.sig_c = 0.0;
    rb.trial.tau1_c = 0.0;
    rb.trial.tau2_c = 0.0;
    fLoc[0] = 0.0;
    fLoc[1] = 0.0;
    fLoc[2] = 0.0;
    return;
  }

  const RebarMat3D& mat = rb.mat;
  const double invL = 1.0 / rb.length;
  const double areaOverL = rb.area * invL;
  const double eps = dLoc[0] * invL;
  const double gam1 = dLoc[1] * invL;
  const double gam2 = dLoc[2] * invL;

  double oneMinusB = 1.0 - mat.hardening;
  if (oneMinusB < 1.0e-9) oneMinusB = 1.0e-9;
  const double H = mat.hardening * mat.Es / oneMinusB;

  const double sigTrial = mat.Es * (eps - rb.state.eps_p);
  const double xi = sigTrial - rb.state.alpha_back;
  const double fyTest = std::fabs(xi) - mat.fy;

  double sig = sigTrial;
  double Et = mat.Es;
  if (fyTest > 0.0) {
    const double dgam = fyTest / (mat.Es + H);
    const double sgn = (xi >= 0.0) ? 1.0 : -1.0;
    rb.trial.eps_p = rb.state.eps_p + sgn * dgam;
    rb.trial.alpha_back = rb.state.alpha_back + sgn * H * dgam;
    sig = sigTrial - sgn * mat.Es * dgam;
    Et = mat.hardening * mat.Es;
  }

  // Isotropic 2D dowel shear with cap 0.6 * fu
  const double tauCap = 0.6 * mat.fu;
  double tau[2] = {0.0, 0.0};
  double dTau_dEps[2] = {0.0, 0.0};
  double dTau_dGam[4] = {0.0, 0.0, 0.0, 0.0};
  if (mat.Gs > 0.0) {
    evalRadialShearCap3D(mat.Gs, gam1, gam2, tauCap, 0.0, tau, dTau_dEps, dTau_dGam);
  }
  const double tauMag = std::hypot(tau[0], tau[1]);

  double dSig_dGam[2] = {0.0, 0.0};
  const double eqSig = std::hypot(sig, mat.shear_weight * tauMag);
  if (rb.state.cut || eqSig >= mat.fu || std::fabs(eps) >= mat.eps_u) {
    const double epsAbs = std::fabs(eps);
    bool onsetFromSigLim = false;
    double sigLimActive = 0.0;
    if (!rb.state.cut) {
      rb.trial.cut = true;
      double epsOnset = epsAbs;
      if (epsAbs >= mat.eps_u) {
        epsOnset = std::min(epsOnset, mat.eps_u);
      }
      if (eqSig >= mat.fu && Et > 0.0) {
        const double wTau = mat.shear_weight * tauMag;
        const double sigLim2 = mat.fu * mat.fu - wTau * wTau;
        const double sigLim = (sigLim2 > 0.0) ? std::sqrt(sigLim2) : 0.0;
        const double over = std::fabs(sig) - sigLim;
        if (over > 0.0) {
          const double epsSig = epsAbs - over / Et;
          if (epsSig >= 0.0 && epsSig < epsOnset) {
            epsOnset = epsSig;
            onsetFromSigLim = true;
            sigLimActive = sigLim;
          }
        }
      }
      rb.trial.eps_cut = epsOnset;
      rb.trial.eps_max_cut = epsAbs;
    }

    const double wRamp = (mat.softening_factor >= 1.0)
        ? 0.0
        : std::max(mat.softening_factor * mat.eps_u, 1.0e-4);
    const bool activeRamp = (!rb.state.cut) || (epsAbs > rb.state.eps_max_cut);
    const double epsEff = (epsAbs > rb.trial.eps_max_cut) ? epsAbs : rb.trial.eps_max_cut;
    rb.trial.eps_max_cut = epsEff;

    double rem = 0.0;
    if (wRamp > 0.0) {
      rem = 1.0 - (epsEff - rb.trial.eps_cut) / wRamp;
      if (rem < 0.0) rem = 0.0;
      if (rem > 1.0) rem = 1.0;
    }
    rb.trial.soften_rem = rem;

    if (rem <= 0.0) {
      sig = 0.0;
      tau[0] = 0.0;
      tau[1] = 0.0;
      Et = 0.0;
      dSig_dGam[0] = 0.0;
      dSig_dGam[1] = 0.0;
      dTau_dEps[0] = 0.0;
      dTau_dEps[1] = 0.0;
      dTau_dGam[0] = 0.0;
      dTau_dGam[1] = 0.0;
      dTau_dGam[2] = 0.0;
      dTau_dGam[3] = 0.0;
    } else {
      double dRem_dEps = 0.0;
      double dRem_dGam[2] = {0.0, 0.0};
      if (activeRamp && rem < 1.0 && wRamp > 0.0) {
        dRem_dEps = ((eps >= 0.0) ? -1.0 : 1.0) / wRamp;
        // On the first crossing step (!rb.state.cut) triggered by eqSig >= fu,
        // eps_cut depends on tauMag(gam1, gam2) through sigLim = sqrt(fu^2 - (w*tauMag)^2).
        if (onsetFromSigLim && sigLimActive > 1.0e-12 && Et > 0.0 && mat.shear_weight > 0.0) {
          const double w2 = mat.shear_weight * mat.shear_weight;
          const double pref = -(w2 / (sigLimActive * Et * wRamp));
          dRem_dGam[0] = pref * (tau[0] * dTau_dGam[0] + tau[1] * dTau_dGam[2]);
          dRem_dGam[1] = pref * (tau[0] * dTau_dGam[1] + tau[1] * dTau_dGam[3]);
        }
      }
      dSig_dGam[0] = dRem_dGam[0] * sig;
      dSig_dGam[1] = dRem_dGam[1] * sig;
      dTau_dEps[0] = dRem_dEps * tau[0];
      dTau_dEps[1] = dRem_dEps * tau[1];
      Et = rem * Et + dRem_dEps * sig;
      dTau_dGam[0] = rem * dTau_dGam[0] + dRem_dGam[0] * tau[0];
      dTau_dGam[1] = rem * dTau_dGam[1] + dRem_dGam[1] * tau[0];
      dTau_dGam[2] = rem * dTau_dGam[2] + dRem_dGam[0] * tau[1];
      dTau_dGam[3] = rem * dTau_dGam[3] + dRem_dGam[1] * tau[1];
      sig *= rem;
      tau[0] *= rem;
      tau[1] *= rem;
    }
  }

  rb.trial.sig_c = sig;
  rb.trial.tau1_c = tau[0];
  rb.trial.tau2_c = tau[1];
  fLoc[0] = sig * rb.area;
  fLoc[1] = tau[0] * rb.area;
  fLoc[2] = tau[1] * rb.area;
  dLocMat[0] = Et * areaOverL;
  dLocMat[1] = dSig_dGam[0] * areaOverL;
  dLocMat[2] = dSig_dGam[1] * areaOverL;
  dLocMat[3] = dTau_dEps[0] * areaOverL;
  dLocMat[4] = dTau_dGam[0] * areaOverL;
  dLocMat[5] = dTau_dGam[1] * areaOverL;
  dLocMat[6] = dTau_dEps[1] * areaOverL;
  dLocMat[7] = dTau_dGam[2] * areaOverL;
  dLocMat[8] = dTau_dGam[3] * areaOverL;
}

// ---------------------------------------------------------------------------
// 4. Exact SE(3) Geodesic Mid-Plane Interface Residual & 12x12 Tangent
// ---------------------------------------------------------------------------

// Helper: add 3x3 block (scale * M) into 12x12 row-major matrix K at (row0, col0).
inline void addBlock3x3(
    double K[144], int row0, int col0, const double M[9], double scale = 1.0) {
  for (int r = 0; r < 3; ++r) {
    double* kRow = &K[(row0 + r) * 12 + col0];
    kRow[0] += scale * M[3 * r + 0];
    kRow[1] += scale * M[3 * r + 1];
    kRow[2] += scale * M[3 * r + 2];
  }
}

// Evaluate exact 12-DOF internal force fOut[12] and 12x12 consistent tangent
// kOut[144] (row-major) for a 3D SE(3) interface.
//
// Inputs:
//   ui[3], qi : block i centroid translation & unit versor orientation
//   uj[3], qj : block j centroid translation & unit versor orientation
// DOF ordering: [u_i (0..2), theta_i (3..5), u_j (6..8), theta_j (9..11)],
// where incremental rotations are spatial spins delta(R_a) = Hat(dtheta_a) R_a.
inline void interfaceResidualAndTangent3D(
    Interface3DData& iface,
    const double ui[3],
    const Versor& qi,
    const double uj[3],
    const Versor& qj,
    double fOut[12],
    double* kOut,
    bool includeKg = true,
    bool symmetrizeK = false,
    bool compressionContactAfterCut = true,
    double cutCompBarrierRatio = 0.0) {
  for (int i = 0; i < 12; ++i) {
    fOut[i] = 0.0;
  }
  const bool wantK = (kOut != nullptr);
  const bool doKg = wantK && includeKg;
  if (wantK) {
    for (int i = 0; i < 144; ++i) {
      kOut[i] = 0.0;
    }
  }
  if (iface.separated && !compressionContactAfterCut) {
    return;
  }

  double Ri[9];
  double Rj[9];
  matrixFromVersor(qi, Ri);
  matrixFromVersor(qj, Rj);

  // Geodesic midpoint on SO(3): R_ij = R_i^T R_j = ExpSO3(theta_ij)
  double Rij[9];
  mat3TMul(Ri, Rj, Rij);
  double thetaIj[3];
  logSO3(Rij, thetaIj);

  const double halfTheta[3] = {
      0.5 * thetaIj[0], 0.5 * thetaIj[1], 0.5 * thetaIj[2]};
  double Rhalf[9];
  expSO3(halfTheta, Rhalf);

  double Rmid[9];
  mat3Mul(Ri, Rhalf, Rmid);

  double Qmid[9];
  mat3Mul(Rmid, iface.R0, Qmid);

  // Spatial relative rotation vector w = R_i theta_ij = R_mid theta_ij
  double w[3];
  mat3Vec(Ri, thetaIj, w);
  const double th2 = dot3(w, w);
  double gamma = 0.0;
  double beta = 0.0;
  midSpinCoeffs(th2, gamma, beta);

  double Sw[9];
  hat3(w, Sw);

  // Exact mid-frame spin operators: delta(theta_mid) = H_i dtheta_i + H_j dtheta_j
  double Hi[9];
  double Hj[9];
  double HiT[9];
  double HjT[9];
  for (int idx = 0; idx < 9; ++idx) {
    const double eye = (idx % 4 == 0) ? 0.5 : 0.0;
    Hi[idx] = eye + gamma * Sw[idx];
    Hj[idx] = eye - gamma * Sw[idx];
  }
  for (int r = 0; r < 3; ++r) {
    for (int c = 0; c < 3; ++c) {
      HiT[3 * r + c] = Hi[3 * c + r];
      HjT[3 * r + c] = Hj[3 * c + r];
    }
  }

  // Inverse exponential differentials for delta(w) = -T_R^{-1} dtheta_i + T_L^{-1} dtheta_j
  double dLogL[9];
  double dLogR[9];
  if (doKg) {
    dLogSO3(w, true, dLogL);
    dLogSO3(w, false, dLogR);
  }

  const double du[3] = {uj[0] - ui[0], uj[1] - ui[1], uj[2] - ui[2]};
  double mTot[3] = {0.0, 0.0, 0.0};

  // Shared SE(3) spring scatter lambda (used by both matrix & 3D rebar springs).
  auto scatterOneSpring = [&](const double Qframe[9],
                              const double r1[3],
                              const double r2[3],
                              const double dp[3],
                              const double fLoc[3],
                              const double Dloc[9]) {
    double fg[3];
    mat3Vec(Qframe, fLoc, fg);

    if (!wantK) {
      // Forces-only explicit fast path: exact B^T fLoc without forming B or K_M/K_G.
      //   f_ui = -fg,  f_uj = +fg
      //   f_ti = -(r1 x fg) - Hi^T (dp x fg)
      //   f_tj = +(r2 x fg) - Hj^T (dp x fg)
      double r1xf[3], r2xf[3], ms[3], msi[3], msj[3];
      cross3(r1, fg, r1xf);
      cross3(r2, fg, r2xf);
      cross3(dp, fg, ms);
      mat3Vec(HiT, ms, msi);
      mat3Vec(HjT, ms, msj);
      for (int c = 0; c < 3; ++c) {
        fOut[0 + c] -= fg[c];
        fOut[3 + c] += -r1xf[c] - msi[c];
        fOut[6 + c] += fg[c];
        fOut[9 + c] +=  r2xf[c] - msj[c];
      }
      return;
    }

    double Sr1[9];
    double Sr2[9];
    double Sdp[9];
    double Sf[9];
    hat3(r1, Sr1);
    hat3(r2, Sr2);
    hat3(dp, Sdp);
    hat3(fg, Sf);

    // Build B (3x12) row-major:
    //   B[:, 0:3]  = -Qframe^T
    //   B[:, 3:6]  =  Qframe^T (Sr1 + Sdp Hi)
    //   B[:, 6:9]  =  Qframe^T
    //   B[:, 9:12] =  Qframe^T (-Sr2 + Sdp Hj)
    double SdpHi[9];
    double SdpHj[9];
    mat3Mul(Sdp, Hi, SdpHi);
    mat3Mul(Sdp, Hj, SdpHj);

    double Mti[9];
    double Mtj[9];
    for (int idx = 0; idx < 9; ++idx) {
      Mti[idx] = Sr1[idx] + SdpHi[idx];
      Mtj[idx] = -Sr2[idx] + SdpHj[idx];
    }

    double Bti[9];
    double Btj[9];
    mat3TMul(Qframe, Mti, Bti);
    mat3TMul(Qframe, Mtj, Btj);

    double B[3][12];
    for (int r = 0; r < 3; ++r) {
      for (int c = 0; c < 3; ++c) {
        const double qtc = Qframe[3 * c + r];  // Qframe^T(r, c)
        B[r][0 + c] = -qtc;
        B[r][3 + c] = Bti[3 * r + c];
        B[r][6 + c] = qtc;
        B[r][9 + c] = Btj[3 * r + c];
      }
    }

    // Internal force: fOut += B^T fLoc
    for (int a = 0; a < 12; ++a) {
      fOut[a] += B[0][a] * fLoc[0] + B[1][a] * fLoc[1] + B[2][a] * fLoc[2];
    }

    // Material tangent: K_M += B^T Dloc B
    double DB[3][12];
    for (int a = 0; a < 12; ++a) {
      const double b0 = B[0][a];
      const double b1 = B[1][a];
      const double b2 = B[2][a];
      DB[0][a] = Dloc[0] * b0 + Dloc[1] * b1 + Dloc[2] * b2;
      DB[1][a] = Dloc[3] * b0 + Dloc[4] * b1 + Dloc[5] * b2;
      DB[2][a] = Dloc[6] * b0 + Dloc[7] * b1 + Dloc[8] * b2;
    }
    for (int a = 0; a < 12; ++a) {
      const double ba0 = B[0][a];
      const double ba1 = B[1][a];
      const double ba2 = B[2][a];
      double* kRow = &kOut[a * 12];
      for (int b = 0; b < 12; ++b) {
        kRow[b] += ba0 * DB[0][b] + ba1 * DB[1][b] + ba2 * DB[2][b];
      }
    }

    if (doKg) {
      double ms[3];
      cross3(dp, fg, ms);
      mTot[0] += ms[0];
      mTot[1] += ms[1];
      mTot[2] += ms[2];

      // d_fg_ti = -Sf Hi,  d_fg_tj = -Sf Hj
      double dfgTi[9];
      double dfgTj[9];
      mat3Mul(Sf, Hi, dfgTi);
      mat3Mul(Sf, Hj, dfgTj);
      for (int idx = 0; idx < 9; ++idx) {
        dfgTi[idx] = -dfgTi[idx];
        dfgTj[idx] = -dfgTj[idx];
      }

      // 1) Translational rows
      addBlock3x3(kOut, 0, 3, dfgTi, -1.0);
      addBlock3x3(kOut, 0, 9, dfgTj, -1.0);
      addBlock3x3(kOut, 6, 3, dfgTi,  1.0);
      addBlock3x3(kOut, 6, 9, dfgTj,  1.0);

      // 2) Direct lever-arm moment terms
      double SfSr1[9];
      double SfSr2[9];
      double Sr1DfgTi[9];
      double Sr1DfgTj[9];
      double Sr2DfgTi[9];
      double Sr2DfgTj[9];
      mat3Mul(Sf, Sr1, SfSr1);
      mat3Mul(Sf, Sr2, SfSr2);
      mat3Mul(Sr1, dfgTi, Sr1DfgTi);
      mat3Mul(Sr1, dfgTj, Sr1DfgTj);
      mat3Mul(Sr2, dfgTi, Sr2DfgTi);
      mat3Mul(Sr2, dfgTj, Sr2DfgTj);

      addBlock3x3(kOut, 3, 3, SfSr1, -1.0);
      addBlock3x3(kOut, 3, 3, Sr1DfgTi, -1.0);
      addBlock3x3(kOut, 3, 9, Sr1DfgTj, -1.0);

      addBlock3x3(kOut, 9, 3, Sr2DfgTi, 1.0);
      addBlock3x3(kOut, 9, 9, SfSr2, 1.0);
      addBlock3x3(kOut, 9, 9, Sr2DfgTj, 1.0);

      // 3) Frame-spin couple variation at fixed H_a: -H_a^T d(m_s)
      double SdpDfgTi[9];
      double SdpDfgTj[9];
      mat3Mul(Sdp, dfgTi, SdpDfgTi);
      mat3Mul(Sdp, dfgTj, SdpDfgTj);

      double dmTi[9];
      double dmTj[9];
      for (int idx = 0; idx < 9; ++idx) {
        dmTi[idx] = -SfSr1[idx] + SdpDfgTi[idx];
        dmTj[idx] =  SfSr2[idx] + SdpDfgTj[idx];
      }

      double tmp[9];
      // Row 3..5: -Hi^T * dm
      mat3Mul(HiT, Sf, tmp);
      addBlock3x3(kOut, 3, 0, tmp, -1.0);
      addBlock3x3(kOut, 3, 6, tmp,  1.0);
      mat3Mul(HiT, dmTi, tmp);
      addBlock3x3(kOut, 3, 3, tmp, -1.0);
      mat3Mul(HiT, dmTj, tmp);
      addBlock3x3(kOut, 3, 9, tmp, -1.0);

      // Row 9..11: -Hj^T * dm
      mat3Mul(HjT, Sf, tmp);
      addBlock3x3(kOut, 9, 0, tmp, -1.0);
      addBlock3x3(kOut, 9, 6, tmp,  1.0);
      mat3Mul(HjT, dmTi, tmp);
      addBlock3x3(kOut, 9, 3, tmp, -1.0);
      mat3Mul(HjT, dmTj, tmp);
      addBlock3x3(kOut, 9, 9, tmp, -1.0);
    }
  };

  if (!iface.separated || compressionContactAfterCut) {
    // --- Matrix springs ---
    for (size_t s = 0; s < iface.springs.size(); ++s) {
      Spring3D& sp = iface.springs[s];
      if (sp.state.cut && !compressionContactAfterCut && !(cutCompBarrierRatio > 0.0)) {
        sp.trial = sp.state;
        continue;
      }

      double r1[3];
      double r2[3];
      mat3Vec(Ri, sp.r1_0, r1);
      mat3Vec(Rj, sp.r2_0, r2);

      // Cancellation-free relative spring-tip jump:
      //   dp = (xj + r2) - (xi + r1) = (uj - ui) + (r2 - r2_0) - (r1 - r1_0)
      const double dp[3] = {
          du[0] + (r2[0] - sp.r2_0[0]) - (r1[0] - sp.r1_0[0]),
          du[1] + (r2[1] - sp.r2_0[1]) - (r1[1] - sp.r1_0[1]),
          du[2] + (r2[2] - sp.r2_0[2]) - (r1[2] - sp.r1_0[2])};

      double dLoc[3];
      mat3TVec(Qmid, dp, dLoc);

      double fLoc[3];
      double Dloc[9];
      evalSpring3D(
          iface.mat, sp, dLoc, fLoc, Dloc, compressionContactAfterCut, cutCompBarrierRatio);
      scatterOneSpring(Qmid, r1, r2, dp, fLoc, Dloc);
    }
  }

  if (!iface.separated) {
    // --- 3D Rebar springs (convected by the same geodesic mid-frame Rmid) ---
    for (size_t r = 0; r < iface.rebars.size(); ++r) {
      RebarSpring3D& rb = iface.rebars[r];
      if (rb.state.cut && rb.state.soften_rem <= 1.0e-9) {
        rb.trial = rb.state;
        rb.trial.sig_c = 0.0;
        rb.trial.tau1_c = 0.0;
        rb.trial.tau2_c = 0.0;
        continue;
      }

      double Qbar[9];
      mat3Mul(Rmid, rb.R_bar0, Qbar);

      double r1[3];
      double r2[3];
      mat3Vec(Ri, rb.r1_0, r1);
      mat3Vec(Rj, rb.r2_0, r2);

      const double dp[3] = {
          du[0] + (r2[0] - rb.r2_0[0]) - (r1[0] - rb.r1_0[0]),
          du[1] + (r2[1] - rb.r2_0[1]) - (r1[1] - rb.r1_0[1]),
          du[2] + (r2[2] - rb.r2_0[2]) - (r1[2] - rb.r1_0[2])};

      double dLoc[3];
      mat3TVec(Qbar, dp, dLoc);

      double fLoc[3];
      double Dloc[9];
      evalRebarSpring3D(rb, dLoc, fLoc, Dloc);
      scatterOneSpring(Qbar, r1, r2, dp, fLoc, Dloc);
    }
  }

  if (doKg) {
    // 4) Interface-wide variation of H_a^T acting on total spring couple mTot
    double wxm[3];
    cross3(w, mTot, wxm);
    double Sm[9];
    hat3(mTot, Sm);

    double Gw[9];
    for (int r = 0; r < 3; ++r) {
      for (int c = 0; c < 3; ++c) {
        Gw[3 * r + c] = -gamma * Sm[3 * r + c] + beta * wxm[r] * w[c];
      }
    }

    double dTi[9];
    double dTj[9];
    mat3Mul(Gw, dLogR, dTi);
    mat3Mul(Gw, dLogL, dTj);
    for (int idx = 0; idx < 9; ++idx) {
      dTi[idx] = -dTi[idx];
    }

    addBlock3x3(kOut, 3, 3, dTi,  1.0);
    addBlock3x3(kOut, 3, 9, dTj,  1.0);
    addBlock3x3(kOut, 9, 3, dTi, -1.0);
    addBlock3x3(kOut, 9, 9, dTj, -1.0);
  }

  if (wantK && symmetrizeK) {
    for (int r = 0; r < 12; ++r) {
      for (int c = r + 1; c < 12; ++c) {
        const double avg = 0.5 * (kOut[r * 12 + c] + kOut[c * 12 + r]);
        kOut[r * 12 + c] = avg;
        kOut[c * 12 + r] = avg;
      }
    }
  }
}

// Commit spring trial state; returns true if interface became newly separated.
inline bool commitInterface3D(Interface3DData& iface) {
  if (iface.separated) {
    return false;
  }
  bool allMatCut = !iface.springs.empty();
  for (size_t s = 0; s < iface.springs.size(); ++s) {
    iface.springs[s].state = iface.springs[s].trial;
    if (!iface.springs[s].state.cut) {
      allMatCut = false;
    }
  }
  bool allRbCut = true;
  for (size_t r = 0; r < iface.rebars.size(); ++r) {
    iface.rebars[r].state = iface.rebars[r].trial;
    if (!(iface.rebars[r].state.cut && iface.rebars[r].state.soften_rem <= 1.0e-9)) {
      allRbCut = false;
    }
  }

  const bool canSeparate =
      (iface.mat.kind == MAT3D_CONCRETE) ||
      (iface.mat.sepJump > 0.0) ||
      (iface.mat.w_sep > 0.0);
  if (allMatCut && canSeparate && (iface.cut_rebar_on_matrix_sep || allRbCut)) {
    iface.separated = true;
    for (size_t r = 0; r < iface.rebars.size(); ++r) {
      iface.rebars[r].state.cut = true;
      iface.rebars[r].state.soften_rem = 0.0;
      iface.rebars[r].trial = iface.rebars[r].state;
    }
    return true;
  }
  return false;
}

inline void revertInterfaceTrial3D(Interface3DData& iface) {
  for (size_t s = 0; s < iface.springs.size(); ++s) {
    iface.springs[s].trial = iface.springs[s].state;
  }
  for (size_t r = 0; r < iface.rebars.size(); ++r) {
    iface.rebars[r].trial = iface.rebars[r].state;
  }
}

inline void revertInterfaceToStart3D(Interface3DData& iface) {
  iface.separated = false;
  for (size_t s = 0; s < iface.springs.size(); ++s) {
    iface.springs[s].state = Spring3DState{};
    iface.springs[s].trial = Spring3DState{};
  }
  for (size_t r = 0; r < iface.rebars.size(); ++r) {
    iface.rebars[r].state = RebarSpring3DState{};
    iface.rebars[r].trial = RebarSpring3DState{};
  }
}

inline double interfaceDamageRatio3D(const Interface3DData& iface) {
  if (iface.springs.empty()) {
    return 0.0;
  }
  if (iface.separated) {
    return 1.0;
  }
  if (iface.mat.kind == MAT3D_ELASTIC) {
    return 0.0;
  }
  if (iface.mat.kind == MAT3D_CONCRETE) {
    int dmg = 0;
    for (size_t s = 0; s < iface.springs.size(); ++s) {
      if (iface.springs[s].state.cracked || iface.springs[s].state.cut) {
        ++dmg;
      }
    }
    return static_cast<double>(dmg) / static_cast<double>(iface.springs.size());
  }
  double sum = 0.0;
  for (size_t s = 0; s < iface.springs.size(); ++s) {
    const Spring3D& sp = iface.springs[s];
    if (sp.state.cut) {
      sum += 1.0;
    } else if (sp.state.cracked) {
      const double dnCr = iface.mat.ft * sp.length / iface.mat.E;
      const double wc = iface.mat.Gf / iface.mat.ft - 0.5 * dnCr;
      if (wc > 0.0) {
        sum += (1.0 - std::exp(-sp.state.w_max / wc));
      } else {
        sum += 1.0;
      }
    }
  }
  return sum / static_cast<double>(iface.springs.size());
}

// ---------------------------------------------------------------------------
// 4b. Contract 2 Minor-4 Diagnostics & Recoverable Elastic Strain Energy (3D)
// ---------------------------------------------------------------------------

struct RebarDiag3D {
  double strain = 0.0;
  double stress = 0.0;
  uint8_t stateCode = 0;  // 0=elastic, 1=yielded, 2=ruptured
};

inline void computeMidFrame3D(
    const Interface3DData& iface,
    const Versor& qi,
    const Versor& qj,
    double Ri[9],
    double Rj[9],
    double Rmid[9],
    double Qmid[9]) {
  matrixFromVersor(qi, Ri);
  matrixFromVersor(qj, Rj);
  double Rrel[9];
  mat3TMul(Ri, Rj, Rrel);
  double thetaRel[3];
  logSO3(Rrel, thetaRel);
  const double halfRel[3] = {0.5 * thetaRel[0], 0.5 * thetaRel[1], 0.5 * thetaRel[2]};
  double Rhalf[9];
  expSO3(halfRel, Rhalf);
  mat3Mul(Ri, Rhalf, Rmid);
  mat3Mul(Rmid, iface.R0, Qmid);
}

// Maximum non-negative normal opening across all 3D matrix springs (m).
inline double computeInterfaceCrackWidth3D(
    const Interface3DData& iface,
    const double ui[3],
    const Versor& qi,
    const double uj[3],
    const Versor& qj) {
  if (iface.springs.empty()) return 0.0;
  double Ri[9], Rj[9], Rmid[9], Qmid[9];
  computeMidFrame3D(iface, qi, qj, Ri, Rj, Rmid, Qmid);
  const double du[3] = {uj[0] - ui[0], uj[1] - ui[1], uj[2] - ui[2]};

  double wMax = 0.0;
  for (size_t s = 0; s < iface.springs.size(); ++s) {
    const Spring3D& sp = iface.springs[s];
    double r1[3], r2[3];
    mat3Vec(Ri, sp.r1_0, r1);
    mat3Vec(Rj, sp.r2_0, r2);
    const double dp[3] = {
        du[0] + (r2[0] - sp.r2_0[0]) - (r1[0] - sp.r1_0[0]),
        du[1] + (r2[1] - sp.r2_0[1]) - (r1[1] - sp.r1_0[1]),
        du[2] + (r2[2] - sp.r2_0[2]) - (r1[2] - sp.r1_0[2])};
    double dLoc[3];
    mat3TVec(Qmid, dp, dLoc);
    if (dLoc[0] > wMax) wMax = dLoc[0];
  }
  return wMax;
}

// Section resultant [N, V1, V2, T, M1, M2] in the deformed geodesic mid-plane
// frame Qmid = [n, t1, t2], directed bi -> bj with N > 0 tension and moments
// about the deformed face midpoint.
inline void computeInterfaceResultantForce3D(
    const Interface3DData& iface,
    const double /*ui*/[3],
    const Versor& qi,
    const double /*uj*/[3],
    const Versor& qj,
    double fMid[6]) {
  for (int k = 0; k < 6; ++k) fMid[k] = 0.0;
  if (iface.springs.empty() && iface.rebars.empty()) return;

  double Ri[9], Rj[9], Rmid[9], Qmid[9];
  computeMidFrame3D(iface, qi, qj, Ri, Rj, Rmid, Qmid);

  double r1Mean[3] = {0.0, 0.0, 0.0};
  double r2Mean[3] = {0.0, 0.0, 0.0};
  if (!iface.springs.empty()) {
    for (size_t s = 0; s < iface.springs.size(); ++s) {
      double r1[3], r2[3];
      mat3Vec(Ri, iface.springs[s].r1_0, r1);
      mat3Vec(Rj, iface.springs[s].r2_0, r2);
      for (int c = 0; c < 3; ++c) {
        r1Mean[c] += r1[c];
        r2Mean[c] += r2[c];
      }
    }
    const double invN = 1.0 / static_cast<double>(iface.springs.size());
    for (int c = 0; c < 3; ++c) {
      r1Mean[c] *= invN;
      r2Mean[c] *= invN;
    }
  }

  double fGlobSum[3] = {0.0, 0.0, 0.0};
  double mGlobSum[3] = {0.0, 0.0, 0.0};

  for (size_t s = 0; s < iface.springs.size(); ++s) {
    const Spring3D& sp = iface.springs[s];
    const double fLoc[3] = {
        sp.state.sig_c * sp.area,
        sp.state.tau1_c * sp.area,
        sp.state.tau2_c * sp.area};
    if (fLoc[0] == 0.0 && fLoc[1] == 0.0 && fLoc[2] == 0.0) continue;

    double fg[3];
    mat3Vec(Qmid, fLoc, fg);
    double r1[3], r2[3];
    mat3Vec(Ri, sp.r1_0, r1);
    mat3Vec(Rj, sp.r2_0, r2);
    const double arm[3] = {
        0.5 * ((r1[0] - r1Mean[0]) + (r2[0] - r2Mean[0])),
        0.5 * ((r1[1] - r1Mean[1]) + (r2[1] - r2Mean[1])),
        0.5 * ((r1[2] - r1Mean[2]) + (r2[2] - r2Mean[2]))};
    double mg[3];
    cross3(arm, fg, mg);
    for (int c = 0; c < 3; ++c) {
      fGlobSum[c] += fg[c];
      mGlobSum[c] += mg[c];
    }
  }

  if (!iface.separated) {
    for (size_t r = 0; r < iface.rebars.size(); ++r) {
      const RebarSpring3D& rb = iface.rebars[r];
      if (rb.state.cut && rb.state.soften_rem <= 1.0e-9) continue;
      const double fLoc[3] = {
          rb.state.sig_c * rb.area,
          rb.state.tau1_c * rb.area,
          rb.state.tau2_c * rb.area};
      if (fLoc[0] == 0.0 && fLoc[1] == 0.0 && fLoc[2] == 0.0) continue;

      double Qbar[9];
      mat3Mul(Rmid, rb.R_bar0, Qbar);
      double fg[3];
      mat3Vec(Qbar, fLoc, fg);
      double r1[3], r2[3];
      mat3Vec(Ri, rb.r1_0, r1);
      mat3Vec(Rj, rb.r2_0, r2);
      const double arm[3] = {
          0.5 * ((r1[0] - r1Mean[0]) + (r2[0] - r2Mean[0])),
          0.5 * ((r1[1] - r1Mean[1]) + (r2[1] - r2Mean[1])),
          0.5 * ((r1[2] - r1Mean[2]) + (r2[2] - r2Mean[2]))};
      double mg[3];
      cross3(arm, fg, mg);
      for (int c = 0; c < 3; ++c) {
        fGlobSum[c] += fg[c];
        mGlobSum[c] += mg[c];
      }
    }
  }

  mat3TVec(Qmid, fGlobSum, &fMid[0]);
  mat3TVec(Qmid, mGlobSum, &fMid[3]);
}

// Categorical 3D interface state code (priority 4 > 3 > 2 > 1 > 0; (code==4) == separated).
inline uint8_t computeInterfaceStateCode3D(const Interface3DData& iface) {
  if (iface.separated) return 4;
  if (iface.mat.kind == MAT3D_ELASTIC) return 0;

  uint8_t code = 0;
  const double epsCr = (iface.mat.E > 0.0) ? (iface.mat.ft / iface.mat.E) : 0.0;
  for (size_t s = 0; s < iface.springs.size(); ++s) {
    const Spring3DState& st = iface.springs[s].state;
    if (iface.mat.kind == MAT3D_CONCRETE &&
        (st.eps_cut_c > 0.0 ||
         (iface.mat.eps_cu > 0.0 && st.eps_max_c >= iface.mat.eps_cu))) {
      return 3;
    }
    if (st.cracked) {
      bool shearSlip = false;
      if (iface.mat.kind == MAT3D_CONCRETE) {
        if (st.sig_c < 0.0) {
          const double tauRes = iface.mat.res_shear_factor * iface.mat.tau0
              + iface.mat.mu * (-st.sig_c);
          const double tauMag = std::hypot(st.tau1_c, st.tau2_c);
          const double tol = 1.0e-5 * std::max(1.0, tauRes);
          if (tauRes > 0.0 && tauMag >= tauRes - tol) {
            shearSlip = true;
          }
        }
        if (epsCr > 0.0 && st.eps_max_t < epsCr * (1.0 - 1.0e-9)) {
          shearSlip = true;
        }
      }
      if (shearSlip) {
        if (code < 2) code = 2;
      } else {
        if (code < 1) code = 1;
      }
    } else if (st.cut) {
      if (code < 1) code = 1;
    }
  }
  return code;
}

// Per-rebar axial strain, committed axial stress, and state code (0..2) in 3D.
inline void computeRebarStates3D(
    const Interface3DData& iface,
    const double ui[3],
    const Versor& qi,
    const double uj[3],
    const Versor& qj,
    std::vector<RebarDiag3D>& out) {
  out.resize(iface.rebars.size());
  if (iface.rebars.empty()) return;

  double Ri[9], Rj[9], Rmid[9], Qmid[9];
  computeMidFrame3D(iface, qi, qj, Ri, Rj, Rmid, Qmid);
  const double du[3] = {uj[0] - ui[0], uj[1] - ui[1], uj[2] - ui[2]};

  for (size_t r = 0; r < iface.rebars.size(); ++r) {
    const RebarSpring3D& rb = iface.rebars[r];
    double Qbar[9];
    mat3Mul(Rmid, rb.R_bar0, Qbar);
    double r1[3], r2[3];
    mat3Vec(Ri, rb.r1_0, r1);
    mat3Vec(Rj, rb.r2_0, r2);
    const double dp[3] = {
        du[0] + (r2[0] - rb.r2_0[0]) - (r1[0] - rb.r1_0[0]),
        du[1] + (r2[1] - rb.r2_0[1]) - (r1[1] - rb.r1_0[1]),
        du[2] + (r2[2] - rb.r2_0[2]) - (r1[2] - rb.r1_0[2])};
    double dLoc[3];
    mat3TVec(Qbar, dp, dLoc);

    RebarDiag3D d;
    d.strain = (rb.length > 0.0) ? (dLoc[0] / rb.length) : 0.0;
    d.stress = rb.state.sig_c;
    if (iface.separated || rb.state.cut) {
      d.stateCode = 2;
    } else if (std::fabs(rb.state.eps_p) > 0.0 ||
               (rb.mat.fy > 0.0 && std::fabs(rb.state.sig_c) >= rb.mat.fy * (1.0 - 1.0e-9))) {
      d.stateCode = 1;
    } else {
      d.stateCode = 0;
    }
    out[r] = d;
  }
}

// Instantaneous recoverable elastic strain energy stored in active (uncut) 3D springs.
inline double interfaceElasticEnergy3D(const Interface3DData& iface) {
  if (iface.separated) return 0.0;
  double U = 0.0;
  const double invE = (iface.mat.E > 0.0) ? (1.0 / iface.mat.E) : 0.0;
  const double invG = (iface.mat.G > 0.0) ? (1.0 / iface.mat.G) : 0.0;
  for (size_t s = 0; s < iface.springs.size(); ++s) {
    const Spring3D& sp = iface.springs[s];
    if (sp.state.cut) continue;
    const double vol = sp.area * sp.length;
    U += 0.5 * vol * (sp.state.sig_c * sp.state.sig_c * invE
                    + (sp.state.tau1_c * sp.state.tau1_c + sp.state.tau2_c * sp.state.tau2_c) * invG);
  }
  for (size_t r = 0; r < iface.rebars.size(); ++r) {
    const RebarSpring3D& rb = iface.rebars[r];
    if (rb.state.cut && rb.state.soften_rem <= 1.0e-9) continue;
    const double vol = rb.area * rb.length;
    const double invEs = (rb.mat.Es > 0.0) ? (1.0 / rb.mat.Es) : 0.0;
    const double invGs = (rb.mat.Gs > 0.0) ? (1.0 / rb.mat.Gs) : 0.0;
    U += 0.5 * vol * (rb.state.sig_c * rb.state.sig_c * invEs
                    + (rb.state.tau1_c * rb.state.tau1_c + rb.state.tau2_c * rb.state.tau2_c) * invGs);
  }
  return U;
}

// ---------------------------------------------------------------------------
// 5. Symplectic 5-Stage McLachlan/Reich Lie-Verlet Integrator on T*SO(3)
// ---------------------------------------------------------------------------

inline void eulerAxisDrift(
    Versor& q, double Pi[3], const double J0[3], int axis, double tau) {
  const double alpha = tau * Pi[axis] / J0[axis];
  const double c = std::cos(alpha);
  const double s = std::sin(alpha);
  const double ch = std::cos(0.5 * alpha);
  const double sh = std::sin(0.5 * alpha);

  Versor dq{ch, 0.0, 0.0, 0.0};
  if (axis == 0) {
    dq.x = sh;
  } else if (axis == 1) {
    dq.y = sh;
  } else {
    dq.z = sh;
  }
  q = versorMul(q, dq);

  double pNew[3] = {Pi[0], Pi[1], Pi[2]};
  if (axis == 0) {
    pNew[1] =  c * Pi[1] + s * Pi[2];
    pNew[2] = -s * Pi[1] + c * Pi[2];
  } else if (axis == 1) {
    pNew[0] =  c * Pi[0] - s * Pi[2];
    pNew[2] =  s * Pi[0] + c * Pi[2];
  } else {
    pNew[0] =  c * Pi[0] + s * Pi[1];
    pNew[1] = -s * Pi[0] + c * Pi[1];
  }
  Pi[0] = pNew[0];
  Pi[1] = pNew[1];
  Pi[2] = pNew[2];
}

// Half-kick + 5-stage symplectic Euler-Poinsot drift + second half-kick for
// a single 3D rigid body with principal body inertia J0[3] = {J1, J2, J3}.
// For force-free tumbling pass F0=M0=F1=M1=nullptr.
inline void stepRigidBodyLieVerlet3D(
    double u[3],
    Versor& q,
    double v[3],
    double omegaBody[3],
    double mass,
    const double J0[3],
    double dt,
    const double F0[3] = nullptr,
    const double M0[3] = nullptr,
    const double F1[3] = nullptr,
    const double M1[3] = nullptr) {
  const double f0x = F0 ? F0[0] : 0.0, f0y = F0 ? F0[1] : 0.0, f0z = F0 ? F0[2] : 0.0;
  const double m0[3] = {M0 ? M0[0] : 0.0, M0 ? M0[1] : 0.0, M0 ? M0[2] : 0.0};

  // First half-kick
  const double invM = 1.0 / mass;
  const double vHalf[3] = {
      v[0] + 0.5 * dt * f0x * invM,
      v[1] + 0.5 * dt * f0y * invM,
      v[2] + 0.5 * dt * f0z * invM};

  double R0[9];
  matrixFromVersor(q, R0);
  const double Pi0[3] = {
      J0[0] * omegaBody[0], J0[1] * omegaBody[1], J0[2] * omegaBody[2]};
  double Lhalf[3];
  mat3Vec(R0, Pi0, Lhalf);
  Lhalf[0] += 0.5 * dt * m0[0];
  Lhalf[1] += 0.5 * dt * m0[1];
  Lhalf[2] += 0.5 * dt * m0[2];

  double Pi[3];
  mat3TVec(R0, Lhalf, Pi);

  // Full drift: translation + 5-stage Strang splitting on T*SO(3)
  u[0] += dt * vHalf[0];
  u[1] += dt * vHalf[1];
  u[2] += dt * vHalf[2];

  eulerAxisDrift(q, Pi, J0, 0, 0.5 * dt);
  eulerAxisDrift(q, Pi, J0, 1, 0.5 * dt);
  eulerAxisDrift(q, Pi, J0, 2, dt);
  eulerAxisDrift(q, Pi, J0, 1, 0.5 * dt);
  eulerAxisDrift(q, Pi, J0, 0, 0.5 * dt);
  q = versorNormalize(q);

  // Second half-kick
  const double f1x = F1 ? F1[0] : 0.0, f1y = F1 ? F1[1] : 0.0, f1z = F1 ? F1[2] : 0.0;
  const double m1[3] = {M1 ? M1[0] : 0.0, M1 ? M1[1] : 0.0, M1 ? M1[2] : 0.0};

  v[0] = vHalf[0] + 0.5 * dt * f1x * invM;
  v[1] = vHalf[1] + 0.5 * dt * f1y * invM;
  v[2] = vHalf[2] + 0.5 * dt * f1z * invM;

  double R1[9];
  matrixFromVersor(q, R1);
  double L1[3];
  mat3Vec(R1, Pi, L1);
  L1[0] += 0.5 * dt * m1[0];
  L1[1] += 0.5 * dt * m1[1];
  L1[2] += 0.5 * dt * m1[2];

  double Pi1[3];
  mat3TVec(R1, L1, Pi1);
  omegaBody[0] = Pi1[0] / J0[0];
  omegaBody[1] = Pi1[1] / J0[1];
  omegaBody[2] = Pi1[2] / J0[2];
}

}  // namespace LadrunoAEMKernel3D

#endif  // LadrunoAEMKernel3D_h
