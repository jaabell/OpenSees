// Standalone C++17 verification harness for SRC/element/ladrunoAEM/LadrunoAEMKernel3D.h.
// Verifies 3D SE(3) objectivity, angular momentum balance, i<->j swap symmetry,
// exact 12x12 K_M+K_G tangent against SE(3) central FD (both elastic and active
// G_f softening + 3D shear), 12,000-step Dzhanibekov symplectic Lie-Verlet
// tumbling, and Ibrahimbegovic §8.4 G_f mesh objectivity + snap-back guard.

#include "../SRC/element/ladrunoAEM/LadrunoAEMKernel3D.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

using namespace LadrunoAEMKernel3D;

static double maxAbs12(const double a[12]) {
  double m = 0.0;
  for (int i = 0; i < 12; ++i) {
    m = std::max(m, std::fabs(a[i]));
  }
  return m;
}

static double frobNorm144(const double A[144]) {
  double s = 0.0;
  for (int i = 0; i < 144; ++i) {
    s += A[i] * A[i];
  }
  return std::sqrt(s);
}

static double relFdTangentError(
    Interface3DData& iface,
    const double ui[3],
    const Versor& qi,
    const double uj[3],
    const Versor& qj,
    double* skewRatioOut = nullptr) {
  double f0[12];
  double K[144];
  Interface3DData copy0 = iface;
  interfaceResidualAndTangent3D(copy0, ui, qi, uj, qj, f0, K, true, false, true);

  const double eps = 1.0e-7;
  double Kfd[144];
  for (int col = 0; col < 12; ++col) {
    double uiP[3] = {ui[0], ui[1], ui[2]};
    double ujP[3] = {uj[0], uj[1], uj[2]};
    double uiM[3] = {ui[0], ui[1], ui[2]};
    double ujM[3] = {uj[0], uj[1], uj[2]};
    Versor qiP = qi, qjP = qj, qiM = qi, qjM = qj;

    if (col < 3) {
      uiP[col] += eps;
      uiM[col] -= eps;
    } else if (col < 6) {
      double dP[3] = {0.0, 0.0, 0.0};
      double dM[3] = {0.0, 0.0, 0.0};
      dP[col - 3] = eps;
      dM[col - 3] = -eps;
      qiP = versorNormalize(versorMul(versorFromVec(dP), qi));
      qiM = versorNormalize(versorMul(versorFromVec(dM), qi));
    } else if (col < 9) {
      ujP[col - 6] += eps;
      ujM[col - 6] -= eps;
    } else {
      double dP[3] = {0.0, 0.0, 0.0};
      double dM[3] = {0.0, 0.0, 0.0};
      dP[col - 9] = eps;
      dM[col - 9] = -eps;
      qjP = versorNormalize(versorMul(versorFromVec(dP), qj));
      qjM = versorNormalize(versorMul(versorFromVec(dM), qj));
    }

    double fP[12], fM[12], kTmp[144];
    Interface3DData copyP = iface;
    Interface3DData copyM = iface;
    interfaceResidualAndTangent3D(copyP, uiP, qiP, ujP, qjP, fP, kTmp, false, false, true);
    interfaceResidualAndTangent3D(copyM, uiM, qiM, ujM, qjM, fM, kTmp, false, false, true);
    for (int r = 0; r < 12; ++r) {
      Kfd[r * 12 + col] = (fP[r] - fM[r]) / (2.0 * eps);
    }
  }

  double diff[144];
  double skew[144];
  for (int r = 0; r < 12; ++r) {
    for (int c = 0; c < 12; ++c) {
      diff[r * 12 + c] = K[r * 12 + c] - Kfd[r * 12 + c];
      skew[r * 12 + c] = 0.5 * (K[r * 12 + c] - K[c * 12 + r]);
    }
  }
  const double kNorm = std::max(frobNorm144(K), 1.0e-30);
  if (skewRatioOut != nullptr) {
    *skewRatioOut = frobNorm144(skew) / kNorm;
  }
  return frobNorm144(diff) / kNorm;
}

int main() {
  int failed = 0;

  // Build standard 3D rectangular interface between blocks centered at (0,0,0) and (0.5,0,0).
  const double ci[3] = {0.0, 0.0, 0.0};
  const double cj[3] = {0.5, 0.0, 0.0};
  const double fc[3] = {0.25, 0.0, 0.0};
  const double n0[3] = {1.0, 0.0, 0.0};
  const double t1[3] = {0.0, 1.0, 0.0};

  MatrixMat3D matEl;
  matEl.kind = MAT3D_ELASTIC;
  matEl.E = 30.0e9;
  matEl.G = 12.0e9;

  Interface3DData iface = makeRectFaceInterface3D(
      ci, cj, fc, n0, t1, 0.30, 0.20, 3, 3, matEl);

  // --- Test 1: 137-deg 3D rigid-body objectivity ---
  {
    const double axis[3] = {1.0, -2.0, 3.0};
    const double aNorm = norm3(axis);
    const double angle = 137.0 * 3.14159265358979323846 / 180.0;
    const double rotVec[3] = {
        angle * axis[0] / aNorm,
        angle * axis[1] / aNorm,
        angle * axis[2] / aNorm};
    const Versor qRig = versorFromVec(rotVec);
    double Rrig[9];
    matrixFromVersor(qRig, Rrig);
    const double trans[3] = {3.7, -2.1, 5.4};
    double Rci[3], Rcj[3];
    mat3Vec(Rrig, ci, Rci);
    mat3Vec(Rrig, cj, Rcj);
    const double ui[3] = {trans[0] + Rci[0] - ci[0], trans[1] + Rci[1] - ci[1], trans[2] + Rci[2] - ci[2]};
    const double uj[3] = {trans[0] + Rcj[0] - cj[0], trans[1] + Rcj[1] - cj[1], trans[2] + Rcj[2] - cj[2]};

    double f[12], K[144];
    interfaceResidualAndTangent3D(iface, ui, qRig, uj, qRig, f, K);
    const double charForce = matEl.E * 0.30 * 0.20;
    const double relErr = maxAbs12(f) / charForce;
    std::printf(
        "[Test 1] 137-deg rigid-body invariance: max|f|/(E*A) = %.3e (max|f| = %.3e N)\n",
        relErr, maxAbs12(f));
    if (!(relErr < 1.0e-14)) {
      ++failed;
    }
  }

  // --- Test 2: Spatial force & angular momentum balance + i<->j swap + FD tangent ---
  {
    const double ui[3] = {0.012, -0.025, 0.008};
    const double uj[3] = {0.031, 0.017, -0.019};
    const double thI[3] = {0.25, -0.35, 0.18};
    const double thJ[3] = {-0.22, 0.41, 0.33};
    const Versor qi = versorFromVec(thI);
    const Versor qj = versorFromVec(thJ);

    double f[12], K[144];
    interfaceResidualAndTangent3D(iface, ui, qi, uj, qj, f, K);

    const double xi[3] = {ci[0] + ui[0], ci[1] + ui[1], ci[2] + ui[2]};
    const double xj[3] = {cj[0] + uj[0], cj[1] + uj[1], cj[2] + uj[2]};
    const double fSum[3] = {f[0] + f[6], f[1] + f[7], f[2] + f[8]};
    double xifi[3], xjfj[3];
    cross3(xi, &f[0], xifi);
    cross3(xj, &f[6], xjfj);
    const double mSum[3] = {
        f[3] + f[9] + xifi[0] + xjfj[0],
        f[4] + f[10] + xifi[1] + xjfj[1],
        f[5] + f[11] + xifi[2] + xjfj[2]};
    const double fScale = std::max(norm3(&f[0]), 1.0);
    const double mScale = std::max(norm3(&f[3]), 1.0);
    const double fBal = norm3(fSum) / fScale;
    const double mBal = norm3(mSum) / mScale;

    // i<->j swap symmetry: flip n0 -> -n0, t1 -> t1 (so t2 -> -t2)
    const double nFlip[3] = {-n0[0], -n0[1], -n0[2]};
    Interface3DData ifaceSwap = makeRectFaceInterface3D(
        cj, ci, fc, nFlip, t1, 0.30, 0.20, 3, 3, matEl);
    double fSwap[12], Kswap[144];
    interfaceResidualAndTangent3D(ifaceSwap, uj, qj, ui, qi, fSwap, Kswap);
    double swapErr = 0.0;
    for (int k = 0; k < 6; ++k) {
      swapErr = std::max(swapErr, std::fabs(f[k] - fSwap[k + 6]) / fScale);
      swapErr = std::max(swapErr, std::fabs(f[k + 6] - fSwap[k]) / fScale);
    }

    double skew = 0.0;
    const double fdErr = relFdTangentError(iface, ui, qi, uj, qj, &skew);

    std::printf(
        "[Test 2] Balance: force=%.3e moment=%.3e | Swap=%.3e | 12x12 FD err=%.3e (skew=%.3f)\n",
        fBal, mBal, swapErr, fdErr, skew);
    if (!(fBal < 1.0e-14 && mBal < 1.0e-13 && swapErr < 1.0e-13 && fdErr < 1.0e-8)) {
      ++failed;
    }

    // Also verify dLogSO3 and midSpinCoeffs remain strictly finite right at theta = pi.
    const double wPi[3] = {3.14159265358979323846, 0.0, 0.0};
    double dLogPi[9];
    dLogSO3(wPi, true, dLogPi);
    double gPi = 0.0, bPi = 0.0;
    midSpinCoeffs(dot3(wPi, wPi), gPi, bPi);
    bool piFinite = std::isfinite(gPi) && std::isfinite(bPi);
    for (int i = 0; i < 9; ++i) {
      piFinite = piFinite && std::isfinite(dLogPi[i]);
    }
    if (!piFinite) {
      std::printf("[Test 2b] FAILED: non-finite SO(3) differential at theta = pi\n");
      ++failed;
    }
  }

  // --- Test 3: Active G_f tensile softening + 3D shear exact 12x12 FD tangent ---
  {
    MatrixMat3D matGf;
    matGf.kind = MAT3D_GF_TENSILE;
    matGf.E = 30.0e9;
    matGf.G = 12.0e9;
    matGf.ft = 3.0e6;
    matGf.Gf = 120.0;

    const double ciG[3] = {0.0, 0.0, 0.0};
    const double cjG[3] = {0.10, 0.0, 0.0};
    const double fcG[3] = {0.05, 0.0, 0.0};
    Interface3DData ifaceGf = makeRectFaceInterface3D(
        ciG, cjG, fcG, n0, t1, 0.10, 0.10, 2, 2, matGf);

    // Pull well past cracking (dn_cr = 3e6*0.1/30e9 = 1e-5 m) + 3D shear + rotation
    const double ui[3] = {0.0, 0.0, 0.0};
    const double uj[3] = {3.5e-5, 2.0e-5, -1.5e-5};
    const double thI[3] = {0.02, -0.01, 0.015};
    const double thJ[3] = {-0.015, 0.025, -0.01};
    const Versor qi = versorFromVec(thI);
    const Versor qj = versorFromVec(thJ);

    double skewGf = 0.0;
    const double fdErrGf = relFdTangentError(ifaceGf, ui, qi, uj, qj, &skewGf);
    std::printf(
        "[Test 3] Active G_f softening + 3D shear 12x12 FD err=%.3e (skew=%.3f)\n",
        fdErrGf, skewGf);
    if (!(fdErrGf < 1.0e-8)) {
      ++failed;
    }
  }

  // --- Test 4: Dzhanibekov 12,000-step symplectic Lie-Verlet on T*SO(3) ---
  {
    const double mass = 1.0;
    const double J0[3] = {1.0, 3.0, 5.0};
    double u[3] = {0.0, 0.0, 0.0};
    double v[3] = {0.0, 0.0, 0.0};
    Versor q = versorIdentity();
    double omega[3] = {0.05, 5.0, 0.02};

    double R0[9];
    matrixFromVersor(q, R0);
    const double Pi0[3] = {J0[0] * omega[0], J0[1] * omega[1], J0[2] * omega[2]};
    double L0[3];
    mat3Vec(R0, Pi0, L0);
    const double L0Norm = norm3(L0);
    const double T0 = 0.5 * (J0[0] * omega[0] * omega[0] +
                             J0[1] * omega[1] * omega[1] +
                             J0[2] * omega[2] * omega[2]);

    const double dt = 0.002;
    const int nSteps = 12000;
    double maxDL = 0.0;
    double maxDT = 0.0;
    double maxOrtho = 0.0;
    int flips = 0;
    double prevSign = (omega[1] >= 0.0) ? 1.0 : -1.0;

    for (int step = 0; step < nSteps; ++step) {
      stepRigidBodyLieVerlet3D(u, q, v, omega, mass, J0, dt);
      double R[9];
      matrixFromVersor(q, R);
      const double Pi[3] = {J0[0] * omega[0], J0[1] * omega[1], J0[2] * omega[2]};
      double L[3];
      mat3Vec(R, Pi, L);
      const double dL[3] = {L[0] - L0[0], L[1] - L0[1], L[2] - L0[2]};
      maxDL = std::max(maxDL, norm3(dL) / L0Norm);

      const double T = 0.5 * (J0[0] * omega[0] * omega[0] +
                              J0[1] * omega[1] * omega[1] +
                              J0[2] * omega[2] * omega[2]);
      maxDT = std::max(maxDT, std::fabs(T - T0) / T0);

      double RtR[9];
      mat3TMul(R, R, RtR);
      for (int i = 0; i < 9; ++i) {
        const double target = (i % 4 == 0) ? 1.0 : 0.0;
        maxOrtho = std::max(maxOrtho, std::fabs(RtR[i] - target));
      }

      const double curSign = (omega[1] >= 0.0) ? 1.0 : -1.0;
      if (curSign != prevSign) {
        ++flips;
        prevSign = curSign;
      }
    }

    std::printf(
        "[Test 4] Dzhanibekov (12k steps): flips=%d, max dL/L0=%.3e, max dT/T0=%.3e, SO(3)=%.3e\n",
        flips, maxDL, maxDT, maxOrtho);
    if (!(flips >= 4 && maxDL < 1.0e-11 && maxDT < 1.0e-5 && maxOrtho < 1.0e-14)) {
      ++failed;
    }
  }

  // --- Test 5: Ibrahimbegovic §8.4 G_f mesh objectivity + snap-back guard ---
  {
    MatrixMat3D matGf;
    matGf.kind = MAT3D_GF_TENSILE;
    matGf.E = 30.0e9;
    matGf.G = 12.0e9;
    matGf.ft = 3.0e6;
    matGf.Gf = 120.0;

    auto integrateGf = [&](double Lb) {
      const double ciL[3] = {0.0, 0.0, 0.0};
      const double cjL[3] = {Lb, 0.0, 0.0};
      const double fcL[3] = {0.5 * Lb, 0.0, 0.0};
      Interface3DData ifL = makeRectFaceInterface3D(
          ciL, cjL, fcL, n0, t1, 0.10, 0.10, 2, 2, matGf);
      const double areaTot = 0.01;
      const double uMax = 6.0e-4;
      const int nPts = 4000;
      const double duStep = uMax / static_cast<double>(nPts);
      double work = 0.0;
      double prevFn = 0.0;
      const double ui[3] = {0.0, 0.0, 0.0};
      const Versor qId = versorIdentity();
      for (int k = 1; k <= nPts; ++k) {
        const double uj[3] = {k * duStep, 0.0, 0.0};
        double f[12], K[144];
        interfaceResidualAndTangent3D(ifL, ui, qId, uj, qId, f, K);
        commitInterface3D(ifL);
        const double fn = f[6];
        work += 0.5 * (prevFn + fn) * duStep;
        prevFn = fn;
      }
      return work / areaTot;
    };

    const double gfCoarse = integrateGf(0.10);
    const double gfFine = integrateGf(0.03);
    double lMax = 0.0;
    const bool okCoarse = checkSnapBackGuard(0.10, matGf.E, matGf.ft, matGf.Gf, &lMax);
    const bool okSnap = checkSnapBackGuard(1.00, matGf.E, matGf.ft, matGf.Gf, &lMax);
    const double errC = std::fabs(gfCoarse - 120.0) / 120.0;
    const double errF = std::fabs(gfFine - 120.0) / 120.0;

    std::printf(
        "[Test 5] G_f objectivity: coarse=%.2f (%.3f%%) fine=%.2f (%.3f%%) | snapGuard(0.10)=%d snapGuard(1.00)=%d (Lmax=%.2f)\n",
        gfCoarse, 100.0 * errC, gfFine, 100.0 * errF, okCoarse ? 1 : 0, okSnap ? 1 : 0, lMax);
    if (!(errC < 5.0e-4 && errF < 5.0e-4 && okCoarse && !okSnap)) {
      ++failed;
    }
  }

  if (failed != 0) {
    std::printf("FAILED: %d test(s)\n", failed);
    return 1;
  }
  std::printf("ALL 5 C++ 3D SE(3) KERNEL PARITY TESTS PASSED!\n");
  return 0;
}
