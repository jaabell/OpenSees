// Standalone C++17 verification harness for SRC/element/ladrunoAEM/LadrunoAEMKernel3D.h.
// Verifies 3D SE(3) objectivity, angular momentum balance, i<->j swap symmetry,
// exact 12x12 K_M+K_G tangent against SE(3) central FD (both elastic and active
// G_f softening + 3D shear), 12,000-step Dzhanibekov symplectic Lie-Verlet
// tumbling, and Ibrahimbegovic §8.4 G_f mesh objectivity + snap-back guard.

#include "../SRC/element/ladrunoAEM/LadrunoAEMKernel3D.h"
#include "../SRC/domain/aem/LadrunoAEMContact3DKernel.h"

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
    double* skewRatioOut = nullptr,
    double eps = 1.0e-7) {
  double f0[12];
  double K[144];
  Interface3DData copy0 = iface;
  interfaceResidualAndTangent3D(copy0, ui, qi, uj, qj, f0, K, true, false, true);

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

  // --- Test 3: Active G_f tensile softening + mixed envelope/unloading + 3D shear FD tangent ---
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

    // dn_cr = 1.0e-5 m, w_c = 120/3e6 - 0.5*1e-5 = 3.5e-5 m.
    // Pre-crack uniformly to w = 1.5e-5 m (exp(-w/w_c) ~= 0.65) and commit, then
    // apply a small rotation + shear so 2 springs advance further onto the active
    // softening envelope (exp(-w/w_c) in ~0.35..0.55) while 2 springs unload!
    const double ui0[3] = {0.0, 0.0, 0.0};
    const double ujPre[3] = {2.5e-5, 0.0, 0.0};
    const Versor qId = versorIdentity();
    double fPre[12], kPre[144];
    interfaceResidualAndTangent3D(ifaceGf, ui0, qId, ujPre, qId, fPre, kPre);
    commitInterface3D(ifaceGf);

    const double ui[3] = {0.0, 0.0, 0.0};
    const double uj[3] = {2.5e-5, 2.0e-5, -1.5e-5};
    const double thI[3] = {0.0, 0.0, 0.0};
    const double thJ[3] = {0.0, 3.0e-4, -2.5e-4};
    const Versor qi = versorFromVec(thI);
    const Versor qj = versorFromVec(thJ);

    // Verify genuinely mixed active softening & unloading regime (exp(-w/w_c) in [0.15, 0.85])
    Interface3DData probeGf = ifaceGf;
    double fProbe[12], kProbe[144];
    interfaceResidualAndTangent3D(probeGf, ui, qi, uj, qj, fProbe, kProbe);
    const double wcRef = matGf.Gf / matGf.ft - 0.5 * (matGf.ft * 0.10 / matGf.E);
    int nActiveSoft = 0;
    int nUnloading = 0;
    for (size_t s = 0; s < probeGf.springs.size(); ++s) {
      const double wPrev = ifaceGf.springs[s].state.w_max;
      const double wNow = probeGf.springs[s].trial.w_max;
      const double decay = std::exp(-wNow / wcRef);
      if (wNow > wPrev + 1.0e-12 && decay > 0.15 && decay < 0.85) {
        ++nActiveSoft;
      } else if (wNow <= wPrev + 1.0e-12) {
        ++nUnloading;
      }
    }

    double skewGf = 0.0;
    const double fdErrGf = relFdTangentError(ifaceGf, ui, qi, uj, qj, &skewGf, 1.0e-9);
    std::printf(
        "[Test 3] Active G_f softening (soft=%d, unload=%d) + 3D shear 12x12 FD err=%.3e (skew=%.3f)\n",
        nActiveSoft, nUnloading, fdErrGf, skewGf);
    if (!(nActiveSoft >= 1 && nUnloading >= 1 && fdErrGf < 1.0e-8 && skewGf > 1.0e-3)) {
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

  // --- Test 6: Full 3D Concrete (compression crushing + 3D Mohr-Coulomb + mixed w_sep + 3D Rebar) ---
  {
    MatrixMat3D matC;
    matC.kind = MAT3D_CONCRETE;
    matC.E = 30.0e9;
    matC.G = 12.0e9;
    matC.ft = 3.0e6;
    matC.Gf = 120.0;
    matC.fc = 30.0e6;
    matC.eps_c0 = 0.002;
    matC.eps_cu = 0.006;
    matC.tau0 = 2.5e6;
    matC.mu = 0.70;
    matC.res_shear_factor = 0.20;
    matC.w_sep = 2.0e-3;

    const double ciC[3] = {0.0, 0.0, 0.0};
    const double cjC[3] = {0.20, 0.0, 0.0};
    const double fcC[3] = {0.10, 0.0, 0.0};
    Interface3DData ifaceC = makeRectFaceInterface3D(
        ciC, cjC, fcC, n0, t1, 0.20, 0.20, 2, 2, matC);

    // 6a: Pre-crack in tension, commit, then compress into crushing softening
    // (ec = 0.0035 in (eps_c0, eps_cu)) with 3D biaxial shear slip + rotation!
    const Versor qId = versorIdentity();
    const double u0[3] = {0.0, 0.0, 0.0};
    const double uCrack[3] = {4.0e-5, 0.0, 0.0};
    double fTmp[12], kTmp[144];
    interfaceResidualAndTangent3D(ifaceC, u0, qId, uCrack, qId, fTmp, kTmp);
    commitInterface3D(ifaceC);

    const double ujComp[3] = {-7.0e-4, 3.0e-4, -2.5e-4};  // ec = 0.0035 (crushing softening) + 3D shear slip
    const double thI[3] = {0.04, -0.02, 0.03};
    const double thJ[3] = {-0.03, 0.03, -0.02};
    const Versor qiC = versorFromVec(thI);
    const Versor qjC = versorFromVec(thJ);
    double skewMC = 0.0;
    const double fdMC = relFdTangentError(ifaceC, u0, qiC, ujComp, qjC, &skewMC);
    std::printf(
        "[Test 6a] 3D Concrete crushing + 3D Mohr-Coulomb slip 12x12 FD err=%.3e (skew=%.3f)\n",
        fdMC, skewMC);
    if (!(fdMC < 1.0e-7 && skewMC > 1.0e-2)) {
      ++failed;
    }

    // 6b: Mixed-mode w_sep separation via pure 3D shear (> w_sep=2 mm), then re-close in compression:
    // closed cut concrete retains Coulomb friction (non-zero shear + exact FD tangent).
    Interface3DData ifaceCut = makeRectFaceInterface3D(
        ciC, cjC, fcC, n0, t1, 0.20, 0.20, 2, 2, matC);
    const double uShearCut[3] = {0.0, 1.8e-3, 1.5e-3};  // hypot = 2.34e-3 > w_sep = 2.0e-3
    interfaceResidualAndTangent3D(ifaceCut, u0, qId, uShearCut, qId, fTmp, kTmp);
    const bool newlySep = commitInterface3D(ifaceCut);

    const double uReclose[3] = {-2.0e-4, 4.0e-4, -3.0e-4};
    double fRe[12], kRe[144];
    interfaceResidualAndTangent3D(ifaceCut, u0, qId, uReclose, qId, fRe, kRe);
    double skewCut = 0.0;
    const double fdCut = relFdTangentError(ifaceCut, u0, qId, uReclose, qId, &skewCut);
    const double vShearRe = std::hypot(fRe[7], fRe[8]);
    const double vCoulombExpected = matC.mu * std::fabs(fRe[6]);
    const double fricErr = std::fabs(vShearRe - vCoulombExpected) / std::max(vCoulombExpected, 1.0);
    std::printf(
        "[Test 6b] Mixed-mode w_sep cut (sep=%d) + closed Coulomb friction err=%.3e | 12x12 FD err=%.3e\n",
        newlySep ? 1 : 0, fricErr, fdCut);
    if (!(newlySep && ifaceCut.separated && fricErr < 1.0e-12 && fdCut < 1.0e-7)) {
      ++failed;
    }

    // 6c: 3D Rebar (yielding + 2D dowel cap + active strain rupture ramp) under large 3D rotation
    MatrixMat3D matZero = matEl;
    matZero.E = 1.0e3;
    matZero.G = 1.0e3;
    Interface3DData ifaceRb = makeRectFaceInterface3D(
        ciC, cjC, fcC, n0, t1, 0.20, 0.20, 1, 1, matZero);
    RebarMat3D rmat;
    rmat.Es = 200.0e9;
    rmat.Gs = 77.0e9;
    rmat.fy = 420.0e6;
    rmat.fu = 550.0e6;
    rmat.hardening = 0.01;
    rmat.eps_u = 0.10;
    rmat.shear_weight = 0.2;
    rmat.softening_factor = 0.10;  // ramp width = 0.01
    const double rbPt1[3] = {0.10, 0.06, 0.06};
    const double rbPt2[3] = {0.10, -0.06, -0.06};
    const double rbAx1[3] = {1.0, 0.15, -0.10};
    const double rbAx2[3] = {1.0, -0.10, 0.12};
    addRebarSpring3D(ifaceRb, ciC, cjC, rbPt1, 2.0e-4, rbAx1, rmat);
    addRebarSpring3D(ifaceRb, ciC, cjC, rbPt2, 2.0e-4, rbAx2, rmat);

    // Yield + enter active rupture ramp (eps ~= 0.103 in (0.10, 0.11)) + 3D dowel shear + rotation
    const double uRb[3] = {0.0206, 0.004, -0.003};
    const double thIRb[3] = {0.15, -0.10, 0.08};
    const double thJRb[3] = {-0.12, 0.14, -0.09};
    const Versor qiRb = versorFromVec(thIRb);
    const Versor qjRb = versorFromVec(thJRb);
    double skewRb = 0.0;
    const double fdRb = relFdTangentError(ifaceRb, u0, qiRb, uRb, qjRb, &skewRb);
    std::printf(
        "[Test 6c] 3D Rebar (yielding + dowel cap + active ramp) 12x12 FD err=%.3e (skew=%.3f)\n",
        fdRb, skewRb);
    if (!(fdRb < 1.0e-7)) {
      ++failed;
    }

    // 6d: Shear-cracking before tensile cracking must preserve tensile continuity (Et <= E, no ft jump)
    {
      Spring3D spSc;
      spSc.area = 0.01;
      spSc.length = 0.10;
      const double epsCr = matC.ft / matC.E;
      const double dTinyT[3] = {0.01 * epsCr * spSc.length, 0.0005 * spSc.length, 0.0};
      double f1[3], d1[9], f2[3], d2[9];
      evalSpring3D(matC, spSc, dTinyT, f1, d1, true);
      spSc.state = spSc.trial;  // commit shear-cracked state with eps_max_t = 0.01*epsCr
      const double dReload[3] = {0.01 * epsCr * spSc.length, 0.0, 0.0};
      evalSpring3D(matC, spSc, dReload, f2, d2, true);
      const double etReload = d2[0] * spSc.length / spSc.area;
      const double sigErr = std::fabs(f2[0] - f1[0]) / std::max(std::fabs(f1[0]), 1.0);

      // Also crack in compression shear (eps_max_t == 0), then pull continuously across eps_cr
      Spring3D spCompSc;
      spCompSc.area = 0.01;
      spCompSc.length = 0.10;
      const double dCompS[3] = {-0.0001 * spCompSc.length, 0.001 * spCompSc.length, 0.0};
      evalSpring3D(matC, spCompSc, dCompS, f1, d1, true);
      spCompSc.state = spCompSc.trial;
      const double dBelow[3] = {0.99 * epsCr * spCompSc.length, 0.0, 0.0};
      const double dAbove[3] = {1.01 * epsCr * spCompSc.length, 0.0, 0.0};
      evalSpring3D(matC, spCompSc, dBelow, f1, d1, true);
      evalSpring3D(matC, spCompSc, dAbove, f2, d2, true);
      const double sigBelow = f1[0] / spCompSc.area;
      const double sigAbove = f2[0] / spCompSc.area;
      const double jumpRel = std::fabs(sigAbove - sigBelow) / matC.ft;
      std::printf(
          "[Test 6d] Shear-cracked tensile continuity: sigErr=%.3e, Et/E=%.3f, eps_cr jump=%.3e\n",
          sigErr, etReload / matC.E, jumpRel);
      if (!(sigErr < 1.0e-12 && etReload <= matC.E * (1.0 + 1.0e-12) && jumpRel < 0.05)) {
        ++failed;
      }
    }

    // 6e: 3D Rebar first-cut step (!rb.state.cut) with eqSig >= fu + elastic 3D shear FD tangent
    {
      Interface3DData ifaceRbFirst = makeRectFaceInterface3D(
          ciC, cjC, fcC, n0, t1, 0.20, 0.20, 1, 1, matZero);
      RebarMat3D rmatFirst = rmat;
      rmatFirst.fy = 400.0e6;
      rmatFirst.fu = 500.0e6;
      rmatFirst.hardening = 0.05;
      rmatFirst.eps_u = 0.12;
      rmatFirst.shear_weight = 0.5;
      addRebarSpring3D(ifaceRbFirst, ciC, cjC, rbPt1, 2.0e-4, rbAx1, rmatFirst);
      const double uFirst[3] = {0.015 * 0.20, 0.002 * 0.20, 0.001 * 0.20};
      double skewFirst = 0.0;
      const double fdFirst = relFdTangentError(ifaceRbFirst, u0, qId, uFirst, qId, &skewFirst, 1.0e-8);
      std::printf(
          "[Test 6e] 3D Rebar first-cut eqSig>=fu + elastic 3D shear 12x12 FD err=%.3e\n",
          fdFirst);
      if (!(fdFirst < 1.0e-7)) {
        ++failed;
      }
    }
  }

  // Test 7: Phase 4c — 3D forces-only fast path & ContactEngine3D (SAT 4-pt manifold,
  //         zero-energy separation handoff, 3D ground rebound r = 1/sqrt(n)).
  {
    using namespace LadrunoAEMContact3DKernel;

    // 7a) Forces-only fast path (kOut == nullptr) matches full path to 1e-14
    const double ciF[3] = {0.0, 0.0, 0.0};
    const double cjF[3] = {0.4, 0.0, 0.0};
    const double fcF[3] = {0.2, 0.0, 0.0};
    const double n0F[3] = {1.0, 0.0, 0.0};
    const double t1F[3] = {0.0, 1.0, 0.0};
    MatrixMat3D mF;
    mF.kind = MAT3D_ELASTIC;
    mF.E = 25.0e9;
    mF.G = 10.4e9;
    Interface3DData ifF = makeRectFaceInterface3D(ciF, cjF, fcF, n0F, t1F, 0.4, 0.4, 3, 3, mF);
    const double uiF[3] = {0.01, -0.02, 0.015};
    const double ujF[3] = {0.03, 0.04, -0.01};
    const double thI[3] = {0.35, -0.45, 0.60};
    const double thJ[3] = {-0.25, 0.70, -0.50};
    const Versor qiF = versorFromVec(thI);
    const Versor qjF = versorFromVec(thJ);
    double fFull[12], kFull[144], fFast[12];
    interfaceResidualAndTangent3D(ifF, uiF, qiF, ujF, qjF, fFull, kFull, true, false, false);
    interfaceResidualAndTangent3D(ifF, uiF, qiF, ujF, qjF, fFast, nullptr, false, false, false);
    double maxDiff = 0.0, maxRef = 0.0;
    for (int i = 0; i < 12; ++i) {
      maxDiff = std::max(maxDiff, std::fabs(fFast[i] - fFull[i]));
      maxRef = std::max(maxRef, std::fabs(fFull[i]));
    }
    const double relFast = maxDiff / std::max(maxRef, 1.0);
    std::printf("[Test 7a] 3D forces-only fast path rel diff = %.3e\n", relFast);
    if (!(relFast < 1.0e-14)) ++failed;

    // 7b) Aligned 3D cube-cube face impact -> 4-pt manifold, exact kn*delta, zero torque
    BlockProxy3D cA = makeBoxBlockProxy3D(0, 0.2, 0.2, 0.2, 0.4, 0.4, 0.4, 2400.0, 20.0e9, 8.3e9, 0.0, 4.0);
    BlockProxy3D cB = makeBoxBlockProxy3D(1, 0.6, 0.2, 0.2, 0.4, 0.4, 0.4, 2400.0, 20.0e9, 8.3e9, 0.0, 4.0);
    std::vector<BlockProxy3D> pair3 = {cA, cB};
    ContactEngine3D ce3;
    ContactParams3D cp3;
    cp3.nf = 1.0e-2;
    cp3.sf = 0.0;
    cp3.hasGround = false;
    cp3.viscRatio = 0.0;
    if (!ce3.configure(pair3, cp3)) ++failed;

    const double pen = 0.005;
    const double uPair[6] = {pen, 0.0, 0.0, 0.0, 0.0, 0.0};
    const Versor qPair[2] = {Versor{}, Versor{}};
    const double vPair[6] = {1.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    const double wPair[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double fCon3[12] = {};
    std::unordered_set<uint64_t> emptyBond;
    const int nMan3 = ce3.computeForces(pair3, uPair, qPair, vPair, wPair, 1.0e-4, emptyBond, fCon3, true);
    const double expFn3 = cA.E_contact * cp3.nf * cA.charLen * pen;
    const double torqueErr = std::max({std::fabs(fCon3[3]), std::fabs(fCon3[4]), std::fabs(fCon3[5])});
    std::printf("[Test 7b] 3D cube-cube SAT: nMan=%d, FxA=%.1f (exp -%.1f), maxM=%.2e\n",
                nMan3, fCon3[0], expFn3, torqueErr);
    if (nMan3 != 4 || std::fabs(fCon3[0] + expFn3) / expFn3 > 1.0e-12 ||
        std::fabs(fCon3[6] - expFn3) / expFn3 > 1.0e-12 || torqueErr > 1.0e-9) {
      ++failed;
    }

    // 7c) Zero-energy bonded->separated handoff in 3D
    ContactEngine3D ceSep3;
    ceSep3.configure(pair3, cp3);
    ceSep3.markPairJustSeparated(packPairKey3D(0, 1));
    double fSep0[12] = {};
    const int nSep0 = ceSep3.computeForces(pair3, uPair, qPair, vPair, wPair, 1.0e-4, emptyBond, fSep0, true);
    const double uPair2[6] = {pen + 0.002, 0.0, 0.0, 0.0, 0.0, 0.0};
    double fSep1[12] = {};
    const int nSep1 = ceSep3.computeForces(pair3, uPair2, qPair, vPair, wPair, 1.0e-4, emptyBond, fSep1, true);
    const double expInc3 = cA.E_contact * cp3.nf * cA.charLen * 0.002;
    std::printf("[Test 7c] 3D separation handoff: n0=%d f0=%.2e, n1=%d Fx1=%.1f (exp -%.1f)\n",
                nSep0, fSep0[0], nSep1, fSep1[0], expInc3);
    if (nSep0 != 0 || std::fabs(fSep0[0]) > 1.0e-12 ||
        nSep1 != 4 || std::fabs(fSep1[0] + expInc3) / expInc3 > 1.0e-12) {
      ++failed;
    }

    // 7d) 3D ground drop & Walton-Braun rebound r = 1/sqrt(n) on Z-up plane z=0
    BlockProxy3D dropB = makeBoxBlockProxy3D(0, 0.0, 0.0, 0.7, 0.4, 0.4, 0.4, 2400.0, 20.0e9, 8.3e9, 0.0, 4.0);
    std::vector<BlockProxy3D> oneB = {dropB};
    ContactEngine3D ceG;
    ContactParams3D cpG;
    cpG.nf = 2.0e-3;
    cpG.sf = 0.0;
    cpG.hasGround = true;
    cpG.groundAxis = 2;
    cpG.groundCoord = 0.0;
    cpG.groundE = 20.0e9;
    cpG.groundMu = 0.0;
    cpG.groundReboundN = 4.0;
    cpG.viscRatio = 0.0;
    ceG.configure(oneB, cpG);

    double uD[3] = {0.0, 0.0, 0.0};
    Versor qD;
    double vD[3] = {0.0, 0.0, 0.0};
    double wD[3] = {0.0, 0.0, 0.0};
    double fPrev[3] = {0.0, 0.0, -9.81 * dropB.mass};
    const double dtG = 5.0e-5;
    const double h0 = 0.5;
    bool hitGround = false;
    double zPeakRebound = 0.0;
    for (int step = 0; step < 20000; ++step) {
      double fCon[6] = {};
      double vHalf[3] = {
          vD[0] + 0.5 * dtG * fPrev[0] / dropB.mass,
          vD[1] + 0.5 * dtG * fPrev[1] / dropB.mass,
          vD[2] + 0.5 * dtG * fPrev[2] / dropB.mass};
      uD[0] += dtG * vHalf[0];
      uD[1] += dtG * vHalf[1];
      uD[2] += dtG * vHalf[2];
      const int nc = ceG.computeForces(oneB, uD, &qD, vHalf, wD, dtG, emptyBond, fCon, true);
      if (nc > 0) hitGround = true;
      double fNew[3] = {fCon[0], fCon[1], fCon[2] - 9.81 * dropB.mass};
      vD[0] = vHalf[0] + 0.5 * dtG * fNew[0] / dropB.mass;
      vD[1] = vHalf[1] + 0.5 * dtG * fNew[1] / dropB.mass;
      vD[2] = vHalf[2] + 0.5 * dtG * fNew[2] / dropB.mass;
      fPrev[0] = fNew[0]; fPrev[1] = fNew[1]; fPrev[2] = fNew[2];
      const double zBot = (dropB.centroid0[2] + uD[2]) - 0.2;
      if (hitGround && nc == 0 && vD[2] < 0.0 && zBot > zPeakRebound) {
        zPeakRebound = zBot;
        break;
      }
      if (hitGround && zBot > zPeakRebound) zPeakRebound = zBot;
    }
    const double rNum = std::sqrt(std::max(zPeakRebound, 0.0) / h0);
    std::printf("[Test 7d] 3D Z-up ground rebound (n=4): h1/h0=%.4f, r_num=%.4f (exp 0.5000)\n",
                zPeakRebound / h0, rNum);
    if (std::fabs(rNum - 0.5) > 0.01) ++failed;
  }

  // ---- Test 8: Round 4 3D contact & barrier regression checks ----
  //   8a) R4-3: 30 deg & 45 deg yawed cubes -> 4-point max-area reduction stays centered (zero torque)
  //   8b) R4-8b: World-space friction continuity across |n_z| = 0.9 (25.8 deg normal tilt)
  //   8c) R4-6: 3D concrete barrier onset (overshoot zero-jump + tension-cut closure at eps=0)
  {
    using namespace LadrunoAEMContact3DKernel;
    const double pi = 3.14159265358979323846;
    // 8a) R5-2 / R4-3: Yawed cube face-on-face contact across 1, 5, 10, 15, 30, 45 deg.
    //     Dual-area full-polygon weighting preserves exact total force kn_face*pen
    //     and exact centered resultant (|Mxy| < 1e-9) at EVERY yaw angle (no 0.05 m offset!).
    const int yawDegs[6] = {1, 5, 10, 15, 30, 45};
    for (int yi = 0; yi < 6; ++yi) {
      BlockProxy3D bBot = makeBoxBlockProxy3D(0, 0.0, 0.0, 0.2, 0.4, 0.4, 0.4, 2400.0, 20.0e9, 8.3e9, 0.0, 1.0);
      BlockProxy3D bTop = makeBoxBlockProxy3D(1, 0.0, 0.0, 0.6, 0.4, 0.4, 0.4, 2400.0, 20.0e9, 8.3e9, 0.0, 1.0);
      std::vector<BlockProxy3D> pair = {bBot, bTop};
      ContactParams3D cp;
      cp.nf = 1.0e-2; cp.sf = 0.0; cp.hasGround = false; cp.viscRatio = 0.0;
      ContactEngine3D ce;
      ce.configure(pair, cp);
      double uPair[6] = {0.0, 0.0, 0.0, 0.0, 0.0, -0.002};
      const double rv[3] = {0.0, 0.0, static_cast<double>(yawDegs[yi]) * pi / 180.0};
      Versor qPair[2] = {versorIdentity(), versorFromVec(rv)};
      double vPair[6] = {}, wPair[6] = {}, fPair[12] = {};
      std::unordered_set<uint64_t> noBond;
      const int nc = ce.computeForces(pair, uPair, qPair, vPair, wPair, 1.0e-4, noBond, fPair, true);
      const double expFz = 20.0e9 * cp.nf * 0.4 * 0.002;
      const double mXY = std::hypot(fPair[9], fPair[10]);
      std::printf("[Test 8a/%ddeg] nMan=%d, Fz=%.1f (exp %.1f), |Mxy|=%.2e\n",
                  yawDegs[yi], nc, fPair[8], expFz, mXY);
      if (nc != 8 || std::fabs(fPair[8] - expFz) / expFz > 1.0e-12 || mXY > 1.0e-9) ++failed;
    }

    // 8b) R4-8b: World-space friction continuity across |n_z| = 0.9 (25.8 deg)
    {
      BlockProxy3D bBot = makeBoxBlockProxy3D(0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.4, 2400.0, 20.0e9, 8.3e9, 0.8, 1.0);
      BlockProxy3D bTop = makeBoxBlockProxy3D(1, 0.0, 0.0, 0.4, 0.4, 0.4, 0.4, 2400.0, 20.0e9, 8.3e9, 0.8, 1.0);
      std::vector<BlockProxy3D> pair = {bBot, bTop};
      ContactParams3D cp;
      cp.nf = 1.0e-2; cp.sf = 2.0e-3; cp.hasGround = false; cp.viscRatio = 0.0;
      ContactEngine3D ce;
      ce.configure(pair, cp);
      std::unordered_set<uint64_t> noBond;
      double prevFtY = 0.0;
      bool ok8b = true;
      for (int s = 0; s <= 10; ++s) {
        // Tilt both blocks together about Y from 24 deg to 28 deg (crosses 25.84 deg where |n_z|=0.9)
        const double tilt = (24.0 + 0.4 * static_cast<double>(s)) * pi / 180.0;
        const double rv[3] = {0.0, tilt, 0.0};
        Versor qt = versorFromVec(rv);
        double Rt[9];
        matrixFromVersor(qt, Rt);
        // Normal is rotated +Z: n = (sin(tilt), 0, cos(tilt))
        // Place top block at 0.398 * n relative to bottom block (2 mm penetration)
        double uPair[6] = {
            0.0, 0.0, 0.0,
            0.398 * Rt[2] - 0.0, 0.398 * Rt[5] - 0.0, 0.398 * Rt[8] - 0.4};
        Versor qPair[2] = {qt, qt};
        // Constant tangential velocity along +Y (orthogonal to tilt plane -> purely tangential!)
        double vPair[6] = {0.0, 0.0, 0.0, 0.0, 0.1, 0.0};
        double wPair[6] = {}, fPair[12] = {};
        ce.computeForces(pair, uPair, qPair, vPair, wPair, 1.0e-4, noBond, fPair, true);
        // Friction opposes +Y motion -> fPair[7] < 0 and must decrease monotonically (no sign flip!)
        if (s > 0 && !(fPair[7] < prevFtY)) {
          ok8b = false;
        }
        prevFtY = fPair[7];
      }
      std::printf("[Test 8b] R4-8b 3D world-space friction across 25.8 deg: final Fy=%.1f N (%s)\n",
                  prevFtY, ok8b ? "OK" : "FAIL");
      if (!ok8b || prevFtY >= -100.0) ++failed;
    }

    // 8c) R4-6: 3D concrete barrier onset (overshoot zero-jump + tension-cut closure at eps=0)
    {
      MatrixMat3D m3;
      m3.kind = MAT3D_CONCRETE;
      m3.E = 25.0e9; m3.G = 10.4e9; m3.ft = 2.5e6; m3.fc = 30.0e6;
      m3.eps_c0 = 0.002; m3.eps_cu = 0.006; m3.tau0 = 3.0e6; m3.mu = 0.7;
      m3.res_shear_factor = 0.25; m3.eps_sep = 0.10; m3.Gf = 120.0; m3.w_sep = 0.0;
      Spring3D sp;
      sp.area = 0.04; sp.length = 0.4;
      double dOver[3] = {-3.2 * m3.eps_cu * sp.length, 0.0, 0.0};
      double fLoc[3], dMat[9];
      evalSpring3D(m3, sp, dOver, fLoc, dMat, false, 0.1);
      bool ok8c = sp.trial.cut && (std::fabs(fLoc[0]) < 1.0e-12);
      sp.state = sp.trial;
      double dDeep[3] = {(-3.2 * m3.eps_cu - 0.001) * sp.length, 0.0, 0.0};
      evalSpring3D(m3, sp, dDeep, fLoc, dMat, false, 0.1);
      const double expF = -0.1 * m3.E * 0.001 * sp.area;
      ok8c = ok8c && (std::fabs(fLoc[0] - expF) / std::fabs(expF) < 1.0e-12);

      // Tension cut after prior compression history -> closure starts at eps = 0
      Spring3D spT;
      spT.area = 0.04; spT.length = 0.4;
      double dComp[3] = {-0.003 * spT.length, 0.0, 0.0};
      evalSpring3D(m3, spT, dComp, fLoc, dMat, false, 0.1);
      spT.state = spT.trial;
      double dPull[3] = {0.12 * spT.length, 0.0, 0.0};
      evalSpring3D(m3, spT, dPull, fLoc, dMat, false, 0.1);
      spT.state = spT.trial;
      double dClose[3] = {-0.001 * spT.length, 0.0, 0.0};
      evalSpring3D(m3, spT, dClose, fLoc, dMat, false, 0.1);
      ok8c = ok8c && spT.state.cut && (spT.state.eps_cut_c == 0.0) &&
             (std::fabs(fLoc[0] - expF) / std::fabs(expF) < 1.0e-12);
      std::printf("[Test 8c] R4-6 3D barrier onset (overshoot + tension-cut closure): %s\n",
                  ok8c ? "OK" : "FAIL");
      if (!ok8c) ++failed;
    }

    // 8d) R5-1: 3D crush offset survives SAT ref/inc flip on +/-1e-4 rad rotation
    //     (no kn*5mm spike), does not leak to an unrelated orthogonal face (R4-5),
    //     decays monotonically as overlap shrinks, and clears on separation.
    {
      BlockProxy3D cA = makeBoxBlockProxy3D(0, 0.2, 0.2, 0.2, 0.4, 0.4, 0.4, 2400.0, 20.0e9, 8.3e9, 0.0, 4.0);
      BlockProxy3D cB = makeBoxBlockProxy3D(1, 0.6, 0.2, 0.2, 0.4, 0.4, 0.4, 2400.0, 20.0e9, 8.3e9, 0.0, 4.0);
      std::vector<BlockProxy3D> pair3 = {cA, cB};
      ContactParams3D cp3;
      cp3.nf = 1.0e-2; cp3.sf = 0.0; cp3.hasGround = false; cp3.viscRatio = 0.0;
      ContactEngine3D ceFlip;
      ceFlip.configure(pair3, cp3);
      ceFlip.markPairJustSeparated(packPairKey3D(0, 1));

      const double u0[6] = {0.005, 0.0, 0.0, 0.0, 0.0, 0.0};
      const Versor qId2[2] = {Versor{}, Versor{}};
      const double vZ[6] = {}, wZ[6] = {};
      std::unordered_set<uint64_t> noBond;
      double f0[12] = {};
      int n0Flip = ceFlip.computeForces(pair3, u0, qId2, vZ, wZ, 1.0e-4, noBond, f0, true);
      bool ok8d = (n0Flip == 0 && std::fabs(f0[0]) < 1.0e-12);

      // Rotate block A by +1e-4 rad around Z (flips SAT ref/inc!) -> 2 corners penetrate by
      // ~0.02 mm past 5 mm offset -> |Fx| ~= 2 * (0.25*kn_face) * 2e-5 = 800 N (NOT 4.0e5 N!).
      const double rvPos[3] = {0.0, 0.0, 1.0e-4};
      const Versor qPos[2] = {versorFromVec(rvPos), Versor{}};
      double fPos[12] = {};
      ceFlip.computeForces(pair3, u0, qPos, vZ, wZ, 1.0e-4, noBond, fPos, true);
      const double fxPos = std::fabs(fPos[0]);

      // Flip back by -1e-4 rad around Y
      const double rvNeg[3] = {0.0, -1.0e-4, 0.0};
      const Versor qNeg[2] = {versorFromVec(rvNeg), Versor{}};
      double fNeg[12] = {};
      ceFlip.computeForces(pair3, u0, qNeg, vZ, wZ, 1.0e-4, noBond, fNeg, true);
      const double fxNeg = std::fabs(fNeg[0]);
      ok8d = ok8d && (fxPos > 100.0 && fxPos < 3000.0) && (fxNeg > 100.0 && fxNeg < 3000.0);

      // Shrink overlap to 2 mm -> offset decays cleanly (zero force)
      const double uShrink[6] = {0.002, 0.0, 0.0, 0.0, 0.0, 0.0};
      double fShrink[12] = {};
      ceFlip.computeForces(pair3, uShrink, qId2, vZ, wZ, 1.0e-4, noBond, fShrink, true);
      ok8d = ok8d && (std::fabs(fShrink[0]) < 1.0e-12);

      // Separate completely -> offset cleared; re-impact at 2 mm gets full kn*2mm
      const double uApart[6] = {-0.01, 0.0, 0.0, 0.0, 0.0, 0.0};
      double fApart[12] = {};
      ceFlip.computeForces(pair3, uApart, qId2, vZ, wZ, 1.0e-4, noBond, fApart, true);
      ok8d = ok8d && ceFlip.pairCrushOffset.empty();
      double fReimp[12] = {};
      ceFlip.computeForces(pair3, uShrink, qId2, vZ, wZ, 1.0e-4, noBond, fReimp, true);
      const double expReimp = cA.E_contact * cp3.nf * cA.charLen * 0.002;
      ok8d = ok8d && (std::fabs(fReimp[0] + expReimp) / expReimp < 1.0e-12);

      // Unrelated top face does NOT inherit old crush offset (R4-5), AND returning to
      // the original crushed face while still overlapping retains the offset (N2)!
      ContactEngine3D ceScope;
      ceScope.configure(pair3, cp3);
      ceScope.markPairJustSeparated(packPairKey3D(0, 1));
      double fS0[12] = {}, fTop[12] = {}, fBack[12] = {};
      ceScope.computeForces(pair3, u0, qId2, vZ, wZ, 1.0e-4, noBond, fS0, true);
      const double uTop[6] = {0.4, 0.0, 0.4 - 0.002, 0.0, 0.0, 0.0};
      int nTop = ceScope.computeForces(pair3, uTop, qId2, vZ, wZ, 1.0e-4, noBond, fTop, true);
      ok8d = ok8d && (nTop == 4) && (std::fabs(fTop[2] - expReimp) / expReimp < 1.0e-12);
      // Return to original right face without separating -> N2 keeps offset alive (fBack == 0)
      int nBack = ceScope.computeForces(pair3, u0, qId2, vZ, wZ, 1.0e-4, noBond, fBack, true);
      ok8d = ok8d && (nBack == 0) && (std::fabs(fBack[0]) < 1.0e-12);

      std::printf("[Test 8d] R5-1/N2 3D crush-offset ref-flip & misaligned-return: |Fx(+1e-4)|=%.1f N, |Fx(-1e-4)|=%.1f N (%s)\n",
                  fxPos, fxNeg, ok8d ? "OK" : "FAIL");
      if (!ok8d) ++failed;
    }

    // 8e) R5-2 / R4-2 3D: 10 deg yaw + 0.01 rad tilt vertical sweep across 1..8
    //     penetrating octagon vertices must be strictly C0 continuous (zero x1.5 force step!).
    {
      BlockProxy3D bBot = makeBoxBlockProxy3D(0, 0.0, 0.0, 0.2, 0.4, 0.4, 0.4, 2400.0, 20.0e9, 8.3e9, 0.0, 1.0);
      BlockProxy3D bTop = makeBoxBlockProxy3D(1, 0.0, 0.0, 0.6, 0.4, 0.4, 0.4, 2400.0, 20.0e9, 8.3e9, 0.0, 1.0);
      std::vector<BlockProxy3D> pair = {bBot, bTop};
      ContactParams3D cp;
      cp.nf = 1.0e-2; cp.sf = 0.0; cp.hasGround = false; cp.viscRatio = 0.0;
      ContactEngine3D ce;
      ce.configure(pair, cp);
      const double rvYaw[3] = {0.0, 0.0, 10.0 * pi / 180.0};
      const double rvTilt[3] = {0.01, 0.0, 0.0};
      Versor qTop = versorMul(versorFromVec(rvTilt), versorFromVec(rvYaw));
      Versor qPair[2] = {versorIdentity(), qTop};
      double vZ[6] = {}, wZ[6] = {};
      std::unordered_set<uint64_t> noBond;
      const double knFace = 20.0e9 * cp.nf * 0.4;
      const double dzStep = 5.0e-5;
      double prevFz = 0.0;
      double maxStepRatio = 0.0;
      int minN = 99, maxN = 0;
      bool mono = true;
      for (int s = 0; s <= 120; ++s) {
        // Sweep top block downward from +0.003 m to -0.003 m so nMan crosses 0 -> 1..8
        const double uz = 0.003 - static_cast<double>(s) * dzStep;
        double uPair[6] = {0.0, 0.0, 0.0, 0.0, 0.0, uz};
        double fPair[12] = {};
        const int nc = ce.computeForces(pair, uPair, qPair, vZ, wZ, 1.0e-4, noBond, fPair, false);
        const double fz = fPair[8];
        if (nc > 0) {
          if (nc < minN) minN = nc;
          if (nc > maxN) maxN = nc;
        }
        if (s > 0) {
          if (fz + 1.0e-9 < prevFz) mono = false;
          // Physical max slope is 1.0 * knFace * dzStep (when all 8 vertices penetrate)
          const double ratio = (fz - prevFz) / (knFace * dzStep);
          if (ratio > maxStepRatio) maxStepRatio = ratio;
        }
        prevFz = fz;
      }
      const bool ok8e = mono && (minN <= 2) && (maxN == 8) && (maxStepRatio <= 1.0001);
      std::printf("[Test 8e] R5-2 3D 10deg-yaw + 0.01rad-tilt sweep (nMan %d..%d): max dF/(kn*dz)=%.4f (%s)\n",
                  minN, maxN, maxStepRatio, ok8e ? "OK" : "FAIL");
      if (!ok8e) ++failed;
    }

    // 8f) N4: 3D face viscous damping split by dual-area weight w_k so
    //     sum(c_k) = 2*sqrt(knFace*mEff) is identical at 0 deg (4-pt square) and 15 deg (8-pt octagon).
    {
      BlockProxy3D bBot = makeBoxBlockProxy3D(0, 0.0, 0.0, 0.2, 0.4, 0.4, 0.4, 2400.0, 20.0e9, 8.3e9, 0.0, 1.0);
      BlockProxy3D bTop = makeBoxBlockProxy3D(1, 0.0, 0.0, 0.6, 0.4, 0.4, 0.4, 2400.0, 20.0e9, 8.3e9, 0.0, 1.0);
      std::vector<BlockProxy3D> pair = {bBot, bTop};
      ContactParams3D cp;
      cp.nf = 1.0e-2; cp.sf = 0.0; cp.hasGround = false; cp.viscRatio = 0.25;
      ContactEngine3D ce;
      ce.configure(pair, cp);
      const double knFace = 20.0e9 * cp.nf * 0.4;
      const double mEff = (bBot.mass * bTop.mass) / (bBot.mass + bTop.mass);
      const double delta = 0.002;
      const double vn = 1.0;
      const double fTotExp = knFace * delta + cp.viscRatio * 2.0 * std::sqrt(knFace * mEff) * vn;
      double uPair[6] = {0.0, 0.0, 0.0, 0.0, 0.0, -delta};
      double vPair[6] = {0.0, 0.0, 0.0, 0.0, 0.0, -vn};
      double wZ[6] = {};
      std::unordered_set<uint64_t> noBond;
      bool ok8f = true;
      double fz0 = 0.0, fz15 = 0.0;
      for (double deg : {0.0, 15.0}) {
        const double rv[3] = {0.0, 0.0, deg * pi / 180.0};
        Versor qPair[2] = {versorIdentity(), versorFromVec(rv)};
        double fPair[12] = {};
        const int nc = ce.computeForces(pair, uPair, qPair, vPair, wZ, 1.0e-4, noBond, fPair, false);
        const double fz = fPair[8];
        if (deg == 0.0) { fz0 = fz; ok8f = ok8f && (nc == 4); }
        else { fz15 = fz; ok8f = ok8f && (nc == 8); }
        ok8f = ok8f && (std::fabs(fz - fTotExp) / fTotExp < 1.0e-10);
      }
      std::printf("[Test 8f] N4 3D face damping yaw invariance: Fz(0deg,4pt)=%.2f, Fz(15deg,8pt)=%.2f, exp=%.2f (%s)\n",
                  fz0, fz15, fTotExp, ok8f ? "OK" : "FAIL");
      if (!ok8f) ++failed;
    }
  }

  if (failed != 0) {
    std::printf("FAILED: %d test(s)\n", failed);
    return 1;
  }
  std::printf("ALL 8 C++ 3D SE(3) KERNEL & CONTACT PARITY TESTS PASSED!\n");
  return 0;
}
