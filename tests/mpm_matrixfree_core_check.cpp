// Standalone C++17 verification & 3D OpenMP scaling benchmark for LadrunoMPMMatrixFree.h
// (WP-298: matrix-free Newton-Krylov implicit MPM). Zero OpenSees dependency!
//
// Compile locally or on esmeralda:
//   g++ -O3 -fopenmp -std=c++17 -I SRC/domain/pattern/ladrunoMPM -I SRC/element/solidTransformation tests/mpm_matrixfree_core_check.cpp -o mpm_mf_check
// Run unit gates:
//   ./mpm_mf_check
// Run 24-core 3D scaling benchmark on esmeralda:
//   OMP_NUM_THREADS=24 ./mpm_mf_check --bench3d

#include "LadrunoMPMCore.h"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

using namespace ladruno_mpm;

namespace {

// Thread-safe isotropic linear elastic MaterialPoints (2D plane strain or 3D)
class ElasticMats : public MaterialPoints {
 public:
  int nd;
  double E, nu, G, K, lam, M;
  ElasticMats(int ndm_, double E_, double nu_)
    : nd(ndm_), E(E_), nu(nu_),
      G(E_ / (2.0 * (1.0 + nu_))),
      K(E_ / (3.0 * (1.0 - 2.0 * nu_))),
      lam(E_ * nu_ / ((1.0 + nu_) * (1.0 - 2.0 * nu_))),
      M(E_ * (1.0 - nu_) / ((1.0 + nu_) * (1.0 - 2.0 * nu_))) {}

  int setTrialStrain(int, const double *e, double *s) override
  {
    if (nd == 2) {
      const double tr = e[0] + e[1];
      s[0] = lam * tr + 2.0 * G * e[0];
      s[1] = lam * tr + 2.0 * G * e[1];
      s[2] = G * e[2];
    } else {
      const double tr = e[0] + e[1] + e[2];
      s[0] = lam * tr + 2.0 * G * e[0];
      s[1] = lam * tr + 2.0 * G * e[1];
      s[2] = lam * tr + 2.0 * G * e[2];
      s[3] = G * e[3];
      s[4] = G * e[4];
      s[5] = G * e[5];
    }
    return 0;
  }
  int commitState(int) override { return 0; }
  int revertToLastCommit(int) override { return 0; }
  int pendingRefusals() override { return 0; }
  double normalModulus(int) override { return M; }
  void elasticDiagonalModuli(int, double C[6]) override
  {
    if (nd == 2) { C[0] = M; C[1] = M; C[2] = G; }
    else         { C[0] = C[1] = C[2] = M; C[3] = C[4] = C[5] = G; }
  }
  bool getInitialTangent(int, double *D) const override
  {
    const int nv = (nd == 3) ? 6 : 3;
    std::memset(D, 0, (size_t)nv * nv * sizeof(double));
    if (nd == 2) {
      D[0] = M; D[1] = lam;
      D[3] = lam; D[4] = M;
      D[8] = G;
    } else {
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) D[6 * i + j] = (i == j) ? M : lam;
      D[6 * 3 + 3] = G; D[6 * 4 + 4] = G; D[6 * 5 + 5] = G;
    }
    return true;
  }
  bool getTangent(int p, double *D) const override { return getInitialTangent(p, D); }
  bool threadSafe() const override { return true; }
};

// Thread-safe Non-Associated Drucker-Prager MaterialPoints (2D plane strain & 3D,
// phi != psi -> NONSYMMETRIC tangent, stateless per-particle trial + commit!).
class NonAssocDPMats : public MaterialPoints {
 public:
  int nd, N;
  double E, nu, G, K, M, alphaF, alphaG, kF;
  std::vector<double> epCommit;  // 6 tensor components per particle [xx,yy,zz,xy,yz,zx]
  std::vector<double> epTrial;
  std::vector<double> tanTrial;  // consistent algorithmic tangent cached per particle (nv*nv)

  NonAssocDPMats(int ndm_, int nP, double E_, double nu_, double c_, double phiDeg, double psiDeg)
    : nd(ndm_), N(nP), E(E_), nu(nu_),
      G(E_ / (2.0 * (1.0 + nu_))),
      K(E_ / (3.0 * (1.0 - 2.0 * nu_))),
      M(E_ * (1.0 - nu_) / ((1.0 + nu_) * (1.0 - 2.0 * nu_))),
      epCommit((size_t)nP * 6, 0.0), epTrial((size_t)nP * 6, 0.0),
      tanTrial((size_t)nP * (ndm_ == 3 ? 36 : 9), 0.0)
  {
    const double pi = 3.14159265358979323846;
    const double sp = std::sin(phiDeg * pi / 180.0);
    const double cp = std::cos(phiDeg * pi / 180.0);
    const double ss = std::sin(psiDeg * pi / 180.0);
    const double r3 = std::sqrt(3.0);
    alphaF = 2.0 * sp / (r3 * (3.0 - sp));
    alphaG = 2.0 * ss / (r3 * (3.0 - ss));
    kF     = 6.0 * c_ * cp / (r3 * (3.0 - sp));
    const int nv = (nd == 3) ? 6 : 3;
    for (int p = 0; p < nP; p++) fillElasticTangent(&tanTrial[(size_t)p * nv * nv]);
  }

  void fillElasticTangent(double *D) const
  {
    const int nv = (nd == 3) ? 6 : 3;
    const double lam = K - (2.0 / 3.0) * G;
    std::memset(D, 0, (size_t)nv * nv * sizeof(double));
    if (nd == 2) {
      D[0] = M; D[1] = lam; D[3] = lam; D[4] = M; D[8] = G;
    } else {
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) D[6 * i + j] = (i == j) ? M : lam;
      D[21] = G; D[28] = G; D[35] = G;
    }
  }

  int setTrialStrain(int p, const double *e, double *sig) override
  {
    const double *ep = &epCommit[(size_t)p * 6];
    double ee[6];
    if (nd == 2) {
      ee[0] = e[0] - ep[0];
      ee[1] = e[1] - ep[1];
      ee[2] = 0.0  - ep[2];
      ee[3] = 0.5 * e[2] - ep[3];
      ee[4] = 0.0;
      ee[5] = 0.0;
    } else {
      ee[0] = e[0] - ep[0];
      ee[1] = e[1] - ep[1];
      ee[2] = e[2] - ep[2];
      ee[3] = 0.5 * e[3] - ep[3];
      ee[4] = 0.5 * e[4] - ep[4];
      ee[5] = 0.5 * e[5] - ep[5];
    }
    const double tr = ee[0] + ee[1] + ee[2];
    const double I1tr = 3.0 * K * tr;
    double s[6];
    s[0] = 2.0 * G * (ee[0] - tr / 3.0);
    s[1] = 2.0 * G * (ee[1] - tr / 3.0);
    s[2] = 2.0 * G * (ee[2] - tr / 3.0);
    s[3] = 2.0 * G * ee[3];
    s[4] = 2.0 * G * ee[4];
    s[5] = 2.0 * G * ee[5];

    const double J2 = 0.5 * (s[0]*s[0] + s[1]*s[1] + s[2]*s[2] + 2.0*(s[3]*s[3] + s[4]*s[4] + s[5]*s[5]));
    const double rho = std::sqrt(J2 + 1e-30);
    const double fTr = rho + alphaF * I1tr - kF;

    double ratio = 1.0, I1new = I1tr;
    if (fTr > 0.0) {
      const double dlam = fTr / (G + 9.0 * K * alphaF * alphaG);
      if (rho >= G * dlam) {
        ratio = 1.0 - (G * dlam) / rho;
        I1new = I1tr - 9.0 * K * alphaG * dlam;
      } else {
        ratio = 0.0;
        I1new = (alphaF > 1e-12) ? (kF / alphaF) : I1tr;
      }
    }
    const double pNew = I1new / 3.0;
    if (nd == 2) {
      sig[0] = pNew + s[0] * ratio;
      sig[1] = pNew + s[1] * ratio;
      sig[2] = s[3] * ratio;
    } else {
      sig[0] = pNew + s[0] * ratio;
      sig[1] = pNew + s[1] * ratio;
      sig[2] = pNew + s[2] * ratio;
      sig[3] = s[3] * ratio;
      sig[4] = s[4] * ratio;
      sig[5] = s[5] * ratio;
    }
    double *ept = &epTrial[(size_t)p * 6];
    const double depVol3 = (I1tr - I1new) / (9.0 * K);
    const double facDev = (1.0 - ratio) / (2.0 * G);
    for (int k = 0; k < 3; k++) ept[k] = ep[k] + depVol3 + facDev * s[k];
    for (int k = 3; k < 6; k++) ept[k] = ep[k] + facDev * s[k];

    // Exact consistent algorithmic tangent d(sig)/d(e_voigt)
    const int nv = (nd == 3) ? 6 : 3;
    double *Dp = &tanTrial[(size_t)p * nv * nv];
    if (fTr <= 0.0) {
      fillElasticTangent(Dp);
    } else {
      const double denom = G + 9.0 * K * alphaF * alphaG;
      const double dlam = fTr / denom;
      if (rho >= G * dlam) {
        double drho[6] = {G*s[0]/rho, G*s[1]/rho, G*s[2]/rho, G*s[3]/rho, G*s[4]/rho, G*s[5]/rho};
        double ddlam[6];
        for (int c = 0; c < 6; c++) ddlam[c] = (drho[c] + (c < 3 ? 3.0 * K * alphaF : 0.0)) / denom;
        double dratio[6];
        for (int c = 0; c < 6; c++)
          dratio[c] = -(G * ddlam[c] * rho - G * dlam * drho[c]) / (rho * rho);
        double D6[36] = {0};
        for (int r = 0; r < 6; r++)
          for (int c = 0; c < 6; c++) {
            double dsdc = 0.0;
            if (r < 3 && c < 3) dsdc = 2.0 * G * ((r == c ? 1.0 : 0.0) - 1.0 / 3.0);
            else if (r >= 3 && r == c) dsdc = G;
            double dpdc = (r < 3) ? ((c < 3 ? K : 0.0) - 3.0 * K * alphaG * ddlam[c]) : 0.0;
            D6[6 * r + c] = dpdc + ratio * dsdc + s[r] * dratio[c];
          }
        if (nd == 3) {
          std::memcpy(Dp, D6, 36 * sizeof(double));
        } else {
          const int idx[3] = {0, 1, 3};
          for (int r = 0; r < 3; r++)
            for (int c = 0; c < 3; c++) Dp[3 * r + c] = D6[6 * idx[r] + idx[c]];
        }
      } else {
        std::memset(Dp, 0, (size_t)nv * nv * sizeof(double));
      }
    }
    return 0;
  }

  int commitState(int p) override
  {
    std::memcpy(&epCommit[(size_t)p * 6], &epTrial[(size_t)p * 6], 6 * sizeof(double));
    return 0;
  }
  int revertToLastCommit(int p) override
  {
    std::memcpy(&epTrial[(size_t)p * 6], &epCommit[(size_t)p * 6], 6 * sizeof(double));
    return 0;
  }
  int pendingRefusals() override { return 0; }
  double normalModulus(int) override { return M; }
  void elasticDiagonalModuli(int, double C[6]) override
  {
    if (nd == 2) { C[0] = M; C[1] = M; C[2] = G; }
    else         { C[0] = C[1] = C[2] = M; C[3] = C[4] = C[5] = G; }
  }
  bool getInitialTangent(int, double *D) const override { fillElasticTangent(D); return true; }
  bool getTangent(int p, double *D) const override
  {
    const int nv = (nd == 3) ? 6 : 3;
    std::memcpy(D, &tanTrial[(size_t)p * nv * nv], (size_t)nv * nv * sizeof(double));
    return true;
  }
  bool threadSafe() const override { return true; }
};

int test2DGeostaticColumn(Basis basis, bool quasiStatic)
{
  Engine eng;
  std::string err;
  const double x0[2] = {0.0, 0.0};
  const int n[2] = {2, 8};
  const double h = 0.5;
  if (!eng.setGrid(2, x0, h, n, err)) { std::cerr << err << "\n"; return 1; }
  eng.par.basis = basis;
  eng.par.smallKin = 1;  // exact linear-elastic geostatic reference!
  eng.par.gravity[1] = -10.0;
  // Roller sides (xmin, xmax fix x), fixed base (ymin fix x & y)
  eng.fc.fixMask[0] = 1u;  // xmin: ux = 0
  eng.fc.fixMask[1] = 1u;  // xmax: ux = 0
  eng.fc.fixMask[2] = 3u;  // ymin: ux = uy = 0

  const double geom[4] = {0.0, 0.0, 1.0, 4.0};
  int64_t nextId = 1;
  if (eng.seedLattice(0, geom, 2, 1, 1, 2000.0, nextId, err) <= 0) { std::cerr << "seed failed: " << err << "\n"; return 1; }

  const double E = 1.0e7, nu = 0.3;
  ElasticMats mats(2, E, nu);
  MFConfig cfg;
  cfg.quasiStatic = quasiStatic;
  cfg.massCutoff = 1e-6;
  cfg.tol = 1e-10;
  cfg.useOpenMP = true;
  MFStepInput in;
  MFStats st;

  if (quasiStatic) {
    std::vector<double> y0(eng.P.size());
    for (int p = 0; p < eng.P.size(); p++) y0[p] = eng.P.x[2 * p + 1];
    if (eng.advanceMatrixFree(1.0, 1.0, mats, cfg, in, st, err) != 0) {
      std::cerr << "FAIL 2D geostatic QS (" << basisName(basis) << "): " << err << "\n";
      return 1;
    }
    // Exact 1D constrained-modulus elastic column:
    //   sig_yy(y) = -rho*g*(H - y),  u_y(y) = -(rho*g/M)*(H*y - 0.5*y^2)
    double maxSigErr = 0.0, maxDispErr = 0.0;
    const double rhoG = 2000.0 * 10.0, H = 4.0;
    const double M = E * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu));
    const double uTopRef = (rhoG / M) * (0.5 * H * H);
    for (int p = 0; p < eng.P.size(); p++) {
      const double y = y0[p];
      const double syyRef = -rhoG * (H - y);
      const double syy = eng.P.sig[3 * p + 1];
      const double uyRef = -(rhoG / M) * (H * y - 0.5 * y * y);
      const double uy = eng.P.x[2 * p + 1] - y0[p];
      maxSigErr  = std::max(maxSigErr,  std::fabs(syy - syyRef) / (rhoG * H));
      maxDispErr = std::max(maxDispErr, std::fabs(uy - uyRef) / uTopRef);
    }
    std::printf("[PASS] 2D Geostatic QS (%-8s): nAct=%3d, NR=%2d, kry=%3d, rel=%.2e, maxSigErr=%.2e, maxDispErr=%.2e\n",
                basisName(basis), st.nActiveNodes, st.newtonIters, st.krylovIters, st.relRes, maxSigErr, maxDispErr);
    const double sigTol = isBSpline(basis) ? 2.5e-2 : 4.0e-2;
    if (maxSigErr > sigTol || maxDispErr > 2.0e-2 || st.relRes > 1e-9) return 1;
  } else {
    // 5 transient Newmark steps
    for (int s = 0; s < 5; s++) {
      if (eng.advanceMatrixFree(0.01, 1.0, mats, cfg, in, st, err) != 0) {
        std::cerr << "FAIL 2D transient (" << basisName(basis) << "): " << err << "\n";
        return 1;
      }
    }
    std::printf("[PASS] 2D Transient 5x (%-8s): nAct=%3d, NR=%2d, kry=%3d, rel=%.2e, yTop=%.6f\n",
                basisName(basis), st.nActiveNodes, st.newtonIters, st.krylovIters, st.relRes,
                eng.P.x[2 * (eng.P.size() - 1) + 1]);
    if (st.relRes > 1e-9) return 1;
  }
  return 0;
}

int test2DNonAssocDPFooting(bool antiLock)
{
  Engine eng;
  std::string err;
  const double x0[2] = {0.0, 0.0};
  const int n[2] = {12, 8};
  const double h = 0.25;
  if (!eng.setGrid(2, x0, h, n, err)) { std::cerr << err << "\n"; return 1; }
  eng.par.basis = BASIS_BSPLINE2;
  eng.par.antiLocking = antiLock ? 1 : 0;
  eng.par.gravity[1] = -9.81;
  eng.fc.fixMask[0] = 1u;
  eng.fc.fixMask[1] = 1u;
  eng.fc.fixMask[2] = 3u;

  const double geom[4] = {0.0, 0.0, 3.0, 2.0};
  int64_t nextId = 1;
  if (eng.seedLattice(0, geom, 2, 1, 1, 1900.0, nextId, err) <= 0) { std::cerr << "seed failed: " << err << "\n"; return 1; }

  NonAssocDPMats mats(2, eng.P.size(), 1.0e7, 0.3, 2.0e4, 30.0, 0.0);
  MFConfig cfg;
  cfg.quasiStatic = false;
  cfg.massCutoff = 1e-6;
  cfg.tol = 1e-9;
  cfg.useOpenMP = true;

  // Footing indentation on top center [1.0, 2.0] x y=2.0
  MFStepInput in;
  const double dt = 0.02, vFoot = -0.25;  // -5 mm per step
  for (int ix = 4; ix <= 8; ix++) {
    int ijk[3] = {ix, n[1], 0};
    long ext = eng.grid.extId(ijk);
    in.prescribed.push_back(MFPrescribedDOF{ext, 0, 0.0, 0.0});
    in.prescribed.push_back(MFPrescribedDOF{ext, 1, vFoot * dt, vFoot});
  }

  MFStats st;
  int totNR = 0, totKry = 0;
  for (int s = 0; s < 5; s++) {
    if (eng.advanceMatrixFree(dt, 1.0, mats, cfg, in, st, err) != 0) {
      std::cerr << "FAIL 2D DP footing (fbar=" << antiLock << ", step=" << s << "): " << err << "\n";
      return 1;
    }
    totNR += st.newtonIters;
    totKry += st.krylovIters;
  }
  double maxEp = 0.0;
  for (double v : mats.epCommit) maxEp = std::max(maxEp, std::fabs(v));
  std::printf("[PASS] 2D Non-Assoc DP 5x (fbar=%d): nAct=%3d, totNR=%2d, totKry=%3d, rel=%.2e, maxEp=%.3e\n",
              antiLock ? 1 : 0, st.nActiveNodes, totNR, totKry, st.relRes, maxEp);
  if (!(maxEp > 1e-4) || st.relRes > 1e-8) return 1;
  return 0;
}

int test3DSoilFooting(Basis basis, int nxy, int nz, bool useOMP)
{
  Engine eng;
  std::string err;
  const double x0[3] = {0.0, 0.0, 0.0};
  const int n[3] = {nxy, nxy, nz};
  const double h = 0.5;
  if (!eng.setGrid(3, x0, h, n, err)) { std::cerr << err << "\n"; return 1; }
  eng.par.basis = basis;
  eng.par.gravity[2] = -9.81;
  eng.fc.fixMask[0] = 1u;  // xmin: ux=0
  eng.fc.fixMask[1] = 1u;  // xmax: ux=0
  eng.fc.fixMask[2] = 2u;  // ymin: uy=0
  eng.fc.fixMask[3] = 2u;  // ymax: uy=0
  eng.fc.fixMask[4] = 7u;  // zmin: ux=uy=uz=0

  const double geom[6] = {0.0, 0.0, 0.0, nxy * h, nxy * h, nz * h};
  int64_t nextId = 1;
  if (eng.seedLattice(0, geom, 2, 1, 1, 1900.0, nextId, err) <= 0) { std::cerr << "seed failed: " << err << "\n"; return 1; }

  NonAssocDPMats mats(3, eng.P.size(), 1.0e7, 0.3, 2.0e4, 30.0, 0.0);
  MFConfig cfg;
  cfg.quasiStatic = false;
  cfg.massCutoff = 1e-6;
  cfg.tol = 1e-8;
  cfg.gmresRestart = 50;
  cfg.useOpenMP = useOMP;

  MFStepInput in;
  const double dt = 0.05, vFoot = -0.5;
  const int c0 = nxy / 3, c1 = (2 * nxy) / 3;
  for (int ix = c0; ix <= c1; ix++)
    for (int iy = c0; iy <= c1; iy++) {
      int ijk[3] = {ix, iy, nz};
      long ext = eng.grid.extId(ijk);
      in.prescribed.push_back(MFPrescribedDOF{ext, 0, 0.0, 0.0});
      in.prescribed.push_back(MFPrescribedDOF{ext, 1, 0.0, 0.0});
      in.prescribed.push_back(MFPrescribedDOF{ext, 2, vFoot * dt, vFoot});
    }

  MFStats st;
  if (eng.advanceMatrixFree(dt, 1.0, mats, cfg, in, st, err) != 0) {
    std::cerr << "FAIL 3D DP (" << basisName(basis) << " " << nxy << "x" << nxy << "x" << nz << "): " << err << "\n";
    return 1;
  }
  double maxEp = 0.0;
  for (double v : mats.epCommit) maxEp = std::max(maxEp, std::fabs(v));
  std::printf("[PASS] 3D %-8s %2dx%2dx%2d (omp=%d): P=%6d, nAct=%5d, DOFs=%6d | NR=%2d, kry=%3d | P2G=%.3fs, solve=%.3fs, TOT=%.3fs | rel=%.2e, maxEp=%.2e\n",
              basisName(basis), nxy, nxy, nz, useOMP ? 1 : 0, eng.P.size(), st.nActiveNodes, 3 * st.nActiveNodes,
              st.newtonIters, st.krylovIters, st.wallP2GS, st.wallSolveS, st.wallTotalS, st.relRes, maxEp);
  if (st.relRes > 1e-7) return 1;
  return 0;
}

void printTaylorRow(const char *label, const MFStats &st)
{
  const double eps[5] = {1e-2, 1e-3, 1e-4, 1e-5, 1e-6};
  std::printf("\n[TAYLOR] %s (oddParticles=%d, maxRot=%.2f deg)\n",
              label, st.taylorOddCount, st.taylorMaxRotDeg);
  std::printf("  eps       | ||g(u+ev)-g(u)-e*Jv|| | relErr=err/(e*||Jv||) | log10 slope\n");
  for (int k = 0; k < 5; k++) {
    double slope = (k > 0 && st.taylorErr[k] > 0.0 && st.taylorErr[k - 1] > 0.0)
                       ? std::log10(st.taylorErr[k - 1] / st.taylorErr[k])
                       : 0.0;
    std::printf("  %.1e   | %21.3e | %21.3e | %6.3f\n",
                eps[k], st.taylorErr[k], st.taylorRel[k], slope);
  }
}

int runTaylorSuite()
{
  std::printf("\n=== R2-5 TAYLOR TEST FOR tangentMatVec (bspline2 + odd-fold boundary particles) ===\n");
  // T1: smallKin=1, Elastic, bspline2 with odd-fold fix faces
  {
    Engine eng; std::string err;
    const double x0[2] = {0.0, 0.0}; const int n[2] = {4, 6};
    eng.setGrid(2, x0, 0.5, n, err);
    eng.par.basis = BASIS_BSPLINE2; eng.par.smallKin = 1; eng.par.gravity[1] = -10.0;
    eng.fc.fixMask[0] = 1u; eng.fc.fixMask[1] = 1u; eng.fc.fixMask[2] = 3u;
    const double geom[4] = {0.0, 0.0, 2.0, 3.0}; int64_t nid = 1;
    eng.seedLattice(0, geom, 2, 1, 1, 2000.0, nid, err);
    ElasticMats mats(2, 1.0e7, 0.3);
    MFConfig cfg; cfg.quasiStatic = true; cfg.massCutoff = 1e-6; cfg.tol = 1e-11; cfg.runTaylorTest = true;
    MFStepInput in; MFStats st;
    if (eng.advanceMatrixFree(1.0, 1.0, mats, cfg, in, st, err) != 0) return 1;
    printTaylorRow("T1: smallKin=1 Elastic bspline2 (fbar=0)", st);
  }
  // T2 & T3: Large-rotation cantilever bending (hypo smallKin=0, elastic, fbar=0 & fbar=1)
  for (int fb = 0; fb <= 1; fb++) {
    Engine eng; std::string err;
    const double x0[2] = {0.0, 0.0}; const int n[2] = {8, 8};
    eng.setGrid(2, x0, 0.5, n, err);
    eng.par.basis = BASIS_BSPLINE2; eng.par.smallKin = 0; eng.par.antiLocking = fb;
    eng.par.gravity[1] = -80.0;    // strong lateral load -> large rotation (~10-20 deg) inside grid
    eng.fc.fixMask[0] = 3u;        // clamped left face (xmin fix x & y -> odd-fold!)
    const double geom[4] = {0.0, 2.0, 3.0, 3.0}; int64_t nid = 1;
    eng.seedLattice(0, geom, 2, 1, 1, 2000.0, nid, err);
    ElasticMats mats(2, 2.0e6, 0.3);
    MFConfig cfg; cfg.quasiStatic = false; cfg.massCutoff = 1e-6; cfg.tol = 1e-10;
    MFStepInput in; MFStats st;
    for (int s = 0; s < 4; s++) {
      cfg.runTaylorTest = (s == 3);
      if (eng.advanceMatrixFree(0.04, 1.0, mats, cfg, in, st, err) != 0) {
        std::cerr << "T2/T3 step " << s << " failed: " << err << "\n"; return 1;
      }
    }
    printTaylorRow(fb ? "T3: Large-Rot hypo Elastic bspline2 (fbar=1)"
                      : "T2: Large-Rot hypo Elastic bspline2 (fbar=0)", st);
  }
  // T4 & T5: Plastic Non-Associated DP footing (hypo smallKin=0, fbar=0 & fbar=1)
  for (int fb = 0; fb <= 1; fb++) {
    Engine eng; std::string err;
    const double x0[2] = {0.0, 0.0}; const int n[2] = {10, 6};
    eng.setGrid(2, x0, 0.25, n, err);
    eng.par.basis = BASIS_BSPLINE2; eng.par.smallKin = 0; eng.par.antiLocking = fb;
    eng.par.gravity[1] = -9.81;
    eng.fc.fixMask[0] = 1u; eng.fc.fixMask[1] = 1u; eng.fc.fixMask[2] = 3u;
    const double geom[4] = {0.0, 0.0, 2.5, 1.5}; int64_t nid = 1;
    eng.seedLattice(0, geom, 2, 1, 1, 1900.0, nid, err);
    NonAssocDPMats mats(2, eng.P.size(), 1.0e7, 0.3, 2.0e4, 30.0, 0.0);
    MFConfig cfg; cfg.quasiStatic = false; cfg.massCutoff = 1e-6; cfg.tol = 1e-10;
    MFStepInput in;
    for (int ix = 3; ix <= 7; ix++) {
      int ijk[3] = {ix, 6, 0};
      long ext = eng.grid.extId(ijk);
      in.prescribed.push_back(MFPrescribedDOF{ext, 0, 0.0, 0.0});
      in.prescribed.push_back(MFPrescribedDOF{ext, 1, -0.25 * 0.02, -0.25});
    }
    MFStats st;
    for (int s = 0; s < 3; s++) {
      cfg.runTaylorTest = (s == 2);
      if (eng.advanceMatrixFree(0.02, 1.0, mats, cfg, in, st, err) != 0) {
        std::cerr << "T4/T5 step " << s << " failed: " << err << "\n"; return 1;
      }
    }
    printTaylorRow(fb ? "T5: Plastic Non-Assoc DP hypo bspline2 (fbar=1)"
                      : "T4: Plastic Non-Assoc DP hypo bspline2 (fbar=0)", st);
  }
  return 0;
}

}  // namespace

int main(int argc, char **argv)
{
  bool bench3d = false, doTaylor = false;
  for (int i = 1; i < argc; i++) {
    if (std::strcmp(argv[i], "--bench3d") == 0) bench3d = true;
    if (std::strcmp(argv[i], "--taylor") == 0)  doTaylor = true;
  }
  if (doTaylor) return runTaylorSuite();

  int rc = 0;
  rc |= test2DGeostaticColumn(BASIS_LINEAR,   true);
  rc |= test2DGeostaticColumn(BASIS_GIMP,     true);
  rc |= test2DGeostaticColumn(BASIS_BSPLINE2, true);
  rc |= test2DGeostaticColumn(BASIS_BSPLINE3, true);
  rc |= test2DGeostaticColumn(BASIS_BSPLINE2, false);
  rc |= test2DNonAssocDPFooting(false);
  rc |= test2DNonAssocDPFooting(true);
  rc |= test3DSoilFooting(BASIS_BSPLINE2, 6, 4, true);
  rc |= test3DSoilFooting(BASIS_BSPLINE3, 6, 4, true);

  if (bench3d && rc == 0) {
    std::printf("\n=== 3D LARGE-SCALE MATRIX-FREE IMPLICIT MPM BENCHMARK (Non-Associated DP, phi=30, psi=0) ===\n");
    rc |= test3DSoilFooting(BASIS_BSPLINE2, 10, 6, false);
    rc |= test3DSoilFooting(BASIS_BSPLINE2, 10, 6, true);
    rc |= test3DSoilFooting(BASIS_BSPLINE2, 14, 8, false);
    rc |= test3DSoilFooting(BASIS_BSPLINE2, 14, 8, true);
    rc |= test3DSoilFooting(BASIS_BSPLINE2, 20, 10, true);
    rc |= test3DSoilFooting(BASIS_BSPLINE2, 26, 12, true);
    rc |= test3DSoilFooting(BASIS_BSPLINE3, 14, 8, true);
    rc |= test3DSoilFooting(BASIS_BSPLINE3, 20, 10, true);
  }
  return rc;
}
