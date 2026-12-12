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

// Ladruno WP-298: Matrix-free Newton-Krylov implicit MPM core
// (`Engine::advanceMatrixFree`). Included by LadrunoMPMCore.h only; pure
// C++17 with ZERO OpenSees Domain / LinearSOE dependency, standalone-testable
// with `g++ -O3 -fopenmp -std=c++17`.
//
// Solves the exact Mode-A single-phase implicit MPM equations on the frozen
// step-start active grid without assembling 81x81 (bspline2) or 192x192
// (bspline3) particle tangent matrices or factoring a 3D sparse LU graph:
//   - P2G mass, unconditioned vHat/aHat (FLIP reference), conditioned v0/a0,
//     body forces + pforce, and O(P) elastic nodal diagonal D_a (eliminating
//     the 10^4-10^6x B-spline cut-cell fringe stiffness spread).
//   - Stateless residual g(u) with LadrunoHypoKernel (or smallKin), optional
//     cell-centre F-bar anti-locking (J1-J12, C1), ghost springs (D2.3),
//     Newmark(gamma, beta) inertia + Rayleigh alphaM, or quasi-static (dt -> inf).
//   - Matrix-free Inexact Newton (Eisenstat-Walker forcing) + right-preconditioned
//     restarted GMRES(m) with 2-pass MGS reorthogonalization and Armijo line search.
//   - Final clean evalResidual(u_sol) before commit so every NDMaterial commits
//     the exact converged state (never a JVP perturbation!), then batched Mode-A G2P.

#ifndef LadrunoMPMMatrixFree_h
#define LadrunoMPMMatrixFree_h

#include <atomic>
#include <chrono>
#include <cmath>
#include <cstring>
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#ifdef _OPENMP
#  include <omp.h>
#endif

namespace ladruno_mpm {

// Solver & integrator configuration for one matrix-free implicit MPM step.
struct MFConfig {
  bool   quasiStatic = false;
  double newmarkGamma = 0.5;
  double newmarkBeta  = 0.25;
  bool   newmarkExplicit = false; // true if user passed -newmark explicitly via `mpm solver`
  double rayAlphaM    = 0.0;
  // Empty-node handling (matches LadrunoMPMPattern):
  //   -2.0 = EMPTY_RENORMALIZE, -1.0 = EMPTY_EXCLUDE, >= 0.0 = ghost spring gamma
  double ghostGamma   = -2.0;
  double massCutoff   = 5.0e-2;   // Mode-A default (caller overrides if user set massCutoff)

  double tol          = 1.0e-9;   // relative residual tolerance ||g|| / max(||g0||, 1)
  double absTol       = 1.0e-12;  // absolute residual floor
  int    maxNewton    = 25;
  int    gmresRestart = 40;       // Krylov subspace dimension m per restart
  int    maxRestarts  = 4;        // max GMRES restarts per Newton step
  double linTol       = 1.0e-2;   // Eisenstat-Walker forcing ceiling
  bool   useExactTangent = true;  // Phase 1.5: O(P*n_s) consistent-to-first-order tangent J*v (exact for smallKin; false = FD-JVP)
  bool   useBlockJacobi  = true;  // Phase 1.5: d x d nodal block-Jacobi (false = scalar diag)
  bool   useOpenMP    = false;    // parallel particle loop (always safe in tangentMatVec; residual only when mats.threadSafe())
  bool   runTaylorTest = false;   // R2-5 diagnostic: run log-log Taylor test at converged u
};

// One prescribed nodal DOF condition (from `fix` faces or `gridvel` boxes).
struct MFPrescribedDOF {
  long   extNode  = 0;
  int    comp     = 0;
  double dispVal  = 0.0;          // prescribed step displacement u(t + dt)
  double velVal   = 0.0;          // prescribed nodal velocity (0 in quasi-static)
};

// Per-step inputs supplied by the host (or standalone test harness).
struct MFStepInput {
  std::vector<MFPrescribedDOF> prescribed;
  // Optional per-particle point force (ndm entries per particle, UNSCALED by lambda,
  // matching Mode A's `pforce` which is scaled by lambda at runtime). Empty = none.
  std::vector<double> pforce;
};

// Diagnostics & reactions reported after an accepted (or failed) step.
struct MFStats {
  int    nActiveNodes = 0;
  int    newtonIters      = 0;
  int    krylovIters      = 0;
  int    resEvals         = 0;
  int    matVecs          = 0;    // Phase 1.5: exact tangent J*v sweeps (zero setTrialStrain!)
  int    fdFallbackSteps  = 0;    // Newton steps where tangent-GMRES fell back to FD-JVP
  int    nonMonotoneSteps = 0;    // count of fallback steps where line search accepted > rCur
  double initRes          = 0.0;
  double finalRes         = 0.0;
  double relRes           = 0.0;
  double wallP2GS         = 0.0;
  double wallResS         = 0.0;  // cumulative wall time inside evalResidual (setTrialStrain + scatter)
  double wallMatVecS      = 0.0;  // cumulative wall time inside tangentMatVec (flat-array J*v)
  double wallSolveS       = 0.0;
  double wallTotalS       = 0.0;
  // R2-5 Taylor test outputs at eps = {1e-2, 1e-3, 1e-4, 1e-5, 1e-6} (populated when cfg.runTaylorTest)
  double taylorErr[5]     = {0, 0, 0, 0, 0};  // ||g(u+eps*v) - g(u) - eps*Jv||_2
  double taylorRel[5]     = {0, 0, 0, 0, 0};  // taylorErr / (eps * ||Jv||_2)
  double taylorMaxRotDeg  = 0.0;              // max particle polar rotation angle (deg) at test state
  int    taylorOddCount   = 0;                // count of odd-fold B-spline particles in test state
  // Converged pure internal stress force (f_int, matching LadrunoMPMPoint::internalForceAt)
  // on every active node, keyed by extNode (ndm doubles per node) for host `condForce` queries.
  std::unordered_map<long, std::vector<double>> staticResisting;
};

namespace mf_detail {

inline void voigtToTensor3x3(int nd, const double *sv, double sg[9])
{
  for (int k = 0; k < 9; k++) sg[k] = 0.0;
  if (nd == 3) {
    sg[0] = sv[0]; sg[4] = sv[1]; sg[8] = sv[2];
    sg[1] = sg[3] = sv[3];
    sg[5] = sg[7] = sv[4];
    sg[2] = sg[6] = sv[5];
  } else {
    sg[0] = sv[0]; sg[4] = sv[1];
    sg[1] = sg[3] = sv[2];
  }
}

inline double vecDot(const std::vector<double> &a, const std::vector<double> &b)
{
  double s = 0.0;
  const size_t n = a.size();
  for (size_t i = 0; i < n; i++) s += a[i] * b[i];
  return s;
}

inline double vecNorm(const std::vector<double> &a)
{
  return std::sqrt(vecDot(a, a));
}

// Solve upper-triangular (m x m) R y = rhs in place via back-substitution.
inline bool solveUpperTri(int m, const std::vector<double> &R, const std::vector<double> &rhs,
                          std::vector<double> &y)
{
  y.assign(m, 0.0);
  for (int i = m - 1; i >= 0; i--) {
    double s = rhs[i];
    for (int j = i + 1; j < m; j++) s -= R[i * m + j] * y[j];
    const double d = R[i * m + i];
    if (!(std::fabs(d) > 1e-30)) return false;
    y[i] = s / d;
  }
  return true;
}

// Phase 1.5: accumulate one node's d x d diagonal stiffness block vol * (B_a^T D_c B_a)
// (+ optional geometric initial-stress vol * g_a^T sigma g_a I_d) into row-major blk[nd*nd].
inline void addNodeBlock(int nd, int nv, const double *Dc,
                         const double *g0, const double *g1, const double *g2,
                         double vol, const double *sg, bool addGeo, double *blk)
{
  double B[6][3] = {{0}};
  if (nd == 3) {
    B[0][0] = g0[0]; B[1][1] = g1[1]; B[2][2] = g2[2];
    B[3][0] = g0[1]; B[3][1] = g1[0];
    B[4][1] = g1[2]; B[4][2] = g2[1];
    B[5][0] = g0[2]; B[5][2] = g2[0];
  } else {
    B[0][0] = g0[0]; B[1][1] = g1[1];
    B[2][0] = g0[1]; B[2][1] = g1[0];
  }
  double DB[6][3];
  for (int r = 0; r < nv; r++)
    for (int c = 0; c < nd; c++) {
      double s = 0.0;
      for (int q = 0; q < nv; q++) s += Dc[nv * r + q] * B[q][c];
      DB[r][c] = s;
    }
  for (int i = 0; i < nd; i++)
    for (int k = 0; k < nd; k++) {
      double s = 0.0;
      for (int r = 0; r < nv; r++) s += B[r][i] * DB[r][k];
      blk[nd * i + k] += vol * s;
    }
  if (addGeo && sg != nullptr) {
    const double *gg[3] = {g0, g1, g2};
    for (int i = 0; i < nd; i++) {
      const double *gi = gg[i];
      double s = 0.0;
      for (int j = 0; j < nd; j++)
        for (int l = 0; l < nd; l++) s += gi[j] * sg[3 * j + l] * gi[l];
      blk[nd * i + i] += vol * s;
    }
  }
}

// Phase 1.5: invert a nodal d x d block on its free components, with SPD safeguard.
// If ill-conditioned or non-positive-definite, falls back to fallbackInv (or scalar diag).
inline void invertNodeBlock(int nd, const double *A, const char *fixedComp,
                            const double *fallbackInv, const double *scalarDiagInv,
                            double *Ainv)
{
  const int nn = nd * nd;
  double B[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
  for (int i = 0; i < nd; i++) {
    for (int j = 0; j < nd; j++) {
      if (fixedComp[i] || fixedComp[j]) B[nd * i + j] = (i == j) ? 1.0 : 0.0;
      else                              B[nd * i + j] = A[nd * i + j];
    }
  }
  bool ok = false;
  double inv[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
  if (nd == 2) {
    const double det = B[0] * B[3] - B[1] * B[2];
    if (B[0] > 1e-18 && B[3] > 1e-18 && det > 1e-10 * B[0] * B[3]) {
      const double id = 1.0 / det;
      inv[0] =  B[3] * id; inv[1] = -B[1] * id;
      inv[2] = -B[2] * id; inv[3] =  B[0] * id;
      ok = true;
    }
  } else {
    const double c00 =  (B[4] * B[8] - B[5] * B[7]);
    const double c01 = -(B[3] * B[8] - B[5] * B[6]);
    const double c02 =  (B[3] * B[7] - B[4] * B[6]);
    const double det = B[0] * c00 + B[1] * c01 + B[2] * c02;
    if (B[0] > 1e-18 && B[4] > 1e-18 && B[8] > 1e-18 && det > 1e-10 * B[0] * B[4] * B[8]) {
      const double c10 = -(B[1] * B[8] - B[2] * B[7]);
      const double c11 =  (B[0] * B[8] - B[2] * B[6]);
      const double c12 = -(B[0] * B[7] - B[1] * B[6]);
      const double c20 =  (B[1] * B[5] - B[2] * B[4]);
      const double c21 = -(B[0] * B[5] - B[2] * B[3]);
      const double c22 =  (B[0] * B[4] - B[1] * B[3]);
      const double id = 1.0 / det;
      inv[0] = c00 * id; inv[1] = c10 * id; inv[2] = c20 * id;
      inv[3] = c01 * id; inv[4] = c11 * id; inv[5] = c21 * id;
      inv[6] = c02 * id; inv[7] = c12 * id; inv[8] = c22 * id;
      ok = true;
    }
  }
  if (ok) {
    for (int i = 0; i < nd; i++)
      for (int j = 0; j < nd; j++)
        Ainv[nd * i + j] = (fixedComp[i] || fixedComp[j]) ? 0.0 : inv[nd * i + j];
  } else if (fallbackInv != nullptr) {
    for (int k = 0; k < nn; k++) Ainv[k] = fallbackInv[k];
  } else {
    for (int k = 0; k < nn; k++) Ainv[k] = 0.0;
    for (int i = 0; i < nd; i++)
      Ainv[nd * i + i] = fixedComp[i] ? 0.0 : scalarDiagInv[i];
  }
}

// WP-298 B1: identical to ladruno_mpm::foldedSupport, except oSc/odSc are only computed
// and appended when `odd == true` (boundary particles touching a fixed B-spline face,
// typically < 8% of a 3D volume). Interior particles append 0 entries to oSc/odSc,
// eliminating ~92%+ of P2G odd-fold scratch allocation, page-fault traffic, and copies
// while keeping every floating-point op bit-identical (0 ULP).
inline bool foldedSupportOddOnly(const Grid &g, Basis b, const FaceConditions &fc,
                                 const double *x, const double *lp,
                                 std::vector<long> &oNode, std::vector<double> &oW,
                                 std::vector<double> &odW, std::vector<double> &oSc,
                                 std::vector<double> &odSc)
{
  const int nd = g.ndm;
  int nt[3] = {1, 1, 1}, tgt[3][4];
  double w[3][4], dw[3][4], sc[3][4][3], dsc[3][4][3];
  bool odd = false;
  for (int d = 0; d < nd; d++) {
    AxisSupport ax;
    axisSupport(g, b, d, x[d], lp[d], ax);
    nt[d] = 0;
    for (int k = 0; k < ax.count; k++) {
      int i = ax.idx[k], f = -1;
      if (isBSpline(b)) {
        if (i < 0 && fc.fixMask[2 * d] != 0u) { i = -i; f = 2 * d; }
        else if (i > g.n[d] && fc.fixMask[2 * d + 1] != 0u) { i = 2 * g.n[d] - i; f = 2 * d + 1; }
      }
      int j = 0;
      while (j < nt[d] && tgt[d][j] != i) j++;
      if (j == nt[d]) {
        tgt[d][j] = i; w[d][j] = dw[d][j] = 0.0;
        for (int a = 0; a < 3; a++) sc[d][j][a] = dsc[d][j][a] = 0.0;
        nt[d]++;
      }
      w[d][j] += ax.S[k];
      dw[d][j] += ax.dS[k];
      for (int a = 0; a < nd; a++) {
        const double s = (f >= 0 && (fc.fixMask[f] & (1u << a))) ? -1.0 : 1.0;
        odd = odd || s < 0.0;
        sc[d][j][a] += s * ax.S[k];
        dsc[d][j][a] += s * ax.dS[k];
      }
    }
  }
  const int nz = (nd == 3) ? nt[2] : 1;
  for (int kz = 0; kz < nz; kz++)
    for (int ky = 0; ky < nt[1]; ky++)
      for (int kx = 0; kx < nt[0]; kx++) {
        const int kk[3] = {kx, ky, kz};
        int ijk[3] = {tgt[0][kx], tgt[1][ky], (nd == 3) ? tgt[2][kz] : 0};
        oNode.push_back(g.extId(ijk));
        double W = 1.0;
        for (int d = 0; d < nd; d++) W *= w[d][kk[d]];
        oW.push_back(W);
        for (int e = 0; e < nd; e++) {
          double gW = dw[e][kk[e]];
          for (int d = 0; d < nd; d++) if (d != e) gW *= w[d][kk[d]];
          odW.push_back(gW);
        }
        if (odd) {
          for (int a = 0; a < nd; a++) {
            double S = 1.0;
            for (int d = 0; d < nd; d++) S *= sc[d][kk[d]][a];
            oSc.push_back(S);
          }
          for (int a = 0; a < nd; a++)
            for (int e = 0; e < nd; e++) {
              double gS = dsc[e][kk[e]][a];
              for (int d = 0; d < nd; d++) if (d != e) gS *= sc[d][kk[d]][a];
              odSc.push_back(gS);
            }
        }
      }
  return odd;
}

}  // namespace mf_detail

// --------------------------------------------------------------------------- //
//  Engine::advanceMatrixFree — one implicit MPM step via JFNK-GMRES(diag)      //
// --------------------------------------------------------------------------- //
// Returns:
//   0  on convergence + commit + G2P
//  -1  if the step failed BEFORE any commit (nothing changed; caller may cut dt)
//  -2  if a material refused at commit (W17: caller must abort the run)
inline int Engine::advanceMatrixFree(double dt, double lambda, MaterialPoints &mats,
                                     const MFConfig &cfg, const MFStepInput &in,
                                     MFStats &stats, std::string &err)
{
  using Clock = std::chrono::steady_clock;
  const auto tStart = Clock::now();
  stats = MFStats{};

  const int N = P.size(), nd = grid.ndm, nvv = nv(), nn = nd * nd;
  if (N == 0) return 0;
  if (!cfg.quasiStatic && !(dt > 0.0)) {
    err = "matrix-free transient step needs dt > 0";
    return -1;
  }
  if (!bodyForce.empty() && (long)bodyForce.size() != (long)nd * N) {
    err = "particle bodyForce size mismatch; step refused";
    return -1;
  }
  if (!in.pforce.empty() && (long)in.pforce.size() != (long)nd * N) {
    err = "particle pforce size mismatch; step refused";
    return -1;
  }

  // ---- 0. Threading contract (R2-8 / WP-253): bit-identical across thread counts ----
  // Inside OpenSees, threads come from the host's `ladrunoThreads` (`parFor` + `nThreads` +
  // `matThreaded`). Standalone C++ tests without a host `parFor` can still set `cfg.useOpenMP`.
  const bool hostPar = (nThreads > 1 && parFor != nullptr);
  int effThreads = 1;
  if (hostPar) {
    effThreads = nThreads;
  }
#ifdef _OPENMP
  else if (cfg.useOpenMP) {
    effThreads = std::max(1, omp_get_max_threads());
  }
#endif
  const bool useXferPar = (effThreads > 1);
  const bool useMatPar  = useXferPar && (hostPar ? matThreaded : mats.threadSafe());
  lastXferThreads = effThreads;
  lastMatThreads  = useMatPar ? effThreads : 1;
  lastMatFail     = -1;

  auto mfBlocksFor = [&](long n) -> int {
    return useXferPar ? (int)std::min<long>(n, 8L * (long)effThreads) : 1;
  };
  auto mfForBlocks = [&](long n, int nb, auto &&fn) {
    if (n <= 0 || nb <= 0) return;
    if (hostPar) {
      this->forBlocks(n, nb, fn);
      return;
    }
#ifdef _OPENMP
    if (effThreads > 1 && nb > 1) {
      #pragma omp parallel for schedule(static)
      for (int b = 0; b < nb; b++) {
        const long lo = (long)((long long)n * b / nb);
        const long hi = (long)((long long)n * (b + 1) / nb);
        fn(lo, hi, b);
      }
      return;
    }
#endif
    fn(0, n, 0);
  };

  // ---- 1. Frozen step-start supports, active nodes, P2G & O(P) diagonal D_a ---
  const bool bspl = isBSpline(par.basis);
  const bool ghostOn = cfg.ghostGamma >= 0.0;
  const bool renormOn = (cfg.ghostGamma <= -1.5);   // EMPTY_RENORMALIZE = -2.0

  std::vector<long> supStart((size_t)N + 1, 0), rawOddOff(N, -1), rawNode;
  std::vector<double> rawW, rawdW, rawSc, rawdSc;
  std::vector<char> oddP(N, 0);

  if (useXferPar && N >= 2) {
    // WP-298: threaded foldedSupportOddOnly / particleSupport per particle block, concatenated in
    // ascending block order -> bit-identical arrays to serial at every thread count (TSan-clean).
    // Odd-fold arrays (blkSc/blkdSc, rawSc/rawdSc) store ONLY odd-fold particles (B1).
    const int nbS = mfBlocksFor(N);
    std::vector<std::vector<long>>   blkNode(nbS);
    std::vector<std::vector<double>> blkW(nbS), blkdW(nbS), blkSc(nbS), blkdSc(nbS);
    std::vector<int>                 pRawCnt(N, 0);
    std::vector<long>                blkOff((size_t)nbS + 1, 0), blkOddOff((size_t)nbS + 1, 0);
    mfForBlocks(N, nbS, [&](long lo, long hi, int b) {
      const size_t est = (size_t)(hi - lo) * (nd == 3 ? 27 : 9);
      blkNode[b].reserve(est);
      blkW[b].reserve(est);
      blkdW[b].reserve(est * nd);
      for (int p = (int)lo; p < (int)hi; p++) {
        const size_t n0 = blkNode[b].size();
        if (bspl) {
          oddP[p] = mf_detail::foldedSupportOddOnly(grid, par.basis, fc, &P.x[nd * p], &P.lp[nd * p],
                                                    blkNode[b], blkW[b], blkdW[b], blkSc[b], blkdSc[b]) ? 1 : 0;
        } else {
          particleSupport(grid, par.basis, &P.x[nd * p], &P.lp[nd * p],
                          blkNode[b], blkW[b], blkdW[b]);
        }
        pRawCnt[p] = (int)(blkNode[b].size() - n0);
      }
    });
    for (int b = 0; b < nbS; b++) {
      blkOff[b + 1] = blkOff[b] + (long)blkNode[b].size();
      blkOddOff[b + 1] = blkOddOff[b] + (long)(blkSc[b].size() / (size_t)nd);
    }
    const long totRaw = blkOff[nbS];
    const long totRawOdd = blkOddOff[nbS];
    long oddCur = 0;
    for (int p = 0; p < N; p++) {
      supStart[p + 1] = supStart[p] + pRawCnt[p];
      if (oddP[p]) {
        rawOddOff[p] = oddCur;
        oddCur += pRawCnt[p];
      }
    }
    rawNode.resize((size_t)totRaw);
    rawW.resize((size_t)totRaw);
    rawdW.resize((size_t)totRaw * nd);
    if (totRawOdd > 0) {
      rawSc.resize((size_t)totRawOdd * nd);
      rawdSc.resize((size_t)totRawOdd * nn);
    }
    mfForBlocks(nbS, nbS, [&](long bLo, long bHi, int) {
      for (int b = (int)bLo; b < (int)bHi; b++) {
        const size_t off = (size_t)blkOff[b];
        const size_t cnt = blkNode[b].size();
        if (cnt > 0) {
          std::memcpy(&rawNode[off], blkNode[b].data(), cnt * sizeof(long));
          std::memcpy(&rawW[off], blkW[b].data(), cnt * sizeof(double));
          std::memcpy(&rawdW[off * nd], blkdW[b].data(), cnt * nd * sizeof(double));
        }
        const size_t oddCnt = blkSc[b].size() / (size_t)nd;
        if (oddCnt > 0) {
          const size_t oddOff = (size_t)blkOddOff[b];
          std::memcpy(&rawSc[oddOff * nd], blkSc[b].data(), oddCnt * nd * sizeof(double));
          std::memcpy(&rawdSc[oddOff * nn], blkdSc[b].data(), oddCnt * nn * sizeof(double));
        }
      }
    });
  } else {
    rawNode.reserve((size_t)N * (nd == 3 ? 27 : 9));
    rawW.reserve(rawNode.capacity());
    rawdW.reserve(rawNode.capacity() * nd);
    for (int p = 0; p < N; p++) {
      if (bspl) {
        const long oddStart = (long)(rawSc.size() / (size_t)nd);
        if (mf_detail::foldedSupportOddOnly(grid, par.basis, fc, &P.x[nd * p], &P.lp[nd * p],
                                            rawNode, rawW, rawdW, rawSc, rawdSc)) {
          oddP[p] = 1;
          rawOddOff[p] = oddStart;
        }
      } else {
        particleSupport(grid, par.basis, &P.x[nd * p], &P.lp[nd * p], rawNode, rawW, rawdW);
      }
      supStart[p + 1] = (long)rawNode.size();
    }
  }

  // O(1) flat-grid nodal mass & active-node filter (matches Mode A prepareStep bit for bit)
  const long nGrid = grid.numNodes();
  std::vector<double> gridMass((size_t)nGrid, 0.0);
  std::vector<char>   gridTouched((size_t)nGrid, 0);
  double mmax = 0.0;
  for (int p = 0; p < N; p++) {
    if (P.m[p] > mmax) mmax = P.m[p];
    const double mp = P.m[p];
    for (long k = supStart[p]; k < supStart[p + 1]; k++) {
      const long ext = rawNode[k];
      gridMass[(size_t)ext] += rawW[k] * mp;
      gridTouched[(size_t)ext] = 1;
    }
  }
  const double mcut = cfg.massCutoff * mmax;

  // Compact active-node indexing 0..nAct-1 in strictly ascending extId order (read-only below)
  std::vector<char> gridIsAct((size_t)nGrid, 0);
  std::vector<int>  gridToLoc((size_t)nGrid, -1);
  std::vector<long> actExt;
  actExt.reserve((size_t)std::min<long>(nGrid, std::max<long>(64, (long)N * 2)));
  for (long ext = 0; ext < nGrid; ext++) {
    if (!gridTouched[(size_t)ext]) continue;
    const bool act = imageCutoffMass(grid, par.basis, fc, ext, gridMass[(size_t)ext]) > mcut;
    gridIsAct[(size_t)ext] = act ? 1 : 0;
    if (act || ghostOn) {
      gridToLoc[(size_t)ext] = (int)actExt.size();
      actExt.push_back(ext);
    }
  }
  const int nAct = (int)actExt.size();
  const int nDof = nAct * nd;
  stats.nActiveNodes = nAct;

  // Per-particle active filter + optional renormalization (independent per p, TSan-clean)
  std::vector<char> keep(rawNode.size(), 0), inact(rawNode.size(), 0);
  std::vector<int>  pKeepCnt(N, 0);
  auto filterParticle = [&](int p) -> bool {
    int nk = 0;
    for (long k = supStart[p]; k < supStart[p + 1]; k++) {
      const long ext = rawNode[k];
      const bool act = (gridIsAct[(size_t)ext] != 0);
      if (act || ghostOn) {
        keep[k] = 1;
        inact[k] = act ? 0 : 1;
        nk++;
      }
    }
    pKeepCnt[p] = nk;
    if (nk == 0) return false;
    if (renormOn) {
      double sum = 0.0, gsum[3] = {0.0, 0.0, 0.0};
      for (long k = supStart[p]; k < supStart[p + 1]; k++)
        if (keep[k]) {
          sum += rawW[k];
          for (int a = 0; a < nd; a++) gsum[a] += rawdW[nd * k + a];
        }
      if (sum > 0.0) {
        const long kBase = supStart[p];
        const long oddBase = rawOddOff[p];
        for (long k = kBase; k < supStart[p + 1]; k++)
          if (keep[k]) {
            rawW[k] /= sum;
            for (int a = 0; a < nd; a++)
              rawdW[nd * k + a] = (rawdW[nd * k + a] - rawW[k] * gsum[a]) / sum;
            if (oddBase >= 0) {
              const size_t ok = (size_t)(oddBase + (k - kBase));
              for (int c = 0; c < nd; c++) {
                double &sc = rawSc[ok * nd + c];
                sc /= sum;
                for (int a = 0; a < nd; a++)
                  rawdSc[(ok * nd + c) * nd + a] =
                      (rawdSc[(ok * nd + c) * nd + a] - sc * gsum[a]) / sum;
              }
            }
          }
      }
    }
    return true;
  };
  if (useXferPar && N >= 2) {
    const int nbF = mfBlocksFor(N);
    std::vector<int> blkBad(nbF, -1);
    mfForBlocks(N, nbF, [&](long lo, long hi, int b) {
      for (int p = (int)lo; p < (int)hi; p++) {
        if (!filterParticle(p)) { blkBad[b] = p; break; }
      }
    });
    for (int b = 0; b < nbF; b++) {
      if (blkBad[b] >= 0) {
        err = "particle " + std::to_string((long long)P.id[blkBad[b]]) +
              " has no active support node (mass below cutoff everywhere)";
        return -1;
      }
    }
  } else {
    for (int p = 0; p < N; p++) {
      if (!filterParticle(p)) {
        err = "particle " + std::to_string((long long)P.id[p]) +
              " has no active support node (mass below cutoff everywhere)";
        return -1;
      }
    }
  }

  // Per-particle ghost spring = ghostGamma * M_p * V / h^2 (matches LadrunoMPMPattern::mpmGhostSpring)
  std::vector<double> pGhostVal(N, 0.0);
  if (ghostOn) {
    const double invH2 = 1.0 / (grid.h * grid.h);
    if (useMatPar && N >= 2) {
      mfForBlocks(N, mfBlocksFor(N), [&](long lo, long hi, int) {
        for (int p = (int)lo; p < (int)hi; p++) {
          const double Mp = mats.normalModulus(p);
          pGhostVal[p] = cfg.ghostGamma * Mp * P.V[p] * invH2;
        }
      });
      mats.afterParallel();
    } else {
      for (int p = 0; p < N; p++) {
        const double Mp = mats.normalModulus(p);
        pGhostVal[p] = cfg.ghostGamma * Mp * P.V[p] * invH2;
      }
    }
  }

  // Build compact CSR particle support table + compact odd-only pSc/pdSc (B1) + F-bar corner slots
  std::vector<int> pOff((size_t)N + 1, 0);
  std::vector<int> pOddOff(N, -1);
  int totalOddSup = 0;
  for (int p = 0; p < N; p++) {
    pOff[p + 1] = pOff[p] + pKeepCnt[p];
    if (bspl && oddP[p]) {
      pOddOff[p] = totalOddSup;
      totalOddSup += pKeepCnt[p];
    }
  }
  const int totalSup = pOff[N];
  std::vector<int> pLoc((size_t)totalSup);
  std::vector<double> pW((size_t)totalSup), pdW((size_t)totalSup * nd);
  std::vector<double> pGhostK(ghostOn ? (size_t)totalSup : 0);
  std::vector<double> pSc((size_t)totalOddSup * nd), pdSc((size_t)totalOddSup * nn);

  auto fillCSR = [&](long lo, long hi, int) {
    for (int p = (int)lo; p < (int)hi; p++) {
      const long kBase = supStart[p];
      const long srcOddBase = rawOddOff[p];
      int dst = pOff[p];
      int dstOdd = pOddOff[p];
      for (long k = kBase; k < supStart[p + 1]; k++) {
        if (!keep[k]) continue;
        pLoc[dst] = gridToLoc[(size_t)rawNode[k]];
        pW[dst] = rawW[k];
        for (int a = 0; a < nd; a++) pdW[(size_t)dst * nd + a] = rawdW[(size_t)k * nd + a];
        if (ghostOn) pGhostK[dst] = inact[k] ? pGhostVal[p] : 0.0;
        if (dstOdd >= 0) {
          const size_t ok = (size_t)(srcOddBase + (k - kBase));
          const size_t od = (size_t)dstOdd;
          for (int c = 0; c < nd; c++) pSc[od * nd + c] = rawSc[ok * nd + c];
          for (int c = 0; c < nn; c++) pdSc[od * nn + c] = rawdSc[ok * nn + c];
          dstOdd++;
        }
        dst++;
      }
    }
  };
  if (useXferPar && N >= 2) mfForBlocks(N, mfBlocksFor(N), fillCSR);
  else fillCSR(0, N, 0);

  std::vector<int> pCornerOff((size_t)N + 1, 0);
  std::vector<int> pCorners;              // local node indices of cell corners (2^nd per averaged p)
  std::vector<double> pCornerGN;          // Q1 cell-centre gradients (2^nd * nd per averaged p)
  std::vector<unsigned char> alPend(par.antiLocking ? N : 0, 0);
  if (par.antiLocking) {
    const int nc = 1 << nd;
    std::vector<int> tmpLoc((size_t)N * nc, 0);
    std::vector<double> tmpGN((size_t)N * nc * nd, 0.0);
    auto checkCorners = [&](long lo, long hi, int) {
      for (int p = (int)lo; p < (int)hi; p++) {
        long ce[8];
        double gN[8][3];
        const int ncc = cellCorners(grid, &P.x[nd * p], ce, gN);
        bool allOk = true;
        int locC[8];
        for (int c = 0; c < ncc; c++) {
          const long ext = ce[c];
          const int loc = (ext >= 0 && ext < nGrid) ? gridToLoc[(size_t)ext] : -1;
          if (loc < 0 || !gridIsAct[(size_t)ext]) { allOk = false; break; }
          locC[c] = loc;
        }
        if (allOk) {
          alPend[p] = 1;
          for (int c = 0; c < ncc; c++) {
            tmpLoc[(size_t)p * nc + c] = locC[c];
            for (int a = 0; a < nd; a++) tmpGN[((size_t)p * nc + c) * nd + a] = gN[c][a];
          }
        } else {
          alPend[p] = 2;
        }
      }
    };
    if (useXferPar && N >= 2) mfForBlocks(N, mfBlocksFor(N), checkCorners);
    else checkCorners(0, N, 0);
    for (int p = 0; p < N; p++) pCornerOff[p + 1] = pCornerOff[p] + (alPend[p] == 1 ? nc : 0);
    pCorners.resize((size_t)pCornerOff[N]);
    pCornerGN.resize((size_t)pCornerOff[N] * nd);
    auto copyCorners = [&](long lo, long hi, int) {
      for (int p = (int)lo; p < (int)hi; p++) {
        if (alPend[p] != 1) continue;
        const int dst = pCornerOff[p];
        for (int c = 0; c < nc; c++) {
          pCorners[dst + c] = tmpLoc[(size_t)p * nc + c];
          for (int a = 0; a < nd; a++) pCornerGN[(dst + c) * nd + a] = tmpGN[((size_t)p * nc + c) * nd + a];
        }
      }
    };
    if (useXferPar && N >= 2) mfForBlocks(N, mfBlocksFor(N), copyCorners);
    else copyCorners(0, N, 0);
  }

  // Deterministic node -> entry transpose in strictly ascending particle/entry order (built once
  // per step, reused across P2G, every evalResidual, and every tangentMatVec -> bit-identical at
  // every thread count, zero thread-local nDof buffers).
  std::vector<int> supNodePtr(nAct + 1, 0);
  for (int k = 0; k < totalSup; k++) supNodePtr[pLoc[k] + 1]++;
  for (int i = 0; i < nAct; i++) supNodePtr[i + 1] += supNodePtr[i];
  std::vector<int> supNodeEnt(totalSup), supNodeP(totalSup);
  {
    std::vector<int> cur = supNodePtr;
    for (int p = 0; p < N; p++) {
      for (int k = pOff[p]; k < pOff[p + 1]; k++) {
        const int pos = cur[pLoc[k]]++;
        supNodeEnt[pos] = k;
        supNodeP[pos] = p;
      }
    }
  }
  std::vector<int> corNodePtr(nAct + 1, 0), corNodeIdx(pCorners.size());
  if (par.antiLocking && !pCorners.empty()) {
    for (size_t c = 0; c < pCorners.size(); c++) corNodePtr[pCorners[c] + 1]++;
    for (int i = 0; i < nAct; i++) corNodePtr[i + 1] += corNodePtr[i];
    std::vector<int> cur = corNodePtr;
    for (size_t c = 0; c < pCorners.size(); c++) corNodeIdx[cur[pCorners[c]]++] = (int)c;
  }

  // Prescribed / fixed DOF mask & values
  std::vector<char> isFixed(nDof, 0);
  std::vector<double> uPresc(nDof, 0.0), vPresc(nDof, 0.0);

  // Face `fix` conditions (u = 0, v = 0)
  for (int i = 0; i < nAct; i++) {
    int ijk[3];
    grid.extIJK(actExt[i], ijk);
    for (int f = 0; f < 2 * nd; f++) {
      const int d = f / 2;
      const bool on = (f % 2 == 0) ? (ijk[d] <= 0) : (ijk[d] >= grid.n[d]);
      if (!on || fc.fixMask[f] == 0u) continue;
      for (int a = 0; a < nd; a++) {
        if (fc.fixMask[f] & (1u << a)) {
          isFixed[nd * i + a] = 1;
          uPresc[nd * i + a] = 0.0;
          vPresc[nd * i + a] = 0.0;
        }
      }
    }
  }
  // Host-supplied prescribed DOFs (e.g. gridvel), with Mode-A fix/gridvel conflict check
  for (const MFPrescribedDOF &pd : in.prescribed) {
    if (pd.extNode < 0 || pd.extNode >= nGrid || pd.comp < 0 || pd.comp >= nd) continue;
    const int loc = gridToLoc[(size_t)pd.extNode];
    if (loc < 0) continue;
    const int dof = nd * loc + pd.comp;
    const double vWant = cfg.quasiStatic ? 0.0 : pd.velVal;
    if (isFixed[dof]) {
      if (std::fabs(uPresc[dof] - pd.dispVal) > 1e-12 ||
          std::fabs(vPresc[dof] - vWant) > 1e-12) {
        err = "gridvel and another condition (fix face or gridvel) prescribe different values on one active node component";
        return -3;
      }
      continue;
    }
    isFixed[dof] = 1;
    uPresc[dof] = pd.dispVal;
    vPresc[dof] = vWant;
  }

  // P2G: lumped nodal mass, ghost spring sum, unconditioned vHat/aHat (FLIP ref), f_ext,
  // O(P) scalar diagonal D_a, and Phase 1.5 O(P) d x d nodal elastic block-Jacobi B_0.
  std::vector<double> mNode(nAct, 0.0);
  std::vector<double> ghostNode(nAct, 0.0);
  std::vector<double> vHat(nDof, 0.0), aHat(nDof, 0.0);
  std::vector<double> fExt(nDof, 0.0);
  std::vector<double> diagK(nDof, 0.0);
  std::vector<double> blockK0;
  bool haveInitTan = false;
  if (cfg.useBlockJacobi) {
    double Dprobe[36];
    haveInitTan = mats.getInitialTangent(0, Dprobe);
    if (haveInitTan) blockK0.assign((size_t)nAct * nn, 0.0);
  }

  const int nvv2 = nvv * nvv;
  std::vector<double> pCdiag((size_t)N * 6, 0.0);
  std::vector<double> pD0c(haveInitTan ? (size_t)N * nvv2 : 0, 0.0);
  std::vector<char>   pOkD0(N, 0);
  std::vector<double> pBf((size_t)N * nd, 0.0);
  double gravL[3] = {lambda * par.gravity[0], lambda * par.gravity[1], lambda * par.gravity[2]};

  auto prepP2GParticle = [&](int p) {
    const double mp = P.m[p];
    double *cd = &pCdiag[(size_t)6 * p];
    bool okD0 = false;
    if (haveInitTan) {
      double D0m[36] = {0};
      okD0 = mats.getInitialTangent(p, D0m);
      if (okD0) {
        double *D0c = &pD0c[(size_t)nvv2 * p];
        if (par.smallKin) {
          for (int q = 0; q < nvv2; q++) D0c[q] = D0m[q];
        } else if (nd == 3) {
          ladruno_hypo::pushTangent6(&P.R[nn * p], D0m, D0c);
        } else {
          ladruno_hypo::pushTangentPlaneStrain(&P.R[nn * p], D0m, D0c);
        }
        for (int i = 0; i < nvv; i++) cd[i] = std::max(0.0, D0c[nvv * i + i]);
      }
    }
    pOkD0[p] = okD0 ? 1 : 0;
    if (!okD0) mats.elasticDiagonalModuli(p, cd);
    for (int a = 0; a < nd; a++) {
      double bf = mp * (bodyForce.empty() ? gravL[a] : gravL[a] + bodyForce[nd * p + a]);
      if (!in.pforce.empty()) bf += lambda * in.pforce[nd * p + a];
      pBf[(size_t)nd * p + a] = bf;
    }
  };
  if (useMatPar && N >= 2) {
    mfForBlocks(N, mfBlocksFor(N), [&](long lo, long hi, int) {
      for (int p = (int)lo; p < (int)hi; p++) prepP2GParticle(p);
    });
    mats.afterParallel();
  } else {
    QuietSpan quiet(*this);
    if (hostPar && !useMatPar) quiet.begin();
    for (int p = 0; p < N; p++) prepP2GParticle(p);
  }

  // Node-centric P2G gather in ascending particle order (bit-identical across thread counts)
  auto gatherP2G = [&](long lo, long hi, int) {
    for (int loc = (int)lo; loc < (int)hi; loc++) {
      double mSum = 0.0, gSum = 0.0;
      double vh[3] = {0.0, 0.0, 0.0}, ah[3] = {0.0, 0.0, 0.0};
      double fe[3] = {0.0, 0.0, 0.0}, dk[3] = {0.0, 0.0, 0.0};
      double blk[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
      for (int e = supNodePtr[loc]; e < supNodePtr[loc + 1]; e++) {
        const int k = supNodeEnt[e];
        const int p = supNodeP[e];
        const double mp = P.m[p], Vp = P.V[p];
        const double W = pW[k];
        const double gk = ghostOn ? pGhostK[k] : 0.0;
        const int oo = pOddOff[p];
        const bool useOdd = (oo >= 0);
        const size_t ok = useOdd ? (size_t)(oo + (k - pOff[p])) : 0;
        const double *Cdiag = &pCdiag[(size_t)6 * p];
        mSum += W * mp;
        gSum += gk;
        for (int a = 0; a < nd; a++) {
          const double Wa = useOdd ? pSc[ok * nd + a] : W;
          if (!cfg.quasiStatic) {
            vh[a] += Wa * mp * P.v[nd * p + a];
            ah[a] += Wa * mp * P.a[nd * p + a];
          }
          fe[a] += Wa * pBf[(size_t)nd * p + a];
          const double *g = useOdd ? &pdSc[(ok * nd + a) * nd] : &pdW[(size_t)k * nd];
          double dElem = 0.0;
          if (nd == 2) {
            if (a == 0) dElem = Cdiag[0] * g[0] * g[0] + Cdiag[2] * g[1] * g[1];
            else        dElem = Cdiag[2] * g[0] * g[0] + Cdiag[1] * g[1] * g[1];
          } else {
            if (a == 0)      dElem = Cdiag[0] * g[0] * g[0] + Cdiag[3] * g[1] * g[1] + Cdiag[5] * g[2] * g[2];
            else if (a == 1) dElem = Cdiag[3] * g[0] * g[0] + Cdiag[1] * g[1] * g[1] + Cdiag[4] * g[2] * g[2];
            else             dElem = Cdiag[5] * g[0] * g[0] + Cdiag[4] * g[1] * g[1] + Cdiag[2] * g[2] * g[2];
          }
          dk[a] += Vp * dElem + gk;
        }
        if (haveInitTan && pOkD0[p]) {
          const double *g0 = useOdd ? &pdSc[(ok * nd + 0) * nd] : &pdW[(size_t)k * nd];
          const double *g1 = useOdd ? &pdSc[(ok * nd + 1) * nd] : &pdW[(size_t)k * nd];
          const double *g2 = (nd == 3) ? (useOdd ? &pdSc[(ok * nd + 2) * nd] : &pdW[(size_t)k * nd]) : nullptr;
          mf_detail::addNodeBlock(nd, nvv, &pD0c[(size_t)nvv2 * p], g0, g1, g2, Vp, nullptr, false, blk);
        }
      }
      mNode[loc] = mSum;
      ghostNode[loc] = gSum;
      for (int a = 0; a < nd; a++) {
        vHat[nd * loc + a] = vh[a];
        aHat[nd * loc + a] = ah[a];
        fExt[nd * loc + a] = fe[a];
        diagK[nd * loc + a] = dk[a];
      }
      if (haveInitTan) {
        for (int q = 0; q < nn; q++) blockK0[(size_t)nn * loc + q] = blk[q];
      }
    }
  };
  if (useXferPar && nAct >= 16) mfForBlocks(nAct, mfBlocksFor(nAct), gatherP2G);
  else gatherP2G(0, nAct, 0);

  for (int i = 0; i < nAct; i++) {
    const double mi = mNode[i];
    if (mi > 0.0 && !cfg.quasiStatic) {
      for (int a = 0; a < nd; a++) {
        vHat[nd * i + a] /= mi;
        aHat[nd * i + a] /= mi;
      }
    }
  }
  // WP-232i B6: on a B-spline grid, fix-face nodes project fixed components to 0
  if (bspl && !cfg.quasiStatic) {
    for (int i = 0; i < nAct; i++) {
      int ijk[3];
      grid.extIJK(actExt[i], ijk);
      for (int d = 0; d < nd; d++) {
        unsigned m = 0u;
        if (ijk[d] == 0) m |= fc.fixMask[2 * d];
        if (ijk[d] == grid.n[d]) m |= fc.fixMask[2 * d + 1];
        for (int a = 0; a < nd; a++)
          if (m & (1u << a)) { vHat[nd * i + a] = 0.0; aHat[nd * i + a] = 0.0; }
      }
    }
  }

  // Conditioned step-start nodal v0, a0 (matching Mode A prepareStep lines 964-981)
  std::vector<double> v0 = vHat, a0 = aHat;
  for (int dof = 0; dof < nDof; dof++) {
    if (isFixed[dof]) {
      v0[dof] = vPresc[dof];
      a0[dof] = 0.0;
    }
  }

  // Newmark coefficients (exact OpenSees Newmark formulas for u_n = 0)
  const double c1 = cfg.quasiStatic ? 0.0 : 1.0 / (cfg.newmarkBeta * dt * dt);
  const double c2 = cfg.quasiStatic ? 0.0 : 1.0 / (cfg.newmarkBeta * dt);
  const double c3 = cfg.quasiStatic ? 0.0 : (0.5 / cfg.newmarkBeta - 1.0);
  const double d1 = cfg.quasiStatic ? 0.0 : cfg.newmarkGamma / (cfg.newmarkBeta * dt);
  const double d2 = cfg.quasiStatic ? 0.0 : (1.0 - cfg.newmarkGamma / cfg.newmarkBeta);
  const double d3 = cfg.quasiStatic ? 0.0 : dt * (1.0 - 0.5 * cfg.newmarkGamma / cfg.newmarkBeta);

  // Add inertial + Rayleigh alphaM diagonal to D_a & build D^{-1} + d x d block-Jacobi B_0^{-1}
  std::vector<double> diagInv(nDof, 0.0);
  const double inertDiagFac = cfg.quasiStatic ? 0.0 : (c1 + cfg.rayAlphaM * d1);
  for (int i = 0; i < nAct; i++) {
    for (int a = 0; a < nd; a++) {
      const int dof = nd * i + a;
      diagK[dof] += mNode[i] * inertDiagFac;
      if (!isFixed[dof]) {
        diagInv[dof] = (diagK[dof] > 1e-18) ? (1.0 / diagK[dof]) : 1.0;
      }
    }
  }

  std::vector<double> blockInv0, blockInv;
  const bool useBlockPrecond = cfg.useBlockJacobi && haveInitTan;
  if (useBlockPrecond) {
    blockInv0.assign((size_t)nAct * nn, 0.0);
    for (int i = 0; i < nAct; i++) {
      const double addDiag = ghostNode[i] + mNode[i] * inertDiagFac;
      for (int a = 0; a < nd; a++) blockK0[(size_t)nn * i + nd * a + a] += addDiag;
      mf_detail::invertNodeBlock(nd, &blockK0[(size_t)nn * i], &isFixed[nd * i],
                                 nullptr, &diagInv[nd * i], &blockInv0[(size_t)nn * i]);
    }
    blockInv = blockInv0;
  }

  const auto tP2G = Clock::now();
  stats.wallP2GS = std::chrono::duration<double>(tP2G - tStart).count();

  // Committed-trial, Phase 1.5 linearization, and deterministic gather scratch
  std::vector<double> trF, trR, trV, trEps, trSigHat, trSig;
  std::vector<double> linFi, linSg, linDc, linCornerGHat;
  std::vector<double> fStaticLast(nDof, 0.0);
  std::vector<double> resPflux((size_t)9 * N, 0.0), tanPflux((size_t)9 * N, 0.0);
  std::vector<double> resCornerF(pCorners.size() * nd, 0.0), tanCornerF(pCorners.size() * nd, 0.0);
  std::vector<double> fIntBuf(nDof, 0.0), fLinBuf(nDof, 0.0);

  bool hasExactTan = false;
  if (cfg.useExactTangent) {
    double Dprobe[36];
    hasExactTan = mats.getTangent(0, Dprobe);
  }

  // Shared deterministic node-centric force gather (ascending particle/entry order -> bit-identical
  // across 1, 2, 4, 8, 24 threads; zero thread-local nDof buffers).
  auto gatherNodalForce = [&](const std::vector<double> &pFlux,
                              const std::vector<double> &pCornerF,
                              std::vector<double> &fOut) {
    auto body = [&](long lo, long hi, int) {
      for (int loc = (int)lo; loc < (int)hi; loc++) {
        double sNode[3] = {0.0, 0.0, 0.0};
        for (int e = supNodePtr[loc]; e < supNodePtr[loc + 1]; e++) {
          const int k = supNodeEnt[e];
          const int p = supNodeP[e];
          const double *Pf = &pFlux[(size_t)9 * p];
          const int oo = pOddOff[p];
          if (oo < 0) {
            const double *dw = &pdW[(size_t)k * nd];
            for (int i = 0; i < nd; i++) {
              double s = 0.0;
              for (int K = 0; K < nd; K++) s += Pf[3 * i + K] * dw[K];
              sNode[i] += s;
            }
          } else {
            const size_t ok = (size_t)(oo + (k - pOff[p]));
            for (int i = 0; i < nd; i++) {
              const double *dsi = &pdSc[(ok * nd + i) * nd];
              double s = 0.0;
              for (int K = 0; K < nd; K++) s += Pf[3 * i + K] * dsi[K];
              sNode[i] += s;
            }
          }
        }
        if (par.antiLocking && !pCorners.empty()) {
          for (int e = corNodePtr[loc]; e < corNodePtr[loc + 1]; e++) {
            const int cIdx = corNodeIdx[e];
            for (int i = 0; i < nd; i++) sNode[i] += pCornerF[(size_t)nd * cIdx + i];
          }
        }
        for (int i = 0; i < nd; i++) fOut[nd * loc + i] = sNode[i];
      }
    };
    if (useXferPar && nAct >= 16) mfForBlocks(nAct, mfBlocksFor(nAct), body);
    else body(0, nAct, 0);
  };

  // ---- 2. Stateless residual evaluator g(u) (exact Mode-A physics) -----------
  // Returns 0 on success, < 0 on trial refusal (det <= 0, grid exit, material refusal).
  // Under threads (R2-8(e)), reports the exact lowest failing particle index via lastMatFail.
  auto evalResidual = [&](const std::vector<double> &uIn, std::vector<double> &gOut,
                          bool saveTrial) -> int {
    const auto tR0 = Clock::now();
    stats.resEvals++;
    lastMatFail = -1;
    std::vector<double> u(nDof);
    for (int dof = 0; dof < nDof; dof++) u[dof] = isFixed[dof] ? uPresc[dof] : uIn[dof];

    if (saveTrial) {
      trF.resize((size_t)N * nn);
      trR.resize((size_t)N * nn);
      trV.resize(N);
      trEps.resize((size_t)N * nvv);
      trSigHat.resize((size_t)N * nvv);
      trSig.resize((size_t)N * nvv);
      if (hasExactTan) {
        linFi.resize((size_t)N * nn);
        linSg.resize((size_t)N * 9);
        if (par.antiLocking) linCornerGHat.resize(pCorners.size() * nd);
      }
    }

    auto evalOneParticle = [&](int p) -> int {
      const int k0 = pOff[p], k1 = pOff[p + 1];
      const int oo = pOddOff[p];
      const bool useOdd = (oo >= 0);

      // F_rel = I + sum u_a (x) grad S_a
      double Frel[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
      for (int a = 0; a < nd; a++)
        for (int c = 0; c < nd; c++) {
          double s = (a == c) ? 1.0 : 0.0;
          if (!useOdd) {
            for (int k = k0; k < k1; k++)
              s += u[nd * pLoc[k] + a] * pdW[(size_t)k * nd + c];
          } else {
            for (int k = k0; k < k1; k++) {
              const size_t ok = (size_t)(oo + (k - k0));
              s += u[nd * pLoc[k] + a] * pdSc[(ok * nd + a) * nd + c];
            }
          }
          Frel[nd * a + c] = s;
        }

      double Fuse[9];
      for (int i = 0; i < nn; i++) Fuse[i] = Frel[i];

      // Optional F-bar anti-locking (J1, J9, C1)
      const bool avg = par.antiLocking && alPend[p] == 1;
      double gHat[24];   // max 8 corners * 3
      const int nc = 1 << nd;
      const int c0 = avg ? pCornerOff[p] : 0;
      if (avg) {
        double Fc[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
        for (int a = 0; a < nd; a++)
          for (int c = 0; c < nd; c++) {
            double s = (a == c) ? 1.0 : 0.0;
            for (int q = 0; q < nc; q++)
              s += u[nd * pCorners[c0 + q] + a] * pCornerGN[(c0 + q) * nd + c];
            Fc[nd * a + c] = s;
          }
        if (fbarIncrement(nd, Frel, Fc, Fuse) != 0) return -2;
        double Fci[9];
        if (nd == 3) {
          if (!(ladruno_hypo::inv3(Fc, Fci) > 0.0)) return -2;
        } else {
          const double Jc = Fc[0] * Fc[3] - Fc[1] * Fc[2];
          if (!(Jc > 0.0)) return -2;
          Fci[0] = Fc[3] / Jc;  Fci[1] = -Fc[1] / Jc;
          Fci[2] = -Fc[2] / Jc; Fci[3] = Fc[0] / Jc;
        }
        for (int q = 0; q < nc; q++)
          for (int j = 0; j < nd; j++) {
            double s = 0.0;
            for (int L = 0; L < nd; L++) s += pCornerGN[(c0 + q) * nd + L] * Fci[nd * L + j];
            gHat[nd * q + j] = s;
          }
      }

      const double *Fn = &P.F[nn * p];
      double F1[9], R1[9], deps[6], J = 1.0;
      for (int a = 0; a < nd; a++)
        for (int c = 0; c < nd; c++) {
          double s = 0.0;
          for (int e = 0; e < nd; e++) s += Fuse[nd * a + e] * Fn[nd * e + c];
          F1[nd * a + c] = s;
        }

      int kst = 0;
      if (par.smallKin) {
        kst = smallIncrement(nd, Fuse, deps, R1) ? 0 : -1;
        J = 1.0;
      } else {
        kst = (nd == 3) ? ladruno_hypo::hypoIncrementFromF(Fn, F1, deps, R1, &J)
                        : ladruno_hypo::hypoIncrementFromFPlaneStrain(Fn, F1, deps, R1, &J);
      }
      if (kst != 0) return -2;

      // Trial centre admissibility (A7)
      double xT[3] = {0.0, 0.0, 0.0};
      for (int a = 0; a < nd; a++) {
        double s = P.x[nd * p + a];
        for (int k = k0; k < k1; k++) {
          const double Sk = useOdd ? pSc[(size_t)(oo + (k - k0)) * nd + a] : pW[k];
          s += Sk * u[nd * pLoc[k] + a];
        }
        xT[a] = s;
        if (!admissibleAxis(grid, par.basis, a, xT[a], P.lp[nd * p + a])) return -3;
      }

      double epsT[6], sigMat[6], sigHatT[6], sigT[6];
      for (int i = 0; i < nvv; i++) epsT[i] = P.eps[nvv * p + i] + deps[i];
      if (mats.setTrialStrain(p, epsT, sigMat) < 0) return -4;
      for (int i = 0; i < nvv; i++) sigHatT[i] = P.sig0[nvv * p + i] + sigMat[i];
      if (par.smallKin) {
        for (int i = 0; i < nvv; i++) sigT[i] = sigHatT[i];
      } else if (nd == 3) {
        ladruno_hypo::pushStress6(R1, sigHatT, sigT);
      } else {
        ladruno_hypo::pushStressPlaneStrain(R1, sigHatT, sigT);
      }

      const double vol = J * P.V0[p];
      if (saveTrial) {
        for (int i = 0; i < nn; i++) { trF[nn * p + i] = F1[i]; trR[nn * p + i] = R1[i]; }
        trV[p] = vol;
        for (int i = 0; i < nvv; i++) {
          trEps[nvv * p + i] = epsT[i];
          trSigHat[nvv * p + i] = sigHatT[i];
          trSig[nvv * p + i] = sigT[i];
        }
      }

      // Spatial gradients g_a = grad S_a . F_rel^{-1}
      double Fi[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
      if (par.smallKin) {
        for (int a = 0; a < nd; a++) Fi[nd * a + a] = 1.0;
      } else if (nd == 3) {
        if (!(ladruno_hypo::inv3(Frel, Fi) > 0.0)) return -2;
      } else {
        const double det = Frel[0] * Frel[3] - Frel[1] * Frel[2];
        if (!(det > 0.0)) return -2;
        Fi[0] = Frel[3] / det;  Fi[1] = -Frel[1] / det;
        Fi[2] = -Frel[2] / det; Fi[3] = Frel[0] / det;
      }

      double sg[9];
      mf_detail::voigtToTensor3x3(nd, sigT, sg);
      if (saveTrial && hasExactTan) {
        for (int i = 0; i < nn; i++) linFi[(size_t)nn * p + i] = Fi[i];
        for (int i = 0; i < 9; i++)  linSg[(size_t)9 * p + i] = sg[i];
        if (avg) {
          for (int q = 0; q < nc; q++)
            for (int j = 0; j < nd; j++)
              linCornerGHat[(size_t)(c0 + q) * nd + j] = gHat[nd * q + j];
        }
      }
      double pbar = 0.0;
      if (avg) {
        for (int i = 0; i < nd; i++) pbar += sg[3 * i + i];
        pbar /= nd;
      }

      // Pull back P_flux = vol * (sg - pbar*I) * Fi^T once per particle for node-centric gather
      double *Pf = &resPflux[(size_t)9 * p];
      if (LADRUNO_MUTATE_MPM == MUT_ZERO) {
        for (int q = 0; q < 9; q++) Pf[q] = 0.0;
        if (avg) {
          for (int q = 0; q < nc; q++)
            for (int i = 0; i < nd; i++) resCornerF[(size_t)(c0 + q) * nd + i] = 0.0;
        }
      } else {
        for (int i = 0; i < nd; i++) {
          for (int K = 0; K < nd; K++) {
            double s = 0.0;
            if (par.smallKin) {
              s = sg[3 * i + K] - ((avg && i == K) ? pbar : 0.0);
            } else {
              for (int j = 0; j < nd; j++) {
                const double sij = sg[3 * i + j] - ((avg && i == j) ? pbar : 0.0);
                s += sij * Fi[nd * K + j];
              }
            }
            Pf[3 * i + K] = vol * s;
          }
        }
        if (avg) {
          for (int q = 0; q < nc; q++)
            for (int i = 0; i < nd; i++)
              resCornerF[(size_t)(c0 + q) * nd + i] = vol * pbar * gHat[nd * q + i];
        }
      }
      return 0;
    };

    if (useMatPar && N >= 2) {
      const int nbP = mfBlocksFor(N);
      std::vector<int> blkFailP(nbP, -1), blkFailCode(nbP, 0);
      std::atomic<int> minFailP{N};
      mfForBlocks(N, nbP, [&](long lo, long hi, int b) {
        for (int p = (int)lo; p < (int)hi; p++) {
          if (p >= minFailP.load(std::memory_order_relaxed)) break;
          const int rc = evalOneParticle(p);
          if (rc != 0) {
            blkFailP[b] = p;
            blkFailCode[b] = rc;
            int cur = minFailP.load(std::memory_order_relaxed);
            while (p < cur && !minFailP.compare_exchange_weak(cur, p, std::memory_order_relaxed)) {}
            break;
          }
        }
      });
      mats.afterParallel();
      int pf = -1, pCode = 0;
      for (int b = 0; b < nbP; b++) {
        if (blkFailP[b] >= 0) { pf = blkFailP[b]; pCode = blkFailCode[b]; break; }
      }
      if (pf >= 0) {
        if (pCode == -4) lastMatFail = pf;
        stats.wallResS += std::chrono::duration<double>(Clock::now() - tR0).count();
        return pCode;
      }
    } else {
      QuietSpan quiet(*this);
      if (hostPar && !useMatPar) quiet.begin();
      for (int p = 0; p < N; p++) {
        const int rc = evalOneParticle(p);
        if (rc != 0) {
          if (rc == -4) lastMatFail = p;
          stats.wallResS += std::chrono::duration<double>(Clock::now() - tR0).count();
          return rc;
        }
      }
    }

    gatherNodalForce(resPflux, resCornerF, fIntBuf);

    // Combine fInt + ghost - fExt + inertia + Rayleigh alphaM; save pure internal stress force (for condForce)
    gOut.resize(nDof);
    for (int i = 0; i < nAct; i++) {
      const double mi = mNode[i];
      const double gi = ghostNode[i];
      for (int a = 0; a < nd; a++) {
        const int dof = nd * i + a;
        const double fStat = fIntBuf[dof] + gi * u[dof] - fExt[dof];
        if (saveTrial) fStaticLast[dof] = fIntBuf[dof];
        double fInert = 0.0;
        if (!cfg.quasiStatic) {
          const double acc = c1 * u[dof] - c2 * v0[dof] - c3 * a0[dof];
          const double vel = d1 * u[dof] + d2 * v0[dof] + d3 * a0[dof];
          fInert = mi * (acc + cfg.rayAlphaM * vel);
        }
        gOut[dof] = isFixed[dof] ? 0.0 : (fStat + fInert);
      }
    }
    stats.wallResS += std::chrono::duration<double>(Clock::now() - tR0).count();
    return 0;
  };

  // ---- 2b. Phase 1.5: Linearization cache + O(P*n_s) consistent tangent J*v ---
  // Reads mats.getTangent(p) from the ALREADY-evaluated trial state at u (zero extra
  // setTrialStrain calls!) and pushes forward to spatial Dc.
  auto buildLinearization = [&]() -> bool {
    if (!hasExactTan) return false;
    linDc.resize((size_t)N * nvv2);
    auto oneTan = [&](int p) -> bool {
      double Dmat[36] = {0};
      if (!mats.getTangent(p, Dmat)) return false;
      double *Dc = &linDc[(size_t)nvv2 * p];
      if (par.smallKin) {
        for (int q = 0; q < nvv2; q++) Dc[q] = Dmat[q];
      } else if (nd == 3) {
        ladruno_hypo::pushTangent6(&trR[(size_t)nn * p], Dmat, Dc);
      } else {
        ladruno_hypo::pushTangentPlaneStrain(&trR[(size_t)nn * p], Dmat, Dc);
      }
      return true;
    };
    if (useMatPar && N >= 2) {
      const int nbP = mfBlocksFor(N);
      std::vector<char> blkOk(nbP, 1);
      mfForBlocks(N, nbP, [&](long lo, long hi, int b) {
        for (int p = (int)lo; p < (int)hi; p++)
          if (!oneTan(p)) { blkOk[b] = 0; break; }
      });
      mats.afterParallel();
      for (int b = 0; b < nbP; b++) if (!blkOk[b]) return false;
      return true;
    }
    QuietSpan quiet(*this);
    if (hostPar && !useMatPar) quiet.begin();
    for (int p = 0; p < N; p++) if (!oneTan(p)) return false;
    return true;
  };

  // Consistent-to-first-order O(P * n_s) matrix-free tangent matvec (exact for smallKin,
  // O(||F_rel - I||)-consistent for finite-step hypo per R2-5 Taylor test):
  // material B^T D_c B + spatial hypo geometric stress + F-bar tangent + ghost + inertia.
  // Reads ONLY flat arrays (zero NDMaterial calls!), so threading is always safe and bit-identical.
  auto tangentMatVec = [&](const std::vector<double> &vIn, std::vector<double> &Jv) -> bool {
    const auto tM0 = Clock::now();
    stats.matVecs++;
    const int nc = 1 << nd;

    auto matVecOneParticle = [&](int p) {
      double *Pf = &tanPflux[(size_t)9 * p];
      const bool avg = par.antiLocking && alPend[p] == 1;
      if (LADRUNO_MUTATE_MPM == MUT_ZERO) {
        for (int q = 0; q < 9; q++) Pf[q] = 0.0;
        if (avg) {
          const int c0 = pCornerOff[p];
          for (int q = 0; q < nc; q++)
            for (int i = 0; i < nd; i++) tanCornerF[(size_t)(c0 + q) * nd + i] = 0.0;
        }
        return;
      }
      const int k0 = pOff[p], k1 = pOff[p + 1];
      const int oo = pOddOff[p];
      const bool useOdd = (oo >= 0);
      const double vol = trV[p];
      const double *Dc = &linDc[(size_t)nvv2 * p];
      const double *sg = &linSg[(size_t)9 * p];
      const double *Fi = &linFi[(size_t)nn * p];

      // 1. Gather spatial displacement gradient L_{ij} = sum_a v_{ai} g_{ai, j}
      double L[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
      if (!useOdd) {
        if (par.smallKin) {
          for (int k = k0; k < k1; k++) {
            const int base = nd * pLoc[k];
            const double *dw = &pdW[(size_t)k * nd];
            for (int i = 0; i < nd; i++) {
              const double vi = isFixed[base + i] ? 0.0 : vIn[base + i];
              for (int j = 0; j < nd; j++) L[3 * i + j] += vi * dw[j];
            }
          }
        } else {
          double L0[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
          for (int k = k0; k < k1; k++) {
            const int base = nd * pLoc[k];
            const double *dw = &pdW[(size_t)k * nd];
            for (int i = 0; i < nd; i++) {
              const double vi = isFixed[base + i] ? 0.0 : vIn[base + i];
              for (int K = 0; K < nd; K++) L0[3 * i + K] += vi * dw[K];
            }
          }
          for (int i = 0; i < nd; i++)
            for (int j = 0; j < nd; j++) {
              double s = 0.0;
              for (int K = 0; K < nd; K++) s += L0[3 * i + K] * Fi[nd * K + j];
              L[3 * i + j] = s;
            }
        }
      } else {
        for (int k = k0; k < k1; k++) {
          const int base = nd * pLoc[k];
          const size_t ok = (size_t)(oo + (k - k0));
          for (int i = 0; i < nd; i++) {
            const double vi = isFixed[base + i] ? 0.0 : vIn[base + i];
            const double *dsi = &pdSc[(ok * nd + i) * nd];
            if (par.smallKin) {
              for (int j = 0; j < nd; j++) L[3 * i + j] += vi * dsi[j];
            } else {
              for (int j = 0; j < nd; j++) {
                double gij = 0.0;
                for (int K = 0; K < nd; K++) gij += dsi[K] * Fi[nd * K + j];
                L[3 * i + j] += vi * gij;
              }
            }
          }
        }
      }

      // 2. Symmetric Voigt strain rate e_v = B * v and constitutive response s_v = D_c * e_v
      double ev[6] = {0, 0, 0, 0, 0, 0};
      if (nd == 3) {
        ev[0] = L[0]; ev[1] = L[4]; ev[2] = L[8];
        ev[3] = L[1] + L[3];
        ev[4] = L[5] + L[7];
        ev[5] = L[2] + L[6];
      } else {
        ev[0] = L[0]; ev[1] = L[4];
        ev[2] = L[1] + L[3];
      }
      double sv[6] = {0, 0, 0, 0, 0, 0};
      for (int r = 0; r < nvv; r++) {
        double s = 0.0;
        for (int c = 0; c < nvv; c++) s += Dc[nvv * r + c] * ev[c];
        sv[r] = s;
      }
      double Stilde[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
      mf_detail::voigtToTensor3x3(nd, sv, Stilde);

      // 3. Consistent-to-first-order spatial hypo-kernel geometric stress derivative:
      //    d(J*sigma*g_a) = J * [ D_c:sym(L) + tr(L)*sigma - sigma*L^T + Omega*sigma - sigma*Omega ] * g_a
      if (!par.smallKin) {
        double trLGeo = 0.0;
        for (int i = 0; i < nd; i++) trLGeo += L[3 * i + i];
        double W[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
        for (int i = 0; i < nd; i++)
          for (int j = 0; j < nd; j++) W[3 * i + j] = 0.5 * (L[3 * i + j] - L[3 * j + i]);
        for (int i = 0; i < nd; i++)
          for (int j = 0; j < nd; j++) {
            double s = trLGeo * sg[3 * i + j];
            for (int l = 0; l < nd; l++) {
              s += W[3 * i + l] * sg[3 * l + j]
                 - sg[3 * i + l] * W[3 * l + j]
                 - sg[3 * i + l] * L[3 * j + l];
            }
            Stilde[3 * i + j] += s;
          }
      }

      // 4. F-bar anti-locking tangent (matches LadrunoMPMPoint::addFbarTangent in O(n_s))
      if (avg) {
        const int c0 = pCornerOff[p];
        double Lhat[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
        for (int q = 0; q < nc; q++) {
          const int base = nd * pCorners[c0 + q];
          const double *gh = &linCornerGHat[(size_t)(c0 + q) * nd];
          for (int i = 0; i < nd; i++) {
            const double vi = isFixed[base + i] ? 0.0 : vIn[base + i];
            for (int j = 0; j < nd; j++) Lhat[3 * i + j] += vi * gh[j];
          }
        }
        double Qv[6] = {0}, Q[9] = {0}, qv[6] = {0}, sScal = 0.0, pbar = 0.0;
        for (int r = 0; r < nvv; r++) {
          double t = 0.0;
          for (int c = 0; c < nd; c++) t += Dc[nvv * r + c];
          Qv[r] = t;
        }
        for (int c = 0; c < nvv; c++) {
          double t = 0.0;
          for (int r = 0; r < nd; r++) t += Dc[nvv * r + c];
          qv[c] = t / nd;
        }
        for (int c = 0; c < nd; c++) sScal += qv[c];
        sScal /= nd;
        mf_detail::voigtToTensor3x3(nd, Qv, Q);
        for (int k = 0; k < 9; k++) Q[k] = (Q[k] + 2.0 * sg[k]) / nd;
        for (int i = 0; i < nd; i++) pbar += sg[3 * i + i];
        pbar /= nd;

        double trL = 0.0, trLh = 0.0;
        for (int i = 0; i < nd; i++) { trL += L[3 * i + i]; trLh += Lhat[3 * i + i]; }
        const double alphaD = trLh - trL;

        double qDotEv = 0.0;
        for (int c = 0; c < nvv; c++) qDotEv += qv[c] * ev[c];
        double LdotSig = 0.0;
        for (int k = 0; k < nd; k++)
          for (int m = 0; m < nd; m++) LdotSig += L[3 * k + m] * sg[3 * m + k];
        const double betaOverV = qDotEv + (2.0 / nd) * LdotSig + (sScal + 2.0 * pbar / nd) * alphaD;
        const double betaRow = vol * betaOverV;

        for (int i = 0; i < nd; i++) {
          for (int j = 0; j < nd; j++) {
            Stilde[3 * i + j] += alphaD * Q[3 * i + j];
            if (pbar != 0.0) Stilde[3 * i + j] += pbar * L[3 * j + i];
          }
          Stilde[3 * i + i] -= betaOverV;
        }
        for (int q = 0; q < nc; q++) {
          const double *gh = &linCornerGHat[(size_t)(c0 + q) * nd];
          for (int i = 0; i < nd; i++) {
            double fc = betaRow * gh[i];
            if (pbar != 0.0) {
              double t = 0.0;
              for (int k = 0; k < nd; k++) t += Lhat[3 * k + i] * gh[k];
              fc -= vol * pbar * t;
            }
            tanCornerF[(size_t)(c0 + q) * nd + i] = fc;
          }
        }
      }

      // 5. Pull back P_tilde = vol * Stilde * Fi^T once per particle for deterministic gather
      if (par.smallKin) {
        for (int i = 0; i < nd; i++)
          for (int K = 0; K < nd; K++) Pf[3 * i + K] = vol * Stilde[3 * i + K];
      } else {
        for (int i = 0; i < nd; i++)
          for (int K = 0; K < nd; K++) {
            double s = 0.0;
            for (int j = 0; j < nd; j++) s += Stilde[3 * i + j] * Fi[nd * K + j];
            Pf[3 * i + K] = vol * s;
          }
      }
    };

    if (useXferPar && N >= 2) {
      mfForBlocks(N, mfBlocksFor(N), [&](long lo, long hi, int) {
        for (int p = (int)lo; p < (int)hi; p++) matVecOneParticle(p);
      });
    } else {
      for (int p = 0; p < N; p++) matVecOneParticle(p);
    }

    gatherNodalForce(tanPflux, tanCornerF, fLinBuf);

    Jv.resize(nDof);
    for (int i = 0; i < nAct; i++) {
      const double diagNodal = ghostNode[i] + mNode[i] * inertDiagFac;
      for (int a = 0; a < nd; a++) {
        const int dof = nd * i + a;
        Jv[dof] = isFixed[dof] ? 0.0 : (fLinBuf[dof] + diagNodal * vIn[dof]);
      }
    }
    stats.wallMatVecS += std::chrono::duration<double>(Clock::now() - tM0).count();
    return true;
  };

  // Right preconditioner application: d x d nodal block-Jacobi (or scalar diagonal)
  auto applyPrecond = [&](const std::vector<double> &vIn, std::vector<double> &zOut) {
    if (useBlockPrecond) {
      for (int i = 0; i < nAct; i++) {
        const double *Binv = &blockInv[(size_t)nn * i];
        const double *vi = &vIn[nd * i];
        double *zi = &zOut[nd * i];
        for (int a = 0; a < nd; a++) {
          double s = 0.0;
          for (int b = 0; b < nd; b++) s += Binv[nd * a + b] * vi[b];
          zi[a] = s;
        }
      }
    } else {
      for (int dof = 0; dof < nDof; dof++) zOut[dof] = diagInv[dof] * vIn[dof];
    }
  };

  // ---- 3. Matrix-Free Inexact Newton + Restarted Right-Preconditioned GMRES ---
  std::vector<double> u(nDof, 0.0);
  for (int dof = 0; dof < nDof; dof++)
    if (isFixed[dof]) u[dof] = uPresc[dof];

  std::vector<double> g(nDof, 0.0);
  if (evalResidual(u, g, /*saveTrial=*/hasExactTan) != 0) {
    for (int p = 0; p < N; p++) mats.revertToLastCommit(p);
    err = "matrix-free initial trial evaluation refused (det<=0, grid exit, or material refusal)";
    return -1;
  }
  bool trialMatchesU = hasExactTan;

  const double r0 = mf_detail::vecNorm(g);
  double rCur = r0;
  stats.initRes = r0;
  // Unit-invariant force scale from initial residual and external nodal forces
  const double fExtNorm = mf_detail::vecNorm(fExt);
  const double fScale = std::max(r0, std::max(fExtNorm, 1e-12));
  const double targetRes = std::max(cfg.tol * fScale, cfg.absTol);

  bool converged = (rCur <= targetRes);
  std::vector<double> uPert(nDof), gPert(nDof), du(nDof), uTry(nDof), gTry(nDof);
  bool stepUseTan = hasExactTan;
  int slowTanCount = 0;

  for (int outer = 0; outer < cfg.maxNewton && !converged; outer++) {
    stats.newtonIters++;
    const double uNorm = mf_detail::vecNorm(u);
    const double rPrev = rCur;

    // Finite-difference JVP fallback/cross-check: J(u) v ≈ (g(u + eps*v) - g(u)) / eps
    auto fdJvp = [&](const std::vector<double> &v, std::vector<double> &Jv) -> bool {
      trialMatchesU = false;
      const double vn = mf_detail::vecNorm(v);
      if (!(vn > 1e-30)) { Jv.assign(nDof, 0.0); return true; }
      double eps = 1e-7 * (1.0 + uNorm) / vn;
      for (int tries = 0; tries < 5; tries++) {
        for (int dof = 0; dof < nDof; dof++)
          uPert[dof] = isFixed[dof] ? uPresc[dof] : (u[dof] + eps * v[dof]);
        if (evalResidual(uPert, gPert, false) == 0) {
          Jv.resize(nDof);
          const double invE = 1.0 / eps;
          for (int dof = 0; dof < nDof; dof++)
            Jv[dof] = isFixed[dof] ? 0.0 : (gPert[dof] - g[dof]) * invE;
          return true;
        }
        eps *= 0.2;
      }
      return false;
    };

    // Eisenstat-Walker forcing term
    const double relCur = rCur / std::max(r0, 1e-30);
    double eta = std::min(cfg.linTol, 0.5 * relCur);
    eta = std::max(eta, 0.2 * (targetRes / std::max(rCur, 1e-30)));
    eta = std::min(eta, 0.5);
    const double targetLin = eta * rCur;

    // Solve J(u) du = -g via right-preconditioned restarted GMRES(m)
    auto solveLinear = [&](bool useTan) -> bool {
      if (useTan) {
        if (!trialMatchesU) {
          if (evalResidual(u, g, /*saveTrial=*/true) != 0) return false;
          trialMatchesU = true;
        }
        if (!buildLinearization()) return false;
      }
      du.assign(nDof, 0.0);
      std::vector<double> rLin(nDof);
      for (int dof = 0; dof < nDof; dof++) rLin[dof] = -g[dof];
      double linNorm = rCur;
      bool jvpFailed = false;

      const int mMax = std::max(1, std::min(cfg.gmresRestart, nDof));
      for (int rst = 0; rst < cfg.maxRestarts && linNorm > targetLin && !jvpFailed; rst++) {
        std::vector<std::vector<double>> V(mMax + 1, std::vector<double>(nDof, 0.0));
        std::vector<std::vector<double>> Z(mMax, std::vector<double>(nDof, 0.0));
        std::vector<double> H((size_t)(mMax + 1) * mMax, 0.0);
        std::vector<double> cs(mMax, 0.0), sn(mMax, 0.0), e1(mMax + 1, 0.0);

        for (int dof = 0; dof < nDof; dof++) V[0][dof] = rLin[dof] / linNorm;
        e1[0] = linNorm;

        int mUsed = 0;
        std::vector<double> w(nDof);
        for (int j = 0; j < mMax; j++) {
          applyPrecond(V[j], Z[j]);
          const bool ok = useTan ? tangentMatVec(Z[j], w) : fdJvp(Z[j], w);
          if (!ok) { jvpFailed = true; break; }
          stats.krylovIters++;

          // 2-pass Modified Gram-Schmidt for tight numerical orthogonality
          for (int pass = 0; pass < 2; pass++) {
            for (int i = 0; i <= j; i++) {
              const double hij = mf_detail::vecDot(w, V[i]);
              H[(size_t)i * mMax + j] += hij;
              for (int dof = 0; dof < nDof; dof++) w[dof] -= hij * V[i][dof];
            }
          }
          const double hNext = mf_detail::vecNorm(w);
          H[(size_t)(j + 1) * mMax + j] = hNext;
          if (hNext > 1e-30) {
            const double invH = 1.0 / hNext;
            for (int dof = 0; dof < nDof; dof++) V[j + 1][dof] = w[dof] * invH;
          }

          // Apply previous Givens rotations to column j
          for (int i = 0; i < j; i++) {
            const double h1 = H[(size_t)i * mMax + j];
            const double h2 = H[(size_t)(i + 1) * mMax + j];
            H[(size_t)i * mMax + j]       =  cs[i] * h1 + sn[i] * h2;
            H[(size_t)(i + 1) * mMax + j] = -sn[i] * h1 + cs[i] * h2;
          }
          // Compute new Givens rotation to zero H(j+1, j)
          const double hjj = H[(size_t)j * mMax + j];
          const double hj1 = H[(size_t)(j + 1) * mMax + j];
          const double denom = std::hypot(hjj, hj1);
          if (denom > 1e-30) {
            cs[j] = hjj / denom;
            sn[j] = hj1 / denom;
          } else {
            cs[j] = 1.0; sn[j] = 0.0;
          }
          H[(size_t)j * mMax + j]       = cs[j] * hjj + sn[j] * hj1;
          H[(size_t)(j + 1) * mMax + j] = 0.0;
          const double g1 = e1[j];
          e1[j]     =  cs[j] * g1;
          e1[j + 1] = -sn[j] * g1;

          mUsed = j + 1;
          linNorm = std::fabs(e1[j + 1]);
          if (linNorm <= targetLin || hNext <= 1e-15 * rCur) break;
        }

        if (mUsed == 0) break;
        std::vector<double> R((size_t)mUsed * mUsed, 0.0), y;
        for (int i = 0; i < mUsed; i++)
          for (int j = i; j < mUsed; j++) R[(size_t)i * mUsed + j] = H[(size_t)i * mMax + j];
        if (!mf_detail::solveUpperTri(mUsed, R, e1, y)) break;
        for (int j = 0; j < mUsed; j++)
          for (int dof = 0; dof < nDof; dof++) du[dof] += y[j] * Z[j][dof];

        if (linNorm <= targetLin || rst + 1 >= cfg.maxRestarts) break;
        std::vector<double> Jdu;
        const bool okR = useTan ? tangentMatVec(du, Jdu) : fdJvp(du, Jdu);
        if (!okR) { jvpFailed = true; break; }
        for (int dof = 0; dof < nDof; dof++) rLin[dof] = -g[dof] - Jdu[dof];
        linNorm = mf_detail::vecNorm(rLin);
      }
      return !jvpFailed && (mf_detail::vecNorm(du) > 0.0);
    };

    auto tryLineSearch = [&](bool allowNonMonotone) -> bool {
      double alpha = 1.0;
      for (int ls = 0; ls < 12; ls++) {
        for (int dof = 0; dof < nDof; dof++)
          uTry[dof] = isFixed[dof] ? uPresc[dof] : (u[dof] + alpha * du[dof]);
        if (evalResidual(uTry, gTry, /*saveTrial=*/hasExactTan) == 0) {
          const double rTry = mf_detail::vecNorm(gTry);
          if (std::isfinite(rTry) && (rTry < (1.0 - 1e-4 * alpha) * rCur || rTry <= targetRes)) {
            u.swap(uTry);
            g.swap(gTry);
            rCur = rTry;
            trialMatchesU = hasExactTan;
            return true;
          }
        }
        alpha *= 0.5;
      }
      if (allowNonMonotone) {
        double aSmall = 0.25;
        for (int ls = 0; ls < 5; ls++) {
          for (int dof = 0; dof < nDof; dof++)
            uTry[dof] = isFixed[dof] ? uPresc[dof] : (u[dof] + aSmall * du[dof]);
          if (evalResidual(uTry, gTry, /*saveTrial=*/hasExactTan) == 0) {
            const double rTry = mf_detail::vecNorm(gTry);
            if (std::isfinite(rTry) && rTry < 5.0 * rCur) {
              u.swap(uTry); g.swap(gTry); rCur = rTry;
              trialMatchesU = hasExactTan;
              stats.nonMonotoneSteps++;
              return true;
            }
          }
          aSmall *= 0.5;
        }
      }
      trialMatchesU = false;
      return false;
    };

    bool accepted = false;
    if (stepUseTan) {
      if (solveLinear(/*useTan=*/true)) {
        accepted = tryLineSearch(/*allowNonMonotone=*/false);
      }
      // Automatic FD-JVP fallback if analytical/continuum tangent stalled line search
      if (!accepted) {
        stats.fdFallbackSteps++;
        stepUseTan = false;
        if (solveLinear(/*useTan=*/false)) {
          accepted = tryLineSearch(/*allowNonMonotone=*/true);
        }
      } else if (rCur > targetRes) {
        // Stagnation guard: if an approximate algorithmic tangent (e.g. ModifiedEuler SANISAND)
        // contracts slowly twice in a row, polish the rest of this step with exact FD-JVP!
        if (rCur > 0.35 * rPrev) {
          slowTanCount++;
          if (slowTanCount >= 2) {
            stepUseTan = false;
            stats.fdFallbackSteps++;
          }
        } else {
          slowTanCount = 0;
        }
      }
    } else {
      if (!solveLinear(/*useTan=*/false)) {
        for (int p = 0; p < N; p++) mats.revertToLastCommit(p);
        err = "matrix-free JFNK-GMRES linear solve failed";
        return -1;
      }
      accepted = tryLineSearch(/*allowNonMonotone=*/true);
    }

    if (!accepted) {
      for (int p = 0; p < N; p++) mats.revertToLastCommit(p);
      err = "matrix-free line search failed (trial refused or non-decreasing residual)";
      return -1;
    }

    if (rCur <= targetRes) converged = true;
  }

  stats.finalRes = rCur;
  stats.relRes = rCur / std::max(r0, 1e-30);
  const auto tSolve = Clock::now();
  stats.wallSolveS = std::chrono::duration<double>(tSolve - tP2G).count();

  if (!converged) {
    for (int p = 0; p < N; p++) mats.revertToLastCommit(p);
    err = "matrix-free JFNK-GMRES did not converge in " + std::to_string(cfg.maxNewton) +
          " Newton iters (relRes=" + std::to_string(stats.relRes) + ")";
    return -1;
  }

  // Optional R2-5 Taylor test at converged u using the exact same evalResidual & tangentMatVec lambdas
  if (cfg.runTaylorTest && hasExactTan) {
    std::vector<double> gBase(nDof, 0.0);
    if (evalResidual(u, gBase, /*saveTrial=*/true) == 0 && buildLinearization()) {
      int oddC = 0;
      double maxAng = 0.0;
      for (int p = 0; p < N; p++) {
        if (pOddOff[p] >= 0) oddC++;
        double trRsum = 0.0;
        for (int i = 0; i < nd; i++) trRsum += trR[(size_t)nn * p + nd * i + i];
        double cs = (nd == 2) ? (0.5 * trRsum) : (0.5 * (trRsum - 1.0));
        cs = std::max(-1.0, std::min(1.0, cs));
        maxAng = std::max(maxAng, std::acos(cs) * (180.0 / 3.14159265358979323846));
      }
      stats.taylorOddCount = oddC;
      stats.taylorMaxRotDeg = maxAng;
      std::vector<double> vDir(nDof, 0.0), Jv(nDof, 0.0), uP(nDof, 0.0), gP(nDof, 0.0);
      uint64_t rng = 0x9e3779b97f4a7c15ULL;
      for (int dof = 0; dof < nDof; dof++) {
        if (isFixed[dof]) continue;
        rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
        double z = ((double)((rng * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0)) * 2.0 - 1.0;
        vDir[dof] = z;
      }
      const double vn = mf_detail::vecNorm(vDir);
      if (vn > 1e-30) {
        for (int dof = 0; dof < nDof; dof++) vDir[dof] /= vn;
        tangentMatVec(vDir, Jv);
        const double jvn = std::max(mf_detail::vecNorm(Jv), 1e-30);
        const double epsList[5] = {1e-2, 1e-3, 1e-4, 1e-5, 1e-6};
        for (int k = 0; k < 5; k++) {
          const double ep = epsList[k];
          for (int dof = 0; dof < nDof; dof++)
            uP[dof] = isFixed[dof] ? uPresc[dof] : (u[dof] + ep * vDir[dof]);
          if (evalResidual(uP, gP, false) == 0) {
            double s2 = 0.0;
            for (int dof = 0; dof < nDof; dof++) {
              if (isFixed[dof]) continue;
              const double d = (gP[dof] - gBase[dof]) - ep * Jv[dof];
              s2 += d * d;
            }
            stats.taylorErr[k] = std::sqrt(s2);
            stats.taylorRel[k] = stats.taylorErr[k] / (ep * jvn);
          }
        }
      }
    }
  }

  // ---- 4. Clean final trial pass at converged u (never commit a JVP state!) ---
  if (evalResidual(u, g, /*saveTrial=*/true) != 0) {
    for (int p = 0; p < N; p++) mats.revertToLastCommit(p);
    err = "internal: final trial evaluation at converged u failed";
    return -1;
  }

  // Commit particle materials (W17: refusal at commit aborts the run)
  mats.clearRefusals();
  for (int p = 0; p < N; p++) {
    if (mats.commitState(p) < 0) {
      err = "material commit failed on particle " + std::to_string((long long)P.id[p]);
      return -2;
    }
  }
  if (mats.pendingRefusals() > 0) {
    err = "material declared a commit refusal (W17)";
    return -2;
  }

  // ---- 5. Batched G2P (exact Mode-A LadrunoMPMPoint::g2p parity) --------------
  std::vector<double> vNew(nDof, 0.0), aNew(nDof, 0.0);
  if (!cfg.quasiStatic) {
    for (int dof = 0; dof < nDof; dof++) {
      if (isFixed[dof]) {
        vNew[dof] = vPresc[dof];
        aNew[dof] = 0.0;
      } else {
        aNew[dof] = c1 * u[dof] - c2 * v0[dof] - c3 * a0[dof];
        vNew[dof] = d1 * u[dof] + d2 * v0[dof] + d3 * a0[dof];
      }
    }
  }
  if ((int)P.a.size() != N * nd) P.a.assign((size_t)N * nd, 0.0);

  const double flip = par.flip;
  for (int p = 0; p < N; p++) {
    const int k0 = pOff[p], k1 = pOff[p + 1];
    const int oo = pOddOff[p];
    const bool useOdd = (oo >= 0);
    for (int a = 0; a < nd; a++) {
      double dx = 0.0;
      for (int k = k0; k < k1; k++) {
        const double Sk = useOdd ? pSc[(size_t)(oo + (k - k0)) * nd + a] : pW[k];
        dx += Sk * u[nd * pLoc[k] + a];
      }
      if (LADRUNO_MUTATE_MPM == MUT_SCALE) dx *= MUT_SCALE_FACTOR;
      P.x[nd * p + a] += dx;
    }
    for (int i = 0; i < nn; i++) {
      P.F[nn * p + i] = trF[nn * p + i];
      P.R[nn * p + i] = trR[nn * p + i];
    }
    P.V[p] = trV[p];
    for (int i = 0; i < nvv; i++) {
      P.eps[nvv * p + i]    = trEps[nvv * p + i];
      P.sigHat[nvv * p + i] = trSigHat[nvv * p + i];
      P.sig[nvv * p + i]    = trSig[nvv * p + i];
    }
    if (!cfg.quasiStatic) {
      for (int a = 0; a < nd; a++) {
        double dv = 0.0, vpic = 0.0, da = 0.0, apic = 0.0;
        for (int k = k0; k < k1; k++) {
          const int dof = nd * pLoc[k] + a;
          const double Sk = useOdd ? pSc[(size_t)(oo + (k - k0)) * nd + a] : pW[k];
          dv   += Sk * (vNew[dof] - vHat[dof]);
          vpic += Sk * vNew[dof];
          da   += Sk * (aNew[dof] - aHat[dof]);
          apic += Sk * aNew[dof];
        }
        double &vp = P.v[nd * p + a];
        double &ap = P.a[nd * p + a];
        vp = flip * (vp + dv) + (1.0 - flip) * vpic;
        ap = flip * (ap + da) + (1.0 - flip) * apic;
      }
    }
  }
  if (par.antiLocking) countAntiLocking(alPend);

  // Store converged static resisting force per active node (for host `condForce`)
  stats.staticResisting.reserve((size_t)nAct * 2);
  for (int i = 0; i < nAct; i++) {
    std::vector<double> f(nd);
    for (int a = 0; a < nd; a++) f[a] = fStaticLast[nd * i + a];
    stats.staticResisting[actExt[i]] = std::move(f);
  }

  stats.wallTotalS = std::chrono::duration<double>(Clock::now() - tStart).count();
  return 0;
}

}  // namespace ladruno_mpm

#endif  // LadrunoMPMMatrixFree_h
