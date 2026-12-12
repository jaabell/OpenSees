// WP-271 (D-UPDDM, dual-number program #1174): the LadrunoUP DDM parameter pass,
// checked WITHOUT building OpenSees.
//
// LadrunoUP's getResistingForceSensitivity / getDampSensitivity are one
// ladruno_dual::Dual<1> pass of the block kernels, seeded on the active element
// parameter (SRC/element/ladrunoUP/LadrunoUPSensKernel.h). This check proves:
//
//  A. BIT-IDENTITY of the double path. WP-271 templated the parameter arguments
//     of LadrunoUPKernel.h (addQ, addH, addS, addFseep, oneOverQbar) and of
//     LadrunoUPHypoKernel.h (porosity, kozenyCarmanScale, gpPoroPerm, addQcur,
//     addForceUHypo). A1: their double instantiations == a verbatim copy of the
//     pre-WP code (origin/ladruno abdcf1026), bit for bit, on random inputs.
//     A2: the VALUE part of every Dual<1> block of the seeded pass == the double
//     block the element assembles (LadrunoUP::buildStaticBlocks / updateHypo /
//     buildCoreForceHypo / getResistingForce call sequences, transcribed),
//     bit for bit. So the derivative is the derivative of the residual the
//     element returns.
//  B. LINEAR LANES (-geom linear; the blocks corot uses too): the parameter
//     derivative of the element residual pieces at a fixed state
//        r_u = −Q p ,   r_p = H p − f_seep + Qᵀ v + S ṗ
//     == a central FD that REBUILDS the blocks from the perturbed raw inputs
//     (never re-derives from a stored 1/Q̄: the WP-267 lesson), for every
//     parameter id (xPerm yPerm zPerm perm biotAlpha poro Kf Ks), on T3, Q4,
//     Q4 bbar, H8, H8 bbar, BT6 Taylor–Hood and BTET10 Taylor–Hood. Plus the
//     closed forms ∂S/∂n = ∫NNᵀ(1/K_f − 1/K_s), ∂Q/∂α = Q/α.
//  C. HYPO LANE (-geom hypo, H8): the per-GP pass hypoGP<Dual<1>> assembled
//     into r = [f_u ; H p − f_seep + (cpl + (S + αH̃)(p − p_n))/Δt]  ==  a central
//     FD of WP-266's elementResidual<double> rebuilt at θ ± h (fixed trial and
//     committed states), with and without -kozenyCarman, transient and static,
//     including the n₀ dependence of n(J) and of the Kozeny–Carman normalisation.
//  D. BREAK-THE-GATE (worker rule 5): mutants that freeze a derived constant or
//     drop a term must FAIL gates B / C by orders of magnitude:
//       D1 1/Q̄ frozen at its stored value (no derivative through n, K_f, K_s, α);
//       D2 the Kozeny–Carman n₀ normalisation frozen;
//       D3 n₀ frozen inside n(J) = 1 − (1 − n₀)/J;
//       D4 the p-row coupling derivative ∂Qᵀ/∂α·v dropped (no getDampSensitivity).
//  E. The seed map: each id seeds exactly its own input; zPerm in 2D, the
//     stage id 1 and 0 seed nothing (a foreign parameter gets zero blocks).
//
// The element has no history of its own on the exact lane (-geom linear): the
// skeleton material carries it through its own commitSensitivity, so there is
// no NOHIST leg here (LadrunoUP.h, quirk WP-271-up-ddm-lanes).
//
// Build: g++ -O2 -std=c++17 -ffp-contract=off -I SRC/element/ladrunoUP
//            -I SRC/element/solidTransformation -I SRC/material/nD
//            tests/ladruno_up_ddm_check.cpp -o upddm
// -ffp-contract=off is LOAD-BEARING for the A2 value-part gates (FMA would fuse
// the Dual value path and the double path differently).
// Exit code 0 and "RESULT: PASS" iff every gate holds.

#include <LadrunoUPSensKernel.h>
#include <LadrunoUPShapes.h>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <cstring>
#include <vector>

typedef ladruno_dual::Dual<1> D1;
namespace US = ladruno_up_sens;
namespace UH = ladruno_up_hypo;
using US::Params;

static int g_fail = 0, g_checks = 0;

static void gate(bool ok, const char* fmt, ...)
{
  g_checks++;
  if (!ok) g_fail++;
  printf(ok ? "ok  : " : "FAIL: ");
  va_list ap;
  va_start(ap, fmt);
  vprintf(fmt, ap);
  va_end(ap);
  printf("\n");
}

static bool sameBits(double a, double b) { return std::memcmp(&a, &b, sizeof(double)) == 0; }
static bool sameArr(const double* a, const double* b, int n)
{
  for (int i = 0; i < n; i++) if (!sameBits(a[i], b[i])) return false;
  return true;
}
static bool sameVal(const D1* a, const double* b, int n)
{
  for (int i = 0; i < n; i++) if (!sameBits(a[i].v, b[i])) return false;
  return true;
}

static unsigned long long g_rng = 0x2545F4914F6CDD1Dull;
static double urand()   // [-1, 1)
{
  g_rng ^= g_rng << 13; g_rng ^= g_rng >> 7; g_rng ^= g_rng << 17;
  return ((g_rng >> 11) * (1.0 / 9007199254740992.0)) * 2.0 - 1.0;
}

static double maxAbs(const std::vector<double>& a)
{
  double m = 0.0;
  for (double x : a) m = std::fmax(m, std::fabs(x));
  return m;
}

// =========================================================================== //
//  A1. the pre-WP code, verbatim (origin/ladruno abdcf1026)                   //
// =========================================================================== //
namespace pre {
// ---- SRC/element/ladrunoUP/LadrunoUPKernel.h
inline void addQ(const double* dNu, const double* Np, int nNu, int nNp, int ndm,
                 double biotAlpha, double dv, double* Q, int ldQ) {
  for (int a = 0; a < nNu; a++)
    for (int i = 0; i < ndm; i++) {
      int row = a * ndm + i;
      double g = dNu[row] * biotAlpha * dv;
      for (int b = 0; b < nNp; b++)
        Q[row * ldQ + b] += g * Np[b];
    }
}
inline void addH(const double* dNp, int nNp, int ndm, const double* kbar,
                 double dv, double* H, int ldH) {
  for (int b = 0; b < nNp; b++)
    for (int c = 0; c < nNp; c++) {
      double s = 0.0;
      for (int i = 0; i < ndm; i++)
        s += dNp[b * ndm + i] * kbar[i] * dNp[c * ndm + i];
      H[b * ldH + c] += s * dv;
    }
}
inline void addS(const double* Np, int nNp, double oneOverQbar, double dv,
                 double* S, int ldS) {
  for (int b = 0; b < nNp; b++) {
    double g = Np[b] * oneOverQbar * dv;
    for (int c = 0; c < nNp; c++)
      S[b * ldS + c] += g * Np[c];
  }
}
inline void addFseep(const double* dNp, int nNp, int ndm, const double* kbar,
                     double rhoF, const double* drive, double dv, double* fseep) {
  for (int b = 0; b < nNp; b++) {
    double s = 0.0;
    for (int i = 0; i < ndm; i++)
      s += dNp[b * ndm + i] * kbar[i] * rhoF * drive[i];
    fseep[b] += s * dv;
  }
}
inline double oneOverQbar(double n, double Kf, double biotAlpha, double Ks) {
  double val = n / Kf;
  if (Ks > 0.0)
    val += (biotAlpha - n) / Ks;
  return val;
}
// ---- SRC/element/ladrunoUP/LadrunoUPHypoKernel.h (T = double)
inline double porosity(const double &J, double n0)
{
  double n = 1.0 - (1.0 - n0) / J;
  if (n < 1.0e-6)        n = 1.0e-6;
  else if (n > 1.0 - 1.0e-6) n = 1.0 - 1.0e-6;
  return n;
}
inline double kozenyCarmanScale(const double &n, double n0)
{
  double kc = (n * n * n / ((1.0 - n) * (1.0 - n)))
       * ((1.0 - n0) * (1.0 - n0) / (n0 * n0 * n0));
  if (kc < 1.0e-6) kc = 1.0e-6;
  return kc;
}
inline void gpPoroPerm(const double &J1, const double R1[9], double n0, double Kf,
                       double biotAlpha, double Ks, const double kbar[3],
                       bool kozenyCarman, double &invQbar, double ksp[9])
{
  double n = porosity(J1, n0);
  invQbar = (Kf > 0.0) ? oneOverQbar(n, Kf, biotAlpha, Ks) : double(0.0);
  double kc = 1.0;
  if (kozenyCarman)
    kc = kozenyCarmanScale(n, n0);
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) {
      double s = 0.0;
      for (int m = 0; m < 3; m++)
        s += R1[3 * i + m] * kbar[m] * R1[3 * j + m];
      ksp[3 * i + j] = kc * s;
    }
}
inline void addQcur(int nNodes, int nP, const double *gU, const double *Np,
                    double biotAlpha, const double &dvCur, double *Q)
{
  for (int a = 0; a < nNodes; a++)
    for (int i = 0; i < 3; i++) {
      int row = a * 3 + i;
      double g = gU[row] * biotAlpha * dvCur;
      for (int bb = 0; bb < nP; bb++)
        Q[row * nP + bb] += g * Np[bb];
    }
}
inline void addForceUHypo(int nNodes, const double R1[9], const double sMat[6], const double &p,
                          const double *gU, const double &dvCur, double biotAlpha, double *fu)
{
  double sSp[6];
  ladruno_hypo::pushStress6(R1, sMat, sSp);
  double sig[3][3];
  sig[0][0] = sSp[0] - biotAlpha * p;
  sig[1][1] = sSp[1] - biotAlpha * p;
  sig[2][2] = sSp[2] - biotAlpha * p;
  sig[0][1] = sig[1][0] = sSp[3];
  sig[1][2] = sig[2][1] = sSp[4];
  sig[2][0] = sig[0][2] = sSp[5];
  for (int a = 0; a < nNodes; a++)
    for (int i = 0; i < 3; i++) {
      double s = 0.0;
      for (int j = 0; j < 3; j++)
        s += sig[i][j] * gU[a * 3 + j];
      fu[a * 3 + i] += s * dvCur;
    }
}
} // namespace pre

static void randRot(double R[9])
{
  // a proper rotation from a random axis/angle (Rodrigues)
  double ax = urand(), ay = urand(), az = urand() + 1.5, th = 1.2 * urand();
  const double n = std::sqrt(ax * ax + ay * ay + az * az);
  ax /= n; ay /= n; az /= n;
  const double c = std::cos(th), s = std::sin(th), C = 1.0 - c;
  R[0] = c + ax*ax*C;      R[1] = ax*ay*C - az*s; R[2] = ax*az*C + ay*s;
  R[3] = ay*ax*C + az*s;   R[4] = c + ay*ay*C;    R[5] = ay*az*C - ax*s;
  R[6] = az*ax*C - ay*s;   R[7] = az*ay*C + ax*s; R[8] = c + az*az*C;
}

static void legA1()
{
  bool okQ = true, okH = true, okS = true, okF = true, okO = true;
  bool okP = true, okK = true, okPP = true, okQc = true, okFu = true;
  for (int c = 0; c < 300; c++) {
    const int ndm = 2 + (c % 2), nN = (ndm == 2) ? 4 : 8, nP = nN;
    double dNu[30], Np[10], dNp[30], kb[3], drive[3];
    for (int k = 0; k < nN * ndm; k++) { dNu[k] = urand(); dNp[k] = urand(); }
    for (int k = 0; k < nP; k++) Np[k] = 0.5 * (urand() + 1.0);
    for (int i = 0; i < 3; i++) { kb[i] = 1e-4 * (1.5 + urand()); drive[i] = 10.0 * urand(); }
    const double al = 0.6 + 0.3 * urand(), dv = 0.1 * (1.5 + urand());
    double Qa[300] = {0}, Qb[300] = {0}, Ha[100] = {0}, Hb[100] = {0},
           Sa[100] = {0}, Sb[100] = {0}, fa[10] = {0}, fb[10] = {0};
    pre::addQ(dNu, Np, nN, nP, ndm, al, dv, Qa, nP);
    ladruno_up::addQ(dNu, Np, nN, nP, ndm, al, dv, Qb, nP);
    okQ = okQ && sameArr(Qa, Qb, nN * ndm * nP);
    pre::addH(dNp, nP, ndm, kb, dv, Ha, nP);
    ladruno_up::addH(dNp, nP, ndm, kb, dv, Hb, nP);
    okH = okH && sameArr(Ha, Hb, nP * nP);
    const double n = 0.2 + 0.3 * (urand() + 1.0) * 0.5, Kf = 2e6 * (1.5 + urand());
    const double Ks = (c % 3 == 0) ? -1.0 : 3e7 * (1.5 + urand());
    const double qa = pre::oneOverQbar(n, Kf, al, Ks), qb = ladruno_up::oneOverQbar(n, Kf, al, Ks);
    okO = okO && sameBits(qa, qb);
    pre::addS(Np, nP, qa, dv, Sa, nP);
    ladruno_up::addS(Np, nP, qb, dv, Sb, nP);
    okS = okS && sameArr(Sa, Sb, nP * nP);
    pre::addFseep(dNp, nP, ndm, kb, 1.07, drive, dv, fa);
    ladruno_up::addFseep(dNp, nP, ndm, kb, 1.07, drive, dv, fb);
    okF = okF && sameArr(fa, fb, nP);

    // hypo per-GP pieces
    const double J = 0.6 + 0.8 * (urand() + 1.0) * 0.5, n0 = 0.3 + 0.15 * urand();
    okP = okP && sameBits(pre::porosity(J, n0), UH::porosity(J, n0));
    const double nn = 0.05 + 0.4 * (urand() + 1.0) * 0.5;
    okK = okK && sameBits(pre::kozenyCarmanScale(nn, n0), UH::kozenyCarmanScale(nn, n0));
    double R[9], iqa, iqb, ka[9], kbb[9];
    randRot(R);
    pre::gpPoroPerm(J, R, n0, Kf, al, Ks, kb, (c % 2) == 0, iqa, ka);
    UH::gpPoroPerm(J, R, n0, Kf, al, Ks, kb, (c % 2) == 0, iqb, kbb);
    okPP = okPP && sameBits(iqa, iqb) && sameArr(ka, kbb, 9);
    double gU[24], Qca[192] = {0}, Qcb[192] = {0}, sM[6], fua[24] = {0}, fub[24] = {0};
    for (int k = 0; k < 24; k++) gU[k] = urand();
    for (int k = 0; k < 6; k++) sM[k] = 100.0 * urand();
    const double p = 50.0 * urand(), dvc = dv * J;
    pre::addQcur(8, 8, gU, Np, al, dvc, Qca);
    UH::addQcur(8, 8, gU, Np, al, dvc, Qcb);
    okQc = okQc && sameArr(Qca, Qcb, 192);
    pre::addForceUHypo(8, R, sM, p, gU, dvc, al, fua);
    UH::addForceUHypo(8, R, sM, p, gU, dvc, al, fub);
    okFu = okFu && sameArr(fua, fub, 24);
  }
  gate(okQ,  "A1 addQ<double> == pre-WP addQ bit for bit (300 cases, 2D/3D)");
  gate(okH,  "A1 addH<double> == pre-WP addH bit for bit");
  gate(okS,  "A1 addS<double> == pre-WP addS bit for bit");
  gate(okF,  "A1 addFseep<double> == pre-WP addFseep bit for bit");
  gate(okO,  "A1 oneOverQbar<double,double> == pre-WP oneOverQbar bit for bit (incl. Ks <= 0)");
  gate(okP,  "A1 hypo porosity<double,double> == pre-WP bit for bit");
  gate(okK,  "A1 hypo kozenyCarmanScale<double,double> == pre-WP bit for bit");
  gate(okPP, "A1 hypo gpPoroPerm<double,double> == pre-WP bit for bit (KC on/off)");
  gate(okQc, "A1 hypo addQcur<double,double> == pre-WP bit for bit");
  gate(okFu, "A1 hypo addForceUHypo<double,double> == pre-WP bit for bit");
}

// =========================================================================== //
//  Element geometry fixtures (the shape providers LadrunoUP::setDomain uses)  //
// =========================================================================== //
struct Geo {
  const char* name;
  int nNodes, ndm, nGP, nP;
  bool bbar;
  std::vector<double> dNu, Np, dNp, dv, dNuBar;
};

template <class Shape>
static Geo makeGeo(const char* name, const double* xy, bool taylorHood, bool bbar)
{
  Geo g;
  g.name = name;
  g.nNodes = Shape::nNodes; g.ndm = Shape::ndm; g.nGP = Shape::nGP; g.bbar = bbar;
  int nP = 0;
  for (int a = 0; a < Shape::nNodes; a++)
    nP += taylorHood ? Shape::pCarrierTH[a] : 1;
  g.nP = nP;
  g.dNu.assign(g.nGP * g.nNodes * g.ndm, 0.0);
  g.Np.assign(g.nGP * nP, 0.0);
  g.dNp.assign(g.nGP * nP * g.ndm, 0.0);
  g.dv.assign(g.nGP, 0.0);
  g.dNuBar.assign(g.nNodes * g.ndm, 0.0);
  double vol = 0.0;
  for (int gp = 0; gp < g.nGP; gp++) {
    double Nu[10], detJ;
    Shape::eval(gp, xy, Nu, &g.dNu[gp * g.nNodes * g.ndm], &detJ);
    g.dv[gp] = Shape::gpWeight[gp] * std::fabs(detJ) * ((g.ndm == 2) ? 0.7 : 1.0);
    Shape::evalP(gp, xy, taylorHood, &g.Np[gp * nP], &g.dNp[gp * nP * g.ndm]);
    vol += g.dv[gp];
    for (int k = 0; k < g.nNodes * g.ndm; k++)
      g.dNuBar[k] += g.dNu[gp * g.nNodes * g.ndm + k] * g.dv[gp];
  }
  for (int k = 0; k < g.nNodes * g.ndm; k++) g.dNuBar[k] /= vol;
  return g;
}

static const double XY_T3[6]  = {0.0, 0.0, 1.1, 0.1, 0.2, 0.9};
static const double XY_Q4[8]  = {0.0, 0.0, 1.0, 0.1, 1.2, 1.1, -0.1, 0.9};
static const double XY_BT6[12] = {0.0, 0.0, 1.2, 0.1, 0.3, 1.0,
                                  0.6, 0.05, 0.75, 0.55, 0.15, 0.5};   // mid-edges at midpoints
static const double XY_H8[24] = {   // the distorted hex of the hypo battery
  0.00, 0.00, 0.00,  1.00, 0.10, 0.05,  1.10, 1.00, 0.00,  0.05, 0.95, 0.10,
  0.00, 0.05, 1.00,  1.00, 0.00, 1.05,  1.05, 1.00, 1.10,  0.00, 1.00, 0.95 };
static double XY_TET10[30];

static void buildTet10()
{
  const double V[4][3] = {{0.0, 0.0, 0.0}, {1.1, 0.1, 0.0}, {0.2, 1.0, 0.1}, {0.1, 0.2, 0.9}};
  const int mid[6][3] = {{4, 0, 1}, {5, 1, 2}, {6, 0, 2}, {7, 0, 3}, {8, 2, 3}, {9, 1, 3}};
  for (int a = 0; a < 4; a++) for (int i = 0; i < 3; i++) XY_TET10[a * 3 + i] = V[a][i];
  for (int e = 0; e < 6; e++)
    for (int i = 0; i < 3; i++)
      XY_TET10[mid[e][0] * 3 + i] = 0.5 * (V[mid[e][1]][i] + V[mid[e][2]][i]);
}

// raw element inputs (the parser's constants)
struct Raw {
  double alpha, n0, Kf, Ks, kbar[3], rhoF;
};
static Params<double> plain(const Raw& r)
{
  Params<double> q;
  q.alpha = r.alpha; q.n0 = r.n0; q.Kf = r.Kf; q.Ks = r.Ks;
  for (int i = 0; i < 3; i++) q.kbar[i] = r.kbar[i];
  return q;
}
static Raw perturb(const Raw& r, int pid, int ndm, double h)
{
  Raw o = r;
  switch (pid) {
    case US::PID_XPERM: o.kbar[0] += h; break;
    case US::PID_YPERM: o.kbar[1] += h; break;
    case US::PID_ZPERM: if (ndm == 3) o.kbar[2] += h; break;
    case US::PID_PERM:  for (int i = 0; i < ndm; i++) o.kbar[i] += h; break;
    case US::PID_BIOT_ALPHA: o.alpha += h; break;
    case US::PID_PORO: o.n0 += h; break;
    case US::PID_KF: o.Kf += h; break;
    case US::PID_KS: o.Ks += h; break;
    default: break;
  }
  return o;
}
static double paramValue(const Raw& r, int pid)
{
  switch (pid) {
    case US::PID_XPERM: case US::PID_PERM: return r.kbar[0];
    case US::PID_YPERM: return r.kbar[1];
    case US::PID_ZPERM: return r.kbar[2];
    case US::PID_BIOT_ALPHA: return r.alpha;
    case US::PID_PORO: return r.n0;
    case US::PID_KF: return r.Kf;
    case US::PID_KS: return r.Ks;
    default: return 1.0;
  }
}
static const char* pidName(int pid)
{
  switch (pid) {
    case 3: return "xPerm"; case 4: return "yPerm"; case 5: return "zPerm";
    case 6: return "perm"; case 7: return "biotAlpha"; case 8: return "poro";
    case 9: return "Kf"; case 10: return "Ks"; default: return "?";
  }
}

template <class P>
struct Blocks { std::vector<P> Q, H, S, fs; };

// relative error with the zero convention: both identically zero -> 0
static double relErrZ(const std::vector<double>& a, const std::vector<double>& b)
{
  const double mb = maxAbs(b), ma = maxAbs(a);
  if (mb == 0.0) return ma;
  double num = 0.0;
  for (size_t i = 0; i < a.size(); i++) num = std::fmax(num, std::fabs(a[i] - b[i]));
  return num / mb;
}

// The linear-lane residual pieces at a fixed state, from blocks of scalar P.
struct State2 {
  std::vector<double> p, v, pdot, drive;   // nP, nU, nP, nGP*3
};
template <class P>
static void residualPieces(const Geo& g, const Params<P>& q, double rhoF, const State2& s,
                           std::vector<P>& r, bool dropDampSens = false)
{
  const int nU = g.nNodes * g.ndm, nP = g.nP;
  std::vector<P> Q(nU * nP), H(nP * nP), S(nP * nP), fs(nP);
  US::linearBlocks(g.nGP, g.nNodes, nP, g.ndm, g.dNu.data(),
                   g.bbar ? g.dNuBar.data() : (const double*)0,
                   g.Np.data(), g.dNp.data(), g.dv.data(), q, Q.data(), H.data(), S.data());
  US::linearSeep(g.nGP, nP, g.ndm, g.dNp.data(), g.dv.data(), q, rhoF, s.drive.data(), fs.data());
  r.assign(nU + nP, P(0.0));
  for (int row = 0; row < nU; row++)
    for (int b = 0; b < nP; b++) r[row] -= Q[row * nP + b] * s.p[b];
  for (int b = 0; b < nP; b++) {
    P x = -fs[b];
    for (int c = 0; c < nP; c++) x += H[b * nP + c] * s.p[c] + S[b * nP + c] * s.pdot[c];
    for (int row = 0; row < nU; row++) {
      // D4 mutant: the coupling's θ-derivative dropped (its value kept)
      x += dropDampSens ? P(ladruno_dual::value(Q[row * nP + b]) * s.v[row])
                        : Q[row * nP + b] * s.v[row];
    }
    r[nU + b] = x;
  }
}

template <class P>
static void blocks(const Geo& g, const Params<P>& q, double rhoF, const State2& s,
                   Blocks<P>& b)
{
  const int nU = g.nNodes * g.ndm, nP = g.nP;
  b.Q.assign(nU * nP, P(0.0)); b.H.assign(nP * nP, P(0.0));
  b.S.assign(nP * nP, P(0.0)); b.fs.assign(nP, P(0.0));
  US::linearBlocks(g.nGP, g.nNodes, nP, g.ndm, g.dNu.data(),
                   g.bbar ? g.dNuBar.data() : (const double*)0,
                   g.Np.data(), g.dNp.data(), g.dv.data(), q, b.Q.data(), b.H.data(), b.S.data());
  US::linearSeep(g.nGP, nP, g.ndm, g.dNp.data(), g.dv.data(), q, rhoF, s.drive.data(), b.fs.data());
}

// D1 mutant: 1/Q̄ frozen at its stored value (derivative dropped).
static void linearBlocksFrozenQbar(const Geo& g, const Params<D1>& q, std::vector<D1>& S)
{
  const int nP = g.nP;
  S.assign(nP * nP, D1(0.0));
  const D1 invQ(ladruno_dual::value(US::storage(q)));       // <-- the mutation
  for (int gp = 0; gp < g.nGP; gp++)
    ladruno_up::addS(&g.Np[gp * nP], nP, invQ, g.dv[gp], S.data(), nP);
}

static State2 makeState(const Geo& g)
{
  State2 s;
  const int nU = g.nNodes * g.ndm;
  for (int b = 0; b < g.nP; b++) { s.p.push_back(40.0 + 15.0 * urand()); s.pdot.push_back(5.0 * urand()); }
  for (int k = 0; k < nU; k++) s.v.push_back(1e-3 * urand());
  for (int gp = 0; gp < g.nGP; gp++) {
    s.drive.push_back(0.4 * urand());
    s.drive.push_back(-9.81 + 0.3 * urand());
    s.drive.push_back((g.ndm == 3) ? -2.0 + urand() : 0.0);
  }
  return s;
}

// =========================================================================== //
//  A2 (linear) + B + D1/D4                                                     //
// =========================================================================== //
static void legLinear(const Geo& g, const Raw& raw)
{
  const int nU = g.nNodes * g.ndm, nP = g.nP;
  State2 st = makeState(g);

  // ---- A2: value part of the seeded pass == the element's double sequence ----
  {
    // LadrunoUP::buildStaticBlocks, transcribed (member state -> arrays)
    std::vector<double> Qe(nU * nP, 0.0), He(nP * nP, 0.0), Se(nP * nP, 0.0), fe(nP, 0.0);
    const double ooq = (raw.Kf > 0.0) ? ladruno_up::oneOverQbar(raw.n0, raw.Kf, raw.alpha, raw.Ks) : 0.0;
    for (int gp = 0; gp < g.nGP; gp++) {
      const double* dNuQ = g.bbar ? g.dNuBar.data() : &g.dNu[gp * g.nNodes * g.ndm];
      ladruno_up::addQ(dNuQ, &g.Np[gp * nP], g.nNodes, nP, g.ndm, raw.alpha, g.dv[gp], Qe.data(), nP);
      ladruno_up::addH(&g.dNp[gp * nP * g.ndm], nP, g.ndm, raw.kbar, g.dv[gp], He.data(), nP);
      ladruno_up::addS(&g.Np[gp * nP], nP, ooq, g.dv[gp], Se.data(), nP);
    }
    // getResistingForce's f_seep loop
    for (int gp = 0; gp < g.nGP; gp++)
      ladruno_up::addFseep(&g.dNp[gp * nP * g.ndm], nP, g.ndm, raw.kbar, raw.rhoF,
                           &st.drive[gp * 3], g.dv[gp], fe.data());
    bool ok = true;
    for (int pid = 0; pid <= US::PID_KS; pid++) {
      Params<D1> q = US::seed(pid, g.ndm, raw.alpha, raw.n0, raw.Kf, raw.Ks, raw.kbar);
      std::vector<D1> Q(nU * nP), H(nP * nP), S(nP * nP), fs(nP);
      US::linearBlocks(g.nGP, g.nNodes, nP, g.ndm, g.dNu.data(),
                       g.bbar ? g.dNuBar.data() : (const double*)0,
                       g.Np.data(), g.dNp.data(), g.dv.data(), q, Q.data(), H.data(), S.data());
      US::linearSeep(g.nGP, nP, g.ndm, g.dNp.data(), g.dv.data(), q, raw.rhoF, st.drive.data(), fs.data());
      ok = ok && sameVal(Q.data(), Qe.data(), nU * nP) && sameVal(H.data(), He.data(), nP * nP)
              && sameVal(S.data(), Se.data(), nP * nP) && sameVal(fs.data(), fe.data(), nP);
    }
    gate(ok, "A2 [%s] Dual<1> Q/H/S/f_seep value parts == the element's double blocks bit for bit (every seed)", g.name);
  }

  // ---- B: per-block DDM == central FD of the blocks REBUILT from the raw inputs
  // (block by block: a whole-residual FD drowns the small 1/Q̄ derivatives in the
  // round-off of H·p; each block's FD is exactly zero where it has no dependence)
  const int pids[] = {3, 4, 5, 6, 7, 8, 9, 10};
  for (int pid : pids) {
    if (pid == US::PID_ZPERM && g.ndm == 2) continue;
    Params<D1> q = US::seed(pid, g.ndm, raw.alpha, raw.n0, raw.Kf, raw.Ks, raw.kbar);
    Blocks<D1> bd;
    blocks(g, q, raw.rhoF, st, bd);
    const double h = 1e-6 * std::fabs(paramValue(raw, pid));
    Blocks<double> bp, bm;
    blocks(g, plain(perturb(raw, pid, g.ndm, +h)), raw.rhoF, st, bp);
    blocks(g, plain(perturb(raw, pid, g.ndm, -h)), raw.rhoF, st, bm);
    const char* names[4] = {"Q", "H", "S", "f_seep"};
    const std::vector<D1>* dd[4] = {&bd.Q, &bd.H, &bd.S, &bd.fs};
    const std::vector<double>* pp[4] = {&bp.Q, &bp.H, &bp.S, &bp.fs};
    const std::vector<double>* mm[4] = {&bm.Q, &bm.H, &bm.S, &bm.fs};
    double e = 0.0, mx = 0.0;
    const char* worst = "-";
    std::vector<double> fdS;
    for (int k = 0; k < 4; k++) {
      std::vector<double> ddm, fd;
      for (size_t c = 0; c < dd[k]->size(); c++) {
        ddm.push_back((*dd[k])[c].d[0]);
        fd.push_back(((*pp[k])[c] - (*mm[k])[c]) / (2.0 * h));
      }
      if (k == 2) fdS = fd;
      const double eb = relErrZ(ddm, fd);
      mx = std::fmax(mx, maxAbs(fd));
      if (eb > e) { e = eb; worst = names[k]; }
    }
    gate(e <= 1e-7 && mx > 0.0,
         "B  [%s] d{Q,H,S,f_seep}/d %-9s DDM == central FD of the rebuilt blocks: worst %.2e (%s)",
         g.name, pidName(pid), e, worst);

    // D1: 1/Q̄ frozen at its stored value -> dS/dθ lost
    if (pid == US::PID_PORO || pid == US::PID_KF || pid == US::PID_KS) {
      std::vector<D1> Sm;
      linearBlocksFrozenQbar(g, q, Sm);
      std::vector<double> mut;
      for (const D1& x : Sm) mut.push_back(x.d[0]);
      const double em = relErrZ(mut, fdS);
      gate(em > 1e-3, "D1 [%s] 1/Qbar frozen at its stored value FAILS gate B (S) for %s: rel %.2e",
           g.name, pidName(pid), em);
    }
    // D4: the p-row coupling derivative dQ^T/dalpha . v dropped (no damp sensitivity)
    if (pid == US::PID_BIOT_ALPHA) {
      std::vector<D1> rD, rM;
      residualPieces(g, q, raw.rhoF, st, rD);
      residualPieces(g, q, raw.rhoF, st, rM, true);
      std::vector<double> good, mut;
      for (int k = nU; k < nU + nP; k++) { good.push_back(rD[k].d[0]); mut.push_back(rM[k].d[0]); }
      const double em = relErrZ(mut, good);
      gate(em > 1e-3, "D4 [%s] dQ^T/dalpha.v dropped changes the p-row sensitivity by rel %.2e",
           g.name, em);
    }
  }

  // ---- closed forms -------------------------------------------------------
  {
    std::vector<double> M(nP * nP, 0.0);
    for (int gp = 0; gp < g.nGP; gp++)
      ladruno_up::addS(&g.Np[gp * nP], nP, 1.0, g.dv[gp], M.data(), nP);
    Params<D1> q = US::seed(US::PID_PORO, g.ndm, raw.alpha, raw.n0, raw.Kf, raw.Ks, raw.kbar);
    std::vector<D1> Q(nU * nP), H(nP * nP), S(nP * nP);
    US::linearBlocks(g.nGP, g.nNodes, nP, g.ndm, g.dNu.data(),
                     g.bbar ? g.dNuBar.data() : (const double*)0,
                     g.Np.data(), g.dNp.data(), g.dv.data(), q, Q.data(), H.data(), S.data());
    const double c = 1.0 / raw.Kf - 1.0 / raw.Ks;
    double e = 0.0, sc = 0.0;
    for (int k = 0; k < nP * nP; k++) { e = std::fmax(e, std::fabs(S[k].d[0] - c * M[k])); sc = std::fmax(sc, std::fabs(c * M[k])); }
    Params<D1> qa = US::seed(US::PID_BIOT_ALPHA, g.ndm, raw.alpha, raw.n0, raw.Kf, raw.Ks, raw.kbar);
    std::vector<D1> Qa(nU * nP), Ha(nP * nP), Sa(nP * nP);
    US::linearBlocks(g.nGP, g.nNodes, nP, g.ndm, g.dNu.data(),
                     g.bbar ? g.dNuBar.data() : (const double*)0,
                     g.Np.data(), g.dNp.data(), g.dv.data(), qa, Qa.data(), Ha.data(), Sa.data());
    double eq = 0.0, sq = 0.0;
    for (int k = 0; k < nU * nP; k++) { eq = std::fmax(eq, std::fabs(Qa[k].d[0] - Qa[k].v / raw.alpha)); sq = std::fmax(sq, std::fabs(Qa[k].v / raw.alpha)); }
    gate(e <= 1e-12 * sc && eq <= 1e-12 * sq,
         "B  [%s] closed forms: dS/dn = (1/Kf - 1/Ks) M_pp (%.1e), dQ/dalpha = Q/alpha (%.1e)",
         g.name, e / sc, eq / sq);
  }
}

// =========================================================================== //
//  C. hypo (H8 equal-order) + A2 (hypo) + D2/D3                               //
// =========================================================================== //
static const int NN = 8, NP = 8, NG = 8, NU = 24;

struct ElasticMat {   // σ̂ = σ̂₀ + D ε_feed in the unrotated frame (engineering shear)
  double D[36], s0[6];
  void init(double E, double nu)
  {
    const double lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)), mu = E / (2.0 * (1.0 + nu));
    for (int k = 0; k < 36; k++) D[k] = 0.0;
    for (int i = 0; i < 3; i++) {
      for (int j = 0; j < 3; j++) D[6 * i + j] = lam;
      D[6 * i + i] += 2.0 * mu;
      D[6 * (i + 3) + i + 3] = mu;
    }
    const double pre[6] = {-30.0, -25.0, -40.0, 3.0, -2.0, 1.5};
    for (int i = 0; i < 6; i++) s0[i] = pre[i];
  }
  template <class T> void operator()(int, const T feed[6], T sig[6]) const
  {
    for (int i = 0; i < 6; i++) {
      T s = s0[i];
      for (int j = 0; j < 6; j++) s += D[6 * i + j] * feed[j];
      sig[i] = s;
    }
  }
};

struct HypoFix {
  double dNdX[NG * NN * 3], Np[NG * NP], dNp[NG * NP * 3], dV[NG];
  double un[NU], u1[NU], pn[NP], p1[NP], feedCommit[NG * 6], HtAl[NP * NP];
  double drive[3];
  bool kozeny;
  double dt;
};

static void mapDisp(const double A[9], double q, double* u)
{
  for (int a = 0; a < NN; a++) {
    const double* X = &XY_H8[3 * a];
    const double xx = X[0] * X[0] + X[1] * X[1] + X[2] * X[2];
    for (int i = 0; i < 3; i++) {
      double x = A[3 * i] * X[0] + A[3 * i + 1] * X[1] + A[3 * i + 2] * X[2];
      if (i == 2) x += q * xx;
      u[3 * a + i] = x - X[i];
    }
  }
}

static void hypoSetup(HypoFix& f, double stretch, double shear, bool kozeny, double dt)
{
  using ladruno_up::shapes::H8;
  for (int gp = 0; gp < NG; gp++) {
    double Nu[8], dNu[24], detJ;
    H8::eval(gp, XY_H8, Nu, dNu, &detJ);
    f.dV[gp] = H8::gpWeight[gp] * std::fabs(detJ);
    for (int a = 0; a < 8; a++) {
      f.Np[gp * NP + a] = Nu[a];
      for (int i = 0; i < 3; i++) {
        f.dNdX[gp * 24 + a * 3 + i] = dNu[a * 3 + i];
        f.dNp[gp * 24 + a * 3 + i] = dNu[a * 3 + i];
      }
    }
  }
  double Ht[NP * NP];
  for (int k = 0; k < NP * NP; k++) Ht[k] = 0.0;
  for (int gp = 0; gp < NG; gp++)
    ladruno_up::addHtilde(&f.dNp[gp * 24], NP, 3, 1.0, f.dV[gp], Ht, NP);
  for (int k = 0; k < NP * NP; k++) f.HtAl[k] = 2.0e-6 * Ht[k];
  const double An[9] = {1.0, 0.02, 0.0, 0.0, 1.0, 0.01, 0.0, 0.0, 1.0 - 0.3 * stretch};
  const double A1[9] = {1.0 + 0.1 * shear, shear, 0.0, 0.0, 1.0, 0.5 * shear, 0.05 * shear, 0.0, 1.0 - stretch};
  mapDisp(An, 0.0, f.un);
  mapDisp(A1, 0.02 * stretch, f.u1);
  for (int b = 0; b < NP; b++) {
    const double* X = &XY_H8[3 * b];
    f.p1[b] = 60.0 + 20.0 * (0.3 * X[0] - 0.5 * X[1] + 0.8 * X[2] + 0.1 * b);
    f.pn[b] = f.p1[b] - 4.0 * (1.0 + 0.2 * X[2] - 0.1 * X[0]);
  }
  for (int gp = 0; gp < NG; gp++)
    for (int c = 0; c < 6; c++)
      f.feedCommit[gp * 6 + c] = -0.01 * stretch * ((c < 3) ? (0.3 - 0.2 * c) : 0.1 * (c - 2)) * (1.0 + 0.05 * gp);
  f.drive[0] = 0.3; f.drive[1] = -0.2; f.drive[2] = -9.81;
  f.kozeny = kozeny;
  f.dt = dt;
}

static void elemIn(const HypoFix& f, const Raw& r, UH::ElemIn& in)
{
  in.nNodes = NN; in.nP = NP; in.nGP = NG;
  in.dNdX = f.dNdX; in.Np = f.Np; in.dNp = f.dNp; in.dV = f.dV;
  in.un = f.un; in.pn = f.pn; in.feedCommit = f.feedCommit; in.HtAl = f.HtAl;
  in.biotAlpha = r.alpha; in.Kf = r.Kf; in.Ks = r.Ks; in.n0 = r.n0;
  for (int i = 0; i < 3; i++) in.kbar[i] = r.kbar[i];
  in.kozenyCarman = f.kozeny;
  in.rhoF = r.rhoF;
  for (int i = 0; i < 3; i++) in.drive[i] = f.drive[i];
  in.dt = f.dt;
}

// mutants for the hypo pass (the dependency they remove, nothing else)
enum HypoMut { HM_NONE = 0, HM_KC_NORM = 1, HM_PORO_N0 = 2 };

template <class P>
static void gpPoroPermMut(const P& J1, const P R1[9], const Params<P>& q, bool kozeny,
                          int mut, P& invQbar, P ksp[9])
{
  const P n0m = (mut == HM_PORO_N0) ? P(ladruno_dual::value(q.n0)) : q.n0;
  P n = UH::porosity(J1, n0m);
  invQbar = (q.Kf > 0.0) ? ladruno_up::oneOverQbar(n, q.Kf, q.alpha, q.Ks) : P(0.0);
  P kc = 1.0;
  if (kozeny) {
    const P n0k = (mut == HM_KC_NORM) ? P(ladruno_dual::value(q.n0)) : q.n0;
    kc = UH::kozenyCarmanScale(n, n0k);
  }
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) {
      P s = 0.0;
      for (int m = 0; m < 3; m++)
        s += R1[3 * i + m] * q.kbar[m] * R1[3 * j + m];
      ksp[3 * i + j] = kc * s;
    }
}

// The hypo param partial in the pieces LadrunoUP::getResistingForceSensitivity
// assembles (r_u = f_u; r_p = H p − f_seep + (cpl + S (p − p_n))/Δt, αH̃ holds no
// element parameter), from hypoGP. mut != 0 swaps the poro/perm piece for a mutant.
struct HParts { std::vector<double> ru, Hp, fs, cpl, Sdp; };

static bool hypoPass(const HypoFix& f, const Raw& raw, int pid, const ElasticMat& mat,
                     HParts& out, int mut = HM_NONE, std::vector<double>* vals = 0)
{
  Params<D1> q = US::seed(pid, 3, raw.alpha, raw.n0, raw.Kf, raw.Ks, raw.kbar);
  D1 fu[NU], Q[NU * NP], H[NP * NP], S[NP * NP], fs[NP], cpl[NP];
  for (int k = 0; k < NU; k++) fu[k] = 0.0;
  for (int k = 0; k < NU * NP; k++) Q[k] = 0.0;
  for (int k = 0; k < NP * NP; k++) { H[k] = 0.0; S[k] = 0.0; }
  for (int k = 0; k < NP; k++) { fs[k] = 0.0; cpl[k] = 0.0; }
  for (int gp = 0; gp < NG; gp++) {
    // LadrunoUP::updateHypo's kinematics (double), then the material at the feed
    double deps[6], R1[9], J1, trDeps, dvCur, gU[NU], gP[NP * 3];
    if (!UH::gpKinematics(NN, NP, &f.dNdX[gp * 24], &f.dNp[gp * 24], f.dV[gp],
                          f.un, f.u1, deps, R1, J1, trDeps, dvCur, gU, gP))
      return false;
    double feed[6], sv[6];
    for (int c = 0; c < 6; c++) feed[c] = f.feedCommit[gp * 6 + c] + deps[c];
    mat(gp, feed, sv);
    D1 sMat[6];
    for (int c = 0; c < 6; c++) sMat[c] = D1(sv[c]);      // element parameter: no material leg
    const double p = UH::gpPressure(NP, &f.Np[gp * NP], f.p1);
    if (mut == HM_NONE) {
      US::hypoGP(NN, NP, R1, J1, gU, gP, dvCur, trDeps, &f.Np[gp * NP], sMat, p, q,
                 f.kozeny, raw.rhoF, f.drive, fu, Q, H, S, fs, cpl);
    } else {   // hypoGP with the mutant poro/perm piece
      D1 R[9], gUP[NU], gPP[NP * 3];
      for (int c = 0; c < 9; c++) R[c] = R1[c];
      for (int k = 0; k < NU; k++) gUP[k] = gU[k];
      for (int k = 0; k < NP * 3; k++) gPP[k] = gP[k];
      const D1 J(J1), dv(dvCur), pp(p);
      D1 invQ, ksp[9];
      gpPoroPermMut(J, R, q, f.kozeny, mut, invQ, ksp);
      UH::addQcur(NN, NP, gUP, &f.Np[gp * NP], q.alpha, dv, Q);
      UH::addHScur(NP, gPP, ksp, &f.Np[gp * NP], invQ, dv, H, S);
      UH::addFseepCur(NP, gPP, ksp, raw.rhoF, f.drive, dv, fs);
      UH::addForceUHypo(NN, R, sMat, pp, gUP, dv, q.alpha, fu);
      for (int bb = 0; bb < NP; bb++) cpl[bb] += f.Np[gp * NP + bb] * q.alpha * trDeps * dv;
    }
  }
  out.ru.assign(NU, 0.0); out.Hp.assign(NP, 0.0); out.fs.assign(NP, 0.0);
  out.cpl.assign(NP, 0.0); out.Sdp.assign(NP, 0.0);
  for (int k = 0; k < NU; k++) out.ru[k] = fu[k].d[0];
  for (int bb = 0; bb < NP; bb++) {
    for (int cc = 0; cc < NP; cc++) out.Hp[bb] += H[bb * NP + cc].d[0] * f.p1[cc];
    out.fs[bb] = fs[bb].d[0];
    if (f.dt > 0.0) {        // the class adds the incremental terms only when latched
      out.cpl[bb] = cpl[bb].d[0];
      for (int cc = 0; cc < NP; cc++) out.Sdp[bb] += S[bb * NP + cc].d[0] * (f.p1[cc] - f.pn[cc]);
    }
  }
  if (vals) {   // value parts, for A2-hypo
    vals->clear();
    for (int k = 0; k < NU; k++) vals->push_back(fu[k].v);
    for (int k = 0; k < NU * NP; k++) vals->push_back(Q[k].v);
    for (int k = 0; k < NP * NP; k++) vals->push_back(H[k].v);
    for (int k = 0; k < NP * NP; k++) vals->push_back(S[k].v);
    for (int k = 0; k < NP; k++) vals->push_back(fs[k].v);
  }
  return true;
}

// LadrunoUP's double hypo sequence (updateHypo + buildCoreForceHypo + the
// residual's addFseepCur), transcribed: fu, Qcur, Hcur, Scur, f_seep.
static void hypoClassValues(const HypoFix& f, const Raw& raw, const ElasticMat& mat,
                            std::vector<double>& vals)
{
  double fu[NU] = {0}, Q[NU * NP] = {0}, H[NP * NP] = {0}, S[NP * NP] = {0}, fs[NP] = {0};
  for (int gp = 0; gp < NG; gp++) {
    double deps[6], R1[9], J1 = 1.0, trDeps = 0.0, dvCur = 0.0, gU[NU], gP[NP * 3];
    UH::gpKinematics(NN, NP, &f.dNdX[gp * 24], &f.dNp[gp * 24], f.dV[gp],
                     f.un, f.u1, deps, R1, J1, trDeps, dvCur, gU, gP);
    double invQ, ksp[9];
    UH::gpPoroPerm(J1, R1, raw.n0, raw.Kf, raw.alpha, raw.Ks, raw.kbar, f.kozeny, invQ, ksp);
    UH::addQcur(NN, NP, gU, &f.Np[gp * NP], raw.alpha, dvCur, Q);
    UH::addHScur(NP, gP, ksp, &f.Np[gp * NP], invQ, dvCur, H, S);
    double feed[6], sv[6];
    for (int c = 0; c < 6; c++) feed[c] = f.feedCommit[gp * 6 + c] + deps[c];
    mat(gp, feed, sv);
    const double p = UH::gpPressure(NP, &f.Np[gp * NP], f.p1);
    UH::addForceUHypo(NN, R1, sv, p, gU, dvCur, raw.alpha, fu);
    UH::addFseepCur(NP, gP, ksp, raw.rhoF, f.drive, dvCur, fs);
  }
  vals.clear();
  for (int k = 0; k < NU; k++) vals.push_back(fu[k]);
  for (int k = 0; k < NU * NP; k++) vals.push_back(Q[k]);
  for (int k = 0; k < NP * NP; k++) vals.push_back(H[k]);
  for (int k = 0; k < NP * NP; k++) vals.push_back(S[k]);
  for (int k = 0; k < NP; k++) vals.push_back(fs[k]);
}

static bool hypoFD(const HypoFix& f, const Raw& raw, int pid, const ElasticMat& mat,
                   HParts& out)
{
  const double h = 1e-6 * std::fabs(paramValue(raw, pid));
  UH::ElemIn ip, im;
  Raw rp = perturb(raw, pid, 3, +h), rm = perturb(raw, pid, 3, -h);
  elemIn(f, rp, ip);
  elemIn(f, rm, im);
  double r1[NU + NP], r2[NU + NP];
  UH::ElemParts<double> a1, a2;
  ElasticMat m = mat;
  if (!UH::elementResidual(ip, f.u1, f.p1, m, r1, &a1)) return false;
  if (!UH::elementResidual(im, f.u1, f.p1, m, r2, &a2)) return false;
  const double i2h = 1.0 / (2.0 * h);
  out.ru.assign(NU, 0.0); out.Hp.assign(NP, 0.0); out.fs.assign(NP, 0.0);
  out.cpl.assign(NP, 0.0); out.Sdp.assign(NP, 0.0);
  for (int k = 0; k < NU; k++) out.ru[k] = (r1[k] - r2[k]) * i2h;
  for (int b = 0; b < NP; b++) {
    out.Hp[b] = (a1.fpH[b] - a2.fpH[b]) * i2h;
    out.fs[b] = (a1.fpSeep[b] - a2.fpSeep[b]) * i2h;
    out.cpl[b] = (a1.fpCpl[b] - a2.fpCpl[b]) * i2h;
    out.Sdp[b] = (a1.fpS[b] - a2.fpS[b]) * i2h;
  }
  return true;
}

static double partsErr(const HParts& d, const HParts& f, double& mx, const char*& worst)
{
  const char* names[5] = {"r_u", "H p", "f_seep", "cpl", "S dp"};
  const std::vector<double>* a[5] = {&d.ru, &d.Hp, &d.fs, &d.cpl, &d.Sdp};
  const std::vector<double>* b[5] = {&f.ru, &f.Hp, &f.fs, &f.cpl, &f.Sdp};
  double e = 0.0;
  mx = 0.0;
  worst = "-";
  for (int k = 0; k < 5; k++) {
    const double ek = relErrZ(*a[k], *b[k]);
    mx = std::fmax(mx, maxAbs(*b[k]));
    if (ek > e) { e = ek; worst = names[k]; }
  }
  return e;
}

static void legHypo(const char* tag, double stretch, double shear, bool kozeny, double dt)
{
  HypoFix f;
  hypoSetup(f, stretch, shear, kozeny, dt);
  ElasticMat mat;
  mat.init(2.0e4, 0.3);
  Raw raw;
  raw.alpha = 0.9; raw.n0 = 0.4; raw.Kf = 2.2e6; raw.Ks = 3.0e7; raw.rhoF = 1.0;
  raw.kbar[0] = 1.0e-4; raw.kbar[1] = 2.0e-4; raw.kbar[2] = 0.5e-4;

  // A2-hypo: value parts of the seeded pass == the class's double sequence
  {
    std::vector<double> ref, v;
    hypoClassValues(f, raw, mat, ref);
    bool ok = true;
    HParts tmp;
    for (int pid = 0; pid <= US::PID_KS; pid++) {
      hypoPass(f, raw, pid, mat, tmp, HM_NONE, &v);
      ok = ok && v.size() == ref.size() && sameArr(v.data(), ref.data(), (int)ref.size());
    }
    gate(ok, "A2 [hypo %s] Dual<1> f_u/Q/H/S/f_seep value parts == the element's double sequence bit for bit", tag);
  }

  const int pids[] = {3, 4, 5, 6, 7, 8, 9, 10};
  for (int pid : pids) {
    HParts d, fd;
    bool ok = hypoPass(f, raw, pid, mat, d) && hypoFD(f, raw, pid, mat, fd);
    double mx = 0.0;
    const char* worst = "-";
    const double e = ok ? partsErr(d, fd, mx, worst) : 1.0;
    // static without Kozeny-Carman: n0, Kf, Ks enter only the rate terms -> no dependence
    const bool expectZero = (dt <= 0.0 && !kozeny &&
                             (pid == US::PID_PORO || pid == US::PID_KF || pid == US::PID_KS));
    gate(ok && e <= 1e-7 && (expectZero ? (mx == 0.0 && maxAbs(d.Hp) == 0.0) : mx > 0.0),
         "C  [hypo %s] d{r_u,Hp,f_seep,cpl,S dp}/d %-9s DDM == central FD of elementResidual<double>: worst %.2e (%s)%s",
         tag, pidName(pid), e, worst, expectZero ? " (no dependence: both zero)" : "");
    if (pid == US::PID_PORO && !expectZero) {
      HParts m3;
      hypoPass(f, raw, pid, mat, m3, HM_PORO_N0);
      double mx3; const char* w3;
      const double e3 = partsErr(m3, fd, mx3, w3);
      gate(e3 > 1e-3, "D3 [hypo %s] n0 frozen inside n(J) FAILS gate C for poro: rel %.2e (%s)", tag, e3, w3);
      if (kozeny) {
        HParts m2;
        hypoPass(f, raw, pid, mat, m2, HM_KC_NORM);
        const double e2 = relErrZ(m2.Hp, fd.Hp);
        gate(e2 > 1e-3, "D2 [hypo %s] Kozeny-Carman n0 normalisation frozen FAILS gate C (H p): rel %.2e", tag, e2);
      }
    }
  }
}

// =========================================================================== //
//  E. the seed map                                                            //
// =========================================================================== //
static void legSeed()
{
  const double kb[3] = {1.0, 2.0, 3.0};
  bool ok = true;
  for (int ndm = 2; ndm <= 3; ndm++)
    for (int pid = -1; pid <= 12; pid++) {
      Params<D1> q = US::seed(pid, ndm, 0.9, 0.4, 2e6, 3e7, kb);
      double d[7] = {q.alpha.d[0], q.n0.d[0], q.Kf.d[0], q.Ks.d[0],
                     q.kbar[0].d[0], q.kbar[1].d[0], q.kbar[2].d[0]};
      double want[7] = {0, 0, 0, 0, 0, 0, 0};
      switch (pid) {
        case 3: want[4] = 1; break;
        case 4: want[5] = 1; break;
        case 5: if (ndm == 3) want[6] = 1; break;
        case 6: want[4] = want[5] = 1; if (ndm == 3) want[6] = 1; break;
        case 7: want[0] = 1; break;
        case 8: want[1] = 1; break;
        case 9: want[2] = 1; break;
        case 10: want[3] = 1; break;
        default: break;
      }
      for (int k = 0; k < 7; k++) ok = ok && d[k] == want[k];
      ok = ok && (US::isElementParam(pid) == (pid >= 3 && pid <= 10));
    }
  gate(ok, "E  seed map: each id seeds exactly its own input (zPerm 2D, ids 0/1/11 and foreign: none)");

  // one Parameter holding several ids of one element (review m2): the mask
  // seeds every one of them with derivative 1, never just the last
  const unsigned m = US::maskBit(3) | US::maskBit(4) | US::maskBit(9) | US::maskBit(1);
  Params<D1> q = US::seedMask(m, 3, 0.9, 0.4, 2e6, 3e7, kb);
  const bool okm = q.kbar[0].d[0] == 1.0 && q.kbar[1].d[0] == 1.0 && q.kbar[2].d[0] == 0.0 &&
                   q.Kf.d[0] == 1.0 && q.alpha.d[0] == 0.0 && q.n0.d[0] == 0.0 &&
                   q.Ks.d[0] == 0.0 && US::maskBit(1) == 0u && US::maskBit(0) == 0u;
  gate(okm, "E  seed mask: xPerm|yPerm|Kf in one Parameter seeds all three (stage id 1 seeds nothing)");
}

int main()
{
  printf("WP-271 LadrunoUP DDM parameter-pass check\n");
  legA1();
  buildTet10();
  Raw raw;
  raw.alpha = 0.85; raw.n0 = 0.35; raw.Kf = 2.2e6; raw.Ks = 3.0e7; raw.rhoF = 1.0;
  raw.kbar[0] = 1.0e-4; raw.kbar[1] = 3.0e-4; raw.kbar[2] = 2.0e-4;
  using namespace ladruno_up::shapes;
  legLinear(makeGeo<T3>("T3", XY_T3, false, false), raw);
  legLinear(makeGeo<Q4>("Q4", XY_Q4, false, false), raw);
  legLinear(makeGeo<Q4>("Q4 bbar", XY_Q4, false, true), raw);
  legLinear(makeGeo<H8>("H8", XY_H8, false, false), raw);
  legLinear(makeGeo<H8>("H8 bbar", XY_H8, false, true), raw);
  legLinear(makeGeo<BT6>("BT6 TH", XY_BT6, true, false), raw);
  legLinear(makeGeo<BTET10>("BTET10 TH", XY_TET10, true, false), raw);

  legHypo("large KC transient", 0.25, 0.15, true, 0.2);
  legHypo("compacted KC transient", 0.30, 0.05, true, 0.05);
  legHypo("no-KC static", 0.15, 0.2, false, 0.0);
  legHypo("small KC transient", 0.01, 0.005, true, 1.0);

  legSeed();

  printf("[checks] %d gates, %d failed\n", g_checks, g_fail);
  printf("RESULT: %s\n", g_fail == 0 ? "PASS" : "FAIL");
  return g_fail == 0 ? 0 : 1;
}
