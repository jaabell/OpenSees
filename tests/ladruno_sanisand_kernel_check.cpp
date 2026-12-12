// WP-272 (D-SAN, dual-number program #1174): the extracted LadrunoSANISAND
// kernel (SRC/material/nD/LadrunoSANISANDKernel.h + LadrunoSANISANDKernelGlue.h)
// against the VERBATIM vanilla ManzariDafalias code, and its Dual<6> tangent
// against a one-sided, direction-safe finite difference of the executed map.
//
// Built by tests/test_ladruno_sanisand_kernel_cpp.py, which EXTRACTS the vanilla
// function bodies at test time from SRC/material/nD/UWmaterials/ManzariDafalias.cpp
// (integrate, explicit_integrator, ModifiedEuler, Stress_Correction, the
// intersection factors, GetStateDependent, GetElastoPlasticTangent, the moduli,
// the tensor operations, commitState, the WP-127 trace helpers -- see EXTRACT in
// the .py) into md_ref_extracted.inc, renaming ManzariDafalias:: -> MDRef::, and
// links the REAL OpenSees Vector.cpp / Matrix.cpp. So the reference is the
// production source itself, not a hand transcription.
//
// Lines printed (parsed by the .py):
//   BITS    <case> <calls> <bad> <dualbad> <paths0..5> <capHits> <forced> <lowp> <resets>
//   FD      <case> <id> <class> <errDual> <errTan2> <errFrozen> <errSym> <errIFT> <fdNoise> <ncols> <||D||/||Ce||>
//   MISMATCH <case> <call> <field>                  (first few only)
//   COST    <case> <us_double> <us_dual>
#include <Vector.h>
#include <Matrix.h>
#include <OPS_Globals.h>
#include <StandardStream.h>

#include <vector>
#include <atomic>
#include <climits>
#include <limits>
#include <math.h>
#include <cmath>
#include <cstring>
#include <cstdio>
#include <cstdlib>
#include <chrono>
#include <string>

#include <LadrunoSANISANDKernelGlue.h>
#include <LadrunoThreads.h>      // LadrunoOutputGuard: WP-258 wraps the vanilla bodies' opserr

// ----------------------------------------------------------------- link stubs
static StandardStream sserr;
OPS_Stream *opserrPtr = &sserr;
thread_local int ladruno_tlInRegion = 0;
// WP-258's LadrunoOutputGuard locks only inside a threaded region, which this check never enters.
void ladruno_outputLock(void) {}
void ladruno_outputUnlock(void) {}
// LAPACK for NewtonSol's three 6x6 inverses (ladrunoInvertLocal), test-local on
// every platform (no LAPACK is linked): a plain
// partial-pivot LU and the inverse from it. NOT bit-identical to MKL, and it
// need not be: the CPPM section compares the dual tangent with an FD of THIS
// executed map, never against an MSVC number.
extern "C" {
void DGESV(int*, int*, double*, int*, int*, double*, int*, int* info) { *info = -99; }
int DGETRF(int* M, int* N, double* A, int* LDA, int* ipiv, int* info)
{
    const int n = *N, ld = *LDA; *info = 0; (void)M;
    for (int k = 0; k < n; k++) {
        int p = k; double big = fabs(A[k + k*ld]);
        for (int i = k + 1; i < n; i++) if (fabs(A[i + k*ld]) > big) { big = fabs(A[i + k*ld]); p = i; }
        ipiv[k] = p + 1;
        if (big == 0.0) { if (*info == 0) *info = k + 1; continue; }
        if (p != k) for (int j = 0; j < n; j++) { double t = A[k + j*ld]; A[k + j*ld] = A[p + j*ld]; A[p + j*ld] = t; }
        for (int i = k + 1; i < n; i++) {
            A[i + k*ld] /= A[k + k*ld];
            for (int j = k + 1; j < n; j++) A[i + j*ld] -= A[i + k*ld] * A[k + j*ld];
        }
    }
    return 0;
}
int DGETRI(int* N, double* A, int* LDA, int* ipiv, double*, int*, int* info)
{
    const int n = *N, ld = *LDA; *info = 0;
    std::vector<double> X(n * n, 0.0);
    for (int i = 0; i < n; i++) X[i + i*n] = 1.0;
    for (int k = 0; k < n; k++) { int p = ipiv[k] - 1; if (p != k) for (int j = 0; j < n; j++) std::swap(X[k + j*n], X[p + j*n]); }
    for (int c = 0; c < n; c++) {
        for (int i = 0; i < n; i++) { double s = X[i + c*n]; for (int k = 0; k < i; k++) s -= A[i + k*ld] * X[k + c*n]; X[i + c*n] = s; }
        for (int i = n - 1; i >= 0; i--) { double s = X[i + c*n]; for (int k = i + 1; k < n; k++) s -= A[i + k*ld] * X[k + c*n]; X[i + c*n] = s / A[i + i*ld]; }
    }
    for (int j = 0; j < n; j++) for (int i = 0; i < n; i++) A[i + j*ld] = X[i + j*n];
    return 0;
}
// The same three under the Fortran names Matrix.cpp and ladrunoInvertLocal call off
// Windows (`#ifdef _WIN32` there): the gate links no LAPACK on any platform, so
// Zone-A (Ubuntu) needs them too. Matrix::Solve is never reached by the check.
#ifndef _WIN32
int dgesv_(int* N, int* NRHS, double* A, int* LDA, int* ipiv, double* B, int* LDB, int* info)
{ DGESV(N, NRHS, A, LDA, ipiv, B, LDB, info); return 0; }
int dgetrf_(int* M, int* N, double* A, int* LDA, int* ipiv, int* info) { return DGETRF(M, N, A, LDA, ipiv, info); }
int dgetri_(int* N, double* A, int* LDA, int* ipiv, double* w, int* lw, int* info) { return DGETRI(N, A, LDA, ipiv, w, lw, info); }
#endif
}

// ------------------------------------- the vanilla class, member for member
#define LADRUNO_ME_TRACE_WIDTH 5
struct LadrunoMESubstepTrace {
    std::vector<double> rec;
    int    capRecords;
    double dropped;
    LadrunoMESubstepTrace() : capRecords(0), dropped(0.0) {}
};
struct LadrunoMETraceSlot {
    LadrunoMESubstepTrace *p;
    LadrunoMETraceSlot() : p(0) {}
    LadrunoMETraceSlot(const LadrunoMETraceSlot &) : p(0) {}
    LadrunoMETraceSlot &operator=(const LadrunoMETraceSlot &) { p = 0; return *this; }
};
#define LADRUNO_INT_SAS_ME 129
struct MiniSas { bool allowed; bool refused; MiniSas() : allowed(false), refused(false) {} };

#include "md_ref_defines.inc"     // ManzariDafalias.cpp's INT_* and Windows fmax/fmin block

class MDRef {
  public:
    MDRef() : mEpsilon(6), mEpsilon_n(6), mSigma(6), mSigma_n(6), mEpsilonE(6), mEpsilonE_n(6),
              mAlpha(6), mAlpha_n(6), mAlpha_in(6), mAlpha_in_n(6), mDGamma(0), mDGamma_n(0),
              mFabric(6), mFabric_n(6), mCe(6,6), mCep(6,6), mCep_Consistent(6,6),
              mK(0), mG(0), massDen(0), mVoidRatio(0), mTolF(1e-7), mTolR(1e-7), mIter(0),
              mJacoType(1), mScheme(1), mTangType(2), mUseElasticTan(false),
              mStressCorrectionInUse(true), mHonorTolRInME(false), mUseCurrentVoidRatioInG(false),
              mMaxSubstepsInME(0), mSubstepsTakenInME(0), mSubstepCapHitInME(false),
              mLadrunoCPPMOnFail(0), mLadrunoCPPMMaxLevel(10), mLadrunoCPPMLineSearch(0),
              mLadrunoMEFallback(0), mLadrunoCPPMStart(0), mLadrunoCPPMTangentFix(0),
              mLadrunoCPPMRefused(false), mLadrunoInMEFallback(false),
              mLadrunoMEEnteredThisUpdate(false), mLadrunoLastPath(-1), mLadrunoLastElasticRatio(0),
              mEPS(0), m_Pmin(0), m_Presidual(0), m_PreElastic(0)
    { for (int i = 0; i < LMS_COUNT; i++) mLadrunoMEStats[i] = 0.0; }
    int getTag(void) const { return 7; }

    double m_G0, m_nu, m_e_init, m_Mc, m_c, m_lambda_c, m_e0, m_ksi, m_P_atm, m_m, m_h0, m_ch,
           m_nb, m_A0, m_nd, m_z_max, m_cz;
    Vector mEpsilon, mEpsilon_n, mSigma, mSigma_n, mEpsilonE, mEpsilonE_n, mAlpha, mAlpha_n,
           mAlpha_in, mAlpha_in_n;
    double mDGamma, mDGamma_n;
    Vector mFabric, mFabric_n;
    Matrix mCe, mCep, mCep_Consistent;
    double mK, mG, massDen, mVoidRatio;
    double mTolF, mTolR;
    char unsigned mIter, mJacoType, mScheme, mTangType;
    bool   mUseElasticTan;
    bool   mStressCorrectionInUse;
    bool   mHonorTolRInME;
    bool   mUseCurrentVoidRatioInG;
    int    mMaxSubstepsInME;
    int    mSubstepsTakenInME;
    bool   mSubstepCapHitInME;
    int    mLadrunoCPPMOnFail, mLadrunoCPPMMaxLevel, mLadrunoCPPMLineSearch, mLadrunoMEFallback,
           mLadrunoCPPMStart, mLadrunoCPPMTangentFix;
    bool   mLadrunoCPPMRefused, mLadrunoInMEFallback;
    enum {
        LMS_UPDATES = 0, LMS_ME_CALLS, LMS_SUBSTEPS, LMS_ACCEPTED,
        LMS_REJECTED_ERR, LMS_FORCED_DTMIN, LMS_FORCED_CLAMP,
        LMS_REJECTED_LOWP, LMS_ABANDON_LOWP, LMS_CAP_HITS, LMS_ENTRY_PMIN,
        LMS_PN_RESETS, LMS_MAX_ONE_UPDATE, LMS_LAST_SUBSTEPS, LMS_LAST_FORCED,
        LMS_LAST_ABANDON, LMS_LAST_CAP,
        LMS_CPPM_CALLS, LMS_CPPM_NEWTON_FAIL, LMS_CPPM_HALVINGS,
        LMS_CPPM_EXPL_FAIL, LMS_CPPM_EXPL_LOWP, LMS_CPPM_REFUSALS,
        LMS_ME_FALLBACKS, LMS_ME_FALLBACK_OK, LMS_LAST_CPPM_REFUSED,
        LMS_CPPM_GUESS_TRIES, LMS_CPPM_GUESS_OK, LMS_CPPM_LS_CUTS,
        LMS_COUNT
    };
    double mLadrunoMEStats[LMS_COUNT];
    bool   mLadrunoMEEnteredThisUpdate;
    int    mLadrunoLastPath;
    double mLadrunoLastElasticRatio;
    LadrunoMETraceSlot mLadrunoTrace;
    MiniSas mLadrunoSas;
    double mEPS, m_Pmin, m_Presidual, m_PreElastic;
    static char unsigned mElastFlag;

    static Vector mI1;
    static Matrix mIImix, mIIco, mIIcon, mIIdevCon;
    static const double one3, two3, root23, small;
    static const bool   debugFlag;

    // ---- verbatim vanilla methods (md_ref_extracted.inc) ----
    void ladrunoResetMEStats(void);
    void ladrunoTraceSubstep(double T, double dT, double err, int code, bool atMin);
    void ladrunoMELowP(double T, double dT, bool abandon, int code);
    int  commitState(void);
    void integrate();
    void elastic_integrator(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
                const Vector& NextStrain, Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha,
                double& NextVoidRatio, double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent);
#define MDREF_INTEGRATOR(NAME) void NAME(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain, \
                const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain, \
                Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric, \
                double& NextDGamma, double& NextVoidRatio,  double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent)
    MDREF_INTEGRATOR(explicit_integrator);
    MDREF_INTEGRATOR(ModifiedEuler);
    MDREF_INTEGRATOR(Stress_Correction);
    // never reached at IntScheme 1 (stubs, so the vanilla dispatch compiles)
    MDREF_INTEGRATOR(MaxEnergyInc) { std::abort(); }
    MDREF_INTEGRATOR(MaxStrainInc) { std::abort(); }
    MDREF_INTEGRATOR(ForwardEuler);
    MDREF_INTEGRATOR(RungeKutta4)  { std::abort(); }
    MDREF_INTEGRATOR(RungeKutta45) { std::abort(); }
    int BackwardEuler_CPPM(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
                const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
                Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
                double& NextDGamma, double& NextVoidRatio, double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent,
                int implicitLevel = 1);
    int    NewtonIter2(const Vector& xo, const Vector& inVar, Vector& sol, Matrix& aCepPart);
    int    NewtonSol(const Vector& x, const Vector &inVar, Vector& del, Matrix& Cep);
    Vector NewtonRes(const Vector &xo, const Vector &inVar);
    Vector SetManzariComponent(const Vector& stress, const Vector& alpha, const Vector& fabric, const double& dGamma);
    Vector SetManzariStateInVar(const Vector& nStrain, const Vector& cStrain, const Vector& cStress,
                const Vector& cEStrain, const Vector& cAlpha, const Vector& cFabric,
                const double& cVoidRatio, const double& nVoidRatio, const Vector& Alpha_in);
    int    Check(const Vector& TrialStress, const Vector& stress, const Vector& CurAlpha, const Vector& NextAlpha);
    Matrix SingleDot2_4(const Vector& v1, const Matrix& m1);
    Matrix Trans_SingleDot4T_2(const Matrix& m1, const Vector& v1);
    void ladrunoSasIntegrate(void) { std::abort(); }

    double IntersectionFactor(const Vector& CurStress, const Vector& CurStrain, const Vector& NextStrain, const Vector& CurAlpha,
                double a0, double a1);
    double IntersectionFactor_Unloading(const Vector& CurStress, const Vector& CurStrain, const Vector& NextStrain, const Vector& CurAlpha);
    double Macauley(double x);
    double MacauleyIndex(double x);
    double g(const double cos3theta, const double c);
    double GetF(const Vector& nStress, const Vector& nAlpha);
    double GetPSI(const double& e, const double& p);
    double GetLodeAngle(const Vector& n);
    void   GetElasticModuli(const Vector& sigma, const double& en, const double& en1,
                const Vector& nEStrain, const Vector& cEStrain, double &K, double &G);
    void   GetElasticModuli(const Vector& sigma, const double& en, double &K, double &G);
    void   GetElasticModuli(const Vector& sigma, const double& en, double &K, double &G, const double& D);
    Matrix GetStiffness(const double& K, const double& G);
    Matrix GetCompliance(const double& K, const double& G);
    void   GetStateDependent(const Vector &stress, const Vector &alpha, const Vector &fabric
                , const double &e, const Vector &alpha_in, Vector &n, Vector &d, Vector &b
                , double &cos3Theta, double &h, double &psi, double &alphaBtheta
                , double &alphaDtheta, double &b0, double& A, double& D, double& B
                , double& C, Vector& R);
    Matrix GetElastoPlasticTangent(const Vector& NextStress, const double& NextDGamma, const Vector& CurStrain, const Vector& NextStrain,
                const double& G, const double& K, const double& B, const double& C,const double& D, const double& h,
                const Vector& n, const Vector& d, const Vector& b);
    Vector GetNormalToYield(const Vector &stress, const Vector &alpha);
    double GetTrace(const Vector& v);
    Vector GetDevPart(const Vector& aV);
    Vector SingleDot(const Vector& v1, const Vector& v2);
    double DoubleDot2_2_Contr(const Vector& v1, const Vector& v2);
    double DoubleDot2_2_Cov(const Vector& v1, const Vector& v2);
    double DoubleDot2_2_Mixed(const Vector& v1, const Vector& v2);
    double GetNorm_Contr(const Vector& v);
    double GetNorm_Cov(const Vector& v);
    Matrix Dyadic2_2(const Vector& v1, const Vector& v2);
    Vector DoubleDot4_2(const Matrix& m1, const Vector& v1);
    Vector DoubleDot2_4(const Vector& v1, const Matrix& m1);
    Vector ToContraviant(const Vector& v1);
    Vector ToCovariant(const Vector& v1);
    Matrix ToContraviant(const Matrix& m1);
    Matrix ToCovariant(const Matrix& m1);
};

char unsigned MDRef::mElastFlag = 1;
const double  MDRef::one3   = 1.0/3.0 ;
const double  MDRef::two3   = 2.0/3.0;
const double  MDRef::root23 = sqrt(2.0/3.0);
const double  MDRef::small  = 1e-10;
const bool    MDRef::debugFlag = false;
Vector MDRef::mI1(6);
Matrix MDRef::mIImix(6,6), MDRef::mIIco(6,6), MDRef::mIIcon(6,6), MDRef::mIIdevCon(6,6);
// ManzariDafalias::initTensors, the four the extracted code reads
static struct InitT { InitT() {
    MDRef::mI1(0) = MDRef::mI1(1) = MDRef::mI1(2) = 1.0;
    for (int i = 0; i < 6; i++) MDRef::mIImix(i,i) = 1.0;
    MDRef::mIIco = MDRef::mIImix; MDRef::mIIco(3,3) = MDRef::mIIco(4,4) = MDRef::mIIco(5,5) = 2.0;
    MDRef::mIIcon = MDRef::mIImix; MDRef::mIIcon(3,3) = MDRef::mIIcon(4,4) = MDRef::mIIcon(5,5) = 0.5;
    Matrix vol(6,6); for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) vol(i,j) = 1.0;
    MDRef::mIIdevCon = MDRef::mIIcon - MDRef::one3*vol; } } initT_;

#include "md_ref_extracted.inc"

namespace K = ladruno_sanisand_kernel;
typedef ladruno_dual::Dual<6> D6;

// ------------------------------------------------------------- comparisons
static bool sameBits(double a, double b) { return std::memcmp(&a, &b, sizeof(double)) == 0; }
static bool sameV(const Vector& a, const Vector& b) { for (int i = 0; i < a.Size(); i++) if (!sameBits(a(i), b(i))) return false; return true; }
static bool sameM(const Matrix& a, const Matrix& b) { for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) if (!sameBits(a(i,j), b(i,j))) return false; return true; }
static bool sameT(const LadrunoMESubstepTrace& a, const LadrunoMESubstepTrace& b)
{
    if (a.rec.size() != b.rec.size() || !sameBits(a.dropped, b.dropped)) return false;
    for (size_t i = 0; i < a.rec.size(); i++) if (!sameBits(a.rec[i], b.rec[i])) return false;
    return true;
}
// every field integrate() can write
static const char* diffState(const MDRef& a, const MDRef& b)
{
    if (!sameV(a.mSigma, b.mSigma)) return "sigma";
    if (!sameV(a.mEpsilonE, b.mEpsilonE)) return "epsE";
    if (!sameV(a.mAlpha, b.mAlpha)) return "alpha";
    if (!sameV(a.mAlpha_in, b.mAlpha_in)) return "alpha_in";
    if (!sameV(a.mFabric, b.mFabric)) return "fabric";
    if (!sameBits(a.mDGamma, b.mDGamma)) return "dGamma";
    if (!sameBits(a.mVoidRatio, b.mVoidRatio)) return "voidRatio";
    if (!sameBits(a.mG, b.mG) || !sameBits(a.mK, b.mK)) return "GK";
    if (!sameM(a.mCe, b.mCe)) return "Ce";
    if (!sameM(a.mCep, b.mCep)) return "Cep";
    if (!sameM(a.mCep_Consistent, b.mCep_Consistent)) return "CepConsistent";
    if (a.mUseElasticTan != b.mUseElasticTan) return "useElasticTan";
    for (int i = 0; i < MDRef::LMS_COUNT; i++) if (!sameBits(a.mLadrunoMEStats[i], b.mLadrunoMEStats[i])) return "stats";
    if (a.mSubstepsTakenInME != b.mSubstepsTakenInME || a.mSubstepCapHitInME != b.mSubstepCapHitInME) return "substeps";
    if (a.mLadrunoMEEnteredThisUpdate != b.mLadrunoMEEnteredThisUpdate) return "entered";
    if (a.mLadrunoLastPath != b.mLadrunoLastPath || !sameBits(a.mLadrunoLastElasticRatio, b.mLadrunoLastElasticRatio)) return "path";
    if (a.mLadrunoCPPMRefused != b.mLadrunoCPPMRefused || a.mLadrunoSas.refused != b.mLadrunoSas.refused) return "flags";
    return 0;
}

// ------------------------------------------------------------------ cases
struct Case {
    const char *name;
    double Pmin, Presidual, PreElastic, TolF, TolR;
    bool honor, curVoid, stressCorr;
    int maxSub;
    double p0;
    int path;   // 0 drained triaxial + unload/reload; 1 undrained cyclic shear (liquefaction-like) with holds;
                // 2 random 3D; 3 volumetric extension through p = 0 (tension); 4 large-amplitude cyclic shear
    int meFallback = 0;   // -meFallback cppm (needs maxSub > 0): the glue's ME -> CPPM branch
};

static void setMaterial(MDRef& m, const Case& c)
{
    // Dafalias & Manzari (2004), Toyoura sand
    m.m_G0 = 125; m.m_nu = 0.05; m.m_e_init = 0.8; m.m_Mc = 1.25; m.m_c = 0.712; m.m_lambda_c = 0.019;
    m.m_e0 = 0.934; m.m_ksi = 0.7; m.m_P_atm = 100; m.m_m = 0.01; m.m_h0 = 7.05; m.m_ch = 0.968;
    m.m_nb = 1.1; m.m_A0 = 0.704; m.m_nd = 3.5; m.m_z_max = 4; m.m_cz = 600; m.massDen = 1.42;
    m.m_Pmin = c.Pmin; m.m_Presidual = c.Presidual; m.m_PreElastic = c.PreElastic;
    m.mTolF = c.TolF; m.mTolR = c.TolR; m.mHonorTolRInME = c.honor; m.mUseCurrentVoidRatioInG = c.curVoid;
    m.mStressCorrectionInUse = c.stressCorr; m.mMaxSubstepsInME = c.maxSub; m.mScheme = 1;
    m.mLadrunoMEFallback = c.meFallback;
    MDRef::mElastFlag = 1;
    for (int i = 0; i < 3; i++) { m.mSigma(i) = c.p0; m.mSigma_n(i) = c.p0; }
    m.mVoidRatio = m.m_e_init;
    m.commitState();
    m.mCe = m.GetStiffness(m.mK, m.mG);
    m.mCep = m.mCe; m.mCep_Consistent = m.mCe;
}

// the committed-state strain path (internal: compression positive, engineering shear)
static std::vector<std::vector<double> > makePath(const Case& c)
{
    std::vector<std::vector<double> > P;
    std::vector<double> e(6, 0.0);
    unsigned long long rng = 88172645463325252ull;
    auto rnd = [&]() { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return (double)(rng % 2000001) / 1000000.0 - 1.0; };
    if (c.path == 0) {
        double a = 4e-5;
        for (int k = 0; k < 120; k++) { e[0] += a; e[1] -= 0.25*a; e[2] -= 0.25*a; P.push_back(e); }
        for (int k = 0; k < 25; k++)  { e[0] -= a; e[1] += 0.25*a; e[2] += 0.25*a; P.push_back(e); }
        for (int k = 0; k < 60; k++)  { e[0] += 1.5*a; e[1] -= 0.4*a; e[2] -= 0.4*a; P.push_back(e); }
    } else if (c.path == 1 || c.path == 4) {
        const double gA = (c.path == 1) ? 0.004 : 0.012; const int nq = 50;
        for (int cyc = 0; cyc < ((c.path == 1) ? 5 : 8); cyc++)
            for (int k = 0; k < 4*nq; k++) {
                int q = k / nq, r = k % nq;
                double d = gA / nq * ((q == 0 || q == 3) ? 1.0 : -1.0);
                (void)r;
                e[3] += d;
                P.push_back(e);
                if (k % 37 == 5) P.push_back(e);     // a hold: the same strain again
            }
    } else if (c.path == 3) {
        for (int k = 0; k < 120; k++) {
            for (int i = 0; i < 3; i++) e[i] -= 1.5e-5;
            e[3] += 2e-5 * ((k / 30) % 2 ? -1.0 : 1.0);
            P.push_back(e);
        }
    } else {
        for (int k = 0; k < 250; k++) {
            for (int i = 0; i < 6; i++) e[i] += 3e-5 * rnd() + (i == 0 ? 1.2e-5 : 0.0);
            P.push_back(e);
        }
    }
    return P;
}

// state classes for the FD report
static std::string classify(const MDRef& ref, const MDRef& base, bool reset)
{
    const double p = MDRef::one3 * (ref.mSigma(0) + ref.mSigma(1) + ref.mSigma(2));
    const int path = ref.mLadrunoLastPath;
    if (path == 0) return "elastic";
    if (ref.mLadrunoMEStats[MDRef::LMS_LAST_FORCED] > 0) return "forced";
    if (p < 0.05 * ref.m_P_atm) return "lowp";
    if (reset) return "reversal";
    if (path == 2) return "transition";
    if (path == 4) return "unloadReload";
    if (ref.mLadrunoMEStats[MDRef::LMS_LAST_SUBSTEPS] > 3) return "multisub";
    (void)base;
    return "plastic";
}

// one double kernel run (the production glue) on a copy of `base` at strain eps
static MDRef runKernel(const MDRef& base, const Vector& eps, LadrunoMESubstepTrace* tr, long* diag)
{
    MDRef b = base;
    b.mEpsilon = eps;
    b.mLadrunoTrace.p = tr;
    diag[0] = diag[1] = 0;
    K::Glue<MDRef>::integrateME<double>(b, 0, diag);
    b.mLadrunoTrace.p = 0;
    return b;
}
static std::vector<int> codes(const LadrunoMESubstepTrace& t)
{
    std::vector<int> c;
    for (size_t i = 3; i < t.rec.size(); i += LADRUNO_ME_TRACE_WIDTH) c.push_back((int)t.rec[i]);
    return c;
}
static double frob(const double* A) { double s = 0; for (int i = 0; i < 36; i++) s += A[i]*A[i]; return sqrt(s); }
static double relErr(const double* A, const double* B)
{
    double d[36]; for (int i = 0; i < 36; i++) d[i] = A[i] - B[i];
    const double n = frob(B);
    return frob(d) / (n > 0 ? n : 1.0);
}

// ===================================================================== P3 ===
// IntScheme 2 (BackwardEuler_CPPM, vanilla, extracted): the kernel's residual is
// NewtonRes bit for bit; at every plain converged plastic return the IFT tangent
// (Dual<19> Jacobian + Dual<6> dR/deps, LU) is compared with a direction-safe
// Richardson FD of the executed CPPM map and with the CPPM's own TanType-2
// tangent (+CSigma, -cppmTangent fixed); and NewtonSol's analytic Newton step at
// the elastic trial is compared with the exact one (-J^-1 R).
//   CPPMBITS <case> <residual evaluations> <bad>
//   CPPMFD   <case> <id> <errIFT> <errT2> <fdNoise> <ncols> <errStep(mid-way iterate)> <mIter>
static void cppmKernelInputs(const MDRef& b, K::V6<double>& e, K::V6<double>& ce, K::V6<double>& cs,
                             K::V6<double>& cee, K::V6<double>& ca, K::V6<double>& cz, K::V6<double>& ain)
{
    for (int i = 0; i < 6; i++) {
        e[i] = b.mEpsilon(i); ce[i] = b.mEpsilon_n(i); cs[i] = b.mSigma_n(i); cee[i] = b.mEpsilonE_n(i);
        ca[i] = b.mAlpha_n(i); cz[i] = b.mFabric_n(i); ain[i] = b.mAlpha_in(i);
    }
}
static bool cppmPlain(const MDRef& before, const MDRef& after)
{
    const double* a = after.mLadrunoMEStats; const double* b = before.mLadrunoMEStats;
    return a[MDRef::LMS_CPPM_HALVINGS] == b[MDRef::LMS_CPPM_HALVINGS] &&
           a[MDRef::LMS_CPPM_EXPL_FAIL] == b[MDRef::LMS_CPPM_EXPL_FAIL] &&
           a[MDRef::LMS_CPPM_EXPL_LOWP] == b[MDRef::LMS_CPPM_EXPL_LOWP] &&
           a[MDRef::LMS_CPPM_REFUSALS] == b[MDRef::LMS_CPPM_REFUSALS] &&
           a[MDRef::LMS_CPPM_NEWTON_FAIL] == b[MDRef::LMS_CPPM_NEWTON_FAIL] && !after.mLadrunoCPPMRefused;
}

static void runCPPM()
{
    struct CC { const char* name; double Pmin, Presidual, TolR; double p0; int path; };
    const CC cases[] = {
        {"cppm_triax",       1e-1, 0.0, 1e-7,  100.0, 0},
        {"cppm_triax_tight", 1e-1, 0.0, 1e-12, 100.0, 0},
        {"cppm_rand_tight",  1e-1, 0.0, 1e-12, 100.0, 2},
        {"cppm_cyc_tight",   1e-1, 0.0, 1e-12, 80.0,  1},
    };
    for (const CC& cc : cases) {
        Case c = {cc.name, cc.Pmin, cc.Presidual, 0.0, 1e-7, cc.TolR, false, false, true, 0, cc.p0, cc.path};
        MDRef st;
        setMaterial(st, c);
        st.mScheme = 2;
        st.mLadrunoCPPMTangentFix = 1;    // the LadrunoSANISAND default (-cppmTangent fixed)
        std::vector<std::vector<double> > path = makePath(c);
        if (path.size() > 140) path.resize(140);
        long nres = 0, badres = 0;
        int id = 0;
        for (size_t s = 0; s < path.size(); s++) {
            Vector eps(6);
            for (int i = 0; i < 6; i++) eps(i) = path[s][i];
            MDRef base = st;
            MDRef a = base; a.mEpsilon = eps;
            a.integrate();
            const bool plain = cppmPlain(base, a) && a.mDGamma > 0.0;
            if (plain) {
                K::Params P = K::Glue<MDRef>::params(a);
                K::V6<double> e, ce, cs, cee, ca, cz, ain;
                cppmKernelInputs(a, e, ce, cs, cee, ca, cz, ain);
                // (i) the residual, bit for bit, at the converged point and at the trial
                Vector xs[2];
                xs[0] = a.SetManzariComponent(a.mSigma, a.mAlpha, a.mFabric, a.mDGamma);
                {
                    const double cvr = a.m_e_init - (1 + a.m_e_init) * a.GetTrace(a.mEpsilon_n);
                    double K0, G0; a.GetElasticModuli(a.mSigma_n, cvr, K0, G0);
                    Matrix C0 = a.GetStiffness(K0, G0);
                    Vector tr = a.mSigma_n + C0 * (eps - a.mEpsilon_n);
                    xs[1] = a.SetManzariComponent(tr, a.mAlpha_n, a.mFabric_n, 0.0);
                }
                const double vr = a.m_e_init - (1 + a.m_e_init) * a.GetTrace(eps);
                const Vector inVar = a.SetManzariStateInVar(eps, a.mEpsilon_n, a.mSigma_n, a.mEpsilonE_n, a.mAlpha_n,
                    a.mFabric_n, a.m_e_init - (1 + a.m_e_init) * a.GetTrace(a.mEpsilon_n), vr, a.mAlpha_in);
                for (int q = 0; q < 2; q++) {
                    Vector rv = a.NewtonRes(xs[q], inVar);
                    double xk[19], rk[19];
                    for (int i = 0; i < 19; i++) xk[i] = xs[q](i);
                    K::cppmResidual(P, xk, e, ce, cs, cee, ca, cz, vr, ain, a.mK, a.mG, rk);
                    nres++;
                    for (int i = 0; i < 19; i++) if (!sameBits(rk[i], rv(i))) { badres++; break; }
                }
                // (ii) the IFT tangent at the converged point
                double xc[19], Dift[36];
                for (int i = 0; i < 19; i++) xc[i] = xs[0](i);
                if (!K::cppmIFTTangent(P, xc, e, ce, cs, cee, ca, cz, ain, a.mK, a.mG, Dift)) continue;
                // (iii) NewtonSol's analytic Newton step vs the exact one (-J^-1 R) at a
                // mid-way iterate (half-way between the elastic trial and the root: at
                // the trial itself dGamma = 0 and every dGamma-weighted block vanishes)
                double errStep = -1.0;
                {
                    Vector del(19); Matrix cep(6,6);
                    MDRef w = a;
                    Vector xm = xs[1]; xm += xs[0]; xm *= 0.5;
                    if (w.NewtonSol(xm, inVar, del, cep) >= 0) {
                        double xt[19], J[361], R[19];
                        for (int i = 0; i < 19; i++) xt[i] = xm(i);
                        K::cppmResidual(P, xt, e, ce, cs, cee, ca, cz, vr, ain, a.mK, a.mG, R);
                        K::cppmJacobian(P, xt, e, ce, cs, cee, ca, cz, vr, ain, a.mK, a.mG, J);
                        for (int i = 0; i < 19; i++) R[i] = -R[i];
                        if (K::luSolve(19, J, 1, R)) {
                            double nd = 0, ne = 0;
                            for (int i = 0; i < 19; i++) { nd += (del(i) - R[i]) * (del(i) - R[i]); ne += R[i] * R[i]; }
                            errStep = sqrt(nd / (ne > 0 ? ne : 1.0));
                        }
                    }
                }
                // (iv) the FD of the executed CPPM map, direction-safe, Richardson
                double Dfd[36], Dfd2[36];
                int ncols = 0;
                for (int j = 0; j < 6; j++) {
                    bool done = false;
                    for (int sgn = 1; sgn >= -1 && !done; sgn -= 2) {
                        const double h = 4e-9 * sgn;
                        double col[3][6];
                        bool ok = true;
                        for (int hh = 0; hh < 3 && ok; hh++) {
                            const double hs = h / (hh == 0 ? 1.0 : (hh == 1 ? 2.0 : 4.0));
                            double fcol[3][6];
                            for (int m = 1; m <= 2; m++) {
                                MDRef r = base; r.mEpsilon = eps; r.mEpsilon(j) += m * hs;
                                r.integrate();
                                if (!sameV(r.mAlpha_in, a.mAlpha_in) || !cppmPlain(base, r) || !(r.mDGamma > 0.0) ||
                                    r.mIter != a.mIter) { ok = false; break; }
                                for (int i = 0; i < 6; i++) fcol[m][i] = r.mSigma(i);
                            }
                            if (!ok) break;
                            for (int i = 0; i < 6; i++)
                                col[hh][i] = (-3.0 * a.mSigma(i) + 4.0 * fcol[1][i] - fcol[2][i]) / (2.0 * hs);
                        }
                        if (!ok) continue;
                        for (int i = 0; i < 6; i++) {
                            Dfd[i*6 + j]  = (4.0 * col[2][i] - col[1][i]) / 3.0;
                            Dfd2[i*6 + j] = (4.0 * col[1][i] - col[0][i]) / 3.0;
                        }
                        done = true;
                        ncols++;
                    }
                    if (!done) for (int i = 0; i < 6; i++) { Dfd[i*6 + j] = Dift[i*6 + j]; Dfd2[i*6 + j] = Dift[i*6 + j]; }
                }
                double T2[36];
                for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) T2[i*6 + j] = a.mCep_Consistent(i, j);
                printf("CPPMFD %s %d %.3e %.3e %.3e %d %.3e %d\n", cc.name, id++, relErr(Dift, Dfd), relErr(T2, Dfd),
                       relErr(Dfd2, Dfd), ncols, errStep, (int)a.mIter);
            }
            st = a;
            st.commitState();
        }
        printf("CPPMBITS %s %ld %ld\n", cc.name, nres, badres);
    }
}

// review MINOR-4 (v_kmaxnan): the kernel's kmax/kmin against the vanilla file's own
// fmax/fmin spelling (md_ref_defines.inc: std::max/std::min on _WIN32, C99 elsewhere)
// on the operands where the two families differ: a NaN on either side, signed-zero ties
static int checkKmax()
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double v[] = {nan, 0.1, -0.0, 0.0, 1e-6, 0.5};
    int bad = 0, n = 0;
    for (double a : v)
        for (double b : v) {
            n++;
            if (!sameBits(K::kmax(a, b), fmax(a, b))) bad++;
            if (!sameBits(K::kmin(a, b), fmin(a, b))) bad++;
        }
    printf("KMAX %d %d\n", n, bad);
    return bad;
}

int main()
{
    checkKmax();
    // vanilla defaults (initialize()): Pmin 1e-4 Patm, Presidual 1e-2 Patm.
    // fork defaults (applyLadrunoConstants): Presidual 0, Pmin 1e-3 Patm.
    const Case cases[] = {
        {"van_triax",      1e-2, 1.0, 0.0, 1e-7, 1e-7, false, false, true, 0, 100.0, 0},
        {"van_cyclic",     1e-2, 1.0, 0.0, 1e-7, 1e-7, false, false, true, 0, 100.0, 1},
        {"fork_triax",     1e-1, 0.0, 0.0, 1e-7, 1e-7, false, false, true, 0, 100.0, 0},
        {"fork_cyclic",    1e-1, 0.0, 0.0, 1e-7, 1e-7, false, false, true, 0, 80.0,  1},
        {"fork_cyc_tolR",  1e-1, 0.0, 1.0, 1e-7, 1e-7, true,  false, true, 0, 50.0,  1},
        {"fork_curvoid",   1e-1, 0.0, 0.0, 1e-7, 1e-7, false, true,  true, 0, 100.0, 2},
        {"fork_lowp",      1e-1, 0.0, 0.0, 1e-7, 1e-6, true,  false, true, 0, 10.0,  1},
        {"fork_cap",       1e-1, 0.0, 0.0, 1e-7, 1e-8, true,  false, true, 6, 100.0, 2},
        {"fork_nocorr",    1e-1, 0.0, 0.0, 1e-7, 1e-7, false, false, false, 0, 100.0, 0},
        {"van_liq",        1e-2, 1.0, 0.0, 1e-7, 1e-7, false, false, true, 0, 30.0,  4},
        {"fork_liq",       1e-1, 0.0, 0.0, 1e-7, 1e-7, false, false, true, 0, 20.0,  4},
        {"fork_tension",   1e-1, 0.0, 0.0, 1e-7, 1e-7, false, false, true, 0, 2.0,   3},
        {"van_tension",    1e-2, 1.0, 0.0, 1e-7, 1e-7, false, false, true, 0, 2.0,   3},
        {"fork_forced",    1e-1, 0.0, 0.0, 1e-7, 1e-15, true, false, true, 14, 100.0, 2},
        // review MINOR-4: explicit_integrator's p_n < p_r reset (path 5) from a committed
        // tension state, and the glue's ME -> CPPM fallback (-meFallback cppm)
        {"van_pnreset",    1e-2, 1.0, 0.0, 1e-7, 1e-7, false, false, true, 0, -0.5, 2},
        {"fork_mefallback",1e-1, 0.0, 0.0, 1e-7, 1e-8, true, false, true, 6, 100.0, 2, 1},
    };
    for (const Case& c : cases) {
        MDRef st;
        setMaterial(st, c);
        const std::vector<std::vector<double> > path = makePath(c);
        long calls = 0, bad = 0, dualbad = 0;
        long paths[6] = {0,0,0,0,0,0};
        int printed = 0, fdId = 0;
        double tD = 0, tK = 0; long nTimed = 0;
        for (size_t s = 0; s < path.size(); s++) {
            Vector target(6);
            for (int i = 0; i < 6; i++) target(i) = path[s][i];
            // Newton-like iterates from the committed state: overshoot, undershoot, exact
            const double fac[3] = {1.35, 0.85, 1.0};
            for (int it = 0; it < 3; it++) {
                Vector eps(6);
                for (int i = 0; i < 6; i++) eps(i) = st.mEpsilon_n(i) + fac[it] * (target(i) - st.mEpsilon_n(i));
                MDRef base = st;                      // trial members carry the previous iterate
                // (A) vanilla, verbatim
                MDRef a = base; a.mEpsilon = eps;
                LadrunoMESubstepTrace ta, tb, tc; ta.capRecords = tb.capRecords = tc.capRecords = 100000;
                a.mLadrunoTrace.p = &ta;
                a.integrate();
                a.mLadrunoTrace.p = 0;
                // (B) the kernel through the production glue, T = double
                MDRef b = base; b.mEpsilon = eps; b.mLadrunoTrace.p = &tb;
                long diag0[2] = {0, 0};
                auto t0 = std::chrono::steady_clock::now();
                K::Glue<MDRef>::integrateME<double>(b, 0, diag0);
                auto t1 = std::chrono::steady_clock::now();
                b.mLadrunoTrace.p = 0;
                // (C) the same update in Dual<6>: its VALUE path must be bit-identical too
                MDRef cc = base; cc.mEpsilon = eps; cc.mLadrunoTrace.p = &tc;
                double D[36];
                auto t2 = std::chrono::steady_clock::now();
                K::Glue<MDRef>::integrateME<D6>(cc, D);
                auto t3 = std::chrono::steady_clock::now();
                cc.mLadrunoTrace.p = 0;
                tK += std::chrono::duration<double, std::micro>(t1 - t0).count();
                tD += std::chrono::duration<double, std::micro>(t3 - t2).count();
                nTimed++;
                calls++;
                if (a.mLadrunoLastPath >= 0 && a.mLadrunoLastPath <= 5) paths[a.mLadrunoLastPath]++;
                const char* f1 = diffState(a, b);
                if (f1 == 0 && !sameT(ta, tb)) f1 = "trace";
                if (f1) { bad++; if (printed < 5) { printf("MISMATCH %s %ld %s\n", c.name, calls, f1); printed++; } }
                const char* f2 = diffState(a, cc);
                if (f2 == 0 && !sameT(ta, tc)) f2 = "trace";
                if (f2) { dualbad++; if (printed < 5) { printf("MISMATCH %s %ld dual:%s\n", c.name, calls, f2); printed++; } }

                // ---- P2: the dual tangent against a one-sided, direction-safe FD of the map
                if (it == 2 && ((s % 4 == 1) || a.mLadrunoLastPath == 0) && !a.mSubstepCapHitInME &&
                    a.mLadrunoMEStats[MDRef::LMS_LAST_CAP] == 0.0) {   // not a CPPM-rescued update
                    const bool reset = !sameV(a.mAlpha_in, base.mAlpha_in_n);
                    const std::string cls = classify(a, base, reset);
                    const std::vector<int> c0 = codes(ta);
                    // second-order one-sided differences at h, h/2, h/4, Richardson-combined
                    // pairwise: Dfd = R(h/2, h/4) is the oracle, Dfd2 = R(h, h/2) its noise check.
                    // Direction-safe per column: the sign whose three runs keep alpha_in (not
                    // read on the elastic path), the path, the substep accept/reject record and
                    // the drift-correction / secant iteration counts of the base run.
                    double Dfd[36], Dfd2[36];
                    int ncols = 0;
                    double noise = 0.0;
                    for (int j = 0; j < 6; j++) {
                        bool done = false;
                        for (int sgn = 1; sgn >= -1 && !done; sgn -= 2) {
                            const double h = 4e-9 * sgn;
                            double col[3][6];
                            bool ok = true;
                            for (int hh = 0; hh < 3 && ok; hh++) {
                                const double hs = h / (hh == 0 ? 1.0 : (hh == 1 ? 2.0 : 4.0));
                                double fcol[3][6];
                                for (int m = 1; m <= 2; m++) {
                                    Vector ep = eps; ep(j) += m * hs;
                                    LadrunoMESubstepTrace tp; tp.capRecords = 100000;
                                    long dg[2];
                                    MDRef r = runKernel(base, ep, &tp, dg);
                                    if ((a.mLadrunoLastPath != 0 && !sameV(r.mAlpha_in, a.mAlpha_in)) ||
                                        r.mLadrunoLastPath != a.mLadrunoLastPath ||
                                        codes(tp) != c0 || r.mSubstepCapHitInME ||
                                        dg[0] != diag0[0] || dg[1] != diag0[1]) { ok = false; break; }
                                    for (int i = 0; i < 6; i++) fcol[m][i] = r.mSigma(i);
                                }
                                if (!ok) break;
                                for (int i = 0; i < 6; i++)
                                    col[hh][i] = (-3.0 * a.mSigma(i) + 4.0 * fcol[1][i] - fcol[2][i]) / (2.0 * hs);
                            }
                            if (!ok) continue;
                            for (int i = 0; i < 6; i++) {
                                Dfd[i*6 + j]  = (4.0 * col[2][i] - col[1][i]) / 3.0;
                                Dfd2[i*6 + j] = (4.0 * col[1][i] - col[0][i]) / 3.0;
                            }
                            done = true;
                            ncols++;
                        }
                        if (!done) for (int i = 0; i < 6; i++) { Dfd[i*6 + j] = D[i*6 + j]; Dfd2[i*6 + j] = D[i*6 + j]; }
                    }
                    noise = relErr(Dfd2, Dfd);
                    // today's TanType-2 tangent (the substep-chained product), the mutants
                    double T2[36], Dsym[36], Dfr[36], Dift[36];
                    for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) {
                        T2[i*6 + j] = a.mCep_Consistent(i, j);
                        Dsym[i*6 + j] = 0.5 * (D[i*6 + j] + D[j*6 + i]);
                    }
                    {   // mutants / variants, through the same glue with a params override
                        K::Params P = K::Glue<MDRef>::params(base);
                        P.freezeStepSize = true;
                        MDRef r1 = base; r1.mEpsilon = eps;
                        K::Glue<MDRef>::integrateME<D6>(r1, Dfr, 0, &P);
                        P.freezeStepSize = false; P.iftIntersection = true;
                        MDRef r2 = base; r2.mEpsilon = eps;
                        K::Glue<MDRef>::integrateME<D6>(r2, Dift, 0, &P);
                    }
                    if (getenv("LSK_DUMP") && strcmp(getenv("LSK_DUMP"), c.name) == 0 && fdId == atoi(getenv("LSK_ID"))) {
                        printf("DUMP dual | fd | TanType2 | TanType1 (rows)\n");
                        for (int i = 0; i < 6; i++) {
                            for (int j = 0; j < 6; j++) printf(" %10.4g", D[i*6 + j]);
                            printf(" |");
                            for (int j = 0; j < 6; j++) printf(" %10.4g", Dfd[i*6 + j]);
                            printf(" |");
                            for (int j = 0; j < 6; j++) printf(" %10.4g", T2[i*6 + j]);
                            printf(" |");
                            for (int j = 0; j < 6; j++) printf(" %10.4g", a.mCep(i, j));
                            printf("\n");
                        }
                        printf("DUMP p=%g q-ish=%g substeps=%g corr=%ld sec=%ld\n", MDRef::one3*(a.mSigma(0)+a.mSigma(1)+a.mSigma(2)),
                               a.mSigma(0)-a.mSigma(1), a.mLadrunoMEStats[MDRef::LMS_LAST_SUBSTEPS], diag0[0], diag0[1]);
                    }
                    double Ce[36];
                    for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) Ce[i*6 + j] = a.mCe(i, j);
                    printf("FD %s %d %s %.3e %.3e %.3e %.3e %.3e %.3e %d %.3e\n", c.name, fdId++, cls.c_str(),
                           relErr(D, Dfd), relErr(T2, Dfd), relErr(Dfr, Dfd), relErr(Dsym, Dfd),
                           relErr(Dift, Dfd), noise, ncols, frob(D) / frob(Ce));
                }
                st = a;    // continue from the vanilla answer (identical when BITS is clean)
            }
            st.commitState();
        }
        long capHits = (long)st.mLadrunoMEStats[MDRef::LMS_CAP_HITS];
        long forced  = (long)st.mLadrunoMEStats[MDRef::LMS_FORCED_DTMIN];
        long lowp    = (long)(st.mLadrunoMEStats[MDRef::LMS_REJECTED_LOWP] + st.mLadrunoMEStats[MDRef::LMS_ABANDON_LOWP]
                              + st.mLadrunoMEStats[MDRef::LMS_ENTRY_PMIN] + st.mLadrunoMEStats[MDRef::LMS_PN_RESETS]);
        printf("BITS %s %ld %ld %ld %ld %ld %ld %ld %ld %ld %ld %ld %ld %ld %ld\n", c.name, calls, bad, dualbad,
               paths[0], paths[1], paths[2], paths[3], paths[4], paths[5], capHits, forced, lowp,
               (long)st.mLadrunoMEStats[MDRef::LMS_SUBSTEPS], (long)st.mLadrunoMEStats[MDRef::LMS_ME_FALLBACKS]);
        printf("COST %s %.3f %.3f\n", c.name, tK / nTimed, tD / nTimed);
    }
    runCPPM();
    return 0;
}
