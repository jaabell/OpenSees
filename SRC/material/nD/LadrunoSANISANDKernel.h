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

// Authors: Nicolas Mora Bowen, Guppi (Ladruño)
// Created: 11/2026  (WP-272, dual-number program #1174, D-SAN)
//
// LadrunoSANISANDKernel -- the IntScheme-1 (ModifiedEuler) stress update of
// ManzariDafalias / LadrunoSANISAND, extracted from the vanilla class so it is
// written ONCE for any scalar:
//
//   * T = double                 the production path. LadrunoSANISAND::integrate()
//                                calls it (through LadrunoSANISANDKernelGlue.h)
//                                instead of ManzariDafalias::explicit_integrator /
//                                ModifiedEuler, and it performs exactly the
//                                operations of that vanilla code, in the same
//                                order (bit-identity gate: tests/
//                                ladruno_sanisand_kernel_check.cpp, which compiles
//                                the vanilla function bodies VERBATIM, extracted
//                                at test time from UWmaterials/ManzariDafalias.cpp);
//   * T = ladruno_dual::Dual<6>   the trial strain seeded => the exact derivative of
//                                the discrete map the material executes: the
//                                elastic trial, the intersection, every substep
//                                of the adaptive Modified Euler chain INCLUDING the
//                                step-size controller, the drift correction, with
//                                every value branch (accept/reject, forced
//                                acceptance at dT_min, alpha_in reset, low-p cuts)
//                                latched at its value. This is the algorithmic
//                                tangent `-dualTangent on` ships.
//
// What moved here (WP-272 P1), from ManzariDafalias.cpp:
//     explicit_integrator (the IntScheme-1 dispatch only), ModifiedEuler,
//     Stress_Correction, IntersectionFactor, IntersectionFactor_Unloading,
//     GetStateDependent, GetElastoPlasticTangent, GetElasticModuli (the two live
//     overloads, one body), GetStiffness, GetCompliance, GetF, GetPSI,
//     GetLodeAngle, GetNormalToYield, g, Macauley(Index), and the symmetric
//     tensor operations they use; plus integrate()'s alpha_in loading-reversal
//     test (chooseAlphaIn) and the WP-127 census/trace bookkeeping of
//     ModifiedEuler (through Ctx).
// What did NOT move: every other IntScheme (ForwardEuler, RungeKutta4/45, the
//     MaxStrain/MaxEnergy family, BackwardEuler_CPPM, SAS-ME), the elastic stage
//     (elastic_integrator), commitState. They still run the vanilla/fork code.
//
// Rules of the transcription (do not "tidy" them away -- each one is a bit):
//   * Vector/Matrix arithmetic is replayed in OpenSees' own loop order:
//     Matrix*Vector accumulates column by column into a zeroed result
//     (Matrix.cpp operator*), Matrix^Vector row by row, Matrix*Matrix in dgemm
//     j,k,i order with tmp = C(k,j)*1.0 (addMatrixProduct), Vector::operator/=
//     divides (and writes 1e200 on a zero divisor), and every `a*b*c` keeps the
//     vanilla left-to-right grouping. Matrices are stored column-major, like
//     Matrix.
//   * The 6x6 matrices (Ce, the continuum tangent, the chained "consistent"
//     tangent) never feed back into the state: they are computed in double
//     from value() of the T quantities, so both instantiations produce them
//     bit-identically and the dual pass costs no 6x6x6 dual products.
//   * Branches and tolerances read value(x) (LadrunoDual has no implicit
//     conversion). A local root (the elastic->plastic intersection) gets the
//     implicit-function step at its converged point (WP-262 rule 4).
//   * sqrt of an exactly-zero sum of squares returns a constant 0 (the
//     derivative of a norm at the origin is undefined; the value is unchanged,
//     sqrt(+0) == +0).
//
// Plain C++17 + <math.h>, no OpenSees dependency. The kernel never prints:
// warnings and the substep trace go through Ctx callbacks, so the class keeps
// printing exactly what it printed.

#ifndef LadrunoSANISANDKernel_h
#define LadrunoSANISANDKernel_h

#include <math.h>
#include <cmath>
#include <climits>
#include <limits>
#include <type_traits>
#include <LadrunoDual.h>
#include <LadrunoSANISANDKernelTypes.h>   // Ladruno WP-279: Params, DualRecord

namespace ladruno_sanisand_kernel {

using ladruno_dual::value;
using ladruno_dual::is_dual;

// --------------------------------------------------------------- constants --
// ManzariDafalias' static constants, same expressions (ManzariDafalias.cpp:105-108).
static const double one3   = 1.0 / 3.0;
static const double two3   = 2.0 / 3.0;
static const double root23 = sqrt(2.0 / 3.0);
static const double kSmall  = 1e-10;
static const double kI1[6] = { 1.0, 1.0, 1.0, 0.0, 0.0, 0.0 };   // mI1

// The WP-127 census columns this kernel writes. SAME indices as
// ManzariDafalias' LMS_* (static_assert'ed by the glue against the host's enum).
enum KStat {
    KS_UPDATES = 0, KS_ME_CALLS, KS_SUBSTEPS, KS_ACCEPTED,
    KS_REJECTED_ERR, KS_FORCED_DTMIN, KS_FORCED_CLAMP,
    KS_REJECTED_LOWP, KS_ABANDON_LOWP, KS_CAP_HITS, KS_ENTRY_PMIN,
    KS_PN_RESETS, KS_MAX_ONE_UPDATE, KS_LAST_SUBSTEPS, KS_LAST_FORCED,
    KS_LAST_ABANDON, KS_LAST_CAP,
    KS_COUNT
};

// Material constants and the seams of the vanilla class: `Params`, in
// LadrunoSANISANDKernelTypes.h (WP-279: the class records one per deferred dual tangent).

// The class's per-update bookkeeping, by pointer (any may be 0 = not kept).
struct Ctx {
    double *stats;              // mLadrunoMEStats (>= KS_COUNT entries)
    bool   *enteredThisUpdate;  // mLadrunoMEEnteredThisUpdate
    int    *substepsTaken;      // mSubstepsTakenInME
    bool   *capHit;             // mSubstepCapHitInME
    bool   *useElasticTan;      // mUseElasticTan
    int    *lastPath;           // mLadrunoLastPath
    double *lastElasticRatio;   // mLadrunoLastElasticRatio
    void   *self;
    void  (*trace)(void *self, double T, double dT, double err, int code, bool atMin);
    void  (*warnClamp)(void *self, double p);
    void  (*warnCap)(void *self, double T, double dT, double dTmin);
    // diagnostics for the tangent oracle only (0 in production): the summed
    // drift-correction iterations and intersection secant iterations of the
    // update, so a finite difference can tell when a perturbation changed them
    long   *corrIters;
    long   *secantIters;
    Ctx() : stats(0), enteredThisUpdate(0), substepsTaken(0), capHit(0), useElasticTan(0),
            lastPath(0), lastElasticRatio(0), self(0), trace(0), warnClamp(0), warnCap(0),
            corrIters(0), secantIters(0) {}
};

// ------------------------------------------------------------ containers ---
template <class T>
struct V6 {
    T v[6];
    T&       operator[](int i)       { return v[i]; }
    const T& operator[](int i) const { return v[i]; }
};

// 6x6, column-major like Matrix: (i,j) -> d[j*6 + i]
template <class S>
struct M6 {
    S d[36];
    S&       operator()(int i, int j)       { return d[j*6 + i]; }
    const S& operator()(int i, int j) const { return d[j*6 + i]; }
};

template <class T> inline V6<T> vzero() { V6<T> r; for (int i = 0; i < 6; i++) r[i] = T(0.0); return r; }
template <class T> inline V6<T> vI1()   { V6<T> r; for (int i = 0; i < 6; i++) r[i] = T(kI1[i]); return r; }
template <class S> inline M6<S> mzero() { M6<S> r; for (int i = 0; i < 36; i++) r.d[i] = S(0.0); return r; }

// Vector::operator+= / -= / *= / /=
template <class T> inline void vadd(V6<T>& a, const V6<T>& b) { for (int i = 0; i < 6; i++) a[i] += b[i]; }
template <class T> inline void vsub(V6<T>& a, const V6<T>& b) { for (int i = 0; i < 6; i++) a[i] -= b[i]; }
template <class T, class F> inline void vmul(V6<T>& a, const F& f) { for (int i = 0; i < 6; i++) a[i] *= f; }
template <class T, class F> inline void vdiv(V6<T>& a, const F& f)
{
    if (f == 0.0) { for (int i = 0; i < 6; i++) a[i] = T(1.0e200); }   // VECTOR_VERY_LARGE_VALUE
    else          { for (int i = 0; i < 6; i++) a[i] /= f; }
}
// Vector::operator+ / - (copy then +=), a*V == V*a (copy then *=), V/a
template <class T> inline V6<T> vplus(const V6<T>& a, const V6<T>& b)  { V6<T> r = a; vadd(r, b); return r; }
template <class T> inline V6<T> vminus(const V6<T>& a, const V6<T>& b) { V6<T> r = a; vsub(r, b); return r; }
template <class T, class F> inline V6<T> vscaled(const F& f, const V6<T>& a) { V6<T> r = a; vmul(r, f); return r; }
template <class T, class F> inline V6<T> vover(const V6<T>& a, const F& f)   { V6<T> r = a; vdiv(r, f); return r; }
// mI1 * f, as a Vector of the scalar type of f
template <class T> inline V6<T> I1times(const T& f) { V6<T> r = vI1<T>(); vmul(r, f); return r; }

template <class T> inline V6<double> vvalue(const V6<T>& a) { V6<double> r; for (int i = 0; i < 6; i++) r[i] = value(a[i]); return r; }

// Matrix * Vector (Matrix.cpp operator*(const Vector&)): column-major accumulate
template <class S, class T>
inline V6<T> mv(const M6<S>& M, const V6<T>& v)
{
    V6<T> r = vzero<T>();
    for (int i = 0; i < 6; i++)
        for (int j = 0; j < 6; j++)
            r[j] += M.d[i*6 + j] * v[i];
    return r;
}
// Matrix ^ Vector (transpose times), Matrix.cpp operator^(const Vector&)
template <class S, class T>
inline V6<T> mtv(const M6<S>& M, const V6<T>& v)
{
    V6<T> r = vzero<T>();
    for (int i = 0; i < 6; i++)
        for (int j = 0; j < 6; j++)
            r[i] += M.d[i*6 + j] * v[j];
    return r;
}
// Matrix * Matrix (addMatrixProduct(0.0, B, C, 1.0), dgemm j,k,i)
inline M6<double> mm(const M6<double>& B, const M6<double>& C)
{
    M6<double> A = mzero<double>();
    for (int j = 0; j < 6; j++)
        for (int k = 0; k < 6; k++) {
            const double tmp = C.d[j*6 + k] * 1.0;
            for (int i = 0; i < 6; i++)
                A.d[j*6 + i] += B.d[k*6 + i] * tmp;
        }
    return A;
}
inline void madd(M6<double>& A, const M6<double>& B) { for (int i = 0; i < 36; i++) A.d[i] += B.d[i]; }
inline void mscale(M6<double>& A, double f) { if (f == 1.0) return; for (int i = 0; i < 36; i++) A.d[i] *= f; }

// ------------------------------------------------- symmetric tensor ops ----
// (contravariant = stress-like, covariant = strain-like; ManzariDafalias.cpp:5864ff)
template <class T> inline T trace(const V6<T>& v) { return (v[0] + v[1] + v[2]); }

template <class T> inline V6<T> devPart(const V6<T>& a)
{
    T p = trace(a);
    V6<T> r = a;
    r[0] -= one3 * p;
    r[1] -= one3 * p;
    r[2] -= one3 * p;
    return r;
}

template <class T> inline V6<T> singleDot(const V6<T>& a, const V6<T>& b)
{
    V6<T> r;
    r[0] = a[0]*b[0] + a[3]*b[3] + a[5]*b[5];
    r[1] = a[3]*b[3] + a[1]*b[1] + a[4]*b[4];
    r[2] = a[5]*b[5] + a[4]*b[4] + a[2]*b[2];
    r[3] = 0.5*(a[0]*b[3] + a[3]*b[0] + a[3]*b[1] + a[1]*b[3] + a[5]*b[4] + a[4]*b[5]);
    r[4] = 0.5*(a[3]*b[5] + a[5]*b[3] + a[1]*b[4] + a[4]*b[1] + a[4]*b[2] + a[2]*b[4]);
    r[5] = 0.5*(a[0]*b[5] + a[5]*b[0] + a[3]*b[4] + a[4]*b[3] + a[5]*b[2] + a[2]*b[5]);
    return r;
}

// WP-273: the contractions in Dual<N>. ddContr/ddCov spell the Voigt weights as
// double(int(i > 2)) * a[i] * b[i], i.e. (c*a)*b: for i <= 2 that is a product by 0.0,
// for ddContr's i > 2 one by 1.0. With every operand finite, (0*a)*b is a signed zero
// in value and lanes, and adding it to a*b, then to r, changes no bit (r starts at +0
// and a round-to-nearest sum from +0 is never -0, and r + (+-0) == r); (1.0*a)*b is
// a*b bit for bit. So the Dual pass skips the zero terms and forms a*b once, and
// falls back to the verbatim loop when the result is not finite (an inf/NaN operand
// is the only case where the skipped terms could have mattered, and it always makes
// the short result non-finite). Half the N-lane products of the two contractions.
template <int N>
inline bool dualFinite(const ladruno_dual::Dual<N>& x)
{
    if (!std::isfinite(x.v)) return false;
    for (int k = 0; k < N; k++) if (!std::isfinite(x.d[k])) return false;
    return true;
}
inline bool dualFinite(double x) { return std::isfinite(x); }

template <class T> inline T ddContr(const V6<T>& a, const V6<T>& b)
{
    if constexpr (is_dual<T>::value) {
        T r = T(0.0);
        for (int i = 0; i < 3; i++) r += a[i] * b[i];
        for (int i = 3; i < 6; i++) { const T ab = a[i] * b[i]; r += ab + ab; }
        if (dualFinite(r)) return r;
    }
    T r = T(0.0);
    for (int i = 0; i < 6; i++)
        r += a[i] * b[i] + double(int(i > 2)) * a[i] * b[i];
    return r;
}
template <class T> inline T ddCov(const V6<T>& a, const V6<T>& b)
{
    if constexpr (is_dual<T>::value) {          // WP-273: see ddContr
        T r = T(0.0);
        for (int i = 0; i < 3; i++) r += a[i] * b[i];
        for (int i = 3; i < 6; i++) r += a[i] * b[i] - 0.5 * a[i] * b[i];
        if (dualFinite(r)) return r;
    }
    T r = T(0.0);
    for (int i = 0; i < 6; i++)
        r += a[i] * b[i] - double(int(i > 2)) * 0.5 * a[i] * b[i];
    return r;
}
template <class T> inline T ddMixed(const V6<T>& a, const V6<T>& b)
{
    T r = T(0.0);
    for (int i = 0; i < 6; i++)
        r += a[i] * b[i];
    return r;
}
// sqrt of a sum of squares; an exactly-zero sum returns a CONSTANT 0 (value unchanged)
template <class T> inline T sqrtSq(const T& s)
{
    if (s == 0.0) return T(0.0);
    return sqrt(s);
}
template <class T> inline T normContr(const V6<T>& v) { return sqrtSq(ddContr(v, v)); }
template <class T> inline T normCov(const V6<T>& v)   { return sqrtSq(ddCov(v, v)); }

template <class T> inline V6<T> toContra(const V6<T>& a) { V6<T> r = a; r[3] *= 0.5; r[4] *= 0.5; r[5] *= 0.5; return r; }
template <class T> inline V6<T> toCov(const V6<T>& a)    { V6<T> r = a; r[3] *= 2.0; r[4] *= 2.0; r[5] *= 2.0; return r; }

inline M6<double> dyadic(const V6<double>& a, const V6<double>& b)
{
    M6<double> r;
    for (int i = 0; i < 6; i++)
        for (int j = 0; j < 6; j++)
            r(i, j) = a[i] * b[j];
    return r;
}

// -------------------------------------------------------- model functions --
template <class T> inline T macauley(const T& x) { if (x > 0) return x; return T(0.0); }
inline double macauleyIndex(double x) { return (x > 0 ? 1.0 : 0.0); }

template <class T> inline T gfun(const T& cos3theta, double c)
{
    return 2 * c / ((1 + c) - (1 - c) * cos3theta);
}

template <class T>
inline T getF(const Params& P, const V6<T>& nStress, const V6<T>& nAlpha)
{
    V6<T> s = devPart(nStress);
    T p = one3 * trace(nStress) + P.Presidual;
    vsub(s, vscaled(p, nAlpha));
    return normContr(s) - root23 * P.m * p;
}

template <class T>
inline T getPSI(const Params& P, const T& e, const T& p)
{
    return e - (P.e0 - P.lambda_c * pow((p / P.P_atm), P.ksi));
}

// WP-273: lodeAngle from tr(n·n·n) already in hand (the same clamp, the same bits)
template <class T>
inline T lodeAngleTr(const T& nnnTr)
{
    T c3 = sqrt(6.0) * nnnTr;
    if (c3 > 1)  c3 = T(1);
    if (c3 < -1) c3 = T(-1);
    return c3;
}

template <class T>
inline T lodeAngle(const V6<T>& n)
{
    T c3 = sqrt(6.0) * trace(singleDot(n, singleDot(n, n)));
    if (c3 > 1)  c3 = T(1);
    if (c3 < -1) c3 = T(-1);
    return c3;
}

// GetElasticModuli(sigma, en, K, G) and (..., D): one body, D unused
template <class T>
inline void elasticModuli(const Params& P, const V6<T>& sigma, const T& en, T& K, T& G)
{
    T pn = one3 * trace(sigma) + P.PreElastic;
    if (pn <= P.Pmin) pn = T(P.Pmin);
    const T eG = P.useCurrentVoidRatioInG ? en : T(P.e_init);
    if (P.elastFlag == 0)
        G = P.G0 * P.P_atm * pow((2.97 - eG), 2) / (1 + eG);
    else
        G = P.G0 * P.P_atm * pow((2.97 - eG), 2) / (1 + eG) * sqrt(pn / P.P_atm);
    K = two3 * (1 + P.nu) / (1 - 2 * P.nu) * G;
}

template <class T>
inline M6<T> stiffness(const T& K, const T& G)
{
    M6<T> C = mzero<T>();
    T a = K + 4.0*one3 * G;
    T b = K - 2.0*one3 * G;
    C(0,0) = C(1,1) = C(2,2) = a;
    C(3,3) = C(4,4) = C(5,5) = G;
    C(0,1) = C(0,2) = C(1,2) = b;
    C(1,0) = C(2,0) = C(2,1) = b;
    return C;
}

template <class T>
inline M6<T> compliance(const T& K, const T& G)
{
    M6<T> D = mzero<T>();
    T a = 1 / (9*K) + 1 / (3*G);
    T b = 1 / (9*K) - 1 / (6*G);
    T c = 1 / G;
    D(0,0) = D(1,1) = D(2,2) = a;
    D(3,3) = D(4,4) = D(5,5) = c;
    D(0,1) = D(0,2) = D(1,2) = b;
    D(1,0) = D(2,0) = D(2,1) = b;
    return D;
}

template <class T>
inline V6<T> normalToYield(const Params& P, const V6<T>& stress, const V6<T>& alpha)
{
    T p = one3 * trace(stress) + P.Presidual;
    V6<T> n;
    if (fabs(p) < kSmall) {
        n = vzero<T>();
    } else {
        n = alpha; vmul(n, -p);
        vadd(n, devPart(stress));
        T normN = normContr(n);
        if (normN < kSmall) normN = T(1.0);
        vdiv(n, normN);
    }
    return n;
}

template <class T>
struct StateDep {
    V6<T> n, d, b, R;
    T cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, D, B, C;
    // WP-273: n·n and tr(n·n·n), computed once here; ModifiedEuler's temp4 and dSigma
    // read them instead of recomputing the same expressions (same values, bit for bit)
    V6<T> nn;
    T nnnTr;
};

template <class T>
inline void stateDependent(const Params& P, const V6<T>& stress, const V6<T>& alpha, const V6<T>& fabric,
                           const T& e, const V6<T>& alpha_in, StateDep<T>& s)
{
    T D_factor = T(1.0);
    T p = one3 * trace(stress) + P.Presidual;
    if (p < kSmall) p = T(kSmall);

    s.n = normalToYield(P, stress, alpha);

    V6<T> tmp0 = alpha; vsub(tmp0, alpha_in);
    T AlphaAlphaInDotN = ddContr(tmp0, s.n);

    s.psi = getPSI(P, e, p);
    s.nn = singleDot(s.n, s.n);
    s.nnnTr = trace(singleDot(s.n, s.nn));
    s.cos3Theta = lodeAngleTr(s.nnnTr);   // == lodeAngle(s.n), WP-273
    s.alphaBtheta = gfun(s.cos3Theta, P.c) * P.Mc * exp(-1.0 * P.nb * s.psi) - P.m;
    s.alphaDtheta = gfun(s.cos3Theta, P.c) * P.Mc * exp(P.nd * s.psi) - P.m;
    s.b0 = P.G0 * P.h0 * (1.0 - P.ch * e) / sqrt(p / P.P_atm);

    s.d = s.n; vmul(s.d, root23 * s.alphaDtheta); vsub(s.d, alpha);
    s.b = s.n; vmul(s.b, root23 * s.alphaBtheta); vsub(s.b, alpha);

    if (fabs(AlphaAlphaInDotN) < kSmall)
        s.h = T(1.0e10);
    else
        s.h = s.b0 / AlphaAlphaInDotN;

    s.A = P.A0 * (1 + macauley(ddContr(fabric, s.n)));
    s.D = s.A * ddContr(s.d, s.n);

    if (p < 0.05 * P.P_atm)
        D_factor = 1.0 / (1.0 + (exp(7.6349 - 7.2713 * 101.0 / P.P_atm * p)));
    else
        D_factor = T(1.0);
    s.D *= D_factor;

    s.B = 1.0 + 1.5 * (1 - P.c) / P.c * gfun(s.cos3Theta, P.c) * s.cos3Theta;
    s.C = 3.0 * sqrt(1.5) * (1 - P.c) / P.c * gfun(s.cos3Theta, P.c);

    s.R = s.n; vmul(s.R, s.B);
    tmp0 = vI1<T>(); vmul(tmp0, -1.0 * one3); vadd(tmp0, s.nn); vmul(tmp0, s.C);
    V6<T> tmp1 = vI1<T>(); vmul(tmp1, one3 * s.D);
    vsub(s.R, tmp0); vadd(s.R, tmp1);
}

// GetElastoPlasticTangent, in double (it never feeds the state)
inline M6<double> epTangent(const Params& P, const V6<double>& NextStress, double NextDGamma,
                            double G, double K, double B, double C, double D, double h,
                            const V6<double>& n, const V6<double>& b)
{
    double p = one3 * trace(NextStress) + P.Presidual;
    p = (p < kSmall + P.Presidual) ? kSmall + P.Presidual : p;
    V6<double> r = devPart(NextStress); vdiv(r, p);
    double Kp = two3 * p * h * ddContr(b, n);

    M6<double> aC = stiffness(K, G);
    V6<double> temp0 = n; vmul(temp0, B);
    V6<double> temp1 = vI1<double>(); vmul(temp1, -1.0 * one3); vadd(temp1, singleDot(n, n)); vmul(temp1, C);
    V6<double> temp2 = vI1<double>(); vmul(temp2, one3 * D);
    vsub(temp0, temp1); vadd(temp0, temp2);
    V6<double> R = toCov(temp0);

    temp1 = mv(aC, R);
    temp0 = vI1<double>(); vmul(temp0, -1.0 * one3 * ddContr(n, r)); vadd(temp0, n);
    temp0 = toCov(temp0);
    temp2 = mtv(aC, temp0);
    double temp3 = ddMixed(temp2, R) + Kp;
    if (fabs(temp3) < kSmall) return aC;

    M6<double> aCep = dyadic(temp1, temp2);
    mscale(aCep, -1.0 * macauleyIndex(NextDGamma) / temp3);
    madd(aCep, aC);
    return aCep;
}

template <class T>
inline M6<double> epTangentT(const Params& P, const V6<T>& NextStress, const T& NextDGamma,
                             const T& G, const T& K, const StateDep<T>& s)
{
    return epTangent(P, vvalue(NextStress), value(NextDGamma), value(G), value(K),
                     value(s.B), value(s.C), value(s.D), value(s.h), vvalue(s.n), vvalue(s.b));
}

// ------------------------------------------------- the intersection roots --
// IntersectionFactor: secant/regula falsi for f(CurStress + a Ce(K1,G1):d_eps) = 0
template <class T>
inline T intersectionFactor(const Params& P, Ctx& X, const V6<T>& CurStress, const V6<T>& CurStrain,
                            const V6<T>& NextStrain, const V6<T>& CurAlpha, double a0in, double a1in)
{
    T a0 = T(a0in), a1 = T(a1in);
    T a = a0;
    T G, K, vR, f, f0, f1;
    V6<T> dSigma, dSigma0, dSigma1, strainInc;

    strainInc = vminus(NextStrain, CurStrain);

    vR = P.e_init - (1 + P.e_init) * trace(vplus(CurStrain, vscaled(a0, strainInc)));
    elasticModuli(P, CurStress, vR, K, G);
    dSigma0 = vscaled(a0, mv(stiffness(K, G), strainInc));
    f0 = getF(P, vplus(CurStress, dSigma0), CurAlpha);

    vR = P.e_init - (1 + P.e_init) * trace(vplus(CurStrain, vscaled(a1, strainInc)));
    elasticModuli(P, CurStress, vR, K, G);
    dSigma1 = vscaled(a1, mv(stiffness(K, G), strainInc));
    f1 = getF(P, vplus(CurStress, dSigma1), CurAlpha);

    bool converged = false;
    for (int i = 1; i <= 10; i++)
    {
        if (X.secantIters) ++*X.secantIters;
        a = a1 - f1 * (a1 - a0) / (f1 - f0);
        dSigma = vscaled(a, mv(stiffness(K, G), strainInc));
        f = getF(P, vplus(CurStress, dSigma), CurAlpha);
        if (fabs(f) < P.TolF) { converged = true; break; }
        if (f * f0 < 0) {
            a1 = a;
            f1 = f;
        } else {
            f1 = f1 * f0 / (f0 + f);
            a0 = a;
            f0 = f;
        }
        if (i == 10) { a = T(0); break; }
    }
    bool clamped = false;
    if (a > 1 - kSmall) { a = T(1.0); clamped = true; }
    if (a < kSmall)     { a = T(0.0); clamped = true; }

    // WP-262 rule 4: the derivative of the ROOT, not of the last secant iterate.
    // f(a, eps) = getF(CurStress + a C(K,G):strainInc) with the moduli of the last
    // evaluation (vanilla's); f_a by a one-direction dual on the values.
    if constexpr (is_dual<T>::value) {
        if (P.iftIntersection && converged && !clamped) {
            typedef ladruno_dual::Dual<1> D1;
            const M6<T> Cs = stiffness(K, G);
            V6<D1> sD, aD;
            const V6<T> CdE = mv(Cs, strainInc);
            D1 aa = D1::variable(value(a), 0);
            for (int i = 0; i < 6; i++) {
                sD[i] = D1(value(CurStress[i])) + aa * value(CdE[i]);
                aD[i] = D1(value(CurAlpha[i]));
            }
            const double fa = getF(P, sD, aD).d[0];
            if (fa != 0.0 && std::isfinite(fa)) {
                T fT = getF(P, vplus(CurStress, vscaled(a, CdE)), CurAlpha);
                T corr = fT / fa;
                ladruno_dual::zero_value(corr);
                a -= corr;
            }
        }
    }
    return a;
}

template <class T>
inline T intersectionFactorUnloading(const Params& P, Ctx& X, const V6<T>& CurStress, const V6<T>& CurStrain,
                                     const V6<T>& NextStrain, const V6<T>& CurAlpha)
{
    double a = 0.0, a0 = 0.0, a1 = 1.0, da;
    T G, K, vR, f;
    int nSub = 20;
    V6<T> dSigma, strainInc;

    strainInc = vminus(NextStrain, CurStrain);

    vR = P.e_init - (1 + P.e_init) * trace(CurStrain);
    elasticModuli(P, CurStress, vR, K, G);
    dSigma = mv(stiffness(K, G), strainInc);

    for (int i = 1; i < nSub; i++)
    {
        da = (a1 - a0) / 2.0;
        a = a1 - da;
        f = getF(P, vplus(CurStress, vscaled(a, dSigma)), CurAlpha);
        if (f > P.TolF) {
            a1 = a;
        } else if (f < -P.TolF) {
            a0 = a;
            break;
        } else {
            if (X.secantIters) *X.secantIters += 100000;   // diagnostic: returned a bisection point
            return T(a);
        }
        if (i == nSub)
            return T(0.0);
    }
    if (X.secantIters) *X.secantIters += 1000;   // diagnostic: the bisection exit taken
    return intersectionFactor(P, X, CurStress, CurStrain, NextStrain, CurAlpha, a0, a1);
}

// ------------------------------------------------------- Stress_Correction --
template <class T>
inline void stressCorrection(const Params& P, Ctx& X,
        const V6<T>& CurStress, const V6<T>& CurStrain, const V6<T>& CurElasticStrain,
        const V6<T>& CurAlpha, const V6<T>& CurFabric, const V6<T>& alpha_in, const V6<T>& NextStrain,
        V6<T>& NextElasticStrain, V6<T>& NextStress, V6<T>& NextAlpha, V6<T>& NextFabric,
        T& NextDGamma, T& NextVoidRatio, T& G, T& K,
        M6<double>& aC, M6<double>& aCep, M6<double>& aCep_Consistent)
{
    (void)CurStrain; (void)NextStrain;
    if (!P.stressCorrectionInUse) return;

    StateDep<T> s;
    V6<T> devStress, dSigmaP, aBar, r, dfrOverdSigma, dfrOverdAlpha;
    T p, fr, lambda;
    int maxIter = 50;

    p = one3 * trace(NextStress) + P.Presidual;
    if (p < P.Pmin + P.Presidual)
    {
        p = T(P.Pmin + P.Presidual);
        // (vanilla's `if (false) { ... }` low-p Newton block is dead code)
        NextStress = I1times(p);
        NextAlpha = vzero<T>();
        return;
    } else {
        fr = getF(P, NextStress, NextAlpha);

        if (fabs(fr) < P.TolF)
        {
            return;
        } else {
            V6<T> nStress = NextStress;
            V6<T> nAlpha  = NextAlpha;
            for (int i = 1; i <= maxIter; i++)
            {
                if (X.corrIters) ++*X.corrIters;
                devStress = devPart(nStress);

                const M6<T> aCT = stiffness(K, G);
                aC = stiffness(value(K), value(G));

                stateDependent(P, nStress, nAlpha, NextFabric, NextVoidRatio, alpha_in, s);

                dSigmaP = mv(aCT, toCov(s.R));
                aBar = vscaled(two3 * s.h, s.b);
                r = vover(devStress, p);
                dfrOverdSigma = vminus(s.n, I1times(one3 * ddContr(s.n, r)));
                dfrOverdAlpha = vscaled(-p, s.n);
                lambda = fr / (ddContr(dfrOverdSigma, dSigmaP) - ddContr(dfrOverdAlpha, aBar));

                if (fabs(getF(P, vminus(nStress, vscaled(lambda, dSigmaP)), vplus(nAlpha, vscaled(lambda, aBar)))) < fabs(fr))
                {
                    vsub(nStress, vscaled(lambda, dSigmaP));
                    vadd(nAlpha, vscaled(lambda, aBar));
                } else {
                    lambda = fr / ddContr(dfrOverdSigma, dfrOverdSigma);
                    if (fabs(getF(P, vminus(nStress, vscaled(lambda, dfrOverdSigma)), nAlpha)) < fabs(fr))
                        vsub(nStress, vscaled(lambda, dfrOverdSigma));
                    else
                        return;
                }

                fr = getF(P, nStress, nAlpha);
                if (fabs(fr) < P.TolF)
                {
                    NextStress = nStress;
                    NextAlpha  = nAlpha;
                    break;
                }

                if (i == maxIter)
                {
                    if (getF(P, CurStress, NextAlpha) < P.TolF)
                    {
                        V6<T> dSigma = vminus(NextStress, CurStress);
                        double alpha_up = 1.0;
                        double alpha_mid = 0.5;
                        double alpha_down = 0.0;
                        T fr_old = getF(P, vplus(CurStress, vscaled(alpha_mid, dSigma)), NextAlpha);
                        for (int jj = 0; jj < maxIter; jj++)
                        {
                            if (fr_old < 0.0) {
                                alpha_down = alpha_mid;
                                alpha_mid = 0.5 * (alpha_up + alpha_mid);
                            } else {
                                alpha_up = alpha_mid;
                                alpha_mid = 0.5 * (alpha_down + alpha_mid);
                            }
                            fr_old = getF(P, vplus(CurStress, vscaled(alpha_mid, dSigma)), NextAlpha);
                            if (fabs(fr_old) < P.TolF) {
                                NextStress = vplus(CurStress, vscaled(alpha_mid, dSigma));
                                break;
                            }
                            // vanilla's `if (jj == maxIter) opserr << ...` is unreachable
                        }
                    } else {
                        NextStress = CurStress;
                        NextAlpha  = CurAlpha;
                        NextFabric = CurFabric;
                    }
                }

                p = one3 * trace(NextStress) + P.Presidual;
            }
            NextElasticStrain = vplus(CurElasticStrain, mv(compliance(K, G), vminus(NextStress, CurStress)));
            aCep = epTangentT(P, NextStress, NextDGamma, G, K, s);
            aCep_Consistent = aCep;
        }
    }
}

// ------------------------------------------------------------ bookkeeping --
inline void kstat(Ctx& X, int i, double inc) { if (X.stats) X.stats[i] += inc; }
inline void ktrace(Ctx& X, double T, double dT, double err, int code, bool atMin)
{
    if (X.trace) X.trace(X.self, T, dT, err, code, atMin);
}
// ladrunoMELowP
inline void kLowP(Ctx& X, double T, double dT, bool abandon, int code)
{
    if (abandon) {
        kstat(X, KS_ABANDON_LOWP, 1.0);
        kstat(X, KS_LAST_ABANDON, 1.0);
        ktrace(X, T, dT, std::numeric_limits<double>::quiet_NaN(), 6, true);
    } else {
        kstat(X, KS_REJECTED_LOWP, 1.0);
        ktrace(X, T, dT, std::numeric_limits<double>::quiet_NaN(), code, false);
    }
}

// fmax / fmin as ManzariDafalias.cpp spells them: on Windows that file
// `#define`s fmax as std::max and fmin as std::min (ManzariDafalias.cpp:36-40),
// which differ from C99 fmax/fmin on a NaN operand ((a < b) ? b : a returns the
// FIRST operand when either is NaN) and pick the first operand on a tie (the
// sign of zero). The kernel must make the same choice on the same platform.
#if defined(_WIN32) || defined(_WIN64)
template <class A, class B> inline A kmax(const A& a, const B& b) { const A bb = A(b); return (a < bb) ? bb : a; }
template <class A, class B> inline A kmin(const A& a, const B& b) { const A bb = A(b); return (bb < a) ? bb : a; }
#else
template <class A, class B> inline A kmax(const A& a, const B& b) { return fmax(a, b); }
template <class A, class B> inline A kmin(const A& a, const B& b) { return fmin(a, b); }
#endif

// strip the derivative of a step-size quantity (Params::freezeStepSize)
template <class T> inline void freezeIf(const Params& P, T& x)
{
    if constexpr (is_dual<T>::value) { if (P.freezeStepSize) x = T(value(x)); }
    else { (void)P; (void)x; }
}

// ----------------------------------------------------------- ModifiedEuler --
template <class T>
inline void modifiedEuler(const Params& P, Ctx& X,
        const V6<T>& CurStress, const V6<T>& CurStrain, const V6<T>& CurElasticStrain,
        const V6<T>& CurAlpha, const V6<T>& CurFabric, const V6<T>& alpha_in, const V6<T>& NextStrain,
        V6<T>& NextElasticStrain, V6<T>& NextStress, V6<T>& NextAlpha, V6<T>& NextFabric,
        T& NextDGamma, T& NextVoidRatio, T& G, T& K,
        M6<double>& aC, M6<double>& aCep, M6<double>& aCep_Consistent)
{
    T dVolStrain;
    V6<T> dDevStrain, r, dStrain, tmp0, tmp1, tmp2, tmp3;
    StateDep<T> s;
    T p, Kp;

    T Tt = T(0.0), dT = T(1.0);
    const double dT_min = 1e-6, TolE = P.honorTolRInME ? P.TolR : 1e-4;

    V6<T> nStress, nAlpha, nFabric;
    V6<T> dSigma1 = vzero<T>(), dSigma2 = vzero<T>(), dAlpha1 = vzero<T>(), dAlpha2 = vzero<T>(),
          dFabric1 = vzero<T>(), dFabric2 = vzero<T>(), dPStrain1 = vzero<T>(), dPStrain2 = vzero<T>();
    M6<double> aCep1 = mzero<double>(), aCep2 = mzero<double>(), aCep_thisStep = mzero<double>(), aD;
    T temp4, curStepError, q = T(1.0);

    dStrain = NextStrain; vsub(dStrain, CurStrain);
    NextElasticStrain = CurElasticStrain; vadd(NextElasticStrain, dStrain);

    if (X.enteredThisUpdate && !*X.enteredThisUpdate) {
        *X.enteredThisUpdate = true;
        if (X.stats) {
            X.stats[KS_LAST_SUBSTEPS] = 0.0;
            X.stats[KS_LAST_FORCED]   = 0.0;
            X.stats[KS_LAST_ABANDON]  = 0.0;
            X.stats[KS_LAST_CAP]      = 0.0;
        }
    }
    kstat(X, KS_ME_CALLS, 1.0);

    aC = stiffness(value(K), value(G));
    aD = compliance(value(K), value(G));
    aCep = aC;

    NextStress = CurStress;
    NextAlpha = CurAlpha;
    NextFabric = CurFabric;

    p = one3 * trace(NextStress) + P.Presidual;
    if (p < P.Pmin + P.Presidual)
    {
        kstat(X, KS_ENTRY_PMIN, 1.0);
        if (X.warnClamp) X.warnClamp(X.self, value(p));
        NextStress = vplus(devPart(NextStress), I1times(T(P.Pmin)));
        p = one3 * trace(NextStress) + P.Presidual;
    }
    aCep_Consistent = mzero<double>();

    while (Tt < 1.0)
    {
        if (X.substepsTaken && *X.substepsTaken < INT_MAX)
            ++*X.substepsTaken;
        kstat(X, KS_SUBSTEPS, 1.0);
        kstat(X, KS_LAST_SUBSTEPS, 1.0);
        if (X.stats && X.stats[KS_LAST_SUBSTEPS] > X.stats[KS_MAX_ONE_UPDATE])
            X.stats[KS_MAX_ONE_UPDATE] = X.stats[KS_LAST_SUBSTEPS];
        if (P.maxSubstepsInME > 0 && X.substepsTaken && *X.substepsTaken > P.maxSubstepsInME) {
            if (X.capHit) *X.capHit = true;
            kstat(X, KS_CAP_HITS, 1.0);
            if (X.stats) X.stats[KS_LAST_CAP] = 1.0;
            ktrace(X, value(Tt), value(dT), std::numeric_limits<double>::quiet_NaN(), 7, dT == dT_min);
            if (X.warnCap) X.warnCap(X.self, value(Tt), value(dT), dT_min);
            return;
        }

        // the void ratio at CurStrain + T*dStrain (ADR-86 PR-2 fix)
        tmp0 = dStrain; vmul(tmp0, Tt); vadd(tmp0, CurStrain);
        NextVoidRatio = P.e_init - (1 + P.e_init) * trace(tmp0);

        dVolStrain = dT * trace(dStrain);
        dDevStrain = vscaled(dT, devPart(dStrain));

        // Delta 1
        p = one3 * trace(NextStress) + P.Presidual;
        stateDependent(P, NextStress, NextAlpha, NextFabric, NextVoidRatio, alpha_in, s);

        r = devPart(NextStress); vdiv(r, p);
        Kp = two3 * p * s.h * ddContr(s.b, s.n);

        temp4 = (Kp + 2.0*G*(s.B - s.C*s.nnnTr)
            - K*s.D*ddContr(s.n, r));

        if (fabs(temp4) < kSmall)
        {
            dSigma1 = vzero<T>();
            dAlpha1 = vzero<T>();
            dFabric1 = vzero<T>();
            dPStrain1 = vplus(dDevStrain, I1times(dVolStrain));
        } else {
            NextDGamma = (2.0*G*ddMixed(s.n, dDevStrain) - K*dVolStrain*ddContr(s.n, r)) / temp4;

            if (NextDGamma < -kSmall)
            {
                NextDGamma = T(0.0);
                dSigma1 = vplus(vscaled(2.0*G, toContra(dDevStrain)), I1times(K*dVolStrain));
                dAlpha1 = vscaled(3.0, vminus(vover(devPart(vplus(NextStress, dSigma1)), trace(vplus(NextStress, dSigma1))),
                                              vover(devPart(NextStress), trace(NextStress))));
                dFabric1 = vzero<T>();
                dPStrain1 = vzero<T>();
                if (X.useElasticTan) *X.useElasticTan = true;
            } else {
                tmp0 = vI1<T>(); vmul(tmp0, K * dVolStrain);
                tmp1 = s.n; vmul(tmp1, s.B);
                tmp2 = vI1<T>(); vmul(tmp2, -1.0 / 3.0); vadd(tmp2, s.nn); vmul(tmp2, s.C);
                vsub(tmp1, tmp2); vmul(tmp1, 2.0 * G);
                tmp3 = vI1<T>(); vmul(tmp3, K * s.D); vadd(tmp1, tmp3); vmul(tmp1, -macauley(NextDGamma));
                dSigma1 = toContra(dDevStrain); vmul(dSigma1, 2.0 * G);
                vadd(dSigma1, tmp0); vadd(dSigma1, tmp1);

                dAlpha1 = s.b; vmul(dAlpha1, macauley(NextDGamma) * two3 * s.h);
                dFabric1 = s.n;
                vmul(dFabric1, P.z_max);
                vadd(dFabric1, NextFabric);
                vmul(dFabric1, -1.0 * macauley(NextDGamma) * P.cz * macauley(-1.0 * s.D));
                dPStrain1 = toCov(s.R); vmul(dPStrain1, NextDGamma);
            }
            aCep1 = epTangentT(P, vplus(NextStress, dSigma1), NextDGamma, G, K, s);
        }

        // Delta 2
        tmp0 = NextStress; vadd(tmp0, dSigma1);
        p = one3 * trace(tmp0) + P.Presidual;

        if (p < P.Presidual)
        {
            if (dT == dT_min) {
                kLowP(X, value(Tt), value(dT), true, 4);
                return;
            }
            kLowP(X, value(Tt), value(dT), false, 4);
            dT = kmax(0.1 * dT, dT_min);
            freezeIf(P, dT);
            continue;
        }

        tmp1 = vzero<T>(); vadd(tmp1, NextAlpha); vadd(tmp1, dAlpha1);
        tmp2 = vzero<T>(); vadd(tmp2, NextFabric); vadd(tmp2, dFabric1);
        stateDependent(P, tmp0, tmp1, tmp2, NextVoidRatio, alpha_in, s);
        r = devPart(tmp0); vdiv(r, p);
        Kp = two3 * p * s.h * ddContr(s.b, s.n);

        temp4 = (Kp + 2.0*G*(s.B - s.C*s.nnnTr)
            - K*s.D*ddContr(s.n, r));

        if (fabs(temp4) < kSmall)
        {
            dSigma2 = vzero<T>();
            dAlpha2 = vzero<T>();
            dFabric2 = vzero<T>();
            dPStrain2 = vplus(dDevStrain, I1times(dVolStrain));
        } else {
            NextDGamma = (2.0*G*ddMixed(s.n, dDevStrain) - K*dVolStrain*ddContr(s.n, r)) / temp4;

            if (NextDGamma < 0.0)
            {
                NextDGamma = T(0.0);
                dSigma2 = vplus(vscaled(2.0*G, toContra(dDevStrain)), I1times(K*dVolStrain));
                dAlpha2 = vscaled(3.0, vminus(vover(devPart(vplus(NextStress, dSigma2)), trace(vplus(NextStress, dSigma2))),
                                              vover(devPart(NextStress), trace(NextStress))));
                dFabric2 = vzero<T>();
                dPStrain2 = vzero<T>();
                if (X.useElasticTan) *X.useElasticTan = true;
            } else {
                tmp0 = vI1<T>(); vmul(tmp0, K * dVolStrain);
                tmp1 = s.n; vmul(tmp1, s.B);
                tmp2 = vI1<T>(); vmul(tmp2, -1.0 / 3.0); vadd(tmp2, s.nn); vmul(tmp2, s.C);
                vsub(tmp1, tmp2); vmul(tmp1, 2.0 * G);
                tmp3 = vI1<T>(); vmul(tmp3, K * s.D); vadd(tmp1, tmp3); vmul(tmp1, -macauley(NextDGamma));
                dSigma2 = toContra(dDevStrain); vmul(dSigma2, 2.0 * G);
                vadd(dSigma2, tmp0); vadd(dSigma2, tmp1);

                dAlpha2 = s.b; vmul(dAlpha2, macauley(NextDGamma) * two3 * s.h);
                dFabric2 = s.n;
                vmul(dFabric2, P.z_max);
                vadd(dFabric2, NextFabric);
                vadd(dFabric2, dFabric1);
                vmul(dFabric2, -1.0 * macauley(NextDGamma) * P.cz * macauley(-1.0 * s.D));
                dPStrain2 = toCov(s.R); vmul(dPStrain2, NextDGamma);
            }
        }

        aCep2 = epTangentT(P, vplus(NextStress, dSigma1), NextDGamma, G, K, s);

        nStress = dSigma1; vadd(nStress, dSigma2); vmul(nStress, 0.5); vadd(nStress, NextStress);
        nFabric = dFabric1; vadd(nFabric, dFabric2); vmul(nFabric, 0.5); vadd(nFabric, NextFabric);
        nAlpha = dAlpha1; vadd(nAlpha, dAlpha2); vmul(nAlpha, 0.5); vadd(nAlpha, NextAlpha);

        p = one3 * trace(nStress) + P.Presidual;

        if (p < P.Presidual)
        {
            if (dT == dT_min) {
                kLowP(X, value(Tt), value(dT), true, 5);
                return;
            }
            kLowP(X, value(Tt), value(dT), false, 5);
            dT = kmax(0.1 * dT, dT_min);
            freezeIf(P, dT);
            continue;
        }

        T stressNorm = normContr(NextStress);
        tmp0 = dSigma2; vsub(tmp0, dSigma1);
        if (stressNorm < 0.5)
            curStepError = normContr(tmp0);
        else
            curStepError = normContr(tmp0) / (2 * stressNorm);

        if (curStepError > TolE)
        {
            q = kmax(0.8 * sqrt(TolE / curStepError), 0.1);

            if (dT == dT_min) {
                bool clampedMc = false;
                if (X.useElasticTan) *X.useElasticTan = true;

                tmp0 = dPStrain1; vadd(tmp0, dPStrain2); vmul(tmp0, 0.5);
                vsub(NextElasticStrain, tmp0);
                NextStress = nStress;
                T eta = sqrt(13.5) * normContr(devPart(NextStress)) / trace(NextStress);
                if (eta > P.Mc) {
                    NextStress = vplus(I1times(one3 * trace(NextStress)), vscaled(P.Mc / eta, devPart(NextStress)));
                    clampedMc = true;
                }
                NextAlpha = vplus(CurAlpha, vscaled(3.0, vminus(vover(devPart(NextStress), trace(NextStress)),
                                                               vover(devPart(CurStress), trace(CurStress)))));

                kstat(X, KS_FORCED_DTMIN, 1.0);
                kstat(X, KS_LAST_FORCED, 1.0);
                if (clampedMc)
                    kstat(X, KS_FORCED_CLAMP, 1.0);
                ktrace(X, value(Tt), value(dT), value(curStepError), clampedMc ? 3 : 2, true);
                Tt += dT;
            } else {
                kstat(X, KS_REJECTED_ERR, 1.0);
                ktrace(X, value(Tt), value(dT), value(curStepError), 1, false);
            }
            dT = kmax(q * dT, dT_min);
            freezeIf(P, dT);
        } else {
            kstat(X, KS_ACCEPTED, 1.0);
            ktrace(X, value(Tt), value(dT), value(curStepError), 0, dT == dT_min);

            tmp0 = dPStrain1; vadd(tmp0, dPStrain2); vmul(tmp0, 0.5);
            vsub(NextElasticStrain, tmp0);
            NextStress = nStress;
            NextAlpha  = nAlpha;
            NextFabric = nFabric;

            stressCorrection(P, X, CurStress, CurStrain, CurElasticStrain, CurAlpha, CurFabric, alpha_in, NextStrain,
                             NextElasticStrain, NextStress, NextAlpha, NextFabric, NextDGamma, NextVoidRatio, G, K,
                             aC, aCep, aCep_Consistent);

            Tt += dT;

            aCep_thisStep = aCep1; madd(aCep_thisStep, aCep2);
            mscale(aCep_thisStep, 0.5);
            {
                M6<double> chain = mm(aD, aCep_Consistent);
                M6<double> tI = mzero<double>();
                for (int i = 0; i < 6; i++) tI(i, i) = 1.0;     // mIImix
                mscale(tI, value(Tt));
                madd(chain, tI);
                aCep_Consistent = mm(aCep_thisStep, chain);
            }

            q = kmax(0.8 * sqrt(TolE / curStepError), 0.5);
            dT = kmax(q * dT, dT_min);
            dT = kmin(dT, 1 - Tt);
            freezeIf(P, dT);
        }
    }

    // WP-110 (F15c): the continuum tangent at the end-of-increment state
    stateDependent(P, NextStress, NextAlpha, NextFabric, NextVoidRatio, alpha_in, s);
    aCep = epTangentT(P, NextStress, NextDGamma, G, K, s);
}

// ----------------------------------------------------- explicit_integrator --
// IntScheme 1 only: every plastic branch dispatches to modifiedEuler.
template <class T>
inline void explicitIntegrateME(const Params& P, Ctx& X,
        const V6<T>& CurStress, const V6<T>& CurStrain, const V6<T>& CurElasticStrain,
        const V6<T>& CurAlpha, const V6<T>& CurFabric, const V6<T>& alpha_in, const V6<T>& NextStrain,
        V6<T>& NextElasticStrain, V6<T>& NextStress, V6<T>& NextAlpha, V6<T>& NextFabric,
        T& NextDGamma, T& NextVoidRatio, T& G, T& K,
        M6<double>& aC, M6<double>& aCep, M6<double>& aCep_Consistent)
{
    T elasticRatio, p, f, fn, pn;
    V6<T> dSigma, dStrain, dElasStrain;
    bool p_tr_pos = true;

    NextVoidRatio = P.e_init - (1 + P.e_init) * trace(NextStrain);
    dStrain = NextStrain; vsub(dStrain, CurStrain);
    NextElasticStrain = CurElasticStrain; vadd(NextElasticStrain, dStrain);
    const M6<T> aCT = stiffness(K, G);
    aC = stiffness(value(K), value(G));
    dSigma = mv(aCT, dStrain);
    NextStress = CurStress; vadd(NextStress, dSigma);
    f = getF(P, NextStress, CurAlpha);
    p = one3 * trace(NextStress) + P.Presidual;

    if (p < P.Presidual)
        p_tr_pos = false;

    if (p_tr_pos && (f <= P.TolF))
    {
        NextAlpha  = CurAlpha;
        NextFabric = CurFabric;
        NextDGamma = T(0);
        aCep_Consistent = aCep = aC;
        if (X.lastPath) *X.lastPath = 0;
        return;
    } else {
        fn = getF(P, CurStress, CurAlpha);
        pn = one3 * trace(CurStress) + P.Presidual;
        if (pn < P.Presidual)
        {
            NextStress = I1times(T(P.Pmin));
            NextAlpha = vzero<T>();
            if (X.lastPath) *X.lastPath = 5;
            kstat(X, KS_PN_RESETS, 1.0);
            return;
        }

        if (fn > P.TolF)
        {
            if (X.lastPath) *X.lastPath = 1;
            modifiedEuler(P, X, CurStress, CurStrain, CurElasticStrain, CurAlpha, CurFabric, alpha_in, NextStrain,
                          NextElasticStrain, NextStress, NextAlpha, NextFabric, NextDGamma, NextVoidRatio, G, K,
                          aC, aCep, aCep_Consistent);
        } else if (fn < -P.TolF) {
            elasticRatio = intersectionFactor(P, X, CurStress, CurStrain, NextStrain, CurAlpha, 0.0, 1.0);
            if (X.lastPath) *X.lastPath = 2;
            if (X.lastElasticRatio) *X.lastElasticRatio = value(elasticRatio);
            dElasStrain = dStrain; vmul(dElasStrain, elasticRatio);
            dSigma = mv(aCT, dElasStrain);
            modifiedEuler(P, X, vplus(CurStress, dSigma), vplus(CurStrain, dElasStrain), vplus(CurElasticStrain, dElasStrain),
                          CurAlpha, CurFabric, alpha_in, NextStrain, NextElasticStrain, NextStress, NextAlpha, NextFabric,
                          NextDGamma, NextVoidRatio, G, K, aC, aCep, aCep_Consistent);
        } else if (fabs(fn) < P.TolF) {
            const T nd = normContr(dSigma);
            if (ddContr(normalToYield(P, CurStress, CurAlpha), dSigma) / (nd == 0 ? T(1.0) : nd) > (-sqrt(P.TolF))) {
                if (X.lastPath) *X.lastPath = 3;
                modifiedEuler(P, X, CurStress, CurStrain, CurElasticStrain, CurAlpha, CurFabric, alpha_in, NextStrain,
                              NextElasticStrain, NextStress, NextAlpha, NextFabric, NextDGamma, NextVoidRatio, G, K,
                              aC, aCep, aCep_Consistent);
            } else {
                elasticRatio = intersectionFactorUnloading(P, X, CurStress, CurStrain, NextStrain, CurAlpha);
                if (X.lastPath) *X.lastPath = 4;
                if (X.lastElasticRatio) *X.lastElasticRatio = value(elasticRatio);
                dElasStrain = dStrain; vmul(dElasStrain, elasticRatio);
                dSigma = mv(aCT, dElasStrain);
                modifiedEuler(P, X, vplus(CurStress, dSigma), vplus(CurStrain, dElasStrain), vplus(CurElasticStrain, dElasStrain),
                              CurAlpha, CurFabric, alpha_in, NextStrain, NextElasticStrain, NextStress, NextAlpha, NextFabric,
                              NextDGamma, NextVoidRatio, G, K, aC, aCep, aCep_Consistent);
            }
        }
    }
}

// integrate()'s loading-reversal test: alpha_in := alpha_n when
// (alpha_n - alpha_in_n) : (Ce : (eps - eps_n)) < 0, else alpha_in_n.
// Returns true when it reset. A value-only latch (no derivative crosses it).
inline bool chooseAlphaIn(const M6<double>& Ce, const V6<double>& eps, const V6<double>& eps_n,
                          const V6<double>& alpha_n, const V6<double>& alpha_in_n, V6<double>& alpha_in)
{
    V6<double> tmp = eps; vsub(tmp, eps_n);
    V6<double> trialDirection = mv(Ce, tmp);
    tmp = alpha_n; vsub(tmp, alpha_in_n);
    if (ddContr(tmp, trialDirection) < 0.0) { alpha_in = alpha_n; return true; }
    alpha_in = alpha_in_n;
    return false;
}

// ===================================================== CPPM (IntScheme 2) ====
// WP-272 P3. BackwardEuler_CPPM itself is NOT extracted (it stays vanilla): what
// lives here is its residual, its exact Jacobian and the implicit-function
// tangent at a converged point, used (a) by the oracle and (b) by -dualTangent
// on IntScheme 2 after a plain converged return.
//
// NOTE what the live local Newton uses. ManzariDafalias::NewtonIter2 iterates
// on NewtonRes with steps from NewtonSol's own ANALYTIC condensation; mJacoType
// (0 FD / 1 analytic) is read only by NewtonIter, which has NO caller -- so
// JacoType is inert, and GetJacobian / GetFDMJacobian / GetResidual are dead
// code (quirk WP-272-cppm-jacotype-is-inert).

// x = [sigma(6), alpha(6), fabric(6), dGamma]; ManzariDafalias::NewtonRes, the
// residual NewtonIter2 actually converges, with K, G = the integrator's mK, mG.
template <class T>
inline void cppmResidual(const Params& P, const T* x, const V6<T>& strain, const V6<T>& curStrain,
                         const V6<T>& curStress, const V6<T>& curEStrain, const V6<T>& curAlpha,
                         const V6<T>& curFabric, const T& voidRatio, const V6<T>& alpha_in,
                         double K, double G, T* res)
{
    V6<T> stress, alpha, fabric;
    for (int i = 0; i < 6; i++) { stress[i] = x[i]; alpha[i] = x[6 + i]; fabric[i] = x[12 + i]; }
    const T dGamma = x[18];

    const V6<T> TrialElasticStrain = vplus(curEStrain, vminus(strain, curStrain));
    const M6<double> aD = compliance(K, G);

    StateDep<T> s;
    stateDependent(P, stress, alpha, fabric, voidRatio, alpha_in, s);

    const V6<T> aBar = vscaled(two3 * s.h, s.b);
    const V6<T> zBar = vscaled(-1.0 * P.cz * macauley(-1.0 * s.D), vplus(vscaled(P.z_max, s.n), fabric));

    const V6<T> dEstrain = mv(aD, vminus(stress, curStress));
    const V6<T> eStrain = vplus(curEStrain, dEstrain);

    const V6<T> R1 = vplus(vminus(eStrain, TrialElasticStrain), vscaled(dGamma, toCov(s.R)));
    const V6<T> R2 = vminus(vminus(alpha, curAlpha), vscaled(dGamma, aBar));
    const V6<T> R3 = vminus(vminus(fabric, curFabric), vscaled(dGamma, zBar));
    const T R4 = getF(P, stress, alpha);

    // Vector::Assemble(v, pos, 1.0) on a zeroed Vector(19): 0 + v(j)*1.0
    for (int i = 0; i < 6; i++) {
        res[i]      = T(0.0) + R1[i] * 1.0;
        res[6 + i]  = T(0.0) + R2[i] * 1.0;
        res[12 + i] = T(0.0) + R3[i] * 1.0;
    }
    res[18] = R4;
}

// Gaussian elimination with partial pivoting: A (n x n, row-major) X = B
// (n x m, row-major), B overwritten by X. Returns false on a zero pivot.
inline bool luSolve(int n, double* A, int m, double* B)
{
    for (int k = 0; k < n; k++) {
        int piv = k;
        double big = fabs(A[k*n + k]);
        for (int i = k + 1; i < n; i++)
            if (fabs(A[i*n + k]) > big) { big = fabs(A[i*n + k]); piv = i; }
        if (!(big > 0.0) || !std::isfinite(big)) return false;
        if (piv != k) {
            for (int j = 0; j < n; j++) { double t = A[k*n + j]; A[k*n + j] = A[piv*n + j]; A[piv*n + j] = t; }
            for (int j = 0; j < m; j++) { double t = B[k*m + j]; B[k*m + j] = B[piv*m + j]; B[piv*m + j] = t; }
        }
        for (int i = k + 1; i < n; i++) {
            const double l = A[i*n + k] / A[k*n + k];
            if (l == 0.0) continue;
            for (int j = k; j < n; j++) A[i*n + j] -= l * A[k*n + j];
            for (int j = 0; j < m; j++) B[i*m + j] -= l * B[k*m + j];
        }
    }
    for (int k = n - 1; k >= 0; k--) {
        for (int j = 0; j < m; j++) {
            double s = B[k*m + j];
            for (int i = k + 1; i < n; i++) s -= A[k*n + i] * B[i*m + j];
            B[k*m + j] = s / A[k*n + k];
        }
    }
    return true;
}

// The exact 19x19 Jacobian dR/dx of cppmResidual at x (one Dual<19> pass).
inline void cppmJacobian(const Params& P, const double* x, const V6<double>& strain, const V6<double>& curStrain,
                         const V6<double>& curStress, const V6<double>& curEStrain, const V6<double>& curAlpha,
                         const V6<double>& curFabric, double voidRatio, const V6<double>& alpha_in,
                         double K, double G, double* J /*19*19 row-major*/)
{
    typedef ladruno_dual::Dual<19> D19;
    D19 xd[19], rd[19];
    for (int i = 0; i < 19; i++) xd[i] = D19::variable(x[i], i);
    V6<D19> e, ce, cs, cee, ca, cz, ain;
    for (int i = 0; i < 6; i++) {
        e[i] = D19(strain[i]); ce[i] = D19(curStrain[i]); cs[i] = D19(curStress[i]);
        cee[i] = D19(curEStrain[i]); ca[i] = D19(curAlpha[i]); cz[i] = D19(curFabric[i]); ain[i] = D19(alpha_in[i]);
    }
    cppmResidual(P, xd, e, ce, cs, cee, ca, cz, D19(voidRatio), ain, K, G, rd);
    for (int r = 0; r < 19; r++)
        for (int c = 0; c < 19; c++)
            J[r*19 + c] = rd[r].d[c];
}

// The implicit-function tangent of the CPPM return at a CONVERGED x:
// dx/deps = -J^-1 dR/deps, both exact (Dual<19>, Dual<6>), the void ratio's
// dependence on eps (e = e_init - (1 + e_init) tr eps) included. D is row-major
// d sigma_i / d eps_j (internal Voigt, engineering shear). Returns false when J
// is singular or a derivative is not finite.
inline bool cppmIFTTangent(const Params& P, const double* x, const V6<double>& strain, const V6<double>& curStrain,
                           const V6<double>& curStress, const V6<double>& curEStrain, const V6<double>& curAlpha,
                           const V6<double>& curFabric, const V6<double>& alpha_in, double K, double G,
                           double* D /*36*/)
{
    const double voidRatio = P.e_init - (1 + P.e_init) * trace(strain);
    double J[19*19];
    cppmJacobian(P, x, strain, curStrain, curStress, curEStrain, curAlpha, curFabric, voidRatio, alpha_in, K, G, J);

    typedef ladruno_dual::Dual<6> D6;
    D6 xd[19], rd[19];
    for (int i = 0; i < 19; i++) xd[i] = D6(x[i]);
    V6<D6> e, ce, cs, cee, ca, cz, ain;
    for (int i = 0; i < 6; i++) {
        e[i] = D6::variable(strain[i], i); ce[i] = D6(curStrain[i]); cs[i] = D6(curStress[i]);
        cee[i] = D6(curEStrain[i]); ca[i] = D6(curAlpha[i]); cz[i] = D6(curFabric[i]); ain[i] = D6(alpha_in[i]);
    }
    const D6 vr = P.e_init - (1 + P.e_init) * trace(e);
    cppmResidual(P, xd, e, ce, cs, cee, ca, cz, vr, ain, K, G, rd);
    double B[19*6];
    for (int r = 0; r < 19; r++)
        for (int j = 0; j < 6; j++)
            B[r*6 + j] = -rd[r].d[j];
    if (!luSolve(19, J, 6, B))
        return false;
    for (int i = 0; i < 6; i++)
        for (int j = 0; j < 6; j++) {
            D[i*6 + j] = B[i*6 + j];
            if (!std::isfinite(D[i*6 + j])) return false;
        }
    return true;
}

} // namespace ladruno_sanisand_kernel

#endif
