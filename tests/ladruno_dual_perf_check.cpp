// WP-273 (D-PERF): the per-call cost work on the dual tangents changes no number
// it was not meant to change. Checked WITHOUT building OpenSees: header-only,
// OpenSees-free code only (LadrunoDual.h, LadrunoMortarKernel.h with
// LadrunoContactProjection.h, LadrunoSANISANDKernel.h, LadrunoCorotKernel.h).
//
// Legs, each printing "ok  : ..." or "FAIL: ...":
//
//  P. THE PRIMITIVE. `namespace pre273` below is a VERBATIM copy of
//     SRC/material/nD/LadrunoDual.h as it stood before WP-273 (origin/ladruno
//     cab1118c0), namespace renamed. WP-273 changed only how an operator's
//     result is constructed (the lanes are no longer zero-filled before the
//     loop that writes every one of them). Every operator, compound assignment
//     and math function, at N = 1, 3, 6, 12, 24, 30 and nested
//     Dual<2, Dual<3>>, on random operands that include +-0, subnormals,
//     +-1e300, +-inf and NaN, must give the same bytes (memcmp) for the value
//     AND every lane. So every kernel built on LadrunoDual.h computes exactly
//     what it computed before, in value and derivative.
//  M. MORTAR: pairNormalTangent with an equation mask (the columns of
//     constrained dofs are not seeded; <= 12 live columns run on Dual<12>)
//     returns every live column bit for bit equal to the all-direction pass,
//     and 0 in the masked ones; a pair with no active node (p = c = 0) returns
//     status 0 and K = 0 without integrating.
//  S. SANISAND: ddContr / ddCov in Dual<6> skip the Voigt weight's zero terms
//     and reuse a*b; stateDependent caches n.n and tr(n.n.n) for ModifiedEuler.
//     Each equals the verbatim expression bit for bit (fallback: a non-finite
//     result recomputes the verbatim loop).
//  T. COST (printed, not gated): corot H8 consistent tangent, mortar
//     quad-quad pairNormalTangent with 24 and 12 directions.
//
// The derivative changes of WP-273 that are NOT bit-identical (the corot spin
// map's reassociated lanes; the mortar local Newtons iterated on the values
// with the implicit-function step alone in Dual) are held to their FD oracles
// by tests/ladruno_corot_dual_check.cpp and tests/ladruno_mortar_dual_check.cpp,
// unchanged tolerances.
//
// Build: g++ -O2 -std=c++17 -ffp-contract=off (no -march=native), see
// tests/test_ladruno_dual_perf_cpp.py.

#include <math.h>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <cstdarg>
#include <chrono>
#include <type_traits>

#include "LadrunoDual.h"
#include "LadrunoMortarKernel.h"
#include "LadrunoSANISANDKernel.h"
#include "LadrunoCorotKernel.h"

// ============================================================================
//  pre-WP-273 LadrunoDual.h, verbatim (namespace ladruno_dual -> pre273)
// ============================================================================
namespace pre273 {

template <int N, class S = double>
struct Dual {
  static_assert(N >= 1, "Dual<N> needs at least one derivative direction");

  S v;      // value
  S d[N];   // derivatives along the N seeded directions

  Dual() : v(0.0) { for (int i = 0; i < N; i++) d[i] = S(0.0); }
  Dual(const S& x) : v(x) { for (int i = 0; i < N; i++) d[i] = S(0.0); }
  template <class A, typename std::enable_if<std::is_arithmetic<A>::value, int>::type = 0>
  Dual(A x) : v(S(x)) { for (int i = 0; i < N; i++) d[i] = S(0.0); }

  // an independent variable: value x, unit derivative along direction i
  static Dual variable(const S& x, int i)
  {
    Dual r(x);
    r.d[i] = S(1.0);
    return r;
  }

  Dual& operator+=(const Dual& b) { v += b.v; for (int i = 0; i < N; i++) d[i] += b.d[i]; return *this; }
  Dual& operator-=(const Dual& b) { v -= b.v; for (int i = 0; i < N; i++) d[i] -= b.d[i]; return *this; }
  Dual& operator*=(const Dual& b)
  {
    for (int i = 0; i < N; i++) d[i] = d[i]*b.v + v*b.d[i];
    v *= b.v;
    return *this;
  }
  Dual& operator/=(const Dual& b)
  {
    const S inv = S(1.0)/b.v;
    v = v/b.v;                                     // the value op of the double path
    for (int i = 0; i < N; i++) d[i] = (d[i] - v*b.d[i])*inv;
    return *this;
  }
};

// ---------------------------------------------------------------- traits ---
template <class T> struct is_dual : std::false_type {};
template <int N, class S> struct is_dual<Dual<N, S> > : std::true_type {};

#define LADRUNO_DUAL_ARITH(A) typename std::enable_if<std::is_arithmetic<A>::value, int>::type = 0

// value(): the plain double underneath any (possibly nested) Dual; identity on double
inline double value(double x) { return x; }
template <int N, class S> inline double value(const Dual<N, S>& x) { return value(x.v); }

// zero_value(): set the innermost scalar to 0 and keep every derivative part.
// Used for the implicit-function-theorem step at a converged local solve:
//     corr = R/dR;  zero_value(corr);  x -= corr;
// corrects x's derivative to -R_eps/R_x while leaving its value bit-unchanged.
inline void zero_value(double& x) { x = 0.0; }
template <int N, class S> inline void zero_value(Dual<N, S>& x) { zero_value(x.v); }

// ---------------------------------------------------------- arithmetic ----
template <int N, class S> inline Dual<N, S> operator+(const Dual<N, S>& a) { return a; }
template <int N, class S> inline Dual<N, S> operator-(const Dual<N, S>& a)
{
  Dual<N, S> r(-a.v);
  for (int i = 0; i < N; i++) r.d[i] = -a.d[i];
  return r;
}

template <int N, class S>
inline Dual<N, S> operator+(const Dual<N, S>& a, const Dual<N, S>& b)
{
  Dual<N, S> r(a.v + b.v);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i] + b.d[i];
  return r;
}
template <int N, class S>
inline Dual<N, S> operator-(const Dual<N, S>& a, const Dual<N, S>& b)
{
  Dual<N, S> r(a.v - b.v);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i] - b.d[i];
  return r;
}
template <int N, class S>
inline Dual<N, S> operator*(const Dual<N, S>& a, const Dual<N, S>& b)
{
  Dual<N, S> r(a.v * b.v);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i]*b.v + a.v*b.d[i];
  return r;
}
template <int N, class S>
inline Dual<N, S> operator/(const Dual<N, S>& a, const Dual<N, S>& b)
{
  Dual<N, S> r(a.v / b.v);
  const S inv = S(1.0)/b.v;
  for (int i = 0; i < N; i++) r.d[i] = (a.d[i] - r.v*b.d[i])*inv;
  return r;
}

// Mixed Dual / arithmetic scalar. Spelled out because template argument
// deduction never applies the double -> Dual converting constructor.
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> operator+(const Dual<N, S>& a, A b) { Dual<N, S> r(a); r.v = a.v + b; return r; }
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> operator+(A a, const Dual<N, S>& b) { Dual<N, S> r(b); r.v = a + b.v; return r; }
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> operator-(const Dual<N, S>& a, A b) { Dual<N, S> r(a); r.v = a.v - b; return r; }
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> operator-(A a, const Dual<N, S>& b)
{
  Dual<N, S> r(a - b.v);
  for (int i = 0; i < N; i++) r.d[i] = -b.d[i];
  return r;
}
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> operator*(const Dual<N, S>& a, A b)
{
  Dual<N, S> r(a.v * b);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i] * b;
  return r;
}
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> operator*(A a, const Dual<N, S>& b)
{
  Dual<N, S> r(a * b.v);
  for (int i = 0; i < N; i++) r.d[i] = a * b.d[i];
  return r;
}
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> operator/(const Dual<N, S>& a, A b)
{
  Dual<N, S> r(a.v / b);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i] / b;
  return r;
}
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> operator/(A a, const Dual<N, S>& b)
{
  Dual<N, S> r(a / b.v);                         // d(a/b) = -(a/b) db / b
  const S inv = S(1.0)/b.v;
  for (int i = 0; i < N; i++) r.d[i] = -(r.v*b.d[i])*inv;
  return r;
}

// ------------------------------------------------ comparisons (on value) ---
#define LADRUNO_DUAL_CMP(OP)                                                          \
  template <int N, class S>                                                           \
  inline bool operator OP(const Dual<N, S>& a, const Dual<N, S>& b) { return a.v OP b.v; } \
  template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>                           \
  inline bool operator OP(const Dual<N, S>& a, A b) { return a.v OP b; }              \
  template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>                           \
  inline bool operator OP(A a, const Dual<N, S>& b) { return a OP b.v; }
LADRUNO_DUAL_CMP(<)
LADRUNO_DUAL_CMP(>)
LADRUNO_DUAL_CMP(<=)
LADRUNO_DUAL_CMP(>=)
LADRUNO_DUAL_CMP(==)
LADRUNO_DUAL_CMP(!=)
#undef LADRUNO_DUAL_CMP

// -------------------------------------------------------------- math ------
// Each one: value through the inner type's own function (so nesting works and
// the double value path is the plain <math.h> call), derivative by chain rule.
template <int N, class S>
inline Dual<N, S> sqrt(const Dual<N, S>& a)
{
  using ::sqrt;
  Dual<N, S> r(sqrt(a.v));
  const S k = S(0.5)/r.v;                        // infinite at a.v == 0 (see header)
  for (int i = 0; i < N; i++) r.d[i] = a.d[i]*k;
  return r;
}
template <int N, class S>
inline Dual<N, S> exp(const Dual<N, S>& a)
{
  using ::exp;
  Dual<N, S> r(exp(a.v));
  for (int i = 0; i < N; i++) r.d[i] = a.d[i]*r.v;
  return r;
}
template <int N, class S>
inline Dual<N, S> log(const Dual<N, S>& a)
{
  using ::log;
  Dual<N, S> r(log(a.v));
  const S inv = S(1.0)/a.v;
  for (int i = 0; i < N; i++) r.d[i] = a.d[i]*inv;
  return r;
}
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> pow(const Dual<N, S>& a, A b)
{
  using ::pow;
  Dual<N, S> r(pow(a.v, b));
  const S k = S(b)*pow(a.v, b - 1.0);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i]*k;
  return r;
}
template <int N, class S>
inline Dual<N, S> sin(const Dual<N, S>& a)
{
  using ::sin; using ::cos;
  Dual<N, S> r(sin(a.v));
  const S c = cos(a.v);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i]*c;
  return r;
}
template <int N, class S>
inline Dual<N, S> cos(const Dual<N, S>& a)
{
  using ::sin; using ::cos;
  Dual<N, S> r(cos(a.v));
  const S s = -sin(a.v);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i]*s;
  return r;
}
// fabs / fmax / fmin: derivative of the active branch (one-sided at the kink).
// Values match <math.h> exactly: fabs clears the sign of -0.0, and fmax/fmin
// return the non-NaN argument when exactly one is NaN (C99 semantics).
template <int N, class S>
inline Dual<N, S> fabs(const Dual<N, S>& a)
{
  using ::fabs;
  Dual<N, S> r = (a.v < 0.0) ? -a : a;
  r.v = fabs(a.v);
  return r;
}
template <int N, class S>
inline Dual<N, S> fmax(const Dual<N, S>& a, const Dual<N, S>& b)
{
  if (a.v != a.v) return b;                      // a is NaN
  if (b.v != b.v) return a;                      // b is NaN
  return (a.v >= b.v) ? a : b;
}
template <int N, class S>
inline Dual<N, S> fmin(const Dual<N, S>& a, const Dual<N, S>& b)
{
  if (a.v != a.v) return b;
  if (b.v != b.v) return a;
  return (a.v <= b.v) ? a : b;
}
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> fmax(const Dual<N, S>& a, A b) { return fmax(a, Dual<N, S>(b)); }
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> fmax(A a, const Dual<N, S>& b) { return fmax(Dual<N, S>(a), b); }
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> fmin(const Dual<N, S>& a, A b) { return fmin(a, Dual<N, S>(b)); }
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> fmin(A a, const Dual<N, S>& b) { return fmin(Dual<N, S>(a), b); }

#undef LADRUNO_DUAL_ARITH

} // namespace pre273

// ============================================================================
//  The checks (WP-273)
// ============================================================================
namespace LD = ladruno_dual;
namespace MK = LadrunoMortarKernel;
namespace SK = ladruno_sanisand_kernel;
namespace LC = ladruno_corot;

static int g_checks = 0, g_fail = 0;
static void gate(bool ok, const char* fmt, ...)
{
    g_checks++;
    if (!ok) g_fail++;
    va_list ap; va_start(ap, fmt);
    printf("%s", ok ? "ok  : " : "FAIL: ");
    vprintf(fmt, ap);
    printf("\n");
    va_end(ap);
}

// deterministic generator (no <random>: identical streams on every libstdc++)
static unsigned long long g_rng = 0x9E3779B97F4A7C15ULL;
static double urand()        // [0, 1)
{
    g_rng ^= g_rng << 13; g_rng ^= g_rng >> 7; g_rng ^= g_rng << 17;
    return (double)(g_rng >> 11) * (1.0 / 9007199254740992.0);
}
static double srand1() { return 2.0 * urand() - 1.0; }

// a value drawn from a mix that reaches the special cases: signed zeros, tiny,
// huge, inf, NaN, ordinary numbers of both signs
static double specialOr(double p)
{
    if (urand() >= p) return srand1() * pow(10.0, 4.0 * srand1());
    const double sp[] = { 0.0, -0.0, 1e-310, -1e-310, 1e300, -1e300,
                          HUGE_VAL, -HUGE_VAL, NAN, 1.0, -1.0, 0.5 };
    return sp[(int)(urand() * 12) % 12];
}

// bit for bit, double by double; two NaNs count as equal whatever their payload
// and sign: x86 propagates the payload of whichever NaN operand comes first, and
// the compiler may commute a*b / a+b, so NaN payloads are not reproducible
// between two compilations of the same expression (observed here: sin, *=).
template <class A, class B>
static bool sameBits(const A& a, const B& b)
{
    static_assert(sizeof(A) == sizeof(B) && sizeof(A) % sizeof(double) == 0, "layouts differ");
    const int n = (int)(sizeof(A) / sizeof(double));
    for (int k = 0; k < n; k++) {
        double x, y;
        std::memcpy(&x, reinterpret_cast<const char*>(&a) + k * sizeof(double), sizeof(double));
        std::memcpy(&y, reinterpret_cast<const char*>(&b) + k * sizeof(double), sizeof(double));
        if (x != x && y != y) continue;
        if (std::memcmp(&x, &y, sizeof(double)) != 0) return false;
    }
    return true;
}

// ---------------------------------------------------------------------------
//  Leg P: the primitive. Every operator of LadrunoDual.h against the verbatim
//  pre-WP-273 copy (namespace pre273), memcmp of value AND lanes.
// ---------------------------------------------------------------------------
template <int N, class S, class PS>
struct Pair { LD::Dual<N, S> a; pre273::Dual<N, PS> b; };

template <int N>
static void fillPair(Pair<N, double, double>& x, double pSpecial)
{
    x.a.v = specialOr(pSpecial);
    for (int i = 0; i < N; i++) x.a.d[i] = specialOr(pSpecial);
    std::memcpy((void*)&x.b, (const void*)&x.a, sizeof(x.a));
}

template <int N>
static long legPrimitive(int reps, double pSpecial, long& checked)
{
    typedef Pair<N, double, double> P;
    long bad = 0;
    for (int r = 0; r < reps; r++) {
        P x, y; fillPair<N>(x, pSpecial); fillPair<N>(y, pSpecial);
        const double s = specialOr(pSpecial);
        const double ex = 0.5 + 2.5 * urand();       // pow exponent
#define CMP1(EXPR_NEW, EXPR_OLD) { auto n_ = (EXPR_NEW); auto o_ = (EXPR_OLD); checked++; if (!sameBits(n_, o_)) bad++; }
        using namespace std;
        CMP1(-x.a, -x.b)
        CMP1(+x.a, +x.b)
        CMP1(x.a + y.a, x.b + y.b)
        CMP1(x.a - y.a, x.b - y.b)
        CMP1(x.a * y.a, x.b * y.b)
        CMP1(x.a / y.a, x.b / y.b)
        CMP1(x.a + s, x.b + s)
        CMP1(s + x.a, s + x.b)
        CMP1(x.a - s, x.b - s)
        CMP1(s - x.a, s - x.b)
        CMP1(x.a * s, x.b * s)
        CMP1(s * x.a, s * x.b)
        CMP1(x.a / s, x.b / s)
        CMP1(s / x.a, s / x.b)
        CMP1(x.a * 3, x.b * 3)                         // an int operand
        CMP1(LD::sqrt(x.a), pre273::sqrt(x.b))
        CMP1(LD::exp(x.a), pre273::exp(x.b))
        CMP1(LD::log(x.a), pre273::log(x.b))
        CMP1(LD::pow(x.a, ex), pre273::pow(x.b, ex))
        CMP1(LD::pow(x.a, 2), pre273::pow(x.b, 2))
        CMP1(LD::pow(x.a, 1), pre273::pow(x.b, 1))
        if (!(x.a.v == 0.0)) CMP1(LD::pow(x.a, 0.0), pre273::pow(x.b, 0.0))   // x == 0: the WP-273 fix
        CMP1(LD::sin(x.a), pre273::sin(x.b))
        CMP1(LD::cos(x.a), pre273::cos(x.b))
        CMP1(LD::fabs(x.a), pre273::fabs(x.b))
        CMP1(LD::fmax(x.a, y.a), pre273::fmax(x.b, y.b))
        CMP1(LD::fmin(x.a, y.a), pre273::fmin(x.b, y.b))
        CMP1(LD::fmax(x.a, s), pre273::fmax(x.b, s))
        CMP1(LD::fmin(s, x.a), pre273::fmin(s, x.b))
        { auto n_ = x.a; n_ += y.a; auto o_ = x.b; o_ += y.b; checked++; if (!sameBits(n_, o_)) bad++; }
        { auto n_ = x.a; n_ -= y.a; auto o_ = x.b; o_ -= y.b; checked++; if (!sameBits(n_, o_)) bad++; }
        { auto n_ = x.a; n_ *= y.a; auto o_ = x.b; o_ *= y.b; checked++; if (!sameBits(n_, o_)) bad++; }
        { auto n_ = x.a; n_ /= y.a; auto o_ = x.b; o_ /= y.b; checked++; if (!sameBits(n_, o_)) bad++; }
        // a chain (temporaries of temporaries)
        CMP1(LD::sqrt(x.a * x.a + y.a * y.a) / (1.0 + LD::fabs(x.a - y.a)),
             pre273::sqrt(x.b * x.b + y.b * y.b) / (1.0 + pre273::fabs(x.b - y.b)))
        // comparisons read the value
        checked++; if ((x.a < y.a) != (x.b < y.b) || (x.a == s) != (x.b == s)) bad++;
#undef CMP1
    }
    return bad;
}

// break-the-gate for P: a division whose lanes are regrouped as a.d/b.v - r.v*b.d/b.v
// (the same derivative, different rounding) must be caught on most draws
static double legPrimitiveMutant(int reps)
{
    long n = 0, caught = 0;
    for (int r = 0; r < reps; r++) {
        LD::Dual<6> a, b;
        a.v = srand1() * 10.0; b.v = 0.5 + urand();
        for (int i = 0; i < 6; i++) { a.d[i] = srand1(); b.d[i] = srand1(); }
        const LD::Dual<6> q = a / b;
        LD::Dual<6> m(q.v);
        for (int i = 0; i < 6; i++) m.d[i] = a.d[i] / b.v - q.v * b.d[i] / b.v;
        n++; if (!sameBits(q, m)) caught++;
    }
    return (double)caught / (double)n;
}

// nested Dual<2, Dual<3>> (second derivatives): the operators recurse through S
static long legNested(int reps, long& checked)
{
    typedef LD::Dual<3> I;  typedef pre273::Dual<3> IO;
    typedef LD::Dual<2, I> O; typedef pre273::Dual<2, IO> OO;
    long bad = 0;
    for (int r = 0; r < reps; r++) {
        O x, y; OO xo, yo;
        double* px = reinterpret_cast<double*>(&x);
        double* py = reinterpret_cast<double*>(&y);
        for (int k = 0; k < (int)(sizeof(O) / sizeof(double)); k++) { px[k] = srand1() * 3.0; py[k] = 0.5 + urand(); }
        std::memcpy((void*)&xo, (const void*)&x, sizeof(x)); std::memcpy((void*)&yo, (const void*)&y, sizeof(y));
        const double s = srand1();
#define CMP2(EN, EO) { auto n_ = (EN); auto o_ = (EO); checked++; if (!sameBits(n_, o_)) bad++; }
        CMP2(x * y, xo * yo)
        CMP2(x / y, xo / yo)
        CMP2(x + s, xo + s)
        CMP2(s / y, s / yo)
        CMP2(LD::sqrt(y), pre273::sqrt(yo))
        CMP2(LD::exp(x), pre273::exp(xo))
        CMP2(LD::log(y), pre273::log(yo))
        CMP2(LD::pow(y, 1.7), pre273::pow(yo, 1.7))
        CMP2(LD::sin(x) * LD::cos(y), pre273::sin(xo) * pre273::cos(yo))
#undef CMP2
    }
    return bad;
}

// ---------------------------------------------------------------------------
//  Leg M: mortar pairNormalTangent with the equation mask and the inactive exit
// ---------------------------------------------------------------------------
static void randomPair(int& ns, int& nm, double Xs[4][3], double Xm[4][3], double ref[3])
{
    nm = (urand() < 0.7) ? 4 : 3;
    ns = (urand() < 0.7) ? 4 : 3;
    const double qm[4][2] = {{0,0},{1,0},{1,1},{0,1}};
    const double tm[3][2] = {{0,0},{1.1,0.05},{0.3,1.05}};
    for (int a = 0; a < nm; a++) {
        const double* q = (nm == 4) ? qm[a] : tm[a];
        Xm[a][0] = q[0] + 0.08 * srand1(); Xm[a][1] = q[1] + 0.08 * srand1(); Xm[a][2] = 0.01 * srand1();
    }
    const double ox = 0.35 * srand1(), oy = 0.35 * srand1(), sc = 0.7 + 0.5 * urand(), th = 0.6 * srand1();
    const double tilt = 0.12 * srand1();
    for (int a = 0; a < ns; a++) {
        const double* q = (ns == 4) ? qm[a] : tm[a];
        double x = sc * (q[0] - 0.5), y = sc * (q[1] - 0.5);
        double xr = cos(th) * x - sin(th) * y, yr = sin(th) * x + cos(th) * y;
        Xs[a][0] = 0.5 + ox + xr; Xs[a][1] = 0.5 + oy + yr;
        Xs[a][2] = -0.004 - 0.003 * urand() + tilt * xr;
    }
    ref[0] = 0.0; ref[1] = 0.0; ref[2] = 1.0;
}

static void legMortar(int reps)
{
    long pairs = 0, live = 0, colsBad = 0, zeroBad = 0, nl12 = 0, nl18 = 0, nl24 = 0, inactiveBad = 0;
    for (int r = 0; r < reps; r++) {
        int ns, nm; double Xs[4][3], Xm[4][3], ref[3];
        randomPair(ns, nm, Xs, Xm, ref);
        double p[4] = {0, 0, 0, 0}, c[4] = {0, 0, 0, 0};
        for (int I = 0; I < ns; I++) {
            if (urand() < 0.75) { p[I] = -5.0 * urand(); c[I] = (urand() < 0.8) ? 1.0 : urand(); }
        }
        const double epsN = 1e3 * (0.5 + urand());
        static double Kf[24][24], Km[24][24];
        const int stf = MK::pairNormalTangent(ns, Xs, nm, Xm, ref, p, c, epsN, Kf);
        if (stf != 0) continue;
        pairs++;
        const int nd = 3 * (ns + nm);
        // three masks: the master fixed (the deck), a random subset, everything but one column
        for (int mk = 0; mk < 3; mk++) {
            int eqn[24];
            for (int j = 0; j < nd; j++) {
                if (mk == 0) eqn[j] = (j < 3 * ns) ? j : -1;
                else if (mk == 1) eqn[j] = (urand() < 0.6) ? j : -1;
                else eqn[j] = (j == (r % nd)) ? -1 : j;
            }
            int nfree = 0; for (int j = 0; j < nd; j++) if (eqn[j] >= 0) nfree++;
            if (nfree <= 12) nl12++; else if (nfree <= 18) nl18++; else nl24++;
            const int st = MK::pairNormalTangent(ns, Xs, nm, Xm, ref, p, c, epsN, Km, 2, 0, eqn);
            if (st != 0) { colsBad++; continue; }
            for (int i = 0; i < 24; i++)
                for (int j = 0; j < 24; j++) {
                    const bool isLive = (j < nd && eqn[j] >= 0);
                    if (isLive) { live++; if (!sameBits(Km[i][j], Kf[i][j])) colsBad++; }
                    else if (Km[i][j] != 0.0) zeroBad++;
                }
        }
        // the inactive exit: p = c = 0 everywhere returns K = 0 with status 0
        double p0[4] = {0, 0, 0, 0}, c0[4] = {0, 0, 0, 0};
        if (MK::pairNormalTangent(ns, Xs, nm, Xm, ref, p0, c0, epsN, Km) != 0) inactiveBad++;
        for (int i = 0; i < 24; i++) for (int j = 0; j < 24; j++) if (Km[i][j] != 0.0) inactiveBad++;
    }
    gate(pairs >= reps / 2 && colsBad == 0,
         "M pairNormalTangent with an eqn mask: every assembled column bit-identical to the "
         "all-direction pass (%ld pairs, %ld entries, Dual<12> %ld / Dual<18> %ld / Dual<24> %ld masks), %ld mismatches",
         pairs, live, nl12, nl18, nl24, colsBad);
    gate(zeroBad == 0, "M masked (eqn < 0) columns are exactly 0: %ld non-zero", zeroBad);
    gate(nl12 > 0 && nl18 > 0 && nl24 > 0, "M all three lane widths exercised (Dual<12> %ld, Dual<18> %ld, Dual<24> %ld)",
         nl12, nl18, nl24);
    {   // a non-finite tangent is refused (-4) so the FE falls back to its Gram
        int ns, nm; double Xs[4][3], Xm[4][3], ref[3];
        long tried = 0, refused = 0;
        for (int r = 0; r < 40; r++) {
            randomPair(ns, nm, Xs, Xm, ref);
            double p[4] = {-1, -2, -3, -1}, c[4] = {1, 1, 1, 1};
            static double Kn[24][24];
            if (MK::pairNormalTangent(ns, Xs, nm, Xm, ref, p, c, 1e3, Kn) != 0) continue;
            p[0] = NAN;
            tried++;
            if (MK::pairNormalTangent(ns, Xs, nm, Xm, ref, p, c, 1e3, Kn) == -4) refused++;
        }
        gate(tried > 10 && refused == tried, "M a non-finite tangent returns -4 (the FE's Gram fallback): %ld of %ld",
             refused, tried);
    }
    gate(inactiveBad == 0, "M an inactive pair (p = c = 0) returns status 0 and K = 0: %ld bad", inactiveBad);
    // break-the-gate for M: the same comparison with epsN one ulp up must see differences
    long mutPairs = 0, mutCaught = 0;
    for (int r = 0; r < 60; r++) {
        int ns, nm; double Xs[4][3], Xm[4][3], ref[3];
        randomPair(ns, nm, Xs, Xm, ref);
        double p[4] = {-1, -2, -3, -1.5}, c[4] = {1, 1, 1, 1};
        static double K1[24][24], K2[24][24];
        const double epsN = 1e3;
        if (MK::pairNormalTangent(ns, Xs, nm, Xm, ref, p, c, epsN, K1) != 0) continue;
        int eqn[24]; for (int j = 0; j < 24; j++) eqn[j] = (j < 3 * ns) ? j : -1;
        MK::pairNormalTangent(ns, Xs, nm, Xm, ref, p, c, nextafter(epsN, 2e3), K2, 2, 0, eqn);
        mutPairs++;
        bool diff = false;
        for (int i = 0; i < 24 && !diff; i++) for (int j = 0; j < 3 * ns; j++) if (!sameBits(K1[i][j], K2[i][j])) { diff = true; break; }
        if (diff) mutCaught++;
    }
    gate(mutPairs > 20 && mutCaught == mutPairs,
         "M break-the-gate: epsN one ulp up is caught on %ld of %ld pairs", mutCaught, mutPairs);
    // break-the-gate (review F3): a scatter off by one column (lane k written to dirs[k+1]) and a
    // seed on the wrong direction must both be caught by the live-column comparison
    long shCaught = 0, shPairs = 0;
    for (int r = 0; r < 60; r++) {
        int ns, nm; double Xs[4][3], Xm[4][3], ref[3];
        randomPair(ns, nm, Xs, Xm, ref);
        double p[4] = {-1, -2, -3, -1.5}, c[4] = {1, 1, 1, 1};
        static double K1[24][24], K2[24][24];
        if (MK::pairNormalTangent(ns, Xs, nm, Xm, ref, p, c, 1e3, K1) != 0) continue;
        int eqn[24]; const int nd = 3 * (ns + nm);
        for (int j = 0; j < nd; j++) eqn[j] = (j < 3 * ns) ? j : -1;
        MK::pairNormalTangent(ns, Xs, nm, Xm, ref, p, c, 1e3, K2, 2, 0, eqn);
        shPairs++;
        bool shifted = false, wrongSeed = false;
        for (int i = 0; i < 24; i++)
            for (int j = 0; j + 1 < 3 * ns; j++) {
                if (!sameBits(K2[i][j], K1[i][j + 1])) shifted = true;      // scatter to dirs[k+1]
                if (!sameBits(K2[i][j + 1], K1[i][j])) wrongSeed = true;    // seed on dirs[k-1]
            }
        if (shifted && wrongSeed) shCaught++;
    }
    gate(shPairs > 20 && shCaught == shPairs,
         "M break-the-gate: an off-by-one scatter and a wrong-direction seed are caught on %ld of %ld pairs",
         shCaught, shPairs);
}

// ---------------------------------------------------------------------------
//  Leg S: the SANISAND kernel's WP-273 shortcuts against their verbatim forms
// ---------------------------------------------------------------------------
template <class T>
static T ddContrVerbatim(const SK::V6<T>& a, const SK::V6<T>& b)
{
    T r = T(0.0);
    for (int i = 0; i < 6; i++)
        r += a[i] * b[i] + double(int(i > 2)) * a[i] * b[i];
    return r;
}
template <class T>
static T ddCovVerbatim(const SK::V6<T>& a, const SK::V6<T>& b)
{
    T r = T(0.0);
    for (int i = 0; i < 6; i++)
        r += a[i] * b[i] - double(int(i > 2)) * 0.5 * a[i] * b[i];
    return r;
}

static void legSanisand(int reps)
{
    typedef LD::Dual<6> D6;
    long bad = 0, n = 0, nonfinite = 0;
    for (int r = 0; r < reps; r++) {
        SK::V6<D6> a, b;
        const double ps = (r % 3 == 0) ? 0.15 : 0.0;   // a third of the draws carry specials
        for (int i = 0; i < 6; i++) {
            a[i].v = specialOr(ps); b[i].v = specialOr(ps);
            for (int k = 0; k < 6; k++) { a[i].d[k] = specialOr(ps); b[i].d[k] = specialOr(ps); }
        }
        if (r % 7 == 0) b = a;                           // the norm form ddContr(v, v)
        const D6 c1 = SK::ddContr(a, b), c0 = ddContrVerbatim(a, b);
        const D6 v1 = SK::ddCov(a, b),   v0 = ddCovVerbatim(a, b);
        n += 2;
        if (!SK::dualFinite(c0)) nonfinite++;
        if (!sameBits(c1, c0)) bad++;
        if (!sameBits(v1, v0)) bad++;
    }
    long mutN = 0, mutCaught = 0;                    // break-the-gate: reversed summation
    for (int r = 0; r < 4000; r++) {
        SK::V6<D6> a, b;
        for (int i = 0; i < 6; i++) { a[i] = D6::variable(srand1(), i); b[i] = D6(srand1()); b[i].d[(i + 1) % 6] = srand1(); }
        D6 rev = D6(0.0);
        for (int i = 5; i >= 0; i--) rev += a[i] * b[i] + double(int(i > 2)) * a[i] * b[i];
        mutN++; if (!sameBits(rev, SK::ddContr(a, b))) mutCaught++;
    }
    gate((double)mutCaught > 0.3 * mutN, "S break-the-gate: ddContr summed in reverse is caught on %ld of %ld",
         mutCaught, mutN);
    gate(bad == 0 && nonfinite > 0,
         "S ddContr / ddCov in Dual<6>: the short forms equal the verbatim loops bit for bit "
         "(%ld contractions, %ld with a non-finite result through the fallback), %ld mismatches",
         n, nonfinite, bad);

    // stateDependent's cached n.n and tr(n.n.n) against the expressions they replace
    SK::Params P;
    P.G0 = 125.0; P.nu = 0.05; P.e_init = 0.8; P.Mc = 1.25; P.c = 0.712; P.lambda_c = 0.019;
    P.e0 = 0.934; P.ksi = 0.7; P.P_atm = 100.0; P.m = 0.01; P.h0 = 7.05; P.ch = 0.968;
    P.nb = 1.1; P.A0 = 0.704; P.nd = 3.5; P.z_max = 4.0; P.cz = 600.0;
    P.Pmin = 1e-4; P.Presidual = 0.0; P.PreElastic = 0.0;
    long sbad = 0;
    for (int r = 0; r < reps; r++) {
        SK::V6<D6> st, al, fa, ain;
        const double p = 5.0 + 200.0 * urand();
        for (int i = 0; i < 6; i++) {
            st[i] = D6::variable((i < 3 ? -p : 0.0) + 0.3 * p * srand1(), i);
            al[i] = D6(0.05 * srand1()); fa[i] = D6(0.01 * srand1()); ain[i] = D6(0.04 * srand1());
        }
        SK::StateDep<D6> s;
        SK::stateDependent(P, st, al, fa, D6(0.75 + 0.05 * srand1()), ain, s);
        const SK::V6<D6> nn = SK::singleDot(s.n, s.n);
        const D6 tr = SK::trace(SK::singleDot(s.n, SK::singleDot(s.n, s.n)));
        const D6 c3 = SK::lodeAngle(s.n);
        for (int i = 0; i < 6; i++) if (!sameBits(nn[i], s.nn[i])) sbad++;
        if (!sameBits(tr, s.nnnTr)) sbad++;
        if (!sameBits(c3, s.cos3Theta)) sbad++;
    }
    gate(sbad == 0, "S stateDependent's cached n.n, tr(n.n.n) and cos3theta equal the expressions "
         "ModifiedEuler recomputed, bit for bit (%d states): %ld mismatches", reps, sbad);
}

// ---------------------------------------------------------------------------
//  Leg T: cost (informational, not gated)
// ---------------------------------------------------------------------------
template <class F>
static double bestNs(F f, int reps)
{
    double best = 1e300;
    for (int k = 0; k < 5; k++) {
        auto t0 = std::chrono::steady_clock::now();
        for (int r = 0; r < reps; r++) f();
        auto t1 = std::chrono::steady_clock::now();
        const double ns = std::chrono::duration<double, std::nano>(t1 - t0).count() / reps;
        if (ns < best) best = ns;
    }
    return best;
}

static void legCost()
{
    volatile double sink = 0.0;
    {   // corot H8: a rotated, stretched cloud, a random SPD core tangent
        double X[8][3], x[8][3], kd[576], fd[24], K[576];
        for (int a = 0; a < 8; a++) for (int d = 0; d < 3; d++) X[a][d] = ((a >> d) & 1) ? 0.5 : -0.5;
        const double c = cos(0.7), s = sin(0.7);
        for (int a = 0; a < 8; a++) {
            const double u = 1.03 * X[a][0], v = X[a][1], w = 0.98 * X[a][2];
            x[a][0] = c * u - s * v; x[a][1] = s * u + c * v; x[a][2] = w;
        }
        for (int i = 0; i < 24; i++) {
            fd[i] = srand1();
            for (int j = 0; j <= i; j++) kd[24 * i + j] = kd[24 * j + i] = urand() + (i == j ? 10.0 : 0.0);
        }
        const double ns = bestNs([&] { LC::corotConsistentTangent<24>(8, x, X, kd, fd, K); sink = sink + K[5]; }, 2000);
        printf("COST corot H8 corotConsistentTangent<24> %.0f ns\n", ns);
    }
    {   // mortar: a quad-quad pair, every node active
        int ns_, nm_; double Xs[4][3], Xm[4][3], ref[3];
        do { randomPair(ns_, nm_, Xs, Xm, ref); } while (ns_ != 4 || nm_ != 4);
        double p[4] = {-3, -2, -4, -1}, c[4] = {1, 1, 1, 1};
        static double K[24][24];
        int eqn[24]; for (int j = 0; j < 24; j++) eqn[j] = (j < 12) ? j : -1;
        if (MK::pairNormalTangent(4, Xs, 4, Xm, ref, p, c, 1e3, K) == 0) {
            const double t24 = bestNs([&] { MK::pairNormalTangent(4, Xs, 4, Xm, ref, p, c, 1e3, K); sink = sink + K[1][2]; }, 400);
            const double t12 = bestNs([&] { MK::pairNormalTangent(4, Xs, 4, Xm, ref, p, c, 1e3, K, 2, 0, eqn); sink = sink + K[1][2]; }, 400);
            MK::PairResult pr;
            double Xs8[MK::MAXN][3] = {}, Xm8[MK::MAXN][3] = {};
            for (int a = 0; a < 4; a++) for (int d = 0; d < 3; d++) { Xs8[a][d] = Xs[a][d]; Xm8[a][d] = Xm[a][d]; }
            const double ti = bestNs([&] { MK::integratePair(4, Xs8, 4, Xm8, ref, pr); sink = sink + pr.area; }, 4000);
            printf("COST mortar quad-quad integratePair %.0f ns, pairNormalTangent 24 dirs %.0f ns, "
                   "12 dirs (master fixed) %.0f ns\n", ti, t24, t12);
        }
    }
    (void)sink;
}

int main()
{
    long checked = 0, bad = 0;
    bad += legPrimitive<1>(4000, 0.2, checked);
    bad += legPrimitive<3>(4000, 0.2, checked);
    bad += legPrimitive<6>(4000, 0.2, checked);
    bad += legPrimitive<12>(2000, 0.2, checked);
    bad += legPrimitive<24>(2000, 0.2, checked);
    bad += legPrimitive<30>(1000, 0.2, checked);
    bad += legPrimitive<6>(4000, 0.0, checked);      // ordinary numbers only
    gate(bad == 0, "P LadrunoDual.h operators equal the pre-WP-273 copy bit for bit, value and "
         "every lane (N = 1, 3, 6, 12, 24, 30; specials incl. +-0, subnormals, +-inf, NaN): "
         "%ld results, %ld mismatches", checked, bad);
    long nchk = 0;
    const long nbad = legNested(3000, nchk);
    gate(nbad == 0, "P nested Dual<2, Dual<3>> equals the pre-WP-273 copy bit for bit: %ld results, "
         "%ld mismatches", nchk, nbad);
    {   // the WP-273 pow fix: x^0 at x = 0 is the constant 1 (the pre-WP lanes were NaN)
        LD::Dual<6> z(0.0); for (int i = 0; i < 6; i++) z.d[i] = srand1();
        pre273::Dual<6> zo; std::memcpy((void*)&zo, (const void*)&z, sizeof(z));
        const LD::Dual<6> q = LD::pow(z, 0.0), qm = LD::pow(-z, 0), q1 = LD::pow(z, 1.0);
        const pre273::Dual<6> qo = pre273::pow(zo, 0.0);
        bool ok = (q.v == 1.0 && qm.v == 1.0 && q1.v == 0.0);
        for (int i = 0; i < 6; i++) ok = ok && q.d[i] == 0.0 && qm.d[i] == 0.0 && q1.d[i] == z.d[i];
        bool oldNaN = true; for (int i = 0; i < 6; i++) oldNaN = oldNaN && (qo.d[i] != qo.d[i]);
        // nested: x^1 at x = 0 evaluates the inner x^0 in its lane factor
        typedef LD::Dual<2, LD::Dual<3> > O;
        O y(LD::Dual<3>(0.0)); y.d[0] = LD::Dual<3>(1.0); y.d[1] = LD::Dual<3>(-2.0);
        const O y1 = LD::pow(y, 1.0), y0 = LD::pow(y, 0.0);
        bool nfin = true;
        const double* py = reinterpret_cast<const double*>(&y1);
        for (int k = 0; k < (int)(sizeof(O) / sizeof(double)); k++) nfin = nfin && std::isfinite(py[k]);
        nfin = nfin && y1.d[0].v == 1.0 && y1.d[1].v == -2.0 && y0.v.v == 1.0 && y0.d[0].v == 0.0;
        gate(ok && oldNaN && nfin, "P pow(x, 0) at x = 0: value 1, every lane 0 (pre-WP: NaN lanes %s); "
             "pow(x, 1) lanes = dx; nested Dual<2, Dual<3>> x^1 at 0 finite: %s", oldNaN ? "confirmed" : "NOT seen",
             nfin ? "yes" : "NO");
    }
    const double fP = legPrimitiveMutant(4000);
    gate(fP > 0.3, "P break-the-gate: a regrouped division is caught on %.0f %% of draws", 100.0 * fP);
    legMortar(600);
    legSanisand(20000);
    legCost();
    printf("[checks] %d gates, %d failed\n", g_checks, g_fail);
    printf("RESULT: %s\n", g_fail ? "FAIL" : "PASS");
    return g_fail ? 1 : 0;
}
