// WP-269 (D-COROT): the full consistent SolidTransformationCorot tangent by
// Dual<3n> -- Brick H8 Dual<24>, Tet10 Dual<30> -- checked WITHOUT building
// OpenSees.
//
// Includes ONLY header-only, OpenSees-free code:
//   SRC/element/solidTransformation/LadrunoCorotKernel.h (the corot algebra, templated)
//   SRC/element/solidTransformation/LadrunoCorotLever.h (WP-276: the default lever, leg H)
//   SRC/material/nD/LadrunoDual.h
//
// The element CORE is written here (the corot seam is element-agnostic): the
// std small-strain kernel f_d = Σ_gp Bᵀσ(B u_d) w detJ on the reference
// configuration, with the H8 trilinear (2x2x2 Gauss) and the Bernstein-Bézier
// quadratic tet (BezierTet10's basis, 4-point rule) providers; the materials are
// ElasticIsotropic and a von Mises J2 radial return with linear isotropic
// hardening (one step from the virgin state, so σ(ε) is a function and the FD
// of the force is a valid reference). The material enters the element Dual
// through the ADAPTER σ_dual = σ(ε.v) + D(ε.v)·ε.d, D from the material's own
// tangent (here Dual<6> of σ(ε)): the element kinematics are tested apart from
// any material bug.
//
// Legs, each printing "ok  : ..." or "FAIL: ...":
//
//  A. BIT-IDENTITY of the double path (worker rule 2). `namespace pre` is a
//     VERBATIM copy of the pre-WP-269 SolidTransformationCorot.cpp (file-local
//     helpers, polarRotation, update, localizeDisp, globalizeForce,
//     globalizeStiff; Matrix/Vector replaced by arrays, the arithmetic
//     untouched). corotFrame/corotLocalize/corotForce<double> must reproduce R,
//     the centred clouds, Γ, u_d and f_global BIT FOR BIT (memcmp), n = 8 and
//     n = 10, on rotations up to and past π, strains up to 25 %.
//  B. POLAR DERIVATIVE: polarRotation<Dual<9>> (closed form at the converged
//     point) vs a central FD of the double Higham polar, on a plateau.
//  C. THE ORACLE: the Dual<3n> Jacobian of f_global(u) vs a central FD of the
//     double force on a step plateau, on large-rotation, near-π, large-strain,
//     plastic and small-strain states (H8 and Tet10). The value part equals the
//     double force bit for bit. The PRODUCTION entry corotConsistentTangent<N>
//     (fed kCore and fCore as globalizeStiff is) equals the oracle to round-off.
//     Elastic: the exact tangent is symmetric (f is the exact gradient of the
//     corotated energy).
//  D. THE DEFERRED-TERM TABLE: the shipped v2.0 tangent (pre::globalizeStiff)
//     against the oracle, the gap split EXACTLY by sequential freezing in the
//     Dual pass: the polar Hessian −(∂Γ/∂u)ᵀm (Γ frozen), the material-frame
//     coupling through u_d = Rᵀx⁰ − X⁰ (R frozen in localize), the force-
//     variation lever −Γᵀ(x⁰ × R δf_d) (its transpose partner), and the
//     remainder — which is proven equal to the ROTATIONAL LEVER Γᵀ W Γ,
//     W = Σ spin(x⁰_a) spin(R f_d,a), to round-off. The v2.0 header's "G2 = G1ᵀ
//     at equilibrium" drops it; it scales with the total-stress virial, not with
//     the strain.
//  E. BREAK-THE-GATE: the shipped v2.0 tangent, the oracle without the polar
//     Hessian, and the oracle without the material-frame coupling must each FAIL
//     the oracle tolerance on the large-strain states; v2.0 must be within
//     O(strain) at small strain (the deferral is what bites, nothing else).
//  G. THE ISSUE #1186 MODEL: the LadrunoUP -geom corot consolidation column,
//     assembled from these element pieces at its undrained state; the spectral
//     radius of the Newton error map I − A_T⁻¹ A_J per tangent variant.
//  F. COST: ns per element tangent, v2.0 vs consistent (g++ -O2).
//  H. WP-276, -corotTangent lever (the LadrunoUP default; opt-in on Brick and
//     Tet10): lever = v2 (pre::globalizeStiff, the pre-WP tangent, which
//     -corotTangent v2 keeps bit for bit) + ladruno_corot::corotRotationalLever
//     (the closed-form helper SolidTransformationCorot::globalizeStiff calls). On
//     every leg-C state: the helper equals the spin-product Γᵀ W Γ (rotLever);
//     lever equals the oracle with ONLY the two deferred terms removed (the polar
//     Hessian and the material-frame coupling with its transpose partner) to
//     round-off, so its gap to the oracle is exactly those two (bounded by
//     their sum; not always below the v2 gap entry-wise). Break-the-gate: the
//     lever with its sign flipped and the lever dropped (W = 0, which is v2)
//     must both fail that identity.
//     Zero core force: the lever is exactly zero. Also prints the gaps at the
//     binary tests' states (tests/test_corot_consistent_tangent.py) and the
//     #1186 model's spectral radius with the production helper (leg G).
//
// Build: g++ -O2 -std=c++17 -ffp-contract=off -I SRC/element/solidTransformation
//            -I SRC/material/nD tests/ladruno_corot_dual_check.cpp -o corotd
// -ffp-contract=off is LOAD-BEARING for the bit-identity gates (FMA contraction
// may fuse a*b+c differently in the two instantiations).
// Exit code 0 and "RESULT: PASS" iff every gate holds.

#include <LadrunoCorotKernel.h>
#include <LadrunoCorotLever.h>   // WP-276: the production rotational lever (leg H)
#include <chrono>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <cstring>
#include <initializer_list>

namespace LC = ladruno_corot;
using ladruno_dual::Dual;
using ladruno_dual::value;

static int g_fail = 0, g_checks = 0;
static const double PI = 3.14159265358979323846;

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

static bool sameArr(const double* a, const double* b, int n)
{
  return std::memcmp(a, b, sizeof(double) * n) == 0;
}

// =========================================================================== //
//  A. the pre-WP-269 SolidTransformationCorot.cpp, verbatim                   //
//     (@ origin/ladruno abdcf1026; Matrix(a,d) -> X[3a+d], Vector(i) -> v[i]) //
// =========================================================================== //
namespace pre {

enum { MAX_NODES = 10, NDF = 3, MAX_DOF = MAX_NODES * NDF };

inline void mat3_zero(double A[9]) { for (int i = 0; i < 9; i++) A[i] = 0.0; }
inline void mat3_iden(double A[9]) { mat3_zero(A); A[0] = A[4] = A[8] = 1.0; }

inline double det3(const double A[9])
{
  return A[0]*(A[4]*A[8] - A[5]*A[7])
       - A[1]*(A[3]*A[8] - A[5]*A[6])
       + A[2]*(A[3]*A[7] - A[4]*A[6]);
}

inline double inv3(const double A[9], double Ainv[9])
{
  double d = det3(A);
  if (d == 0.0) return 0.0;
  double di = 1.0 / d;
  Ainv[0] =  (A[4]*A[8] - A[5]*A[7]) * di;
  Ainv[1] = -(A[1]*A[8] - A[2]*A[7]) * di;
  Ainv[2] =  (A[1]*A[5] - A[2]*A[4]) * di;
  Ainv[3] = -(A[3]*A[8] - A[5]*A[6]) * di;
  Ainv[4] =  (A[0]*A[8] - A[2]*A[6]) * di;
  Ainv[5] = -(A[0]*A[5] - A[2]*A[3]) * di;
  Ainv[6] =  (A[3]*A[7] - A[4]*A[6]) * di;
  Ainv[7] = -(A[0]*A[7] - A[1]*A[6]) * di;
  Ainv[8] =  (A[0]*A[4] - A[1]*A[3]) * di;
  return d;
}

inline void matmul3(const double A[9], const double B[9], double C[9])
{
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      C[3*i+j] = A[3*i]*B[j] + A[3*i+1]*B[3+j] + A[3*i+2]*B[6+j];
}

inline void matTmul3(const double A[9], const double B[9], double C[9])
{
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      C[3*i+j] = A[i]*B[j] + A[3+i]*B[3+j] + A[6+i]*B[6+j];
}

inline void transpose3(const double A[9], double At[9])
{
  At[0]=A[0]; At[1]=A[3]; At[2]=A[6];
  At[3]=A[1]; At[4]=A[4]; At[5]=A[7];
  At[6]=A[2]; At[7]=A[5]; At[8]=A[8];
}

inline void matvec3(const double A[9], const double x[3], double y[3])
{
  y[0] = A[0]*x[0] + A[1]*x[1] + A[2]*x[2];
  y[1] = A[3]*x[0] + A[4]*x[1] + A[5]*x[2];
  y[2] = A[6]*x[0] + A[7]*x[1] + A[8]*x[2];
}

inline void matTvec3(const double A[9], const double x[3], double y[3])
{
  y[0] = A[0]*x[0] + A[3]*x[1] + A[6]*x[2];
  y[1] = A[1]*x[0] + A[4]*x[1] + A[7]*x[2];
  y[2] = A[2]*x[0] + A[5]*x[1] + A[8]*x[2];
}

inline void axialSkew(const double M[9], double v[3])
{
  v[0] = 0.5 * (M[7] - M[5]);
  v[1] = 0.5 * (M[2] - M[6]);
  v[2] = 0.5 * (M[3] - M[1]);
}

inline void spin3(const double p[3], double S[9])
{
  S[0] = 0.0;   S[1] = -p[2]; S[2] =  p[1];
  S[3] = p[2];  S[4] = 0.0;   S[5] = -p[0];
  S[6] = -p[1]; S[7] = p[0];  S[8] = 0.0;
}

inline double frob3(const double A[9])
{
  double s = 0.0; for (int i = 0; i < 9; i++) s += A[i]*A[i]; return sqrt(s);
}

inline int polarRotation(const double H[9], double R[9])
{
  double X[9]; for (int i = 0; i < 9; i++) X[i] = H[i];
  if (det3(X) <= 0.0) return -1;

  const int    maxIter = 50;
  const double tol      = 1.0e-15;
  double Xinv[9], XinvT[9], Xnew[9];

  for (int it = 0; it < maxIter; it++) {
    if (inv3(X, Xinv) == 0.0) return -1;
    transpose3(Xinv, XinvT);
    double g = sqrt(frob3(Xinv) / frob3(X));
    if (!(g > 0.0)) g = 1.0;
    double diff = 0.0;
    for (int i = 0; i < 9; i++) {
      Xnew[i] = 0.5 * (g * X[i] + (1.0/g) * XinvT[i]);
      double d = Xnew[i] - X[i];
      diff += d*d;
    }
    for (int i = 0; i < 9; i++) X[i] = Xnew[i];
    if (sqrt(diff) < tol) break;
  }
  for (int i = 0; i < 9; i++) R[i] = X[i];
  return (det3(R) > 0.0) ? 0 : -1;
}

struct Corot {
  int numNodes = 0;
  double Rmat[9];
  double xrel[MAX_NODES][3];
  double Xrel[MAX_NODES][3];
  double Gamma[3][MAX_DOF];

  Corot()
  {
    mat3_iden(Rmat);
    for (int a = 0; a < MAX_NODES; a++)
      for (int d = 0; d < 3; d++) { xrel[a][d] = 0.0; Xrel[a][d] = 0.0; }
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < MAX_DOF; j++) Gamma[i][j] = 0.0;
  }

  int update(int nn, const double* refCrds, const double* curCrds)
  {
    if (nn < 1 || nn > MAX_NODES) return -1;
    numNodes = nn;

    double Xc[3] = {0,0,0}, xc[3] = {0,0,0};
    for (int a = 0; a < nn; a++)
      for (int d = 0; d < 3; d++) {
        Xc[d] += refCrds[3*a + d];
        xc[d] += curCrds[3*a + d];
      }
    for (int d = 0; d < 3; d++) { Xc[d] /= nn; xc[d] /= nn; }

    double H[9]; mat3_zero(H);
    for (int a = 0; a < nn; a++) {
      for (int d = 0; d < 3; d++) {
        Xrel[a][d] = refCrds[3*a + d] - Xc[d];
        xrel[a][d] = curCrds[3*a + d] - xc[d];
      }
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          H[3*i+j] += xrel[a][i] * Xrel[a][j];
    }

    if (polarRotation(H, Rmat) != 0) {
      mat3_iden(Rmat);
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < MAX_DOF; j++) Gamma[i][j] = 0.0;
      return -1;
    }

    double S[9]; matTmul3(Rmat, H, S);
    for (int i = 0; i < 3; i++)
      for (int j = i+1; j < 3; j++) {
        double avg = 0.5*(S[3*i+j] + S[3*j+i]);
        S[3*i+j] = S[3*j+i] = avg;
      }
    double trS = S[0] + S[4] + S[8];
    double AS[9];
    for (int i = 0; i < 9; i++) AS[i] = -S[i];
    AS[0] += trS; AS[4] += trS; AS[8] += trS;
    double ASinv[9];
    if (inv3(AS, ASinv) == 0.0) {
      mat3_iden(Rmat);
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < MAX_DOF; j++) Gamma[i][j] = 0.0;
      return -1;
    }

    for (int i = 0; i < 3; i++)
      for (int j = 0; j < MAX_DOF; j++) Gamma[i][j] = 0.0;

    for (int b = 0; b < nn; b++) {
      for (int k = 0; k < 3; k++) {
        double M[9];
        for (int i = 0; i < 3; i++)
          for (int j = 0; j < 3; j++)
            M[3*i+j] = Rmat[3*k+i] * Xrel[b][j];
        double v[3]; axialSkew(M, v);
        double rhs[3] = {2.0*v[0], 2.0*v[1], 2.0*v[2]};
        double w[3]; matvec3(ASinv, rhs, w);
        double ws[3]; matvec3(Rmat, w, ws);
        for (int i = 0; i < 3; i++)
          Gamma[i][3*b + k] = ws[i];
      }
    }
    return 0;
  }

  void localizeDisp(double* uCore) const
  {
    for (int a = 0; a < numNodes; a++) {
      double ud[3]; matTvec3(Rmat, xrel[a], ud);
      for (int d = 0; d < 3; d++)
        uCore[3*a + d] = ud[d] - Xrel[a][d];
    }
  }

  void globalizeForce(const double* fCore, double* fGlobal) const
  {
    const int n = numNodes;
    double Rf[MAX_NODES][3];
    double m[3] = {0,0,0};
    double fSum[3] = {0,0,0};
    for (int a = 0; a < n; a++) {
      double fd[3] = { fCore[3*a], fCore[3*a+1], fCore[3*a+2] };
      matvec3(Rmat, fd, Rf[a]);
      for (int d = 0; d < 3; d++) fSum[d] += Rf[a][d];
      m[0] += xrel[a][1]*Rf[a][2] - xrel[a][2]*Rf[a][1];
      m[1] += xrel[a][2]*Rf[a][0] - xrel[a][0]*Rf[a][2];
      m[2] += xrel[a][0]*Rf[a][1] - xrel[a][1]*Rf[a][0];
    }
    const double invn = 1.0 / n;
    for (int b = 0; b < n; b++)
      for (int d = 0; d < 3; d++) {
        double gtm = Gamma[0][3*b+d]*m[0] + Gamma[1][3*b+d]*m[1]
                   + Gamma[2][3*b+d]*m[2];
        fGlobal[3*b + d] = Rf[b][d] - invn*fSum[d] - gtm;
      }
  }

  // kCore, K: ndof x ndof row-major
  void globalizeStiff(const double* kCore, const double* fCore, double* Kout) const
  {
    const int n = numNodes;
    const int ndof = 3 * n;
    double K[MAX_DOF * MAX_DOF];
    for (int i = 0; i < ndof * ndof; i++) K[i] = 0.0;

    double Rt[9]; transpose3(Rmat, Rt);
    for (int a = 0; a < n; a++)
      for (int b = 0; b < n; b++) {
        double blk[9], tmp[9], out[9];
        for (int i = 0; i < 3; i++)
          for (int j = 0; j < 3; j++)
            blk[3*i+j] = kCore[(3*a+i)*ndof + 3*b+j];
        matmul3(Rmat, blk, tmp);
        matmul3(tmp, Rt, out);
        for (int i = 0; i < 3; i++)
          for (int j = 0; j < 3; j++)
            K[(3*a+i)*ndof + 3*b+j] = out[3*i+j];
      }

    for (int b = 0; b < n; b++) {
      double fd[3] = { fCore[3*b], fCore[3*b+1], fCore[3*b+2] };
      double Rfb[3]; matvec3(Rmat, fd, Rfb);
      double Sp[9]; spin3(Rfb, Sp);
      for (int i = 0; i < 3; i++)
        for (int c = 0; c < ndof; c++) {
          double v = Sp[3*i]*Gamma[0][c] + Sp[3*i+1]*Gamma[1][c]
                   + Sp[3*i+2]*Gamma[2][c];
          K[(3*b + i)*ndof + c] += -v;
          K[c*ndof + 3*b + i] += -v;
        }
    }
    std::memcpy(Kout, K, sizeof(double) * ndof * ndof);
  }
};

}  // namespace pre

// =========================================================================== //
//  Element core providers                                                    //
// =========================================================================== //
struct Shape {
  int n = 0, ngp = 0;
  double X[30];                 // reference nodal coords, n x 3
  double dNdX[27][30];          // per gp: dN_a/dX_K at [3a+K]
  double wdet[27];              // per gp: weight * detJ
};

static bool finishGP(Shape& s, int g, const double* dNdxi /* n x 3 */, double w)
{
  double J[9] = {0};
  for (int a = 0; a < s.n; a++)
    for (int i = 0; i < 3; i++)
      for (int K = 0; K < 3; K++)
        J[3*i+K] += s.X[3*a+i] * dNdxi[3*a+K];     // dX_i/dxi_K
  double Ji[9];
  double det = LC::inv3(J, Ji);
  if (!(det > 0.0)) return false;
  for (int a = 0; a < s.n; a++)
    for (int K = 0; K < 3; K++) {
      double v = 0.0;
      for (int i = 0; i < 3; i++) v += dNdxi[3*a+i] * Ji[3*i+K];   // dN/dX_K = Σ dN/dxi_i dxi_i/dX_K
      s.dNdX[g][3*a+K] = v;
    }
  s.wdet[g] = w * det;
  return true;
}

static bool makeH8(Shape& s, const double* X)
{
  static const double nat[8][3] = {{-1,-1,-1},{1,-1,-1},{1,1,-1},{-1,1,-1},
                                   {-1,-1,1},{1,-1,1},{1,1,1},{-1,1,1}};
  s.n = 8; s.ngp = 8;
  std::memcpy(s.X, X, sizeof(double) * 24);
  const double gp = 1.0 / std::sqrt(3.0);
  int g = 0;
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++, g++) {
        double xi[3] = {(i ? gp : -gp), (j ? gp : -gp), (k ? gp : -gp)};
        double d[24];
        for (int a = 0; a < 8; a++) {
          double f[3];
          for (int q = 0; q < 3; q++) f[q] = 1.0 + nat[a][q] * xi[q];
          d[3*a+0] = 0.125 * nat[a][0] * f[1] * f[2];
          d[3*a+1] = 0.125 * nat[a][1] * f[0] * f[2];
          d[3*a+2] = 0.125 * nat[a][2] * f[0] * f[1];
        }
        if (!finishGP(s, g, d, 1.0)) return false;
      }
  return true;
}

// Bernstein-Bézier quadratic tet: control points 0..3 (vertices), then edges
// 4=(0,1) 5=(1,2) 6=(0,2) 7=(0,3) 8=(1,3) 9=(2,3). B_i = λ_i², B_ij = 2λ_iλ_j.
static bool makeTet10(Shape& s, const double* X)
{
  static const int E[6][2] = {{0,1},{1,2},{0,2},{0,3},{1,3},{2,3}};
  s.n = 10; s.ngp = 4;
  std::memcpy(s.X, X, sizeof(double) * 30);
  const double a = 0.5854101966249685, b = 0.1381966011250105;
  const double pts[4][3] = {{b,b,b},{a,b,b},{b,a,b},{b,b,a}};
  // dλ/dξ for λ0 = 1-r-s-t, λ1 = r, λ2 = s, λ3 = t
  static const double dl[4][3] = {{-1,-1,-1},{1,0,0},{0,1,0},{0,0,1}};
  for (int g = 0; g < 4; g++) {
    double lam[4] = {1.0 - pts[g][0] - pts[g][1] - pts[g][2], pts[g][0], pts[g][1], pts[g][2]};
    double d[30];
    for (int v = 0; v < 4; v++)
      for (int K = 0; K < 3; K++) d[3*v+K] = 2.0 * lam[v] * dl[v][K];
    for (int e = 0; e < 6; e++) {
      int i = E[e][0], j = E[e][1];
      for (int K = 0; K < 3; K++)
        d[3*(4+e)+K] = 2.0 * (dl[i][K] * lam[j] + lam[i] * dl[j][K]);
    }
    if (!finishGP(s, g, d, 1.0 / 24.0)) return false;
  }
  return true;
}

// ---- materials (Voigt: xx yy zz xy yz xz, engineering shear) -------------
struct Mat {
  double E = 200.0, nu = 0.3;
  bool plastic = false;
  double sigY = 0.30, Hiso = 2.0;
};

template <class T>
static void stressOf(const Mat& m, const T eps[6], T sig[6])
{
  const double G = m.E / (2.0 * (1.0 + m.nu));
  const double K = m.E / (3.0 * (1.0 - 2.0 * m.nu));
  T tr = eps[0] + eps[1] + eps[2];
  T e[6] = {eps[0] - tr / 3.0, eps[1] - tr / 3.0, eps[2] - tr / 3.0,
            0.5 * eps[3], 0.5 * eps[4], 0.5 * eps[5]};          // tensor deviator
  T s[6];
  for (int i = 0; i < 6; i++) s[i] = 2.0 * G * e[i];
  if (m.plastic) {
    T ss = s[0]*s[0] + s[1]*s[1] + s[2]*s[2] + 2.0*(s[3]*s[3] + s[4]*s[4] + s[5]*s[5]);
    T q = sqrt(1.5 * ss);
    T f = q - m.sigY;
    if (value(f) > 0.0) {
      T dl = f / (3.0 * G + m.Hiso);
      T fac = 1.0 - 3.0 * G * dl / q;
      for (int i = 0; i < 6; i++) s[i] = fac * s[i];
    }
  }
  for (int i = 0; i < 3; i++) sig[i] = s[i] + K * tr;
  for (int i = 3; i < 6; i++) sig[i] = s[i];
}

// the material's own tangent at ε (Dual<6>; the adapter's D)
static void tangentOf(const Mat& m, const double eps[6], double sig[6], double D[36])
{
  typedef Dual<6> D6;
  D6 e[6], s[6];
  for (int i = 0; i < 6; i++) e[i] = D6::variable(eps[i], i);
  stressOf(m, e, s);
  for (int i = 0; i < 6; i++) {
    sig[i] = s[i].v;
    for (int j = 0; j < 6; j++) D[6*i+j] = s[i].d[j];
  }
}

// B·u at gp g (Voigt engineering strain)
template <class T>
static void strainAt(const Shape& sh, int g, const T* u, T eps[6])
{
  for (int i = 0; i < 6; i++) eps[i] = T(0.0);
  for (int a = 0; a < sh.n; a++) {
    const double* gr = &sh.dNdX[g][3*a];
    eps[0] += gr[0] * u[3*a];
    eps[1] += gr[1] * u[3*a+1];
    eps[2] += gr[2] * u[3*a+2];
    eps[3] += gr[1] * u[3*a] + gr[0] * u[3*a+1];
    eps[4] += gr[2] * u[3*a+1] + gr[1] * u[3*a+2];
    eps[5] += gr[2] * u[3*a] + gr[0] * u[3*a+2];
  }
}

template <class T>
static void addBtSigma(const Shape& sh, int g, const T sig[6], T* f)
{
  const double w = sh.wdet[g];
  for (int a = 0; a < sh.n; a++) {
    const double* gr = &sh.dNdX[g][3*a];
    f[3*a]   += w * (gr[0]*sig[0] + gr[1]*sig[3] + gr[2]*sig[5]);
    f[3*a+1] += w * (gr[1]*sig[1] + gr[0]*sig[3] + gr[2]*sig[4]);
    f[3*a+2] += w * (gr[2]*sig[2] + gr[1]*sig[4] + gr[0]*sig[5]);
  }
}

// core force; for a Dual the material goes through the adapter
static void coreForce(const Shape& sh, const Mat& m, const double* ud, double* fd)
{
  for (int i = 0; i < 3*sh.n; i++) fd[i] = 0.0;
  for (int g = 0; g < sh.ngp; g++) {
    double e[6], s[6];
    strainAt(sh, g, ud, e);
    stressOf(m, e, s);
    addBtSigma(sh, g, s, fd);
  }
}

template <int N>
static void coreForce(const Shape& sh, const Mat& m, const Dual<N>* ud, Dual<N>* fd)
{
  for (int i = 0; i < 3*sh.n; i++) fd[i] = Dual<N>(0.0);
  for (int g = 0; g < sh.ngp; g++) {
    Dual<N> e[6], s[6];
    strainAt(sh, g, ud, e);
    double ev[6], sv[6], D[36];
    for (int i = 0; i < 6; i++) ev[i] = e[i].v;
    tangentOf(m, ev, sv, D);
    for (int i = 0; i < 6; i++) {                 // σ_dual = σ(ε.v) + D·ε.d
      s[i] = Dual<N>(sv[i]);
      for (int k = 0; k < N; k++) {
        double v = 0.0;
        for (int j = 0; j < 6; j++) v += D[6*i+j] * e[j].d[k];
        s[i].d[k] = v;
      }
    }
    addBtSigma(sh, g, s, fd);
  }
}

// k_d = Σ Bᵀ D B w detJ  (row-major ndof x ndof)
static void coreTangent(const Shape& sh, const Mat& m, const double* ud, double* kd)
{
  const int nd = 3*sh.n;
  for (int i = 0; i < nd*nd; i++) kd[i] = 0.0;
  for (int g = 0; g < sh.ngp; g++) {
    double e[6], s[6], D[36];
    strainAt(sh, g, ud, e);
    tangentOf(m, e, s, D);
    double B[6][30];
    for (int a = 0; a < sh.n; a++) {
      const double* gr = &sh.dNdX[g][3*a];
      double cols[6][3] = {{gr[0],0,0},{0,gr[1],0},{0,0,gr[2]},
                           {gr[1],gr[0],0},{0,gr[2],gr[1]},{gr[2],0,gr[0]}};
      for (int r = 0; r < 6; r++)
        for (int d = 0; d < 3; d++) B[r][3*a+d] = cols[r][d];
    }
    double DB[6][30];
    for (int r = 0; r < 6; r++)
      for (int c = 0; c < nd; c++) {
        double v = 0.0;
        for (int k = 0; k < 6; k++) v += D[6*r+k] * B[k][c];
        DB[r][c] = v;
      }
    for (int i = 0; i < nd; i++)
      for (int j = 0; j < nd; j++) {
        double v = 0.0;
        for (int r = 0; r < 6; r++) v += B[r][i] * DB[r][j];
        kd[i*nd+j] += sh.wdet[g] * v;
      }
  }
}

// =========================================================================== //
//  The element force through the corot seam                                   //
// =========================================================================== //
// double: what the production element runs (seam 0, 2, core, 3).
static bool elemForce(const Shape& sh, const Mat& m, const double* u, double* fg,
                      double* fdOut = 0, double* kdOut = 0,
                      double (*xrelOut)[3] = 0, double (*XrelOut)[3] = 0)
{
  const int n = sh.n;
  double x[30] = {0}, R[9], xr[LC::MAXN][3], Xr[LC::MAXN][3], G[3][LC::MAXDOF];
  for (int i = 0; i < 3*n; i++) x[i] = sh.X[i] + u[i];
  if (LC::corotFrame<double>(n, sh.X, x, R, xr, Xr, G) != 0) return false;
  double ud[30], fd[30];
  LC::corotLocalize<double>(n, R, xr, Xr, ud);
  coreForce(sh, m, ud, fd);
  LC::corotForce<double>(n, R, xr, G, fd, fg);
  if (fdOut) std::memcpy(fdOut, fd, sizeof(double) * 3*n);
  if (kdOut) coreTangent(sh, m, ud, kdOut);
  if (xrelOut) std::memcpy(xrelOut, xr, sizeof(double) * 3*n);
  if (XrelOut) std::memcpy(XrelOut, Xr, sizeof(double) * 3*n);
  return true;
}

// Dual<N>: seed u. Freeze switches drop one dependency (attribution, mutants):
//   gamma          Γ's derivative (the polar Hessian −(∂Γ/∂u)ᵀ m)
//   rotInLocalize  R's derivative inside u_d = Rᵀx⁰ − X⁰ (material-frame coupling)
//   fdInLever      f_d's derivative inside m and the centroid sum (the force-
//                  variation lever  −Γᵀ(x⁰ × R δf_d) − (1/n) Σ R δf_d)
struct Freeze { bool gamma = false; bool rotInLocalize = false; bool fdInLever = false; };

// corotForce with the f_d derivative optionally dropped from m and fSum (the
// kernel's corotForce, line for line, otherwise).
template <class T>
static void corotForceSplit(int n, const T Rmat[9], const T (*xrel)[3],
                            const T (*Gamma)[LC::MAXDOF], const T *fd, T *fg, bool frz)
{
  T Rf[LC::MAXN][3], RfL[LC::MAXN][3];
  T m[3] = {T(0.0), T(0.0), T(0.0)};
  T fSum[3] = {T(0.0), T(0.0), T(0.0)};
  for (int a = 0; a < n; a++) {
    T f[3] = { fd[3*a], fd[3*a+1], fd[3*a+2] };
    LC::matvec3(Rmat, f, Rf[a]);
    T fl[3] = { frz ? T(value(fd[3*a])) : fd[3*a], frz ? T(value(fd[3*a+1])) : fd[3*a+1],
                frz ? T(value(fd[3*a+2])) : fd[3*a+2] };
    LC::matvec3(Rmat, fl, RfL[a]);
    for (int d = 0; d < 3; d++) fSum[d] += RfL[a][d];
    m[0] += xrel[a][1]*RfL[a][2] - xrel[a][2]*RfL[a][1];
    m[1] += xrel[a][2]*RfL[a][0] - xrel[a][0]*RfL[a][2];
    m[2] += xrel[a][0]*RfL[a][1] - xrel[a][1]*RfL[a][0];
  }
  const double invn = 1.0 / n;
  for (int b = 0; b < n; b++)
    for (int d = 0; d < 3; d++) {
      T gtm = Gamma[0][3*b+d]*m[0] + Gamma[1][3*b+d]*m[1] + Gamma[2][3*b+d]*m[2];
      fg[3*b + d] = Rf[b][d] - invn*fSum[d] - gtm;
    }
}

template <int N>
static bool elemJacobian(const Shape& sh, const Mat& m, const double* u, double* J,
                         double* fval, Freeze fz = Freeze())
{
  typedef Dual<N> D;
  const int n = sh.n, nd = 3*n;
  D x[30], R[9], xr[LC::MAXN][3], G[3][LC::MAXDOF];
  double Xr[LC::MAXN][3];
  for (int i = 0; i < nd; i++) x[i] = D::variable(sh.X[i] + u[i], i);
  if (LC::corotFrame<D>(n, sh.X, x, R, xr, Xr, G) != 0) return false;
  if (fz.gamma)
    for (int i = 0; i < 3; i++)
      for (int c = 0; c < LC::MAXDOF; c++) G[i][c] = D(G[i][c].v);
  D ud[30], fd[30], fg[30];
  if (fz.rotInLocalize) {
    D Rf[9]; for (int i = 0; i < 9; i++) Rf[i] = D(R[i].v);
    LC::corotLocalize<D>(n, Rf, xr, Xr, ud);
  } else {
    LC::corotLocalize<D>(n, R, xr, Xr, ud);
  }
  coreForce<N>(sh, m, ud, fd);
  if (fz.fdInLever) corotForceSplit<D>(n, R, xr, G, fd, fg, true);
  else              LC::corotForce<D>(n, R, xr, G, fd, fg);
  for (int r = 0; r < nd; r++) {
    if (fval) fval[r] = fg[r].v;
    for (int c = 0; c < nd; c++) J[r*nd+c] = fg[r].d[c];
  }
  return true;
}

static double maxAbs(const double* A, int n)
{
  double s = 0.0; for (int i = 0; i < n; i++) s = std::fmax(s, std::fabs(A[i])); return s;
}
static double maxDiff(const double* A, const double* B, int n)
{
  double s = 0.0; for (int i = 0; i < n; i++) s = std::fmax(s, std::fabs(A[i] - B[i])); return s;
}

// central FD of the double force, per column, best over a step ladder; also
// counts the plateau (steps within 10x of the best).
static double fdError(const Shape& sh, const Mat& m, const double* u, const double* Jref,
                      double* bestH, int* plateau)
{
  const int nd = 3*sh.n;
  const double sc = maxAbs(Jref, nd*nd);
  const double hs[8] = {1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6, 1e-6, 3e-7};
  double worst = 0.0, hAtWorst = 0.0; int platMin = 99;
  for (int j = 0; j < nd; j++) {
    double e[8];
    for (int ih = 0; ih < 8; ih++) {
      double up[30], um[30], fp[30], fm[30];
      std::memcpy(up, u, sizeof(double)*nd); std::memcpy(um, u, sizeof(double)*nd);
      up[j] += hs[ih]; um[j] -= hs[ih];
      e[ih] = 1e300;
      if (!elemForce(sh, m, up, fp) || !elemForce(sh, m, um, fm)) continue;
      double err = 0.0;
      for (int i = 0; i < nd; i++)
        err = std::fmax(err, std::fabs((fp[i] - fm[i]) / (2.0*hs[ih]) - Jref[i*nd+j]));
      e[ih] = err / sc;
    }
    int ib = 0; for (int ih = 1; ih < 8; ih++) if (e[ih] < e[ib]) ib = ih;
    int pl = 0; for (int ih = 0; ih < 8; ih++) if (e[ih] <= 10.0 * e[ib] + 1e-13) pl++;
    platMin = (pl < platMin) ? pl : platMin;
    if (e[ib] > worst) { worst = e[ib]; hAtWorst = hs[ib]; }
  }
  if (bestH) *bestH = hAtWorst;
  if (plateau) *plateau = platMin;
  return worst;
}

// ---- geometry helpers ----------------------------------------------------
static void rotXYZ(double a, double b, double c, double R[9])
{
  double ca = cos(a), sa = sin(a), cb = cos(b), sb = sin(b), cc = cos(c), sc = sin(c);
  double Rz[9] = {ca,-sa,0, sa,ca,0, 0,0,1};
  double Ry[9] = {cb,0,sb, 0,1,0, -sb,0,cb};
  double Rx[9] = {1,0,0, 0,cc,-sc, 0,sc,cc};
  double T[9]; LC::matmul3(Ry, Rz, T); LC::matmul3(Rx, T, R);
}

// u = (Q (I + eps·Bm) − I) X + wiggle·w_a
static void affineDisp(const Shape& sh, const double Q[9], double eps, const double Bm[9],
                       double wig, double* u)
{
  double F[9], A[9];
  for (int i = 0; i < 9; i++) A[i] = eps * Bm[i];
  A[0] += 1.0; A[4] += 1.0; A[8] += 1.0;
  LC::matmul3(Q, A, F);
  for (int a = 0; a < sh.n; a++) {
    double y[3]; LC::matvec3(F, &sh.X[3*a], y);
    for (int d = 0; d < 3; d++) {
      double w = wig * (0.013 * std::sin(1.7 * a + 2.3 * d + 0.4) - 0.006 * std::cos(0.9 * a * d + 1.1));
      u[3*a+d] = y[d] - sh.X[3*a+d] + w;
    }
  }
}

static const double H8X[24] = {
  0.00, 0.00, 0.00,  1.00, 0.10, 0.05,  1.10, 1.00, 0.00,  0.05, 0.95, 0.10,
  0.00, 0.05, 1.00,  1.00, 0.00, 1.05,  1.05, 1.00, 1.10,  0.00, 1.00, 0.95 };

static void tet10X(double* X)
{
  const double V[4][3] = {{0.0,0.0,0.0},{1.1,0.05,0.0},{0.1,0.95,0.05},{0.05,0.1,1.05}};
  static const int E[6][2] = {{0,1},{1,2},{0,2},{0,3},{1,3},{2,3}};
  for (int v = 0; v < 4; v++) for (int d = 0; d < 3; d++) X[3*v+d] = V[v][d];
  for (int e = 0; e < 6; e++)
    for (int d = 0; d < 3; d++)
      X[3*(4+e)+d] = 0.5 * (V[E[e][0]][d] + V[E[e][1]][d]) + 0.02 * std::sin(3.0*e + d);
}

struct State {
  const char* name;
  int tet;            // 0 = H8, 1 = Tet10
  double rot[3];
  double eps;
  bool plastic;
  double wiggle;
};

static const double BASE[9] = {1.0, 0.4, -0.3, 0.4, -0.6, 0.2, -0.3, 0.2, 0.8};

// The rotational lever Γᵀ W Γ, W = Σ_a spin(x_a⁰) spin(R f_d,a): the part of
// −Γᵀ ∂m/∂x (f_d fixed) that the v2.0 "G2 = G1ᵀ" pairing leaves out. Its size is
// the element's total-stress virial Σ x⁰ ⊗ R f_d, O(σ·V) — NOT O(strain).
static void rotLever(int n, const double R[9], const double (*xr)[3],
                     const double (*G)[LC::MAXDOF], const double* fd, double* out)
{
  const int nd = 3*n;
  double W[9] = {0};
  for (int a = 0; a < n; a++) {
    double Rf[3], f[3] = {fd[3*a], fd[3*a+1], fd[3*a+2]};
    LC::matvec3(R, f, Rf);
    double Sx[9], Sf[9], P[9];
    LC::spin3(xr[a], Sx); LC::spin3(Rf, Sf); LC::matmul3(Sx, Sf, P);
    for (int i = 0; i < 9; i++) W[i] += P[i];
  }
  for (int r = 0; r < nd; r++)
    for (int c = 0; c < nd; c++) {
      double v = 0.0;
      for (int k = 0; k < 3; k++)
        for (int l = 0; l < 3; l++) v += G[k][r] * W[3*k+l] * G[l][c];
      out[r*nd + c] = v;
    }
}

// =========================================================================== //
//  G. A model of the issue #1186 deck (LadrunoUP -geom corot consolidation)   //
// =========================================================================== //
// The oedometric column of tests/_testbed/up_hypo_consolidation_newton.py with
// -geom corot: nz = 8 H8 u-p elements (1 x 1 x 0.5), x/y fixed everywhere, the
// base fixed in z, drained at the top; ElasticIsotropic E = 1e4, nu = 0.3,
// Kf = 2.2e6, n = 0.4, k = 1e-4, rho_sat = 2, dt = 0.2. The state is the
// undrained response to q = qfrac * E (p ≈ q in the column, p = 0 at the top,
// skeleton strain q / (E_oed + M) ≈ 4e-4): the TOTAL stress −q is large while
// the strain is tiny, so the "O(strain)" deferral is not small here — the
// geometric terms scale with the total stress (p carries it).
//
// The u-p element is modelled as LadrunoUP does it (ADR 78): fCore = f'(u_d) −
// Q p through the corot seam; the u-p block −R̄Q (shipped) or −G(Q) (exact:
// G = the seam's globalizeForce, linear in its input, so −G(Q) is ∂f/∂p); the
// p-row [ (R̄Q)ᵀ, S ]·c2 + [0, H] (shipped) vs the incremental residual's
// [ G(Q)ᵀ, S ]/dt + [0, H] (exact: Qᵀ ∂u_d/∂x = G(Q)ᵀ because the corot force
// is (∂u_d/∂x)ᵀ f_d). The mass c3·M is the same on both sides.
//
// It prints the spectral radius ρ(I − A_T⁻¹ A_J) of the Newton error map at that
// state (A_J the exact Jacobian, A_T a tangent): ρ > 1 is an error mode that
// GROWS per iteration from round-off — the #1186 symptom (×1.52 / ×1.66).
static int luFactor(int n, double* A, int* piv)
{
  for (int k = 0; k < n; k++) {
    int p = k;
    for (int i = k + 1; i < n; i++) if (std::fabs(A[i*n+k]) > std::fabs(A[p*n+k])) p = i;
    if (A[p*n+k] == 0.0) return -1;
    piv[k] = p;
    if (p != k) for (int j = 0; j < n; j++) { double t = A[k*n+j]; A[k*n+j] = A[p*n+j]; A[p*n+j] = t; }
    for (int i = k + 1; i < n; i++) {
      double l = A[i*n+k] / A[k*n+k];
      A[i*n+k] = l;
      for (int j = k + 1; j < n; j++) A[i*n+j] -= l * A[k*n+j];
    }
  }
  return 0;
}
static void luSolve(int n, const double* A, const int* piv, double* b)
{
  for (int k = 0; k < n; k++) { double t = b[k]; b[k] = b[piv[k]]; b[piv[k]] = t;
    for (int i = k + 1; i < n; i++) b[i] -= A[i*n+k] * b[k]; }
  for (int k = n - 1; k >= 0; k--) { for (int j = k + 1; j < n; j++) b[k] -= A[k*n+j] * b[j]; b[k] /= A[k*n+k]; }
}

// ρ of (I − T⁻¹ J) by a long power iteration (geometric mean of the growth).
static double newtonRho(int n, const double* T, const double* J)
{
  static double LU[64*64]; int piv[64];
  std::memcpy(LU, T, sizeof(double) * n * n);
  if (luFactor(n, LU, piv) != 0) return -1.0;
  double v[64];
  for (int i = 0; i < n; i++) v[i] = std::sin(1.3 * i + 0.7) + 0.3 * std::cos(2.9 * i);
  double logSum = 0.0; int cnt = 0;
  for (int it = 0; it < 600; it++) {
    double nv = 0.0; for (int i = 0; i < n; i++) nv += v[i] * v[i]; nv = std::sqrt(nv);
    for (int i = 0; i < n; i++) v[i] /= nv;
    double w[64];
    for (int i = 0; i < n; i++) { double s = 0.0; for (int j = 0; j < n; j++) s += J[i*n+j] * v[j]; w[i] = s; }
    luSolve(n, LU, piv, w);
    double nw = 0.0;
    for (int i = 0; i < n; i++) { v[i] -= w[i]; nw += v[i] * v[i]; }
    nw = std::sqrt(nw);
    if (!(nw > 1e-300)) return 0.0;
    if (it >= 400) { logSum += std::log(nw); cnt++; }
  }
  return std::exp(logSum / cnt);
}

static void issue1186Model()
{
  const double E = 1.0e4, NU = 0.3, KF = 2.2e6, PORO = 0.4, PERM = 1.0e-4, RHO = 2.0, DT = 0.2;
  const int NZ = 8; const double HZ = 0.5;
  const double invM = PORO / KF;                       // 1/Q̄ (Ks → ∞, α = 1)
  const double Eoed = E * (1.0 - NU) / ((1.0 + NU) * (1.0 - 2.0 * NU));
  const double corner[4][2] = {{0,0},{1,0},{1,1},{0,1}};
  const double qfr[4] = {0.05, 0.1, 0.2, 0.25};
  const double integ[2][2] = {{0.6, 0.3025}, {0.6, 0.6}};
  const int NUF = 4 * NZ, NPF = 4 * NZ, NA = NUF + NPF;   // free z (levels 1..8), free p (levels 0..7)
  auto zIdx = [](int k, int c) { return (k >= 1) ? (k - 1) * 4 + c : -1; };
  auto pIdx = [&](int k, int c) { return (k <= NZ - 1) ? NUF + k * 4 + c : -1; };

  printf("G issue #1186 model: oedometric LadrunoUP -geom corot column, undrained state, rho(I - A_T^-1 A_J)\n");
  printf("TABLE1186 q/E | integrator | v2 | lever (v2 + Gamma^T W Gamma, the UP default) | consistent K_uu only | consistent couplings only | fully consistent\n");
  double rhoShipped02Matched = 0.0, rhoFull02Matched = 1e300;
  double rhoNewMatchedMax = 0.0, rhoNewAllMax = 0.0, rhoNew02Matched = 1e300;   // WP-276
  for (int iq = 0; iq < 4; iq++) {
    const double q = qfr[iq] * E;
    const double epsz = q / (Eoed + 1.0 / invM);
    const double p0 = epsz / invM;
    for (int ig = 0; ig < 2; ig++) {
      const double gam = integ[ig][0], bet = integ[ig][1];
      const double c2 = gam / (bet * DT), c3 = 1.0 / (bet * DT * DT);
      // A[variant]: 0 = Kuu v2 + Q v2 (+c2 rows), 1 = Kuu ex + Q v2, 2 = Kuu v2 + Q ex, 3 = all exact
      static double A[6][64*64];
      for (int v = 0; v < 6; v++) for (int i = 0; i < NA*NA; i++) A[v][i] = 0.0;
      for (int e = 0; e < NZ; e++) {
        double X[24], u[24], pe[8];
        int lev[8], cor[8];
        for (int a = 0; a < 8; a++) {
          lev[a] = e + (a >= 4 ? 1 : 0); cor[a] = a % 4;
          X[3*a] = corner[cor[a]][0]; X[3*a+1] = corner[cor[a]][1]; X[3*a+2] = HZ * lev[a];
          u[3*a] = 0.0; u[3*a+1] = 0.0; u[3*a+2] = -epsz * X[3*a+2];
          pe[a] = (lev[a] == NZ) ? 0.0 : p0;
        }
        Shape sh; makeH8(sh, X);
        // N at the same Gauss points as makeH8
        static const double nat[8][3] = {{-1,-1,-1},{1,-1,-1},{1,1,-1},{-1,1,-1},
                                         {-1,-1,1},{1,-1,1},{1,1,1},{-1,1,1}};
        const double gp = 1.0 / std::sqrt(3.0);
        double Np[8][8]; int g = 0;
        for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) for (int k = 0; k < 2; k++, g++) {
          double xi[3] = {(i ? gp : -gp), (j ? gp : -gp), (k ? gp : -gp)};
          for (int a = 0; a < 8; a++)
            Np[g][a] = 0.125 * (1 + nat[a][0]*xi[0]) * (1 + nat[a][1]*xi[1]) * (1 + nat[a][2]*xi[2]);
        }
        double Q[24][8] = {{0}}, S[8][8] = {{0}}, Hm[8][8] = {{0}};
        for (int gg = 0; gg < 8; gg++)
          for (int a = 0; a < 8; a++) {
            for (int b = 0; b < 8; b++) {
              for (int i = 0; i < 3; i++) Q[3*a+i][b] += sh.dNdX[gg][3*a+i] * Np[gg][b] * sh.wdet[gg];
              S[a][b] += Np[gg][a] * Np[gg][b] * invM * sh.wdet[gg];
              double h = 0.0;
              for (int i = 0; i < 3; i++) h += sh.dNdX[gg][3*a+i] * PERM * sh.dNdX[gg][3*b+i];
              Hm[a][b] += h * sh.wdet[gg];
            }
          }
        const double mlump = RHO * 1.0 * HZ / 8.0;
        // corot frame + core
        Mat m; m.E = E; m.nu = NU;
        double x[24], R[9], xr[LC::MAXN][3], Xr[LC::MAXN][3], G[3][LC::MAXDOF];
        for (int i = 0; i < 24; i++) x[i] = X[i] + u[i];
        LC::corotFrame<double>(8, X, x, R, xr, Xr, G);
        double ud[24], fp[24], kd[576], fc[24];
        LC::corotLocalize<double>(8, R, xr, Xr, ud);
        coreForce(sh, m, ud, fp);
        coreTangent(sh, m, ud, kd);
        for (int r = 0; r < 24; r++) { double s = 0.0; for (int b = 0; b < 8; b++) s += Q[r][b] * pe[b]; fc[r] = fp[r] - s; }
        pre::Corot old; old.update(8, X, x);
        double Kv2[576], Kex[576], Kvl[576], Wl[576];
        old.globalizeStiff(kd, fc, Kv2);
        LC::corotRotationalLever(8, R, xr, G, fc, Wl);   // WP-276: the production helper
        for (int i = 0; i < 576; i++) Kvl[i] = Kv2[i] + Wl[i];
        LC::corotConsistentTangent<24>(8, xr, Xr, kd, fc, Kex);
        double Qv2[24][8], Qex[24][8];
        for (int b = 0; b < 8; b++) {
          double col[24], gcol[24];
          for (int r = 0; r < 24; r++) col[r] = Q[r][b];
          LC::corotForce<double>(8, R, xr, G, col, gcol);
          for (int a = 0; a < 8; a++)
            for (int i = 0; i < 3; i++) {
              double s = 0.0; for (int j = 0; j < 3; j++) s += R[3*i+j] * Q[3*a+j][b];
              Qv2[3*a+i][b] = s; Qex[3*a+i][b] = gcol[3*a+i];
            }
        }
        // assemble (z dofs only: x, y fixed)
        for (int v = 0; v < 6; v++) {
          const bool kex = (v == 1 || v == 3 || v == 4), qex = (v == 2 || v == 3 || v == 4);
          const double* Kuse = kex ? Kex : (v == 5 ? Kvl : Kv2);
          const bool exactRows = (v == 4);           // the exact Jacobian A_J (rate rows 1/dt)
          const double cRate = exactRows ? 1.0 / DT : c2;
          for (int a = 0; a < 8; a++) {
            int ra = zIdx(lev[a], cor[a]);
            int pa = pIdx(lev[a], cor[a]);
            for (int b = 0; b < 8; b++) {
              int cb = zIdx(lev[b], cor[b]);
              int qb = pIdx(lev[b], cor[b]);
              if (ra >= 0 && cb >= 0)
                A[v][ra*NA + cb] += Kuse[(3*a+2)*24 + 3*b+2];
              if (ra >= 0 && qb >= 0)
                A[v][ra*NA + qb] += -(qex ? Qex : Qv2)[3*a+2][b];
              if (pa >= 0 && cb >= 0)
                A[v][pa*NA + cb] += cRate * (qex ? Qex : Qv2)[3*b+2][a];
              if (pa >= 0 && qb >= 0)
                A[v][pa*NA + qb] += cRate * S[a][b] + Hm[a][b];
            }
            if (ra >= 0) A[v][ra*NA + ra] += c3 * mlump;
          }
        }
      }
      double rho[6] = {0, 0, 0, 0, 0, 0};
      for (int v = 0; v < 6; v++) if (v != 4) rho[v] = newtonRho(NA, A[v], A[4]);
      printf("TABLE1186 %.2f | Newmark(%.2f,%.4f) | %.3f | %.3f | %.3f | %.3f | %.2e\n", qfr[iq], gam, bet,
             rho[0], rho[5], rho[1], rho[2], rho[3]);
      if (iq == 2 && ig == 1) { rhoShipped02Matched = rho[0]; rhoFull02Matched = rho[3]; rhoNew02Matched = rho[5]; }
      rhoNewAllMax = std::fmax(rhoNewAllMax, rho[5]);
      if (ig == 1) rhoNewMatchedMax = std::fmax(rhoNewMatchedMax, rho[5]);
    }
  }
  gate(rhoFull02Matched < 1e-6, "G [#1186 model] the fully consistent tangent with matched c2 is the exact Jacobian: rho %.2e",
       rhoFull02Matched);
  printf("G [#1186 model] q/E = 0.2, Newmark(0.6, 0.6): v2 error map rho = %.3f (> 1 = a growing mode)\n",
         rhoShipped02Matched);
  gate(rhoShipped02Matched > 1.0, "G [#1186 model] break-the-gate: v2 at q/E = 0.2, Newmark(0.6, 0.6) expands: rho %.3f > 1",
       rhoShipped02Matched);
  gate(rhoNewMatchedMax <= 1e-2, "H [#1186 model] lever (v2 + corotRotationalLever, the UP default), matched c2, every q/E: "
       "rho <= %.2e (q/E = 0.2: %.2e)", rhoNewMatchedMax, rhoNew02Matched);
  gate(rhoNewAllMax < 1.0, "H [#1186 model] lever has no expanding mode under either integrator: max rho %.3f < 1 "
       "(the model's Newmark(0.6, 0.3025) rows keep the pre-WP-275 #1180 c2 mismatch)", rhoNewAllMax);
}

// =========================================================================== //
int main()
{
  printf("WP-269 D-COROT: SolidTransformationCorot consistent tangent by Dual<3n>\n");

  // ---------------- A. bit-identity ----------------
  {
    Shape h8, t10;
    double TX[30]; tet10X(TX);
    makeH8(h8, H8X); makeTet10(t10, TX);
    const double rots[6][3] = {{0.35,0.25,0.0},{1.2,-0.8,0.5},{2.5,0.4,-0.3},
                               {179.0*PI/180.0,0.0,0.0},{PI,0.0,0.0},{1.5*PI,0.2,0.1}};
    const double epss[4] = {0.0, 1e-4, 0.03, 0.25};
    int legs = 0, bad = 0;
    for (int s = 0; s < 2; s++) {
      const Shape& sh = s ? t10 : h8;
      const int n = sh.n, nd = 3*n;
      for (int r = 0; r < 6; r++)
        for (int e = 0; e < 4; e++) {
          double Q[9], u[30], x[30];
          rotXYZ(rots[r][0], rots[r][1], rots[r][2], Q);
          affineDisp(sh, Q, epss[e], BASE, e ? 1.0 : 0.0, u);
          for (int i = 0; i < nd; i++) x[i] = sh.X[i] + u[i];
          pre::Corot old; int rcOld = old.update(n, sh.X, x);
          double R[9], xr[LC::MAXN][3], Xr[LC::MAXN][3], G[3][LC::MAXDOF];
          int rcNew = LC::corotFrame<double>(n, sh.X, x, R, xr, Xr, G);
          bool ok = (rcOld == 0) == (rcNew == 0);
          ok = ok && sameArr(old.Rmat, R, 9) && sameArr(&old.xrel[0][0], &xr[0][0], 3*n)
                  && sameArr(&old.Xrel[0][0], &Xr[0][0], 3*n);
          for (int i = 0; i < 3; i++) ok = ok && sameArr(old.Gamma[i], G[i], LC::MAXDOF);
          double udO[30], udN[30], fd[30], fO[30], fN[30];
          old.localizeDisp(udO);
          LC::corotLocalize<double>(n, R, xr, Xr, udN);
          ok = ok && sameArr(udO, udN, nd);
          Mat mm; mm.plastic = (e == 2);
          coreForce(sh, mm, udN, fd);
          old.globalizeForce(fd, fO);
          LC::corotForce<double>(n, R, xr, G, fd, fN);
          ok = ok && sameArr(fO, fN, nd);
          // the aliasing form globalizeForce(f, f) of the class
          double fA[30]; std::memcpy(fA, fd, sizeof(double)*nd);
          LC::corotForce<double>(n, R, xr, G, fA, fA);
          ok = ok && sameArr(fO, fA, nd);
          legs++; if (!ok) bad++;
          if (!ok) printf("      A mismatch: %s rot %d eps %g\n", s ? "Tet10" : "H8", r, epss[e]);
        }
    }
    gate(bad == 0, "A double path bit-identical to the pre-WP-269 code (R, x0, X0, Gamma, u_d, f, aliased f): %d/%d states, H8 + Tet10, rotations to 270 deg, strains to 25%%",
         legs - bad, legs);
    // the collapsed-cloud branch: same safe state
    {
      double x[24]; for (int i = 0; i < 24; i++) x[i] = H8X[i];
      for (int a = 0; a < 8; a++) x[3*a+2] = 0.0;          // flattened: det(H) = 0
      pre::Corot old; int rcO = old.update(8, H8X, x);
      double R[9], xr[LC::MAXN][3], Xr[LC::MAXN][3], G[3][LC::MAXDOF];
      int rcN = LC::corotFrame<double>(8, H8X, x, R, xr, Xr, G);
      bool ok = (rcO != 0) && (rcN == -1) && sameArr(old.Rmat, R, 9);
      for (int i = 0; i < 3; i++) ok = ok && sameArr(old.Gamma[i], G[i], LC::MAXDOF);
      gate(ok, "A collapsed cloud: both reject, same safe state R = I, Gamma = 0 (rc old %d new %d)", rcO, rcN);
    }
  }

  // ---------------- B. polar derivative ----------------
  {
    typedef Dual<9> D9;
    const double Hs[3][9] = {{1.3,0.2,-0.1, 0.1,0.8,0.3, -0.2,0.1,1.1},
                             {-0.9,0.3,0.2, -0.2,-1.1,0.1, 0.1,0.2,1.2},     // rotated past 90 deg
                             {0.02,1.0,0.1, -1.0,0.05,0.0, 0.0,0.1,0.9}};    // ~90 deg about z
    double worst = 0.0;
    for (int c = 0; c < 3; c++) {
      if (pre::det3(Hs[c]) <= 0.0) continue;
      D9 H[9], R[9];
      for (int i = 0; i < 9; i++) H[i] = D9::variable(Hs[c][i], i);
      int rc = LC::polarRotation(H, R);
      double Rv[9]; LC::polarRotation(Hs[c], Rv);
      bool valOk = (rc == 0);
      for (int i = 0; i < 9; i++) valOk = valOk && (R[i].v == Rv[i]);
      gate(valOk, "B [H%d] polar<Dual<9>> value part == double Higham polar bit for bit", c);
      for (int k = 0; k < 9; k++) {
        double best = 1e300;
        for (double h : {1e-4, 1e-5, 1e-6, 1e-7}) {
          double Hp[9], Hm[9], Rp[9], Rm[9];
          std::memcpy(Hp, Hs[c], sizeof Hp); std::memcpy(Hm, Hs[c], sizeof Hm);
          Hp[k] += h; Hm[k] -= h;
          LC::polarRotation(Hp, Rp); LC::polarRotation(Hm, Rm);
          double e = 0.0;
          for (int i = 0; i < 9; i++) e = std::fmax(e, std::fabs((Rp[i]-Rm[i])/(2*h) - R[i].d[k]));
          best = std::fmin(best, e);
        }
        worst = std::fmax(worst, best);
      }
    }
    gate(worst < 1e-8, "B polar<Dual<9>> closed-form dR == central FD of the Higham polar (plateau): %.2e", worst);
  }

  // ---------------- C, D, E per state ----------------
  const State states[] = {
    {"h8_rot_large",   0, {1.2, -0.8, 0.5},   0.03, false, 1.0},
    {"h8_near_pi",     0, {179.0*PI/180.0, 0.0, 0.0}, 0.02, false, 1.0},
    {"h8_strain_large",0, {0.4, 0.3, 0.0},    0.20, false, 1.0},
    {"h8_plastic",     0, {0.9, 0.5, -0.2},   0.05, true,  1.0},
    {"h8_plastic_large",0,{2.0, -0.4, 0.6},   0.15, true,  1.0},
    {"h8_small",       0, {0.3, -0.2, 0.0},   1e-4, false, 0.01},
    {"tet10_rot_large",1, {1.2, -0.8, 0.5},   0.03, false, 1.0},
    {"tet10_strain_large",1,{0.4,0.3,0.0},    0.20, false, 1.0},
    {"tet10_plastic",  1, {0.9, 0.5, -0.2},   0.05, true,  1.0},
  };
  const int NS = sizeof(states) / sizeof(states[0]);
  const double ORACLE_TOL = 1e-7;
  double tab[NS][6];
  double tabH[NS][4];   // WP-276: v2 gap, lever gap, polar Hessian, material-frame pair
  const double MUTANT_TOL = 10.0 * ORACLE_TOL;

  for (int s = 0; s < NS; s++) {
    const State& st = states[s];
    Shape sh;
    double TX[30]; tet10X(TX);
    bool okShape = st.tet ? makeTet10(sh, TX) : makeH8(sh, H8X);
    if (!okShape) { gate(false, "C [%s] reference shape invalid", st.name); continue; }
    const int n = sh.n, nd = 3*n;
    Mat m; m.plastic = st.plastic;
    double Q[9], u[30];
    rotXYZ(st.rot[0], st.rot[1], st.rot[2], Q);
    affineDisp(sh, Q, st.eps, BASE, st.wiggle, u);

    // double force + the production caches (what globalizeStiff is handed)
    double f[30], fd[30], kd[900], xr[LC::MAXN][3], Xr[LC::MAXN][3];
    if (!elemForce(sh, m, u, f, fd, kd, xr, Xr)) { gate(false, "C [%s] frame failed", st.name); continue; }

    // the oracle
    double J[900], fval[30];
    bool okJ = st.tet ? elemJacobian<30>(sh, m, u, J, fval) : elemJacobian<24>(sh, m, u, J, fval);
    gate(okJ && sameArr(fval, f, nd), "C [%s] Dual<%d> force value part == double force bit for bit", st.name, nd);

    double hBest = 0.0; int plat = 0;
    double eFD = fdError(sh, m, u, J, &hBest, &plat);
    gate(eFD <= ORACLE_TOL && plat >= 2,
         "C [%s] Dual<%d> Jacobian == central FD (plateau): %.2e  (worst-column step %.0e, plateau >= %d steps)",
         st.name, nd, eFD, hBest, plat);

    const double sc = maxAbs(J, nd*nd);

    // production entry
    double Kc[900];
    int rc = st.tet ? LC::corotConsistentTangent<30>(n, xr, Xr, kd, fd, Kc)
                    : LC::corotConsistentTangent<24>(n, xr, Xr, kd, fd, Kc);
    double eProd = maxDiff(Kc, J, nd*nd) / sc;
    gate(rc == 0 && eProd <= 1e-12, "C [%s] production corotConsistentTangent<%d> == oracle: %.2e",
         st.name, st.tet ? 30 : 24, eProd);
    // the Dual<30> instantiation on an H8 (the class picks 24; 30 must agree)
    if (!st.tet) {
      double K30[900];
      int rc30 = LC::corotConsistentTangent<30>(n, xr, Xr, kd, fd, K30);
      gate(rc30 == 0 && maxDiff(K30, Kc, nd*nd) == 0.0, "C [%s] Dual<30> on an H8 == Dual<24> exactly", st.name);
    }

    if (!st.plastic) {
      double asym = 0.0;
      for (int i = 0; i < nd; i++)
        for (int j = 0; j < nd; j++) asym = std::fmax(asym, std::fabs(J[i*nd+j] - J[j*nd+i]));
      gate(asym / sc <= 1e-12, "C [%s] elastic exact tangent symmetric (exact energy gradient): %.2e", st.name, asym / sc);
    }

    // ---- D: deferred-term table ----
    pre::Corot old;
    { double x[30]; for (int i = 0; i < nd; i++) x[i] = sh.X[i] + u[i]; old.update(n, sh.X, x); }
    double Kv2[900];
    old.globalizeStiff(kd, fd, Kv2);
    // sequential freezing: J1 = no polar Hessian, J2 = also no material-frame
    // coupling, J3 = also no force-variation lever. J − Kv2 = (J−J1) + (J1−J2)
    // + (J2−J3) + (J3−Kv2) exactly; J3 − Kv2 is the off-equilibrium lever arm
    // (−Γᵀ ∂m/∂x at fixed f_d is G1ᵀ only when the element force balances).
    double J1[900], J2[900], J3[900], Jr[900];
    Freeze f1; f1.gamma = true;
    Freeze f2 = f1; f2.rotInLocalize = true;
    Freeze f3 = f2; f3.fdInLever = true;
    Freeze fr; fr.rotInLocalize = true;             // single-term mutant
    if (st.tet) { elemJacobian<30>(sh, m, u, J1, 0, f1); elemJacobian<30>(sh, m, u, J2, 0, f2);
                  elemJacobian<30>(sh, m, u, J3, 0, f3); elemJacobian<30>(sh, m, u, Jr, 0, fr); }
    else        { elemJacobian<24>(sh, m, u, J1, 0, f1); elemJacobian<24>(sh, m, u, J2, 0, f2);
                  elemJacobian<24>(sh, m, u, J3, 0, f3); elemJacobian<24>(sh, m, u, Jr, 0, fr); }
    double* Jg = J1;
    double hess[900], matf[900], lev[900], rest[900];
    for (int i = 0; i < nd*nd; i++) {
      hess[i] = J[i] - J1[i];
      matf[i] = J1[i] - J2[i];
      lev[i]  = J2[i] - J3[i];
      rest[i] = J3[i] - Kv2[i];
    }
    double strainMeasure = 0.0;
    { double ud[30]; double Rv[9], xrr[LC::MAXN][3], Xrr[LC::MAXN][3], G[3][LC::MAXDOF], x[30];
      for (int i = 0; i < nd; i++) x[i] = sh.X[i] + u[i];
      LC::corotFrame<double>(n, sh.X, x, Rv, xrr, Xrr, G);
      LC::corotLocalize<double>(n, Rv, xrr, Xrr, ud);
      for (int g = 0; g < sh.ngp; g++) { double e[6]; strainAt(sh, g, ud, e);
        for (int k = 0; k < 6; k++) strainMeasure = std::fmax(strainMeasure, std::fabs(e[k])); } }
    {
      double Rv[9], xrr[LC::MAXN][3], Xrr[LC::MAXN][3], G[3][LC::MAXDOF], x[30], W[900];
      for (int i = 0; i < nd; i++) x[i] = sh.X[i] + u[i];
      LC::corotFrame<double>(n, sh.X, x, Rv, xrr, Xrr, G);
      rotLever(n, Rv, xrr, G, fd, W);
      double e = maxDiff(rest, W, nd*nd) / sc;
      gate(e <= 1e-12, "D [%s] the remainder IS the rotational lever Gamma^T W Gamma, "
           "W = sum spin(x0) spin(R f_d): %.2e (size %.2e)", st.name, e, maxAbs(W, nd*nd) / sc);
    }
    tab[s][0] = strainMeasure;
    tab[s][1] = maxDiff(Kv2, J, nd*nd) / sc;
    tab[s][2] = maxAbs(hess, nd*nd) / sc;
    tab[s][3] = maxAbs(matf, nd*nd) / sc;
    tab[s][4] = maxAbs(lev, nd*nd) / sc;
    tab[s][5] = maxAbs(rest, nd*nd) / sc;

    // ---- E: break-the-gate ----
    const bool large = (st.eps >= 0.02);
    if (large) {
      gate(tab[s][1] > 1e3 * ORACLE_TOL, "E [%s] the shipped v2.0 tangent FAILS the oracle: %.2e > %.0e",
           st.name, tab[s][1], 1e3 * ORACLE_TOL);
      gate(maxDiff(Jg, J, nd*nd) / sc > MUTANT_TOL,
           "E [%s] mutant without the polar Hessian FAILS the oracle: %.2e", st.name, maxDiff(Jg, J, nd*nd) / sc);
      gate(maxDiff(Jr, J, nd*nd) / sc > MUTANT_TOL,
           "E [%s] mutant without the material-frame coupling FAILS the oracle: %.2e", st.name, maxDiff(Jr, J, nd*nd) / sc);
    } else {
      gate(tab[s][1] < 50.0 * tab[s][0] + 1e-12, "E [%s] small strain: the v2.0 gap %.2e is O(strain %.1e)",
           st.name, tab[s][1], tab[s][0]);
    }
    // the v2.0 tangent equals the oracle with BOTH deferred terms removed, up to
    // the off-equilibrium remainder: the decomposition is what it claims
    gate(std::isfinite(tab[s][5]), "D [%s] decomposition finite", st.name);

    // ---- H: WP-276, lever = v2 + corotRotationalLever ----
    {
      double Rv[9], xrr[LC::MAXN][3], Xrr[LC::MAXN][3], G[3][LC::MAXDOF], x[30];
      for (int i = 0; i < nd; i++) x[i] = sh.X[i] + u[i];
      LC::corotFrame<double>(n, sh.X, x, Rv, xrr, Xrr, G);
      double L[900], Wspin[900], Knew[900], Kflip[900], pair[900];
      LC::corotRotationalLever(n, Rv, xrr, G, fd, L);
      rotLever(n, Rv, xrr, G, fd, Wspin);
      const double eHelp = maxDiff(L, Wspin, nd*nd) / sc;
      gate(eHelp <= 1e-14, "H [%s] the production corotRotationalLever (closed-form W) == the spin-product "
           "Gamma^T W Gamma: %.2e", st.name, eHelp);
      for (int i = 0; i < nd*nd; i++) {
        Knew[i]  = Kv2[i] + L[i];               // what globalizeStiff now ships (step 2b added last)
        Kflip[i] = Kv2[i] - L[i];               // mutant: the lever's sign flipped
        pair[i]  = matf[i] + lev[i];            // the material-frame coupling + its transpose partner
      }
      // J3 = the oracle without the polar Hessian and without the material-frame pair
      const double eId = maxDiff(Knew, J3, nd*nd) / sc;
      gate(eId <= 1e-12, "H [%s] lever == the oracle minus ONLY the polar Hessian and the material-frame pair: %.2e",
           st.name, eId);
      const double eFlip = maxDiff(Kflip, J3, nd*nd) / sc;
      const double eDrop = maxDiff(Kv2, J3, nd*nd) / sc;
      gate(eFlip > MUTANT_TOL && eFlip > 1e3 * eId,
           "H [%s] break-the-gate: the lever with its sign FLIPPED fails that identity: %.2e", st.name, eFlip);
      gate(eDrop > MUTANT_TOL && eDrop > 1e3 * eId,
           "H [%s] break-the-gate: the lever DROPPED (W = 0, = v2) fails that identity: %.2e", st.name, eDrop);
      tabH[s][0] = tab[s][1];
      tabH[s][1] = maxDiff(Knew, J, nd*nd) / sc;
      tabH[s][2] = tab[s][2];
      tabH[s][3] = maxAbs(pair, nd*nd) / sc;
      // the lever gap is bounded by the two deferred terms (triangle inequality on the
      // identity above). NOT "lever gap < v2 gap" entry-wise: on tet10_rot_large the
      // lever cancels part of the material-frame pair at the worst entry, so the
      // max-norm gap reads 1.51e-2 (lever) vs 1.28e-2 (v2); the expanding #1186 mode
      // is the lever's, and the oracle identity is the exactness claim.
      gate(tabH[s][1] <= tabH[s][2] + tabH[s][3] + 1e-12,
           "H [%s] the lever gap %.2e <= polar Hessian %.2e + material-frame pair %.2e (v2 gap %.2e)",
           st.name, tabH[s][1], tabH[s][2], tabH[s][3], tabH[s][0]);
      // zero core force: the lever vanishes EXACTLY (initial stiffness / damping callers)
      double f0[30] = {0}, L0[900];
      LC::corotRotationalLever(n, Rv, xrr, G, f0, L0);
      gate(maxAbs(L0, nd*nd) == 0.0, "H [%s] zero core force: the lever is exactly zero", st.name);
    }
  }

  printf("TABLE state | max strain | v2.0 gap | polar Hessian | material-frame | force-variation lever | rotational lever GtWG\n");
  for (int s = 0; s < NS; s++)
    printf("TABLE %s | %.3e | %.3e | %.3e | %.3e | %.3e | %.3e\n", states[s].name,
           tab[s][0], tab[s][1], tab[s][2], tab[s][3], tab[s][4], tab[s][5]);
  // the measured v2.0 gap grows with strain (O(strain)): small < large
  gate(tab[5][1] < 1e-2 * tab[2][1], "D the v2.0 gap is O(strain): small-strain %.2e << large-strain %.2e",
       tab[5][1], tab[2][1]);

  // WP-276: the residual gap of lever is the two deferred terms only
  printf("TABLEH state | max strain | v2 gap | lever gap | polar Hessian | material-frame pair\n");
  for (int s = 0; s < NS; s++)
    printf("TABLEH %s | %.3e | %.3e | %.3e | %.3e | %.3e\n", states[s].name,
           tab[s][0], tabH[s][0], tabH[s][1], tabH[s][2], tabH[s][3]);
  gate(tabH[5][1] < 1e-2 * tabH[2][1], "H the lever gap is O(strain): small-strain %.2e << large-strain %.2e",
       tabH[5][1], tabH[2][1]);

  // WP-276: the gaps at the binary tests' states (tests/test_corot_consistent_tangent.py
  // ::test_consistent_tangent_matches_fd, std formulation): the same H8 nodes (_HEX = H8X),
  // the Tet10 nodes of _TET mapped to this file's edge order, u = (F − I) X +
  // 0.013 sin(1.7 tag + 2.3 k + 0.4), F = R(1.2, −0.8, 0.5)·S, S = _STRAIN (elastic) or
  // 1.6 (_STRAIN − I) + I (J2, E 200, nu 0.3, sigY 0.30, H 2.0, one step from virgin).
  {
    const double STRAIN[9] = {1.03, 0.015, -0.010, 0.015, 0.975, 0.012, -0.010, 0.012, 1.020};
    // binary Rx Ry Rz with (thz, thy, thx) = (1.2, -0.8, 0.5)
    double Rb[9];
    { double cz = cos(1.2), sz = sin(1.2), cy = cos(-0.8), sy = sin(-0.8), cx = cos(0.5), sx = sin(0.5);
      double Rz[9] = {cz,-sz,0, sz,cz,0, 0,0,1}, Ry[9] = {cy,0,sy, 0,1,0, -sy,0,cy};
      double Rx[9] = {1,0,0, 0,cx,-sx, 0,sx,cx}, T[9];
      LC::matmul3(Ry, Rz, T); LC::matmul3(Rx, T, Rb); }
    const double TV[4][3] = {{0.00,0.00,0.00},{1.00,0.12,0.05},{0.18,1.00,0.08},{0.07,0.15,1.00}};
    // this file's Tet10 edge order {01,12,02,03,13,23} -> the binary's node tag
    const int E[6][2] = {{0,1},{1,2},{0,2},{0,3},{1,3},{2,3}};
    const int edgeTag[6] = {5, 6, 7, 8, 10, 9};
    for (int c = 0; c < 4; c++) {
      const bool tet = (c >= 2), j2 = (c % 2 == 1);
      Shape sh; double X[30]; int tagOf[10];
      if (!tet) { for (int i = 0; i < 24; i++) X[i] = H8X[i]; for (int a = 0; a < 8; a++) tagOf[a] = a + 1; }
      else {
        for (int v = 0; v < 4; v++) { for (int d = 0; d < 3; d++) X[3*v+d] = TV[v][d]; tagOf[v] = v + 1; }
        for (int e = 0; e < 6; e++) {
          for (int d = 0; d < 3; d++) X[3*(4+e)+d] = 0.5 * (TV[E[e][0]][d] + TV[E[e][1]][d]);
          tagOf[4+e] = edgeTag[e];
        }
      }
      bool ok = tet ? makeTet10(sh, X) : makeH8(sh, X);
      if (!ok) { gate(false, "H [binary state %d] shape invalid", c); continue; }
      const int n = sh.n, nd = 3*n;
      double S[9], F[9];
      for (int i = 0; i < 9; i++) S[i] = j2 ? 1.6 * (STRAIN[i] - ((i % 4 == 0) ? 1.0 : 0.0)) + ((i % 4 == 0) ? 1.0 : 0.0)
                                            : STRAIN[i];
      LC::matmul3(Rb, S, F);
      double u[30];
      for (int a = 0; a < n; a++) {
        double y[3]; LC::matvec3(F, &sh.X[3*a], y);
        for (int k = 0; k < 3; k++)
          u[3*a+k] = y[k] - sh.X[3*a+k] + 0.013 * std::sin(1.7 * tagOf[a] + 2.3 * k + 0.4);
      }
      Mat m; m.plastic = j2;
      double f[30], fd[30], kd[900], xr[LC::MAXN][3], Xr[LC::MAXN][3], J[900];
      if (!elemForce(sh, m, u, f, fd, kd, xr, Xr) ||
          !(tet ? elemJacobian<30>(sh, m, u, J, 0) : elemJacobian<24>(sh, m, u, J, 0))) {
        gate(false, "H [binary state %d] frame failed", c); continue;
      }
      pre::Corot old; { double x[30]; for (int i = 0; i < nd; i++) x[i] = sh.X[i] + u[i]; old.update(n, sh.X, x); }
      double Kv2[900], L[900], Knew[900], Rv[9], xrr[LC::MAXN][3], Xrr[LC::MAXN][3], G[3][LC::MAXDOF];
      old.globalizeStiff(kd, fd, Kv2);
      { double x[30]; for (int i = 0; i < nd; i++) x[i] = sh.X[i] + u[i];
        LC::corotFrame<double>(n, sh.X, x, Rv, xrr, Xrr, G); }
      LC::corotRotationalLever(n, Rv, xrr, G, fd, L);
      for (int i = 0; i < nd*nd; i++) Knew[i] = Kv2[i] + L[i];
      const double sc = maxAbs(J, nd*nd);
      const double eL = maxDiff(Kv2, J, nd*nd) / sc, eN = maxDiff(Knew, J, nd*nd) / sc;
      printf("HBIN %s/%s | v2 gap %.3e | lever gap %.3e\n", tet ? "tet10" : "brick",
             j2 ? "j2" : "elastic", eL, eN);
      gate(eL > 1e-3 && eN < eL, "H [binary %s/%s] v2 misses by %.2e > 1e-3 (the binary break-the-gate "
           "holds for v2); lever %.2e is closer", tet ? "tet10" : "brick", j2 ? "j2" : "elastic", eL, eN);
    }
  }

  // ---------------- G. the issue #1186 model ----------------
  issue1186Model();

  // ---------------- F. cost ----------------
  {
    Shape sh; makeH8(sh, H8X);
    Mat m; double Q[9], u[24];
    rotXYZ(1.2, -0.8, 0.5, Q); affineDisp(sh, Q, 0.03, BASE, 1.0, u);
    double f[24], fd[24], kd[576], xr[LC::MAXN][3], Xr[LC::MAXN][3];
    elemForce(sh, m, u, f, fd, kd, xr, Xr);
    pre::Corot old; { double x[24]; for (int i = 0; i < 24; i++) x[i] = sh.X[i] + u[i]; old.update(8, sh.X, x); }
    const int reps = 20000;
    double K[576], sink = 0.0;
    auto t0 = std::chrono::steady_clock::now();
    for (int r = 0; r < reps; r++) { old.globalizeStiff(kd, fd, K); sink += K[r % 576]; }
    auto t1 = std::chrono::steady_clock::now();
    for (int r = 0; r < reps; r++) { LC::corotConsistentTangent<24>(8, xr, Xr, kd, fd, K); sink += K[r % 576]; }
    auto t2 = std::chrono::steady_clock::now();
    double nsV2 = std::chrono::duration<double, std::nano>(t1 - t0).count() / reps;
    double nsC = std::chrono::duration<double, std::nano>(t2 - t1).count() / reps;
    printf("COST H8 globalizeStiff v2.0 %.0f ns, consistent Dual<24> %.0f ns (x%.1f)  [sink %g]\n",
           nsV2, nsC, nsC / nsV2, sink);
    // WP-276: the lever the default now adds on top of v2.0
    double Rv[9], xrr[LC::MAXN][3], Xrr[LC::MAXN][3], G[3][LC::MAXDOF], x[24], L[576];
    for (int i = 0; i < 24; i++) x[i] = sh.X[i] + u[i];
    LC::corotFrame<double>(8, sh.X, x, Rv, xrr, Xrr, G);
    auto t3 = std::chrono::steady_clock::now();
    for (int r = 0; r < reps; r++) { LC::corotRotationalLever(8, Rv, xrr, G, fd, L); sink += L[r % 576]; }
    auto t4 = std::chrono::steady_clock::now();
    double nsL = std::chrono::duration<double, std::nano>(t4 - t3).count() / reps;
    printf("COST H8 WP-276 corotRotationalLever %.0f ns (+%.0f %% of v2.0)  [sink %g]\n", nsL, 100.0 * nsL / nsV2, sink);
  }
  {
    Shape sh; double TX[30]; tet10X(TX); makeTet10(sh, TX);
    Mat m; double Q[9], u[30];
    rotXYZ(1.2, -0.8, 0.5, Q); affineDisp(sh, Q, 0.03, BASE, 1.0, u);
    double f[30], fd[30], kd[900], xr[LC::MAXN][3], Xr[LC::MAXN][3];
    elemForce(sh, m, u, f, fd, kd, xr, Xr);
    pre::Corot old; { double x[30]; for (int i = 0; i < 30; i++) x[i] = sh.X[i] + u[i]; old.update(10, sh.X, x); }
    const int reps = 10000;
    double K[900], sink = 0.0;
    auto t0 = std::chrono::steady_clock::now();
    for (int r = 0; r < reps; r++) { old.globalizeStiff(kd, fd, K); sink += K[r % 900]; }
    auto t1 = std::chrono::steady_clock::now();
    for (int r = 0; r < reps; r++) { LC::corotConsistentTangent<30>(10, xr, Xr, kd, fd, K); sink += K[r % 900]; }
    auto t2 = std::chrono::steady_clock::now();
    double nsV2 = std::chrono::duration<double, std::nano>(t1 - t0).count() / reps;
    double nsC = std::chrono::duration<double, std::nano>(t2 - t1).count() / reps;
    printf("COST Tet10 globalizeStiff v2.0 %.0f ns, consistent Dual<30> %.0f ns (x%.1f)  [sink %g]\n",
           nsV2, nsC, nsC / nsV2, sink);
    double Rv[9], xrr[LC::MAXN][3], Xrr[LC::MAXN][3], G[3][LC::MAXDOF], x[30], L[900];
    for (int i = 0; i < 30; i++) x[i] = sh.X[i] + u[i];
    LC::corotFrame<double>(10, sh.X, x, Rv, xrr, Xrr, G);
    auto t3 = std::chrono::steady_clock::now();
    for (int r = 0; r < reps; r++) { LC::corotRotationalLever(10, Rv, xrr, G, fd, L); sink += L[r % 900]; }
    auto t4 = std::chrono::steady_clock::now();
    double nsL = std::chrono::duration<double, std::nano>(t4 - t3).count() / reps;
    printf("COST Tet10 WP-276 corotRotationalLever %.0f ns (+%.0f %% of v2.0)  [sink %g]\n", nsL, 100.0 * nsL / nsV2, sink);
  }

  printf("[checks] %d gates, %d failed\n", g_checks, g_fail);
  printf("RESULT: %s\n", g_fail ? "FAIL" : "PASS");
  return g_fail ? 1 : 0;
}
