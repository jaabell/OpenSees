/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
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
// Created: 11/2026  (WP-269, D-COROT)
//
// LadrunoCorotKernel — the SolidTransformationCorot frame / force algebra,
// written ONCE as `template <class T>` (WP-269).
//
//   corotFrame<T>      centroids, centred clouds, H = Σ x_a⁰ (X_a⁰)ᵀ,
//                      R = polar(H), the spin map Γ = ∂θ/∂u  (seam 0, update)
//   corotLocalize<T>   u_d,a = Rᵀ x_a⁰ − X_a⁰                (seam 2)
//   corotForce<T>      f_b = R f_d,b − (1/n) Σ R f_d,a − Γ_{:,b}ᵀ m,
//                      m = Σ x_a⁰ × R f_d,a                   (seam 3)
//   corotConsistentTangent<N>   the FULL consistent corot tangent
//                      K = d f_global / d x by Dual<N> through the three above,
//                      with the material entering through the adapter
//                      δf_d = k_d · δu_d (the element's own k_d = kCore).
//
// T = double is the production path: SolidTransformationCorot calls these with
// double arrays and runs the same expressions in the same order as the pre-WP
// member functions (bit-identical; tests/ladruno_corot_dual_check.cpp leg A
// compares against a verbatim copy of the pre-WP code, memcmp).
//
// T = ladruno_dual::Dual<N>: the polar factor is NOT differentiated through the
// Higham iteration. The value comes from the double iteration on value(H) and
// the derivative from the closed form at the converged point (the wave-1
// lesson: an iteration in Dual needs the converged-point treatment):
//     δR = R · spin(ω),   (tr(S) I − S) ω = 2 axial(skew(Rᵀ δH)),  S = sym(Rᵀ H).
// Γ is then an explicit algebraic function of (R, H, X⁰), so pushing the Dual
// through it gives ∂Γ/∂u — the polar Hessian the v2.0 tangent defers.
//
// Every branch compares a value (Dual comparisons read the value part); math
// calls are unqualified so ADL picks the Dual overloads.

#ifndef LadrunoCorotKernel_h
#define LadrunoCorotKernel_h

#include <math.h>
#include <LadrunoDual.h>   // WP-262: forward-mode dual numbers (header-only)

namespace ladruno_corot {

// Caps: SolidTransformationCorot::MAX_NODES = 10 (BezierTet10); 3 dof/node.
const int MAXN   = 10;
const int MAXDOF = 3 * MAXN;

// --------------------------------------------------------------------------- //
//  Row-major 3x3 helpers (M(i,j) = M[3*i+j]) — the pre-WP file-local helpers  //
//  of SolidTransformationCorot.cpp, verbatim, templated on the scalar.        //
// --------------------------------------------------------------------------- //
template <class T> inline void mat3_zero(T A[9]) { for (int i = 0; i < 9; i++) A[i] = 0.0; }
template <class T> inline void mat3_iden(T A[9]) { mat3_zero(A); A[0] = A[4] = A[8] = 1.0; }

template <class T>
inline T det3(const T A[9])
{
  return A[0]*(A[4]*A[8] - A[5]*A[7])
       - A[1]*(A[3]*A[8] - A[5]*A[6])
       + A[2]*(A[3]*A[7] - A[4]*A[6]);
}

// inverse of a general 3x3; returns det (0 ⇒ singular, Ainv untouched).
template <class T>
inline T inv3(const T A[9], T Ainv[9])
{
  T d = det3(A);
  if (d == 0.0) return T(0.0);
  T di = 1.0 / d;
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

// C = A * B
template <class T>
inline void matmul3(const T A[9], const T B[9], T C[9])
{
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      C[3*i+j] = A[3*i]*B[j] + A[3*i+1]*B[3+j] + A[3*i+2]*B[6+j];
}

// C = Aᵀ * B
template <class T>
inline void matTmul3(const T A[9], const T B[9], T C[9])
{
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      C[3*i+j] = A[i]*B[j] + A[3+i]*B[3+j] + A[6+i]*B[6+j];
}

template <class T>
inline void transpose3(const T A[9], T At[9])
{
  At[0]=A[0]; At[1]=A[3]; At[2]=A[6];
  At[3]=A[1]; At[4]=A[4]; At[5]=A[7];
  At[6]=A[2]; At[7]=A[5]; At[8]=A[8];
}

// y = A * x  (3-vector)
template <class T>
inline void matvec3(const T A[9], const T x[3], T y[3])
{
  y[0] = A[0]*x[0] + A[1]*x[1] + A[2]*x[2];
  y[1] = A[3]*x[0] + A[4]*x[1] + A[5]*x[2];
  y[2] = A[6]*x[0] + A[7]*x[1] + A[8]*x[2];
}

// y = Aᵀ * x  (3-vector)
template <class T>
inline void matTvec3(const T A[9], const T x[3], T y[3])
{
  y[0] = A[0]*x[0] + A[3]*x[1] + A[6]*x[2];
  y[1] = A[1]*x[0] + A[4]*x[1] + A[7]*x[2];
  y[2] = A[2]*x[0] + A[5]*x[1] + A[8]*x[2];
}

// axial vector of skew(M) = ½(M − Mᵀ):  v = ½[M21−M12, M02−M20, M10−M01]
template <class T>
inline void axialSkew(const T M[9], T v[3])
{
  v[0] = 0.5 * (M[7] - M[5]);
  v[1] = 0.5 * (M[2] - M[6]);
  v[2] = 0.5 * (M[3] - M[1]);
}

// skew (cross-product) matrix of a vector: spin(p) w = p × w
template <class T>
inline void spin3(const T p[3], T S[9])
{
  S[0] = 0.0;   S[1] = -p[2]; S[2] =  p[1];
  S[3] = p[2];  S[4] = 0.0;   S[5] = -p[0];
  S[6] = -p[1]; S[7] = p[0];  S[8] = 0.0;
}

template <class T>
inline T frob3(const T A[9])
{
  T s = 0.0; for (int i = 0; i < 9; i++) s += A[i]*A[i]; return sqrt(s);
}

// --------------------------------------------------------------------------- //
//  Polar rotation                                                             //
// --------------------------------------------------------------------------- //

// double: R = polar(H) by scaled Higham Newton iteration (pre-WP, verbatim):
//   X_{k+1} = ½ ( γ_k X_k + γ_k⁻¹ X_k^{−ᵀ} ),  γ_k = ( ‖X⁻¹‖_F / ‖X‖_F )^{½}.
// Returns 0 on success; -1 if H is singular / det ≤ 0 (collapsed/inverted).
inline int polarRotation(const double H[9], double R[9])
{
  double X[9]; for (int i = 0; i < 9; i++) X[i] = H[i];
  if (det3(X) <= 0.0) return -1;            // reflection or collapse — reject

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

// Dual<N>: the value is the double iteration on value(H); the derivative is the
// closed-form polar derivative at the converged point (never the iterates):
//   δR = R spin(ω),  ω = (tr(S) I − S)⁻¹ · 2 axial(skew(Rᵀ δH)),  S = sym(Rᵀ H).
// Returns -1 where the double path fails, or where tr(S) I − S is singular
// (the corotFrame guard that follows rejects that state anyway).
template <int N>
inline int polarRotation(const ladruno_dual::Dual<N> H[9], ladruno_dual::Dual<N> R[9])
{
  double Hv[9], Rv[9];
  for (int i = 0; i < 9; i++) Hv[i] = H[i].v;
  if (polarRotation(Hv, Rv) != 0) return -1;

  double S[9]; matTmul3(Rv, Hv, S);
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
  if (inv3(AS, ASinv) == 0.0) return -1;

  for (int i = 0; i < 9; i++) R[i] = ladruno_dual::Dual<N>(Rv[i]);
  for (int k = 0; k < N; k++) {
    double dH[9], M[9], v[3], rhs[3], w[3], W[9], dR[9];
    for (int i = 0; i < 9; i++) dH[i] = H[i].d[k];
    matTmul3(Rv, dH, M);                        // Rᵀ δH
    axialSkew(M, v);
    rhs[0] = 2.0*v[0]; rhs[1] = 2.0*v[1]; rhs[2] = 2.0*v[2];
    matvec3(ASinv, rhs, w);                     // body spin ω
    spin3(w, W);
    matmul3(Rv, W, dR);                         // δR = R spin(ω)
    for (int i = 0; i < 9; i++) R[i].d[k] = dR[i];
  }
  return 0;
}

// --------------------------------------------------------------------------- //
//  WP-273: the spin map Γ in Dual<N>, value bit for bit, lanes reassociated   //
// --------------------------------------------------------------------------- //
// corotFrame's Γ loop computes, per column (b,k),
//   rhs = 2 axial(skew(r_k X_bᵀ)) = X_b × r_k   (r_k = Rᵀ e_k, row k of R),
//   w = A_S⁻¹ rhs,   Γ_{:,bk} = R w.
// In Dual<N> every product there costs 2N lane multiplies. This helper keeps
// the VALUE of every Γ entry by evaluating the double expressions above in
// their exact order on the value parts, and builds the LANES from the
// reassociated form  dΓ = dB · rhs + B · d(rhs),  B = R A_S⁻¹,
// d(rhs) = X_b × d(r_k): about half the lane work (24 multiplies per lane and
// column instead of ~50). Lanes change only by round-off (reassociation);
// tests/ladruno_corot_dual_check.cpp holds them to the FD oracle.
template <int N>
inline void corotSpinMapDual(int nn, const ladruno_dual::Dual<N> Rmat[9],
                             const ladruno_dual::Dual<N> ASinv[9],
                             const double (*Xrel)[3],
                             ladruno_dual::Dual<N> (*Gamma)[MAXDOF])
{
  typedef ladruno_dual::Dual<N> D;
  double Rv[9], Av[9];
  for (int i = 0; i < 9; i++) { Rv[i] = Rmat[i].v; Av[i] = ASinv[i].v; }
  D B[9]; matmul3(Rmat, ASinv, B);                 // lanes of d(R A_S⁻¹); value below
  double Bv[9];
  for (int i = 0; i < 9; i++) Bv[i] = B[i].v;

  for (int b = 0; b < nn; b++) {
    const double *X = Xrel[b];
    for (int k = 0; k < 3; k++) {
      // value: the double path's expressions, verbatim
      double M[9];
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          M[3*i+j] = Rv[3*k+i] * X[j];
      double v[3]; axialSkew(M, v);
      double rhs[3] = {2.0*v[0], 2.0*v[1], 2.0*v[2]};
      double w[3]; matvec3(Av, rhs, w);
      double ws[3]; matvec3(Rv, w, ws);
      // lanes: dΓ_i = Σ_j dB_ij rhs_j + B_ij (X × dr_k)_j
      const D &r0 = Rmat[3*k], &r1 = Rmat[3*k+1], &r2 = Rmat[3*k+2];
      for (int i = 0; i < 3; i++) {
        D &g = Gamma[i][3*b + k];
        g.v = ws[i];
        const D &b0 = B[3*i], &b1 = B[3*i+1], &b2 = B[3*i+2];
        const double B0 = Bv[3*i], B1 = Bv[3*i+1], B2 = Bv[3*i+2];
        for (int l = 0; l < N; l++) {
          const double c0 = X[1]*r2.d[l] - X[2]*r1.d[l];
          const double c1 = X[2]*r0.d[l] - X[0]*r2.d[l];
          const double c2 = X[0]*r1.d[l] - X[1]*r0.d[l];
          g.d[l] = (b0.d[l]*rhs[0] + b1.d[l]*rhs[1] + b2.d[l]*rhs[2])
                 + (B0*c0 + B1*c1 + B2*c2);
        }
      }
    }
  }
}

// --------------------------------------------------------------------------- //
//  seam 0: the corotational frame                                             //
// --------------------------------------------------------------------------- //
// Xref, xcur: nn x 3 row-major reference / current nodal coordinates.
// Out: R (row-major), the centred clouds xrel / Xrel, the spatial spin map Γ.
// Returns 0; -1 when the polar fails (collapsed / inverted cloud, det(H) ≤ 0);
// -2 when tr(S) I − S is singular. On -1 / -2 the outputs are left in the SAFE
// state the pre-WP member left (R = I, Γ = 0; the clouds are set) — the caller
// prints the diagnostic.
template <class T>
inline int corotFrame(int nn, const double *Xref, const T *xcur,
                      T Rmat[9], T (*xrel)[3], double (*Xrel)[3],
                      T (*Gamma)[MAXDOF])
{
  // centroids
  double Xc[3] = {0,0,0};
  T xc[3] = {T(0.0), T(0.0), T(0.0)};
  for (int a = 0; a < nn; a++)
    for (int d = 0; d < 3; d++) {
      Xc[d] += Xref[3*a + d];
      xc[d] += xcur[3*a + d];
    }
  for (int d = 0; d < 3; d++) { Xc[d] /= nn; xc[d] /= nn; }

  // centred coordinates and Procrustes cross-covariance H = Σ x_a⁰ (X_a⁰)ᵀ
  T H[9]; mat3_zero(H);
  for (int a = 0; a < nn; a++) {
    for (int d = 0; d < 3; d++) {
      Xrel[a][d] = Xref[3*a + d] - Xc[d];
      xrel[a][d] = xcur[3*a + d] - xc[d];
    }
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++)
        H[3*i+j] += xrel[a][i] * Xrel[a][j];
  }

  // R = polar(H)
  if (polarRotation(H, Rmat) != 0) {
    mat3_iden(Rmat);
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < MAXDOF; j++) Gamma[i][j] = 0.0;
    return -1;
  }

  // stretch S = sym(Rᵀ H), and A_S = tr(S) I − S, then A_S⁻¹
  T S[9]; matTmul3(Rmat, H, S);
  for (int i = 0; i < 3; i++)
    for (int j = i+1; j < 3; j++) {
      T avg = 0.5*(S[3*i+j] + S[3*j+i]);
      S[3*i+j] = S[3*j+i] = avg;
    }
  T trS = S[0] + S[4] + S[8];
  T AS[9];
  for (int i = 0; i < 9; i++) AS[i] = -S[i];
  AS[0] += trS; AS[4] += trS; AS[8] += trS;
  T ASinv[9];
  if (inv3(AS, ASinv) == 0.0) {
    mat3_iden(Rmat);
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < MAXDOF; j++) Gamma[i][j] = 0.0;
    return -2;
  }

  // Spin map Γ[:,3b+k] = R · A_S⁻¹ · ( 2 · axial( skew( Rᵀ δH ) ) ),
  //   δH = e_k ⊗ X_b⁰  ⇒  (Rᵀ δH)(i,j) = Rᵀ(i,k) X_b⁰(j) = R[3k+i] X_b⁰(j).
  // Columns 0 .. 3nn−1 are all written below; only the tail is zeroed (WP-273:
  // in Dual<N> the full zero pass was 3·MAXDOF·(N+1) stores, the same result).
  for (int i = 0; i < 3; i++)
    for (int j = 3*nn; j < MAXDOF; j++) Gamma[i][j] = 0.0;

  if constexpr (ladruno_dual::is_dual<T>::value) {
    corotSpinMapDual(nn, Rmat, ASinv, Xrel, Gamma);   // WP-273: same values, cheaper lanes
    return 0;
  }

  for (int b = 0; b < nn; b++) {
    for (int k = 0; k < 3; k++) {
      T M[9];
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          M[3*i+j] = Rmat[3*k+i] * Xrel[b][j];   // Rᵀ(i,k) X_b⁰(j)
      T v[3]; axialSkew(M, v);
      T rhs[3] = {2.0*v[0], 2.0*v[1], 2.0*v[2]};
      T w[3]; matvec3(ASinv, rhs, w);        // BODY spin ω = A_S⁻¹(2 axial(skew))
      // the SPATIAL spin used by the force/stiffness seams (δR = spin(δθ) R ⇒
      // δθ = R ω). Without this R· the geometric terms are in the wrong frame.
      T ws[3]; matvec3(Rmat, w, ws);
      for (int i = 0; i < 3; i++)
        Gamma[i][3*b + k] = ws[i];
    }
  }
  return 0;
}

// --------------------------------------------------------------------------- //
//  seam 2: deformational displacement u_d,a = Rᵀ x_a⁰ − X_a⁰  (ud: 3·nn)      //
// --------------------------------------------------------------------------- //
template <class T>
inline void corotLocalize(int nn, const T Rmat[9], const T (*xrel)[3],
                          const double (*Xrel)[3], T *ud)
{
  for (int a = 0; a < nn; a++) {
    T u[3]; matTvec3(Rmat, xrel[a], u);           // Rᵀ x_a⁰
    for (int d = 0; d < 3; d++)
      ud[3*a + d] = u[d] - Xrel[a][d];
  }
}

// --------------------------------------------------------------------------- //
//  seam 3: internal force to global (exact gradient of the corotated energy)  //
//    f_global,b = R f_d,b − (1/n) Σ_a R f_d,a − Γ_{:,b}ᵀ m ,                  //
//    m = Σ_a x_a⁰ × (R f_d,a).        fd, fg: 3·n; fg MAY alias fd.          //
// --------------------------------------------------------------------------- //
template <class T>
inline void corotForce(int n, const T Rmat[9], const T (*xrel)[3],
                       const T (*Gamma)[MAXDOF], const T *fd, T *fg)
{
  T Rf[MAXN][3];
  T m[3] = {T(0.0), T(0.0), T(0.0)};
  T fSum[3] = {T(0.0), T(0.0), T(0.0)};
  for (int a = 0; a < n; a++) {
    T f[3] = { fd[3*a], fd[3*a+1], fd[3*a+2] };
    matvec3(Rmat, f, Rf[a]);                        // R f_d,a
    for (int d = 0; d < 3; d++) fSum[d] += Rf[a][d];
    // m += x_a⁰ × (R f_d,a)
    m[0] += xrel[a][1]*Rf[a][2] - xrel[a][2]*Rf[a][1];
    m[1] += xrel[a][2]*Rf[a][0] - xrel[a][0]*Rf[a][2];
    m[2] += xrel[a][0]*Rf[a][1] - xrel[a][1]*Rf[a][0];
  }

  const double invn = 1.0 / n;
  for (int b = 0; b < n; b++)
    for (int d = 0; d < 3; d++) {
      T gtm = Gamma[0][3*b+d]*m[0] + Gamma[1][3*b+d]*m[1]
            + Gamma[2][3*b+d]*m[2];
      fg[3*b + d] = Rf[b][d] - invn*fSum[d] - gtm;
    }
}

// --------------------------------------------------------------------------- //
//  The full consistent corot tangent by Dual<N> (N ≥ 3n)                      //
// --------------------------------------------------------------------------- //
// K = d f_global / d x  with  f_global = corotForce(x, f_d(u_d(x))), where the
// material enters through the ADAPTER  f_d(x) ≈ fCore + kCore · δu_d  — the
// element's own core force and core tangent at the current u_d (exact to first
// order: kCore = ∂f_d/∂u_d is what the formulation assembled). So K holds every
// term the v2.0 tangent has (R̄ k_d R̄ᵀ, G1 + G1ᵀ) AND every one it defers: the
// polar Hessian −(∂Γ/∂u)ᵀ m, the material-frame coupling through
// u_d = Rᵀ x⁰ − X⁰ (∂R/∂u) with its transpose partner through m, the
// rotational lever Γᵀ W Γ (W = Σ spin(x⁰) spin(R f_d), O(stress)) and the
// centroid pieces.
//   xrel, Xrel: the centred clouds the double frame cached (translation
//               invariance ⇒ seeding the centred current cloud = seeding x);
//   kCore:      ndof x ndof row-major;   fCore: ndof;   K: ndof x ndof out.
// Returns 0, or -1 if the frame fails (the caller keeps the v2.0 tangent).
template <int N>
inline int corotConsistentTangent(int n, const double (*xrel)[3],
                                  const double (*Xrel)[3],
                                  const double *kCore, const double *fCore,
                                  double *K)
{
  typedef ladruno_dual::Dual<N> D;
  const int ndof = 3 * n;
  if (n < 1 || n > MAXN || ndof > N) return -1;

  double Xref[MAXDOF];
  D xcur[MAXDOF];
  for (int a = 0; a < n; a++)
    for (int d = 0; d < 3; d++) {
      Xref[3*a + d] = Xrel[a][d];
      xcur[3*a + d] = D::variable(xrel[a][d], 3*a + d);
    }

  D R[9], xr[MAXN][3], G[3][MAXDOF];
  double Xr[MAXN][3];
  if (corotFrame<D>(n, Xref, xcur, R, xr, Xr, G) != 0) return -1;

  D ud[MAXDOF];
  corotLocalize<D>(n, R, xr, Xr, ud);

  // adapter: f_d = fCore + kCore · δu_d  (value: fCore; derivative: kCore·∂u_d)
  // WP-273: c outermost per row, lanes innermost (vectorizes); each lane still
  // sums c = 0 .. ndof−1 in order from 0.0, so the lanes are bit-identical.
  D fd[MAXDOF];
  for (int r = 0; r < ndof; r++) {
    D &f = fd[r];
    f.v = fCore[r];
    for (int j = 0; j < N; j++) f.d[j] = 0.0;
    const double *kr = kCore + r*ndof;
    for (int c = 0; c < ndof; c++) {
      const double kc = kr[c];
      const double *uc = ud[c].d;
      for (int j = 0; j < N; j++) f.d[j] += kc * uc[j];
    }
  }

  D fg[MAXDOF];
  corotForce<D>(n, R, xr, G, fd, fg);
  for (int r = 0; r < ndof; r++)
    for (int j = 0; j < ndof; j++)
      K[r*ndof + j] = fg[r].d[j];
  return 0;
}

}  // namespace ladruno_corot

#endif
