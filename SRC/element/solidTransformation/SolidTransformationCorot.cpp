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
// Created: 06/2026
//
// SolidTransformationCorot — corotational geometry method (v2). See the header
// for the full theory and the v2.0 tangent scope.

#include <SolidTransformationCorot.h>
#include <Matrix.h>
#include <Vector.h>
#include <math.h>
#include <OPS_Globals.h>   // opserr
#include <LadrunoCorotKernel.h>   // Ladruno (WP-269): templated frame/force algebra
#include <LadrunoCorotLever.h>    // Ladruno (WP-276): the rotational lever Γᵀ W Γ

// =========================================================================== //
//  The frame / force algebra lives in LadrunoCorotKernel.h (WP-269), written
//  once as template <class T>: this file calls it with T = double (the same
//  expressions in the same order as the pre-WP file-local helpers — bit-
//  identical, tests/ladruno_corot_dual_check.cpp leg A) and, for the opt-in
//  consistent tangent, with T = Dual<3n>.  // Ladruno (WP-269)
// =========================================================================== //
using ladruno_corot::mat3_iden;
using ladruno_corot::matmul3;
using ladruno_corot::transpose3;
using ladruno_corot::matvec3;
using ladruno_corot::spin3;

// =========================================================================== //

SolidTransformationCorot::SolidTransformationCorot(bool consistentTangent,
                                                   bool leverTangent)
  : SolidTransformation(), numNodes(0),
    consistent_(consistentTangent), lever_(leverTangent),   // Ladruno (WP-269, WP-276)
    frameValid_(false)
{
  mat3_iden(Rmat);
  for (int a = 0; a < MAX_NODES; a++)
    for (int d = 0; d < 3; d++) { xrel[a][d] = 0.0; Xrel[a][d] = 0.0; }
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < MAX_DOF; j++) Gamma[i][j] = 0.0;
}

SolidTransformationCorot::~SolidTransformationCorot()
{
}

SolidTransformation *
SolidTransformationCorot::getCopy() const
{
  return new SolidTransformationCorot(consistent_, lever_);   // Ladruno (WP-269, WP-276): keep the tangent option
}

// --------------------------------------------------------------------------- //
// (seam 0) refresh the corotational frame: extract R = polar(H), the centred
// coordinates, and the spin map Γ = ∂θ/∂u. Everything the const seam methods
// need is computed and cached here, once per residual/tangent evaluation.
// The algebra is ladruno_corot::corotFrame<double> (LadrunoCorotKernel.h,
// WP-269) — the pre-WP body of this method, templated.
// --------------------------------------------------------------------------- //
int
SolidTransformationCorot::update(int nn, const Matrix &refCrds,
                                 const Matrix &curCrds)
{
  if (nn < 1 || nn > MAX_NODES) {
    opserr << "SolidTransformationCorot::update - numNodes " << nn
           << " out of range [1, " << (int)MAX_NODES << "]\n";
    return -1;
  }
  numNodes = nn;
  static_assert((int)MAX_DOF == ladruno_corot::MAXDOF &&
                (int)MAX_NODES == ladruno_corot::MAXN,
                "LadrunoCorotKernel caps must match SolidTransformationCorot");

  double Xref[MAX_DOF], xcur[MAX_DOF];
  for (int a = 0; a < nn; a++)
    for (int d = 0; d < 3; d++) {
      Xref[3*a + d] = refCrds(a, d);
      xcur[3*a + d] = curCrds(a, d);
    }

  const int rc = ladruno_corot::corotFrame<double>(nn, Xref, xcur, Rmat, xrel,
                                                   Xrel, Gamma);
  frameValid_ = (rc == 0);
  if (rc == -1) {
    opserr << "SolidTransformationCorot::update - polar decomposition failed "
              "(collapsed / inverted element: det(H) <= 0)\n";
    // the kernel left a SAFE state (R = I, Γ = 0) so a consumer that ignores
    // this return value (e.g. computeLocalDisp) degrades to an identity-
    // rotation response rather than running on stale/garbage R, Γ.  // Ladruno (review M2)
    return -1;
  }
  if (rc != 0) {
    opserr << "SolidTransformationCorot::update - (tr(S) I - S) singular\n";
    // degraded to a MATCHED identity gradient/Hessian pair (R=I, Γ=0): with
    // Γ=0 the force loses its −Γᵀm term, so to keep f and K a consistent pair
    // R is dropped too (mirrors the polar-failure branch). Practically
    // unreachable once det(H)>0 passed, but keeps Newton from chasing a
    // non-gradient force.  // Ladruno (sweep #13)
    return -1;
  }
  return 0;
}

// --------------------------------------------------------------------------- //
// (seam 2) deformational displacement u_d,a = Rᵀ(x_a − x_c) − (X_a − X_c).
// uGlobal is unused (the centred coordinates were cached in update()).
// --------------------------------------------------------------------------- //
int
SolidTransformationCorot::localizeDisp(const Vector & /*uGlobal*/,
                                       Vector &uCore) const
{
  double ud[MAX_DOF];
  ladruno_corot::corotLocalize<double>(numNodes, Rmat, xrel, Xrel, ud);
  for (int r = 0; r < 3 * numNodes; r++)
    uCore(r) = ud[r];
  return 0;
}

// --------------------------------------------------------------------------- //
// (seam 3) internal force to global (exact gradient of the corotated energy):
//   f_global,b = R f_d,b − (1/n) R Σ_a f_d,a − Γ_{:,b}ᵀ m ,
//   m = Σ_a (x_a − x_c) × (R f_d,a).
// The −(1/n)RΣf_d centroid back-reaction is the gradient of u_d's centroid
// dependence; it vanishes for the pure internal force (Σ B ᵀσ = 0, self-
// equilibrated). fCore MUST be the internal force only: a fixed-direction external
// dead load (gravity/self-weight) is a global-frame quantity that must NOT be
// rotated by R, so the element keeps it OUT of fCore and adds it back after this
// call (LadrunoBrick "// Ladruno (COROT-1)"). The centroid term is retained for
// correctness (it is exactly zero for the self-equilibrated internal force).
// fGlobal MAY alias fCore — the core force is read into a local buffer first.
// The algebra is ladruno_corot::corotForce<double> (WP-269).
// --------------------------------------------------------------------------- //
int
SolidTransformationCorot::globalizeForce(const Vector &fCore,
                                         Vector &fGlobal) const
{
  const int n = numNodes;
  if (n == 0) {                       // queried before first update(): identity
    if (&fGlobal != &fCore) fGlobal = fCore;
    return 0;
  }

  double fd[MAX_DOF], fg[MAX_DOF];
  for (int r = 0; r < 3 * n; r++) fd[r] = fCore(r);
  ladruno_corot::corotForce<double>(n, Rmat, xrel, Gamma, fd, fg);
  for (int r = 0; r < 3 * n; r++) fGlobal(r) = fg[r];
  return 0;
}

// --------------------------------------------------------------------------- //
// (seam 3 + K_geo) stiffness to global. v2:
//   K = R̄ k_d R̄ᵀ  +  G1 + G1ᵀ ,
//   R̄ = blockdiag(R) (rotate every 3x3 block: K(a,b) = R k_d(a,b) Rᵀ),
//   G1[3b+i, c] = − [ spin(R f_d,b) Γ ]_{i,c}  (dominant load/spin term).
//   lever (WP-276) adds Γᵀ W Γ last (W = Σ spin(x⁰) spin(R f_d)); v2 skips
//   it and is the pre-WP-276 tangent bit for bit. NOT symmetrised. The polar
//   Hessian (∂Γ/∂u·m) and the material-frame coupling stay deferred (header;
//   -corotTangent consistent ships them). kGlobal MAY alias kCore.
// --------------------------------------------------------------------------- //
int
SolidTransformationCorot::globalizeStiff(const Matrix &kCore,
                                         const Vector &fCore,
                                         Matrix &kGlobal) const
{
  const int n    = numNodes;
  if (n == 0) {                       // queried before first update(): identity
    if (&kGlobal != &kCore) kGlobal = kCore;
    return 0;
  }
  const int ndof = 3 * n;

  // Ladruno (WP-269): the OPT-IN consistent tangent (-corotTangent consistent).
  // K = d f_global/d x by Dual<3n> through the same frame/force algebra the
  // residual runs (LadrunoCorotKernel.h), the material entering through the
  // adapter δf_d = kCore·δu_d. It adds every term v2.0 defers (below): the
  // polar Hessian, the material-frame coupling and its transpose partner, and
  // the rotational lever Γᵀ W Γ (O(stress)). Engaged only on a valid
  // frame with a non-zero core force: the zero-force calls (initial stiffness,
  // Rayleigh / damping rotation, the EAS fallback) keep the v2.0 rotation, as
  // does a degraded frame (R = I, Γ = 0 — the matched pair the force uses).
  // Otherwise the v2 path below runs (+ the lever under -corotTangent lever,
  // WP-276; the lever is skipped at zero force, so those calls stay pure
  // rotations).
  if (consistent_ && frameValid_) {
    bool loaded = false;
    for (int r = 0; r < ndof && !loaded; r++)
      if (fCore(r) != 0.0) loaded = true;
    if (loaded) {
      double kc[MAX_DOF * MAX_DOF], fc[MAX_DOF], Kc[MAX_DOF * MAX_DOF];
      for (int r = 0; r < ndof; r++) {
        fc[r] = fCore(r);
        for (int c = 0; c < ndof; c++) kc[r * ndof + c] = kCore(r, c);
      }
      const int rc = (ndof <= 24)
        ? ladruno_corot::corotConsistentTangent<24>(n, xrel, Xrel, kc, fc, Kc)
        : ladruno_corot::corotConsistentTangent<MAX_DOF>(n, xrel, Xrel, kc, fc, Kc);
      if (rc == 0) {
        Matrix K(ndof, ndof);
        for (int r = 0; r < ndof; r++)
          for (int c = 0; c < ndof; c++) K(r, c) = Kc[r * ndof + c];
        kGlobal = K;               // unsymmetric in general (no symmetrisation, as v2.0)
        return 0;
      }
      // frame rebuild failed in Dual (unreachable once the double frame passed):
      // fall through to the v2.0 tangent.
    }
  }

  // scratch (aliasing-safe). Stack-local so the seam is reentrant / thread-safe
  // (ndof ≤ 30 — 8-node hex = 24, 10-node tet = 30; allocation is cheap); the
  // ctor zero-initialises.
  Matrix K(ndof, ndof);

  // (1) rotated material stiffness  K(a,b) = R k_d(a,b) Rᵀ , block by block.
  double Rt[9]; transpose3(Rmat, Rt);
  for (int a = 0; a < n; a++)
    for (int b = 0; b < n; b++) {
      double blk[9], tmp[9], out[9];
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          blk[3*i+j] = kCore(3*a+i, 3*b+j);
      matmul3(Rmat, blk, tmp);          // R · blk
      matmul3(tmp, Rt, out);            // (R · blk) · Rᵀ
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          K(3*a+i, 3*b+j) = out[3*i+j];
    }

  // (2) geometric / load-stiffness. The single load term G1[3b+i, c] =
  //     − [spin(R f_d,b) Γ]_{i,c} is NOT symmetric by itself; the consistent
  //     dominant geometric stiffness is its symmetric pair G1 + G1ᵀ (G1ᵀ is the
  //     first part of the lever-arm term −Γᵀ∂m/∂u). Assemble BOTH halves so the
  //     full magnitude survives — assembling only G1 and then averaging would
  //     halve it (review finding C1). The rest of the lever arm, Γᵀ W Γ, is
  //     step (2b). Deferred (header; WP-269 ships them under -corotTangent
  //     consistent, above): the polar-Hessian ∂Γ/∂u·m and the material-frame
  //     coupling R k_d (∂Rᵀ/∂u)x⁰ with its transpose partner, both
  //     O(strain).  // Ladruno (sweep #10, WP-276)
  for (int b = 0; b < n; b++) {
    double fd[3] = { fCore(3*b), fCore(3*b+1), fCore(3*b+2) };
    double Rfb[3]; matvec3(Rmat, fd, Rfb);
    double Sp[9]; spin3(Rfb, Sp);                  // spin(R f_d,b)
    for (int i = 0; i < 3; i++)
      for (int c = 0; c < ndof; c++) {
        double v = Sp[3*i]*Gamma[0][c] + Sp[3*i+1]*Gamma[1][c]
                 + Sp[3*i+2]*Gamma[2][c];
        K(3*b + i, c) += -v;   // G1 into rows
        K(c, 3*b + i) += -v;   // G1ᵀ into columns ⇒ symmetric G1 + G1ᵀ
      }
  }

  // (2b) Ladruno (WP-276, -corotTangent lever; the LadrunoUP default): the
  //      ROTATIONAL LEVER Γᵀ W Γ, W = Σ_a spin(x_a⁰)
  //      spin(R f_d,a), the rest of the lever-arm term −Γᵀ ∂m/∂u that the
  //      v2.0 "G2 = G1ᵀ at equilibrium" note dropped. It scales with the
  //      total stress (W is the element's virial), not the strain; without it
  //      Newton expands on #1186 (spectral radius 1.97 → ≤ 1e-3 in the WP-269
  //      model). Closed form in double (LadrunoCorotLever.h), from the frame
  //      and the core force this call already has; added last, so v2
  //      (which skips it) is the pre-WP v2.0 bit for bit. Not symmetric
  //      (W − Wᵀ = spin(m)).
  //      Skipped for a zero core force (W = 0: the initial-stiffness and
  //      damping-rotation callers keep the pure rotation exactly, quirk
  //      WP-269-globalizestiff-zero-force-is-a-rotation) and on a degraded
  //      frame (Γ = 0 there, so the term is zero anyway).
  if (lever_ && frameValid_) {
    bool loaded = false;
    for (int r = 0; r < ndof && !loaded; r++)
      if (fCore(r) != 0.0) loaded = true;
    if (loaded) {
      double fd[MAX_DOF], L[MAX_DOF * MAX_DOF];
      for (int r = 0; r < ndof; r++) fd[r] = fCore(r);
      ladruno_corot::corotRotationalLever(n, Rmat, xrel, Gamma, fd, L);
      for (int r = 0; r < ndof; r++)
        for (int c = 0; c < ndof; c++)
          K(r, c) += L[r * ndof + c];
    }
  }

  // (3) NO symmetrisation. The core k_d is the full BᵀDB, which is
  //     UNSYMMETRIC for non-associated plasticity (DruckerPrager
  //     rho_bar != rho, ManzariDafalias) — averaging K with Kᵀ here (as
  //     this step did before PR #709's follow-up) discarded the skew part
  //     of R k_d Rᵀ and re-introduced exactly the symmetrized-tangent
  //     defect the elements were cured of: measured on the mixed-yield
  //     non-associated cube, the averaged tangent cost 2-8x the Newton
  //     iterations in the plastic regime (up to 47/step) and drove
  //     corot+bbar into element inversion; without it the fixed elements'
  //     convergence carries over. For a symmetric (elastic/associated)
  //     core, R k_d Rᵀ is symmetric to rounding anyway, and the G1+G1ᵀ
  //     geometric term is symmetric by construction — nothing to clean.
  //     Callers must NOT assume a symmetric corot tangent.  // Ladruno
  kGlobal = K;
  return 0;
}

// --------------------------------------------------------------------------- //
void
SolidTransformationCorot::getCurrentFrame(Matrix &R) const
{
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      R(i, j) = Rmat[3*i + j];
}
