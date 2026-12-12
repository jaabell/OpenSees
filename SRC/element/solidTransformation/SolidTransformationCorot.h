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
// Description: SolidTransformationCorot — the COROTATIONAL geometry method
// (v2). Large rigid-body ROTATION + large displacement, but SMALL material
// strain. It strips the element rigid rotation R so the constitutive core sees
// only small strain in a co-rotating frame, then rotates the core force /
// stiffness back to global and adds the geometric (load-) stiffness implied by
// the configuration-dependence of R. It REUSES the full small-strain material
// library (setTrialStrain) — no finite-strain material is involved.
//
//   getStrainMeasure() == SmallStrain   (like linear; the element runs its
//                                        normal std/bbar/uri/ssp B-matrix path
//                                        on the de-rotated displacement)
//
// THEORY (see Ladruno_implementation/10_solid_corotational_adr.md and the two
// independent derivations folded into it). For a continuum element with
// TRANSLATIONAL DOFs only:
//
//   * Rotation R = polar(H), Procrustes best fit, from the nodal cloud:
//         H = Σ_a (x_a − x_c)(X_a − X_c)ᵀ ,   R = H S⁻¹ ,  S = (HᵀH)^½.
//     Chosen over polar-of-volume-averaged-F because H needs only nodal
//     coordinates — exactly what the seam update() is handed — whereas F̄ would
//     need shape-function gradients the wrapper never receives.
//
//   * Deformational (corotated) displacement, fed to the small-strain core:
//         u_d,a = Rᵀ (x_a − x_c) − (X_a − X_c).
//     Under any rigid body motion x_a = Q X_a + c the polar gives R = Q exactly,
//     so u_d ≡ 0 ⇒ ε = 0 ⇒ σ = 0 ⇒ f = 0. The rigid-rotation / zero-stress gate
//     is therefore an ALGEBRAIC IDENTITY (its only failure mode is a non-exact
//     R — so the polar iteration converges to ~machine precision). No EICR
//     rigid-body projector is needed: centroid-centering removes the 3 rigid
//     translations and the Rᵀ pull-back removes the 3 rigid rotations.
//
//   * Spin map Γ = ∂θ/∂u (3 × 3·numNodes), the SPATIAL rotation sensitivity
//     (δR = spin(Γ δu) R), used for the geometric stiffness. Compute the body
//     spin first, then push to spatial:
//         ω_body = (tr(S) I − S)⁻¹ · 2 · axial( skew( Rᵀ δH ) ),  δH = e_k ⊗ X_b⁰,
//         Γ_{:,col} = R · ω_body.
//     (Verified against the U=I limit AND a Γ-vs-finite-difference gate — the
//     R· push to the spatial frame is essential; omitting it puts the geometric
//     terms in the wrong frame.)
//
//   * Internal force (EXACT gradient of the corotated energy):
//         f_global,b = R f_d,b − (1/n) R Σ_a f_d,a − Γ_{:,b}ᵀ m ,
//         m = Σ_a (x_a−x_c) × (R f_d,a).
//     The −(1/n)RΣf_d centroid back-reaction vanishes for the self-equilibrated
//     internal force (Σ Bᵀσ = 0). Only the INTERNAL force is globalized this way;
//     a fixed-direction external dead load (gravity/self-weight) is a GLOBAL-frame
//     quantity and must NOT be rotated by R — the element keeps it out of fCore and
//     adds it back after globalize (see LadrunoBrick "// Ladruno (COROT-1)").
//
//   * Tangent. Three variants (-corotTangent), same force and frame:
//     - v2 (METHOD_COROT = 1; alias legacy): K = R̄ k_d R̄ᵀ + G1 + G1ᵀ,
//       R̄ = blockdiag(R), G1[3b+i,c] = −[spin(R f_d,b) Γ]_{i,c}. The pre-WP-276
//       tangent, bit for bit. DEFAULT for LadrunoBrick and BezierTet10.
//     - lever (METHOD_COROT_LEVER = 5, WP-276): v2 + the ROTATIONAL LEVER
//       Γᵀ W Γ, W = Σ_a spin(x_a⁰) spin(R f_d,a) = Σ_a R f_d,a ⊗ x_a⁰ −
//       (Σ_a x_a⁰·R f_d,a) I (LadrunoCorotLever.h). G1ᵀ and Γᵀ W Γ together are
//       the lever-arm term −Γᵀ ∂m/∂u at fixed f_d. W is the element's
//       total-stress virial, so the lever scales with the STRESS, not the
//       strain: an undrained u-p element under p ≈ q carries it at ~1e-4 strain
//       (issue #1186; quirk WP-269-corot-v2-drops-rotational-lever). Not
//       symmetric: W − Wᵀ = spin(m), m the force moment. DEFAULT for LadrunoUP
//       (owner decision, WP-276 option B); opt-in on Brick / Tet10, where it
//       changes βK Rayleigh answers (C is built from the tangent there) and can
//       be slower than v2 on Tet10 + J2 (prefer consistent there).
//     - consistent (METHOD_COROT_CONSISTENT = 4, WP-269, opt-in): d f_global/d x
//       by Dual<3n> through the templated frame/force algebra of
//       LadrunoCorotKernel.h — every term.
//     The pieces v2 and lever DEFER (measured against the Dual<3n> oracle,
//     tests/ladruno_corot_dual_check.cpp legs D and H), both O(strain):
//       (a) the polar-Hessian   ∂Γ/∂u · m  (curvature of the rotation map);
//       (b) the material-frame coupling  R k_d (∂Rᵀ/∂u) x⁰  (the k_d-bearing
//           part of ∂f_d/∂u through u_d = Rᵀx⁰ − X⁰), and its transpose
//           partner −Γᵀ(x⁰ × R k_d R̄ᵀ ·) through m.
//     v2 also defers the lever. The pre-WP-269 note here said "the G2 lever-arm
//     term equals G1ᵀ at equilibrium"; it does not, and on #1186 the dropped
//     lever made Newton EXPAND (steady ×1.5 per iteration). Because the RESIDUAL
//     is the exact gradient, Newton converges to the correct equilibrium under
//     any of the three when it converges — only the rate differs.
//     SCOPE OF "EXACT" (consistent): the element STATIC tangent (K_uu, and
//     LadrunoUP's u-p block −G(Q) with its p-row partner G(Q)ᵀ). In a transient
//     LadrunoUP run the effective Newton matrix is exact only when nothing else
//     is inexact:
//       - Newmark γ ≠ β scales the p-row rate block by γ/(βΔt) against the
//         incremental residual's 1/Δt (#1180; fixed in LadrunoUP by WP-275):
//         before WP-275 the flag removed the #1186 expanding mode but Newton
//         stayed linear at 1 − β/γ (26–27 iterations per step either way);
//       - Rayleigh βK: the damping force R̄CR̄ᵀ·v has no frame derivative in any
//         tangent (pre-WP-269), so Newton is linear with Rayleigh on (8 vs 9);
//       - -fluidBody: the seepage drive Rᵀ·b has no ∂R term (no effect seen).
//
// STATELESS. R is a pure function of the current nodal positions (continuum
// nodes carry no rotational DOFs, so there is no committed triad to advance —
// unlike CorotCrdTransf3d). commitState/revert*/serialization therefore need no
// corot-specific state; the base no-ops suffice and the element rebuilds the
// method from its id alone.
//
// KINEMATIC HARDENING UNDER ROTATION (why corot does NOT share the §14.11 LogStrain
// limit). The material is fed the deformational displacement u_d = Rᵀ x_rel − X_rel,
// expressed in the REFERENCE frame, and the strain B·u_d uses reference-config shape
// gradients — so the small-strain material, AND its backstress α, live in a fixed
// reference frame across all commits (the element's R changes, the material's frame
// does not). Unlike the LogStrain path (bᵉ_tr = f_Δ bᵉ_n f_Δᵀ co-rotates s into the
// current frame while α stays fixed ⇒ mismatch), corot never co-rotates the material
// stress, so kinematic hardening stays frame-consistent. Validated by
// tests/test_ladrunoBrick_corot.py::test_corot_kinematic_hardening_objectivity.

#ifndef SolidTransformationCorot_h
#define SolidTransformationCorot_h

#include <SolidTransformation.h>

class SolidTransformationCorot : public SolidTransformation
{
 public:
  // consistentTangent (WP-269, opt-in): globalizeStiff returns the FULL
  // consistent corot tangent (Dual<3n>), not the v2 dominant-term one.
  // leverTangent (WP-276): v2 + the rotational lever Γᵀ W Γ. consistent wins
  // when both are set (the lever flag is then the non-consistent fallback).
  // Default (false, false) = v2, the pre-WP-276 tangent bit for bit.
  explicit SolidTransformationCorot(bool consistentTangent = false,
                                    bool leverTangent = false);
  virtual ~SolidTransformationCorot();

  int getMethodID() const
  { return consistent_ ? METHOD_COROT_CONSISTENT
         : (lever_ ? METHOD_COROT_LEVER : METHOD_COROT); }   // Ladruno (WP-269, WP-276)
  const char *getName() const
  { return consistent_ ? "corot-consistent" : (lever_ ? "corot-lever" : "corot"); }
  bool consistentTangent() const { return consistent_; }
  // Ladruno (WP-274): the runtime switch (`setParameter ... corotTangent`). Only
  // globalizeStiff reads it; the frame and the force do not depend on it.
  void setConsistentTangent(bool on) { consistent_ = on; }
  bool leverTangent() const { return lever_; }   // Ladruno (WP-276)
  // Ladruno (WP-274 x WP-276): the non-consistent mode a runtime `corotTangent 0`
  // returns to. An element built `consistent` sets it to ITS default (LadrunoUP:
  // lever; LadrunoBrick / BezierTet10: v2), since method id 4 does not carry it.
  void setLeverTangent(bool on) { lever_ = on; }
  SolidTransformation *getCopy() const;

  StrainMeasure getStrainMeasure() const { return StrainMeasure::SmallStrain; }

  int update(int numNodes, const Matrix &refCrds, const Matrix &curCrds);

  int localizeDisp(const Vector &uGlobal, Vector &uCore) const;

  int globalizeForce(const Vector &fCore, Vector &fGlobal) const;
  int globalizeStiff(const Matrix &kCore, const Vector &fCore,
                     Matrix &kGlobal) const;

  bool frameTimeVarying() const { return true; }
  void getCurrentFrame(Matrix &R) const;

 private:
  // -- maximum nodes supported. Consumers: LadrunoBrick (8-node hex) and
  //    BezierTet10 (10-node quadratic tet). Guarded in update(). All corot
  //    logic runs on the runtime numNodes/ndof; MAX_NODES only sizes the
  //    fixed scratch arrays (Xrel/xrel, Gamma, the Rf buffer in
  //    globalizeForce), so raising it is allocation-only — no logic change
  //    and the existing 8-node consumer is unaffected.  // Ladruno (Tet10 corot)
  enum { MAX_NODES = 10, NDF = 3, MAX_DOF = MAX_NODES * NDF };

  int numNodes;                 // set by update(); 0 until first update()
  double Rmat[9];               // current rotation R (row-major 3x3)
  double xrel[MAX_NODES][3];    // current centred coords x_a − x_c
  double Xrel[MAX_NODES][3];    // reference centred coords X_a − X_c
  double Gamma[3][MAX_DOF];     // spin map ∂θ/∂u (3 × 3·numNodes)
  bool   consistent_;           // WP-269: ship the dual-derived consistent tangent
  bool   lever_;                // WP-276: add the rotational lever Γᵀ W Γ to v2
  bool   frameValid_;           // WP-269: last update() built a valid frame
};

#endif
