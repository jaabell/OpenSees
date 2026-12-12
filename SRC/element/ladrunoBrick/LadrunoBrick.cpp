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

// LadrunoBrick — unified 8-node hexahedral solid element (Ladruno fork).
//
// Implements the small-strain std + bbar + uri + ssp formulations. True
// Simo-Rifai enhanced assumed strain ('-formulation eas') is reserved (ADR 19).
// std/bbar kernels are adapted from Ed Love's Brick / BbarBrick so that
//   -formulation std  reproduces upstream Brick     to ~1e-12
//   -formulation bbar reproduces upstream bbarBrick  to ~1e-12
// which is our correctness anchor.  See Ladruno_implementation/09_ladruno_brick.md.

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#include <ID.h>
#include <Vector.h>
#include <Matrix.h>
#include <Element.h>
#include <Node.h>
#include <Domain.h>
#include <ErrorHandler.h>
#include <LadrunoBrick.h>
#include <Ladruno_mutation.h>   // Ladruno: ADR-87 D2 mutation gate
#include <LadrunoElementShell.h>   // Ladruno (WP-124): shared Element-contract helpers
#include <SolidTransformation.h>          // Ladruno — geometry-method seam (2/3)
#include <SolidTransformationLinear.h>    // Ladruno — v1 identity method
#include <SolidTransformationCorot.h>     // Ladruno (WP-274): the runtime corot tangent switch
#include <FiniteStrainNDMaterial.h>       // Ladruno — v3 finite: setTrialF(F) seam
#include <shp3d.h>
#include <Renderer.h>
#include <ElementResponse.h>
#include <LadrunoResponseTokens.h>   // Ladruno — shared recorder-token aliases
#include <OPS_Globals.h>             // Ladruno (C3a): ops_TheActiveElement
#include <LadrunoMaterialStatus.h>   // Ladruno (ADR-86b) — LADRUNO_MATERIAL_REFUSED
#include <Parameter.h>
#include <ElementalLoad.h>

#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <elementAPI.h>
#include <Response.h>        // Ladruno — cached material "damage" query (Tier-A Kstab)
#include <Information.h>
#include <profiler/ProfilerMacros.h>  // Ladruno (ADR-68 T3 drill): brick.geo/brick.inertia deep scopes
#include <DummyStream.h>
#include <LadrunoHypoKernel.h>        // Ladruno (ADR 79): -geom hypo objective increment
#include <LadrunoThreads.h>           // Ladruno WP-260f: LadrunoOutputGuard
#include <atomic>                     // Ladruno WP-260f: the refusal-report budget

// Ladruno — Tier-A damage-scaled hourglass stabilization: residual fraction of
// the elastic Kstab kept in a fully-damaged element so it never goes completely
// unstabilized (avoids spurious hourglassing in the cracked band). 1% per the
// 1-5% range in Ladruno_implementation/11_brick_asdconcrete_integration.md §3;
// tune against the "hourglassEnergy" report (§5).
// Ladruno (C3a): the floor is now the per-element member hgFloor (default
// kHgFloorDefault = 1e-4; the pre-C3a 0.01 is kHgFloorLegacy, reachable with -hgLegacy).

//static data
thread_local double  LadrunoBrick::xl[3][8];

thread_local Matrix  LadrunoBrick::stiff(24, 24);
thread_local Vector  LadrunoBrick::resid(24);
thread_local Matrix  LadrunoBrick::mass(24, 24);

//quadrature data (full 2x2x2)
const double  LadrunoBrick::root3 = sqrt(3.0);
const double  LadrunoBrick::one_over_root3 = 1.0 / root3;
const double  LadrunoBrick::sg[] = { -one_over_root3, one_over_root3 };
const double  LadrunoBrick::wg[] = { 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0 };

//file-scope B workspace (computeB returns a reference to this, as in Brick)
static thread_local Matrix B(6, 3);

// Node natural coordinates, Brick order (nodes 0-3 = zeta- face, 4-7 = zeta+):
//   0(-,-,-) 1(+,-,-) 2(+,+,-) 3(-,+,-) 4(-,-,+) 5(+,-,+) 6(+,+,+) 7(-,+,+)
const double LadrunoBrick::natCoord[8][3] = {
  {-1.0,-1.0,-1.0}, { 1.0,-1.0,-1.0}, { 1.0, 1.0,-1.0}, {-1.0, 1.0,-1.0},
  {-1.0,-1.0, 1.0}, { 1.0,-1.0, 1.0}, { 1.0, 1.0, 1.0}, {-1.0, 1.0, 1.0}
};

// The 4 hourglass base vectors, in Belytschko's mode order (8.7.25):
//   h_alpha = [ eta*zeta, zeta*xi, xi*eta, xi*eta*zeta ]  (alpha = 0..3)
// i.e. nodal values of the bilinear/trilinear modes the constant centroid
// gradient cannot represent. The order matters for the assumed-strain shear
// subsets g^{12}/g^{13}/g^{23} (physical); it is immaterial for the stiffness
// control (which sums all four).
const double LadrunoBrick::hg0[4][8] = {
  { 1.0,  1.0, -1.0, -1.0, -1.0, -1.0,  1.0,  1.0 },  // h1 = eta*zeta  (yz)
  { 1.0, -1.0, -1.0,  1.0, -1.0,  1.0,  1.0, -1.0 },  // h2 = zeta*xi   (zx)
  { 1.0, -1.0,  1.0, -1.0,  1.0, -1.0,  1.0, -1.0 },  // h3 = xi*eta    (xy)
  {-1.0,  1.0, -1.0,  1.0,  1.0, -1.0,  1.0, -1.0 }   // h4 = xi*eta*zeta
};

const char *
LadrunoBrick::formulationName(Formulation f)
{
  switch (f) {
  case Formulation::STD:  return "std";
  case Formulation::BBAR: return "bbar";
  case Formulation::URI:  return "uri";
  case Formulation::SSP:  return "ssp";
  }
  return "std";
}

//null constructor (broker)
LadrunoBrick::LadrunoBrick()
  :Element(0, ELE_TAG_LadrunoBrick),
   connectedExternalNodes(8),
   formulation(Formulation::STD),
   hourglassType(Hourglass::PHYSICAL), hourglassCoeff(0.0),
   bulkVisc_b1(0.0), bulkVisc_b2(0.0),        // Ladruno (W2-E1): bulk viscosity off
   bvCdCacheDisabled(false),                  // Ladruno (WP-260b): bulk-visc c_d cache
   applyLoad(0), load(0), Ki(0),
   massType(0),
   inertiaSkip(true),                          // Ladruno (ADR-68 T7)
   theGeom(new SolidTransformationLinear()),  // Ladruno — v1 identity geometry
   damageResponse(0),                          // Ladruno — Tier-A Kstab (built in setDomain)
   hgFloor(kHgFloorDefault), hgDamageMode(1), hgOmegaShadow(0.0), hgOmegaTrial(0.0),   // Ladruno (C3a)
   sspBnot(0), sspKstab(0), sspVol(0.0),      // Ladruno — ssp (built in setDomain)
   alpha(9), alphaCommit(9), easJ0inv(3, 3), easJ0det(0.0), easDegenerate(false)   // Ladruno — eas state
{
  for (int i = 0; i < 8; i++) { hgShadow[i] = 0; hgShadowDmg[i] = 0; bvCdCache[i] = 0.0; bvRhoCache[i] = 0.0; bvCdValid[i] = false; }   // Ladruno (C3a, WP-260b)
  B.Zero();
  alpha.Zero();
  alphaCommit.Zero();

  for (int i = 0; i < 8; i++) {
    materialPointers[i] = 0;
    nodePointers[i] = 0;
    theDamping[i] = 0;
  }

  b[0] = 0.0; b[1] = 0.0; b[2] = 0.0;

  // Ladruno — viscous-hourglass dissipation accumulator
  hgDissipated = 0.0;
  hgPrevValid  = false;
  for (int i = 0; i < 24; i++) uPrevCommit[i] = 0.0;

  // Ladruno (ADR 79) — -geom hypo accumulated feed strain
  for (int g = 0; g < 8; g++)
    for (int c = 0; c < 6; c++)
      hypoFeed[g][c] = hypoFeedCommit[g][c] = 0.0;
}

//full constructor
LadrunoBrick::LadrunoBrick(int tag,
                           int node1, int node2, int node3, int node4,
                           int node5, int node6, int node7, int node8,
                           NDMaterial &theMaterial,
                           Formulation form,
                           double b1, double b2, double b3,
                           int matype,
                           Hourglass hgType, double hgCoeff,
                           Damping *damping,
                           int geomMethodID,
                           double b1bv, double b2bv)
  :Element(tag, ELE_TAG_LadrunoBrick),
   connectedExternalNodes(8),
   formulation(form),
   hourglassType(hgType), hourglassCoeff(hgCoeff),
   bulkVisc_b1(b1bv), bulkVisc_b2(b2bv),      // Ladruno (W2-E1): bulk-viscosity coeffs
   bvCdCacheDisabled(false),                  // Ladruno (WP-260b): bulk-visc c_d cache
   applyLoad(0), load(0), Ki(0),
   massType(matype),
   inertiaSkip(true),                          // Ladruno (ADR-68 T7)
   theGeom(0),                                // Ladruno — set below from geomMethodID
   damageResponse(0),                          // Ladruno — Tier-A Kstab (built in setDomain)
   hgFloor(kHgFloorDefault), hgDamageMode(1), hgOmegaShadow(0.0), hgOmegaTrial(0.0),   // Ladruno (C3a)
   sspBnot(0), sspKstab(0), sspVol(0.0),      // Ladruno — ssp (built in setDomain)
   alpha(9), alphaCommit(9), easJ0inv(3, 3), easJ0det(0.0), easDegenerate(false)   // Ladruno — eas state
{
  for (int i = 0; i < 8; i++) { hgShadow[i] = 0; hgShadowDmg[i] = 0; bvCdCache[i] = 0.0; bvRhoCache[i] = 0.0; bvCdValid[i] = false; }   // Ladruno (C3a, WP-260b)
  alpha.Zero();
  alphaCommit.Zero();

  // Ladruno — geometry-method layer: linear (default, identity) / finite (UL).
  theGeom = SolidTransformation::create(geomMethodID);
  if (theGeom == 0)
    theGeom = new SolidTransformationLinear();   // safe fallback (unknown id)

  B.Zero();

  connectedExternalNodes(0) = node1;
  connectedExternalNodes(1) = node2;
  connectedExternalNodes(2) = node3;
  connectedExternalNodes(3) = node4;
  connectedExternalNodes(4) = node5;
  connectedExternalNodes(5) = node6;
  connectedExternalNodes(6) = node7;
  connectedExternalNodes(7) = node8;

  for (int i = 0; i < 8; i++) {
    materialPointers[i] = theMaterial.getCopy("ThreeDimensional");
    if (materialPointers[i] == 0) {
      opserr << "LadrunoBrick::constructor - failed to get a material of type: ThreeDimensional\n";
    }
    nodePointers[i] = 0;
  }

  b[0] = b1; b[1] = b2; b[2] = b3;

  // Ladruno — viscous-hourglass dissipation accumulator
  hgDissipated = 0.0;
  hgPrevValid  = false;
  for (int i = 0; i < 24; i++) uPrevCommit[i] = 0.0;

  // Ladruno (ADR 79) — -geom hypo accumulated feed strain
  for (int g = 0; g < 8; g++)
    for (int c = 0; c < 6; c++)
      hypoFeed[g][c] = hypoFeedCommit[g][c] = 0.0;

  if (damping) {
    for (int i = 0; i < 8; i++) {
      theDamping[i] = (*damping).getCopy();
      if (!theDamping[i])
        opserr << "LadrunoBrick::LadrunoBrick -- failed to get copy of damping\n";
    }
  } else {
    for (int i = 0; i < 8; i++) theDamping[i] = 0;
  }
}

//destructor
LadrunoBrick::~LadrunoBrick()
{
  for (int i = 0; i < 8; i++) {
    if (materialPointers[i]) delete materialPointers[i];
  }

  if (load != 0) delete load;
  if (Ki != 0) delete Ki;

  for (int i = 0; i < 8; i++) {
    if (theDamping[i]) {
      delete theDamping[i];
      theDamping[i] = 0;
    }
  }

  if (theGeom) delete theGeom;   // Ladruno — geometry-method layer

  if (sspBnot)  delete sspBnot;  // Ladruno — ssp
  if (sspKstab) delete sspKstab;

  if (damageResponse) delete damageResponse;   // Ladruno — Tier-A Kstab
  this->clearHgShadows();                      // Ladruno (C3a)
}

//set domain
void  LadrunoBrick::setDomain(Domain *theDomain)
{
  for (int i = 0; i < 8; i++) bvCdValid[i] = false;   // Ladruno (WP-260b)
  for (int i = 0; i < 8; i++)
    nodePointers[i] = theDomain->getNode(connectedExternalNodes(i));

  for (int i = 0; i < 8; i++) {
    if (theDamping[i] && theDamping[i]->setDomain(theDomain, 6)) {
      opserr << "LadrunoBrick::setDomain -- Error initializing damping\n";
      return;
    }
  }

  // ssp: condense the single-point stabilization once, from geometry + the
  // initial material tangent (SSP-style). Deterministic, so the receive side
  // rebuilds it here after recvSelf — nothing extra travels in sendSelf.  // Ladruno
  if (formulation == Formulation::SSP) {
    bool haveNodes = true;
    for (int i = 0; i < 8; i++)
      if (nodePointers[i] == 0) haveNodes = false;
    if (haveNodes) buildSSP();
  }

  // eas (true Simo-Rifai): cache the centroid Jacobian inverse / det once for the
  // (j0/j) sym[J0^-T E_i] enhanced-mode map. Geometry-only, so the receive side
  // rebuilds it here (nothing extra in sendSelf besides the committed alpha).
  // v1 is small strain ⇒ the reference geometry is fixed and J0 never changes.  // Ladruno
  if (formulation == Formulation::EAS) {
    bool haveNodes = true;
    for (int i = 0; i < 8; i++)
      if (nodePointers[i] == 0) haveNodes = false;
    if (haveNodes) buildEAStrue();
  }

  // Ladruno — Tier-A: cache the centroid material's "damage" query for the
  // STIFFNESS-stabilized single-point formulations (ssp, uri+stiffness), whose
  // constant elastic Kstab must degrade with damage under softening. Rebuilt
  // here so the receive side (recvSelf -> setDomain) re-caches against the freshly
  // brokered material. Materials that report no "damage" channel return 0 here,
  // and damageScale() falls back to the elastic Kstab. uri+viscous and the
  // multi-point forms (std/bbar/uri+physical) need no scaling, so we skip them.
  if (damageResponse) { delete damageResponse; damageResponse = 0; }
  const bool stiffnessStabilized =
      (formulation == Formulation::SSP) ||
      (formulation == Formulation::URI && hourglassType == Hourglass::STIFFNESS);
  if (stiffnessStabilized && materialPointers[0] != 0) {
    DummyStream dmgStream;
    const char *dmgArgv[1] = {"damage"};
    damageResponse = materialPointers[0]->setResponse(dmgArgv, 1, dmgStream);
  }
  // Ladruno (C3a): shadow Gauss-point damage sampling (the C1 LadrunoQuad treatment),
  // only for a material WITH a damage channel (elastic/J2: no cost, bit-identical) and
  // small-strain kinematics (linear/corot core frame). Fresh virgin 3D copies; the
  // serialized monotone hgOmegaShadow carries the committed max across a recv.
  this->clearHgShadows();
  if (stiffnessStabilized && damageResponse != 0 && hgDamageMode == 1 &&
      !this->isFinite() && !this->isHypo()) {
    for (int i = 0; i < 8; i++) {
      hgShadow[i] = materialPointers[0]->getCopy();
      if (hgShadow[i] == 0) { this->clearHgShadows(); break; }
      hgShadow[i]->revertToStart();
      DummyStream ds;
      const char *dmgArgv[1] = {"damage"};
      hgShadowDmg[i] = hgShadow[i]->setResponse(dmgArgv, 1, ds);
    }
  }

  this->DomainComponent::setDomain(theDomain);
}

//----------------------------------------------------------------------
// Tier-A damage-scaled hourglass stabilization (softening support). Returns the
// multiplier s in [floor,1] that degrades the constant elastic Kstab with the
// material's current damage; 1.0 when the material reports no "damage" channel.
//
// s == 1 for a non-softening material is DELIBERATE, not an unhandled case:
// degradation is warranted where the material SOFTENS (the stabilization would
// otherwise keep carrying force across a localizing band), not merely where it
// yields. A hardening or perfectly-plastic ASSOCIATED-flow element (J2) has no
// localization to enable and still needs its hourglass modes controlled. (NB
// non-associated models — DruckerPrager, PressureDependMultiYield — CAN shear-band
// at positive hardening; no tangent OR damage rule detects that, and this study
// did not measure it. ADR §3.1 point 4.) Do NOT "generalize"
// this to a tangent-norm rule (s = ||D||/||D0||) — §3.1 of the ADR measures why
// that is strictly worse: the Frobenius norm is bulk-dominated so it barely
// moves for deviatoric plasticity (0.94 at ZERO hardening, ->1.00 as nu->0.5),
// and it is sign-blind so it EXCEEDS 1 for a softening tangent and gets clipped
// exactly at localization. The discriminating measure is the shear entry, which
// is what the URI+STIFFNESS path already uses (dd(3,3), see formUri).
//
// See the header note + §3 / §3.1 of
// Ladruno_implementation/11_brick_asdconcrete_integration.md.  // Ladruno
//----------------------------------------------------------------------
double
LadrunoBrick::damageScale(void)
{
  if (damageResponse == 0)
    return 1.0;                       // material has no "damage" channel -> elastic Kstab
  if (damageResponse->getResponse() < 0)
    return 1.0;
  Information &info = damageResponse->getInformation();
  const Vector *d = info.theVector;
  if (d == 0)
    return 1.0;
  double dmax = 0.0;
  for (int i = 0; i < d->Size(); i++)
    // generic: the worst of however many damage channels the material reports
    // (ASDConcrete3D / LadrunoConcrete3D report 2 = tension, compression;
    // LadrunoJ2 with -damage lemaitre reports 1). Not ASDConcrete3D-specific.
    if ((*d)(i) > dmax) dmax = (*d)(i);
  if (hgOmegaTrial > dmax) dmax = hgOmegaTrial;     // Ladruno (C3a): shadow-GP omega (>= committed)
  double s = 1.0 - dmax;
  if (s < hgFloor) s = hgFloor;   // Ladruno (C3a): was HG_DAMAGE_FLOOR = 0.01
  if (s > 1.0) s = 1.0;
  return s;
}

//----------------------------------------------------------------------
// Ladruno (C3a): shadow Gauss-point materials for the Tier-A damage sampling, the
// LadrunoQuad C1 treatment. Why: with ω read at the centroid only, an element whose
// crack runs in its hourglass/bending mode (centroid near the neutral axis of the local
// bending) never degrades Kstab / κ and acts as an uncrackable elastic hinge (the K&R
// ssp-quad tail: 0.20 of 0.32 kN was stabilization work in such elements).
//----------------------------------------------------------------------
bool
LadrunoBrick::stiffnessStabilized(void) const
{
  return (formulation == Formulation::SSP) ||
         (formulation == Formulation::URI && hourglassType == Hourglass::STIFFNESS);
}

void
LadrunoBrick::clearHgShadows(void)
{
  for (int i = 0; i < 8; i++) {
    if (hgShadowDmg[i]) { delete hgShadowDmg[i]; hgShadowDmg[i] = 0; }
    if (hgShadow[i])    { delete hgShadow[i];    hgShadow[i] = 0; }
  }
}

// Drive the 8 shadows with the full trilinear strain at the 2x2x2 Gauss points of the
// current (core-frame) displacement; returns max(committed, reported damage, secant loss
// 1 - s.e/(e.C0.e) where damage > 1 %). The secant term is there because a "damage" channel
// need not be the secant loss (ASDConcrete3D reports 1 - y/q, without its plastic part).
// commit=true at commitState. TRIAL evaluation (commit=false, from update()) runs only once
// the element's shadows have damaged: a purely committed (lagged) omega released the stored
// stabilization force as a JUMP at the start of the next step, which no step halving can
// shrink (LadrunoConcrete3D L&W coarse: stuck at 0.6 mm through dlam0/64). Never feeds the
// residual directly; never fails the step.
double
LadrunoBrick::evalHgShadows(bool commit)
{
  if (hgShadow[0] == 0) return hgOmegaShadow;
  Element *prev = ops_TheActiveElement;
  ops_TheActiveElement = this;                 // crack-band lch latch of the shadow copies
  computeBasis();
  const Vector &uCore = this->computeLocalDisp();
  static thread_local Vector strain(6);
  static thread_local Vector ulj(3);
  static thread_local double shp[4][8];
  double om = hgOmegaShadow;
  int g = 0;
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++) {
        double gp[3] = {sg[i], sg[j], sg[k]};
        double xsj;
        shp3d(gp, xsj, shp, xl);
        strain.Zero();
        for (int J = 0; J < 8; J++) {
          const Matrix &BJ = computeB(J, shp);
          ulj(0) = uCore(3 * J); ulj(1) = uCore(3 * J + 1); ulj(2) = uCore(3 * J + 2);
          strain.addMatrixVector(1.0, BJ, ulj, 1.0);
        }
        hgShadow[g]->setTrialStrain(strain);
        if (commit) hgShadow[g]->commitState();
        double dgp = 0.0;
        if (hgShadowDmg[g] != 0 && hgShadowDmg[g]->getResponse() >= 0) {
          const Vector *dv = hgShadowDmg[g]->getInformation().theVector;
          if (dv) for (int c = 0; c < dv->Size(); c++) if ((*dv)(c) > dgp) dgp = (*dv)(c);
        }
        if (dgp > om) om = dgp;
        if (dgp > 0.01) {
          const Vector &sgm = hgShadow[g]->getStress();
          const Matrix &C0 = hgShadow[g]->getInitialTangent();
          double w = 0.0, e0 = 0.0;
          for (int r = 0; r < 6; r++) {
            w += sgm(r) * strain(r);
            for (int c = 0; c < 6; c++) e0 += strain(r) * C0(r, c) * strain(c);
          }
          if (e0 > 0.0) {
            double wsec = 1.0 - w / e0;
            if (wsec > 1.0) wsec = 1.0;
            if (wsec > om) om = wsec;
          }
        }
        g++;
      }
  if (om > 1.0) om = 1.0;
  ops_TheActiveElement = prev;
  return om;
}

void
LadrunoBrick::commitHgShadows(void)
{
  if (hgShadow[0] == 0) return;
  hgOmegaShadow = this->evalHgShadows(true);
  hgOmegaTrial  = hgOmegaShadow;
}

int
LadrunoBrick::setDamping(Domain *theDomain, Damping *damping)
{
  if (theDomain && damping) {
    for (int i = 0; i < 8; i++) {
      if (theDamping[i]) delete theDamping[i];
      theDamping[i] = (*damping).getCopy();
      if (!theDamping[i]) {
        opserr << "LadrunoBrick::setDamping -- failed to get copy of damping\n";
        return -1;
      }
      if (theDamping[i]->setDomain(theDomain, 6)) {
        opserr << "LadrunoBrick::setDamping -- Error initializing damping\n";
        return -2;
      }
    }
  }
  return 0;
}

int  LadrunoBrick::getNumExternalNodes(void) const { return 8; }
const ID &  LadrunoBrick::getExternalNodes(void) { return connectedExternalNodes; }
Node **  LadrunoBrick::getNodePtrs(void) { return nodePointers; }
int  LadrunoBrick::getNumDOF(void) { return 24; }

//commit state
int  LadrunoBrick::commitState(void)
{
  int success = 0;

  if ((success = this->Element::commitState()) != 0) {
    LadrunoOutputGuard ladrunoGuard;   // Ladruno WP-260f: the commit loop threads
    opserr << "LadrunoBrick::commitState () - failed in base class";
  }

  for (int i = 0; i < 8; i++)
    success += materialPointers[i]->commitState();

  for (int i = 0; i < 8; i++)
    if (theDamping[i]) success += theDamping[i]->commitState();

  // Ladruno — eas: commit the converged enhanced parameters (DB/parallel sends
  // happen post-commit, so alphaCommit is the field sendSelf ships).
  if (formulation == Formulation::EAS)
    alphaCommit = alpha;

  // Ladruno (ADR 79) — hypo: advance the accumulated feed strain (the trial
  // value updateHypo computed for the converged state).
  if (this->isHypo())
    for (int g = 0; g < 8; g++)
      for (int c = 0; c < 6; c++)
        hypoFeedCommit[g][c] = hypoFeed[g][c];

  // Ladruno (C3a): advance the shadow Gauss-point damage probes (never fails the commit).
  //
  // WP concrete3d-hang-diagnosis review #877, defect 1: the shadow copies run their OWN decoupled
  // setTrialStrain()/commitState() cycle purely to drive the hourglass regularization omega -- they are NOT the
  // real Gauss points, so a refusal there must not reach the WP-99 commit latch. The probe scope makes
  // ladrunoNoteCommitRefusal() a no-op for the duration of the shadow commit.
  if (hgShadow[0] != 0) {
    LadrunoProbeCommitScope probeScope;
    this->commitHgShadows();
  }

  // Ladruno — accumulate viscous-hourglass dissipation. The FB viscous force
  // stores no energy, so we integrate the work done against it over committed
  // steps. The first commit (or the first after a parallel recv) only seeds the
  // baseline so no spurious increment is booked.
  if (formulation == Formulation::URI && hourglassType == Hourglass::VISCOUS) {
    if (hgPrevValid)
      hgDissipated += this->viscousHourglassIncrement();
    else
      hgPrevValid = true;
    for (int J = 0; J < 8; J++) {
      const Vector &ul = nodePointers[J]->getTrialDisp();
      for (int i = 0; i < 3; i++)
        uPrevCommit[3 * J + i] = ul(i);
    }
  }

  return success;
}

int  LadrunoBrick::revertToLastCommit(void)
{
  int success = 0;
  for (int i = 0; i < 8; i++)
    success += materialPointers[i]->revertToLastCommit();
  for (int i = 0; i < 8; i++)
    if (theDamping[i]) success += theDamping[i]->revertToLastCommit();
  if (formulation == Formulation::EAS)   // Ladruno — eas: restore enhanced params
    alpha = alphaCommit;
  for (int i = 0; i < 8; i++)            // Ladruno (C3a): shadow probes back to committed
    if (hgShadow[i]) hgShadow[i]->revertToLastCommit();
  hgOmegaTrial = hgOmegaShadow;
  if (this->isHypo())                    // Ladruno (ADR 79) — hypo: restore feed
    for (int g = 0; g < 8; g++)
      for (int c = 0; c < 6; c++)
        hypoFeed[g][c] = hypoFeedCommit[g][c];
  return success;
}

int  LadrunoBrick::revertToStart(void)
{
  int success = 0;
  for (int i = 0; i < 8; i++)
    success += materialPointers[i]->revertToStart();
  for (int i = 0; i < 8; i++)
    if (theDamping[i]) success += theDamping[i]->revertToStart();

  // Ladruno (C3a): reset the shadow damage probes
  for (int i = 0; i < 8; i++)
    if (hgShadow[i]) hgShadow[i]->revertToStart();
  hgOmegaShadow = 0.0;
  hgOmegaTrial  = 0.0;

  // Ladruno — reset the viscous-hourglass dissipation accumulator
  hgDissipated = 0.0;
  hgPrevValid  = false;
  for (int i = 0; i < 24; i++) uPrevCommit[i] = 0.0;

  // Ladruno — eas: reset enhanced parameters to the unstrained state
  alpha.Zero();
  alphaCommit.Zero();

  // Ladruno (ADR 79) — hypo: reset the accumulated feed strain
  for (int g = 0; g < 8; g++) {
    bvCdValid[g] = false;   // Ladruno (WP-260b)
    for (int c = 0; c < 6; c++)
      hypoFeed[g][c] = hypoFeedCommit[g][c] = 0.0;
  }

  return success;
}

//print
void  LadrunoBrick::Print(OPS_Stream &s, int flag)
{
  if (flag == OPS_PRINT_CURRENTSTATE) {
    s << "LadrunoBrick (8-node hexahedron), formulation: " << formulationName(formulation) << "\n";
    s << "Element Number: " << this->getTag() << endln;
    s << "Nodes: " << connectedExternalNodes;
    s << "Material Information : \n ";
    materialPointers[0]->Print(s, flag);
    s << "Body Forces: " << b[0] << " " << b[1] << " " << b[2] << endln;
    if (bulkVisc_b1 > 0.0 || bulkVisc_b2 > 0.0)   // Ladruno (W2-E1)
      s << "  bulk viscosity: b1=" << bulkVisc_b1 << " b2=" << bulkVisc_b2 << endln;
    s << "Resisting Force (no inertia): " << this->getResistingForce();
  }

  if (flag == OPS_PRINT_PRINTMODEL_JSON) {
    s << "\t\t\t{";
    s << "\"name\": " << this->getTag() << ", ";
    s << "\"type\": \"LadrunoBrick\", ";
    s << "\"formulation\": \"" << formulationName(formulation) << "\", ";
    s << "\"nodes\": [" << connectedExternalNodes(0) << ", ";
    for (int i = 1; i < 7; i++)
      s << connectedExternalNodes(i) << ", ";
    s << connectedExternalNodes(7) << "], ";
    s << "\"bodyForces\": [" << b[0] << ", " << b[1] << ", " << b[2] << "], ";
    s << "\"material\": \"" << materialPointers[0]->getTag() << "\"}";
  }
}

//tangent stiffness
const Matrix &  LadrunoBrick::getTangentStiff(void)
{
  formResidAndTangent(1);
  LADRUNO_MUTATE_TANGENT(CONTINUUM, stiff);   // ADR-87 D2 gate
  return stiff;
}

//mass
// Ladruno (ADR-77 T2/G2): per-instance mass-matrix cache -- the Ki idiom
// applied to M. Motivation is measured, not assumed: T2 timed the mass
// re-formation at 214 ms / 4 steps on the n=15 deck, DOUBLING to 477 ms under
// alphaM-Rayleigh because Element::getDamp() calls getMass() every iteration
// on top of the addMtoTang call -- 10.9% of step wall at the 4-thread PARDISO
// operating point (G2 gate >= 10%, passed).
//
// Bit-identity (G-BYTE): the cache returns a byte-copy of a formation whose
// every input is either immutable (sg/wg/shp3d constants, massType fixed at
// construction) or GUARDED below -- per-GP rho (mutable via the material's
// setParameter "rho", e.g. LadrunoJ2.cpp:622) and nodal coordinates via
// getCrds() (mutable via setNodeCoord; NOTE formInertiaTerms uses getCrds()
// always, so the mass is reference-configuration BY DESIGN in every
// formulation including -geom finite -- see the note at formResidAndTangent-
// Finite). A guard mismatch re-forms and re-fills. So invariance is CHECKED
// per call (32 double compares, ~ns) rather than assumed (ADR-76 App. A.4);
// the guard costs ~0.1% of what it saves (~1.5 us per formation).
//
// Scope, deliberately narrow: the residual (tangFlag==0) inertia pass is NOT
// routed through this cache. Two reasons: (i) for massType==1 the residual is
// consistent-mass-based while M is lumped, so "resid = M*a" would change the
// answer; (ii) even for massType==0, computing M*a reorders the floating-point
// accumulation vs the Gauss-loop and breaks bit-identity. That pass is instead
// covered by the ADR-68 T7 skip where it is provably zero.
//
// The cached path also stops returning the CLASS-LEVEL `static Matrix mass`
// (a shared-static hazard on ADR-75b 5.4's threading blocklist) -- each
// instance returns its own Mi.
// Cost: ~4.6 KB + 256 B per element. Escape: element ... -noMassCache.
const Matrix &  LadrunoBrick::getMass(void)
{
  // Ladruno (WP-124 stage 4): the shared LadrunoMassCache, same guards in the same
  // order (per-GP rho, then nodal coords) as the ad hoc cache it replaces.
  double sig[8];
  for (int i = 0; i < 8; i++)
    sig[i] = materialPointers[i]->getRho();
  if (const Matrix *Mc = massCache.lookup(sig, 8, nodePointers, 8, 3))
    return *Mc;

  formInertiaTerms(1);

  massCache.fill(mass, sig, 8, nodePointers, 8, 3);
  if (const Matrix *Mc = massCache.cached())   // per-instance copy, not the class static
    return *Mc;
  return mass;
}

//----------------------------------------------------------------------
// bbar helper: element-averaged shape-function gradients (mean dilatation).
// shpBar[p][q] = (1/V) * sum_g dvol[g] * Shape[p][q][g]   (matches BbarBrick)
//----------------------------------------------------------------------
void
LadrunoBrick::computeShapeBar(double shpBar[4][8], double Shape[4][8][8],
                              const double dvol[8], double volume)
{
  for (int p = 0; p < 4; p++)
    for (int q = 0; q < 8; q++)
      shpBar[p][q] = 0.0;

  for (int g = 0; g < 8; g++)
    for (int p = 0; p < 4; p++)
      for (int q = 0; q < 8; q++)
        shpBar[p][q] += dvol[g] * Shape[p][q][g];

  for (int p = 0; p < 4; p++)
    for (int q = 0; q < 8; q++)
      shpBar[p][q] /= volume;
}

//initial stiffness
const Matrix &  LadrunoBrick::getInitialStiff(void)
{
  if (Ki != 0)
    return *Ki;

  if (formulation == Formulation::URI) {
    if (hourglassType == Hourglass::PHYSICAL)
      formPhysical(1, true);
    else
      formUri(1, true);
    LadrunoShell::cacheKi(Ki, stiff);
    LADRUNO_MUTATE_TANGENT(CONTINUUM, *Ki);   // ADR-87 D2 gate
    return *Ki;
  }

  if (formulation == Formulation::SSP) {
    formSSP(1, true);
    LadrunoShell::cacheKi(Ki, stiff);
    LADRUNO_MUTATE_TANGENT(CONTINUUM, *Ki);   // ADR-87 D2 gate
    return *Ki;
  }

  if (formulation == Formulation::EAS) {
    formEAStrue(1, true);   // condensed elastic K* at alpha=0 (no inner Newton)
    LadrunoShell::cacheKi(Ki, stiff);
    LADRUNO_MUTATE_TANGENT(CONTINUUM, *Ki);   // ADR-87 D2 gate
    return *Ki;
  }

  // -geom finite (incl. F-bar) reaches the small-strain assembly below ON
  // PURPOSE. The initial stiffness is the tangent at the REFERENCE state
  // (u = 0 ⇒ F = I ⇒ σ = 0, no geometric term, material modulus = initial
  // tangent), so for std the small-strain Bᵀ D_init B with reference gradients
  // IS that finite tangent. We deliberately do NOT assemble the F-bar centroid
  // coupling here: getInitialStiff feeds Rayleigh βK0, -initial / Krylov seeding
  // and eigen analysis, which want a SYMMETRIC, well-conditioned seed — not the
  // generally-UNSYMMETRIC F-bar tangent (the bbar branch below gives the
  // mean-dilatation B-bar seed). The consistent (F-bar) tangent that drives the
  // converged solution comes from getTangentStiff → formResidAndTangentFinite.  // Ladruno

  static const int ndf = 3;
  static const int nstress = 6;
  static const int numberNodes = 8;
  static const int numberGauss = 8;
  static const int nShape = 4;

  double xsj;
  double volume = 0.0;
  static thread_local double dvol[numberGauss];
  static thread_local double gaussPoint[3];
  static thread_local double shp[nShape][numberNodes];
  static thread_local double Shape[nShape][numberNodes][numberGauss];
  static thread_local double shpBar[nShape][numberNodes];
  static thread_local Matrix stiffJK(ndf, ndf);
  static thread_local Matrix dd(nstress, nstress);
  static thread_local Matrix BJ(nstress, ndf);
  static thread_local Matrix BJtran(ndf, nstress);
  static thread_local Matrix BK(nstress, ndf);
  static thread_local Matrix BJtranD(ndf, nstress);

  const bool useBbar = (formulation == Formulation::BBAR);

  stiff.Zero();
  computeBasis();

  int count = 0;
  for (int i = 0; i < 2; i++) {
    for (int j = 0; j < 2; j++) {
      for (int k = 0; k < 2; k++) {
        gaussPoint[0] = sg[i]; gaussPoint[1] = sg[j]; gaussPoint[2] = sg[k];
        shp3d(gaussPoint, xsj, shp, xl);
        for (int p = 0; p < nShape; p++)
          for (int q = 0; q < numberNodes; q++)
            Shape[p][q][count] = shp[p][q];
        dvol[count] = wg[count] * xsj;
        volume += dvol[count];
        count++;
      }
    }
  }

  if (useBbar)
    computeShapeBar(shpBar, Shape, dvol, volume);

  for (int i = 0; i < numberGauss; i++) {
    for (int p = 0; p < nShape; p++)
      for (int q = 0; q < numberNodes; q++)
        shp[p][q] = Shape[p][q][i];

    dd = materialPointers[i]->getInitialTangent();
    if (theDamping[i]) dd *= theDamping[i]->getStiffnessMultiplier();
    dd *= dvol[i];

    int jj = 0;
    for (int j = 0; j < numberNodes; j++) {
      BJ = useBbar ? computeBbar(j, shp, shpBar) : computeB(j, shp);

      for (int p = 0; p < ndf; p++)
        for (int q = 0; q < nstress; q++)
          BJtran(p, q) = BJ(q, p);

      BJtranD.addMatrixProduct(0.0, BJtran, dd, 1.0);

      int kk = 0;
      for (int k = 0; k < numberNodes; k++) {
        BK = useBbar ? computeBbar(k, shp, shpBar) : computeB(k, shp);
        stiffJK.addMatrixProduct(0.0, BJtranD, BK, 1.0);
        for (int p = 0; p < ndf; p++)
          for (int q = 0; q < ndf; q++)
            stiff(jj + p, kk + q) += stiffJK(p, q);
        kk += ndf;
      }
      jj += ndf;
    }
  }

  // seam 3: globalize the initial stiffness (zero stress => no K_geo).
  // identity for -geom linear.  // Ladruno
  // Refresh the geometry frame to the REFERENCE configuration (cur == ref ⇒
  // R = I) so the initial stiffness is the un-rotated core tangent regardless
  // of when it is queried — never a stale current-frame R (sweep #7).  // Ladruno
  {
    static thread_local Matrix refC(8, 3), curC(8, 3);
    for (int i = 0; i < 8; i++) {
      const Vector &X = nodePointers[i]->getCrds();
      for (int d = 0; d < 3; d++) { refC(i, d) = X(d); curC(i, d) = X(d); }
    }
    theGeom->update(8, refC, curC);
  }
  static thread_local Vector zeroF(24);
  theGeom->globalizeStiff(stiff, zeroF, stiff);

  LadrunoShell::cacheKi(Ki, stiff);
  LADRUNO_MUTATE_TANGENT(CONTINUUM, *Ki);   // ADR-87 D2 gate
  // Ladruno (WP-124 C1): return the cache, never the class-static scratch. This
  // branch returned `stiff` since #228 (the fix reached Quad/CST only): the
  // FIRST call handed out a reference the next getTangentStiff of ANY brick
  // overwrites, and one the ADR-87 tangent mutation never touched.
  return *Ki;
}

//----------------------------------------------------------------------
void  LadrunoBrick::zeroLoad(void)
{
  if (load != 0) load->Zero();
  applyLoad = 0;
  appliedB[0] = 0.0; appliedB[1] = 0.0; appliedB[2] = 0.0;
}

int
LadrunoBrick::addLoad(ElementalLoad *theLoad, double loadFactor)
{
  int type;
  const Vector &data = theLoad->getData(type, loadFactor);

  if (type == LOAD_TAG_BrickSelfWeight) {
    applyLoad = 1;
    appliedB[0] += loadFactor * b[0];
    appliedB[1] += loadFactor * b[1];
    appliedB[2] += loadFactor * b[2];
    return 0;
  } else if (type == LOAD_TAG_SelfWeight) {
    applyLoad = 1;
    appliedB[0] += loadFactor * data(0) * b[0];
    appliedB[1] += loadFactor * data(1) * b[1];
    appliedB[2] += loadFactor * data(2) * b[2];
    return 0;
  } else {
    opserr << "LadrunoBrick::addLoad() - ele with tag: " << this->getTag()
           << " does not deal with load type: " << type << "\n";
    return -1;
  }
}

int
LadrunoBrick::addInertiaLoadToUnbalance(const Vector &accel)
{
  static const int numberNodes = 8;
  static const int numberGauss = 8;
  static const int ndf = 3;

  int haveRho = 0;
  for (int i = 0; i < numberGauss; i++)
    if (materialPointers[i]->getRho() != 0.0) haveRho = 1;
  if (haveRho == 0) return 0;

  // Ladruno (ADR-77 T2/G2): route through getMass() so the cached M is used.
  // Safe: this function OVERWRITES resid immediately below, so losing
  // formInertiaTerms(1)'s resid side-effect on a cache hit changes nothing.
  const Matrix &M = this->getMass();

  // Ladruno (WP-124): LadrunoShell::addGroundInertia; resid is the R a_g scratch as
  // before. checkSize=false: the historical no-check behaviour (gap C13).
  if (load == 0) load = new Vector(numberNodes * ndf);
  return LadrunoShell::addGroundInertia(*load, M, nodePointers, numberNodes, ndf, false,
                                        accel, resid, "LadrunoBrick", false);
}

//residual
const Vector &  LadrunoBrick::getResistingForce(void)
{
  formResidAndTangent(0);
  // ADR-87 D2 gate. Placed on the INTERNAL force only -- element loads are
  // folded in just below -- so a purely load-driven test that survives the
  // mutation is reporting its coverage honestly rather than being fooled.
  LADRUNO_MUTATE_FORCE(CONTINUUM, resid);
  if (load != 0) resid -= *load;
  return resid;
}

const Vector &  LadrunoBrick::getResistingForceIncInertia(void)
{
  static thread_local Vector res(24);

  formResidAndTangent(0);
  // ADR-87 D2 gate -- before inertia and Rayleigh damping are added, so the
  // gate probes the constitutive path rather than the mass matrix.
  LADRUNO_MUTATE_FORCE(CONTINUUM, resid);
  formInertiaTerms(0);

  res = resid;

  if (alphaM != 0.0 && betaK == 0.0 && betaK0 == 0.0 && betaKc == 0.0 && massType == 1) {
    // Ladruno (WP-260b): O(n) diagonal alphaM fast path for lumped mass (skips
    // Element::getRayleighDampingForces()'s dense 24x24 copy + matvec; 0-ULP G-BYTE
    // on finite inputs; on an already-diverged Inf/NaN velocity it affects only its
    // own DOF whereas the dense matvec poisons every element DOF via 0*Inf=NaN).
    const Matrix &Ml = this->getMass();
    for (int j = 0; j < 8; j++) {
      const Vector &vj = nodePointers[j]->getTrialVel();
      const int c0 = 3 * j;
      res(c0)     += (alphaM * Ml(c0,     c0))     * vj(0);
      res(c0 + 1) += (alphaM * Ml(c0 + 1, c0 + 1)) * vj(1);
      res(c0 + 2) += (alphaM * Ml(c0 + 2, c0 + 2)) * vj(2);
    }
  } else if (alphaM != 0.0 || betaK != 0.0 || betaK0 != 0.0 || betaKc != 0.0) {
    res += this->getRayleighDampingForces();
  }

  if (load != 0) res -= *load;

  return res;
}

//inertia terms (mass is formulation-independent: full 2x2x2 of rho*N^T N)
void   LadrunoBrick::formInertiaTerms(int tangFlag)
{
  static const int ndm = 3;
  static const int ndf = 3;
  static const int numberNodes = 8;
  static const int numberGauss = 8;
  static const int nShape = 4;
  static const int massIndex = nShape - 1;

  double xsj;
  double dvol[numberGauss];
  // WP-260f (serial cost, timing job 15304: brick.inertia +73% at 1 thread): as in
  // formResidAndTangent, the plain arrays live on the stack (written in full
  // before they are read) and the Matrix/Vector scratch is reached through
  // references bound once per call. Same storage, same operations, same order.
  double shp[nShape][numberNodes];
  double Shape[nShape][numberNodes][numberGauss];
  double gaussPoint[ndm];
  static thread_local Vector tlMomentum(ndf);
  Vector &momentum = tlMomentum;
  Matrix &mass = LadrunoBrick::mass;     // the class's per-thread buffers (qualified:
  Vector &resid = LadrunoBrick::resid;   // the local names shadow the members)
  double mL[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};   // Ladruno (WP-139): lumped nodal mass

  double temp, rho, massJK;

  // Ladruno (ADR-68 T7): CDL inertia no-op skip. Under CentralDifferenceLadruno
  // the residual is formed at trial accel == 0 (the Azero solve): momentum =
  // Sum_j N_j * a_j = 0 exactly, so the whole tangFlag==0 pass adds only zeros to
  // resid -- yet still pays computeBasis() + 8x shp3d() (~11% of explicit element
  // work). Skip it when every nodal trial accel is exactly 0.0 (~24 exact-float
  // compares). The mass matrix (tangFlag==1, from getMass/addInertiaLoadToUnbalance)
  // is NEVER skipped.
  //
  // Gate = G-BYTE (bit-identical), and stronger than ==-identical: resid is
  // Zero()-primed and its LAST write in every formulation is `resid += bodyForce`
  // (or the finite inline body subtraction), which renormalizes any -0.0 to +0.0
  // BEFORE this function is reached -- so the skipped `resid += temp*(+0.0)` is a
  // provable no-op with no sign-of-zero divergence. That normalization is a
  // LOAD-BEARING INVARIANT: do not drop the trailing bodyForce add nor reorder
  // globalizeForce after it, or bit-identity weakens to ==-identity. Correct for
  // ANY integrator (it fires only where the contribution is provably zero).
  // Escape: element ... -noInertiaSkip.
  if (tangFlag == 0 && inertiaSkip) {
    bool allZero = true;
    for (int j = 0; j < numberNodes && allZero; j++) {
      const Vector &aj = nodePointers[j]->getTrialAccel();
      for (int p = 0; p < ndf; p++)
        if (aj(p) != 0.0) { allZero = false; break; }
    }
    if (allZero) return;
  }

  OPS_PROFILE_SCOPE_DEEP("brick.inertia");   // Ladruno (ADR-68 T3 drill): inertia-path share, deep-gated
  mass.Zero();

  {
  OPS_PROFILE_SCOPE_DEEP("brick.geo");   // Ladruno (ADR-68 T3 drill): geometry recompute share, deep-gated
  computeBasis();

  int count = 0;
  for (int i = 0; i < 2; i++) {
    for (int j = 0; j < 2; j++) {
      for (int k = 0; k < 2; k++) {
        gaussPoint[0] = sg[i]; gaussPoint[1] = sg[j]; gaussPoint[2] = sg[k];
        shp3d(gaussPoint, xsj, shp, xl);
        for (int p = 0; p < nShape; p++)
          for (int q = 0; q < numberNodes; q++)
            Shape[p][q][count] = shp[p][q];
        dvol[count] = wg[count] * xsj;
        count++;
      }
    }
  }
  }

  for (int i = 0; i < numberGauss; i++) {
    for (int p = 0; p < nShape; p++)
      for (int q = 0; q < numberNodes; q++)
        shp[p][q] = Shape[p][q][i];

    momentum.Zero();
    for (int j = 0; j < numberNodes; j++)
      momentum.addVector(1.0, nodePointers[j]->getTrialAccel(), shp[massIndex][j]);

    rho = materialPointers[i]->getRho();
    momentum *= rho;

    int jj = 0;
    for (int j = 0; j < numberNodes; j++) {
      temp = shp[massIndex][j] * dvol[i];

      if (massType == 1)                  // Ladruno (WP-139): lumped -- see after the GP loop
        mL[j] += temp * rho;
      else
        for (int p = 0; p < ndf; p++)
          resid(jj + p) += (temp * momentum(p));

      if (tangFlag == 1) {
        temp *= rho;
        int kk = 0;
        for (int k = 0; k < numberNodes; k++) {
          if (massType == 0) {
            massJK = temp * shp[massIndex][k];
            for (int p = 0; p < ndf; p++)
              mass(jj + p, kk + p) += massJK;
          } else {
            if (j == k) {
              massJK = temp;
              for (int p = 0; p < ndf; p++)
                mass(jj + p, kk + p) += massJK;
            }
          }
          kk += ndf;
        }
      }
      jj += ndf;
    }
  }

  // Ladruno (WP-139): under -lumped the inertia RESIDUAL uses the same row-sum
  // lumped mass as getMass() (the Newton tangent, alphaM Rayleigh, the ground
  // load). It used the CONSISTENT mass (inherited from upstream Brick), so
  // implicit dynamics integrated a hybrid and Newton converged only linearly.
  // mL[j] accumulates (N_j dV) rho in the same Gauss-point order as the mass
  // diagonal above, so resid gets exactly M_L(c,c) a(c) -- LadrunoBrick20's F-1.
  if (massType == 1) {
    int jj = 0;
    for (int j = 0; j < numberNodes; j++) {
      const Vector &aj = nodePointers[j]->getTrialAccel();
      for (int p = 0; p < ndf; p++)
        resid(jj + p) += mL[j] * aj(p);
      jj += ndf;
    }
  }
}

// True for the centroid-only formulations (ssp, uri+stiffness, uri+viscous):
// the constitutive update runs once on material slot 0; slots 1-7 are output
// mirrors. std/bbar/uri-physical and -geom finite use all 8 GPs.  // Ladruno
bool
LadrunoBrick::isSinglePoint(void) const
{
  if (this->isFinite()) return false;
  if (formulation == Formulation::SSP) return true;
  if (formulation == Formulation::URI && hourglassType != Hourglass::PHYSICAL) return true;
  return false;
}

// Ladruno WP-260f -- the threaded-loop opt-in (Element.h items 1-5, over the
// update, tangent / residual and commit call graphs). The audit is in
// Ladruno_implementation/260f_ladruno_element_threading.md section 2; in short:
//   1. scratch: every mutable class-, file- and function-scope static on those
//      paths is thread_local (stiff / resid / mass / xl, B, the per-formulation
//      work arrays), so each thread fills its own copy and the serial path is
//      bit-identical; per-instance state (Ki, the mass cache, the bulk-viscosity
//      c_d cache, alpha, hgDissipated, uPrevCommit) belongs to one element;
//   2. node state: read only (getCrds / getTrial*); no element writes a node;
//   3. materials: deferred -- every Gauss-point material must answer true;
//   4. opserr: the refusal reporter's budget is an atomic claim and every print
//      reachable from these paths takes LadrunoOutputGuard;
//   5. throw: nothing on these paths throws.
// Refused (serial in place) and why:
//   * -geom corot / finite / hypo: SolidTransformationCorot prints unguarded on
//     its failure paths and the finite / hypo kernels were not in the gate;
//   * a Damping object: Damping is not audited (the stdBrick precedent, WP-192);
//   * the Tier-A damage probe (ssp, uri stiffness, on a material with a
//     "damage" response): damageScale() / evalHgShadows() call the material's
//     getResponse(), outside the material contract, and the shadow copies set
//     ops_TheActiveElement.
bool
LadrunoBrick::ladrunoThreadSafeUpdate(void) const
{
  if (theGeom == 0 || theGeom->getMethodID() != SolidTransformation::METHOD_LINEAR)
    return false;
  if (damageResponse != 0 || hgShadow[0] != 0)
    return false;
  for (int i = 0; i < 8; i++) {
    if (theDamping[i] != 0)
      return false;
    if (materialPointers[i] == 0 || !materialPointers[i]->ladrunoThreadSafeUpdate())
      return false;
  }
  return true;
}

bool
LadrunoBrick::ladrunoThreadSafeForm(void) const
{
  if (!this->ladrunoThreadSafeUpdate())
    return false;
  for (int i = 0; i < 8; i++)
    if (!materialPointers[i]->ladrunoThreadSafeForm())
      return false;
  return true;
}

// Ladruno (ADR-86b): THROTTLED reporter for a material that REFUSED the trial
// strain -- i.e. returned LADRUNO_MATERIAL_REFUSED, and only that. A failed state determination happens at every Gauss point of every
// element the analysis is currently probing, inside a Newton iteration, inside a
// load step -- and the whole POINT of returning failure is that the analysis then
// retries with a smaller step, so the same failure recurs by design. An
// unthrottled line here would bury the material's own (already throttled)
// diagnostic under its own noise. Same PROCESS-budget shape as the
// ManzariDafalias clamp notices: first 10 events print, then one suppression
// notice, then silence -- 11 lines for a mesh of any size.
// THREAD SAFETY (Ladruno WP-260f): update() runs on the threaded element loop
// (WP-107 / WP-192), so the budget is an exact atomic CLAIM, the LadrunoConcrete3D
// pattern (WP-259 section 2.1): event k prints when k < 10, and the event that
// takes the 10th slot also prints the suppression line, under the same output
// guard. Serially that is the old sequence line for line; under threads exactly
// 10 events print (which 10 depends on the schedule) and none overshoots. The
// claim saturates, so the counter never wraps. It feeds nothing but opserr.
static void
ladrunoBrickReportTrialStrainFailure(int eleTag, const char *where, int gp)
{
  static std::atomic<int> budget(0);                                // Ladruno WP-260f
  int k = budget.load(std::memory_order_relaxed);
  do {
    if (k >= 10)
      return;
  } while (!budget.compare_exchange_weak(k, k + 1, std::memory_order_relaxed));
  LadrunoOutputGuard guard;                                         // Ladruno WP-260f
  opserr << "WARNING LadrunoBrick::update - element " << eleTag
         << ": the material REFUSED the trial strain at " << where;
  if (gp >= 0)
    opserr << " (Gauss point " << gp << ")";
  opserr << ". Failing the step so the analysis can cut it; the committed state"
            " is unchanged." << endln;
  if (k + 1 == 10)
    opserr << "WARNING LadrunoBrick: further trial-strain refusal reports"
              " suppressed (budget 10 per process)." << endln;
}

//update — seam 1 (kinematics ledger): set the material trial strain
int
LadrunoBrick::update(void)
{
  if (this->isFinite())          // -geom finite (v3): F-driven, updated-Lagrangian
    return this->updateFinite();

  if (this->isHypo())            // -geom hypo (v4, ADR 79): rate-form UL
    return this->updateHypo();

  // eas (true Simo-Rifai): set the 8 material trial states here (the standard
  // update() contract). formEAStrue(0,...) solves the enhanced parameters alpha by
  // an inner Newton and strains each GP to B*u + M*alpha, so commitState captures
  // the correct converged state under ANY algorithm — including a single-pass
  // 'Linear' step, where no force/tangent form runs at the final u. (The residual
  // it also assembles is harmless; getResistingForce recomputes it.)  // Ladruno
  // Propagate failure (rejected trial strain, non-converged inner Newton, or a
  // singular Kaa) like the other formulations' update() paths do via
  // setTrialStrain's own return code -- lets the analysis algorithm see the
  // failure and retry/step-cut instead of silently accepting an inconsistent
  // state.  // Ladruno
  if (formulation == Formulation::EAS)
    return formEAStrue(0, false);

  if (formulation == Formulation::SSP) {
    if (sspBnot == 0) buildSSP();   // safety (normally built in setDomain)
    computeBasis();
    const Vector &uCore = this->computeLocalDisp();   // identity for linear
    static thread_local Vector strainE(6);
    strainE.addMatrixVector(0.0, *sspBnot, uCore, 1.0);   // strain = Bnot * u
    // Single integration point: evaluate ONLY material slot 0 (the centroid).
    // formSSP reads only slot 0; slots 1-7 are output mirrors (getResponse /
    // setResponse map per-GP queries to slot 0 via isSinglePoint()) so we avoid
    // 7 redundant return maps per element — material cost matters for e.g.
    // ASDConcrete3D. See LEDGER/11_brick_asdconcrete_integration §4.  // Ladruno
    // Ladruno (ADR-86b): PROPAGATE a material's REFUSAL. This return code used to
    // be discarded here and at the three sites below, so a material that did not
    // integrate the increment -- LadrunoSANISAND past its -maxSubsteps cap --
    // reached the analysis as a SUCCESSFUL state determination. That is the
    // mechanism ADR-90 GATE U ran into from the other end: the integrator never
    // failed, so 0 of 80 pinned subdivisions were ever used while single steps
    // ran for 34 minutes.
    //
    // ONLY the exact sentinel, NOT any `< 0`. `ASDConcrete3DMaterial` returns a
    // negative code to mean "an inner iteration missed, here is my best state",
    // and the fork's own rule (ADR-33/34, LEDGER_quirks) is that such a code must
    // not fail the step. MEASURED: a blanket `< 0` here killed
    // test_ladrunoBrick_asdconcrete_bend.py's two mesh-objectivity gates at load
    // factor 605, on a run green for months. See SRC/material/LadrunoMaterialStatus.h.
    // (updateHypo()/updateFinite() keep their pre-existing `< 0` tests -- those
    // are not changed by ADR-86b.)
    if (materialPointers[0]->setTrialStrain(strainE) == LADRUNO_MATERIAL_REFUSED) {
      ladrunoBrickReportTrialStrainFailure(this->getTag(), "the SSP centroid", -1);
      return -1;
    }
    // Ladruno (C3a): trial shadow omega -- once the shadows have damaged, and only while it can
    // still change s (1 - omega > floor); at the floor s is floor either way (bit-identical, cheaper).
    if (hgShadow[0] != 0 && hgOmegaShadow > 0.0 && 1.0 - hgOmegaShadow > hgFloor)
      hgOmegaTrial = this->evalHgShadows(false);
    return 0;
  }

  if (formulation == Formulation::URI) {
    computeBasis();
    const Vector &uCore = this->computeLocalDisp();   // seam 0+2 (identity for linear)

    if (hourglassType == Hourglass::PHYSICAL) {
      // physical: assumed-strain at the full 2x2x2 rule, one material per GP.
      double gp0[3] = {0.0, 0.0, 0.0};
      double detJ0;
      static thread_local double shpC[4][8];
      shp3d(gp0, detJ0, shpC, xl);
      double bC[3][8];
      for (int i = 0; i < 3; i++)
        for (int I = 0; I < 8; I++)
          bC[i][I] = shpC[i][I];
      double gamma[4][8];
      computeGammaHourglass(bC, gamma, 0.125);

      static thread_local double Bbar[8][6][3];
      static thread_local Vector strainG(6);
      int gpIdx = 0;
      // Ladruno (ADR-86b): DO NOT return from inside this loop. Bailing out early
      // leaves the remaining Gauss points holding the PREVIOUS iteration's trial
      // strain, so a later getStress()/getTangent() -- and, on any path that does
      // not honour the failure, the assembled residual -- mixes two configurations.
      // Set every point's trial strain, remember the refusal, report it ONCE, and
      // fail after the loop.
      bool refused = false;
      for (int gi = 0; gi < 2; gi++)
        for (int gj = 0; gj < 2; gj++)
          for (int gk = 0; gk < 2; gk++) {
            double gp[3] = {sg[gi], sg[gj], sg[gk]};
            assumedStrainB(gp, gamma, bC, Bbar);
            strainG.Zero();
            for (int J = 0; J < 8; J++) {        // uCore = localized (core-frame) disp
              for (int r = 0; r < 6; r++)
                for (int c = 0; c < 3; c++)
                  strainG(r) += Bbar[J][r][c] * uCore(3 * J + c);
            }
            if (materialPointers[gpIdx]->setTrialStrain(strainG)
                  == LADRUNO_MATERIAL_REFUSED) {                          // Ladruno (ADR-86b)
              if (!refused)
                ladrunoBrickReportTrialStrainFailure(this->getTag(),
                                                     "the URI/physical rule", gpIdx);
              refused = true;
            }
            gpIdx++;
          }
      if (refused)                                                  // Ladruno (ADR-86b)
        return -1;
      return 0;
    }

    // uri (perturbation hourglass): single centroid integration point. Evaluate
    // ONLY material slot 0; formUri reads only slot 0 and slots 1-7 are output
    // mirrors (isSinglePoint()) — avoids 7 redundant return maps.  // Ladruno
    double gp[3] = {0.0, 0.0, 0.0};
    double detJ;
    static thread_local double shpC[4][8];
    shp3d(gp, detJ, shpC, xl);

    static thread_local Vector strainC(6);
    static thread_local Matrix Bc(6, 3);
    static thread_local Vector ulj(3);
    strainC.Zero();
    for (int J = 0; J < 8; J++) {
      Bc = computeB(J, shpC);
      ulj(0) = uCore(3 * J); ulj(1) = uCore(3 * J + 1); ulj(2) = uCore(3 * J + 2);
      strainC.addMatrixVector(1.0, Bc, ulj, 1.0);
    }
    if (materialPointers[0]->setTrialStrain(strainC)
          == LADRUNO_MATERIAL_REFUSED) {                                  // Ladruno (ADR-86b)
      ladrunoBrickReportTrialStrainFailure(this->getTag(), "the URI centroid", -1);
      return -1;
    }
    // Ladruno (C3a): trial shadow omega -- once the shadows have damaged, and only while it can
    // still change s (1 - omega > floor); at the floor s is floor either way (bit-identical, cheaper).
    if (hgShadow[0] != 0 && hgOmegaShadow > 0.0 && 1.0 - hgOmegaShadow > hgFloor)
      hgOmegaTrial = this->evalHgShadows(false);
    return 0;
  }

  static const int ndf = 3;
  static const int nstress = 6;
  static const int numberNodes = 8;
  static const int numberGauss = 8;
  static const int nShape = 4;

  double xsj;
  double volume = 0.0;
  static thread_local double dvol[numberGauss];
  static thread_local double gaussPoint[3];
  static thread_local Vector strain(nstress);
  static thread_local double shp[nShape][numberNodes];
  static thread_local double Shape[nShape][numberNodes][numberGauss];
  static thread_local double shpBar[nShape][numberNodes];
  static thread_local Matrix BJ(nstress, ndf);

  const bool useBbar = (formulation == Formulation::BBAR);

  {
  OPS_PROFILE_SCOPE_DEEP("brick.geo");   // Ladruno (ADR-68 T3 drill): geometry recompute share, deep-gated
  computeBasis();

  int count = 0;
  for (int i = 0; i < 2; i++) {
    for (int j = 0; j < 2; j++) {
      for (int k = 0; k < 2; k++) {
        gaussPoint[0] = sg[i]; gaussPoint[1] = sg[j]; gaussPoint[2] = sg[k];
        shp3d(gaussPoint, xsj, shp, xl);
        for (int p = 0; p < nShape; p++)
          for (int q = 0; q < numberNodes; q++)
            Shape[p][q][count] = shp[p][q];
        dvol[count] = wg[count] * xsj;
        volume += dvol[count];
        count++;
      }
    }
  }

  if (useBbar)
    computeShapeBar(shpBar, Shape, dvol, volume);
  }

  const Vector &uCore = this->computeLocalDisp();   // seam 0+2 (identity for linear)
  static thread_local Vector ulj(3);

  // Ladruno (ADR-86b): see the note in the URI branch above -- every Gauss point
  // gets its trial strain set before the element reports failure, so no point is
  // ever left holding the previous iteration's state.
  bool refused = false;

  for (int i = 0; i < numberGauss; i++) {
    for (int p = 0; p < nShape; p++)
      for (int q = 0; q < numberNodes; q++)
        shp[p][q] = Shape[p][q][i];

    strain.Zero();

    for (int j = 0; j < numberNodes; j++) {
      BJ = useBbar ? computeBbar(j, shp, shpBar) : computeB(j, shp);
      ulj(0) = uCore(3 * j); ulj(1) = uCore(3 * j + 1); ulj(2) = uCore(3 * j + 2);
      strain.addMatrixVector(1.0, BJ, ulj, 1.0);
    }

    if (materialPointers[i]->setTrialStrain(strain)
          == LADRUNO_MATERIAL_REFUSED) {                                  // Ladruno (ADR-86b)
      if (!refused)
        ladrunoBrickReportTrialStrainFailure(this->getTag(),
                                             "the std/b-bar 2x2x2 rule", i);
      refused = true;
    }
  }

  if (refused)                                                            // Ladruno (ADR-86b)
    return -1;

  return 0;
}

//form residual and tangent
void  LadrunoBrick::formResidAndTangent(int tang_flag)
{
  if (this->isFinite()) {        // -geom finite (v3): updated-Lagrangian assembly
    this->formResidAndTangentFinite(tang_flag);
    return;
  }

  if (this->isHypo()) {          // -geom hypo (v4, ADR 79): rate-form UL assembly
    this->formResidAndTangentHypo(tang_flag);
    return;
  }

  if (formulation == Formulation::URI) {
    if (hourglassType == Hourglass::PHYSICAL)
      formPhysical(tang_flag, false);
    else
      formUri(tang_flag, false);
    return;
  }

  if (formulation == Formulation::SSP) {
    formSSP(tang_flag, false);
    return;
  }

  if (formulation == Formulation::EAS) {
    formEAStrue(tang_flag, false);
    return;
  }

  static const int ndf = 3;
  static const int nstress = 6;
  static const int numberNodes = 8;
  static const int numberGauss = 8;
  static const int nShape = 4;

  double xsj;
  double volume = 0.0;
  // WP-260f (serial cost, timing job 15274: elem.tangent +61%, elem.residual +25%
  // at 1 thread): the per-thread scratch is taken ONCE per call. Every use of a
  // dynamically initialised thread_local goes through its init guard and a TLS
  // lookup, and the J x K loop below uses this scratch about 44 times per pass.
  // The plain arrays are written in full before they are read, so they live on
  // the stack (private to the thread, no lookup); the Matrix/Vector scratch stays
  // thread_local (a stack Matrix allocates) and is reached through a reference.
  // Same storage, same operations, same order: results are bit-identical.
  double dvol[numberGauss];
  double gaussPoint[3];
  double shp[nShape][numberNodes];
  double Shape[nShape][numberNodes][numberGauss];
  double shpBar[nShape][numberNodes];
  static thread_local Vector tlResidJ(ndf);
  static thread_local Vector tlBodyForce(numberNodes * ndf);   // external (global-frame) body load
  static thread_local Matrix tlStiffJK(ndf, ndf);
  static thread_local Vector tlStress(nstress);
  static thread_local Vector tlDampingStress(nstress);
  static thread_local Matrix tlDd(nstress, nstress);
  static thread_local Matrix tlBJ(nstress, ndf);
  static thread_local Matrix tlBJtran(ndf, nstress);
  static thread_local Matrix tlBK(nstress, ndf);
  static thread_local Matrix tlBJtranD(ndf, nstress);
  static thread_local Vector tlDForce(ndf);                    // damping force (element damping only)
  Vector &residJ = tlResidJ;
  Vector &bodyForce = tlBodyForce;
  Matrix &stiffJK = tlStiffJK;
  Vector &stress = tlStress;
  Vector &dampingStress = tlDampingStress;
  Matrix &dd = tlDd;
  Matrix &BJ = tlBJ;
  Matrix &BJtran = tlBJtran;
  Matrix &BK = tlBK;
  Matrix &BJtranD = tlBJtranD;
  Matrix &stiff = LadrunoBrick::stiff;   // the class's per-thread buffers (qualified:
  Vector &resid = LadrunoBrick::resid;   // the local names shadow the members)

  const bool useBbar = (formulation == Formulation::BBAR);

  stiff.Zero();
  resid.Zero();
  bodyForce.Zero();

  {
  OPS_PROFILE_SCOPE_DEEP("brick.geo");   // Ladruno (ADR-68 T3 drill): geometry recompute share, deep-gated
  computeBasis();

  int count = 0;
  for (int i = 0; i < 2; i++) {
    for (int j = 0; j < 2; j++) {
      for (int k = 0; k < 2; k++) {
        gaussPoint[0] = sg[i]; gaussPoint[1] = sg[j]; gaussPoint[2] = sg[k];
        shp3d(gaussPoint, xsj, shp, xl);
        for (int p = 0; p < nShape; p++)
          for (int q = 0; q < numberNodes; q++)
            Shape[p][q][count] = shp[p][q];
        dvol[count] = wg[count] * xsj;
        volume += dvol[count];
        count++;
      }
    }
  }

  if (useBbar)
    computeShapeBar(shpBar, Shape, dvol, volume);
  }

  // Ladruno (W2-E1): explicit bulk viscosity is active ONLY for -geom linear -- it
  // contracts global-frame nodal velocities against reference-frame shape gradients,
  // consistent only when the core frame == global (linear). For corot/finite the
  // coeffs are stripped at parse (OPS_LadrunoBrick); this is the belt-and-suspenders
  // runtime guard. L_e is element-constant -> hoisted out of the Gauss loop.
  const bool bvActive = (bulkVisc_b1 > 0.0 || bulkVisc_b2 > 0.0)
                        && theGeom != 0
                        && theGeom->getMethodID() == SolidTransformation::METHOD_LINEAR;
  const double bvLe = bvActive ? pow(volume, 1.0 / 3.0) : 0.0;

  for (int i = 0; i < numberGauss; i++) {
    for (int p = 0; p < nShape; p++)
      for (int q = 0; q < numberNodes; q++)
        shp[p][q] = Shape[p][q][i];

    stress = materialPointers[i]->getStress();

    if (theDamping[i]) {
      theDamping[i]->update(stress);
      dampingStress = theDamping[i]->getDampingForce();
      dampingStress *= dvol[i];
    }

    // Ladruno (W2-E1, ADR-52): EXPLICIT BULK VISCOSITY. A viscous volumetric
    // (artificial-pressure) stress s = c_bulk * edotV added to the normal stress
    // components, feeding the RESISTING FORCE only -- the reported stress
    // (getResponse "stresses", responseID==3) queries the material directly and is
    // unaffected, since `stress` here is a local copy. Off (bvActive false: b1=b2=0
    // OR not -geom linear) the block is skipped, so the default path is bit-identical.
    //   linear  (b1): c = b1*rho*c_d*L_e          -> damps ringing (both signs)
    //   quad    (b2): c += b2^2*rho*L_e^2*|edotV|  -> shock smearing (compression only)
    // c_d from the INITIAL (elastic) tangent so the artificial wave speed does not
    // drift as the material yields (Abaqus uses the elastic dilatational speed).
    // L_e=vol^(1/3) is the geometric-mean edge length (a proxy; it overestimates the
    // controlling dimension on sliver/high-aspect elements). edotV=trace(D).
    if (bvActive) {
      double edotV = 0.0;                       // volumetric strain rate, trace(D)
      for (int q = 0; q < numberNodes; q++) {
        const Vector &vq = nodePointers[q]->getTrialVel();
        edotV += shp[0][q]*vq(0) + shp[1][q]*vq(1) + shp[2][q]*vq(2);
      }
      if (edotV != 0.0) {
        double rhoBV = materialPointers[i]->getRho();
        if (rhoBV > 0.0) {
          // Ladruno (WP-260b): cache elastic dilatational speed c_d per GP ONLY for
          // materials with guaranteed constant getInitialTangent() (excludes stress/
          // stage-dependent soils such as LadrunoHS, PDMY*, SANISAND, and wrappers),
          // guarded by rho and disabled on setParameter() (0-ULP G-BYTE).
          const bool canCacheCd =
              !bvCdCacheDisabled && LadrunoShell::hasConstantInitialTangent(materialPointers[i]);
          double cd;
          if (canCacheCd && bvCdValid[i] && bvRhoCache[i] == rhoBV) {
            cd = bvCdCache[i];
          } else {
            const Matrix &ddBV = materialPointers[i]->getInitialTangent();
            cd = sqrt(fabs(ddBV(0,0)) / rhoBV);             // elastic dilatational speed
            if (canCacheCd) {
              bvCdCache[i]  = cd;
              bvRhoCache[i] = rhoBV;
              bvCdValid[i]  = true;
            }
          }
          double cbulk = bulkVisc_b1 * rhoBV * cd * bvLe;   // linear: both signs
          if (edotV < 0.0)                                  // quadratic: compression only
            cbulk += bulkVisc_b2 * bulkVisc_b2 * rhoBV * bvLe * bvLe * (-edotV);
          double svisc = cbulk * edotV;                     // dissipative: s*edotV = c*edotV^2 >= 0
          for (int p = 0; p < 3; p++)                       // normal comps (xx,yy,zz)
            stress(p) += svisc;
        }
      }
    }

    stress *= dvol[i];

    if (tang_flag == 1) {
      dd = materialPointers[i]->getTangent();
      if (theDamping[i]) dd *= theDamping[i]->getStiffnessMultiplier();
      dd *= dvol[i];
    }

    int jj = 0;
    for (int j = 0; j < numberNodes; j++) {
      BJ = useBbar ? computeBbar(j, shp, shpBar) : computeB(j, shp);

      for (int p = 0; p < ndf; p++)
        for (int q = 0; q < nstress; q++)
          BJtran(p, q) = BJ(q, p);

      //residual: B^T * sigma
      residJ.addMatrixVector(0.0, BJtran, stress, 1.0);

      if (theDamping[i]) {
        Vector &dForce = tlDForce;
        dForce.addMatrixVector(0.0, BJtran, dampingStress, 1.0);
        residJ += dForce;
      }

      for (int p = 0; p < ndf; p++) {
        resid(jj + p) += residJ(p);
        // external body/self-weight load is a GLOBAL-frame dead load: accumulate it
        // OUT of the core force so globalizeForce (corot) rotates only the internal
        // force. Added back unrotated, in the global frame, after globalize.  // Ladruno (COROT-1)
        if (applyLoad == 0)
          bodyForce(jj + p) -= dvol[i] * b[p] * shp[3][j];
        else
          bodyForce(jj + p) -= dvol[i] * appliedB[p] * shp[3][j];
      }

      if (tang_flag == 1) {
        BJtranD.addMatrixProduct(0.0, BJtran, dd, 1.0);
        int kk = 0;
        for (int k = 0; k < numberNodes; k++) {
          BK = useBbar ? computeBbar(k, shp, shpBar) : computeB(k, shp);
          stiffJK.addMatrixProduct(0.0, BJtranD, BK, 1.0);
          for (int p = 0; p < ndf; p++)
            for (int q = 0; q < ndf; q++)
              stiff(jj + p, kk + q) += stiffJK(p, q);
          kk += ndf;
        }
      }
      jj += ndf;
    }
  }

  // seam 3: globalize the core-frame f/K back to global DOFs, adding K_geo.
  // identity for -geom linear (fGlobal=fCore, kGlobal=kCore, K_geo=0).  // Ladruno
  if (tang_flag == 1)
    theGeom->globalizeStiff(stiff, resid, stiff);
  theGeom->globalizeForce(resid, resid);
  resid += bodyForce;            // global-frame body load, added AFTER globalize  // Ladruno (COROT-1)
}

//compute local nodal coordinates
void   LadrunoBrick::computeBasis(void)
{
  for (int i = 0; i < 8; i++) {
    const Vector &coorI = nodePointers[i]->getCrds();
    xl[0][i] = coorI(0);
    xl[1][i] = coorI(1);
    xl[2][i] = coorI(2);
  }
}

//----------------------------------------------------------------------
// Seam 0+2 (geometry method): refresh theGeom from the current geometry and
// return the localized (core-frame) 24-dof trial displacement.
//   * theGeom->update() is the one-shot per-evaluation refresh (linear: no-op;
//     corot/finite: build the frame / deformation gradient from ref+cur coords).
//   * theGeom->localizeDisp() strips the rigid rotation (linear: identity, so
//     uCore == uGlobal and the strain below is bit-for-bit the direct kernel).
//----------------------------------------------------------------------
const Vector &
LadrunoBrick::computeLocalDisp(void)
{
  static thread_local Matrix refCrds(8, 3), curCrds(8, 3);
  static thread_local Vector uGlobal(24), uCore(24);

  for (int i = 0; i < 8; i++) {
    const Vector &X = nodePointers[i]->getCrds();
    const Vector &u = nodePointers[i]->getTrialDisp();
    for (int d = 0; d < 3; d++) {
      refCrds(i, d) = X(d);
      curCrds(i, d) = X(d) + u(d);
      uGlobal(3 * i + d) = u(d);
    }
  }

  theGeom->update(8, refCrds, curCrds);
  theGeom->localizeDisp(uGlobal, uCore);
  return uCore;
}

//======================================================================
// -geom finite (v3): updated-Lagrangian finite-strain path.
//
// The material is a FiniteStrainNDMaterial driven by setTrialF(F): it returns
// the Cauchy stress σ (getStress) and the spatial CONSTITUTIVE modulus c
// (getTangent). Per the LOCKED seam-3 contract the element owns the geometric
// stiffness, so the element forms the FULL consistent tangent on the current
// configuration:
//     f = ∫ Bᵀ σ dv ,   K = ∫ Bᵀ c B dv + ∫ Gᵀ Σ G dv ,   dv = J dV
// with spatial gradients ∂Nₐ/∂xⱼ = Σ_k (∂Nₐ/∂X_k)(F⁻¹)_kj and the geometric
// (initial-stress) term Σ built from σ.
//======================================================================
bool
LadrunoBrick::isFinite(void) const
{
  return theGeom != 0 &&
         theGeom->getStrainMeasure() ==
           SolidTransformation::StrainMeasure::DeformationGradient;
}

// F (row-major [9]) from reference shape gradients shpRef[i][a]=∂Nₐ/∂Xᵢ and the
// nodal trial displacements: F_iJ = δ_iJ + Σ_a u_a[i] ∂N_a/∂X_J. Returns det F.
double
LadrunoBrick::deformationGradient(const double shpRef[4][8], double F[9])
{
  for (int i = 0; i < 9; i++) F[i] = 0.0;
  F[0] = F[4] = F[8] = 1.0;
  for (int a = 0; a < 8; a++) {
    const Vector &ua = nodePointers[a]->getTrialDisp();
    for (int i = 0; i < 3; i++)
      for (int J = 0; J < 3; J++)
        F[3 * i + J] += ua(i) * shpRef[J][a];
  }
  return F[0]*(F[4]*F[8]-F[5]*F[7]) - F[1]*(F[3]*F[8]-F[5]*F[6])
       + F[2]*(F[3]*F[7]-F[4]*F[6]);
}

// Inverse of a row-major 3×3 via adjugate/det. Returns det F; fills Finv (row-
// major), zero-filled if |det| underflows to 0. Shared by the finite/F-bar GP
// and centroid spatial-gradient pushes (one source of truth for the 9-term
// adjugate, which is exactly the kind of formula that drifts under copy-paste).
static double
invert3x3(const double F[9], double Finv[9])
{
  double det = F[0]*(F[4]*F[8]-F[5]*F[7]) - F[1]*(F[3]*F[8]-F[5]*F[6])
             + F[2]*(F[3]*F[7]-F[4]*F[6]);
  double id = (det != 0.0) ? 1.0 / det : 0.0;
  Finv[0] =  (F[4]*F[8]-F[5]*F[7])*id;  Finv[1] = -(F[1]*F[8]-F[2]*F[7])*id;
  Finv[2] =  (F[1]*F[5]-F[2]*F[4])*id;  Finv[3] = -(F[3]*F[8]-F[5]*F[6])*id;
  Finv[4] =  (F[0]*F[8]-F[2]*F[6])*id;  Finv[5] = -(F[0]*F[5]-F[2]*F[3])*id;
  Finv[6] =  (F[3]*F[7]-F[4]*F[6])*id;  Finv[7] = -(F[0]*F[7]-F[1]*F[6])*id;
  Finv[8] =  (F[0]*F[4]-F[1]*F[3])*id;
  return det;
}

// F-bar centroid data (bbar + finite). Assumes computeBasis() has set xl.
// Returns J0 = det F0, F0 = deformation gradient at the element centroid
// (ξ=0), per dSNPO eq 15.5. If G0 != 0, also fills the centroid spatial gradient
// operator G0[k][b] = ∂N_b/∂x_k|_centroid (from F0⁻¹) for the eq 15.10 coupling.
double
LadrunoBrick::centroidFbar(double (*G0)[8])
{
  static thread_local double shp0[4][8];
  double detJ0c;
  double pt0[3] = { 0.0, 0.0, 0.0 };
  shp3d(pt0, detJ0c, shp0, xl);            // shp0[0..2][a] = ∂Nₐ/∂X at the centroid

  double F0[9];
  double J0 = deformationGradient(shp0, F0);

  if (G0 != 0) {
    double Fi[9];
    invert3x3(F0, Fi);                       // F0⁻¹ (row-major)
    for (int b = 0; b < 8; b++)
      for (int kk = 0; kk < 3; kk++) {
        double s = 0.0;
        for (int m = 0; m < 3; m++)
          s += shp0[m][b] * Fi[3 * m + kk];      // ∂N_b/∂x_kk at the centroid
        G0[kk][b] = s;
      }
  }
  return J0;
}

// update — finite: per GP compute F and drive the material via setTrialF(F).
// bbar + finite = F-bar: drive the material with Fbar = (J0/J)^(1/3) F (dSNPO
// eq 15.5) so every GP shares the centroid dilatation J0 (volumetric-locking
// cure); std finite uses F directly.
int
LadrunoBrick::updateFinite(void)
{
  computeBasis();                          // xl = reference nodal coordinates

  static thread_local double shp[4][8];
  static thread_local Matrix Fm(3, 3);
  double detJ0;

  const bool useFbar = (formulation == Formulation::BBAR);
  double J0 = 1.0;
  if (useFbar) {
    J0 = this->centroidFbar();             // det F0 at the centroid
    if (J0 <= 0.0) {
      opserr << "LadrunoBrick::updateFinite - non-positive centroid det F0 = "
             << J0 << " (element " << this->getTag() << ", F-bar)\n";
      return -1;
    }
  }

  int gp = 0;
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++) {
        double pt[3] = { sg[i], sg[j], sg[k] };
        shp3d(pt, detJ0, shp, xl);         // shp[0..2][a] = ∂Nₐ/∂X
        double F[9];
        double J = deformationGradient(shp, F);
        if (useFbar) {
          if (J <= 0.0) {
            opserr << "LadrunoBrick::updateFinite - non-positive det F = " << J
                   << " at GP " << gp << " (element " << this->getTag()
                   << ", F-bar)\n";
            return -1;
          }
          double s = pow(J0 / J, 1.0 / 3.0);     // Fbar = (J0/J)^(1/3) F
          for (int n = 0; n < 9; n++) F[n] *= s;
        }
        for (int r = 0; r < 3; r++)
          for (int c = 0; c < 3; c++)
            Fm(r, c) = F[3 * r + c];

        FiniteStrainNDMaterial *fsm =
          dynamic_cast<FiniteStrainNDMaterial *>(materialPointers[gp]);
        if (fsm == 0) {
          opserr << "LadrunoBrick::updateFinite - material at GP " << gp
                 << " is not a FiniteStrainNDMaterial (element " << this->getTag()
                 << ")\n";
          return -1;
        }
        // Ladruno (ADR-86b): deliberately still a blanket `< 0`, unlike the
        // setTrialStrain paths above. `setTrialF` is a DIFFERENT interface
        // (FiniteStrainNDMaterial), no material on it returns an advisory negative,
        // and LADRUNO_MATERIAL_REFUSED is defined for the setTrialStrain contract.
        // Narrowing this one would be a change with no defect behind it.
        if (fsm->setTrialF(Fm) < 0) {
          opserr << "LadrunoBrick::updateFinite - setTrialF failed at GP " << gp
                 << " (element " << this->getTag() << ", det F<=0?)\n";
          return -1;
        }
        gp++;
      }
  return 0;
}

// formResidAndTangentFinite — updated-Lagrangian assembly.
//
//   f_{a,i} = ∫ σ_ij ∂Nₐ/∂x_j dv                         (current config, dv=J dV)
//   K_{(a,i)(b,k)} = ∫ (∂Nₐ/∂x_j) a_ijkl (∂N_b/∂x_l) dv
//
// with the FULL 4th-order spatial consistent tangent (dSNPO eq.14.99)
//   a_ijkl = c_ijkl − σ_il δ_jk ,
// where c_ijkl = (1/2J)[D:L:B]_ijkl is the material's getTangent() (returned as
// the minor-symmetric 6×6 we expand via ladrunoVI) and the −σ_il δ_jk term is
// the element-owned geometric/initial-stress contribution (the LOCKED seam-3
// contract). The geometric term is NON-minor-symmetric, so it must enter the
// full-gradient contraction above — it is NOT the conventional ∫ Gᵀ Σ G alone,
// and using c without it gives a non-symmetric, wrong tangent.
void
LadrunoBrick::formResidAndTangentFinite(int tang_flag)
{
  static const int numberNodes = 8;

  stiff.Zero();
  resid.Zero();
  computeBasis();                          // reference coordinates

  static thread_local double shpRef[4][8];              // [0..2]=∂Nₐ/∂X, [3]=Nₐ
  static thread_local double g[3][8];                   // spatial gradients ∂Nₐ/∂x_j
  static thread_local Vector stress(6);

  // F-bar (bbar + finite): the eq 15.10 tangent gains a (generally UNSYMMETRIC)
  // coupling to the element-centroid gradient operator G0. The residual is
  // unchanged — F-bar enters it only through σ̄ (set in updateFinite, eq 15.9 /
  // Remark 15.2). G0 is element-wide; compute it once.  // Ladruno
  const bool useFbar = (formulation == Formulation::BBAR);
  static thread_local double G0[3][8];
  if (useFbar && tang_flag == 1)
    this->centroidFbar(G0);

  int gp = 0;
  for (int gi = 0; gi < 2; gi++)
   for (int gj = 0; gj < 2; gj++)
    for (int gk = 0; gk < 2; gk++) {
      double pt[3] = { sg[gi], sg[gj], sg[gk] };
      double detJ0;
      shp3d(pt, detJ0, shpRef, xl);

      double F[9];
      double J = deformationGradient(shpRef, F);

      double Fi[9];
      invert3x3(F, Fi);                           // F⁻¹ (row-major)

      for (int a = 0; a < numberNodes; a++)
        for (int j = 0; j < 3; j++) {
          double s = 0.0;
          for (int k = 0; k < 3; k++)
            s += shpRef[k][a] * Fi[3 * k + j];      // ∂Nₐ/∂x_j
          g[j][a] = s;
        }

      double dv = J * detJ0;                         // current volume (wg = 1)

      stress = materialPointers[gp]->getStress();    // Cauchy σ (set via setTrialF)
      double sig[3][3];
      sig[0][0]=stress(0); sig[1][1]=stress(1); sig[2][2]=stress(2);
      sig[0][1]=sig[1][0]=stress(3);
      sig[1][2]=sig[2][1]=stress(4);
      sig[2][0]=sig[0][2]=stress(5);

      // residual: f_{a,i} = ∫ σ_ij ∂Nₐ/∂x_j dv  (− body force). Body force uses
      // the REFERENCE volume detJ0 (dead load per reference volume), consistent
      // with the reference-config mass in formInertiaTerms.
      for (int a = 0; a < numberNodes; a++)
        for (int i = 0; i < 3; i++) {
          double fi = 0.0;
          for (int j = 0; j < 3; j++)
            fi += sig[i][j] * g[j][a];
          resid(3 * a + i) += fi * dv;
          if (applyLoad == 0)
            resid(3 * a + i) -= detJ0 * b[i] * shpRef[3][a];
          else
            resid(3 * a + i) -= detJ0 * appliedB[i] * shpRef[3][a];
        }

      if (tang_flag == 1) {
        // FULL 4th-order spatial constitutive modulus c_ijkl (the material's 6×6
        // getTangent is lossy in (k,l); the consistent tangent needs the full
        // tensor — see FiniteStrainNDMaterial.h). Then a_ijkl = c_ijkl − σ_il δ_jk
        // (the −σδ is the element-owned geometric term), contracted with the full
        // nodal gradients.  // Ladruno
        FiniteStrainNDMaterial *fsm =
          dynamic_cast<FiniteStrainNDMaterial *>(materialPointers[gp]);
        static thread_local double cmat[3][3][3][3];
        if (fsm == 0 || fsm->getSpatialTangentTensor(cmat) != 0) {
          opserr << "LadrunoBrick::formResidAndTangentFinite - material at GP " << gp
                 << " did not provide a full spatial tangent (getSpatialTangentTensor); "
                    "element " << this->getTag() << "\n";
          return;
        }
        double a4[3][3][3][3];
        for (int i = 0; i < 3; i++)
          for (int j = 0; j < 3; j++)
            for (int k = 0; k < 3; k++)
              for (int l = 0; l < 3; l++)
                a4[i][j][k][l] = cmat[i][j][k][l]
                               - sig[i][l] * (j == k ? 1.0 : 0.0);

        for (int a = 0; a < numberNodes; a++)
          for (int bn = 0; bn < numberNodes; bn++)
            for (int i = 0; i < 3; i++)
              for (int k = 0; k < 3; k++) {
                double s = 0.0;
                for (int j = 0; j < 3; j++)
                  for (int l = 0; l < 3; l++)
                    s += g[j][a] * a4[i][j][k][l] * g[l][bn];
                stiff(3 * a + i, 3 * bn + k) += s * dv;
              }

        // F-bar additional (generally UNSYMMETRIC) stiffness, dSNPO eq 15.10:
        //   K_{(a,i)(b,k)} += ∫ (Σ_j g[j][a] q_ij)(G0[k][b] − g[k][b]) dv,
        // with q the matrix form of the eq 15.11 tensor evaluated at F=F̄,
        //   q_ij = (1/3) a_ijpp − (2/3) σ̄_ij ,
        // using the SAME a4 = c̄ − σ̄δ modulus as the standard term above (NOT the
        // material part c̄ alone). (G0 − g) is the centroid-minus-GP gradient: the
        // term vanishes when G0 = g, collapsing F-bar to the plain-F tangent.  // Ladruno
        if (useFbar) {
          double M[3][3];
          for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
              M[i][j] = (a4[i][j][0][0] + a4[i][j][1][1] + a4[i][j][2][2]) / 3.0
                      - (2.0 / 3.0) * sig[i][j];

          static thread_local double Lfac[8][3];        // Lfac[a][i] = Σ_j g[j][a] q_ij
          for (int a = 0; a < numberNodes; a++)
            for (int i = 0; i < 3; i++) {
              double s = 0.0;
              for (int j = 0; j < 3; j++) s += g[j][a] * M[i][j];
              Lfac[a][i] = s;
            }

          for (int a = 0; a < numberNodes; a++)
            for (int i = 0; i < 3; i++)
              for (int bn = 0; bn < numberNodes; bn++)
                for (int kk = 0; kk < 3; kk++)
                  stiff(3 * a + i, 3 * bn + kk)
                    += Lfac[a][i] * (G0[kk][bn] - g[kk][bn]) * dv;
        }
      }
      gp++;
    }
}

//======================================================================
// -geom hypo (v4, ADR 79) — hypoelastic rate-form updated-Lagrangian.
//
// Large strain with an UNCHANGED small-strain material: per GP the
// Hughes–Winget midpoint objective strain increment is de-rotated into the
// FIXED unrotated (Green–Naghdi) material frame (LadrunoHypoKernel.h),
// accumulated into hypoFeed, and fed via setTrialStrain — the material
// perceives exactly the objective increment relative to its committed state,
// and its whole tensorial internal state (backstress, surface centers) lives
// in that fixed frame, never rotated. Assembly pushes the material stress and
// 6×6 tangent forward with R = polar(F_trial) and integrates on the CURRENT
// configuration:
//     f = ∫ Bᵀσ dv ,   K = ∫ BᵀcB dv + ∫ GᵀΣG dv ,   dv = J dV
// with the standard SYMMETRIC initial-stress term (K_geo)_{(a,i)(b,k)} =
// δ_ik ∫ ∂Nₐ/∂x_j σ_jl ∂N_b/∂x_l dv. The rate-convection terms of the exact
// Green–Naghdi consistent tangent are omitted (O(σ) vs O(C), unsymmetric) —
// the corot v2.0 "residual exact, tangent dominant-term" policy; K stays
// symmetric.
//======================================================================
bool
LadrunoBrick::isHypo(void) const
{
  return theGeom != 0 &&
         theGeom->getMethodID() == SolidTransformation::METHOD_HYPO;
}

// update — hypo: per GP compute the objective increment from the COMMITTED
// (Node::getDisp) and TRIAL (Node::getTrialDisp) displacements, accumulate,
// and drive the material. Every Newton iteration recomputes the trial feed
// from the committed feed — no accumulation-within-iteration hazard.
int
LadrunoBrick::updateHypo(void)
{
  computeBasis();                          // xl = reference nodal coordinates

  static thread_local double shpRef[4][8];              // [0..2]=∂Nₐ/∂X, [3]=Nₐ
  static thread_local double dNdX[24], un[24], u1[24];
  static thread_local Vector strain(6);
  double detJ0;

  for (int a = 0; a < 8; a++) {
    const Vector &ud = nodePointers[a]->getDisp();       // committed
    const Vector &ut = nodePointers[a]->getTrialDisp();  // trial
    for (int i = 0; i < 3; i++) {
      un[a*3 + i] = ud(i);
      u1[a*3 + i] = ut(i);
    }
  }

  int gp = 0;
  // Ladruno (ADR-86b): a material REFUSAL must not exit this loop early -- the
  // remaining Gauss points would keep the previous iteration's trial strain.
  // (A collapsed/inverted configuration below still returns immediately: that is
  // a KINEMATIC failure, the increment itself is undefined, and there is nothing
  // meaningful to feed the remaining points.)
  bool refusedHypo = false;
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++) {
        double pt[3] = { sg[i], sg[j], sg[k] };
        shp3d(pt, detJ0, shpRef, xl);
        for (int a = 0; a < 8; a++)
          for (int J = 0; J < 3; J++)
            dNdX[a*3 + J] = shpRef[J][a];

        double deps[6], R1[9], J1;
        if (!ladruno_hypo::hypoIncrement(8, dNdX, un, u1, deps, R1, J1)) {
          opserr << "LadrunoBrick::updateHypo - collapsed/inverted trial or "
                    "midpoint configuration at GP " << gp << " (element "
                 << this->getTag() << ", det <= 0)\n";
          return -1;
        }

        for (int c = 0; c < 6; c++) {
          hypoFeed[gp][c] = hypoFeedCommit[gp][c] + deps[c];
          strain(c) = hypoFeed[gp][c];
        }
        // Ladruno (ADR-86b): was a blanket `< 0`, which carries the regression
        // class the sentinel exists for. `ASDConcrete3DMaterial` returns
        // EC_IMPLEX_Error_Control = -10 (ASDConcrete3DMaterial.cpp:61, :1681) as a
        // BENIGN IMPL-EX advisory -- "the extrapolation error is large, here is my
        // best state" -- and ADR-33/34's rule is that such a code must not fail the
        // step, because doing so makes softening analyses fragile. Measured on the
        // std/b-bar path: honouring any `< 0` killed two long-green ASDConcrete
        // mesh-objectivity gates at load factor 605. Only the explicit refusal --
        // "the increment was NOT integrated" -- fails the step here too.
        // See SRC/material/LadrunoMaterialStatus.h.
        if (materialPointers[gp]->setTrialStrain(strain)
              == LADRUNO_MATERIAL_REFUSED) {                        // Ladruno (ADR-86b)
          if (!refusedHypo)
            ladrunoBrickReportTrialStrainFailure(this->getTag(),
                                                 "the -geom hypo rate-form rule", gp);
          refusedHypo = true;
        }
        gp++;
      }
  if (refusedHypo)                                                  // Ladruno (ADR-86b)
    return -1;
  return 0;
}

// formResidAndTangentHypo — current-configuration assembly with the
// pushed-forward material response (see the block comment above).
void
LadrunoBrick::formResidAndTangentHypo(int tang_flag)
{
  static const int numberNodes = 8;

  stiff.Zero();
  resid.Zero();
  computeBasis();                          // reference coordinates

  static thread_local double shpRef[4][8];              // [0..2]=∂Nₐ/∂X, [3]=Nₐ
  static thread_local double dNdX[24], u1[24];
  static thread_local double g[3][8];                   // spatial gradients ∂Nₐ/∂x_j

  for (int a = 0; a < 8; a++) {
    const Vector &ut = nodePointers[a]->getTrialDisp();
    for (int i = 0; i < 3; i++)
      u1[a*3 + i] = ut(i);
  }

  int gp = 0;
  for (int gi = 0; gi < 2; gi++)
   for (int gj = 0; gj < 2; gj++)
    for (int gk = 0; gk < 2; gk++) {
      double pt[3] = { sg[gi], sg[gj], sg[gk] };
      double detJ0;
      shp3d(pt, detJ0, shpRef, xl);
      for (int a = 0; a < 8; a++)
        for (int J = 0; J < 3; J++)
          dNdX[a*3 + J] = shpRef[J][a];

      // trial deformation gradient, its rotation, and spatial gradients
      double H1[9], F1[9], Fi[9], R1[9];
      ladruno_hypo::dispGradient(8, dNdX, u1, H1);
      for (int n = 0; n < 9; n++) F1[n] = H1[n];
      F1[0] += 1.0; F1[4] += 1.0; F1[8] += 1.0;
      double J = ladruno_hypo::inv3(F1, Fi);
      if (J <= 0.0 || !ladruno_hypo::polar3(F1, R1)) {
        opserr << "LadrunoBrick::formResidAndTangentHypo - non-positive det F "
                  "at GP " << gp << " (element " << this->getTag() << ")\n";
        return;
      }
      for (int a = 0; a < numberNodes; a++)
        for (int j = 0; j < 3; j++) {
          double s = 0.0;
          for (int k = 0; k < 3; k++)
            s += shpRef[k][a] * Fi[3*k + j];      // ∂Nₐ/∂x_j
          g[j][a] = s;
        }

      double dv = J * detJ0;                       // current volume (wg = 1)

      // push the material (unrotated-frame) Cauchy stress forward: σ = R σ_mat Rᵀ
      const Vector &sMatV = materialPointers[gp]->getStress();
      double sMat[6], sCur[6];
      for (int c = 0; c < 6; c++) sMat[c] = sMatV(c);
      ladruno_hypo::pushStress6(R1, sMat, sCur);
      double sig[3][3];
      sig[0][0]=sCur[0]; sig[1][1]=sCur[1]; sig[2][2]=sCur[2];
      sig[0][1]=sig[1][0]=sCur[3];
      sig[1][2]=sig[2][1]=sCur[4];
      sig[2][0]=sig[0][2]=sCur[5];

      // residual: f_{a,i} = ∫ σ_ij ∂Nₐ/∂x_j dv  (− body force). Body force is a
      // dead load per REFERENCE volume (the finite-lane convention, consistent
      // with the reference-config mass in formInertiaTerms).
      for (int a = 0; a < numberNodes; a++)
        for (int i = 0; i < 3; i++) {
          double fi = 0.0;
          for (int j = 0; j < 3; j++)
            fi += sig[i][j] * g[j][a];
          resid(3*a + i) += fi * dv;
          if (applyLoad == 0)
            resid(3*a + i) -= detJ0 * b[i] * shpRef[3][a];
          else
            resid(3*a + i) -= detJ0 * appliedB[i] * shpRef[3][a];
        }

      if (tang_flag == 1) {
        // material part: push the 6×6 tangent forward (bond rotation, energy-
        // consistent for the engineering-shear Voigt convention) and contract
        // with the spatial B built from g.
        const Matrix &Dm = materialPointers[gp]->getTangent();
        double Dmat[36], Dcur[36];
        for (int r = 0; r < 6; r++)
          for (int c = 0; c < 6; c++)
            Dmat[6*r + c] = Dm(r, c);
        ladruno_hypo::pushTangent6(R1, Dmat, Dcur);

        // K_mat via nodal 6×3 B-blocks: B_a rows {xx,yy,zz,xy,yz,zx} from g.
        // (B(r,i) pattern of computeB, with spatial gradients.)
        static thread_local double Ba[6][3], Bb[6][3], DB[6][3];
        for (int a = 0; a < numberNodes; a++) {
          for (int r = 0; r < 6; r++)
            for (int c = 0; c < 3; c++) Ba[r][c] = 0.0;
          Ba[0][0] = g[0][a]; Ba[1][1] = g[1][a]; Ba[2][2] = g[2][a];
          Ba[3][0] = g[1][a]; Ba[3][1] = g[0][a];
          Ba[4][1] = g[2][a]; Ba[4][2] = g[1][a];
          Ba[5][0] = g[2][a]; Ba[5][2] = g[0][a];

          for (int bn = 0; bn < numberNodes; bn++) {
            for (int r = 0; r < 6; r++)
              for (int c = 0; c < 3; c++) Bb[r][c] = 0.0;
            Bb[0][0] = g[0][bn]; Bb[1][1] = g[1][bn]; Bb[2][2] = g[2][bn];
            Bb[3][0] = g[1][bn]; Bb[3][1] = g[0][bn];
            Bb[4][1] = g[2][bn]; Bb[4][2] = g[1][bn];
            Bb[5][0] = g[2][bn]; Bb[5][2] = g[0][bn];

            for (int r = 0; r < 6; r++)
              for (int c = 0; c < 3; c++) {
                double s = 0.0;
                for (int q = 0; q < 6; q++)
                  s += Dcur[6*r + q] * Bb[q][c];
                DB[r][c] = s;
              }
            for (int i = 0; i < 3; i++)
              for (int k = 0; k < 3; k++) {
                double s = 0.0;
                for (int r = 0; r < 6; r++)
                  s += Ba[r][i] * DB[r][k];
                stiff(3*a + i, 3*bn + k) += s * dv;
              }
          }
        }

        // geometric / initial-stress term: (K_geo)_{(a,i)(b,k)} =
        //   δ_ik · ∂Nₐ/∂x_j σ_jl ∂N_b/∂x_l · dv   (symmetric).
        for (int a = 0; a < numberNodes; a++)
          for (int bn = 0; bn < numberNodes; bn++) {
            double s = 0.0;
            for (int j = 0; j < 3; j++)
              for (int l = 0; l < 3; l++)
                s += g[j][a] * sig[j][l] * g[l][bn];
            s *= dv;
            for (int i = 0; i < 3; i++)
              stiff(3*a + i, 3*bn + i) += s;
          }
      }
      gp++;
    }
}

//compute the standard small-strain B at a node (std / uri / shear rows of bbar)
//
//               | N,1      0     0    |
//   B       =   |   0     N,2    0    |
//               |   0      0     N,3  |   (6x3)
//               | N,2     N,1     0   |
//               |   0     N,3    N,2  |
//               | N,3      0     N,1  |
const Matrix &
LadrunoBrick::computeB(int node, const double shp[4][8])
{
  B(0, 0) = shp[0][node];
  B(1, 1) = shp[1][node];
  B(2, 2) = shp[2][node];

  B(3, 0) = shp[1][node];
  B(3, 1) = shp[0][node];

  B(4, 1) = shp[2][node];
  B(4, 2) = shp[1][node];

  B(5, 0) = shp[2][node];
  B(5, 2) = shp[0][node];

  return B;
}

//compute the mean-dilatation B-bar at a node (bbar formulation).
//Bbar = Bdev + Bvol, with the volumetric part using element-mean gradients.
const Matrix &
LadrunoBrick::computeBbar(int node, const double shp[4][8], const double shpBar[4][8])
{
  // WP-260f (serial cost): take the thread_local once per call. Every use of a
  // dynamically initialised thread_local goes through its guard and TLS lookup;
  // in the B-bar assembly this function runs 72 times per Gauss point. Bdev and
  // BbarVol are written in full before they are read, so they live on the stack.
  static thread_local Matrix tlBbar(6, 3);
  Matrix &Bbar = tlBbar;
  double Bdev[3][3];
  double BbarVol[3][3];
  static const double one3 = 1.0 / 3.0;

  Bbar.Zero();

  //deviatoric
  Bdev[0][0] = 2.0 * shp[0][node];
  Bdev[0][1] =      -shp[1][node];
  Bdev[0][2] =      -shp[2][node];

  Bdev[1][0] =      -shp[0][node];
  Bdev[1][1] = 2.0 * shp[1][node];
  Bdev[1][2] =      -shp[2][node];

  Bdev[2][0] =      -shp[0][node];
  Bdev[2][1] =      -shp[1][node];
  Bdev[2][2] = 2.0 * shp[2][node];

  //volumetric (mean dilatation)
  BbarVol[0][0] = shpBar[0][node];
  BbarVol[0][1] = shpBar[1][node];
  BbarVol[0][2] = shpBar[2][node];

  BbarVol[1][0] = shpBar[0][node];
  BbarVol[1][1] = shpBar[1][node];
  BbarVol[1][2] = shpBar[2][node];

  BbarVol[2][0] = shpBar[0][node];
  BbarVol[2][1] = shpBar[1][node];
  BbarVol[2][2] = shpBar[2][node];

  //extensional terms
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      Bbar(i, j) = one3 * (Bdev[i][j] + BbarVol[i][j]);

  //shear terms
  Bbar(3, 0) = shp[1][node];
  Bbar(3, 1) = shp[0][node];

  Bbar(4, 1) = shp[2][node];
  Bbar(4, 2) = shp[1][node];

  Bbar(5, 0) = shp[2][node];
  Bbar(5, 2) = shp[0][node];

  return Bbar;
}

//----------------------------------------------------------------------
// Flanagan-Belytschko corrected hourglass vectors. gamma is orthogonal to the
// linear displacement field, so hourglass control is consistent (adds exactly
// zero force/stiffness to any rigid-body or constant-strain state -> the patch
// test passes for any kappa). Uses the current nodal coords xl (set by
// computeBasis) and the centroid gradients bC[i][I] = dN_I/dx_i.
//----------------------------------------------------------------------
void
LadrunoBrick::computeGammaHourglass(const double bC[3][8], double gamma[4][8], double beta)
{
  for (int a = 0; a < 4; a++) {
    double hx[3] = {0.0, 0.0, 0.0};
    for (int i = 0; i < 3; i++)
      for (int J = 0; J < 8; J++)
        hx[i] += hg0[a][J] * xl[i][J];

    for (int I = 0; I < 8; I++) {
      double corr = 0.0;
      for (int i = 0; i < 3; i++)
        corr += bC[i][I] * hx[i];
      gamma[a][I] = beta * (hg0[a][I] - corr);
    }
  }
}

//----------------------------------------------------------------------
// uri: 1-point (centroid) reduced integration + Flanagan-Belytschko stiffness
// hourglass control. Assembles stiff (tang_flag==1) and, when
// !useInitialTangent, resid. The single integration point captures the 6
// constant-strain modes; hourglass control restores stiffness to the 12
// otherwise-zero-energy modes.
//----------------------------------------------------------------------
void
LadrunoBrick::formUri(int tang_flag, bool useInitialTangent)
{
  static const int ndf = 3;
  static const int nstress = 6;
  static const int numberNodes = 8;

  computeBasis();

  // centroid shape functions & gradients (the single integration point)
  double gp[3] = {0.0, 0.0, 0.0};
  double detJ;
  static thread_local double shpC[4][8];
  shp3d(gp, detJ, shpC, xl);
  const double vol = 8.0 * detJ;   // 1-point Gauss weight (2^3) x |J| at centroid

  double bC[3][8];                 // centroid gradients dN_I/dx_i
  for (int i = 0; i < 3; i++)
    for (int I = 0; I < numberNodes; I++)
      bC[i][I] = shpC[i][I];

  static thread_local Vector bodyForce(numberNodes * ndf);   // external (global-frame) body load
  // Ladruno (WP-260b): skip zeroing the 4.6 KB stiff matrix on residual-only calls (tang_flag==0).
  if (tang_flag == 1)
    stiff.Zero();
  if (!useInitialTangent) {
    resid.Zero();
    bodyForce.Zero();
  }

  // Ladruno (WP-260b): avoid copying the 6x6 tangent matrix (or calling getTangent()
  // at all when damageResponse drives stiffness-hourglass via G0) on residual-only
  // calls (tang_flag==0 && !useInitialTangent). Bit-identical (G-BYTE).
  const bool needFullDd = (tang_flag == 1 || useInitialTangent);
  static thread_local Matrix dd(nstress, nstress);
  if (needFullDd) {
    dd = useInitialTangent ? materialPointers[0]->getInitialTangent()
                           : materialPointers[0]->getTangent();
  }

  // hourglass stiffness coefficient (FB "stiffness" form; unused in VISCOUS mode):
  //   kappa = scale * G * vol * sum_iI bC_iI^2 ,  G ~ dd(3,3) (shear row)
  double kappa = 0.0;
  if (hourglassType != Hourglass::VISCOUS) {
    double bb = 0.0;
    for (int i = 0; i < 3; i++)
      for (int I = 0; I < numberNodes; I++)
        bb += bC[i][I] * bC[i][I];
    const double scale = (hourglassCoeff > 0.0) ? hourglassCoeff : 0.05;
    // Ladruno — Tier-A: for a softening material (a "damage" channel is present)
    // base the STIFFNESS hourglass stiffness on the ELASTIC shear and degrade it
    // explicitly by a floored damage scale, so a fully-cracked element keeps
    // residual hourglass control (κ → floor·κ_elastic, not 0). Using the current
    // secant shear (Ghg) here would let κ → 0 at full damage and defeat the floor.
    // The VISCOUS flavour adds damping not stiffness, so it is NOT degraded (full
    // hourglass control in the cracked band is desirable there). Non-softening
    // materials (no damage channel) keep the existing current-tangent κ unchanged.
    if (!useInitialTangent && hourglassType == Hourglass::STIFFNESS && damageResponse != 0) {
      const double G0 = materialPointers[0]->getInitialTangent()(3, 3);
      kappa = scale * G0 * vol * bb * this->damageScale();
    } else {
      const double Ghg = needFullDd ? dd(3, 3) : materialPointers[0]->getTangent()(3, 3);
      kappa = scale * Ghg * vol * bb;
    }
  }

  double gamma[4][8];
  computeGammaHourglass(bC, gamma, 1.0);   // stiffness: beta absorbed into kappa

  // --- 1-point constant-strain contribution ---
  static thread_local Matrix ddVol(nstress, nstress);
  if (tang_flag == 1) {
    ddVol = dd;
    ddVol *= vol;
  }

  static thread_local Vector stress0(nstress);
  if (!useInitialTangent) {
    stress0 = materialPointers[0]->getStress();
    stress0 *= vol;
  }

  static thread_local Matrix BJ(nstress, ndf), BK(nstress, ndf);
  static thread_local Matrix BJtran(ndf, nstress), BJtranD(ndf, nstress);
  static thread_local Matrix stiffJK(ndf, ndf);
  static thread_local Vector residJ(ndf);

  int jj = 0;
  for (int j = 0; j < numberNodes; j++) {
    BJ = computeB(j, shpC);
    for (int p = 0; p < ndf; p++)
      for (int q = 0; q < nstress; q++)
        BJtran(p, q) = BJ(q, p);

    if (!useInitialTangent) {
      residJ.addMatrixVector(0.0, BJtran, stress0, 1.0);
      for (int p = 0; p < ndf; p++) {
        resid(jj + p) += residJ(p);
        // global-frame body load kept out of the corotated core force  // Ladruno (COROT-1)
        if (applyLoad == 0)
          bodyForce(jj + p) -= vol * b[p] * shpC[3][j];      // b = member body force; Nc = shpC[3][j]
        else
          bodyForce(jj + p) -= vol * appliedB[p] * shpC[3][j];
      }
    }

    if (tang_flag == 1) {
      BJtranD.addMatrixProduct(0.0, BJtran, ddVol, 1.0);
      int kk = 0;
      for (int k = 0; k < numberNodes; k++) {
        BK = computeB(k, shpC);
        stiffJK.addMatrixProduct(0.0, BJtranD, BK, 1.0);
        for (int p = 0; p < ndf; p++)
          for (int q = 0; q < ndf; q++)
            stiff(jj + p, kk + q) += stiffJK(p, q);
        kk += ndf;
      }
    }
    jj += ndf;
  }

  if (hourglassType == Hourglass::VISCOUS) {
    // --- Flanagan-Belytschko VISCOUS hourglass control (rate form, explicit) ---
    // A damping force resisting the hourglass *velocity* (Belytschko 8.7.10).
    // It adds NO stiffness (velocity-dependent), so the tangent keeps the 12
    // hourglass modes at zero energy — fine for explicit dynamics (they are
    // damped, and dt_cr depends only on the populated max eigenvalue). Vanishes
    // in statics (v=0). Coefficient c_visc = eps * rho * c_d * V^(2/3), with the
    // dilatational wave speed c_d = sqrt((lambda+2mu)/rho) ~ sqrt(dd(0,0)/rho).
    if (!useInitialTangent) {
      double rho = materialPointers[0]->getRho();
      if (rho > 0.0) {
        const double dd00 = needFullDd ? dd(0, 0) : materialPointers[0]->getTangent()(0, 0);
        const double cd = sqrt(dd00 / rho);
        const double epsV = (hourglassCoeff > 0.0) ? hourglassCoeff : 0.1;
        const double cVisc = epsV * rho * cd * pow(vol, 2.0 / 3.0);
        // generalized hourglass velocities qdot_ai = sum_J gamma_aJ v_iJ
        double qd[4][3];
        for (int a = 0; a < 4; a++)
          for (int i = 0; i < 3; i++)
            qd[a][i] = 0.0;
        for (int J = 0; J < numberNodes; J++) {
          const Vector &vl = nodePointers[J]->getTrialVel();
          for (int a = 0; a < 4; a++)
            for (int i = 0; i < 3; i++)
              qd[a][i] += gamma[a][J] * vl(i);
        }
        // hourglass damping force f_iI = c_visc * sum_a gamma_aI qdot_ai
        for (int I = 0; I < numberNodes; I++)
          for (int i = 0; i < 3; i++) {
            double f = 0.0;
            for (int a = 0; a < 4; a++)
              f += gamma[a][I] * qd[a][i];
            resid(3 * I + i) += cVisc * f;
          }
      }
    }
  } else {
    // --- Flanagan-Belytschko STIFFNESS hourglass control (default) ---
    if (!useInitialTangent) {
      // generalized hourglass strains q_ai = sum_J gamma_aJ u_iJ
      double q[4][3];
      for (int a = 0; a < 4; a++)
        for (int i = 0; i < 3; i++)
          q[a][i] = 0.0;
      for (int J = 0; J < numberNodes; J++) {
        const Vector &ul = nodePointers[J]->getTrialDisp();
        for (int a = 0; a < 4; a++)
          for (int i = 0; i < 3; i++)
            q[a][i] += gamma[a][J] * ul(i);
      }
      // hourglass nodal forces f_iI = kappa * sum_a gamma_aI q_ai
      for (int I = 0; I < numberNodes; I++)
        for (int i = 0; i < 3; i++) {
          double f = 0.0;
          for (int a = 0; a < 4; a++)
            f += gamma[a][I] * q[a][i];
          resid(3 * I + i) += kappa * f;
        }
    }

    if (tang_flag == 1) {
      // hourglass stiffness K_(iI)(jJ) = delta_ij * kappa * sum_a gamma_aI gamma_aJ
      for (int I = 0; I < numberNodes; I++)
        for (int J = 0; J < numberNodes; J++) {
          double g = 0.0;
          for (int a = 0; a < 4; a++)
            g += gamma[a][I] * gamma[a][J];
          const double kg = kappa * g;
          for (int i = 0; i < 3; i++)
            stiff(3 * I + i, 3 * J + i) += kg;
        }
    }
  }

  // seam 3: globalize the core-frame f/K back to global DOFs, adding K_geo.
  // identity for -geom linear. resid is assembled only when !useInitialTangent;
  // the initial-stiffness call uses zero internal force (zero stress => no K_geo).
  static thread_local Vector zeroF(24);                                                  // Ladruno
  const Vector &fCore = useInitialTangent ? zeroF : resid;
  if (tang_flag == 1)
    theGeom->globalizeStiff(stiff, fCore, stiff);
  if (!useInitialTangent) {
    theGeom->globalizeForce(resid, resid);
    resid += bodyForce;          // global-frame body load, added AFTER globalize  // Ladruno (COROT-1)
  }
}

//----------------------------------------------------------------------
// Belytschko-Bindeman isochoric assumed-strain B-bar at a Gauss point (eq
// 8.7.26). Returns |J|. Bbar[I] is 6x3 in Voigt {xx,yy,zz,xy,yz,zx}. The
// normal-strain rows carry the deviatoric-projected hourglass dilatation
// (2/3,-1/3 split -> isochoric, no volumetric locking); the shear rows use the
// mode-subset hourglass vectors g^{12}/g^{13}/g^{23} (selective reduction ->
// no shear locking). Constant parts equal the compatible centroid B, so the
// assumed field reproduces constant strain exactly (patch test holds).
//----------------------------------------------------------------------
double
LadrunoBrick::assumedStrainB(const double gp[3], const double gamma[4][8],
                             const double bC[3][8], double Bbar[8][6][3])
{
  const double xi = gp[0], eta = gp[1], zeta = gp[2];

  // analytic dN_I/dxi_k and the Jacobian A_ik = dx_i/dxi_k
  double dNdxi[3][8];
  for (int I = 0; I < 8; I++) {
    const double x0 = natCoord[I][0], y0 = natCoord[I][1], z0 = natCoord[I][2];
    dNdxi[0][I] = 0.125 * x0 * (1.0 + y0 * eta) * (1.0 + z0 * zeta);
    dNdxi[1][I] = 0.125 * y0 * (1.0 + x0 * xi) * (1.0 + z0 * zeta);
    dNdxi[2][I] = 0.125 * z0 * (1.0 + x0 * xi) * (1.0 + y0 * eta);
  }
  double A[3][3];
  for (int i = 0; i < 3; i++)
    for (int k = 0; k < 3; k++) {
      double s = 0.0;
      for (int I = 0; I < 8; I++) s += dNdxi[k][I] * xl[i][I];
      A[i][k] = s;
    }
  const double det = A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])
                   - A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])
                   + A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]);
  const double idet = 1.0 / det;
  double Ainv[3][3];   // Ainv[k][i] = dxi_k/dx_i
  Ainv[0][0] = (A[1][1]*A[2][2]-A[1][2]*A[2][1])*idet;
  Ainv[0][1] = (A[0][2]*A[2][1]-A[0][1]*A[2][2])*idet;
  Ainv[0][2] = (A[0][1]*A[1][2]-A[0][2]*A[1][1])*idet;
  Ainv[1][0] = (A[1][2]*A[2][0]-A[1][0]*A[2][2])*idet;
  Ainv[1][1] = (A[0][0]*A[2][2]-A[0][2]*A[2][0])*idet;
  Ainv[1][2] = (A[0][2]*A[1][0]-A[0][0]*A[1][2])*idet;
  Ainv[2][0] = (A[1][0]*A[2][1]-A[1][1]*A[2][0])*idet;
  Ainv[2][1] = (A[0][1]*A[2][0]-A[0][0]*A[2][1])*idet;
  Ainv[2][2] = (A[0][0]*A[1][1]-A[0][1]*A[1][0])*idet;

  // hourglass-mode spatial derivatives h_{alpha,i} = dh_alpha/dxi_k * dxi_k/dx_i
  const double dh[4][3] = {
    {0.0,      zeta,     eta},        // h1 = eta*zeta
    {zeta,     0.0,      xi},         // h2 = zeta*xi
    {eta,      xi,       0.0},        // h3 = xi*eta
    {eta*zeta, xi*zeta,  xi*eta}      // h4 = xi*eta*zeta
  };
  double hi[4][3];
  for (int a = 0; a < 4; a++)
    for (int i = 0; i < 3; i++) {
      double s = 0.0;
      for (int k = 0; k < 3; k++) s += dh[a][k] * Ainv[k][i];
      hi[a][i] = s;
    }

  for (int I = 0; I < 8; I++) {
    const double bx = bC[0][I], by = bC[1][I], bz = bC[2][I];
    double g1234[3], g12[3], g13[3], g23[3];
    for (int i = 0; i < 3; i++) {
      const double a0 = hi[0][i] * gamma[0][I];   // mode 1 (yz)
      const double a1 = hi[1][i] * gamma[1][I];   // mode 2 (zx)
      const double a2 = hi[2][i] * gamma[2][I];   // mode 3 (xy)
      const double a3 = hi[3][i] * gamma[3][I];   // mode 4 (xyz)
      g1234[i] = a0 + a1 + a2 + a3;
      g12[i]   = a0 + a1;
      g13[i]   = a0 + a2;
      g23[i]   = a1 + a2;
    }
    const double gx = g1234[0], gy = g1234[1], gz = g1234[2];
    double (*B)[3] = Bbar[I];
    // normal strains: FULL compatible (no deviatoric projection). The pointwise-
    // isochoric projection of eq 8.7.26 strips volumetric bending stiffness and
    // over-softens (worse with nu); SSPbrick-style accuracy needs the full
    // bending normal strain. Volumetric locking is a separate axis (use bbar).
    B[0][0] = bx + gx;  B[0][1] = 0.0;       B[0][2] = 0.0;
    B[1][0] = 0.0;      B[1][1] = by + gy;   B[1][2] = 0.0;
    B[2][0] = 0.0;      B[2][1] = 0.0;       B[2][2] = bz + gz;
    // shears (Voigt xy,yz,zx) with mode-subset hourglass vectors (eq 8.7.26) —
    // the selective reduction that relieves shear locking
    B[3][0] = by;                 B[3][1] = bx + g23[0];         B[3][2] = g23[0];         // xy  <- g^{23}
    B[4][0] = g12[1];             B[4][1] = bz + g12[2];         B[4][2] = by;             // yz  <- g^{12}
    B[5][0] = bz + g13[2];        B[5][1] = 0.0;                 B[5][2] = bx + g13[0];    // zx  <- g^{13}
  }
  return det;
}

//----------------------------------------------------------------------
// physical (uri + assumed-strain) — full 2x2x2 integration of an assumed strain
// (8.7.20): FULL compatible normal strains + Belytschko-Bindeman mode-subset
// transverse shear (8.7.26). Rank-sufficient (no perturbation hourglass),
// tuning-free, and a verified SHEAR-locking cure (matches SSPbrick to 3 digits
// and converges in bending at compressible/moderate nu). NOTE: it does NOT cure
// VOLUMETRIC locking — near-incompressible (nu -> 0.5) it locks; use -formulation
// bbar there. (The pointwise-isochoric dev-projection of eq 8.7.26 would relieve
// volumetric locking but, combined with the reduced shear, over-softens bending
// for all nu; no single static projection is correct across nu with this shear
// field -- that needs the coupled SSP/ASQBI operator, future work.)
//----------------------------------------------------------------------
void
LadrunoBrick::formPhysical(int tang_flag, bool useInitialTangent)
{
  static const int ndf = 3, nstress = 6, numberNodes = 8;

  computeBasis();

  // centroid gradients + FB hourglass vectors (beta = 1/8: gamma is the true
  // hourglass-mode coefficient so the assumed strain matches the compatible one)
  double gp0[3] = {0.0, 0.0, 0.0};
  double detJ0;
  static thread_local double shpC[4][8];
  shp3d(gp0, detJ0, shpC, xl);
  double bC[3][8];
  for (int i = 0; i < 3; i++)
    for (int I = 0; I < numberNodes; I++)
      bC[i][I] = shpC[i][I];
  double gamma[4][8];
  computeGammaHourglass(bC, gamma, 0.125);

  stiff.Zero();
  if (!useInitialTangent)
    resid.Zero();

  static thread_local double Bbar[8][6][3];
  static thread_local Matrix dd(nstress, nstress), BJ(nstress, ndf), BJtran(ndf, nstress);
  static thread_local Matrix BK(nstress, ndf), BJtranD(ndf, nstress), stiffJK(ndf, ndf);
  static thread_local Vector stress(nstress), residJ(ndf);

  int gpIdx = 0;
  for (int gi = 0; gi < 2; gi++) {
    for (int gj = 0; gj < 2; gj++) {
      for (int gk = 0; gk < 2; gk++) {
        double gp[3] = {sg[gi], sg[gj], sg[gk]};
        double detJ = assumedStrainB(gp, gamma, bC, Bbar);
        double dvol = wg[gpIdx] * detJ;

        double N[8];
        for (int I = 0; I < numberNodes; I++)
          N[I] = 0.125 * (1.0 + natCoord[I][0]*gp[0])
                       * (1.0 + natCoord[I][1]*gp[1])
                       * (1.0 + natCoord[I][2]*gp[2]);

        if (tang_flag == 1) {
          dd = useInitialTangent ? materialPointers[gpIdx]->getInitialTangent()
                                 : materialPointers[gpIdx]->getTangent();
          dd *= dvol;
        }
        if (!useInitialTangent) {
          stress = materialPointers[gpIdx]->getStress();
          stress *= dvol;
        }

        int jj = 0;
        for (int j = 0; j < numberNodes; j++) {
          for (int r = 0; r < nstress; r++)
            for (int c = 0; c < ndf; c++)
              BJ(r, c) = Bbar[j][r][c];
          for (int p = 0; p < ndf; p++)
            for (int q = 0; q < nstress; q++)
              BJtran(p, q) = BJ(q, p);

          if (!useInitialTangent) {
            residJ.addMatrixVector(0.0, BJtran, stress, 1.0);
            for (int p = 0; p < ndf; p++) {
              resid(jj + p) += residJ(p);
              if (applyLoad == 0)
                resid(jj + p) -= dvol * b[p] * N[j];
              else
                resid(jj + p) -= dvol * appliedB[p] * N[j];
            }
          }

          if (tang_flag == 1) {
            BJtranD.addMatrixProduct(0.0, BJtran, dd, 1.0);
            int kk = 0;
            for (int k = 0; k < numberNodes; k++) {
              for (int r = 0; r < nstress; r++)
                for (int c = 0; c < ndf; c++)
                  BK(r, c) = Bbar[k][r][c];
              stiffJK.addMatrixProduct(0.0, BJtranD, BK, 1.0);
              for (int p = 0; p < ndf; p++)
                for (int q = 0; q < ndf; q++)
                  stiff(jj + p, kk + q) += stiffJK(p, q);
              kk += ndf;
            }
          }
          jj += ndf;
        }
        gpIdx++;
      }
    }
  }
}

//----------------------------------------------------------------------
// ssp (Stabilized Single-Point, SSPbrick port) — cross product helper.
static Vector
ladrunoCross(const Vector &v1, const Vector &v2)
{
  Vector r(3);
  r(0) = v1(1) * v2(2) - v1(2) * v2(1);
  r(1) = v1(2) * v2(0) - v1(0) * v2(2);
  r(2) = v1(0) * v2(1) - v1(1) * v2(0);
  return r;
}

//----------------------------------------------------------------------
// buildSSP — compute the constant mean-dilatation B (sspBnot), element volume
// (sspVol) and the statically-condensed enhanced-strain stabilization
// (sspKstab). Ported verbatim from UWelements/SSPbrick::GetStab + the nodal
// pattern setup in SSPbrick::setDomain. The 9 enhanced-strain modes are
// condensed using the INITIAL material tangent, so the result is constant — it
// adapts to C(0) (curing both shear and volumetric locking across all nu) but
// carries no per-step internal state. Called once from setDomain.  // Ladruno
//----------------------------------------------------------------------
void
LadrunoBrick::buildSSP(void)
{
  // nodal coordinate matrix (3 x 8)
  Matrix mNodeCrd(3, 8);
  for (int n = 0; n < 8; n++) {
    const Vector &crd = nodePointers[n]->getCrds();
    mNodeCrd(0, n) = crd(0);
    mNodeCrd(1, n) = crd(1);
    mNodeCrd(2, n) = crd(2);
  }

  // nodal pattern vectors (Brick node order; SSPbrick scaling 0.125)
  Vector xi(8), et(8), ze(8), hut(8), hus(8), hst(8), hstu(8);
  xi(0)=-0.125; xi(1)= 0.125; xi(2)= 0.125; xi(3)=-0.125; xi(4)=-0.125; xi(5)= 0.125; xi(6)= 0.125; xi(7)=-0.125;
  et(0)=-0.125; et(1)=-0.125; et(2)= 0.125; et(3)= 0.125; et(4)=-0.125; et(5)=-0.125; et(6)= 0.125; et(7)= 0.125;
  ze(0)=-0.125; ze(1)=-0.125; ze(2)=-0.125; ze(3)=-0.125; ze(4)= 0.125; ze(5)= 0.125; ze(6)= 0.125; ze(7)= 0.125;
  hst(0)= 0.125; hst(1)=-0.125; hst(2)= 0.125; hst(3)=-0.125; hst(4)= 0.125; hst(5)=-0.125; hst(6)= 0.125; hst(7)=-0.125;
  hut(0)= 0.125; hut(1)= 0.125; hut(2)=-0.125; hut(3)=-0.125; hut(4)=-0.125; hut(5)=-0.125; hut(6)= 0.125; hut(7)= 0.125;
  hus(0)= 0.125; hus(1)=-0.125; hus(2)=-0.125; hus(3)= 0.125; hus(4)=-0.125; hus(5)= 0.125; hus(6)= 0.125; hus(7)=-0.125;
  hstu(0)=-0.125; hstu(1)= 0.125; hstu(2)=-0.125; hstu(3)= 0.125; hstu(4)= 0.125; hstu(5)=-0.125; hstu(6)= 0.125; hstu(7)=-0.125;

  // shape-function derivatives (local crd) at the element center
  Matrix dNloc(8, 3);
  dNloc(0,0)=-0.125; dNloc(1,0)= 0.125; dNloc(2,0)= 0.125; dNloc(3,0)=-0.125;
  dNloc(4,0)=-0.125; dNloc(5,0)= 0.125; dNloc(6,0)= 0.125; dNloc(7,0)=-0.125;
  dNloc(0,1)=-0.125; dNloc(1,1)=-0.125; dNloc(2,1)= 0.125; dNloc(3,1)= 0.125;
  dNloc(4,1)=-0.125; dNloc(5,1)=-0.125; dNloc(6,1)= 0.125; dNloc(7,1)= 0.125;
  dNloc(0,2)=-0.125; dNloc(1,2)=-0.125; dNloc(2,2)=-0.125; dNloc(3,2)=-0.125;
  dNloc(4,2)= 0.125; dNloc(5,2)= 0.125; dNloc(6,2)= 0.125; dNloc(7,2)= 0.125;

  // jacobian (center) and its inverse
  Matrix Jmat(3, 3), Jinv(3, 3);
  Jmat = mNodeCrd * dNloc;
  Jmat.Invert(Jinv);

  // nodal coordinate vectors
  Vector x(8), y(8), z(8);
  for (int n = 0; n < 8; n++) { x(n) = mNodeCrd(0, n); y(n) = mNodeCrd(1, n); z(n) = mNodeCrd(2, n); }

  // jacobian-determinant coefficient terms
  double a1=x^xi, a2=x^et, a3=x^ze, a4=x^hut, a5=x^hus, a6=x^hst, a7=x^hstu;
  double b1=y^xi, b2=y^et, b3=y^ze, b4=y^hut, b5=y^hus, b6=y^hst, b7=y^hstu;
  double c1=z^xi, c2=z^et, c3=z^ze, c4=z^hut, c5=z^hus, c6=z^hst, c7=z^hstu;

  Vector e1(3), e2(3), e3(3), e4(3), e5(3), e6(3), e7(3);
  e1(0)=a1; e1(1)=b1; e1(2)=c1;
  e2(0)=a2; e2(1)=b2; e2(2)=c2;
  e3(0)=a3; e3(1)=b3; e3(2)=c3;
  e4(0)=a4; e4(1)=b4; e4(2)=c4;
  e5(0)=a5; e5(1)=b5; e5(2)=c5;
  e6(0)=a6; e6(1)=b6; e6(2)=c6;
  e7(0)=a7; e7(1)=b7; e7(2)=c7;

  double J[20];
  J[0] = e1^(ladrunoCross(e2,e3));
  J[1] = 0.0;   // (SSPbrick zeroes J[1..3] after computing them)
  J[2] = 0.0;
  J[3] = 0.0;
  J[4] = (e7^(ladrunoCross(e2,e3))) + (e4^(ladrunoCross(e5,e2))) + (e4^(ladrunoCross(e3,e6)));
  J[5] = (e1^(ladrunoCross(e7,e3))) + (e4^(ladrunoCross(e5,e1))) + (e3^(ladrunoCross(e5,e6)));
  J[6] = (e1^(ladrunoCross(e2,e7))) + (e4^(ladrunoCross(e1,e6))) + (e2^(ladrunoCross(e5,e6)));
  J[7] = -1.0*e1^(ladrunoCross(e5,e6));
  J[8] = -1.0*e4^(ladrunoCross(e2,e6));
  J[9] = -1.0*e4^(ladrunoCross(e5,e3));
  J[10] = e2^(ladrunoCross(e4,e7));
  J[11] = -1.0*e3^(ladrunoCross(e4,e7));
  J[12] = e3^(ladrunoCross(e5,e7));
  J[13] = -1.0*e1^(ladrunoCross(e5,e7));
  J[14] = e1^(ladrunoCross(e6,e7));
  J[15] = -1.0*e2^(ladrunoCross(e6,e7));
  J[16] = 2.0*e4^(ladrunoCross(e5,e6));
  J[17] = e7^(ladrunoCross(e5,e6));
  J[18] = e4^(ladrunoCross(e7,e6));
  J[19] = e4^(ladrunoCross(e5,e7));

  double J0789  = 8.0*(J[0]/3.0 + J[7]/5.0 + J[8]/9.0 + J[9]/9.0);
  double J0879  = 8.0*(J[0]/3.0 + J[8]/5.0 + J[7]/9.0 + J[9]/9.0);
  double J0978  = 8.0*(J[0]/3.0 + J[9]/5.0 + J[7]/9.0 + J[8]/9.0);
  double J417   = 8.0*(J[4]/9.0 + J[17]/27.0);
  double J518   = 8.0*(J[5]/9.0 + J[18]/27.0);
  double J619   = 8.0*(J[6]/9.0 + J[19]/27.0);
  double J11215 = 8.0*(J[1]/9.0 + J[12]/15.0 + J[15]/27.0);
  double J11512 = 8.0*(J[1]/9.0 + J[15]/15.0 + J[12]/27.0);
  double J21114 = 8.0*(J[2]/9.0 + J[11]/15.0 + J[14]/27.0);
  double J21411 = 8.0*(J[2]/9.0 + J[14]/15.0 + J[11]/27.0);
  double J31013 = 8.0*(J[3]/9.0 + J[10]/15.0 + J[13]/27.0);
  double J31310 = 8.0*(J[3]/9.0 + J[13]/15.0 + J[10]/27.0);
  double J789   = 8.0*(J[0]/9.0 + J[7]/15.0 + J[8]/15.0 + J[9]/27.0);
  double J897   = 8.0*(J[0]/9.0 + J[8]/15.0 + J[9]/15.0 + J[7]/27.0);
  double J798   = 8.0*(J[0]/9.0 + J[7]/15.0 + J[9]/15.0 + J[8]/27.0);
  double J174   = 8.0*(J[4]/27.0 + 64.0*J[17]/45.0);
  double J185   = 8.0*(J[5]/27.0 + 64.0*J[18]/45.0);
  double J196   = 8.0*(J[6]/27.0 + 64.0*J[19]/45.0);
  double J16    = 8.0*J[16]/27.0;

  // element volume
  double mVol = 8.0*(J[0] + (J[7] + J[8] + J[9])/3.0);

  // kinematic (mean-dilatation, B-bar) shape gradients
  Vector bx(8), by(8), bz(8);
  bx = (8.0*((b2*c3-c2*b3)*xi + (b3*c1-c3*b1)*et + (b1*c2-c1*b2)*ze) + (8.0/3.0)*((b6*c5-c6*b5)*xi + (b4*c6-c4*b6)*et + (b5*c4-c5*b4)*ze
       + (b5*c1-c5*b1 + b2*c4-c2*b4)*hst + (b6*c2-c6*b2 + b3*c5-c3*b5)*hut + (b1*c6-c1*b6 + b4*c3-c4*b3)*hus))/mVol;
  by = (8.0*((c2*a3-a2*c3)*xi + (c3*a1-a3*c1)*et + (c1*a2-a1*c2)*ze) + (8.0/3.0)*((c6*a5-a6*c5)*xi + (c4*a6-a4*c6)*et + (c5*a4-a5*c4)*ze
       + (c5*a1-a5*c1 + c2*a4-a2*c4)*hst + (c6*a2-a6*c2 + c3*a5-a3*c5)*hut + (c1*a6-a1*c6 + c4*a3-a4*c3)*hus))/mVol;
  bz = (8.0*((a2*b3-b2*a3)*xi + (a3*b1-b3*a1)*et + (a1*b2-b1*a2)*ze) + (8.0/3.0)*((a6*b5-b6*a5)*xi + (a4*b6-b4*a6)*et + (a5*b4-b5*a4)*ze
       + (a5*b1-b5*a1 + a2*b4-b2*a4)*hst + (a6*b2-b6*a2 + a3*b5-b3*a5)*hut + (a1*b6-b1*a6 + a4*b3-b4*a3)*hus))/mVol;

  Matrix dNmod(8, 3);
  for (int i = 0; i < 8; i++) { dNmod(i,0) = bx(i); dNmod(i,1) = by(i); dNmod(i,2) = bz(i); }

  // hourglass transformation matrix G = I - dNmod * X, and gamma vectors
  Matrix I8(8, 8);
  for (int i = 0; i < 8; i++) I8(i, i) = 1.0;
  Matrix G(8, 8);
  G = I8 - dNmod * mNodeCrd;
  Vector gst  = G * hst;
  Vector gut  = G * hut;
  Vector gus  = G * hus;
  Vector gstu = G * hstu;

  // mean-dilatation B (membrane modes) and Mben (hourglass mapping)
  Matrix Bnot(6, 24), Mben(12, 24);
  Bnot.Zero();
  Mben.Zero();
  for (int i = 0; i < 8; i++) {
    Bnot(0,3*i)   = dNmod(i,0);
    Bnot(1,3*i+1) = dNmod(i,1);
    Bnot(2,3*i+2) = dNmod(i,2);
    Bnot(3,3*i)   = dNmod(i,1);
    Bnot(3,3*i+1) = dNmod(i,0);
    Bnot(4,3*i+1) = dNmod(i,2);
    Bnot(4,3*i+2) = dNmod(i,1);
    Bnot(5,3*i)   = dNmod(i,2);
    Bnot(5,3*i+2) = dNmod(i,0);

    Mben(0,3*i)    = gst(i);
    Mben(1,3*i+1)  = gst(i);
    Mben(2,3*i+2)  = gst(i);
    Mben(3,3*i)    = gut(i);
    Mben(4,3*i+1)  = gut(i);
    Mben(5,3*i+2)  = gut(i);
    Mben(6,3*i)    = gus(i);
    Mben(7,3*i+1)  = gus(i);
    Mben(8,3*i+2)  = gus(i);
    Mben(9,3*i)    = gstu(i);
    Mben(10,3*i+1) = gstu(i);
    Mben(11,3*i+2) = gstu(i);
  }

  // FCF terms (12x12)
  double HstXX = J0879*Jinv(0,0)*Jinv(0,0) + J0789*Jinv(1,0)*Jinv(1,0) + J619*(Jinv(0,0)*Jinv(1,0) + Jinv(1,0)*Jinv(0,0));
  double HstXY = J0879*Jinv(0,0)*Jinv(0,1) + J0789*Jinv(1,0)*Jinv(1,1) + J619*(Jinv(0,0)*Jinv(1,1) + Jinv(1,0)*Jinv(0,1));
  double HstXZ = J0879*Jinv(0,0)*Jinv(0,2) + J0789*Jinv(1,0)*Jinv(1,2) + J619*(Jinv(0,0)*Jinv(1,2) + Jinv(1,0)*Jinv(0,2));
  double HstYY = J0879*Jinv(0,1)*Jinv(0,1) + J0789*Jinv(1,1)*Jinv(1,1) + J619*(Jinv(0,1)*Jinv(1,1) + Jinv(1,1)*Jinv(0,1));
  double HstYZ = J0879*Jinv(0,1)*Jinv(0,2) + J0789*Jinv(1,1)*Jinv(1,2) + J619*(Jinv(0,1)*Jinv(1,2) + Jinv(1,1)*Jinv(0,2));
  double HstZZ = J0879*Jinv(0,2)*Jinv(0,2) + J0789*Jinv(1,2)*Jinv(1,2) + J619*(Jinv(0,2)*Jinv(1,2) + Jinv(1,2)*Jinv(0,2));

  double HutXX = J0978*Jinv(1,0)*Jinv(1,0) + J0879*Jinv(2,0)*Jinv(2,0) + J417*(Jinv(1,0)*Jinv(2,0) + Jinv(2,0)*Jinv(1,0));
  double HutXY = J0978*Jinv(1,0)*Jinv(1,1) + J0879*Jinv(2,0)*Jinv(2,1) + J417*(Jinv(1,0)*Jinv(2,1) + Jinv(2,0)*Jinv(1,1));
  double HutXZ = J0978*Jinv(1,0)*Jinv(1,2) + J0879*Jinv(2,0)*Jinv(2,2) + J417*(Jinv(1,0)*Jinv(2,2) + Jinv(2,0)*Jinv(1,2));
  double HutYY = J0978*Jinv(1,1)*Jinv(1,1) + J0879*Jinv(2,1)*Jinv(2,1) + J417*(Jinv(1,1)*Jinv(2,1) + Jinv(2,1)*Jinv(1,1));
  double HutYZ = J0978*Jinv(1,1)*Jinv(1,2) + J0879*Jinv(2,1)*Jinv(2,2) + J417*(Jinv(1,1)*Jinv(2,2) + Jinv(2,1)*Jinv(1,2));
  double HutZZ = J0978*Jinv(1,2)*Jinv(1,2) + J0879*Jinv(2,2)*Jinv(2,2) + J417*(Jinv(1,2)*Jinv(2,2) + Jinv(2,2)*Jinv(1,2));

  double HusXX = J0978*Jinv(0,0)*Jinv(0,0) + J0789*Jinv(2,0)*Jinv(2,0) + J518*(Jinv(0,0)*Jinv(2,0) + Jinv(2,0)*Jinv(0,0));
  double HusXY = J0978*Jinv(0,0)*Jinv(0,1) + J0789*Jinv(2,0)*Jinv(2,1) + J518*(Jinv(0,0)*Jinv(2,1) + Jinv(2,0)*Jinv(0,1));
  double HusXZ = J0978*Jinv(0,0)*Jinv(0,2) + J0789*Jinv(2,0)*Jinv(2,2) + J518*(Jinv(0,0)*Jinv(2,2) + Jinv(2,0)*Jinv(0,2));
  double HusYY = J0978*Jinv(0,1)*Jinv(0,1) + J0789*Jinv(2,1)*Jinv(2,1) + J518*(Jinv(0,1)*Jinv(2,1) + Jinv(2,1)*Jinv(0,1));
  double HusYZ = J0978*Jinv(0,1)*Jinv(0,2) + J0789*Jinv(2,1)*Jinv(2,2) + J518*(Jinv(0,1)*Jinv(2,2) + Jinv(2,1)*Jinv(0,2));
  double HusZZ = J0978*Jinv(0,2)*Jinv(0,2) + J0789*Jinv(2,2)*Jinv(2,2) + J518*(Jinv(0,2)*Jinv(2,2) + Jinv(2,2)*Jinv(0,2));

  double HstuXX = J897*Jinv(0,0)*Jinv(0,0) + J798*Jinv(1,0)*Jinv(1,0) + J789*Jinv(2,0)*Jinv(2,0) + J185*(Jinv(0,0)*Jinv(2,0) + Jinv(2,0)*Jinv(0,0))
                  + J196*(Jinv(0,0)*Jinv(1,0) + Jinv(1,0)*Jinv(0,0)) + J174*(Jinv(1,0)*Jinv(2,0) + Jinv(2,0)*Jinv(1,0));
  double HstuXY = J897*Jinv(0,0)*Jinv(0,1) + J798*Jinv(1,0)*Jinv(1,1) + J789*Jinv(2,0)*Jinv(2,1) + J185*(Jinv(0,0)*Jinv(2,1) + Jinv(2,0)*Jinv(0,1))
                  + J196*(Jinv(0,0)*Jinv(1,1) + Jinv(1,0)*Jinv(0,1)) + J174*(Jinv(1,0)*Jinv(2,1) + Jinv(2,0)*Jinv(1,1));
  double HstuXZ = J897*Jinv(0,0)*Jinv(0,2) + J798*Jinv(1,0)*Jinv(1,2) + J789*Jinv(2,0)*Jinv(2,2) + J185*(Jinv(0,0)*Jinv(2,2) + Jinv(2,0)*Jinv(0,2))
                  + J196*(Jinv(0,0)*Jinv(1,2) + Jinv(1,0)*Jinv(0,2)) + J174*(Jinv(1,0)*Jinv(2,2) + Jinv(2,0)*Jinv(1,2));
  double HstuYY = J897*Jinv(0,1)*Jinv(0,1) + J798*Jinv(1,1)*Jinv(1,1) + J789*Jinv(2,1)*Jinv(2,1) + J185*(Jinv(0,1)*Jinv(2,1) + Jinv(2,1)*Jinv(0,1))
                  + J196*(Jinv(0,1)*Jinv(1,1) + Jinv(1,1)*Jinv(0,1)) + J174*(Jinv(1,1)*Jinv(2,1) + Jinv(2,1)*Jinv(1,1));
  double HstuYZ = J897*Jinv(0,1)*Jinv(0,2) + J798*Jinv(1,1)*Jinv(1,2) + J789*Jinv(2,1)*Jinv(2,2) + J185*(Jinv(0,1)*Jinv(2,2) + Jinv(2,1)*Jinv(0,2))
                  + J196*(Jinv(0,1)*Jinv(1,2) + Jinv(1,1)*Jinv(0,2)) + J174*(Jinv(1,1)*Jinv(2,2) + Jinv(2,1)*Jinv(1,2));
  double HstuZZ = J897*Jinv(0,2)*Jinv(0,2) + J798*Jinv(1,2)*Jinv(1,2) + J789*Jinv(2,2)*Jinv(2,2) + J185*(Jinv(0,2)*Jinv(2,2) + Jinv(2,2)*Jinv(0,2))
                  + J196*(Jinv(0,2)*Jinv(1,2) + Jinv(1,2)*Jinv(0,2)) + J174*(Jinv(1,2)*Jinv(2,2) + Jinv(2,2)*Jinv(1,2));

  double IttXX = J0879*Jinv(0,0)*Jinv(2,0) + J417*Jinv(0,0)*Jinv(1,0) + J518*Jinv(1,0)*Jinv(1,0) + J619*Jinv(1,0)*Jinv(2,0);
  double IttXY = J0879*Jinv(0,0)*Jinv(2,1) + J417*Jinv(0,0)*Jinv(1,1) + J518*Jinv(1,0)*Jinv(1,1) + J619*Jinv(1,0)*Jinv(2,1);
  double IttXZ = J0879*Jinv(0,0)*Jinv(2,2) + J417*Jinv(0,0)*Jinv(1,2) + J518*Jinv(1,0)*Jinv(1,2) + J619*Jinv(1,0)*Jinv(2,2);
  double IttYX = J0879*Jinv(0,1)*Jinv(2,0) + J417*Jinv(0,1)*Jinv(1,0) + J518*Jinv(1,1)*Jinv(1,0) + J619*Jinv(1,1)*Jinv(2,0);
  double IttYY = J0879*Jinv(0,1)*Jinv(2,1) + J417*Jinv(0,1)*Jinv(1,1) + J518*Jinv(1,1)*Jinv(1,1) + J619*Jinv(1,1)*Jinv(2,1);
  double IttYZ = J0879*Jinv(0,1)*Jinv(2,2) + J417*Jinv(0,1)*Jinv(1,2) + J518*Jinv(1,1)*Jinv(1,2) + J619*Jinv(1,1)*Jinv(2,2);
  double IttZX = J0879*Jinv(0,2)*Jinv(2,0) + J417*Jinv(0,2)*Jinv(1,0) + J518*Jinv(1,2)*Jinv(1,0) + J619*Jinv(1,2)*Jinv(2,0);
  double IttZY = J0879*Jinv(0,2)*Jinv(2,1) + J417*Jinv(0,2)*Jinv(1,1) + J518*Jinv(1,2)*Jinv(1,1) + J619*Jinv(1,2)*Jinv(2,1);
  double IttZZ = J0879*Jinv(0,2)*Jinv(2,2) + J417*Jinv(0,2)*Jinv(1,2) + J518*Jinv(1,2)*Jinv(1,2) + J619*Jinv(1,2)*Jinv(2,2);

  double IssXX = J0789*Jinv(1,0)*Jinv(2,0) + J417*Jinv(0,0)*Jinv(0,0) + J518*Jinv(1,0)*Jinv(0,0) + J619*Jinv(0,0)*Jinv(2,0);
  double IssXY = J0789*Jinv(1,0)*Jinv(2,1) + J417*Jinv(0,0)*Jinv(0,1) + J518*Jinv(1,0)*Jinv(0,1) + J619*Jinv(0,0)*Jinv(2,1);
  double IssXZ = J0789*Jinv(1,0)*Jinv(2,2) + J417*Jinv(0,0)*Jinv(0,2) + J518*Jinv(1,0)*Jinv(0,2) + J619*Jinv(0,0)*Jinv(2,2);
  double IssYX = J0789*Jinv(1,1)*Jinv(2,0) + J417*Jinv(0,1)*Jinv(0,0) + J518*Jinv(1,1)*Jinv(0,0) + J619*Jinv(0,1)*Jinv(2,0);
  double IssYY = J0789*Jinv(1,1)*Jinv(2,1) + J417*Jinv(0,1)*Jinv(0,1) + J518*Jinv(1,1)*Jinv(0,1) + J619*Jinv(0,1)*Jinv(2,1);
  double IssYZ = J0789*Jinv(1,1)*Jinv(2,2) + J417*Jinv(0,1)*Jinv(0,2) + J518*Jinv(1,1)*Jinv(0,2) + J619*Jinv(0,1)*Jinv(2,2);
  double IssZX = J0789*Jinv(1,2)*Jinv(2,0) + J417*Jinv(0,2)*Jinv(0,0) + J518*Jinv(1,2)*Jinv(0,0) + J619*Jinv(0,2)*Jinv(2,0);
  double IssZY = J0789*Jinv(1,2)*Jinv(2,1) + J417*Jinv(0,2)*Jinv(0,1) + J518*Jinv(1,2)*Jinv(0,1) + J619*Jinv(0,2)*Jinv(2,1);
  double IssZZ = J0789*Jinv(1,2)*Jinv(2,2) + J417*Jinv(0,2)*Jinv(0,2) + J518*Jinv(1,2)*Jinv(0,2) + J619*Jinv(0,2)*Jinv(2,2);

  double IuuXX = J0978*Jinv(1,0)*Jinv(0,0) + J417*Jinv(2,0)*Jinv(0,0) + J518*Jinv(1,0)*Jinv(2,0) + J619*Jinv(2,0)*Jinv(2,0);
  double IuuXY = J0978*Jinv(1,0)*Jinv(0,1) + J417*Jinv(2,0)*Jinv(0,1) + J518*Jinv(1,0)*Jinv(2,1) + J619*Jinv(2,0)*Jinv(2,1);
  double IuuXZ = J0978*Jinv(1,0)*Jinv(0,2) + J417*Jinv(2,0)*Jinv(0,2) + J518*Jinv(1,0)*Jinv(2,2) + J619*Jinv(2,0)*Jinv(2,2);
  double IuuYX = J0978*Jinv(1,1)*Jinv(0,0) + J417*Jinv(2,1)*Jinv(0,0) + J518*Jinv(1,1)*Jinv(2,0) + J619*Jinv(2,1)*Jinv(2,0);
  double IuuYY = J0978*Jinv(1,1)*Jinv(0,1) + J417*Jinv(2,1)*Jinv(0,1) + J518*Jinv(1,1)*Jinv(2,1) + J619*Jinv(2,1)*Jinv(2,1);
  double IuuYZ = J0978*Jinv(1,1)*Jinv(0,2) + J417*Jinv(2,1)*Jinv(0,2) + J518*Jinv(1,1)*Jinv(2,2) + J619*Jinv(2,1)*Jinv(2,2);
  double IuuZX = J0978*Jinv(1,2)*Jinv(0,0) + J417*Jinv(2,2)*Jinv(0,0) + J518*Jinv(1,2)*Jinv(2,0) + J619*Jinv(2,2)*Jinv(2,0);
  double IuuZY = J0978*Jinv(1,2)*Jinv(0,1) + J417*Jinv(2,2)*Jinv(0,1) + J518*Jinv(1,2)*Jinv(2,1) + J619*Jinv(2,2)*Jinv(2,1);
  double IuuZZ = J0978*Jinv(1,2)*Jinv(0,2) + J417*Jinv(2,2)*Jinv(0,2) + J518*Jinv(1,2)*Jinv(2,2) + J619*Jinv(2,2)*Jinv(2,2);

  double IstXX = J31013*Jinv(0,0)*Jinv(0,0) + J31310*Jinv(1,0)*Jinv(1,0) + J21411*Jinv(2,0)*Jinv(1,0) + J11512*Jinv(2,0)*Jinv(0,0) + J16*(Jinv(0,0)*Jinv(1,0) + Jinv(1,0)*Jinv(0,0));
  double IstXY = J31013*Jinv(0,0)*Jinv(0,1) + J31310*Jinv(1,0)*Jinv(1,1) + J21411*Jinv(2,0)*Jinv(1,1) + J11512*Jinv(2,0)*Jinv(0,1) + J16*(Jinv(0,0)*Jinv(1,1) + Jinv(1,0)*Jinv(0,1));
  double IstXZ = J31013*Jinv(0,0)*Jinv(0,2) + J31310*Jinv(1,0)*Jinv(1,2) + J21411*Jinv(2,0)*Jinv(1,2) + J11512*Jinv(2,0)*Jinv(0,2) + J16*(Jinv(0,0)*Jinv(1,2) + Jinv(1,0)*Jinv(0,2));
  double IstYX = J31013*Jinv(0,1)*Jinv(0,0) + J31310*Jinv(1,1)*Jinv(1,0) + J21411*Jinv(2,1)*Jinv(1,0) + J11512*Jinv(2,1)*Jinv(0,0) + J16*(Jinv(0,1)*Jinv(1,0) + Jinv(1,1)*Jinv(0,0));
  double IstYY = J31013*Jinv(0,1)*Jinv(0,1) + J31310*Jinv(1,1)*Jinv(1,1) + J21411*Jinv(2,1)*Jinv(1,1) + J11512*Jinv(2,1)*Jinv(0,1) + J16*(Jinv(0,1)*Jinv(1,1) + Jinv(1,1)*Jinv(0,1));
  double IstYZ = J31013*Jinv(0,1)*Jinv(0,2) + J31310*Jinv(1,1)*Jinv(1,2) + J21411*Jinv(2,1)*Jinv(1,2) + J11512*Jinv(2,1)*Jinv(0,2) + J16*(Jinv(0,1)*Jinv(1,2) + Jinv(1,1)*Jinv(0,2));
  double IstZX = J31013*Jinv(0,2)*Jinv(0,0) + J31310*Jinv(1,2)*Jinv(1,0) + J21411*Jinv(2,2)*Jinv(1,0) + J11512*Jinv(2,2)*Jinv(0,0) + J16*(Jinv(0,2)*Jinv(1,0) + Jinv(1,2)*Jinv(0,0));
  double IstZY = J31013*Jinv(0,2)*Jinv(0,1) + J31310*Jinv(1,2)*Jinv(1,1) + J21411*Jinv(2,2)*Jinv(1,1) + J11512*Jinv(2,2)*Jinv(0,1) + J16*(Jinv(0,2)*Jinv(1,1) + Jinv(1,2)*Jinv(0,1));
  double IstZZ = J31013*Jinv(0,2)*Jinv(0,2) + J31310*Jinv(1,2)*Jinv(1,2) + J21411*Jinv(2,2)*Jinv(1,2) + J11512*Jinv(2,2)*Jinv(0,2) + J16*(Jinv(0,2)*Jinv(1,2) + Jinv(1,2)*Jinv(0,2));

  double IutXX = J21114*Jinv(0,0)*Jinv(1,0) + J31013*Jinv(0,0)*Jinv(2,0) + J11215*Jinv(1,0)*Jinv(1,0) + J11512*Jinv(2,0)*Jinv(2,0) + J16*(Jinv(1,0)*Jinv(2,0) + Jinv(2,0)*Jinv(1,0));
  double IutXY = J21114*Jinv(0,0)*Jinv(1,1) + J31013*Jinv(0,0)*Jinv(2,1) + J11215*Jinv(1,0)*Jinv(1,1) + J11512*Jinv(2,0)*Jinv(2,1) + J16*(Jinv(1,0)*Jinv(2,1) + Jinv(2,0)*Jinv(1,1));
  double IutXZ = J21114*Jinv(0,0)*Jinv(1,2) + J31013*Jinv(0,0)*Jinv(2,2) + J11215*Jinv(1,0)*Jinv(1,2) + J11512*Jinv(2,0)*Jinv(2,2) + J16*(Jinv(1,0)*Jinv(2,2) + Jinv(2,0)*Jinv(1,2));
  double IutYX = J21114*Jinv(0,1)*Jinv(1,0) + J31013*Jinv(0,1)*Jinv(2,0) + J11215*Jinv(1,1)*Jinv(1,0) + J11512*Jinv(2,1)*Jinv(2,0) + J16*(Jinv(1,1)*Jinv(2,0) + Jinv(2,1)*Jinv(1,0));
  double IutYY = J21114*Jinv(0,1)*Jinv(1,1) + J31013*Jinv(0,1)*Jinv(2,1) + J11215*Jinv(1,1)*Jinv(1,1) + J11512*Jinv(2,1)*Jinv(2,1) + J16*(Jinv(1,1)*Jinv(2,1) + Jinv(2,1)*Jinv(1,1));
  double IutYZ = J21114*Jinv(0,1)*Jinv(1,2) + J31013*Jinv(0,1)*Jinv(2,2) + J11215*Jinv(1,1)*Jinv(1,2) + J11512*Jinv(2,1)*Jinv(2,2) + J16*(Jinv(1,1)*Jinv(2,2) + Jinv(2,1)*Jinv(1,2));
  double IutZX = J21114*Jinv(0,2)*Jinv(1,0) + J31013*Jinv(0,2)*Jinv(2,0) + J11215*Jinv(1,2)*Jinv(1,0) + J11512*Jinv(2,2)*Jinv(2,0) + J16*(Jinv(1,2)*Jinv(2,0) + Jinv(2,2)*Jinv(1,0));
  double IutZY = J21114*Jinv(0,2)*Jinv(1,1) + J31013*Jinv(0,2)*Jinv(2,1) + J11215*Jinv(1,2)*Jinv(1,1) + J11512*Jinv(2,2)*Jinv(2,1) + J16*(Jinv(1,2)*Jinv(2,1) + Jinv(2,2)*Jinv(1,1));
  double IutZZ = J21114*Jinv(0,2)*Jinv(1,2) + J31013*Jinv(0,2)*Jinv(2,2) + J11215*Jinv(1,2)*Jinv(1,2) + J11512*Jinv(2,2)*Jinv(2,2) + J16*(Jinv(1,2)*Jinv(2,2) + Jinv(2,2)*Jinv(1,2));

  double IusXX = J21114*Jinv(0,0)*Jinv(0,0) + J11215*Jinv(1,0)*Jinv(0,0) + J31310*Jinv(1,0)*Jinv(2,0) + J21411*Jinv(2,0)*Jinv(2,0) + J16*(Jinv(0,0)*Jinv(2,0) + Jinv(2,0)*Jinv(0,0));
  double IusXY = J21114*Jinv(0,0)*Jinv(0,1) + J11215*Jinv(1,0)*Jinv(0,1) + J31310*Jinv(1,0)*Jinv(2,1) + J21411*Jinv(2,0)*Jinv(2,1) + J16*(Jinv(0,0)*Jinv(2,1) + Jinv(2,0)*Jinv(0,1));
  double IusXZ = J21114*Jinv(0,0)*Jinv(0,2) + J11215*Jinv(1,0)*Jinv(0,2) + J31310*Jinv(1,0)*Jinv(2,2) + J21411*Jinv(2,0)*Jinv(2,2) + J16*(Jinv(0,0)*Jinv(2,2) + Jinv(2,0)*Jinv(0,2));
  double IusYX = J21114*Jinv(0,1)*Jinv(0,0) + J11215*Jinv(1,1)*Jinv(0,0) + J31310*Jinv(1,1)*Jinv(2,0) + J21411*Jinv(2,1)*Jinv(2,0) + J16*(Jinv(0,1)*Jinv(2,0) + Jinv(2,1)*Jinv(0,0));
  double IusYY = J21114*Jinv(0,1)*Jinv(0,1) + J11215*Jinv(1,1)*Jinv(0,1) + J31310*Jinv(1,1)*Jinv(2,1) + J21411*Jinv(2,1)*Jinv(2,1) + J16*(Jinv(0,1)*Jinv(2,1) + Jinv(2,1)*Jinv(0,1));
  double IusYZ = J21114*Jinv(0,1)*Jinv(0,2) + J11215*Jinv(1,1)*Jinv(0,2) + J31310*Jinv(1,1)*Jinv(2,2) + J21411*Jinv(2,1)*Jinv(2,2) + J16*(Jinv(0,1)*Jinv(2,2) + Jinv(2,1)*Jinv(0,2));
  double IusZX = J21114*Jinv(0,2)*Jinv(0,0) + J11215*Jinv(1,2)*Jinv(0,0) + J31310*Jinv(1,2)*Jinv(2,0) + J21411*Jinv(2,2)*Jinv(2,0) + J16*(Jinv(0,2)*Jinv(2,0) + Jinv(2,2)*Jinv(0,0));
  double IusZY = J21114*Jinv(0,2)*Jinv(0,1) + J11215*Jinv(1,2)*Jinv(0,1) + J31310*Jinv(1,2)*Jinv(2,1) + J21411*Jinv(2,2)*Jinv(2,1) + J16*(Jinv(0,2)*Jinv(2,1) + Jinv(2,2)*Jinv(0,1));
  double IusZZ = J21114*Jinv(0,2)*Jinv(0,2) + J11215*Jinv(1,2)*Jinv(0,2) + J31310*Jinv(1,2)*Jinv(2,2) + J21411*Jinv(2,2)*Jinv(2,2) + J16*(Jinv(0,2)*Jinv(2,2) + Jinv(2,2)*Jinv(0,2));

  // constitutive constants from the INITIAL tangent (=> constant stabilization)
  const Matrix &CmatI = materialPointers[0]->getInitialTangent();
  double C1 = CmatI(0,0);
  double C2 = CmatI(0,1);
  double C3 = CmatI(3,3);
  double C4 = C2 + C3;

  Matrix FCF(12, 12);
  // block11
  FCF(0,0) = C1*HstXX + C3*(HstYY + HstZZ);
  FCF(0,1) = C4*HstXY;  FCF(0,2) = C4*HstXZ;
  FCF(1,0) = FCF(0,1);  FCF(1,1) = C1*HstYY + C3*(HstXX + HstZZ);  FCF(1,2) = C4*HstYZ;
  FCF(2,0) = FCF(0,2);  FCF(2,1) = FCF(1,2);  FCF(2,2) = C1*HstZZ + C3*(HstYY + HstXX);
  // block12
  FCF(0,3) = C1*IttXX + C3*(IttYY + IttZZ);  FCF(0,4) = C2*IttXY + C3*IttYX;  FCF(0,5) = C2*IttXZ + C3*IttZX;
  FCF(1,3) = C2*IttYX + C3*IttXY;  FCF(1,4) = C1*IttYY + C3*(IttXX + IttZZ);  FCF(1,5) = C2*IttYZ + C3*IttZY;
  FCF(2,3) = C2*IttZX + C3*IttXZ;  FCF(2,4) = C2*IttZY + C3*IttYZ;  FCF(2,5) = C1*IttZZ + C3*(IttYY + IttXX);
  // block13
  FCF(0,6) = C1*IssXX + C3*(IssYY + IssZZ);  FCF(0,7) = C2*IssXY + C3*IssYX;  FCF(0,8) = C2*IssXZ + C3*IssZX;
  FCF(1,6) = C2*IssYX + C3*IssXY;  FCF(1,7) = C1*IssYY + C3*(IssXX + IssZZ);  FCF(1,8) = C2*IssYZ + C3*IssZY;
  FCF(2,6) = C2*IssZX + C3*IssXZ;  FCF(2,7) = C2*IssZY + C3*IssYZ;  FCF(2,8) = C1*IssZZ + C3*(IssYY + IssXX);
  // block14
  FCF(0,9)  = C3*(IstYY + IstZZ);  FCF(0,10) = C3*IstXY;  FCF(0,11) = C3*IstXZ;
  FCF(1,9)  = C3*IstYX;  FCF(1,10) = C3*(IstXX + IstZZ);  FCF(1,11) = C3*IstYZ;
  FCF(2,9)  = C3*IstZX;  FCF(2,10) = C3*IstZY;  FCF(2,11) = C3*(IstYY + IstXX);
  // block21
  FCF(3,0) = C1*IttXX + C3*(IttYY + IttZZ);  FCF(3,1) = C2*IttYX + C3*IttXY;  FCF(3,2) = C2*IttZX + C3*IttXZ;
  FCF(4,0) = C2*IttXY + C3*IttYX;  FCF(4,1) = C1*IttYY + C3*(IttXX + IttZZ);  FCF(4,2) = C2*IttZY + C3*IttYZ;
  FCF(5,0) = C2*IttXZ + C3*IttZX;  FCF(5,1) = C2*IttYZ + C3*IttZY;  FCF(5,2) = C1*IttZZ + C3*(IttYY + IttXX);
  // block22
  FCF(3,3) = C1*HutXX + C3*(HutYY + HutZZ);  FCF(3,4) = C4*HutXY;  FCF(3,5) = C4*HutXZ;
  FCF(4,3) = FCF(3,4);  FCF(4,4) = C1*HutYY + C3*(HutXX + HutZZ);  FCF(4,5) = C4*HutYZ;
  FCF(5,3) = FCF(3,5);  FCF(5,4) = FCF(4,5);  FCF(5,5) = C1*HutZZ + C3*(HutYY + HutXX);
  // block23
  FCF(3,6) = C1*IuuXX + C3*(IuuYY + IuuZZ);  FCF(3,7) = C2*IuuXY + C3*IuuYX;  FCF(3,8) = C2*IuuXZ + C3*IuuZX;
  FCF(4,6) = C2*IuuYX + C3*IuuXY;  FCF(4,7) = C1*IuuYY + C3*(IuuXX + IuuZZ);  FCF(4,8) = C2*IuuYZ + C3*IuuZY;
  FCF(5,6) = C2*IuuZX + C3*IuuXZ;  FCF(5,7) = C2*IuuZY + C3*IuuYZ;  FCF(5,8) = C1*IuuZZ + C3*(IuuYY + IuuXX);
  // block24
  FCF(3,9)  = C3*(IutYY + IutZZ);  FCF(3,10) = C3*IutXY;  FCF(3,11) = C3*IutXZ;
  FCF(4,9)  = C3*IutYX;  FCF(4,10) = C3*(IutXX + IutZZ);  FCF(4,11) = C3*IutYZ;
  FCF(5,9)  = C3*IutZX;  FCF(5,10) = C3*IutZY;  FCF(5,11) = C3*(IutYY + IutXX);
  // block31
  FCF(6,0) = C1*IssXX + C3*(IssYY + IssZZ);  FCF(6,1) = C2*IssYX + C3*IssXY;  FCF(6,2) = C2*IssZX + C3*IssXZ;
  FCF(7,0) = C2*IssXY + C3*IssYX;  FCF(7,1) = C1*IssYY + C3*(IssXX + IssZZ);  FCF(7,2) = C2*IssZY + C3*IssYZ;
  FCF(8,0) = C2*IssXZ + C3*IssZX;  FCF(8,1) = C2*IssYZ + C3*IssZY;  FCF(8,2) = C1*IssZZ + C3*(IssYY + IssXX);
  // block32
  FCF(6,3) = C1*IuuXX + C3*(IuuYY + IuuZZ);  FCF(6,4) = C2*IuuYX + C3*IuuXY;  FCF(6,5) = C2*IuuZX + C3*IuuXZ;
  FCF(7,3) = C2*IuuXY + C3*IuuYX;  FCF(7,4) = C1*IuuYY + C3*(IuuXX + IuuZZ);  FCF(7,5) = C2*IuuZY + C3*IuuYZ;
  FCF(8,3) = C2*IuuXZ + C3*IuuZX;  FCF(8,4) = C2*IuuYZ + C3*IuuZY;  FCF(8,5) = C1*IuuZZ + C3*(IuuYY + IuuXX);
  // block33
  FCF(6,6) = C1*HusXX + C3*(HusYY + HusZZ);  FCF(6,7) = C4*HusXY;  FCF(6,8) = C4*HusXZ;
  FCF(7,6) = FCF(6,7);  FCF(7,7) = C1*HusYY + C3*(HusXX + HusZZ);  FCF(7,8) = C4*HusYZ;
  FCF(8,6) = FCF(6,8);  FCF(8,7) = FCF(7,8);  FCF(8,8) = C1*HusZZ + C3*(HusYY + HusXX);
  // block34
  FCF(6,9)  = C3*(IusYY + IusZZ);  FCF(6,10) = C3*IusXY;  FCF(6,11) = C3*IusXZ;
  FCF(7,9)  = C3*IusYX;  FCF(7,10) = C3*(IusXX + IusZZ);  FCF(7,11) = C3*IusYZ;
  FCF(8,9)  = C3*IusZX;  FCF(8,10) = C3*IusZY;  FCF(8,11) = C3*(IusYY + IusXX);
  // block41
  FCF(9,0)  = C3*(IstYY + IstZZ);  FCF(9,1)  = C3*IstYX;  FCF(9,2)  = C3*IstZX;
  FCF(10,0) = C3*IstXY;  FCF(10,1) = C3*(IstXX + IstZZ);  FCF(10,2) = C3*IstZY;
  FCF(11,0) = C3*IstXZ;  FCF(11,1) = C3*IstYZ;  FCF(11,2) = C3*(IstYY + IstXX);
  // block42
  FCF(9,3)  = C3*(IutYY + IutZZ);  FCF(9,4)  = C3*IutYX;  FCF(9,5)  = C3*IutZX;
  FCF(10,3) = C3*IutXY;  FCF(10,4) = C3*(IutXX + IutZZ);  FCF(10,5) = C3*IutZY;
  FCF(11,3) = C3*IutXZ;  FCF(11,4) = C3*IutYZ;  FCF(11,5) = C3*(IutYY + IutXX);
  // block43
  FCF(9,6)  = C3*(IusYY + IusZZ);  FCF(9,7)  = C3*IusYX;  FCF(9,8)  = C3*IusZX;
  FCF(10,6) = C3*IusXY;  FCF(10,7) = C3*(IusXX + IusZZ);  FCF(10,8) = C3*IusZY;
  FCF(11,6) = C3*IusXZ;  FCF(11,7) = C3*IusYZ;  FCF(11,8) = C3*(IusYY + IusXX);
  // block44
  FCF(9,9)   = C3*(HstuYY + HstuZZ);  FCF(9,10)  = C3*HstuXY;  FCF(9,11)  = C3*HstuXZ;
  FCF(10,9)  = FCF(9,10);  FCF(10,10) = C3*(HstuXX + HstuZZ);  FCF(10,11) = C3*HstuYZ;
  FCF(11,9)  = FCF(9,11);  FCF(11,10) = FCF(10,11);  FCF(11,11) = C3*(HstuYY + HstuXX);

  // enhanced-strain constitutive coefficients
  double CssXX = C1*Jinv(0,0)*Jinv(0,0) + C3*(Jinv(0,1)*Jinv(0,1) + Jinv(0,2)*Jinv(0,2));
  double CssXY = C4*Jinv(0,0)*Jinv(0,1);
  double CssXZ = C4*Jinv(0,0)*Jinv(0,2);
  double CssYY = C1*Jinv(0,1)*Jinv(0,1) + C3*(Jinv(0,0)*Jinv(0,0) + Jinv(0,2)*Jinv(0,2));
  double CssYZ = C4*Jinv(0,1)*Jinv(0,2);
  double CssZZ = C1*Jinv(0,2)*Jinv(0,2) + C3*(Jinv(0,0)*Jinv(0,0) + Jinv(0,1)*Jinv(0,1));

  double CttXX = C1*Jinv(1,0)*Jinv(1,0) + C3*(Jinv(1,1)*Jinv(1,1) + Jinv(1,2)*Jinv(1,2));
  double CttXY = C4*Jinv(1,0)*Jinv(1,1);
  double CttXZ = C4*Jinv(1,0)*Jinv(1,2);
  double CttYY = C1*Jinv(1,1)*Jinv(1,1) + C3*(Jinv(1,0)*Jinv(1,0) + Jinv(1,2)*Jinv(1,2));
  double CttYZ = C4*Jinv(1,1)*Jinv(1,2);
  double CttZZ = C1*Jinv(1,2)*Jinv(1,2) + C3*(Jinv(1,0)*Jinv(1,0) + Jinv(1,1)*Jinv(1,1));

  double CuuXX = C1*Jinv(2,0)*Jinv(2,0) + C3*(Jinv(2,1)*Jinv(2,1) + Jinv(2,2)*Jinv(2,2));
  double CuuXY = C4*Jinv(2,0)*Jinv(2,1);
  double CuuXZ = C4*Jinv(2,0)*Jinv(2,2);
  double CuuYY = C1*Jinv(2,1)*Jinv(2,1) + C3*(Jinv(2,0)*Jinv(2,0) + Jinv(2,2)*Jinv(2,2));
  double CuuYZ = C4*Jinv(2,1)*Jinv(2,2);
  double CuuZZ = C1*Jinv(2,2)*Jinv(2,2) + C3*(Jinv(2,0)*Jinv(2,0) + Jinv(2,1)*Jinv(2,1));

  double CstXX = C1*Jinv(0,0)*Jinv(1,0) + C3*(Jinv(0,1)*Jinv(1,1) + Jinv(0,2)*Jinv(1,2));
  double CstXY = C2*Jinv(0,0)*Jinv(1,1) + C3*Jinv(0,1)*Jinv(1,0);
  double CstXZ = C2*Jinv(0,0)*Jinv(1,2) + C3*Jinv(0,2)*Jinv(1,0);
  double CstYX = C2*Jinv(0,1)*Jinv(1,0) + C3*Jinv(0,0)*Jinv(1,1);
  double CstYY = C1*Jinv(0,1)*Jinv(1,1) + C3*(Jinv(0,0)*Jinv(1,0) + Jinv(0,2)*Jinv(1,2));
  double CstYZ = C2*Jinv(0,1)*Jinv(1,2) + C3*Jinv(0,2)*Jinv(1,1);
  double CstZX = C2*Jinv(0,2)*Jinv(1,0) + C3*Jinv(0,0)*Jinv(1,2);
  double CstZY = C2*Jinv(0,2)*Jinv(1,1) + C3*Jinv(0,1)*Jinv(1,2);
  double CstZZ = C1*Jinv(0,2)*Jinv(1,2) + C3*(Jinv(0,0)*Jinv(1,0) + Jinv(0,1)*Jinv(1,1));

  double CsuXX = C1*Jinv(0,0)*Jinv(2,0) + C3*(Jinv(0,1)*Jinv(2,1) + Jinv(0,2)*Jinv(2,2));
  double CsuXY = C2*Jinv(0,0)*Jinv(2,1) + C3*Jinv(0,1)*Jinv(2,0);
  double CsuXZ = C2*Jinv(0,0)*Jinv(2,2) + C3*Jinv(0,2)*Jinv(2,0);
  double CsuYX = C2*Jinv(0,1)*Jinv(2,0) + C3*Jinv(0,0)*Jinv(2,1);
  double CsuYY = C1*Jinv(0,1)*Jinv(2,1) + C3*(Jinv(0,0)*Jinv(2,0) + Jinv(0,2)*Jinv(2,2));
  double CsuYZ = C2*Jinv(0,1)*Jinv(2,2) + C3*Jinv(0,2)*Jinv(2,1);
  double CsuZX = C2*Jinv(0,2)*Jinv(2,0) + C3*Jinv(0,0)*Jinv(2,2);
  double CsuZY = C2*Jinv(0,2)*Jinv(2,1) + C3*Jinv(0,1)*Jinv(2,2);
  double CsuZZ = C1*Jinv(0,2)*Jinv(2,2) + C3*(Jinv(0,0)*Jinv(2,0) + Jinv(0,1)*Jinv(2,1));

  double CtuXX = C1*Jinv(1,0)*Jinv(2,0) + C3*(Jinv(1,1)*Jinv(2,1) + Jinv(1,2)*Jinv(2,2));
  double CtuXY = C2*Jinv(1,0)*Jinv(2,1) + C3*Jinv(1,1)*Jinv(2,0);
  double CtuXZ = C2*Jinv(1,0)*Jinv(2,2) + C3*Jinv(1,2)*Jinv(2,0);
  double CtuYX = C2*Jinv(1,1)*Jinv(2,0) + C3*Jinv(1,0)*Jinv(2,1);
  double CtuYY = C1*Jinv(1,1)*Jinv(2,1) + C3*(Jinv(1,0)*Jinv(2,0) + Jinv(1,2)*Jinv(2,2));
  double CtuYZ = C2*Jinv(1,1)*Jinv(2,2) + C3*Jinv(1,2)*Jinv(2,1);
  double CtuZX = C2*Jinv(1,2)*Jinv(2,0) + C3*Jinv(1,0)*Jinv(2,2);
  double CtuZY = C2*Jinv(1,2)*Jinv(2,1) + C3*Jinv(1,1)*Jinv(2,2);
  double CtuZZ = C1*Jinv(1,2)*Jinv(2,2) + C3*(Jinv(1,0)*Jinv(2,0) + Jinv(1,1)*Jinv(2,1));

  Matrix FeCFe(9, 9), FeCFeInv(9, 9);
  // block11
  FeCFe(0,0) = CssXX*J0789;  FeCFe(0,1) = CssXY*J0789;  FeCFe(0,2) = CssXZ*J0789;
  FeCFe(1,0) = FeCFe(0,1);   FeCFe(1,1) = CssYY*J0789;  FeCFe(1,2) = CssYZ*J0789;
  FeCFe(2,0) = FeCFe(0,2);   FeCFe(2,1) = FeCFe(1,2);   FeCFe(2,2) = CssZZ*J0789;
  // block12
  FeCFe(0,3) = CstXX*J619;  FeCFe(0,4) = CstXY*J619;  FeCFe(0,5) = CstXZ*J619;
  FeCFe(1,3) = CstYX*J619;  FeCFe(1,4) = CstYY*J619;  FeCFe(1,5) = CstYZ*J619;
  FeCFe(2,3) = CstZX*J619;  FeCFe(2,4) = CstZY*J619;  FeCFe(2,5) = CstZZ*J619;
  // block13
  FeCFe(0,6) = CsuXX*J518;  FeCFe(0,7) = CsuXY*J518;  FeCFe(0,8) = CsuXZ*J518;
  FeCFe(1,6) = CsuYX*J518;  FeCFe(1,7) = CsuYY*J518;  FeCFe(1,8) = CsuYZ*J518;
  FeCFe(2,6) = CsuZX*J518;  FeCFe(2,7) = CsuZY*J518;  FeCFe(2,8) = CsuZZ*J518;
  // block21
  FeCFe(3,0) = CstXX*J619;  FeCFe(3,1) = CstYX*J619;  FeCFe(3,2) = CstZX*J619;
  FeCFe(4,0) = CstXY*J619;  FeCFe(4,1) = CstYY*J619;  FeCFe(4,2) = CstZY*J619;
  FeCFe(5,0) = CstXZ*J619;  FeCFe(5,1) = CstYZ*J619;  FeCFe(5,2) = CstZZ*J619;
  // block22
  FeCFe(3,3) = CttXX*J0879;  FeCFe(3,4) = CttXY*J0879;  FeCFe(3,5) = CttXZ*J0879;
  FeCFe(4,3) = FeCFe(3,4);   FeCFe(4,4) = CttYY*J0879;  FeCFe(4,5) = CttYZ*J0879;
  FeCFe(5,3) = FeCFe(3,5);   FeCFe(5,4) = FeCFe(4,5);   FeCFe(5,5) = CttZZ*J0879;
  // block23
  FeCFe(3,6) = CtuXX*J417;  FeCFe(3,7) = CtuXY*J417;  FeCFe(3,8) = CtuXZ*J417;
  FeCFe(4,6) = CtuYX*J417;  FeCFe(4,7) = CtuYY*J417;  FeCFe(4,8) = CtuYZ*J417;
  FeCFe(5,6) = CtuZX*J417;  FeCFe(5,7) = CtuZY*J417;  FeCFe(5,8) = CtuZZ*J417;
  // block31
  FeCFe(6,0) = CsuXX*J518;  FeCFe(6,1) = CsuYX*J518;  FeCFe(6,2) = CsuZX*J518;
  FeCFe(7,0) = CsuXY*J518;  FeCFe(7,1) = CsuYY*J518;  FeCFe(7,2) = CsuZY*J518;
  FeCFe(8,0) = CsuXZ*J518;  FeCFe(8,1) = CsuYZ*J518;  FeCFe(8,2) = CsuZZ*J518;
  // block32
  FeCFe(6,3) = CtuXX*J417;  FeCFe(6,4) = CtuYX*J417;  FeCFe(6,5) = CtuZX*J417;
  FeCFe(7,3) = CtuXY*J417;  FeCFe(7,4) = CtuYY*J417;  FeCFe(7,5) = CtuZY*J417;
  FeCFe(8,3) = CtuXZ*J417;  FeCFe(8,4) = CtuYZ*J417;  FeCFe(8,5) = CtuZZ*J417;
  // block33
  FeCFe(6,6) = CuuXX*J0978;  FeCFe(6,7) = CuuXY*J0978;  FeCFe(6,8) = CuuXZ*J0978;
  FeCFe(7,6) = FeCFe(6,7);   FeCFe(7,7) = CuuYY*J0978;  FeCFe(7,8) = CuuYZ*J0978;
  FeCFe(8,6) = FeCFe(6,8);   FeCFe(8,7) = FeCFe(7,8);   FeCFe(8,8) = CuuZZ*J0978;

  FeCFe.Invert(FeCFeInv);

  Matrix FeCFhg(9, 12);
  FeCFhg.Zero();
  // block11
  FeCFhg(0,0) = CstXX*J0789 + CssXX*J619;  FeCFhg(0,1) = CstXY*J0789 + CssXY*J619;  FeCFhg(0,2) = CstXZ*J0789 + CssXZ*J619;
  FeCFhg(1,0) = CstYX*J0789 + CssXY*J619;  FeCFhg(1,1) = CstYY*J0789 + CssYY*J619;  FeCFhg(1,2) = CstYZ*J0789 + CssYZ*J619;
  FeCFhg(2,0) = CstZX*J0789 + CssXZ*J619;  FeCFhg(2,1) = CstZY*J0789 + CssYZ*J619;  FeCFhg(2,2) = CstZZ*J0789 + CssZZ*J619;
  // block12
  FeCFhg(0,3) = CsuXX*J619 + CstXX*J518;  FeCFhg(0,4) = CsuXY*J619 + CstXY*J518;  FeCFhg(0,5) = CsuXZ*J619 + CstXZ*J518;
  FeCFhg(1,3) = CsuYX*J619 + CstYX*J518;  FeCFhg(1,4) = CsuYY*J619 + CstYY*J518;  FeCFhg(1,5) = CsuYZ*J619 + CstYZ*J518;
  FeCFhg(2,3) = CsuZX*J619 + CstZX*J518;  FeCFhg(2,4) = CsuZY*J619 + CstZY*J518;  FeCFhg(2,5) = CsuZZ*J619 + CstZZ*J518;
  // block13
  FeCFhg(0,6) = CsuXX*J0789 + CssXX*J518;  FeCFhg(0,7) = CsuXY*J0789 + CssXY*J518;  FeCFhg(0,8) = CsuXZ*J0789 + CssXZ*J518;
  FeCFhg(1,6) = CsuYX*J0789 + CssXY*J518;  FeCFhg(1,7) = CsuYY*J0789 + CssYY*J518;  FeCFhg(1,8) = CsuYZ*J0789 + CssYZ*J518;
  FeCFhg(2,6) = CsuZX*J0789 + CssXZ*J518;  FeCFhg(2,7) = CsuZY*J0789 + CssYZ*J518;  FeCFhg(2,8) = CsuZZ*J0789 + CssZZ*J518;
  // block21
  FeCFhg(3,0) = CstXX*J0879 + CttXX*J619;  FeCFhg(3,1) = CstYX*J0879 + CttXY*J619;  FeCFhg(3,2) = CstZX*J0879 + CttXZ*J619;
  FeCFhg(4,0) = CstXY*J0879 + CttXY*J619;  FeCFhg(4,1) = CstYY*J0879 + CttYY*J619;  FeCFhg(4,2) = CstZY*J0879 + CttYZ*J619;
  FeCFhg(5,0) = CstXZ*J0879 + CttXZ*J619;  FeCFhg(5,1) = CstYZ*J0879 + CttYZ*J619;  FeCFhg(5,2) = CstZZ*J0879 + CttZZ*J619;
  // block22
  FeCFhg(3,3) = CtuXX*J0879 + CttXX*J417;  FeCFhg(3,4) = CtuXY*J0879 + CttXY*J417;  FeCFhg(3,5) = CtuXZ*J0879 + CttXZ*J417;
  FeCFhg(4,3) = CtuYX*J0879 + CttXY*J417;  FeCFhg(4,4) = CtuYY*J0879 + CttYY*J417;  FeCFhg(4,5) = CtuYZ*J0879 + CttYZ*J417;
  FeCFhg(5,3) = CtuZX*J0879 + CttXZ*J417;  FeCFhg(5,4) = CtuZY*J0879 + CttYZ*J417;  FeCFhg(5,5) = CtuZZ*J0879 + CttZZ*J417;
  // block23
  FeCFhg(3,6) = CtuXX*J619 + CstXX*J417;  FeCFhg(3,7) = CtuXY*J619 + CstYX*J417;  FeCFhg(3,8) = CtuXZ*J619 + CstZX*J417;
  FeCFhg(4,6) = CtuYX*J619 + CstXY*J417;  FeCFhg(4,7) = CtuYY*J619 + CstYY*J417;  FeCFhg(4,8) = CtuYZ*J619 + CstZY*J417;
  FeCFhg(5,6) = CtuZX*J619 + CstXZ*J417;  FeCFhg(5,7) = CtuZY*J619 + CstYZ*J417;  FeCFhg(5,8) = CtuZZ*J619 + CstZZ*J417;
  // block31
  FeCFhg(6,0) = CtuXX*J518 + CsuXX*J417;  FeCFhg(6,1) = CtuYX*J518 + CsuYX*J417;  FeCFhg(6,2) = CtuZX*J518 + CsuZX*J417;
  FeCFhg(7,0) = CtuXY*J518 + CsuXY*J417;  FeCFhg(7,1) = CtuYY*J518 + CsuYY*J417;  FeCFhg(7,2) = CtuZY*J518 + CsuZY*J417;
  FeCFhg(8,0) = CtuXZ*J518 + CsuXZ*J417;  FeCFhg(8,1) = CtuYZ*J518 + CsuYZ*J417;  FeCFhg(8,2) = CtuZZ*J518 + CsuZZ*J417;
  // block32
  FeCFhg(6,3) = CtuXX*J0978 + CuuXX*J417;  FeCFhg(6,4) = CtuYX*J0978 + CuuXY*J417;  FeCFhg(6,5) = CtuZX*J0978 + CuuXZ*J417;
  FeCFhg(7,3) = CtuXY*J0978 + CuuXY*J417;  FeCFhg(7,4) = CtuYY*J0978 + CuuYY*J417;  FeCFhg(7,5) = CtuZY*J0978 + CuuYZ*J417;
  FeCFhg(8,3) = CtuXZ*J0978 + CuuXZ*J417;  FeCFhg(8,4) = CtuYZ*J0978 + CuuYZ*J417;  FeCFhg(8,5) = CtuZZ*J0978 + CuuZZ*J417;
  // block33
  FeCFhg(6,6) = CsuXX*J0978 + CuuXX*J518;  FeCFhg(6,7) = CsuYX*J0978 + CuuXY*J518;  FeCFhg(6,8) = CsuZX*J0978 + CuuXZ*J518;
  FeCFhg(7,6) = CsuXY*J0978 + CuuXY*J518;  FeCFhg(7,7) = CsuYY*J0978 + CuuYY*J518;  FeCFhg(7,8) = CsuZY*J0978 + CuuYZ*J518;
  FeCFhg(8,6) = CsuXZ*J0978 + CuuXZ*J518;  FeCFhg(8,7) = CsuYZ*J0978 + CuuYZ*J518;  FeCFhg(8,8) = CsuZZ*J0978 + CuuZZ*J518;

  Matrix KuT(12, 9);
  KuT = transpose(9, 12, FeCFhg);

  Matrix interior(12, 12);
  interior = FCF - KuT * FeCFeInv * FeCFhg;

  Matrix Kstab(24, 24);
  Kstab.Zero();
  Kstab.addMatrixTripleProduct(1.0, Mben, interior, 1.0);

  // persist the constant operators
  if (sspBnot == 0)  sspBnot  = new Matrix(6, 24);
  if (sspKstab == 0) sspKstab = new Matrix(24, 24);
  *sspBnot  = Bnot;
  *sspKstab = Kstab;
  sspVol    = mVol;
}

//----------------------------------------------------------------------
// formSSP — assemble the ssp tangent / residual from the constant operators:
//   K = Kstab + V * Bnot^T C Bnot          (C = current centroid tangent)
//   f = Kstab * u + V * Bnot^T * sigma - f_body
// The centroid material (materialPointers[0]) drives the constitutive update;
// strain was set in update() as Bnot*u. Body force uses the 2x2x2 N integral
// (consistent with the std/bbar paths).  // Ladruno
//----------------------------------------------------------------------
void
LadrunoBrick::formSSP(int tang_flag, bool useInitialTangent)
{
  if (sspKstab == 0) buildSSP();   // safety (normally built in setDomain)

  computeBasis();
  const Vector &uCore = this->computeLocalDisp();   // identity for linear

  stiff.Zero();
  resid.Zero();
  static thread_local Vector bodyForce(24);   // external (global-frame) body load  // Ladruno (COROT-1)
  bodyForce.Zero();

  // Ladruno — Tier-A: degrade the constant elastic stabilization with damage
  // (1.0 for non-softening materials). The membrane terms below are NOT scaled —
  // they already carry the true (degraded) material C and stress; only the
  // artificial enhanced-strain Kstab is softened so a cracked element can localize.
  // The initial-tangent assembly keeps the full elastic Kstab (s=1) so the
  // predictor stiffness stays well-conditioned.
  //
  // NB `ssp` is the ONLY formulation whose Kstab is frozen elastic — it is
  // condensed once from C(0) in buildSSP. URI+STIFFNESS sizes its kappa from the
  // CURRENT tangent shear dd(3,3) (see formUri), so it already tracks a
  // plastifying material without any damage channel. For a non-softening
  // material the frozen Kstab here does leave `ssp` over-stiff, but the effect
  // is a DISCRETIZATION quantity that converges away: the elastic-calibrated
  // load bias vs `bbar` in a fully-plastified J2 hinge is +77% / +45% / +15% at
  // 2 / 4 / 8 elements through the bending depth. (The Ehg/W_ext share over the
  // same sweep is 29 / 15.5 / 5.7% — a trend diagnostic only; it is NOT a bound
  // on the force error, which exceeds it ~2.5-3x.) ADR §3.1 has the full study,
  // incl. why nd>=4 avoids the never-plastifies trap but is NOT accurate enough
  // to report a hinge capacity from.
  //
  // If that bias matters for your model, the fix is a different FORMULATION, not
  // a knob here: `-formulation eas` re-condenses K* from the CURRENT tangent at 8
  // live GPs every assembly (formEAStrue) and biases +7.5 / +1.0 / -1.5% on the
  // same meshes, versus ssp's +77 / +45 / +15%. A scalar s*Kstab_elastic option
  // could NOT reproduce that — the plastic tangent is not a scalar multiple of
  // C(0); its shape changes (deviatoric collapse, bulk retained). Deliberately
  // no `-hgScale`-style flag: see ADR 20, where exactly that shape of knob was
  // shipped for `eas` and then removed for degrading convergence.
  const double sHg = useInitialTangent ? 1.0 : this->damageScale();

  if (tang_flag == 1) {
    const Matrix &C = useInitialTangent ? materialPointers[0]->getInitialTangent()
                                        : materialPointers[0]->getTangent();
    stiff = *sspKstab;
    stiff *= sHg;
    stiff.addMatrixTripleProduct(1.0, *sspBnot, C, sspVol);
  }

  if (!useInitialTangent) {
    // stabilization + membrane internal force
    resid.addMatrixVector(0.0, *sspKstab, uCore, sHg);
    const Vector &stress = materialPointers[0]->getStress();
    resid.addMatrixTransposeVector(1.0, *sspBnot, stress, sspVol);

    // body force: 2x2x2 Gauss integral of b * N_I (matches std/bbar)
    double xsj;
    static thread_local double shpBF[4][8];
    int cnt = 0;
    for (int gi = 0; gi < 2; gi++)
      for (int gj = 0; gj < 2; gj++)
        for (int gk = 0; gk < 2; gk++) {
          double gp[3] = {sg[gi], sg[gj], sg[gk]};
          shp3d(gp, xsj, shpBF, xl);
          double dvolBF = wg[cnt] * xsj;
          for (int j = 0; j < 8; j++)
            for (int p = 0; p < 3; p++) {
              // global-frame body load kept out of the corotated core force  // Ladruno (COROT-1)
              if (applyLoad == 0)
                bodyForce(3 * j + p) -= dvolBF * b[p] * shpBF[3][j];
              else
                bodyForce(3 * j + p) -= dvolBF * appliedB[p] * shpBF[3][j];
            }
          cnt++;
        }
  }

  // seam 3: globalize core-frame f/K to global DOFs (identity for -geom linear)
  static thread_local Vector zeroF(24);
  const Vector &fCore = useInitialTangent ? zeroF : resid;
  if (tang_flag == 1)
    theGeom->globalizeStiff(stiff, fCore, stiff);
  if (!useInitialTangent) {
    theGeom->globalizeForce(resid, resid);
    resid += bodyForce;          // global-frame body load, added AFTER globalize  // Ladruno (COROT-1)
  }
}

//----------------------------------------------------------------------
// eas (true Simo-Rifai) — buildEAStrue: cache the centroid Jacobian inverse and
// determinant for the (j0/j) sym[J0^-T E_i] enhanced-mode map. Geometry-only and
// (small strain) constant, so computed once in setDomain and rebuilt on the
// receive side. Mirrors the Jacobian-at-center step of buildSSP.  // Ladruno
//----------------------------------------------------------------------
void
LadrunoBrick::buildEAStrue(void)
{
  Matrix mNodeCrd(3, 8);
  for (int n = 0; n < 8; n++) {
    const Vector &crd = nodePointers[n]->getCrds();
    mNodeCrd(0, n) = crd(0);
    mNodeCrd(1, n) = crd(1);
    mNodeCrd(2, n) = crd(2);
  }

  // dN/dxi at the element center (Brick node order; trilinear ±0.125 pattern,
  // identical to buildSSP so easJ0inv matches the shp3d geometry used by computeB)
  Matrix dNloc(8, 3);
  dNloc(0,0)=-0.125; dNloc(1,0)= 0.125; dNloc(2,0)= 0.125; dNloc(3,0)=-0.125;
  dNloc(4,0)=-0.125; dNloc(5,0)= 0.125; dNloc(6,0)= 0.125; dNloc(7,0)=-0.125;
  dNloc(0,1)=-0.125; dNloc(1,1)=-0.125; dNloc(2,1)= 0.125; dNloc(3,1)= 0.125;
  dNloc(4,1)=-0.125; dNloc(5,1)=-0.125; dNloc(6,1)= 0.125; dNloc(7,1)= 0.125;
  dNloc(0,2)=-0.125; dNloc(1,2)=-0.125; dNloc(2,2)=-0.125; dNloc(3,2)=-0.125;
  dNloc(4,2)= 0.125; dNloc(5,2)= 0.125; dNloc(6,2)= 0.125; dNloc(7,2)= 0.125;

  Matrix J0(3, 3);
  J0 = mNodeCrd * dNloc;       // J0(i,j) = dx_i/dxi_j at the centroid
  easJ0det = J0(0,0) * (J0(1,1)*J0(2,2) - J0(1,2)*J0(2,1))
           - J0(0,1) * (J0(1,0)*J0(2,2) - J0(1,2)*J0(2,0))
           + J0(0,2) * (J0(1,0)*J0(2,1) - J0(1,1)*J0(2,0));

  // Scale-invariant degeneracy test — normalize by max-column CUBED, not the
  // column product. |det| / (||c0|| ||c1|| ||c2||) detects only axis
  // collinearity/coplanarity of DIRECTIONS and is BLIND to axis COLLAPSE: a
  // brick squashed flat leaves one microscopic (fp-residue) column, det and
  // the column product shrink TOGETHER, the old ratio stays ~1, and
  // easJ0inv ~ 1/||c_min|| silently NaNs the enhanced Newton (2D twin found by
  // the post-merge adversarial battery, 2026-07-20; analyze() returned 0 on
  // NaN). |det| / max_i(||c_i||)^3 = (||c_min|| ||c_mid|| / ||c_max||^2) *
  // |angle factor| catches collapse AND coplanarity, stays size-invariant, and
  // passes healthy thin slabs (1e-8-thickness ratio -> 1e-8 >> 1e-10).  // Ladruno
  double col0 = sqrt(J0(0,0)*J0(0,0) + J0(1,0)*J0(1,0) + J0(2,0)*J0(2,0));
  double col1 = sqrt(J0(0,1)*J0(0,1) + J0(1,1)*J0(1,1) + J0(2,1)*J0(2,1));
  double col2 = sqrt(J0(0,2)*J0(0,2) + J0(1,2)*J0(1,2) + J0(2,2)*J0(2,2));
  double cmax = (col0 > col1) ? col0 : col1;
  if (col2 > cmax) cmax = col2;
  double scale = cmax * cmax * cmax;
  easDegenerate = (scale <= 0.0) || (fabs(easJ0det) < 1.0e-10 * scale);
  if (easDegenerate) {
    LadrunoOutputGuard ladrunoGuard;   // Ladruno WP-260f: may run on a worker thread
    opserr << "WARNING LadrunoBrick::buildEAStrue() - element " << this->getTag()
           << ": near-degenerate centroid Jacobian (det=" << easJ0det
           << ", volume-ratio=" << (scale > 0.0 ? fabs(easJ0det) / scale : 0.0)
           << "); -formulation eas will refuse to form terms for this element\n";
    easJ0inv.Zero();           // never read (formEAStrue guard refuses first);
                               // avoid J0.Invert on a singular J0 (undefined
                               // contents) so easJ0inv stays finite.  // Ladruno
  } else {
    J0.Invert(easJ0inv);       // easJ0inv(b,k) = dxi_b/dx_k
  }
}

//----------------------------------------------------------------------
// eas — computeMenh: the 6x9 enhanced-strain operator M at a Gauss point
// (Voigt {xx,yy,zz,xy,yz,zx}, engineering shear). E9 = 3 natural-direction
// incompatible bubbles x 3 dofs (Wilson lineage = the 3-D lift of
// EnhancedQuad::computeBenhanced). For bubble b the physical mode gradient is
//   g_k = J0inv(b,k) * (xi_b / j)         (ADR 19 eq E.8, the one-sided J0^-T map)
// and column (3b+i) is the symmetric gradient of the displacement e_i * N_b.  // Ladruno
//----------------------------------------------------------------------
void
LadrunoBrick::computeMenh(const double gp[3], double jdet, Matrix &M)
{
  M.Zero();
  for (int b = 0; b < 3; b++) {            // bubble = natural direction xi/eta/zeta
    double scale = gp[b] / jdet;           // (j0 folded into dvol, as in EnhancedQuad)
    double g[3];
    for (int k = 0; k < 3; k++)
      g[k] = easJ0inv(b, k) * scale;
    for (int i = 0; i < 3; i++) {          // dof = displacement direction of the bubble
      int col = 3 * b + i;
      M(0, col) = (i == 0) ? g[0] : 0.0;   // eps_xx = du_x/dx
      M(1, col) = (i == 1) ? g[1] : 0.0;   // eps_yy
      M(2, col) = (i == 2) ? g[2] : 0.0;   // eps_zz
      M(3, col) = ((i == 0) ? g[1] : 0.0) + ((i == 1) ? g[0] : 0.0);  // gamma_xy
      M(4, col) = ((i == 1) ? g[2] : 0.0) + ((i == 2) ? g[1] : 0.0);  // gamma_yz
      M(5, col) = ((i == 2) ? g[0] : 0.0) + ((i == 0) ? g[2] : 0.0);  // gamma_zx
    }
  }
}

//----------------------------------------------------------------------
// eas — formEAStrue: true Simo-Rifai assembly. Full 2x2x2 integration; at each GP
// the total strain is eps = B*u + M*alpha. An inner Newton solves the 9 enhanced
// parameters alpha so the internal condition int M^T sigma = 0 holds (d fixed),
// then the parameters are statically condensed:
//   K* = Kdd - Kda Kaa^-1 Kad,   f* = int B^T sigma   (the inner Newton drives
// h = int M^T sigma -> 0 so the f* condensation term vanishes — the EnhancedQuad
// contract). Routed through the seam-3 globalize (identity for -geom linear). The
// useInitialTangent path condenses the INITIAL elastic tangent at alpha=0 (no
// Newton), mirroring EnhancedQuad::getInitialStiff.  // Ladruno
//----------------------------------------------------------------------
// Returns nonzero on failure (material setTrialStrain rejection, Newton
// non-convergence, or a singular Kaa from Matrix::Solve) so update() can
// propagate it -- mirrors the LadrunoQuad eas hardening pass.  // Ladruno
int
LadrunoBrick::formEAStrue(int tang_flag, bool useInitialTangent)
{
  int status = 0;
  static const int    maxIters = 12;
  // RELATIVE inner-Newton tolerance: converge when ||int M^T sigma|| drops to
  // tolRel of its first-iteration value (+ a tiny absolute floor for the case where
  // alpha already satisfies it, e.g. a uniform-strain state where the first residual
  // is ~0). An ABSOLUTE tol fails here — ||int M^T sigma|| has units of force×length²,
  // so its converged (machine-relative) magnitude scales with E and the mesh size; a
  // fixed 1e-10 is unreachable for steel-scale problems (spurious non-convergence).  // Ladruno
  static const double tolRel = 1.0e-8;
  static const double tolAbs = 1.0e-12;
  // NOISE floor: residE is the near-cancelling sum of per-GP M^T sigma dV terms,
  // so its entries carry roundoff proportional to the magnitude of those terms
  // (rScale = sum of per-GP ||M^T sigma dV||). Below tolNoise*rScale the residual
  // is fp noise, not signal -- without this the fixed tolAbs floor is unreachable
  // for large-unit (SI steel/soil) models and every assembly re-entry spins the
  // full maxIters on noise.  // Ladruno
  static const double tolNoise = 1.0e-12;

  if (easJ0det == 0.0) buildEAStrue();       // safety (normally cached in setDomain)

  computeBasis();
  const Vector &uCore = this->computeLocalDisp();   // identity for -geom linear

  stiff.Zero();
  resid.Zero();

  // buildEAStrue() flags a (scale-invariant) near-degenerate centroid Jacobian
  // but can't report failure itself -- it's called from setDomain() with no
  // status channel. Thread that flag into THIS status-propagation chain instead
  // of silently baking inf/NaN from computeMenh's 1/jdet into every
  // enhanced-strain operator below. stiff/resid are already zeroed above so this
  // returns a clean (not stale) result.
  if (easDegenerate) {
    LadrunoOutputGuard ladrunoGuard;   // Ladruno WP-260f: may run on a worker thread
    opserr << "WARNING LadrunoBrick::formEAStrue() - element " << this->getTag()
           << ": refusing to form eas terms on a near-degenerate element\n";
    return -1;
  }

  // precompute shape functions, |J|, dvol and natural coords at the 8 GPs
  static thread_local double Shape[4][8][8];
  static thread_local double dvol[8];
  static thread_local double jdetGP[8];
  static thread_local double gpNat[8][3];
  {
    double xsj;
    static thread_local double shpTmp[4][8];
    int cnt = 0;
    for (int gi = 0; gi < 2; gi++)
      for (int gj = 0; gj < 2; gj++)
        for (int gk = 0; gk < 2; gk++) {
          gpNat[cnt][0] = sg[gi]; gpNat[cnt][1] = sg[gj]; gpNat[cnt][2] = sg[gk];
          double gp[3] = {sg[gi], sg[gj], sg[gk]};
          shp3d(gp, xsj, shpTmp, xl);
          for (int p = 0; p < 4; p++)
            for (int q = 0; q < 8; q++)
              Shape[p][q][cnt] = shpTmp[p][q];
          jdetGP[cnt] = xsj;
          dvol[cnt]   = wg[cnt] * xsj;
          cnt++;
        }
  }

  static thread_local Matrix B(6, 24), M(6, 9);
  static thread_local Matrix dd(6, 6), DB(6, 24), DM(6, 9);
  static thread_local Matrix Kaa(9, 9), Kda(24, 9), Kad(9, 24), KaaInvKad(9, 24);
  static thread_local Vector residE(9), dalpha(9), strain(6), stress(6), contrib(9);
  static thread_local double shp[4][8];

  // helper macro-ish: build the compatible 6x24 B at the current saved GP `g`
  // (filled inline below to avoid a member; computeB returns the 6x3 node block)

  // -------- getInitialStiff: condensed initial elastic tangent at alpha=0 --------
  if (useInitialTangent) {
    static thread_local Vector zeroF(24);
    Kaa.Zero(); Kda.Zero(); Kad.Zero();
    for (int g = 0; g < 8; g++) {
      for (int p = 0; p < 4; p++) for (int q = 0; q < 8; q++) shp[p][q] = Shape[p][q][g];
      B.Zero();
      for (int node = 0; node < 8; node++) {
        const Matrix &Bn = computeB(node, shp);
        for (int r = 0; r < 6; r++) for (int c = 0; c < 3; c++) B(r, 3*node + c) = Bn(r, c);
      }
      computeMenh(gpNat[g], jdetGP[g], M);
      dd = materialPointers[g]->getInitialTangent();
      dd *= dvol[g];
      DB.addMatrixProduct(0.0, dd, B, 1.0);
      DM.addMatrixProduct(0.0, dd, M, 1.0);
      stiff.addMatrixTransposeProduct(1.0, B, DB, 1.0);   // Kdd += B^T dd B
      Kda.addMatrixTransposeProduct(1.0, B, DM, 1.0);     //     += B^T dd M
      Kad.addMatrixTransposeProduct(1.0, M, DB, 1.0);     //     += M^T dd B
      Kaa.addMatrixTransposeProduct(1.0, M, DM, 1.0);     //     += M^T dd M
    }
    if (Kaa.Solve(Kad, KaaInvKad) != 0) {
      LadrunoOutputGuard ladrunoGuard;   // Ladruno WP-260f: may run on a worker thread
      opserr << "WARNING LadrunoBrick::formEAStrue() - element " << this->getTag()
             << ": singular enhanced-stiffness Kaa in getInitialStiff (returning "
                "uncondensed Kdd)\n";
      theGeom->globalizeStiff(stiff, zeroF, stiff);
      return -1;
    }
    stiff.addMatrixProduct(1.0, Kda, KaaInvKad, -1.0);    // K* = Kdd - Kda Kaa^-1 Kad
    theGeom->globalizeStiff(stiff, zeroF, stiff);
    return 0;
  }

  // -------- inner Newton: solve alpha s.t. int M^T sigma = 0 (d fixed) --------
  int count = 0;
  double r0 = -1.0;          // first-iteration ||residE|| (sets the relative scale)
  double rPrev = -1.0;       // previous-iteration ||residE|| (stagnation detection)
  while (true) {
    residE.Zero();
    Kaa.Zero();
    double rScale = 0.0;       // sum of per-GP ||M^T sigma dV|| (noise scale)
    for (int g = 0; g < 8; g++) {
      for (int p = 0; p < 4; p++) for (int q = 0; q < 8; q++) shp[p][q] = Shape[p][q][g];
      B.Zero();
      for (int node = 0; node < 8; node++) {
        const Matrix &Bn = computeB(node, shp);
        for (int r = 0; r < 6; r++) for (int c = 0; c < 3; c++) B(r, 3*node + c) = Bn(r, c);
      }
      computeMenh(gpNat[g], jdetGP[g], M);
      strain.addMatrixVector(0.0, B, uCore, 1.0);     // eps = B*u
      strain.addMatrixVector(1.0, M, alpha, 1.0);     //     + M*alpha
      // Ladruno (ADR-86b): was a blanket `!= 0`, which carries the regression class
      // the sentinel exists for -- `ASDConcrete3DMaterial` returns
      // EC_IMPLEX_Error_Control = -10 (ASDConcrete3DMaterial.cpp:61, :1681) as a
      // BENIGN IMPL-EX advisory, and ADR-33/34's rule is that such a code must not
      // fail the step. Only the explicit refusal does. This loop already completes
      // (it sets `status` rather than returning), which is the shape the four
      // update() paths were changed to match.
      if (materialPointers[g]->setTrialStrain(strain)
            == LADRUNO_MATERIAL_REFUSED) {                    // Ladruno (ADR-86b)
        LadrunoOutputGuard ladrunoGuard;   // Ladruno WP-260f: may run on a worker thread
        opserr << "WARNING LadrunoBrick::formEAStrue() - element " << this->getTag()
               << ": material " << g << " REFUSED the trial strain (increment not"
                  " integrated); failing the step so it can be cut\n";
        status = -1;
      }
      stress = materialPointers[g]->getStress();
      stress *= dvol[g];
      dd = materialPointers[g]->getTangent();
      dd *= dvol[g];
      contrib.addMatrixTransposeVector(0.0, M, stress, 1.0);   // M^T sigma (this GP)
      rScale += contrib.Norm();
      residE.addVector(1.0, contrib, -1.0);                    // residE += -(M^T sigma)
      DM.addMatrixProduct(0.0, dd, M, 1.0);
      Kaa.addMatrixTransposeProduct(1.0, M, DM, 1.0);          // Kaa += M^T dd M
    }
    double r = residE.Norm();
    if (count == 0) r0 = r;                          // scale from the first residual
    // converged: relative to r0, with an absolute + scale-aware noise floor.
    // Tested from count==0 on purpose: formEAStrue re-enters on EVERY assembly
    // (update() and formResidAndTangent), so it routinely starts from an
    // already-converged alpha where r0 is at the noise floor; forcing an update
    // there solves a pure-roundoff RHS and can never satisfy a test with no
    // reachable floor -- the maxIters warning then fires on every assembly of
    // every element.
    if (r <= tolRel * r0 + tolAbs + tolNoise * rScale)
      break;
    // stagnation: a step that fails to reduce ||r|| while no worse than entry means
    // roundoff dominates -- accept best-available alpha silently (the same
    // acceptance the maxIters path makes) instead of burning the remaining
    // iterations on noise.
    if (count >= 1 && r >= rPrev && r <= r0)
      break;
    if (count >= maxIters) {
      // Not propagated as a hard failure: r is typically already within noise
      // of tolAbs at this point (a marginal relative-tolerance miss, not true
      // divergence) -- e.g. under path-dependent softening (J2 + Lemaitre
      // damage) residual noise can tip r just over the floor on the last
      // iteration. Escalating this to update() failure breaks otherwise-valid
      // analysis steps; the warning plus best-available alpha is intentional.
      LadrunoOutputGuard ladrunoGuard;   // Ladruno WP-260f: may run on a worker thread
      opserr << "LadrunoBrick::formEAStrue - element " << this->getTag()
             << ": enhanced-strain Newton did not converge in " << maxIters
             << " iters (||r||=" << r << ", r0=" << r0 << ")\n";
      break;
    }
    dalpha.Zero();
    if (Kaa.Solve(residE, dalpha) != 0) {     // dalpha = -Kaa^-1 h  (residE = -h)
      LadrunoOutputGuard ladrunoGuard;   // Ladruno WP-260f: may run on a worker thread
      opserr << "WARNING LadrunoBrick::formEAStrue() - element " << this->getTag()
             << ": singular enhanced-stiffness Kaa in the inner Newton loop\n";
      status = -1;
      break;
    }
    alpha += dalpha;
    rPrev = r;
    count++;
  }

  // -------- final assembly at converged alpha (Kaa preserved from the loop) ------
  static thread_local Vector bodyForce(24);
  bodyForce.Zero();
  Kda.Zero(); Kad.Zero();
  for (int g = 0; g < 8; g++) {
    for (int p = 0; p < 4; p++) for (int q = 0; q < 8; q++) shp[p][q] = Shape[p][q][g];
    B.Zero();
    for (int node = 0; node < 8; node++) {
      const Matrix &Bn = computeB(node, shp);
      for (int r = 0; r < 6; r++) for (int c = 0; c < 3; c++) B(r, 3*node + c) = Bn(r, c);
    }
    computeMenh(gpNat[g], jdetGP[g], M);
    stress = materialPointers[g]->getStress();
    stress *= dvol[g];
    resid.addMatrixTransposeVector(1.0, B, stress, 1.0);   // f_int += B^T sigma
    // body / self-weight (2x2x2 N integral), kept OUT of the corotated core force
    for (int node = 0; node < 8; node++)
      for (int pp = 0; pp < 3; pp++) {
        if (applyLoad == 0) bodyForce(3*node + pp) -= dvol[g] * b[pp]       * shp[3][node];
        else                bodyForce(3*node + pp) -= dvol[g] * appliedB[pp] * shp[3][node];
      }
    if (tang_flag == 1) {
      dd = materialPointers[g]->getTangent();
      dd *= dvol[g];
      DB.addMatrixProduct(0.0, dd, B, 1.0);
      DM.addMatrixProduct(0.0, dd, M, 1.0);
      stiff.addMatrixTransposeProduct(1.0, B, DB, 1.0);   // Kdd
      Kda.addMatrixTransposeProduct(1.0, B, DM, 1.0);
      Kad.addMatrixTransposeProduct(1.0, M, DB, 1.0);
    }
  }

  if (tang_flag == 1) {
    if (Kaa.Solve(Kad, KaaInvKad) != 0) {                 // Kaa from the inner loop
      LadrunoOutputGuard ladrunoGuard;   // Ladruno WP-260f: may run on a worker thread
      opserr << "WARNING LadrunoBrick::formEAStrue() - element " << this->getTag()
             << ": singular enhanced-stiffness Kaa in final condensation (returning "
                "uncondensed Kdd)\n";
      status = -1;
    } else {
      stiff.addMatrixProduct(1.0, Kda, KaaInvKad, -1.0);  // K* = Kdd - Kda Kaa^-1 Kad
    }
  }

  // seam 3: globalize core-frame f/K to global DOFs (identity for -geom linear)
  if (tang_flag == 1)
    theGeom->globalizeStiff(stiff, resid, stiff);
  theGeom->globalizeForce(resid, resid);
  resid += bodyForce;

  return status;
}

//----------------------------------------------------------------------

Matrix  LadrunoBrick::transpose(int dim1, int dim2, const Matrix &M)
{
  Matrix Mtran(dim2, dim1);
  for (int i = 0; i < dim1; i++)
    for (int j = 0; j < dim2; j++)
      Mtran(j, i) = M(i, j);
  return Mtran;
}

//----------------------------------------------------------------------
// sendSelf / recvSelf
//----------------------------------------------------------------------
int  LadrunoBrick::sendSelf(int commitTag, Channel &theChannel)
{
  int res = 0;
  int dataTag = this->getDbTag();
  int matDbTag;

  static ID idData(29);

  idData(24) = this->getTag();
  if (alphaM != 0 || betaK != 0 || betaK0 != 0 || betaKc != 0)
    idData(25) = 1;
  else
    idData(25) = 0;

  for (int i = 0; i < 8; i++) {
    idData(i) = materialPointers[i]->getClassTag();
    matDbTag = materialPointers[i]->getDbTag();
    if (matDbTag == 0) {
      matDbTag = theChannel.getDbTag();
      if (matDbTag != 0)
        materialPointers[i]->setDbTag(matDbTag);
    }
    idData(i + 8) = matDbTag;
  }

  for (int i = 0; i < 8; i++)
    idData(16 + i) = connectedExternalNodes(i);

  idData(26) = 0;
  idData(27) = 0;
  if (theDamping[0]) {
    idData(26) = theDamping[0]->getClassTag();
    int dbTag = theDamping[0]->getDbTag();
    if (dbTag == 0) {
      dbTag = theChannel.getDbTag();
      if (dbTag != 0)
        for (int i = 0; i < 8; i++)
          theDamping[i]->setDbTag(dbTag);
    }
    idData(27) = dbTag;
  }

  // formulation + massType + hourglass type + geometry method packed into one
  // int slot. geometry method id is x1000; Linear=0 => byte-identical to a
  // pre-seam stream.  // Ladruno
  idData(28) = static_cast<int>(formulation)
             + 10 * massType
             + 100 * static_cast<int>(hourglassType)
             + 1000 * theGeom->getMethodID();

  res += theChannel.sendID(dataTag, commitTag, idData);
  if (res < 0) {
    opserr << "WARNING LadrunoBrick::sendSelf() - " << this->getTag() << " failed to send ID\n";
    return res;
  }

  static Vector dData(14);
  dData(0) = alphaM;
  dData(1) = betaK;
  dData(2) = betaK0;
  dData(3) = betaKc;
  dData(4) = b[0];
  dData(5) = b[1];
  dData(6) = b[2];
  dData(7) = hourglassCoeff;
  dData(8) = hgDissipated;   // Ladruno — viscous-hourglass dissipation accumulator
  dData(9)  = bulkVisc_b1;   // Ladruno (W2-E1): bulk-viscosity coeffs
  dData(10) = bulkVisc_b2;
  dData(11) = hgFloor;        // Ladruno (C3a)
  dData(12) = hgDamageMode;
  dData(13) = hgOmegaShadow;

  if (theChannel.sendVector(dataTag, commitTag, dData) < 0) {
    opserr << "LadrunoBrick::sendSelf() - failed to send double data\n";
    return -1;
  }

  // Ladruno — eas: ship the committed enhanced parameters as an EXTRA guarded
  // Vector(9), only for -formulation eas. std/bbar/uri/ssp send nothing here, so
  // their stream stays byte-identical. (idData(25) is the Rayleigh-damping flag,
  // NOT a version slot — the formulation ordinal in idData(28) gates the recv.)
  if (formulation == Formulation::EAS) {
    if (theChannel.sendVector(dataTag, commitTag, alphaCommit) < 0) {
      opserr << "LadrunoBrick::sendSelf() - failed to send eas alpha\n";
      return -1;
    }
  }

  // Ladruno (ADR 79) — hypo: ship the committed accumulated feed strain as an
  // EXTRA guarded Vector(48), gated on the geometry method id in idData(28)
  // (the eas-alpha pattern — non-hypo streams stay byte-identical; eas+hypo
  // cannot co-occur, parser-refused, so the guarded-send order is fixed).
  if (this->isHypo()) {
    static Vector hypoData(48);
    for (int g = 0; g < 8; g++)
      for (int c = 0; c < 6; c++)
        hypoData(6*g + c) = hypoFeedCommit[g][c];
    if (theChannel.sendVector(dataTag, commitTag, hypoData) < 0) {
      opserr << "LadrunoBrick::sendSelf() - failed to send hypo feed strain\n";
      return -1;
    }
  }

  for (int i = 0; i < 8; i++) {
    res += materialPointers[i]->sendSelf(commitTag, theChannel);
    if (res < 0) {
      opserr << "WARNING LadrunoBrick::sendSelf() - " << this->getTag() << " failed to send its Material\n";
      return res;
    }
  }

  if (theDamping[0]) {
    for (int i = 0; i < 8; i++) {
      res += theDamping[i]->sendSelf(commitTag, theChannel);
      if (res < 0) {
        opserr << "LadrunoBrick::sendSelf -- could not send Damping\n";
        return res;
      }
    }
  }

  return res;
}

int  LadrunoBrick::recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker)
{
  int res = 0;
  int dataTag = this->getDbTag();

  static ID idData(29);
  res += theChannel.recvID(dataTag, commitTag, idData);
  if (res < 0) {
    opserr << "WARNING LadrunoBrick::recvSelf() - " << this->getTag() << " failed to receive ID\n";
    return res;
  }

  this->setTag(idData(24));

  // Ladruno — Tier-A: drop any cached "damage" query before the materials below
  // may be deleted/rebrokered. It holds a raw pointer to materialPointers[0], so a
  // stale one would dangle on a material-class change; setDomain rebuilds it
  // against the live material on the receive side.  // Ladruno
  if (damageResponse) { delete damageResponse; damageResponse = 0; }

  static Vector dData(14);
  if (theChannel.recvVector(dataTag, commitTag, dData) < 0) {
    opserr << "LadrunoBrick::recvSelf() - failed to recv double data\n";
    return -1;
  }
  alphaM = dData(0);
  betaK  = dData(1);
  betaK0 = dData(2);
  betaKc = dData(3);
  b[0]   = dData(4);
  b[1]   = dData(5);
  b[2]   = dData(6);
  hourglassCoeff = dData(7);

  // Ladruno — restore the dissipation total; the work baseline reseeds on the
  // next commit (hgPrevValid=false), so no spurious increment is booked across
  // the migration. uPrevCommit was zeroed by the null constructor.
  hgDissipated = dData(8);
  hgPrevValid  = false;

  // Ladruno (W2-E1): restore bulk-viscosity coeffs
  bulkVisc_b1 = dData(9);
  bulkVisc_b2 = dData(10);
  // Ladruno (WP-260b): invalidate cached c_d values, but do NOT reset
  // bvCdCacheDisabled here: constructors already initialize it to false for new
  // brokered elements, whereas an in-place Domain::recvSelf restore keeps live
  // materials and any attached Parameter pointing at them.
  for (int i = 0; i < 8; i++) bvCdValid[i] = false;
  hgFloor       = dData(11);        // Ladruno (C3a)
  hgDamageMode  = (int)dData(12);
  hgOmegaShadow = dData(13);
  hgOmegaTrial  = hgOmegaShadow;

  for (int i = 0; i < 8; i++)
    connectedExternalNodes(i) = idData(16 + i);

  int packed = idData(28);
  formulation   = static_cast<Formulation>(packed % 10);
  massType      = (packed / 10) % 10;
  hourglassType = static_cast<Hourglass>((packed / 100) % 10);

  // rebuild the geometry-method layer from its serialized method id.  // Ladruno
  int geomID = (packed / 1000) % 10;
  if (theGeom) delete theGeom;
  theGeom = SolidTransformation::create(geomID);
  if (theGeom == 0)
    theGeom = new SolidTransformationLinear();   // safe fallback (unknown id)

  // Ladruno — eas: receive the committed enhanced parameters (sent right after
  // dData, before the materials — match that order here). Gated on the formulation
  // ordinal just decoded; non-eas streams shipped nothing extra. alpha = alphaCommit
  // = received (no trial state survives a migration; the next form pass re-solves).
  if (formulation == Formulation::EAS) {
    if (theChannel.recvVector(dataTag, commitTag, alphaCommit) < 0) {
      opserr << "LadrunoBrick::recvSelf() - failed to recv eas alpha\n";
      return -1;
    }
    alpha = alphaCommit;
  }

  // Ladruno (ADR 79) — hypo: receive the committed accumulated feed strain
  // (sent right after the eas slot, before the materials — match that order).
  // Gated on the geometry method id just decoded; trial = committed (no trial
  // state survives a migration; the next update recomputes it).
  if (geomID == SolidTransformation::METHOD_HYPO) {
    static Vector hypoData(48);
    if (theChannel.recvVector(dataTag, commitTag, hypoData) < 0) {
      opserr << "LadrunoBrick::recvSelf() - failed to recv hypo feed strain\n";
      return -1;
    }
    for (int g = 0; g < 8; g++)
      for (int c = 0; c < 6; c++)
        hypoFeed[g][c] = hypoFeedCommit[g][c] = hypoData(6*g + c);
  }

  if (materialPointers[0] == 0) {
    for (int i = 0; i < 8; i++) {
      int matClassTag = idData(i);
      int matDbTag = idData(i + 8);
      materialPointers[i] = theBroker.getNewNDMaterial(matClassTag);
      if (materialPointers[i] == 0) {
        opserr << "LadrunoBrick::recvSelf() - Broker could not create NDMaterial of class type " << matClassTag << endln;
        return -1;
      }
      materialPointers[i]->setDbTag(matDbTag);
      res += materialPointers[i]->recvSelf(commitTag, theChannel, theBroker);
      if (res < 0) {
        opserr << "LadrunoBrick::recvSelf() - material " << i << " failed to recv itself\n";
        return res;
      }
    }
  } else {
    for (int i = 0; i < 8; i++) {
      int matClassTag = idData(i);
      int matDbTag = idData(i + 8);
      if (materialPointers[i]->getClassTag() != matClassTag) {
        delete materialPointers[i];
        materialPointers[i] = theBroker.getNewNDMaterial(matClassTag);
        if (materialPointers[i] == 0) {
          opserr << "LadrunoBrick::recvSelf() - Broker could not create NDMaterial of class type " << matClassTag << endln;
          return -1;
        }
        materialPointers[i]->setDbTag(matDbTag);
      }
      res += materialPointers[i]->recvSelf(commitTag, theChannel, theBroker);
      if (res < 0) {
        opserr << "LadrunoBrick::recvSelf() - material " << i << " failed to recv itself\n";
        return res;
      }
    }
  }

  int dmpTag = (int)idData(26);
  if (dmpTag) {
    for (int i = 0; i < 8; i++) {
      if (theDamping[i] == 0 || theDamping[i]->getClassTag() != dmpTag) {
        if (theDamping[i]) delete theDamping[i];
        theDamping[i] = theBroker.getNewDamping(dmpTag);
        if (theDamping[i] == 0) {
          opserr << "LadrunoBrick::recvSelf -- could not get a Damping\n";
          return -1;
        }
      }
      theDamping[i]->setDbTag((int)idData(27));
      res += theDamping[i]->recvSelf(commitTag, theChannel, theBroker);
      if (res < 0) {
        opserr << "LadrunoBrick::recvSelf -- could not receive Damping\n";
        return res;
      }
    }
  } else {
    for (int i = 0; i < 8; i++) {
      if (theDamping[i]) {
        delete theDamping[i];
        theDamping[i] = 0;
      }
    }
  }

  // Ladruno (ADR-77 review wave): massType decoded above is guard-exempt
  // (construction-fixed in normal flows), but a restore into a live element
  // can flip it with rho and coords unchanged -- a clean-guard hit would then
  // serve the pre-recv mass. Drop the per-instance cache; next getMass re-forms.
  massCache.invalidate();
  // Ladruno (WP-124 C6): Ki was formed from the pre-recv material, thickness and
  // formulation; a restore into a LIVE element must not keep serving it.
  LadrunoShell::dropKi(Ki);

  return res;
}

//----------------------------------------------------------------------
int
LadrunoBrick::displaySelf(Renderer &theViewer, int displayMode, float fact,
                          const char **modes, int numMode)
{
  static Matrix coords(8, 3);
  static Vector values(8);
  static Vector vN(3);

  for (int n = 0; n < 8; n++) {
    nodePointers[n]->getDisplayCrds(vN, fact, displayMode);
    for (int i = 0; i < 3; i++)
      coords(n, i) = vN(i);
  }

  if (displayMode < 3 && displayMode > 0) {
    int index = displayMode - 1;
    const bool sp = this->isSinglePoint();   // single-point: mirror slot 0
    for (int n = 0; n < 8; n++) {
      const Vector &stressN = materialPointers[sp ? 0 : n]->getStress();
      values(n) = stressN(index);
    }
  } else if (displayMode < 0) {
    for (int n = 0; n < 8; n++)
      values(n) = 0.0;
  }

  return theViewer.drawCube(coords, values, this->getTag());
}

//----------------------------------------------------------------------
// Work done against the Flanagan-Belytschko VISCOUS hourglass damping force
// over the step now being committed (uri + Hourglass::VISCOUS only). The
// damping force stores no energy, so integrating its work is the only way to
// report what the viscous hourglass control dissipated. Mirrors the force
// assembled in formResidAndTangent's viscous branch:
//   f_iI = c_visc·Σ_a γ_aI·q̇_ai ,  c_visc = epsV·ρ·c_d·V^(2/3), c_d=√(dd(0,0)/ρ)
// and returns ΔE = Σ_iI f_iI·Δu_iI = c_visc·Σ_a,i q̇_ai·Δq_ai, with q̇ from the
// trial velocity and Δq = Σ_J γ_aJ·(u_now−uPrevCommit)_iJ. Clamped ≥ 0
// (dissipation is non-negative; drops sub-step numerical sign noise). Returns 0
// when the force itself is 0 (no mass).  // Ladruno
//----------------------------------------------------------------------
double
LadrunoBrick::viscousHourglassIncrement(void)
{
  static const int numberNodes = 8;

  double rho = materialPointers[0]->getRho();
  if (rho <= 0.0)
    return 0.0;

  computeBasis();
  double gp[3] = {0.0, 0.0, 0.0};
  double detJ;
  static thread_local double shpC[4][8];
  shp3d(gp, detJ, shpC, xl);
  const double vol = 8.0 * detJ;

  double bC[3][8];
  for (int i = 0; i < 3; i++)
    for (int I = 0; I < numberNodes; I++)
      bC[i][I] = shpC[i][I];

  const Matrix &dd = materialPointers[0]->getTangent();
  const double cd = sqrt(dd(0, 0) / rho);
  const double epsV = (hourglassCoeff > 0.0) ? hourglassCoeff : 0.1;
  const double cVisc = epsV * rho * cd * pow(vol, 2.0 / 3.0);

  double gamma[4][8];
  computeGammaHourglass(bC, gamma, 1.0);

  // generalized hourglass velocities q̇_ai and displacement increments Δq_ai
  double qd[4][3], dq[4][3];
  for (int a = 0; a < 4; a++)
    for (int i = 0; i < 3; i++) {
      qd[a][i] = 0.0;
      dq[a][i] = 0.0;
    }
  for (int J = 0; J < numberNodes; J++) {
    const Vector &vl = nodePointers[J]->getTrialVel();
    const Vector &ul = nodePointers[J]->getTrialDisp();
    for (int a = 0; a < 4; a++)
      for (int i = 0; i < 3; i++) {
        qd[a][i] += gamma[a][J] * vl(i);
        dq[a][i] += gamma[a][J] * (ul(i) - uPrevCommit[3 * J + i]);
      }
  }

  double dE = 0.0;
  for (int a = 0; a < 4; a++)
    for (int i = 0; i < 3; i++)
      dE += qd[a][i] * dq[a][i];
  dE *= cVisc;

  return (dE > 0.0) ? dE : 0.0;
}

//----------------------------------------------------------------------
// Reference-config element volume: V = Σ_g wg·detJ over the 8 (2x2x2) Gauss
// points, with detJ from shp3d at the reference nodal coordinates (computeBasis
// sets xl = reference coords). Formulation-independent and available before
// buildSSP, so getCharacteristicLength works for every -formulation and for
// -geom finite (crack-band regularization wants the reference/material size).  // Ladruno
//----------------------------------------------------------------------
double
LadrunoBrick::computeVolume(void)
{
  computeBasis();   // xl = reference nodal coordinates

  double xsj;
  static thread_local double shp[4][8];
  double gp[3];
  double V = 0.0;

  int count = 0;
  for (int i = 0; i < 2; i++) {
    for (int j = 0; j < 2; j++) {
      for (int k = 0; k < 2; k++) {
        gp[0] = sg[i]; gp[1] = sg[j]; gp[2] = sg[k];
        shp3d(gp, xsj, shp, xl);
        V += wg[count] * xsj;          // wg[count] = 1 for the 2x2x2 rule
        count++;
      }
    }
  }
  return V;
}

//----------------------------------------------------------------------
// Characteristic length for crack-band / regularized-softening materials.
// lch = cbrt(V), the edge of a cube of equal volume — recovers the true edge
// for an undistorted hex and stays geometry-true for distorted ones. The base
// default (min inter-node distance) under-sizes the band on a skewed/graded hex
// and over-softens. The cbrt-of-volume convention matches BezierTet10 (cbrt(6V),
// the factor being the reciprocal reference-element volume: tet = 1/6, hex = 1)
// and BezierTri6 (sqrt(2A)). Degenerate (V<=0) falls back to the base.  // Ladruno
//----------------------------------------------------------------------
double
LadrunoBrick::getCharacteristicLength(void)
{
  double V = this->computeVolume();
  if (V <= 0.0)
    return Element::getCharacteristicLength();   // degenerate: fall back
  return cbrt(V);
}

//----------------------------------------------------------------------
// getInterpolationWeights — trilinear 8-node hex shape weights at the natural
// coordinate xi = (ξ,η,ζ). Same formula as the body-force / mass interpolation
// used throughout this element (N_I = 0.125·∏(1+ξ_I·ξ_k), natCoord = nodal
// corner signs). Lets LadrunoEmbeddedRebar embed a rebar node in this host
// without re-supplying the weights (ADR 20 §9). N is resized to 8.  // Ladruno
//----------------------------------------------------------------------
int
LadrunoBrick::getInterpolationWeights(const Vector &xi, Vector &N)
{
  if (xi.Size() < 3) {
    opserr << "LadrunoBrick::getInterpolationWeights - xi needs 3 natural "
              "coords (xi,eta,zeta)\n";
    return -1;
  }
  static const int numberNodes = 8;   // Ladruno: local const (method-scoped, as elsewhere in this TU)
  if (N.Size() != numberNodes)
    N.resize(numberNodes);
  for (int I = 0; I < numberNodes; I++)
    N(I) = 0.125 * (1.0 + natCoord[I][0]*xi(0))
                 * (1.0 + natCoord[I][1]*xi(1))
                 * (1.0 + natCoord[I][2]*xi(2));
  return 0;
}

//----------------------------------------------------------------------
// getInterpolationGradients — cartesian shape-function gradients dN_I/dx_j at the
// natural coordinate xi = (ξ,η,ζ), in the REFERENCE configuration (computeBasis
// sets xl = reference nodal coords; matches the geometry getInterpolationWeights /
// getCharacteristicLength use). shp3d returns shp[0..2][I] = ∂N_I/∂x. Used by
// LadrunoEmbeddedNode's rotation (UR) tie to read the host continuum rotation
// θ = ½ curl(u) = skew(∇u) at the embedded point (ADR 23 §3). dNdx is resized to
// 8x3, dNdx(I,j) = ∂N_I/∂x_j. Returns -1 on a degenerate (det J ≤ 0) host.  // Ladruno
//----------------------------------------------------------------------
int
LadrunoBrick::getInterpolationGradients(const Vector &xi, Matrix &dNdx)
{
  if (xi.Size() < 3) {
    opserr << "LadrunoBrick::getInterpolationGradients - xi needs 3 natural "
              "coords (xi,eta,zeta)\n";
    return -1;
  }
  static const int numberNodes = 8;
  if (dNdx.noRows() != numberNodes || dNdx.noCols() != 3)
    dNdx.resize(numberNodes, 3);

  computeBasis();   // xl = reference nodal coordinates
  double gp[3] = { xi(0), xi(1), xi(2) };
  double detJ = 0.0;
  static thread_local double shp[4][8];
  shp3d(gp, detJ, shp, xl);
  if (detJ <= 0.0) {
    opserr << "LadrunoBrick::getInterpolationGradients - degenerate Jacobian "
              "(detJ=" << detJ << ") at the requested natural coordinate\n";
    return -1;
  }
  for (int I = 0; I < numberNodes; I++)
    for (int j = 0; j < 3; j++)
      dNdx(I, j) = shp[j][I];   // shp[0..2][I] = ∂N_I/∂x_j
  return 0;
}

//----------------------------------------------------------------------
// Recoverable elastic hourglass / stabilization energy at the current trial
// state. uri 'stiffness': ½κ·Σ q_aι² (the FB perturbation energy; q from the
// trial displacement, mirrors formUri exactly). ssp: ½·u_core·Kstab·u_core.
// 0 for std/bbar (full integration) and physical (assumed strain folded into
// the strain energy). For uri 'viscous' (dissipative, not stored) this returns
// the CUMULATIVE committed dissipation hgDissipated instead.  // Ladruno
//----------------------------------------------------------------------
double
LadrunoBrick::hourglassEnergy(void)
{
  static const int numberNodes = 8;

  // uri 'viscous' dissipates rather than stores: report the running total.
  if (formulation == Formulation::URI && hourglassType == Hourglass::VISCOUS)
    return hgDissipated;

  if (formulation == Formulation::SSP) {
    if (sspKstab == 0) buildSSP();
    const Vector &uCore = this->computeLocalDisp();   // identity for linear
    static thread_local Vector Ku(24);
    Ku.addMatrixVector(0.0, *sspKstab, uCore, 1.0);
    double e = 0.0;
    for (int i = 0; i < 24; i++) e += uCore(i) * Ku(i);
    // Ladruno — report the ACTUALLY stored (damage-degraded) stabilization energy,
    // consistent with the Kstab formSSP assembles; the instrument for tuning the
    // floor against internal energy (§5). 1.0 for non-softening materials.
    return 0.5 * e * this->damageScale();
  }

  if (formulation == Formulation::URI && hourglassType == Hourglass::STIFFNESS) {
    computeBasis();
    double gp[3] = {0.0, 0.0, 0.0};
    double detJ;
    static thread_local double shpC[4][8];
    shp3d(gp, detJ, shpC, xl);
    const double vol = 8.0 * detJ;

    double bC[3][8];
    for (int i = 0; i < 3; i++)
      for (int I = 0; I < numberNodes; I++)
        bC[i][I] = shpC[i][I];

    double bb = 0.0;
    for (int i = 0; i < 3; i++)
      for (int I = 0; I < numberNodes; I++)
        bb += bC[i][I] * bC[i][I];
    const double Ghg = materialPointers[0]->getTangent()(3, 3);
    const double scale = (hourglassCoeff > 0.0) ? hourglassCoeff : 0.05;
    double kappa = scale * Ghg * vol * bb;
    // Ladruno — mirror formUri's Tier-A κ exactly (elastic base × floored damage
    // scale for a softening material) so the reported stored stabilization energy
    // matches what the element actually assembles. Single application of the scale.
    // (already inside the URI+STIFFNESS branch, so only the damage guard remains.)
    if (damageResponse != 0) {
      const double G0 = materialPointers[0]->getInitialTangent()(3, 3);
      kappa = scale * G0 * vol * bb * this->damageScale();
    }

    double gamma[4][8];
    computeGammaHourglass(bC, gamma, 1.0);

    // generalized hourglass strains q_aι = Σ_J γ_aJ u_iJ (trial displacement)
    double q[4][3];
    for (int a = 0; a < 4; a++)
      for (int i = 0; i < 3; i++)
        q[a][i] = 0.0;
    for (int J = 0; J < numberNodes; J++) {
      const Vector &ul = nodePointers[J]->getTrialDisp();
      for (int a = 0; a < 4; a++)
        for (int i = 0; i < 3; i++)
          q[a][i] += gamma[a][J] * ul(i);
    }
    double e = 0.0;
    for (int a = 0; a < 4; a++)
      for (int i = 0; i < 3; i++)
        e += q[a][i] * q[a][i];
    return 0.5 * kappa * e;   // kappa already carries the Tier-A damage scale
  }

  return 0.0;   // std / bbar / physical (uri-viscous handled above)
}

//----------------------------------------------------------------------
Response *
LadrunoBrick::setResponse(const char **argv, int argc, OPS_Stream &output)
{
  Response *theResponse = 0;
  char outputData[32];

  if (argc < 1) return 0;

  output.tag("ElementOutput");
  output.attr("eleType", "LadrunoBrick");
  output.attr("eleTag", this->getTag());
  for (int i = 1; i <= 8; i++) {
    sprintf(outputData, "node%d", i);
    output.attr(outputData, nodePointers[i - 1]->getTag());
  }

  if (LadrunoResp::is(argv[0], "force")) {
    for (int i = 1; i <= 8; i++) {
      sprintf(outputData, "P1_%d", i); output.tag("ResponseType", outputData);
      sprintf(outputData, "P2_%d", i); output.tag("ResponseType", outputData);
      sprintf(outputData, "P3_%d", i); output.tag("ResponseType", outputData);
    }
    theResponse = new ElementResponse(this, 1, resid);

  } else if (LadrunoResp::is(argv[0], "stiff")) {
    // full 24x24 tangent — used by the FD-tangent verification (and handy generally).
    theResponse = new ElementResponse(this, 2, Matrix(24, 24));

  } else if (LadrunoResp::is(argv[0], "stiffInitial")) {
    theResponse = new ElementResponse(this, 10, Matrix(24, 24));

  } else if (strcmp(argv[0], "tangentMode") == 0) {   // Ladruno (WP-274)
    // the element's own corot tangent: 1 consistent, 0 v2.0, -1 not -geom corot
    output.tag("ResponseType", "corotTangent");
    theResponse = new ElementResponse(this, 27411, Vector(1));

  } else if (LadrunoResp::is(argv[0], "material")) {
    if (argc > 1) {                        // guard before reading argv[1]
      int pointNum = atoi(argv[1]);
      if (pointNum > 0 && pointNum <= 8) {
        // single-point formulations: every GP query resolves to the live slot 0
        int slot = this->isSinglePoint() ? 0 : pointNum - 1;
        output.tag("GaussPoint");
        output.attr("number", pointNum);
        theResponse = materialPointers[slot]->setResponse(&argv[2], argc - 2, output);
        output.endTag();
      }
    }

  } else if (LadrunoResp::is(argv[0], "stress")) {
    for (int i = 0; i < 8; i++) {
      output.tag("GaussPoint");
      output.attr("number", i + 1);
      output.tag("NdMaterialOutput");
      output.attr("classType", materialPointers[i]->getClassTag());
      output.attr("tag", materialPointers[i]->getTag());
      output.tag("ResponseType", "sigma11");
      output.tag("ResponseType", "sigma22");
      output.tag("ResponseType", "sigma33");
      output.tag("ResponseType", "sigma12");
      output.tag("ResponseType", "sigma23");
      output.tag("ResponseType", "sigma13");
      output.endTag();
      output.endTag();
    }
    theResponse = new ElementResponse(this, 3, Vector(48));

  } else if (LadrunoResp::is(argv[0], "strain")) {
    for (int i = 0; i < 8; i++) {
      output.tag("GaussPoint");
      output.attr("number", i + 1);
      output.tag("NdMaterialOutput");
      output.attr("classType", materialPointers[i]->getClassTag());
      output.attr("tag", materialPointers[i]->getTag());
      output.tag("ResponseType", "eps11");
      output.tag("ResponseType", "eps22");
      output.tag("ResponseType", "eps33");
      output.tag("ResponseType", "eps12");
      output.tag("ResponseType", "eps23");
      output.tag("ResponseType", "eps13");
      output.endTag();
      output.endTag();
    }
    theResponse = new ElementResponse(this, 4, Vector(48));

  } else if (strcmp(argv[0], "stress3D6") == 0) {
    output.tag("GaussPoint");
    output.attr("number", 1);
    output.tag("NdMaterialOutput");
    output.attr("classType", materialPointers[0]->getClassTag());
    output.attr("tag", materialPointers[0]->getTag());
    output.tag("ResponseType", "sigma11");
    output.tag("ResponseType", "sigma22");
    output.tag("ResponseType", "sigma33");
    output.tag("ResponseType", "sigma12");
    output.tag("ResponseType", "sigma23");
    output.tag("ResponseType", "sigma13");
    output.endTag();
    output.endTag();
    theResponse = new ElementResponse(this, 6, Vector(6));

  } else if (strcmp(argv[0], "strain3D6") == 0) {
    output.tag("GaussPoint");
    output.attr("number", 1);
    output.tag("NdMaterialOutput");
    output.attr("classType", materialPointers[0]->getClassTag());
    output.attr("tag", materialPointers[0]->getTag());
    output.tag("ResponseType", "eps11");
    output.tag("ResponseType", "eps22");
    output.tag("ResponseType", "eps33");
    output.tag("ResponseType", "eps12");
    output.tag("ResponseType", "eps23");
    output.tag("ResponseType", "eps13");
    output.endTag();
    output.endTag();
    theResponse = new ElementResponse(this, 7, Vector(6));

  } else if (LadrunoResp::is(argv[0], "hourglassEnergy")) {
    // For uri 'stiffness'/ssp this is the STORED stabilization energy; for uri
    // 'viscous' it is the CUMULATIVE DISSIPATED energy (see hourglassEnergy()).
    output.tag("ResponseType", "Ehg");
    theResponse = new ElementResponse(this, 8, Vector(1));

  } else if (this->stiffnessStabilized() &&
             (strcmp(argv[0], "hourglass") == 0 || strcmp(argv[0], "hgWork") == 0)) {
    // Ladruno (C3a) diagnostic: [s, omega, d.f_stab, d.f_phys] at the trial state.
    // sum over elements of d.f = u.F_int = the work of the loads (supports do none),
    // so sum(d.f_stab) / sum(d.f) is the stabilization share of the load.
    output.tag("ResponseType", "s");
    output.tag("ResponseType", "omega");
    output.tag("ResponseType", "dfStab");
    output.tag("ResponseType", "dfPhys");
    theResponse = new ElementResponse(this, 22, Vector(4));

  } else if (LadrunoResp::is(argv[0], "charLength")) {
    // Ladruno — the element size handed to crack-band materials (= cbrt(V)).
    output.tag("ResponseType", "lch");
    theResponse = new ElementResponse(this, 9, Vector(1));
  }

  // Ladruno (WP-124): endTag() FIRST, then the base vocabulary (globalForce,
  // dampingForce, dynamicForce, inertialForce) -- LadrunoShell::finishResponse.
  return LadrunoShell::finishResponse(this, theResponse, argv, argc, output);
}

int
LadrunoBrick::getResponse(int responseID, Information &eleInfo)
{
  static Vector stresses(48);

  if (responseID == 1)
    return eleInfo.setVector(this->getResistingForce());

  else if (responseID == 2)
    return eleInfo.setMatrix(this->getTangentStiff());

  else if (responseID == 3) {
    // single-point formulations: only slot 0 is live → mirror it to all 8 GPs
    const bool sp = this->isSinglePoint();
    int cnt = 0;
    for (int i = 0; i < 8; i++) {
      const Vector &sigma = materialPointers[sp ? 0 : i]->getStress();
      for (int j = 0; j < 6; j++) stresses(cnt++) = sigma(j);
    }
    return eleInfo.setVector(stresses);

  } else if (responseID == 4) {
    const bool sp = this->isSinglePoint();
    int cnt = 0;
    for (int i = 0; i < 8; i++) {
      const Vector &eps = materialPointers[sp ? 0 : i]->getStrain();
      for (int j = 0; j < 6; j++) stresses(cnt++) = eps(j);
    }
    return eleInfo.setVector(stresses);

  } else if (responseID == 6) {
    Vector tmpStress(6);
    if (this->isSinglePoint()) {           // uniform: average == centroid (slot 0)
      tmpStress = materialPointers[0]->getStress();
    } else {
      for (int i = 0; i < 8; i++) {
        const Vector &sigma = materialPointers[i]->getStress();
        for (int j = 0; j < 6; j++) tmpStress(j) += sigma(j) * 0.125;
      }
    }
    return eleInfo.setVector(tmpStress);

  } else if (responseID == 7) {
    Vector tmpStrain(6);
    if (this->isSinglePoint()) {
      tmpStrain = materialPointers[0]->getStrain();
    } else {
      for (int i = 0; i < 8; i++) {
        const Vector &eps = materialPointers[i]->getStrain();
        for (int j = 0; j < 6; j++) tmpStrain(j) += eps(j);
      }
      tmpStrain /= 8.0;
    }
    return eleInfo.setVector(tmpStrain);

  } else if (responseID == 8) {
    static Vector ehg(1);
    ehg(0) = this->hourglassEnergy();
    return eleInfo.setVector(ehg);

  } else if (responseID == 22) {       // Ladruno (C3a): hourglass work split
    static Vector hv(4);
    const double sc = this->damageScale();
    double om = 1.0 - sc;
    if (damageResponse != 0 && damageResponse->getResponse() >= 0) {
      const Vector *dv = damageResponse->getInformation().theVector;
      double dm = 0.0;
      if (dv) for (int c = 0; c < dv->Size(); c++) if ((*dv)(c) > dm) dm = (*dv)(c);
      om = dm > hgOmegaTrial ? dm : hgOmegaTrial;
    }
    const double dfs = 2.0 * this->hourglassEnergy();   // stored = 0.5 d.Kstab_eff.d
    const Vector &F = this->getResistingForce();
    double dft = 0.0;
    for (int J = 0; J < 8; J++) {
      const Vector &ul = nodePointers[J]->getTrialDisp();
      for (int c = 0; c < 3; c++) dft += ul(c) * F(3 * J + c);
    }
    hv(0) = sc; hv(1) = om; hv(2) = dfs; hv(3) = dft - dfs;
    return eleInfo.setVector(hv);

  } else if (responseID == 9) {
    static Vector lch(1);
    lch(0) = this->getCharacteristicLength();
    return eleInfo.setVector(lch);

  } else if (responseID == 10)
    return eleInfo.setMatrix(this->getInitialStiff());

  else if (responseID == 27411) {   // Ladruno (WP-274): tangentMode
    Vector m(1);
    m(0) = (theGeom == 0 || !SolidTransformation::isCorot(theGeom->getMethodID())) ? -1.0
         : (theGeom->getMethodID() == SolidTransformation::METHOD_COROT_CONSISTENT) ? 1.0 : 0.0;
    return eleInfo.setVector(m);
  }

  return this->Element::getResponse(responseID, eleInfo);
}

// Ladruno (WP-274): the runtime corot tangent switch. Element-level parameter ids
// (the materials register their own ids on the same Parameter, as objects of their
// own, so these never reach a material). 27411 = switch, 27412 = refuse by name.
static const int kLadrunoBrickCorotTangentID = 27411;
static const int kLadrunoBrickCorotRefuseID  = 27412;

int
LadrunoBrick::setParameter(const char **argv, int argc, Parameter &param)
{
  int res = -1;
  if (argc < 1) return -1;

  // Ladruno (WP-274): `corotTangent` (1 consistent / 0 v2.0) is element-only and
  // always claimed, so `-geom` other than corot is refused BY NAME in
  // updateParameter. The umbrella `exactTangent` is claimed at the element only
  // under corot, and ALSO forwarded to every material point (a SANISAND / RC /
  // HS point switches its own tangent).
  if (strcmp(argv[0], "corotTangent") == 0) {
    param.setValue((theGeom != 0 &&
                    theGeom->getMethodID() == SolidTransformation::METHOD_COROT_CONSISTENT) ? 1.0 : 0.0);
    return param.addObject((theGeom != 0 && SolidTransformation::isCorot(theGeom->getMethodID()))
                               ? kLadrunoBrickCorotTangentID : kLadrunoBrickCorotRefuseID, this);
  }
  if (strcmp(argv[0], "exactTangent") == 0) {
    if (theGeom != 0 && SolidTransformation::isCorot(theGeom->getMethodID())) {
      param.addObject(kLadrunoBrickCorotTangentID, this);
      res = 0;
    }
    bvCdCacheDisabled = true;   // Ladruno (WP-260b): a material parameter may attach
    int matRes = LadrunoShell::forwardToMaterials(materialPointers, 8, argv, argc, param);
    return (matRes != -1) ? matRes : res;
  }

  // damping  (// Ladruno: upstream Brick looped i<4 over an 8-entry array — bug.
  //           LadrunoBrick iterates all 8.)
  if (strstr(argv[0], "damp") != 0) {
    if (argc < 2) return -1;
    for (int i = 0; i < 8; i++) {
      if (theDamping[i]) {
        int dmpRes = theDamping[i]->setParameter(argv, argc, param);
        if (dmpRes != -1) res = dmpRes;
      }
    }
    return res;
  }

  // specific material point
  // single-point: every k -> live slot 0; Ladruno (WP-124 C10): not materialState
  if (LadrunoShell::isMaterialPointToken(argv[0])) {
    bvCdCacheDisabled = true;   // Ladruno (WP-260b): parameter attached -> never serve stale c_d
    return LadrunoShell::forwardToMaterialPoint(materialPointers, 8, this->isSinglePoint(),
                                                argv, argc, param);
  }

  // all material points
  bvCdCacheDisabled = true;     // Ladruno (WP-260b)
  return LadrunoShell::forwardToMaterials(materialPointers, 8, argv, argc, param);
}

int
LadrunoBrick::updateParameter(int parameterID, Information &info)
{
  int res = -1;
  int matRes = res;

  if (parameterID == res)
    return -1;

  // Ladruno (WP-274): the corot tangent switch. The method id follows the flag
  // (getMethodID), so sendSelf persists the runtime value; the frame state is
  // kept (no transformation rebuild), so the switch is a no-op on everything but
  // the next globalizeStiff.
  if (parameterID == kLadrunoBrickCorotRefuseID) {
    opserr << "WARNING LadrunoBrick " << this->getTag()
           << ": corotTangent applies to -geom corot only (this element runs -geom "
           << (theGeom ? theGeom->getName() : "?") << "); refused (WP-274)\n";
    return -1;
  }
  if (parameterID == kLadrunoBrickCorotTangentID) {
    const double v = info.theDouble;
    SolidTransformationCorot *c = dynamic_cast<SolidTransformationCorot *>(theGeom);
    if (c == 0 || (v != 0.0 && v != 1.0)) {
      opserr << "WARNING LadrunoBrick " << this->getTag()
             << ": corotTangent / exactTangent wants 1 (consistent) or 0 (v2), got " << v
             << "; refused (WP-274)\n";
      return -1;
    }
    c->setConsistentTangent(v == 1.0);
    return 0;
  }

  for (int i = 0; i < 8; i++)
    matRes = materialPointers[i]->updateParameter(parameterID, info);

  if (matRes != -1) res = matRes;
  return res;
}
