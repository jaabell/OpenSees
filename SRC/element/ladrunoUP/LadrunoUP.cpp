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
// Created: 07/2026
//
// LadrunoUP — unified Biot u-p saturated-porous continuum element (ADR 71 P1).
// See LadrunoUP.h for the honest-p contract table and
// Ladruno_implementation/71_ladruno_up_family_adr.md §3.1–3.5 for the theory.
//
// Family idiom donors (read/adapt/cite): LadrunoQuad.{h,cpp} (member layout,
// setDomain, update/commit cycle, setResponse, charLength), FourNodeQuadUP.cpp
// + SSPquadUP.cpp (the upstream u-p elements — what we deliberately do
// DIFFERENTLY is documented at each API below).

#include <LadrunoUP.h>
#include <LadrunoUPKernel.h>
#include <LadrunoUPShapes.h>
#include <SolidTransformation.h>        // ADR 78 — geometry-method seam
#include <SolidTransformationLinear.h>  // ADR 78 — identity method / safe fallback
#include <SolidTransformationCorot.h>   // Ladruno (WP-274): the runtime corot tangent switch
#include <LadrunoHypoKernel.h>          // ADR 79 P2 — hypo objective increment
#include <LadrunoUPHypoKernel.h>        // Ladruno (WP-266): hypo per-GP residual, templated on T
#include <LadrunoUPSensKernel.h>        // Ladruno (WP-271): DDM parameter-seeded pass (Dual<1>)
#include <Node.h>
#include <NDMaterial.h>
#include <Matrix.h>
#include <Vector.h>
#include <ID.h>
#include <Domain.h>
#include <ElementIter.h>   // stage-flip sibling broadcast (P4)
#include <Information.h>
#include <Parameter.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <ElementResponse.h>
#include <LadrunoResponseTokens.h>   // Ladruno — shared recorder-token aliases
#include <ElementalLoad.h>
#include <Response.h>
#include <classTags.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>
#include <algorithm>

// The canonical #define lands in classTags.h with WP1.C (parser/registration
// owner). This guarded fallback keeps the two work packages independently
// compilable; identical-value redefinition is a no-op once WP1.C merges.

// hard caps of the shape-provider family (BTET10: 10 nodes, H8: 8 GP)
static const int UP_MAX_NODES = 10;
static const int UP_MAX_DOF   = 40;   // 10 nodes x (3 + 1)

// Geometry-method legality (ADR 78; review-wave findings 1/4). The parser is
// the first line; this sanitizer backs BOTH the direct-construction ctor AND
// recvSelf — an unguarded stream with corot+ndm==2 would run the 3D-indexed
// corot loops against 2D-sized buffers (heap overrun), and METHOD_FINITE
// would silently run linear kinematics while Print reports "finite".
static int upSanitizeGeomMethod(int geomMethod, int ndm, int nNodes,
                                int formulation, int pOrder, int tag,
                                const char *who)
{
  if (SolidTransformation::isCorot(geomMethod) && ndm != 3) {   // Ladruno (WP-269): both corot ids
    opserr << "LadrunoUP::" << who << " - element " << tag
           << ": -geom corot is 3D-only (planar node cloud has no polar "
              "rotation); using -geom linear\n";
    return SolidTransformation::METHOD_LINEAR;
  }
  if (geomMethod == SolidTransformation::METHOD_FINITE) {
    opserr << "LadrunoUP::" << who << " - element " << tag
           << ": -geom finite is reserved on LadrunoUP (no finite-strain u-p "
              "material path, ADR 78 Sec 1.1); using -geom linear\n";
    return SolidTransformation::METHOD_LINEAR;
  }
  // ADR 79 P2: hypo v1 ships the 3D H8 equal-order std lane only (the per-GP
  // 3×3 kernel + the current-config block rebuilds are validated there; 2D
  // plane-strain embedding, TH vertex-p and bbar-in-rate-form are reserved).
  if (geomMethod == SolidTransformation::METHOD_HYPO &&
      (ndm != 3 || nNodes != 8 || formulation != 0 || pOrder != 0)) {
    opserr << "LadrunoUP::" << who << " - element " << tag
           << ": -geom hypo v1 supports the 3D H8 equal-order std lane only "
              "(got ndm=" << ndm << ", nNodes=" << nNodes
           << ", formulation=" << formulation << ", pOrder=" << pOrder
           << "; ADR 79 P2); using -geom linear\n";
    return SolidTransformation::METHOD_LINEAR;
  }
  return geomMethod;
}

// Ladruno (WP-269): the exact u-p coupling under -corotTangent consistent. The
// corot u-row force is F(x, f_d) with f_d = ∫Bᵀσ′ − Q·p, and F is LINEAR in
// f_d at a fixed frame (it is globalizeForce), so ∂f_u/∂p = −G(Q) with
// G(q) = globalizeForce(q) applied column by column. The same G(Q) is the
// p-row partner: the incremental residual Qᵀ·Δu_d/Δt differentiates to
// Qᵀ·∂u_d/∂x = G(Q)ᵀ, because the corot force is (∂u_d/∂x)ᵀ f_d. R̄Q (v2.0) is
// the dominant term of G(Q); the difference −Γᵀ(x⁰ × R Q) − centroid is what
// it drops. Qrot gets the nU × nP result in the QrotBlk_ layout.
static void upConsistentCoupling(SolidTransformation *geom,
                                 const std::vector<double> &Q,
                                 std::vector<double> &Qrot, int nU, int nP)
{
  double buf[3 * UP_MAX_NODES];                // nU <= 30 under corot (3D only)
  Vector col(buf, nU);                         // wraps the stack buffer: no allocation
  for (int bb = 0; bb < nP; bb++) {
    for (int r = 0; r < nU; r++)
      col(r) = Q[r * nP + bb];
    geom->globalizeForce(col, col);            // aliasing is contract-legal
    for (int r = 0; r < nU; r++)
      Qrot[r * nP + bb] = col(r);
  }
}

// ===========================================================================
//  ctors / dtor
// ===========================================================================

LadrunoUP::LadrunoUP(int tag, int ndm, const ID &nodeTags,
                     NDMaterial &theMaterial,
                     double thickness,
                     double Kf, double poro, double rhoF,
                     const Vector &perm,
                     double biotAlpha, double Ks,
                     const Vector &body, const Vector &fluidBody,
                     int formulation,
                     int pOrder,
                     bool lumped,
                     int stabMode, double stabValue,
                     bool dynSeepage,
                     int geomMethod,
                     bool kozenyCarman)
 : Element(tag, ELE_TAG_LadrunoUP),
   ndm_(ndm), nNodes_(nodeTags.Size()), shapeKind_(SHAPE_NONE),
   nGP_(0), nU_(0), nP_(0), nStr_(0), nDof_(0),
   connectedExternalNodes_(nodeTags.Size()), theMaterials_(0),
   thickness_(thickness), Kf_(Kf), poro_(poro), rhoF_(rhoF),
   biotAlpha_(biotAlpha), Ks_(Ks),
   formulation_(formulation), pOrder_(pOrder), lumpedMass_(lumped),
   stabMode_(stabMode), stabValue_(stabValue), dynSeepage_(dynSeepage),
   oneOverQbar_(0.0),
   theGeom_(0), corotActive_(false), corotConsistent_(false),
   hypoActive_(false), kozenyCarman_(kozenyCarman),   // ADR 79 P2
   applyLoad_(0), Qload_(),
   kInitSolidValid_(false), kcSolidValid_(false),
   k0Valid_(false), k0Dirty_(true), stabAlpha_(0.0), stabDirty_(true),
   geomValid_(false), elemH_(0.0), charLen_(0.0),
   paramMask_(0),                                      // WP-271 DDM
   incPRowLatched_(false), incDtLatched_(0.0), incTimeLatched_(0.0)
{
  for (int n = 0; n < UP_MAX_NODES; n++)
    theNodes_[n] = 0;
  for (int i = 0; i < 3; i++) {
    kbar_[i] = 0.0;
    b_[i] = 0.0;
    fluidBody_[i] = 0.0;
    appliedB_[i] = 0.0;
    appliedFluidBody_[i] = 0.0;
  }

  for (int n = 0; n < nNodes_; n++)
    connectedExternalNodes_(n) = nodeTags(n);

  // ---- geometry method (ADR 78/79) -----------------------------------------
  // Parser polices -geom; the sanitizer is the belt-and-braces guard for
  // direct-construction callers (2D corot / reserved finite / non-H8 hypo /
  // unknown ids degrade to linear loudly rather than corrupting or lying).
  geomMethod = upSanitizeGeomMethod(geomMethod, ndm_, nNodes_,
                                    formulation_, pOrder_, tag, "LadrunoUP");
  theGeom_ = SolidTransformation::create(geomMethod);
  if (theGeom_ == 0) {
    opserr << "LadrunoUP::LadrunoUP - element " << tag
           << ": unknown geometry-method id " << geomMethod
           << "; using -geom linear\n";
    theGeom_ = new SolidTransformationLinear();
  }
  corotActive_ = SolidTransformation::isCorot(theGeom_->getMethodID());   // Ladruno (WP-269)
  corotConsistent_ = (theGeom_->getMethodID() ==
                      SolidTransformation::METHOD_COROT_CONSISTENT);
  ladrunoSetCorotRobustDefault();   // Ladruno (WP-274 x WP-276)
  hypoActive_  = (theGeom_->getMethodID() == SolidTransformation::METHOD_HYPO);

  // ---- parameter intake ------------------------------------------------------
  for (int i = 0; i < ndm_; i++) {
    if (perm.Size() > i)       kbar_[i]      = perm(i);
    if (body.Size() > i)       b_[i]         = body(i);
    if (fluidBody.Size() > i)  fluidBody_[i] = fluidBody(i);
  }
  if (ndm_ == 3)
    thickness_ = 1.0;   // pinned: thickness is 2D-only

  // storage coefficient 1/Q̄ = n/K_f + (α−n)/K_s (kernel; parser polices domain,
  // element guards the one input that would produce inf and poison S silently)
  if (Kf_ > 0.0) {
    oneOverQbar_ = ladruno_up::oneOverQbar(poro_, Kf_, biotAlpha_, Ks_);
  } else {
    opserr << "LadrunoUP::LadrunoUP - element " << tag
           << ": -Kf must be > 0 (got " << Kf_ << "); storage set to 0\n";
    oneOverQbar_ = 0.0;
  }

  // ---- provider dispatch + dofMap + size-derived members + buffers ----------
  // (shared with recvSelf — see configureSizing; on a bad (ndm,nNodes) it
  // leaves shapeKind_ == SHAPE_NONE and we bail before touching materials,
  // exactly as the pre-refactor inline block did — WP1.A pin.)
  this->configureSizing();
  if (shapeKind_ == SHAPE_NONE)
    return;   // configureSizing printed the reason; setDomain refuses loudly too

  // ---- per-GP material copies (effective-stress seam) -----------------------
  const char *matType = (ndm_ == 2) ? "PlaneStrain" : "ThreeDimensional";
  theMaterials_ = new NDMaterial *[nGP_];
  for (int i = 0; i < nGP_; i++) {
    theMaterials_[i] = theMaterial.getCopy(matType);
    if (theMaterials_[i] == 0) {
      opserr << "LadrunoUP::LadrunoUP - element " << tag
             << ": failed to get a " << matType << " copy of material "
             << theMaterial.getTag() << "\n";
      exit(-1);   // family idiom (LadrunoQuad); parser pre-validates
    }
  }
}

LadrunoUP::LadrunoUP()
 : Element(0, ELE_TAG_LadrunoUP),
   ndm_(0), nNodes_(0), shapeKind_(SHAPE_NONE),
   nGP_(0), nU_(0), nP_(0), nStr_(0), nDof_(0),
   connectedExternalNodes_(0), theMaterials_(0),
   thickness_(0.0), Kf_(0.0), poro_(0.0), rhoF_(0.0),
   biotAlpha_(1.0), Ks_(0.0),
   formulation_(0), pOrder_(0), lumpedMass_(false),
   stabMode_(0), stabValue_(0.0), dynSeepage_(true),
   oneOverQbar_(0.0),
   theGeom_(new SolidTransformationLinear()), corotActive_(false), corotConsistent_(false),
   hypoActive_(false), kozenyCarman_(false),   // ADR 79 P2
   applyLoad_(0), Qload_(),
   kInitSolidValid_(false), kcSolidValid_(false),
   k0Valid_(false), k0Dirty_(true), stabAlpha_(0.0), stabDirty_(true),
   geomValid_(false), elemH_(0.0), charLen_(0.0),
   paramMask_(0),                                      // WP-271 DDM
   incPRowLatched_(false), incDtLatched_(0.0), incTimeLatched_(0.0)
{
  for (int n = 0; n < UP_MAX_NODES; n++)
    theNodes_[n] = 0;
  for (int i = 0; i < 3; i++) {
    kbar_[i] = 0.0;
    b_[i] = 0.0;
    fluidBody_[i] = 0.0;
    appliedB_[i] = 0.0;
    appliedFluidBody_[i] = 0.0;
  }
}

LadrunoUP::~LadrunoUP()
{
  if (theMaterials_) {
    for (int i = 0; i < nGP_; i++)
      if (theMaterials_[i])
        delete theMaterials_[i];
    delete[] theMaterials_;
  }
  if (theGeom_)
    delete theGeom_;
}

// ===========================================================================
//  construction / reconstruction sizing (ctor + recvSelf share this)
// ===========================================================================

// Provider dispatch by (ndm_, nNodes_), dofMap, every size-derived member and
// the full per-instance algebra/cache allocation — the block the ctor used to
// inline. Serialization (recvSelf) reconstructs a polymorphic element (the
// shape family varies with ndm/nNodes), so it MUST reproduce this sizing; a
// hand-copy in recvSelf would be the exact drift-bug class ADR 71 §3.5 logs
// against upstream (BrickUP/SSPbrickUP never (re)initialize massType). One
// helper, two callers, zero drift. Precondition: ndm_, nNodes_, pOrder_ and the
// physical params (Kf_/poro_/… → oneOverQbar_ is computed by the CALLER) are
// already set. On an illegal (ndm_, nNodes_): prints, leaves SHAPE_NONE, bails
// before allocating (caller returns without building materials).
void LadrunoUP::configureSizing(void)
{
  if      (ndm_ == 2 && nNodes_ == 3)  shapeKind_ = SHAPE_T3;
  else if (ndm_ == 2 && nNodes_ == 4)  shapeKind_ = SHAPE_Q4;
  else if (ndm_ == 2 && nNodes_ == 6)  shapeKind_ = SHAPE_BT6;
  else if (ndm_ == 3 && nNodes_ == 8)  shapeKind_ = SHAPE_H8;
  else if (ndm_ == 3 && nNodes_ == 10) shapeKind_ = SHAPE_BTET10;
  else {
    opserr << "LadrunoUP::configureSizing - element " << this->getTag()
           << ": no shape provider for (ndm=" << ndm_ << ", nNodes=" << nNodes_
           << "); legal pairs are (2,3) (2,4) (2,6) (3,8) (3,10)\n";
    shapeKind_ = SHAPE_NONE;
    return;   // caller (ctor/recvSelf) bails; setDomain refuses loudly too
  }

  nGP_  = this->shapeNGP();
  nU_   = nNodes_ * ndm_;
  nStr_ = (ndm_ == 2) ? 3 : 6;

  // pressure carriers: equal-order = every node; TH = the provider's vertex set
  int pCarrier[UP_MAX_NODES];
  const int *carrTH = this->shapePCarrierTH();
  for (int n = 0; n < nNodes_; n++)
    pCarrier[n] = (pOrder_ == 1) ? carrTH[n] : 1;

  uOff_.assign(nNodes_, 0);
  pOff_.assign(nNodes_, -1);
  nDof_ = ladruno_up::dofMap(nNodes_, ndm_, pCarrier, uOff_.data(), pOff_.data());
  carrierNodes_.clear();
  for (int n = 0; n < nNodes_; n++)
    if (pCarrier[n])
      carrierNodes_.push_back(n);
  nP_ = (int)carrierNodes_.size();

  // ---- size the per-instance algebra (NO class statics — ADR-40) ------------
  Qload_.resize(nDof_);            Qload_.Zero();
  K_.resize(nDof_, nDof_);         K_.Zero();
  damp_.resize(nDof_, nDof_);      damp_.Zero();
  mass_.resize(nDof_, nDof_);      mass_.Zero();
  resid_.resize(nDof_);            resid_.Zero();
  rayForce_.resize(nDof_);         rayForce_.Zero();
  K0_.resize(nDof_, nDof_);        K0_.Zero();
  KinitSolid_.resize(nU_, nU_);    KinitSolid_.Zero();
  KcSolid_.resize(nU_, nU_);       KcSolid_.Zero();
  Bscratch_.resize(nStr_, nU_);    Bscratch_.Zero();
  KsolScratch_.resize(nU_, nU_);   KsolScratch_.Zero();
  CRayScratch_.resize(nU_, nU_);   CRayScratch_.Zero();
  MsolScratch_.resize(nU_, nU_);   MsolScratch_.Zero();
  epsScratch_.resize(nStr_);       epsScratch_.Zero();
  uSolScratch_.resize(nU_);        uSolScratch_.Zero();
  fuScratch_.resize(nU_);          fuScratch_.Zero();
  pScratch_.resize(nP_);           pScratch_.Zero();
  sensF_.resize(nDof_);            sensF_.Zero();     // WP-271 DDM
  sensK_.resize(nDof_, nDof_);     sensK_.Zero();
  sensM_.resize(nDof_, nDof_);     sensM_.Zero();
  sensC_.resize(nDof_, nDof_);     sensC_.Zero();

  xy_.assign(nNodes_ * ndm_, 0.0);
  NuAll_.assign(nGP_ * nNodes_, 0.0);
  dNuAll_.assign(nGP_ * nNodes_ * ndm_, 0.0);
  NpAll_.assign(nGP_ * nP_, 0.0);
  dNpAll_.assign(nGP_ * nP_ * ndm_, 0.0);
  dv_.assign(nGP_, 0.0);
  dNuBar_.assign(nNodes_ * ndm_, 0.0);
  Qblk_.assign(nU_ * nP_, 0.0);
  Hblk_.assign(nP_ * nP_, 0.0);
  Sblk_.assign(nP_ * nP_, 0.0);
  HtUnit_.assign(nP_ * nP_, 0.0);

  // corot scratch (ADR 78) — cheap; sized unconditionally so recvSelf-rebuilt
  // elements are ready regardless of which method the incoming stream carries.
  refCrdsScratch_.resize(nNodes_, 3);  refCrdsScratch_.Zero();
  curCrdsScratch_.resize(nNodes_, 3);  curCrdsScratch_.Zero();
  Rcur_.resize(3, 3);                  Rcur_.Zero();
  Rcur_(0, 0) = Rcur_(1, 1) = Rcur_(2, 2) = 1.0;
  zeroFu_.resize(nU_);                 zeroFu_.Zero();
  QrotBlk_.assign(nU_ * nP_, 0.0);
  uDcur_.resize(nU_);                  uDcur_.Zero();
  uDn_.resize(nU_);                    uDn_.Zero();

  // hypo per-GP state + per-evaluation caches (ADR 79 P2) — sized
  // unconditionally (same rationale as the corot scratch: recvSelf-rebuilt
  // elements must be ready regardless of the incoming stream's method).
  hypoFeed_.assign(nGP_ * 6, 0.0);
  hypoFeedCommit_.assign(nGP_ * 6, 0.0);
  hypoR_.assign(nGP_ * 9, 0.0);
  hypoJ_.assign(nGP_, 1.0);
  hypoTrDeps_.assign(nGP_, 0.0);
  hypoDNuX_.assign(nGP_ * nNodes_ * 3, 0.0);
  hypoDNpX_.assign(nGP_ * nP_ * 3, 0.0);
  hypoDvCur_.assign(nGP_, 0.0);
  hypoKsp_.assign(nGP_ * 9, 0.0);
  hypoInvQbar_.assign(nGP_, 0.0);
  HcurBlk_.assign(nP_ * nP_, 0.0);
  ScurBlk_.assign(nP_ * nP_, 0.0);
}

// ===========================================================================
//  shape-provider dispatch (stateless P0 structs, switch — WP1.A pin)
// ===========================================================================

int LadrunoUP::shapeNGP(void) const
{
  switch (shapeKind_) {
    case SHAPE_T3:     return ladruno_up::shapes::T3::nGP;
    case SHAPE_Q4:     return ladruno_up::shapes::Q4::nGP;
    case SHAPE_H8:     return ladruno_up::shapes::H8::nGP;
    case SHAPE_BT6:    return ladruno_up::shapes::BT6::nGP;
    case SHAPE_BTET10: return ladruno_up::shapes::BTET10::nGP;
    default:           return 0;
  }
}

void LadrunoUP::shapeEval(int gp, double *Nu, double *dNu, double *detJ) const
{
  switch (shapeKind_) {
    case SHAPE_T3:     ladruno_up::shapes::T3::eval(gp, xy_.data(), Nu, dNu, detJ); break;
    case SHAPE_Q4:     ladruno_up::shapes::Q4::eval(gp, xy_.data(), Nu, dNu, detJ); break;
    case SHAPE_H8:     ladruno_up::shapes::H8::eval(gp, xy_.data(), Nu, dNu, detJ); break;
    case SHAPE_BT6:    ladruno_up::shapes::BT6::eval(gp, xy_.data(), Nu, dNu, detJ); break;
    case SHAPE_BTET10: ladruno_up::shapes::BTET10::eval(gp, xy_.data(), Nu, dNu, detJ); break;
    default:           *detJ = 0.0; break;
  }
}

void LadrunoUP::shapeEvalP(int gp, bool taylorHood, double *Np, double *dNp) const
{
  switch (shapeKind_) {
    case SHAPE_T3:     ladruno_up::shapes::T3::evalP(gp, xy_.data(), taylorHood, Np, dNp); break;
    case SHAPE_Q4:     ladruno_up::shapes::Q4::evalP(gp, xy_.data(), taylorHood, Np, dNp); break;
    case SHAPE_H8:     ladruno_up::shapes::H8::evalP(gp, xy_.data(), taylorHood, Np, dNp); break;
    case SHAPE_BT6:    ladruno_up::shapes::BT6::evalP(gp, xy_.data(), taylorHood, Np, dNp); break;
    case SHAPE_BTET10: ladruno_up::shapes::BTET10::evalP(gp, xy_.data(), taylorHood, Np, dNp); break;
    default: break;
  }
}

double LadrunoUP::shapeElemSizeH(void) const
{
  switch (shapeKind_) {
    case SHAPE_T3:     return ladruno_up::shapes::T3::elemSizeH(xy_.data());
    case SHAPE_Q4:     return ladruno_up::shapes::Q4::elemSizeH(xy_.data());
    case SHAPE_H8:     return ladruno_up::shapes::H8::elemSizeH(xy_.data());
    case SHAPE_BT6:    return ladruno_up::shapes::BT6::elemSizeH(xy_.data());
    case SHAPE_BTET10: return ladruno_up::shapes::BTET10::elemSizeH(xy_.data());
    default:           return 0.0;
  }
}

const int *LadrunoUP::shapePCarrierTH(void) const
{
  switch (shapeKind_) {
    case SHAPE_T3:     return ladruno_up::shapes::T3::pCarrierTH;
    case SHAPE_Q4:     return ladruno_up::shapes::Q4::pCarrierTH;
    case SHAPE_H8:     return ladruno_up::shapes::H8::pCarrierTH;
    case SHAPE_BT6:    return ladruno_up::shapes::BT6::pCarrierTH;
    case SHAPE_BTET10: return ladruno_up::shapes::BTET10::pCarrierTH;
    default:           return 0;
  }
}

double LadrunoUP::shapeGPWeight(int gp) const
{
  switch (shapeKind_) {
    case SHAPE_T3:     return ladruno_up::shapes::T3::gpWeight[gp];
    case SHAPE_Q4:     return ladruno_up::shapes::Q4::gpWeight[gp];
    case SHAPE_H8:     return ladruno_up::shapes::H8::gpWeight[gp];
    case SHAPE_BT6:    return ladruno_up::shapes::BT6::gpWeight[gp];
    case SHAPE_BTET10: return ladruno_up::shapes::BTET10::gpWeight[gp];
    default:           return 0.0;
  }
}

// ===========================================================================
//  topology
// ===========================================================================

int LadrunoUP::getNumExternalNodes(void) const { return nNodes_; }
const ID &LadrunoUP::getExternalNodes(void)    { return connectedExternalNodes_; }
Node **LadrunoUP::getNodePtrs(void)            { return theNodes_; }
int LadrunoUP::getNumDOF(void)                 { return nDof_; }

void LadrunoUP::setDomain(Domain *theDomain)
{
  if (theDomain == 0) {
    for (int n = 0; n < UP_MAX_NODES; n++)
      theNodes_[n] = 0;
    geomValid_ = false;
    return;
  }

  if (shapeKind_ == SHAPE_NONE) {
    opserr << "LadrunoUP::setDomain - element " << this->getTag()
           << ": no shape provider selected (bad ndm/nNodes at construction); "
              "element not activated\n";
    return;
  }

  for (int n = 0; n < nNodes_; n++) {
    theNodes_[n] = theDomain->getNode(connectedExternalNodes_(n));
    if (theNodes_[n] == 0) {
      opserr << "LadrunoUP::setDomain - element " << this->getTag()
             << ": node " << connectedExternalNodes_(n) << " does not exist\n";
      return;
    }
  }

  // ---- heterogeneous-ndf validation (WP3.A pin 2, STRICT) -------------------
  // Carrier nodes (dofMap gave them a p slot, pOff_>=0) need ndf = ndm+1;
  // non-carrier mid-edge nodes need ndf = ndm exactly. Equal-order lanes are
  // all-carrier so this collapses to the P1 ndf==ndm+1 check; Taylor–Hood is
  // the mixed case. A uniform-ndf TH model would leave floating mid-edge p-DOFs
  // → silent singularity — the fork rejects loudly, naming node + expectation.
  for (int n = 0; n < nNodes_; n++) {
    bool carrier = (pOff_[n] >= 0);
    int need = carrier ? (ndm_ + 1) : ndm_;
    if (theNodes_[n]->getNumberDOF() != need) {
      opserr << "LadrunoUP::setDomain - element " << this->getTag()
             << ": node " << connectedExternalNodes_(n) << " has ndf = "
             << theNodes_[n]->getNumberDOF() << " but this "
             << (carrier ? "vertex/carrier" : "mid-edge")
             << " node needs ndf = " << need << " (u" << ndm_
             << (carrier ? " + p)" : ", no p)")
             << "; element not activated\n";
      return;
    }
  }

  this->DomainComponent::setDomain(theDomain);

  // ---- geometry caches (linear geometry: fixed for the analysis) ------------
  for (int a = 0; a < nNodes_; a++) {
    const Vector &crd = theNodes_[a]->getCrds();
    if (crd.Size() < ndm_) {
      opserr << "LadrunoUP::setDomain - element " << this->getTag()
             << ": node " << connectedExternalNodes_(a) << " has "
             << crd.Size() << " coordinates, need " << ndm_ << "\n";
      return;
    }
    for (int i = 0; i < ndm_; i++)
      xy_[a * ndm_ + i] = crd(i);
  }

  // ---- straight-side guard (WP3.A pin 4, Bézier shapes, both pOrders) --------
  // The BT6/BTET10 providers assume an AFFINE geometry map (∇L_i exact
  // constants) — the Taylor–Hood inf-sup precondition (ADR §3.3). That holds
  // iff every mid-edge node sits at its edge midpoint. Enforce it here (the
  // providers are silent on violation). Edge→mid-edge pairing is DERIVED from
  // the Bernstein cross terms in LadrunoUPShapes.h:
  //   BT6:    N3=2ξ₁ξ₃→node3 on edge(0,1); N4=2ξ₁ξ₂→node4 on edge(1,2);
  //           N5=2ξ₂ξ₃→node5 on edge(2,0)   (node0↔ξ₃,node1↔ξ₁,node2↔ξ₂)
  //   BTET10: N4=2L1L2→node4 on (0,1); N5=2L2L3→node5 on (1,2);
  //           N6=2L1L3→node6 on (0,2); N7=2L1L4→node7 on (0,3);
  //           N8=2L3L4→node8 on (2,3); N9=2L2L4→node9 on (1,3)
  //           (node k ↔ L_{k+1}, k=0..3)
  if (shapeKind_ == SHAPE_BT6 || shapeKind_ == SHAPE_BTET10) {
    static const int bt6Edges[3][3]     = {{3,0,1},{4,1,2},{5,2,0}};
    static const int btet10Edges[6][3]  = {{4,0,1},{5,1,2},{6,0,2},
                                           {7,0,3},{8,2,3},{9,1,3}};
    const int (*edges)[3] = (shapeKind_ == SHAPE_BT6) ? bt6Edges : btet10Edges;
    int nEdge = (shapeKind_ == SHAPE_BT6) ? 3 : 6;
    for (int e = 0; e < nEdge; e++) {
      int m = edges[e][0], a = edges[e][1], b = edges[e][2];
      double d2 = 0.0, len2 = 0.0;
      for (int i = 0; i < ndm_; i++) {
        double mid = 0.5 * (xy_[a * ndm_ + i] + xy_[b * ndm_ + i]);
        double dm  = xy_[m * ndm_ + i] - mid;
        double ab  = xy_[b * ndm_ + i] - xy_[a * ndm_ + i];
        d2   += dm * dm;
        len2 += ab * ab;
      }
      double dist = sqrt(d2), edgeLen = sqrt(len2);
      if (dist > 1.0e-6 * edgeLen) {
        opserr << "LadrunoUP::setDomain - element " << this->getTag()
               << ": mid-edge node " << connectedExternalNodes_(m)
               << " is off the midpoint of edge ("
               << connectedExternalNodes_(a) << ", " << connectedExternalNodes_(b)
               << ") by " << dist << " (tol " << 1.0e-6 * edgeLen
               << " = 1e-6 * edge length " << edgeLen << "). The Bézier "
                  "Taylor–Hood providers require STRAIGHT sides (affine map); "
                  "element not activated\n";
        geomValid_ = false;
        return;
      }
    }
  }

  // ---- Jacobian sign / winding adjudication (WP3.A pin 5) --------------------
  // The providers are silent on singular Jacobians (kernel idiom) — the element
  // is the mandated guard. T3/Q4/H8/BT6: standard CCW/right-handed winding is
  // map-positive, so keep the P1 detJ>0-per-GP rejection. BTET10 is the
  // exception: the pinned node↔L map (detJ = det[v0−v3,v1−v3,v2−v3] =
  // −det[v1−v0,v2−v0,v3−v0]) makes conventionally RIGHT-handed tets evaluate
  // detJ < 0. We accept BOTH windings — the signed-J gradients (dNuAll_/dNpAll_)
  // are orientation-correct either way; only the integration MEASURE must be
  // positive, so an all-negative tet folds dv = w·|detJ|. Mixed sign or a
  // near-zero detJ (degenerate/curved) is a loud error.
  double detJall[16];
  for (int gp = 0; gp < nGP_; gp++) {
    double detJ = 0.0;
    this->shapeEval(gp, &NuAll_[gp * nNodes_], &dNuAll_[gp * nNodes_ * ndm_], &detJ);
    detJall[gp] = detJ;
  }

  double windingSign = 1.0;   // multiply detJ by this to get |detJ|
  if (shapeKind_ == SHAPE_BTET10) {
    double maxAbs = 0.0;
    for (int gp = 0; gp < nGP_; gp++)
      if (fabs(detJall[gp]) > maxAbs) maxAbs = fabs(detJall[gp]);
    if (maxAbs <= 0.0) {
      opserr << "LadrunoUP::setDomain - element " << this->getTag()
             << ": degenerate BTET10 (all Gauss-point Jacobians ~ 0); "
                "element not activated\n";
      geomValid_ = false;
      return;
    }
    double eps = 1.0e-10 * maxAbs;
    int nPos = 0, nNeg = 0, nZero = 0;
    for (int gp = 0; gp < nGP_; gp++) {
      if      (detJall[gp] >  eps) nPos++;
      else if (detJall[gp] < -eps) nNeg++;
      else                         nZero++;
    }
    if (nZero > 0 || (nPos > 0 && nNeg > 0)) {
      opserr << "LadrunoUP::setDomain - element " << this->getTag()
             << ": BTET10 Jacobian is mixed-sign or near-zero across Gauss "
                "points (" << nPos << " positive, " << nNeg << " negative, "
             << nZero << " near-zero) — degenerate or curved geometry; "
                "element not activated\n";
      geomValid_ = false;
      return;
    }
    if (nNeg == nGP_) {
      windingSign = -1.0;   // all-negative: fold the measure to |detJ|
      static bool windingNoteShown = false;
      if (!windingNoteShown) {
        windingNoteShown = true;
        opserr << "LadrunoUP: BTET10 element(s) supplied in the conventionally "
                  "right-handed winding evaluate detJ < 0 under the pinned "
                  "node↔barycentric map — folding the integration measure to "
                  "|detJ| (gradients are orientation-correct; printed once)\n";
      }
    }
  } else {
    for (int gp = 0; gp < nGP_; gp++) {
      if (detJall[gp] <= 0.0) {
        opserr << "LadrunoUP::setDomain - element " << this->getTag()
               << ": non-positive Jacobian detJ = " << detJall[gp] << " at GP "
               << gp << " (bad node ordering or degenerate geometry); element "
                  "not activated\n";
        geomValid_ = false;
        return;
      }
    }
  }

  double measure = 0.0;   // area (2D) | volume (3D), thickness NOT folded
  for (int gp = 0; gp < nGP_; gp++) {
    double absDetJ = windingSign * detJall[gp];   // = |detJ| (>0 by the guards)
    double w = this->shapeGPWeight(gp);
    measure += w * absDetJ;
    dv_[gp] = w * absDetJ * ((ndm_ == 2) ? thickness_ : 1.0);
    this->shapeEvalP(gp, (pOrder_ == 1), &NpAll_[gp * nP_], &dNpAll_[gp * nP_ * ndm_]);
  }

  // element-mean gradients (mean-dilatation B-bar; also the B-bar-consistent Q)
  double vol = 0.0;
  for (int k = 0; k < nNodes_ * ndm_; k++)
    dNuBar_[k] = 0.0;
  for (int gp = 0; gp < nGP_; gp++) {
    vol += dv_[gp];
    for (int k = 0; k < nNodes_ * ndm_; k++)
      dNuBar_[k] += dNuAll_[gp * nNodes_ * ndm_ + k] * dv_[gp];
  }
  if (vol > 0.0)
    for (int k = 0; k < nNodes_ * ndm_; k++)
      dNuBar_[k] /= vol;

  elemH_ = this->shapeElemSizeH();
  charLen_ = (ndm_ == 2) ? sqrt(measure) : cbrt(measure);

  geomValid_ = true;
  this->buildStaticBlocks();

  // corot (ADR 78): initialize the frame + the committed deformational state
  // from the COMMITTED nodal displacements. Fresh model: disp = 0 ⇒ R = I,
  // u_d,n = 0. After a DB restore through the wipe→rebuild branch of
  // Domain::recvSelf (nodes restored before addElement→setDomain) this
  // REBUILDS u_d,n (deliberately not serialized) so the incremental storage
  // coupling differences against the true committed configuration, not zero.
  // The same-geoTag live-restore branch never re-runs setDomain — but that
  // branch already bricks this element pre-ADR-78 (geomValid_ stays false ⇒
  // zero K, loud singular SOE), so corot adds no new hazard there (review
  // finding 2).
  if (corotActive_) {
    for (int a = 0; a < nNodes_; a++) {
      const Vector &X = theNodes_[a]->getCrds();
      const Vector &d = theNodes_[a]->getDisp();   // COMMITTED disp
      for (int i = 0; i < 3; i++) {
        refCrdsScratch_(a, i) = X(i);
        curCrdsScratch_(a, i) = X(i) + d(i);
      }
    }
    if (theGeom_->update(nNodes_, refCrdsScratch_, curCrdsScratch_) == 0) {
      theGeom_->localizeDisp(uDn_, uDn_);
      uDcur_ = uDn_;
      theGeom_->getCurrentFrame(Rcur_);
      for (int a = 0; a < nNodes_; a++)
        for (int i = 0; i < 3; i++) {
          int row = a * 3 + i;
          for (int bb = 0; bb < nP_; bb++) {
            double s = 0.0;
            for (int j = 0; j < 3; j++)
              s += Rcur_(i, j) * Qblk_[(a * 3 + j) * nP_ + bb];
            QrotBlk_[row * nP_ + bb] = s;
          }
        }
      if (corotConsistent_)                     // Ladruno (WP-269)
        upConsistentCoupling(theGeom_, Qblk_, QrotBlk_, nNodes_ * 3, nP_);
    }
  }

  // fresh geometry ⇒ every derived cache is stale
  stabDirty_ = true;
  k0Valid_ = false;
  k0Dirty_ = true;
  kInitSolidValid_ = false;
  kcSolidValid_ = false;
}

// crack-band characteristic length — the family handshake (LadrunoQuad /
// LadrunoBrick idiom): materials that regularize softening (ASDConcrete3D
// et al.) call ops_TheActiveElement->getCharacteristicLength() on their first
// setTrialStrain; this override feeds them the geometry-true value.
double LadrunoUP::getCharacteristicLength(void)
{
  if (!geomValid_ || charLen_ <= 0.0)
    return this->Element::getCharacteristicLength();
  return charLen_;
}

// ===========================================================================
//  geometry-fixed kernel blocks
// ===========================================================================

// Q (coupling), H (Darcy), S (storage), H̃(unit-α stabilization Laplacian) are
// geometry + scalar-parameter blocks — assembled ONCE here (linear geometry)
// via the shared kernel; never duplicated in the API methods. Under bbar the
// coupling must be energy-consistent with the B-bar solid: mᵀB̄ for column
// (a,i) equals the element-MEAN gradient b̄, so Q is assembled from dNuBar_.
void LadrunoUP::buildStaticBlocks(void)
{
  std::fill(Qblk_.begin(), Qblk_.end(), 0.0);
  std::fill(Hblk_.begin(), Hblk_.end(), 0.0);
  std::fill(Sblk_.begin(), Sblk_.end(), 0.0);
  std::fill(HtUnit_.begin(), HtUnit_.end(), 0.0);

  for (int gp = 0; gp < nGP_; gp++) {
    const double *dNuQ = (formulation_ == 1) ? dNuBar_.data()
                                             : &dNuAll_[gp * nNodes_ * ndm_];
    const double *Np  = &NpAll_[gp * nP_];
    const double *dNp = &dNpAll_[gp * nP_ * ndm_];
    ladruno_up::addQ(dNuQ, Np, nNodes_, nP_, ndm_, biotAlpha_, dv_[gp],
                     Qblk_.data(), nP_);
    ladruno_up::addH(dNp, nP_, ndm_, kbar_, dv_[gp], Hblk_.data(), nP_);
    ladruno_up::addS(Np, nP_, oneOverQbar_, dv_[gp], Sblk_.data(), nP_);
    // H̃ stabilization is an EQUAL-ORDER cure only — never assembled on
    // Taylor–Hood pairs (inf-sup stable without it; WP3.A pin 3). HtUnit_
    // stays zero for TH; stabAlphaValue() also returns 0 (belt-and-braces).
    if (pOrder_ != 1)
      ladruno_up::addHtilde(dNp, nP_, ndm_, 1.0, dv_[gp], HtUnit_.data(), nP_);
  }

  // corot: seed Q_rot = Q (R = I until the first update() refreshes the frame
  // — reference configuration, so queries before any update are consistent).
  if (corotActive_)
    QrotBlk_ = Qblk_;
}

// lazy auto-α (McGann 2012 eq 73 / 2015 eq 74): α = α₀·h²/(K_s + 4G_s/3) with
// h = provider elemSizeH (largest EDGE) and the DRAINED SKELETON moduli probed
// from the material INITIAL tangent — plane strain D₀(0,0)=λ+2G, D₀(0,1)=λ,
// D₀(2,2)=G ⇒ G_s = D₀(2,2), K_s = λ + 2G/3; 3D analogous with D₀(3,3)=G.
// Cached; dirtied by updateMaterialStage / perm setParameter (WP1.A pin) so a
// staged elastic→plastic flip re-probes the stage-appropriate moduli (the SSP
// freeze-at-initial trap deliberately dodged — ADR §3.3).
double LadrunoUP::stabAlphaValue(void)
{
  if (pOrder_ != 0 || stabMode_ == 0)
    return 0.0;                       // TH pairs / -stab off: no H̃ assembled
  if (stabMode_ == 2)
    return stabValue_;                // manual raw α (upstream-style)
  if (!stabDirty_)
    return stabAlpha_;

  const Matrix &D0 = theMaterials_[0]->getInitialTangent();
  double Gs  = (ndm_ == 2) ? D0(2, 2) : D0(3, 3);
  double lam = D0(0, 1);
  double KsDrained = lam + 2.0 * Gs / 3.0;
  double den = KsDrained + 4.0 * Gs / 3.0;
  if (den <= 0.0 || elemH_ <= 0.0) {
    // kernel precondition (LadrunoUPKernel.h): a <=0 denominator would return
    // inf or a NEGATIVE α — anti-stabilization. Guarding is the element's job.
    opserr << "LadrunoUP::stabAlphaValue - element " << this->getTag()
           << ": cannot auto-compute stabilization alpha (K_s + 4G_s/3 = "
           << den << ", h = " << elemH_ << "); stabilization DISABLED for this "
              "element — check the material initial tangent\n";
    stabAlpha_ = 0.0;
  } else {
    stabAlpha_ = ladruno_up::stabAlphaAuto(elemH_, KsDrained, Gs, stabValue_);
  }
  stabDirty_ = false;
  return stabAlpha_;
}

// ===========================================================================
//  state cycle
// ===========================================================================

int LadrunoUP::commitState(void)
{
  // WP-275: the incremental-p-row latch belongs to the step being committed.
  // Clear it FIRST: Domain::commit sets dT = 0 only after the elements commit,
  // so a getTangentStiff inside this commit (Element::commitState's Kc
  // snapshot, just below) or a later step whose clock coincides with the
  // latched time (loadConst -time 0, then a static step to the same
  // pseudo-time) must not see the guard. Every pre-commit consumer (Newton,
  // the DDM pass) is done by now.
  incPRowLatched_ = false;
  incDtLatched_ = 0.0;

  int retVal = 0;
  if ((retVal = this->Element::commitState()) != 0)
    opserr << "LadrunoUP::commitState() - failed in base class\n";
  for (int i = 0; i < nGP_; i++)
    retVal += theMaterials_[i]->commitState();

  // maintain the element's OWN committed solid-K copy for βKc Rayleigh
  // (contract obligation 2 — never the base-class Kc, which snapshots
  // getTangentStiff() and would carry −Q/H into the damping).
  if (betaKc != 0.0 && geomValid_) {
    this->buildSolidK(KcSolid_, false);
    kcSolidValid_ = true;
  }

  // corot (ADR 78 §3.3): advance the committed deformational displacement —
  // the state the incremental storage coupling Qᵀ·Δu_d/Δt differences against.
  if (corotActive_)
    uDn_ = uDcur_;

  // hypo (ADR 79 P2): advance the accumulated feed strain (the only persistent
  // hypo state; the per-evaluation caches recompute from committed nodes).
  if (hypoActive_)
    hypoFeedCommit_ = hypoFeed_;
  return retVal;
}

int LadrunoUP::revertToLastCommit(void)
{
  int retVal = 0;
  for (int i = 0; i < nGP_; i++)
    retVal += theMaterials_[i]->revertToLastCommit();
  // corot (review #8): rewind the trial deformational state too, so an
  // evaluate-after-revert flow (non-standard, but legal) differences the
  // p-row coupling against Δu_d = 0 rather than the abandoned trial.
  // Rcur_/QrotBlk_ refresh at the next update(), as everywhere else.
  if (corotActive_)
    uDcur_ = uDn_;
  incPRowLatched_ = false;            // WP-275: the abandoned step's latch
  incDtLatched_ = 0.0;
  if (hypoActive_)                    // hypo (ADR 79 P2): rewind the trial feed
    hypoFeed_ = hypoFeedCommit_;
  return retVal;
}

int LadrunoUP::revertToStart(void)
{
  int retVal = 0;
  for (int i = 0; i < nGP_; i++)
    retVal += theMaterials_[i]->revertToStart();
  // material state (possibly a staged flip) rewinds — re-probe lazily
  stabDirty_ = true;
  k0Dirty_ = true;
  kInitSolidValid_ = false;
  kcSolidValid_ = false;
  incPRowLatched_ = false;            // WP-275: no transient context at the start
  incDtLatched_ = 0.0;
  incTimeLatched_ = 0.0;
  if (corotActive_) {                 // rewind the corot committed state too
    uDn_.Zero();
    uDcur_.Zero();
  }
  if (hypoActive_) {                  // hypo (ADR 79 P2): reset the feed strain
    std::fill(hypoFeed_.begin(), hypoFeed_.end(), 0.0);
    std::fill(hypoFeedCommit_.begin(), hypoFeedCommit_.end(), 0.0);
  }
  return retVal;
}

// update(): trial u → strains → setTrialStrain ONLY. p NEVER enters the
// constitutive update (the effective-stress seam, ADR §1.4/§3.2) — it acts
// solely through the Q block in assembly.
//
// -geom corot (ADR 78): the per-evaluation frame refresh lives HERE (seam 0),
// then uSolScratch_ becomes the DEFORMATIONAL displacement u_d = Rᵀx⁰ − X⁰
// (seam 2) so the same reference-B strain path below feeds the material small
// strain in the corotated frame. Q_rot = R̄·Q is refreshed alongside R — the
// one per-evaluation cost the coupling blocks add.
int LadrunoUP::update(void)
{
  if (!geomValid_)
    return -1;

  if (hypoActive_)                 // ADR 79 P2: rate-form UL — own lane
    return this->updateHypo();

  if (!corotActive_) {
    for (int a = 0; a < nNodes_; a++) {
      const Vector &d = theNodes_[a]->getTrialDisp();
      for (int i = 0; i < ndm_; i++)
        uSolScratch_(a * ndm_ + i) = d(i);
    }
  } else {
    for (int a = 0; a < nNodes_; a++) {
      const Vector &X = theNodes_[a]->getCrds();
      const Vector &d = theNodes_[a]->getTrialDisp();
      for (int i = 0; i < 3; i++) {
        refCrdsScratch_(a, i) = X(i);
        curCrdsScratch_(a, i) = X(i) + d(i);
      }
    }
    if (theGeom_->update(nNodes_, refCrdsScratch_, curCrdsScratch_) != 0) {
      // collapsed/inverted cloud (det(H) <= 0): the seam degraded ITSELF to
      // R=I, Γ=0 — mirror that here so the element caches stay a consistent
      // pair with the seam if anything evaluates before the step is cut
      // (review #7: pre-fix, Rcur_/QrotBlk_/uDcur_ kept the PREVIOUS frame
      // while the seam globalized at R=I — a frame-mixed operator). Then
      // signal the integrator to cut the step.
      Rcur_.Zero();
      Rcur_(0, 0) = Rcur_(1, 1) = Rcur_(2, 2) = 1.0;
      QrotBlk_ = Qblk_;
      theGeom_->localizeDisp(uDcur_, uDcur_);   // R=I deformational disp
      return -1;
    }
    theGeom_->localizeDisp(uDcur_, uDcur_);   // aliasing is contract-legal
    uSolScratch_ = uDcur_;                    // strain path below reads uSolScratch_;
                                              // uDcur_ survives (getRayleighDampingForces
                                              // clobbers uSolScratch_ with velocities)
    theGeom_->getCurrentFrame(Rcur_);

    // Q_rot[(a,i), b] = Σ_j R(i,j)·Q[(a,j), b] — rows rotated to the current
    // frame; pressure columns are scalars and do not rotate (ADR 78 §3.2).
    for (int a = 0; a < nNodes_; a++)
      for (int i = 0; i < 3; i++) {
        int row = a * 3 + i;
        for (int bb = 0; bb < nP_; bb++) {
          double s = 0.0;
          for (int j = 0; j < 3; j++)
            s += Rcur_(i, j) * Qblk_[(a * 3 + j) * nP_ + bb];
          QrotBlk_[row * nP_ + bb] = s;
        }
      }
    if (corotConsistent_)                       // Ladruno (WP-269)
      upConsistentCoupling(theGeom_, Qblk_, QrotBlk_, nNodes_ * 3, nP_);
  }

  int ret = 0;
  for (int gp = 0; gp < nGP_; gp++) {
    this->formB(gp, Bscratch_);
    epsScratch_.addMatrixVector(0.0, Bscratch_, uSolScratch_, 1.0);
    ret += theMaterials_[gp]->setTrialStrain(epsScratch_);
  }
  return ret;
}

// -geom hypo (ADR 79 P2): the per-evaluation heart. Per GP:
//   1. Hughes–Winget midpoint objective strain increment from committed vs
//      trial nodal displacements, de-rotated into the fixed unrotated
//      (Green–Naghdi) material frame (LadrunoHypoKernel.h);
//   2. accumulate into hypoFeed_ (rewritten from COMMITTED state every call —
//      Newton iterations never double-accumulate) and drive the UNCHANGED
//      small-strain material via setTrialStrain;
//   3. refresh the current-configuration caches all assembly consumes: spatial
//      solid/pressure gradients (via F_trial⁻¹), dv = J·dV, polar R (stress /
//      tangent push-forward), tr(Δε) (the Δln J continuity increment), the
//      porosity-dependent storage coefficient 1/Q̄(n(J)), the spatial
//      permeability kc(J)·R·diag(k̄)·Rᵀ, and the current-config Q/H/S blocks
//      (Q reuses the corot QrotBlk_ slot — one "current coupling" cache).
// A collapsed/inverted trial or midpoint configuration returns −1 (step cut).
int LadrunoUP::updateHypo(void)
{
  double un[UP_MAX_NODES * 3], u1[UP_MAX_NODES * 3];
  for (int a = 0; a < nNodes_; a++) {
    const Vector &dc = theNodes_[a]->getDisp();       // committed
    const Vector &dt = theNodes_[a]->getTrialDisp();  // trial
    for (int i = 0; i < 3; i++) {
      un[a * 3 + i] = dc(i);
      u1[a * 3 + i] = dt(i);
    }
  }

  std::fill(QrotBlk_.begin(), QrotBlk_.end(), 0.0);
  std::fill(HcurBlk_.begin(), HcurBlk_.end(), 0.0);
  std::fill(ScurBlk_.begin(), ScurBlk_.end(), 0.0);

  int ret = 0;
  for (int gp = 0; gp < nGP_; gp++) {
    const double *dNdX = &dNuAll_[gp * nNodes_ * 3];   // reference gradients
    const double *dNpRef = &dNpAll_[gp * nP_ * 3];
    double *gU = &hypoDNuX_[gp * nNodes_ * 3];
    double *gP = &hypoDNpX_[gp * nP_ * 3];

    // WP-266: the per-GP kinematics (HW objective increment, R1, J1, tr(Δε),
    // dv, spatial gradients via F_trial⁻¹) is LadrunoUPHypoKernel.h's
    // gpKinematics<double> — the same operations, so bit-identical.
    double deps[6], R1[9], J1, trDeps, dvCur;
    if (!ladruno_up_hypo::gpKinematics(nNodes_, nP_, dNdX, dNpRef, dv_[gp],
                                       un, u1, deps, R1, J1, trDeps, dvCur,
                                       gU, gP)) {
      opserr << "LadrunoUP::updateHypo - collapsed/inverted trial or midpoint "
                "configuration at GP " << gp << " (element " << this->getTag()
             << ", det <= 0)\n";
      return -1;
    }

    for (int c = 0; c < 6; c++) {
      hypoFeed_[gp * 6 + c] = hypoFeedCommit_[gp * 6 + c] + deps[c];
      epsScratch_(c) = hypoFeed_[gp * 6 + c];
    }
    ret += theMaterials_[gp]->setTrialStrain(epsScratch_);

    for (int c = 0; c < 9; c++)
      hypoR_[gp * 9 + c] = R1[c];
    hypoJ_[gp] = J1;
    hypoTrDeps_[gp] = trDeps;
    hypoDvCur_[gp] = dvCur;

    // porosity-evolved storage coefficient 1/Q̄(n(J)) + spatial permeability
    // k_sp = kc(n)·R·diag(k̄)·Rᵀ (Kozeny–Carman when -kozenyCarman; axes
    // skeleton-attached, the ADR 78 §3.4 physics) — kernel gpPoroPerm.
    double ksp[9];
    ladruno_up_hypo::gpPoroPerm(J1, R1, poro_, Kf_, biotAlpha_, Ks_, kbar_,
                                kozenyCarman_, hypoInvQbar_[gp], ksp);
    for (int c = 0; c < 9; c++)
      hypoKsp_[gp * 9 + c] = ksp[c];

    // current-config blocks: Q (into the QrotBlk_ slot), H, S
    const double *Np = &NpAll_[gp * nP_];
    ladruno_up_hypo::addQcur(nNodes_, nP_, gU, Np, biotAlpha_, dvCur,
                             QrotBlk_.data());
    ladruno_up_hypo::addHScur(nP_, gP, ksp, Np, hypoInvQbar_[gp], dvCur,
                              HcurBlk_.data(), ScurBlk_.data());
  }
  return ret;
}

// n(J) = 1 − (1−n₀)/J — the kinematic porosity update (solid grains
// incompressible relative to the skeleton; the ADR 78 §3.7 deferral, opened by
// hypo's J). Clamped away from 0/1 so downstream 1/Q̄ and Kozeny–Carman stay
// finite on extreme (but not yet inverted) states.
double LadrunoUP::hypoPorosity(int gp) const
{
  return ladruno_up_hypo::porosity(hypoJ_[gp], poro_);   // WP-266: one copy
}

// hypo u-row internal force: ∫ Bᵀ(σ_sp − αp·m) dv on the current configuration,
// σ_sp = R·σ_mat·Rᵀ (the unrotated-frame material stress pushed forward). The
// −αp leg contracted against the SAME spatial gradients is exactly −Q_cur·p, so
// K/Q frame-and-configuration consistency is structural (the ADR 78 §3.2
// argument carried to hypo). Fills pScratch_ as a side effect.
void LadrunoUP::buildCoreForceHypo(Vector &fu)
{
  fu.Zero();
  for (int bb = 0; bb < nP_; bb++)
    pScratch_(bb) = theNodes_[carrierNodes_[bb]]->getTrialDisp()(ndm_);

  // WP-266: the per-GP force is LadrunoUPHypoKernel.h's addForceUHypo<double>
  // (accumulates straight into fu's contiguous storage; same operations).
  double *fuData = &fu(0);
  const double *pNodal = &pScratch_(0);
  for (int gp = 0; gp < nGP_; gp++) {
    const Vector &sMatV = theMaterials_[gp]->getStress();
    double sMat[6];
    for (int c = 0; c < 6; c++) sMat[c] = sMatV(c);
    double p = ladruno_up_hypo::gpPressure(nP_, &NpAll_[gp * nP_], pNodal);
    ladruno_up_hypo::addForceUHypo(nNodes_, &hypoR_[gp * 9], sMat, p,
                                   &hypoDNuX_[gp * nNodes_ * 3], hypoDvCur_[gp],
                                   biotAlpha_, fuData);
  }
}

// hypo solid tangent: ∫ Bᵀ c B dv (c = the material 6×6 pushed forward by the
// energy-consistent Voigt bond rotation) + the standard SYMMETRIC initial-
// stress term δ_ik·∫ ∂Nₐ/∂x_j σ_jl ∂N_b/∂x_l dv built from the TOTAL stress
// (σ_sp − αp·m — pore pressure feeds the load stiffness, ADR 78 §3.2), all on
// the current configuration. Rate-convection terms omitted (the "residual
// exact, tangent dominant-term" policy); Ks stays symmetric.
void LadrunoUP::buildSolidKHypo(Matrix &Ks)
{
  // WP-266: the per-GP body is LadrunoUPHypoKernel.h's addSolidKHypoGP,
  // accumulated in a row-major buffer in the same order, then copied (bit-
  // identical to the in-place Matrix accumulation it replaces).
  const int nU = nNodes_ * 3;
  double ksBuf[UP_MAX_NODES * 3 * UP_MAX_NODES * 3];
  for (int k = 0; k < nU * nU; k++) ksBuf[k] = 0.0;
  for (int gp = 0; gp < nGP_; gp++) {
    const Matrix &Dm = theMaterials_[gp]->getTangent();
    double Dmat[36];
    for (int r = 0; r < 6; r++)
      for (int c = 0; c < 6; c++)
        Dmat[6 * r + c] = Dm(r, c);
    const Vector &sMatV = theMaterials_[gp]->getStress();
    double sMat[6];
    for (int c = 0; c < 6; c++) sMat[c] = sMatV(c);
    double p = this->gpPressure(gp);
    ladruno_up_hypo::addSolidKHypoGP(nNodes_, &hypoR_[gp * 9], Dmat, sMat, p,
                                     biotAlpha_, &hypoDNuX_[gp * nNodes_ * 3],
                                     hypoDvCur_[gp], ksBuf, nU);
  }
  for (int i = 0; i < nU; i++)
    for (int j = 0; j < nU; j++)
      Ks(i, j) = ksBuf[i * nU + j];
}

// ===========================================================================
//  assembly helpers
// ===========================================================================

// solid strain-displacement operator at GP (local solid DOF order a*ndm+i).
// formulation==1: mean-dilatation B-bar — distribute (mean − local) dilatation
// over the normal strains, 2D factor 1/2 (family LadrunoQuad), 3D factor 1/3
// (family LadrunoBrick); shear rows untouched; p-side untouched (ADR §3.4).
void LadrunoUP::formB(int gp, Matrix &B) const
{
  const double *dNu = &dNuAll_[gp * nNodes_ * ndm_];
  const bool bbar = (formulation_ == 1);
  B.Zero();

  if (ndm_ == 2) {
    for (int a = 0; a < nNodes_; a++) {
      double bx = dNu[a * 2 + 0];
      double by = dNu[a * 2 + 1];
      int cx = 2 * a, cy = 2 * a + 1;
      if (bbar) {
        double ex = 0.5 * (dNuBar_[a * 2 + 0] - bx);
        double ey = 0.5 * (dNuBar_[a * 2 + 1] - by);
        B(0, cx) = bx + ex;  B(0, cy) = ey;
        B(1, cx) = ex;       B(1, cy) = by + ey;
      } else {
        B(0, cx) = bx;
        B(1, cy) = by;
      }
      B(2, cx) = by;
      B(2, cy) = bx;
    }
  } else {
    for (int a = 0; a < nNodes_; a++) {
      double bg[3] = {dNu[a * 3 + 0], dNu[a * 3 + 1], dNu[a * 3 + 2]};
      int col[3] = {3 * a, 3 * a + 1, 3 * a + 2};
      if (bbar) {
        double e[3];
        for (int j = 0; j < 3; j++)
          e[j] = (dNuBar_[a * 3 + j] - bg[j]) / 3.0;
        for (int i = 0; i < 3; i++)          // normal rows
          for (int j = 0; j < 3; j++)
            B(i, col[j]) = ((i == j) ? bg[j] : 0.0) + e[j];
      } else {
        B(0, col[0]) = bg[0];
        B(1, col[1]) = bg[1];
        B(2, col[2]) = bg[2];
      }
      // shear rows {γxy, γyz, γzx} — OpenSees 3D Voigt (family LadrunoBrick)
      B(3, col[0]) = bg[1];  B(3, col[1]) = bg[0];
      B(4, col[1]) = bg[2];  B(4, col[2]) = bg[1];
      B(5, col[0]) = bg[2];  B(5, col[2]) = bg[0];
    }
  }
}

void LadrunoUP::buildSolidK(Matrix &Ks, bool initial)
{
  Ks.Zero();
  for (int gp = 0; gp < nGP_; gp++) {
    this->formB(gp, Bscratch_);
    const Matrix &D = initial ? theMaterials_[gp]->getInitialTangent()
                              : theMaterials_[gp]->getTangent();
    Ks.addMatrixTripleProduct(1.0, Bscratch_, D, dv_[gp]);
  }
}

// core-frame TOTAL solid force fu = ∫Bᵀσ′dV − Q·p_trial (ADR 78 §3.2): the one
// vector globalizeForce/Stiff consume under corot. Both legs use the same
// reference-B / core frame, so K/Q frame consistency is structural, and K_geo
// receives the total-stress (effective + pore) prestress — the physically
// correct load stiffness for a saturated medium. Both legs are self-
// equilibrated per component (Σ_a ∇N_a = 0), so the seam's centroid
// back-reaction stays zero. Fills pScratch_ (trial nodal p) as a side effect.
void LadrunoUP::buildCoreForce(Vector &fu)
{
  fu.Zero();
  for (int gp = 0; gp < nGP_; gp++) {
    this->formB(gp, Bscratch_);
    const Vector &sigma = theMaterials_[gp]->getStress();
    fu.addMatrixTransposeVector(1.0, Bscratch_, sigma, dv_[gp]);
  }
  for (int bb = 0; bb < nP_; bb++)
    pScratch_(bb) = theNodes_[carrierNodes_[bb]]->getTrialDisp()(ndm_);
  for (int row = 0; row < nU_; row++) {
    double s = 0.0;
    for (int bb = 0; bb < nP_; bb++)
      s += Qblk_[row * nP_ + bb] * pScratch_(bb);
    fu(row) -= s;
  }
}

// solid mass block: consistent ∫ρ NᵀN dV (ρ = material getRho() = SATURATED
// mixture density, the pinned convention — ADR §3.5), or, under -lumped, the
// HRZ row-sum diagonal (partition of unity ⇒ m_a = ∫ρ N_a dV).
void LadrunoUP::buildSolidMass(Matrix &Ms) const
{
  Ms.Zero();
  for (int gp = 0; gp < nGP_; gp++) {
    double rho = theMaterials_[gp]->getRho();
    if (rho == 0.0)
      continue;
    const double *Nu = &NuAll_[gp * nNodes_];
    if (lumpedMass_) {
      for (int a = 0; a < nNodes_; a++) {
        double m = rho * Nu[a] * dv_[gp];
        for (int i = 0; i < ndm_; i++)
          Ms(a * ndm_ + i, a * ndm_ + i) += m;
      }
    } else {
      for (int a = 0; a < nNodes_; a++)
        for (int c = 0; c < nNodes_; c++) {
          double m = rho * Nu[a] * Nu[c] * dv_[gp];
          for (int i = 0; i < ndm_; i++)
            Ms(a * ndm_ + i, c * ndm_ + i) += m;
        }
    }
  }
}

// SOLID-ONLY Rayleigh (contract obligation 2, ADR §3.2):
//   C_Ray = αM·M_s + βK·K_s(current) + βK0·K_s(initial) + βKc·K_s(committed)
// u-u block only, from the element's OWN copies. Porting reference
// SSPquadUP.cpp:437–449 — which folds betaK0/betaKc onto the CURRENT solid K;
// fixed here with true initial/committed copies.
void LadrunoUP::buildCRaySolid(Matrix &C)
{
  C.Zero();
  if (alphaM != 0.0) {
    this->buildSolidMass(MsolScratch_);
    C.addMatrix(1.0, MsolScratch_, alphaM);
  }
  if (betaK != 0.0) {
    this->buildSolidK(KsolScratch_, false);
    C.addMatrix(1.0, KsolScratch_, betaK);
  }
  if (betaK0 != 0.0) {
    if (!kInitSolidValid_) {
      this->buildSolidK(KinitSolid_, true);
      kInitSolidValid_ = true;
    }
    C.addMatrix(1.0, KinitSolid_, betaK0);
  }
  if (betaKc != 0.0) {
    if (!kcSolidValid_) {
      // first use before any commit: committed == initial trial state
      this->buildSolidK(KcSolid_, false);
      kcSolidValid_ = true;
    }
    C.addMatrix(1.0, KcSolid_, betaKc);
  }
}

void LadrunoUP::gpAccel(int gp, double *acc) const
{
  for (int i = 0; i < ndm_; i++)
    acc[i] = 0.0;
  const double *Nu = &NuAll_[gp * nNodes_];
  for (int a = 0; a < nNodes_; a++) {
    const Vector &an = theNodes_[a]->getTrialAccel();
    for (int i = 0; i < ndm_; i++)
      acc[i] += Nu[a] * an(i);
  }
}

double LadrunoUP::gpPressure(int gp) const
{
  double p = 0.0;
  const double *Np = &NpAll_[gp * nP_];
  for (int bb = 0; bb < nP_; bb++)
    p += Np[bb] * theNodes_[carrierNodes_[bb]]->getTrialDisp()(ndm_);
  return p;
}

// ===========================================================================
//  the six §3.2 contract APIs
// ===========================================================================

// [ K , −Q ; 0 , H ] — the honest-p tangent (Book eq 3.66; unsymmetric once
// paired with getDamp's Qᵀ: the deliberate divergence from upstream's
// symmetric-negative rate-DOF trick).
const Matrix &LadrunoUP::getTangentStiff(void)
{
  K_.Zero();
  if (!geomValid_)
    return K_;

  // hypo (ADR 79 P2): the spatial solid tangent (pushed-forward c + total-
  // stress geometric term, current dv) replaces the reference build wholesale.
  if (hypoActive_)
    this->buildSolidKHypo(KsolScratch_);
  else
    this->buildSolidK(KsolScratch_, false);

  // corot (ADR 78 §3.1/§3.2): globalize the core solid K through seam 3 with
  // the TOTAL core force (∫Bᵀσ′dV − Q·p) so K_geo carries the total-stress
  // prestress; the u-p column block becomes −R̄Q (dominant term of the exact
  // ∂[globalizeForce]/∂p, the corot v2.0 tangent policy).
  if (corotActive_) {
    this->buildCoreForce(fuScratch_);
    theGeom_->globalizeStiff(KsolScratch_, fuScratch_, KsolScratch_);
  }

  for (int a = 0; a < nNodes_; a++)
    for (int i = 0; i < ndm_; i++)
      for (int c = 0; c < nNodes_; c++)
        for (int j = 0; j < ndm_; j++)
          K_(uOff_[a] + i, uOff_[c] + j) = KsolScratch_(a * ndm_ + i, c * ndm_ + j);

  // hypo shares the QrotBlk_ slot: under hypo it holds the CURRENT-config Q
  // (rebuilt each updateHypo), under corot the row-rotated R̄Q.
  const double *Quse = (corotActive_ || hypoActive_) ? QrotBlk_.data()
                                                     : Qblk_.data();
  for (int a = 0; a < nNodes_; a++)
    for (int i = 0; i < ndm_; i++) {
      int row = a * ndm_ + i;
      for (int bb = 0; bb < nP_; bb++)
        K_(uOff_[a] + i, pOff_[carrierNodes_[bb]]) = -Quse[row * nP_ + bb];
    }

  const double *Huse = hypoActive_ ? HcurBlk_.data() : Hblk_.data();
  for (int bb = 0; bb < nP_; bb++)
    for (int cc = 0; cc < nP_; cc++)
      K_(pOff_[carrierNodes_[bb]], pOff_[carrierNodes_[cc]]) = Huse[bb * nP_ + cc];

  // WP-275 transient guard (#1180): the incremental p-row's rate block, scaled
  // by c1 here instead of by c2 in getDamp (whose p-rows are zero meanwhile)
  double dtInc = 0.0;
  if (this->incPRowActive(dtInc))
    this->addIncPRowBlock(K_, dtInc);

  return K_;
}

// ---- WP-275: the transient guard ------------------------------------------

bool LadrunoUP::incPRowActive(double &dt)
{
  dt = 0.0;
  if (!(corotActive_ || hypoActive_) || !incPRowLatched_)
    return false;
  Domain *dom = this->getDomain();
  if (dom == 0)
    return false;
  dt = dom->getDT();
  // the latch must come from THIS step's residual: a tangent formed before
  // the step's first unbalance (the Linear algorithm forms K first) sees the
  // previous step's latch; it then takes the unguarded operator (getDamp's
  // p-rows restored: the pre-WP-275 tangent, so a Linear transient step is
  // unchanged and a Linear static step after a transient one is plain)
  if (dt > 0.0 && dom->getCurrentTime() == incTimeLatched_)
    return true;
  dt = 0.0;
  return false;
}

// (1/dt)·[Q_effᵀ , S + αH̃] onto the p-rows of K — the exact derivative of the
// incremental rate terms [Qᵀ·Δu_d + (S + αH̃)·Δp]/Δt in the shipped coupling
// (corot: the p-row partner of the tangent's u-p block, R̄Q or the exact G(Q);
// hypo: Q_cur, the dominant term of ∂(α tr Δε dv)/∂u, WP-266). The SAME
// blocks getDamp places when the guard is off, so only their scale changes.
void LadrunoUP::addIncPRowBlock(Matrix &K, double dt)
{
  const double *Quse = QrotBlk_.data();      // corot | hypo only
  const double *Suse = hypoActive_ ? ScurBlk_.data() : Sblk_.data();
  const double al = this->stabAlphaValue();
  for (int bb = 0; bb < nP_; bb++) {
    const int pr = pOff_[carrierNodes_[bb]];
    for (int a = 0; a < nNodes_; a++)
      for (int i = 0; i < ndm_; i++)
        K(pr, uOff_[a] + i) += Quse[(a * ndm_ + i) * nP_ + bb] / dt;
    for (int cc = 0; cc < nP_; cc++)
      K(pr, pOff_[carrierNodes_[cc]]) +=
          (Suse[bb * nP_ + cc] + al * HtUnit_[bb * nP_ + cc]) / dt;
  }
}

// [ K₀ , −Q ; 0 , H ] with NONZERO p-rows — a family-idiom copy of upstream's
// solid-only Ki would make initial-stiffness STATICS structurally singular
// (ADR §3.2). Cached; invalidated by updateMaterialStage / perm setParameter.
// Under -geom corot this DELIBERATELY stays the reference-configuration
// operator (R = I semantics — consistent with "initial" and with LadrunoBrick
// sweep #7, which forces cur == ref before globalizing K₀; here we simply
// never let getInitialStiff touch the live frame). ADR 78 §3.6.
const Matrix &LadrunoUP::getInitialStiff(void)
{
  if (!geomValid_) {
    K_.Zero();
    return K_;
  }
  // WP-275 transient guard: INITIAL_TANGENT / HALL schemes pair this with
  // getDamp, whose p-rows are zero under the guard, so the rate block rides
  // here too (on a copy: K0_ stays the cached reference operator)
  double dtInc = 0.0;
  if (this->incPRowActive(dtInc)) {
    K_ = this->getInitialStiffCached();
    this->addIncPRowBlock(K_, dtInc);
    return K_;
  }
  return this->getInitialStiffCached();
}

const Matrix &LadrunoUP::getInitialStiffCached(void)
{
  if (k0Valid_ && !k0Dirty_)
    return K0_;

  K0_.Zero();
  this->buildSolidK(KsolScratch_, true);
  for (int a = 0; a < nNodes_; a++)
    for (int i = 0; i < ndm_; i++)
      for (int c = 0; c < nNodes_; c++)
        for (int j = 0; j < ndm_; j++)
          K0_(uOff_[a] + i, uOff_[c] + j) = KsolScratch_(a * ndm_ + i, c * ndm_ + j);

  for (int a = 0; a < nNodes_; a++)
    for (int i = 0; i < ndm_; i++) {
      int row = a * ndm_ + i;
      for (int bb = 0; bb < nP_; bb++)
        K0_(uOff_[a] + i, pOff_[carrierNodes_[bb]]) = -Qblk_[row * nP_ + bb];
    }

  for (int bb = 0; bb < nP_; bb++)
    for (int cc = 0; cc < nP_; cc++)
      K0_(pOff_[carrierNodes_[bb]], pOff_[carrierNodes_[cc]]) = Hblk_[bb * nP_ + cc];

  k0Valid_ = true;
  k0Dirty_ = false;
  return K0_;
}

// [ C_Ray , 0 ; Qᵀ , S + H̃ ] — the rate-multiplying blocks. NEVER the base
// Element::getDamp (it composes βK·getTangentStiff(), which contains −Q/H —
// spurious u-forces from ṗ and spurious ṗ-diffusion damping). H̃ only for
// equal-order pairs with -stab on (McGann; lands on ṗ per our contract).
const Matrix &LadrunoUP::getDamp(void)
{
  damp_.Zero();
  if (!geomValid_)
    return damp_;

  this->buildCRaySolid(CRayScratch_);
  // corot (ADR 78 §3.5): rotate the solid-only Rayleigh block as one —
  // globalizeStiff with a zero core force is the pure rotation R̄CR̄ᵀ (no
  // K_geo; damping is material, not load-stiffness). The αM·M part is exactly
  // invariant (m·I nodal blocks), so this rotates precisely the K-parts.
  // hypo (ADR 79 P2): C_Ray deliberately stays the REFERENCE-configuration
  // build — per-GP rotations define no single element frame to rotate it by.
  // αM·M is exactly invariant; the βK parts carry an O(rotation) frame
  // approximation in the DAMPING FORCES only (Rayleigh is itself a modeling
  // artifact; documented, ADR 79 P2 conventions).
  if (corotActive_)
    theGeom_->globalizeStiff(CRayScratch_, zeroFu_, CRayScratch_);
  for (int a = 0; a < nNodes_; a++)
    for (int i = 0; i < ndm_; i++)
      for (int c = 0; c < nNodes_; c++)
        for (int j = 0; j < ndm_; j++)
          damp_(uOff_[a] + i, uOff_[c] + j) = CRayScratch_(a * ndm_ + i, c * ndm_ + j);

  // WP-275 transient guard (#1180): the p-row rate block lives in
  // getTangentStiff (scaled by c1, the exact derivative of the incremental
  // p-row) while the guard is on — the p-rows here stay zero.
  double dtInc = 0.0;
  if (this->incPRowActive(dtInc))
    return damp_;

  // Qᵀ — p-rows, u-cols (the transpose of the tangent's −Q partner: the two
  // Q blocks living in DIFFERENT matrices is what makes the effective
  // transient tangent unsymmetric — the honest-p price, ADR §3.2).
  // corot: (R̄Q)ᵀ — the transpose partner of the tangent's −R̄Q and the
  // dominant Newton sensitivity of the storage coupling. The RESIDUAL does
  // not use this block times velocity: getResistingForceIncInertia swaps it
  // for the incremental Qᵀ·Δu_d/Δt (ADR 78 §3.3 — the chord-defect cure).
  // hypo: QrotBlk_ holds the current-config Q; S evolves with n(J) (ScurBlk_).
  const double *Quse = (corotActive_ || hypoActive_) ? QrotBlk_.data()
                                                     : Qblk_.data();
  for (int a = 0; a < nNodes_; a++)
    for (int i = 0; i < ndm_; i++) {
      int row = a * ndm_ + i;
      for (int bb = 0; bb < nP_; bb++)
        damp_(pOff_[carrierNodes_[bb]], uOff_[a] + i) = Quse[row * nP_ + bb];
    }

  double al = this->stabAlphaValue();
  const double *Suse = hypoActive_ ? ScurBlk_.data() : Sblk_.data();
  for (int bb = 0; bb < nP_; bb++)
    for (int cc = 0; cc < nP_; cc++)
      damp_(pOff_[carrierNodes_[bb]], pOff_[carrierNodes_[cc]]) =
          Suse[bb * nP_ + cc] + al * HtUnit_[bb * nP_ + cc];

  return damp_;
}

// [ M , 0 ; 0 , 0 ] — solid mixture mass only; p-rows STAY zero in the honest-p
// contract (upstream parks −S here; ours multiplies ṗ and lives in getDamp).
const Matrix &LadrunoUP::getMass(void)
{
  mass_.Zero();
  if (!geomValid_)
    return mass_;

  this->buildSolidMass(MsolScratch_);
  for (int a = 0; a < nNodes_; a++)
    for (int i = 0; i < ndm_; i++)
      for (int c = 0; c < nNodes_; c++)
        for (int j = 0; j < ndm_; j++)
          mass_(uOff_[a] + i, uOff_[c] + j) = MsolScratch_(a * ndm_ + i, c * ndm_ + j);

  return mass_;
}

// [ ∫Bᵀσ′dV − Q·p − body ; H·p − f_seep ] — NO rate terms here: static-path
// correctness (drained solid + steady seepage, the genuinely new capability)
// depends on it. Rate terms enter ONLY through getResistingForceIncInertia.
const Vector &LadrunoUP::getResistingForce(void)
{
  resid_.Zero();
  incPRowLatched_ = false;   // WP-271: statics never take the incremental p-row
  incDtLatched_ = 0.0;
  if (!geomValid_)
    return resid_;

  const double *bAct  = (applyLoad_ == 1) ? appliedB_ : b_;
  const double *fbAct = (applyLoad_ == 1) ? appliedFluidBody_ : fluidBody_;

  // ---- u-rows: internal force + coupling + body force -----------------------
  if (hypoActive_) {
    // hypo (ADR 79 P2): spatial total-stress internal force on the current
    // configuration (fills pScratch_). Already global-frame — no globalize.
    // Body force stays a dead load per REFERENCE volume (the brick/finite
    // convention — keeps the summed-reaction weight identity exact), on the
    // pinned saturated mixture rho.
    this->buildCoreForceHypo(fuScratch_);
    for (int a = 0; a < nNodes_; a++)
      for (int i = 0; i < ndm_; i++)
        resid_(uOff_[a] + i) += fuScratch_(a * ndm_ + i);
    for (int gp = 0; gp < nGP_; gp++) {
      double rho = theMaterials_[gp]->getRho();
      if (rho == 0.0)
        continue;
      const double *Nu = &NuAll_[gp * nNodes_];
      for (int a = 0; a < nNodes_; a++)
        for (int i = 0; i < ndm_; i++)
          resid_(uOff_[a] + i) -= Nu[a] * rho * bAct[i] * dv_[gp];
    }
  } else if (!corotActive_) {
    // linear (P1 path, bit-identical): internal + body accumulated per GP,
    // then −Q·p applied on the assembled u-rows.
    fuScratch_.Zero();
    for (int gp = 0; gp < nGP_; gp++) {
      this->formB(gp, Bscratch_);
      const Vector &sigma = theMaterials_[gp]->getStress();
      fuScratch_.addMatrixTransposeVector(1.0, Bscratch_, sigma, dv_[gp]);

      double rho = theMaterials_[gp]->getRho();   // saturated mixture (pinned)
      if (rho != 0.0) {
        const double *Nu = &NuAll_[gp * nNodes_];
        for (int a = 0; a < nNodes_; a++)
          for (int i = 0; i < ndm_; i++)
            fuScratch_(a * ndm_ + i) -= Nu[a] * rho * bAct[i] * dv_[gp];
      }
    }
    for (int a = 0; a < nNodes_; a++)
      for (int i = 0; i < ndm_; i++)
        resid_(uOff_[a] + i) += fuScratch_(a * ndm_ + i);

    // −Q·p on the u-rows (the pore-pressure force on the skeleton — in the
    // STATIC residual, unlike upstream where it only rides damp·vel)
    for (int bb = 0; bb < nP_; bb++)
      pScratch_(bb) = theNodes_[carrierNodes_[bb]]->getTrialDisp()(ndm_);
    for (int a = 0; a < nNodes_; a++)
      for (int i = 0; i < ndm_; i++) {
        int row = a * ndm_ + i;
        double s = 0.0;
        for (int bb = 0; bb < nP_; bb++)
          s += Qblk_[row * nP_ + bb] * pScratch_(bb);
        resid_(uOff_[a] + i) -= s;
      }
  } else {
    // corot (ADR 78 §3.2): the CORE-frame total force ∫Bᵀσ′dV − Q·p is
    // globalized as ONE vector — the K/Q frame consistency is structural.
    // (buildCoreForce also fills pScratch_, which the p-rows below reuse.)
    this->buildCoreForce(fuScratch_);
    theGeom_->globalizeForce(fuScratch_, fuScratch_);
    for (int a = 0; a < nNodes_; a++)
      for (int i = 0; i < ndm_; i++)
        resid_(uOff_[a] + i) += fuScratch_(a * ndm_ + i);

    // fixed-direction dead body load: a GLOBAL-frame quantity, kept OUT of
    // the core force and added back unrotated AFTER globalize (the
    // LadrunoBrick COROT-1 idiom).
    for (int gp = 0; gp < nGP_; gp++) {
      double rho = theMaterials_[gp]->getRho();
      if (rho == 0.0)
        continue;
      const double *Nu = &NuAll_[gp * nNodes_];
      for (int a = 0; a < nNodes_; a++)
        for (int i = 0; i < ndm_; i++)
          resid_(uOff_[a] + i) -= Nu[a] * rho * bAct[i] * dv_[gp];
    }
  }

  // ---- p-rows: H·p − f_seep --------------------------------------------------
  // hypo: the current-config, (optionally) Kozeny–Carman-scaled Darcy block.
  {
    const double *Huse = hypoActive_ ? HcurBlk_.data() : Hblk_.data();
    for (int bb = 0; bb < nP_; bb++) {
      double s = 0.0;
      for (int cc = 0; cc < nP_; cc++)
        s += Huse[bb * nP_ + cc] * pScratch_(cc);
      resid_(pOff_[carrierNodes_[bb]]) += s;
    }
  }

  // f_seep: drive = fluidBody − ü_trial when -dynSeepage on (SWANDYNE residual
  // treatment, ADR §3.1 — the deliberate divergence from upstream's dead code),
  // fluidBody only when off (upstream parity; the P1 equivalence gate's leg).
  // ü is interpolated at the GP through Nu; zero in statics (trial accel = 0).
  {
    double fseep[UP_MAX_NODES];
    for (int bb = 0; bb < nP_; bb++)
      fseep[bb] = 0.0;
    double drive[3], acc[3];
    for (int gp = 0; gp < nGP_; gp++) {
      if (dynSeepage_)
        this->gpAccel(gp, acc);
      else
        acc[0] = acc[1] = acc[2] = 0.0;
      for (int i = 0; i < ndm_; i++)
        drive[i] = fbAct[i] - acc[i];
      // corot (ADR 78 §3.4): ∇Np is MATERIAL-frame, the gravity/accel drive is
      // GLOBAL-frame — pull it back: drive_mat = Rᵀ·drive_global.
      if (corotActive_) {
        double dm[3];
        for (int i = 0; i < 3; i++)
          dm[i] = Rcur_(0, i) * drive[0] + Rcur_(1, i) * drive[1]
                + Rcur_(2, i) * drive[2];
        drive[0] = dm[0];  drive[1] = dm[1];  drive[2] = dm[2];
      }
      if (hypoActive_) {
        // hypo: SPATIAL gradients + spatial full-tensor permeability, current
        // dv — everything already global-frame, no pull-back (the corot Rᵀ
        // exists because corot assembles in the material frame; hypo does not).
        // WP-266: LadrunoUPHypoKernel.h addFseepCur<double>.
        ladruno_up_hypo::addFseepCur(nP_, &hypoDNpX_[gp * nP_ * 3],
                                     &hypoKsp_[gp * 9], rhoF_, drive,
                                     hypoDvCur_[gp], fseep);
      } else {
        ladruno_up::addFseep(&dNpAll_[gp * nP_ * ndm_], nP_, ndm_, kbar_,
                             rhoF_, drive, dv_[gp], fseep);
      }
    }
    for (int bb = 0; bb < nP_; bb++)
      resid_(pOff_[carrierNodes_[bb]]) -= fseep[bb];
  }

  // applied nodal loads (inertia unbalance)
  resid_.addVector(1.0, Qload_, -1.0);
  return resid_;
}

// getResistingForce + M·ü + getDamp()·v — the element adds the rate terms
// itself (contract obligation 1): integrators feed getDamp/getMass ONLY into
// the effective tangent and never assemble damp·vel/mass·accel into the
// residual; omitting this converges Newton onto the WRONG equation (the p-row
// would degenerate to steady seepage). The full damp product carries
// [C_Ray·u̇ ; Qᵀ·u̇ + (S+H̃)·ṗ] — the p-slot "velocity" IS ṗ.
const Vector &LadrunoUP::getResistingForceIncInertia(void)
{
  this->getResistingForce();          // fills resid_ (and clears the latch)
  if (!geomValid_)
    return resid_;

  // corot | hypo with a transient step (Δt > 0): the p-row takes the
  // incremental form below. Latch it BEFORE getDamp, so the WP-275 transient
  // guard zeroes getDamp's p-rows: the damp product then carries C_Ray·u̇ only
  // and the incremental terms are the whole p-row rate residual (the guard
  // moves their derivative into getTangentStiff).
  double dtInc = 0.0;
  if (corotActive_ || hypoActive_) {
    Domain *dom = this->getDomain();
    double dt = (dom != 0) ? dom->getDT() : 0.0;
    if (dt > 0.0) {
      incPRowLatched_ = true;      // WP-271: the DDM pass differentiates this form
      incDtLatched_ = dt;
      incTimeLatched_ = dom->getCurrentTime();   // WP-275: which step latched
      dtInc = dt;
    }
  }

  double buf[UP_MAX_DOF];

  for (int a = 0; a < nNodes_; a++) {
    const Vector &an = theNodes_[a]->getTrialAccel();
    for (int i = 0; i < ndm_; i++)
      buf[uOff_[a] + i] = an(i);
    if (pOff_[a] >= 0)
      buf[pOff_[a]] = an(ndm_);       // multiplied by zero p-rows of M anyway
  }
  Vector aVec(buf, nDof_);
  resid_.addMatrixVector(1.0, this->getMass(), aVec, 1.0);

  for (int a = 0; a < nNodes_; a++) {
    const Vector &vn = theNodes_[a]->getTrialVel();
    for (int i = 0; i < ndm_; i++)
      buf[uOff_[a] + i] = vn(i);
    if (pOff_[a] >= 0)
      buf[pOff_[a]] = vn(ndm_);       // = ṗ under the honest-p contract
  }
  Vector vVec(buf, nDof_);
  resid_.addMatrixVector(1.0, this->getDamp(), vVec, 1.0);

  // corot (ADR 78 §3.3): REPLACE the p-row rate terms wholesale. Two measured
  // failure modes force this, and they pin the exact shape of the fix:
  //  (1) THE CHORD DEFECT — (R̄Q)ᵀ·u̇ contracts integrator velocities, and the
  //      chord of a finite rotation increment carries an apparent volumetric
  //      rate 2(1−cosΔθ)/Δt per step: one-signed (systematic, never averages
  //      out), Q̄-amplified in
  //      undrained problems (order-1 spurious p at bearing-mechanism
  //      rotations). No velocity-linear operator can remove it (the chord
  //      contraction is representable by no spin) — only the INCREMENTAL form
  //      Qᵀ·(u_d − u_d,committed)/Δt, exactly zero under rigid motion, kills
  //      it.
  //  (2) THE MIXED-SCHEME PUMP — swapping ONLY the coupling to incremental
  //      while leaving S·ṗ on the integrator's Newmark velocity breaks the
  //      skew-symmetry of the discrete coupling pair and PUMPS the structural
  //      ringing (measured: the consolidation column's corot run grows a
  //      ±100·q p-oscillation at Δt = 0.02 where linear decays).
  // The cure is the Book's canonical u-p pairing (GN22 on u, GN11/backward
  // difference on the WHOLE p-row): under corot every p-row rate term goes
  // incremental — Qᵀ·Δu_d/Δt + (S + αH̃)·Δp/Δt — the standard
  // finite-deformation continuity discretization. Committed p comes from the
  // nodes (no extra state). Its Newton derivative (1/Δt)·[(R̄Q)ᵀ or G(Q)ᵀ,
  // S + αH̃] is placed in getTangentStiff by the WP-275 transient guard, so
  // the integrator scales it by c1 (exact), not by getDamp's c2 = γ/(βΔt)
  // (issue #1180: a γ/β factor on the p-row rate block, Newton linear at
  // 1 − β/γ). getDamp's p-rows are zero meanwhile, so the damp product above
  // added nothing to the p-rows and the increments below ARE the p-row rate
  // terms. Δt ≤ 0 (no transient step context, e.g. post-commit reporting)
  // falls back to the velocity form, where Δu_d = Δp = 0 anyway.
  if (corotActive_ && dtInc > 0.0) {
    const double al = this->stabAlphaValue();
    for (int bb = 0; bb < nP_; bb++) {
      double sNew = 0.0;
      for (int a = 0; a < nNodes_; a++)
        for (int i = 0; i < 3; i++) {
          int row = a * 3 + i;
          sNew += Qblk_[row * nP_ + bb] * (uDcur_(row) - uDn_(row));
        }
      for (int cc = 0; cc < nP_; cc++) {
        double spc = Sblk_[bb * nP_ + cc] + al * HtUnit_[bb * nP_ + cc];
        Node *nc = theNodes_[carrierNodes_[cc]];
        sNew += spc * (nc->getTrialDisp()(ndm_) - nc->getDisp()(ndm_));
      }
      resid_(pOff_[carrierNodes_[bb]]) += sNew / dtInc;
    }
  }

  // hypo (ADR 79 P2): the SAME whole-p-row incremental replacement (the ADR 78
  // §3.3 GN22/GN11 pairing carries over verbatim), with the coupling increment
  // now the TRUE volume change: per GP α·tr(Δε)·dv — tr(Δε) sums to ln J in
  // the midpoint limit (the Δln J continuity) and is EXACTLY zero on a rigid
  // increment, so the chord defect cannot arise by construction. S (evolved
  // with n(J)) and αH̃ go incremental with it — mixing schemes on the p-row is
  // the measured ADR-78 pump. The WP-275 transient guard applies as for corot
  // (getDamp's p-rows zero, the rate block in getTangentStiff with Q_cur).
  if (hypoActive_ && dtInc > 0.0) {
    const double al = this->stabAlphaValue();
    for (int bb = 0; bb < nP_; bb++) {
      double sNew = 0.0;
      for (int gp = 0; gp < nGP_; gp++)                          // α·Δln J
        sNew += NpAll_[gp * nP_ + bb] * biotAlpha_
              * hypoTrDeps_[gp] * hypoDvCur_[gp];
      for (int cc = 0; cc < nP_; cc++) {
        double spc = ScurBlk_[bb * nP_ + cc] + al * HtUnit_[bb * nP_ + cc];
        Node *nc = theNodes_[carrierNodes_[cc]];
        sNew += spc * (nc->getTrialDisp()(ndm_) - nc->getDisp()(ndm_));
      }
      resid_(pOff_[carrierNodes_[bb]]) += sNew / dtInc;
    }
  }

  return resid_;
}

// −M·(R·üg) with the p-slots of R·üg zeroed (belt-and-braces: M's p-rows are
// already structurally zero — ADR §3.2 table).
int LadrunoUP::addInertiaLoadToUnbalance(const Vector &accel)
{
  if (!geomValid_)
    return 0;

  double buf[UP_MAX_DOF];
  for (int a = 0; a < nNodes_; a++) {
    const Vector &Raccel = theNodes_[a]->getRV(accel);
    // per-node ndf: carrier (vertex) nodes ndm+1, mid-edge nodes ndm (TH). A
    // uniform ndm+1 check would spuriously reject every mid-edge node.
    int need = (pOff_[a] >= 0) ? (ndm_ + 1) : ndm_;
    if (Raccel.Size() != need) {
      opserr << "LadrunoUP::addInertiaLoadToUnbalance - element " << this->getTag()
             << ": matrix and vector sizes are incompatible\n";
      return -1;
    }
    for (int i = 0; i < ndm_; i++)
      buf[uOff_[a] + i] = Raccel(i);
    if (pOff_[a] >= 0)
      buf[pOff_[a]] = 0.0;            // p-slots zeroed (pin)
  }
  Vector ra(buf, nDof_);
  Qload_.addMatrixVector(1.0, this->getMass(), ra, -1.0);
  return 0;
}

// ===========================================================================
//  solid-only Rayleigh plumbing
// ===========================================================================

// Deliberately does NOT call Element::setRayleighDampingFactors — the base
// helper snapshots Kc = getTangentStiff() (which carries −Q/H under this
// contract) and allocates the shared-static machinery that only serves the
// base getDamp/getResistingForceIncInertia paths we fully override.
int LadrunoUP::setRayleighDampingFactors(double am, double bk, double bk0, double bkc)
{
  alphaM = am;
  betaK  = bk;
  betaK0 = bk0;
  betaKc = bkc;

  if (geomValid_) {
    if (betaKc != 0.0) {
      // snapshot the CURRENT (== last-committed at this call point) solid K
      this->buildSolidK(KcSolid_, false);
      kcSolidValid_ = true;
    }
    if (betaK0 != 0.0 && !kInitSolidValid_) {
      this->buildSolidK(KinitSolid_, true);
      kInitSolidValid_ = true;
    }
  }
  return 0;
}

// shadows the non-virtual base helper (which composes βK·getTangentStiff()):
// SOLID-ONLY C_Ray times the solid trial velocities; p-slots stay zero.
const Vector &LadrunoUP::getRayleighDampingForces(void)
{
  rayForce_.Zero();
  if (!geomValid_)
    return rayForce_;

  this->buildCRaySolid(CRayScratch_);
  if (corotActive_)   // same one-block rotation as getDamp (ADR 78 §3.5)
    theGeom_->globalizeStiff(CRayScratch_, zeroFu_, CRayScratch_);
  for (int a = 0; a < nNodes_; a++) {
    const Vector &vn = theNodes_[a]->getTrialVel();
    for (int i = 0; i < ndm_; i++)
      uSolScratch_(a * ndm_ + i) = vn(i);
  }
  fuScratch_.addMatrixVector(0.0, CRayScratch_, uSolScratch_, 1.0);
  for (int a = 0; a < nNodes_; a++)
    for (int i = 0; i < ndm_; i++)
      rayForce_(uOff_[a] + i) = fuScratch_(a * ndm_ + i);
  return rayForce_;
}

// ===========================================================================
//  loads
// ===========================================================================

// zeroLoad restores the ctor -body/-fluidBody values (they are ALWAYS-ON,
// upstream behavior — applyLoad_==0 selects them in getResistingForce).
void LadrunoUP::zeroLoad(void)
{
  Qload_.Zero();
  applyLoad_ = 0;
  for (int i = 0; i < 3; i++) {
    appliedB_[i] = 0.0;
    appliedFluidBody_[i] = 0.0;
  }
}

// LOAD_TAG_SelfWeight REPLACES the active body+fluidBody with loadFactor-scaled
// ctor values — BOTH the solid rows and the seepage source (the staging knob
// the P4 gravity recipe drives, ADR §4.1). Every other elemental load type is
// rejected with a named error (surface tractions come later via standard
// patterns — NOT the SSP side-pressure route, whose index bug ADR §3.5 logs).
int LadrunoUP::addLoad(ElementalLoad *theLoad, double loadFactor)
{
  int type;
  const Vector &data = theLoad->getData(type, loadFactor);

  if (type == LOAD_TAG_SelfWeight) {
    if (data.Size() < ndm_) {
      opserr << "LadrunoUP::addLoad - element " << this->getTag()
             << ": SelfWeight data has " << data.Size() << " entries, need "
             << ndm_ << "\n";
      return -1;
    }
    applyLoad_ = 1;
    for (int i = 0; i < ndm_; i++) {
      appliedB_[i]         += loadFactor * data(i) * b_[i];
      appliedFluidBody_[i] += loadFactor * data(i) * fluidBody_[i];
    }
    return 0;
  }

  opserr << "LadrunoUP::addLoad - element " << this->getTag()
         << ": elemental load type " << type
         << " is not supported by LadrunoUP (only SelfWeight; use standard "
            "load patterns for surface loads)\n";
  return -1;
}

// ===========================================================================
//  parameters — the updateMaterialStage transport (contract obligation 3)
// ===========================================================================

int LadrunoUP::setParameter(const char **argv, int argc, Parameter &param)
{
  if (argc < 1)
    return -1;

  // element permeabilities (live k̄ updates — upstream keep, bug-fixed wiring:
  // brickUP's zPerm→y-id defect is one of the §3.5 fix items)
  if (strcmp(argv[0], "xPerm") == 0) {
    param.setValue(kbar_[0]);           // WP-271: getParamValue reads it
    return param.addObject(3, this);
  }
  if (strcmp(argv[0], "yPerm") == 0) {
    param.setValue(kbar_[1]);
    return param.addObject(4, this);
  }
  if (strcmp(argv[0], "zPerm") == 0) {
    if (ndm_ == 3) {
      param.setValue(kbar_[2]);
      return param.addObject(5, this);
    }
    return -1;
  }

  // WP-271: the remaining element constants, for updateParameter AND the DDM
  // sensitivities (ids: ladruno_up_sens::ParamID). Matched BEFORE the material
  // catch-all, so a skeleton material's parameter of the same name needs the
  // explicit "material <gp> <name>" form.
  if (strcmp(argv[0], "perm") == 0) {             // every k̄_i = θ at once
    for (int i = 1; i < ndm_; i++)
      if (kbar_[i] != kbar_[0]) {
        opserr << "LadrunoUP::setParameter - element " << this->getTag()
               << ": 'perm' sets every k̄_i to one value and needs an isotropic "
                  "-perm (got " << kbar_[0] << " / " << kbar_[i]
               << "); use xPerm / yPerm / zPerm\n";
        return -1;
      }
    param.setValue(kbar_[0]);
    return param.addObject(ladruno_up_sens::PID_PERM, this);
  }
  if (strcmp(argv[0], "biotAlpha") == 0) {
    param.setValue(biotAlpha_);
    return param.addObject(ladruno_up_sens::PID_BIOT_ALPHA, this);
  }
  if (strcmp(argv[0], "poro") == 0 || strcmp(argv[0], "porosity") == 0) {
    param.setValue(poro_);
    return param.addObject(ladruno_up_sens::PID_PORO, this);
  }
  if (strcmp(argv[0], "Kf") == 0) {
    param.setValue(Kf_);
    return param.addObject(ladruno_up_sens::PID_KF, this);
  }
  if (strcmp(argv[0], "Ks") == 0) {
    param.setValue(Ks_);
    return param.addObject(ladruno_up_sens::PID_KS, this);
  }

  // Ladruno (WP-274): the runtime corot tangent switch. `corotTangent` is
  // element-only and always claimed (a non-corot element refuses by name);
  // `exactTangent` is claimed here only under corot and is ALSO forwarded to
  // every GP material. Ids 27411/27412 are outside ladruno_up_sens's element
  // parameters, so activateParameter's maskBit ignores them (paramMask_ stays 0).
  if (strcmp(argv[0], "corotTangent") == 0) {
    param.setValue(corotConsistent_ ? 1.0 : 0.0);
    return param.addObject(corotActive_ ? 27411 : 27412, this);
  }
  if (strcmp(argv[0], "exactTangent") == 0) {
    int res = -1;
    if (corotActive_) {
      param.addObject(27411, this);
      res = 0;
    }
    for (int i = 0; i < nGP_; i++) {
      int matRes = theMaterials_[i]->setParameter(argv, argc, param);
      if (matRes != -1)
        res = matRes;
    }
    return res;
  }

  // per-GP material forwarding (family idiom)
  if ((strstr(argv[0], "material") != 0) && (strcmp(argv[0], "materialState") != 0)) {
    if (argc < 3)
      return -1;
    int pointNum = atoi(argv[1]);
    if (pointNum > 0 && pointNum <= nGP_)
      return theMaterials_[pointNum - 1]->setParameter(&argv[2], argc - 2, param);
    return -1;
  }

  // catch-all → every GP material (the upstream idiom; this is how
  // MaterialStageParameter's {"updateMaterialStage", matTag} reaches the
  // materials). When a material ACCEPTED a stage flip, co-register the element
  // itself so updateParameter(1) can dirty the stabilization-α / K₀ /
  // initial-solid-K caches (ADR §3.2 obligation 3; the SSP freeze-at-initial
  // trap). Co-registering only on acceptance keeps MaterialStageParameter's
  // find-one-element domain scan honest (it stops at the first res != -1).
  int res = -1;
  for (int i = 0; i < nGP_; i++) {
    int matRes = theMaterials_[i]->setParameter(argv, argc, param);
    if (matRes != -1)
      res = matRes;
  }
  if (res != -1 && strcmp(argv[0], "updateMaterialStage") == 0)
    param.addObject(1, this);
  return res;
}

// Ladruno (WP-274): the corot u-p coupling at the current frame, for the current
// mode -- the arithmetic of update() (and of the WP-269 x WP-271 block in
// updateParameter), so switching back and forth with no update between returns
// QrotBlk_ bit for bit. The residual does not read QrotBlk_ (the u-row force is
// globalizeForce(∫Bᵀσ′ − Q·p); the p-row swaps QrotBlkᵀ·u̇ for Qᵀ·Δu_d/Δt), so
// the switch moves only the tangent and the damping block.
// Ladruno (WP-274 x WP-276): the non-consistent mode a runtime `corotTangent 0`
// returns to is the element's own default. For LadrunoUP that is the lever
// (WP-276 option B). An element built `-corotTangent consistent` (method id 4)
// carries no lever flag, through the constructor or recvSelf, so set it here;
// the consistent seam itself never reads it (it returns before the v2 path on a
// loaded frame, and the lever is skipped at zero force). Limit: a UP built
// `-corotTangent v2`, switched to consistent at runtime and then saved, restores
// as id 4 and so returns to the lever, not v2 (quirk WP-274-runtime-switch-and-
// mode-dependent-caches).
void LadrunoUP::ladrunoSetCorotRobustDefault(void)
{
  if (!corotConsistent_)
    return;
  SolidTransformationCorot *c = dynamic_cast<SolidTransformationCorot *>(theGeom_);
  if (c != 0)
    c->setLeverTangent(true);
}

void LadrunoUP::ladrunoRefreshCorotCoupling(void)
{
  if (!corotActive_ || !geomValid_)
    return;   // setDomain / the first update() build it with the current mode
  for (int a = 0; a < nNodes_; a++)
    for (int i = 0; i < 3; i++) {
      int row = a * 3 + i;
      for (int bb = 0; bb < nP_; bb++) {
        double s = 0.0;
        for (int j = 0; j < 3; j++)
          s += Rcur_(i, j) * Qblk_[(a * 3 + j) * nP_ + bb];
        QrotBlk_[row * nP_ + bb] = s;
      }
    }
  if (corotConsistent_)
    upConsistentCoupling(theGeom_, Qblk_, QrotBlk_, nNodes_ * 3, nP_);
}

void LadrunoUP::dirtyStageCaches(void)
{
  stabDirty_ = true;
  k0Dirty_ = true;
  kInitSolidValid_ = false;
}

int LadrunoUP::updateParameter(int parameterID, Information &info)
{
  switch (parameterID) {
    case -1:
      return -1;
    case 27412:   // Ladruno (WP-274)
      opserr << "WARNING LadrunoUP " << this->getTag()
             << ": corotTangent applies to -geom corot only (this element runs -geom "
             << (theGeom_ ? theGeom_->getName() : "?") << "); refused (WP-274)\n";
      return -1;
    case 27411: {   // Ladruno (WP-274): the method id follows the flag (sendSelf persists it)
      const double v = info.theDouble;
      SolidTransformationCorot *c = dynamic_cast<SolidTransformationCorot *>(theGeom_);
      if (c == 0 || (v != 0.0 && v != 1.0)) {
        opserr << "WARNING LadrunoUP " << this->getTag()
               << ": corotTangent / exactTangent wants 1 (consistent) or 0 (v2), got " << v
               << "; refused (WP-274)\n";
        return -1;
      }
      c->setConsistentTangent(v == 1.0);
      corotConsistent_ = (v == 1.0);
      this->ladrunoRefreshCorotCoupling();   // QrotBlk_: G(Q) vs R̄Q, at the current frame
      return 0;
    }
    case 1: {
      // updateMaterialStage flipped the materials' constitutive stage: the
      // initial tangent (→ K₀, initial solid K, auto-α skeleton moduli) is
      // stale. Recomputed lazily at next use.
      this->dirtyStageCaches();
      // SIBLING BROADCAST (P4 4.C bug fix): MaterialStageParameter registers
      // only the FIRST accepting element (its domain scan stops there —
      // MaterialStageParameter.cpp:76), but the stage flip lands in the
      // materials' shared static slot, i.e. EVERY LadrunoUP sharing the
      // matTag changed. Measured un-fixed: on a 2-element stack only the
      // scan-found element refreshed auto-α (f2 stayed 1.0000 vs the correct
      // 1.4051 — tests/test_ladruno_up_element_pdmy.py). Dirty every
      // LadrunoUP in the domain: flags only, lazily recomputed, so
      // over-dirtying elements of other matTags costs one cache rebuild.
      Domain *dom = this->getDomain();
      if (dom != 0) {
        ElementIter &els = dom->getElements();
        Element *el;
        while ((el = els()) != 0)
          if (el != this && el->getClassTag() == ELE_TAG_LadrunoUP)
            static_cast<LadrunoUP *>(el)->dirtyStageCaches();
      }
      return 0;
    }
    case 3:
    case 4:
    case 5: {
      kbar_[parameterID - 3] = info.theDouble;
      // H is geometry×k̄: rebuild it (and only it) from the cached gradients
      if (geomValid_) {
        std::fill(Hblk_.begin(), Hblk_.end(), 0.0);
        for (int gp = 0; gp < nGP_; gp++)
          ladruno_up::addH(&dNpAll_[gp * nP_ * ndm_], nP_, ndm_, kbar_,
                           dv_[gp], Hblk_.data(), nP_);
      }
      k0Dirty_ = true;    // K0_ carries H
      stabDirty_ = true;  // pinned: both caches dirty on perm updates
      if (hypoActive_ && geomValid_)
        this->updateHypo();   // WP-271: H_cur / k_sp are per-evaluation caches
      return 0;
    }
    case ladruno_up_sens::PID_PERM: {      // WP-271: every k̄_i
      if (info.theDouble < 0.0) {
        opserr << "LadrunoUP::updateParameter - element " << this->getTag()
               << ": perm must be >= 0 (got " << info.theDouble << "); unchanged\n";
        return -1;
      }
      for (int i = 0; i < ndm_; i++)
        kbar_[i] = info.theDouble;
      if (geomValid_) {
        std::fill(Hblk_.begin(), Hblk_.end(), 0.0);
        for (int gp = 0; gp < nGP_; gp++)
          ladruno_up::addH(&dNpAll_[gp * nP_ * ndm_], nP_, ndm_, kbar_,
                           dv_[gp], Hblk_.data(), nP_);
      }
      k0Dirty_ = true;
      stabDirty_ = true;
      if (hypoActive_ && geomValid_)
        this->updateHypo();
      return 0;
    }
    case ladruno_up_sens::PID_BIOT_ALPHA:  // WP-271: α, n₀, K_f, K_s — re-derive
    case ladruno_up_sens::PID_PORO:        // 1/Q̄ from the raw inputs (never from
    case ladruno_up_sens::PID_KF:          // the stored value) and rebuild Q/H/S
    case ladruno_up_sens::PID_KS: {
      // the parser's domain (OPS_LadrunoUP): 0 < n <= alpha <= 1, Kf > 0
      double al = biotAlpha_, n = poro_, kf = Kf_;
      if (parameterID == ladruno_up_sens::PID_BIOT_ALPHA) al = info.theDouble;
      else if (parameterID == ladruno_up_sens::PID_PORO)  n = info.theDouble;
      else if (parameterID == ladruno_up_sens::PID_KF)    kf = info.theDouble;
      if (!(al > 0.0 && al <= 1.0 && n > 0.0 && n <= al && kf > 0.0)) {
        opserr << "LadrunoUP::updateParameter - element " << this->getTag()
               << ": the update leaves n = " << n << ", alpha = " << al
               << ", Kf = " << kf << " outside 0 < n <= alpha <= 1, Kf > 0; "
                  "unchanged\n";
        return -1;
      }
      if (parameterID == ladruno_up_sens::PID_BIOT_ALPHA) biotAlpha_ = info.theDouble;
      else if (parameterID == ladruno_up_sens::PID_PORO)  poro_ = info.theDouble;
      else if (parameterID == ladruno_up_sens::PID_KF)    Kf_ = info.theDouble;
      else                                                Ks_ = info.theDouble;
      oneOverQbar_ = (Kf_ > 0.0) ? ladruno_up::oneOverQbar(poro_, Kf_, biotAlpha_, Ks_)
                                 : 0.0;
      if (geomValid_) {
        this->buildStaticBlocks();
        if (corotActive_)          // buildStaticBlocks reseeds R̄Q at R = I
          for (int a = 0; a < nNodes_; a++)
            for (int i = 0; i < 3; i++) {
              int row = a * 3 + i;
              for (int bb = 0; bb < nP_; bb++) {
                double sq = 0.0;
                for (int j = 0; j < 3; j++)
                  sq += Rcur_(i, j) * Qblk_[(a * 3 + j) * nP_ + bb];
                QrotBlk_[row * nP_ + bb] = sq;
              }
            }
        if (corotActive_ && corotConsistent_)   // Ladruno (WP-269 x WP-271): same coupling as update()
          upConsistentCoupling(theGeom_, Qblk_, QrotBlk_, nNodes_ * 3, nP_);
      }
      k0Dirty_ = true;    // K0_ carries Q
      if (hypoActive_ && geomValid_)
        this->updateHypo();   // Q_cur / S_cur / H_cur are per-evaluation caches
      return 0;
    }
    default:
      return -1;
  }
}

// ===========================================================================
//  DDM sensitivities (WP-271) — contract in LadrunoUP.h, kernel in
//  LadrunoUPSensKernel.h, lanes in quirk WP-271-up-ddm-lanes
// ===========================================================================
//
// What the integrators assemble (Newmark::formEleResidual, LadrunoHHT, LoadControl):
//   RHS = −∂F/∂θ|_U  − ∂M/∂θ·ü − ∂C/∂θ·v − M·(…dU_n…) − C·(…dU_n…)
// with F the residual WITHOUT M·ü and C·v. On -geom linear the element's
// residual is exactly F(u, p; θ) + M·ü + C·v with C = getDamp, so:
//   getResistingForceSensitivity = ∂/∂θ [∫Bᵀσ′dv − Q p − body ; H p − f_seep]
//                                  (σ′ through the material's CONDITIONAL
//                                   stress sensitivity: its history included)
//   getDampSensitivity           = ∂/∂θ [C_Ray, 0 ; Qᵀ, S + α_stab H̃]  (C_Ray and
//                                  α_stab through the material's tangent
//                                  sensitivities: zero for element parameters)
//   getMassSensitivity           = ∂M_s/∂θ through the material's ∂ρ/∂θ
// On corot | hypo with Δt > 0 the residual's p-row rate terms are the
// INCREMENTAL form (getResistingForceIncInertia); their θ-derivative at the
// latched state goes into getResistingForceSensitivity and the damp p-rows
// return zero, so −∂C/∂θ·v is not applied to a term the residual never had.
// The rest of that lane's mismatch (the velocity-form −C·(…dU_n…) RHS terms and
// the dominant-term tangent) is the integrator's and is documented, not hidden.

// Per-GP scratch cap of the sensitivity pass: the largest nGP of the shape
// providers (LadrunoUPShapes.h: H8 8, Q4 4, BTET10 4, BT6 3, T3 1), with margin;
// the detJall[16] buffer of setDomain uses the same bound.
static const int UP_MAX_GP = 16;

// Parameter::activate calls this once per id the Parameter holds on this
// element (0 when it deactivates): accumulate a mask, never keep only the last.
int LadrunoUP::activateParameter(int passedParameterID)
{
  if (passedParameterID == 0)
    paramMask_ = 0;
  else
    paramMask_ |= ladruno_up_sens::maskBit(passedParameterID);
  return 0;
}

// One-time notices are once per PROCESS (function-local flags, the fork idiom
// of setDomain's BTET10 winding note): a warning per element floods a mesh.
void LadrunoUP::ddmLaneNotice(void)
{
  static bool laneShown = false;
  if (laneShown)
    return;
  if (!(corotActive_ || hypoActive_ || dynSeepage_))
    return;
  laneShown = true;
  opserr << "WARNING LadrunoUP (tag " << this->getTag() << " and every other "
            "such element; printed once): DDM sensitivity is APPROXIMATE (";
  if (corotActive_ || hypoActive_)
    opserr << (corotActive_
               ? "-geom corot: the incremental p-row's committed-frame history "
                 "is taken in the trial frame (O(rotation per step)); no "
                 "material history sensitivity"
               : "-geom hypo: dominant-term tangent (WP-266); no material "
                 "history sensitivity");
  if (dynSeepage_)
    opserr << ((corotActive_ || hypoActive_) ? "; " : "")
           << "-dynSeepage on: the seepage inertia term is in the residual but "
              "not in getMass";
  opserr << "). The exact lane is -geom linear with -dynSeepage off "
            "(quirk WP-271-up-ddm-lanes)\n";
}

// ∂α_stab/∂θ, α_stab = α₀h²/(K + 4G/3) = α₀h²/(λ + 2G) from GP 0's initial
// tangent (stabAlphaValue). Zero for every element parameter; for a material
// parameter it needs the material's getInitialTangentSensitivity.
double LadrunoUP::stabAlphaSens(int gradIndex, bool &carried)
{
  carried = true;
  if (pOrder_ != 0 || stabMode_ != 1)
    return 0.0;                       // off, manual (a constant) or Taylor–Hood
  double al = this->stabAlphaValue();
  if (al == 0.0)
    return 0.0;                       // disabled by the den <= 0 guard
  const Matrix &dD0 = theMaterials_[0]->getInitialTangentSensitivity(gradIndex);
  if (dD0.noRows() != nStr_ || dD0.noCols() != nStr_) {
    carried = false;
    return 0.0;
  }
  const Matrix &D0 = theMaterials_[0]->getInitialTangent();
  const int g = (ndm_ == 2) ? 2 : 3;
  double den = D0(0, 1) + 2.0 * D0(g, g);
  double dden = dD0(0, 1) + 2.0 * dD0(g, g);
  return (den != 0.0) ? -al * dden / den : 0.0;
}

// ∫ Bᵀ ∂D/∂θ B dv (reference B, as buildSolidK) from the GP materials'
// tangent (or initial-tangent) sensitivity; false if no GP provides one.
bool LadrunoUP::solidKSens(Matrix &dK, int gradIndex, bool initial)
{
  dK.Zero();
  bool any = false;
  for (int gp = 0; gp < nGP_; gp++) {
    const Matrix &dD = initial ? theMaterials_[gp]->getInitialTangentSensitivity(gradIndex)
                               : theMaterials_[gp]->getTangentSensitivity(gradIndex);
    if (dD.noRows() != nStr_ || dD.noCols() != nStr_)
      continue;
    this->formB(gp, Bscratch_);
    dK.addMatrixTripleProduct(1.0, Bscratch_, dD, dv_[gp]);
    any = true;
  }
  return any;
}

// The per-GP seepage drive getResistingForce used (same expressions): fluid
// body (− ü_trial under -dynSeepage), pulled back by Rᵀ under corot.
void LadrunoUP::sensDrive(int gp, double drive[3]) const
{
  const double *fbAct = (applyLoad_ == 1) ? appliedFluidBody_ : fluidBody_;
  double acc[3] = {0.0, 0.0, 0.0};
  if (dynSeepage_)
    this->gpAccel(gp, acc);
  drive[0] = drive[1] = drive[2] = 0.0;
  for (int i = 0; i < ndm_; i++)
    drive[i] = fbAct[i] - acc[i];
  if (corotActive_) {
    double dm[3];
    for (int i = 0; i < 3; i++)
      dm[i] = Rcur_(0, i) * drive[0] + Rcur_(1, i) * drive[1]
            + Rcur_(2, i) * drive[2];
    drive[0] = dm[0];  drive[1] = dm[1];  drive[2] = dm[2];
  }
}

// ∂Q/∂θ, ∂H/∂θ, ∂S/∂θ of the geometry-fixed blocks (-geom linear | corot):
// buildStaticBlocks' kernel calls, in Dual<1> from the raw inputs.
void LadrunoUP::sensLinearBlocks(double *dQ, double *dH, double *dS) const
{
  using namespace ladruno_up_sens;
  Params<D1> q = seedMask(paramMask_, ndm_, biotAlpha_, poro_, Kf_, Ks_, kbar_);
  D1 Q[UP_MAX_NODES * 3 * UP_MAX_NODES], H[UP_MAX_NODES * UP_MAX_NODES],
     S[UP_MAX_NODES * UP_MAX_NODES];
  linearBlocks(nGP_, nNodes_, nP_, ndm_, dNuAll_.data(),
               (formulation_ == 1) ? dNuBar_.data() : (const double *)0,
               NpAll_.data(), dNpAll_.data(), dv_.data(), q, Q, H, S);
  deriv(Q, nU_ * nP_, dQ);
  deriv(H, nP_ * nP_, dH);
  deriv(S, nP_ * nP_, dS);
}

// -geom hypo: the parameter-dependent per-GP pieces at the cached trial
// kinematics (updateHypo). The material's stress enters as a dual whose
// derivative is its conditional stress sensitivity (copied AFTER getStress:
// ElasticIsotropicThreeDimensional::getStressSensitivity overwrites the
// vector getStress returned).
void LadrunoUP::sensHypoBlocks(int gradIndex, double *dfu, double *dQ,
                               double *dH, double *dS, double *dfseep,
                               double *dcpl)
{
  using namespace ladruno_up_sens;
  Params<D1> q = seedMask(paramMask_, ndm_, biotAlpha_, poro_, Kf_, Ks_, kbar_);
  const int nU = nNodes_ * 3;
  D1 fu[UP_MAX_NODES * 3], Q[UP_MAX_NODES * 3 * UP_MAX_NODES],
     H[UP_MAX_NODES * UP_MAX_NODES], S[UP_MAX_NODES * UP_MAX_NODES],
     fs[UP_MAX_NODES], cpl[UP_MAX_NODES];
  for (int k = 0; k < nU; k++) fu[k] = 0.0;
  for (int k = 0; k < nU * nP_; k++) Q[k] = 0.0;
  for (int k = 0; k < nP_ * nP_; k++) { H[k] = 0.0; S[k] = 0.0; }
  for (int k = 0; k < nP_; k++) { fs[k] = 0.0; cpl[k] = 0.0; }

  for (int gp = 0; gp < nGP_; gp++) {
    double sv[6];
    const Vector &sigma = theMaterials_[gp]->getStress();
    for (int c = 0; c < 6; c++) sv[c] = sigma(c);
    const Vector &ds = theMaterials_[gp]->getStressSensitivity(gradIndex, true);
    D1 sMat[6];
    for (int c = 0; c < 6; c++) {
      sMat[c] = D1(sv[c]);
      if (ds.Size() == 6) sMat[c].d[0] = ds(c);
    }
    double drive[3];
    this->sensDrive(gp, drive);
    hypoGP(nNodes_, nP_, &hypoR_[gp * 9], hypoJ_[gp],
           &hypoDNuX_[gp * nNodes_ * 3], &hypoDNpX_[gp * nP_ * 3],
           hypoDvCur_[gp], hypoTrDeps_[gp], &NpAll_[gp * nP_], sMat,
           this->gpPressure(gp), q, kozenyCarman_, rhoF_, drive,
           fu, Q, H, S, fs, cpl);
  }
  deriv(fu, nU, dfu);
  deriv(Q, nU * nP_, dQ);
  deriv(H, nP_ * nP_, dH);
  deriv(S, nP_ * nP_, dS);
  deriv(fs, nP_, dfseep);
  deriv(cpl, nP_, dcpl);
}

// ∂M_s/∂θ: buildSolidMass with ρ → the material's ∂ρ/∂θ (zero unless the
// skeleton material differentiates its density).
void LadrunoUP::buildSolidMassSens(Matrix &Ms, int gradIndex) const
{
  Ms.Zero();
  for (int gp = 0; gp < nGP_; gp++) {
    double drho = theMaterials_[gp]->getRhoSensitivity(gradIndex);
    if (drho == 0.0)
      continue;
    const double *Nu = &NuAll_[gp * nNodes_];
    if (lumpedMass_) {
      for (int a = 0; a < nNodes_; a++) {
        double m = drho * Nu[a] * dv_[gp];
        for (int i = 0; i < ndm_; i++)
          Ms(a * ndm_ + i, a * ndm_ + i) += m;
      }
    } else {
      for (int a = 0; a < nNodes_; a++)
        for (int c = 0; c < nNodes_; c++) {
          double m = drho * Nu[a] * Nu[c] * dv_[gp];
          for (int i = 0; i < ndm_; i++)
            Ms(a * ndm_ + i, c * ndm_ + i) += m;
        }
    }
  }
}

// ∂F/∂θ at the converged trial state (U fixed), F = getResistingForce plus, on
// corot | hypo with the latched incremental p-row, that row's rate terms.
const Vector &LadrunoUP::getResistingForceSensitivity(int gradIndex)
{
  sensF_.Zero();
  if (!geomValid_)
    return sensF_;
  this->ddmLaneNotice();

  const bool elemParam = (paramMask_ != 0);
  const bool inc = incPRowLatched_ && incDtLatched_ > 0.0;
  const double *bAct = (applyLoad_ == 1) ? appliedB_ : b_;

  // a skeleton-material parameter is active iff some GP reports a non-zero
  // stress sensitivity; then the auto α_stab and the stiffness-proportional
  // Rayleigh terms need the material's tangent sensitivities
  bool carried = true;
  const double dal = this->stabAlphaSens(gradIndex, carried);
  if (!elemParam) {
    bool matActive = false;
    for (int gp = 0; gp < nGP_ && !matActive; gp++) {
      const Vector &ds = theMaterials_[gp]->getStressSensitivity(gradIndex, true);
      if (ds.Size() == nStr_ && ds.Norm() > 0.0)
        matActive = true;
    }
    static bool matShown = false;
    if (matActive && !matShown) {
      bool lostStab = !carried;
      bool lostK  = (betaK != 0.0) &&
                    theMaterials_[0]->getTangentSensitivity(gradIndex).noRows() != nStr_;
      bool lostK0 = (betaK0 != 0.0) &&
                    theMaterials_[0]->getInitialTangentSensitivity(gradIndex).noRows() != nStr_;
      bool lostKc = (betaKc != 0.0);
      if (lostStab || lostK || lostK0 || lostKc) {
        matShown = true;
        opserr << "WARNING LadrunoUP (tag " << this->getTag() << "; printed once): "
                  "DDM of a skeleton-material parameter is NOT exact here: the "
                  "material provides no "
               << (lostStab || lostK0 ? "getInitialTangentSensitivity " : "")
               << (lostK ? "getTangentSensitivity " : "")
               << "for the "
               << (lostStab ? "auto stabilization alpha (-stab auto) " : "")
               << ((lostK || lostK0) ? "stiffness-proportional Rayleigh term " : "")
               << (lostKc ? "(betaKc is never carried) " : "")
               << "- use -stab off or a manual value and mass-proportional "
                  "Rayleigh (quirk WP-271-up-ddm-lanes)\n";
      }
    }
  }

  double pTrial[UP_MAX_NODES], dp[UP_MAX_NODES];
  for (int bb = 0; bb < nP_; bb++) {
    Node *nc = theNodes_[carrierNodes_[bb]];
    pTrial[bb] = nc->getTrialDisp()(ndm_);
    dp[bb] = pTrial[bb] - nc->getDisp()(ndm_);
  }

  double dQ[UP_MAX_NODES * 3 * UP_MAX_NODES], dH[UP_MAX_NODES * UP_MAX_NODES],
         dS[UP_MAX_NODES * UP_MAX_NODES], dfs[UP_MAX_NODES];
  for (int k = 0; k < nU_ * nP_; k++) dQ[k] = 0.0;
  for (int k = 0; k < nP_ * nP_; k++) { dH[k] = 0.0; dS[k] = 0.0; }
  for (int k = 0; k < nP_; k++) dfs[k] = 0.0;

  if (hypoActive_) {
    // u-rows: ∫∇ₓNᵀ ∂(R σ̂ Rᵀ − α p m)/∂θ dv_cur — material and α legs together
    double dfu[UP_MAX_NODES * 3], dcpl[UP_MAX_NODES];
    this->sensHypoBlocks(gradIndex, dfu, dQ, dH, dS, dfs, dcpl);
    for (int a = 0; a < nNodes_; a++)
      for (int i = 0; i < ndm_; i++)
        sensF_(uOff_[a] + i) = dfu[a * ndm_ + i];
    // dead body load per reference volume: −N ∂ρ/∂θ b dV
    for (int gp = 0; gp < nGP_; gp++) {
      double drho = theMaterials_[gp]->getRhoSensitivity(gradIndex);
      if (drho == 0.0)
        continue;
      const double *Nu = &NuAll_[gp * nNodes_];
      for (int a = 0; a < nNodes_; a++)
        for (int i = 0; i < ndm_; i++)
          sensF_(uOff_[a] + i) -= Nu[a] * drho * bAct[i] * dv_[gp];
    }
    // p-rows: ∂H_cur/∂θ p − ∂f_seep/∂θ (+ the incremental rate terms)
    for (int bb = 0; bb < nP_; bb++) {
      double s = -dfs[bb];
      for (int cc = 0; cc < nP_; cc++)
        s += dH[bb * nP_ + cc] * pTrial[cc];
      if (inc) {
        double sq = dcpl[bb];
        for (int cc = 0; cc < nP_; cc++)
          sq += (dS[bb * nP_ + cc] + dal * HtUnit_[bb * nP_ + cc]) * dp[cc];
        s += sq / incDtLatched_;
      }
      sensF_(pOff_[carrierNodes_[bb]]) += s;
    }
    this->addIncPRowHistorySens(gradIndex);   // WP-275
    return sensF_;
  }

  // ---- u-rows (linear | corot): ∫Bᵀ ∂σ′/∂θ dv − ∂Q/∂θ p, in the core frame --
  fuScratch_.Zero();
  for (int gp = 0; gp < nGP_; gp++) {
    const Vector &ds = theMaterials_[gp]->getStressSensitivity(gradIndex, true);
    if (ds.Size() != nStr_)
      continue;                     // the NDMaterial base stub (size 1): no DDM
    this->formB(gp, Bscratch_);
    fuScratch_.addMatrixTransposeVector(1.0, Bscratch_, ds, dv_[gp]);
  }
  if (elemParam)
    this->sensLinearBlocks(dQ, dH, dS);
  for (int row = 0; row < nU_; row++) {
    double s = 0.0;
    for (int bb = 0; bb < nP_; bb++)
      s += dQ[row * nP_ + bb] * pTrial[bb];
    fuScratch_(row) -= s;
  }
  // corot: the core-frame total force is globalized as one vector, and
  // globalizeForce is linear in it at the fixed trial frame.
  if (corotActive_)
    theGeom_->globalizeForce(fuScratch_, fuScratch_);
  for (int a = 0; a < nNodes_; a++)
    for (int i = 0; i < ndm_; i++)
      sensF_(uOff_[a] + i) = fuScratch_(a * ndm_ + i);
  // dead body load (global frame, never rotated): −N ∂ρ/∂θ b dv
  for (int gp = 0; gp < nGP_; gp++) {
    double drho = theMaterials_[gp]->getRhoSensitivity(gradIndex);
    if (drho == 0.0)
      continue;
    const double *Nu = &NuAll_[gp * nNodes_];
    for (int a = 0; a < nNodes_; a++)
      for (int i = 0; i < ndm_; i++)
        sensF_(uOff_[a] + i) -= Nu[a] * drho * bAct[i] * dv_[gp];
  }

  if (!elemParam) {
    // H, f_seep, S, Q hold no other parameter; corot's incremental row still
    // carries ∂α_stab/∂θ H̃ Δp / Δt
    if (inc && corotActive_ && dal != 0.0)
      for (int bb = 0; bb < nP_; bb++) {
        double sq = 0.0;
        for (int cc = 0; cc < nP_; cc++)
          sq += dal * HtUnit_[bb * nP_ + cc] * dp[cc];
        sensF_(pOff_[carrierNodes_[bb]]) += sq / incDtLatched_;
      }
    this->addIncPRowHistorySens(gradIndex);   // WP-275
    return sensF_;
  }

  // ---- p-rows: ∂H/∂θ p − ∂f_seep/∂θ (+ corot's incremental rate terms) -----
  {
    using namespace ladruno_up_sens;
    Params<D1> q = seedMask(paramMask_, ndm_, biotAlpha_, poro_, Kf_, Ks_, kbar_);
    double drive[UP_MAX_GP * 3];
    for (int gp = 0; gp < nGP_; gp++)
      this->sensDrive(gp, &drive[gp * 3]);
    D1 fs[UP_MAX_NODES];
    linearSeep(nGP_, nP_, ndm_, dNpAll_.data(), dv_.data(), q, rhoF_, drive, fs);
    deriv(fs, nP_, dfs);
  }
  for (int bb = 0; bb < nP_; bb++) {
    double s = -dfs[bb];
    for (int cc = 0; cc < nP_; cc++)
      s += dH[bb * nP_ + cc] * pTrial[cc];
    if (inc && corotActive_) {      // [∂Qᵀ/∂θ Δu_d + ∂S/∂θ Δp] / Δt
      double sq = 0.0;
      for (int row = 0; row < nU_; row++)
        sq += dQ[row * nP_ + bb] * (uDcur_(row) - uDn_(row));
      for (int cc = 0; cc < nP_; cc++)
        sq += (dS[bb * nP_ + cc] + dal * HtUnit_[bb * nP_ + cc]) * dp[cc];
      s += sq / incDtLatched_;
    }
    sensF_(pOff_[carrierNodes_[bb]]) += s;
  }
  this->addIncPRowHistorySens(gradIndex);   // WP-275
  return sensF_;
}

// WP-275: the latched incremental p-row R_p ∋ [Q_effᵀ·(u − u_n) + (S + αH̃)·
// (p − p_n)]/Δt depends on the COMMITTED state; its share of the conditional
// θ-derivative is −(1/Δt)·[Q_effᵀ·dU_n/dθ + (S + αH̃)·dp_n/dθ]. The nodes
// still hold the PREVIOUS step's sensitivities here (the integrator saves the
// new ones after this RHS). Before WP-275 the integrators supplied a velocity-
// form surrogate −C_p·(a6 dU_n + a7 dV_n + a8 dA_n) through getDamp's p-rows
// (γ/β-scaled, plus a spurious a8 term); under the transient guard those
// rows are zero, so the element owns the term. α-methods: their own
// −(1−α)·K·dU_n history (through addK_Force, K now carrying the rate block)
// combines with this to the exact −α/Δt (#1196 still applies to
// TransformationFE).
void LadrunoUP::addIncPRowHistorySens(int gradIndex)
{
  double dtG = 0.0;                   // the SAME predicate as getDamp: the element
  if (!this->incPRowActive(dtG))      // owns the history exactly when C's p-rows are 0
    return;
  double du[UP_MAX_NODES * 3], dpn[UP_MAX_NODES];
  for (int a = 0; a < nNodes_; a++)
    for (int i = 0; i < 3; i++)
      du[a * 3 + i] = theNodes_[a]->getDispSensitivity(i + 1, gradIndex);
  for (int cc = 0; cc < nP_; cc++)
    dpn[cc] = theNodes_[carrierNodes_[cc]]->getDispSensitivity(ndm_ + 1, gradIndex);
  const double *Suse = hypoActive_ ? ScurBlk_.data() : Sblk_.data();
  const double al = this->stabAlphaValue();
  for (int bb = 0; bb < nP_; bb++) {
    double s = 0.0;
    for (int row = 0; row < nU_; row++)
      s += QrotBlk_[row * nP_ + bb] * du[row];
    for (int cc = 0; cc < nP_; cc++)
      s += (Suse[bb * nP_ + cc] + al * HtUnit_[bb * nP_ + cc]) * dpn[cc];
    sensF_(pOff_[carrierNodes_[bb]]) -= s / incDtLatched_;
  }
}

// ∂(getDamp)/∂θ = [∂C_Ray/∂θ , 0 ; ∂Qᵀ/∂θ , ∂S/∂θ + ∂α_stab/∂θ H̃].
//  C_Ray = αM M_s + βK K_s + βK0 K_s0 + βKc K_sc (buildCRaySolid): its
//  derivative through the material's ∂ρ/∂θ, getTangentSensitivity (βK) and
//  getInitialTangentSensitivity (βK0); βKc's committed tangent has no
//  sensitivity in the material API and is not carried (warned). Rotated as one
//  block under corot, like getDamp. Zero for every element parameter.
//  The p-rows are zero while the latched residual used the incremental p-row
//  (corot | hypo, Δt > 0): that row's θ-derivative is in
//  getResistingForceSensitivity.
const Matrix &LadrunoUP::getDampSensitivity(int gradIndex)
{
  sensC_.Zero();
  if (!geomValid_)
    return sensC_;

  CRayScratch_.Zero();
  bool anyC = false;
  if (alphaM != 0.0) {
    this->buildSolidMassSens(MsolScratch_, gradIndex);
    CRayScratch_.addMatrix(1.0, MsolScratch_, alphaM);
    anyC = true;
  }
  if (betaK != 0.0 && this->solidKSens(KsolScratch_, gradIndex, false)) {
    CRayScratch_.addMatrix(1.0, KsolScratch_, betaK);
    anyC = true;
  }
  if (betaK0 != 0.0 && this->solidKSens(KsolScratch_, gradIndex, true)) {
    CRayScratch_.addMatrix(1.0, KsolScratch_, betaK0);
    anyC = true;
  }
  if (anyC) {
    if (corotActive_)
      theGeom_->globalizeStiff(CRayScratch_, zeroFu_, CRayScratch_);
    for (int a = 0; a < nNodes_; a++)
      for (int i = 0; i < ndm_; i++)
        for (int c = 0; c < nNodes_; c++)
          for (int j = 0; j < ndm_; j++)
            sensC_(uOff_[a] + i, uOff_[c] + j) = CRayScratch_(a * ndm_ + i, c * ndm_ + j);
  }

  // the latched incremental p-row (corot | hypo, Δt > 0): getDamp's p-rows are
  // zero (the WP-275 guard, same predicate); their θ-derivative rides
  // getTangentStiffSensitivity
  double dtG = 0.0;
  if (this->incPRowActive(dtG))
    return sensC_;

  this->addPRowRateSens(sensC_, gradIndex, 1.0);
  return sensC_;
}

// scale·[∂Q_effᵀ/∂θ , ∂S/∂θ + ∂α_stab/∂θ H̃] added onto M's p-rows (M's p-u
// entries are zero on entry in every caller, so += is value-equal to the former
// =, up to the sign of a −0.0). Under corot it rotates ∂Q by R̄ (getDamp's v2
// partner); under -corotTangent consistent the partner is G(Q) (WP-271 legacy;
// the integrators never call the K sensitivities, only getDampSensitivity)
void LadrunoUP::addPRowRateSens(Matrix &M, int gradIndex, double scale)
{
  bool carried = true;
  const double dal = this->stabAlphaSens(gradIndex, carried);
  if (dal != 0.0)
    for (int bb = 0; bb < nP_; bb++)
      for (int cc = 0; cc < nP_; cc++)
        M(pOff_[carrierNodes_[bb]], pOff_[carrierNodes_[cc]]) +=
            dal * HtUnit_[bb * nP_ + cc] * scale;
  if (paramMask_ == 0)
    return;

  double dQ[UP_MAX_NODES * 3 * UP_MAX_NODES], dH[UP_MAX_NODES * UP_MAX_NODES],
         dS[UP_MAX_NODES * UP_MAX_NODES];
  if (hypoActive_) {
    double dfu[UP_MAX_NODES * 3], dfs[UP_MAX_NODES], dcpl[UP_MAX_NODES];
    this->sensHypoBlocks(gradIndex, dfu, dQ, dH, dS, dfs, dcpl);
  } else {
    this->sensLinearBlocks(dQ, dH, dS);
    if (corotActive_) {             // getDamp's p-u block is (R̄Q)ᵀ
      double dQr[UP_MAX_NODES * 3 * UP_MAX_NODES];
      for (int a = 0; a < nNodes_; a++)
        for (int i = 0; i < 3; i++)
          for (int bb = 0; bb < nP_; bb++) {
            double sq = 0.0;
            for (int j = 0; j < 3; j++)
              sq += Rcur_(i, j) * dQ[(a * 3 + j) * nP_ + bb];
            dQr[(a * 3 + i) * nP_ + bb] = sq;
          }
      for (int k = 0; k < nU_ * nP_; k++) dQ[k] = dQr[k];
    }
  }
  for (int a = 0; a < nNodes_; a++)
    for (int i = 0; i < ndm_; i++) {
      int row = a * ndm_ + i;
      for (int bb = 0; bb < nP_; bb++)
        M(pOff_[carrierNodes_[bb]], uOff_[a] + i) += dQ[row * nP_ + bb] * scale;
    }
  for (int bb = 0; bb < nP_; bb++)
    for (int cc = 0; cc < nP_; cc++)
      M(pOff_[carrierNodes_[bb]], pOff_[carrierNodes_[cc]]) += dS[bb * nP_ + cc] * scale;
}

const Matrix &LadrunoUP::getMassSensitivity(int gradIndex)
{
  sensM_.Zero();
  if (!geomValid_)
    return sensM_;
  this->buildSolidMassSens(MsolScratch_, gradIndex);
  for (int a = 0; a < nNodes_; a++)
    for (int i = 0; i < ndm_; i++)
      for (int c = 0; c < nNodes_; c++)
        for (int j = 0; j < ndm_; j++)
          sensM_(uOff_[a] + i, uOff_[c] + j) = MsolScratch_(a * ndm_ + i, c * ndm_ + j);
  return sensM_;
}

// ∂(getTangentStiff)/∂θ: the coupling blocks of the lane (−∂Q/∂θ, ∂H/∂θ) for
// an element parameter; on -geom linear also ∫Bᵀ ∂D/∂θ B dv from the
// material's getTangentSensitivity when it provides one (nStr × nStr).
const Matrix &LadrunoUP::getTangentStiffSensitivity(int gradIndex)
{
  sensK_.Zero();
  if (!geomValid_)
    return sensK_;
  if (!corotActive_ && !hypoActive_) {
    if (this->solidKSens(KsolScratch_, gradIndex, false))
      for (int a = 0; a < nNodes_; a++)
        for (int i = 0; i < ndm_; i++)
          for (int c = 0; c < nNodes_; c++)
            for (int j = 0; j < ndm_; j++)
              sensK_(uOff_[a] + i, uOff_[c] + j) = KsolScratch_(a * ndm_ + i, c * ndm_ + j);
  }
  // WP-275 transient guard: getTangentStiff carries (1/Δt)·[Q_effᵀ, S + αH̃]
  // on the p-rows, so its θ-derivative does too (the p-row part getDamp-
  // Sensitivity drops under the latch)
  double dtInc = 0.0;
  const bool guard = this->incPRowActive(dtInc);
  if (!(paramMask_ != 0)) {
    if (guard)
      this->addPRowRateSens(sensK_, gradIndex, 1.0 / dtInc);
    return sensK_;
  }

  double dQ[UP_MAX_NODES * 3 * UP_MAX_NODES], dH[UP_MAX_NODES * UP_MAX_NODES],
         dS[UP_MAX_NODES * UP_MAX_NODES];
  if (hypoActive_) {
    double dfu[UP_MAX_NODES * 3], dfs[UP_MAX_NODES], dcpl[UP_MAX_NODES];
    this->sensHypoBlocks(gradIndex, dfu, dQ, dH, dS, dfs, dcpl);
  } else {
    this->sensLinearBlocks(dQ, dH, dS);
    if (corotActive_) {             // getTangentStiff's u-p block is −R̄Q
      double dQr[UP_MAX_NODES * 3 * UP_MAX_NODES];
      for (int a = 0; a < nNodes_; a++)
        for (int i = 0; i < 3; i++)
          for (int bb = 0; bb < nP_; bb++) {
            double s = 0.0;
            for (int j = 0; j < 3; j++)
              s += Rcur_(i, j) * dQ[(a * 3 + j) * nP_ + bb];
            dQr[(a * 3 + i) * nP_ + bb] = s;
          }
      for (int k = 0; k < nU_ * nP_; k++) dQ[k] = dQr[k];
    }
  }
  for (int a = 0; a < nNodes_; a++)
    for (int i = 0; i < ndm_; i++) {
      int row = a * ndm_ + i;
      for (int bb = 0; bb < nP_; bb++)
        sensK_(uOff_[a] + i, pOff_[carrierNodes_[bb]]) = -dQ[row * nP_ + bb];
    }
  for (int bb = 0; bb < nP_; bb++)
    for (int cc = 0; cc < nP_; cc++)
      sensK_(pOff_[carrierNodes_[bb]], pOff_[carrierNodes_[cc]]) = dH[bb * nP_ + cc];
  if (guard)
    this->addPRowRateSens(sensK_, gradIndex, 1.0 / dtInc);
  return sensK_;
}

// ∂(getInitialStiff)/∂θ: the reference-configuration operator [K₀, −Q; 0, H]
// on every lane (getInitialStiff never touches the live frame).
const Matrix &LadrunoUP::getInitialStiffSensitivity(int gradIndex)
{
  sensK_.Zero();
  if (!geomValid_)
    return sensK_;
  if (this->solidKSens(KsolScratch_, gradIndex, true))
    for (int a = 0; a < nNodes_; a++)
      for (int i = 0; i < ndm_; i++)
        for (int c = 0; c < nNodes_; c++)
          for (int j = 0; j < ndm_; j++)
            sensK_(uOff_[a] + i, uOff_[c] + j) = KsolScratch_(a * ndm_ + i, c * ndm_ + j);
  double dtInc = 0.0;                 // WP-275: getInitialStiff carries the
  const bool guard = this->incPRowActive(dtInc);   // guard's rate block too
  if (!(paramMask_ != 0)) {
    if (guard)
      this->addPRowRateSens(sensK_, gradIndex, 1.0 / dtInc);
    return sensK_;
  }
  double dQ[UP_MAX_NODES * 3 * UP_MAX_NODES], dH[UP_MAX_NODES * UP_MAX_NODES],
         dS[UP_MAX_NODES * UP_MAX_NODES];
  this->sensLinearBlocks(dQ, dH, dS);
  for (int a = 0; a < nNodes_; a++)
    for (int i = 0; i < ndm_; i++) {
      int row = a * ndm_ + i;
      for (int bb = 0; bb < nP_; bb++)
        sensK_(uOff_[a] + i, pOff_[carrierNodes_[bb]]) = -dQ[row * nP_ + bb];
    }
  for (int bb = 0; bb < nP_; bb++)
    for (int cc = 0; cc < nP_; cc++)
      sensK_(pOff_[carrierNodes_[bb]], pOff_[carrierNodes_[cc]]) = dH[bb * nP_ + cc];
  if (guard)
    this->addPRowRateSens(sensK_, gradIndex, 1.0 / dtInc);
  return sensK_;
}

// Material history sensitivities: dε/dθ = B·dU/dθ (the nodal displacement
// sensitivities the integrator just saved) into each GP material. -geom linear
// only: corot's u_d and hypo's accumulated feed strain depend on the frame
// derivative, which this pass does not carry (LadrunoUP.h).
int LadrunoUP::commitSensitivity(int gradIndex, int numGrads)
{
  if (!geomValid_ || corotActive_ || hypoActive_)
    return 0;
  for (int a = 0; a < nNodes_; a++)
    for (int i = 0; i < ndm_; i++)
      uSolScratch_(a * ndm_ + i) = theNodes_[a]->getDispSensitivity(i + 1, gradIndex);
  int ret = 0;
  for (int gp = 0; gp < nGP_; gp++) {
    this->formB(gp, Bscratch_);
    epsScratch_.addMatrixVector(0.0, Bscratch_, uSolScratch_, 1.0);
    ret += theMaterials_[gp]->commitSensitivity(epsScratch_, gradIndex, numGrads);
  }
  return ret;
}

// ===========================================================================
//  responses — pinned IDs 1–4 (WP1.A; anything else → null response)
// ===========================================================================

Response *LadrunoUP::setResponse(const char **argv, int argc, OPS_Stream &output)
{
  Response *theResponse = 0;
  if (argc < 1) return 0;

  // -- LadrunoRecorder geometry self-description (contract Part A) ----------
  // Ladruno (WP-227): ONE class tag carries five topologies (T3/Q4/H8/BT6/
  // BTET10), each with its own GP set and order -- UP's H8 runs bottom-layer
  // CCW then top (NOT Brick's i,j,k zeta-fastest) -- so the recorder has no
  // class-tag arm for it. It probes these three per bucket: basisInfo gives
  // the topology + family (geometry derived from it), integrationPoints /
  // integrationWeights give the provider's gpCoord / gpWeight verbatim, in
  // the gp order every response below uses. Conventions are the donors':
  // T3 = Tri31 (N0=xi), Q4 = FourNodeQuad CCW, H8 = shp3d, BT6 = BezierTri6
  // (node0 <-> xi3), BTET10 = BezierTet10. Answered BEFORE ElementOutput.
  if (strcmp(argv[0], "basisInfo") == 0) {
    const char *topo = 0, *family = "lagrange", *domain = "[-1,1]";
    int order = 1;
    switch (shapeKind_) {
      case SHAPE_T3:     topo = "tri";  domain = "bary"; break;
      case SHAPE_Q4:     topo = "quad"; break;
      case SHAPE_H8:     topo = "hex";  break;
      case SHAPE_BT6:    topo = "tri";  domain = "bary"; family = "bernstein"; order = 2; break;
      case SHAPE_BTET10: topo = "tet";  domain = "bary"; family = "bernstein"; order = 2; break;
      default: return 0;   // SHAPE_NONE: no self-description (TOPOLOGY custom)
    }
    output.tag("ElementBasis");
    output.attr("topology",    topo);
    output.attr("family",      family);
    output.attr("paramDomain", domain);
    output.attr("rational",    0);
    output.attr("numCtrl",     nNodes_);
    output.attr("numGP",       this->shapeNGP());
    output.attr("orderU",      order);
    output.endTag();                          // ElementBasis
    return new ElementResponse(this, 101, ID(1));   // non-null sentinel
  }
  if (strcmp(argv[0], "integrationPoints") == 0) {
    if (shapeKind_ == SHAPE_NONE) return 0;
    return new ElementResponse(this, 102, Matrix(this->shapeNGP(), ndm_));
  }
  if (strcmp(argv[0], "integrationWeights") == 0) {
    if (shapeKind_ == SHAPE_NONE) return 0;
    return new ElementResponse(this, 103, Vector(this->shapeNGP()));
  }
  // Ladruno (WP-274): the element's corot tangent (1 consistent, 0 v2.0, -1 not corot)
  if (strcmp(argv[0], "tangentMode") == 0)
    return new ElementResponse(this, 27411, Vector(1));

  output.tag("ElementOutput");
  output.attr("eleType", "LadrunoUP");
  output.attr("eleTag", this->getTag());

  if (LadrunoResp::is(argv[0], "stress")) {
    // 1 — EFFECTIVE stress σ′ per GP (the material's vector, nStr comps each)
    this->tagGaussPoints(output, GP_TAGS_STRESS);
    theResponse = new ElementResponse(this, 1, Vector(nGP_ * nStr_));
  } else if (LadrunoResp::is(argv[0], "stressTotal")) {
    // 2 — TOTAL stress σ = σ′ − α·m·p per GP (normal components carry the
    //     pore-pressure correction; ADR §3.1 sign convention)
    this->tagGaussPoints(output, GP_TAGS_STRESS);
    theResponse = new ElementResponse(this, 2, Vector(nGP_ * nStr_));
  } else if (strcmp(argv[0], "porePressure") == 0) {
    // 3 — per-GP pore pressure Np·p_nodal (upstream ships NOTHING like this —
    //     the §3.5 "zero element-level pore-pressure responses" fix)
    this->tagGaussPoints(output, GP_TAGS_PRESSURE);
    theResponse = new ElementResponse(this, 3, Vector(nGP_));
  } else if (LadrunoResp::is(argv[0], "flux")) {
    // 4 — per-GP Darcy flux −k̄·(∇p − ρ_f·drive), ndm comps each
    this->tagGaussPoints(output, GP_TAGS_FLUX);
    theResponse = new ElementResponse(this, 4, Vector(nGP_ * ndm_));
  } else if (LadrunoResp::is(argv[0], "material")) {
    // family idiom: material $gpNum <...> forwarding
    if (argc > 1) {
      int pointNum = atoi(argv[1]);
      if (pointNum > 0 && pointNum <= nGP_)
        theResponse = theMaterials_[pointNum - 1]->setResponse(&argv[2], argc - 2, output);
    }
  // Ladruno — the rest of the family contract (force / strain / stiff /
  // stiffInitial / charLength), which this element was missing entirely.
  } else if (LadrunoResp::is(argv[0], "strain")) {
    // 5 — EFFECTIVE strain ε per GP, same layout as response 1
    this->tagGaussPoints(output, GP_TAGS_STRAIN);
    theResponse = new ElementResponse(this, 5, Vector(nGP_ * nStr_));
  } else if (LadrunoResp::is(argv[0], "force")) {
    theResponse = new ElementResponse(this, 6, Vector(this->getNumDOF()));
  } else if (LadrunoResp::is(argv[0], "charLength")) {
    output.tag("ResponseType", "lch");
    theResponse = new ElementResponse(this, 7, Vector(1));
  } else if (LadrunoResp::is(argv[0], "stiff")) {
    theResponse = new ElementResponse(this, 8,
                                      Matrix(this->getNumDOF(), this->getNumDOF()));
  } else if (LadrunoResp::is(argv[0], "stiffInitial")) {
    theResponse = new ElementResponse(this, 9,
                                      Matrix(this->getNumDOF(), this->getNumDOF()));
  // Ladruno — dampingForce/dynamicForce are answered HERE, not by the base
  // chain below: Element::getRayleighDampingForces would compose
  // betaK*getTangentStiff() and inject the -Q / H coupling blocks into what it
  // calls "Rayleigh damping". Rayleigh is SOLID-ONLY on this element (class
  // header) and this element's own shadowing getRayleighDampingForces is the
  // one that honours that. inertialForce/globalForce ARE left to the base:
  // getResistingForceIncInertia is virtual, so the base already gets ours.
  } else if (LadrunoResp::is(argv[0], "dampingForce")) {
    theResponse = new ElementResponse(this, 10, Vector(this->getNumDOF()));
  } else if (LadrunoResp::is(argv[0], "dynamicForce")) {
    theResponse = new ElementResponse(this, 11, Vector(this->getNumDOF()));
  } else if (strcmp(argv[0], "hypoState") == 0) {
    // 12 — ADR 79 P2 (hypo only): per-GP [J, n(J), kcScale] — the kinematic
    // state the porosity/permeability gates observe. All-[1, n0, 1] under
    // linear/corot (caches idle at their constructed values).
    theResponse = new ElementResponse(this, 12, Vector(nGP_ * 3));
  }
  // IDs 1–12 (pin: chosen clear of the plane-family's 21/stressZZ space).

  output.endTag();

  // Ladruno — base vocabulary (globalForce, dampingForce, dynamicForce,
  // inertialForce); Element::setResponse opens its own ElementOutput tag, so
  // this MUST come after endTag().
  if (theResponse == 0)
    return this->Element::setResponse(argv, argc, output);
  return theResponse;
}

// Ladruno (WP-227): one GaussPoint block per GP (number = gp+1, the provider's
// gp order) so the Ladruno/MPCO recorders bucket each per-GP vector by Gauss
// point (GAUSS_ID 0..nGP-1, paired with the integrationPoints probe) instead
// of one flat C1..Cn element row. Values and their order are unchanged.
void LadrunoUP::tagGaussPoints(OPS_Stream &output, int kind) const
{
  static const char *s2[3] = {"sigma11", "sigma22", "sigma12"};
  static const char *s3[6] = {"sigma11", "sigma22", "sigma33", "sigma12", "sigma23", "sigma13"};
  static const char *e2[3] = {"eps11", "eps22", "eps12"};
  static const char *e3[6] = {"eps11", "eps22", "eps33", "eps12", "eps23", "eps13"};
  static const char *q3[3] = {"q1", "q2", "q3"};
  static const char *p1[1] = {"p"};
  const char **names = 0;
  int n = 0;
  switch (kind) {
    case GP_TAGS_STRESS:   names = (ndm_ == 2) ? s2 : s3; n = nStr_; break;
    case GP_TAGS_STRAIN:   names = (ndm_ == 2) ? e2 : e3; n = nStr_; break;
    case GP_TAGS_PRESSURE: names = p1; n = 1; break;
    case GP_TAGS_FLUX:     names = q3; n = ndm_; break;
    default: return;
  }
  const bool mat = (kind == GP_TAGS_STRESS || kind == GP_TAGS_STRAIN);
  for (int gp = 0; gp < nGP_; gp++) {
    const bool hasMat = mat && theMaterials_ != 0 && theMaterials_[gp] != 0;
    output.tag("GaussPoint");
    output.attr("number", gp + 1);
    if (hasMat) {
      output.tag("NdMaterialOutput");
      output.attr("classType", theMaterials_[gp]->getClassTag());
      output.attr("tag", theMaterials_[gp]->getTag());
    }
    for (int k = 0; k < n; k++)
      output.tag("ResponseType", names[k]);
    if (hasMat)
      output.endTag();   // NdMaterialOutput
    output.endTag();     // GaussPoint
  }
}

int LadrunoUP::getResponse(int responseID, Information &eleInfo)
{
  // Ladruno (WP-227): recorder geometry probes -- need only shapeKind_, so they
  // answer before the geometry guard (a zero Matrix would read as GP_PARAM).
  if (responseID == 101)
    return 0;   // basisInfo sentinel -- metadata went out through the stream
  if (responseID == 27411) {   // Ladruno (WP-274): tangentMode
    Vector m(1);
    m(0) = !corotActive_ ? -1.0 : (corotConsistent_ ? 1.0 : 0.0);
    return eleInfo.setVector(m);
  }
  if (responseID == 102 || responseID == 103) {
    const double *xi = 0, *w = 0;
    switch (shapeKind_) {
      case SHAPE_T3:     xi = ladruno_up::shapes::T3::gpCoord;     w = ladruno_up::shapes::T3::gpWeight;     break;
      case SHAPE_Q4:     xi = ladruno_up::shapes::Q4::gpCoord;     w = ladruno_up::shapes::Q4::gpWeight;     break;
      case SHAPE_H8:     xi = ladruno_up::shapes::H8::gpCoord;     w = ladruno_up::shapes::H8::gpWeight;     break;
      case SHAPE_BT6:    xi = ladruno_up::shapes::BT6::gpCoord;    w = ladruno_up::shapes::BT6::gpWeight;    break;
      case SHAPE_BTET10: xi = ladruno_up::shapes::BTET10::gpCoord; w = ladruno_up::shapes::BTET10::gpWeight; break;
      default: return -1;
    }
    const int ngp = this->shapeNGP();
    if (responseID == 102) {
      Matrix pts(ngp, ndm_);
      for (int g = 0; g < ngp; g++)
        for (int j = 0; j < ndm_; j++)
          pts(g, j) = xi[g * ndm_ + j];
      return eleInfo.setMatrix(pts);
    }
    Vector wv(ngp);
    for (int g = 0; g < ngp; g++)
      wv(g) = w[g];
    return eleInfo.setVector(wv);
  }

  if (!geomValid_)
    return -1;

  if (responseID == 1 || responseID == 2) {
    Vector v(nGP_ * nStr_);
    int nNormal = (ndm_ == 2) ? 2 : 3;   // in-vector normal comps (plane-strain
                                         // σzz is not in the 3-vector)
    for (int gp = 0; gp < nGP_; gp++) {
      const Vector &s = theMaterials_[gp]->getStress();
      for (int k = 0; k < nStr_; k++)
        v(gp * nStr_ + k) = s(k);
      if (responseID == 2) {
        // total = effective − α·p on the normal components (σ = σ′ − α·m·p,
        // tension-positive σ / compression-positive p — ADR §3.1)
        double p = this->gpPressure(gp);
        for (int k = 0; k < nNormal; k++)
          v(gp * nStr_ + k) -= biotAlpha_ * p;
      }
    }
    return eleInfo.setVector(v);
  }

  if (responseID == 3) {
    Vector v(nGP_);
    for (int gp = 0; gp < nGP_; gp++)
      v(gp) = this->gpPressure(gp);
    return eleInfo.setVector(v);
  }

  if (responseID == 4) {
    // Darcy flux q = −k̄·(∇p − ρ_f·drive), drive = (b_f − ü) with -dynSeepage on
    // (b_f only when off) — consistent with the f_seep residual treatment.
    // corot (ADR 78 §3.4): computed in the MATERIAL frame (∇p and k̄ live
    // there; the global drive is pulled back by Rᵀ), then pushed forward by R
    // so the recorder stays global-frame. Linear: R = I, bit-identical.
    Vector v(nGP_ * ndm_);
    const double *fbAct = (applyLoad_ == 1) ? appliedFluidBody_ : fluidBody_;
    double acc[3];
    for (int gp = 0; gp < nGP_; gp++) {
      if (dynSeepage_)
        this->gpAccel(gp, acc);
      else
        acc[0] = acc[1] = acc[2] = 0.0;
      double drive[3] = {0.0, 0.0, 0.0};
      for (int i = 0; i < ndm_; i++)
        drive[i] = fbAct[i] - acc[i];
      if (corotActive_) {
        double dm[3];
        for (int i = 0; i < 3; i++)
          dm[i] = Rcur_(0, i) * drive[0] + Rcur_(1, i) * drive[1]
                + Rcur_(2, i) * drive[2];
        drive[0] = dm[0];  drive[1] = dm[1];  drive[2] = dm[2];
      }
      const double *dNp = &dNpAll_[gp * nP_ * ndm_];
      double qmat[3] = {0.0, 0.0, 0.0};
      for (int i = 0; i < ndm_; i++) {
        double gradP = 0.0;
        for (int bb = 0; bb < nP_; bb++)
          gradP += dNp[bb * ndm_ + i] *
                   theNodes_[carrierNodes_[bb]]->getTrialDisp()(ndm_);
        qmat[i] = -kbar_[i] * (gradP - rhoF_ * drive[i]);
      }
      if (corotActive_) {
        for (int i = 0; i < 3; i++)
          v(gp * ndm_ + i) = Rcur_(i, 0) * qmat[0] + Rcur_(i, 1) * qmat[1]
                           + Rcur_(i, 2) * qmat[2];
      } else {
        for (int i = 0; i < ndm_; i++)
          v(gp * ndm_ + i) = qmat[i];
      }
    }
    return eleInfo.setVector(v);
  }

  if (responseID == 5) {
    Vector v(nGP_ * nStr_);
    for (int gp = 0; gp < nGP_; gp++) {
      const Vector &e = theMaterials_[gp]->getStrain();
      for (int k = 0; k < nStr_; k++)
        v(gp * nStr_ + k) = e(k);
    }
    return eleInfo.setVector(v);
  }

  if (responseID == 6)
    return eleInfo.setVector(this->getResistingForce());

  if (responseID == 7) {
    static Vector lch(1);
    lch(0) = this->getCharacteristicLength();
    return eleInfo.setVector(lch);
  }

  if (responseID == 8)
    return eleInfo.setMatrix(this->getTangentStiff());

  if (responseID == 9)
    return eleInfo.setMatrix(this->getInitialStiff());

  if (responseID == 10)
    return eleInfo.setVector(this->getRayleighDampingForces());

  if (responseID == 11) {
    // dynamic = inertia-inclusive resisting − (solid-only) damping − static
    Vector v(this->getResistingForceIncInertia());
    v -= this->getRayleighDampingForces();
    v -= this->getResistingForce();
    return eleInfo.setVector(v);
  }

  if (responseID == 12) {
    // ADR 79 P2 — hypo kinematic state: per-GP [J, n(J), kcScale].
    Vector hs(nGP_ * 3);
    for (int gp = 0; gp < nGP_; gp++) {
      double J = hypoJ_[gp];
      double n = hypoActive_ ? this->hypoPorosity(gp) : poro_;
      double kc = 1.0;
      if (hypoActive_ && kozenyCarman_)
        kc = ladruno_up_hypo::kozenyCarmanScale(n, poro_);   // WP-266: one copy
      hs(gp * 3 + 0) = J;
      hs(gp * 3 + 1) = n;
      hs(gp * 3 + 2) = kc;
    }
    return eleInfo.setVector(hs);
  }

  return this->Element::getResponse(responseID, eleInfo);
}

// ===========================================================================
//  print / IO
// ===========================================================================

void LadrunoUP::Print(OPS_Stream &s, int flag)
{
  static const char *shapeNames[] = {"none", "T3", "Q4", "H8", "BT6", "BTET10"};

  if (flag == OPS_PRINT_CURRENTSTATE) {
    s << "\nLadrunoUP, element id:  " << this->getTag() << "\n";
    s << "\tConnected external nodes:  " << connectedExternalNodes_;
    s << "\tshape: " << shapeNames[shapeKind_]
      << "  formulation: " << (formulation_ == 1 ? "bbar" : "std")
      << "  geom: " << (theGeom_ ? theGeom_->getName() : "linear")
      << "  pOrder: " << (pOrder_ == 1 ? "linear(TH)" : "equal")
      << "  nP(carriers): " << nP_ << " / " << nNodes_ << " nodes"
      << "  nDof: " << nDof_ << "\n";
    if (ndm_ == 2)
      s << "\tthickness: " << thickness_ << "\n";
    s << "\tKf: " << Kf_ << "  poro: " << poro_ << "  rhoF: " << rhoF_
      << "  biotAlpha: " << biotAlpha_ << "  Ks(grain): " << Ks_ << "\n";
    s << "\tperm (k_hydraulic/gammaW):";
    for (int i = 0; i < ndm_; i++)
      s << " " << kbar_[i];
    s << "\n\tbody:";
    for (int i = 0; i < ndm_; i++)
      s << " " << b_[i];
    s << "  fluidBody:";
    for (int i = 0; i < ndm_; i++)
      s << " " << fluidBody_[i];
    s << "\n\tstab: " << (stabMode_ == 0 ? "off" : (stabMode_ == 1 ? "auto" : "manual"))
      << " (value " << stabValue_ << ")  lumped: " << (lumpedMass_ ? 1 : 0)
      << "  dynSeepage: " << (dynSeepage_ ? "on" : "off") << "\n";
    if (theMaterials_ != 0 && theMaterials_[0] != 0)
      theMaterials_[0]->Print(s, flag);
  }

  if (flag == OPS_PRINT_PRINTMODEL_JSON) {
    s << "\t\t\t{";
    s << "\"name\": " << this->getTag() << ", ";
    s << "\"type\": \"LadrunoUP\", ";
    s << "\"nodes\": [";
    for (int n = 0; n < nNodes_; n++) {
      s << connectedExternalNodes_(n);
      if (n < nNodes_ - 1)
        s << ", ";
    }
    s << "], ";
    if (ndm_ == 2)
      s << "\"thickness\": " << thickness_ << ", ";
    s << "\"material\": \""
      << ((theMaterials_ != 0 && theMaterials_[0] != 0) ? theMaterials_[0]->getTag() : 0)
      << "\"}";
  }
}

// ---------------------------------------------------------------------------
// Serialization (WP1.D). Ships EVERY ctor argument + the analysis-relevant
// scalar state, the topology, and the per-GP materials (class/db tag + their
// own sendSelf → committed constitutive state). Exercised by `database File`
// save/restore (Domain::sendSelf/recvSelf drive Element::send/recvSelf through
// FileDatastore-as-Channel) and by any element-migrating parallel channel.
//
// What is NOT serialized, and why (each a deliberate, documented choice — the
// opposite of the §3.5 upstream holes where massType/stab-α just went missing):
//   * geometry + kernel blocks (xy_, Nu/dNu caches, Q/H/S/H̃, dv_, dNuBar_,
//     charLen_, elemH_) — pure functions of the node coordinates; setDomain
//     rebuilds them on the receiver (recvSelf leaves geomValid_ = false).
//   * solid-K Rayleigh caches (K0_, KinitSolid_, KcSolid_) — pure functions of
//     geometry + material tangent, both restored; rebuilt LAZILY after
//     setDomain (buildCRaySolid / commitState). The Rayleigh FACTORS
//     (alphaM/betaK/betaK0/betaKc) ARE shipped so the rebuild is triggered
//     correctly; between restore and the first commit, betaKc uses the
//     "committed == current trial" fallback already coded in buildCRaySolid.
//   * transient load state (applyLoad_, appliedB_/appliedFluidBody_, Qload_) —
//     regenerated every step by zeroLoad + addLoad + addInertiaLoadToUnbalance
//     (family precedent: LadrunoQuad ships none of it). Reset to the null-ctor
//     baseline on the receiver.
// oneOverQbar_ is shipped (not recomputed) for exact identity across the wire.
// The geometry-method id (ADR 78) is shipped as data(29); the corot wrapper is
// STATELESS (R is a pure function of current nodal positions), so the id alone
// reconstructs it — same contract as LadrunoBrick.
static const int UP_NDATA = 31;   // scalar payload width (see layout below)
                                  // ADR 79 P2 widened 30 -> 31: data(30) = kozenyCarman flag

int LadrunoUP::sendSelf(int commitTag, Channel &theChannel)
{
  int res = 0;
  int dataTag = this->getDbTag();

  // ---- scalar/config payload: every ctor arg + Rayleigh + storage coeff -----
  Vector data(UP_NDATA);
  data(0)  = this->getTag();
  data(1)  = ndm_;
  data(2)  = nNodes_;
  data(3)  = thickness_;
  data(4)  = Kf_;
  data(5)  = poro_;
  data(6)  = rhoF_;
  data(7)  = biotAlpha_;
  data(8)  = Ks_;
  data(9)  = kbar_[0];
  data(10) = kbar_[1];
  data(11) = kbar_[2];
  data(12) = b_[0];
  data(13) = b_[1];
  data(14) = b_[2];
  data(15) = fluidBody_[0];
  data(16) = fluidBody_[1];
  data(17) = fluidBody_[2];
  data(18) = formulation_;
  data(19) = pOrder_;
  data(20) = lumpedMass_ ? 1.0 : 0.0;
  data(21) = stabMode_;
  data(22) = stabValue_;
  data(23) = dynSeepage_ ? 1.0 : 0.0;
  data(24) = oneOverQbar_;
  data(25) = alphaM;
  data(26) = betaK;
  data(27) = betaK0;
  data(28) = betaKc;
  data(29) = theGeom_ ? theGeom_->getMethodID()
                      : SolidTransformation::METHOD_LINEAR;
  data(30) = kozenyCarman_ ? 1.0 : 0.0;   // ADR 79 P2

  res = theChannel.sendVector(dataTag, commitTag, data);
  if (res < 0) {
    opserr << "WARNING LadrunoUP::sendSelf - element " << this->getTag()
           << ": failed to send data Vector\n";
    return res;
  }

  // hypo (ADR 79 P2): ship the committed accumulated feed strain as an EXTRA
  // guarded Vector(nGP·6), gated on the geometry-method id in data(29) — the
  // LadrunoBrick eas-alpha/hypo pattern: non-hypo streams are byte-identical.
  if (hypoActive_) {
    Vector hypoData((int)hypoFeedCommit_.size());
    for (int c = 0; c < (int)hypoFeedCommit_.size(); c++)
      hypoData(c) = hypoFeedCommit_[c];
    if (theChannel.sendVector(dataTag, commitTag, hypoData) < 0) {
      opserr << "WARNING LadrunoUP::sendSelf - element " << this->getTag()
             << ": failed to send hypo feed strain\n";
      return -1;
    }
  }

  // ---- topology + per-GP material class/db tags in one ID -------------------
  // layout: [0..nNodes_-1]              node tags
  //         [nNodes_ .. +nGP_-1]        material class tags
  //         [nNodes_+nGP_ .. +nGP_-1]   material db tags
  ID idData(nNodes_ + 2 * nGP_);
  for (int n = 0; n < nNodes_; n++)
    idData(n) = connectedExternalNodes_(n);
  for (int g = 0; g < nGP_; g++) {
    idData(nNodes_ + g) = theMaterials_[g]->getClassTag();
    int matDbTag = theMaterials_[g]->getDbTag();
    if (matDbTag == 0) {                       // family idiom: assign on demand
      matDbTag = theChannel.getDbTag();
      if (matDbTag != 0)
        theMaterials_[g]->setDbTag(matDbTag);
    }
    idData(nNodes_ + nGP_ + g) = matDbTag;
  }
  res = theChannel.sendID(dataTag, commitTag, idData);
  if (res < 0) {
    opserr << "WARNING LadrunoUP::sendSelf - element " << this->getTag()
           << ": failed to send ID\n";
    return res;
  }

  // ---- per-GP materials (their own committed constitutive state) ------------
  for (int g = 0; g < nGP_; g++) {
    res = theMaterials_[g]->sendSelf(commitTag, theChannel);
    if (res < 0) {
      opserr << "WARNING LadrunoUP::sendSelf - element " << this->getTag()
             << ": failed to send material at GP " << g << "\n";
      return res;
    }
  }
  return 0;
}

int LadrunoUP::recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker)
{
  int res = 0;
  int dataTag = this->getDbTag();

  Vector data(UP_NDATA);
  res = theChannel.recvVector(dataTag, commitTag, data);
  if (res < 0) {
    opserr << "WARNING LadrunoUP::recvSelf - failed to receive data Vector\n";
    return res;
  }

  this->setTag((int)data(0));
  ndm_          = (int)data(1);
  nNodes_       = (int)data(2);
  thickness_    = data(3);
  Kf_           = data(4);
  poro_         = data(5);
  rhoF_         = data(6);
  biotAlpha_    = data(7);
  Ks_           = data(8);
  kbar_[0]      = data(9);
  kbar_[1]      = data(10);
  kbar_[2]      = data(11);
  b_[0]         = data(12);
  b_[1]         = data(13);
  b_[2]         = data(14);
  fluidBody_[0] = data(15);
  fluidBody_[1] = data(16);
  fluidBody_[2] = data(17);
  formulation_  = (int)data(18);
  pOrder_       = (int)data(19);
  lumpedMass_   = (data(20) != 0.0);
  stabMode_     = (int)data(21);
  stabValue_    = data(22);
  dynSeepage_   = (data(23) != 0.0);
  oneOverQbar_  = data(24);
  alphaM        = data(25);   // solid-only Rayleigh factors (base-class members)
  betaK         = data(26);
  betaK0        = data(27);
  betaKc        = data(28);
  kozenyCarman_ = (data(30) != 0.0);   // ADR 79 P2

  // geometry method (ADR 78): rebuild the stateless wrapper from its id.
  // The stream is UNTRUSTED — sanitize against ndm_ (also from the stream)
  // exactly like the ctor: an unguarded corot+ndm==2 pair would run the
  // 3D-indexed corot loops against 2D-sized buffers (review finding 1).
  if (theGeom_) {
    delete theGeom_;
    theGeom_ = 0;
  }
  int geomID = upSanitizeGeomMethod((int)data(29), ndm_, nNodes_,
                                    formulation_, pOrder_, this->getTag(),
                                    "recvSelf");
  theGeom_ = SolidTransformation::create(geomID);
  if (theGeom_ == 0) {
    opserr << "WARNING LadrunoUP::recvSelf - element " << this->getTag()
           << ": unknown geometry-method id " << (int)data(29)
           << " in the incoming stream; using linear\n";
    theGeom_ = new SolidTransformationLinear();
  }
  corotActive_ = SolidTransformation::isCorot(theGeom_->getMethodID());   // Ladruno (WP-269)
  corotConsistent_ = (theGeom_->getMethodID() ==
                      SolidTransformation::METHOD_COROT_CONSISTENT);
  ladrunoSetCorotRobustDefault();   // Ladruno (WP-274 x WP-276)
  hypoActive_  = (theGeom_->getMethodID() == SolidTransformation::METHOD_HYPO);

  // rebuild every size-derived member + per-instance buffer (the SAME helper
  // the ctor uses — no drift). This sizes uOff_/pOff_/carrierNodes_/nGP_ so the
  // ID (nNodes_ + 2*nGP_) can be sized below.
  this->configureSizing();
  if (shapeKind_ == SHAPE_NONE) {
    opserr << "WARNING LadrunoUP::recvSelf - element " << this->getTag()
           << ": illegal (ndm=" << ndm_ << ", nNodes=" << nNodes_
           << ") in the incoming stream\n";
    return -1;
  }

  // hypo (ADR 79 P2): receive the committed feed strain (sent right after the
  // data Vector — match that order). Trial = committed; the per-evaluation
  // caches rebuild at the next update().
  if (hypoActive_) {
    Vector hypoData((int)hypoFeedCommit_.size());
    if (theChannel.recvVector(dataTag, commitTag, hypoData) < 0) {
      opserr << "WARNING LadrunoUP::recvSelf - element " << this->getTag()
             << ": failed to recv hypo feed strain\n";
      return -1;
    }
    for (int c = 0; c < (int)hypoFeedCommit_.size(); c++)
      hypoFeed_[c] = hypoFeedCommit_[c] = hypoData(c);
  }

  // transient / cache state → null-ctor baseline (setDomain + first commit
  // rebuild geometry, kernel blocks and the solid-K Rayleigh caches).
  applyLoad_ = 0;
  for (int i = 0; i < 3; i++) {
    appliedB_[i] = 0.0;
    appliedFluidBody_[i] = 0.0;
  }
  Qload_.Zero();
  geomValid_ = false;
  k0Valid_ = false;  k0Dirty_ = true;
  stabDirty_ = true;
  kInitSolidValid_ = false;  kcSolidValid_ = false;
  for (int n = 0; n < UP_MAX_NODES; n++)
    theNodes_[n] = 0;

  // ---- topology + material class/db tags ------------------------------------
  ID idData(nNodes_ + 2 * nGP_);
  res = theChannel.recvID(dataTag, commitTag, idData);
  if (res < 0) {
    opserr << "WARNING LadrunoUP::recvSelf - element " << this->getTag()
           << ": failed to receive ID\n";
    return res;
  }
  connectedExternalNodes_.resize(nNodes_);   // null ctor sized it to 0
  for (int n = 0; n < nNodes_; n++)
    connectedExternalNodes_(n) = idData(n);

  // ---- per-GP materials via the broker --------------------------------------
  if (theMaterials_ != 0) {                   // re-recv into a live element
    for (int g = 0; g < nGP_; g++)
      if (theMaterials_[g])
        delete theMaterials_[g];
    delete[] theMaterials_;
    theMaterials_ = 0;
  }
  theMaterials_ = new NDMaterial *[nGP_];
  for (int g = 0; g < nGP_; g++)
    theMaterials_[g] = 0;
  for (int g = 0; g < nGP_; g++) {
    int matClassTag = idData(nNodes_ + g);
    int matDbTag    = idData(nNodes_ + nGP_ + g);
    theMaterials_[g] = theBroker.getNewNDMaterial(matClassTag);
    if (theMaterials_[g] == 0) {
      opserr << "LadrunoUP::recvSelf - element " << this->getTag()
             << ": broker could not create NDMaterial classTag " << matClassTag
             << " at GP " << g << "\n";
      return -1;
    }
    theMaterials_[g]->setDbTag(matDbTag);
    res = theMaterials_[g]->recvSelf(commitTag, theChannel, theBroker);
    if (res < 0) {
      opserr << "WARNING LadrunoUP::recvSelf - element " << this->getTag()
             << ": failed to receive material at GP " << g << "\n";
      return res;
    }
  }
  return 0;
}
