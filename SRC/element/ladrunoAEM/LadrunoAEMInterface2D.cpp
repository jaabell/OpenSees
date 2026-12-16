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

// Ladruno: Mode-A 2D Applied Element Method (AEM) interface element.

#include "LadrunoAEMInterface2D.h"

#include <Channel.h>
#include <Domain.h>
#include <ElementResponse.h>
#include <ElementalLoad.h>
#include <FEM_ObjectBroker.h>
#include <Information.h>
#include <Node.h>
#include <OPS_Globals.h>
#include <classTags.h>

#include <cmath>
#include <cstring>

LadrunoAEMInterface2D::LadrunoAEMInterface2D(
    int tag,
    int iNode,
    int jNode,
    const double p0[2],
    const double p1[2],
    double thickness,
    int nSprings,
    const LadrunoAEMKernel2D::MatrixMat2D& mat,
    bool shearLocking,
    bool corotational,
    bool includeKg,
    bool cutRebarOnMatrixSep,
    const std::vector<RebarInput>& rebars)
  : Element(tag, ELE_TAG_LadrunoAEMInterface2D),
    connectedExternalNodes_(2),
    thickness_(thickness),
    nSprings_(nSprings),
    mat_(mat),
    shearLocking_(shearLocking),
    corotational_(corotational),
    includeKg_(includeKg),
    cutRebarOnMatrixSep_(cutRebarOnMatrixSep),
    rebars_(rebars),
    iface_(),
    valid_(false),
    hasPendingState_(false),
    pendingSeparated_(false),
    pendingMatStates_(),
    pendingRebarStates_(),
    K_(6, 6),
    Ki_(6, 6),
    M0_(6, 6),
    P_(6),
    Pinc_(6)
{
  connectedExternalNodes_(0) = iNode;
  connectedExternalNodes_(1) = jNode;
  theNodes_[0] = nullptr;
  theNodes_[1] = nullptr;
  p0_[0] = p0[0];
  p0_[1] = p0[1];
  p1_[0] = p1[0];
  p1_[1] = p1[1];
  K_.Zero();
  Ki_.Zero();
  M0_.Zero();
  P_.Zero();
  Pinc_.Zero();
}

LadrunoAEMInterface2D::LadrunoAEMInterface2D()
  : Element(0, ELE_TAG_LadrunoAEMInterface2D),
    connectedExternalNodes_(2),
    thickness_(0.0),
    nSprings_(0),
    mat_(),
    shearLocking_(false),
    corotational_(true),
    includeKg_(true),
    cutRebarOnMatrixSep_(true),
    rebars_(),
    iface_(),
    valid_(false),
    hasPendingState_(false),
    pendingSeparated_(false),
    pendingMatStates_(),
    pendingRebarStates_(),
    K_(6, 6),
    Ki_(6, 6),
    M0_(6, 6),
    P_(6),
    Pinc_(6)
{
  connectedExternalNodes_(0) = 0;
  connectedExternalNodes_(1) = 0;
  theNodes_[0] = nullptr;
  theNodes_[1] = nullptr;
  p0_[0] = 0.0;
  p0_[1] = 0.0;
  p1_[0] = 0.0;
  p1_[1] = 0.0;
  K_.Zero();
  Ki_.Zero();
  M0_.Zero();
  P_.Zero();
  Pinc_.Zero();
}

LadrunoAEMInterface2D::~LadrunoAEMInterface2D()
{
}

int
LadrunoAEMInterface2D::getNumExternalNodes(void) const
{
  return 2;
}

const ID&
LadrunoAEMInterface2D::getExternalNodes(void)
{
  return connectedExternalNodes_;
}

Node**
LadrunoAEMInterface2D::getNodePtrs(void)
{
  return theNodes_;
}

int
LadrunoAEMInterface2D::getNumDOF(void)
{
  return 6;
}

void
LadrunoAEMInterface2D::buildInterfaceFromDomain(Domain* theDomain)
{
  valid_ = false;
  Ki_.Zero();
  K_.Zero();
  P_.Zero();
  Pinc_.Zero();

  if (theDomain == nullptr) {
    theNodes_[0] = nullptr;
    theNodes_[1] = nullptr;
    return;
  }

  theNodes_[0] = theDomain->getNode(connectedExternalNodes_(0));
  theNodes_[1] = theDomain->getNode(connectedExternalNodes_(1));
  if (theNodes_[0] == nullptr || theNodes_[1] == nullptr) {
    opserr << "WARNING LadrunoAEMInterface2D " << this->getTag()
           << ": node " << connectedExternalNodes_(0) << " or "
           << connectedExternalNodes_(1) << " not found in domain\n";
    return;
  }

  const Vector& crdsI = theNodes_[0]->getCrds();
  const Vector& crdsJ = theNodes_[1]->getCrds();
  if (crdsI.Size() != 2 || crdsJ.Size() != 2) {
    opserr << "WARNING LadrunoAEMInterface2D " << this->getTag()
           << ": nodes must have ndm == 2 (got " << crdsI.Size() << ", " << crdsJ.Size() << ")\n";
    return;
  }

  const int ndfI = theNodes_[0]->getNumberDOF();
  const int ndfJ = theNodes_[1]->getNumberDOF();
  if (ndfI != 3 || ndfJ != 3) {
    opserr << "WARNING LadrunoAEMInterface2D " << this->getTag()
           << ": nodes must have ndf == 3 (got " << ndfI << ", " << ndfJ << ")\n";
    return;
  }

  const double faceLen = std::hypot(p1_[0] - p0_[0], p1_[1] - p0_[1]);
  if (!(faceLen > 1.0e-12) || !(thickness_ > 0.0) || nSprings_ < 1) {
    opserr << "WARNING LadrunoAEMInterface2D " << this->getTag()
           << ": degenerate interface geometry (faceLen=" << faceLen
           << ", thickness=" << thickness_ << ", nSprings=" << nSprings_ << ")\n";
    return;
  }

  const double ci[2] = {crdsI(0), crdsI(1)};
  const double cj[2] = {crdsJ(0), crdsJ(1)};

  iface_ = LadrunoAEMKernel2D::makeInterface2D(
      0,
      1,
      ci,
      cj,
      p0_,
      p1_,
      thickness_,
      nSprings_,
      mat_,
      shearLocking_,
      cutRebarOnMatrixSep_);

  if (mat_.kind == LadrunoAEMKernel2D::MAT_CONCRETE && mat_.Gf > 0.0) {
    double lMax = 0.0;
    if (!LadrunoAEMKernel2D::checkSnapBackGuard2D(iface_.L, mat_.E, mat_.ft, mat_.Gf, &lMax)) {
      opserr << "WARNING LadrunoAEMInterface2D " << this->getTag()
             << ": snap-back violation (L=" << iface_.L
             << " >= 2*E*G_f/ft^2=" << lMax << "); refine block size\n";
      return;
    }
  }

  for (size_t r = 0; r < rebars_.size(); ++r) {
    const RebarInput& rb = rebars_[r];
    LadrunoAEMKernel2D::addRebarSpring2D(
        iface_, ci, cj, rb.pt, rb.area, rb.axis, rb.mat);
  }

  // Compute initial elastic tangent Ki_ once on a clean elastic copy at zero displacement.
  LadrunoAEMKernel2D::Interface2DData elasticIface = iface_;
  elasticIface.mat.kind = LadrunoAEMKernel2D::MAT_ELASTIC;
  elasticIface.separated = false;
  const double zero3[3] = {0.0, 0.0, 0.0};
  double fTmp[6];
  double kTmp[36];
  LadrunoAEMKernel2D::interfaceResidualAndTangent(
      elasticIface, zero3, zero3, fTmp, kTmp, false, corotational_);
  for (int r = 0; r < 6; ++r) {
    for (int c = 0; c < 6; ++c) {
      Ki_(r, c) = kTmp[r * 6 + c];
    }
  }

  // Apply pending serialized committed state if recvSelf ran before setDomain.
  if (hasPendingState_) {
    iface_.separated = pendingSeparated_;
    if (pendingMatStates_.size() == iface_.springs.size()) {
      for (size_t s = 0; s < iface_.springs.size(); ++s) {
        iface_.springs[s].state = pendingMatStates_[s];
        iface_.springs[s].trial = pendingMatStates_[s];
      }
    }
    if (pendingRebarStates_.size() == iface_.rebars.size()) {
      for (size_t r = 0; r < iface_.rebars.size(); ++r) {
        iface_.rebars[r].state = pendingRebarStates_[r];
        iface_.rebars[r].trial = pendingRebarStates_[r];
      }
    }
    hasPendingState_ = false;
    pendingMatStates_.clear();
    pendingRebarStates_.clear();
  }

  valid_ = true;
  this->update();
}

void
LadrunoAEMInterface2D::setDomain(Domain* theDomain)
{
  if (theDomain == nullptr) {
    theNodes_[0] = nullptr;
    theNodes_[1] = nullptr;
    valid_ = false;
    this->DomainComponent::setDomain(nullptr);
    return;
  }

  const bool sameDomain = (theDomain == this->getDomain());
  this->DomainComponent::setDomain(theDomain);

  if (sameDomain && valid_) {
    theNodes_[0] = theDomain->getNode(connectedExternalNodes_(0));
    theNodes_[1] = theDomain->getNode(connectedExternalNodes_(1));
    return;
  }

  this->buildInterfaceFromDomain(theDomain);
}

int
LadrunoAEMInterface2D::commitState(void)
{
  int retVal = this->Element::commitState();
  if (retVal != 0) {
    return retVal;
  }

  if (valid_) {
    const bool justSeparated = LadrunoAEMKernel2D::commitInterface(iface_);
    if (justSeparated) {
      // Re-evaluate with Mode-A local compression-only penalty so any active
      // compressive contact persists after crushing/separation.
      this->update();
    }
  }
  return 0;
}

int
LadrunoAEMInterface2D::revertToLastCommit(void)
{
  for (size_t s = 0; s < iface_.springs.size(); ++s) {
    iface_.springs[s].trial = iface_.springs[s].state;
  }
  for (size_t r = 0; r < iface_.rebars.size(); ++r) {
    iface_.rebars[r].trial = iface_.rebars[r].state;
  }
  return this->update();
}

int
LadrunoAEMInterface2D::revertToStart(void)
{
  int retVal = this->Element::revertToStart();
  if (retVal != 0) {
    return retVal;
  }
  LadrunoAEMKernel2D::revertInterfaceToStart(iface_);
  return this->update();
}

int
LadrunoAEMInterface2D::update(void)
{
  if (!valid_ || theNodes_[0] == nullptr || theNodes_[1] == nullptr) {
    K_.Zero();
    P_.Zero();
    return 0;
  }

  const Vector& dispI = theNodes_[0]->getTrialDisp();
  const Vector& dispJ = theNodes_[1]->getTrialDisp();
  if (dispI.Size() != 3 || dispJ.Size() != 3) {
    return -1;
  }

  const double qi[3] = {dispI(0), dispI(1), dispI(2)};
  const double qj[3] = {dispJ(0), dispJ(1), dispJ(2)};

  double fOut[6];
  double kOut[36];
  // Mode A passes compressionContactAfterCut = true so crushed/separated faces
  // retain local compression-only resistance against block interpenetration.
  LadrunoAEMKernel2D::interfaceResidualAndTangent(
      iface_, qi, qj, fOut, kOut, includeKg_, corotational_, true);

  for (int r = 0; r < 6; ++r) {
    P_(r) = fOut[r];
    for (int c = 0; c < 6; ++c) {
      K_(r, c) = kOut[r * 6 + c];
    }
  }
  return 0;
}

const Matrix&
LadrunoAEMInterface2D::getTangentStiff(void)
{
  return K_;
}

const Matrix&
LadrunoAEMInterface2D::getInitialStiff(void)
{
  return Ki_;
}

const Matrix&
LadrunoAEMInterface2D::getMass(void)
{
  return M0_;
}

void
LadrunoAEMInterface2D::zeroLoad(void)
{
  // Zero-mass spring interface carries no elemental body loads.
}

int
LadrunoAEMInterface2D::addLoad(ElementalLoad* /*theLoad*/, double /*loadFactor*/)
{
  opserr << "LadrunoAEMInterface2D::addLoad - elemental loads not supported on interface element "
         << this->getTag() << "\n";
  return -1;
}

int
LadrunoAEMInterface2D::addInertiaLoadToUnbalance(const Vector& /*accel*/)
{
  // Mass lives on the rigid-block Nodes; element mass is identically zero.
  return 0;
}

const Vector&
LadrunoAEMInterface2D::getResistingForce(void)
{
  return P_;
}

const Vector&
LadrunoAEMInterface2D::getResistingForceIncInertia(void)
{
  Vector res = P_;
  if (alphaM != 0.0 || betaK != 0.0 || betaK0 != 0.0 || betaKc != 0.0) {
    Vector damp = this->getRayleighDampingForces();
    res += damp;
  }
  Pinc_ = res;
  return Pinc_;
}

double
LadrunoAEMInterface2D::computeMaxCrackWidth(void) const
{
  if (!valid_ || theNodes_[0] == nullptr || theNodes_[1] == nullptr) {
    return 0.0;
  }

  const Vector& dispI = theNodes_[0]->getTrialDisp();
  const Vector& dispJ = theNodes_[1]->getTrialDisp();
  if (dispI.Size() < 3 || dispJ.Size() < 3) {
    return 0.0;
  }

  const double uix = dispI(0), uiy = dispI(1), thi = dispI(2);
  const double ujx = dispJ(0), ujy = dispJ(1), thj = dispJ(2);
  const double dux = ujx - uix;
  const double duy = ujy - uiy;

  double ci = 1.0, si = 0.0, cj = 1.0, sj = 0.0, cb = 1.0, sb = 0.0;
  if (corotational_) {
    ci = std::cos(thi);
    si = std::sin(thi);
    cj = std::cos(thj);
    sj = std::sin(thj);
    const double thBar = 0.5 * (thi + thj);
    cb = std::cos(thBar);
    sb = std::sin(thBar);
  }

  const double ncx = cb * iface_.n0[0] - sb * iface_.n0[1];
  const double ncy = sb * iface_.n0[0] + cb * iface_.n0[1];

  double maxOpen = 0.0;
  for (size_t s = 0; s < iface_.springs.size(); ++s) {
    const LadrunoAEMKernel2D::MatrixSpring2D& sp = iface_.springs[s];
    double dpx = 0.0;
    double dpy = 0.0;
    if (corotational_) {
      const double r1x = ci * sp.r1_0[0] - si * sp.r1_0[1];
      const double r1y = si * sp.r1_0[0] + ci * sp.r1_0[1];
      const double r2x = cj * sp.r2_0[0] - sj * sp.r2_0[1];
      const double r2y = sj * sp.r2_0[0] + cj * sp.r2_0[1];
      dpx = dux + (r2x - sp.r2_0[0]) - (r1x - sp.r1_0[0]);
      dpy = duy + (r2y - sp.r2_0[1]) - (r1y - sp.r1_0[1]);
    } else {
      dpx = dux - sp.r2_0[1] * thj + sp.r1_0[1] * thi;
      dpy = duy + sp.r2_0[0] * thj - sp.r1_0[0] * thi;
    }
    const double dun = ncx * dpx + ncy * dpy;
    if (dun > maxOpen) {
      maxOpen = dun;
    }
  }
  return maxOpen;
}

double
LadrunoAEMInterface2D::committedDamage(void) const
{
  if (!valid_) return 0.0;
  return LadrunoAEMKernel2D::interfaceDamageRatio(iface_);
}

double
LadrunoAEMInterface2D::committedCrackWidth(void) const
{
  if (!valid_ || theNodes_[0] == nullptr || theNodes_[1] == nullptr) return 0.0;
  const Vector& dispI = theNodes_[0]->getDisp();
  const Vector& dispJ = theNodes_[1]->getDisp();
  if (dispI.Size() < 3 || dispJ.Size() < 3) return 0.0;
  const double qi[3] = {dispI(0), dispI(1), dispI(2)};
  const double qj[3] = {dispJ(0), dispJ(1), dispJ(2)};
  return LadrunoAEMKernel2D::computeInterfaceCrackWidth(iface_, qi, qj, corotational_);
}

void
LadrunoAEMInterface2D::committedResultantForce(double fMid[3]) const
{
  fMid[0] = 0.0;
  fMid[1] = 0.0;
  fMid[2] = 0.0;
  if (!valid_ || theNodes_[0] == nullptr || theNodes_[1] == nullptr) return;
  const Vector& dispI = theNodes_[0]->getDisp();
  const Vector& dispJ = theNodes_[1]->getDisp();
  if (dispI.Size() < 3 || dispJ.Size() < 3) return;
  const double qi[3] = {dispI(0), dispI(1), dispI(2)};
  const double qj[3] = {dispJ(0), dispJ(1), dispJ(2)};
  LadrunoAEMKernel2D::computeInterfaceResultantForce(iface_, qi, qj, fMid, corotational_);
}

uint8_t
LadrunoAEMInterface2D::committedStateCode(void) const
{
  if (!valid_) return 0;
  return LadrunoAEMKernel2D::computeInterfaceStateCode(iface_);
}

void
LadrunoAEMInterface2D::committedRebarStates(
    std::vector<LadrunoAEMKernel2D::RebarDiag2D>& out) const
{
  out.clear();
  if (!valid_ || theNodes_[0] == nullptr || theNodes_[1] == nullptr) {
    out.resize(iface_.rebars.size());
    return;
  }
  const Vector& dispI = theNodes_[0]->getDisp();
  const Vector& dispJ = theNodes_[1]->getDisp();
  if (dispI.Size() < 3 || dispJ.Size() < 3) {
    out.resize(iface_.rebars.size());
    return;
  }
  const double qi[3] = {dispI(0), dispI(1), dispI(2)};
  const double qj[3] = {dispJ(0), dispJ(1), dispJ(2)};
  LadrunoAEMKernel2D::computeRebarStates(iface_, qi, qj, out, corotational_);
}

int
LadrunoAEMInterface2D::sendSelf(int commitTag, Channel& theChannel)
{
  const int dbTag = this->getDbTag();
  const int nRebars = static_cast<int>(rebars_.size());
  const int stateFlag =
      (valid_ && static_cast<int>(iface_.springs.size()) == nSprings_ &&
       static_cast<int>(iface_.rebars.size()) == nRebars)
          ? (iface_.separated ? 2 : 1)
          : 0;

  ID idata(11);
  idata(0) = this->getTag();
  idata(1) = connectedExternalNodes_(0);
  idata(2) = connectedExternalNodes_(1);
  idata(3) = nSprings_;
  idata(4) = mat_.kind;
  idata(5) = shearLocking_ ? 1 : 0;
  idata(6) = corotational_ ? 1 : 0;
  idata(7) = includeKg_ ? 1 : 0;
  idata(8) = cutRebarOnMatrixSep_ ? 1 : 0;
  idata(9) = nRebars;
  idata(10) = stateFlag;

  if (theChannel.sendID(dbTag, commitTag, idata) < 0) {
    opserr << "LadrunoAEMInterface2D::sendSelf - failed to send ID\n";
    return -1;
  }

  // Pack all floating-point parameters and committed state into ONE Vector
  // so FileDatastore (which keys by (dbTag, commitTag, size)) can never clobber
  // same-sized sub-vectors (e.g., nSprings=8, nRebars=7 -> both size 56).
  const int payloadSize =
      19 + nRebars * 13 + ((stateFlag > 0) ? (nSprings_ * 8 + nRebars * 8) : 0);
  Vector payload(payloadSize);
  int idx = 0;

  payload(idx++) = p0_[0];
  payload(idx++) = p0_[1];
  payload(idx++) = p1_[0];
  payload(idx++) = p1_[1];
  payload(idx++) = thickness_;
  payload(idx++) = mat_.E;
  payload(idx++) = mat_.G;
  payload(idx++) = mat_.ft;
  payload(idx++) = mat_.fc;
  payload(idx++) = mat_.eps_c0;
  payload(idx++) = mat_.eps_cu;
  payload(idx++) = mat_.tau0;
  payload(idx++) = mat_.mu;
  payload(idx++) = mat_.res_shear_factor;
  payload(idx++) = mat_.eps_sep;
  payload(idx++) = mat_.min_stiff_factor;
  payload(idx++) = mat_.tension_softening_eps;
  payload(idx++) = mat_.Gf;
  payload(idx++) = mat_.w_sep;

  for (int r = 0; r < nRebars; ++r) {
    const RebarInput& rb = rebars_[static_cast<size_t>(r)];
    payload(idx++) = rb.pt[0];
    payload(idx++) = rb.pt[1];
    payload(idx++) = rb.area;
    payload(idx++) = rb.axis[0];
    payload(idx++) = rb.axis[1];
    payload(idx++) = rb.mat.Es;
    payload(idx++) = rb.mat.Gs;
    payload(idx++) = rb.mat.fy;
    payload(idx++) = rb.mat.fu;
    payload(idx++) = rb.mat.hardening;
    payload(idx++) = rb.mat.eps_u;
    payload(idx++) = rb.mat.shear_weight;
    payload(idx++) = rb.mat.softening_factor;
  }

  if (stateFlag > 0) {
    for (int s = 0; s < nSprings_; ++s) {
      const LadrunoAEMKernel2D::MatrixSpringState& st =
          iface_.springs[static_cast<size_t>(s)].state;
      payload(idx++) = st.cracked ? 1.0 : 0.0;
      payload(idx++) = st.cut ? 1.0 : 0.0;
      payload(idx++) = st.eps_max_t;
      payload(idx++) = st.eps_max_c;
      payload(idx++) = st.eps_p_c;
      payload(idx++) = st.eps_cut_c;
      payload(idx++) = st.sig_c;
      payload(idx++) = st.tau_c;
    }

    for (int r = 0; r < nRebars; ++r) {
      const LadrunoAEMKernel2D::RebarSpringState& st =
          iface_.rebars[static_cast<size_t>(r)].state;
      payload(idx++) = st.cut ? 1.0 : 0.0;
      payload(idx++) = st.eps_p;
      payload(idx++) = st.alpha_back;
      payload(idx++) = st.sig_c;
      payload(idx++) = st.tau_c;
      payload(idx++) = st.soften_rem;
      payload(idx++) = st.eps_cut;
      payload(idx++) = st.eps_max_cut;
    }
  }

  if (theChannel.sendVector(dbTag, commitTag, payload) < 0) {
    opserr << "LadrunoAEMInterface2D::sendSelf - failed to send payload\n";
    return -1;
  }

  return 0;
}

int
LadrunoAEMInterface2D::recvSelf(
    int commitTag, Channel& theChannel, FEM_ObjectBroker& /*theBroker*/)
{
  const int dbTag = this->getDbTag();

  ID idata(11);
  if (theChannel.recvID(dbTag, commitTag, idata) < 0) {
    opserr << "LadrunoAEMInterface2D::recvSelf - failed to receive ID\n";
    return -1;
  }

  this->setTag(idata(0));
  connectedExternalNodes_(0) = idata(1);
  connectedExternalNodes_(1) = idata(2);
  nSprings_ = idata(3);
  mat_.kind = idata(4);
  shearLocking_ = (idata(5) != 0);
  corotational_ = (idata(6) != 0);
  includeKg_ = (idata(7) != 0);
  cutRebarOnMatrixSep_ = (idata(8) != 0);
  const int nRebars = idata(9);
  const int stateFlag = idata(10);

  if (nSprings_ < 0 || nRebars < 0) {
    opserr << "LadrunoAEMInterface2D::recvSelf - negative spring/rebar count\n";
    return -1;
  }

  const bool hasState = (stateFlag > 0 && nSprings_ > 0);
  const int payloadSize =
      19 + nRebars * 13 + (hasState ? (nSprings_ * 8 + nRebars * 8) : 0);
  Vector payload(payloadSize);
  if (theChannel.recvVector(dbTag, commitTag, payload) < 0) {
    opserr << "LadrunoAEMInterface2D::recvSelf - failed to receive payload\n";
    return -1;
  }

  int idx = 0;
  p0_[0] = payload(idx++);
  p0_[1] = payload(idx++);
  p1_[0] = payload(idx++);
  p1_[1] = payload(idx++);
  thickness_ = payload(idx++);
  mat_.E = payload(idx++);
  mat_.G = payload(idx++);
  mat_.ft = payload(idx++);
  mat_.fc = payload(idx++);
  mat_.eps_c0 = payload(idx++);
  mat_.eps_cu = payload(idx++);
  mat_.tau0 = payload(idx++);
  mat_.mu = payload(idx++);
  mat_.res_shear_factor = payload(idx++);
  mat_.eps_sep = payload(idx++);
  mat_.min_stiff_factor = payload(idx++);
  mat_.tension_softening_eps = payload(idx++);
  mat_.Gf = payload(idx++);
  mat_.w_sep = payload(idx++);

  rebars_.clear();
  if (nRebars > 0) {
    rebars_.resize(static_cast<size_t>(nRebars));
    for (int r = 0; r < nRebars; ++r) {
      RebarInput& rb = rebars_[static_cast<size_t>(r)];
      rb.pt[0] = payload(idx++);
      rb.pt[1] = payload(idx++);
      rb.area = payload(idx++);
      rb.axis[0] = payload(idx++);
      rb.axis[1] = payload(idx++);
      rb.mat.Es = payload(idx++);
      rb.mat.Gs = payload(idx++);
      rb.mat.fy = payload(idx++);
      rb.mat.fu = payload(idx++);
      rb.mat.hardening = payload(idx++);
      rb.mat.eps_u = payload(idx++);
      rb.mat.shear_weight = payload(idx++);
      rb.mat.softening_factor = payload(idx++);
    }
  }

  hasPendingState_ = false;
  pendingSeparated_ = false;
  pendingMatStates_.clear();
  pendingRebarStates_.clear();

  if (hasState) {
    pendingMatStates_.resize(static_cast<size_t>(nSprings_));
    for (int s = 0; s < nSprings_; ++s) {
      LadrunoAEMKernel2D::MatrixSpringState& st =
          pendingMatStates_[static_cast<size_t>(s)];
      st.cracked = (payload(idx++) != 0.0);
      st.cut = (payload(idx++) != 0.0);
      st.eps_max_t = payload(idx++);
      st.eps_max_c = payload(idx++);
      st.eps_p_c = payload(idx++);
      st.eps_cut_c = payload(idx++);
      st.sig_c = payload(idx++);
      st.tau_c = payload(idx++);
    }

    if (nRebars > 0) {
      pendingRebarStates_.resize(static_cast<size_t>(nRebars));
      for (int r = 0; r < nRebars; ++r) {
        LadrunoAEMKernel2D::RebarSpringState& st =
            pendingRebarStates_[static_cast<size_t>(r)];
        st.cut = (payload(idx++) != 0.0);
        st.eps_p = payload(idx++);
        st.alpha_back = payload(idx++);
        st.sig_c = payload(idx++);
        st.tau_c = payload(idx++);
        st.soften_rem = payload(idx++);
        st.eps_cut = payload(idx++);
        st.eps_max_cut = payload(idx++);
      }
    }

    hasPendingState_ = true;
    pendingSeparated_ = (stateFlag == 2);
  }

  // Rebuild interface caches immediately when restoring into a live domain.
  if (this->getDomain() != nullptr) {
    this->buildInterfaceFromDomain(this->getDomain());
  } else {
    valid_ = false;
    Ki_.Zero();
    K_.Zero();
    P_.Zero();
    Pinc_.Zero();
  }

  return 0;
}

void
LadrunoAEMInterface2D::Print(OPS_Stream& s, int flag)
{
  if (flag == OPS_PRINT_CURRENTSTATE || flag == 0) {
    s << "LadrunoAEMInterface2D, tag: " << this->getTag() << "\n";
    s << "  Connected Nodes: " << connectedExternalNodes_(0) << " "
      << connectedExternalNodes_(1) << "\n";
    s << "  Face: (" << p0_[0] << ", " << p0_[1] << ") -> ("
      << p1_[0] << ", " << p1_[1] << "), t=" << thickness_
      << ", nSprings=" << nSprings_
      << ", nRebars=" << static_cast<int>(rebars_.size()) << "\n";
    s << "  Separated: " << (iface_.separated ? 1 : 0)
      << ", damage: " << LadrunoAEMKernel2D::interfaceDamageRatio(iface_) << "\n";
    s << "  Resisting Force: " << P_;
  }
}

Response*
LadrunoAEMInterface2D::setResponse(const char** argv, int argc, OPS_Stream& output)
{
  Response* theResponse = nullptr;
  if (argc < 1) {
    return nullptr;
  }

  output.tag("ElementOutput");
  output.attr("eleType", this->getClassType());
  output.attr("eleTag", this->getTag());
  output.attr("node1", connectedExternalNodes_(0));
  output.attr("node2", connectedExternalNodes_(1));

  if (std::strcmp(argv[0], "force") == 0 || std::strcmp(argv[0], "forces") == 0) {
    output.tag("ResponseType", "Fx_i");
    output.tag("ResponseType", "Fy_i");
    output.tag("ResponseType", "Mz_i");
    output.tag("ResponseType", "Fx_j");
    output.tag("ResponseType", "Fy_j");
    output.tag("ResponseType", "Mz_j");
    theResponse = new ElementResponse(this, 1, Vector(6));
  } else if (std::strcmp(argv[0], "damage") == 0) {
    output.tag("ResponseType", "damageRatio");
    theResponse = new ElementResponse(this, 2, Vector(1));
  } else if (std::strcmp(argv[0], "separated") == 0) {
    output.tag("ResponseType", "separated");
    theResponse = new ElementResponse(this, 3, Vector(1));
  } else if (std::strcmp(argv[0], "crackWidth") == 0) {
    output.tag("ResponseType", "crackWidth");
    theResponse = new ElementResponse(this, 4, Vector(1));
  }

  output.endTag();
  if (theResponse == nullptr) {
    return this->Element::setResponse(argv, argc, output);
  }
  return theResponse;
}

int
LadrunoAEMInterface2D::getResponse(int responseID, Information& eleInformation)
{
  switch (responseID) {
    case 1:
      return eleInformation.setVector(P_);
    case 2: {
      Vector v(1);
      v(0) = LadrunoAEMKernel2D::interfaceDamageRatio(iface_);
      return eleInformation.setVector(v);
    }
    case 3: {
      Vector v(1);
      v(0) = iface_.separated ? 1.0 : 0.0;
      return eleInformation.setVector(v);
    }
    case 4: {
      Vector v(1);
      v(0) = this->computeMaxCrackWidth();
      return eleInformation.setVector(v);
    }
    default:
      return this->Element::getResponse(responseID, eleInformation);
  }
}
