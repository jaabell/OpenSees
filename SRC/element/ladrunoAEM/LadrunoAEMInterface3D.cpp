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

// Ladruno: Mode-A 3D SE(3) Applied Element Method (AEM) interface element.

#include "LadrunoAEMInterface3D.h"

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

LadrunoAEMInterface3D::LadrunoAEMInterface3D(
    int tag,
    int iNode,
    int jNode,
    const double faceCenter[3],
    const double n0[3],
    const double t1[3],
    double width1,
    double width2,
    int n1,
    int n2,
    const LadrunoAEMKernel3D::MatrixMat3D& mat,
    double overrideLength,
    bool includeKg,
    bool symmetrizeK)
  : Element(tag, ELE_TAG_LadrunoAEMInterface3D),
    connectedExternalNodes_(2),
    width1_(width1),
    width2_(width2),
    n1_(n1),
    n2_(n2),
    mat_(mat),
    overrideLength_(overrideLength),
    includeKg_(includeKg),
    symmetrizeK_(symmetrizeK),
    iface_(),
    valid_(false),
    hasPendingState_(false),
    pendingSeparated_(false),
    pendingSpringStates_(),
    K_(12, 12),
    Ki_(12, 12),
    M0_(12, 12),
    P_(12),
    Pinc_(12)
{
  connectedExternalNodes_(0) = iNode;
  connectedExternalNodes_(1) = jNode;
  theNodes_[0] = nullptr;
  theNodes_[1] = nullptr;
  for (int k = 0; k < 3; ++k) {
    faceCenter_[k] = faceCenter[k];
    n0_[k] = n0[k];
    t1_[k] = t1[k];
    alphaCommit_[0][k] = 0.0;
    alphaCommit_[1][k] = 0.0;
    alphaTrial_[0][k] = 0.0;
    alphaTrial_[1][k] = 0.0;
    pendingAlphaCommit_[0][k] = 0.0;
    pendingAlphaCommit_[1][k] = 0.0;
  }
  qCommit_[0] = LadrunoAEMKernel3D::versorIdentity();
  qCommit_[1] = LadrunoAEMKernel3D::versorIdentity();
  qTrial_[0] = LadrunoAEMKernel3D::versorIdentity();
  qTrial_[1] = LadrunoAEMKernel3D::versorIdentity();
  pendingQCommit_[0] = LadrunoAEMKernel3D::versorIdentity();
  pendingQCommit_[1] = LadrunoAEMKernel3D::versorIdentity();
  K_.Zero();
  Ki_.Zero();
  M0_.Zero();
  P_.Zero();
  Pinc_.Zero();
}

LadrunoAEMInterface3D::LadrunoAEMInterface3D()
  : Element(0, ELE_TAG_LadrunoAEMInterface3D),
    connectedExternalNodes_(2),
    width1_(0.0),
    width2_(0.0),
    n1_(0),
    n2_(0),
    mat_(),
    overrideLength_(0.0),
    includeKg_(true),
    symmetrizeK_(false),
    iface_(),
    valid_(false),
    hasPendingState_(false),
    pendingSeparated_(false),
    pendingSpringStates_(),
    K_(12, 12),
    Ki_(12, 12),
    M0_(12, 12),
    P_(12),
    Pinc_(12)
{
  connectedExternalNodes_(0) = 0;
  connectedExternalNodes_(1) = 0;
  theNodes_[0] = nullptr;
  theNodes_[1] = nullptr;
  for (int k = 0; k < 3; ++k) {
    faceCenter_[k] = 0.0;
    n0_[k] = (k == 0) ? 1.0 : 0.0;
    t1_[k] = (k == 1) ? 1.0 : 0.0;
    alphaCommit_[0][k] = 0.0;
    alphaCommit_[1][k] = 0.0;
    alphaTrial_[0][k] = 0.0;
    alphaTrial_[1][k] = 0.0;
    pendingAlphaCommit_[0][k] = 0.0;
    pendingAlphaCommit_[1][k] = 0.0;
  }
  qCommit_[0] = LadrunoAEMKernel3D::versorIdentity();
  qCommit_[1] = LadrunoAEMKernel3D::versorIdentity();
  qTrial_[0] = LadrunoAEMKernel3D::versorIdentity();
  qTrial_[1] = LadrunoAEMKernel3D::versorIdentity();
  pendingQCommit_[0] = LadrunoAEMKernel3D::versorIdentity();
  pendingQCommit_[1] = LadrunoAEMKernel3D::versorIdentity();
  K_.Zero();
  Ki_.Zero();
  M0_.Zero();
  P_.Zero();
  Pinc_.Zero();
}

LadrunoAEMInterface3D::~LadrunoAEMInterface3D()
{
}

int
LadrunoAEMInterface3D::getNumExternalNodes(void) const
{
  return 2;
}

const ID&
LadrunoAEMInterface3D::getExternalNodes(void)
{
  return connectedExternalNodes_;
}

Node**
LadrunoAEMInterface3D::getNodePtrs(void)
{
  return theNodes_;
}

int
LadrunoAEMInterface3D::getNumDOF(void)
{
  return 12;
}

void
LadrunoAEMInterface3D::buildInterfaceFromDomain(Domain* theDomain)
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
    opserr << "WARNING LadrunoAEMInterface3D " << this->getTag()
           << ": node " << connectedExternalNodes_(0) << " or "
           << connectedExternalNodes_(1) << " not found in domain\n";
    return;
  }

  const Vector& crdsI = theNodes_[0]->getCrds();
  const Vector& crdsJ = theNodes_[1]->getCrds();
  if (crdsI.Size() != 3 || crdsJ.Size() != 3) {
    opserr << "WARNING LadrunoAEMInterface3D " << this->getTag()
           << ": nodes must have ndm == 3 (got " << crdsI.Size() << ", " << crdsJ.Size() << ")\n";
    return;
  }

  const int ndfI = theNodes_[0]->getNumberDOF();
  const int ndfJ = theNodes_[1]->getNumberDOF();
  if (ndfI != 6 || ndfJ != 6) {
    opserr << "WARNING LadrunoAEMInterface3D " << this->getTag()
           << ": nodes must have ndf == 6 (got " << ndfI << ", " << ndfJ << ")\n";
    return;
  }

  const double ci[3] = {crdsI(0), crdsI(1), crdsI(2)};
  const double cj[3] = {crdsJ(0), crdsJ(1), crdsJ(2)};

  iface_ = LadrunoAEMKernel3D::makeRectFaceInterface3D(
      ci, cj, faceCenter_, n0_, t1_, width1_, width2_, n1_, n2_, mat_, overrideLength_);

  if (iface_.springs.empty() || !(iface_.effectiveLength > 1.0e-12)) {
    opserr << "WARNING LadrunoAEMInterface3D " << this->getTag()
           << ": degenerate 3D face basis or spring grid\n";
    return;
  }

  if (mat_.kind == LadrunoAEMKernel3D::MAT3D_GF_TENSILE) {
    double lMax = 0.0;
    if (!LadrunoAEMKernel3D::checkSnapBackGuard(
            iface_.effectiveLength, mat_.E, mat_.ft, mat_.Gf, &lMax)) {
      opserr << "WARNING LadrunoAEMInterface3D " << this->getTag()
             << ": snap-back violation (L=" << iface_.effectiveLength
             << " >= 2*E*G_f/ft^2=" << lMax << "); refine block size\n";
      return;
    }
  }

  // Compute initial elastic tangent Ki_ once at zero displacement / identity orientation.
  LadrunoAEMKernel3D::Interface3DData elasticIface = iface_;
  elasticIface.mat.kind = LadrunoAEMKernel3D::MAT3D_ELASTIC;
  elasticIface.separated = false;
  const double zero3[3] = {0.0, 0.0, 0.0};
  const LadrunoAEMKernel3D::Versor qId = LadrunoAEMKernel3D::versorIdentity();
  double fTmp[12];
  double kTmp[144];
  LadrunoAEMKernel3D::interfaceResidualAndTangent3D(
      elasticIface, zero3, qId, zero3, qId, fTmp, kTmp, false, symmetrizeK_, true);
  for (int r = 0; r < 12; ++r) {
    for (int c = 0; c < 12; ++c) {
      Ki_(r, c) = kTmp[r * 12 + c];
    }
  }

  // Apply restored state if recvSelf ran before setDomain, else initialize from nodes.
  if (hasPendingState_) {
    iface_.separated = pendingSeparated_;
    if (pendingSpringStates_.size() == iface_.springs.size()) {
      for (size_t s = 0; s < iface_.springs.size(); ++s) {
        iface_.springs[s].state = pendingSpringStates_[s];
        iface_.springs[s].trial = pendingSpringStates_[s];
      }
    }
    qCommit_[0] = pendingQCommit_[0];
    qCommit_[1] = pendingQCommit_[1];
    qTrial_[0] = qCommit_[0];
    qTrial_[1] = qCommit_[1];
    for (int k = 0; k < 3; ++k) {
      alphaCommit_[0][k] = pendingAlphaCommit_[0][k];
      alphaCommit_[1][k] = pendingAlphaCommit_[1][k];
      alphaTrial_[0][k] = alphaCommit_[0][k];
      alphaTrial_[1][k] = alphaCommit_[1][k];
    }
    hasPendingState_ = false;
    pendingSpringStates_.clear();
  } else {
    const Vector& dispI = theNodes_[0]->getTrialDisp();
    const Vector& dispJ = theNodes_[1]->getTrialDisp();
    for (int k = 0; k < 3; ++k) {
      alphaCommit_[0][k] = dispI(k + 3);
      alphaCommit_[1][k] = dispJ(k + 3);
      alphaTrial_[0][k] = dispI(k + 3);
      alphaTrial_[1][k] = dispJ(k + 3);
    }
    qCommit_[0] = LadrunoAEMKernel3D::versorFromVec(alphaCommit_[0]);
    qCommit_[1] = LadrunoAEMKernel3D::versorFromVec(alphaCommit_[1]);
    qTrial_[0] = qCommit_[0];
    qTrial_[1] = qCommit_[1];
  }

  valid_ = true;
  this->update();
}

void
LadrunoAEMInterface3D::setDomain(Domain* theDomain)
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
LadrunoAEMInterface3D::commitState(void)
{
  int retVal = this->Element::commitState();
  if (retVal != 0) {
    return retVal;
  }

  if (valid_) {
    qCommit_[0] = qTrial_[0];
    qCommit_[1] = qTrial_[1];
    for (int k = 0; k < 3; ++k) {
      alphaCommit_[0][k] = alphaTrial_[0][k];
      alphaCommit_[1][k] = alphaTrial_[1][k];
    }
    const bool justSeparated = LadrunoAEMKernel3D::commitInterface3D(iface_);
    if (justSeparated) {
      this->update();
    }
  }
  return 0;
}

int
LadrunoAEMInterface3D::revertToLastCommit(void)
{
  qTrial_[0] = qCommit_[0];
  qTrial_[1] = qCommit_[1];
  for (int k = 0; k < 3; ++k) {
    alphaTrial_[0][k] = alphaCommit_[0][k];
    alphaTrial_[1][k] = alphaCommit_[1][k];
  }
  for (size_t s = 0; s < iface_.springs.size(); ++s) {
    iface_.springs[s].trial = iface_.springs[s].state;
  }
  return this->update();
}

int
LadrunoAEMInterface3D::revertToStart(void)
{
  int retVal = this->Element::revertToStart();
  if (retVal != 0) {
    return retVal;
  }
  qCommit_[0] = LadrunoAEMKernel3D::versorIdentity();
  qCommit_[1] = LadrunoAEMKernel3D::versorIdentity();
  qTrial_[0] = qCommit_[0];
  qTrial_[1] = qCommit_[1];
  for (int k = 0; k < 3; ++k) {
    alphaCommit_[0][k] = 0.0;
    alphaCommit_[1][k] = 0.0;
    alphaTrial_[0][k] = 0.0;
    alphaTrial_[1][k] = 0.0;
  }
  LadrunoAEMKernel3D::revertInterfaceToStart3D(iface_);
  return this->update();
}

int
LadrunoAEMInterface3D::update(void)
{
  if (!valid_ || theNodes_[0] == nullptr || theNodes_[1] == nullptr) {
    K_.Zero();
    P_.Zero();
    return 0;
  }

  const Vector& dispI = theNodes_[0]->getTrialDisp();
  const Vector& dispJ = theNodes_[1]->getTrialDisp();
  if (dispI.Size() != 6 || dispJ.Size() != 6) {
    return -1;
  }

  // Incremental spatial spins since last trial evaluation (matches CorotCrdTransf3d).
  double dThI[3];
  double dThJ[3];
  for (int k = 0; k < 3; ++k) {
    dThI[k] = dispI(k + 3) - alphaTrial_[0][k];
    dThJ[k] = dispJ(k + 3) - alphaTrial_[1][k];
    alphaTrial_[0][k] = dispI(k + 3);
    alphaTrial_[1][k] = dispJ(k + 3);
  }

  if (LadrunoAEMKernel3D::dot3(dThI, dThI) > 0.0) {
    qTrial_[0] = LadrunoAEMKernel3D::versorNormalize(
        LadrunoAEMKernel3D::versorMul(
            LadrunoAEMKernel3D::versorFromVec(dThI), qTrial_[0]));
  }
  if (LadrunoAEMKernel3D::dot3(dThJ, dThJ) > 0.0) {
    qTrial_[1] = LadrunoAEMKernel3D::versorNormalize(
        LadrunoAEMKernel3D::versorMul(
            LadrunoAEMKernel3D::versorFromVec(dThJ), qTrial_[1]));
  }

  const double ui[3] = {dispI(0), dispI(1), dispI(2)};
  const double uj[3] = {dispJ(0), dispJ(1), dispJ(2)};

  double fOut[12];
  double kOut[144];
  LadrunoAEMKernel3D::interfaceResidualAndTangent3D(
      iface_,
      ui,
      qTrial_[0],
      uj,
      qTrial_[1],
      fOut,
      kOut,
      includeKg_,
      symmetrizeK_,
      true);

  for (int r = 0; r < 12; ++r) {
    P_(r) = fOut[r];
    for (int c = 0; c < 12; ++c) {
      K_(r, c) = kOut[r * 12 + c];
    }
  }
  return 0;
}

const Matrix&
LadrunoAEMInterface3D::getTangentStiff(void)
{
  return K_;
}

const Matrix&
LadrunoAEMInterface3D::getInitialStiff(void)
{
  return Ki_;
}

const Matrix&
LadrunoAEMInterface3D::getMass(void)
{
  return M0_;
}

void
LadrunoAEMInterface3D::zeroLoad(void)
{
}

int
LadrunoAEMInterface3D::addLoad(ElementalLoad* /*theLoad*/, double /*loadFactor*/)
{
  opserr << "LadrunoAEMInterface3D::addLoad - elemental loads not supported on interface element "
         << this->getTag() << "\n";
  return -1;
}

int
LadrunoAEMInterface3D::addInertiaLoadToUnbalance(const Vector& /*accel*/)
{
  return 0;
}

const Vector&
LadrunoAEMInterface3D::getResistingForce(void)
{
  return P_;
}

const Vector&
LadrunoAEMInterface3D::getResistingForceIncInertia(void)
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
LadrunoAEMInterface3D::computeMaxCrackWidth(void) const
{
  if (!valid_ || theNodes_[0] == nullptr || theNodes_[1] == nullptr) {
    return 0.0;
  }

  const Vector& dispI = theNodes_[0]->getTrialDisp();
  const Vector& dispJ = theNodes_[1]->getTrialDisp();
  if (dispI.Size() != 6 || dispJ.Size() != 6) {
    return 0.0;
  }

  double Ri[9];
  double Rj[9];
  LadrunoAEMKernel3D::matrixFromVersor(qTrial_[0], Ri);
  LadrunoAEMKernel3D::matrixFromVersor(qTrial_[1], Rj);

  double Rij[9];
  LadrunoAEMKernel3D::mat3TMul(Ri, Rj, Rij);
  double thetaIj[3];
  LadrunoAEMKernel3D::logSO3(Rij, thetaIj);
  const double halfTheta[3] = {
      0.5 * thetaIj[0], 0.5 * thetaIj[1], 0.5 * thetaIj[2]};
  double Rhalf[9];
  LadrunoAEMKernel3D::expSO3(halfTheta, Rhalf);
  double Rmid[9];
  LadrunoAEMKernel3D::mat3Mul(Ri, Rhalf, Rmid);
  double Qmid[9];
  LadrunoAEMKernel3D::mat3Mul(Rmid, iface_.R0, Qmid);

  const double nMid[3] = {Qmid[0], Qmid[3], Qmid[6]};
  const double du[3] = {
      dispJ(0) - dispI(0), dispJ(1) - dispI(1), dispJ(2) - dispI(2)};

  double maxOpen = 0.0;
  for (size_t s = 0; s < iface_.springs.size(); ++s) {
    const LadrunoAEMKernel3D::Spring3D& sp = iface_.springs[s];
    double r1[3];
    double r2[3];
    LadrunoAEMKernel3D::mat3Vec(Ri, sp.r1_0, r1);
    LadrunoAEMKernel3D::mat3Vec(Rj, sp.r2_0, r2);
    const double dp[3] = {
        du[0] + (r2[0] - sp.r2_0[0]) - (r1[0] - sp.r1_0[0]),
        du[1] + (r2[1] - sp.r2_0[1]) - (r1[1] - sp.r1_0[1]),
        du[2] + (r2[2] - sp.r2_0[2]) - (r1[2] - sp.r1_0[2])};
    const double dn = LadrunoAEMKernel3D::dot3(nMid, dp);
    if (dn > maxOpen) {
      maxOpen = dn;
    }
  }
  return maxOpen;
}

int
LadrunoAEMInterface3D::sendSelf(int commitTag, Channel& theChannel)
{
  const int dbTag = this->getDbTag();
  const int nSprings = n1_ * n2_;
  const int stateFlag =
      (valid_ && static_cast<int>(iface_.springs.size()) == nSprings)
          ? (iface_.separated ? 2 : 1)
          : 0;

  ID idata(9);
  idata(0) = this->getTag();
  idata(1) = connectedExternalNodes_(0);
  idata(2) = connectedExternalNodes_(1);
  idata(3) = n1_;
  idata(4) = n2_;
  idata(5) = mat_.kind;
  idata(6) = includeKg_ ? 1 : 0;
  idata(7) = symmetrizeK_ ? 1 : 0;
  idata(8) = stateFlag;

  if (theChannel.sendID(dbTag, commitTag, idata) < 0) {
    opserr << "LadrunoAEMInterface3D::sendSelf - failed to send ID\n";
    return -1;
  }

  Vector ddata(18);
  ddata(0) = faceCenter_[0];
  ddata(1) = faceCenter_[1];
  ddata(2) = faceCenter_[2];
  ddata(3) = n0_[0];
  ddata(4) = n0_[1];
  ddata(5) = n0_[2];
  ddata(6) = t1_[0];
  ddata(7) = t1_[1];
  ddata(8) = t1_[2];
  ddata(9) = width1_;
  ddata(10) = width2_;
  ddata(11) = overrideLength_;
  ddata(12) = mat_.E;
  ddata(13) = mat_.G;
  ddata(14) = mat_.ft;
  ddata(15) = mat_.Gf;
  ddata(16) = mat_.resShearMin;
  ddata(17) = mat_.sepJump;

  if (theChannel.sendVector(dbTag, commitTag, ddata) < 0) {
    opserr << "LadrunoAEMInterface3D::sendSelf - failed to send parameters\n";
    return -1;
  }

  if (stateFlag > 0) {
    Vector rotState(14);
    rotState(0) = qCommit_[0].w;
    rotState(1) = qCommit_[0].x;
    rotState(2) = qCommit_[0].y;
    rotState(3) = qCommit_[0].z;
    rotState(4) = qCommit_[1].w;
    rotState(5) = qCommit_[1].x;
    rotState(6) = qCommit_[1].y;
    rotState(7) = qCommit_[1].z;
    rotState(8) = alphaCommit_[0][0];
    rotState(9) = alphaCommit_[0][1];
    rotState(10) = alphaCommit_[0][2];
    rotState(11) = alphaCommit_[1][0];
    rotState(12) = alphaCommit_[1][1];
    rotState(13) = alphaCommit_[1][2];
    if (theChannel.sendVector(dbTag, commitTag, rotState) < 0) {
      opserr << "LadrunoAEMInterface3D::sendSelf - failed to send SO(3) state\n";
      return -1;
    }

    Vector sState(nSprings * 3);
    for (int s = 0; s < nSprings; ++s) {
      const LadrunoAEMKernel3D::Spring3DState& st =
          iface_.springs[static_cast<size_t>(s)].state;
      sState(3 * s + 0) = st.w_max;
      sState(3 * s + 1) = st.cracked ? 1.0 : 0.0;
      sState(3 * s + 2) = st.cut ? 1.0 : 0.0;
    }
    if (theChannel.sendVector(dbTag, commitTag, sState) < 0) {
      opserr << "LadrunoAEMInterface3D::sendSelf - failed to send spring state\n";
      return -1;
    }
  }

  return 0;
}

int
LadrunoAEMInterface3D::recvSelf(
    int commitTag, Channel& theChannel, FEM_ObjectBroker& /*theBroker*/)
{
  const int dbTag = this->getDbTag();

  ID idata(9);
  if (theChannel.recvID(dbTag, commitTag, idata) < 0) {
    opserr << "LadrunoAEMInterface3D::recvSelf - failed to receive ID\n";
    return -1;
  }

  this->setTag(idata(0));
  connectedExternalNodes_(0) = idata(1);
  connectedExternalNodes_(1) = idata(2);
  n1_ = idata(3);
  n2_ = idata(4);
  mat_.kind = idata(5);
  includeKg_ = (idata(6) != 0);
  symmetrizeK_ = (idata(7) != 0);
  const int stateFlag = idata(8);

  Vector ddata(18);
  if (theChannel.recvVector(dbTag, commitTag, ddata) < 0) {
    opserr << "LadrunoAEMInterface3D::recvSelf - failed to receive parameters\n";
    return -1;
  }

  faceCenter_[0] = ddata(0);
  faceCenter_[1] = ddata(1);
  faceCenter_[2] = ddata(2);
  n0_[0] = ddata(3);
  n0_[1] = ddata(4);
  n0_[2] = ddata(5);
  t1_[0] = ddata(6);
  t1_[1] = ddata(7);
  t1_[2] = ddata(8);
  width1_ = ddata(9);
  width2_ = ddata(10);
  overrideLength_ = ddata(11);
  mat_.E = ddata(12);
  mat_.G = ddata(13);
  mat_.ft = ddata(14);
  mat_.Gf = ddata(15);
  mat_.resShearMin = ddata(16);
  mat_.sepJump = ddata(17);

  hasPendingState_ = false;
  pendingSeparated_ = false;
  pendingSpringStates_.clear();

  const int nSprings = n1_ * n2_;
  if (stateFlag > 0 && nSprings > 0) {
    Vector rotState(14);
    if (theChannel.recvVector(dbTag, commitTag, rotState) < 0) {
      opserr << "LadrunoAEMInterface3D::recvSelf - failed to receive SO(3) state\n";
      return -1;
    }
    pendingQCommit_[0] = LadrunoAEMKernel3D::versorNormalize(
        LadrunoAEMKernel3D::Versor{rotState(0), rotState(1), rotState(2), rotState(3)});
    pendingQCommit_[1] = LadrunoAEMKernel3D::versorNormalize(
        LadrunoAEMKernel3D::Versor{rotState(4), rotState(5), rotState(6), rotState(7)});
    pendingAlphaCommit_[0][0] = rotState(8);
    pendingAlphaCommit_[0][1] = rotState(9);
    pendingAlphaCommit_[0][2] = rotState(10);
    pendingAlphaCommit_[1][0] = rotState(11);
    pendingAlphaCommit_[1][1] = rotState(12);
    pendingAlphaCommit_[1][2] = rotState(13);

    Vector sState(nSprings * 3);
    if (theChannel.recvVector(dbTag, commitTag, sState) < 0) {
      opserr << "LadrunoAEMInterface3D::recvSelf - failed to receive spring state\n";
      return -1;
    }
    pendingSpringStates_.resize(static_cast<size_t>(nSprings));
    for (int s = 0; s < nSprings; ++s) {
      LadrunoAEMKernel3D::Spring3DState& st =
          pendingSpringStates_[static_cast<size_t>(s)];
      st.w_max = sState(3 * s + 0);
      st.cracked = (sState(3 * s + 1) != 0.0);
      st.cut = (sState(3 * s + 2) != 0.0);
    }

    hasPendingState_ = true;
    pendingSeparated_ = (stateFlag == 2);
  }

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
LadrunoAEMInterface3D::Print(OPS_Stream& s, int flag)
{
  if (flag == OPS_PRINT_CURRENTSTATE || flag == 0) {
    s << "LadrunoAEMInterface3D, tag: " << this->getTag() << "\n";
    s << "  Connected Nodes: " << connectedExternalNodes_(0) << " "
      << connectedExternalNodes_(1) << "\n";
    s << "  Face center: (" << faceCenter_[0] << ", " << faceCenter_[1]
      << ", " << faceCenter_[2] << "), size=" << width1_ << " x " << width2_
      << ", grid=" << n1_ << " x " << n2_ << "\n";
    s << "  Separated: " << (iface_.separated ? 1 : 0)
      << ", damage: " << LadrunoAEMKernel3D::interfaceDamageRatio3D(iface_) << "\n";
    s << "  Resisting Force: " << P_;
  }
}

Response*
LadrunoAEMInterface3D::setResponse(const char** argv, int argc, OPS_Stream& output)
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
    output.tag("ResponseType", "Fz_i");
    output.tag("ResponseType", "Mx_i");
    output.tag("ResponseType", "My_i");
    output.tag("ResponseType", "Mz_i");
    output.tag("ResponseType", "Fx_j");
    output.tag("ResponseType", "Fy_j");
    output.tag("ResponseType", "Fz_j");
    output.tag("ResponseType", "Mx_j");
    output.tag("ResponseType", "My_j");
    output.tag("ResponseType", "Mz_j");
    theResponse = new ElementResponse(this, 1, Vector(12));
  } else if (std::strcmp(argv[0], "damage") == 0) {
    output.tag("ResponseType", "damageRatio");
    theResponse = new ElementResponse(this, 2, Vector(1));
  } else if (std::strcmp(argv[0], "separated") == 0) {
    output.tag("ResponseType", "separated");
    theResponse = new ElementResponse(this, 3, Vector(1));
  } else if (std::strcmp(argv[0], "crackWidth") == 0) {
    output.tag("ResponseType", "crackWidth");
    theResponse = new ElementResponse(this, 4, Vector(1));
  } else if (std::strcmp(argv[0], "rotation") == 0) {
    output.tag("ResponseType", "thx_i");
    output.tag("ResponseType", "thy_i");
    output.tag("ResponseType", "thz_i");
    output.tag("ResponseType", "thx_j");
    output.tag("ResponseType", "thy_j");
    output.tag("ResponseType", "thz_j");
    theResponse = new ElementResponse(this, 5, Vector(6));
  }

  output.endTag();
  if (theResponse == nullptr) {
    return this->Element::setResponse(argv, argc, output);
  }
  return theResponse;
}

int
LadrunoAEMInterface3D::getResponse(int responseID, Information& eleInformation)
{
  if (responseID == 1) {
    return eleInformation.setVector(P_);
  }
  if (responseID == 2) {
    Vector v(1);
    v(0) = valid_ ? LadrunoAEMKernel3D::interfaceDamageRatio3D(iface_) : 0.0;
    return eleInformation.setVector(v);
  }
  if (responseID == 3) {
    Vector v(1);
    v(0) = (valid_ && iface_.separated) ? 1.0 : 0.0;
    return eleInformation.setVector(v);
  }
  if (responseID == 4) {
    Vector v(1);
    v(0) = this->computeMaxCrackWidth();
    return eleInformation.setVector(v);
  }
  if (responseID == 5) {
    double thI[3], thJ[3];
    LadrunoAEMKernel3D::vecFromVersor(qTrial_[0], thI);
    LadrunoAEMKernel3D::vecFromVersor(qTrial_[1], thJ);
    Vector v(6);
    v(0) = thI[0];
    v(1) = thI[1];
    v(2) = thI[2];
    v(3) = thJ[0];
    v(4) = thJ[1];
    v(5) = thJ[2];
    return eleInformation.setVector(v);
  }
  return -1;
}
