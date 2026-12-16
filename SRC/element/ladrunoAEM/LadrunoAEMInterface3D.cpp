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
    bool symmetrizeK,
    bool cutRebarOnMatrixSep,
    const std::vector<RebarInput3D>& rebars)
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
    cutRebarOnMatrixSep_(cutRebarOnMatrixSep),
    rebars_(rebars),
    iface_(),
    valid_(false),
    hasPendingState_(false),
    pendingSeparated_(false),
    pendingSpringStates_(),
    pendingRebarStates_(),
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
    cutRebarOnMatrixSep_(true),
    rebars_(),
    iface_(),
    valid_(false),
    hasPendingState_(false),
    pendingSeparated_(false),
    pendingSpringStates_(),
    pendingRebarStates_(),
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
  iface_.cut_rebar_on_matrix_sep = cutRebarOnMatrixSep_;

  if (iface_.springs.empty() || !(iface_.effectiveLength > 1.0e-12)) {
    opserr << "WARNING LadrunoAEMInterface3D " << this->getTag()
           << ": degenerate 3D face basis or spring grid\n";
    return;
  }

  const bool needsGfGuard =
      (mat_.kind == LadrunoAEMKernel3D::MAT3D_GF_TENSILE) ||
      (mat_.kind == LadrunoAEMKernel3D::MAT3D_CONCRETE && mat_.Gf > 0.0);
  if (needsGfGuard) {
    double lMax = 0.0;
    if (!LadrunoAEMKernel3D::checkSnapBackGuard(
            iface_.effectiveLength, mat_.E, mat_.ft, mat_.Gf, &lMax)) {
      opserr << "WARNING LadrunoAEMInterface3D " << this->getTag()
             << ": snap-back violation (L=" << iface_.effectiveLength
             << " >= 2*E*G_f/ft^2=" << lMax << "); refine block size\n";
      return;
    }
  }

  for (size_t r = 0; r < rebars_.size(); ++r) {
    const RebarInput3D& rb = rebars_[r];
    if (!LadrunoAEMKernel3D::addRebarSpring3D(
            iface_, ci, cj, rb.pt, rb.area, rb.axis, rb.mat)) {
      opserr << "WARNING LadrunoAEMInterface3D " << this->getTag()
             << ": invalid 3D rebar spring #" << static_cast<int>(r) << "\n";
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
    if (pendingRebarStates_.size() == iface_.rebars.size()) {
      for (size_t r = 0; r < iface_.rebars.size(); ++r) {
        iface_.rebars[r].state = pendingRebarStates_[r];
        iface_.rebars[r].trial = pendingRebarStates_[r];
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
    pendingRebarStates_.clear();
  } else {
    // R3-8: Additive nodal rotation DOFs cannot reconstruct a path-dependent SO(3)
    // versor if the node was already rotated along a non-commuting sequence.
    // Fail closed if a fresh element is attached to an already-rotated node.
    const Vector& dispI = theNodes_[0]->getTrialDisp();
    const Vector& dispJ = theNodes_[1]->getTrialDisp();
    const double rotNormI = std::sqrt(
        dispI(3) * dispI(3) + dispI(4) * dispI(4) + dispI(5) * dispI(5));
    const double rotNormJ = std::sqrt(
        dispJ(3) * dispJ(3) + dispJ(4) * dispJ(4) + dispJ(5) * dispJ(5));
    if (rotNormI > 1.0e-12 || rotNormJ > 1.0e-12) {
      opserr << "ERROR LadrunoAEMInterface3D " << this->getTag()
             << ": cannot attach fresh 3D SE(3) interface mid-analysis to already-rotated "
                "node(s) (|rotI|=" << rotNormI << ", |rotJ|=" << rotNormJ
             << "); additive nodal rotation DOFs are path-dependent on SO(3)\n";
      return;
    }
    for (int k = 0; k < 3; ++k) {
      alphaCommit_[0][k] = 0.0;
      alphaCommit_[1][k] = 0.0;
      alphaTrial_[0][k] = 0.0;
      alphaTrial_[1][k] = 0.0;
    }
    qCommit_[0] = LadrunoAEMKernel3D::versorIdentity();
    qCommit_[1] = LadrunoAEMKernel3D::versorIdentity();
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

  if (!valid_) {
    opserr << "ERROR LadrunoAEMInterface3D " << this->getTag()
           << "::commitState - element is not validly initialized\n";
    return -1;
  }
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
  LadrunoAEMKernel3D::revertInterfaceTrial3D(iface_);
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
    opserr << "ERROR LadrunoAEMInterface3D " << this->getTag()
           << "::update - element is not validly initialized (see prior setDomain error)\n";
    return -1;
  }

  const Vector& dispI = theNodes_[0]->getTrialDisp();
  const Vector& dispJ = theNodes_[1]->getTrialDisp();
  if (dispI.Size() != 6 || dispJ.Size() != 6) {
    return -1;
  }
  for (int k = 0; k < 6; ++k) {
    if (!std::isfinite(dispI(k)) || !std::isfinite(dispJ(k))) {
      opserr << "ERROR LadrunoAEMInterface3D " << this->getTag()
             << "::update - non-finite nodal displacement at DOF " << k << "\n";
      return -1;
    }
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
    if (!std::isfinite(fOut[r])) {
      opserr << "ERROR LadrunoAEMInterface3D " << this->getTag()
             << "::update - non-finite resisting force\n";
      return -1;
    }
    P_(r) = fOut[r];
    for (int c = 0; c < 12; ++c) {
      if (!std::isfinite(kOut[r * 12 + c])) {
        opserr << "ERROR LadrunoAEMInterface3D " << this->getTag()
               << "::update - non-finite tangent stiffness\n";
        return -1;
      }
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

  double maxCrack = 0.0;
  for (size_t s = 0; s < iface_.springs.size(); ++s) {
    const LadrunoAEMKernel3D::Spring3D& sp = iface_.springs[s];
    if (mat_.kind == LadrunoAEMKernel3D::MAT3D_ELASTIC) {
      continue;
    }
    if (!sp.trial.cracked && !sp.trial.cut && !iface_.separated) {
      continue;
    }
    double r1[3];
    double r2[3];
    LadrunoAEMKernel3D::mat3Vec(Ri, sp.r1_0, r1);
    LadrunoAEMKernel3D::mat3Vec(Rj, sp.r2_0, r2);
    const double dp[3] = {
        du[0] + (r2[0] - sp.r2_0[0]) - (r1[0] - sp.r1_0[0]),
        du[1] + (r2[1] - sp.r2_0[1]) - (r1[1] - sp.r1_0[1]),
        du[2] + (r2[2] - sp.r2_0[2]) - (r1[2] - sp.r1_0[2])};
    const double dn = LadrunoAEMKernel3D::dot3(nMid, dp);
    const double dnCr = (mat_.E > 0.0) ? (mat_.ft * sp.length / mat_.E) : 0.0;
    const double wOpen = dn - dnCr;
    if (wOpen > maxCrack) {
      maxCrack = wOpen;
    }
  }
  return maxCrack;
}

double
LadrunoAEMInterface3D::committedDamage(void) const
{
  if (!valid_) return 0.0;
  return LadrunoAEMKernel3D::interfaceDamageRatio3D(iface_);
}

double
LadrunoAEMInterface3D::committedCrackWidth(void) const
{
  if (!valid_ || theNodes_[0] == nullptr || theNodes_[1] == nullptr) return 0.0;
  const Vector& dispI = theNodes_[0]->getDisp();
  const Vector& dispJ = theNodes_[1]->getDisp();
  if (dispI.Size() < 3 || dispJ.Size() < 3) return 0.0;
  const double ui[3] = {dispI(0), dispI(1), dispI(2)};
  const double uj[3] = {dispJ(0), dispJ(1), dispJ(2)};
  return LadrunoAEMKernel3D::computeInterfaceCrackWidth3D(
      iface_, ui, qCommit_[0], uj, qCommit_[1]);
}

void
LadrunoAEMInterface3D::committedResultantForce(double fMid[6]) const
{
  for (int k = 0; k < 6; ++k) fMid[k] = 0.0;
  if (!valid_ || theNodes_[0] == nullptr || theNodes_[1] == nullptr) return;
  const Vector& dispI = theNodes_[0]->getDisp();
  const Vector& dispJ = theNodes_[1]->getDisp();
  if (dispI.Size() < 3 || dispJ.Size() < 3) return;
  const double ui[3] = {dispI(0), dispI(1), dispI(2)};
  const double uj[3] = {dispJ(0), dispJ(1), dispJ(2)};
  LadrunoAEMKernel3D::computeInterfaceResultantForce3D(
      iface_, ui, qCommit_[0], uj, qCommit_[1], fMid);
}

uint8_t
LadrunoAEMInterface3D::committedStateCode(void) const
{
  if (!valid_) return 0;
  return LadrunoAEMKernel3D::computeInterfaceStateCode3D(iface_);
}

void
LadrunoAEMInterface3D::committedRebarStates(
    std::vector<LadrunoAEMKernel3D::RebarDiag3D>& out) const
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
  const double ui[3] = {dispI(0), dispI(1), dispI(2)};
  const double uj[3] = {dispJ(0), dispJ(1), dispJ(2)};
  LadrunoAEMKernel3D::computeRebarStates3D(
      iface_, ui, qCommit_[0], uj, qCommit_[1], out);
}

int
LadrunoAEMInterface3D::sendSelf(int commitTag, Channel& theChannel)
{
  const int dbTag = this->getDbTag();
  const int nSprings = n1_ * n2_;
  const int nRebars = static_cast<int>(rebars_.size());
  const int stateFlag =
      (valid_ && static_cast<int>(iface_.springs.size()) == nSprings &&
       static_cast<int>(iface_.rebars.size()) == nRebars)
          ? (iface_.separated ? 2 : 1)
          : 0;

  ID idata(11);
  idata(0) = this->getTag();
  idata(1) = connectedExternalNodes_(0);
  idata(2) = connectedExternalNodes_(1);
  idata(3) = n1_;
  idata(4) = n2_;
  idata(5) = mat_.kind;
  idata(6) = includeKg_ ? 1 : 0;
  idata(7) = symmetrizeK_ ? 1 : 0;
  idata(8) = stateFlag;
  idata(9) = cutRebarOnMatrixSep_ ? 1 : 0;
  idata(10) = nRebars;

  if (theChannel.sendID(dbTag, commitTag, idata) < 0) {
    opserr << "LadrunoAEMInterface3D::sendSelf - failed to send ID\n";
    return -1;
  }

  // Pack all floating-point parameters and committed state into ONE Vector
  // so FileDatastore (which keys by (dbTag, commitTag, size)) can never clobber
  // same-sized sub-vectors (e.g., when nSprings == nRebars or == 3).
  const int payloadSize =
      27 + nRebars * 15 + ((stateFlag > 0) ? (14 + nSprings * 10 + nRebars * 9) : 0);
  Vector payload(payloadSize);
  int idx = 0;

  payload(idx++) = faceCenter_[0];
  payload(idx++) = faceCenter_[1];
  payload(idx++) = faceCenter_[2];
  payload(idx++) = n0_[0];
  payload(idx++) = n0_[1];
  payload(idx++) = n0_[2];
  payload(idx++) = t1_[0];
  payload(idx++) = t1_[1];
  payload(idx++) = t1_[2];
  payload(idx++) = width1_;
  payload(idx++) = width2_;
  payload(idx++) = overrideLength_;
  payload(idx++) = mat_.E;
  payload(idx++) = mat_.G;
  payload(idx++) = mat_.ft;
  payload(idx++) = mat_.Gf;
  payload(idx++) = mat_.resShearMin;
  payload(idx++) = mat_.sepJump;
  payload(idx++) = mat_.fc;
  payload(idx++) = mat_.eps_c0;
  payload(idx++) = mat_.eps_cu;
  payload(idx++) = mat_.tau0;
  payload(idx++) = mat_.mu;
  payload(idx++) = mat_.res_shear_factor;
  payload(idx++) = mat_.eps_sep;
  payload(idx++) = mat_.tension_softening_eps;
  payload(idx++) = mat_.w_sep;

  for (int r = 0; r < nRebars; ++r) {
    const RebarInput3D& rb = rebars_[static_cast<size_t>(r)];
    payload(idx++) = rb.pt[0];
    payload(idx++) = rb.pt[1];
    payload(idx++) = rb.pt[2];
    payload(idx++) = rb.area;
    payload(idx++) = rb.axis[0];
    payload(idx++) = rb.axis[1];
    payload(idx++) = rb.axis[2];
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
    payload(idx++) = qCommit_[0].w;
    payload(idx++) = qCommit_[0].x;
    payload(idx++) = qCommit_[0].y;
    payload(idx++) = qCommit_[0].z;
    payload(idx++) = qCommit_[1].w;
    payload(idx++) = qCommit_[1].x;
    payload(idx++) = qCommit_[1].y;
    payload(idx++) = qCommit_[1].z;
    payload(idx++) = alphaCommit_[0][0];
    payload(idx++) = alphaCommit_[0][1];
    payload(idx++) = alphaCommit_[0][2];
    payload(idx++) = alphaCommit_[1][0];
    payload(idx++) = alphaCommit_[1][1];
    payload(idx++) = alphaCommit_[1][2];

    for (int s = 0; s < nSprings; ++s) {
      const LadrunoAEMKernel3D::Spring3DState& st =
          iface_.springs[static_cast<size_t>(s)].state;
      payload(idx++) = st.w_max;
      payload(idx++) = st.eps_max_t;
      payload(idx++) = st.eps_max_c;
      payload(idx++) = st.eps_p_c;
      payload(idx++) = st.eps_cut_c;
      payload(idx++) = st.sig_c;
      payload(idx++) = st.tau1_c;
      payload(idx++) = st.tau2_c;
      payload(idx++) = st.cracked ? 1.0 : 0.0;
      payload(idx++) = st.cut ? 1.0 : 0.0;
    }

    for (int r = 0; r < nRebars; ++r) {
      const LadrunoAEMKernel3D::RebarSpring3DState& st =
          iface_.rebars[static_cast<size_t>(r)].state;
      payload(idx++) = st.cut ? 1.0 : 0.0;
      payload(idx++) = st.eps_p;
      payload(idx++) = st.alpha_back;
      payload(idx++) = st.sig_c;
      payload(idx++) = st.tau1_c;
      payload(idx++) = st.tau2_c;
      payload(idx++) = st.soften_rem;
      payload(idx++) = st.eps_cut;
      payload(idx++) = st.eps_max_cut;
    }
  }

  if (theChannel.sendVector(dbTag, commitTag, payload) < 0) {
    opserr << "LadrunoAEMInterface3D::sendSelf - failed to send payload\n";
    return -1;
  }

  return 0;
}

int
LadrunoAEMInterface3D::recvSelf(
    int commitTag, Channel& theChannel, FEM_ObjectBroker& /*theBroker*/)
{
  const int dbTag = this->getDbTag();

  ID idata(11);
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
  cutRebarOnMatrixSep_ = (idata(9) != 0);
  const int nRebars = idata(10);

  if (n1_ < 0 || n2_ < 0 || nRebars < 0) {
    opserr << "LadrunoAEMInterface3D::recvSelf - negative spring/rebar count\n";
    return -1;
  }

  const int nSprings = n1_ * n2_;
  const bool hasState = (stateFlag > 0 && nSprings > 0);
  const int payloadSize =
      27 + nRebars * 15 + (hasState ? (14 + nSprings * 10 + nRebars * 9) : 0);
  Vector payload(payloadSize);
  if (theChannel.recvVector(dbTag, commitTag, payload) < 0) {
    opserr << "LadrunoAEMInterface3D::recvSelf - failed to receive payload\n";
    return -1;
  }

  int idx = 0;
  faceCenter_[0] = payload(idx++);
  faceCenter_[1] = payload(idx++);
  faceCenter_[2] = payload(idx++);
  n0_[0] = payload(idx++);
  n0_[1] = payload(idx++);
  n0_[2] = payload(idx++);
  t1_[0] = payload(idx++);
  t1_[1] = payload(idx++);
  t1_[2] = payload(idx++);
  width1_ = payload(idx++);
  width2_ = payload(idx++);
  overrideLength_ = payload(idx++);
  mat_.E = payload(idx++);
  mat_.G = payload(idx++);
  mat_.ft = payload(idx++);
  mat_.Gf = payload(idx++);
  mat_.resShearMin = payload(idx++);
  mat_.sepJump = payload(idx++);
  mat_.fc = payload(idx++);
  mat_.eps_c0 = payload(idx++);
  mat_.eps_cu = payload(idx++);
  mat_.tau0 = payload(idx++);
  mat_.mu = payload(idx++);
  mat_.res_shear_factor = payload(idx++);
  mat_.eps_sep = payload(idx++);
  mat_.tension_softening_eps = payload(idx++);
  mat_.w_sep = payload(idx++);

  rebars_.clear();
  if (nRebars > 0) {
    rebars_.resize(static_cast<size_t>(nRebars));
    for (int r = 0; r < nRebars; ++r) {
      RebarInput3D& rb = rebars_[static_cast<size_t>(r)];
      rb.pt[0] = payload(idx++);
      rb.pt[1] = payload(idx++);
      rb.pt[2] = payload(idx++);
      rb.area = payload(idx++);
      rb.axis[0] = payload(idx++);
      rb.axis[1] = payload(idx++);
      rb.axis[2] = payload(idx++);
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
  pendingSpringStates_.clear();
  pendingRebarStates_.clear();

  if (hasState) {
    const double qw0 = payload(idx++);
    const double qx0 = payload(idx++);
    const double qy0 = payload(idx++);
    const double qz0 = payload(idx++);
    const double qw1 = payload(idx++);
    const double qx1 = payload(idx++);
    const double qy1 = payload(idx++);
    const double qz1 = payload(idx++);
    pendingQCommit_[0] = LadrunoAEMKernel3D::versorNormalize(
        LadrunoAEMKernel3D::Versor{qw0, qx0, qy0, qz0});
    pendingQCommit_[1] = LadrunoAEMKernel3D::versorNormalize(
        LadrunoAEMKernel3D::Versor{qw1, qx1, qy1, qz1});
    pendingAlphaCommit_[0][0] = payload(idx++);
    pendingAlphaCommit_[0][1] = payload(idx++);
    pendingAlphaCommit_[0][2] = payload(idx++);
    pendingAlphaCommit_[1][0] = payload(idx++);
    pendingAlphaCommit_[1][1] = payload(idx++);
    pendingAlphaCommit_[1][2] = payload(idx++);

    pendingSpringStates_.resize(static_cast<size_t>(nSprings));
    for (int s = 0; s < nSprings; ++s) {
      LadrunoAEMKernel3D::Spring3DState& st =
          pendingSpringStates_[static_cast<size_t>(s)];
      st.w_max = payload(idx++);
      st.eps_max_t = payload(idx++);
      st.eps_max_c = payload(idx++);
      st.eps_p_c = payload(idx++);
      st.eps_cut_c = payload(idx++);
      st.sig_c = payload(idx++);
      st.tau1_c = payload(idx++);
      st.tau2_c = payload(idx++);
      st.cracked = (payload(idx++) != 0.0);
      st.cut = (payload(idx++) != 0.0);
    }

    if (nRebars > 0) {
      pendingRebarStates_.resize(static_cast<size_t>(nRebars));
      for (int r = 0; r < nRebars; ++r) {
        LadrunoAEMKernel3D::RebarSpring3DState& st =
            pendingRebarStates_[static_cast<size_t>(r)];
        st.cut = (payload(idx++) != 0.0);
        st.eps_p = payload(idx++);
        st.alpha_back = payload(idx++);
        st.sig_c = payload(idx++);
        st.tau1_c = payload(idx++);
        st.tau2_c = payload(idx++);
        st.soften_rem = payload(idx++);
        st.eps_cut = payload(idx++);
        st.eps_max_cut = payload(idx++);
      }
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
  return this->Element::getResponse(responseID, eleInformation);
}
