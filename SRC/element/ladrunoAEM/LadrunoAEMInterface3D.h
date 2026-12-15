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
//
// Connects two 3D 6-DOF rigid-block centroid nodes
//   [ux_i, uy_i, uz_i, rx_i, ry_i, rz_i, ux_j, uy_j, uz_j, rx_j, ry_j, rz_j]
// across a shared rectangular interface face discretized into an n1 x n2
// spring grid evaluated in the exact SO(3) geodesic mid-plane frame
// (LadrunoAEMKernel3D.h, ADR 0004).
//
// Finite 3D rotations are tracked multiplicatively via unit versors
// qTrial_[2] / qCommit_[2] updated from incremental spatial spins
// dTheta_a = disp_a(3..5) - alphaTrial_[a], avoiding Euler-angle gimbal lock.
// Mass lives on the rigid-block Nodes; this element contributes zero mass.

#ifndef LadrunoAEMInterface3D_h
#define LadrunoAEMInterface3D_h

#include <Element.h>
#include <ID.h>
#include <Matrix.h>
#include <Vector.h>
#include <vector>

#include "LadrunoAEMKernel3D.h"

class Node;
class Domain;
class Channel;
class FEM_ObjectBroker;
class Response;
class Information;
class ElementalLoad;

class LadrunoAEMInterface3D : public Element
{
 public:
  struct RebarInput3D {
    double pt[3] = {0.0, 0.0, 0.0};
    double area = 0.0;
    double axis[3] = {1.0, 0.0, 0.0};
    LadrunoAEMKernel3D::RebarMat3D mat;
  };

  LadrunoAEMInterface3D(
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
      bool cutRebarOnMatrixSep = true,
      const std::vector<RebarInput3D>& rebars = std::vector<RebarInput3D>());
  LadrunoAEMInterface3D();
  ~LadrunoAEMInterface3D();

  const char* getClassType(void) const { return "LadrunoAEMInterface3D"; }

  // domain & connectivity
  int getNumExternalNodes(void) const;
  const ID& getExternalNodes(void);
  Node** getNodePtrs(void);
  int getNumDOF(void);
  void setDomain(Domain* theDomain);

  // state management
  int commitState(void);
  int revertToLastCommit(void);
  int revertToStart(void);
  int update(void);
  void onActivate(void) override {}
  void onDeactivate(void) override {}

  // stiffness, mass & residual
  const Matrix& getTangentStiff(void);
  const Matrix& getInitialStiff(void);
  const Matrix& getMass(void);

  void zeroLoad(void);
  int addLoad(ElementalLoad* theLoad, double loadFactor);
  int addInertiaLoadToUnbalance(const Vector& accel);

  const Vector& getResistingForce(void);
  const Vector& getResistingForceIncInertia(void);

  // serialization
  int sendSelf(int commitTag, Channel& theChannel);
  int recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker& theBroker);

  // output & recorders
  void Print(OPS_Stream& s, int flag = 0);
  Response* setResponse(const char** argv, int argc, OPS_Stream& output);
  int getResponse(int responseID, Information& eleInformation);

  // read-only diagnostics for Domain-native Contract 2 minor-4 LadrunoRecorder
  const LadrunoAEMKernel3D::Interface3DData& ifaceData(void) const { return iface_; }
  const double* faceQuad0(void) const { return iface_.faceQuad0; }
  int numSprings(void) const { return static_cast<int>(iface_.springs.size()); }
  const std::vector<RebarInput3D>& rebarInputs(void) const { return rebars_; }
  const LadrunoAEMKernel3D::Versor& qCommit(int side) const { return qCommit_[side]; }
  bool isValid(void) const { return valid_; }
  double committedDamage(void) const;
  bool committedSeparated(void) const { return iface_.separated; }
  double committedCrackWidth(void) const;
  void committedResultantForce(double fMid[6]) const;
  uint8_t committedStateCode(void) const;
  void committedRebarStates(std::vector<LadrunoAEMKernel3D::RebarDiag3D>& out) const;

 private:
  void buildInterfaceFromDomain(Domain* theDomain);
  double computeMaxCrackWidth(void) const;

  ID connectedExternalNodes_;
  Node* theNodes_[2];

  // construction inputs (serialized in sendSelf / recvSelf)
  double faceCenter_[3];
  double n0_[3];
  double t1_[3];
  double width1_;
  double width2_;
  int n1_;
  int n2_;
  LadrunoAEMKernel3D::MatrixMat3D mat_;
  double overrideLength_;
  bool includeKg_;
  bool symmetrizeK_;
  bool cutRebarOnMatrixSep_;
  std::vector<RebarInput3D> rebars_;

  // multiplicative SO(3) nodal orientation tracking
  LadrunoAEMKernel3D::Versor qCommit_[2];
  LadrunoAEMKernel3D::Versor qTrial_[2];
  double alphaCommit_[2][3];
  double alphaTrial_[2][3];

  // kernel state
  LadrunoAEMKernel3D::Interface3DData iface_;
  bool valid_;

  // pending restored state when recvSelf runs before setDomain
  bool hasPendingState_;
  bool pendingSeparated_;
  LadrunoAEMKernel3D::Versor pendingQCommit_[2];
  double pendingAlphaCommit_[2][3];
  std::vector<LadrunoAEMKernel3D::Spring3DState> pendingSpringStates_;
  std::vector<LadrunoAEMKernel3D::RebarSpring3DState> pendingRebarStates_;

  // per-instance matrices & force vectors (12 DOF, no shared statics)
  Matrix K_;
  Matrix Ki_;
  Matrix M0_;
  Vector P_;
  Vector Pinc_;
};

#endif  // LadrunoAEMInterface3D_h
