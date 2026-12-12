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

// Ladruno: OPS parser for LadrunoAEMInterface3D (Mode-A 3D SE(3) AEM interface).
//
//   element LadrunoAEMInterface3D tag iNode jNode
//       fcx fcy fcz nx ny nz t1x t1y t1z w1 w2 n1 n2
//       -E E -G G
//       [-concrete ft fc epsC0 epsCu tau0 mu resShear epsSep tSoftEps]
//       [-gf ft Gf] [-resShear factor] [-sepJump wSep] [-wSep wSep]
//       [-length L] [-noKg] [-symK] [-keepRebarOnSep]
//       [-rebar rx ry rz area ax ay az Es Gs fy fu hardening epsU wShear soften] ...

#include "LadrunoAEMInterface3D.h"

#include <Domain.h>
#include <Node.h>
#include <OPS_Globals.h>
#include <elementAPI.h>

#include <atomic>
#include <cmath>
#include <cstring>
#include <vector>

void* OPS_LadrunoAEMInterface3D(void)
{
  const int ndm = OPS_GetNDM();
  const int ndf = OPS_GetNDF();
  if (ndm != 3 || ndf != 6) {
    opserr << "WARNING LadrunoAEMInterface3D: requires model ndm == 3 and ndf == 6 (got ndm="
           << ndm << ", ndf=" << ndf << ")\n";
    return nullptr;
  }

  if (OPS_GetNumRemainingInputArgs() < 16) {
    opserr << "WARNING LadrunoAEMInterface3D: insufficient args\n"
           << "Want: element LadrunoAEMInterface3D tag iNode jNode "
           << "fcx fcy fcz nx ny nz t1x t1y t1z w1 w2 n1 n2 "
           << "-E E -G G [-concrete ft fc epsC0 epsCu tau0 mu resShear epsSep tSoftEps] "
           << "[-gf ft Gf] [-resShear f] [-sepJump wSep] [-wSep wSep] "
           << "[-length L] [-noKg] [-symK] [-keepRebarOnSep] "
           << "[-rebar rx ry rz area ax ay az Es Gs fy fu hardening epsU wShear soften]\n";
    return nullptr;
  }

  int idata[3];
  int num = 3;
  if (OPS_GetIntInput(&num, idata) < 0) {
    opserr << "WARNING LadrunoAEMInterface3D: invalid tag / iNode / jNode\n";
    return nullptr;
  }
  const int tag = idata[0];
  const int iNode = idata[1];
  const int jNode = idata[2];

  double gdata[11];
  num = 11;
  if (OPS_GetDoubleInput(&num, gdata) < 0) {
    opserr << "WARNING LadrunoAEMInterface3D " << tag
           << ": invalid faceCenter / n0 / t1 / w1 / w2\n";
    return nullptr;
  }
  const double faceCenter[3] = {gdata[0], gdata[1], gdata[2]};
  const double n0[3] = {gdata[3], gdata[4], gdata[5]};
  const double t1[3] = {gdata[6], gdata[7], gdata[8]};
  const double width1 = gdata[9];
  const double width2 = gdata[10];

  int grid[2];
  num = 2;
  if (OPS_GetIntInput(&num, grid) < 0) {
    opserr << "WARNING LadrunoAEMInterface3D " << tag << ": invalid n1 n2\n";
    return nullptr;
  }
  const int n1 = grid[0];
  const int n2 = grid[1];

  double R0Check[9];
  if (!LadrunoAEMKernel3D::buildFaceBasis3D(n0, t1, R0Check)) {
    opserr << "WARNING LadrunoAEMInterface3D " << tag
           << ": degenerate face normal n0 or tangent t1\n";
    return nullptr;
  }
  if (!(width1 > 0.0) || !(width2 > 0.0)) {
    opserr << "WARNING LadrunoAEMInterface3D " << tag
           << ": face widths w1, w2 must be > 0\n";
    return nullptr;
  }
  if (n1 < 1 || n2 < 1) {
    opserr << "WARNING LadrunoAEMInterface3D " << tag
           << ": spring grid n1, n2 must be >= 1\n";
    return nullptr;
  }

  LadrunoAEMKernel3D::MatrixMat3D mat;
  bool hasE = false;
  bool hasG = false;
  bool hasConcrete = false;
  bool hasGf = false;
  double gfFt = 0.0;
  double gfVal = 0.0;
  double overrideLength = 0.0;
  bool includeKg = true;
  bool symmetrizeK = false;
  bool cutRebarOnMatrixSep = true;
  std::vector<LadrunoAEMInterface3D::RebarInput3D> rebars;

  while (OPS_GetNumRemainingInputArgs() > 0) {
    const char* opt = OPS_GetString();
    if (opt == nullptr) {
      opserr << "WARNING LadrunoAEMInterface3D " << tag
             << ": expected option flag\n";
      return nullptr;
    }

    if (std::strcmp(opt, "-E") == 0) {
      num = 1;
      if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetDoubleInput(&num, &mat.E) < 0) {
        opserr << "WARNING LadrunoAEMInterface3D " << tag << ": -E wants 1 value\n";
        return nullptr;
      }
      hasE = true;
    } else if (std::strcmp(opt, "-G") == 0) {
      num = 1;
      if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetDoubleInput(&num, &mat.G) < 0) {
        opserr << "WARNING LadrunoAEMInterface3D " << tag << ": -G wants 1 value\n";
        return nullptr;
      }
      hasG = true;
    } else if (std::strcmp(opt, "-concrete") == 0) {
      double cdata[9];
      num = 9;
      if (OPS_GetNumRemainingInputArgs() < 9 || OPS_GetDoubleInput(&num, cdata) < 0) {
        opserr << "WARNING LadrunoAEMInterface3D " << tag
               << ": -concrete wants 9 values "
               << "(ft fc epsC0 epsCu tau0 mu resShear epsSep tSoftEps)\n";
        return nullptr;
      }
      hasConcrete = true;
      mat.ft = cdata[0];
      mat.fc = cdata[1];
      mat.eps_c0 = cdata[2];
      mat.eps_cu = cdata[3];
      mat.tau0 = cdata[4];
      mat.mu = cdata[5];
      mat.res_shear_factor = cdata[6];
      mat.eps_sep = cdata[7];
      mat.tension_softening_eps = cdata[8];
      if (!(mat.ft >= 0.0) || !(mat.fc > 0.0) || !(mat.eps_c0 > 0.0) ||
          !(mat.eps_cu >= mat.eps_c0) || !(mat.tau0 >= 0.0) || !(mat.mu >= 0.0) ||
          !(mat.res_shear_factor >= 0.0) || !(mat.eps_sep > 0.0) ||
          !(mat.tension_softening_eps >= 0.0)) {
        opserr << "WARNING LadrunoAEMInterface3D " << tag
               << ": invalid -concrete parameter values\n";
        return nullptr;
      }
    } else if (std::strcmp(opt, "-gf") == 0) {
      double gfData[2];
      num = 2;
      if (OPS_GetNumRemainingInputArgs() < 2 || OPS_GetDoubleInput(&num, gfData) < 0) {
        opserr << "WARNING LadrunoAEMInterface3D " << tag
               << ": -gf wants 2 values (ft Gf)\n";
        return nullptr;
      }
      hasGf = true;
      gfFt = gfData[0];
      gfVal = gfData[1];
      if (!(gfFt > 0.0) || !(gfVal > 0.0)) {
        opserr << "WARNING LadrunoAEMInterface3D " << tag
               << ": -gf requires ft > 0 and Gf > 0\n";
        return nullptr;
      }
    } else if (std::strcmp(opt, "-resShear") == 0) {
      num = 1;
      if (OPS_GetNumRemainingInputArgs() < 1 ||
          OPS_GetDoubleInput(&num, &mat.resShearMin) < 0 ||
          !(mat.resShearMin >= 0.0 && mat.resShearMin <= 1.0)) {
        opserr << "WARNING LadrunoAEMInterface3D " << tag
               << ": -resShear requires value in [0, 1]\n";
        return nullptr;
      }
    } else if (std::strcmp(opt, "-sepJump") == 0 || std::strcmp(opt, "-wSep") == 0) {
      num = 1;
      double sepVal = 0.0;
      if (OPS_GetNumRemainingInputArgs() < 1 ||
          OPS_GetDoubleInput(&num, &sepVal) < 0 ||
          !(sepVal >= 0.0)) {
        opserr << "WARNING LadrunoAEMInterface3D " << tag
               << ": " << opt << " requires value >= 0\n";
        return nullptr;
      }
      mat.sepJump = sepVal;
      mat.w_sep = sepVal;
    } else if (std::strcmp(opt, "-length") == 0) {
      num = 1;
      if (OPS_GetNumRemainingInputArgs() < 1 ||
          OPS_GetDoubleInput(&num, &overrideLength) < 0 ||
          !(overrideLength > 0.0)) {
        opserr << "WARNING LadrunoAEMInterface3D " << tag
               << ": -length requires value > 0\n";
        return nullptr;
      }
    } else if (std::strcmp(opt, "-noKg") == 0) {
      includeKg = false;
    } else if (std::strcmp(opt, "-symK") == 0) {
      symmetrizeK = true;
    } else if (std::strcmp(opt, "-keepRebarOnSep") == 0) {
      cutRebarOnMatrixSep = false;
    } else if (std::strcmp(opt, "-rebar") == 0) {
      double rdata[15];
      num = 15;
      if (OPS_GetNumRemainingInputArgs() < 15 || OPS_GetDoubleInput(&num, rdata) < 0) {
        opserr << "WARNING LadrunoAEMInterface3D " << tag
               << ": -rebar wants 15 values "
               << "(rx ry rz area ax ay az Es Gs fy fu hardening epsU wShear soften)\n";
        return nullptr;
      }
      LadrunoAEMInterface3D::RebarInput3D rb;
      rb.pt[0] = rdata[0];
      rb.pt[1] = rdata[1];
      rb.pt[2] = rdata[2];
      rb.area = rdata[3];
      rb.axis[0] = rdata[4];
      rb.axis[1] = rdata[5];
      rb.axis[2] = rdata[6];
      rb.mat.Es = rdata[7];
      rb.mat.Gs = rdata[8];
      rb.mat.fy = rdata[9];
      rb.mat.fu = rdata[10];
      rb.mat.hardening = rdata[11];
      rb.mat.eps_u = rdata[12];
      rb.mat.shear_weight = rdata[13];
      rb.mat.softening_factor = rdata[14];
      const double axisLen = LadrunoAEMKernel3D::norm3(rb.axis);
      if (!(rb.area > 0.0) || !(axisLen > 1.0e-12) || !(rb.mat.Es > 0.0) ||
          !(rb.mat.Gs >= 0.0) || !(rb.mat.fy > 0.0) || !(rb.mat.fu > 0.0) ||
          !(rb.mat.hardening >= 0.0 && rb.mat.hardening < 1.0) ||
          !(rb.mat.eps_u > 0.0) || !(rb.mat.shear_weight >= 0.0) ||
          !(rb.mat.softening_factor >= 0.0)) {
        opserr << "WARNING LadrunoAEMInterface3D " << tag
               << ": invalid -rebar parameter values\n";
        return nullptr;
      }
      rebars.push_back(rb);
    } else {
      opserr << "WARNING LadrunoAEMInterface3D " << tag
             << ": unknown option '" << opt << "'\n";
      return nullptr;
    }
  }

  if (!hasE) {
    opserr << "WARNING LadrunoAEMInterface3D " << tag
           << ": missing required -E modulus\n";
    return nullptr;
  }
  if (!hasG) {
    opserr << "WARNING LadrunoAEMInterface3D " << tag
           << ": missing required -G shear modulus\n";
    return nullptr;
  }
  if (!(mat.E > 0.0) || !std::isfinite(mat.E)) {
    opserr << "WARNING LadrunoAEMInterface3D " << tag
           << ": E must be finite and > 0 (got " << mat.E << ")\n";
    return nullptr;
  }
  if (!(mat.G >= 0.0) || !std::isfinite(mat.G)) {
    opserr << "WARNING LadrunoAEMInterface3D " << tag
           << ": G must be finite and >= 0 (got " << mat.G << ")\n";
    return nullptr;
  }

  if (hasConcrete) {
    mat.kind = LadrunoAEMKernel3D::MAT3D_CONCRETE;
    if (hasGf) {
      mat.ft = gfFt;
      mat.Gf = gfVal;
    } else {
      static std::atomic<bool> warnedConcrete3DNoGf{false};
      if (!warnedConcrete3DNoGf.exchange(true)) {
        opserr << "NOTE LadrunoAEMInterface3D: -concrete without -gf uses block-size-dependent "
                  "strain softening; pass -gf ft Gf for mesh-objective fracture\n";
      }
    }
  } else if (hasGf) {
    mat.kind = LadrunoAEMKernel3D::MAT3D_GF_TENSILE;
    mat.ft = gfFt;
    mat.Gf = gfVal;
  } else {
    mat.kind = LadrunoAEMKernel3D::MAT3D_ELASTIC;
  }

  // Domain pre-checks: fail closed on already-rotated nodes (R3-8) and
  // Irwin / Bazant snap-back violation if effective length is determinable.
  Domain* theDomain = OPS_GetDomain();
  Node* nI = (theDomain != nullptr) ? theDomain->getNode(iNode) : nullptr;
  Node* nJ = (theDomain != nullptr) ? theDomain->getNode(jNode) : nullptr;
  if (nI != nullptr && nJ != nullptr) {
    const Vector& dI = nI->getTrialDisp();
    const Vector& dJ = nJ->getTrialDisp();
    if (dI.Size() == 6 && dJ.Size() == 6) {
      const double rotI = std::sqrt(dI(3) * dI(3) + dI(4) * dI(4) + dI(5) * dI(5));
      const double rotJ = std::sqrt(dJ(3) * dJ(3) + dJ(4) * dJ(4) + dJ(5) * dJ(5));
      if (rotI > 1.0e-12 || rotJ > 1.0e-12) {
        opserr << "WARNING LadrunoAEMInterface3D " << tag
               << ": cannot attach fresh 3D SE(3) interface mid-analysis to already-rotated "
                  "node(s) (|rotI|=" << rotI << ", |rotJ|=" << rotJ
               << "); additive nodal rotation DOFs are path-dependent on SO(3)\n";
        return nullptr;
      }
    }
  }

  const bool needsGfGuard =
      (mat.kind == LadrunoAEMKernel3D::MAT3D_GF_TENSILE) ||
      (mat.kind == LadrunoAEMKernel3D::MAT3D_CONCRETE && mat.Gf > 0.0);
  if (needsGfGuard) {
    double L = overrideLength;
    if (!(L > 0.0) && nI != nullptr && nJ != nullptr) {
      const Vector& ci = nI->getCrds();
      const Vector& cj = nJ->getCrds();
      if (ci.Size() == 3 && cj.Size() == 3) {
        const double dCent[3] = {cj(0) - ci(0), cj(1) - ci(1), cj(2) - ci(2)};
        const double nUnit[3] = {R0Check[0], R0Check[3], R0Check[6]};
        L = std::fabs(LadrunoAEMKernel3D::dot3(dCent, nUnit));
        if (!(L > 1.0e-12)) {
          L = LadrunoAEMKernel3D::norm3(dCent);
        }
      }
    }
    if (L > 0.0) {
      double lMax = 0.0;
      if (!LadrunoAEMKernel3D::checkSnapBackGuard(L, mat.E, mat.ft, mat.Gf, &lMax)) {
        opserr << "WARNING LadrunoAEMInterface3D " << tag
               << ": snap-back violation (L=" << L
               << " >= 2*E*G_f/ft^2=" << lMax << "); refine block size\n";
        return nullptr;
      }
    }
  }

  LadrunoAEMInterface3D* ele = new LadrunoAEMInterface3D(
      tag,
      iNode,
      jNode,
      faceCenter,
      n0,
      t1,
      width1,
      width2,
      n1,
      n2,
      mat,
      overrideLength,
      includeKg,
      symmetrizeK,
      cutRebarOnMatrixSep,
      rebars);
  if (ele == nullptr) {
    opserr << "WARNING LadrunoAEMInterface3D " << tag
           << ": out of memory creating element\n";
    return nullptr;
  }
  return ele;
}
