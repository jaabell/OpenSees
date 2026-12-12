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
//       [-E E] [-G G]
//       [-gf ft Gf] [-resShear factor] [-sepJump wSep]
//       [-length L] [-noKg] [-symK]

#include "LadrunoAEMInterface3D.h"

#include <Domain.h>
#include <Node.h>
#include <OPS_Globals.h>
#include <elementAPI.h>

#include <cmath>
#include <cstring>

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
           << "[-E E] [-G G] [-gf ft Gf] [-resShear f] [-sepJump wSep] "
           << "[-length L] [-noKg] [-symK]\n";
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
  double overrideLength = 0.0;
  bool includeKg = true;
  bool symmetrizeK = false;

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
    } else if (std::strcmp(opt, "-G") == 0) {
      num = 1;
      if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetDoubleInput(&num, &mat.G) < 0) {
        opserr << "WARNING LadrunoAEMInterface3D " << tag << ": -G wants 1 value\n";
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
      mat.kind = LadrunoAEMKernel3D::MAT3D_GF_TENSILE;
      mat.ft = gfData[0];
      mat.Gf = gfData[1];
      if (!(mat.ft > 0.0) || !(mat.Gf > 0.0)) {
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
    } else if (std::strcmp(opt, "-sepJump") == 0) {
      num = 1;
      if (OPS_GetNumRemainingInputArgs() < 1 ||
          OPS_GetDoubleInput(&num, &mat.sepJump) < 0 ||
          !(mat.sepJump >= 0.0)) {
        opserr << "WARNING LadrunoAEMInterface3D " << tag
               << ": -sepJump requires value >= 0\n";
        return nullptr;
      }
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
    } else {
      opserr << "WARNING LadrunoAEMInterface3D " << tag
             << ": unknown option '" << opt << "'\n";
      return nullptr;
    }
  }

  if (!(mat.E > 0.0)) {
    opserr << "WARNING LadrunoAEMInterface3D " << tag
           << ": E must be > 0 (got " << mat.E << ")\n";
    return nullptr;
  }
  if (!(mat.G >= 0.0)) {
    opserr << "WARNING LadrunoAEMInterface3D " << tag
           << ": G must be >= 0 (got " << mat.G << ")\n";
    return nullptr;
  }

  // Fail closed immediately on Irwin / Bazant snap-back violation if effective
  // length is already determinable from -length or domain nodes.
  if (mat.kind == LadrunoAEMKernel3D::MAT3D_GF_TENSILE) {
    double L = overrideLength;
    if (!(L > 0.0)) {
      Domain* theDomain = OPS_GetDomain();
      if (theDomain != nullptr) {
        Node* nI = theDomain->getNode(iNode);
        Node* nJ = theDomain->getNode(jNode);
        if (nI != nullptr && nJ != nullptr) {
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
      symmetrizeK);
  if (ele == nullptr) {
    opserr << "WARNING LadrunoAEMInterface3D " << tag
           << ": out of memory creating element\n";
    return nullptr;
  }
  return ele;
}
