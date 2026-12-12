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

// Ladruno: OPS parser for LadrunoAEMInterface2D (Mode-A 2D AEM spring-interface element).
//
//   element LadrunoAEMInterface2D tag iNode jNode p0x p0y p1x p1y thickness nSprings
//       [-E E] [-G G]
//       [-concrete ft fc epsC0 epsCu tau0 mu resShear epsSep tSoftEps]
//       [-minStiff factor]
//       [-shearLocking] [-noCorot] [-noKg] [-keepRebarOnSep]
//       [-rebar rx ry area ax ay Es Gs fy fu hardening epsU wShear soften] ...

#include "LadrunoAEMInterface2D.h"

#include <Domain.h>
#include <Node.h>
#include <OPS_Globals.h>
#include <elementAPI.h>

#include <atomic>
#include <cmath>
#include <cstring>
#include <vector>

void* OPS_LadrunoAEMInterface2D(void)
{
  const int ndm = OPS_GetNDM();
  const int ndf = OPS_GetNDF();
  if (ndm != 2 || ndf != 3) {
    opserr << "WARNING LadrunoAEMInterface2D: requires model ndm == 2 and ndf == 3 (got ndm="
           << ndm << ", ndf=" << ndf << ")\n";
    return nullptr;
  }

  if (OPS_GetNumRemainingInputArgs() < 9) {
    opserr << "WARNING LadrunoAEMInterface2D: insufficient args\n"
           << "Want: element LadrunoAEMInterface2D tag iNode jNode "
           << "p0x p0y p1x p1y thickness nSprings "
           << "[-E E] [-G G] [-concrete ft fc epsC0 epsCu tau0 mu resShear epsSep tSoftEps] "
           << "[-minStiff factor] [-shearLocking] [-noCorot] [-noKg] [-keepRebarOnSep] "
           << "[-rebar rx ry area ax ay Es Gs fy fu hardening epsU wShear soften]\n";
    return nullptr;
  }

  int idata[3];
  int num = 3;
  if (OPS_GetIntInput(&num, idata) < 0) {
    opserr << "WARNING LadrunoAEMInterface2D: invalid tag / iNode / jNode\n";
    return nullptr;
  }
  const int tag = idata[0];
  const int iNode = idata[1];
  const int jNode = idata[2];

  double gdata[5];
  num = 5;
  if (OPS_GetDoubleInput(&num, gdata) < 0) {
    opserr << "WARNING LadrunoAEMInterface2D: invalid p0x p0y p1x p1y thickness\n";
    return nullptr;
  }
  const double p0[2] = {gdata[0], gdata[1]};
  const double p1[2] = {gdata[2], gdata[3]};
  const double thickness = gdata[4];

  int nSprings = 0;
  num = 1;
  if (OPS_GetIntInput(&num, &nSprings) < 0) {
    opserr << "WARNING LadrunoAEMInterface2D: invalid nSprings\n";
    return nullptr;
  }

  const double faceLen = std::hypot(p1[0] - p0[0], p1[1] - p0[1]);
  if (!(faceLen > 1.0e-12)) {
    opserr << "WARNING LadrunoAEMInterface2D " << tag
           << ": degenerate interface face length (" << faceLen << " <= 1e-12)\n";
    return nullptr;
  }
  if (!(thickness > 0.0)) {
    opserr << "WARNING LadrunoAEMInterface2D " << tag
           << ": thickness must be > 0 (got " << thickness << ")\n";
    return nullptr;
  }
  if (nSprings < 1) {
    opserr << "WARNING LadrunoAEMInterface2D " << tag
           << ": nSprings must be >= 1 (got " << nSprings << ")\n";
    return nullptr;
  }

  LadrunoAEMKernel2D::MatrixMat2D mat;
  bool shearLocking = false;
  bool corotational = true;
  bool includeKg = true;
  bool cutRebarOnMatrixSep = true;
  std::vector<LadrunoAEMInterface2D::RebarInput> rebars;

  while (OPS_GetNumRemainingInputArgs() > 0) {
    const char* opt = OPS_GetString();
    if (opt == nullptr) {
      opserr << "WARNING LadrunoAEMInterface2D " << tag
             << ": expected option flag\n";
      return nullptr;
    }

    if (std::strcmp(opt, "-E") == 0) {
      num = 1;
      if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetDoubleInput(&num, &mat.E) < 0) {
        opserr << "WARNING LadrunoAEMInterface2D " << tag << ": -E wants 1 value\n";
        return nullptr;
      }
    } else if (std::strcmp(opt, "-G") == 0) {
      num = 1;
      if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetDoubleInput(&num, &mat.G) < 0) {
        opserr << "WARNING LadrunoAEMInterface2D " << tag << ": -G wants 1 value\n";
        return nullptr;
      }
    } else if (std::strcmp(opt, "-concrete") == 0) {
      double cdata[9];
      num = 9;
      if (OPS_GetNumRemainingInputArgs() < 9 || OPS_GetDoubleInput(&num, cdata) < 0) {
        opserr << "WARNING LadrunoAEMInterface2D " << tag
               << ": -concrete wants 9 values "
               << "(ft fc epsC0 epsCu tau0 mu resShear epsSep tSoftEps)\n";
        return nullptr;
      }
      mat.kind = LadrunoAEMKernel2D::MAT_CONCRETE;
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
        opserr << "WARNING LadrunoAEMInterface2D " << tag
               << ": invalid -concrete parameter values\n";
        return nullptr;
      }
    } else if (std::strcmp(opt, "-gf") == 0) {
      num = 1;
      if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetDoubleInput(&num, &mat.Gf) < 0 ||
          !(mat.Gf > 0.0)) {
        opserr << "WARNING LadrunoAEMInterface2D " << tag << ": -gf wants Gf > 0\n";
        return nullptr;
      }
      mat.kind = LadrunoAEMKernel2D::MAT_CONCRETE;
    } else if (std::strcmp(opt, "-wSep") == 0) {
      num = 1;
      if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetDoubleInput(&num, &mat.w_sep) < 0 ||
          !(mat.w_sep > 0.0)) {
        opserr << "WARNING LadrunoAEMInterface2D " << tag << ": -wSep wants wSep > 0\n";
        return nullptr;
      }
    } else if (std::strcmp(opt, "-minStiff") == 0) {
      num = 1;
      if (OPS_GetNumRemainingInputArgs() < 1 ||
          OPS_GetDoubleInput(&num, &mat.min_stiff_factor) < 0) {
        opserr << "WARNING LadrunoAEMInterface2D " << tag
               << ": -minStiff wants 1 value\n";
        return nullptr;
      }
      if (!(mat.min_stiff_factor >= 0.0)) {
        opserr << "WARNING LadrunoAEMInterface2D " << tag
               << ": -minStiff must be >= 0 (got " << mat.min_stiff_factor << ")\n";
        return nullptr;
      }
    } else if (std::strcmp(opt, "-shearLocking") == 0) {
      shearLocking = true;
    } else if (std::strcmp(opt, "-noCorot") == 0) {
      corotational = false;
    } else if (std::strcmp(opt, "-noKg") == 0) {
      includeKg = false;
    } else if (std::strcmp(opt, "-keepRebarOnSep") == 0) {
      cutRebarOnMatrixSep = false;
    } else if (std::strcmp(opt, "-rebar") == 0) {
      double rdata[13];
      num = 13;
      if (OPS_GetNumRemainingInputArgs() < 13 || OPS_GetDoubleInput(&num, rdata) < 0) {
        opserr << "WARNING LadrunoAEMInterface2D " << tag
               << ": -rebar wants 13 values "
               << "(rx ry area ax ay Es Gs fy fu hardening epsU wShear soften)\n";
        return nullptr;
      }
      LadrunoAEMInterface2D::RebarInput rb;
      rb.pt[0] = rdata[0];
      rb.pt[1] = rdata[1];
      rb.area = rdata[2];
      rb.axis[0] = rdata[3];
      rb.axis[1] = rdata[4];
      rb.mat.Es = rdata[5];
      rb.mat.Gs = rdata[6];
      rb.mat.fy = rdata[7];
      rb.mat.fu = rdata[8];
      rb.mat.hardening = rdata[9];
      rb.mat.eps_u = rdata[10];
      rb.mat.shear_weight = rdata[11];
      rb.mat.softening_factor = rdata[12];
      const double axisLen = std::hypot(rb.axis[0], rb.axis[1]);
      if (!(rb.area > 0.0) || !(axisLen > 1.0e-12) || !(rb.mat.Es > 0.0) ||
          !(rb.mat.Gs >= 0.0) || !(rb.mat.fy > 0.0) || !(rb.mat.fu > 0.0) ||
          !(rb.mat.hardening >= 0.0 && rb.mat.hardening < 1.0) ||
          !(rb.mat.eps_u > 0.0) || !(rb.mat.shear_weight >= 0.0) ||
          !(rb.mat.softening_factor >= 0.0)) {
        opserr << "WARNING LadrunoAEMInterface2D " << tag
               << ": invalid -rebar parameter values\n";
        return nullptr;
      }
      rebars.push_back(rb);
    } else {
      opserr << "WARNING LadrunoAEMInterface2D " << tag
             << ": unknown option '" << opt << "'\n";
      return nullptr;
    }
  }

  if (!(mat.E > 0.0)) {
    opserr << "WARNING LadrunoAEMInterface2D " << tag
           << ": E must be > 0 (got " << mat.E << ")\n";
    return nullptr;
  }
  if (!(mat.G >= 0.0)) {
    opserr << "WARNING LadrunoAEMInterface2D " << tag
           << ": G must be >= 0 (got " << mat.G << ")\n";
    return nullptr;
  }

  // Fail closed immediately on Irwin / Bazant snap-back violation if nodes exist.
  if (mat.kind == LadrunoAEMKernel2D::MAT_CONCRETE) {
    if (mat.Gf > 0.0) {
      Domain* theDomain = OPS_GetDomain();
      if (theDomain != nullptr) {
        Node* nI = theDomain->getNode(iNode);
        Node* nJ = theDomain->getNode(jNode);
        if (nI != nullptr && nJ != nullptr) {
          const Vector& ci = nI->getCrds();
          const Vector& cj = nJ->getCrds();
          if (ci.Size() == 2 && cj.Size() == 2) {
            const double sx = p1[0] - p0[0];
            const double sy = p1[1] - p0[1];
            const double n0x = sy / faceLen;
            const double n0y = -sx / faceLen;
            const double L = std::fabs((cj(0) - ci(0)) * n0x + (cj(1) - ci(1)) * n0y);
            double lMax = 0.0;
            if (L > 1.0e-12 &&
                !LadrunoAEMKernel2D::checkSnapBackGuard2D(L, mat.E, mat.ft, mat.Gf, &lMax)) {
              opserr << "WARNING LadrunoAEMInterface2D " << tag
                     << ": snap-back violation (L=" << L
                     << " >= 2*E*G_f/ft^2=" << lMax << "); refine block size\n";
              return nullptr;
            }
          }
        }
      }
    } else {
      static std::atomic<bool> warned2DNoGf{false};
      if (!warned2DNoGf.exchange(true)) {
        opserr << "NOTE LadrunoAEMInterface2D: -concrete without -gf uses block-size-dependent "
                  "strain softening; pass -gf Gf for mesh-objective fracture\n";
      }
    }
  }

  LadrunoAEMInterface2D* ele = new LadrunoAEMInterface2D(
      tag,
      iNode,
      jNode,
      p0,
      p1,
      thickness,
      nSprings,
      mat,
      shearLocking,
      corotational,
      includeKg,
      cutRebarOnMatrixSep,
      rebars);
  if (ele == nullptr) {
    opserr << "WARNING LadrunoAEMInterface2D " << tag
           << ": out of memory creating element\n";
    return nullptr;
  }
  return ele;
}
