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

// Author: N. Mora-Bowen (Ladruno), 05/2026
//
// Factory for the LadrunoBrick element (Tcl + Python).
//
// Usage:
//   element('LadrunoBrick', tag, n1..n8, matTag
//           [, '-formulation', <std|bbar|uri|ssp|eas>]   # default std
//           [, '-geom', <linear|corot|finite|hypo>]  # default linear
//           [, '-corotTangent', <v2|lever|consistent>]  # -geom corot only (WP-269/WP-276; default v2; legacy = v2)
//           [, '-hourglass', <viscous|stiffness|physical>, coeff]  # uri only
//           [, '-bulkViscosity', b1, b2]                # explicit bulk viscosity (alias -bv)
//           [, '-lumped']
//           [, '-b', bx, by, bz]
//           [, '-damp', dampTag])
//
// -geom finite needs a finite-strain material (e.g. nDMaterial LogStrain). With
// -geom finite, -formulation bbar selects the F-bar element (dSNPO eq 15.5), the
// large-strain volumetric-locking cure; std uses the plain deformation gradient.
//
// -geom hypo (ADR 79) is the hypoelastic rate-form updated-Lagrangian path:
// large strain with an UNCHANGED small-strain material (the route for
// rate-form soil laws like PressureDependMultiYield, which the LogStrain
// adaptor cannot lift). v1: -formulation std only; -damp reserved.
//
// std + bbar + uri(stiffness|physical|viscous) + ssp + eas (true Simo-Rifai
// enhanced assumed strain, ADR 19) are all implemented and
// accepted at construction. NOTE: uri -hourglass viscous is rate-form damping
// and EXPLICIT-ONLY — it adds no hourglass stiffness, so the element tangent is
// rank-deficient under an implicit/eigen solver (use stiffness or physical
// there). -damp is only honoured by the std/bbar kernel (see the guard below).

#include "LadrunoBrick.h"

#include <elementAPI.h>
#include <OPS_Globals.h>
#include <NDMaterial.h>
#include <FiniteStrainNDMaterial.h>   // -geom finite requires a finite-strain material
#include <SolidTransformation.h>      // geometry-method ids (linear/corot/finite)
#include <Damping.h>

#include <string.h>

void *OPS_LadrunoBrick()
{
  if (OPS_GetNumRemainingInputArgs() < 10) {
    opserr << "WARNING insufficient arguments\n";
    opserr << "Want: element LadrunoBrick eleTag? n1? ... n8? matTag? "
              "<-formulation std|bbar|uri|ssp|eas> <-hourglass type coeff> "
              "<-lumped> <-b bx by bz> <-damp dampTag> <-noInertiaSkip>\n";
    return 0;
  }

  // tag + 8 node tags + matTag
  int idata[10];
  int num = 10;
  if (OPS_GetIntInput(&num, idata) < 0) {
    opserr << "WARNING: invalid integer data for LadrunoBrick\n";
    return 0;
  }

  NDMaterial *mat = OPS_getNDMaterial(idata[9]);
  if (mat == 0) {
    opserr << "WARNING material not found (tag " << idata[9]
           << ") for LadrunoBrick element " << idata[0] << endln;
    return 0;
  }

  LadrunoBrick::Formulation formulation = LadrunoBrick::Formulation::STD;
  LadrunoBrick::Hourglass   hgType = LadrunoBrick::Hourglass::STIFFNESS;  // default for uri
  double hgCoeff = 0.0;
  double bvB1 = 0.0, bvB2 = 0.0;   // Ladruno (W2-E1): explicit bulk-viscosity coeffs (off by default)
  double bf[3] = { 0.0, 0.0, 0.0 };
  int massType = 0;
  bool inertiaSkip = true;   // Ladruno (ADR-68 T7): residual inertia no-op skip, default on
  bool massCache = true;     // Ladruno (ADR-77 T2/G2): per-instance mass cache, default on (guard-checked, G-BYTE)
  double hgFloor = LadrunoBrick::kHgFloorDefault;   // Ladruno (C3a): ssp / uri-stiffness Tier-A floor
  int hgDamageMode = 1;                             // Ladruno (C3a): 1 gauss | 0 centroid
  Damping *theDamping = 0;
  int geomMethodID = SolidTransformation::METHOD_LINEAR;   // -geom (default linear)
  bool corotConsistent = false;   // Ladruno (WP-269): -corotTangent consistent
  bool corotLever = false;        // Ladruno (WP-276): -corotTangent lever (Brick default: v2)
  bool corotTangentGiven = false; // Ladruno (WP-269): -corotTangent seen (any value)

  while (OPS_GetNumRemainingInputArgs() > 0) {
    const char *opt = OPS_GetString();

    if (strcmp(opt, "-formulation") == 0 || strcmp(opt, "-form") == 0) {
      if (OPS_GetNumRemainingInputArgs() < 1) {
        opserr << "WARNING -formulation needs a value for LadrunoBrick " << idata[0] << endln;
        return 0;
      }
      const char *f = OPS_GetString();
      if (strcmp(f, "std") == 0 || strcmp(f, "standard") == 0)
        formulation = LadrunoBrick::Formulation::STD;
      else if (strcmp(f, "bbar") == 0 || strcmp(f, "Bbar") == 0 || strcmp(f, "bBar") == 0)
        formulation = LadrunoBrick::Formulation::BBAR;
      else if (strcmp(f, "uri") == 0 || strcmp(f, "reduced") == 0)
        formulation = LadrunoBrick::Formulation::URI;
      else if (strcmp(f, "ssp") == 0)
        formulation = LadrunoBrick::Formulation::SSP;
      else if (strcmp(f, "eas") == 0)
        formulation = LadrunoBrick::Formulation::EAS;   // true Simo-Rifai EAS (ADR 19)
      else {
        opserr << "WARNING unknown -formulation '" << f << "' for LadrunoBrick "
               << idata[0] << " (use std|bbar|uri|ssp|eas)\n";
        return 0;
      }
    }
    else if (strcmp(opt, "-hourglass") == 0 || strcmp(opt, "-hg") == 0) {
      if (OPS_GetNumRemainingInputArgs() < 1) {
        opserr << "WARNING -hourglass needs a type for LadrunoBrick " << idata[0] << endln;
        return 0;
      }
      const char *h = OPS_GetString();
      if (strcmp(h, "viscous") == 0)        hgType = LadrunoBrick::Hourglass::VISCOUS;
      else if (strcmp(h, "stiffness") == 0) hgType = LadrunoBrick::Hourglass::STIFFNESS;
      else if (strcmp(h, "physical") == 0)  hgType = LadrunoBrick::Hourglass::PHYSICAL;
      else {
        opserr << "WARNING unknown -hourglass '" << h << "' for LadrunoBrick "
               << idata[0] << " (use viscous|stiffness|physical)\n";
        return 0;
      }
      // optional numeric coefficient. Read it as a NUMBER (OPS_GetDoubleInput
      // accepts Python numeric args AND Tcl numeric strings — OPS_GetString
      // would return "Invalid String Input!" for a Python float and silently
      // drop the coeff). If the next token is not a number it is the next
      // option (e.g. -lumped): un-get it so the option loop re-reads it —
      // but only if the failed read consumed it (openseespy advances the
      // cursor on a failed double parse; the classic Tcl elementAPI does
      // not, and a blind -1 rewind there overshoots one token).
      if (OPS_GetNumRemainingInputArgs() > 0) {
        int n1 = 1;
        double tmp = 0.0;
        int oldn = OPS_GetNumRemainingInputArgs();
        if (OPS_GetDoubleInput(&n1, &tmp) == 0)
          hgCoeff = tmp;
        else if (OPS_GetNumRemainingInputArgs() < oldn)
          OPS_ResetCurrentInputArg(-1);
      }
    }
    else if (strcmp(opt, "-bulkViscosity") == 0 || strcmp(opt, "-bv") == 0) {
      // Ladruno (W2-E1): explicit bulk viscosity reads TWO doubles (linear b1,
      // quadratic b2). Both must be >= 0; a negative coeff is warned and ignored.
      if (OPS_GetNumRemainingInputArgs() < 2) {
        opserr << "WARNING -bulkViscosity needs two values (b1 b2) for LadrunoBrick "
               << idata[0] << endln;
        return 0;
      }
      int n2 = 2;
      double bv[2] = { 0.0, 0.0 };
      if (OPS_GetDoubleInput(&n2, bv) < 0) {
        opserr << "WARNING invalid -bulkViscosity b1 b2 for LadrunoBrick "
               << idata[0] << endln;
        return 0;
      }
      if (bv[0] < 0.0) {
        opserr << "WARNING -bulkViscosity b1 < 0 for LadrunoBrick " << idata[0]
               << "; ignoring (b1=0)\n";
        bv[0] = 0.0;
      }
      if (bv[1] < 0.0) {
        opserr << "WARNING -bulkViscosity b2 < 0 for LadrunoBrick " << idata[0]
               << "; ignoring (b2=0)\n";
        bv[1] = 0.0;
      }
      bvB1 = bv[0];
      bvB2 = bv[1];
    }
    else if (strcmp(opt, "-lumped") == 0 || strcmp(opt, "-lump") == 0) {
      massType = 1;
    }
    else if (strcmp(opt, "-noInertiaSkip") == 0) {
      inertiaSkip = false;   // Ladruno (ADR-68 T7): disable the residual inertia no-op skip (A/B escape)
    }
    else if (strcmp(opt, "-hourglassFloor") == 0 || strcmp(opt, "-hgFloor") == 0) {
      // Ladruno (C3a): floor of s = max(floor, 1 - omega) on the ssp / uri-stiffness
      // stabilization. 1e-4 default; 0.01 = pre-C3a (-hgLegacy); 1 = no degradation.
      int nn = 1;
      if (OPS_GetDoubleInput(&nn, &hgFloor) < 0 || hgFloor < 0.0 || hgFloor > 1.0) {
        opserr << "WARNING LadrunoBrick -- -hourglassFloor needs a value in [0, 1]\n";
        return 0;
      }
    }
    else if (strcmp(opt, "-hgDamage") == 0) {
      const char *m = OPS_GetString();
      if (strcmp(m, "gauss") == 0)         hgDamageMode = 1;
      else if (strcmp(m, "centroid") == 0) hgDamageMode = 0;
      else { opserr << "WARNING LadrunoBrick -- -hgDamage wants gauss|centroid\n"; return 0; }
    }
    else if (strcmp(opt, "-hgLegacy") == 0) {
      hgFloor = LadrunoBrick::kHgFloorLegacy;   // Ladruno (C3a): pre-C3a Tier-A exactly
      hgDamageMode = 0;
    }
    else if (strcmp(opt, "-noMassCache") == 0) {
      massCache = false;     // Ladruno (ADR-77 T2/G2): disable the per-instance mass cache (A/B escape)
    }
    else if (strcmp(opt, "-geom") == 0 || strcmp(opt, "-geometry") == 0) {
      if (OPS_GetNumRemainingInputArgs() < 1) {
        opserr << "WARNING -geom needs a value for LadrunoBrick " << idata[0] << endln;
        return 0;
      }
      const char *g = OPS_GetString();
      if (strcmp(g, "linear") == 0)
        geomMethodID = SolidTransformation::METHOD_LINEAR;
      else if (strcmp(g, "finite") == 0)
        geomMethodID = SolidTransformation::METHOD_FINITE;
      else if (strcmp(g, "corot") == 0 || strcmp(g, "corotational") == 0)
        geomMethodID = SolidTransformation::METHOD_COROT;
      else if (strcmp(g, "hypo") == 0)
        geomMethodID = SolidTransformation::METHOD_HYPO;   // Ladruno (ADR 79)
      else {
        opserr << "WARNING unknown -geom '" << g << "' for LadrunoBrick "
               << idata[0] << " (use linear|corot|finite|hypo)\n";
        return 0;
      }
    }
    else if (strcmp(opt, "-corotTangent") == 0) {
      // Ladruno (WP-269, WP-276): which corot tangent globalizeStiff ships.
      // v2 (THE BRICK DEFAULT; alias legacy) = R̄ k_d R̄ᵀ + G1 + G1ᵀ, the
      // pre-WP-276 tangent; lever = v2 + the rotational lever Γᵀ W Γ (opt-in
      // here: it changes βK Rayleigh answers, C being built from the tangent);
      // consistent = the full d f/d u by Dual<24>.
      if (OPS_GetNumRemainingInputArgs() < 1) {
        opserr << "WARNING -corotTangent needs a value for LadrunoBrick " << idata[0]
               << " (use v2|lever|consistent)\n";
        return 0;
      }
      const char *ct = OPS_GetString();
      corotTangentGiven = true;
      if (strcmp(ct, "consistent") == 0)
        { corotConsistent = true; corotLever = false; }
      else if (strcmp(ct, "v2") == 0 || strcmp(ct, "legacy") == 0)   // Ladruno (WP-276): legacy = v2
        { corotConsistent = false; corotLever = false; }
      else if (strcmp(ct, "lever") == 0)    // Ladruno (WP-276): v2 + Γᵀ W Γ
        { corotConsistent = false; corotLever = true; }
      else {
        opserr << "WARNING unknown -corotTangent '" << ct << "' for LadrunoBrick "
               << idata[0] << " (use v2|lever|consistent)\n";
        return 0;
      }
    }
    else if (strcmp(opt, "-b") == 0 || strcmp(opt, "-bodyForce") == 0) {
      int n3 = 3;
      if (OPS_GetNumRemainingInputArgs() < 3 || OPS_GetDoubleInput(&n3, bf) < 0) {
        opserr << "WARNING invalid -b body force for LadrunoBrick " << idata[0] << endln;
        return 0;
      }
    }
    else if (strcmp(opt, "-damp") == 0) {
      if (OPS_GetNumRemainingInputArgs() > 0) {
        int dampingTag = 0;
        int n1 = 1;
        if (OPS_GetIntInput(&n1, &dampingTag) < 0) return 0;
        theDamping = OPS_getDamping(dampingTag);
        if (theDamping == 0) {
          opserr << "WARNING damping not found (tag " << dampingTag
                 << ") for LadrunoBrick " << idata[0] << endln;
          return 0;
        }
      }
    }
    else {
      opserr << "WARNING unknown option '" << opt << "' for LadrunoBrick " << idata[0] << endln;
    }
  }

  // -damp is only wired through the std/bbar kernel; the uri/physical/ssp
  // condensed single-point kernels do not apply element-level Damping. Drop it
  // with a clear diagnostic for those formulations rather than silently
  // allocating a no-op damping object that is committed every step.
  if (theDamping != 0 &&
      formulation != LadrunoBrick::Formulation::STD &&
      formulation != LadrunoBrick::Formulation::BBAR) {
    opserr << "WARNING LadrunoBrick " << idata[0]
           << ": -damp is only supported with -formulation std|bbar; ignoring "
              "the damping object for this formulation\n";
    theDamping = 0;
  }

  // Ladruno (W2-E1): explicit bulk viscosity is wired only through the std/bbar
  // kernel and is frame-consistent only for -geom linear. Strip the coeffs (with a
  // diagnostic) for any other formulation/geometry so Print stays honest and the run
  // is not silently un-damped. Mirrors the -damp guard above.
  if ((bvB1 > 0.0 || bvB2 > 0.0) &&
      formulation != LadrunoBrick::Formulation::STD &&
      formulation != LadrunoBrick::Formulation::BBAR) {
    opserr << "WARNING LadrunoBrick " << idata[0]
           << ": -bulkViscosity is only supported with -formulation std|bbar; "
              "ignoring it for this formulation\n";
    bvB1 = bvB2 = 0.0;
  }
  if ((bvB1 > 0.0 || bvB2 > 0.0) &&
      geomMethodID != SolidTransformation::METHOD_LINEAR) {
    opserr << "WARNING LadrunoBrick " << idata[0]
           << ": -bulkViscosity is only supported with -geom linear (global-frame "
              "velocities are frame-consistent only then); ignoring it\n";
    bvB1 = bvB2 = 0.0;
  }

  // -geom finite (v3): updated-Lagrangian. std = plain F; bbar = F-bar (dSNPO
  // eq 15.5, the volumetric-locking cure for near-incompressible response).
  // uri/ssp/eas + finite are reserved (enhanced-F finite EAS is ADR 19's deferred
  // follow-up). Requires a finite-strain material (driven by
  // setTrialF(F), e.g. nDMaterial LogStrain).
  if (geomMethodID == SolidTransformation::METHOD_FINITE) {
    if (formulation != LadrunoBrick::Formulation::STD &&
        formulation != LadrunoBrick::Formulation::BBAR) {
      opserr << "WARNING LadrunoBrick " << idata[0]
             << ": -geom finite supports -formulation std (plain F) or bbar "
                "(F-bar); uri/ssp/eas + finite are reserved\n";
      return 0;
    }
    if (dynamic_cast<FiniteStrainNDMaterial *>(mat) == 0) {
      opserr << "WARNING LadrunoBrick " << idata[0]
             << ": -geom finite requires a finite-strain NDMaterial driven by "
                "setTrialF(F) (e.g. nDMaterial LogStrain); material " << idata[9]
             << " is not one\n";
      return 0;
    }
    if (theDamping != 0) {
      opserr << "WARNING LadrunoBrick " << idata[0]
             << ": -damp is not yet supported with -geom finite (the finite "
                "assembly does not apply element damping); reserved follow-up\n";
      return 0;
    }
    // F-bar has a GENERALLY UNSYMMETRIC tangent (dSNPO eq 15.10); a symmetric
    // solver silently drops the coupling and breaks Newton convergence. Advise
    // once per process (not per element) to keep large meshes quiet.  // Ladruno
    if (formulation == LadrunoBrick::Formulation::BBAR) {
      static bool fbarSolverAdvised = false;
      if (!fbarSolverAdvised) {
        fbarSolverAdvised = true;
        opserr << "LadrunoBrick: -geom finite -formulation bbar (F-bar) has a "
                  "GENERALLY UNSYMMETRIC tangent (dSNPO eq 15.10) — use an "
                  "unsymmetric solver (e.g. 'system FullGeneral', 'UmfPack', or "
                  "'SparseGEN'); a symmetric system (BandSPD/ProfileSPD) drops the "
                  "coupling term and may not converge.\n";
      }
    }
  }

  // -geom hypo (v4, ADR 79): hypoelastic rate-form UL. v1 ships -formulation
  // std only (the mean-dilatation split in rate form is a documented extension,
  // not needed by the driving application — ADR 79 §4); -damp is reserved
  // (mirror of the finite guard: the hypo assembly does not apply element
  // damping). A finite-strain material is rejected below by the GEOM-1
  // converse guard (hypo drives setTrialStrain, which a FiniteStrainNDMaterial
  // disables).  // Ladruno (ADR 79)
  if (geomMethodID == SolidTransformation::METHOD_HYPO) {
    if (formulation != LadrunoBrick::Formulation::STD) {
      opserr << "WARNING LadrunoBrick " << idata[0]
             << ": -geom hypo supports only -formulation std in v1 "
                "(bbar/uri/ssp/eas under hypo are reserved)\n";
      return 0;
    }
    if (theDamping != 0) {
      opserr << "WARNING LadrunoBrick " << idata[0]
             << ": -damp is not yet supported with -geom hypo (the hypo "
                "assembly does not apply element damping); reserved follow-up\n";
      return 0;
    }
  }

  // -geom corot (v2): EICR small-strain corotational. v2 ships std + bbar only.
  // uri/ssp/eas under corot are a deferred follow-up (ADR 10 §6/§7): the single-point
  // stabilization in the corotated frame is unvalidated, and uri's PHYSICAL-hourglass path does
  // not route through the globalize seams at all (frame-inconsistent). Reject the
  // unsupported combos at parse time, mirroring the -geom finite guard.  // Ladruno (sweep #1)
  if (geomMethodID == SolidTransformation::METHOD_COROT &&
      formulation != LadrunoBrick::Formulation::STD &&
      formulation != LadrunoBrick::Formulation::BBAR) {
    opserr << "WARNING LadrunoBrick " << idata[0]
           << ": -geom corot currently supports only -formulation std|bbar "
              "(uri/ssp/eas under corot are a deferred follow-up)\n";
    return 0;
  }

  // Converse of the -geom finite guard: a finite-strain NDMaterial (e.g. LogStrain)
  // is driven ONLY by setTrialF(F). Under -geom linear|corot the element uses the
  // small-strain setTrialStrain() path, which a FiniteStrainNDMaterial disables
  // (returns -1, sets no state) — leaving the element with identically-zero stress.
  // Reject the misconfiguration at parse time instead of running a zero-stress
  // phantom with per-evaluation warning spam.  // Ladruno (GEOM-1 / PLUMB-2)
  if (geomMethodID != SolidTransformation::METHOD_FINITE &&
      dynamic_cast<FiniteStrainNDMaterial *>(mat) != 0) {
    opserr << "WARNING LadrunoBrick " << idata[0]
           << ": a finite-strain NDMaterial (e.g. nDMaterial LogStrain) requires "
              "-geom finite; it cannot be driven by -geom linear|corot\n";
    return 0;
  }

  // Ladruno (WP-269): -corotTangent is a corot option; any value of it without
  // -geom corot is refused. consistent promotes the method id to
  // METHOD_COROT_CONSISTENT (same kinematics and force; only the tangent
  // differs), which the element serializes like any method id.
  if (corotTangentGiven && geomMethodID != SolidTransformation::METHOD_COROT) {
    opserr << "WARNING LadrunoBrick " << idata[0]
           << ": -corotTangent requires -geom corot\n";
    return 0;
  }
  if (corotConsistent)
    geomMethodID = SolidTransformation::METHOD_COROT_CONSISTENT;
  else if (corotLever)    // Ladruno (WP-276): opt-in on the Brick (default v2 = id 1)
    geomMethodID = SolidTransformation::METHOD_COROT_LEVER;

  LadrunoBrick *theEle = new LadrunoBrick(idata[0],
                          idata[1], idata[2], idata[3], idata[4],
                          idata[5], idata[6], idata[7], idata[8],
                          *mat, formulation, bf[0], bf[1], bf[2],
                          massType, hgType, hgCoeff, theDamping, geomMethodID,
                          bvB1, bvB2);   // Ladruno (W2-E1): bulk-viscosity coeffs
  theEle->setInertiaSkip(inertiaSkip);   // Ladruno (ADR-68 T7): not a ctor arg (transient, unserialized)
  theEle->setHourglassFloor(hgFloor);          // Ladruno (C3a): before setDomain
  theEle->setHourglassDamageMode(hgDamageMode);
  theEle->setMassCache(massCache);       // Ladruno (ADR-77 T2/G2): same policy — transient, unserialized
  return theEle;
}
