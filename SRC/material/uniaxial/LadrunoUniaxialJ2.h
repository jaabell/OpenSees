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

// Ladruno: uniaxial combined-hardening von Mises (J2) UniaxialMaterial.
//   sigma = E (eps - eps^p)
//   yield: |sigma - X| - sig_y(pbar) <= 0,  X = sum_k X_k  (Chaboche backstress)
//   - Isotropic: Voce saturation + linear  sig_y(p) = s0 + Qinf(1-e^{-b p}) + Hiso p
//                (shared verbatim with the 3D nDMaterial LadrunoJ2 via
//                 LadrunoHardening.h -- the V7 1e-12 oracle contract)
//   - Kinematic: Chaboche superposed Armstrong-Frederick, X = sum_k X_k,
//                X_k <- (X_k + C_k dp s)/(1 + gamma_k dp)   (gamma_k=0 => linear
//                Prager term; N=1 => single AF; saturates to X_k,sat = C_k/gamma_k)
//   - Return map: implicit backward-Euler. In 1D the flow direction
//                 s = sign(sigma_tr - X_n) is FIXED by the trial state (the
//                 relative stress cannot rotate on a line), so consistency is a
//                 single scalar Newton on dp = accumulated-plastic-strain
//                 increment -- no M(dGamma) tensor-direction solve like the 3D
//                 kernel. Analytic consistent tangent E_alg = E h/(E+h).
//
// This is the uniaxial twin of LadrunoJ2 (nDMaterial). Its primary roles are
// (1) a verification oracle for the 3D Chaboche calibration under uniaxial
// stress, and (2) a fiber material with true multi-backstress AF ratcheting --
// NOT a Steel02/Steel4 replacement. It is the core onto which future steel
// layers (fracture/LCF wrapper, local-buckling flag, weld/HAZ) bolt; v1 exposes
// plasticStrain / plasticWork / backStress responses for that.
//
// classTag MAT_TAG_LadrunoUniaxialJ2 = 33000 (Ladruno private uniaxial band).
// See Ladruno_implementation/13_ladruno_uniaxial_j2_adr.md.
// Written: N. Mora-Bowen (Ladruno), 2026.

#ifndef LadrunoUniaxialJ2_h
#define LadrunoUniaxialJ2_h

#include <UniaxialMaterial.h>
#include <vector>
#include <LadrunoStateSlots.h>   // ladrunoSnapshot: named copies of the committed state

class LadrunoUniaxialJ2 : public UniaxialMaterial
{
 public:
  static const int MAXBACK = 8;   // max number of Chaboche backstress terms

  LadrunoUniaxialJ2(int tag, double E,
                    double sig0, double Qinf, double bIso, double Hiso,
                    int nBack, const double* C, const double* gam,
                    bool dmgOn = false, double dmgR = 0.0, double dmgS = 1.0,
                    double dmgPD = 0.0, double dmgDc = 1.0, bool dmgImplex = false,
                    double dmgLchRef = 0.0);
  LadrunoUniaxialJ2();
  ~LadrunoUniaxialJ2();

  const char* getClassType(void) const { return "LadrunoUniaxialJ2"; }

  int setTrialStrain(double strain, double strainRate = 0.0);
  double getStrain(void)          { return Tstrain; }
  double getStress(void)          { return Tstress; }
  double getTangent(void)         { return Ttangent; }
  double getInitialTangent(void)  { return E; }    // elastic — correct for modal
  double getEnergy(void);

  bool ladrunoThreadSafeUpdate(void) const { return true; }
  bool ladrunoThreadSafeForm(void) const   { return true; }

  int commitState(void);
  int revertToLastCommit(void);
  int revertToStart(void);

  UniaxialMaterial* getCopy(void);

  int sendSelf(int commitTag, Channel& theChannel);
  int recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker& theBroker);

  void Print(OPS_Stream& s, int flag = 0);

  int setParameter(const char** argv, int argc, Parameter& param);
  int updateParameter(int parameterID, Information& info);
  int activateParameter(int parameterID);

  // WP-262: DDM sensitivities by dual numbers. The return map is templated
  // (LadrunoUniaxialJ2Kernel.h); one Dual<1> pass seeded on the active
  // parameter (and on the stored history sensitivities) gives d(sigma)/d(theta).
  double getStressSensitivity(int gradIndex, bool conditional);
  double getTangentSensitivity(int gradIndex);
  double getInitialTangentSensitivity(int gradIndex);
  int    commitSensitivity(double strainGradient, int gradIndex, int numGrads);

  Response* setResponse(const char** argv, int argc, OPS_Stream& s);
  int getResponse(int responseID, Information& matInfo);

 private:
  // material parameters
  double E;                     // Young's modulus
  double sig0;                  // initial yield stress
  double Qinf;                  // Voce saturation increment
  double bIso;                  // Voce saturation rate
  double Hiso;                  // linear isotropic modulus
  int    nBack;                 // number of backstress terms
  double Ckin[MAXBACK];         // AF kinematic moduli C_k
  double gKin[MAXBACK];         // AF recall constants gamma_k

  // Lemaitre coupled ductile damage (default OFF -> exact undamaged behaviour;
  // uniaxial triaxiality is fixed at 1/3 so R_v == 1 and Y = sigma~^2/(2E))
  bool   dmgOn;                 // -damage lemaitre master switch
  double dmgR;                  // energy denominator (Lemaitre S)
  double dmgS;                  // exponent
  double dmgPD;                 // accumulated-plastic-strain damage threshold
  double dmgDc;                 // critical (rupture) damage
  bool   dmgImplex;             // -implex (IMPL-EX: SPD tangent via extrapolated D)
  double dmgLchRef;             // reference characteristic length for crack-band regularization (0 = off)

  // committed history
  double CplasticStrain;        // plastic strain eps^p
  double Cebarp;                // accumulated plastic strain pbar
  double CX[MAXBACK];           // backstresses X_k
  double CdGamma;               // last plastic-strain increment dp (IMPL-EX hook)
  double CD;                    // committed Lemaitre damage (implicit)
  double CdD;                   // committed implicit damage increment (IMPL-EX extrapolation)
  double Cwp;                   // accumulated plastic work (fracture/LCF hook)
  double Cstrain;               // committed total strain
  double Cstress;               // committed nominal stress
  double Ctangent;              // committed consistent tangent

  // trial history
  double TplasticStrain;
  double Tebarp;
  double TX[MAXBACK];
  double TdGamma;
  double Twp;
  double TD;                    // trial Lemaitre damage

  // trial state
  double Tstrain;
  double Tstress;
  double Ttangent;

  // helpers
  double yieldStress(double p) const;   // sig_y(p)   (shared Ladruno law)
  double yieldSlope(double p) const;    // d sig_y/dp (shared Ladruno law)
  double lchScaleFromElement(void) const;

  int parameterID;

  // committed state kept by ladrunoSaveState / ladrunoRestoreState [slot]
  struct SnapSaved {
    double plasticStrain, ebarp, X[MAXBACK], dGamma, D, dD, wp, strain, stress, tangent;
  };
  LadrunoStateSlots<SnapSaved>* snap;   // null until a snapshot is taken

  // WP-262: committed history sensitivities, one block of SHV_N per gradient:
  // [d eps^p, d pbar, d D, d dD, d X_0 .. d X_{MAXBACK-1}] w.r.t. that gradient's
  // parameter. Empty until the first commitSensitivity (=> zero history).
  static const int SHV_N = 4 + MAXBACK;
  std::vector<double> SHV;
  // lch/lch_ref used by the last setTrialStrain (1 when not regularized). The DDM
  // pass reuses it: ops_TheActiveElement is stale outside Domain::update.
  double lchScaleTrial = 1.0;
  // one Dual<1> pass of the kernel at the CURRENT trial strain; the seed is the
  // active parameter (if it is this material's), the stored history
  // sensitivities of gradIndex, and strainGradient on the strain. Returns the
  // kernel status; outputs d(stress), d(tangent) and the trial-state derivatives.
  int sensitivityPass(int gradIndex, double strainGradient,
                      double& dStress, double& dTangent, double* dTrialState);
};

#endif
