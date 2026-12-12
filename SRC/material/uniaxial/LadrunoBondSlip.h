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

// Ladruno: 1D bond-slip tau-s UniaxialMaterial (CEB-FIP Model Code 2010 backbone).
//
//   Relates local bond stress tau to bar-concrete slip s for the bar-axial slot
//   of the embedded-reinforcement element (LadrunoEmbeddedRebar, ADR 20 / D4).
//   v1 = MONOTONIC backbone + friction-slider unload/reload (cyclic degradation
//   deferred to v2). Sign-symmetric: tau(-s) = -tau(s) on the backbone and under
//   a mirrored slip history.
//
//   Backbone (MC2010), with the ADR-D4 must-fix regularizations baked in:
//     0    <= |s| < s0 : LINEAR  tau = k0*|s|         (D4.1 initial-slip reg.:
//                        kills the power-law dtau/ds -> inf singularity at s->0;
//                        s0 defaults to 0.1*s1, k0 = tau_max*(s0/s1)^alpha / s0)
//     s0   <= |s| < s1 : tau = tau_max*(|s|/s1)^alpha   (ascending power law)
//     s1   <= |s| < s2 : tau = tau_max                  (plateau)
//     s2   <= |s| < s3 : tau = tau_max - (tau_max-tau_f)*(|s|-s2)/(s3-s2)
//                        (softening, NEGATIVE tangent -> caller must use
//                        displacement/arc-length/IMPLEX control, D4.2)
//     |s|  >= s3       : tau = tau_f                    (residual friction)
//
//   D4.3 fracture-energy regularization: if Gf > 0 it OVERRIDES s3 so the
//   softening branch dissipates the bond fracture energy per unit interface area
//   Gf = 0.5*(tau_max - tau_f)*(s3 - s2)  =>  s3 = s2 + 2*Gf/(tau_max - tau_f).
//   (The element scales tau by perimeter*L_trib for nodal force; feeding Gf here
//   fixes the per-area dissipation so the embedded response is mesh-objective.)
//
//   Unload/reload (|s| < committed peak |slip|): friction slider. Stress moves
//   at k0 from the committed point and |tau| is capped at the envelope stress of
//   the peak, in both directions. Tangent is finite everywhere (k0 off the
//   envelope, sliding included; the branch slope on it). getInitialTangent = k0.
//
//   classTag MAT_TAG_LadrunoBondSlip = 33002 (Ladruno private uniaxial band,
//   after LadrunoUniaxialJ2=33000, LadrunoRebarBuckling=33001).
//   See Ladruno_implementation/20_ladruno_embedded_reinforcement_adr.md (D4).
//   Written: N. Mora-Bowen (Ladruno), 2026.

#ifndef LadrunoBondSlip_h
#define LadrunoBondSlip_h

#include <UniaxialMaterial.h>
#include <LadrunoBondSlipKernel.h>
#include <vector>
#include <LadrunoStateSlots.h>   // ladrunoSnapshot: named copies of the committed state

class LadrunoBondSlip : public UniaxialMaterial
{
 public:
  LadrunoBondSlip(int tag, double tau_max, double s1, double s2, double s3,
                  double tau_f, double alpha, double Gf, double s0);
  // J.A. Abell (ladruño): the opt-in cyclic / IMPL-EX modes (see the .cpp)
  void setCyclic(bool on, double fric, double E0user);
  void setImplex(bool on);
  void setCapTangent(double r);
  LadrunoBondSlip();
  ~LadrunoBondSlip();

  const char* getClassType(void) const { return "LadrunoBondSlip"; }

  int setTrialStrain(double strain, double strainRate = 0.0);
  double getStrain(void)         { return Tslip; }
  double getStress(void)         { return Tstress; }
  double getTangent(void)        { return Ttangent; }
  double getInitialTangent(void) { return k0; }

  int commitState(void);
  int revertToLastCommit(void);
  int revertToStart(void);

  UniaxialMaterial* getCopy(void);

  int sendSelf(int commitTag, Channel& theChannel);
  int recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker& theBroker);

  void Print(OPS_Stream& s, int flag = 0);

  Response* setResponse(const char** argv, int argc, OPS_Stream& s);
  int getResponse(int responseID, Information& matInfo);

  // WP-267: parameters (tau_max s1 s2 s3 tau_f alpha Gf s0) and DDM
  // sensitivities by dual numbers: the backbone and the slider are templated
  // (LadrunoBondSlipKernel.h); one Dual<1> pass seeded on the active parameter
  // and on the stored history sensitivities gives d(tau)/d(theta).
  int setParameter(const char** argv, int argc, Parameter& param);
  int updateParameter(int parameterID, Information& info);
  int activateParameter(int parameterID);
  double getStressSensitivity(int gradIndex, bool conditional);
  double getTangentSensitivity(int gradIndex);
  double getInitialTangentSensitivity(int gradIndex);
  int    commitSensitivity(double strainGradient, int gradIndex, int numGrads);

 private:
  // --- backbone parameters (s3 may be overridden by Gf) ---
  double tau_max, s1, s2, s3, tau_f, alpha, Gf, s0;
  double k0;                 // initial (linear-segment) stiffness = envelope'(0+)

  // WP-267: the RAW user inputs, as given (s0 = 0 => default 0.1*s1). setDerived
  // derives the effective values above from these, never from themselves, so
  // updateParameter cannot ratchet a clamp (s1 1.0 -> 1.3 -> 1.0 used to leave
  // s2 = 1.3). derivedTwice: this instance was made by getCopy, whose constructor
  // derives from the ORIGINAL's effective values, i.e. derive(derive(raw)); it is
  // kept so the copy's values stay bit-identical (issue #1178: derive is not
  // idempotent; derive^3 == derive^2, checked in tests/ladruno_bondslip_dual_check.cpp).
  double tau_max_u, s1_u, s2_u, s3_u, tau_f_u, alpha_u, Gf_u, s0_u;
  bool   derivedTwice;
  bool   ddmBranchWarned;    // WP-267: one-time warning, DDM on the plateau / slider

  void setDerived(void);     // compute s0 default, k0, and Gf-override of s3
  double envelope(double a) const;      // backbone for a = |slip| >= 0
  double envelopeTangent(double a) const;

  // --- committed state ---
  double Cslip;              // committed slip
  double Cstress;            // committed bond stress
  double CslipMaxAbs;        // max |slip| reached on the envelope (damage memory)
  double Cwork;              // committed cumulative bond work per area, ∫tau ds

  // --- trial state ---
  double Tslip;
  double Tstress;
  double Ttangent;
  double TslipMaxAbs;
  double Twork;              // trial cumulative bond work (trapezoidal increment)

  // WP-267: DDM. parameterID is set by activateParameter (0 = not this material's).
  // SHV holds, per gradient, [d Cslip, d Cstress, d CslipMaxAbs]; empty until
  // the first commitSensitivity (=> zero history).
  int parameterID;
  static const int SHV_N = 3;
  std::vector<double> SHV;
  void fillKernelParams(ladruno_bond_slip::ParamsT<double>& p) const;
  // the same block in Dual<1>, the active parameter seeded and setDerived re-run
  void seededParams(ladruno_bond_slip::ParamsT<ladruno_dual::Dual<1> >& p) const;
  // one Dual<1> pass at the CURRENT trial slip: seeds the active parameter, the
  // stored history sensitivities of gradIndex and strainGradient on the slip.
  void sensitivityPass(int gradIndex, double strainGradient,
                       double& dStress, double& dTangent, double* dTrialState);

  // ---- J.A. Abell (ladruño): opt-in modes, off by default ----------------
  // -cyclic: Eligehausen-Popov-Bertero (1983) style reversals. The bond moves
  //   at k0 between two caps, one per slip direction. Below that direction's
  //   peak slip the cap is max(tau_fr, (1-d) tau(peak) + k0 (s - peak)): a
  //   friction plateau, then a stiff reload into the previous peak (pinching).
  //   Beyond the peak it is the damaged envelope (1-d) tau(s). The damage
  //   d = 1 - exp(-1.2 (E/E0)^1.1) grows with the bond energy E dissipated off
  //   the virgin envelope (friction, reloading; EPB eq. 7), so a monotonic pull
  //   follows the undamaged backbone; E0 = area under the backbone up to s3
  //   unless given. d is solved with the trial state (implicit, consistent
  //   tangent); with -implex it is that of the last committed step.
  //   tau_fr = (1-d) fric tau_f min(1, tau(min(peak, s1))/tau_max).
  // -implex: once a peak slip is in the softening range (> s2), the step uses
  //   the peak extrapolated from the last two steps, with the cap held fixed
  //   over the step, so the reported tangent is never negative. The peaks are
  //   updated with the converged slip at commit (Oliver et al. 2008).
  // -capTangent r: tangent reported on a flat cap (friction, plateau, IMPL-EX
  //   cap) = r k0 (default 1, as the default model). Only for -cyclic/-implex.
  bool   cyclic, implex;
  double cycFric, cycE0_u, E0, capTan;
  double CspP, CspN, CspPprev, CspNprev, Cdt, Cdiss;   // committed
  double TspP, TspN, Tdt, Tdiss;                       // trial
  double Cdam, Tdam;         // dissipation that drives the damage (off the virgin envelope)
  bool   ddmModeWarned;
  bool   extended(void) const { return cyclic || implex; }
  double damageOf(double diss) const;
  void   computeE0(void);
  // cap on the side of the slip direction: a = slip in that direction, peak =
  // the peak used this step, om = 1-d, tfr = friction stress
  // tfr0 = friction stress per unit om; dom = d(cap)/d(om); env = on the virgin envelope
  double capValue(double a, double peak, double om, double tfr0, double& tan, bool& virgin,
                  double& dom, bool& env) const;
  void   trialExtended(double slip);
  // one evaluation of the trial branch at a given om (= 1 - d)
  struct Branch { double tau, Ts, Tom, spP, spN; bool env; };
  void   branchAt(double slip, double om, double pP, double pN, double tfr0, Branch& b) const;
  double damageSlope(double diss) const;   // dd/dE

  // ladrunoSnapshot (ladrunoSaveState / ladrunoRestoreState / ladrunoClearState [slot])
  struct SnapSaved {
    double Cslip, Cstress, CslipMaxAbs, Cwork;
    double CspP, CspN, CspPprev, CspNprev, Cdt, Cdiss;
    double Tslip, Tstress, Ttangent, TslipMaxAbs, Twork, TspP, TspN, Tdt, Tdiss;
    double Cdam, Tdam;
  };
  LadrunoStateSlots<SnapSaved>* snap;   // null until a snapshot is taken
};

#endif
