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

// Ladruno: reinforced-concrete plastic-damage nDMaterial (Phase 1 of the RC
// shell stack, ADR 19_ladruno_rc_shell_adr.md). Thin OpenSees-facing view over
// the header-only LadrunoRCKernel.h (the single source of the constitutive
// update, shared "one core, many views" exactly like LadrunoJ2 + LadrunoJ2Kernel).
//
// One self-contained class drives every dimensional view via a `dim` mode: the
// 3D return runs on the full 6-component tensor; PlaneStress/PlateFiber enforce
// the out-of-plane sigma_33 = 0 by a guarded nested Newton on eps_33 + static
// condensation of the 33 dof. The shell path is LayeredShellFiberSection ->
// getCopy("PlateFiber") (order 5).
//
// Keeps ASDConcrete3D's plastic-damage spine; adds MCFT compression softening
// on the STRENGTH axis (beta = 1/(0.8+170 eps_1)).  betaOn=false => byte-faithful
// to ASDConcrete3D.  ENGINEERING-shear convention (matches ASDConcrete3D), so the
// view does NO tensor<->engineering factor conversions.  classTag 33015.
// Written: N. Mora-Bowen (Ladruno), 2026.

#ifndef LadrunoRCConcrete_h
#define LadrunoRCConcrete_h

#include <NDMaterial.h>
#include <Matrix.h>
#include <Vector.h>
#include "LadrunoRCKernel.h"

class LadrunoRCConcrete : public NDMaterial {
 public:
  // dimensional views (element-facing ordering, engineering shear)
  enum { DIM_3D = 0,        // {00,11,22,01,12,02}      order 6
         DIM_PSTRESS,       // {00,11,01}  sig33=0      order 3
         DIM_PLATEFIBER,    // {00,11,01,12,02} sig33=0 order 5
         DIM_BEAMFIBER };   // {00,01,02}, lateral {11,22,12} balanced against ties, order 3 (WP-243)

  LadrunoRCConcrete();
  LadrunoRCConcrete(int tag, const ladruno_rc_kernel::Params& P, double rho, int dimMode = DIM_3D);
  ~LadrunoRCConcrete();

  const char* getClassType(void) const { return "LadrunoRCConcrete"; }

  int setTrialStrain(const Vector& strain);
  int setTrialStrain(const Vector& v, const Vector& r);
  int setTrialStrainIncr(const Vector& v);
  int setTrialStrainIncr(const Vector& v, const Vector& r);

  const Matrix& getTangent(void);
  const Matrix& getInitialTangent(void);
  const Vector& getStress(void);
  const Vector& getStrain(void);

  int commitState(void);
  int revertToLastCommit(void);
  int revertToStart(void);

  NDMaterial* getCopy(void);
  NDMaterial* getCopy(const char* type);
  const char* getType(void) const;
  int getOrder(void) const;

  // Ladruno WP-259 (Ladruno_implementation/259_thread_safe_concretes.md §2.2, §4): every worker-path
  // method touches only this instance (its Params backbones are fixed arrays, regularized in place
  // once), the pure kernel, thread_local ops_TheActiveElement and read-only ops_Dt; no process-wide
  // accumulator; every worker print is guarded. Admitted for every option on ThreeDimensional,
  // PlaneStress and PlateFiber; BeamFiber stays serial (no threaded host requests it; not gated).
  bool ladrunoThreadSafeUpdate(void) const { return dim != DIM_BEAMFIBER; }
  bool ladrunoThreadSafeForm(void) const { return this->ladrunoThreadSafeUpdate(); }

  double getRho(void) { return rho; }

  int sendSelf(int commitTag, Channel& theChannel);
  int recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker& theBroker);
  void Print(OPS_Stream& s, int flag = 0);

  Response* setResponse(const char** argv, int argc, OPS_Stream& s);
  int getResponse(int responseID, Information& matInfo);

  // Ladruno WP-274: the runtime tangent switch -- `dualTangent` (and the umbrella
  // `exactTangent`) 1 = tangentMode 3 (dual), 0 = the constructor's robust mode.
  int setParameter(const char** argv, int argc, Parameter& param);
  int updateParameter(int parameterID, Information& info);

 private:
  // Ladruno WP-274: the mode `dualTangent 0` returns to -- the constructor's
  // (0 default, 1 -secant, 2 -numericalTangent; 0 when built -dualTangent).
  // On the wire (schema v10) and copied by getCopy, so a runtime switch survives
  // a database round trip and comes back to the same robust mode.
  int tanModeRobust;
  ladruno_rc_kernel::Params P;       // material constants + backbones (kernel-side)
  ladruno_rc_kernel::RCHist histN;   // committed history
  ladruno_rc_kernel::RCHist histTr;  // trial history (overwritten each integrate)
  double rho;

  // dimensional view
  int    dim;
  int    ncomp;
  int    vmap[6];
  bool   condense;
  double cEps33;                     // committed out-of-plane strain (condensed modes)
  // Ladruno WP-243 BeamFiber view: lateral block solved against the ties (driveBeamFiber)
  bool   confined;
  double tieEpN[2], tieEpTr[2];      // committed / trial tie plastic strains (y, z)
  double tieSig[2];                  // trial tie bar stresses (y, z), for recorders
  int    bfIters;                    // Newton iterations of the last lateral solve
  int    bfWarned;                   // non-convergence messages printed (rate limit, not serialized)
  int    ccBinds;                    // 1 when the Model C crack check binds at the last trial
  int    lateralRoot;                // WP-247: 0 Newton | 1 root scan | 2 -lateralNoRoot modelC (last trial)

  // working state (engineering shear; stress = true stress)
  double strain6[6];
  double stress6[6];
  double Dtan[6][6];
  int    status;

  // IMPL-EX runtime (config lives in P.implex* so getCopy propagates it)
  double implexError;              // last |dt_explicit - dt_implicit| (max over dt,dc)
  double dtime_n, dtime_n_commit, dtime_0;
  bool   commitDone;

  // Phase 3b: crack-band regularization latch (config in P.autoReg/P.lchRef; getCopy propagates)
  bool   regularizationDone;       // latched once at first setTrialStrain (mirror ASDConcrete3D)
  double regLch;                   // characteristic length used for regularization (diagnostic)
  bool   regWarned;                // loud-fail message emitted once (transient, not serialized)
  int    regularizeIfNeeded(void); // resolve lch (element or -lch) + regularize ht/hc once; -1 loud-fail

  // helpers
  void setupDim(void);
  void integrate(bool do_implex, double tfac, bool do_tangent = true);   // do_tangent: Ladruno WP-263
  void condenseTangent(void);
  void resetViewTangent(void);       // elastic tangent of the current view (condensed / confined)
  double implexTimeFactor(void) const;

  // element-facing return buffers
  Vector stressOut;
  Vector strainOut;
  Matrix tangentOut;
};

#endif
