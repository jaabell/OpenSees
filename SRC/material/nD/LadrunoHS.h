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

// Ladruno: LadrunoHS -- Hardening Soil (Schanz, Vermeer & Bonnier 1999) and
// Hardening Soil with Small-Strain Stiffness (HSsmall, Benz 2007) nDMaterial
// with selectable Lode-angle cross-section (-lodeShape mc vs -lodeShape mn,
// Panteghini & Lagioia 2014).
//
// One self-contained class drives all dimensional views (ThreeDimensional,
// PlaneStrain, AxiSymmetric, PlaneStress, PlateFiber) via a `dim_` mode.
// Backed by the OpenSees-free C++17 constitutive kernel LadrunoHSKernel.h.
//
// See Ladruno_implementation/210_ladruno_hs_plan.md. classTag 33029.
// Written: N. Mora-Bowen (Ladruno), 2026.

#ifndef LadrunoHS_h
#define LadrunoHS_h

#include <NDMaterial.h>
#include <Matrix.h>
#include <Vector.h>
#include <LadrunoHSKernel.h>
#include <LadrunoImplexClock.h>   // Ladruno WP-291 (G16): the WP-217 IMPL-EX step-ratio clock

class LadrunoHS : public NDMaterial {
 public:
  enum {
    DIM_3D = 0,          // {00,11,22,01,12,02}      order 6
    DIM_PSTRAIN,         // {00,11,01}  (eps22=0)    order 3
    DIM_AXISYM,          // {00,11,22,01}            order 4
    DIM_PLATEFIBER,      // {00,11,01,12,20} sig22=0 order 5
    DIM_PSTRESS          // {00,11,01}  sig22=0      order 3
  };

  LadrunoHS();
  LadrunoHS(int tag,
            const LadrunoHSKernel::HSParams& params,
            double rho = 0.0,
            int dimMode = DIM_3D,
            int stage = 1,
            bool implex = false,
            bool hasSig0 = false,
            const double sig0Comp[6] = nullptr,
            int implexOpts = 0);   // Ladruno WP-260c2 / WP-291: IMPLEX_* bits (need implex)
  // WP-260c2: -implexGe frozen; WP-291 (G16): -implexClock pseudo (the IMPL-EX correction scaled by the step
  // ratio f = dt/dt_n of LadrunoImplexClock). On the wire as implexOptsWord() << 1: slot 30 bits 1 and 2.
  enum { IMPLEX_FREEZE_GE = 1, IMPLEX_CLOCK_PSEUDO = 2 };
  ~LadrunoHS() override;

  const char* getClassType(void) const override { return "LadrunoHS"; }

  int setTrialStrain(const Vector& v) override;
  int setTrialStrain(const Vector& v, const Vector& r) override;
  int setTrialStrainIncr(const Vector& v) override;
  int setTrialStrainIncr(const Vector& v, const Vector& r) override;

  const Matrix& getTangent(void) override;
  const Matrix& getInitialTangent(void) override;
  const Vector& getStress(void) override;
  const Vector& getStrain(void) override;
  double getStressZZ(void) override;

  int commitState(void) override;
  int revertToLastCommit(void) override;
  int revertToStart(void) override;

  NDMaterial* getCopy(void) override;
  NDMaterial* getCopy(const char* type) override;
  const char* getType(void) const override;
  int getOrder(void) const override { return ncomp_; }

  double getRho(void) override { return rho_; }

  // Ladruno WP-232k (MPM soil particles, tests/mpm_soil_interface.md D4): the MPM host
  // refuses -sig0/-sig03 at particles (D6) and admits a symmetric system only under
  // -implex without small strain (D15, amended by WP-268: implexTangentIsSymmetric below).
  bool usesImplex(void) const { return implex_; }
  // WP-268: under -implex the tangent is the exact derivative of the extrapolated map. For
  // HS it is C_e(Gur s_n), symmetric; for HSsmall (G0_ref > Gur_ref) it is C_e(G_sec) +
  // (kappa deps_v m + 2 deps_dev) (x) dG_sec/deps, UNSYMMETRIC (the MPM host reads this,
  // LadrunoMPMSoil.cpp unsymmetricSoil, D15).
  // WP-260c2: -implexGe frozen makes the HSsmall IMPL-EX tangent C_e(Ge frozen), symmetric.
  bool implexTangentIsSymmetric(void) const {
    return implex_ && (implexFreezeGe_ || !(params_.use_small_strain && params_.G0_ref > params_.Gur_ref));
  }
  // Ladruno WP-260c2 (Contract #1b, on the existing API): the IMPL-EX error of the last commit,
  // |dsig_p_trial - dsig_p_n| / max(|sig_impl|, p_ref * 1e-6): the extrapolated plastic correction the step ran on vs
  // the implicit one it committed, relative to the implicit stress. 0 without -implex. WP-291 (G16): under
  // -implexClock pseudo the correction the step ran on is f dsig_p_n (|sigma reported - sigma implicit| / |sigma implicit|).
  double getImplexError(void) const { return implexError_; }
  int implexOptsWord(void) const {           // WP-260c2 / WP-291: the IMPLEX_* bits this instance runs with
    return (implexFreezeGe_ ? IMPLEX_FREEZE_GE : 0) |
           (implexClock_.mode == LadrunoImplexClock::PSEUDO ? IMPLEX_CLOCK_PSEUDO : 0);
  }
  bool hasInitialStress(void) const { return has_sig0_; }
  // Ladruno WP-282 (G04): true for the runtime initial-stress tokens (K0y, K0z, initStress11/22/33/
  // 12/23/13 and the alias initStress31), setParameter ids 15-22. The MPM host and the mode-A
  // particle element refuse them at particles (WP-232k D6), from the same table as setParameter.
  static bool isInitialStressToken(const char* s);

  int sendSelf(int commitTag, Channel& theChannel) override;
  int recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker& theBroker) override;
  void Print(OPS_Stream& s, int flag = 0) override;

  int setParameter(const char** argv, int argc, Parameter& param) override;
  int updateParameter(int parameterID, Information& info) override;

  // Ladruno WP-258: re-entrant on DIFFERENT instances for every option (HS,
  // -smallStrain, -implex, -sigmat, -sig0/-sig03; every dimension mode). The
  // kernel (LadrunoHSKernel.h) is pure -- stack arrays and a const HSParams& --
  // the return buffers are per instance, IMPL-EX state is per instance, nothing
  // on these paths writes opserr or throws, and the tag-stage registry is read
  // through an atomic generation (written only on the main thread). Audit:
  // Ladruno_implementation/258_thread_safe_soil_materials.md section 2.3.
  // WP-282 (G04): the runtime initial-stress writes run in updateParameter on the main thread
  // and write this instance only; the projection of a written point at the 0 -> 1 flip
  // (projectInitialStress, inside the lazy applyStageTransition) is per instance and pure.
  // WP-282 (G19): stage1Committed_ and the small-strain reset are per instance: the flag is
  // written in commitState by the thread committing this instance's element (and on the main
  // thread by initStartState, getCopy, recvSelf) and read only in updateParameter, on the main
  // thread after the threaded loops joined; resetSmallStrainHistory runs from updateParameter.
  // WP-282 G06: the strength-reduction state, the refusal counters and params_.user_K0nc /
  // zero_step_return are per instance, written only by updateParameter / recvSelf / getCopy on
  // the main thread; a worker reads only params_.zero_step_return, through the kernel's const
  // HSParams&. No tag-wide state, so the WP-258 registry rule is not involved.
  // WP-285 (G14): -substep's driver (return_map_3d_comp_substep) is pure like the map it wraps:
  // locals only (the schedule vector, temporary states, the FD tangent), nothing static, no step
  // size remembered between calls. substepInfo_ is per instance, written only by this instance's
  // integrate3D (the thread updating its element) and read by getResponse on the main thread.
  // WP-291 (G16): -implexClock pseudo reads the global ops_Dt in integrate3D on a worker thread. ops_Dt is
  // written by Domain::update on the main thread before the threaded element loops and only read inside
  // them; the latch it feeds (implexClock_, implexDtCommit_, implexFactor_) is per instance, written by the
  // thread updating / committing this instance's element. The WP-217 hinge pattern; no tag-wide state.
  bool ladrunoThreadSafeUpdate(void) const override { return true; }
  bool ladrunoThreadSafeForm(void) const override { return true; }

  Response* setResponse(const char** argv, int argc, OPS_Stream& s) override;
  int getResponse(int responseID, Information& matInfo) override;

 private:
  void setupDim(void);
  void syncStageFromRegistry(void);
  void applyStageTransition(int newStage);
  void resetSmallStrainHistory(void);  // WP-282 (G19): PLAXIS "Reset small strain", this point
  void initStartState(void);  // WP-282 (G02): the start state; revertToStart minus the ISA guard
  int  initialStressWrite(int parameterID, double value);  // WP-282 (G04): ids 15-22
  // WP-282 review (finding 1): sigma_v for G03's K0nc-line construction: the axis of a K0y / K0z
  // write, else -vertical, else -1 (none: the kernel takes sigma_1); a tensile value counts as 0.
  double verticalStressOf(const double s[6]) const;
  int  refuseUpdate(int parameterID);  // WP-282 G06: count a refused update, return -1 (no print)
  int  strengthReductionUpdate(double F);  // WP-282 G06: id 30, `Msf`
  void copyStrengthReductionFrom(const LadrunoHS& o);  // WP-282 G06: getCopy / getCopy(type)
  int  integrate3D(const double epsComp[6]);
  void condenseTangent(double D[6][6]) const;
  void buildInitialTangent6x6(double Kt[6][6]) const;

  LadrunoHSKernel::HSParams params_;
  double rho_;
  int    dim_;
  int    ncomp_;
  int    vmap_[6];
  bool   condense_;
  int    stage_;       // 0 = elastic gravity stage; 1 = elastoplastic HS/HSsmall
  bool   implex_;      // Oliver et al. (2008) IMPL-EX explicit-implicit scheme
  bool   has_sig0_;
  double sig0_comp_[6];
  // Ladruno WP-282 (G04): sig0_comp_ came from a runtime write (ids 15-22); such a point is
  // projected onto the admissible set at the 0 -> 1 flip and on a stage-1 revertToStart.
  bool   sig0_written_;
  int    sig0_vaxis_;   // vertical axis of the last K0y / K0z write: 0 none, 1 y, 2 z (kernel index)

  // Committed state & trial state (compression-positive inside kernel):
  LadrunoHSKernel::HSState st_n_;
  LadrunoHSKernel::HSState st_trial_;
  LadrunoHSKernel::ActiveRegime regime_n_;
  LadrunoHSKernel::ActiveRegime regime_trial_;
  double dsig_p_n_[6];        // committed plastic stress correction for IMPL-EX
  double dsig_p_trial_[6];    // trial plastic stress correction for IMPL-EX
  double sig_impl_trial_[6];  // implicit return-map trial stress for IMPL-EX commit
  double cEps22_comp_;        // committed out-of-plane compressive strain in condensed modes
  double Dtan_[6][6];         // 6x6 trial algorithmic tangent
  double Dtan_n_[6][6];       // 6x6 committed algorithmic tangent
  double d22Slope_;           // sigma_33 condensation Newton slope (WP-268: pre-IMPL-EX-fix Dtan_[2][2])
  bool   refused_;            // WP-99 commit-refusal latch when setTrialStrain fails
  // Ladruno WP-260c2. -implexGe frozen (G-OPT, HSsmall): the IMPL-EX predictor's Ge is the committed one
  // (implex_predictor_3d_comp freezeGe), so a step is linear and the IMPL-EX tangent symmetric.
  bool   implexFreezeGe_;
  double implexError_;        // getImplexError()
  // Ladruno WP-291 (G16): -implexClock. The mode (STEP default: the correction as before, bit for bit;
  // PSEUDO: f = dt/dt_n latched at the first trial with a nonzero ops_Dt, no cap (NO_CAP: owner decision 2026-12-11,
  // the WP-217 users keep their cap of 2), 1 with no ratio),
  // the dt recorded at the last commit (on the wire, double 84) and f of the last stage-1 IMPL-EX trial
  // (trial-only, 1 in step mode; implexError uses it). Response `implexClock` (id 19).
  LadrunoImplexClock implexClock_;
  double implexDtCommit_;
  double implexFactor_;
  // WP-282 (G19): this instance committed a step at stage 1 since construction or the last
  // re-initialising revertToStart (initStartState). Gates the stage 1 -> 0 refusal. On the wire
  // (slot 30 bit 4, review finding 2); a pre-WP-282 database restores it as (stage_ == 1).
  bool   stage1Committed_;
  // Ladruno WP-282 G06: phi-c strength reduction (runtime `Msf`, setParameter id 30). 0 = off,
  // 1 = active (srf_factor_ = the last accepted F), -1 = lost: restored from a database written
  // during a reduction (the factor and the references are not on the wire; Msf is refused).
  int    srf_state_;
  double srf_factor_;
  double srf_phi_ref_, srf_c_ref_, srf_psi_ref_, srf_sigt_ref_;   // captured at the first Msf
  // Ladruno WP-282 G06: recognised-but-refused runtime updates of this instance (the
  // `updateRefusals` response; #1204: the commands discard the refusal). Not on the wire.
  int    nUpdateRefusals_;
  int    lastRefusedParam_;
  // Ladruno WP-285 (G14): -substep diagnostics of this instance's last trial call (the
  // `substepStats` response, id 18), reset at each integrate3D call. Trial-only: not committed,
  // not on the wire, not copied (a copy starts at zero).
  LadrunoHSKernel::HSSubstepInfo substepInfo_{};
  bool   registered_in_tag_map_;  // tracks ref-counted registration in ladrunoHSTagStageMap()
  unsigned long long stageGenSeen_;  // Ladruno WP-258: registry generation at this instance's last sync

  // Element-facing return buffers (sized to ncomp_):
  Vector stressOut_;
  Vector strainOut_;
  Matrix tangentOut_;
  Matrix initTangentOut_;
};

void* OPS_LadrunoHS(void);
void* OPS_LadrunoHSSmall(void);

#endif  // LadrunoHS_h
