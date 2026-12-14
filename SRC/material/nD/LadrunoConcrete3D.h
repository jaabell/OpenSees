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

// Ladruno: CDPM2-grade solid-concrete plastic-damage nDMaterial (3D). A thin OpenSees
// wrapper over the header-only, OpenSees-free LadrunoConcrete3DKernel.h (the SAME verified
// core that the g++ oracle-numeric-dump self-check pins to the numpy oracle). The kernel
// carries: an effective-stress Menetrey-Willam 3-invariant surface (friction m0, eccentricity
// e from Kupfer fcc/fc, Willam-Warnke Lode r), confinement-aware hardening (qh1/qh2/kappa_p +
// ductility xh), non-associated flow (dilatancy Df), a semi-implicit return map, and the dual
// scalar damage omega_t/omega_c on the spectral tension/compression split with crack-band Gf/Gc
// regularization + automatic unilateral crack-closure. See
// Ladruno_implementation/31_ladruno_concrete3d_adr.md. classTag 33017.
//
// SCOPE: all dimensional views ("ThreeDimensional" + the Phase-2 reduced PlaneStrain /
// AxiSymmetric / PlateFiber / PlaneStress) are served by this ONE class through a `dim` mode
// (the LadrunoJ2 "one core, many views" doctrine): the kernel return map always runs on the full
// 6-component tensor, and the element-facing strain/stress/tangent are mapped to the reduced
// ordering. The element requests a view via getCopy(type); the OPS parser always builds the 3D
// prototype. PlaneStress / PlateFiber enforce the out-of-plane sigma_22 = 0 by a nested Newton on
// eps_22 + static condensation of the 33 dof (de Souza Neto et al. sec 9.2.3). The finite-strain
// view is also free via nDMaterial LogStrain wrapping the 3D material. Tier-1 implicit only
// (IMPL-EX / Duvaut-Lions viscosity are P3). The CDPM2 consistent tangent is NON-SYMMETRIC
// (non-associated flow + the semi-implicit theta-freeze even associated) => use an UNSYMMETRIC
// solver (e.g. `system FullGeneral` / `UmfPack`); the parser warns. NB unconfined plane-STRESS
// softening is snap-backy and the sigma_22 = 0 nested Newton can stall on the post-peak limit
// point (Tier-3 explicit territory) — the reduced views are robust pre-peak / under confinement.
//
// Tensor convention (LadrunoJ2 lineage): the kernel stores symmetric tensors as 6 components
// {00,11,22,01,12,02} with TRUE tensor off-diagonals. The element passes ENGINEERING shear
// strain (gamma = 2 eps), so the wrapper halves the shear strains on the way in and doubles
// them on the way out; stresses are true components (no factor). The kernel tangent is in the
// tensor convention (dsig_ij = 2G deps_ij), so its shear COLUMNS are halved to give the
// element's d(sigma)/d(engineering strain).
//
// Written: N. Mora-Bowen (Ladruno), 2026.

#ifndef LadrunoConcrete3D_h
#define LadrunoConcrete3D_h

#include <NDMaterial.h>
#include <Matrix.h>
#include <Vector.h>

namespace Ladruno { namespace Concrete3D { struct TangentPlan; struct Params; struct State; } }   // WP-260c2

class LadrunoConcrete3D : public NDMaterial {
 public:
  // dimensional views (element-facing ordering, engineering shear)
  enum { DIM_3D = 0,         // {00,11,22,01,12,02}      order 6
         DIM_PSTRAIN,        // {00,11,01}  (eps22=0)    order 3
         DIM_AXISYM,         // {00,11,22,01}            order 4
         DIM_PLATEFIBER,     // {00,11,01,12,02} sig22=0 order 5
         DIM_PSTRESS,        // {00,11,01}  sig22=0      order 3
         DIM_BEAMFIBER };    // {00,01,02}  P5 confined  order 3  (lateral 11,22,12 condensed vs the hoop)

  LadrunoConcrete3D();
  LadrunoConcrete3D(int tag, double E, double nu, double fc, double ft, double Gf, double Gc,
                    double e, double Df, double As,
                    double qh0, double Hp, double Ah, double Bh, double Ch, double Dh,
                    double rho, double lch, bool autoReg, bool implex = false,
                    double eta = 0.0, int ctTemper = 0,
                    double hoopK = 0.0, double hoopFy = 1.0e30, int dimMode = DIM_3D,
                    int tensionLaw = 1, double epsFcUser = 0.0, int flowPotential = 1,
                    int compDrive = 1, bool verbose = false, int tcTemper = 2, int subIncrMode = 0,
                    double omegaDead = 0.998, bool eagerTangent = false);
  LadrunoConcrete3D(const LadrunoConcrete3D&) = delete;              // WP-260c2: owns tanPlan
  LadrunoConcrete3D& operator=(const LadrunoConcrete3D&) = delete;
  ~LadrunoConcrete3D();

  const char* getClassType(void) const { return "LadrunoConcrete3D"; }

  int setTrialStrain(const Vector& strain);
  int setTrialStrain(const Vector& v, const Vector& r);
  int setTrialStrainIncr(const Vector& v);
  int setTrialStrainIncr(const Vector& v, const Vector& r);

  const Matrix& getTangent(void);
  const Matrix& getInitialTangent(void);
  const Vector& getStress(void);
  const Vector& getStrain(void);
  double getStressZZ(void);      // plane-strain sigma_zz (NaN in other dims)
  int getElasticStrainStress(Vector& s);   // WP-289 (#1257): the committed EFFECTIVE stress (reduced view)

  int commitState(void);
  int revertToLastCommit(void);
  int revertToStart(void);

  NDMaterial* getCopy(void);
  NDMaterial* getCopy(const char* type);
  const char* getType(void) const;          // dim-dependent (see .cpp)
  int getOrder(void) const { return ncomp; }

  // Ladruno WP-259 (Ladruno_implementation/259_thread_safe_concretes.md §2.1, §4): every worker-path
  // method touches only this instance, the pure kernel, thread_local ops_TheActiveElement and read-only
  // ops_Dt; the one process-wide warning budget is atomic and every worker print is guarded. Admitted
  // for every option on the views a threaded host requests and the determinism gate runs
  // (ThreeDimensional, PlaneStrain, PlaneStress, PlateFiber); AxiSymmetric and BeamFiber stay serial
  // (no threaded host requests them, so they are not gated).
  bool ladrunoThreadSafeUpdate(void) const { return dim != DIM_AXISYM && dim != DIM_BEAMFIBER; }
  bool ladrunoThreadSafeForm(void) const { return this->ladrunoThreadSafeUpdate(); }

  double getRho(void) { return rho; }

  int sendSelf(int commitTag, Channel& theChannel);
  int recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker& theBroker);
  void Print(OPS_Stream& s, int flag = 0);

  Response* setResponse(const char** argv, int argc, OPS_Stream& s);
  int getResponse(int responseID, Information& matInfo);

  // Ladruno WP-289 (ADR-288): IMPL-EX options set after construction (the parser, getCopy). control = -implexControl
  // tol tmin (the trial-time companion plus the error rule, refusing at the trial); testFallbackEvery = a TEST hook
  // (-implexTestFallback k, not serialized): every k-th deferred commit of this instance treats its companion as failed.
  void setImplexOptions(bool control, double tol, double tmin, int testFallbackEvery);

 private:
  // ---- material parameters (POSITIVE strengths; compression negative) ----
  double E, nu, fc, ft;        // elasticity + uniaxial strengths
  double Gf, Gc;               // tensile / compressive fracture energies (crack-band)
  double ecc, m0;              // deviatoric eccentricity + derived friction
  double Df;                   // dilatancy (non-associated flow)
  double As;                   // confinement-ductility amplitude (Eq.56)
  double qh0, Hp;              // hardening (Eq.30-31)
  double Ah, Bh, Ch, Dh;       // ductility-measure params (Eq.33-36)
  double rho;                  // mass density
  double lchFixed;             // characteristic length when -autoRegularization is OFF
  bool   autoReg;              // pull lch from the active element each step
  bool   implex;               // Tier-2 IMPL-EX (P3 robustness; default OFF = Tier-1 implicit)
  double eta;                  // Duvaut-Lions viscoplastic relaxation time (P3; default 0 = inviscid)
  int    ctTemper;             // P2h compression->tension damage temper: 0=none 1=alphat 2=proj (default none)
  // P5 confined-fiber view (DIM_BEAMFIBER, §4.6): the passive transverse-steel hoop spring the lateral
  // condensation balances. hoopK = confining stiffness d(p_conf)/d(eps_lat) (>=0; 0 => free reduction =
  // plain BeamFiber); hoopFy = hoop yield (caps p_conf). Circular/spiral hoops (symmetric two-normal).
  double hoopK, hoopFy;
  // WP concrete3d-oracle-diagnosis: tensile softening law (1 = CDPM2 bilinear Eq.58, the DEFAULT; 0 = the
  // legacy exponential) and the compressive softening mapping. epsFcUser > 0 (-epsFc) = the direct CDPM2
  // eps_fc (bypasses Gc); else Gc is the PHYSICAL compressive fracture energy per unit area: eps_fc is
  // obtained from the uniaxial-compression energy table g(eps_fc) (built once, copied to every copy,
  // serialized) inverted at Gc/lch (cached per lch).
  int    tensionLaw;
  double epsFcUser;
  // B1 (WP concrete3d-flow-potential): plastic potential. 1 = full CDPM2 Eq.22-29 (DEFAULT; Df = the CDPM2
  // dilation constant, must be > 0.5; return-map sub-incrementation on, depth 10); 0 = the legacy v1 flow
  // (m_v = Df m0/(sqrt3 fc), always dilatant; no sub-incrementation — the pre-B1 behaviour).
  int    flowPotential;
  // B2 (WP concrete3d-damage-drive): compressive damage drive. 1 = CDPM2 Eq.47-49/53/55 (DEFAULT: E*kappa_dc vs ft,
  // histories from the start, post-onset fraction); 0 = the legacy fork drive (-sigma_min vs fc).
  int    compDrive;
  bool   verbose;                // -verbose: every final return failure + a per-commit summary of the counters
  int    tcTemper;             // PV20 tension->compression damage temper: 2=proj (default) 0=none (literal CDPM2)
  int    subIncrMode;          // return-map sub-incrementation: 0 = DETERMINISTIC (default; n from the trial overshoot, ladder n->2n->4n), 1 = ADAPTIVE (direct, then halving on failure; the pre-#877-follow-up path)
  double omegaDead;            // dead-point threshold on the committed damage (residual strength fraction 1-omegaDead; see Kernel Params::omegaDead); >= 1 disables
  // return-map diagnostics (cumulative over ALL integrate() calls incl. Newton iterates; getResponse
  // "substeps" / "returnFailures"): nSub = returns rescued by sub-incrementation, nFail = FINAL failures
  // (elastic-trial fallback); *Step = since the last commitState (the -verbose summary).
  double nSub, nFail, nSubStep, nFailStep;
  double gcEfc[8], gcG[8];     // Ladruno::Concrete3D::GC_TABLE_N = 8
  bool   gcTabReady;
  double gcLch, gcEpsFc;       // cache of the last inversion (lch -> eps_fc)
  bool   gcWarned;

  // ---- dimensional view (element-facing ordering; the kernel is always 3D) ----
  int    dim;                  // DIM_*
  int    ncomp;                // element vector order (3..6)
  int    vmap[6];              // reduced index a -> full 6-comp tensor index
  bool   condense;            // enforce sigma_22 = 0 (PlaneStress / PlateFiber)
  bool   confined;             // P5 confined-fiber view: condense {11,22,12} vs the hoop (DIM_BEAMFIBER)
  double cEps22;               // committed out-of-plane tensor strain (condensed modes)

  // ---- committed kernel state (tensor components; shear = TRUE tensor) ----
  double eps_n[6];             // committed total strain
  double sig_n[6];             // committed NOMINAL stress
  double sigEff_n[6];          // committed EFFECTIVE stress (drives the next return)
  double kp_n;                 // committed kappa_p
  double etmax_n;              // committed max equiv-strain history (Eq.43)
  double kdt1_n, kdt2_n;       // committed tensile damage histories (Eq.44-45)
  double kdc_n, kdc1_n, kdc2_n;// committed compressive damage histories (Eq.47-49)
  double sigtmax_n, sigcmax_n; // committed monotone drive maxima (P2g: no-heal cyclic damage)
  double eqc_n, etp_n;         // B2: committed compressive equivalent strain + previous eps_tilde
  // committed IMPL-EX bookkeeping (the implicit damage + per-variable increments + dt, for the next
  // step's extrapolation; unused when !implex)
  double wt_n, wc_n;           // committed IMPLICIT dual damage
  double dwt_n, dwc_n;         // committed implicit damage increments
  double depl_n[6];            // committed implicit plastic-strain increment (tensor)
  double dtn_n;                // committed time step

  // ---- trial state (recomputed each setTrialStrain) ----
  double strain6[6];           // trial total strain (tensor)
  double stress6[6];           // trial NOMINAL stress (true tensor components)
  double sigEff6[6];           // trial effective stress
  double kp_t;
  double etmax_t, kdt1_t, kdt2_t, kdc_t, kdc1_t, kdc2_t;
  double sigtmax_t, sigcmax_t;                         // trial monotone drive maxima (P2g)
  double eqc_t, etp_t;                                 // B2 trial compressive-drive history
  double wt_t, wc_t, dwt_t, dwc_t, depl_t[6], dtn_t;   // trial IMPL-EX bookkeeping
  double Dtan6[6][6];          // trial damaged tangent (kernel TENSOR convention)
  double omegaT, omegaC;       // trial damage variables (for recorders)
  int    lastStatus;           // 0 converged, 2 no-converge (honest off-surface flag) of the LAST integrate()
  bool   trialRefused;         // the last setTrialStrain returned LADRUNO_MATERIAL_REFUSED (rule B); commitState refuses it

  // ---- Ladruno WP-260c2: lazy tangent ----
  // A trial on a non-condensed, non-confined view records what its tangent needs (tanPlan) and forms
  // no tangent; getTangent() forms it from that record on the first request after the trial and keeps it
  // (tanValid) until the next trial or a revert. The condensed views (sigma_22 = 0 Newton) and the
  // confined fibre (lateral Newton) read the tangent inside the trial, so they stay eager. -eagerTangent
  // (a test switch, not serialized) forces the pre-WP eager path on every view.
  bool   eagerTangent;
  bool   tanValid;             // Dtan6 holds the current trial's tangent
  double trialLch, trialEpsFc;            // the last kernel trial's Params inputs (lch, eps_fc)
  double nKernelTrial, nTanForm;          // diagnostics "tangentForms": kernel trials, tangents formed (cumulative)
  Ladruno::Concrete3D::TangentPlan* tanPlan;   // owned (one per instance; getCopy builds a fresh one)

  // ---- Ladruno WP-289 (ADR-288): IMPL-EX companion at commit ----
  // Under -implex (without -implexControl, and not in the confined view) a trial reports the explicit stress and secant
  // only (no return map) and records the strain and dt it used; commitState runs the implicit companion there once and
  // commits its result, or, when the companion fails, the explicit commit (never a refusal: ADR-288 D2). -implexControl
  // keeps the companion in every trial and refuses the trial when the IMPL-EX error exceeds tol while dt >= tmin dt0.
  bool   implexControl;        // -implexControl: the trial-time companion + the error rule (ADR-288 D4)
  double implexTol, implexTmin;
  int    implexTestFallback;   // test hook: every k-th deferred commit falls back (0 = off; not serialized)
  double implexDt0;            // the first dt seen before any commit (-implexControl's tmin reference)
  bool   implexCommitted;      // a commit has happened (implexDt0 is fixed from then on)
  bool   cmpPending;           // a deferred trial recorded the companion's inputs
  double cmpStrain[6], cmpDt;  // the strain and dt of the last kernel trial (the companion's inputs)
  double nImplexFallback;      // explicit commits (cumulative; getResponse "implexFallbacks")
  double nImplexCommit;        // deferred commits (cumulative; drives the test hook)
  double nImplexErrRefusal;    // -implexControl trial refusals on the error rule (cumulative)
  double implexErr, implexErr_t;   // the IMPL-EX damage error of the last commit (+inf on an explicit commit) / trial
  bool   implexDeferred(void) const { return implex && !implexControl && !confined; }
  int    commitImplexCompanion(void);   // the deferred commit's companion + fallback (ADR-288 D1-D3)
  void   fillParams(Ladruno::Concrete3D::Params& p, double lch, double epsFc) const;
  void   fillCommitted(Ladruno::Concrete3D::State& in) const;
  void   absorbKernelOut(const Ladruno::Concrete3D::State& out);   // trial (_t) state <- the kernel's out
  void   noteReturnStatus(int subInfo);                             // nSub/nFail + the budgeted warning

  // helpers
  // One kernel call; returns its status (0 / 2). setTrialStrain returns LADRUNO_MATERIAL_REFUSED when
  // the returned state's call failed or the sigma_22 = 0 loop did not converge (apeGmsh #2617, rule B).
  int  integrate(bool doTangent);
  double compressiveEpsFc(double lch);   // -epsFc, or the Gc-energy table inversion at this lch
  void   ensureGcTable(void);
  void setupDim(void);             // fill ncomp/vmap/condense + size the return buffers
  void condenseTangent(void);      // static condensation of the 33 dof (sigma_22 = 0)

  // element-facing return buffers
  Vector stressOut;
  Vector strainOut;
  Matrix tangentOut;
};

#endif // LadrunoConcrete3D_h
