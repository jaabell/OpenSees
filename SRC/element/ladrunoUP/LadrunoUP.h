/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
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

// Authors: Nicolas Mora Bowen, Guppi (Ladruño)
// Created: 07/2026
//
// LadrunoUP — the unified Biot u-p (solid displacement + pore pressure)
// saturated-porous continuum element of the Ladruno fork (ADR 71, P1).
// ONE element class covers the whole geometry family through the stateless
// shape providers of LadrunoUPShapes.h — (ndm, nNodes) selects the provider:
//   (2,3) T3 · (2,4) Q4 · (3,8) H8 · (2,6) Bézier T6 · (3,10) Bézier Tet10
// P1 gates the Q4 lane end-to-end; T3/H8 gate at P2; the Bézier Taylor–Hood
// lanes (BT6/BTET10, quadratic u + linear vertex p) land at P3 with the
// heterogeneous-ndf plumbing — vertex/carrier nodes run ndf = ndm+1, mid-edge
// nodes ndf = ndm; setDomain validates the split, enforces straight sides
// (affine-map TH precondition), and accepts either BTET10 winding (folding
// dv = w·|detJ| when the pinned node↔L map yields all-negative detJ). All
// coupled-block math (Q/H/S/H̃/f_seep) lives in the shared
// pure kernel LadrunoUPKernel.h — this class does material handling, block
// placement into the OpenSees element APIs, loads/responses/parameters.
//
// THE HONEST-p CONTRACT (ADR 71 §3.2 — the load-bearing divergence from the
// upstream UP-ucsd/UWelements families): the nodal pressure DOF *is* p (not
// ∫p·dt). Blocks split by the time-derivative they multiply:
//
//   getTangentStiff()            [ K  , −Q ; 0 , H ]
//   getInitialStiff()            [ K₀ , −Q ; 0 , H ]   (cached; p-rows NONZERO)
//   getDamp()                    [ C_Ray , 0 ; Qᵀ , S + H̃ ]
//   getMass()                    [ M , 0 ; 0 , 0 ]     (consistent | -lumped HRZ row-sum)
//   getResistingForce()          [ ∫BᵀσʹdV − Q·p − body ; H·p − f_seep ]  (NO rate terms)
//   getResistingForceIncInertia  = resisting + M·ü + getDamp()·v
//                                  (rates from trial nodal vel/accel; the p-slot
//                                   "velocity" is ṗ — integrators never assemble
//                                   damp·vel themselves, the element must)
//   addInertiaLoadToUnbalance    −M·(R·üg), p-slots zeroed
//
// THE TRANSIENT GUARD (WP-275, issue #1180) — -geom corot | hypo only: while
// THIS step's residual was the INCREMENTAL p-row [Qᵀ·Δu_d + (S + αH̃)·Δp]/Δt
// (the incPRowLatched_ latch, stamped with Domain::getCurrentTime() and
// cleared at commit / revert) and the domain step Δt > 0, the p-row rate block
// moves out of getDamp and into getTangentStiff / getInitialStiff as
// (1/Δt)·[Q_effᵀ , S + αH̃]. The incremental terms are functions of the TRIAL
// displacement, so the integrator's c1 (= dU_trial/dU: 1 for Newmark, α for
// the α-methods, which also scale K by α) is exactly their derivative, where
// getDamp's c2 = γ/(βΔt) differs from 1/Δt by γ/β. getDamp's p-rows are zero
// while the guard is on. Domain::commit sets Δt = 0, so an eigen or report
// call after a committed step sees the plain [K, −Q; 0, H]. -geom linear
// never takes the guard (its p-row is the velocity form, exact under c2).
// LIMITS: a RESIDUAL-FIRST algorithm is needed (Newton, ModifiedNewton,
// KrylovNewton, NewtonLineSearch, their -initial forms). Tangent-first ones
// (Linear, ExpressNewton; BFGS / Broyden on their first pass) form K before
// the step's latch exists and keep the pre-WP-275 c2-scaled block, so the
// γ = β workaround still applies to them. Explicit integrators that assemble
// no K (NewmarkExplicit, HHTExplicit, HHTGeneralizedExplicit) under a Newton
// algorithm get zero p-rows (singular): corot | hypo transients need an
// implicit integrator. HALL tangents scale the block by cFactor + iFactor.
//
// Rayleigh is SOLID-ONLY by contract: this class overrides getDamp,
// getResistingForceIncInertia, setRayleighDampingFactors and shadows
// getRayleighDampingForces — C_Ray = αM·M_s + βK·K_s(current) + βK0·K_s(initial)
// + βKc·K_s(committed), u-u block only, with the element keeping its OWN
// committed/initial solid-K copies (never the base-class helpers, which would
// compose βK·getTangentStiff() and inject −Q/H into the damping). Porting
// reference: SSPquadUP.cpp:437–449 — noting it folds betaK0/betaKc onto the
// CURRENT solid K, which we fix here (true K₀/Kc copies).
//
// The effective-stress seam: update() maps trial u → strains → setTrialStrain
// ONLY. p never enters the constitutive update; it acts through Q in assembly.
//
// GEOMETRY METHOD (ADR 78): -geom linear|corot through the SolidTransformation
// seam. corot (3D lanes only — a planar cloud has det(H)=0 in the polar) feeds
// the material the deformational strain B·u_d, globalizes the core-frame TOTAL
// force ∫Bᵀσ′dV − Q·p as ONE vector (K/Q frame consistency is structural, and
// pore pressure feeds K_geo — total-stress prestress), rotates the tangent
// coupling to −R̄Q (damp p-rows (R̄Q)ᵀ), assembles the storage-coupling
// RESIDUAL in the incremental form Qᵀ·(u_d − u_d,committed)/Δt (velocity
// contraction sees the chord's one-signed O(Δθ²)/step volumetric defect, Q̄-amplified
// undrained — ADR 78 §3.3; the incremental form is exactly zero under rigid
// motion), keeps H/S/H̃ in the reference frame (exact under pure rotation for
// skeleton-attached k), and pulls the seepage drive back: drive = Rᵀ(b_f − ü).
// Rayleigh C is rotated as one block (M-part invariant). Linear is
// bit-identical to pre-ADR-78.
//
// The price of honesty: the effective transient tangent is UNSYMMETRIC (−Q and
// Qᵀ live in different matrices) ⇒ general solver required (UmfPack / SuperLU /
// FullGeneral / BandGeneral; MUMPS SYM=0 under MPI). The default ProfileSPD
// silently drops one Q block (parser notices at creation; documented quirk).
//
// See Ladruno_implementation/71_ladruno_up_family_adr.md and
// Ladruno_implementation/_adr71_implementation_plan.md (WP1.A pins).

#ifndef LadrunoUP_h
#define LadrunoUP_h

#include <Element.h>
#include <Matrix.h>
#include <Vector.h>
#include <ID.h>
#include <vector>

class Node;
class NDMaterial;
class Response;
class SolidTransformation;

class LadrunoUP : public Element
{
  public:
    // shape provider dispatch (stateless P0 structs; no virtual provider class)
    enum ShapeKind { SHAPE_NONE = 0, SHAPE_T3, SHAPE_Q4, SHAPE_H8,
                     SHAPE_BT6, SHAPE_BTET10 };

    // WP1.A pinned ctor (plan §"WP1.A pins", FROZEN 2026-07-10)
    LadrunoUP(int tag, int ndm, const ID &nodeTags,        // 3|4|8 nodes at P1
              NDMaterial &theMaterial,                     // copied per GP
              double thickness,                            // 2D only; 1.0 in 3D
              double Kf, double poro, double rhoF,
              const Vector &perm,                          // ndm entries, k_hydraulic/gammaW
              double biotAlpha, double Ks,                 // Ks<=0 => infinite grains
              const Vector &body, const Vector &fluidBody, // ndm entries each
              int formulation,                             // 0=std, 1=bbar
              int pOrder,                                  // 0=equal (P1); 1=TH reserved P3
              bool lumped,
              int stabMode, double stabValue,              // 0=off,1=auto(alpha0),2=manual(alpha)
              bool dynSeepage,                             // default true
              int geomMethod = 0,                          // SolidTransformation method id
                                                           // (ADR 78: 0=linear, 1=corot 3D-only;
                                                           //  ADR 79: 3=hypo, H8-only)
              bool kozenyCarman = false);                  // ADR 79 P2: opt-in k(J) evolution (hypo)
    LadrunoUP();                                           // broker
    ~LadrunoUP();

    const char *getClassType(void) const { return "LadrunoUP"; }

    int getNumExternalNodes(void) const;
    const ID &getExternalNodes(void);
    Node **getNodePtrs(void);

    int getNumDOF(void);
    void setDomain(Domain *theDomain);
    double getCharacteristicLength(void);   // crack-band lch = sqrt(A) | cbrt(V)

    // state
    int commitState(void);
    int revertToLastCommit(void);
    int revertToStart(void);
    int update(void);

    // stiffness / damping / mass / residual — the six §3.2 contract APIs
    const Matrix &getTangentStiff(void);
    const Matrix &getInitialStiff(void);
    const Matrix &getDamp(void);
    const Matrix &getMass(void);

    void zeroLoad();
    int addLoad(ElementalLoad *theLoad, double loadFactor);
    int addInertiaLoadToUnbalance(const Vector &accel);

    const Vector &getResistingForce(void);
    const Vector &getResistingForceIncInertia(void);

    // solid-only Rayleigh bookkeeping (contract obligation 2, ADR §3.2)
    int setRayleighDampingFactors(double alphaM, double betaK,
                                  double betaK0, double betaKc);

    // parallel / IO — STUBS at P1 wave 1; bodies land in wave 2 (WP1.D)
    int sendSelf(int commitTag, Channel &theChannel);
    int recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker);

    void Print(OPS_Stream &s, int flag = 0);

    Response *setResponse(const char **argv, int argc, OPS_Stream &s);
    int getResponse(int responseID, Information &eleInformation);

    // updateMaterialStage transport + xPerm/yPerm/zPerm (contract obligation 3)
    int setParameter(const char **argv, int argc, Parameter &param);
    int updateParameter(int parameterID, Information &info);
    // Stage-flip cache invalidation, PUBLIC for the sibling broadcast (P4
    // fix): MaterialStageParameter's domain scan stops at the FIRST accepting
    // element (MaterialStageParameter.cpp:76 "only need to find one" — valid
    // for the materials' shared static stage slot, WRONG for per-element
    // caches), so only one LadrunoUP co-registers. That element's
    // updateParameter(1) broadcasts this to every LadrunoUP in the domain.
    // Only sets dirty flags (lazy recompute) — over-dirtying is harmless.
    void dirtyStageCaches(void);

    // Ladruno (WP-274): the runtime corot tangent switch (`corotTangent`,
    // `exactTangent`). Rebuilds the corot u-p coupling QrotBlk_ at the CURRENT
    // frame for the new mode (R̄Q for v2.0, G(Q) for consistent), exactly as
    // update() would, so a tangent formed before the next update is consistent.
    void ladrunoRefreshCorotCoupling(void);
    // Ladruno (WP-274 x WP-276): a UP built `consistent` returns to ITS default
    // (the lever) on a runtime `corotTangent 0`; see LadrunoUP.cpp.
    void ladrunoSetCorotRobustDefault(void);

    // ---- DDM sensitivities (WP-271) -----------------------------------------
    // Element parameters (setParameter name -> id): xPerm 3, yPerm 4, zPerm 5,
    // perm 6 (every k̄_i), biotAlpha 7, poro|porosity 8, Kf 9, Ks 10. Each
    // sensitivity is one Dual<1> pass of the block kernels seeded on the
    // active parameter (LadrunoUPSensKernel.h). Skeleton-material parameters
    // come through the per-GP material's getStressSensitivity /
    // getRhoSensitivity / commitSensitivity (zero for a material without DDM:
    // check it implements them; the auto α_stab and the stiffness-proportional
    // Rayleigh terms need its tangent sensitivities, else a one-time warning).
    // EXACT on -geom linear with -dynSeepage off under LoadControl and Newmark
    // (any gamma, beta) with constraints Plain | Transformation | Auto; under
    // LadrunoHHT and LadrunoGeneralizedAlpha with Plain | Auto only (#1196:
    // their -(1-alpha) K dU_n goes through FE_Element::addK_Force, which
    // TransformationFE does not override). Penalty | Lagrange crash in the
    // vanilla sensitivity pass (#1200); loadConst staging corrupts every DDM
    // run (vanilla LoadPattern::applyLoadSensitivity, #1199). APPROXIMATE, with
    // a one-time warning, on
    // -geom corot | hypo and under -dynSeepage on (the seepage inertia term is
    // in the residual but not in getMass). Since WP-275 the element supplies
    // the incremental p-row's committed-state history itself (the transient
    // guard zeroes getDamp's p-rows, so the integrators' velocity-form RHS
    // term is gone): corot is then exact up to the trial-frame approximation
    // of that history (O(rotation per step); 2.4e-7 on the oedometer measure
    // deck) for a history-free skeleton, hypo up to its dominant-term tangent
    // (6.5e-3 there; static dp/dα 1.0, the dropped p-u block). Material history
    // sensitivity is not committed on either.
    // Quirk: Ladruno_implementation/ledger/quirks/WP-271-up-ddm-lanes.md.
    int activateParameter(int parameterID);
    const Vector &getResistingForceSensitivity(int gradIndex);
    const Matrix &getTangentStiffSensitivity(int gradIndex);
    const Matrix &getInitialStiffSensitivity(int gradIndex);
    const Matrix &getMassSensitivity(int gradIndex);
    const Matrix &getDampSensitivity(int gradIndex);
    int commitSensitivity(int gradIndex, int numGrads);

  protected:
    // shadows the (non-virtual) base helper: SOLID-ONLY Rayleigh forces,
    // never βK·getTangentStiff() (which carries −Q/H under this contract).
    const Vector &getRayleighDampingForces(void);

  private:
    // ---- construction / reconstruction (ctor + recvSelf share this) --------
    // provider dispatch + dofMap + all size-derived members + per-instance
    // algebra/cache allocation, driven purely from {ndm_, nNodes_, pOrder_} and
    // the physical params already set as members. Called by the real ctor AND
    // by recvSelf so the two paths can never drift (ADR 71 §3.5 anti-drift).
    // On an illegal (ndm_, nNodes_) it leaves shapeKind_ == SHAPE_NONE (caller
    // guards). Does NOT touch connectedExternalNodes_, the materials, or the
    // ctor-object params (perm/body/fluidBody) — those are set by the caller.
    void configureSizing(void);

    // ---- shape-provider dispatch (switch on shapeKind_) --------------------
    int  shapeNGP(void) const;
    void shapeEval(int gp, double *Nu, double *dNu, double *detJ) const;
    void shapeEvalP(int gp, bool taylorHood, double *Np, double *dNp) const;
    double shapeElemSizeH(void) const;
    const int *shapePCarrierTH(void) const;
    double shapeGPWeight(int gp) const;

    // Ladruno (WP-227): GaussPoint/ResponseType tags for the per-GP responses
    enum { GP_TAGS_STRESS = 0, GP_TAGS_STRAIN, GP_TAGS_PRESSURE, GP_TAGS_FLUX };
    void tagGaussPoints(OPS_Stream &output, int kind) const;

    // ---- assembly helpers ---------------------------------------------------
    // core-frame TOTAL solid force fu = ∫Bᵀσ′dV − Q·p_trial (ADR 78 §3.2) —
    // the single force vector globalizeForce/Stiff consume under -geom corot,
    // making the K/Q frame consistency structural. Fills pScratch_ as a side
    // effect (trial nodal p).
    void buildCoreForce(Vector &fu);
    void formB(int gp, Matrix &B) const;      // solid B (mean-dilatation B-bar if formulation==1)
    void buildSolidK(Matrix &Ks, bool initial);         // ∑ BᵀDB dv (current|initial tangent)
    void buildSolidMass(Matrix &Ms) const;    // consistent | HRZ row-sum (lumped_)
    void buildCRaySolid(Matrix &C);           // αM·M_s + βK·K_s + βK0·K_s0 + βKc·K_sc
    void buildStaticBlocks(void);             // Q/H/S/H̃(unit-α) from kernel, geometry-fixed
    double stabAlphaValue(void);              // lazy auto-α (McGann) with cache + dirty flag
    void gpAccel(int gp, double *acc) const;  // trial solid acceleration interpolated at GP
    double gpPressure(int gp) const;          // Np · p_nodal (trial)

    // ---- topology / configuration ------------------------------------------
    int ndm_;                        // 2 | 3
    int nNodes_;                     // 3 | 4 | 8 (| 6 | 10 guarded to P3)
    int shapeKind_;                  // ShapeKind
    int nGP_;
    int nU_;                         // nNodes_ * ndm_  (local solid DOFs)
    int nP_;                         // # pressure carriers (= nNodes_ equal-order)
    int nStr_;                       // 3 (2D plane strain) | 6 (3D)
    int nDof_;                       // total element DOFs (kernel dofMap)

    ID connectedExternalNodes_;
    Node *theNodes_[10];
    NDMaterial **theMaterials_;      // nGP_ per-GP copies

    // ---- physical parameters (ctor) -----------------------------------------
    double thickness_;
    double Kf_, poro_, rhoF_;
    double kbar_[3];                 // diagonal Darcy k_hydraulic/γ_w
    double biotAlpha_, Ks_;          // grain bulk (Ks<=0 => infinite)
    double b_[3], fluidBody_[3];     // ctor body / fluid-body accelerations
    int formulation_;                // 0=std, 1=bbar
    int pOrder_;                     // 0=equal, 1=TH (P3)
    bool lumpedMass_;
    int stabMode_;                   // 0=off, 1=auto, 2=manual
    double stabValue_;               // alpha0 (auto) | alpha (manual)
    bool dynSeepage_;
    double oneOverQbar_;             // storage coefficient (kernel)

    // ---- geometry method (ADR 78) -------------------------------------------
    // The SolidTransformation seam (ADR 09/10): linear (identity, the P1 path,
    // bit-identical) or corot (3D-only; polar R from the nodal cloud). Every
    // corot branch below is behind corotActive_ so -geom linear stays the
    // pre-ADR-78 float-op sequence exactly.
    SolidTransformation *theGeom_;
    bool corotActive_;
    // Ladruno (WP-269): -corotTangent consistent (METHOD_COROT_CONSISTENT): the
    // seam ships the full consistent K_uu and QrotBlk_ holds the exact coupling
    // G(Q) (globalizeForce of each Q column) instead of R̄Q. corotActive_ is
    // true for both corot ids.
    bool corotConsistent_;

    // ---- geometry method: hypo (ADR 79 P2) ----------------------------------
    // Rate-form updated-Lagrangian on the u-p family: per GP the Hughes–Winget
    // midpoint objective strain increment is de-rotated into the fixed
    // unrotated (Green–Naghdi) material frame (LadrunoHypoKernel.h),
    // accumulated (hypoFeed_) and fed via setTrialStrain; assembly runs on the
    // CURRENT configuration (spatial gradients via F⁻¹, dv = J·dV) with the
    // material stress/tangent pushed forward by R = polar(F_trial). The p-row
    // continuity coupling becomes the per-GP α·tr(Δε)·dv/Δt increment — the
    // Δln J form (tr(Δε) sums to ln J in the midpoint limit and is EXACTLY
    // zero on a rigid increment, so the ADR-78 chord defect cannot arise by
    // construction). Porosity evolves kinematically, n(J) = 1 − (1−n₀)/J,
    // feeding the storage coefficient per GP; permeability evolution
    // (Kozeny–Carman scaling on k) is a constitutive CHOICE and therefore
    // OPT-IN via -kozenyCarman. Every hypo branch is behind hypoActive_ so
    // -geom linear|corot stay bit-identical. v1: 3D H8 equal-order std only.
    bool hypoActive_;
    bool kozenyCarman_;

    int  updateHypo(void);                 // the hypo update + per-eval caches
    void buildSolidKHypo(Matrix &Ks);      // spatial ∫BᵀcB + ∫GᵀΣ_tot G (current dv)
    void buildCoreForceHypo(Vector &fu);   // ∫Bᵀ(σ′_pushed − αp·m) dv (fills pScratch_)
    double hypoPorosity(int gp) const;     // n(J) = 1 − (1−n₀)/J, clamped

    // hypo per-GP state (COMMITTED feed strain is the only persistent state —
    // serialized as a guarded extra Vector(nGP·6)) + per-evaluation caches
    // refreshed by updateHypo() (sized in configureSizing when hypo, else empty)
    std::vector<double> hypoFeed_;         // nGP·6 trial accumulated feed strain
    std::vector<double> hypoFeedCommit_;   // nGP·6 committed
    std::vector<double> hypoR_;            // nGP·9 polar(F_trial), row-major
    std::vector<double> hypoJ_;            // nGP   det F_trial
    std::vector<double> hypoTrDeps_;       // nGP   tr(Δε) of the step increment
    std::vector<double> hypoDNuX_;         // nGP·nNodes·3 spatial solid gradients
    std::vector<double> hypoDNpX_;         // nGP·nP·3 spatial pressure gradients
    std::vector<double> hypoDvCur_;        // nGP   current dv = J·dv_ref
    std::vector<double> hypoKsp_;          // nGP·9 spatial permeability kc(J)·R·diag(k̄)·Rᵀ
    std::vector<double> hypoInvQbar_;      // nGP   storage coeff 1/Q̄(n(J))
    std::vector<double> HcurBlk_;          // nP·nP current-config Darcy H
    std::vector<double> ScurBlk_;          // nP·nP current-config storage S

    // ---- loads --------------------------------------------------------------
    int applyLoad_;
    double appliedB_[3], appliedFluidBody_[3];
    Vector Qload_;                   // applied nodal loads (inertia unbalance)

    // ---- per-instance matrices/vectors (NO class statics — ADR-40) ----------
    Matrix K_;                       // tangent/initial scratch (nDof×nDof)
    Matrix damp_;                    // damping (nDof×nDof)
    Matrix mass_;                    // mass (nDof×nDof)
    Vector resid_;                   // resisting force (nDof)
    Vector rayForce_;                // Rayleigh force scratch (nDof)

    // solid-K bookkeeping for solid-only Rayleigh (ADR §3.2 obligation 2)
    Matrix KinitSolid_;              // initial solid K (βK0); lazily built
    bool   kInitSolidValid_;
    Matrix KcSolid_;                 // committed solid K (βKc); refreshed in commitState
    bool   kcSolidValid_;

    // caches with dirty flags (updateMaterialStage / perm setParameter)
    Matrix K0_;                      // full [K₀,−Q;0,H]
    bool   k0Valid_;
    bool   k0Dirty_;
    double stabAlpha_;
    bool   stabDirty_;

    // ---- geometry caches (linear geometry — fixed after setDomain) ----------
    bool geomValid_;
    std::vector<double> xy_;         // nodal coords, xy_[a*ndm+i]
    std::vector<double> NuAll_;      // nGP*nNodes
    std::vector<double> dNuAll_;     // nGP*nNodes*ndm (cartesian)
    std::vector<double> NpAll_;      // nGP*nP
    std::vector<double> dNpAll_;     // nGP*nP*ndm
    std::vector<double> dv_;         // nGP: w·detJ(·thick in 2D)
    std::vector<double> dNuBar_;     // nNodes*ndm element-mean gradients (B-bar)
    double elemH_;                   // provider elemSizeH (largest edge)
    double charLen_;                 // sqrt(A) | cbrt(V)
    std::vector<int> uOff_, pOff_;   // kernel dofMap slots
    std::vector<int> carrierNodes_;  // node index of each pressure carrier (len nP_)

    // geometry-fixed kernel blocks (row-major, kernel layout)
    std::vector<double> Qblk_;       // nU × nP   (B-bar-consistent under bbar)
    std::vector<double> Hblk_;       // nP × nP   (rebuilt when perm changes)
    std::vector<double> Sblk_;       // nP × nP
    std::vector<double> HtUnit_;     // nP × nP   unit-α stabilization Laplacian

    // small per-instance assembly scratch (sized in setDomain)
    Matrix Bscratch_;                // nStr × nU
    Matrix KsolScratch_;             // nU × nU
    Matrix CRayScratch_;             // nU × nU
    Matrix MsolScratch_;             // nU × nU
    Vector epsScratch_;              // nStr
    Vector uSolScratch_;             // nU
    Vector fuScratch_;               // nU
    Vector pScratch_;                // nP

    // corot scratch (ADR 78; sized in configureSizing, idle under linear)
    Matrix refCrdsScratch_;          // nNodes × 3 (seam update input)
    Matrix curCrdsScratch_;          // nNodes × 3
    Matrix Rcur_;                    // 3×3 current frame, refreshed in update()
    Vector zeroFu_;                  // nU zeros (pure-rotation globalizeStiff)
    std::vector<double> QrotBlk_;    // nU × nP  R̄·Q (rows rotated; refreshed in update())

    // incremental storage-coupling state (ADR 78 §3.3): the p-row coupling
    // residual is Qᵀ·(u_d − u_d,committed)/Δt — NOT (R̄Q)ᵀ·u̇, whose
    // contraction of integrator velocities sees the O(Δθ²)-per-step chord
    // contraction of a rotating body, Q̄-amplified in undrained problems.
    // uDn_ is COMMITTED state; not serialized — setDomain rebuilds it from
    // the committed nodal displacements on the receiver.
    Vector uDcur_;                   // nU  trial deformational disp (update())
    Vector uDn_;                     // nU  committed deformational disp

    // ---- DDM state (WP-271) -------------------------------------------------
    // active element parameter ids as a mask (bit = id, LadrunoUPSensKernel.h
    // maskBit): one Parameter may hold several ids of this element
    unsigned paramMask_;
    // LATCHED by the last residual evaluation (the WP-262 lesson: a sensitivity
    // pass re-derives nothing from global state): true iff that evaluation was
    // getResistingForceIncInertia on corot|hypo with dt > 0, i.e. the p-row rate
    // terms were the INCREMENTAL form [coupling + (S + αH̃)(p − p_n)]/Δt. Reset
    // by every getResistingForce (statics never take the incremental path).
    bool incPRowLatched_;
    double incDtLatched_;            // the Δt that evaluation used
    double incTimeLatched_;          // WP-275: Domain::getCurrentTime() at that evaluation
    // WP-275 transient guard (#1180): true, with dt = the domain step, iff the
    // latch is set on corot|hypo by THIS step's residual (incTimeLatched_ ==
    // Domain::getCurrentTime()) AND Domain::getDT() > 0 (dt > 0 alone is not a
    // transient test: statics have dT > 0 too; the latch is)
    bool   incPRowActive(double &dt);
    // the cached reference [K₀, −Q; 0, H] (getInitialStiff minus the guard)
    const Matrix &getInitialStiffCached(void);
    // K += (1/dt)·[Q_effᵀ , S + αH̃] on the p-rows (Q_eff = QrotBlk_: R̄Q, G(Q)
    // under -corotTangent consistent, Q_cur under hypo)
    void   addIncPRowBlock(Matrix &K, double dt);
    // M += scale·[∂Q_effᵀ/∂θ , ∂S/∂θ + ∂α_stab/∂θ H̃] on the p-rows — the
    // p-row rate block's θ-derivative (getDampSensitivity with scale 1,
    // getTangentStiffSensitivity with 1/dt under the guard)
    void   addPRowRateSens(Matrix &M, int gradIndex, double scale);
    // sensF_ p-rows −= (1/Δt)·[Q_effᵀ·dU_n/dθ + (S + αH̃)·dp_n/dθ]: the
    // incremental p-row's dependence on the committed state, which the
    // integrators' velocity-form history term −C·(a6 dU_n + …) no longer
    // supplies once getDamp's p-rows are zero. Q_eff is the trial-frame
    // coupling (exact on hypo's dominant term; corot's committed-frame
    // derivative ∂u_d,n/∂x_n is approximated by it, O(Δθ))
    void   addIncPRowHistorySens(int gradIndex);
    Vector sensF_;                   // nDof  resisting-force sensitivity
    Matrix sensK_;                   // nDof² tangent / initial stiffness sensitivity
    Matrix sensM_;                   // nDof² mass sensitivity
    Matrix sensC_;                   // nDof² damping sensitivity
    void   ddmLaneNotice(void);
    // ∂α_stab/∂θ of the auto stabilization (α₀h²/(λ + 2G) from GP 0's initial
    // tangent) through the material's getInitialTangentSensitivity; carried =
    // false when the material does not provide one (nStr x nStr)
    double stabAlphaSens(int gradIndex, bool &carried);
    // ∫ Bᵀ ∂D/∂θ B dv from the materials' getTangentSensitivity (initial:
    // getInitialTangentSensitivity); false when no GP provides one
    bool   solidKSens(Matrix &dK, int gradIndex, bool initial);
    void   sensDrive(int gp, double drive[3]) const;   // the residual's seepage drive
    void   sensLinearBlocks(double *dQ, double *dH, double *dS) const;
    void   sensHypoBlocks(int gradIndex, double *dfu, double *dQ, double *dH,
                          double *dS, double *dfseep, double *dcpl);
    void   buildSolidMassSens(Matrix &Ms, int gradIndex) const;
};

#endif
