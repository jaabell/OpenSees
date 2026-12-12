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

// ADR-39 — LadrunoContactFE: an FE_Element adapter that injects contact
// contributions into the assembly without being backed by a Domain Element.
//
// The contact narrow phase is self-contained here: getResidual()/getTangent()
// read node trial displacements (like a real Element) and assemble F_c / K_c.
// Explicit integrators consume only getResidual() (formEleTangent is mass-only
// under CentralDifferenceLadruno); implicit consume both (tangent scaled by the
// integrator's c1). The adapter is a STATELESS VIEW — all path-dependent pair
// state lives on the Domain-owned LadrunoContactDomain (P1b), so the adapter can
// be destroyed/rebuilt every handle() with no state loss.
//
// Three modes, shipped incrementally:
//   EMPTY       (P1a, #345) — size-0 getID/getDOFtags + ZERO force; legacy/null path proving the
//                             injection plumbing is graph-neutral (bitwise-identical to no-contact).
//   RIGID_PLANE (P2a, #346) — slave node vs a rigid analytical plane (penalty normal).
//   SEGMENT     (P2b/P3/P3.5, #354/#360/#361) — faceted NTS penalty + Coulomb friction + consistent
//                             tangent, real connectivity FE_Element(tag, 1+nps, 3*(1+nps)).
// With myEle==0 (the EMPTY mode) the base getResidual/getTangent exit(-1) and the base zero/add
// helpers early-return, so this subtype MUST own its own buffers and override both.
//
// See Ladruno_implementation/39_ladruno_contact_domain_adr.md + _adr39_p1_design.md.

#ifndef LadrunoContactFE_h
#define LadrunoContactFE_h

#include <FE_Element.h>
#include <Vector.h>
#include <Matrix.h>
#include <memory>
#include <vector>

class Integrator;
class Node;
class Domain;
class LadrunoContactDomain;

// #1227 / #1229 -- 3D faceted NTS ORDERED OWNERSHIP. One group per (contact, slave node), shared by
// the slave's per-(slave, candidate facet) adapters: it resolves the slave's single owner facet
// (LadrunoContactProjection::resolveOwner3D) and every adapter but the owner stands down. The
// handler fills it at handle(); it caches one resolution per trial state (key = the slave and
// candidate-node trial positions + the committed owner), so the m adapters of a slave cost one
// projection pass, not m. NOT thread-safe: the cache is shared by the slave's adapters, so a
// threaded contact assembly (WP-260j) must resolve owners in a serial pre-pass or lock per group.
struct LadrunoNtsOwnerGroup {
    int    contactTag = 0;
    int    slaveTag   = 0;
    int    nps        = 4;
    double lref       = 0.0;          // surface-wide reference length (median facet diagonal)
    std::vector<int>    segIdx;       // the candidate facets' GLOBAL segment ordinals
    std::vector<Node *> nodes;        // their nodes, nps per facet, same order
    // resolution cache
    std::vector<double> key, scratch;
    bool   valid    = false;
    int    ownerSlot = -1;
    double xi = 0.0, eta = 0.0;
    bool   inBounds = false;
    // the owner's slot in segIdx (-1 = none) + its footpoint; records the trial owner on cd
    int resolve(Node *slave, LadrunoContactDomain *cd, double &xiO, double &etaO, bool &inbO);
};

class LadrunoContactFE : public FE_Element
{
  public:
    // P1a: empty-connectivity adapter (numDOF_Group = 0, ndof = 0).
    LadrunoContactFE(int tag);
    // P2a: rigid analytical plane vs ONE slave node. Connectivity = {slave} (the
    // first ndm translational DOFs). p0 = a point on the plane, n = outward unit
    // normal (toward the slave's allowed half-space), kn = penalty stiffness.
    // D2: muc = viscous normal-stabilization coefficient (p_visc = muc*gap_rate); 0 ⇒ no viscous term.
    // B1: softScale = SOFT=1 SOFSCL (>0 ⇒ under explicit, kn is replaced by SOFSCL·4·m_eff/dt²);
    //     theDomain is then needed to reach the engine's assembled nodal-mass cache (m_eff).
    // contact-review P5: contactTag = the owning contactPlane tag (keys the per-contact
    //     one-time warning latches on the engine; 0 kept as the legacy default).
    LadrunoContactFE(int tag, Node *slaveNode, int ndm,
                     const double p0[3], const double n[3], double kn, double muc = 0.0,
                     double softScale = 0.0, Domain *theDomain = 0, int contactTag = 0);
    // P2b: faceted node-to-segment penalty contact vs ONE master segment (tri-3 or
    // quad-4, nps nodes). Connectivity = {slave} ∪ {segment nodes}; the outward
    // normal is DERIVED per evaluation + oriented toward orientDir (the slave's
    // allowed half-space — winding-immune, design-gate BLOCKER-1). 3D only (ndm==3).
    //
    // P3 friction: kt (tangential penalty), mu (Coulomb). When mu>0 the adapter adds
    // the Coulomb friction traction, keeping its path-dependent plastic-slip state on
    // the Domain-owned LadrunoContactDomain (looked up lazily via theDomain each
    // getResidual — wipe deletes the engine, so the adapter must NOT cache its ptr),
    // keyed (contactTag, slaveTag, segIndex). mu<=0 ⇒ byte-identical to frictionless
    // P2b (no slot touch). kt/mu/engine args default to the frictionless path.
    // P3.5 implicit friction tangent: consistentTan=false (default) assembles the
    // SYMMETRIC tangent (drop the d_TN⊗n column ⇒ solver-safe on any system, superlinear);
    // true assembles the full non-symmetric consistent tangent (quadratic, needs
    // FullGeneral/UmfPack). Only ever assembled under IMPLICIT integrators (addKtToTang);
    // explicit CDL routes to addMtoTang (no-op) ⇒ P3 explicit byte-identical.
    // B3 (P2b-2c) consistentNormal: assemble the consistent ∂n/∂u geometric NORMAL
    // tangent K_geom = kn·gN·∂²gN/∂u² (the curvature / large-sliding block deferred since
    // P2b). false (default) ⇒ the shipped kn·BᵀB main term only (byte-identical, the flat/
    // fixed-master EXACT tangent). true ⇒ + the geometric block ⇒ quadratic Newton on
    // CURVED / large-sliding interfaces. SYMMETRIC (Hessian of the scalar gap) ⇒ solver-safe.
    // B1 softScale: SOFT=1 SOFSCL (>0 ⇒ under EXPLICIT only, kn is replaced each step by the
    // Courant-stable k_soft = SOFSCL·4·m_eff/dt² so the contact never throttles dt_cr; inert under
    // implicit ⇒ the configured kn ⇒ byte-identical). Requires a base kn (modifier on the penalty).
    LadrunoContactFE(int tag, Node *slaveNode, Node **segNodes, int nps, double kn,
                     const double orientDir[3], double kt = 0.0, double mu = 0.0,
                     Domain *theDomain = 0, int contactTag = 0, int segIndex = 0,
                     bool consistentTan = false, double muc = 0.0,
                     bool consistentNormal = false, double softScale = 0.0);
    // C2.1/C2.2 (ADR-41): clipped-GP MORTAR contact, ONE slave facet vs ONE master facet
    // (tri-3 / quad-4). Connectivity = {slave facet nodes} ∪ {master facet nodes},
    // FE_Element(tag, nps_s+nps_m, 3*(nps_s+nps_m)). getResidual integrates the pair via
    // LadrunoMortarKernel::integratePair (D,M,g̃ at the trial config) and assembles the
    // augmented force F^s=−(D·p)n, F^m=+(Mᵀ·p)n with the per-GLOBAL-slave-node pressure
    // p_I = min(0, λ_I + epsN·ḡ_I). C2.2: λ_I and the GLOBAL weighted gap ḡ_I live on the
    // Domain-owned LadrunoContactDomain (looked up lazily via theDomain each getResidual —
    // wipe deletes the engine, so the adapter must NOT cache its ptr), keyed (contactTag,
    // slaveNodeTag); the adapter reports its per-facet g̃_I^facet/a_I^facet into that node slot
    // (accumulateMortarGap) then reads the running global gap. theDomain==0 ⇒ the C2.1 penalty
    // fallback (λ≡0, facet-local gap). addKtToTang assembles K_c=epsN·B̃ᵀdiag(act/a_global)B̃⊗(n⊗n).
    // C3.1 friction: mu/epsT(in the kt slot)/cohesion/tauMax add the Coulomb/Tresca tangential
    // traction (shipped LadrunoFrictionKernel). All ≤ 0 ⇒ byte-identical to the frictionless C2
    // path (no slot touch — the NTS P3 `mu>0` short-circuit, generalized to the unified cone).
    // consistentTan = the non-symmetric Coulomb friction tangent (C3.2; false = symmetric).
    // C4 isTie: a MESH-TIE pair (a permanent bond — the zero-gap limit of contact). When true the
    // adapter skips the normal KKT + friction blocks entirely and assembles the FULL 3-vector tie
    // force t_I = λ_tie,I + epsTie·(r_I/a_I) (no clamp) via D/−M + the SPD tangent epsTie·B̃ᵀB̃⊗I₃.
    // epsN carries epsTie; mu/cohesion/tauMax are refused with -tie upstream. theDomain==0 ⇒ a pure
    // penalty tie (λ_tie≡0). Mutually exclusive with the friction args (a tie has no cone).
    // B2 (P5) softScale: SOFT=2 SOFSCL (>0 ⇒ on). The SEGMENT-BASED explicit penalty — under the
    // explicit integrator (explicitTimeStep() >= 0) getResidual REPLACES the per-facet epsN with the Courant-
    // stable k_soft = SOFSCL·4·m_eff/dt² per slave node (m_eff the segment-based gap-mode generalized
    // mass over the slave+master facet nodes) and assembles a pure single-pass penalty (NO ALM) over
    // the clipped overlap, so explicit dt_cr stays un-throttled while CATCHING the corner/edge/
    // T-intersection cases the NTS node-to-segment SOFT=1 lane misses. Inert under implicit (falls
    // through to the shipped mortar penalty/ALM with the configured epsN ⇒ byte-identical). MVP is
    // FRICTIONLESS (mu/cohesion/tauMax/-tie/-visc refused with -mortar -soft upstream).
    LadrunoContactFE(int tag, Node **slaveNodes, int nps_s, Node **masterNodes, int nps_m,
                     double epsN, const double orientDir[3], int contactTag = 0,
                     int slaveFacetIndex = 0, Domain *theDomain = 0,
                     double mu = 0.0, double epsT = 0.0, double cohesion = 0.0,
                     double tauMax = 0.0, bool consistentTan = false, bool isTie = false,
                     double muc = 0.0,    // D2.2: viscous normal stabilization on the mortar contact
                     double softScale = 0.0);  // B2 (P5): SOFT=2 segment-based explicit penalty (0 ⇒ off)
    // ADR-57 E2 (EDGE_EDGE) — perpendicular edge-edge penalty contact: ONE slave edge (sNodeA→sNodeB)
    // vs ONE master edge (mNodeA→mNodeB), the cos_t→0 case the mortar clip degenerates on and NTS
    // misses (the contact is between the INTERIORS of two crossing line features). Connectivity =
    // {sa, sb, ma, mb}, FE_Element(tag, 4, 12). getResidual runs LadrunoEdgeKernel::closestPtSegSeg
    // at the trial config → the common-perpendicular normal n=(ê_s×ê_m)/‖·‖ + the signed gap gN with
    // a BODY-FIXED COMMITTED sign (the §2 A-4 fix — held on the Domain-owned EdgeEdgeState, never the
    // self-referential w·n that masks interpenetration), and assembles f = tN·B, tN = εN⟨−gN⟩,
    // B = [(1−s)n | s n | −(1−t)n | −t n] (the NTS B-operator with the master shape fns → the edge
    // linear weights). addKtToTang assembles the main tangent K = εN·BᵀB (symmetric, rank-1, PSD —
    // the geometric ∂{n,s,t}/∂u block is E4, gated off; SOFT/ALM are E5/E6). epsN rides `kn`;
    // orientDir is the first-capture sign reference. A STATELESS view (the §5 EdgeEdgeState lives on
    // the Domain); pairs that are parallel/zero-length/near-vertex/separated are inert.
    // E3 friction: mu (Coulomb) / kt (tangential penalty) / cohesion / tauMax form the unified cone
    // cap = min(μN+c, τmax), N = εN⟨−gN⟩; the slip is the tangential relative DISPLACEMENT of the two
    // closest points (the C3.1 trap — at the closest point the relative POSITION is purely normal),
    // run through the SHIPPED LadrunoFrictionKernel return map with the per-pair committed slip on the
    // EdgeEdgeState (the 4th consumer: NTS, mortar, SOFT=2, now edge-edge — no new friction code). All
    // ≤ 0 ⇒ byte-identical to the E2 frictionless path (no slot touch — the NTS `mu>0` short-circuit).
    // consistentTan = the non-symmetric Coulomb Csl tangent (false ⇒ symmetric, solver-safe).
    // E5 (softScale > 0 ⇒ under an explicit integrator (explicitTimeStep() >= 0) the edge penalty εN is replaced
    // by the Courant-stable k_soft = SOFSCL·4·m_eff/dt², m_eff = the 4-node edge gap-mode generalized
    // mass; inert under implicit / SOFT-absent ⇒ byte-identical, exactly the B1/B2 SOFT gate).
    LadrunoContactFE(int tag, Node *sNodeA, Node *sNodeB, Node *mNodeA, Node *mNodeB,
                     double epsN, const double orientDir[3], int contactTag = 0,
                     Domain *theDomain = 0, double mu = 0.0, double kt = 0.0,
                     double cohesion = 0.0, double tauMax = 0.0, bool consistentTan = false,
                     double softScale = 0.0, bool edgeAlm = false);  // E6 one-scalar commit-cycle ALM
    // ADR-85 T1b -- the 2D NTS ctor (SEGMENT mode with ndm == 2). nps == 2 binds a
    // slave node vs a 2-node master LINE segment (ndof = 2*(1+2) = 6); nps == 1
    // binds the CONCAVE-VERTEX pair as a DEGENERATE SEGMENT (segNodes[0] = the
    // shared vertex; ndof = 4, B = [n | -n]) -- deliberately NO new Mode value and
    // no new class tag: 2D is a parameterization of the shipped SEGMENT mode
    // (ADR-85 Where), and the degenerate-segment representation is the smaller
    // diff (every SEGMENT-mode dispatch arm and every ndm*(1+nps) sizing covers
    // it for free; a new mode would add an arm to getResidual/addKtToTang/
    // addKiToTang/addCtoTang each). sigma = the per-master-surface committed
    // orientation from the interface-level reference vote (ADR-85 How/2, fixed
    // at pairing); Lref = the master surface's min INITIAL segment length (the
    // kernel's relative-gauge caller contract); prevFar/nextFar = the far nodes
    // of the adjacent CHAINED segments in surface order, null <=> that side is
    // an OPEN TERMINAL end. On a SEGMENT pair, prevFar arms the ordered-
    // ownership stand-down (kernel rule step 1) and a null prevFar/nextFar arms
    // the open-end acceptance window on that side (NTS2D_END_SLACK -- the
    // tilt-drift discontinuity fix, see segment2DActive); on a VERTEX pair both
    // arm the wedge classifier. They are NOT in the connectivity: they steer
    // only the ACTIVE-SET decision (like the 3D in-bounds test), never the
    // force map -- forces/tangents involve only [slave | segNodes].
    // Frictionless by construction (2D friction is ADR-85 T2 -- the handler
    // refuses -mu); -visc muc (the T1b dashpot port) and -soft softScale
    // (size-safe B1 mass helpers) are live.
    // Ladruno ADR-85 T2 -- kt/mu/consistentTan added (WORK ITEM 2/3): 2D friction is
    // frictionless-by-default (mu<=0 short-circuits, byte-identical to the T1b lane,
    // same short-circuit discipline as the 3D SEGMENT ctor). mu>0 wires the SCALAR
    // return map (LadrunoFrictionKernel::returnMap1D) through getResidual/addKtToTang/
    // addKiToTang; consistentTan selects the non-symmetric pressure-coupling cross
    // term (ADR-85 How/5), default false ⇒ symmetric (design-gate Q2).
    LadrunoContactFE(int tag, Node *slaveNode, Node **segNodes, int nps, int ndm2,
                     double kn, double sigma, double Lref,
                     Node *prevFar, Node *nextFar,
                     double kt = 0.0, double mu = 0.0, bool consistentTan = false,
                     double muc = 0.0, double softScale = 0.0,
                     Domain *theDomain = 0, int contactTag = 0, int segIndex = 0);
    // ADR-85 T3 -- the 2D MORTAR ctor (mode == MORTAR, ndm == 2). 2D is a
    // PARAMETERIZATION of MORTAR, not a new Mode (mirrors the T1b SEGMENT/ndm2
    // decision): disambiguated from the 3D MORTAR ctor by `ndm2` (int) landing
    // where the 3D ctor has `epsN` (double) as its 6th argument -- the SAME
    // overload trick, one slot later because MORTAR's ctor has two arity
    // params (nps_s, nps_m) instead of SEGMENT's one. slaveNodes/masterNodes
    // are 2-node arrays (nps_s == nps_m == 2, enforced by the handler); sigma
    // = the committed interface-level orientation vote (How/2, the SAME vote
    // the 2D NTS lane uses, extracted to ladruno2DOrientationVote and shared);
    // Lref = the mortar interval-clip relative gauge (min INITIAL segment
    // length over BOTH surfaces -- mortar integrates both, unlike NTS's
    // master-only Lref). epsN/epsT/cohesion/tauMax/muc arrive ALREADY
    // h-scaled by the handler's ONE `-thickness` injection site (SS How/7) --
    // mu is DIMENSIONLESS and is NEVER h-scaled (REVIEW FIX T3: an h-scaled
    // mu is exactly the stick/slip-threshold error SS How/7 fences); lambda
    // is NEVER separately scaled (it inherits h through epsN*h*gbar in the
    // Uzawa update -- scaling it again is the gated h^2 error).
    // ntsCoDeclared routes the ALIGN refusal (SS How/3 ownership protocol,
    // decision 2b.4): true -> an NTS contact's slave node set covers both of
    // this pair's slave nodes on the same master, so a near-perpendicular
    // mortar pair stands down SILENTLY (NTS owns it, no double-count) --
    // EXCEPT for a TIE pair, which always warns (an NTS unilateral contact
    // cannot own an equality bond); false -> the pair fires
    // WARN_2D_PERP_NO_NTS once, naming the pair -- never a silent zero.
    // softScale is fixed at 0.0 (no ctor argument): SOFT=2 on 2D mortar draws
    // the handler's handle()-time named FATAL (ADR-85 decision 2b.6 --
    // deferred, not silently dropped; dimension is unknown at parse), so no
    // 2D mortar adapter is ever soft.
    LadrunoContactFE(int tag, Node **slaveNodes, int nps_s, Node **masterNodes, int nps_m,
                     int ndm2, double epsN, double sigma, double Lref,
                     int contactTag = 0, int slaveFacetIndex = 0, Domain *theDomain = 0,
                     double mu = 0.0, double epsT = 0.0, double cohesion = 0.0,
                     double tauMax = 0.0, bool consistentTan = false, bool isTie = false,
                     double muc = 0.0, bool ntsCoDeclared = false);
    ~LadrunoContactFE();
    // ADR-155 (G-9) -- arm the 3D mortar gap shift on this adapter (called by the handler right
    // after construction when the contact declared -gapOffset and/or -adjust). Never called => inert.
    void setMortarGapShift(double gapOffset, bool adjust, double adjustTol);
    // Ladruno ADR-159 -- arm the smoothed (C1) normal law and/or the smoothed stick/slip corner on
    // this 3D mortar adapter (called by the handler when the contact declared -smoothN/-smoothT).
    // Never called => inert (smoothBand == smoothSlip == 0 => the shipped code path, byte-identical).
    void setMortarSmoothing(double smoothN, double smoothT);
    // Ladruno WP-270 -- arm the consistent mortar normal tangent (`-mortar -geomtan`): addMortarTang
    // assembles LadrunoMortarKernel::pairNormalTangent (dual numbers: p.dD, p.dM, p.dn, the exact
    // d(g~/a)) instead of the penalty Gram. Never called => inert (the shipped Gram, byte-identical).
    void setMortarGeomTangent(bool on) { mortarGeomTan = on; }
    // Ladruno WP-274 -- the runtime tangent switch (`contactTangent`) reaches the LIVE adapters
    // through these (the handler rebuilds them from the contact record only at handle()). Both
    // flags are read by the tangent only (addKtToTang / addMortarTang), never by the residual.
    void setConsistentNormal(bool on) { consistentNormal = on; }   // NTS segment (B3)
    int  getLadrunoContactTag(void) const { return contactTag; }
    bool isLadrunoSegment3D(void) const { return mode == SEGMENT && ndm == 3; }
    bool isLadrunoMortar3D(void) const { return mode == MORTAR && ndm == 3; }

    // Ladruno (ADR-96, passenger DOFs): fill myID from each node's FIRST ndm
    // equations (the translations, first by the fork's ndf convention) instead
    // of FE_Element::setID's greedy copy of the whole DOF_Group, which on an
    // ndf-4 (u-p) or ndf-6 (beam/shell) node overflowed the ndm-per-node layout
    // and returned -3 with a half-filled map. The extra DOFs are never read,
    // written or coupled. EMPTY mode has no connectivity and returns 0.
    int setID(void);

    // self-owned buffers (base buffers are unavailable when myEle == 0)
    const Vector &getResidual(Integrator *theIntegrator);
    const Matrix &getTangent(Integrator *theIntegrator);

    // ADR-63 #4a (SEGMENT mode): install this segment's nps FROZEN nodal normals (the engine's
    // LadrunoContactNormalField, current config at handle time) and flip the adapter onto the
    // smoothed-normal path — segmentActive() then interpolates the smooth field via
    // evalSegmentSmooth() instead of the faceted normalOriented(). nn = nps*3 row-major. The
    // tangent stays the symmetric kn·BᵀB (ADR-63 D4 frozen-field); the faceted B3 ∂n/∂u
    // (consistentNormal) is suppressed under smoothing (its consistent-tangent sibling is the
    // gated P3). NOT called ⇒ useSmoothNormal stays false ⇒ the faceted path ⇒ byte-identical.
    // se = this segment's nps shared-edge flags (ADR-63 P2.1 facet-ownership guard); 0 ⇒ no guard.
    void setSmoothNormals(const double *nn, const int *se = 0);

    // #1227 (SEGMENT mode, 3D): bind this adapter to its slave's ownership group at slot `slot`
    // (its index in group->segIdx). Bound ⇒ segmentActive() evaluates only when this facet OWNS
    // the slave, at the owner footpoint (the in-bounds projection or the clamped end-cap). The
    // -smoothNormal shared-edge mask (ADR-63 P2.1) is then superseded by the same ownership rule
    // (#1229: an edge/vertex slave always has exactly one owner). Unbound ⇒ the pre-#1227 path.
    void setOwnerGroup(const std::shared_ptr<LadrunoNtsOwnerGroup> &g, int slot)
    { ownerGroup = g; ownerSlot = slot; }

    // ADR-157 (MORTAR mode): the GLOBAL master-facet ordinal of this (slave facet, master facet)
    // pair. With slaveFacetIndex it keys the per-(slave node, facet pair) friction state on the
    // Domain (MortarFrictionState). The handler calls it right after construction.
    void setMortarMasterFacet(int mf) { masterFacetIndex = mf; }

    // getTangent routes through the integrator's formEleTangent so the INTEGRATOR
    // decides what to assemble (CDL -> addMtoTang only -> no contact stiffness in
    // the explicit mass matrix; Newmark -> addKtToTang(c1) -> c1*K_c; statics ->
    // addKtToTang(1) -> K_c). These overrides feed MY tang buffer (base helpers
    // early-return when myEle==0).
    void zeroTangent(void);
    void addKtToTang(double fact = 1.0);  // += fact * K_c when the pair is active
    void addKiToTang(double fact = 1.0);  // initial-stiffness path: K_initial == K_c
                                          // here (flat rigid plane, n constant), so
                                          // mirror addKtToTang -> Newton -initial /
                                          // ModifiedNewton -initial keep the contact
                                          // stiffness instead of silently dropping it.
    void addCtoTang(double fact = 1.0);   // contact has no damping -> no-op
    void addMtoTang(double fact = 1.0);   // contact pairs carry no mass -> no-op

    // With myEle==0 the base force-vector helpers print a WARNING and return the
    // shared error vector (FE_Element.cpp). They are reachable off the assembly
    // hot path (e.g. modal damping doMv -> getM_Force when mass is non-diagonal),
    // so override them to a clean size-0 return. (P2: real K/M/C force variants.)
    const Vector &getTangForce(const Vector &x, double fact = 1.0);
    const Vector &getK_Force(const Vector &x, double fact = 1.0);
    const Vector &getKi_Force(const Vector &x, double fact = 1.0);
    const Vector &getC_Force(const Vector &x, double fact = 1.0);
    const Vector &getM_Force(const Vector &x, double fact = 1.0);

  private:
    // gap n.(x_s - p0) at the slave's current trial position; <0 = penetration
    double rigidPlaneGap(void) const;

    // P2b: project the slave onto the master segment at the current trial config,
    // derive the oriented normal + gap + shape weights. Returns the ACTIVE flag
    // (true = penetrating + in-bounds). Fills gap(<0), n[3], N[nps], and the
    // assembled gap operator B[ndof] = [ nᵀ | −N_i nᵀ ] over [slave, seg nodes].
    // P3: if gTvec != 0, also fills the tangential relative-position vector
    // (x_s − x̄)_tangential (slip measure for the friction return map).
    bool segmentActive(double &gap, double n[3], double N[4], double *B,
                       double *gTvec = 0) const;

    // ADR-85 T1b: the 2D NTS narrow phase (SEGMENT mode, ndm == 2), wired
    // VERBATIM to the LadrunoContact2DKernel ownership contract (How/1 + the
    // T1a corrections): nps == 2 projects the slave onto the master segment
    // (projectSegment2D) and applies the ORDERED-OWNERSHIP stand-down -- the
    // PREVIOUS segment in surface order owns whenever it is in-bounds too;
    // nps == 1 evaluates the concave-VERTEX pair (adjacent segments first, then
    // the UNSLACKED wedge claim aPrev > 0 && aNext < 0, then vertexEval2D with
    // the COMMITTED side sign). Fills gap (< 0 = penetration), the z-padded
    // normal n[3] (n[2] = 0 so the shipped mass helpers project correctly), the
    // |B|-weights N[2] (segment: shape fns; vertex: {1, 0}) and the gap operator
    // B over [slave xy | node xy ...] (ndof = 2*(1+nps) <= 6). committedSide is
    // the domain-committed vertex side sign (ignored for nps == 2; 0 = not yet
    // captured, so the LIVE wedge sign is used this eval and reported through
    // *liveSideOut for the caller to commit -- the edgeGeom capture idiom).
    // Returns true only when this adapter OWNS the pair AND it is penetrating.
    // Ladruno ADR-85 T2 -- gTout (optional, default 0): when non-null, filled with the
    // ONE scalar tangential relative-DISPLACEMENT gT = (u_slave - Sum N_i*u_i).t_hat,
    // t_hat = perp(n) (ADR-85 How/4), formed at the SAME xi/N/n the gap used -- one
    // consistent contact point, mirroring segmentActive's gTvec (3D) but projected to
    // a scalar (never stored/differenced as a componentwise 2-vector -- the T2 design
    // note's BINDING requirement; see LadrunoFrictionKernel.h's file-level note).
    bool segment2DActive(double &gap, double n[3], double N[2], double B[6],
                         double committedSide, double *liveSideOut,
                         double *gTout = 0) const;

    // ADR-85 T1b: the domain-committed side sign for a VERTEX pair (0 when not
    // a 2D vertex pair, no engine, or not yet captured).
    double vtx2DCommittedSide(void) const;

    // P3.5: scatter the 3×3 friction tangent block K_ss (LadrunoContactKernel::
    // frictionTangentBlock) into `tang` via G = [I | −N_i I]: block (a,b) = w_a w_b K_ss
    // with w = [1, −N_0, …, −N_nps]. consistent ⇒ include the non-symmetric d_TN⊗n.
    void addFrictionTang(double fact, const double n[3], const double N[4], double tn,
                         const double gTeff[3], const double gpT[3], bool consistent);

    // Ladruno ADR-85 T2 -- the 2D sibling of addFrictionTang: K_fric = G^T K_ss G,
    // G = [I_2 | -N_i I_2] (the SAME scatter discipline, 2x2 identity blocks instead
    // of 3x3). K_ss is RECONSTRUCTED here (not returned by the kernel as a matrix,
    // since the kernel's tangentBlock1D is scalar-only by design -- WORK ITEM 1) from
    // the two scalars the kernel DOES return:
    //   Kss_2x2 = Kss_scalar*(t_hat (x) t_hat) + dTN_scalar*kn*(t_hat (x) n)
    // via the chain rule through the pair's two independent local gradients:
    // d(gTeff)/d(u_rel) = t_hat (this pair's B-operator for the tangential slip,
    // exactly as t_hat forms gT in segment2DActive) and d(tn)/d(u_rel) = kn*n (the
    // SAME normal B-operator the residual's tn uses). gTeff/gpT are the SCALAR slip
    // and committed plastic slip (never 2-vectors); n/N2 are this pair's CURRENT
    // normal + shape weights (from segment2DActive); tn = kn*<-gap>_+.
    void addFrictionTang2D(double fact, const double n[3], const double N2[2], double tn,
                           double gTeff, double gpT, bool consistent);

    // contact-review P5 — the -visc gate: true iff muc>0 AND the integrator is NOT a
    // StaticIntegrator. Trial velocities are state, not rates, under statics (a static stage
    // after a transient one keeps the last transient velocities), and StaticIntegrator never
    // assembles addCtoTang — so the dashpot force would be unphysical AND tangent-less there.
    // Warns once per contact (engine latch) when it disables a configured -visc.
    bool viscousActive(class Integrator *theIntegrator) const;

    // B1 (P4): the SOFT=1 effective penalty for this evaluation. If softScale>0 AND the integrator
    // is explicit (explicitTimeStep() >= 0) with a valid dt, returns the Courant-
    // stable k_soft = softScale·4·m_eff/dt², m_eff = 1/(B M⁻¹ Bᵀ) = 1/(invMproj_slave +
    // Σ N_i²·invMproj_seg_i) from the nodal masses projected on the gap normal n (N==0 ⇒ RIGID_PLANE,
    // slave only). Otherwise (soft off / implicit / missing dt-or-mass) returns the configured kn —
    // so an absent -soft and any implicit run are byte-identical to the shipped penalty.
    double softKn(class Integrator *theIntegrator, const double n[3], const double N[4]);

    // B1: gap-mode INVERSE effective mass B M⁻¹ Bᵀ for unit direction `dir`, with the gap operator
    // B = [dir | −N_i dir] over [slave | seg nodes] (N==0 ⇒ RIGID_PLANE, slave only) and the ASSEMBLED
    // nodal masses projected on `dir`. m_eff = 1/(returned value); ≤0 ⇒ massless (caller cannot size).
    double gapModeInvMass(const double dir[3], const double N[4]) const;

    // B1 (kt follow-up): the SOFT=1 effective TANGENTIAL (Coulomb stick) penalty for this evaluation.
    // The shipped softKn sizes only the NORMAL kn; under explicit a stiff friction kt still throttles
    // dt_cr via the tangential STICK mode ω_t = √(kt/m_eff_t). softKt returns the Courant-stable
    // k_soft_t = softScale·4·m_eff_t/dt² with m_eff_t = the WORST-CASE (smallest) gap-mode mass over
    // the two tangents to n (conservative; == m_eff_n for ISOTROPIC nodal mass) ⇒ ω_t·dt = 2√softScale
    // ≤ 2. Same gate as softKn (soft off / implicit / no dt-or-mass ⇒ the configured kt ⇒ byte-identical).
    double softKt(class Integrator *theIntegrator, const double n[3], const double N[4]);

    // ADR-57 E5 — the edge-edge gap-mode INVERSE effective mass B M⁻¹ Bᵀ for unit direction `dir`,
    // with the 4-node edge operator B = [(1−s)dir, s dir, −(1−t)dir, −t dir] over [a0,a1,b0,b1] and
    // the ASSEMBLED nodal masses projected on `dir`. Closed form Σ w_i²·invMproj_i (the signs square
    // away), w=[(1−s),s,(1−t),t] — the B1 gapModeInvMass generalized from the NTS [slave|seg] operator
    // to the 4-node edge operator. m_eff = 1/(returned); ≤0 ⇒ massless (caller cannot soft-size).
    double edgeGapModeInvMass(const double dir[3], double s, double t) const;

    // ADR-57 E5 — the edge-edge SOFT=1-analogue NORMAL penalty. Under an explicit integrator
    // (explicitTimeStep() >= 0) with a valid dt, returns the Courant-stable
    // k_soft = softScale·4·m_eff/dt², m_eff = 1/edgeGapModeInvMass(n,s,t); otherwise (soft off /
    // implicit / no dt-or-mass) returns the configured kn ⇒ byte-identical. The B1 softKn for the edge.
    double softKnEdge(class Integrator *theIntegrator, const double n[3], double s, double t);

    // ADR-57 E5 — the edge-edge SOFT TANGENTIAL (Coulomb stick) penalty, the B1-kt n→t rule on the edge
    // operator: k_soft_t = softScale·4·m_eff_t/dt², m_eff_t the WORST-CASE (smallest) edge gap-mode mass
    // over the two basis tangents t1,t2 to n, so a stiff friction kt never throttles dt_cr via the stick
    // mode ω_t. Same gate as softKnEdge (soft off / implicit / no dt-or-mass ⇒ the configured kt).
    double softKtEdge(class Integrator *theIntegrator, const double n[3], double s, double t);

    // Ladruno (soft under any explicit integrator): the step size of the SOFT penalties of this
    // evaluation. < 0 ⇒ the integrator assembles a contact stiffness (static / implicit) and the
    // configured penalty applies; else the step size (0 ⇒ not known yet, the caller warns and uses
    // the configured penalty). CentralDifferenceLadruno (and its SMS subclasses) keep their own
    // getCurrentDeltaT(). Any other transient integrator is asked to form this adapter's tangent
    // with the add*ToTang calls RECORDING instead of assembling (stiffnessProbe): one that requests
    // no stiffness (stock CentralDifference, NewmarkExplicit, ExplicitDifference, ExplicitBathe) is
    // explicit for the contact, and dt = Domain::getDT(), or the last committed step for an
    // integrator that forms the residual at the committed time (stock CentralDifference, where
    // getDT() is 0). No integrator is named. The probe leaves tang untouched.
    double explicitTimeStep(class Integrator *theIntegrator);

    // B3 (P2b-2c): assemble the consistent ∂n/∂u geometric NORMAL tangent block
    // K_geom = kn·gN·∂²gN/∂u² into `tang` (SEGMENT mode). Re-projects the current config
    // (deterministic ⇒ the SAME ξ̄/n/gap the residual used) and calls the oracle-validated
    // LadrunoContactProjection::normalGeomTangent. Active mask = penetrating + in-bounds;
    // for a flat facet the slave block is identically 0 (byte-identity contract). SYMMETRIC.
    void addNormalGeomTang(double fact);

    // C2.1: integrate the mortar facet pair at the current trial config. Fills D,M,g̃
    // (LadrunoMortarKernel::integratePair) + the per-facet master normal n. Returns true
    // if the overlap is non-empty (status 0); false ⇒ no contribution this evaluation.
    bool mortarActive(double D[4][4], double M[4][4], double g[4], double n[3]) const;
    // C2.1: assemble the mortar penalty tangent K_c = epsN·B̃ᵀ diag(act/a) B̃ ⊗ (n⊗n)
    // into `tang` (material/penalty only — geometric ∂{D,M,n}/∂u deferred). Shared by
    // addKtToTang / addKiToTang (the penalty K_initial == K_current). Same active mask
    // as the residual. fact = the integrator's c1 (or 1 for statics).
    // initialStiff=true (addKiToTang path) forces the friction STICK tangent kt·P_t (SPD ⇒ a
    // Modified/Initial-Newton contraction), instead of the rank-deficient slip tangent — mirrors
    // the SEGMENT addKiToTang rule (gate Q5). Default false (addKtToTang = current slip/stick).
    void addMortarTang(double fact, bool initialStiff = false);

    // ADR-85 T3 -- the 2D mortar pair evaluator (mode == MORTAR, ndm == 2). Gathers the
    // CURRENT trial config of both 2-node segments and calls
    // LadrunoContact2DKernel::mortarSegmentPair2D. Returns true iff status == MORT2D_OK
    // (fills D/M/g + the per-pair CURRENT master normal n, re-derived from Xm exactly
    // like the 3D mortarActive re-derives n via facetNormal -- PairResult2D carries no
    // normal field by design, ADR-85 T3 spec); false on ANY refusal (EMPTY/DEGEN/ALIGN),
    // with `refusalOut`/`cosOut` ALWAYS written (A2: the caller routes
    // WARN_2D_PERP_NO_NTS off `refusalOut` without re-deriving cos_t -- the staleness
    // trap on the exact quantity the gate turns on).
    bool mortarActive2D(double D[2][2], double M[2][2], double g[2], double n[2],
                        int &refusalOut, double &cosOut) const;
    // ADR-85 T3 -- the 2D mortar Coulomb/Tresca friction FORCE (the C3.1 addMortarFriction
    // twin, stride-2, SCALAR per slave node -- MortarNormalState slot [0] only, the T2
    // scalar-store discipline: never a 2-vector differenced componentwise). p_normal[I] <
    // 0 gates contact; N_I = -p_normal[I]; the slip is t_hat . (weighted relative
    // DISPLACEMENT)/a_I, engagement-referenced (gT0[0]) then ALM-offset by
    // lambdaT[0]/epsT (the C3.3 offset trick, epsT = kt); LadrunoFrictionKernel::
    // returnMap1D does the scalar return map. Scatters tFric*t_hat via D (slave) / -M
    // (master), exactly like the normal force.
    void addMortarFriction2D(const double D[2][2], const double M[2][2], const double n[2],
                             const double p_normal[2], class LadrunoContactDomain *cd);
    // ADR-85 T3 -- the 2D MESH-TIE force (the C4 addMortarTieForce twin, stride-2). Builds
    // the FULL 2-vec weighted relative DISPLACEMENT r_I (no gT0 -- the bond exists from
    // the as-built config), z-pads it into the EXISTING 3-wide accumulateMortarTie/
    // lambdaTie accumulators (the T1b n[3] idiom -- no overload), and assembles
    // t_I = lambdaTie[0..1] + epsTie*(r_I/a_I) (NO clamp), scattered via D/-M.
    void addMortarTie2D(const double D[2][2], const double M[2][2], class LadrunoContactDomain *cd);
    // ADR-85 T3 -- the 2D mortar tangent (the C2/C3.2 addMortarTang twin, stride-2).
    // isTie -> epsTie*Gram(x)I_2 (frozen active set, both components tied); else the
    // penalty Gram epsN*Gram(x)(n(x)n) on the SAME W[I] KKT mask the residual used, plus
    // (mu>0 || cohesion>0 || tauMax>0) the friction cross term via tangentBlock1D --
    // K2[i][j] = Kss_s*that_i*that_j + dTN_s*that_i*n_j, dTN_s ALREADY carrying kn(=epsN)
    // (LadrunoFrictionKernel.h:270-271 -- do NOT reapply it, the T2 kn^2 catch).
    // initialStiff forces the SPD stick block (gtForKss = gpT[0]), mirroring addMortarTang.
    void addMortarTang2D(double fact, bool initialStiff = false);

    Vector resid;   // size-0 in P1a; ndm in P2a; ndm*(1+nps) in P2b
    Matrix tang;    // 0x0 in P1a; ndm x ndm in P2a; ndof x ndof in P2b

    // P2a rigid-plane binding (mode = RIGID_PLANE); unused/zero in P1a.
    // ADR-57 E2: EDGE_EDGE = a 4th mode of this one adapter (no new class tag — mirrors
    // RIGID_PLANE/SEGMENT/MORTAR sharing the runtime FE tag; the ADR Where/§classTags decision).
    enum Mode { EMPTY = 0, RIGID_PLANE = 1, SEGMENT = 2, MORTAR = 3, EDGE_EDGE = 4 };
    Mode mode;
    Node *theSlave;
    int ndm;
    double planeP0[3];
    double planeN[3];
    double kn;

    // P2b SEGMENT binding (mode == SEGMENT)
    Node *segNode[4];   // master segment nodes (tri-3 → 3, quad-4 → 4)
    int nps;            // nodes per segment
    double orientDir[3];// fixed direction toward the slave's allowed half-space
                        // (the derived normal is flipped to satisfy n·orientDir>0)

    // ADR-63 #4a: averaged nodal-normal smoothing (SEGMENT mode). When useSmoothNormal,
    // segmentActive() uses evalSegmentSmooth() with these nps FROZEN nodal normals (installed by
    // setSmoothNormals from the engine's per-handle field) instead of the faceted normalOriented();
    // orientDir is the degenerate-blend fallback. Default false ⇒ the faceted path ⇒ byte-identical.
    bool   useSmoothNormal = false;
    double nodalNorm[4][3];
    // ADR-63 P2.1 — this segment's nps shared-edge flags (1 = interior/shared edge, 0 = free edge),
    // from the engine's topological mask. Default all-zero ⇒ the facet-ownership guard never fires
    // (P1 behaviour); setSmoothNormals installs the real mask. See evalSegmentSmooth().
    int    sharedEdge[4] = {0, 0, 0, 0};
    // #1227: the slave's ownership group + this adapter's slot in it (see setOwnerGroup)
    std::shared_ptr<LadrunoNtsOwnerGroup> ownerGroup;
    int    ownerSlot = -1;

    // P3 friction binding (active only in SEGMENT mode with mu>0)
    double kt;          // tangential penalty
    double mu;          // Coulomb friction coefficient (<=0 ⇒ frictionless P2b path)
    double muc;         // D2: viscous normal-stabilization coeff (p_visc = muc*gap_rate; 0 ⇒ off).
                        // RIGID_PLANE/SEGMENT (D2.1) + MORTAR contact (D2.2, NOT ties); force-only under
                        // CDL (explicit), force + a C=muc·(B/B̃)ᵀ(B/B̃) damping tangent (addCtoTang) under implicit.
    Domain *theDomain;  // for the LAZY engine re-fetch (wipe deletes the engine, so
                        // we must not cache LadrunoContactDomain*); null ⇒ no friction
    int contactTag;     // friction-state key: contact definition tag ...
    int segIndex;       // ... and the GLOBAL master-segment ordinal (rebuild-stable)
    bool consistentTan; // P3.5: include the non-symmetric d_TN⊗n column (false ⇒ symmetric)
    bool consistentNormal; // B3 (P2b-2c): SEGMENT — add the consistent ∂n/∂u geometric normal
                        // tangent (kn·gN·∂²gN/∂u²). false ⇒ shipped kn·BᵀB only (byte-identical).
    double softScale;   // B1 (P4): SOFT=1 SOFSCL (>0 ⇒ on). RIGID_PLANE + SEGMENT (NTS). Under the
                        // explicit integrator (explicitTimeStep() >= 0) getResidual replaces kn
                        // with the Courant-stable k_soft = SOFSCL·4·m_eff/dt² (m_eff from the nodal
                        // masses); inert otherwise ⇒ kn used ⇒ byte-identical.

    // C2.1 MORTAR binding (mode == MORTAR). The penalty epsN rides `kn`. The slave-facet
    // ordinal `slaveFacetIndex` (+ contactTag) keys the per-node λ_N state in C2.2.
    Node *mortarSlave[4];   // slave facet nodes  (tri-3 → 3, quad-4 → 4)
    Node *mortarMaster[4];  // master facet nodes
    int npsS, npsM;         // slave / master nodes-per-facet
    int slaveFacetIndex;    // GLOBAL slave-facet ordinal (rebuild-stable; C2.2 λ_N key)
    int masterFacetIndex = -1;  // ADR-157: GLOBAL master-facet ordinal (rebuild-stable; friction key)

    // ADR-57 E2 EDGE_EDGE binding (mode == EDGE_EDGE). The 4-node edge pair [sa, sb | ma, mb];
    // epsN rides `kn`, contactTag keys the Domain-owned EdgeEdgeState (with the ordered node tags).
    Node *edgeNode[4];      // {slave edge node A, slave edge node B, master edge node A, B}
    bool  edgeAlm;          // E6: inject the per-pair λ_N (p = min(0, λ_N + εN·gN)); off ⇒ λ_N≡0 (E2 penalty)

    // ADR-85 T1b -- 2D NTS bindings (SEGMENT mode with ndm == 2). Default member
    // initializers (the useSmoothNormal NSDMI pattern) so every 3D ctor leaves
    // them null/0 untouched; only the 2D ctor sets them.
    double nts2dSigma   = 0.0;   // per-master-surface committed orientation (How/2 vote)
    double nts2dLref    = 0.0;   // min INITIAL master segment length (kernel relative gauge)
    // ADR-85 T2 (D5) -- prevFar/nextFar are stored as (armed-flag, TAG) rather than a
    // raw Node*. The far node is OUTSIDE this pair's own connectivity (the FE_Element
    // DOF_Groups are only [slave | segNodes]), so nothing re-validates it the way the
    // framework re-validates connectivity nodes on removal. A raw pointer captured at
    // handle() time and held across getResidual/getTangent calls would read freed
    // memory if that node is later removed without an intervening handle() rebuild --
    // a genuine use-after-free, not a bookkeeping slip (the contact-review recon
    // note). Re-resolving through theDomain by TAG on every access (see
    // nts2dPrevFarNode/nts2dNextFarNode below) turns "the node is gone" into a clean
    // domain->getNode()==0, which every consumer already treats as "no neighbour /
    // open terminal end" (the null-Node* contract these fields always had) -- so a
    // pruned far node stands the pair down to that SAME already-handled state instead
    // of dereferencing freed memory, and contact continues on the surviving pairs.
    bool nts2dHasPrevFar = false;   // was a predecessor armed at construction?
    int  nts2dPrevFarTag = 0;       // its node tag (meaningless unless nts2dHasPrevFar)
    bool nts2dHasNextFar = false;   // was a successor armed at construction?
    int  nts2dNextFarTag = 0;       // its node tag (meaningless unless nts2dHasNextFar)
    // live re-resolution: 0 <=> "no neighbour" (never armed OR the node no longer
    // resolves in theDomain -- both collapse to the SAME, already-handled null case).
    Node *nts2dPrevFarNode(void) const;
    Node *nts2dNextFarNode(void) const;

    // C3.1 MORTAR friction (active in MORTAR mode when mu>0 ∨ cohesion>0 ∨ tauMax>0). epsT (the
    // tangential penalty) rides `kt`; mu reuses the friction `mu` member. cohesion/tauMax complete
    // the unified cone cap = min(μN+c, τmax). consistentTan reuses the friction member.
    double mortarCohesion;  // adhesive intercept c
    double mortarTauMax;    // Tresca shear cap (≤0 ⇒ no upper cap)
    bool   isTie;           // C4: MESH-TIE pair (full 3-vec r→0, no clamp/friction); kn carries epsTie

    // ADR-155 (G-9) -- 3D mortar normal-gap shift. mortarActive() returns the SHIFTED weighted gap
    // g~_I -> (g~_I/a_I + s_I)*a_I, s_I = gapOffset + adjust_I, so EVERY consumer (residual, tangent,
    // friction cone, viscous mask, SOFT=2, the global lambda_N accumulator and the penetration query)
    // sees one gap. adjust_I = -gbar_I at the REFERENCE config (X, zero displacement), computed once
    // per adapter (deterministic, so a rebuilt adapter recomputes the same value -- no Domain state).
    // NSDMI => every existing ctor call is inert (hasGapShift false => mortarActive byte-identical).
    bool   hasGapShift     = false;
    double gapShiftOffset  = 0.0;
    bool   gapShiftAdjust  = false;
    double gapShiftAdjTol  = 0.0;     // 0 => adjust every paired node; >0 => only |gbar_ref| <= tol
    mutable bool   gapShiftRefReady = false;
    mutable double gapShiftRef[4]   = {0.0, 0.0, 0.0, 0.0};   // -gbar_I at the reference config

    // Ladruno ADR-159 -- the smoothed contact law (3D mortar, opt-in; NSDMI => inert).
    //  smoothBand (= -smoothN g0 > 0, a LENGTH): the normal pressure P(x), x = -(lambda + epsN*gbar),
    //    is the C1 quadratic onset P = (x+S)^2/(4S) over |x| < S = epsN*g0 (0 below, the ramp x
    //    above), and the friction traction is scaled by the C1 onset chi(x) = t^2(3-2t),
    //    t = (x+S)/(2S) clamped to [0,1]. Outside the band both are the shipped law exactly.
    //  smoothSlip (= -smoothT r > 0, dimensionless): the stick/slip corner of the return map is
    //    rounded over |‖tT*‖ - cap| < r*cap (LadrunoFrictionKernel::frictionReturnMapSmooth).
    double smoothBand = 0.0;
    double smoothSlip = 0.0;
    // P, dP/dx, chi, dchi/dx of the smoothed law at the augmented pressure argument pr (= -x).
    void mortarSmoothLaw(double pr, double &P, double &dP, double &chi, double &dchi) const;

    // Ladruno WP-270 -- the consistent mortar normal tangent (3D mortar contact, opt-in; NSDMI =>
    // inert). Replaces only the normal penalty-Gram block of addMortarTang on the CURRENT tangent;
    // the initial-stiffness path, the -tie Gram and the friction block are unchanged.
    bool mortarGeomTan = false;
    // the trial positions x = X + u of this pair's slave / master facet nodes (as mortarActive reads them)
    void mortarTrialCoords(double Xs[4][3], double Xm[4][3]) const;

    // ADR-85 T3 -- 2D MORTAR bindings (mode == MORTAR, ndm == 2). NSDMI so every 3D
    // MORTAR ctor call leaves them at their default/inert value, untouched (the T1b
    // nts2dSigma/nts2dLref NSDMI pattern generalized to MORTAR mode).
    double mortar2dSigma        = 0.0;    // the committed interface-level orientation vote
    double mortar2dLref         = 0.0;    // the mortar interval-clip relative gauge (BOTH surfaces)
    bool   mortar2dNtsCoDeclared = false; // an NTS contact is declared on the same surfaces
                                          // (How/3 ownership protocol, decision 2b.4): true ⇒
                                          // an ALIGN refusal stands down SILENTLY (NTS owns it);
                                          // false ⇒ WARN_2D_PERP_NO_NTS fires once, naming the pair.
                                          // A TIE pair ignores it (always warns -- REVIEW FIX T3).
    bool   mortar2dPerpWarned    = false; // REVIEW FIX (T3, efficiency): once this FE has fired (or
                                          // lost the warnOnce race for) WARN_2D_PERP_NO_NTS, skip
                                          // the per-eval warnOnce set lookup on a permanently
                                          // perpendicular pair.

    // C3.1: assemble the mortar Coulomb/Tresca friction force into `resid` (called from the MORTAR
    // getResidual after the normal block). p_normal[I] = the per-node normal pressure (≤0; the
    // C2 value); for each in-contact node it builds the LOCAL weighted tangential gap, runs the
    // shipped return map (engagement origin + committed slip on the Domain), and scatters the
    // tangential traction via D/M exactly like the normal force. cd = the (non-null) engine.
    void addMortarFriction(const double D[4][4], const double M[4][4], const double n[3],
                           const double p_normal[4], class LadrunoContactDomain *cd,
                           const double *chi = 0);   // Ladruno ADR-159: onset weights (0 => 1)

    // C4: assemble the MESH-TIE force into `resid`. For each slave node I build the FULL 3-vec
    // weighted relative DISPLACEMENT r_I = Σ_J D_IJ u_s,J − Σ_K M_IK u_m,K (from getTrialDisp — the
    // bond exists from the as-built config, so no gT0), form the tie traction t_I = λ_tie,I +
    // epsTie·(r_I/a_I) (NO clamp), and scatter it via D/−M like the normal force (f^s_K = −Σ D_KI t_I,
    // f^m_L = +Σ M_IL t_I). Reports r_I into the Domain GLOBAL accumulator (for the commit Uzawa +
    // the ‖r‖ query). cd may be null ⇒ a pure penalty tie (λ_tie≡0, no global accumulation).
    void addMortarTieForce(const double D[4][4], const double M[4][4],
                           class LadrunoContactDomain *cd);

    // ADR-57 E2 — EDGE_EDGE geometry at the current trial config. Gathers the 4 edge-node positions
    // (X+u), runs LadrunoEdgeKernel::closestPtSegSeg, and (for an EE_OK, MARGIN-INTERIOR crossing —
    // a parallel/zero-length/near-vertex pair is REFUSED ⇒ returns false) fills the signed gap gN
    // (with `committedSign`, or — if 0 — captured from orientDir, the chosen sign returned in
    // *outSign), the oriented common-perpendicular normal n, the closest-point parameters s,t, and
    // the B-operator rows B[4][3] = [(1−s)n, s n, −(1−t)n, −t n]. const (the sign CAPTURE / state
    // mutation is done by the caller in getResidual, mirroring the SEGMENT friction engagement).
    bool edgeGeom(double &gN, double n[3], double &s, double &t, double B[4][3],
                  int committedSign, int *outSign) const;

    // ADR-57 E3 — tangential SLIP at the closest point, from DISPLACEMENT not position (the C3.1 trap:
    // the closest-point construction makes the relative POSITION purely normal). gT = tangentPart(
    // (1−s)u_a0 + s u_a1 − (1−t)u_b0 − t u_b1, n). Shared by getResidual (force) + addKtToTang (the
    // friction tangent reads the SAME slip at the committed gpT). const (the engagement capture is the
    // caller's, on the Domain-owned EdgeEdgeState — mirrors the SEGMENT friction path).
    void edgeSlip(double s, double t, const double n[3], double gT[3]) const;

    // B2 (P5) — the SOFT=2 segment-based EXPLICIT penalty force (frictionless, single-pass, no ALM).
    // Re-integrates the facet pair (mortarActive ⇒ clip→Gauss D,M,g̃,n), sizes a Courant-stable
    // per-slave-node penalty k_soft,I = softScale·4·m_eff,I/dt² from the assembled nodal masses
    // (m_eff,I = 1/(B_I M⁻¹ B_Iᵀ), B_I = [D,−M]/a_I — the segment-based gap-mode generalized mass),
    // and scatters p_I = min(0, k_soft,I·ḡ_I) self-equilibratingly along n (f^s = −(D·p)n,
    // f^m = +(Mᵀ·p)n) — exactly like the C2 normal block but with the SOFT penalty instead of
    // λ+epsN. Called ONLY from the MORTAR getResidual under the explicit CDL (softScale>0); under
    // implicit the caller falls through to the shipped penalty/ALM path (configured epsN). dt comes
    // from the integrator; a contact node with no assembled mass / no dt falls back to the configured
    // epsN (warn once), mirroring B1's softKn.
    // Ladruno: dt is explicitTimeStep() (>= 0), computed by the caller.
    void addSoft2Penalty(double dt);

    // Ladruno: the stiffness probe of explicitTimeStep(): while stiffnessProbe is set,
    // zeroTangent/addKtToTang/addKiToTang/addCtoTang only record whether a stiffness
    // (fact != 0) was requested.
    bool stiffnessProbe    = false;
    bool probeSawStiffness = false;
};

#endif
