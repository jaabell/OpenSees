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

// ADR-39 P1b — LadrunoContactDomain: the contact engine attached to Domain,
// parallel to it. Owns the contact surfaces + contact-pair DEFINITIONS and (P2+)
// the path-dependent pair STATE (gap0, friction). It is the single, integrator-
// agnostic home for contact state so the assembly-side adapters (LadrunoContactFE,
// created fresh every handle()) stay stateless VIEWS.
//
// Lifetime (design gate): a Domain owns at most one (nullable -> zero cost,
// byte-identical to stock). It SURVIVES domainChanged (which runs
// AnalysisModel::clearAll, not Domain::clearAll) and is deleted on Domain::clearAll
// (the ops.wipe path) + ~Domain. commit()/revertToLastCommit() are driven by the
// matching Domain hooks so path-dependent state commits/reverts integrator-
// agnostically (BLOCKER-1/2 from the design gate).
//
// P1b scope: skeleton + lifecycle plumbing, ZERO force (the narrow phase is P2).
// buildAdapterCount() reports how many (empty-connectivity, zero) adapters the
// handler should inject — one per contact definition.
//
// See Ladruno_implementation/39_ladruno_contact_domain_adr.md + _adr39_p1b_design.md.

#ifndef LadrunoContactDomain_h
#define LadrunoContactDomain_h

#include <vector>
#include <map>
#include <utility>
#include <set>

#include "LadrunoContactReemit.h"      // ADR-60: finite-sliding re-emit metric + trigger (header-only)
#include "LadrunoContactNormalField.h" // ADR-63 #4a: nodal-normal smoothing field (header-only)

class LadrunoContactSurface;
class ID;
class Domain;   // ADR-60: needsResort(Domain*) looks up committed slave coords by tag
class Vector;   // ADR-78 P2: the flat definitions pack
class Channel;  // ADR-78 P2: sendSelf/recvSelf ride Domain::sendSelf's channel

class LadrunoContactDomain
{
  public:
    LadrunoContactDomain();
    ~LadrunoContactDomain();

    // --- model definition (from the contactSurface / contact commands) ---
    int addSurface(LadrunoContactSurface *surf);          // takes ownership
    LadrunoContactSurface *getSurface(int tag) const;

    // ADR-78 removal lane — reconcile the declared contact with a domain the
    // ANALYSIS has been shrinking underneath it (`recorder Collapse` /
    // `remove node`). Called at the top of every handle().
    //
    // Prunes removed nodes from every surface, then RETIRES any interaction
    // whose master or slave surface no longer has anything left, reporting both
    // by name on opserr. Returns the number of interactions retired by this call.
    //
    // Why this is not a regression of ADR-78 P1's fail-loud rule: P1 aborts
    // because a missing node used to be indistinguishable from a deck typo. It
    // no longer is -- OPS_LadrunoContactSurface() rejects a non-existent tag at
    // DECLARATION time -- so absence at handle() time can only mean the analysis
    // removed it, and continuing without a body that no longer exists is the
    // physically correct answer rather than a silent degradation. The `-kn auto`
    // / `-soft` / kn<=0 aborts are untouched; apeGmsh ADR 0092 INV-1 leans on
    // those, not on this path.
    int pruneRemovedNodes(Domain *dom);
    // a contact interaction between a master and a slave surface (+ P2 params).
    // outward (optional, null = auto): a direction toward the slave's allowed
    // half-space, used to orient the derived segment normal (design-gate BLOCKER-1);
    // null = the handler auto-derives it from the slave-vs-segment geometry.
    // knAuto: if true, kn is auto-sized per (slave,segment) pair at handle() time
    // from the owning solid element's stiffness (P2b-2b). The passed kn is then a
    // placeholder (0) and ignored; the handler computes the real value.
    int addContact(int tag, int masterSurfTag, int slaveSurfTag,
                   double kn, double kt, double mu, const double *outward = 0,
                   bool knAuto = false, double cellFrac = 1.0,
                   bool consistentTan = false, double muc = 0.0,
                   bool consistentNormal = false, double softScale = 0.0,
                   bool enableReemit = false, double resortFrac = 0.5, int resortEvery = 0,
                   bool smoothNormal = false,    // ADR-63 #4a nodal-normal smoothing (off ⇒ identical)
                   bool outwardWinding = false); // ADR-85 F1 `-outward winding` (2D NTS; off ⇒ identical)
    int getNumContacts(void) const { return (int)theContacts.size(); }

    // --- P2b: faceted node-to-segment penalty contact. A Contact references a
    //     MASTER_SEGMENTS surface + a SLAVE_NODES surface; the handler builds one
    //     LadrunoContactFE per (slave node, master segment) pair. Exposed so the
    //     handler (OPS_Analysis) can read the definition. ---
    struct Contact {
        // ADR-78 removal lane: set when the ANALYSIS removed every node of one of
        // this interaction's surfaces at runtime (`recorder Collapse` / `remove
        // node`). A retired interaction is skipped by handle() with a NAMED
        // notice -- never silently. It cannot mask a deck typo, because a tag
        // that does not exist is now rejected at declaration time.
        bool retired = false;
        int tag, masterSurfTag, slaveSurfTag;
        double kn, kt, mu;
        bool knAuto;            // true => kn auto-sized from the master element (P2b-2b)
        bool hasOutward;        // true if an explicit orientation direction was given
        double outward[3];      // orientation direction toward the allowed half-space
        double cellFrac;        // P2.5 bucket-sort cell = cellFrac * median seg diag
                                // (1.0 default; a huge value => 1 bucket => brute force)
        bool consistentTan;     // P3.5: true => non-symmetric consistent friction tangent
                                // (quadratic, needs FullGeneral/UmfPack); false (default)
                                // => the symmetric tangent (solver-safe on any system)
        double muc;             // ADR-41 D2: viscous normal-stabilization coefficient (p_visc =
                                // muc*gap_rate). 0 (default) => no viscous term (byte-identical).
        bool consistentNormal;  // B3 (P2b-2c): true => assemble the consistent ∂n/∂u geometric
                                // normal tangent (kn·gN·∂²gN/∂u²) for quadratic Newton on curved /
                                // large-sliding interfaces. false (default) => kn·BᵀB (byte-identical).
        double softScale;       // B1 (P4): LS-DYNA §26.15 SOFT=1 scale SOFSCL (>0 ⇒ on). Under an
                                // explicit integrator the adapter REPLACES kn with the
                                // Courant-stable k_soft = SOFSCL·4·m_eff/dt² each step (m_eff from the
                                // nodal masses), so the contact never throttles dt_cr. Inert under any
                                // implicit integrator (the configured kn is used ⇒ byte-identical).
                                // Requires a base -kn (auto/fixed) — soft is a modifier on the penalty.
        // ADR-60: finite-sliding NTS re-emit. Default-initialized so stack construction can never
        // flip the feature on (gate Lens-B B4). enableReemit opts in (`-reemit`); resortFrac = the
        // drift fraction of the search band that triggers a re-sort; resortEvery = min commits
        // between re-sorts (0 ⇒ the default floor). OFF (default) ⇒ no anchors registered ⇒
        // needsResort() is O(1)-false ⇒ byte-identical to the shipped path.
        bool   enableReemit = false;
        double resortFrac   = 0.5;
        int    resortEvery  = 0;
        // ADR-63 #4a: averaged nodal-normal smoothing (smooth N(X) master field). Opt in with
        // `-smoothNormal`. Default-initialized so stack construction can never flip it on (gate
        // BLOCKER-IDENTITY, mirrors enableReemit). OFF (default) ⇒ no field built ⇒ the faceted
        // normalOriented() path ⇒ byte-identical to the shipped contact.
        bool   smoothNormal = false;
        // ADR-85 F1: `-outward winding` — the 2D NTS interface-level orientation vote is
        // BYPASSED and sigma is fixed at +1, i.e. every master segment's normal is
        // perp(t) = (-t_y, t_x) of ITS OWN travel direction (the slave lies to the LEFT of
        // the chain's traversal). Unlocks flush interfaces (coincident centroids ⇒ the vote
        // is degenerate) and closed-loop / strongly-curved masters (⇒ the vote SPLITS).
        // Because the vote is what today catches a mis-wound run, winding carries its OWN
        // handle()-time requirement that the master form ONE CONNECTED CHAIN — the
        // chain-integrity scan is vacuous for disjoint segments. 2D NTS only: refused with
        // -mortar and with an explicit -outward vector at the command surface. Mutually
        // exclusive with hasOutward by construction. Default-initialized so stack
        // construction can never flip it on (the enableReemit/smoothNormal precedent);
        // OFF (default) ⇒ the shipped vote runs ⇒ byte-identical.
        bool   outwardWinding = false;
    };
    const Contact &getContact(int i) const { return theContacts[i]; }

    // --- ADR-41 C2: a MORTAR contact references a SLAVE_SEGMENTS surface + a
    //     MASTER_SEGMENTS surface; the handler (C2.1) builds a clipped-GP mortar
    //     adapter per (slave facet, master facet) pair and the frictionless
    //     commit-cycle ALM (C2.2) augments lambda_N here. C2.0 only STORES the
    //     definition (a separate vector the NTS handler loop does not read), so the
    //     command surface exists and is byte-identical/inert until C2.1 consumes it. ---
    struct MortarContact {
        // ADR-78 removal lane: set when the ANALYSIS removed every node of one of
        // this interaction's surfaces at runtime (`recorder Collapse` / `remove
        // node`). A retired interaction is skipped by handle() with a NAMED
        // notice -- never silently. It cannot mask a deck typo, because a tag
        // that does not exist is now rejected at declaration time.
        bool retired = false;
        int tag, masterSurfTag, slaveSurfTag;
        double kn;              // penalty / epsN seed; knAuto => sized from the solid (C2.1)
        bool   knAuto;
        double epsN;            // ALM normal penalty (C2.2); epsNAuto => = kn auto-size
        bool   epsNAuto;
        double augTol;          // Uzawa augmentation tolerance on ||g~||_inf (C2.2)
        int    maxAug;          // max augmentations per step (C2.2)
        int    ngp;             // slave-facet Gauss rule order (default 2 = 3-pt)
        bool   hasOutward;
        double outward[3];
        double cellFrac;        // broad-phase bucket-sort cell scale (shared with NTS)
        // ADR-41 C3.1 — friction (Coulomb/Tresca on the unified cone min(μN+c, τmax)). All ≤ 0 ⇒
        // the frictionless C2 path. epsT = the tangential penalty (epsTAuto ⇒ = the normal penalty).
        double mu;              // Coulomb friction coefficient
        double epsT;            // tangential penalty
        bool   epsTAuto;        // size epsT from the normal penalty at handle() time
        double cohesion;        // adhesive intercept c
        double tauMax;          // Tresca shear cap (≤0 ⇒ no upper cap)
        bool   consistentTan;   // C3.2: non-symmetric Coulomb friction tangent
        // ADR-41 C4 — mesh-tying: a PERMANENT bond (the zero-gap limit). isTie ⇒ the handler builds
        // tie adapters (active set frozen ON, the FULL 3-vec r→0, no clamp/friction). epsN is the tie
        // penalty epsTie (auto ⇒ sized from the owning solid, like the contact penalty). Mutually
        // exclusive with friction (mu/cohesion/tauMax) — refused at the command surface.
        bool   isTie;
        double muc;             // ADR-41 D2.2: viscous normal-stabilization coeff on the mortar contact
                                // (0 ⇒ off; not allowed with isTie — a bond has no chatter regime).
        double softScale;       // B2 (P5): LS-DYNA §26.15 SOFT=2 scale SOFSCL (>0 ⇒ on). Under an
                                // explicit integrator the adapter REPLACES the per-facet
                                // epsN with the Courant-stable k_soft = SOFSCL·4·m_eff/dt² per slave node
                                // (segment-based gap-mode mass) and assembles a pure single-pass penalty
                                // over the clipped overlap — catching the corner/edge/T-intersection
                                // cases NTS SOFT=1 misses, dt_cr un-throttled. Inert under implicit
                                // (falls through to the shipped penalty/ALM ⇒ byte-identical). MVP is
                                // frictionless (refused with mu/cohesion/tauMax/isTie/muc upstream).
        // ADR-57 E2 — `-edgeedge` opt-in: enable the perpendicular edge-edge fallback on this mortar
        // contact (the cos_t→0 pairs the face-mortar clip degenerates on are routed to a dedicated
        // segment-segment penalty). OFF by default ⇒ byte-identical. edgeKn = the edge-edge penalty
        // (≤0 ⇒ default to the resolved mortar penalty; edgeKnAuto ⇒ size per master facet like
        // -epsN auto). edgeBand = the gap activation band d_band (≤0 ⇒ default from the facet edge
        // length). Friction (-edgeMu) is E3; SOFT/ALM are E5/E6 — penalty normal only in E2.
        bool   edgeEdge;
        double edgeKn;
        bool   edgeKnAuto;
        double edgeBand;
        // ADR-57 E3 — edge-edge friction (Coulomb/Tresca on the unified cone min(μN+c, τmax)). All ≤0
        // ⇒ the frictionless E2 path. edgeKt = the tangential penalty (≤0 ⇒ defaults to the edge normal
        // penalty at handle() time, with a warning); edgeConsistentTan ⇒ the non-symmetric Coulomb Csl.
        double edgeMu;
        double edgeKt;
        double edgeCohesion;
        double edgeTauMax;
        bool   edgeConsistentTan;
        // ADR-57 E5 — `-edgeSoft <SOFSCL>`: the explicit Courant-stable SOFT penalty for the edge-edge
        // fallback (the B1/B2 SOFT analogue, edge gap-mode m_eff). >0 ⇒ on; under an explicit
        // integrator the edge penalty is replaced by k_soft = SOFSCL·4·m_eff/dt² so
        // edge-on impact runs at the structural dt_cr. Inert under implicit ⇒ byte-identical.
        double edgeSoftScale;
        // ADR-57 E6 — `-edgeAlm`: the optional one-scalar commit-cycle ALM for the edge-edge fallback.
        // A per-pair normal multiplier λ_N (Uzawa'd once per commit: λ_N ← min(0, λ_N + εN·gN)) drives
        // the penetration → an εN-INDEPENDENT tol; the held-load `analyze_augmented` proc reads
        // `ladrunoEdgePenetration`. OFF by default ⇒ the E2 penalty path (λ_N≡0) ⇒ byte-identical.
        // Implicit-only (the mass-only explicit tangent degenerates Uzawa to single-pass penalty — the
        // disclosed ADR-47 limitation, inherited). edgeAugTol = the augmentation tolerance (metadata;
        // the proc passes its own augTol, mirroring the mortar augTol/maxAug).
        bool   edgeAlm;
        double edgeAugTol;
        // ADR-85 T3 -- SS How/7 thickness convention: 2D mortar interval integrals produce
        // force PER UNIT THICKNESS, so a 2D declaration carries a plane-model thickness h
        // (default 1.0, loudly documented). Applied ONCE, where each density enters the
        // residual, at the 2D injection site in the handler (epsN/epsT/muc/cohesion/tauMax/
        // epsTie) -- NEVER to lambdaN/lambdaT/lambdaTie, which INHERIT h through epsN*h*gbar
        // in the Uzawa update (scaling them again is the gated h^2 error, SS How/7). A 3D
        // mortar deck's thickness lives in its elements; -thickness on a 3D pair is a named
        // FATAL at handle() time. Meaningless (and refused at the command surface) without
        // -mortar.
        double hThickness;
        // ADR-155 (pile-contact R0.5) -- three opt-in controls. Default-initialized so stack
        // construction can never flip one on (the enableReemit/smoothNormal precedent); set by
        // setMortarContactOptions() after addMortarContact. All defaults => byte-identical.
        //  augmentMode: WHEN the commit-cycle Uzawa update (lambda_N / lambda_T / lambda_tie) runs.
        //    AUG_COMMIT (0, default) = on every Domain::commit (the shipped C2.2 behaviour);
        //    AUG_REQUEST (1) = only inside a ladrunoBeginAugment/EndAugment bracket (the held-load
        //    analyze_augmented recipe) -- a physical step is PURE PENALTY;
        //    AUG_NEVER (2) = never (pure penalty; the bracket is inert too).
        //  maxGap (>0 => on): handle()-time pairing guard -- a (slave facet, master facet) pair
        //    whose slave centroid lies farther than maxGap from the master facet's plane (current
        //    config) is NOT paired (the antipodal-facet guard on a closed surface). 3D only.
        //  gapOffset: a constant shift of the normal gap (gbar -> gbar + gapOffset); negative =
        //    a prescribed interference (a shrink fit without editing the geometry). 3D only.
        //  adjust (+ adjustTol, 0 => unlimited): the reference-config nodal weighted gap is
        //    subtracted per pair, so the as-meshed interface starts exactly closed and stress-free
        //    (only nodes with |gbar_ref| <= adjustTol are adjusted when adjustTol > 0). 3D only.
        int    augmentMode = 0;
        double maxGap      = 0.0;
        double gapOffset   = 0.0;
        bool   adjust      = false;
        double adjustTol   = 0.0;
        // Ladruno ADR-159 (pile-contact R0.8) -- the smoothed contact law, set by
        // setMortarSmoothing() (only when -smoothN/-smoothT was given => byte-identical otherwise).
        //  smoothN (> 0 => on, a LENGTH g0): the C1 quadratic normal onset over |gbar| < g0 plus the
        //    C1 friction-onset weight over the same band (LadrunoContactFE::mortarSmoothLaw).
        //  smoothT (0 < r < 1 => on): the rounded stick/slip corner over |‖tT*‖ - cap| < r*cap.
        //  Both are pure-penalty laws: they require augmentMode == AUG_NEVER (checked by the setter).
        double smoothN     = 0.0;
        double smoothT     = 0.0;
        // Ladruno WP-270 -- `-geomtan` on a mortar contact, set by setMortarGeomTangent() (only
        // when given => byte-identical otherwise): assemble the CONSISTENT normal-contact tangent
        // (the dual-number LadrunoMortarKernel::pairNormalTangent: p.dD, p.dM, p.dn and the exact
        // d(g~/a)) in place of the penalty Gram. Non-symmetric: needs a non-symmetric solver.
        bool   geomTan     = false;
    };
    enum { AUG_COMMIT = 0, AUG_REQUEST = 1, AUG_NEVER = 2 };
    // ADR-155 -- set the R0.5 options on an already-added mortar contact (by tag). <0 if the tag
    // is not a mortar contact or an option is invalid (gap shift on a -tie, negative maxGap...).
    int setMortarContactOptions(int tag, int augmentMode, double maxGap, double gapOffset,
                                bool adjust, double adjustTol);
    // Ladruno ADR-159 -- set -smoothN/-smoothT on an already-added (and already optioned) mortar
    // contact. <0 (named) on a -tie, an augmenting contact, or an out-of-range value.
    int setMortarSmoothing(int tag, double smoothN, double smoothT);
    // Ladruno WP-270 -- set the mortar `-geomtan` (the consistent geometric normal tangent) on an
    // already-added mortar contact. <0 (named) on a -tie (a bond's tangent is not the contact one).
    int setMortarGeomTangent(int tag, bool on);
    // Ladruno WP-274 -- the runtime tangent switch of an already-added contact (`contactTangent`).
    // setNtsGeomTangent: the NTS segment `-geomtan` record (ADR-39 B3, kn·gN·∂²gN/∂u²). <0 (named)
    // on a -smoothNormal contact (the adapter suppresses the faceted block there) or a 2D master
    // (the 2D lane accepts -geomtan as a no-op), where switching it ON would switch nothing. OFF
    // (the frozen-normal kn·BᵀB) always succeeds. The record feeds every later handle() and the
    // definitions stream (already on the wire, NTS slot); the live adapters are flipped by the
    // command, which owns the AnalysisModel.
    int setNtsGeomTangent(int tag, bool on);
    // 1 = NTS contact, 2 = mortar contact, 0 = no such contact. geomTan <- its record's flag,
    // isTie <- a mortar tie, twoD <- a 2D pair (a 2-node master or slave facet).
    int getContactTangentLane(int tag, bool &geomTan, bool &isTie, bool &twoD) const;
    int addMortarContact(int tag, int masterSurfTag, int slaveSurfTag,
                         double kn, bool knAuto, double epsN, bool epsNAuto,
                         double augTol, int maxAug, int ngp,
                         const double *outward = 0, double cellFrac = 1.0,
                         double mu = 0.0, double epsT = 0.0, bool epsTAuto = false,
                         double cohesion = 0.0, double tauMax = 0.0, bool consistentTan = false,
                         bool isTie = false, double muc = 0.0, double softScale = 0.0,
                         bool edgeEdge = false, double edgeKn = 0.0, bool edgeKnAuto = false,
                         double edgeBand = 0.0, double edgeMu = 0.0, double edgeKt = 0.0,
                         double edgeCohesion = 0.0, double edgeTauMax = 0.0,
                         bool edgeConsistentTan = false, double edgeSoftScale = 0.0,
                         bool edgeAlm = false, double edgeAugTol = 0.0,
                         double hThickness = 1.0);   // ADR-85 T3 -- 34th param, defaulted
    int getNumMortarContacts(void) const { return (int)theMortarContacts.size(); }
    const MortarContact &getMortarContact(int i) const { return theMortarContacts[i]; }

    // --- P2a: rigid analytical plane (point p0 + outward unit normal n) vs a
    //     slave node-set; one adapter per slave node, connectivity = {slave}. ---
    struct RigidPlane {
        // ADR-78 removal lane: set when the ANALYSIS removed every node of one of
        // this interaction's surfaces at runtime (`recorder Collapse` / `remove
        // node`). A retired interaction is skipped by handle() with a NAMED
        // notice -- never silently. It cannot mask a deck typo, because a tag
        // that does not exist is now rejected at declaration time.
        bool retired = false;
        int tag, slaveSurfTag;
        double p0[3], n[3];     // n stored normalized at add time
        double kn;
        double muc;             // ADR-41 D2: viscous normal-stabilization coefficient (0 => none)
        double softScale;       // B1 (P4): SOFT=1 scale SOFSCL (>0 ⇒ on; explicit-only, see Contact)
    };
    int addRigidPlane(int tag, int slaveSurfTag,
                      const double p0[3], const double n[3], double kn, double muc = 0.0,
                      double softScale = 0.0);
    int getNumRigidPlanes(void) const { return (int)theRigidPlanes.size(); }
    const RigidPlane &getRigidPlane(int i) const { return theRigidPlanes[i]; }

    // --- handler interface: how many adapters to inject this handle() ---
    int buildAdapterCount(void) const { return (int)theContacts.size(); }

    // --- P3: per-pair Coulomb friction STATE (the first path-dependent contact
    //     state). Lives on the engine (not the stateless adapter), keyed STABLY by
    //     (contactTag, slaveNodeTag, GLOBAL segment ordinal) so it survives the
    //     adapter rebuild every handle(). The adapter reads the committed plastic
    //     slip gpT + engagement origin gT0, runs the return map, and writes gpTtrial;
    //     commit()/revertToLastCommit() promote/drop the trial. ---
    struct FrictionState {
        double gpT[3];        // committed plastic slip from the engagement config
        double gpTtrial[3];   // trial plastic slip (written each getResidual)
        double gT0[3];        // ENGAGEMENT-config tangential origin (captured once)
        bool   engaged;       // has gT0 been captured at first activation
        // contact-review P2 (2026-07) — the C3.2 MAJOR-2 double-buffer, back-ported from
        // MortarNormalState/EdgeEdgeState to the NTS lane it was copied from: gT0/engaged
        // are mutated in getResidual (the capture), so a REJECTED implicit trial step must
        // not latch an origin captured at the rejected config. commit() promotes,
        // revertToLastCommit() restores. (Unreachable under explicit CDL, live under
        // implicit Newton — NTS friction is a first-class implicit path since P3.5.)
        double gT0committed[3];
        bool   engagedCommitted;
        FrictionState() : engaged(false), engagedCommitted(false) {
            for (int d = 0; d < 3; d++)
                gpT[d] = gpTtrial[d] = gT0[d] = gT0committed[d] = 0.0;
        }
    };
    // lazily create + return the slot for a pair (zeroed, engaged=false if new).
    FrictionState &getOrCreateFrictionState(int contactTag, int slaveTag, int segIndex);

    // --- ADR-41 C2.2: per-GLOBAL-slave-node normal multiplier λ_N (frictionless
    //     commit-cycle ALM). Keyed (contactTag, slaveNodeTag) — NOT per facet: λ is one
    //     value per global slave node (per-facet-local λ is variationally inconsistent at
    //     shared nodes and fails the patch test). The augmented nodal pressure is
    //     p_I = min(0, λ_I + epsN·ḡ_I), ḡ_I = g̃_I^global / a_I^global where the GLOBAL
    //     weighted gap g̃_I^global = Σ_facets ∫N_I g_N dΓ and area a_I^global = Σ_facets ∫N_I dΓ
    //     are accumulated across the facets a shared slave node touches. λ_N is COMMITTED-ONLY
    //     (mutated solely in commit() ⇒ revertToLastCommit is automatically safe — the
    //     EmbeddedRebar invariant). One Uzawa step per Domain::commit(): the across-step
    //     augmentation; the within-step held-load `analyzeAugmented` proc drives ‖ḡ‖→augTol. ---
    struct MortarNormalState {
        double lambdaN;   // committed normal multiplier (≤ 0); updated ONLY in commit()
        double gtGlobal;  // Σ_facets g̃_I^facet at the current trial (incremental — see below)
        double aGlobal;   // Σ_facets a_I^facet = ∫N_I dΓ (incremental)
        double epsN;      // the penalty the adapters use at this node (for the commit update)
        // ADR-41 C3.1/C3.3 friction path state (gpT/gT0/engaged/lambdaT + the committed
        // double-buffer) USED to live here, per GLOBAL slave node. ADR-157 moved it to the
        // per-(slave node, slave facet, master facet) MortarFrictionState below: every facet pair
        // that integrated a shared node overwrote the others' slip (last-writer-wins, LEDGER_quirks
        // "Mortar friction committed slip is last-writer-wins"), and on a curved interface it read
        // a slip/multiplier expressed in ANOTHER facet's tangent plane.
        // ADR-41 C4 — MESH-TYING (a permanent bond; the zero-gap limit of contact). When isTie the
        // node's active set is frozen ON and the FULL 3-vector weighted relative DISPLACEMENT
        // r_I = Σ_J D_IJ u_s,J − Σ_K M_IK u_m,K is driven to ZERO (normal AND tangential, no KKT, no
        // clamp, no friction). The tie multiplier lambdaTie is the λ_N analogue: COMMITTED-ONLY
        // (mutated solely in commit()), Uzawa'd NO-CLAMP from the ORDER-INDEPENDENT global
        // accumulator rtGlobal/aGlobal — λ_tie ← λ_tie + epsTie·(rtGlobal/aGlobal). r_I is a LINEAR
        // accumulation (no return map), so — unlike the friction slip (a return-map OUTPUT; per
        // facet PAIR since ADR-157) — the global accumulator is correct and
        // order-independent here (the C4 shared-node resolution). rtGlobal is transient (re-summed
        // each residual sweep via accumulateMortarTie; zeroed each handle() in mortarNormalGCEnd).
        double lambdaTie[3];    // committed tie multiplier (3-vec); mutated ONLY in commit(), NO clamp
        double rtGlobal[3];     // Σ_facets r_I^facet (global weighted rel. disp.; for Uzawa + ‖r‖ query)
        bool   isTie;           // true ⇒ tie slot (skip normal KKT/friction; assemble the full 3-vec bond)
        MortarNormalState() : lambdaN(0.0), gtGlobal(0.0), aGlobal(0.0), epsN(0.0), isTie(false) {
            for (int d = 0; d < 3; d++) lambdaTie[d] = rtGlobal[d] = 0.0;
        }
    };
    // lazily create + return the per-node slot (zeroed if new).
    MortarNormalState &getOrCreateMortarNormalState(int contactTag, int slaveNodeTag);

    // --- ADR-157: mortar FRICTION path state, one slot per (contactTag, slave node, slave-facet
    //     ordinal, master-facet ordinal) -- i.e. per (slave node, facet PAIR), the mortar analogue
    //     of the NTS FrictionState's (contactTag, slaveTag, segIndex) key. Each facet pair runs its
    //     OWN return map on its OWN local weighted slip gbarT = tangential(r_I^pair)/a_I^pair in its
    //     OWN tangent plane (n = the pair's master-facet normal), so it must own the state it reads
    //     back: the committed slip gpT, the engagement origin gT0/engaged and the C3.3 tangential
    //     multiplier lambdaT. Per GLOBAL node (the C3.1-C3.3 layout) the pairs sharing a node
    //     overwrote each other's trial (last-writer-wins; the committed state depended on the FE
    //     sweep order), and on a CURVED interface a pair read a slip/traction lying in a
    //     neighbouring facet's tangent plane (a spurious normal component of size |t|·sin(angle)).
    //     Both facet ordinals are rebuild-stable (the NTS segIndex precedent), so the slot survives
    //     the adapter rebuild each handle(). Committed-only fields (gpT, gT0committed,
    //     engagedCommitted, lambdaT) change ONLY in commit(); the trial ones are pure functions of
    //     committed state (idempotent re-evaluation, BLOCKER-2). The normal multiplier lambdaN stays
    //     per node (MortarNormalState): it is Uzawa'd from the LINEAR global gap accumulator. ---
    struct MortarFrictionState {
        double gpT[3];          // committed plastic tangential slip (promoted in commit())
        double gpTtrial[3];     // trial slip (written each getResidual; a pure fn of committed state)
        double gT0[3];          // engagement-config tangential origin (captured at first activation)
        bool   engaged;         // has gT0 been captured
        double lambdaT[3];      // C3.3 committed tangential multiplier (mutated ONLY in commit())
        double lambdaTtrial[3]; // trial (= −tFric, written each getResidual)
        double gT0committed[3]; // C3.2 MAJOR-2 double-buffer: commit() promotes, revert restores
        bool   engagedCommitted;
        MortarFrictionState() : engaged(false), engagedCommitted(false) {
            for (int d = 0; d < 3; d++)
                gpT[d] = gpTtrial[d] = gT0[d] = lambdaT[d] = lambdaTtrial[d] = gT0committed[d] = 0.0;
        }
    };
    // lazily create + return the slot for (contact, slave node, slave facet, master facet) (zeroed).
    MortarFrictionState &getOrCreateMortarFrictionState(int contactTag, int slaveNodeTag,
                                                        int slaveFacet, int masterFacet);
    int  getNumMortarFrictionStates(void) const { return (int)theMortarFrictionStates.size(); }
    // GC: the handler marks every live frictional (node, facet pair) each handle() between
    // mortarNormalGCBegin() and mortarNormalGCEnd(); End erases the unmarked slots.
    void mortarFrictionGCMark(int contactTag, int slaveNodeTag, int slaveFacet, int masterFacet);
    // a per-facet adapter reports its contribution g̃_I^facet / a_I^facet to a slave node,
    // keyed STABLY by the adapter's FE tag so a re-eval OVERWRITES (idempotent, never
    // double-counts). Maintains the node's gtGlobal/aGlobal as the running Σ over facets via a
    // delta update (write-then-read: call this BEFORE reading the node's global gap so the
    // calling facet's own current contribution is included). epsN is stored on the node slot.
    void accumulateMortarGap(int contactTag, int slaveNodeTag, int feTag,
                             double gtFacet, double aFacet, double epsN);
    // ‖ḡ‖_∞ restricted to PENETRATION (max over active nodes of max(0, −ḡ_I)) — the convergence
    // measure the held-load `analyzeAugmented` proc reads to stop augmenting. 0 if no contact.
    double getMaxMortarPenetration(void) const;
    // ADR-41 C4 — a tie facet reports its per-facet weighted relative displacement r_I^facet[3]
    // (+ a_I^facet) into the slave node's GLOBAL accumulator rtGlobal (delta-update keyed by feTag,
    // idempotent — same contract as accumulateMortarGap). Marks the slot isTie + records epsTie (the
    // max over facets, order-independent). The GLOBAL r is read ONLY for the commit-time Uzawa and
    // the ‖r‖ query (never back into the same sweep's force — the C2.2 deterministic-R(u) rule).
    void accumulateMortarTie(int contactTag, int slaveNodeTag, int feTag,
                             const double rFacet[3], double aFacet, double epsTie);
    // ‖r̄‖_∞ over all TIE slave nodes (max over nodes/components of |rtGlobal_I,d / aGlobal_I|) — the
    // tie convergence measure the held-load `analyzeAugmented` proc reads (the ‖ḡ‖ analogue). 0 if no tie.
    double getMaxMortarTieResidual(void) const;
    int  getNumMortarNormalStates(void) const { return (int)theMortarNormalStates.size(); }

    // dead-slot GC (mirror frictionGC*): the engine survives domainChanged + across analyze()
    // calls, so a re-meshed analysis would leak old λ_N node slots. The handler rebuilds the
    // live node-set each handle(): mortarNormalGCBegin() → mortarNormalGCMark(...) per live slave
    // node → mortarNormalGCEnd() erases unmarked slots, drops ALL transient facet contributions,
    // and zeros gtGlobal/aGlobal on survivors (the adapters re-fill them next getResidual; only
    // λ_N is path-dependent and must survive). FE tags are reassigned each handle(), so the
    // facet-contribution map MUST be cleared here — its keys are not stable across rebuilds.
    void mortarNormalGCBegin(void);
    void mortarNormalGCMark(int contactTag, int slaveNodeTag);
    void mortarNormalGCEnd(void);

    // --- ADR-57 E2: per-edge-pair PATH STATE for the perpendicular edge-edge narrow phase.
    //     Keyed (contactTag, slaveEdge, masterEdge) where each edge is its ORDERED node-tag pair
    //     (a composite key — never a lossy hash; design Lens-B). The single genuinely path-
    //     dependent datum E2 carries is the BODY-FIXED committed normal SIGN (signN): the edge
    //     cross-product normal n = ê_s×ê_m has no intrinsic anchor, so a position-derived (w·n)
    //     sign FLIPS through gN=0 and masks interpenetration (the §2 A-4 BLOCKER). signN is
    //     captured ONCE from the orientation reference at first engagement and applied verbatim
    //     thereafter, so gN stays monotone through contact (the E2 oracle T7). The friction slots
    //     (gpT/gT0/engaged) and the one-scalar ALM (lambdaN) mirror FrictionState/MortarNormalState
    //     and are reserved for E3/E6 — ZEROED and inert in the E2 penalty MVP. Committed-only,
    //     double-buffered for implicit revert (the C3.2 MAJOR-2 pattern). ---
    struct EdgeEdgeState {
        int    signN;            // committed body-fixed normal sign (+1/−1); 0 = not yet captured
        int    signNcommitted;   // double-buffer so a rejected implicit step reverts the capture
        // friction (E3 — mirrors FrictionState exactly; ZEROED + inert in the E2 penalty MVP)
        double gpT[3], gpTtrial[3], gT0[3];   bool engaged;
        double gT0committed[3];               bool engagedCommitted;
        // optional one-scalar ALM (E6 — point-like, ⇒ no shared-node accumulator; inert when -edgeAlm off)
        double lambdaN;          // committed normal multiplier (≤0); updated ONLY in commit()
        double gN_committed;     // committed gap for the E6 Uzawa update + query (written each getResidual
                                 // when ALM is on; 0 when off ⇒ the commit Uzawa is a no-op ⇒ λ_N≡0)
        double epsN;             // the penalty the adapter used at this pair (for the commit Uzawa; 0 off)
        EdgeEdgeState() : signN(0), signNcommitted(0), engaged(false), engagedCommitted(false),
                          lambdaN(0.0), gN_committed(0.0), epsN(0.0) {
            for (int d = 0; d < 3; d++) gpT[d] = gpTtrial[d] = gT0[d] = gT0committed[d] = 0.0;
        }
    };
    // lazily create + return the slot for an edge pair (zeroed if new). The two slave-edge node
    // tags + two master-edge node tags are ORDERED into a canonical key inside, so a facet edge
    // shared by two facets maps to ONE state slot (de-dup) regardless of node order.
    EdgeEdgeState &getOrCreateEdgeEdgeState(int contactTag, int sNodeA, int sNodeB,
                                            int mNodeA, int mNodeB);
    int getNumEdgeEdgeStates(void) const { return (int)theEdgeEdgeStates.size(); }
    // ADR-57 E6 — ‖gN‖_∞ over KKT-active edge-edge ALM pairs (max of −gN_committed where the
    // augmented pressure λ_N + εN·gN_committed < 0; 0 if no ALM pair). The convergence measure the
    // held-load `analyze_augmented` proc reads (via `ladrunoEdgePenetration`) to stop augmenting —
    // the point-like analogue of getMaxMortarPenetration (one scalar gN per pair, no g̃/a). A pair
    // with -edgeAlm OFF never writes epsN (stays 0) ⇒ skipped here ⇒ the query is 0 (inert).
    double getMaxEdgePenetration(void) const;
    // dead-slot GC (mirror frictionGC* / mortarNormalGC*): the engine survives domainChanged + across
    // analyze() calls, so a re-meshed/re-paired analysis would leak old edge slots. The handler
    // rebuilds the live edge-set each handle(): edgeGCBegin() → edgeGCMark(...) per injected edge pair
    // → edgeGCEnd() erases any slot not marked. Only signN is path-dependent and must survive.
    void edgeGCBegin(void);
    void edgeGCMark(int contactTag, int sNodeA, int sNodeB, int mNodeA, int mNodeB);
    void edgeGCEnd(void);

    // --- B3 (P2b-2c) NTS contact-force readout. Each SEGMENT adapter reports its computed
    //     normal penalty traction tn = kn·<−gap>₊ into a per-(contactTag, slaveTag, segIndex)
    //     slot each getResidual (OVERWRITE ⇒ after convergence the slot holds the committed
    //     force). getNtsForce sums over a slave node's pairs ⇒ the `ladrunoContactForce` query
    //     (nodal contact-pressure readout for e.g. the Hertz benchmark). Cleared in
    //     frictionGCBegin() (handle()-scoped, like the friction live-set). No numerical effect
    //     on the assembled residual/tangent — a pure side-channel snapshot. ---
    void   setNtsForce(int contactTag, int slaveTag, int segIndex, double tn);
    double getNtsForce(int slaveTag) const;   // Σ over (contactTag, slaveTag, *segIndex)

    // --- ADR-85 T1b: the 2D concave-VERTEX pair's committed side sign, keyed
    //     (contactTag, slaveNodeTag, vertexNodeTag). Committed ONCE at first
    //     capture from the wedge bisector classifier (LadrunoContact2DKernel
    //     handler-flow step 3 -- a per-step re-derived sign flips exactly while
    //     interpenetrating, the ADR-57 committed-sign lesson) and passed
    //     verbatim to vertexEval2D thereafter. PER-PAIRING-EPOCH state: sigma is
    //     "fixed at pairing, re-evaluated only on re-pairing" (ADR-85 How/2), so
    //     the handler clears the store at every handle() (clearVtx2DSide) -- a
    //     re-paired vertex re-captures fresh. Deliberately NOT double-buffered
    //     for implicit revert (unlike the C3.2 MAJOR-2 slots): with concave-only
    //     instantiation every successful capture is -1 (sideSign = -corner
    //     inside the wedge), so a capture latched at a later-REJECTED trial
    //     config commits the same value a clean capture would. ---
    double getVtx2DSide(int contactTag, int slaveTag, int vtxNodeTag) const; // 0 = uncaptured
    void   setVtx2DSide(int contactTag, int slaveTag, int vtxNodeTag, double side);
    void   clearVtx2DSide(void);

    // --- #1227 (3D faceted NTS ordered ownership): the OWNER facet of each slave node, keyed
    //     (contactTag, slaveNodeTag) -> GLOBAL segment ordinal (-1 = none). Every adapter of a
    //     slave resolves the same single owner (LadrunoContactProjection::resolveOwner3D: the
    //     nearest closest point, in-bounds or an end-cap within reach); the COMMITTED owner only
    //     breaks an exact distance tie (hysteresis, so a tie can never alternate). The trial is
    //     written at every resolution; commit() promotes it, revertToLastCommit() drops it back
    //     to the committed value, revertToStart() clears both -- the friction gT0committed
    //     double-buffer. Path state under ADR-78 P2 D3: NOT shipped by sendSelf, so a restarted
    //     run can differ from an uninterrupted one only at an exact cap tie (it re-engages fresh
    //     and ties then go to the lowest segment ordinal). ---
    int  getNtsOwnerCommitted(int contactTag, int slaveTag) const;   // -1 = none
    int  getNtsOwnerTrial(int contactTag, int slaveTag) const;       // -1 = none
    void setNtsOwnerTrial(int contactTag, int slaveTag, int segIndex);

    // --- B1 (P4) ASSEMBLED nodal mass cache. The SOFT=1 penalty needs the gap-mode effective mass,
    //     which uses the mass the EXPLICIT integrator actually inverts: the assembled global diagonal
    //     M = Σ_elements diag(M_e) + the nodal `mass`. Node::getMass() carries ONLY the nodal `mass`
    //     (element-density mass never reaches the node), so the handler pre-computes the assembled
    //     translational mass [mx,my,mz] per contact node (one element pass per handle(), only when a
    //     SOFT contact exists) and stores it here; the stateless adapter reads it in softKn(). Cleared
    //     + rebuilt each handle() (masses are constant between domain changes, like kn). ---
    void   clearNodalMass(void);
    void   setNodalMass(int nodeTag, const double m[3]);
    bool   getNodalMass(int nodeTag, double m[3]) const;   // false ⇒ not cached (adapter falls back)
    // Ladruno (soft under any explicit integrator): the size of the last committed step (> 0), the
    // SOFT step size for an integrator that forms the residual at the committed time (the stock
    // CentralDifference, where Domain::getDT() is 0 during the step); 0 before the first commit.
    double getLastStepSize(void) const { return lastStepSize; }

    // dead-slot GC (design-gate MAJOR: the engine survives domainChanged AND across
    // analyze() calls, so a re-meshed/re-paired analysis would leak old friction
    // slots — the ADR-30 theEQs leak class). The handler rebuilds the live key-set
    // each handle(): frictionGCBegin() → frictionGCMark(...) per live pair →
    // frictionGCEnd() erases any slot not marked.
    void frictionGCBegin(void);
    void frictionGCMark(int contactTag, int slaveTag, int segIndex);
    void frictionGCEnd(void);
    int  getNumFrictionStates(void) const { return (int)theFrictionStates.size(); }

    // --- ADR-60: finite-sliding NTS re-emit. Per opted-in contact the handler registers, each
    //     handle(), the committed slave-node positions (anchors) + the search band; needsResort()
    //     is polled from Domain::commit() and returns true when a slave has drifted past
    //     resortFrac*band (with hysteresis + a min-commit floor), so the next analysis step
    //     re-handles and re-emits the candidate set. Registered ONLY when -reemit is on ⇒ OFF ⇒
    //     theReemit is empty ⇒ needsResort() is O(1)-false ⇒ byte-identical (gate Lens-B). The
    //     Domain::commit() call site additionally gates on !contactAugmenting (gate GA-1). P0 wires
    //     the trigger + plumbing (the broad-phase feed is still reference coords); P1 switches the
    //     feed to the deformed config to make the re-emit effective. ---
    void clearReemit(void);                              // handle() begin: drop the previous epoch
    void setReemitContact(int contactTag, double band, double resortFrac, int resortEvery);
    void addReemitAnchor(int contactTag, int slaveTag, const double anchor[3]);
    bool needsResort(Domain *theDomain);                 // polled from Domain::commit()
    int  getNumReemitContacts(void) const { return (int)theReemit.size(); }
    // R1 (BLOCKER-MEMBERSHIP): per opted-in contact the handler fingerprints the master mTags
    // ORDERING each handle (LadrunoContactReemit::membershipFingerprint). reemitMembershipChanged
    // compares against the stored value AND records the new one; it returns true exactly when the
    // ordering changed since the last handle for this contact — i.e. the segment-ordinal friction
    // key would now ALIAS onto a different physical segment (element removal / re-mesh). The handler
    // then drops the contact's friction slots + refuses to arm re-emit that step (named error). The
    // FIRST call for a contact stores + returns false (no prior history to alias). The fingerprint
    // store PERSISTS across handles (NOT cleared by clearReemit) — it is the cross-handle memory.
    bool reemitMembershipChanged(int contactTag, unsigned long long fingerprint);
    // R1 — erase every friction slot of one contact (its master membership changed, so the
    // segment-keyed slots can no longer be trusted; friction re-engages fresh on the new segments,
    // which is traction-continuous by D4 — gT0 self-captures ⇒ zero stick force at re-engagement).
    void dropFrictionForContact(int contactTag);

    // --- ADR-63 #4a: averaged nodal-normal smoothing field, per CONTACT tag. The handler
    //     builds it once per handle (gated on -smoothNormal) from the DEFORMED config; setNormalField
    //     (re)computes the coherent winding σ via flood-fill (TOPOLOGICAL ⇒ cached + only recomputed
    //     when the R1 membership fingerprint changes) then the area-weighted nodal normals with a
    //     GLOBAL outward sign, and returns the orientation Status (OK ⇒ field stored; NON_MANIFOLD/
    //     DISCONNECTED/NON_ORIENTABLE ⇒ REFUSED, no field — the adapter keeps the faceted -outward
    //     path, BLOCKER-WINDING/FALLBACK). getSegNodalNorm hands an adapter its segment's nps normals
    //     (0 ⇒ refused / out of range). Built ONLY under -smoothNormal ⇒ OFF ⇒ no field ⇒ byte-
    //     identical (BLOCKER-IDENTITY). The field is FROZEN within a step (D4): rebuilt each handle,
    //     constant through the Newton loop. ---
    void clearNormalFields(void);                          // handle() begin: drop the per-handle field
    // ADR-63 auto-sign robustness: slaveCoords (nSlaves × 3, REFERENCE) drive a per-slave distance-
    // weighted majority vote for the frozen global sign on the AUTO path (useOutward=false); with
    // useOutward=true (an explicit -outward) the sign comes from the aggregate seed vote as before.
    // slaveCoords==0 / no vote ⇒ fall back to the aggregate voteSign(globalSeed). refSegCoords (nSeg×
    // nps×3, REFERENCE master coords) is the config-independent basis for BOTH the vote and the
    // aggregate fallback (D4 / review F1 — never the DEFORMED segCoords, which mis-signs on restart /
    // mid-run recapture); 0 ⇒ use segCoords (byte-compatible for a step-0 first capture). segCoords
    // (DEFORMED) still drives the per-handle nodal-normal FIELD. Defaults keep any other caller unchanged.
    // contact-review P5 (2026-07) — the field is keyed by CONTACT tag, not master surface tag: a
    // frozen sign is a per-CONTACT datum (parity with the faceted per-contact orientDir). Keyed per
    // master surface, a SECOND contact sharing the master (a two-sided baffle) inherited the FIRST
    // contact's frozen sign — even its own explicit -outward was ignored (signCaptured skipped the
    // whole vote). Per-contact keying duplicates the topological σ/sharedEdge cache for shared
    // masters (cheap, fingerprint-cached) and gives each contact its own vote + sign.
    int  setNormalField(int contactTag, int nps, const int *mTags, int nSeg,
                        const double *segCoords, const double globalSeed[3],
                        const double *slaveCoords = 0, int nSlaves = 0, bool useOutward = false,
                        const double *refSegCoords = 0);
    const double *getSegNodalNorm(int contactTag, int segIndex) const;
    // ADR-63 P2.1 — this segment's nps shared-edge flags (1 = the local edge from node k to
    // (k+1)%nps is an interior/shared edge; 0 = a free/boundary edge). TOPOLOGICAL, cached with σ.
    // The adapter threads it into evalSegmentSmooth's facet-ownership guard. 0 ⇒ refused/out of range.
    const int *getSegSharedEdge(int contactTag, int segIndex) const;
    // the frozen global-sign confidence (|cos∠(vote,seed)|, [0,1]) for an OK field, else -1 (no field).
    // The handler warns once when this is below a small floor (fragile auto sign — review F2/F3/F5).
    double getNormalFieldSignConf(int contactTag) const;

    // --- contact-review P5: one-time diagnostic latches, keyed (contactTag, topic). The old
    //     function-local `static bool warned` latches were PROCESS-lifetime: after the first
    //     warning anywhere they stayed silent for every later model in the same interpreter
    //     (wipe/new model), and a SECOND contact with the same defect was silenced by the first.
    //     Living on the engine they reset naturally on wipe (Domain::clearAll deletes the engine)
    //     and latch per contact. Returns true exactly ONCE per (contactTag, topic). ---
    enum WarnTopic {
        WARN_REEMIT_PARTITION = 0,  // -reemit under a partitioned host (serial-only downgrade)
        WARN_SMOOTH_REFUSE,         // -smoothNormal master refused (non-manifold/…): faceted fallback
        WARN_SMOOTH_SIGN,           // -smoothNormal auto sign ill-conditioned (near coin-flip)
        WARN_SMOOTH_DOWNGRADE,      // -smoothNormal + -geomtan: consistent tangent not yet available
        WARN_CSL,                   // -consistanttan needs a non-symmetric solver
        WARN_EPST,                  // friction without -epsT: defaulted to the normal penalty
        WARN_EDGEKT,                // edge friction without -edgeKt: defaulted to the edge penalty
        WARN_SOFT_NOMASS,           // SOFT=1 could not size (no dt / no assembled mass)
        WARN_EDGESOFT_NOMASS,       // edge SOFT could not size
        WARN_SOFT2_NOMASS,          // SOFT=2 could not size
        WARN_VISC_STATIC,           // -visc under a StaticIntegrator: dashpot disabled
        WARN_MORTAR_ORIENT,         // mortar AUTO orientation degenerate (coincident facets)
        WARN_EDGE_SIGN_DEFER,       // edge-edge sign capture deferred (orientDir ⟂ n)
        WARN_VTX2D_DEFER,           // ADR-85 T1b: 2D vertex-pair side-sign capture deferred
                                    // (fold-back spike / wedge-boundary conditioning gate)
        WARN_2D_GEOMTAN_NOOP,       // ADR-85 T1b: -geomtan accepted as a documented no-op
                                    // on the 2D lane (curvature term = named deferral)
        WARN_VTX2D_SIDE_FLIP,       // ADR-85 T1b: committed vertex side sign disagrees with
                                    // the live wedge classification (corner changed type)
        WARN_2D_PERP_NO_NTS,        // ADR-85 T3: a 2D mortar pair refused ALIGN (near-
                                    // perpendicular) with no co-declared NTS contact on the
                                    // same surfaces to cover it -- the ownership protocol's
                                    // loud half (How/3 decision 2b.4)
        WARN_2D_NGP_NOOP,           // ADR-85 T3: -ngp accepted-and-ignored on 2D mortar
                                    // (2-pt Gauss is exact for straight-segment overlaps)
        WARN_TIE_EXCLUDED,          // Ladruno (r6 backport): 3D mortar -tie pairs dropped by the default
                                    // proximity guard (the far side of a closed surface)
        WARN_NTS3D_OWNER_REFUSED    // #1227/#1229: the 3D NTS owner facet of a slave could not
                                    // evaluate its normal (degenerate facet / blend) -- the slave
                                    // carries no force this evaluation; never silent
    };
    bool warnOnce(int contactTag, int topic);

    // --- ADR-78 P2 (D3): DEFINITIONS-ONLY serialization over a Channel. The engine's
    //     surfaces + Contact/MortarContact/RigidPlane definitions are packed into ONE
    //     flat Vector (ints/bools as exact small doubles) and ride Domain::sendSelf /
    //     recvSelf -- the packed size travels in Domain's domainData ID so the receiver
    //     can size the recv. Path state (friction slips, ALM multipliers, edge signs,
    //     re-emit anchors) is deliberately NOT shipped: it is rank-local by INV-3, and a
    //     shipped analysis re-engages fresh. No MPI here (INV-4) -- Channel is the same
    //     transport abstraction every DomainComponent serializes through.
    //
    //     unpackDefinitions REFUSES a non-empty engine (definitions are declared once;
    //     merging streams would alias tags) and rebuilds through the public add* choke
    //     points so the command-path validation runs on the received data too; the
    //     `retired` flags (a runtime datum the add* surface has no parameter for) are
    //     patched after each add. recvSelf on an ALREADY-populated engine (a datastore
    //     restore onto a live model) consumes the stream to stay in sync and VERIFIES it
    //     matches the live definitions, warning loudly on any mismatch (the P1 rule:
    //     never silently divergent). ---
    int defsPackedSize(void) const;             // slots packDefinitions will fill (0 = nothing to ship)
    int packDefinitions(Vector &v) const;       // v must be sized defsPackedSize(); <0 on size mismatch
    int unpackDefinitions(const Vector &v);     // into an EMPTY engine only; <0 on refusal/bad stream
    int sendSelf(int commitTag, Channel &theChannel, int dbTag);
    int recvSelf(int commitTag, Channel &theChannel, int dbTag, int packedSize);

    // --- lifecycle (driven by Domain::commit / revertToLastCommit / revertToStart) ---
    // P3: gpT = gpTtrial for every slot (+ counter). ADR-155: `augmenting` is the Domain's
    // held-load bracket flag (ladrunoBeginAugment); it only matters for an AUG_REQUEST contact.
    // Ladruno (soft under any explicit integrator): stepSize = Domain::getDT() of the step being
    // committed, recorded when > 0 (getLastStepSize).
    int commit(bool augmenting = false, double stepSize = 0.0);
    int revertToLastCommit(void);  // P3: gpTtrial = gpT for every slot (+ counter)
    // contact-review P2 (2026-07) — drop ALL path-dependent state (friction slip +
    // engagement origins, mortar λ_N/λ_T/λ_tie, edge-edge signs/friction, NTS force
    // snapshots, re-emit anchors/fingerprints/trigger, nodal-mass cache) so
    // Domain::revertToStart (ops.reset) returns contact to the pristine t=0 state the
    // way nodes/elements rewind; slots lazily recreate zeroed at the next handle().
    // The NormalField store (σ/sharedEdge topological caches + the FROZEN global sign)
    // is deliberately KEPT: the sign is a topological + REFERENCE-geometry datum
    // (voted on reference coords — ADR-63 F1/D2), so it is config-independent and
    // re-deriving it would produce the identical value (Q-RESTART semantics).
    int revertToStart(void);
    int getNumCommits(void) const { return numCommits; }
    int getNumReverts(void) const { return numReverts; }

  private:
    std::vector<LadrunoContactSurface *> theSurfaces;   // owned
    std::vector<Contact> theContacts;
    std::vector<MortarContact> theMortarContacts;       // ADR-41 C2 (separate from NTS)
    std::vector<RigidPlane> theRigidPlanes;             // P2a
    // contact-review P3: the contact tag is the LEADING KEY of every path-state store
    // (FrictionState / MortarNormalState / EdgeEdgeState / re-emit fingerprints / NTS
    // force snapshots) — a duplicate tag WITHIN a lane aliases state slots across
    // physical contacts (last-writer-wins friction, re-emit fingerprint ping-pong).
    // The per-lane maps do not collide ACROSS lanes; cross-lane uniqueness is enforced
    // anyway as a namespace rule (queries/diagnostics key by contact tag). Checked at
    // the add* choke points (covers Py + Tcl).
    bool contactTagInUse(int tag) const;
    int numCommits;
    int numReverts;

    // P3 friction state store, keyed by (contactTag, slaveTag, segIndex).
    struct PairKey {
        int c, s, g;
        bool operator<(const PairKey &o) const {
            if (c != o.c) return c < o.c;
            if (s != o.s) return s < o.s;
            return g < o.g;
        }
    };
    std::map<PairKey, FrictionState> theFrictionStates;
    std::set<PairKey> liveKeys;                         // GC scratch (per handle())
    std::map<PairKey, double> theNtsForce;              // B3: per-pair normal force snapshot
    std::map<PairKey, double> theVtx2DSide;             // ADR-85 T1b: committed vertex side
                                                        // signs (c, slaveTag, g = vertexTag)
    std::map<std::pair<int,int>, int> theNtsOwnerTrial;      // #1227: (c, slaveTag) -> owner seg
    std::map<std::pair<int,int>, int> theNtsOwnerCommitted;  // #1227: promoted in commit()
    struct NodeMass { double m[3]; };                   // B1: assembled translational nodal mass
    std::map<int, NodeMass> theNodalMass;               // B1: per-node assembled mass (SOFT=1)
    double lastStepSize = 0.0;                          // Ladruno: last committed step (soft dt)

    // ADR-60 re-emit state (one entry per opted-in contact). Rebuilt each handle(); the Trigger's
    // arming/cadence persists within an epoch (between handles) so it ticks per Domain::commit().
    struct ReemitAnchor { int slaveTag; double x[3]; };
    struct ReemitContact {
        int contactTag;
        double band;
        std::vector<ReemitAnchor> anchors;
    };
    std::vector<ReemitContact> theReemit;
    // R1 — last-handle master-membership fingerprint per opted-in contactTag. PERSISTS across
    // handles (the engine survives domainChanged), unlike theReemit which is rebuilt each handle.
    std::map<int, unsigned long long> theReemitFp;
    // R4 — the migration/forced-cadence Trigger, one per opted-in contactTag, PERSISTS across
    // handles (only its config is refreshed each handle via setReemitContact). Was a per-handle
    // field of ReemitContact ⇒ its hysteresis/floor reset every handle (vestigial); persisting it
    // makes the floor + the R7 forced cadence actually accumulate across re-handles.
    std::map<int, LadrunoContactReemit::Trigger> theReemitTrig;

    // ADR-63 #4a — the smooth nodal-normal field per MASTER surface tag. σ (the coherent winding)
    // is TOPOLOGICAL: cached + recomputed only when the membership fingerprint `fp` changes (a
    // re-mesh / element removal). segNodalNorm is the per-handle scattered field (nSeg*nps*3, from
    // current coords), rebuilt each handle (frozen within the step). status<OK ⇒ the surface is
    // REFUSED (non-manifold/disconnected/non-orientable) ⇒ no field ⇒ faceted fallback.
    struct NormalField {
        int status;                          // LadrunoContactNormalField::Status (OK=0); >0 ⇒ refused
        int nps, nSeg;
        unsigned long long fp;               // fingerprint the cached σ was computed for
        std::vector<int> sigma;              // cached coherent winding signs (topological)
        std::vector<int> sharedEdge;         // nSeg*nps shared-edge flags (topological, P2.1); cached with σ
        std::vector<double> segNodalNorm;    // nSeg*nps*3 nodal normals (per handle); empty ⇒ none
        // ADR-63 review F1/D2 — the GLOBAL outward sign is captured ONCE (first OK build) and FROZEN
        // (never re-decided from a deformed config, which could flip the field mid-run). signConf =
        // |cos∠(vote,seed)| at capture (≈0 ⇒ a near coin-flip auto sign — the handler warns).
        bool   signCaptured;
        double globalSign;                   // +1/−1, frozen at first capture
        double signConf;                     // [0,1] confidence of the frozen sign
    };
    // contact-review P5: keyed by CONTACT tag (was master surface tag) — the frozen sign and the
    // -outward vote are per-CONTACT data; two contacts sharing a master (two-sided baffle) must
    // each own their sign. The topological σ cache duplicates per contact on a shared master.
    std::map<int, NormalField> theNormalFields;

    // contact-review P5: one-time warning latches (contactTag, WarnTopic). Engine-lifetime ⇒
    // reset on wipe (Domain::clearAll deletes the engine); kept across revertToStart (a reset
    // re-run repeats the same configuration — re-warning it adds noise, not information).
    std::set<std::pair<int, int> > theWarnOnce;

    // C2.2 normal-ALM state, keyed by (contactTag, slaveNodeTag) — a 2-field key.
    struct NodeKey {
        int c, n;
        bool operator<(const NodeKey &o) const {
            if (c != o.c) return c < o.c;
            return n < o.n;
        }
    };
    std::map<NodeKey, MortarNormalState> theMortarNormalStates;
    std::set<NodeKey> liveNodeKeys;                     // mortar GC scratch (per handle())
    // ADR-157 mortar friction state, keyed (contactTag, slaveNodeTag, slave facet, master facet) --
    // a 4-int COMPOSITE key (never a lossy hash; the EdgeKey rule). Facet ordinals are rebuild-stable.
    struct MortarPairKey {
        int c, n, sf, mf;
        bool operator<(const MortarPairKey &o) const {
            if (c != o.c) return c < o.c;
            if (n != o.n) return n < o.n;
            if (sf != o.sf) return sf < o.sf;
            return mf < o.mf;
        }
    };
    std::map<MortarPairKey, MortarFrictionState> theMortarFrictionStates;
    std::set<MortarPairKey> liveMortarPairKeys;         // ADR-157 GC scratch (per handle())

    // ADR-57 E2 edge-edge state, keyed (contactTag, ordered slave edge nodes, ordered master edge
    // nodes) — a 5-int COMPOSITE key (never a lossy hash; design Lens-B). Ordering the node-tag
    // pairs in getOrCreateEdgeEdgeState makes a shared facet edge map to one slot (de-dup).
    struct EdgeKey {
        int c, sa, sb, ma, mb;
        bool operator<(const EdgeKey &o) const {
            if (c != o.c) return c < o.c;
            if (sa != o.sa) return sa < o.sa;
            if (sb != o.sb) return sb < o.sb;
            if (ma != o.ma) return ma < o.ma;
            return mb < o.mb;
        }
    };
    std::map<EdgeKey, EdgeEdgeState> theEdgeEdgeStates;
    std::set<EdgeKey> liveEdgeKeys;                     // edge-edge GC scratch (per handle())
    // transient per-facet contribution g̃_I^facet / a_I^facet keyed (contactTag, nodeTag, feTag);
    // delta-updated each getResidual, summed into the node slot's gtGlobal/aGlobal. Cleared every
    // handle() (feTag is not rebuild-stable). PairKey {c,s=nodeTag,g=feTag} reuses the 3-int key.
    // gt = normal weighted gap (C2.2); r[3] = the C4 tie weighted relative displacement (mutually
    // exclusive per node — a slot is a contact node OR a tie node). a = ∫N_I dΓ (shared).
    struct FacetContrib { double gt, a, r[3];
        FacetContrib() : gt(0.0), a(0.0) { r[0] = r[1] = r[2] = 0.0; } };
    std::map<PairKey, FacetContrib> theMortarFacetContribs;
};

#endif
