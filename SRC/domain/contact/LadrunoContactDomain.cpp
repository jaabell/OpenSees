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

// ADR-39 P1b — LadrunoContactDomain implementation. See header for design.

#include "LadrunoContactDomain.h"
#include "LadrunoContactSurface.h"
#include <OPS_Globals.h>   // opserr, endln
#include <cmath>           // sqrt
#include <algorithm>       // std::min, std::max (C2.2 Uzawa clamp)
#include <Domain.h>        // ADR-60: needsResort() looks up committed slave coords by tag
#include <Node.h>          // ADR-60
#include <Vector.h>        // ADR-60
#include <Channel.h>       // ADR-78 P2: definitions serialization (sendSelf/recvSelf)
#include <Subdomain.h>     // ADR-60 R6: serial-only refusal — detect a worker Subdomain host
#include "LadrunoContactProjection.h"   // ADR-63 auto-sign: voteSignRobust (per-slave majority vote)

LadrunoContactDomain::LadrunoContactDomain()
  : numCommits(0), numReverts(0)
{
}

LadrunoContactDomain::~LadrunoContactDomain()
{
    for (size_t i = 0; i < theSurfaces.size(); i++)
        delete theSurfaces[i];
    theSurfaces.clear();
    theContacts.clear();
}

int
LadrunoContactDomain::addSurface(LadrunoContactSurface *surf)
{
    if (surf == 0)
        return -1;
    // reject a duplicate tag
    if (getSurface(surf->getTag()) != 0) {
        opserr << "WARNING LadrunoContactDomain::addSurface() - surface tag "
               << surf->getTag() << " already exists\n";
        return -1;
    }
    // contact-review P3: a faceted surface's flat connectivity must be a whole number of
    // segments — the handler computes nSeg = size/nps, so a mis-counted tag list silently
    // DROPPED the trailing partial segment (a missing contact facet = localized silent
    // pass-through with no diagnostic anywhere).
    //
    // ADR-85 T0: nps == 2 (a 2D LINE segment) joins the accepted set. The
    // arity <-> node-dimension pairing (2 <=> 2D nodes, 3/4 <=> 3D nodes) is
    // enforced in the parser, which is the only place with a Domain handle to
    // read getCrds() from; this choke point keeps the whole-number-of-segments
    // invariant the handler's nSeg = size/nps relies on. A 3D surface (nps 3 or
    // 4) takes exactly the shipped path.
    if (surf->getKind() != LadrunoContactSurface::SLAVE_NODES) {
        int nps = surf->getNodesPerSeg();
        int n   = surf->getNodeTags().Size();
        if (nps < 2 || nps > 4 || (n % nps) != 0) {
            opserr << "WARNING LadrunoContactDomain::addSurface() - surface tag "
                   << surf->getTag() << ": " << n << " connectivity entries is not a whole "
                      "number of " << nps << "-node segments (nps must be 2 for a 2D line "
                      "segment, or 3 or 4 for a 3D facet)\n";
            return -1;
        }
    }
    theSurfaces.push_back(surf);
    return 0;
}

LadrunoContactSurface *
LadrunoContactDomain::getSurface(int tag) const
{
    for (size_t i = 0; i < theSurfaces.size(); i++)
        if (theSurfaces[i]->getTag() == tag)
            return theSurfaces[i];
    return 0;
}

// contact-review P5 — one-time diagnostic latch: true exactly once per (contactTag, topic).
// Engine-lifetime (reset on wipe via Domain::clearAll deleting the engine), per-contact keyed;
// replaces the process-lifetime function-local `static bool warned` latches.
bool
LadrunoContactDomain::warnOnce(int contactTag, int topic)
{
    return theWarnOnce.insert(std::make_pair(contactTag, topic)).second;
}

bool
LadrunoContactDomain::contactTagInUse(int tag) const
{
    for (size_t i = 0; i < theContacts.size(); i++)
        if (theContacts[i].tag == tag) return true;
    for (size_t i = 0; i < theMortarContacts.size(); i++)
        if (theMortarContacts[i].tag == tag) return true;
    for (size_t i = 0; i < theRigidPlanes.size(); i++)
        if (theRigidPlanes[i].tag == tag) return true;
    return false;
}

int
LadrunoContactDomain::addContact(int tag, int masterSurfTag, int slaveSurfTag,
                                 double kn, double kt, double mu, const double *outward,
                                 bool knAuto, double cellFrac, bool consistentTan, double muc,
                                 bool consistentNormal, double softScale,
                                 bool enableReemit, double resortFrac, int resortEvery,
                                 bool smoothNormal, bool outwardWinding)
{
    if (getSurface(masterSurfTag) == 0 || getSurface(slaveSurfTag) == 0) {
        opserr << "WARNING LadrunoContactDomain::addContact() - master/slave surface "
                  "not defined (master " << masterSurfTag << ", slave " << slaveSurfTag << ")\n";
        return -1;
    }
    if (contactTagInUse(tag)) {
        // contact-review P3: the tag keys ALL path state (friction slots, re-emit
        // fingerprints, force snapshots) — a duplicate silently aliases physical pairs.
        opserr << "WARNING LadrunoContactDomain::addContact() - contact tag " << tag
               << " already exists (tags key the friction/re-emit state stores)\n";
        return -1;
    }
    if (kt < 0.0) {
        // contact-review P3: a negative stick penalty = negative stick stiffness /
        // sign-flipped elastic predictor, silently wrong. Mirror the kn guard.
        opserr << "WARNING LadrunoContactDomain::addContact() - friction stick penalty kt "
                  "must be >= 0 (got " << kt << ")\n";
        return -1;
    }
    if (kn < 0.0) {
        // kn < 0 = attractive contact + negative-definite tangent (unstable). Reject
        // at this choke point (covers Py + Tcl), mirroring addRigidPlane's guard.
        // kn == 0 is allowed (the P1b zero-force topology path); the segment handler
        // warns + skips an inert kn<=0 SEGMENT contact. (Gate H1.)
        opserr << "WARNING LadrunoContactDomain::addContact() - penalty kn must be >= 0 (got "
               << kn << ")\n";
        return -1;
    }
    Contact c;
    c.tag = tag; c.masterSurfTag = masterSurfTag; c.slaveSurfTag = slaveSurfTag;
    c.kn = kn; c.kt = kt; c.mu = mu;
    c.knAuto = knAuto;
    c.hasOutward = (outward != 0);
    for (int d = 0; d < 3; d++) c.outward[d] = (outward != 0) ? outward[d] : 0.0;
    c.cellFrac = (cellFrac > 0.0) ? cellFrac : 1.0;   // P2.5 broad-phase cell scale
    c.consistentTan = consistentTan;                  // P3.5 friction tangent symmetry
    c.muc = (muc > 0.0) ? muc : 0.0;                  // D2 viscous stabilization (≤0 ⇒ off)
    c.consistentNormal = consistentNormal;            // B3 ∂n/∂u geometric normal tangent
    c.softScale = (softScale > 0.0) ? softScale : 0.0; // B1 SOFT=1 scale (≤0 ⇒ off, byte-identical)
    c.enableReemit = enableReemit;                     // ADR-60 finite-sliding re-emit (off ⇒ identical)
    c.resortFrac   = (resortFrac > 0.0) ? resortFrac : 0.5;
    c.resortEvery  = (resortEvery > 0) ? resortEvery : 0;
    c.smoothNormal = smoothNormal;                     // ADR-63 #4a nodal-normal smoothing (off ⇒ identical)
    c.outwardWinding = outwardWinding;                 // ADR-85 F1 `-outward winding` (off ⇒ identical)
    theContacts.push_back(c);
    return 0;
}

// --- ADR-60: finite-sliding NTS re-emit (anchors + migration trigger). The handler registers
//     committed slave positions each handle() for opted-in contacts; Domain::commit() polls
//     needsResort() and forces a domainChange() when a slave has migrated past the band. ---
void
LadrunoContactDomain::clearReemit(void)
{
    theReemit.clear();   // handle() begin: drop the previous epoch's anchors + triggers
}

void
LadrunoContactDomain::setReemitContact(int contactTag, double band, double resortFrac, int resortEvery)
{
    ReemitContact rc;
    rc.contactTag = contactTag;
    rc.band = band;
    theReemit.push_back(rc);
    // R4/R7: ensure a PERSISTENT Trigger for this contact (one per contactTag, survives the
    // per-handle theReemit rebuild). The migration floor is fixed at the D1 default (10);
    // -resortEvery is now the FORCED cycle cadence (forceEvery = LS-DYNA BSORT), NOT the floor
    // it was previously conflated with. A first handle constructs it; later handles only refresh
    // its config (setConfig) so the accumulated cadence/arming is preserved (the R4 fix).
    double f          = (resortFrac > 0.0) ? resortFrac : 0.5;
    int    forceEvery = (resortEvery > 0) ? resortEvery : 0;
    std::map<int, LadrunoContactReemit::Trigger>::iterator it = theReemitTrig.find(contactTag);
    if (it == theReemitTrig.end())
        theReemitTrig[contactTag] = LadrunoContactReemit::Trigger(f, 0.5, 10, forceEvery);
    else
        it->second.setConfig(f, 0.5, 10, forceEvery);
}

void
LadrunoContactDomain::addReemitAnchor(int contactTag, int slaveTag, const double anchor[3])
{
    for (size_t c = 0; c < theReemit.size(); c++)
        if (theReemit[c].contactTag == contactTag) {
            ReemitAnchor a;
            a.slaveTag = slaveTag;
            a.x[0] = anchor[0]; a.x[1] = anchor[1]; a.x[2] = anchor[2];
            theReemit[c].anchors.push_back(a);
            return;
        }
}

bool
LadrunoContactDomain::reemitMembershipChanged(int contactTag, unsigned long long fingerprint)
{
    std::map<int, unsigned long long>::iterator it = theReemitFp.find(contactTag);
    if (it == theReemitFp.end()) {        // first handle for this contact — nothing to alias yet
        theReemitFp[contactTag] = fingerprint;
        return false;
    }
    if (it->second == fingerprint) return false;
    it->second = fingerprint;             // record the new ordering; report the change once
    return true;
}

void
LadrunoContactDomain::dropFrictionForContact(int contactTag)
{
    for (std::map<PairKey, FrictionState>::iterator it = theFrictionStates.begin();
         it != theFrictionStates.end(); ) {
        if (it->first.c == contactTag)
            theFrictionStates.erase(it++);    // post-increment keeps the iterator valid past erase
        else
            ++it;
    }
}

// --- ADR-63 #4a: averaged nodal-normal smoothing field (per master surface). ---
void
LadrunoContactDomain::clearNormalFields(void)
{
    // Drop the per-handle scattered normals but KEEP the topological σ/fp cache (it survives across
    // handles; setNormalField recomputes σ only on a fingerprint change). A removed contact's stale
    // entry then carries no field ⇒ getSegNodalNorm returns 0 ⇒ harmless.
    for (std::map<int, NormalField>::iterator it = theNormalFields.begin();
         it != theNormalFields.end(); ++it)
        it->second.segNodalNorm.clear();
}

int
LadrunoContactDomain::setNormalField(int contactTag, int nps, const int *mTags, int nSeg,
                                     const double *segCoords, const double globalSeed[3],
                                     const double *slaveCoords, int nSlaves, bool useOutward,
                                     const double *refSegCoords)
{
    // contact-review P5: keyed by CONTACT tag (per-contact frozen sign / -outward vote — a
    // shared master surface must not make a second contact inherit the first one's sign).
    NormalField &nf = theNormalFields[contactTag];
    unsigned long long fp =
        LadrunoContactReemit::membershipFingerprint(mTags, nSeg * nps, nps);
    // (re)compute the COHERENT WINDING only when the membership changed — it is topological, so the
    // cache survives across handles and a re-mesh / element removal (new fingerprint) recomputes it
    // (and re-checks the refuse conditions: a re-mesh can change manifold-ness). R1 composes here.
    if (nf.sigma.empty() || nf.fp != fp || nf.nSeg != nSeg || nf.nps != nps) {
        nf.sigma.assign((size_t)(nSeg > 0 ? nSeg : 1), 0);
        nf.status = LadrunoContactNormalField::propagateOrientation(
            mTags, nSeg, nps, nf.sigma.empty() ? 0 : &nf.sigma[0]);
        // ADR-63 P2.1 — the per-segment shared-edge mask is topological too; compute it alongside σ
        // (cached on the same fingerprint). The adapter's facet-ownership guard consumes it.
        nf.sharedEdge.assign((size_t)(nSeg > 0 ? nSeg * nps : 1), 0);
        LadrunoContactNormalField::segmentSharedEdges(
            mTags, nSeg, nps, nf.sharedEdge.empty() ? 0 : &nf.sharedEdge[0]);
        nf.fp = fp; nf.nSeg = nSeg; nf.nps = nps;
        nf.signCaptured = false;            // membership changed ⇒ re-capture the frozen sign
    }
    if (nf.status != LadrunoContactNormalField::OK) {
        nf.segNodalNorm.clear();            // REFUSED ⇒ no field (the adapter keeps the faceted path)
        return nf.status;
    }
    // ADR-63 F1/D2 — capture the GLOBAL outward sign ONCE (first OK build) and FREEZE it. Re-deciding
    // it from the (deformed) current config every handle could flip the whole field mid-run (the R3
    // failure on the temporal axis). The nodal-normal magnitudes/directions still track deformation;
    // only the scalar sign is frozen. signConf flags a near coin-flip (seed ~⟂ field) for the handler.
    if (!nf.signCaptured) {
        // AUTO path (no -outward): a per-slave MAJORITY vote — each slave votes the LOCAL coherent
        // facet normal at its nearest-facet projection against its LOCAL separation vector, which is
        // well-conditioned even for an edge-grazing / side-approaching cloud (the aggregate vote's
        // F2/F3/F5 coin-flip). Fall back to the aggregate seed vote if no slave projected (nVoted==0).
        // -outward path (useOutward): keep the aggregate seed vote (sign(vote·outward)) unchanged.
        // vote on the REFERENCE master coords (config-independent — review F1), not the DEFORMED
        // segCoords the field build uses; the frozen sign is a topological+reference-geometry datum.
        const double *voteSeg = (refSegCoords != 0) ? refSegCoords : segCoords;
        int nVoted = 0;
        if (!useOutward && slaveCoords != 0 && nSlaves > 0) {
            nf.globalSign = LadrunoContactProjection::voteSignRobust(
                nps, nSeg, voteSeg, &nf.sigma[0], slaveCoords, nSlaves, &nf.signConf, &nVoted);
        }
        if (nVoted == 0) {
            nf.globalSign = LadrunoContactNormalField::voteSign(nSeg, nps, voteSeg, &nf.sigma[0],
                                                                globalSeed, &nf.signConf);
        }
        nf.signCaptured = true;
    }
    // rebuild the per-handle nodal-normal field from the current coords + the FROZEN sign
    nf.segNodalNorm.assign((size_t)nSeg * nps * 3, 0.0);
    LadrunoContactNormalField::nodalNormals(mTags, nSeg, nps, segCoords,
                                            &nf.sigma[0], nf.globalSign, &nf.segNodalNorm[0]);
    return LadrunoContactNormalField::OK;
}

double
LadrunoContactDomain::getNormalFieldSignConf(int contactTag) const
{
    std::map<int, NormalField>::const_iterator it = theNormalFields.find(contactTag);
    if (it == theNormalFields.end() || it->second.status != LadrunoContactNormalField::OK) return -1.0;
    return it->second.signConf;
}

const double *
LadrunoContactDomain::getSegNodalNorm(int contactTag, int segIndex) const
{
    std::map<int, NormalField>::const_iterator it = theNormalFields.find(contactTag);
    if (it == theNormalFields.end()) return 0;
    const NormalField &nf = it->second;
    if (nf.status != LadrunoContactNormalField::OK || nf.segNodalNorm.empty()) return 0;
    if (segIndex < 0 || segIndex >= nf.nSeg) return 0;
    return &nf.segNodalNorm[(size_t)segIndex * nf.nps * 3];
}

const int *
LadrunoContactDomain::getSegSharedEdge(int contactTag, int segIndex) const
{
    std::map<int, NormalField>::const_iterator it = theNormalFields.find(contactTag);
    if (it == theNormalFields.end()) return 0;
    const NormalField &nf = it->second;
    if (nf.status != LadrunoContactNormalField::OK || nf.sharedEdge.empty()) return 0;
    if (segIndex < 0 || segIndex >= nf.nSeg) return 0;
    return &nf.sharedEdge[(size_t)segIndex * nf.nps];
}

bool
LadrunoContactDomain::needsResort(Domain *theDomain)
{
    // O(1)-false when no contact opted in (the byte-identity contract). The Domain::commit()
    // call site also gates on !contactAugmenting (held-load Uzawa must not re-handle, gate GA-1).
    if (theReemit.empty() || theDomain == 0) return false;
    // R6 (D7 serial-only refusal): under a partitioned host this Domain is itself a worker
    // Subdomain — the migration trigger would fire uncoordinated on every rank, desyncing the
    // parallel domainChange. Refuse here too (the handler already skips anchor registration on a
    // partitioned host, so theReemit is normally empty; this is the belt-and-suspenders guard for
    // a worker that somehow registered). Sequential ⇒ the cast is null ⇒ inert (byte-identical).
    if (dynamic_cast<Subdomain *>(theDomain) != 0) return false;
    bool resort = false;
    for (size_t c = 0; c < theReemit.size(); c++) {
        ReemitContact &rc = theReemit[c];
        double dmax = 0.0;
        for (size_t i = 0; i < rc.anchors.size(); i++) {
            Node *nd = theDomain->getNode(rc.anchors[i].slaveTag);
            if (nd == 0) continue;
            const Vector &X = nd->getCrds();
            const Vector &u = nd->getDisp();   // committed disp (Domain::commit() committed it first)
            double cur[3] = { X(0) + u(0), X(1) + u(1), X(2) + u(2) };
            double d = LadrunoContactReemit::maxMigration(1, rc.anchors[i].x, cur);
            if (d > dmax) dmax = d;
        }
        // tick EVERY contact's PERSISTENT trigger each commit (cadence advances); OR the fires.
        // The trigger is keyed by contactTag in theReemitTrig (R4) — setReemitContact created it
        // this handle, so the lookup is present; guard defensively anyway.
        std::map<int, LadrunoContactReemit::Trigger>::iterator ti = theReemitTrig.find(rc.contactTag);
        if (ti != theReemitTrig.end() && ti->second.update(dmax, rc.band)) resort = true;
    }
    return resort;
}

int
LadrunoContactDomain::addMortarContact(int tag, int masterSurfTag, int slaveSurfTag,
                                       double kn, bool knAuto, double epsN, bool epsNAuto,
                                       double augTol, int maxAug, int ngp,
                                       const double *outward, double cellFrac,
                                       double mu, double epsT, bool epsTAuto,
                                       double cohesion, double tauMax, bool consistentTan,
                                       bool isTie, double muc, double softScale,
                                       bool edgeEdge, double edgeKn, bool edgeKnAuto, double edgeBand,
                                       double edgeMu, double edgeKt, double edgeCohesion,
                                       double edgeTauMax, bool edgeConsistentTan, double edgeSoftScale,
                                       bool edgeAlm, double edgeAugTol,
                                       double hThickness)   // ADR-85 T3
{
    LadrunoContactSurface *ms = getSurface(masterSurfTag);
    LadrunoContactSurface *ss = getSurface(slaveSurfTag);
    if (ms == 0 || ss == 0) {
        opserr << "WARNING LadrunoContactDomain::addMortarContact() - master/slave surface "
                  "not defined (master " << masterSurfTag << ", slave " << slaveSurfTag << ")\n";
        return -1;
    }
    if (contactTagInUse(tag)) {
        // contact-review P3: the tag keys ALL path state (mortar λ/friction slots, edge
        // state, re-emit fingerprints) — a duplicate silently aliases physical pairs.
        opserr << "WARNING LadrunoContactDomain::addMortarContact() - contact tag " << tag
               << " already exists (tags key the mortar/edge state stores)\n";
        return -1;
    }
    // The mortar lane integrates D over slave FACETS and M against master FACETS, so both
    // surfaces must be faceted (a SLAVE_NODES node-set carries no facet ⇒ no D). Reject the
    // wrong kinds at this choke point (covers Py + Tcl), mirroring addRigidPlane's guard.
    if (ms->getKind() != LadrunoContactSurface::MASTER_SEGMENTS) {
        opserr << "WARNING LadrunoContactDomain::addMortarContact() - master surface "
               << masterSurfTag << " must be -master (MASTER_SEGMENTS)\n";
        return -1;
    }
    if (ss->getKind() != LadrunoContactSurface::SLAVE_SEGMENTS) {
        opserr << "WARNING LadrunoContactDomain::addMortarContact() - slave surface "
               << slaveSurfTag << " must be -slave-segments (SLAVE_SEGMENTS); the node-set "
                  "-slave kind carries no facet, so it cannot give the mortar matrix D\n";
        return -1;
    }
    if (kn < 0.0 || epsN < 0.0) {
        opserr << "WARNING LadrunoContactDomain::addMortarContact() - kn/epsN must be >= 0 "
                  "(got kn " << kn << ", epsN " << epsN << ")\n";
        return -1;
    }
    // ADR-85 T3 -- SS How/7: h > 0, loudly (the parser already validates this; this choke
    // point also covers a direct API call / a stream restore).
    if (hThickness <= 0.0) {
        opserr << "WARNING LadrunoContactDomain::addMortarContact() - -thickness must be > 0 "
                  "(got " << hThickness << ")\n";
        return -1;
    }
    // C4 — a tie is an equality bond: it has no friction cone. Refuse the combination here too (the
    // command surface refuses it first, but this choke point also covers a direct API call).
    if (isTie && (mu > 0.0 || cohesion > 0.0 || tauMax > 0.0)) {
        opserr << "WARNING LadrunoContactDomain::addMortarContact() - a mesh-tie (-tie) has no "
                  "friction cone; -mu/-cohesion/-tauMax are not allowed with -tie\n";
        return -1;
    }
    if (isTie && muc > 0.0) {
        // D2.2 — a tie is a permanent bond (no contact-status flips ⇒ no chatter to damp). Refuse
        // -visc with -tie at this choke point too (the command surface refuses it first).
        opserr << "WARNING LadrunoContactDomain::addMortarContact() - -visc (viscous contact "
                  "stabilization) is not allowed with -tie (a bond has no contact-chatter regime)\n";
        return -1;
    }
    if (softScale > 0.0 && isTie) {
        // B2 (P5) — the SOFT=2 segment-based explicit penalty supports -visc (D2.2 normal damper) AND
        // -mu/-cohesion/-tauMax (Courant-stable Coulomb/Tresca over the segment overlap) under explicit;
        // implicit falls through to the regular mortar penalty/friction. Only -tie is refused at this
        // choke point too (the command surface refuses it first) — a permanent bond is not a soft penalty.
        opserr << "WARNING LadrunoContactDomain::addMortarContact() - -soft (SOFT=2 segment-based "
                  "explicit penalty) is not allowed with -tie (a permanent bond is not a soft penalty)\n";
        return -1;
    }
    MortarContact m;
    m.tag = tag; m.masterSurfTag = masterSurfTag; m.slaveSurfTag = slaveSurfTag;
    m.kn = kn; m.knAuto = knAuto;
    m.epsN = epsN; m.epsNAuto = epsNAuto;
    m.augTol = (augTol > 0.0) ? augTol : 1e-8;
    m.maxAug = (maxAug > 0) ? maxAug : 20;
    m.ngp = (ngp >= 1) ? ngp : 2;                     // slave-facet Gauss rule order
    m.hasOutward = (outward != 0);
    for (int d = 0; d < 3; d++) m.outward[d] = (outward != 0) ? outward[d] : 0.0;
    m.cellFrac = (cellFrac > 0.0) ? cellFrac : 1.0;
    m.mu = (mu > 0.0) ? mu : 0.0;                     // C3.1 friction (≤0 ⇒ frictionless)
    m.epsT = epsT; m.epsTAuto = epsTAuto;
    m.cohesion = (cohesion > 0.0) ? cohesion : 0.0;
    m.tauMax = tauMax;                                // ≤0 ⇒ no Tresca upper cap
    m.consistentTan = consistentTan;
    m.isTie = isTie;                                  // C4 — permanent mesh-tie bond
    m.muc = (muc > 0.0) ? muc : 0.0;                  // D2.2 viscous stabilization (≤0 ⇒ off)
    m.softScale = (softScale > 0.0) ? softScale : 0.0;  // B2 (P5) SOFT=2 segment-based explicit penalty
    m.edgeEdge = edgeEdge;                             // ADR-57 E2 edge-edge fallback (off ⇒ byte-identical)
    m.edgeKn = (edgeKn > 0.0) ? edgeKn : 0.0;          // ≤0 ⇒ default to the resolved mortar penalty
    m.edgeKnAuto = edgeKnAuto;                         // size the edge penalty per master facet
    m.edgeBand = (edgeBand > 0.0) ? edgeBand : 0.0;    // ≤0 ⇒ default from the facet edge length
    m.edgeMu = (edgeMu > 0.0) ? edgeMu : 0.0;          // ADR-57 E3 edge-edge friction (≤0 ⇒ frictionless)
    m.edgeKt = (edgeKt > 0.0) ? edgeKt : 0.0;          // ≤0 ⇒ default to the edge normal penalty
    m.edgeCohesion = (edgeCohesion > 0.0) ? edgeCohesion : 0.0;
    m.edgeTauMax = edgeTauMax;                         // ≤0 ⇒ no Tresca upper cap
    m.edgeConsistentTan = edgeConsistentTan;
    m.edgeSoftScale = (edgeSoftScale > 0.0) ? edgeSoftScale : 0.0;  // ADR-57 E5 explicit SOFT (≤0 ⇒ off)
    m.edgeAlm = edgeAlm;                                // ADR-57 E6 one-scalar ALM (off ⇒ byte-identical)
    m.edgeAugTol = (edgeAugTol > 0.0) ? edgeAugTol : 1e-8;
    m.hThickness = (hThickness > 0.0) ? hThickness : 1.0;   // ADR-85 T3 (guarded above; belt+braces)
    theMortarContacts.push_back(m);
    return 0;
}

// ADR-155 (pile-contact R0.5) -- the three opt-in controls on an already-added mortar contact.
// A separate setter (not more add* parameters) so the 34-parameter addMortarContact signature and
// every shipped caller stay untouched. The choke point for Py + Tcl + unpackDefinitions.
int
LadrunoContactDomain::setMortarContactOptions(int tag, int augmentMode, double maxGap,
                                              double gapOffset, bool adjust, double adjustTol)
{
    MortarContact *m = 0;
    for (size_t i = 0; i < theMortarContacts.size(); i++)
        if (theMortarContacts[i].tag == tag) { m = &theMortarContacts[i]; break; }
    if (m == 0) {
        opserr << "WARNING LadrunoContactDomain::setMortarContactOptions() - contact " << tag
               << " is not a -mortar contact\n";
        return -1;
    }
    if (augmentMode < AUG_COMMIT || augmentMode > AUG_NEVER) {
        opserr << "WARNING LadrunoContactDomain::setMortarContactOptions() - contact " << tag
               << ": bad augment mode " << augmentMode << "\n";
        return -1;
    }
    if (maxGap < 0.0 || adjustTol < 0.0) {
        opserr << "WARNING LadrunoContactDomain::setMortarContactOptions() - contact " << tag
               << ": -maxGap and the -adjust tolerance must be >= 0\n";
        return -1;
    }
    if (m->isTie && (gapOffset != 0.0 || adjust)) {
        // a tie bonds the relative DISPLACEMENT r = D u_s - M u_m (never the gap), so an as-meshed
        // gap is already strain-free on a tie and a gap shift has nothing to act on.
        opserr << "WARNING LadrunoContactDomain::setMortarContactOptions() - contact " << tag
               << ": -gapOffset/-adjust do not apply to -tie (a tie bonds the relative "
                  "displacement, so the as-meshed gap is already strain-free)\n";
        return -1;
    }
    m->augmentMode = augmentMode;
    m->maxGap = maxGap;
    m->gapOffset = gapOffset;
    m->adjust = adjust;
    m->adjustTol = adjustTol;
    return 0;
}

// ADR-159 (pile-contact R0.8) -- the smoothed contact law on an already-added mortar contact. The
// choke point for Py + Tcl + unpackDefinitions; every refusal is named (never a silent no-op).
int
LadrunoContactDomain::setMortarSmoothing(int tag, double smoothN, double smoothT)
{
    MortarContact *m = 0;
    for (size_t i = 0; i < theMortarContacts.size(); i++)
        if (theMortarContacts[i].tag == tag) { m = &theMortarContacts[i]; break; }
    if (m == 0) {
        opserr << "WARNING LadrunoContactDomain::setMortarSmoothing() - contact " << tag
               << " is not a -mortar contact\n";
        return -1;
    }
    if (smoothN < 0.0 || smoothT < 0.0 || smoothT >= 1.0) {
        opserr << "WARNING LadrunoContactDomain::setMortarSmoothing() - contact " << tag
               << ": -smoothN needs a band g0 > 0 and -smoothT a ratio 0 < r < 1 (ADR-159)\n";
        return -1;
    }
    if (smoothN == 0.0 && smoothT == 0.0) {        // nothing requested (the unpack of a plain record)
        m->smoothN = 0.0; m->smoothT = 0.0;
        return 0;
    }
    if (m->isTie) {
        opserr << "WARNING LadrunoContactDomain::setMortarSmoothing() - contact " << tag
               << ": -smoothN/-smoothT do not apply to -tie (a bond has no active set and no "
                  "stick/slip switch to smooth; ADR-159)\n";
        return -1;
    }
    if (m->augmentMode != AUG_NEVER) {
        // The smoothed law is a PENALTY law: with the Uzawa update lambda <- -P(x) the fixed point of a
        // node whose pressure is below epsN*g0 is an OPEN gap held by a positive pressure, i.e. the
        // smoothing would no longer vanish as the multiplier converges. Refused rather than defined.
        opserr << "WARNING LadrunoContactDomain::setMortarSmoothing() - contact " << tag
               << ": -smoothN/-smoothT are pure-penalty laws; add -augment never (the commit-cycle "
                  "Uzawa/ALM is not defined for the smoothed law; ADR-159)\n";
        return -1;
    }
    if (smoothT > 0.0 && m->mu <= 0.0 && m->cohesion <= 0.0 && m->tauMax <= 0.0) {
        opserr << "WARNING LadrunoContactDomain::setMortarSmoothing() - contact " << tag
               << ": -smoothT smooths the stick/slip corner, but this contact has no friction "
                  "(-mu/-cohesion); remove -smoothT (ADR-159)\n";
        return -1;
    }
    m->smoothN = smoothN;
    m->smoothT = smoothT;
    return 0;
}

// Ladruno WP-270 -- the mortar `-geomtan` on an already-added mortar contact. The choke point for
// Py + Tcl + unpackDefinitions; the refusal is named (never a silent no-op).
int
LadrunoContactDomain::setMortarGeomTangent(int tag, bool on)
{
    MortarContact *m = 0;
    for (size_t i = 0; i < theMortarContacts.size(); i++)
        if (theMortarContacts[i].tag == tag) { m = &theMortarContacts[i]; break; }
    if (m == 0) {
        opserr << "WARNING LadrunoContactDomain::setMortarGeomTangent() - contact " << tag
               << " is not a -mortar contact\n";
        return -1;
    }
    if (!on) { m->geomTan = false; return 0; }      // the unpack of a plain record
    if (m->isTie) {
        opserr << "WARNING LadrunoContactDomain::setMortarGeomTangent() - contact " << tag
               << ": -geomtan does not apply to -tie (the mortar tie tangent is the penalty Gram "
                  "of the displacement jump; WP-270 linearizes the contact normal force only)\n";
        return -1;
    }
    m->geomTan = true;
    return 0;
}

// Ladruno WP-274 -- the NTS twin of setMortarGeomTangent, for the runtime switch.
int
LadrunoContactDomain::setNtsGeomTangent(int tag, bool on)
{
    Contact *c = 0;
    for (size_t i = 0; i < theContacts.size(); i++)
        if (theContacts[i].tag == tag) { c = &theContacts[i]; break; }
    if (c == 0) {
        opserr << "WARNING LadrunoContactDomain::setNtsGeomTangent() - contact " << tag
               << " is not an NTS (node-to-segment) contact\n";
        return -1;
    }
    if (!on) { c->consistentNormal = false; return 0; }
    if (c->smoothNormal) {
        opserr << "WARNING LadrunoContactDomain::setNtsGeomTangent() - contact " << tag
               << ": -geomtan does not apply with -smoothNormal (the adapter suppresses the "
                  "faceted dn/du block under smoothing, ADR-63 D4); refused (WP-274)\n";
        return -1;
    }
    LadrunoContactSurface *ms = getSurface(c->masterSurfTag);
    if (ms != 0 && ms->getNodesPerSeg() == 2) {
        opserr << "WARNING LadrunoContactDomain::setNtsGeomTangent() - contact " << tag
               << ": -geomtan is a no-op on the 2D NTS lane (ADR-85 T1b: the 2D tangent is "
                  "kn*B^T*B with or without it); refused (WP-274)\n";
        return -1;
    }
    c->consistentNormal = true;
    return 0;
}

int
LadrunoContactDomain::getContactTangentLane(int tag, bool &geomTan, bool &isTie, bool &twoD) const
{
    geomTan = isTie = twoD = false;
    for (size_t i = 0; i < theContacts.size(); i++)
        if (theContacts[i].tag == tag) {
            const LadrunoContactSurface *ms = getSurface(theContacts[i].masterSurfTag);
            geomTan = theContacts[i].consistentNormal;
            twoD = (ms != 0 && ms->getNodesPerSeg() == 2);
            return 1;
        }
    for (size_t i = 0; i < theMortarContacts.size(); i++)
        if (theMortarContacts[i].tag == tag) {
            const MortarContact &m = theMortarContacts[i];
            const LadrunoContactSurface *ms = getSurface(m.masterSurfTag);
            const LadrunoContactSurface *ss = getSurface(m.slaveSurfTag);
            geomTan = m.geomTan;
            isTie = m.isTie;
            twoD = (ms != 0 && ms->getNodesPerSeg() == 2) || (ss != 0 && ss->getNodesPerSeg() == 2);
            return 2;
        }
    return 0;
}

int
LadrunoContactDomain::addRigidPlane(int tag, int slaveSurfTag,
                                    const double p0[3], const double n[3], double kn, double muc,
                                    double softScale)
{
    LadrunoContactSurface *surf = getSurface(slaveSurfTag);
    if (surf == 0) {
        opserr << "WARNING LadrunoContactDomain::addRigidPlane() - slave surface "
               << slaveSurfTag << " not defined\n";
        return -1;
    }
    if (contactTagInUse(tag)) {
        opserr << "WARNING LadrunoContactDomain::addRigidPlane() - contact tag " << tag
               << " already exists (tags are unique across contact/contactPlane)\n";
        return -1;
    }
    if (surf->getKind() != LadrunoContactSurface::SLAVE_NODES) {
        // A MASTER_SEGMENTS surface stores flat, repeated connectivity; treating it
        // as a slave node-set would double-count contact on shared nodes. Require a
        // genuine slave node-set (the handler iterates getNodeTags() as slave nodes).
        opserr << "WARNING LadrunoContactDomain::addRigidPlane() - surface "
               << slaveSurfTag << " is not a slave node-set\n";
        return -1;
    }
    double nrm = sqrt(n[0]*n[0] + n[1]*n[1] + n[2]*n[2]);
    if (nrm < 1e-14) {
        opserr << "WARNING LadrunoContactDomain::addRigidPlane() - zero normal\n";
        return -1;
    }
    // ADR-78 P2 review F2: normalization must be IDEMPOTENT. Dividing an
    // already-unit vector by its recomputed norm (1 +/- 1 ulp) changes bits on
    // ~1/3 of generic unit normals, so unpackDefinitions -> addRigidPlane made
    // the plane lane the one lane that did NOT round-trip bit-exactly -- and a
    // later verify-path restore then warned "definitions differ" on a model
    // nobody changed. A normal already unit to 1e-12 passes through untouched
    // (exact for the serialization path, which only ever re-adds stored unit
    // normals; a user-declared unit normal was exact before and stays exact).
    if (fabs(nrm - 1.0) < 1e-12)
        nrm = 1.0;
    if (kn <= 0.0) {
        // kn < 0 would make contact attractive with a negative-definite tangent
        // (unstable); kn == 0 is silently inert. Reject both at this choke point
        // (covers the Python + Tcl parsers) — mirrors the zero-normal guard above.
        opserr << "WARNING LadrunoContactDomain::addRigidPlane() - penalty kn must be "
               << "> 0 (got " << kn << ")\n";
        return -1;
    }
    RigidPlane rp;
    rp.tag = tag; rp.slaveSurfTag = slaveSurfTag; rp.kn = kn;
    rp.muc = (muc > 0.0) ? muc : 0.0;                 // D2 viscous stabilization (≤0 ⇒ off)
    rp.softScale = (softScale > 0.0) ? softScale : 0.0; // B1 SOFT=1 scale (≤0 ⇒ off, byte-identical)
    for (int d = 0; d < 3; d++) { rp.p0[d] = p0[d]; rp.n[d] = n[d] / nrm; }
    theRigidPlanes.push_back(rp);
    return 0;
}

// ===================================================== ADR-78 P2: definitions serialization
// The engine's DEFINITIONS (surfaces + the three interaction lanes) as one flat Vector of
// doubles. Ints and bools ride as exact small doubles (tags < 2^31 << 2^53). Path state is
// deliberately absent (D3/INV-3: rank-local, re-engages fresh). Fixed per-lane slot counts;
// bump FMT_VERSION if a lane grows a field, and the unpack refuses a version it does not know.

namespace {
    const int LCD_FMT_VERSION  = 6;    // WP-270 -- BUMPED 5 -> 6 with the mortar-record growth
                                       // (geomTan). A v5 stream (ADR-159..WP-267 builds) is still
                                       // READ: its mortar records are 1 slot shorter and unpack as
                                       // geomTan = false (the penalty-Gram tangent).
                                       // ADR-159 -- BUMPED 4 -> 5 with the mortar-record growth
                                       // (smoothN, smoothT). A v4 stream (ADR-155..158 builds) is
                                       // still READ: its mortar records are 2 slots shorter and
                                       // unpack as smoothN = smoothT = 0 (the shipped law).
                                       // ADR-155 -- BUMPED 3 -> 4 with the mortar-record growth
                                       // (augmentMode, maxGap, gapOffset, adjust, adjustTol),
                                       // per the protocol above; a v3 stream draws the NAMED
                                       // version refusal. ADR-85 F1 -- BUMPED with the NTS-record growth below
                                       // (outwardWinding), per the protocol above. ADR-85 T3
                                       // bumped 1 -> 2 for the mortar-record growth on the
                                       // same rule (REVIEW FIX then: a v1 37-slot stream must
                                       // draw the NAMED version refusal, not a downstream
                                       // misalignment misdiagnosis). WIRE-FORMAT BREAK, stated
                                       // plainly: a stored v2 definitions stream (an ADR-78 P2
                                       // database, or an MPI peer built pre-F1) is now refused
                                       // by name at unpackDefinitions() below.
    const int LCD_HDR_SLOTS    = 5;    // version, nSurf, nNts, nMortar, nPlanes
    const int LCD_NTS_SLOTS    = 22;   // ADR-85 F1 -- +1 (outwardWinding), appended at the tail
    const int LCD_MORTAR_SLOTS = 46;   // WP-270 -- +1 (geomTan), tail-appended.
    const int LCD_MORTAR_SLOTS_V5 = 45;   // the v5 record (ADR-159: +2 smoothN, smoothT), still read
    const int LCD_MORTAR_SLOTS_V4 = 43;   // the v4 record, still accepted by unpackDefinitions
                                       // ADR-155 -- +5 (augmentMode, maxGap, gapOffset, adjust,
                                       // adjustTol); ADR-85 T3 -- +1 (hThickness). Tail-appended
    const int LCD_PLANE_SLOTS  = 12;
}

int
LadrunoContactDomain::defsPackedSize(void) const
{
    if (theSurfaces.empty() && theContacts.empty() &&
        theMortarContacts.empty() && theRigidPlanes.empty())
        return 0;   // nothing to ship -- Domain::sendSelf sends size 0 and no Vector
    int n = LCD_HDR_SLOTS;
    for (size_t i = 0; i < theSurfaces.size(); i++)
        n += 4 + theSurfaces[i]->getNodeTags().Size();   // tag, kind, nps, nTags, tags...
    n += (int)theContacts.size()       * LCD_NTS_SLOTS;
    n += (int)theMortarContacts.size() * LCD_MORTAR_SLOTS;
    n += (int)theRigidPlanes.size()    * LCD_PLANE_SLOTS;
    return n;
}

int
LadrunoContactDomain::packDefinitions(Vector &v) const
{
    int need = this->defsPackedSize();
    if (v.Size() != need) {
        opserr << "WARNING LadrunoContactDomain::packDefinitions() - vector sized "
               << v.Size() << ", need " << need << "\n";
        return -1;
    }
    int p = 0;
    v(p++) = (double)LCD_FMT_VERSION;
    v(p++) = (double)theSurfaces.size();
    v(p++) = (double)theContacts.size();
    v(p++) = (double)theMortarContacts.size();
    v(p++) = (double)theRigidPlanes.size();

    for (size_t i = 0; i < theSurfaces.size(); i++) {
        const LadrunoContactSurface *s = theSurfaces[i];
        const ID &tg = s->getNodeTags();
        v(p++) = (double)s->getTag();
        v(p++) = (double)s->getKind();
        v(p++) = (double)s->getNodesPerSeg();
        v(p++) = (double)tg.Size();
        for (int k = 0; k < tg.Size(); k++) v(p++) = (double)tg(k);
    }
    for (size_t i = 0; i < theContacts.size(); i++) {
        const Contact &c = theContacts[i];
        v(p++) = (double)c.tag;
        v(p++) = (double)c.masterSurfTag;
        v(p++) = (double)c.slaveSurfTag;
        v(p++) = c.retired ? 1.0 : 0.0;
        v(p++) = c.kn;  v(p++) = c.kt;  v(p++) = c.mu;
        v(p++) = c.knAuto ? 1.0 : 0.0;
        v(p++) = c.hasOutward ? 1.0 : 0.0;
        for (int d = 0; d < 3; d++) v(p++) = c.outward[d];
        v(p++) = c.cellFrac;
        v(p++) = c.consistentTan ? 1.0 : 0.0;
        v(p++) = c.muc;
        v(p++) = c.consistentNormal ? 1.0 : 0.0;
        v(p++) = c.softScale;
        v(p++) = c.enableReemit ? 1.0 : 0.0;
        v(p++) = c.resortFrac;
        v(p++) = (double)c.resortEvery;
        v(p++) = c.smoothNormal ? 1.0 : 0.0;
        v(p++) = c.outwardWinding ? 1.0 : 0.0;   // ADR-85 F1 -- appended at the tail
                                                 // (field order is append-only)
    }
    for (size_t i = 0; i < theMortarContacts.size(); i++) {
        const MortarContact &m = theMortarContacts[i];
        v(p++) = (double)m.tag;
        v(p++) = (double)m.masterSurfTag;
        v(p++) = (double)m.slaveSurfTag;
        v(p++) = m.retired ? 1.0 : 0.0;
        v(p++) = m.kn;   v(p++) = m.knAuto ? 1.0 : 0.0;
        v(p++) = m.epsN; v(p++) = m.epsNAuto ? 1.0 : 0.0;
        v(p++) = m.augTol; v(p++) = (double)m.maxAug; v(p++) = (double)m.ngp;
        v(p++) = m.hasOutward ? 1.0 : 0.0;
        for (int d = 0; d < 3; d++) v(p++) = m.outward[d];
        v(p++) = m.cellFrac;
        v(p++) = m.mu; v(p++) = m.epsT; v(p++) = m.epsTAuto ? 1.0 : 0.0;
        v(p++) = m.cohesion; v(p++) = m.tauMax;
        v(p++) = m.consistentTan ? 1.0 : 0.0;
        v(p++) = m.isTie ? 1.0 : 0.0;
        v(p++) = m.muc;
        v(p++) = m.softScale;
        v(p++) = m.edgeEdge ? 1.0 : 0.0;
        v(p++) = m.edgeKn; v(p++) = m.edgeKnAuto ? 1.0 : 0.0;
        v(p++) = m.edgeBand;
        v(p++) = m.edgeMu; v(p++) = m.edgeKt;
        v(p++) = m.edgeCohesion; v(p++) = m.edgeTauMax;
        v(p++) = m.edgeConsistentTan ? 1.0 : 0.0;
        v(p++) = m.edgeSoftScale;
        v(p++) = m.edgeAlm ? 1.0 : 0.0;
        v(p++) = m.edgeAugTol;
        v(p++) = m.hThickness;   // ADR-85 T3 -- appended at the tail (field order is append-only)
        v(p++) = (double)m.augmentMode;   // ADR-155 -- appended at the tail
        v(p++) = m.maxGap;
        v(p++) = m.gapOffset;
        v(p++) = m.adjust ? 1.0 : 0.0;
        v(p++) = m.adjustTol;
        v(p++) = m.smoothN;   // ADR-159 -- appended at the tail
        v(p++) = m.smoothT;
        v(p++) = m.geomTan ? 1.0 : 0.0;   // WP-270 -- appended at the tail
    }
    for (size_t i = 0; i < theRigidPlanes.size(); i++) {
        const RigidPlane &r = theRigidPlanes[i];
        v(p++) = (double)r.tag;
        v(p++) = (double)r.slaveSurfTag;
        v(p++) = r.retired ? 1.0 : 0.0;
        for (int d = 0; d < 3; d++) v(p++) = r.p0[d];
        for (int d = 0; d < 3; d++) v(p++) = r.n[d];
        v(p++) = r.kn; v(p++) = r.muc; v(p++) = r.softScale;
    }
    return (p == need) ? 0 : -1;   // p != need would be a slot-count bug above
}

int
LadrunoContactDomain::unpackDefinitions(const Vector &v)
{
    if (!theSurfaces.empty() || !theContacts.empty() ||
        !theMortarContacts.empty() || !theRigidPlanes.empty()) {
        // Definitions are declared once; merging a second stream would alias tags
        // (the tag keys EVERY path-state store). recvSelf routes a live engine to
        // the verify path instead -- reaching here non-empty is a caller bug.
        opserr << "WARNING LadrunoContactDomain::unpackDefinitions() - engine not "
                  "empty; refusing to merge a definitions stream\n";
        return -1;
    }
    int p = 0, sz = v.Size();
    // WP-270: v6 is current; a v5 stream (no geomTan) and a v4 stream (no smoothN/smoothT, no
    // geomTan) are still read.
    int ver = (sz > 0) ? (int)v(0) : -1;
    if (sz < LCD_HDR_SLOTS || (ver != LCD_FMT_VERSION && ver != 5 && ver != 4)) {
        opserr << "WARNING LadrunoContactDomain::unpackDefinitions() - bad stream "
                  "(size " << sz << ", version " << (sz > 0 ? (int)v(0) : -1)
               << ", expected version " << LCD_FMT_VERSION << ")\n";
        return -1;
    }
    p = 1;
    int nSurf = (int)v(p++), nNts = (int)v(p++), nMor = (int)v(p++), nPl = (int)v(p++);

    for (int i = 0; i < nSurf; i++) {
        if (p + 4 > sz) goto short_stream;
        int tag  = (int)v(p++);
        int kind = (int)v(p++);
        int nps  = (int)v(p++);
        int nTag = (int)v(p++);
        if (kind < 0 || kind > 2 || nTag < 0 || p + nTag > sz) goto short_stream;
        ID tags(nTag);
        for (int k = 0; k < nTag; k++) tags(k) = (int)v(p++);
        LadrunoContactSurface *s = new LadrunoContactSurface(
            tag, (LadrunoContactSurface::Kind)kind, tags, nps);
        if (this->addSurface(s) < 0) { delete s; goto unpack_fail; }
    }
    for (int i = 0; i < nNts; i++) {
        if (p + LCD_NTS_SLOTS > sz) goto short_stream;
        int tag = (int)v(p++), ms = (int)v(p++), ss = (int)v(p++);
        bool retired = (v(p++) != 0.0);
        double kn = v(p++), kt = v(p++), mu = v(p++);
        bool knAuto = (v(p++) != 0.0), hasOut = (v(p++) != 0.0);
        double out[3]; for (int d = 0; d < 3; d++) out[d] = v(p++);
        double cellFrac = v(p++);
        bool cTan = (v(p++) != 0.0);
        double muc = v(p++);
        bool cNorm = (v(p++) != 0.0);
        double soft = v(p++);
        bool reemit = (v(p++) != 0.0);
        double rFrac = v(p++);
        int rEvery = (int)v(p++);
        bool smooth = (v(p++) != 0.0);
        bool owWind = (v(p++) != 0.0);          // ADR-85 F1
        if (this->addContact(tag, ms, ss, kn, kt, mu, hasOut ? out : 0, knAuto,
                             cellFrac, cTan, muc, cNorm, soft,
                             reemit, rFrac, rEvery, smooth, owWind) < 0)
            goto unpack_fail;
        theContacts.back().retired = retired;   // runtime datum; no add* parameter
    }
    for (int i = 0; i < nMor; i++) {
        if (p + ((ver == 4) ? LCD_MORTAR_SLOTS_V4
                            : (ver == 5) ? LCD_MORTAR_SLOTS_V5 : LCD_MORTAR_SLOTS) > sz)
            goto short_stream;
        int tag = (int)v(p++), ms = (int)v(p++), ss = (int)v(p++);
        bool retired = (v(p++) != 0.0);
        double kn = v(p++);       bool knAuto = (v(p++) != 0.0);
        double epsN = v(p++);     bool epsNAuto = (v(p++) != 0.0);
        double augTol = v(p++);
        int maxAug = (int)v(p++), ngp = (int)v(p++);
        bool hasOut = (v(p++) != 0.0);
        double out[3]; for (int d = 0; d < 3; d++) out[d] = v(p++);
        double cellFrac = v(p++);
        double mu = v(p++), epsT = v(p++);
        bool epsTAuto = (v(p++) != 0.0);
        double cohesion = v(p++), tauMax = v(p++);
        bool cTan = (v(p++) != 0.0), isTie = (v(p++) != 0.0);
        double muc = v(p++), soft = v(p++);
        bool eEdge = (v(p++) != 0.0);
        double eKn = v(p++);      bool eKnAuto = (v(p++) != 0.0);
        double eBand = v(p++);
        double eMu = v(p++), eKt = v(p++), eCoh = v(p++), eTau = v(p++);
        bool eCTan = (v(p++) != 0.0);
        double eSoft = v(p++);
        bool eAlm = (v(p++) != 0.0);
        double eAugTol = v(p++);
        double hThk = v(p++);   // ADR-85 T3 -- appended at the tail (field order is append-only)
        int    augMode = (int)v(p++);   // ADR-155 -- appended at the tail
        double maxGap = v(p++), gapOff = v(p++);
        bool   adjust = (v(p++) != 0.0);
        double adjTol = v(p++);
        if (this->addMortarContact(tag, ms, ss, kn, knAuto, epsN, epsNAuto,
                                   augTol, maxAug, ngp, hasOut ? out : 0, cellFrac,
                                   mu, epsT, epsTAuto, cohesion, tauMax, cTan,
                                   isTie, muc, soft,
                                   eEdge, eKn, eKnAuto, eBand, eMu, eKt, eCoh, eTau,
                                   eCTan, eSoft, eAlm, eAugTol, hThk) < 0)
            goto unpack_fail;
        double smN = 0.0, smT = 0.0;   // ADR-159 -- absent from a v4 record
        if (ver != 4) { smN = v(p++); smT = v(p++); }
        bool geomTan = false;          // WP-270 -- absent from a v4 / v5 record
        if (ver >= 6) geomTan = (v(p++) != 0.0);
        if (this->setMortarContactOptions(tag, augMode, maxGap, gapOff, adjust, adjTol) < 0)
            goto unpack_fail;   // ADR-155
        if (this->setMortarSmoothing(tag, smN, smT) < 0)
            goto unpack_fail;   // ADR-159
        if (this->setMortarGeomTangent(tag, geomTan) < 0)
            goto unpack_fail;   // WP-270
        theMortarContacts.back().retired = retired;
    }
    for (int i = 0; i < nPl; i++) {
        if (p + LCD_PLANE_SLOTS > sz) goto short_stream;
        int tag = (int)v(p++), ss = (int)v(p++);
        bool retired = (v(p++) != 0.0);
        double p0[3], nn[3];
        for (int d = 0; d < 3; d++) p0[d] = v(p++);
        for (int d = 0; d < 3; d++) nn[d] = v(p++);
        double kn = v(p++), muc = v(p++), soft = v(p++);
        if (this->addRigidPlane(tag, ss, p0, nn, kn, muc, soft) < 0)
            goto unpack_fail;
        theRigidPlanes.back().retired = retired;
    }
    if (p != sz) {
        opserr << "WARNING LadrunoContactDomain::unpackDefinitions() - " << (sz - p)
               << " trailing slots unread (stream/format mismatch)\n";
        goto unpack_fail;
    }
    return 0;

short_stream:
    opserr << "WARNING LadrunoContactDomain::unpackDefinitions() - stream ends "
              "mid-record (read " << p << " of " << sz << " slots)\n";
    // fall through to unpack_fail

unpack_fail:
    // ADR-78 P2 review F3: NO partial state may survive a failed unpack. The
    // engine was empty on entry (enforced above); leaving the successfully-
    // added prefix in place made a RETRY route to the verify path, which only
    // WARNS -- laundering a corrupt restore into "succeeded with a truncated
    // definition set" that a later handle() would happily analyze. Roll back
    // to empty so every retry re-enters the loud path.
    for (size_t i = 0; i < theSurfaces.size(); i++)
        delete theSurfaces[i];
    theSurfaces.clear();
    theContacts.clear();
    theMortarContacts.clear();
    theRigidPlanes.clear();
    return -1;
}

int
LadrunoContactDomain::sendSelf(int commitTag, Channel &theChannel, int dbTag)
{
    int n = this->defsPackedSize();
    if (n == 0)
        return 0;   // Domain::sendSelf advertises size 0 and sends nothing
    Vector v(n);
    if (this->packDefinitions(v) < 0)
        return -1;
    if (theChannel.sendVector(dbTag, commitTag, v) < 0) {
        opserr << "WARNING LadrunoContactDomain::sendSelf() - channel failed to send "
                  "the definitions Vector (" << n << " slots)\n";
        return -1;
    }
    return 0;
}

int
LadrunoContactDomain::recvSelf(int commitTag, Channel &theChannel, int dbTag, int packedSize)
{
    if (packedSize <= 0)
        return 0;
    Vector v(packedSize);
    if (theChannel.recvVector(dbTag, commitTag, v) < 0) {
        opserr << "WARNING LadrunoContactDomain::recvSelf() - channel failed to recv "
                  "the definitions Vector (" << packedSize << " slots)\n";
        return -1;
    }
    if (theSurfaces.empty() && theContacts.empty() &&
        theMortarContacts.empty() && theRigidPlanes.empty())
        return this->unpackDefinitions(v);

    // Already populated (a datastore restore onto a live model, the vanilla
    // recv-again branch). Definitions are static declarations -- keep the live
    // ones, but VERIFY the stream matches instead of silently trusting it
    // (retired flags may legitimately differ: a restore rewinds to a commit
    // taken before a runtime removal, so compare everything BUT them by
    // re-packing the live engine, which carries the CURRENT retired flags,
    // and masking the retired slots on both sides is more code than value --
    // a retired-only mismatch is still worth the warning).
    int n = this->defsPackedSize();
    bool match = (n == packedSize);
    if (match) {
        Vector cur(n);
        if (this->packDefinitions(cur) < 0)
            return -1;
        for (int i = 0; i < n && match; i++)
            if (cur(i) != v(i)) match = false;
    }
    if (!match)
        opserr << "WARNING LadrunoContactDomain::recvSelf() - the restored contact "
                  "definitions differ from the live ones (" << packedSize << " vs "
               << n << " slots); KEEPING the live definitions -- a restore does not "
                  "redefine contact (ADR-78 P2). If the model changed since the "
                  "save, rebuild it before restoring.\n";
    return 0;
}

LadrunoContactDomain::FrictionState &
LadrunoContactDomain::getOrCreateFrictionState(int contactTag, int slaveTag, int segIndex)
{
    PairKey k; k.c = contactTag; k.s = slaveTag; k.g = segIndex;
    // operator[] default-constructs a fresh FrictionState (engaged=false, zeroed)
    // when the key is absent — exactly the lazy-create-at-first-activation contract.
    return theFrictionStates[k];
}

// ===================================================== ADR-41 C2.2 normal ALM (λ_N)
LadrunoContactDomain::MortarNormalState &
LadrunoContactDomain::getOrCreateMortarNormalState(int contactTag, int slaveNodeTag)
{
    NodeKey k; k.c = contactTag; k.n = slaveNodeTag;
    // operator[] default-constructs a zeroed MortarNormalState (λ_N = 0) when absent.
    return theMortarNormalStates[k];
}

// ===================================================== ADR-157 per-facet-pair mortar friction state
LadrunoContactDomain::MortarFrictionState &
LadrunoContactDomain::getOrCreateMortarFrictionState(int contactTag, int slaveNodeTag,
                                                     int slaveFacet, int masterFacet)
{
    MortarPairKey k; k.c = contactTag; k.n = slaveNodeTag; k.sf = slaveFacet; k.mf = masterFacet;
    // operator[] default-constructs a zeroed slot (engaged=false) when absent — the lazy
    // create-at-first-activation contract of FrictionState / MortarNormalState.
    return theMortarFrictionStates[k];
}

void
LadrunoContactDomain::mortarFrictionGCMark(int contactTag, int slaveNodeTag, int slaveFacet,
                                           int masterFacet)
{
    MortarPairKey k; k.c = contactTag; k.n = slaveNodeTag; k.sf = slaveFacet; k.mf = masterFacet;
    liveMortarPairKeys.insert(k);
}

void
LadrunoContactDomain::accumulateMortarGap(int contactTag, int slaveNodeTag, int feTag,
                                          double gtFacet, double aFacet, double epsN)
{
    // delta update so a re-eval OVERWRITES (idempotent — the residual may be formed several
    // times per Newton iterate, and twice on the CDL first step). The node's gtGlobal/aGlobal
    // stays the running Σ over the facets this node touches (oracle T7(b): == the global g̃,a).
    PairKey fk; fk.c = contactTag; fk.s = slaveNodeTag; fk.g = feTag;
    FacetContrib &fc = theMortarFacetContribs[fk];
    NodeKey nk; nk.c = contactTag; nk.n = slaveNodeTag;
    MortarNormalState &st = theMortarNormalStates[nk];
    st.gtGlobal += gtFacet - fc.gt;
    st.aGlobal += aFacet - fc.a;
    // epsN for the commit-time Uzawa update at this node. For a fixed `-epsN val` every facet
    // writes the same value. Under `-epsN auto` the penalty is sized PER MASTER FACET, so a
    // shared slave node sees several; take the MAX (stiffest) — order-INDEPENDENT (a plain
    // overwrite would be last-writer-wins, i.e. facet-eval-order dependent). epsN is reset to 0
    // each handle() (mortarNormalGCEnd) so this max is per-analysis, never a cross-rebuild leak.
    if (epsN > st.epsN) st.epsN = epsN;
    fc.gt = gtFacet; fc.a = aFacet;
}

double
LadrunoContactDomain::getMaxMortarPenetration(void) const
{
    double pen = 0.0;
    for (std::map<NodeKey, MortarNormalState>::const_iterator it = theMortarNormalStates.begin();
         it != theMortarNormalStates.end(); ++it) {
        const MortarNormalState &st = it->second;
        // C4: a TIE slot is not a contact node — it carries no normal gap (gtGlobal/lambdaN stay 0,
        // so it is already inert here), but skip it EXPLICITLY to mirror getMaxMortarTieResidual's
        // !isTie guard and keep this query robust if a future track ever writes those fields.
        if (st.isTie) continue;
        if (st.aGlobal <= 1e-300) continue;
        double gbar = st.gtGlobal / st.aGlobal;          // ḡ_I; < 0 ⇒ penetration
        // KKT-active only: a node held open (λ + epsN·ḡ ≥ 0) is NOT a contact violation even
        // if its raw ḡ < 0 (it would be clamped to zero pressure), so it does not count here.
        // NOTE: this uses the GLOBAL gap (the augmentation measure), whereas the per-facet
        // force/tangent active mask uses each facet's LOCAL gap; the two coincide at equilibrium
        // (where this query is read — after the converged commit), so the augTol stop criterion
        // is evaluated consistently with the converged force.
        if (st.lambdaN + st.epsN * gbar < 0.0 && -gbar > pen)
            pen = -gbar;
    }
    return pen;
}

// ===================================================== ADR-41 C4 mesh-tying (λ_tie)
void
LadrunoContactDomain::accumulateMortarTie(int contactTag, int slaveNodeTag, int feTag,
                                          const double rFacet[3], double aFacet, double epsTie)
{
    // delta update so a re-eval OVERWRITES (idempotent — the residual may be formed several times
    // per Newton iterate, and twice on the CDL first step). The node's rtGlobal/aGlobal stays the
    // running Σ over the facets this node touches. r_I is a LINEAR accumulation, so this global sum
    // is order-INDEPENDENT (the C4 shared-node resolution; unlike the friction slip MAJOR-1).
    PairKey fk; fk.c = contactTag; fk.s = slaveNodeTag; fk.g = feTag;
    FacetContrib &fc = theMortarFacetContribs[fk];
    NodeKey nk; nk.c = contactTag; nk.n = slaveNodeTag;
    MortarNormalState &st = theMortarNormalStates[nk];
    for (int d = 0; d < 3; d++) {
        st.rtGlobal[d] += rFacet[d] - fc.r[d];
        fc.r[d] = rFacet[d];
    }
    st.aGlobal += aFacet - fc.a;
    fc.a = aFacet;
    st.isTie = true;
    // epsTie for the commit-time Uzawa at this node — MAX over facets (order-independent under
    // `-epsTie auto`, which sizes per master facet), reusing the epsN slot (mutually exclusive use).
    if (epsTie > st.epsN) st.epsN = epsTie;
}

double
LadrunoContactDomain::getMaxMortarTieResidual(void) const
{
    double res = 0.0;
    for (std::map<NodeKey, MortarNormalState>::const_iterator it = theMortarNormalStates.begin();
         it != theMortarNormalStates.end(); ++it) {
        const MortarNormalState &st = it->second;
        if (!st.isTie || st.aGlobal <= 1e-300) continue;
        for (int d = 0; d < 3; d++) {
            double rbar = std::fabs(st.rtGlobal[d] / st.aGlobal);   // |r̄_I,d|; → 0 under the tie Uzawa
            if (rbar > res) res = rbar;
        }
    }
    return res;
}

void
LadrunoContactDomain::mortarNormalGCBegin(void)
{
    liveNodeKeys.clear();
    liveMortarPairKeys.clear();   // ADR-157
}

void
LadrunoContactDomain::mortarNormalGCMark(int contactTag, int slaveNodeTag)
{
    NodeKey k; k.c = contactTag; k.n = slaveNodeTag;
    liveNodeKeys.insert(k);
}

void
LadrunoContactDomain::mortarNormalGCEnd(void)
{
    // prune λ_N slots no live mortar pair referenced this handle() (the re-mesh leak class).
    for (std::map<NodeKey, MortarNormalState>::iterator it = theMortarNormalStates.begin();
         it != theMortarNormalStates.end(); ) {
        if (liveNodeKeys.find(it->first) == liveNodeKeys.end())
            theMortarNormalStates.erase(it++);
        else
            ++it;
    }
    liveNodeKeys.clear();
    // ADR-157 — prune friction slots no live frictional facet pair referenced this handle().
    for (std::map<MortarPairKey, MortarFrictionState>::iterator it = theMortarFrictionStates.begin();
         it != theMortarFrictionStates.end(); ) {
        if (liveMortarPairKeys.find(it->first) == liveMortarPairKeys.end())
            theMortarFrictionStates.erase(it++);
        else
            ++it;
    }
    liveMortarPairKeys.clear();
    // FE tags are reassigned each handle(), so the facet-contribution keys are NOT stable —
    // drop them all and zero the (transient) running gap sums on the survivors. The adapters
    // re-fill gtGlobal/aGlobal on the next getResidual sweep (delta from 0); only λ_N persists.
    theMortarFacetContribs.clear();
    for (std::map<NodeKey, MortarNormalState>::iterator it = theMortarNormalStates.begin();
         it != theMortarNormalStates.end(); ++it) {
        it->second.gtGlobal = 0.0;
        it->second.aGlobal = 0.0;
        it->second.epsN = 0.0;     // re-established (max over facets) on the next residual sweep
        // C4 — the transient tie accumulator is also re-filled each sweep (only lambdaTie persists).
        for (int d = 0; d < 3; d++) it->second.rtGlobal[d] = 0.0;
    }
}

// ===================================================== ADR-57 E2 edge-edge state
// canonical key: order each edge's two node tags so a facet edge shared by two facets (and a
// pair re-discovered with the endpoints swapped) maps to ONE slot (de-dup; never a lossy hash).
LadrunoContactDomain::EdgeEdgeState &
LadrunoContactDomain::getOrCreateEdgeEdgeState(int contactTag, int sNodeA, int sNodeB,
                                               int mNodeA, int mNodeB)
{
    EdgeKey k;
    k.c  = contactTag;
    k.sa = (sNodeA < sNodeB) ? sNodeA : sNodeB;
    k.sb = (sNodeA < sNodeB) ? sNodeB : sNodeA;
    k.ma = (mNodeA < mNodeB) ? mNodeA : mNodeB;
    k.mb = (mNodeA < mNodeB) ? mNodeB : mNodeA;
    // operator[] default-constructs a zeroed EdgeEdgeState (signN=0) when absent.
    return theEdgeEdgeStates[k];
}

void
LadrunoContactDomain::edgeGCBegin(void)
{
    liveEdgeKeys.clear();
}

void
LadrunoContactDomain::edgeGCMark(int contactTag, int sNodeA, int sNodeB, int mNodeA, int mNodeB)
{
    EdgeKey k;
    k.c  = contactTag;
    k.sa = (sNodeA < sNodeB) ? sNodeA : sNodeB;
    k.sb = (sNodeA < sNodeB) ? sNodeB : sNodeA;
    k.ma = (mNodeA < mNodeB) ? mNodeA : mNodeB;
    k.mb = (mNodeA < mNodeB) ? mNodeB : mNodeA;
    liveEdgeKeys.insert(k);
}

void
LadrunoContactDomain::edgeGCEnd(void)
{
    // prune edge-edge slots no live pair referenced this handle() (the re-mesh leak class).
    for (std::map<EdgeKey, EdgeEdgeState>::iterator it = theEdgeEdgeStates.begin();
         it != theEdgeEdgeStates.end(); ) {
        if (liveEdgeKeys.find(it->first) == liveEdgeKeys.end())
            theEdgeEdgeStates.erase(it++);
        else
            ++it;
    }
    liveEdgeKeys.clear();
    // E6 — drop the transient ALM Uzawa inputs on the survivors (gN_committed/εN are re-written each
    // getResidual when -edgeAlm is on; only signN + the friction slip persist). Mirrors
    // mortarNormalGCEnd zeroing gtGlobal/aGlobal so a re-paired slot's first commit cannot read a
    // stale gap/penalty from a prior epoch (the gate MAJOR-1 fix; λ_N persists — committed-only).
    for (std::map<EdgeKey, EdgeEdgeState>::iterator it = theEdgeEdgeStates.begin();
         it != theEdgeEdgeStates.end(); ++it) {
        it->second.gN_committed = 0.0;
        it->second.epsN = 0.0;
    }
}

// ADR-57 E6 — ‖gN‖_∞ over KKT-active edge-edge ALM pairs (the point-like getMaxMortarPenetration).
double
LadrunoContactDomain::getMaxEdgePenetration(void) const
{
    double pen = 0.0;
    for (std::map<EdgeKey, EdgeEdgeState>::const_iterator it = theEdgeEdgeStates.begin();
         it != theEdgeEdgeStates.end(); ++it) {
        const EdgeEdgeState &st = it->second;
        if (st.epsN <= 0.0) continue;                // not an ALM pair (-edgeAlm off ⇒ epsN never written)
        // KKT-active only: a pair held open (λ + εN·gN ≥ 0) is not a contact violation even if its raw
        // gN < 0 (clamped to zero pressure), mirroring getMaxMortarPenetration's active mask.
        if (st.lambdaN + st.epsN * st.gN_committed < 0.0 && -st.gN_committed > pen)
            pen = -st.gN_committed;
    }
    return pen;
}

void
LadrunoContactDomain::frictionGCBegin(void)
{
    liveKeys.clear();
    theNtsForce.clear();    // B3: drop last handle()'s NTS force snapshot (keys rebuilt this handle)
}

// B3 (P2b-2c) — NTS contact-force snapshot for the `ladrunoContactForce` query.
void
LadrunoContactDomain::setNtsForce(int contactTag, int slaveTag, int segIndex, double tn)
{
    PairKey k; k.c = contactTag; k.s = slaveTag; k.g = segIndex;
    theNtsForce[k] = tn;        // overwrite ⇒ holds the committed force after convergence
}

double
LadrunoContactDomain::getNtsForce(int slaveTag) const
{
    double f = 0.0;             // Σ over all (contactTag, slaveTag, segIndex) pairs of this node
    for (std::map<PairKey, double>::const_iterator it = theNtsForce.begin();
         it != theNtsForce.end(); ++it)
        if (it->first.s == slaveTag) f += it->second;
    return f;
}

// ADR-85 T1b -- the 2D concave-vertex pair's committed side sign (see the header:
// per-pairing-epoch, committed once at first capture, deliberately not
// double-buffered). PairKey's g slot carries the VERTEX NODE TAG here.
double
LadrunoContactDomain::getVtx2DSide(int contactTag, int slaveTag, int vtxNodeTag) const
{
    PairKey k; k.c = contactTag; k.s = slaveTag; k.g = vtxNodeTag;
    std::map<PairKey, double>::const_iterator it = theVtx2DSide.find(k);
    return (it != theVtx2DSide.end()) ? it->second : 0.0;
}

void
LadrunoContactDomain::setVtx2DSide(int contactTag, int slaveTag, int vtxNodeTag, double side)
{
    PairKey k; k.c = contactTag; k.s = slaveTag; k.g = vtxNodeTag;
    theVtx2DSide[k] = side;
}

void
LadrunoContactDomain::clearVtx2DSide(void)
{
    theVtx2DSide.clear();       // handle() = a re-pairing epoch: sides re-capture fresh
}

// B1 (P4) — assembled nodal-mass cache (the SOFT=1 gap-mode effective mass; see the header).
void
LadrunoContactDomain::clearNodalMass(void)
{
    theNodalMass.clear();
}

void
LadrunoContactDomain::setNodalMass(int nodeTag, const double m[3])
{
    NodeMass nm; for (int d = 0; d < 3; d++) nm.m[d] = m[d];
    theNodalMass[nodeTag] = nm;
}

bool
LadrunoContactDomain::getNodalMass(int nodeTag, double m[3]) const
{
    std::map<int, NodeMass>::const_iterator it = theNodalMass.find(nodeTag);
    if (it == theNodalMass.end()) return false;
    for (int d = 0; d < 3; d++) m[d] = it->second.m[d];
    return true;
}

void
LadrunoContactDomain::frictionGCMark(int contactTag, int slaveTag, int segIndex)
{
    PairKey k; k.c = contactTag; k.s = slaveTag; k.g = segIndex;
    liveKeys.insert(k);
}

void
LadrunoContactDomain::frictionGCEnd(void)
{
    // erase any slot whose key the current handle() did not mark live (a re-meshed
    // or re-paired analysis leaves them behind otherwise). Marking a not-yet-created
    // key is harmless; this only prunes EXISTING slots.
    for (std::map<PairKey, FrictionState>::iterator it = theFrictionStates.begin();
         it != theFrictionStates.end(); ) {
        if (liveKeys.find(it->first) == liveKeys.end())
            theFrictionStates.erase(it++);     // post-increment keeps the iterator valid
        else
            ++it;
    }
    liveKeys.clear();
}

int
LadrunoContactDomain::commit(bool augmenting, double stepSize)
{
    if (stepSize > 0.0)
        lastStepSize = stepSize;   // Ladruno: the soft step size of a committed-time integrator
    // P3: promote the trial plastic slip to committed for every friction slot. The
    // counter (kept from P1b) lets a test confirm the Domain::commit() hook fires.
    numCommits++;
    theNtsOwnerCommitted = theNtsOwnerTrial;   // #1227: promote the 3D NTS owner (tiebreak)
    for (std::map<PairKey, FrictionState>::iterator it = theFrictionStates.begin();
         it != theFrictionStates.end(); ++it) {
        FrictionState &st = it->second;
        for (int d = 0; d < 3; d++) {
            st.gpT[d] = st.gpTtrial[d];
            // contact-review P2 — commit the engagement origin (the C3.2 MAJOR-2 pattern,
            // back-ported from the mortar/edge lanes) so a later rejected step can revert it.
            st.gT0committed[d] = st.gT0[d];
        }
        st.engagedCommitted = st.engaged;
    }

    // C2.2 — ONE Uzawa augmentation per commit (the EmbeddedRebar::commitState precedent):
    // λ_I ← min(0, λ_I + epsN·ḡ_I), ḡ_I = g̃_I^global / a_I^global (the just-converged trial
    // gap, accumulated across facets by the adapters this step). Across load steps this
    // augments for free on stock Newton; a held-load `analyzeAugmented` proc re-commits at
    // zero increment to drive ‖ḡ‖→augTol within a step. λ_N is mutated ONLY here, so the
    // revertToLastCommit path leaves it untouched (the committed-only invariant).
    //
    // ADR-155 (N-2) -- the per-contact -augment mode gates the three MULTIPLIER updates (lambda_tie,
    // lambda_T, lambda_N) and NOTHING else: the slip / engagement promotion below always runs (that
    // is path state, not augmentation). AUG_NEVER suppresses them always; AUG_REQUEST suppresses them
    // outside a ladrunoBeginAugment/EndAugment bracket (augmenting == false), so a physical step is
    // pure penalty and the held-load analyze_augmented recipe still augments on request. No contact
    // opts in => noAug stays EMPTY => every lookup below is skipped => byte-identical to C2.2.
    std::set<int> noAug;
    for (size_t i = 0; i < theMortarContacts.size(); i++) {
        const MortarContact &mc = theMortarContacts[i];
        if (mc.augmentMode == AUG_NEVER || (mc.augmentMode == AUG_REQUEST && !augmenting))
            noAug.insert(mc.tag);
    }
    for (std::map<NodeKey, MortarNormalState>::iterator it = theMortarNormalStates.begin();
         it != theMortarNormalStates.end(); ++it) {
        MortarNormalState &st = it->second;
        const bool aug = noAug.empty() || noAug.find(it->first.c) == noAug.end();
        // C4 — mesh-tie Uzawa: λ_tie ← λ_tie + epsTie·(r_I/a_I), NO clamp (equality constraint).
        // r_I is the just-converged GLOBAL weighted relative displacement (order-independent, the
        // λ_N accumulator pattern). Drives ‖r‖ → 0 at FINITE epsTie (epsTie-INDEPENDENT bond — the
        // headline ALM win); the held-load `analyzeAugmented` proc augments it within a step. λ_tie
        // is mutated ONLY here ⇒ revertToLastCommit leaves it untouched (the committed-only invariant).
        // A tie slot has no normal KKT / friction state, so skip the rest of the loop body.
        if (st.isTie) {
            if (aug && st.aGlobal > 1e-300)
                for (int d = 0; d < 3; d++)
                    st.lambdaTie[d] += st.epsN * (st.rtGlobal[d] / st.aGlobal);
            continue;
        }
        // (the C3.1-C3.3 friction promotion moved to the per-facet-pair loop below — ADR-157)
        if (!aug || st.aGlobal <= 1e-300) continue;  // ADR-155 suppressed / unreferenced this step
        double gbar = st.gtGlobal / st.aGlobal;
        st.lambdaN = std::min(0.0, st.lambdaN + st.epsN * gbar);
    }

    // ADR-157 — mortar friction, per (slave node, facet pair). Capstone contract #1: every
    // path-state store is iterated here AND in revertToLastCommit (and cleared in revertToStart).
    for (std::map<MortarPairKey, MortarFrictionState>::iterator it = theMortarFrictionStates.begin();
         it != theMortarFrictionStates.end(); ++it) {
        MortarFrictionState &st = it->second;
        const bool aug = noAug.empty() || noAug.find(it->first.c) == noAug.end();   // ADR-155 gate
        // C3.1 — promote the trial tangential slip (penalty friction; the EmbeddedRebar/NTS
        // FrictionState precedent). Done for every slot regardless of normal activity.
        for (int d = 0; d < 3; d++) st.gpT[d] = st.gpTtrial[d];
        // C3.3 — one tangential Uzawa step per commit: λ_T ← the returned cone-capped traction
        // (= lambdaTtrial = −tFric, written by the adapter). Drives the stick elastic creep → 0
        // at finite epsT (the EmbeddedRebar precedent, the λ_N analogue). λ_T≡0 path is inert.
        if (aug)
            for (int d = 0; d < 3; d++) st.lambdaT[d] = st.lambdaTtrial[d];
        // C3.2 (MAJOR-2) — commit the engagement origin so a later rejected step can revert it.
        for (int d = 0; d < 3; d++) st.gT0committed[d] = st.gT0[d];
        st.engagedCommitted = st.engaged;
    }

    // ADR-57 E2/E3/E6 — edge-edge slots. The shipped commit loop iterates only friction + mortar slots,
    // so iterating theEdgeEdgeStates here is the EXPLICIT obligation on the edge-edge PR (capstone
    // contract #1, the same trap the mortar lane had — NOT inherited). Promote the body-fixed sign
    // committed double-buffer (E2 — so a later rejected step can revert the capture) + the friction
    // trial (E3). E6 — ONE Uzawa augmentation per commit (the MortarNormalState C2.2 precedent, point-
    // like ⇒ ONE scalar gN, no shared-node accumulator): λ_N ← min(0, λ_N + εN·gN_committed). The
    // adapter writes gN_committed + εN ONLY when -edgeAlm is on; with ALM off both stay 0 ⇒ the update
    // is min(0, λ_N) and λ_N never leaves 0 ⇒ byte-identical to the E2 penalty path. λ_N is mutated
    // ONLY here ⇒ revertToLastCommit leaves it untouched (the committed-only invariant).
    for (std::map<EdgeKey, EdgeEdgeState>::iterator it = theEdgeEdgeStates.begin();
         it != theEdgeEdgeStates.end(); ++it) {
        EdgeEdgeState &st = it->second;
        st.signNcommitted = st.signN;                // body-fixed sign capture (E2)
        for (int d = 0; d < 3; d++) {                // friction (E3)
            st.gpT[d] = st.gpTtrial[d];
            st.gT0committed[d] = st.gT0[d];
        }
        st.engagedCommitted = st.engaged;
        // ADR-155: the E6 edge-edge Uzawa is an augmentation too, so the contact's -augment mode gates
        // it exactly like the mortar multipliers above (EdgeKey carries the contact tag). noAug empty
        // (no contact opted in) => the lookup is skipped => byte-identical.
        if (noAug.empty() || noAug.find(it->first.c) == noAug.end())
            st.lambdaN = std::min(0.0, st.lambdaN + st.epsN * st.gN_committed);   // E6 one-scalar Uzawa
    }
    return 0;
}

// #1227 -- the 3D NTS owner store (see the header). -1 = no owner recorded.
int
LadrunoContactDomain::getNtsOwnerCommitted(int contactTag, int slaveTag) const
{
    std::map<std::pair<int,int>, int>::const_iterator it =
        theNtsOwnerCommitted.find(std::make_pair(contactTag, slaveTag));
    return (it != theNtsOwnerCommitted.end()) ? it->second : -1;
}

int
LadrunoContactDomain::getNtsOwnerTrial(int contactTag, int slaveTag) const
{
    std::map<std::pair<int,int>, int>::const_iterator it =
        theNtsOwnerTrial.find(std::make_pair(contactTag, slaveTag));
    return (it != theNtsOwnerTrial.end()) ? it->second : -1;
}

void
LadrunoContactDomain::setNtsOwnerTrial(int contactTag, int slaveTag, int segIndex)
{
    theNtsOwnerTrial[std::make_pair(contactTag, slaveTag)] = segIndex;
}

int
LadrunoContactDomain::revertToLastCommit(void)
{
    // P3: drop the trial back to the last committed plastic slip (a failed implicit
    // step, or a Python adaptive-step retry that calls Domain::revertToLastCommit()).
    numReverts++;
    theNtsOwnerTrial = theNtsOwnerCommitted;   // #1227: a rejected step's owner never latches
    for (std::map<PairKey, FrictionState>::iterator it = theFrictionStates.begin();
         it != theFrictionStates.end(); ++it) {
        FrictionState &st = it->second;
        for (int d = 0; d < 3; d++) {
            st.gpTtrial[d] = st.gpT[d];
            // contact-review P2 — restore the engagement origin from the committed copy so a
            // rejected implicit step does not latch gT0/engaged captured at the rejected
            // config (the C3.2 MAJOR-2 pattern the mortar/edge lanes already ship).
            st.gT0[d] = st.gT0committed[d];
        }
        st.engaged = st.engagedCommitted;
    }
    // C3.1 — mortar friction: drop the trial slip back to committed (λ_N is committed-only ⇒
    // untouched on revert, the C2.2 invariant; only the friction trial needs reverting).
    // C3.2 (MAJOR-2) — also restore the engagement origin gT0/engaged from the committed copy, so
    // a rejected implicit step does not latch a stale origin captured at the rejected config.
    // ADR-157 — the friction state is per (slave node, facet pair) now.
    for (std::map<MortarPairKey, MortarFrictionState>::iterator it = theMortarFrictionStates.begin();
         it != theMortarFrictionStates.end(); ++it) {
        MortarFrictionState &st = it->second;
        for (int d = 0; d < 3; d++) {
            st.gpTtrial[d] = st.gpT[d];
            st.gT0[d] = st.gT0committed[d];
            st.lambdaTtrial[d] = st.lambdaT[d];        // C3.3 — drop the trial multiplier
        }
        st.engaged = st.engagedCommitted;
    }
    // ADR-57 E2 — edge-edge slots: restore the sign capture + the inert friction trial from the
    // committed double-buffer, so a rejected implicit step does not latch a sign/origin captured at
    // the rejected config (the C3.2 MAJOR-2 pattern). signN is mutated in getResidual (the capture),
    // so it MUST be revertible (unreachable under explicit CDL, live under implicit Newton).
    for (std::map<EdgeKey, EdgeEdgeState>::iterator it = theEdgeEdgeStates.begin();
         it != theEdgeEdgeStates.end(); ++it) {
        EdgeEdgeState &st = it->second;
        st.signN = st.signNcommitted;
        for (int d = 0; d < 3; d++) {
            st.gpTtrial[d] = st.gpT[d];
            st.gT0[d] = st.gT0committed[d];
        }
        st.engaged = st.engagedCommitted;
    }
    return 0;
}

int
LadrunoContactDomain::revertToStart(void)
{
    // contact-review P2 (2026-07) — Domain::revertToStart (ops.reset) rewinds every node and
    // element to the pristine t=0 state, but until this hook the contact engine's path state
    // SURVIVED it: a re-run after reset started with the previous run's committed friction
    // slip gpT (⇒ a large spurious stick force at first contact), stale engagement origins,
    // Uzawa multipliers λ_N/λ_T/λ_tie at their last converged values, and body-fixed edge
    // signs. Drop ALL of it — every slot is lazily recreated ZEROED at the next handle()/
    // getResidual (exactly the state of a genuinely fresh run), so clear() is the total,
    // by-construction-pristine reset. The definitions (surfaces/contacts) are untouched.
    theFrictionStates.clear();
    theMortarNormalStates.clear();
    theMortarFrictionStates.clear();    // ADR-157 per-facet-pair mortar friction state
    theEdgeEdgeStates.clear();
    theMortarFacetContribs.clear();
    theNtsForce.clear();                // B3 force snapshots (side-channel, re-written per step)
    theVtx2DSide.clear();               // ADR-85 T1b vertex side signs (re-captured on a fresh run)
    theNtsOwnerTrial.clear();           // #1227 3D NTS owners (re-resolved on a fresh run)
    theNtsOwnerCommitted.clear();
    theNodalMass.clear();               // B1 assembled-mass cache (rebuilt when soft contacts exist)
    lastStepSize = 0.0;                 // Ladruno: no committed step after a reset
    // ADR-60 re-emit: drop anchors + membership fingerprints + the persistent Trigger —
    // the handler re-registers everything at the next handle() (one conservative
    // recompute, the Q-RESTART posture; hysteresis/cadence restart from scratch at t=0).
    theReemit.clear();
    theReemitFp.clear();
    theReemitTrig.clear();
    // theNormalFields is deliberately KEPT (σ/sharedEdge are topological; the frozen global
    // sign is a reference-geometry datum voted on REFERENCE coords — re-deriving it would
    // produce the identical value, so keeping it is both cheaper and byte-equivalent).
    return 0;
}

// ---------------------------------------------------------------------------
// ADR-78 removal lane — see LadrunoContactDomain.h for why this is not a
// regression of P1's fail-loud rule.
// ---------------------------------------------------------------------------
int
LadrunoContactDomain::pruneRemovedNodes(Domain *dom)
{
    if (dom == 0)
        return 0;

    // 1. drop nodes the analysis removed, keeping facets whole
    for (size_t i = 0; i < theSurfaces.size(); i++) {
        LadrunoContactSurface *s = theSurfaces[i];
        if (s == 0)
            continue;
        int before = s->getNodeTags().Size();
        int dropped = s->pruneMissingNodes(dom);
        if (dropped > 0) {
            opserr << "LadrunoContactDomain: contactSurface " << s->getTag()
                   << " lost " << dropped << " of " << before
                   << " node entries removed by the analysis (ADR-78 removal lane); "
                   << s->getNodeTags().Size() << " remain\n";
        }
    }

    // 2. retire any interaction left without a usable surface
    int retiredNow = 0;
    // one lambda-free helper inlined three times: the three lanes store their
    // surface tags in differently-named fields, so a loop would need a variant.
    for (size_t i = 0; i < theContacts.size(); i++) {
        Contact &c = theContacts[i];
        if (c.retired)
            continue;
        LadrunoContactSurface *ms = getSurface(c.masterSurfTag);
        LadrunoContactSurface *ss = getSurface(c.slaveSurfTag);
        if (ms == 0 || ss == 0 ||
            ms->getNodeTags().Size() == 0 || ss->getNodeTags().Size() == 0) {
            c.retired = true;
            retiredNow++;
            opserr << "LadrunoContactDomain: RETIRING contact " << c.tag
                   << " -- the analysis removed every node of its master or slave "
                      "surface, so the interaction no longer has a body to act on "
                      "(ADR-78 removal lane). The run continues WITHOUT it.\n";
        }
    }
    for (size_t i = 0; i < theMortarContacts.size(); i++) {
        MortarContact &m = theMortarContacts[i];
        if (m.retired)
            continue;
        LadrunoContactSurface *ms = getSurface(m.masterSurfTag);
        LadrunoContactSurface *ss = getSurface(m.slaveSurfTag);
        if (ms == 0 || ss == 0 ||
            ms->getNodeTags().Size() == 0 || ss->getNodeTags().Size() == 0) {
            m.retired = true;
            retiredNow++;
            opserr << "LadrunoContactDomain: RETIRING mortar contact " << m.tag
                   << " -- the analysis removed every node of its master or slave "
                      "surface (ADR-78 removal lane). The run continues WITHOUT it.\n";
        }
    }
    for (size_t i = 0; i < theRigidPlanes.size(); i++) {
        RigidPlane &r = theRigidPlanes[i];
        if (r.retired)
            continue;
        LadrunoContactSurface *ss = getSurface(r.slaveSurfTag);
        if (ss == 0 || ss->getNodeTags().Size() == 0) {
            r.retired = true;
            retiredNow++;
            opserr << "LadrunoContactDomain: RETIRING contactPlane " << r.tag
                   << " -- the analysis removed every node of its slave surface "
                      "(ADR-78 removal lane). The run continues WITHOUT it.\n";
        }
    }
    return retiredNow;
}
