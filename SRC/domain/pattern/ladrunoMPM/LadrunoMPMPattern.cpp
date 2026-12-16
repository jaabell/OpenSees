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

// Authors: Nicolas Mora Bowen, Guppi (Ladruno)
// Created: 11/2026
//
// LadrunoMPMPattern — see the header for the design (WP-232, ADR 232 §5.2).

#include "LadrunoMPMPattern.h"

#include <Domain.h>
#include <Node.h>
#include <NodeIter.h>
#include <SP_Constraint.h>
#include <SP_ConstraintIter.h>
#include <LoadPatternIter.h>
#include <NDMaterial.h>
#include <LadrunoJ2.h>
#include <LadrunoSANISAND.h>         // WP-232k: admission (D2), the stage guard (D10)
#include <LadrunoHS.h>               // WP-232k: admission (D3, D6)
#include <TimeSeries.h>
#include <Vector.h>
#include <Matrix.h>
#include <Parameter.h>
#include <Information.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <ID.h>
#include <classTags.h>
#include <elementAPI.h>
#include <OPS_Globals.h>
#include <OPS_Stream.h>
#include <Ladruno_mutation.h>
#include <LadrunoMaterialStatus.h>
#include <DirectIntegrationAnalysis.h>
#include <TransientIntegrator.h>
#include <Newmark.h>
#include <profiler/ProfilerMacros.h>
#include <LadrunoThreads.h>         // WP-253: mode F threads (ladruno_loopThreads, ladruno_parallelFor)

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstring>              // WP-282 (G04): std::strcmp in setParameter
#include <filesystem>
#include <optional>             // WP-253: the phase timer
#include <set>
#include <utility>

// The core mirrors the mutation mode codes so it can stay OpenSees-free.
static_assert(ladruno_mpm::MUT_ZERO == LADRUNO_MUT_ZERO, "MPM mutation code ZERO drifted");
static_assert(ladruno_mpm::MUT_SCALE == LADRUNO_MUT_SCALE, "MPM mutation code SCALE drifted");
static_assert(ladruno_mpm::MUT_IDENT == LADRUNO_MUT_IDENT, "MPM mutation code IDENT drifted");   // WP-232l T11
// WP-232m (C10): the contact mutants
static_assert(ladruno_mpm::MUT_C_NOAPPROACH == LADRUNO_MUT_NOAPPROACH, "MPM mutation code NOAPPROACH drifted");
static_assert(ladruno_mpm::MUT_C_NORMALFLIP == LADRUNO_MUT_NORMALFLIP, "MPM mutation code NORMALFLIP drifted");
static_assert(ladruno_mpm::MUT_C_NOFRICTION == LADRUNO_MUT_NOFRICTION, "MPM mutation code NOFRICTION drifted");
// WP-301 (G1m): the restart mutants
static_assert(ladruno_mpm::MUT_R_FRESH == LADRUNO_MUT_RSTFRESH, "MPM mutation code RSTFRESH drifted");
static_assert(ladruno_mpm::MUT_R_NOTALLY == LADRUNO_MUT_RSTNOTALLY, "MPM mutation code RSTNOTALLY drifted");
static_assert(ladruno_mpm::MUT_R_NOROWS == LADRUNO_MUT_RSTNOROWS, "MPM mutation code RSTNOROWS drifted");
static_assert(ladruno_mpm::MUT_R_NOMF == LADRUNO_MUT_RSTNOMF, "MPM mutation code RSTNOMF drifted");   // WP-303
// WP-306 (H5): the gridvel and restore-warning mutants
static_assert(ladruno_mpm::MUT_GV_STARTLESS == LADRUNO_MUT_GVSTARTLESS, "MPM mutation code GVSTARTLESS drifted");
static_assert(ladruno_mpm::MUT_R_SILENT == LADRUNO_MUT_RSTSILENT, "MPM mutation code RSTSILENT drifted");

// ---------------------------------------------------------------------------
//  The material seam: one owned NDMaterial copy per particle
// ---------------------------------------------------------------------------
class LadrunoMPMPattern::Mats : public ladruno_mpm::MaterialPoints
{
 public:
  Mats(std::vector<NDMaterial *> &m) : mats(m), eps3(3), eps6(6), idleTmr(nullptr), matTmr(&idleTmr) {}

  // WP-232g (M0b): the material update's share of a mode-F step. The core
  // (LadrunoMPMCore.h) stays OpenSees-free and interleaves the material call with
  // the kinematics in one particle loop, so the share is measured here, per call:
  // each setTrialStrain and commitState runs under an ElemScope that folds its wall
  // into the deep scope "mpm.f.material" (the host's, around eng.advance), bucketed
  // by the material's class tag (elem_by_type). Inert -- no clock read -- unless the
  // profiler runs with -deep; the loop is serial (v1), so no worker-thread tree.
  void setTimer(ops_profiler::ScopedTimerOpt *t) { matTmr = (t != 0) ? t : &idleTmr; }

  int setTrialStrain(int p, const double *e, double *s) override
  {
    if (ladruno_inThreadedRegion()) return setTrialStrainThreaded(p, e, s);   // WP-253
    NDMaterial *mat = mats[p];
    OPS_PROFILE_ELEMPTR_SCOPE((*matTmr), mat);   // WP-232g
    const int nv = mat->getOrder();
    Vector &eps = (nv == 6) ? eps6 : eps3;
    for (int k = 0; k < nv; k++) eps(k) = e[k];
    int res = mat->setTrialStrain(eps);
    if (debugFails(failTrial, p)) res = -1;        // WP-253 test hook (`mpm debug failTrial`)
    if (res < 0 && trialFail < 0) trialFail = p;   // WP-232k (D14): named by the host
    const Vector &sig = mat->getStress();
    for (int k = 0; k < nv; k++) s[k] = sig(k);
    return (res < 0) ? -1 : 0;
  }
  int commitState(int p) override
  {
    if (ladruno_inThreadedRegion()) return commitStateThreaded(p);            // WP-253
    OPS_PROFILE_ELEMPTR_SCOPE((*matTmr), mats[p]);   // WP-232g
    // WP-232k (D13): the commit loop is serial, so the first particle whose commit
    // raised the WP-99 count is the first refusing one -- named in the abort message.
    const int before = ladrunoPendingCommitRefusals();
    const int r = mats[p]->commitState();
    if (debugFails(failCommit, p)) ladrunoNoteCommitRefusal();   // WP-253 test hook
    if (firstRefuser < 0 && ladrunoPendingCommitRefusals() > before) firstRefuser = p;
    return r;
  }
  int revertToLastCommit(int p) override { return mats[p]->revertToLastCommit(); }
  int pendingRefusals() override
  {
    int n = ladrunoPendingCommitRefusals();
    if (n > 0) ladrunoClearCommitRefusals();
    n += injected;            // `mpm debug injectRefusal`: one refusal, at this commit
    injected = 0;
    return n;
  }
  int injected = 0;
  int firstRefuser = -1;      // WP-232k (D13): this commit's first refusing particle, or -1
  int trialFail = -1;         // WP-232k (D14): this step's first trial refusal, or -1
  void clearRefusals() override { ladrunoClearCommitRefusals(); firstRefuser = -1; }
  // The INITIAL (elastic) tangent bounds the wave speed (interface Amendment 6,
  // review F6): a softened current tangent (DruckerPrager's apex mCep =
  // 1e-3 mCe) would overestimate the stable Δt by up to 31x.
  double normalModulus(int p) override
  {
    if (ladruno_inThreadedRegion()) ops_TheActiveElement = 0;   // WP-253: W9 on a worker
    const Matrix &D = mats[p]->getInitialTangent();
    const int nNormal = (D.noRows() == 6) ? 3 : 2;
    double M = 0.0;
    for (int i = 0; i < nNormal; i++) M = std::max(M, D(i, i));
    return M;
  }
  // Ladruno WP-298: exact diagonal entries of initial elastic tangent
  void elasticDiagonalModuli(int p, double Cdiag[6]) override
  {
    if (ladruno_inThreadedRegion()) ops_TheActiveElement = 0;   // WP-253 W9
    const Matrix &D = mats[p]->getInitialTangent();
    const int nr = D.noRows();
    for (int i = 0; i < 6; i++) Cdiag[i] = (i < nr) ? std::max(0.0, D(i, i)) : 0.0;
  }
  // Ladruno WP-298: full row-major nv x nv tangents for consistent matrix-free J*v
  // and O(P) d x d nodal block-Jacobi preconditioner.
  bool getTangent(int p, double *Dmat) const override
  {
    if (ladruno_inThreadedRegion()) ops_TheActiveElement = 0;   // WP-253 W9
    const Matrix &D = mats[p]->getTangent();
    const int nv = D.noRows();
    if (nv != 3 && nv != 6) return false;
    for (int r = 0; r < nv; r++)
      for (int c = 0; c < nv; c++) Dmat[nv * r + c] = D(r, c);
    return true;
  }
  bool getInitialTangent(int p, double *D0) const override
  {
    if (ladruno_inThreadedRegion()) ops_TheActiveElement = 0;   // WP-253 W9
    const Matrix &D = mats[p]->getInitialTangent();
    const int nv = D.noRows();
    if (nv != 3 && nv != 6) return false;
    for (int r = 0; r < nv; r++)
      for (int c = 0; c < nv; c++) D0[nv * r + c] = D(r, c);
    return true;
  }
  // Ladruno R2-8: reuse the fork's WP-107 / WP-192 / WP-253 material allowlist contract
  // (Update = setTrialStrain, Form = getStress/getTangent/getInitialTangent/commitState).
  bool threadSafe() const override
  {
    if (mats.empty()) return false;
    for (size_t p = 0; p < mats.size(); p++)
      if (mats[p] == 0 || !mats[p]->ladrunoThreadSafeUpdate() || !mats[p]->ladrunoThreadSafeForm())
        return false;
    return true;
  }

  // ---- WP-253: the calls the threaded mode-F step makes on worker threads -----------------
  // Reached only when every particle material answers ladrunoThreadSafeUpdate() AND
  // ladrunoThreadSafeForm() (the host's matThreaded check): setTrialStrain is the Update
  // contract; getStress, commitState and getInitialTangent are the Form contract (Material.h,
  // WP-107 / WP-192). Nothing shared is written here: the strain goes through a stack buffer
  // (eps3 / eps6 are one pair for the whole host), the D14 / D13 names and the profiler walls
  // are kept per particle and folded by afterParallel() on the calling thread, and
  // ops_TheActiveElement (thread_local) is set to 0 on the worker (W9).
  void prepareParallel(int N)
  {
    pw.assign((size_t)N, 0);
    refused.assign((size_t)N, 0);
  }
  void afterParallel() override
  {
#ifndef OPS_PROFILE_DISABLE
    if (matTmr->engaged() && anyWall.load(std::memory_order_relaxed)) {
      // the deep scope's elem_by_type rows: one count per call, as the serial ElemScope; the
      // walls are summed THREAD time (each call timed on its own thread), not wall time
      for (size_t p = 0; p < pw.size(); p++)
        if (pw[p] != 0) {
          const int tag = mats[p]->getClassTag();
          matTmr->addElem(tag, pw[p], ops_profiler::isForceBasedClassTag(tag));
          pw[p] = 0;
        }
    }
#endif
    anyWall.store(false, std::memory_order_relaxed);
    if (ladrunoPendingCommitRefusals() > 0)            // D13 under threads: the lowest refuser
      for (size_t p = 0; p < refused.size(); p++)
        if (refused[p]) {
          if (firstRefuser < 0 || (int)p < firstRefuser) firstRefuser = (int)p;
          refused[p] = 0;
        }
  }

 private:
  int setTrialStrainThreaded(int p, const double *e, double *s)
  {
    ops_TheActiveElement = 0;
    NDMaterial *mat = mats[p];
    const bool timed = matTmr->engaged() && p < (int)pw.size();
    const int64_t t0 = timed ? ::PerfClock::wall_ns() : 0;
    const int nv = mat->getOrder();
    double buf[6];
    for (int k = 0; k < nv; k++) buf[k] = e[k];
    Vector eps(buf, nv);
    int res = mat->setTrialStrain(eps);
    if (debugFails(failTrial, p)) res = -1;        // WP-253 test hook
    const Vector &sig = mat->getStress();
    for (int k = 0; k < nv; k++) s[k] = sig(k);
    if (timed) addWall(p, t0);
    return (res < 0) ? -1 : 0;
  }
  int commitStateThreaded(int p)
  {
    ops_TheActiveElement = 0;
    const bool timed = matTmr->engaged() && p < (int)pw.size();
    const int64_t t0 = timed ? ::PerfClock::wall_ns() : 0;
    // this thread's own tally (LadrunoMaterialStatus.h, WP-253): the process-wide count is
    // shared by every thread, so only the per-thread one says THIS commit refused
    const int before = ladrunoThreadCommitRefusals();
    const int r = mats[p]->commitState();
    if (debugFails(failCommit, p)) ladrunoNoteCommitRefusal();   // WP-253 test hook
    if (ladrunoThreadCommitRefusals() > before && p < (int)refused.size()) refused[p] = 1;
    if (timed) addWall(p, t0);
    return r;
  }
  void addWall(int p, int64_t t0)
  {
    const int64_t t1 = ::PerfClock::wall_ns();
    pw[p] += (t1 >= t0) ? (uint64_t)(t1 - t0) : 0;
    anyWall.store(true, std::memory_order_relaxed);
  }

  std::vector<NDMaterial *> &mats;
  Vector eps3, eps6;
  ops_profiler::ScopedTimerOpt idleTmr;      // WP-232g: never engaged (a null name)
  ops_profiler::ScopedTimerOpt *matTmr;      // WP-232g: idleTmr, or the host's deep scope
  std::vector<uint64_t> pw;                  // WP-253: per particle, this loop's material wall
  std::vector<char>     refused;             // WP-253: per particle, refused at this commit
 public:
  // WP-253 test hooks (`mpm debug failTrial | failCommit`): per particle index, 1 = fail
  std::vector<char>     failTrial, failCommit;
 private:
  static bool debugFails(const std::vector<char> &f, int p)
  {
    return !f.empty() && p < (int)f.size() && f[p] != 0;
  }
  std::atomic<bool>     anyWall{false};      // WP-253: some pw[] is nonzero
};

#ifndef OPS_PROFILE_DISABLE
// ---------------------------------------------------------------------------
// WP-253 (253_mpm_performance.md §2): the core's phase hook (ladruno_mpm::PhaseHook)
// implemented with the profiler. Installed only while the coarse profiler is on, around
// eng.advance, so each phase is a coarse scope opened under the cursor the host left at
// `mpm.advance` (with -deep on, under the deep `mpm.f.material`, which spans the advance).
// One phase is open at a time (PhaseRun), opened and closed on the calling thread.
// ---------------------------------------------------------------------------
namespace {
struct MPMPhaseTimer {
  std::optional<ops_profiler::ScopedTimer> open;
  static void enter(int ph, void *ctx)
  {
    static_cast<MPMPhaseTimer *>(ctx)->open.emplace(ladruno_mpm::phaseName(ph));
  }
  static void leave(int, void *ctx) { static_cast<MPMPhaseTimer *>(ctx)->open.reset(); }
};
}
#endif

// ---------------------------------------------------------------------------
LadrunoMPMPattern::LadrunoMPMPattern(int tag)
  : LoadPattern(tag, PATTERN_TAG_LadrunoMPM), adapter(0), series(0), lambda(1.0),
    inStep(false), stepped(false), nextLatticeId(0), haveSnapshot(false),
    epoch(0), writer(0), thickness(1.0), thicknessFixed(false),
    unitL("unspecified"), unitF("unspecified"), unitT("unspecified"), unitsFromFile(false),
    stepsSinceOutput(0), nextOutputTime(0.0), aborted(false),
    theMode(MODE_EXPLICIT), masscutUser(false), ghostGamma(EMPTY_RENORMALIZE), cutFactor(2.0), maxCutCount(4),
    rayAlphaM(0.0), rayBetaK(0.0), link(std::make_shared<LadrunoMPMHostLink>()), basesSet(false),
    nodeBase(1), nextNodeTag(1), eleBase(1), hostPayloadDbTag(0), elementsRestored(false),
    stepT0(0.0), failNow(0), failAfterTrial(false), armedWindow(false), failStep(0), failAttempts(0), reseedMode(0), armedCount(0),
    committedCount(0), g2pRan(false), g2pSkipped(false), nG2P(0), nAccepted(0), nRetries(0),
    nDomainChanges(0), nConnChanges(0), epochSteps(0)
{
  adapter = new Mats(mats);
  link->host = this;
}

LadrunoMPMPattern::LadrunoMPMPattern()
  : LoadPattern(0, PATTERN_TAG_LadrunoMPM), adapter(0), series(0), lambda(1.0),
    inStep(false), stepped(false), nextLatticeId(0), haveSnapshot(false),
    epoch(0), writer(0), thickness(1.0), thicknessFixed(false),
    unitL("unspecified"), unitF("unspecified"), unitT("unspecified"), unitsFromFile(false),
    stepsSinceOutput(0), nextOutputTime(0.0), aborted(false),
    theMode(MODE_EXPLICIT), masscutUser(false), ghostGamma(EMPTY_RENORMALIZE), cutFactor(2.0), maxCutCount(4),
    rayAlphaM(0.0), rayBetaK(0.0), link(std::make_shared<LadrunoMPMHostLink>()), basesSet(false),
    nodeBase(1), nextNodeTag(1), eleBase(1), hostPayloadDbTag(0), elementsRestored(false),
    stepT0(0.0), failNow(0), failAfterTrial(false), armedWindow(false), failStep(0), failAttempts(0), reseedMode(0), armedCount(0),
    committedCount(0), g2pRan(false), g2pSkipped(false), nG2P(0), nAccepted(0), nRetries(0),
    nDomainChanges(0), nConnChanges(0), epochSteps(0)
{
  adapter = new Mats(mats);
  link->host = this;
}

LadrunoMPMPattern::~LadrunoMPMPattern()
{
  closeOutput();
  detachParameters();    // review F2: no Parameter may keep a pointer into our materials
  // Mode A: `remove loadPattern` takes the elements and grid nodes with it (their
  // materials come back first). Under `wipe` the Domain already deleted them --
  // each element told us (mpmElementGone) -- and every lookup misses. A restored
  // host relinks first, so its elements leave the Domain before their nodes do.
  if (elementsRestored) {
    std::string err;
    relinkElements(err);
  }
  teardownModeA();
  link->host = 0;        // an element that outlives us is an orphan, never a dangling caller
  for (size_t p = 0; p < mats.size(); p++)
    if (p >= matOwnedByEle.size() || !matOwnedByEle[p]) delete mats[p];
  delete adapter;
}

// Every Parameter that registered a particle material through this host is
// cleaned (Parameter::clean drops its object pointers), so a later
// `updateParameter` after `remove loadPattern` or `mpm reset` is a no-op instead
// of a use-after-free. A parameter the user already removed is skipped.
void
LadrunoMPMPattern::detachParameters(void)
{
  // Keyed by the Parameter object itself, not only its tag: a tag the user
  // freed and reused names an unrelated parameter, which is left alone.
  for (const ParamRef &r : paramRefs) {
    if (r.domain == 0) continue;
    Parameter *p = r.domain->getParameter(r.tag);
    if (p != 0 && p == r.param) p->clean();
  }
  paramRefs.clear();
  paramsToRebind.clear();      // already cleaned when a restore set them aside
}

// WP-301 round 5: a restore without `wipe` replaces the particle materials but keeps the host.
// Only the Parameters that point into the materials are cleaned; they are set aside with their
// argv and registered again with the restored materials (rebindParameters). The soil-stage
// registrations point at the host and stay as they are.
void
LadrunoMPMPattern::detachMaterialParameters(void)
{
  std::vector<ParamRef> keep;
  for (ParamRef &r : paramRefs) {
    if (r.host) { keep.push_back(r); continue; }
    if (r.domain == 0) continue;
    Parameter *p = r.domain->getParameter(r.tag);
    if (p != 0 && p == r.param) {
      p->clean();
      paramsToRebind.push_back(r);
    }
  }
  paramRefs.swap(keep);
}

void
LadrunoMPMPattern::rebindParameters(void)
{
  std::vector<int> lost;
  for (const ParamRef &r : paramsToRebind) {
    Parameter *p = r.domain != 0 ? r.domain->getParameter(r.tag) : 0;
    if (p == 0 || p != r.param) continue;          // removed by the user meanwhile
    std::vector<const char *> argv;
    for (const std::string &s : r.args) argv.push_back(s.c_str());
    int res = -1;
    for (NDMaterial *m : mats)
      if (m != 0 && m->setParameter(argv.data(), (int)argv.size(), *p) >= 0) res = 0;
    if (res >= 0) paramRefs.push_back(r);
    else lost.push_back(r.tag);
  }
  paramsToRebind.clear();
  if (!lost.empty()) {
    opserr << "WARNING LadrunoMPMPattern " << this->getTag() << " -- after the restore no particle"
              " material answers parameter";
    for (int t : lost) opserr << " " << t;
    opserr << ": `remove parameter <t>` and issue it again\n";
  }
}

void
LadrunoMPMPattern::nameBody(int body)
{
  if (bodyNames.count(body) == 0)
    bodyNames[body] = "body" + std::to_string(body);
}

// Step 2 of ADR §5.2: Domain::applyLoad(t + Δt) reaches here. Inert outside
// `mpm analyze` (the FE analyses of the same Domain never see the engine).
void
LadrunoMPMPattern::applyLoad(double pseudoTime)
{
  if (!inStep) return;
  if (isConstant != 0)                  // `loadConst` freezes the factor, as for any pattern
    lambda = (series != 0) ? series->getFactor(pseudoTime) : 1.0;
  // Mode A: a prescribed-velocity grid condition prescribes du = v (t - t0) on
  // the reset grid (interface section 5): valueC = (t - t0) v through applyConstraint.
  if (theMode != MODE_EXPLICIT) {
    SP_ConstraintIter &it = this->getSPs();
    SP_Constraint *sp;
    while ((sp = it()) != 0)
      if (!sp->isHomogeneous()) sp->applyConstraint(pseudoTime - stepT0);
    // WP-232l (P10, P10b): the plates' forces (positive F into the body) and the tractions'
    // nodal forces, x lambda; Domain::applyLoad zeroed every node's unbalance just before
    Domain *dom = this->getDomain();
    if (dom != 0) {
      for (int f = 0; f < 6; f++) {
        if (!eng.fc.plateOn[f] || plateTag[f] == 0) continue;
        Node *n = dom->getNode(plateTag[f]);
        if (n == 0) continue;
        Vector F(n->getNumberDOF());
        F(f / 2) = (f % 2) ? -eng.fc.plateF[f] : eng.fc.plateF[f];
        n->addUnbalancedLoad(F, lambda);
      }
      for (const auto &tl : tractionLoads) {
        Node *n = dom->getNode(tl.first);
        if (n == 0 || n->getNumberDOF() != (int)tl.second.size()) continue;
        Vector F(n->getNumberDOF());
        for (int a = 0; a < F.Size(); a++) F(a) = tl.second[a];
        n->addUnbalancedLoad(F, lambda);
      }
    }
  }
}

void
LadrunoMPMPattern::setTimeSeries(TimeSeries *theSeries)
{
  LoadPattern::setTimeSeries(theSeries);   // the base owns and deletes it
  series = theSeries;
}

double
LadrunoMPMPattern::getLoadFactor(void)
{
  return lambda;
}

// Database save / restore (WP-232f, interface §6; WP-301, interface §6.9). Mode A between
// `mpm analyze` calls, once the first mode-A step has made the particle elements (they carry
// the materials). Mode F between `mpm analyze` calls once particles exist, before the first step
// too (D5): its materials live in the host, not in Domain elements, so the host sends them
// itself (D1). The layout:
//   ID(8) hdr under this->getDbTag(): tag, isConstant, payload size, hostPayloadDbTag, series
//         class and dbTag, 232, N = the number of materials that follow (0 in mode A and in every
//         header written before WP-301, which therefore reads as mode A);
//   Vector payload (packState) under hostPayloadDbTag (LEGACY quirk "FileDatastore silently
//         CLOBBERS": a second dbTag, so no payload size can meet the 8-entry header);
//   mode F, N > 0: ID(2N) [classTag_p, dbTag_p] in particle order, also under hostPayloadDbTag --
//         an ID, so it is filed apart from the payload Vector (FileDatastore names its files by
//         type and size, `.IDs.` vs `.Vects.`) -- then each mats[p]->sendSelf on the material's
//         own dbTag, drawn once and kept with setDbTag so a second save reuses it. A null mats[p]
//         sends classTag -1 and nothing else;
//   the time series on its own kept dbTag.
// WP-303 (#1299): a matrix-free mode-A host (WP-298) never creates particle elements, so its
// materials live in the host as mode F's do: it sends them the same way (hostSendsMaterials), and
// saves before its first step too. Pack version 7 carries its solver flag and configuration.
int
LadrunoMPMPattern::sendSelf(int commitTag, Channel &theChannel)
{
  const bool modeF = hostSendsMaterials();          // WP-303: mode F or a matrix-free mode A
  if (useMatrixFree && !eles.empty()) {
    opserr << "ERROR LadrunoMPMPattern " << this->getTag() << " -- internal: a matrix-free host"
              " holds particle elements; database save refused\n";
    return -1;
  }
  if (!modeF && eles.empty() && eng.P.size() > 0) {
    opserr << "ERROR LadrunoMPMPattern " << this->getTag()
           << " -- database save in mode A needs the particle elements: save after the first"
              " `mpm analyze` step (interface §6). Mode F saves before its first step too.\n";
    return -1;
  }
  const int N = modeF ? eng.P.size() : 0;
  if (modeF && (int)mats.size() != N) {
    opserr << "ERROR LadrunoMPMPattern " << this->getTag() << " -- internal: " << (int)mats.size()
           << " particle materials for " << N << " particles; database save refused\n";
    return -1;
  }
  Vector payload;
  packState(payload);
  if (hostPayloadDbTag == 0) hostPayloadDbTag = theChannel.getDbTag();
  int seriesClass = -1, seriesDb = 0;
  if (series != 0) {
    seriesClass = series->getClassTag();
    seriesDb = series->getDbTag();
    if (seriesDb == 0) {
      seriesDb = theChannel.getDbTag();
      series->setDbTag(seriesDb);
    }
  }
  static ID hdr(8);
  hdr(0) = this->getTag();
  hdr(1) = isConstant;
  hdr(2) = payload.Size();
  hdr(3) = hostPayloadDbTag;
  hdr(4) = seriesClass;
  hdr(5) = seriesDb;
  hdr(6) = 232;
  hdr(7) = N;                          // WP-301 (D1): the materials that follow (0: mode A)
  if (theChannel.sendID(this->getDbTag(), commitTag, hdr) < 0 ||
      theChannel.sendVector(hostPayloadDbTag, commitTag, payload) < 0) {
    opserr << "ERROR LadrunoMPMPattern::sendSelf -- the channel failed\n";
    return -1;
  }
  if (N > 0) {                         // WP-301 (D1): mode F's particle materials
    ID mh(2 * N);
    for (int p = 0; p < N; p++) {
      NDMaterial *m = mats[p];
      if (m == 0) {
        mh(2 * p) = -1;
        mh(2 * p + 1) = 0;
        continue;
      }
      int db = m->getDbTag();
      if (db == 0) {
        db = theChannel.getDbTag();
        if (db != 0) m->setDbTag(db);
      }
      mh(2 * p) = m->getClassTag();
      mh(2 * p + 1) = db;
    }
    if (theChannel.sendID(hostPayloadDbTag, commitTag, mh) < 0) {
      opserr << "ERROR LadrunoMPMPattern::sendSelf -- the channel failed (the material headers)\n";
      return -1;
    }
    for (int p = 0; p < N; p++)
      if (mats[p] != 0 && mats[p]->sendSelf(commitTag, theChannel) < 0) {
        opserr << "ERROR LadrunoMPMPattern::sendSelf -- the material of particle id "
               << std::to_string((long long)eng.P.id[p]).c_str() << " failed to send itself\n";
        return -1;
      }
  }
  if (series != 0 && series->sendSelf(commitTag, theChannel) < 0) {
    opserr << "ERROR LadrunoMPMPattern::sendSelf -- the time series failed to send itself\n";
    return -1;
  }
  return 0;
}

// WP-301 (Round-1 Q1): a restore without `wipe` reaches the live host (Domain::recvSelf's
// unchanged-geometry branch calls recvSelf on the patterns it holds), and unpackState
// re-assigns `mats`: the materials this host owns (mode F, or mode A before its first step) are
// deleted first, and the Parameters that hold them are cleaned (detachParameters), as the
// destructor does. Materials owned by particle elements are the elements' (mode A).
int
LadrunoMPMPattern::releaseOwnMaterials(void)
{
  int own = 0;
  for (size_t p = 0; p < mats.size(); p++)
    if (mats[p] != 0 && (p >= matOwnedByEle.size() || !matOwnedByEle[p])) own++;
  if (own == 0) {
    // WP-301 (round 4): a failed restore's partial block holds only nulls: clear it, so the
    // size guards (analyze, materialsComplete) refuse instead of dereferencing a null.
    bool allOwn = true;
    for (size_t p = 0; p < matOwnedByEle.size(); p++)
      if (matOwnedByEle[p]) allOwn = false;
    if (allOwn) { mats.clear(); matOwnedByEle.clear(); }
    return 0;
  }
  detachMaterialParameters();          // WP-301 round 5: the stage registrations stay (host-bound)
  for (size_t p = 0; p < mats.size(); p++)
    if (p >= matOwnedByEle.size() || !matOwnedByEle[p]) delete mats[p];
  mats.clear();
  matOwnedByEle.clear();
  return own;
}

// WP-301 (round 4): mode F holds one material per particle; anything else (a failed restore
// released them) refuses the material-reading queries.
bool
LadrunoMPMPattern::materialsComplete(void) const
{
  if (!hostSendsMaterials()) return true;           // WP-303: a matrix-free host holds them too
  if ((int)mats.size() != eng.P.size()) return false;
  for (size_t p = 0; p < mats.size(); p++)
    if (mats[p] == 0) return false;
  return true;
}

// WP-301 round 5: a restore that fails BEFORE it writes anything leaves the host as it was; one
// that fails after (unpackState overwrites the particles before it reaches the contact rows, a
// material may fail to arrive) marks the host restore-refused: `mpm analyze`, `mpm reset` and
// `criticalTimeStep` then refuse, until a restore succeeds.
int
LadrunoMPMPattern::recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker)
{
  bool began = false;
  const int res = recvSelfBody(commitTag, theChannel, theBroker, began);
  if (res == 0)
    restoreRefusedFlag = false;
  else if (began) {
    restoreRefusedFlag = true;
    paramsToRebind.clear();       // cleaned already; the host is not usable until a restore succeeds
    opserr << "ERROR LadrunoMPMPattern " << this->getTag() << " -- the restore failed after it began"
              " to overwrite the host: mpm analyze, reset and criticalTimeStep refuse until a"
              " restore succeeds\n";
  }
  return res;
}

int
LadrunoMPMPattern::recvSelfBody(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker,
                                bool &began)
{
  static ID hdr(8);
  if (theChannel.recvID(this->getDbTag(), commitTag, hdr) < 0 || hdr(6) != 232) {
    opserr << "ERROR LadrunoMPMPattern::recvSelf -- failed to receive the header\n";
    return -1;
  }
  // WP-301 round 5: the payload is received and its version and mode checked BEFORE anything
  // of the live host is touched (a restore without `wipe` that is refused here changes nothing)
  Vector payload(hdr(2));
  if (theChannel.recvVector(hdr(3), commitTag, payload) < 0 || peekPack(payload) < 0) {
    opserr << "ERROR LadrunoMPMPattern::recvSelf -- the particle state could not be restored\n";
    return -1;
  }
  began = true;
  restoreReleased = releaseOwnMaterials();   // WP-301 (Q1): a restore without `wipe`
  restoreCount++;                            // WP-301 (round 4): restoreProbe
  this->setTag(hdr(0));
  isConstant = hdr(1);
  hostPayloadDbTag = hdr(3);
  if (unpackState(payload) < 0) {
    opserr << "ERROR LadrunoMPMPattern::recvSelf -- the particle state could not be restored\n";
    return -1;
  }
  // WP-301 (D1): the material block. hdr(7) is 0 for mode A and for every older header, so
  // the count must agree with the mode the payload names and with its particle count.
  const int nMat = hdr(7);
  const bool modeF = hostSendsMaterials();          // WP-303: mode F or a matrix-free mode A
  if (nMat != (modeF ? eng.P.size() : 0)) {
    opserr << "ERROR LadrunoMPMPattern::recvSelf -- corrupt restart record: the header announces "
           << nMat << " particle materials, the pack is mode "
           << (theMode == MODE_EXPLICIT ? "F" : (useMatrixFree ? "A (matrix-free)" : "A"))
           << " with " << eng.P.size() << " particles\n";
    return -1;
  }
  if (nMat > 0) {
    ID mh(2 * nMat);
    // WP-301 (round 4): every failure from here on releases the partial block, so `mats` is
    // empty and mpm analyze / criticalTimeStep refuse (size guard, materialsComplete) instead
    // of dereferencing a null. The headers' recv failed before any material existed.
    if (theChannel.recvID(hostPayloadDbTag, commitTag, mh) < 0) {
      opserr << "ERROR LadrunoMPMPattern::recvSelf -- failed to receive the material headers\n";
      return -1;
    }
    mats.assign(nMat, (NDMaterial *)0);
    matOwnedByEle.clear();             // the host owns them (the destructor deletes them)
    for (int p = 0; p < nMat; p++) {
      const int ct = mh(2 * p);
      if (ct == -1) {                  // WP-301 (round 4): mode F holds a material per particle
        opserr << "ERROR LadrunoMPMPattern::recvSelf -- corrupt restart record: particle id "
               << std::to_string((long long)eng.P.id[p]).c_str() << " has no material\n";
        releaseOwnMaterials();
        return -1;
      }
      NDMaterial *m = theBroker.getNewNDMaterial(ct);
      if (m == 0) {
        opserr << "ERROR LadrunoMPMPattern::recvSelf -- the broker has no NDMaterial " << ct << "\n";
        releaseOwnMaterials();
        return -1;
      }
      m->setDbTag(mh(2 * p + 1));
      if (m->recvSelf(commitTag, theChannel, theBroker) < 0) {
        delete m;
        opserr << "ERROR LadrunoMPMPattern::recvSelf -- the material of particle id "
               << std::to_string((long long)eng.P.id[p]).c_str() << " failed to receive itself\n";
        releaseOwnMaterials();
        return -1;
      }
      if (LADRUNO_MUTATE_MPM == ladruno_mpm::MUT_R_FRESH) m->revertToStart();   // WP-301 G1m (i)
      mats[p] = m;
    }
    // Round-1 Q1: ManzariDafalias::recvSelf sets SANISAND's class-wide stage flag from its own
    // record (ManzariDafalias.cpp:884), after unpackState re-asserted it: assert it again, last,
    // as mode A's order does (its elements are received before the load patterns).
    if (sanisandStage != 0) LadrunoSANISAND::ladrunoRestoreStageFlag(sanisandStage);
  }
  // WP-303 (G-MUT): RSTNOMF drops the restored solver record after a clean restore -- the
  // #1299 bug: the run resumes on the assembled solver with the default configuration
  if (LADRUNO_MUTATE_MPM == ladruno_mpm::MUT_R_NOMF) {
    useMatrixFree = false;
    mfCfg = ladruno_mpm::MFConfig();
  }
  rebindParameters();     // WP-301 round 5: the Parameters that held the replaced materials
  // a restore without `wipe`: the live host's caches of the last step are not the restored ones
  pencilDt = -1.0;
  pencilAge = 0;
  pencilCell.clear();
  lastGridP.clear();
  if (hdr(4) >= 0) {
    TimeSeries *ts = theBroker.getNewTimeSeries(hdr(4));
    if (ts == 0) {
      opserr << "ERROR LadrunoMPMPattern::recvSelf -- the broker has no time series " << hdr(4) << "\n";
      return -1;
    }
    ts->setDbTag(hdr(5));
    if (ts->recvSelf(commitTag, theChannel, theBroker) < 0) {
      delete ts;
      opserr << "ERROR LadrunoMPMPattern::recvSelf -- the time series failed to receive itself\n";
      return -1;
    }
    this->setTimeSeries(ts);
  }
  closeOutput();          // the writer is not restored: re-issue `mpm output` (D4, both modes)
  return 0;
}

void
LadrunoMPMPattern::Print(OPS_Stream &s, int)
{
  const ladruno_mpm::Grid &g = eng.grid;
  s << "LadrunoMPMPattern " << this->getTag() << " (explicit MPM, WP-232): ndm " << g.ndm
    << ", h " << g.h << ", cells";
  for (int d = 0; d < g.ndm; d++) s << " " << g.n[d];
  s << ", " << eng.P.size() << " particles, basis "
    << ladruno_mpm::basisName(eng.par.basis) << ", flip " << eng.par.flip
    << ", damping " << eng.par.damping << ", antiLocking "
    << (eng.par.antiLocking ? "fbar" : "off") << endln;
}

LoadPattern *
LadrunoMPMPattern::getCopy(void)
{
  opserr << "WARNING LadrunoMPMPattern::getCopy -- an MPM host cannot be copied\n";
  return 0;
}

// `parameter <t> loadPattern <tag> <args...>`: forwarded to every particle
// material that answers (W12). Each answering material registers itself with
// the Parameter, so `updateParameter` reaches it directly.
int
LadrunoMPMPattern::setParameter(const char **argv, int argc, Parameter &param)
{
  // WP-232k (D9 (b)): a soil stage name registers the HOST, whose updateParameter runs the
  // one stage walk (D7) with (int)theDouble -- both engines' `updateParameter` passes a
  // double (TclParameterCommands.cpp:327-334, OpenSeesParameterCommands.cpp:498-504), and
  // SANISAND's id 1 would read an indeterminate theInt (LadrunoSANISAND.cpp:5253-5257).
  int stageTag = 0;
  if (soilStageRequest(argv, argc, stageTag)) {
    // the user's Parameter lives in the Domain: recorded, so detachParameters can clean it
    paramRefs.push_back(ParamRef{this->getDomain(), param.getTag(), &param, true, {}});
    return param.addObject(stageRegId(stageTag, false), this);
  }
  // WP-282 (G04): LadrunoHS's runtime initial-stress tokens (K0y/K0z, initStress11..13) are refused
  // at particles like -sig0 (D6), with one warning for the host and before any particle answers.
  if (argc > 0 && argv[0] != 0) {
    const char *tok = (argc >= 3 && std::strcmp(argv[0], "material") == 0) ? argv[2] : argv[0];
    if (LadrunoHS::isInitialStressToken(tok)) {
      for (NDMaterial *m : mats) {
        if (m != 0 && isHSTag(m->getClassTag())) {
          opserr << "WARNING LadrunoMPMPattern " << this->getTag() << " -- LadrunoHS '" << tok
                 << "' refused at particles (WP-232k D6: stage 0 under gravity, then the flip, is "
                    "the geostatic route)\n";
          return -1;
        }
      }
    }
  }
  int res = -1;
  for (NDMaterial *m : mats)
    if (m->setParameter(argv, argc, param) >= 0) res = 0;
  if (res >= 0) {
    std::vector<std::string> args;                 // WP-301 round 5: kept for rebindParameters
    for (int i = 0; i < argc; i++) args.push_back(argv[i] != 0 ? argv[i] : "");
    paramRefs.push_back(ParamRef{this->getDomain(), param.getTag(), &param, false, args});
  }
  if (res < 0)
    opserr << "WARNING LadrunoMPMPattern " << this->getTag()
           << " -- no particle material answers parameter '" << (argc > 0 ? argv[0] : "") << "'\n";
  return res;
}

int
LadrunoMPMPattern::updateParameter(int parameterID, Information &info)
{
  pencilDt = -1.0;                 // WP-232l review of record: route S's cached pencil is stale
  // WP-232k (D9): a stage registration made by setParameter (double path) or handed over
  // by a particle element from MaterialStageParameter (int path, mpmStageParameter)
  const int k = parameterID - STAGE_PARAM_BASE;
  if (k >= 0 && k < (int)stageRegs.size()) {
    const StageReg &r = stageRegs[k];
    const int stage = r.intPath ? info.theInt : (int)info.theDouble;
    std::string err;
    if (this->stageWalk(r.matTag, stage, err) < 0) {
      opserr << "WARNING LadrunoMPMPattern " << this->getTag() << " -- stage " << stage
             << " of nDMaterial " << r.matTag << ": " << err.c_str() << "\n";
      return -1;
    }
    return 0;
  }
  return 0;
}

int
LadrunoMPMPattern::activateParameter(int)
{
  return 0;
}

// ---------------------------------------------------------------------------
//  Admission (ADR 232 §6, the materials table)
// ---------------------------------------------------------------------------
int
LadrunoMPMPattern::admitMaterial(int matTag, NDMaterial *&copy, bool &isElastic, std::string &err)
{
  copy = 0;
  NDMaterial *proto = OPS_getNDMaterial(matTag);
  if (proto == 0) {
    err = "no nDMaterial with tag " + std::to_string(matTag);
    return -1;
  }
  const int nd = eng.ndm();
  copy = proto->getCopy(nd == 3 ? "ThreeDimensional" : "PlaneStrain");
  if (copy == 0) {
    err = "nDMaterial " + std::to_string(matTag) + " has no " +
          (nd == 3 ? "ThreeDimensional" : "PlaneStrain") + " form";
    return -1;
  }
  const int ct = copy->getClassTag();
  const bool admitted = ct == ND_TAG_ElasticIsotropicPlaneStrain2d ||
                        ct == ND_TAG_ElasticIsotropicThreeDimensional ||
                        ct == ND_TAG_LadrunoJ2 ||
                        ct == ND_TAG_DruckerPrager3D || ct == ND_TAG_DruckerPragerPlaneStrain ||
                        isSoilTag(ct);                               // WP-232k (D1)
  if (!admitted) {
    err = "nDMaterial " + std::to_string(matTag) + " (class tag " + std::to_string(ct) +
          ") is not admitted at MPM particles. Admitted: ElasticIsotropic, LadrunoJ2"
          " (without -autoRegularization), DruckerPrager, LadrunoSANISAND and LadrunoHS"
          " (ADR 232 §6, WP-232k). Porous materials (PDMY, PIMY, FluidSolidPorous) are not"
          " admitted: two-phase particles take an effective-stress material and `mpm twoPhase`"
          " (WP-232l U1)";
    delete copy;
    copy = 0;
    return -1;
  }
  if (ct == ND_TAG_LadrunoJ2) {
    LadrunoJ2 *j2 = dynamic_cast<LadrunoJ2 *>(copy);
    if (j2 != 0 && j2->usesAutoRegularization()) {
      err = "LadrunoJ2 " + std::to_string(matTag) + " uses -autoRegularization, which reads"
            " an element length; v1 offers no length at particles (ADR 232 §6, W9)";
      delete copy;
      copy = 0;
      return -1;
    }
  }
  if (isSanisandTag(ct)) {
    // WP-232k (D2): schemes 1 (ModifiedEuler), 2 (BackwardEuler_CPPM) and 129 (SAS-ME),
    // each with its S1 leg; scheme 4 also carries function-scope statics (ManzariDafalias.h:219)
    LadrunoSANISAND *ss = static_cast<LadrunoSANISAND *>(copy);
    const int sc = ss->ladrunoIntegrationScheme();
    if (sc != 1 && sc != 2 && sc != 129) {
      err = "LadrunoSANISAND " + std::to_string(matTag) + " uses IntScheme " + std::to_string(sc) +
            ", not admitted at particles: 1 (ModifiedEuler), 2 (BackwardEuler_CPPM) and 129"
            " (SAS-ME) are (WP-232k D2)";
      delete copy;
      copy = 0;
      return -1;
    }
  }
  // AMEND A1 (232k): a particle added after its tag was walked to a non-zero stage would miss
  // the walk (SANISAND's Elastic2Plastic, HS's seeding at the walk) and the guard would not see it.
  if (isSanisandTag(ct) && sanisandStage != 0) {
    err = "LadrunoSANISAND particles cannot be added after `mpm stage` moved SANISAND to stage " +
          std::to_string(sanisandStage) + ": add all bodies before `mpm stage` (or `mpm reset`)";
    delete copy;
    copy = 0;
    return -1;
  }
  if (isHSTag(ct)) {
    const auto it = hsWalked.find(matTag);
    if (it != hsWalked.end() && it->second != 0) {
      err = "LadrunoHS " + std::to_string(matTag) + " particles cannot be added after `mpm stage`"
            " moved the tag to stage " + std::to_string(it->second) + ": add all bodies before"
            " `mpm stage` (or `mpm reset`)";
      delete copy;
      copy = 0;
      return -1;
    }
    LadrunoHS *hs = static_cast<LadrunoHS *>(copy);
    if (hs->hasInitialStress()) {
      // WP-232k (D6): mode F's first step reads the host's stress arrays, seeded from the
      // Q2 offset (zero for a soil particle), not from the material's own sigma_0.
      err = "LadrunoHS " + std::to_string(matTag) + " uses -sig0/-sig03: refused at particles"
            " (WP-232k K3/D6: stage 0 under gravity, then the flip, is the geostatic route)";
      delete copy;
      copy = 0;
      return -1;
    }
  }
  if (copy->getOrder() != eng.nv()) {
    err = "nDMaterial " + std::to_string(matTag) + " has strain order " +
          std::to_string(copy->getOrder()) + ", expected " + std::to_string(eng.nv());
    delete copy;
    copy = 0;
    return -1;
  }
  isElastic = (ct == ND_TAG_ElasticIsotropicPlaneStrain2d ||
               ct == ND_TAG_ElasticIsotropicThreeDimensional);
  return 0;
}

int
LadrunoMPMPattern::addParticle(int64_t id, int body, int matTag, double rho, double V0,
                               const double *x, const double *lp, const double *v,
                               const double *sig0, std::string &err)
{
  if (stepped) {
    err = "particles cannot be added after the first step: v1 fixes the particle set at the"
          " first `mpm analyze` (`mpm reset` returns to it)";
    return -1;
  }
  NDMaterial *copy = 0;
  bool isEl = false;
  if (admitMaterial(matTag, copy, isEl, err) < 0) return -1;
  bool hasS = false;
  if (sig0 != 0)
    for (int k = 0; k < eng.nv(); k++) hasS = hasS || sig0[k] != 0.0;
  if (hasS && !isEl) {
    err = "an initial stress on a non-elastic particle material is refused in v1 (interface Q2):"
          " the offset would bypass the yield check";
    delete copy;
    return -1;
  }
  if (eng.addParticle(id, body, matTag, rho, V0, x, lp, v, sig0, err) < 0) {
    delete copy;
    return -1;
  }
  mats.push_back(copy);
  elastic.push_back(isEl ? 1 : 0);
  if (id >= nextLatticeId) nextLatticeId = id + 1;
  nameBody(body);
  return 0;
}

int
LadrunoMPMPattern::seedBody(int shape, const double *geom, int ppc, int body, int matTag,
                            double rho, std::string &err)
{
  if (stepped) {
    err = "bodies cannot be added after the first step";
    return -1;
  }
  NDMaterial *probe = 0;
  bool isEl = false;
  if (admitMaterial(matTag, probe, isEl, err) < 0) return -1;
  delete probe;
  if (eng.ndm() == 2 && thicknessFixed && thickness != 1.0) {
    err = "lattice seeding uses thickness 1, but a loaded particle set declared " +
          std::to_string(thickness);
    return -1;
  }
  const int before = eng.P.size();
  const int n = eng.seedLattice(shape, geom, ppc, body, matTag, rho, nextLatticeId, err);
  if (n < 0) return -1;
  if (eng.ndm() == 2) thicknessFixed = true;
  nameBody(body);
  for (int p = before; p < eng.P.size(); p++) {
    NDMaterial *copy = 0;
    if (admitMaterial(matTag, copy, isEl, err) < 0) return -1;
    mats.push_back(copy);
    elastic.push_back(isEl ? 1 : 0);
  }
  return n;
}

int
LadrunoMPMPattern::setBodyStress(int body, const std::vector<double> &sig, std::string &err)
{
  if (stepped) {
    err = "initial conditions cannot change after the first step (`mpm reset` first)";
    return -1;
  }
  const int nv = eng.nv();
  if ((int)sig.size() != nv) {
    err = "the stress needs " + std::to_string(nv) + " Voigt components";
    return -1;
  }
  int count = 0;
  for (int p = 0; p < eng.P.size(); p++) {
    if (eng.P.body[p] != body) continue;
    if (!elastic[p]) {
      err = "an initial stress on a non-elastic particle material is refused in v1 (interface Q2)";
      return -1;
    }
  }
  for (int p = 0; p < eng.P.size(); p++) {
    if (eng.P.body[p] != body) continue;
    for (int k = 0; k < nv; k++)
      eng.P.sig0[nv * p + k] = eng.P.sigHat[nv * p + k] = eng.P.sig[nv * p + k] = sig[k];
    count++;
  }
  return count;
}

int
LadrunoMPMPattern::setBodyStressGeostatic(int body, double yTop, double rho, double g,
                                          double K0, std::string &err)
{
  if (stepped) {
    err = "initial conditions cannot change after the first step (`mpm reset` first)";
    return -1;
  }
  if (eng.ndm() != 2) {
    err = "geostatic initial stress is 2D (plane strain) in v1";
    return -1;
  }
  for (int p = 0; p < eng.P.size(); p++)
    if (eng.P.body[p] == body && !elastic[p]) {
      err = "an initial stress on a non-elastic particle material is refused in v1 (interface Q2)";
      return -1;
    }
  int count = 0;
  for (int p = 0; p < eng.P.size(); p++) {
    if (eng.P.body[p] != body) continue;
    const double syy = -rho * g * (yTop - eng.P.x[2 * p + 1]);
    const double s[3] = {K0 * syy, syy, 0.0};
    for (int k = 0; k < 3; k++)
      eng.P.sig0[3 * p + k] = eng.P.sigHat[3 * p + k] = eng.P.sig[3 * p + k] = s[k];
    count++;
  }
  return count;
}

int
LadrunoMPMPattern::setBodyVelocity(int body, const double *v, std::string &err)
{
  if (stepped) {
    err = "initial conditions cannot change after the first step (`mpm reset` first)";
    return -1;
  }
  const int nd = eng.ndm();
  int count = 0;
  for (int p = 0; p < eng.P.size(); p++) {
    if (eng.P.body[p] != body) continue;
    for (int d = 0; d < nd; d++) eng.P.v[nd * p + d] = v[d];
    count++;
  }
  return count;
}

int
LadrunoMPMPattern::setBodyVelocitySine(int body, int comp, int axis, double v0, double beta,
                                       double xref, std::string &err)
{
  if (stepped) {
    err = "initial conditions cannot change after the first step (`mpm reset` first)";
    return -1;
  }
  const int nd = eng.ndm();
  if (comp < 0 || comp >= nd || axis < 0 || axis >= nd) {
    err = "component and axis must be among the model's axes";
    return -1;
  }
  int count = 0;
  for (int p = 0; p < eng.P.size(); p++) {
    if (eng.P.body[p] != body) continue;
    for (int d = 0; d < nd; d++) eng.P.v[nd * p + d] = 0.0;
    eng.P.v[nd * p + comp] = v0 * std::sin(beta * (eng.P.x[nd * p + axis] - xref));
    count++;
  }
  return count;
}

// ---------------------------------------------------------------------------
//  Stepping
// ---------------------------------------------------------------------------
double
LadrunoMPMPattern::criticalTimeStep(void)
{
  return eng.criticalTimeStep(*adapter);
}

bool
LadrunoMPMPattern::domainHasFreeDOF(std::string &which)
{
  Domain *dom = this->getDomain();
  if (dom == 0) return false;
  std::set<std::pair<int, int>> fixed;
  SP_ConstraintIter &sps = dom->getSPs();
  SP_Constraint *sp;
  while ((sp = sps()) != 0) fixed.insert(std::make_pair(sp->getNodeTag(), sp->getDOF_Number()));
  LoadPatternIter &pats = dom->getLoadPatterns();
  LoadPattern *pat;
  while ((pat = pats()) != 0) {
    SP_ConstraintIter &psp = pat->getSPs();
    while ((sp = psp()) != 0) fixed.insert(std::make_pair(sp->getNodeTag(), sp->getDOF_Number()));
  }
  NodeIter &nodes = dom->getNodes();
  Node *nd;
  while ((nd = nodes()) != 0) {
    if (this->isGridNode(nd->getTag())) continue;     // mode A's own grid nodes (WP-232f)
    for (int k = 0; k < nd->getNumberDOF(); k++)
      if (fixed.count(std::make_pair(nd->getTag(), k)) == 0) {
        which = "node " + std::to_string(nd->getTag()) + " dof " + std::to_string(k + 1);
        return true;
      }
  }
  return false;
}

int
LadrunoMPMPattern::setParticleBodyForce(const std::vector<double> &b, std::string &err)
{
  const int nd = eng.ndm(), N = eng.P.size();
  if ((long)b.size() != (long)nd * N) {
    err = "needs ndm * N = " + std::to_string((long long)nd * N) + " values (ndm per particle, in"
          " `mpm particleData` order), got " + std::to_string((long long)b.size());
    return -1;
  }
  for (double v : b)
    if (!std::isfinite(v)) { err = "every value must be finite"; return -1; }
  eng.bodyForce = b;
  return 0;
}

int
LadrunoMPMPattern::setParticleVelocity(const std::vector<double> &v, std::string &err)
{
  if (stepped) {
    err = "initial conditions cannot change after the first step (`mpm reset` first)";
    return -1;
  }
  const int nd = eng.ndm(), N = eng.P.size();
  if ((long)v.size() != (long)nd * N) {
    err = "needs ndm * N = " + std::to_string((long long)nd * N) + " values (ndm per particle, in"
          " `mpm particleData` order), got " + std::to_string((long long)v.size());
    return -1;
  }
  for (double x : v)
    if (!std::isfinite(x)) { err = "every value must be finite"; return -1; }
  eng.P.v = v;
  return 0;
}

std::string
LadrunoMPMPattern::bsplineFaceConflict() const
{
  if (!ladruno_mpm::isBSpline(eng.par.basis)) return "";
  static const char *names[6] = {"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"};
  const ladruno_mpm::Grid &G = eng.grid;
  for (int f = 0; f < 2 * G.ndm; f++)
    if (eng.fc.fixMask[f] != 0u && eng.fc.wallMu[f] >= 0.0)
      return std::string("face ") + names[f] + " carries both `fix` and `wall`: refused on a"
             " B-spline grid (its `fix` ghosts are images, a wall is not; WP-232i B5)";
  // AMEND A5 (232k): a moving box (track / translate) is checked where it is NOW; the per-step
  // checks (prepareStep, buildPrescribed) refuse the step at which it enters the ghost layer.
  // Review item 4: a box that does not move is checked up front, also before its `start`.
  const Domain *dom = const_cast<LadrunoMPMPattern *>(this)->getDomain();
  return gridvelGhostConflict(dom != 0 ? const_cast<Domain *>(dom)->getCurrentTime() : 0.0, true);
}

int
LadrunoMPMPattern::analyze(int nSteps, double dt)
{
  Domain *dom = this->getDomain();
  if (dom == 0) {
    opserr << "ERROR mpm analyze -- the MPM host is not in a Domain\n";
    return -1;
  }
  if (!(dt > 0.0) || nSteps < 0) {
    opserr << "ERROR mpm analyze -- need nSteps >= 0 and dt > 0\n";
    return -1;
  }
  std::string which;
  if (this->domainHasFreeDOF(which)) {
    opserr << "ERROR mpm analyze -- the Domain has a free FE DOF (" << which.c_str()
           << "). v1 has no FE-MPM seam: an explicit MPM run with free FE DOFs is refused"
              " (ADR 232 §5.2, D2). Fix every FE DOF or remove the FE model.\n";
    return -1;
  }
  if (eng.P.size() == 0) {
    opserr << "ERROR mpm analyze -- no particles\n";
    return -1;
  }
  if (aborted) {
    opserr << "ERROR mpm analyze -- an earlier run was aborted by a material refusal at commit"
              " (ADR 232 W17); the particle state is not consistent. `mpm reset` first.\n";
    return -1;
  }
  if ((int)mats.size() != eng.P.size() || (int)elastic.size() != eng.P.size()) {
    opserr << "ERROR mpm analyze -- internal: " << (int)mats.size() << " particle materials for "
           << eng.P.size() << " particles; refused\n";
    return -1;
  }
  {
    const std::string why = bsplineFaceConflict();   // WP-232i B5, B10
    if (!why.empty()) {
      opserr << "ERROR mpm analyze -- " << why.c_str() << "\n";
      return -1;
    }
  }
  {
    const std::string why = stageGuard();            // WP-232k (D10)
    if (!why.empty()) {
      opserr << "ERROR mpm analyze -- " << why.c_str() << "\n";
      return -1;
    }
  }
  // WP-232k (owner's K0 decision): SANISAND particles in explicit mode F need a B-spline basis.
  // On gimp / linear the explicit cell-crossing noise excites the two-rows-per-cell stress
  // pattern, which SANISAND's plasticity locks (K0 meter A = 7.95 against DruckerPrager).
  if (!ladruno_mpm::isBSpline(eng.par.basis))
    for (NDMaterial *m : mats)
      if (m != 0 && isSanisandTag(m->getClassTag())) {
        opserr << "ERROR mpm analyze -- LadrunoSANISAND (nDMaterial " << m->getTag()
               << ") at particles in explicit mode F needs a B-spline basis (bspline2 /"
                  " bspline3): on gimp / linear it fails the 232k cell-crossing meter (K0; guide"
                  " \"Soil particles\"). Mode A admits it on every basis (quasi-static runs).\n";
        return -1;
      }
  // WP-232l route S (interface §1 "Route S", §5 P11): a two-phase body, a plate, pfix or a
  // traction runs the semi-implicit u-p step (Engine::advanceUP); the rest is refused loudly
  const bool routeS = routeSOn();
  ladruno_mpm::UPStep upStep;
  if (routeS) {
    const std::string why = routeSAdmission();
    if (!why.empty()) {
      opserr << "ERROR mpm analyze -- " << why.c_str() << "\n";
      return -1;
    }
    std::string err;
    if (routeSConstants(upStep, err) < 0) {
      opserr << "ERROR mpm analyze -- route S: " << err.c_str() << "\n";
      return -1;
    }
  }
  // WP-232m (tests/mpm_contact_interface.md §2.3): every contact row's bodies carry a particle
  for (const auto &row : eng.contact)
    for (int bb : {row.first.first, row.first.second}) {
      bool has = false;
      for (int pb : eng.P.body)
        if (pb == bb) { has = true; break; }
      if (!has) {
        opserr << "ERROR mpm analyze -- contact row (" << row.first.first << ", "
               << row.first.second << "): body " << bb << " has no particle\n";
        return -1;
      }
    }
  // WP-232k (D18, #1109): mode F used to accept `mpm pforce` and ignore it, a silent wrong
  // answer. Particle point forces are mode A's (interface §5); refused here.
  for (double f : pforce)
    if (f != 0.0) {
      opserr << "ERROR mpm analyze -- `mpm pforce` is mode A only: the explicit engine has no"
                " particle point force (it was accepted and ignored before #1109); refused\n";
      return -1;
    }
  // The `mpm reset` snapshot is the state before the first ACCEPTED step: it is
  // retaken by every analyze until a step is accepted, so a refused or
  // zero-step analyze followed by more bodies is covered (review F1).
  if (!stepped) {
    snapshot = eng.P;
    haveSnapshot = true;
  }

  // WP-253 (253_mpm_performance.md §5): mode F's threads come from the one knob
  // (`ladrunoThreads`, ladruno_loopThreads); route S and mode A stay serial. The material calls
  // run threaded only when EVERY particle material allows setTrialStrain (Update) and
  // getStress / commitState / getInitialTangent (Form) on different instances at once;
  // otherwise only the transfer loops thread. The engine is put back to serial on every exit.
  struct EngineThreads {
    ladruno_mpm::Engine &e;
    ~EngineThreads()
    {
      e.nThreads = 1; e.parFor = nullptr; e.matThreaded = false;
      e.quietBegin = nullptr; e.quietEnd = nullptr;
    }
  } engineThreads{eng};
  // W9 for the whole analyze (WP-253 critic of record): a threaded dt_crit or commit also runs
  // material calls on the master, and those zero ITS thread_local ops_TheActiveElement, so the
  // caller's value is saved once here, restored at every exit, and zeroed at every step's start.
  struct ActiveElementGuard {
    Element *saved;
    ~ActiveElementGuard() { ops_TheActiveElement = saved; }
  } activeElementGuard{ops_TheActiveElement};
  const int nRequested = ladruno_getNumThreads();
  if (routeS && nRequested > 1 && !threadsSerialWarned) {      // the WP-107 rule: say it once
    opserr << "WARNING mpm analyze -- ladrunoThreads " << nRequested << " requested; route S"
              " (two-phase, plate, traction) runs SERIAL: WP-253 threads the single-phase mode-F"
              " step only\n";
    threadsSerialWarned = true;
  }
  if (!routeS) {
    const char *why = 0;
    const int nThr = ladruno_loopThreads(&why);
    if (nThr <= 1 && why != 0 && !threadsSerialWarned) {
      opserr << "WARNING mpm analyze -- ladrunoThreads " << nRequested << " requested; mode F"
                " runs SERIAL: " << why << "\n";
      threadsSerialWarned = true;
    }
    if (nThr > 1) {
      bool safe = true;
      for (size_t p = 0; p < mats.size() && safe; p++)
        safe = mats[p] != 0 && mats[p]->ladrunoThreadSafeUpdate() && mats[p]->ladrunoThreadSafeForm();
      eng.nThreads = nThr;
      eng.parFor = &ladruno_parallelFor;
      // the split path (serial materials) lets the pool's workers sleep through its serial
      // material and commit loops (libiomp's KMP_BLOCKTIME spin otherwise takes their core)
      eng.quietBegin = &ladruno_ompQuietBegin;
      eng.quietEnd = &ladruno_ompQuietEnd;
      eng.matThreaded = safe;
      adapter->prepareParallel(eng.P.size());
    }
  }

  // ONE exit path (c2 review 7): whatever stops the loop, the accepted steps
  // not yet written are written and the file is flushed.
  // WP-253 (critic of record, 6): on the split path (serial materials) the pool's workers also
  // sleep from the admissibility region's fork to the advance, where dt_crit (serial there), the
  // prescribed velocities and applyLoad run on one thread; ended before the advance's first fork.
  struct HostQuiet {
    int tok;
    bool on;
    explicit HostQuiet(bool want) : tok(-1), on(want) { if (on) tok = ladruno_ompQuietBegin(); }
    ~HostQuiet() { end(); }
    void end() { if (on) { ladruno_ompQuietEnd(tok); on = false; } }
  };
  const bool splitPath = eng.nThreads > 1 && eng.parFor != nullptr && !eng.matThreaded;
  int rc = 0;
  for (int s = 0; s < nSteps && rc == 0; s++) {
    OPS_PROFILE_SCOPE("step");
    ops_TheActiveElement = 0;                          // W9 (activeElementGuard restores)
    HostQuiet hostQuiet(splitPath);
    // ---- 1. admissibility and the critical time step ----------------------
    int bad;
    { OPS_PROFILE_SCOPE("mpm.f.admissible");          // WP-253 §2
      bad = eng.firstInadmissible(); }
    if (bad >= 0) {
      opserr << "ERROR mpm analyze -- particle " << std::to_string((long long)eng.P.id[bad]).c_str()
             << " is not admissible (its centre left the grid, or lp is out of (0, h/2]);"
                " step refused, nothing changed\n";
      rc = -1;
      break;
    }
    if (routeS) {                // WP-232l interface 7c (3): s x the drained pencil
      // 7c amendment (owner, wp-briefs "Route S after the consistency fix"): s <= 0.5 by default,
      // up to 0.7 with a warning (T7's scan), refused above
      const double sS = eng.par.safety;
      if (routeSLimitOff && !routeSLimitOffWarned) {
        opserr << "WARNING mpm analyze -- `mpm debug routeSLimit off`: route S's run-time limit and its"
                  " safety cap are OFF (debug only: T7's scan measures above the cap)\n";
        routeSLimitOffWarned = true;
      }
      if (!routeSLimitOff && sS > 0.7) {
        opserr << "ERROR mpm analyze -- route S caps `mpm safety` at 0.7 (s = " << sS << "): T7's scan"
                  " found the USL skeleton stable only to 0.7 x the drained pencil on gimp (0.8 x on"
                  " bspline2); interface §7c amendment. Step refused, nothing changed\n";
        rc = -1;
        break;
      }
      if (sS > 0.5 && !routeSCapWarned) {
        opserr << "WARNING mpm analyze -- route S with `mpm safety` " << sS << " > 0.5: T7's scan found"
                  " gimp stable only to 0.7 x the drained pencil and bspline2 to 0.8 x (USL skeleton);"
                  " the default and recommended s is 0.5 (interface §7c amendment)\n";
        routeSCapWarned = true;
      }
      // the drained pencil once per epoch, refreshed when the particle-to-cell map changes
      {
        const int nd = eng.ndm(), Np = eng.P.size();
        std::vector<long> cells((size_t)Np, 0);
        for (int p = 0; p < Np; p++) {
          long c = 0, mult = 1;
          for (int d = 0; d < nd; d++) {
            const long i = (long)std::floor((eng.P.x[nd * p + d] - eng.grid.x0[d]) / eng.grid.h);
            c += mult * (i + 2);
            mult *= (long)eng.grid.n[d] + 5;
          }
          cells[p] = c;
        }
        // ... and on a stage walk or a parameter update (they reset pencilDt), and at least
        // every 100 steps (review of record)
        if (pencilDt < 0.0 || cells != pencilCell || pencilAge >= 100) {
          pencilAge = 0;
          std::string perr;
          pencilDt = pencilTimeStep(false, perr);
          if (!perr.empty()) {
            pencilDt = -1.0;
            opserr << "ERROR mpm analyze -- route S's drained pencil: " << perr.c_str()
                   << "; step refused, nothing changed\n";
            rc = -1;
            break;
          }
          pencilCell.swap(cells);
        }
        pencilAge++;
      }
      const double dtd = pencilDt;
      if (!routeSWarned) {
        std::string e2;
        const double dtu = pencilTimeStep(true, e2);
        opserr << "WARNING mpm analyze -- route S's run-time limit is s x the drained pencil (dt_d = "
               << dtd << "; undrained pencil " << dtu << "; h/c_d " << eng.criticalTimeStep(*adapter)
               << "): the pressure is implicit, the skeleton explicit (interface §7c)\n";
        routeSWarned = true;
      }
      if (!routeSLimitOff && dt > eng.par.safety * dtd) {
        opserr << "ERROR mpm analyze -- dt = " << dt << " exceeds s * dt_pencil = " << eng.par.safety
               << " * " << dtd << " = " << eng.par.safety * dtd
               << " (route S: the drained pencil, interface §7c); step refused, nothing changed\n";
        rc = -1;
        break;
      }
    }
    double dtc = std::numeric_limits<double>::infinity();
    if (!routeS) {
      OPS_PROFILE_SCOPE("mpm.f.dtcrit");              // WP-253 §2
      dtc = eng.criticalTimeStep(*adapter);
    }
    if (dt > eng.par.safety * dtc) {
      opserr << "ERROR mpm analyze -- dt = " << dt << " exceeds s * dt_crit = "
             << eng.par.safety << " * " << dtc << " = " << eng.par.safety * dtc
             << "; step refused, nothing changed (ADR 232 §5.2 step 1)\n";
      rc = -1;
      break;
    }
    // .ladruno particle group (232a §2.8): the stage opens, with the state
    // before this step as output 0, only once a step has passed its refusals
    // (c2 review 1: a refused analyze opens nothing, so particles and initial
    // conditions added before the first accepted step all reach the file).
    std::string err;
    if (writer != 0 && writer->isConfigured() &&
        (!writer->stageOpen() || writer->stageEpoch() != epoch)) {
      if (openOutputStage(err) < 0 || writeOutputNow(err) < 0) {
        opserr << "ERROR mpm analyze -- particle output: " << err.c_str() << "\n";
        rc = -1;
        break;
      }
      writer->flush();      // the stage skeleton and output 0 survive a kill
    }
    // ---- 2. loads and time -------------------------------------------------
    const double t0 = dom->getCurrentTime();
    // WP-232k (D17, D18, #1109): this step's prescribed grid velocities (`mpm gridvel`),
    // on the node set at the step start, applied in both projections' grid conditions
    if (buildPrescribed(t0, dt, err) < 0) {
      opserr << "ERROR mpm analyze -- " << err.c_str() << "; step refused, nothing changed\n";
      rc = -1;
      break;
    }
    inStep = true;
    dom->applyLoad(t0 + dt);
    inStep = false;
    // ---- 3-7. the core, with no active element (W9) ----------------------
    hostQuiet.end();             // the advance's regions keep the previous wait (its own spans)
    ops_TheActiveElement = 0;    // Domain work above may have set it; activeElementGuard restores
    int res;
    { OPS_PROFILE_SCOPE("mpm.advance");
#ifndef OPS_PROFILE_DISABLE
      // WP-232g (M0b): a deep scope whose elem_by_type rows carry the material calls'
      // wall (the adapter's ElemScopes); the scope's own wall is the whole advance.
      OPS_PROFILE_SCOPE_DEEP_NAMED(matTmr, "mpm.f.material");
      adapter->setTimer(&matTmr);
#endif
      adapter->trialFail = -1;                       // WP-232k (D14)
      if (routeS) {                                  // WP-232l route S
        routeSLoads(upStep);
        res = eng.advanceUP(dt, lambda, *adapter, upStep, err);
        if (res == 0) {
          lastGridP.clear();
          for (size_t a = 0; a < upStep.gNode.size(); a++) {
            lastGridP.push_back((double)upStep.gNode[a]);
            lastGridP.push_back(upStep.gP[a]);
            lastGridP.push_back(upStep.gPhat[a]);
          }
        }
      } else {
#ifndef OPS_PROFILE_DISABLE
        // WP-253 §2: mode F's sub-loop scopes, only while the coarse profiler runs
        MPMPhaseTimer phTimer;
        struct Unhook {             // the hook never outlives phTimer, whatever ends advance
          ladruno_mpm::Engine &e;
          ~Unhook() { e.phaseHook = ladruno_mpm::PhaseHook(); }
        } unhook{eng};
        if (ops_profiler::theProfiler().enabled())
          eng.phaseHook = {&MPMPhaseTimer::enter, &MPMPhaseTimer::leave, &phTimer};
#endif
        res = eng.advance(dt, lambda, *adapter, err);
        // WP-253: a threaded material loop names its lowest failing particle through the
        // engine (the adapter's own D14 name is set only by a serial call)
        if (adapter->trialFail < 0 && eng.lastMatFail >= 0) adapter->trialFail = eng.lastMatFail;
      }
#ifndef OPS_PROFILE_DISABLE
      adapter->setTimer(0);
#endif
    }
    eng.presc.clear();          // WP-232k (D18): per step; nothing else (affineCheck) sees it
    if (res == -1) {
      { LadrunoFailedStepRevertScope ladrunoFailedStep;   // Ladruno WP-278: a FAILED step
        dom->revertToLastCommit(); }
      if (adapter->trialFail >= 0)                   // WP-232k (D14): name the material and tag
        err += " (" + refuserText(adapter->trialFail) + ")";
      if (!eng.contact.empty() && eng.ctRefused)   // WP-232m (§6): K6 / K6a name the step
        err += " (step " + std::to_string(s + 1) + " of this mpm analyze)";
      opserr << "ERROR mpm analyze -- step failed at t = " << t0 + dt << ": " << err.c_str()
             << "; particles keep their committed state\n";
      rc = -1;
      break;
    }
    if (res == -2) {
      dom->revertToLastCommit();
      aborted = true;      // W17: only `mpm reset` makes the state usable again
      opserr << "ERROR mpm analyze -- " << err.c_str() << " (first refusing: "
             << refuserText(adapter->firstRefuser).c_str() << "). Particles were not moved; the"
                " run is aborted until `mpm reset`.\n";
      rc = -1;
      break;
    }
    stepped = true;
    // ---- 8. Domain::commit: committed time, commit tag, recorders ----------
    { OPS_PROFILE_SCOPE("commit");
      if (dom->commit() < 0) {
        opserr << "ERROR mpm analyze -- Domain::commit failed at t = " << t0 + dt << "\n";
        rc = -1;
        break;
      } }
    // ---- 9. the profiler's per-step row --------------------------------------
    OPS_PROFILE_STEP(dom->getCommitTag(), dom->getCurrentTime(), dt, 1);
    // ---- particle output, after Domain::commit: positions and stresses from
    // the same committed step (232a §2.8 synchrony, W11) --------------------------
    if (writer != 0 && writer->stageOpen()) {
      stepsSinceOutput++;
      const ladruno_mpm_io::WriterConfig &cfg = writer->config();
      const double t = dom->getCurrentTime();
      bool due;
      if (cfg.dtOut > 0.0) {
        // re-arm when the Domain time went back (`reset`, `setTime`)
        if (nextOutputTime - t > cfg.dtOut * (1.0 + 1e-12)) nextOutputTime = t;
        due = t >= nextOutputTime - 1e-12 * std::max(1.0, std::fabs(nextOutputTime));
      } else {
        due = stepsSinceOutput >= cfg.every;
      }
      if (due && writeOutputNow(err) < 0) {
        opserr << "ERROR mpm analyze -- particle output: " << err.c_str() << "\n";
        rc = -1;
        break;
      }
      writer->flushIfDue();   // the recorder's wall-clock cadence (-flush, WP-164)
    }
  }
  // the last accepted step is never lost (232a §2.8), whatever stopped the loop
  if (writer != 0 && writer->stageOpen() && stepsSinceOutput > 0) {
    std::string err;
    if (writeOutputNow(err) < 0) {
      opserr << "ERROR mpm analyze -- particle output: " << err.c_str() << "\n";
      rc = -1;
    }
  }
  if (writer != 0) writer->flush();
  dom->flushRecorders();
  return rc;
}

// Ladruno WP-298: matrix-free Newton-Krylov implicit MPM driver
int
LadrunoMPMPattern::setMatrixFreeSolver(bool on, const ladruno_mpm::MFConfig &cfg, std::string &err)
{
  if (stepped && on != useMatrixFree) {
    err = "the solver (direct vs matrixFree) is fixed at the first step of an epoch; `mpm reset` first";
    return -1;
  }
  useMatrixFree = on;
  mfCfg = cfg;
  return 0;
}

int
LadrunoMPMPattern::debugTrialStateless(int p, double scale, std::vector<double> &out, std::string &err)
{
  if (p < 0 || p >= eng.P.size() || p >= (int)mats.size() || mats[p] == 0) {
    err = "particle index out of range";
    return -1;
  }
  const int nv = eng.nv();
  NDMaterial *m = mats[p];
  Vector e1(nv), e2(nv);
  for (int i = 0; i < nv; i++) {
    const double base = eng.P.eps[nv * p + i];
    // Distinct non-proportional strain states e1 and e2
    e1(i) = base + scale * ((i == 0) ? -1.0 : (i == 1) ? -0.4 : (i == 2) ? 0.8 : 0.5);
    e2(i) = base + scale * ((i == 0) ?  0.6 : (i == 1) ? -1.3 : (i == 2) ? -1.1 : -0.7);
  }
  if (m->setTrialStrain(e1) < 0) { m->revertToLastCommit(); err = "setTrialStrain(e1) refused"; return -1; }
  const Vector s1 = m->getStress();
  const Matrix D1 = m->getTangent();
  if (m->setTrialStrain(e2) < 0) { m->revertToLastCommit(); err = "setTrialStrain(e2) refused"; return -1; }
  if (m->setTrialStrain(e1) < 0) { m->revertToLastCommit(); err = "second setTrialStrain(e1) refused"; return -1; }
  const Vector s1b = m->getStress();
  const Matrix D1b = m->getTangent();
  m->revertToLastCommit();

  double sDiff = 0.0, sNorm = 0.0;
  for (int i = 0; i < s1.Size(); i++) {
    sDiff = std::max(sDiff, std::fabs(s1b(i) - s1(i)));
    sNorm = std::max(sNorm, std::fabs(s1(i)));
  }
  double dDiff = 0.0, dNorm = 0.0;
  for (int i = 0; i < D1.noRows(); i++)
    for (int j = 0; j < D1.noCols(); j++) {
      dDiff = std::max(dDiff, std::fabs(D1b(i, j) - D1(i, j)));
      dNorm = std::max(dNorm, std::fabs(D1(i, j)));
    }
  out = {sDiff / std::max(sNorm, 1e-12), dDiff / std::max(dNorm, 1e-12)};
  return 0;
}

int
LadrunoMPMPattern::analyzeMatrixFree(int nSteps, double dt, const LadrunoMPMAnalysisRefs &A)
{
  Domain *dom = this->getDomain();
  if (dom == 0) { opserr << "ERROR mpm analyze -- the MPM host is not in a Domain\n"; return -1; }
  if (!(dt > 0.0) || nSteps < 0) { opserr << "ERROR mpm analyze -- need nSteps >= 0 and dt > 0\n"; return -1; }
  if (eng.P.size() == 0) { opserr << "ERROR mpm analyze -- no particles\n"; return -1; }
  if (aborted) {
    opserr << "ERROR mpm analyze -- an earlier run was aborted by a material refusal at commit (W17); `mpm reset` first.\n";
    return -1;
  }
  std::string which;
  if (this->domainHasFreeDOF(which)) {
    opserr << "ERROR mpm analyze -- matrixFree implicit mode has no FE-MPM seam (free FE DOF: "
           << which.c_str() << "); use default direct mode A for coupled FE-MPM.\n";
    return -1;
  }
  if (anyTwoPhase() || anyPlate() || !tractions.empty()) {
    opserr << "ERROR mpm analyze -- matrixFree implicit mode Phase 1 is single-phase only "
              "(two-phase u-p, plates, and tractions use mode A or route S).\n";
    return -1;
  }
  if (rayBetaK != 0.0) {
    opserr << "ERROR mpm analyze (matrixFree) -- Rayleigh betaK != 0 is not supported in matrix-free mode; "
              "use default direct mode A.\n";
    return -1;
  }
  // WP-232m x WP-298: this driver skips admitAnalysis, so it repeats its mode-F-only contact
  // refusal (tests/mpm_contact_interface.md §2.3, C9'); advanceMatrixFree never reads the rows.
  if (!eng.contact.empty()) {
    opserr << "ERROR mpm analyze (matrixFree) -- `mpm contact` is mode F only: implicit contact is "
              "decided with phase 8's seam (ADR 232 §9; 232m K1).\n";
    return -1;
  }
  // Integrator parity: if the user built a Transient analysis, verify it is Newmark
  // (refuse HHT / GeneralizedAlpha instead of silently falling back to Newmark) and
  // adopt its (gamma, beta) unless overridden explicitly via `mpm solver matrixFree -newmark`.
  double effGamma = mfCfg.newmarkGamma;
  double effBeta  = mfCfg.newmarkBeta;
  if (theMode == MODE_IMPLICIT) {
    TransientIntegrator *ti = (A.ta != 0 && A.ta->getIntegrator() != 0) ? A.ta->getIntegrator() : A.ti;
    if (ti != 0) {
      if (ti->getClassTag() != INTEGRATOR_TAGS_Newmark) {
        opserr << "ERROR mpm analyze (matrixFree) -- transient integrator class tag "
               << ti->getClassTag()
               << " is not supported in matrix-free mode (only Newmark is supported; use mode A for HHT/GeneralizedAlpha).\n";
        return -1;
      }
      if (!mfCfg.newmarkExplicit) {
        static_cast<const Newmark *>(ti)->ladrunoGetParams(effGamma, effBeta);
      }
    }
  }
  // Ladruno R2-8: reuse the WP-253 threading contract (one knob: `ladrunoThreads` /
  // ladruno_loopThreads, ladruno_parallelFor, Engine::matThreaded = adapter->threadSafe()).
  struct EngineThreads {
    ladruno_mpm::Engine &e;
    ~EngineThreads()
    {
      e.nThreads = 1; e.parFor = nullptr; e.matThreaded = false;
      e.quietBegin = nullptr; e.quietEnd = nullptr;
    }
  } engineThreads{eng};
  struct ActiveElementGuard {
    Element *saved;
    ~ActiveElementGuard() { ops_TheActiveElement = saved; }
  } activeElementGuard{ops_TheActiveElement};
  {
    const char *why = 0;
    const int nThr = ladruno_loopThreads(&why);
    if (nThr > 1) {
      eng.nThreads = nThr;
      eng.parFor = &ladruno_parallelFor;
      eng.quietBegin = &ladruno_ompQuietBegin;
      eng.quietEnd = &ladruno_ompQuietEnd;
      eng.matThreaded = adapter->threadSafe();
      adapter->prepareParallel(eng.P.size());
    }
  }
  {
    const std::string why = bsplineFaceConflict();
    if (!why.empty()) { opserr << "ERROR mpm analyze -- " << why.c_str() << "\n"; return -1; }
  }
  {
    const std::string why = stageGuard();
    if (!why.empty()) { opserr << "ERROR mpm analyze -- " << why.c_str() << "\n"; return -1; }
  }
  if (!stepped) {
    snapshot = eng.P;
    haveSnapshot = true;
  }
  // WP-309 (review): as the mode-F and mode-A paths do (232a §2.3, §2.8), a new stage at
  // the first output and after `mpm reset` (a new epoch), with output 0 the state before
  // this call's first step. This path used to open the stage with no output 0 and never
  // after a reset, so post-reset outputs landed in the epoch-0 stage.
  if (writer != 0 && writer->isConfigured() &&
      (!writer->stageOpen() || writer->stageEpoch() != epoch)) {
    std::string err;
    if (openOutputStage(err) < 0 || writeOutputNow(err) < 0) {
      opserr << "ERROR mpm analyze -- particle output: " << err.c_str() << "\n";
      return -1;
    }
    writer->flush();
  }

  const bool qs = (theMode == MODE_QUASISTATIC);
  const int nd = eng.ndm();
  const ladruno_mpm::Grid &G = eng.grid;
  const double tolCoord = 1e-9 * G.h;
  int rc = 0;

  for (int s = 0; s < nSteps && rc == 0; s++) {
    OPS_PROFILE_SCOPE("step");
    const int bad = eng.firstInadmissible();
    if (bad >= 0) {
      opserr << "ERROR mpm analyze -- particle " << std::to_string((long long)eng.P.id[bad]).c_str()
             << " is not admissible; step refused\n";
      rc = -1;
      break;
    }
    const double tTarget = dom->getCurrentTime() + dt;
    double rem = dt;
    double hStep = dt;
    int cuts = 0;

    while (rem > 1e-12 * dt && rc == 0) {
      if (hStep > rem) hStep = rem;
      const double t0 = dom->getCurrentTime();
      const double t1 = (std::fabs(rem - hStep) <= 1e-12 * dt) ? tTarget : (t0 + hStep);
      const double hActual = t1 - t0;

      // Check moving gridvel box against B-spline ghost layer (AMEND A5)
      {
        const std::string why = gridvelGhostConflict(t0);
        if (!why.empty()) {
          opserr << "ERROR mpm analyze -- " << why.c_str() << "\n";
          rc = -1;
          break;
        }
      }

      // Evaluate load factor at t1 via Domain::applyLoad (inStep=true so LadrunoMPMPattern::applyLoad runs!)
      inStep = true;
      dom->applyLoad(t1);
      inStep = false;
      const double lamNow = lambda;

      // Build MFStepInput from gridVels & pforce
      ladruno_mpm::MFStepInput mfIn;
      mfIn.pforce = pforce;
      std::vector<std::vector<long>> gvExt(gridVels.size());
      std::map<std::pair<long, int>, double> gvCheck;
      bool badSpec = false;

      for (size_t gi = 0; gi < gridVels.size() && !badSpec; gi++) {
        const GridVel &gv = gridVels[gi];
        if (!gv.presentAt(t0)) continue;
        double lo[3], hi[3];
        gv.boxAt(t0, lo, hi);
        const double fac = gv.stepFactor(t0, hActual);
        int ilo[3] = {0, 0, 0}, ihi[3] = {0, 0, 0};
        for (int d = 0; d < nd; d++) {
          ilo[d] = std::max(-G.ghost, (int)std::ceil((lo[d] - G.x0[d] - tolCoord) / G.h));
          ihi[d] = std::min(G.n[d] + G.ghost, (int)std::floor((hi[d] - G.x0[d] + tolCoord) / G.h));
        }
        const int iz0 = (nd == 3) ? ilo[2] : 0, iz1 = (nd == 3) ? ihi[2] : 0;
        for (int iz = iz0; iz <= iz1 && !badSpec; iz++)
          for (int iy = ilo[1]; iy <= ihi[1] && !badSpec; iy++)
            for (int ix = ilo[0]; ix <= ihi[0] && !badSpec; ix++) {
              int ijk[3] = {ix, iy, iz};
              double cx[3] = {G.x0[0] + ix * G.h, G.x0[1] + iy * G.h,
                              (nd == 3) ? (G.x0[2] + iz * G.h) : 0.0};
              const long ext = G.extId(ijk);
              gvExt[gi].push_back(ext);
              for (int a = 0; a < nd; a++) {
                if (gv.freeMask & (1u << a)) continue;
                const double val = gv.valueAt(a, cx, nd, fac);
                auto key = std::make_pair(ext, a);
                auto it = gvCheck.find(key);
                if (it != gvCheck.end() && it->second != val) {
                  opserr << "ERROR mpm analyze -- conflicting gridvel values on one node component\n";
                  badSpec = true;
                  break;
                }
                gvCheck[key] = val;
                mfIn.prescribed.push_back(
                    ladruno_mpm::MFPrescribedDOF{ext, a, hActual * val, qs ? 0.0 : val});
              }
            }
      }
      if (badSpec) { dom->revertToLastCommit(); rc = -1; break; }

      ladruno_mpm::MFConfig cfgRun = mfCfg;
      cfgRun.useOpenMP = false;  // R2-8(c): host threading ALWAYS goes via eng.parFor (`ladrunoThreads`)
      cfgRun.quasiStatic = qs;
      cfgRun.newmarkGamma = effGamma;
      cfgRun.newmarkBeta  = effBeta;
      cfgRun.rayAlphaM = rayAlphaM;
      cfgRun.ghostGamma = ghostGamma;
      cfgRun.massCutoff = modeAMassCutoff();

      ladruno_mpm::MFStats mfStats;
      std::string err;
      ops_TheActiveElement = 0;
      adapter->trialFail = -1;
      eng.lastMatFail = -1;
      const int res = eng.advanceMatrixFree(hActual, lamNow, *adapter, cfgRun, mfIn, mfStats, err);
      // R2-8(e): deterministic lowest failing particle index across all thread counts
      if (eng.lastMatFail >= 0) adapter->trialFail = eng.lastMatFail;

      if (res == -3) {
        dom->revertToLastCommit();
        opserr << "ERROR mpm analyze (matrixFree) -- " << err.c_str() << "\n";
        rc = -1;
        break;
      }
      if (res == -2) {
        dom->revertToLastCommit();
        aborted = true;
        opserr << "ERROR mpm analyze (matrixFree) -- " << err.c_str() << ". Run aborted until `mpm reset`.\n";
        rc = -1;
        break;
      }
      if (res < 0) {
        { LadrunoFailedStepRevertScope ladrunoFailedStep;   // Ladruno WP-278
          dom->revertToLastCommit(); }
        if (cuts < maxCutCount) {
          cuts++;
          nRetries++;
          hStep /= cutFactor;
          continue;
        }
        if (adapter->trialFail >= 0) err += " (" + refuserText(adapter->trialFail) + ")";
        opserr << "ERROR mpm analyze (matrixFree) -- step failed at t = " << t1 << ": "
               << err.c_str() << "\n";
        rc = -1;
        break;
      }

      // Accepted sub-step: update host counters, condForce, Domain::commit, output
      stepped = true;
      nAccepted++;
      nG2P++;
      epochSteps++;
      dtLog.push_back(hActual);
      mfNewtonTotal      += mfStats.newtonIters;
      mfKrylovTotal      += mfStats.krylovIters;
      mfResEvalsTotal    += mfStats.resEvals;
      mfMatVecsTotal     += mfStats.matVecs;
      mfFdFallbackTotal  += mfStats.fdFallbackSteps;
      mfNonMonotoneTotal += mfStats.nonMonotoneSteps;
      mfWallP2GUs        += (long)std::llround(mfStats.wallP2GS * 1e6);
      mfWallResUs        += (long)std::llround(mfStats.wallResS * 1e6);
      mfWallMatVecUs     += (long)std::llround(mfStats.wallMatVecS * 1e6);
      mfLastActiveNodes = mfStats.nActiveNodes;

      for (size_t gi = 0; gi < gridVels.size(); gi++) {
        gridVels[gi].force.assign(nd, 0.0);
        for (long ext : gvExt[gi]) {
          auto it = mfStats.staticResisting.find(ext);
          if (it != mfStats.staticResisting.end())
            for (int a = 0; a < nd; a++) gridVels[gi].force[a] += it->second[a];
        }
      }

      {
        OPS_PROFILE_SCOPE("commit");
        if (dom->commit() < 0) {
          opserr << "ERROR mpm analyze (matrixFree) -- Domain::commit failed at t = " << t1 << "\n";
          rc = -1;
          break;
        }
      }
      OPS_PROFILE_STEP(dom->getCommitTag(), dom->getCurrentTime(), hActual, 1);
      if (writeAfterStep(err) < 0) {
        opserr << "ERROR mpm analyze (matrixFree) -- particle output: " << err.c_str() << "\n";
        rc = -1;
        break;
      }
      rem = tTarget - dom->getCurrentTime();
    }
  }

  if (writer != 0 && writer->stageOpen() && stepsSinceOutput > 0) {
    std::string err;
    if (writeOutputNow(err) < 0) {
      opserr << "ERROR mpm analyze (matrixFree) -- particle output: " << err.c_str() << "\n";
      rc = -1;
    }
  }
  if (writer != 0) writer->flush();
  dom->flushRecorders();
  return rc;
}

// WP-232j (C2): mode F's `mpm debug affineCheck` through the engine's production helper,
// evaluating (and reverting) the particles' own materials
void
LadrunoMPMPattern::engineAffineCheck(const double *A, const double *b, std::vector<double> &o)
{
  Element *saved = ops_TheActiveElement;
  ops_TheActiveElement = 0;                       // W9, as in analyze()
  eng.affineCheck(A, b, *adapter, o);
  ops_TheActiveElement = saved;
}

int
LadrunoMPMPattern::reset(void)
{
  epoch++;                          // PARTICLE_EPOCH: the next output opens a new stage
  aborted = false;
  // Mode A: elements and grid nodes leave the Domain; their materials come back
  // to the host (a removed tag is never reused: eleBase moves on, W5).
  // review item 3: a reset returns the particles to stage 0, so an old pack's missing stage
  // record no longer matters
  restoredPackVersion = 0;
  if (elementsRestored) {
    std::string err;
    if (relinkElements(err) < 0) opserr << "WARNING mpm reset -- " << err.c_str() << "\n";
  }
  teardownModeA();
  epochSteps = 0;
  nG2P = nAccepted = nRetries = nDomainChanges = nConnChanges = 0;
  mfNewtonTotal = mfKrylovTotal = mfResEvalsTotal = 0;
  mfMatVecsTotal = mfFdFallbackTotal = mfNonMonotoneTotal = 0;
  mfWallP2GUs = mfWallResUs = mfWallMatVecUs = 0;
  mfLastActiveNodes = 0;
  eng.alFlag.clear();               // WP-232j (F1): the counts are per epoch
  eng.alAveraged = eng.alFallback = 0;
  for (GridVel &g : gridVels) { g.nodes.clear(); g.force.assign(eng.ndm(), 0.0); }
  eng.presc.clear();                // WP-232k (D18)
  eng.contactResetTallies();        // WP-232m (§7): the rows stay, the tallies are per epoch
  sanisandStage = 0;                // WP-232k (D10): the particles go back to stage 0
  hsWalked.clear();                 // AMEND A1
  piInitApplied = false;            // WP-232l A': the particles go back to their initial p
  piPerpMax = 0.0;
  piC.clear();                      // the q + pi invariant: q is p again until the first projection
  routeSWarned = false;             // WP-232l 7c (3): warn again in the next epoch
  routeSCapWarned = false;
  routeSLimitOffWarned = false;
  pencilAge = 0;
  pencilDt = -1.0;                  // 7c amendment: the pencil is recomputed in the next epoch
  pencilCell.clear();
  pendValid = pendFirst = false;    // Fable audit finding 2: nothing pending
  pendPiPerp.clear();
  pendPiC.clear();
  for (NDMaterial *m : mats)
    if (m != 0) m->revertToStart();   // review item 6: a hand-removed particle element took its material
  lambda = 1.0;
  eng.bodyForce.clear();            // WP-232i B11: a loading, re-set by the caller
  // Before any accepted step the particles ARE the initial state, bodies and
  // initial conditions included: keep them (c2 review 3).
  if (!stepped || !haveSnapshot) return 0;
  // After a step: back to the snapshot. Particles are frozen once a step is
  // accepted, so the snapshot has the same particles; a mismatch is refused
  // loudly rather than restored half-way.
  if ((size_t)snapshot.size() != mats.size()) {
    opserr << "ERROR mpm reset -- internal: the snapshot has " << snapshot.size()
           << " particles, the engine " << (int)mats.size() << "; nothing restored\n";
    return -1;
  }
  eng.setParticles(snapshot);
  nextLatticeId = 0;
  for (int64_t pid : eng.P.id) nextLatticeId = std::max<int64_t>(nextLatticeId, pid + 1);
  stepped = false;
  haveSnapshot = false;     // recaptured at the next analyze (particles may be added again)
  return 0;
}

// ---------------------------------------------------------------------------
//  Phase c2: Contract 1 in, Contract 2 out (232a)
// ---------------------------------------------------------------------------
int
LadrunoMPMPattern::loadParticleSet(const std::string &path)
{
  const std::string ctx = "mpm particles -file " + path;
  if (stepped) {
    opserr << "WARNING " << ctx.c_str() << " -- particles cannot be added after the first step\n";
    return -1;
  }
  ladruno_mpm_io::ParticleSet S;
  std::vector<std::string> problems;
  if (ladruno_mpm_io::readParticleSet(path, S, problems) < 0) {
    for (const std::string &p : problems)
      opserr << "WARNING " << ctx.c_str() << " -- " << p.c_str() << "\n";
    opserr << "WARNING " << ctx.c_str() << " -- the particle set is refused ("
           << (int)problems.size() << " problem(s)); nothing was loaded\n";
    return -1;
  }
  // ---- engine refusals: the set must fit this engine (232a §1.2, §0.1) -------
  const int nd = eng.ndm(), nv = eng.nv();
  const ladruno_mpm::Grid &g = eng.grid;
  std::vector<std::string> refuse;
  if (S.ndm != nd)
    refuse.push_back("C1-NDM: the set has NDM " + std::to_string(S.ndm) + ", the model ndm is " +
                     std::to_string(nd));
  else {
    bool equal = true;
    for (int d = 1; d < nd; d++) equal = equal && S.cellSize[d] == S.cellSize[0];
    if (!equal)
      refuse.push_back("the set's CELL_SIZE components differ; v1 has one cell size h for every axis");
    bool same = equal;
    for (int d = 0; d < nd; d++) {
      const double tol = 1e-12 * std::max(1.0, std::fabs(g.x0[d]) + g.n[d] * g.h);
      same = same && std::fabs(S.origin[d] - g.x0[d]) <= tol && S.numCells[d] == g.n[d] &&
             std::fabs(S.cellSize[d] - g.h) <= 1e-12 * g.h;
    }
    if (!same)
      refuse.push_back("the set's GRID (ORIGIN, CELL_SIZE, NUM_CELLS) differs from the deck's `mpm grid`");
    const std::string basis = ladruno_mpm::basisName(eng.par.basis);   // WP-232i: K2 refusal
    if (S.basis != basis)
      refuse.push_back("the set's GRID/BASIS '" + S.basis + "' differs from the deck's '" + basis + "'");
  }
  if (nd == 2 && thicknessFixed && S.thickness != thickness)
    refuse.push_back("PLANE_STRAIN_THICKNESS " + std::to_string(S.thickness) +
                     " differs from the engine's " + std::to_string(thickness));
  if (unitsFromFile && (S.unitLength != unitL || S.unitForce != unitF || S.unitTime != unitT))
    refuse.push_back("the set's units differ from a set already loaded");
  for (size_t b = 0; b < S.bodyId.size(); b++) {
    auto it = bodyNames.find(S.bodyId[b]);
    if (it != bodyNames.end() && it->second != S.bodyName[b] &&
        it->second != "body" + std::to_string(S.bodyId[b]))
      refuse.push_back("body " + std::to_string(S.bodyId[b]) + " is already named '" + it->second +
                       "', the set names it '" + S.bodyName[b] + "'");
  }
  std::map<int, bool> matElastic;
  for (int tag : S.mat) {
    if (matElastic.count(tag)) continue;
    NDMaterial *probe = 0;
    bool isEl = false;
    std::string err;
    if (admitMaterial(tag, probe, isEl, err) < 0) {
      refuse.push_back("C1-MAT: " + err);
      matElastic[tag] = true;
      continue;
    }
    delete probe;
    matElastic[tag] = isEl;
  }
  const int N = (int)S.n;
  for (int p = 0; p < N && refuse.size() < 20; p++) {
    if (eng.hasId(S.id[p]))
      refuse.push_back("particle id " + std::to_string(S.id[p]) + " is already used in this epoch");
    if (!matElastic[S.mat[p]]) {
      bool hasS = S.stress33[p] != 0.0;
      for (int k = 0; k < nv; k++) hasS = hasS || S.stress[nv * p + k] != 0.0;
      if (hasS)
        refuse.push_back("particle " + std::to_string(S.id[p]) + ": an initial stress (STRESS or a "
                         "nonzero STRESS33) on a non-elastic material is refused in v1 (232b Q2)");
    }
  }
  if (!refuse.empty()) {
    for (const std::string &r : refuse)
      opserr << "WARNING " << ctx.c_str() << " -- " << r.c_str() << "\n";
    opserr << "WARNING " << ctx.c_str() << " -- the particle set is refused; nothing was loaded\n";
    return -1;
  }
  // ---- load, all of it --------------------------------------------------------
  for (int p = 0; p < N; p++) {
    std::string err;
    const double rho = S.mass[p] / S.volume[p];
    if (addParticle(S.id[p], S.body[p], S.mat[p], rho, S.volume[p], &S.x[nd * p], &S.lp[nd * p],
                    &S.v[nd * p], &S.stress[nv * p], err) < 0) {
      opserr << "ERROR " << ctx.c_str() << " -- particle " << std::to_string(S.id[p]).c_str()
             << ": " << err.c_str() << " (the set is partly loaded: wipe and fix the file)\n";
      return -1;
    }
    eng.P.m.back() = S.mass[p];     // the set's mass exactly (MASS, or DENSITY x VOLUME once)
  }
  for (size_t b = 0; b < S.bodyId.size(); b++) bodyNames[S.bodyId[b]] = S.bodyName[b];
  if (nd == 2) { thickness = S.thickness; thicknessFixed = true; }
  unitL = S.unitLength; unitF = S.unitForce; unitT = S.unitTime;
  if (!S.unitSystem.empty()) unitSystem = S.unitSystem;
  unitsFromFile = true;
  sourceSetIds.push_back(S.setId);
  std::string abs = path;
  try { abs = std::filesystem::absolute(std::filesystem::path(path)).string(); } catch (...) {}
  sourcePaths.push_back(abs);
  opserr << "mpm particles: " << N << " particles from " << abs.c_str() << " (SET_ID "
         << S.setId.c_str() << ")\n";
  return N;
}

int
LadrunoMPMPattern::setUnits(const std::string &L, const std::string &F, const std::string &T,
                            const std::string &system, std::string &err)
{
  if (L.empty() || F.empty() || T.empty()) { err = "units must be non-empty"; return -1; }
  if (unitsFromFile && (L != unitL || F != unitF || T != unitT)) {
    err = "a loaded particle set declared " + unitL + ", " + unitF + ", " + unitT;
    return -1;
  }
  unitL = L; unitF = F; unitT = T;
  if (!system.empty()) unitSystem = system;
  return 0;
}

int
LadrunoMPMPattern::setOutput(const ladruno_mpm_io::WriterConfig &cfg, std::string &err)
{
  closeOutput();
  writer = new ladruno_mpm_io::ParticleWriter();
  if (writer->open(cfg, eng.ndm(), err) < 0) {
    delete writer;
    writer = 0;
    return -1;
  }
  stepsSinceOutput = 0;
  return 0;
}

void
LadrunoMPMPattern::closeOutput(void)
{
  if (writer != 0) {
    writer->close();
    delete writer;
    writer = 0;
  }
}

int
LadrunoMPMPattern::openOutputStage(std::string &err)
{
  Domain *dom = this->getDomain();
  const int nd = eng.ndm();
  const ladruno_mpm::Particles &P = eng.P;
  idOrder.resize(P.size());
  for (int p = 0; p < P.size(); p++) idOrder[p] = p;
  std::sort(idOrder.begin(), idOrder.end(), [&](int a, int b) { return P.id[a] < P.id[b]; });

  ladruno_mpm_io::StageMeta m;
  m.epoch = epoch;
  m.patternTag = this->getTag();
  m.mode = (theMode == MODE_IMPLICIT) ? "implicit"
         : (theMode == MODE_QUASISTATIC) ? "quasi-static" : "explicit";
  m.thickness = thickness;
  m.unitLength = unitL; m.unitForce = unitF; m.unitTime = unitT; m.unitSystem = unitSystem;
  m.sourceSetIds = sourceSetIds;
  for (int d = 0; d < nd; d++) {
    m.origin[d] = eng.grid.x0[d];
    m.cellSize[d] = eng.grid.h;
    m.numCells[d] = eng.grid.n[d];
  }
  m.basis = ladruno_mpm::basisName(eng.par.basis);   // WP-232i: K3 / F1, Contract 2 amended
  // WP-309: the stage's global series (RESULTS/ON_DOMAIN), what the engine already sums:
  // `mpm info summary` always; `mpm condForce` per gridvel in mode A; the `mpm debug
  // contact` tallies in mode F with contact rows. Fixed for the stage.
  {
    static const char *xyz[3] = {"x", "y", "z"};
    std::string mom;
    for (int d = 0; d < nd; d++) mom += std::string(d ? ",P" : "P") + xyz[d];
    m.globals.push_back({"kineticEnergy", "Kinetic energy", "KE", "F*L", "", 0});
    m.globals.push_back({"momentum", "Momentum", mom, "F*t", "", 1});
    m.globals.push_back({"maxSpeed", "Maximum particle speed", "vmax", "L/t", "", 0});
    outGridVels.clear();
    if (theMode != MODE_EXPLICIT && !gridVels.empty()) {
      std::set<std::string> seen;
      bool byName = true;
      for (const GridVel &g : gridVels) {
        byName = byName && !g.name.empty() && g.name.find(',') == std::string::npos &&
                 g.name.find_first_of(" \t") == std::string::npos && seen.insert(g.name).second;
        outGridVels.push_back(g.name);
      }
      if (!byName)
        opserr << "WARNING mpm output -- a gridvel name is empty, repeated or holds a comma or a "
                  "space, so gridvelForce labels its components gridvel<i> (in `mpm gridvel` order)\n";
      std::string comps;
      for (size_t i = 0; i < gridVels.size(); i++) {
        const std::string label = byName ? gridVels[i].name : "gridvel" + std::to_string(i);
        for (int d = 0; d < nd; d++) comps += (comps.empty() ? "" : ",") + label + ".F" + xyz[d];
      }
      m.globals.push_back({"gridvelForce", "Gridvel reaction force", comps, "F",
                           "mpm condForce per gridvel: the force the prescribed nodes take, at the "
                           "last accepted step (0 before the first)", 1});
    }
    outContact = theMode == MODE_EXPLICIT && !eng.contact.empty();
    if (outContact) {
      m.globals.push_back({"contactCounts", "Contact counts",
                           "nRows,accepted,nPair,nApproach,nStick,nZeroNormal,nRefused,nSteps,nApproach2,nGapOpen",
                           "", "mpm debug contact [0-6, 10, 14, 15]: the last step attempt, nSteps cumulative", 0});
      m.globals.push_back({"contactImpulse", "Contact impulse", "Jn,Jt,JnCum,JtCum", "F*t",
                           "mpm debug contact [7, 8, 11, 12]", 0});
      m.globals.push_back({"contactWork", "Contact work", "W,WCum", "F*L",
                           "mpm debug contact [9, 13]: kinetic energy the contact correction removes", 0});
    }
  }
  outLateWarned = false;
  if (unitL == "unspecified" || unitF == "unspecified" || unitT == "unspecified")
    opserr << "WARNING mpm output -- no units declared, so the file says \"unspecified\" and a "
              "viewer cannot convert: call `mpm units <L> <F> <T> -system <id>` (e.g. `mpm units "
              "m kN s -system kN_m_s`) before the stage's first `mpm analyze`, or load a particle "
              "set that declares them\n";
  for (const auto &kv : bodyNames) { m.bodyId.push_back(kv.first); m.bodyName.push_back(kv.second); }
  for (int q : idOrder) {
    m.id.push_back((long long)P.id[q]);
    m.body.push_back(P.body[q]);
    m.mat.push_back(P.mat[q]);
    m.mass.push_back(P.m[q]);
  }
  if (writer->openStage(m, dom->getCommitTag(), dom->getCurrentTime(), err) < 0) return -1;
  stepsSinceOutput = 0;
  nextOutputTime = dom->getCurrentTime();
  return 0;
}

int
LadrunoMPMPattern::writeOutputNow(std::string &err)
{
  Domain *dom = this->getDomain();
  const int nd = eng.ndm(), nv = eng.nv(), nn = nd * nd;
  const ladruno_mpm::Particles &P = eng.P;
  const ladruno_mpm_io::WriterConfig &cfg = writer->config();
  std::vector<long long> ids;
  if ((int)idOrder.size() != P.size()) {
    err = "the particle set changed after its output stage opened (" + std::to_string(idOrder.size()) +
          " rows registered, " + std::to_string(P.size()) + " particles); refused rather than written short";
    return -1;
  }
  ids.reserve(idOrder.size());
  for (int q : idOrder) ids.push_back((long long)P.id[q]);
  std::vector<std::vector<double> > rows(cfg.fields.size());
  for (size_t k = 0; k < cfg.fields.size(); k++) {
    const std::string &f = cfg.fields[k];
    std::vector<double> &r = rows[k];
    for (int q : idOrder) {
      if (f == "POSITION") r.insert(r.end(), &P.x[nd * q], &P.x[nd * q] + nd);
      else if (f == "VELOCITY") r.insert(r.end(), &P.v[nd * q], &P.v[nd * q] + nd);
      else if (f == "STRESS") r.insert(r.end(), &P.sig[nv * q], &P.sig[nv * q] + nv);
      else if (f == "STRAIN") r.insert(r.end(), &P.eps[nv * q], &P.eps[nv * q] + nv);
      else if (f == "VOLUME") r.push_back(P.V[q]);
      else if (f == "GIMP_HALF_LENGTH") r.insert(r.end(), &P.lp[nd * q], &P.lp[nd * q] + nd);
      else if (f == "DEFORMATION_GRADIENT") r.insert(r.end(), &P.F[nn * q], &P.F[nn * q] + nn);
      else if (f == "PORE_PRESSURE") r.push_back(q < (int)P.pw.size() ? P.pw[q] : 0.0);   // WP-232l
    }
  }
  // WP-309: the stage's ON_DOMAIN series rows, in openOutputStage's order. The series are
  // fixed when the stage opens: a contact row or a gridvel added later is not recorded until
  // the next stage, and that is said once rather than left silent.
  if (!outLateWarned && ((theMode == MODE_EXPLICIT && !outContact && !eng.contact.empty()) ||
                         (theMode != MODE_EXPLICIT && gridVels.size() > outGridVels.size()))) {
    outLateWarned = true;
    opserr << "WARNING mpm output -- a contact row or gridvel was added after this output stage "
              "opened, so its global series (contact tallies / gridvelForce) is not in the file "
              "until the next stage (`mpm reset` or a new `mpm output`)\n";
  }
  std::vector<std::vector<double> > grows;
  {
    std::vector<double> sm;
    ladruno_mpm::summary(P, nd, sm);              // [m, P(nd), vmax, KE]: `mpm info summary`
    grows.push_back({sm[nd + 2]});
    grows.push_back(std::vector<double>(sm.begin() + 1, sm.begin() + 1 + nd));
    grows.push_back({sm[nd + 1]});
    if (!outGridVels.empty()) {
      std::vector<double> gf;
      for (const std::string &name : outGridVels) {
        std::vector<double> f;
        std::string e2;
        if (condForce(name, f, e2) < 0 || (int)f.size() != nd) {
          err = "gridvelForce: " + (e2.empty() ? "gridvel '" + name + "' has no force" : e2);
          return -1;
        }
        gf.insert(gf.end(), f.begin(), f.end());
      }
      grows.push_back(gf);
    }
    if (outContact) {
      std::vector<double> t;
      eng.contactQuery(t);                         // the 16 values of `mpm debug contact`
      grows.push_back({t[0], t[1], t[2], t[3], t[4], t[5], t[6], t[10], t[14], t[15]});
      grows.push_back({t[7], t[8], t[11], t[12]});
      grows.push_back({t[9], t[13]});
    }
  }
  if (writer->writeOutput(dom->getCommitTag(), dom->getCurrentTime(), ids, rows, grows, err) < 0) return -1;
  stepsSinceOutput = 0;
  if (cfg.dtOut > 0.0) {
    const double t = dom->getCurrentTime();
    while (nextOutputTime <= t + 1e-12 * std::max(1.0, std::fabs(t))) nextOutputTime += cfg.dtOut;
  }
  return 0;
}

void
LadrunoMPMPattern::injectCommitRefusal(void)
{
  adapter->injected = 1;
}

void
LadrunoMPMPattern::injectStaleRefusal(void)
{
  ladrunoCommitRefusalCounter().fetch_add(1);
}

int
LadrunoMPMPattern::setDebugFailIds(bool commit, const std::vector<long long> &ids, std::string &err)
{
  std::vector<char> &f = commit ? adapter->failCommit : adapter->failTrial;
  if (ids.empty()) {                 // `off`
    f.clear();
    return 0;
  }
  std::vector<char> next((size_t)eng.P.size(), 0);
  for (long long id : ids) {
    int p = -1;
    for (int q = 0; q < eng.P.size() && p < 0; q++)
      if ((long long)eng.P.id[q] == id) p = q;
    if (p < 0) {
      err = "no particle with id " + std::to_string(id);
      return -1;
    }
    next[p] = 1;
  }
  f.swap(next);
  return 0;
}

int
LadrunoMPMPattern::quietSpanAvailable(void) const
{
  const int tok = ladruno_ompQuietBegin();
  ladruno_ompQuietEnd(tok);
  return tok >= 0 ? 1 : 0;
}

// ---------------------------------------------------------------------------
LadrunoMPMPattern *
ladrunoMPMFindHost(Domain *theDomain)
{
  if (theDomain == 0) return 0;
  LoadPatternIter &it = theDomain->getLoadPatterns();
  LoadPattern *p;
  while ((p = it()) != 0)
    if (p->getClassTag() == PATTERN_TAG_LadrunoMPM)
      return static_cast<LadrunoMPMPattern *>(p);
  return 0;
}
