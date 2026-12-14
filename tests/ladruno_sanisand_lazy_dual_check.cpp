// WP-279: LadrunoSANISAND's lazy dual tangent, on the REAL material classes
// (LadrunoSANISAND, its 3D and plane-strain wrappers and ManzariDafalias are compiled and
// linked as they are; only the interpreter, LAPACK and a few unrelated materials are
// stubbed, as in tests/ladruno_sanisand_dual_window_check.cpp, whose preamble this copies).
// Built and run by tests/test_wp279_sanisand_lazy_dual_cpp.py, which also compiles sabotaged
// copies and requires this program to fail on each.
//
// Each check drives the same point three times -- strategy eager (the WP-272 pass in every
// update), lazy (record, compute at the read; the default since WP-280) and adaptive -- through the same
// calls, and requires lazy and adaptive to hand out eager's tangent bit for bit at every
// read: after an update, after a commit (the first read of a LoadControl step), after a
// revert (a retry's first read), after a new update (no stale cache), from a getCopy, across
// a strategy switch and in mode 2's window; and a read to leave the state and the census
// untouched. Plus the census of what was computed, and the adaptive guess.
//
// Prints one line per check, "ok <name>" or "FAIL <name>"; exit 1 on any FAIL.

#include <cmath>
#include <cstdio>
#include <cstring>
#include <map>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>                 // WP-279: the threaded leg (runOmp)
#endif

#include <Channel.h>
#include <DummyStream.h>
#include <ID.h>
#include <Information.h>
#include <Matrix.h>
#include <NDMaterial.h>
#include <Parameter.h>
#include <Response.h>
#include <StandardStream.h>
#include <Vector.h>
#include <classTags.h>
#include <elementAPI.h>


#include <LadrunoMaterialStatus.h>
#include <LadrunoSANISAND.h>
#include <LadrunoSANISAND3D.h>
#include <LadrunoSANISANDPlaneStrain.h>

// ---------------------------------------------------------------- stubs
static StandardStream sserr;
static DummyStream dserr;
OPS_Stream *opserrPtr = &dserr;
thread_local int ladruno_tlInRegion = 0;
// WP-258's thread symbols: the output guard locks, and the loop id is read, only inside a
// threaded region, which this check never enters.
thread_local long long ladruno_tlLoopId = 0;
void ladruno_outputLock(void) {}
void ladruno_outputUnlock(void) {}
double ops_Dt = 0.1;
bool ops_InitialStateAnalysis = false;
void ladrunoConcrete3dResetWarningBudget(void) {}
void ladrunoAsdConcrete3DResetStorage(void) {}

extern "C" {
int OPS_GetNumRemainingInputArgs(void) { return 0; }
int OPS_ResetCurrentInputArg(int) { return 0; }
int OPS_GetIntInput(int *, int *) { return -1; }
int OPS_GetDoubleInput(int *, double *) { return -1; }
int OPS_SetDoubleOutput(int *, double *, bool) { return 0; }
const char *OPS_GetString(void) { return ""; }
void DGESV(int *, int *, double *, int *, int *, double *, int *, int *info) { *info = -99; }
int DGETRF(int *M, int *N, double *A, int *LDA, int *ipiv, int *info)
{
    const int n = *N, ld = *LDA; *info = 0; (void)M;
    for (int k = 0; k < n; k++) {
        int p = k; double big = fabs(A[k + k*ld]);
        for (int i = k + 1; i < n; i++) if (fabs(A[i + k*ld]) > big) { big = fabs(A[i + k*ld]); p = i; }
        ipiv[k] = p + 1;
        if (big == 0.0) { if (*info == 0) *info = k + 1; continue; }
        if (p != k) for (int j = 0; j < n; j++) std::swap(A[k + j*ld], A[p + j*ld]);
        for (int i = k + 1; i < n; i++) {
            A[i + k*ld] /= A[k + k*ld];
            for (int j = k + 1; j < n; j++) A[i + j*ld] -= A[i + k*ld] * A[k + j*ld];
        }
    }
    return 0;
}
int DGETRI(int *N, double *A, int *LDA, int *ipiv, double *, int *, int *info)
{
    const int n = *N, ld = *LDA; *info = 0;
    std::vector<double> X(n * n, 0.0);
    for (int i = 0; i < n; i++) X[i + i*n] = 1.0;
    for (int k = 0; k < n; k++) { int p = ipiv[k] - 1; if (p != k) for (int j = 0; j < n; j++) std::swap(X[k + j*n], X[p + j*n]); }
    for (int c = 0; c < n; c++) {
        for (int i = 0; i < n; i++) { double s = X[i + c*n]; for (int k = 0; k < i; k++) s -= A[i + k*ld] * X[k + c*n]; X[i + c*n] = s; }
        for (int i = n - 1; i >= 0; i--) { double s = X[i + c*n]; for (int k = i + 1; k < n; k++) s -= A[i + k*ld] * X[k + c*n]; X[i + c*n] = s / A[i + i*ld]; }
    }
    for (int j = 0; j < n; j++) for (int i = 0; i < n; i++) A[i + j*ld] = X[i + j*n];
    return 0;
}
#ifndef _WIN32
int dgesv_(int *N, int *NRHS, double *A, int *LDA, int *ipiv, double *B, int *LDB, int *info)
{ DGESV(N, NRHS, A, LDA, ipiv, B, LDB, info); return 0; }
int dgetrf_(int *M, int *N, double *A, int *LDA, int *ipiv, int *info) { return DGETRF(M, N, A, LDA, ipiv, info); }
int dgetri_(int *N, double *A, int *LDA, int *ipiv, double *w, int *lw, int *info) { return DGETRI(N, A, LDA, ipiv, w, lw, info); }
#endif
}

// A datastore-like channel: vectors keyed by size, as FE_Datastore keys them.
struct MemChannel : public Channel {
    std::map<int, std::vector<double> > db;
    char *addToProgram(void) { return 0; }
    int setUpConnection(void) { return 0; }
    int setNextAddress(const ChannelAddress &) { return 0; }
    ChannelAddress *getLastSendersAddress(void) { return 0; }
    int isDatastore(void) { return 1; }
    int sendObj(int, MovableObject &, ChannelAddress *) { return -1; }
    int recvObj(int, MovableObject &, FEM_ObjectBroker &, ChannelAddress *) { return -1; }
    int sendMsg(int, int, const Message &, ChannelAddress *) { return -1; }
    int recvMsg(int, int, Message &, ChannelAddress *) { return -1; }
    int sendMatrix(int, int, const Matrix &, ChannelAddress *) { return -1; }
    int recvMatrix(int, int, Matrix &, ChannelAddress *) { return -1; }
    int sendVector(int, int, const Vector &v, ChannelAddress *)
    {
        std::vector<double> d(v.Size());
        for (int i = 0; i < v.Size(); i++) d[i] = v(i);
        db[v.Size()] = d;
        return 0;
    }
    int recvVector(int, int, Vector &v, ChannelAddress *)
    {
        if (db.find(v.Size()) == db.end()) return -1;
        for (int i = 0; i < v.Size(); i++) v(i) = db[v.Size()][i];
        return 0;
    }
    int sendID(int, int, const ID &, ChannelAddress *) { return -1; }
    int recvID(int, int, ID &, ChannelAddress *) { return -1; }
};

// ---------------------------------------------------------------- driver
static int failures = 0;
static char label[64] = "";
static void check(bool ok, const char *what)
{
    printf("%s %s/%s\n", ok ? "ok" : "FAIL", label, what);
    if (!ok) failures++;
}

enum { S_ON = 0, S_WANTED = 1, S_VALID = 6, S_EAGER = 11, S_REPLAY = 12, S_NEVER = 13,
       S_MISMATCH = 14, S_UNREAD = 15, S_OWED = 16, S_STRATEGY = 17, NSTATS = 18 };
enum { EAGER = 0, LAZY = 1, ADAPTIVE = 2 };
static const double STRATEGY_CODE[3] = { 1.0, 2.0, 0.0 };
static const int STRATEGY_PARAM = 27901;     // LadrunoSanisandDualStrategyParamID
typedef std::vector<double> Row;

static Row resp(NDMaterial *m, const char *name)
{
    const char *argv[1] = { name };
    Response *r = m->setResponse(argv, 1, dserr);
    Row out;
    if (r == 0) return out;
    r->getResponse();
    const Vector &d = r->getInformation().getData();
    for (int i = 0; i < d.Size(); i++) out.push_back(d(i));
    delete r;
    return out;
}
// the census never computes an owed dual (it is not a reader)
static double stat(NDMaterial *m, int k) { Row r = resp(m, "dualTangentStats"); return (k < (int)r.size()) ? r[k] : -99.0; }
static Row tang(NDMaterial *m)
{
    const Matrix &t = m->getTangent();
    Row r;
    for (int i = 0; i < t.noRows(); i++) for (int j = 0; j < t.noCols(); j++) r.push_back(t(i, j));
    return r;
}
static Row sig(NDMaterial *m)
{
    const Vector &s = m->getStress();
    Row r;
    for (int i = 0; i < s.Size(); i++) r.push_back(s(i));
    return r;
}
// the stress, the state vector and the WP-127 census: what a replay must never touch
static Row state(NDMaterial *m)
{
    Row r = sig(m), s = resp(m, "state"), c = resp(m, "substepStats");
    r.insert(r.end(), s.begin(), s.end());
    r.insert(r.end(), c.begin(), c.end());
    return r;
}
static bool same(const Row &a, const Row &b)
{ return a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0; }

static void stage(NDMaterial *m, int s)
{
    Information info;
    info.theDouble = (double)s;
    m->updateParameter(5, info);
}
static int setStrategy(NDMaterial *m, double s)
{
    Information info;
    info.theDouble = s;
    return m->updateParameter(STRATEGY_PARAM, info);
}

struct Case { int scheme; bool ps; };
static NDMaterial *make(const Case &c, int mode, double strategy)
{
    LadrunoSANISAND proto(1, 264.32, 0.3129, 0.6944, 1.3309, 0.71, 0.027, 0.83, 0.45, 101.0, 0.005,
                          1.3, 0.968, 3.5, 0.05, 5.75, 12.5, 1100.0, 2.0, c.scheme, 2, 1, 1e-7, 1e-7);
    proto.setLadrunoDualTangent(mode, false);
    NDMaterial *m = proto.getCopy(c.ps ? "PlaneStrain" : "ThreeDimensional");
    setStrategy(m, strategy);
    return m;
}
static Vector eps(const Case &c, double a, double b)
{
    Vector e(c.ps ? 3 : 6);
    if (c.ps) { e(0) = -a + 0.5 * b; e(1) = -a - b; }
    else { e(0) = -a + 0.5 * b; e(1) = -a + 0.5 * b; e(2) = -a - b; }
    return e;
}
static const double ISO = 2.0e-4, DEV = 2.0e-4;
static void gravity(const Case &c, NDMaterial *m)
{
    stage(m, 0);
    for (int i = 1; i <= 5; i++) { m->setTrialStrain(eps(c, ISO * i, 0.0)); m->commitState(); }
}
static void failedRevert(NDMaterial *m) { LadrunoFailedStepRevertScope s; m->revertToLastCommit(); }

// the same material three times (eager, lazy, adaptive) plus an `off` twin; every
// operation is applied to all four in the same order
struct Trio {
    NDMaterial *m[3];
    NDMaterial *off;
    const Case *c;
    void trial(double k) { for (int i = 0; i < 3; i++) m[i]->setTrialStrain(eps(*c, 5 * ISO, DEV * k));
                           off->setTrialStrain(eps(*c, 5 * ISO, DEV * k)); }
    void commit() { for (int i = 0; i < 3; i++) m[i]->commitState(); off->commitState(); }
    void revert(bool failed) {
        for (int i = 0; i < 3; i++) { if (failed) failedRevert(m[i]); else m[i]->revertToLastCommit(); }
        if (failed) failedRevert(off); else off->revertToLastCommit();
    }
    // read all three: true when lazy and adaptive hand out eager's bits
    bool read(Row *out = 0) {
        Row a = tang(m[EAGER]);
        bool ok = same(a, tang(m[LAZY])) && same(a, tang(m[ADAPTIVE]));
        if (out) *out = a;
        return ok;
    }
    bool states() { Row a = state(m[EAGER]); return same(a, state(m[LAZY])) && same(a, state(m[ADAPTIVE])); }
    double st(int which, int k) { return stat(m[which], k); }
    void del() { for (int i = 0; i < 3; i++) delete m[i]; delete off; }
};
static Trio makeTrio(const Case &c, int mode, bool flip = true)
{
    Trio t;
    t.c = &c;
    for (int i = 0; i < 3; i++) t.m[i] = make(c, mode, STRATEGY_CODE[i]);
    t.off = make(c, 0, 0.0);
    if (flip) {
        for (int i = 0; i < 3; i++) gravity(c, t.m[i]);
        gravity(c, t.off);
        for (int i = 0; i < 3; i++) stage(t.m[i], 1);
        stage(t.off, 1);
    }
    return t;
}

static void run(const Case &c)
{
    snprintf(label, sizeof(label), "scheme%d_%s", c.scheme, c.ps ? "ps" : "3d");
    const bool s1 = (c.scheme == 1);

    // ---- 0. the switch itself
    {
        // WP-280: the construction default is read BEFORE any setStrategy (make() sets one,
        // so the default is checked on a bare copy; the runner unsets the env override)
        LadrunoSANISAND proto(1, 264.32, 0.3129, 0.6944, 1.3309, 0.71, 0.027, 0.83, 0.45, 101.0,
                              0.005, 1.3, 0.968, 3.5, 0.05, 5.75, 12.5, 1100.0, 2.0, c.scheme, 2, 1,
                              1e-7, 1e-7);
        NDMaterial *d = proto.getCopy(c.ps ? "PlaneStrain" : "ThreeDimensional");
        check(stat(d, S_STRATEGY) == 2.0 && resp(d, "dualTangentStats").size() == NSTATS,
              "18 census slots; lazy is the default (WP-280)");
        delete d;
        NDMaterial *m = make(c, 1, 0.0);
        check(stat(m, S_STRATEGY) == 0.0, "strategy 0 (adaptive) is accepted");
        check(setStrategy(m, 2.0) == 0 && stat(m, S_STRATEGY) == 2.0, "strategy 2 is accepted");
        check(setStrategy(m, 3.0) < 0 && stat(m, S_STRATEGY) == 2.0, "strategy 3 is refused");
        delete m;
    }

    // ---- 1. a Newton pattern (LoadControl: the first read of a step follows the commit)
    Trio t = makeTrio(c, 1);
    bool reads = true, states = true, dif = false;
    for (int k = 1; k <= 6; k++) {
        Row r;
        reads = reads && t.read(&r);
        t.trial(k - 0.5);
        reads = reads && t.read(&r);
        dif = dif || !same(r, tang(t.off));
        t.trial(k);
        reads = reads && t.read(&r);
        dif = dif || !same(r, tang(t.off));
        states = states && t.states();
        t.commit();
    }
    check(reads, "Newton pattern: lazy and adaptive hand out eager's bits at every read");
    check(states, "Newton pattern: the state and the census are eager's");
    if (s1)
        check(dif, "VACUOUS unless the dual tangent differs from off's");
    // (IntScheme 2: only a plain converged CPPM return with dGamma > 0 owes a dual, so the
    // per-section counts are IntScheme 1's; IntScheme 2 must show replays over sections 1-5
    // together, checked before t.del() below, and mismatches are 0 under every scheme)
    check(t.st(EAGER, S_MISMATCH) == 0.0 && t.st(LAZY, S_MISMATCH) == 0.0 && t.st(ADAPTIVE, S_MISMATCH) == 0.0,
          "Newton pattern: no replay missed the double pass's bits");
    check(t.st(LAZY, S_EAGER) == 0.0 && (t.st(LAZY, S_REPLAY) > 0.0 || !s1), "lazy computes every dual at a read");
    check(t.st(EAGER, S_REPLAY) == 0.0 && (t.st(EAGER, S_EAGER) > 0.0 || !s1), "eager computes every dual in the update");
    check(t.st(ADAPTIVE, S_EAGER) > 0.0 || !s1, "adaptive runs eagerly after reads");
    check(t.st(EAGER, S_WANTED) == t.st(LAZY, S_WANTED) && t.st(EAGER, S_WANTED) == t.st(ADAPTIVE, S_WANTED),
          "slot 1 counts the same wanted updates under every strategy");

    // ---- 2. reads only after the commit (ModifiedNewton): the record survives the commit
    bool ok2 = true;
    for (int k = 7; k <= 9; k++) {
        t.trial(k - 0.5);
        t.trial(k);
        t.commit();
        ok2 = ok2 && t.read() && t.states();
    }
    check(ok2, "a read after the commit is eager's (the record survives the commit)");

    // ---- 3. a read after a revert (a retry reads the failed trial's tangent before its update)
    t.trial(9.5);
    t.revert(false);
    bool ok3 = t.read() && t.states();
    t.trial(10.0);
    t.revert(true);
    ok3 = ok3 && t.read() && t.states();
    check(ok3, "a read after a revert is eager's (the record survives the revert)");

    // ---- 4. a read after a NEW update is that update's, never the cached one
    Row a, b;
    t.trial(9.3);
    bool ok4 = t.read(&a);
    t.trial(9.9);
    ok4 = ok4 && t.read(&b);
    check(ok4, "a read after a new update is eager's (no stale cache)");
    if (s1)
        check(!same(a, b), "VACUOUS unless the two updates' tangents differ");
    const double nv = t.st(LAZY, S_NEVER);
    t.trial(9.4);
    t.trial(9.8);
    check(t.read(), "two updates, then a read: eager's bits");
    if (s1)
        check(t.st(LAZY, S_NEVER) == nv + 1.0, "the unread record is counted as never read");

    // ---- 5. a read computes once and touches nothing but the tangent cache
    t.trial(10.0);
    {
        const Row before = state(t.m[LAZY]);
        const double rp = t.st(LAZY, S_REPLAY);
        tang(t.m[LAZY]);
        const double rp1 = t.st(LAZY, S_REPLAY);
        tang(t.m[LAZY]);
        check(same(state(t.m[LAZY]), before), "a read leaves the state and the census untouched");
        check(rp1 <= rp + 1.0 && t.st(LAZY, S_REPLAY) == rp1, "a second read of the same update does not replay");
        t.read();
        t.commit();
        check(t.states(), "after the read and the commit the state is eager's");
    }
    // sections 1-5 together, under EVERY scheme: the lazy point replayed (IntScheme 2: at
    // least one plain converged CPPM return with dGamma > 0 owed a dual and was read), never
    // ran an eager pass, and no replay missed the double pass's bits
    check(t.st(LAZY, S_REPLAY) > 0.0 && t.st(LAZY, S_EAGER) == 0.0,
          "sections 1-5: the lazy point replayed, and ran no eager pass");
    check(t.st(EAGER, S_MISMATCH) == 0.0 && t.st(LAZY, S_MISMATCH) == 0.0 && t.st(ADAPTIVE, S_MISMATCH) == 0.0,
          "sections 1-5: no replay missed the double pass's bits");
    t.del();

    // ---- 6. nothing read, nothing computed (ModifiedNewton -initial, explicit)
    Trio u = makeTrio(c, 1);
    for (int k = 1; k <= 8; k++) { u.trial(k); u.commit(); }
    check(u.st(LAZY, S_EAGER) + u.st(LAZY, S_REPLAY) == 0.0 &&
          u.st(ADAPTIVE, S_EAGER) + u.st(ADAPTIVE, S_REPLAY) == 0.0, "no read, no dual computed (lazy, adaptive)");
    check(u.st(EAGER, S_EAGER) > 0.0, "eager computed them anyway");
    check(u.states(), "with no read the state is eager's");
    if (s1) {
        check(u.st(LAZY, S_NEVER) > 0.0 && u.st(ADAPTIVE, S_NEVER) > 0.0, "the records are retired as never read");
        check(u.st(LAZY, S_OWED) == 1.0, "the last update's dual is owed");
    }
    check(u.read(), "the one read, after the commit, is eager's");
    check(u.st(LAZY, S_REPLAY) <= 1.0 && u.st(LAZY, S_OWED) == 0.0, "computed once, on that read");
    check(u.st(LAZY, S_MISMATCH) == 0.0 && u.st(ADAPTIVE, S_MISMATCH) == 0.0,
          "no reads, then one: no replay missed the double pass's bits");

    // ---- 7. adaptive: a read makes the next update eager; no read keeps it lazy; the carry
    {
        const double e0 = u.st(ADAPTIVE, S_EAGER);
        u.trial(8.5);                                // a read came since the last update
        const double e1 = u.st(ADAPTIVE, S_EAGER);
        u.trial(9.0);                                // none since
        const double e2 = u.st(ADAPTIVE, S_EAGER);
        if (s1) {
            check(e1 == e0 + 1.0, "after a read the adaptive update runs eagerly");
            check(e2 == e1, "with no read since, the adaptive update runs lazily");
        }
        u.read();                                    // read the lazy one
        u.trial(9.2);                                // eager (read since), never read
        u.commit();                                  // the read of this step is carried
        const double e3 = u.st(ADAPTIVE, S_EAGER);
        u.trial(9.6);
        if (s1) {
            check(u.st(ADAPTIVE, S_EAGER) == e3 + 1.0,
                  "a read before the commit makes the update after it eager (the carry)");
            check(u.st(ADAPTIVE, S_UNREAD) >= 1.0, "an eager pass nobody read is counted");
        }
        check(u.read(), "adaptive: eager's bits throughout");
        u.commit();
    }

    // ---- 8. getCopy with a dual owed; a switch with a dual owed; revertToStart
    u.trial(9.9);                                    // owed in lazy (no read since)
    {
        NDMaterial *cp = u.m[LAZY]->getCopy();
        check(same(tang(cp), tang(u.m[EAGER])), "a getCopy() taken while a dual is owed hands out eager's tangent");
        if (s1)
            check(u.st(LAZY, S_OWED) == 1.0, "reading the copy leaves the original's dual owed");
        delete cp;
        check(setStrategy(u.m[LAZY], 1.0) == 0, "a runtime switch to eager");
        check(same(tang(u.m[LAZY]), tang(u.m[EAGER])), "a dual owed before the switch is computed at the read");
        setStrategy(u.m[LAZY], 2.0);
    }
    {
        MemChannel ch;
        u.m[LAZY]->sendSelf(1, ch);
        NDMaterial *r = c.ps ? (NDMaterial *)new LadrunoSANISANDPlaneStrain() : (NDMaterial *)new LadrunoSANISAND3D();
        MemChannel ch0;
        u.m[EAGER]->sendSelf(1, ch0);
        NDMaterial *r0 = c.ps ? (NDMaterial *)new LadrunoSANISANDPlaneStrain() : (NDMaterial *)new LadrunoSANISAND3D();
        FEM_ObjectBroker *nobroker = 0;
        check(r->recvSelf(1, ch, *nobroker) == 0 && r0->recvSelf(1, ch0, *nobroker) == 0, "the wire round trip");
        check(stat(r, S_OWED) == 0.0 && same(tang(r), tang(r0)), "a restored point owes nothing and agrees with eager's");
        delete r; delete r0;
    }
    {
        bool nomis = true;
        for (int i = 0; i < 3; i++)
            nomis = nomis && u.st(i, S_MISMATCH) == 0.0;
        check(nomis, "no replay missed the double pass's bits");
    }
    u.trial(10.2);
    for (int i = 0; i < 3; i++) u.m[i]->revertToStart();
    check(u.st(LAZY, S_OWED) == 0.0 && u.read(), "revertToStart clears the owed dual (eager and lazy agree)");
    u.del();

    // ---- 9. mode 2: the window, a hold, a failed step's re-arm -- every read is eager's
    Trio w = makeTrio(c, 2);
    w.trial(0.0); w.commit();                        // the hold after the flip
    bool okw = true;
    for (int k = 1; k <= 5; k++) {
        okw = okw && w.read();
        w.trial(k);
        okw = okw && w.read();
        if (k == 3) {
            w.trial(k + 0.5);
            w.revert(true);                          // re-arms in mode 2
            okw = okw && w.read();
            w.trial(k);
            okw = okw && w.read();
        }
        okw = okw && w.states();
        w.commit();
    }
    check(okw, "mode 2 (the window, a hold, a failed step): every read is eager's");
    bool nomis = true;
    for (int i = 0; i < 3; i++)
        nomis = nomis && w.st(i, S_MISMATCH) == 0.0;
    check(nomis, "mode 2: no replay missed the double pass's bits");
    if (s1)   // IntScheme 2 is gated for replays over sections 1-5 (a plain CPPM return is not guaranteed here)
        check(w.st(LAZY, S_REPLAY) > 0.0, "mode 2: the lazy point replayed");
    w.del();
}

#ifdef _OPENMP
// ---- 10. the threaded loops (the WP-279 hang under 4 threads, #1223): many instances,
// each driven on its own path, in the order Domain::update / the WP-192 tangent loop /
// Domain::commit use -- an update loop, a tangent loop, a second update loop, a commit
// loop and a tangent loop AFTER the commit (where a lazy point replays) -- every loop an
// `omp parallel for`, against a serial twin set driven identically. Every read and every
// state must be the serial twin's bits, under all three strategies and both schemes. Each
// body sets ladruno_tlInRegion, as ladruno_parallelFor does, so the material takes its
// threaded-region branches (Matrix per-thread work areas, the output guard). Built only
// with -fopenmp (the harness probes for it).
static Vector ompEps(const Case &c, int i, int k, double f)
{   // a distinct path per instance (a different deviatoric rate)
    return eps(c, 5 * ISO, DEV * (k - 1 + f) * (1.0 + 0.07 * (i % 9)));
}
static void runOmp()
{
    const int N = 48;
    static const char *SN[3] = { "eager", "lazy", "adaptive" };
    for (int sch = 1; sch <= 2; sch++)
    for (int s = 0; s < 3; s++) {
        const Case c = { sch, false };
        snprintf(label, sizeof(label), "omp_scheme%d", sch);
        std::vector<NDMaterial *> par(N), ser(N);
        for (int i = 0; i < N; i++) {
            par[i] = make(c, 1, STRATEGY_CODE[s]);
            ser[i] = make(c, 1, STRATEGY_CODE[s]);
            gravity(c, par[i]); gravity(c, ser[i]);
            stage(par[i], 1); stage(ser[i], 1);
        }
        std::vector<Row> tp(N), ts(N), tp2(N), ts2(N);
        bool reads = true, states = true;
        for (int k = 1; k <= 8; k++) {
            #pragma omp parallel for schedule(dynamic, 1)
            for (int i = 0; i < N; i++) { ladruno_tlInRegion = 1; par[i]->setTrialStrain(ompEps(c, i, k, 0.5)); }
            #pragma omp parallel for schedule(dynamic, 1)
            for (int i = 0; i < N; i++) { ladruno_tlInRegion = 1; tp[i] = tang(par[i]); }
            #pragma omp parallel for schedule(dynamic, 1)
            for (int i = 0; i < N; i++) { ladruno_tlInRegion = 1; par[i]->setTrialStrain(ompEps(c, i, k, 1.0)); }
            #pragma omp parallel for schedule(dynamic, 1)
            for (int i = 0; i < N; i++) { ladruno_tlInRegion = 1; par[i]->commitState(); }
            #pragma omp parallel for schedule(dynamic, 1)
            for (int i = 0; i < N; i++) { ladruno_tlInRegion = 1; tp2[i] = tang(par[i]); }
            ladruno_tlInRegion = 0;      // back on the main thread (it is thread_local)
            for (int i = 0; i < N; i++) {
                ser[i]->setTrialStrain(ompEps(c, i, k, 0.5));
                ts[i] = tang(ser[i]);
                ser[i]->setTrialStrain(ompEps(c, i, k, 1.0));
                ser[i]->commitState();
                ts2[i] = tang(ser[i]);
            }
            for (int i = 0; i < N; i++) {
                reads = reads && same(tp[i], ts[i]) && same(tp2[i], ts2[i]);
                states = states && same(state(par[i]), state(ser[i]));
            }
        }
        double mis = 0.0, rep = 0.0;
        for (int i = 0; i < N; i++) { mis += stat(par[i], S_MISMATCH); rep += stat(par[i], S_REPLAY); }
        char what[160];
        snprintf(what, sizeof(what), "OpenMP, %s: every read and state is the serial twin's", SN[s]);
        check(reads && states, what);
        snprintf(what, sizeof(what), "OpenMP, %s: no replay missed the double pass's bits", SN[s]);
        check(mis == 0.0 && (s != LAZY || sch != 1 || rep > 0.0), what);
        for (int i = 0; i < N; i++) { delete par[i]; delete ser[i]; }
    }
    snprintf(label, sizeof(label), "omp_scheme1");
    check(omp_get_max_threads() > 1, "OpenMP: more than one thread (else the leg is vacuous)");
}
#endif

int main()
{
    const Case cases[4] = { {1, false}, {1, true}, {2, false}, {2, true} };
    for (int i = 0; i < 4; i++) run(cases[i]);
#ifdef _OPENMP
    omp_set_num_threads(4);
    runOmp();
#endif
    printf("failures %d\n", failures);
    return failures ? 1 : 0;
}
