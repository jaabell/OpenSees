// WP-278: the safe first step of LadrunoSANISAND's default tangent, on the REAL
// material classes (LadrunoSANISAND, its 3D and plane-strain wrappers and
// ManzariDafalias are compiled and linked as they are; only the interpreter,
// LAPACK and a few unrelated materials are stubbed). Built and run by
// tests/test_wp278_sanisand_dual_window_cpp.py, which also compiles sabotaged
// copies of LadrunoSANISAND.cpp and requires this program to fail on each.
//
// Prints one line per check, "ok <name>" or "FAIL <name>"; exit 1 on any FAIL.

#include <cmath>
#include <cstdio>
#include <cstring>
#include <map>
#include <utility>
#include <vector>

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

enum { S_ON = 0, S_ATT = 1, S_WINDOW = 8, S_ARMED = 9, S_REARM = 10 };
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
static bool same(const Row &a, const Row &b)
{ return a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0; }

static void stage(NDMaterial *m, int s)      // `materialState`, the double route
{
    Information info;
    info.theDouble = (double)s;
    m->updateParameter(5, info);
}

struct Case { int scheme; bool ps; };
static NDMaterial *make(const Case &c, int mode)
{
    LadrunoSANISAND proto(1, 264.32, 0.3129, 0.6944, 1.3309, 0.71, 0.027, 0.83, 0.45, 101.0, 0.005,
                          1.3, 0.968, 3.5, 0.05, 5.75, 12.5, 1100.0, 2.0, c.scheme, 2, 1, 1e-7, 1e-7);
    proto.setLadrunoDualTangent(mode, false);
    return proto.getCopy(c.ps ? "PlaneStrain" : "ThreeDimensional");
}
// total strain of a path point: isotropic a (compression), deviatoric b
static Vector eps(const Case &c, double a, double b)
{
    Vector e(c.ps ? 3 : 6);
    if (c.ps) { e(0) = -a + 0.5 * b; e(1) = -a - b; }
    else { e(0) = -a + 0.5 * b; e(1) = -a + 0.5 * b; e(2) = -a - b; }
    return e;
}
static const double ISO = 2.0e-4;
static void gravity(const Case &c, NDMaterial *m)
{
    stage(m, 0);
    for (int i = 1; i <= 5; i++) { m->setTrialStrain(eps(c, ISO * i, 0.0)); m->commitState(); }
}
static void trial(const Case &c, NDMaterial *m, double b) { m->setTrialStrain(eps(c, 5 * ISO, b)); }
// what StaticAnalysis / DirectIntegrationAnalysis do on a FAILED step (WP-278)
static void failedRevert(NDMaterial *m) { LadrunoFailedStepRevertScope s; m->revertToLastCommit(); }

static void run(const Case &c)
{
    snprintf(label, sizeof(label), "scheme%d_%s", c.scheme, c.ps ? "ps" : "3d");

    // ---- 1. window logic against the off and on twins
    NDMaterial *d = make(c, 2), *f = make(c, 0), *o = make(c, 1);
    check(stat(d, S_ARMED) == 0.0, "a fresh point is not armed");
    stage(d, 0);
    d->setTrialStrain(eps(c, ISO, 0.0));
    check(stat(d, S_ARMED) == 0.0, "a stage-0 TRIAL does not arm");
    gravity(c, d); gravity(c, f); gravity(c, o);
    check(stat(d, S_ARMED) == 1.0, "a stage-0 commit arms");
    stage(d, 1); stage(f, 1); stage(o, 1);

    // the hold after the flip: no strain, ops_Dt = 0.1 (so the point is primed)
    ops_Dt = 0.1;
    trial(c, d, 0.0); d->commitState();
    trial(c, f, 0.0); f->commitState();
    trial(c, o, 0.0); o->commitState();
    check(stat(d, S_ARMED) == 1.0, "a hold commit does not close");

    // a failed step: trial, then back
    trial(c, d, 4.0e-4); d->revertToLastCommit(); trial(c, d, 0.0);
    trial(c, f, 4.0e-4); f->revertToLastCommit(); trial(c, f, 0.0);
    trial(c, o, 4.0e-4); o->revertToLastCommit(); trial(c, o, 0.0);
    check(stat(d, S_ARMED) == 1.0, "a cut step does not close");

    // the first real step: off's tangent and state, no dual pass
    trial(c, d, 2.0e-4); trial(c, f, 2.0e-4); trial(c, o, 2.0e-4);
    check(same(tang(d), tang(f)), "in the window the tangent is off's, bit for bit");
    // (IntScheme 2: the first CPPM return here may not be a plain converged one, so
    // on may hand out off's tangent too; the IntScheme-1 cases carry this check.)
    if (c.scheme == 1)
        check(!same(tang(o), tang(f)), "VACUOUS unless on's tangent differs from off's here");
    check(same(sig(d), sig(f)) && same(sig(d), sig(o)), "the stress is off's and on's, bit for bit");
    check(stat(d, S_ATT) == 0.0, "no dual pass ran in the window");
    check(stat(d, S_WINDOW) >= 3.0, "the window's updates are counted in slot 8");
    check(stat(d, S_ON) == 1.0 && stat(f, S_WINDOW) == 0.0 && stat(o, S_WINDOW) == 0.0, "slot 0 and the twins' slot 8");

    // ---- 2. mid-window copies and a mid-window restore keep the window
    NDMaterial *cp = d->getCopy();
    check(stat(cp, S_ARMED) == 1.0, "getCopy() carries the armed flag");
    NDMaterial *ct = ((LadrunoSANISAND *)d)->LadrunoSANISAND::getCopy(c.ps ? "PlaneStrain" : "ThreeDimensional");
    check(stat(ct, S_ARMED) == 1.0 && resp(ct, "tangentMode")[1] == 2.0, "getCopy(type) carries the mode and the armed flag");
    d->revertToLastCommit(); trial(c, d, 0.0);
    f->revertToLastCommit(); trial(c, f, 0.0);
    MemChannel ch;
    d->sendSelf(1, ch);
    NDMaterial *r = c.ps ? (NDMaterial *)new LadrunoSANISANDPlaneStrain() : (NDMaterial *)new LadrunoSANISAND3D();
    FEM_ObjectBroker *nobroker = 0;
    check(r->recvSelf(1, ch, *nobroker) == 0, "the wire round trip");
    check(stat(r, S_ARMED) == 1.0 && resp(r, "tangentMode")[1] == 2.0, "a restore mid-window keeps the mode and the armed flag");
    trial(c, r, 2.0e-4); trial(c, f, 2.0e-4);
    check(same(sig(r), sig(f)) && same(tang(r), tang(f)), "the restored point hands out off's tangent");
    f->revertToLastCommit();

    // ---- 3. the first real commit closes; then it IS on
    trial(c, d, 2.0e-4); d->commitState();
    trial(c, f, 2.0e-4); f->commitState();
    trial(c, o, 2.0e-4); o->commitState();
    check(stat(d, S_ARMED) == 0.0, "the first real plastic commit closes");
    bool eq = true, eqs = true, dif = false;
    for (int k = 2; k <= 8; k++) {
        trial(c, d, 2.0e-4 * k); trial(c, f, 2.0e-4 * k); trial(c, o, 2.0e-4 * k);
        eq = eq && same(tang(d), tang(o));
        dif = dif || !same(tang(d), tang(f));
        eqs = eqs && same(sig(d), sig(f));
        d->commitState(); f->commitState(); o->commitState();
    }
    check(eq && dif, "after the window the tangent is on's, bit for bit, and not off's");
    check(eqs, "the state stays off's");
    check(stat(d, S_ATT) > 0.0, "after the window the dual pass runs");

    // ---- 3b. mode 2: a FAILED step re-opens the safe step; a revert with no real trial does not
    failedRevert(d);
    check(stat(d, S_ARMED) == 0.0 && stat(d, S_REARM) == 0.0, "a revert with no trial since the commit does not re-arm");
    trial(c, d, 2.0e-4 * 9);
    d->revertToLastCommit();                      // a driver's by-design revert: no flag
    check(stat(d, S_ARMED) == 0.0 && stat(d, S_REARM) == 0.0, "a by-design revert (no failed-step flag) does not re-arm");
    trial(c, d, 2.0e-4 * 9); trial(c, f, 2.0e-4 * 9); trial(c, o, 2.0e-4 * 9);
    failedRevert(d); failedRevert(f); failedRevert(o);
    check(stat(d, S_ARMED) == 1.0 && stat(d, S_REARM) == 1.0, "a failed real step re-arms (mode 2), and is counted");
    check(stat(o, S_ARMED) == 0.0 && stat(o, S_REARM) == 0.0 && stat(f, S_REARM) == 0.0, "modes 0 and 1 never re-arm");
    trial(c, d, 2.0e-4 * 9); trial(c, f, 2.0e-4 * 9); trial(c, o, 2.0e-4 * 9);
    check(same(tang(d), tang(f)) && same(sig(d), sig(f)), "the retry runs on off's tangent");
    d->commitState(); f->commitState(); o->commitState();
    check(stat(d, S_ARMED) == 0.0 && stat(d, S_REARM) == 1.0, "the retry's real commit closes it again");
    trial(c, d, 2.0e-4 * 10); trial(c, o, 2.0e-4 * 10);
    check(same(tang(d), tang(o)), "after the retry the tangent is on's again");
    failedRevert(d); failedRevert(o);
    check(stat(d, S_REARM) == 2.0 && stat(d, S_ARMED) == 1.0, "the next failed real step re-arms again");
    trial(c, d, 2.0e-4 * 10); trial(c, o, 2.0e-4 * 10);
    d->commitState(); o->commitState();
    check(stat(d, S_ARMED) == 0.0, "and its retry's real commit closes it again");
    trial(c, d, 2.0e-4 * 11);
    d->revertToLastCommit();                      // by design, after the failed ones above
    check(stat(d, S_ARMED) == 0.0 && stat(d, S_REARM) == 2.0 && !ladrunoFailedStepRevert(),
          "the flag is not left set: a later by-design revert does not re-arm");
    trial(c, d, 2.0e-4 * 10);
    {   // a closed point stays closed over the wire, and older values mean what they meant
        MemChannel c2; d->sendSelf(1, c2);
        r->recvSelf(1, c2, *nobroker);
        check(stat(r, S_ARMED) == 0.0 && resp(r, "tangentMode")[1] == 2.0, "a closed point restores closed, mode 2");
        MemChannel c0; f->sendSelf(1, c0); r->recvSelf(1, c0, *nobroker);
        check(resp(r, "tangentMode")[0] == 0.0 && resp(r, "tangentMode")[1] == 0.0, "0 restores off");
        MemChannel c1; o->sendSelf(1, c1); r->recvSelf(1, c1, *nobroker);
        check(resp(r, "tangentMode")[0] == 1.0 && resp(r, "tangentMode")[1] == 1.0, "1 restores an explicit on");
    }

    // ---- 4. back to stage 0 and a commit re-arms; revertToStart clears (not under ISA)
    stage(d, 0);
    check(stat(d, S_ARMED) == 0.0, "the stage switch alone does not arm");
    trial(c, d, 2.0e-4 * 8); d->commitState();
    check(stat(d, S_ARMED) == 1.0, "a later stage-0 commit re-arms");
    ops_InitialStateAnalysis = true;
    d->revertToStart();
    check(stat(d, S_ARMED) == 1.0, "revertToStart under InitialStateAnalysis keeps the window");
    ops_InitialStateAnalysis = false;
    d->revertToStart();
    check(stat(d, S_ARMED) == 0.0, "revertToStart clears the window");

    // ---- 5. a point that never commits on stage 0 is `on`, bit for bit
    NDMaterial *d2 = make(c, 2), *o2 = make(c, 1);
    stage(d2, 1); stage(o2, 1);
    bool all = true;
    for (int k = 1; k <= 8; k++) {
        Vector e = eps(c, ISO * k, 1.0e-4 * k);
        d2->setTrialStrain(e); o2->setTrialStrain(e);
        all = all && same(tang(d2), tang(o2)) && same(sig(d2), sig(o2));
        d2->commitState(); o2->commitState();
    }
    Row sd = resp(d2, "dualTangentStats"), so = resp(o2, "dualTangentStats");
    check(all && same(sd, so) && sd.size() == 18, "a deck with no stage 0 runs as `on`, bit for bit");   // WP-279: 18 slots

    // ---- 6. the runtime switch: 2 is accepted, 3 refused, the window keeps its place
    NDMaterial *s = make(c, 2);
    gravity(c, s); stage(s, 1);
    Information info;
    info.theDouble = 0.0; s->updateParameter(27401, info);
    check(resp(s, "tangentMode")[1] == 0.0, "setParameter 0");
    info.theDouble = 2.0;
    check(s->updateParameter(27401, info) == 0 && resp(s, "tangentMode")[1] == 2.0, "setParameter 2");
    check(stat(s, S_ARMED) == 1.0, "2 -> 0 -> 2 keeps the window armed");
    info.theDouble = 3.0;
    check(s->updateParameter(27401, info) < 0 && resp(s, "tangentMode")[1] == 2.0, "setParameter 3 is refused");
    info.theDouble = 0.0; s->updateParameter(27401, info);
    trial(c, s, 2.0e-4); s->commitState();
    info.theDouble = 2.0; s->updateParameter(27401, info);
    check(stat(s, S_ARMED) == 0.0, "a real step taken on 0 closes the window too");

    delete d; delete f; delete o; delete cp; delete ct; delete r; delete d2; delete o2; delete s;
}

int main()
{
    const Case cases[4] = { {1, false}, {1, true}, {2, false}, {2, true} };
    for (int i = 0; i < 4; i++) run(cases[i]);
    printf("failures %d\n", failures);
    return failures ? 1 : 0;
}
