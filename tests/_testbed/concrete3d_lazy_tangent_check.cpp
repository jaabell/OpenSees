// WP-260c2: LadrunoConcrete3DKernel.h lazy tangent == eager tangent, bit for bit.
//
// For every trial of random multi-step strain paths (each step a few Newton-like iterates, then a commit of the last
// one), on a matrix of Params (the default deterministic sub-incrementation, adaptive, refuse, legacy flow, exp tension,
// ctTemper proj, tcTemper none, Duvaut-Lions -eta, IMPL-EX), it runs returnMap twice from the same committed state:
//   eager : returnMap(..., doTangent = true)                      -> sigma, out, status, Dtan6
//   lazy  : returnMap(..., doTangent = true, plan) + planTangent   -> sigma, out, status, Dtan6
// and requires sigma, every State field, the status and the 36 tangent entries to be bit-identical (memcmp), a second
// planTangent on the same plan to give the same bits, and the deferred trial to leave its Dtan6 argument untouched.
// The paths are built to cross every branch planTangent has: a direct return (cap), a sub-incremented chain (eager
// Ceff), a failed return (status != 0), the Duvaut-Lions blend, the tension-dead cut, a crushed point, the IMPL-EX
// secant; the run fails if any branch is never reached.
//
//   g++ -std=c++17 -O2 -ffp-contract=off -I SRC/material/nD c3d_lazy_check.cpp -o c3dlazy && ./c3dlazy
#include "LadrunoConcrete3DKernel.h"
#include <cstdio>
#include <cstring>
#include <cstdint>
#include <random>
#include <string>
#include <vector>

using namespace Ladruno::Concrete3D;

static Params baseParams()
{
    Params p;
    p.E = 30000.0; p.nu = 0.2; p.fc = 30.0; p.ft = 3.0;
    p.e = eccentricityFromKupfer(p.fc, p.ft, 1.16); p.m0 = m0Of(p.fc, p.ft, p.e);
    p.Gf = 0.1; p.Gc = 30.0; p.Df = 0.85; p.As = 2.0;
    p.qh0 = 0.3; p.Hp = 0.01; p.Ah = 0.08; p.Bh = 0.003; p.Ch = 2.0; p.Dh = 1.0e-6;
    p.lch = 50.0; p.lch_ref = 50.0;
    p.tensionLaw = 1; p.flowPotential = 1; p.maxSubIncr = 10; p.compDrive = 1; p.subIncrMode = 0;
    p.omegaDead = 0.998; p.tcTemper = 2; p.ctTemper = 0; p.epsFc = 0.0;
    return p;
}

struct Branches { long direct = 0, chain = 0, failed = 0, dl = 0, cut = 0, crushed = 0, implex = 0, trials = 0; };

static bool sameBytes(const void* a, const void* b, size_t n) { return std::memcmp(a, b, n) == 0; }

static bool sameState(const State& a, const State& b)
{
    return sameBytes(a.eps, b.eps, sizeof a.eps) && sameBytes(a.sig, b.sig, sizeof a.sig) &&
           sameBytes(a.sigEff, b.sigEff, sizeof a.sigEff) && sameBytes(&a.kp, &b.kp, sizeof a.kp) &&
           sameBytes(&a.et_max, &b.et_max, sizeof(double)) && sameBytes(&a.kdt1, &b.kdt1, sizeof(double)) &&
           sameBytes(&a.kdt2, &b.kdt2, sizeof(double)) && sameBytes(&a.kdc, &b.kdc, sizeof(double)) &&
           sameBytes(&a.kdc1, &b.kdc1, sizeof(double)) && sameBytes(&a.kdc2, &b.kdc2, sizeof(double)) &&
           sameBytes(&a.sigtMax, &b.sigtMax, sizeof(double)) && sameBytes(&a.sigcMax, &b.sigcMax, sizeof(double)) &&
           sameBytes(&a.eqc, &b.eqc, sizeof(double)) && sameBytes(&a.etPrev, &b.etPrev, sizeof(double)) &&
           a.subInfo == b.subInfo && sameBytes(&a.wt, &b.wt, sizeof(double)) && sameBytes(&a.wc, &b.wc, sizeof(double)) &&
           sameBytes(&a.dwt, &b.dwt, sizeof(double)) && sameBytes(&a.dwc, &b.dwc, sizeof(double)) &&
           sameBytes(a.depl, b.depl, sizeof a.depl) && sameBytes(&a.dt_n, &b.dt_n, sizeof(double));
}

// one trial, both ways; returns false on any mismatch
static bool trial(const Params& mp, const double strain[6], const State& in, double dt, State& outE, Branches& br,
                  std::string& why)
{
    double sigE[6], seE[6], DE[6][6];
    double wtE = 0, wcE = 0;
    const int stE = returnMap(mp, strain, in, outE, sigE, seE, DE, true, dt, true, &wtE, &wcE);

    State outL; double sigL[6], seL[6], DL[6][6], DL2[6][6], Dsentinel[6][6];
    for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) Dsentinel[i][j] = DL[i][j] = 1234.5 + i * 7 + j;
    double wtL = 0, wcL = 0;
    TangentPlan plan;
    const int stL = returnMap(mp, strain, in, outL, sigL, seL, DL, true, dt, true, &wtL, &wcL, &plan);
    if (!sameBytes(DL, Dsentinel, sizeof DL)) { why = "deferred trial wrote its Dtan6 argument"; return false; }
    if (stE != stL) { why = "status differs"; return false; }
    if (!sameBytes(sigE, sigL, sizeof sigE) || !sameBytes(seE, seL, sizeof seE)) { why = "stress differs"; return false; }
    if (!sameBytes(&wtE, &wtL, sizeof wtE) || !sameBytes(&wcE, &wcL, sizeof wcE)) { why = "damage differs"; return false; }
    if (!sameState(outE, outL)) { why = "State differs"; return false; }
    planTangent(mp, plan, DL);
    if (!sameBytes(DE, DL, sizeof DE)) { why = "tangent differs"; return false; }
    planTangent(mp, plan, DL2);
    if (!sameBytes(DL, DL2, sizeof DL)) { why = "second planTangent differs"; return false; }

    ++br.trials;
    if (plan.kind == TangentPlan::CRUSHED) ++br.crushed;
    else if (plan.kind == TangentPlan::IMPLEX) ++br.implex;
    else {
        if (plan.cap.valid) ++br.direct; else ++br.chain;
        if (plan.status != 0) ++br.failed;
        if (plan.dl) ++br.dl;
        if (plan.cutT) ++br.cut;
    }
    return true;
}

// a random path: nSteps steps of a mean direction (scaled) plus noise, each with nIt iterates; commits the last iterate
static bool runPath(const char* name, const Params& mp, const double dir[6], double stepScale, double noise, int nSteps,
                    int nIt, double dt, unsigned seed, Branches& br, long& fails)
{
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> N(0.0, 1.0);
    State in;
    double eps[6] = {0, 0, 0, 0, 0, 0};
    for (int s = 0; s < nSteps; ++s) {
        double target[6];
        for (int i = 0; i < 6; ++i) target[i] = eps[i] + stepScale * dir[i];
        State out;
        for (int it = 0; it < nIt; ++it) {
            double e[6];
            const double amp = noise * stepScale * (nIt - 1 - it) / (double)(nIt > 1 ? nIt - 1 : 1);
            for (int i = 0; i < 6; ++i) e[i] = target[i] + amp * N(rng);
            std::string why;
            if (!trial(mp, e, in, dt, out, br, why)) {
                std::printf("  FAIL %s step %d iter %d: %s\n", name, s, it, why.c_str());
                ++fails;
                return false;
            }
            if (it == nIt - 1) for (int i = 0; i < 6; ++i) eps[i] = e[i];
        }
        in = out;                    // commit the last iterate (as commitState copies the trial)
    }
    return true;
}

int main()
{
    long fails = 0;
    Branches br;
    struct Cfg { const char* name; Params p; double dt; };
    std::vector<Cfg> cfgs;
    { Params p = baseParams(); cfgs.push_back({"default", p, 0.0}); }
    { Params p = baseParams(); p.subIncrMode = 1; cfgs.push_back({"adaptive", p, 0.0}); }
    { Params p = baseParams(); p.subIncrMode = 2; cfgs.push_back({"refuse", p, 0.0}); }
    { Params p = baseParams(); p.flowPotential = 0; p.Df = 1.0; cfgs.push_back({"legacyFlow", p, 0.0}); }
    { Params p = baseParams(); p.tensionLaw = 0; p.ctTemper = 2; p.tcTemper = 0; cfgs.push_back({"exp+ctproj+tcnone", p, 0.0}); }
    { Params p = baseParams(); p.compDrive = 0; p.ctTemper = 1; cfgs.push_back({"legacyDrive+alphat", p, 0.0}); }
    { Params p = baseParams(); p.eta = 0.5; cfgs.push_back({"eta", p, 0.1}); }
    { Params p = baseParams(); p.implex = true; cfgs.push_back({"implex", p, 1.0}); }
    { Params p = baseParams(); p.epsFc = 0.004; cfgs.push_back({"epsFc", p, 0.0}); }

    // directions (tensor strain components {00,11,22,01,12,02})
    const double uniT[6]  = { 1.0, -0.2, -0.2, 0.0, 0.0, 0.0 };
    const double uniC[6]  = { -1.0, 0.2, 0.2, 0.0, 0.0, 0.0 };
    const double shear[6] = { 0.1, -0.05, 0.0, 1.0, 0.3, -0.2 };
    const double triax[6] = { -1.0, -0.6, -0.6, 0.0, 0.0, 0.0 };
    const double hydT[6]  = { 1.0, 1.0, 1.0, 0.0, 0.0, 0.0 };
    const double mixed[6] = { 0.6, -1.0, 0.1, 0.4, -0.3, 0.2 };
    struct Path { const char* name; const double* dir; double scale; double noise; int steps; int its; };
    const Path paths[] = {
        {"tension-to-open-crack", uniT, 4.0e-5, 0.3, 60, 3},    // cracking, bilinear exhaustion, the dead cut
        {"compression-to-crush", uniC, 2.5e-4, 0.3, 80, 3},     // compressive softening
        {"shear", shear, 1.0e-4, 0.5, 40, 3},
        {"triaxial", triax, 4.0e-4, 0.3, 40, 3},                 // confined: the hardening map, vertex/apex
        {"hydro-tension", hydT, 3.0e-5, 0.2, 30, 3},             // the tension apex/vertex return
        {"mixed-big", mixed, 2.0e-3, 0.5, 15, 3},                // large increments: sub-incrementation, failures
        {"wild", mixed, 5.0e-2, 1.0, 4, 3},                      // wild iterates: return-map failures
    };
    unsigned seed = 260;
    for (const Cfg& c : cfgs) {
        for (const Path& ph : paths) {
            for (int rep = 0; rep < 3; ++rep) {
                std::string nm = std::string(c.name) + "/" + ph.name;
                runPath(nm.c_str(), c.p, ph.dir, ph.scale * (1.0 + 0.5 * rep), ph.noise, ph.steps, ph.its, c.dt, seed++, br,
                        fails);
            }
        }
    }
    // a CRUSHED committed state (omega_c >= omegaDead): strain paths cannot reach it cheaply, so it is set directly
    for (const Cfg& c : cfgs) {
        std::mt19937_64 rng(seed++);
        std::normal_distribution<double> N(0.0, 1.0);
        State in; in.wc = 0.9995; in.wt = 0.3; in.kp = 2.0; in.sigEff[0] = -40.0; in.eps[0] = -0.004;
        for (int k = 0; k < 20; ++k) {
            double e[6]; for (int i = 0; i < 6; ++i) e[i] = in.eps[i] + 1.0e-4 * N(rng);
            State out; std::string why;
            if (!trial(c.p, e, in, c.dt, out, br, why)) { std::printf("  FAIL %s/crushed: %s\n", c.name, why.c_str()); ++fails; break; }
        }
    }
    std::printf("trials %ld: direct %ld, chain %ld, failed %ld, dl %ld, cut %ld, crushed %ld, implex %ld\n", br.trials,
                br.direct, br.chain, br.failed, br.dl, br.cut, br.crushed, br.implex);
    bool cover = br.direct > 0 && br.chain > 0 && br.failed > 0 && br.dl > 0 && br.cut > 0 && br.crushed > 0 &&
                 br.implex > 0;
    if (!cover) std::printf("  FAIL coverage: a planTangent branch was never reached\n");
    if (fails == 0 && cover) { std::printf("LAZY TANGENT CHECK: ALL PASS\n"); return 0; }
    std::printf("LAZY TANGENT CHECK: %ld FAIL\n", fails + (cover ? 0 : 1));
    return 1;
}
