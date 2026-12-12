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

// OPS_LadrunoAEM — the `aem` command driving Mode-F LadrunoAEMPattern.
//
// Subcommands:
//   aem init <tag> [-nf v] [-sf v] [-ground y E mu reboundN] [-visc v]
//                  [-stiffDamp v] [-massDamp v] [-gravity gx gy] [-noCorot]
//   aem block <bid> <thickness> <rho> -verts <nVerts> <x0> <y0> ...
//                  [-E v] [-G v] [-mu v] [-reboundN v]
//   aem fix <bid> <ux> <uy> <rz>
//   aem interface <bi> <bj> <p0x> <p0y> <p1x> <p1y> <nSprings> -E <E> -G <G>
//                  [-concrete <ft> <fc> <epsC0> <epsCu> <tau0> <mu> <resShear> <epsSep> <tSoftEps>]
//                  [-minStiff v] [-shearLocking] [-keepRebarOnSep]
//                  [-rebar <rx> <ry> <area> <ax> <ay> <Es> <Gs> <fy> <fu> <hardening> <epsU> <wShear> <soften>] ...
//   aem criticalTimeStep
//   aem analyze <nSteps> <dt>
//   aem reset
//   aem info <numBlocks|numInterfaces|numSeparated|peakContacts|lastContacts|time|kineticEnergy>
//   aem blockData <disp|vel|centroid|mass> [<bid>]

#include "LadrunoAEMPattern.h"

#include <Domain.h>
#include <LoadPattern.h>
#include <LoadPatternIter.h>
#include <OPS_Globals.h>
#include <classTags.h>
#include <elementAPI.h>

#include <cmath>
#include <cstring>
#include <string>
#include <vector>

namespace {

int fail(const std::string& msg)
{
    opserr << "WARNING aem " << msg.c_str() << "\n";
    return -1;
}

bool readInt(int& out)
{
    if (OPS_GetNumRemainingInputArgs() < 1) return false;
    int num = 1;
    return OPS_GetIntInput(&num, &out) == 0;
}

bool readInts(int n, int* out)
{
    if (OPS_GetNumRemainingInputArgs() < n) return false;
    int num = n;
    return OPS_GetIntInput(&num, out) == 0;
}

bool readDoubles(int n, double* out)
{
    if (OPS_GetNumRemainingInputArgs() < n) return false;
    int num = n;
    return OPS_GetDoubleInput(&num, out) == 0;
}

bool readString(std::string& out)
{
    if (OPS_GetNumRemainingInputArgs() < 1) return false;
    const char* s = OPS_GetString();
    if (s == nullptr) return false;
    out.assign(s);
    return true;
}

int outInt(int x)
{
    int one = 1;
    return OPS_SetIntOutput(&one, &x, true);
}

int outDouble(double x)
{
    int one = 1;
    return OPS_SetDoubleOutput(&one, &x, true);
}

int outDoubles(std::vector<double>& v)
{
    int n = static_cast<int>(v.size());
    if (n == 0) {
        double z = 0.0;
        int zero = 0;
        return OPS_SetDoubleOutput(&zero, &z, false);
    }
    return OPS_SetDoubleOutput(&n, v.data(), false);
}

LadrunoAEMPattern* findAEMPattern(Domain* dom)
{
    if (dom == nullptr) return nullptr;
    LoadPatternIter& it = dom->getLoadPatterns();
    LoadPattern* p = nullptr;
    while ((p = it()) != nullptr) {
        if (p->getClassTag() == PATTERN_TAG_LadrunoAEM) {
            return static_cast<LadrunoAEMPattern*>(p);
        }
    }
    return nullptr;
}

int rejectTrailing(const char* sub)
{
    if (OPS_GetNumRemainingInputArgs() > 0) {
        std::string extra;
        if (readString(extra)) {
            return fail(std::string(sub) + " -- unexpected trailing token '" + extra + "'");
        }
        return fail(std::string(sub) + " -- unexpected trailing argument");
    }
    return 0;
}

int cmdInit(Domain* dom)
{
    int tag = 0;
    if (!readInt(tag)) {
        return fail("init <tag> [-nf v] [-sf v] [-ground y E mu reboundN] [-visc v] "
                    "[-stiffDamp v] [-massDamp v] [-gravity gx gy] [-noCorot]");
    }
    if (findAEMPattern(dom) != nullptr) {
        return fail("init -- Domain already has a LadrunoAEMPattern (one per Domain)");
    }
    if (dom->getLoadPattern(tag) != nullptr) {
        return fail("init -- a LoadPattern with tag " + std::to_string(tag) + " already exists");
    }

    LadrunoAEMContact2DKernel::ContactParams2D cp;
    double gx = 0.0;
    double gy = -9.81;
    double massDamp = 0.0;
    double stiffDamp = 0.0;
    bool corot = true;

    while (OPS_GetNumRemainingInputArgs() > 0) {
        std::string opt;
        if (!readString(opt)) {
            return fail("init -- expected option flag");
        }
        if (opt == "-nf") {
            if (!readDoubles(1, &cp.nf) || !(cp.nf >= 0.0) || !std::isfinite(cp.nf)) {
                return fail("init -nf requires a non-negative finite value");
            }
        } else if (opt == "-sf") {
            if (!readDoubles(1, &cp.sf) || !(cp.sf >= 0.0) || !std::isfinite(cp.sf)) {
                return fail("init -sf requires a non-negative finite value");
            }
        } else if (opt == "-ground") {
            double g[4];
            if (!readDoubles(4, g) || !std::isfinite(g[0]) || !(g[1] > 0.0) ||
                !(g[2] >= 0.0) || !(g[3] >= 1.0)) {
                return fail("init -ground requires <y> <E > 0> <mu >= 0> <reboundN >= 1>");
            }
            cp.hasGround = true;
            cp.groundY = g[0];
            cp.groundE = g[1];
            cp.groundMu = g[2];
            cp.groundReboundN = g[3];
        } else if (opt == "-visc") {
            if (!readDoubles(1, &cp.viscRatio) || !(cp.viscRatio >= 0.0) || !std::isfinite(cp.viscRatio)) {
                return fail("init -visc requires a non-negative finite value");
            }
        } else if (opt == "-stiffDamp") {
            if (!readDoubles(1, &stiffDamp) || !(stiffDamp >= 0.0) || !std::isfinite(stiffDamp)) {
                return fail("init -stiffDamp requires a non-negative finite value");
            }
        } else if (opt == "-massDamp") {
            if (!readDoubles(1, &massDamp) || !(massDamp >= 0.0) || !std::isfinite(massDamp)) {
                return fail("init -massDamp requires a non-negative finite value");
            }
        } else if (opt == "-gravity") {
            double gv[2];
            if (!readDoubles(2, gv) || !std::isfinite(gv[0]) || !std::isfinite(gv[1])) {
                return fail("init -gravity requires <gx> <gy>");
            }
            gx = gv[0];
            gy = gv[1];
        } else if (opt == "-noCorot") {
            corot = false;
        } else {
            return fail("init -- unknown option '" + opt + "'");
        }
    }

    LadrunoAEMPattern* p = new LadrunoAEMPattern(tag);
    p->setContactParams(cp);
    p->setGravity(gx, gy);
    p->setDamping(massDamp, stiffDamp);
    p->setCorotational(corot);

    if (!dom->addLoadPattern(p)) {
        delete p;
        return fail("init -- failed to add LadrunoAEMPattern to Domain");
    }
    return 0;
}

int cmdBlock(LadrunoAEMPattern* h)
{
    int bid = 0;
    double tr[2] = {0.0, 0.0};
    if (!readInt(bid) || !readDoubles(2, tr)) {
        return fail("block <bid> <thickness> <rho> -verts <nVerts> <x0> <y0> ... "
                    "[-E v] [-G v] [-mu v] [-reboundN v]");
    }
    const double thickness = tr[0];
    const double rho = tr[1];

    double E = 25.0e9;
    double G = 10.0e9;
    double mu = 0.5;
    double reboundN = 4.0;
    bool haveVerts = false;
    std::vector<double> verts;

    while (OPS_GetNumRemainingInputArgs() > 0) {
        std::string opt;
        if (!readString(opt)) {
            return fail("block -- expected option flag");
        }
        if (opt == "-verts") {
            int nVerts = 0;
            if (!readInt(nVerts) || nVerts < 3) {
                return fail("block -verts requires <nVerts >= 3> followed by 2*nVerts coordinates");
            }
            verts.resize(static_cast<size_t>(2 * nVerts));
            if (!readDoubles(2 * nVerts, verts.data())) {
                return fail("block -verts requires " + std::to_string(2 * nVerts) + " vertex coordinates");
            }
            haveVerts = true;
        } else if (opt == "-E") {
            if (!readDoubles(1, &E)) return fail("block -E requires a numeric value");
        } else if (opt == "-G") {
            if (!readDoubles(1, &G)) return fail("block -G requires a numeric value");
        } else if (opt == "-mu") {
            if (!readDoubles(1, &mu)) return fail("block -mu requires a numeric value");
        } else if (opt == "-reboundN") {
            if (!readDoubles(1, &reboundN)) return fail("block -reboundN requires a numeric value");
        } else {
            return fail("block -- unknown option '" + opt + "'");
        }
    }

    if (!haveVerts) {
        return fail("block requires -verts <nVerts> <x0> <y0> ...");
    }
    return h->addBlock(bid, thickness, rho, verts, E, G, mu, reboundN);
}

int cmdFix(LadrunoAEMPattern* h)
{
    int args[4];
    if (!readInts(4, args)) {
        return fail("fix <bid> <ux> <uy> <rz>");
    }
    if (rejectTrailing("fix") < 0) return -1;
    return h->fixBlock(args[0], args[1], args[2], args[3]);
}

int cmdInterface(LadrunoAEMPattern* h)
{
    int pair[2];
    double pts[4];
    int nSprings = 0;
    if (!readInts(2, pair) || !readDoubles(4, pts) || !readInt(nSprings)) {
        return fail("interface <bi> <bj> <p0x> <p0y> <p1x> <p1y> <nSprings> -E <E> -G <G> ...");
    }

    LadrunoAEMKernel2D::MatrixMat2D mat;
    bool haveE = false;
    bool haveG = false;
    bool shearLocking = false;
    bool cutRebarOnSep = true;
    std::vector<LadrunoAEMPattern::RebarAdd> rebars;

    while (OPS_GetNumRemainingInputArgs() > 0) {
        std::string opt;
        if (!readString(opt)) {
            return fail("interface -- expected option flag");
        }
        if (opt == "-E") {
            if (!readDoubles(1, &mat.E)) return fail("interface -E requires a numeric value");
            haveE = true;
        } else if (opt == "-G") {
            if (!readDoubles(1, &mat.G)) return fail("interface -G requires a numeric value");
            haveG = true;
        } else if (opt == "-concrete") {
            double c[9];
            if (!readDoubles(9, c)) {
                return fail("interface -concrete requires 9 values: "
                            "<ft> <fc> <epsC0> <epsCu> <tau0> <mu> <resShear> <epsSep> <tSoftEps>");
            }
            mat.kind = LadrunoAEMKernel2D::MAT_CONCRETE;
            mat.ft = c[0];
            mat.fc = c[1];
            mat.eps_c0 = c[2];
            mat.eps_cu = c[3];
            mat.tau0 = c[4];
            mat.mu = c[5];
            mat.res_shear_factor = c[6];
            mat.eps_sep = c[7];
            mat.tension_softening_eps = c[8];
        } else if (opt == "-gf") {
            if (!readDoubles(1, &mat.Gf) || !(mat.Gf > 0.0)) {
                return fail("interface -gf requires Gf > 0");
            }
            mat.kind = LadrunoAEMKernel2D::MAT_CONCRETE;
        } else if (opt == "-wSep") {
            if (!readDoubles(1, &mat.w_sep) || !(mat.w_sep > 0.0)) {
                return fail("interface -wSep requires wSep > 0");
            }
        } else if (opt == "-minStiff") {
            if (!readDoubles(1, &mat.min_stiff_factor) || !(mat.min_stiff_factor >= 0.0)) {
                return fail("interface -minStiff requires a non-negative value");
            }
        } else if (opt == "-shearLocking") {
            shearLocking = true;
        } else if (opt == "-keepRebarOnSep") {
            cutRebarOnSep = false;
        } else if (opt == "-rebar") {
            double r[13];
            if (!readDoubles(13, r)) {
                return fail("interface -rebar requires 13 values: "
                            "<rx> <ry> <area> <ax> <ay> <Es> <Gs> <fy> <fu> <hardening> <epsU> <wShear> <soften>");
            }
            LadrunoAEMPattern::RebarAdd rb;
            rb.pt[0] = r[0];
            rb.pt[1] = r[1];
            rb.area = r[2];
            rb.axis[0] = r[3];
            rb.axis[1] = r[4];
            rb.mat.Es = r[5];
            rb.mat.Gs = r[6];
            rb.mat.fy = r[7];
            rb.mat.fu = r[8];
            rb.mat.hardening = r[9];
            rb.mat.eps_u = r[10];
            rb.mat.shear_weight = r[11];
            rb.mat.softening_factor = r[12];
            rebars.push_back(rb);
        } else {
            return fail("interface -- unknown option '" + opt + "'");
        }
    }

    if (!haveE || !haveG) {
        return fail("interface requires -E <E> and -G <G>");
    }

    const double p0[2] = {pts[0], pts[1]};
    const double p1[2] = {pts[2], pts[3]};
    return h->addInterface(
        pair[0], pair[1], p0, p1, nSprings, mat, shearLocking, cutRebarOnSep, rebars);
}

int cmdModel(LadrunoAEMPattern* h)
{
    std::string opt, path;
    if (!readString(opt) || opt != "-file" || !readString(path)) {
        return fail("model -file <path.aem.h5>");
    }
    if (rejectTrailing("model") < 0) return -1;
    return h->loadModelFile(path);
}

int cmdOutput(LadrunoAEMPattern* h)
{
    if (OPS_GetNumRemainingInputArgs() < 1) {
        return fail("output -file <path.ladruno> [-every N] [-compress lvl] [-flush sec] | output -close");
    }
    ladruno_aem_io::WriterConfig cfg;
    bool closeReq = false;
    while (OPS_GetNumRemainingInputArgs() > 0) {
        std::string opt;
        if (!readString(opt)) return fail("output -- expected option flag");
        if (opt == "-close") {
            closeReq = true;
        } else if (opt == "-file") {
            if (!readString(cfg.path)) return fail("output -file requires a path");
        } else if (opt == "-every") {
            if (!readInt(cfg.every) || cfg.every < 1) return fail("output -every requires >= 1");
        } else if (opt == "-compress") {
            if (!readInt(cfg.compress) || cfg.compress < 0 || cfg.compress > 9) {
                return fail("output -compress requires 0..9");
            }
        } else if (opt == "-flush") {
            if (!readDoubles(1, &cfg.flushSeconds) || !std::isfinite(cfg.flushSeconds)) {
                return fail("output -flush requires a finite seconds value");
            }
        } else {
            return fail("output -- unknown option '" + opt + "'");
        }
    }
    if (closeReq) {
        h->closeOutput();
        return 0;
    }
    if (cfg.path.empty()) {
        return fail("output requires -file <path.ladruno> or -close");
    }
    return h->configureOutput(cfg);
}

int cmdInfo(LadrunoAEMPattern* h)
{
    std::string what;
    if (!readString(what)) {
        return fail("info <numBlocks|numInterfaces|numSeparated|peakContacts|lastContacts|time|kineticEnergy>");
    }
    if (rejectTrailing("info") < 0) return -1;

    if (what == "numBlocks") return outInt(h->numBlocks());
    if (what == "numInterfaces") return outInt(h->numInterfaces());
    if (what == "numSeparated") return outInt(h->numSeparated());
    if (what == "peakContacts") return outInt(h->peakContacts());
    if (what == "lastContacts") return outInt(h->lastContacts());
    if (what == "time") return outDouble(h->currentTime());
    if (what == "kineticEnergy") return outDouble(h->kineticEnergy());
    if (what == "internalEnergy") return outDouble(h->internalEnergy());
    if (what == "gravityWork") return outDouble(h->gravityWork());
    if (what == "contactWork") return outDouble(h->contactWork());
    if (what == "dampingWork") return outDouble(h->dampingWork());
    if (what == "removedEnergy") return outDouble(h->removedEnergy());
    if (what == "relaxCracked") return outInt(h->relaxCracked());
    if (what == "relaxCut") return outInt(h->relaxCut());
    if (what == "energyResidual") return outDouble(h->totalEnergyResidual());
    return fail("info -- unknown query '" + what + "'");
}

int cmdBlockData(LadrunoAEMPattern* h)
{
    std::string kind;
    if (!readString(kind)) {
        return fail("blockData <disp|vel|centroid|mass> [<bid>]");
    }
    int bid = -1;
    if (OPS_GetNumRemainingInputArgs() > 0) {
        if (!readInt(bid) || bid < 0) {
            return fail("blockData -- optional <bid> must be a non-negative integer");
        }
        if (rejectTrailing("blockData") < 0) return -1;
    }

    std::vector<double> out;
    if (h->getBlockData(kind, bid, out) < 0) {
        return fail("blockData -- invalid kind '" + kind + "' or block id out of range");
    }
    return outDoubles(out);
}

}  // namespace

int OPS_LadrunoAEM(void)
{
    Domain* dom = OPS_GetDomain();
    if (dom == nullptr) {
        return fail("-- no Domain");
    }
    if (OPS_GetNumRemainingInputArgs() < 1) {
        return fail("<init|block|fix|interface|criticalTimeStep|analyze|reset|info|blockData> ...");
    }

    std::string sub;
    if (!readString(sub)) {
        return fail("-- expected subcommand");
    }

    if (sub == "init") {
        return cmdInit(dom);
    }

    LadrunoAEMPattern* h = findAEMPattern(dom);
    if (h == nullptr) {
        return fail(sub + " -- no LadrunoAEMPattern in Domain: run `aem init <tag> ...` first");
    }

    if (sub == "model") return cmdModel(h);
    if (sub == "output") return cmdOutput(h);
    if (sub == "block") return cmdBlock(h);
    if (sub == "fix") return cmdFix(h);
    if (sub == "interface") return cmdInterface(h);
    if (sub == "criticalTimeStep") {
        if (rejectTrailing("criticalTimeStep") < 0) return -1;
        return outDouble(h->estimateCriticalDt());
    }
    if (sub == "analyze") {
        int nSteps = 0;
        double dt = 0.0;
        if (!readInt(nSteps) || !readDoubles(1, &dt)) {
            return fail("analyze <nSteps> <dt>");
        }
        if (rejectTrailing("analyze") < 0) return -1;
        if (h->analyze(nSteps, dt) < 0) {
            return -1;
        }
        return outInt(0);
    }
    if (sub == "relax") {
        int maxSteps = 0;
        double dt = 0.0;
        if (!readInt(maxSteps) || !readDoubles(1, &dt)) {
            return fail("relax <maxSteps> <dt> [-tol v] [-keepTime] [-noDamage]");
        }
        double tol = 1.0e-4;
        bool resetTime = true;
        bool commitDamage = true;
        while (OPS_GetNumRemainingInputArgs() > 0) {
            std::string opt;
            if (!readString(opt)) return fail("relax -- expected option flag");
            if (opt == "-tol") {
                if (!readDoubles(1, &tol) || !(tol > 0.0)) return fail("relax -tol requires > 0");
            } else if (opt == "-keepTime") {
                resetTime = false;
            } else if (opt == "-noDamage") {
                commitDamage = false;
            } else {
                return fail("relax -- unknown option '" + opt + "'");
            }
        }
        const int stepsTaken = h->relax(maxSteps, dt, tol, resetTime, commitDamage);
        if (stepsTaken < 0) return -1;
        return outInt(stepsTaken);
    }
    if (sub == "removeInterface") {
        int iid = -1;
        if (!readInt(iid)) return fail("removeInterface <ifaceIdx>");
        if (rejectTrailing("removeInterface") < 0) return -1;
        return h->removeInterface(iid);
    }
    if (sub == "removeBlock") {
        int bid = -1;
        if (!readInt(bid)) return fail("removeBlock <bid>");
        if (rejectTrailing("removeBlock") < 0) return -1;
        return h->removeBlock(bid);
    }
    if (sub == "reset") {
        if (rejectTrailing("reset") < 0) return -1;
        h->reset();
        return 0;
    }
    if (sub == "info") return cmdInfo(h);
    if (sub == "blockData") return cmdBlockData(h);

    return fail("-- unknown subcommand '" + sub + "'");
}
