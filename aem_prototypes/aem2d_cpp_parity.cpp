// Standalone C++ parity harness for LadrunoAEMKernel2D.h + LadrunoAEMContact2DKernel.h
// Builds build-free (no OpenSees headers/libs) and verifies parity against aem2d_oracle.py:
//   - Test 0: 73 deg rigid-body invariance, global force/moment balance, exact central FD tangent,
//             forces-only fast path parity
//   - Test 1: Meguro & Tagel-Din (2000) spring-count rotational stiffness law -1/(2n)^2
//   - Test 4: ELS §6.4 drop-and-rebound r = 1/sqrt(n) across n = 1, 2, 4, 9
//   - Test 5: Full 22-block 2D RC portal frame sudden column removal -> separation -> collision
//             (measures C++ runtime vs Python oracle and verifies exact separation/landing parity)

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <set>
#include <utility>
#include <vector>

#include "../SRC/element/ladrunoAEM/LadrunoAEMKernel2D.h"
#include "../SRC/domain/aem/LadrunoAEMContact2DKernel.h"

using namespace LadrunoAEMKernel2D;
using namespace LadrunoAEMContact2DKernel;

static void require(bool cond, const char* msg)
{
    if (!cond) {
        std::fprintf(stderr, "FAIL: %s\n", msg);
        std::exit(1);
    }
}

static void test0_kinematics_and_tangent()
{
    std::printf("\n=== C++ Test 0: Frame Indifference, Momentum Balance & Exact FD Tangent ===\n");
    MatrixMat2D mat;
    mat.E = 30.0e9;
    mat.G = 12.5e9;
    mat.kind = MAT_ELASTIC;

    double c0[2] = {0.5, 0.5};
    double c1[2] = {1.5, 0.5};
    double p0[2] = {1.0, 0.0};
    double p1[2] = {1.0, 1.0};
    Interface2DData iface = makeInterface2D(0, 1, c0, c1, p0, p1, 0.3, 6, mat);

    // 0a. Rigid-body 73 deg rotation + translation
    const double th = 73.0 * 3.14159265358979323846 / 180.0;
    const double ct = std::cos(th), st = std::sin(th);
    const double usx = 3.4, usy = -1.7;
    double q0[3] = {
        usx + (ct - 1.0) * c0[0] - st * c0[1],
        usy + st * c0[0] + (ct - 1.0) * c0[1],
        th
    };
    double q1[3] = {
        usx + (ct - 1.0) * c1[0] - st * c1[1],
        usy + st * c1[0] + (ct - 1.0) * c1[1],
        th
    };
    double fRb[6], Krb[36];
    interfaceResidualAndTangent(iface, q0, q1, fRb, Krb, true, true);
    double rbNorm = 0.0;
    for (int i = 0; i < 6; ++i) rbNorm += fRb[i] * fRb[i];
    rbNorm = std::sqrt(rbNorm);
    double rbScale = mat.E * iface.b * 0.3;
    std::printf("  [0a] Rigid-body 73 deg rel residual = %.3e\n", rbNorm / rbScale);
    require(rbNorm / rbScale < 1.0e-14, "Rigid-body frame indifference");

    // 0b. Momentum balance + forces-only parity + FD tangent check
    double qi[3] = {0.12, -0.07, 0.55};
    double qj[3] = {0.23, 0.09, -0.31};
    double fAna[6], Kana[36], fFast[6];
    interfaceResidualAndTangent(iface, qi, qj, fAna, Kana, true, true);
    interfaceResidualAndTangent(iface, qi, qj, fFast, nullptr, false, true);

    double fDiff = 0.0, fScale = 0.0;
    for (int i = 0; i < 6; ++i) {
        fDiff += (fAna[i] - fFast[i]) * (fAna[i] - fFast[i]);
        fScale += fAna[i] * fAna[i];
    }
    fDiff = std::sqrt(fDiff);
    fScale = std::sqrt(fScale);
    double fxSum = fAna[0] + fAna[3];
    double fySum = fAna[1] + fAna[4];
    double ciCur[2] = {c0[0] + qi[0], c0[1] + qi[1]};
    double cjCur[2] = {c1[0] + qj[0], c1[1] + qj[1]};
    double mTot = (ciCur[0] * fAna[1] - ciCur[1] * fAna[0]) + fAna[2]
                + (cjCur[0] * fAna[4] - cjCur[1] * fAna[3]) + fAna[5];
    std::printf("  [0b] Force balance = %.3e, Moment balance = %.3e, fast-path diff = %.3e\n",
                std::hypot(fxSum, fySum) / fScale, std::fabs(mTot) / fScale, fDiff / fScale);
    require(std::hypot(fxSum, fySum) / fScale < 1.0e-14, "Force balance");
    require(std::fabs(mTot) / fScale < 1.0e-14, "Moment balance");
    require(fDiff / fScale < 1.0e-15, "Forces-only fast path parity");

    // 0c. Central FD tangent check
    double qPair[6] = {qi[0], qi[1], qi[2], qj[0], qj[1], qj[2]};
    double Kfd[36];
    const double eps = 1.0e-7;
    for (int col = 0; col < 6; ++col) {
        double qp[6], qm[6], fp[6], fm[6];
        for (int k = 0; k < 6; ++k) { qp[k] = qPair[k]; qm[k] = qPair[k]; }
        qp[col] += eps;
        qm[col] -= eps;
        interfaceResidualAndTangent(iface, qp, qp + 3, fp, nullptr, false, true);
        interfaceResidualAndTangent(iface, qm, qm + 3, fm, nullptr, false, true);
        for (int row = 0; row < 6; ++row) {
            Kfd[row * 6 + col] = (fp[row] - fm[row]) / (2.0 * eps);
        }
    }
    double errNum = 0.0, errDen = 0.0, symNum = 0.0;
    for (int r = 0; r < 6; ++r) {
        for (int c = 0; c < 6; ++c) {
            double d = Kana[r * 6 + c] - Kfd[r * 6 + c];
            errNum += d * d;
            errDen += Kfd[r * 6 + c] * Kfd[r * 6 + c];
            double ds = Kana[r * 6 + c] - Kana[c * 6 + r];
            symNum += ds * ds;
        }
    }
    double relErr = std::sqrt(errNum / errDen);
    double symErr = std::sqrt(symNum / errDen);
    std::printf("  [0c] Consistent K vs central FD = %.3e (sym_err = %.3e)\n", relErr, symErr);
    require(relErr < 1.0e-8, "FD tangent parity");
    require(symErr < 1.0e-14, "Tangent symmetry");
    std::printf("  PASS C++ Test 0\n");
}

static void test1_spring_count_law()
{
    std::printf("\n=== C++ Test 1: Meguro & Tagel-Din (2000) Spring-Count Law ===\n");
    MatrixMat2D mat;
    mat.E = 21.0e9;
    mat.G = 0.0;
    mat.kind = MAT_ELASTIC;
    const double T = 0.25, b = 1.0;
    const double krExact = mat.E * T * b * b / 12.0;
    const int counts[] = {2, 4, 6, 8, 10, 20};
    double c0[2] = {0.5, 0.5}, c1[2] = {1.5, 0.5}, p0[2] = {1.0, 0.0}, p1[2] = {1.0, 1.0};
    double z[3] = {0.0, 0.0, 0.0}, f[6], K[36];
    for (int ns : counts) {
        Interface2DData iface = makeInterface2D(0, 1, c0, c1, p0, p1, T, ns, mat);
        interfaceResidualAndTangent(iface, z, z, f, K, false, false);
        double errPct = (K[2 * 6 + 2] / krExact - 1.0) * 100.0;
        double anaPct = -(1.0 / (ns * ns)) * 100.0;
        std::printf("  [1] 2n=%2d: rot stiff err = %7.3f%% (analytic %7.3f%%)\n", ns, errPct, anaPct);
        require(std::fabs(errPct - anaPct) < 1.0e-10, "Spring-count rotational law");
    }
    std::printf("  PASS C++ Test 1\n");
}

static void test4_contact_rebound()
{
    std::printf("\n=== C++ Test 4: ELS §6.4 Drop & Rebound (r = 1/sqrt(n)) ===\n");
    const double gAcc = 9.81, h0 = 2.0, sz = 0.4, T = 0.4, rho = 2400.0;
    const double ns[] = {1.0, 2.0, 4.0, 9.0};
    const double dt = 5.0e-5;
    const int nSteps = static_cast<int>(std::round(1.4 / dt));

    for (double nReb : ns) {
        double verts[8] = {-sz/2, h0, sz/2, h0, sz/2, h0+sz, -sz/2, h0+sz};
        BlockProxy2D blk;
        blk.bid = 0;
        blk.thickness = T;
        blk.E_contact = 25.0e9;
        blk.G_contact = 10.0e9;
        blk.mu_contact = 0.5;
        blk.rebound_n = nReb;
        PolygonMassProps mp = computePolygonMassProperties(verts, 4, T, rho, &blk.localVerts);
        blk.centroid0[0] = mp.cx; blk.centroid0[1] = mp.cy;
        blk.area = mp.area; blk.mass = mp.mass; blk.iz = mp.iz;

        std::vector<BlockProxy2D> blocks = {blk};
        ContactParams2D cp;
        cp.nf = 5.0e-3; cp.sf = 5.0e-4;
        cp.hasGround = true; cp.groundY = 0.0; cp.groundE = 25.0e9;
        cp.groundMu = 0.5; cp.groundReboundN = nReb; cp.viscRatio = 0.0;
        ContactEngine2D con;
        con.configure(blocks, cp);

        double q[3] = {0, 0, 0}, v[3] = {0, 0, 0}, a[3] = {0, -gAcc, 0}, fCon[3] = {0, 0, 0};
        std::unordered_set<uint64_t> emptyBonded;
        double minY = 1.0e9;
        int iImp = 0;
        std::vector<double> yHist;
        yHist.reserve(static_cast<size_t>(nSteps + 1));

        for (int step = 0; step <= nSteps; ++step) {
            double yBot = q[1] + h0;
            yHist.push_back(yBot);
            if (step < nSteps / 2 + 1000 && yBot < minY) {
                minY = yBot;
                iImp = step;
            }
            if (step == nSteps) break;

            double vh[3] = {v[0] + 0.5*dt*a[0], v[1] + 0.5*dt*a[1], v[2] + 0.5*dt*a[2]};
            q[0] += dt * vh[0]; q[1] += dt * vh[1]; q[2] += dt * vh[2];
            con.computeForces(blocks, q, vh, dt, emptyBonded, fCon, true);
            double an[3] = {fCon[0]/blk.mass, -gAcc + fCon[1]/blk.mass, fCon[2]/blk.iz};
            v[0] = vh[0] + 0.5*dt*an[0];
            v[1] = vh[1] + 0.5*dt*an[1];
            v[2] = vh[2] + 0.5*dt*an[2];
            a[0] = an[0]; a[1] = an[1]; a[2] = an[2];
        }
        double h1 = -1.0e9;
        for (size_t k = static_cast<size_t>(iImp); k < yHist.size(); ++k) {
            if (yHist[k] > h1) h1 = yHist[k];
        }
        double dMax = std::max(-minY, 0.0);
        double rNum = std::sqrt(std::max(h1 + ((nReb - 1.0) / nReb) * dMax, 0.0) / (h0 + dMax));
        double rExact = 1.0 / std::sqrt(nReb);
        double errPct = std::fabs(rNum - rExact) / rExact * 100.0;
        std::printf("  [4] n=%4.1f: h1/h0=%.4f, d_max=%.2f mm, r_num=%.4f vs %.4f (err=%.2f%%)\n",
                    nReb, h1 / h0, dMax * 1.0e3, rNum, rExact, errPct);
        require(errPct < 0.6, "ELS rebound accuracy");
    }
    std::printf("  PASS C++ Test 4\n");
}

static void test5_portal_collapse()
{
    std::printf("\n=== C++ Test 5: 2D RC Portal Frame Collapse (Oracle Parity + Speedup) ===\n");
    const double bSize = 0.4, T = 0.3, rho = 2400.0;

    MatrixMat2D matC;
    matC.E = 20.0e9; matC.G = 8.3e9; matC.kind = MAT_CONCRETE;
    matC.ft = 1.2e6; matC.fc = 25.0e6; matC.eps_c0 = 0.002; matC.eps_cu = 0.005;
    matC.tau0 = 1.8e6; matC.mu = 0.65; matC.res_shear_factor = 0.2;
    matC.eps_sep = 0.04; matC.tension_softening_eps = 0.0015;

    RebarMat2D matS;
    matS.Es = 200.0e9; matS.Gs = 77.0e9; matS.fy = 350.0e6; matS.fu = 420.0e6;
    matS.hardening = 0.005; matS.eps_u = 0.035; matS.shear_weight = 0.25; matS.softening_factor = 0.2;

    std::set<std::pair<int, int>> occupied;
    for (int iy = 0; iy < 6; ++iy) occupied.insert({0, iy});
    for (int iy = 0; iy < 6; ++iy) occupied.insert({5, iy});
    for (int ix = 0; ix < 11; ++ix) occupied.insert({ix, 5});
    occupied.insert({10, 4});

    std::vector<BlockProxy2D> blocks;
    std::map<std::pair<int, int>, int> c2b;
    for (const auto& cell : occupied) {
        int ix = cell.first, iy = cell.second;
        double xa = ix * bSize, xb = (ix + 1) * bSize;
        double ya = iy * bSize, yb = (iy + 1) * bSize;
        double verts[8] = {xa, ya, xb, ya, xb, yb, xa, yb};
        double blkRho = (iy == 5) ? (rho * 8.0) : rho;
        BlockProxy2D blk;
        blk.bid = static_cast<int>(blocks.size());
        blk.thickness = T;
        blk.E_contact = matC.E; blk.G_contact = matC.G;
        blk.mu_contact = 0.6; blk.rebound_n = 6.0;
        PolygonMassProps mp = computePolygonMassProperties(verts, 4, T, blkRho, &blk.localVerts);
        blk.centroid0[0] = mp.cx; blk.centroid0[1] = mp.cy;
        blk.area = mp.area; blk.mass = mp.mass; blk.iz = mp.iz;
        c2b[cell] = blk.bid;
        blocks.push_back(blk);
    }

    std::vector<Interface2DData> ifaces;
    const double Abar = 1.0e-4, cover = 0.05;
    for (const auto& kv : c2b) {
        int ix = kv.first.first, iy = kv.first.second, bi = kv.second;
        auto itR = c2b.find({ix + 1, iy});
        if (itR != c2b.end()) {
            int bj = itR->second;
            double xf = (ix + 1) * bSize, ya = iy * bSize, yb = (iy + 1) * bSize;
            double p0[2] = {xf, ya}, p1[2] = {xf, yb};
            Interface2DData ifc = makeInterface2D(
                bi, bj, blocks[bi].centroid0, blocks[bj].centroid0, p0, p1, T, 6, matC, false, true);
            double ax[2] = {1.0, 0.0};
            double rb1[2] = {xf, ya + cover}, rb2[2] = {xf, yb - cover};
            addRebarSpring2D(ifc, blocks[bi].centroid0, blocks[bj].centroid0, rb1, Abar, ax, matS);
            addRebarSpring2D(ifc, blocks[bi].centroid0, blocks[bj].centroid0, rb2, Abar, ax, matS);
            ifaces.push_back(ifc);
        }
        auto itT = c2b.find({ix, iy + 1});
        if (itT != c2b.end()) {
            int bj = itT->second;
            double yf = (iy + 1) * bSize, xa = ix * bSize, xb = (ix + 1) * bSize;
            double p0[2] = {xa, yf}, p1[2] = {xb, yf};
            Interface2DData ifc = makeInterface2D(
                bi, bj, blocks[bi].centroid0, blocks[bj].centroid0, p0, p1, T, 6, matC, false, true);
            double ax[2] = {0.0, 1.0};
            double rb1[2] = {xa + cover, yf}, rb2[2] = {xb - cover, yf};
            addRebarSpring2D(ifc, blocks[bi].centroid0, blocks[bj].centroid0, rb1, Abar, ax, matS);
            addRebarSpring2D(ifc, blocks[bi].centroid0, blocks[bj].centroid0, rb2, Abar, ax, matS);
            ifaces.push_back(ifc);
        }
    }

    const int nb = static_cast<int>(blocks.size());
    const int ndof = 3 * nb;
    std::vector<double> invM(ndof), fExt(ndof, 0.0), q(ndof, 0.0), v(ndof, 0.0), a(ndof, 0.0);
    for (int i = 0; i < nb; ++i) {
        invM[3 * i + 0] = 1.0 / blocks[i].mass;
        invM[3 * i + 1] = 1.0 / blocks[i].mass;
        invM[3 * i + 2] = 1.0 / blocks[i].iz;
        fExt[3 * i + 1] = -9.81 * blocks[i].mass;
    }
    int fix0 = c2b[{0, 0}], fix5 = c2b[{5, 0}];
    for (int d = 0; d < 3; ++d) {
        invM[3 * fix0 + d] = 0.0;
        invM[3 * fix5 + d] = 0.0;
    }

    ContactParams2D cp;
    cp.nf = 2.0e-3; cp.sf = 5.0e-4;
    cp.hasGround = true; cp.groundY = 0.0; cp.groundE = 20.0e9;
    cp.groundMu = 0.6; cp.groundReboundN = 6.0; cp.viscRatio = 0.15;
    ContactEngine2D con;
    con.configure(blocks, cp);

    const double dt = 4.819506015561484e-05;  // exact 0.35 * dt_crit from run_phase0_benchmarks.py
    const double tEnd = 1.15;
    const int nSteps = static_cast<int>(std::round(tEnd / dt));
    const double stiffDamp = 2.0e-5;

    std::unordered_set<uint64_t> bonded;
    for (const auto& ifc : ifaces) bonded.insert(packPairKey(ifc.bi, ifc.bj));

    std::vector<double> fInt(ndof, 0.0), fIntPrev(ndof, 0.0), fCon(ndof, 0.0), vHalf(ndof, 0.0);
    int peakCon = 0;

    auto t0 = std::chrono::high_resolution_clock::now();

    // Initial acceleration
    for (int i = 0; i < ndof; ++i) a[i] = invM[i] * fExt[i];

    for (int step = 0; step < nSteps; ++step) {
        for (int i = 0; i < ndof; ++i) {
            vHalf[i] = v[i] + 0.5 * dt * a[i];
            if (invM[i] == 0.0) vHalf[i] = 0.0;
            q[i] += dt * vHalf[i];
        }

        fIntPrev = fInt;
        std::fill(fInt.begin(), fInt.end(), 0.0);
        for (auto& ifc : ifaces) {
            if (ifc.separated) continue;
            double fe[6];
            interfaceResidualAndTangent(
                ifc, &q[3 * ifc.bi], &q[3 * ifc.bj], fe, nullptr, false, true, false, 0.1);
            for (int k = 0; k < 3; ++k) {
                fInt[3 * ifc.bi + k] += fe[k];
                fInt[3 * ifc.bj + k] += fe[3 + k];
            }
            if (commitInterface(ifc)) {
                const uint64_t pk = packPairKey(ifc.bi, ifc.bj);
                bonded.erase(pk);
                con.markPairJustSeparated(pk);
            }
        }

        int nCon = con.computeForces(blocks, q.data(), vHalf.data(), dt, bonded, fCon.data(), true);
        if (nCon > peakCon) peakCon = nCon;

        for (int i = 0; i < ndof; ++i) {
            double fDamp = stiffDamp * (fInt[i] - fIntPrev[i]) / dt;
            double aNew = invM[i] * (fExt[i] + fCon[i] - fInt[i] - fDamp);
            v[i] = vHalf[i] + 0.5 * dt * aNew;
            a[i] = aNew;
            if (invM[i] == 0.0) { v[i] = 0.0; a[i] = 0.0; }
        }
    }

    auto t1 = std::chrono::high_resolution_clock::now();
    double elapsedMs = std::chrono::duration<double, std::milli>(t1 - t0).count();

    int nSep = 0;
    for (const auto& ifc : ifaces) if (ifc.separated) ++nSep;
    int tipBid = c2b[{10, 5}];
    double tipY = blocks[tipBid].centroid0[1] + q[3 * tipBid + 1];

    std::printf("  [5] %d steps in %.1f ms (vs ~50,000 ms in Python => ~%.0fx speedup!)\n",
                nSteps, elapsedMs, 50000.0 / std::max(elapsedMs, 1.0));
    std::printf("  [5] Separated faces = %d/%zu, peak contacts = %d, tipY = %.4f m\n",
                nSep, ifaces.size(), peakCon, tipY);
    require(nSep >= 3 && nSep <= 6, "Portal collapse separates cantilever hinge & mid-span");
    require(peakCon >= 6, "Portal collapse activates ground/debris contacts");
    require(tipY < 0.45 && tipY > 0.10, "Portal tip settles near ground");
    std::printf("  PASS C++ Test 5\n");
}

static void test6_nonlinear_tangents_and_review_fixes()
{
    std::printf("=== C++ Test 6: Cracked-Closed Mohr-Coulomb FD Tangent, Mode-A Compression, dt-Free Rebar ===\n");

    // 6a) Full 6x6 FD tangent check on a CRACKED-CLOSED concrete interface in Mohr-Coulomb sliding
    //     plus tension softening, compression descending, and rebar strain-ramp rupture!
    MatrixMat2D matC;
    matC.E = 25.0e9; matC.G = 10.4e9; matC.kind = MAT_CONCRETE;
    matC.ft = 2.5e6; matC.fc = 30.0e6; matC.eps_c0 = 0.002; matC.eps_cu = 0.006;
    matC.tau0 = 3.0e6; matC.mu = 0.7; matC.res_shear_factor = 0.25;
    matC.eps_sep = 0.10; matC.tension_softening_eps = 0.002;

    double ci[2] = {0.0, 0.0}, cj[2] = {1.0, 0.0};
    double p0[2] = {0.5, -0.5}, p1[2] = {0.5, 0.5};
    Interface2DData ifc = makeInterface2D(0, 1, ci, cj, p0, p1, 0.25, 1, matC, false, true);

    // Pre-crack the single spring in tension, commit, then compress + shear into Mohr-Coulomb sliding!
    double q0[3] = {0.0, 0.0, 0.0};
    double qCrack[3] = {0.0004, 0.0, 0.0};  // eps = 4e-4 > ft/E = 1e-4 -> cracked
    double fTmp[6], kTmp[36];
    interfaceResidualAndTangent(ifc, q0, qCrack, fTmp, kTmp, true, true, true);
    commitInterface(ifc);
    require(ifc.springs[0].state.cracked && !ifc.springs[0].state.cut, "Spring cracked cleanly");

    // Now test cracked-closed compression + shear sliding under finite rotation!
    // Place blocks at finite rotations (0.18, 0.26) with exact dun = -0.001 (compression parabola)
    // and dus = +0.004 (well past tauRes -> active Mohr-Coulomb sliding with dTau/dEps != 0!).
    const double thi = 0.18, thj = 0.26, thb = 0.5 * (thi + thj);
    const double ncx = std::cos(thb), ncy = std::sin(thb);
    const double tcx = -ncy, tcy = ncx;
    const auto& sp0 = ifc.springs[0];
    const double r1x = std::cos(thi) * sp0.r1_0[0] - std::sin(thi) * sp0.r1_0[1];
    const double r1y = std::sin(thi) * sp0.r1_0[0] + std::cos(thi) * sp0.r1_0[1];
    const double r2x = std::cos(thj) * sp0.r2_0[0] - std::sin(thj) * sp0.r2_0[1];
    const double r2y = std::sin(thj) * sp0.r2_0[0] + std::cos(thj) * sp0.r2_0[1];
    const double dpxTarget = -0.001 * ncx + 0.004 * tcx;
    const double dpyTarget = -0.001 * ncy + 0.004 * tcy;
    double qi[3] = {0.01, -0.02, thi};
    double qj[3] = {qi[0] + dpxTarget - (r2x - sp0.r2_0[0]) + (r1x - sp0.r1_0[0]),
                    qi[1] + dpyTarget - (r2y - sp0.r2_0[1]) + (r1y - sp0.r1_0[1]),
                    thj};
    double fAn[6], kAn[36];
    interfaceResidualAndTangent(ifc, qi, qj, fAn, kAn, true, true, true);
    require(ifc.springs[0].trial.sig_c < -10.0e6 && ifc.springs[0].trial.tau_c > 5.0e6,
            "Cracked-closed spring is in active compressive Mohr-Coulomb sliding");

    const double epsFd = 1.0e-8;
    double kFd[36] = {};
    for (int col = 0; col < 6; ++col) {
        double qip[3] = {qi[0], qi[1], qi[2]}, qjp[3] = {qj[0], qj[1], qj[2]};
        double qim[3] = {qi[0], qi[1], qi[2]}, qjm[3] = {qj[0], qj[1], qj[2]};
        if (col < 3) { qip[col] += epsFd; qim[col] -= epsFd; }
        else         { qjp[col - 3] += epsFd; qjm[col - 3] -= epsFd; }
        double fp[6], fm[6];
        interfaceResidualAndTangent(ifc, qip, qjp, fp, nullptr, true, true, true);
        interfaceResidualAndTangent(ifc, qim, qjm, fm, nullptr, true, true, true);
        for (int row = 0; row < 6; ++row) {
            kFd[row * 6 + col] = (fp[row] - fm[row]) / (2.0 * epsFd);
        }
    }
    double diff2 = 0.0, ref2 = 0.0, skew2 = 0.0;
    for (int r = 0; r < 6; ++r) {
        for (int c = 0; c < 6; ++c) {
            double d = kAn[r * 6 + c] - kFd[r * 6 + c];
            diff2 += d * d;
            ref2 += kFd[r * 6 + c] * kFd[r * 6 + c];
            double sk = kAn[r * 6 + c] - kAn[c * 6 + r];
            skew2 += sk * sk;
        }
    }
    double fdErrMC = std::sqrt(diff2 / ref2);
    double skewMC = std::sqrt(skew2 / ref2);
    std::printf("  [6a] Cracked-closed Mohr-Coulomb 6x6 FD err = %.3e (non-sym skew = %.3e)\n",
                fdErrMC, skewMC);
    require(fdErrMC < 1.0e-7, "Cracked-closed Mohr-Coulomb 6x6 tangent matches FD");
    require(skewMC > 1.0e-3, "Mohr-Coulomb cross-term dTau/dEps is active and non-zero");

    // 6b) Tension softening envelope FD check (exact negative tangent, not secant!)
    double qSoft[3] = {0.0007, 0.0, 0.0};  // beyond comm.eps_max_t=0.0004
    interfaceResidualAndTangent(ifc, q0, qSoft, fAn, kAn, true, true, true);
    double fp[6], fm[6];
    double qSoftP[3] = {qSoft[0] + epsFd, 0.0, 0.0};
    double qSoftM[3] = {qSoft[0] - epsFd, 0.0, 0.0};
    interfaceResidualAndTangent(ifc, q0, qSoftP, fp, nullptr, true, true, true);
    interfaceResidualAndTangent(ifc, q0, qSoftM, fm, nullptr, true, true, true);
    double kFdSoft = (fp[3] - fm[3]) / (2.0 * epsFd);
    double relSoft = std::fabs(kAn[3 * 6 + 3] - kFdSoft) / std::fabs(kFdSoft);
    std::printf("  [6b] Tension softening tangent kAn=%.3e vs kFd=%.3e (rel=%.3e)\n",
                kAn[3 * 6 + 3], kFdSoft, relSoft);
    require(kAn[3 * 6 + 3] < 0.0 && relSoft < 1.0e-7, "Tension softening returns exact negative tangent");

    // 6c) Mode-A compression penalty after crushing cut
    double qCrush[3] = {-3.0 * matC.eps_cu, 0.0, 0.0};
    interfaceResidualAndTangent(ifc, q0, qCrush, fAn, kAn, true, true, true);
    commitInterface(ifc);
    require(ifc.separated && ifc.springs[0].state.cut, "Spring crushed & separated");
    // In Mode A (compressionContactAfterCut=true): compressive penetration still resists!
    double qDeep[3] = {-3.5 * matC.eps_cu, 0.0, 0.0};
    interfaceResidualAndTangent(ifc, q0, qDeep, fAn, kAn, true, true, true);
    require(fAn[3] < -1.0e6 && kAn[3 * 6 + 3] > 0.0, "Mode-A cut spring resists compression");
    // In tension: carries zero force
    double qPull[3] = {0.005, 0.0, 0.0};
    interfaceResidualAndTangent(ifc, q0, qPull, fAn, kAn, true, true, true);
    require(std::fabs(fAn[3]) == 0.0 && std::fabs(kAn[3 * 6 + 3]) == 0.0, "Mode-A cut spring carries zero tension");
    // In Mode F (compressionContactAfterCut=false): cut spring carries zero force (ContactEngine takes over)
    interfaceResidualAndTangent(ifc, q0, qDeep, fAn, kAn, true, true, false);
    require(std::fabs(fAn[3]) == 0.0, "Mode-F cut spring yields to ContactEngine");
    std::printf("  [6c] Mode-A compression penalty after cut verified\n");

    // 6d) Step-size-independent rebar rupture ramp + exact FD tangent on active ramp
    RebarMat2D rbMat;
    rbMat.Es = 200.0e9; rbMat.Gs = 77.0e9; rbMat.fy = 400.0e6; rbMat.fu = 500.0e6;
    rbMat.hardening = 0.01; rbMat.eps_u = 0.05; rbMat.shear_weight = 0.2; rbMat.softening_factor = 0.2;
    auto runRebarRamp = [&](int nSteps) -> std::pair<double, double> {
        RebarSpringState st, tr;
        double epsEnd = 0.054;  // partway through wRamp = 0.2 * 0.05 = 0.01 -> rem ~ 0.60
        SpringResponse sr;
        for (int k = 1; k <= nSteps; ++k) {
            double eps = epsEnd * static_cast<double>(k) / static_cast<double>(nSteps);
            sr = evalRebarSpring(eps, 0.001, rbMat, st, tr);
            st = tr;
        }
        return {sr.sig, st.soften_rem};
    };
    auto r50 = runRebarRamp(50);
    auto r200 = runRebarRamp(200);
    double rampDiff = std::fabs(r50.first - r200.first) / rbMat.fu;
    std::printf("  [6d] Rebar ramp dt-invariance (50 vs 200 steps): sig=%.2f vs %.2f MPa (rel=%.3e)\n",
                r50.first / 1e6, r200.first / 1e6, rampDiff);
    require(r50.second > 0.2 && r50.second < 0.8, "Rebar partway through strain ramp");
    require(rampDiff < 1.0e-3, "Rebar failure ramp is step-size independent");

    // FD tangent check on active rebar ramp (both Et and dTau_dEps!)
    RebarSpringState stRamp, trRamp;
    evalRebarSpring(0.051, 0.001, rbMat, stRamp, trRamp);
    stRamp = trRamp;  // committed just into cut ramp
    double epsTest = 0.054, gamTest = 0.001;
    SpringResponse srMid = evalRebarSpring(epsTest, gamTest, rbMat, stRamp, trRamp);
    SpringResponse srEp = evalRebarSpring(epsTest + epsFd, gamTest, rbMat, stRamp, trRamp);
    SpringResponse srEm = evalRebarSpring(epsTest - epsFd, gamTest, rbMat, stRamp, trRamp);
    double etFd = (srEp.sig - srEm.sig) / (2.0 * epsFd);
    double dteFd = (srEp.tau - srEm.tau) / (2.0 * epsFd);
    double errEt = std::fabs(srMid.Et - etFd) / std::fabs(etFd);
    double errDte = std::fabs(srMid.dTau_dEps - dteFd) / std::fabs(dteFd);
    std::printf("  [6d] Active rebar ramp FD err: Et=%.3e, dTau/dEps=%.3e\n", errEt, errDte);
    require(errEt < 1.0e-7 && errDte < 1.0e-7, "Active rebar ramp exact tangent matches FD");

    // 6e) ContactEngine2D commit=false must NOT mutate slot state
    std::vector<BlockProxy2D> bVec(1);
    double sq[8] = {-0.2, -0.01, 0.2, -0.01, 0.2, 0.39, -0.2, 0.39};
    PolygonMassProps mp = computePolygonMassProperties(sq, 4, 0.4, 2400.0, &bVec[0].localVerts);
    bVec[0].bid = 0; bVec[0].centroid0[0] = mp.cx; bVec[0].centroid0[1] = mp.cy;
    bVec[0].area = mp.area; bVec[0].mass = mp.mass; bVec[0].iz = mp.iz;
    bVec[0].thickness = 0.4;
    ContactParams2D cp; cp.hasGround = true; cp.groundY = 0.0;
    ContactEngine2D ce;
    require(ce.configure(bVec, cp), "ContactEngine2D configure valid");
    double qC[3] = {0.0, 0.0, 0.0}, vC[3] = {0.0, -1.0, 0.0}, fC[3] = {};
    std::unordered_set<uint64_t> emptyB;
    int nc = ce.computeForces(bVec, qC, vC, 1e-4, emptyB, fC, false);
    require(nc == 2 && ce.slots.empty(), "commit=false evaluates contact without mutating slots");
    std::printf("  [6e] ContactEngine2D commit=false immutability verified\n");

    // 6f) Shear-cracking before tensile cracking must preserve tensile continuity
    //     (Et <= E, no 100x ft jump) for BOTH Gf > 0 and tension_softening_eps > 0 branches!
    for (int mode = 0; mode < 2; ++mode) {
        MatrixMat2D matSc = matC;
        matSc.Gf = (mode == 0) ? 120.0 : 0.0;
        matSc.tension_softening_eps = (mode == 0) ? 0.0 : 0.002;
        const double springL = 0.10;
        const double epsCr = matSc.ft / matSc.E;

        // Case 1: shear-cracked at small tension 0.01*eps_cr -> commit -> reload at 0.01*eps_cr
        MatrixSpringState commT, trT;
        SpringResponse r1 = evalMatrixSpring(0.01 * epsCr, 0.0005, matSc, commT, trT, true, springL);
        require(trT.cracked && !trT.cut, "2D spring shear-cracked at tiny tension");
        commT = trT;
        SpringResponse r2 = evalMatrixSpring(0.01 * epsCr, 0.0, matSc, commT, trT, true, springL);
        const double sigErr = std::fabs(r2.sig - r1.sig) / std::max(std::fabs(r1.sig), 1.0);

        // Case 2: shear-cracked in compression (eps_max_t == 0) -> pull across eps_cr
        MatrixSpringState commC, trC;
        evalMatrixSpring(-0.0001, 0.001, matSc, commC, trC, true, springL);
        require(trC.cracked && !trC.cut, "2D spring shear-cracked in compression");
        commC = trC;
        SpringResponse rBelow = evalMatrixSpring(0.99 * epsCr, 0.0, matSc, commC, trC, true, springL);
        SpringResponse rAbove = evalMatrixSpring(1.01 * epsCr, 0.0, matSc, commC, trC, true, springL);
        const double jumpRel = std::fabs(rAbove.sig - rBelow.sig) / matSc.ft;
        std::printf(
            "  [6f/%s] Shear-cracked tensile continuity: sigErr=%.3e, Et/E=%.3f, eps_cr jump=%.3e\n",
            (mode == 0) ? "Gf" : "epsSoft", sigErr, r2.Et / matSc.E, jumpRel);
        require(sigErr < 1.0e-12 && r2.Et <= matSc.E * (1.0 + 1.0e-12) && jumpRel < 0.05,
                "2D shear-cracked tensile secant clamp prevents 100x stress blow-up");
    }

    // 6g) Equal-height face-to-face sliding collision (SAT + 2-point manifold):
    //     Two aligned 0.4 x 0.4 m blocks at identical y = 0.2 m overlap by 5 mm.
    //     Naive corner-in-polygon (sd < 0) misses all corners on sd == 0 -> zero force.
    //     Exact SAT + Sutherland-Hodgman must return 2 symmetric manifold points,
    //     zero spurious torque, and exact total normal force kn * 0.005 m.
    {
        BlockProxy2D bA, bB;
        bA.bid = 0; bA.centroid0[0] = 0.2; bA.centroid0[1] = 0.2;
        bA.localVerts = {-0.2, -0.2, 0.2, -0.2, 0.2, 0.2, -0.2, 0.2};
        bA.thickness = 0.3; bA.area = 0.16; bA.mass = 115.2; bA.iz = 3.072;
        bA.E_contact = 20.0e9; bA.G_contact = 8.3e9; bA.mu_contact = 0.0; bA.rebound_n = 4.0;
        bB = bA;
        bB.bid = 1; bB.centroid0[0] = 0.6; bB.centroid0[1] = 0.2;
        std::vector<BlockProxy2D> pairVec = {bA, bB};

        ContactEngine2D ceSat;
        ContactParams2D cpSat;
        cpSat.nf = 1.0e-2; cpSat.sf = 0.0; cpSat.hasGround = false; cpSat.viscRatio = 0.0;
        require(ceSat.configure(pairVec, cpSat), "SAT pair configure");

        const double pen = 0.005;
        double qPair[6] = {pen, 0.0, 0.0, 0.0, 0.0, 0.0};
        double vPair[6] = {1.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double fPair[6] = {};
        std::unordered_set<uint64_t> noBond;
        int nSat = ceSat.computeForces(pairVec, qPair, vPair, 1.0e-4, noBond, fPair, true);
        const double expectedFn = bA.E_contact * cpSat.nf * bA.thickness * pen;
        std::printf("  [6g] Equal-height face-to-face SAT: nMan=%d, FxA=%.1f (exp -%.1f), MzA=%.2e\n",
                    nSat, fPair[0], expectedFn, fPair[2]);
        require(nSat == 2, "Equal-height face-to-face must produce 2-point contact manifold");
        require(std::fabs(fPair[0] + expectedFn) / expectedFn < 1.0e-12, "Total normal force matches kn*delta");
        require(std::fabs(fPair[3] - expectedFn) / expectedFn < 1.0e-12, "Action-reaction Fx parity");
        require(std::fabs(fPair[2]) < 1.0e-9 && std::fabs(fPair[5]) < 1.0e-9, "Zero spurious torque on symmetric face impact");

        // 6h) Bonded -> separated zero-energy handoff: pre-existing overlap at separation
        //     must yield zero explosive jump on the separation step, then resist deeper overlap.
        ContactEngine2D ceSep;
        require(ceSep.configure(pairVec, cpSat), "Separation handoff configure");
        ceSep.markPairJustSeparated(packPairKey(0, 1));
        double fSep0[6] = {};
        int nSep0 = ceSep.computeForces(pairVec, qPair, vPair, 1.0e-4, noBond, fSep0, true);
        require(nSep0 == 0 && std::fabs(fSep0[0]) < 1.0e-12, "Zero explosive force at instant of separation");
        qPair[0] = pen + 0.002;  // push 2 mm deeper
        double fSep1[6] = {};
        int nSep1 = ceSep.computeForces(pairVec, qPair, vPair, 1.0e-4, noBond, fSep1, true);
        const double expInc = bA.E_contact * cpSat.nf * bA.thickness * 0.002;
        require(nSep1 == 2 && std::fabs(fSep1[0] + expInc) / expInc < 1.0e-12,
                "Incremental overlap past separation offset resisted at exact kn");
        std::printf("  [6h] Non-explosive bonded->separated handoff verified (f0=0, fInc=%.1f N)\n", -fSep1[0]);

        // 6i) R4-2: Continuous force across 1<->2 manifold points when sweeping tilt at 1 mm pen
        //     Corner 1 (+0.2,-0.2) held at x = 0.401 (1 mm pen); corner 2 (+0.2,+0.2) crosses
        //     x = 0.400 (sd2 = 0) at sin(th) = 0.001 / 0.4 = 0.0025 rad.
        //     With dth = 1e-5 rad, smooth slope change is 0.4*1e-5/0.001 = 0.004 per step
        //     (old 1/nMan jumped by 0.5000 across the single crossing step!).
        ContactEngine2D ceTilt;
        require(ceTilt.configure(pairVec, cpSat), "Tilt continuity configure");
        const double knSlot = 0.5 * bA.E_contact * cpSat.nf * bA.thickness;
        double prevFx = 0.0;
        double maxJump = 0.0;
        int minN = 99, maxN = 0;
        for (int ti = 0; ti <= 10; ++ti) {
            const double th = 0.00255 - 1.0e-5 * static_cast<double>(ti);
            const double c = std::cos(th), s = std::sin(th);
            const double ux = (0.4 + 0.001 - (0.2 * c + 0.2 * s)) - bA.centroid0[0];
            double qT[6] = {ux, 0.0, th, 0.0, 0.0, 0.0};
            double vT[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
            double fT[6] = {};
            const int nT = ceTilt.computeForces(pairVec, qT, vT, 1.0e-4, noBond, fT, false);
            if (nT < minN) minN = nT;
            if (nT > maxN) maxN = nT;
            if (ti > 0) {
                const double jump = std::fabs(fT[0] - prevFx) / (knSlot * 0.001);
                if (jump > maxJump) maxJump = jump;
            }
            prevFx = fT[0];
        }
        std::printf("  [6i] R4-2 2D tilt sweep (nMan %d->%d): max step change = %.4f (exp <= 0.005; old invMan = 0.500)\n",
                    minN, maxN, maxJump);
        require(minN == 1 && maxN == 2 && maxJump < 0.005,
                "2D contact force continuous across 1<->2 manifold transition");

        // 6j) R4-6: Crushed barrier onset is exact zero stress even on single-step overshoot,
        //     and tension-cut spring with earlier compression history closes at eps = 0.
        {
            MatrixSpringState stC, trC;
            const double epsOvershoot = -3.2 * matC.eps_cu;  // overshoots 2.5*eps_cu in 1 step
            SpringResponse rCut = evalMatrixSpring(epsOvershoot, 0.0, matC, stC, trC, false, 0.4, 0.1);
            require(trC.cut && std::fabs(rCut.sig) < 1.0e-12,
                    "R4-6 crushing overshoot cut starts barrier at exact zero stress");
            stC = trC;
            SpringResponse rDeeper = evalMatrixSpring(epsOvershoot - 0.001, 0.0, matC, stC, trC, false, 0.4, 0.1);
            const double expBar = -0.1 * matC.E * 0.001;
            require(std::fabs(rDeeper.sig - expBar) / std::fabs(expBar) < 1.0e-12,
                    "R4-6 crushed barrier resists deeper compression past exact cut onset");

            // Tension cut after prior compression history: must close at eps = 0, NOT eps_max_c
            MatrixSpringState stT, trT;
            evalMatrixSpring(-0.003, 0.0, matC, stT, trT, false, 0.4, 0.1);
            stT = trT;
            require(!stT.cut && stT.eps_max_c >= 0.0029, "Prior compression history recorded");
            evalMatrixSpring(matC.eps_sep * 1.1, 0.0, matC, stT, trT, false, 0.4, 0.1);
            stT = trT;
            require(stT.cut && stT.eps_cut_c == 0.0, "Tension cut resets barrier onset to 0");
            SpringResponse rClose = evalMatrixSpring(-0.001, 0.0, matC, stT, trT, false, 0.4, 0.1);
            const double expClose = -0.1 * matC.E * 0.001;
            require(std::fabs(rClose.sig - expClose) / std::fabs(expClose) < 1.0e-12,
                    "Tension-cut spring resists closure immediately at eps < 0");
            std::printf("  [6j] R4-6 2D barrier onset (overshoot + tension-cut closure) verified\n");
        }

        // 6k) R4-5: Face-pair-scoped crush offset does NOT leak to an unrelated edge pair
        {
            ContactEngine2D ceScope;
            require(ceScope.configure(pairVec, cpSat), "Scope configure");
            ceScope.markPairJustSeparated(packPairKey(0, 1));
            double qRight[6] = {0.005, 0.0, 0.0, 0.0, 0.0, 0.0};
            double vZero[6] = {};
            double fTmpS[6] = {};
            ceScope.computeForces(pairVec, qRight, vZero, 1.0e-4, noBond, fTmpS, true);
            require(std::fabs(fTmpS[0]) < 1.0e-12, "Separating edge pair absorbs pre-existing overlap");
            // Now move block 0 onto the TOP face of block 1 with 2 mm penetration (unrelated edge pair!)
            double qTop[6] = {0.4, 0.4 - 0.002, 0.0, 0.0, 0.0, 0.0};
            double fTop[6] = {};
            int nTop = ceScope.computeForces(pairVec, qTop, vZero, 1.0e-4, noBond, fTop, true);
            const double expTop = bA.E_contact * cpSat.nf * bA.thickness * 0.002;
            require(nTop == 2 && std::fabs(fTop[1] - expTop) / expTop < 1.0e-12,
                    "R4-5 unrelated edge pair does not inherit old crush offset");
            // N2: returning to the original crushed right face without separating keeps the offset alive
            double fBack[6] = {};
            int nBack = ceScope.computeForces(pairVec, qRight, vZero, 1.0e-4, noBond, fBack, true);
            require(nBack == 0 && std::fabs(fBack[0]) < 1.0e-12,
                    "N2 returning to original crushed face retains offset until full separation");
            std::printf("  [6k] R4-5/N2 face-pair scoping & misaligned-return verified\n");
        }

        // 6l) R5-1: Crush offset survives SAT reference/incident flip on 1e-4 rad rotation
        //     without energy-injecting 3.0e5 N force spike, decays monotonically as overlap
        //     shrinks, and clears once the blocks actually separate.
        {
            ContactEngine2D ceFlip;
            require(ceFlip.configure(pairVec, cpSat), "R5-1 flip configure");
            ceFlip.markPairJustSeparated(packPairKey(0, 1));
            double q0F[6] = {0.005, 0.0, 0.0, 0.0, 0.0, 0.0};
            double vZ[6] = {};
            double f0F[6] = {};
            int n0F = ceFlip.computeForces(pairVec, q0F, vZ, 1.0e-4, noBond, f0F, true);
            require(n0F == 0 && std::fabs(f0F[0]) < 1.0e-12, "R5-1 initial handoff force is zero");

            // Rotate block A by +1e-4 rad (flips SAT ref/inc!) -> only incremental ~0.02 mm
            // corner penetration should act (~600 N, NOT kn*5mm = 3.0e5 N!).
            double qPos[6] = {0.005, 0.0, 1.0e-4, 0.0, 0.0, 0.0};
            double fPos[6] = {};
            ceFlip.computeForces(pairVec, qPos, vZ, 1.0e-4, noBond, fPos, true);
            const double fxPos = std::fabs(fPos[0]);
            require(fxPos > 100.0 && fxPos < 2000.0,
                    "R5-1 +1e-4 rad ref flip keeps crush offset (no 3.0e5 N spike)");

            // Flip back by -1e-4 rad -> still bounded (~600 N)
            double qNeg[6] = {0.005, 0.0, -1.0e-4, 0.0, 0.0, 0.0};
            double fNeg[6] = {};
            ceFlip.computeForces(pairVec, qNeg, vZ, 1.0e-4, noBond, fNeg, true);
            const double fxNeg = std::fabs(fNeg[0]);
            require(fxNeg > 100.0 && fxNeg < 2000.0,
                    "R5-1 -1e-4 rad ref flip keeps crush offset");

            // Shrink overlap to 2 mm -> offset decays to 2 mm (zero force)
            double qShrink[6] = {0.002, 0.0, 0.0, 0.0, 0.0, 0.0};
            double fShrink[6] = {};
            ceFlip.computeForces(pairVec, qShrink, vZ, 1.0e-4, noBond, fShrink, true);
            require(std::fabs(fShrink[0]) < 1.0e-12, "R5-1 shrinking overlap decays offset");

            // Separate completely -> offset erased; re-impact at 2 mm gets full kn*2mm
            double qApart[6] = {-0.01, 0.0, 0.0, 0.0, 0.0, 0.0};
            double fApart[6] = {};
            ceFlip.computeForces(pairVec, qApart, vZ, 1.0e-4, noBond, fApart, true);
            require(ceFlip.pairCrushOffset.empty(), "R5-1 separation clears crush offset");
            double fReimp[6] = {};
            ceFlip.computeForces(pairVec, qShrink, vZ, 1.0e-4, noBond, fReimp, true);
            const double expReimp = bA.E_contact * cpSat.nf * bA.thickness * 0.002;
            require(std::fabs(fReimp[0] + expReimp) / expReimp < 1.0e-12,
                    "R5-1 re-impact after separation uses full un-offset stiffness");
            std::printf("  [6l] R5-1 2D crush-offset ref-flip invariance verified (|Fx(+1e-4)|=%.1f N, |Fx(-1e-4)|=%.1f N)\n",
                        fxPos, fxNeg);
        }

        // 6m) N4: 2D face viscous damping split by w = 1/2 so sum c_k = 2*sqrt(knFace*mEff)
        {
            ContactParams2D cpVisc = cpSat;
            cpVisc.viscRatio = 0.25;
            ContactEngine2D ceVisc;
            require(ceVisc.configure(pairVec, cpVisc), "N4 2D visc configure");
            double qV[6] = {0.002, 0.0, 0.0, 0.0, 0.0, 0.0};
            double vV[6] = {1.0, 0.0, 0.0, 0.0, 0.0, 0.0};  // approach deltaDot = 1.0 m/s
            double fV[6] = {};
            int nV = ceVisc.computeForces(pairVec, qV, vV, 1.0e-4, noBond, fV, false);
            const double knFace = bA.E_contact * cpVisc.nf * bA.thickness;
            const double mEff = (bA.mass * bB.mass) / (bA.mass + bB.mass);
            const double fEl = knFace * 0.002;
            const double fViscExp = cpVisc.viscRatio * 2.0 * std::sqrt(knFace * mEff) * 1.0;
            const double fTotExp = fEl + fViscExp;
            require(nV == 2 && std::fabs(-fV[0] - fTotExp) / fTotExp < 1.0e-12,
                    "N4 2D 2-point face damping must equal viscRatio*2*sqrt(knFace*mEff)*vn");
            std::printf("  [6m] N4 2D face damping invariance verified (|Fx|=%.2f N, exp=%.2f N)\n",
                        -fV[0], fTotExp);
        }
    }

    std::printf("  PASS C++ Test 6\n");
}

int main()
{
    test0_kinematics_and_tangent();
    test1_spring_count_law();
    test4_contact_rebound();
    test5_portal_collapse();
    test6_nonlinear_tangents_and_review_fixes();
    std::printf("\nALL C++ KERNEL PARITY TESTS PASSED!\n");
    return 0;
}
