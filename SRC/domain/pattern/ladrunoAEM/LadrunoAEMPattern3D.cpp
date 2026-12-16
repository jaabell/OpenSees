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

// LadrunoAEMPattern3D — Mode-F LoadPattern-hosted explicit 3D SE(3) AEM engine.

#include "LadrunoAEMPattern3D.h"

#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <OPS_Globals.h>
#include <classTags.h>

#include <algorithm>
#include <atomic>
#include <cmath>

using LadrunoAEMContact3DKernel::BlockProxy3D;
using LadrunoAEMContact3DKernel::ContactParams3D;
using LadrunoAEMContact3DKernel::makeBoxBlockProxy3D;
using LadrunoAEMContact3DKernel::packPairKey3D;
using LadrunoAEMKernel3D::Interface3DData;
using LadrunoAEMKernel3D::MatrixMat3D;
using LadrunoAEMKernel3D::Versor;
using LadrunoAEMKernel3D::addRebarSpring3D;
using LadrunoAEMKernel3D::checkSnapBackGuard;
using LadrunoAEMKernel3D::commitInterface3D;
using LadrunoAEMKernel3D::eulerAxisDrift;
using LadrunoAEMKernel3D::interfaceResidualAndTangent3D;
using LadrunoAEMKernel3D::logSO3;
using LadrunoAEMKernel3D::makeRectFaceInterface3D;
using LadrunoAEMKernel3D::mat3Mul;
using LadrunoAEMKernel3D::mat3TMul;
using LadrunoAEMKernel3D::mat3TVec;
using LadrunoAEMKernel3D::mat3Vec;
using LadrunoAEMKernel3D::matrixFromVersor;
using LadrunoAEMKernel3D::revertInterfaceToStart3D;
using LadrunoAEMKernel3D::revertInterfaceTrial3D;
using LadrunoAEMKernel3D::versorFromVec;
using LadrunoAEMKernel3D::versorMul;
using LadrunoAEMKernel3D::versorNormalize;

namespace {

// Exact constrained spatial inertia projection on the free rotational subspace F:
//   I_s(R) = R * diag(J0) * R^T,  I_FF * omega_F = L_F,  omega_c = 0 for fixed c.
// Eliminates the inconsistent L-mask / omega-mask energy injection on non-spherical
// blocks with partial rotational fixity (R4-1).
inline void solveConstrainedOmegaSpatial(
    const double R[9],
    const double J0[3],
    const bool rFree[3],
    const double Lfree[3],
    double wSpOut[3])
{
    double Is[9];
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
            Is[3 * a + b] = R[3 * a + 0] * R[3 * b + 0] * J0[0] +
                            R[3 * a + 1] * R[3 * b + 1] * J0[1] +
                            R[3 * a + 2] * R[3 * b + 2] * J0[2];
        }
    }
    int fIdx[3];
    int nf = 0;
    for (int c = 0; c < 3; ++c) {
        wSpOut[c] = 0.0;
        if (rFree[c]) fIdx[nf++] = c;
    }
    if (nf == 1) {
        const int a = fIdx[0];
        wSpOut[a] = Lfree[a] / Is[3 * a + a];
    } else if (nf == 2) {
        const int a = fIdx[0], b = fIdx[1];
        const double Iaa = Is[3 * a + a];
        const double Iab = Is[3 * a + b];
        const double Ibb = Is[3 * b + b];
        const double det = Iaa * Ibb - Iab * Iab;
        wSpOut[a] = ( Ibb * Lfree[a] - Iab * Lfree[b]) / det;
        wSpOut[b] = (-Iab * Lfree[a] + Iaa * Lfree[b]) / det;
    } else if (nf == 3) {
        double Pi[3];
        mat3TVec(R, Lfree, Pi);
        const double wb[3] = {Pi[0] / J0[0], Pi[1] / J0[1], Pi[2] / J0[2]};
        mat3Vec(R, wb, wSpOut);
    }
}

}  // namespace

LadrunoAEMPattern3D::LadrunoAEMPattern3D(int tag)
    : LoadPattern(tag, PATTERN_TAG_LadrunoAEM3D)
{
}

LadrunoAEMPattern3D::LadrunoAEMPattern3D()
    : LoadPattern(0, PATTERN_TAG_LadrunoAEM3D)
{
}

LadrunoAEMPattern3D::~LadrunoAEMPattern3D()
{
    if (writer_) {
        writer_->close();
    }
}

void
LadrunoAEMPattern3D::applyLoad(double /*pseudoTime*/)
{
    // Mode-F standalone explicit engine driven by `aem analyze` / `aem relax`.
}

int
LadrunoAEMPattern3D::sendSelf(int /*commitTag*/, Channel& /*theChannel*/)
{
    opserr << "ERROR LadrunoAEMPattern3D::sendSelf -- serialization is not implemented yet\n";
    return -1;
}

int
LadrunoAEMPattern3D::recvSelf(int /*commitTag*/,
                              Channel& /*theChannel*/,
                              FEM_ObjectBroker& /*theBroker*/)
{
    opserr << "ERROR LadrunoAEMPattern3D::recvSelf -- serialization is not implemented yet\n";
    return -1;
}

void
LadrunoAEMPattern3D::Print(OPS_Stream& s, int /*flag*/)
{
    s << "LadrunoAEMPattern3D tag: " << this->getTag()
      << " blocks: " << static_cast<int>(blocks_.size())
      << " interfaces: " << static_cast<int>(ifaces_.size())
      << " separated: " << this->numSeparated()
      << " time: " << currentTime_ << "\n";
}

LoadPattern*
LadrunoAEMPattern3D::getCopy(void)
{
    LadrunoAEMPattern3D* cp = new LadrunoAEMPattern3D(this->getTag());
    cp->blocks_ = blocks_;
    cp->ifaces_ = ifaces_;
    cp->fixedDofs_ = fixedDofs_;
    cp->blockActive_ = blockActive_;
    cp->u_ = u_;
    cp->q_ = q_;
    cp->v_ = v_;
    cp->omegaBody_ = omegaBody_;
    cp->initVel6_ = initVel6_;
    cp->fInt_ = fInt_;
    cp->fIntPrev_ = fIntPrev_;
    cp->fCon_ = fCon_;
    cp->fConPrev_ = fConPrev_;
    cp->fDampPrev_ = fDampPrev_;
    cp->fTotPrev_ = fTotPrev_;
    cp->bondedCounts_ = bondedCounts_;
    cp->bondedPairs_ = bondedPairs_;
    cp->contactParams_ = contactParams_;
    cp->contactConfigured_ = false;
    cp->stepped_ = stepped_;
    cp->g_[0] = g_[0];
    cp->g_[1] = g_[1];
    cp->g_[2] = g_[2];
    cp->massDamp_ = massDamp_;
    cp->stiffDamp_ = stiffDamp_;
    cp->currentTime_ = currentTime_;
    cp->totalSteps_ = totalSteps_;
    cp->peakContacts_ = peakContacts_;
    cp->lastContacts_ = lastContacts_;
    cp->internalEnergy_ = internalEnergy_;
    cp->gravityWork_ = gravityWork_;
    cp->contactWork_ = contactWork_;
    cp->dampingWork_ = dampingWork_;
    cp->removedEnergy_ = removedEnergy_;
    cp->initialKE_ = initialKE_;
    cp->hasInitialKE_ = hasInitialKE_;
    cp->relaxCracked_ = relaxCracked_;
    cp->relaxCut_ = relaxCut_;
    return cp;
}

int
LadrunoAEMPattern3D::configureOutput(const ladruno_aem_io::WriterConfig& cfg)
{
    if (!ladruno_aem_io::hdf5Available()) {
        opserr << "WARNING LadrunoAEMPattern3D::configureOutput -- built without HDF5\n";
        return -1;
    }
    if (cfg.path.empty()) {
        opserr << "WARNING LadrunoAEMPattern3D::configureOutput -- output path is empty\n";
        return -1;
    }
    if (cfg.every < 1) {
        opserr << "WARNING LadrunoAEMPattern3D::configureOutput -- -every must be >= 1\n";
        return -1;
    }
    if (cfg.compress < 0 || cfg.compress > 9) {
        opserr << "WARNING LadrunoAEMPattern3D::configureOutput -- -compress must be in [0, 9]\n";
        return -1;
    }
    if (writer_) {
        writer_->close();
    } else {
        writer_.reset(new ladruno_aem_io::AEMWriter());
    }
    std::string err;
    if (writer_->open(cfg, 3, err) < 0) {
        opserr << "WARNING LadrunoAEMPattern3D::configureOutput -- " << err.c_str() << "\n";
        writer_.reset();
        return -1;
    }
    return 0;
}

void
LadrunoAEMPattern3D::closeOutput()
{
    if (writer_) {
        writer_->close();
        writer_.reset();
    }
}

void
LadrunoAEMPattern3D::setContactParams(const ContactParams3D& params)
{
    contactParams_ = params;
    contactConfigured_ = false;
}

int
LadrunoAEMPattern3D::addBoxBlock(int bid,
                                 double cx, double cy, double cz,
                                 double dx, double dy, double dz,
                                 double rho,
                                 double E,
                                 double G,
                                 double mu,
                                 double reboundN,
                                 const double* initVel6)
{
    if (bid != static_cast<int>(blocks_.size())) {
        opserr << "WARNING LadrunoAEMPattern3D::addBoxBlock -- expected sequential block id "
               << static_cast<int>(blocks_.size()) << ", got " << bid << "\n";
        return -1;
    }
    if (!(dx > 0.0) || !(dy > 0.0) || !(dz > 0.0) || !(rho > 0.0) ||
        !std::isfinite(cx) || !std::isfinite(cy) || !std::isfinite(cz) ||
        !std::isfinite(dx) || !std::isfinite(dy) || !std::isfinite(dz) || !std::isfinite(rho)) {
        opserr << "WARNING LadrunoAEMPattern3D::addBoxBlock -- box dimensions and rho must be positive finite values\n";
        return -1;
    }
    if (!(E > 0.0) || !(G >= 0.0) || !(mu >= 0.0) || !(reboundN >= 1.0)) {
        opserr << "WARNING LadrunoAEMPattern3D::addBoxBlock -- invalid contact material properties\n";
        return -1;
    }

    BlockProxy3D bp = makeBoxBlockProxy3D(bid, cx, cy, cz, dx, dy, dz, rho, E, G, mu, reboundN);
    blocks_.push_back(bp);
    blockActive_.push_back(1);
    for (int k = 0; k < 6; ++k) fixedDofs_.push_back(0);
    for (int k = 0; k < 3; ++k) u_.push_back(0.0);
    q_.push_back(Versor{});

    double iv[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    if (initVel6 != nullptr) {
        for (int k = 0; k < 6; ++k) {
            if (!std::isfinite(initVel6[k])) {
                opserr << "WARNING LadrunoAEMPattern3D::addBoxBlock -- non-finite initial velocity\n";
                return -1;
            }
            iv[k] = initVel6[k];
        }
    }
    for (int k = 0; k < 3; ++k) v_.push_back(iv[k]);
    for (int k = 0; k < 3; ++k) omegaBody_.push_back(iv[3 + k]);
    for (int k = 0; k < 6; ++k) initVel6_.push_back(iv[k]);
    for (int k = 0; k < 6; ++k) {
        fInt_.push_back(0.0);
        fIntPrev_.push_back(0.0);
        fCon_.push_back(0.0);
        fConPrev_.push_back(0.0);
        fDampPrev_.push_back(0.0);
        fTotPrev_.push_back(0.0);
    }

    contactConfigured_ = false;
    return 0;
}

int
LadrunoAEMPattern3D::fixBlock(int bid, int ux, int uy, int uz, int rx, int ry, int rz)
{
    if (bid < 0 || bid >= static_cast<int>(blocks_.size())) {
        opserr << "WARNING LadrunoAEMPattern3D::fixBlock -- block id " << bid << " out of range\n";
        return -1;
    }
    const size_t base = static_cast<size_t>(6 * bid);
    fixedDofs_[base + 0] = (ux != 0) ? 1 : 0;
    fixedDofs_[base + 1] = (uy != 0) ? 1 : 0;
    fixedDofs_[base + 2] = (uz != 0) ? 1 : 0;
    fixedDofs_[base + 3] = (rx != 0) ? 1 : 0;
    fixedDofs_[base + 4] = (ry != 0) ? 1 : 0;
    fixedDofs_[base + 5] = (rz != 0) ? 1 : 0;
    // Project any initial velocity onto the constrained subspace so fixed DOFs start at 0.
    const size_t ui = static_cast<size_t>(bid);
    for (int c = 0; c < 3; ++c) {
        if (fixedDofs_[base + static_cast<size_t>(c)]) {
            v_[3 * ui + static_cast<size_t>(c)] = 0.0;
        }
    }
    if (fixedDofs_[base + 3] || fixedDofs_[base + 4] || fixedDofs_[base + 5]) {
        double R[9], wSp[3];
        matrixFromVersor(q_[ui], R);
        mat3Vec(R, &omegaBody_[3 * ui], wSp);
        if (fixedDofs_[base + 3]) wSp[0] = 0.0;
        if (fixedDofs_[base + 4]) wSp[1] = 0.0;
        if (fixedDofs_[base + 5]) wSp[2] = 0.0;
        mat3TVec(R, wSp, &omegaBody_[3 * ui]);
    }
    return 0;
}

int
LadrunoAEMPattern3D::addRectInterface(int bi,
                                      int bj,
                                      const double faceCenter[3],
                                      const double n0[3],
                                      const double t1[3],
                                      double width1,
                                      double width2,
                                      int n1,
                                      int n2,
                                      const MatrixMat3D& mat,
                                      bool cutRebarOnSep,
                                      const std::vector<RebarAdd3D>& rebars)
{
    const int nb = static_cast<int>(blocks_.size());
    if (bi < 0 || bi >= nb || bj < 0 || bj >= nb || bi == bj) {
        opserr << "WARNING LadrunoAEMPattern3D::addRectInterface -- invalid block pair ("
               << bi << ", " << bj << ")\n";
        return -1;
    }
    if (n1 < 1 || n2 < 1 || !(width1 > 0.0) || !(width2 > 0.0)) {
        opserr << "WARNING LadrunoAEMPattern3D::addRectInterface -- invalid face dimensions or grid\n";
        return -1;
    }
    if (!(mat.E > 0.0) || !(mat.G >= 0.0)) {
        opserr << "WARNING LadrunoAEMPattern3D::addRectInterface -- need E > 0 and G >= 0\n";
        return -1;
    }

    const BlockProxy3D& b1 = blocks_[static_cast<size_t>(bi)];
    const BlockProxy3D& b2 = blocks_[static_cast<size_t>(bj)];

    // Ensure n0 points from block bi toward block bj for consistent tension sign
    double n0Use[3] = {n0[0], n0[1], n0[2]};
    const double dCent[3] = {
        b2.centroid0[0] - b1.centroid0[0],
        b2.centroid0[1] - b1.centroid0[1],
        b2.centroid0[2] - b1.centroid0[2]};
    if (dCent[0] * n0Use[0] + dCent[1] * n0Use[1] + dCent[2] * n0Use[2] < 0.0) {
        n0Use[0] = -n0Use[0];
        n0Use[1] = -n0Use[1];
        n0Use[2] = -n0Use[2];
    }

    Interface3DData iface = makeRectFaceInterface3D(
        b1.centroid0, b2.centroid0, faceCenter, n0Use, t1, width1, width2, n1, n2, mat);
    if (iface.springs.empty()) {
        opserr << "WARNING LadrunoAEMPattern3D::addRectInterface -- degenerate basis or zero length\n";
        return -1;
    }
    iface.bi = bi;
    iface.bj = bj;
    iface.cut_rebar_on_matrix_sep = cutRebarOnSep;

    if ((mat.kind == LadrunoAEMKernel3D::MAT3D_CONCRETE || mat.kind == LadrunoAEMKernel3D::MAT3D_GF_TENSILE) &&
        mat.Gf > 0.0 && mat.ft > 0.0) {
        double lMax = 0.0;
        if (!checkSnapBackGuard(iface.effectiveLength, mat.E, mat.ft, mat.Gf, &lMax)) {
            opserr << "WARNING LadrunoAEMPattern3D::addRectInterface -- snap-back violation (L="
                   << iface.effectiveLength << " >= 2*E*G_f/ft^2=" << lMax << "); refine block size\n";
            return -1;
        }
    }

    for (const RebarAdd3D& rb : rebars) {
        if (!addRebarSpring3D(iface, b1.centroid0, b2.centroid0, rb.pt, rb.area, rb.axis, rb.mat)) {
            opserr << "WARNING LadrunoAEMPattern3D::addRectInterface -- invalid rebar specification\n";
            return -1;
        }
    }

    ifaces_.push_back(iface);
    const uint64_t pkey = packPairKey3D(bi, bj);
    bondedCounts_[pkey] += 1;
    bondedPairs_.insert(pkey);
    return 0;
}

double
LadrunoAEMPattern3D::estimateCriticalDt() const
{
    const size_t nb = blocks_.size();
    if (nb == 0) return 1.0e-4;

    std::vector<double> rowSum(6 * nb, 0.0);
    const double zero3[3] = {0.0, 0.0, 0.0};
    const Versor qId;

    for (const Interface3DData& iface : ifaces_) {
        if (iface.separated) continue;
        Interface3DData elCopy = iface;
        elCopy.mat.kind = LadrunoAEMKernel3D::MAT3D_ELASTIC;
        elCopy.separated = false;
        double fTmp[12];
        double kTmp[144];
        interfaceResidualAndTangent3D(elCopy, zero3, qId, zero3, qId, fTmp, kTmp, false, false, false);

        const size_t baseI = static_cast<size_t>(6 * iface.bi);
        const size_t baseJ = static_cast<size_t>(6 * iface.bj);
        for (int r = 0; r < 6; ++r) {
            double sumI = 0.0;
            double sumJ = 0.0;
            for (int c = 0; c < 12; ++c) {
                sumI += std::fabs(kTmp[r * 12 + c]);
                sumJ += std::fabs(kTmp[(6 + r) * 12 + c]);
            }
            rowSum[baseI + static_cast<size_t>(r)] += sumI;
            rowSum[baseJ + static_cast<size_t>(r)] += sumJ;
        }
    }

    if (contactParams_.nf > 0.0) {
        for (size_t i = 0; i < nb; ++i) {
            const BlockProxy3D& b = blocks_[i];
            const double knC = b.E_contact * contactParams_.nf * b.charLen;
            const double kBound = 2.0 * knC * std::max(b.rebound_n, contactParams_.groundReboundN);
            double r2Max = 0.0;
            const size_t nv = b.localVerts.size() / 3;
            for (size_t k = 0; k < nv; ++k) {
                const double lx = b.localVerts[3 * k + 0];
                const double ly = b.localVerts[3 * k + 1];
                const double lz = b.localVerts[3 * k + 2];
                const double r2 = lx * lx + ly * ly + lz * lz;
                if (r2 > r2Max) r2Max = r2;
            }
            const size_t base = 6 * i;
            for (int c = 0; c < 3; ++c) {
                rowSum[base + static_cast<size_t>(c)] = std::max(rowSum[base + static_cast<size_t>(c)], kBound);
                rowSum[base + 3 + static_cast<size_t>(c)] = std::max(rowSum[base + 3 + static_cast<size_t>(c)], kBound * r2Max);
            }
        }
    }

    double omega2Max = 0.0;
    for (size_t i = 0; i < nb; ++i) {
        const BlockProxy3D& b = blocks_[i];
        const size_t base = 6 * i;
        for (int c = 0; c < 3; ++c) {
            if (!fixedDofs_[base + static_cast<size_t>(c)] && b.mass > 0.0) {
                omega2Max = std::max(omega2Max, rowSum[base + static_cast<size_t>(c)] / b.mass);
            }
            if (!fixedDofs_[base + 3 + static_cast<size_t>(c)] && b.J0[c] > 0.0) {
                omega2Max = std::max(omega2Max, rowSum[base + 3 + static_cast<size_t>(c)] / b.J0[c]);
            }
        }
    }

    if (!(omega2Max > 0.0) || !std::isfinite(omega2Max)) return 1.0e-4;
    const double omegaMax = std::sqrt(omega2Max);
    double dtCrit = 2.0 / omegaMax;
    if (stiffDamp_ > 0.0) {
        const double xiMax = 0.5 * stiffDamp_ * omegaMax;
        dtCrit *= (std::sqrt(1.0 + xiMax * xiMax) - xiMax);
    }
    return dtCrit;
}

void
LadrunoAEMPattern3D::computeSpatialOmegas(std::vector<double>& omegaSpatialOut) const
{
    const size_t nb = blocks_.size();
    omegaSpatialOut.resize(3 * nb);
    for (size_t i = 0; i < nb; ++i) {
        double Ri[9];
        matrixFromVersor(q_[i], Ri);
        mat3Vec(Ri, &omegaBody_[3 * i], &omegaSpatialOut[3 * i]);
    }
}

int
LadrunoAEMPattern3D::analyze(int nSteps, double dt)
{
    if (nSteps < 0) {
        opserr << "WARNING LadrunoAEMPattern3D::analyze -- nSteps must be >= 0\n";
        return -1;
    }
    if (!(dt > 0.0) || !std::isfinite(dt)) {
        opserr << "WARNING LadrunoAEMPattern3D::analyze -- dt must be positive and finite\n";
        return -1;
    }
    const int nb = static_cast<int>(blocks_.size());
    if (nb == 0) {
        opserr << "WARNING LadrunoAEMPattern3D::analyze -- no blocks defined\n";
        return -1;
    }

    if (!contactConfigured_) {
        if (!contact_.configure(blocks_, contactParams_)) {
            opserr << "ERROR LadrunoAEMPattern3D::analyze -- contact engine configuration failed\n";
            return -1;
        }
        contactConfigured_ = true;
    }

    if (writer_ && writer_->isConfigured() && !writer_->stageOpen()) {
        std::string ioErr;
        if (writer_->openStage3D(*this, totalSteps_, currentTime_, ioErr) < 0) {
            opserr << "ERROR aem output -- " << ioErr.c_str() << "\n";
            return -1;
        }
        if (writer_->writeOutput3D(totalSteps_, currentTime_, *this, ioErr) < 0) {
            opserr << "ERROR aem output -- " << ioErr.c_str() << "\n";
            return -1;
        }
    }

    if (nSteps == 0) return 0;

    std::vector<double> fExt(static_cast<size_t>(3 * nb), 0.0);
    for (int i = 0; i < nb; ++i) {
        const size_t ui = static_cast<size_t>(i);
        const bool active = (blockActive_[ui] != 0);
        const double m = blocks_[ui].mass;
        fExt[3 * ui + 0] = active ? (g_[0] * m) : 0.0;
        fExt[3 * ui + 1] = active ? (g_[1] * m) : 0.0;
        fExt[3 * ui + 2] = active ? (g_[2] * m) : 0.0;
    }

    std::vector<double> omegaSpatial(static_cast<size_t>(3 * nb), 0.0);
    std::vector<double> vHalf(static_cast<size_t>(3 * nb), 0.0);
    std::vector<double> piBody(static_cast<size_t>(3 * nb), 0.0);
    std::vector<double> omegaHalfSpatial(static_cast<size_t>(3 * nb), 0.0);
    std::vector<double> rotOld(static_cast<size_t>(9 * nb), 0.0);

    if (!hasInitialKE_) {
        initialKE_ = kineticEnergy();
        hasInitialKE_ = true;
    }

    // Initial force evaluation at start of analyze / after restart (commit=false on
    // contact so restarting after removeBlock/removeInterface never adds an extra ks*vt*dt).
    if (!stepped_) {
        std::fill(fInt_.begin(), fInt_.end(), 0.0);
        for (Interface3DData& ifc : ifaces_) {
            if (ifc.separated) continue;
            double fe[12];
            interfaceResidualAndTangent3D(
                ifc,
                &u_[static_cast<size_t>(3 * ifc.bi)], q_[static_cast<size_t>(ifc.bi)],
                &u_[static_cast<size_t>(3 * ifc.bj)], q_[static_cast<size_t>(ifc.bj)],
                fe, nullptr, false, false, false, 0.1);
            for (int k = 0; k < 6; ++k) {
                fInt_[static_cast<size_t>(6 * ifc.bi + k)] += fe[k];
                fInt_[static_cast<size_t>(6 * ifc.bj + k)] += fe[6 + k];
            }
            revertInterfaceTrial3D(ifc);
        }
        computeSpatialOmegas(omegaSpatial);
        const int nCon0 = contact_.computeForces(
            blocks_, u_.data(), q_.data(), v_.data(), omegaSpatial.data(),
            dt, bondedPairs_, fCon_.data(), false, blockActive_.data());
        lastContacts_ = nCon0;
        if (nCon0 > peakContacts_) peakContacts_ = nCon0;
        fIntPrev_ = fInt_;
        fConPrev_ = fCon_;
        std::fill(fDampPrev_.begin(), fDampPrev_.end(), 0.0);
        for (int i = 0; i < nb; ++i) {
            const size_t ui = static_cast<size_t>(i);
            const BlockProxy3D& b = blocks_[ui];
            for (int c = 0; c < 3; ++c) {
                const bool trFree = (blockActive_[ui] != 0) && !fixedDofs_[6 * ui + static_cast<size_t>(c)];
                const double fdT = (trFree && massDamp_ > 0.0) ? (massDamp_ * b.mass * v_[3 * ui + static_cast<size_t>(c)]) : 0.0;
                fDampPrev_[6 * ui + static_cast<size_t>(c)] = fdT;
                fTotPrev_[6 * ui + static_cast<size_t>(c)] = trFree
                    ? (fExt[3 * ui + static_cast<size_t>(c)] + fCon_[6 * ui + static_cast<size_t>(c)] - fInt_[6 * ui + static_cast<size_t>(c)] - fdT)
                    : 0.0;

                const bool rotFree = (blockActive_[ui] != 0) && !fixedDofs_[6 * ui + 3 + static_cast<size_t>(c)];
                fTotPrev_[6 * ui + 3 + static_cast<size_t>(c)] = rotFree
                    ? (fCon_[6 * ui + 3 + static_cast<size_t>(c)] - fInt_[6 * ui + 3 + static_cast<size_t>(c)])
                    : 0.0;
            }
        }
        stepped_ = true;
    }

    const double tStart = currentTime_;
    for (int step = 0; step < nSteps; ++step) {
        // 1. Symplectic Lie-Verlet half-kick + full drift on T*SE(3)
        for (int i = 0; i < nb; ++i) {
            const size_t ui = static_cast<size_t>(i);
            const BlockProxy3D& b = blocks_[ui];
            const bool active = (blockActive_[ui] != 0);
            const double invM = active ? (1.0 / b.mass) : 0.0;

            for (int c = 0; c < 3; ++c) {
                if (!active || fixedDofs_[6 * ui + static_cast<size_t>(c)]) {
                    vHalf[3 * ui + static_cast<size_t>(c)] = 0.0;
                } else {
                    const double vh = v_[3 * ui + static_cast<size_t>(c)] + 0.5 * dt * invM * fTotPrev_[6 * ui + static_cast<size_t>(c)];
                    vHalf[3 * ui + static_cast<size_t>(c)] = vh;
                    u_[3 * ui + static_cast<size_t>(c)] += dt * vh;
                }
            }

            double* R0 = &rotOld[9 * ui];
            matrixFromVersor(q_[ui], R0);

            const bool rFree0 = active && !fixedDofs_[6 * ui + 3];
            const bool rFree1 = active && !fixedDofs_[6 * ui + 4];
            const bool rFree2 = active && !fixedDofs_[6 * ui + 5];

            if (!rFree0 && !rFree1 && !rFree2) {
                piBody[3 * ui + 0] = 0.0;
                piBody[3 * ui + 1] = 0.0;
                piBody[3 * ui + 2] = 0.0;
                omegaHalfSpatial[3 * ui + 0] = 0.0;
                omegaHalfSpatial[3 * ui + 1] = 0.0;
                omegaHalfSpatial[3 * ui + 2] = 0.0;
            } else if (rFree0 && rFree1 && rFree2) {
                // Exact 5-stage McLachlan/Reich symplectic splitting on T*SO(3)
                const double Pi0[3] = {
                    b.J0[0] * omegaBody_[3 * ui + 0],
                    b.J0[1] * omegaBody_[3 * ui + 1],
                    b.J0[2] * omegaBody_[3 * ui + 2]};
                double Lhalf[3];
                mat3Vec(R0, Pi0, Lhalf);
                Lhalf[0] += 0.5 * dt * fTotPrev_[6 * ui + 3];
                Lhalf[1] += 0.5 * dt * fTotPrev_[6 * ui + 4];
                Lhalf[2] += 0.5 * dt * fTotPrev_[6 * ui + 5];

                double* Pi = &piBody[3 * ui];
                mat3TVec(R0, Lhalf, Pi);

                Versor& qi = q_[ui];
                eulerAxisDrift(qi, Pi, b.J0, 0, 0.5 * dt);
                eulerAxisDrift(qi, Pi, b.J0, 1, 0.5 * dt);
                eulerAxisDrift(qi, Pi, b.J0, 2, dt);
                eulerAxisDrift(qi, Pi, b.J0, 1, 0.5 * dt);
                eulerAxisDrift(qi, Pi, b.J0, 0, 0.5 * dt);
                qi = versorNormalize(qi);

                double R1[9];
                matrixFromVersor(qi, R1);
                const double wBodyHalf[3] = {Pi[0] / b.J0[0], Pi[1] / b.J0[1], Pi[2] / b.J0[2]};
                mat3Vec(R1, wBodyHalf, &omegaHalfSpatial[3 * ui]);
            } else {
                // Partially constrained rotational DOFs (R4-1):
                // Exact constrained Euler dynamics on the free rotational subspace F:
                //   dL_F/dt = M_ext,F,  I_FF(R) * omega_F = L_F,  omega_c = 0 (c not in F).
                // Integrated with time-reversible 2nd-order Lie midpoint drift on SO(3).
                const bool rFree[3] = {rFree0, rFree1, rFree2};
                const double Pi0[3] = {
                    b.J0[0] * omegaBody_[3 * ui + 0],
                    b.J0[1] * omegaBody_[3 * ui + 1],
                    b.J0[2] * omegaBody_[3 * ui + 2]};
                double Lhalf[3];
                mat3Vec(R0, Pi0, Lhalf);
                for (int c = 0; c < 3; ++c) {
                    Lhalf[c] = rFree[c]
                        ? (Lhalf[c] + 0.5 * dt * fTotPrev_[6 * ui + 3 + static_cast<size_t>(c)])
                        : 0.0;
                }

                double wMid[3];
                solveConstrainedOmegaSpatial(R0, b.J0, rFree, Lhalf, wMid);
                for (int itMid = 0; itMid < 4; ++itMid) {
                    const double dthHalf[3] = {0.5 * dt * wMid[0], 0.5 * dt * wMid[1], 0.5 * dt * wMid[2]};
                    const Versor qMid = versorNormalize(versorMul(versorFromVec(dthHalf), q_[ui]));
                    double Rmid[9];
                    matrixFromVersor(qMid, Rmid);
                    solveConstrainedOmegaSpatial(Rmid, b.J0, rFree, Lhalf, wMid);
                }
                omegaHalfSpatial[3 * ui + 0] = wMid[0];
                omegaHalfSpatial[3 * ui + 1] = wMid[1];
                omegaHalfSpatial[3 * ui + 2] = wMid[2];
                const double dth[3] = {dt * wMid[0], dt * wMid[1], dt * wMid[2]};
                q_[ui] = versorNormalize(versorMul(versorFromVec(dth), q_[ui]));

                // Reconstruct Pi at R1 satisfying (R1 * Pi)_F = Lhalf_F and omega_C = 0.
                double R1[9], w1Half[3], w1Body[3];
                matrixFromVersor(q_[ui], R1);
                solveConstrainedOmegaSpatial(R1, b.J0, rFree, Lhalf, w1Half);
                mat3TVec(R1, w1Half, w1Body);
                double* Pi = &piBody[3 * ui];
                Pi[0] = b.J0[0] * w1Body[0];
                Pi[1] = b.J0[1] * w1Body[1];
                Pi[2] = b.J0[2] * w1Body[2];
            }
        }

        // 2. Internal 3D interface forces (forces-only fast path + continuous crushed-hinge barrier)
        fIntPrev_ = fInt_;
        fConPrev_ = fCon_;
        std::fill(fInt_.begin(), fInt_.end(), 0.0);
        for (Interface3DData& ifc : ifaces_) {
            if (ifc.separated) continue;
            double fe[12];
            interfaceResidualAndTangent3D(
                ifc,
                &u_[static_cast<size_t>(3 * ifc.bi)], q_[static_cast<size_t>(ifc.bi)],
                &u_[static_cast<size_t>(3 * ifc.bj)], q_[static_cast<size_t>(ifc.bj)],
                fe, nullptr, false, false, false, 0.1);
            for (int k = 0; k < 6; ++k) {
                fInt_[static_cast<size_t>(6 * ifc.bi + k)] += fe[k];
                fInt_[static_cast<size_t>(6 * ifc.bj + k)] += fe[6 + k];
            }
            if (commitInterface3D(ifc)) {
                const uint64_t pkey = packPairKey3D(ifc.bi, ifc.bj);
                auto it = bondedCounts_.find(pkey);
                if (it != bondedCounts_.end()) {
                    if (--(it->second) <= 0) {
                        bondedCounts_.erase(it);
                        bondedPairs_.erase(pkey);
                        contact_.markPairJustSeparated(pkey);
                    }
                }
            }
        }

        // 3. Open-universe 3D rigid-block & ground contact
        const int nCon = contact_.computeForces(
            blocks_, u_.data(), q_.data(), vHalf.data(), omegaHalfSpatial.data(),
            dt, bondedPairs_, fCon_.data(), true, blockActive_.data());
        lastContacts_ = nCon;
        if (nCon > peakContacts_) peakContacts_ = nCon;

        // 4. Second half-kick + exact SE(3) trapezoidal energy balance
        for (int i = 0; i < nb; ++i) {
            const size_t ui = static_cast<size_t>(i);
            const BlockProxy3D& b = blocks_[ui];
            const bool active = (blockActive_[ui] != 0);
            const double invM = active ? (1.0 / b.mass) : 0.0;

            double R1[9];
            matrixFromVersor(q_[ui], R1);

            // Exact spatial rotation increment dth = LogSO3(R1 * R0^T) for rotational work
            double R0T[9], dR[9], dth[3];
            const double* R0 = &rotOld[9 * ui];
            for (int r = 0; r < 3; ++r) {
                for (int c = 0; c < 3; ++c) {
                    R0T[3 * r + c] = R0[3 * c + r];
                }
            }
            mat3Mul(R1, R0T, dR);
            logSO3(dR, dth);

            // Translational DOFs
            for (int c = 0; c < 3; ++c) {
                const size_t idx6 = 6 * ui + static_cast<size_t>(c);
                const size_t idx3 = 3 * ui + static_cast<size_t>(c);
                if (!active || fixedDofs_[idx6]) {
                    v_[idx3] = 0.0;
                    fTotPrev_[idx6] = 0.0;
                    continue;
                }
                const double dq = dt * vHalf[idx3];
                internalEnergy_ += 0.5 * (fIntPrev_[idx6] + fInt_[idx6]) * dq;
                gravityWork_ += fExt[idx3] * dq;
                contactWork_ -= 0.5 * (fConPrev_[idx6] + fCon_[idx6]) * dq;

                double fDamp = 0.0;
                if (massDamp_ > 0.0) fDamp += massDamp_ * b.mass * vHalf[idx3];
                if (stiffDamp_ > 0.0) fDamp += stiffDamp_ * (fInt_[idx6] - fIntPrev_[idx6]) / dt;
                dampingWork_ += 0.5 * (fDampPrev_[idx6] + fDamp) * dq;
                fDampPrev_[idx6] = fDamp;

                const double fNet = fExt[idx3] + fCon_[idx6] - fInt_[idx6] - fDamp;
                const double vNew = vHalf[idx3] + 0.5 * dt * invM * fNet;
                if (!std::isfinite(u_[idx3]) || !std::isfinite(vNew)) {
                    currentTime_ = tStart + static_cast<double>(step + 1) * dt;
                    opserr << "ERROR LadrunoAEMPattern3D::analyze -- non-finite state at step "
                           << (step + 1) << " (block " << i << ")\n";
                    return -1;
                }
                v_[idx3] = vNew;
                fTotPrev_[idx6] = fNet;
            }

            // Rotational DOFs
            const bool rFree[3] = {
                active && !fixedDofs_[6 * ui + 3],
                active && !fixedDofs_[6 * ui + 4],
                active && !fixedDofs_[6 * ui + 5]};
            if (!rFree[0] && !rFree[1] && !rFree[2]) {
                omegaBody_[3 * ui + 0] = 0.0;
                omegaBody_[3 * ui + 1] = 0.0;
                omegaBody_[3 * ui + 2] = 0.0;
                fTotPrev_[6 * ui + 3] = 0.0;
                fTotPrev_[6 * ui + 4] = 0.0;
                fTotPrev_[6 * ui + 5] = 0.0;
            } else {
                double mDampSpatial[3] = {0.0, 0.0, 0.0};
                if (massDamp_ > 0.0) {
                    const double* Pi = &piBody[3 * ui];
                    double Ltmp[3];
                    mat3Vec(R1, Pi, Ltmp);
                    mDampSpatial[0] += massDamp_ * Ltmp[0];
                    mDampSpatial[1] += massDamp_ * Ltmp[1];
                    mDampSpatial[2] += massDamp_ * Ltmp[2];
                }
                double mNet[3] = {0.0, 0.0, 0.0};
                for (int c = 0; c < 3; ++c) {
                    const size_t idx6 = 6 * ui + 3 + static_cast<size_t>(c);
                    if (!rFree[c]) {
                        fDampPrev_[idx6] = 0.0;
                        fTotPrev_[idx6] = 0.0;
                        mNet[c] = 0.0;
                        continue;
                    }
                    double mDamp = mDampSpatial[c];
                    if (stiffDamp_ > 0.0) mDamp += stiffDamp_ * (fInt_[idx6] - fIntPrev_[idx6]) / dt;
                    internalEnergy_ += 0.5 * (fIntPrev_[idx6] + fInt_[idx6]) * dth[c];
                    contactWork_ -= 0.5 * (fConPrev_[idx6] + fCon_[idx6]) * dth[c];
                    dampingWork_ += 0.5 * (fDampPrev_[idx6] + mDamp) * dth[c];
                    fDampPrev_[idx6] = mDamp;
                    mNet[c] = fCon_[idx6] - fInt_[idx6] - mDamp;
                    fTotPrev_[idx6] = mNet[c];
                }

                double L1[3];
                mat3Vec(R1, &piBody[3 * ui], L1);
                for (int c = 0; c < 3; ++c) {
                    L1[c] = rFree[c] ? (L1[c] + 0.5 * dt * mNet[c]) : 0.0;
                }
                double w1Body[3];
                if (rFree[0] && rFree[1] && rFree[2]) {
                    double Pi1[3];
                    mat3TVec(R1, L1, Pi1);
                    w1Body[0] = Pi1[0] / b.J0[0];
                    w1Body[1] = Pi1[1] / b.J0[1];
                    w1Body[2] = Pi1[2] / b.J0[2];
                } else {
                    // Exact constrained inertia solve: I_FF(R1) * w1_F = L1_F, w1_C = 0
                    double w1Sp[3];
                    solveConstrainedOmegaSpatial(R1, b.J0, rFree, L1, w1Sp);
                    mat3TVec(R1, w1Sp, w1Body);
                }
                for (int c = 0; c < 3; ++c) {
                    const double wb = w1Body[c];
                    if (!std::isfinite(wb)) {
                        currentTime_ = tStart + static_cast<double>(step + 1) * dt;
                        opserr << "ERROR LadrunoAEMPattern3D::analyze -- non-finite omega at step "
                               << (step + 1) << " (block " << i << ")\n";
                        return -1;
                    }
                    omegaBody_[3 * ui + static_cast<size_t>(c)] = wb;
                }
            }
        }

        totalSteps_++;
        const double stepTime = tStart + static_cast<double>(step + 1) * dt;
        if (writer_ && writer_->stageOpen()) {
            const int every = writer_->config().every;
            if ((totalSteps_ % every) == 0) {
                std::string ioErr;
                if (writer_->writeOutput3D(totalSteps_, stepTime, *this, ioErr) < 0) {
                    currentTime_ = stepTime;
                    opserr << "ERROR aem output -- " << ioErr.c_str() << "\n";
                    return -1;
                }
            }
        }
    }

    currentTime_ = tStart + static_cast<double>(nSteps) * dt;
    if (writer_ && writer_->stageOpen() && (totalSteps_ % writer_->config().every) != 0) {
        std::string ioErr;
        if (writer_->writeOutput3D(totalSteps_, currentTime_, *this, ioErr) < 0) {
            opserr << "ERROR aem output -- " << ioErr.c_str() << "\n";
            return -1;
        }
    }
    return 0;
}

int
LadrunoAEMPattern3D::relax(int maxSteps, double dt, double tol, bool resetTime, bool commitDamage)
{
    if (maxSteps < 1 || !(dt > 0.0) || !std::isfinite(dt) || !(tol > 0.0) || !std::isfinite(tol)) {
        opserr << "WARNING LadrunoAEMPattern3D::relax -- invalid parameters\n";
        return -1;
    }
    const int nb = static_cast<int>(blocks_.size());
    if (nb == 0) {
        opserr << "WARNING LadrunoAEMPattern3D::relax -- no blocks defined\n";
        return -1;
    }
    if (!contactConfigured_) {
        if (!contact_.configure(blocks_, contactParams_)) return -1;
        contactConfigured_ = true;
    }

    std::vector<double> fExt(static_cast<size_t>(3 * nb), 0.0);
    double fExtMax = 0.0;
    for (int i = 0; i < nb; ++i) {
        const size_t ui = static_cast<size_t>(i);
        const bool active = (blockActive_[ui] != 0);
        const double m = blocks_[ui].mass;
        for (int c = 0; c < 3; ++c) {
            const double fe = active ? (g_[c] * m) : 0.0;
            fExt[3 * ui + static_cast<size_t>(c)] = fe;
            if (active && !fixedDofs_[6 * ui + static_cast<size_t>(c)]) {
                fExtMax = std::max(fExtMax, std::fabs(fe));
            }
        }
    }
    if (fExtMax < 1.0) fExtMax = 1.0;

    std::fill(v_.begin(), v_.end(), 0.0);
    std::fill(omegaBody_.begin(), omegaBody_.end(), 0.0);

    std::vector<double> omegaSp(static_cast<size_t>(3 * nb), 0.0);
    auto evalForces = [&](bool doCommit) -> double {
        std::fill(fInt_.begin(), fInt_.end(), 0.0);
        for (Interface3DData& ifc : ifaces_) {
            if (ifc.separated) continue;
            double fe[12];
            interfaceResidualAndTangent3D(
                ifc,
                &u_[static_cast<size_t>(3 * ifc.bi)], q_[static_cast<size_t>(ifc.bi)],
                &u_[static_cast<size_t>(3 * ifc.bj)], q_[static_cast<size_t>(ifc.bj)],
                fe, nullptr, false, false, false, 0.1);
            for (int k = 0; k < 6; ++k) {
                fInt_[static_cast<size_t>(6 * ifc.bi + k)] += fe[k];
                fInt_[static_cast<size_t>(6 * ifc.bj + k)] += fe[6 + k];
            }
            if (doCommit) {
                if (commitInterface3D(ifc)) {
                    const uint64_t pkey = packPairKey3D(ifc.bi, ifc.bj);
                    auto it = bondedCounts_.find(pkey);
                    if (it != bondedCounts_.end()) {
                        if (--(it->second) <= 0) {
                            bondedCounts_.erase(it);
                            bondedPairs_.erase(pkey);
                            contact_.markPairJustSeparated(pkey);
                        }
                    }
                }
            } else {
                revertInterfaceTrial3D(ifc);
            }
        }
        computeSpatialOmegas(omegaSp);
        contact_.computeForces(
            blocks_, u_.data(), q_.data(), v_.data(), omegaSp.data(),
            dt, bondedPairs_, fCon_.data(), doCommit, blockActive_.data());

        double maxRes = 0.0;
        for (int i = 0; i < nb; ++i) {
            const size_t ui = static_cast<size_t>(i);
            const bool active = (blockActive_[ui] != 0);
            for (int c = 0; c < 3; ++c) {
                if (active && !fixedDofs_[6 * ui + static_cast<size_t>(c)]) {
                    const double r = fExt[3 * ui + static_cast<size_t>(c)] + fCon_[6 * ui + static_cast<size_t>(c)] - fInt_[6 * ui + static_cast<size_t>(c)];
                    fTotPrev_[6 * ui + static_cast<size_t>(c)] = r;
                    maxRes = std::max(maxRes, std::fabs(r));
                } else {
                    fTotPrev_[6 * ui + static_cast<size_t>(c)] = 0.0;
                }
                if (active && !fixedDofs_[6 * ui + 3 + static_cast<size_t>(c)]) {
                    const double rm = fCon_[6 * ui + 3 + static_cast<size_t>(c)] - fInt_[6 * ui + 3 + static_cast<size_t>(c)];
                    fTotPrev_[6 * ui + 3 + static_cast<size_t>(c)] = rm;
                    maxRes = std::max(maxRes, std::fabs(rm) / std::max(blocks_[ui].charLen, 1.0e-3));
                } else {
                    fTotPrev_[6 * ui + 3 + static_cast<size_t>(c)] = 0.0;
                }
            }
        }
        return maxRes / fExtMax;
    };

    int crackedBefore = 0;
    int cutBefore = 0;
    for (const Interface3DData& ifc : ifaces_) {
        for (const auto& sp : ifc.springs) {
            if (sp.state.cracked) ++crackedBefore;
            if (sp.state.cut) ++cutBefore;
        }
    }

    double relRes = evalForces(commitDamage);
    double kePrev = 0.0;
    int stepsTaken = 0;

    for (int step = 1; step <= maxSteps; ++step) {
        stepsTaken = step;
        if (relRes < tol) break;

        for (int i = 0; i < nb; ++i) {
            const size_t ui = static_cast<size_t>(i);
            const BlockProxy3D& b = blocks_[ui];
            const bool active = (blockActive_[ui] != 0);
            if (!active) continue;
            for (int c = 0; c < 3; ++c) {
                if (!fixedDofs_[6 * ui + static_cast<size_t>(c)]) {
                    v_[3 * ui + static_cast<size_t>(c)] += dt * (fTotPrev_[6 * ui + static_cast<size_t>(c)] / b.mass);
                    u_[3 * ui + static_cast<size_t>(c)] += dt * v_[3 * ui + static_cast<size_t>(c)];
                }
            }
            double R0[9];
            matrixFromVersor(q_[ui], R0);
            const bool rFree[3] = {
                !fixedDofs_[6 * ui + 3],
                !fixedDofs_[6 * ui + 4],
                !fixedDofs_[6 * ui + 5]};
            if (rFree[0] || rFree[1] || rFree[2]) {
                const double Pi0[3] = {
                    b.J0[0] * omegaBody_[3 * ui + 0],
                    b.J0[1] * omegaBody_[3 * ui + 1],
                    b.J0[2] * omegaBody_[3 * ui + 2]};
                double Lsp[3];
                mat3Vec(R0, Pi0, Lsp);
                for (int c = 0; c < 3; ++c) {
                    Lsp[c] = rFree[c] ? (Lsp[c] + dt * fTotPrev_[6 * ui + 3 + static_cast<size_t>(c)]) : 0.0;
                }
                double wSp[3];
                solveConstrainedOmegaSpatial(R0, b.J0, rFree, Lsp, wSp);
                mat3TVec(R0, wSp, &omegaBody_[3 * ui]);
                const double dth[3] = {dt * wSp[0], dt * wSp[1], dt * wSp[2]};
                q_[ui] = versorNormalize(versorMul(versorFromVec(dth), q_[ui]));
            } else {
                omegaBody_[3 * ui + 0] = 0.0;
                omegaBody_[3 * ui + 1] = 0.0;
                omegaBody_[3 * ui + 2] = 0.0;
            }
        }

        const double keCur = kineticEnergy();
        if (keCur < kePrev) {
            // Kinetic damping peak detected: zero velocities and halve backstep
            std::fill(v_.begin(), v_.end(), 0.0);
            std::fill(omegaBody_.begin(), omegaBody_.end(), 0.0);
            kePrev = 0.0;
        } else {
            kePrev = keCur;
        }
        relRes = evalForces(commitDamage);
    }

    if (relRes >= tol) {
        opserr << "WARNING LadrunoAEMPattern3D::relax -- did not converge within "
               << maxSteps << " steps (relRes=" << relRes << " >= tol=" << tol << ")\n";
        return -1;
    }

    std::fill(v_.begin(), v_.end(), 0.0);
    std::fill(omegaBody_.begin(), omegaBody_.end(), 0.0);
    if (!commitDamage) {
        evalForces(true);
    }
    int crackedAfter = 0;
    int cutAfter = 0;
    for (const Interface3DData& ifc : ifaces_) {
        for (const auto& sp : ifc.springs) {
            if (sp.state.cracked) ++crackedAfter;
            if (sp.state.cut) ++cutAfter;
        }
    }
    relaxCracked_ = std::max(0, crackedAfter - crackedBefore);
    relaxCut_ = std::max(0, cutAfter - cutBefore);
    if (resetTime) {
        currentTime_ = 0.0;
        totalSteps_ = 0;
        internalEnergy_ = 0.0;
        gravityWork_ = 0.0;
        contactWork_ = 0.0;
        dampingWork_ = 0.0;
        removedEnergy_ = 0.0;
        initialKE_ = 0.0;
        hasInitialKE_ = false;
    }
    stepped_ = false;
    return stepsTaken;
}

int
LadrunoAEMPattern3D::removeInterface(int iid)
{
    if (iid < 0 || iid >= static_cast<int>(ifaces_.size())) {
        opserr << "WARNING LadrunoAEMPattern3D::removeInterface -- interface id " << iid << " out of range\n";
        return -1;
    }
    Interface3DData& ifc = ifaces_[static_cast<size_t>(iid)];
    if (!ifc.separated) {
        // Reclassify recoverable elastic strain energy from internalEnergy_ to
        // removedEnergy_ so total energy balance RES stays continuous across removal.
        const double uRemoved = LadrunoAEMKernel3D::interfaceElasticEnergy3D(ifc);
        internalEnergy_ -= uRemoved;
        removedEnergy_ += uRemoved;
        ifc.separated = true;
        for (auto& sp : ifc.springs) {
            sp.state.cracked = true;
            sp.state.cut = true;
            sp.state.sig_c = 0.0;
            sp.state.tau1_c = 0.0;
            sp.state.tau2_c = 0.0;
            sp.trial = sp.state;
        }
        for (auto& rb : ifc.rebars) {
            rb.state.cut = true;
            rb.state.soften_rem = 0.0;
            rb.state.sig_c = 0.0;
            rb.state.tau1_c = 0.0;
            rb.state.tau2_c = 0.0;
            rb.trial = rb.state;
        }
        const uint64_t pkey = packPairKey3D(ifc.bi, ifc.bj);
        auto it = bondedCounts_.find(pkey);
        if (it != bondedCounts_.end()) {
            if (--(it->second) <= 0) {
                bondedCounts_.erase(it);
                bondedPairs_.erase(pkey);
                contact_.markPairJustSeparated(pkey);
            }
        }
        stepped_ = false;
    }
    return 0;
}

int
LadrunoAEMPattern3D::removeBlock(int bid)
{
    if (bid < 0 || bid >= static_cast<int>(blocks_.size())) {
        opserr << "WARNING LadrunoAEMPattern3D::removeBlock -- block id " << bid << " out of range\n";
        return -1;
    }
    const size_t ui = static_cast<size_t>(bid);
    if (blockActive_[ui] != 0) {
        if (!hasInitialKE_) {
            initialKE_ = kineticEnergy();
            hasInitialKE_ = true;
        }
        const BlockProxy3D& b = blocks_[ui];
        const double keTrans = 0.5 * b.mass * (
            v_[3 * ui + 0] * v_[3 * ui + 0] +
            v_[3 * ui + 1] * v_[3 * ui + 1] +
            v_[3 * ui + 2] * v_[3 * ui + 2]);
        const double keRot = 0.5 * (
            b.J0[0] * omegaBody_[3 * ui + 0] * omegaBody_[3 * ui + 0] +
            b.J0[1] * omegaBody_[3 * ui + 1] * omegaBody_[3 * ui + 1] +
            b.J0[2] * omegaBody_[3 * ui + 2] * omegaBody_[3 * ui + 2]);
        removedEnergy_ += keTrans + keRot;
        blockActive_[ui] = 0;
        for (int c = 0; c < 3; ++c) {
            v_[3 * ui + static_cast<size_t>(c)] = 0.0;
            omegaBody_[3 * ui + static_cast<size_t>(c)] = 0.0;
        }
        for (int iid = 0; iid < static_cast<int>(ifaces_.size()); ++iid) {
            if (ifaces_[static_cast<size_t>(iid)].bi == bid ||
                ifaces_[static_cast<size_t>(iid)].bj == bid) {
                removeInterface(iid);
            }
        }
        stepped_ = false;
    }
    return 0;
}

void
LadrunoAEMPattern3D::reset()
{
    std::fill(u_.begin(), u_.end(), 0.0);
    for (auto& qi : q_) qi = Versor{};
    for (size_t i = 0; i < blocks_.size(); ++i) {
        blockActive_[i] = 1;
        for (int c = 0; c < 3; ++c) {
            v_[3 * i + static_cast<size_t>(c)] = fixedDofs_[6 * i + static_cast<size_t>(c)]
                ? 0.0 : initVel6_[6 * i + static_cast<size_t>(c)];
            omegaBody_[3 * i + static_cast<size_t>(c)] = fixedDofs_[6 * i + 3 + static_cast<size_t>(c)]
                ? 0.0 : initVel6_[6 * i + 3 + static_cast<size_t>(c)];
        }
    }
    std::fill(fInt_.begin(), fInt_.end(), 0.0);
    std::fill(fIntPrev_.begin(), fIntPrev_.end(), 0.0);
    std::fill(fCon_.begin(), fCon_.end(), 0.0);
    std::fill(fConPrev_.begin(), fConPrev_.end(), 0.0);
    std::fill(fDampPrev_.begin(), fDampPrev_.end(), 0.0);
    std::fill(fTotPrev_.begin(), fTotPrev_.end(), 0.0);
    bondedCounts_.clear();
    bondedPairs_.clear();
    for (Interface3DData& ifc : ifaces_) {
        revertInterfaceToStart3D(ifc);
        const uint64_t pkey = packPairKey3D(ifc.bi, ifc.bj);
        bondedCounts_[pkey] += 1;
        bondedPairs_.insert(pkey);
    }
    contact_.reset();
    stepped_ = false;
    currentTime_ = 0.0;
    totalSteps_ = 0;
    peakContacts_ = 0;
    lastContacts_ = 0;
    internalEnergy_ = 0.0;
    gravityWork_ = 0.0;
    contactWork_ = 0.0;
    dampingWork_ = 0.0;
    removedEnergy_ = 0.0;
    initialKE_ = 0.0;
    hasInitialKE_ = false;
    relaxCracked_ = 0;
    relaxCut_ = 0;
}

int
LadrunoAEMPattern3D::numSeparated() const
{
    int n = 0;
    for (const Interface3DData& ifc : ifaces_) {
        if (ifc.separated) ++n;
    }
    return n;
}

double
LadrunoAEMPattern3D::kineticEnergy() const
{
    double ke = 0.0;
    for (size_t i = 0; i < blocks_.size(); ++i) {
        if (blockActive_[i] == 0) continue;
        const BlockProxy3D& b = blocks_[i];
        const double vx = v_[3 * i + 0], vy = v_[3 * i + 1], vz = v_[3 * i + 2];
        const double wx = omegaBody_[3 * i + 0], wy = omegaBody_[3 * i + 1], wz = omegaBody_[3 * i + 2];
        ke += 0.5 * b.mass * (vx * vx + vy * vy + vz * vz);
        ke += 0.5 * (b.J0[0] * wx * wx + b.J0[1] * wy * wy + b.J0[2] * wz * wz);
    }
    return ke;
}

void
LadrunoAEMPattern3D::totalAngularMomentum(double Lout[3]) const
{
    Lout[0] = 0.0;
    Lout[1] = 0.0;
    Lout[2] = 0.0;
    for (size_t i = 0; i < blocks_.size(); ++i) {
        if (blockActive_[i] == 0) continue;
        const BlockProxy3D& b = blocks_[i];
        double Ri[9];
        matrixFromVersor(q_[i], Ri);
        const double Pi[3] = {
            b.J0[0] * omegaBody_[3 * i + 0],
            b.J0[1] * omegaBody_[3 * i + 1],
            b.J0[2] * omegaBody_[3 * i + 2]};
        double Li[3];
        mat3Vec(Ri, Pi, Li);
        Lout[0] += Li[0];
        Lout[1] += Li[1];
        Lout[2] += Li[2];
    }
}

int
LadrunoAEMPattern3D::getBlockData(const std::string& kind, int bid, std::vector<double>& outVec) const
{
    const int nb = static_cast<int>(blocks_.size());
    if (bid >= nb) return -1;
    const int i0 = (bid < 0) ? 0 : bid;
    const int i1 = (bid < 0) ? nb : (bid + 1);
    outVec.clear();

    if (kind == "disp") {
        outVec.reserve(static_cast<size_t>(6 * (i1 - i0)));
        for (int i = i0; i < i1; ++i) {
            const size_t ui = static_cast<size_t>(i);
            double R[9], rv[3];
            matrixFromVersor(q_[ui], R);
            logSO3(R, rv);
            outVec.push_back(u_[3 * ui + 0]);
            outVec.push_back(u_[3 * ui + 1]);
            outVec.push_back(u_[3 * ui + 2]);
            outVec.push_back(rv[0]);
            outVec.push_back(rv[1]);
            outVec.push_back(rv[2]);
        }
        return 0;
    }
    if (kind == "vel") {
        outVec.reserve(static_cast<size_t>(6 * (i1 - i0)));
        for (int i = i0; i < i1; ++i) {
            const size_t ui = static_cast<size_t>(i);
            double R[9], wSp[3];
            matrixFromVersor(q_[ui], R);
            mat3Vec(R, &omegaBody_[3 * ui], wSp);
            outVec.push_back(v_[3 * ui + 0]);
            outVec.push_back(v_[3 * ui + 1]);
            outVec.push_back(v_[3 * ui + 2]);
            outVec.push_back(wSp[0]);
            outVec.push_back(wSp[1]);
            outVec.push_back(wSp[2]);
        }
        return 0;
    }
    if (kind == "versor") {
        outVec.reserve(static_cast<size_t>(4 * (i1 - i0)));
        for (int i = i0; i < i1; ++i) {
            const Versor& qi = q_[static_cast<size_t>(i)];
            outVec.push_back(qi.w);
            outVec.push_back(qi.x);
            outVec.push_back(qi.y);
            outVec.push_back(qi.z);
        }
        return 0;
    }
    if (kind == "centroid") {
        outVec.reserve(static_cast<size_t>(3 * (i1 - i0)));
        for (int i = i0; i < i1; ++i) {
            const size_t ui = static_cast<size_t>(i);
            outVec.push_back(blocks_[ui].centroid0[0] + u_[3 * ui + 0]);
            outVec.push_back(blocks_[ui].centroid0[1] + u_[3 * ui + 1]);
            outVec.push_back(blocks_[ui].centroid0[2] + u_[3 * ui + 2]);
        }
        return 0;
    }
    if (kind == "mass") {
        outVec.reserve(static_cast<size_t>(4 * (i1 - i0)));
        for (int i = i0; i < i1; ++i) {
            const BlockProxy3D& b = blocks_[static_cast<size_t>(i)];
            outVec.push_back(b.mass);
            outVec.push_back(b.J0[0]);
            outVec.push_back(b.J0[1]);
            outVec.push_back(b.J0[2]);
        }
        return 0;
    }
    if (kind == "angMom") {
        outVec.reserve(static_cast<size_t>(3 * (i1 - i0)));
        for (int i = i0; i < i1; ++i) {
            const size_t ui = static_cast<size_t>(i);
            const BlockProxy3D& b = blocks_[ui];
            double R[9], Li[3];
            matrixFromVersor(q_[ui], R);
            const double Pi[3] = {
                b.J0[0] * omegaBody_[3 * ui + 0],
                b.J0[1] * omegaBody_[3 * ui + 1],
                b.J0[2] * omegaBody_[3 * ui + 2]};
            mat3Vec(R, Pi, Li);
            outVec.push_back(Li[0]);
            outVec.push_back(Li[1]);
            outVec.push_back(Li[2]);
        }
        return 0;
    }
    return -1;
}
