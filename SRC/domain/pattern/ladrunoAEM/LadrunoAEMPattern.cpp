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

// LadrunoAEMPattern — Mode-F LoadPattern-hosted explicit 2D AEM collapse engine.

#include "LadrunoAEMPattern.h"

#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <OPS_Globals.h>
#include <OPS_Stream.h>
#include <classTags.h>

#include <algorithm>
#include <atomic>
#include <cmath>

using LadrunoAEMContact2DKernel::BlockProxy2D;
using LadrunoAEMContact2DKernel::ContactParams2D;
using LadrunoAEMContact2DKernel::packPairKey;
using LadrunoAEMKernel2D::Interface2DData;
using LadrunoAEMKernel2D::MatrixMat2D;
using LadrunoAEMKernel2D::PolygonMassProps;
using LadrunoAEMKernel2D::addRebarSpring2D;
using LadrunoAEMKernel2D::commitInterface;
using LadrunoAEMKernel2D::computePolygonMassProperties;
using LadrunoAEMKernel2D::interfaceResidualAndTangent;
using LadrunoAEMKernel2D::makeInterface2D;
using LadrunoAEMKernel2D::revertInterfaceToStart;

LadrunoAEMPattern::LadrunoAEMPattern(int tag)
    : LoadPattern(tag, PATTERN_TAG_LadrunoAEM)
{
}

LadrunoAEMPattern::LadrunoAEMPattern()
    : LoadPattern(0, PATTERN_TAG_LadrunoAEM)
{
}

LadrunoAEMPattern::~LadrunoAEMPattern()
{
    if (writer_) {
        writer_->close();
    }
}

void
LadrunoAEMPattern::applyLoad(double /*pseudoTime*/)
{
    // Mode-F explicit AEM advances under `aem analyze`; remain inert during
    // unrelated Domain::applyLoad calls.
}

int
LadrunoAEMPattern::sendSelf(int /*commitTag*/, Channel& /*theChannel*/)
{
    opserr << "ERROR LadrunoAEMPattern::sendSelf -- serialization is not implemented yet\n";
    return -1;
}

int
LadrunoAEMPattern::recvSelf(int /*commitTag*/,
                            Channel& /*theChannel*/,
                            FEM_ObjectBroker& /*theBroker*/)
{
    opserr << "ERROR LadrunoAEMPattern::recvSelf -- serialization is not implemented yet\n";
    return -1;
}

void
LadrunoAEMPattern::Print(OPS_Stream& s, int /*flag*/)
{
    s << "LadrunoAEMPattern tag: " << this->getTag()
      << " blocks: " << this->numBlocks()
      << " interfaces: " << this->numInterfaces()
      << " separated: " << this->numSeparated()
      << " time: " << currentTime_
      << " lastContacts: " << lastContacts_
      << " peakContacts: " << peakContacts_ << "\n";
}

LoadPattern*
LadrunoAEMPattern::getCopy(void)
{
    LadrunoAEMPattern* cp = new LadrunoAEMPattern(this->getTag());
    cp->blocks_ = blocks_;
    cp->ifaces_ = ifaces_;
    cp->fixedDofs_ = fixedDofs_;
    cp->blockActive_ = blockActive_;
    cp->q_ = q_;
    cp->v_ = v_;
    cp->a_ = a_;
    cp->fInt_ = fInt_;
    cp->fIntPrev_ = fIntPrev_;
    cp->fCon_ = fCon_;
    cp->fConPrev_ = fConPrev_;
    cp->fDampPrev_ = fDampPrev_;
    cp->vHalf_ = vHalf_;
    cp->bondedCounts_ = bondedCounts_;
    cp->bondedPairs_ = bondedPairs_;
    cp->contact_ = contact_;
    cp->contactParams_ = contactParams_;
    cp->gx_ = gx_;
    cp->gy_ = gy_;
    cp->massDamp_ = massDamp_;
    cp->stiffDamp_ = stiffDamp_;
    cp->currentTime_ = currentTime_;
    cp->internalEnergy_ = internalEnergy_;
    cp->gravityWork_ = gravityWork_;
    cp->contactWork_ = contactWork_;
    cp->dampingWork_ = dampingWork_;
    cp->removedEnergy_ = removedEnergy_;
    cp->initialKE_ = initialKE_;
    cp->hasInitialKE_ = hasInitialKE_;
    cp->relaxCracked_ = relaxCracked_;
    cp->relaxCut_ = relaxCut_;
    cp->corotational_ = corotational_;
    cp->contactReady_ = contactReady_;
    cp->stepped_ = stepped_;
    cp->totalSteps_ = totalSteps_;
    cp->peakContacts_ = peakContacts_;
    cp->lastContacts_ = lastContacts_;
    return cp;
}

int
LadrunoAEMPattern::loadModelFile(const std::string& path)
{
    if (!blocks_.empty() || !ifaces_.empty()) {
        opserr << "WARNING LadrunoAEMPattern::loadModelFile -- engine already has blocks/interfaces; "
                  "load into a freshly initialized `aem init` pattern\n";
        return -1;
    }
    ladruno_aem_io::AEMModel2D model;
    std::vector<std::string> problems;
    if (ladruno_aem_io::readAEMModel2D(path, model, problems) < 0) {
        opserr << "ERROR aem model -- Contract 1 validation failed for '" << path.c_str() << "':\n";
        for (const std::string& p : problems) {
            opserr << "  " << p.c_str() << "\n";
        }
        return -1;
    }

    for (size_t i = 0; i < model.blocks.size(); ++i) {
        const auto& bs = model.blocks[i];
        const int bid = static_cast<int>(i);
        // Derive effective density rho from exact polygon area so addBlock computes exact mass,
        // then overwrite exact mass/iz/centroid0 from Contract 1 for bit-exact fidelity.
        const int nVerts = static_cast<int>(bs.worldVerts.size() / 2);
        const PolygonMassProps mp =
            computePolygonMassProperties(bs.worldVerts.data(), nVerts, bs.thickness, 1.0, nullptr);
        const double rhoEff = (mp.area > 0.0 && bs.thickness > 0.0)
            ? (bs.mass / (mp.area * bs.thickness))
            : 1.0;
        if (this->addBlock(bid, bs.thickness, rhoEff, bs.worldVerts, bs.E, bs.G, bs.mu, bs.reboundN) < 0) {
            return -1;
        }
        blocks_.back().centroid0[0] = bs.centroid[0];
        blocks_.back().centroid0[1] = bs.centroid[1];
        blocks_.back().mass = bs.mass;
        blocks_.back().iz = bs.iz;
        if (bs.fixed[0] || bs.fixed[1] || bs.fixed[2]) {
            this->fixBlock(bid, bs.fixed[0], bs.fixed[1], bs.fixed[2]);
        }
    }

    for (const auto& is : model.interfaces) {
        std::vector<RebarAdd> rbs;
        rbs.reserve(is.rebars.size());
        for (const auto& rs : is.rebars) {
            RebarAdd ra;
            ra.pt[0] = rs.pt[0]; ra.pt[1] = rs.pt[1];
            ra.area = rs.area;
            ra.axis[0] = rs.axis[0]; ra.axis[1] = rs.axis[1];
            ra.mat = rs.mat;
            rbs.push_back(ra);
        }
        if (this->addInterface(is.bi, is.bj, is.p0, is.p1, is.nSprings, is.mat,
                               is.shearLocking, is.cutRebarOnSep, rbs) < 0) {
            return -1;
        }
    }

    return 0;
}

int
LadrunoAEMPattern::configureOutput(const ladruno_aem_io::WriterConfig& cfg)
{
    if (!writer_) {
        writer_.reset(new ladruno_aem_io::AEMWriter());
    }
    std::string err;
    if (writer_->open(cfg, 2, err) < 0) {
        opserr << "ERROR aem output -- " << err.c_str() << "\n";
        return -1;
    }
    return 0;
}

void
LadrunoAEMPattern::closeOutput()
{
    if (writer_) {
        writer_->close();
    }
}

void
LadrunoAEMPattern::setContactParams(const ContactParams2D& params)
{
    contactParams_ = params;
    contactReady_ = false;
}

int
LadrunoAEMPattern::addBlock(int bid,
                            double thickness,
                            double rho,
                            const std::vector<double>& verts,
                            double E,
                            double G,
                            double mu,
                            double reboundN)
{
    const int expectedId = static_cast<int>(blocks_.size());
    if (bid != expectedId) {
        opserr << "WARNING LadrunoAEMPattern::addBlock -- expected sequential block id "
               << expectedId << ", got " << bid << "\n";
        return -1;
    }
    if (!(thickness > 0.0) || !(rho > 0.0) || !std::isfinite(thickness) || !std::isfinite(rho)) {
        opserr << "WARNING LadrunoAEMPattern::addBlock -- thickness and rho must be positive finite values\n";
        return -1;
    }
    if (verts.size() < 6 || (verts.size() % 2 != 0)) {
        opserr << "WARNING LadrunoAEMPattern::addBlock -- at least 3 (x,y) vertices required\n";
        return -1;
    }
    for (double v : verts) {
        if (!std::isfinite(v)) {
            opserr << "WARNING LadrunoAEMPattern::addBlock -- vertex coordinates must be finite\n";
            return -1;
        }
    }
    if (!(E > 0.0) || !(G >= 0.0) || !(mu >= 0.0) || !(reboundN >= 1.0)) {
        opserr << "WARNING LadrunoAEMPattern::addBlock -- invalid contact material properties "
                  "(need E > 0, G >= 0, mu >= 0, reboundN >= 1)\n";
        return -1;
    }

    BlockProxy2D blk;
    blk.bid = bid;
    blk.thickness = thickness;
    blk.E_contact = E;
    blk.G_contact = G;
    blk.mu_contact = mu;
    blk.rebound_n = reboundN;

    const int nVerts = static_cast<int>(verts.size() / 2);
    const PolygonMassProps mp =
        computePolygonMassProperties(verts.data(), nVerts, thickness, rho, &blk.localVerts);
    if (!(mp.area > 0.0) || !(mp.mass > 0.0) || !(mp.iz > 0.0)) {
        opserr << "WARNING LadrunoAEMPattern::addBlock -- degenerate polygon for block " << bid << "\n";
        return -1;
    }

    blk.centroid0[0] = mp.cx;
    blk.centroid0[1] = mp.cy;
    blk.area = mp.area;
    blk.mass = mp.mass;
    blk.iz = mp.iz;

    blocks_.push_back(blk);
    blockActive_.push_back(1);

    const size_t newNdof = 3 * blocks_.size();
    fixedDofs_.resize(newNdof, 0);
    q_.resize(newNdof, 0.0);
    v_.resize(newNdof, 0.0);
    a_.resize(newNdof, 0.0);
    fInt_.resize(newNdof, 0.0);
    fIntPrev_.resize(newNdof, 0.0);
    fCon_.resize(newNdof, 0.0);
    fConPrev_.resize(newNdof, 0.0);
    fDampPrev_.resize(newNdof, 0.0);
    vHalf_.resize(newNdof, 0.0);

    contactReady_ = false;
    return 0;
}

int
LadrunoAEMPattern::fixBlock(int bid, int ux, int uy, int rz)
{
    if (bid < 0 || bid >= static_cast<int>(blocks_.size())) {
        opserr << "WARNING LadrunoAEMPattern::fixBlock -- block id " << bid << " out of range\n";
        return -1;
    }
    const size_t base = static_cast<size_t>(3 * bid);
    const uint8_t flags[3] = {
        static_cast<uint8_t>(ux != 0 ? 1 : 0),
        static_cast<uint8_t>(uy != 0 ? 1 : 0),
        static_cast<uint8_t>(rz != 0 ? 1 : 0)
    };
    for (int d = 0; d < 3; ++d) {
        fixedDofs_[base + static_cast<size_t>(d)] = flags[d];
        if (flags[d]) {
            v_[base + static_cast<size_t>(d)] = 0.0;
            a_[base + static_cast<size_t>(d)] = 0.0;
        }
    }
    return 0;
}

int
LadrunoAEMPattern::addInterface(int bi,
                                int bj,
                                const double p0[2],
                                const double p1[2],
                                int nSprings,
                                const MatrixMat2D& mat,
                                bool shearLocking,
                                bool cutRebarOnSep,
                                const std::vector<RebarAdd>& rebars)
{
    const int nb = static_cast<int>(blocks_.size());
    if (bi < 0 || bi >= nb || bj < 0 || bj >= nb || bi == bj) {
        opserr << "WARNING LadrunoAEMPattern::addInterface -- invalid block pair ("
               << bi << ", " << bj << ")\n";
        return -1;
    }
    if (nSprings < 1) {
        opserr << "WARNING LadrunoAEMPattern::addInterface -- nSprings must be >= 1\n";
        return -1;
    }
    if (!(mat.E > 0.0) || !(mat.G >= 0.0)) {
        opserr << "WARNING LadrunoAEMPattern::addInterface -- need E > 0 and G >= 0\n";
        return -1;
    }
    const double segLen = std::hypot(p1[0] - p0[0], p1[1] - p0[1]);
    if (!(segLen > 0.0) || !std::isfinite(segLen)) {
        opserr << "WARNING LadrunoAEMPattern::addInterface -- zero-length interface segment\n";
        return -1;
    }

    const BlockProxy2D& b1 = blocks_[static_cast<size_t>(bi)];
    const BlockProxy2D& b2 = blocks_[static_cast<size_t>(bj)];
    const double T = std::min(b1.thickness, b2.thickness);

    Interface2DData iface = makeInterface2D(
        bi, bj, b1.centroid0, b2.centroid0, p0, p1, T, nSprings, mat, shearLocking, cutRebarOnSep);

    if (mat.kind == LadrunoAEMKernel2D::MAT_CONCRETE) {
        if (mat.Gf > 0.0) {
            double lMax = 0.0;
            if (!LadrunoAEMKernel2D::checkSnapBackGuard2D(iface.L, mat.E, mat.ft, mat.Gf, &lMax)) {
                opserr << "WARNING LadrunoAEMPattern::addInterface -- snap-back violation (L="
                       << iface.L << " >= 2*E*G_f/ft^2=" << lMax << "); refine block size\n";
                return -1;
            }
        } else {
            static std::atomic<bool> warnedPatternNoGf{false};
            if (!warnedPatternNoGf.exchange(true)) {
                opserr << "NOTE LadrunoAEMPattern: concrete interface without G_f uses "
                          "block-size-dependent strain softening; supply -gf (or Contract 1 col 12) "
                          "for mesh-objective fracture\n";
            }
        }
    }

    for (const RebarAdd& rb : rebars) {
        const double alen = std::hypot(rb.axis[0], rb.axis[1]);
        if (!(rb.area > 0.0) || !(alen > 0.0)) {
            opserr << "WARNING LadrunoAEMPattern::addInterface -- rebar needs area > 0 and non-zero axis\n";
            return -1;
        }
        addRebarSpring2D(iface, b1.centroid0, b2.centroid0, rb.pt, rb.area, rb.axis, rb.mat);
    }

    ifaces_.push_back(iface);
    const uint64_t pkey = packPairKey(bi, bj);
    bondedCounts_[pkey] += 1;
    bondedPairs_.insert(pkey);
    return 0;
}

double
LadrunoAEMPattern::estimateCriticalDt() const
{
    // Conservative per-block Gershgorin bound over ALL active interfaces touching
    // each block (translational + rotational rows, including rebar and coupling):
    //   omega_max^2 <= max_{free DOF i} ( sum_j |K_ij| / m_i ).
    // Accounts for multi-neighbour grids (1D chain -> exact 4k/m; 2D grid -> 8k/m)
    // and stiffness-proportional damping beta_K (Belytschko stability factor).
    const size_t nb = blocks_.size();
    if (nb == 0) {
        return 1.0e-4;
    }

    std::vector<double> rowSum(3 * nb, 0.0);
    const double zero3[3] = {0.0, 0.0, 0.0};

    for (const Interface2DData& iface : ifaces_) {
        if (iface.separated) continue;
        Interface2DData elCopy = iface;
        elCopy.mat.kind = LadrunoAEMKernel2D::MAT_ELASTIC;
        elCopy.separated = false;
        double fTmp[6];
        double kTmp[36];
        interfaceResidualAndTangent(elCopy, zero3, zero3, fTmp, kTmp, false, corotational_, false);

        const size_t baseI = static_cast<size_t>(3 * iface.bi);
        const size_t baseJ = static_cast<size_t>(3 * iface.bj);
        for (int r = 0; r < 3; ++r) {
            double sumI = 0.0;
            double sumJ = 0.0;
            for (int c = 0; c < 6; ++c) {
                sumI += std::fabs(kTmp[r * 6 + c]);
                sumJ += std::fabs(kTmp[(3 + r) * 6 + c]);
            }
            rowSum[baseI + static_cast<size_t>(r)] += sumI;
            rowSum[baseJ + static_cast<size_t>(r)] += sumJ;
        }
    }

    // Add conservative contact-stiffness bound (two-body factor 2*knC, plus worst lever arm)
    if (contactParams_.nf > 0.0) {
        for (size_t i = 0; i < nb; ++i) {
            const BlockProxy2D& b = blocks_[i];
            const double knC = b.E_contact * contactParams_.nf * b.thickness;
            const double kBound = 2.0 * knC;
            double r2Max = 0.0;
            const size_t nv = b.localVerts.size() / 2;
            for (size_t k = 0; k < nv; ++k) {
                const double lx = b.localVerts[2 * k];
                const double ly = b.localVerts[2 * k + 1];
                const double r2 = lx * lx + ly * ly;
                if (r2 > r2Max) r2Max = r2;
            }
            const size_t base = 3 * i;
            rowSum[base + 0] = std::max(rowSum[base + 0], kBound);
            rowSum[base + 1] = std::max(rowSum[base + 1], kBound);
            rowSum[base + 2] = std::max(rowSum[base + 2], kBound * r2Max);
        }
    }

    double omega2Max = 0.0;
    for (size_t i = 0; i < nb; ++i) {
        const BlockProxy2D& b = blocks_[i];
        const size_t base = 3 * i;
        if (!fixedDofs_[base + 0] && b.mass > 0.0) {
            omega2Max = std::max(omega2Max, rowSum[base + 0] / b.mass);
        }
        if (!fixedDofs_[base + 1] && b.mass > 0.0) {
            omega2Max = std::max(omega2Max, rowSum[base + 1] / b.mass);
        }
        if (!fixedDofs_[base + 2] && b.iz > 0.0) {
            omega2Max = std::max(omega2Max, rowSum[base + 2] / b.iz);
        }
    }

    if (omega2Max <= 0.0) {
        return 1.0e-4;
    }
    const double omegaMax = std::sqrt(omega2Max);
    double dtCrit = 2.0 / omegaMax;
    if (stiffDamp_ > 0.0) {
        const double xiMax = 0.5 * stiffDamp_ * omegaMax;
        dtCrit *= (std::sqrt(1.0 + xiMax * xiMax) - xiMax);
    }
    return dtCrit;
}

int
LadrunoAEMPattern::analyze(int nSteps, double dt)
{
    if (nSteps < 0) {
        opserr << "WARNING LadrunoAEMPattern::analyze -- nSteps must be >= 0\n";
        return -1;
    }
    if (!(dt > 0.0) || !std::isfinite(dt)) {
        opserr << "WARNING LadrunoAEMPattern::analyze -- dt must be positive and finite\n";
        return -1;
    }
    const int nb = static_cast<int>(blocks_.size());
    if (nb == 0) {
        opserr << "WARNING LadrunoAEMPattern::analyze -- no blocks defined\n";
        return -1;
    }
    if (nSteps == 0) {
        return 0;
    }

    if (!contactReady_) {
        if (!contact_.configure(blocks_, contactParams_)) {
            opserr << "ERROR LadrunoAEMPattern::analyze -- block count (> 1048574) or polygon "
                      "vertex count (> 255) exceeds contact slot key limits\n";
            return -1;
        }
        contactReady_ = true;
    }

    const int ndof = 3 * nb;
    std::vector<double> mass(static_cast<size_t>(ndof), 0.0);
    std::vector<double> invM(static_cast<size_t>(ndof), 0.0);
    std::vector<double> fExt(static_cast<size_t>(ndof), 0.0);

    for (int i = 0; i < nb; ++i) {
        const BlockProxy2D& b = blocks_[static_cast<size_t>(i)];
        const bool active = (blockActive_[static_cast<size_t>(i)] != 0);
        const size_t base = static_cast<size_t>(3 * i);
        mass[base + 0] = b.mass;
        mass[base + 1] = b.mass;
        mass[base + 2] = b.iz;
        invM[base + 0] = (!active || fixedDofs_[base + 0]) ? 0.0 : (1.0 / b.mass);
        invM[base + 1] = (!active || fixedDofs_[base + 1]) ? 0.0 : (1.0 / b.mass);
        invM[base + 2] = (!active || fixedDofs_[base + 2]) ? 0.0 : (1.0 / b.iz);
        fExt[base + 0] = active ? (gx_ * b.mass) : 0.0;
        fExt[base + 1] = active ? (gy_ * b.mass) : 0.0;
        fExt[base + 2] = 0.0;
    }

    if (!hasInitialKE_) {
        initialKE_ = kineticEnergy();
        hasInitialKE_ = true;
    }

    // Initial acceleration at t = 0 on the first analyze call after init/reset/removal
    // (commit=false on contact so restart never advances friction by an extra ks*vt*dt).
    if (!stepped_) {
        std::fill(fInt_.begin(), fInt_.end(), 0.0);
        for (Interface2DData& ifc : ifaces_) {
            if (ifc.separated) continue;
            double fe[6];
            interfaceResidualAndTangent(ifc,
                                        &q_[static_cast<size_t>(3 * ifc.bi)],
                                        &q_[static_cast<size_t>(3 * ifc.bj)],
                                        fe,
                                        nullptr,
                                        false,
                                        corotational_,
                                        false,
                                        0.1);
            for (int k = 0; k < 3; ++k) {
                fInt_[static_cast<size_t>(3 * ifc.bi + k)] += fe[k];
                fInt_[static_cast<size_t>(3 * ifc.bj + k)] += fe[3 + k];
            }
            LadrunoAEMKernel2D::revertInterfaceTrial(ifc);
        }
        const int nCon0 = contact_.computeForces(
            blocks_, q_.data(), v_.data(), dt, bondedPairs_, fCon_.data(), false, blockActive_.data());
        lastContacts_ = nCon0;
        if (nCon0 > peakContacts_) peakContacts_ = nCon0;

        for (int i = 0; i < ndof; ++i) {
            const size_t idx = static_cast<size_t>(i);
            if (invM[idx] == 0.0) {
                v_[idx] = 0.0;
                a_[idx] = 0.0;
                fDampPrev_[idx] = 0.0;
            } else {
                const double fMassDamp = (massDamp_ > 0.0) ? (massDamp_ * mass[idx] * v_[idx]) : 0.0;
                fDampPrev_[idx] = fMassDamp;
                a_[idx] = invM[idx] * (fExt[idx] + fCon_[idx] - fInt_[idx] - fMassDamp);
                if (!std::isfinite(a_[idx])) {
                    opserr << "ERROR LadrunoAEMPattern::analyze -- non-finite initial acceleration "
                              "(block " << (i / 3) << ", dof " << (i % 3) << ")\n";
                    return -1;
                }
            }
        }
        stepped_ = true;
    }

    const double tStart = currentTime_;

    // Open Contract 2 stage on first analyze when output is configured, and emit initial state (step 0)
    if (writer_ && writer_->isConfigured() && !writer_->stageOpen()) {
        std::string ioErr;
        if (writer_->openStage(*this, totalSteps_, currentTime_, ioErr) < 0) {
            opserr << "ERROR aem output -- " << ioErr.c_str() << "\n";
            return -1;
        }
        if (writer_->writeOutput(totalSteps_, currentTime_, *this, ioErr) < 0) {
            opserr << "ERROR aem output -- " << ioErr.c_str() << "\n";
            return -1;
        }
    }

    for (int step = 0; step < nSteps; ++step) {
        // 1. Half-step velocity & full-step displacement
        for (int i = 0; i < ndof; ++i) {
            const size_t idx = static_cast<size_t>(i);
            if (invM[idx] == 0.0) {
                vHalf_[idx] = 0.0;
            } else {
                vHalf_[idx] = v_[idx] + 0.5 * dt * a_[idx];
                q_[idx] += dt * vHalf_[idx];
            }
        }

        // 2. Internal interface forces (forces-only fast path) + state commit
        fIntPrev_ = fInt_;
        fConPrev_ = fCon_;
        std::fill(fInt_.begin(), fInt_.end(), 0.0);
        for (Interface2DData& ifc : ifaces_) {
            if (ifc.separated) continue;
            double fe[6];
            interfaceResidualAndTangent(ifc,
                                        &q_[static_cast<size_t>(3 * ifc.bi)],
                                        &q_[static_cast<size_t>(3 * ifc.bj)],
                                        fe,
                                        nullptr,
                                        false,
                                        corotational_,
                                        false,
                                        0.1);
            for (int k = 0; k < 3; ++k) {
                fInt_[static_cast<size_t>(3 * ifc.bi + k)] += fe[k];
                fInt_[static_cast<size_t>(3 * ifc.bj + k)] += fe[3 + k];
            }
            if (commitInterface(ifc)) {
                const uint64_t pkey = packPairKey(ifc.bi, ifc.bj);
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

        // 3. Open-universe rigid-block & ground contact
        const int nCon = contact_.computeForces(
            blocks_, q_.data(), vHalf_.data(), dt, bondedPairs_, fCon_.data(), true, blockActive_.data());
        lastContacts_ = nCon;
        if (nCon > peakContacts_) peakContacts_ = nCon;

        // 4. Energy balance accumulation (trapezoidal work on free DOFs) + velocity update
        for (int i = 0; i < ndof; ++i) {
            const size_t idx = static_cast<size_t>(i);
            if (invM[idx] == 0.0) {
                v_[idx] = 0.0;
                a_[idx] = 0.0;
                continue;
            }
            const double dq = dt * vHalf_[idx];
            internalEnergy_ += 0.5 * (fIntPrev_[idx] + fInt_[idx]) * dq;
            gravityWork_ += fExt[idx] * dq;
            contactWork_ -= 0.5 * (fConPrev_[idx] + fCon_[idx]) * dq;

            double fDamp = 0.0;
            if (massDamp_ > 0.0) {
                fDamp += massDamp_ * mass[idx] * vHalf_[idx];
            }
            if (stiffDamp_ > 0.0) {
                fDamp += stiffDamp_ * (fInt_[idx] - fIntPrev_[idx]) / dt;
            }
            dampingWork_ += 0.5 * (fDampPrev_[idx] + fDamp) * dq;
            fDampPrev_[idx] = fDamp;
            const double aNew = invM[idx] * (fExt[idx] + fCon_[idx] - fInt_[idx] - fDamp);
            const double vNew = vHalf_[idx] + 0.5 * dt * aNew;
            if (!std::isfinite(q_[idx]) || !std::isfinite(vNew) || !std::isfinite(aNew)) {
                currentTime_ = tStart + static_cast<double>(step + 1) * dt;
                opserr << "ERROR LadrunoAEMPattern::analyze -- non-finite state at step "
                       << (step + 1) << " (block " << (i / 3) << ", dof " << (i % 3) << ")\n";
                return -1;
            }
            v_[idx] = vNew;
            a_[idx] = aNew;
        }

        totalSteps_++;
        const double stepTime = tStart + static_cast<double>(step + 1) * dt;
        if (writer_ && writer_->stageOpen()) {
            const int every = writer_->config().every;
            if ((totalSteps_ % every) == 0) {
                std::string ioErr;
                if (writer_->writeOutput(totalSteps_, stepTime, *this, ioErr) < 0) {
                    currentTime_ = stepTime;
                    opserr << "ERROR aem output -- " << ioErr.c_str() << "\n";
                    return -1;
                }
            }
        }
    }

    currentTime_ = tStart + static_cast<double>(nSteps) * dt;
    // Always flush the final state of an analyze call when nSteps % every != 0
    // so Contract 2 archives never drop the trailing step.
    if (writer_ && writer_->stageOpen() && (totalSteps_ % writer_->config().every) != 0) {
        std::string ioErr;
        if (writer_->writeOutput(totalSteps_, currentTime_, *this, ioErr) < 0) {
            opserr << "ERROR aem output -- " << ioErr.c_str() << "\n";
            return -1;
        }
    }
    return 0;
}

int
LadrunoAEMPattern::relax(int maxSteps, double dt, double tol, bool resetTime, bool commitDamage)
{
    if (maxSteps < 1 || !(dt > 0.0) || !std::isfinite(dt) || !(tol > 0.0) || !std::isfinite(tol)) {
        opserr << "WARNING LadrunoAEMPattern::relax -- need maxSteps >= 1, dt > 0, tol > 0\n";
        return -1;
    }
    const int nb = static_cast<int>(blocks_.size());
    if (nb == 0) {
        opserr << "WARNING LadrunoAEMPattern::relax -- no blocks defined\n";
        return -1;
    }
    if (!contactReady_) {
        if (!contact_.configure(blocks_, contactParams_)) {
            opserr << "ERROR LadrunoAEMPattern::relax -- contact limits exceeded\n";
            return -1;
        }
        contactReady_ = true;
    }

    auto countSpringDamage = [&]() -> std::pair<int, int> {
        int cracked = 0;
        int cut = 0;
        for (const Interface2DData& ifc : ifaces_) {
            for (const auto& sp : ifc.springs) {
                if (sp.state.cracked) ++cracked;
                if (sp.state.cut) ++cut;
            }
        }
        return {cracked, cut};
    };
    const auto dmgBefore = countSpringDamage();
    relaxCracked_ = 0;
    relaxCut_ = 0;

    const int ndof = 3 * nb;
    std::vector<double> invM(static_cast<size_t>(ndof), 0.0);
    std::vector<double> fExt(static_cast<size_t>(ndof), 0.0);
    double fExtMax = 0.0;
    double rCharSum = 0.0;
    int rCharCnt = 0;

    for (int i = 0; i < nb; ++i) {
        const BlockProxy2D& b = blocks_[static_cast<size_t>(i)];
        const bool active = (blockActive_[static_cast<size_t>(i)] != 0);
        const size_t base = static_cast<size_t>(3 * i);
        invM[base + 0] = (!active || fixedDofs_[base + 0]) ? 0.0 : (1.0 / b.mass);
        invM[base + 1] = (!active || fixedDofs_[base + 1]) ? 0.0 : (1.0 / b.mass);
        invM[base + 2] = (!active || fixedDofs_[base + 2]) ? 0.0 : (1.0 / b.iz);
        fExt[base + 0] = active ? (gx_ * b.mass) : 0.0;
        fExt[base + 1] = active ? (gy_ * b.mass) : 0.0;
        fExt[base + 2] = 0.0;
        if (invM[base + 0] > 0.0) fExtMax = std::max(fExtMax, std::fabs(fExt[base + 0]));
        if (invM[base + 1] > 0.0) fExtMax = std::max(fExtMax, std::fabs(fExt[base + 1]));
        if (active && b.mass > 0.0 && b.iz > 0.0) {
            rCharSum += std::sqrt(b.iz / b.mass);
            ++rCharCnt;
        }
    }
    const double rChar = (rCharCnt > 0) ? (rCharSum / static_cast<double>(rCharCnt)) : 1.0;

    // Zero velocities to begin kinetic-damping dynamic relaxation (Cundall 1976 / ADR-21).
    std::fill(v_.begin(), v_.end(), 0.0);
    std::fill(a_.begin(), a_.end(), 0.0);

    double fScale = fExtMax;

    auto evalForces = [&](bool doCommit) -> double {
        std::fill(fInt_.begin(), fInt_.end(), 0.0);
        for (Interface2DData& ifc : ifaces_) {
            if (ifc.separated) continue;
            double fe[6];
            interfaceResidualAndTangent(ifc,
                                        &q_[static_cast<size_t>(3 * ifc.bi)],
                                        &q_[static_cast<size_t>(3 * ifc.bj)],
                                        fe,
                                        nullptr,
                                        false,
                                        corotational_,
                                        false,
                                        0.1);
            for (int k = 0; k < 3; ++k) {
                fInt_[static_cast<size_t>(3 * ifc.bi + k)] += fe[k];
                fInt_[static_cast<size_t>(3 * ifc.bj + k)] += fe[3 + k];
            }
            if (doCommit) {
                if (commitInterface(ifc)) {
                    const uint64_t pkey = packPairKey(ifc.bi, ifc.bj);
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
                revertInterfaceTrial(ifc);
            }
        }
        contact_.computeForces(
            blocks_, q_.data(), v_.data(), dt, bondedPairs_, fCon_.data(), doCommit, blockActive_.data());

        // Unit-independent scale fallback when gravity / external force is zero.
        if (!(fScale > 0.0)) {
            double maxForce = 0.0;
            for (int i = 0; i < nb; ++i) {
                const size_t base = static_cast<size_t>(3 * i);
                if (invM[base + 0] > 0.0) {
                    maxForce = std::max(maxForce, std::fabs(fInt_[base + 0] - fCon_[base + 0]));
                }
                if (invM[base + 1] > 0.0) {
                    maxForce = std::max(maxForce, std::fabs(fInt_[base + 1] - fCon_[base + 1]));
                }
                if (invM[base + 2] > 0.0 && rChar > 0.0) {
                    maxForce = std::max(maxForce, std::fabs(fInt_[base + 2] - fCon_[base + 2]) / rChar);
                }
            }
            fScale = (maxForce > 0.0) ? maxForce : 1.0;
        }
        const double mScale = fScale * rChar;

        double maxRel = 0.0;
        for (int i = 0; i < ndof; ++i) {
            const size_t idx = static_cast<size_t>(i);
            if (invM[idx] == 0.0) {
                a_[idx] = 0.0;
            } else {
                const double r = fExt[idx] + fCon_[idx] - fInt_[idx];
                const double denom = ((i % 3) == 2) ? mScale : fScale;
                const double rel = std::fabs(r) / denom;
                if (rel > maxRel) maxRel = rel;
                a_[idx] = invM[idx] * r;
            }
        }
        return maxRel;
    };

    double relRes = evalForces(commitDamage);
    if (relRes <= tol) {
        if (!commitDamage) {
            evalForces(true);
        }
        const auto dmgAfter = countSpringDamage();
        relaxCracked_ = std::max(0, dmgAfter.first - dmgBefore.first);
        relaxCut_ = std::max(0, dmgAfter.second - dmgBefore.second);
        if (resetTime) currentTime_ = 0.0;
        stepped_ = false;
        return 0;
    }

    double kePrev = 0.0;
    int convergedSteps = -1;
    for (int step = 1; step <= maxSteps; ++step) {
        // Explicit leap step
        for (int i = 0; i < ndof; ++i) {
            const size_t idx = static_cast<size_t>(i);
            if (invM[idx] == 0.0) {
                vHalf_[idx] = 0.0;
            } else {
                vHalf_[idx] = v_[idx] + 0.5 * dt * a_[idx];
                q_[idx] += dt * vHalf_[idx];
            }
        }

        relRes = evalForces(commitDamage);

        for (int i = 0; i < ndof; ++i) {
            const size_t idx = static_cast<size_t>(i);
            if (invM[idx] == 0.0) {
                v_[idx] = 0.0;
            } else {
                v_[idx] = vHalf_[idx] + 0.5 * dt * a_[idx];
                if (!std::isfinite(q_[idx]) || !std::isfinite(v_[idx]) || !std::isfinite(a_[idx])) {
                    opserr << "ERROR LadrunoAEMPattern::relax -- non-finite state at step " << step << "\n";
                    return -1;
                }
            }
        }

        const double keCur = this->kineticEnergy();
        if (keCur < kePrev && kePrev > 0.0) {
            // Kinetic energy peak detected: pull back half step and zero all velocities!
            for (int i = 0; i < ndof; ++i) {
                const size_t idx = static_cast<size_t>(i);
                if (invM[idx] != 0.0) {
                    q_[idx] -= 0.5 * dt * vHalf_[idx];
                }
                v_[idx] = 0.0;
                vHalf_[idx] = 0.0;
            }
            relRes = evalForces(commitDamage);
            kePrev = 0.0;
        } else {
            kePrev = keCur;
        }

        if (relRes <= tol) {
            convergedSteps = step;
            break;
        }
    }

    // If transient commits were deferred (-noDamage), commit once at the final equilibrium state.
    if (!commitDamage) {
        evalForces(true);
    }

    const auto dmgAfter = countSpringDamage();
    relaxCracked_ = std::max(0, dmgAfter.first - dmgBefore.first);
    relaxCut_ = std::max(0, dmgAfter.second - dmgBefore.second);

    std::fill(v_.begin(), v_.end(), 0.0);
    std::fill(vHalf_.begin(), vHalf_.end(), 0.0);
    std::fill(a_.begin(), a_.end(), 0.0);
    std::fill(fDampPrev_.begin(), fDampPrev_.end(), 0.0);
    // Reset cumulative dynamic work trackers so post-relaxation collapse starts clean
    internalEnergy_ = 0.0;
    gravityWork_ = 0.0;
    contactWork_ = 0.0;
    dampingWork_ = 0.0;
    removedEnergy_ = 0.0;
    initialKE_ = 0.0;
    hasInitialKE_ = false;
    if (resetTime) currentTime_ = 0.0;
    stepped_ = false;

    if (convergedSteps < 0) {
        opserr << "WARNING LadrunoAEMPattern::relax -- did not converge within " << maxSteps
               << " steps (relRes=" << relRes << " > tol=" << tol << ")\n";
        return -1;
    }
    return convergedSteps;
}

int
LadrunoAEMPattern::removeInterface(int iid)
{
    if (iid < 0 || iid >= static_cast<int>(ifaces_.size())) {
        opserr << "WARNING LadrunoAEMPattern::removeInterface -- interface id " << iid << " out of range\n";
        return -1;
    }
    Interface2DData& ifc = ifaces_[static_cast<size_t>(iid)];
    if (!ifc.separated) {
        // Reclassify recoverable elastic strain energy from internalEnergy_ to
        // removedEnergy_ so total energy balance RES stays continuous across removal.
        const double uRemoved = LadrunoAEMKernel2D::interfaceElasticEnergy(ifc);
        internalEnergy_ -= uRemoved;
        removedEnergy_ += uRemoved;
        ifc.separated = true;
        for (auto& sp : ifc.springs) {
            sp.state.cracked = true;
            sp.state.cut = true;
            sp.state.sig_c = 0.0;
            sp.state.tau_c = 0.0;
            sp.trial = sp.state;
        }
        for (auto& rb : ifc.rebars) {
            rb.state.cut = true;
            rb.state.soften_rem = 0.0;
            rb.state.sig_c = 0.0;
            rb.state.tau_c = 0.0;
            rb.trial = rb.state;
        }
        const uint64_t pkey = packPairKey(ifc.bi, ifc.bj);
        auto it = bondedCounts_.find(pkey);
        if (it != bondedCounts_.end()) {
            if (--(it->second) <= 0) {
                bondedCounts_.erase(it);
                bondedPairs_.erase(pkey);
            }
        }
        stepped_ = false;  // recompute initial acceleration at start of next analyze
    }
    return 0;
}

int
LadrunoAEMPattern::removeBlock(int bid)
{
    if (bid < 0 || bid >= static_cast<int>(blocks_.size())) {
        opserr << "WARNING LadrunoAEMPattern::removeBlock -- block id " << bid << " out of range\n";
        return -1;
    }
    if (blockActive_[static_cast<size_t>(bid)] != 0) {
        if (!hasInitialKE_) {
            initialKE_ = kineticEnergy();
            hasInitialKE_ = true;
        }
        const BlockProxy2D& b = blocks_[static_cast<size_t>(bid)];
        const size_t base = static_cast<size_t>(3 * bid);
        const double vx = v_[base + 0];
        const double vy = v_[base + 1];
        const double wz = v_[base + 2];
        removedEnergy_ += 0.5 * (b.mass * (vx * vx + vy * vy) + b.iz * wz * wz);
    }
    blockActive_[static_cast<size_t>(bid)] = 0;
    const size_t base = static_cast<size_t>(3 * bid);
    for (int d = 0; d < 3; ++d) {
        v_[base + static_cast<size_t>(d)] = 0.0;
        a_[base + static_cast<size_t>(d)] = 0.0;
        fDampPrev_[base + static_cast<size_t>(d)] = 0.0;
    }
    for (int i = 0; i < static_cast<int>(ifaces_.size()); ++i) {
        if (ifaces_[static_cast<size_t>(i)].bi == bid || ifaces_[static_cast<size_t>(i)].bj == bid) {
            this->removeInterface(i);
        }
    }
    stepped_ = false;
    return 0;
}

void
LadrunoAEMPattern::reset()
{
    std::fill(blockActive_.begin(), blockActive_.end(), 1);
    std::fill(q_.begin(), q_.end(), 0.0);
    std::fill(v_.begin(), v_.end(), 0.0);
    std::fill(a_.begin(), a_.end(), 0.0);
    std::fill(fInt_.begin(), fInt_.end(), 0.0);
    std::fill(fIntPrev_.begin(), fIntPrev_.end(), 0.0);
    std::fill(fCon_.begin(), fCon_.end(), 0.0);
    std::fill(fConPrev_.begin(), fConPrev_.end(), 0.0);
    std::fill(fDampPrev_.begin(), fDampPrev_.end(), 0.0);
    std::fill(vHalf_.begin(), vHalf_.end(), 0.0);
    internalEnergy_ = 0.0;
    gravityWork_ = 0.0;
    contactWork_ = 0.0;
    dampingWork_ = 0.0;
    removedEnergy_ = 0.0;
    initialKE_ = 0.0;
    hasInitialKE_ = false;
    relaxCracked_ = 0;
    relaxCut_ = 0;

    bondedCounts_.clear();
    bondedPairs_.clear();
    for (Interface2DData& ifc : ifaces_) {
        revertInterfaceToStart(ifc);
        const uint64_t pkey = packPairKey(ifc.bi, ifc.bj);
        bondedCounts_[pkey] += 1;
        bondedPairs_.insert(pkey);
    }

    contact_.reset();
    contactReady_ = false;
    stepped_ = false;
    totalSteps_ = 0;
    currentTime_ = 0.0;
    peakContacts_ = 0;
    lastContacts_ = 0;
    if (writer_ && writer_->stageOpen()) {
        // Close current stage cleanly; next analyze opens MODEL_STAGE[k+1]
        writer_->flush();
        writer_->closeStage();
    }
}

int
LadrunoAEMPattern::numSeparated() const
{
    int count = 0;
    for (const Interface2DData& ifc : ifaces_) {
        if (ifc.separated) ++count;
    }
    return count;
}

double
LadrunoAEMPattern::kineticEnergy() const
{
    double ke = 0.0;
    const size_t nb = blocks_.size();
    for (size_t i = 0; i < nb; ++i) {
        const BlockProxy2D& b = blocks_[i];
        const double vx = v_[3 * i + 0];
        const double vy = v_[3 * i + 1];
        const double wz = v_[3 * i + 2];
        ke += 0.5 * (b.mass * (vx * vx + vy * vy) + b.iz * wz * wz);
    }
    return ke;
}

int
LadrunoAEMPattern::getBlockData(const std::string& kind,
                                int bid,
                                std::vector<double>& outVec) const
{
    const int nb = static_cast<int>(blocks_.size());
    if (bid >= nb) {
        return -1;
    }
    int mode = -1;
    if (kind == "disp") mode = 0;
    else if (kind == "vel") mode = 1;
    else if (kind == "centroid") mode = 2;
    else if (kind == "mass") mode = 3;
    else return -1;

    const int iStart = (bid < 0) ? 0 : bid;
    const int iEnd = (bid < 0) ? nb : (bid + 1);
    outVec.clear();
    outVec.reserve(static_cast<size_t>(3 * (iEnd - iStart)));

    for (int i = iStart; i < iEnd; ++i) {
        const size_t base = static_cast<size_t>(3 * i);
        const BlockProxy2D& b = blocks_[static_cast<size_t>(i)];
        if (mode == 0) {
            outVec.push_back(q_[base + 0]);
            outVec.push_back(q_[base + 1]);
            outVec.push_back(q_[base + 2]);
        } else if (mode == 1) {
            outVec.push_back(v_[base + 0]);
            outVec.push_back(v_[base + 1]);
            outVec.push_back(v_[base + 2]);
        } else if (mode == 2) {
            outVec.push_back(b.centroid0[0] + q_[base + 0]);
            outVec.push_back(b.centroid0[1] + q_[base + 1]);
            outVec.push_back(q_[base + 2]);
        } else {
            outVec.push_back(b.mass);
            outVec.push_back(b.mass);
            outVec.push_back(b.iz);
        }
    }
    return 0;
}
