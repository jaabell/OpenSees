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

// LadrunoAEMPattern — Mode-F LoadPattern-hosted explicit 2D Applied Element
// Method (AEM) collapse engine (PATTERN_TAG_LadrunoAEM = 33028).
//
// Shares header-only, OpenSees-free numerical kernels:
//   - LadrunoAEMKernel2D.h        (corotational face + rebar springs)
//   - LadrunoAEMContact2DKernel.h (spatial-hash open-universe rigid contact)

#ifndef LadrunoAEMPattern_h
#define LadrunoAEMPattern_h

#include <LoadPattern.h>

#include "LadrunoAEMKernel2D.h"
#include "LadrunoAEMContact2DKernel.h"
#include "LadrunoAEMIO.h"

#include <cstdint>
#include <memory>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

class Channel;
class FEM_ObjectBroker;
class OPS_Stream;

class LadrunoAEMPattern : public LoadPattern
{
public:
    struct RebarAdd {
        double pt[2] = {0.0, 0.0};
        double area = 0.0;
        double axis[2] = {1.0, 0.0};
        LadrunoAEMKernel2D::RebarMat2D mat;
    };

    explicit LadrunoAEMPattern(int tag);
    LadrunoAEMPattern();
    virtual ~LadrunoAEMPattern();

    // ---- LoadPattern overrides ---------------------------------------------
    void applyLoad(double pseudoTime = 0.0) override;
    int sendSelf(int commitTag, Channel& theChannel) override;
    int recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker& theBroker) override;
    void Print(OPS_Stream& s, int flag = 0) override;
    LoadPattern* getCopy(void) override;

    // ---- Engine configuration ----------------------------------------------
    void setContactParams(const LadrunoAEMContact2DKernel::ContactParams2D& params);
    const LadrunoAEMContact2DKernel::ContactParams2D& contactParams() const { return contactParams_; }
    void setGravity(double gx, double gy) { gx_ = gx; gy_ = gy; }
    void setDamping(double massDamp, double stiffDamp) { massDamp_ = massDamp; stiffDamp_ = stiffDamp; }
    void setCorotational(bool corot) { corotational_ = corot; }

    // ---- Model construction ------------------------------------------------
    int addBlock(int bid,
                 double thickness,
                 double rho,
                 const std::vector<double>& verts,
                 double E,
                 double G,
                 double mu,
                 double reboundN);

    int fixBlock(int bid, int ux, int uy, int rz);

    int addInterface(int bi,
                     int bj,
                     const double p0[2],
                     const double p1[2],
                     int nSprings,
                     const LadrunoAEMKernel2D::MatrixMat2D& mat,
                     bool shearLocking,
                     bool cutRebarOnSep,
                     const std::vector<RebarAdd>& rebars);

    // ---- Contract 1 & 2 HDF5 I/O (LadrunoAEMIO) ----------------------------
    int loadModelFile(const std::string& path);
    int configureOutput(const ladruno_aem_io::WriterConfig& cfg);
    void closeOutput();

    // ---- Explicit analysis, dynamic relaxation & removal -------------------
    double estimateCriticalDt() const;
    int analyze(int nSteps, double dt);
    // Kinetic-damping dynamic relaxation (Cundall 1976 / ADR-21) to reach static
    // gravity equilibrium prior to sudden column/interface removal.
    // When commitDamage == false (-noDamage), spring cracking/cutting is NOT
    // committed during the pseudo-dynamic transient; only the converged equilibrium
    // state is committed once at the end.
    // Returns steps taken (>= 0) on convergence, or -1 on error / non-convergence.
    int relax(int maxSteps, double dt, double tol = 1.0e-4, bool resetTime = true, bool commitDamage = true);
    int removeInterface(int iid);
    int removeBlock(int bid);
    void reset();

    // ---- Queries -----------------------------------------------------------
    int numBlocks() const { return static_cast<int>(blocks_.size()); }
    int numInterfaces() const { return static_cast<int>(ifaces_.size()); }
    int numSeparated() const;
    int peakContacts() const { return peakContacts_; }
    int lastContacts() const { return lastContacts_; }
    double currentTime() const { return currentTime_; }
    double kineticEnergy() const;
    double internalEnergy() const { return internalEnergy_; }
    double gravityWork() const { return gravityWork_; }
    double contactWork() const { return contactWork_; }
    double dampingWork() const { return dampingWork_; }
    double removedEnergy() const { return removedEnergy_; }
    int relaxCracked() const { return relaxCracked_; }
    int relaxCut() const { return relaxCut_; }
    double totalEnergyResidual() const {
        const double keCur = kineticEnergy();
        const double ke0 = hasInitialKE_ ? initialKE_ : keCur;
        return (keCur - ke0) + internalEnergy_ + contactWork_ + dampingWork_ + removedEnergy_ - gravityWork_;
    }
    double initialKineticEnergy() const { return hasInitialKE_ ? initialKE_ : kineticEnergy(); }

    // Read-only accessors for Contract 2 I/O (LadrunoAEMIO)
    const std::vector<LadrunoAEMContact2DKernel::BlockProxy2D>& blocks() const { return blocks_; }
    const std::vector<LadrunoAEMKernel2D::Interface2DData>& interfaces() const { return ifaces_; }
    const std::vector<uint8_t>& fixedDofs() const { return fixedDofs_; }
    const std::vector<double>& displacements() const { return q_; }
    const std::vector<double>& velocities() const { return v_; }
    double gravityX() const { return gx_; }
    double gravityY() const { return gy_; }

    // kind: "disp", "vel", "centroid", "mass"
    // bid < 0 returns all 3*nBlocks values; bid >= 0 returns 3 values for that block.
    int getBlockData(const std::string& kind, int bid, std::vector<double>& outVec) const;

private:
    std::vector<LadrunoAEMContact2DKernel::BlockProxy2D> blocks_;
    std::vector<LadrunoAEMKernel2D::Interface2DData> ifaces_;
    std::vector<uint8_t> fixedDofs_;
    std::vector<uint8_t> blockActive_;
    std::vector<double> q_;
    std::vector<double> v_;
    std::vector<double> a_;
    std::vector<double> fInt_;
    std::vector<double> fIntPrev_;
    std::vector<double> fCon_;
    std::vector<double> fConPrev_;
    std::vector<double> fDampPrev_;
    std::vector<double> vHalf_;
    std::unordered_map<uint64_t, int> bondedCounts_;
    std::unordered_set<uint64_t> bondedPairs_;
    LadrunoAEMContact2DKernel::ContactEngine2D contact_;
    LadrunoAEMContact2DKernel::ContactParams2D contactParams_;

    double gx_ = 0.0;
    double gy_ = -9.81;
    double massDamp_ = 0.0;
    double stiffDamp_ = 0.0;
    double currentTime_ = 0.0;
    double internalEnergy_ = 0.0;
    double gravityWork_ = 0.0;
    double contactWork_ = 0.0;
    double dampingWork_ = 0.0;
    double removedEnergy_ = 0.0;
    double initialKE_ = 0.0;
    bool hasInitialKE_ = false;
    int relaxCracked_ = 0;
    int relaxCut_ = 0;
    bool corotational_ = true;
    bool contactReady_ = false;
    bool stepped_ = false;
    int totalSteps_ = 0;
    int peakContacts_ = 0;
    int lastContacts_ = 0;
    std::unique_ptr<ladruno_aem_io::AEMWriter> writer_;
};

#endif  // LadrunoAEMPattern_h
