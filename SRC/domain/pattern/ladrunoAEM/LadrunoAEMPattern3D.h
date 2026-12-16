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

// LadrunoAEMPattern3D — Mode-F LoadPattern-hosted explicit 3D SE(3) Applied
// Element Method (AEM) collapse engine (PATTERN_TAG_LadrunoAEM3D = 33029).
//
// Shares header-only, OpenSees-free 3D numerical kernels:
//   - LadrunoAEMKernel3D.h        (SO(3) geodesic mid-plane face + rebar springs
//                                  + 5-stage McLachlan/Reich symplectic Lie-Verlet)
//   - LadrunoAEMContact3DKernel.h (zero-alloc 3D spatial-hash + 3D SAT manifold contact)

#ifndef LadrunoAEMPattern3D_h
#define LadrunoAEMPattern3D_h

#include <LoadPattern.h>

#include "LadrunoAEMContact3DKernel.h"
#include "LadrunoAEMIO.h"
#include "LadrunoAEMKernel3D.h"

#include <cstdint>
#include <memory>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

class Channel;
class FEM_ObjectBroker;
class OPS_Stream;

class LadrunoAEMPattern3D : public LoadPattern
{
public:
    struct RebarAdd3D {
        double pt[3] = {0.0, 0.0, 0.0};
        double area = 0.0;
        double axis[3] = {1.0, 0.0, 0.0};
        LadrunoAEMKernel3D::RebarMat3D mat;
    };

    explicit LadrunoAEMPattern3D(int tag);
    LadrunoAEMPattern3D();
    virtual ~LadrunoAEMPattern3D();

    // ---- LoadPattern overrides ---------------------------------------------
    void applyLoad(double pseudoTime = 0.0) override;
    int sendSelf(int commitTag, Channel& theChannel) override;
    int recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker& theBroker) override;
    void Print(OPS_Stream& s, int flag = 0) override;
    LoadPattern* getCopy(void) override;

    // ---- Engine configuration ----------------------------------------------
    void setContactParams(const LadrunoAEMContact3DKernel::ContactParams3D& params);
    const LadrunoAEMContact3DKernel::ContactParams3D& contactParams() const { return contactParams_; }
    void setGravity(double gx, double gy, double gz) { g_[0] = gx; g_[1] = gy; g_[2] = gz; }
    void setDamping(double massDamp, double stiffDamp) { massDamp_ = massDamp; stiffDamp_ = stiffDamp; }

    // ---- Model construction ------------------------------------------------
    int addBoxBlock(int bid,
                    double cx, double cy, double cz,
                    double dx, double dy, double dz,
                    double rho,
                    double E,
                    double G,
                    double mu,
                    double reboundN,
                    const double* initVel6 = nullptr);

    int fixBlock(int bid, int ux, int uy, int uz, int rx, int ry, int rz);

    int addRectInterface(int bi,
                         int bj,
                         const double faceCenter[3],
                         const double n0[3],
                         const double t1[3],
                         double width1,
                         double width2,
                         int n1,
                         int n2,
                         const LadrunoAEMKernel3D::MatrixMat3D& mat,
                         bool cutRebarOnSep,
                         const std::vector<RebarAdd3D>& rebars);

    // ---- Contract 2 HDF5 output (SPATIAL_DIM = 3) --------------------------
    int configureOutput(const ladruno_aem_io::WriterConfig& cfg);
    void closeOutput();

    // ---- Explicit Lie-Verlet analysis, dynamic relaxation & removal --------
    double estimateCriticalDt() const;
    int analyze(int nSteps, double dt);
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
    void totalAngularMomentum(double Lout[3]) const;

    // Read-only accessors for Contract 2 3D I/O
    const std::vector<LadrunoAEMContact3DKernel::BlockProxy3D>& blocks() const { return blocks_; }
    const std::vector<LadrunoAEMKernel3D::Interface3DData>& interfaces() const { return ifaces_; }
    const std::vector<uint8_t>& fixedDofs() const { return fixedDofs_; }
    const std::vector<double>& translations() const { return u_; }
    const std::vector<LadrunoAEMKernel3D::Versor>& orientations() const { return q_; }
    const std::vector<double>& linearVelocities() const { return v_; }
    const std::vector<double>& bodyAngularVelocities() const { return omegaBody_; }

    // kind: "disp", "vel", "versor", "centroid", "mass", "angMom"
    int getBlockData(const std::string& kind, int bid, std::vector<double>& outVec) const;

private:
    void computeSpatialOmegas(std::vector<double>& omegaSpatialOut) const;

    std::vector<LadrunoAEMContact3DKernel::BlockProxy3D> blocks_;
    std::vector<LadrunoAEMKernel3D::Interface3DData> ifaces_;
    std::vector<uint8_t> fixedDofs_;    // 6 * nb
    std::vector<uint8_t> blockActive_;  // nb
    std::vector<double> u_;             // 3 * nb centroid translation
    std::vector<LadrunoAEMKernel3D::Versor> q_;  // nb unit versors
    std::vector<double> v_;             // 3 * nb centroid velocity
    std::vector<double> omegaBody_;     // 3 * nb body-frame angular velocity
    std::vector<double> initVel6_;      // 6 * nb saved initial (v, omegaBody) for reset()
    std::vector<double> fInt_;          // 6 * nb [Fx,Fy,Fz, Mx,My,Mz]
    std::vector<double> fIntPrev_;      // 6 * nb
    std::vector<double> fCon_;          // 6 * nb
    std::vector<double> fConPrev_;      // 6 * nb
    std::vector<double> fDampPrev_;     // 6 * nb
    std::vector<double> fTotPrev_;      // 6 * nb [F_net, M_net] from end of previous step

    std::unordered_map<uint64_t, int> bondedCounts_;
    std::unordered_set<uint64_t> bondedPairs_;
    LadrunoAEMContact3DKernel::ContactParams3D contactParams_;
    LadrunoAEMContact3DKernel::ContactEngine3D contact_;
    bool contactConfigured_ = false;
    bool stepped_ = false;

    double g_[3] = {0.0, 0.0, -9.81};
    double massDamp_ = 0.0;
    double stiffDamp_ = 0.0;

    double currentTime_ = 0.0;
    int totalSteps_ = 0;
    int peakContacts_ = 0;
    int lastContacts_ = 0;
    double internalEnergy_ = 0.0;
    double gravityWork_ = 0.0;
    double contactWork_ = 0.0;
    double dampingWork_ = 0.0;
    double removedEnergy_ = 0.0;
    double initialKE_ = 0.0;
    bool hasInitialKE_ = false;
    int relaxCracked_ = 0;
    int relaxCut_ = 0;

    std::unique_ptr<ladruno_aem_io::AEMWriter> writer_;
};

#endif  // LadrunoAEMPattern3D_h
