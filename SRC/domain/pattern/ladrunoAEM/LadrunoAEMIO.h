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

// LadrunoAEMIO — HDF5 Contract 1 reader (`<stem>.aem.h5`) and Contract 2 SWMR
// `.ladruno` minor v3 writer (`MODEL/AEM_*`, `RESULTS/ON_AEM_*`), mirroring
// WP-232's LadrunoMPMIO.

#ifndef LadrunoAEMIO_h
#define LadrunoAEMIO_h

#include "LadrunoAEMContact2DKernel.h"
#include "LadrunoAEMKernel2D.h"

#include <cstdint>
#include <string>
#include <vector>

class LadrunoAEMPattern;
class LadrunoAEMPattern3D;

namespace ladruno_aem_io {

bool hdf5Available(void);

// ---- Contract 1 (`<deck stem>.aem.h5`) -------------------------------------

struct RebarSpec2D {
    double pt[2] = {0.0, 0.0};
    double area = 0.0;
    double axis[2] = {1.0, 0.0};
    LadrunoAEMKernel2D::RebarMat2D mat;
};

struct BlockSpec2D {
    int32_t id = 0;
    double centroid[2] = {0.0, 0.0};
    double mass = 0.0;
    double iz = 0.0;
    double thickness = 1.0;
    double E = 25.0e9;
    double G = 10.0e9;
    double mu = 0.5;
    double reboundN = 4.0;
    uint8_t fixed[3] = {0, 0, 0};
    std::vector<double> worldVerts;  // flat [x0, y0, x1, y1, ...]
};

struct InterfaceSpec2D {
    int bi = -1;
    int bj = -1;
    double p0[2] = {0.0, 0.0};
    double p1[2] = {0.0, 0.0};
    int nSprings = 1;
    LadrunoAEMKernel2D::MatrixMat2D mat;
    bool shearLocking = false;
    bool cutRebarOnSep = true;
    std::vector<RebarSpec2D> rebars;
};

struct AEMModel2D {
    std::string path;
    std::string setId;
    std::string generator;
    std::string unitLength;
    std::string unitForce;
    std::string unitTime;
    std::string unitSystem;
    int ndm = 2;
    double planeStrainThickness = 1.0;
    std::vector<BlockSpec2D> blocks;
    std::vector<InterfaceSpec2D> interfaces;
};

// Dimension-agnostic Contract 1 block-geometry table (NDM = 2 or 3), used by
// Domain-native LadrunoRecorder (-aemModel <path>) to populate MODEL/AEM_BLOCKS.
struct BlockGeomSpec {
    int32_t id = 0;               // Domain Node tag (<i4)
    double centroid[3] = {0.0, 0.0, 0.0};
    double mass = 0.0;
    double inertia[3] = {0.0, 0.0, 0.0};  // 2D uses inertia[0] = Iz; 3D uses [J1, J2, J3]
    double thickness = 1.0;       // 2D only
    std::vector<double> localVerts;  // flat [dx0, dy0, ...] (2D) or [dx0, dy0, dz0, ...] (3D)
};

struct AEMBlocksModel {
    std::string path;
    std::string setId;
    std::string generator;
    std::string unitLength;
    std::string unitForce;
    std::string unitTime;
    std::string unitSystem;
    int ndm = 2;
    double planeStrainThickness = 1.0;
    std::vector<BlockGeomSpec> blocks;
};

// Validates every Contract 1 rule before returning 0; returns -1 with rule-coded
// `problems` (C1-...) on any violation.
int readAEMModel2D(const std::string& path,
                   AEMModel2D& out,
                   std::vector<std::string>& problems);

// Validates Contract 1 root + BLOCKS for NDM = 2 or 3 (for LadrunoRecorder -aemModel).
int readAEMBlocksModel(const std::string& path,
                       AEMBlocksModel& out,
                       std::vector<std::string>& problems);

// ---- Contract 2 (`.ladruno`, FORMAT_VERSION = 1, FORMAT_MINOR_VERSION = 3) --

struct WriterConfig {
    std::string path;
    int every = 1;           // write every N steps
    int compress = 1;        // deflate level (0 disables compression; shuffle+deflate when > 0)
    double flushSeconds = 0.0;  // <= 0 flushes after every output
};

class AEMWriter {
public:
    AEMWriter();
    ~AEMWriter();

    int open(const WriterConfig& cfg, int ndm, std::string& err);
    bool isConfigured(void) const;
    bool isOpen(void) const;
    int openStage(const LadrunoAEMPattern& pat, int step, double time, std::string& err);
    int openStage3D(const LadrunoAEMPattern3D& pat, int step, double time, std::string& err);
    bool stageOpen(void) const;
    void closeStage(void);
    int writeOutput(int step, double time, const LadrunoAEMPattern& pat, std::string& err);
    int writeOutput3D(int step, double time, const LadrunoAEMPattern3D& pat, std::string& err);
    int numOutputs(void) const;
    void flush(void);
    void flushIfDue(void);
    void close(void);
    const WriterConfig& config(void) const;

    struct Impl;

private:
    Impl* impl_;
};

}  // namespace ladruno_aem_io

#endif  // LadrunoAEMIO_h
