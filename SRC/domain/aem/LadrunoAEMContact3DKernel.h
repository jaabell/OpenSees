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

// LadrunoAEMContact3DKernel.h — header-only, OpenSees-free 3D open-universe
// rigid-block collision & recontact engine for Mode-F SE(3) AEM.
//
// Features:
//   - Zero per-step heap allocations (flat pre-allocated scratch buffers +
//     open-addressed spatial hash)
//   - Broad phase: 3D uniform spatial hash over rotated world AABBs
//   - Ground contact: configurable axis (X/Y/Z, default Z-up = 2 or Y-up = 1),
//     Walton-Braun hysteretic normal (r = 1/sqrt(n)) + 2D isotropic Coulomb
//     stick-slip friction
//   - Block-block narrow phase: exact 3D SAT (face normals of A & B + unique
//     edge-edge cross axes) + Sutherland-Hodgman 2D face-polygon clipping
//     (up to 4-point max-area contact manifold with fixed per-slot stiffness
//     kn/4, ks/4 for C0 continuity and world-space frame-invariant friction)
//     + closest-point edge-edge fallback
//   - Non-explosive bonded -> separated crush-offset handoff scoped per face pair
//
// No OpenSees types — raw double[] + STL + <cmath> + LadrunoAEMKernel3D.h only.

#ifndef LadrunoAEMContact3DKernel_h
#define LadrunoAEMContact3DKernel_h

#include "LadrunoAEMKernel3D.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace LadrunoAEMContact3DKernel {

using LadrunoAEMKernel3D::Versor;
using LadrunoAEMKernel3D::cross3;
using LadrunoAEMKernel3D::dot3;
using LadrunoAEMKernel3D::mat3Vec;
using LadrunoAEMKernel3D::matrixFromVersor;
using LadrunoAEMKernel3D::norm3;

struct BlockProxy3D {
    int bid = 0;
    double centroid0[3] = {0.0, 0.0, 0.0};
    // Flat local vertices [x0,y0,z0, ...] relative to centroid0 (max 255 vertices)
    std::vector<double> localVerts;
    // Convex faces: CCW vertex indices viewed from outside
    std::vector<int> faceOffsets;
    std::vector<int> faceVerts;
    // Outward unit normal per face in body-local coordinates (flat 3*nFaces)
    std::vector<double> faceNormalsLocal;
    // Unique edge directions in body-local coordinates (flat 3*nUniqueDirs) for SAT cross axes
    std::vector<double> edgeDirsLocal;
    // All geometric edges as local vertex index pairs (flat 2*nEdges) for edge-edge closest point
    std::vector<int> edgeVerts;

    double volume = 1.0;
    double charLen = 1.0;  // cbrt(volume), sets dimensional contact stiffness kn = E * nf * charLen
    double mass = 1.0;
    double J0[3] = {1.0, 1.0, 1.0};  // Principal body inertia [Jx, Jy, Jz]
    double E_contact = 25.0e9;
    double G_contact = 10.0e9;
    double mu_contact = 0.5;
    double rebound_n = 4.0;
};

struct ContactSlotState3D {
    double delta_max = 0.0;
    double ft_world[3] = {0.0, 0.0, 0.0};
    bool active_last = false;
};

struct ContactParams3D {
    double nf = 1.0e-2;
    double sf = 2.0e-3;
    bool hasGround = false;
    int groundAxis = 2;  // 0=X, 1=Y, 2=Z (plane x[groundAxis] = groundCoord, normal +e_axis)
    double groundCoord = 0.0;
    double groundE = 30.0e9;
    double groundMu = 0.6;
    double groundReboundN = 4.0;
    double viscRatio = 0.0;
};

inline uint64_t packPairKey3D(int a, int b)
{
    uint32_t lo = static_cast<uint32_t>(a < b ? a : b);
    uint32_t hi = static_cast<uint32_t>(a < b ? b : a);
    return (static_cast<uint64_t>(lo) << 32) | static_cast<uint64_t>(hi);
}

// Pack (src[18b], dst+1[18b], refFace[8b], feature[20b]) into uint64_t.
// Supports up to 262,143 blocks, 255 faces, and 1,048,576 stable topological feature IDs.
inline uint64_t packSlotKey3D(int src, int feat, int dst, int refFace)
{
    uint64_t s = static_cast<uint64_t>(src & 0x3FFFF);
    uint64_t d = static_cast<uint64_t>((dst + 1) & 0x3FFFF);
    uint64_t f = static_cast<uint64_t>(refFace & 0xFF);
    uint64_t k = static_cast<uint64_t>(feat & 0xFFFFF);
    return (s << 46) | (d << 28) | (f << 20) | k;
}

// Build an axis-aligned rectangular hexahedral BlockProxy3D centered at (cx,cy,cz)
// with side lengths (dx, dy, dz). Standard 8-vertex Gmsh hex ordering:
//   bottom (z=-dz/2): 0=(-,-,-), 1=(+,-,-), 2=(+,+,-), 3=(-,+,-)
//   top    (z=+dz/2): 4=(-,-,+), 5=(+,-,+), 6=(+,+,+), 7=(-,+,+)
inline BlockProxy3D makeBoxBlockProxy3D(
    int bid,
    double cx, double cy, double cz,
    double dx, double dy, double dz,
    double rho,
    double E = 25.0e9,
    double G = 10.0e9,
    double mu = 0.5,
    double reboundN = 4.0)
{
    BlockProxy3D b;
    b.bid = bid;
    b.centroid0[0] = cx;
    b.centroid0[1] = cy;
    b.centroid0[2] = cz;
    const double hx = 0.5 * dx, hy = 0.5 * dy, hz = 0.5 * dz;
    b.localVerts = {
        -hx, -hy, -hz,
         hx, -hy, -hz,
         hx,  hy, -hz,
        -hx,  hy, -hz,
        -hx, -hy,  hz,
         hx, -hy,  hz,
         hx,  hy,  hz,
        -hx,  hy,  hz
    };
    // 6 CCW outward faces
    b.faceOffsets = {0, 4, 8, 12, 16, 20, 24};
    b.faceVerts = {
        0, 3, 2, 1,  // -Z
        4, 5, 6, 7,  // +Z
        0, 1, 5, 4,  // -Y
        2, 3, 7, 6,  // +Y
        0, 4, 7, 3,  // -X
        1, 2, 6, 5   // +X
    };
    b.faceNormalsLocal = {
         0.0,  0.0, -1.0,
         0.0,  0.0,  1.0,
         0.0, -1.0,  0.0,
         0.0,  1.0,  0.0,
        -1.0,  0.0,  0.0,
         1.0,  0.0,  0.0
    };
    b.edgeDirsLocal = {
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        0.0, 0.0, 1.0
    };
    b.edgeVerts = {
        0, 1, 1, 2, 2, 3, 3, 0,
        4, 5, 5, 6, 6, 7, 7, 4,
        0, 4, 1, 5, 2, 6, 3, 7
    };
    b.volume = dx * dy * dz;
    b.charLen = std::cbrt(b.volume);
    b.mass = rho * b.volume;
    b.J0[0] = b.mass * (dy * dy + dz * dz) / 12.0;
    b.J0[1] = b.mass * (dx * dx + dz * dz) / 12.0;
    b.J0[2] = b.mass * (dx * dx + dy * dy) / 12.0;
    b.E_contact = E;
    b.G_contact = G;
    b.mu_contact = mu;
    b.rebound_n = reboundN;
    return b;
}

// Deterministic orthonormal tangent basis (t1, t2) orthogonal to unit normal n.
inline void buildTangentBasis3D(const double n[3], double t1[3], double t2[3])
{
    if (std::fabs(n[2]) < 0.9) {
        const double inv = 1.0 / std::hypot(n[0], n[1]);
        t1[0] = -n[1] * inv;
        t1[1] =  n[0] * inv;
        t1[2] =  0.0;
    } else {
        const double inv = 1.0 / std::hypot(n[1], n[2]);
        t1[0] =  0.0;
        t1[1] = -n[2] * inv;
        t1[2] =  n[1] * inv;
    }
    cross3(n, t1, t2);
}

// Closest points (cA, cB) on two 3D line segments [p1,q1] and [p2,q2] (Ericson §5.1.9).
inline void closestPointsSegments3D(
    const double p1[3], const double q1[3],
    const double p2[3], const double q2[3],
    double cA[3], double cB[3])
{
    const double d1[3] = {q1[0] - p1[0], q1[1] - p1[1], q1[2] - p1[2]};
    const double d2[3] = {q2[0] - p2[0], q2[1] - p2[1], q2[2] - p2[2]};
    const double r[3]  = {p1[0] - p2[0], p1[1] - p2[1], p1[2] - p2[2]};
    const double a = dot3(d1, d1);
    const double e = dot3(d2, d2);
    const double f = dot3(d2, r);
    double s = 0.0, t = 0.0;
    if (a <= 1.0e-24 && e <= 1.0e-24) {
        s = t = 0.0;
    } else if (a <= 1.0e-24) {
        s = 0.0;
        t = std::clamp(f / e, 0.0, 1.0);
    } else {
        const double c = dot3(d1, r);
        if (e <= 1.0e-24) {
            t = 0.0;
            s = std::clamp(-c / a, 0.0, 1.0);
        } else {
            const double b = dot3(d1, d2);
            const double denom = a * e - b * b;
            s = (denom > 1.0e-24) ? std::clamp((b * f - c * e) / denom, 0.0, 1.0) : 0.0;
            t = (b * s + f) / e;
            if (t < 0.0) {
                t = 0.0;
                s = std::clamp(-c / a, 0.0, 1.0);
            } else if (t > 1.0) {
                t = 1.0;
                s = std::clamp((b - c) / a, 0.0, 1.0);
            }
        }
    }
    for (int k = 0; k < 3; ++k) {
        cA[k] = p1[k] + s * d1[k];
        cB[k] = p2[k] + t * d2[k];
    }
}

class ContactEngine3D {
public:
    ContactParams3D params;
    double cellSize = 1.0;
    std::unordered_map<uint64_t, ContactSlotState3D> slots;
    std::unordered_set<uint64_t> justSeparatedPairs;
    struct CrushOffsetState3D {
        double offset = 0.0;
        // Unit contact normal (min(ia,ib) -> max(ia,ib)) in min(ia,ib) body frame.
        // Invariant to SAT ref/inc flips, face<->edge switches, and rigid-body
        // rotation (R5-1), while preventing unrelated faces (>60 deg) from inheriting
        // a stale crush offset (R4-5).
        double nLocalA[3] = {1.0, 0.0, 0.0};
    };
    std::unordered_map<uint64_t, CrushOffsetState3D> pairCrushOffset;

    bool configure(const std::vector<BlockProxy3D>& blocks, const ContactParams3D& p)
    {
        params = p;
        slots.clear();
        justSeparatedPairs.clear();
        pairCrushOffset.clear();
        if (blocks.size() > 0x3FFFEULL) return false;
        if (p.groundAxis < 0 || p.groundAxis > 2) return false;

        const size_t nb = blocks.size();
        vertOffsets_.assign(nb + 1, 0);
        faceOffsets_.assign(nb + 1, 0);
        for (size_t i = 0; i < nb; ++i) {
            const size_t nv = blocks[i].localVerts.size() / 3;
            const size_t nf = blocks[i].faceNormalsLocal.size() / 3;
            if (nv < 4 || nv > 255U || nf < 4 || nf > 255U) return false;
            vertOffsets_[i + 1] = vertOffsets_[i] + static_cast<int>(nv);
            faceOffsets_[i + 1] = faceOffsets_[i] + static_cast<int>(nf);
        }
        worldVerts_.assign(static_cast<size_t>(3 * vertOffsets_[nb]), 0.0);
        worldFaceNormals_.assign(static_cast<size_t>(3 * faceOffsets_[nb]), 0.0);
        rotMats_.assign(9 * nb, 0.0);
        aabbs_.assign(6 * nb, 0.0);

        // Size open-addressed spatial hash table to power-of-2 >= 8 * nb
        size_t cap = 64;
        while (cap < 8 * std::max<size_t>(nb, 8)) cap <<= 1;
        hashMask_ = cap - 1;
        cellHead_.assign(cap, -1);
        cellKey_.assign(cap, 0ULL);
        touchedBuckets_.reserve(cap);
        entryBlock_.reserve(8 * std::max<size_t>(nb, 8));
        entryNext_.reserve(8 * std::max<size_t>(nb, 8));
        candPairs_.reserve(4 * std::max<size_t>(nb, 8));
        touchedSlots_.reserve(4 * std::max<size_t>(nb, 8));
        activeOverlapPairs_.reserve(2 * std::max<size_t>(nb, 8));

        if (nb == 0) {
            cellSize = 1.0;
            return true;
        }
        std::vector<double> diags(nb);
        for (size_t i = 0; i < nb; ++i) {
            diags[i] = std::sqrt(3.0) * blocks[i].charLen;
        }
        std::sort(diags.begin(), diags.end());
        cellSize = std::max(1.25 * diags[nb / 2], 1.0e-6);
        return true;
    }

    void reset()
    {
        slots.clear();
        justSeparatedPairs.clear();
        pairCrushOffset.clear();
    }

    void markPairJustSeparated(uint64_t pkey) { justSeparatedPairs.insert(pkey); }

    // Evaluate open-universe 3D rigid-block & ground contact forces/torques.
    //   u[3*nb]     : block centroid displacements
    //   q[nb]       : block unit versors
    //   v[3*nb]     : block centroid linear velocities
    //   omega[3*nb] : block SPATIAL angular velocities
    //   fConOut[6*nb]: output [Fx,Fy,Fz, Mx,My,Mz] per block (zeroed on entry)
    int computeForces(
        const std::vector<BlockProxy3D>& blocks,
        const double* u,
        const Versor* q,
        const double* v,
        const double* omega,
        double dt,
        const std::unordered_set<uint64_t>& bondedPairs,
        double* fConOut,
        bool commit = true,
        const uint8_t* blockActive = nullptr)
    {
        const int nb = static_cast<int>(blocks.size());
        for (int i = 0; i < 6 * nb; ++i) fConOut[i] = 0.0;
        if (nb == 0) return 0;

        auto isActive = [&](int idx) -> bool {
            return (blockActive == nullptr) || (blockActive[idx] != 0);
        };

        // 1. Precompute rotated world vertices, face normals, and AABBs (zero allocs)
        for (int i = 0; i < nb; ++i) {
            const BlockProxy3D& b = blocks[static_cast<size_t>(i)];
            double* Ri = &rotMats_[static_cast<size_t>(9 * i)];
            matrixFromVersor(q[i], Ri);

            const double cx = b.centroid0[0] + u[3 * i + 0];
            const double cy = b.centroid0[1] + u[3 * i + 1];
            const double cz = b.centroid0[2] + u[3 * i + 2];

            const int vStart = vertOffsets_[static_cast<size_t>(i)];
            const int nv = vertOffsets_[static_cast<size_t>(i + 1)] - vStart;
            double* vw = &worldVerts_[static_cast<size_t>(3 * vStart)];

            double xmin = 1.0e300, ymin = 1.0e300, zmin = 1.0e300;
            double xmax = -1.0e300, ymax = -1.0e300, zmax = -1.0e300;
            for (int k = 0; k < nv; ++k) {
                double rv[3];
                mat3Vec(Ri, &b.localVerts[static_cast<size_t>(3 * k)], rv);
                const double wx = cx + rv[0];
                const double wy = cy + rv[1];
                const double wz = cz + rv[2];
                vw[3 * k + 0] = wx;
                vw[3 * k + 1] = wy;
                vw[3 * k + 2] = wz;
                if (wx < xmin) xmin = wx;
                if (wx > xmax) xmax = wx;
                if (wy < ymin) ymin = wy;
                if (wy > ymax) ymax = wy;
                if (wz < zmin) zmin = wz;
                if (wz > zmax) zmax = wz;
            }
            aabbs_[static_cast<size_t>(6 * i + 0)] = xmin;
            aabbs_[static_cast<size_t>(6 * i + 1)] = ymin;
            aabbs_[static_cast<size_t>(6 * i + 2)] = zmin;
            aabbs_[static_cast<size_t>(6 * i + 3)] = xmax;
            aabbs_[static_cast<size_t>(6 * i + 4)] = ymax;
            aabbs_[static_cast<size_t>(6 * i + 5)] = zmax;

            const int fStart = faceOffsets_[static_cast<size_t>(i)];
            const int nf = faceOffsets_[static_cast<size_t>(i + 1)] - fStart;
            double* fnw = &worldFaceNormals_[static_cast<size_t>(3 * fStart)];
            for (int f = 0; f < nf; ++f) {
                mat3Vec(Ri, &b.faceNormalsLocal[static_cast<size_t>(3 * f)], &fnw[3 * f]);
            }
        }

        int nActive = 0;
        touchedSlots_.clear();
        activeOverlapPairs_.clear();

        auto evalNormalHyst = [&](double delta, double deltaDot, double kn, double nReb,
                                  double cCritSlot, ContactSlotState3D& slot, bool doCommit) -> double {
            ContactSlotState3D local = slot;
            if (delta <= 0.0) {
                local.delta_max = 0.0;
                local.ft_world[0] = 0.0;
                local.ft_world[1] = 0.0;
                local.ft_world[2] = 0.0;
                local.active_last = false;
                if (doCommit) slot = local;
                return 0.0;
            }
            double fnEl = 0.0;
            if (delta >= local.delta_max) {
                local.delta_max = delta;
                fnEl = kn * delta;
            } else {
                fnEl = kn * (nReb * delta - (nReb - 1.0) * local.delta_max);
                if (fnEl < 0.0) fnEl = 0.0;
            }
            double fn = fnEl;
            if (params.viscRatio > 0.0 && fnEl > 0.0) {
                fn = fnEl + params.viscRatio * cCritSlot * deltaDot;
                if (fn < 0.0) fn = 0.0;
            }
            local.active_last = true;
            if (doCommit) slot = local;
            return fn;
        };

        // 2. Vertex-to-Ground contact (Walton-Braun normal + world-space Coulomb friction)
        if (params.hasGround) {
            const int gAx = params.groundAxis;
            const double gCoord = params.groundCoord;
            double ng[3] = {0.0, 0.0, 0.0};
            ng[gAx] = 1.0;

            for (int i = 0; i < nb; ++i) {
                if (!isActive(i)) continue;
                if (aabbs_[static_cast<size_t>(6 * i + gAx)] >= gCoord) continue;

                const BlockProxy3D& b = blocks[static_cast<size_t>(i)];
                const int vStart = vertOffsets_[static_cast<size_t>(i)];
                const int nv = vertOffsets_[static_cast<size_t>(i + 1)] - vStart;
                const double* vw = &worldVerts_[static_cast<size_t>(3 * vStart)];

                const double ci[3] = {
                    b.centroid0[0] + u[3 * i + 0],
                    b.centroid0[1] + u[3 * i + 1],
                    b.centroid0[2] + u[3 * i + 2]};
                const double* vi = &v[3 * i];
                const double* wi = &omega[3 * i];

                const double Emin = std::min(b.E_contact, params.groundE);
                const double Gmin = std::min(b.G_contact, params.groundE / 2.4);
                const double kn = Emin * params.nf * b.charLen;
                const double ks = Gmin * params.sf * b.charLen;
                const double mu = std::min(b.mu_contact, params.groundMu);
                const double nReb = std::max(b.rebound_n, params.groundReboundN);

                for (int k = 0; k < nv; ++k) {
                    const double* p = &vw[3 * k];
                    const double delta = gCoord - p[gAx];
                    const uint64_t key = packSlotKey3D(i, k, -1, 0);
                    if (delta <= 0.0) {
                        if (commit) {
                            auto it = slots.find(key);
                            if (it != slots.end()) {
                                it->second.delta_max = 0.0;
                                it->second.ft_world[0] = 0.0;
                                it->second.ft_world[1] = 0.0;
                                it->second.ft_world[2] = 0.0;
                                it->second.active_last = false;
                            }
                        }
                        continue;
                    }
                    touchedSlots_.push_back(key);
                    ContactSlotState3D scratch;
                    ContactSlotState3D* slotPtr = nullptr;
                    if (commit) {
                        slotPtr = &slots[key];
                    } else {
                        auto it = slots.find(key);
                        if (it != slots.end()) scratch = it->second;
                        slotPtr = &scratch;
                    }

                    const double ri[3] = {p[0] - ci[0], p[1] - ci[1], p[2] - ci[2]};
                    double wxr[3];
                    cross3(wi, ri, wxr);
                    const double vp[3] = {vi[0] + wxr[0], vi[1] + wxr[1], vi[2] + wxr[2]};
                    const double deltaDot = -vp[gAx];

                    const double cCritGround = 2.0 * std::sqrt(kn * b.mass);
                    const double fn = evalNormalHyst(delta, deltaDot, kn, nReb, cCritGround, *slotPtr, commit);
                    if (fn <= 0.0) continue;
                    ++nActive;

                    // World-space tangent projection (basis-independent)
                    const double ftnPrev = dot3(slotPtr->ft_world, ng);
                    const double vn = vp[gAx];
                    double ft[3] = {
                        (slotPtr->ft_world[0] - ftnPrev * ng[0]) - ks * ((vp[0] - vn * ng[0]) * dt),
                        (slotPtr->ft_world[1] - ftnPrev * ng[1]) - ks * ((vp[1] - vn * ng[1]) * dt),
                        (slotPtr->ft_world[2] - ftnPrev * ng[2]) - ks * ((vp[2] - vn * ng[2]) * dt)};
                    const double ftMag = norm3(ft);
                    const double ftCap = mu * fn;
                    if (ftMag > ftCap && ftMag > 1.0e-30) {
                        const double sc = ftCap / ftMag;
                        ft[0] *= sc;
                        ft[1] *= sc;
                        ft[2] *= sc;
                    }
                    if (commit) {
                        slotPtr->ft_world[0] = ft[0];
                        slotPtr->ft_world[1] = ft[1];
                        slotPtr->ft_world[2] = ft[2];
                    }

                    const double fw[3] = {
                        fn * ng[0] + ft[0],
                        fn * ng[1] + ft[1],
                        fn * ng[2] + ft[2]};
                    double rxf[3];
                    cross3(ri, fw, rxf);
                    fConOut[6 * i + 0] += fw[0];
                    fConOut[6 * i + 1] += fw[1];
                    fConOut[6 * i + 2] += fw[2];
                    fConOut[6 * i + 3] += rxf[0];
                    fConOut[6 * i + 4] += rxf[1];
                    fConOut[6 * i + 5] += rxf[2];
                }
            }
        }

        // 3. Broad phase: zero-allocation open-addressed 3D spatial hash
        touchedBuckets_.clear();
        entryBlock_.clear();
        entryNext_.clear();
        candPairs_.clear();

        const double invH = 1.0 / cellSize;
        for (int i = 0; i < nb; ++i) {
            if (!isActive(i)) continue;
            const int ix0 = static_cast<int>(std::floor(aabbs_[static_cast<size_t>(6 * i + 0)] * invH));
            const int iy0 = static_cast<int>(std::floor(aabbs_[static_cast<size_t>(6 * i + 1)] * invH));
            const int iz0 = static_cast<int>(std::floor(aabbs_[static_cast<size_t>(6 * i + 2)] * invH));
            const int ix1 = static_cast<int>(std::floor(aabbs_[static_cast<size_t>(6 * i + 3)] * invH));
            const int iy1 = static_cast<int>(std::floor(aabbs_[static_cast<size_t>(6 * i + 4)] * invH));
            const int iz1 = static_cast<int>(std::floor(aabbs_[static_cast<size_t>(6 * i + 5)] * invH));

            for (int ix = ix0; ix <= ix1; ++ix) {
                for (int iy = iy0; iy <= iy1; ++iy) {
                    for (int iz = iz0; iz <= iz1; ++iz) {
                        const uint64_t hKey = hashCell3D(ix, iy, iz);
                        size_t slot = static_cast<size_t>(hKey) & hashMask_;
                        for (size_t probe = 0; probe <= hashMask_; ++probe) {
                            if (cellHead_[slot] == -1) {
                                cellKey_[slot] = hKey;
                                touchedBuckets_.push_back(slot);
                                break;
                            }
                            if (cellKey_[slot] == hKey) break;
                            slot = (slot + 1) & hashMask_;
                        }
                        const int eIdx = static_cast<int>(entryBlock_.size());
                        entryBlock_.push_back(i);
                        entryNext_.push_back(cellHead_[slot]);
                        cellHead_[slot] = eIdx;
                    }
                }
            }
        }

        for (size_t bSlot : touchedBuckets_) {
            int e1 = cellHead_[bSlot];
            while (e1 != -1) {
                const int ia = entryBlock_[static_cast<size_t>(e1)];
                int e2 = entryNext_[static_cast<size_t>(e1)];
                while (e2 != -1) {
                    const int ib = entryBlock_[static_cast<size_t>(e2)];
                    if (ia != ib) {
                        const uint64_t pkey = packPairKey3D(ia, ib);
                        if (!bondedPairs.count(pkey)) {
                            const double* aA = &aabbs_[static_cast<size_t>(6 * ia)];
                            const double* aB = &aabbs_[static_cast<size_t>(6 * ib)];
                            if (!(aA[3] <= aB[0] || aB[3] <= aA[0] ||
                                  aA[4] <= aB[1] || aB[4] <= aA[1] ||
                                  aA[5] <= aB[2] || aB[5] <= aA[2])) {
                                candPairs_.push_back(pkey);
                            }
                        }
                    }
                    e2 = entryNext_[static_cast<size_t>(e2)];
                }
                e1 = entryNext_[static_cast<size_t>(e1)];
            }
            cellHead_[bSlot] = -1;
        }

        std::sort(candPairs_.begin(), candPairs_.end());
        candPairs_.erase(std::unique(candPairs_.begin(), candPairs_.end()), candPairs_.end());

        // 4. Narrow phase: 3D SAT + Sutherland-Hodgman face clipping + edge-edge fallback
        auto queryFaceAxes = [&](int idRef, int idInc, int& bestFaceOut, double& bestSepOut) -> bool {
            const BlockProxy3D& bRef = blocks[static_cast<size_t>(idRef)];
            const int vStartRef = vertOffsets_[static_cast<size_t>(idRef)];
            const double* vwRef = &worldVerts_[static_cast<size_t>(3 * vStartRef)];
            const int fStartRef = faceOffsets_[static_cast<size_t>(idRef)];
            const int nfRef = faceOffsets_[static_cast<size_t>(idRef + 1)] - fStartRef;
            const double* fnRef = &worldFaceNormals_[static_cast<size_t>(3 * fStartRef)];

            const int vStartInc = vertOffsets_[static_cast<size_t>(idInc)];
            const int nvInc = vertOffsets_[static_cast<size_t>(idInc + 1)] - vStartInc;
            const double* vwInc = &worldVerts_[static_cast<size_t>(3 * vStartInc)];

            bestFaceOut = -1;
            bestSepOut = -1.0e300;
            for (int f = 0; f < nfRef; ++f) {
                const double* n = &fnRef[3 * f];
                const int v0Idx = bRef.faceVerts[static_cast<size_t>(bRef.faceOffsets[static_cast<size_t>(f)])];
                const double* p0 = &vwRef[3 * v0Idx];
                double minProj = 1.0e300;
                for (int k = 0; k < nvInc; ++k) {
                    const double* pk = &vwInc[3 * k];
                    const double proj = (pk[0] - p0[0]) * n[0] +
                                        (pk[1] - p0[1]) * n[1] +
                                        (pk[2] - p0[2]) * n[2];
                    if (proj < minProj) minProj = proj;
                }
                if (minProj >= 0.0) return false;
                if (minProj > bestSepOut) {
                    bestSepOut = minProj;
                    bestFaceOut = f;
                }
            }
            return (bestFaceOut >= 0);
        };

        auto clipPoly3DAgainstPlane = [](double polyIn[][3], const int featIn[], const int edgeSrcIn[], int nIn,
                                         const double pNormal[3], double pOffset, int refSideEdge,
                                         double polyOut[][3], int featOut[], int edgeSrcOut[], int maxOut) -> int {
            if (nIn == 0) return 0;
            int nOut = 0;
            const double* prev = polyIn[nIn - 1];
            int prevEdgeSrc = edgeSrcIn[nIn - 1];
            double dPrev = dot3(prev, pNormal) - pOffset;
            for (int i = 0; i < nIn; ++i) {
                const double* cur = polyIn[i];
                const double dCur = dot3(cur, pNormal) - pOffset;
                const bool prevIn = (dPrev >= -1.0e-12);
                const bool curIn  = (dCur  >= -1.0e-12);
                if (curIn != prevIn && nOut < maxOut) {
                    const double denom = dPrev - dCur;
                    const double alpha = (std::fabs(denom) > 1.0e-24) ? (dPrev / denom) : 0.0;
                    polyOut[nOut][0] = prev[0] + alpha * (cur[0] - prev[0]);
                    polyOut[nOut][1] = prev[1] + alpha * (cur[1] - prev[1]);
                    polyOut[nOut][2] = prev[2] + alpha * (cur[2] - prev[2]);
                    // Stable topological feature ID: intersection of incident edge
                    // originating at prevEdgeSrc with reference side plane refSideEdge.
                    featOut[nOut] = 0x10000 | ((prevEdgeSrc & 0xFF) << 8) | (refSideEdge & 0xFF);
                    edgeSrcOut[nOut] = prevEdgeSrc;
                    ++nOut;
                }
                if (curIn && nOut < maxOut) {
                    polyOut[nOut][0] = cur[0];
                    polyOut[nOut][1] = cur[1];
                    polyOut[nOut][2] = cur[2];
                    featOut[nOut] = featIn[i];
                    edgeSrcOut[nOut] = edgeSrcIn[i];
                    ++nOut;
                }
                prev = cur;
                prevEdgeSrc = edgeSrcIn[i];
                dPrev = dCur;
            }
            return nOut;
        };

        for (uint64_t pkey : candPairs_) {
            const int ia = static_cast<int>(pkey >> 32);
            const int ib = static_cast<int>(pkey & 0xFFFFFFFFULL);

            int faceA = -1, faceB = -1;
            double sepA = -1.0e300, sepB = -1.0e300;
            if (!queryFaceAxes(ia, ib, faceA, sepA)) continue;
            if (!queryFaceAxes(ib, ia, faceB, sepB)) continue;

            // Edge-edge cross axes
            const BlockProxy3D& bA = blocks[static_cast<size_t>(ia)];
            const BlockProxy3D& bB = blocks[static_cast<size_t>(ib)];
            const double* Ra = &rotMats_[static_cast<size_t>(9 * ia)];
            const double* Rb = &rotMats_[static_cast<size_t>(9 * ib)];
            const int vStartA = vertOffsets_[static_cast<size_t>(ia)];
            const int nvA = vertOffsets_[static_cast<size_t>(ia + 1)] - vStartA;
            const double* vwA = &worldVerts_[static_cast<size_t>(3 * vStartA)];
            const int vStartB = vertOffsets_[static_cast<size_t>(ib)];
            const int nvB = vertOffsets_[static_cast<size_t>(ib + 1)] - vStartB;
            const double* vwB = &worldVerts_[static_cast<size_t>(3 * vStartB)];

            const double cA[3] = {
                bA.centroid0[0] + u[3 * ia + 0],
                bA.centroid0[1] + u[3 * ia + 1],
                bA.centroid0[2] + u[3 * ia + 2]};
            const double cB[3] = {
                bB.centroid0[0] + u[3 * ib + 0],
                bB.centroid0[1] + u[3 * ib + 1],
                bB.centroid0[2] + u[3 * ib + 2]};
            const double cAB[3] = {cB[0] - cA[0], cB[1] - cA[1], cB[2] - cA[2]};

            const int nDirA = static_cast<int>(bA.edgeDirsLocal.size() / 3);
            const int nDirB = static_cast<int>(bB.edgeDirsLocal.size() / 3);
            double sepEdge = -1.0e300;
            double bestEdgeAxis[3] = {0.0, 0.0, 1.0};
            bool separatedOnEdge = false;

            for (int da = 0; da < nDirA && !separatedOnEdge; ++da) {
                double eA[3];
                mat3Vec(Ra, &bA.edgeDirsLocal[static_cast<size_t>(3 * da)], eA);
                for (int db = 0; db < nDirB; ++db) {
                    double eB[3];
                    mat3Vec(Rb, &bB.edgeDirsLocal[static_cast<size_t>(3 * db)], eB);
                    double ax[3];
                    cross3(eA, eB, ax);
                    const double axLen = norm3(ax);
                    if (axLen < 1.0e-6) continue;
                    const double invLen = 1.0 / axLen;
                    ax[0] *= invLen; ax[1] *= invLen; ax[2] *= invLen;
                    // Orient axis from A toward B
                    if (dot3(ax, cAB) < 0.0) {
                        ax[0] = -ax[0]; ax[1] = -ax[1]; ax[2] = -ax[2];
                    }
                    double minA = 1.0e300, maxA = -1.0e300;
                    for (int k = 0; k < nvA; ++k) {
                        const double pr = dot3(&vwA[3 * k], ax);
                        if (pr < minA) minA = pr;
                        if (pr > maxA) maxA = pr;
                    }
                    double minB = 1.0e300, maxB = -1.0e300;
                    for (int k = 0; k < nvB; ++k) {
                        const double pr = dot3(&vwB[3 * k], ax);
                        if (pr < minB) minB = pr;
                        if (pr > maxB) maxB = pr;
                    }
                    const double ov = std::min(maxA, maxB) - std::max(minA, minB);
                    if (ov <= 0.0) {
                        separatedOnEdge = true;
                        break;
                    }
                    const double sepVal = -ov;
                    if (sepVal > sepEdge) {
                        sepEdge = sepVal;
                        bestEdgeAxis[0] = ax[0];
                        bestEdgeAxis[1] = ax[1];
                        bestEdgeAxis[2] = ax[2];
                    }
                }
            }
            if (separatedOnEdge) continue;

            // Choose face vs edge-edge (1% bias toward face contact for flat-face stability)
            const double bestFaceSep = std::max(sepA, sepB);
            const bool useEdgeEdge = (sepEdge > bestFaceSep * 0.99 + 1.0e-9);

            int ref = ia, inc = ib, refFaceId = faceA, incFaceId = 250;
            double n[3] = {0.0, 0.0, 1.0};
            double manPts[16][3];
            double manPen[16];
            int manIds[16];
            double manW[16];
            int nMan = 0;

            if (!useEdgeEdge) {
                const bool bIsRef = (sepB > sepA + 1.0e-12);
                ref = bIsRef ? ib : ia;
                inc = bIsRef ? ia : ib;
                refFaceId = bIsRef ? faceB : faceA;

                const BlockProxy3D& bRef = blocks[static_cast<size_t>(ref)];
                const BlockProxy3D& bInc = blocks[static_cast<size_t>(inc)];
                const double* vwRef = &worldVerts_[static_cast<size_t>(3 * vertOffsets_[static_cast<size_t>(ref)])];
                const double* vwInc = &worldVerts_[static_cast<size_t>(3 * vertOffsets_[static_cast<size_t>(inc)])];
                const double* fnRef = &worldFaceNormals_[static_cast<size_t>(3 * faceOffsets_[static_cast<size_t>(ref)])];
                const double* fnInc = &worldFaceNormals_[static_cast<size_t>(3 * faceOffsets_[static_cast<size_t>(inc)])];
                const int nfInc = faceOffsets_[static_cast<size_t>(inc + 1)] - faceOffsets_[static_cast<size_t>(inc)];

                n[0] = fnRef[3 * refFaceId + 0];
                n[1] = fnRef[3 * refFaceId + 1];
                n[2] = fnRef[3 * refFaceId + 2];

                // Most anti-parallel incident face on inc
                int incFace = 0;
                double minDot = 1.0e300;
                for (int f = 0; f < nfInc; ++f) {
                    const double dp = dot3(&fnInc[3 * f], n);
                    if (dp < minDot) {
                        minDot = dp;
                        incFace = f;
                    }
                }
                incFaceId = incFace;

                // Copy incident face vertices + stable topological feature IDs into stack buffer
                const int iOff0 = bInc.faceOffsets[static_cast<size_t>(incFace)];
                const int iOff1 = bInc.faceOffsets[static_cast<size_t>(incFace + 1)];
                double bufA[16][3], bufB[16][3];
                int featA[16], featB[16];
                int edgeSrcA[16], edgeSrcB[16];
                int nPoly = std::min(iOff1 - iOff0, 16);
                for (int k = 0; k < nPoly; ++k) {
                    const int vid = bInc.faceVerts[static_cast<size_t>(iOff0 + k)];
                    bufA[k][0] = vwInc[3 * vid + 0];
                    bufA[k][1] = vwInc[3 * vid + 1];
                    bufA[k][2] = vwInc[3 * vid + 2];
                    featA[k] = vid;
                    edgeSrcA[k] = vid;
                }

                // Clip against each side plane of reference face
                const int rOff0 = bRef.faceOffsets[static_cast<size_t>(refFaceId)];
                const int rOff1 = bRef.faceOffsets[static_cast<size_t>(refFaceId + 1)];
                const int nRefV = rOff1 - rOff0;
                bool useA = true;
                for (int e = 0; e < nRefV && nPoly > 0; ++e) {
                    const int v0 = bRef.faceVerts[static_cast<size_t>(rOff0 + e)];
                    const int v1 = bRef.faceVerts[static_cast<size_t>(rOff0 + ((e + 1) % nRefV))];
                    const double* r0 = &vwRef[3 * v0];
                    const double* r1 = &vwRef[3 * v1];
                    const double ev[3] = {r1[0] - r0[0], r1[1] - r0[1], r1[2] - r0[2]};
                    double sideN[3];
                    cross3(n, ev, sideN);  // Inward side-plane normal for CCW refFace
                    const double sLen = norm3(sideN);
                    if (sLen < 1.0e-12) continue;
                    sideN[0] /= sLen; sideN[1] /= sLen; sideN[2] /= sLen;
                    const double sideOff = dot3(r0, sideN);
                    if (useA) {
                        nPoly = clipPoly3DAgainstPlane(
                            bufA, featA, edgeSrcA, nPoly, sideN, sideOff, v0,
                            bufB, featB, edgeSrcB, 16);
                    } else {
                        nPoly = clipPoly3DAgainstPlane(
                            bufB, featB, edgeSrcB, nPoly, sideN, sideOff, v0,
                            bufA, featA, edgeSrcA, 16);
                    }
                    useA = !useA;
                }
                const double (*clipped)[3] = useA ? bufA : bufB;
                const int* clippedFeat = useA ? featA : featB;
                const int rAnchor = bRef.faceVerts[static_cast<size_t>(rOff0)];
                const double refOff = dot3(&vwRef[3 * rAnchor], n);

                // Deduplicate adjacent coincident vertices on the FULL clipped polygon
                // (before sd < 0 filtering) and assign exact dual-area vertex weights
                // w_k = (A_{k-1} + A_k) / (2 * A_P) (R5-2 / R4-2 3D / R4-3 / R4-8c):
                //   1) sum w_k = 1 -> flat contact recovers exact kn_face
                //   2) sum w_k * v_k_perp = centroid(P) -> zero spurious torque at ALL yaw angles
                //   3) w_k depends only on the full overlap polygon P (not on how many
                //      vertices have sd < 0) -> C0 continuous force across 1..16 points,
                //      eliminating the >4-point force jump and 1..15 deg centroid offset.
                double polyPts[16][3];
                double polySd[16];
                int polyIds[16];
                int mPoly = 0;
                for (int k = 0; k < nPoly; ++k) {
                    const double sd = dot3(clipped[k], n) - refOff;
                    if (mPoly > 0) {
                        const double dx = clipped[k][0] - polyPts[mPoly - 1][0];
                        const double dy = clipped[k][1] - polyPts[mPoly - 1][1];
                        const double dz = clipped[k][2] - polyPts[mPoly - 1][2];
                        if (dx * dx + dy * dy + dz * dz < 1.0e-16) {
                            if (sd < polySd[mPoly - 1]) {
                                polySd[mPoly - 1] = sd;
                                polyIds[mPoly - 1] = clippedFeat[k];
                            }
                            continue;
                        }
                    }
                    if (mPoly < 16) {
                        polyPts[mPoly][0] = clipped[k][0];
                        polyPts[mPoly][1] = clipped[k][1];
                        polyPts[mPoly][2] = clipped[k][2];
                        polySd[mPoly] = sd;
                        polyIds[mPoly] = clippedFeat[k];
                        ++mPoly;
                    }
                }
                if (mPoly > 1) {
                    const double dx = polyPts[mPoly - 1][0] - polyPts[0][0];
                    const double dy = polyPts[mPoly - 1][1] - polyPts[0][1];
                    const double dz = polyPts[mPoly - 1][2] - polyPts[0][2];
                    if (dx * dx + dy * dy + dz * dz < 1.0e-16) {
                        if (polySd[mPoly - 1] < polySd[0]) {
                            polySd[0] = polySd[mPoly - 1];
                            polyIds[0] = polyIds[mPoly - 1];
                        }
                        --mPoly;
                    }
                }

                double polyW[16];
                double totalA2 = 0.0;
                double cP[3] = {0.0, 0.0, 0.0};
                if (mPoly >= 3) {
                    for (int k = 1; k + 1 < mPoly; ++k) {
                        const double e1[3] = {
                            polyPts[k][0] - polyPts[0][0],
                            polyPts[k][1] - polyPts[0][1],
                            polyPts[k][2] - polyPts[0][2]};
                        const double e2[3] = {
                            polyPts[k + 1][0] - polyPts[0][0],
                            polyPts[k + 1][1] - polyPts[0][1],
                            polyPts[k + 1][2] - polyPts[0][2]};
                        double cx[3];
                        cross3(e1, e2, cx);
                        const double a2 = dot3(cx, n);
                        totalA2 += a2;
                        cP[0] += a2 * (polyPts[0][0] + polyPts[k][0] + polyPts[k + 1][0]);
                        cP[1] += a2 * (polyPts[0][1] + polyPts[k][1] + polyPts[k + 1][1]);
                        cP[2] += a2 * (polyPts[0][2] + polyPts[k][2] + polyPts[k + 1][2]);
                    }
                }
                if (mPoly >= 3 && std::fabs(totalA2) > 1.0e-14) {
                    const double inv3A = 1.0 / (3.0 * totalA2);
                    cP[0] *= inv3A;
                    cP[1] *= inv3A;
                    cP[2] *= inv3A;
                    const double orient = (totalA2 >= 0.0) ? 1.0 : -1.0;
                    double triA[16];
                    double sumTri = 0.0;
                    for (int k = 0; k < mPoly; ++k) {
                        const int knxt = (k + 1) % mPoly;
                        const double v0[3] = {
                            polyPts[k][0] - cP[0],
                            polyPts[k][1] - cP[1],
                            polyPts[k][2] - cP[2]};
                        const double v1[3] = {
                            polyPts[knxt][0] - cP[0],
                            polyPts[knxt][1] - cP[1],
                            polyPts[knxt][2] - cP[2]};
                        double cx[3];
                        cross3(v0, v1, cx);
                        const double ak = std::max(0.0, orient * dot3(cx, n));
                        triA[k] = ak;
                        sumTri += ak;
                    }
                    if (sumTri > 1.0e-14) {
                        const double inv2Sum = 0.5 / sumTri;
                        for (int k = 0; k < mPoly; ++k) {
                            const int kprv = (k + mPoly - 1) % mPoly;
                            polyW[k] = (triA[kprv] + triA[k]) * inv2Sum;
                        }
                    } else {
                        const double wu = 1.0 / static_cast<double>(std::max(mPoly, 4));
                        for (int k = 0; k < mPoly; ++k) polyW[k] = wu;
                    }
                } else {
                    const double wu = 1.0 / static_cast<double>(std::max(mPoly, 4));
                    for (int k = 0; k < mPoly; ++k) polyW[k] = wu;
                }

                for (int k = 0; k < mPoly; ++k) {
                    if (polySd[k] < 0.0) {
                        manPts[nMan][0] = polyPts[k][0];
                        manPts[nMan][1] = polyPts[k][1];
                        manPts[nMan][2] = polyPts[k][2];
                        manPen[nMan] = -polySd[k];
                        manIds[nMan] = polyIds[k];
                        manW[nMan] = polyW[k];
                        ++nMan;
                    }
                }
            } else {
                // Edge-edge contact: normal points from ref (A) -> inc (B)
                ref = ia;
                inc = ib;
                refFaceId = 250;
                incFaceId = 250;
                n[0] = bestEdgeAxis[0];
                n[1] = bestEdgeAxis[1];
                n[2] = bestEdgeAxis[2];

                // Support edge on A (max along +n) and on B (min along +n)
                auto bestEdge = [](const double* vw, const std::vector<int>& eVerts,
                                   const double dir[3], double sgn, int& v0Out, int& v1Out, int& eIdxOut) {
                    double bestScore = -1.0e300;
                    const int ne = static_cast<int>(eVerts.size() / 2);
                    v0Out = eVerts[0];
                    v1Out = eVerts[1];
                    eIdxOut = 0;
                    for (int e = 0; e < ne; ++e) {
                        const int u0 = eVerts[static_cast<size_t>(2 * e)];
                        const int u1 = eVerts[static_cast<size_t>(2 * e + 1)];
                        const double sc = 0.5 * sgn * (dot3(&vw[3 * u0], dir) + dot3(&vw[3 * u1], dir));
                        if (sc > bestScore) {
                            bestScore = sc;
                            v0Out = u0;
                            v1Out = u1;
                            eIdxOut = e;
                        }
                    }
                };
                int a0, a1, b0, b1, eIdxA, eIdxB;
                bestEdge(vwA, bA.edgeVerts, n,  1.0, a0, a1, eIdxA);
                bestEdge(vwB, bB.edgeVerts, n, -1.0, b0, b1, eIdxB);
                double pA[3], pB[3];
                closestPointsSegments3D(&vwA[3 * a0], &vwA[3 * a1], &vwB[3 * b0], &vwB[3 * b1], pA, pB);
                manPts[0][0] = 0.5 * (pA[0] + pB[0]);
                manPts[0][1] = 0.5 * (pA[1] + pB[1]);
                manPts[0][2] = 0.5 * (pA[2] + pB[2]);
                manPen[0] = -sepEdge;
                manIds[0] = 0x20000 | ((eIdxA & 0xFF) << 8) | (eIdxB & 0xFF);
                manW[0] = 0.25;
                nMan = 1;
            }

            if (nMan == 0) continue;

            activeOverlapPairs_.push_back(pkey);
            // Key crush offset by canonical block pair + body-frame normal of min(ia,ib)
            // so SAT ref<->inc flips (e.g. 1e-4 rad tilt, R5-1), face<->edge switches,
            // and rigid-body rotations preserve the offset without injecting energy,
            // while an unrelated face pair (>60 deg normal change, R4-5) does not inherit it.
            const int aIdx = (ia < ib) ? ia : ib;
            const double sgnAB = (ref == aIdx) ? 1.0 : -1.0;
            const double nAB[3] = {sgnAB * n[0], sgnAB * n[1], sgnAB * n[2]};
            const double* RaCrush = &rotMats_[static_cast<size_t>(9 * aIdx)];
            const double nLoc[3] = {
                RaCrush[0] * nAB[0] + RaCrush[3] * nAB[1] + RaCrush[6] * nAB[2],
                RaCrush[1] * nAB[0] + RaCrush[4] * nAB[1] + RaCrush[7] * nAB[2],
                RaCrush[2] * nAB[0] + RaCrush[5] * nAB[1] + RaCrush[8] * nAB[2]};

            double maxPen = manPen[0];
            for (int mp = 1; mp < nMan; ++mp) {
                if (manPen[mp] > maxPen) maxPen = manPen[mp];
            }
            double crushOffset = 0.0;
            if (justSeparatedPairs.count(pkey)) {
                crushOffset = maxPen;
                if (commit) {
                    if (maxPen > 1.0e-12) {
                        pairCrushOffset[pkey] = {maxPen, {nLoc[0], nLoc[1], nLoc[2]}};
                    }
                    justSeparatedPairs.erase(pkey);
                }
            } else {
                auto itOff = pairCrushOffset.find(pkey);
                if (itOff != pairCrushOffset.end()) {
                    const double align = nLoc[0] * itOff->second.nLocalA[0] +
                                         nLoc[1] * itOff->second.nLocalA[1] +
                                         nLoc[2] * itOff->second.nLocalA[2];
                    if (align > 0.5) {
                        if (maxPen < itOff->second.offset) {
                            crushOffset = maxPen;
                            if (commit) {
                                if (maxPen > 1.0e-12) {
                                    itOff->second.offset = maxPen;
                                } else {
                                    pairCrushOffset.erase(itOff);
                                }
                            }
                        } else {
                            crushOffset = itOff->second.offset;
                        }
                    } else {
                        // Misaligned normal (>60 deg): ignore crush offset for this face
                        // (R4-5) without erasing the entry (N2) — erased only on full separation.
                        crushOffset = 0.0;
                    }
                }
            }

            const BlockProxy3D& bInc = blocks[static_cast<size_t>(inc)];
            const BlockProxy3D& bRef = blocks[static_cast<size_t>(ref)];
            const double ci[3] = {
                bInc.centroid0[0] + u[3 * inc + 0],
                bInc.centroid0[1] + u[3 * inc + 1],
                bInc.centroid0[2] + u[3 * inc + 2]};
            const double cr[3] = {
                bRef.centroid0[0] + u[3 * ref + 0],
                bRef.centroid0[1] + u[3 * ref + 1],
                bRef.centroid0[2] + u[3 * ref + 2]};
            const double* vi = &v[3 * inc];
            const double* wi = &omega[3 * inc];
            const double* vr = &v[3 * ref];
            const double* wr = &omega[3 * ref];

            const double Emin = std::min(bInc.E_contact, bRef.E_contact);
            const double Gmin = std::min(bInc.G_contact, bRef.G_contact);
            const double Lmin = std::min(bInc.charLen, bRef.charLen);
            const double knFace = Emin * params.nf * Lmin;
            const double ksFace = Gmin * params.sf * Lmin;
            const double mu = std::min(bInc.mu_contact, bRef.mu_contact);
            const double nReb = std::max(bInc.rebound_n, bRef.rebound_n);
            const double mEff = (bInc.mass * bRef.mass) / (bInc.mass + bRef.mass);
            // Split face critical damping by the same dual-area weights w_k as
            // stiffness (N4), so sum(c_k) = 2*sqrt(knFace*mEff) is independent
            // of contact-point count and relative yaw angle.
            const double cCritFace = 2.0 * std::sqrt(knFace * mEff);

            for (int mp = 0; mp < nMan; ++mp) {
                const double delta = manPen[mp] - crushOffset;
                if (delta <= 0.0) continue;
                const double kn = manW[mp] * knFace;
                const double ks = manW[mp] * ksFace;
                if (kn <= 0.0) continue;
                const double cCritSlot = manW[mp] * cCritFace;

                const double* p = manPts[mp];
                const uint64_t key = packSlotKey3D(inc, manIds[mp], ref, refFaceId);
                touchedSlots_.push_back(key);

                ContactSlotState3D scratch;
                ContactSlotState3D* slotPtr = nullptr;
                if (commit) {
                    slotPtr = &slots[key];
                } else {
                    auto it = slots.find(key);
                    if (it != slots.end()) scratch = it->second;
                    slotPtr = &scratch;
                }

                const double ri[3] = {p[0] - ci[0], p[1] - ci[1], p[2] - ci[2]};
                const double rr[3] = {p[0] - cr[0], p[1] - cr[1], p[2] - cr[2]};
                double wixr[3], wrxr[3];
                cross3(wi, ri, wixr);
                cross3(wr, rr, wrxr);
                const double vRel[3] = {
                    (vi[0] + wixr[0]) - (vr[0] + wrxr[0]),
                    (vi[1] + wixr[1]) - (vr[1] + wrxr[1]),
                    (vi[2] + wixr[2]) - (vr[2] + wrxr[2])};
                const double vn = dot3(vRel, n);
                const double deltaDot = -vn;

                const double fn = evalNormalHyst(delta, deltaDot, kn, nReb, cCritSlot, *slotPtr, commit);
                if (fn <= 0.0) continue;
                ++nActive;

                // Basis-independent world-space friction projected onto current tangent plane (R4-8b)
                const double ftnPrev = dot3(slotPtr->ft_world, n);
                double ft[3] = {
                    (slotPtr->ft_world[0] - ftnPrev * n[0]) - ks * ((vRel[0] - vn * n[0]) * dt),
                    (slotPtr->ft_world[1] - ftnPrev * n[1]) - ks * ((vRel[1] - vn * n[1]) * dt),
                    (slotPtr->ft_world[2] - ftnPrev * n[2]) - ks * ((vRel[2] - vn * n[2]) * dt)};
                const double ftMag = norm3(ft);
                const double ftCap = mu * fn;
                if (ftMag > ftCap && ftMag > 1.0e-30) {
                    const double sc = ftCap / ftMag;
                    ft[0] *= sc;
                    ft[1] *= sc;
                    ft[2] *= sc;
                }
                if (commit) {
                    slotPtr->ft_world[0] = ft[0];
                    slotPtr->ft_world[1] = ft[1];
                    slotPtr->ft_world[2] = ft[2];
                }

                const double fw[3] = {
                    fn * n[0] + ft[0],
                    fn * n[1] + ft[1],
                    fn * n[2] + ft[2]};
                double rixf[3], rrxf[3];
                cross3(ri, fw, rixf);
                cross3(rr, fw, rrxf);

                fConOut[6 * inc + 0] += fw[0];
                fConOut[6 * inc + 1] += fw[1];
                fConOut[6 * inc + 2] += fw[2];
                fConOut[6 * inc + 3] += rixf[0];
                fConOut[6 * inc + 4] += rixf[1];
                fConOut[6 * inc + 5] += rixf[2];

                fConOut[6 * ref + 0] -= fw[0];
                fConOut[6 * ref + 1] -= fw[1];
                fConOut[6 * ref + 2] -= fw[2];
                fConOut[6 * ref + 3] -= rrxf[0];
                fConOut[6 * ref + 4] -= rrxf[1];
                fConOut[6 * ref + 5] -= rrxf[2];
            }
        }

        if (commit) {
            if (!slots.empty()) {
                std::sort(touchedSlots_.begin(), touchedSlots_.end());
                for (auto it = slots.begin(); it != slots.end(); ) {
                    if (!std::binary_search(touchedSlots_.begin(), touchedSlots_.end(), it->first)) {
                        it = slots.erase(it);
                    } else {
                        ++it;
                    }
                }
            }
            const bool needSortOverlap = !justSeparatedPairs.empty() || !pairCrushOffset.empty();
            if (needSortOverlap) {
                std::sort(activeOverlapPairs_.begin(), activeOverlapPairs_.end());
            }
            if (!justSeparatedPairs.empty()) {
                for (auto it = justSeparatedPairs.begin(); it != justSeparatedPairs.end(); ) {
                    if (!std::binary_search(activeOverlapPairs_.begin(), activeOverlapPairs_.end(), *it)) {
                        it = justSeparatedPairs.erase(it);
                    } else {
                        ++it;
                    }
                }
            }
            if (!pairCrushOffset.empty()) {
                for (auto it = pairCrushOffset.begin(); it != pairCrushOffset.end(); ) {
                    if (!std::binary_search(activeOverlapPairs_.begin(), activeOverlapPairs_.end(), it->first)) {
                        it = pairCrushOffset.erase(it);
                    } else {
                        ++it;
                    }
                }
            }
        }

        return nActive;
    }

private:
    static uint64_t hashCell3D(int ix, int iy, int iz)
    {
        uint64_t h = static_cast<uint64_t>(static_cast<uint32_t>(ix)) * 73856093ULL;
        h ^= static_cast<uint64_t>(static_cast<uint32_t>(iy)) * 19349663ULL;
        h ^= static_cast<uint64_t>(static_cast<uint32_t>(iz)) * 83492791ULL;
        h ^= (h >> 33);
        h *= 0xff51afd7ed558ccdULL;
        h ^= (h >> 33);
        return (h == 0ULL) ? 1ULL : h;
    }

    std::vector<int> vertOffsets_;
    std::vector<int> faceOffsets_;
    std::vector<double> worldVerts_;
    std::vector<double> worldFaceNormals_;
    std::vector<double> rotMats_;
    std::vector<double> aabbs_;

    size_t hashMask_ = 63;
    std::vector<int> cellHead_;
    std::vector<uint64_t> cellKey_;
    std::vector<size_t> touchedBuckets_;
    std::vector<int> entryBlock_;
    std::vector<int> entryNext_;
    std::vector<uint64_t> candPairs_;
    std::vector<uint64_t> touchedSlots_;
    std::vector<uint64_t> activeOverlapPairs_;
};

}  // namespace LadrunoAEMContact3DKernel

#endif  // LadrunoAEMContact3DKernel_h
